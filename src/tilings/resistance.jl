# The primitive net supplies one scalar spring system for every realization.
# Store the unit lower triangle R and diagonal D of B'B = R D R' together.
struct _ResistanceModel
    pin::Int
    factor::Matrix{Rational{BigInt}}
end

# Zero denotes the omitted coordinate. The last three coordinates of every
# load are free lattice increments, including for a one-vertex quotient.
_pinned_index(i, pin) = i == pin ? 0 : i - (i > pin)

function _resistance_model(net::_VoltageGraph, monitor=nothing; pin=1)
    n = length(net.out)
    1 <= pin <= n || throw(ArgumentError("invalid pinned vertex"))
    p = n + 2
    L = zeros(Rational{BigInt}, p, p)
    for e in net.edges
        _poll!(monitor)
        # Add one sparse row's outer product. On loops the vertex terms
        # cancel while the translation terms survive.
        x, y, z = e.dst.ofs
        row = ((_pinned_index(e.src, pin), -1), (_pinned_index(e.dst.v, pin), 1),
               (n, x), (n+1, y), (n+2, z))
        for (i, a) in row, (j, b) in row
            if 0 < j <= i && !iszero(a) && !iszero(b)
                L[i,j] += big(a)*b
            end
        end
    end

    # Pinning makes the matrix positive definite. Eliminate without pivoting
    # or square roots, retaining the factors for all subsequent loads.
    for k in 1:p
        L[k,k] > 0 || error("singular primitive spring system")
        for j in k+1:p
            _poll!(monitor)
            iszero(L[j,k]) && continue
            scale = L[j,k] / L[k,k]
            for i in j:p
                iszero(L[i,k]) || (L[i,j] -= L[i,k]*scale)
            end
            L[j,k] = scale
        end
    end
    return _ResistanceModel(pin, L)
end

# The caller supplies distinct lifted vertices. Keep alternate translates
# of a vertex, and count a corner shared by several polygon rims only once.
function _vertex_centroid(model, vertices, monitor)
    p = size(model.factor, 1)
    sums = zeros(BigInt, p)
    for (i, z) in vertices
        _poll!(monitor)
        j = _pinned_index(i, model.pin)
        iszero(j) || (sums[j] += 1)
        for k in 1:3
            sums[p-3+k] += z[k]
        end
    end
    return sums .// length(vertices)
end

function _interface_load(model, w, f, centroids, monitor)
    faces = w.faces
    rim = (_rim_vertex(faces.net, faces.occurrences[r]) for r in faces.ranges[f])
    h = _vertex_centroid(model, rim, monitor)
    for side in (f, -f)
        # The stored tile has face f+t. Its copy adjacent to f is shifted
        # by -t, even if both sides reference the same quotient tile.
        tile, t = w.lift.location[side]
        for (i, value) in centroids[tile]
            h[i] -= value / 2
        end
        for k in 1:3
            h[end-3+k] += big(t[k]) // 2
        end
    end
    return h
end

# Forward substitution gives v = R⁻¹h. The mean needs only v'D⁻¹v.
# For the variance also back-substitute and stream (B'B)⁻¹ h h' into A.
function _accumulate_resistance!(A, model, w, monitor)
    L = model.factor
    centroids = map(w.spheres) do sphere
        c = _vertex_centroid(model, sphere.corners, monitor)
        [(i, v) for (i, v) in pairs(c) if !iszero(v)]
    end
    μ = zero(Rational{BigInt})
    p = size(L, 1)
    for f in eachindex(w.faces.words)
        h = _interface_load(model, w, f, centroids, monitor)
        v = copy(h)
        for j in 1:p
            _poll!(monitor)
            iszero(v[j]) && continue
            for i in j+1:p
                iszero(L[i,j]) || (v[i] -= L[i,j]*v[j])
            end
            μ += v[j]^2 / L[j,j]
        end

        isnothing(A) && continue
        for j in p:-1:1
            _poll!(monitor)
            v[j] /= L[j,j]
            for i in j+1:p
                iszero(L[i,j]) || (v[j] -= L[i,j]*v[i])
            end
        end
        for j in 1:p
            _poll!(monitor)
            iszero(h[j]) && continue
            for i in 1:p
                A[i,j] += v[i]*h[j]
            end
        end
    end
    return μ
end

_mean_resistance(model, w, monitor=nothing) =
    _accumulate_resistance!(nothing, model, w, monitor)

function _resistance_scores(model, w, monitor=nothing)
    A = zeros(Rational{BigInt}, size(model.factor))
    μ = _accumulate_resistance!(A, model, w, monitor)
    # All windows share a single fluctuation. A need not be symmetric.
    ν = zero(Rational{BigInt})
    for j in axes(A, 2)
        _poll!(monitor)
        for i in axes(A, 1)
            ν += A[i,j]*A[j,i]
        end
    end
    return (; μ, ν=2ν, A)
end
