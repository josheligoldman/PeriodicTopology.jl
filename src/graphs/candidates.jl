# The dense offset table in PeriodicGraphs is fast for small shifts. A shear
# can make its volume arbitrarily large without adding a single neighbor.
# In that case store just the images reached by the breadth-first search.
function _coordination(g::PeriodicGraph{D}, root, depth) where D
    if all(e -> all(t -> -2 <= t <= 2, e.dst.ofs), edges(g))
        return coordination_sequence(g, root, depth)
    end
    queue = [(root, zero(SVector{D,Int}))]
    seen = Set(queue)
    counts = zeros(Int, depth)
    first = 1
    for d in 1:depth
        last = length(queue)
        for k in first:last
            v, offset = queue[k]
            for x in neighbors(g, v)
                image = (x.v, offset + x.ofs)
                image in seen && continue
                push!(seen, image)
                push!(queue, image)
            end
        end
        first = last + 1
        counts[d] = length(queue) - last
    end
    return counts
end

# Candidate frames follow CrystalNets' ordering. Group equal coordination
# sequences, then visit classes in order of total outgoing degree.
function _classes(g)
    groups = Dict{Vector{Int},Vector{Int}}()
    for i in vertices(g)
        sequence = _coordination(g, i, 10)
        push!(get!(Vector{Int}, groups, sequence), i)
    end
    order = sort!(collect(keys(groups)); by=s -> (length(groups[s]) * first(s), s))
    classes = [groups[s] for s in order]
    labels = zeros(Int, nv(g))
    for (i, group) in enumerate(classes)
        labels[group] .= i
    end
    return classes, labels
end

# Among independent frames, prefer distinct neighbor classes, breaking ties
# lexicographically. For triples the preference is abc, aab, abb, aaa.
_priority(c::NTuple{1}) = (0, c)
_priority(c::NTuple{2}) = (Int(c[1] == c[2]), c)
_priority(c::NTuple{3}) = (Int(c[1] == c[2]) + 2 * Int(c[2] == c[3]), c)

function _frames(g::PeriodicGraph{D}, pos::Vector{SVector{D,T}}, labels, roots,
                 remote=nothing) where {D,T}
    frames = Tuple{Int,SMatrix{D,D,T,D*D}}[]
    best = nothing
    for u in roots
        steps = [(labels[x.v], pos[x.v] + x.ofs - pos[u]) for x in neighbors(g, u)]
        choices = ntuple(i -> i == D && !isnothing(remote) ? remote : steps, D)
        for axes in Iterators.product(choices...)
            classes = first.(axes)
            # Only the local axes are interchangeable in a nonlocal frame.
            issorted(isnothing(remote) ? classes : Base.front(classes)) || continue
            priority = isnothing(remote) ? _priority(classes) : (0, classes)
            !isnothing(best) && priority > best && continue
            basis = hcat(last.(axes)...)
            iszero(det(basis)) && continue
            if isnothing(best) || priority < best
                best = priority
                empty!(frames)
            end
            push!(frames, (u, basis))
        end
    end
    return unique!(frames)
end

function _candidate_frames(g::PeriodicGraph{D}, pos) where D
    classes, labels = _classes(g)
    for roots in classes
        degree(g, first(roots)) > D || continue
        frames = _frames(g, pos, labels, roots)
        isempty(frames) || return frames
    end
    # For planar vertex stars in a 3D net, take the final axis elsewhere.
    for roots in classes, others in classes
        remote = unique([(labels[x.v], pos[x.v] + x.ofs - pos[u])
                         for u in others for x in neighbors(g, u)])
        frames = _frames(g, pos, labels, roots, remote)
        isempty(frames) || return frames
    end
    throw(ArgumentError("no independent frame found in the equilibrium placement"))
end

# Label by breadth-first traversal, visiting each neighbor's images as a
# group ordered by the first image encountered. The first image fixes the
# representative permanently. Recording that choice here avoids reconstructing
# it from a second equilibrium solve after canonicalization.
function _traverse(g::PeriodicGraph{D}, pos, origin, basis, bound) where D
    inverse = inv(basis)
    order = [origin]
    index = zeros(Int, nv(g))
    index[origin] = 1
    shifts = zeros(SVector{D,Int}, nv(g))
    key = Tuple{Int,Int,eltype(pos)}[]
    tied = !isnothing(bound)
    for i in 1:nv(g)
        u = order[i]
        images = [(inverse * (pos[x.v] + x.ofs - pos[u]), x.v, x.ofs)
                  for x in neighbors(g, u)]
        sort!(images)
        first_image = Dict{Int,Int}()
        for (_, v, _) in images
            get!(first_image, v, length(first_image) + 1)
        end
        sort!(images; by=x -> first_image[x[2]], alg=Base.Sort.MergeSort)
        for (_, v, t) in images
            if iszero(index[v])
                push!(order, v)
                index[v] = length(order)
                shifts[v] = shifts[u] + t
            end
            edge = (i, index[v], inverse * (shifts[u] + t - shifts[v]))
            push!(key, edge)
            if tied
                comparison = cmp(edge, bound[length(key)])
                comparison > 0 && return nothing
                tied = iszero(comparison)
            end
        end
    end
    return (; key, order, shifts, basis)
end
