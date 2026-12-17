# Exact similarity reduction. Each row operation needs its inverse on the
# right, since the resistance matrix need not be symmetric.
function _upper_hessenberg!(A, monitor)
    p = size(A, 1)
    for k in 1:p-2
        _poll!(monitor)
        j = k + 1
        pivot = findnext(!iszero, view(A, :, k), j)
        isnothing(pivot) && continue
        if pivot != j
            A[[j, pivot], :] = A[[pivot, j], :]
            A[:, [j, pivot]] = A[:, [pivot, j]]
        end
        for i in j+1:p
            iszero(A[i,k]) && continue
            scale = A[i,k] / A[j,k]
            for t in k:p
                _poll!(monitor)
                A[i,t] -= scale * A[j,t]
            end
            for t in 1:p
                _poll!(monitor)
                A[t,j] += scale * A[t,i]
            end
        end
    end
    return A
end

# At the first differing order r, Newton's identities give Δtr(A^r) = -r Δcᵣ.
# Thus variance winners maximize the signed coefficients c₃,…,cₚ in order.
function _moment_coefficients!(A::Matrix{Rational{BigInt}}, monitor=nothing)
    p = size(A, 1)
    p == size(A, 2) || throw(DimensionMismatch("expected a square resistance matrix"))
    _upper_hessenberg!(A, monitor)

    # Column j+1 stores det(tI - A[1:j,1:j]) in descending degree order.
    # Expand down its last column. The cofactor at i uses the polynomial
    # of order i-1 times the intervening subdiagonal entries.
    C = zeros(eltype(A), p+1, p+1)
    C[1,1] = 1
    for j in 1:p
        _poll!(monitor)
        C[1:j,j+1] = C[1:j,j]
        product = one(eltype(A))
        for i in j:-1:1
            if !iszero(A[i,j])
                scale = A[i,j] * product
                for k in 1:i
                    _poll!(monitor)
                    C[j-i+1+k,j+1] -= scale * C[k,i]
                end
            end
            i == 1 && break
            iszero(A[i,i-1]) && break
            product *= A[i,i-1]
        end
    end
    return C[4:end,end]
end

# A column at index i compares moment i+2. Retain every index with the
# winning prefix, including distinct boundaries with identical spectra.
function _moment_winners(coefficients, monitor=nothing)
    indices = collect(eachindex(coefficients))
    for i in eachindex(first(coefficients))
        _poll!(monitor)
        best = maximum(j -> coefficients[j][i], indices)
        filter!(j -> coefficients[j][i] == best, indices)
        isone(length(indices)) && return (; indices, order=i+2)
    end
    return (; indices, order=nothing)
end
