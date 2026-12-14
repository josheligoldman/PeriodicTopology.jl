# The period r of sᵢ₊₁ ∘ sᵢ is constant on a cycle. Visit each cycle once.
# The caller must establish that the columns of s are permutations.
function _chamber_periods(s)
    periods = zeros(Int, size(s, 1), 3)
    cycle = Int[]
    for i in 1:3, start in axes(s, 1)
        iszero(periods[start, i]) || continue
        empty!(cycle)
        d = start
        while true
            push!(cycle, d)
            d = s[s[d, i], i+1]
            d == start && break
        end
        for e in cycle
            periods[e, i] = length(cycle)
        end
    end
    return periods
end

"""
    isvalid(ds::DressSymbol)

Check connectivity, the chamber involutions, commutation of nonconsecutive
changes and the order constraints on the m table. This checks the symbol
axioms, without deciding geometric realizability or minimality.
"""
function Base.isvalid(ds::DressSymbol)
    (; s, m) = ds
    n = length(ds)
    n > 0 && size(s) == (n, 4) && size(m) == (n, 3) || return false
    all(d -> 1 <= d <= n, s) && all(>(0), m) || return false
    for d in 1:n, i in 1:4
        e = s[d, i]
        s[e, i] == d || return false
        for j in i+2:4
            s[e, j] == s[s[d, j], i] || return false
        end
    end
    _connected(eachrow(s)) || return false
    periods = _chamber_periods(s)
    for d in 1:n, i in 1:3
        m[s[d, i], i] == m[d, i] == m[s[d, i+1], i] || return false
        iszero(rem(m[d, i], periods[d, i])) || return false
    end
    return true
end
