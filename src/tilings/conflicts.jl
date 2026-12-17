# Family numbers and catalogue occurrence IDs are stable across restrictions.
# A search mask is a BitVector over families. Never mutate a stored cache key.
struct _Catalogue
    universe::_FaceSet
    actions::Vector{_FaceAction}
    orbits::Vector{Vector{Int}}
    family::Vector{Int}
    weights::Vector{Int}
    counts::Vector{Vector{Pair{Int,Int}}}
    columns::Vector{Vector{UInt64}}
    index::Vector{Int}
end

# The first E bits are quotient edge parity. Append the xy, xz, yz areas
# along the positive voltage's axis path (reversed for negative traversal).
# Work mod 2 before arithmetic, even when offsets are large.
function _rank_column(faces, f)
    n = length(faces.incident)
    column = zeros(UInt64, cld(n + 3, 64))
    toggle(i) = column[cld(i, 64)] ⊻= UInt64(1) << ((i-1) % 64)
    for id in faces.ranges[f]
        r = faces.occurrences[id]
        e = abs(r.edge)
        toggle(e)
        x, y, _ = isodd.(r.anchor)
        a, b, c = isodd.(faces.net.edges[e].dst.ofs)
        (x ⊻ a) && b && toggle(n+1)
        (x ⊻ a) && c && toggle(n+2)
        (y ⊻ b) && c && toggle(n+3)
    end
    return column
end

function _Catalogue(faces, actions, orbits, monitor)
    family = zeros(Int, length(faces.words))
    counts = Vector{Pair{Int,Int}}[]
    for (o, ids) in enumerate(orbits)
        _poll!(monitor)
        family[ids] .= o
        incidence = Dict{Int,Int}()
        for f in ids, e in faces.words[f]
            incidence[abs(e)] = get(incidence, abs(e), 0) + 1
        end
        push!(counts, collect(incidence))
    end
    columns = [_rank_column(faces, f) for f in eachindex(family)]
    return _Catalogue(faces, actions, orbits, family, length.(orbits), counts,
                      columns, similar(family))
end

function _full_rank(cat, ids, monitor)
    net = cat.universe.net
    target = length(net.edges) - length(net.out) + 1
    basis = Vector{Vector{UInt64}}(undef, length(net.edges)+3)
    rank = 0
    for f in ids
        _poll!(monitor)
        column = copy(cat.columns[f])
        for i in eachindex(column)
            while !iszero(column[i])
                pivot = 64(i-1) + trailing_zeros(column[i]) + 1
                if !isassigned(basis, pivot)
                    basis[pivot] = column
                    rank += 1
                    rank == target && return true
                    break
                end
                other = basis[pivot]
                for j in i:length(column)
                    column[j] ⊻= other[j]
                end
            end
            !iszero(column[i]) && break
        end
    end
    return false
end

_face_ids(cat, mask) = findall(o -> mask[o], cat.family)
function _mask(cat, ids)
    mask = falses(length(cat.orbits))
    mask[cat.family[ids]] .= true
    return mask
end

function _restriction(cat, ids)
    faces = _FaceSet(cat.universe.net, cat.universe.words[ids])
    actions = _restrict_actions(cat.universe, cat.actions, faces, ids, cat.index)
    return faces, actions
end

# The live search path only changes edge counts for the omitted family.
mutable struct _Selection
    available::BitVector
    coverage::Vector{Int}
    weight::Int
end
_Selection(cat) = _Selection(trues(length(cat.orbits)), length.(cat.universe.incident),
                             length(cat.family))

function _omit!(sel, cat, o, omit)
    @assert sel.available[o] == omit
    sel.available[o] = !omit
    sign = omit ? -1 : 1
    sel.weight += sign * cat.weights[o]
    for (e, n) in cat.counts[o]
        sel.coverage[e] += sign * n
    end
end

# Shrink only a hereditary incompatibility. Once dropping a family gives
# a compatible subset, no subsequent deletion can make it incompatible.
function _shrink(fails, mask, monitor)
    support = copy(mask)
    for i in findall(mask)
        _poll!(monitor)
        _count!(monitor, :shrink_probes)
        support[i] = false
        fails(support) || (support[i] = true)
    end
    return findall(support)
end
