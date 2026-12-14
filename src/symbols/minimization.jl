# After k rounds two chambers agree precisely when all walks of fewer
# than k steps with matching colors give the same m labels. At the fixed
# point all four involutions descend to the coarsest such partition.
function _minimal_symbol(ds::DressSymbol)
    (; s, m) = ds
    classes = zeros(Int, length(ds))
    refined = similar(classes)
    ids = Dict{NTuple{7,Int},Int}()
    representatives = Int[]
    while true
        empty!(ids)
        empty!(representatives)
        for d in eachindex(classes)
            key = (m[d, 1], m[d, 2], m[d, 3],
                   classes[s[d, 1]], classes[s[d, 2]],
                   classes[s[d, 3]], classes[s[d, 4]])
            id = get!(ids, key, length(ids) + 1)
            id > length(representatives) && push!(representatives, d)
            refined[d] = id
        end
        classes == refined && break
        classes, refined = refined, classes
    end
    return DressSymbol(classes[s[representatives, :]], m[representatives, :])
end
