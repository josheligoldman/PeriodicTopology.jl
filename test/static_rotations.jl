# Test-only static solver. Materialize every wheel and tree, and recompute
# the entire decomposition after each expansion. This independently checks
# the local SPQR substitutions and event queue. These instances use signed
# matching classes with the darts already in common label order.
module StaticRotations
import PeriodicTopology as PT

function expand!(edges, ports, v, tree)
    d = tree.d
    gadget = fill((0, 0), d)
    n, nodes, branches = PT._display_side!(gadget, tree, length(ports), true)
    while length(ports) < n
        push!(ports, Int[])
    end
    offset = length(edges) - d
    append!(edges, gadget[d+1:end])
    for (i, e) in enumerate(ports[v])
        x = first(gadget[i])
        a, b = edges[e]
        edges[e] = a == v ? (x,b) : (a,x)
    end
    for u in PT._internal(tree)
        ports[nodes[u]] = [e <= d ? ports[v][e] : offset+e for e in branches[u]]
    end
    empty!(ports[v])
    return nodes
end

function project!(s, edges, ports)
    active = unique([v for pair in edges for v in pair])
    id = Dict(v => i for (i,v) in enumerate(active))
    pairs = [(id[a], id[b]) for (a,b) in edges]
    trees = PT._project!(s, pairs, ports[active])
    isnothing(trees) && return nothing
    return Dict(v => trees[i] for (i,v) in enumerate(active) if length(ports[v]) >= 3)
end

function feasible(input, labels, classes)
    edges, ports = copy(input), deepcopy(labels)
    groups = copy(classes)
    fixed = falses(length(groups))
    while true
        choices = PT._EmbeddingChoices()
        trees = project!(choices, edges, ports)
        isnothing(trees) && return false
        terminal = PT._SyncOrbit[]
        expanded = false
        for (i, group) in enumerate(groups)
            isempty(group) && continue
            members = [PT._Projection(trees[abs(x)].tree, sign(x) .* trees[abs(x)].refs)
                       for x in group]
            orbit = PT._SyncOrbit(members, PT._SignedPermutation[])
            if fixed[i] || first(members).tree.d == 3
                PT._fixed_orbit!(choices, members, orbit.stabilizer) || return false
                continue
            end
            pivot = findfirst(p -> !PT._free_star(p.tree), members)
            if isnothing(pivot)
                PT._schedule!(choices, terminal, orbit)
                continue
            end
            tree = members[pivot].tree
            copies = [expand!(edges, ports, abs(x), tree) for x in group]
            for u in PT._internal(tree)
                push!(groups, [sign(x)*nodes[u] for (x, nodes) in zip(group, copies)])
                push!(fixed, tree.fixed[u])
            end
            groups[i] = Int[]
            expanded = true
            break
        end
        expanded || return !isnothing(PT._finish_orders(choices, terminal))
    end
end
end
