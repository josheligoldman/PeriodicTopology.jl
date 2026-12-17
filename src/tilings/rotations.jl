function _connected(adj)
    isempty(adj) && return false
    queue = [first(keys(adj))]
    seen = Set(queue)
    for u in queue, v in adj[u]
        v in seen && continue
        push!(queue, v)
        push!(seen, v)
    end
    return length(seen) == length(adj)
end

_germ(faces, dart) = sign(dart) * abs(faces.occurrences[abs(dart)].edge)

# Test coverage with all available faces. Apply the planar bound to distinct
# neighbors only, never to the number of darts in the multigraph.
function _possible_links(faces; require_planar)
    all(ids -> length(ids) >= 2, faces.incident) || return false
    for (v, star) in enumerate(faces.net.out)
        adj = Dict(e => Set{Int}() for e in star)
        for (a, b) in faces.corners[v]
            u, w = _germ(faces, a), _germ(faces, b)
            push!(adj[u], w)
            push!(adj[w], u)
        end
        _connected(adj) || return false
        if require_planar && length(star) >= 3
            sum(length, values(adj)) <= 6*length(star) - 12 || return false
        end
    end
    return true
end

# Exchange the two darts of a corner, then turn around the outgoing
# germ. Signed occurrence IDs give a dense permutation on all link darts.
# Link connectivity was tested before synchronization. Euler checks the
# genus, and a region may visit each germ at most once, including in digons.
function _spherical_links(faces, succ, pred)
    turn(r) = r > 0 ? succ[r] : -pred[-r]
    seen = zeros(Int, 2length(faces.incident))
    offset = length(succ) + 1
    step = zeros(Int, 2 * length(succ)+1)
    links = Vector{Vector{Int}}[]
    for (v, corners) in enumerate(faces.corners)
        for (a, b) in corners
            step[offset+a] = turn(b)
            step[offset+b] = turn(a)
        end
        regions = Vector{Int}[]
        for pair in corners, start in pair
            iszero(step[offset+start]) && continue
            region = Int[]
            r = start
            while true
                germ = _germ_id(_germ(faces, r))
                seen[germ] == start && return nothing
                seen[germ] = start # distinct nonzero start dart per region
                push!(region, r)
                i = offset+r
                r, step[i] = step[i], 0
                r == start && break
            end
            length(region) >= 2 || return nothing
            push!(regions, region)
        end
        length(faces.net.out[v]) - length(corners) + length(regions) == 2 || return nothing
        push!(links, regions)
    end
    return links
end

# A net edge gives two distinct germs, including for a quotient loop.
_germ_id(e) = 2 * abs(e) - (e > 0)

function _link_projections!(s, faces, slot, monitor)
    index = zeros(Int, 2 * length(faces.incident))
    projections = Vector{_Projection}(undef, length(index))
    for (v, star) in enumerate(faces.net.out)
        _poll!(monitor)
        for (i, e) in enumerate(star)
            index[_germ_id(e)] = i
        end
        edges = Tuple{Int,Int}[]
        ports = [zeros(Int, length(faces.incident[abs(e)])) for e in star]
        for (i, (a, b)) in enumerate(faces.corners[v])
            u = index[_germ_id(_germ(faces, a))]
            w = index[_germ_id(_germ(faces, b))]
            ports[u][slot[abs(a)]] = ports[w][slot[abs(b)]] = i
            push!(edges, (u, w))
        end
        localtrees = _project!(s, edges, ports)
        isnothing(localtrees) && return nothing
        for (i, e) in enumerate(star)
            length(ports[i]) > 2 && (projections[_germ_id(e)] = localtrees[i])
        end
    end
    return projections
end

# Point operations commute with exchanging the two ends of an edge.
# A stabilizer of the undirected edge therefore acts at the positive
# germ with sign det(A) times the sign of its directed image.
function _germ_orbits!(s, faces, actions, slot, projections)
    orbits = _SyncOrbit[]
    seen = falses(length(faces.incident))
    for (e, ids) in enumerate(faces.incident)
        (length(ids) == 2 || seen[e]) && continue
        members = _Projection[]
        stabilizer = _SignedPermutation[]
        for a in actions
            j = abs(a.edges[e])
            seen[j] && j != e && continue
            perm = slot[a.occurrences[ids]]
            ε = a.orientation * sign(a.edges[e])
            j == e && push!(stabilizer, (perm, ε))
            seen[j] && continue
            seen[j] = true
            inverse = invperm(perm)
            for g in (j, -j)
                p = projections[_germ_id(g)]
                push!(members, _transport(p, inverse, sign(g)*ε))
            end
        end
        _schedule!(s, orbits, _SyncOrbit(members, stabilizer))
    end
    return orbits
end

# Keep the reductions as well as the constructive first answer. Most masks
# need only this answer, so defer building the enumeration schedule.
function _rotation_state(faces, actions, monitor=nothing)
    _count!(monitor, :rotation_states)
    any(ids -> length(ids) < 2, faces.incident) && return nothing
    slot = zeros(Int, length(faces.occurrences))
    for ids in faces.incident
        slot[ids] = eachindex(ids)
    end
    s = _EmbeddingChoices()
    projections = _link_projections!(s, faces, slot, monitor)
    isnothing(projections) && return nothing
    orbits = _germ_orbits!(s, faces, actions, slot, projections)
    solution = _synchronize!(s, orbits, monitor)
    isnothing(solution) && return nothing

    succ = similar(slot)
    for (e, ids) in enumerate(faces.incident)
        _poll!(monitor)
        _edge_order!(succ, ids, e, projections, solution.flips, solution.orders)
    end
    first = _checked_rotation(faces, actions, succ, monitor)
    return (; faces, actions, slot, projections, solution, first)
end

function _rotation(faces, actions, monitor=nothing)
    state = _rotation_state(faces, actions, monitor)
    return isnothing(state) ? nothing : state.first
end

function _edge_order!(succ, ids, e, projections, flips, orders)
    order = length(ids) == 2 ? (1, 2) :
            _read_order(projections[_germ_id(e)], flips, orders)
    for i in eachindex(order)
        succ[ids[order[i]]] = ids[order[mod1(i+1, length(order))]]
    end
end

function _checked_rotation(faces, actions, succ, monitor)
    _valid_rotations(faces, succ) || error("invalid reconstructed rotation")
    all(a -> abs(a.orientation) == 1 && _preserves_sectors(a, faces.occurrences, succ), actions) ||
        error("reconstructed rotation broke point symmetry")
    links = _spherical_links(faces, succ, invperm(succ))
    isnothing(links) && error("reconstructed rotation broke link planarity")
    _count!(monitor, :complete_rotations)
    return (; succ, links)
end

# Choices are numbered by first use in the original positive germs.
# A positive variable is a flip component, a negative one a bond component.
# Replay deferred orders and read each edge after its choices have been set.
struct _OrderStep
    variable::Int
    replay::Vector{Int}
    edges::Vector{Int}
end

function _order_steps(state, edge_order, monitor)
    (; groups, bonds, live, replacements) = state.solution
    flip = zeros(Int, length(state.solution.flips))
    bond = zeros(Int, length(replacements))
    for (i, group) in enumerate(groups)
        flip[group] .= i
    end
    for (i, component) in enumerate(bonds)
        bond[live[component.members]] .= -i
    end

    steps = _OrderStep[]
    seen = Set{Int}()
    replay_at = zeros(Int, length(replacements))
    pending = _Projection[]
    deferred = Int[]
    for e in edge_order
        length(state.faces.incident[e]) == 2 && continue
        empty!(pending)
        empty!(deferred)
        push!(pending, state.projections[_germ_id(e)])
        for p in pending
            _poll!(monitor)
            for u in _internal(p.tree)
                j = abs(p.refs[u])
                if !p.tree.fixed[u] && !isnothing(replacements[j])
                    iszero(replay_at[j]) || continue
                    replay_at[j] = -1
                    push!(deferred, j)
                    push!(pending, replacements[j])
                else
                    variable = p.tree.fixed[u] ? flip[j] : bond[j]
                    if !(variable in seen)
                        push!(seen, variable)
                        push!(steps, _OrderStep(variable, Int[], Int[]))
                    end
                end
            end
        end
        replay_at[deferred] .= length(steps)
        push!(last(steps).edges, e)
    end
    for j in reverse(eachindex(replay_at))
        i = replay_at[j]
        iszero(i) || push!(steps[i].replay, j)
    end
    return steps
end

# Every active choice is recoverable from an original germ order: collapse
# each incident subtree of its projection to one label, recursively doing the
# same for deferred definitions. Fixing the orientation of just the first
# such choice therefore removes simultaneous reversal without a seen table.
function _each_choice(visit, solution, flips, orders, variable, fix_orientation, monitor)
    if variable > 0
        for ε in (1, -1)
            for i in solution.groups[variable]
                flips[i] = ε*solution.flips[i]
            end
            visit() && return true
            fix_orientation && break
        end
        return false
    end
    component = solution.bonds[-variable]
    first_circle = solution.orders[solution.live[first(component.members)]]
    d = length(first_circle)
    # Keep the orientation containing the constructive first circle.
    j = findfirst(==(1), first_circle)
    direction = first_circle[mod1(j+1, d)] < first_circle[mod1(j-1, d)]
    return _each_circle(d, component.generators, monitor) do order
        fix_orientation && (order[2] < order[end]) != direction && return false
        _transport_circle!(view(orders, solution.live), component, order)
        return visit()
    end
end

# Visit each successor system once modulo simultaneous reversal. A visitor
# returning true ends the traversal. After the first witness, prune may reject
# a subtree using the nonzero sectors in the borrowed partial successor array.
function _each_rotation(visit, state, monitor=nothing; prune=nothing,
                        edge_order=eachindex(state.faces.incident))
    _poll!(monitor)
    visit(state.first.succ, state.first.links) && return true
    (; faces, actions, projections, solution) = state
    length(edge_order) == length(faces.incident) && isperm(edge_order) ||
        throw(ArgumentError("edge order must be a permutation of all edges"))
    steps = _order_steps(state, edge_order, monitor)
    isempty(steps) && return false
    length(steps) == 1 && first(steps).variable > 0 && return false

    flips, orders = copy(solution.flips), copy(solution.orders)
    succ = zeros(Int, length(faces.occurrences))
    for ids in faces.incident
        length(ids) == 2 && (succ[ids] = reverse(ids))
    end
    function extend(i)
        _poll!(monitor)
        step = steps[i]
        return _each_choice(solution, flips, orders, step.variable, i == 1, monitor) do
            for j in step.replay
                _poll!(monitor)
                orders[j] = _read_order(solution.replacements[j], flips, orders)
            end
            for e in step.edges
                _poll!(monitor)
                _edge_order!(succ, faces.incident[e], e, projections, flips, orders)
            end
            if isnothing(prune) || isempty(step.edges) || !prune(succ)
                if i < length(steps)
                    extend(i+1) && return true
                elseif succ != state.first.succ
                    result = _checked_rotation(faces, actions, copy(succ), monitor)
                    visit(result.succ, result.links) && return true
                end
            end
            for e in step.edges
                succ[faces.incident[e]] .= 0
            end
            return false
        end
    end
    return extend(1)
end
