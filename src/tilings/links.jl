import Graphs

# A left-right traversal starts from vertex 1. A shrink probe may disconnect
# the link, so test each component, including components not containing 1.
function _planar_link(link)
    for vertices in Graphs.connected_components(link)
        n = length(vertices)
        n < 5 && continue
        g = n == nv(link) ? link : first(Graphs.induced_subgraph(link, vertices))
        ne(g) > 3n - 6 && return false
        n > 5 && isnothing(_rigid_orders(n, Tuple.(collect(edges(g))))) && return false
    end
    return true
end

function _link_rejection(link, selected)
    Graphs.is_connected(link) || return :disconnected_rejections
    isempty(Graphs.articulation(link)) || return :articulation_rejections
    selected && !_planar_link(link) && return :planarity_rejections
    return nothing
end

# Collapse parallel corners only for these graph tests. The two germs of a
# quotient loop remain distinct. All rotations use the original multigraph.
function _simple_link(faces, v, index)
    star = faces.net.out[v]
    for (i, germ) in enumerate(star)
        index[_germ_id(germ)] = i
    end
    link = Graphs.SimpleGraph(length(star))
    for (a, b) in faces.corners[v]
        add_edge!(link, index[_germ_id(_germ(faces, a))], index[_germ_id(_germ(faces, b))])
    end
    return link
end

function _admissible_links(faces; selected::Bool, monitor=nothing)
    if any(ids -> length(ids) < 2, faces.incident)
        _count!(monitor, :coverage_rejections)
        return false
    end
    index = zeros(Int, 2 * length(faces.incident))
    for v in eachindex(faces.net.out)
        _poll!(monitor)
        reason = _link_rejection(_simple_link(faces, v, index), selected)
        if !isnothing(reason)
            _count!(monitor, reason)
            return false
        end
    end
    return true
end

# B is upward closed and only needed to decide when R must be evaluated.
# In particular, a disconnected *nonplanar* probe still fails L.
function _link_predicates(faces, monitor)
    covered = all(ids -> length(ids) >= 2, faces.incident)
    index = zeros(Int, 2 * length(faces.incident))
    for v in eachindex(faces.net.out)
        _poll!(monitor)
        link = _simple_link(faces, v, index)
        if !_planar_link(link)
            _count!(monitor, :planarity_rejections)
            return (; planar=false, covered=false, obstruction=v)
        end
        covered &= isnothing(_link_rejection(link, false))
    end
    return (; planar=true, covered, obstruction=0)
end
