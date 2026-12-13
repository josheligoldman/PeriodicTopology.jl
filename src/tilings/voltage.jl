# A signed edge ID specifies both the edge orbit and the direction of travel.
# A path of these IDs and its starting translation determine the whole lift,
# even for loops, parallel quotient edges and repeated visits to a vertex orbit.
const _Offset = SVector{3,Int}

struct _VoltageGraph
    graph::PeriodicGraph{3}
    edges::Vector{PeriodicEdge{3}}
    out::Vector{Vector{Int}}
    tree::BitVector
    paths::Vector{Vector{Int}}
end

function _step(net::_VoltageGraph, id::Int)
    e = net.edges[abs(id)]
    return id > 0 ? (e.src, e.dst.v, e.dst.ofs) : (e.dst.v, e.src, -e.dst.ofs)
end

function _VoltageGraph(g::PeriodicGraph{3})
    nv(g) > 0 || throw(ArgumentError("empty net"))
    out = [Int[] for _ in vertices(g)]
    paths = [Int[] for _ in vertices(g)]
    net = _VoltageGraph(g, collect(edges(g)), out, falses(ne(g)), paths)
    for (i, e) in enumerate(net.edges)
        push!(out[e.src], i)
        push!(out[e.dst.v], -i)
    end
    seen = falses(nv(g))
    seen[1] = true
    queue = [1]
    for u in queue, id in out[u]
        _, v, _ = _step(net, id)
        seen[v] && continue
        net.tree[abs(id)] = true
        paths[v] = [paths[u]; id]
        push!(queue, v)
        seen[v] = true
    end
    all(seen) || throw(ArgumentError("disconnected quotient"))
    return net
end

# The least edge can occur several times, each at a different translation.
# Start on that edge in its positive direction and compare all such starts.
function _ring_key(word::Vector{Int})
    first = minimum(abs, word)
    n = length(word)
    best = Int[]
    for (i, id) in enumerate(word)
        abs(id) == first || continue
        d = sign(id)
        candidate = [d * word[mod1(i + d*j, n)] for j in 0:n-1]
        if isempty(best) || candidate < best
            best = candidate
        end
    end
    return best
end
