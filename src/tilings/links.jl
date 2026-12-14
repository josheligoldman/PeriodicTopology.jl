import Graphs

# Every germ must survive face selection. Removing corners cannot repair a
# disconnected link or a cut vertex: in a valid link each region traces a simple
# tile corner, so consecutive neighbors are joined even after deleting the germ.
# Nonplanarity, however, can disappear when optional faces are removed.
function _link_rejection(link, selected)
    Graphs.is_connected(link) || return :disconnected_rejections
    isempty(Graphs.articulation(link)) || return :articulation_rejections
    if selected
        n = nv(link)
        n >= 3 && ne(link) > 3n - 6 && return :planarity_rejections
        # Through five vertices the density check already excludes K₅.
        if n >= 6 && isnothing(_rigid_orders(n, Tuple.(collect(edges(link)))))
            return :planarity_rejections
        end
    end
    return nothing
end

# Search-only prefilter. Check coverage before collapsing parallel corners so a
# two-germ link with several parallel edges remains admissible. The rotations
# and final verifier always use the original labelled occurrences.
function _admissible_links(faces; selected::Bool, monitor=nothing)
    if any(ids -> length(ids) < 2, faces.incident)
        _count!(monitor, :coverage_rejections)
        return false
    end

    # Each signed edge ID belongs to one star. Keep the two germs of a
    # quotient self-loop distinct when numbering vertices of the simple link.
    origin = length(faces.incident) + 1
    index = Vector{Int}(undef, 2 * length(faces.incident) + 1)
    for (v, star) in enumerate(faces.net.out)
        _poll!(monitor)
        for (i, germ) in enumerate(star)
            index[origin + germ] = i
        end
        link = Graphs.SimpleGraph(length(star))
        for (a, b) in faces.corners[v]
            add_edge!(link, index[origin + _germ(faces, a)], index[origin + _germ(faces, b)])
        end
        reason = _link_rejection(link, selected)
        if !isnothing(reason)
            _count!(monitor, reason)
            return false
        end
    end
    return true
end
