_file_error(line, message) = throw(ArgumentError("line $line: $message"))

function _insert_entry!(entries, name, value, line)
    haskey(entries, name) && _file_error(line, "duplicate entry name $(repr(name))")
    entries[name] = value
end

# Keep each quoted field intact, including any embedded whitespace or '#'.
function _cgd_fields(line, number)
    fields = String[]
    for m in eachmatch(r"\"[^\"]*\"(?=\s|#|$)|#[^\n]*|[^\s#]+", line)
        token = m.match
        startswith(token, '#') && break
        if startswith(token, '"') && endswith(token, '"') && count(==('"'), token) == 2
            push!(fields, chop(token; head=1, tail=1))
        elseif occursin('"', token)
            _file_error(number, "invalid quoted field")
        else
            push!(fields, token)
        end
    end
    return fields
end

# CGD vertex labels need not start at one. Sorting keeps the numbering of
# graphs written by write_cgd, even if edges arrive in a different order.
function _cgd_graph(rows, ::Val{D}) where D
    labels = sort!(unique([row[i] for row in rows for i in 1:2]))
    index = Dict(v => i for (i, v) in enumerate(labels))
    return PeriodicGraph([PeriodicEdge(index[row[1]], index[row[2]],
                                       ntuple(i -> row[i+2], D)) for row in rows])
end

"""
    read_cgd(source) -> Dict{String,PeriodicGraph}

Read 2D or 3D CGD `PERIODIC_GRAPH` blocks from a path or open stream. Vertex
labels are integers, numbered consecutively in increasing order on input.
Unnamed blocks get names `unnamed_1`, `unnamed_2`, etc. Duplicate names and
unsupported block types raise `ArgumentError`.
"""
read_cgd(path::AbstractString) = open(read_cgd, path)

function read_cgd(io::IO)
    graphs = Dict{String,PeriodicGraph}()
    rows = Vector{Int}[]
    start = unnamed = 0
    name = nothing
    in_edges = false
    for (line, text) in enumerate(eachline(io))
        fields = _cgd_fields(text, line)
        isempty(fields) && continue
        tag = uppercase(first(fields))
        if start == 0
            tag == "PERIODIC_GRAPH" && length(fields) == 1 ||
                _file_error(line, "expected PERIODIC_GRAPH, got $(repr(text))")
            start = line
        elseif tag == "END"
            length(fields) == 1 || _file_error(line, "unexpected data after END")
            isempty(rows) && _file_error(line, "PERIODIC_GRAPH has no edges")
            if isnothing(name)
                unnamed += 1
                name = "unnamed_$unnamed"
            end
            graph = _cgd_graph(rows, Val(length(first(rows)) - 2))
            _insert_entry!(graphs, name, graph, start)
            empty!(rows)
            start = 0
            name = nothing
            in_edges = false
        elseif tag in ("NAME", "ID")
            isnothing(name) || _file_error(line, "multiple names for one graph")
            name = join(fields[2:end], ' ')
            isempty(strip(name)) && _file_error(line, "empty graph name")
            in_edges = false
        else
            if tag in ("EDGE", "EDGES", "BOND", "BONDS")
                in_edges = true
                popfirst!(fields)
                isempty(fields) && continue
            end
            in_edges || _file_error(line, "expected NAME, EDGES or END")
            length(fields) in (4, 5) || _file_error(line, "expected two vertices and a 2D or 3D offset")
            isempty(rows) || length(fields) == length(first(rows)) ||
                _file_error(line, "inconsistent edge dimensions")
            row = map(fields) do field
                value = tryparse(Int, field)
                isnothing(value) && _file_error(line, "expected an integer, got $(repr(field))")
                value
            end
            row[1] == row[2] && all(iszero, row[3:end]) && _file_error(line, "zero-offset loop")
            push!(rows, row)
        end
    end
    start == 0 || _file_error(start, "missing END for PERIODIC_GRAPH")
    return graphs
end

# Both kinds of CGD blocks use the same naming and collection conventions.
function _write_header(io, kind, name::AbstractString)
    (isempty(strip(name)) || occursin(r"[\r\n\"]", name)) &&
        throw(ArgumentError("invalid CGD name $(repr(name))"))
    quoted = occursin(r"[\s#]|^[+.\d-]", name)
    println(io, kind)
    println(io, "  NAME ", quoted ? "\"$name\"" : name)
end

function _write_entries(writer, io, entries)
    all(k -> k isa AbstractString, keys(entries)) ||
        throw(ArgumentError("CGD entry names must be strings"))
    for (i, name) in enumerate(sort!(collect(keys(entries))))
        i > 1 && println(io)
        writer(io, entries[name]; name)
    end
    return nothing
end

# Don't replace a previous export if a later block fails validation.
function _write_file(writer, path, data; kwargs...)
    mktemp(dirname(abspath(path))) do tmp, io
        writer(io, data; kwargs...)
        close(io)
        Base.Filesystem.rename(tmp, path)
    end
    return nothing
end

"""
    write_cgd(destination, graph; name="unnamed_1")
    write_cgd(destination, graphs::AbstractDict)

Write one 2D or 3D periodic graph or a dictionary of graphs to a CGD path
or stream. Dictionary keys become block names in sorted order. CGD edge
lists cannot represent isolated vertices.
"""
write_cgd(path::AbstractString, data; kwargs...) = _write_file(write_cgd, path, data; kwargs...)
write_cgd(io::IO, graphs::AbstractDict) = _write_entries(write_cgd, io, graphs)

function write_cgd(io::IO, graph::PeriodicGraph{D}; name="unnamed_1") where D
    D in (2, 3) || throw(ArgumentError("CGD requires 2D or 3D edge offsets"))
    ne(graph) > 0 && all(v -> degree(graph, v) > 0, vertices(graph)) ||
        throw(ArgumentError("CGD requires edges and cannot represent isolated vertices"))
    _write_header(io, "PERIODIC_GRAPH", name)
    println(io, "  EDGES")
    for e in edges(graph)
        println(io, "    ", e.src, ' ', e.dst.v, ' ', join(e.dst.ofs, ' '))
    end
    println(io, "END")
    return nothing
end
