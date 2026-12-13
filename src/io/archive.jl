struct ArchiveEntry
    graph::PeriodicGraph
    key::String
    version::String
    id::String
    checksum::Union{Nothing,String}
    ref::String
    desc::String
    attributes::Dict{String,String}
end

function _archive_graph(key, line)
    fields = split(key)
    d = tryparse(Int, first(fields))
    d in (2, 3) || _file_error(line, "expected a 2D or 3D Systre key")
    n, remainder = divrem(length(fields) - 1, d + 2)
    n > 0 && remainder == 0 || _file_error(line, "incomplete Systre key")

    # PeriodicGraph allocates up to the largest vertex number. Check the
    # one-based Systre indices before passing the key to its constructor.
    for i in 2:d+2:length(fields), j in (i, i+1)
        vertex = tryparse(Int, fields[j])
        !isnothing(vertex) && 1 <= vertex <= 2n ||
            _file_error(line, "invalid Systre vertex number $(fields[j])")
    end
    try
        return PeriodicGraph(key)
    catch err
        err isa ArgumentError || err isa PeriodicGraphs.LoopException || rethrow()
        _file_error(line, "invalid Systre key ($(sprint(showerror, err)))")
    end
end

function _archive_entry(fields, name, line)
    key = pop!(fields, "key", "")
    version = pop!(fields, "version", "")
    isempty(key) && _file_error(line, "missing Systre key for $name")
    isempty(version) && _file_error(line, "missing Systre version for $name")
    checksum = pop!(fields, "checksum", nothing)
    if !isnothing(checksum)
        # Graph construction can reverse loop offsets and reorder edges.
        # The digest covers the original key, version and ID, with no final LF.
        digest = bytes2hex(md5("$key\n$version\n$name"))
        lowercase(checksum) == digest || _file_error(line, "Systre checksum mismatch for $name")
    end
    graph = _archive_graph(key, line)
    ref = pop!(fields, "ref", "")
    desc = pop!(fields, "desc", "")
    return ArchiveEntry(graph, key, version, name, checksum, ref, desc, fields)
end

"""
    read_arc(source; metadata=false)

Read a Systre archive from a path or stream. Return a `Dict{String,PeriodicGraph}`
keyed by structure ID. Verify each supplied checksum against the original key.
Missing IDs get names `unnamed_1`, `unnamed_2`, etc. Duplicate names are errors.

With `metadata=true` each value has fields `graph`, `key`, `version`, `id`,
`checksum` (`nothing` if absent), `ref`, `desc` and `attributes` for extra tags.
"""
read_arc(path::AbstractString; kwargs...) = open(io -> read_arc(io; kwargs...), path)

function read_arc(io::IO; metadata::Bool=false)
    entries = metadata ? Dict{String,ArchiveEntry}() : Dict{String,PeriodicGraph}()
    fields = Dict{String,String}()
    start = unnamed = 0
    for (line, text) in enumerate(eachline(io))
        text = strip(text)
        (isempty(text) || startswith(text, '#')) && continue
        isempty(fields) && (start = line)
        parts = split(text; limit=2)
        tag = lowercase(first(parts))
        if tag == "end"
            length(parts) == 1 || _file_error(line, "unexpected data after end")
            name = pop!(fields, "id", "")
            if isempty(name)
                unnamed += 1
                name = "unnamed_$unnamed"
            end
            entry = _archive_entry(fields, name, start)
            _insert_entry!(entries, name, metadata ? entry : entry.graph, start)
            fields = Dict{String,String}()
        else
            haskey(fields, tag) && _file_error(line, "duplicate archive field $tag")
            fields[tag] = length(parts) == 1 ? "" : strip(parts[2])
        end
    end
    isempty(fields) || _file_error(start, "missing end for Systre entry")
    return entries
end
