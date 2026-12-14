# EXCLUDE FROM TESTING
# Included by ex62b_sinking.jl and docs/src/highlevel/dmplex.md, not run on its own.

"""
    vtk_merge_tensor(fname, names...)

Merge the 9 scalar arrays `name.0` … `name.8` of a `.vtu` file from PETSc's VTK
viewer into one 9-component array `name`, for each name given, and list them as
`Tensors` on `<PointData>` so that ParaView shows them as 3×3 tensors.
PETSc writes a field with more than 3 components as separate scalars.
The file is rewritten in place.
"""
function vtk_merge_tensor(fname::AbstractString, names::AbstractString...)
    for name in names
        vtk_merge_one_tensor(fname, name)
    end
    return nothing
end

function vtk_merge_one_tensor(fname::AbstractString, name::AbstractString)
    isfile(fname) || throw(ArgumentError("no file $fname"))
    raw = read(fname)

    # PETSc's VTK viewer writes the arrays as raw binary after <AppendedData ...>_
    appended = findfirst(b"<AppendedData", raw)
    appended === nothing &&
        throw(ArgumentError("$fname has no <AppendedData>: write it with PETSc's .vtu viewer"))
    gt  = findnext(isequal(UInt8('>')), raw, last(appended) + 1)
    sep = gt === nothing ? nothing : findnext(isequal(UInt8('_')), raw, gt + 1)
    sep === nothing &&
        throw(ArgumentError("$fname: <AppendedData> has no '_' before its binary data"))

    xml = String(raw[1:sep-1])
    bin = raw[sep+1:end]

    # Every block of binary data starts with its size in bytes
    hdr_type = contains(xml, "header_type=\"UInt64\"") ? UInt64 : UInt32
    hdr_size = sizeof(hdr_type)
    read_hdr(off) = Int(read(IOBuffer(bin[off+1:off+hdr_size]), hdr_type))

    pat = Regex("""<DataArray\\b[^>]*\\bName=\"$(name)\\.(\\d+)\"[^>]*/?>""")
    ms  = collect(eachmatch(pat, xml))
    length(ms) == 9 ||
        throw(ArgumentError("$fname has $(length(ms)) arrays named $name.k, expected 9"))

    entries = [(comp    = parse(Int, m[1]),
                xml_beg = m.offset,
                xml_end = m.offset + length(m.match) - 1,
                bin_off = parse(Int, match(r"offset=\"(\d+)\"", m.match)[1]))
               for m in ms]

    xml_first = minimum(e.xml_beg for e in entries)
    xml_last  = maximum(e.xml_end for e in entries)

    sorted   = sort(entries; by = e -> e.comp)
    offsets  = [e.bin_off for e in sorted]

    val_size = contains(ms[1].match, "Float64") ? 8 : 4
    RT       = val_size == 8 ? Float64 : Float32

    function read_scalar(off)
        nbytes = read_hdr(off)
        nvals  = nbytes ÷ val_size
        io     = IOBuffer(bin[off+hdr_size+1:off+hdr_size+nbytes])
        [read(io, RT) for _ in 1:nvals]
    end

    scalars = [read_scalar(off) for off in offsets]
    npoints = length(scalars[1])

    # One XML span and one binary span are replaced, so the 9 arrays must be
    # written one after the other, in component order, with nothing in between
    block = hdr_size + npoints * val_size
    xml_rest = replace(xml[xml_first:xml_last], pat => "")
    [e.comp for e in entries] == 0:8 && all(isspace, xml_rest) ||
        throw(ArgumentError("$fname: $name.0 … $name.8 are not listed one after the other"))
    offsets == offsets[1] .+ block .* (0:8) ||
        throw(ArgumentError("$fname: $name.0 … $name.8 are not stored one after the other"))

    merged = Vector{RT}(undef, npoints * 9)
    for i in 0:npoints-1, k in 0:8
        merged[i*9+k+1] = scalars[k+1][i+1]
    end

    buf = IOBuffer()
    write(buf, hdr_type(npoints * 9 * val_size))
    write(buf, merged)
    merged_block = take!(buf)

    last_off    = offsets[9]
    old_bin_end = last_off + hdr_size + npoints * val_size
    Δ           = length(merged_block) - (old_bin_end - offsets[1])

    new_bin  = vcat(bin[1:offsets[1]], merged_block, bin[old_bin_end+1:end])

    type_str = RT == Float64 ? "Float64" : "Float32"
    new_da   = "<DataArray Name=\"$name\" NumberOfComponents=\"9\"" *
               " type=\"$type_str\" format=\"appended\" offset=\"$(offsets[1])\"/>"

    # The arrays written after the merged one move by Δ bytes
    function shift_offset(s)
        off = parse(Int, match(r"\"(\d+)\"", s)[1])
        return off > last_off ? "offset=\"$(off + Δ)\"" : s
    end
    post_fixed = replace(xml[xml_last+1:end], r"offset=\"(\d+)\"" => shift_offset)

    function add_tensor(s)
        m = match(r"Tensors=\"([^\"]*)\"", s)
        m === nothing && return replace(s, "<PointData" => "<PointData Tensors=\"$name\"")
        return replace(s, m.match => "Tensors=\"$(m[1]) $name\"")
    end
    pre = replace(xml[1:xml_first-1], r"<PointData\b([^>]*)>" => add_tensor)

    open(fname, "w") do io
        write(io, pre)
        write(io, new_da)
        write(io, post_fixed)
        write(io, UInt8('_'))
        write(io, new_bin)
    end
    return nothing
end
