"""Read solver output. Port of python/fields.py."""
module Fields

export ROOT, load, densities, runlog, exists, data_dir, read_npz

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

"""Folder with the fields: `RUN_DIR` from the environment, or the stored results."""
data_dir() = get(ENV, "RUN_DIR", joinpath(ROOT, "data", "fields"))
log_dir() = get(ENV, "RUN_DIR", joinpath(ROOT, "data", "logs"))

"""Bytes of a file, unpacked with the `xz` program if only the packed one is there; `nothing` if neither is."""
function readraw(name, ending, dir=data_dir())
    f = joinpath(dir, "$name.$ending")
    isfile(f * ".xz") && return read(`xz -dc $f.xz`)
    return isfile(f) ? read(f) : nothing
end

"""Node coordinates `x[i, j]`, `y[i, j]` and cell averages `w[k, i, j]` (density, u, v, pressure) of the last step."""
function load(name; dir=data_dir())
    b = readraw(name, "bin", dir)
    b === nothing && error("no field for $name in $dir")
    ni, nj = Int.(reinterpret(Int32, b[1:8]))
    v = reinterpret(Float64, b[9:end])
    N = (ni + 1) * (nj + 1)
    x = reshape(collect(v[1:N]), ni + 1, nj + 1)
    y = reshape(collect(v[N+1:2N]), ni + 1, nj + 1)
    return x, y, reshape(collect(v[2N+1:2N+4ni*nj]), 4, ni, nj)
end

"""`x`, `y` and the density snapshots `rho[i, j, k]`; a converged run has one, its final field."""
function densities(name; dir=data_dir())
    x, y, w = load(name; dir)
    b = readraw(name, "snap", dir)
    b === nothing && return x, y, w[1, :, :][:, :, :]
    return x, y, reshape(Float64.(reinterpret(Float32, b)), size(w, 2), size(w, 3), :)
end

"""Steps, residual and fallbacks from the summary the solver printed."""
function runlog(name)
    s = read(joinpath(log_dir(), "$name.txt"), String)
    get_(k) = parse(Float64, match(Regex("$k=(\\S+)"), s)[1])
    return (it=get_("it"), residual=get_("residual"), fallbacks=get_("fallbacks"))
end

exists(name) = any(isfile(joinpath(data_dir(), name * e)) for e in (".bin", ".bin.xz"))

"""Arrays of an uncompressed NumPy `.npz` file, in Julia's order of indices."""
function read_npz(file)
    b = read(file)
    u16(i) = Int(b[i]) | Int(b[i+1]) << 8
    u32(i) = u16(i) | u16(i + 2) << 16
    e = findlast(i -> u32(i) == 0x06054b50, 1:length(b)-21) # end of the central directory
    n, p = u16(e + 10), u32(e + 16) + 1
    out = Dict{String,Array{Float64}}()
    for _ in 1:n
        u16(p + 10) == 0 || error("$file is compressed")
        len, nl, xl, cl, off = u32(p + 24), u16(p + 28), u16(p + 30), u16(p + 32), u32(p + 42)
        name = String(b[p+46:p+45+nl])
        a = off + 1 + 30 + u16(off + 27) + u16(off + 29) # start of the .npy data
        d = b[a:a+len-1]
        hl = Int(d[9]) | Int(d[10]) << 8
        h = String(d[11:10+hl])
        T = occursin("<f8", h) ? Float64 : occursin("<i8", h) ? Int64 : error("unknown type in $name")
        shape = Tuple(parse(Int, m.match) for m in eachmatch(r"\d+", match(r"'shape': \((.*?)\)", h)[1]))
        v = collect(reinterpret(T, d[11+hl:end]))
        out[replace(name, ".npy" => "")] =
            length(shape) < 2 ? float.(v) : permutedims(reshape(float.(v), reverse(shape)), length(shape):-1:1)
        p += 46 + nl + xl + cl
    end
    return out
end

end
