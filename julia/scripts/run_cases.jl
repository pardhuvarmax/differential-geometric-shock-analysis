#!/usr/bin/env julia
"""
Run cases from cases/cases.txt with the solver. Port of scripts/run_cases.py; needs Julia only, no packages.

    julia julia/scripts/run_cases.jl --list
    julia julia/scripts/run_cases.jl --group wedge --jobs 2
    julia julia/scripts/run_cases.jl --name cyl_teno_hlle_24 --check     rerun and compare with the stored field
    julia julia/scripts/run_cases.jl --all --jobs 4 --check

Output goes to data/rerun/ or to --out. The stored results are never overwritten, and a case that already has output
there is skipped. --check compares byte for byte and needs the same compiler flags as the Makefile.
"""
module RunCases

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SOLVER = joinpath(ROOT, "bin", "dgsa")

"""Name, group and solver arguments of every case, in the order of the file."""
function read_cases()
    lines = filter(s -> !isempty(strip(s)) && s[1] != '#', readlines(joinpath(ROOT, "cases", "cases.txt")))
    return [(name=String(a), group=String(b), args=String.(split(c))) for (a, b, c) in (strip.(split(s, "|")) for s in lines)]
end

"""Whether a new run equals the stored one; `nothing` if there is none."""
function compare(name, stem, text)
    if startswith(name, "vortex")
        ref = joinpath(ROOT, "data", "logs", "$name.txt")
        return isfile(ref) ? read(ref, String) == text : nothing
    end
    ref = joinpath(ROOT, "data", "fields", "$name.bin.xz")
    return isfile(ref) ? read(`xz -dc $ref`) == read(stem * ".bin") : nothing
end

"""Run one case; returns whether it went well."""
function run_case(c, out; check=false)
    stem = joinpath(out, c.name)
    isfile(stem * ".txt") && return true
    io = IOBuffer()
    p = run(pipeline(ignorestatus(addenv(Cmd(`$SOLVER $(c.args) out=$stem`; dir=ROOT), "OMP_NUM_THREADS" => "1")); stdout=io))
    text = replace(String(take!(io)), stem => c.name)
    ok, note = success(p) && !occursin("NaN", text), ""
    if !ok
        note = "  FAILED"
    elseif check
        same = compare(c.name, stem, text)
        ok = same !== false
        note = same === nothing ? "  no stored result" : same ? "  identical" : "  DIFFERS"
    end
    write(stem * ".txt", text) # last, so that an interrupted run is repeated
    println(isempty(strip(text)) ? c.name : last(split(strip(text), "\n")), note)
    return ok
end

"""Options as a dictionary of lists; `flags` take no value."""
function options(args, flags, known)
    o = Dict{String,Vector{String}}()
    i = 1
    while i <= length(args)
        k = replace(args[i], r"^--" => "")
        startswith(args[i], "--") && k in (flags..., known...) || error("unknown option $(args[i])")
        k in flags || i < length(args) || error("--$k needs a value")
        push!(get!(o, k, String[]), k in flags ? "" : args[i+=1])
        i += 1
    end
    return o
end

function main(args)
    o = options(args, ("all", "list", "check"), ("group", "name", "jobs", "out"))
    cases = read_cases()
    if haskey(o, "list")
        foreach(g -> println(rpad(g, 12), " ", count(c -> c.group == g, cases)), unique(c.group for c in cases))
        return 0
    end
    todo = filter(c -> haskey(o, "all") || c.name in get(o, "name", []) || c.group in get(o, "group", []), cases)
    isempty(todo) && error("no cases selected; use --all, --group or --name (see --list)")
    isfile(SOLVER) || error("solver not built; run make first")
    out = abspath(get(o, "out", [joinpath(ROOT, "data", "rerun")])[end])
    mkpath(out)
    ok = asyncmap(c -> run_case(c, out; check=haskey(o, "check")), todo; ntasks=parse(Int, get(o, "jobs", ["1"])[end]))
    all(ok) || println("problems: ", join((c.name for c in todo[.!ok]), " "))
    return all(ok) ? 0 : 1
end

end

abspath(PROGRAM_FILE) == @__FILE__() && exit(RunCases.main(ARGS))
