#!/usr/bin/env julia
"""
Let the grid follow the shock without knowing the shock: run, measure the front, rebuild the grid, repeat. Port of
scripts/follow_shock.py.

    julia --project=julia julia/scripts/follow_shock.jl --scheme teno --mach 6 --passes 3 --offset 0 --jobs 2

Starts from the polar run of the same case, which has to be in data/fields/ or in --out. Every pass writes the front
it uses and the run to --out, and prints how far the new front is from the grid it was computed on. The exact solution
is not used. A front is the least-squares even polynomial of degree 6 in the angle, over 70 degrees on both sides.
"""
module FollowShock

using DGSA, Printf
using DGSA.Numerics, DGSA.Fields
include("run_cases.jl")
using .RunCases: options, SOLVER

const TM, DEG = deg2rad(70), 6
const REC = Dict("muscl" => (1, 20000), "teno" => (4, 12000))

"""Chebyshev coefficients of the shock radius minus one."""
function fit(x, y, rho)
    P = DGSA.Shock.points(x, y, rho)
    t, r = atan.(P[:, 2], -P[:, 1]), hypot.(P[:, 1], P[:, 2])
    i = t .< TM
    c = chebvander([-t[i]; t[i]] ./ TM, DEG) \ ([r[i]; r[i]] .- 1)
    c[2:2:end] .= 0
    return c
end

"""Name of pass `p` (0: polar grid) at the grid offset k/8."""
name(scheme, M, k, p) =
    "cyl_$(scheme)_hlle_48" * (p == 0 ? "" : "_p$p") * (k == 0 ? "" : "_d$k") * (M == 6 ? "" : @sprintf("_M%g", M))

"""Solver arguments of a pass that follows the front in the file `shape`."""
function arguments(scheme, M, k, shape)
    rec, it = REC[scheme]
    a = ["case=cyl", "rec=$rec", "flux=1", "n=48", "it=$it", "tol=1e-6", "shape=$shape"]
    M == 6 || push!(a, @sprintf("M=%g", M))
    k == 0 || push!(a, "off=$(k / 8)")
    return a
end

function chain(scheme, M, k, passes, out)
    old = nothing
    for p in 1:passes
        last = name(scheme, M, k, p - 1)
        dir = isfile(joinpath(out, "$last.bin")) ? out : joinpath(ROOT, "data", "fields")
        x, y, rho = densities(last; dir)
        c = fit(x, y, mean(rho, 3))
        q = name(scheme, M, k, p)
        shape = joinpath(out, "$q.front")
        write(shape, join([TM; c], "\n") * "\n")
        old === nothing || @printf("%s: front moved by at most %.1e R\n", q, maximum(abs(chebval(t, c .- old)) for t in range(0, 1; length=101)))
        old = c
        RunCases.run_case((name=q, args=arguments(scheme, M, k, shape)), out)
    end
end

function main(args)
    o = options(args, (), ("scheme", "mach", "offset", "passes", "jobs", "out"))
    num(T, k, d) = parse.(T, get(o, k, [d]))
    out = abspath(get(o, "out", [joinpath(ROOT, "data", "rerun")])[end])
    mkpath(out)
    todo = [(s, M, k) for M in num(Float64, "mach", "6") for k in num(Int, "offset", "0") for s in get(o, "scheme", ["muscl", "teno"])]
    asyncmap(z -> chain(z..., num(Int, "passes", "2")[end], out), todo; ntasks=num(Int, "jobs", "1")[end])
    return 0
end

end

abspath(PROGRAM_FILE) == @__FILE__() && exit(FollowShock.main(ARGS))
