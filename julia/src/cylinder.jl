"""
Cylinder: curvature, position and roughness of the captured bow shock against the shock-fitted one. Port of
python/cylinder.py.
"""
module Cylinder

using Printf
using ..Numerics, ..Fields, ..Reference, ..Style
import ..Shock

export measure

mid(v) = (v[2:end] .+ v[1:end-1]) ./ 2

"""
Everything about one run: exact flow `F`, shock points `P` and their angles `t`, normal displacement `d` from the
exact shock, cell height `h` there, curvature along the curve `(angle, κ)`, stand-off `delta`, curvature on the axis
`k2` and `k4` for two smoothing lengths, its scatter over the snapshots `wander`, `rough`, and the error `kl2` of the
curvature within 45 degrees.
"""
function measure(name; method=:area, ells=(0.2, 0.4))
    m = match(r"_M([\d.]+)", name)
    F = Fitted(m === nothing ? 6.0 : parse(Float64, m[1]))
    x, y, rho = densities(name)
    r = hypot.(x[1, :], y[1, :])
    h = interp(F.delta + 1, mid(r), diff(r))
    pts(q) = Shock.points(x, y, q; method)
    wander = std0([Shock.nose(pts(q))[2] for q in eachslice(rho; dims=3)])
    P = pts(mean(rho, 3))
    t = atan.(P[:, 2], -P[:, 1])
    d = [(s = (radius(F, t[i] + 1e-5) - radius(F, t[i] - 1e-5)) / 2e-5 / radius(F, t[i]);
          (hypot(P[i, 1], P[i, 2]) - radius(F, t[i])) / sqrt(1 + s^2)) for i in findall(<(F.tm), t)]
    X, Y, κ = Shock.curvature(P, ells[end])
    a = atan.(Y, -X)
    i = findall(<(deg2rad(45)), abs.(a))
    return (
        F=F, P=P, t=t, d=d, h=h, curve=(a, κ), delta=Shock.nose(P)[1],
        k2=Shock.nose(P, ells[1])[2], k4=Shock.nose(P, ells[2])[2], wander=wander,
        rough=Shock.roughness(P[t.<deg2rad(60), :]) / h,
        kl2=rms(κ[i] ./ kappa.(Ref(F), abs.(a[i])) .- 1),
    )
end

function row(io, name)
    m, l = measure(name), runlog(name)
    F = m.F
    @printf(io, "%-28s %.4f %+5.2f%%   %.4f %+6.1f%%   %.4f %+6.1f%%   %5.1f%%   %.3f   %.4f   %.0e   %.0f\n", name,
        m.delta, 100 * (m.delta / F.delta - 1), m.k4, 100 * (m.k4 / F.kappa0 - 1), m.k2, 100 * (m.k2 / F.kappa0 - 1),
        100 * m.kl2, m.rough, m.wander, l.residual, l.fallbacks)
end

const HEAD = "run                          stand-off  error   k0 l=0.4R  error   k0 l=0.2R  error  front 45deg  ripple   wander   residual  fallbacks"
const FLUX = ("hlle", "hllc")

function table(io=stdout)
    println(io, "Errors against the shock-fitted flow. Ripple: rms distance of the points from their smoothed curve, in")
    println(io, "radial cells. Wander: standard deviation of k0 (l = 0.4 R) over the snapshots of a run that is not steady.")
    println(io, "Front: rms relative error of the curvature within 45 degrees of the axis.\n")
    for (title, names) in (
        ("Schemes, fluxes and grids at Mach 6", ["cyl_$(r)_$(f)_$n" for r in keys(SC) for f in FLUX for n in (24, 48, 96)]),
        ("Limiters of MUSCL (the runs above use van Albada)", ["cyl_muscl_$(f)_48_$l" for l in ("minmod", "vanleer") for f in FLUX]),
        ("Mach number", ["cyl_$(r)_$(f)_48_M$M" for M in (4, 10, 20) for r in ("muscl", "teno") for f in FLUX]),
        ("Grid offset", ["cyl_$(r)_$(f)_48_d$k" for r in ("muscl", "teno") for f in FLUX for k in 1:7]),
    )
        println(io, title, "\n", HEAD)
        foreach(q -> row(io, q), filter(exists, names))
        println(io)
    end
    println(io, "Mean and standard deviation over eight grid offsets, Mach 6 (front and ripple as above)")
    println(io, "cells   scheme flux   locator      k0 l=0.4R          error    k0 l=0.2R          stand-off          front   ripple")
    for n in (24, 48), r in ("muscl", "teno"), f in FLUX, (method, label) in ((:area, "equal area"), (:mid, "midpoint"))
        m = [measure("cyl_$(r)_$(f)_$n" * (k > 0 ? "_d$k" : ""); method) for k in 0:7]
        a = [(mean(v), std1(v)) for v in ([getfield(q, s) for q in m] for s in (:k4, :k2, :delta, :kl2, :rough))]
        @printf(io, "%dx%-4d %-6s %s   %-12s %.4f +- %.4f  %+6.1f%%   %.4f +- %.4f   %.4f +- %.4f   %4.1f%%   %.2f\n", n, 5n, r, f,
            label, a[1]..., 100 * (a[1][1] / m[1].F.kappa0 - 1), a[2]..., a[3]..., 100 * a[4][1], a[5][1])
    end
end

"""Two panels, one per flux, that share the y axis."""
function pair(f; xlabel, ylabel)
    ax = [panel(f[1, i]; title=uppercase(fl), xlabel, ylabel=i == 1 ? ylabel : "") for (i, fl) in enumerate(FLUX)]
    linkyaxes!(ax...)
    return ax
end

function figures()
    F = Fitted(6.0)
    dashed = (color=:black, linewidth=1, linestyle=:dash)

    f = figure(6.6, 2.8)
    ax = pair(f; xlabel="shift of the grid, cells", ylabel="κ₀R")
    for (a, fl) in zip(ax, FLUX)
        for r in (:muscl, :teno)
            v = [measure("cyl_$(r)_$(fl)_48" * (k > 0 ? "_d$k" : "")).k4 for k in 0:7]
            scatterlines!(a, (0:7) ./ 8, v; SC[r]..., linewidth=1.2, markersize=7)
        end
        hlines!(a, F.kappa0; dashed..., label="shock-fitted")
        ylims!(a, 0.4, 0.475)
    end
    legend!(ax[1]; position=:ct, nbanks=2)
    savefig(f, "offsets")

    f = figure(6.6, 2.8)
    ax = pair(f; xlabel="angle from the front, degrees", ylabel="κR")
    for (a, fl) in zip(ax, FLUX)
        for r in (:muscl, :teno)
            t, κ = measure("cyl_$(r)_$(fl)_48").curve
            k = abs.(t) .< deg2rad(60)
            curve!(a, rad2deg.(t[k]), κ[k], r)
        end
        t = range(-60, 60; length=400)
        lines!(a, t, kappa.(Ref(F), deg2rad.(abs.(t))); dashed..., label="shock-fitted")
    end
    legend!(ax[1]; position=:cb)
    savefig(f, "curvature")

    f = figure(6.6, 2.8)
    ax = pair(f; xlabel="angle from the front, degrees", ylabel="normal displacement, cells")
    for (a, fl) in zip(ax, FLUX)
        for r in (:muscl, :teno)
            m = measure("cyl_$(r)_$(fl)_48")
            scatterlines!(a, rad2deg.(m.t[eachindex(m.d)]), m.d ./ m.h; SC[r]..., linewidth=1.2, markersize=4)
        end
        hlines!(a, 0; dashed...)
    end
    legend!(ax[1]; position=:rt)
    savefig(f, "displacement")

    f = figure(4, 2.9)
    a = panel(f[1, 1]; xlabel="Mach number", ylabel="κ₀R")
    m = range(3.5, 21; length=200)
    lines!(a, m, [1 / billig(v)[2] for v in m]; color=GREY, linestyle=:dot, label="Billig")
    rows = split.(readlines(joinpath(ROOT, "data", "reference", "shockfit_sweep.csv")), ",")
    col(name) = [parse(Float64, q[findfirst(==(name), rows[1])]) for q in rows[2:end]]
    k = col("Nz") .== 16 .&& 3.5 .<= col("M") .<= 20
    lines!(a, col("M")[k], col("kappa0")[k]; dashed..., label="shock-fitted")
    for (r, marker) in ((:muscl, :circle), (:teno, :rect))
        v = [measure("cyl_$(r)_hlle_48" * (M == 6 ? "" : "_M$M")).k4 for M in (4, 6, 10, 20)]
        Style.scatter!(a, [4, 6, 10, 20], v; color=:transparent, strokecolor=SC[r].color, strokewidth=1.3, marker, markersize=8, label="$(SC[r].label), HLLE")
    end
    legend!(a; position=:rb)
    savefig(f, "mach")

    f = figure(6.8, 3.4)
    for (i, (q, title)) in enumerate(("cyl_muscl_hlle_48" => "MUSCL, HLLE", "cyl_muscl_hllc_48" => "MUSCL, HLLC", "cyl_teno_hllc_48" => "TENO5, HLLC"))
        x, y, w = load(q)
        a = panel(f[1, i]; title, aspect=DataAspect(), limits=(-1.65, -0.35, 0, 1.9), xgridvisible=false, ygridvisible=false)
        im = cells!(a, x, y, w[1, :, :]; colorrange=(1, 6))
        t = range(0, F.tm; length=200)
        lines!(a, -radius.(Ref(F), t) .* cos.(t), radius.(Ref(F), t) .* sin.(t); color="#7fd6ff", linewidth=1, linestyle=:dash)
        i == 3 && Colorbar(f[1, 4], im; label="density, ρ/ρ∞", height=Style.Relative(0.8))
    end
    savefig(f, "fields")
end

main() = (table(); figures(); nothing)

end
