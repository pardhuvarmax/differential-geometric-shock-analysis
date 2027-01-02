"""
Plane shock moving at an angle to the grid (T3): the exact front is straight, so any shape is an error. Port of
python/rotated.py.

Part 1 turns a Mach 6 shock to five angles. Part 2 sends it through gas with weak random disturbances and watches
whether its ripple grows (odd-even decoupling). Part 3 turns Sod's problem and compares the whole profile.
"""
module Rotated

using Printf
using ..Numerics, ..Fields, ..Riemann, ..Style
import ..Shock

const ANGLES = (var"0"=(0, 1), var"8"=(1, 7), var"18"=(1, 3), var"27"=(1, 2), var"45"=(1, 1))
const MS = 6.0
const ELL = 0.1 # smoothing length, in units of the domain length 1

"""Cosine and sine of the angle in the name of a run."""
function direction(name)
    a, b = ANGLES[Symbol(split(name, "_")[2])]
    return b / hypot(a, b), a / hypot(a, b)
end

"""Normal displacement of the front from its exact place `d[row, time]`, the positions along it, cells per length."""
function fronts(name, x0, times)
    ca, sa = direction(name)
    x, y, rho = densities(name)
    Y = (y[1, 2:end] .+ y[1, 1:end-1]) ./ 2
    d = [Shock.locate_area(rho[:, j, k], x[:, 1]; polar=false, deg=0) * ca + Y[j] * sa - x0 * ca - MS * times[k]
         for j in eachindex(Y), k in eachindex(times)]
    return d, Y ./ ca, 1 / (x[2, 1] - x[1, 1])
end

"""Root-mean-square curvature of a front that repeats itself over the height of the domain."""
function curvature(d, s)
    H = (s[2] - s[1]) * length(s)
    f = SmoothingSpline(reduce(vcat, [s .+ k * H for k in -2:2]), repeat(d, 5), ELL^4 / 10)
    return rms(f.(s, 2))
end

"""Lead and ripple in cells, and curvature, averaged over the snapshots."""
function rotated(name)
    d, s, n = fronts(name, 0.9, [0.1 * (0.5 + 0.05k) for k in 1:10])
    return mean(d) * n, mean(std0.(eachcol(d))) * n, mean([curvature(v, s) for v in eachcol(d)])
end

"""Distance travelled, ripple and lead over the exact front, all in cells."""
function growth(name)
    T = [8.5 / MS * k / 20 for k in 1:20]
    d, _, n = fronts(name, 0.5, T)
    return MS .* T .* n, std0.(eachcol(d)) .* n, mean.(eachcol(d)) .* n
end

"""L1 density error of Sod's problem per unit length of the front."""
function sod_error(name)
    ca, sa = direction(name)
    x, y, w = load(name)
    X, Y = (x[2:end, 1] .+ x[1:end-1, 1]) ./ 2, (y[1, 2:end] .+ y[1, 1:end-1]) ./ 2
    L, R, t = PROBLEMS.sod
    e = Riemann.density(L, R, [((a - 1.2) * ca + b * sa) / t for a in X, b in Y])
    return sum(abs, w[1, :, :] .- e) / length(Y) * (x[2, 1] - x[1, 1]) * ca
end

nanmax(v) = maximum(filter(!isnan, v))

function table(io=stdout)
    println(io, "Mach 6 shock at an angle to the grid. Lead: distance ahead of the exact front, ripple: standard deviation")
    println(io, "along the front, both in cells. Curvature: rms, in units of 1 / domain length, smoothing length 0.1\n")
    println(io, "angle scheme flux     n=50: lead  ripple  curvature   n=100: lead  ripple  curvature   n=200: lead  ripple  curvature")
    for k in keys(ANGLES), r in keys(SC), f in ("hlle", "hllc")
        v = [rotated("rotated_$(k)_$(r)_$(f)_$n") for n in (50, 100, 200)]
        @printf(io, "%3s   %-6s %s  %s\n", k, r, f, join((@sprintf("%12.3f %7.4f %9.1e ", q...) for q in v), "  "))
    end
    println(io, "\nRipple in cells after the shock has crossed gas with random density disturbances\n")
    println(io, "run                         noise    at 85 cells  at 425  at 850  largest   lead at 850")
    names = [("oddeven_$(k)_$(r)_$f", "1e-3") for k in (0, 8, 45) for r in keys(SC) for f in ("hlle", "hllc")]
    append!(names, [("oddeven_0_$(r)_hllc_$q", z) for r in (:first, :muscl, :teno) for (q, z) in (("weak", "1e-5"), ("none", "0"))])
    for (q, z) in names
        _, v, l = growth(q)
        @printf(io, "%-27s %-5s    %.1e      %.1e  %.1e  %.1e   %.2f\n", q, z, v[2], v[10], v[20], nanmax(v), l[20])
    end
    println(io, "\nSod's problem at an angle, L1 density error per unit length of the front")
    println(io, "angle   MUSCL 100   200    order    TENO5 100   200    order")
    for k in keys(ANGLES)
        e = [[sod_error("rotsod_$(k)_$(r)_hllc_$n") for n in (100, 200)] for r in (:muscl, :teno)]
        @printf(io, "%3s    %s\n", k, join((@sprintf("%.2e %.2e  %.2f   ", a, b, log2(a / b)) for (a, b) in e), "   "))
    end
end

function figures()
    f = figure(6.6, 3.3)
    ax = [panel(f[1, i]; title=t, xlabel="distance travelled, cells", ylabel=i == 1 ? "ripple of the front, cells" : "", yscale=log10,
              yticks=([1e-6, 1e-4, 1e-2, 1], ["10⁻⁶", "10⁻⁴", "10⁻²", "1"]))
          for (i, t) in enumerate(("shock along the grid lines", "shock turned by 8.1°"))]
    for (a, k) in zip(ax, (0, 8)), r in (:first, :muscl, :teno), fl in ("hllc", "hlle")
        c, v, _ = growth("oddeven_$(k)_$(r)_$fl")
        ok = isfinite.(v)
        label = "$(SC[r].label), $(uppercase(fl))"
        y = max.(v[ok], 1e-6)
        fl == "hllc" ? curve!(a, c[ok], y, r; label) : scatterlines!(a, c[ok], y; color=SC[r].color, label, linewidth=1, markersize=4)
    end
    foreach(a -> ylims!(a, 1e-6, 30), ax)
    Legend(f[2, 1:2], ax[1]; nbanks=2, orientation=:horizontal, tellheight=true, framevisible=false, labelsize=11)
    savefig(f, "oddeven")

    f = figure(6.6, 2.7)
    ax = [panel(f[1, i]; ylabel, xlabel="angle between shock and grid, degrees") for (i, ylabel) in enumerate(("lead, cells", "ripple, thousandths of a cell"))]
    angle = [rad2deg(atan(ANGLES[k]...)) for k in keys(ANGLES)]
    for r in keys(SC)
        v = [rotated("rotated_$(k)_$(r)_hllc_100") for k in keys(ANGLES)]
        scatterlines!(ax[1], angle, getindex.(v, 1); SC[r]..., markersize=6)
        scatterlines!(ax[2], angle, 1e3 .* getindex.(v, 2); SC[r]..., markersize=6)
    end
    foreach(a -> ylims!(a; low=0), ax)
    legend!(ax[1]; position=:rc, nbanks=2, labelsize=10)
    savefig(f, "rotated")

    f = figure(6.8, 2.2)
    for (k, (q, title)) in enumerate(("oddeven_0_first_hllc" => "first order, HLLC", "oddeven_0_teno_hllc" => "TENO5, HLLC", "oddeven_0_teno_hlle" => "TENO5, HLLE"))
        x, y, w = load(q)
        i = 900 # the exact place of the shock at the end
        a = panel(f[1, k]; title, xlabel="x", aspect=DataAspect(), xgridvisible=false, ygridvisible=false)
        cells!(a, x[i-29:i+31, :], y[i-29:i+31, :], w[1, i-29:i+30, :]; colorrange=(1, 5.6))
    end
    savefig(f, "oddeven_fields")
end

main() = (table(); figures(); nothing)

end
