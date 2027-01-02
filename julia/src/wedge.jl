"""
Oblique shock on a ramp: the exact shock is straight, so every bit of measured curvature is an error. Port of
python/wedge.py.
"""
module Wedge

using Printf
using ..Numerics, ..Fields, ..Reference, ..Style
import ..Shock

const M, θ = 6.0, deg2rad(20)
const β = oblique(M, θ)[1]
const φ = β - θ   # between the shock and the ramp
const ELL = 0.1   # smoothing length in ramp lengths

mid(v) = (v[2:end] .+ v[1:end-1]) ./ 2
locate(rho, r) = Shock.locate_area(rho, r; polar=false, deg=0, gap=2, fit=4)

"""Distance along the exact shock and normal displacement from it, averaged over the snapshots."""
function points(name)
    x, y, rho = densities(name)
    rays = occursin("rays", name)
    lo, hi = rays ? (0.75, 1.2) : (0.55, 0.97) # away from the inflow or leading edge, and the outflow
    out = map(eachslice(rho; dims=3)) do q
        if rays
            s = mid(hypot.(x[:, 1], y[:, 1]))
            a = atan.(y[1, :], x[1, :])
            d = [s[i] * sin(locate(q[i, :], a) - φ) for i in eachindex(s)]
        else
            X = mid(x[:, 1])
            use = findall(>(0.5), X)
            X, Y = X[use], [locate(q[i, :], y[1, :]) for i in use]
            s = X .* cos(φ) .+ Y .* sin(φ)
            d = -X .* sin(φ) .+ Y .* cos(φ)
        end
        k = lo .< s .< hi .&& isfinite.(d)
        s[k], d[k]
    end
    n = minimum(length(o[1]) for o in out)
    return mean([o[1][end-n+1:end] for o in out]), mean([o[2][end-n+1:end] for o in out])
end

"""Errors of a run: angle, displacement and ripple in cells, false curvature."""
function measure(name)
    s, d = points(name)
    n = parse(Int, split(name, "_")[end])
    a, b = polyfit1(s, d)
    rest = d .- a .* s .- b
    f = SmoothingSpline(s, d, ELL^4 / 10)
    k = f.(range(s[1] + ELL / 2, s[end] - ELL / 2; length=400), 2)
    return (s=s, d=d, rest=rest, n=n, angle=rad2deg(a), shift=mean(d) * n, rough=std0(rest) * n, k=std0(k))
end

"""Wavelength below 0.3 with the largest amplitude in the ripple (a windowed Fourier transform of 1024 points)."""
function wavelength(s, rest; n=1024, pad=16384)
    t = range(s[1], s[end]; length=n)
    v = [interp(t[k], s, rest) * (0.5 - 0.5cospi(2 * (k - 1) / (n - 1))) for k in 1:n]
    L = (t[end] - t[1]) * pad / n
    modes = filter(m -> L / m < 0.3, 1:pad÷2)
    return L / modes[argmax([abs(sum(v[k] * cispi(-2m * (k - 1) / pad) for k in 1:n)) for m in modes])]
end

function table(io=stdout)
    @printf(io, "Mach %g, ramp %g deg: exact shock angle %.4f, to the ramp %.4f\n", M, rad2deg(θ), rad2deg(β), rad2deg(φ))
    println(io, "Displacement and ripple in cell lengths, curvature in 1/ramp length (exact: 0)\n")
    println(io, "grid  scheme  flux   n   angle error/deg  displacement   ripple    rms curvature   residual")
    for g in ("cart", "rays"), r in ("muscl", "teno"), f in ("hlle", "hllc"), n in (100, 200, 400)
        q = "wedge_$(g)_$(r)_$(f)_$n"
        m = measure(q)
        @printf(io, "%s  %-6s %s %4d  %+.4f        %+.3f        %.4f     %.4f        %.0e\n", g, r, f, n, m.angle, m.shift, m.rough, m.k, runlog(q).residual)
    end
    println(io, "\nWavelength of the ripple in units of the distance between grid-line crossings, h / tan(angle)")
    for r in ("muscl", "teno"), n in (200, 400)
        m = measure("wedge_cart_$(r)_hlle_$n")
        @printf(io, "%-6s %d: %.2f\n", r, n, wavelength(m.s, m.rest) * n * sin(φ))
    end
end

function figures()
    f = figure(6.4, 2.7)
    ax = [panel(f[1, i]; title=t, xlabel="distance along the shock", ylabel=i == 1 ? "departure from a line, cells" : "")
          for (i, t) in enumerate(("square cells, shock at 8.3°", "grid parallel to the shock"))]
    linkyaxes!(ax...)
    for (a, g) in zip(ax, ("cart", "rays")), r in (:muscl, :teno)
        m = measure("wedge_$(g)_$(r)_hlle_200")
        curve!(a, m.s, m.rest .* m.n, r; linewidth=1.3)
    end
    legend!(ax[1]; position=:lt)
    savefig(f, "wedge_ripple")

    f = figure(4.4, 3)
    N = (100, 200, 400)
    a = panel(f[1, 1]; xscale=log10, yscale=log10, yticks=([1e-4, 1e-2, 1], ["10⁻⁴", "10⁻²", "1"]), xticks=(collect(N), collect(string.(N))), xlabel="cells along the ramp", ylabel="false curvature")
    for (g, linestyle, t) in (("cart", :solid, "square"), ("rays", :dash, "parallel")), r in (:muscl, :teno)
        v = [measure("wedge_$(g)_$(r)_hlle_$n").k for n in N]
        scatterlines!(a, collect(N), v; linestyle, color=SC[r].color, label="$(SC[r].label), $t", markersize=6)
    end
    ylims!(a, 1e-4, 30)
    legend!(a; position=:lt, nbanks=2, labelsize=10)
    savefig(f, "wedge_curvature")
end

main() = (table(); figures(); nothing)

end
