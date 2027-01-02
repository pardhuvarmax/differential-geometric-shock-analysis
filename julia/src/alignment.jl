"""
Why is the captured bow shock too flat at the nose? Grids that follow the shock against the polar grid. Port of
python/alignment.py.

Every line is a mean over four positions of the shock in its cell. The grid that follows the exact front is the
diagnosis; grids with a wrong front test whether the shock copies the grid; a front taken from a first run needs no
reference.
"""
module Alignment

using Printf
using ..Numerics, ..Fields, ..Style, ..Cylinder

export group

const K = ("", "_d2", "_d4", "_d6")

"""Means over the grid positions: nose error, its scatter and front error in percent, stand-off error, displacement."""
function group(stem, ending=""; method=:area)
    m = [measure(stem * k * ending; method) for k in K]
    F = m[1].F
    k = [q.k4 for q in m] ./ F.kappa0 .- 1
    d = mean([interp.(deg2rad.((2, 20, 40, 55)), Ref(q.t[eachindex(q.d)]), Ref(q.d)) |> collect for q in m])
    return (nose=100 * mean(k), sd=100 * std1(k), front=100 * mean([q.kl2 for q in m]),
        delta=100 * (mean([q.delta for q in m]) / F.delta - 1), d=1e3 * d, m=m)
end

function show_(io, label, stem, ending="")
    g, h = group(stem, ending), group(stem, ending; method=:mid)
    @printf(io, "%-44s %+5.1f +-%4.1f  %5.1f   %+5.2f   %s     %+5.1f +-%4.1f  %5.1f\n", label, g.nose, g.sd, g.front, g.delta,
        join((@sprintf("%5.1f", v) for v in g.d), " "), h.nose, h.sd, h.front)
end

function table(io=stdout)
    println(io, "Errors in percent against the shock-fitted flow. Displacement: outward, in thousandths of the radius.\n")
    println(io, " "^44, "equal-area locator                                              midpoint locator")
    println(io, rpad("grid, scheme", 44), " nose          front   stand-off  displacement at 2, 20, 40, 55 deg  nose          front")
    println(io, "\nMach 6")
    for (r, f) in ((:muscl, "hlle"), (:teno, "hlle"), (:muscl, "hllc")), (e, t) in (("", "polar 48 x 240"), ("_fit", "follows the exact front, 48 x 240"))
        show_(io, "$t, $(SC[r].label) $(uppercase(f))", "cyl_$(r)_$(f)_48$e")
    end
    println(io, "\nCells in one direction only, MUSCL HLLE")
    show_(io, "polar 96 x 240, around the arc", "cyl_muscl_hlle_96_arc")
    show_(io, "polar 48 x 480, along the radius", "cyl_muscl_hlle_48_rad")
    println(io, "\nDoes the shock copy the grid? Grids made for the wrong front")
    for r in (:muscl, :teno)
        show_(io, "front of Mach 4, 12% too flat, $(SC[r].label)", "cyl_$(r)_hlle_48_w4")
        show_(io, "front of Mach 10, 7% too curved, $(SC[r].label)", "cyl_$(r)_hlle_48_w10")
    end
    println(io, "\nFront taken from a first run on the polar grid")
    for r in (:muscl, :teno)
        show_(io, "own front, $(SC[r].label)", "cyl_$(r)_hlle_48_self")
    end
    println(io, "\nOther Mach numbers, HLLE")
    for M in (4, 10, 20), r in (:muscl, :teno), (e, t) in (("", "polar"), ("_fit", "follows the exact front"))
        show_(io, "Mach $M, $t, $(SC[r].label)", "cyl_$(r)_hlle_48$e", "_M$M")
    end
end

function figures()
    f = figure(6.8, 2.9)
    a = panel(f[1, 1]; xlabel="angle from the nose, degrees", ylabel="outward displacement, 10⁻³ R")
    for r in (:muscl, :teno), e in ("", "_fit")
        m = group("cyl_$(r)_hlle_48$e").m
        n = minimum(length(q.d) for q in m)
        d = 1e3 .* mean([q.d[1:n] for q in m])
        label = SC[r].label * (e == "" ? ", polar" : ", following")
        t = rad2deg.(m[1].t[1:n])
        e == "" ? curve!(a, t, d, r; label) : scatterlines!(a, t, d; SC[r]..., label, linewidth=1.1, markersize=4)
    end
    legend!(a; position=:lt, labelsize=10)
    b = panel(f[1, 2]; xlabel="Mach number", ylabel="curvature error within 45°, %", yscale=log10, yticks=([0.1, 1, 10], ["0.1", "1", "10"]), xticks=(1:4, ["4", "6", "10", "20"]))
    for (i, (r, e)) in enumerate(((:muscl, ""), (:teno, ""), (:muscl, "_fit"), (:teno, "_fit")))
        v = [group("cyl_$(r)_hlle_48$e", M == 6 ? "" : "_M$M").front for M in (4, 6, 10, 20)]
        barplot!(b, (1:4) .+ 0.2 * (i - 2.5), v; width=0.18, gap=0, fillto=0.1, color=(SC[r].color, e == "" ? 0.4 : 1.0),
            label=SC[r].label * (e == "" ? ", polar" : ", following"))
    end
    ylims!(b, 0.1, 60)
    legend!(b; position=:lt, nbanks=2, labelsize=9)
    savefig(f, "alignment")

    f = figure(5.6, 3.3)
    for (i, (q, title)) in enumerate(("cyl_teno_hlle_48" => "polar grid", "cyl_teno_hlle_48_fit" => "grid that follows the shock"))
        x, y, w = load(q)
        a = panel(f[1, i]; title, aspect=DataAspect(), limits=(-1.65, -0.35, 0, 1.9), xgridvisible=false, ygridvisible=false)
        cells!(a, x, y, w[1, :, :]; colorrange=(1, 6))
        white = (color=(:white, 0.6), linewidth=0.4)
        foreach(j -> lines!(a, x[:, j], y[:, j]; white...), 1:6:size(x, 2))
        foreach(k -> lines!(a, x[k, :], y[k, :]; white...), 1:2:size(x, 1))
    end
    savefig(f, "alignment_grids")
end

main() = (table(); figures(); nothing)

end
