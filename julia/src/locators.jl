"""
How much of the scatter in a measured curvature comes from the measurement itself? Port of python/locators.py.

The shock-fitted flow is averaged over the cells of the solver's grid, so the position and the curvature of the shock
are known and no Euler solver is involved. The grid is shifted by eighths of a cell. "Sharp" keeps the single mixed
cell; "smeared" spreads the jump over about two cells, like a captured shock.
"""
module Locators

using Printf
using ..Numerics, ..Reference, ..Style
import ..Shock

export averaged, offsets

const LABEL = (area=("equal area", RED, :circle), erf=("error function", TEAL, :rect), mid=("midpoint", GOLD, :utriangle))

"""Nodes of the solver's cylinder grid: radii and angles."""
function grid(n, M, off)
    nj, rm = 5n, M < 8 ? 4 : 5
    r = [1 + (rm - 1) * (exp(2k / nj) - 1) / (exp(2) - 1) for k in 0:nj]
    q = copy(r)
    q[2:end-1] += off * diff(r)[2:end]
    return q, [π / 2 * k / n for k in 0:n]
end

"""Nodes, density and pressure of the fitted flow averaged over the cells inside its range of angles."""
function averaged(F, n, off, width=0; ns=40)
    r, t = grid(n, F.M, off)
    c, dr = (r[2:end] .+ r[1:end-1]) ./ 2, diff(r)
    m = count(<=(F.tm * 1.0001), t[2:end])
    ρ, p = zeros(m, length(dr)), zeros(m, length(dr))
    for i in 1:m, e in (0.5 - 0.5 / sqrt(3), 0.5 + 0.5 / sqrt(3))
        a = min(t[i] + (t[2] - t[1]) * e, F.tm)
        rs, flow = radius(F, a), ray(F, a)
        h = interp(rs, c, dr)
        for j in eachindex(dr)
            s = zeros(3)
            for k in 1:ns
                R = r[j] + dr[j] * (k - 0.5) / ns
                q = if width == 0
                    flow(R)
                else
                    f = (1 - erf((R - rs) / (width * h))) / 2
                    1 .+ (flow(min(R, rs - 1e-9)) .- 1) .* f
                end
                s .+= (q[1] * R, q[2] * R, R)
            end
            ρ[i, j] += s[1] / s[3] / 2
            p[i, j] += s[2] / s[3] / 2
        end
    end
    T = t[1:m+1]
    return -cos.(T) * r', sin.(T) * r', ρ, p
end

"""Stand-off and curvatures `v[k, :]` for the eight offsets of the grid, for every locator in `methods`."""
function offsets(M, n, width, methods::Tuple; ells=(0.2, 0.4))
    F = Fitted(M)
    v = Dict(m => zeros(8, 1 + length(ells)) for m in methods)
    Threads.@threads for k in 1:8
        A = averaged(F, n, (k - 1) / 8, width)
        for m in methods
            P = Shock.points(A...; method=m)
            v[m][k, :] = [Shock.nose(P, ells[end])[1]; [Shock.nose(P, e)[2] for e in ells]]
        end
    end
    return F, v
end
offsets(M, n, width, method::Symbol; kw...) = ((F, v) = offsets(M, n, width, (method,); kw...); (F, v[method]))

function table(io=stdout)
    println(io, "Curvature on the axis from the exact flow, mean and standard deviation over eight grid offsets\n")
    println(io, " M  cells     shock    locator          exact   l=0.4R          l=0.2R          stand-off error")
    for M in (4, 6, 10, 20), n in (24, 48), (width, tag) in ((0, "sharp"), (1, "smeared"))
        F, V = offsets(M, n, width, keys(LABEL))
        for m in keys(LABEL)
            a, s = mean(V[m], 1), std1.(eachcol(V[m]))
            @printf(io, "%2d  %2dx%-4d  %-8s %-15s %.4f  %.4f +-%.4f  %.4f +-%.4f  %+.1e\n", M, n, 5n, tag, LABEL[m][1],
                F.kappa0, a[3], s[3], a[2], s[2], a[1] - F.delta)
        end
    end
end

function figures()
    f = figure(6.4, 2.7)
    ax = [panel(f[1, i]; xlabel="shift of the grid, cells", title=t, ylabel=i == 1 ? "measured κ₀R" : "")
          for (i, t) in enumerate(("sharp jump", "jump spread over two cells"))]
    linkyaxes!(ax...)
    for (a, width) in zip(ax, (0, 1))
        F, V = offsets(6, 48, width, keys(LABEL))
        for (m, (label, color, marker)) in pairs(LABEL)
            scatterlines!(a, (0:7) ./ 8, V[m][:, 3]; color, marker, label, linewidth=1.2, markersize=7)
        end
        hlines!(a, F.kappa0; color=:black, linewidth=1, linestyle=:dash)
    end
    legend!(ax[2]; position=:rb)
    savefig(f, "locators")
end

main() = (table(); figures(); nothing)

end
