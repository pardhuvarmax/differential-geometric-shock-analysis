"""Riemann problems against the exact solution (T1), and the isentropic vortex (T2). Port of python/verification.py."""
module Verification

using Printf
using ..Numerics, ..Fields, ..Riemann, ..Style
import ..Fields: log_dir

"""L1 density error of a one-dimensional run."""
function l1(name, p)
    x, _, w = load(name)
    c = (x[2:end, 1] .+ x[1:end-1, 1]) ./ 2
    L, R, t = PROBLEMS[p]
    return mean(abs.(w[1, :, 1] .- Riemann.density(L, R, (c .- 0.5) ./ t)))
end

sod_error(r, n) = l1("sod_$(r)_$n", :sod)
riemann_error(p, r, f, n) = l1("riemann_$(p)_$(r)_$(f)_$n", p)
vortex_error(r, n) = parse(Float64, match(r"L1=(\S+)", read(joinpath(log_dir(), "vortex_$(r)_$n.txt"), String))[1])

function show_(io, head, v, N)
    print(io, rpad(head, 14), " ", join((@sprintf("%d: %.3e", n, q) for (n, q) in zip(N, v)), "  "))
    println(io, "  order ", join((@sprintf("%.2f", log2(v[i] / v[i+1])) for i in 1:length(v)-1), " "))
end

function table(io=stdout)
    N = (100, 200, 400, 800)
    for p in keys(PROBLEMS)
        println(io, "Riemann problem $p, L1 density error and observed order")
        for r in keys(SC), f in ("hlle", "hllc")
            show_(io, "$r $f", [riemann_error(p, r, f, n) for n in N], N)
        end
        println(io)
    end
    N = (20, 40, 80, 160)
    println(io, "Isentropic vortex, L1 density error and observed order")
    for r in keys(SC)
        show_(io, "$r", [vortex_error(r, n) for n in N], N)
    end
end

function figures()
    f = figure(6.9, 2.5)
    for (i, (p, title)) in enumerate((:sod => "Sod", :lax => "Lax", Symbol("123") => "123 problem"))
        L, R, t = PROBLEMS[p]
        a = panel(f[1, i]; title, xlabel="x", ylabel=i == 1 ? "density" : "")
        z = range(0, 1; length=2000)
        lines!(a, z, Riemann.density(L, R, (z .- 0.5) ./ t); color=:black, linewidth=1, label="exact")
        for r in (:first, :muscl, :teno)
            x, _, w = load("riemann_$(p)_$(r)_hllc_100")
            curve!(a, (x[2:end, 1] .+ x[1:end-1, 1]) ./ 2, w[1, :, 1], r; linewidth=1.4)
        end
        i == 1 && legend!(a; position=:rt, labelsize=10)
    end
    savefig(f, "riemann")
end

main() = (table(); figures(); nothing)

end
