# Checks of the references, the locators, the stored data and the solver, and of the tables against the ones Python
# wrote. Port of tests/test_all.py. Run: julia --project=julia -t auto julia/test/runtests.jl

using DGSA, Test
using DGSA.Numerics, DGSA.Fields, DGSA.Reference, DGSA.Riemann
using DGSA.Shock: locate_area, nose, points
using DGSA.Alignment: group
using DGSA.Locators: offsets
using DGSA.Rotated: growth, rotated
using DGSA.Verification: riemann_error, sod_error, vortex_error

include("../scripts/follow_shock.jl")
using .FollowShock.RunCases: SOLVER, compare, read_cases, run_case

≈ₐ(a, b; tol) = all(abs.(a .- b) .<= tol)
sod(ξ) = sample(PROBLEMS.sod[1], PROBLEMS.sod[2], ξ)

@testset "exact solutions" begin
    β, _, p = oblique(3.0, deg2rad(10)) # NACA 1135: 27.38 degrees, 2.054
    @test ≈ₐ((rad2deg(β), p), (27.38, 2.054); tol=5e-3)
    @test ≈ₐ(sod(0.5), (0.42632, 0.92745, 0.30313); tol=1e-5) # textbook plateaus
    @test ≈ₐ(sod(1.2)[1], 0.26557; tol=1e-5)
    # Toro, Riemann Solvers and Numerical Methods, tests 1 and 2; Lax's problem
    for (name, p, u) in ((:sod, 0.30313, 0.92745), (Symbol("123"), 0.00189, 0.0), (:lax, 2.4661, 1.5287))
        @test ≈ₐ(star(PROBLEMS[name][1:2]...), (p, u); tol=1e-4)
    end
    L, R, _ = PROBLEMS.lax # the jump satisfies the shock relations
    s = R[2] + sqrt(1.4 * R[3] / R[1] * (2.4 / 2.8 * star(L, R)[1] / R[3] + 0.4 / 2.8))
    (r1, u1, p1), (r2, u2, p2) = sample(L, R, s - 1e-6), sample(L, R, s + 1e-6)
    @test r1 * (s - u1) ≈ r2 * (s - u2) rtol = 1e-5
    @test p1 + r1 * (s - u1)^2 ≈ p2 + r2 * (s - u2)^2 rtol = 1e-5
end

@testset "numerical tools" begin
    x = [0, 0.3, 1, 1.4, 2.2, 3]
    s = SmoothingSpline(x, 2 .* x .+ 1, 0.7) # a line has nothing to smooth
    @test s(0.77) ≈ 2.54 && s(1.9, 1) ≈ 2 && abs(s(2.5, 2)) < 1e-12
    f = SmoothingSpline(x, sin.(x), 0.01)
    @test (f(1.2 + 1e-5) - f(1.2 - 1e-5)) / 2e-5 ≈ f(1.2, 1) rtol = 1e-8
    @test (f(1.2 + 1e-5, 1) - f(1.2 - 1e-5, 1)) / 2e-5 ≈ f(1.2, 2) rtol = 1e-8
    cost(g) = sum(abs2, sin.(x) .- g.(x)) + 0.01 * sum(g(t, 2)^2 for t in 5e-5:1e-4:3) * 1e-4
    other(λ) = SmoothingSpline(x, sin.(x), λ)
    @test cost(f) < min(cost(other(0.009)), cost(other(0.011))) # it is the minimum
    c = [0.3, -0.2, 0.5, 0.1] # T0, T1, T2, T3
    @test chebval(0.4, c) ≈ 0.3 - 0.2 * 0.4 + 0.5 * (2 * 0.4^2 - 1) + 0.1 * (4 * 0.4^3 - 3 * 0.4)
    @test chebval(0.4, chebder(c)) ≈ -0.2 + 0.5 * 4 * 0.4 + 0.1 * (12 * 0.4^2 - 3)
    @test erf(0.5) ≈ 0.5204998778130465
end

@testset "fitted flow" begin
    # steady spectral solver of the bow-shock repository, which shares no code with the shock-fitting solver
    for (M, δ, κ) in ((4, 0.54294, 0.38777), (6, 0.44659, 0.44294))
        F = Fitted(M)
        @test ≈ₐ(F.delta, δ; tol=2e-4) && ≈ₐ(F.kappa0, κ; tol=3e-4) && ≈ₐ(kappa(F, 0.0), F.kappa0; tol=1e-6)
    end
    for M in (4, 6, 10, 20) # normal shock on the axis
        F = Fitted(M)
        r, p = state(F, radius(F, 0.0) - 1e-9, 0.0)
        @test r ≈ 2.4M^2 / (0.4M^2 + 2) rtol = 2e-3
        @test p ≈ 1 + 2.8 / 2.4 * (M^2 - 1) rtol = 2e-3
    end
    F, G = Fitted(6), Fitted(6; flows=Reference.build([6]; Nz=12, Nth=20)) # solved here, on a coarser grid
    @test ≈ₐ(G.delta, F.delta; tol=2e-4) && ≈ₐ(G.kappa0, F.kappa0; tol=2e-3)
end

@testset "locators" begin
    t = ((0:39) .+ 0.5) .* π ./ 80
    @test ≈ₐ(nose(1.5 .* [-cos.(t) sin.(t)]), (0.5, 1 / 1.5); tol=1e-3) # a circle
    r = range(0, 1; length=41)
    for s in (0.5, 0.507, 0.5249) # exact for a straight jump
        frac = clamp.((s .- r[1:end-1]) ./ diff(r), 0, 1)
        @test ≈ₐ(locate_area(1 .+ 3 .* frac, r; polar=false, deg=0), s; tol=1e-12)
    end
    F, v = offsets(6, 24, 0, (:area, :mid))
    @test std0(v[:area][:, 3]) < 0.05 * std0(v[:mid][:, 3])
    @test mean(v[:area][:, 3]) ≈ F.kappa0 rtol = 0.005
end

@testset "stored runs" begin
    for p in keys(PROBLEMS), r in (:first, :muscl, :wenoz, :teno), f in (:hlle, :hllc)
        order = log2(riemann_error(p, r, f, 200) / riemann_error(p, r, f, 800)) / 2
        @test (r == :first ? 0.5 : 0.75) < order < 1.1
    end
    for k in (0, 8, 18, 27, 45), r in (:muscl, :wenoz, :teno)
        lead, ripple, _ = rotated("rotated_$(k)_$(r)_hlle_200")
        @test 0 < lead < 0.6 && ripple < 0.01
    end
    for r in (:first, :muscl, :wenoz, :teno)
        @test maximum(growth("oddeven_0_$(r)_hllc")[2]) > 0.1   # shock along the grid: HLLC lets the ripple grow
        @test maximum(growth("oddeven_0_$(r)_hlle")[2]) < 0.005 # HLLE does not
        @test maximum(growth("oddeven_8_$(r)_hllc")[2]) < 0.1   # nor does it grow once the shock is turned
    end
    for M in ("", "_M4", "_M10", "_M20"), r in (:muscl, :teno) # grid that follows the shock
        polar, fit = (group("cyl_$(r)_hlle_48$e", M) for e in ("", "_fit"))
        @test polar.front > 5 && fit.front < 1.2
        @test abs(fit.nose) < 1.5 && abs(fit.nose) < abs(polar.nose)
    end
    for r in (:muscl, :teno), M in (4, 10) # noses that are 12% too flat and 7% too curved
        wrong = 100 * (Fitted(M).kappa0 / Fitted(6).kappa0 - 1)
        @test abs(group("cyl_$(r)_hlle_48_w$M").nose) < 0.25 * abs(wrong)
    end
    for c in read_cases() # every run has a log and a field
        log = joinpath(ROOT, "data", "logs", "$(c.name).txt")
        ok = isfile(log) && !occursin("NaN", read(log, String)) && (c.group == "vortex" || isfile(joinpath(ROOT, "data", "fields", "$(c.name).bin.xz")))
        ok || @error "missing or broken" c.name
        @test ok
    end
    @test log2(vortex_error(:muscl, 40) / vortex_error(:muscl, 80)) > 1.8
    @test log2(vortex_error(:teno, 20) / vortex_error(:teno, 40)) > 2.5
    for r in (:muscl, :wenoz, :teno)
        @test 0.8 < log2(sod_error(r, 200) / sod_error(r, 400)) < 1.1
    end
    for r in (:muscl, :teno) # pressure on the ramp
        w = load("wedge_cart_$(r)_hlle_200")[3]
        @test 1.4 * mean(w[4, 121:180, 1]) ≈ oblique(6.0, deg2rad(20))[3] rtol = 0.005
    end
    x, y, w = load("cyl_muscl_hlle_48")
    P = points(x, y, w[1, :, :], 1.4 .* w[4, :, :]; method=:erf)
    @test ≈ₐ(nose(P, 0.2)[1], 0.4474; tol=5e-4) # bow-shock repository, 96 x 240, same scheme
    pitot = (2.4^2 * 36 / (4 * 1.4 * 36 - 0.8))^3.5 * (1 - 1.4 + 2.8 * 36) / 2.4
    @test 1.4 * w[4, 1, 1] ≈ pitot rtol = 0.005
end

@testset "tables agree with Python" begin
    numbers(s) = [parse(Float64, m.match) for m in eachmatch(r"(?<![\w.])[+-]?\d+\.?\d*(?:e[+-]?\d+)?", s)]
    parts = (verification=DGSA.Verification, rotated=DGSA.Rotated, wedge=DGSA.Wedge, cylinder=DGSA.Cylinder, alignment=DGSA.Alignment)
    for (name, part) in pairs(parts)
        a, b = numbers(read(joinpath(ROOT, "data", "tables", "$name.txt"), String)), numbers(sprint(part.table))
        @test length(a) == length(b)
        # the last printed digit may round the other way; numbers below 1e-9 are rounding errors themselves
        @test all(abs(u - v) <= 0.011 * max(abs(u), abs(v)) || abs(u - v) < 1.01e-3 || max(abs(u), abs(v)) < 1e-9 for (u, v) in zip(a, b))
    end
end

if isfile(SOLVER)
    @testset "solver" begin
        mktempdir() do dir
            pick(name) = only(filter(c -> c.name == name, read_cases()))
            @test run_case(pick("riemann_123_teno_hllc_100"), dir) # near vacuum
            @test occursin("repaired=", read(joinpath(dir, "riemann_123_teno_hllc_100.txt"), String))
            name = "wedge_cart_muscl_hlle_100"
            @test run_case(pick(name), dir)
            # rounding may differ between compilers; run_cases.jl --check asks for equal bytes
            @test maximum(abs, load(name; dir)[3] .- load(name; dir=joinpath(ROOT, "data", "fields"))[3]) < 1e-6
        end
    end
else
    @info "solver not built, its tests are skipped; run make"
end

@testset "front of a grid" begin
    c = FollowShock.fit(let (x, y, rho) = densities("cyl_teno_hlle_48"); x, y, mean(rho, 3) end...)
    stored = parse.(Float64, readlines(joinpath(ROOT, "data", "fronts", "teno_p1.txt")))
    @test ≈ₐ([FollowShock.TM; c], stored; tol=1e-8) # the one that Python fitted
end
