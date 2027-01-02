"""
Shock-fitted Chebyshev solver for the blunt-body flow over a circular cylinder (inviscid, perfect gas). Port of
python/shockfit.py.

The bow shock is a boundary of the domain, moved by the exact Rankine-Hugoniot relations, so there is no captured
profile, no locator and no smoothing length. The curvature at the apex follows from the spectral derivative of the
fitted radius: κ₀ = (Rs - Rs″) / Rs² at θ = 0.

Domain: r from the wall (1) to the shock Rs(θ, t), |θ| ≤ thmax measured from the stagnation line. Variables P = ln p,
S = ln p - γ ln ρ, u (radial), v (polar); free stream ρ = p = 1. Explicit SSP-RK3 to steady state; characteristic wall
and shock conditions; exponential filter.
"""
module ShockFit

using LinearAlgebra, Printf

export solve

const γ = 1.4

nodes(n) = [cospi(k / n) for k in 0:n]

"""Chebyshev points and differentiation matrix."""
function cheb(n)
    x = nodes(n)
    c = [(k in (0, n) ? 2.0 : 1.0) * (-1)^k for k in 0:n]
    D = [i == j ? 0.0 : c[i] / c[j] / (x[i] - x[j]) for i in 1:n+1, j in 1:n+1]
    return x, D - Diagonal(vec(sum(D; dims=2)))
end

"""Exponential filter as a matrix on the nodal values."""
function filt(n; α=36.0, order=12)
    V = [cospi(j * k / n) for j in 0:n, k in 0:n]
    return V * Diagonal([exp(-α * (k / n)^order) for k in 0:n]) / V
end

billig(M) = (0.386 * exp(4.67 / M^2), 1.386 * exp(1.8 / (M - 1)^0.75))

"""Stagnation pressure behind the normal shock over free-stream static pressure."""
pitot(M) = ((γ + 1)^2 * M^2 / (4γ * M^2 - 2(γ - 1)))^(γ / (γ - 1)) * (1 - γ + 2γ * M^2) / (γ + 1)

"""Central differences inside, one-sided at the ends."""
gradient(v) = [v[2] - v[1]; (v[3:end] .- v[1:end-2]) ./ 2; v[end] - v[end-1]]

"""
    solve(M; Nz=16, Nth=32, thmax=60.0)

Returns the results and `(θ, h, z, Q)`: angles, shock radius minus one, wall distance over `h`, and the four variables
as matrices `[z, θ]`, the first row at the shock.
"""
function solve(M; Nz=16, Nth=32, thmax=60.0, tol=1e-10, itmax=400_000, cfl=0.5, order=12, verbose=false)
    c1 = sqrt(γ)
    U = M * c1
    xz, Dz = cheb(Nz)
    z, Dz = (1 .+ xz) ./ 2, 2Dz # z[1] = shock, z[end] = wall
    xt, Dt = cheb(Nth)
    th, Dt = deg2rad(thmax) * xt, Dt / deg2rad(thmax)
    Fz, Ft, DtT = filt(Nz; order), filt(Nth; order), permutedims(Dt)
    FtT = permutedims(Ft)
    d, rc = billig(M)
    u1, v1 = -U * cos.(th), U * sin.(th)
    i0 = Nth ÷ 2 + 1

    function normal(h)
        t = (Dt * h) ./ (1 .+ h)
        nr = 1 ./ sqrt.(1 .+ t .^ 2)
        return nr, -t .* nr
    end
    function jump(nr, nt, W) # state behind a shock of normal speed W (positive outward)
        un1 = @. u1 * nr + v1 * nt
        ut1 = @. -u1 * nt + v1 * nr
        m2 = @. ((W - un1) / c1)^2
        p = @. 1 + 2γ / (γ + 1) * (m2 - 1)
        r = @. (γ + 1) * m2 / ((γ - 1) * m2 + 2)
        return p, r, (@. W - (W - un1) / r), ut1
    end

    # start: Billig's hyperbola for the shock, and a linear state from there to a Newtonian wall
    tμ = tan(asin(1 / M))
    xs(y) = -(1 + d) + rc / tμ^2 * (sqrt(1 + (y * tμ / rc)^2) - 1)
    R = fill(1 + d, Nth + 1)
    for _ in 1:200
        y = R .* sin.(th)
        R = R ./ 2 .+ hypot.(xs.(y), y) ./ 2
    end
    h = R .- 1
    W = zero(h)
    nr, nt = normal(h)
    p, r, un, ut = jump(nr, nt, W)
    p0 = pitot(M)
    pw = max.(p0 * cos.(th) .^ 2, 0.05p0)
    S0 = log(p0) - γ * log(r[i0] * (p0 / p[i0])^(1 / γ))
    rw = exp.((log.(pw) .- S0) ./ γ)
    vw = sign.(th) .* sqrt.(max.(2γ / (γ - 1) .* (p0 / exp((log(p0) - S0) / γ) .- pw ./ rw), 0))
    mix(a, b) = z * permutedims(a) .+ (1 .- z) * permutedims(b .* ones(Nth + 1))
    Q = [mix(log.(p), log.(pw)), mix(log.(p) .- γ .* log.(r), S0), mix(un .* nr .- ut .* nt, 0), mix(un .* nt .+ ut .* nr, vw)]

    function rhs(h, Q, W)
        hth = permutedims(Dt * h)
        H = permutedims(h)
        ht = W ./ normal(h)[1]
        r = 1 .+ z .* H
        P, S, u, v = Q
        qz = [Dz * q ./ H for q in Q]
        qt = [Q[k] * DtT .- (z .* hth) .* qz[k] for k in 1:4]
        por = @. exp(P - (P - S) / γ) # pressure over density
        w = v ./ r
        c = u .- z .* permutedims(ht)
        div = @. qz[3] + u / r + qt[4] / r
        return ht, [
            (@. -(c * qz[1] + w * qt[1] + γ * div)),
            (@. -(c * qz[2] + w * qt[2])),
            (@. -(c * qz[3] + w * qt[3] - v * w + por * qz[1])),
            (@. -(c * qz[4] + w * qt[4] + u * w + por * qt[1] / r)),
        ]
    end

    function bc!(h, Q, W)
        P, S, u, v = Q
        p = exp.(P[end, :]) # wall
        ζ = sqrt.(γ .* p .* exp.((P[end, :] .- S[end, :]) ./ γ))
        P[end, :] = log.(p .- ζ .* u[end, :])
        u[end, :] .= 0
        p = exp.(P[1, :]) # shock
        ζ = sqrt.(γ .* p .* exp.((P[1, :] .- S[1, :]) ./ γ))
        nr, nt = normal(h)
        J = @. p + ζ * (u[1, :] * nr + v[1, :] * nt)
        f(w) = ((p, _, un, _) = jump(nr, nt, w); @. p + ζ * un - J)
        e = 1e-6 * U
        for _ in 1:3
            f0 = f(W)
            W = W .- f0 .* e ./ (f(W .+ e) .- f0)
        end
        p, r, un, ut = jump(nr, nt, W)
        P[1, :] = log.(p)
        S[1, :] = @. log(p) - γ * log(r)
        u[1, :] = @. un * nr - ut * nt
        v[1, :] = @. un * nt + ut * nr
        return Q, W
    end

    Q, W = bc!(h, Q, W)
    gz, gt = gradient(-z), permutedims(gradient(-th)) # spacing of the points, finest at the ends
    dt, res, last, it = 0.0, Inf, Inf, 0
    while it < itmax
        if it % 20 == 0
            r = 1 .+ z .* permutedims(h)
            a = @. sqrt(γ * exp(Q[1] - (Q[1] - Q[2]) / γ))
            dt = cfl / maximum((abs.(Q[3]) .+ 1.3a) ./ (gz .* permutedims(h)) .+ (abs.(Q[4]) .+ a) ./ (gt .* r))
        end
        k0, k = rhs(h, Q, W)
        h1 = h .+ dt .* k0
        Q1, W1 = bc!(h1, Q .+ dt .* k, W)
        k0, k = rhs(h1, Q1, W1)
        h2 = 0.75h .+ 0.25 .* (h1 .+ dt .* k0)
        Q2, W2 = bc!(h2, 0.75 .* Q .+ 0.25 .* (Q1 .+ dt .* k), W1)
        k0, k = rhs(h2, Q2, W2)
        h = Ft * (h ./ 3 .+ 2 / 3 .* (h2 .+ dt .* k0))
        Q, W = bc!(h, [Fz * (Q[m] ./ 3 .+ 2 / 3 .* (Q2[m] .+ dt .* k[m])) * FtT for m in 1:4], W2)
        res = maximum(abs, W) / U
        (isfinite(res) && minimum(h) > 0.05) || error("M=$M diverged at step $it")
        if it % 2000 == 0 # stop at tol, or when the residual has reached the floor that the filter sets
            verbose && @printf("%d %.2e\n", it, res)
            it > 0 && (res < tol || (res < 1e-5 && abs(res / last - 1) < 2e-3)) && break
            last = res
        end
        it += 1
    end
    R0, h″ = 1 + h[i0], Dt * (Dt * h)
    p, u, v = exp.(Q[1]), Q[3], Q[4]
    a2 = @. γ * exp(Q[1] - (Q[1] - Q[2]) / γ)
    H = @. (a2 / (γ - 1) + (u^2 + v^2) / 2) / (c1^2 / (γ - 1) + U^2 / 2)
    return (
        M=M, it=it, res=res, standoff=h[i0], kappa0=(R0 - h″[i0]) / R0^2,
        p0=p[end, i0] / pitot(M) - 1,                       # error of the stagnation pressure
        sym=maximum(abs, h .- reverse(h)),                  # asymmetry of the shock
        Herr=maximum(abs, H .- 1),                          # error of the total enthalpy
        mout=minimum(abs.(v[:, 1]) ./ sqrt.(a2[:, 1])),     # Mach number across the outflow, should be above 1
    ), (th, h, z, Q)
end

end
