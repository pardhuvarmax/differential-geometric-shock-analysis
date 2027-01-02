"""Exact references: oblique-shock relations, and the shock-fitted flow over the cylinder. Port of python/reference.py."""
module Reference

using Printf
using ..Numerics
using ..Fields: ROOT, read_npz
import ..ShockFit

export oblique, billig, Fitted, radius, kappa, ray, state

const γ = 1.4
const STORE = joinpath(ROOT, "data", "reference", "fitted_flow.npz")
const CACHE = Ref{Dict{String,Array{Float64}}}()

"""Angle in radians of the weak shock for a ramp of `θ` radians; density and pressure ratio."""
function oblique(M, θ)
    turn(b) = atan(2 / tan(b) * ((M * sin(b))^2 - 1) / (M^2 * (γ + cos(2b)) + 2))
    b = range(asin(1 / M), π / 2; length=20001)
    β = bisect(b -> turn(b) - θ, b[1], b[argmax(turn.(b))])
    m2 = (M * sin(β))^2
    return β, (γ + 1) * m2 / ((γ - 1) * m2 + 2), 1 + 2γ / (γ + 1) * (m2 - 1)
end

"""Stand-off and nose radius of the shock of a cylinder (Billig 1967)."""
billig(M) = (0.386 * exp(4.67 / M^2), 1.386 * exp(1.8 / (M - 1)^0.75))

"""Shock-fitted flow: shock radius, curvature, and density and pressure (free stream = 1) as functions of position."""
struct Fitted
    M::Float64
    tm::Float64          # range of angles
    h::Vector{Float64}   # Chebyshev coefficients of the shock radius minus one
    lr::Matrix{Float64}  # of the logarithm of density
    lp::Matrix{Float64}  # and of pressure
    delta::Float64
    kappa0::Float64
end

function Fitted(M; flows=(isassigned(CACHE) || (CACHE[] = read_npz(STORE)); CACHE[]))
    m = @sprintf("%g", M)
    return Fitted(M, deg2rad(flows["thmax"][1]), flows["h_$m"], flows["lr_$m"], flows["lp_$m"], flows["nose_$m"]...)
end

radius(F::Fitted, t) = 1 + chebval(t / F.tm, F.h)

"""Curvature at the angle `t` from the front."""
function kappa(F::Fitted, t)
    r, r1, r2 = (chebval(t / F.tm, chebder(F.h, k)) / F.tm^k + (k == 0) for k in 0:2)
    return (r^2 + 2r1^2 - r * r2) / (r^2 + r1^2)^1.5
end

"""Density and pressure along the ray at the angle `t`, as a function of the radius."""
function ray(F::Fitted, t)
    R, q = radius(F, t), t / F.tm
    lr, lp = ([chebval(q, view(c, i, :)) for i in axes(c, 1)] for c in (F.lr, F.lp))
    return function (r)
        z = (r - 1) / (R - 1)
        z <= 1 || return 1.0, 1.0
        s = 2 * max(z, 0) - 1
        return exp(chebval(s, lr)), exp(chebval(s, lp))
    end
end

"""Density and pressure at the radius `r` and the angle `t`."""
state(F::Fitted, r, t) = ray(F, t)(r)

"""
Solve for the flows with the Julia solver and return them in the form `Fitted` takes: `Fitted(6; flows=build([6]))`.
The stored file, which Python wrote, is left alone.
"""
function build(Ms=(4, 6, 10, 20); Nz=16, Nth=32, thmax=60)
    o = Dict{String,Array{Float64}}("thmax" => [thmax])
    for M in Ms
        r, (th, h, z, Q) = ShockFit.solve(M; Nz, Nth, thmax)
        V, W = chebvander(2z .- 1, Nz), chebvander(th ./ th[1], Nth)
        co(F) = V \ F / W'
        m = @sprintf("%g", M)
        o["h_$m"] = W \ h
        o["lp_$m"], o["lr_$m"] = co(Q[1]), co((Q[1] - Q[2]) / γ)
        o["nose_$m"] = [r.standoff, r.kappa0]
        @printf("M %g: stand-off %.5f, curvature %.5f\n", M, r.standoff, r.kappa0)
    end
    return o
end

end
