"""Exact solution of the one-dimensional Riemann problem for a perfect gas. Port of python/riemann.py."""
module Riemann

using ..Numerics

export PROBLEMS, star, sample

const γ = 1.4
# left and right density, velocity, pressure; end time; the jump is at 0.5
const PROBLEMS = (
    sod=((1.0, 0.0, 1.0), (0.125, 0.0, 0.1), 0.2),
    lax=((0.445, 0.698, 3.528), (0.5, 0.0, 0.571), 0.14),
    var"123"=((1.0, -2.0, 0.4), (1.0, 2.0, 0.4), 0.15),
)

"""Change of velocity across the wave that takes state `w` to the pressure `p`."""
function wave(p, (r, _, q))
    p > q && return (p - q) * sqrt(2 / r / ((γ + 1) * p + (γ - 1) * q))
    return 2 * sqrt(γ * q / r) / (γ - 1) * ((p / q)^((γ - 1) / 2γ) - 1)
end

"""Pressure and velocity between the two waves."""
function star(L, R)
    p = bisect(p -> wave(p, L) + wave(p, R) + R[2] - L[2], 1e-12, 1e4)
    return p, (L[2] + R[2] + wave(p, R) - wave(p, L)) / 2
end

"""Density, velocity and pressure at x / t = ξ."""
function sample(L, R, ξ::Real, (p, u)=star(L, R))
    s, (r, v, q) = ξ <= u ? (1, L) : (-1, R) # the right wave is a mirrored left wave
    z, v, us = s * ξ, s * v, s * u
    a, k = sqrt(γ * q / r), (γ - 1) / (γ + 1)
    if p > q
        inner = z > v - a * sqrt((γ + 1) / 2γ * p / q + (γ - 1) / 2γ)
        return inner ? (r * (p / q + k) / (k * p / q + 1), s * us, p) : (r, s * v, q)
    end
    z < v - a && return r, s * v, q
    z > us - a * (p / q)^((γ - 1) / 2γ) && return r * (p / q)^(1 / γ), s * us, p
    b = 2 / (γ + 1) + k / a * (v - z)
    return r * b^(2 / (γ - 1)), s * 2 / (γ + 1) * (a + (γ - 1) / 2 * v + z), q * b^(2γ / (γ - 1))
end

"""Density at all points of `ξ`."""
function density(L, R, ξ)
    st = star(L, R)
    return [sample(L, R, z, st)[1] for z in ξ]
end

end
