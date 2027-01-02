"""The few numerical tools the analysis needs: smoothing spline, root finding, Chebyshev series, error function."""
module Numerics

using LinearAlgebra, SparseArrays

export SmoothingSpline, bisect, chebval, chebder, chebvander, erf, interp, std0, std1, mean, rms, polyfit1

mean(v) = sum(v) / length(v)
mean(v::AbstractArray, d::Int) = dropdims(sum(v; dims=d); dims=d) ./ size(v, d)
rms(v) = sqrt(mean(abs2.(v)))
std0(v) = (m = mean(v); sqrt(mean(abs2.(v .- m))))                          # divides by n
std1(v) = (m = mean(v); sqrt(sum(abs2, v .- m) / (length(v) - 1)))          # divides by n - 1

erf(x::Real) = ccall((:erf, Base.Math.libm), Float64, (Float64,), x)

"""Root of `f` between `a` and `b` by bisection to the last bit, `NaN` without a change of sign."""
function bisect(f, a, b)
    fa = f(a)
    fa * f(b) < 0 || return NaN
    while true
        m = (a + b) / 2
        (m == a || m == b) && return m
        fm = f(m)
        fm == 0 && return m
        sign(fm) == sign(fa) ? (a = m) : (b = m)
    end
end

"""Linear interpolation in a table with increasing `xs`, constant outside."""
function interp(x, xs, ys)
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    i = searchsortedlast(xs, x)
    return ys[i] + (ys[i+1] - ys[i]) * (x - xs[i]) / (xs[i+1] - xs[i])
end

"""Slope and intercept of the least-squares line."""
function polyfit1(x, y)
    mx, my = mean(x), mean(y)
    a = sum((x .- mx) .* (y .- my)) / sum(abs2, x .- mx)
    return a, my - a * mx
end

# --- smoothing spline -------------------------------------------------------------------------------------------

"""
    SmoothingSpline(x, y, λ)

Natural cubic spline that minimises `Σ (y - f(x))² + λ ∫ f''²` (Reinsch). `s(t)` is its value and `s(t, k)` its
k-th derivative, k ≤ 2.
"""
struct SmoothingSpline
    x::Vector{Float64}
    f::Vector{Float64} # values at the knots
    c::Vector{Float64} # second derivatives at the knots
end

function SmoothingSpline(x::AbstractVector, y::AbstractVector, λ::Real)
    n = length(x)
    h = diff(x)
    Q = spzeros(n, n - 2)
    R = spzeros(n - 2, n - 2)
    for j in 1:n-2
        Q[j, j] = 1 / h[j]
        Q[j+1, j] = -1 / h[j] - 1 / h[j+1]
        Q[j+2, j] = 1 / h[j+1]
        R[j, j] = (h[j] + h[j+1]) / 3
        j < n - 2 && (R[j, j+1] = R[j+1, j] = h[j+1] / 6)
    end
    c = Symmetric(R + λ * (Q' * Q)) \ (Q' * y)
    return SmoothingSpline(collect(float.(x)), y - λ * (Q * c), [0; c; 0])
end

function (s::SmoothingSpline)(t::Real, k::Int=0)
    i = clamp(searchsortedlast(s.x, t), 1, length(s.x) - 1)
    h = s.x[i+1] - s.x[i]
    a, b = (s.x[i+1] - t) / h, (t - s.x[i]) / h
    k == 2 && return a * s.c[i] + b * s.c[i+1]
    k == 1 && return (s.f[i+1] - s.f[i]) / h + h / 6 * ((1 - 3a^2) * s.c[i] + (3b^2 - 1) * s.c[i+1])
    return a * s.f[i] + b * s.f[i+1] + h^2 / 6 * ((a^3 - a) * s.c[i] + (b^3 - b) * s.c[i+1])
end

# --- Chebyshev series, coefficients c[1] T0 + c[2] T1 + ... -----------------------------------------------------

function chebval(x::Real, c)
    b1 = b2 = zero(float(x))
    for k in length(c):-1:2
        b1, b2 = c[k] + 2x * b1 - b2, b1
    end
    return c[1] + x * b1 - b2
end

function chebder(c, m=1)
    for _ in 1:m
        n = length(c) - 1
        d = zeros(n + 2)
        for k in n:-1:1
            d[k] = d[k+2] + 2k * c[k+1]
        end
        d[1] /= 2
        c = d[1:n]
    end
    return c
end

chebvander(x, n) = [cos(k * acos(clamp(v, -1, 1))) for v in x, k in 0:n]

end
