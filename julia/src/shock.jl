"""
Turn a captured shock into a curve and measure it: locate, smooth, differentiate. Port of python/shock.py.

Three locators, all working on one grid column (ray) at a time:

- `:area` equal area: the sharp shock that holds the same mass as the captured one, with the flow behind it continued
  by a fitted polynomial. Uses cell averages as averages.
- `:mid` density half-way between its values on both sides, linear interpolation
- `:erf` least-squares fit of an error function to the density along the pressure gradient (the pilot's locator)
"""
module Shock

using LinearAlgebra
using ..Numerics

export ELL, locate_area, locate_mid, points, curve, curvature, nose, roughness

const ELL = 0.4 # default smoothing length in body radii

mid(v) = (v[2:end] .+ v[1:end-1]) ./ 2

"""Outermost cell in which the density is above half-way between the free stream and its peak nearby."""
function edge(rho)
    j = findlast(>(1.05), rho)
    top = maximum(@view rho[max(j - 8, 1):j])
    return findlast(>((1 + top) / 2), rho)
end

"""Integral of `((r - r0) / h)^m r^k` from `a` to `b`, k = 0 or 1."""
function moment(a, b, r0, h, m, k)
    F(z) = z^(m + 1) / (m + 1) * h * (k == 1 ? r0 : 1.0) + (k == 1 ? z^(m + 2) / (m + 2) * h^2 : 0.0)
    return F((b - r0) / h) - F((a - r0) / h)
end

"""Position of the sharp shock with the same mass; `rho`: cell averages of a column, `r`: its nodes."""
function locate_area(rho, r; polar=true, gap=3, fit=6, deg=2)
    k = polar ? 1 : 0
    w = diff(r .^ (k + 1)) ./ (k + 1)
    j = edge(rho)
    lo, hi = j - gap - fit + 1, min(j + 5, length(rho)) # first and last cell of the balance
    lo < 1 && return NaN
    r0, h = (r[j] + r[j+1]) / 2, r[j+1] - r[j]
    # averages of s^m over the cells, so that the fit treats the data as averages
    A = [moment(r[i], r[i+1], r0, h, m, k) / w[i] for i in lo:lo+fit-1, m in 0:deg]
    q = A \ rho[lo:lo+fit-1]
    a, b = r[lo], r[hi+1]
    mass = sum(rho[i] * w[i] for i in lo:hi)
    f(s) = sum(q[m+1] * moment(a, s, r0, h, m, k) for m in 0:deg) + (b^(k + 1) - s^(k + 1)) / (k + 1) - mass
    return bisect(f, r[j-gap-1], r[min(j + 5, length(r))])
end

function locate_mid(rho, r)
    c = mid(r)
    j = edge(rho)
    half = (1 + mean(rho[max(j - 4, 1):max(j - 3, 1)])) / 2
    j = findlast(>(half), rho)
    return c[j] + (rho[j] - half) / (rho[j] - rho[j+1]) * (c[j+1] - c[j])
end

"""Whether the nodes of a polar grid keep their radius along the wall; if not, the grid follows a front."""
function followed(x, y)
    j = size(x, 2) ÷ 2 + 1
    r = hypot.(x[:, j], y[:, j])
    return maximum(r) - minimum(r) > 1e-9
end

"""
Shock points `P[n, 1:2]` of a cylinder field, one per ray; the angle from the front is limited to `amax` degrees.
`p` is needed for `:erf` only.
"""
function points(x, y, rho, p=nothing; method=:area, amax=75.0)
    a = mid(atan.(y[:, end], -x[:, end]))
    use = findall(<(amax), rad2deg.(a))
    R = hypot.(x, y)
    follow = followed(x, y)
    if method == :erf
        follow && throw(ArgumentError("the error-function locator works on polar grids only"))
        return points_erf(R[1, :], a, rho, p, use)
    end
    f = method == :area ? locate_area : locate_mid
    column(i) = follow ? (R[i, :] .+ R[i+1, :]) ./ 2 : R[1, :]
    s = [f(rho[i, :], column(i)) for i in use]
    ok = isfinite.(s)
    return [-s[ok] .* cos.(a[use[ok]]) s[ok] .* sin.(a[use[ok]])]
end

"""
The error-function locator. Python interpolates on a Delaunay triangulation of the cell centres; here the
interpolation is bilinear in radius and angle, so results agree to about three decimals, not to rounding.
"""
function points_erf(r, a, rho, p, use; m=6)
    c = mid(r)
    da = a[2] - a[1]
    function at(q, X, Y) # value at a point, `NaN` outside; the flow is symmetric about y = 0
        s, t = hypot(X, Y), abs(atan(Y, -X)) / da + 0.5
        (c[1] <= s <= c[end] && t <= length(a)) || return NaN
        j = min(searchsortedlast(c, s), length(c) - 1)
        i = min(floor(Int, t), length(a) - 1)
        u, v, l = (s - c[j]) / (c[j+1] - c[j]), t - i, max(i, 1) # i = 0: between the axis and its mirror image
        return (1 - u) * ((1 - v) * q[l, j] + v * q[i+1, j]) + u * ((1 - v) * q[l, j+1] + v * q[i+1, j+1])
    end
    out = Vector{Float64}[]
    for i in use
        j = edge(rho[i, :])
        h = (c[j+1] - c[j-1]) / 2
        o = c[j] .* [-cos(a[i]), sin(a[i])]
        e = 1.5h
        n = [at(p, o[1] - e, o[2]) - at(p, o[1] + e, o[2]), at(p, o[1], o[2] - e) - at(p, o[1], o[2] + e)]
        n ./= hypot(n...)
        n[1] > 0 && (n = -n)
        ξ = range(-m * h, m * h; length=2m + 1)
        v = [at(rho, (o .+ t .* n)...) for t in ξ]
        all(isfinite, v) || continue
        push!(out, o .+ fit_erf(ξ, v, h, m) .* n)
    end
    return permutedims(reduce(hcat, out))
end

"""Centre of the error function that fits `v(ξ)` best: Levenberg-Marquardt with bounds."""
function fit_erf(ξ, v, h, m)
    lo, hi = [0, 0, -m * h, 0.02h], [Inf, Inf, m * h, 4h]
    s = [max(mean(v[1:3]), 1e-6), max(mean(v[end-2:end]), 1e-6), 0.0, 0.5h]
    model(s) = [(s[1] + s[2]) / 2 + (s[2] - s[1]) / 2 * erf((t - s[3]) / s[4]) for t in ξ]
    g = model(s) - v
    μ = 1e-3
    for _ in 1:200
        J = zeros(length(ξ), 4)
        for (k, t) in enumerate(ξ)
            z = (t - s[3]) / s[4]
            E, D = erf(z), (s[2] - s[1]) / sqrt(π) * exp(-z^2)
            J[k, :] = [(1 - E) / 2, (1 + E) / 2, -D / s[4], -D * z / s[4]]
        end
        H, G = J' * J, J' * g
        free = findall(i -> !(s[i] <= lo[i] && G[i] > 0 || s[i] >= hi[i] && G[i] < 0) && H[i, i] > 1e-14, 1:4)
        new = copy(s)
        new[free] -= (H[free, free] + μ * Diagonal(diag(H)[free])) \ G[free]
        new[4] = clamp(new[4], s[4] / 2, 2s[4]) # a long first step can land on a jump too sharp to move
        new = clamp.(new, lo, hi)
        gn = model(new) - v
        if sum(abs2, gn) <= sum(abs2, g)
            done = norm((new - s) ./ [1, 1, h, h]) < 1e-12
            s, g, μ = new, gn, max(μ / 5, 1e-9) # never zero: a sharp jump makes H singular
            done && break
        else
            μ *= 4
            μ > 1e12 && break
        end
    end
    return s[3]
end

mirrored(P) = vcat(reverse(P; dims=1) .* [1 -1], P)

"""Smoothing splines of both coordinates against arc length, mirrored about y = 0, with λ = ell⁴ / 10."""
function curve(P, ell=ELL)
    Q = mirrored(P)
    s = [0; cumsum(hypot.(diff(Q[:, 1]), diff(Q[:, 2])))]
    return SmoothingSpline(s, Q[:, 1], ell^4 / 10), SmoothingSpline(s, Q[:, 2], ell^4 / 10), s
end

"""x, y and curvature along the smoothed curve."""
function curvature(P, ell=ELL, n=2001)
    X, Y, s = curve(P, ell)
    t = range(s[1], s[end]; length=n)
    κ = map(t) do u
        x′, y′, x″, y″ = X(u, 1), Y(u, 1), X(u, 2), Y(u, 2)
        abs(x′ * y″ - y′ * x″) / (x′^2 + y′^2)^1.5
    end
    return X.(t), Y.(t), κ
end

"""Stand-off and curvature on the axis."""
function nose(P, ell=ELL)
    x, _, κ = curvature(P, ell)
    i = length(x) ÷ 2 + 1
    return -x[i] - 1, κ[i]
end

"""Root-mean-square distance of the points from their own smoothed curve."""
function roughness(P, ell=ELL)
    X, Y, s = curve(P, ell)
    Q = mirrored(P)
    return sqrt(mean((X.(s) .- Q[:, 1]) .^ 2 .+ (Y.(s) .- Q[:, 2]) .^ 2))
end

end
