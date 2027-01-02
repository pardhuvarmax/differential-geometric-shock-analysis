"""Shared plot style. Figures go to julia/figures/ (or to `FIG_DIR`) as PNG and PDF. Port of python/style.py."""
module Style

using CairoMakie
using ..Fields: ROOT

export NAVY, RED, TEAL, GOLD, GREY, SC, figure, panel, curve!, cells!, legend!, savefig
export DataAspect, lines!, scatterlines!, hlines!, barplot!, ylims!, xlims!, Legend, Colorbar, linkyaxes!

const NAVY, RED, TEAL, GOLD, GREY = "#1f4e79", "#b8352a", "#1b8a7a", "#c98a12", "#6b6b6b"

# colour, line and name of the schemes
const SC = (
    first=(color=GREY, linestyle=:dot, label="first order"),
    muscl=(color=NAVY, linestyle=:solid, label="MUSCL"),
    wenoz=(color=TEAL, linestyle=:dashdot, label="WENO5-Z"),
    teno=(color=RED, linestyle=:dash, label="TENO5"),
)

const THEME = Theme(
    fontsize=12.5,
    Axis=(
        topspinevisible=false, rightspinevisible=false, spinewidth=0.8, xtickwidth=0.8, ytickwidth=0.8,
        xticksize=4, yticksize=4, xgridcolor="#e4e4e0", ygridcolor="#e4e4e0", xgridwidth=0.7, ygridwidth=0.7,
        titlefont=:regular, titlesize=12.5,
    ),
    Legend=(framevisible=false, labelsize=11, patchsize=(22, 10), rowgap=1, padding=(2, 2, 2, 2)),
    Lines=(linewidth=1.8,),
)

"""Figure of a size in inches, as in Python."""
figure(w, h) = with_theme(() -> Figure(size=(96w, 96h), figure_padding=6), THEME)
panel(pos; kw...) = with_theme(() -> Axis(pos; kw...), THEME)
legend!(ax; kw...) = with_theme(() -> axislegend(ax; kw...), THEME)

"""Line in the style of a scheme."""
curve!(ax, x, y, r::Symbol; kw...) = lines!(ax, x, y; SC[r]..., kw...)

"""Coloured cells of a structured grid with the nodes `x[i, j]`, `y[i, j]`."""
function cells!(ax, x, y, v; colorrange, colormap=:magma)
    P, T, C = Point2f[], Int[], Float32[]
    for j in axes(v, 2), i in axes(v, 1)
        n = length(P)
        append!(P, (Point2f(x[a, b], y[a, b]) for (a, b) in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))))
        append!(T, n .+ (1, 2, 3, 1, 3, 4))
        append!(C, fill(Float32(v[i, j]), 4))
    end
    return mesh!(ax, P, permutedims(reshape(T, 3, :)); color=C, colorrange, colormap, shading=NoShading, rasterize=4)
end

"""Save a figure under the name `n`."""
function savefig(f, n)
    dir = get(ENV, "FIG_DIR", joinpath(ROOT, "julia", "figures"))
    mkpath(joinpath(dir, "pdf"))
    save(joinpath(dir, "pdf", "$n.pdf"), f; pt_per_unit=0.75)
    save(joinpath(dir, "$n.png"), f; px_per_unit=1.8)
    return f
end

end
