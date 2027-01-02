#!/usr/bin/env julia
# Write the tables to julia/tables/ and the figures to julia/figures/, all or the ones named:
#
#     julia --project=julia -t auto julia/scripts/analysis.jl [verification locators rotated wedge cylinder alignment]
using DGSA

const PARTS = (
    verification=DGSA.Verification, locators=DGSA.Locators, rotated=DGSA.Rotated,
    wedge=DGSA.Wedge, cylinder=DGSA.Cylinder, alignment=DGSA.Alignment,
)
dir = mkpath(joinpath(DGSA.Fields.ROOT, "julia", "tables"))
for k in (isempty(ARGS) ? keys(PARTS) : Symbol.(ARGS))
    open(PARTS[k].table, joinpath(dir, "$k.txt"), "w")
    PARTS[k].figures()
    println(k)
end
