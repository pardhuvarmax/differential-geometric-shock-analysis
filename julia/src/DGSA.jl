"""
Differential-geometric shock analysis: the Julia version of the analysis in python/, file by file.

Arrays follow Julia's order: the first index runs along the wall, the second away from it, so a field is `rho[i, j]`
where Python has `rho[j, i]`.
"""
module DGSA

include("numerics.jl")      # what Python takes from NumPy and SciPy
include("fields.jl")
include("shock.jl")
include("shockfit.jl")
include("reference.jl")
include("riemann.jl")
include("style.jl")
include("verification.jl")
include("locators.jl")
include("rotated.jl")
include("wedge.jl")
include("cylinder.jl")
include("alignment.jl")

end
