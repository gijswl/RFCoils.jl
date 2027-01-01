module RFCoils

using BlockArrays
using HCubature
using LinearAlgebra
using StaticArrays
using SpecialFunctions

const μ0 = 4π * 1e-7

export green_axisymmetric
include("greens.jl")

include("elements.jl")

include("integration.jl")

include("assembly.jl")

export Circuit, solve
include("circuit.jl")

export solenoid_round_surface
include("geometry.jl")

end # module RFCoils
