using Aqua, DEBtool_J, Test

Aqua.test_all(DEBtool_J)

@testset "Reproduction" include("reproduction.jl")
@testset "Feeding" include("feeding.jl")

include("species/Emydura_macquarii/estimate.jl")
include("forcing.jl")
include("reachable.jl")
include("outputs.jl")
include("aging.jl")
include("plotting.jl")
