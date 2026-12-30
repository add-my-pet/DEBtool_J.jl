using Aqua, DEBtool_J, Test

Aqua.test_all(DEBtool_J)

include("species/Emydura_macquarii/estimate.jl")
include("parameters.jl")
include("forcing.jl")
include("temperature.jl")
include("reachable.jl")
@testset "Trait database" include("traitdb.jl")
