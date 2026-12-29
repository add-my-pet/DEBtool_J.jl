using DEBtool_J, Test
using DEBtool_J: all_parameters

isdefined(Main, :load_species) || include(joinpath(dirname(pathof(DEBtool_J)), "../test/test_utils.jl"))

@testset "All parameters are type stable" begin
    (; organism, par) = include(joinpath(_speciespath("Emydura_macquarii"), "pars_init_Emydura_macquarii.jl"))
    p = strip(par)
    all_par = @inferred all_parameters(organism, p)
    # Males have their own puberty threshold, and the female birth threshold
    @test all_par.male.E_Hp == p.E_Hpm
    @test all_par.male.E_Hb == p.E_Hb
end
