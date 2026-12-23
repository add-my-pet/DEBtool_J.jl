using DEBtool_J, ModelParameters, Test, Unitful
using DEBtool_J: all_parameters, compute_transition_state, check_reachable, predict
isdefined(Main, :load_species) || include(joinpath(dirname(pathof(DEBtool_J)), "../test/test_utils.jl"))

@testset "Unreachable transitions" begin
    (; organism, par, data) = load_species("Emydura_macquarii")
    e = Estimator()
    primary = stripparams(par)
    # Maturity at ultimate size is far below these puberty thresholds
    female = merge(primary, (; E_Hp=primary.E_Hp * 1e3))
    male = merge(primary, (; E_Hpm=primary.E_Hpm * 1e3))

    @testset "are returned in place of the transitions" begin
        @test compute_transition_state(e, organism, all_parameters(organism, primary)) isa DEBtool_J.Transitions
        u = compute_transition_state(e, organism, all_parameters(organism, female))
        @test u isa Unreachable
        @test u.transition isa Puberty
        @test compute_transition_state(e, organism, all_parameters(organism, male)).transition isa Male{<:Puberty}
    end

    @testset "fail predictions" begin
        @test predict(e, organism, primary, data.data, data.temperature, 1).info
        @test !predict(e, organism, female, data.data, data.temperature, 1).info
    end

    @testset "are errors before estimating" begin
        @test isnothing(check_reachable(e, organism, primary, data.data))
        @test_throws Unreachable check_reachable(e, organism, female, data.data)
    end

    @testset "at the food level of some data fail predictions" begin
        low_food = DEBtool_J.ConstructionBase.setproperties(data.data, (; length=(AtFood(0.05, Female(Puberty(10.0u"cm"))),)))
        @test !predict(e, organism, primary, low_food, data.temperature, 1).info
    end
end
