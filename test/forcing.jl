using DEBtool_J, ModelParameters, Test, Unitful
using DEBtool_J: predict_variate, all_parameters, compute_transition_state, food_level, ParameterRef
isdefined(Main, :load_species) || include(joinpath(dirname(pathof(DEBtool_J)), "../test/test_utils.jl"))

@testset "Food over time" begin
    (; organism, par) = load_species("Emydura_macquarii")
    pars = all_parameters(organism, stripparams(par))
    e = Estimator()
    transitions = compute_transition_state(e, organism, pars)
    times = [0.0, 20.0, 150.0, 400.0, 2000.0]u"d"
    TC = 0.8
    data = Univariate(TimeSince{Birth}(times), Length(fill(1.0u"cm", length(times))))
    constant = predict_variate(data, e, organism, pars, transitions, TC)

    @testset "a constant series is constant food" begin
        series = LinearSeries([0.0, 100.0]u"d", [pars.f, pars.f])
        @test predict_variate(AtFood(series, data), e, organism, pars, transitions, TC) ≈ constant rtol = 1e-6
    end

    @testset "series values are resolved from parameters" begin
        spec = Dict("series" => Dict("times" => [0, 100], "units" => "d",
            "parameters" => ["f_0", "f_100"]))
        series = food_level(spec)
        @test series.values == [ParameterRef(:f_0), ParameterRef(:f_100)]
        pars_f = merge(pars, (; f_0=0.9, f_100=0.5))
        low = predict_variate(AtFood(series, data), e, organism, pars_f, transitions, TC)
        @test first(low) ≈ first(constant) rtol = 1e-4
        @test all(low[2:end] .< constant[2:end])
    end

    @testset "food series are only for time series" begin
        series = LinearSeries([0.0, 100.0]u"d", [pars.f, pars.f])
        @test_throws ArgumentError DEBtool_J.conditions(AtFood(series, Birth(1.0u"cm")), e, organism, pars, transitions)
    end
end
