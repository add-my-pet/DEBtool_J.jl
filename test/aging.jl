using Test
using DEBtool_J: all_parameters, compute_transition_state, MetabolismBehaviorEnvironment
include("turtle.jl")

@testset "Survival is exp(-∫h_A dt)" begin
    result = simulate_turtle()
    @test isnothing(time_of_death(result))
    ts = range(extrema(ustrip.(u"d", times(result)))...; length=4001)
    h_A = [ustrip(u"d^-1", result(t).metabolism.h_A) for t in ts]
    ∫h_A = sum((h_A[2:end] .+ h_A[1:end-1]) / 2 .* diff(ts))
    @test result(last(ts)).metabolism.S ≈ exp(-∫h_A) rtol = 1e-3
end

@testset "Death ends the simulation in any stage" begin
    result = simulate_turtle(; par=merge(turtle_par, (; h_a=Param(1e-6; units=u"1/d^2"))))
    death = time_of_death(result)
    @test last(times(result)) == death
    @test result(death).metabolism.S ≈ 0.5 rtol = 1e-6
    @test first.(transition_times(result)) == [Birth(), Death()]
end

@testset "Holometabolous insects age only as imagos" begin
    (; par) = include(joinpath(@__DIR__, "species", "Spodoptera_frugiperda", "pars_init_Spodoptera_frugiperda.jl"))
    sp = stripparams(par)
    environment = ConstantEnvironment(; temperature=u"K"(25.0u"°C"), food=1.0,
        temperatureresponse=LowAndHighTorporResponse(sp))
    metabolism = hex_animal(6; temperatureresponse=LowAndHighTorporResponse(sp))
    result = simulate(Simulator(; tspan=(0.0, 200.0)), MetabolismBehaviorEnvironment(; metabolism, environment, par))
    emergence = last(only(filter(pair -> first(pair) isa Emergence, transition_times(result))))
    @test result(emergence).metabolism.S == 1
    @test time_of_death(result) > emergence
end

@testset "Life span" begin
    # Slow ageing, so the growth period that estimation ignores is short
    par = merge(turtle_par, (; h_a=Param(1.211e-13; units=u"1/d^2")))
    organism = std_animal()
    life_span(T) = let
        environment = ConstantEnvironment(; temperature=T, food=1.0,
            temperatureresponse=ArrheniusResponse(stripparams(par)))
        result = simulate(Simulator(; tspan=(0.0, 1e6)), MetabolismBehaviorEnvironment(; metabolism=organism, environment, par))
        birth = last(first(transition_times(result)))
        time_of_death(result) - birth
    end
    T_ref, T = par.T_ref, u"K"(25.0u"°C")
    estimated = compute_transition_state(Estimator(), organism, all_parameters(organism, stripparams(par)))[Death()].derived.t
    @testset "the median matches the estimated mean" begin
        @test life_span(T_ref) ≈ estimated rtol = 0.01
    end
    @testset "is temperature corrected" begin
        (; T_A) = stripparams(par)
        TC = exp(T_A / T_ref - T_A / T)
        @test life_span(T_ref) / life_span(T) ≈ TC rtol = 1e-3
    end
end
