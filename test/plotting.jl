using Test, Makie
include("turtle.jl")

result = simulate_turtle()
axis_count(figure) = count(x -> x isa Axis, figure.content)

@testset "Plots" begin
    @test axis_count(plot_powers(result; against=:W_w)) == 1
    @test axis_count(plot_weights(result)) == 1
    # dies as a juvenile
    @test axis_count(plot_weights(simulate_turtle(; par=merge(turtle_par, (; h_a=Param(1e-6; units=u"1/d^2")))))) == 1
    # weights and powers, then a panel for each variable
    @test axis_count(plot_outputs(result; variables=(:L_w, (:heat, :free_energy_dissipation)))) == 4
    @test_throws ArgumentError plot_outputs(result; variables=((:L_w, :heat),))
    @test_throws ArgumentError plot_outputs(result; variables=())
    @test plot(turtle_model(); tspan=(0.0, 1000.0)) isa Figure
end
