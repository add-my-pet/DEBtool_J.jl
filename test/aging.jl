using DEBtool_J, ModelParameters, Test, Unitful
using DEBtool_J: MetabolismBehaviorEnvironment, all_parameters, compute_transition_state
isdefined(Main, :load_species) || include(joinpath(dirname(pathof(DEBtool_J)), "../test/test_utils.jl"))

# Positions of the hazard rate and survival in the flattened ODE state
const H_A, SURVIVAL = 7, 8

const turtle = load_species("Emydura_macquarii")
const turtle_par = stripparams(parent(turtle.par))
function turtle_model(; T=u"K"(25.0u"°C"), death=MedianLifeSpan(), kw...)
    par = merge(parent(turtle.par), (; kw...))
    environment = ConstantEnvironment(; temperature=T, food=1.0,
        temperatureresponse=DEBtool_J.basetypeof(turtle.organism.temperatureresponse)(stripparams(par)))
    metabolism = DEBtool_J.ConstructionBase.setproperties(turtle.organism, (; death))
    return MetabolismBehaviorEnvironment(; metabolism, environment, par)
end
simulate_turtle(; tspan=(0.0, 2e5), kw...) = simulate(Simulator(; tspan), turtle_model(; kw...))
trapezoid(t, y) = sum((y[2:end] .+ y[1:end-1]) ./ 2 .* diff(t))

@testset "Survival is exp(-∫h_A dt)" begin
    sol = simulate_turtle(; tspan=(0.0, 3000.0), death=NoDeath())
    t = range(0.0, 3000.0; length=3001)
    @test 0.01 < sol(last(t))[SURVIVAL] < 0.99
    @test sol(last(t))[SURVIVAL] ≈ exp(-trapezoid(t, [sol(τ)[H_A] for τ in t])) rtol = 1e-4
end

@testset "Death ends the simulation in any stage" begin
    # Fast aging kills the turtle as a juvenile
    sol = simulate_turtle(; h_a=Param(1e-6; units=u"1/d^2"))
    @test last(sol.t) < 2e5
    @test last(sol.u)[SURVIVAL] ≈ 0.5 rtol = 1e-6
    # No death runs to the end of the time span
    @test last(simulate_turtle(; h_a=Param(1e-6; units=u"1/d^2"), death=NoDeath(), tspan=(0.0, 3000.0)).t) == 3000.0
end

@testset "The mean life span is ∫S dt" begin
    # AmP get_tm_s, as estimation, ignores the growth period: with slow aging it is
    # short against the life span, and the simulated mean is within 2% of the estimate
    h_a = Param(1.211e-13; units=u"1/d^2")
    simulated = mean_life_span(Simulator(; tspan=(0.0, 2e6)), turtle_model(; T=turtle_par.T_ref, h_a))
    pars = all_parameters(turtle.organism, stripparams(merge(parent(turtle.par), (; h_a))))
    transitions = compute_transition_state(Estimator(), turtle.organism, pars)
    @test simulated ≈ transitions[Death()].derived.a rtol = 0.02
    @test_throws ArgumentError mean_life_span(Simulator(; tspan=(0.0, 1e4)), turtle_model(; h_a))
end

@testset "Life span is temperature corrected" begin
    (; T_ref, T_A) = turtle_par
    T = u"K"(25.0u"°C")
    TC = exp(T_A / T_ref - T_A / T)
    @test last(simulate_turtle(; T=T_ref).t) / last(simulate_turtle(; T).t) ≈ TC rtol = 1e-4
end

@testset "Stages that age" begin
    aging(animal) = map(DEBtool_J.aging, values(DEBtool_J.lifestages(DEBtool_J.lifecycle(animal))))
    @test aging(std_animal()) == (NoAging(), Aging(), Aging())
    @test aging(stf_animal()) == (NoAging(), Aging(), Aging())
    # With a pupa, the larval instars do not age, so the imago starts afresh
    @test aging(hex_animal(2)) == (NoAging(), NoAging(), NoAging(), NoAging(), Aging())
    @test aging(hax_animal()) == (NoAging(), NoAging(), NoAging(), NoAging(), Aging())
    @test aging(hep_animal()) == (NoAging(), Aging(), Aging(), Aging())
end

@testset "Aging rates are type stable" begin
    s = Simulator(; tspan=(0.0, 3000.0))
    mbe = DEBtool_J._prepared(turtle_model())
    state = merge(DEBtool_J.initialise_state(s, mbe).metabolism, (; L=1.0u"cm"))
    me = (; environment=ConstantEnvironment(; tempcorrection=1.0, food=1.0),
        par=DEBtool_J.ode_parameters(DEBtool_J.Unscaled(), mbe).par)
    allocations(state, stage, me) = @allocated DEBtool_J.rates(DEBtool_J.Unscaled(), state, stage, me, 0.0)
    for stage in (DEBtool_J.Embryo(), DEBtool_J.Juvenile())
        @inferred DEBtool_J.rates(DEBtool_J.Unscaled(), state, stage, me, 0.0)
        allocations(state, stage, me)
        @test allocations(state, stage, me) == 0
    end
end
