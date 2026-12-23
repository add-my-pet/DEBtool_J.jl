module FeedingTests

using DEBtool_J, DataInterpolations, ModelParameters, Test, Unitful
using StaticArrays: SVector
using DEBtool_J: Flatten, MetabolismBehaviorEnvironment
using DEBtool_J.SciMLBase: add_tstop!, DiscreteCallback

par = (; defaultchemistry("Chordata", "Reptilia")...,
    T_ref=293.15u"K",
    z=Param(13.2002; units=nothing), v=Param(0.060464; units=u"cm/d"), κ=Param(0.7362; units=nothing),
    p_M=Param(16.4025; units=u"J/d/cm^3"), k_J=Param(0.00060219; units=u"1/d"), E_G=Param(7857.8605; units=u"J/cm^3"),
    E_Hb=Param(1.366e4; units=u"J"), E_Hp=Param(1.168e7; units=u"J"),
    h_a=Param(1.211e-9; units=u"1/d^2"), del_M=Param(0.61719; units=nothing),
    p_T=Const(0.0; units=u"J/d/cm^2"), T_A=Const(8000.0; units=u"K"), κ_R=Const(0.95; units=nothing),
    f=Const(1.0; units=nothing), s_G=Const(0.0001; units=nothing),
    F_m=Const(6.5; units=u"l/d/cm^2"), κ_X=Const(0.8; units=nothing), κ_P=Const(0.1; units=nothing),
    λ=Const(0.5; units=nothing), U_B=Const(2.0; units=u"d/cm"),
    E_sm=Const(800.0; units=u"J/cm^3"), δ_X=Const(0.8; units=nothing), f_S=Const(1.0; units=nothing),
)
sp = stripparams(par)
T = u"K"(25.0u"°C")
response = ArrheniusResponse(sp)
constant(food) = ConstantEnvironment(; temperature=T, food, temperatureresponse=response)
# Fed, then no food from day `t_stop`
function fed_until(t_stop; days=collect(0.0:1.0:6000.0))
    Environment(; time=days, temperature=fill(T, length(days)), food=[d < t_stop ? 1.0 : 0.0 for d in days],
        temperatureresponse=response, interpolation=LinearInterpolation)
end
animal(; kw...) = std_animal(; temperatureresponse=response, kw...)
run(metabolism, environment; tspan=(0.0, 4000.0)) =
    simulate(Simulator(; tspan), MetabolismBehaviorEnvironment(; metabolism, environment, par))
final(result) = last(states(result)).metabolism

@testset "Food density" begin
    cpar = DEBtool_J.all_parameters(animal(), sp)
    # A K in the parameters replaces the derived one
    cpar_K = DEBtool_J.all_parameters(animal(), merge(sp, (; K=2.0)))
    @test functional_response(FoodDensity(), 2.0, cpar_K) == 0.5
    X = cpar.K * 7 / 3 # f = 0.7, in the units of the derived K
    scaled = final(run(animal(), constant(0.7)))
    density = final(run(animal(; food=FoodDensity()), constant(X)))
    @test density.L ≈ scaled.L rtol = 1e-6
    @test density.E_R ≈ scaled.E_R rtol = 1e-6
end

@testset "Stomach" begin
    f = 0.6
    stomach = Stomach()
    result = run(animal(; stomach), constant(f))
    m = final(result)
    @test keys(m)[end] == :E_s
    output = outputs(result, 4000.0)
    # Fullness settles where assimilation matches food: s = f s_K / (1 + s_K - f)
    s_K = 0.01
    @test output.gut_fullness ≈ f * s_K / (1 + s_K - f) rtol = 1e-3
    cpar = result.mbe.par
    p_A_unfed = f * cpar.p_Am * m.L^2 * DEBtool_J.getattime(constant(f), :tempcorrection, 0.0)
    @test output.p_A ≈ p_A_unfed rtol = 1e-3
    @test output.p_X ≈ output.p_A / sp.κ_X rtol = 1e-3
    # Growth close to that without a stomach
    @test m.L ≈ final(run(animal(), constant(f))).L rtol = 1e-2
    # A full stomach keeps the animal assimilating after feeding stops
    stopped = run(animal(; stomach), fed_until(3000.0))
    @test outputs(stopped, 3000.5).p_A > 0.5 * outputs(stopped, 2999.0).p_A
    @test outputs(run(animal(), fed_until(3000.0)), 3000.5).p_A < 0.01 * outputs(stopped, 2999.0).p_A
end

@testset "Reproductive crowding" begin
    cpar = DEBtool_J.all_parameters(animal(), sp)
    state = (; L=10.0u"cm", E_R=1e6u"J")
    free = stomach_capacity(Stomach(), state, cpar)
    crowded = stomach_capacity(Stomach(; crowding=ReproductiveCrowding()), state, cpar)
    @test free ≈ sp.E_sm * state.L^3
    @test crowded < free
    full = (; L=10.0u"cm", E_R=1e9u"J")
    @test stomach_capacity(Stomach(; crowding=ReproductiveCrowding()), full, cpar) ≈ 0.05 * free
    retained = (; state..., n_e=5.0, L_e=1.0u"cm", E_e=1e3u"J")
    @test stomach_capacity(Stomach(; crowding=ReproductiveCrowding()), retained, cpar) < crowded
    # An animal that eats faster than it digests (a given {p_Xm} above {p_Am}/κ_X):
    # food that nearly fills an uncrowded stomach overfills a crowded one, which then
    # takes in no more than it assimilates
    gorging = merge(cpar, (; p_Xm=3 * cpar.p_Xm))
    adult = (; E=5e6u"J", L=10.0u"cm", E_H=sp.E_Hp, E_R=1e6u"J", s_M=1.0, E_s=0.99 * free)
    ingestion(stomach) = first(metabolic_powers(animal(; stomach), Adult(), adult, gorging, constant(1.0), 0.0)).p_X
    p_X_free = ingestion(Stomach())
    p_X_crowded = ingestion(Stomach(; crowding=ReproductiveCrowding()))
    @test p_X_crowded < 0.99 * p_X_free
end

@testset "Starvation" begin
    t_stop = 3000.0
    environment = fed_until(t_stop)
    tspan = (0.0, 6000.0)
    L_stop(result) = result(t_stop).metabolism.L
    # Standard model: structure shrinks
    standard = run(animal(), environment; tspan)
    @test final(standard).L < L_stop(standard)
    @test final(standard).E_R < zero(final(standard).E_R) # maturity maintenance overdraws the buffer
    # Buffer first: structure is held while the buffer pays, then shrinks, and the
    # animal dies at δ_X of its largest length
    starving = run(animal(; starvation=BufferFirst()), environment; tspan)
    death = time_of_death(starving)
    @test !isnothing(death)
    E_R_stop = starving(t_stop).metabolism.E_R
    held = filter(t -> t > t_stop && starving(t).metabolism.E_R > 0.1 * E_R_stop, ustrip.(u"d", times(starving)))
    @test !isempty(held)
    @test all(t -> isapprox(starving(t).metabolism.L, L_stop(starving); rtol=1e-3), held)
    m = final(starving)
    @test m.L ≈ 0.8 * m.L_max rtol = 1e-6
    @test m.S == 0
    @test m.E_R > -1e-6u"J"
    # Unpaid maturity maintenance lowers maturity, unless k_J' = 0
    @test m.E_H < sp.E_Hp
    @test final(run(animal(; starvation=BufferFirst(; maturity_decay=0.0u"1/d")), environment; tspan)).E_H ≈ sp.E_Hp
    # Shrinking instead of death: shrinking speeds up ageing, which kills it later
    shrinking = run(animal(; starvation=BufferFirst(; fallback=Shrink())), environment; tspan)
    @test time_of_death(shrinking) > death
    @test final(shrinking).L < 0.5 * L_stop(shrinking)
    @test 0.5 < outputs(shrinking, ustrip(u"d", time_of_death(shrinking)) - 1).unpaid_maintenance <= 1
    @test !hasproperty(final(shrinking), :L_max)
    # With a batch, the rest of the buffer pays first by default
    batch = Spawning(; batch=BatchPreparation())
    state = (; E_R=1e5u"J", E_B=0.5e5u"J")
    @test DEBtool_J.buffer_pools(state, sp) == (1e5u"J" - 0.5e5u"J" / sp.κ_R, 0.5e5u"J" / sp.κ_R)
    @test DEBtool_J.ordered(BatchFirst(), 1, 2) == (2, 1)
    @test !isnothing(time_of_death(run(animal(; reproduction=batch, starvation=BufferFirst()), environment; tspan)))
end

@testset "Egg viability and spawning while starving" begin
    cpar = DEBtool_J.all_parameters(animal(), sp)
    e_min = DEBtool_J.minimum_viable_reserve_density(cpar)
    @test 0.01 < e_min < 0.1
    viable = DEBtool_J.viable_eggs(MaternalReserveDensity(), cpar)
    L = 10.0u"cm"
    @test viable((; E=2e_min * cpar.E_m * L^3, L))
    @test !viable((; E=e_min / 2 * cpar.E_m * L^3, L))
    @test DEBtool_J.viable_eggs(FixedEggEnergy(1.0u"J"), cpar)((; E=0.0u"J", L))
    # Food stops at t_stop; breeding opens later, once the buffer pays maintenance
    t_stop, t_breed = 3000.0, 3060.0
    days = collect(0.0:1.0:4000.0)
    environment = Environment(; time=days, temperature=fill(T, length(days)),
        food=[d < t_stop ? 1.0 : 0.0 for d in days], breeding=[d < t_breed ? 0.0 : 1.0 for d in days],
        temperatureresponse=response, interpolation=LinearInterpolation)
    E_0 = run(animal(), constant(1.0); tspan=(0.0, 1.0))(0.0).metabolism.E
    reproduction = Spawning(; clutch_size=1, maternal_effect=FixedEggEnergy(E_0))
    spawned(spawning) =
        final(run(animal(; reproduction, starvation=BufferFirst(; spawning)), environment; tspan=(0.0, 3500.0))).N
    @test spawned(false) == 0
    @test spawned(true) > 0
end

# Meets prey every `interval` days, each kind in turn, and swallows it if it can
struct Predation{P} <: DEBtool_J.AbstractBehavior
    prey::P
    interval::Float64
end
DEBtool_J.rates(s::DEBtool_J.AbstractScaling, state, stage::DEBtool_J.AbstractLifeStage, ::Predation, mbe, t) =
    DEBtool_J.rates(s, state, stage, DEBtool_J.NullBehavior(), mbe, t)
function DEBtool_J.event_callback(stage, tr::DEBtool_J.AbstractTransition, b::Predation, template)
    encounter(u, t, integrator) = t > 0 && rem(t, b.interval) == 0
    function swallow!(integrator)
        (; components, par) = integrator.p.val
        prey = b.prey[mod1(round(Int, integrator.t / b.interval), length(b.prey))]
        update_state!(integrator, template) do state
            m = state.metabolism
            can_ingest(components, stage, m, par, prey) || return state
            merge(state, (; metabolism=ingest(components, m, prey)))
        end
    end
    schedule(c, u, t, integrator) = foreach(τ -> add_tstop!(integrator, τ),
        (ceil(t / b.interval) * b.interval):b.interval:last(integrator.sol.prob.tspan))
    return DiscreteCallback(encounter, swallow!; initialize=schedule)
end

@testset "Discrete prey and gape" begin
    par_gape = (; par..., E_sm=Const(3000.0; units=u"J/cm^3"))
    cpar = DEBtool_J.all_parameters(animal(), stripparams(par_gape))
    stomach = Stomach(; gape=Gape(; ratio=0.4))
    lizard = Prey(; energy=2000.0u"J", width=0.8u"cm")
    rat = Prey(; energy=20_000.0u"J", width=1.4u"cm")
    small = (; L=1.5u"cm", E_s=0.0u"J")
    big = (; L=3.0u"cm", E_s=0.0u"J")
    snake = animal(; stomach)
    @test gape_width(Gape(; ratio=0.4), small, cpar) ≈ 0.4 * 1.5u"cm" / sp.del_M
    @test can_ingest(snake, Juvenile(), small, cpar, lizard)
    @test !can_ingest(snake, Juvenile(), small, cpar, rat) # too wide
    @test can_ingest(snake, Juvenile(), big, cpar, rat)
    @test !can_ingest(snake, Juvenile(), merge(big, (; E_s=stomach_capacity(stomach, big, cpar))), cpar, rat) # full
    @test !can_ingest(snake, Embryo(), big, cpar, lizard)
    @test !can_ingest(animal(), Juvenile(), big, cpar, lizard)
    @test ingest(snake, big, rat).E_s == rat.energy
    @test_throws ArgumentError ingest(animal(), big, rat)
    # Rats, once they fit the gape, more than make up for the lizards missed before
    hunt(prey) = simulate(Simulator(; tspan=(0.0, 3000.0)), MetabolismBehaviorEnvironment(;
        metabolism=snake, behavior=Predation(prey, 2.0), environment=constant(0.0), par=par_gape))
    lizards = hunt((lizard,))
    both = hunt((lizard, rat))
    @test both(300.0).metabolism.L < lizards(300.0).metabolism.L
    @test final(both).L > 1.5 * final(lizards).L
end

@testset "Wet weights and water" begin
    result = run(animal(; stomach=Stomach()), constant(0.6))
    output = outputs(result, 4000.0)
    cpar = result.mbe.par
    m = final(result)
    @test output.W_s ≈ m.E_s * cpar.w_X / (sp.mu_X * sp.d_X) * 1u"g/cm^3"
    @test output.W_w ≈ output.W_V + output.W_E + output.W_R + output.W_s
    @test output.body_water ≈ output.W_w - output.W_d
    @test iszero(outputs(run(animal(), constant(0.6)), 4000.0).W_s)
    # Water with each dry flux, at its dry density; N-waste dry by default
    @test output.food_water ≈ output.food_intake * (1u"g/cm^3" / sp.d_X - 1)
    @test output.faeces_water ≈ output.faeces_production * (1u"g/cm^3" / sp.d_P - 1)
    @test iszero(output.N_waste_water)
    @test output.water_gain ≈ output.food_water + output.metabolic_water - output.faeces_water
    # Drier eggs: the buffer weighs less wet, the same dry
    drier = (; d_R=2 * sp.d_E, d_N=0.5u"g/cm^3")
    wet(p) = DEBtool_J.body_weights(m, p)
    @test wet(merge(cpar, drier)).W_R ≈ wet(cpar).W_R / 2
    @test wet(merge(cpar, drier)).W_d ≈ wet(cpar).W_d
    J_N = DEBtool_J.water_fluxes((; food=0.0u"g/d", faeces=0.0u"g/d", N_waste=1.0u"g/d"), 0.0u"g/d", merge(cpar, drier))
    @test J_N.N_waste_water ≈ 1.0u"g/d"
end

@testset "Missing parameters" begin
    no_E_sm = Base.structdiff(par, NamedTuple{(:E_sm,)})
    @test_throws ArgumentError simulate(Simulator(; tspan=(0.0, 10.0)),
        MetabolismBehaviorEnvironment(; metabolism=animal(; stomach=Stomach()), environment=constant(1.0), par=no_E_sm))
    no_δ_X = Base.structdiff(par, NamedTuple{(:δ_X,)})
    @test_throws ArgumentError simulate(Simulator(; tspan=(0.0, 10.0)), MetabolismBehaviorEnvironment(;
        metabolism=animal(; starvation=BufferFirst()), environment=constant(1.0), par=no_δ_X))
end

# Measured in a function, so that the result is not boxed
allocations(rhs, u, stage, t) = @allocated rhs(u, stage, t)

@testset "Type stable and non-allocating" begin
    for metabolism in (
        animal(; stomach=Stomach(), starvation=BufferFirst()),
        animal(; food=FoodDensity(), stomach=Stomach(; crowding=ReproductiveCrowding()),
            starvation=BufferFirst(; order=BatchFirst()), reproduction=Spawning(; batch=BatchPreparation())),
        animal(; stomach=Stomach(), reproduction=Spawning(; development=Viviparity()),
            starvation=BufferFirst(; fallback=Shrink())),
    )
        # Food density in the units of a unitless K
        par_K = (; par..., K=Const(2.0; units=nothing))
        model = MetabolismBehaviorEnvironment(; metabolism, environment=fed_until(3000.0), par=par_K)
        cpar = DEBtool_J.all_parameters(metabolism, stripparams(par_K))
        model = MetabolismBehaviorEnvironment(metabolism, model.behavior, model.environment, cpar)
        state = DEBtool_J.initialise_state(Simulator(; tspan=(0.0, 4000.0)), model)
        m = merge(state.metabolism, (; L=10.0u"cm", E=1e5u"J", E_R=1e5u"J", E_s=1e4u"J"))
        hasproperty(m, :n_e) && (m = merge(m, (; n_e=5.0, E_e=5e4u"J", L_e=0.1u"cm", E_He=100.0u"J")))
        u = SVector(Flatten.flatten(merge(state, (; metabolism=m)), AbstractFloat))
        scaling = DEBtool_J.Unscaled()
        rhs = DEBtool_J.StateReconstructor((state, stage, t) -> DEBtool_J.rates(scaling, state, stage, t), state, u"d")
        stage = DEBtool_J.rebuild(Adult(), DEBtool_J.ode_parameters(scaling, model))
        for t in (100.0, 3500.0) # fed, and starving
            @inferred rhs(u, stage, t)
            rhs(u, stage, t)
            @test allocations(rhs, u, stage, t) == 0
        end
    end
end

end
