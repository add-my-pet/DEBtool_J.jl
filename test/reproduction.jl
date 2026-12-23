using DEBtool_J, DataInterpolations, ModelParameters, Test, Unitful
using StaticArrays: SVector
using DEBtool_J: Flatten, MetabolismBehaviorEnvironment

par = (; defaultchemistry("Chordata", "Reptilia")...,
    T_ref=293.15u"K",
    z=Param(13.2002; units=nothing), v=Param(0.060464; units=u"cm/d"), κ=Param(0.7362; units=nothing),
    p_M=Param(16.4025; units=u"J/d/cm^3"), k_J=Param(0.00060219; units=u"1/d"), E_G=Param(7857.8605; units=u"J/cm^3"),
    E_Hb=Param(1.366e4; units=u"J"), E_Hp=Param(1.168e7; units=u"J"),
    h_a=Param(1.211e-9; units=u"1/d^2"), del_M=Param(0.61719; units=nothing),
    p_T=Const(0.0; units=u"J/d/cm^2"), T_A=Const(8000.0; units=u"K"), κ_R=Const(0.95; units=nothing),
    f=Const(1.0; units=nothing), s_G=Const(0.0001; units=nothing),
    F_m=Const(6.5; units=u"l/d/cm^2"), κ_X=Const(0.8; units=nothing), κ_P=Const(0.1; units=nothing),
    E_Ho=Const(2000.0; units=u"J"), λ=Const(0.5; units=nothing), U_B=Const(2.0; units=u"d/cm"),
    f_S=Const(1.0; units=nothing),
)
sp = stripparams(par)
constant = ConstantEnvironment(; temperature=u"K"(25.0u"°C"), food=1.0, temperatureresponse=ArrheniusResponse(sp))
days = collect(0.0:1.0:4000.0)
in_season(t) = mod(t, 365) < 120
seasonal = Environment(; time=days, food=fill(1.0, length(days)),
    temperature=[u"K"((22.0 + 6sin(2π * d / 365)) * u"°C") for d in days],
    breeding=[in_season(d) ? 1.0 : 0.0 for d in days],
    temperatureresponse=ArrheniusResponse(sp), interpolation=LinearInterpolation)
tspan = (0.0, 4000.0)
mbe(reproduction, environment=constant; par=par) =
    MetabolismBehaviorEnvironment(; metabolism=std_animal(; reproduction), environment, par)
run(args...; kw...) = simulate(Simulator(; tspan), mbe(args...; kw...))
final(result) = last(states(result)).metabolism

reference = run(BufferReproduction())
E_0 = reference(0.0).metabolism.E
buffer_total = sp.κ_R * final(reference).E_R # egg energy if nothing were spawned

@testset "BufferReproduction adds no state" begin
    @test keys(final(reference)) == (:E, :L, :E_H, :E_R, :s_M, :q, :h_A, :S)
end

@testset "Oviparity conserves energy" begin
    m = final(run(Spawning(; clutch_size=5, maternal_effect=FixedEggEnergy(E_0))))
    @test m.N > 0 && isinteger(m.N / 5)
    @test m.N * E_0 + sp.κ_R * m.E_R ≈ buffer_total rtol = 1e-4
    @test sp.κ_R * m.E_R < 5 * E_0
end

@testset "Maternal effects" begin
    cpar = DEBtool_J.all_parameters(std_animal(), sp)
    mother = (; E=cpar.E_m * (10.0u"cm")^3, L=10.0u"cm")
    # Born with the mother's reserve density: at e = f = 1, the initial egg
    @test egg_energy(MaternalReserveDensity(), mother, cpar) ≈ E_0 rtol = 1e-3
    @test egg_energy(FoodReserveDensity(), mother, cpar) ≈ E_0 rtol = 1e-3
    thin = merge(mother, (; E=mother.E / 2))
    @test egg_energy(MaternalReserveDensity(), thin, cpar) < egg_energy(MaternalReserveDensity(), mother, cpar)
    @test egg_energy(FixedEggEnergy(1.0u"J"), mother, cpar) == 1.0u"J"
end

@testset "Retained eggs conserve energy, and are released" begin
    for development in (EggRetention(), Ovoviviparity())
        result = run(Spawning(; clutch_size=5, development, maternal_effect=FixedEggEnergy(E_0)))
        m = final(result)
        @test m.N > 0
        @test (m.N + m.n_e) * E_0 + sp.κ_R * m.E_R ≈ buffer_total rtol = 1e-4
        @test all(s -> s.metabolism.E_He <= DEBtool_J.release_maturity(development, sp) * (1 + 1e-6), states(result))
    end
    # Retention blocks ovulation, so fewer clutches than laying at once
    laid = final(run(Spawning(; clutch_size=5)))
    retained = final(run(Spawning(; clutch_size=5, development=Ovoviviparity())))
    @test retained.N < laid.N
end

@testset "Outputs include retained offspring" begin
    result = run(Spawning(; clutch_size=5, development=Ovoviviparity()))
    t = first(t for t in 0.0:1.0:4000.0 if result(t).metabolism.n_e > 0)
    o = outputs(result, t)
    @test o.offspring_W_w > 0u"g" && o.offspring_O2_consumption > 0u"ml/hr" && o.offspring_p_D > 0u"J/d"
    @test o.reproduction_overhead ≈ (1 - sp.κ_R) * o.p_R
    @test o.W_w ≈ o.W_V + o.W_E + o.W_R + o.W_s + o.offspring_W_w
    # Less the offspring's share, the mother's own fluxes
    molar_volume = Unitful.R * u"K"(25.0u"°C") / 1u"atm"
    @test o.O2_consumption - o.offspring_O2_consumption ≈ uconvert(u"ml/hr", -o.J_O * molar_volume)
end

@testset "Maternal supply" begin
    cpar = DEBtool_J.all_parameters(std_animal(), sp)
    @test DEBtool_J.offspring_cost(Ovoviviparity(), cpar, E_0) == E_0
    half = merge(cpar, (; f_S=0.5))
    @test DEBtool_J.offspring_cost(Viviparity(), half, E_0) > E_0
    @test DEBtool_J.offspring_cost(Viviparity(), cpar, E_0) > DEBtool_J.offspring_cost(Viviparity(), half, E_0)
    m = final(run(Spawning(; clutch_size=5, development=Viviparity())))
    @test m.N > 0 && isinteger(m.N / 5)
    # The supply is a parameter, so it can be estimated
    par_f_S = (; par..., f_S=Param(0.5; units=nothing))
    @test final(run(Spawning(; clutch_size=5, development=Viviparity()); par=par_f_S)).N > 0
end

@testset "Spawning only while breeding" begin
    result = run(Spawning(; clutch_size=5), seasonal)
    ts = ustrip.(u"d", times(result))
    N = [s.metabolism.N for s in states(result)]
    spawned_at = ts[2:end][diff(N) .> 0]
    @test !isempty(spawned_at)
    @test all(in_season, spawned_at)
end

@testset "Batch preparation" begin
    result = run(Spawning(; batch=BatchPreparation()), seasonal)
    m = final(result)
    @test m.N > 0
    @test all(s -> s.metabolism.E_B <= sp.κ_R * s.metabolism.E_R * (1 + 1e-6) + 1e-6u"J", states(result))
    # Batches of clutch_size eggs, not prepared while carrying, without U_B
    no_U_B = Base.structdiff(par, NamedTuple{(:U_B,)})
    reproduction = Spawning(; clutch_size=5, batch=BatchPreparation(; size=ClutchBatchSize()),
        development=Ovoviviparity(), maternal_effect=FixedEggEnergy(E_0))
    result = run(reproduction, seasonal; par=no_U_B)
    m = final(result)
    @test m.N > 0 && isinteger(m.N / 5)
    @test all(s -> s.metabolism.n_e == 0 || s.metabolism.E_B == 0u"J", states(result))
end

@testset "Overhead on conversion follows batch preparation" begin
    result = run(Spawning(; batch=BatchPreparation(; overhead=OverheadOnConversion())), seasonal)
    adult = last(transition_times(result)[2]) / u"d"
    year = 365 * cld(adult, 365)
    h = 1e-3
    preparing = first(t for t in year:0.25:year + 120 if result(t).metabolism.E_B > 0u"J")
    o = outputs(result, preparing)
    dE_B = (result(preparing + h).metabolism.E_B - result(preparing - h).metabolism.E_B) / 2h
    @test ustrip(u"J/d", o.reproduction_overhead) ≈ (1 - sp.κ_R) / sp.κ_R * ustrip(u"J", dE_B) rtol = 1e-3
    o = outputs(result, year + 200.0) # out of season: allocated, not converted
    @test o.p_R > 0u"J/d" && o.reproduction_overhead == 0u"J/d"
    @test o.p_D ≈ o.p_S + o.p_J
end

@testset "External trigger and ovulate" begin
    reproduction = Spawning(; trigger=ExternalTrigger(), development=Ovoviviparity())
    m = final(run(reproduction))
    @test m.N == 0 && m.n_e == 0
    cpar = DEBtool_J.all_parameters(std_animal(), sp)
    after = ovulate(reproduction, m, cpar, 3, E_0)
    @test after.n_e == 3 && after.E_e == E_0
    @test sp.κ_R * after.E_R ≈ sp.κ_R * m.E_R - 3E_0
    @test reproductive_energy(reproduction, after, cpar) ≈ sp.κ_R * after.E_R
end

@testset "Missing parameters" begin
    no_E_Ho = Base.structdiff(par, NamedTuple{(:E_Ho,)})
    @test_throws ArgumentError run(Spawning(; development=EggRetention()); par=no_E_Ho)
    no_f_S = Base.structdiff(par, NamedTuple{(:f_S,)})
    @test_throws ArgumentError run(Spawning(; development=Viviparity()); par=no_f_S)
end

# Measured in a function, so that the result is not boxed
allocations(rhs, u, stage, t) = @allocated rhs(u, stage, t)

@testset "Type stable and non-allocating" begin
    for reproduction in (Spawning(; development=Ovoviviparity()), Spawning(; development=Viviparity()),
            Spawning(; batch=BatchPreparation()),
            Spawning(; clutch_size=5, batch=BatchPreparation(; size=ClutchBatchSize()), development=Ovoviviparity()))
        model = mbe(reproduction, seasonal)
        cpar = DEBtool_J.all_parameters(model.metabolism, stripparams(model.par))
        model = MetabolismBehaviorEnvironment(model.metabolism, model.behavior, model.environment, cpar)
        state = DEBtool_J.initialise_state(Simulator(; tspan), model)
        m = merge(state.metabolism, (; L=10.0u"cm", E=5e5u"J"))
        hasproperty(m, :n_e) && (m = merge(m, (; n_e=5.0, E_e=5e4u"J", L_e=0.1u"cm", E_He=100.0u"J")))
        u = SVector(Flatten.flatten(merge(state, (; metabolism=m)), AbstractFloat))
        scaling = DEBtool_J.Unscaled()
        rhs = DEBtool_J.StateReconstructor((state, stage, t) -> DEBtool_J.rates(scaling, state, stage, t), state, u"d")
        stage = DEBtool_J.rebuild(Adult(), DEBtool_J.ode_parameters(scaling, model))
        @inferred rhs(u, stage, 100.0)
        rhs(u, stage, 100.0)
        @test allocations(rhs, u, stage, 100.0) == 0
    end
end

@testset "Holometabolous insect: the larva fills the buffer, the imago spawns" begin
    (; par) = include(joinpath(@__DIR__, "species", "Spodoptera_frugiperda", "pars_init_Spodoptera_frugiperda.jl"))
    sp = stripparams(par)
    environment = ConstantEnvironment(; temperature=u"K"(25.0u"°C"), food=1.0,
        temperatureresponse=LowAndHighTorporResponse(sp))
    insect(reproduction) = simulate(Simulator(; tspan=(0.0, 200.0)), MetabolismBehaviorEnvironment(;
        metabolism=hex_animal(6; temperatureresponse=LowAndHighTorporResponse(sp), reproduction), environment, par))
    reference = insect(BufferReproduction())
    result = insect(Spawning(; clutch_size=10))
    @test last.(transition_times(result)) ≈ last.(transition_times(reference)) rtol = 1e-6
    emergence = last(only(filter(pair -> first(pair) isa Emergence, transition_times(result))))
    @test all(t -> result(t).metabolism.N == 0, filter(<(emergence), times(result)))
    @test final(result).N > 0
end
