# How the reproduction buffer of a reproducing stage becomes offspring

"""
    AbstractReproduction

How energy in the reproduction buffer `E_R` becomes offspring. Set with the
`reproduction` keyword of [`DEBAnimal`](@ref).

- [`BufferReproduction`](@ref): the buffer accumulates and is never emptied. The default.
- [`Spawning`](@ref): offspring are released from the buffer during the simulation.

An offspring with initial reserve `E_0` costs `E_0 / κ_R` of buffer; the
overhead `(1 - κ_R) p_R` is counted in the mother's dissipation (see [`powers`](@ref)).
"""
abstract type AbstractReproduction end

"""
    BufferReproduction <: AbstractReproduction

The reproduction buffer accumulates and is never emptied, as in add-my-pet
predictions: the cumulative number of offspring is `κ_R E_R / E_0`.
"""
struct BufferReproduction <: AbstractReproduction end

"""
    Spawning <: AbstractReproduction

    Spawning(; clutch_size=1, batch=NoBatch(), development=Oviparity(),
        maternal_effect=MaternalReserveDensity(), trigger=BufferTrigger())

Offspring are released from the reproduction buffer during the simulation.
Adds the state variable `N`, the cumulative number of offspring released.

- `clutch_size`: offspring per clutch, without batch preparation or with
    [`ClutchBatchSize`](@ref).
- `batch`: [`NoBatch`](@ref) or [`BatchPreparation`](@ref).
- `development`: see [`AbstractDevelopment`](@ref).
- `maternal_effect`: see [`AbstractMaternalEffect`](@ref).
- `trigger`: [`BufferTrigger`](@ref) or [`ExternalTrigger`](@ref).

Clutches are released only while the environment's `breeding` signal exceeds 0.5
(or always, without one), while eggs would be viable (see [`viable_eggs`](@ref)), and, with [`BufferFirst`](@ref),
not while the buffer pays maintenance unless `spawning=true`.
"""
@kwdef struct Spawning{B,D,M,T} <: AbstractReproduction
    clutch_size::Int = 1
    batch::B = NoBatch()
    development::D = Oviparity()
    maternal_effect::M = MaternalReserveDensity()
    trigger::T = BufferTrigger()
end

"""
    AbstractBatch

Whether eggs are prepared in batches from the reproduction buffer:
[`NoBatch`](@ref) or [`BatchPreparation`](@ref).
"""
abstract type AbstractBatch end

"""
    NoBatch <: AbstractBatch

Clutches of `clutch_size` offspring are paid for directly from the buffer.
"""
struct NoBatch <: AbstractBatch end

"""
    BatchPreparation <: AbstractBatch

    BatchPreparation(; size=ScaledBatchSize(), overhead=OverheadOnAllocation())

Batches of eggs are prepared from the buffer while breeding and not carrying
offspring (Pecquerie et al. 2009, Appendix B). Adds the state variables `E_B` (J),
the batch's egg energy (part of `E_R`), and `spent`, 1 after a season's last batch.

The batch fills at

    p_B = max(κ_R / λ ((1 - κ) p_Cm - p_J), κ_R p_R),   p_Cm = [E_m] (s_M v L² + k_M L³) / (1 + 1/g)

(`p_Cm`: mobilisation at `e = 1`) until it reaches `size`, see
[`ScaledBatchSize`](@ref) and [`ClutchBatchSize`](@ref), then spawns it.
`overhead` sets when the reproduction overhead is dissipated, see
[`OverheadOnAllocation`](@ref) and [`OverheadOnConversion`](@ref).

Needs the parameter `λ` (-), the maximum fraction of the year spent spawning at
abundant food, and a `breeding` signal in the environment.
"""
@kwdef struct BatchPreparation{S,O} <: AbstractBatch
    size::S = ScaledBatchSize()
    overhead::O = OverheadOnAllocation()
end

"""
    OverheadOnAllocation()

The reproduction overhead `(1 - κ_R) p_R` is dissipated as `p_R` is allocated to the
buffer, as in the standard DEB model. The default.
"""
struct OverheadOnAllocation end

"""
    OverheadOnConversion()

The reproduction overhead is dissipated as the buffer becomes offspring: `(1 - κ_R) / κ_R`
of the batch preparation rate, as in vitellogenesis, and of any supply to retained
offspring. Only when it is dissipated changes, not the buffer.
"""
struct OverheadOnConversion end

overhead(::NoBatch) = OverheadOnAllocation()
overhead(b::BatchPreparation) = b.overhead

"""
    reproduction_overhead(reproduction, stage, state, p_R, par, environment, t)

The mother's reproduction overhead (J/d), the indirect cost of reproduction
(Jusup et al. 2026), given `p_R`, `(1 - κ) p_C - p_J`.
"""
reproduction_overhead(::AbstractReproduction, stage, state, p_R, par, environment, t) =
    allocation_overhead(allocation(stage), p_R, par.κ_R)
reproduction_overhead(r::Spawning, stage, state, p_R, par, environment, t) =
    reproduction_overhead(overhead(r.batch), r, stage, state, p_R, par, environment, t)
reproduction_overhead(::OverheadOnAllocation, r, stage, state, p_R, par, environment, t) =
    allocation_overhead(allocation(stage), p_R, par.κ_R)
function reproduction_overhead(::OverheadOnConversion, r, stage, state, p_R, par, environment, t)
    (; κ_R) = par
    p_R = to_reproduction(stage, p_R)
    net, rates = reproduction_rates(r, stage, state, p_R, par, environment, t)
    supply = κ_R * (p_R - net)
    return (1 - κ_R) / κ_R * (batch_preparation(r.batch, rates, p_R) + supply)
end
batch_preparation(::AbstractBatch, rates, p_R) = zero(p_R)
batch_preparation(::BatchPreparation, rates, p_R) = rates.E_B
allocation_overhead(::Maturing, p_R, κ_R) = zero(p_R)
allocation_overhead(::Reproducing, p_R, κ_R) = (1 - κ_R) * p_R

"""
    ScaledBatchSize()

A batch of `U_B {p_Am} L³` (Pecquerie et al. 2009), growing with the mother,
spawned as `E_B / E_0` eggs. If the buffer runs out first, the last batch is
spawned and preparation waits for the next breeding season. Needs the parameter
`U_B` (d/cm), the scaled batch energy density.
"""
struct ScaledBatchSize end

"""
    ClutchBatchSize()

A batch of the `Spawning` `clutch_size` eggs, spawned when complete, as NicheMapR.
"""
struct ClutchBatchSize end

batch_size(::ScaledBatchSize, r, state, par, cost) = par.U_B * par.p_Am * state.L^3
batch_size(::ClutchBatchSize, r, state, par, cost) = r.clutch_size * cost

"""
    AbstractDevelopment

Where offspring develop after ovulation:

- [`Oviparity`](@ref): eggs are laid at once.
- [`InternalDevelopment`](@ref): retained until a release maturity, optionally
    supplied by the mother. [`EggRetention`](@ref), [`Ovoviviparity`](@ref) and
    [`Viviparity`](@ref) are points along this continuum.
"""
abstract type AbstractDevelopment end

"""
    Oviparity <: AbstractDevelopment

Eggs are laid at ovulation.
"""
struct Oviparity <: AbstractDevelopment end

"""
    InternalDevelopment <: AbstractDevelopment

    InternalDevelopment(; release=Birth(), supply=NoSupply())

Offspring are retained until their maturity reaches the threshold of the transition
`release`, e.g. `E_Hb` for [`Birth`](@ref) or `E_Ho` for [`Oviposition`](@ref). With
[`NoSupply`](@ref) they live on the egg (lecithotrophy); with [`MaternalSupply`](@ref)
they also take up reserve from the mother.

Offspring develop at the mother's temperature; supply costs her buffer `1 / κ_R`
per J. No clutch is ovulated while carrying. Adds the state variables `n_e` (number
retained) and `E_e`, `L_e`, `E_He` (reserve, length and maturity of each). Their
metabolism is kept apart from the mother's (Jusup et al. 2026); see `offspring_*`
in [`outputs`](@ref).
"""
struct InternalDevelopment{R<:AbstractTransition,S} <: AbstractDevelopment
    release::R
    supply::S
end
InternalDevelopment(; release=Birth(), supply=NoSupply()) = InternalDevelopment(release, supply)

"""
    NoSupply()

Retained offspring live on the reserve of the egg.
"""
struct NoSupply end

"""
    MaternalSupply()

Retained offspring take up reserve from the mother as if feeding at scaled functional
response `f_S`, a parameter: 0 is none, 1 the most they could assimilate (placental
matrotrophy).
"""
struct MaternalSupply end

"""
    EggRetention()

Eggs retained until maturity `E_Ho`, then laid: `InternalDevelopment(; release=Oviposition())`.
"""
EggRetention() = InternalDevelopment(; release=Oviposition())

"""
    Ovoviviparity()

Lecithotrophic viviparity, born at `E_Hb` without supply:
`InternalDevelopment(; release=Birth())`.
"""
Ovoviviparity() = InternalDevelopment(; release=Birth())

"""
    Viviparity()

Matrotrophic viviparity, born at `E_Hb` with supply `f_S` from the mother:
`InternalDevelopment(; release=Birth(), supply=MaternalSupply())`.
"""
Viviparity() = InternalDevelopment(; release=Birth(), supply=MaternalSupply())

"""
    AbstractMaternalEffect

The reserve `E_0` that a mother invests in each egg. Define
`egg_energy(effect, state, par)` for a new rule.

- [`MaternalReserveDensity`](@ref): the offspring has the mother's reserve density
    at birth. The default.
- [`FoodReserveDensity`](@ref): the offspring has reserve density `f` at birth.
- [`FixedEggEnergy`](@ref): a fixed `E_0`.
"""
abstract type AbstractMaternalEffect end

"""
    MaternalReserveDensity <: AbstractMaternalEffect

The offspring is born with the mother's scaled reserve density `e` at ovulation
(Kooijman 2009), so well-fed mothers make larger eggs.
"""
struct MaternalReserveDensity <: AbstractMaternalEffect end

"""
    FoodReserveDensity <: AbstractMaternalEffect

The offspring is born with scaled reserve density equal to the parameter `f`.
"""
struct FoodReserveDensity <: AbstractMaternalEffect end

"""
    FixedEggEnergy <: AbstractMaternalEffect

    FixedEggEnergy(E_0)

Every egg holds the reserve `E_0` (J).
"""
struct FixedEggEnergy{T} <: AbstractMaternalEffect
    E_0::T
end

"""
    AbstractSpawningTrigger

What releases a clutch: [`BufferTrigger`](@ref) or [`ExternalTrigger`](@ref).
"""
abstract type AbstractSpawningTrigger end

"""
    BufferTrigger <: AbstractSpawningTrigger

A clutch is ovulated as soon as the buffer can pay for it while breeding,
or a batch is spawned when complete.
"""
struct BufferTrigger <: AbstractSpawningTrigger end

"""
    ExternalTrigger <: AbstractSpawningTrigger

No built-in spawning rule: callbacks from elsewhere, e.g. a behaviour's
`event_callback`, decide when to call [`ovulate`](@ref).
"""
struct ExternalTrigger <: AbstractSpawningTrigger end

# Parameters each choice needs, checked before simulating
required_parameters(::BufferReproduction) = ()
required_parameters(r::Spawning) =
    (:κ_R, required_parameters(r.batch)..., required_parameters(r.development)...)
required_parameters(::AbstractBatch) = ()
required_parameters(b::BatchPreparation) = (:λ, required_parameters(b.size)...)
required_parameters(::ScaledBatchSize) = (:U_B,)
required_parameters(::ClutchBatchSize) = ()
required_parameters(::Oviparity) = ()
required_parameters(d::InternalDevelopment) =
    (maturity_parameter(d.release), required_parameters(d.supply)...)
required_parameters(::NoSupply) = ()
required_parameters(::MaternalSupply) = (:f_S,)

function check_parameters(component, par)
    missing_names = filter(name -> !hasproperty(par, name), required_parameters(component))
    isempty(missing_names) || throw(ArgumentError(
        "$(nameof(typeof(component))) needs the parameters $(join(missing_names, ", "))"))
    return nothing
end


component_parameter_names(::BufferReproduction) = ()
component_parameter_names(r::Spawning) = (:k_M, required_parameters(r)...)

release_maturity(d::InternalDevelopment, par) = maturity_threshold(Unscaled(), d.release, par)
supply_level(d::InternalDevelopment, par) = supply_level(d.supply, par)
supply_level(::NoSupply, par) = 0.0
supply_level(::MaternalSupply, par) = par.f_S

# Stages whose buffer is not a stage-ending threshold, e.g. not an insect larva's
spawns(stage::AbstractLifeStage) = spawns(allocation(stage))
spawns(::Reproducing{Nothing}) = true
spawns(::AbstractAllocation) = false

## State

reproduction_state(::BufferReproduction, par) = (;)
reproduction_state(r::Spawning, par) =
    (; N=0.0, batch_state(r.batch)..., development_state(r.development)...)
batch_state(::NoBatch) = (;)
batch_state(::BatchPreparation) = (; E_B=0.0u"J", spent=0.0)
development_state(::Oviparity) = (;)
development_state(::InternalDevelopment) = (; n_e=0.0, E_e=0.0u"J", L_e=0.0u"cm", E_He=0.0u"J")

carrying(::Oviparity, state) = false
carrying(::InternalDevelopment, state) = state.n_e > 0

## Rates

"""
    reproduction_rates(reproduction, stage, state, p_R, par, environment, t)

Rates of the reproduction buffer, from the flux `p_R` into it, and of the state
variables added by `reproduction`, in state order.
"""
reproduction_rates(::BufferReproduction, stage, state, p_R, par, environment, t) = p_R, (;)
function reproduction_rates(r::Spawning, stage, state, p_R, par, environment, t)
    breeding = is_breeding(environment, t)
    preparing = breeding && !carrying(r.development, state)
    batch = batch_rates(r.batch, stage, state, p_R, preparing, par, environment, t)
    development, supply = development_rates(r.development, state, par, environment, t)
    return p_R - supply / par.κ_R, (; N=zero(state.N) / u"d", batch..., development...)
end

batch_rates(::NoBatch, stage, state, p_R, breeding, par, environment, t) = (;)
function batch_rates(::BatchPreparation, stage, state, p_R, may_prepare, par, environment, t)
    (; κ_R) = par
    (; E_B, E_R, spent) = state
    preparing = spawns(stage) && may_prepare && spent < 0.5
    p_B = batch_preparation_rate(stage, state, p_R, par, environment, t)
    # The batch cannot outgrow the buffer
    dE_B = !preparing ? zero(p_R) : E_B >= κ_R * E_R ? min(p_B, κ_R * p_R) : p_B
    return (; E_B=dE_B, spent=zero(spent) / u"d")
end

# Pecquerie et al. 2009, eqs. B.1-B.2
function batch_preparation_rate(stage, state, p_R, par, environment, t)
    (; κ, κ_R, λ, E_m, v, k_M, k_J, g) = par
    (; L, E_H) = state
    TC = getattime(environment, :tempcorrection, t)
    s_M = acceleration(morph(stage), state)
    p_Cm = E_m * (s_M * v * L^2 + k_M * L^3) * TC / (1 + 1 / g) # J/d, mobilisation at e = 1
    p_J = k_J * TC * E_H
    return max(κ_R / λ * ((1 - κ) * p_Cm - p_J), κ_R * p_R)
end

development_rates(::Oviparity, state, par, environment, t) = (;), zero(state.E_R) / u"d"
function development_rates(d::InternalDevelopment, state, par, environment, t)
    (; n_e, E_e, L_e, E_He) = state
    rates = (; n_e=zero(n_e) / u"d", E_e=zero(E_e) / u"d", L_e=zero(L_e) / u"d", E_He=zero(E_He) / u"d")
    n_e > 0 || return rates, zero(E_e) / u"d"
    TC = getattime(environment, :tempcorrection, t)
    rates, supply = offspring_rates(d, offspring_state(state), par, TC)
    return merge((; n_e=zero(n_e) / u"d"), rates), n_e * supply
end

# One retained offspring: an embryo assimilating the mother's supply
function offspring_rates(d::InternalDevelopment, offspring, par, TC)
    supplied = ConstantEnvironment(; tempcorrection=TC, food=supply_level(d, par))
    (; p_A, p_C, p_J, r) = stage_powers(Juvenile(), offspring, par, supplied, nothing)
    rates = (; E_e=p_A - p_C, L_e=r * offspring.L / 3, E_He=(1 - par.κ) * p_C - p_J)
    return rates, p_A
end

offspring_state(state) = (; E=state.E_e, L=state.L_e, E_H=state.E_He, s_M=1.0)

## Breeding signal

"""
    breeding_signal(environment, t)

The breeding signal at time `t`, or `nothing` if the environment has none.
Breeding while above 0.5.
"""
breeding_signal(environment, t) =
    isnothing(environment.breeding) ? nothing : getattime(environment, :breeding, t)
function is_breeding(environment, t)
    signal = breeding_signal(environment, t)
    return isnothing(signal) || signal > 0.5
end

## Offspring cost

"""
    egg_energy(maternal_effect, state, par)

The reserve `E_0` (J) the mother puts in each egg, from her metabolic `state`.
"""
egg_energy(::MaternalReserveDensity, state, par) = egg_energy(par, maternal_reserve_density(state, par))
egg_energy(::FoodReserveDensity, state, par) = egg_energy(par, par.f)
egg_energy(m::FixedEggEnergy, state, par) = m.E_0
# Egg reserve for birth at scaled reserve density `e_b`, without supply
function egg_energy(par, e_b)
    (; g, k_M, v, p_Am) = par
    l_b, _ = compute_length(Birth(), par; eb=e_b)
    return get_ue0(Embryo(), par, e_b, l_b) * v^2 / g^2 / k_M^3 * p_Am
end

maternal_reserve_density(state, par) = state.E / (par.E_m * state.L^3)

"""
    offspring_cost(development, par, E_0)

Energy (J) per offspring: the egg `E_0` plus the supply until release, which
does not depend on temperature.
"""
offspring_cost(::Oviparity, par, E_0) = E_0
function offspring_cost(d::InternalDevelopment, par, E_0)
    iszero(supply_level(d, par)) && return E_0
    E_H_release = ustrip(u"J", release_maturity(d, par))
    function rates(u, p, t)
        offspring = (; E=u[1] * u"J", L=u[2] * u"cm", E_H=u[3] * u"J", s_M=1.0)
        r, p_A = offspring_rates(d, offspring, par, 1.0)
        return SVector(ustrip(u"J/d", r.E_e), ustrip(u"cm/d", r.L_e), ustrip(u"J/d", r.E_He), ustrip(u"J/d", p_A))
    end
    u0 = SVector(ustrip(u"J", E_0), ustrip(u"cm", FERTILISATION_SCALED_LENGTH * par.L_m), 0.0, 0.0)
    released = ContinuousCallback((u, t, i) -> u[3] - E_H_release, terminate!)
    sol = solve(ODEProblem{false}(rates, u0, (0.0, 1e6)), Tsit5(); callback=released, abstol=1e-9, reltol=1e-9)
    sol.retcode == SciMLBase.ReturnCode.Terminated ||
        throw(ArgumentError("offspring do not reach release maturity with this egg and supply"))
    return E_0 + sol.u[end][4] * u"J"
end

# A callable `state -> (; E_0, cost)` per offspring, without allocating. The
# maternal reserve density rule is tabulated over `e`; the others are constant.
function offspring_cost_function(d::AbstractDevelopment, m::AbstractMaternalEffect, par)
    E_0 = egg_energy(m, nothing, par)
    return Returns((; E_0, cost=offspring_cost(d, par, E_0)))
end
function offspring_cost_function(d::AbstractDevelopment, ::MaternalReserveDensity, par)
    e_grid = collect(range(0.05, 1.0; length=96))
    E_0s = [egg_energy(par, e) for e in e_grid]
    costs = [offspring_cost(d, par, E_0) for E_0 in E_0s]
    table(values) = LinearInterpolation(ustrip.(u"J", values), e_grid; extrapolation=ExtrapolationType.Constant)
    E_0_table, cost_table = table(E_0s), table(costs)
    return function (state)
        e = maternal_reserve_density(state, par)
        (; E_0=E_0_table(e) * u"J", cost=cost_table(e) * u"J")
    end
end

## Ovulation and release

"""
    reproductive_energy(reproduction, state, par)

Energy (J) available to spawn now: `κ_R E_R`, or the batch `E_B`.
"""
reproductive_energy(r::Spawning, state, par) = reproductive_energy(r.batch, state, par)
reproductive_energy(::NoBatch, state, par) = par.κ_R * state.E_R
reproductive_energy(::BatchPreparation, state, par) = state.E_B

"""
    ovulate(reproduction, state, par, n, E_0)

The metabolic `state` after ovulating `n` offspring with egg reserve `E_0`, for
callbacks with [`update_state!`](@ref). Costs `n E_0 / κ_R` of buffer and empties
any batch. Laid eggs add to `N` now; retained ones when released.
"""
function ovulate(r::Spawning, state, par, n, E_0)
    state = take_from_buffer(r.batch, state, par, n * E_0)
    return start_development(r.development, state, par, n, E_0)
end

take_from_buffer(::NoBatch, state, par, energy) =
    merge(state, (; E_R=max(zero(energy), state.E_R - energy / par.κ_R)))
take_from_buffer(::BatchPreparation, state, par, energy) =
    merge(state, (; E_R=max(zero(energy), state.E_R - energy / par.κ_R), E_B=zero(state.E_B)))

start_development(::Oviparity, state, par, n, E_0) = merge(state, (; N=state.N + n))
function start_development(d::InternalDevelopment, state, par, n, E_0)
    state = merge(state, (;
        n_e=oftype(state.n_e, n), E_e=E_0, L_e=FERTILISATION_SCALED_LENGTH * par.L_m, E_He=zero(E_0)))
    return state.E_He >= release_maturity(d, par) ? release(state) : state
end

release(state) = merge(state, (; N=state.N + state.n_e, n_e=zero(state.n_e),
    E_e=zero(state.E_e), L_e=zero(state.L_e), E_He=zero(state.E_He)))

## Callbacks

"""
    update_state!(f, integrator, template)

Replace the integrator state with `f(state)`, with `state` the nested state with
units reconstructed from `template`. For callbacks, e.g. calling [`ovulate`](@ref).
"""
function update_state!(f, integrator, template)
    state = Flatten.reconstruct(template, integrator.u, eltype(integrator.u))
    integrator.u = SVector(Flatten.flatten(f(state), AbstractFloat))
    return nothing
end

function experienced_environment(state, stage, mbe, t)
    _, environment = rates(Unscaled(), state.behavior, rebuild(stage, nothing), mbe.behavior, mbe, t)
    return environment
end
# Breeding, and not holding back offspring while starving
function may_spawn(u, stage, integrator, t)
    mbe = integrator.p.val
    environment = experienced_environment(u, stage, mbe, t)
    is_breeding(environment, t) || return false
    (; components) = mbe
    return !withholds_spawning(starvation(components), components, stage, u.metabolism, mbe.par, environment, t)
end

"""
    viable_eggs(maternal_effect, par)

A callable `state -> Bool`: whether eggs made now would reach birth. With
[`MaternalReserveDensity`](@ref), needs `e l_b² (g + l_b) / (g + e) > k v_Hb`
(Kooijman 2010, comments on section 2.9); otherwise always true.
"""
viable_eggs(::AbstractMaternalEffect, par) = Returns(true)
function viable_eggs(::MaternalReserveDensity, par)
    e_min = minimum_viable_reserve_density(par)
    return state -> maternal_reserve_density(state, par) > e_min
end
function minimum_viable_reserve_density(par)
    (; g, k) = par
    v_Hb = maturity_threshold(Scaled(), Birth(), par)
    # Where birth length cannot be found, eggs are taken as not viable
    function margin(e)
        l_b = try
            first(compute_length(Birth(), par; eb=e))
        catch
            return -one(e)
        end
        return e * l_b^2 * (g + l_b) / (g + e) - k * v_Hb
    end
    e_low = 1e-3
    margin(e_low) > 0 && return 0.0
    margin(1.0) > 0 || throw(ArgumentError("eggs are not viable even at maximum reserve density"))
    return find_zero(margin, (e_low, 1.0), Bisection())
end

# An event when `distance` crosses zero while `allowed`; the discrete callback
# catches thresholds passed while not allowed.
function gated_callback(distance, allowed, affect, template)
    crossing = CallbackReconstructor(template) do u, t, integrator
        distance(u, t, integrator)
    end
    passed = CallbackReconstructor(template) do u, t, integrator
        allowed(u, t, integrator) && distance(u, t, integrator) >= 0
    end
    affect_crossing! = function (integrator)
        u = Flatten.reconstruct(template, integrator.u, eltype(integrator.u))
        allowed(u, integrator.t, integrator) || return nothing
        update_state!(affect, integrator, template)
    end
    affect_passed! = integrator -> update_state!(affect, integrator, template)
    return CallbackSet(
        ContinuousCallback(crossing, affect_crossing!, nothing; save_positions=(false, true)),
        DiscreteCallback(passed, affect_passed!; save_positions=(false, true)),
    )
end

reproduction_callback(::BufferReproduction, stage, par, template) = CallbackSet()
function reproduction_callback(r::Spawning, stage, par, template)
    spawns(stage) || return CallbackSet()
    CallbackSet(
        spawning_callback(r.trigger, r, stage, par, template),
        season_callback(r.batch, stage, template),
        release_callback(r.development, par, template),
    )
end

spawning_callback(::ExternalTrigger, r, stage, par, template) = CallbackSet()
spawning_callback(::BufferTrigger, r::Spawning, stage, par, template) =
    spawning_callback(r.batch, r, offspring_cost_function(r.development, r.maternal_effect, par),
        viable_eggs(r.maternal_effect, par), stage, par, template)
# A clutch is ovulated when the buffer can pay for it
function spawning_callback(::NoBatch, r::Spawning, cost_at, viable, stage, par, template)
    n = float(r.clutch_size)
    distance(u, t, integrator) =
        ustrip(u"J", reproductive_energy(r, u.metabolism, par) - n * cost_at(u.metabolism).cost)
    allowed(u, t, integrator) = !carrying(r.development, u.metabolism) && viable(u.metabolism) &&
        may_spawn(u, stage, integrator, t)
    affect(u) = merge(u, (; metabolism=ovulate(r, u.metabolism, par, n, cost_at(u.metabolism).E_0)))
    return gated_callback(distance, allowed, affect, template)
end
# A batch is spawned when complete, or, with a scaled size, when the buffer runs out
function spawning_callback(b::BatchPreparation, r::Spawning, cost_at, viable, stage, par, template)
    spawn(m) = ovulate(r, m, par, batch_eggs(b.size, r, m, cost_at(m).cost), cost_at(m).E_0)
    full(u, t, integrator) = ustrip(u"J", u.metabolism.E_B -
        batch_size(b.size, r, u.metabolism, par, cost_at(u.metabolism).cost))
    not_carrying(u, t, integrator) = !carrying(r.development, u.metabolism) && viable(u.metabolism) &&
        may_spawn(u, stage, integrator, t)
    spawn_full(u) = merge(u, (; metabolism=spawn(u.metabolism)))
    return CallbackSet(
        gated_callback(full, not_carrying, spawn_full, template),
        last_batch_callback(b.size, spawn, not_carrying, cost_at, par, template),
    )
end
batch_eggs(::ScaledBatchSize, r, m, cost) = m.E_B / cost
batch_eggs(::ClutchBatchSize, r, m, cost) = float(r.clutch_size)

# A clutch-sized batch waits to be complete
last_batch_callback(::ClutchBatchSize, spawn, not_carrying, cost_at, par, template) = CallbackSet()
function last_batch_callback(::ScaledBatchSize, spawn, not_carrying, cost_at, par, template)
    (; κ_R) = par
    exhausted(u, t, integrator) =
        ustrip(u"J", u.metabolism.E_B - (1 - BUFFER_EXHAUSTION) * κ_R * u.metabolism.E_R)
    preparing(u, t, integrator) = not_carrying(u, t, integrator) && u.metabolism.spent < 0.5 &&
        u.metabolism.E_B > zero(u.metabolism.E_B)
    # The last batch, if it holds an offspring, ends the season
    function spawn_last(u)
        m = u.metabolism
        m = m.E_B >= cost_at(m).cost ? spawn(m) : m
        return merge(u, (; metabolism=merge(m, (; spent=one(m.spent)))))
    end
    return gated_callback(exhausted, preparing, spawn_last, template)
end
# Fraction of the buffer left when it counts as run out
const BUFFER_EXHAUSTION = 1e-6

# A new season starts when the breeding signal switches off
season_callback(::NoBatch, stage, template) = CallbackSet()
function season_callback(::BatchPreparation, stage, template)
    condition = CallbackReconstructor(template) do u, t, integrator
        signal = breeding_signal(experienced_environment(u, stage, integrator.p.val, t), t)
        isnothing(signal) ? 1.0 : signal - 0.5
    end
    affect! = integrator -> update_state!(integrator, template) do u
        merge(u, (; metabolism=merge(u.metabolism, (; spent=zero(u.metabolism.spent)))))
    end
    return ContinuousCallback(condition, nothing, affect!)
end

release_callback(::Oviparity, par, template) = CallbackSet()
function release_callback(d::InternalDevelopment, par, template)
    E_H_release = release_maturity(d, par)
    condition = CallbackReconstructor(template) do u, t, integrator
        ustrip(u"J", u.metabolism.E_He - E_H_release)
    end
    affect! = integrator -> update_state!(u -> merge(u, (; metabolism=release(u.metabolism))), integrator, template)
    return ContinuousCallback(condition, affect!, nothing)
end
