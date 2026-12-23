# Food, stomach and starvation: how food becomes assimilation, and what pays
# maintenance when mobilisation cannot

## Food

"""
    AbstractFood

What the environment's `food` is. Set with the `food` keyword of [`DEBAnimal`](@ref).

- [`ScaledFood`](@ref): the scaled functional response `f`. The default.
- [`FoodDensity`](@ref): food density `X`, converted with a half-saturation coefficient.
"""
abstract type AbstractFood end

"""
    ScaledFood <: AbstractFood

The environment's `food` is the scaled functional response `f`, from 0 to 1.
"""
struct ScaledFood <: AbstractFood end

"""
    FoodDensity <: AbstractFood

    FoodDensity()

The environment's `food` is food density `X`, giving `f = X / (K + X)`. The
half-saturation coefficient `K` is the parameter `K`, derived as `{J_XAm} / {F_m}`
(c-mol/l) unless given in the parameters. `X` has the units of `K`.
"""
struct FoodDensity <: AbstractFood end

"""
    functional_response(food, x, par)

The scaled functional response `f` from the environment's `food` value `x`.
Behaviours that build their own experienced environment call this.
"""
functional_response(::ScaledFood, x, par) = x
functional_response(::FoodDensity, X, par) = X / (par.K + X)

required_parameters(::ScaledFood) = ()
required_parameters(::FoodDensity) = ()
component_parameter_names(::ScaledFood) = ()
component_parameter_names(::FoodDensity) = (:K,)

## Stomach

"""
    AbstractStomach

Whether ingested food is stored before assimilation. Set with the `stomach` keyword
of [`DEBAnimal`](@ref).

- [`NoStomach`](@ref): food is assimilated as it is found. The default.
- [`Stomach`](@ref): food fills a stomach that assimilation empties.
"""
abstract type AbstractStomach end

"""
    NoStomach <: AbstractStomach

Assimilation `p_A = f {p_Am} s_M L²` follows food directly; ingestion is `p_A / κ_X`.
"""
struct NoStomach <: AbstractStomach end

"""
    Stomach <: AbstractStomach

    Stomach(; saturation=0.01, crowding=NoCrowding(), gape=NoGape())

Food fills a stomach, the state `E_s` (J), and is assimilated from it. Ingestion
`p_X = f {p_Xm} s_M L²` (`{p_Xm}` is `{p_Am} / κ_X` unless given) runs until the
stomach is full, then no faster than assimilation empties it:

    p_A = {p_Am} s_M L² min(1, (1 + s_K) s / (s + s_K)),   s = E_s / (E_sm L³)

At steady food `p_A` matches the `f {p_Am} s_M L²` of no stomach; after feeding stops
the animal keeps assimilating what is stored.

- `saturation`: `s_K`, the fullness below which assimilation slows
- `crowding`: [`NoCrowding`](@ref) or [`ReproductiveCrowding`](@ref)
- `gape`: [`NoGape`](@ref) or [`Gape`](@ref), the widest [`Prey`](@ref) swallowed

The capacity `E_sm` (J/cm³), stomach energy per structural volume, is a parameter. Discrete prey, added with
[`ingest`](@ref), can feed the animal alongside the environment's `food`.
"""
struct Stomach{S,C,G} <: AbstractStomach
    saturation::S
    crowding::C
    gape::G
end
Stomach(; saturation=0.01, crowding=NoCrowding(), gape=NoGape()) = Stomach(saturation, crowding, gape)

"""
    AbstractCrowding

Space taken from the stomach by other contents of the body cavity.
"""
abstract type AbstractCrowding end

"""
    NoCrowding <: AbstractCrowding

The stomach keeps its full capacity `E_sm L³`.
"""
struct NoCrowding <: AbstractCrowding end

"""
    ReproductiveCrowding <: AbstractCrowding

    ReproductiveCrowding(; strength=1.0)

The reproduction buffer and retained offspring compress the stomach, as when
developing young fill the body cavity of a viviparous mother. Capacity is

    E_sm max(L³ - strength V_R, 0.05 L³)

with `V_R` the volume of the buffer and of retained offspring, at wet density 1 g/cm³.
"""
@kwdef struct ReproductiveCrowding{T} <: AbstractCrowding
    strength::T = 1.0
end

# Fraction of the stomach left however crowded
const MIN_STOMACH_FRACTION = 0.05

"""
    AbstractGape

The widest prey an animal can swallow.
"""
abstract type AbstractGape end

"""
    NoGape <: AbstractGape

Prey of any width can be swallowed.
"""
struct NoGape <: AbstractGape end

"""
    Gape <: AbstractGape

    Gape(; ratio)

Gape width is `ratio` times physical length `L / del_M`, so wider prey fit as the
animal grows.
"""
struct Gape{R} <: AbstractGape
    ratio::R
end
Gape(; ratio) = Gape(ratio)

"""
    gape_width(gape, state, par)

The widest prey (cm) the animal can swallow.
"""
gape_width(::NoGape, state, par) = oftype(state.L, Inf * oneunit(state.L))
gape_width(gape::Gape, state, par) = gape.ratio * state.L / par.del_M

"""
    Prey

    Prey(; energy, width=0.0u"cm")

A discrete food item: its `energy` (J), which fills the stomach, and the `width`
(cm) that must pass the [`Gape`](@ref).
"""
@kwdef struct Prey{E,W}
    energy::E
    width::W = 0.0u"cm"
end

"""
    can_ingest(metabolism, stage, state, par, prey)

Whether the animal can swallow `prey`: it feeds in this `stage`, and has a
[`Stomach`](@ref) with room for the prey and a gape it fits.
"""
can_ingest(metabolism, stage, state, par, prey) = can_ingest(stomach(metabolism), stage, state, par, prey)
can_ingest(::NoStomach, stage, state, par, prey) = false
function can_ingest(st::Stomach, stage, state, par, prey)
    eats(stage) || return false
    prey.width <= gape_width(st.gape, state, par) || return false
    return state.E_s + prey.energy <= stomach_capacity(st, state, par)
end

eats(stage) = feeding(stage) isa Feeding
eats(::Foetus) = false

"""
    ingest(metabolism, state, prey)

The metabolic `state` with `prey`'s energy added to the stomach; check
[`can_ingest`](@ref) first. For callbacks, with [`update_state!`](@ref). Meals show
in `E_s` and `gut_fullness`, not in the ingestion `p_X`.
"""
ingest(metabolism, state, prey) = ingest(stomach(metabolism), state, prey)
ingest(::NoStomach, state, prey) =
    throw(ArgumentError("discrete prey need a Stomach: set `stomach=Stomach()` on the animal"))
ingest(::Stomach, state, prey) = merge(state, (; E_s=state.E_s + prey.energy))

required_parameters(::NoStomach) = ()
required_parameters(st::Stomach) =
    (:κ_X, :E_sm, required_parameters(st.gape)...)
required_parameters(::NoGape) = ()
required_parameters(::Gape) = (:del_M,)
component_parameter_names(::NoStomach) = (:κ_X,)
component_parameter_names(st::Stomach) =
    (:p_Xm, :κ_X, :E_sm, required_parameters(st.gape)..., component_parameter_names(st.crowding)...)
component_parameter_names(::NoCrowding) = ()
component_parameter_names(::ReproductiveCrowding) = (:d_E, :w_E, :mu_E)

stomach_state(::NoStomach) = (;)
stomach_state(::Stomach) = (; E_s=0.0u"J")

"""
    stomach_capacity(stomach, state, par)

The food energy (J) the stomach holds when full.
"""
function stomach_capacity(st::Stomach, state, par)
    V = state.L^3
    free = max(MIN_STOMACH_FRACTION, 1 - crowded_volume(st.crowding, state, par) / V)
    return par.E_sm * V * free
end

crowded_volume(::NoCrowding, state, par) = zero(state.L^3)
crowded_volume(c::ReproductiveCrowding, state, par) = c.strength * reproductive_volume(state, par)

# Wet volume of the reproduction buffer and of any retained offspring
function reproductive_volume(state::NamedTuple{K}, par) where K
    (; d_E, w_E, mu_E) = par
    reserve_volume(E) = E * w_E / (mu_E * d_E)
    V_R = reserve_volume(state.E_R)
    :n_e in K || return V_R
    return V_R + state.n_e * (state.L_e^3 + reserve_volume(state.E_e))
end

"""
    feeding_powers(stomach, stage, state, par, environment, t, p_A)

Assimilation `p_A` and ingestion `p_X` (J/d), and the stomach rates, from the
assimilation `p_A` without a stomach.
"""
feeding_powers(::NoStomach, stage, state, par, environment, t, p_A) =
    (; p_A, p_X=ingestion(stage, p_A, par)), (;)
feeding_powers(::Stomach, stage::Foetus, state, par, environment, t, p_A) =
    (; p_A, p_X=zero(p_A)), (; E_s=zero(p_A))
function feeding_powers(st::Stomach, stage, state, par, environment, t, p_A_unfed)
    (; p_Am, p_Xm, κ_X) = par
    TC = getattime(environment, :tempcorrection, t)
    f = stage_food(stage, getattime(environment, :food, t))
    surface = acceleration(morph(stage), state) * state.L^2 * TC
    s_K = st.saturation
    s = max(zero(state.E_s), state.E_s) / stomach_capacity(st, state, par) # -, fullness
    p_A = p_Am * surface * min(one(s), (1 + s_K) * s / (s + s_K))
    p_X = f * p_Xm * surface
    # A full stomach takes in no more than assimilation empties
    p_X = s < 1 ? p_X : min(p_X, p_A / κ_X)
    return (; p_A, p_X), (; E_s=p_X - p_A / κ_X)
end

ingestion(stage, p_A, par) = p_A / par.κ_X
ingestion(::Foetus, p_A, par) = zero(p_A)

## Starvation

"""
    AbstractStarvation

What pays maintenance when mobilisation cannot. Set with the `starvation` keyword
of [`DEBAnimal`](@ref).

- [`NoStarvationRule`](@ref): the standard model, shrinking structure. The default.
- [`BufferFirst`](@ref): the reproduction buffer pays first, then structure.
"""
abstract type AbstractStarvation end

"""
    NoStarvationRule <: AbstractStarvation

The standard DEB model: when `κ p_C < p_S` structure shrinks at growth efficiency
`κ_G` (Kooijman 2010, eq. 4.2 of the comments) and, once reproducing, a shortfall in
maturity maintenance is taken from the reproduction buffer. No death by starvation.
"""
struct NoStarvationRule <: AbstractStarvation end

"""
    BufferFirst <: AbstractStarvation

    BufferFirst(; fallback=StarvationDeath(), order=ReproductionFirst(),
        maturity_decay=nothing, spawning=false, timescale=1u"hr")

The first response to prolonged starvation (Kooijman 2010, comments on sections
4.1.4-4.1.5): the κ-rule continues, and the reproduction buffer pays what
mobilisation cannot, then structure.

The buffer pays the somatic shortfall `p_S - κ p_C`, holding structure; the rest is
paid by shrinking (eq. 4.2, at efficiency `κ_G`). It then pays any shortfall in
maturity maintenance; the rest lowers maturity (rejuvenation, eq. 4.3):

    dE_H/dt = -k_J' (E_H - ((1 - κ) p_C + buffer) / k_J)

With `k_J' = k_J` a juvenile follows the standard model. Draws ease off over
`timescale` as the buffer empties.

- `fallback`: [`StarvationDeath`](@ref) or [`Shrink`](@ref)
- `order`: [`ReproductionFirst`](@ref) or [`BatchFirst`](@ref), which part of a
    [`BatchPreparation`](@ref) buffer pays first
- `maturity_decay`: `k_J'` (1/d), a value, or `nothing` for the parameter `k_J`
- `spawning`: whether a [`Spawning`](@ref) animal releases offspring while the buffer
    pays maintenance; by default it holds off, like pond snails under short days,
    which then survive about twice as long
"""
struct BufferFirst{F,O,K,T} <: AbstractStarvation
    fallback::F
    order::O
    maturity_decay::K
    spawning::Bool
    timescale::T
end
BufferFirst(; fallback=StarvationDeath(), order=ReproductionFirst(), maturity_decay=nothing,
    spawning=false, timescale=1.0u"hr") =
    BufferFirst(fallback, order, maturity_decay, spawning, uconvert(u"d", timescale))
maturity_decay(b::BufferFirst, par) = maturity_decay(b.maturity_decay, par)
maturity_decay(::Nothing, par) = par.k_J
maturity_decay(k_J′, par) = k_J′

"""
    Shrink

Structure keeps shrinking to pay what the buffer cannot. There is no death by
starvation, though shrinking speeds up ageing.
"""
struct Shrink end

"""
    StarvationDeath

    StarvationDeath()

Death by starvation once structural length shrinks to `δ_X` times the largest length
reached (Kooijman 2010, section 2.9 of the comments). Adds the state variable `L_max`.
`δ_X` is a parameter, e.g. 0.8.
"""
struct StarvationDeath end
shrinking_limit(::StarvationDeath, par) = par.δ_X

"""
    ReproductionFirst

The reproduction buffer not yet in a batch pays first, then the batch.
"""
struct ReproductionFirst end

"""
    BatchFirst

The batch being prepared pays first, then the rest of the reproduction buffer.
"""
struct BatchFirst end

required_parameters(::AbstractStarvation) = ()
required_parameters(b::BufferFirst) =
    required_parameters(b.fallback)
required_parameters(::Shrink) = ()
required_parameters(::StarvationDeath) = (:δ_X,)
# The buffer pools of a batch read `κ_R`, which `Spawning` adds
component_parameter_names(::AbstractStarvation) = ()

starvation_state(::AbstractStarvation, L) = (;)
starvation_state(b::BufferFirst, L) = starvation_state(b.fallback, L)
starvation_state(::Shrink, L) = (;)
starvation_state(::StarvationDeath, L) = (; L_max=L)

# The largest length follows length while it is the largest
starvation_rates(::NamedTuple{K}, state, dL) where K =
    :L_max in K ? (; L_max=state.L >= state.L_max ? max(zero(dL), dL) : zero(dL)) : (;)
# Structure restarts in a pupa, and so does the record of its largest length
restart_length_record(state::NamedTuple{K}) where K = :L_max in K ? merge(state, (; L_max=state.L)) : state

"""
    metabolic_powers(metabolism, stage, state, par, environment, t)

The powers (J/d) and specific growth rate `r` (1/d) with the animal's stomach and
starvation rule, as used by the ODE and by [`outputs`](@ref):

- `p_A`, `p_X`: assimilation and ingestion
- `p_C`, `p_S`: mobilisation and somatic maintenance
- `p_J`: maturity maintenance paid
- `p_R`: the flux to maturity or the reproduction buffer
- `W_R`, `W_B`: draws on the reproduction buffer and on the batch, `p_W` their sum
- `unpaid`, `unpaid_fraction`: somatic maintenance paid by shrinking structure,
    in J/d and as a fraction of `p_S`
- `rejuvenation`: the rate (J/d) at which maturity falls
- `starving`: whether the buffer is needed to pay maintenance

The second value holds the stomach rates.
"""
function metabolic_powers(metabolism, stage, state, par, environment, t)
    p = stage_powers(stage, state, par, environment, t)
    fed, d_stomach = feeding_powers(stomach(metabolism), stage, state, par, environment, t, p.p_A)
    p = starvation_powers(starvation(metabolism), stage, state, merge(p, fed), par, environment, t)
    return p, d_stomach
end

starvation_powers(rule::AbstractStarvation, stage, state, p, par, environment, t) =
    starvation_powers(feeding(stage), rule, stage, state, p, par, environment, t)
starvation_powers(rule::AbstractStarvation, stage::Foetus, state, p, par, environment, t) =
    standard_powers(p, par)
starvation_powers(::NoFeeding, rule, stage, state, p, par, environment, t) = standard_powers(p, par)
starvation_powers(::Feeding, ::NoStarvationRule, stage, state, p, par, environment, t) =
    standard_powers(p, par)
function standard_powers(p, par)
    z = zero(p.p_C)
    return merge(p, (; p_R=(1 - par.κ) * p.p_C - p.p_J, W_R=z, W_B=z, p_W=z, unpaid=z,
        unpaid_fraction=0.0, rejuvenation=z, starving=false))
end
function starvation_powers(::Feeding, b::BufferFirst, stage, state, p, par, environment, t)
    (; κ, κ_G, E_G, v, k_J) = par
    (; E, L) = state
    (; p_S, p_J) = p
    TC = getattime(environment, :tempcorrection, t)
    svT = acceleration(morph(stage), state) * v * TC
    pools = buffer_pools(state, par)
    # Somatic maintenance first: the buffer pays the shortfall at r = 0
    D_S = max(zero(p_S), p_S - κ * E * svT / L)                   # J/d
    W_S = draw(b, D_S, pools)
    p_S_reserve = p_S - sum(W_S)                                   # J/d, left to the reserve
    E_G_eff = κ * E * svT / L < p_S_reserve ? κ_G * E_G : E_G      # shrinking at efficiency κ_G
    r_free = (E * svT / L - p_S_reserve / κ) / (E + E_G_eff * L^3 / κ)
    r = growth_rate(morph(stage), r_free)                          # 1/d, eq. 4.2 of the comments
    p_C = r == r_free ? E * (E_G_eff * svT * L^2 + p_S_reserve) / (κ * E + E_G_eff * L^3) : E * (svT / L - r)
    unpaid = max(zero(p_S), p_S_reserve - κ * p_C)                 # J/d, paid by structure
    # Then maturity maintenance, from what the buffer has left
    flux = (1 - κ) * p_C - p_J
    W_J = draw(b, max(zero(flux), -flux), pools .- W_S .* b.timescale)
    unpaid_J = max(zero(flux), -flux - sum(W_J))
    W_R, W_B = ordered(b.order, (W_S .+ W_J)...)
    return merge(p, (; p_C, p_J=p_J - unpaid_J, p_R=max(zero(flux), flux), r, W_R, W_B, p_W=W_R + W_B,
        unpaid, unpaid_fraction=unpaid / p_S, rejuvenation=maturity_decay(b, par) / k_J * unpaid_J,
        starving=D_S > zero(D_S) || flux < zero(flux)))
end

# Draws (first, second) on the buffer pools to pay `D`, in the rule's order
function draw(b::BufferFirst, D, pools)
    first_pool, second_pool = ordered(b.order, max.(zero.(pools), pools)...)
    W_first = smooth_draw(D, first_pool, b.timescale)
    return W_first, smooth_draw(D - W_first, second_pool, b.timescale)
end

# Energy (J, before the reproduction overhead) in the buffer outside a batch, and in the batch
function buffer_pools(state::NamedTuple{K}, par) where K
    :E_B in K || return state.E_R, zero(state.E_R)
    batch = state.E_B / par.κ_R
    return max(zero(batch), state.E_R - batch), batch
end
ordered(::ReproductionFirst, reproduction, batch) = reproduction, batch
ordered(::BatchFirst, reproduction, batch) = batch, reproduction

# A draw at rate `D` on `pool`, easing off as it empties over `τ`
smooth_draw(D, pool, τ) = D > zero(D) && pool > zero(pool) ? D * pool / (pool + D * τ) : zero(D)

# Remove the buffer draws from the buffer and batch rates
function draw_buffers(dE_R, rates::NamedTuple{K}, p, par) where K
    dE_R = dE_R - p.W_R - p.W_B
    :E_B in K || return dE_R, rates
    return dE_R, merge(rates, (; E_B=rates.E_B - par.κ_R * p.W_B))
end

# Whether offspring are held back because the animal is starving
withholds_spawning(::AbstractStarvation, metabolism, stage, state, par, environment, t) = false
function withholds_spawning(b::BufferFirst, metabolism, stage, state, par, environment, t)
    b.spawning && return false
    p, _ = metabolic_powers(metabolism, stage, state, par, environment, t)
    return p.starving
end

## Starvation death

starvation_callback(::AbstractStarvation, stage, par, template) = CallbackSet()
starvation_callback(b::BufferFirst, stage, par, template) =
    starvation_callback(b.fallback, stage, par, template)
starvation_callback(::Shrink, stage, par, template) = CallbackSet()
starvation_callback(::StarvationDeath, stage::Union{Embryo,Foetus,Pupa}, par, template) = CallbackSet()
function starvation_callback(d::StarvationDeath, stage, par, template)
    δ_X = shrinking_limit(d, par)
    margin(u, t, integrator) = ustrip(u"cm", u.metabolism.L - δ_X * u.metabolism.L_max)
    crossing = CallbackReconstructor(margin, template)
    passed = CallbackReconstructor((u, t, integrator) -> margin(u, t, integrator) <= 0, template)
    die! = function (integrator)
        update_state!(integrator, template) do u
            merge(u, (; metabolism=merge(u.metabolism, (; S=zero(u.metabolism.S)))))
        end
        terminate!(integrator)
    end
    return CallbackSet(ContinuousCallback(crossing, nothing, die!), DiscreteCallback(passed, die!))
end
