
# The initial state of each component, an egg simulated to birth with the `simulator` settings
function initialise_state(simulator, mbe::MetabolismBehaviorEnvironment)
    metabolism = initialise_state(mbe.metabolism, simulator, mbe)
    behavior = initialise_state(mbe.behavior, simulator, mbe)
    environment = initialise_state(mbe.environment, simulator, mbe)
    return _nested_state(metabolism, behavior, environment)
end
_nested_state(metabolism, behavior, environment) = (; metabolism, behavior, environment)
# An egg that never reaches birth has no state
_nested_state(u::Unreachable, behavior, environment) = u
initialise_state(o::DEBAnimal, simulator, mbe::MetabolismBehaviorEnvironment) = _with_components(
    initial_state(Unscaled(), first_stage(lifecycle(o)), until_transition(simulator), o, mbe.par), o, mbe.par)
_with_components(state::NamedTuple, o, par) = (; state..., reproduction_state(reproduction(o), par)...,
    stomach_state(stomach(o))..., starvation_state(starvation(o), state.L)...)
_with_components(u::Unreachable, o, par) = u
initialise_state(::AbstractBehavior, simulator, ::MetabolismBehaviorEnvironment) = (;)
initialise_state(::AbstractEnvironment, simulator, ::MetabolismBehaviorEnvironment) = (;)

# Unscaled state variables:
# - `E`: J, reserve energy
# - `L`: cm, structural length
# - `E_H`: J, cumulated energy invested into maturity
# - `E_R`: J, reproduction buffer
# - `s_M`: -, acceleration factor, multiplies {p_Am} and v
# - `q`: 1/d^2, ageing acceleration
# - `h_A`: 1/d, hazard rate due to ageing
# - `S`: -, survival probability

# Integrate environment, behavior and metabolism
function rates(s::AbstractScaling, state, stage::AbstractLifeStage, t)
    p = stage.val
    (; behavior, environment, par) = p
    # The life stage does not influence the environment
    environment = rates(s, state.environment, environment, t)
    # Life stage and environment both influence behavior
    behavior, inner_environment = rates(s, state.behavior, rebuild(stage, nothing), behavior, p, t)
    # Metabolism responds to post-behavioral experience of the environment
    metabolism = rates(s, state.metabolism, rebuild(stage, nothing), merge(p, (; environment=inner_environment)), t)
    return (; metabolism, behavior, environment)
end
function rates(::AbstractScaling, state, stage::AbstractLifeStage, b::NullBehavior, mbe, t)
    # Select environmental parameters for the metabolism to experience
    # By default we just return the temperature correction and functional response
    state = (;)
    tempcorrection = getattime(mbe.environment, :tempcorrection, t) # c, temperature at t
    food = functional_response(food_model(mbe.components), getattime(mbe.environment, :food, t), mbe.par) # -, scaled functional response at t
    breeding = breeding_signal(mbe.environment, t)
    inner_environment = ConstantEnvironment(; tempcorrection, food, breeding)
    return state, inner_environment
end
rates(::AbstractScaling, state, b::AbstractEnvironment, t) = state

# Params
# p_Am   J/d.cm^2, surface-area-specific maximum assimilation rate
# v      cm/d, energy conductance
# p_M    J/d.cm^3, somatic maint
# k_J    1/d, maturity maint rate coeff
# κ    -, fraction allocated to growth + som maint
# κ_G  -, growth efficiency
# E_G    J/cm^3, volume-specific costs of structure
function rates(::Unscaled, state, stage::AbstractLifeStage, me, t)
    (; environment, par, aging_start, components) = me
    p, d_stomach = metabolic_powers(components, stage, state, par, environment, t)
    (; p_A, p_C, r) = p
    dE = p_A - p_C # J/d, change in reserve
    dL = r * state.L / 3 # cm/d, change in length
    ds_M = d_acceleration(morph(stage), state.s_M, r) # 1/d, change in acceleration
    # Maturity is fixed while reproducing, but is still maintained
    dE_H = to_maturity(stage, p.p_R) - p.rejuvenation # J/d, change in maturity
    p_R = to_reproduction(stage, p.p_R) # J/d, flux to reproduction buffer
    dE_R, offspring = reproduction_rates(reproduction(components), stage, state, p_R, par, environment, t)
    dE_R, offspring = draw_buffers(dE_R, offspring, p, par)
    aging = aging_rates(aging_start, stage, state, p_C, r, par, environment, t)
    return (; E=dE, L=dL, E_H=dE_H, E_R=dE_R, s_M=ds_M, aging..., offspring..., d_stomach...,
        starvation_rates(state, state, dL)...)
end

# When ageing starts, from the life cycle
struct AgesFromBirth end
# Holometabolous insects: the larva and pupa do not age, the imago starts afresh
# (Llandres et al. 2015)
struct AgesAsImago end
aging_start(lc) = _aging_start(values(lifestages(lc)))
_aging_start(::Tuple{}) = AgesFromBirth()
_aging_start(::Tuple{Pupa,Vararg}) = AgesAsImago()
_aging_start(stages::Tuple) = _aging_start(Base.tail(stages))

"""
    aging_rates(aging_start, stage, state, p_C, r, par, environment, t)

Rates of ageing acceleration `q`, hazard rate `h_A` and survival `S`
(DEB3 eq. 6.2):

    dq/dt   = (q (L/L_m)^3 s_G + h_a TC^2) e (s_M v/L - r) - r q
    dh_A/dt = q - r h_A
    dS/dt   = -h_A S

where `e (s_M v/L - r)` is `p_C / ([E_m] L^3)`. There is no ageing before birth,
nor in the pupa, whose structure restarts from almost nothing. In a life cycle with
a pupa, the larval instars do not age either, so the imago starts with `S = 1`.
"""
aging_rates(aging_start, stage::Union{Embryo,Foetus,Pupa}, state, p_C, r, par, environment, t) = _no_aging(state)
aging_rates(::AgesAsImago, stage::Instar, state, p_C, r, par, environment, t) = _no_aging(state)
_no_aging(state) = (; q=zero(state.q) / u"d", h_A=zero(state.h_A) / u"d", S=zero(state.S) / u"d")
function aging_rates(aging_start, stage::AbstractLifeStage, state, p_C, r, par, environment, t)
    (; s_G, h_a, E_m, L_m) = par
    (; L, q, h_A, S) = state
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    specific_mobilisation = p_C / (E_m * L^3)       # 1/d, e (s_M v/L - r)
    dq = (q * (L / L_m)^3 * s_G + h_a * TC^2) * specific_mobilisation - r * q
    dh_A = q - r * h_A
    dS = -h_A * S
    return (; q=dq, h_A=dh_A, S=dS)
end

"""
    stage_powers(stage, state, par, environment, t)

Assimilation `p_A`, mobilisation `p_C`, somatic maintenance `p_S` and maturity
maintenance `p_J` (J/d), and the specific growth rate `r` (1/d), at time `t`.

Shared by the ODE (`rates`) and the simulation [`outputs`](@ref),
so outputs always match the dynamics. The stage type selects the model
structure: feeding, growth, acceleration.
"""
function stage_powers(stage::AbstractLifeStage, state, par, environment, t)
    (; p_Am, v, p_M, k_J, κ, κ_G, E_G) = par
    (; E, L, E_H) = state
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    f = stage_food(stage, getattime(environment, :food, t)) # -, scaled functional response at t
    pT_Am, vT, pT_M, kT_J = map(x -> x * TC, (p_Am, v, p_M, k_J))

    s_M = acceleration(morph(stage), state)
    # Growth efficiency only applies when shrinking, section 4.1.5 comments to Kooy2010
    κ_G_or_1 = κ * E * s_M * vT < pT_M * L^4 ? κ_G : oneunit(κ_G)
    E_G_eff = κ_G_or_1 * E_G
    r_morph_free = (E * s_M * vT / L - pT_M * L^3 / κ) / (E + E_G_eff * L^3 / κ)
    r = growth_rate(morph(stage), r_morph_free) # 1/d, specific growth rate

    p_A = pT_Am * s_M * f * L^2 # J/d, assimilation
    # J/d, mobilisation E (s_M v/L - r); the closed form avoids cancellation at small L
    p_C = if r == r_morph_free
        E * (E_G_eff * s_M * vT * L^2 + pT_M * L^3) / (κ * E + E_G_eff * L^3)
    else
        E * (s_M * vT / L - r)
    end
    p_S = pT_M * L^3            # J/d, somatic maintenance (TODO: surface-area-specific p_T)
    p_J = kT_J * E_H            # J/d, maturity maintenance
    return (; p_A, p_C, p_S, p_J, r)
end
# A foetus grows with reserve density held at its maximum by the mother,
# who supplies the reserve: here p_A is that supply.
function stage_powers(stage::Foetus, state, par, environment, t)
    (; v, p_M, k_J, κ, E_G, E_m, g, L_m) = par
    (; L, E_H) = state
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    f = foetal_supply(par) * stage_food(stage, getattime(environment, :food, t))
    vT, pT_M, kT_J = map(x -> x * TC, (v, p_M, k_J))

    dL = vT / 3 * (f - L / L_m) / (f + g) # cm/d, change in length
    r = 3 * dL / L                        # 1/d, specific growth rate
    p_S = pT_M * L^3                      # J/d, somatic maintenance
    p_C = (p_S + 3 * E_G * L^2 * dL) / κ  # J/d, mobilisation
    p_A = 3 * E_m * L^2 * dL + p_C        # J/d, supply from the mother, so dE = p_A - p_C
    p_J = kT_J * E_H                      # J/d, maturity maintenance
    return (; p_A, p_C, p_S, p_J, r)
end

# Callbacks for environment, behavior and metabolism are combined
function event_callback(s::AbstractScaling, stage, tr::AbstractTransition, mbe::MetabolismBehaviorEnvironment, trans, start, template)
    CallbackSet(
        event_callback(stage, tr, mbe.environment, template),
        event_callback(stage, tr, mbe.behavior, template),
        end_callback(s, stage, tr, mbe.par, trans, start, template),
        death_callback(s, template),
        reproduction_callback(s, reproduction(mbe.metabolism), stage, mbe.par, template),
        starvation_callback(s, starvation(mbe.metabolism), stage, mbe.par, template),
    )
end
# Offspring and starvation are only simulated without scaling
reproduction_callback(::Scaled, reproduction, stage, par, template) = CallbackSet()
reproduction_callback(::Unscaled, reproduction, stage, par, template) =
    reproduction_callback(reproduction, stage, par, template)
starvation_callback(::Scaled, starvation, stage, par, template) = CallbackSet()
starvation_callback(::Unscaled, starvation, stage, par, template) =
    starvation_callback(starvation, stage, par, template)
event_callback(stage, tr::AbstractTransition, ::AbstractEnvironment, template) = CallbackSet()
event_callback(stage, tr::AbstractTransition, ::AbstractBehavior, template) = CallbackSet()

# Callback ending a life stage in the simulation
function end_callback(s::AbstractScaling, stage, tr::AbstractTransition, par, trans, start, template)
    condition = end_condition(s, stage, tr, par, trans, start)
    event = CallbackReconstructor(template) do u, t, i
        distance(condition, u.metabolism, t)
    end
    return ContinuousCallback(event, terminate!)
end
# Only the death callback ends the last stage
end_callback(::AbstractScaling, stage, tr::Death, par, trans, start, template) = CallbackSet()

# Survival at death: the median life span, as in NicheMapR
const SURVIVAL_AT_DEATH = 0.5

# Death ends a simulation in any stage, when survival falls to `SURVIVAL_AT_DEATH`.
# Estimation computes the mean life span in closed form instead.
death_callback(::Scaled, template) = CallbackSet()
function death_callback(::Unscaled, template)
    event = CallbackReconstructor(template) do u, t, i
        u.metabolism.S - SURVIVAL_AT_DEATH
    end
    return ContinuousCallback(event, terminate!; rootfind=SciMLBase.RightRootFind)
end
is_dead(::Scaled, state) = false
is_dead(::Unscaled, state) = state.S <= SURVIVAL_AT_DEATH
