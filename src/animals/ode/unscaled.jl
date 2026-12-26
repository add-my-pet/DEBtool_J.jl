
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
initialise_state(o::DEBAnimal, simulator, mbe::MetabolismBehaviorEnvironment) =
    initial_state(Unscaled(), first_stage(lifecycle(o)), until_transition(simulator), o, mbe.par)
initialise_state(::AbstractBehavior, simulator, ::MetabolismBehaviorEnvironment) = (;)
initialise_state(::AbstractEnvironment, simulator, ::MetabolismBehaviorEnvironment) = (;)

# Unscaled state variables:
# - `E`: J, reserve energy
# - `L`: cm, structural length
# - `E_H`: J, cumulated energy invested into maturity
# - `E_R`: J, reproduction buffer
# - `s_M`: -, acceleration factor, multiplies {p_Am} and v

# Integrate environment, behavior and metabolism
function rates(s::AbstractScaling, state, stage::AbstractLifeStage, t)
    p = stage.val
    (; behavior, environment, par) = p
    # The life stage does not influence the environment
    environment = rates(s, state.environment, environment, t)
    # Life stage and environment both influence behavior
    behavior, inner_environment = rates(s, state.behavior, rebuild(stage, nothing), behavior, p, t)
    # Metabolism responds to post-behavioral experience of the environment
    metabolism = rates(s, state.metabolism, rebuild(stage, nothing), (; environment=inner_environment, par), t)
    return (; metabolism, behavior, environment)
end
function rates(::AbstractScaling, state, stage::AbstractLifeStage, b::NullBehavior, mbe, t)
    # Select environmental parameters for the metabolism to experience
    # By default we just return the temperature correction and functional response
    state = (;)
    tempcorrection = getattime(mbe.environment, :tempcorrection, t) # c, temperature at t
    food = getattime(mbe.environment, :food, t) # -, scaled functional response at t
    inner_environment = ConstantEnvironment(; tempcorrection, food)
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
    (; environment, par) = me
    (; κ) = par
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    food = getattime(environment, :food, t) # -, scaled functional response at t
    stage_growth = growth(stage, state, par, TC, food)
    (; p_A, p_F, p_C, p_J) = stage_powers(stage, state, par, TC, food, stage_growth)
    (; r) = stage_growth
    dE = p_A + p_F - p_C # J/d, change in reserve
    dL = r * state.L / 3 # cm/d, change in length
    ds_M = d_acceleration(morph(stage), state.s_M, r) # 1/d, change in acceleration
    # Maturity is fixed while reproducing, but is still maintained
    dE_H = to_maturity(stage, (1 - κ) * p_C - p_J) # J/d, change in maturity
    dE_R = to_reproduction(stage, (1 - κ) * p_C - p_J) # J/d, change in reproduction buffer
    return (; E=dE, L=dL, E_H=dE_H, E_R=dE_R, s_M=ds_M)
end

"""
    growth(stage, state, par, TC, food)

The specific growth rate `r` (1/d) at temperature correction `TC` and scaled
functional response `food`, as a `NamedTuple` with what [`stage_powers`](@ref)
needs from it for the same stage. The stage type selects how it grows.
"""
function growth(stage::AbstractLifeStage, state, par, TC, food)
    (; v, p_M, κ, κ_G, E_G) = par
    (; E, L) = state
    vT, pT_M = v * TC, p_M * TC
    s_M = acceleration(morph(stage), state)
    # Growth efficiency only applies when shrinking, section 4.1.5 comments to Kooy2010
    κ_G_or_1 = κ * E * s_M * vT < pT_M * L^4 ? κ_G : oneunit(κ_G)
    E_G_eff = κ_G_or_1 * E_G
    r_isomorph = (E * s_M * vT / L - pT_M * L^3 / κ) / (E + E_G_eff * L^3 / κ)
    r = growth_rate(morph(stage), r_isomorph) # 1/d, specific growth rate
    return (; r, r_isomorph, s_M, E_G_eff)
end
# A foetus grows with reserve density held at its maximum by the mother
function growth(stage::Foetus, state, par, TC, food)
    (; v, g, L_m) = par
    (; L) = state
    f = foetal_supply(par) * stage_food(stage, food)
    dL = v * TC / 3 * (f - L / L_m) / (f + g) # cm/d, change in length
    return (; r=3 * dL / L, dL)               # 1/d, specific growth rate
end

"""
    stage_powers(stage, state, par, TC, food, growth)

Assimilation from food `p_A`, reserve supplied to a foetus by its mother `p_F`,
mobilisation `p_C`, somatic maintenance `p_S` and maturity maintenance `p_J` (J/d),
given the [`growth`](@ref) of the stage.

Shared by the ODE (`rates`) and the simulation [`outputs`](@ref),
so outputs always match the dynamics.
"""
function stage_powers(stage::AbstractLifeStage, state, par, TC, food, growth)
    (; p_Am, v, p_M, k_J, κ) = par
    (; E, L, E_H) = state
    (; r, r_isomorph, s_M, E_G_eff) = growth
    f = stage_food(stage, food) # -, scaled functional response
    pT_Am, vT, pT_M, kT_J = map(x -> x * TC, (p_Am, v, p_M, k_J))
    p_A = pT_Am * s_M * f * L^2 # J/d, assimilation
    # J/d, mobilisation E (s_M v/L - r); the closed form avoids cancellation at small L
    p_C = if r == r_isomorph
        E * (E_G_eff * s_M * vT * L^2 + pT_M * L^3) / (κ * E + E_G_eff * L^3)
    else
        E * (s_M * vT / L - r)
    end
    p_F = zero(p_A)             # J/d, no supply from a mother
    p_S = pT_M * L^3            # J/d, somatic maintenance (TODO: surface-area-specific p_T)
    p_J = kT_J * E_H            # J/d, maturity maintenance
    return (; p_A, p_F, p_C, p_S, p_J)
end
# A foetus does not feed: the mother supplies the reserve `p_F`
function stage_powers(stage::Foetus, state, par, TC, food, growth)
    (; p_M, k_J, κ, E_G, E_m) = par
    (; L, E_H) = state
    (; dL) = growth
    p_S = p_M * TC * L^3                  # J/d, somatic maintenance
    p_C = (p_S + 3 * E_G * L^2 * dL) / κ  # J/d, mobilisation
    p_F = 3 * E_m * L^2 * dL + p_C        # J/d, supply from the mother, so dE = p_F - p_C
    p_A = zero(p_F)                       # J/d, no food
    p_J = k_J * TC * E_H                  # J/d, maturity maintenance
    return (; p_A, p_F, p_C, p_S, p_J)
end

# Callbacks for environment, behavior and metabolism are combined
function event_callback(s::AbstractScaling, stage, tr::AbstractTransition, mbe::MetabolismBehaviorEnvironment, trans, start, template)
    CallbackSet(
        event_callback(stage, tr, mbe.environment, template),
        event_callback(stage, tr, mbe.behavior, template),
        end_callback(s, stage, tr, mbe.par, trans, start, template),
    )
end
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
# Nothing ends the last stage, the mean life span is computed in closed form
end_callback(::AbstractScaling, stage, tr::Death, par, trans, start, template) = CallbackSet()
