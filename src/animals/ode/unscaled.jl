
function initialise_state(mbe::MetabolismBehaviorEnvironment)
    metabolism = initialise_state(mbe.metabolism, mbe)
    behavior = initialise_state(mbe.behavior, mbe)
    environment = initialise_state(mbe.environment, mbe)
    return (; metabolism, behavior, environment)
end
initialise_state(o::DEBAnimal, mbe::MetabolismBehaviorEnvironment) =
    initial_state(Unscaled(), first_stage(lifecycle(o)), mbe.par)
function initialise_state(::NullBehavior, mbe::MetabolismBehaviorEnvironment)
    (;)
end
function initialise_state(::AbstractBehavior, ::MetabolismBehaviorEnvironment)
    return NamedTuple()
end
function initialise_state(::AbstractEnvironment, ::MetabolismBehaviorEnvironment)
    return NamedTuple()
end

# State at fertilization
#
# State variables:
# - `E`: J, reserve energy
# - `L`: cm, structural length
# - `E_H`: J, cumulated energy invested into maturity
# - `E_R`: J, reproduction buffer
# - `s_M`: -, acceleration factor, multiplies {p_Am} and v
function initial_state(::Unscaled, stage::Embryo, par)
    l_b, info = compute_length(Birth(), par)
    (; UE0) = initial_scaled_reserve(stage, par, l_b)
    E_0 = UE0 * par.p_Am # J, energy in egg
    L = FERTILISATION_SCALED_LENGTH * par.L_m
    return (; E=E_0, L, E_H=0.0u"J", E_R=0.0u"J", s_M=1.0)
end
function initial_state(::Unscaled, stage::Foetus, par)
    (; g, E_m, L_m) = par
    s = initial_state(Scaled(), stage, par)
    L = s.l * L_m
    E = reserve_density(Scaled(), s, g) * E_m * L^3
    return (; E, L, E_H=0.0u"J", E_R=0.0u"J", s_M=s.s_M)
end

# Integrate environment, behavior and metabolism
function rates(s::AbstractScaling, state, stage::AbstractLifeStage, t)
    mbe = stage.val
    (; metabolism, behavior, environment) = mbe
    # The life stage does not influence the environment
    environment = rates(s, state.environment, environment, t)
    # Life stage and environment both influence behavior
    behavior, inner_environment = rates(s, state.behavior, rebuild(stage, nothing), behavior, mbe, t)
    # Metabolism responds to post-behavioral experience of the environment
    me = MetabolismEnvironment(metabolism, inner_environment, mbe.par)
    metabolism = rates(s, state.metabolism, rebuild(stage, nothing), metabolism, me, t)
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
function rates(::Unscaled, state, stage::AbstractLifeStage, metabolism::DEBAnimal, me, t)
    (; environment, par) = me
    (; p_Am, v, p_M, k_J, κ, κ_G, E_G) = par
    (; E, L, E_H) = state
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    f = stage_food(stage, getattime(environment, :food, t)) # -, scaled functional response at t
    pT_Am, vT, pT_M, kT_J = map(x -> x * TC, (p_Am, v, p_M, k_J))

    s_M = acceleration(morph(stage), state)
    # Growth efficiency only applies when shrinking, section 4.1.5 comments to Kooy2010
    κ_G_or_1 = κ * E * s_M * vT < pT_M * L^4 ? κ_G : oneunit(κ_G)
    r = growth_rate(morph(stage), (E * s_M * vT / L - pT_M * L^3 / κ) / (E + κ_G_or_1 * E_G * L^3 / κ)) # 1/d, specific growth rate

    pA = pT_Am * s_M * f * L^2 # J/d, assimilation
    pC = E * (s_M * vT / L - r) # J/d, mobilized energy flux

    dE = pA - pC # J/d, change in reserve
    dL = r * L / 3 # cm/d, change in length
    ds_M = d_acceleration(morph(stage), state.s_M, r) # 1/d, change in acceleration
    # Maturity is fixed while reproducing, but is still maintained
    dE_H = to_maturity(stage, (1 - κ) * pC - kT_J * E_H) # J/d, change in maturity
    dE_R = to_reproduction(stage, (1 - κ) * pC - kT_J * E_H) # J/d, change in reproduction buffer
    return (; E=dE, L=dL, E_H=dE_H, E_R=dE_R, s_M=ds_M)
end
# A foetus grows with reserve density held at its maximum by the mother
function rates(::Unscaled, state, stage::Foetus, metabolism::DEBAnimal, me, t)
    (; environment, par) = me
    (; v, p_M, k_J, κ, E_G, E_m, g, L_m) = par
    (; L, E_H) = state
    TC = getattime(environment, :tempcorrection, t) # -, temperature correction at t
    f = foetal_supply(par) * stage_food(stage, getattime(environment, :food, t))
    vT, pT_M, kT_J = map(x -> x * TC, (v, p_M, k_J))

    dL = vT / 3 * (f - L / L_m) / (f + g) # cm/d, change in length
    dE = 3 * E_m * L^2 * dL # J/d, change in reserve
    pC = (pT_M * L^3 + 3 * E_G * L^2 * dL) / κ # J/d, mobilized energy flux
    dE_H = (1 - κ) * pC - kT_J * E_H # J/d, change in maturity
    return (; E=dE, L=dL, E_H=dE_H, E_R=zero(dE), s_M=zero(dL / L))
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
