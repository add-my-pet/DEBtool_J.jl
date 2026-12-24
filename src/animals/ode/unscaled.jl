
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
# - `q`: 1/d^2, aging acceleration
# - `h_A`: 1/d, hazard rate due to aging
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
    return (; E=dE, L=dL, E_H=dE_H, E_R=dE_R, s_M=ds_M,
        aging_rates(aging(stage), state, pC, r, TC, par)...)
end
# A foetus grows with reserve density held at its maximum by the mother
function rates(::Unscaled, state, stage::Foetus, me, t)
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
    return (; E=dE, L=dL, E_H=dE_H, E_R=zero(dE), s_M=zero(dL / L),
        aging_rates(aging(stage), state, pC, 3 * dL / L, TC, par)...)
end

"""
    aging_rates(aging, state, p_C, r, TC, par)

Rates of aging acceleration `q`, hazard rate `h_A` and survival `S`
(DEB3 eq. 6.2), at temperature correction `TC`:

    dq/dt   = (q (L/L_m)^3 s_G + h_a TC^2) e (s_M v/L - r) - r q
    dh_A/dt = q - r h_A
    dS/dt   = -h_A S

where `e (s_M v/L - r)` is `p_C / ([E_m] L^3)`. All are zero in stages with `NoAging`.
"""
function aging_rates(::Aging, state, p_C, r, TC, par)
    (; s_G, h_a, E_m, L_m) = par
    (; L, q, h_A, S) = state
    specific_mobilisation = p_C / (E_m * L^3) # 1/d, e (s_M v/L - r)
    dq = (q * (L / L_m)^3 * s_G + h_a * TC^2) * specific_mobilisation - r * q
    dh_A = q - r * h_A
    dS = -h_A * S
    return (; q=dq, h_A=dh_A, S=dS)
end
function aging_rates(::NoAging, state, p_C, r, TC, par)
    rate = oneunit(par.k_J)
    return (; q=zero(state.q) * rate, h_A=zero(state.h_A) * rate, S=zero(state.S) * rate)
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
# Only death ends the last stage
end_callback(::AbstractScaling, stage, tr::Death, par, trans, start, template) = CallbackSet()

"""
    death_callback(scaling, rule::AbstractDeath, died, template)

The callback that ends a simulation at death in any stage, by `rule`,
and sets `died[]`. The scaled ODE has no survival.
"""
death_callback(::Scaled, rule::AbstractDeath, died, template) = CallbackSet()
death_callback(::Unscaled, ::NoDeath, died, template) = CallbackSet()
function death_callback(::Unscaled, rule::SurvivalLevel, died, template)
    event = CallbackReconstructor(template) do u, t, i
        u.metabolism.S - rule.survival
    end
    return ContinuousCallback(event, i -> (died[] = true; terminate!(i)))
end
