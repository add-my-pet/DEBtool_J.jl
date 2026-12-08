# Initial state at fertilisation, from the first life stage.
# An egg embryo is only solved in closed form, so has no ODE state.
#
# State variables:
# - `v_H`: scaled maturity
# - `u_E`: scaled reserve, `e * l^3 / g`
# - `l`: scaled structural length
# - `s_M`: acceleration factor, multiplies {p_Am} and v
# - `v_R`: scaled reproduction buffer, scaled as `v_H`
# - `aging`: aging state, or `()` when not tracked
const FERTILISATION_SCALED_LENGTH = 1e-20

init_scaled_state(::AbstractLifeStage, par) = nothing
function init_scaled_state(::Foetus, par)
    l = FERTILISATION_SCALED_LENGTH
    # Reserve density is held at 1 by the mother
    return (v_H=1e-20, u_E=l^3 / par.g, l, s_M=1.0, v_R=0.0, aging=())
end

scaled_reserve_density(state, g) = g * state.u_E / state.l^3

# A foetus grows at the maximum rate, its reserve density is held at 1 by the mother
function d_scaled(state, stage::Foetus, τ) # τ: scaled time since start development
    par = stage.val.par
    (; v_H, l) = state
    (; g, k) = par
    f = foetal_supply(par) * stage_food(stage, getattime(stage.val.environment, :food, τ)) # -, scaled functional response

    dl = (g / 3) * (f - l) / (f + g)    # d/d τ l
    du_E = 3 * l^2 * dl / g             # d/d τ u_E
    dv_H = 3 * l^2 * dl + l^3 - k * v_H # d/d τ v_H
    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=zero(state.s_M), v_R=zero(state.v_R), aging=d_scaled_aging(state, stage, τ))
end
function d_scaled(state, stage::AbstractLifeStage, τ)
    par = stage.val.par
    (; g, k, l_T) = par
    (; v_H, u_E, l) = state

    f = stage_food(stage, getattime(stage.val.environment, :food, τ))

    e = scaled_reserve_density(state, g)
    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g)) # -, scaled specific growth rate
    mobilisation = u_E * (g * s_M / l - ρ)
    du_E = f * s_M * l^2 - mobilisation # d/d τ u_E
    dl = l * ρ / 3 # d/d τ l
    ds_M = d_acceleration(morph(stage), state.s_M, ρ) # d/d τ s_M
    dv_H = to_maturity(stage, mobilisation - k * v_H) # d/d τ v_H
    dv_R = to_reproduction(stage, mobilisation - k * v_H) # d/d τ v_R

    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=ds_M, v_R=dv_R, aging=d_scaled_aging(state, stage, τ))
end

function scaled_transition_callback(stage, tr::AbstractTransition, pars, trans, start, template)
    condition = scaled_end_condition(stage, tr, pars, trans, start)
    event = CallbackReconstructor(template) do u, t, i
        distance(condition, u, t)
    end
    return ContinuousCallback(event, terminate!)
end
# Death is a discrete event? Maybe it should be continuous on a vector?
function scaled_transition_callback(stage, tr::Ultimate, pars, trans, start, template)
    event = CallbackReconstructor(template) do u, t, i
        u.aging.S > 1e-6
    end
    return DiscreteCallback(event, terminate!)
end

"""
    d_scaled_aging(state, stage::AbstractLifeStage, τ)

# Arguments

- `state`
- `stage`: A life stage wrapper holding a `MetabolismBehaviorEnvironment` object.
- 'τ': scaled time since birth

## State variables for `aging` field

- 'q':   -, scaled aging acceleration
- 'h_A': -, scaled hazard rate due to aging
- 'S':   -, survival prob
- 't':   -, scaled cumulative survival

"""
d_scaled_aging(state, stage::AbstractLifeStage, τ) = d_scaled_aging(state.aging, state, stage, τ)
d_scaled_aging(::Tuple{}, state, stage::AbstractLifeStage, τ) = ()
function d_scaled_aging(aging::NamedTuple, state, stage::AbstractLifeStage, τ)
    par = stage.val.par
    thinning = false # TODO 
    (; f, g, s_G, h_a, k_M) = par
    h_a = h_a / k_M^2 # scale
    h_B = haskey(par, :h_B) ? par.h_B : 0.0 
    (; q, h_A, S, t) = aging  
    l = state.l
  
    rho_B = 1/ 3/ (1 + f/ g)g 
    r = 3 * rho_B * (f/ l - 1)g

    dq = f * (q * l^3 * s_G + h_a) * (g/ l - r) - r * q
    dh_A = q - r * h_A
    h_X = thinning * r * 2 / 3
    h = h_A + h_B + h_X
    dS = -h * S
    dt = S

    return (; q=dq, h_A=dh_A, S=dS, t=dt) 
end

aging_init(o) = (; q=0.0, h_A=0.0, S=1.0, t=0.0)

