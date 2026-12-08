# Initial state at fertilisation, from the first life stage.
# An egg embryo is only solved in closed form, so has no ODE state.
#
# State variables:
# - `v_H`: scaled maturity
# - `e`: scaled reserve density
# - `l`: scaled structural length
# - `s_M`: acceleration factor, multiplies {p_Am} and v
# - `aging`: aging state, or `()` when not tracked
const FERTILISATION_SCALED_LENGTH = 1e-20

init_scaled_state(::AbstractLifeStage) = nothing
init_scaled_state(::Foetus) = (v_H=1e-20, e=1.0, l=FERTILISATION_SCALED_LENGTH, s_M=1.0, aging=())

# A foetus grows at the maximum rate, its reserve density is held at 1 by the mother
function d_scaled(state, stage::Foetus, τ) # τ: scaled time since start development
    par = stage.val.par
    (; v_H, e, l) = state
    (; g, k) = par
    f = foetal_supply(par) * stage_food(stage, getattime(stage.val.environment, :food, τ)) # -, scaled functional response

    dl = (g / 3) * (f - l) / (f + g)    # d/d τ l
    dv_H = 3 * l^2 * dl + l^3 - k * v_H # d/d τ v_H
    return (; v_H=dv_H, e=zero(e), l=dl, s_M=zero(state.s_M), aging=d_scaled_aging(state, stage, τ))
end
function d_scaled(state, stage::AbstractLifeStage, τ)
    par = stage.val.par
    (; g, k, l_T) = par
    (; v_H, e, l) = state

    f = stage_food(stage, getattime(stage.val.environment, :food, τ))

    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g)) # -, scaled specific growth rate
    de = (f - e) * g * s_M / l # d/d τ e
    dl = l * ρ / 3 # d/d τ l
    ds_M = d_acceleration(morph(stage), state.s_M, ρ) # d/d τ s_M
    dv_H = to_maturity(stage, e * l^3 * (s_M / l - ρ / g) - k * v_H) # d/d τ v_H

    return (; v_H=dv_H, e=de, l=dl, s_M=ds_M, aging=d_scaled_aging(state, stage, τ))
end

scaled_transition_callback(tr::AbstractTransition, model, template) = 
    ContinuousCallback(scaled_transition_event(tr, model, template), terminate!)
# Death is a discrete event? Maybe it should be continuous on a vector?
scaled_transition_callback(tr::Ultimate, model, template) = 
    DiscreteCallback(scaled_transition_event(tr, model, template), terminate!)

# Events - based on v_H
scaled_transition_event(tr::AbstractTransition, model, template) = CallbackReconstructor(template) do u, t, i
    scaled_maturity_threshold(tr, i.p.val.par) - u.v_H
end
scaled_transition_event(::Ultimate, model, template) = CallbackReconstructor(template) do u, t, i
    u.aging.S > 1e-6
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

