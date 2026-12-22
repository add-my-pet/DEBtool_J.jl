# Initial state at fertilization, from the first life stage.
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

initial_state(::Scaled, ::AbstractLifeStage, par) = nothing
function initial_state(::Scaled, ::Foetus, par)
    l = FERTILISATION_SCALED_LENGTH
    # Reserve density is held at 1 by the mother
    return (v_H=1e-20, u_E=l^3 / par.g, l, s_M=1.0, v_R=0.0, aging=())
end

reserve_density(::Scaled, state, g) = g * state.u_E / state.l^3

# A foetus grows at the maximum rate, its reserve density is held at 1 by the mother
function rates(::Scaled, state, stage::Foetus, τ) # τ: scaled time since start development
    par = stage.val.par
    (; v_H, l) = state
    (; g, k) = par
    f = foetal_supply(par) * stage_food(stage, getattime(stage.val.environment, :food, τ)) # -, scaled functional response

    dl = (g / 3) * (f - l) / (f + g)    # d/d τ l
    du_E = 3 * l^2 * dl / g             # d/d τ u_E
    dv_H = 3 * l^2 * dl + l^3 - k * v_H # d/d τ v_H
    # Aging starts at birth
    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=zero(state.s_M), v_R=zero(state.v_R), aging=())
end
function rates(::Scaled, state, stage::AbstractLifeStage, τ)
    par = stage.val.par
    (; g, k, l_T) = par
    (; v_H, u_E, l) = state

    f = stage_food(stage, getattime(stage.val.environment, :food, τ))

    e = reserve_density(Scaled(), state, g)
    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g)) # -, scaled specific growth rate
    mobilization = u_E * (g * s_M / l - ρ)
    du_E = f * s_M * l^2 - mobilization # d/d τ u_E
    dl = l * ρ / 3 # d/d τ l
    ds_M = d_acceleration(morph(stage), state.s_M, ρ) # d/d τ s_M
    dv_H = to_maturity(stage, mobilization - k * v_H) # d/d τ v_H
    dv_R = to_reproduction(stage, mobilization - k * v_H) # d/d τ v_R

    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=ds_M, v_R=dv_R, aging=d_aging(Scaled(), state.aging, state, ρ, mobilization, par))
end

function end_callback(s::Scaled, stage, tr::AbstractTransition, pars, trans, start, template)
    condition = end_condition(s, stage, tr, pars, trans, start)
    event = CallbackReconstructor(template) do u, t, i
        distance(condition, u, t)
    end
    return ContinuousCallback(event, terminate!)
end
# Death ends the final stage, when survival falls below `DEAD_FOR_SURE`
function end_callback(::Scaled, stage, tr::Death, pars, trans, start, template)
    event = CallbackReconstructor(template) do u, t, i
        u.aging.S - DEAD_FOR_SURE
    end
    return ContinuousCallback(event, terminate!)
end

"""
    d_aging(::Scaled, aging, state, ρ, mobilization, par)

Aging rates driven by the stage's own reserve mobilization and growth,
following DEB3 section 6.1.1 (MATLAB `dget_qhSt_*`).

## State variables for `aging` field

- `q`:   -, scaled aging acceleration
- `h_A`: -, scaled hazard rate due to aging
- `S`:   -, survival probability
- `t`:   -, scaled cumulative survival, its final value is the scaled mean life span

`aging` is `()` when not tracked, e.g. before birth.
"""
d_aging(::Scaled, ::Tuple{}, state, ρ, mobilization, par) = ()
function d_aging(::Scaled, aging::NamedTuple, state, ρ, mobilization, par)
    (; g, s_G, h_a, k_M) = par
    (; q, h_A, S) = aging
    l3 = state.l^3
    # Mobilization per unit of scaled reserve capacity, e (g s_M / l - ρ) in MATLAB
    specific_mobilization = g * mobilization / l3
    dq = (q * l3 * s_G + h_a / k_M^2) * specific_mobilization - ρ * q
    dh_A = q - ρ * h_A
    dS = -h_A * S
    dt = S
    return (; q=dq, h_A=dh_A, S=dS, t=dt)
end

# Aging starts at birth with zero acceleration and hazard
init_scaled_aging() = (; q=0.0, h_A=0.0, S=1.0, t=0.0)

# Survival probability below which an animal is considered dead
const DEAD_FOR_SURE = 1e-6
