# Initial state at fertilization, from the first life stage.
# An egg embryo is only solved in closed form, so has no ODE state.
#
# State variables:
# - `v_H`: scaled maturity
# - `u_E`: scaled reserve, `e * l^3 / g`
# - `l`: scaled structural length
# - `s_M`: acceleration factor, multiplies {p_Am} and v
# - `v_R`: scaled reproduction buffer, scaled as `v_H`
const FERTILISATION_SCALED_LENGTH = 1e-20

initial_state(::Scaled, ::AbstractLifeStage, par) = nothing
function initial_state(::Scaled, ::Foetus, par)
    l = FERTILISATION_SCALED_LENGTH
    # Reserve density is held at 1 by the mother
    return (v_H=1e-20, u_E=l^3 / par.g, l, s_M=1.0, v_R=0.0)
end

reserve_density(::Scaled, state, g) = g * state.u_E / state.l^3

# A foetus grows at the maximum rate, its reserve density is held at 1 by the mother
function rates(::Scaled, state, stage::Foetus, metabolism::DEBAnimal, me, τ) # τ: scaled time since start development
    (; environment, par) = me
    (; v_H, l) = state
    (; g, k) = par
    f = foetal_supply(par) * stage_food(stage, getattime(environment, :food, τ)) # -, scaled functional response

    dl = (g / 3) * (f - l) / (f + g)    # d/d τ l
    du_E = 3 * l^2 * dl / g             # d/d τ u_E
    dv_H = 3 * l^2 * dl + l^3 - k * v_H # d/d τ v_H
    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=zero(state.s_M), v_R=zero(state.v_R))
end
function rates(::Scaled, state, stage::AbstractLifeStage, metabolism::DEBAnimal, me, τ)
    (; environment, par) = me
    (; g, k, l_T) = par
    (; v_H, u_E, l) = state

    f = stage_food(stage, getattime(environment, :food, τ))

    e = reserve_density(Scaled(), state, g)
    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g)) # -, scaled specific growth rate
    mobilization = u_E * (g * s_M / l - ρ)
    du_E = f * s_M * l^2 - mobilization # d/d τ u_E
    dl = l * ρ / 3 # d/d τ l
    ds_M = d_acceleration(morph(stage), state.s_M, ρ) # d/d τ s_M
    dv_H = to_maturity(stage, mobilization - k * v_H) # d/d τ v_H
    dv_R = to_reproduction(stage, mobilization - k * v_H) # d/d τ v_R

    return (; v_H=dv_H, u_E=du_E, l=dl, s_M=ds_M, v_R=dv_R)
end

