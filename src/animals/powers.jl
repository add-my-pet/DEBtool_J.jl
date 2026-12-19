"""
    scaled_powers(stage, state, par)

Energy fluxes (powers) of an organism in scaled `state` during `stage`,
in units of `{p_Am} L_m^2`, as MATLAB `scaled_power`.

Returns a `NamedTuple` with fields `assimilation`, `mobilisation`, `somatic`,
`maturity`, `growth`, `reproduction` and `dissipation`.
Here `reproduction` is maturation in stages that are still maturing.
"""
function scaled_powers(stage::AbstractLifeStage, state, par)
    (; g, k, l_T, κ, κ_R, f) = par
    (; v_H, u_E, l) = state
    e = scaled_reserve_density(state, g)
    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g))
    assimilation = stage_food(stage, f) * s_M * l^2
    mobilisation = u_E * (g * s_M / l - ρ)
    somatic = κ * l^2 * (l + s_M * l_T)
    maturity = k * (1 - κ) * v_H # scaled maturity v_H includes the 1 / (1 - κ)
    growth = max(zero(somatic), κ * mobilisation - somatic)
    reproduction = max(zero(maturity), (1 - κ) * mobilisation - maturity)
    # Only reproduction fixed in eggs is not dissipated
    dissipation = somatic + maturity + (1 - to_reproduction(stage, κ_R)) * reproduction
    return (; assimilation, mobilisation, somatic, maturity, growth, reproduction, dissipation)
end

"""
    scaled_powers_at_length(o::DEBAnimal, pars, transitions::Transitions, l)

Scaled powers at scaled structural length `l`, for the stage that contains it.
The state is found by solving the stage ODE from its start until it reaches `l`.
`transitions` must be for a single sex. Returns NaN powers if `l` is never reached.
"""
function scaled_powers_at_length(o::DEBAnimal, pars, transitions::Transitions, l)
    lc = lifecycle(o)
    stages = map(first, values(lc))
    init = Fertilisation((; state=init_scaled_state(first_stage(lc), pars), τ=0.0))
    return _powers_at_length(o, pars, l, init, stages, values(transitions))
end
function _powers_at_length(o, pars, l, previous, stages::Tuple, trans::Tuple)
    stage, transition = first(stages), first(trans)
    if l <= transition.val.state.l || length(stages) == 1
        # Egg embryos are solved in closed form, without an ODE state
        isnothing(previous.val.state) && return _nan_powers(stage, transition.val.state, pars)
        start = scaled_stage_entry(stage, previous.val.state, pars)
        condition = LengthThreshold(l)
        event = CallbackReconstructor(start) do u, t, i
            distance(condition, u, t)
        end
        state, _ = solve_scaled_stage(stage, o, pars, start, previous.val.τ, ContinuousCallback(event, terminate!))
        return scaled_powers(stage, state, pars)
    else
        return _powers_at_length(o, pars, l, transition, Base.tail(stages), Base.tail(trans))
    end
end
_nan_powers(stage, state, pars) = map(x -> x * NaN, scaled_powers(stage, state, pars))

# Molar volume of gas at 20 °C and 1 bar, as used in AmP
const MOLAR_GAS_VOLUME = 24.4u"L/mol"

"""
    mineral_fluxes(powers, par, TC)

Mineral fluxes (CO2, H2O, O2, NH3) in mol/d from scaled `powers`,
using the mass-power couplers `eta_O` and conservation of chemical elements.
Consumed minerals have negative fluxes.
"""
function mineral_fluxes(powers, par, TC)
    (; p_Am, L_m, eta_O, n_O, n_M) = par
    p_ref = TC * p_Am * L_m^2 # J/d, maximum assimilation power at maximum size
    p_ADG = SVector(powers.assimilation, powers.dissipation, powers.growth) .* p_ref
    J_organic = eta_O * p_ADG # mol/d, fluxes of food, structure, reserve and faeces
    return -(n_M \ n_O) * J_organic
end

"""
    oxygen_consumption(powers, par, TC)

Volume of O2 consumed per time from scaled `powers`, at temperature correction `TC`.
"""
oxygen_consumption(powers, par, TC) =
    uconvert(u"ml/hr", -mineral_fluxes(powers, par, TC)[3] * MOLAR_GAS_VOLUME)
