"""
    scaled_powers(stage, state, par)

Energy fluxes (powers) of an organism in scaled `state` during `stage`,
in units of `{p_Am} L_m^2`, as MATLAB `scaled_power`.

Returns a `NamedTuple` with fields `assimilation`, `mobilization`, `somatic`,
`maturity`, `growth`, `reproduction`, `dissipation` and `buffer`, the flux into the reproduction buffer.
Here `reproduction` is maturation in stages that are still maturing.
"""
function scaled_powers(stage::AbstractLifeStage, state, par)
    (; g, k, l_T, κ, κ_R, f) = par
    (; v_H, u_E, l) = state
    e = reserve_density(Scaled(), state, g)
    s_M = acceleration(morph(stage), state)
    ρ = growth_rate(morph(stage), g * (e * s_M / l - 1 - s_M * l_T / l) / (e + g))
    assimilation = stage_food(stage, f) * s_M * l^2
    mobilization = u_E * (g * s_M / l - ρ)
    somatic = κ * l^2 * (l + s_M * l_T)
    maturity = k * (1 - κ) * v_H # scaled maturity v_H includes the 1 / (1 - κ)
    growth = max(zero(somatic), κ * mobilization - somatic)
    reproduction = max(zero(maturity), (1 - κ) * mobilization - maturity)
    # Only reproduction fixed in eggs is not dissipated
    dissipation = somatic + maturity + (1 - to_reproduction(stage, κ_R)) * reproduction
    # Flux into the reproduction buffer, zero while maturing
    buffer = to_reproduction(stage, reproduction)
    return (; assimilation, mobilization, somatic, maturity, growth, reproduction, dissipation, buffer)
end

"""
    at_scaled_state(f, o::DEBAnimal, pars, transitions::Transitions, condition)

Apply `f(stage, state, τ)` to the scaled state and scaled age where `condition` is first reached,
e.g. a `LengthThreshold` or `TimeThreshold`, in the stage that contains it.
The state is found by solving the stage ODE from its start until `condition`.
`transitions` must be for a single sex. Returns NaN if `condition` is never reached.
"""
function at_scaled_state(f, o::DEBAnimal, pars, transitions::Transitions, condition)
    lc = lifecycle(o)
    stages = map(last, values(lc))
    init = Fertilization((; state=initial_state(Scaled(), first_stage(lc), pars, transitions), τ=0.0))
    # Each stage ends with the transition after the one that starts it
    return _at_scaled_state(f, o, pars, transitions, condition, init, stages, Base.tail(values(transitions)))
end
# Egg embryos start from the initial reserve, set by the length at birth
initial_state(s::Scaled, stage, pars, transitions::Transitions) = initial_state(s, stage, pars)
initial_state(s::Scaled, stage::AbstractEmbryo, pars, transitions::Transitions) =
    initial_state(s, stage, pars, transitions[Birth()].state.l)
function _at_scaled_state(f, o, pars, transitions, condition, previous, stages::Tuple, trans::Tuple)
    stage, transition = first(stages), first(trans)
    # The last stage contains everything after its start
    if length(stages) == 1 || reached(condition, transition.val)
        s = Scaled()
        # Egg embryos are solved in closed form, without an ODE state
        isnothing(previous.val.state) && return _nan(f(stage, transition.val.state, transition.val.τ))
        # A condition reached at the start of the stage never crosses zero in the solve
        reached(condition, previous.val) && return f(stage, stage_entry(s, stage, previous.val.state, pars), previous.val.τ)
        mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), ConstantEnvironment(; food=pars.f), pars)
        state = (; metabolism=previous.val.state, behavior=(;), environment=(;))
        (; sols, states) = simulate(TRANSITION_SIMULATOR, s, mbe, transitions, state, previous.val.τ, (stage => transition,);
            callback=CallbackSet(condition_callback(condition, state), steady_callback()), save_everystep=false, save_start=false)
        sol = last(sols)
        return f(stage, observed_at(sol.retcode, condition, last(last(states)), last(sol.t))...)
    else
        return _at_scaled_state(f, o, pars, transitions, condition, transition, Base.tail(stages), Base.tail(trans))
    end
end
# Whether a transition is at or beyond the condition
reached(c::LengthThreshold, transition) = c.val <= transition.state.l
reached(c::TimeThreshold, transition) = c.val <= transition.τ
# Stop the simulation where the condition is reached
condition_callback(c, template) = ContinuousCallback(CallbackReconstructor((u, t, i) -> distance(c, u.metabolism, t), template), terminate!)
# The state and time where the condition is reached. At equilibrium the state stays until
# any later time, but no other condition is reached.
observed_at(retcode, c, state, τ) = retcode == SciMLBase.ReturnCode.Terminated ? (state, τ) : at_equilibrium(c, state, τ)
at_equilibrium(c::TimeThreshold, state, τ) = (state, c.val)
at_equilibrium(c, state, τ) = (_nan_state(state), oftype(τ, NaN))
_nan(x::Number) = x * NaN
_nan(x::NamedTuple) = map(_nan, x)
# The state at a condition that is never reached
_nan_state(st::NamedTuple) = map(_nan_state, st)
_nan_state(x::Number) = x * NaN
_nan_state(x) = x

"""
    scaled_powers_at_length(o::DEBAnimal, pars, transitions::Transitions, l)

Scaled powers at scaled structural length `l`, for the stage that contains it.
"""
scaled_powers_at_length(o::DEBAnimal, pars, transitions::Transitions, l) =
    at_scaled_state((stage, state, τ) -> scaled_powers(stage, state, pars), o, pars, transitions, LengthThreshold(l))

# Molar volume of gas at 20 °C and 1 bar, as used in AmP
const MOLAR_GAS_VOLUME = 24.4u"L/mol"
const O2_MOLAR_MASS = 31.998u"g/mol"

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
    oxygen_consumption(powers, par, TC, [units])

O2 consumed per time from scaled `powers`, at temperature correction `TC`.
Returned in `units`, as a volume of gas, an amount or a mass of O2, or ml/h by default.
"""
oxygen_consumption(powers, par, TC, units=u"ml/hr") =
    _oxygen_units(-mineral_fluxes(powers, par, TC)[3], units)
_oxygen_units(J_O, x::Unitful.Quantity) = _oxygen_units(J_O, Unitful.unit(x))
_oxygen_units(J_O, units::AbstractArray) = _oxygen_units(J_O, first(units))
_oxygen_units(J_O, ::Nothing) = _oxygen_units(J_O, u"ml/hr")
_oxygen_units(J_O, units::Unitful.Units) = _oxygen_units(dimension(units), J_O, units)
_oxygen_units(::typeof(dimension(u"mol/hr")), J_O, units) = uconvert(units, J_O)
_oxygen_units(::typeof(dimension(u"g/hr")), J_O, units) = uconvert(units, J_O * O2_MOLAR_MASS)
# Volumes of gas are converted from moles at the molar gas volume
_oxygen_units(dimension, J_O, units) = uconvert(units, J_O * MOLAR_GAS_VOLUME)
