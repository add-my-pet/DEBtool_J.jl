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
    p = allocated_powers(stage, mobilization, somatic, maturity, κ, κ_R, nonnegative)
    return (; assimilation, mobilization, somatic, maturity,
        growth=p.p_G, reproduction=p.p_R, dissipation=p.p_D, buffer=p.p_buffer)
end

"""
    allocated_powers(stage, p_C, p_S, p_J, κ, κ_R, [bound])

Where mobilised reserve `p_C` goes, net of somatic and maturity maintenance `p_S` and `p_J`,
in the units of the powers given:

- `p_G`: growth, `κ p_C - p_S`
- `p_R`: maturation or reproduction, `(1 - κ) p_C - p_J`
- `p_D`: dissipation, `p_S + p_J + p_R` while maturing, `p_S + p_J + (1 - κ_R) p_R`
    once reproducing, as only reproduction fixed in eggs is not dissipated
- `p_buffer`: the flux into the reproduction buffer, zero while maturing

`bound` is applied to `p_G` and `p_R`: [`nonnegative`](@ref) as MATLAB `scaled_power`,
or by default none, as in the ODE.
"""
function allocated_powers(stage::AbstractLifeStage, p_C, p_S, p_J, κ, κ_R, bound=identity)
    p_G = bound(κ * p_C - p_S)
    p_R = bound((1 - κ) * p_C - p_J)
    p_D = p_S + p_J + (1 - to_reproduction(stage, κ_R)) * p_R
    return (; p_G, p_R, p_D, p_buffer=to_reproduction(stage, p_R))
end
nonnegative(x) = max(zero(x), x)

"""
    mass_fluxes(powers, par)

Organic and mineral fluxes (mol/d) from the powers `p_A`, `p_D` and `p_G`
(Kooijman 2010, Chapter 4). Negative fluxes are uptake, positive are production.

- organic, `eta_O * [p_A, p_D, p_G]`:
    `J_X` food, `J_V` structure, `J_E` reserve, `J_P` faeces
- mineral, `-(n_M \\ n_O) * [J_X, J_V, J_E, J_P]`:
    `J_C` CO₂, `J_H` H₂O, `J_O` O₂, `J_N` N-waste

A foetus has no food, so `p_A` is zero and `J_E` is the reserve taken from the mother.
"""
function mass_fluxes(p, par)
    (; eta_O, n_O, n_M) = par
    J_X, J_V, J_E, J_P = J_organic = eta_O * SVector(p.p_A, p.p_D, p.p_G)
    J_C, J_H, J_O, J_N = -(n_M \ n_O) * J_organic
    return (; J_X, J_V, J_E, J_P, J_C, J_H, J_O, J_N)
end

"""
    at_scaled_state(f, e::AbstractEstimator, o::DEBAnimal, pars, transitions::Transitions, condition)

Apply `f(stage, state, τ)` to the scaled state and scaled age where `condition` is first reached,
e.g. a `LengthThreshold` or `TimeThreshold`, in the stage that contains it.
The state is found by solving the stage ODE from its start until `condition`, with the simulator of `e`.
`transitions` must be for a single sex. Returns `Unreachable` if `condition` is never reached.
"""
function at_scaled_state(f, e::AbstractEstimator, o::DEBAnimal, pars, transitions::Transitions, condition)
    stages = map(last, values(lifecycle(o)))
    # Each stage ends with the transition after the one that starts it
    return _at_scaled_state(f, e, o, pars, transitions, condition, first(values(transitions)), stages, Base.tail(values(transitions)))
end
function _at_scaled_state(f, e, o, pars, transitions, condition, previous, stages::Tuple, trans::Tuple)
    stage, transition = first(stages), first(trans)
    # The last stage contains everything after its start
    if length(stages) == 1 || reached(condition, transition.val)
        s = Scaled()
        # A condition reached at the start of the stage never crosses zero in the solve
        reached(condition, previous.val) && return f(stage, stage_entry(s, stage, previous.val.state, pars), previous.val.τ)
        mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), ConstantEnvironment(; food=pars.f), pars)
        state = (; metabolism=previous.val.state, behavior=(;), environment=(;))
        (; sols, states) = simulate(e.simulator, s, mbe, transitions, state, previous.val.τ, (stage => transition,);
            callback=CallbackSet(condition_callback(condition, state), steady_callback()), save_everystep=false, save_start=false)
        sol = last(sols)
        return _observe(f, stage, observed_at(sol.retcode, condition, stage, last(last(states)).metabolism, last(sol.t)))
    else
        return _at_scaled_state(f, e, o, pars, transitions, condition, transition, Base.tail(stages), Base.tail(trans))
    end
end
_observe(f, stage, (state, τ)::Tuple) = f(stage, state, τ)
_observe(f, stage, u::Unreachable) = u
# Whether a transition is at or beyond the condition
reached(c::LengthThreshold, transition) = c.val <= transition.state.l
reached(c::TimeThreshold, transition) = c.val <= transition.τ
# Stop the simulation where the condition is reached
condition_callback(c, template) = ContinuousCallback(CallbackReconstructor((u, t, i) -> distance(c, u.metabolism, t), template), terminate!)
# The state and time where the condition is reached. At equilibrium the state stays until
# any later time, but no other condition is reached.
observed_at(retcode, c, stage, state, τ) =
    retcode == SciMLBase.ReturnCode.Terminated ? (state, τ) : at_equilibrium(c, stage, state, τ)
at_equilibrium(c::TimeThreshold, stage, state, τ) = (state, c.val)
at_equilibrium(c, stage, state, τ) = Unreachable(stage, c)

"""
    at_length(f, e::AbstractEstimator, o::DEBAnimal, pars, transitions::Transitions, l)

Apply `f(scaled_powers)` to the scaled powers at scaled structural length `l`, in the stage that contains it.
Returns `Unreachable` if `l` is never reached.
"""
at_length(f, e::AbstractEstimator, o::DEBAnimal, pars, transitions::Transitions, l) =
    at_scaled_state((stage, state, τ) -> f(scaled_powers(stage, state, pars)), e, o, pars, transitions, LengthThreshold(l))

# Molar volume of gas at 20 °C and 1 bar, as used in AmP
const MOLAR_GAS_VOLUME = 24.4u"L/mol"
const O2_MOLAR_MASS = 31.998u"g/mol"

# Scaled `powers` as powers in J/d, at temperature correction `TC`
function unscaled_powers(powers, par, TC)
    p_ref = TC * par.p_Am * par.L_m^2 # J/d, maximum assimilation power at maximum size
    return (; p_A=powers.assimilation * p_ref, p_D=powers.dissipation * p_ref, p_G=powers.growth * p_ref)
end

"""
    oxygen_consumption(powers, par, TC, [units])

O2 consumed per time from scaled `powers`, at temperature correction `TC`.
Returned in `units`, as a volume of gas, an amount or a mass of O2, or ml/h by default.
"""
oxygen_consumption(powers, par, TC, units=u"ml/hr") =
    _oxygen_units(-mass_fluxes(unscaled_powers(powers, par, TC), par).J_O, units)
_oxygen_units(J_O, x::Unitful.Quantity) = _oxygen_units(J_O, Unitful.unit(x))
_oxygen_units(J_O, units::AbstractArray) = _oxygen_units(J_O, first(units))
_oxygen_units(J_O, ::Nothing) = _oxygen_units(J_O, u"ml/hr")
_oxygen_units(J_O, units::Unitful.Units) = _oxygen_units(dimension(units), J_O, units)
_oxygen_units(::typeof(dimension(u"mol/hr")), J_O, units) = uconvert(units, J_O)
_oxygen_units(::typeof(dimension(u"g/hr")), J_O, units) = uconvert(units, J_O * O2_MOLAR_MASS)
# Volumes of gas are converted from moles at the molar gas volume
_oxygen_units(dimension, J_O, units) = uconvert(units, J_O * MOLAR_GAS_VOLUME)
