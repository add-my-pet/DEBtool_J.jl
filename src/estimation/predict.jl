function predict(e::AbstractEstimator, model::DEBAnimal, primary_par, data, temperature, n)
    par = all_parameters(model, primary_par)
    return _predict(compute_transition_state(e, model, par), e, model, par, data, temperature)
end
# Nothing can be predicted when a transition is never reached
_predict(u::Unreachable, e, model, par, data, temperature) = (; predictions=nothing, info=false)
function _predict(transitions::Transitions, e, model, par, data, temperature)
    tr = model.temperatureresponse
    tc = tempcorr(tr, par, temperature)
    # Parameters and transitions for the conditions of each data point
    at(x) = conditions(x, e, model, par, transitions)

    predictions = EstimationFields(
        timesincefertilization = isnothing(data.timesincefertilization) ? nothing : _temp_correct_predictions(x -> x.derived.a, at, tr, par, data.timesincefertilization, tc, development_delay(model, par)),
        timesincebirth = isnothing(data.timesincebirth) ? nothing : _temp_correct_predictions(x -> x.derived.t, at, tr, par, data.timesincebirth, tc, zero(tc / par.k_M)),
        length = isnothing(data.length) ? nothing : map(data.length) do x
            predict_at(at, x) do par_x, trans_x
                predict_length(x, model, par_x, trans_x)
            end
        end,
        wetweight = isnothing(data.wetweight) ? nothing : map(data.wetweight) do x
            predict_at(at, x) do par_x, trans_x
                predict_wetweight(x, model, par_x, trans_x)
            end
        end,
        dryweight = isnothing(data.dryweight) ? nothing : map(data.dryweight) do x
            predict_at(at, x) do par_x, trans_x
                predict_dryweight(x, model, par_x, trans_x)
            end
        end,
        gestation = isnothing(data.gestation) ? nothing : gestation(model, par, transitions[Birth()].τ, tc),
        duration = isnothing(data.duration) ? nothing : map(data.duration) do x
            x = stage_period(x, lifecycle(model))
            predict_at(at, x) do par_x, trans_x
                period_time(x, trans_x, par_x) / data_tempcorr(x, tr, par, tc) + period_delay(x, model, par)
            end
        end,
        # Only calculate reproduction when needed
        reproduction = isnothing(data.reproduction) ? nothing : predict_reproduction(data.reproduction, e, model, par, at, tr, tc),
        variate = if isnothing(data.variate)
            nothing
        else
            map(data.variate) do u
                predict_variate(u, e, model, par, transitions, tc)
            end
        end
    )

    # Transitions never reached at the food level of some data, and sizes never reached, fail
    info = all(_predicted, Flatten.flatten(predictions, Union{Number,AbstractArray,Unreachable}))
    return (; predictions, info)
end
_predicted(x::Number) = isfinite(x)
_predicted(xs::AbstractArray) = all(_predicted, xs)
_predicted(::Unreachable) = false

"""
    predict_at(f, at, x)

Apply `f(par, transitions)` with the parameters and transitions of the conditions
of data point `x`, or return `Unreachable` if its transitions are never reached.
"""
predict_at(f, at, x) = _predict_at(f, at(x)...)
_predict_at(f, par, transitions::Transitions) = f(par, transitions)
_predict_at(f, par, u::Unreachable) = u

# Reproduction rates, each under its own conditions
predict_reproduction(xs::Tuple, e, model, par, at, tr, tc) = map(x -> predict_reproduction(x, e, model, par, at, tr, tc), xs)
predict_reproduction(x, e, model, par, at, tr, tc) =
    predict_at(at, x) do par_x, trans_x
        compute_reproduction_rate(e, model, par_x, trans_x) * data_tempcorr(x, tr, par, tc)
    end

# `offset` is added after temperature correction, e.g. the development delay
function _temp_correct_predictions(fieldgetter::Function, at, tr, par::NamedTuple, pred, tc::Number, offset)
    map(pred) do p
        predict_at(at, p) do _, trans_p
            rebuild(p, offset + fieldgetter(trans_p[p]) / data_tempcorr(p, tr, par, tc))
        end
    end
end

"""
    conditions(x, e, model, par, transitions)

Parameters and transitions for the experimental conditions of data point `x`.
Transitions are recomputed when `x` is at a different food level.
"""
conditions(x, e, model, par, transitions) = (par, transitions)
conditions(x::Union{AbstractEvent,Sex,DataContext,Period,ExperimentalCondition}, e, model, par, transitions) =
    conditions(x.val, e, model, par, transitions)
function conditions(x::AtFood, e, model, par, transitions)
    par_f = merge(par, (; x.f))
    return _conditions(compute_transition_state(e, model, par_f), x.val, e, model, par_f)
end
_conditions(transitions::Transitions, x, e, model, par) = conditions(x, e, model, par, transitions)
_conditions(u::Unreachable, x, e, model, par) = (par, u)
conditions(x::AtFood{<:AbstractForcing}, e, model, par, transitions) =
    throw(ArgumentError("Food that varies over time is only supported for time series"))

"""
    period_time(x, transitions, par)

Time at reference temperature between the transitions of `Period{A,B}` data `x`,
for the sex of `x` if it is wrapped in `Female` or `Male`.
"""
period_time(x::Period{A,B}, trans, par, sex=identity) where {A,B} =
    (scaled_age_at(B, trans, sex) - scaled_age_at(A, trans, sex)) / par.k_M

"""
    stage_period(x, lifecycle)

Convert `Duration{X}` data for a life stage `X`, e.g. `Duration{Instar{2}}`,
to the `Period` between the transitions that start and end the stage.
"""
stage_period(x, lc) = x
stage_period(x::Union{Sex,DataContext}, lc) = rebuild(x, stage_period(x.val, lc))
stage_period(x::Duration{X}, lc) where X = _stage_period(x, values(lc)...)
_stage_period(x::Duration{X}, (start, stage)::Pair{<:Any,<:X}, (stop, next), rest...) where X =
    Period{basetypeof(start),basetypeof(stop)}(x.val)
# The last stage ends with death
_stage_period(x::Duration{X}, (start, stage)::Pair{<:Any,<:X}) where X =
    Period{basetypeof(start),Death}(x.val)
_stage_period(x::Duration, _, next, rest...) = _stage_period(x, next, rest...)
_stage_period(x::Duration{X}, last) where X = throw(ArgumentError("No $X stage in the lifecycle"))

# Periods from fertilization include the delay before development starts,
# which is not temperature corrected
period_delay(x::Period{A}, o, par) where A = delay_since(A, o, par)
period_delay(x::Union{Female,Male}, o, par) = period_delay(x.val, o, par)
delay_since(::Type{<:Fertilization}, o, par) = development_delay(o, par)
delay_since(::Type{<:AbstractTransition}, o, par) = zero(oneunit(par.k_M)^-1)
period_time(x::Female, trans, par) = period_time(x.val, trans, par, Female)
period_time(x::Male, trans, par) = period_time(x.val, trans, par, Male)

# Temperature correction for data point `x`, or the default `tc`
# Shape does not affect dynamics, only the conversion to physical length
conditions(x::WithShapeCoefficient, e, model, par, transitions) =
    conditions(x.val, e, model, merge(par, (; x.del_M)), transitions)

data_tempcorr(x, tr, par, tc) = tc
data_tempcorr(x::Union{AbstractEvent,Sex,DataContext,Period}, tr, par, tc) = data_tempcorr(x.val, tr, par, tc)
data_tempcorr(x::AtTemperature, tr, par, tc) = tempcorr(tr, par, x.t)

function predict_variate(us::Tuple, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    map(us) do u
        predict_variate(u, e, o, pars, transition_state, TC)
    end
end
function predict_variate(u::AtTemperature, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC_main)
    TC_data = tempcorr(temperatureresponse(o), pars, u.t)
    predict_variate(u.val, e, o, pars, transition_state, TC_data)
end
predict_variate(u::WithShapeCoefficient, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(u.val, e, o, merge(pars, (; u.del_M)), transition_state, TC)
"""
    WithoutTransitions()

Passed in place of the transitions when those at hand are not for the parameters,
as for data at another food level. Predictions that use transitions compute them
with [`with_transitions`](@ref), others never do.
"""
struct WithoutTransitions end

"""
    with_transitions(f, transition_state, e, o, pars)

Apply `f` to the transitions, computed from `pars` when passed `WithoutTransitions()`.
Returns `Unreachable` if they are never reached.
"""
with_transitions(f, transitions::Transitions, e, o, pars) = f(transitions)
with_transitions(f, ::WithoutTransitions, e, o, pars) = _with_transitions(f, compute_transition_state(e, o, pars))
_with_transitions(f, transitions::Transitions) = f(transitions)
_with_transitions(f, u::Unreachable) = u

# Transitions depend on food level, so the transitions at the default `f` are not passed on.
# Only predictions that use transitions compute them at the data set `f`
predict_variate(u::AtFood, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(u.val, e, o, merge(pars, (; u.f)), WithoutTransitions(), TC)
# Food that varies over time starts at birth, so the embryo develops at the default `f`
predict_variate(u::AtFood{<:AbstractForcing}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(u.val, e, o, merge(pars, (; u.f)), transition_state, TC)
# Times are shifted to the origin of the independent time variable
predict_variate(u::TimeOffset, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(shift_time(u.val, u.offset), e, o, pars, transition_state, TC)
shift_time(u::Univariate, Δt) = Univariate(shift_time(u.independent, Δt), u.dependent)
shift_time(u::Multivariate, Δt) = Multivariate(shift_time(u.independent, Δt), u.dependents)
shift_time(u::DataContext, Δt) = rebuild(u, shift_time(u.val, Δt))
shift_time(t::Union{Time,TimeSince}, Δt) = rebuild(t, t.val .+ Δt)
predict_variate(u::Univariate, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(u.dependent, u.independent, e, o, pars, transition_state, TC)
function predict_variate(u::Multivariate, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    map(u.dependents) do d
        predict_variate(d, u.independent, e, o, pars, transition_state, TC)
    end
end
function predict_variate(u::Multivariate{<:Temperature}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    TCs = tempcorr(temperatureresponse(o), u.independent.val)
    map(u.dependents) do d
        predict_variate(d, u.independent, e, o, pars, transition_state, TC)
    end
end
# Transitions are computed before the male parameters are merged
predict_variate(dependent::Female, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do trans
        predict_variate(dependent.val, independent, e, o, pars, trans[Female()], TC)
    end
predict_variate(dependent::Male, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do trans
        predict_variate(dependent.val, independent, e, o, merge(pars, pars.male), trans[Male()], TC)
    end
# von Bertalanffy growth from birth at the reference temperature growth rate r_B,
# over the time at reference temperature
predict_variate(dependent::Union{Length,WetWeight}, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_growth(pars.f, dependent, independent, e, o, pars, transition_state, TC)
predict_growth(f::Number, dependent::Length, independent::Time, e, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do trans
        (; k_M, f, g) = pars
        Lw_b = trans[Birth()].derived.L / pars.del_M
        Lw_i = ultimate_state(o, pars, trans[Female()]).l * pars.L_m / pars.del_M
        r_B = k_M / 3 / (oneunit(f) + f / g)
        map(t -> Lw_i - (Lw_i - Lw_b) * exp(-r_B * corrected_time(TC, zero(t), t)), independent.val)
    end
# Structural length from a physical length or wet weight
structural_length(::Length, Lw, pars) = Lw * pars.del_M
structural_length(::WetWeight, Ww, pars) = cbrt(Ww / WET_WEIGHT_DENSITY / (1 + pars.f * pars.ω))

predict_variate(dependent::OxygenConsumption, independent::Union{Length,WetWeight}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        map(independent.val) do x
            L = structural_length(independent, x, pars)
            at_length(e, o, pars, trans, L / pars.L_m) do powers
                oxygen_consumption(powers, pars, TC, inner_val(dependent))
            end
        end
    end
# Reproduction rate at a body size, zero before the stage reproduces
predict_variate(dependent::ReproductionRate, independent::Union{Length,WetWeight}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do transitions
        (; κ_R, L_m) = pars
        trans = transitions[Female()]
        UE0 = offspring_cost(first_stage(lifecycle(o)), pars, trans)
        map(independent.val) do x
            L = structural_length(independent, x, pars)
            at_length(powers -> TC * κ_R * powers.buffer * L_m^2 / UE0, e, o, pars, trans, L / L_m)
        end
    end
predict_growth(f::Number, dependent::WetWeight, independent::Time, e, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do trans
        (; f, k_M, L_m, v, ω) = pars
        L_b = trans[Birth()].derived.L # cm, length at birth, ultimate
        L_i = ultimate_state(o, pars, trans[Female()]).l * L_m
        # time-weight
        # f = f_tW TODO: how to allow a specific f for variate data
        ir_B = 3 / k_M + 3 * f * L_m / v # d, 1/von Bert growth rate
        map(t -> wet_weight(L_i - (L_i - L_b) * exp(-corrected_time(TC, zero(t), t) / ir_B), f, ω), independent.val)
    end
# Food that varies over time since birth needs the stage ODEs
predict_growth(food::AbstractForcing, dependent, independent::Time, e, o::DEBAnimal, pars, transition_state, TC) =
    predict_since(food, dependent, TimeSince{Birth}(independent.val), e, o, pars, transition_state, TC)

# Sizes of each sex, males with their own parameters
predict_length(x::Female, o::DEBAnimal, par, transitions) = predict_length(x.val, o, par, transitions[Female()])
predict_length(x::Male, o::DEBAnimal, par, transitions) = predict_length(x.val, o, merge(par, par.male), transitions[Male()])
predict_wetweight(x::Female, o::DEBAnimal, par, transitions) = predict_wetweight(x.val, o, par, transitions[Female()])
predict_wetweight(x::Male, o::DEBAnimal, par, transitions) = predict_wetweight(x.val, o, merge(par, par.male), transitions[Male()])
predict_dryweight(x::Female, o::DEBAnimal, par, transitions) = predict_dryweight(x.val, o, par, transitions[Female()])
predict_dryweight(x::Male, o::DEBAnimal, par, transitions) = predict_dryweight(x.val, o, merge(par, par.male), transitions[Male()])

predict_wetweight(x, o::DEBAnimal, par, transitions) = transitions[x].derived.Ww
# Data without a sex are female
predict_wetweight(::Ultimate, o::DEBAnimal, par, transitions) =
    wet_weight(last_stage(lifecycle(o)), ultimate_state(o, par, transitions[Female()]), par)
# Initial wet weight of an egg or foetus is its reserve, as in AmP
function predict_wetweight(::Fertilization, o::DEBAnimal, par, transitions)
    UE0 = offspring_cost(first_stage(lifecycle(o)), par, transitions)
    return initial_wet_weight(UE0, par)
end
# Reserve dry mass as a volume at the reserve density d_E, at the wet weight density
initial_wet_weight(UE0, par) = WET_WEIGHT_DENSITY * UE0 * par.p_Am * par.w_E / par.mu_E / par.d_E

predict_length(x, o::DEBAnimal, par, transitions) = transitions[x].derived.L / par.del_M
predict_length(::Ultimate, o::DEBAnimal, par, transitions) =
    ultimate_state(o, par, transitions[Female()]).l * par.L_m / par.del_M
# Egg size from its volume, the reserve dry mass at the reserve density d_E
predict_length(x::Fertilization, o::DEBAnimal, par, transitions) =
    cbrt(predict_wetweight(x, o, par, transitions) / WET_WEIGHT_DENSITY) / par.del_M

# Length-weight relationship, with reserve at density f
function predict_variate(dependent::WetWeight, independent::Length, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; f, ω, del_M) = pars
    return map(Lw -> wet_weight(Lw * del_M, f, ω), independent.val)
end

# Reproduction buffer accumulated over time at ultimate size,
# relative to the energy in reserve and structure
predict_variate(dependent::GonadoSomaticIndex, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do trans
        (; κ, g, k_M, y_V_E) = pars
        state = ultimate_state(o, pars, trans[Female()])
        powers = scaled_powers(last_stage(lifecycle(o)), state, pars)
        body = state.l^3 * (reserve_density(Scaled(), state, g) + κ * g * y_V_E)
        map(t -> TC * t * k_M * g * powers.reproduction / body, independent.val)
    end

# Dry weight is wet weight volume at the structure density d_V, as in AmP
predict_variate(dependent::DryWeight, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(WetWeight(dependent.val), independent, e, o, pars, transition_state, TC) .* (pars.d_V / WET_WEIGHT_DENSITY)
# An observed wet weight, e.g. to predict dry weight from wet weight
predict_variate(dependent::WetWeight, independent::WetWeight, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    independent.val
predict_dryweight(x, o::DEBAnimal, par, transitions) = predict_wetweight(x, o, par, transitions) * (par.d_V / WET_WEIGHT_DENSITY)
# The egg is all reserve, so its dry weight is the reserve dry mass
predict_dryweight(x::Fertilization, o::DEBAnimal, par, transitions) = predict_wetweight(x, o, par, transitions) * (par.d_E / WET_WEIGHT_DENSITY)

# Cumulative reproduction over time since birth, at temperature correction TC
predict_variate(dependent::CumulativeReproduction, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        τ_b = trans[Birth()].τ
        map(t -> cumulative_reproduction(e, o, pars, trans, τ_b + corrected_time(TC, zero(t), t) * pars.k_M), independent.val)
    end
predict_variate(dependent::CumulativeReproduction, independent::TimeSince{Birth}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(dependent, Time(independent.val), e, o, pars, transition_state, TC)
# Cumulative reproduction at a transition, e.g. lifetime reproduction at Death
predict_variate(u::AbstractTransition{<:CumulativeReproduction}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        cumulative_reproduction(e, o, pars, trans, trans[u].τ)
    end

# Observations since any transition, from the stage ODEs
predict_variate(dependent::Union{Length,WetWeight,OxygenConsumption}, independent::TimeSince, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_since(pars.f, dependent, independent, e, o, pars, transition_state, TC)
# At constant food
predict_since(f::Number, dependent, independent::TimeSince{X}, e, o::DEBAnimal, pars, transition_state, TC) where X =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        τ_X = scaled_age_at(X, trans)
        # Age includes the delay before development starts
        delay = delay_since(X, o, pars)
        map(independent.val) do t
            condition = TimeThreshold(τ_X + corrected_time(TC, delay, t) * pars.k_M)
            at_scaled_state((stage, state, τ) -> observed(dependent, stage, state, pars, tempcorr_at(TC, t)), e, o, pars, trans, condition)
        end
    end
# Food that varies over the time since transition `X`, solved once along the trajectory
predict_since(food::AbstractForcing, dependent, independent::TimeSince{X}, e, o::DEBAnimal, pars, transition_state, TC::Number) where X =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        τ_X = scaled_age_at(X, trans)
        rate = pars.k_M * TC
        τs = map(t -> τ_X + ustrip(NoUnits, rate * (t - delay_since(X, o, pars))), independent.val)
        food_τ = SinceScaledAge(food, τ_X, rate)
        observe_after((stage, state) -> observed(dependent, stage, state, pars, TC), e, X, o, pars, trans, food_τ, τs)
    end
predict_since(food::AbstractForcing, dependent, independent::TimeSince, e, o::DEBAnimal, pars, transition_state, TC) =
    throw(ArgumentError("Food and temperature that both vary over time are not supported"))
# Growth over an interval from an observed size, starting at the age the size is reached
predict_variate(dependent::After{<:Any,<:Union{Length,WetWeight}}, independent::Union{Length,WetWeight}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    with_transitions(transition_state, e, o, pars) do transitions
        trans = transitions[Female()]
        map(independent.val, _per_observation(dependent.interval, independent.val)) do x, Δt
            l = structural_length(independent, x, pars) / pars.L_m
            τ = at_scaled_state((stage, state, τ) -> τ, e, o, pars, trans, LengthThreshold(l))
            _observe_after_interval(τ, Δt, dependent, e, o, pars, trans, TC)
        end
    end
function _observe_after_interval(τ::Number, Δt, dependent, e, o, pars, trans, TC)
    condition = TimeThreshold(τ + Δt * TC * pars.k_M)
    return at_scaled_state((stage, state, τ) -> observed(dependent.val, state, pars), e, o, pars, trans, condition)
end
# A size never reached has no growth after it
_observe_after_interval(u::Unreachable, Δt, dependent, e, o, pars, trans, TC) = u
_per_observation(x::AbstractArray, vals) = x
_per_observation(x, vals) = map(_ -> x, vals)
# Change in the independent quantity
predict_variate(dependent::Change, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    _change.(predict_variate(dependent.val, independent, e, o, pars, transition_state, TC), independent.val)
_change(predicted, x) = predicted - x
_change(u::Unreachable, x) = u

scaled_age_at(::Type{<:Fertilization}, trans, sex=identity) = 0.0
scaled_age_at(::Type{X}, trans, sex=identity) where X = trans[sex(X())].τ

# Physical observations of a scaled state
observed(::Length, state, pars) = state.l * pars.L_m / pars.del_M
observed(::WetWeight, state, pars) =
    wet_weight(state.l * pars.L_m, reserve_density(Scaled(), state, pars.g), pars.ω)
# Observations that depend on the stage or temperature
observed(x, stage, state, pars, TC) = observed(x, state, pars)
observed(x::OxygenConsumption, stage, state, pars, TC) =
    oxygen_consumption(scaled_powers(stage, state, pars), pars, TC, inner_val(x))

# Periods between transitions measured at a series of temperatures
function predict_variate(dependent::Period, independent::Temperature, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    t = period_time(dependent, transition_state, pars)
    delay = period_delay(dependent, o, pars)
    return map(T -> t / tempcorr(temperatureresponse(o), pars, T) + delay, independent.val)
end
# Stage durations are periods between the transitions around the stage
predict_variate(dependent::Duration, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(stage_period(dependent, lifecycle(o)), independent, e, o, pars, transition_state, TC)
