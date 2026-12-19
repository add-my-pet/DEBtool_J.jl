function predict(e::AbstractEstimator, model::DEBAnimal, primary_par, data, temperature, n)
    par = all_parameters(model, primary_par)
    transitions = compute_transition_state(e, model, par)
    tr = model.temperatureresponse
    tc = tempcorr(tr, par, temperature)

    predictions = EstimationFields(
        timesincefertilisation = isnothing(data.timesincefertilisation) ? nothing : _temp_correct_predictions(x -> x.derived.a, tr, par, transitions, data.timesincefertilisation, tc, development_delay(model, par)),
        timesincebirth = isnothing(data.timesincebirth) ? nothing : _temp_correct_predictions(x -> x.derived.t, tr, par, transitions, data.timesincebirth, tc, zero(tc / par.k_M)),
        length = isnothing(data.length) ? nothing : map(x -> transitions[x].derived.L / par.del_M, data.length),
        wetweight = isnothing(data.wetweight) ? nothing : map(x -> predict_wetweight(x, model, par, transitions), data.wetweight),
        gestation = isnothing(data.gestation) ? nothing : gestation(model, par, transitions[Birth()].τ, tc),
        # Only calculate reproduction when needed
        reproduction = if isnothing(data.reproduction)
            nothing
        else
            R = compute_reproduction_rate(e, model, par, transitions)
            r_at_t = Flatten.flatten(data.reproduction, AtTemperature)
            RT = if isempty(r_at_t)
                R * tc
            else
                tc_R = tempcorr(tr, par, only(r_at_t).t)
                R * tc_R
            end
        end,
        variate = if isnothing(data.variate)
            nothing
        else
            map(data.variate) do u
                predict_variate(u, e, model, par, transitions, tc)
            end
        end
    )

    # Unreachable transitions give NaN predictions
    info = all(isfinite, Flatten.flatten(predictions, Number))
    return (; predictions, info)
end

# `offset` is added after temperature correction, e.g. the development delay
function _temp_correct_predictions(fieldgetter::Function, tr, par::NamedTuple, ls::Transitions, pred, tc::Number, offset)
    map(pred) do p
        if p isa AbstractTransition{<:AtTemperature}
            rebuild(p, offset + fieldgetter(ls[p]) / tempcorr(tr, par, p.val.t))
        else
            rebuild(p, offset + fieldgetter(ls[p]) / tc)
        end
    end
end

function predict_variate(us::Tuple, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    map(us) do u
        predict_variate(u, e, o, pars, transition_state, TC)
    end
end
function predict_variate(u::AtTemperature, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC_main)
    TC_data = tempcorr(temperatureresponse(o), pars, u.t)
    predict_variate(u.val, e, o, pars, transition_state, TC_data)
end
# Transitions depend on food level, so they are recomputed at the data set `f`
function predict_variate(u::AtFood, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    pars_f = merge(pars, (; f=resolve(u.f, pars)))
    transition_state_f = compute_transition_state(e, o, pars_f)
    predict_variate(u.val, e, o, pars_f, transition_state_f, TC)
end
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
predict_variate(dependent::Female, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(dependent.val, independent, e, o, pars, transition_state[Female()], TC)
predict_variate(dependent::Male, independent::Data, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC) =
    predict_variate(dependent.val, independent, e, o, merge(pars, pars.male), transition_state[Male()], TC)
function predict_variate(dependent::Length, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; k_M, f, g) = pars
    Lw_b = transition_state[Birth()].derived.L / pars.del_M
    Lw_i = transition_state[Ultimate()].derived.L / pars.del_M
    # TODO explain these equations
    rT_B = TC * k_M / 3 / (oneunit(f) + f / g)
    Lw = Lw_i .- (Lw_i .- Lw_b) .* exp.(-rT_B .* independent.val)
    return Lw
end
# Wet weight is volume times an implicit density of 1 g/cm^3, as in AmP
const WET_WEIGHT_DENSITY = 1.0u"g/cm^3"

function predict_variate(dependent::OxygenConsumption, independent::WetWeight, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; f, ω, L_m) = pars
    trans = transition_state[Female()]
    map(independent.val) do Ww
        L = cbrt(Ww / WET_WEIGHT_DENSITY / (1 + f * ω)) # cm, structural length
        powers = scaled_powers_at_length(o, pars, trans, L / L_m)
        oxygen_consumption(powers, pars, TC)
    end
end
function predict_variate(dependent::WetWeight, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; f, k_M, L_m, v, ω) = pars
    L_b = transition_state[Birth()].derived.L # cm, length at birth, ultimate
    L_i = transition_state[Ultimate()].derived.L
    # time-weight
    # f = f_tW TODO: how to allow a specific f for variate data
    ir_B = 3 / k_M + 3 * f * L_m / v
    rT_B = TC / ir_B     # d, 1/von Bert growth rate
    Ww = (L_i .- (L_i .- L_b) .* exp.(-rT_B .* independent.val)) .^ 3 .* (oneunit(f) + f * ω) # g, wet weight
    return Ww
end

predict_wetweight(x, o::DEBAnimal, par, transitions) = transitions[x].derived.Ww
# Initial wet weight of an egg or foetus is its reserve, as in AmP
function predict_wetweight(::Fertilisation, o::DEBAnimal, par, transitions)
    (; UE0) = initial_scaled_reserve(first_stage(lifecycle(o)), par, transitions[Birth()].state.l)
    return initial_wet_weight(UE0, par)
end
# Reserve dry mass, as volume at the reserve density d_E
initial_wet_weight(UE0, par) = UE0 * par.p_Am * par.w_E / par.mu_E / par.d_E

# Length-weight relationship, with reserve at density f
function predict_variate(dependent::WetWeight, independent::Length, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; f, ω, del_M) = pars
    return map(Lw -> wet_weight(Lw * del_M, f, ω), independent.val)
end

# Reproduction buffer accumulated over time at ultimate size,
# relative to the energy in reserve and structure
function predict_variate(dependent::GonadoSomaticIndex, independent::Time, e::AbstractEstimator, o::DEBAnimal, pars, transition_state, TC)
    (; κ, g, k_M, y_V_E) = pars
    (; state) = transition_state[Female()][Ultimate()]
    powers = scaled_powers(stage_before(lifecycle(o), Ultimate()), state, pars)
    body = state.l^3 * (scaled_reserve_density(state, g) + κ * g * y_V_E)
    return map(t -> TC * t * k_M * g * powers.reproduction / body, independent.val)
end
