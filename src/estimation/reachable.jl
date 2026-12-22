"""
    check_reachable(e::AbstractEstimator, o::DEBAnimal, primary_par, data)

Throw an error if the organism never reaches a transition or size that the data need,
before estimating from parameters `primary_par`.
"""
function check_reachable(e::AbstractEstimator, o::DEBAnimal, primary_par, data::EstimationFields)
    pars = all_parameters(o, primary_par)
    transition_state = compute_transition_state(e, o, pars)
    for k in fieldnames(EstimationFields)
        check_reachable(getfield(data, k), Female(), e, o, pars, transition_state)
    end
    return nothing
end
# Values without data kind, e.g. pseudo data, need nothing
check_reachable(x, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) = nothing
check_reachable(xs::Union{Tuple,NamedTuple,AbstractArray}, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    foreach(x -> check_reachable(x, sex, e, o, pars, transition_state), xs)
# Data in general need the whole life cycle of their sex
check_reachable(x::Data, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    foreach(t -> check_reached(t, sex), values(transition_state[sex]))
# Data at a transition need only that transition
check_reachable(x::AbstractTransition, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reached(x, transition_state[sex][x], sex)
check_reachable(x::Fertilization, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) = nothing
# Data at the ultimate state need the start of the last stage
check_reachable(x::Ultimate, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reached(last_stage_start(transition_state[sex]), sex)
check_reachable(x::DataContext, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, pars, transition_state)
# Transitions depend on food level
function check_reachable(x::AtFood, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    pars_f = merge(pars, (; x.f))
    check_reachable(x.val, sex, e, o, pars_f, compute_transition_state(e, o, pars_f))
end
check_reachable(x::WithShapeCoefficient, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, merge(pars, (; x.del_M)), transition_state)
# Food that varies over time starts at birth, the transitions are at the default `f`
check_reachable(x::AtFood{<:AbstractForcing}, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, pars, transition_state)
check_reachable(x::Female, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, Female(), e, o, pars, transition_state)
check_reachable(x::Male, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, Male(), e, o, merge(pars, pars.male), transition_state)
function check_reachable(u::Univariate, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    check_reachable(u.dependent, sex, e, o, pars, transition_state)
    check_size(u.dependent, u.independent, sex, o, pars, transition_state)
end
function check_reachable(u::Multivariate, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    check_reachable(u.dependents, sex, e, o, pars, transition_state)
    foreach(d -> check_size(d, u.independent, sex, o, pars, transition_state), u.dependents)
end

check_reached(transition, sex) = check_reached(transition, transition.val, sex)
check_reached(transition, state, sex) = isnan(state.τ) &&
    throw(ArgumentError("The $(_sex_name(sex))$(nameof(typeof(transition))) transition is never reached at the starting parameters"))
_sex_name(::Female) = ""
_sex_name(::Male) = "male "

# Observations from the state at a size need the organism to reach that size
check_size(dependent, independent, sex, o, pars, transition_state) = nothing
check_size(dependent::Female, independent, sex, o, pars, transition_state) =
    check_size(dependent.val, independent, Female(), o, pars, transition_state)
check_size(dependent::Male, independent, sex, o, pars, transition_state) =
    check_size(dependent.val, independent, Male(), o, merge(pars, pars.male), transition_state)
function check_size(
    dependent::Union{OxygenConsumption,ReproductionRate,After}, independent::Union{Length,WetWeight},
    sex, o::DEBAnimal, pars, transition_state
)
    ultimate = physical_size(independent, ultimate_state(o, pars, transition_state[sex]).l * pars.L_m, pars)
    largest = maximum(independent.val)
    largest > ultimate && throw(ArgumentError(
        "$(_sex_name(sex))$(nameof(typeof(dependent))) data at $(nameof(typeof(independent))) $largest is above the ultimate $ultimate at the starting parameters"
    ))
    return nothing
end

# Physical size from structural length, the inverse of `structural_length`
physical_size(::Length, L, pars) = L / pars.del_M
physical_size(::WetWeight, L, pars) = L^3 * WET_WEIGHT_DENSITY * (1 + pars.f * pars.ω)
