"""
    check_reachable(e::AbstractEstimator, o::DEBAnimal, primary_par, data)

Throw an error if the organism never reaches a transition or size that the data need,
before estimating from parameters `primary_par`. Transitions that are never reached,
at the default food level or that of any data, throw [`Unreachable`](@ref).
"""
function check_reachable(e::AbstractEstimator, o::DEBAnimal, primary_par, data::EstimationFields)
    pars = all_parameters(o, primary_par)
    transition_state = ensure_reached(compute_transition_state(e, o, pars))
    for k in fieldnames(EstimationFields)
        check_reachable(getfield(data, k), Female(), e, o, pars, transition_state)
    end
    return nothing
end
ensure_reached(transitions::Transitions) = transitions
ensure_reached(u::Unreachable) = throw(u)

# Values without conditions or sizes to check
check_reachable(x, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) = nothing
check_reachable(xs::Union{Tuple,NamedTuple,AbstractArray}, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    foreach(x -> check_reachable(x, sex, e, o, pars, transition_state), xs)
check_reachable(x::Union{AbstractEvent,DataContext}, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, pars, transition_state)
# Transitions depend on food level, they are only computed at the data set `f` by checks that use them
check_reachable(x::AtFood, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, merge(pars, (; x.f)), WithoutTransitions())
check_reachable(x::WithShapeCoefficient, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, merge(pars, (; x.del_M)), transition_state)
# Food that varies over time starts at birth, the transitions are at the default `f`
check_reachable(x::AtFood{<:AbstractForcing}, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, sex, e, o, pars, transition_state)
# Transitions are computed before the male parameters are merged
check_reachable(x::Female, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, Female(), e, o, pars, _reached_transitions(transition_state, e, o, pars))
check_reachable(x::Male, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    check_reachable(x.val, Male(), e, o, merge(pars, pars.male), _reached_transitions(transition_state, e, o, pars))
function check_reachable(u::Univariate, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    check_reachable(u.dependent, sex, e, o, pars, transition_state)
    check_size(u.dependent, u.independent, sex, e, o, pars, transition_state)
end
function check_reachable(u::Multivariate, sex, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    check_reachable(u.dependents, sex, e, o, pars, transition_state)
    foreach(d -> check_size(d, u.independent, sex, e, o, pars, transition_state), u.dependents)
end
_reached_transitions(transition_state, e, o, pars) = ensure_reached(with_transitions(identity, transition_state, e, o, pars))

_sex_name(::Female) = ""
_sex_name(::Male) = "male "

# Observations from the state at a size need the organism to reach that size
check_size(dependent, independent, sex, e, o, pars, transition_state) = nothing
check_size(dependent::Female, independent, sex, e, o, pars, transition_state) =
    check_size(dependent.val, independent, Female(), e, o, pars, _reached_transitions(transition_state, e, o, pars))
check_size(dependent::Male, independent, sex, e, o, pars, transition_state) =
    check_size(dependent.val, independent, Male(), e, o, merge(pars, pars.male), _reached_transitions(transition_state, e, o, pars))
function check_size(
    dependent::Union{OxygenConsumption,ReproductionRate,After}, independent::Union{Length,WetWeight},
    sex, e, o::DEBAnimal, pars, transition_state
)
    transitions = _reached_transitions(transition_state, e, o, pars)
    ultimate = physical_size(independent, ultimate_state(o, pars, transitions[sex]).l * pars.L_m, pars)
    largest = maximum(independent.val)
    largest > ultimate && throw(ArgumentError(
        "$(_sex_name(sex))$(nameof(typeof(dependent))) data at $(nameof(typeof(independent))) $largest is above the ultimate $ultimate at the starting parameters"
    ))
    return nothing
end

# Physical size from structural length, the inverse of `structural_length`
physical_size(::Length, L, pars) = L / pars.del_M
physical_size(::WetWeight, L, pars) = L^3 * WET_WEIGHT_DENSITY * (1 + pars.f * pars.ω)
