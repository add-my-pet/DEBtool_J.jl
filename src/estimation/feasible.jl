"""
    infeasible(x, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)

Reasons that parameters `pars` can't predict data `x`, as a tuple of strings.
Most data have none. Add methods for data that can be impossible for some
parameters, e.g. observations at a size the organism never reaches.
"""
infeasible(x, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) = ()
infeasible(xs::Union{Tuple,AbstractArray}, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    _join_reasons(map(x -> infeasible(x, e, o, pars, transition_state), Tuple(xs))...)
infeasible(x::DataContext, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    infeasible(x.val, e, o, pars, transition_state)
# Transitions depend on food level
function infeasible(x::AtFood, e::AbstractEstimator, o::DEBAnimal, pars, transition_state)
    pars_f = merge(pars, (; f=resolve(x.f, pars)))
    infeasible(x.val, e, o, pars_f, compute_transition_state(e, o, pars_f))
end
infeasible(u::Univariate, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    infeasible(u.dependent, u.independent, e, o, pars, transition_state)
infeasible(u::Multivariate, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    _join_reasons(map(d -> infeasible(d, u.independent, e, o, pars, transition_state), u.dependents)...)

infeasible(dependent, independent, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) = ()
infeasible(dependent::Female, independent, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    infeasible(dependent.val, independent, e, o, pars, transition_state)
infeasible(dependent::Male, independent, e::AbstractEstimator, o::DEBAnimal, pars, transition_state) =
    _male_reasons(infeasible(dependent.val, independent, e, o, merge(pars, pars.male), transition_state[Male()]))
# Observations from the state at a size need the organism to reach that size
function infeasible(
    dependent::Union{OxygenConsumption,ReproductionRate,After}, independent::Union{Length,WetWeight},
    e::AbstractEstimator, o::DEBAnimal, pars, transition_state
)
    ultimate = physical_size(independent, transition_state[Female()][Ultimate()].state.l * pars.L_m, pars)
    largest = maximum(independent.val)
    largest > ultimate || return ()
    return ("$(_name(dependent)) at $(_name(independent)) $largest is above the ultimate $(_name(independent)) $ultimate",)
end

# Physical size from structural length, the inverse of `structural_length`
physical_size(::Length, L, pars) = L / pars.del_M
physical_size(::WetWeight, L, pars) = L^3 * WET_WEIGHT_DENSITY * (1 + pars.f * pars.ω)

"""
    unreachable_transitions(transition_state)

Reasons for transitions that are never reached, as a tuple of strings.
"""
unreachable_transitions(transition_state) =
    _join_reasons(map(_unreachable, values(transition_state))...)
_unreachable(t::Dimorphic) = (_unreachable(t.a)..., _male_reasons(_unreachable(t.b))...)
_unreachable(t::Sex) = _unreachable(t.val)
_unreachable(t) = isnan(t.val.τ) ? ("$(_name(t)) is never reached",) : ()

"""
    check_feasible(e::AbstractEstimator, o::DEBAnimal, primary_par, data)

Throw an error listing every reason that the parameters can't predict the data,
before estimating from them.
"""
function check_feasible(e::AbstractEstimator, o::DEBAnimal, primary_par, data)
    pars = all_parameters(o, primary_par)
    transition_state = compute_transition_state(e, o, pars)
    reasons = (
        unreachable_transitions(transition_state)...,
        infeasible(_data_values(data), e, o, pars, transition_state)...,
    )
    isempty(reasons) || throw(ArgumentError("Parameters can't predict the data:\n  " * join(reasons, "\n  ")))
    return nothing
end
_data_values(data::EstimationFields) = filter(!isnothing, Tuple(getfield(data, k) for k in fieldnames(EstimationFields)))

_join_reasons(reasons...) = (Iterators.flatten(reasons)...,)
_male_reasons(reasons) = map(r -> "male " * r, reasons)
_name(x) = lowercase(string(nameof(typeof(x))))
