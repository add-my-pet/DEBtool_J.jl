"""
    simulate(s::Simulator mbe::MetabolismBehaviorEnvironment)

Simulates lifecycle trajectory, returning a [`DEBSolution`](@ref).

# Arguments

- `mbe`: a `ModelBehaviorEnvironment` object

# Keywords

- `solver` OrdinaryDiffEq solver, `Tsit5()` by default. 
- `abstol` absolute tolerance, 1e-9 by default 
- `reltol` relative tolerance, 1e-9 by default 
- `tspan` timespan tuple, taken from the range of environment data by default.

was get_indDyn_mod in amptool
"""
function simulate(s::Simulator, mbe::MetabolismBehaviorEnvironment)
    (; metabolism, behavior, environment, par) = mbe
    # Remove any ModelParameters Model or Param wrappers, add compound parameters
    par = all_parameters(metabolism, stripparams(par))
    foreach(c -> check_parameters(c, par),
        (reproduction(metabolism), food_model(metabolism), stomach(metabolism), starvation(metabolism)))
    mbe = MetabolismBehaviorEnvironment(metabolism, behavior, environment, par)
    lc = lifecycle(metabolism)
    # Each stage ends with the transition that starts the next, the last at death
    ends = (Base.tail(values(transitions(lc)))..., Death())
    return _simulate_life(s, mbe, lc, ends, initialise_state(s, mbe))
end
function _simulate_life(s, mbe, lc, ends, state)
    start = rebuild(first(values(transitions(lc))), stage_start(Unscaled(), state.metabolism, first(s.tspan)))
    stages = values(lifestages(lc))
    (; sols, reconstructor) = simulate(s, Unscaled(), mbe, Transitions((start,)), state, first(s.tspan), map(Pair, stages, ends))
    return DEBSolution(stages, ends, sols, reconstructor, mbe)
end

"""
    DEBSolution

The result of [`simulate`](@ref): one ODE solution per life stage, with what is
needed to put units back on the state.

The ODEs are solved without units. Calling the solution returns states as nested
`NamedTuple`s with units, built from the same template as the initial state:

```julia
result = simulate(Simulator(; tspan=(0.0, 3000.0)), mbe)
result(100.0)                   # (; metabolism=(; E, L, E_H, E_R, s_M, q, h_A, S), behavior, environment)
result(100.0u"d").metabolism.L  # times may also have units
result(0.0:1.0:3000.0)          # a `Vector` of states
```

# Functions

- [`times`](@ref)`(result)`: the times chosen by the solver, with units.
- [`states`](@ref)`(result)`: the states at those times, with units.
- [`stage_at`](@ref)`(result, t)`: the life stage at time `t`.
- [`transition_times`](@ref)`(result)`: the transitions reached, with their times.
- [`time_of_death`](@ref)`(result)`: when survival fell to 0.5, or `nothing`.

# Fields

- `stages`: the life stages of the life cycle, in order.
- `ends`: the transition that ends each stage, the last at `Death`.
- `solutions`: an OrdinaryDiffEq.jl solution for each stage reached, in order.
- `reconstructor`: a `StateReconstructor` holding the unitful state template.
- `mbe`: the `MetabolismBehaviorEnvironment`, with all compound parameters.
"""
struct DEBSolution{ST<:Tuple,EN<:Tuple,SS<:Tuple,R<:StateReconstructor,M}
    stages::ST
    ends::EN
    solutions::SS
    reconstructor::R
    mbe::M
end

time_units(result::DEBSolution) = result.reconstructor.time_units
_strip_time(result::DEBSolution, t::Number) = t
_strip_time(result::DEBSolution, t::Unitful.Time) = ustrip(time_units(result), t)

# The index of the stage at time `t`: the first stage that ends at or after `t`.
# At a transition, this is the stage that the transition ends.
function _stage_index(result::DEBSolution, t)
    i = findfirst(sol -> t <= last(sol.t), result.solutions)
    if isnothing(i) || t < first(first(result.solutions).t)
        death = time_of_death(result)
        message = isnothing(death) ? "outside the simulated time span" :
            "outside the simulated time span: the animal died at $death"
        throw(DomainError(t, message))
    end
    return i
end

(result::DEBSolution)(t::Number) = _state_at(result, _strip_time(result, t))
(result::DEBSolution)(ts::AbstractArray) = map(result, ts)
function _state_at(result::DEBSolution, t)
    sol = result.solutions[_stage_index(result, t)]
    return to_obj(result.reconstructor, sol(t))
end

"""
    stage_at(result::DEBSolution, t)

The life stage at time `t`.
"""
stage_at(result::DEBSolution, t) = result.stages[_stage_index(result, _strip_time(result, t))]

"""
    times(result::DEBSolution)

The times chosen by the solver, with units, for all stages in order.
Times at transitions appear twice: at the end of one stage and the start of the next.
"""
times(result::DEBSolution) = reduce(vcat, map(sol -> sol.t, collect(result.solutions))) .* time_units(result)

"""
    states(result::DEBSolution)

The states at [`times`](@ref)`(result)`, with units.
"""
states(result::DEBSolution) =
    reduce(vcat, map(sol -> map(u -> to_obj(result.reconstructor, u), sol.u), collect(result.solutions)))

"""
    transition_times(result::DEBSolution)

The transitions reached during the simulation, as `transition => time` pairs.
"""
function transition_times(result::DEBSolution)
    reached = filter(collect(zip(result.ends, result.solutions))) do (_, sol)
        sol.retcode == SciMLBase.ReturnCode.Terminated
    end
    return [_ending(result, tr, sol) => last(sol.t) * time_units(result) for (tr, sol) in reached]
end
# Death may end any stage
_ending(result, tr, sol) = is_dead(Unscaled(), to_obj(result.reconstructor, last(sol.u)).metabolism) ? Death() : tr

"""
    time_of_death(result::DEBSolution)

The time at which survival fell to 0.5, the median life span, ending the simulation,
or `nothing` if the organism outlived the time span.
"""
function time_of_death(result::DEBSolution)
    i = findfirst(((tr, _),) -> tr isa Death, transition_times(result))
    return isnothing(i) ? nothing : last(transition_times(result)[i])
end

function Base.show(io::IO, ::MIME"text/plain", result::DEBSolution)
    ts = times(result)
    println(io, "DEBSolution from ", first(ts), " to ", last(ts))
    for (i, stage) in enumerate(result.stages)
        print(io, "  ", nameof(typeof(stage)), " (", nameof(typeof(morph(stage))), "): ")
        if i > length(result.solutions)
            println(io, "not reached")
        else
            sol = result.solutions[i]
            println(io, first(sol.t) * time_units(result), " to ", last(sol.t) * time_units(result))
        end
    end
end
# An egg that never reaches birth is not simulated
_simulate_life(s, mbe, lc, ends, u::Unreachable) = u

# Solve each stage from `state` at time `t`, until the transition that ends it.
# `trans` holds the transitions so far, the last starts the first of `stages`.
# `callback` adds stop conditions, `kw` passes to `solve`.
function simulate(s::Simulator, scaling::AbstractScaling, mbe, trans::Transitions, state, t, stages::Tuple; callback=CallbackSet(), kw...)
    sr = StateReconstructor((state, stage, t) -> rates(scaling, state, stage, t), state, time_units(scaling))
    (; sols, transition) = _simulate_stages(s, scaling, sr, mbe, t, state, trans, (), stages...; callback, kw...)
    # The metabolism state at each saved time of each stage
    states = map(sol -> map(u -> to_obj(sr, u).metabolism, sol.u), sols)
    return (; sols, states, transition, reconstructor=sr)
end
time_units(::Scaled) = nothing
time_units(::Unscaled) = u"d"

# The last transition reached ends the simulation
_simulate_stages(s, scaling, sr, mbe, t, start, trans, sols; kw...) = (; sols, transition=last(values(trans)))
function _simulate_stages(s, scaling, sr, mbe, t, start, trans, sols, (stage, transition), rest...; callback, kw...)
    (; solver, abstol, reltol, tspan) = s
    (; par) = mbe
    # Simulate the female
    transition = _female(transition)
    state = merge(start, (; metabolism=stage_entry(scaling, stage, start.metabolism, par)))
    ends = event_callback(scaling, stage, transition, mbe, trans, stage_start(scaling, start.metabolism, t), state)
    # The stage defines the rates, the transition ends the stage
    problem = ODEProblem{false}(sr, SVector(Flatten.flatten(state, AbstractFloat)), (t, last(tspan)), rebuild(stage, ode_parameters(scaling, mbe)))
    sol = solve(problem, solver; callback=CallbackSet(ends, callback), abstol, reltol, kw..., save_end=true)
    stop = to_obj(sr, last(sol.u))
    val = stage_start(scaling, stop.metabolism, last(sol.t))
    next = is_dead(scaling, stop.metabolism) ? Death(val) : _reached(sol.retcode, stage, transition, val)
    return _simulate_next(next, s, scaling, sr, mbe, last(sol.t), stop, trans, (sols..., sol), rest...; callback, kw...)
end
# Only the transition callback terminates normally, any other stop means the transition is never reached
_reached(retcode, stage, transition, val) =
    retcode == SciMLBase.ReturnCode.Terminated ? rebuild(transition, val) : Unreachable(stage, transition)
_simulate_next(next, s, scaling, sr, mbe, t, start, trans, sols, rest...; kw...) =
    _simulate_stages(s, scaling, sr, mbe, t, start, Transitions((values(trans)..., next)), sols, rest...; kw...)
# Nothing after an unreachable transition or death is solved
_simulate_next(u::Unreachable, s, scaling, sr, mbe, t, start, trans, sols, rest...; kw...) = (; sols, transition=u)
_simulate_next(d::Death, s, scaling, sr, mbe, t, start, trans, sols, rest...; kw...) = (; sols, transition=d)
# The ODE sees only the environment, behavior and the parameters of the rates, not the animal,
# so each stage compiles once for all species
# Estimation simulates at scaled food, without feeding components or offspring
ode_parameters(s::Scaled, mbe) =
    (; mbe.behavior, mbe.environment, components=RateComponents(), par=rate_parameters(s, mbe.par))
function ode_parameters(s::Unscaled, mbe)
    components = RateComponents(mbe.metabolism)
    return (; mbe.behavior, mbe.environment, aging_start=aging_start(lifecycle(mbe.metabolism)), components,
        par=merge(rate_parameters(s, mbe.par), component_parameters(components, mbe.par)))
end
rate_parameters(::Scaled, par) = (; par.g, par.k, par.l_T, s_F=foetal_supply(par))
rate_parameters(::Unscaled, par) =
    (; par.p_Am, par.v, par.p_M, par.k_J, par.κ, par.κ_G, par.E_G, par.E_m, par.g, par.L_m, par.h_a, par.s_G, s_F=foetal_supply(par))
# The stage is the ODE parameter. It holds no dual numbers, so SciMLBase need not search its type for them.
SciMLBase.anyeltypedual(::AbstractLifeStage, ::Type{Val{counter}}) where counter = Any

# At constant food a stage that stops changing is at equilibrium, and never ends
steady_callback() = DiscreteCallback((u, t, i) -> _steady(u, SciMLBase.get_du(i)),
    i -> terminate!(i, SciMLBase.ReturnCode.Stalled); save_positions=(false, false))
# The start of a stage, as read by `end_condition`
stage_start(::Scaled, state, τ) = (; state, τ)
stage_start(::Unscaled, state, t) = (; state, t)

