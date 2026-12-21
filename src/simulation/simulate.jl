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
    mbe = MetabolismBehaviorEnvironment(metabolism, behavior, environment, par)
    lc = lifecycle(metabolism)
    # Each stage ends with the transition that starts the next, the last at death
    ends = (Base.tail(values(transitions(lc)))..., Death())
    return _simulate_life(s, mbe, lc, ends, initialise_state(s, mbe))
end
function _simulate_life(s, mbe, lc, ends, state)
    start = rebuild(first(values(transitions(lc))), stage_start(Unscaled(), state.metabolism, first(s.tspan)))
    stages = values(lifestages(lc))
    (; sols, states, reconstructor) = simulate(s, Unscaled(), mbe, Transitions((start,)), state, first(s.tspan), map(Pair, stages, ends))
    return DEBSolution(_stage_solutions(stages, ends, sols, states, reconstructor, mbe))
end
_stage_solutions(stages, ends, sols::Tuple{}, states, reconstructor, mbe) = ()
_stage_solutions(stages, ends, sols, states, reconstructor, mbe) =
    (StageSolution(first(stages), first(ends), first(sols), first(states), reconstructor, mbe),
     _stage_solutions(Base.tail(stages), Base.tail(ends), Base.tail(sols), Base.tail(states), reconstructor, mbe)...)

"""
    StageSolution

The simulation of one life stage: the stage, the transition that ends it, its
OrdinaryDiffEq.jl solution, and its states with units at the solver's times.

Calling it at a time in the stage returns the state as a nested `NamedTuple`
with units; [`outputs`](@ref) gives the fluxes. Both are type stable, as the
stage type is known.

```julia
juvenile = result[Juvenile]
juvenile(100.0)                   # (; metabolism=(; E, L, E_H, E_R, s_M), behavior, environment)
juvenile(100.0u"d").metabolism.L  # times may also have units
outputs(juvenile, 100.0)
```

# Fields

- `stage`: the life stage.
- `ending`: the transition that ends the stage, or `Death` for the last.
- `solution`: the OrdinaryDiffEq.jl solution, without units.
- `states`: the states with units at the solver's times.
- `reconstructor`: a `StateReconstructor` holding the unitful state template.
- `mbe`: the `MetabolismBehaviorEnvironment`, with all compound parameters.
"""
struct StageSolution{S<:AbstractLifeStage,E,O,SA,R<:StateReconstructor,M}
    stage::S
    ending::E
    solution::O
    states::SA
    reconstructor::R
    mbe::M
end

function (s::StageSolution)(t::Number)
    t = _strip_time(s, t)
    first(s.solution.t) <= t <= last(s.solution.t) || throw(DomainError(t, "outside the $(nameof(typeof(s.stage))) stage"))
    return to_obj(s.reconstructor, s.solution(t))
end
reached(s::StageSolution) = s.solution.retcode == SciMLBase.ReturnCode.Terminated

"""
    DEBSolution

The result of [`simulate`](@ref): a [`StageSolution`](@ref) for each life stage
simulated, in order.

```julia
result = simulate(Simulator(; tspan=(0.0, 3000.0)), mbe)
result[Juvenile]           # the juvenile StageSolution
result(0.0:1.0:3000.0)     # a `Vector` of states, each from the stage it falls in
outputs(result, 0.0:1.0:3000.0)
```

A time at a transition belongs to the stage that the transition ends.

# Functions

- [`times`](@ref)`(result)`: the times chosen by the solver, with units.
- [`states`](@ref)`(result)`: the states at those times, with units.
- [`transition_times`](@ref)`(result)`: the transitions reached, with their times.
"""
struct DEBSolution{SS<:Tuple{Vararg{StageSolution}}}
    stages::SS
end

Base.getindex(result::DEBSolution, ::Type{S}) where {S} = _stage_of(S, result.stages...)
_stage_of(::Type{S}, s::StageSolution, rest...) where {S} = s.stage isa S ? s : _stage_of(S, rest...)
_stage_of(::Type{S}) where {S} = throw(ArgumentError("no $S stage was simulated"))

time_units(x::Union{StageSolution,DEBSolution}) = _reconstructor(x).time_units
_reconstructor(s::StageSolution) = s.reconstructor
_reconstructor(result::DEBSolution) = first(result.stages).reconstructor
_strip_time(x, t::Number) = t
_strip_time(x, t::Unitful.Time) = ustrip(time_units(x), t)

(result::DEBSolution)(ts::AbstractVector) = _by_stage((s, ts) -> map(s, ts), result, ts)

# Each stage evaluates the times within it, with its own stage type
function _by_stage(f, result::DEBSolution, ts)
    ts = map(t -> _strip_time(result, t), ts)
    start = first(first(result.stages).solution.t)
    stop = last(last(result.stages).solution.t)
    issorted(ts) || throw(ArgumentError("times must be in increasing order"))
    all(t -> start <= t <= stop, ts) || throw(DomainError(ts, "outside the simulated time span"))
    return vcat(map(s -> f(s, filter(t -> _within(s, t, start), ts)), result.stages)...)
end
_within(s::StageSolution, t, start) = (first(s.solution.t) < t || t == start) && t <= last(s.solution.t)

"""
    times(result::DEBSolution)

The times chosen by the solver, with units, for all stages in order.
Times at transitions appear twice: at the end of one stage and the start of the next.
"""
times(result::DEBSolution) = reduce(vcat, map(s -> s.solution.t, collect(result.stages))) .* time_units(result)

"""
    states(result::DEBSolution)

The states at [`times`](@ref)`(result)`, with units.
"""
states(result::DEBSolution) = reduce(vcat, map(s -> s.states, collect(result.stages)))

"""
    transition_times(result::DEBSolution)

The transitions reached during the simulation, as `transition => time` pairs.
"""
transition_times(result::DEBSolution) =
    [s.ending => last(s.solution.t) * time_units(result) for s in result.stages if reached(s)]

function Base.show(io::IO, ::MIME"text/plain", result::DEBSolution)
    println(io, "DEBSolution")
    for s in result.stages
        print(io, "  ", nameof(typeof(s.stage)), " (", nameof(typeof(morph(s.stage))), "): ",
            first(s.solution.t) * time_units(s), " to ", last(s.solution.t) * time_units(s))
        println(io, reached(s) ? ", ending at $(nameof(typeof(s.ending)))" : "")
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
    # The state at each saved time of each stage
    states = map(sol -> map(u -> to_obj(sr, u), sol.u), sols)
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
    next = _reached(sol.retcode, stage, transition, stage_start(scaling, stop.metabolism, last(sol.t)))
    return _simulate_next(next, s, scaling, sr, mbe, last(sol.t), stop, trans, (sols..., sol), rest...; callback, kw...)
end
# Only the transition callback terminates normally, any other stop means the transition is never reached
_reached(retcode, stage, transition, val) =
    retcode == SciMLBase.ReturnCode.Terminated ? rebuild(transition, val) : Unreachable(stage, transition)
_simulate_next(next, s, scaling, sr, mbe, t, start, trans, sols, rest...; kw...) =
    _simulate_stages(s, scaling, sr, mbe, t, start, Transitions((values(trans)..., next)), sols, rest...; kw...)
# Nothing after an unreachable transition is solved
_simulate_next(u::Unreachable, s, scaling, sr, mbe, t, start, trans, sols, rest...; kw...) = (; sols, transition=u)
# The ODE sees only the environment, behavior and the parameters of the rates, not the animal,
# so each stage compiles once for all species
ode_parameters(s::AbstractScaling, mbe) = (; mbe.behavior, mbe.environment, par=rate_parameters(s, mbe.par))
rate_parameters(::Scaled, par) = (; par.g, par.k, par.l_T, s_F=foetal_supply(par))
rate_parameters(::Unscaled, par) =
    (; par.p_Am, par.v, par.p_M, par.k_J, par.κ, par.κ_G, par.E_G, par.E_m, par.g, par.L_m, s_F=foetal_supply(par))
# The stage is the ODE parameter. It holds no dual numbers, so SciMLBase need not search its type for them.
SciMLBase.anyeltypedual(::AbstractLifeStage, ::Type{Val{counter}}) where counter = Any

# At constant food a stage that stops changing is at equilibrium, and never ends
steady_callback() = DiscreteCallback((u, t, i) -> _steady(u, SciMLBase.get_du(i)),
    i -> terminate!(i, SciMLBase.ReturnCode.Stalled); save_positions=(false, false))
# The start of a stage, as read by `end_condition`
stage_start(::Scaled, state, τ) = (; state, τ)
stage_start(::Unscaled, state, t) = (; state, t)

