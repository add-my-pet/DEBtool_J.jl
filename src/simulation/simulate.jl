"""
    simulate(s::Simulator mbe::MetabolismBehaviorEnvironment)

Simulates lifecycle trajectory, returning an OrdinaryDiffEQ.jl output.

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
    return _combined(_simulate_life(s, _prepared(mbe)))
end
_combined(life::NamedTuple) = combine_sols!(life.sols...)
_combined(u::Unreachable) = u

"""
    mean_life_span(s::Simulator, mbe::MetabolismBehaviorEnvironment)

The mean life span from fertilization, `∫S dt`, simulated with [`NoDeath`](@ref).
The time span of `s` must be long enough for survival to fall to almost zero.
"""
function mean_life_span(s::Simulator, mbe::MetabolismBehaviorEnvironment)
    metabolism = ConstructionBase.setproperties(mbe.metabolism, (; death=NoDeath()))
    mbe = ConstructionBase.setproperties(mbe, (; metabolism))
    return _mean_life_span(_simulate_life(s, _prepared(mbe)))
end
_mean_life_span(u::Unreachable) = u
function _mean_life_span(life::NamedTuple)
    (; sols, reconstructor) = life
    survival(sol, t) = to_obj(reconstructor, sol(t)).metabolism.S
    final = survival(last(sols), last(last(sols).t))
    final < MAXIMUM_FINAL_SURVIVAL ||
        throw(ArgumentError("Survival is still $final at the end of the time span: extend it"))
    # Simpson's rule on each solver step
    ∫S = sum(sols) do sol
        sum(zip(sol.t[1:end-1], sol.t[2:end])) do (t0, t1)
            (t1 - t0) / 6 * (survival(sol, t0) + 4 * survival(sol, (t0 + t1) / 2) + survival(sol, t1))
        end
    end
    return ∫S * time_units(Unscaled())
end
const MAXIMUM_FINAL_SURVIVAL = 1e-6

# Parameters without ModelParameters wrappers and with compound parameters
function _prepared(mbe::MetabolismBehaviorEnvironment)
    (; metabolism, behavior, environment, par) = mbe
    par = all_parameters(metabolism, stripparams(par))
    return MetabolismBehaviorEnvironment(metabolism, behavior, environment, par)
end
function _simulate_life(s::Simulator, mbe::MetabolismBehaviorEnvironment)
    lc = lifecycle(mbe.metabolism)
    # Each stage ends with the transition that starts the next, the last at death
    ends = (Base.tail(values(transitions(lc)))..., Death())
    return _simulate_life(s, mbe, lc, ends, initialise_state(s, mbe))
end
function _simulate_life(s, mbe, lc, ends, state)
    start = rebuild(first(values(transitions(lc))), stage_start(Unscaled(), state.metabolism, first(s.tspan)))
    return simulate(s, Unscaled(), mbe, Transitions((start,)), state, first(s.tspan), map(Pair, values(lifestages(lc)), ends))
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
    died = Ref(false)
    death = death_callback(scaling, death_rule(mbe.metabolism), died, state)
    sol = solve(problem, solver; callback=CallbackSet(ends, death, callback), abstol, reltol, kw..., save_end=true)
    stop = to_obj(sr, last(sol.u))
    val = stage_start(scaling, stop.metabolism, last(sol.t))
    next = died[] ? Death(val) : _reached(sol.retcode, stage, transition, val)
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
ode_parameters(s::AbstractScaling, mbe) = (; mbe.behavior, mbe.environment, par=rate_parameters(s, mbe.par))
rate_parameters(::Scaled, par) = (; par.g, par.k, par.l_T, s_F=foetal_supply(par))
rate_parameters(::Unscaled, par) = (; par.p_Am, par.v, par.p_M, par.k_J, par.κ, par.κ_G, par.E_G, par.E_m,
    par.g, par.L_m, par.h_a, par.s_G, s_F=foetal_supply(par))
# The stage is the ODE parameter. It holds no dual numbers, so SciMLBase need not search its type for them.
SciMLBase.anyeltypedual(::AbstractLifeStage, ::Type{Val{counter}}) where counter = Any

# At constant food a stage that stops changing is at equilibrium, and never ends
steady_callback() = DiscreteCallback((u, t, i) -> _steady(u, SciMLBase.get_du(i)),
    i -> terminate!(i, SciMLBase.ReturnCode.Stalled); save_positions=(false, false))
# The start of a stage, as read by `end_condition`
stage_start(::Scaled, state, τ) = (; state, τ)
stage_start(::Unscaled, state, t) = (; state, t)

