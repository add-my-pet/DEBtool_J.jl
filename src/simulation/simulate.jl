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
    (; metabolism, behavior, environment, par) = mbe
    (; solver, abstol, reltol, tspan) = s
    # Remove any ModelParameters Model or Param wrappers, add compound parameters
    par = all_parameters(metabolism, stripparams(par))
    mbe = MetabolismBehaviorEnvironment(metabolism, behavior, environment, par)
    state_template = initialise_state(mbe)
    # Initiale state
    sr = StateReconstructor((state, stage, t) -> rates(Unscaled(), state, stage, t), state_template, u"d")
    lc = lifecycle(metabolism)
    # Each stage ends with the transition that starts the next, the last at death
    ends = (Base.tail(values(transitions(lc)))..., Death())
    sols = _simulate_stages(s, sr, mbe, first(tspan), state_template, Transitions(()), (),
        map(Pair, values(lifestages(lc)), ends)...
    )
    return combine_sols!(sols...)
end

# Solve each life stage until the transition that ends it
_simulate_stages(s, sr, mbe, t, start, trans, sols) = sols
function _simulate_stages(s, sr, mbe, t, start, trans, sols, (stage, transition), rest...)
    (; solver, abstol, reltol, tspan) = s
    (; par) = mbe
    # Simulate the female
    transition = _female(transition)
    state = merge(start, (; metabolism=stage_entry(Unscaled(), stage, start.metabolism, par)))
    callback = event_callback(stage, transition, mbe, trans, (; state=start.metabolism, t), state)
    # The stage defines the rates, the transition ends the stage
    problem = ODEProblem{false}(sr, SVector(Flatten.flatten(state, AbstractFloat)), (t, last(tspan)), rebuild(stage, mbe))
    sol = solve(problem, solver; callback, abstol, reltol)
    stop = to_obj(sr, sol[end])
    trans = Transitions((values(trans)..., rebuild(transition, stop.metabolism)))
    return _simulate_stages(s, sr, mbe, last(sol.t), stop, trans, (sols..., sol), rest...)
end

