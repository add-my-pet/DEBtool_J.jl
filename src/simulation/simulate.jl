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
    # Reomove any ModelParameters Model or Param wrappers
    par = stripparams(par)
    # Add compound parameters to pars
    # TODO: more generic way to do this
    par = merge(par, compound_parameters(metabolism, par))
    mbe = MetabolismBehaviorEnvironment(metabolism, behavior, environment, par)
    state_template = initialise_state(mbe)
    # Initiale state
    sr = StateReconstructor(d_sim, state_template, u"d")
    u_ref = Ref(SVector(sr))
    t = Ref(first(tspan))
    lifestage_sols = map(values(lifecycle(metabolism))) do (stage, transition)
        # Simulate the female
        transition = _female(transition)
        # The stage defines the rates, the transition ends the stage
        p = rebuild(stage, mbe)
        u = u_ref[]
        callback = event_callback(transition, metabolism, state_template)
        # Define the ODE to solve with function, initial state, 
        lifestage_tspan = (t[], last(tspan))
        # timespan and parameters
        problem = ODEProblem{false}(sr, u, lifestage_tspan, p)
        # Solve for lifestage up to transition
        sol = solve(problem, solver; callback, abstol, reltol)
        t[] = last(sol.t)
        # Update transition state
        u_ref[] = sol[end]
        sol
    end

    return combine_sols!(lifestage_sols...)
end

_female(t::Dimorphic) = _female(t.a)
_female(t::Sex) = t.val
_female(t::AbstractTransition) = t
