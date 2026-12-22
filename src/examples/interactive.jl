# =============================================================================
#  interactive.jl: sliders for parameters, temperature and food
#
#   Interactive plots, with Makie Observables
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# %% Interactive plots ------------------------------------------------------
#
# `plot(mbe)` gives a slider for each Param, and for temperature, f and T_A;
# moving one re-runs the simulation. It uses Makie Observables, which notify
# whatever depends on them when their value changes:
#   parameters = Observable(pars)                    # set by the sliders
#   result = lift(p -> simulate(..., p), parameters) # re-runs on each change
#   on(result) do r ... end                          # redraws from r
# Sliders span a Param's `bounds`, 0 to 1 for a fraction, else 0 to twice the value.
#
# Here the turtle lays clutches of 15, with sliders for E_Ho (0 lays at once,
# E_Hb gives birth) and f_S, the mother's supply (0 none, 1 a full placenta).
par_interactive = (; par...,
    E_Ho = Param(par.E_Hb.val / 2; units=u"J", label="maturity at laying"),
    f_S  = Param(0.0; units=nothing, label="scaled supply from the mother"),
)
mbe_interactive = DEBtool_J.rebuild(mbe_std; par=par_interactive,
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(),
        reproduction=Spawning(; clutch_size=15, development=InternalDevelopment(; release=Oviposition(), supply=MaternalSupply()))),
)
interactive = plot(mbe_interactive; tspan=(0.0, 6000.0),
    variables=(:L_w, :N, :O2_consumption, (:heat, :free_energy_dissipation)))
display(interactive)
