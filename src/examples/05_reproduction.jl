# =============================================================================
#  05_reproduction.jl: spawning, development and breeding seasons
#
#   Clutches: laid, retained, ovoviviparous, viviparous
#   Retained young: their outputs
#   Breeding seasons and batch preparation (Pecquerie et al. 2009)
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# %% Reproduction ---------------------------------------------------------------
#
# By default the buffer only accumulates, as in AmP. A `Spawning` rule releases
# offspring during the simulation, counted in N (see `?Spawning`):
#
#   Spawning(; clutch_size, batch, development, maternal_effect, trigger)
#
# Development runs from Oviparity() through EggRetention() (to E_Ho) and
# Ovoviviparity() to Viviparity(), all `InternalDevelopment(; release, supply)`.
# Viviparity's supply from the mother is the parameter f_S, 0 to 1.
# A clutch costs its eggs plus any supply, at 1/κ_R of buffer.
par_reproduction = (; par...,
    E_Ho = Const(par.E_Hb.val / 2; units=u"J", label="maturity at laying"),
    f_S  = Const(1.0; units=nothing, label="scaled supply from the mother"),
)
reproducing(reproduction) = DEBtool_J.rebuild(mbe_std; par=par_reproduction,
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(), reproduction))
strategies = (
    "laid at once" => Spawning(; clutch_size=15),
    "retained to E_Ho" => Spawning(; clutch_size=15, development=EggRetention()),
    "ovoviviparous" => Spawning(; clutch_size=15, development=Ovoviviparity()),
    "viviparous" => Spawning(; clutch_size=15, development=Viviparity()),
)
days = 0.0:5.0:6000.0
figure_reproduction = Figure(; size=(800, 500))
axis = Axis(figure_reproduction[1, 1]; xlabel="time since fertilisation (d)", ylabel="offspring released N")
for (name, reproduction) in strategies
    strategy_result = simulate(Simulator(; tspan=(0.0, 6000.0)), reproducing(reproduction))
    lines!(axis, days, [state.metabolism.N for state in strategy_result(days)]; label=name)
end
axislegend(axis; position=:lt)
display(figure_reproduction)
# Retention delays the next clutch; supply costs the mother more per offspring.

# Outputs describe the gravid female as observed, e.g. by respirometry: W_w and
# O2_consumption include retained young. Their share is offspring_W_w,
# offspring_O2_consumption and so on, kept separate from the mother's metabolism
# (Jusup et al. 2026); offspring_p_D is their dissipation and reproduction_overhead
# the mother's indirect cost of reproduction, (1 - κ_R) p_R.
result = simulate(Simulator(; tspan=(0.0, 6000.0)), reproducing(Spawning(; clutch_size=15, development=Ovoviviparity())))
display(plot_outputs(result; variables=(:N, :n_e, :offspring_W_w, (:O2_consumption, :offspring_O2_consumption),
    (:reproduction_overhead, :offspring_p_D))))

# Breeding seasons: a `breeding` signal in the environment, breeding while above
# 0.5, here days 60-180 of each year. Behaviour models will set it, e.g. from photoperiod.
breeding_days = collect(0.0:1.0:8000.0)
seasonal_breeding = Environment(;
    time=breeding_days,
    temperature=u"K".((20.0 .+ 8.0 .* sin.(2π .* breeding_days ./ 365.0))u"°C"),
    food=clamp.(0.8 .+ 0.3 .* sin.(2π .* breeding_days ./ 365.0), 0.0, 1.0),
    breeding=[60 <= mod(d, 365) < 180 ? 1.0 : 0.0 for d in breeding_days],
    temperatureresponse, interpolation=LinearInterpolation,
)
par_batch = (; par...,
    λ   = Const(0.5; units=nothing, label="max fraction of the year spawning"),
    U_B = Const(2.0; units=u"d/cm", label="scaled batch energy density"),
)
batches = DEBtool_J.rebuild(mbe_std; environment=seasonal_breeding, par=par_batch,
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(), reproduction=Spawning(; batch=BatchPreparation())))
result = simulate(Simulator(; tspan=(0.0, 8000.0)), batches)
display(plot_outputs(result; variables=(:N, :E_B, :E_R)))
