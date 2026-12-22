# =============================================================================
#  03_environment.jl: parameters, food, temperature and forcing data
#
#   Changing the model: parameters, food, temperature response
#   Forcing data: temperature and food through time
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# %% Changing the model ------------------------------------------------------------
#
# Parameters: NamedTuples are immutable; `merge` makes a new one
par_highκ = merge(par, (; κ=Param(0.85; units=nothing, label="allocation fraction to soma")))

# Many runs: a food gradient, with `map`
days = 0.0:5.0:6000.0
foods = [0.5, 0.7, 0.9, 1.0]
length_curves = map(foods) do f
    environment_f = ConstantEnvironment(; temperature=u"K"(22.0u"°C"), food=f, temperatureresponse)
    curve(DEBtool_J.rebuild(mbe_std; environment=environment_f), days)
end
figure_food = Figure(; size=(800, 500))
axis = Axis(figure_food[1, 1]; xlabel="time (d)", ylabel="physical length (cm)")
for (f, length_curve) in zip(foods, length_curves)
    lines!(axis, days, length_curve; label="f = $f")
end
axislegend(axis; position=:rb)
display(figure_food)

# Temperature response: Arrhenius with lower and upper boundaries, as in NicheMapR
par_torpor = (; par...,
    T_L  = Const(283.0;  units=u"K", label="lower boundary temperature"),
    T_AL = Const(20000.0; units=u"K", label="Arrhenius temperature for lower boundary"),
    T_H  = Const(308.0;  units=u"K", label="upper boundary temperature"),
    T_AH = Const(60000.0; units=u"K", label="Arrhenius temperature for upper boundary"),
)
response_torpor = LowAndHighTorporResponse(stripparams(par_torpor))
body_temperatures = [u"K"(T * u"°C") for T in 0.0:0.5:45.0]
figure_tc = Figure(; size=(700, 450))
axis = Axis(figure_tc[1, 1]; xlabel="body temperature (°C)", ylabel="temperature correction TC (-)")
lines!(axis, ustrip.(u"°C", body_temperatures), DEBtool_J.tempcorr(temperatureresponse, body_temperatures); label="Arrhenius")
lines!(axis, ustrip.(u"°C", body_temperatures), DEBtool_J.tempcorr(response_torpor, body_temperatures); label="with low/high boundaries")
axislegend(axis; position=:lt)
display(figure_tc)

# %% Forcing data ---------------------------------------------------------------
#
# `Environment` interpolates temperature and f between times (days), like the
# body temperature and food series NicheMapR's `ectotherm()` passes to DEB.
# Use LinearInterpolation: CubicSpline fails with units.

forcing_days = collect(0.0:1.0:3000.0)
T_forcing = u"K".((20.0 .+ 8.0 .* sin.(2π .* forcing_days ./ 365.0))u"°C")
f_forcing = clamp.(0.8 .+ 0.3 .* sin.(2π .* forcing_days ./ 365.0), 0.0, 1.0)

seasonal = Environment(;
    time=forcing_days,
    temperature=T_forcing,
    food=f_forcing,
    temperatureresponse,
    interpolation=LinearInterpolation,
)
# From a CSV with columns day, T_C, f (hourly data: time in days):
#   using DelimitedFiles
#   data = readdlm("forcing.csv", ','; skipstart=1)
#   seasonal = Environment(; time=data[:, 1], temperature=u"K".(data[:, 2] .* u"°C"),
#       food=data[:, 3], temperatureresponse, interpolation=LinearInterpolation)

mbe_seasonal = DEBtool_J.rebuild(mbe_std; environment=seasonal)
days = 0.0:1.0:3000.0
figure_season = Figure(; size=(800, 700))
lines!(Axis(figure_season[1, 1]; ylabel="T (°C)"), days, ustrip.(u"°C", T_forcing))
lines!(Axis(figure_season[2, 1]; ylabel="f"), days, f_forcing)
axis = Axis(figure_season[3, 1]; xlabel="time (d)", ylabel="length (cm)")
lines!(axis, days, curve(mbe_seasonal, days); label="seasonal")
lines!(axis, days, curve(mbe_std, days); label="constant 22 °C, f = 1")
axislegend(axis; position=:rb)
display(figure_season)
