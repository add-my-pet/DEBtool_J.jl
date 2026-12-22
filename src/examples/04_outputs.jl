# =============================================================================
#  04_outputs.jl: powers, weights, O₂, CO₂, water, N-waste and heat
#
#   Outputs from a simulation, and their plots
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve


# The seasonal temperature and food of 03_environment.jl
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

mbe_seasonal = DEBtool_J.rebuild(mbe_std; environment=seasonal)

# %% Outputs ----------------------------------------------------------------------
#
# `outputs(result, t)` computes everything else from the state, with units:
#   - weights:     W_V, W_E, W_R, W_s (wet structure, reserve, buffer, stomach
#                  contents), W_w, W_d, body_water
#   - powers:      p_A, p_C, p_S, p_G, p_J, p_R, p_D (J/d), from the ODE's own code
#   - mass fluxes: J_X, J_V, J_E, J_P (food, structure, reserve, faeces) and
#                  J_C, J_H, J_O, J_N (CO₂, H₂O, O₂, N-waste), mol/d
#   - heat, free_energy_dissipation, entropy_production, free_energy_storage
#   - O2_consumption, CO2_production (ml/h, at body temperature and `pressure`),
#     respiratory_quotient, metabolic_water, N_waste_production, food_intake,
#     faeces_production (g/d)
#   - water (g/d): food_water, faeces_water, N_waste_water and the net water_gain.
#     Each part is wet at its dry density: d_X food, d_P faeces, and the optional
#     d_R buffer and eggs (default d_E) and d_N N-waste (default dry).
# The fluxes are matrix algebra on compound parameters (Kooijman 2010, ch. 4):
#   [J_X, J_V, J_E, J_P] = eta_O * [p_A, p_D, p_G]
#   [J_C, J_H, J_O, J_N] = -(n_M \ n_O) * [J_X, J_V, J_E, J_P]

result = simulate(Simulator(; tspan=(0.0, 3000.0)), mbe_seasonal)
outputs(result, 500.0)
outputs(result, 500.0; pressure=80u"kPa")   # at altitude

output_series = outputs(result, 0.0:1.0:3000.0)   # a vector of NamedTuples
O2_consumption = getproperty.(output_series, :O2_consumption)

# Constant here, as defaultchemistry gives food, reserve and structure the same composition
extrema(getproperty.(output_series, :respiratory_quotient))

# Plots, marking the transitions. The black line in plot_powers is assimilation p_A.
display(plot_powers(result))
display(plot_powers(result; against=:W_w))
display(plot_weights(result))
display(plot_outputs(result))
# Outputs with the same units can share a panel
display(plot_outputs(result; variables=(:O2_consumption, (:heat, :free_energy_dissipation), :entropy_production)))

# Mass balance: n_O * J_organic + n_M * J_mineral ≈ 0
let output = outputs(result, 1500.0), cp = result.mbe.par
    J_organic = [output.J_X, output.J_V, output.J_E, output.J_P]
    J_mineral = [output.J_C, output.J_H, output.J_O, output.J_N]
    cp.n_O * J_organic + cp.n_M * J_mineral
end

# Save a table, with units in the header:
#   using DelimitedFiles
#   names = (:t, :L, :E, :E_H, :E_R, :W_w, :O2_consumption, :metabolic_water, :heat)
#   header = permutedims([string(name, " (", unit(first(getproperty.(output_series, name))), ")") for name in names])
#   table = reduce(hcat, [ustrip.(getproperty.(output_series, name)) for name in names])
#   writedlm("deb_outputs.csv", [header; table], ',')
