# =============================================================================
#  08_metabolic_scaling.jl: how metabolic rate scales with size
#
#   Over ontogeny: O₂ consumption against weight, and where the O₂ goes
#   Between species: species that differ only in size, at their ultimate size
#   A power law for comparison: a squamate against Andrews & Pough (1985)
#
#  In DEB theory respiration is not a driver but an outcome: O₂ consumption is a
#  weighted sum of assimilation p_A, dissipation p_D and growth p_G (Kearney 2021,
#  Biol. Rev. 96:557, section III.5). Within a life, its scaling changes as the
#  growth overhead becomes a smaller part of the budget (Kooijman 1986, J. Theor.
#  Biol. 121:269); between species, larger species hold relatively more reserve,
#  which needs no maintenance.
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`), and for the last section
#  BiologicalScaling.jl (`] add https://github.com/BiophysicalEcology/BiologicalScaling.jl`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# No ageing, so that every species lives to its ultimate size
par_scaling = (; par..., h_a = Const(0.0; units=u"1/d^2", label="Weibull aging acceleration"))
grams(outputs, names...) = [ustrip(u"g", sum(name -> getproperty(o, name), names)) for o in outputs]
O2(outputs) = ustrip.(u"ml/hr", getproperty.(outputs, :O2_consumption))
# Weight without the reproduction buffer, which grows without limit until spawned
body_grams(outputs) = grams(outputs, :W_V, :W_E)
slope(x, y) = (n = length(x); X = log.(x); Y = log.(y);
    (n * sum(X .* Y) - sum(X) * sum(Y)) / (n * sum(X .^ 2) - sum(X)^2))

# %% Over ontogeny ----------------------------------------------------------------
#
# O₂ is linear in p_A, p_D and p_G (see `mass_fluxes`), so it splits into the
# O₂ of each. The embryo does not assimilate; growth overhead is a large part of
# its respiration, and the juvenile's, and shrinks as growth slows.
result = simulate(Simulator(; tspan), DEBtool_J.rebuild(mbe_std; par=par_scaling))
cpar_scaling = result.mbe.par
days = vcat(0.0:0.5:300.0, 305.0:5.0:last(tspan))
ontogeny = outputs(result, days)
W = body_grams(ontogeny)
function O2_share(o, power; cpar=cpar_scaling)
    zero_power = zero(o.p_A)
    powers = merge((; p_A=zero_power, p_D=zero_power, p_G=zero_power), NamedTuple{(power,)}((getproperty(o, power),)))
    return mass_fluxes(powers, cpar).J_O / o.J_O
end
birth = findfirst(o -> o.E_H >= cpar_scaling.E_Hb, ontogeny)
embryo = 2:birth   # from just after fertilisation, when O₂ consumption is positive

figure_ontogeny = Figure(; size=(1100, 450))
axis = Axis(figure_ontogeny[1, 1]; xscale=log10, yscale=log10, xlabel="wet weight W_V + W_E (g)",
    ylabel="O₂ consumption (ml/h)", title="Ontogeny")
lines!(axis, W[embryo], O2(ontogeny)[embryo]; label="embryo")
lines!(axis, W[birth:end], O2(ontogeny)[birth:end]; label="juvenile and adult")
# Reference slopes through the end point
for (power_law, style) in ((2 / 3, :dot), (3 / 4, :dash), (1.0, :dashdot))
    W_ref = [W[birth], W[end]]
    lines!(axis, W_ref, O2(ontogeny)[end] .* (W_ref ./ W[end]) .^ power_law;
        color=:grey, linestyle=style, label="slope $(round(power_law; digits=2))")
end
axislegend(axis; position=:lt)
axis = Axis(figure_ontogeny[1, 2]; xscale=log10, xlabel="wet weight W_V + W_E (g)",
    ylabel="share of O₂ consumption", title="Where the O₂ goes")
for (power, label) in ((:p_A, "assimilation p_A"), (:p_D, "dissipation p_D"), (:p_G, "growth p_G"))
    lines!(axis, W, [O2_share(o, power) for o in ontogeny]; label)
end
axislegend(axis; position=:rc)
display(figure_ontogeny)
println("ontogenetic exponent after birth: ", round(slope(W[birth:end], O2(ontogeny)[birth:end]); digits=3))

# %% Between species ---------------------------------------------------------------
#
# Species that differ only in size follow the primary scaling relationships
# (Kooijman 2010, section 8.2.1): with zoom factor z, {p_Am} ∝ z and E_Hb, E_Hp ∝ z³;
# all other primary parameters are the same. Here p_Am = z p_M / κ, so scaling z
# scales {p_Am}. Each species is followed to near its ultimate size.
#
# Secondary relationships (section 8.2.2): k_M is the same, [E_m] = {p_Am}/v ∝ z and
# g ∝ 1/z, so reserve per structure W_E/W_V ∝ z (eq. 8.2). With heating length
# L_T = {p_T}/[p_M] = 0, every power of a fully grown individual is ∝ L_m³, so O₂
# consumption is ∝ structural volume, and weight-specific respiration falls only
# because reserve adds to weight (Table 8.2).
zooms = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
ultimate = map(collect(zooms)) do zoom
    par_species = (; par_scaling...,
        z    = Param(zoom * par.z.val;      units=nothing, label="zoom factor"),
        E_Hb = Param(zoom^3 * par.E_Hb.val; units=u"J",   label="maturity at birth"),
        E_Hp = Param(zoom^3 * par.E_Hp.val; units=u"J",   label="maturity at puberty"),
    )
    (; k_M, g) = DEBtool_J.all_parameters(std_animal(), stripparams(par_species))
    r_B = k_M * g / (3 * (1 + g))            # von Bertalanffy growth rate at f = 1
    t_end = ustrip(u"d", 8 / r_B)           # beyond 99.9 % of ultimate length
    species = simulate(Simulator(; tspan=(0.0, t_end)), DEBtool_J.rebuild(mbe_std; par=par_species))
    outputs(species, t_end)
end
W_species = body_grams(ultimate)
O2_species = O2(ultimate)
reserve_fraction = grams(ultimate, :W_E) ./ W_species
interspecific_exponent = slope(W_species, O2_species)
structural_volume = [ustrip(u"cm^3", o.L^3) for o in ultimate]
# Both columns should be the same for every species
println("O₂ per structural volume (ml/h/cm³): ", round.(O2_species ./ structural_volume; sigdigits=4))
println("(W_E / W_V) / z:                     ", round.(grams(ultimate, :W_E) ./ grams(ultimate, :W_V) ./ collect(zooms); sigdigits=4))

figure_species = Figure(; size=(1100, 450))
axis = Axis(figure_species[1, 1]; xscale=log10, yscale=log10, xlabel="ultimate wet weight W_V + W_E (g)",
    ylabel="O₂ consumption (ml/h)", title="Between species, exponent $(round(interspecific_exponent; digits=3))")
scatterlines!(axis, W_species, O2_species)
axis = Axis(figure_species[1, 2]; xscale=log10, xlabel="ultimate wet weight W_V + W_E (g)",
    ylabel="reserve fraction of weight", title="Larger species hold more reserve")
scatterlines!(axis, W_species, reserve_fraction)
display(figure_species)
# O₂ ∝ z³ while weight ∝ z³ (d_V + d_E z), so the exponent runs from 1 for small
# species, where structure dominates weight, towards 3/4 for large ones, where
# reserve does.

# %% A power law for comparison ------------------------------------------------------
#
# Without a mechanistic model of metabolism, O₂ consumption is predicted from a
# power law of mass and temperature, for squamates that of Andrews & Pough (1985,
# Physiol. Zool. 58:214), O₂ ∝ M^0.8 10^(0.038 T), as in BiologicalScaling.jl. Here
# it is set against a std model of a squamate, the eastern water skink Eulamprus
# quoyii (AmP). The power law is for fasted animals, at rest (metabolic state 0)
# or active (1), so the DEB rate to compare is that without assimilation (no
# specific dynamic action): dissipation p_D and growth p_G, which continue on reserve.
using BiologicalScaling

skink_par = (; chem..., T_ref = 293.15u"K",
    z     = Const(2.8569;    units=nothing),     v     = Const(0.028335;  units=u"cm/d"),
    κ     = Const(0.85208;   units=nothing),     p_M   = Const(50.3024;   units=u"J/d/cm^3"),
    k_J   = Const(0.002;     units=u"1/d"),      E_G   = Const(7827.8807; units=u"J/cm^3"),
    E_Hb  = Const(846.1;     units=u"J"),        E_Hp  = Const(14380.0;   units=u"J"),
    h_a   = Const(0.0;       units=u"1/d^2"),    del_M = Const(0.21957;   units=nothing),
    p_T   = Const(0.0;       units=u"J/d/cm^2"), T_A   = Const(8817.0;    units=u"K"),
    κ_R   = Const(0.95;      units=nothing),     f     = Const(1.0;       units=nothing),
    s_G   = Const(0.0001;    units=nothing),     F_m   = Const(6.5;       units=u"l/d/cm^2"),
    κ_X   = Const(0.85;      units=nothing),     κ_P   = Const(0.1;       units=nothing),
)
skink_temperature = 25.0u"°C"
skink_environment = ConstantEnvironment(; temperature=u"K"(skink_temperature), food=1.0,
    temperatureresponse=ArrheniusResponse(stripparams(skink_par)))
skink = simulate(Simulator(; tspan=(0.0, 3000.0)),
    DEBtool_J.MetabolismBehaviorEnvironment(; metabolism=organism_std, environment=skink_environment, par=skink_par))
skink_cpar = skink.mbe.par
skink_outputs = outputs(skink, collect(0.0:2.0:3000.0))
skink_outputs = skink_outputs[findfirst(o -> o.E_H >= skink_cpar.E_Hb, skink_outputs):end]
W_skink = body_grams(skink_outputs)

# Mass fluxes of a skink that stops feeding: the same p_D and p_G, without p_A
unfed_fluxes(o) = mass_fluxes((; p_A=zero(o.p_A), p_D=o.p_D, p_G=o.p_G), skink_cpar)
O2_skink_fed = O2(skink_outputs)
O2_skink = [O2_fed * unfed_fluxes(o).J_O / o.J_O for (o, O2_fed) in zip(skink_outputs, O2_skink_fed)]
andrews_pough(metabolic_state) = [ustrip(u"ml/hr",
    standard_metabolic_rate(Squamate(), w * u"g", skink_temperature; metabolic_state) / 20.1u"J/ml")
    for w in W_skink]

figure_power_law = Figure(; size=(1100, 450))
axis = Axis(figure_power_law[1, 1]; xscale=log10, yscale=log10, xlabel="wet weight W_V + W_E (g)",
    ylabel="O₂ consumption (ml/h)", title="Eulamprus quoyii at $(skink_temperature), from birth")
lines!(axis, W_skink, O2_skink_fed; color=:grey70, label="DEB, fed")
lines!(axis, W_skink, O2_skink; label="DEB, unfed")
lines!(axis, W_skink, andrews_pough(0.0); color=:grey, linestyle=:dash, label="Andrews & Pough, standard")
lines!(axis, W_skink, andrews_pough(1.0); color=:grey, linestyle=:dot, label="Andrews & Pough, resting")
axislegend(axis; position=:lt)
println("DEB unfed exponent: ", round(slope(W_skink, O2_skink); digits=3), "; Andrews & Pough: 0.8")
println("DEB unfed / Andrews & Pough standard, birth and adult: ",
    round.((O2_skink ./ andrews_pough(0.0))[[1, end]]; digits=2))
# The power law is a fit across species and sizes; the DEB curve follows one
# species through its life. The step is puberty: before it, maturation is all
# dissipated; after it, reproduction goes mostly to the buffer, and only the
# overhead (1 - κ_R) p_R is dissipated.

# %% Metabolic water ---------------------------------------------------------------
#
# The empirical route (NicheMapR's `water_metabolism`, AnimalMapper.jl) converts
# metabolic energy to water assuming the absorbed protein, fat and carbohydrate are
# burned in proportion to their energy: per J, the water from a gram of absorbed
# food over its energy (Hainsworth 1981).
# DEB gets it from the mass balance: the water made when reserve and structure of
# fixed composition are oxidised and N is excreted (here as uric acid).
# Metabolic energy for the empirical route is O₂ × 20.1 J/ml, as in AnimalMapper.
const CAL = 4.185u"J"
# Absorbed fractions of dry food, for an insect diet: carbohydrate and fibre are 90 % absorbed
absorbed = (protein=0.56, fat=0.218, carbohydrate=0.9 * (0.1246 + 0.0828))
energy_per_gram = (protein=4300CAL/u"g", fat=9400CAL/u"g", carbohydrate=4200CAL/u"g")
water_per_gram  = (protein=0.40, fat=1.07, carbohydrate=0.56)
water_per_energy = sum(absorbed[k] * water_per_gram[k] for k in keys(absorbed)) /
                   sum(absorbed[k] * energy_per_gram[k] for k in keys(absorbed))
empirical_water(O2_ml_hr) = ustrip.(u"g/d", O2_ml_hr .* u"ml/hr" .* 20.1u"J/ml" .* water_per_energy)

water_skink = [ustrip(u"g/d", unfed_fluxes(o).J_H * 18.015u"g/mol") for o in skink_outputs]
axis = Axis(figure_power_law[1, 2]; xscale=log10, yscale=log10, xlabel="wet weight W_V + W_E (g)",
    ylabel="metabolic water (g/d)", title="Metabolic water, unfed")
lines!(axis, W_skink, water_skink; label="DEB")
lines!(axis, W_skink, empirical_water(O2_skink); linestyle=:dash, label="empirical, from DEB O₂")
lines!(axis, W_skink, empirical_water(andrews_pough(0.0)); color=:grey, linestyle=:dash,
    label="empirical, from Andrews & Pough O₂")
axislegend(axis; position=:lt)
display(figure_power_law)
println("metabolic water per ml O₂ (mg): DEB ", round(1000 * water_skink[end] / (24 * O2_skink[end]); digits=3),
    ", empirical ", round(1000 * empirical_water(1.0) / 24; digits=3))
