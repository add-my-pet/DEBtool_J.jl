# Outputs derived from the simulated state: powers, mass fluxes, weights,
# heat and entropy, and unit-converted respiration, water and waste.

"""
    powers(stage, state, par, environment, t)

The powers (J/d) at time `t`, from the same calculation as the ODE:

- `p_A`: assimilation
- `p_C`: mobilisation
- `p_S`: somatic maintenance
- `p_G`: growth, `κ p_C - p_S`
- `p_J`: maturity maintenance
- `p_R`: maturation or reproduction, `(1 - κ) p_C - p_J`
- `p_D`: dissipation, `p_S + p_J + p_R` while maturing,
    `p_S + p_J + (1 - κ_R) p_R` once reproducing
"""
function powers(stage::AbstractLifeStage, state, par, environment, t)
    (; κ, κ_R) = par
    (; p_A, p_C, p_S, p_J) = stage_powers(stage, state, par, environment, t)
    p_G = κ * p_C - p_S
    p_R = (1 - κ) * p_C - p_J
    p_D = p_S + p_J + dissipated(allocation(stage), p_R, κ_R)
    return (; p_A, p_C, p_S, p_G, p_J, p_R, p_D)
end

"""
    powers(metabolism::DEBAnimal, stage, state, par, environment, t)

The powers (J/d) with the animal's stomach and starvation rule
(see [`metabolic_powers`](@ref)), as above and with

- `p_X`: ingestion
- `p_W`: draw on the reproduction buffer to pay maintenance
- `p_G`: growth, `p_C - p_S - p_J - p_R + p_W`, negative when structure pays maintenance
"""
function powers(metabolism::DEBAnimal, stage::AbstractLifeStage, state, par, environment, t)
    p, _ = metabolic_powers(metabolism, stage, state, par, environment, t)
    (; p_A, p_X, p_C, p_S, p_J, p_R, p_W) = p
    p_G = p_C - p_S - p_J - p_R + p_W
    p_D = p_S + p_J + dissipated(allocation(stage), p_R, par.κ_R)
    return (; p_A, p_C, p_S, p_G, p_J, p_R, p_D, p_X, p_W), p.unpaid_fraction
end

# All of p_R is dissipated by maturation, but only the overhead of making eggs
dissipated(::Maturing, p_R, κ_R) = p_R
dissipated(::Reproducing, p_R, κ_R) = (1 - κ_R) * p_R

"""
    mass_fluxes(powers, par)

Organic and mineral fluxes (mol/d) from the powers `p_A`, `p_D` and `p_G`
(Kooijman 2010, Chapter 4). Negative fluxes are uptake, positive are production.

- organic, `eta_O * [p_A, p_D, p_G]`:
    `J_X` food, `J_V` structure, `J_E` reserve, `J_P` faeces
- mineral, `-(n_M \\ n_O) * [J_X, J_V, J_E, J_P]`:
    `J_C` CO₂, `J_H` H₂O, `J_O` O₂, `J_N` N-waste
"""
function mass_fluxes(p, par)
    (; eta_O, n_O, n_M) = par
    J_X, J_V, J_E, J_P = J_organic = eta_O * SVector(p.p_A, p.p_D, p.p_G)
    J_C, J_H, J_O, J_N = -(n_M \ n_O) * J_organic
    return (; J_X, J_V, J_E, J_P, J_C, J_H, J_O, J_N)
end

# The powers with `p_A` as assimilation from food: a foetus takes up reserve
# from the mother, with no food or faeces
from_food(stage::AbstractLifeStage, p) = p
from_food(::Foetus, p) = merge(p, (; p_A=zero(p.p_A)))

"""
    thermodynamics(J, par, T)

Heat and free energy from the mass fluxes `J` (see [`mass_fluxes`](@ref)), at body temperature `T`:

- `heat`: `-(h_O ⋅ J_organic + h_M ⋅ J_mineral)`, enthalpies in the combustion frame.
    Organic enthalpies come from their chemical indices ([`combustion_enthalpy`](@ref)),
    those of CO₂, H₂O and O₂ are zero, and N-waste has `h_N`.
- `free_energy_dissipation`: `-(mu_O ⋅ J_organic + mu_M ⋅ J_mineral)`
- `entropy_production`: `free_energy_dissipation / T`
- `free_energy_storage`: `mu_V J_V + mu_E J_E`, free energy fixed in biomass
"""
function thermodynamics(J, par, T)
    (; n_O, h_N, mu_X, mu_V, mu_E, mu_P, mu_C, mu_H, mu_N) = par
    mu_O2 = par.mu_O # the chemistry parameter `mu_O` is the chemical potential of O₂
    J_organic = SVector(J.J_X, J.J_V, J.J_E, J.J_P)
    J_mineral = SVector(J.J_C, J.J_H, J.J_O, J.J_N)
    zero_enthalpy = zero(h_N)
    h_organic = combustion_enthalpy(n_O)
    h_mineral = SVector(zero_enthalpy, zero_enthalpy, zero_enthalpy, h_N)
    mu_organic = SVector(mu_X, mu_V, mu_E, mu_P)
    mu_mineral = SVector(mu_C, mu_H, mu_O2, mu_N)
    heat = -(sum(h_organic .* J_organic) + sum(h_mineral .* J_mineral))
    free_energy_dissipation = -(sum(mu_organic .* J_organic) + sum(mu_mineral .* J_mineral))
    entropy_production = free_energy_dissipation / T
    free_energy_storage = mu_V * J.J_V + mu_E * J.J_E
    return (; heat, free_energy_dissipation, entropy_production, free_energy_storage)
end

# Density of wet biomass, as in add-my-pet
const WET_DENSITY = 1.0u"g/cm^3"

"""
    body_weights(state, par)

Wet and dry weight of the body and its parts, from the state. As in add-my-pet,
wet weight is dry weight over dry density, at a wet density of 1 g/cm³, with dry
densities `d_V` (structure), `d_E` (reserve), `d_R` (buffer) and `d_X` (food in the
stomach).

- `W_V`, `W_E`, `W_R`: wet weight of structure, reserve and reproduction buffer
- `W_s`: wet weight of food in the [`Stomach`](@ref), zero without one
- `W_w`: total wet weight
- `W_d`: total dry weight
- `body_water`: `W_w - W_d`

`d_R`, for the buffer and its eggs, is optional, `d_E` by default; above `d_E`,
eggs hold less water than reserve.
"""
function body_weights(state, par)
    (; L, E, E_R) = state
    (; d_V, d_E, d_X, w_E, mu_E, w_X, mu_X) = par
    V = L^3
    dry_E = E * w_E / mu_E
    dry_R = E_R * w_E / mu_E
    dry_s = stomach_energy(state) * w_X / mu_X
    W_V = V * WET_DENSITY
    W_E = dry_E / d_E * WET_DENSITY
    W_R = dry_R / reproduction_dry_density(par) * WET_DENSITY
    W_s = dry_s / d_X * WET_DENSITY
    W_w = W_V + W_E + W_R + W_s
    W_d = d_V * V + dry_E + dry_R + dry_s
    return (; W_V, W_E, W_R, W_s, W_w, W_d, body_water=W_w - W_d)
end

stomach_energy(state::NamedTuple{K}) where K = :E_s in K ? state.E_s : zero(state.E)
reproduction_dry_density(par::NamedTuple{K}) where K = :d_R in K ? par.d_R : par.d_E
# N-waste is excreted dry unless `d_N` is given
N_waste_dry_density(par::NamedTuple{K}) where K = :d_N in K ? par.d_N : WET_DENSITY

"""
    water_fluxes(dry_fluxes, metabolic_water, par)

Water (g/d) in food eaten, faeces and N-waste, from their dry fluxes and dry
densities `d_X`, `d_P` and `d_N` (optional; dry by default).

- `food_water`, `faeces_water`, `N_waste_water`
- `water_gain`: food and metabolic water, less faeces and N-waste water. Excludes
    evaporation, drinking, skin uptake and water held in new biomass (see
    `body_water` in [`body_weights`](@ref)).
"""
function water_fluxes(dry, metabolic_water, par)
    (; d_X, d_P) = par
    wet_water(dry_flux, d) = dry_flux * (WET_DENSITY / d - 1)
    food_water = wet_water(dry.food, d_X)
    faeces_water = wet_water(dry.faeces, d_P)
    N_waste_water = wet_water(dry.N_waste, N_waste_dry_density(par))
    water_gain = food_water + metabolic_water - faeces_water - N_waste_water
    return (; food_water, faeces_water, N_waste_water, water_gain)
end

"""
    outputs(result::DEBSolution, t; pressure=1u"atm")
    outputs(result::DEBSolution, ts::AbstractArray; pressure=1u"atm")

Everything known about the organism at time `t`, as a `NamedTuple` with units:

- time `t` and the metabolic state: `E`, `L`, `E_H`, `E_R`, `s_M`
- `L_w`: physical length, `L / del_M`
- weights: `W_V`, `W_E`, `W_R`, `W_s`, `W_w`, `W_d`, `body_water` (see [`body_weights`](@ref))
- powers: `p_A`, `p_C`, `p_S`, `p_G`, `p_J`, `p_R`, `p_D`, ingestion `p_X` and buffer
    draw `p_W` (see [`powers`](@ref))
- `unpaid_maintenance`: the fraction of somatic maintenance paid by shrinking structure
    with [`BufferFirst`](@ref)
- with a [`Stomach`](@ref): `E_s`, and `gut_fullness`, `E_s` over the capacity
- mass fluxes, mol/d: `J_X`, `J_V`, `J_E`, `J_P`, `J_C`, `J_H`, `J_O`, `J_N`
    (see [`mass_fluxes`](@ref))
- heat and free energy, W and W/K (see [`thermodynamics`](@ref))
- gas volumes at body temperature `T` and `pressure`:
    - `O2_consumption`, `CO2_production`: ml/h
    - `respiratory_quotient`: `J_C / -J_O`
    - `metabolic_water`, `N_waste_production`: g/d
    - `food_intake`, `faeces_production`: dry weight, g/d
- water, g/d: `food_water`, `faeces_water`, `N_waste_water` and the net `water_gain`
    (see [`water_fluxes`](@ref)); `food_water` counts continuous feeding `p_X` only
- with [`Spawning`](@ref): `N`, offspring released

Weights, heat, free energy, gases, metabolic water, N-waste and water are those of the
animal as observed, including offspring retained by [`InternalDevelopment`](@ref).
Their share, totalled over the retained offspring, is given with the prefix `offspring_`,
e.g. `offspring_W_w` and `offspring_O2_consumption`: subtract it for the mother alone.
Powers and mass fluxes are the mother's; `reproduction_overhead` is her indirect cost
of reproduction (see [`reproduction_overhead`](@ref)), included in `p_D`, and `offspring_p_D` the retained
offspring's own dissipation (Jusup et al. 2026).

With a vector of times, returns a vector of `NamedTuple`s.
"""
outputs(result::DEBSolution, ts::AbstractArray; kw...) = map(t -> outputs(result, t; kw...), ts)
function outputs(result::DEBSolution, t::Number; pressure=1u"atm")
    t = _strip_time(result, t)
    i = _stage_index(result, t)
    stage = result.stages[i]
    state = to_obj(result.reconstructor, result.solutions[i](t))
    (; behavior, environment, par) = result.mbe
    # The environment as experienced after behaviour, as in the ODE
    _, experienced = rates(Unscaled(), state.behavior, rebuild(stage, nothing), behavior, ode_parameters(Unscaled(), result.mbe), t)
    T = getattime(environment, :temperature, t)
    return outputs(result.mbe.metabolism, stage, state.metabolism, par, experienced, T, t * time_units(result); pressure)
end
function outputs(metabolism::DEBAnimal, stage::AbstractLifeStage, state, par, environment, T, t; pressure=1u"atm")
    p, unpaid_maintenance = powers(metabolism, stage, state, par, environment, ustrip(t))
    # Dissipate the reproduction overhead when the reproduction model says
    overhead = reproduction_overhead(reproduction(metabolism), stage, state, p.p_R, par, environment, ustrip(t))
    p = merge(p, (; p_D=p.p_D - allocation_overhead(allocation(stage), p.p_R, par.κ_R) + overhead))
    J = mass_fluxes(from_food(stage, p), par)
    (; w_X, w_P, mu_X) = par
    molar_volume = Unitful.R * T / pressure       # ideal gas
    own = (; body_weights(state, par)..., observables(J, par, T, molar_volume)...)
    offspring, offspring_powers = offspring_outputs(reproduction(metabolism), state, par, environment, T, t, molar_volume)
    observed = merge(own, map(+, NamedTuple{keys(offspring)}(own), offspring))
    dry = (; food=uconvert(u"g/d", p.p_X / mu_X * w_X), faeces=uconvert(u"g/d", J.J_P * w_P),
        N_waste=observed.N_waste_production)
    return (;
        t, state..., L_w=state.L / par.del_M, p..., unpaid_maintenance,
        reproduction_overhead=overhead,
        stomach_outputs(stomach(metabolism), state, par)..., J..., observed...,
        respiratory_quotient=observed.CO2_production / observed.O2_consumption,
        food_intake=dry.food,
        faeces_production=dry.faeces,
        water_fluxes(dry, observed.metabolic_water, par)...,
        _prefixed(Val(:offspring_), offspring)..., _prefixed(Val(:offspring_), offspring_powers)...,
    )
end

# Heat, free energy, gases at body temperature `T`, metabolic water and N-waste from mass fluxes `J`
function observables(J, par, T, molar_volume)
    thermo = thermodynamics(J, par, T)
    _, w_H2O, _, w_N = par.w_M # molar masses of CO₂, H₂O, O₂, N-waste
    return (;
        heat=uconvert(u"W", thermo.heat),
        free_energy_dissipation=uconvert(u"W", thermo.free_energy_dissipation),
        entropy_production=uconvert(u"W/K", thermo.entropy_production),
        free_energy_storage=uconvert(u"W", thermo.free_energy_storage),
        O2_consumption=uconvert(u"ml/hr", -J.J_O * molar_volume),
        CO2_production=uconvert(u"ml/hr", J.J_C * molar_volume),
        metabolic_water=uconvert(u"g/d", J.J_H * w_H2O),
        N_waste_production=uconvert(u"g/d", J.J_N * w_N),
    )
end

@generated _prefixed(::Val{P}, x::NamedTuple{K}) where {P,K} =
    :(NamedTuple{$(map(k -> Symbol(P, k), K))}(values(x)))

stomach_outputs(::NoStomach, state, par) = (;)
stomach_outputs(st::Stomach, state, par) = (; gut_fullness=state.E_s / stomach_capacity(st, state, par))

# Retained offspring, kept separate from the mother (Jusup et al. 2026): their
# weights and observables, then their dissipation, totalled
offspring_outputs(::AbstractReproduction, state, par, environment, T, t, molar_volume) = (;), (;)
offspring_outputs(r::Spawning, state, par, environment, T, t, molar_volume) =
    offspring_outputs(r.development, state, par, environment, T, t, molar_volume)
offspring_outputs(::Oviparity, state, par, environment, T, t, molar_volume) = (;), (;)
function offspring_outputs(d::InternalDevelopment, state, par, environment, T, t, molar_volume)
    offspring = offspring_state(state)
    TC = getattime(environment, :tempcorrection, ustrip(t))
    supplied = ConstantEnvironment(; tempcorrection=TC, food=supply_level(d, par))
    p = powers(Juvenile(), offspring, par, supplied, nothing)
    # Supply transfers reserve, not food
    J = mass_fluxes(merge(p, (; p_A=zero(p.p_A))), par)
    (; W_w, W_d, body_water) = body_weights(merge(offspring, (; E_R=zero(offspring.E))), par)
    total(x) = state.n_e > 0 ? state.n_e * x : zero(x)
    return map(total, (; W_w, W_d, body_water, observables(J, par, T, molar_volume)...)), (; p_D=total(p.p_D))
end

# Plotting functions, with methods in the Makie extension

"""
    plot_powers(result::DEBSolution; times, against=:t)

Stacked partition of mobilized reserve `p_C` into somatic maintenance `p_S`,
growth `p_G`, maturity maintenance `p_J`, and maturation or reproduction `p_R`,
with assimilation `p_A` as a line. Plotted against time, or against any other
output, e.g. `against=:W_w` for wet weight. Transitions are marked.

Requires a Makie backend, e.g. `using GLMakie`.
"""
function plot_powers end

"""
    plot_powers!(axis, result::DEBSolution; times, against=:t)

Add the power partition to an existing Makie `Axis`, without a legend,
to place it in your own figure layout. See [`plot_powers`](@ref).
"""
function plot_powers! end

"""
    plot_weights!(axis, result::DEBSolution; times)

Add the wet-weight partition to an existing Makie `Axis`, without a legend.
See [`plot_weights`](@ref).
"""
function plot_weights! end

"""
    plot_output!(axis, result::DEBSolution, name; times)

Add one output, or a tuple of outputs with the same units, against time
to an existing Makie `Axis`. See [`outputs`](@ref).
"""
function plot_output! end

"""
    plot_weights(result::DEBSolution; times)

Stacked partition of wet weight `W_w` into structure `W_V`, reserve `W_E`,
reproduction buffer `W_R`, retained offspring and stomach contents `W_s` over time. Transitions are marked.

Requires a Makie backend, e.g. `using GLMakie`.
"""
function plot_weights end

"""
    plot_outputs(result::DEBSolution; times, variables)

The partitions of wet weight and of the powers, then one panel for each of
`variables`, names of [`outputs`](@ref), against time. A tuple of names with
the same units shares a panel, e.g. `(:heat, :free_energy_dissipation)`.
By default: physical length, O₂ consumption, CO₂ production, metabolic water, N-waste,
food intake, faeces, and heat with free energy dissipation.

Requires a Makie backend, e.g. `using GLMakie`.
"""
function plot_outputs end
