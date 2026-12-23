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

Wet and dry weight of the body and its parts, from the state.
Wet weights assume a wet density of 1 g/cm³ and the same water content in
structure, reserve and reproduction buffer, as in add-my-pet.

- `W_V`, `W_E`, `W_R`: wet weight of structure, reserve and reproduction buffer
- `W_w`: total wet weight
- `W_d`: total dry weight
"""
function body_weights(state, par)
    (; L, E, E_R) = state
    (; d_V, d_E, w_E, mu_E) = par
    V = L^3
    W_V = V * WET_DENSITY
    W_E = E * w_E / (mu_E * d_E) * WET_DENSITY
    W_R = E_R * w_E / (mu_E * d_E) * WET_DENSITY
    W_w = W_V + W_E + W_R
    W_d = d_V * V + (E + E_R) * w_E / mu_E
    return (; W_V, W_E, W_R, W_w, W_d)
end

"""
    outputs(result::DEBSolution, t; pressure=1u"atm")
    outputs(result::DEBSolution, ts::AbstractArray; pressure=1u"atm")

Everything known about the organism at time `t`, as a `NamedTuple` with units:

- time `t` and the metabolic state: `E`, `L`, `E_H`, `E_R`, `s_M`
- `L_w`: physical length, `L / del_M`
- weights: `W_V`, `W_E`, `W_R`, `W_w`, `W_d` (see [`body_weights`](@ref))
- powers: `p_A`, `p_C`, `p_S`, `p_G`, `p_J`, `p_R`, `p_D` (see [`powers`](@ref))
- mass fluxes, mol/d: `J_X`, `J_V`, `J_E`, `J_P`, `J_C`, `J_H`, `J_O`, `J_N`
    (see [`mass_fluxes`](@ref))
- heat and free energy, W and W/K (see [`thermodynamics`](@ref))
- gas volumes at body temperature `T` and `pressure`:
    - `O2_consumption`, `CO2_production`: ml/h
    - `respiratory_quotient`: `J_C / -J_O`
    - `metabolic_water`, `N_waste_production`: g/d
    - `food_intake`, `faeces_production`: dry weight, g/d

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
    _, experienced = rates(Unscaled(), state.behavior, rebuild(stage, nothing), behavior, result.mbe, t)
    T = getattime(environment, :temperature, t)
    return outputs(stage, state.metabolism, par, experienced, T, t * time_units(result); pressure)
end
function outputs(stage::AbstractLifeStage, state, par, environment, T, t; pressure=1u"atm")
    p = powers(stage, state, par, environment, ustrip(t))
    J = mass_fluxes(from_food(stage, p), par)
    thermo = thermodynamics(J, par, T)
    (; w_X, w_P, w_M) = par
    molar_volume = Unitful.R * T / pressure       # ideal gas
    _, w_H2O, _, w_N = w_M # molar masses of CO₂, H₂O, O₂, N-waste
    return (;
        t, state..., L_w=state.L / par.del_M, body_weights(state, par)..., p..., J...,
        heat=uconvert(u"W", thermo.heat),
        free_energy_dissipation=uconvert(u"W", thermo.free_energy_dissipation),
        entropy_production=uconvert(u"W/K", thermo.entropy_production),
        free_energy_storage=uconvert(u"W", thermo.free_energy_storage),
        O2_consumption=uconvert(u"ml/hr", -J.J_O * molar_volume),
        CO2_production=uconvert(u"ml/hr", J.J_C * molar_volume),
        respiratory_quotient=J.J_C / -J.J_O,
        metabolic_water=uconvert(u"g/d", J.J_H * w_H2O),
        N_waste_production=uconvert(u"g/d", J.J_N * w_N),
        food_intake=uconvert(u"g/d", -J.J_X * w_X),
        faeces_production=uconvert(u"g/d", J.J_P * w_P),
    )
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

Stacked partition of wet weight `W_w` into structure `W_V`, reserve `W_E` and
reproduction buffer `W_R` over time. Transitions are marked.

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
