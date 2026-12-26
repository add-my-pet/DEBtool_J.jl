# Outputs derived from the simulated state: powers, mass fluxes, weights,
# heat and entropy, and unit-converted respiration, water and waste.

"""
    powers(stage, state, par, environment, t)

The powers (J/d) at time `t`, from the same calculation as the ODE:

- `p_A`: assimilation from food
- `p_F`: reserve supplied to a foetus by its mother, zero in other stages
- `p_C`: mobilisation
- `p_S`: somatic maintenance
- `p_G`: growth, `κ p_C - p_S`
- `p_J`: maturity maintenance
- `p_R`: maturation or reproduction, `(1 - κ) p_C - p_J`
- `p_D`: dissipation, `p_S + p_J + p_R` while maturing,
    `p_S + p_J + (1 - κ_R) p_R` once reproducing

See [`allocated_powers`](@ref).
"""
function powers(stage::AbstractLifeStage, state, par, environment, t)
    TC = getattime(environment, :tempcorrection, t)
    food = getattime(environment, :food, t)
    (; p_A, p_F, p_C, p_S, p_J) = stage_powers(stage, state, par, TC, food, growth(stage, state, par, TC, food))
    (; p_G, p_R, p_D) = allocated_powers(stage, p_C, p_S, p_J, par.κ, par.κ_R)
    return (; p_A, p_F, p_C, p_S, p_G, p_J, p_R, p_D)
end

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

"""
    body_weights(state, par)

Wet and dry weight of the body and its parts, from the state.
Wet weights are volumes times `WET_WEIGHT_DENSITY` (1 g/cm³, as in add-my-pet).
Reserve and reproduction buffer take their volume from their dry mass at density `d_E`.

- `W_V`, `W_E`, `W_R`: wet weight of structure, reserve and reproduction buffer
- `W_w`: total wet weight
- `W_d`: total dry weight
"""
function body_weights(state, par)
    (; L, E, E_R) = state
    (; d_V, w_E, mu_E) = par
    V = L^3
    W_V = V * WET_WEIGHT_DENSITY
    W_E = reserve_wet_weight(E, par)
    W_R = reserve_wet_weight(E_R, par)
    W_w = W_V + W_E + W_R
    W_d = d_V * V + (E + E_R) * w_E / mu_E
    return (; W_V, W_E, W_R, W_w, W_d)
end

"""
    outputs(stage::StageSolution, t; pressure=1u"atm")
    outputs(result::DEBSolution, ts::AbstractVector; pressure=1u"atm")

Everything known about the organism at time `t` in a stage, as a `NamedTuple` with units:

- time `t` and the metabolic state: `E`, `L`, `E_H`, `E_R`, `s_M`
- weights: `W_V`, `W_E`, `W_R`, `W_w`, `W_d` (see [`body_weights`](@ref))
- powers: `p_A`, `p_F`, `p_C`, `p_S`, `p_G`, `p_J`, `p_R`, `p_D` (see [`powers`](@ref))
- mass fluxes, mol/d: `J_X`, `J_V`, `J_E`, `J_P`, `J_C`, `J_H`, `J_O`, `J_N`
    (see [`mass_fluxes`](@ref))
- heat and free energy, W and W/K (see [`thermodynamics`](@ref))
- gas volumes at body temperature `T` and `pressure`:
    - `O2_consumption`, `CO2_production`: ml/h
    - `respiratory_quotient`: `J_C / -J_O`
    - `metabolic_water`, `N_waste_production`: g/d
    - `food_intake`, `faeces_production`: dry weight, g/d

With a whole simulation and a vector of times, returns a vector of `NamedTuple`s,
each from the stage the time falls in.
"""
outputs(result::DEBSolution, ts::AbstractVector; kw...) =
    _by_stage((s, ts) -> map(t -> outputs(s, t; kw...), ts), result, ts)
function outputs(s::StageSolution, t::Number; pressure=1u"atm")
    t = _strip_time(s, t)
    state = s(t)
    (; behavior, environment, par) = s.mbe
    # The environment as experienced after behaviour, as in the ODE
    _, experienced = rates(Unscaled(), state.behavior, rebuild(s.stage, nothing), behavior, s.mbe, t)
    T = getattime(environment, :temperature, t)
    return outputs(s.stage, state.metabolism, par, experienced, T, t * time_units(s); pressure)
end
function outputs(stage::AbstractLifeStage, state, par, environment, T, t; pressure=1u"atm")
    p = powers(stage, state, par, environment, ustrip(t))
    J = mass_fluxes(p, par)
    thermo = thermodynamics(J, par, T)
    (; w_X, w_P, w_M) = par
    molar_volume = Unitful.R * T / pressure       # ideal gas
    _, w_H2O, _, w_N = w_M # molar masses of CO₂, H₂O, O₂, N-waste
    return (;
        t, state..., body_weights(state, par)..., p..., J...,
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
