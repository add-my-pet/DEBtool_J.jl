"""
    compute_reproduction_rate(estimator, o::DEBAnimal, par, transitions)

Calculates the ultimate reproduction rate in number of offspring per time.

The cost per offspring is determined by the first life stage,
and the energy available by the adult stage that ends at `Ultimate`.
"""
function compute_reproduction_rate(e::AbstractEstimator, o::DEBAnimal, p::NamedTuple, trans::Transitions)
    lc = lifecycle(o)
    compute_reproduction_rate(first_stage(lc), stage_before(lc, Ultimate()), e, o, p, trans)
end
function compute_reproduction_rate(
    first_stage::AbstractLifeStage, adult::Adult, e::AbstractEstimator, model::DEBAnimal, p::NamedTuple, trans::Transitions
)
    (; κ, κ_R, k_J, E_Hp, p_Am) = p
    U_Hp = E_Hp / p_Am # cm^2 d, scaled maturity at puberty
    (; UE0) = initial_scaled_reserve(first_stage, p, trans[Birth()].state.l)
    SC = scaled_mobilisation(morph(adult), p, trans[Ultimate()])
    SR = (1 - κ) * SC - k_J * U_Hp
    return κ_R * SR / UE0
end

# Scaled mobilisation flux p_C/ {p_Am} at ultimate length, with growth
function scaled_mobilisation(::AbstractMorph, p::NamedTuple, ultimate::NamedTuple)
    (; g, f, L_T, L_m) = p
    (; L) = ultimate.derived
    (; s_M) = ultimate.state
    return f * L^2 * (s_M * (g + L_T / L_m) + L / L_m) / (f + g)
end
# Without growth all assimilated reserve is mobilised
function scaled_mobilisation(::Union{NoGrowth,Accelerated{NoGrowth}}, p::NamedTuple, ultimate::NamedTuple)
    (; f) = p
    (; L) = ultimate.derived
    (; s_M) = ultimate.state
    return f * s_M * L^2
end

"""
    gestation(model::DEBAnimal, pars::NamedTuple, τ_b, TC)

Calculate gestation time given scaled time to birth and temperature,
including any development delay.
"""
gestation(model::DEBAnimal, pars::NamedTuple, τ_b, TC) =
    development_delay(model, pars) + τ_b / pars.k_M / TC  # d, gestation time at f and T

"""
    cumulative_reproduction(o::DEBAnimal, pars, transitions::Transitions, τ)

Number of offspring produced up to scaled age `τ`, from the reproduction
buffer `v_R` (scaled like maturity) accumulated by the stage ODE.
"""
function cumulative_reproduction(o::DEBAnimal, pars, transitions::Transitions, τ)
    (; κ_R, maturity_scale, p_Am) = pars
    (; UE0) = initial_scaled_reserve(first_stage(lifecycle(o)), pars, transitions[Birth()].state.l)
    v_R = at_scaled_state((stage, state, τ) -> state.v_R, o, pars, transitions, TimeThreshold(τ))
    return κ_R * v_R / (maturity_scale * p_Am * UE0)
end
