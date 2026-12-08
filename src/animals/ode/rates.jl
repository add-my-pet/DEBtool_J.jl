# Rate components shared by the scaled and unscaled ODEs,
# dispatching on the morph and feeding of the life stage.

# Food available to a stage, from environmental food `f`.
# A foetus is supplied by the mother at the maximum rate.
stage_food(::Foetus, f) = oneunit(f)
stage_food(stage::AbstractLifeStage, f) = stage_food(feeding(stage), f)
stage_food(::Feeding, f) = f
stage_food(::NoFeeding, f) = zero(f)

# Scaled food supply from the mother to a foetus, very large for unlimited supply
foetal_supply(par) = par.s_F

# Specific growth rate `r` of a morph, from the rate of an isomorph
growth_rate(::AbstractMorph, r) = r
growth_rate(::NoGrowth, r) = zero(r)
growth_rate(::Accelerated{M}, r) where M = growth_rate(M(), r)

# Acceleration factor is proportional to length in V1-morphs, and fixed otherwise
d_acceleration(::V1Morph, s_M, r) = s_M * r / 3
d_acceleration(::AbstractMorph, s_M, r) = zero(s_M * r)

# The 1 - κ fraction of mobilised reserve, net of maturity maintenance,
# goes to maturity or to the reproduction buffer
to_maturity(stage::AbstractLifeStage, flux) = to_maturity(allocation(stage), flux)
to_maturity(::Maturing, flux) = flux
to_maturity(::Reproducing, flux) = zero(flux)
to_reproduction(stage::AbstractLifeStage, flux) = to_reproduction(allocation(stage), flux)
to_reproduction(::Maturing, flux) = zero(flux)
to_reproduction(::Reproducing, flux) = flux

# Maturity thresholds at transitions, unscaled and scaled
maturity_threshold(::Birth, par) = par.E_Hb
maturity_threshold(::Onset{V1Morph}, par) = par.E_Hs
maturity_threshold(::Onset{Metamorphosis}, par) = par.E_Hs
maturity_threshold(::Weaning, par) = par.E_Hx
maturity_threshold(::Completion{V1Morph}, par) = par.E_Hj
maturity_threshold(::Puberty, par) = par.E_Hp
maturity_threshold(::Emergence, par) = par.E_He
scaled_maturity_threshold(::Birth, par) = par.v_Hb
scaled_maturity_threshold(::Onset{V1Morph}, par) = par.v_Hs
scaled_maturity_threshold(::Onset{Metamorphosis}, par) = par.v_Hs
scaled_maturity_threshold(::Weaning, par) = par.v_Hx
scaled_maturity_threshold(::Completion{V1Morph}, par) = par.v_Hj
scaled_maturity_threshold(::Puberty, par) = par.v_Hp
scaled_maturity_threshold(::Emergence, par) = par.v_He

# Duration of a metamorphosis stage
stage_duration(::Metamorphosis, par) = par.t_sj

# Ratio of squared lengths at the end and start of an instar, parameters `s_1`, `s_2`...
@generated moult_ratio(::Moult{N}, par) where N = :(par.$(Symbol(:s_, N)))

# Scaled reproduction buffer density `v_R / l^3` that ends a reproducing stage, from `E_Rj`
scaled_buffer_threshold(::Reproducing{BufferDensity}, par, l_b) =
    par.κ / (1 - par.κ) * par.E_Rj / par.E_G
# Fraction `s_j` of the maximum for a larva reproducing from birth
function scaled_buffer_threshold(::Reproducing{MaximumBufferFraction}, par, l_b)
    (; s_j, g) = par
    return s_j * (1 + l_b / g) / (1 - l_b)
end

"""
    end_trigger(stage, transition)

What kind of threshold ends a life stage:
a length ratio for moults, a duration for metamorphosis,
otherwise the allocation of the stage, `Maturing()` or `Reproducing()`.
"""
end_trigger(stage, tr::Moult) = LengthRatio()
end_trigger(stage, tr::AbstractTransition) = end_trigger(stage)
end_trigger(stage::Metamorphosis) = FixedDuration()
end_trigger(stage::AbstractLifeStage) = allocation(stage)

struct LengthRatio end
struct FixedDuration end

"""
    AbstractEndCondition

What ends a life stage, as a threshold on a state variable or time.
`distance(condition, state, t)` crosses zero at the end of the stage.
"""
abstract type AbstractEndCondition end
struct MaturityThreshold{T} <: AbstractEndCondition
    val::T
end
struct LengthThreshold{T} <: AbstractEndCondition
    val::T
end
struct BufferDensityThreshold{T} <: AbstractEndCondition
    val::T
end
struct TimeThreshold{T} <: AbstractEndCondition
    val::T
end

# `start` holds the `state` and scaled time `τ` at the start of the stage
scaled_end_condition(stage, tr, par, trans, start) =
    scaled_end_condition(end_trigger(stage, tr), stage, tr, par, trans, start)
scaled_end_condition(::LengthRatio, stage, tr, par, trans, start) =
    LengthThreshold(start.state.l * sqrt(moult_ratio(tr, par)))
scaled_end_condition(::FixedDuration, stage, tr, par, trans, start) =
    TimeThreshold(start.τ + stage_duration(stage, par) * par.k_M)
scaled_end_condition(::Maturing, stage, tr, par, trans, start) =
    MaturityThreshold(scaled_maturity_threshold(tr, par))
scaled_end_condition(a::Reproducing, stage, tr, par, trans, start) =
    BufferDensityThreshold(scaled_buffer_threshold(a, par, trans[Birth()].state.l))

# `start` holds the `state` and time `t` at the start of the stage
end_condition(stage, tr, par, trans, start) =
    end_condition(end_trigger(stage, tr), stage, tr, par, trans, start)
end_condition(::LengthRatio, stage, tr, par, trans, start) =
    LengthThreshold(start.state.L * sqrt(moult_ratio(tr, par)))
# TODO: the duration is at T_ref, so should be in physiological time
end_condition(::FixedDuration, stage, tr, par, trans, start) =
    TimeThreshold(start.t + ustrip(u"d", stage_duration(stage, par)))
end_condition(::Maturing, stage, tr, par, trans, start) =
    MaturityThreshold(maturity_threshold(tr, par))
function end_condition(a::Reproducing, stage, tr, par, trans, start)
    (; κ, E_G, L_m) = par
    v_Rj = scaled_buffer_threshold(a, par, trans[Birth()].L / L_m)
    # Unscale v_R / l^3 to [E_R]
    return BufferDensityThreshold(v_Rj * (1 - κ) * E_G / κ)
end

distance(c::MaturityThreshold, state::NamedTuple{K}, t) where K =
    :v_H in K ? c.val - state.v_H : ustrip(c.val - state.E_H)
distance(c::LengthThreshold, state::NamedTuple{K}, t) where K =
    :l in K ? c.val - state.l : ustrip(c.val - state.L)
distance(c::BufferDensityThreshold, state::NamedTuple{K}, t) where K =
    :v_R in K ? c.val - state.v_R / state.l^3 : ustrip(c.val - state.E_R / state.L^3)
distance(c::TimeThreshold, state, t) = c.val - t

# Changes to the state on entering a stage.
# Larval structure becomes pupal reserve with efficiency κ_V,
# the imago structure grows from zero, and maturity restarts.
scaled_stage_entry(stage::AbstractLifeStage, state, par) = state
function scaled_stage_entry(stage::Pupa, state, par)
    (; κ, κ_V) = par
    u_E = state.u_E + κ * κ_V * state.l^3
    return merge(state, (; v_H=zero(state.v_H), u_E, l=FERTILISATION_SCALED_LENGTH))
end
stage_entry(stage::AbstractLifeStage, state, par) = state
function stage_entry(stage::Pupa, state, par)
    (; κ_V, E_G, L_m) = par
    E = state.E + κ_V * E_G * state.L^3
    return merge(state, (; E_H=zero(state.E_H), E, L=FERTILISATION_SCALED_LENGTH * L_m))
end
