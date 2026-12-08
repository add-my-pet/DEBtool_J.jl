# Rate components shared by the scaled and unscaled ODEs,
# dispatching on the morph and feeding of the life stage.

# Food available to a stage, from environmental food `f`.
# A foetus is supplied by the mother at the maximum rate.
stage_food(::Foetus, f) = oneunit(f)
stage_food(stage::AbstractLifeStage, f) = stage_food(feeding(stage), f)
stage_food(::Feeding, f) = f
stage_food(::NoFeeding, f) = zero(f)

# Scaled food supply from the mother to a foetus: unlimited by default
foetal_supply(par) = haskey(par, :s_F) ? par.s_F : 1e10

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
maturity_threshold(::MaturityLevel, par) = par.E_Hs
maturity_threshold(::Weaning, par) = par.E_Hx
maturity_threshold(::Metamorphosis, par) = par.E_Hj
maturity_threshold(::Puberty, par) = par.E_Hp
maturity_threshold(::Emergence, par) = par.E_He
scaled_maturity_threshold(::Birth, par) = par.v_Hb
scaled_maturity_threshold(::MaturityLevel, par) = par.v_Hs
scaled_maturity_threshold(::Weaning, par) = par.v_Hx
scaled_maturity_threshold(::Metamorphosis, par) = par.v_Hj
scaled_maturity_threshold(::Puberty, par) = par.v_Hp
scaled_maturity_threshold(::Emergence, par) = par.v_He

# Ratio of squared lengths at the end and start of an instar, parameters `s_1`, `s_2`...
@generated moult_ratio(::Moult{N}, par) where N = :(par.$(Symbol(:s_, N)))

# Scaled reproduction buffer density `v_R / l^3` that ends a reproducing stage:
# `v_Rj` (from E_Rj), or a fraction `s_j` of the maximum for a larva accelerating from birth
scaled_buffer_threshold(par, l_b) = haskey(par, :v_Rj) ? par.v_Rj : _max_buffer_fraction(par, l_b)
function _max_buffer_fraction(par, l_b)
    (; s_j, g) = par
    return s_j * (1 + l_b / g) / (1 - l_b)
end

"""
    AbstractEndCondition

What ends a life stage, as a threshold on a state variable.
`distance(condition, state)` crosses zero at the end of the stage.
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

# Moults happen at a length ratio from the start of the instar,
# otherwise the allocation of the stage defines what ends it
scaled_end_condition(stage, tr::Moult, par, trans, start) =
    LengthThreshold(start.l * sqrt(moult_ratio(tr, par)))
scaled_end_condition(stage, tr::AbstractTransition, par, trans, start) =
    scaled_end_condition(allocation(stage), tr, par, trans, start)
scaled_end_condition(::Maturing, tr::AbstractTransition, par, trans, start) =
    MaturityThreshold(scaled_maturity_threshold(tr, par))
scaled_end_condition(::Reproducing, tr::AbstractTransition, par, trans, start) =
    BufferDensityThreshold(scaled_buffer_threshold(par, trans[Birth()].state.l))

end_condition(stage, tr::Moult, par, trans, start) =
    LengthThreshold(start.L * sqrt(moult_ratio(tr, par)))
end_condition(stage, tr::AbstractTransition, par, trans, start) =
    end_condition(allocation(stage), tr, par, trans, start)
end_condition(::Maturing, tr::AbstractTransition, par, trans, start) =
    MaturityThreshold(maturity_threshold(tr, par))
function end_condition(::Reproducing, tr::AbstractTransition, par, trans, start)
    (; κ, g, E_G, L_m) = par
    v_Rj = scaled_buffer_threshold(par, trans[Birth()].L / L_m)
    # Unscale v_R / l^3 to [E_R]
    return BufferDensityThreshold(v_Rj * (1 - κ) * E_G / κ)
end

distance(c::MaturityThreshold, state::NamedTuple{K}) where K =
    :v_H in K ? c.val - state.v_H : ustrip(c.val - state.E_H)
distance(c::LengthThreshold, state::NamedTuple{K}) where K =
    :l in K ? c.val - state.l : ustrip(c.val - state.L)
distance(c::BufferDensityThreshold, state::NamedTuple{K}) where K =
    :v_R in K ? c.val - state.v_R / state.l^3 : ustrip(c.val - state.E_R / state.L^3)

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
