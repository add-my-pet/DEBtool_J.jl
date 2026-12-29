# Rate components shared by the scaled and unscaled ODEs,
# dispatching on the morph and feeding of the life stage.

# Food available to a stage, from environmental food `f`.
# A foetus is supplied by the mother at the maximum rate.
stage_food(::Foetus, f) = oneunit(f)
stage_food(stage::AbstractLifeStage, f) = stage_food(feeding(stage), f)
stage_food(::Feeding, f) = f
stage_food(::NoFeeding, f) = zero(f)

# Scaled food supply from the mother to a foetus, very large for unlimited supply,
# as in add-my-pet unless `s_F` is given
foetal_supply(par) = get(par, :s_F, 1e10)

# Specific growth rate `r` of a morph, from the rate of an isomorph
growth_rate(::AbstractMorph, r) = r
growth_rate(::NoGrowth, r) = zero(r)
growth_rate(::Accelerated{M}, r) where M = growth_rate(M(), r)

# Acceleration factor is proportional to length in V1-morphs, and fixed otherwise
d_acceleration(::V1Morph, s_M, r) = s_M * r / 3
d_acceleration(::AbstractMorph, s_M, r) = zero(s_M * r)

# The 1 - κ fraction of mobilized reserve, net of maturity maintenance,
# goes to maturity or to the reproduction buffer
to_maturity(stage::AbstractLifeStage, flux) = to_maturity(allocation(stage), flux)
to_maturity(::Maturing, flux) = flux
to_maturity(::Reproducing, flux) = zero(flux)
to_reproduction(stage::AbstractLifeStage, flux) = to_reproduction(allocation(stage), flux)
to_reproduction(::Maturing, flux) = zero(flux)
to_reproduction(::Reproducing, flux) = flux

# Maturity thresholds at transitions, unscaled and scaled
maturity_parameter(::Hatch) = :E_Hh
maturity_parameter(::Birth) = :E_Hb
maturity_parameter(::Onset{V1Morph}) = :E_Hs
maturity_parameter(::Onset{Shrinking}) = :E_Hs
maturity_parameter(::Settlement) = :E_Hs
maturity_parameter(::Weaning) = :E_Hx
maturity_parameter(::Metamorphosis{MaturityLevel}) = :E_Hj
maturity_parameter(::Puberty) = :E_Hp
maturity_parameter(::Emergence) = :E_He
# Transitions not at a maturity threshold, e.g. Death
maturity_parameter(::AbstractTransition) = nothing
# Male thresholds, used where males have their own
maturity_parameter(::Male{<:Hatch}) = :E_Hhm
maturity_parameter(::Male{<:Birth}) = :E_Hbm
maturity_parameter(::Male{<:Onset{V1Morph}}) = :E_Hsm
maturity_parameter(::Male{<:Onset{Shrinking}}) = :E_Hsm
maturity_parameter(::Male{<:Settlement}) = :E_Hsm
maturity_parameter(::Male{<:Weaning}) = :E_Hxm
maturity_parameter(::Male{<:Metamorphosis{MaturityLevel}}) = :E_Hjm
maturity_parameter(::Male{<:Puberty}) = :E_Hpm
maturity_parameter(::Male{<:Emergence}) = :E_Hem
maturity_parameter(::Male) = nothing
maturity_threshold(::Unscaled, tr, par) = getproperty(par, maturity_parameter(tr))
maturity_threshold(::Scaled, tr, par) = scaled_maturity(maturity_threshold(Unscaled(), tr, par), par)

# Durations of the stage before a transition, e.g. shrinking before metamorphosis
duration_parameter(::Metamorphosis{FixedDuration}) = :t_sj
# Transitions not after a fixed duration
duration_parameter(::AbstractTransition) = nothing
transition_duration(tr, par) = getproperty(par, duration_parameter(tr))

# Ratio of squared lengths at the end and start of instar `N`, from the tuple of instar stress coefficients `s_n`
moult_ratio(::Moult{N}, par) where N = par.s_n[N]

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
a length ratio for moults, a duration for `Metamorphosis{FixedDuration}`,
otherwise the allocation of the stage, `Maturing()` or `Reproducing()`.
"""
end_trigger(stage, tr::Moult) = LengthRatio()
end_trigger(stage, tr::Metamorphosis{FixedDuration}) = FixedDuration()
end_trigger(stage, tr::AbstractTransition) = end_trigger(stage)
end_trigger(stage::AbstractLifeStage) = allocation(stage)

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

end_condition(s::AbstractScaling, stage, tr, par, trans, start) =
    end_condition(s, end_trigger(stage, tr), stage, tr, par, trans, start)

# `start` holds the `state` and scaled time `τ` at the start of the stage
end_condition(::Scaled, ::LengthRatio, stage, tr, par, trans, start) =
    LengthThreshold(start.state.l * sqrt(moult_ratio(tr, par)))
# The duration is at T_ref, so it is temperature corrected with the scaled times.
# Different to MATLAB, which adds `t_sj` to corrected ages without correcting it, a bug.
end_condition(::Scaled, ::FixedDuration, stage, tr, par, trans, start) =
    TimeThreshold(start.τ + transition_duration(tr, par) * par.k_M)
end_condition(s::AbstractScaling, ::Maturing, stage, tr, par, trans, start) =
    MaturityThreshold(maturity_threshold(s, tr, par))
end_condition(::Scaled, a::Reproducing, stage, tr, par, trans, start) =
    BufferDensityThreshold(scaled_buffer_threshold(a, par, trans[Birth()].state.l))

# `start` holds the `state` and time `t` at the start of the stage
end_condition(::Unscaled, ::LengthRatio, stage, tr, par, trans, start) =
    LengthThreshold(start.state.L * sqrt(moult_ratio(tr, par)))
# Bug: the duration is at T_ref but is not temperature corrected here, as in MATLAB.
# The scaled version corrects it.
end_condition(::Unscaled, ::FixedDuration, stage, tr, par, trans, start) =
    TimeThreshold(start.t + ustrip(u"d", transition_duration(tr, par)))
function end_condition(::Unscaled, a::Reproducing, stage, tr, par, trans, start)
    (; κ, E_G, L_m) = par
    v_Rj = scaled_buffer_threshold(a, par, trans[Birth()].state.L / L_m)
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
stage_entry(::AbstractScaling, stage::AbstractLifeStage, state, par) = state
function stage_entry(::Scaled, stage::Pupa, state, par)
    (; κ, κ_V) = par
    u_E = state.u_E + κ * κ_V * state.l^3
    return merge(state, (; v_H=zero(state.v_H), u_E, l=FERTILISATION_SCALED_LENGTH))
end
function stage_entry(::Unscaled, stage::Pupa, state, par)
    (; κ_V, E_G, L_m) = par
    E = state.E + κ_V * E_G * state.L^3
    return merge(state, (; E_H=zero(state.E_H), E, L=FERTILISATION_SCALED_LENGTH * L_m))
end
