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

# Adults invest in reproduction instead of maturity
to_maturity(::Adult, flux) = zero(flux)
to_maturity(::AbstractLifeStage, flux) = flux
to_reproduction(::Adult, flux) = flux
to_reproduction(::AbstractLifeStage, flux) = zero(flux)

# Maturity thresholds at transitions, unscaled and scaled
maturity_threshold(::Birth, par) = par.E_Hb
maturity_threshold(::MaturityLevel, par) = par.E_Hs
maturity_threshold(::Weaning, par) = par.E_Hx
maturity_threshold(::Metamorphosis, par) = par.E_Hj
maturity_threshold(::Puberty, par) = par.E_Hp
scaled_maturity_threshold(::Birth, par) = par.v_Hb
scaled_maturity_threshold(::MaturityLevel, par) = par.v_Hs
scaled_maturity_threshold(::Weaning, par) = par.v_Hx
scaled_maturity_threshold(::Metamorphosis, par) = par.v_Hj
scaled_maturity_threshold(::Puberty, par) = par.v_Hp
