abstract type AbstractDEBAnimal <: AbstractDEBOrganism end

# A DEBAnimal has one structure, itself
structures(a::AbstractDEBAnimal) = (a,)
# And no synthesizing units
synthesizingunits(::AbstractDEBAnimal) = ()


has(o::AbstractDEBAnimal, t::Union{AbstractTransition,AbstractLifeStage,Sex}) = has(lifecycle(o), t)
temperatureresponse(model::AbstractDEBAnimal) = model.temperatureresponse

"""
    AbstractConvention

How quantities are computed where MATLAB DEBtool is internally inconsistent.
"""
abstract type AbstractConvention end
"""
    Consistent <: AbstractConvention

Compute all quantities consistently. The default.
"""
struct Consistent <: AbstractConvention end
"""
    MatlabCompatible <: AbstractConvention

Reproduce MATLAB DEBtool add-my-pet predictions, including its inconsistencies:
- male scaled maturities use the female `{p_Am}`.
- males diverging at a shared transition start at the female scaled state, not rescaled to male `z`.
"""
struct MatlabCompatible <: AbstractConvention end

"""
    AbstractDevelopmentDelay

Whether development starts at fertilization, or after a delay
such as delayed implantation or egg dormancy.
"""
abstract type AbstractDevelopmentDelay end
"""
    NoDevelopmentDelay <: AbstractDevelopmentDelay

Development starts at fertilization. The default.
"""
struct NoDevelopmentDelay <: AbstractDevelopmentDelay end
"""
    DevelopmentDelay <: AbstractDevelopmentDelay

Development starts at time `t_0` after fertilization.
The delay is not temperature corrected, as in add-my-pet.
"""
struct DevelopmentDelay <: AbstractDevelopmentDelay end

development_delay(::NoDevelopmentDelay, par) = zero(par.k_M^-1)
development_delay(::DevelopmentDelay, par) = par.t_0

"""
    AbstractDeath

Abstract supertype for when death ends a simulation, given survival `S`.

A new rule defines `death_callback(::Unscaled, rule, died, template)`.
Estimation predicts the mean life span whatever the rule.
"""
abstract type AbstractDeath end
"""
    SurvivalLevel(survival) <: AbstractDeath

Death when survival falls to `survival`.
"""
struct SurvivalLevel{S<:Real} <: AbstractDeath
    survival::S
end
"""
    MedianLifeSpan()

Death when survival falls to 0.5, as in NicheMapR. The default.
"""
MedianLifeSpan() = SurvivalLevel(0.5)
"""
    NoDeath() <: AbstractDeath

No death: the simulation runs to the end of its time span, with survival `S` in the state.
See [`mean_life_span`](@ref).
"""
struct NoDeath <: AbstractDeath end

"""
    DEBAnimal

Animal object specifies lifestages, temperature response,
reproduction and other animal traits and structure.

Model behavior follows from the structure of the `lifecycle`.
`death` is the [`AbstractDeath`](@ref) rule that ends a simulation.
"""
@kwdef struct DEBAnimal{L<:AbstractLifeSequence,TR<:AbstractTemperatureResponse,C<:AbstractConvention,DD<:AbstractDevelopmentDelay,D<:AbstractDeath} <: AbstractDEBAnimal
    lifecycle::L
    temperatureresponse::TR = ArrheniusResponse()
    convention::C = Consistent()
    developmentdelay::DD = NoDevelopmentDelay()
    death::D = MedianLifeSpan()
    # structures::M
    # reserves::E
    # chemicalcomposition::CC
end

lifecycle(model::DEBAnimal) = model.lifecycle
death_rule(model::DEBAnimal) = model.death
convention(model::DEBAnimal) = model.convention
development_delay(model::DEBAnimal, par) = development_delay(model.developmentdelay, par)
transitions(model::DEBAnimal) = transitions(lifecycle(model))
# reproduction(model::DEBAnimal) = model.reproduction
# chemicalcomposition(model::DEBAnimal) = model.chemicalcomposition
# structures(model::DEBAnimal) = model.structures
# reserves(model::DEBAnimal) = model.reserves

# Animal constructors with default lifecycles for the add-my-pet model types
std_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile(),
        Puberty() => Adult(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
stf_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Foetus(),
        Birth() => Juvenile(),
        Puberty() => Adult(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
stx_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Foetus(),
        Birth() => Baby(),
        Weaning() => Juvenile(),
        Puberty() => Adult(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
ssj_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Larva(),
        Onset{Shrinking}() => Larva{Isomorph,NoFeeding}(),
        Metamorphosis{FixedDuration}() => Juvenile(),
        Puberty() => Adult(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
sbp_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile(),
        Puberty() => Adult{NoGrowth,Feeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
abj_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile{V1Morph,Feeding}(),
        Metamorphosis() => Juvenile{Accelerated{Isomorph},Feeding}(),
        Puberty() => Adult{Accelerated{Isomorph},Feeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
abp_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile{V1Morph,Feeding}(),
        Puberty() => Adult{Accelerated{NoGrowth},Feeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
asj_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile(),
        Onset{V1Morph}() => Juvenile{V1Morph,Feeding}(),
        Metamorphosis() => Juvenile{Accelerated{Isomorph},Feeding}(),
        Puberty() => Adult{Accelerated{Isomorph},Feeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
# Insects: the imago does not grow or feed, and reproduces from the buffer.
# With a pupa, the larval instars do not age, so the imago starts afresh.
hep_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Instar{1,V1Morph,Maturing}(),
        Puberty() => Instar{2,Accelerated{Isomorph},Reproducing{BufferDensity}}(),
        Emergence() => Imago{Accelerated{NoGrowth},NoFeeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
hax_animal(;
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Instar{1,V1Morph,Maturing,NoAging}(),
        Puberty() => Instar{2,Accelerated{Isomorph},Reproducing{BufferDensity},NoAging}(),
        Pupation() => Pupa{Accelerated{Isomorph}}(),
        Emergence() => Imago{Accelerated{NoGrowth},NoFeeding}(),
    ),
    kw...
) = DEBAnimal(; lifecycle, kw...)
# The larva reproduces from birth, with `N` instars, by default one that later moults may split
hex_animal(; kw...) = hex_animal(Val{1}(); kw...)
hex_animal(N::Int; kw...) = hex_animal(Val{N}(); kw...)
hex_animal(::Val{N};
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Instar{1,V1Morph,Reproducing{MaximumBufferFraction},NoAging}(),
        ntuple(Val{N-1}()) do n
            Moult{n}() => Instar{n+1,V1Morph,Reproducing{MaximumBufferFraction},NoAging}()
        end...,
        Pupation() => Pupa{Accelerated{Isomorph}}(),
        Emergence() => Imago{Accelerated{NoGrowth},NoFeeding}(),
    ),
    kw...
) where N = DEBAnimal(; lifecycle, kw...)
