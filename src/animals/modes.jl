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
- element molar masses are rounded to integers (C 12, H 1, O 16, N 14 g/mol).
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
    DEBAnimal

Animal object specifies lifestages, temperature response,
reproduction and other animal traits and structure.

Model behavior follows from the structure of the `lifecycle`.

# Keywords

- `lifecycle`: the life stages and transitions.
- `temperatureresponse`: an `AbstractTemperatureResponse`, `ArrheniusResponse()` by default.
- `convention`: `Consistent()` or `MatlabCompatible()`.
- `developmentdelay`: `DevelopmentDelay()` delays the start of development by `t_0`.
    `NoDevelopmentDelay()` by default.
- `reproduction`: how the reproduction buffer becomes offspring, see
    [`AbstractReproduction`](@ref). `BufferReproduction()` by default.
- `food`: what the environment's `food` is, see [`AbstractFood`](@ref).
    `ScaledFood()` by default.
- `stomach`: whether food is stored before assimilation, see [`AbstractStomach`](@ref).
    `NoStomach()` by default.
- `starvation`: what pays maintenance when mobilization cannot, see
    [`AbstractStarvation`](@ref). `NoStarvationRule()` by default.
"""
@kwdef struct DEBAnimal{L<:AbstractLifeSequence,TR<:AbstractTemperatureResponse,C<:AbstractConvention,DD<:AbstractDevelopmentDelay,
    R<:AbstractReproduction,F<:AbstractFood,S<:AbstractStomach,ST<:AbstractStarvation} <: AbstractDEBAnimal
    lifecycle::L
    temperatureresponse::TR = ArrheniusResponse()
    convention::C = Consistent()
    developmentdelay::DD = NoDevelopmentDelay()
    reproduction::R = BufferReproduction()
    food::F = ScaledFood()
    stomach::S = NoStomach()
    starvation::ST = NoStarvationRule()
    # structures::M
    # reserves::E
    # chemicalcomposition::CC
end

lifecycle(model::DEBAnimal) = model.lifecycle
convention(model::DEBAnimal) = model.convention
development_delay(model::DEBAnimal, par) = development_delay(model.developmentdelay, par)
transitions(model::DEBAnimal) = transitions(lifecycle(model))
reproduction(model::DEBAnimal) = model.reproduction
food_model(model::DEBAnimal) = model.food
stomach(model::DEBAnimal) = model.stomach
starvation(model::DEBAnimal) = model.starvation

# The parts of an animal that its rates read, without its life cycle
@kwdef struct RateComponents{F<:AbstractFood,S<:AbstractStomach,ST<:AbstractStarvation,R<:AbstractReproduction}
    food::F = ScaledFood()
    stomach::S = NoStomach()
    starvation::ST = NoStarvationRule()
    reproduction::R = BufferReproduction()
end
RateComponents(model::DEBAnimal) =
    RateComponents(food_model(model), stomach(model), starvation(model), reproduction(model))
food_model(c::RateComponents) = c.food
stomach(c::RateComponents) = c.stomach
starvation(c::RateComponents) = c.starvation
reproduction(c::RateComponents) = c.reproduction

# Parameters the rates of the components read, beyond those of the animal's own rates
component_parameters(c::RateComponents, par) = merge(
    map(component -> parameter_subset(par, component_parameter_names(component)),
        (c.food, c.stomach, c.starvation, c.reproduction))...)
parameter_subset(par, names) = NamedTuple{names}(map(name -> getproperty(par, name), names))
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
# Insects: the imago does not grow or feed, and reproduces from the buffer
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
        Birth() => Instar{1,V1Morph,Maturing}(),
        Puberty() => Instar{2,Accelerated{Isomorph},Reproducing{BufferDensity}}(),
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
        Birth() => Instar{1,V1Morph,Reproducing{MaximumBufferFraction}}(),
        ntuple(Val{N-1}()) do n
            Moult{n}() => Instar{n+1,V1Morph,Reproducing{MaximumBufferFraction}}()
        end...,
        Pupation() => Pupa{Accelerated{Isomorph}}(),
        Emergence() => Imago{Accelerated{NoGrowth},NoFeeding}(),
    ),
    kw...
) where N = DEBAnimal(; lifecycle, kw...)
