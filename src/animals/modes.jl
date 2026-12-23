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
    DEBAnimal

Animal object specifies lifestages, temperature response,
reproduction and other animal traits and structure.

Model behavior follows from the structure of the `lifecycle`.
"""
@kwdef struct DEBAnimal{L<:AbstractLifeSequence,TR<:AbstractTemperatureResponse,C<:AbstractConvention,DD<:AbstractDevelopmentDelay} <: AbstractDEBAnimal
    lifecycle::L
    temperatureresponse::TR = ArrheniusResponse()
    convention::C = Consistent()
    developmentdelay::DD = NoDevelopmentDelay()
    # structures::M
    # reserves::E
    # chemicalcomposition::CC
end

lifecycle(model::DEBAnimal) = model.lifecycle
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

# Display

"""
    amp_code(mode::Mode)

The add-my-pet model type code of `mode`, such as `:std` or `:abj`, or `nothing` if it has none.
"""
amp_code(m::Mode) = findfirst(==(m), (; std=std(), stf=stf(), stx=stx(), ssj=ssj(), sbp=sbp(),
    abj=abj(), abp=abp(), asj=asj(), hep=hep(), hex=hex(), hax=hax()))
# TODO this doesn't generalise well, maybe make a lookup table somewhere

function Base.show(io::IO, m::Mode)
    print(io, nameof(typeof(m)), "(")
    join(io, (_showname(getfield(m, f)) for f in fieldnames(typeof(m))), ", ")
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", m::Mode)
    print(io, nameof(typeof(m)), " mode")
    code = amp_code(m)
    isnothing(code) || print(io, " (AmP type ", code, ")")
    fields = fieldnames(typeof(m))
    isempty(fields) && return
    width = maximum(textwidth ∘ string, fields)
    for f in fields
        print(io, "\n  ", rpad(string(f), width), " = ", _showname(getfield(m, f)))
    end
end

function Base.show(io::IO, a::DEBAnimal)
    print(io, "DEBAnimal(mode=", mode(a), ", lifecycle=", lifecycle(a),
        ", temperatureresponse=", a.temperatureresponse, ")")
end
function Base.show(io::IO, ::MIME"text/plain", a::DEBAnimal)
    lc = lifecycle(a)
    code = amp_code(mode(a))
    print(io, "DEBAnimal")
    isnothing(code) || print(io, " (AmP type ", code, ")")
    print(io, "\n  mode:                ", mode(a))
    print(io, "\n  temperatureresponse: ", a.temperatureresponse)
    n = length(lc)
    print(io, "\n  lifecycle:           ", n, n == 1 ? " stage" : " stages")
    n == 0 || _show_stages(io, lc, "    ")
end
