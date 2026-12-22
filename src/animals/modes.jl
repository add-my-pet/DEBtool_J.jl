# Modes

# TODO: these act as markers for the life sequence,
# and are used in function dispatch.
# Its not clear if they will be needed in the long term in this form.
abstract type Mode end
# std
struct Standard <: Mode end
abstract type AbstractStandardFoetalMode <: Mode end
# stf
struct StandardFoetal <: AbstractStandardFoetalMode end
# stx
struct StandardFoetalDiapause <: AbstractStandardFoetalMode end
# ssj
struct StandardNonFeedingJuvenile <: Mode end
# sbp
struct StandardGrowthCeasesAtPuberty <: Mode end
# abj/asj/abp
struct Accelerated{B<:AbstractMorph,St<:AbstractEvent,Sp<:AbstractEvent,A<:AbstractMorph} <: Mode
    before::B
    startevent::St
    stopevent::Sp
    after::A
end

"""
    Hemimetabolous(feeding::AbstractFeeding)

abp = Hemimetabolous{Feeding}
hep = Hemimetabolous{NotFeeding}
"""
struct Hemimetabolous{F} <: Mode
    feeding::F
end

"""
    Holometabolous(feeding::AbstractFeeding)

unnamed = Holometabolous{Feeding}
hax = Holometabolous{NoFeeding}
hex = Holometabolous{NoFeeding} (but maybe its not worth converting)
"""
struct Holometabolous{F} <: Mode
    feeding::F
end

# Here we map old model definitions to new types with clearer names
std() = Standard()
stf() = StandardFoetal()
stx() = StandardFoetalDiapause()
ssj() = StandardNonFeedingJuvenile()
sbp() = StandardGrowthCeasesAtPuberty()
abj() = Accelerated(Isomorph(), Birth(), Metamorphosis(), Isomorph())
abp() = Accelerated(Isomorph(), Birth(), Puberty(), NoGrowth())
asj() = Accelerated(Isomorph(), MaturityLevel(), Metamorphosis(), Isomorph())
# TODO clarify these
hep() = Hemimetabolous(NoFeeding())
hex() = Holometabolous(NoFeeding())
hax() = Holometabolous(Feeding())

abstract type AbstractDEBAnimal <: AbstractDEBOrganism end

# A DEBAnimal has one structure, itself
structures(a::AbstractDEBAnimal) = (a,)
# And no synthesizing units
synthesizingunits(::AbstractDEBAnimal) = ()


has(o::AbstractDEBAnimal, t::Union{AbstractTransition,AbstractLifeStage,Sex}) = has(lifecycle(o), t)
temperatureresponse(model::AbstractDEBAnimal) = model.temperatureresponse

"""
    DEBAnimal

Animal object specifies lifestages, temperature response,
reproduction and other animal traits and structure.
"""
@kwdef struct DEBAnimal{M<:Mode,L<:AbstractLifeSequence,TR<:AbstractTemperatureResponse} <: AbstractDEBAnimal
    mode::M
    lifecycle::L
    temperatureresponse::TR
    # structures::M
    # reserves::E
    # chemicalcomposition::CC
end

mode(model::DEBAnimal) = model.mode
lifecycle(model::DEBAnimal) = model.lifecycle
lifestates(model::DEBAnimal) = lifestages(lifecycle(model))
transitions(model::DEBAnimal) = transitions(lifecycle(model))
# reproduction(model::DEBAnimal) = model.reproduction
# chemicalcomposition(model::DEBAnimal) = model.chemicalcomposition
# structures(model::DEBAnimal) = model.structures
# reserves(model::DEBAnimal) = model.reserves

# Define animal constructors for model types
std_animal(;
    temperatureresponse = Arrhenius1parTemperatureResponse(),
    lifecycle=LifeCycle(
        Embryo() => Birth(),
        Juvenile() => Puberty(),
        Adult() => Ultimate(),
    ),
    kw...
) = DEBAnimal(; lifecycle, temperatureresponse, kw..., mode=std())
stf_animal(;
    temperatureresponse = Arrhenius1parTemperatureResponse(),
    lifecycle=LifeCycle(
        Foetus() => Birth(),
        Juvenile() => Puberty(),
        Adult() => Ultimate(),
    ),
    kw...
) = DEBAnimal(; lifecycle, temperatureresponse, kw..., mode=stf())
stx_animal(;
    temperatureresponse = Arrhenius1parTemperatureResponse(),
    lifecycle=LifeCycle(
        Foetus() => Birth(),
        Baby() => Weaning(),
        Juvenile() => Puberty(),
        Adult() => Ultimate(),
    ),
    kw...
) = DEBAnimal(; lifecycle, temperatureresponse, kw..., mode=stx())
ssj_animal(;
    temperatureresponse = Arrhenius1parTemperatureResponse(),
    lifecycle=LifeCycle(
        Embryo() => Birth(),
        Juvenile(NoFeeding()) => Puberty(),
        Adult() => Ultimate(),
    ),
    kw...
) = DEBAnimal(; lifecycle, temperatureresponse, kw..., mode=std())
sbp_animal(;
    temperatureresponse = Arrhenius1parTemperatureResponse(),
    lifecycle=LifeCycle(
        Embryo() => Birth(),
        Juvenile() => Puberty(),
        Adult(NoFeeding()) => Ultimate(),
    ),
    kw...
) = DEBAnimal(; lifecycle, temperatureresponse, kw..., mode=stx())
# TODO: define lifecycle
abj_animal(; kw...) = DEBAnimal(; kw..., mode=abj())
abp_animal(; kw...) = DEBAnimal(; kw..., mode=abp())
asj_animal(; kw...) = DEBAnimal(; kw..., mode=asj())
hax_animal(; kw...) = DEBAnimal(; kw..., mode=hax())
hex_animal(N::Int; kw...) = hex_animal(Val{N}(); kw...)
hex_animal(::Val{N};
    lifecycle=LifeCycle(
        Embryo() => Birth(),
        ntuple(Val{N}()) do n
            Instar{n}() => Moult{n}()
        end...,
        Juvenile() => Metamorphosis(),
        Imago(NoFeeding()) => Ultimate(),
    ),
    kw...
) where N = DEBAnimal(; kw..., lifecycle, mode=hex())
hep_animal(; kw...) = DEBAnimal(; kw..., mode=hep())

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
