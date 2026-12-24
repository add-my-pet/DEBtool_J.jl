"""
    AbstractMorph

Abstract supertype for organism shape morphs.
"""
abstract type AbstractMorph end

struct Isomorph <: AbstractMorph end
struct V0Morph <: AbstractMorph end
struct V1Morph <: AbstractMorph end
struct NoGrowth <: AbstractMorph end
# struct VHalf <: AbstractMorph end

"""
    Accelerated{M<:AbstractMorph} <: AbstractMorph

Morph `M` with a fixed acceleration factor `s_M`, inherited from a preceding `V1Morph` stage.
"""
struct Accelerated{M<:AbstractMorph} <: AbstractMorph end

"""
    acceleration(morph, state)

The acceleration factor `s_M` of a morph: fixed at 1 without acceleration.
"""
acceleration(::Union{Accelerated,V1Morph}, state) = state.s_M
acceleration(::AbstractMorph, state) = 1.0

"""
    AbstractFeeding

Abstract supertype for feeding modes.
"""
abstract type AbstractFeeding end

"""
    Feeding <: AbstractFeeding

Specifies that an `AbstractLifeStage` feeds.
"""
struct Feeding <: AbstractFeeding end
"""
    NoFeeding <: AbstractFeeding

Specifies that an `AbstractLifeStage` does not feed.
"""
struct NoFeeding <: AbstractFeeding end

"""
    AbstractAllocation

Abstract supertype for the allocation of the `1 - κ` fraction of mobilized reserve.
"""
abstract type AbstractAllocation end
"""
    Maturing <: AbstractAllocation

Allocation to maturity, ending at a maturity threshold.
"""
struct Maturing <: AbstractAllocation end
"""
    AbstractBufferThreshold

Abstract supertype for the reproduction buffer threshold that ends a reproducing stage.
"""
abstract type AbstractBufferThreshold end
"""
    BufferDensity <: AbstractBufferThreshold

The stage ends when buffer density reaches the parameter `E_Rj`, J/cm^3.
"""
struct BufferDensity <: AbstractBufferThreshold end
"""
    MaximumBufferFraction <: AbstractBufferThreshold

The stage ends when buffer density reaches the fraction `s_j` of its maximum,
for a larva reproducing from birth.
"""
struct MaximumBufferFraction <: AbstractBufferThreshold end

"""
    Reproducing{T} <: AbstractAllocation

    Reproducing()
    Reproducing{BufferDensity}()
    Reproducing{MaximumBufferFraction}()

Allocation to the reproduction buffer. `T` is the `AbstractBufferThreshold`
that ends the stage, or `Nothing` for stages not ended by the buffer, like `Adult`.
"""
struct Reproducing{T<:Union{Nothing,AbstractBufferThreshold}} <: AbstractAllocation end
Reproducing() = Reproducing{Nothing}()

"""
    AbstractLifeStage

Abstract supertype for organism life stages.
"""
abstract type AbstractLifeStage{M<:AbstractMorph,F<:AbstractFeeding,T} end

# Get morph and lifestage singletons from type parameters
morph(::AbstractLifeStage{M}) where M = M()
feeding(::AbstractLifeStage{<:Any,F}) where F = F()

"""
    AbstractLifeStageFeeding <: AbstractLifeStage

Supertype for lifes tages that always feed.
"""
abstract type AbstractLifeStageFeeding{M,T} <: AbstractLifeStage{M,Feeding,T} end
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageFeeding,V} = L{Isomorph,V}(val)
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageFeeding{M},V} where M<:AbstractMorph =
    ConstructionBase.constructorof(L){V}(val)
ConstructionBase.constructorof(::Type{L}) where L<:AbstractLifeStageFeeding{M} where {M} =
    Base.typename(L).wrapper{M}

"""
    AbstractLifeStageFeeding <: AbstractLifeStage

Supertype for lifestages that never feed, such as `Pupa`.
"""
abstract type AbstractLifeStageNoFeeding{M,T} <: AbstractLifeStage{M,NoFeeding,T} end
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageNoFeeding,V} = L{Isomorph,V}(val)
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageNoFeeding{M},V} where M<:AbstractMorph =
    ConstructionBase.constructorof(L){V}(val)
ConstructionBase.constructorof(::Type{L}) where L<:AbstractLifeStageNoFeeding{M} where {M} =
    Base.typename(L).wrapper{M}

"""
    AbstractLifeStageOptionalFeeding <: AbstractLifeStage

Supertype for lifes tages that may or may not feed.
"""
abstract type AbstractLifeStageOptionalFeeding{M,F,T} <: AbstractLifeStage{M,F,T} end
# Default is Isomorph() Feeding()
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageOptionalFeeding,V} = L{Isomorph,Feeding,V}(val)
# Allow constructing from type parameters
(::Type{L})(val::V=nothing) where {L<:AbstractLifeStageOptionalFeeding{M,F},V} where {M,F} =
    ConstructionBase.constructorof(L){V}(val)
ConstructionBase.constructorof(::Type{L}) where L<:AbstractLifeStageOptionalFeeding{M,F} where {M,F} =
    Base.typename(L).wrapper{M,F}

"""
    AbstractEmbryo <: AbstractLifeStageNoFeeding

Supertype for embryonic life stages before birth, that live on the
reserve provided by the mother, inside or outside the egg.
"""
abstract type AbstractEmbryo{M,T} <: AbstractLifeStageNoFeeding{M,T} end
"""
    Embryo <: AbstractEmbryo

    Embryo([val])
    Embryo{Morph=Isomorph}([val])

Life stage in the egg, before `Hatch` or `Birth`.
"""
struct Embryo{M,T} <: AbstractEmbryo{M,T}
    val::T
end
"""
    FreeEmbryo <: AbstractEmbryo

    FreeEmbryo([val])
    FreeEmbryo{Morph=Isomorph}([val])

Hatched embryo still living on its yolk (an eleutheroembryo),
between `Hatch` and `Birth`, the start of feeding:

```julia
Hatch() => FreeEmbryo(), Birth() => Juvenile()
```
"""
struct FreeEmbryo{M,T} <: AbstractEmbryo{M,T}
    val::T
end
# Used for mammals with support from mother...
# but maybe another term should be used??
struct Foetus{M,T} <: AbstractLifeStageFeeding{M,T}
    val::T
end
"""
    Baby <: AbstractLifeStageFeeding

    Baby{Morph=Isomorph}([val])

First life stage after birth, that depends on mother for food.
"""
struct Baby{M,T} <: AbstractLifeStageFeeding{M,T}
    val::T
end
"""
    Juvenile <: AbstractLifeStageFeeding
    Juvenile{Morph,Feeding}([val])

First life stage that finds its own food.
May be after either `Birth` or `Weaning`.
"""
struct Juvenile{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
"""
    Adult <: AbstractLifeStageOptionalFeeding
    Adult(; morph, feeding)

Life stage after `Puberty`. May or may not feed,
depending on `feeding` keyword as `Feeding()` or `NoFeeding()`.
"""
struct Adult{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
"""
    Pupa <: AbstractLifeStageNoFeeding
    Pupa(; morph, feeding)

Non-feeding life stage of an insect before `Emergence` as an `Imago`.
"""
struct Pupa{M,T} <: AbstractLifeStageNoFeeding{M,T}
    val::T
end
struct Imago{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
"""
    Larva <: AbstractLifeStageOptionalFeeding
    Larva{Morph,Feeding}([val])

Larval life stage after `Birth`, ending at `Metamorphosis` at maturity level `E_Hj`, e.g. a tadpole:

```julia
Birth() => Larva(), Metamorphosis() => Juvenile(), Puberty() => Adult()
```

or after a fixed duration of shrinking without feeding, e.g. a leptocephalus:

```julia
Birth() => Larva(), Onset{Shrinking}() => Larva{Isomorph,NoFeeding}(),
Metamorphosis{FixedDuration}() => Juvenile(), Puberty() => Adult()
```
"""
struct Larva{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
"""
    Shrinking

Shrinking of a larva that stops feeding before `Metamorphosis`,
started by `Onset{Shrinking}()` at maturity level `E_Hs`.
"""
struct Shrinking end
"""
    Instar{N,Morph,Allocation} <: AbstractLifeStageFeeding
    Instar{N,Morph,Allocation}([val])

A numbered lifestage for insect instars.
`Allocation` is `Maturing` or `Reproducing`, and has no default.
"""
struct Instar{N,M,A<:AbstractAllocation,T} <: AbstractLifeStageFeeding{M,T}
    val::T
end
Instar{N,M,A}(val::T=nothing) where {N,M,A,T} = Instar{N,M,A,T}(val)

ConstructionBase.constructorof(::Type{<:Instar{N,M,A}}) where {N,M,A} = Instar{N,M,A}

"""
    allocation(stage::AbstractLifeStage)

Where the `1 - κ` fraction of mobilized reserve goes in a life stage:
`Maturing()` or `Reproducing()`. Only `Instar` stages can be either.
"""
allocation(::AbstractLifeStage) = Maturing()
allocation(::Union{Adult,Imago}) = Reproducing()
allocation(::Instar{<:Any,<:Any,A}) where A = A()

# TODO put this in a better place
struct Gestation{T}
    val::T
end

"""
    AbstractEvent

Abstract supertype for all life events
"""
abstract type AbstractEvent end

"""
    Since(event::AbstractEvent)

A wrapper type to specify the time since an `AbstractEvent`
"""
struct Since{E<:AbstractEvent}
    event::E
end
Since{T}() where T = Since(T())


"""
    AbstractTransition <: AbstractEvent

Abstract supertype for events that are transitions between life stages.
"""
abstract type AbstractTransition{T} <: AbstractEvent end
(::Type{Tr})() where Tr<:AbstractTransition = Tr(nothing)

"""
    Fertilization <: AbstractTransition

Fertilization event.
"""
struct Fertilization{T} <: AbstractTransition{T}
    val::T
end
"""
    Birth <: AbstractTransition

Transition from `Embryo` or `Foetus` in an egg or inside
the mothers body to a `Baby`, `Juvenile`, `Instar`.
"""
struct Birth{T} <: AbstractTransition{T}
    val::T
end
"""
    Hatch <: AbstractTransition
    Hatch([val])

Hatching from the egg shell, at maturity level `E_Hh`, before `Birth`.
The hatchling still lives on its yolk, as a `FreeEmbryo`:

```julia
Hatch() => FreeEmbryo(), Birth() => Juvenile()
```

Where hatching coincides with the start of feeding, use `Birth`.
"""
struct Hatch{T} <: AbstractTransition{T}
    val::T
end
"""
    Weaning <: AbstractTransition

Transition from a `Baby` with direct support by the
mother to foraging for food directly.
"""
struct Weaning{T} <: AbstractTransition{T}
    val::T
end
"""
    Puberty <: AbstractTransition

Transition from `Juvenile` to sexually mature `Adult`.
"""
struct Puberty{T} <: AbstractTransition{T}
    val::T
end
"""
    Settlement <: AbstractTransition

    Settlement([val])

Settlement of a pelagic larva, the start of metamorphosis in marine invertebrates.
Occurs at maturity level `E_Hs`.
"""
struct Settlement{T} <: AbstractTransition{T}
    val::T
end
"""
    Onset{X} <: AbstractTransition

    Onset{X}([val])

Transition at the onset of `X`, a life stage or morph type,
e.g. `Onset{Shrinking}()` or `Onset{V1Morph}()`.
"""
# TODO: `Onset` is not a great abstraction, a wrapper keyed by a marker type.
# Consider replacing it with named transitions.
struct Onset{X,T} <: AbstractTransition{T}
    val::T
end
Onset{X}(val::T=nothing) where {X,T} = Onset{X,T}(val)
ConstructionBase.constructorof(::Type{<:Onset{X}}) where X = Onset{X}

# What ends a stage: a maturity level, a fixed duration, or a ratio of lengths at a moult
struct MaturityLevel end
struct FixedDuration end
struct LengthRatio end

"""
    Metamorphosis{Trigger} <: AbstractTransition

    Metamorphosis([val])
    Metamorphosis{Trigger}([val])

Metamorphosis to a `Juvenile`, ending a `Larva` stage or the acceleration of a `V1Morph`.
`Trigger` is `MaturityLevel`, the default, at maturity level `E_Hj`,
or `FixedDuration`, after `t_sj` of `Shrinking`.
"""
struct Metamorphosis{X,T} <: AbstractTransition{T}
    val::T
end
Metamorphosis{X}(val::T=nothing) where {X,T} = Metamorphosis{X,T}(val)
Metamorphosis(val=nothing) = Metamorphosis{MaturityLevel}(val)
ConstructionBase.constructorof(::Type{<:Metamorphosis{X}}) where X = Metamorphosis{X}
# What is this for...
struct Maturity{T} <: AbstractTransition{T}
    val::T
end
"""
    Ultimate <: AbstractEvent

    Ultimate([val])

The ultimate state that the last life stage approaches, e.g. ultimate size.
It is not a transition: nothing ends there, and it has no age.
"""
struct Ultimate{T} <: AbstractEvent
    val::T
end
Ultimate() = Ultimate(nothing)
"""
    Death <: AbstractTransition

    Death([val])

Death ends the last life stage of every lifecycle, at the mean life span.
It is not declared in the `LifeCycle`.
"""
struct Death{T} <: AbstractTransition{T}
    val::T
end
"""
    Moult{N} <: AbstractTransition

    Mount{N}([val])

Numbered moulting transition between insects `Instar`s.
"""
struct Moult{N,T} <: AbstractTransition{T}
    val::T
end
Moult{N}(val::V=nothing) where {N,V} = Moult{N,V}(val)

"""
    Pupation <: AbstractTransition

    Pupation([val])

Transition of an insect larva to a `Pupa`.
"""
struct Pupation{T} <: AbstractTransition{T}
    val::T
end

"""
    Emergence <: AbstractTransition

    Emergence([val])

Emergence of insects from `Pupa` to become an `Imago`.
"""
struct Emergence{T} <: AbstractTransition{T}
    val::T
end

ConstructionBase.constructorof(::Type{<:Moult{N}}) where {N} = Moult{N}

const TransitionAndStage = Pair{<:Union{<:AbstractTransition,<:Dimorphic,<:Sex},<:AbstractLifeStage}


"""
    AbstractLifeSequence

Supertype for all sequences of life stages or transitions.
"""
abstract type AbstractLifeSequence end

Base.values(ls::AbstractLifeSequence) = ls.sequence
Base.length(ls::AbstractLifeSequence) = Base.length(Base.values(ls))

"""
    has(s::AbstractLifeSequence, x::Union{AbstractTransition,AbstractLifeStage,Sex})

Returns `true` if transition or life-stage `x` occurs in sequence `s`, otherwise `false`.
"""
has(model::AbstractLifeSequence, x::Union{AbstractTransition,AbstractLifeStage,Sex}) =
    !isnothing(model[x])

"""
    LifeCycle <: AbstractLifeSequence

    LifeCycle(sequence::Tuple)

Holds an ordered tuple of `transition => stage` pairs, each transition
starting the stage after it, from `Fertilization` on. The last stage ends with death.

Crucially, `getindex` works by lifestage:

`life[Puberty()]` will return the object wrapped by the `Puberty` transition.
`life[Male(Puberty())]` may be required for `Dimorphic` transitions.
"""
@kwdef struct LifeCycle{S<:Tuple{Vararg{TransitionAndStage}}} <: AbstractLifeSequence
    sequence::S = ()
end
LifeCycle(args::TransitionAndStage...) = LifeCycle(args)

"""
    Transitions <: AbstractLifeSequence

    Transitions(sequence::Tuple)

Holds an ordered tuple of `AbstractTransition`s.
"""
@kwdef struct Transitions{S<:Tuple{Vararg{Union{<:AbstractTransition,<:Dimorphic,<:Sex}}}} <: AbstractLifeSequence
    sequence::S = ()
end
Transitions(args::Union{Dimorphic,Sex,AbstractTransition}...) = Transitions(args)

transitions(lc::LifeCycle) = Transitions(map(first, values(lc)))
transitions(tr::Transitions) = tr

"""
    LifeStages <: AbstractLifeSequence

Holds a sequence of `AbstractLifeStage`.
"""
@kwdef struct LifeStages{S<:Tuple{Vararg{AbstractLifeStage}}} <: AbstractLifeSequence
    sequence::S = ()
end
LifeStages(args::AbstractLifeStage...) = LifeStages(args)

lifestages(lc::LifeCycle) = LifeStages(map(last, values(lc)))
lifestages(ls::LifeStages) = ls

first_stage(lc::LifeCycle) = last(first(values(lc)))
last_stage(lc::LifeCycle) = last(last(values(lc)))

# The female transition of a possibly dimorphic transition
_female(t::Dimorphic) = _female(t.a)
_female(t::Sex) = t.val
_female(t::AbstractTransition) = t

function Base.getindex(stages::Union{AbstractLifeSequence,Dimorphic,Sex}, stage)
    out = _get(stages, stage)
    isnothing(out) || return out
    out = _get_unsexed(stages, stage)
    isnothing(out) || return out
    throw(ArgumentError("No object found matching $(basetypeof(stage))"))
end
# Female objects also match monomorphic stages
_get_unsexed(stages, stage::Female) = _get(stages, stage.val)
_get_unsexed(stages, stage) = nothing
function Base.get(stages::Union{AbstractLifeSequence,Dimorphic,Sex}, stage, default)
    out = _get(stages, stage)
    if isnothing(out)
        return default
    else
        return out
    end
end
# LifeStage indexing
# This allows us to get lifestage data by type
# e.g. `lifestages[Birth()]`
Base.@assume_effects :foldable function _get(stages::AbstractLifeSequence, stage::Int)
    values(stages)[stage]
end
function _get(stages::AbstractLifeSequence, stage::Union{AbstractLifeStage,AbstractTransition})
    out = _first_match(stage, values(stages)...)
    return isnothing(out) ? _get(stages, Female(stage)) : out
end
_get(stages::AbstractLifeSequence, stage::Union{Sex,Dimorphic}) =
    _first_match(stage, values(stages)...)

_first_match(stage) = nothing
function _first_match(stage, x, rest...)
    m = _match(x, stage)
    return isnothing(m) ? _first_match(stage, rest...) : m
end
Base.@assume_effects :foldable function _get(stages::T, sex::Sex{Nothing}) where T<:AbstractLifeSequence
    map(stage -> _of_sex(stage, sex), values(stages)) |> Base.typename(T).wrapper
end
_of_sex(stage::Dimorphic, sex) = stage[sex].val
_of_sex(stage, sex) = stage
_get(x, y) = _match(x, y)

@inline function _match(x::Dimorphic, stage::Sex)
    m = _match(x.a, stage)
    if isnothing(m)
        _match(x.b, stage)
    else
        m
    end
end
@inline function _match(x::Pair, stage)
    m = _match(x[1], stage)
    if isnothing(m)
        _match(x[2], stage)
    else
        m
    end
end
@inline function _match(x::Sex, stage::Sex)
    if x isa basetypeof(stage)
        isnothing(stage.val) ? x : _match(x.val, stage.val)
    else
        nothing
    end
end
@inline _match(x, stage) = x isa basetypeof(stage) ? x.val : nothing

# Display

# Short names for stages, transitions and their parts, without type parameters.
# A wrapped value other than `nothing` is shown in brackets.
_showname(x) = string(nameof(typeof(x)))
_showname(::Accelerated{M}) where M = string("Accelerated{", _showname(M()), "}")
_showname(s::AbstractLifeStage) =
    string(_stagename(s), "(", _showname(morph(s)), ", ", _showname(feeding(s)), ")", _valsuffix(s.val))
_showname(t::AbstractTransition) = string(nameof(typeof(t)), _valsuffix(t.val))
_showname(t::Moult{N}) where N = string("Moult{", N, "}", _valsuffix(t.val))
_showname(s::Sex) = isnothing(s.val) ? string(nameof(typeof(s))) : string(nameof(typeof(s)), "(", _showname(s.val), ")")
_showname(d::Dimorphic) = string(_showname(d.a), " | ", _showname(d.b))

_valsuffix(::Nothing) = ""
_valsuffix(val) = string("[", sprint(show, val; context=:compact => true), "]")

_stagename(s::AbstractLifeStage) = string(nameof(typeof(s)))
_stagename(::Instar{N}) where N = string("Instar{", N, "}")

function Base.show(io::IO, lc::LifeCycle)
    print(io, "LifeCycle(")
    join(io, (string(_showname(transition), " => ", _showname(stage)) for (transition, stage) in values(lc)), ", ")
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", lc::LifeCycle)
    n = length(lc)
    print(io, "LifeCycle with ", n, n == 1 ? " stage" : " stages")
    n == 0 || _show_stages(io, lc, "  ")
end

# One numbered `transition => stage` line per stage, with the stages aligned
function _show_stages(io::IO, lc::LifeCycle, indent::String)
    transitions = map(_showname ∘ first, values(lc))
    width = maximum(textwidth, transitions)
    for (i, (transition, (_, stage))) in enumerate(zip(transitions, values(lc)))
        print(io, "\n", indent, i, ". ", rpad(transition, width), " => ", _showname(stage))
    end
end
