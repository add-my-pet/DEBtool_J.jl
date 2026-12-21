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
Embryo() => Hatch(), FreeEmbryo() => Birth()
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

Larval life stage after `Birth`, ending in metamorphosis. Either instantaneous
at `Completion{Larva}`, at maturity level `E_Hj`, e.g. a tadpole:

```julia
Embryo() => Birth(), Larva() => Completion{Larva}(), Juvenile() => Puberty()
```

or at the `Onset` of a `Metamorphosis` stage, e.g. a leptocephalus:

```julia
Larva() => Onset{Metamorphosis}(), Metamorphosis{Isomorph,NoFeeding}() => Completion{Metamorphosis}()
```
"""
struct Larva{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
"""
    Metamorphosis <: AbstractLifeStageOptionalFeeding
    Metamorphosis{Morph,Feeding}([val])

A period of metamorphosis of fixed duration, e.g. in leptocephalus larvae.
"""
struct Metamorphosis{M,F,T} <: AbstractLifeStageOptionalFeeding{M,F,T}
    val::T
end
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
Embryo() => Hatch(), FreeEmbryo() => Birth()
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
e.g. `Onset{Metamorphosis}()` or `Onset{V1Morph}()`.
"""
struct Onset{X,T} <: AbstractTransition{T}
    val::T
end
Onset{X}(val::T=nothing) where {X,T} = Onset{X,T}(val)
ConstructionBase.constructorof(::Type{<:Onset{X}}) where X = Onset{X}

"""
    Completion{X} <: AbstractTransition

    Completion{X}([val])

Transition at the completion of `X`, a life stage or morph type,
e.g. `Completion{Metamorphosis}()` or `Completion{V1Morph}()`.
"""
struct Completion{X,T} <: AbstractTransition{T}
    val::T
end
Completion{X}(val::T=nothing) where {X,T} = Completion{X,T}(val)
ConstructionBase.constructorof(::Type{<:Completion{X}}) where X = Completion{X}
# What is this for...
struct Maturity{T} <: AbstractTransition{T}
    val::T
end
"""
    Ultimate <: AbstractTransition

Transition to ultimate size - no growth occurs after this transition
but it may not be synomymous with `Death`, which may occur before
or afterwards.
"""
struct Ultimate{T} <: AbstractTransition{T}
    val::T
end
# TODO is this a transition... its more probabilistic?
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

const StageAndTransition = Pair{<:AbstractLifeStage,<:Union{<:AbstractTransition,<:Dimorphic,<:Sex}}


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

Holds an ordered tuple of stages and transition pairs.

Crucially, `getindex` works by lifestage:

`life[Puberty()]` will return the object wrapped by the `Puberty` transition.
`life[Male(Puberty())]` may be required for `Dimorphic` transitions.
"""
@kwdef struct LifeCycle{S<:Tuple{Vararg{StageAndTransition}}} <: AbstractLifeSequence
    sequence::S = ()
end
LifeCycle(args::StageAndTransition...) = LifeCycle(args)

"""
    Transitions <: AbstractLifeSequence

    Transitions(sequence::Tuple)

Holds an ordered tuple of `AbstractTransition`s.
"""
@kwdef struct Transitions{S<:Tuple{Vararg{Union{<:AbstractTransition,<:Dimorphic,<:Sex}}}} <: AbstractLifeSequence
    sequence::S = ()
end
Transitions(args::Union{Dimorphic,Sex,AbstractTransition}...) = Transitions(args)

transitions(lc::LifeCycle) = Transitions(map(last, values(lc)))
transitions(tr::Transitions) = tr

"""
    LifeStages <: AbstractLifeSequence

Holds a sequence of `AbstractLifeStage`.
"""
@kwdef struct LifeStages{S<:Tuple{Vararg{AbstractLifeStage}}} <: AbstractLifeSequence
    sequence::S = ()
end
LifeStages(args::AbstractLifeStage...) = LifeStages(args)

lifestages(lc::LifeCycle) = LifeStages(map(first, values(lc)))
lifestages(ls::LifeStages) = ls

first_stage(lc::LifeCycle) = first(first(values(lc)))

"""
    stage_before(lifecycle::LifeCycle, transition::AbstractTransition)

Returns the life stage that ends with `transition`.
"""
stage_before(lc::LifeCycle, t::AbstractTransition) = _stage_before(t, values(lc)...)
_stage_before(t, (stage, transition), rest...) =
    _is_transition(transition, t) ? stage : _stage_before(t, rest...)
_stage_before(t) = throw(ArgumentError("No stage ends with $(basetypeof(t))"))
_is_transition(x::Dimorphic, t) = _is_transition(x.a, t)
_is_transition(x::Sex, t) = _is_transition(x.val, t)
_is_transition(x, t) = x isa basetypeof(t)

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
