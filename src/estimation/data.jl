abstract type AbstractEstimationData end

@kwdef struct EstimationFields{TSC,TSB,L,WW,DW,R,D,G,V,P} <: AbstractEstimationData
    timesincefertilization::TSC = nothing
    timesincebirth::TSB = nothing
    length::L = nothing
    wetweight::WW = nothing
    dryweight::DW = nothing
    reproduction::R = nothing
    duration::D = nothing
    gestation::G = nothing
    variate::V = nothing
    pseudo::P = nothing
end
function Base.show(io::IO, ef::EstimationFields)
    println(io, "EstimationFields(;")
    isnothing(ef.timesincefertilization) || println(io, "    timesincefertilization = "    , ef.timesincefertilization, ",")
    isnothing(ef.timesincebirth) || println(io, "    timesincebirth = "    , ef.timesincebirth, ",")
    isnothing(ef.length) || println(io, "    length = "    , ef.length, ",")
    isnothing(ef.wetweight) || println(io, "    wetweight = "    , ef.wetweight, ",")
    isnothing(ef.dryweight) || println(io, "    dryweight = "    , ef.dryweight, ",")
    isnothing(ef.reproduction) || println(io, "    reproduction = "    , ef.reproduction, ",")
    isnothing(ef.duration) || println(io, "    duration = "    , ef.duration, ",")
    isnothing(ef.gestation) || println(io, "    gestation = "    , ef.gestation, ",")
    # println("variate = "    , ef.variate, ",")
    isnothing(ef.pseudo) || println(io, "    pseudo = "    , ef.pseudo, ",")
    println(")")
end

# TODO: rethink this object
# It may be better if it has no named fields,
# and instead holds a tuple of wrapped objects, e.g. WetWeight, Duration etc.
# that would allow new data types to be added easily. But it may also be overkill.
"""
    EstimationData <: AbstractEstimationData

    EstimationData(; kw...)

A wrapper for all data used to estimate model parameters in [`estimate`](@ref).

# Keywords

- `temperature`:
- `timesincefertilization`:
- `timesincebirth`:
- `length`:
- `wetweight`:
- `dryweight`:
- `reproduction`:
- `duration`:
- `gestation`:
- `variate`:
- `pseudo`:
- `weights`:
"""
struct EstimationData{T,D,W} <: AbstractEstimationData
    temperature::T
    data::D
    weights::W
end
function EstimationData(;
    temperature,
    pseudo=nothing,
    weights=nothing,
    kw...
)
    pseudo = defaultpseudodata(pseudo)
    # Remove weights from data
    raw_kw = (; values(kw)..., pseudo)
    if isnothing(weights) 
        weights = defaultweights(EstimationFields(; raw_kw...))
    end
    weightless_kw = map(raw_kw) do kw
        # Arrays hold values, not wrappers, so they are not searched
        Flatten.modify(x -> x.val, kw, Weighted, AbstractArray)
    end
    data = EstimationFields(; weightless_kw...)
    return EstimationData(temperature, data, weights)
end


Base.merge(ed::EstimationData, nt::NamedTuple) = ConstructionBase.setproperties(ed, nt)

# TODO better describe, maybe rename this more specifically
abstract type Data end

(::Type{T})() where T<:Data = T(nothing)

"""
    Temperature <: Data

    Temperature(data)

Wrapper for temperature data.

Often the `independent` argument to `Univariate` or `Multivariate` datasets.
"""
struct Temperature{T} <: Data
    val::T
end
# Always convert temperature to kelvin
function Temperature(x::Quantity{<:Any,<:Any,Unitful.FreeUnits})
    x1 = u"K"(A)
    Temperature{typeof(x1)}(x1)
end
function Temperature(A::AbstractArray{<:Quantity{<:Any,<:Any,<:Unitful.FreeUnits}})
    A1 = u"K".(A)
    Temperature{typeof(A1)}(A1)
end

"""
    Length <: Data

    Length(data)

Wrapper for length data.
"""
struct Length{T} <: Data
    val::T
end
# TODO is this needed?
struct Food{T} <: Data
    val::T
end
struct FunctionalResponse{T} <: Data
    val::T
end
"""
    Time <: Data

    Time(data)

Wrapper for time data. 

Usually the `independent` argument to `Univariate` or `Multivariate` datasets.
"""
struct Time{T} <: Data
    val::T
end
"""
    TimeSince{X} <: Data

    TimeSince{X}(data)

Wrapper for time data since transition `X`, e.g. `TimeSince{Settlement}`
or `TimeSince{Fertilization}` for age. Usually the `independent` argument
to `Univariate` or `Multivariate` datasets. Plain `Time` is time since `Birth`.
"""
struct TimeSince{X,T} <: Data
    val::T
end
TimeSince{X}(val::T) where {X,T} = TimeSince{X,T}(val)
ConstructionBase.constructorof(::Type{<:TimeSince{X}}) where {X} = TimeSince{X}
"""
    DryWeight <: Data

    DryWeight(data)

Wrapper for dry weight data.
"""
struct DryWeight{T} <: Data
    val::T
end
"""
    WetWeight <: Data

    WetWeight(data)

Wrapper for wet weight data.
"""
struct WetWeight{T} <: Data
    val::T
end
"""
    OxygenConsumption <: Data

    OxygenConsumption(data)

Wrapper for O2 consumption rate data, e.g. in ml/h.

Usually the `dependent` of a `Univariate` with `WetWeight` independent,
e.g. `Univariate(WetWeight(34.6u"g"), OxygenConsumption(64.7u"ml/hr"))`.
"""
struct OxygenConsumption{T} <: Data
    val::T
end
"""
    GonadoSomaticIndex <: Data

    GonadoSomaticIndex(data)

Wrapper for gonado-somatic index data: the energy in the reproduction buffer
accumulated at ultimate size, as a fraction of the energy in the body.

Usually the `dependent` of a `Univariate` with the accumulation `Time` independent,
e.g. `Univariate(Time(365.0u"d"), GonadoSomaticIndex(0.08))`.
"""
struct GonadoSomaticIndex{T} <: Data
    val::T
end
"""
    ReproductionRate <: Data

    ReproductionRate(data)

Wrapper for reproduction rate data, e.g. in offspring per year.

Usually the `dependent` of a `Univariate` with `Length` or `WetWeight` independent,
e.g. fecundity at length `Univariate(Length(u"cm"), ReproductionRate(u"yr^-1"), data)`.
"""
struct ReproductionRate{T} <: Data
    val::T
end
"""
    CumulativeReproduction <: Data

    CumulativeReproduction(data)

Wrapper for cumulative reproduction data, the number of offspring since birth.

The `dependent` of a `Univariate` with `Time` since birth independent,
or wrapped in a transition for the number at that transition, e.g.
lifetime reproduction `Ultimate(CumulativeReproduction(1200.0))`.
"""
struct CumulativeReproduction{T} <: Data
    val::T
end
"""
    Duration{X} <: Data

    Duration{X}(data)

Wrapper for duration data, for life stage of type `X`.
"""
struct Duration{X,T} <: Data
    val::T
end
Duration{X}(val::T) where {X,T} = Duration{X,T}(val)
ConstructionBase.constructorof(::Type{<:Duration{X}}) where {X} = Duration{X}
"""
    Period{A,B} <: Data

    Period{A,B}(data)

Wrapper for data on the period between two transitions, `A` and `B`.
"""
struct Period{A,B,T} <: Data
    val::T
end
Period{A,B}(val::T) where {A,B,T} = Period{A,B,T}(val)
ConstructionBase.constructorof(::Type{<:Period{A,B}}) where {A,B} = Period{A,B}
"""
    After(interval, val)

Wrapper for data observed `interval` after the independent variable was observed,
e.g. final length after a growth interval. `interval` may be a single time
or a vector of times, one per observation.

# Example

```julia
Univariate(Length(u"cm"), After(61.0u"d", Length(u"cm")), data)
```
"""
struct After{I,V} <: Data
    interval::I
    val::V
end
rebuild(a::After, val) = After(a.interval, val)
"""
    Change(val)

Wrapper for the change in a quantity relative to the independent variable,
e.g. growth in length over an interval given initial length.

# Example

```julia
Univariate(Length(u"cm"), Change(After(517.0u"d", Length(u"cm"))), data)
```
"""
struct Change{V} <: Data
    val::V
end

# TODO: can we just use Multivariate for everything?
struct Univariate{I<:Data,D<:Union{Data,Sex}} <: Data
    independent::I
    dependent::D
end
function Univariate(independent, dependent, data::SMatrix)
    @assert size(data, 2) == 2
    iv = inner_val(independent)
    dv = inner_val(dependent)
    idata = rebuild_inner(independent, isnothing(iv) ? data[:, 1] : data[:, 1] .* iv)
    ddata = rebuild_inner(dependent, isnothing(dv) ? data[:, 2] : data[:, 2] .* dv)
    return Univariate(idata, ddata)
end
function Univariate(independent, dependent, path::AbstractString)
    data, header = readdlm(path, ','; header=true)
    # TODO check the header names match ?
    Univariate(independent, dependent, SMatrix{size(data)...}(data))
end

"""
    Multivariate <: Data

    Multivariate(independent, dependents, [data])

Container for multivariate datasets.

If a data argument is used, it is expected to be a matrix or table of values
with columns matching the number of dependent variables plus the independent variable.

If dependent or independent variables hold values other than `nothing`, it will
be multiplied with the data columns to e.g. add units.
"""
struct Multivariate{I<:Data,D<:Tuple{<:Union{<:Data,<:Sex},Vararg{Union{<:Data,<:Sex}}}} <: Data
    independent::I
    dependents::D
end
function Multivariate(independent, dependents::Tuple, data::SMatrix)
    @assert size(data, 2) == length(dependents) + 1 "$(size(data, 2)) $(length(dependents) + 1)"
    iv = inner_val(independent)
    idata = isnothing(iv) ? data[:, 1] : data[:, 1] .* iv
    ddata = map(dependents, ntuple(identity, length(dependents))) do d, i
        dv = inner_val(d)
        rebuild_inner(d, isnothing(dv) ? data[:, i] : data[:, i] .* dv)
    end
    return Multivariate(rebuild_inner(independent, idata), ddata)
end
function Multivariate(independent, dependents::Tuple, path::AbstractString)
    data, header = readdlm(path, ','; header=true)
    @assert size(data, 2) == length(dependents) + 1 "$(size(data, 2)) $independent $dependents $data"
    # TODO does this really need to be static? it will fail if not but probably shouldn't
    Multivariate(independent, dependents, SMatrix{size(data)...}(data))
end

abstract type DataContext{X,V} <: Data end
"""
    ExperimentalCondition{X,V} <: DataContext{X,V}

Abstract supertype for conditions of an observation that differ
from the defaults, such as temperature or food level.
"""
abstract type ExperimentalCondition{X,V} <: DataContext{X,V} end

"""
    ParameterRef{K}
    ParameterRef(name::Symbol)

A reference to the parameter `name`, resolved from the parameters
when predicting. Used e.g. for food levels estimated per data set.
"""
struct ParameterRef{K} end
ParameterRef(name::Symbol) = ParameterRef{name}()

resolve(x, pars) = x
resolve(::ParameterRef{K}, pars) where K = getproperty(pars, K)

"""
    AtTemperature(temperature, val)

A wrapper type to specify that observed data was at a different
temperature to the default for the observations.

`temperature` is a number, or an [`AbstractForcing`](@ref) such as
[`LinearSeries`](@ref) or [`Seasonal`](@ref) for temperatures that vary
over the time of the observations.

# Example

```julia
AtTemperature(22.0u"°C", Birth(2.0u"cm"))
AtTemperature(Seasonal(; mean=15.0u"°C", amplitude=8.0u"K", phase=10.0u"d"),
    Univariate(Time(u"d"), Length(u"cm"), data))
```
"""
struct AtTemperature{T,V} <: ExperimentalCondition{T,V}
    t::T
    val::V
end
AtTemperature(t) = AtTemperature(t, nothing)
rebuild(at::AtTemperature, val) = AtTemperature(at.t, val)

"""
    AtFood(f, val)

A wrapper type to specify that observed data was at scaled functional
response `f`, rather than the default `f` parameter. `f` can be a number
or a [`ParameterRef`](@ref) to a parameter estimated for this data set.

# Example

```julia
AtFood(ParameterRef(:f_tL), Univariate(Time(u"d"), Length(u"cm"), data))
```
"""
struct AtFood{F,V} <: ExperimentalCondition{F,V}
    f::F
    val::V
end
AtFood(f) = AtFood(f, nothing)
rebuild(at::AtFood, val) = AtFood(at.f, val)

"""
    WithShapeCoefficient(del_M, val)

A wrapper type to specify that lengths in observed data were measured
with shape coefficient `del_M`, rather than the default `del_M` parameter,
e.g. for another length measure, an egg or larva, or males.
`del_M` can be a number or a [`ParameterRef`](@ref).

# Example

```julia
Male(Puberty(WithShapeCoefficient(ParameterRef(:del_Mm), 12.0u"cm")))
```
"""
struct WithShapeCoefficient{D,V} <: ExperimentalCondition{D,V}
    del_M::D
    val::V
end
WithShapeCoefficient(del_M) = WithShapeCoefficient(del_M, nothing)
rebuild(w::WithShapeCoefficient, val) = WithShapeCoefficient(w.del_M, val)

"""
    TimeOffset(offset, val)

A wrapper type to specify that times in observed data are measured from
an origin `offset` after birth, e.g. from eye opening or from arrival
at a site. `offset` can be a time or a [`ParameterRef`](@ref) to a
parameter estimated for this data set.

# Example

```julia
TimeOffset(ParameterRef(:t_0), Univariate(Time(u"d"), Length(u"cm"), data))
```
"""
struct TimeOffset{O,V} <: ExperimentalCondition{O,V}
    offset::O
    val::V
end
TimeOffset(offset) = TimeOffset(offset, nothing)
rebuild(t::TimeOffset, val) = TimeOffset(t.offset, val)

"""
    Weighted(weight, val)

A wrapper type to specify that observed data takes a specific weight.
If `val` is an array a `Real` weight will be evenly distributed over all members,
while an array of weights gives the weight of each member.

# Example

This vector of lengths has a weight of 2.0 divided over its values.

```julia
Weighted(2.0, lenghts)
```
"""
struct Weighted{W<:Union{Real,AbstractArray{<:Real}},V} <: DataContext{W,V}
    weight::W
    val::V
end
Weighted(weight::Union{Real,AbstractArray{<:Real}}) = Weighted(weight, nothing)
rebuild(w::Weighted, val) = Weighted(w.weight, val)


# Object/type utilities copied from DimensionalData.jl
# these make it easy to wrap objects in a type wrapper
basetypeof(::Type{T}) where T = ConstructionBase.constructorof(T)
basetypeof(::T) where T = basetypeof(T)
rebuild(::T, val) where T = basetypeof(T)(val)

rebuild_inner(d::Data, val) = rebuild(d, rebuild_inner(d.val,  val))
rebuild_inner(d, val) = val

inner_val(d::Data) = inner_val(d.val)
inner_val(val) = val
