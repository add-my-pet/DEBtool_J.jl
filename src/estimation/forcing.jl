"""
    AbstractForcing

Abstract supertype for conditions that vary over time, such as a temperature
or food level that changes during an experiment.

A forcing is called with a time since the origin of the data's time variable,
e.g. time since birth for `Time` data, and returns the value at that time.

To add a new form of forcing, define a subtype and a call method, and optionally
[`breakpoints`](@ref) where it is not smooth and [`resolve`](@ref) to resolve
any [`ParameterRef`](@ref) fields:

```julia
struct Pulse{T,V} <: AbstractForcing
    start::T
    stop::T
    base::V
    peak::V
end
(p::Pulse)(t) = p.start <= t < p.stop ? p.peak : p.base
DEBtool_J.breakpoints(p::Pulse) = (p.start, p.stop)
```
"""
abstract type AbstractForcing end

"""
    breakpoints(forcing)

Times where `forcing` is not smooth, to split numerical integrals at.
"""
breakpoints(::AbstractForcing) = ()

resolve(f::AbstractForcing, pars) = f

"""
    LinearSeries(times, values)

Values observed at `times`, linearly interpolated between them,
and held constant before the first and after the last time.

# Example

```julia
LinearSeries([0.0, 30.5, 61.0]u"d", [11.7, 13.1, 16.9]u"°C")
```
"""
struct LinearSeries{T<:AbstractVector,V<:AbstractVector} <: AbstractForcing
    times::T
    values::V
    function LinearSeries(times::T, values::AbstractVector) where {T<:AbstractVector}
        length(times) == length(values) || throw(ArgumentError("times and values must have the same length"))
        issorted(times) || throw(ArgumentError("times must be sorted"))
        # Temperatures are converted to kelvin, as affine units can't be interpolated
        absolute = map(_absolute, values)
        new{T,typeof(absolute)}(times, absolute)
    end
end

function (s::LinearSeries)(t)
    (; times, values) = s
    t <= first(times) && return first(values)
    t >= last(times) && return last(values)
    i = searchsortedlast(times, t)
    w = (t - times[i]) / (times[i+1] - times[i])
    return values[i] + w * (values[i+1] - values[i])
end
breakpoints(s::LinearSeries) = s.times
resolve(s::LinearSeries, pars) = LinearSeries(s.times, map(v -> resolve(v, pars), s.values))

"""
    SinceScaledAge(forcing, τ_0, rate)

`forcing` of the time since scaled age `τ_0`, called with a scaled age `τ`,
where `rate` is the scaled age per unit of time, e.g. `k_M * TC`.
Used to drive the scaled ODEs with a forcing over the time of the data.
"""
struct SinceScaledAge{F<:AbstractForcing,T,R} <: AbstractForcing
    forcing::F
    τ_0::T
    rate::R
end
(f::SinceScaledAge)(τ) = f.forcing((τ - f.τ_0) / f.rate)
breakpoints(f::SinceScaledAge) = map(t -> f.τ_0 + ustrip(NoUnits, f.rate * t), breakpoints(f.forcing))

# Environmental variables that are forcings vary with time
_value_at(f::AbstractForcing, t) = f(t)

"""
    Seasonal(; mean, amplitude, phase, period=365.0u"d")

A sinusoidal cycle, `mean + amplitude * sin(2π * (t - phase) / period)`.

`phase` can be a [`ParameterRef`](@ref) to a parameter estimated for the data,
e.g. the time of year at birth.

# Example

```julia
Seasonal(; mean=15.0u"°C", amplitude=8.0u"K", phase=ParameterRef(:t_0))
```
"""
struct Seasonal{M,A,P,L} <: AbstractForcing
    mean::M
    amplitude::A
    phase::P
    period::L
end
# Temperatures are converted to kelvin, as affine units can't be added to
Seasonal(; mean, amplitude, phase, period=365.0u"d") = Seasonal(_absolute(mean), amplitude, phase, period)
_absolute(x::Quantity{<:Any,Unitful.𝚯}) = u"K"(x)
_absolute(x) = x

(s::Seasonal)(t) = s.mean + s.amplitude * sin(2π * (t - s.phase) / s.period)
resolve(s::Seasonal, pars) = Seasonal(s.mean, s.amplitude, resolve(s.phase, pars), s.period)

"""
    VaryingTemperatureCorrection(response, pars, temperature::AbstractForcing)

The temperature correction over time for a `temperature` forcing.

At constant food all rates have the same temperature correction, so a varying
temperature only changes the pace of time: the state after time `t` at a varying
temperature is the state after the [`corrected_time`](@ref) at the reference temperature.
"""
struct VaryingTemperatureCorrection{R,P,F<:AbstractForcing}
    response::R
    pars::P
    temperature::F
end

tempcorr(tr::AbstractTemperatureResponse, pars::NamedTuple, T::AbstractForcing) =
    VaryingTemperatureCorrection(tr, pars, resolve(T, pars))

"""
    tempcorr_at(TC, t)

Temperature correction at time `t`, for a constant or varying correction `TC`.
"""
tempcorr_at(TC::Number, t) = TC
tempcorr_at(TC::VaryingTemperatureCorrection, t) = tempcorr(TC.response, TC.pars, TC.temperature(t))

"""
    corrected_time(TC, t1, t2)

Time at the reference temperature that passes between times `t1` and `t2`
with temperature correction `TC`.
"""
corrected_time(TC::Number, t1, t2) = TC * (t2 - t1)
function corrected_time(TC::VaryingTemperatureCorrection, t1, t2)
    t1 == t2 && return zero(t2 - t1)
    a, b = minmax(t1, t2)
    # Split the integral where the temperature is not smooth
    inner = filter(x -> a < x < b, collect(breakpoints(TC.temperature)))
    integral, _ = quadgk(t -> tempcorr_at(TC, t), a, inner..., b)
    return t1 <= t2 ? integral : -integral
end
