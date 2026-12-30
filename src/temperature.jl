"""
    temperature_model(M, par::NamedTuple)

The ThermalPhysiology.jl temperature model `M`, e.g. `ArrheniusModel` or
`SharpSchoolDEBLowHighModel`, with its parameters taken from `par`.

An animal's `temperatureresponse` is such a model type: its parameters are
estimated with the others in `par`.
"""
temperature_model(::Type{M}, par::NamedTuple) where M<:AbstractTPCModel =
    M(; par[_parameter_names(M)]...)

_parameter_names(::Type{M}) where M = filter(!=(:rate_at_reference), fieldnames(M))

tempcorr(::Type{M}, par::NamedTuple, T) where M<:AbstractTPCModel =
    tempcorr(temperature_model(M, par), T)
tempcorr(model::AbstractTPCModel, e::AbstractEnvironment) =
    rebuild(e; data=map(d -> tempcorr(model, d), e.data))
# Most data is not temperature corrected
tempcorr(model::AbstractTPCModel, d::Data) = d
# Temperature data needs correction
tempcorr(model::AbstractTPCModel, d::Temperature) =
    tempcorr(model, d.val)
tempcorr(model::AbstractTPCModel, T::AbstractArray) =
    tempcorr.(Ref(model), T)
tempcorr(model::AbstractTPCModel, T::Number) = temperature_correction(model, T)
