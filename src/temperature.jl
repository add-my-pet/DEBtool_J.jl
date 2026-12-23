"""
    AbstractTemperatureResponse

How rates change with body temperature: a correction factor, 1 at `T_ref`, from the
ThermalPhysiology.jl model given by [`thermal_model`](@ref). A response holds its
parameters, or is built from the parameters `par`, e.g. `ArrheniusResponse(par)`.
"""
abstract type AbstractTemperatureResponse end

@kwdef struct ArrheniusResponse{TR,TA} <: AbstractTemperatureResponse
    T_ref::TR = nothing
    T_A::TA = nothing
end
ArrheniusResponse(par::NamedTuple) = ArrheniusResponse(; par[(:T_ref, :T_A)]...)

@kwdef struct LowTorporResponse{TR,TA,TL,TAL} <: AbstractTemperatureResponse
    T_ref::TR = nothing
    T_A::TA = nothing
    T_L::TL = nothing
    T_AL::TAL = nothing
end
LowTorporResponse(par::NamedTuple) =
    LowTorporResponse(; par[(:T_ref, :T_A, :T_L, :T_AL)]...)

@kwdef struct HighTorporResponse{TR,TA,TH,TAH} <: AbstractTemperatureResponse
    T_ref::TR = nothing
    T_A::TA = nothing
    T_H::TH = nothing
    T_AH::TAH = nothing
end
HighTorporResponse(par::NamedTuple) =
    HighTorporResponse(; par[(:T_ref, :T_A, :T_H, :T_AH)]...)

@kwdef struct LowAndHighTorporResponse{TR,TA,TL,TAL,TH,TAH} <: AbstractTemperatureResponse
    T_ref::TR = nothing
    T_A::TA = nothing
    T_L::TL = nothing
    T_AL::TAL = nothing
    T_H::TH = nothing
    T_AH::TAH = nothing
end
LowAndHighTorporResponse(par::NamedTuple) = 
    LowAndHighTorporResponse(; par[(:T_ref, :T_A, :T_L, :T_AL, :T_H, :T_AH)]...)


# TODO add this check somehow, but not in the inner constructor
# _check_T(T_ref, T_L, T_H) = 
    # T_L > T_ref || T_H < T_ref && error("from temp_corr: invalid parameter combination, T_L > T_ref and /or T_H < T_ref")

# Move parameters from par NameTuple into temperature model objects
# Eventually parameters should just be defined as objects from the start,
# but for now this allows both approaches to work with the same code.
tempcorr(model::M, par::NamedTuple, T) where M<:AbstractTemperatureResponse =
    tempcorr(basetypeof(M)(par), T)
tempcorr(model::AbstractTemperatureResponse, e::AbstractEnvironment) =
    rebuild(e; data=map(d -> tempcorr(model, d), e.data))
# Most data is not temperature corrected
tempcorr(model::AbstractTemperatureResponse, d::Data) = d
# Temperature data needs correction
tempcorr(model::AbstractTemperatureResponse, d::Temperature) = 
    tempcorr(model, d.val)
tempcorr(model::AbstractTemperatureResponse, T::AbstractArray) = 
    tempcorr.((model,), T)
tempcorr(model::AbstractTemperatureResponse, T::Number) =
    temperature_correction(thermal_model(model), T)

"""
    thermal_model(response::AbstractTemperatureResponse)

The ThermalPhysiology.jl model of a temperature response, in DEBtool's `tempcorr` form:
the low-temperature ratio applies at or below `T_ref`, the high-temperature ratio above.
"""
thermal_model(r::ArrheniusResponse) = ArrheniusModel(; r.T_A, r.T_ref)
thermal_model(r::LowTorporResponse) = SharpSchoolDEBLowModel(; r.T_A, r.T_ref, r.T_L, r.T_AL)
thermal_model(r::HighTorporResponse) = SharpSchoolDEBHighModel(; r.T_A, r.T_ref, r.T_H, r.T_AH)
thermal_model(r::LowAndHighTorporResponse) =
    SharpSchoolDEBLowHighModel(; r.T_A, r.T_ref, r.T_L, r.T_AL, r.T_H, r.T_AH)
