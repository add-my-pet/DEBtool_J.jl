abstract type AbstractLoss end
abstract type AbstractLossWithMeans end

struct SymmetricBoundedLoss <: AbstractLossWithMeans end
struct SymmetricUnboundedLoss <: AbstractLossWithMeans end
struct LikaLoss <: AbstractLossWithMeans end
struct SymmetricMeanAbsoluteErrorLoss <: AbstractLoss end

# loss
# - predicted: object with mixed scalar/vector predictions
# - data: object with mixed scalar/vector (dependent) data
# - meandata: tuple with the mean value of data per set
# - weights: tuple with weights for the data
#
# Data are compared per data set, a number or an array, and the losses summed.
function loss(lf::AbstractLoss, predicted_u, data_u, _, weights)
    # Strip all units, forcing conversions to the units in `data`
    datatuple_u = struct2vector(data_u, data_u)
    predicted = map(_ustriptodata, struct2vector(predicted_u, data_u), datatuple_u)
    data = map(_ustrip, datatuple_u)
    return sum(map((xs...) -> loss(lf, xs...), data, predicted, weights))
end
function loss(lf::AbstractLossWithMeans, predicted_u, data_u, meandata_u, weights)
    # Strip all units, forcing conversions to the units in `data`
    datatuple_u = struct2vector(data_u, data_u)
    predictedtuple_u = struct2vector(predicted_u, data_u)
    predicted = map(_ustriptodata, predictedtuple_u, datatuple_u)
    data = map(_ustrip, datatuple_u)
    meanpredicted = map(_ustriptodata, struct2means(predicted_u, data_u), meandata_u)
    meandata = map(_ustrip, meandata_u)
    return sum(map((xs...) -> loss(lf, xs...), data, meandata, predicted, meanpredicted, weights))
end
# Loss formulations, for one data set of numbers or arrays
loss(::SymmetricBoundedLoss, data, meandata, predicted, meanpredicted, weights) =
    sum(weights .* ((data .- predicted) .^ 2 ./ (meandata .^ 2 .+ meanpredicted .^ 2)))
loss(::SymmetricUnboundedLoss, data, meandata, predicted, meanpredicted, weights) =
    sum(weights .* ((data .- predicted) .^ 2 .* (1 ./ meandata .^ 2 .+ 1.0 ./ meanpredicted .^ 2)))
loss(::LikaLoss, data, meandata, predicted, meanpredicted, weights) =
    sum(weights .* ((data .- predicted) ./ meandata) .^ 2)
# Without means
loss(::SymmetricMeanAbsoluteErrorLoss, data, predicted, weights) =
    sum(2 .* weights .* (abs.(data .- predicted) ./ (abs.(data) .+ abs.(predicted))))

# Force conversion to the units of d when stripping p
_ustriptodata(p, d) = p isa Unitful.Quantity ? ustrip(Unitful.unit(d), p) : p
_ustriptodata(p::AbstractArray, d::AbstractArray) = map(_ustriptodata, p, d)
_ustriptodata(p::AbstractArray, d) = map(x -> _ustriptodata(x, d), p)
_ustrip(x) = ustrip(x)
_ustrip(x::AbstractArray) = map(ustrip, x)
