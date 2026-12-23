"""
    materialize(query::TraitQuery, db::DEBTraitDB)
    materialize(query::TraitQuery, rows)

The data chosen by `query`, ready for [`estimate`](@ref), as a `NamedTuple`:

- `data`: an [`EstimationData`](@ref).
- `skipped`: the single values and curves left out, each with its `trait`,
    `curve`, `reference` and `reason`.
- `assumed`: what was assumed for the data used, e.g. the time origin of a curve
    that has none, or `f = 1` for data without a food level.

Each curve is one dataset, with its own temperature, food level, sex and weights.

Data that need a temperature but have none are skipped, as are data at a temperature
that changes over time. Body temperatures that the database assumed for birds and
mammals are reported in `assumed`. The most common temperature
of the data is the default temperature, and data at other temperatures are wrapped
in [`AtTemperature`](@ref).

Data that need a food level but have none are at `f = 1`, and data at another `f` are
wrapped in [`AtFood`](@ref). Data that are not wrapped are predicted at the `f`
parameter, so it should be 1. Data whose food level was estimated are skipped.

`rows` can come from any reader with the columns of the export: see [`trait_rows`](@ref).
Pseudo-data come from [`defaultpseudodata`](@ref).
"""
materialize(q::TraitQuery, db::DEBTraitDB) = materialize(q, trait_rows(db, q.species))
function materialize(q::TraitQuery, rows)
    rows = collect(rows)
    isempty(rows) && throw(ArgumentError("No data for $(q.species): is the name in underscore format?"))
    skipped = NamedTuple{(:trait, :curve, :reference, :reason),Tuple{Symbol,Union{Symbol,Missing},Union{String,Missing},String}}[]
    assumed = String[]
    datasets = TraitDataset[]
    for group in _datasets(rows)
        row = first(group)
        _selected(q, row) || continue
        dataset = _is_curve(row) ? _curve(q, group, assumed) : _single_value(q, row)
        if dataset isa AbstractString
            push!(skipped, (; trait=Symbol(row.trait_name), curve=_curve_name(row), reference=_text(row.reference), reason=dataset))
        else
            push!(datasets, dataset)
        end
    end
    isempty(datasets) && throw(ArgumentError("None of the data chosen for $(q.species) can be used: see the reasons with `available_traits`"))
    at_body_temperature = unique(string(d.name) for d in datasets if d.temperature_assumed)
    isempty(at_body_temperature) || push!(assumed, "body temperature for: " * join(at_body_temperature, ", "))
    without_food = unique(string(d.name) for d in datasets if d.needs_food && ismissing(d.food))
    isempty(without_food) || push!(assumed, "f = 1 for: " * join(without_food, ", "))
    _warn_measures(q, datasets)
    temperature = _default_temperature(datasets)
    fields = _fields(datasets, temperature)
    data = EstimationData(; temperature, fields..., pseudo=q.pseudo)
    return (; data, skipped, assumed)
end

## Rows

# Missing values may come as `missing`, "NA" or ""
_text(x::Missing) = missing
_text(x::AbstractString) = x in ("NA", "") ? missing : String(x)
_text(x) = string(x)
_number(x::Missing) = missing
_number(x::AbstractString) = _text(x) === missing ? missing : parse(Float64, x)
_number(x::Real) = Float64(x)
_flag(x::Bool) = x
_flag(x::Missing) = false
_flag(x::AbstractString) = lowercase(x) in ("true", "yes")

_is_curve(row) = isequal(_text(row.deb_field), "variate")
_curve_name(row) = _is_curve(row) ? Symbol(coalesce(_text(row.curve_id), row.trait_name)) : missing

# Single values each make a dataset, curve points are grouped by trait and curve
function _datasets(rows::AbstractVector)
    groups = Vector{Int}[]
    curves = Dict{Tuple{String,Symbol},Int}()
    for (i, row) in enumerate(rows)
        if _is_curve(row)
            group = get!(curves, (String(row.trait_name), _curve_name(row))) do
                push!(groups, Int[])
                length(groups)
            end
            push!(groups[group], i)
        else
            push!(groups, [i])
        end
    end
    return [view(rows, group) for group in groups]
end

"""
    TraitDataset

One single value or curve of the database, before it becomes estimation data:
`make(T)` gives the data, wrapped in `AtTemperature(T, ...)` unless `T` is `nothing`.
"""
@kwdef struct TraitDataset
    field::Symbol
    make::Function
    name::Symbol
    needs_temperature::Bool
    temperature::Union{typeof(1.0u"K"),Missing}
    temperature_assumed::Bool
    needs_food::Bool
    food::Union{Float64,Missing}
    measure::Union{String,Missing}
end

function _selected(q::TraitQuery, row)
    trait = Symbol(row.trait_name)
    isnothing(q.traits) || trait in q.traits || return false
    trait in q.exclude && return false
    curve = _curve_name(row)
    if !ismissing(curve)
        isnothing(q.curves) || curve in q.curves || return false
        curve in q.exclude_curves && return false
    end
    references = _references(row)
    isnothing(q.references) || any(in(q.references), references) || return false
    any(in(q.exclude_references), references) && return false
    dataset = _text(row.dataset_id)
    isnothing(q.datasets) || any(isequal(dataset), q.datasets) || return false
    any(isequal(dataset), q.exclude_datasets) && return false
    return true
end
_references(row) = ismissing(_text(row.reference)) ? String[] : Base.strip.(split(row.reference, ';'))

## Temperature

_temperature(row) = _temperature(_number(row.temperature))
_temperature(::Missing) = missing
_temperature(T::Float64) = T * u"K"

# Temperatures of curves of temperature are in °C or K
function _temperatures(xs, unit)
    unit == "C" && return (xs .+ 273.15) .* u"K"
    unit == "K" && return xs .* u"K"
    throw(ArgumentError("Unknown temperature unit $unit"))
end

# The most common temperature of the data that need one
function _default_temperature(datasets)
    known = [d.temperature for d in datasets if d.needs_temperature]
    isempty(known) && return 293.15u"K"
    counts = Dict{eltype(known),Int}()
    foreach(T -> counts[T] = get(counts, T, 0) + 1, known)
    return first(argmax(last, counts))
end

## Food level

# Data need a food level unless the database says they do not
_needs_food(row) = ismissing(row.deb_food_required) || _flag(row.deb_food_required)

# Data at another food level than `f = 1`, the default
_at_food(::Missing, x) = x
_at_food(f::Float64, x) = f == 1 ? x : AtFood(f, x)

## Sex and measure

function _sex(row)
    sex = _text(row.sex)
    isequal(sex, "female") && return Female
    isequal(sex, "male") && return Male
    deb_sex = _text(row.deb_sex)
    isequal(deb_sex, "Female") && return Female
    isequal(deb_sex, "Male") && return Male
    return nothing
end
_sex_name(row) = (sex = _sex(row); isnothing(sex) ? missing : lowercase(string(nameof(sex))))
_with_sex(::Nothing, x) = x
_with_sex(sex, x) = sex(x)

function _warn_measures(q, datasets)
    measures = unique(skipmissing(d.measure for d in datasets))
    length(measures) > 1 &&
        @warn "The lengths of $(q.species) are measured in different ways: $(join(measures, ", ")). Wrap data in `WithShapeCoefficient` where their shape coefficient differs."
    return nothing
end

## Units

const _UNITS = Dict{String,Any}(
    "d" => u"d", "cm" => u"cm", "cm/d" => u"cm/d", "cm3" => u"cm^3", "cm2" => u"cm^2",
    "g" => u"g", "g/d" => u"g/d", "J" => u"J", "J/d" => u"J/d", "K" => u"K",
    "ml/d" => u"mL/d", "mL/d" => u"mL/d", "mL{O2}/d" => u"mL/d", "mmol/d" => u"mmol/d",
    "#" => NoUnits, "#/d" => u"d^-1", "1/d" => u"d^-1", "#/ml" => u"mL^-1", "-" => NoUnits, "" => NoUnits,
    # A year of 365 days, as in AmP
    "#/yr" => 1 / 365u"d",
)

"""
    trait_unit(unit)

The `Unitful` unit of a unit in the trait database, or the quantity of one unit,
as for `#/yr`. Notes in braces, as in `g{wet}` or `#{offspring}/d`, only describe
the quantity.
"""
function trait_unit(unit::AbstractString)
    haskey(_UNITS, unit) && return _UNITS[unit]
    plain = replace(unit, r"\{[^}]*\}" => "")
    haskey(_UNITS, plain) && return _UNITS[plain]
    throw(ArgumentError("Unknown unit \"$unit\" in the trait database"))
end
_with_unit(x, unit) = x * trait_unit(coalesce(_text(unit), ""))

## Single values

const _FIELDS = (:timesincefertilization, :timesincebirth, :length, :wetweight, :dryweight, :reproduction, :gestation)
_field(name) = name == "timesincefertilisation" ? :timesincefertilization : Symbol(name)

const _TRANSITIONS = Dict(
    "Fertilization" => Fertilization, "Hatch" => Hatch, "Birth" => Birth, "Weaning" => Weaning,
    "Puberty" => Puberty, "Settlement" => Settlement, "Metamorphosis" => Metamorphosis,
    "Emergence" => Emergence, "Ultimate" => Ultimate, "Death" => Death,
)
# Life span is the age at death
_transition(field, name) =
    field in (:timesincefertilization, :timesincebirth) && name == "Ultimate" ? Death : get(_TRANSITIONS, name, nothing)

function _single_value(q, row)
    name = _text(row.deb_field)
    ismissing(name) && return "no deb_field"
    field = _field(name)
    field in _FIELDS || return "no EstimationData field $name"
    # Gestation is the age at birth, which can be at any temperature, food level and sex
    is_gestation = field == :gestation
    field = is_gestation ? :timesincefertilization : field
    transition = is_gestation ? Birth : _transition(field, coalesce(_text(row.deb_transition), ""))
    isnothing(transition) && return "no transition for $(row.trait_name)"
    value = _number(row.value)
    ismissing(value) && return "no value"
    value = _with_unit(value, row.unit)
    sex = _sex(row)
    weight = _weight(q, row, [_number(row.weights)])
    needs_temperature = is_gestation || _flag(row.deb_temperature_required)
    temperature = _temperature(row)
    needs_temperature && ismissing(temperature) && return "no temperature"
    temperature_assumed = _flag(row.temperature_assumed)
    _flag(row.f_estimated) && return "food level estimated, not supported yet"
    needs_food = _needs_food(row)
    food = needs_food ? _number(row.f) : missing
    measure = field == :length ? _text(row.measure) : missing
    name = Symbol(row.trait_name)
    make = T -> _weighted(weight, _with_sex(sex, transition(_at_food(food, isnothing(T) ? value : AtTemperature(T, value)))))
    return TraitDataset(; field, make, name, needs_temperature, temperature, temperature_assumed, needs_food, food, measure)
end

## Curves

# Rates and counts over time need a temperature
const _RATES = Union{OxygenConsumption,ReproductionRate,CumulativeReproduction,GonadoSomaticIndex}

# Types that the y values of a curve can have
const _Y_TYPES = Dict(
    "Length" => Length, "WetWeight" => WetWeight, "DryWeight" => DryWeight,
    "OxygenConsumption" => OxygenConsumption, "ReproductionRate" => ReproductionRate,
    "CumulativeReproduction" => CumulativeReproduction, "GonadoSomaticIndex" => GonadoSomaticIndex,
)
_y_type(name) = haskey(_Y_TYPES, name) ? _Y_TYPES[name] : _period_type(match(r"^Period\{(\w+),\s*(\w+)\}$", name))
_period_type(::Nothing) = nothing
function _period_type(m::RegexMatch)
    A, B = get(_TRANSITIONS, m[1], nothing), get(_TRANSITIONS, m[2], nothing)
    return isnothing(A) || isnothing(B) ? nothing : Period{A,B}
end

# The origin of the times of a curve
const _ORIGINS = Dict(
    "birth" => Birth, "fertilization" => Fertilization, "hatch" => Hatch, "weaning" => Weaning,
    "puberty" => Puberty, "settlement" => Settlement, "metamorphosis" => Metamorphosis,
    "emergence" => Emergence,
)

# Data that DEBtool_J predicts, as independent => dependents
const _PREDICTED = (
    Time => (Length, WetWeight, DryWeight, CumulativeReproduction, GonadoSomaticIndex),
    TimeSince => (Length, WetWeight, DryWeight, OxygenConsumption),
    Length => (WetWeight, DryWeight, OxygenConsumption, ReproductionRate),
    WetWeight => (DryWeight, OxygenConsumption, ReproductionRate),
    Temperature => (Period,),
)
_predicted(X, Y) = any(((x, ys),) -> X <: x && any(y -> Y <: y, ys), _PREDICTED)

function _curve(q, rows, assumed)
    row = first(rows)
    x_name = _text(row.deb_x_type)
    y_name = _text(row.deb_y_type)
    ismissing(x_name) && return "no deb_x_type"
    ismissing(y_name) && return "no deb_y_type"
    Y = _y_type(y_name)
    isnothing(Y) && return "no DEBtool_J type for y values of type $y_name"
    xs = _number.(getproperty.(rows, :x_value))
    ys = _number.(getproperty.(rows, :value))
    (any(ismissing, xs) || any(ismissing, ys)) && return "missing values"
    xs, ys = Float64.(xs), Float64.(ys)
    X = _x_type(x_name, row, Y, assumed)
    X isa AbstractString && return X
    _predicted(X, Y) || return "DEBtool_J does not predict $y_name against $x_name yet"
    independent = X <: Temperature ? Temperature(_temperatures(xs, row.x_unit)) : X(_with_unit.(xs, Ref(row.x_unit)))
    dependent = Y <: Period ? Y(ys .* u"d") : Y(_with_unit.(ys, Ref(row.unit)))
    needs_temperature = !(X <: Temperature) && (_flag(row.deb_temperature_required) || X <: Union{Time,TimeSince} || Y <: _RATES)
    temperature = missing
    if needs_temperature
        any(r -> _flag(r.temperature_varies), rows) && return "temperature changes over time, not supported yet"
        temperatures = unique(_temperature.(rows))
        length(temperatures) > 1 && return "temperature differs between points"
        temperature = only(temperatures)
        ismissing(temperature) && return "no temperature"
    end
    temperature_assumed = any(r -> _flag(r.temperature_assumed), rows)
    any(r -> _flag(r.f_estimated), rows) && return "food level estimated, not supported yet"
    needs_food = _needs_food(row)
    foods = needs_food ? unique(_number.(getproperty.(rows, :f))) : [missing]
    length(foods) > 1 && return "food level differs between points"
    food = only(foods)
    weight = _weight(q, row, _number.(getproperty.(rows, :weights)))
    variate = Univariate(independent, _weighted(weight, _with_sex(_sex(row), dependent)))
    make = T -> _at_food(food, isnothing(T) ? variate : AtTemperature(T, variate))
    measure = Length in (X, Y) ? _text(row.measure) : missing
    return TraitDataset(; field=:variate, make, name=_curve_name(row), needs_temperature, temperature, temperature_assumed,
        needs_food, food, measure)
end

function _x_type(name, row, Y, assumed)
    name == "Length" && return Length
    name == "WetWeight" && return WetWeight
    name == "DryWeight" && return DryWeight
    name == "Temperature" && return Temperature
    name == "Time" || return "no DEBtool_J type for x values of type $name"
    since = _text(row.x_since)
    if ismissing(since)
        push!(assumed, "$(_curve_name(row)): times since birth")
        since = "birth"
    end
    haskey(_ORIGINS, since) || return "times since $since, not a life event"
    origin = _ORIGINS[since]
    # Plain `Time` is time since birth, predicted in closed form where possible
    return origin === Birth && _predicted(Time, Y) ? Time : TimeSince{origin}
end

## Weights

# The query's weight for the trait or curve, or those of the database:
# one weight, or one for each point if they differ
function _weight(q, row, weights)
    override = _weight_override(q.weights, Symbol(row.trait_name), _curve_name(row))
    isnothing(override) || return Float64(override)
    any(ismissing, weights) && return nothing
    weights = Float64.(weights)
    length(weights) == 1 && return only(weights) == DEFAULT_NUMBER_WEIGHT ? nothing : only(weights)
    return allequal(weights) ? sum(weights) : weights
end
function _weight_override(overrides, trait, curve)
    for (name, weight) in overrides
        name === curve && return weight
    end
    for (name, weight) in overrides
        name === trait && return weight
    end
    return nothing
end
_weighted(::Nothing, x) = x
_weighted(weight, x) = Weighted(weight, x)

## EstimationData fields

_other_temperature(d, temperature) =
    d.needs_temperature && !isapprox(d.temperature, temperature) ? d.temperature : nothing

function _fields(datasets, temperature)
    values = Dict{Symbol,Vector{Any}}()
    for d in datasets
        value = d.make(_other_temperature(d, temperature))
        push!(get!(values, d.field, Any[]), value)
    end
    return (; (field => Tuple(v) for (field, v) in values)...)
end
