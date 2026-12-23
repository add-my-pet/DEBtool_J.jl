"""
    DEBTraitDB(path)
    DEBTraitDB()

The DEB trait database export, `traits_build_julia.arrow`. Without a path it is
found from `ENV["DEB_TRAITS_PATH"]`, the `DEB_traits` folder. Reading it needs
Arrow.jl: run `using Arrow` first.

Each row of the export is one value: a single value of a trait, such as `ab`, or
one point of a curve, such as `tL`, with its temperature, sex, reference and
the DEBtool_J type it maps to.

See [`available_traits`](@ref) and [`TraitQuery`](@ref).

This reader stands in until the database is read through TraitDataSources.jl.
[`materialize`](@ref) takes rows from either.
"""
struct DEBTraitDB
    path::String
end
function DEBTraitDB()
    root = get(ENV, "DEB_TRAITS_PATH", nothing)
    isnothing(root) && throw(ArgumentError(
        "Set ENV[\"DEB_TRAITS_PATH\"] to the DEB_traits folder, or pass the path of the export"))
    return DEBTraitDB(joinpath(root, "export", "data", "traits_build_julia.arrow"))
end

"""
    trait_rows(db::DEBTraitDB, species)

The rows of the database for `species`, in underscore format, e.g.
`"Emydura_macquarii"`, as a vector of `NamedTuple`s with `missing` for empty values.

Rows from any other reader work in their place, such as `eachrow` of a `DataFrame`,
if they have the columns of the export.
"""
trait_rows(db::DEBTraitDB, species::AbstractString) = _trait_rows(db, species)
_trait_rows(db, species) = throw(ArgumentError("Reading the trait database needs Arrow.jl: run `using Arrow`"))

"""
    TraitQuery(species; kw...)

Which data of `species` to estimate from. Pass it to [`materialize`](@ref).

Traits are the AmP names, e.g. `:ab` or `:tL`. A curve is one dataset of a
trait, named by its `curve_id`; [`available_traits`](@ref) lists them.

# Keywords

- `traits`: the traits to use, or `nothing` for all.
- `exclude`: traits to leave out.
- `curves`: the curves to use, or `nothing` for all of the traits chosen.
- `exclude_curves`: curves to leave out.
- `references`: the references to use, or `nothing` for all.
- `exclude_references`: references to leave out.
- `datasets`: the datasets to use, by `dataset_id`, or `nothing` for all.
- `exclude_datasets`: datasets to leave out.
- `weights`: weights replacing those of the database, as `trait => weight`
    or `curve_id => weight` pairs, with the trait or curve as a `Symbol`.
- `pseudo`: pseudo-data replacing those of [`defaultpseudodata`](@ref).

# Example

```julia
TraitQuery("Emydura_macquarii"; exclude=(:LJO,), weights=(:tL => 4.0,))
```
"""
@kwdef struct TraitQuery{TR,ETR,C,EC,R,ER,D,ED,W,P}
    species::String
    traits::TR = nothing
    exclude::ETR = ()
    curves::C = nothing
    exclude_curves::EC = ()
    references::R = nothing
    exclude_references::ER = ()
    datasets::D = nothing
    exclude_datasets::ED = ()
    weights::W = ()
    pseudo::P = nothing
end
TraitQuery(species::AbstractString; kw...) = TraitQuery(; species=String(species), kw...)

"""
    available_traits(db, species)
    available_traits(rows)

Print the data of `species`, one line per single value or curve, and return them
as a vector of `NamedTuple`s with fields `trait`, `curve`, `reference`,
`temperature`, `sex`, `measure`, `points`, `type`, and `skipped`, the reason
[`materialize`](@ref) leaves the data out, if it does.
"""
available_traits(db::DEBTraitDB, species::AbstractString) = available_traits(trait_rows(db, species))
function available_traits(rows)
    rows = collect(rows)
    isempty(rows) && throw(ArgumentError("No rows: is the species name in underscore format?"))
    query = TraitQuery(; species="")
    summary = map(_datasets(rows)) do group
        row = first(group)
        dataset = _is_curve(row) ? _curve(query, group, String[]) : _single_value(query, row)
        (; trait=Symbol(row.trait_name), curve=_curve_name(row), reference=_text(row.reference),
            temperature=_temperature(row), sex=_sex_name(row), measure=_text(row.measure),
            points=length(group), type=_type_name(row), skipped=dataset isa AbstractString ? dataset : missing)
    end
    _print_traits(stdout, summary)
    return summary
end
function _print_traits(io, summary)
    columns = (:trait, :curve, :reference, :temperature, :sex, :measure, :points, :type, :skipped)
    widths = (10, 12, 26, 12, 7, 10, 7, 32, 0)
    println(io, join(map(rpad, string.(columns), widths)))
    for s in summary
        cells = map(c -> _cell(getproperty(s, c)), columns)
        println(io, join(map(rpad, cells, widths)))
    end
end
_cell(::Missing) = "-"
_cell(x::typeof(1.0u"K")) =string(round(ustrip(u"°C", x); digits=1), " °C")
_cell(x) = string(x)
_type_name(row) = _is_curve(row) ?
    string(coalesce(_text(row.deb_y_type), "?"), " vs ", coalesce(_text(row.deb_x_type), "?")) :
    coalesce(_text(row.deb_field), "?")
