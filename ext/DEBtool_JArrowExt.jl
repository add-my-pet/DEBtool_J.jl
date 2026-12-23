module DEBtool_JArrowExt

using Arrow, DEBtool_J

# The columns of the export that the mapping reads
const COLUMNS = (:trait_name, :value, :unit, :temperature, :x_value, :x_unit, :weights,
    :curve_id, :reference, :dataset_id, :f, :sex, :measure, :x_since, :deb_field, :deb_transition,
    :deb_sex, :deb_x_type, :deb_y_type, :deb_temperature_required, :temperature_varies,
    :temperature_assumed, :f_estimated, :deb_food_required)

# Each export is read once until it is rebuilt; Arrow maps the file rather than loading it
const TABLES = Dict{Tuple{String,Float64},Arrow.Table}()
const TABLES_LOCK = ReentrantLock()

function DEBtool_J._trait_rows(db::DEBtool_J.DEBTraitDB, species::AbstractString)
    path = abspath(db.path)
    isfile(path) || throw(ArgumentError("No DEB trait database at $path"))
    key = (path, mtime(path))
    table = lock(TABLES_LOCK) do
        haskey(TABLES, key) && return TABLES[key]
        filter!(((cached, _),) -> first(cached) != path, TABLES)
        TABLES[key] = Arrow.Table(path)
    end
    names = table.taxon_name_underscore
    columns = map(name -> getproperty(table, name), COLUMNS)
    return [NamedTuple{COLUMNS}(map(column -> column[i], columns))
            for i in eachindex(names) if isequal(names[i], species)]
end

end
