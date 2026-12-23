module TraitDatabaseTests

using Arrow, DEBtool_J, Test, Unitful

const COLUMNS = (:trait_name, :value, :unit, :temperature, :x_value, :x_unit, :weights,
    :curve_id, :reference, :dataset_id, :f, :sex, :measure, :x_since, :deb_field, :deb_transition,
    :deb_sex, :deb_x_type, :deb_y_type, :deb_temperature_required, :temperature_varies,
    :temperature_assumed, :f_estimated, :deb_food_required)
# A database row, empty unless given
row(; kw...) = merge(NamedTuple{COLUMNS}(ntuple(_ -> missing, length(COLUMNS))), (; kw...))
curve(trait, id, xs, ys; kw...) = [row(; trait_name=trait, curve_id=id, x_value=x, value=y, weights=1.0, f=1.0,
    deb_field="variate", deb_temperature_required=true, kw...) for (x, y) in zip(xs, ys)]
growth(id, T; kw...) = curve("tL", id, [100.0, 200.0], [5.0, 8.0]; temperature=T, unit="cm", x_unit="d",
    deb_x_type="Time", deb_y_type="Length", x_since="birth", kw...)
birth_age(age, T; kw...) = row(; trait_name="ab", value=age, unit="d", temperature=T, weights=1.0, f=1.0,
    deb_field="timesincefertilisation", deb_transition="Birth", deb_temperature_required=true, kw...)
query(; kw...) = TraitQuery("Testus_testus"; kw...)

@testset "One dataset per curve, with its own temperature and sex" begin
    rows = [birth_age(60.0, 293.15); growth("tL_f", 293.15; sex="female"); growth("tL_m", 303.15; sex="male", dataset_id="B")]
    (; data, skipped) = materialize(query(), rows)
    female, male = data.data.variate
    @test female isa Univariate{<:Time,<:Female{<:Length}}
    @test male isa AtTemperature
    @test male.t == 303.15u"K" && male.val.dependent isa Male
    @test data.temperature == 293.15u"K"
    @test isempty(skipped)
    # Choosing curves and datasets
    @test length(materialize(query(; exclude_curves=(:tL_m,)), rows).data.data.variate) == 1
    @test length(materialize(query(; exclude_datasets=("B",)), rows).data.data.variate) == 1
    # Rows from any reader
    @test length(materialize(query(), (r for r in rows)).data.data.variate) == 2
end

@testset "Times since metamorphosis" begin
    rows = growth("tL", 293.15; x_since="metamorphosis")
    @test only(materialize(query(), rows).data.data.variate).independent isa TimeSince{Metamorphosis}
    # A curve without a time origin is taken as since birth, and that is reported
    (; data, assumed) = materialize(query(), growth("tL", 293.15; x_since=missing))
    @test only(data.data.variate).independent isa Time
    @test assumed == ["tL: times since birth"]
end

@testset "Temperatures in °C" begin
    rows = curve("Tab", "Tab", [15.0, 25.0], [120.0, 50.0]; unit="d", x_unit="C",
        deb_x_type="Temperature", deb_y_type="Period{Fertilization,Birth}", deb_temperature_required=false)
    variate = only(materialize(query(), rows).data.data.variate)
    @test variate.independent.val ≈ [288.15, 298.15]u"K"
    @test variate.dependent isa Period{Fertilization,Birth}
end

@testset "Data without a required temperature are skipped" begin
    rows = [birth_age(60.0, missing); birth_age(40.0, 303.15); growth("tL", missing)]
    (; data, skipped) = materialize(query(), rows)
    @test data.data.timesincefertilization == (Birth(40.0u"d"),)
    @test isnothing(data.data.variate)
    @test [s.trait for s in skipped] == [:ab, :tL]
    @test all(s -> s.reason == "no temperature", skipped)
    # Body temperatures assumed by the database are reported
    (; data, assumed) = materialize(query(), growth("tL", 311.15; temperature_assumed=true))
    @test data.temperature == 311.15u"K"
    @test assumed == ["body temperature for: tL"]
    # Temperatures that change over time are not supported yet
    (; skipped) = materialize(query(), [birth_age(60.0, 293.15); growth("tL", 293.15; temperature_varies=true)])
    @test only(skipped).reason == "temperature changes over time, not supported yet"
end

@testset "Gestation times are ages at birth, each at its own temperature" begin
    gestation(age, T) = row(; trait_name="tg", value=age, unit="d", temperature=T, weights=1.0, f=1.0,
        deb_field="gestation", deb_temperature_required=true)
    (; data) = materialize(query(), [gestation(30.0, 310.15), gestation(40.0, 300.15), birth_age(60.0, 310.15)])
    @test isnothing(data.data.gestation)
    @test data.data.timesincefertilization ==
        (Birth(30.0u"d"), Birth(AtTemperature(300.15u"K", 40.0u"d")), Birth(60.0u"d"))
end

@testset "Food levels" begin
    rows = [birth_age(60.0, 293.15; f=0.8); growth("tL", 293.15; f=missing)]
    (; data, assumed) = materialize(query(), rows)
    @test only(data.data.timesincefertilization) == Birth(AtFood(0.8, 60.0u"d"))
    @test only(data.data.variate) isa Univariate
    @test assumed == ["f = 1 for: tL"]
    @test only(materialize(query(), growth("tL", 293.15; f=0.8)).data.data.variate) isa AtFood
    # Data that need no food level assume none
    @test isempty(materialize(query(), growth("tL", 293.15; f=missing, deb_food_required=false)).assumed)
    # Estimated food levels are not supported yet
    (; skipped) = materialize(query(), [birth_age(60.0, 293.15); growth("tL", 293.15; f=missing, f_estimated=true)])
    @test only(skipped).reason == "food level estimated, not supported yet"
end

@testset "Skipped data are listed" begin
    rows = [birth_age(60.0, 293.15);
        curve("LdL", "LdL", [5.0, 10.0], [0.1, 0.05]; temperature=293.15, unit="cm/d", x_unit="cm", deb_x_type="Length")]
    (; skipped) = materialize(query(), rows)
    @test only(skipped).trait == :LdL
    @test only(skipped).reason == "no deb_y_type"
end

@testset "Reading an Arrow export" begin
    rows = [birth_age(60.0, 293.15); growth("tL", 293.15)]
    exported = [rows; birth_age(30.0, 293.15)]
    species = [fill("Testus_testus", length(rows)); "Otherus_otherus"]
    column(name) = (v = [r[name] for r in exported]; eltype(v) === Missing ? Vector{Union{Missing,String}}(v) : v)
    path = joinpath(mktempdir(), "traits_build_julia.arrow")
    Arrow.write(path, (; taxon_name_underscore=species, (name => column(name) for name in COLUMNS)...))
    db = DEBTraitDB(path)
    @test length(trait_rows(db, "Testus_testus")) == 3
    @test only(materialize(query(), db).data.data.timesincefertilization) == Birth(60.0u"d")
end

end
