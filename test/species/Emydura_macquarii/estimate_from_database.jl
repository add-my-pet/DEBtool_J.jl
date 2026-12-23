# Estimate Emydura macquarii from the DEB trait database, and compare with the
# estimate from its hand-written mydata file.
#
# Needs Arrow.jl, which loads DEBtool_J's reader of the database (`] add Arrow`),
# and ENV["DEB_TRAITS_PATH"] set to the DEB_traits folder.

using DEBtool_J, Arrow, ModelParameters, Unitful

species = "Emydura_macquarii"
folder = @__DIR__

# %% What the database has for the species
db = DEBTraitDB()
available_traits(db, species);

# %% Estimation data from the database, with the pseudo-data of the mydata file
pseudo = (; k=Weighted(0.1, 0.3), k_J=Weighted(0.0, 0.002u"d^-1"))
(; data, skipped, assumed) = materialize(TraitQuery(species; pseudo), db)
skipped   # data left out, with the reasons
assumed   # e.g. time origins taken as birth
data.data

# %% The same from the mydata file
mydata = include(joinpath(folder, "mydata_$species.jl"))
mydata.data

# %% Estimate from each
(; organism, par) = include(joinpath(folder, "pars_init_$species.jl"))
par = StaticModel(par)
estimator = Estimator(; max_step_number=5000, max_fun_evals=5000)
fit_mydata, _, _, loss_mydata = estimate(estimator, organism, par, mydata)
fit_database, _, _, loss_database = estimate(estimator, organism, par, data)

# %% Compare the parameters
println(rpad("", 8), rpad("mydata", 26), rpad("database", 26), "difference")
for (name, a, b) in zip(fit_mydata[:fieldname], fit_mydata[:val], fit_database[:val])
    difference = iszero(a) ? "" : string(round(100 * (b - a) / a; digits=2), " %")
    println(rpad(name, 8), rpad(a, 26), rpad(b, 26), difference)
end
println("loss: mydata ", loss_mydata, ", database ", loss_database)
