# =============================================================================
#  07_costs_of_reproduction.jl: direct and indirect costs of reproduction
#
#   What respirometry of a gravid female measures, and what it is made of
#   When the mother pays the reproduction overhead
#
#  Ginther et al. (2024, Science 384:763) estimate indirect costs as the extra
#  metabolism of a gravid over a non-gravid female, I = L T / 2. Jusup et al.
#  (2026, Ecol. Model. 522:111810) take the mother's perspective: she provisions
#  each offspring with E_0 (direct) at an overhead (1 - κ_R) / κ_R E_0 (indirect),
#  and the embryo's own metabolism is not hers. The outputs separate the two:
#  `heat`, `O2_consumption` etc. are of the gravid female as observed, the
#  `offspring_` outputs are the retained embryos' share, and `reproduction_overhead`
#  is the mother's indirect cost.
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

par_costs = (; par...,
    λ   = Const(0.5; units=nothing, label="max fraction of the year spawning"),
    f_S = Const(0.5; units=nothing, label="scaled supply from the mother, for Viviparity"),
)
cpar_costs = DEBtool_J.all_parameters(std_animal(), stripparams(par_costs))
E_0 = simulate(Simulator(; tspan), mbe_std)(0.0).metabolism.E   # the egg, J
female(reproduction) = DEBtool_J.rebuild(mbe_std; par=par_costs,
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(), reproduction))
run_female(reproduction) = simulate(Simulator(; tspan), female(reproduction))

days = 0.0:0.1:last(tspan)
# The days of the first clutch's gestation
function first_gestation(result)
    carrying = [state.metabolism.n_e > 0 for state in result(days)]
    start = findfirst(carrying)
    return days[start:findnext(!, carrying, start)-1]
end
integral(x, ts) = sum((x[2:end] .+ x[1:end-1]) ./ 2 .* diff(ts)) * u"d"   # trapezoidal
heat(outputs) = getproperty.(outputs, :heat)

# %% What respirometry measures -----------------------------------------------
#
# The same female, gravid or not: a BufferReproduction female never spawns, and
# is identical to the gravid one until ovulation. Her observed heat increment
# over gestation is Ginther et al.'s indirect cost.
non_gravid = run_female(BufferReproduction())
modes = (
    "ovoviviparous" => Ovoviviparity(),
    "viviparous, supply 0.5" => Viviparity(),
)
figure_respirometry = Figure(; size=(1100, 450))
for (i, (name, development)) in enumerate(modes)
    gravid = run_female(Spawning(; clutch_size=5, development, maternal_effect=FixedEggEnergy(E_0)))
    gestation = first_gestation(gravid)
    observed = outputs(gravid, gestation)
    increment = heat(observed) .- heat(outputs(non_gravid, gestation))
    embryos = getproperty.(observed, :offspring_heat)
    mother = increment .- embryos
    T = (last(gestation) - first(gestation)) * u"d"
    provisioned = DEBtool_J.offspring_cost(development, cpar_costs, E_0)   # direct, per offspring
    println(name, ", gestation ", round(u"d", T), ":")
    println("  observed increment, integrated  ", round(u"kJ", integral(increment, gestation); digits=2))
    println("  observed increment, L T / 2     ", round(u"kJ", last(increment) * T / 2; digits=2))
    println("  of which the embryos'           ", round(u"kJ", integral(embryos, gestation); digits=2))
    println("  of which the mother's           ", round(u"kJ", integral(mother, gestation); digits=2))
    println("  per offspring: provisioned      ", round(u"kJ", provisioned; digits=3),
        ", mother's overhead ", round(u"kJ", (1 - cpar_costs.κ_R) / cpar_costs.κ_R * provisioned; digits=3))
    x = gestation .- first(gestation)
    axis = Axis(figure_respirometry[1, i]; title=name, xlabel="days since ovulation",
        ylabel="heat over a non-gravid female (mW)")
    lines!(axis, x, ustrip.(u"mW", increment); label="observed")
    lines!(axis, x, ustrip.(u"mW", embryos); label="embryos", linestyle=:dash)
    lines!(axis, x, ustrip.(u"mW", mother); label="mother")
    lines!(axis, [0.0, last(x)], [0.0, ustrip(u"mW", last(increment))]; label="linear ramp, L T / 2", color=:grey)
    i == 1 && axislegend(axis; position=:lt)
end
display(figure_respirometry)
# The increment is the embryos' metabolism: the mother pays her overhead as she
# fills the buffer, gravid or not, so it cancels against the non-gravid female.
# Embryo metabolism rises with embryo size, so the linear ramp overestimates it.

# %% When the overhead is paid ----------------------------------------------------
#
# In the standard DEB model the overhead (1 - κ_R) p_R is dissipated as p_R fills
# the buffer. With batch preparation it can instead be dissipated as the buffer
# becomes eggs, `OverheadOnConversion()`, so that it shows during vitellogenesis
# (cf. Van Dyke & Beaupre 2011), and on any supply to the embryos.
timings = (
    "on allocation (standard DEB)" => OverheadOnAllocation(),
    "on conversion (vitellogenesis, supply)" => OverheadOnConversion(),
)
figure_overhead = Figure(; size=(900, 450))
axis = Axis(figure_overhead[1, 1]; xlabel="time (d)", ylabel="reproduction overhead (J/d)")
for (name, overhead) in timings
    result = run_female(Spawning(; clutch_size=5, development=Viviparity(),
        maternal_effect=FixedEggEnergy(E_0), batch=BatchPreparation(; size=ClutchBatchSize(), overhead)))
    puberty = ustrip(u"d", last(transition_times(result)[2]))
    window = puberty:1.0:min(puberty + 1500, last(tspan))
    lines!(axis, window, ustrip.(u"J/d", getproperty.(outputs(result, window), :reproduction_overhead)); label=name)
end
axislegend(axis; position=:lt)
display(figure_overhead)
# On conversion, the overhead comes in bursts while each batch is prepared and the
# embryos are supplied; respirometry would then see it in the gravid female.
