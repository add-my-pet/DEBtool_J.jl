# =============================================================================
#  02_life_cycles.jl: other AmP model types with DEBtool_J
#
#   Metabolic acceleration: the abj model
#   Other life cycles: sbp, asj, insects
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# %% Metabolic acceleration: the abj model ---------------------------------------
#
# In abj, the juvenile is a V1-morph from birth to E_Hj: {p_Am} and v are
# multiplied by s_M = L / L_b. From E_Hj it is an isomorph again, keeping s_M.
# The animal starts slower than usual, then speeds up. An abj version of our
# turtle starts at half speed: z and v halved, and E_Hj where s_M reaches 2,
# after which it has the std turtle's {p_Am} and v.
#
# This is a different life cycle: a new transition, `Metamorphosis()` at E_Hj,
# splits the juvenile stage, and the morph says how each stage grows:
#   V1Morph               - accelerating, s_M tracks L
#   Accelerated{Isomorph} - isomorph keeping the s_M reached at E_Hj
slowdown = 2.0
par_abj = (; par...,
    z    = Param(par.z.val / slowdown; units=nothing, label="zoom factor"),
    v    = Param(par.v.val / slowdown; units=u"cm/d", label="energy conductance"),
    E_Hj = Param(1.2575e+05; units=u"J", label="maturity at end of acceleration"), # s_M = 2 here
)

organism_abj = abj_animal(;
    temperatureresponse=ArrheniusResponse(),
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile{V1Morph,Feeding}(),                     # birth -> E_Hj, accelerating
        Metamorphosis() => Juvenile{Accelerated{Isomorph},Feeding}(), # E_Hj -> E_Hp
        Puberty() => Adult{Accelerated{Isomorph},Feeding}(),        # still accelerated
    ),
)
DEBtool_J.morph.(values(DEBtool_J.lifestages(DEBtool_J.lifecycle(organism_abj))))

# `rebuild` copies with some fields replaced
mbe_abj = DEBtool_J.rebuild(mbe_std; metabolism=organism_abj, par=par_abj)
result_abj = simulate(Simulator(; tspan), mbe_abj)

# A trap: a plain `Adult()` is not accelerated, so s_M falls back to 1 at puberty
organism_trap = abj_animal(;
    temperatureresponse=ArrheniusResponse(),
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile{V1Morph,Feeding}(),
        Metamorphosis() => Juvenile{Accelerated{Isomorph},Feeding}(),
        Puberty() => Adult(),                  # <- loses acceleration
    ),
)

model_colors = Dict(
    "std" => :steelblue, "abj" => :darkorange, "abj, unaccelerated adult" => :grey50,
    "sbp" => :seagreen, "asj" => :purple,
)

days = 0.0:5.0:6000.0
runs = (
    "std" => mbe_std,
    "abj" => mbe_abj,
    "abj, unaccelerated adult" => DEBtool_J.rebuild(mbe_abj; metabolism=organism_trap),
)
figure_acceleration = Figure(; size=(800, 700))
axis_length = Axis(figure_acceleration[1, 1]; ylabel="physical length (cm)")
axis_acceleration = Axis(figure_acceleration[2, 1]; xlabel="time since fertilisation (d)", ylabel="acceleration s_M")
for (name, mbe) in runs
    color = model_colors[name]
    linestyle = name == "abj, unaccelerated adult" ? :dash : :solid
    lines!(axis_length, days, curve(mbe, days); label=name, color, linestyle)
    lines!(axis_acceleration, days, curve(mbe, days; variable=:s_M); label=name, color, linestyle)
end
axislegend(axis_length; position=:rb)
display(figure_acceleration)
# The abj turtle hatches later, then catches up to the std turtle's size; with an
# unaccelerated adult, growth stalls at puberty.

# %% Other life cycles ----------------------------------------------------------
#
# A new model type is a new list of stages, not new ODE code.

sbp = LifeCycle(                     # growth stops at puberty
    Fertilization() => Embryo(),
    Birth() => Juvenile(),
    Puberty() => Adult{NoGrowth,Feeding}(),
)
asj = LifeCycle(                     # acceleration delayed until E_Hs
    Fertilization() => Embryo(),
    Birth() => Juvenile(),
    Onset{V1Morph}() => Juvenile{V1Morph,Feeding}(),
    Metamorphosis() => Juvenile{Accelerated{Isomorph},Feeding}(),
    Puberty() => Adult{Accelerated{Isomorph},Feeding}(),
)
hex3 = DEBtool_J.lifecycle(hex_animal(3))   # insect: 3 instars, pupa, imago

mbe_sbp = DEBtool_J.rebuild(mbe_std; metabolism=DEBtool_J.DEBAnimal(; lifecycle=sbp))
mbe_asj = DEBtool_J.rebuild(mbe_abj;
    metabolism=DEBtool_J.DEBAnimal(; lifecycle=asj),
    par=(; par_abj..., E_Hs=Param(4.0e4; units=u"J", label="maturity at start of acceleration")),
)
figure_lifecycles = Figure(; size=(800, 500))
axis = Axis(figure_lifecycles[1, 1]; xlabel="time since fertilisation (d)", ylabel="physical length (cm)")
for (name, mbe) in ("std" => mbe_std, "sbp" => mbe_sbp, "abj" => mbe_abj, "asj" => mbe_asj)
    lines!(axis, days, curve(mbe, days); label=name, color=model_colors[name])
end
axislegend(axis; position=:rb)
display(figure_lifecycles)
# asj accelerates for less of its growth, so keeps part of the slowdown.

# The ODE code asks the stage's type for the form of each process
# (src/animals/ode/rates.jl), e.g.
#     stage_food(::Feeding, f) = f              stage_food(::NoFeeding, f) = 0
#     growth_rate(::AbstractMorph, r) = r       growth_rate(::NoGrowth, r) = 0
DEBtool_J.stage_food(Adult{Isomorph,NoFeeding}(), 0.8)                         # 0.0
DEBtool_J.growth_rate(DEBtool_J.morph(Adult{NoGrowth,Feeding}()), 0.01u"1/d")   # 0.0 d^-1
# So the code reads like the life cycle, features combine freely across stages,
# and each life cycle compiles to specialised code.
