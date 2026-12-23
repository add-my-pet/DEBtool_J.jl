# =============================================================================
#  06_feeding.jl: food density, stomach, starvation and discrete prey
#
#   Food density and the functional response
#   A stomach: digestion after the last meal
#   Starvation rules (Kooijman 2010, sections 4.1.4-4.1.5 of the comments)
#   Reproduction while starving
#   Discrete prey, and the gape that limits them
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Setup ----------------------------------------------------------------------
include(joinpath(@__DIR__, "turtle.jl"))   # packages, the turtle parameters, mbe_std, curve

# %% Food density, stomach and starvation ----------------------------------
#
# Three more parts of a DEBAnimal, set by keyword like `reproduction`; see their
# docstrings, e.g. `?Stomach`:
#
# - food: `ScaledFood()` reads the environment's `food` as f; `FoodDensity()`
#   reads it as density X, with f = X / (K + X) and K a parameter.
# - stomach: `Stomach()` stores food as E_s (J), up to E_sm L³, so the animal keeps
#   assimilating after it stops feeding. `ReproductiveCrowding()` lets the buffer
#   and retained young take stomach space.
# - starvation: `NoStarvationRule()`, the standard model, shrinks structure at once.
#   `BufferFirst()` (Kooijman 2010, comments on 4.1.4-4.1.5) pays from the buffer
#   first, then shrinks and lowers maturity, and dies at δ_X of its largest length
#   (`StarvationDeath()`) or keeps shrinking (`Shrink()`).
#
# NicheMapR's DEB has the same pieces: foodmode/X with K, E_sm, and starvemode.
par_feeding = (; par...,
    K    = Const(10.0;  units=nothing,      label="half-saturation food density"),
    E_sm = Const(800.0; units=u"J/cm^3",    label="[E_sm], max stomach energy"),
    δ_X  = Const(0.8;   units=nothing,      label="shrinking at starvation death"),
)
feeding_model(; kw...) = DEBtool_J.rebuild(mbe_std; par=par_feeding,
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(), kw...))

# %% Food density ----------------------------------------------------------------
#
# The environment's food is now X, in the units of K
densities = [5.0, 10.0, 40.0]
figure_density = Figure(; size=(800, 450))
axis = Axis(figure_density[1, 1]; xlabel="time since fertilisation (d)", ylabel="physical length (cm)")
days = 0.0:5.0:6000.0
for X in densities
    environment_X = ConstantEnvironment(; temperature=u"K"(22.0u"°C"), food=X, temperatureresponse)
    lines!(axis, days, curve(DEBtool_J.rebuild(feeding_model(; food=FoodDensity()); environment=environment_X), days);
        label="X = $X, f = $(round(X / (10 + X); digits=2))")
end
axislegend(axis; position=:rb)
display(figure_density)

# %% Stomach ---------------------------------------------------------------------
#
# Food stops at day 4000, after puberty
starve_days = collect(0.0:1.0:6000.0)
food_stops = Environment(;
    time=starve_days,
    temperature=fill(u"K"(22.0u"°C"), length(starve_days)),
    food=[d < 4000 ? 1.0 : 0.0 for d in starve_days],
    temperatureresponse, interpolation=LinearInterpolation,
)
starving(; kw...) = simulate(Simulator(; tspan=(0.0, 6000.0)),
    DEBtool_J.rebuild(feeding_model(; kw...); environment=food_stops))

# Digestion carries on after the last meal
with_stomach = starving(; stomach=Stomach())
without = starving()
digestion_days = 3995.0:0.05:4025.0
figure_stomach = Figure(; size=(800, 600))
axis = Axis(figure_stomach[1, 1]; ylabel="assimilation p_A (J/d)")
for (name, result) in ("no stomach" => without, "stomach" => with_stomach)
    lines!(axis, digestion_days, [ustrip(u"J/d", o.p_A) for o in outputs(result, digestion_days)]; label=name)
end
axislegend(axis; position=:lb)
lines!(Axis(figure_stomach[2, 1]; xlabel="time (d)", ylabel="gut fullness"),
    digestion_days, getproperty.(outputs(with_stomach, digestion_days), :gut_fullness))
display(figure_stomach)

# %% Starvation rules ------------------------------------------------------------
#
# Structure, buffer and survival after food stops
rules = (
    "standard (shrinking)" => NoStarvationRule(),
    "buffer first, then death" => BufferFirst(),
    "buffer first, then shrinking" => BufferFirst(; fallback=Shrink()),
)
figure_starvation = Figure(; size=(800, 700))
axis_L = Axis(figure_starvation[1, 1]; ylabel="physical length (cm)")
axis_R = Axis(figure_starvation[2, 1]; ylabel="reproduction buffer E_R (J)")
axis_H = Axis(figure_starvation[3, 1]; xlabel="time since fertilisation (d)", ylabel="maturity E_H (J)")
for (name, starvation) in rules
    starved = starving(; starvation)
    death = time_of_death(starved)
    last_day = isnothing(death) ? 6000.0 : ustrip(u"d", death)
    starved_days = 3800.0:1.0:last_day
    starved_outputs = outputs(starved, starved_days)
    linestyle = starvation isa BufferFirst && starvation.fallback isa Shrink ? :dash : :solid
    lines!(axis_L, starved_days, ustrip.(u"cm", getproperty.(starved_outputs, :L_w)); label=name, linestyle)
    lines!(axis_R, starved_days, ustrip.(u"J", getproperty.(starved_outputs, :E_R)); linestyle)
    lines!(axis_H, starved_days, ustrip.(u"J", getproperty.(starved_outputs, :E_H)); linestyle)
    isnothing(death) || scatter!(axis_L, [last_day], [ustrip(u"cm", last(starved_outputs).L_w)]; color=:black, marker=:xcross)
    println(rpad(name, 30), isnothing(death) ? "alive at 6000 d" : "dies at $(round(u"d", death))")
end
axislegend(axis_L; position=:lb)
display(figure_starvation)
# The standard model shrinks at once, and maturity maintenance drives E_R negative.
# Buffer first holds length until E_R is spent, then shrinks and rejuvenates, dying
# at 80% of its largest length; kept shrinking, it dies later of ageing, which
# shrinking speeds up (the -r q term).

# %% Reproduction while starving ----------------------------------------------------
#
# Spawning (05_reproduction.jl) depends on feeding twice:
# - Eggs get the mother's reserve density e by default, and reach birth only if
#   e l_b² (g + l_b) / (g + e) > k v_Hb (Kooijman 2010, comments on 2.9), so a
#   thinner mother does not ovulate.
# - With BufferFirst, a mother whose buffer pays maintenance holds back offspring,
#   like short-day pond snails; `BufferFirst(; spawning=true)` keeps spawning, like
#   long-day ones.
DEBtool_J.minimum_viable_reserve_density(cpar)   # the turtle's lowest e for viable eggs

# %% Discrete prey ----------------------------------------------------------------
#
# Food can also come as items, e.g. rats swallowed by a snake:
#
#   Prey(; energy, width)                    an item's energy (J) and width (cm)
#   Stomach(; gape=Gape(ratio))              gape width = ratio × physical length
#   can_ingest(metabolism, stage, state, par, prey)   fits the gape and the stomach
#   ingest(metabolism, state, prey)          the state with the prey in the stomach
#
# In a callback the ODE parameters hold the animal's `components` (food, stomach,
# starvation and reproduction), which these accept in place of the animal.
#
# Encounters come from a behaviour model (AnimalMapper.jl, BiophysicalBehaviour.jl).
# This minimal one meets a prey every `interval` days, each kind in turn, and
# swallows it if it can. Meals show in E_s and gut_fullness, not in p_X.
struct Predation{P} <: DEBtool_J.AbstractBehavior
    prey::P
    interval::Float64
end
# Experiences the environment as without behaviour
DEBtool_J.rates(s::DEBtool_J.AbstractScaling, state, stage::DEBtool_J.AbstractLifeStage, ::Predation, mbe, t) =
    DEBtool_J.rates(s, state, stage, DEBtool_J.NullBehavior(), mbe, t)
function DEBtool_J.event_callback(stage, transition::DEBtool_J.AbstractTransition, b::Predation, template)
    encounter(u, t, integrator) = t > 0 && rem(t, b.interval) == 0
    function swallow!(integrator)
        (; components, par) = integrator.p.val
        prey = b.prey[mod1(round(Int, integrator.t / b.interval), length(b.prey))]
        update_state!(integrator, template) do state
            m = state.metabolism
            can_ingest(components, stage, m, par, prey) || return state
            merge(state, (; metabolism=ingest(components, m, prey)))
        end
    end
    # Make the solver stop at each encounter
    schedule(callback, u, t, integrator) = foreach(τ -> DEBtool_J.SciMLBase.add_tstop!(integrator, τ),
        (ceil(t / b.interval) * b.interval):b.interval:last(integrator.sol.prob.tspan))
    return DEBtool_J.SciMLBase.DiscreteCallback(encounter, swallow!; initialize=schedule)
end

# A snake-like turtle with a large stomach, feeding on lizards and rats. Rats fit
# its gape once its physical length reaches 1.4 / 0.4 = 3.5 cm.
par_prey = (; par...,
    E_sm = Const(3000.0; units=u"J/cm^3", label="[E_sm], max stomach energy"),
)
lizard = Prey(; energy=2000.0u"J", width=0.8u"cm")
rat = Prey(; energy=20_000.0u"J", width=1.4u"cm")
hunting(prey) = DEBtool_J.rebuild(mbe_std; par=par_prey, behavior=Predation(prey, 2.0),
    environment=ConstantEnvironment(; temperature=u"K"(22.0u"°C"), food=0.0, temperatureresponse),
    metabolism=std_animal(; temperatureresponse=ArrheniusResponse(),
        stomach=Stomach(; gape=Gape(0.4))))

days = 0.0:2.0:4000.0
figure_prey = Figure(; size=(800, 600))
axis_L = Axis(figure_prey[1, 1]; ylabel="physical length (cm)")
axis_s = Axis(figure_prey[2, 1]; xlabel="time since fertilisation (d)", ylabel="gut fullness")
for (name, prey) in ("lizards" => (lizard,), "lizards and rats" => (lizard, rat))
    hunted = simulate(Simulator(; tspan=(0.0, 4000.0)), hunting(prey))
    hunted_outputs = outputs(hunted, days)
    lines!(axis_L, days, ustrip.(u"cm", getproperty.(hunted_outputs, :L_w)); label=name)
    lines!(axis_s, days, getproperty.(hunted_outputs, :gut_fullness))
end
hlines!(axis_L, [ustrip(u"cm", rat.width) / 0.4]; color=:grey50, linestyle=:dash)
axislegend(axis_L; position=:rb)
display(figure_prey)
# Before rats fit the gape, the animal offered both misses every other meal and
# grows slower; once they fit (dashed line), it outgrows the lizard eater.
