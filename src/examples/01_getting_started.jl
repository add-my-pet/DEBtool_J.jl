# =============================================================================
#  01_getting_started.jl: simulating Dynamic Energy Budget models with DEBtool_J
#
#   Julia in five minutes
#   Parameters, with units           (≈ pars_init_my_pet.m)
#   Life cycles: stages and transitions (≈ AmP typified models)
#   Running a simulation             (≈ NicheMapR's DEB())
#   How a simulation works
#
#  The other demos: 02_life_cycles, 03_environment, 04_outputs, 05_reproduction,
#  06_feeding, 07_costs_of_reproduction, 08_metabolic_scaling, and interactive.jl. Each starts from turtle.jl.
#
#  In VS Code with the Julia extension, Shift+Enter runs the block (`# %%`) at
#  the cursor. Start Julia with `julia --project=.`; GLMakie must be installed
#  in your global environment (`] add GLMakie`).
# =============================================================================

# %% Julia in five minutes ---------------------------------------------------
#
# - `using X` loads package X, like `library(X)` in R. Indexing starts at 1.
# - Greek letters are ordinary characters: \kappa then TAB gives κ.
# - `(; a = 1, b = 2)` is a NamedTuple, like an R list or MATLAB struct:
#   `nt.a` gets a field, `(; a, b) = nt` unpacks several.
# - `x...` splats a collection into its parts, e.g. to merge NamedTuples.
# - A dot broadcasts any function over an array: `f.(xs)`, `xs .* 2`.
# - `a => b` is a Pair; life cycles are written `Transition() => Stage()`.
# - Julia picks the method of a function from the types of its arguments
#   (multiple dispatch). Types like `Juvenile{V1Morph,Feeding}()` carry the model
#   structure, so there are no `if stage == 2` branches as in NicheMapR's DEB.R.
# - `u"cm/d"` attaches units (Unitful.jl), which carry through arithmetic.

# %% Setup ----------------------------------------------------------------------
#
# turtle.jl loads the packages,
#   using DEBtool_J
#   using Unitful            # u"J", u"cm", u"d", ...
#   using ModelParameters    # Param / Const and the Model table
#   using DataInterpolations # interpolating forcing data
#   using GLMakie            # plotting, including plot_powers, plot_weights, plot_outputs
# and defines the turtle the demos simulate. The sections below explain it.
include(joinpath(@__DIR__, "turtle.jl"))

# %% Parameters ---------------------------------------------------------------
#
# Parameters are a NamedTuple, like `pars_init_my_pet.m`. ModelParameters.jl tags
# values with units, labels or bounds:
#   Param(value; units, label)  - free (`free` = 1 in DEBtool_M)
#   Const(value; units, label)  - fixed (`free` = 0)
# `Model(par)` gathers every Param into a table, which is how estimation reads
# and writes the free parameters. `stripparams` removes the tags, leaving values
# with units. For simulation, Param and Const behave the same.

# %% Chemistry ---------------------------------------------------------------
#
# `defaultchemistry(phylum, class)` is `addchem.m`: Consts for
#   d_X ... d_P   dry densities of food, structure, reserve, faeces
#   mu_X ... mu_N chemical potentials of the organics and minerals
#   n_CX ... n_NN chemical indices (C, H, O, N per C-atom)
# Only two things depend on the taxon: d_V (0.3 g/cm^3 for reptiles and mammals,
# 0.2 for fish, 0.17 for insects), and the N-waste: ammonia, urea or uric acid,
# the types Ammonoletic(), Ureotelic(), Uricotelic(), which set n_*N, mu_N and h_N.

phylum = "Chordata"
class = "Reptilia"
chem = defaultchemistry(phylum, class)
pairs(stripparams(chem))   # one entry per line, with units

for (p, c) in (("Chordata", "Reptilia"), ("Chordata", "Mammalia"),
               ("Chordata", "Actinopterygii"), ("Arthropoda", "Insecta"))
    ch = stripparams(defaultchemistry(p, c))
    println(rpad(c, 16), "N-waste C:H:O:N = ", (ch.n_CN, ch.n_HN, ch.n_ON, ch.n_NN),
        "   mu_N = ", ch.mu_N, "   d_V = ", ch.d_V)
end

# Override entries after the splat: later entries win
chem_custom = (; defaultchemistry(phylum, class; d_V=0.25u"g/cm^3")...,
    n_HE = Const(1.6; units=nothing, label="chem. index of hydrogen in reserve"),
)
stripparams(chem_custom)[(:d_V, :n_HE)]

# %% The full parameter set: a std fit for Emydura macquarii ------------------
#
# turtle.jl defines `par`, the parameters of a std fit for the Murray River
# turtle; open it to see them. Each Param and Const has units and a label.

pairs(stripparams(par))

m = Model(par)   # free parameters only
m[:fieldname]
m[:val]

pars = stripparams(par)
pars.p_M      # 16.4025 J d^-1 cm^-3

# Compound parameters (p_Am, E_m, g, L_m, k_M, κ_G, eta_O, n_M, ...), like
# `parscomp_st.m`. `simulate` computes them; they depend on the life cycle.
cpar = DEBtool_J.all_parameters(std_animal(), pars)
cpar.L_m, cpar.E_m, cpar.g, cpar.κ_G

# %% Life cycles ----------------------------------------------------------------
#
# An AmP model type is a sequence of life stages, each started by a transition:
#
#     Fertilization() => Embryo(),   # no feeding, until E_H = E_Hb
#     Birth()         => Juvenile(), # feeds and grows, until E_H = E_Hp
#     Puberty()       => Adult(),    # 1-κ flux to the reproduction buffer E_R, until death
#
# The STAGE sets the model structure: feeding, growth (isomorph, V1-morph, none),
# and where the 1-κ flux goes. The TRANSITION sets when the stage starts, and so
# when the stage before it ends.
# Constructors give the AmP types: std_animal, stf_animal, stx_animal, ssj_animal,
# sbp_animal, abj_animal, abp_animal, asj_animal, hep_animal, hax_animal, hex_animal(N).

organism_std = std_animal(;   # the default life cycle, written out
    temperatureresponse=ArrheniusResponse(),
    lifecycle=LifeCycle(
        Fertilization() => Embryo(),
        Birth() => Juvenile(),
        Puberty() => Adult(),
    ),
)
lc = DEBtool_J.lifecycle(organism_std)
stages = values(DEBtool_J.lifestages(lc))
values(DEBtool_J.transitions(lc))

# `Juvenile()` is short for `Juvenile{Isomorph,Feeding}()`
DEBtool_J.morph.(stages)     # (Isomorph(), Isomorph(), Isomorph())
DEBtool_J.feeding.(stages)   # (NoFeeding(), Feeding(), Feeding())

# %% Running a simulation --------------------------------------------------------
#
# A MetabolismBehaviorEnvironment bundles the organism, the environment
# (temperature and f through time) and the parameters. Behaviour defaults to none.
#
# The temperature correction is computed when the environment is built, so build
# its temperature response from the parameters, to use your T_ref and T_A:
temperatureresponse = ArrheniusResponse(pars)

environment = ConstantEnvironment(;
    temperature=u"K"(22.0u"°C"),
    food=1.0,                       # scaled functional response f
    temperatureresponse,
)
environment.tempcorrection          # TC at 22 °C

mbe_std = DEBtool_J.MetabolismBehaviorEnvironment(; metabolism=organism_std, environment, par)

# Days from fertilisation, starting from the egg reserve E_0 (as `get_ue0`)
tspan = (0.0, 6000.0)
result_std = simulate(Simulator(; tspan), mbe_std)

# The solver works without units; the result puts them back
result_std(100.0)                 # (; metabolism=(; E, L, E_H, E_R, s_M, q, h_A, S), behavior, environment)
result_std(100.0u"d").metabolism
# E (J) reserve, L (cm) STRUCTURAL length, E_H (J) maturity, E_R (J) reproduction
# buffer, s_M acceleration (1 in std), q (1/d²) and h_A (1/d) ageing, S survival.
# The animal dies, ending the simulation, when S falls to 0.5: see `time_of_death`.
# Physical length is L / del_M, and V = L^3 (NicheMapR uses V).
#
# `times` and `states` give the solver's steps; calling the result with a range
# interpolates.
days = 0.0:1.0:last(tspan)
metabolic_states = [state.metabolism for state in result_std(days)]
E   = getproperty.(metabolic_states, :E)
L   = getproperty.(metabolic_states, :L)
E_H = getproperty.(metabolic_states, :E_H)
E_R = getproperty.(metabolic_states, :E_R)

V = L .^ 3
L_w = L ./ pars.del_M
e = (E ./ V) ./ cpar.E_m                      # scaled reserve density

# The buffer only accumulates: offspring are κ_R E_R / E_0 (see 05_reproduction.jl)
E_0 = result_std(0.0).metabolism.E
N_eggs = pars.κ_R .* E_R ./ E_0

# A Makie Figure, with an Axis per panel at [row, column]
figure_state = Figure(; size=(900, 700))
panels = (
    "length L_w (cm)" => ustrip.(u"cm", L_w),
    "reserve E (J)" => ustrip.(u"J", E),
    "maturity E_H (J)" => ustrip.(u"J", E_H),
    "reproduction buffer E_R (J)" => ustrip.(u"J", E_R),
    "scaled reserve density e" => e,
    "cumulative eggs" => N_eggs,
)
for (i, (label, values)) in enumerate(panels)
    axis = Axis(figure_state[cld(i, 2), mod1(i, 2)]; xlabel="time since fertilisation (d)", ylabel=label)
    lines!(axis, days, values)
end
display(figure_state)

# %% How a simulation works ------------------------------------------------------
#
# For each stage, `simulate`:
#   1. adjusts the state on entering the stage (e.g. a pupa turns structure into reserve)
#   2. builds the stage's ODEs (`rates` in src/animals/ode/unscaled.jl), whose
#      structure the stage type selects
#   3. solves them until an event ("callback") finds the next transition exactly
#   4. starts the next stage from the final state
# NicheMapR's DEB.R instead takes fixed steps and checks `if (E_H >= E_Hb)`.
result_std.stages
stage_at(result_std, 1000.0)
transition_times(result_std)

a_b, a_p = last.(transition_times(result_std))   # cf. a_b, a_p in AmP, but at 22 °C
result_std(a_b).metabolism                       # the state at birth
