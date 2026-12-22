"""
These methods calculate the state variables at each transition,
e.g. birth or puberty, for fixed temperatures and at-liberty feeding.

Each transition is computed from the life stage that precedes it,
so methods dispatch on the `stage => transition` structure of the lifecycle.

They may also calculate females and males separately when specified.
"""
compute_transition_state(e::AbstractEstimator, o::DEBAnimal, pars) =
    compute_transition_state(e, o, pars, lifecycle(o))

"""
    Unreachable(stage, transition)

Returned in place of the transitions when `stage` never reaches the `transition`
that ends it, e.g. when maturity at ultimate size is below the puberty threshold.
Estimation rejects these parameters, `check_reachable` throws it as an error.
"""
struct Unreachable{S<:AbstractLifeStage,T} <: Exception
    stage::S
    transition::T
end
Base.showerror(io::IO, err::Unreachable) =
    print(io, "Unreachable: ", _transition_name(err.transition), " is never reached from ", basetypeof(err.stage))
_transition_name(t::Male) = "male " * _transition_name(t.val)
_transition_name(t::Female) = _transition_name(t.val)
_transition_name(t) = string(nameof(typeof(t)))
###############################################################################################################
# Fold over the whole lifecycle
# here each result is the input to the next life stage
function compute_transition_state(e::AbstractEstimator, o::DEBAnimal, pars, lifecycle::LifeCycle)
    (fertilization, stage) = first(values(lifecycle))
    init = (compute_transition_state(fertilization, stage, pars),)
    return _fold_transitions(e, o, pars, init, stage, Base.tail(values(lifecycle))...)
end
function _fold_transitions(e, o, pars, states, stage, (transition, next), rest...)
    s = compute_transition_state(stage, transition, e, o, pars, Transitions(states), last(states))
    return _fold_next(s, e, o, pars, states, next, rest...)
end
# The last stage ends with death
function _fold_transitions(e, o, pars, states, stage)
    death = compute_transition_state(stage, Death(), e, o, pars, Transitions(states), last(states))
    return _fold_next(death, e, o, pars, states)
end
_fold_next(s, e, o, pars, states, next, rest...) = _fold_transitions(e, o, pars, (states..., s), next, rest...)
_fold_next(s, e, o, pars, states) = Transitions((states..., s))
# Nothing after an unreachable transition is computed
_fold_next(u::Unreachable, args...) = u
# The state at fertilization, from the stage it starts
compute_transition_state(::Fertilization, stage::AbstractLifeStage, pars) =
    Fertilization((; state=initial_state(Scaled(), stage, pars), τ=0.0))
###############################################################################################################
# Handle Dimorphism: split the transition to Female and Male
function compute_transition_state(
    stage::AbstractLifeStage, d::Dimorphic, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state
)
    _dimorphic(
        compute_transition_state(stage, d.a, e, o, pars, ts[Female()], state),
        compute_transition_state(stage, d.b, e, o, pars, ts[Male()], state),
    )
end
function compute_transition_state(
    stage::AbstractLifeStage, d::Dimorphic, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Dimorphic
)
    _dimorphic(
        compute_transition_state(stage, d.a, e, o, pars, ts[Female()], state.a),
        compute_transition_state(stage, d.b, e, o, pars, ts[Male()], state.b),
    )
end
function compute_transition_state(
    stage::AbstractLifeStage, t::AbstractTransition, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Dimorphic
)
    _dimorphic(
        compute_transition_state(stage, Female(t), e, o, pars, ts[Female()], state.a),
        compute_transition_state(stage, Male(t), e, o, pars, ts[Male()], state.b),
    )
end
# Either sex not reaching the transition makes the whole lifecycle unreachable
_dimorphic(a, b) = Dimorphic(a, b)
_dimorphic(a::Unreachable, b) = a
_dimorphic(a, b::Unreachable) = b
_dimorphic(a::Unreachable, b::Unreachable) = a
###############################################################################################################
#  Unwrap Female transitions
compute_transition_state(stage::AbstractLifeStage, sex::Female, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state) =
    _as_female(compute_transition_state(stage, sex.val, e, o, pars, ts, state))
compute_transition_state(stage::AbstractLifeStage, sex::Female, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Female) =
    _as_female(compute_transition_state(stage, sex.val, e, o, pars, ts, state.val))
#  Unwrap Male transitions, and use male parameters
function compute_transition_state(stage::AbstractLifeStage, sex::Male, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state)
    male_pars = merge(pars, pars.male)
    male_state = rescale_to_male(state, pars.z / male_pars.z)
    _as_male(compute_transition_state(stage, sex.val, e, o, male_pars, ts, male_state))
end
# A male from a shared birth starts at the rescaled female state, with reserve density
# f z / z_m rather than f, so puberty has no closed form
function compute_transition_state(stage::Juvenile{Isomorph,Feeding}, sex::Male{<:Puberty}, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Birth)
    male_pars = merge(pars, pars.male)
    male_state = rescale_to_male(state, pars.z / male_pars.z)
    _as_male(ode_transition_state(stage, sex.val, e, o, male_pars, ts, male_state))
end
compute_transition_state(stage::AbstractLifeStage, sex::Male, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Male) =
    _as_male(compute_transition_state(stage, sex.val, e, o, merge(pars, pars.male), ts, state.val))
# The transition of a sex, an unreachable male transition is labelled as male
_as_female(t) = Female(t)
_as_female(u::Unreachable) = u
_as_male(t) = Male(t)
_as_male(u::Unreachable) = Unreachable(u.stage, Male(u.transition))

rescale_to_male(t::AbstractTransition, s) =
    rebuild(t, merge(t.val, (; state=_rescale_state(t.val.state, s))))
_rescale_state(::Nothing, s) = nothing
# Lengths scale with s = z / z_m, energies with s^3
_rescale_state(st::NamedTuple, s) =
    merge(st, (; v_H=st.v_H * s^3, u_E=st.u_E * s^3, l=st.l * s, v_R=st.v_R * s^3))
###############################################################################################################
# Any stage => transition is solved with the scaled ODE, unless a closed form method exists for its structure
compute_transition_state(
    stage::AbstractLifeStage, at::AbstractTransition, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
) = ode_transition_state(stage, at, e, o, pars, trans, previous)

function ode_transition_state(
    stage::AbstractLifeStage, at::AbstractTransition, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    state = stage_entry(Scaled(), stage, previous.val.state, pars)
    callback = end_callback(Scaled(), stage, at, pars, trans, previous.val, state)
    solved = solve_scaled_stage(stage, o, pars, state, previous.val.τ, callback;
        at_equilibrium=never_reached(stage, at))
    return _ode_transition(solved, stage, at, pars, trans)
end
function _ode_transition((state, τ)::Tuple, stage, at, pars, trans)
    derived = merge(metrics(state.l, τ, birth_τ(at, trans, τ), pars), (; Ww=wet_weight(stage, state, pars)))
    return rebuild(at, (; state, τ, derived))
end
_ode_transition(u::Unreachable, stage, at, pars, trans) = u

# A stage at equilibrium never reaches its transition
never_reached(stage, at) = (state, τ) -> Unreachable(stage, at)

# Solve the scaled ODE of `stage` from `state` at scaled time `τ_start`,
# until `callback` terminates it. Returns the final state and scaled time.
#
# At constant food a stage that stops changing is at equilibrium, and never ends.
# Then the state stays the same from then on: `at_equilibrium(state, τ)` gives the
# result, e.g. `Unreachable` for a transition that is never reached.
function solve_scaled_stage(stage::AbstractLifeStage, o::DEBAnimal, pars, state, τ_start, callback; at_equilibrium)
    env = ConstantEnvironment(; food=pars.f)
    mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), env, pars)
    state_reconstructor = StateReconstructor((state, stage, τ) -> rates(Scaled(), state, stage, τ), state, nothing)
    problem = ODEProblem(state_reconstructor, (τ_start, 1e20), rebuild(stage, mbe))
    equilibrium = Ref{Any}(nothing)
    steady = DiscreteCallback((u, t, integrator) -> _steady(u, SciMLBase.get_du(integrator)), integrator -> begin
        equilibrium[] = (integrator.u, integrator.t)
        terminate!(integrator)
    end; save_positions=(false, false))
    sol = solve(problem, Tsit5();
        save_everystep=false, save_start=false, save_end=false,
        abstol=1e-9, reltol=1e-9,
        callback=CallbackSet(callback, steady),
    )
    if !isempty(sol.t)
        return to_obj(state_reconstructor, sol[1]), sol.t[1]
    elseif !isnothing(equilibrium[])
        u, τ = equilibrium[]
        return at_equilibrium(to_obj(state_reconstructor, u), τ)
    else
        # An end not reached by the end of time
        return at_equilibrium(to_obj(state_reconstructor, problem.u0 .* NaN), oftype(τ_start, NaN))
    end
end

"""
    observe_after(f, X, o::DEBAnimal, pars, transitions::Transitions, food, τs)

Apply `f(stage, state)` to the scaled states at scaled ages `τs`, solving the ODE
of each stage after transition `X` from its state in `transitions`, with
environmental `food` as a function of scaled age. Later transitions are found
again, as food may differ from that of `transitions`, so the whole trajectory
is solved once. `transitions` must be for a single sex.
Observations before `X` or after death are NaN.
"""
function observe_after(f, ::Type{X}, o::DEBAnimal, pars, transitions::Transitions, food, τs) where X
    stages, trans, start = _after(X, map(last, values(lifecycle(o))), values(transitions))
    at_start = f(first(stages), stage_entry(Scaled(), first(stages), start.state, pars))
    out = fill(_nan(at_start), length(τs))
    out[τs .== start.τ] .= Ref(at_start)
    return _observe_stages!(out, f, o, pars, transitions, food, τs, start, stages, trans)
end
# Each stage starts with the transition at the same position
_after(::Type{X}, stages, trans::Tuple{<:X,Vararg}) where X = stages, Base.tail(trans), first(trans).val
_after(::Type{X}, stages, trans) where X = _after(X, Base.tail(stages), Base.tail(trans))
_after(::Type{X}, stages, trans::Tuple{}) where X = throw(ArgumentError("No $X transition to start from"))

# Nothing is observed after the last stage ends with death
_observe_stages!(out, f, o, pars, transitions, food, τs, previous, ::Tuple{}, ::Tuple{}) = out
function _observe_stages!(out, f, o, pars, transitions, food, τs, previous, stages, trans)
    i = findall(>(previous.τ), τs)
    isempty(i) && return out
    stage, transition = first(stages), first(trans)
    state = stage_entry(Scaled(), stage, previous.state, pars)
    callback = end_callback(Scaled(), stage, transition, pars, transitions, previous, state)
    mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), ConstantEnvironment(; food), pars)
    sr = StateReconstructor((state, stage, τ) -> rates(Scaled(), state, stage, τ), state, nothing)
    τ_last = maximum(τs[i])
    problem = ODEProblem(sr, (previous.τ, τ_last), rebuild(stage, mbe))
    # Stop at the breakpoints of the food, where its rate of change jumps
    tstops = filter(τ -> previous.τ < τ < τ_last, collect(breakpoints(food)))
    sol = solve(problem, Tsit5();
        saveat=sort(τs[i]), save_start=false, save_end=true, tstops,
        abstol=1e-9, reltol=1e-9, callback,
    )
    τ_end = last(sol.t)
    for j in i
        τs[j] <= τ_end && (out[j] = f(stage, to_obj(sr, sol.u[findfirst(==(τs[j]), sol.t)])))
    end
    # A transition that ends the stage before the last data starts the next stage
    next = (; state=to_obj(sr, last(sol.u)), τ=τ_end)
    return _observe_stages!(out, f, o, pars, transitions, food, τs, next, Base.tail(stages), Base.tail(trans))
end

# Relative rates of change just above the solver tolerance of 1e-9 are numerical noise
_steady(u, du) = all(i -> abs(du[i]) <= 1e-8 * max(abs(u[i]), 1.0), eachindex(u))

birth_τ(::Birth, trans, τ) = τ
birth_τ(::AbstractTransition, trans, τ) = trans[Birth()].τ
###############################################################################################################
# Closed form solutions for specific stage structures

# Hatching of an egg embryo, solved with the ODE from the initial reserve.
# The initial reserve is set by the reserve density at birth, so birth is solved first.
const EGG_SCALED_LENGTH = 1e-10

# ODE state of a freshly laid egg, with the initial reserve for scaled length at birth `l_b`
initial_state(::Scaled, stage::AbstractEmbryo, pars, l_b::Number) =
    (; v_H=0.0, u_E=get_ue0(stage, pars, pars.f, l_b), l=EGG_SCALED_LENGTH, s_M=1.0, v_R=0.0, aging=())

function compute_transition_state(
    stage::Embryo, at::Hatch, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::Fertilization
)
    state = initial_state(Scaled(), stage, pars, scaled_age(Birth(), pars, pars.f).l)
    callback = end_callback(Scaled(), stage, at, pars, trans, previous.val, state)
    solved = solve_scaled_stage(stage, o, pars, state, previous.val.τ, callback;
        at_equilibrium=never_reached(stage, at))
    return _hatch(solved, pars)
end
_hatch((state, τ)::Tuple, pars) = Hatch((; state, τ, derived=metrics(state.l, τ, τ, pars)))
_hatch(u::Unreachable, pars) = u

# Isomorphic embryo developing from an egg
function compute_transition_state(
    stage::Embryo{Isomorph}, at::Birth, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    (; f, g) = pars
    v_Hb = maturity_threshold(Scaled(), at, pars)
    (; τ, l, info) = scaled_age(at, pars, f)
    info || return Unreachable(stage, at)
    # Reserve density at birth equals that of the mother
    state = (; v_H=v_Hb, u_E=f * l^3 / g, l, s_M=1.0, v_R=0.0, aging=())
    return Birth((; state, τ, derived=metrics(l, τ, τ, pars)))
end
# Isomorphic feeding juvenile from birth to puberty.
# Only valid with reserve density in equilibrium with food,
# otherwise e.g. rescaled males are solved with the ODE.
function compute_transition_state(
    stage::Juvenile{Isomorph,Feeding}, at::Puberty, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::Birth
)
    (; l_T, g, f, k) = pars
    v_Hp = maturity_threshold(Scaled(), at, pars)
    s = previous.val.state
    ρ_B = 1 / (3 * (1 + f / g))
    l_i = f - l_T
    # Maturity at ultimate length, f l_i^2 / k, must exceed the threshold
    k * v_Hp >= f * l_i^2 && return Unreachable(stage, at)
    l, info = compute_length(at, pars, s.l)
    info || return Unreachable(stage, at)
    τ = previous.val.τ + log((l_i - s.l) / (l_i - l)) / ρ_B
    state = (; v_H=v_Hp, u_E=f * l^3 / g, l, s_M=s.s_M, v_R=s.v_R, aging=())
    return Puberty((; state, τ, derived=metrics(l, τ, previous.val.τ, pars)))
end
# Mean life span of a last stage that grows isomorphically or not at all, as AmP get_tm_s.
# Only the age of death is known, not the state.
function compute_transition_state(
    stage::Union{AbstractLifeStage{<:Union{Isomorph,Accelerated{Isomorph}},Feeding},AbstractLifeStage{<:Union{NoGrowth,Accelerated{NoGrowth}}}},
    at::Death, e::AbstractEstimator, o::DEBAnimal, pars, trans::Transitions, previous::AbstractTransition
)
    (; h_a, k_M) = pars
    l_b = trans[Birth()].state.l
    τ_b = trans[Birth()].τ
    # TODO this merge is awful fix and explain scaling of h_a
    pars_tm = merge(pars, (; h_a=h_a / k_M^2))
    (; τ) = scaled_mean_age(at, e, pars_tm, l_b) # -, scaled mean life span at T_ref
    return Death((; state=nothing, τ, derived=(; t=(τ - τ_b) / k_M, a=τ / k_M)))
end

"""
    ultimate_state(o::DEBAnimal, pars, transitions::Transitions)

The state the last life stage approaches, from its state at the start of the stage.
`transitions` must be for a single sex.
"""
ultimate_state(o::DEBAnimal, pars, transitions::Transitions) =
    ultimate_state(last_stage(lifecycle(o)), pars, last_stage_start(transitions).val.state)
# The transition that starts the last stage, before death
last_stage_start(transitions::Transitions) = last(Base.front(values(transitions)))
# Isomorphic feeding stages grow towards ultimate length s_M * (f - l_T)
function ultimate_state(stage::AbstractLifeStage{<:Union{Isomorph,Accelerated{Isomorph}},Feeding}, pars, start)
    (; f, l_T) = pars
    s_M = acceleration(morph(stage), start)
    return _ultimate_state(s_M * (f - l_T), s_M, pars, start)
end
# Stages that do not grow stay at their length at the start of the stage
ultimate_state(stage::AbstractLifeStage{<:Union{NoGrowth,Accelerated{NoGrowth}}}, pars, start) =
    _ultimate_state(start.l, acceleration(morph(stage), start), pars, start)
# Maturity and the buffer are fixed, and reserve density in equilibrium with food
_ultimate_state(l, s_M, pars, start) =
    (; v_H=start.v_H, u_E=pars.f * l^3 / pars.g, l, s_M, v_R=start.v_R, aging=())

function metrics(l, τ, τ_b, pars)
    (; f, L_m, k_M, ω) = pars
    t = (τ - τ_b) / k_M               # d, time since birth at puberty
    L = L_m * l                       # cm, structural length at puberty
    Ww = wet_weight(L, f, ω)
    a = τ / k_M # TODO is this correct
    return (; t, l, L, Ww, τ, a)
end

# Wet weight is volume times an implicit density of 1 g/cm^3, as in AmP
const WET_WEIGHT_DENSITY = 1.0u"g/cm^3"
# Wet weight of structure with reserve at scaled density f
wet_weight(L, f, ω) = WET_WEIGHT_DENSITY * L^3 * (oneunit(f) + f * ω)

"""
    wet_weight(stage, state, pars)

Wet weight of structure, reserve and the reproduction buffer that `stage` keeps,
from a scaled ODE `state`.
"""
function wet_weight(stage::AbstractLifeStage, state, pars)
    (; g, κ, E_m, L_m, w_E, mu_E, d_E, ω) = pars
    body = wet_weight(state.l * L_m, reserve_density(Scaled(), state, g), ω)
    # Buffer energy, as the scaled buffer v_R is scaled as maturity
    E_R = kept_buffer(allocation(stage), state.v_R) * (1 - κ) * g * E_m * L_m^3
    return body + WET_WEIGHT_DENSITY * E_R * w_E / mu_E / d_E
end
# Stages that reproduce without a threshold release their buffer as eggs,
# other stages keep it, e.g. a larva until pupation and the pupa it becomes
kept_buffer(::Reproducing{Nothing}, v_R) = zero(v_R)
kept_buffer(::AbstractAllocation, v_R) = v_R


# TODO this is all kind of pointless, why not just one ODE
# function compute_transition_state(e::AbstractEstimator, o::DEBAnimal{<:Holometabolous{NoFeeding}}, pars::NamedTuple)
#     (;
#      g,      # -, energy investment ratio
#      k,      # -, k_J/ k_M, ratio of maturity and somatic maintenance rate coeff
#      v_Hb,   # -, v_H^b = U_H^b g^2 kM^3/ (1 - kap) v^2; U_H^b = E_H^b/ {p_Am}: birth (embryo-larva transition)
#      v_He,   # -, v_H^e = U_H^e g^2 kM^3/ (1 - kap) v^2; U_H^e = E_H^e/ {p_Am}: emergence (pupa-imago transition)
#      s_j,    # -, [E_R^j]/ [E_R^ref] scaled reprod buffer density at pupation
#      kap,    # -, allocation fraction to soma of pupa
#      kap_V,  # -, conversion efficiency from larval reserve to larval structure, back to imago reserve
#      f,
#     )
#     #  [E_R^ref] = (1 - kap) [E_m] g (k_E + k_M)/ (k_E - g k_M) is max reprod buffer density

#     # from birth to pupation
#     [tau_b, l_b, info] = get_tb([g k v_Hb], f)  # scaled age and length at birth
#     rho_j = (f / l_b - 1) / (f / g + 1)          # scaled specific growth rate of larva
#     v_Rj = s_j * (1 + l_b / g) / (1 - l_b)       # scaled reprod buffer density at pupation

#     p = (; f, g, l_b, k, v_Hb, v_Rj, rho_j
#     tau_j = nmfzero(fnget_tj_hex, 1, p)     # scaled time since birth at pupation
#     l_j = l_b * exp(tau_j * rho_j / 3)          # scaled length at pubation
#     tau_j = tau_b + tau_j                       # -, scaled age at pupation
#     sM = l_j / l_b                              # -, acceleration factor

#     # from pupation to emergence; 
#     # instantaneous conversion from larval structure to pupal reserve
#     u_Ej = l_j^3 * (kap * kap_V + f / g)        # -, scaled reserve at pupation

#     # options = odeset("Events", emergence, 'NonNegative',[1; 1; 1]);
#     [t luEvH tau_e luEvH_e] = ode45(dget_tj_hex, [0, 300], [0, u_Ej, 0], options, sM, g, k, v_He)
#     tau_e = tau_j + tau_e; # -, scaled age at emergence 
#     l_e = luEvH[end, 1];    # -, scaled length at emergence
#     u_Ee = luEvH[end, 2];   # -, scaled reserve at emergence
# end

# # subfunctions

# function fnget_tj_hex(tau_j, par)
#     (; f, g, l_b, k, v_Hb, v_Rj, rho_j) = par
#     ert = exp(-tau_j * rho_j)
#     return v_Rj - f / g * (g + l_b) / (f - l_b) * (1 - ert) + tau_j * k * v_Hb * ert / l_b^3
# end

# function [value,isterminal,direction] = emergence(u, t, par)
#     value = v_He - luEvH(3)
#     isterminal = 1
#     direction = 0
# end

# function dget_tj_hex(u, t, par)
#     (; l, u_E, v_H) = u
#     l2 = l * l
#     l3 = l * l2
#     l4 = l * l3
#     u_E = max(1e-6, u_E)

#     dl = (g * sM * u_E - l4) / (u_E + l3) / 3
#     du_E = -u_E * l2 * (g * sM + l) / (u_E + l3)
#     dv_H = -du_E - k * v_H

#     (; dl, du_E, dv_H)
# end

