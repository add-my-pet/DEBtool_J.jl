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
# `Base.afoldl` is unrolled rather than recursive, so the growing tuple of states stays inferred
function compute_transition_state(e::AbstractEstimator, o::DEBAnimal, pars, lifecycle::LifeCycle)
    (fertilization, stage) = first(values(lifecycle))
    init = _fold_start(compute_transition_state(fertilization, stage, e, o, pars), stage)
    # The last stage ends with death
    pairs = (Base.tail(values(lifecycle))..., Death() => nothing)
    return _transitions(Base.afoldl((acc, pair) -> _fold_step(acc, pair, e, o, pars), init, pairs...))
end
_fold_start(fertilization, stage) = ((fertilization,), stage)
_fold_start(u::Unreachable, stage) = u
function _fold_step((states, stage)::Tuple, (transition, next), e, o, pars)
    s = compute_transition_state(stage, transition, e, o, pars, Transitions(states), last(states))
    return _fold_next(s, states, next)
end
# Nothing after an unreachable transition is computed
_fold_step(u::Unreachable, pair, e, o, pars) = u
_fold_next(s, states, next) = ((states..., s), next)
_fold_next(u::Unreachable, states, next) = u
_transitions((states, _)::Tuple) = Transitions(states)
_transitions(u::Unreachable) = u
# The state at fertilization is the initial state of the stage it starts
compute_transition_state(::Fertilization, stage::AbstractLifeStage, e::AbstractEstimator, o, pars) =
    _fertilization(initial_state(Scaled(), stage, e.simulator, o, pars))
_fertilization(state) = Fertilization((; state, τ=0.0))
_fertilization(u::Unreachable) = u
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
    male_state = rescale_to_male(state, male_pars.state_scale)
    _as_male(compute_transition_state(stage, sex.val, e, o, male_pars, ts, male_state))
end
# A male from a shared birth starts at the rescaled female state, with reserve density
# f z / z_m rather than f, so puberty has no closed form
function compute_transition_state(stage::Juvenile{Isomorph,Feeding}, sex::Male{<:Puberty}, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Birth)
    male_pars = merge(pars, pars.male)
    male_state = rescale_to_male(state, male_pars.state_scale)
    s = Scaled()
    _as_male(merge_metrics(s, simulate_transition(e.simulator, s, stage, sex.val, o, male_pars, ts, male_state), stage, male_pars, ts))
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
# Lengths scale with s = z / z_m, energies with s^3
_rescale_state(st::NamedTuple, s) =
    merge(st, (; v_H=st.v_H * s^3, u_E=st.u_E * s^3, l=st.l * s, v_R=st.v_R * s^3))
###############################################################################################################
# Any stage => transition without a closed form method for its structure is simulated
compute_transition_state(
    stage::AbstractLifeStage, at::AbstractTransition, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
) = simulated_transition_state(e.simulator, stage, at, o, pars, trans, previous)

# The simulated transition, with its age, length and wet weight
simulated_transition_state(simulator, stage, at, o, pars, trans, previous) =
    merge_metrics(Scaled(), simulate_transition(simulator, Scaled(), stage, at, o, pars, trans, previous), stage, pars, trans)

# Simulate `stage` from the `previous` transition at constant food, until it reaches `at`
function simulate_transition(simulator::Simulator, s::Scaled, stage, at, o, pars, trans, previous)
    mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), ConstantEnvironment(; food=pars.f), pars)
    state = (; metabolism=previous.val.state, behavior=(;), environment=(;))
    (; transition) = simulate(simulator, s, mbe, trans, state, previous.val.τ, (stage => at,);
        callback=steady_callback(), save_everystep=false, save_start=false)
    return transition
end

# Merge the age, length and wet weight at the transition
function merge_metrics(::Scaled, t::AbstractTransition, stage, pars, trans)
    (; state, τ) = t.val
    derived = merge(metrics(state.l, τ, birth_τ(t, trans, τ), pars), (; Ww=wet_weight(stage, state, pars)))
    return rebuild(t, merge(t.val, (; derived)))
end
merge_metrics(::Scaled, u::Unreachable, stage, pars, trans) = u

"""
    observe_after(f, e::AbstractEstimator, X, o::DEBAnimal, pars, transitions::Transitions, food, τs)

Apply `f(stage, state)` to the scaled states at scaled ages `τs`, solving the ODE
of each stage after transition `X` from its state in `transitions`, with
environmental `food` as a function of scaled age, using the solver settings of `e`.
Later transitions are found again, as food may differ from that of `transitions`,
so the whole trajectory is solved once. `transitions` must be for a single sex.
Observations at ages the solve does not reach are `Unreachable`.
"""
function observe_after(f, e::AbstractEstimator, ::Type{X}, o::DEBAnimal, pars, transitions::Transitions, food, τs) where X
    (; solver, abstol, reltol) = e.simulator
    s = Scaled()
    stages, ends, start = _after(X, map(last, values(lifecycle(o))), values(transitions))
    all(>=(start.τ), τs) || throw(ArgumentError("Observations before $X"))
    at_start = f(first(stages), stage_entry(s, first(stages), start.state, pars))
    out = Union{typeof(at_start),Unreachable}[Unreachable(first(stages), TimeThreshold(τ)) for τ in τs]
    out[τs .== start.τ] .= Ref(at_start)
    later = sort(filter(>(start.τ), τs))
    isempty(later) && return map(identity, out)
    τ_last = last(later)
    mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), ConstantEnvironment(; food), pars)
    state = (; metabolism=start.state, behavior=(;), environment=(;))
    # Stop at the breakpoints of the food, where its rate of change jumps
    tstops = filter(τ -> start.τ < τ < τ_last, collect(breakpoints(food)))
    (; sols, states) = simulate(Simulator(; solver, abstol, reltol, tspan=(start.τ, τ_last)), s, mbe, transitions, state, start.τ,
        map(Pair, stages, ends); saveat=later, save_start=false, tstops)
    # A transition that ends a stage before the last data starts the next stage
    for (stage, sol, stage_states) in zip(stages, sols, states), (τ, state) in zip(sol.t, stage_states)
        out[τs .== τ] .= Ref(f(stage, state.metabolism))
    end
    # The element type of the observations alone, when every age is reached
    return map(identity, out)
end
# Each stage starts with the transition at the same position
_after(::Type{X}, stages, trans::Tuple{<:X,Vararg}) where X = stages, Base.tail(trans), first(trans).val
_after(::Type{X}, stages, trans) where X = _after(X, Base.tail(stages), Base.tail(trans))
_after(::Type{X}, stages, trans::Tuple{}) where X = throw(ArgumentError("No $X transition to start from"))

# Relative rates of change just above the solver tolerance of 1e-9 are numerical noise
_steady(u, du) = all(i -> abs(du[i]) <= 1e-8 * max(abs(u[i]), 1.0), eachindex(u))

# The age at birth, for the time since birth. Before birth there is no time since birth.
birth_τ(::Union{Hatch,Birth}, trans, τ) = τ
birth_τ(::AbstractTransition, trans, τ) = trans[Birth()].τ
###############################################################################################################
# Closed form solutions for specific stage structures

# Isomorphic embryo developing from an egg
function compute_transition_state(
    stage::Embryo{Isomorph}, at::Birth, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    (; f, g) = pars
    v_Hb = maturity_threshold(Scaled(), at, pars)
    (; τ, l, info) = scaled_age(at, pars, f)
    # Without a closed form length at birth, the embryo is simulated from the egg
    info || return simulated_transition_state(e.simulator, stage, at, o, pars, trans, previous)
    # Reserve density at birth equals that of the mother
    state = (; v_H=v_Hb, u_E=f * l^3 / g, l, s_M=1.0, v_R=0.0)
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
    state = (; v_H=v_Hp, u_E=f * l^3 / g, l, s_M=s.s_M, v_R=s.v_R)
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
    (; v_H=start.v_H, u_E=pars.f * l^3 / pars.g, l, s_M, v_R=start.v_R)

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
# Wet weight of reserve energy `E`: its dry mass as a volume at the reserve density d_E
reserve_wet_weight(E, par) = WET_WEIGHT_DENSITY * E * par.w_E / par.mu_E / par.d_E

"""
    wet_weight(stage, state, pars)

Wet weight of structure, reserve and the reproduction buffer that `stage` keeps,
from a scaled ODE `state`.
"""
function wet_weight(stage::AbstractLifeStage, state, pars)
    (; g, κ, E_m, L_m, ω) = pars
    body = wet_weight(state.l * L_m, reserve_density(Scaled(), state, g), ω)
    # Buffer energy, as the scaled buffer v_R is scaled as maturity
    E_R = kept_buffer(allocation(stage), state.v_R) * (1 - κ) * g * E_m * L_m^3
    return body + reserve_wet_weight(E_R, pars)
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

