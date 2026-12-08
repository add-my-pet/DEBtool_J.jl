"""
These methods calculate the state variables at each transition,
e.g. birth or puberty, for fixed temperatures and at-liberty feeding.

Each transition is computed from the life stage that precedes it,
so methods dispatch on the `stage => transition` structure of the lifecycle.

They may also calculate females and males separately when specified.
"""
compute_transition_state(e::AbstractEstimator, o::DEBAnimal, pars) =
    compute_transition_state(e, o, pars, lifecycle(o))
###############################################################################################################
# Fold over the whole lifecycle
# here each result is the input to the next life stage
function compute_transition_state(e::AbstractEstimator, o::DEBAnimal, pars, lifecycle::LifeCycle)
    first_stage = first(first(values(lifecycle)))
    init = (Fertilisation((; state=init_scaled_state(first_stage), τ=0.0)),)
    states = _fold_transitions(e, o, pars, init, values(lifecycle)...)
    # Remove the init state
    return Transitions(Base.tail(states)...)
end
_fold_transitions(e, o, pars, states) = states
function _fold_transitions(e, o, pars, states, (stage, transition), rest...)
    trans = Transitions(Base.tail(states))
    transition_state = compute_transition_state(stage, transition, e, o, pars, trans, last(states))
    return _fold_transitions(e, o, pars, (states..., transition_state), rest...)
end
###############################################################################################################
# Handle Dimorphism: split the transition to Female and Male
function compute_transition_state(
    stage::AbstractLifeStage, d::Dimorphic, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state
)
    Dimorphic(
        compute_transition_state(stage, d.a, e, o, pars, ts[Female()], state),
        compute_transition_state(stage, d.b, e, o, pars, ts[Male()], state),
    )
end
function compute_transition_state(
    stage::AbstractLifeStage, d::Dimorphic, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Dimorphic
)
    Dimorphic(
        compute_transition_state(stage, d.a, e, o, pars, ts[Female()], state.a),
        compute_transition_state(stage, d.b, e, o, pars, ts[Male()], state.b),
    )
end
function compute_transition_state(
    stage::AbstractLifeStage, t::AbstractTransition, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Dimorphic
)
    Dimorphic(
        compute_transition_state(stage, Female(t), e, o, pars, ts[Female()], state.a),
        compute_transition_state(stage, Male(t), e, o, pars, ts[Male()], state.b),
    )
end
###############################################################################################################
#  Unwrap Female transitions
compute_transition_state(stage::AbstractLifeStage, sex::Female, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state) =
    Female(compute_transition_state(stage, sex.val, e, o, pars, ts, state))
compute_transition_state(stage::AbstractLifeStage, sex::Female, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Female) =
    Female(compute_transition_state(stage, sex.val, e, o, pars, ts, state.val))
#  Unwrap Male transitions, and use male parameters
function compute_transition_state(stage::AbstractLifeStage, sex::Male, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state)
    male_pars = merge(pars, pars.male)
    male_state = rescale_to_male(state, pars.z / male_pars.z)
    Male(compute_transition_state(stage, sex.val, e, o, male_pars, ts, male_state))
end
compute_transition_state(stage::AbstractLifeStage, sex::Male, e::AbstractEstimator, o::DEBAnimal, pars, ts::Transitions, state::Male) =
    Male(compute_transition_state(stage, sex.val, e, o, merge(pars, pars.male), ts, state.val))

rescale_to_male(t::AbstractTransition, s) =
    rebuild(t, merge(t.val, (; state=_rescale_state(t.val.state, s))))
_rescale_state(::Nothing, s) = nothing
_rescale_state(st::NamedTuple, s) =
    merge(st, (; l=st.l * s), haskey(st, :e) ? (; e=st.e * s) : (;))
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
    state = previous.val.state
    env = ConstantEnvironment(; food=scaled_food(stage, pars))
    mbe = MetabolismBehaviorEnvironment(o, NullBehavior(), env, pars)
    callback = scaled_transition_callback(at, o, state)
    state_reconstructor = StateReconstructor(d_scaled, state, nothing)
    problem = ODEProblem(state_reconstructor, (previous.val.τ, 1e20), rebuild(stage, mbe))
    sol = solve(problem, Tsit5();
        save_everystep=false, save_start=false, save_end=false,
        abstol=1e-9, reltol=1e-9,
        callback,
    )
    state = to_obj(state_reconstructor, sol[1])
    τ = sol.t[1]
    derived = metrics(state.l, τ, birth_τ(at, trans, τ), pars)
    return rebuild(at, (; state, τ, derived))
end

# A foetus is supplied by the mother at the maximum rate
scaled_food(::Foetus, pars) = oneunit(pars.f)
scaled_food(stage::AbstractLifeStage, pars) = scaled_food(feeding(stage), pars)
scaled_food(::Feeding, pars) = pars.f
scaled_food(::NoFeeding, pars) = zero(pars.f)

birth_τ(::Birth, trans, τ) = τ
birth_τ(::AbstractTransition, trans, τ) = trans[Birth()].τ
###############################################################################################################
# Closed form solutions for specific stage structures

# Isomorphic embryo developing from an egg
function compute_transition_state(
    stage::Embryo{Isomorph}, at::Birth, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    (; f, v_Hb) = pars
    (; τ, l, info) = scaled_age(at, pars, f)
    # Reserve density at birth equals that of the mother
    state = (; v_H=v_Hb, e=f, l, s_M=1.0, aging=())
    return Birth((; state, τ, derived=metrics(l, τ, τ, pars)))
end
# Isomorphic feeding juvenile from birth to puberty.
# Only valid with reserve density in equilibrium with food,
# otherwise e.g. rescaled males are solved with the ODE.
function compute_transition_state(
    stage::Juvenile{Isomorph,Feeding}, at::Puberty, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::Birth
)
    (; l_T, g, f, v_Hp) = pars
    s = previous.val.state
    s.e == f || return ode_transition_state(stage, at, e, o, pars, trans, previous)
    ρ_B = 1 / (3 * (1 + f / g))
    l_i = f - l_T
    l, info = compute_length(at, pars, s.l)
    τ = previous.val.τ + log((l_i - s.l) / (l_i - l)) / ρ_B
    state = (; v_H=v_Hp, e=f, l, s_M=s.s_M, aging=())
    return Puberty((; state, τ, derived=metrics(l, τ, previous.val.τ, pars)))
end
# Isomorphic feeding adult grows towards ultimate length s_M * (f - l_T)
function compute_transition_state(
    stage::Adult{<:Union{Isomorph,Accelerated{Isomorph}},Feeding}, at::Ultimate, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    (; f, l_T) = pars
    s_M = acceleration(morph(stage), previous.val.state)
    return ultimate_state(s_M * (f - l_T), s_M, e, pars, trans)
end
# Adults that do not grow stay at their length at the start of the stage
function compute_transition_state(
    stage::Adult{<:Union{NoGrowth,Accelerated{NoGrowth}}}, at::Ultimate, e::AbstractEstimator, o::DEBAnimal,
    pars, trans::Transitions, previous::AbstractTransition
)
    s_M = acceleration(morph(stage), previous.val.state)
    return ultimate_state(previous.val.state.l, s_M, e, pars, trans)
end

function ultimate_state(l, s_M, e::AbstractEstimator, pars, trans::Transitions)
    (; f, L_m, del_M, ω, h_a, k_M) = pars
    l_b = trans[Birth()].state.l
    τ_b = trans[Birth()].τ
    L = L_m * l                    # cm, ultimate structural length at f
    Lw = L / del_M                 # cm, ultimate plastron length
    Ww = wet_weight(L, f, ω)
    # TODO this merge is awful fix and explain scaling of h_a
    pars_tm = merge(pars, (; h_a=h_a / k_M^2))
    (; τ) = scaled_mean_age(Ultimate(), e, pars_tm, l_b) # -, scaled mean life span at T_ref
    a = τ / k_M
    t = (τ - τ_b) / k_M               # d, time since birth at puberty
    return Ultimate((; state=(; l, s_M), τ, derived=(; l, L, Lw, Ww, t, a)))
end

function metrics(l, τ, τ_b, pars)
    (; f, L_m, del_M, k_M, ω) = pars
    t = (τ - τ_b) / k_M               # d, time since birth at puberty
    L = L_m * l                       # cm, structural length at puberty
    Lw = L / del_M                    # cm, plastron length at puberty
    Ww = wet_weight(L, f, ω)
    a = τ / k_M # TODO is this correct
    return (; t, l, L, Lw, Ww, τ, a)
end

wet_weight(L, f, ω) = L^3 * (oneunit(f) + f * ω) # transition wet weight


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

