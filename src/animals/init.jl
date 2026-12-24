# The initial state at fertilization, set by the mother, from the first life stage:
# an egg is given reserve, a foetus is supplied by the mother as it grows.
#
# Scaled state variables:
# - `v_H`: scaled maturity
# - `u_E`: scaled reserve, `e * l^3 / g`
# - `l`: scaled structural length
# - `s_M`: acceleration factor, multiplies {p_Am} and v
# - `v_R`: scaled reproduction buffer, scaled as `v_H`
const FERTILISATION_SCALED_LENGTH = 1e-20
const EGG_SCALED_LENGTH = 1e-10

"""
    initial_state(scaling, stage, simulator, o, pars)

The state at fertilization of the first life `stage`, set by the mother.

An egg is given the reserve for a reserve density at birth `f`, that of the mother,
in closed form from the length at birth, or by simulating the embryo to birth with `simulator`
where that has no solution. It is `Unreachable` if no reserve reaches birth.

A foetus starts with no structure, its reserve density held at 1 by the mother.
"""
function initial_state(::Scaled, stage::Embryo, simulator, o, pars)
    l_b, converged = compute_length(Birth(), pars; eb=pars.f)
    return converged ? _egg(get_ue0(stage, pars, pars.f, l_b)) : _simulated_egg(stage, simulator, o, pars)
end
function initial_state(::Scaled, ::Foetus, simulator, o, pars)
    l = FERTILISATION_SCALED_LENGTH
    return (v_H=1e-20, u_E=l^3 / pars.g, l, s_M=1.0, v_R=0.0)
end
# The unscaled state, from the scaled state. Maturity, the buffer and aging start at zero.
initial_state(::Unscaled, stage, simulator, o, par) =
    _unscaled_initial_state(initial_state(Scaled(), stage, simulator, o, par), par)
function _unscaled_initial_state(s::NamedTuple, par)
    (; g, E_m, L_m, k_J) = par
    E = s.u_E * g * E_m * L_m^3 # J, reserve
    rate = oneunit(k_J)
    return (; E, L=s.l * L_m, E_H=0.0u"J", E_R=0.0u"J", s_M=s.s_M, q=zero(rate^2), h_A=zero(rate), S=1.0)
end
_unscaled_initial_state(u::Unreachable, par) = u

# An egg with scaled reserve `u_E`
_egg(u_E) = (; v_H=zero(u_E), u_E, l=EGG_SCALED_LENGTH, s_M=one(u_E), v_R=zero(u_E))

# The reserve density at birth increases with the initial reserve. An egg with no reserve
# never reaches birth, so the upper bound is doubled until it reaches birth with too much reserve.
function _simulated_egg(stage, simulator, o, pars)
    (; f) = pars
    mismatch(u_E) = _reserve_density_at_birth(_birth_from_egg(stage, simulator, o, pars, u_E), pars) - f
    upper = get_ue0(stage, pars, f, cbrt(maturity_threshold(Scaled(), Birth(), pars)))
    for _ in 1:20
        mismatch(upper) > 0 && break
        upper *= 2
    end
    mismatch(upper) > 0 || return Unreachable(stage, Birth())
    return _egg(Roots.solve(Roots.ZeroProblem(mismatch, (zero(upper), upper)), Roots.A42()))
end
function _birth_from_egg(stage, simulator, o, pars, u_E)
    fertilization = Fertilization((; state=_egg(u_E), τ=0.0))
    return simulate_transition(simulator, Scaled(), stage, Birth(), o, pars, Transitions((fertilization,)), fertilization)
end
_reserve_density_at_birth(b::Birth, pars) = reserve_density(Scaled(), b.val.state, pars.g)
# An egg that never reaches birth has used all its reserve
_reserve_density_at_birth(u::Unreachable, pars) = zero(pars.g)

"""
    offspring_cost(stage, par, trans)

Scaled reserve `U_E^0 = E^0 / {p_Am}` the mother invests in one offspring,
by its first life `stage`: the reserve of an egg, or the cost of a foetus.
"""
function offspring_cost(::Embryo, p::NamedTuple, trans)
    (; g, k_M, v) = p
    return trans[Fertilization()].state.u_E * v^2 / g^2 / k_M^3
end
function offspring_cost(::Foetus, p::NamedTuple, trans)
    (; g, k_M, v, f) = p
    l_b = trans[Birth()].state.l
    L_b = l_b * v / k_M / g
    return L_b^3 * (f + g) / v * (1 + 3 * l_b / 4 / f)
end

# Scaled initial reserve of an egg with scaled length `l_b` at reserve density `eb` at birth
function get_ue0(::Embryo, p::NamedTuple, eb, l_b)
    (; g) = p # energy investment ratio
    # TODO: explain math here
    xb = g / (eb + g)
    return (3 * g / (3 * g * xb^(1 / 3) / l_b - real(incomplete_beta(zero(xb), xb))))^3
end
