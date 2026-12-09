"""
    initial_scaled_reserve(stage, par, l_b)

Scaled initial reserve invested in one offspring, determined by its first life stage.

- `stage`: first life stage, e.g. `Embryo` for an egg or `Foetus`
- `par`: parameters
- `l_b`: scaled length at birth

# Output

`NamedTuple` with fields:

- `UE0`: scaled initial reserve: M_E^0/ {J_EAm} or E^0/ {p_Am}
- `L_b`: length at birth
- `info`: `true` if successful
"""
function initial_scaled_reserve(stage::Embryo, p::NamedTuple, l_b::Number)
    (; g, k_M, v, f) = p
    L_b = l_b * v / k_M / g
    uE_0 = get_ue0(stage, p, f, l_b)
    UE0 = uE_0 * v^2 / g^2 / k_M^3
    return (; UE0, L_b, info=true)
end
# Scaled cost per foetus
function initial_scaled_reserve(stage::Foetus, p::NamedTuple, l_b::Number)
    (; g, k_M, v, f) = p
    L_b = l_b * v / k_M / g
    UE0 = L_b^3 * (f + g) / v * (1 + 3 * l_b / 4 / f)
    return (; UE0, L_b, info=true)
end

# Scaled initial reserve of an egg
function get_ue0(::Embryo, p::NamedTuple, eb, l_b)
    (; g) = p # energy investment ratio
    # TODO: explain math here
    xb = g / (eb + g)
    return (3 * g / (3 * g * xb^(1 / 3) / l_b - real(incomplete_beta(zero(xb), xb))))^3
end
