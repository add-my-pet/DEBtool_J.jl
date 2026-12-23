# =============================================================================
#  turtle.jl: the setup the DEBtool_J demos share
#
#  A std model of the Murray River turtle, Emydura macquarii, at 22 °C and f = 1:
#    par, pars     parameters, with and without their ModelParameters tags
#    cpar          compound parameters
#    temperatureresponse, environment, organism_std, mbe_std, tspan
#    curve(mbe, days; variable=:L)   one simulated variable, without units
#  01_getting_started.jl explains each of these.
# =============================================================================

using DEBtool_J
using Unitful            # u"J", u"cm", u"d", ...
using ModelParameters    # Param / Const and the Model table
using DataInterpolations # interpolating forcing data
using GLMakie            # plotting, including plot_powers, plot_weights, plot_outputs

chem = defaultchemistry("Chordata", "Reptilia")

# A std fit for Emydura macquarii
par = (;
    chem...,
    T_ref = (20.0 + 273.15)u"K",   # a plain quantity also works

    # core primary parameters
    z     = Param(13.2002;    units=nothing,        label="zoom factor"),
    v     = Param(0.060464;   units=u"cm/d",        label="energy conductance"),
    κ     = Param(0.7362;     units=nothing,        label="allocation fraction to soma"),
    p_M   = Param(16.4025;    units=u"J/d/cm^3",    label="[p_M], vol-spec somatic maint"),
    k_J   = Param(0.00060219; units=u"1/d",         label="maturity maint rate coefficient"),
    E_G   = Param(7857.8605;  units=u"J/cm^3",      label="[E_G], spec cost for structure"),
    E_Hb  = Param(1.366e+04;  units=u"J",           label="maturity at birth"),
    E_Hp  = Param(1.168e+07;  units=u"J",           label="maturity at puberty"),
    h_a   = Param(1.211e-09;  units=u"1/d^2",       label="Weibull aging acceleration"),
    del_M = Param(0.61719;    units=nothing,        label="shape coefficient"),

    # not estimated
    p_T = Const(0.0;    units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    T_A = Const(8000.0; units=u"K",        label="Arrhenius temperature"),
    κ_R = Const(0.95;   units=nothing,     label="reproduction efficiency"),
    f   = Const(1.0;    units=nothing,     label="scaled functional response for 0-var data"),
    s_G = Const(0.0001; units=nothing,     label="Gompertz stress coefficient"),

    # feeding and digestion, for the food and faeces fluxes
    F_m = Const(6.5; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X = Const(0.8; units=nothing,     label="digestion efficiency of food to reserve"),
    κ_P = Const(0.1; units=nothing,     label="faecation efficiency of food to faeces"),
)
pars = stripparams(par)
cpar = DEBtool_J.all_parameters(std_animal(), pars)

temperatureresponse = ArrheniusResponse(pars)
environment = ConstantEnvironment(; temperature=u"K"(22.0u"°C"), food=1.0, temperatureresponse)
organism_std = std_animal(; temperatureresponse=ArrheniusResponse())
mbe_std = DEBtool_J.MetabolismBehaviorEnvironment(; metabolism=organism_std, environment, par)
tspan = (0.0, 6000.0)

# Simulate and return one state variable on `days`, unitless; physical length by default
function curve(mbe, days; variable=:L)
    result = simulate(Simulator(; tspan=(first(days), last(days))), mbe)
    values = [state.metabolism[variable] for state in result(days)]
    return variable == :L ? ustrip.(u"cm", values ./ stripparams(mbe.par).del_M) : ustrip.(values)
end
