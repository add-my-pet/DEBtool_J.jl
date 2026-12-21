# A turtle at 25 °C and abundant food, for simulation tests
using DEBtool_J, ModelParameters, Unitful
using DEBtool_J: MetabolismBehaviorEnvironment

turtle_par = (; defaultchemistry("Chordata", "Reptilia")...,
    T_ref=293.15u"K",
    z=Param(13.2002; units=nothing), v=Param(0.060464; units=u"cm/d"), κ=Param(0.7362; units=nothing),
    p_M=Param(16.4025; units=u"J/d/cm^3"), k_J=Param(0.00060219; units=u"1/d"), E_G=Param(7857.8605; units=u"J/cm^3"),
    E_Hb=Param(1.366e4; units=u"J"), E_Hp=Param(1.168e7; units=u"J"),
    h_a=Param(1.211e-9; units=u"1/d^2"), del_M=Param(0.61719; units=nothing),
    p_T=Const(0.0; units=u"J/d/cm^2"), T_A=Const(8000.0; units=u"K"), κ_R=Const(0.95; units=nothing),
    f=Const(1.0; units=nothing), s_G=Const(0.0001; units=nothing),
    F_m=Const(6.5; units=u"l/d/cm^2"), κ_X=Const(0.8; units=nothing), κ_P=Const(0.1; units=nothing),
)
turtle_environment = ConstantEnvironment(; temperature=u"K"(25.0u"°C"), food=1.0,
    temperatureresponse=ArrheniusResponse(stripparams(turtle_par)))
turtle_model(; par=turtle_par) =
    MetabolismBehaviorEnvironment(; metabolism=std_animal(), environment=turtle_environment, par)
simulate_turtle(; par=turtle_par, tspan=(0.0, 4000.0)) = simulate(Simulator(; tspan), turtle_model(; par))
