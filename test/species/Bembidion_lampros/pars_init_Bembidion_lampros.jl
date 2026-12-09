phylum = "Arthropoda"
class = "Insecta"

par = (;
    defaultchemistry(phylum, class)...,
    # reference parameter (not to be changed)
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    # core primary parameters
    T_A=Const(6000.0; units=u"K", label="Arrhenius temperature"),
    z=Param(0.077409; units=nothing, label="zoom factor"),
    F_m=Const(6.5; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X=Const(0.8; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.3; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.0083676; units=u"cm/d", label="energy conductance"),
    κ=Param(0.3937; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    κ_V=Param(0.0025641; units=nothing, label="conversion efficiency E -> V -> E"),
    p_M=Param(352.7321; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Param(0.0019019; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(4391.7606; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(6.769e-02; units=u"J", label="maturity at birth"),
    E_Hp=Param(1.500e-01; units=u"J", label="maturity at puberty"),
    E_He=Param(7.692e-02; units=u"J", label="maturity at emergence"),
    E_Rj=Param(2.4623e-12; units=u"J/cm^3", label="reproduction buffer density at pupation"),
    h_a=Param(1.585e-06; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Param(7.56e-08; units=nothing, label="Gompertz stress coefficient"),
    # other parameters
    T_AH=Const(15000.0; units=u"K", label="Arrhenius temperature above upper boundary"),
    T_AL=Const(15000.0; units=u"K", label="Arrhenius temperature below lower boundary"),
    T_H=Param(308.6503; units=u"K", label="upper boundary temperature"),
    T_L=Param(78.9424; units=u"K", label="lower boundary temperature"),
    del_M_I=Const(0.25111; units=nothing, label="shape coefficient for imago"),
    del_M_L=Const(0.22; units=nothing, label="shape coefficient for larva"),
    f=Const(1.0; units=nothing, label="scaled functional response for 0-var data"),
    k_E=Param(2.674e-09; units=u"1/d", label="reserve turnover rate"),
    moult_ratios=(
        Param(1.7751; units=nothing, label="stress at instar 1: L_1^2/ L_b^2"),
        Param(2.9578; units=nothing, label="stress at instar 2: L_2^2/ L_1^2"),
        Param(3.714; units=nothing, label="stress at instar 3: L_3^2/ L_2^2"),
    ),
)

organism = hax_animal(; temperatureresponse=LowAndHighTorporResponse())

(; organism, par)
