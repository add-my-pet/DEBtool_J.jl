phylum = "Arthropoda"
class = "Insecta"

par = (;
    defaultchemistry(phylum, class)...,
    # reference parameter (not to be changed)
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    # core primary parameters
    T_A=Const(8000.0; units=u"K", label="Arrhenius temperature"),
    z=Param(0.21483; units=nothing, label="zoom factor"),
    F_m=Const(6.5; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X=Const(0.8; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.1; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.0030302; units=u"cm/d", label="energy conductance"),
    κ=Param(0.82788; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    p_M=Param(18.6193; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Const(0.002; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(4433.5264; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(6.709e-04; units=u"J", label="maturity at birth"),
    E_Hp=Param(4.326e-01; units=u"J", label="maturity at puberty"),
    E_Rj=Param(900.4155; units=u"J/cm^3", label="reproduction buffer density at emergence"),
    h_a=Param(6.694e+02; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Const(1.0; units=nothing, label="Gompertz stress coefficient"),
    # other parameters
    del_M=Param(0.21843; units=nothing, label="shape coefficient for nymph"),
    del_Miw=Param(0.20495; units=nothing, label="shape coefficient for forewing imago"),
    del_Y=Param(0.51849; units=nothing, label="shape coefficient for egg"),
    f=Const(1.0; units=nothing, label="scaled functional response for 0-var data"),
    f_tL=Param(0.40221; units=nothing, label="scaled functional response for tL data"),
    t_0=Param(223.5331; units=u"d", label="time at start tL data"),
)

organism = hep_animal()

(; organism, par)
