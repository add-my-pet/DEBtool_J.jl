phylum = "Chordata"
class = "Actinopterygii"

par = (;
    defaultchemistry(phylum, class)...,
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    T_A=Const(8000.0; units=u"K", label="Arrhenius temp"),
    z=Param(0.81478; units=nothing, label="zoom factor"),
    F_m=Const(6.5; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X=Const(0.8; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.1; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.020637; units=u"cm/d", label="energy conductance"),
    κ=Param(0.83431; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    p_M=Param(494.8412; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Const(0.002; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(5214.928; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(0.386; units=u"J", label="maturity at birth"),
    E_Hj=Param(2.035; units=u"J", label="maturity at metam"),
    E_Hp=Param(268.6; units=u"J", label="maturity at puberty"),
    h_a=Param(2.796e-7; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Const(0.0001; units=nothing, label="Gompertz stress coefficient"),
    del_M=Param(0.10511; units=nothing, label="shape coefficient"),
    f=Const(1.0; units=nothing, label="scaled functional response for 0-var data"),
)

organism = abj_animal()

(; organism, par)
