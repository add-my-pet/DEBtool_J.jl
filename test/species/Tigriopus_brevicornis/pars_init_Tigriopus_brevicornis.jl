phylum = "Arthropoda"
class = "Hexanauplia"

par = (;
    defaultchemistry(phylum, class)...,
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    T_A=Const(12000.0; units=u"K", label="Arrhenius temperature"),
    z=Param(0.95804; units=nothing, label="zoom factor"),
    F_m=Const(6.5; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X=Const(0.18; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.7; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.021357; units=u"cm/d", label="energy conductance"),
    κ=Param(0.12086; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    p_M=Param(21.4773; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Const(0.002; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(4431.405; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(0.002313; units=u"J", label="maturity at birth"),
    E_Hp=Param(0.2491; units=u"J", label="maturity at puberty"),
    h_a=Param(7.761e-5; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Const(0.0001; units=nothing, label="Gompertz stress coefficient"),
    f=Const(1.0; units=nothing, label="scaled functional response for 0-var data"),
)

organism = sbp_animal()

(; organism, par)
