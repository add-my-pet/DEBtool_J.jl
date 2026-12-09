phylum = "Chordata"
class = "Chondrichthyes"

par = (;
    defaultchemistry(phylum, class)...,
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    T_A=Const(8000.0; units=u"K", label="Arrhenius temperature"),
    z=Param(34.7775; units=nothing, label="zoom factor for females"),
    F_m=Const(6.5; units=u"l/d/cm^2", label="{F_M}, max spec searching rate"),
    κ_X=Const(0.8; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.1; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.019781; units=u"cm/d", label="energy conductance"),
    κ=Param(0.80733; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    p_M=Param(17.9705; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Const(0.002; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(5229.7977; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(80730.0; units=u"J", label="maturity at birth"),
    E_Hp=Param(1.388e7; units=u"J", label="maturity at puberty for females"),
    h_a=Param(2.825e-9; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Const(0.0001; units=nothing, label="Gompertz stress coefficient"),
    s_F=Const(1e10; units=nothing, label="Stress coefficient of foetal development"),
    del_M=Param(0.089953; units=nothing, label="shape coefficient"),
    f=Const(1.0; units=nothing, label="scaled functional response for 0-var data"),
)

organism = stf_animal()

(; organism, par)
