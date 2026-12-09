phylum = "Mollusca"
class = "Bivalvia"

par = (;
    defaultchemistry(phylum, class)...,
    T_ref=Const(293.15; units=u"K", label="Reference temperature"),
    T_A=Const(8000.0; units=u"K", label="Arrhenius temperature"),
    z=Param(1.1819; units=nothing, label="zoom factor"),
    F_m=Param(13.2625; units=u"l/d/cm^2", label="{F_m}, max spec searching rate"),
    κ_X=Const(0.8; units=nothing, label="digestion efficiency of food to reserve"),
    κ_P=Const(0.1; units=nothing, label="faecation efficiency of food to faeces"),
    v=Param(0.017549; units=u"cm/d", label="energy conductance"),
    κ=Param(0.95141; units=nothing, label="allocation fraction to soma"),
    κ_R=Const(0.95; units=nothing, label="reproduction efficiency"),
    p_M=Param(15.133; units=u"J/d/cm^3", label="[p_M], vol-spec somatic maint"),
    p_T=Const(0.0; units=u"J/d/cm^2", label="{p_T}, surf-spec somatic maint"),
    k_J=Const(0.002; units=u"1/d", label="maturity maint rate coefficient"),
    E_G=Param(2376.2973; units=u"J/cm^3", label="[E_G], spec cost for structure"),
    E_Hb=Param(9.589e-5; units=u"J", label="maturity at birth"),
    E_Hs=Param(0.001416; units=u"J", label="maturity at settlement"),
    E_Hj=Param(1.682; units=u"J", label="maturity at metam"),
    E_Hp=Param(89.65; units=u"J", label="maturity at puberty"),
    h_a=Param(1.799e-9; units=u"1/d^2", label="Weibull aging acceleration"),
    s_G=Param(0.0078843; units=nothing, label="Gompertz stress coefficient"),
    T_AH=Const(116600.0; units=u"K", label="Arrhenius temperature at high boundary"),
    T_AL=Const(3848.0; units=u"K", label="Arrhenius temperature at low boundary"),
    T_H=Const(367.3; units=u"K", label="High boundary temperature"),
    T_L=Const(293.1; units=u"K", label="Low boundary temperature"),
    del_M=Param(0.52005; units=nothing, label="shape coefficient"),
    f=Const(1.0; units=nothing, label="scaled function respons, univariate"),
)

organism = asj_animal(; temperatureresponse=LowAndHighTorporResponse())

(; organism, par)
