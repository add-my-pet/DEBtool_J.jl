using DEBtool_J, Test, Unitful
using DEBtool_J: tempcorr

# DEBtool's tempcorr: the low ratio at or below T_ref, the high ratio above
function debtool_tempcorr(T; T_ref, T_A, T_L=nothing, T_AL=nothing, T_H=nothing, T_AH=nothing)
    s_A = exp(T_A / T_ref - T_A / T)
    s_L = isnothing(T_L) ? 1.0 : (1 + exp(T_AL / T_ref - T_AL / T_L)) / (1 + exp(T_AL / T - T_AL / T_L))
    s_H = isnothing(T_H) ? 1.0 : (1 + exp(T_AH / T_H - T_AH / T_ref)) / (1 + exp(T_AH / T_H - T_AH / T))
    return s_A * (T <= T_ref ? s_L : s_H)
end

@testset "Temperature responses are DEBtool's tempcorr" begin
    par = (; T_ref=293.15u"K", T_A=8000.0u"K", T_L=278.15u"K", T_AL=20000.0u"K", T_H=306.15u"K", T_AH=50000.0u"K")
    low = (; par.T_ref, par.T_A, par.T_L, par.T_AL)
    high = (; par.T_ref, par.T_A, par.T_H, par.T_AH)
    temperatures = u"K".((0.0:2.5:45.0)u"°C")
    for (Response, reference) in (
        ArrheniusResponse => (; par.T_ref, par.T_A),
        LowTorporResponse => low,
        HighTorporResponse => high,
        LowAndHighTorporResponse => par,
    )
        response = Response(par)
        @test tempcorr(response, par.T_ref) ≈ 1
        @test tempcorr(response, temperatures) ≈ [debtool_tempcorr(T; reference...) for T in temperatures] rtol = 1e-12
        # Built from the parameters, as the simulation and estimation do
        @test tempcorr(Response(), par, 30.0u"°C") ≈ tempcorr(response, u"K"(30.0u"°C"))
    end
end
