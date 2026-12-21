using Test
using StaticArrays: SVector
include("turtle.jl")

result = simulate_turtle()
cpar = result.mbe.par
# A time in each stage after the embryo: juvenile and adult
stage_times = let (birth, puberty) = map(x -> ustrip(u"d", last(x)), transition_times(result)[1:2])
    [(birth + puberty) / 2, puberty + 500.0]
end

@testset "Powers are those of the ODE" begin
    h = 1e-3
    for t in stage_times
        o = outputs(result, t)
        rate(name) = (getproperty(result(t + h).metabolism, name) - getproperty(result(t - h).metabolism, name)) / 2h
        @test ustrip(u"J/d", o.p_A - o.p_C) ≈ ustrip(u"J", rate(:E)) rtol = 1e-4
        # p_R goes to maturity before puberty, to the buffer after
        @test ustrip(u"J/d", o.p_R) ≈ ustrip(u"J", rate(:E_H) + rate(:E_R)) rtol = 1e-4
    end
end

@testset "Mass fluxes conserve elements" begin
    for t in stage_times
        J = outputs(result, t)
        organic = SVector(J.J_X, J.J_V, J.J_E, J.J_P)
        mineral = SVector(J.J_C, J.J_H, J.J_O, J.J_N)
        balance = cpar.n_O * organic + cpar.n_M * mineral   # C, H, O, N
        @test all(abs.(balance) .<= 1e-12 * maximum(abs, organic))
    end
end

@testset "A foetus takes up reserve, not food" begin
    foetal = simulate(Simulator(; tspan=(0.0, 4000.0)),
        MetabolismBehaviorEnvironment(; metabolism=stf_animal(), environment=turtle_environment, par=turtle_par))
    birth = ustrip(u"d", last(first(transition_times(foetal))))
    o = outputs(foetal, birth / 2)
    @test iszero(o.J_X) && iszero(o.J_P)
    @test o.p_A > 0u"J/d" && o.O2_consumption > 0u"ml/hr"
end

@testset "Heat follows O₂ consumption, and dissipation is positive" begin
    for t in stage_times
        o = outputs(result, t)
        # Thornton's rule: about 450 kJ of heat per mol O₂
        @test 400 < ustrip(u"kJ/mol", o.heat / (-o.J_O)) < 500
        @test o.free_energy_dissipation > 0u"W"
    end
end
