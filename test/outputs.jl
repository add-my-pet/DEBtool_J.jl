using Test
using StaticArrays: SVector
include("turtle.jl")

result = simulate_turtle()
cpar = result[Juvenile].mbe.par
birth, puberty = map(x -> ustrip(u"d", last(x)), transition_times(result)[1:2])
# A time in each stage after the embryo
stage_times = (Juvenile => (birth + puberty) / 2, Adult => puberty + 500.0)

@testset "Times are evaluated by the stage they fall in" begin
    ts = [birth / 2, birth, first(stage_times).second, puberty + 1.0]
    @test result(ts) == [result[Embryo](birth / 2), result[Embryo](birth),
        result[Juvenile](first(stage_times).second), result[Adult](puberty + 1.0)]
    @test_throws DomainError result[Juvenile](puberty + 1.0)
    @test @inferred(outputs(result[Adult], puberty + 1.0)).t == (puberty + 1.0)u"d"
end

@testset "Powers are those of the ODE" begin
    h = 1e-3
    for (S, t) in stage_times
        stage = result[S]
        o = outputs(stage, t)
        rate(name) = (getproperty(stage(t + h).metabolism, name) - getproperty(stage(t - h).metabolism, name)) / 2h
        @test ustrip(u"J/d", o.p_A + o.p_F - o.p_C) ≈ ustrip(u"J", rate(:E)) rtol = 1e-4
        # p_R goes to maturity before puberty, to the buffer after
        @test ustrip(u"J/d", o.p_R) ≈ ustrip(u"J", rate(:E_H) + rate(:E_R)) rtol = 1e-4
    end
end

@testset "Mass fluxes conserve elements" begin
    for J in outputs(result, [last(p) for p in stage_times])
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
    o = outputs(foetal[Foetus], birth / 2)
    @test iszero(o.p_A) && iszero(o.J_X) && iszero(o.J_P)
    @test o.p_F > 0u"J/d" && o.O2_consumption > 0u"ml/hr"
end

@testset "Heat follows O₂ consumption, and dissipation is positive" begin
    for o in outputs(result, [last(p) for p in stage_times])
        # Thornton's rule: about 450 kJ of heat per mol O₂
        @test 400 < ustrip(u"kJ/mol", o.heat / (-o.J_O)) < 500
        @test o.free_energy_dissipation > 0u"W"
    end
end
