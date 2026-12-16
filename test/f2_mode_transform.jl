using Test, Random, LinearAlgebra, StaticArrays
using LatticeDynamicsToolkit
const F2LDT = LatticeDynamicsToolkit
Base.include(F2LDT, joinpath(@__DIR__,"reference","f2_branch_sum.jl"))

@testset "F2 three mode transforms versus explicit contraction" begin
    rng = MersenneTwister(95173)
    for nb in (2,3,6,12)
        phi = randn(rng,ComplexF64,nb^3)
        e1,e2,e3 = [randn(rng,ComplexF64,nb,nb) for _ in 1:3]
        expected = zeros(ComplexF64,nb,nb,nb)
        for b1 in 1:nb, b2 in 1:nb, b3 in 1:nb
            value = 0.0+0.0im
            for i1 in 1:nb, i2 in 1:nb, i3 in 1:nb
                value += phi[(i1-1)*nb^2+(i2-1)*nb+i3]*e1[i1,b1]*e2[i2,b2]*e3[i3,b3]
            end
            expected[b3,b2,b1] = value
        end
        actual = copy(phi)
        F2LDT._thirdorder_modes!(actual,zeros(ComplexF64,nb,nb,nb),zeros(ComplexF64,nb,nb,nb),e1,e2,e3)
        @test isapprox(reshape(actual,nb,nb,nb),expected;rtol=2e-12,atol=1e-12)
    end
end

# f1_fixture is shared only to construct synthetic phonons and a weighted mesh.
function f2_fixture(rng,na;kwargs...)
    uc,_,mesh,pd = f1_fixture(rng,na;kwargs...)
    z = SVector(0.,0.,0.)
    zi = SVector{3,Int16}(0,0,0)
    blocks = [F2LDT.FC3Data[] for _ in 1:na]
    for a in 1:na, _ in 1:7
        ids = SVector(a,rand(rng,1:na),rand(rng,1:na))
        lv = SVector(z,SVector(10.,0.,0.),SVector(0.,10.,0.))
        push!(blocks[a],F2LDT.FC3Data(ids,lv,z,z,z,zi,zi,
            SArray{Tuple{3,3,3}}(randn(rng,3,3,3))))
    end
    return uc,IFC3(na,20.,blocks),mesh,pd
end

function f2_evaluate(fn,fixture,T,quantum,nt; kwargs...)
    uc,fc,mesh,pd = fixture
    pi,pa = F2LDT.precompute_planck_data(mesh,pd,T,nt)
    return fn(uc,fc,mesh,pd,pi,pa,T,quantum;n_threads=nt,kwargs...)
end

@testset "F2 transformed modes versus frozen branch sum" begin
    rng = MersenneTwister(69421)
    for na in (1,2), complex_vectors in (false,true), quantum in (false,true)
        fixture = f2_fixture(rng,na;complex_vectors)
        for T in (5.,80.,1000.)
            old = f2_evaluate(F2LDT.free_energy_thirdorder_reference,fixture,T,quantum,1)
            new = f2_evaluate(F2LDT.free_energy_thirdorder,fixture,T,quantum,1)
            @test all(isfinite,new)
            for (x,y) in zip(new,old)
                @test isapprox(x,y;rtol=2e-11,atol=1e-14)
            end
            parallel = f2_evaluate(F2LDT.free_energy_thirdorder,fixture,T,quantum,min(2,Threads.nthreads()))
            @test all(isapprox.(parallel,new;rtol=2e-12,atol=1e-14))
        end
    end
    for quantum in (false,true)
        fixture = f2_fixture(rng,2;all_skipped=true)
        @test f2_evaluate(F2LDT.free_energy_thirdorder,fixture,80.,quantum,1) == (0.,0.,0.)
    end
end

@testset "F2 temperature derivatives at fixed IFCs/phonons" begin
    fixture = f2_fixture(MersenneTwister(818),2)
    T = 100.
    h = .05
    for quantum in (false,true)
        fm = f2_evaluate(F2LDT.free_energy_thirdorder,fixture,T-h,quantum,1)[1]
        f,s,cv = f2_evaluate(F2LDT.free_energy_thirdorder,fixture,T,quantum,1)
        fp = f2_evaluate(F2LDT.free_energy_thirdorder,fixture,T+h,quantum,1)[1]
        @test isapprox(s,-(fp-fm)/(2h);rtol=2e-6,atol=1e-13)
        @test isapprox(cv,-T*(fp-2*f+fm)/h^2;rtol=2e-5,atol=1e-12)
    end
end

@testset "F2 uneven batches and reused phases" begin
    fixture = f2_fixture(MersenneTwister(913), 2)
    uc, fc, mesh, _ = fixture
    for i in eachindex(mesh.k_full)
        mesh.k_full[i] = F2LDT.QPointFull(SVector(i/11, i/17, i/29), i/36, 1)
    end
    for quantum in (false, true)
        ref = f2_evaluate(F2LDT.free_energy_thirdorder_reference, fixture, 95., quantum, 1)
        for batch in (1, 3, 64)
            got = f2_evaluate(F2LDT.free_energy_thirdorder, fixture, 95., quantum, 2; q2_batch_size=batch)
            @test all(isapprox.(got, ref; rtol=2e-11, atol=1e-14))
        end
    end
    @test_throws ArgumentError f2_evaluate(F2LDT.free_energy_thirdorder, fixture, 95., true, 1; q2_batch_size=-1)
end
