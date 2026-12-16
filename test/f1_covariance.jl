using Test, Random, LinearAlgebra, StaticArrays
using LatticeDynamicsToolkit
const F1LDT = LatticeDynamicsToolkit
Base.include(F1LDT, joinpath(@__DIR__, "reference", "f1_branch_sum.jl"))

# Deliberately nonsymmetric IFCs, unequal q weights and complex eigenvectors
# expose index/conjugation mistakes that cubic, real-valued fixtures can hide.
function f1_fixture(rng, na; complex_vectors=true, all_skipped=false)
    nb = 3na
    z = SVector(0.0, 0.0, 0.0)
    zi = SVector{3,Int16}(0,0,0)
    lattice = SMatrix{3,3,Float64}(10I)
    uc = CrystalStructure([SVector(Float64(i-1),0.,0.) for i in 1:na],
        fill(:Ar,na),fill(10000.,na),lattice)
    blocks = [F1LDT.FC4Data[] for _ in 1:na]
    for a in 1:na, _ in 1:7
        ids = SVector(a,rand(rng,1:na),rand(rng,1:na),rand(rng,1:na))
        lv = SVector(z,SVector(10.,0.,0.),SVector(0.,10.,0.),SVector(0.,0.,10.))
        push!(blocks[a],F1LDT.FC4Data(ids,lv,z,z,z,z,zi,zi,zi,
            SArray{Tuple{3,3,3,3}}(randn(rng,3,3,3,3))))
    end
    fc = IFC4(na,20.,blocks)
    qs = [SVector(i/2,j/2,k/2) for i in 0:1 for j in 0:1 for k in 0:1]
    full = [F1LDT.QPointFull(q,1/8,i<=2 ? 1 : 2) for (i,q) in enumerate(qs)]
    mesh = F1LDT.FFTMesh{true,Int}(SVector(2,2,2),qs[[1,5]],[.25,.75],[1,5],full,.1,na)
    points = map(eachindex(qs)) do q
        a = complex_vectors ? randn(rng,ComplexF64,nb,nb) : complex.(randn(rng,nb,nb))
        egv = SMatrix{nb,nb,ComplexF64}(Matrix(qr(a).Q))
        omega = .001 .+ .002rand(rng,nb)
        q==1 && (omega[1:3] .= [-.001,0.,F1LDT.lo_freqtol/2])
        all_skipped && fill!(omega,0.)
        F1LDT.PhononDispersionPoint{nb}(SVector{nb}(omega),zeros(SMatrix{3,nb,Float64}),egv)
    end
    pd = F1LDT.PhononDispersions{nb}(nb,points[[1,5]],points,fill(.0001,nb))
    return uc,fc,mesh,pd
end

function f1_evaluate(fn,fixture,T,quantum,nt; kwargs...)
    uc,fc,mesh,pd = fixture
    pi,pa = F1LDT.precompute_planck_data(mesh,pd,T,nt)
    return fn(uc,fc,mesh,pd,pi,pa,T,quantum;n_threads=nt,kwargs...)
end

@testset "F1 covariance versus frozen branch sum" begin
    rng = MersenneTwister(47219)
    for na in (1,2), complex_vectors in (false,true), quantum in (false,true)
        fixture = f1_fixture(rng,na;complex_vectors)
        for T in (5.,80.,1000.)
            old = f1_evaluate(F1LDT.free_energy_fourthorder_reference,fixture,T,quantum,1)
            new = f1_evaluate(F1LDT.free_energy_fourthorder,fixture,T,quantum,1)
            @test all(isfinite,new)
            for (x,y) in zip(new,old)
                @test isapprox(x,y;rtol=2e-11,atol=1e-14)
            end
            parallel = f1_evaluate(F1LDT.free_energy_fourthorder,fixture,T,quantum,min(2,Threads.nthreads()))
            @test all(isapprox.(parallel,new;rtol=2e-12,atol=1e-14))
        end
    end
    for quantum in (false,true)
        fixture = f1_fixture(rng,2;all_skipped=true)
        @test f1_evaluate(F1LDT.free_energy_fourthorder,fixture,80.,quantum,1) == (0.,0.,0.)
    end
end

@testset "F1 temperature derivatives at fixed IFCs/phonons" begin
    fixture = f1_fixture(MersenneTwister(984),2)
    T = 100.
    h = .05
    for quantum in (false,true)
        fm = f1_evaluate(F1LDT.free_energy_fourthorder,fixture,T-h,quantum,1)[1]
        f,s,cv = f1_evaluate(F1LDT.free_energy_fourthorder,fixture,T,quantum,1)
        fp = f1_evaluate(F1LDT.free_energy_fourthorder,fixture,T+h,quantum,1)[1]
        @test isapprox(s,-(fp-fm)/(2h);rtol=2e-6,atol=1e-13)
        @test isapprox(cv,-T*(fp-2*f+fm)/h^2;rtol=2e-5,atol=1e-12)
    end
end

@testset "F1 weighted complex phases and uneven q2 batches" begin
    fixture = f1_fixture(MersenneTwister(712), 2)
    _,_,mesh,_ = fixture
    mesh.k_ibz[2] = SVector(.17, .32, .11)
    for i in eachindex(mesh.k_full)
        mesh.k_full[i] = F1LDT.QPointFull(SVector(i/11, i/17, i/29), i/36, 1)
    end
    for quantum in (true, false)
        ref = f1_evaluate(F1LDT.free_energy_fourthorder_reference, fixture, 82., quantum, 1)
        for batch in (1, 3, 32)
            got = f1_evaluate(F1LDT.free_energy_fourthorder, fixture, 82., quantum, 2; q2_batch_size=batch)
            @test all(isapprox.(got, ref; rtol=2e-11, atol=1e-14))
        end
    end
    @test_throws ArgumentError f1_evaluate(F1LDT.free_energy_fourthorder, fixture, 82., true, 1; q2_batch_size=0)
end
