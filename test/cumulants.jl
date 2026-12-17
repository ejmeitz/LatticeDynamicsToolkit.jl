using Tar
using p7zip_jll: p7zip

# Inputs are the unit cells and second- through fourth-order IFCs from
# CrystalCumulants.jl (c24896f), paper/{LJ_Argon,LJ_Neon,SW_Silicon}.tar.gz.
# Values from the original branch sums (38cbb7a), on the same 5³ mesh.
# Each tuple is F, U (eV/atom), S, Cv (kB/atom).
function check_cumulants(dir, T, quantum, f1, f2)
    uc = joinpath(dir, "infile.ucposcar")
    ifc2 = read_ifc2(joinpath(dir, "infile.forceconstant"), uc)
    ifc3 = read_ifc3(joinpath(dir, "infile.forceconstant_thirdorder"), uc)
    ifc4 = read_ifc4(joinpath(dir, "infile.forceconstant_fourthorder"), uc)
    result = free_energy_corrections(T, CrystalStructure(uc), ifc2, ifc3, ifc4;
        mesh=fill(5, 3), quantum, n_threads=1)

    @testset "F1 (quartic)" begin
        for (actual, expected) in zip((result.F4, result.U4, result.S4, result.Cv4), f1)
            @test actual ≈ expected rtol=1e-9 atol=1e-12
        end
    end
    @testset "F2 (cubic)" begin
        for (actual, expected) in zip((result.F3, result.U3, result.S3, result.Cv3), f2)
            @test actual ≈ expected rtol=1e-9 atol=1e-12
        end
    end
end

@testset "Analytic cumulants" begin
    archive = joinpath(@__DIR__, "fixtures", "cumulants.tar.gz")
    mktempdir() do tmp
        Tar.extract(`$(p7zip()) x -so $archive`, tmp)
        @testset "Classical LJ argon, 80 K" begin
            check_cumulants(joinpath(tmp, "LJ_Argon"), 80.0, false,
                (5.254223762243e-5, -5.254223762243e-5, -0.01524318895564, -0.01524318895564),
                (-7.573288124398e-4, 7.573288124398e-4, 0.2197109737223, 0.2197109737223))
        end
        @testset "Quantum LJ neon, 14 K" begin
            check_cumulants(joinpath(tmp, "LJ_Neon"), 14.0, true,
                (7.067853570719e-5, 6.304718100972e-5, -0.006325587451427, -0.02345936027098),
                (-1.939886034565e-4, -4.294103543728e-5, 0.1252024887728, 0.2361482041393))
        end
        @testset "Classical SW silicon, 1600 K" begin
            check_cumulants(joinpath(tmp, "SW_Silicon"), 1600.0, false,
                (-5.438968632356e-4, 5.438968632356e-4, 0.007889578969074, 0.007889578969074),
                (-2.515013779971e-3, 2.515013779971e-3, 0.03648191627241, 0.03648191627241))
        end
    end
end
