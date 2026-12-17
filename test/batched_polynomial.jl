@testset "V0 batch size" begin
    ext = Base.get_extension(LatticeDynamicsToolkit, :LAMMPSExt)
    @test ext._v0_batch_size(100_000, 40, nothing) == 64
    @test ext._v0_batch_size(1_000, 40, nothing) == 1
    @test ext._v0_batch_size(1_000, 40, 128) == 25
    @test ext._v0_batch_size(100_000, 40, 128) == 128
    @test_throws ArgumentError ext._v0_batch_size(100_000, 40, 0)
    @test_throws ArgumentError ext._v0_batch_size(100_000, 40, -1)

    path = joinpath(DATA_DIR, "SW")
    ucfile = joinpath(path, "infile.ucposcar")
    uc = CrystalStructure(ucfile)
    sc = CrystalStructure(joinpath(path, "infile.ssposcar"))
    ifc2, ifc3, ifc4 = load_ifcs(path, ucfile, 1300, 3)
    potential = joinpath(path, "Si.sw")
    make_calc = cell -> LAMMPSCalculator(cell, ["pair_style sw", "pair_coeff * * \"$potential\" Si"])
    function sample_with_width(width)
        Random.seed!(1842)
        make_energy_dataset(QuantumConfigSettings(17, 1300.0), uc, sc, make_calc;
            ifc2, ifc3, ifc4, v0_batch_size=width, n_threads=1, verbose=false)
    end
    direct = sample_with_width(1)
    batched = sample_with_width(7)
    for (x, y) in zip(direct, batched)
        @test x ≈ y rtol=1e-12
    end
end

@testset "Batched V3 and V4 versus direct contractions" begin
    ldt = LatticeDynamicsToolkit
    ext = Base.get_extension(ldt, :LAMMPSExt)
    rng = MersenneTwister(7391)
    na = 2
    # Reuse nonsymmetric tensors with repeated sites and distinct periodic images.
    _, cubic, _, _ = f2_fixture(rng, na)
    _, quartic, _, _ = f1_fixture(rng, na)
    fc2 = IFC2(na, 0.0, [ldt.FC2Data[] for _ in 1:na], false, ldt.PolarIFC2(na))

    u = randn(rng, 128, 3 * na)
    v3, v4 = zeros(128), zeros(128)
    for (fc3, fc4) in ((cubic, quartic), (nothing, quartic), (cubic, nothing))
        p3 = ext._polynomial(fc3, Val(3))
        p4 = ext._polynomial(fc4, Val(4))
        # Reuse both output buffers for a short final batch.
        for n in (128, 7)
            ext._evaluate!(v3, v4, u, n, p3, p4)
            ref = map(1:n) do i
                dr = reinterpret(SVector{3,Float64}, u[i, :])
                energies(dr, fc2; fc3, fc4, n_threads=1)
            end
            @test v3[1:n] ≈ getindex.(ref, 2) rtol=1e-13
            @test v4[1:n] ≈ getindex.(ref, 3) rtol=1e-13
        end
    end
end
