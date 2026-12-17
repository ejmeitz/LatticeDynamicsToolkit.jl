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
