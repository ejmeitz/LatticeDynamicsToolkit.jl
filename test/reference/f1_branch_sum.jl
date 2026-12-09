# Frozen branch-sum oracle from LDT 38cbb7a8e088f7f6aef1397624a2bbd99f476157.
function free_energy_fourthorder_reference(
    uc::CrystalStructure,
    fcf::IFC4,
    qp::FractionalFFTMesh,
    pd::PhononDispersions,
    p_i::PlanckData,
    p_a::PlanckData,
    temperature::Float64,
    quantum::Bool;
    n_threads::Integer = Threads.nthreads()
)

    n_mode = pd.n_mode
    nb = n_mode
    nb2 = n_mode^2
    nb3 = n_mode^3
    n_irr = n_irr_point(qp)
    n_full = n_full_q_point(qp)

    # Ω = (2pi)^3 / volume(uc)
    one_im = ComplexF64(1.0, 0.0)

    # Main loop
    p = Progress(n_irr, desc = "First Order Correction")
    (f4, s4, cv4) = @tasks for q1 in 1:n_irr
        @set ntasks = n_threads
        @set reducer = .+

        @local begin
            ptf = zeros(ComplexF64, n_mode^4)
            evp1 = zeros(ComplexF64, n_mode^2)
            evp2 = zeros(ComplexF64, n_mode^2)
            evp3 = zeros(ComplexF64, n_mode^4)
            egv1 = zeros(ComplexF64, n_mode)
            egv2 = zeros(ComplexF64, n_mode)
            q1_ibz_cart = @MVector zeros(Float64, 3)
            q2_full_cart = @MVector zeros(Float64, 3)
        end

        evp1_mat = reshape(evp1, n_mode, n_mode)
        evp2_mat = reshape(evp2, n_mode, n_mode)
        evp3_mat = reshape(evp3, n_mode^2, n_mode^2)

        f4_ = 0.0; s4_ = 0.0; cv4_ = 0.0

        q1_ibz_cart .= q_cart_from_frac(uc, qp.k_ibz[q1])

        for q2 in 1:n_full

            q2_full_cart .= q_cart_from_frac(uc, qp.k_full[q2].r)

            # Prefactor
            prefactor = qp.weights_ibz[q1] * qp.k_full[q2].weight / length(uc)

            pretransform_phi4!(
                ptf,
                fcf,
                q1_ibz_cart,
                q2_full_cart,
                uc
            )

            for b1 in 1:n_mode
                ω1 = pd.iq[q1].omega[b1]
                ω1 < lo_freqtol && continue

                egv1 .= view(pd.iq[q1].egv, :, b1) ./ sqrt(ω1)

                # Outer products matching BLAS calls
                # zgerc(n_mode, n_mode, 1.0, egv1, 1, egv1, 1, evp1, n_mode)
                # evp1 = egv1 * conj(egv1)^T
                fill!(evp1, 0.0)
                BLAS.ger!(one_im, egv1, egv1, evp1_mat)

                for b2 in 1:n_mode
                    ω2 = pd.aq[q2].omega[b2]
                    ω2 < lo_freqtol && continue

                    egv2 .= view(pd.aq[q2].egv, :, b2) ./ sqrt(ω2)

                    # zgerc(n_mode, n_mode, 1.0, egv2, 1, egv2, 1, evp2, n_mode)
                    # evp2 = egv2 * conj(egv2)^T
                    fill!(evp2, 0.0)
                    BLAS.ger!(one_im, egv2, egv2, evp2_mat)

                    # zgeru(n_mode^2, n_mode^2, 1.0, evp2, 1, evp1, 1, evp3, n_mode^2)
                    fill!(evp3, 0.0)
                    BLAS.geru!(one_im, evp2, evp1, evp3_mat)
                    evp3 .= conj.(evp3)

                    # This is just dot product in a weird order to match
                    # the indexing scheme used in the pre-transform
                    evp3_4d = reshape(evp3, n_mode, n_mode, n_mode, n_mode)  # no allocation
                    psisq = 0.0
                    @inbounds for j1 in 1:nb, i1 in 1:nb, j2 in 1:nb, i2 in 1:nb
                        # ptf expects indices in order (j1, i1, j2, i2)
                        m = (j1 - 1) * nb3 + (i1 - 1) * nb2 + (j2 - 1) * nb + i2
                        psisq += real(evp3_4d[i2, j2, i1, j1] * ptf[m])
                    end

                    if quantum
                        n1 = p_i.n[q1, b1]
                        dn1 = p_i.dn[q1, b1]
                        ddn1 = p_i.ddn[q1, b1]
                        n2 = p_a.n[q2, b2]
                        dn2 = p_a.dn[q2, b2]
                        ddn2 = p_a.ddn[q2, b2]

                        # Free energy
                        f0 = (2.0 * n1 + 1.0) * (2.0 * n2 + 1.0) / 32.0
                        # Entropy
                        df0 = 2.0 * dn1 * (2.0 * n2 + 1.0) + (2.0 * n1 + 1.0) * 2.0 * dn2
                        df0 = df0 / 32.0
                        # Heat capacity
                        ddf0 = 2.0 * ddn1 * (2.0 * n2 + 1.0) + 2.0 * ddn2 * (2.0 * n1 + 1.0) + 8.0 * dn1 * dn2
                        ddf0 = ddf0 * temperature / 32.0
                    else
                        # Classical case
                        f0 = (kB_Hartree * temperature)^2 / (ω1 * ω2) / 8.0
                        df0 = kB_Hartree^2 * temperature / (ω1 * ω2) / 4.0
                        ddf0 = kB_Hartree^2 * temperature / (ω1 * ω2) / 4.0
                    end

                    # Accumulate
                    f4_ += f0 * psisq * prefactor
                    s4_ -= df0 * psisq * prefactor
                    cv4_ -= ddf0 * psisq * prefactor
                end
            end
        end
        next!(p)
        (f4_, s4_, cv4_) # the thing to be reduced
    end
    finish!(p)


    return f4, s4, cv4
end
