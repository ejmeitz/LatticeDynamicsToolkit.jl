# Frozen F2 oracle from LDT 38cbb7a8e088f7f6aef1397624a2bbd99f476157.
function free_energy_thirdorder_reference(
    uc::CrystalStructure,
    fct::IFC3,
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
    nb2 = nb * nb
    n_irr = n_irr_point(qp)
    n_full = n_full_q_point(qp)
    dims = Tuple(qp.mesh)

    # Compute broadening parameter for each mode
    sigsq = zeros(Float64, n_irr, n_mode)
    for q1 in 1:n_irr
        for b1 in 1:n_mode
            sigsq[q1, b1] = @views _adaptive_sigma(qp.radius, pd.iq[q1].vel[:, b1], pd.default_smearing[b1], 1.0)^2
        end
    end

    # Ω = (2pi)^3 / volume(uc)
    one_im = ComplexF64(1.0, 0.0)

    # Main loop over irreducible and full q-points
    p = Progress(n_irr, "Second Order Correction")
    (f3, s3, cv3) = @tasks for q1 in 1:n_irr

        @set ntasks = n_threads
        @set reducer = +

        @local begin
            ptf = zeros(ComplexF64, n_mode^3)
            evp1 = zeros(ComplexF64, n_mode^2)
            evp2 = zeros(ComplexF64, n_mode^3)
            egv1 = zeros(ComplexF64, n_mode)
            egv2 = zeros(ComplexF64, n_mode)
            egv3 = zeros(ComplexF64, n_mode)
            q2_full_cart = @MVector zeros(Float64, 3)
            q3_full_cart = @MVector zeros(Float64, 3)
        end

        res = [0.0, 0.0, 0.0] # f3, s3, cv3

        for q2 in 1:n_full
            q2_full_cart .= q_cart_from_frac(uc, qp.k_full[q2].r)

            # Find q3 such that q1 + q2 + q3 = 0
            q3 = fft_third_grid_index(qp.full_index_ibz[q1], q2, dims)

            # Convert q-vector to cartesian
            q3_full_cart .= q_cart_from_frac(uc, qp.k_full[q3].r)

            # Prefactor including integration weights
            prefactor = qp.weights_ibz[q1] * qp.k_full[q2].weight / length(uc)

            # Pre-transform the matrix element
            pretransform_phi3!(
                ptf,
                fct,
                q2_full_cart,
                q3_full_cart,
                uc
            )

            for b1 in 1:n_mode
                # Get first phonon
                ω1 = pd.iq[q1].omega[b1]
                ω1 < lo_freqtol && continue

                n1 = p_i.n[q1, b1]
                dn1 = p_i.dn[q1, b1]
                ddn1 = p_i.ddn[q1, b1]
                egv1 .= view(pd.iq[q1].egv, :, b1) ./ sqrt(ω1)

                for b2 in 1:n_mode
                    # Get second phonon
                    ω2 = pd.aq[q2].omega[b2]
                    ω2 < lo_freqtol && continue

                    n2 = p_a.n[q2, b2]
                    dn2 = p_a.dn[q2, b2]
                    ddn2 = p_a.ddn[q2, b2]
                    egv2 .= view(pd.aq[q2].egv, :, b2) ./ sqrt(ω2)

                    # Outer product: evp1 = egv2 * egv1^T
                    # zgeru(n_mode, n_mode, 1.0, egv2, 1, egv1, 1, evp1, n_mode)
                    fill!(evp1, 0.0)
                    evp1_mat = reshape(evp1, n_mode, n_mode)
                    BLAS.geru!(one_im, egv2, egv1, evp1_mat)

                    for b3 in 1:n_mode
                        # Get third phonon
                        ω3 = pd.aq[q3].omega[b3]
                        ω3 < lo_freqtol && continue

                        n3 = p_a.n[q3, b3]
                        dn3 = p_a.dn[q3, b3]
                        ddn3 = p_a.ddn[q3, b3]
                        egv3 .= view(pd.aq[q3].egv, :, b3) ./ sqrt(ω3)

                        # Project on third phonon: evp2 = egv3 * evp1^T
                        # zgeru(n_mode, n_mode^2, 1.0, egv3, 1, evp1, 1, evp2, n_mode)
                        fill!(evp2, 0.0)
                        evp2_mat = reshape(evp2, n_mode, n_mode^2)
                        BLAS.geru!(one_im, egv3, evp1, evp2_mat)
                        evp2 .= conj.(evp2)

                        # This is just dot product in a weird order to match
                        # the indexing scheme used in the pre-transform
                        evp2_3d = reshape(evp2, nb, nb, nb)  # (i3, i2, i1)
                        c0 = 0.0 + 0.0im
                        @inbounds for i1 in 1:nb, i2 in 1:nb, i3 in 1:nb
                            m = (i1 - 1) * nb2 + (i2 - 1) * nb + i3  # ptf index (i1, i2, i3)
                            c0 += evp2_3d[i3, i2, i1] * ptf[m]
                        end
                        psisq = abs2(c0) * prefactor

                        if quantum
                            # Get smearing parameter
                            sig1 = sigsq[q1, b1]
                            sig2 = sigsq[qp.k_full[q2].irreducible_index, b2]
                            sig3 = sigsq[qp.k_full[q3].irreducible_index, b3]
                            sigma = sqrt(sig1 + sig2 + sig3)

                            # Free energy formulas
                            f1 = (n1 + 1.0) * (n2 + n3 + 1.0) + n2 * n3
                            f2 = n3 * (n1 + n2 + 1.0) - n1*n2

                            # Entropy formulas
                            df1 = dn1 * (n2 + n3 + 1.0) + (n1 + 1.0) * (dn2 + dn3) + dn2 * n3 + n2 * dn3
                            df2 = dn3 * (n1 + n2 + 1.0) + (dn1 * (n3 - n2)) + (dn2 * (n3 - n1))

                            # Heat capacity formulas
                            ddf1 = ddn1 * (n2 + n3 + 1.0) + 2.0 * dn1 * (dn2 + dn3) +
                                   (n1 + 1.0) * (ddn2 + ddn3) + ddn2 * n3 + n2 * ddn3 + 2.0 * dn2 * dn3
                            ddf2 = (ddn3 * (n1 + n2 + 1.0)) + (dn3 * (dn1 + dn2)) +
                                   (ddn1 * (n3 - n2)) + (dn1 * (dn3 - dn2)) +
                                   (ddn2 * (n3 - n1)) + (dn2 * (dn3 - dn1))

                            # Compute principal values with smearing
                            f1 = f1 * real(1.0 / (ω1 + ω2 + ω3 + im * sigma))
                            df1 = df1 * real(1.0 / (ω1 + ω2 + ω3 + im * sigma))
                            ddf1 = ddf1 * real(1.0 / (ω1 + ω2 + ω3 + im * sigma))
                            f2 = 3.0 * f2 * real(1.0 / (ω1 + ω2 - ω3 + im * sigma))
                            df2 = 3.0 * df2 * real(1.0 / (ω1 + ω2 - ω3 + im * sigma))
                            ddf2 = 3.0 * ddf2 * real(1.0 / (ω1 + ω2 - ω3 + im * sigma))

                            # Combine
                            f0 = (f1 + f2) / 48.0
                            df0 = (df1 + df2) / 48.0
                            ddf0 = (ddf1 + ddf2) * temperature / 48.0
                        else
                            # Classical case
                            f0 = (kB_Hartree * temperature)^2 / (ω1 * ω2 * ω3) / 12.0
                            df0 = kB_Hartree^2 * temperature / (ω1 * ω2 * ω3) / 6.0
                            ddf0 = kB_Hartree^2 * temperature / (ω1 * ω2 * ω3) / 6.0
                        end

                        # Accumulate
                        res[1] -= f0 * psisq
                        res[2] += df0 * psisq
                        res[3] += ddf0 * psisq
                    end
                end
            end
        end
        next!(p)
        res # the thing reduced
    end
    finish!(p)

    return f3, s3, cv3
end
