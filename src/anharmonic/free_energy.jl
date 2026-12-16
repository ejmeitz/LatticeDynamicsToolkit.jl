export free_energy_corrections

function _q2_batch(requested::Integer, nq)
    if requested isa Bool || requested < 1
        throw(ArgumentError("q2_batch_size must be a positive integer"))
    end
    return Int(min(requested, nq))
end

"""
    free_energy_corrections(T, uc, ifc2, ifc3, ifc4; mesh, quantum, n_threads, q2_batch_size=64)

Compute both analytic corrections. `q2_batch_size` limits the number of full-grid
points processed together. F2 may reduce it further to bound per-task storage.
"""
function free_energy_corrections(
        T::Float64,
        uc::CrystalStructure,
        ifc2::IFC2,
        ifc3::IFC3,
        ifc4::IFC4;
        mesh = [25, 25, 25],
        quantum::Bool = false,
        n_threads::Integer = Threads.nthreads(),
        q2_batch_size::Integer = 64
    )

    _q2_batch(q2_batch_size, prod(mesh))
    ifc_nas = [ifc2.na, ifc3.na, ifc4.na]
    if !all(length(uc) .== ifc_nas)
        error(ArgumentError("Not all IFCs are built from the unitcell you passed which has $(length(uc)) atoms."))
    end

    k_mesh_frac = FFTMesh(uc, mesh)

    pd = PhononDispersions(uc, ifc2, k_mesh_frac; n_threads = n_threads)

    # Precompute planck derivatives on IBZ and full mesh
    p_ibz, p_all = precompute_planck_data(k_mesh_frac, pd, T, n_threads)

    # First order correction is <V4>
    F4, S4, Cv4 = free_energy_fourthorder(
                    uc,
                    ifc4,
                    k_mesh_frac,
                    pd,
                    p_ibz,
                    p_all,
                    T,
                    quantum;
                    n_threads = n_threads,
                    q2_batch_size = q2_batch_size
                )

    # # Second order correction is <V3*V3>
    F3, S3, Cv3 = free_energy_thirdorder(
                    uc,
                    ifc3,
                    k_mesh_frac,
                    pd,
                    p_ibz,
                    p_all,
                    T,
                    quantum;
                    n_threads = n_threads,
                    q2_batch_size = q2_batch_size
                )


    # F = U - TS
    U3 = (F3 + (T*S3)) * Hartree_to_eV
    U4 = (F4 + (T*S4)) * Hartree_to_eV

    F3 *= Hartree_to_eV
    F4 *= Hartree_to_eV

    S3 /= kB_Hartree
    S4 /= kB_Hartree

    Cv3 /= kB_Hartree
    Cv4 /= kB_Hartree

    return (F3 = F3, F4 = F4, S3 = S3, S4 = S4, U3 = U3, U4 = U4, Cv3 = Cv3, Cv4 = Cv4)

end

struct PlanckData
    n::Array{Float64}
    dn::Array{Float64}
    ddn::Array{Float64}
end

include("f1_covariance.jl")
include("f2_mode_transform.jl")

function precompute_planck_data(qp::FFTMesh, pd::PhononDispersions, T, n_threads)

    n_mode = pd.n_mode
    n_irr = n_irr_point(qp)
    n_full = n_full_q_point(qp)

    n_iq = zeros(n_irr, n_mode)
    dn_iq = zeros(n_irr, n_mode)
    ddn_iq = zeros(n_irr, n_mode)
    @tasks for q in 1:n_irr
        @set ntasks=n_threads
        for b in 1:n_mode
            ω = pd.iq[q].omega[b]
            n_iq[q, b] = planck(T, ω)
            dn_iq[q, b] = planck_deriv(T, ω)
            ddn_iq[q, b] = planck_secondderiv(T, ω)
        end
    end

    n_aq = zeros(n_full, n_mode)
    dn_aq = zeros(n_full, n_mode)
    ddn_aq = zeros(n_full, n_mode)
    @tasks for q in 1:n_full
        @set ntasks=n_threads
        for b in 1:n_mode
            ω = pd.aq[q].omega[b]
            n_aq[q, b] = planck(T, ω)
            dn_aq[q, b] = planck_deriv(T, ω)
            ddn_aq[q, b] = planck_secondderiv(T, ω)
        end
    end

    return PlanckData(n_iq, dn_iq, ddn_iq), PlanckData(n_aq, dn_aq, ddn_aq)
end

"""
    free_energy_thirdorder(uc, fct, qp, pd, temperature, quantum)

Calculate the second order contribution to free energy, entropy, and heat capacity.

# Arguments
- `uc::CrystalStructure`: crystal structure
- `fct::IFC3`: third order force constants
- `qp::FFTMesh`: q-point mesh (must be FFT mesh)
- `pd::PhononDispersions`: phonon dispersions
- `temperature::Float64`: temperature in Kelvin
- `quantum::Bool`: use quantum statistics (true) or classical (false)

# Returns
- `fe3`: third order free energy
- `s3`: third order entropy  
- `cv3`: third order heat capacity

"""
function free_energy_thirdorder(
    uc::CrystalStructure,
    fct::IFC3,
    qp::FractionalFFTMesh,
    pd::PhononDispersions,
    p_i::PlanckData,
    p_a::PlanckData,
    temperature::Float64,
    quantum::Bool;
    n_threads::Integer = Threads.nthreads(),
    q2_batch_size::Integer = 64
)
    
    n_mode = pd.n_mode
    n_irr = n_irr_point(qp)
    n_full = n_full_q_point(qp)
    dims = Tuple(qp.mesh)
       
    # Bound the batch of Fourier tensors to 8 MiB per task (or one tensor).
    batch = min(_q2_batch(q2_batch_size, n_full), max(1, (8 * 1024^2) ÷ (16 * n_mode^3)))
    transforms = _triplet_phases(uc, fct, qp)

    # Compute broadening parameter for each mode
    sigsq = zeros(Float64, n_mode, n_irr)
    for q1 in 1:n_irr
        for b1 in 1:n_mode
            sigsq[b1, q1] = @views _adaptive_sigma(qp.radius, pd.iq[q1].vel[:, b1], pd.default_smearing[b1], 1.0)^2
        end
    end
    
    ei = _thirdorder_eigenvectors(pd.iq, n_threads)
    ea = _thirdorder_eigenvectors(pd.aq, n_threads)
    # The innermost sum reads consecutive bands at a fixed q3.
    ni, dni, ddni = p_i.n::Matrix{Float64}, p_i.dn::Matrix{Float64}, p_i.ddn::Matrix{Float64}
    na = permutedims(p_a.n::Matrix{Float64})
    dna = permutedims(p_a.dn::Matrix{Float64})
    ddna = permutedims(p_a.ddn::Matrix{Float64})

    # Main loop over irreducible and full q-points
    p = Progress(n_irr, "Second Order Correction")
    (f3, s3, cv3) = @tasks for q1 in 1:n_irr

        @set ntasks = n_threads
        @set reducer = +

        @local begin
            ptf = zeros(ComplexF64, n_mode^3)
            stage1 = zeros(ComplexF64, n_mode, n_mode, n_mode)
            stage2 = zeros(ComplexF64, n_mode, n_mode, n_mode)
            fourier = Matrix{ComplexF64}(undef, batch, n_mode^3)
            phase = Vector{ComplexF64}(undef, batch)
            q3s = Vector{Int}(undef, batch)
        end

        couplings = reshape(ptf, n_mode, n_mode, n_mode)
        f = s = cv = 0.0
        for qs in Iterators.partition(1:n_full, batch)
            for (u, q2) in enumerate(qs)
                q3s[u] = fft_third_grid_index(qp.full_index_ibz[q1], q2, dims)
            end
            _fourier_batch!(fourier, phase, transforms, fct, qs, q3s)
            for (u, q2) in enumerate(qs)
                q3 = q3s[u]
                @inbounds for m in eachindex(ptf)
                    ptf[m] = fourier[u,m]
                end
                @views _thirdorder_modes!(ptf, stage1, stage2, ei[:,:,q1], ea[:,:,q2], ea[:,:,q3])
                prefactor = qp.weights_ibz[q1] * qp.k_full[q2].weight / length(uc)
                i2 = qp.k_full[q2].irreducible_index
                i3 = qp.k_full[q3].irreducible_index
                @inbounds for b1 in 1:n_mode, b2 in 1:n_mode
                    w1 = pd.iq[q1].omega[b1]
                    w2 = pd.aq[q2].omega[b2]
                    (w1 < lo_freqtol || w2 < lo_freqtol) && continue
                    if quantum
                        n1, n2 = ni[q1,b1], na[b2,q2]
                        d1, d2 = dni[q1,b1], dna[b2,q2]
                        dd1, dd2 = ddni[q1,b1], ddna[b2,q2]
                        # Bose numerators A*(1+n3)+B and A*n3-B.
                        A, dA, ddA = 1 + n1 + n2, d1 + d2, dd1 + dd2
                        B = n1*n2
                        dB = d1*n2 + n1*d2
                        ddB = dd1*n2 + 2 * d1*d2 + n1*dd2
                        width12 = sigsq[b1,q1] + sigsq[b2,i2]
                        @simd for b3 in 1:n_mode
                            w3 = pd.aq[q3].omega[b3]
                            if w3 >= lo_freqtol
                                n3, d3, dd3 = na[b3,q3], dna[b3,q3], ddna[b3,q3]
                                # Real part of 1/(x + i*sigma), shared across F, S and Cv.
                                width2 = width12 + sigsq[b3,i3]
                                plus, minus = w1 + w2 + w3, w1 + w2 - w3
                                r = plus / (plus^2 + width2)
                                t = 3 * minus / (minus^2 + width2)
                                value = A*n3
                                deriv = dA*n3 + A*d3
                                second = ddA*n3 + 2 * dA*d3 + A*dd3
                                coeff = abs2(couplings[b3,b2,b1]) * (prefactor / 48)
                                f -= coeff * ((A + value + B)*r + (value - B)*t)
                                s += coeff * ((dA + deriv + dB)*r + (deriv - dB)*t)
                                cv += coeff * ((ddA + second + ddB)*r + (second - ddB)*t) * temperature
                            end
                        end
                    else
                        @simd for b3 in 1:n_mode
                            w3 = pd.aq[q3].omega[b3]
                            if w3 >= lo_freqtol
                                coeff = abs2(couplings[b3,b2,b1]) * prefactor * kB_Hartree^2 / (12*w1*w2*w3)
                                f -= coeff * temperature^2
                                s += 2 * coeff * temperature
                                cv += 2 * coeff * temperature
                            end
                        end
                    end
                end
            end
        end
        next!(p)
        [f, s, cv]
    end
    finish!(p)

    return f3, s3, cv3
end

"""
    free_energy_fourthorder(uc, fcf, qp, pd, temperature, quantum)

Calculate the first order correction to free energy, entropy, and heat capacity.
This is the first type (diagonal in q-space).

# Arguments
- `uc::CrystalStructure`: crystal structure
- `fcf::IFC4`: fourth order force constants
- `qp::FFTMesh`: q-point mesh (must be FFT mesh)
- `pd::PhononDispersions`: phonon dispersions
- `temperature::Float64`: temperature in Kelvin
- `quantum::Bool`: use quantum statistics (true) or classical (false)


# Returns
- `df4`: fourth order free energy
- `s4`: fourth order entropy
- `cv4`: fourth order heat capacity
"""
function free_energy_fourthorder(
    uc::CrystalStructure,
    fcf::IFC4,
    qp::FractionalFFTMesh,
    pd::PhononDispersions,
    p_i::PlanckData,
    p_a::PlanckData,
    temperature::Float64,
    quantum::Bool;
    n_threads::Integer = Threads.nthreads(),
    q2_batch_size::Integer = 64
)
    batch = _q2_batch(q2_batch_size, n_full_q_point(qp))
    left_ids = Dict{_F1Pair,Int}()
    right_ids = Dict{_F1Pair,Int}()
    for a in 1:fcf.na, term in get_interactions(fcf, a)
        ab, cd = _quartet_pairs(a, term)
        get!(left_ids, ab, length(left_ids)+1)
        get!(right_ids, cd, length(right_ids)+1)
    end
    left_pairs = _indexed_pairs(left_ids)
    right_pairs = _indexed_pairs(right_ids)
    ci = _fourthorder_covariances(pd.iq, p_i, temperature, quantum, n_threads)
    ca = _fourthorder_covariances(pd.aq, p_a, temperature, quantum, n_threads)
    left = _pair_covariances(left_pairs, ci, q_cart_from_frac.(Ref(uc), qp.k_ibz),
                             qp.weights_ibz, min(batch, length(qp)), n_threads)
    right = _pair_covariances(right_pairs, ca, [q_cart_from_frac(uc, q.r) for q in qp.k_full],
                              [q.weight for q in qp.k_full], batch, n_threads)
    f, df, ddf = _contract_quartets(uc, fcf, left, right, left_ids, right_ids)
    scale = 1 / (32length(uc))
    return scale*f, -scale*df, -scale*temperature*ddf
end

"""
    pretransform_phi3(fct::IFC3, q2, q3)

Get the Fourier transform of the third order matrix element.
Returns flattened, pretransformed matrix element.
"""
function pretransform_phi3!(
        ptf::Vector{ComplexF64},
        fct::IFC3,
        q2_cart::S,
        q3_cart::S,
        uc::CrystalStructure
    ) where {S <: StaticVector{3, Float64}}

    nb = fct.na * 3
    fill!(ptf, zero(ComplexF64))
    
    for a1 in 1:fct.na
        triplets = get_interactions(fct, a1)
        m1 = uc.invsqrtm[a1]
        for trip in triplets
            a2 = trip.idxs[2]
            a3 = trip.idxs[3]

            m_factor = m1 * uc.invsqrtm[a2] * uc.invsqrtm[a3]
            
            # Use cell offsets (lvs), NOT relative position vectors (rv)
            lv2 = trip.lvs[2]
            lv3 = trip.lvs[3]
            
            # TDEP parity: phase is -2π*(q_frac·R). Here q*_cart already includes 2π
            # via q_cart_from_frac, so we must NOT multiply by 2π again.
            iqr = -dot(q2_cart, lv2) - dot(q3_cart, lv3)
            expiqr = cis(iqr)  # exp(i*iqr)
            
            for i in 1:3, j in 1:3, k in 1:3
                ia = (a1 - 1) * 3 + i
                ib = (a2 - 1) * 3 + j
                ic = (a3 - 1) * 3 + k
                # Flattening scheme consistent with zgeru operations
                l = (ia - 1) * nb * nb + (ib - 1) * nb + ic
                ptf[l] += trip.ifcs[i, j, k] * expiqr * m_factor
            end
        end
    end
    
    return ptf
end

"""
    pretransform_phi4(fcf::IFC4, q1, q2)

Get the Fourier transform of the fourth order matrix element (first type).
Returns flattened, pretransformed matrix element.

This is a faithful port of the Fortran subroutine from fourthorder.f90.
"""
function pretransform_phi4!(
        ptf::Vector{ComplexF64},
        fcf::IFC4,
        q1_cart::S,
        q2_cart::S,
        uc::CrystalStructure
    ) where {S <: StaticVector{3, Float64}}
    
    nb = fcf.na * 3
    fill!(ptf, zero(ComplexF64))
    
    for a1 in 1:fcf.na
        m1 = uc.invsqrtm[a1]
        for quartet in get_interactions(fcf, a1)
            a2 = quartet.idxs[2]
            a3 = quartet.idxs[3]
            a4 = quartet.idxs[4]

            #! SHOULD PROBABLY PRE-MASS WEIGHT THE IFCs
            m_factor = m1 * uc.invsqrtm[a2] * uc.invsqrtm[a3] * uc.invsqrtm[a4]
            
            # Same convention as pretransform_phi3!: q*_cart already carries 2π.
            iqr = -dot(q1_cart, quartet.lvs[2]) +
                   dot(q2_cart, quartet.lvs[3]) -
                   dot(q2_cart, quartet.lvs[4])
            expiqr = cis(iqr)
            
            for l in 1:3, k in 1:3, j in 1:3, i in 1:3
                ia = (a1 - 1) * 3 + i
                ib = (a2 - 1) * 3 + j
                ic = (a3 - 1) * 3 + k
                id = (a4 - 1) * 3 + l
                # Flattening scheme consistent with zgeru operations
                m = (ia - 1) * nb^3 + (ib - 1) * nb^2 + (ic - 1) * nb + id
                ptf[m] += quartet.ifcs[i, j, k, l] * expiqr * (m_factor)
            end
        end
    end
    
    return ptf
end

