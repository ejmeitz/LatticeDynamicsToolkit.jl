include("batched_polynomial.jl")

function _v0_batch_size(n_configs, n_threads, requested)
    if isnothing(requested)
        # Only prepare the polynomials when enough draws share the setup cost.
        n_configs < max(128, 32 * n_threads) && return 1
        requested = 128
    end
    requested > 0 || throw(ArgumentError("v0_batch_size must be positive"))
    return min(requested, cld(n_configs, n_threads))
end

"""
    make_energy_dataset(settings, uc, sc, make_calc; ifc2, ifc3=nothing,
                        ifc4=nothing, v0_batch_size=nothing, n_threads=Threads.nthreads(), verbose=true)

Evaluate harmonic samples with a LAMMPS calculator created by `make_calc(sc)`.
`v0_batch_size` limits the number of configurations each worker processes
together for V3 and V4. The default uses up to 128 and switches to direct
contractions for small runs. Use `1` to force direct contractions or a larger
positive integer to request batching. Each worker's displacement buffer uses
approximately `24 * length(sc) * batch_size` bytes. The sample count and the
number of LAMMPS evaluations are unchanged.
"""
function LatticeDynamicsToolkit.make_energy_dataset(
        cc_settings::ConfigSettings,
        uc::CrystalStructure,
        sc::CrystalStructure,
        make_calc::Function;
        ifc2::Union{IFC2, AmorphousIFC2}, # required, but pass as kwarg
        ifc3::Union{Nothing, IFC3} = nothing,
        ifc4::Union{Nothing, IFC4} = nothing,
        v0_batch_size::Union{Nothing,Integer} = nothing,
        n_threads::Integer = Threads.nthreads(),
        verbose::Bool = true
    )

    batch_size = _v0_batch_size(cc_settings.n_configs, n_threads, v0_batch_size)
    valid_ifcs = Iterators.filter(!isnothing, (ifc2, ifc3, ifc4))

    if isa(ifc2, AmorphousIFC2) && (ifc3 !== nothing || ifc4 !== nothing)
        error(ArgumentError("Does not make sense to use AmorphousIFC2 with other higher order IFCs to build energy dataset"))
    end
    
    verbose && @info "Remapping IFCs to Supercell"
    valid_ifcs_remapped = remap(sc, uc, valid_ifcs...)
    valid_ifcs_remapped_kwargs = LatticeDynamicsToolkit.build_kwargs(valid_ifcs_remapped...)

    # Build dense long-range polar data once (TDEP fcp equivalent)
    fcp = nothing
    if isa(ifc2, IFC2) && valid_ifcs_remapped_kwargs.ifc2.has_polar_data
        fcp = DensePolarIFCs(valid_ifcs_remapped_kwargs.ifc2, uc, sc)
        verbose && @info "Built dense polar IFCs (LAMMPS dataset)" na=fcp.na lambda=valid_ifcs_remapped_kwargs.ifc2.polar.lambda
    end
    
    return _make_energy_dataset(
            cc_settings,
            sc, make_calc;
            valid_ifcs_remapped_kwargs...,
            fcp = fcp,
            batch_size = batch_size,
            n_threads = n_threads,
            verbose = verbose
        )
end

# Quantum weight: w = sech²(ħω/2kT) = 4n(n+1)/(2n+1)²
function _mode_weight(::QuantumConfigSettings, n_i::Float64)
    denom = 2*n_i + 1
    return 4 * n_i * (n_i + 1) / (denom * denom)
end
_mode_weight(::ClassicalConfigSettings, ::Float64) = 1.0

# Explicit ∂g/∂T factor: (x/T) tanh(x/2), with g = sech²(x/2).
# Classical g ≡ 1 ⇒ derivative vanishes.
function _mode_weight_dT(::ClassicalConfigSettings, ::Float64, ::Float64)
    return 0.0
end
function _mode_weight_dT(::QuantumConfigSettings, T::Float64, ω::Float64)
    if T < LatticeDynamicsToolkit.lo_temperaturetol
        return 0.0
    end
    x = ω / (LatticeDynamicsToolkit.kB_Hartree * T)
    if x > 1e2
        return 0.0
    end
    return (x / T) * tanh(x / 2)
end

# Precompute c_i = w_i * (1/2) * m_i * ω_i² * σ_i² and ∂c_i/∂T (explicit g(T) only).
# Mass factor needed for proper energy units (Hartree)
function _v2_tilde_coefficients(CS::ConfigSettings, freqs_view, sigma_sq, masses)
    T = CS.temperature
    coeffs = zeros(length(freqs_view))
    dcoeffs = zeros(length(freqs_view))
    for (i, (ω, σ², m)) in enumerate(zip(freqs_view, sigma_sq, masses))
        w = _mode_weight(CS, LatticeDynamicsToolkit.planck(T, ω))
        # the `mode_amplitude` function is mass normalized already
        # so we need to multiply by mass here to get correct units
        c = w * 0.5 * m * ω^2 * σ²
        coeffs[i] = c
        dcoeffs[i] = _mode_weight_dT(CS, T, ω) * c
    end
    return coeffs, dcoeffs
end

# Assumes IFCs are supercell already
# Compute true energy given `calc` via AtomsCalculators
function _make_energy_dataset(
    cc_settings::ConfigSettings,
    sc::CrystalStructure,
    make_calc::Function;
    ifc2::Union{IFC2, AmorphousIFC2},
    ifc3::Union{Nothing, IFC3} = nothing,
    ifc4::Union{Nothing, IFC4} = nothing,
    fcp::Union{Nothing,DensePolarIFCs} = nothing,
    batch_size::Integer,
    n_threads::Integer = Threads.nthreads(),
    D::Int = 3,
    verbose::Bool = true     
)
    valid_ifcs = Iterators.filter(!isnothing, (ifc2, ifc3, ifc4))

    LatticeDynamicsToolkit.remap_checks(sc, valid_ifcs...)

    dynmat = dynmat_gamma(ifc2, sc)
    freqs_sq, phi = get_modes(dynmat, Val{true}())
    freqs = sqrt.(freqs_sq)  # Will error for negative frequencies which I am ok with

    N_atoms = Int(length(freqs) / D)

    # Prepare frequencies and amplitudes
    freqs_view, phi_view, atom_masses = LatticeDynamicsToolkit.prepare(freqs, phi, D, sc.m)
    
    phi_view_T = transpose(phi_view)
    atom_masses_T = transpose(atom_masses)
    mean_amplitude_matrix = LatticeDynamicsToolkit.mean_amplitude.(Ref(cc_settings), freqs_view, atom_masses_T)

    # Pre-scale modes by their amplitudes
    phi_A = phi_view_T .* mean_amplitude_matrix

    # Compute V2_tilde and ∂V2_tilde/∂T coefficients (include mass for proper energy units)
    sigma_sq = mean_amplitude_matrix .^ 2
    coeffs, dcoeffs = _v2_tilde_coefficients(cc_settings, freqs_view, sigma_sq, atom_masses)

    # Prepare coefficients serially so task creation doesn't change seeded draws.
    batched = batch_size > 1 && (ifc3 !== nothing || ifc4 !== nothing)
    cubic = batched ? _polynomial(ifc3, Val(3)) : nothing
    quartic = batched ? _polynomial(ifc4, Val(4)) : nothing
    fc3 = batched ? nothing : ifc3
    fc4 = batched ? nothing : ifc4
    width = batched ? batch_size : 1

    # Storage arrays
    tep_energies = zeros(SVector{4, Float64}, cc_settings.n_configs)
    V = zeros(Float64, cc_settings.n_configs)
    V2_tilde = zeros(Float64, cc_settings.n_configs)
    dV2_tilde_dT = zeros(Float64, cc_settings.n_configs)

    # LAMMPSCalculator only supports metal units
    x_cart_eq_ang = copy(sc.x_cart) .* bohr_to_A

    # Each worker keeps its own LAMMPS instance for all of its batches.
    chunks = OhMyThreads.index_chunks(eachindex(V); n=n_threads)
    calculators = [make_calc(sc) for _ in chunks]

    verbose && @info "Building Energy Dataset"
    p = Progress(cc_settings.n_configs; desc="Calculating Energies", dt = 0.25, color = :magenta, enabled = verbose)
    @tasks for worker in eachindex(calculators)
        @set begin
            ntasks = n_threads
            scheduler = :static
        end
        tmp = similar(phi_A)
        coord_storage = zeros(D * N_atoms)
        coord_row = reshape(coord_storage, 1, :)
        cs = reinterpret(SVector{D,Float64}, coord_storage)
        randn_storage = zeros(D * N_atoms - D)
        f_zero_buf = zeros(D, N_atoms)
        u = Matrix{Float64}(undef, width, length(coord_storage))
        x = zeros(width)
        y = zeros(width)
        calc = calculators[worker]

        for rows in Iterators.partition(chunks[worker], width)
            for (r, n) in enumerate(rows)
                randn!(randn_storage)
                tmp .= phi_A .* randn_storage
                sum!(coord_row, tmp)
                # Save displacements in Bohr before converting to LAMMPS positions.
                batched && (u[r, :] .= coord_storage)
                tep_energies[n] = SVector(energies(cs, ifc2; fc3, fc4, fcp, n_threads=1))
                V2_tilde[n] = sum(coeffs[i] * randn_storage[i]^2 for i in eachindex(randn_storage))
                dV2_tilde_dT[n] = sum(dcoeffs[i] * randn_storage[i]^2 for i in eachindex(randn_storage))

                cs .*= bohr_to_A
                cs .+= x_cart_eq_ang
                V[n] = single_point_potential_energy(f_zero_buf, cs, calc)
            end
            if batched
                _evaluate!(x, y, u, length(rows), cubic, quartic)
                for (r, n) in enumerate(rows)
                    e2, _, _, ep = tep_energies[n]
                    tep_energies[n] = SVector(e2, x[r], y[r], ep)
                end
            end
            next!(p; step=length(rows))
        end
    end
    verbose && finish!(p)

    return Hartree_to_eV .* tep_energies, V, Hartree_to_eV .* V2_tilde, Hartree_to_eV .* dV2_tilde_dT
end
