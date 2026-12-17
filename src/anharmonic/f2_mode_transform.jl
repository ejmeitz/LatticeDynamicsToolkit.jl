# Conjugation and frequency normalization are shared by every q-pair using a
# point. Zero columns preserve the branch-sum routine's skipped-mode rule.
function _thirdorder_eigenvectors(points, n_threads::Integer)
    nb = length(first(points).omega)
    scaled = zeros(ComplexF64, nb, nb, length(points))
    @tasks for q in eachindex(points)
        @set ntasks = n_threads
        point = points[q]
        for b in 1:nb
            omega = point.omega[b]
            omega < lo_freqtol && continue
            factor = inv(sqrt(omega))
            for i in 1:nb
                scaled[i,b,q] = conj(point.egv[i,b]) * factor
            end
        end
    end
    return scaled
end

# Input phi is last-index-fast: reshape(phi,B,B,B)[i3,i2,i1]. Transform
# i3, then i2, then i1. e1/e2/e3 are already conjugated and normalized, so
# the first multiplication uses transpose (not adjoint). On return, phi holds
# all couplings in [b3,b2,b1] order. Buffers are distinct and reused per worker.
# Each stage is O(B^4); thermal weighting remains an O(B^3) loop.
function _thirdorder_modes!(phi, stage1, stage2, e1, e2, e3)
    nb = size(e1,1)
    mul!(reshape(stage1,nb,nb^2), transpose(e3), reshape(phi,nb,nb^2))
    for i1 in 1:nb
        @views mul!(stage2[:,:,i1], stage1[:,:,i1], e2)
    end
    mul!(reshape(phi,nb^2,nb), reshape(stage2,nb^2,nb), e1)
    return nothing
end

# The q2 and q3 phase factors depend only on the corresponding translation.
# Cache them once per distinct vector instead of calling cis for every triplet
# in every pair of wavevectors.
function _triplet_phases(uc, fct, qp)
    shifts = Dict{SVector{3,Float64},Int}()
    ids = Tuple{Int,Int}[]
    masses = Float64[]
    for a in 1:fct.na, term in get_interactions(fct, a)
        b, c = term.idxs[2], term.idxs[3]
        u = get!(shifts, term.lvs[2], length(shifts)+1)
        v = get!(shifts, term.lvs[3], length(shifts)+1)
        push!(ids, (u, v))
        push!(masses, uc.invsqrtm[a]*uc.invsqrtm[b]*uc.invsqrtm[c])
    end
    cart = [q_cart_from_frac(uc, q.r) for q in qp.k_full]
    phases = Matrix{ComplexF64}(undef, length(cart), length(shifts))
    for (shift, j) in shifts, q in eachindex(cart)
        phases[q,j] = cis(-dot(cart[q], shift))
    end
    return (; phases, ids, masses)
end

# Store q2 in the contiguous dimension so each Cartesian IFC entry updates
# a whole batch. Preserve the last-index-fast layout of pretransform_phi3!.
function _fourier_batch!(out, phase, table, fct, qs, q3s)
    nb = 3 * fct.na
    fill!(out, 0)
    n = 0
    @inbounds for a in 1:fct.na, term in get_interactions(fct, a)
        n += 1
        r2, r3 = table.ids[n]
        for (u, q) in enumerate(qs)
            phase[u] = table.masses[n] * table.phases[q,r2] * table.phases[q3s[u],r3]
        end
        for i in 1:3, j in 1:3, k in 1:3
            x = 3 * (a - 1) + i
            y = 3 * (term.idxs[2] - 1) + j
            z = 3 * (term.idxs[3] - 1) + k
            m = ((x-1)*nb + y-1)*nb + z
            phi = term.ifcs[i,j,k]
            @simd for u in 1:length(qs)
                out[u,m] += phi * phase[u]
            end
        end
    end
    return nothing
end
