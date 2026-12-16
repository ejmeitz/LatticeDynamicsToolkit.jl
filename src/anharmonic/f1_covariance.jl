# C[i,j,q] = sum_b conj(e[i,b]) e[j,b] w_b / omega_b.
# The transposed storage matches the last-index-fast Fourier IFC layout:
# Phi[a,b,c,d] contracts with C[b,a,q1] C[d,c,q2]. The weights and their
# temperature derivatives reproduce the existing quantum/classical formulas.
# The field omits SMatrix's storage-length parameter. Recover its concrete
# value type once per point so scalar reads do not allocate boxed ComplexF64s.
@inline _f1_eigenvectors(point::PhononDispersionPoint{N}) where N =
    point.egv::SMatrix{N,N,ComplexF64,N*N}

function _fourthorder_covariances(points, planck_data::PlanckData,
                                  temperature::Float64, quantum::Bool,
                                  n_threads::Integer)
    nb = length(first(points).omega)
    nq = length(points)
    # PlanckData's fields have an abstract array rank. Expose the existing
    # q-by-branch matrix layout so these weights and the inner products remain
    # Float64/ComplexF64 instead of allocating boxed scalar arithmetic.
    occupations = planck_data.n::Matrix{Float64}
    first_derivatives = planck_data.dn::Matrix{Float64}
    second_derivatives = planck_data.ddn::Matrix{Float64}
    c = zeros(ComplexF64, nb, nb, nq)
    dc = zeros(ComplexF64, nb, nb, nq)
    ddc = zeros(ComplexF64, nb, nb, nq)
    @tasks for q in 1:nq
        @set ntasks = n_threads
        point = points[q]
        eigenvectors = _f1_eigenvectors(point)
        for b in 1:nb
            omega = point.omega[b]
            omega < lo_freqtol && continue
            if quantum
                w = (2occupations[q,b] + 1) / omega
                dw = 2first_derivatives[q,b] / omega
                ddw = 2second_derivatives[q,b] / omega
            else
                dw = 2kB_Hartree / omega^2
                w = temperature * dw
                ddw = 0.0
            end
            for j in 1:nb, i in 1:nb
                product = conj(eigenvectors[i,b]) * eigenvectors[j,b]
                c[i,j,q] += product * w
                dc[i,j,q] += product * dw
                ddc[i,j,q] += product * ddw
            end
        end
    end
    return (value=c, first=dc, second=ddc)
end

# A quartet phase separates into exp(-i q1.L2) exp(i q2.(L3-L4)).
# Sum the weighted 3x3 covariance blocks once per distinct atom pair
# and translation. The two legs use different meshes and weights.
const _F1Pair = Tuple{Int,Int,SVector{3,Float64}}

function _indexed_pairs(ids)
    pairs = Vector{_F1Pair}(undef, length(ids))
    for (key, i) in ids
        pairs[i] = key
    end
    return pairs
end

function _pair_covariances(pairs, cov, cart, weights, batch, n_threads)
    blocks = zeros(ComplexF64, 3, 3, 3, length(pairs))
    @tasks for t in eachindex(pairs)
        @set ntasks = n_threads
        @local phases = Vector{ComplexF64}(undef, batch)
        a, b, shift = pairs[t]
        for qs in Iterators.partition(eachindex(cart), batch)
            @inbounds for (u,q) in enumerate(qs)
                phases[u] = weights[q] * cis(dot(cart[q], shift))
            end
            @inbounds for (u,q) in enumerate(qs), j in 1:3, i in 1:3
                row, col = 3(b-1)+j, 3(a-1)+i
                blocks[i,j,1,t] += phases[u] * cov.value[row,col,q]
                blocks[i,j,2,t] += phases[u] * cov.first[row,col,q]
                blocks[i,j,3,t] += phases[u] * cov.second[row,col,q]
            end
        end
    end
    return blocks
end

@inline function _quartet_pairs(a, quartet)
    _, b, c, d = quartet.idxs
    return (a, b, -quartet.lvs[2]), (c, d, quartet.lvs[3] - quartet.lvs[4])
end

function _contract_quartets(uc, fcf, left, right, left_ids, right_ids)
    f = df = ddf = 0.0
    for a in 1:fcf.na, term in get_interactions(fcf, a)
        ab, cd = _quartet_pairs(a, term)
        u, v = left_ids[ab], right_ids[cd]
        mass = uc.invsqrtm[a] * uc.invsqrtm[ab[2]] * uc.invsqrtm[cd[1]] * uc.invsqrtm[cd[2]]
        @inbounds for l in 1:3, k in 1:3, j in 1:3, i in 1:3
            phi = mass * term.ifcs[i,j,k,l]
            x, dx, ddx = left[i,j,1,u], left[i,j,2,u], left[i,j,3,u]
            y, dy, ddy = right[k,l,1,v], right[k,l,2,v], right[k,l,3,v]
            f += phi * real(x*y)
            df += phi * real(dx*y + x*dy)
            ddf += phi * real(ddx*y + 2dx*dy + x*ddy)
        end
    end
    return f, df, ddf
end
