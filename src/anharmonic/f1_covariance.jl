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

# Contract the second pair first, then apply the first pair and the product
# rule. This visits each Fourier IFC element once, uses no B^4 product buffer,
# and retains the existing signs/prefactors in free_energy_fourthorder.
function _contract_fourthorder_covariances(ptf, ci, ca, qi::Int, qa::Int)
    nb = size(ci.value, 1)
    f = 0.0 + 0.0im
    df = 0.0 + 0.0im
    ddf = 0.0 + 0.0im
    m = 0
    @inbounds for a in 1:nb, b in 1:nb
        r = 0.0 + 0.0im
        dr = 0.0 + 0.0im
        ddr = 0.0 + 0.0im
        for c in 1:nb, d in 1:nb
            m += 1
            phi = ptf[m]
            r += phi * ca.value[d,c,qa]
            dr += phi * ca.first[d,c,qa]
            ddr += phi * ca.second[d,c,qa]
        end
        f += ci.value[b,a,qi] * r
        df += ci.first[b,a,qi] * r + ci.value[b,a,qi] * dr
        ddf += ci.second[b,a,qi] * r + 2ci.first[b,a,qi] * dr + ci.value[b,a,qi] * ddr
    end
    return real(f), real(df), real(ddf)
end
