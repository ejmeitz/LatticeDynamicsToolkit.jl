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
