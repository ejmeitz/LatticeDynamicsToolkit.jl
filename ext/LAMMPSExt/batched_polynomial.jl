# Collect all coefficients of the same scalar displacement product. Sorting
# the Cartesian indices includes repeated atoms and periodic images without
# assuming that the IFC tensors are exactly permutation symmetric.
function _polynomial(fc, ::Val{K}) where K
    # Group by the lowest atom index to keep the temporary dictionary small.
    groups = [Tuple{Int,Int}[] for _ in 1:fc.na]
    for (a, terms) in enumerate(fc.atoms), (i, term) in enumerate(terms)
        term.idxs[1] == a && all(j -> 1 <= j <= fc.na, term.idxs) ||
            throw(ArgumentError("Invalid remapped IFC indices $(term.idxs) for atom $a"))
        push!(groups[minimum(term.idxs)], (a, i))
    end

    Key = NTuple{K,Int32}
    lists = Vector{Vector{Tuple{Key,Float64}}}(undef, fc.na)
    coeffs = Dict{Key,Float64}()
    for a in eachindex(groups)
        empty!(coeffs)
        for (owner, idx) in groups[a]
            term = fc.atoms[owner][idx]
            for I in CartesianIndices(term.ifcs)
                w = term.ifcs[I]
                iszero(w) && continue
                coords = 3 .* (term.idxs .- 1) .+ SVector(Tuple(I))
                key = convert(Key, Tuple(sort(coords)))
                coeffs[key] = get(coeffs, key, 0.0) + w
            end
        end
        lists[a] = sort!([(key, w / factorial(K)) for (key, w) in coeffs if !iszero(w)]; by=first)
    end
    return lists
end
_polynomial(::Nothing, ::Val) = ()

# Each column contains one Cartesian coordinate for consecutive configurations.
function _evaluate!(x, y, u, count, cubic, quartic)
    fill!(x, 0.0)
    fill!(y, 0.0)
    @inbounds for terms in cubic, ((i, j, k), w) in terms
        @simd for r in 1:count
            x[r] += w * u[r,i] * u[r,j] * u[r,k]
        end
    end
    @inbounds for terms in quartic, ((i, j, k, l), w) in terms
        @simd for r in 1:count
            y[r] += w * u[r,i] * u[r,j] * u[r,k] * u[r,l]
        end
    end
end
