using BijectiveHilbert # must be 0.6.1 or later

# hilbert curve interface: parameter index to a triple: pmin, pmax, pnumber
# for each dimension/index in the parameters
input = [1 => (0, 5, 20), 2 => (2.2, 3.4, 23), 3 => (-2, 2, 152)]

# must be vector pair, because encoder needs to have sorted dimensions
function hilbert_pcurve(input)
    # transform to hilbert appropriate
    pidxs = [k for (k, v) in input]
    powers2 = [round(Int, log2(v[3])) for (k, v) in input]
    pranges = [range(v[1], v[2]; length = 2^powers2[i]) for (i, (k, v)) in enumerate(input)]
    # produce hilbert parameter curve
    hencoder = BijectiveHilbert.Compact(Int, powers2)
    intseq = 1:prod(2 .^ powers2)
    point_out = zeros(Int, length(powers2))
    T = promote_type(typeof.(first.(pranges))...)
    # output however can be `Dict` so that parameter indices can be used
    hilbert_curve = map(intseq) do i
        decode_hilbert!(hencoder, point_out, i)
        pvals = getindex.(pranges, point_out)
        return Dict(k => v for (k, v) in zip(pidxs, pvals))
    end
    return hilbert_curve
end

hilbert_pcurve(input::AbstractDict) = hilbert_pcurve(collect(input))