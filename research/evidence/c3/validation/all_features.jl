include("../review/common.jl")

# Test every candidate, without selecting the one closest to the true pole.
# The two lattice zeros are ±z₀ modulo periods.
function lattice_distance(z, ω)
    j = round(Int, 2imag(z) / (sqrt(big(3)) * ω))
    i = round(Int, real(z) / ω - j / 2)
    return minimum(abs(z - ω * (u + v * cispi(big(1) / 3))) for u in (i - 1):(i + 1),v in (j - 1):(j + 1))
end

function check_all()
    rng = MersenneTwister(77)
    ω = 2wp_half()
    z0 = wp_zero()
    centres = [rand(rng) * ω + rand(rng) * ω * cispi(big(1) / 3) for _ in 1:60]
    for k in (PadeKernel(15, 15), TauKernel(DoublePole()))
        counts = zeros(Int, 2, 4)
        for c in centres
            z = ComplexF64(c)
            R = Float64(lattice_distance(exact(z), ω))
            f = wp_jet(exact(z), big(R), 30, WP)
            a = build(k, LocalJet(ComplexF64.(f), z, R))
            for (i, features) in pairs((singularities(a), functionzeros(a)))
                for p in features
                    counts[i, 1] += 1
                    if p.spurious || p.unresolved
                        counts[i, 2] += 1
                        continue
                    end
                    w = exact(p.location)
                    d = i == 1 ? lattice_distance(w, ω) : min(lattice_distance(w - z0, ω), lattice_distance(w + z0, ω))
                    counts[i, 3] += d > p.error
                    counts[i, 4] += p.multiplicity != (i == 1 ? 2 : 1)
                end
            end
        end
        for i in 1:2
            println(nameof(typeof(k)), i == 1 ? " poles " : " zeros ", "total flagged missed wrong_order ", join(counts[i, :], " "))
        end
    end
    return
end
setprecision(check_all, 512)
