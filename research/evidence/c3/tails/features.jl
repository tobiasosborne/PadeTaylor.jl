# Poles and zeros of all charts at 60 random centres of the ℘ lattice, then poles of random
# meromorphic functions with two to six poles. "missed" counts features without a flag whose
# true distance exceeds their error.
# Usage: scripts/cap julia --project=. research/evidence/c3/tails/features.jl
include("../review/common.jl")

# Test every candidate, without selecting the one closest to the true pole.
# The two lattice zeros are ±z₀ modulo periods.
function lattice_distance(z, ω)
    j = round(Int, 2imag(z) / (sqrt(big(3)) * ω))
    i = round(Int, real(z) / ω - j / 2)
    return minimum(abs(z - ω * (u + v * cispi(big(1) / 3))) for u in (i - 1):(i + 1),v in (j - 1):(j + 1))
end

mutable struct Tally
    counts::Vector{Int}
end
Tally() = Tally(zeros(Int, 7))
const TITLE = "total artificial extrapolated uncertain unflagged missed wrong_order"
# d(p) is the distance to the nearest true feature.
function add!(t::Tally, p, d, order)
    x = p.extrapolated
    y = !p.spurious && !x && p.uncertain
    z = !p.spurious && !x && !p.uncertain
    t.counts .+= (1, p.spurious, !p.spurious && x, y, z, z && d > p.error, z && p.multiplicity != order)
    return
end

function lattice()
    rng = MersenneTwister(77)
    ω = 2wp_half()
    z0 = wp_zero()
    centres = [rand(rng) * ω + rand(rng) * ω * cispi(big(1) / 3) for _ in 1:60]
    println("lattice ", TITLE, " | nearest pole flagged")
    for k in (PadeKernel(15, 15), TauKernel(DoublePole()))
        poles, zeros_, nearest = Tally(), Tally(), 0
        reached, unsure = zeros(Int, 3), zeros(Int, 3)
        for c in centres
            z = ComplexF64(c)
            R = Float64(lattice_distance(exact(z), ω))
            a = build(k, LocalJet(ComplexF64.(wp_jet(exact(z), big(R), 30, WP)), z, R))
            s = singularities(a)
            for p in s
                p isa PadeTaylor.CutFeature && error("The lattice has no cut.")
                add!(poles, p, lattice_distance(exact(p.location), ω), 2)
                # The estimate two resolution lengths before the pole, relative to the function there.
                x = (p.location - z) * (1 - 2 / 31)
                e = errorprofile(a)(x / R) / abs(a(z + x))
                hit = (!p.spurious && !p.extrapolated) .* (e .< (1.0e-10, 1.0e-6, 1.0e-3))
                reached .+= hit
                unsure .+= p.uncertain .* hit
            end
            p = argmin(p -> abs(p.location - z), filter(p -> !p.spurious, s))
            nearest += p.extrapolated || p.uncertain
            for p in functionzeros(a)
                w = exact(p.location)
                add!(zeros_, p, min(lattice_distance(w - z0, ω), lattice_distance(w + z0, ω)), 1)
            end
        end
        println(nameof(typeof(k)), " poles ", join(poles.counts, " "), " | ", nearest, "/60")
        println("  of the poles whose surroundings are read to 1e-10, 1e-6, 1e-3: ", join(map((n, u) -> "$u/$n uncertain", reached, unsure), ", "))
        println(nameof(typeof(k)), " zeros ", join(zeros_.counts, " "))
    end
    return
end

# Σ A (z-P)^-l + g exp(3z) with 0.6 < |P| < 1.6, or the density of ∏(z-P).
function meromorphic()
    rng = MersenneTwister(12)
    println("random ", TITLE, " | true poles")
    cases = ((PadeKernel(15, 15), 1), (PadeKernel(15, 15), 2), (TauKernel(DoublePole()), 2), (TauKernel(SimplePole(1)), 1))
    tallies = map(_ -> Tally(), cases)
    present = zeros(Int, 4)
    for _ in 1:400
        P = [(0.6 + rand(rng)) * cispi(2rand(rng)) for _ in 1:rand(rng, 2:6)]
        A, g = randn(rng, length(P)), rand(rng)
        for (i, (k, l)) in pairs(cases)
            tau = k isa TauKernel
            sign = l == 2 ? 1 : -1
            f = [
                sum(sign * (tau ? 1 : A[m]) * (l == 2 ? j + 1 : 1) * P[m]^-(j + l) for m in eachindex(P)) +
                    (tau ? 0.0 : g * 3.0^j / Float64(factorial(big(j)))) for j in 0:30
            ]
            present[i] += length(P)
            for p in singularities(build(k, f))
                p isa PadeTaylor.CutFeature && continue
                add!(tallies[i], p, minimum(abs, P .- p.location), l)
            end
        end
    end
    for (i, (k, l)) in pairs(cases)
        println(nameof(typeof(k)), " order ", l, " ", join(tallies[i].counts, " "), " | ", present[i])
    end
    return
end
setprecision(lattice, 512)
meromorphic()
