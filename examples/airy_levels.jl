# scripts/cap julia --project=lib/Spectra examples/airy_levels.jl
using Spectra, PadeTaylor
using Arblib: Arb

# Independently bracket each level by the ordered occupations. The final
# count certificate does not depend on the accuracy of this search.
function spectral_zero(E, j, lo=-7.0, hi=1.0)
    t = inv(1 + exp(E))
    rule = AiryRule(54)
    for _ in 1:13
        s = (lo + hi)/2
        if airy_occupations(s; rule)[j] > t
            lo = s
        else
            hi = s
        end
    end
    return airy_crossing(E, (lo+hi)/2; steps=5)
end

function levels()
    println("E   level    Fredholm zero                         enclosed radius    count left → right")
    for E in (-2, 0, 2)
        @assert iszero(airy_count(E,1))
        for j in 1:airy_count(E,-7)
            z = spectral_zero(E,j)
            c = enclose_crossing(E,z)
            @assert c.level == j
            println(lpad(E,2), "   ", j, "    ", round(BigFloat(z);digits=32),
                    "   ", Float64(ballradius(c.interval)), "   ", c.left, " → ", c.right)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && levels()
