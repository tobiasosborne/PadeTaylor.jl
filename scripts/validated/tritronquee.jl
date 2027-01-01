# scripts/cap julia scripts/validated/tritronquee.jl > /path/to/CheckedTail.lean
# Rational inverse-power expansion at and beyond z=75/2.
include(joinpath(@__DIR__,"../../examples/oracles/tritronquee.jl"))

function tail(io,n=40)
    d = TritronqueeOracle.coefficients(n)
    D = big(675000)^n
    p = [d[k+1]*big(675000)^(n-k) for k in 0:n]
    q = [(1-5k)*p[k+1] for k in 0:n]
    h = zeros(BigInt,2n+1)
    h[1] = 84375D^2
    for j in 0:n
        h[j+2] += D*(1+5j)*q[j+1]
        for k in 0:n
            h[j+k+1] -= 84375p[j+1]*p[k+1]
        end
    end
    @assert all(iszero,h[1:n+1])
    @assert sum(abs,h)*big(10)^54 < D^2
    list(x) = "["*join(x,",")*"]"
    y,v = -5sum(p)//(2D),-sum(q)//(30D)
    Y,V = round.(BigInt,(y,v).*big(10)^54)
    println(io,"""
    import PadeTaylor.Validated.TritronqueeFirstPole
    import PadeTaylor.Validated.TritronqueeCompactGrid
    import PadeTaylor.Validated.TritronqueeExterior
    namespace PadeTaylor.Validated.Tritronquee
    set_option maxRecDepth 8000
    set_option maxHeartbeats 0
    def series : Expansion where
      n := $n
      D := $D
      p := $(list(p[2:end]))
      q := $(list(q[2:end]))
      h := $(list(h[n+2:end]))

    theorem lhs : series.check (2^3500) = true := by decide +kernel
    theorem rhs : series.small (2^3500) := by decide +kernel
    theorem rounding : series.rounded ($Y) ($V) := by decide +kernel
    theorem germ : TritronqueeGerm ($Y) ($V) := Expansion.germ lhs rhs rounding
    #check germ
    #print axioms germ
    end PadeTaylor.Validated.Tritronquee""")
    return y,v
end

if abspath(PROGRAM_FILE) == @__FILE__
    include("tritronquee_steps.jl")
    include("tritronquee_pole.jl")
    include("tritronquee_sector_lean.jl")
    printorigin(stdout,tail(stdout)...)
    compact_proof(stdout)
    println("""
    namespace PadeTaylor.Validated.Tritronquee
    theorem compactSector : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 4 →
        |z.arg| < 4 * Real.pi / 5 → AnalyticAt ℂ u z :=
      Compact.compact (Compact.checked RealRow.origin)
    #check compactSector
    #print axioms compactSector
    #print axioms Boutroux.exterior_bound
    /-- For u″ = 6 u² − z with the negative branch on the positive ray,
    the open sector |arg z| < 4π/5, including zero, is free of poles. -/
    theorem sector : TritronqueeSector := Boutroux.sector_of_compact compactSector
    #check sector
    #print axioms sector
    end PadeTaylor.Validated.Tritronquee""")
end
