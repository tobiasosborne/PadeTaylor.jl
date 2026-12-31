# What radius and singularities say about jets with a known answer, in Float64.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/singularities.jl
include("common.jl")

function row(name, truth, f)
    v = Float64.(real.(prepare(Float64, cauchy_jet(f, big(0), big(1), 30), :clean)))
    a = build(PadeKernel(15, 15), v)
    r = radius(a)
    said = r isa PadeTaylor.UnresolvedRadius ? "unresolved at $(fmt(r.distance))±$(fmt(r.uncertainty))" : r isa PadeTaylor.RadiusEstimate ?
        "$(r.kind) at $(fmt(r.distance))±$(fmt(r.uncertainty)), exponent $(fmt(r.exponent))±$(fmt(r.exponent_error))" : string(nameof(typeof(r)))
    near = [(ComplexF64(round(p.location; digits = 5)), p.multiplicity, p.spurious ? :spurious : !PadeTaylor._trusted(p) ? :unresolved : :clean) for p in singularities(a) if abs(p.location) < 1.1]
    return println(name, "\n  truth  ", truth, "\n  radius ", said, "\n  poles  ", isempty(near) ? "none within 1.1" : join(near[1:min(end, 4)], " "))
end

function run_study()
    row("sqrt(1-z)+1/(1-z/1.1)", "algebraic 0.5 at 1", z -> sqrt(1 - z) + 1 / (1 - z / big"1.1"))
    row("sqrt(1-z)+1/(1-z/1.5)", "algebraic 0.5 at 1", z -> sqrt(1 - z) + 1 / (1 - z / big"1.5"))
    row("1/(1-z)+100sqrt(1-z)", "pole of order 1 at 1", z -> 1 / (1 - z) + 100sqrt(1 - z))
    row("exp(1/(1-z))", "essential at 1", z -> exp(1 / (1 - z)))
    row("exp(z)+1/(1-z)^3", "pole of order 3 at 1", z -> exp(z) + 1 / (1 - z)^3)
    row("exp(z)+1/(1-z)^4", "pole of order 4 at 1", z -> exp(z) + 1 / (1 - z)^4)
    row("exp(z)+1e-9/(1-z)", "weak pole at 1", z -> exp(z) + big"1e-9" / (1 - z))
    row("sqrt(1-z)", "algebraic 0.5 at 1, no pole", z -> sqrt(1 - z))
    row("1/(1-z^3)", "three simple poles at 1", z -> 1 / (1 - z^3))
    return row("exp(z^2)", "entire", z -> exp(z^2))
end
setprecision(run_study, 512)
