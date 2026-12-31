# A regular front with both error tolerances and an exact cover test.
using PadeTaylor
let
    ode = ODE((z, u, v) -> -u; order=2)
    A = Atlas(ode, Germ(0.0im, (0.0, 1.0)); kernel=TaylorKernel(), order=26, tol=1e-10)
    target = Box(-8, 8, -4, 4)
    report = cover!(A, target)
    println(report, ", charts = ", length(A), ", exact cover = ", iscovered(A, target))
    @assert iscovered(report)
    grid = (x + im*y for x in -8:0.25:8 for y in -4:0.25:4)
    err = maximum(z -> abs(A(z) - sin(z)), grid)
    overlaps = defects(A)
    println("maximum |atlas - sin| = ", err, ", overlap defect = ",
            maximum(d -> d.defect, overlaps), ", violations = ", count(d -> !d.matches, overlaps))
end
