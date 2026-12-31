"""
    SingularGerm(action, expression, fixed, centre)

The right-hand side is not analytic at the germ, because `expression` vanishes
there. `fixed` tells a singularity of the equation itself, at a place that does
not depend on the solution, from one that this solution runs into.

```jldoctest
julia> bessel = ODE((z, u, du) -> -du / z - u; order = 2)
ODE of order 2: u″ = -u - u′/z

julia> jet(bessel, 0.0, (1.0, 0.0), 1.0, 5)
ERROR: SingularGerm: at z = 0.0 the right-hand side divides by z, which is zero there. This is a fixed singularity of the equation. Choose another centre.
```
"""
struct SingularGerm <: AnalysisError
    action::String
    expression::String
    fixed::Bool
    centre::Any
end
function Base.showerror(io::IO, err::SingularGerm)
    print(
        io, "SingularGerm: at z = ", err.centre, " the right-hand side ", err.action, " ",
        err.expression, ", which is zero there. "
    )
    return if err.fixed
        print(io, "This is a fixed singularity of the equation. Choose another centre.")
    else
        print(io, "The equation is singular at this state. Choose a germ at another point of the solution.")
    end
end

"""
    JetOverflow(reason)

A coefficient of the jet, or a value the right-hand side needs, is outside the
range of the number type.

```jldoctest
julia> jet(ODE((z, u) -> u^2; order = 1), 0.0, 1.0, 1e40, 20)   # u_k R^k = 1e800
ERROR: JetOverflow: coefficient 8 of the jet at z = 0.0 with scale 1.0e40 is not representable. The scale should be comparable to the distance to the nearest singularity. Use a smaller scale, a lower order, or `BigFloat`.
```
"""
struct JetOverflow <: AnalysisError
    reason::String
end
function Base.showerror(io::IO, err::JetOverflow)
    return print(
        io, "JetOverflow: ", err.reason, ". The scale should be comparable to the distance to the ",
        "nearest singularity. Use a smaller scale, a lower order, or `BigFloat`."
    )
end

"""
    UndecidedBranch(comparison)

An [`Opaque`](@ref) right-hand side compares two quantities that are equal at the
germ, so the germ does not say which branch holds around it.

```jldoctest
julia> eq = ODE(Opaque((z, u) -> real(u) > 0 ? u : -u); order = 1)
ODE of order 1: opaque right-hand side

julia> jet(eq, 0.0, 0.0, 1.0, 5)
ERROR: UndecidedBranch: the right-hand side evaluates `0.0 < 0.0` with both sides equal at the germ. Move the centre off the boundary between the branches.
```
"""
struct UndecidedBranch <: AnalysisError
    comparison::String
end
function Base.showerror(io::IO, err::UndecidedBranch)
    return print(
        io, "UndecidedBranch: the right-hand side evaluates `", err.comparison,
        "` with both sides equal at the germ. Move the centre off the boundary between the branches."
    )
end

@noinline function singular(tape::Tape, p, action, node)
    return throw(SingularGerm(action, expression(tape, node), isfixed(tape, node), p.centre))
end
@noinline function out_of_range(tape::Tape, p, f, node)
    return throw(JetOverflow("`$f` of $(expression(tape, node)) at z = $(p.centre) is not representable"))
end
