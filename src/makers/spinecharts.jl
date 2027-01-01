"""
    Spine(; degree=24, guess=nothing, jacobian=nothing, ...)

Boundary-value maker. `makechart(Spine(), eq, (left, right); tol, germ_tol)`
uses the values (Dirichlet data) and error estimates of two germs on the
same sheet. For general boundary conditions or multiple segments, first
solve with [`spine`](@ref), then `glue!(atlas, solution)`.
"""
struct Spine{O} <: Maker
    options::O
end
Spine(; kwargs...) = Spine((; kwargs...))

# A derivative can be less accurate than the value. On the segment
# |T′_k| ≤ k², and on the ellipse the same bound times ρ^(k−1) holds by
# expanding U_{k−1} in powers of the Joukowski parameter.
_spine_factor(a) = max(1, (a.profile.degree + a.profile.extra)^2 / abs(a.scale))

function makechart(m::Spine, ::ODE{2}, a::ChebyshevSpine;
                   tol=1e-10, germ_tol=tol/100, sheet=1, germ=nothing)
    domain = read_domain(a, tol)
    p = ErrorProfile(a.profile; tol, germ_tol)
    budget = germ_tol / _spine_factor(a)
    g = a.profile(0) <= budget ? read_domain(a, budget) : nothing
    return Chart(Affine(a.centre, complex(a.scale)), a; domain, germ_domain=g,
                 profile=p, germ, provenance=(; maker=m), sheet)
end
"""
    makechart(a::ChebyshevSpine; tol, sheet=1)

A chart of the function that `a` approximates, on the largest ellipse about its segment that keeps to `tol`.
"""
makechart(a::ChebyshevSpine; tol=1e-10, sheet=1) =
    Chart(Affine(a.centre, complex(a.scale)), a; domain=read_domain(a, tol), germ_domain=nothing,
          profile=ErrorProfile(a.profile; tol), provenance=(; maker=Spine()), sheet)
function makechart(m::Spine, eq::ODE{2}, ends::Tuple{Germ,Germ};
                   tol=1e-10, germ_tol=tol/100)
    a, b = ends
    a.sheet == b.sheet || throw(ArgumentError("Use boundary values on the same sheet."))
    e = (_absmax(a.error), _absmax(b.error))
    s = spine(eq, [a.z,b.z], first(a.state), first(b.state); m.options..., tol, boundary_error=e)
    return makechart(m, eq, only(s.panels); tol, germ_tol, sheet=a.sheet, germ=ends)
end
function germ_at(eq::ODE{2}, c::Chart{<:Affine,<:ChebyshevSpine}, z; sheet=c.sheet)
    e = error_at(c, z) * _spine_factor(c.approximant)
    return Germ(z, state(eq, c, z); error=e, sheet)
end

function glue!(A::Atlas, s::SpineSolution; sheet=1, check=true)
    tol, germ_tol = A.scale * A.tol, A.scale * A.germ_tol
    for p in s.panels
        glue!(A, makechart(Spine(), A.problem, p; tol, germ_tol, sheet); check)
    end
    return A
end

# Adjoining panels share an endpoint even when neither centre lies in
# the other ellipse. Use it as the overlap witness.
function _witness(a::Chart{<:Affine,<:ChebyshevSpine}, b::Chart{<:Affine,<:ChebyshevSpine})
    for c in (a, b)
        p = c.approximant
        for z in (p.centre, p.centre - p.scale, p.centre + p.scale)
            z in a && z in b && return z
        end
    end
    return nothing
end
