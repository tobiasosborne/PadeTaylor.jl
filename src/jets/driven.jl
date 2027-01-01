# Equations whose coefficients are not elementary, but solve equations of their own.

"""
    Driven(f, g, drive, N)

A right-hand side `f(z, u, u′, …, w)` whose coefficients `w = (w₁, …, w_N)` are known functions of `z` that no formula in
elementary functions gives. They solve `w′ = g(z, w)`, and `drive(z)` computes them at a point, in the number type of `z`.

`ODE(Driven(f, g, drive, N); order)` is an ordinary equation for `u`. Its jets are those of the system for `(u, …, w)`, whose
`w` starts from `drive(z)` at every germ. So `w` is never continued and carries no error from one chart to the next.

```jldoctest
julia> eq = ODE(Driven((z, u, w) -> w[1] * u, (z, w) -> (w[2], -w[1]), z -> (cos(z), -sin(z)), 2); order = 1);

julia> jet(eq, 0.0, 1.0, 1.0, 4) ≈ Series([1, 1, 1/2, 0, -1/8]) # exp(sin(z))
true
```
"""
struct Driven{D, N, G, S <: System}
    drive::G
    system::S
end
struct DrivenBy{F, G, H}
    f::F
    g::G
    drive::H
    n::Int
end
Driven(f, g, drive, N::Integer) = DrivenBy(f, g, drive, Int(N))
function ODE(r::DrivenBy, ::Val{D}) where {D}
    N = r.n
    s = System(D + N) do z, y
        u, w = ntuple(i -> y[i], Val(D)), ntuple(i -> y[D + i], N)
        return (Base.tail(u)..., r.f(z, u..., w), r.g(z, w)...)
    end
    rhs = Driven{D, N, typeof(r.drive), typeof(s)}(r.drive, s)
    return ODE{D, typeof(rhs)}(rhs)
end
ODE(r::DrivenBy; order::Integer) = ODE(r, Val(Int(order)))

struct DrivenWorkspace{T, W <: JetWorkspace{T}, G} <: JetWorkspace{T}
    inner::W
    drive::G
end
function make_workspace(::Problem, rhs::Driven, ::Type{T}, n::Int) where {T}
    inner = make_workspace(rhs.system, rhs.system.rhs, T, n)
    return DrivenWorkspace{T, typeof(inner), typeof(rhs.drive)}(inner, rhs.drive)
end
function jet!(ws::DrivenWorkspace{T}, centre::Number, state, scale::Number) where {T}
    z = convert(T, centre)
    return first(jet!(ws.inner, z, (entries(state)..., ws.drive(z)...), scale))
end
