"""
    Problem{N, D}

What makes a function a solution: `N` components of order `D`. The subtypes are
[`ODE`](@ref), [`System`](@ref) and [`TaylorData`](@ref).

```jldoctest
julia> ODE((z, u) -> u; order = 1) isa Problem
true
```
"""
abstract type Problem{N, D} end

"""
    Opaque(f)

Marks a right-hand side that is not to be traced. Its jets come from Newton's
iteration on whole series: `f` is called about `log2(n)` times per jet with
numbers that carry a truncated series. `f` may branch on values. The branch that
holds at the germ is followed, and a germ that sits exactly on the boundary
between two branches throws [`UndecidedBranch`](@ref). A loop that stops when a
value has converged has not converged in the higher coefficients: give it a fixed
number of steps, enough for the order of the jet.

```jldoctest
julia> eq = ODE(Opaque((z, u) -> real(u) > 0 ? u : -u); order = 1)
ODE of order 1: opaque right-hand side

julia> jet(eq, 0.0, 1.0, 1.0, 2)[2] ≈ 1 / 2
true
```
"""
struct Opaque{F}
    f::F
end

"A right-hand side together with its tape."
struct Traced{F, P <: Tape}
    f::F
    tape::P
end

"""
    ODE(f; order)

The scalar equation `u⁽ᵈ⁾ = f(z, u, u′, …, u⁽ᵈ⁻¹⁾)` of the given order `d`.

`f` is an ordinary function. It is called with recording arguments when the
equation is built, and never again except to check the recording. It may use
`+ - * /`, powers with integer, rational, real or variable exponents, `inv
sqrt exp log sin cos sincos tan sinh cosh tanh atan asin` and compositions of
these (`exp2 exp10 expm1 log2 log10 log1p sec csc cot sech csch coth acos`).

- Constants are kept exact and rounded once, to the precision of the jet. Write
  `u / 3`, not `(1/3) * u`, if that matters.
- Common subexpressions are computed once.
- A branch on a value, or a function that is not analytic (`abs`, `conj`,
  `real`, …), throws [`UntraceableRHS`](@ref). See [`Opaque`](@ref).
- Captured variables are read when the equation is built. If they change while
  `f` runs, or if `f` treats number types differently, the disagreement throws
  [`InconsistentRHS`](@ref).

```jldoctest
julia> painleve1 = ODE((z, u, du) -> 6u^2 + z; order = 2)
ODE of order 2: u″ = z + 6*u^2

julia> jet(painleve1, 0 // 1, (0 // 1, 1 // 1), 1 // 1, 4)
t + (1//6)t³ + (1//2)t⁴ + O(t⁵)
```
"""
struct ODE{D, R} <: Problem{1, D}
    rhs::R
end
ODE(f; order::Integer) = ODE(f, Val(Int(order)))
function ODE(f, ::Val{D}) where {D}
    D >= 1 || throw(ArgumentError("The order must be at least 1, got $D."))
    rhs = f isa Opaque ? f : Traced(f, trace(ODE, f, Val(1), Val(D)))
    return ODE{D, typeof(rhs)}(rhs)
end

"""
    System(f, N)

The first-order system `u⃗′ = f(z, u⃗)` with `N` components. `f` receives an
`SVector` and returns a vector or tuple of `N` numbers. Everything said about
the right-hand side of an [`ODE`](@ref) applies.

```jldoctest
julia> rotation = System((z, u) -> (u[2], -u[1]), 2)
System of 2 equations: u₁′ = u₂, u₂′ = -u₁

julia> sine, cosine = jet(rotation, 0 // 1, (0 // 1, 1 // 1), 1 // 1, 3);

julia> sine
t - (1//6)t³ + O(t⁴)
```
"""
struct System{N, R} <: Problem{N, 1}
    rhs::R
end
System(f, N::Integer) = System(f, Val(Int(N)))
function System(f, ::Val{N}) where {N}
    N >= 1 || throw(ArgumentError("A system needs at least one component, got $N."))
    rhs = f isa Opaque ? f : Traced(f, trace(System, f, Val(N), Val(1)))
    return System{N, typeof(rhs)}(rhs)
end

"Call the right-hand side the way its author wrote it, returning a tuple."
evaluate_rhs(@nospecialize(problem::ODE), @nospecialize(f), z, u::Tuple) = (f(z, u...),)
evaluate_rhs(@nospecialize(problem::System), @nospecialize(f), z, u::NTuple{N, Any}) where {N} = results(System, f(z, SVector(u)), Val(N))

order(::Problem{N, D}) where {N, D} = D

function Base.show(io::IO, problem::Problem{N, D}) where {N, D}
    print(io, problem isa ODE ? "ODE of order $D: " : "System of $N equations: ")
    return problem.rhs isa Traced ? print(io, problem.rhs.tape) : print(io, "opaque right-hand side")
end
