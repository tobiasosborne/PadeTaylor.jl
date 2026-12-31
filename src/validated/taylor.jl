# Picard and Cauchy on the companion system. A tape has one semantics:
# constants and the arithmetic graph recorded when the problem was constructed.
abstract type ValidatedApproximation <: Approximant end

"""
    validated_taylor(problem, centre, state; order=40, radius=nothing, T=BigFloat)

A Taylor chart with ball coefficients and a bound for the omitted terms.
Requires a traced equation. With an explicit positive radius, either certify
that radius or throw. With no radius, halve from one until a proof succeeds.
`enclosure(a, z)` encloses the value and `enclose_state(a, z)` the entire state
(in physical derivatives). `tail_bound(a, ρ, i)` bounds the omitted terms of
state entry `i` on the closed disc of **relative** radius `0 ≤ ρ < 1`.

For each exact seed Y in the input balls, take a closed complex polydisc
around Y with component radii bᵢ. Bound the companion field on this tube over
|z-c| ≤ R by Mᵢ. All operations on the recorded tape must be holomorphic on
it. If R Mᵢ < bᵢ in every component, every Picard iterate starting at Y
stays inside. The field has a finite Lipschitz constant L on this compact
convex tube. Successive differences are bounded by M Lⁿ |z-c|ⁿ⁺¹/(n+1)!,
by integration along radii. Thus the iterates converge uniformly to the
unique analytic solution in the disc. Cauchy's estimate for its derivative
gives |aᵢₖ| ≤ R Mᵢ/k in the parameter (z-c)/R, for k ≥ 1. Sum the geometric
majorant starting with the first omitted coefficient.
"""
function validated_taylor(eq::Problem, centre::Number, state;
                          order::Integer=40, radius=nothing, T::Type{<:Endpoint}=BigFloat)
    eq.rhs isa Traced || throw(ArgumentError("A validated Taylor chart requires a traced right-hand side."))
    state isa TaylorState && throw(ArgumentError("Supply the state in physical derivatives."))
    B = ComplexBall{T}
    c, y = B(centre), Tuple(B.(entries(state)))
    # Bound the weights before the tape can form an overflowing machine product.
    d = PadeTaylor.order(eq)
    n = enough(order, d)
    prod(big(k) for k in n-d+1:n) <= typemax(Int) ||
        throw(ArgumentError("The rising factorial does not fit in the tape's integer weights."))
    ws = JetWorkspace(eq, B, n)
    w = ws.buffers
    length(y) == max(Tuple(shape(eq.rhs.tape))...) || throw(DimensionMismatch("Wrong number of state components."))
    R = isnothing(radius) ? one(T) : T(radius)
    R > 0 && isfinite(R) || throw(ArgumentError("Use a positive finite radius."))
    for _ in 1:(isnothing(radius) ? 96 : 1)
        M = try
            _picard_box!(w, Listed(eq.rhs.tape), c, y, R)
        catch err
            err isa Union{DomainError, SingularGerm, DivideError, NotRepresentable} || rethrow()
            nothing
        end
        if M !== nothing
            series = jet!(ws, c, y, Ball(R))
            a = _state_polynomials(series, Ball(R), d)
            return TaylorEnclosure(centre, R, a, M, eq isa System)
        end
        R /= 2
        R > 0 || break
    end
    throw(KernelFailure("Cannot certify a Picard box. Use a smaller radius, a narrower germ or more precision."))
end

struct TaylorEnclosure{Z,T,N} <: ValidatedApproximation
    centre::Z
    radius::T
    series::NTuple{N, Series{ComplexBall{T}}}
    fieldbounds::NTuple{N, T}
    system::Bool
end
_state_polynomials(a::SVector, R, d) = Tuple(map(copy, a))
function _state_polynomials(a::Series, R, d)
    out = [copy(a)]
    for j in 2:d
        push!(out, derivative(out[end]) / R)
    end
    return Tuple(out)
end

function _picard_box!(w, tape, c, y, R)
    # Trial widths need not be rounded in any particular direction. Only
    # the final comparison with the outward-rounded norm is a certificate.
    b = map(x -> max(one(R), absbound(x)) * min(R, one(R)) / 8, y)
    p = JetPoint(inflate(c, R), one(Ball{typeof(R)}), 0)
    for _ in 1:15
        box = map(inflate, y, b)
        set_lead!(w, shape(tape), box, false, p)
        balance!(w, tape, p)
        # Ball rows use no binary rescaling. At order zero the output nodes
        # are exactly the range extension of the field on the input box.
        f = map(i -> w.table[1,i], outputs(tape))
        F = lowest(shape(tape)) == 1 ? Tuple(f) : (Base.tail(box)..., only(f))
        M = map(absbound, F)
        needed = map(m -> directed(*, m, R, true), M)
        all(map(<, needed, b)) && return M
        b = map((old, x) -> max(old, x * 1.125), b, needed)
        all(isfinite, b) || break
    end
    return nothing
end

function tail_bound(a::TaylorEnclosure{Z,T}, ρ::Real, i::Integer=1) where {Z,T}
    x = Ball{T}(ρ)
    0 <= x.lo && x.hi < 1 || throw(DomainError(ρ, "Taylor bound requires a relative radius below 1"))
    k = length(a.series[i])
    return (Ball(a.radius) * Ball(a.fieldbounds[i]) * x^k / (k * (1 - x))).hi
end
function _taylor_value(a::TaylorEnclosure, t, ρ, i)
    return inflate(a.series[i](t), tail_bound(a, ρ, i))
end
function _relative(a::TaylorEnclosure{Z,T}, z) where {Z,T}
    t = (ComplexBall{T}(z) - ComplexBall{T}(a.centre)) / Ball(a.radius)
    return t, absbound(t)
end
function enclose_state(a::TaylorEnclosure, z)
    t, ρ = _relative(a, z)
    return ntuple(i -> _taylor_value(a, t, ρ, i), length(a.series))
end
function enclosure(a::TaylorEnclosure, z)
    a.system && return SVector(enclose_state(a, z))
    t, ρ = _relative(a, z)
    return _taylor_value(a, t, ρ, 1)
end
singularities(::TaylorEnclosure) = Feature[]
radius(a::TaylorEnclosure) = a.radius
order(a::TaylorEnclosure) = order(first(a.series))
