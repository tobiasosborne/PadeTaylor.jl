# The Airy edge: q_E, the solution of q″ = xq + 2q³ with q ~ √(1 + e^E) Ai(x) at +∞. Its real poles are the zeros of
# det(I - (1 + e^E) K_s) for the Airy kernel K on (s, ∞).

"""
    airy_edge(E; kwargs...)

An atlas of `q″ = xq + 2q³` with `q ~ √(1 + exp(E)) Ai(x)` at `+∞`. Keywords as for [`pii_airy`](@ref).
"""
airy_edge(E::Real; T::Type = Float64, kwargs...) = pii_airy(sqrt(1 + exp(big(E))); T, kwargs...)

"""
    airy_edge_poles(E, count; T=BigFloat, kwargs...)

The first `count` real poles of `q_E` from the right, each with its stated error, from one atlas along the
real axis. In BigFloat use at least 320 bits: `setprecision(() -> airy_edge_poles(1, 100), BigFloat, 320)`.
"""
function airy_edge_poles(E::Real, count::Integer; T::Type = BigFloat, tasks = 1, kwargs...)
    A = airy_edge(E; T, kwargs...)
    from = left = real(center(first(A)))
    n = count + 1
    while true
        # The poles are as dense as √|x|/π
        left = min(left - 1, -T(cbrt((1.5 * Float64(π) * n)^2)))
        report = cover!(A, Segment(from, left); maxcharts = 10^6, tasks)
        iscovered(report) || error("The atlas of E = $E stopped before x = $left: $(report.reason).")
        ps = filter(p -> left < real(p.location) && abs(imag(p.location)) <= p.error, poles(A; tasks))
        length(ps) >= count && return sort!(ps; by = p -> -real(p.location))[1:count]
        n += count - length(ps) + 1
    end
end

"""
    airy_edge_curves(a, b, count; nodes, tol=1e-30, map=map, kwargs...) -> curves

The first `count` real poles of `q_E` as functions of `E` on `[a, b]`. `curves[j]` is a chart in `E`:
`curves[j](E)` is the position of pole `j`, `error_at(curves[j], E)` its stated error, and `E` may be complex
within `read_domain(curves[j])`.

There is one atlas for each Chebyshev node in `E`, and they are independent. `map` says how to run them: `pmap` of
Distributed, with one thread per worker, scales with the cores, while threads wait for each other's garbage in BigFloat.

The poles of one solution never meet, so a curve ends only where the solution loses its poles: at `1 + e^E = 1`
(`E = -∞`) or `q = 0` (`E = ±iπ, ±3iπ, …`). The curves are analytic in the strip `|Im E| < π`.
"""
function airy_edge_curves(a::Real, b::Real, count::Integer; nodes = nothing, tol = 1e-30, map = map, kwargs...)
    a, b = big(a), big(b)
    # The ellipse with foci a and b through ±iπ from their middle
    y = 2 * Float64(π) / Float64(b - a)
    n = something(nodes, ceil(Int, (2 - log(Float64(tol))) / asinh(y)) + 8)
    Es = chebyshev_nodes(a, b, n)
    bits = precision(BigFloat)
    found = map(E -> setprecision(() -> airy_edge_poles(E, count; kwargs...), BigFloat, bits), Es)
    return [begin
        s = ChebyshevSpine([real(f[j].location) for f in found], a, b; error = maximum(f -> f[j].error, found))
        makechart(s; tol = max(big(tol), 2errorprofile(s)(big(0.0))))
    end for j in 1:count]
end
