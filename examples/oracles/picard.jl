# Picard's solutions of Painlevé VI with (α, β, γ, δ) = (0, 0, 0, 1/2): u = (℘(w) - e₂)/(e₁ - e₂) at w = a + bτ, where ℘ has the
# periods 1 and τ and z = λ(τ). From Arb's ℘ in ball arithmetic. Nothing here knows the engine or the equation.
module PicardOracle
import Nemo

struct Picard
    a::Complex{BigFloat}
    b::Complex{BigFloat}
end
function balls(p::Picard, τ, bits)
    C = Nemo.AcbField(bits)
    acb(z) = C(Nemo.ArbField(bits)(BigFloat(real(z))), Nemo.ArbField(bits)(BigFloat(imag(z))))
    t, w = acb(τ), acb(p.a) + acb(p.b) * acb(τ)
    ℘(x) = Nemo.weierstrass_p(x, t)
    return ℘(w), ℘(C(1) / 2), ℘(t / 2)
end
number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
"The same function of τ′ = γ⁻¹(τ) for γ = [p q; r s] in Γ(2), since ℘(w/(rτ′ + s)) = (rτ′ + s)² ℘(w) with the other periods."
carried(p::Picard, γ) = Picard(p.b * γ[1, 2] + p.a * γ[2, 2], p.b * γ[1, 1] + p.a * γ[2, 1])
"`(P, Q)` with `u = P/Q`, finite next to a pole as well."
function pair(p::Picard, τ; bits=precision(BigFloat) + 64)
    P, e1, e2 = balls(p, τ, bits)
    return number(P - e2), number(e1 - e2)
end
value(p::Picard, τ; kw...) = ((x, y) = pair(p, τ; kw...); x / y)
"`(u, du/dτ)`, the derivative from central differences in twice the precision."
function state(p::Picard, τ)
    n = precision(BigFloat)
    return setprecision(BigFloat, 4n) do
        h = big(2.0)^(-n)
        u(x) = value(p, big(τ) + x)
        (u(0), (8 * (u(h) - u(-h)) - (u(2h) - u(-2h))) / 12h)
    end
end
"The double poles in a box: `a + bτ` is a period `m + nτ` there."
function poles(p::Picard, x0, x1, y0, y1)
    out = Complex{BigFloat}[]
    N = ceil(Int, 2 * (1 + abs(p.a) + abs(p.b) + abs(imag(p.b)) * max(abs(x0), abs(x1), y1) * max(1, abs(x0), abs(x1)) / y0))
    for n in -N:N, m in range_of(p, n, x0, x1, y1)
        τ = (m - p.a) / (p.b - n)
        x0 <= real(τ) <= x1 && y0 <= imag(τ) <= y1 && push!(out, τ)
    end
    return out
end
# m = a + (b - n)τ is an integer, and τ is in the box
function range_of(p, n, x0, x1, y1)
    c = p.b - n
    corners = [real(p.a + c * complex(x, y)) for x in (x0, x1) for y in (0, y1)]
    return floor(Int, minimum(corners)):ceil(Int, maximum(corners))
end
end
