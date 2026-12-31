# Exact crossings of a circle with a Bernstein ellipse.
#
# The boundary of the ellipse is a rational curve (Lean: `ellipse_param`), so
# its crossings with a circle are the real roots of a quartic with rational
# coefficients. The roots are isolated with a Sturm sequence. A point is then a
# triple of polynomials evaluated at a root, and the sign of a polynomial at a
# root is decided by a common factor (zero) or by shrinking the interval.

const Poly = Vector{Exact64} # coefficients, constant term first

function trimmed!(p::Poly)
    while !isempty(p) && iszero(p[end])
        pop!(p)
    end
    return p
end
degree(p::Poly) = length(p) - 1

function evalpoly_exact(p::Poly, x::Exact64)
    v = zero(Exact64)
    for i in length(p):-1:1
        v = v * x + p[i]
    end
    return v
end

function polymul(a::Poly, b::Poly)
    (isempty(a) || isempty(b)) && return Exact64[]
    c = zeros(Exact64, length(a) + length(b) - 1)
    for i in eachindex(a), j in eachindex(b)
        c[i + j - 1] += a[i] * b[j]
    end
    return trimmed!(c)
end
function polyadd(a::Poly, b::Poly, s::Int)
    n = max(length(a), length(b))
    return trimmed!([get(a, i, zero(Exact64)) + s * get(b, i, zero(Exact64)) for i in 1:n])
end
function polyrem(a::Poly, b::Poly)
    r = copy(a)
    while length(r) >= length(b)
        c = r[end] / b[end]
        k = length(r) - length(b)
        for i in eachindex(b)
            r[i + k] -= c * b[i]
        end
        r[end] = 0 # cancels by construction
        trimmed!(r)
    end
    return r
end
function polydiv(a::Poly, b::Poly) # exact division
    r = copy(a)
    q = zeros(Exact64, length(a) - length(b) + 1)
    while length(r) >= length(b)
        c = r[end] / b[end]
        k = length(r) - length(b)
        q[k + 1] = c
        for i in eachindex(b)
            r[i + k] -= c * b[i]
        end
        r[end] = 0
        trimmed!(r)
    end
    return q
end
monic(p::Poly) = p ./ p[end]
function polygcd(a::Poly, b::Poly)
    while !isempty(b)
        a, b = b, polyrem(a, b)
        isempty(b) || (b = monic(b))
    end
    return monic(a)
end
derivative_of(p::Poly) = Exact64[(i - 1) * p[i] for i in 2:length(p)]

function sturm(p::Poly)
    chain = [p, derivative_of(p)]
    while degree(chain[end]) > 0
        r = -polyrem(chain[end - 1], chain[end])
        isempty(r) && break
        push!(chain, r ./ abs(r[end]))
    end
    return chain
end
function variations(chain, x::Exact64)
    n, last = 0, 0
    for p in chain
        s = sign(evalpoly_exact(p, x))
        s == 0 && continue
        n += last != 0 && s != last
        last = Int(s)
    end
    return n
end

"""
A real root of the squarefree polynomial `poly`: the only one in `(lo, hi)`,
neither end being a root, or the rational number `lo == hi`.
"""
struct RealRoot
    poly::Poly
    lo::Exact64
    hi::Exact64
end

"The real roots of a nonzero polynomial, in increasing order, without multiplicity."
function realroots(p::Poly)
    p = trimmed!(copy(p))
    degree(p) <= 0 && return RealRoot[]
    q = polydiv(p, polygcd(p, derivative_of(p)))
    chain = sturm(q)
    bound = 1 + maximum(abs, monic(q)) # Cauchy's bound
    out = RealRoot[]
    isolate!(out, q, chain, -bound, bound, variations(chain, -bound), variations(chain, bound))
    return map(r -> refine(r, 60), out)
end

function isolate!(out, q, chain, lo, hi, vlo, vhi)
    n = vlo - vhi
    n == 0 && return
    if n == 1
        push!(out, RealRoot(q, lo, hi))
        return
    end
    mid = (lo + hi) / 2
    if iszero(evalpoly_exact(q, mid))
        # Step off the root on both sides, far enough to be clear of it only.
        δ = (hi - lo) / 4
        while variations(chain, mid - δ) - variations(chain, mid + δ) != 1 ||
                iszero(evalpoly_exact(q, mid - δ)) || iszero(evalpoly_exact(q, mid + δ))
            δ /= 2
        end
        isolate!(out, q, chain, lo, mid - δ, vlo, variations(chain, mid - δ))
        push!(out, RealRoot(q, mid, mid))
        isolate!(out, q, chain, mid + δ, hi, variations(chain, mid + δ), vhi)
        return
    end
    v = variations(chain, mid)
    isolate!(out, q, chain, lo, mid, vlo, v)
    isolate!(out, q, chain, mid, hi, v, vhi)
    return
end

function halve(r::RealRoot)
    mid = (r.lo + r.hi) / 2
    s = sign(evalpoly_exact(r.poly, mid))
    s == 0 && return RealRoot(r.poly, mid, mid)
    return s == sign(evalpoly_exact(r.poly, r.lo)) ? RealRoot(r.poly, mid, r.hi) :
        RealRoot(r.poly, r.lo, mid)
end

"""
Shrink the interval to `bits` relative bits. The interval is cut into `2^e` pieces, and a
straight line between its ends guesses the piece with the root. While the guesses are right
`e` doubles, and so does the number of digits at each step.
"""
function refine(r::RealRoot, bits::Int)
    # Relative precision is out of reach at zero, so a zero root is split off.
    if r.lo < 0 < r.hi && iszero(r.poly[1])
        return RealRoot(r.poly, zero(Exact64), zero(Exact64))
    end
    lo, hi, e = r.lo, r.hi, 2
    lo == hi && return r
    at(x) = evalpoly_exact(r.poly, x)
    below, above = at(lo), at(hi)
    while (hi - lo) * big(2)^bits > max(abs(lo), abs(hi))
        step = (hi - lo) / big(2)^e
        x = lo + step * fld(big(2)^e * below, below - above)
        y = x + step
        u, v = at(x), at(y)
        iszero(u) && return RealRoot(r.poly, x, x)
        iszero(v) && return RealRoot(r.poly, y, y)
        right, left = sign(u) == sign(below), sign(v) == sign(above)
        # Whatever the guess was worth, these two points are on known sides of the root.
        right && ((lo, below) = (x, u))
        left && ((hi, above) = (y, v))
        right || ((hi, above) = (x, u))
        left || ((lo, below) = (y, v))
        if right && left
            e *= 2
        else
            e = max(e ÷ 2, 1)
            m = halve(RealRoot(r.poly, lo, hi))
            m.lo == m.hi && return m
            m.lo == lo ? ((hi, above) = (m.hi, at(m.hi))) : ((lo, below) = (m.lo, at(m.lo)))
        end
    end
    return RealRoot(r.poly, lo, hi)
end

"The value at a real algebraic number of a polynomial."
struct AtRoot
    p::Poly
    root::RealRoot
end
Base.:+(a::AtRoot, b::AtRoot) = AtRoot(polyadd(a.p, b.p, 1), a.root)
Base.:-(a::AtRoot, b::AtRoot) = AtRoot(polyadd(a.p, b.p, -1), a.root)
Base.:-(a::AtRoot) = AtRoot(-a.p, a.root)
Base.:*(a::AtRoot, b::AtRoot) = AtRoot(polymul(a.p, b.p), a.root)
Base.:+(a::AtRoot, x::Exact64) = AtRoot(polyadd(a.p, trimmed!([x]), 1), a.root)
Base.:-(a::AtRoot, x::Exact64) = AtRoot(polyadd(a.p, trimmed!([x]), -1), a.root)
Base.:*(a::AtRoot, x::Exact64) = AtRoot(trimmed!(a.p .* x), a.root)
twice(a::AtRoot) = AtRoot(2 .* a.p, a.root)
Base.zero(a::AtRoot) = AtRoot(Exact64[], a.root)

function sgn(a::AtRoot)
    isempty(a.p) && return Int8(0)
    r = a.root
    r.lo == r.hi && return Int8(sign(evalpoly_exact(a.p, r.lo)))
    degree(a.p) == 0 && return Int8(sign(a.p[1]))
    # `poly` has a single root in the interval, so a common factor vanishes there
    # exactly when it changes sign.
    g = polygcd(r.poly, a.p)
    if degree(g) > 0 && sign(evalpoly_exact(g, r.lo)) != sign(evalpoly_exact(g, r.hi))
        return Int8(0)
    end
    while true
        s = signover(a.p, r.lo, r.hi)
        s == 0 || return s
        r.lo == r.hi && return Int8(sign(evalpoly_exact(a.p, r.lo)))
        r = halve(r)
    end
    return
end

"Bounds of `p` on `[lo, hi]`."
function boundsover(p::Poly, lo::Exact64, hi::Exact64)
    a = b = zero(Exact64)
    for i in length(p):-1:1
        c = (a * lo, a * hi, b * lo, b * hi)
        a, b = minimum(c) + p[i], maximum(c) + p[i]
    end
    return a, b
end
"Sign of `p` on all of `[lo, hi]`, or 0 if interval evaluation cannot tell."
function signover(p::Poly, lo::Exact64, hi::Exact64)
    a, b = boundsover(p, lo, hi)
    return a > 0 ? Int8(1) : b < 0 ? Int8(-1) : Int8(0)
end

enclose(a::AtRoot, bits::Int) = (r = refine(a.root, bits); outwards(boundsover(a.p, r.lo, r.hi)..., bits))
"The same point with the root narrowed down once for all coordinates."
function refined(p::Lifted{AtRoot}, bits::Int)
    r = refine(p.x.root, bits)
    again(a) = AtRoot(a.p, r)
    return Lifted(again(p.x), again(p.y), again(p.w), again(p.q))
end
refined(p::Lifted, bits::Int) = p

"The boundary of the ellipse in a frame, as polynomials in the parameter `s`."
function boundarycurve(f::Frame{T, Nothing}, e::BernsteinEllipse) where {T}
    ax, ay = place(f, e.a)
    bx, by = place(f, e.b)
    hx, hy = bx - ax, by - ay
    ρ = exact(e.ρ)
    P, M = ρ^2 + 1, ρ^2 - 1
    mx, my = 2ρ * (ax + bx), 2ρ * (ay + by)
    w = Exact64[4ρ, 0, 4ρ]
    x = Exact64[mx + P * hx, -2M * hy, mx - P * hx]
    y = Exact64[my + P * hy, 2M * hx, my - P * hy]
    return x, y, w
end

"""
`w² (|p|² - ρ)` along the boundary: its sign says which side of the circle the curve is on.
Lean: `circleQuartic`, up to a positive factor; it is not zero by `circleQuartic_ne_zero`.
"""
function circlequartic(x::Poly, y::Poly, w::Poly, ρ::Exact64)
    return polyadd(polyadd(polymul(x, x), polymul(y, y), 1), polymul(w, w) .* ρ, -1)
end

function curvepoint(x::Poly, y::Poly, w::Poly, ρ::Exact64, r::RealRoot)
    lift(p) = AtRoot(trimmed!(copy(p)), r)
    return Lifted(lift(x), lift(y), lift(w), lift(w .* ρ))
end
"The same point over `Approx`, scaled like the frame `g`."
function curvepoint(::Filtered, x::Poly, y::Poly, w::Poly, ρ, r::RealRoot, scale::Exact64)
    lo, hi = Float64(r.lo), Float64(r.hi)
    s = Approx((lo + hi) / 2, (abs(hi - lo) + 4 * HALF_ULP * max(abs(lo), abs(hi)) + TINY) * INFLATE)
    at(p, c) = (q = map(a -> toapprox(a * c), p); (q[3] * s + q[2]) * s + q[1])
    X, Y, W = at(x, scale), at(y, scale), at(w, one(Exact64))
    return Lifted(X, Y, W, W * ρ)
end
