# Families of targets and discs for the tests and for `research/evidence/c4`:
# generic ones, and ones made to be hard. All data are exact rationals unless said
# otherwise, and all randomness comes from an explicit generator.

module Families

# Runs once: optimizing takes longer than it saves.
Base.Experimental.@compiler_options optimize = 0

using PadeTaylor, Random
using PadeTaylor: Root

const Q = Rational{BigInt}
const RootDisc = Disc{Q, Root{Q}}

q(x) = Q(x)
q(z::Complex) = complex(Q(real(z)), Q(imag(z)))
"The disc with squared radius `s`, in the one type used for all exact tests."
disc(c::Number, s::Real) = Disc(complex(q(c)), Root(q(s)))
discs(cs, s) = RootDisc[disc(c, s) for c in cs]

"The same target in a type that hides its kind, to compile the cover test once."
veiled(T::Domain{S}) where {S} = UnionDomain(Domain{S}[T])

# --- Exact copies and similar copies --------------------------------------------------

exactly(r::Root) = Root(q(r.square))
exactly(r::Real) = Root(q(r)^2)
exactly(d::Disc) = Disc(q(d.center), exactly(d.radius))
exactly(d::ClosedDisc) = ClosedDisc(q(d.center), exactly(d.radius))
exactly(d::Point) = Point(q(d.z))
exactly(d::Segment) = Segment(q(d.a), q(d.b))
exactly(d::Box) = Box(q(d.x0), q(d.x1), q(d.y0), q(d.y1))
exactly(d::Stadium) = Stadium(q(d.a), q(d.b), exactly(d.width))
exactly(d::Annulus) = Annulus(q(d.center), exactly(d.inner), exactly(d.outer))
exactly(d::Sector) =
    Sector(q(d.apex), d.inner === nothing ? q(0) : exactly(d.inner), exactly(d.outer), q(d.u), q(d.v))
exactly(d::BernsteinEllipse) = BernsteinEllipse(q(d.a), q(d.b), q(d.ρ))
exactly(d::Polyline) = Polyline(q.(d.vertices))
exactly(d::UnionDomain) = UnionDomain([exactly(p) for p in d.parts])

"""
The image of a disc or domain under `z ↦ λz + μ`. For a box, `λ` must be real and
positive. Lengths are multiplied by `|λ|`, in the form that is exact for them.
"""
image(r::Root, λ) = Root(r.square * abs2(λ))
image(r::Real, λ::Real) = r * λ
image(r::AbstractFloat, λ::Complex) = r * abs(λ)
image(d::Disc, λ, μ) = Disc(λ * d.center + μ, image(d.radius, λ))
image(d::ClosedDisc, λ, μ) = ClosedDisc(λ * d.center + μ, image(d.radius, λ))
image(d::Point, λ, μ) = Point(λ * d.z + μ)
image(d::Segment, λ, μ) = Segment(λ * d.a + μ, λ * d.b + μ)
image(d::Box, λ, μ) = Box(λ * complex(d.x0, d.y0) + μ, λ * complex(d.x1, d.y1) + μ)
image(d::Stadium, λ, μ) = Stadium(λ * d.a + μ, λ * d.b + μ, image(d.width, λ))
image(d::Annulus, λ, μ) = Annulus(λ * d.center + μ, image(d.inner, λ), image(d.outer, λ))
image(d::Sector, λ, μ) = Sector(
    λ * d.apex + μ, d.inner === nothing ? zero(real(d.apex)) : image(d.inner, λ), image(d.outer, λ), λ * d.u, λ * d.v
)
image(d::BernsteinEllipse, λ, μ) = BernsteinEllipse(λ * d.a + μ, λ * d.b + μ, d.ρ)
image(d::Polyline, λ, μ) = Polyline([λ * z + μ for z in d.vertices])
image(d::UnionDomain, λ, μ) = UnionDomain([image(p, λ, μ) for p in d.parts])

# --- Small integers: nearly every configuration has tangencies and triple points ----------

latticepoint(rng, n) = complex(q(rand(rng, -n:n)), q(rand(rng, -n:n)))

"A target of kind `k`, 1 to 9, with small integer data."
function latticetarget(rng, k)
    a, b = latticepoint(rng, 4), latticepoint(rng, 4)
    while a == b
        b = latticepoint(rng, 4)
    end
    len() = Root(q(rand(rng, 1:9)))
    k == 1 && return Box(real(a) - rand(rng, 1:3), real(a) + rand(rng, 1:2), imag(a) - 1, imag(a) + rand(rng, 1:3))
    k == 2 && return ClosedDisc(a, len())
    k == 3 && return Segment(a, b)
    k == 4 && return Stadium(a, b, len())
    k == 5 && return Annulus(a, Root(q(rand(rng, 1:3))), Root(q(rand(rng, 4:9))))
    k == 6 && return BernsteinEllipse(a, b, q(rand(rng, 4:9) // 3))
    k == 8 && return Polyline([latticepoint(rng, 3) for _ in 1:4])
    k == 9 && return neighbourhood(Polyline([a, b, latticepoint(rng, 3)]), len())
    u, v = latticepoint(rng, 2), latticepoint(rng, 2)
    while real(conj(u) * v) >= 0 && imag(conj(u) * v) == 0 # parallel or zero
        u, v = latticepoint(rng, 2), latticepoint(rng, 2)
    end
    inner = rand(rng, Bool) ? q(0) : Root(q(rand(rng, 1:3)))
    return Sector(a, inner, Root(q(rand(rng, 4:12))), u, v)
end

function lattice(rng, k = rand(rng, 1:9))
    n = rand(rng, 0:14)
    return latticetarget(rng, k),
        RootDisc[disc(latticepoint(rng, 5), rand(rng, 1:14) // rand(rng, 1:2)) for _ in 1:n]
end

# --- Generic Float64 data ------------------------------------------------------------------

gauss(rng) = complex(randn(rng), randn(rng))

function floattarget(rng, k)
    a, b, w = gauss(rng), gauss(rng), 0.1 + rand(rng)
    k == 1 && return Box(real(a), real(a) + w, imag(a), imag(a) + 0.1 + rand(rng))
    k == 2 && return ClosedDisc(a, w)
    k == 3 && return Segment(a, b)
    k == 4 && return Stadium(a, b, w / 2)
    k == 5 && return Annulus(a, w, w + 0.1 + rand(rng))
    k == 6 && return BernsteinEllipse(a, b, 1.05 + rand(rng))
    k == 7 && return Sector(a, rand(rng, Bool) ? 0.0 : w / 2, w, gauss(rng), gauss(rng))
    k == 8 && return Polyline([gauss(rng) for _ in 1:4])
    return neighbourhood(Polyline([a, b, gauss(rng)]), w / 4)
end

"A generic target and discs of `spread` octaves of radii; about half of them are covers."
function generic(rng, k = rand(rng, 1:9); spread = 2)
    T = floattarget(rng, k)
    b = boundingbox(T)
    size = max(b.x1 - b.x0, b.y1 - b.y0)
    n = rand(rng, 4:40)
    r() = size * (0.5 + rand(rng)) / sqrt(n) * 2.0^(spread * (rand(rng) - 0.65))
    at() = complex(b.x0 + (b.x1 - b.x0) * rand(rng), b.y0 + (b.y1 - b.y0) * rand(rng))
    return T, [Disc(at(), r()) for _ in 1:n]
end

# --- Hard cases ------------------------------------------------------------------------------

"""
Discs of squared radius `s` on the triangular lattice with base 1 and height `h`, enough of
them for `Box(0, m, 0, m)`. The holes close exactly when `s > circumradius(h)^2`.
"""
function triangular(m, h, s)
    rows = -1:(ceil(Int, m / h) + 1)
    return Box(q(0), q(m), q(0), q(m)),
        RootDisc[disc(complex(i + (isodd(j) ? 1 // 2 : 0 // 1), j * q(h)), s) for j in rows for i in -1:(m + 1)]
end
circumradius(h) = (1 // 4 + q(h)^2) / 2q(h)

"Convergents of √3/2 from 2(2 + √3)ᵏ: from below (`k` even) and above (`k` odd)."
function halfroot3(k)
    a, b = big(1), big(1) # p² - 3q² alternates in {-2, 1}
    for _ in 1:k
        a, b = a + 3b, a + b
        g = gcd(a, b)
        a, b = a ÷ g, b ÷ g
    end
    return a // 2b
end

"""
Three discs around 0 whose circles pass at distance `ε` from it: they leave a hole of area about
`6ε²` for `ε > 0`, the point 0 for `ε = 0`, and nothing for `ε < 0`. The target is a small
disc.
"""
pinhole(ε) = (ClosedDisc(q(0) + 0im, Root(q(1 // 100))), discs((1 + 0im, (-3 + 4im) // 5, (-3 - 4im) // 5), (1 - q(ε))^2))

"Rational points on the unit circle."
function unitpoint(rng, n = 30)
    t = rand(rng, -n:n) // rand(rng, 1:n)
    z = complex(1 - t^2, 2t) / (1 + t^2)
    return q(rand(rng, Bool) ? z : -z)
end

"""
Many circles through nearly one point: `n` unit discs around points of the unit circle, so
that all circles pass through 0, with centres moved by up to `10^(-e)`.
"""
function nearlyconcurrent(rng, e)
    δ() = rand(rng, 0:2) == 0 ? q(0) : q(rand(rng, -9:9)) // big(10)^e
    cs = [unitpoint(rng) + complex(δ(), δ()) for _ in 1:rand(rng, 3:6)]
    return ClosedDisc(q(0) + 0im, Root(q(1 // 10_000))), discs(cs, 1)
end

"""
A target and a point `p` inside one of its boundary pieces, with the unit normal `n` there.
Every kind of piece occurs: arcs, seen from either side, and segments.
"""
function piece(rng, k)
    n, t = unitpoint(rng), unitpoint(rng)
    i = complex(q(0), q(1))
    o = q(0) + 0im
    s = q(rand(rng, 1:9) // 3)
    # Directions on both sides of `n`, the opening more or less than half a turn.
    u, v = n * unitpoint(rng), n
    while !(imag(conj(u) * n) > 0)
        u = n * unitpoint(rng)
    end
    while !(imag(conj(n) * v) > 0) || iszero(imag(conj(u) * v)) && real(conj(u) * v) > 0
        v = n * unitpoint(rng)
    end
    k == 1 && return Sector(o, q(0), q(1), u, v), n, n                         # outer arc
    k == 2 && return Sector(o, q(1), q(1) + s, u, v), n, n                     # inner arc
    k == 3 && return Sector(o, q(0), 2s, n, v), s * n, -i * n                  # edges
    k == 4 && return Sector(o, q(0), 2s, u, n), s * n, i * n
    k == 5 && return Stadium(o, -s * n, q(1)), n, n                            # cap
    k == 6 && return Stadium(-s * n, s * n, q(1)), i * n, i * n                # side
    k == 7 && return ClosedDisc(o, q(1)), n, n
    k == 8 && return Annulus(o, q(1), q(1) + s), n, n
    k == 9 && return Segment(-s * n, s * n), o, i * n
    k == 10 && return Box(-s, s, q(0), s), o, -i
    k == 11 && return Box(q(0), s, -s, s), o, -one(i)
    # The vertices of an ellipse with foci ±e: half axes (ρ ± 1/ρ)|e|/2.
    ρ = 1 + s
    e = n * 2ρ / (ρ^2 + 1)
    k == 12 && return BernsteinEllipse(-e, e, ρ), n, n
    e = i * n * 2ρ / (ρ^2 - 1)
    return BernsteinEllipse(-e, e, ρ), n, n
end

"""
Discs whose circles touch a boundary piece at one point `p`, from inside or outside, or go
through `p`, and around it others that leave little else open. Some radii are off by a little.
"""
function touching(rng, k = rand(rng, 1:13))
    T, p, n = piece(rng, k)
    λ, μ = k in (10, 11) ? q(rand(rng, 1:9) // 7) + 0im : rand(rng, 1:9) // 7 * unitpoint(rng), latticepoint(rng, 9) // 7
    # Centres on the normal give circles that touch; the others go through `p`.
    directions = [rand(rng, (n, -n)); [rand(rng, 1:4) == 1 ? rand(rng, (n, -n)) : unitpoint(rng) for _ in 1:rand(rng, 0:5)]]
    ds = map(directions) do w
        r = q(rand(rng, (1 // 3, 1, 3, 50)))
        off = rand(rng, 1:6) == 1 ? rand(rng, (-1, 1)) // big(10)^rand(rng, (9, 20, 40)) : 0 // big(1)
        disc(p + r * w, r^2 * (1 + off))
    end
    S = image(exactly(T), k in (10, 11) ? real(λ) : λ, μ)
    return S, RootDisc[image(d, λ, μ) for d in ds]
end

"One hard case of random kind."
function hard(rng)
    k = rand(rng, 1:5)
    k > 3 && return touching(rng)
    k == 1 && return nearlyconcurrent(rng, rand(rng, (1, 6, 12, 20)))
    k == 2 && return pinhole(q(rand(rng, -5:5)) // big(10)^rand(rng, (3, 11, 25)))
    h = halfroot3(rand(rng, 1:30))
    s = rand(rng, (q(1 // 3), circumradius(h)^2, circumradius(h)^2 * (1 - 1 // big(10)^12), circumradius(h)^2 * (1 + 1 // big(10)^12)))
    return triangular(rand(rng, 1:2), h, s)
end

end # module
