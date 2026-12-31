# What a cover test needs from each target: its corners, the crossings of its
# boundary with a circle, and the probes of the gain query. These are the fields
# `marks`, `ends` and `probes` of `Target` in lean/PadeTaylor/Geometry/Target.lean.

"Targets without interior: circles need not be crossed with each other."
isthin(::Domain) = false
isthin(::Union{Point, Segment}) = true

# --- Corners -----------------------------------------------------------------
# `corner(kernel, target, i)` gives a frame and a point in it.

ncorners(::Point) = 1
ncorners(::Segment) = 2
ncorners(::Box) = 4
ncorners(::ClosedDisc) = 1
ncorners(::Annulus) = 1
ncorners(s::Sector) = s.inner === nothing ? 3 : 4
ncorners(::Stadium) = 4
ncorners(::BernsteinEllipse) = 2

at_origin(k, z, d) = (f = frame(k, z, sizeof_domain(d)); (f, origin(f)))

corner(k, p::Point, ::Int) = at_origin(k, p.z, p)
corner(k, s::Segment, i::Int) = at_origin(k, i == 1 ? s.a : s.b, s)
function corner(k, b::Box, i::Int)
    z = complex(i == 1 || i == 4 ? b.x0 : b.x1, i <= 2 ? b.y0 : b.y1)
    return at_origin(k, z, b)
end
function corner(k, d::Union{ClosedDisc, Annulus}, ::Int)
    f = frame(k, d.center, sizeof_domain(d))
    return f, basepoint(f, square_in(f, sizeof_domain(d)))
end
function corner(k, s::Sector, i::Int)
    f = frame(k, s.apex, s.outer)
    r = i <= 2 ? s.outer : s.inner
    r === nothing && return f, pad_origin(f)
    return f, onray(f, square_in(f, r), direction(f, isodd(i) ? s.u : s.v))
end
function corner(k, s::Stadium, i::Int)
    f = frame(k, i <= 2 ? s.a : s.b, s.width)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    ux, uy = bx - ax, by - ay
    n = isodd(i) ? (-uy, ux) : (uy, -ux)
    return f, onray(f, square_in(f, s.width), n)
end
function corner(k, e::BernsteinEllipse, i::Int)
    f = frame(k, e.a, sizeof_domain(e))
    bx, by = place(f, e.b)
    ρ = constant(f, e.ρ)
    o = one_in(f)
    q = square(ρ) + o
    # (a + b)/2 ± (ρ + 1/ρ)/4 (b - a), over the denominator 4ρ
    w = twice(twice(ρ))
    c = i == 1 ? twice(ρ) + q : twice(ρ) - q
    x, y = c * bx, c * by
    return f, Lifted(x * w, y * w, w * w, square(x) + square(y))
end

"The point at squared distance `ρ` from the origin in the direction `u`."
function onray(f, ρ, u)
    U = square(u[1]) + square(u[2])
    d = ρ * U
    z = zero_in(f)
    return Lifted(surd(z, u[1], d), surd(z, u[2], d), pad(U, d), pad(d, d))
end
pad_origin(f) = (z = zero_in(f); o = one_in(f); Lifted(pad(z, z), pad(z, z), pad(o, z), pad(z, z)))

# --- Boundary pieces and circles ----------------------------------------------
# `crosspiece(f, ρ, target, m, σ)` is the crossing `σ` of the circle of squared
# radius `ρ` about the origin of `f` with piece `m` of the boundary: a status and
# a point. The status is about existence *and* lying on the piece; a circle that
# coincides with the circle carrying the piece has no crossing with it.

npieces(::Point) = 0
npieces(::Segment) = 1
npieces(::Box) = 4
npieces(::ClosedDisc) = 1
npieces(::Annulus) = 2
npieces(::Sector) = 4
npieces(::Stadium) = 4

@inline function onsegment(f, ρ, ax, ay, bx, by, σ::Int8, τ::Int8 = Int8(0), w2 = ρ)
    ux, uy = bx - ax, by - ay
    k = offset(ax * uy - ay * ux, τ, w2, square(ux) + square(uy))
    s, p = linecrossing(f, ρ, ux, uy, k, σ)
    s == YES || return s, p
    on = min(isnonneg(sgn(along(p, ax, ay, ux, uy))), isnonpos(sgn(along(p, bx, by, ux, uy))))
    return on, p
end

function crosspiece(f, ρ, s::Segment, ::Int, σ::Int8)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    return onsegment(f, ρ, ax, ay, bx, by, σ)
end

@inline function crosspiece(f, ρ, b::Box, m::Int, σ::Int8)
    lx, ly = place(f, complex(b.x0, b.y0))
    hx, hy = place(f, complex(b.x1, b.y1))
    # Sides parallel to the axes: the crossing is at a known coordinate.
    o = one_in(f)
    if isodd(m)
        k = m == 1 ? ly : hy
        s, p = axiscrossing(f, ρ, k, σ)
        s == YES || return s, p
        return min(isnonneg(sgn(p.x - p.w * lx)), isnonpos(sgn(p.x - p.w * hx))), p
    else
        k = m == 2 ? hx : lx
        s, q = axiscrossing(f, ρ, k, σ)
        p = Lifted(q.y, q.x, q.w, q.q)
        s == YES || return s, p
        return min(isnonneg(sgn(p.y - p.w * ly)), isnonpos(sgn(p.y - p.w * hy))), p
    end
end

"Crossing of the circle with the line `y = k`: `linecrossing` for `u = 1`."
@inline function axiscrossing(f, ρ, k, σ::Int8)
    Δ = ρ - square(k)
    s = sgn(Δ)
    status = s < 0 ? NO : s == UNKNOWN ? MAYBE : (s == 0 && σ < 0) ? NO : YES
    status == YES || (Δ = zero(Δ))
    o = one_in(f)
    return status, Lifted(surd(zero_in(f), σ > 0 ? o : -o, Δ), pad(k, Δ), pad(o, Δ), pad(ρ, Δ))
end

crosspiece(f, ρ, d::ClosedDisc, ::Int, σ::Int8) = crossing(f, ρ, d.center, d.radius, σ)
crosspiece(f, ρ, a::Annulus, m::Int, σ::Int8) =
    crossing(f, ρ, a.center, m == 1 ? a.outer : a.inner, σ)

function crosspiece(f, ρ, s::Sector, m::Int, σ::Int8)
    ax, ay = place(f, s.apex)
    if m <= 2
        u = direction(f, m == 1 ? s.u : s.v)
        st, p = linecrossing(f, ρ, u[1], u[2], ax * u[2] - ay * u[1], σ)
        st == YES || return st, p
        ahead = isnonneg(sgn(along(p, ax, ay, u[1], u[2])))
        far = isnonpos(side(f, p, s.apex, s.outer))
        near = s.inner === nothing ? YES : isnonneg(side(f, p, s.apex, s.inner))
        return min(ahead, far, near), p
    end
    r = m == 3 ? s.outer : s.inner
    r === nothing && return NO, crossing(f, ρ, s.apex, s.outer, σ)[2]
    st, p = crossing(f, ρ, s.apex, r, σ)
    st == YES || return st, p
    return incone(p, ax, ay, direction(f, s.u), direction(f, s.v), s.reflex), p
end

function crosspiece(f, ρ, s::Stadium, m::Int, σ::Int8)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    if m <= 2
        return onsegment(f, ρ, ax, ay, bx, by, σ, m == 1 ? Int8(1) : Int8(-1), square_in(f, s.width))
    end
    ux, uy = bx - ax, by - ay
    st, p = crossing(f, ρ, m == 3 ? s.a : s.b, s.width, σ)
    st == YES || return st, p
    half = m == 3 ? isnonpos(sgn(along(p, ax, ay, ux, uy))) : isnonneg(sgn(along(p, bx, by, ux, uy)))
    return half, p
end

# --- Probes of the gain query --------------------------------------------------
# `probe(kernel, target, m, disc)`: a frame, a status and a point of piece `m`
# such that every component of `piece ∩ disc` contains it or a corner. For
# segments the foot of the perpendicular, for arcs the nearest point of the
# circle (Lean: `reaches_segment_inter_ball`, `reaches_arc_inter_ball`).

function footprobe(f, ax, ay, bx, by, τ::Int8, w2)
    ux, uy = bx - ax, by - ay
    U = square(ux) + square(uy)
    k = offset(ax * uy - ay * ux, τ, w2, U)
    p = Lifted(k * uy, -(k * ux), same(k, U), square(k))
    on = min(isnonneg(sgn(along(p, ax, ay, ux, uy))), isnonpos(sgn(along(p, bx, by, ux, uy))))
    return on, p
end
same(::Approx, U::Approx) = U
same(::Exact64, U::Exact64) = U
same(k::Surd{Exact64}, U::Exact64) = embed(U, k)

nprobes(d::Domain) = npieces(d)

function probe(k, s::Segment, ::Int, d::Disc)
    f = frame(k, d.center, d.radius)
    st, p = footprobe(f, place(f, s.a)..., place(f, s.b)..., Int8(0), one_in(f))
    return f, st, p
end
function probe(k, b::Box, m::Int, d::Disc)
    f = frame(k, d.center, d.radius)
    lx, ly = place(f, complex(b.x0, b.y0))
    hx, hy = place(f, complex(b.x1, b.y1))
    a, c = isodd(m) ? (m == 1 ? ((lx, ly), (hx, ly)) : ((lx, hy), (hx, hy))) :
        (m == 2 ? ((hx, ly), (hx, hy)) : ((lx, ly), (lx, hy)))
    st, p = footprobe(f, a..., c..., Int8(0), one_in(f))
    return f, st, p
end
function probe(k, c::Union{ClosedDisc, Annulus}, m::Int, d::Disc)
    r = c isa ClosedDisc || m == 1 ? sizeof_domain(c) : c.inner
    f = frame(k, c.center, r)
    return f, YES, nearest(f, square_in(f, r), d.center)
end
function probe(k, s::Sector, m::Int, d::Disc)
    if m <= 2
        f = frame(k, d.center, d.radius)
        ax, ay = place(f, s.apex)
        ux, uy = direction(f, m == 1 ? s.u : s.v)
        c = ax * uy - ay * ux
        U = square(ux) + square(uy)
        p = Lifted(c * uy, -(c * ux), U, square(c))
        ahead = isnonneg(sgn(along(p, ax, ay, ux, uy)))
        far = isnonpos(side(f, p, s.apex, s.outer))
        near = s.inner === nothing ? YES : isnonneg(side(f, p, s.apex, s.inner))
        return f, min(ahead, far, near), p
    end
    r = m == 3 ? s.outer : s.inner
    f = frame(k, s.apex, s.outer)
    r === nothing && return f, NO, basepoint(f, square_in(f, s.outer))
    p = nearest(f, square_in(f, r), d.center)
    z = zero_in(f)
    return f, incone(p, z, z, direction(f, s.u), direction(f, s.v), s.reflex), p
end
function probe(k, s::Stadium, m::Int, d::Disc)
    if m <= 2
        f = frame(k, d.center, d.radius)
        st, p = footprobe(
            f, place(f, s.a)..., place(f, s.b)..., m == 1 ? Int8(1) : Int8(-1), square_in(f, s.width)
        )
        return f, st, p
    end
    e = m == 3 ? s.a : s.b
    f = frame(k, e, s.width)
    p = nearest(f, square_in(f, s.width), d.center)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    ux, uy = bx - ax, by - ay
    half = m == 3 ? isnonpos(sgn(along(p, ax, ay, ux, uy))) : isnonneg(sgn(along(p, bx, by, ux, uy)))
    return f, half, p
end

nprobes(::BernsteinEllipse) = 1
npieces(::BernsteinEllipse) = 1

"""
A point of the open disc on the boundary of the ellipse, if the two meet. The
candidates are rational parameters between neighbouring crossings, so one of
them is in the disc unless the boundary misses it.
"""
function probe(k, e::BernsteinEllipse, ::Int, d::Disc)
    fe = frame(Exact(), d.center, d.radius)
    ρ = square_in(fe, d.radius)
    x, y, w = boundarycurve(fe, e)
    q = circlequartic(x, y, w, ρ)
    f = frame(k, d.center, d.radius)
    for s in between(realroots(q))
        evalpoly_exact(q, s) < 0 || continue
        X, Y, W = evalpoly_exact(x, s), evalpoly_exact(y, s), evalpoly_exact(w, s)
        return f, YES, liftin(f, X / W, Y / W)
    end
    return f, NO, liftin(f, one(Exact64), one(Exact64))
end
liftin(::Frame{T, Nothing}, x::Exact64, y::Exact64) where {T} = Lifted(x, y, one(x), x^2 + y^2)
function liftin(f::Frame, x::Exact64, y::Exact64)
    s = exact(f.scale)
    X, Y = x * s, y * s
    return Lifted(toapprox(X), toapprox(Y), Approx(1.0), toapprox(X^2 + Y^2))
end

"One rational number in each gap between the roots, and one beyond each end."
function between(rs::Vector{RealRoot})
    isempty(rs) && return [zero(Exact64)]
    out = [rs[1].lo - 1]
    for i in 1:(length(rs) - 1)
        push!(out, (rs[i].hi + rs[i + 1].lo) / 2)
    end
    push!(out, rs[end].hi + 1)
    return out
end
