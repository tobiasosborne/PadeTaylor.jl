export PuncturedPlane, SheetWord, sheetword, winding, lasso, LogCoordinate

"""
    SheetWord([letters])

A reduced word in the cuts of a [`PuncturedPlane`](@ref). Positive letters
cross a cut counterclockwise. Products follow paths from left to right.
Two words may still represent the same **germ**, e.g. two turns around a
square root. The glue graph tests germs, not equality of words.
"""
struct SheetWord
    letters::Vector{Int}
    function SheetWord(letters = ())
        out = Int[]
        for i in letters
            i isa Integer && !iszero(i) && typemin(Int) < i <= typemax(Int) ||
                throw(ArgumentError("Cut letters must be nonzero signed indices."))
            if !isempty(out) && last(out) == -Int(i)
                pop!(out)
            else
                push!(out, i)
            end
        end
        return new(out)
    end
end
Base.:(==)(a::SheetWord, b::SheetWord) = a.letters == b.letters
Base.hash(w::SheetWord, h::UInt) = hash(w.letters, hash(:SheetWord, h))
Base.:*(a::SheetWord, b::SheetWord) = SheetWord(vcat(a.letters, b.letters))
Base.inv(w::SheetWord) = SheetWord(-reverse(w.letters))
Base.one(::Type{SheetWord}) = SheetWord()
Base.one(::SheetWord) = SheetWord()
Base.isone(w::SheetWord) = isempty(w.letters)
Base.show(io::IO, w::SheetWord) = print(io, "SheetWord(", w.letters, ")")

"The winding number of a closed path about puncture `i` (the abelianisation)."
winding(w::SheetWord, i::Integer) = count(==(i), w.letters) - count(==(-i), w.letters)

"""
    PuncturedPlane(points; direction=nothing)

The plane with distinct finite `points` deleted. The parallel half-lines
from the punctures in the chosen direction must be disjoint. By default
try downwards, then directions of integer slope until this holds.
"""
struct PuncturedPlane{T}
    punctures::Vector{Complex{T}}
    direction::Complex{Exact64}
    # Exact signs also handle a path running along a cut or through a puncture.
    points::Vector{Complex{Exact64}}
    heights::Vector{Exact64}
end
function PuncturedPlane(points; direction = nothing)
    pts = collect(points)
    T = isempty(pts) ? Float64 : promote_type(map(z -> typeof(real(z)), pts)...)
    all(isfinite, pts) || throw(ArgumentError("Punctures must be finite."))
    ps = Complex{T}.(pts)
    q = exact.(ps)
    allunique(q) || throw(ArgumentError("Punctures must be distinct."))
    if !isnothing(direction)
        isfinite(direction) && !iszero(direction) || throw(ArgumentError("Invalid cut direction."))
    end
    # Each pair forbids at most one slope.
    for j in 0:(length(ps)^2)
        d = isnothing(direction) ? exact(complex(j, -1)) : exact(complex(direction))
        h = [imag(p * conj(d)) for p in q]
        allunique(h) && return PuncturedPlane{T}(ps, d, q, h)
        isnothing(direction) || throw(ArgumentError("The chosen cuts overlap."))
    end
    error("Could not separate the cuts.")
end

_path_vertices(p::Polyline) = p.vertices
_path_vertices(p) = p

function _crossings(B::PuncturedPlane, a, b)
    d = B.direction
    u, v = imag(a * conj(d)), imag(b * conj(d))
    ids = Int[]
    for i in eachindex(B.points)
        h = B.heights[i]
        min(u, v) <= h <= max(u, v) || continue
        p = B.points[i]
        det = imag(conj(a - p) * (b - p))
        if iszero(det) && real(conj(a - p) * (b - p)) <= 0
            throw(DomainError(B.punctures[i], "The path meets a puncture."))
        end
        # The half-open convention counts a vertex on a cut exactly once
        # when the path crosses, and gives cancelling letters when it turns.
        if (u <= h < v && det > 0) || (v <= h < u && det < 0)
            push!(ids, i)
        end
    end
    sort!(ids; by = i -> B.heights[i], rev = v < u)
    return v < u ? -ids : ids
end

"""
    sheetword(base, path)

The homotopy class, relative to the endpoints, of a polygonal path
(vector of vertices or `Polyline`). Crossing order and orientation use the
exact values of the input numbers. Meeting a puncture throws `DomainError`.
"""
function sheetword(B::PuncturedPlane, path)
    zs = _path_vertices(path)
    isempty(zs) && throw(ArgumentError("Supply the starting vertex."))
    all(isfinite, zs) || throw(ArgumentError("Path vertices must be finite."))
    a = exact(complex(first(zs)))
    a in B.points && throw(DomainError(first(zs), "The path starts at a puncture."))
    ids = Int[]
    for z in Iterators.drop(zs, 1)
        b = exact(complex(z))
        append!(ids, _crossings(B, a, b))
        a = b
    end
    return SheetWord(ids)
end
sheetword(points, path) = sheetword(PuncturedPlane(points), path)

"""
    lasso(basepoint, puncture; radius=abs(basepoint-puncture), turns=1, n=24)

Based polygon about `puncture` with `n` sides per turn. Follow a straight
stem out and back when a radius is supplied. Choose it small enough to
exclude the other punctures and check that the stem misses them.
"""
function lasso(basepoint::Number, puncture::Number; radius = nothing, turns::Integer = 1, n::Integer = 24)
    z, a = promote(float(complex(basepoint)), float(complex(puncture)))
    z != a && isfinite(z) && isfinite(a) || throw(ArgumentError("Use a regular, finite base point."))
    n >= 3 || throw(ArgumentError("Use at least three sides per turn."))
    turns == 0 && return [z]
    T = typeof(real(z))
    r = isnothing(radius) ? abs(z - a) : T(radius)
    isfinite(r) && r > 0 || throw(ArgumentError("The loop radius must be positive and finite."))
    w = isnothing(radius) ? z : a + (z - a) * (r / abs(z - a))
    path = [z]
    w == z || push!(path, w)
    for _ in 1:abs(turns)
        for k in 1:(n - 1)
            push!(path, a + (w - a) * cispi(T(2 * sign(turns) * k) / n))
        end
        push!(path, w)
    end
    w == z || push!(path, z)
    return path
end

"""
    LogCoordinate(a=0, branch=0)

Local parameter `ζ = log(z-a) + 2πim*branch` on a slit plane.
The inverse projects the unwrapped coordinate by `z = a + exp(ζ)`.
"""
struct LogCoordinate{Z <: Number} <: Coordinate
    a::Z
    branch::Int
    function LogCoordinate(a::Number = 0, branch::Integer = 0)
        isfinite(a) || throw(InvalidDomain("Use a finite logarithmic branch point."))
        return new{typeof(a)}(a, branch)
    end
end
function to_local(c::LogCoordinate, z::Number)
    z == c.a && throw(CoordinateSingularity(c, z))
    t = log(complex(z - c.a))
    return t + complex(0, 2 * oftype(real(t), π) * c.branch)
end
from_local(c::LogCoordinate, t::Number) = c.a + exp(t)
function local_derivative(c::LogCoordinate, z::Number)
    z == c.a && throw(CoordinateSingularity(c, z))
    return inv(z - c.a)
end
