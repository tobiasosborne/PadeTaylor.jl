# A dynamic spatial index for discs of any mixture of sizes.
#
# A disc of radius `2^ℓ ≤ r < 2^(ℓ+1)` is stored in the cells it meets of the
# grid with spacing `2^(ℓ+1)`: at most three per direction. There is a grid for
# every exponent `ℓ` that occurs, and no other length anywhere. Cells live in one
# hash table. If a cell exists, so does the cell around it at every coarser level
# in use; hence "the finest cell around z" is found by a search over the
# levels, and each cell links to the nearest coarser cell that stores discs.
# A query reads the finest cell and follows these links: no level without discs
# near `z` is visited.

struct Record
    x::Float64
    y::Float64
    inv::Float64  # 1 / radius
    id::Int64
end

struct Slot # 32 bytes: two to a cache line
    ix::Float64
    iy::Float64
    level::Int32
    cell::Int32   # 0: free
    offset::Int32 # of the records
    len::Int32    # number of records; -1 - len if a coarser cell has records too
end
const FREE = Slot(0.0, 0.0, 0, 0, 0, 0)

struct Cell
    ix::Float64
    iy::Float64
    level::Int32
    slot::Int32
    offset::Int32
    len::Int32     # records are in increasing order of number
    cap::Int32
    up::Int32      # nearest coarser cell that stores records
    parent::Int32  # cell around it at the next coarser level in use
    child::Int32   # first child
    sibling::Int32 # next child of the parent
    next::Int32    # next cell of the same level
end
@inline function with(
        c::Cell; slot = c.slot, offset = c.offset, len = c.len, cap = c.cap, up = c.up,
        parent = c.parent, child = c.child, sibling = c.sibling, next = c.next
    )
    return Cell(c.ix, c.iy, c.level, slot, offset, len, cap, up, parent, child, sibling, next)
end

"A grid level in use: cells of side `2^(exponent + 1)`."
struct Level
    inv::Float64 # 1 / side
    exponent::Int32
    first::Int32 # head of the list of its cells
    count::Int32
end

"""
    DiscIndex(discs = Disc{Float64, Float64}[])
    DiscIndex{D}()

A dynamic index of open discs of type `D`. Discs are added with `push!`, removed
with `delete!`, and numbered in the order of insertion. Queries and updates can
be mixed freely.

* [`owner`](@ref)`(index, z)`: the disc in which `z` has the least depth.
* [`containing`](@ref)`(index, z)`: all discs that contain `z`.
* [`touching`](@ref)`(index, region)`: all discs whose closure may meet a disc or box.

An insertion touches at most nine cells. With `n` discs of `L` different binary
orders of magnitude, a point query costs `O(log L)` table look-ups plus the
discs stored in the cells around the point; `n` does not enter. Links between
cells are repaired at most `L` times per cell over the life of the index, so
insertion costs `O(L)` amortised.

The index has no length scale of its own: scaling all data by a power of two
gives bit-identical answers.

```jldoctest
julia> using PadeTaylor

julia> index = DiscIndex([Disc(0, 1), Disc(1.5, 1)]);

julia> push!(index, Disc(0.7, 1e-3));

julia> owner(index, 0.1), owner(index, 0.7), length(index)
(1, 3, 3)
```
"""
mutable struct DiscIndex{D <: Disc}
    discs::Vector{D}
    alive::BitVector
    slots::Vector{Slot}
    cells::Vector{Cell}
    levels::Vector{Level} # finest first
    records::Vector{Record}
    free::Vector{Vector{Int32}} # free blocks of 4·2^k records
    unit::Union{Nothing, Int} # exponent subtracted from all coordinates; unused for Float64
    function DiscIndex{D}(unit = nothing) where {D <: Disc}
        return new{D}(D[], BitVector(), fill(FREE, 64), Cell[], Level[], Record[], Vector{Int32}[], unit)
    end
end
DiscIndex() = DiscIndex{Disc{Float64, Float64}}()
function DiscIndex(discs::AbstractVector{D}) where {D <: Disc}
    index = DiscIndex{D}()
    foreach(d -> push!(index, d), discs)
    return index
end

Base.length(index::DiscIndex) = count(index.alive)
Base.getindex(index::DiscIndex, i::Integer) =
    index.alive[i] ? index.discs[i] : throw(KeyError(i))
Base.show(io::IO, index::DiscIndex) = print(
    io, "DiscIndex(", length(index), " discs, ", length(index.levels), " levels, ",
    length(index.cells), " cells)"
)

# --- Coordinates as Float64 ----------------------------------------------------
# For other number types the index works on rounded values, divided by a power of
# two taken from the first disc, with bounds rounded outwards. Only which discs
# are looked at depends on them.

coordinate(::DiscIndex{<:Disc{Float64}}, x::Float64) = x
coordinate(index::DiscIndex, x::Real) = inunits(x, something(index.unit, 0))
inunits(x::Real, unit::Int) = tofloat(exact(x) * exp2q(-unit))

function hull(index::DiscIndex{D}, d::Disc) where {D <: Disc}
    x, y = coordinate(index, real(d.center)), coordinate(index, imag(d.center))
    r = radiusvalue(index, d.radius)
    return (
        prevfloat(prevfloat(x - r)), nextfloat(nextfloat(x + r)),
        prevfloat(prevfloat(y - r)), nextfloat(nextfloat(y + r)),
    )
end
# Rounded up, so that the hull contains the disc.
radiusvalue(::DiscIndex{<:Disc{Float64}}, r::Float64) = r
radiusvalue(::DiscIndex{<:Disc{Float64}}, r::Root{Float64}) = nextfloat(sqrt(r.square))
radiusvalue(index::DiscIndex, r::Real) = nextfloat(coordinate(index, r), 2)
function radiusvalue(index::DiscIndex, r::Root)
    return nextfloat(sqrt(inunits(r.square, 2 * something(index.unit, 0))), 3)
end

# --- Hash table ----------------------------------------------------------------

# Two products side by side and one to mix them. The low bits of a small integer
# stored as a float are zero, so the level can be added there.
@inline function hashcell(ix::Float64, iy::Float64, level::Int32)
    a = (reinterpret(UInt64, ix) + (level % UInt64)) * 0x9e3779b97f4a7c15
    b = reinterpret(UInt64, iy) * 0xbf58476d1ce4e5b9
    h = ((a ⊻ (a >> 32)) + (b ⊻ (b >> 29))) * 0x94d049bb133111eb
    return h ⊻ (h >> 32)
end

# The exact floor, without a negative zero. The product with a power of two is exact unless it
# underflows. A negative number that underflows to zero is still in cell -1: a disc that touches a
# coordinate axis has such an edge, and all levels have to agree on which side of 0 it is.
@inline function cellof(x::Float64, inv::Float64)
    y = x * inv
    return floor(y) + 0.0 - ((y == 0) & (x < 0))
end

"""
Position of the cell's slot, or of the free slot where it belongs, and whether the
cell exists.

The table is a sequence of cache lines of two slots. Whether a cell exists is
unpredictable, so both slots are compared without a branch; the search moves to
the next line only if the first is full of other cells, which the low load of
the table makes rare.
"""
@inline function findslot(slots::Vector{Slot}, ix::Float64, iy::Float64, level::Int32)
    mask = length(slots) - 2
    i = (2 * hashcell(ix, iy, level) % Int) & mask
    while true
        s, t = @inbounds slots[i + 1], @inbounds slots[i + 2]
        # Bits can be compared: coordinates of cells are never NaN or -0.0.
        hit1 = (s.cell != 0) & (s.ix === ix) & (s.iy === iy) & (s.level === level)
        hit2 = (t.cell != 0) & (t.ix === ix) & (t.iy === iy) & (t.level === level)
        first = hit1 | (s.cell == 0)
        found = hit1 | hit2
        found | first | (t.cell == 0) && return ifelse(first, i + 1, i + 2), found
        i = (i + 2) & mask
    end
    return
end

function rehash!(index::DiscIndex)
    old = index.slots
    index.slots = fill(FREE, 2 * length(old))
    for s in old
        s.cell == 0 && continue
        i, _ = findslot(index.slots, s.ix, s.iy, s.level)
        index.slots[i] = s
        index.cells[s.cell] = with(index.cells[s.cell]; slot = Int32(i))
    end
    return
end

"Write a cell and the copy of its hot fields in the hash table."
function store!(index::DiscIndex, id::Integer, c::Cell)
    index.cells[id] = c
    index.slots[c.slot] = Slot(
        c.ix, c.iy, c.level, id, c.offset, c.up == 0 ? c.len : -Int32(1) - c.len
    )
    return
end

# A cell counts as storing records from its first record on, even if they are
# deleted later: links to it stay valid.
stores(c::Cell) = c.cap > 0

# --- Levels and cells ------------------------------------------------------------

"Exponents beyond this have no exact reciprocal among the normal floats."
const EXPONENT_LIMIT = 1000

function levelposition(index::DiscIndex, e::Int32)
    levels = index.levels
    p = 1
    while p <= length(levels) && levels[p].exponent < e
        p += 1
    end
    return p
end

@inline parentcell(ix::Float64, fine::Int32, coarse::Int32) =
    cellof(ix, ldexp(1.0, Int(fine) - Int(coarse)))

function addlevel!(index::DiscIndex, e::Int32)
    p = levelposition(index, e)
    if p <= length(index.levels) && index.levels[p].exponent == e
        return p
    end
    insert!(index.levels, p, Level(ldexp(1.0, -(Int(e) + 1)), e, 0, 0))
    p == 1 && return p
    # Put cells of the new level between the finer cells and their parents.
    finer, new = index.levels[p - 1], index.levels[p]
    if p < length(index.levels)
        c = index.levels[p + 1].first
        while c != 0
            cell = index.cells[c]
            index.cells[c] = with(cell; child = Int32(0))
            c = cell.next
        end
    end
    c = finer.first
    while c != 0
        cell = index.cells[c]
        parent = cell!(
            index, p, parentcell(cell.ix, finer.exponent, new.exponent),
            parentcell(cell.iy, finer.exponent, new.exponent)
        )
        cell = with(index.cells[c]; parent = Int32(parent), sibling = index.cells[parent].child)
        index.cells[c] = cell
        index.cells[parent] = with(index.cells[parent]; child = c)
        c = cell.next
    end
    return p
end

"The cell `(ix, iy)` of level number `p`, created with all cells around it if missing."
function cell!(index::DiscIndex, p::Int, ix::Float64, iy::Float64)
    level = index.levels[p]
    i, found = findslot(index.slots, ix, iy, level.exponent)
    found && return Int(index.slots[i].cell)
    parent, up = 0, Int32(0)
    if p < length(index.levels)
        coarse = index.levels[p + 1].exponent
        parent = cell!(
            index, p + 1, parentcell(ix, level.exponent, coarse),
            parentcell(iy, level.exponent, coarse)
        )
        up = stores(index.cells[parent]) ? Int32(parent) : index.cells[parent].up
    end
    4 * (length(index.cells) + 1) > length(index.slots) && rehash!(index)
    i, _ = findslot(index.slots, ix, iy, level.exponent)
    id = length(index.cells) + 1
    id < typemax(Int32) ÷ 4 || throw(InvalidDomain("The index is full. Split the problem."))
    level = index.levels[p]
    sibling = parent == 0 ? Int32(0) : index.cells[parent].child
    push!(index.cells, Cell(ix, iy, level.exponent, i, 0, 0, 0, up, parent, 0, sibling, level.first))
    store!(index, id, index.cells[id])
    parent == 0 || (index.cells[parent] = with(index.cells[parent]; child = Int32(id)))
    index.levels[p] = Level(level.inv, level.exponent, id, level.count + 1)
    return id
end

"Tell all cells inside `id`, down to the next ones that store records, that `id` does."
function relink!(index::DiscIndex, id::Int)
    c = index.cells[id].child
    while c != 0
        cell = with(index.cells[c]; up = Int32(id))
        store!(index, c, cell)
        stores(cell) || relink_through!(index, Int(c), id)
        c = cell.sibling
    end
    return
end
function relink_through!(index::DiscIndex, at::Int, id::Int)
    c = index.cells[at].child
    while c != 0
        cell = with(index.cells[c]; up = Int32(id))
        store!(index, c, cell)
        stores(cell) || relink_through!(index, Int(c), id)
        c = cell.sibling
    end
    return
end

function block!(index::DiscIndex, k::Int) # room for 4·2^k records
    while length(index.free) <= k
        push!(index.free, Int32[])
    end
    isempty(index.free[k + 1]) || return pop!(index.free[k + 1])
    offset = length(index.records)
    offset + (4 << k) < typemax(Int32) || throw(InvalidDomain("The index is full. Split the problem."))
    resize!(index.records, offset + (4 << k))
    return Int32(offset)
end

function addrecord!(index::DiscIndex, id::Int, rec::Record)
    c = index.cells[id]
    first = !stores(c)
    if c.len == c.cap
        k = first ? 0 : trailing_zeros(c.cap) - 1
        offset = block!(index, k)
        copyto!(index.records, offset + 1, index.records, c.offset + 1, c.len)
        first || push!(index.free[k], c.offset)
        c = with(c; offset, cap = Int32(4 << k))
    end
    index.records[c.offset + c.len + 1] = rec
    store!(index, id, with(c; len = c.len + Int32(1)))
    first && relink!(index, id)
    return
end

# The successor of an integer-valued float, also where integers are not dense.
@inline nextcell(x::Float64) = (y = x + 1.0; y == x ? nextfloat(x) : y)

"Apply `f` to the numbers of the cells that the hull of the disc meets."
function eachcell(f, index::DiscIndex, d::Disc, p::Int)
    x0, x1, y0, y1 = hull(index, d)
    inv = index.levels[p].inv
    ix1, iy1 = cellof(x1, inv), cellof(y1, inv)
    ix = cellof(x0, inv)
    while ix <= ix1
        iy = cellof(y0, inv)
        while iy <= iy1
            f(cell!(index, p, ix, iy))
            iy = nextcell(iy)
        end
        ix = nextcell(ix)
    end
    return
end

function levelexponent(index::DiscIndex, d::Disc)
    r = radiusvalue(index, d.radius)
    e = r > 0 && isfinite(r) ? exponent(r) : typemax(Int)
    ok = abs(e) <= EXPONENT_LIMIT
    c = max(abs(coordinate(index, real(d.center))), abs(coordinate(index, imag(d.center))))
    ok = ok && isfinite(c) && (iszero(c) || exponent(c) - e <= EXPONENT_LIMIT) && all(isfinite, hull(index, d))
    ok || throw(
        InvalidDomain("The radius of $d is out of the range of the index. Rescale the problem.")
    )
    return Int32(e)
end

"""
    push!(index, disc)

Add a disc. Its number is the count of all insertions so far.
"""
function Base.push!(index::DiscIndex{D}, disc::Disc) where {D <: Disc}
    d = convert(D, disc)
    index.unit === nothing && (index.unit = binexp(d.radius))
    e = levelexponent(index, d)
    push!(index.discs, d)
    push!(index.alive, true)
    rec = Record(
        coordinate(index, real(d.center)), coordinate(index, imag(d.center)),
        1 / radiusvalue(index, d.radius), length(index.discs)
    )
    eachcell(id -> addrecord!(index, id, rec), index, d, addlevel!(index, e))
    return index
end
Base.convert(::Type{D}, d::D) where {D <: Disc} = d
# A rounded disc is another disc, and might cover what the given one does not.
function Base.convert(::Type{Disc{T, R}}, d::Disc) where {T, R <: Radius{T}}
    if (R <: Root) == (d.radius isa Root)
        c, r = convert(Complex{T}, d.center), convert(R, d.radius)
        c == d.center && r == d.radius && return Disc(c, r)
    end
    throw(InvalidDomain("$d is not a Disc{$T, $R} without rounding. Convert it, or the others, yourself."))
end

"""
    delete!(index, i)

Remove disc number `i`. The numbers of the others stay.
"""
function Base.delete!(index::DiscIndex, i::Integer)
    checkbounds(Bool, index.alive, i) && index.alive[i] || throw(KeyError(i))
    d = index.discs[i]
    p = levelposition(index, levelexponent(index, d))
    eachcell(index, d, p) do id
        c = index.cells[id]
        for k in (c.offset + 1):(c.offset + c.len)
            index.records[k].id == i || continue
            # Close the gap: the order by number is what breaks ties.
            copyto!(index.records, k, index.records, k + 1, c.offset + c.len - k)
            store!(index, id, with(c; len = c.len - Int32(1)))
            break
        end
    end
    index.alive[i] = false
    return index
end

# --- Point queries ------------------------------------------------------------

"""
The slot of the finest cell around the point, or `FREE`.

A cell exists at every level from some level on, so this is a search in a
monotone sequence. It looks at four levels per round: their table look-ups do not
depend on each other and overlap in time, and the outcome is selected, not
branched on. With `L` levels there are at most `⌈log₅(L + 1)⌉` rounds.
"""
@inline function finest(index::DiscIndex, x::Float64, y::Float64)
    levels, slots = index.levels, index.slots
    n = length(levels)
    probe(p) = (l = @inbounds levels[p]; findslot(slots, cellof(x, l.inv), cellof(y, l.inv), l.exponent))
    if n <= 1
        n == 0 && return FREE
        i, found = @inline probe(1)
        return found ? (@inbounds slots[i]) : FREE
    end
    lo, hi, at = 0, n + 1, 0 # no cell at level `lo`; one at `hi`, in slot `at`, unless `hi > n`
    while hi - lo > 1
        w = hi - lo
        p1, p2 = lo + max(w ÷ 5, 1), lo + max(2w ÷ 5, 1)
        p3, p4 = lo + max(3w ÷ 5, 1), lo + max(4w ÷ 5, 1)
        i1, found1 = @inline probe(p1)
        i2, found2 = @inline probe(p2)
        i3, found3 = @inline probe(p3)
        i4, found4 = @inline probe(p4)
        hi = ifelse(found1, p1, ifelse(found2, p2, ifelse(found3, p3, ifelse(found4, p4, hi))))
        at = ifelse(found1, i1, ifelse(found2, i2, ifelse(found3, i3, ifelse(found4, i4, at))))
        lo = ifelse(!found4, p4, ifelse(!found3, p3, ifelse(!found2, p2, ifelse(!found1, p1, lo))))
    end
    return at == 0 ? FREE : @inbounds slots[at]
end

"""
Fold `acc = f(acc, record)` over all records stored around the point. A fold and
not a loop body that assigns to captured variables: those would be boxed.
"""
@inline function foldnear(f::F, acc, index::DiscIndex, x::Float64, y::Float64) where {F}
    s = finest(index, x, y)
    s.cell == 0 && return acc
    records, cells = index.records, index.cells
    linked = s.len < 0
    offset, len = s.offset, linked ? -Int32(1) - s.len : s.len
    up = linked ? (@inbounds cells[s.cell].up) : Int32(0)
    while true
        for k in (offset + 1):(offset + len)
            acc = f(acc, @inbounds records[k])
        end
        up == 0 && return acc
        c = @inbounds cells[up]
        offset, len, up = c.offset, c.len, c.up
    end
    return
end

# Depths squared of a point computed in Float64 are within a few units of
# rounding of the truth; beyond this margin around 1 the comparison is certain.
const DEPTH_MARGIN = 2.0^-48

@inline function depth2(r::Record, x::Float64, y::Float64)
    a, b = (x - r.x) * r.inv, (y - r.y) * r.inv
    return a * a + b * b
end

"""
    owner(index, z)

The number of the disc that owns `z`: among the discs that contain `z`, the one
of least depth `|z - c| / r`, and among equals the one inserted first. If no
disc contains `z`, `owner` throws [`NotCoveredError`](@ref); see [`tryowner`](@ref).

Whether a disc contains `z` is decided exactly, so a point of a covered target
always has an owner. Depths are compared as computed by a fixed sequence of operations
for Float64, and exactly for every other number type; neither depends on threads or on the
precision set for `BigFloat`. A point of another number type is first rounded to that of the index. Lean: `existsUnique_isOwner`, `depthOwner_eq_iff`, `ae_owner_locally_constant`,
`owner_mem_iff`.

```jldoctest
julia> using PadeTaylor

julia> index = DiscIndex([Disc(0, 1), Disc(1, 1)]);

julia> owner(index, 0.2), owner(index, 0.5), owner(index, 0.6)
(1, 1, 2)
```
"""
function owner(index::DiscIndex, z::Number)
    i = owner_or_zero(index, z)
    i == 0 && throw(NotCoveredError(z))
    return i
end

"""
    tryowner(index, z)

Like [`owner`](@ref), but `nothing` when no disc contains `z`.

```jldoctest
julia> using PadeTaylor

julia> tryowner(DiscIndex([Disc(0, 1)]), 5) === nothing
true
```
"""
function tryowner(index::DiscIndex, z::Number)
    i = owner_or_zero(index, z)
    return i == 0 ? nothing : i
end

@inline function owner_or_zero(index::DiscIndex{<:Disc{Float64}}, z::Number)
    w = convert(ComplexF64, z)
    return owner_float(index, real(w), imag(w))
end

# Least depth squared and its number over the records of one cell. They are in
# increasing order of number, so `<` alone keeps the first of equals. The number
# travels as the bits of a float: then one float comparison selects both, without
# a branch. Which record wins is a coin toss, and a branch would be mispredicted
# more than once per query.
@inline function leastdepth(records::Vector{Record}, offset::Int32, len::Int32, x::Float64, y::Float64)
    best, bits = Inf, 0.0
    for k in (offset + 1):(offset + len)
        r = @inbounds records[k]
        δ = depth2(r, x, y)
        better = δ < best
        best, bits = ifelse(better, δ, best), ifelse(better, reinterpret(Float64, r.id), bits)
    end
    return best, reinterpret(Int64, bits)
end

function owner_float(index::DiscIndex, x::Float64, y::Float64)
    s = finest(index, x, y)
    s.cell == 0 && return 0
    records, cells = index.records, index.cells
    linked = s.len < 0
    best, id = leastdepth(records, s.offset, linked ? -Int32(1) - s.len : s.len, x, y)
    up = linked ? (@inbounds cells[s.cell].up) : Int32(0)
    while up != 0
        c = @inbounds cells[up]
        δ, i = leastdepth(records, c.offset, c.len, x, y)
        better = (δ < best) | ((δ == best) & (i < id))
        best, id, up = ifelse(better, δ, best), ifelse(better, i, id), c.up
    end
    best < 1 - DEPTH_MARGIN && return id
    best > 1 + DEPTH_MARGIN && return 0
    return owner_at_edge(index, x, y)
end

# The point is on the edge of its best disc up to rounding: decide exactly.
@noinline function owner_at_edge(index::DiscIndex, x::Float64, y::Float64)
    _, id = foldnear((Inf, 0), index, x, y) do (best, id), r
        δ = depth2(r, x, y)
        better = δ < best || (δ == best && r.id < id)
        better && δ <= 1 + DEPTH_MARGIN && complex(x, y) in index.discs[r.id] || return best, id
        return δ, Int(r.id)
    end
    return id
end

function owner_or_zero(index::DiscIndex{<:Disc{T}}, z::Number) where {T}
    w = convert(Complex{T}, z)
    isfinite(w) || return 0
    e = exact(w)
    x, y = coordinate(index, real(w)), coordinate(index, imag(w))
    # Exact, because the arithmetic of `BigFloat` depends on a precision that is not in the data.
    _, id = foldnear((one(Exact64), 0), index, x, y) do (best, id), r
        d = index.discs[r.id]
        δ = abs2(e - exact(d.center)) / exactsquare(d.radius)
        better = δ < best || (δ == best && r.id < id)
        return better ? (δ, Int(r.id)) : (best, id)
    end
    return id
end
radius2(d) = d.radius isa Root ? d.radius.square : d.radius^2

"""
    containing(index, z)

The numbers of all discs that contain `z`, in increasing order. Exact.

```jldoctest
julia> using PadeTaylor

julia> containing(DiscIndex([Disc(0, 1), Disc(5, 1), Disc(1, 1)]), 0.5)
2-element Vector{Int64}:
 1
 3
```
"""
containing(index::DiscIndex, z::Number) = containing!(Int[], index, z)

"""
    containing!(out, index, z)

[`containing`](@ref), written over the vector `out`.

```jldoctest
julia> using PadeTaylor

julia> containing!(Int[], DiscIndex([Disc(0, 1)]), 0)
1-element Vector{Int64}:
 1
```
"""
function containing!(out::Vector{Int}, index::DiscIndex{<:Disc{T}}, z::Number) where {T}
    empty!(out)
    w = convert(Complex{T}, z)
    isfinite(w) || return out
    foldnear(nothing, index, coordinate(index, real(w)), coordinate(index, imag(w))) do _, r
        w in index.discs[r.id] && push!(out, r.id)
        return nothing
    end
    return inorder!(out)
end
# In place: the default algorithm for integers takes scratch memory.
inorder!(v::Vector{Int}) = length(v) <= 40 ? sort!(v; alg = InsertionSort) : sort!(v; alg = QuickSort)

# --- Range queries --------------------------------------------------------------

struct Rect
    x0::Float64
    x1::Float64
    y0::Float64
    y1::Float64
end

"""
    touching(index, disc)
    touching(index, box)

The numbers of the discs whose closure meets the closure of `region`, in
increasing order. The answer may contain discs that miss the region by a few
units of rounding of the coordinates in Float64, and never lacks one that meets it.

```jldoctest
julia> using PadeTaylor

julia> touching(DiscIndex([Disc(0, 1), Disc(5, 1), Disc(2, 1)]), Disc(0, 1))
2-element Vector{Int64}:
 1
 3
```
"""
touching(index::DiscIndex, region) = touching!(Int[], index, region)

"""
    touching!(out, index, region)

[`touching`](@ref), written over the vector `out`. Allocates nothing once `out` is large enough.

```jldoctest
julia> using PadeTaylor

julia> touching!(Int[], DiscIndex([Disc(0, 1)]), Box(1, 2, -1, 1))
1-element Vector{Int64}:
 1
```
"""
function touching!(out::Vector{Int}, index::DiscIndex, d::Disc)
    # Relative to the query disc: centres closer than 1 + r, up to rounding.
    x, y = coordinate(index, real(d.center)), coordinate(index, imag(d.center))
    inv = 1 / radiusvalue(index, d.radius)
    far = abs(x) + abs(y)
    return collect!(out, index, Rect(hull(index, d)...)) do r
        a, b = (r.x - x) * inv, (r.y - y) * inv
        s = 1.0 + inv / r.inv + blur(index, far + abs(r.x) + abs(r.y)) * inv
        !(a * a + b * b > s * s * (1.0 + 2.0^-45))
    end
end

# How far apart rounding the coordinates can move two centres whose coordinates add up to `size`.
@inline blur(::DiscIndex{<:Disc{Float64}}, size::Float64) = 0.0
@inline blur(::DiscIndex, size::Float64) = 2.0^-52 * size

function touching!(out::Vector{Int}, index::DiscIndex, b::Box)
    lo(x) = prevfloat(coordinate(index, x), 2)
    hi(x) = nextfloat(coordinate(index, x), 2)
    q = Rect(lo(b.x0), hi(b.x1), lo(b.y0), hi(b.y1))
    return collect!(out, index, q) do r
        ρ = 1 / r.inv
        a = max(q.x0 - r.x, r.x - q.x1, 0.0) * r.inv
        b = max(q.y0 - r.y, r.y - q.y1, 0.0) * r.inv
        !(a * a + b * b > 1.0 + 2.0^-45) && ρ > 0
    end
end

function collect!(test::F, out::Vector{Int}, index::DiscIndex, q::Rect) where {F}
    empty!(out)
    levels = index.levels
    isempty(levels) && return out
    # Start at the finest level whose cells are not smaller than the region.
    size = max(q.x1 - q.x0, q.y1 - q.y0)
    p = 1
    while p < length(levels) && size * levels[p].inv > 1
        p += 1
    end
    for m in p:length(levels)
        atlevel!(test, out, index, q, m, m == p)
    end
    # Each disc is stored in several cells.
    inorder!(out)
    unique!(out)
    return out
end

"Look at the cells of one level that meet the region and, if `deep`, at all inside them."
function atlevel!(test::F, out, index, q::Rect, m::Int, deep::Bool) where {F}
    l = index.levels[m]
    ix0, ix1 = cellof(q.x0, l.inv), cellof(q.x1, l.inv)
    iy0, iy1 = cellof(q.y0, l.inv), cellof(q.y1, l.inv)
    if (ix1 - ix0 + 1) * (iy1 - iy0 + 1) <= l.count
        ix = ix0
        while ix <= ix1
            iy = iy0
            while iy <= iy1
                i, found = findslot(index.slots, ix, iy, l.exponent)
                found && visit!(test, out, index, q, Int(index.slots[i].cell), m, deep)
                iy = nextcell(iy)
            end
            ix = nextcell(ix)
        end
    else
        c = l.first
        while c != 0
            visit!(test, out, index, q, Int(c), m, deep)
            c = index.cells[c].next
        end
    end
    return
end

function visit!(test::F, out, index, q::Rect, id::Int, m::Int, deep::Bool) where {F}
    l, c = index.levels[m], index.cells[id]
    ix0, iy0 = cellof(q.x0, l.inv), cellof(q.y0, l.inv)
    ix0 <= c.ix <= cellof(q.x1, l.inv) || return
    iy0 <= c.iy <= cellof(q.y1, l.inv) || return
    # A disc is stored in every cell its hull meets, and all of those inside the range are
    # visited. One that surely reaches over the left or lower edge is found there too.
    side = 1 / l.inv
    left, low = c.ix * side, c.iy * side
    notfirst, notlowest = c.ix > ix0, c.iy > iy0
    n = length(out)
    resize!(out, n + c.len)
    for k in (c.offset + 1):(c.offset + c.len)
        r = @inbounds index.records[k]
        again = (notfirst & ((r.x - left) * r.inv < 1 - 2.0^-40)) | (notlowest & ((r.y - low) * r.inv < 1 - 2.0^-40))
        @inbounds out[n + 1] = r.id
        n += test(r) & !again
    end
    resize!(out, n)
    deep || return
    child = c.child
    while child != 0
        visit!(test, out, index, q, Int(child), m - 1, true)
        child = index.cells[child].sibling
    end
    return
end
