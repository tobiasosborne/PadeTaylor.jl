# The tables of the real line and the first charts are kept on disk between sessions, and those of the solutions without parameters in the package image. A table is
# found by a key that holds the code it was made by, so a change of the code, of Julia or of a parameter never reads an old one.

# The code of both packages. This package is compiled again when either changes.
const _CODE = let h = hash(string(VERSION, pkgversion(Nemo)))
    for root in (pkgdir(PadeTaylor, "src"), @__DIR__), (dir, _, files) in walkdir(root), f in sort(files)
        endswith(f, ".jl") && (h = hash(read(joinpath(dir, f)), hash(f, h)))
    end
    string(h; base = 16, pad = 16)
end
const _SHIPPED = Dict{String, Vector{Float64}}()

"""
    store()

The folder with the tables and atlases of Painlevé transcendents that earlier sessions made, or `nothing`. It is in the first depot and may be deleted at any time.
Set the environment variable `PAINLEVE_STORE` to another folder, or to `off` to keep nothing.
"""
function store()
    s = get(ENV, "PAINLEVE_STORE", "")
    s == "off" && return nothing
    isempty(s) || return joinpath(s, _CODE)
    isempty(DEPOT_PATH) && return nothing
    return joinpath(first(DEPOT_PATH), "scratchspaces", "painleve", _CODE)
end
_file(key) = (s = store(); isnothing(s) ? nothing : joinpath(s, string(hash(key); base = 16, pad = 16)))

_pack!(out, ::NoTail) = push!(out, 0)
_pack!(out, t::LawTail) = append!(out, (1, t.lo, t.hi, t.limit))
_pack!(out, t::AlgebraicTail) = append!(out, (2, t.from, t.side, t.root, t.lead, t.step, t.error, length(t.c)), t.c)
_pack!(out, t::AiryTail) = append!(out, (3, t.from, t.k, t.error, length(t.a)), t.a, t.b)
const _PIECE_SIZE = sizeof(Piece{Float64}) ÷ 8
function _pack(l::RealLine{Float64}, ends)
    out = Float64[length(l.pieces)]
    _pack!(out, _plain_tail(l.left, ends.left))
    _pack!(out, _plain_tail(l.right, ends.right))
    append!(out, l.edges, reinterpret(Float64, l.pieces))
    return out
end
function _unpack(d::Vector{Float64}, u)
    i = 1
    next() = (i += 1; d[i - 1])
    many(n) = (i += n; d[(i - n):(i - 1)])
    function tail(e)
        kind = next()
        kind == 0 && return NoTail{Float64}()
        if kind == 1
            lo, hi, limit = many(3)
            e isa Tail && return e
            law = _once(() -> e(Float64).states) # made when it is asked for
            return LawTail{Float64}(lo, hi, x -> law()(x), limit)
        end
        if kind == 2
            from, side, root, lead, step, error, m = many(7)
            return AlgebraicTail{Float64}(from, side, root, lead, step, many(Int(m)), error)
        end
        from, k, error, m = many(4)
        return AiryTail{Float64}(from, k, many(Int(m)), many(Int(m)), error)
    end
    n = Int(next())
    left = tail(u.ends.left)
    right = tail(u.ends.right)
    return RealLine(many(n + 1), collect(reinterpret(Piece{Float64}, many(n * _PIECE_SIZE))), left, right)
end

# The first table of a solution: from the package, from the disk, or made now
function _stored_line(make, u::Transcendent{T}) where {T}
    (T === Float64 && !isempty(u.key)) || return make()
    d = _load(u.key) # first, since it may have grown
    isnothing(d) && (d = get(_SHIPPED, u.key, nothing))
    isnothing(d) || return _unpack(d, u)
    l = make()
    isempty(l) || _save(u.key, _pack(l, u.ends))
    return l
end
_store_line(u::Transcendent) = nothing
# Waves that were found on the way are found again.
_plain_tail(t, e) = t isa LawTail && isnothing(e) ? NoTail{Float64}() : t
_store_line(u::Transcendent{Float64}) = (isempty(u.key) || (_save(u.key, _pack(u.line, u.ends)); _store_atlas(u)); nothing)

# An atlas is kept as Serialization writes it: 20 to 200 kB, against the seconds in which its first charts are made. That names functions of the
# package by number, so its key holds the build as well. What cannot be written, such as the numbers of Nemo, is made again.
const _SHIPPED_ATLASES = Dict{String, Vector{UInt8}}()
_atlas_key(u::Transcendent{T}) where {T} = string("atlas|", T, "|", u.key)
_built(key) = string(key, "|", Base.module_build_id(@__MODULE__))
# Serialization writes a pointer as null without a word, and the polynomials of Nemo hold some. This one refuses.
mutable struct StrictSerializer{I <: IO} <: Serialization.AbstractSerializer
    io::I
    counter::Int
    table::IdDict{Any, Any}
    pending_refs::Vector{Int}
    known_object_data::Dict{UInt64, Any}
    version::Int
end
StrictSerializer(io) = StrictSerializer(io, 0, IdDict{Any, Any}(), Int[], Dict{UInt64, Any}(), Int(Serialization.ser_version))
Serialization.serialize(::StrictSerializer, ::Ptr) = throw(ArgumentError("A pointer cannot be kept."))
function _written(A::Atlas)
    io = IOBuffer()
    s = StrictSerializer(io)
    try
        Serialization.writeheader(s)
        Serialization.serialize(s, A)
    catch e
        e isa Union{ArgumentError, ErrorException} || rethrow()
        return UInt8[]
    end
    return take!(io)
end
function _stored_atlas(make, u::Transcendent)
    isempty(u.key) && return make()::Atlas
    key = _atlas_key(u)
    d = _load(_built(key), UInt8)
    isnothing(d) && (d = get(_SHIPPED_ATLASES, key, nothing))
    if !isnothing(d)
        try
            return deserialize(IOBuffer(d))::Atlas
        catch
        end
    end
    A = make()::Atlas
    _store_atlas(u, A)
    return A
end
function _store_atlas(u::Transcendent, A = @atomic u.atlas)
    (isempty(u.key) || isnothing(A) || length(A) > 1000 || isnothing(store())) && return
    d = _written(A)
    isempty(d) || _save(_built(_atlas_key(u)), d)
    return
end

function _load(key, ::Type{E} = Float64) where {E}
    f = _file(key)
    (isnothing(f) || !isfile(f)) && return nothing
    try
        return open(f) do io
            read(io, UInt64) == hash(key) || return nothing
            check, n = read(io, UInt64), read(io, Int64)
            filesize(io) == 24 + sizeof(E) * n || return nothing
            d = read!(io, Vector{E}(undef, n))
            return hash(d) == check ? d : nothing
        end
    catch e
        e isa Union{Base.IOError, SystemError, EOFError} || rethrow()
        return nothing
    end
end
# A session may end while it writes, and others may read, so the file appears at once as a whole. A full or read-only disk is no error.
function _save(key, d)
    f = _file(key)
    isnothing(f) && return
    try
        mkpath(dirname(f))
        part, io = mktemp(dirname(f))
        write(io, hash(key), hash(d), Int64(length(d)), d)
        close(io)
        mv(part, f; force = true)
    catch e
        e isa Union{Base.IOError, SystemError, ArgumentError} || rethrow()
    end
    return
end
