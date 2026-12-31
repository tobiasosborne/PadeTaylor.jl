# One digest of everything the package says about 400 configurations in three number types. It must not depend
# on the number of threads, the version of Julia, or a task that keeps changing the precision of BigFloat.
#
#     scripts/cap julia --project=. -t8 research/evidence/c4/review/determinism.jl [noise]
using PadeTaylor, Random
using PadeTaylor: Root, isexactdistance
const Q = Rational{BigInt}
mutable struct L
    s::UInt64
end
u!(l::L) = (l.s = l.s * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Float64(l.s >> 11) * 2.0^-53)
i!(l, a, b) = a + floor(Int, u!(l) * (b - a + 1))
function cfg(k, ::Type{F}) where {F}
    l = L(UInt64(k) * 0x9e3779b97f4a7c15); for _ in 1:5
        u!(l)
    end
    c() = F(i!(l, -12, 12) // 4); z() = complex(c(), c()); r() = F(i!(l, 1, 9) // 4)
    a = z(); m = mod1(k, 8); b = z(); while b == a
        b = z()
    end
    T = m == 1 ? Box(real(a), real(a) + r(), imag(a), imag(a) + r()) : m == 2 ? ClosedDisc(a, r()) : m == 3 ? Segment(a, b) : m == 4 ? Stadium(a, b, r() / 2) :
        m == 5 ? (q = r(); Annulus(a, q, q + r())) : m == 6 ? BernsteinEllipse(a, b, 1 + r()) : m == 7 ? (v = r(); Sector(a, F(0), r(), complex(F(1), v), complex(-v, F(1)))) : Polyline([a, b, z()])
    ds = [Disc(z(), r()) for _ in 1:i!(l, 1, 10)]
    return T, ds, [z() + z() / 8 for _ in 1:6]
end
full(x::BigFloat) = string(PadeTaylor.exact(x)); full(x) = repr(x)
function say(k)
    io = IOBuffer()
    for F in (Float64, BigFloat, Q)
        T, ds, zs = cfg(k, F); V = UnionDomain(Domain{F}[T]); a = coverage(V, ds); ix = DiscIndex(ds)
        print(io, a isa Covered); a isa Covered||for r in a.arcs
            print(io, r.disc, r.from.vertex, r.to.vertex, r.full); F === Float64&&print(io, r.from.value, r.to.value)
        end
        for z in zs
            print(io, tryowner(ix, z), containing(ix, z), z in T); F === Float64&&!(T isa Union{Segment, Polyline})&&print(io, depth(T, z))
        end
        c = Cover(V, ds[1:(end - 1)]); print(io, extends(c, ds[end]), [touching(ix, d) for d in ds])
    end
    return foldl((h, x) -> (h ⊻ x) * 0x00000100000001b3, take!(io); init = 0xcbf29ce484222325)
end
fnv(v) = foldl((h, x) -> (h ⊻ x) * 0x00000100000001b3, v; init = 0xcbf29ce484222325)
function main(n, noise)
    cfgs = nothing; out = zeros(UInt64, n); stop = Threads.Atomic{Bool}(false)
    data = [cfg(k, Float64) for k in 1:3]
    t = noise ? Threads.@spawn(
            while !stop[]
                setprecision(() -> (big(1) / 3; yield()), BigFloat, rand((8, 30, 60, 1000)))
        end
        ) : nothing
    if noise
        Threads.@threads :dynamic for k in 1:n
            out[k] = say(k)
        end
    else
        Threads.@threads for k in 1:n
            out[k] = say(k)
        end
    end
    stop[] = true; noise&&wait(t)
    return out
end
o = main(400, "noise" in ARGS); println(VERSION, " threads ", Threads.nthreads(), " ", ARGS, " digest ", string(fnv(o), base = 16))
