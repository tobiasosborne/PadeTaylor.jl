# The first cover would otherwise spend seconds in the compiler: there is a method
# for every kind of target, number type and stage of the predicates. This runs
# each once while the package is precompiled, so that their code is stored with it.

function rehearse(::Type{T}, radius, kernels) where {T}
    z(x, y = 0) = complex(T(x), T(y))
    r(x) = radius(T(x))
    targets = Domain{T}[
        Point(z(0)), Segment(z(0), z(1, 1)), Box(T(0), T(1), T(0), T(1)), ClosedDisc(z(0), r(1)),
        Annulus(z(0), r(1), r(2)), Sector(z(0), T(0), r(2), z(1), z(0, 1)), Sector(z(0), r(1), r(2), z(0, 1), z(1)),
        Stadium(z(0), z(1), r(1)), BernsteinEllipse(z(-1), z(1), T(2)), Polyline([z(0), z(1), z(1, 1)]),
    ]
    d, e = Disc(z(0), r(1)), Disc(z(1), r(1))
    small, large = [d, e, Disc(z(1, 1), r(1))], [d, Disc(z(0), r(9))]
    for t in targets, kernel in kernels
        veiled = UnionDomain(Domain{T}[t])
        for discs in (small, large)
            coverage(veiled, discs; kernel)
        end
        cover = Cover(veiled, small; kernel)
        gain(cover, large[2])
        sprint(show, cover)
    end
    # The commonest target, for which `Cover` has a copy of its own.
    extends(Cover(targets[3], small), e)
    foreach(targets) do t
        isdisjoint(t, d), issubset(t, d), z(1) in t, signeddistance(t, z(1)), boundingbox(t)
        t isa Union{Point, Segment, Polyline} || depth(t, z(1))
        t isa Polyline || issubset(d, t)
    end
    index = DiscIndex(small)
    owner(index, z(0)), tryowner(index, z(9)), containing(index, z(0)), touching(index, d), touching(index, targets[3])
    delete!(index, 1)
    return
end

if ccall(:jl_generating_output, Cint, ()) == 1
    rehearse(Float64, identity, (Filtered(),))
    rehearse(Exact64, Root, (Filtered(), Exact()))
end
