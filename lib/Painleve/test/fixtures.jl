# Root data, germs and exact series shared by the tests.
const Q = Rational{BigInt}
const CQ = Complex{Q}
vanishes(s) = all(iszero, s)

"Generic rational roots for each kind, real and complex, in each coordinate with an exact germ."
function samples(::Type{T}) where {T}
    i = T <: Complex ? im : 0
    x(p, q = 0) = T(big(p) // 1 + i * q)
    a = (x(2 // 7, 1 // 3), x(3 // 5, -1), x(5 // 11, 1 // 2), x(-4 // 3, 1 // 5))
    m = (x(3 // 2, 1), x(-2 // 3, 1 // 2))
    out = Any[Roots{:I}(), Roots{:II}(a[1:1]), Roots{:IV}(a[1:2])]
    for c in (Direct(), Exponential())
        push!(out, Roots{:III}(a[1:2]; scale = m, coordinate = c), Roots{:IIID7}(a[1:1]; scale = m, coordinate = c),
            Roots{:IIID8}(; scale = m, coordinate = c), Roots{:V}(a[1:3]; scale = m[1:1], coordinate = c))
    end
    return push!(out, Roots{:VI}(a), Roots{:VI}(a; coordinate = Logistic()))
end
# exp is rational at 0 only
place(r::Roots, ::Type{T}) where {T} = coordinate(r) isa Direct ? T(2 // 3) : zero(T)
"A solution at a rational point: the series of ζ, u and du/dζ."
function solution(r::Roots, ::Type{T}, n = 10; state = (T(3 // 2), T(-1 // 5)), at = place(r, T)) where {T}
    R = 1 // 2
    u = jet(ODE(r), at, state, R, n)
    return Painleve.variable(T, at, R, n), u, derivative(u) / R
end
