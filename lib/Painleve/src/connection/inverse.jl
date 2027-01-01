export monodromy_coordinates, inverse_monodromy

_coordinates(::Equation{1}, d) = d
_coordinates(::Equation{2}, d) = d
_coordinates(::Equation{3}, d) = d.invariants
_coordinates(::Equation{4}, d) = d.products
_coordinates(::Equation{5}, d) = d.invariants
_coordinates(::Equation{6}, d) = d.pairs
_indices(::Equation{1}) = (3,4)
_indices(::Union{Equation{2},Equation{3}}) = (1,3)
_indices(::Equation) = (1,2)

"""
    monodromy_coordinates(e, data; indices)

Select two local coordinates of `monodromy_data`. The defaults use PI
multipliers 3,4, PII multipliers 1,3, PIII invariants 1,3, PIV adjacent
products 1,2, PV invariants 1,2 and PVI pair traces 1,2 (Julia indexing).
Independence is local and is checked by `inverse_monodromy`.
"""
function monodromy_coordinates(e, data; indices=_indices(e))
    all = _coordinates(e,data)
    i,j = indices
    return (all[i],all[j])
end

# The proof in bounds.md uses secants including their full Arb uncertainty.
# Keep the centre and the increments dyadic at the working precision.
function _inverse_check(f, c, f0, inverse, δ, R, tol)
    RR = parent(real(c[1]))
    bound = _size1(inverse)
    r = RR(BigFloat(4bound*_size1(f0),RoundUp)+eps(BigFloat))
    0 < δ < R && 2r < R && r < tol || return nothing
    M = _size1(f(_widen.(c,R)) .- f0)
    L(t) = M*(t/R)^2/(1-t/R)
    if bound*(_size1(f0)+L(2r)+4r*L(δ)/δ) < r/2
        return BigFloat(r,RoundUp)
    end
    return nothing
end

"""
    inverse_monodromy(e, z, target; seed, bits=256, tol, indices, maxiter=10)

Find a germ at z with the two specified monodromy coordinates. `seed`
is an approximate pair (u,v) choosing a local branch. The return value
is a `Germ` for `Atlas(ODE(e),g; ...)`. The error bounds the two state
errors, including the radii of the target boxes. A Cauchy contraction
test certifies a locally unique preimage or throws. No claim is made
about other branches or unused coordinates. See `monodromy_coordinates`.
"""
function inverse_monodromy(e::Equation,z,target;seed,bits=256,tol=nothing,
                            indices=_indices(e),maxiter=10,kwargs...)
    length(target) == length(seed) == 2 || throw(DimensionMismatch("Supply two coordinates and two state values"))
    return setprecision(BigFloat,bits) do
        K = Nemo.AcbField(bits)
        RR = Nemo.ArbField(bits)
        goal = Tuple(K.(target))
        c = Tuple(_mid.(K.(seed)))
        point = Complex{BigFloat}(z)
        f(x) = monodromy_coordinates(e,monodromy_data(e,point,x;bits,kwargs...);indices) .- goal
        δ = RR(exp2(BigFloat(-bits ÷ 3)))
        R = RR(exp2(BigFloat(-bits ÷ 7)))
        tolerance = isnothing(tol) ? exp2(BigFloat(-2bits ÷ 5)) : BigFloat(tol)
        for iter in 1:maxiter
            f0 = f(c)
            col1 = (f((c[1]+δ,c[2])) .- f0) ./ δ
            col2 = (f((c[1],c[2]+δ)) .- f0) ./ δ
            J = _inv2(_frame(col1,col2))
            all(isfinite,J) || error("Unresolved inverse. Change coordinate pair, seed or precision")
            radius = _inverse_check(f,c,f0,J,δ,R,tolerance)
            isnothing(radius) || return Germ(point,_ordinary.(c);error=radius)
            c = _mid.(c .- _act(J,f0))
        end
        error("No certified local inverse in $maxiter iterations. Change seed, coordinate pair or precision")
    end
end
