"""
    Robin(α, β, value)

Linear boundary condition `α*u + β*u′ = value`. The derivative is with
respect to physical z, including at a corner of a complex path.
"""
struct Robin{T}
    α::T
    β::T
    value::T
    function Robin(a::Number, b::Number, v::Number)
        α, β, value = promote(a, b, v)
        all(isfinite, (α, β, value)) && !(iszero(α) && iszero(β)) ||
            throw(ArgumentError("Supply finite boundary data with a nonzero coefficient."))
        return new{typeof(α)}(α, β, value)
    end
end
_asrobin(u::Number) = Robin(one(u), zero(u), u)
_asrobin(r::Robin) = r

"""The Newton iteration failed, or the requested accuracy was not reached."""
struct SpineFailure <: Exception
    message::String
end
Base.showerror(io::IO, e::SpineFailure) = print(io, e.message)

"""
    SpineSolution

The Chebyshev `panels` from one coupled boundary-value solve. `residual`
is the maximum defect in the ODE on a second grid. `correction` is the
maximum estimated solution change after solving for that defect. Evaluate
the solution on its path as `s(z)` or use `derivatives(s, z, Val(2))`.
For extrapolation into the plane use charts with their own read domains.
"""
struct SpineSolution{T,R}
    panels::Vector{ChebyshevSpine{T,R}}
    iterations::Int
    residual::R
    correction::R
end
function _spine_panel(s::SpineSolution, z)
    return argmin(p -> _bernstein((z - p.centre) / p.scale), s.panels)
end
(s::SpineSolution)(z) = _spine_panel(s, z)(z)
derivatives(s::SpineSolution, z, d::Val) = derivatives(_spine_panel(s, z), z, d)

# Use values of u″ on the interior Gauss grid as unknowns. Integrating
# the Chebyshev interpolant twice avoids the N^4 condition number of
# spectral differentiation. The two constants of integration are the
# endpoint values, shared between neighbouring panels.
function _spine_primitive(c)
    a = zeros(eltype(c), length(c) + 1)
    a[2] = first(c)
    for k in 1:(length(c) - 1)
        a[k+2] += c[k+1] / (2(k + 1))
        k > 1 && (a[k] -= c[k+1] / (2(k - 1)))
    end
    return a
end

function _spine_grid(::Type{R}, n) where {R}
    θ = [R(2j-1) / (2n) for j in 1:n]
    x = cospi.(θ)
    C, K, H = zeros(R, n+2, n), zeros(R, n, n), zeros(R, n+2, n)
    for j in 1:n
        # Coefficients of the jth cardinal function and its primitive
        # with zero values at both endpoints.
        c = [2cospi(k * θ[j]) / n for k in 0:(n-1)]
        c[1] /= 2
        a = _spine_primitive(_spine_primitive(c))
        a[1] = -sum(@view a[3:2:end])
        a[2] = -sum(@view a[4:2:end])
        C[:,j] = a
        for i in 1:n
            K[i,j], H[i,j] = _chebjet(a, x[i], Val(2))
        end
        H[n+1,j] = last(_chebjet(a, -one(R), Val(2)))
        H[n+2,j] = last(_chebjet(a, one(R), Val(2)))
    end
    return (; x, C, K, H)
end

_spine_partial(s::Series) = s[1]
_spine_partial(s::Number) = zero(s)
function _spine_jacobian(f, ::Nothing, z, u, p)
    fu = _spine_partial(f(z, Series([u, one(u)]), p))
    fp = _spine_partial(f(z, u, Series([p, one(p)])))
    return fu, fp
end
_spine_jacobian(f, jac, z, u, p) = jac(z, u, p)

function _spine_coeff(grid, h, g, l, r)
    c = grid.C * g
    c .*= h^2
    c[1] += (l + r) / 2
    c[2] += (r - l) / 2
    return c
end

# Newton elimination on one panel gives δg = B[:,1] + B[:,2] δl +
# B[:,3] δr. Return also the affine dependence of the two new slopes.
function _spine_local(f, jac, grid, a, b, l, r, g)
    n, T = length(grid.x), eltype(g)
    h, c = (b - a) / 2, (b + a) / 2
    slope = (r - l) / (2h)
    u, p = grid.K * g, grid.H * g
    A, B = Matrix{T}(undef, n, n), Matrix{T}(undef, n, 3)
    for i in 1:n
        x = grid.x[i]
        z = c + h * x
        L, R = (1 - x) / 2, (1 + x) / 2
        v, w = L * l + R * r + h^2 * u[i], slope + h * p[i]
        fu, fp = _spine_jacobian(f, jac, z, v, w)
        B[i,1] = f(z, v, w) - g[i]
        B[i,2] = fu * L - fp / (2h)
        B[i,3] = fu * R + fp / (2h)
        for j in 1:n
            A[i,j] = (i == j) - fu * h^2 * grid.K[i,j] - fp * h * grid.H[i,j]
        end
    end
    residual = maximum(abs, @view B[:,1])
    ldiv!(lu!(A), B)
    D = view(grid.H, n+1:n+2, :) * B
    for i in 1:2
        D[i,1] = slope + h * (p[n+i] + D[i,1])
        D[i,2] = h * D[i,2] - inv(2h)
        D[i,3] = h * D[i,3] + inv(2h)
    end
    return (; B, D, residual)
end

# Continuity of u′ at the m−1 junctions and the two boundary conditions
# give a tridiagonal system. The two optional extra right-hand sides carry
# endpoint uncertainty through the *boundary* Green function.
function _spine_step(f, jac, grid, z, v, g, left, right, boundary_error = nothing)
    T, m = eltype(v), length(v) - 1
    pieces = [_spine_local(f, jac, grid, z[j], z[j+1], v[j], v[j+1], view(g, :, j)) for j in 1:m]
    dl, d, du = Vector{T}(undef, m), Vector{T}(undef, m+1), Vector{T}(undef, m)
    rhs = zeros(T, m+1, isnothing(boundary_error) ? 1 : 3)
    a, b = first(pieces).D, last(pieces).D
    d[1] = left.α + left.β * a[1,2]
    du[1] = left.β * a[1,3]
    rhs[1,1] = left.value - left.α * v[1] - left.β * a[1,1]
    d[end] = right.α + right.β * b[2,3]
    dl[end] = right.β * b[2,2]
    rhs[end,1] = right.value - right.α * v[end] - right.β * b[2,1]
    for j in 2:m
        a, b = pieces[j-1].D, pieces[j].D
        dl[j-1] = a[2,2]
        d[j] = a[2,3] - b[1,2]
        du[j] = -b[1,3]
        rhs[j,1] = b[1,1] - a[2,1]
    end
    if !isnothing(boundary_error)
        rhs[1,2], rhs[end,3] = boundary_error
    end
    dv = Tridiagonal(dl, d, du) \ rhs
    dg = similar(g)
    for j in 1:m
        B = pieces[j].B
        for i in axes(B, 1)
            dg[i,j] = B[i,1] + dv[j,1] * B[i,2] + dv[j+1,1] * B[i,3]
        end
    end
    return (; pieces, dv, dg)
end

function _spine_newton!(f, jac, grid, z, v, g, left, right, tol, maxiter)
    previous = real(eltype(v))(Inf)
    for iter in 1:maxiter
        step = _spine_step(f, jac, grid, z, v, g, left, right)
        dv, dg = vec(step.dv), step.dg
        v .+= dv
        g .+= dg
        err = max(maximum(abs, dv) / max(1, maximum(abs, v)),
                  maximum(abs, dg) / max(1, maximum(abs, g)))
        isfinite(err) || throw(SpineFailure("Nonfinite Newton correction. Change the initial guess."))
        err <= tol && return iter
        # On long paths the rounding floor lies above `tol`: a small correction that no longer shrinks is the
        # floor. The independent check of the solution then sets the error estimate.
        err <= sqrt(eps(real(eltype(v)))) && err >= previous / 2 && return iter
        previous = err
    end
    throw(SpineFailure("Newton failed in $maxiter iterations. Change the guess or refine the path."))
end

function _spine_panel_error(c, h, fine, step, j)
    B, dv = step.pieces[j].B, step.dv
    R, n = real(eltype(c)), length(c) - 2
    correction = zero(R)
    for k in axes(dv, 2)
        l, r = dv[j,k], dv[j+1,k]
        k > 1 && iszero(l) && iszero(r) && continue
        δg = k == 1 ? view(step.dg, :, j) :
            [l * B[i,2] + r * B[i,3] for i in axes(B,1)]
        correction += sum(abs, _spine_coeff(fine, h, δg, l, r))
    end
    size = sum(abs, c)
    # A Clenshaw rounding allowance that accounts for endpoint growth
    # without charging the large low-order coefficients for every step.
    rounding = eps(R) * sum(i -> (4i^2 + 8) * abs(c[i]), eachindex(c))
    tail = max(maximum(abs, @view c[end-3:end]), rounding, correction)
    ρ = iszero(tail) ? R(2) : max(one(R), size / tail)^(one(R) / (n - 2))
    return SpineProfile(2correction, rounding, ρ, n + 1, length(fine.x) - n)
end

# Check the interpolant at a second set of Gauss nodes. A small residual
# at the original nodes only establishes convergence of discrete Newton.
function _spine_check(f, jac, grid, z, v, g, left, right, boundary_error, steps)
    n, m = size(g)
    T = eltype(v)
    R = real(T)
    fine = _spine_grid(R, n + max(5, cld(n, 4)))
    gf = Matrix{T}(undef, length(fine.x), m)
    h = diff(z) ./ 2
    coeffs = [_spine_coeff(grid, h[j], view(g, :, j), v[j], v[j+1]) for j in 1:m]
    for j in 1:m, i in eachindex(fine.x)
        gf[i,j] = 2last(_chebjet(coeffs[j], fine.x[i], Val(3))) / h[j]^2
    end
    step = _spine_step(f, jac, fine, z, v, gf, left, right, boundary_error)
    panels = map(1:m) do j
        p = _spine_panel_error(coeffs[j], h[j], fine, step, j)
        ChebyshevSpine((z[j] + z[j+1]) / 2, h[j], coeffs[j], p)
    end
    residual = maximum(p -> p.residual, step.pieces)
    correction = maximum(a -> a.profile.correction / 2, panels)
    return SpineSolution(panels, steps, residual, correction)
end

"""
    spine(eq, path, left, right; degree=24, guess, jacobian, tol, ...)
    spine(eq, a => left, b => right; panels=1, ...)

Solve a second-order scalar boundary problem on a segment or a polygonal
path. Numbers at the ends prescribe values. Use [`Robin`](@ref) for a
linear combination of value and derivative. Every segment is one panel.
The fields `u` and `u′` agree at joins, even for complex paths.

`degree` is the number of interior Chebyshev nodes per segment. Supply
`guess(z)` to select a nonlinear branch. The Jacobian defaults to series
differentiation, or pass `jacobian(z,u,p) = (∂f/∂u, ∂f/∂p)`. Newton
eliminates panel interiors before solving for the common endpoint values.
`boundary_error=(δl,δr)` gives absolute errors in the two boundary data.
With an absolute value tolerance `tol`, refine through `maxdegree` until
all panels meet it on the path or throw [`SpineFailure`](@ref).
`newton_tol` controls convergence of the discrete solve separately.

    eq = ODE((z,u,p) -> u; order=2)
    s = spine(eq, -2.0 => exp(-2), 2.0 => exp(2); panels=4)
    derivatives(s, 0, Val(2))   # ≈ (1, 1)
"""
function spine(eq::ODE{2}, path::AbstractVector, left, right;
               degree::Integer = 24, guess = nothing, jacobian = nothing,
               boundary_error = (0, 0), tol = nothing, maxdegree::Integer = 4degree,
               newton_tol = nothing, maxiter::Integer = 24)
    length(path) >= 2 && all(isfinite, path) ||
        throw(ArgumentError("Supply at least two finite path vertices."))
    4 <= degree <= maxdegree && maxiter > 0 ||
        throw(ArgumentError("Use 4 ≤ degree ≤ maxdegree and positive maxiter."))
    isnothing(tol) || (isfinite(tol) && tol > 0) || throw(ArgumentError("Use finite tol > 0."))
    length(boundary_error) == 2 && all(e -> isfinite(e) && e >= 0, boundary_error) ||
        throw(ArgumentError("Supply two nonnegative finite boundary errors."))
    l, r = _asrobin(left), _asrobin(right)
    T = float(promote_type(eltype(path), typeof(l.value), typeof(r.value)))
    R = real(T)
    ntol = isnothing(newton_tol) ? 128eps(R) : R(newton_tol)
    (0 < ntol < 1) || throw(ArgumentError("Use 0 < newton_tol < 1."))
    z = collect(T, path)
    all(isfinite, diff(z)) && all(!iszero, diff(z)) ||
        throw(ArgumentError("Consecutive vertices must have finite nonzero separation."))
    m = length(z) - 1
    if isnothing(guess)
        u = iszero(l.α) ? zero(T) : l.value / l.α
        w = iszero(r.α) ? zero(T) : r.value / r.α
        v = collect(T, range(u, w; length=m+1))
    else
        v = T[guess(x) for x in z]
    end
    g, n, steps = zeros(T, degree, m), degree, 0
    f = eq.rhs.f
    while true
        grid = _spine_grid(R, n)
        steps += _spine_newton!(f, jacobian, grid, z, v, g, l, r, ntol, maxiter)
        s = _spine_check(f, jacobian, grid, z, v, g, l, r, boundary_error, steps)
        err = maximum(p -> p.profile(zero(R)), s.panels)
        (isnothing(tol) || err <= tol) && return s
        n < maxdegree || throw(SpineFailure("Estimated error $err exceeds $tol at degree $n."))
        n = min(maxdegree, cld(3n, 2))
        g = [2last(_chebjet(p.coefficients, cospi(R(2i-1) / (2n)), Val(3))) / p.scale^2
             for i in 1:n, p in s.panels]
    end
end
function spine(eq::ODE{2}, a::Pair, b::Pair; panels::Integer=1, kwargs...)
    panels > 0 || throw(ArgumentError("Supply a positive number of panels."))
    return spine(eq, range(first(a), first(b); length=panels+1), last(a), last(b); kwargs...)
end
