# scripts/cap julia --project=. examples/hastings_mcleod.jl
# The Hastings–McLeod solution of q″ = x q + 2q³ on [−36, ∞) as one boundary-value solve. Both ends come from
# asymptotic expansions. The reference is the Fredholm determinant of the Airy kernel.
using PadeTaylor
include("../lib/Painleve/src/airy_tail.jl")
include("oracles/airy_fredholm.jl")

# q = √(−x/2) Σ a_k x^(−3k) as x → −∞, summed up to its smallest term.
function left_value(x)
    s = -x
    a, b = [one(s)], [one(s)]   # the series of q and of q²
    y, err = one(s), one(s)
    for k in 1:500
        num = (9(k - 1)^2 - one(s) / 4) * last(a)
        num -= sum(a[i+1] * (b[k-i+1] + a[k-i+1]) for i in 1:k-1; init = zero(s))
        push!(a, num / 2)
        push!(b, sum(a[i+1] * a[k-i+1] for i in 0:k))
        term = last(a) / s^(3k)
        (abs(term) > err || abs(term) < eps(s) / 10) && break
        err = abs(term)
        y += term
    end
    return sqrt(s / 2) * y, sqrt(s / 2) * err
end

function hastings_mcleod(degree)
    xl = BigFloat(-36)
    l, el = left_value(xl)
    tail = pii_airy_tail(BigFloat(1); rtol = big"1e-64")
    path = BigFloat[-36:4:-16; -14:2:-8; -7:1:8; 10:2:20; tail.z]
    eq = ODE((z, u, p) -> z * u + 2u^3; order = 2)
    return spine(eq, path, l, tail.state[1]; degree, maxiter = 30,
                 guess = x -> sqrt(max(zero(x), -x / 2)),
                 jacobian = (z, u, p) -> (z + 6u^2, zero(z)),
                 boundary_error = (el, abs(tail.relative_error * tail.state[1])))
end

setprecision(256) do
    s = hastings_mcleod(40)
    println("spine: ", length(s.panels), " panels, ", s.iterations, " Newton steps, residual ",
        Float64(s.residual), ", correction ", Float64(s.correction))
    worst = zero(BigFloat)
    for x in BigFloat[-10, -6, -4, -2, 0, 2, 4]
        ref = airy_fredholm(x; kappa = 1)
        q, dq = derivatives(s, x, Val(2))
        e = max(abs(q / ref.q - 1), abs(dq / ref.dq - 1))
        worst = max(worst, e)
        println("x = ", Int(x), "   q = ", Float64(q), "   relative error in (q, q′) = ", Float64(e))
    end
    println("max relative error = ", Float64(worst))
end
