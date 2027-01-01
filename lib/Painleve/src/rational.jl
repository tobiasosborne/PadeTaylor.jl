# The exact oracle is independent of PadeTaylor's Taylor and Padé arithmetic.
import Nemo

export yablonskii_vorobev, generalized_hermite, okamoto, umemura_iii, umemura_v, umemura_vi, jacobi_vi
export rational_pii, rational_piii, rational_piv_hermite, rational_piv_okamoto, rational_pv, rational_pvi
export rational_residual, rational_poles, isolate_roots

const _rational_ring = first(Nemo.polynomial_ring(Nemo.QQ, "z"))
# A polynomial points into FLINT's memory, which a precompiled image does not keep: make it at run time.
_rational_x() = Nemo.gen(_rational_ring)

_monic(p) = Nemo.divexact(p, Nemo.leading_coefficient(p))
_bilinear(p, dp = Nemo.derivative(p)) = p * Nemo.derivative(dp) - dp^2

function _exact_parameter(parameter::Union{Integer,Rational})
    return Rational{BigInt}(parameter)
end

function _toda_chain(n, previous, current, step)
    iszero(n) && return previous
    for k in 1:(n - 1)
        current, previous = Nemo.divexact(step(k, current), previous), current
    end
    return current
end

# Coefficients of exp(sum(time(j) * s^j, j ≥ 1)).
function _schur_coefficients(order, time)
    scaled_times = [j * time(j) for j in 1:order]
    h = [one(_rational_x())]
    for k in 1:order
        push!(h, Nemo.divexact(sum(scaled_times[j] * h[k - j + 1] for j in 1:k), k))
    end
    return h
end

function _bareiss_det!(matrix)
    n = size(matrix, 1)
    n == 0 && return one(_rational_x())
    previous = one(_rational_x())
    sign = 1
    for k in 1:(n - 1)
        if iszero(matrix[k, k])
            row = findfirst(i -> !iszero(matrix[i, k]), (k + 1):n)
            isnothing(row) && return zero(_rational_x())
            i = k + row
            for j in k:n
                matrix[i, j], matrix[k, j] = matrix[k, j], matrix[i, j]
            end
            sign = -sign
        end
        pivot = matrix[k, k]
        for j in (k + 1):n, i in (k + 1):n
            matrix[i, j] = Nemo.divexact(pivot * matrix[i, j] - matrix[i, k] * matrix[k, j],
                                        previous)
        end
        previous = pivot
    end
    return sign * matrix[n, n]
end

function _jacobi_trudi(partition, time)
    isempty(partition) && return one(_rational_x())
    n = length(partition)
    h = _schur_coefficients(first(partition) + n - 1, time)
    entry(i, j) = partition[i] - i + j
    matrix = [entry(i, j) < 0 ? zero(_rational_x()) : h[entry(i, j) + 1]
              for i in 1:n, j in 1:n]
    return _monic(_bareiss_det!(matrix))
end

function _polynomial_method(method, indices...)
    all(>=(0), indices) || throw(ArgumentError("polynomial indices must be nonnegative"))
    method in (:recurrence, :determinant) ||
        throw(ArgumentError("method must be :recurrence or :determinant"))
end

"""
    yablonskii_vorobev(n; method=:recurrence)

Monic Yablonskii–Vorob'ev polynomial of degree `n(n+1)/2`. The two
methods are the differential recurrence and the staircase Schur determinant
at times `(z, 0, -4/3, 0, …)`.
"""
function yablonskii_vorobev(n::Integer; method = :recurrence)
    _polynomial_method(method, n)
    x = _rational_x()
    if method === :determinant
        return _jacobi_trudi(n:-1:1, k -> k == 1 ? x : _rational_ring(k == 3 ? -4//3 : 0))
    end
    return _toda_chain(n, one(x), x, (_, p) -> x * p^2 - 4 * _bilinear(p))
end

"""
    generalized_hermite(m, n; method=:recurrence)

Monic generalized Hermite polynomial of degree `m*n`, with the physicists'
Hermite convention. The determinant is the rectangular Schur function with
times `(z, -1/4, 0, …)`. See Clarkson, *The fourth Painlevé equation*, §5.1.
"""
function generalized_hermite(m::Integer, n::Integer; method = :recurrence)
    _polynomial_method(method, m, n)
    x = _rational_x()
    if method === :determinant
        return _jacobi_trudi(fill(m, n), k -> k == 1 ? x : _rational_ring(k == 2 ? -1//4 : 0))
    end
    previous, hermite = zero(x), one(x)
    for k in 0:(m - 1)
        previous, hermite = hermite, x * hermite - (k//2) * previous
    end
    return _toda_chain(n, one(x), hermite,
                       (k, p) -> p^2 - Nemo.divexact(_bilinear(p), 2k))
end

"""
    okamoto(n; method=:recurrence)

The monic Okamoto polynomial `Q_{n+1,0}` of degree `n(n+1)` in
Clarkson's notation. Its determinant uses the partition `(2n, 2n-2, …, 2)`
and times `(z, 3/4, 0, …)`.
"""
function okamoto(n::Integer; method = :recurrence)
    _polynomial_method(method, n)
    x = _rational_x()
    if method === :determinant
        return _jacobi_trudi((2n):-2:2, k -> k == 1 ? x : _rational_ring(k == 2 ? 3//4 : 0))
    end
    return _toda_chain(n + 1, one(x), one(x),
                       (k, p) -> (x^2 + 3 * (2k - 1)//2) * p^2 + (9//4) * _bilinear(p))
end

"""
    umemura_iii(n, v; method=:recurrence)

Monic polynomial obtained from `T_n(z,v)` by clearing its power of `z`,
in Kajiwara and Masuda, equations (3) and (8).
"""
function umemura_iii(n::Integer, v; method = :recurrence)
    _polynomial_method(method, n)
    v = _exact_parameter(v)
    x = _rational_x()
    if method === :determinant
        c = v + 1//2
        return _jacobi_trudi((n - 1):-1:1,
                             k -> k == 1 ? 2x + c : _rational_ring(isodd(k) ? c/k : -c/k))
    end
    return _toda_chain(n, one(x), one(x), (k, p) -> begin
        dp = Nemo.derivative(p)
        (x + (2v + 1)/4) * p^2 - Nemo.divexact(x * _bilinear(p, dp) + p * dp, 4)
    end)
end

"""
    umemura_v(n, s; method=:recurrence)

Monic form of the Umemura polynomial `T̂_n(z,s)` of Masuda, Ohta and
Kajiwara, Appendix A.
"""
function umemura_v(n::Integer, s; method = :recurrence)
    _polynomial_method(method, n)
    s = _exact_parameter(s)
    x = _rational_x()
    if method === :determinant
        return _jacobi_trudi((n - 1):-1:1, k -> Nemo.divexact(x, 2) + (n - 2s)/k)
    end
    return _toda_chain(n, one(x), one(x), (k, p) -> begin
        dp = Nemo.derivative(p)
        (x - 4s - 2 + 6k) * p^2 + 8 * (x * _bilinear(p, dp) + p * dp)
    end)
end

"""
    umemura_vi(n, a, b; method=:recurrence)

Original P VI Umemura polynomial `T_n(v; a,b)`. Its variable is
`v = (2t-1)/sqrt(t*(t-1))` on the algebraic P VI hierarchy. The determinant
uses the two staircase partitions in Masuda's universal character, with the
change of variable `v = -(x+1/x)` (equations (2.3) and (7.22)).
"""
function umemura_vi(n::Integer, a, b; method = :recurrence)
    _polynomial_method(method, n)
    a, b = _exact_parameter(a), _exact_parameter(b)
    x = _rational_x()
    n < 2 && return one(x)
    if method === :recurrence
        return _toda_chain(n, one(x), one(x), (k, p) -> begin
            dp = Nemo.derivative(p)
            h = x^2 - 4
            Nemo.divexact(h * (h * _bilinear(p, dp) + x * p * dp) +
                          ((2k - 1)^2 - 2a^2 - 2b^2 + (a^2 - b^2)*x) * p^2, 4)
        end)
    end
    m = n - 1
    d = n * m ÷ 2
    c = b - a
    # log G(x;c,d;λ) for d = 2b. Clear each reversed row's
    # power of x, which contributes x^(m²) to the determinant.
    h = _schur_coefficients(2m - 1, j -> (a + b + (isodd(j) ? -c : c) * x^j)/j)
    matrix = fill(zero(x), 2m, 2m)
    for i in 1:m, j in 1:(2m)
        k = 2i - j
        k >= 0 && (matrix[i, j] = x^(j - 1) * Nemo.reverse(h[k + 1], k + 1))
        k = j + 1 - 2i
        k >= 0 && (matrix[m + i, j] = h[k + 1])
    end
    laurent = _bareiss_det!(matrix)
    # Combine the factors in (5.1) and (7.22). The two reflection
    # signs of R_{-n,-n} cancel.
    xi = prod(BigInt(2k - 1)^(m - k + 1) for k in 1:m; init = big(1))
    scale = ((-1)^d * xi^2) // big(2)^(2d)
    # Recover T(v) from the symmetric Laurent coefficients in descending
    # order, using x^k + x^-k = -v*(x^(k-1)+x^-(k-1)) - (x^(k-2)+x^-(k-2)).
    constant = Nemo.coeff(laurent, m^2)
    result = _rational_ring(constant)
    previous, current = _rational_ring(2), -x
    for k in 1:d
        result += Nemo.coeff(laurent, m^2 + k) * current
        previous, current = current, -x * current - previous
    end
    return result * scale
end

"""
    jacobi_vi(n, a=0, b=0; method=:recurrence)

Monic shifted Jacobi polynomial with weight `z^a * (1-z)^b`, for exact
`a,b ≥ 0`. It is the tau factor in a rational P VI Riccati solution. The
two evaluations are the terminating hypergeometric coefficient recurrence
and the determinant of the shifted Jacobi matrix.
"""
function jacobi_vi(n::Integer, a = 0, b = 0; method = :recurrence)
    _polynomial_method(method, n)
    a, b = _exact_parameter(a), _exact_parameter(b)
    a >= 0 && b >= 0 || throw(ArgumentError("Jacobi exponents must be nonnegative"))
    x = _rational_x()
    iszero(n) && return one(x)
    if method === :recurrence
        coefficients = [Nemo.QQ(1)]
        for k in 0:(n - 1)
            ratio = ((k - n) * (k + n + a + b + 1)) / ((k + a + 1) * (k + 1))
            push!(coefficients, last(coefficients) * ratio)
        end
        return _monic(_rational_ring(coefficients))
    end
    matrix = fill(zero(x), n, n)
    matrix[1, 1] = x - (a + 1)/(a + b + 2)
    for k in 1:(n - 1)
        j = 2k + a + b
        matrix[k + 1, k + 1] = x - (1//2 + (a^2 - b^2)/(2j * (j + 2)))
        matrix[k, k + 1] = -one(x)
        matrix[k + 1, k] = _rational_ring(-k * (k + a) * (k + b) * (k + a + b) / (j^2 * (j^2 - 1)))
    end
    return _bareiss_det!(matrix)
end

struct RationalPainleve{F,N}
    equation::Symbol
    parameters::NTuple{N,Rational{BigInt}}
    value::F
end

function _rational_solution(equation, parameters, p, q)
    return RationalPainleve(equation, map(_exact_parameter, parameters), p // q)
end

_log_derivative(p) = Nemo.derivative(p) // p

"""
    rational_pii(n)

The rational solution of P II(n) as a quotient of two polynomials with exact coefficients.
"""
function rational_pii(n::Integer; method = :recurrence)
    m = abs(n)
    upper = yablonskii_vorobev(m; method)
    lower = yablonskii_vorobev(max(m - 1, 0); method)
    y = sign(n) * (_log_derivative(lower) - _log_derivative(upper))
    return RationalPainleve(:PII, (_exact_parameter(n),), y)
end

"""
    rational_piii(n, v)

The rational solution of P III(4(v+n), 4(n-v), 4, -4) as a quotient of two polynomials with exact coefficients.
"""
function rational_piii(n::Integer, v; method = :recurrence)
    v = _exact_parameter(v)
    p = umemura_iii(n + 1, v - 1; method) * umemura_iii(n, v; method)
    q = umemura_iii(n + 1, v; method) * umemura_iii(n, v - 1; method)
    return _rational_solution(:PIII, (4(v + n), 4(-v + n), 4, -4), p, q)
end

"""
    rational_piv_hermite(m, n)

The rational solution of P IV(2m+n+1, -2n²) as a quotient of two polynomials with exact coefficients.
"""
function rational_piv_hermite(m::Integer, n::Integer; method = :recurrence)
    upper = generalized_hermite(m + 1, n; method)
    lower = generalized_hermite(m, n; method)
    y = _log_derivative(upper) - _log_derivative(lower)
    return RationalPainleve(:PIV, map(_exact_parameter, (2m + n + 1, -2n^2)), y)
end

"""
    rational_piv_okamoto(n)

The rational solution of P IV(2n+2, -2/9) as a quotient of two polynomials with exact coefficients.
"""
function rational_piv_okamoto(n::Integer; method = :recurrence)
    upper = okamoto(n + 1; method)
    lower = okamoto(n; method)
    y = (-2//3) * _rational_x() + _log_derivative(upper) - _log_derivative(lower)
    return RationalPainleve(:PIV, map(_exact_parameter, (2(n + 1), -2//9)), y)
end

"""
    rational_pv(n, s)

The rational solution of P V(s²/2, -(s-n)²/2, n, -1/2) as a quotient of two polynomials with exact coefficients.
"""
function rational_pv(n::Integer, s; method = :recurrence)
    s = _exact_parameter(s)
    p = -umemura_v(n + 1, s; method) * umemura_v(n, s + 1//2; method)
    q = umemura_v(n + 1, s + 1; method) * umemura_v(n, s - 1//2; method)
    return _rational_solution(:PV, (s^2/2, -(s - n)^2/2, n, -1//2), p, q)
end

"""
    rational_pvi(n, a=0, b=0)

The rational solution of P VI as a quotient of two polynomials with exact coefficients.
"""
function rational_pvi(n::Integer, a = 0, b = 0; method = :recurrence)
    n > 0 || throw(ArgumentError("the rational P VI family requires a positive index"))
    q = jacobi_vi(n, a, b; method)
    a, b = _exact_parameter(a), _exact_parameter(b)
    k, s = n + a + b + 1, a + 1
    x = _rational_x()
    p = x * q + Nemo.divexact(x * (x - 1) * Nemo.derivative(q), Nemo.QQ(k))
    parameters = (k^2/2, -(n + s)^2/2, (k - s + 1)^2/2, (1 - big(n)^2)//2)
    return _rational_solution(:PVI, parameters, p, q)
end

# Evaluate the ODE identity with denominators cleared. The expressions use
# P/Q, W/Q², and V/Q³ for y, y′, and y″ respectively.
"""
    rational_residual(r)

What is left of the equation when the exact solution `r` is put in, as a polynomial: zero for a solution.
"""
function rational_residual(solution::RationalPainleve)
    x = _rational_x()
    p, q = numerator(solution.value), denominator(solution.value)
    dq = Nemo.derivative(q)
    w = Nemo.derivative(p) * q - p * dq
    second = Nemo.derivative(w) * q - 2w * dq
    if solution.equation === :PII
        (a,) = solution.parameters
        return second - 2p^3 - x * p * q^2 - a * q^3
    elseif solution.equation === :PIII
        a, b, c, d = solution.parameters
        return x * p * second - x * w^2 + p * w * q -
               (a * p^2 + b * q^2) * p * q - x * (c * p^4 + d * q^4)
    elseif solution.equation === :PIV
        a, b = solution.parameters
        return 2p * second - w^2 - 3p^4 - 8x * p^3 * q -
               4(x^2 - a) * p^2 * q^2 - 2b * q^4
    elseif solution.equation === :PV
        a, b, c, d = solution.parameters
        h = p - q
        return 2x^2 * p * h * second - x^2 * (3p - q) * w^2 +
               2x * p * h * w * q - 2h^3 * (a * p^2 + b * q^2) -
               2c * x * p^2 * h * q^2 - 2d * x^2 * p^2 * (p + q) * q^2
    elseif solution.equation === :PVI
        a, b, c, d = solution.parameters
        h, j, s = p - q, p - x*q, x*(x - 1)
        return 2s^2 * p * h * j * second - s^2 * (h*j + p*j + p*h) * w^2 +
               2s * (2x - 1) * p * h * j * w * q + 2s^2 * p * h * w * q^2 -
               2(a * (p*h*j)^2 + (b*x*(h*j)^2 + c*(x - 1)*(p*j)^2 + d*s*(p*h)^2) * q^2)
    end
    throw(ArgumentError("unknown equation $(solution.equation)"))
end

"""
    isolate_roots(p; digits=60)

Disjoint Arb complex boxes, each containing exactly one root of the exact
polynomial `p`. The Euclidean diameter of every box is below `10^-digits`.
Throws on multiple roots or if FLINT cannot isolate all roots.
"""
function isolate_roots(p::Nemo.QQPolyRingElem; digits::Int = 60)
    digits > 0 || throw(ArgumentError("digits must be positive"))
    iszero(p) && throw(ArgumentError("the zero polynomial has infinitely many roots"))
    g = gcd(p, Nemo.derivative(p))
    Nemo.degree(g) == 0 || throw(ArgumentError("polynomial has multiple roots"))
    degree = Nemo.degree(p)
    degree == 0 && return Nemo.AcbFieldElem[]
    integral = p * Nemo.denominator(p)
    coefficient_bits = maximum(k -> ndigits(BigInt(numerator(Nemo.coeff(integral, k))); base = 2),
                               0:degree)
    bits = max(256, 4digits + 32, coefficient_bits)
    field = Nemo.AcbField(bits)
    ring, _ = Nemo.polynomial_ring(field, "z")
    boxes = Nemo.roots(ring(integral); target = 4digits + 8, max_prec = max(2048, 4bits))
    length(boxes) == Nemo.degree(p) || error("incomplete root isolation")
    for (i, box) in pairs(boxes)
        # Twice the sum of the coordinate radii bounds the Euclidean diameter.
        diameter = 2 * (Nemo.radius(real(box)) + Nemo.radius(imag(box)))
        diameter < parent(diameter)(1//big(10)^digits) || error("root box is too wide")
        any(other -> Nemo.overlaps(box, other), view(boxes, 1:(i - 1))) &&
            error("root boxes overlap")
    end
    return boxes
end

"""
    rational_poles(solution; digits=60)

Certified positions and residues of the simple finite poles of the reduced
rational solution. Polynomial cancellations are performed before isolation.
"""
function rational_poles(solution::RationalPainleve; digits::Int = 60)
    p, q = numerator(solution.value), denominator(solution.value)
    dp = Nemo.derivative(q)
    boxes = isolate_roots(q; digits)
    isempty(boxes) && return NamedTuple{(:position,:residue),Tuple{Nemo.AcbFieldElem,Nemo.AcbFieldElem}}[]
    ring, _ = Nemo.polynomial_ring(parent(first(boxes)), "z")
    p_ball, dp_ball = ring(p), ring(dp)
    return [(position = z, residue = Nemo.evaluate(p_ball, z) / Nemo.evaluate(dp_ball, z))
            for z in boxes]
end
