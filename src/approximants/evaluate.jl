(a::ClosedForm)(z) = first(a.functions)(z)
function derivatives(a::ClosedForm, z, ::Val{D}) where {D}
    1 <= D <= length(a.functions) || throw(ArgumentError("Supply the requested oracle derivatives."))
    return ntuple(i -> a.functions[i](z), Val(D))
end
evaluation_error(::ClosedForm, z) = zero(real(z))

@inline function _parameter(a, z)
    t = (z - a.centre) / a.scale
    isfinite(t) || throw(KernelFailure("Invalid local parameter. Change scale or use a finite point."))
    a.suspect && abs(t) >= a.limit && throw(DensityMismatch(a.limit))
    return t
end

@inline function _finite(x)
    isfinite(x) || throw(KernelFailure("Evaluation overflow. Rescale or increase precision."))
    return x
end
@inline function _nonzero(x)
    iszero(x) && throw(KernelFailure("Vanishing denominator. Change point or inspect singularities."))
    return x
end

# Accumulate divided derivatives, highest degree first. The tuple is
# immutable so the update reads the previous step at all indices.
@inline _extend(h, t, x, ::Val{D}) where {D} = ntuple(i -> muladd(t, h[i], i == 1 ? x : h[i - 1]), Val(D))
@inline function _horner(v, n, t, ::Val{D}) where {D}
    y = @inbounds v[n + 1] + zero(t)
    h = ntuple(i -> i == 1 ? y : zero(y), Val(D))
    @inbounds for k in n:-1:1
        h = _extend(h, t, v[k], Val(D))
    end
    return h
end

@inline function _divide(p, q, ::Val{D}) where {D}
    q0 = _nonzero(q[1])
    v = ntuple(_ -> zero(p[1] / one(q0)), Val(D))
    @inbounds for i in 1:D
        s = p[i]
        for j in 2:i
            s -= q[j] * v[i + 1 - j]
        end
        v = Base.setindex(v, s / q0, i)
    end
    return v
end
@inline function _physical(v, R, ::Val{D}) where {D}
    y = v
    @inbounds for i in 1:D
        x = v[i]
        for j in 1:(i - 1)
            x = x * j / R
        end
        y = Base.setindex(y, _finite(x), i)
    end
    return y
end

@inline _localjet(a, k::TaylorKernel, t, d) = _horner(a.p, a.m, t, d)
# A line of poles approximating a branch cut can give tiny numerator
# and denominator together. Carry Horner's local residual along the
# same recurrence, including the differentiated columns.
@inline function _twosum(x, y)
    s = x + y
    v = s - x
    return s, (x - (s - v)) + (y - v)
end
@inline function _product_add(x, y, z)
    p = x * y
    s, e = _twosum(p, z)
    return s, fma(x, y, -p) + e
end
@inline _eft(x::Real, y::Real, z) = _product_add(x, y, z)
@inline function _eft(x, y, z)
    a, b = reim(x)
    c, d = reim(y)
    p, u = _product_add(a, c, real(z))
    q, v = _product_add(b, c, imag(z))
    h, r = _product_add(-b, d, p)
    k, s = _product_add(a, d, q)
    return complex(h, k), complex(u + r, v + s)
end
@inline function _compstep(h, t, x, ::Val{D}) where {D}
    return ntuple(Val(D)) do i
        y, e = h[i]
        u, v = i == 1 ? (x, zero(y)) : h[i - 1]
        z, r = _eft(t, y, u)
        (z, muladd(t, e, v + r))
    end
end
function _compensated(v, n, t, ::Val{D}) where {D}
    y = v[n + 1] + zero(t)
    h = ntuple(i -> (i == 1 ? y : zero(y), zero(y)), Val(D))
    for k in n:-1:1
        h = _compstep(h, t, v[k], Val(D))
    end
    return map(pair -> pair[1] + pair[2], h)
end
@inline _needs_compensation(a, t) = real(promote_type(eltype(a.q), typeof(t))) <: Base.IEEEFloat && !iszero(a.profile.cut)
@inline function _localjet(a, k::PadeKernel, t, d)
    if _needs_compensation(a, t)
        return _divide(_compensated(a.p, a.m, t, d), _compensated(a.q, a.n, t, d), d)
    end
    return _divide(_horner(a.p, a.m, t, d), _horner(a.q, a.n, t, d), d)
end
@inline function _logjet(a, t, ::Val{L}) where {L}
    q = _horner(a.q, a.n, t, Val(L + 1))
    dp = ntuple(i -> q[i + 1] * i, Val(L))
    return _divide(dp, q, Val(L))
end
@inline function _localjet(a, k::TauKernel{<:LogDensity{J}}, t, ::Val{D}) where {J, D}
    d = k.density
    w = _logjet(a, t, Val(D + J - 1))
    e = _horner(d.entire, length(d.entire) - 1, t, Val(D))
    return ntuple(Val(D)) do i
        x = w[i + J - 1] * d.weight / a.scale
        for l in 1:(J - 1)
            x = x * (i + l - 1) / a.scale
        end
        x + e[i]
    end
end
@inline function _localjet(a, k::TauKernel, t, ::Val{D}) where {D}
    H = _height(k.density)
    w = _logjet(a, t, Val(D + H - 1))
    return _recover(w, a.scale, k.density, Val(D))
end
@inline _recover(w, R, d::SimplePole, ::Val{D}) where {D} = ntuple(i -> w[i] * d.residue / R, Val(D))
@inline _recover(w, R, ::DoublePole, ::Val{D}) where {D} = ntuple(i -> -(i * w[i + 1] / R) / R, Val(D))

@inline function derivatives(a::Model, z, ::Val{D}) where {D}
    D > 0 || throw(ArgumentError("Request at least one value."))
    v = _localjet(a, a.kernel, _parameter(a, z), Val(D))
    return _physical(v, a.scale, Val(D))
end
@inline (a::Model)(z) = first(derivatives(a, z, Val(1)))

# Expose the two independent dependency chains in the usual diagonal case.
@inline function (a::Model{<:PadeKernel})(z)
    t = _parameter(a, z)
    _needs_compensation(a, t) && return _finite(first(_localjet(a, a.kernel, t, Val(1))))
    m, n = a.m, a.n
    @inbounds begin
        p = a.p[m + 1] + zero(t)
        q = a.q[n + 1] + zero(t)
        for k in m:-1:(n + 1)
            p = muladd(t, p, a.p[k])
        end
        for k in n:-1:(m + 1)
            q = muladd(t, q, a.q[k])
        end
        for k in min(m, n):-1:1
            p = muladd(t, p, a.p[k])
            q = muladd(t, q, a.q[k])
        end
    end
    return _finite(p / _nonzero(q))
end

# Horner absolute majorants. A real multiply-add path costs at most 2
# roundings per degree. Use 8 for complex, and eps instead of eps/2 to
# cover rounding in the majorants themselves.
function _majorants(v, n, t, ::Val{D}) where {D}
    r = abs(t)
    h = ntuple(_ -> zero(abs(v[1]) + r), Val(D))
    for k in (n + 1):-1:1
        h = _extend(h, r, abs(v[k]), Val(D))
    end
    return h
end
function _gamma(e, k)
    k * e < 1 || throw(KernelFailure("Rounding bound exhausted. Increase precision."))
    return k * e / (1 - k * e)
end
function _ratio_error(v, q, ep, eq, e)
    lower = abs(q) - eq
    lower > 0 || throw(KernelFailure("Denominator unresolved. Increase precision or move away from the pole."))
    return (ep + abs(v) * eq) / lower + _gamma(e, 16) * abs(v)
end
# Error propagation in the triangular solve for the log derivative.
function _log_error(a, t, d::LogDensity{J}, e, cost) where {J}
    w = _logjet(a, t, Val(J))
    q = _horner(a.q, a.n, t, Val(J + 1))
    eq = _majorants(a.q, a.n, t, Val(J + 1)) .* _gamma(e, cost * a.n)
    errors = ntuple(_ -> zero(e), Val(J))
    for i in 1:J
        err = i * eq[i + 1]
        absolute = i * abs(q[i + 1])
        for j in 2:i
            k = i - j + 1
            err += (abs(q[j]) + eq[j]) * errors[k] + eq[j] * abs(w[k])
            absolute += abs(q[j]) * abs(w[k])
        end
        err += _gamma(e, cost * i) * absolute
        errors = Base.setindex(errors, _ratio_error(w[i], q[1], err, eq[1], e), i)
    end
    r = (errors[J] + _gamma(e, cost * (2J + 1)) * abs(w[J])) * abs(d.weight) / a.scale
    for i in 1:(J - 1)
        r = r * i / a.scale
    end
    n = length(d.entire) - 1
    return r + _gamma(e, cost * (n + 1)) * first(_majorants(d.entire, n, t, Val(1)))
end

function evaluation_error(a::Model, z)
    t = _parameter(a, z)
    T = promote_type(eltype(a.p), typeof(t))
    _isexact(T) && return zero(real(T))
    e = eps(real(T))
    cost = T <: Real ? 2 : 8
    if a.kernel isa TauKernel
        a.kernel.density isa LogDensity && return _log_error(a, t, a.kernel.density, e, cost)
        q, h, g = _horner(a.q, a.n, t, Val(3))
        b = _majorants(a.q, a.n, t, Val(3))
        eq, eh, eg = b .* _gamma(e, cost * a.n)
        w = h / _nonzero(q)
        ew = _ratio_error(w, q, eh, eq, e)
        d = a.kernel.density
        if d isa SimplePole
            return (ew + _gamma(e, 16) * abs(w)) * abs(d.residue) / a.scale
        end
        egq = _ratio_error(g / q, q, eg, eq, e)
        return (ew * (2abs(w) + ew) + 2egq + _gamma(e, 24) * (abs2(w) + 2abs(g / q))) / a.scale / a.scale
    end
    ep = _gamma(e, cost * a.m) * first(_majorants(a.p, a.m, t, Val(1)))
    a.kernel isa TaylorKernel && return ep
    eq = _gamma(e, cost * a.n) * first(_majorants(a.q, a.n, t, Val(1)))
    q = first(_horner(a.q, a.n, t, Val(1)))
    return _ratio_error(a(z), q, ep, eq, e)
end
