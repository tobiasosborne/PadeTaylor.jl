include("cases.jl")

# Quadratic comparator. Divide t^(N+1) by f and carry the multiplier
# of f through the same leading-term cancellations. No pivot search.
function euclid!(buf, v, m)
    x, y, a, b = buf
    for z in buf
        fill!(z, 0)
    end
    N = length(v) - 1
    x[N + 2] = 1
    copyto!(y, 1, v, 1, N + 1)
    b[1] = 1
    i, j = N + 1, N
    return @inbounds while true
        while j >= 0 && iszero(y[j + 1])
            j -= 1
        end
        j <= m && return y, b
        if i < j
            x, y, a, b = y, x, b, a
            i, j = j, i
            continue
        end
        c = x[i + 1] / y[j + 1]
        x[i + 1] = 0
        for k in 0:(j - 1)
            x[k + i - j + 1] -= c * y[k + 1]
        end
        for k in 0:(N + 1 - (i - j))
            a[k + i - j + 1] -= c * b[k + 1]
        end
        i -= 1
        while i >= 0 && iszero(x[i + 1])
            i -= 1
        end
        if i < j
            x, y, a, b = y, x, b, a
            i, j = j, i
        end
    end
end
# Reference cost of the problem on a normal diagonal. Ordinary pivoted
# elimination with one right hand side, then the numerator convolution.
# No neighbouring entries, balance, rank handling or error estimator.
function bare!(A, p, q, f)
    n = length(q) - 1
    @inbounds begin
        for j in 1:n
            for i in 1:n
                A[i, j] = f[n + j - i + 1]
            end
            A[n + 1, j] = -f[n + j + 1]
        end
        for i in 1:n
            r = i
            for j in (i + 1):n
                abs(A[i, j]) > abs(A[i, r]) && (r = j)
            end
            if r != i
                for l in i:(n + 1)
                    A[l, i], A[l, r] = A[l, r], A[l, i]
                end
            end
            for j in (i + 1):n
                c = A[i, j] / A[i, i]
                @simd for l in (i + 1):(n + 1)
                    A[l, j] -= c * A[l, i]
                end
            end
        end
        for i in n:-1:1
            s = A[n + 1, i]
            for j in (i + 1):n
                s -= q[j + 1] * A[j, i]
            end
            q[i + 1] = s / A[i, i]
        end
        q[1] = 1
        for i in 1:(n + 1)
            s = f[i]
            for j in 2:i
                s += q[j] * f[i - j + 1]
            end
            p[i] = s
        end
    end
    return p[1] + q[n + 1]
end

function performance()
    C = wp_coefficients()
    f = Float64.(wp_jet(big(1.0), big(1.0), 30, C))
    buf = ntuple(_ -> zeros(32), 4)
    k = PadeKernel(15, 15)
    ws = KernelWorkspace(Float64, 30)
    println("centre maxErr eliminator maxErr Euclid")
    for c in (0.6, 0.7, 0.8, 0.9, 1.0, 1.3)
        f = Float64.(wp_jet(big(c), big(c), 30, C))
        a = build!(ws, k, f)
        p, q = euclid!(buf, f, 15)
        errors = zeros(2)
        for j in 0:11
            z = cispi((2j + 1) / 12)
            y = first(wp_value(big(c) * (1 + big(z)), C))
            errors = max.(errors, (metric(a(z), y), metric(evalpoly(z, p) / evalpoly(z, q), y)))
        end
        println(c, " ", join(fmt.(errors), " "))
    end
    println("order 30 split, polished")
    a = build!(ws, k, Float64.(wp_jet(big(1.0), big(1.0), 30, C)))
    r = PadeTaylor._roots(a.q[1:(a.n + 1)], KernelTolerance(Float64), 0.0)
    println(fmt(abs(r[1].z - r[2].z)), " ", fmt(abs(1 + first(singularities(a)).location)))
    for T in (Float64, ComplexF64)
        measure(KernelWorkspace(T, 30), k, T.(f), T(0.25))
    end
    return
end
function measure(ws, k, f, z)
    a = build!(ws, k, f)
    derivatives(a, z, Val(3))
    p = errorprofile(a)
    bytes = (@allocated(build!(ws, k, f)), @allocated(a(z)), @allocated(derivatives(a, z, Val(3))), @allocated(p(abs(z))))
    return println(eltype(f), " bytes build/read/derivatives/profile ", bytes)
end

if abspath(PROGRAM_FILE) == @__FILE__
    performance()
end
