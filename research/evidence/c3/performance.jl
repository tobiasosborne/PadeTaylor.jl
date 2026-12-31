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
@noinline function trial(f, N)
    s = 0.0
    started = time_ns()
    for i in 1:N
        s += f(i)
    end
    return (time_ns() - started) / N, s
end
function ns(f, N = 2000)
    trial(f, N)
    a = [trial(f, N) for _ in 1:11]
    @assert all(x -> isfinite(last(x)), a)
    return minimum(first, a)
end

# Latency of a dependent operation, measured over a long chain.
@noinline function latency(f, x, n)
    for i in 1:n
        x = f(x)
    end
    return x
end
# Independent operations in the elimination updates can overlap.
@noinline function throughput!(f, x, y, z)
    @inbounds @simd for i in eachindex(x)
        x[i] = f(x[i], y[i], z[i])
    end
    return x[1]
end
function floor_costs()
    n = 1024
    x, y, z = fill(0.5, n), fill(1 - 2.0^-30, n), fill(2.0^-30, n)
    fma = ns(i -> latency(t -> muladd(t, 0.75, 0.125), 1 + i / n, n), 500) / n
    div = ns(i -> latency(t -> 0.75 / t, 1 + i / n, n), 500) / n
    tfma = ns(i -> throughput!(muladd, x, y, z), 500) / n
    fill!(x, 1.0)
    tdiv = ns(i -> throughput!((a, b, c) -> b / a, x, y, z), 500) / n
    # jth column (one based) has j-1 pivot eliminations. Each updates
    # n rows and l witness coefficients. Include the two profile neighbours.
    products(n) = sum(n + l for j in 2:(n + 1) for l in 1:(j - 1))
    M = sum(products, 14:16) + sum(1:16)
    D = sum(n -> n * (n + 1) ÷ 2, 14:16) + 16
    println("primitive ns (dependent muladd, /, streaming muladd, /) ", fmt.((fma, div, tfma, tdiv)))
    println("counts build ", M, " multiply-subtracts and ", D, " divisions; eval 30 muladds in two chains + 1 division")
    return M * tfma + D * tdiv, max(15fma, 30tfma) + div
end

function costs(ws, k, f, buf)
    a = build!(ws, k, f)
    t = ns(i -> build!(ws, k, f).q[2])
    s = ns(i -> first(euclid!(buf, f, 15))[1])
    # Serial reads. Feed the previous value back as a local coordinate
    # to prevent the processor overlapping independent calls.
    v = ns(i -> latency(x -> a(x) / 8, i * 2.0^-14, 256), 1000) / 256
    return t, s, v
end
function performance()
    C = wp_coefficients()
    f = Float64.(wp_jet(big(1.0), big(1.0), 30, C))
    buf = ntuple(_ -> zeros(32), 4)
    k = PadeKernel(15, 15)
    ws = KernelWorkspace(Float64, 30)
    b, e = floor_costs()
    t, s, v = costs(ws, k, f, buf)
    println("build ns, floor, ratio ", fmt.((t, b, t / b)))
    println("read ns, floor, ratio ", fmt.((v, e, v / e)))
    println("Euclid build (without profile) ns ", fmt(s))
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
