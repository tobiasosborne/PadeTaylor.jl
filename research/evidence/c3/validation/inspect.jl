include("holdout.jl")

function inspect()
    u = painleve_data(true, 384)
    R = big(3) / 8
    v = [u[i + 1] * R^i for i in 0:31]
    p = build(PadeKernel(15, 15), v)
    actual = abs(sum(p.q[i + 1] * v[32 - i] for i in 0:p.n))
    println("PII Padé spread / first error coefficient ", fmt(p.profile.tail / p.profile.h^31 / actual))
    v = ones(BigFloat, 33)
    v[3] = 0
    for i in 3:32
        v[i + 1] = v[i - 2] / (i * (i - 1))
    end
    t = build(TaylorKernel(), v[1:31])
    println("Airy estimated power ", t.profile.power, " actual first omitted nonzero 31, magnitudes ", fmt.(abs.(v[30:33])))
    c = [iseven(i) ? BigFloat((-1)^(i ÷ 2) * big(3)^i) / factorial(big(i)) : big(0.0) for i in 0:30]
    a = build(PadeKernel(15, 15), Float64.(c))
    println("cos(3z) Padé minimum estimate / eps ", fmt(a.profile(0.0) / eps()))
    y = [i % 4 == 0 ? big(3.0)^(i ÷ 2) / factorial(big(i ÷ 2)) : big(0.0) for i in 0:48]
    a = build(TauKernel(SimplePole(1)), y[1:31])
    b = build(TauKernel(SimplePole(1)), y)
    println("cosh(3z²) omitted tau terms 32:36 ", fmt.(abs.(b.q[33:37])))
    println("first power forecast ", a.profile.power, " amplitude ", fmt(a.profile.tail / a.profile.h^a.profile.power))
    l = [i in (1, 4, 16) ? big(2.0)^(-i) : big(0.0) for i in 0:30]
    println("lacunary4 Taylor power ", build(TaylorKernel(), l).profile.power, " actual 64")
    for n in (30, 36, 42, 48, 54, 60)
        f = wp_jet(big(1.0), big(1.0), n, WP)
        a = build(PadeKernel(n ÷ 2, n ÷ 2), Float64.(f))
        rng = MersenneTwister(20261231)
        e, x = Float64[], Float64[]
        for _ in 1:1000
            t = 1.5rand(rng) * cispi(2rand(rng))
            push!(x, abs(a(t) - wp(1 + exact(t))))
            push!(e, a.profile(t))
        end
        println("wp N=", n, " coverage ", count(x .<= 10e) / 10, " median ratio ", fmt(quantile_sample(e, 0.5) / quantile_sample(x, 0.5)))
    end
    return
end
setprecision(inspect, 256)
