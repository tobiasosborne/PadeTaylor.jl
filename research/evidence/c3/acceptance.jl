include("cases.jl")

function wp_run(t, c, C)
    r = c
    f = setprecision(384) do
        wp_jet(BigFloat(c), BigFloat(r), 30, C)
    end
    j = LocalJet(t.(f), c, r)
    h = build(TauKernel(DoublePole()), j)
    p = build(PadeKernel(15, 15), j)
    @assert !h.suspect
    function pole(a)
        poles = filter(x -> !x.spurious && !x.unresolved && x.multiplicity == 2, singularities(a))
        @assert !isempty(poles)
        return abs(first(poles).location)
    end
    pt, pp = pole(h), pole(p)
    err = zeros(2, 5)
    for (i, ρ) in pairs((0.5, 1.0, 1.25, 1.5, 2.0)),l in 0:11
        z = c + ρ * r * cispi(t(2l + 1) / 12)
        y = setprecision(384) do
            first(wp_value(reference(z), C))
        end
        for (k, a) in pairs((p, h))
            err[k, i] = max(err[k, i], metric(a(z), y))
        end
    end
    println(t, " ", fmt(c), " ", p.m, "/", p.n, " ", h.n, " ", fmt(pp), " ", fmt(pt), " ", fmt.(err[1, :]), " ", fmt.(err[2, :]))
    return Float64[err[1, 2], err[2, 2], err[2, 3], pp, pt]
end

function sweep(C)
    f = wp_jet(BigFloat(1), BigFloat(1), 60, C)
    println("N Float64 256bit difference pivot_ratio effective_n")
    for N in 16:2:60
        k = PadeKernel(N ÷ 2, N ÷ 2)
        p = build(k, Float64.(f))
        q = build(k, f)
        dif = zeros(3)
        for l in 0:11
            z = cispi((2l + 1) / 12)
            y = first(wp_value(1 + big(z), C))
            w, v = p(z), q(big(z))
            dif = max.(dif, (metric(w, y), metric(v, y), metric(w, v)))
        end
        println(join((N, fmt.(dif)..., fmt(p.condition), p.n), " "))
    end
    return
end

function tau_growth(C)
    f = wp_jet(BigFloat(1), BigFloat(1), 30, C)
    a = build(TauKernel(DoublePole()), f)
    # Fit the type using only coefficients up to order 24. Cauchy's
    # estimate optimised in the contour radius gives (2eB/k)^(k/2).
    B = maximum(i -> i * abs(a.q[i + 1])^(BigFloat(2) / i) / (2exp(big(1))), 18:24)
    k = a.n + 1
    return println(
        "tau order-two B ", fmt(B), " Cauchy leading term (before quotient conditioning) ",
        fmt.([k * (k - 1) * (2exp(big(1)) * B / k)^(BigFloat(k) / 2) * ρ^(k - 2) for ρ in (0.5, 1, 1.25, 1.5, 2)])
    )
end

function run_study()
    C = setprecision(384) do
        wp_coefficients()
    end
    println("field centre Padé tauDegree PadéPole tauPole Padé[.5 1 1.25 1.5 2] tau[.5 1 1.25 1.5 2]")
    for T in (Float64, BigFloat)
        worst = reduce((a, b) -> max.(a, b), [wp_run(T, T(i) / 10, C) for i in 6:10])
        println("worst ", T, " ", fmt.(worst))
        @assert all(worst .<= [1.0e-11, 1.0e-13, 1.0e-11, 1.0e-10, 1.0e-14])
    end
    tau_growth(C)
    return sweep(C)
end
setprecision(run_study, 256)
