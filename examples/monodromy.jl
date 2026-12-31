# scripts/cap julia --project=. examples/monodromy.jl
# The solver sees only the differential equations and their singularities.
# The separate oracle uses the convergent ₂F₁ series and the Gauss connection
# coefficients (DLMF 15.10.21–22) in a Frobenius basis.
using PadeTaylor
using LinearAlgebra
using SpecialFunctions: gamma

function gauss_series(a, b, c, x)
    term = value = one(x)
    slope = zero(x)
    for k in 1:(2precision(x))
        term *= (a+k-1)*(b+k-1)*x / ((c+k-1)*k)
        value += term
        slope += k*term/x
        abs(k * term) < eps(x) && return value, slope
    end
    error("The reference series did not converge.")
end

function gauss_oracle(a, b, c, x)
    λ, δ = 1-c, c-a-b
    u, du = gauss_series(a, b, c, x)
    v, dv = gauss_series(a+λ, b+λ, 1+λ, x)
    S = [u x^λ*v; du x^λ*(dv + λ*v/x)]
    A = gamma(c)*gamma(δ)/(gamma(c-a)*gamma(c-b))
    B = gamma(c)*gamma(-δ)/(gamma(a)*gamma(b))
    A₂ = gamma(2-c)*gamma(δ)/(gamma(1-a)*gamma(1-b))
    B₂ = gamma(2-c)*gamma(-δ)/(gamma(a+λ)*gamma(b+λ))
    # S₀ = S₁ C. A positive circuit about 1 acts diagonally in S₁.
    S₁ = S / [A A₂; B B₂]
    M₀ = S * Diagonal([1, cispi(2λ)]) / S
    M₁ = S₁ * Diagonal([1, cispi(2δ)]) / S₁
    return M₀, M₁
end

function show_monodromy(T)
    α = 2//7
    γ = lasso(one(T), 0)
    logeq = ODE((z,u) -> 1/z; order=1)
    p = liftpath(logeq, γ, zero(T); punctures=[0])
    A = p.atlas
    q = liftpath(A, γ)
    println("log, ", length(A), " charts, ", length(nerve(A)), " edges, ",
            length(q.walk), " charts in replay, ", q.sheet)
    println("  return     ", only(q.state), "    exact ", 2T(π)*im)
    println("  defect     ", abs(only(q.state) - 2T(π)*im), "    endpoints ",
            overlap_status(A, 1, length(A)))
    unfolded = pullback(inv(LogCoordinate()), q)
    logerr = maximum(abs(unfolded(t*im) - t*im) for t in range(zero(T), 2T(π), length=101))
    println("  log(exp ζ) on the lift, max error on [0,2πi]  ", logerr)

    power = ODE((z,u) -> α*u/z; order=1)
    m = only(monodromy_matrix(power, γ; punctures=[0]))
    println("z^(2/7)     ", m, "    exact ", cispi(2T(α)))
    println("  error      ", abs(m - cispi(2T(α))))

    a, b, c = 1//6, 1//3, 4//5
    x = one(T)/2
    gauss = ODE((z,u,v) -> (a*b*u - (c-(1+a+b)*z)*v)/(z*(1-z)); order=2)
    reference = gauss_oracle(T(a), T(b), T(c), x)
    matrices = map(0:1) do z
        M = monodromy_matrix(gauss, lasso(x, z); punctures=[0,1])
        println("Gauss M", z, "    ", M)
        println("  Gamma      ", reference[z+1])
        println("  max error  ", maximum(abs, M-reference[z+1]))
        return M
    end
    println("  commutator norm  ", norm(prod(matrices) - prod(reverse(matrices))))
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    show_monodromy(Float64)
    setprecision(256) do
        show_monodromy(BigFloat)
    end
end
