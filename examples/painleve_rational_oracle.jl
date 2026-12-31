# scripts/cap julia --project=lib/Painleve examples/painleve_rational_oracle.jl
using Painleve
import Nemo

function check_polynomial(name, family, args...)
    p = family(args...)
    @assert p == family(args...; method = :determinant)
    roots = isolate_roots(p)
    diameter = maximum(z -> 2 * Float64(Nemo.radius(real(z)) + Nemo.radius(imag(z)), RoundUp), roots; init = 0.0)
    println(name, "  degree=", Nemo.degree(p), "  separated roots=", length(roots),
            "  max box diameter ≤ ", diameter)
end

function check_solution(name, solve, args...)
    solution = solve(args...)
    @assert solution.value == solve(args...; method = :determinant).value
    @assert iszero(rational_residual(solution))
    println(name, "  exact ODE residual zero  reduced denominator degree=",
            Nemo.degree(denominator(solution.value)))
end

check_polynomial("P II Yablonskii–Vorob’ev Q₃₀", yablonskii_vorobev, 30)
check_polynomial("P III Umemura T₉", umemura_iii, 9, 3//7)
check_polynomial("P IV generalized Hermite H₂₀,₂₀", generalized_hermite, 20, 20)
check_polynomial("P IV Okamoto Q₂₁,₀", okamoto, 20)
check_polynomial("P V Umemura T₉", umemura_v, 9, 3//7)
check_polynomial("P VI Umemura T₉ (algebraic hierarchy)", umemura_vi, 9, 2//3, 3//7)
check_polynomial("P VI shifted Jacobi (rational hierarchy)", jacobi_vi, 24)

check_solution("P II n=30", rational_pii, 30)
check_solution("P III n=8", rational_piii, 8, 3//7)
check_solution("P IV Hermite m=n=20", rational_piv_hermite, 20, 20)
check_solution("P IV Okamoto n=19", rational_piv_okamoto, 19)
check_solution("P V n=8", rational_pv, 8, 3//7)
check_solution("P VI n=24", rational_pvi, 24)
