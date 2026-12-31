# scripts/cap julia --project=. examples/puiseux.jl
# Local equations at finite ramification, at a singular plane point and
# at infinity. The oracles use closed-form y or the original homogeneous
# quartic and the genus formula, independent of the implicit recurrences.
using PadeTaylor

function compare_places(name, C, genus_oracle, t, oracle)
    points = branchpoints(C, BigFloat; include_infinity = true)
    ram, worst = 0, zero(BigFloat)
    for a in points
        hs = puiseux(C, a; order = 112)
        @assert sum(ramification, hs) == ydegree(C)
        for h in hs
            ram += ramification(h) - 1
            x, y = from_local(h.coordinate, t), localvalue(h, t)
            worst = max(worst, oracle(a, t, x, y))
        end
    end
    genus = 1 - ydegree(C) + ram // 2
    println(name, "    branch values ", length(points), "    genus ", Int(genus),
            " (formula ", genus_oracle, ")    max relative error ", round(worst; sigdigits = 4))
    @assert genus == genus_oracle && worst < big"1e-100"
end

function puiseux_example()
    t = (2 + im) / BigFloat(64)
    # The chosen seventh roots at 0, 1 and infinity all have leading coefficient 1.
    K = AlgebraicCurve((0, 7) => 1, (1, 0) => -1, (2, 0) => 2, (3, 0) => -1)
    function klein(a, t, x, y)
        ref = if a == 1
            t^2 * (1 + t^7)^(1//7)
        else
            (iszero(a) ? t : t^(-3)) * (1 - t^7)^(2//7)
        end
        return abs(y / ref - 1)
    end
    compare_places("Klein, cyclic", K, 3, t, klein)
    Q = AlgebraicCurve((3, 1) => 1, (0, 3) => 1, (1, 0) => 1)
    function quartic(a, t, x, y)
        return abs(x^3*y + y^3 + x) / (abs(x^3*y) + abs(y^3) + abs(x))
    end
    compare_places("Klein, plane ", Q, 3, t, quartic)

    for m in (4, 6, 11)
        F = AlgebraicCurve((0, m) => 1, (m, 0) => 1, (0, 0) => -1)
        function fermat(a, t, x, y)
            # All the m roots of the closed form, independent of the choice of t.
            root = exp(log(1 - x^m) / m)
            return minimum(k -> abs(y / (root * cispi(2BigFloat(k) / m)) - 1), 0:(m-1))
        end
        compare_places("Fermat, d=$m  ", F, (m - 1)*(m - 2)÷2, t, fermat)
    end
end

setprecision(puiseux_example, BigFloat, 448)
