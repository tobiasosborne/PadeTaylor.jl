# Numerical tables of the Painlevé transcendents, as Markdown and CSV in docs/tables.
#
#     julia -t 12 --project=lib/Painleve examples/tables.jl [name …]
#
# The values come from the library. Every printed number is then compared with an oracle that has no code in common with the charts: Fredholm
# determinants of the Airy kernel, the entire τ function of P I from its own recurrence, the exact roots of polynomials over ℚ, and closed formulae.
# The script fails if a printed digit is not the rounded digit of the oracle, up to one unit of the last place. Names: see the end.

using Painleve, PadeTaylor, Printf, LinearAlgebra
import Nemo
include("oracles/airy_fredholm.jl")
include("oracles/tritronquee.jl")

const OUT = joinpath(@__DIR__, "..", "docs", "tables")
const BITS = 256

# --- Digits ---------------------------------------------------------------------

# x to d significant digits, or with the last digit at 10^-d if `fixed`
function digits_of(x::Real, d; fixed = false)
    iszero(x) && return "0"
    x = BigFloat(x)
    e = floor(Int, log10(abs(x)))
    places = fixed ? d : d - 1 - e
    n = round(BigInt, abs(x) * big(10.0)^places)
    !fixed && ndigits(n) > d && (places -= 1; e += 1; n = round(BigInt, abs(x) * big(10.0)^places))
    sign = x < 0 ? "-" : ""
    s = string(n)
    if -5 <= e < d || fixed
        places <= 0 && return sign * s * "0"^(-places)
        s = lpad(s, places + 1, '0')
        return sign * s[1:(end - places)] * "." * s[(end - places + 1):end]
    end
    return sign * s[1:1] * "." * s[2:end] * "e" * string(e)
end
unit(s) = (m = match(r"^-?(\d+)\.?(\d*)(?:e(-?\d+))?$", s); big(10.0)^(-length(m[2]) + (isnothing(m[3]) ? 0 : parse(Int, m[3]))))
const WORST = Ref(0.0)
# The printed digits of x, which the oracle's w has to confirm
function checked(x, w, d; fixed = false)
    s = digits_of(x, d; fixed)
    off = s == "0" ? Float64(abs(w) * big(10.0)^d) : Float64(abs(parse(BigFloat, s) - w) / unit(s))
    off <= 1 || error("$s is printed, and the oracle has $(Float64(w)): off by $off units of the last place.")
    WORST[] = max(WORST[], off)
    return s
end

# --- Files ------------------------------------------------------------------------

struct Table
    name::String
    title::String
    text::String
    header::Vector{String}
    rows::Vector{Vector{String}}
end
function write_table(t::Table, seconds)
    mkpath(OUT)
    open(joinpath(OUT, t.name * ".csv"), "w") do io
        println(io, join(replace.(t.header, r"[`,]" => ""), ","))
        foreach(r -> println(io, join(r, ",")), t.rows)
    end
    open(joinpath(OUT, t.name * ".md"), "w") do io
        println(io, "# ", t.title, "\n\n", strip(t.text), "\n\nAlso as [CSV]($(t.name).csv). Made by `examples/tables.jl $(t.name)`.\n")
        println(io, "| ", join(t.header, " | "), " |\n|", "---:|"^length(t.header))
        foreach(r -> println(io, "| ", join(r, " | "), " |"), t.rows)
    end
    @printf("%-26s %4d rows, at most %.2f units of the last place off the oracle, %.0f s\n", t.name, length(t.rows), WORST[], seconds)
    WORST[] = 0
end
const TABLES = Pair{String, Any}[]
table(f, name) = push!(TABLES, name => f)
in_tasks(f, xs) = fetch.(map(x -> Threads.@spawn(f(x)), collect(xs)))

# --- Values on the real line --------------------------------------------------------

const AIRY_TEXT = "Every digit is confirmed by the Fredholm determinant of the Airy kernel, `q² = -(log det(1 - k²K))″` with the sign from its resolvent (Tracy and Widom 1994, Bornemann 2010)."
function airy_rows(u, k, xs)
    u(big(first(xs))), u(big(last(xs)))
    return in_tasks(xs) do x
        w = airy_fredholm(big(x); kappa = k)
        v = derivatives(u, big(x), Val(2))
        [string(x), checked(v[1], w.q, 20), checked(v[2], w.dq, 20)]
    end
end
table("hastings-mcleod") do
    Table("hastings-mcleod", "The Hastings–McLeod solution of Painlevé II",
        "`q″ = xq + 2q³` with `q ~ Ai(x)` as `x → +∞` and `q ~ √(-x/2)` as `x → -∞`, to 20 digits. In the library: `hastings_mcleod()`.\n\n$AIRY_TEXT",
        ["x", "q(x)", "q′(x)"], airy_rows(hastings_mcleod(; T = BigFloat), 1, -10:0.25:10))
end
table("ablowitz-segur") do
    rows = mapreduce(vcat, (0.25, 0.5, 0.75)) do k
        map(r -> [string(k); r], airy_rows(ablowitz_segur(k; T = BigFloat), k, -10:0.5:5))
    end
    Table("ablowitz-segur", "Ablowitz–Segur solutions of Painlevé II",
        "`q″ = xq + 2q³` with `q ~ k Ai(x)` as `x → +∞`, to 20 digits. In the library: `ablowitz_segur(k)`.\n\n$AIRY_TEXT", ["k", "x", "q(x)", "q′(x)"], rows)
end
const P1 = Ref{Any}(nothing)
p1_oracle() = isnothing(P1[]) ? (P1[] = TritronqueeOracle.reference(; bits = BITS, radius = 12)) : P1[]
const P1_TEXT = "Every digit is confirmed by the Taylor series of the entire function `τ`, `u = -(log τ)″`, whose start comes from the series at infinity with proved bounds (`examples/oracles/tritronquee.jl`)."
table("pi-tritronquee") do
    u, ref = pi_tritronquee(; T = BigFloat), p1_oracle()
    rows = in_tasks(-10:0.25:10) do x
        w = TritronqueeOracle.state(ref, big(x))
        v = derivatives(u, complex(big(x)), Val(2))
        [string(x), checked(real(v[1]), real(w[1]), 20), checked(real(v[2]), real(w[2]), 20)]
    end
    Table("pi-tritronquee", "The tritronquée solution of Painlevé I on the real line",
        "`u″ = 6u² - z` with `u ~ -√(z/6)` in the sector `|arg z| < 4π/5`, to 20 digits. It has poles on the negative real axis, listed in [its table of poles](pi-tritronquee-poles.md). In the library: `pi_tritronquee()`.\n\n$P1_TEXT",
        ["z", "u(z)", "u′(z)"], rows)
end

# --- Poles and zeros ------------------------------------------------------------------

upper(fs, n) = first(sort!(filter(f -> imag(f.location) > -1e-20, fs); by = f -> abs(f.location)), n)
table("pi-tritronquee-poles") do
    u, ref = pi_tritronquee(; T = BigFloat), p1_oracle()
    cover!(u, Box(big(-12.0), big(2.0), big(-0.5), big(12.0)))
    rows = in_tasks(enumerate(filter(f -> abs(f.location) < 11.5, upper(poles(u), 60)))) do (k, f)
        p = f.location
        w = TritronqueeOracle.pole(ref, p)
        [string(k), checked(real(p), real(w), 20), checked(abs(imag(p)) < 1e-25 ? big(0.0) : imag(p), imag(w), 20), "1"]
    end
    Table("pi-tritronquee-poles", "Poles of the tritronquée solution of Painlevé I",
        "All poles `p` of `pi_tritronquee()` with `|p| < 11.5` and `Im p ≥ 0`, in the order of `|p|`, to 20 digits. The others are their conjugates. Each is double with no residue, `u = 1/(z - p)² + p/10 (z - p)² + …`, and the last column is the coefficient of `1/(z - p)²`.\n\nEvery digit is confirmed by a zero of `τ`. $P1_TEXT",
        ["#", "Re p", "Im p", "leading"], rows)
end
table("pi-tritronquee-zeros") do
    u, ref = pi_tritronquee(; T = BigFloat), p1_oracle()
    cover!(u, Box(big(-12.0), big(2.0), big(-0.5), big(12.0)))
    rows = in_tasks(enumerate(filter(f -> abs(f.location) < 11.5, upper(zeros(u), 200)))) do (k, f)
        z = f.location
        w = setprecision(BigFloat, BITS) do
            y = Complex{BigFloat}(z)
            for _ in 1:6
                s = TritronqueeOracle.state(ref, y)
                y -= s[1] / s[2]
            end
            y, TritronqueeOracle.state(ref, y)[2]
        end
        v = derivatives(u, z, Val(2))[2]
        [string(k), checked(real(z), real(w[1]), 20), checked(abs(imag(z)) < 1e-25 ? big(0.0) : imag(z), imag(w[1]), 20), checked(real(v), real(w[2]), 15), checked(abs(imag(v)) < 1e-25 ? big(0.0) : imag(v), imag(w[2]), 15)]
    end
    Table("pi-tritronquee-zeros", "Zeros of the tritronquée solution of Painlevé I",
        "All zeros `z₀` of `pi_tritronquee()` with `|z₀| < 11.5` and `Im z₀ ≥ 0`, in the order of `|z₀|`, to 20 digits, with `u′(z₀)` to 15. The others are their conjugates.\n\n$P1_TEXT",
        ["#", "Re z₀", "Im z₀", "Re u′(z₀)", "Im u′(z₀)"], rows)
end
# q at a complex point from the determinant, and Newton for 1/q or q
function airy_newton(z, k, inverse)
    y = Complex{BigFloat}(z)
    for _ in 1:3
        w = airy_fredholm(y; kappa = k, n = 140)
        y += inverse ? w.q / w.dq : -w.q / w.dq
    end
    return y
end
table("hastings-mcleod-poles") do
    u = hastings_mcleod(; T = BigFloat)
    cover!(u, Box(big(-5.0), big(5.0), big(1.0), big(7.5)))
    rows = setprecision(BigFloat, 200) do
        in_tasks(enumerate(filter(f -> abs(f.location) < 7, upper(poles(u), 60)))) do (k, f)
            p = f.location
            # From a point at the distance 1/1000, where the determinant is not small
            w = airy_newton(p + big(1) / 1000, 1, true)
            [string(k), checked(real(p), real(w), 18), checked(imag(p), imag(w), 18), string(round(Int, real(f.residue)))]
        end
    end
    Table("hastings-mcleod-poles", "Poles of the Hastings–McLeod solution",
        "All poles `p` of `hastings_mcleod()` with `|p| < 7` and `Im p > 0`, in the order of `|p|`, to 18 digits, with their residues. The others are their conjugates. None is real.\n\n$AIRY_TEXT",
        ["#", "Re p", "Im p", "residue"], rows)
end

# --- Tracy and Widom --------------------------------------------------------------------

# F and its derivative for β = 1, 2, 4 from det(1 ∓ V), V(x, y) = Ai((x + y)/2 + s)/2 on (0, ∞), with BigFloat Airy functions
function tw_oracle(s; n = 110)
    return setprecision(BigFloat, 200) do
        far = 2 * max(big(18.0) - s, big(8.0))
        t, r = _airy_rule(n) # square roots of the weights on [0, 1]
        x, w = far .* t, sqrt(far) .* r
        R = Nemo.ArbField(200)
        ai = Dict{Int, NTuple{2, BigFloat}}()
        A, D = Matrix{BigFloat}(undef, n, n), Matrix{BigFloat}(undef, n, n)
        for j in 1:n, i in 1:j
            y = R((x[i] + x[j]) / 2 + s)
            A[i, j] = A[j, i] = w[i] * w[j] * BigFloat(Nemo.airy_ai(y)) / 2
            D[i, j] = D[j, i] = w[i] * w[j] * BigFloat(Nemo.airy_ai_prime(y)) / 2
        end
        a, b = lu(I - A), lu(I + A)
        f, g = det(a), det(b)
        df, dg = -f * LinearAlgebra.tr(a \ D), g * LinearAlgebra.tr(b \ D)
        ((f, df), (f * g, df * g + f * dg), ((f + g) / 2, (df + dg) / 2))
    end
end
table("tracy-widom") do
    F = tracy_widom.((1, 2, 4))
    rows = in_tasks(-8:0.1:4) do s
        w = tw_oracle(big(round(Int, 10s)) / 10)
        x = Float64(s)
        row = [string(round(x; digits = 1))]
        δ = s - big(round(Int, 10s)) / 10 # the argument of the library is rounded
        for β in 1:3
            push!(row, checked(F[β](x) - δ * F[β]'(x), w[β][1], 13), checked(F[β]'(x), w[β][2], 13))
        end
        row
    end
    Table("tracy-widom", "The Tracy–Widom distributions",
        "The distribution functions `F_β` of the largest eigenvalue of a random matrix in the limit of large size, for `β = 1` (real symmetric), `2` (Hermitian) and `4` (quaternionic self-dual), and their densities, to 13 digits. Some authors write `F₄(x)` for `F₄(√2 x)` here. In the library: `F = tracy_widom(β)`, `F(x)`, `F'(x)`. " *
        "See also [the moments and quantiles](tracy-widom-moments.md).\n\nEvery digit is confirmed by `F₁ = det(1 - V)`, `F₂ = det(1 - V) det(1 + V)`, `F₄ = (det(1 - V) + det(1 + V))/2` with `V(x, y) = Ai((x + y)/2 + s)/2` on `(0, ∞)` (Ferrari and Spohn 2005, Bornemann 2010).",
        ["x", "F₁(x)", "F₁′(x)", "F₂(x)", "F₂′(x)", "F₄(x)", "F₄′(x)"], rows)
end
table("tracy-widom-moments") do
    # The density of the oracle on a grid: the trapezium rule is exact to all digits for so smooth a decay.
    h = big(1) / 8
    grid = collect(big(-12.0):h:big(26.0))
    w = in_tasks(tw_oracle, grid)
    F = tracy_widom.((1, 2, 4))
    want = map(1:3) do β
        m = [h * sum(x^k * v[β][2] for (x, v) in zip(grid, w)) for k in 0:4]
        c(k) = h * sum((x - m[2])^k * v[β][2] for (x, v) in zip(grid, w))
        (m[2], c(2), c(3) / c(2)^(big(3) / 2), c(4) / c(2)^2 - 3)
    end
    rows = [[name; [checked(f(F[β]), want[β][k], 14) for β in 1:3]] for (k, (name, f)) in enumerate(("mean" => mean, "variance" => var, "skewness" => skewness, "excess kurtosis" => kurtosis))]
    ps = ("0.001", "0.01", "0.05", "0.1", "0.25", "0.5", "0.75", "0.9", "0.95", "0.99", "0.999")
    append!(rows, in_tasks(ps) do p
        q = parse(BigFloat, p)
        row = ["quantile $p"]
        for β in 1:3
            x = big(q < 0.5 ? quantile(F[β], Float64(q)) : quantile(F[β]; upper = Float64(1 - q)))
            y = x
            for _ in 1:2
                v = tw_oracle(y)[β]
                y -= (v[1] - q) / v[2]
            end
            push!(row, checked(x, y, 14))
        end
        row
    end)
    Table("tracy-widom-moments", "Moments and quantiles of the Tracy–Widom distributions",
        "To 14 digits. For `F₄(√2 x)`, which some authors call `F₄(x)`, divide the mean and the quantiles by `√2` and the variance by 2. In the library: `mean`, `var`, `skewness`, `kurtosis` and `quantile` of `tracy_widom(β)`.\n\nEvery digit is confirmed by integrals over the densities from Fredholm determinants, and by Newton's method for the determinant.",
        ["", "β = 1", "β = 2", "β = 4"], rows)
end

# --- Constants ------------------------------------------------------------------------------

table("constants") do
    u, ref = pi_tritronquee(; T = BigFloat), p1_oracle()
    q = hastings_mcleod(; T = BigFloat)
    rows = Vector{String}[]
    w = TritronqueeOracle.state(ref, big(0.0))
    v = derivatives(u, complex(big(0.0)), Val(2))
    push!(rows, ["`u(0)`, tritronquée of P I", checked(real(v[1]), w[1], 30)], ["`u′(0)`", checked(real(v[2]), w[2], 30)])
    cover!(u, Box(big(-3.0), big(0.0), big(-0.5), big(0.5)))
    p = upper(poles(u), 1)[1].location
    push!(rows, ["its first pole", checked(real(p), TritronqueeOracle.published_poles()[1], 30)])
    a = airy_fredholm(big(0.0); n = 140)
    v = derivatives(q, big(0.0), Val(2))
    push!(rows, ["`q(0)`, Hastings–McLeod", checked(v[1], a.q, 30)], ["`q′(0)`", checked(v[2], a.dq, 30)])
    for k in (1 // 4, 1 // 2, 3 // 4)
        s = ablowitz_segur(k; T = BigFloat)
        a = airy_fredholm(big(0.0); kappa = k, n = 140)
        v = derivatives(s, big(0.0), Val(2))
        push!(rows, ["`q(0)`, Ablowitz–Segur, `k = $(Float64(k))`", checked(v[1], a.q, 30)], ["`q′(0)`", checked(v[2], a.dq, 30)])
    end
    Table("constants", "Values of the named solutions at the origin",
        "To 30 digits, confirmed by the oracles of the other tables. The first pole is that of Costin and Dunne, arXiv:2009.01962, (64).", ["", "value"], rows)
end
# The two waves of q at -x, read off the state there, which comes from the determinant: d and the phase in q(-x) ~ d x^(-1/4) cos(2/3 x^(3/2) - 3/4 d² log x + φ)
function waves_of(k; x = big(20.0), order = 14)
    w = airy_fredholm(-x; kappa = k)
    Painleve.@with Painleve.ESTIMATED => true begin
        K = Nemo.AcbField(BITS)
        T = 2x * sqrt(x) / 3
        W, V = x^(1 // 4) * w.q, (w.q / 4x - w.dq) / x^(1 // 4)
        goal = (K(W - im * V) / 2, K(W + im * V) / 2)
        function residual((a, b), n)
            y, z = Painleve._wave_tail(Painleve._wave_rows(a, b, K(0), n, 1), 2a * b, K(T), 1; centered = true)
            return ((y - K(im) * z) / 2, (y + K(im) * z) / 2) .- goal
        end
        u, v = Painleve._invert_waves(residual, goal, order, BITS, big"1e-30")
        a = Painleve._ordinary(u)
        return 2abs(a), rem2pi(angle(a) - T + 2abs2(a) * log(3T / 2), RoundNearest)
    end
end
table("connection-ablowitz-segur") do
    rows = in_tasks([(1:9) .// 10; 95 // 100; 99 // 100]) do k
        c = ablowitz_segur_connection(k)
        d, φ = waves_of(k)
        [string(Float64(k)), checked(BigFloat(c.d), d, 15), checked(rem2pi(BigFloat(c.phase), RoundNearest), φ, 15; fixed = true)]
    end
    Table("connection-ablowitz-segur", "The connection of the Ablowitz–Segur solutions",
        "The solution of `q″ = xq + 2q³` with `q ~ k Ai(x)` as `x → +∞` is `q(-x) = d x^(-1/4) cos(2/3 x^(3/2) - 3/4 d² log x + φ) + O(1/x)` on the other side, with\n\n" *
        "    d² = -log(1 - k²)/π,    φ = -3/2 d² log 2 + arg Γ(i d²/2) + π/4    for k > 0.\n\nFor `-k` the phase differs by `π`. In the library: `ablowitz_segur_connection(k)`.\n\n" *
        "Every digit is confirmed by the waves of the solution itself, read from its state at `x = -20`, which comes from the Fredholm determinant of the Airy kernel.", ["k", "d", "φ"], rows)
end

# --- Rational solutions -----------------------------------------------------------------------

table("rational-poles") do
    solutions = Any[("pii_rational($n)", pii_rational(n; T = BigFloat), Painleve.rational_pii(n)) for n in 1:6]
    append!(solutions, [("piv_hermite($m, $n)", piv_hermite(m, n; T = BigFloat), Painleve.rational_piv_hermite(m, n)) for m in 1:3 for n in 1:3])
    append!(solutions, [("piv_okamoto($n)", piv_okamoto(n; T = BigFloat), Painleve.rational_piv_okamoto(n)) for n in 1:3])
    rows = reduce(vcat, in_tasks(solutions) do (name, u, exact)
        q = denominator(exact.value)
        roots = [Complex{BigFloat}(BigFloat(real(r)), BigFloat(imag(r))) for r in Painleve.isolate_roots(q; digits = 40)]
        R = 1 + maximum(abs, roots)
        cover!(u, Box(-R, R, -R / 100, R))
        ps = sort!(filter(f -> imag(f.location) > -1e-20 && abs(f.location) < R, poles(u)); by = f -> (round(Float64(abs(f.location)); digits = 9), angle(ComplexF64(f.location))))
        length(ps) == count(r -> imag(r) > -1e-20, roots) || error("$name has $(length(ps)) poles in the upper half-plane, and the denominator $(count(r -> imag(r) > -1e-20, roots)) roots.")
        map(ps) do f
            r = argmin(r -> abs(r - f.location), roots)
            clean(x) = abs(x) < 1e-25 ? big(0.0) : x
            # The residue of p/q is p/q′ at the root.
            C = Nemo.AcbField(BITS)
            z = C(r)
            w = Painleve._ordinary(Nemo.evaluate(numerator(exact.value), z) / Nemo.evaluate(Nemo.derivative(q), z))
            abs(w - f.residue) < 1e-20 || error("The residue at $(f.location) of $name is $(f.residue), and not $w.")
            [name, checked(clean(real(f.location)), clean(real(r)), 20), checked(clean(imag(f.location)), clean(imag(r)), 20), string(round(Int, real(w)))]
        end
    end)
    Table("rational-poles", "Poles of rational solutions of Painlevé II and IV",
        "All poles with `Im p ≥ 0` of some rational solutions, to 20 digits, with their residues. The others are their conjugates. Those of `pii_rational(n)` are the roots of the Yablonskii–Vorob'ev polynomials `Q_n` (residue -1) and `Q_(n-1)` (residue 1). " *
        "`piv_hermite(m, n)` solves P IV with `α = 2m + n + 1`, `β = -2n²` and comes from the generalised Hermite polynomials, `piv_okamoto(n)` solves it with `α = 2n + 2`, `β = -2/9` and comes from Okamoto's.\n\n" *
        "The poles are those of atlases, grown from a state. Every digit is confirmed by the roots of the denominator over the rational numbers, isolated in ball arithmetic.",
        ["solution", "Re p", "Im p", "residue"], rows)
end

# --- All ---------------------------------------------------------------------------------------

function index()
    titles = map(TABLES) do (name, _)
        f = joinpath(OUT, name * ".md")
        isfile(f) || return nothing
        "- [$(strip(readline(f)[3:end]))]($name.md)"
    end
    write(joinpath(OUT, "README.md"), "# Tables of the Painlevé transcendents\n\nThe values come from the functions of the library in `lib/Painleve`. Every printed digit has been compared with a value computed in another way, which each table names. For most tables that is an oracle with no code in common with the library. Two use parts of it: the connection table its recurrences for the waves, and the table of the rational solutions its exact polynomials and root isolation. The atlases and the connection formula that they check do not enter. In every table " *
        "the last one may be off by one unit. `examples/tables.jl` makes the tables and fails if a digit is wrong.\n\n" * join(filter(!isnothing, titles), "\n") * "\n")
end
function main(names)
    unknown = setdiff(names, first.(TABLES))
    isempty(unknown) || error("No table $(join(unknown, ", ")). There are $(join(first.(TABLES), ", ")).")
    setprecision(BigFloat, BITS) do
        for (name, make) in TABLES
            isempty(names) || name in names || continue
            t = @elapsed T = make()
            write_table(T, t)
            flush(stdout)
        end
    end
    index()
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
