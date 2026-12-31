"""
    OperationCount

Numbers of operations on coefficients: `products` of two coefficients (weights
of the tape included), `scalings` by an integer or a real weight, `quotients` of
two coefficients, and `sums`. Counts add, and scale by an integer.
"""
struct OperationCount
    products::Int
    scalings::Int
    quotients::Int
    sums::Int
end
Base.:+(a::OperationCount, b::OperationCount) =
    OperationCount(a.products + b.products, a.scalings + b.scalings, a.quotients + b.quotients, a.sums + b.sums)
Base.:*(m::Integer, a::OperationCount) = OperationCount(m * a.products, m * a.scalings, m * a.quotients, m * a.sums)
Base.zero(::Type{OperationCount}) = OperationCount(0, 0, 0, 0)

square_sums(k) = k ÷ 2 + 2 - (k <= 2)

# Order k >= 1 of each operation; the docstrings of the kernels derive these.
opcost(::Union{Var, Component}, k) = OperationCount(0, 0, 0, 0)
opcost(::Derivative, k) = OperationCount(1, 1, 0, 0)
opcost(::Lin{N}, k) where {N} = OperationCount(N, 0, 0, max(N - 1, 0))
opcost(::Mul, k) = OperationCount(k + 1, 0, 0, k)
opcost(::Sqr, k) = OperationCount(k ÷ 2 + 1, 0, 0, square_sums(k))
opcost(::Union{Div, Inv}, k) = OperationCount(k, 0, 1, k)
opcost(::Theta, k) = OperationCount(0, 1, 0, 0)
opcost(::Chain, k) = OperationCount(k + 1, 1, 0, k - 1)
opcost(::Integ, k) = OperationCount(1, 1, 0, 0)
opcost(::Pow, k) = OperationCount(k, k + 1, 1, k - 1)
opcost(::Sqrt, k) = OperationCount(k ÷ 2 + 1, 0, 1, square_sums(k))

"""
    cost(problem, k)

The exact number of operations that produce order `k ≥ 1` of every node of the
tape and one more coefficient of every component. With `n_X` nodes of kind `X`:

- products: `Σ_Lin N + (k+1) n_Mul + (⌊k/2⌋+1)(n_Sqr + n_Sqrt) + k (n_Div + n_Inv + n_Pow) + (k+1) n_Chain + n_Integ + n_Derivative`
- scalings: `components + n_Derivative + n_Theta + n_Chain + n_Integ + (k+1) n_Pow`
- quotients: `n_Div + n_Inv + n_Pow + n_Sqrt`
- sums: `Σ_Lin (N-1)⁺ + k (n_Mul + n_Div + n_Inv) + (k-1)(n_Chain + n_Pow) + (⌊k/2⌋+2-[k≤2])(n_Sqr + n_Sqrt)`

A jet of order `n` runs orders `1` to `n - d`, so it costs `n²/2` products per
general product, quotient or chain-rule node, and `n²/4` per square or square
root. [`jet_cost`](@ref) sums them.

This counts the recurrence as it is specified and as it runs for general number
types, which is what the suite checks. For machine numbers [`jet!`](@ref) runs
compiled kernels that need no more products of coefficients, and fewer where a
factor is a polynomial in `z`.

```jldoctest
julia> eq = ODE((z, u, du) -> 6u^2 + z; order = 2)
ODE of order 2: u″ = z + 6*u^2

julia> PadeTaylor.cost(eq, 10).products  # one square and two weights
8
```
"""
function cost(problem::Problem{N}, k::Integer) where {N}
    k >= 1 || throw(ArgumentError("Orders start at 1; order 0 also sets the units."))
    return OperationCount(0, N, 0, 0) + sum(op -> opcost(op, k), operations(tape(problem)))
end

"The operations of a jet of order `n`, orders 1 to `n - d`. See [`cost`](@ref)."
jet_cost(problem::Problem{N, D}, n::Integer) where {N, D} =
    sum(k -> cost(problem, k), 1:(n - D); init = zero(OperationCount))

function tape(problem::Problem)
    problem.rhs isa Traced && return problem.rhs.tape
    throw(ArgumentError("An `Opaque` right-hand side has no tape, so its operations cannot be counted."))
end
