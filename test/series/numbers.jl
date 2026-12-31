# Sequences from their own definitions, without series arithmetic.
module Numbers

export binom, bernoulli, zigzag, double_factorial

"Generalised binomial coefficient, straight from its definition."
binom(r, k) = prod((r - j) // (j + 1) for j in 0:(k - 1); init = big(1) // 1)
"Bernoulli numbers from their recursion, with no series arithmetic."
function bernoulli(n)
    B = [big(1) // 1]
    for m in 1:n
        push!(B, -sum(binomial(big(m + 1), j) * B[j + 1] for j in 0:(m - 1)) / (m + 1))
    end
    return B
end
"Euler's zigzag numbers 1, 1, 1, 2, 5, 16, … from the boustrophedon triangle."
function zigzag(n)
    row, out = [big(1)], [big(1)]
    for _ in 1:n
        row = vcat(big(0), accumulate(+, reverse(row)))
        push!(out, row[end])
    end
    return out
end
"1·3·5⋯ or 2·4·6⋯ up to `k`."
double_factorial(k) = k <= 1 ? big(1) : k * double_factorial(k - 2)

end
