# Solutions

The solutions with a name, each from the condition that defines it:

```@example names
using Painleve
named_solutions()
```

## By a condition at infinity

```@example names
q = ablowitz_segur(0.5)        # q ~ Ai(x)/2
q(-50.0), q(0.0), q(5.0)
```

```@example names
v = pii_tronquee(1//3, 0.5)    # P II with α = 1/3: v ~ -1/(3z), and Ai(z)/2
v(-3.0), v(10.0)
```

What one end does is known from the other. For `q ~ k Ai(x)` the waves at `-∞` have the amplitude

```@example names
ablowitz_segur_connection(0.5)
```

## In closed form

Rational solutions have their poles at algebraic numbers.

```@example names
r = pii_rational(3)
cover!(r, Box(-5.0, 5.0, -5.0, 5.0))
r(2.0), length(poles(r))
```

## The distribution of the largest eigenvalue

```@example names
F = tracy_widom(2)
F(-2.0), F'(-2.0), quantile(F, 0.95), mean(F), var(F)
```

```@example names
ccdf(F, 10.0), logcdf(F, -100.0)
```

## From one solution to others

A Bäcklund transformation acts on a solution and gives one of the equation with other parameters. See the
[reference](reference/painleve/b-cklund-transformations.md).
