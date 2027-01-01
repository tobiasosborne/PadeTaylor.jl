# Poles, zeros, infinity

A complex argument builds an *atlas*: charts that each hold the solution on a disc, poles included, with an error. Ask for a region and it is covered.

```@example plane
using Painleve
u = pi_tritronquee()
cover!(u, Box(-8.0, 2.0, -5.0, 5.0))
ps = poles(u)
length(ps)
```

The pole nearest to the origin, and its error:

```@example plane
p = argmin(p -> abs(p.location), ps)
p.location, p.error
```

```@example plane
zs = zeros(u)
length(zs)
```

## Out to infinity

In a sector without poles a region may be unbounded. Charts at infinity hold all but a bounded part of it.

```@example plane
A = atlas(u)
cover!(A, Outwards(3.0, -2.2, 2.2))     # |z| ≥ 3 and |arg z| ≤ 2.2
A(1e12 * cis(2.1))
```

The poles of this solution fill the sector about the negative axis, and a sector that reaches into it is refused.

```@example plane
try
    cover!(A, Outwards(3.0, 2.0, 3.5))
catch e
    showerror(stdout, e)
end
```

## The error

`error_at` is the error that is stated for a value. Next to a pole it grows with the value, and `chordal_error_at` is the error as a distance on the Riemann sphere, where a pole is a
point like any other.

```@example plane
z = p.location + 1e-3
abs(u(z)), error_at(u, z), chordal_error_at(u, z)
```
