# A name and a number

The Painlevé transcendents are read like Bessel functions.

```@example start
using Painleve

u = hastings_mcleod()
u(-3.2)
```

`u'` is the derivative, and every value has a stated error.

```@example start
u'(-3.2), value_and_error(u, -3.2)
```

A read on the real line takes about 10 ns, on a vector as well as at a point. Any argument will do. Far out the values come from the law at infinity.

```@example start
u.([-1e6, -100.0, 0.0, 20.0, 60.0])
```

Complex arguments work too, through the poles and around them.

```@example start
u(1.0 + 3.0im)
```

## From initial data

Every solution of every Painlevé equation, by the value and the slope at a point:

```@example start
w = painleve(PIV(0.3, -0.5), 0, (0.4, 0.2))    # u(0) = 0.4, u′(0) = 0.2
w(1.2), w'(1.2)
```

For P III, P V and P VI the point and the values are those of the variable `z` in the equation, as in the DLMF.

```@example start
painleve(PVI(1.1, 0.2, 0.3, -1), 0.5, (0.4, 0.2))(0.6)
```

Where there is no value, the answer says why.

```@example start
try
    painleve(PIII(1, 1, 1, -1), 1, (0.4, 0.2))(-2.0)
catch e
    showerror(stdout, e)
end
```

## More digits

```@example start
setprecision(BigFloat, 192) do
    hastings_mcleod(; T = BigFloat)(big(-3.2))
end
```

## Install

Neither package is registered. With Julia 1.11 or later:

```julia
using Pkg
Pkg.add([PackageSpec(url = "https://github.com/tobiasosborne/PadeTaylor.jl"),
         PackageSpec(url = "https://github.com/tobiasosborne/PadeTaylor.jl", subdir = "lib/Painleve")])
```

The tables of the real line are kept in the first Julia depot, so that the next session finds them. This is where:

```@docs
Painleve.store
```

The source is [on GitHub](https://github.com/tobiasosborne/PadeTaylor.jl). Eleven solutions can be turned and zoomed in the
[atlas viewer](https://tobiasosborne.github.io/PadeTaylor.jl/), which reads the charts in the browser.
