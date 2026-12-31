"""
    LocalJet(coefficients, centre, scale)

Coefficients in ascending powers of `t = (z - centre)/scale`. A pole at the centre
has no such jet. Supply a regular germ or change centre.

```julia
j = LocalJet([1.0, 2.0], 3.0, 2.0)
```
"""
struct LocalJet{V, C, S}
    coefficients::V
    centre::C
    scale::S
    function LocalJet(v::AbstractVector{T}, c::Number, r::Real) where {T}
        Base.require_one_based_indexing(v)
        isempty(v) && throw(ArgumentError("Supply at least the constant coefficient."))
        isfinite(c) && isfinite(r) && r > 0 || throw(ArgumentError("Use a finite centre and positive finite scale."))
        return new{typeof(v), typeof(c), typeof(r)}(v, c, r)
    end
end
LocalJet(v::AbstractVector{T}) where {T} = LocalJet(v, zero(T), one(real(T)))

"""
    TaylorKernel()

Keep the jet as a polynomial (Lean `PowerSeries.coeff_trunc`).

```julia
build(TaylorKernel(), [1.0,2.0])(0.5) == 2
```
"""
struct TaylorKernel end

"""
    KernelTolerance(T)

Relative cutoffs for rank, pole clustering, residue, zero distance iterative
root refinement and tau cancellation. Override with six dimensionless numbers of the same type.
The defaults use the working precision at build time.

```julia
k = PadeKernel(2, 1, KernelTolerance(Float64))
```
"""
struct KernelTolerance{S}
    rank::S
    cluster::S
    residue::S
    distance::S
    refine::S
    noise::S
    function KernelTolerance(a::S, b::S, c::S, d::S, e::S, f::S) where {S}
        all(x -> isfinite(x) && 0 <= x < 1, (a, b, c, d, e, f)) || throw(ArgumentError("Choose relative tolerances in [0,1)."))
        return new{S}(a, b, c, d, e, f)
    end
end
struct WorkingPrecision end

"""
    PadeKernel(m, n[, tolerance])

For a normal floating entry use one pivoted solve. Rank loss and exact
arithmetic use the first dependent column of rows `m+1:m+n` of the jet convolution. A recurrence
through the entries below `[m/n]` records their innovations for `errorprofile`. Strip common
initial zeros and normalise `q[0]=1`. The returned `defect` is the number of
lost orders when Baker normalisation is impossible. The unreduced Frobenius
pair is recovered by multiplying both polynomials by `t^defect`, up to a unit.
See Lean `PadeTaylor.Approximants.Pade` (`column`, `eliminate`, `linear_system`,
`exists_pair`, `first_relation`, `strip_numerator`, `strip`, `no_baker`, `unique`,
`reduced_unique`, `reproduce`, `covariance`).
Floating point uses a relative numerical rank and reports a pivot condition indicator.

```julia
build(PadeKernel(0, 1), [1//1, 1//1])(1//2) == 2
```
"""
struct PadeKernel{P}
    m::Int
    n::Int
    tolerance::P
    function PadeKernel(m::Integer, n::Integer, p::P = WorkingPrecision()) where {P <: Union{WorkingPrecision, KernelTolerance}}
        min(m, n) >= 0 || throw(ArgumentError("Choose nonnegative Padé degrees."))
        return new{P}(m, n, p)
    end
end

"""
    SimplePole(κ)

Declare `u = κ (log τ)′`, with nonzero residue `κ`. For `u = -τ′/τ` use
`SimplePole(-1)`. See Lean `PadeTaylor.Approximants.Tau.simple`.

```julia
k = TauKernel(SimplePole(-1))
```
"""
struct SimplePole{T}
    residue::T
    function SimplePole(κ::Number)
        isfinite(κ) && !iszero(κ) || throw(ArgumentError("Supply a finite nonzero residue."))
        return new{typeof(κ)}(κ)
    end
end
"""
    DoublePole()

Declare `u = -(log τ)″` with unit leading coefficient. In local coordinates
`w′=-R²u`, `w(0)=0`, where `w=τ′/τ`. See Lean `PadeTaylor.Approximants.Tau.double`.

```julia
k = TauKernel(DoublePole())
```
"""
struct DoublePole end

"""
    LogDensity(Val(J), κ, entire=(0,))

Declare `u = κ (d/dz)^J log τ + E(t)`. Supply the known entire part as a
polynomial tuple in ascending local powers. The first J-1 derivatives of
log τ vanish at the centre, and τ(0)=1. The workspace needs J-2 extra
orders for J>2. See Lean `PadeTaylor.Approximants.Tau.density`.

```julia
k = TauKernel(LogDensity(Val(3), 2, (1, 0, 3)))
build(k, [1.,0.,3.])(1.) == 4
```
"""
struct LogDensity{J, K, A <: Tuple}
    weight::K
    entire::A
    function LogDensity(::Val{J}, κ::Number, e::Tuple = (0,)) where {J}
        J isa Int && J > 0 && isfinite(κ) && !iszero(κ) ||
            throw(ArgumentError("Use a positive derivative order and finite nonzero weight."))
        !isempty(e) && all(isfinite, e) || throw(ArgumentError("Supply finite polynomial coefficients."))
        return new{J, typeof(κ), typeof(e)}(κ, e)
    end
end

"""
    TauKernel(density[, tolerance])

Compute `τ₀=1` and `(k+1)τₖ₊₁=∑ᵢ₌₀ᵏ wᵢ τₖ₋ᵢ`, to order `N+1` for a
`SimplePole` or `N+2` for a `DoublePole`, from order `N` of `u`. This costs
quadratically many operations. In floating point, only the terminal run below the convolution rounding
scale is omitted. For a general density of order J compute through N+J.
Inspect `densitycheck` before extrapolation.
See Lean `PadeTaylor.Approximants.Tau.recurrence` `polynomial` and `jet_polynomial`.

```julia
build(TauKernel(DoublePole()), [1.0, 2.0])(0.0) == 1
```
"""
struct TauKernel{D <: Union{SimplePole, DoublePole, LogDensity}, P}
    density::D
    tolerance::P
end
TauKernel(d) = TauKernel(d, WorkingPrecision())

"""
    KernelWorkspace(T, N)

Private storage for one task, reused by `build!` through order `N`. The two
matrices store convolution columns and their polynomial witnesses. The concrete type
is `KernelWorkspace{T, S}` with `S = float(real(T))`.

```julia
ws = KernelWorkspace(ComplexF64, 30)
```
"""
struct KernelWorkspace{T, S}
    p::Vector{T}
    q::Vector{T}
    data::Vector{T}
    w::Vector{T}
    reversed::Vector{T}
    record::Vector{S}
    envelope::Vector{S}
    levels::Vector{Float64}
    columns::Matrix{T}
    witness::Matrix{T}
    pivot::Vector{Int}
    spare::Vector{T}
    sound::Vector{T}
end

"""
    Approximant

Callable at physical `z`. Implement `derivatives(a,z,Val(d))`, `radius(a)`,
`singularities(a)`, `functionzeros(a)` and `errorprofile(a)` for a new basis.
Depth is always `abs((z-centre)/scale)`.

```julia
build(TaylorKernel(), [1.0]) isa Approximant
```
"""
abstract type Approximant end

"""
    ClosedForm((f, f′, ...)[, poles, roots])

An oracle in physical coordinates. Supply all derivatives needed by the germ.
The model error is zero by contract. Supply known singularities and zeros for
a non-entire oracle.

```julia
derivatives(ClosedForm((sin, cos)), 0.0, Val(2)) == (0.0,1.0)
```
"""
struct ClosedForm{F <: Tuple, P, Z} <: Approximant
    functions::F
    poles::P
    roots::Z
end
ClosedForm(fs::Tuple, p = ()) = isempty(fs) ? throw(ArgumentError("Supply a value function.")) : ClosedForm(fs, p, ())

"""
    DensityMismatch

The observed tau tail suggests a finite convergence radius. Extrapolation beyond
the indicated depth throws this exception. A finite jet cannot certify entireness.

```julia
a = build(TauKernel(SimplePole(1)), ones(31))
densitycheck(a) isa DensityMismatch
```
"""
struct DensityMismatch{S} <: AnalysisError
    depth::S
end
Base.showerror(io::IO, e::DensityMismatch) = print(io, "Tau tail suggests a singularity at depth ", e.depth, ". Check the density or use Padé.")
struct DecayObserved end

"""
    UnboundedTail

The jet gives no bound on its missing terms, because its innovations start
only in the second half of the record (see `errorprofile`). Thrown by `radius_at` and `read_domain`. The pointwise profile is
`Inf` away from the centre.

```julia
p = errorprofile(build(TaylorKernel(), [0.0, 0.0, 0.0, 1.0]))
try radius_at(p, 1e-8) catch e; e isa UnboundedTail end
```
"""
struct UnboundedTail <: AnalysisError
    order::Int
end
Base.showerror(io::IO, e::UnboundedTail) = print(io, "The jet of order ", e.order, " does not bound its missing terms. Supply more coefficients or expand elsewhere.")
struct KernelFailure <: AnalysisError
    message::String
end
Base.showerror(io::IO, e::KernelFailure) = print(io, e.message)

struct Model{K, T, C, S, P, B} <: Approximant
    kernel::K
    centre::C
    scale::S
    data::Vector{T}
    p::Vector{T}
    q::Vector{T}
    order::Int
    m::Int
    n::Int
    defect::Int
    condition::B
    profile::P
    suspect::Bool
    limit::B
end

"""
    build(kernel, jet)

Make an independent approximant. A vector abbreviates `LocalJet(v,0,1)`.

```julia
build(PadeKernel(1,1), [1.0,1.0,1.0])(0.5) == 2
```
"""
function build end
"""
    build!(workspace, kernel, jet)

Return a model borrowing the workspace until the next build. Use a floating
or rational coefficient field, real or complex. The supplied scale and density
must be representable in that field.

```julia
build!(KernelWorkspace(Float64, 1), TaylorKernel(), [1.0, 2.0])(0.5) == 2
```
"""
function build! end
"""
    derivatives(a,z,Val(d))

Return value through physical derivative `d-1` by simultaneous differentiated
Horner and triangular division (factorials restored on output).

```julia
derivatives(build(TaylorKernel(), [0.,0.,1.]), 1., Val(3)) == (1.,2.,2.)
```
"""
function derivatives end
"""
    evaluation_error(a,z)

A running absolute forward rounding bound for evaluation at the computed
local parameter. Assumes normal floating operations, exact stored coefficients
and no underflow or overflow. Does not include truncation or build error.

```julia
evaluation_error(build(TaylorKernel(), [1.,2.]), 0.5) > 0
```
"""
function evaluation_error end
"""
    errorprofile(a)

Estimate the absolute local error at the signed or complex parameter `t`, without
inherited error. The true error may exceed the estimate up to ten times.
Use `radial_error` for discs and `read_domain` for rays.

The missing terms are forecast by one rule. Order `k` of the jet brings an innovation: `uₖ`
for Taylor, `τₖ` for tau, and for Padé the first missed coefficient of the
entry of the table with contact through order `k-1`, over the square of the size of its
denominator. The rule assumes that their moduli have a log-concave envelope, touched at least once in
every five consecutive orders. The least line above the last ten logarithms then lies above
all later ones and gives a geometric tail. See Lean `PadeTaylor.Approximants.Tail.tail_le`
and, for the denominator, `PadeTaylor.Approximants.Pade.adjacent`.

The estimate is `Inf` where the jet gives no bound, and `radius_at` and `read_domain` throw
`UnboundedTail`. A jet whose second half vanishes is taken for a polynomial. No jet
can tell a series with growing gaps, such as `Σ z^(4^k)`, from one.

The jet of 1/(1-t) has the exact tail t³¹/(1-t):

```jldoctest; setup = :(using PadeTaylor)
julia> e = errorprofile(build(TaylorKernel(), ones(31)));

julia> isapprox(e(0.5), 0.5^31 / (1 - 0.5); rtol = 1e-4)
true
```
"""
function errorprofile end
"""
    radius_at(profile,tol[,direction])

Depth of a centred disc in local units on which the estimate stays below `tol`, or its first
exit along a ray. The disc is found from an upper bound of the estimate, which costs it a few per cent.
Throws for an empty sublevel set and an `UnboundedTail`. An unbounded set has radius `Inf`.

```julia
radius_at(errorprofile(build(TaylorKernel(), ones(8))), 1e-4) < 1
```
"""
function radius_at end

"""
    radial_error(profile, ρ)

Upper bound of the estimate over the closed local disc, nondecreasing in `ρ`. It is `Inf` from
shortly before the first zero of the denominator.

```julia
radial_error(errorprofile(build(TaylorKernel(),ones(8))),0.5)>0
```
"""
function radial_error end

"""
    read_domain(profile, tol)

Star-shaped part of the pointwise sublevel set visible along segments
from zero. A point beyond an intervening pole is excluded even if the
pointwise error there is small. Construction finds the disc of `radius_at`. In this disc `in` is one
comparison, elsewhere it costs some five to twenty reads of the model.

```julia
0.1im in read_domain(errorprofile(build(TaylorKernel(),ones(12))),1e-8)
```
"""
function read_domain end
"""
    densitycheck(a)

Return `DensityMismatch` on evidence against the declared density. A passing
check only describes the observed coefficients.

```julia
densitycheck(build(TauKernel(SimplePole(-1)), ones(31))) isa DensityMismatch
```
"""
function densitycheck end
"""
    radius(a)

Infer the nearest singularity from the jet, in physical distances. A result
has `kind`, `distance`, `exponent` (local power), and `uncertainty`. A
`NoSingularity` indicates no observed obstruction. `UnresolvedRadius` retains
an estimated length scale with an uncertainty but makes no type claim.
For the infinite-series limits see Lean `PadeTaylor.Approximants.root_test`
and `PadeTaylor.Approximants.ratio_test`.

```julia
radius(build(TaylorKernel(), ones(31))).distance ≈ 1
```
"""
function radius end
"""
    singularities(a)

The poles of the model as `PadeTaylor.Feature`s, and at most one `CutFeature` for a chain of poles
and zeros. Read a location only within its `error`, and only if the feature is neither `extrapolated` nor
`uncertain` nor `spurious`. Root analysis allocates.

```julia
only(singularities(build(PadeKernel(1,1), ones(3)))).multiplicity == 1
```
"""
function singularities end
"""
    functionzeros(a)

Zeros of the model as `PadeTaylor.Feature`s, with the same flags as `singularities`. Excludes
removable numerator factors at multiple tau zeros.

```julia
only(functionzeros(build(TaylorKernel(), [1.,-1.]))).location ≈ 1
```
"""
function functionzeros end
