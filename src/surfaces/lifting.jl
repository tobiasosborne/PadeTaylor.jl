export liftpath, LiftedPath, monodromy_matrix, monodromy_action, overlap_status

"""
    LiftedPath

A polygonal path lifted to a walk in an atlas. `walk` contains chart
indices, `state` the terminal tuple of values (and physical derivatives
for an ODE), `sheet` the reduced word at that point. The chart at the end
of the walk may bear a different word if the action has a stabiliser.
"""
struct LiftedPath{A,Z,U}
    atlas::A
    path::Vector{Z}
    walk::Vector{Int}
    state::U
    sheet::SheetWord
end
state(p::LiftedPath) = p.state
sheet(p::LiftedPath) = p.sheet
nerve(p::LiftedPath) = nerve(p.atlas)

struct PathContinuation{B,T} <: Maker
    plane::B
    order::Int
    maxstep::T
end
struct LiftOrigin{M}
    maker::M
    parent::Int
    derivatives::Int
end
const LiftChart = Chart{C,A,P,G,V} where {C<:Coordinate,A,P,G,V<:LiftOrigin}

# The problem's state, not just its value, has to agree. For example, sin z
# and -sin z coincide at 0 but cannot be glued there. The path profile
# estimates the maximum absolute error of the whole state.
_lift_state(c::LiftChart, z) = c.provenance.derivatives == 0 ? Tuple(c(z)) :
                                derivatives(c, z, Val(c.provenance.derivatives))
function _defect(a::LiftChart, b::LiftChart, i, j, z)
    u, v = _lift_state(a, z), _lift_state(b, z)
    length(u) == length(v) || throw(DimensionMismatch("The two germs have different orders."))
    d = maximum(abs, map(-, u, v))
    e = error_at(a, z) + error_at(b, z)
    return (; i, j, z, defect=d, error=e, matches=d <= e)
end

# A chart can straddle a cut. Compare both words at the witness, after
# transporting from each centre. A null word forces matching by monodromy.
function _word_at(c::LiftChart, z)
    return c.sheet * sheetword(c.provenance.maker.plane, (center(c), z))
end
_same_sheet(a::LiftChart, b::LiftChart, z) = _word_at(a, z) == _word_at(b, z)
_sheet_at(c::LiftChart, z) = _word_at(c, z)

# A conservative step from a window of Taylor terms, including those for
# every derivative needed in the state. The outer bound keeps a disc clear
# of the deleted points even for solutions regular through a puncture.
function _path_radius(jets, D, scale, budget)
    q = oftype(scale, 3//4)
    for s in jets
        n = order(s)
        for k in max(D, n - max(4, isqrt(n))):n
            a = abs(s[k])
            iszero(a) && continue
            for j in 0:(D - 1)
                j > 0 && (a *= (k - j + 1) / scale)
                q = min(q, (budget / a)^(inv(oftype(scale, k - j))))
            end
        end
    end
    return q * scale
end

function _path_jet(ws, g, R)
    while true
        try
            return jet!(ws, g.z, g.state, R), R
        catch e
            e isa JetOverflow && R > 0 || rethrow()
            R /= 4
            iszero(R) && rethrow()
        end
    end
end

function makechart(m::PathContinuation, eq::Problem, g::Germ;
                   workspace, tol, germ_tol, parent=0)
    T = typeof(real(g.z))
    R = minimum(p -> abs(g.z - p), m.plane.punctures; init=m.maxstep)
    isinf(R) && (R = max(one(T), abs(g.z)))
    R > 0 || throw(DomainError(g.z, "A centre cannot be a puncture."))
    u, scale = _path_jet(workspace, g, T(R))
    s = max(one(T), _absmax(g.state))
    r = _path_radius(u isa Series ? (u,) : u, order(eq), scale, germ_tol * s / 8)
    isfinite(r) && r > 0 || throw(ErrorException("Taylor step underflow at $(g.z). Increase precision."))
    a = _model(TaylorKernel(), u, g.z, scale)
    # Local Taylor tail plus a rounding allowance. Like the engine's other
    # profiles, the accumulated floor is a diagnostic, not an enclosure.
    e = max(germ_tol, 16eps(T)) * s
    p = ErrorProfile(e; tol=tol*s, germ_tol=germ_tol*s, inherited=g.error)
    origin = LiftOrigin(m, parent, eq isa System ? 0 : order(eq))
    return Chart(Affine(g.z, r), a; germ=g, profile=p,
                 germ_domain=Disc(g.z, r * T(7//8)), provenance=origin)
end

function _lift_type(vertices, u)
    T = promote_type(map(x -> typeof(real(x)), entries(u))...)
    for z in vertices
        T = promote_type(T, typeof(real(z)))
    end
    return float(T)
end
_path_order(T) = max(36, cld(precision(T) * 2, 5))
_path_tol(T) = eps(T)^(T(4)/5)
_lift_default_punctures(eq, T) = Complex{T}[]
_lift_default_punctures(eq::AlgebraicCurve, T) = criticalvalues(eq, T)
function _lift_base(eq, punctures, T)
    punctures isa PuncturedPlane && return punctures
    points = isnothing(punctures) ? _lift_default_punctures(eq, T) : punctures
    return PuncturedPlane(Complex{T}.(collect(points)))
end

"""
    liftpath(eq, path, initial; punctures=[], order, tol, maxstep, maxcharts)
    liftpath(atlas, path; start=1)

Continue an initial state along a polygonal `path` (vertices including the
starting point, or a `Polyline`). The result carries an ordinary [`Atlas`](@ref)
of Taylor charts, with edges checked on the **full state**. Supply the fixed
singularities in `punctures` (or a `PuncturedPlane`) to label sheets and bound
the steps. For curves they default to the finite critical values. `tol` is a
relative local target. Global errors depend on the conditioning of continuation.

The second form follows matching edges in a previously built atlas of open
discs, starting in chart `start`. It never generates a jet. Insufficient
coverage on the lifted sheet throws `NotCoveredError`.

```julia
eq = ODE((z,u) -> 1/z; order=1)
p = liftpath(eq, lasso(1,0), 0; punctures=[0])
only(p.state) ≈ 2π*im
```
"""
function liftpath(eq::Problem, path, initial; punctures=nothing, order=nothing,
                  tol=nothing, maxstep=Inf, maxcharts::Integer=100_000,
                  sheet::SheetWord=SheetWord(), error=0)
    vertices = _path_vertices(path)
    isempty(vertices) && throw(ArgumentError("Supply the starting vertex."))
    T = _lift_type(vertices, initial)
    zs = collect(Complex{T}, vertices)
    u = Tuple(Complex{T}.(entries(initial)))
    B = _lift_base(eq, punctures, T)
    word = sheet * sheetword(B, zs)
    n = isnothing(order) ? _path_order(T) : Int(order)
    n >= PadeTaylor.order(eq) + 4 || throw(ArgumentError("Allow at least four terms beyond the ODE order."))
    τ = isnothing(tol) ? _path_tol(T) : T(tol)
    isfinite(τ) && τ > 0 || throw(ArgumentError("Use a positive finite tolerance."))
    maxstep > 0 && maxcharts > 0 || throw(ArgumentError("Use positive limits for steps and charts."))
    isfinite(error) && error >= 0 || throw(ArgumentError("Use a finite nonnegative initial error."))
    germ_tol = τ / 64
    germ_tol > 0 || throw(ArgumentError("Germ tolerance underflow. Increase precision."))
    m = PathContinuation(B, n, T(maxstep))
    ws = JetWorkspace(eq, Complex{T}, n)
    g = Germ(first(zs), u; sheet, error=T(error))
    first_chart = makechart(m, eq, g; tol=τ, germ_tol, workspace=ws)
    A = Atlas(eq, first_chart; maker=m, tol=τ, germ_tol, scale=max(one(T), _absmax(u)))
    for target in Iterators.drop(zs, 1)
        while g.z != target
            length(A) < maxcharts || throw(ErrorException("The lift reached $maxcharts charts at $(g.z)."))
            c = A[end]
            h = c.germ_domain.radius
            w = target - g.z
            z = abs(w) < h ? target : g.z + w * (T(15//16) * h / abs(w))
            z != g.z && z in c.germ_domain ||
                throw(ErrorException("No representable continuation step at $(g.z). Increase precision."))
            g = germ_at(eq, c, z; sheet=_word_at(c, z))
            child = makechart(m, eq, g; tol=τ, germ_tol, workspace=ws, parent=length(A))
            p = _witness(c, child)
            isnothing(p) && throw(NotCoveredError(z))
            d = _defect(c, child, length(A), length(A)+1, p)
            d.matches || throw(GlueMismatch(d))
            glue!(A, child; check=false)
        end
    end
    word == g.sheet || throw(ErrorException("Rounding changed the homotopy class. Increase precision."))
    return LiftedPath(A, zs, collect(1:length(A)), g.state, word)
end
