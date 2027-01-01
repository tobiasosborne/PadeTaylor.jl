export ConnectedSurface, connect_surface

struct ConnectedSurface{A,C}
    bulk::A
    ends::C
    radius::BigFloat
    halfwidth::BigFloat
end

"""
    connect_surface(A::Atlas, e, data; radius=2/5, halfwidth=π, ...)
    connect_surface(S::PVISurface, data; radius=1/16, words=(SheetWord(),),
                    cusps=(0,1,Inf), ...)

Join an existing log-coordinate PIII or PV atlas, or the selected
sheets of a modular PVI surface, to the critical charts from its
`monodromy_data`. Use the direct equation e and the positive-real
marking for III and V. Data for VI are always on the root sheet.
Choose radius so the switch circle in each local variable is covered
by the bulk. Set `reach ≥ radius` for additional overlap. Remaining
keywords go to `critical_atlas`. Check the join with `seams`.

Read a physical value by `C(z;turns=k)` (III,V) or `C(z;sheet=w)`
(VI). The same keywords apply to `homogeneous` and `chordal_error_at`.
For VI use signed imaginary zeros to distinguish banks of the slits.
"""
function connect_surface(A::Atlas,e::Union{Equation{3},Equation{5}},data;
        radius=2//5,halfwidth=big(π),reach=radius,bits=256,kwargs...)
    0 < radius <= reach || throw(DomainError((radius,reach)))
    B = critical_atlas(monodromy_chart(e,data;bits);radius=reach,halfwidth,kwargs...)
    return ConnectedSurface(A,B,BigFloat(radius),BigFloat(halfwidth))
end

function connect_surface(S::PVISurface,data;radius=1//16,words=(SheetWord(),),
        cusps=(0,1,Inf),reach=radius,bits=256,kwargs...)
    0 < radius < 1//2 && radius <= reach < 1 || throw(DomainError((radius,reach)))
    ends = Dict{Tuple{SheetWord,Float64,Symbol},CriticalAtlas}()
    for sheet in words, at in cusps, side in (at == Inf ? (:lower,:upper) : (:lower,))
        haskey(S.sheets,sheet) || throw(KeyError(sheet))
        c = jimbo_chart(data;at,side,sheet,bits)
        ends[sheet,at,side] = critical_atlas(c;radius=reach,kwargs...)
    end
    return ConnectedSurface(S,ends,BigFloat(radius),big(π))
end

function _bulk_read(A,z)
    return homogeneous(A,z),chordal_error_at(A,z,1)
end

function _joined_read(C::ConnectedSurface{<:Atlas},z;turns::Integer=0)
    if abs(z) <= C.radius
        return _critical_read(C.ends,z,turns)
    end
    ζ = log(Complex{BigFloat}(z))+2turns*big(π)*im
    return _bulk_read(C.bulk,ζ)
end

function _at_cusp(z,at)
    if at == 0
        return z,1,0
    elseif at == 1
        return complex(1-real(z),-imag(z)),-1,1
    end
    return inv(z),z,0
end

function _selected_end(C,z,sheet)
    iszero(z) && throw(DomainError(z,"Fixed singularity"))
    for at in (0,1,Inf)
        t,a,b = _at_cusp(z,at)
        abs(t) <= C.radius || continue
        side = at == Inf && !signbit(imag(z)) ? :upper : :lower
        B = get(C.ends,(sheet,at,side),nothing)
        isnothing(B) || return (;B,t,a,b,at)
    end
    return nothing
end

function _joined_read(C::ConnectedSurface{<:PVISurface},z;sheet=SheetWord())
    z = Complex{BigFloat}(z)
    s = _selected_end(C,z,sheet)
    isnothing(s) || return _critical_read(s.B,s.t,0,s.a,s.b)
    return _bulk_read(C.bulk.sheets[sheet],locate(Modular(),z))
end

PadeTaylor.homogeneous(C::ConnectedSurface,z::Number;kwargs...) = first(_joined_read(C,z;kwargs...))
PadeTaylor.chordal_error_at(C::ConnectedSurface,z::Number;kwargs...) = last(_joined_read(C,z;kwargs...))
(C::ConnectedSurface)(z::Number;kwargs...) = /(homogeneous(C,z;kwargs...)...)

function _join_defect(z,(p,e),(q,d))
    return (;z,defect=chordal(p,q),error=e+d)
end

"Compare both atlases on each switch circle, away from the cuts."
function seams(C::ConnectedSurface{<:Atlas};samples=32)
    return map(1:samples) do j
        θ = C.halfwidth*((2j-1)//samples-1)
        z = C.radius*cis(θ)
        n = round(Int,(θ-angle(z))/(2big(π)))
        ζ = complex(log(C.radius),θ)
        _join_defect(z,_bulk_read(C.bulk,ζ),_critical_read(C.ends,z,n))
    end
end

function seams(C::ConnectedSurface{<:PVISurface};samples=32)
    out = NamedTuple[]
    for ((sheet,at,side),B) in C.ends, j in 1:samples
        θ = at == Inf ? (side === :lower ? 1 : -1)*(2j-1)//(2samples) : (2j-1)//samples-1
        t = C.radius*cispi(BigFloat(θ))
        z = at == 0 ? t : at == 1 ? 1-t : inv(t)
        _,a,b = _at_cusp(z,at)
        outer = _bulk_read(C.bulk.sheets[sheet],locate(Modular(),z))
        r = _join_defect(z,outer,_critical_read(B,t,0,a,b))
        push!(out,(;sheet,at,side,r...))
    end
    return out
end

# Convert to a physical germ only at ordinary continuation points.
function PadeTaylor.germ_at(C::ConnectedSurface{<:Atlas},z::Number;turns::Integer=0)
    z = Complex{BigFloat}(z)
    abs(z) <= C.radius && return germ_at(C.ends,z;turns)
    ζ = log(z)+2turns*big(π)*im
    K = Nemo.AcbField(precision(BigFloat))
    u,v = _germ_boxes(K,germ_at(C.bulk,ζ))
    return _enclosed_germ(z,(;value=u,derivative=v/K(z)))
end

function PadeTaylor.germ_at(C::ConnectedSurface{<:PVISurface},z::Number;sheet=SheetWord())
    z = Complex{BigFloat}(z)
    K = Nemo.AcbField(precision(BigFloat))
    s = _selected_end(C,z,sheet)
    if isnothing(s)
        τ = locate(Modular(),z)
        u,v = _germ_boxes(K,germ_at(C.bulk.sheets[sheet],τ))
        return _enclosed_germ(z,(;value=u,derivative=v/K(speed_at(Modular(),τ))))
    end
    g = germ_at(s.B,s.t)
    s.at == 0 && return g
    u,v = _germ_boxes(K,g)
    return s.at == 1 ? _enclosed_germ(z,(;value=1-u,derivative=v)) :
        _enclosed_germ(z,(;value=K(z)*u,derivative=u-K(s.t)*v))
end

function monodromy_data(e::Equation,C::ConnectedSurface{<:Atlas},z;turns::Integer=0,kwargs...)
    return monodromy_data(e,germ_at(C,z;turns);kwargs...)
end
function monodromy_data(e::Equation{6},C::ConnectedSurface{<:PVISurface},z;sheet=SheetWord(),kwargs...)
    return monodromy_data(e,germ_at(C,z;sheet);kwargs...)
end

"""
    inverse_monodromy(e, z, data::NamedTuple; bits=256, indices, ...)

For PIII, PV and PVI start from the full marked data returned by
`monodromy_data`. Construct the power chart and extend it to z on the
principal sheet, then certify the inverse of the two selected local
coordinates there. Use a positive real marking for III,V and |z|<1
for VI. The output certificate is independent of bridge errors.
"""
function inverse_monodromy(e::Union{Equation{3},Equation{5},Equation{6}},z,data::NamedTuple;
        bits=256,indices=_indices(e),kwargs...)
    e isa Equation{6} && abs(z)>=1 && throw(DomainError(z,"Use |z|<1 for the zero chart"))
    c = monodromy_chart(e,data;bits)
    B = critical_atlas(c;radius=abs(z),tol=big"1e-20",germ_tol=big"1e-30",kernel=PadeKernel(26,26))
    seed = germ_at(B,z).state
    mark = e isa Equation{6} ? (;theta=data.theta) : (;)
    target = monodromy_coordinates(e,data;indices)
    return inverse_monodromy(e,z,target;seed,bits,indices,mark...,kwargs...)
end

connect_surface(u::Transcendent,args...;kwargs...) = connect_surface(atlas(u),args...;kwargs...)
