"""
    InvalidDomain(message)

Thrown when the data given for a disc, a domain or a coordinate do not describe
one. The message says what to change.

```jldoctest
julia> using PadeTaylor

julia> try
           Disc(0.0, -1.0)
       catch err
           err isa InvalidDomain
       end
true
```
"""
struct InvalidDomain <: Exception
    message::String
end
Base.showerror(io::IO, err::InvalidDomain) = print(io, "InvalidDomain: ", err.message)

"""
    NotCoveredError(z)

Thrown by [`owner`](@ref) when no disc of the index contains `z`.

```jldoctest
julia> using PadeTaylor

julia> try
           owner(DiscIndex([Disc(0.0, 1.0)]), 2.0)
       catch err
           err isa NotCoveredError
       end
true
```
"""
struct NotCoveredError{Z} <: Exception
    z::Z
end
function Base.showerror(io::IO, err::NotCoveredError)
    return print(
        io, "NotCoveredError: no disc contains ", err.z,
        ". Extend the cover there, or use `tryowner`, which returns `nothing`."
    )
end

"""
    CoordinateSingularity(coordinate, z)

Thrown when a coordinate is evaluated at its singular point, such as `1/z` at
`z = 0`.

```jldoctest
julia> using PadeTaylor

julia> try
           to_local(Inversion(), 0.0)
       catch err
           err isa CoordinateSingularity
       end
true
```
"""
struct CoordinateSingularity{C, Z} <: Exception
    coordinate::C
    z::Z
end
function Base.showerror(io::IO, err::CoordinateSingularity)
    return print(
        io, "CoordinateSingularity: ", err.coordinate, " is not defined at ", err.z,
        ". Use another coordinate near that point."
    )
end
