# Domains, depth, coordinates, the spatial index and the exact cover test.
# Conventions: the discs of a cover are open, targets are closed.

export InvalidDomain, NotCoveredError, CoordinateSingularity
export Root, Disc, ClosedDisc, Domain, Point, Segment, Box, Sector, sector, Annulus, Stadium
export BernsteinEllipse, UnionDomain, Polyline, neighbourhood, components
export DiscIndex, owner, tryowner, containing, containing!, touching, touching!
export Cover, iscovered, coverage, Coverage, Covered, NotCovered, ExposedPoint, ExposedArc
export center, depth, signeddistance, isexactdistance, boundingbox
export Coordinate, Affine, Inversion, to_local, from_local, local_derivative
export natural_domain, preimage, HalfPlane, DiscExterior
export extends, gain, exposed, Exact, Filtered

include("errors.jl")
include("numbers.jl")
include("domains.jl")
include("predicates.jl")
include("quartic.jl")
include("pieces.jl")
include("index.jl")
include("recttree.jl")
include("cover.jl")
include("coverage.jl")
include("depth.jl")
include("coordinates.jl")
include("precompile.jl")
