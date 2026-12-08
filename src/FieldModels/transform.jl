to_cartesian(::Representation{:Spherical}, r) = sph2car(r)
to_cartesian(::Representation{:Cartesian3}, r) = r
to_cartesian(::Representation{:Geodetic}, r) = gdz2car(r)
from_cartesian(::Representation{:Spherical}, r) = car2sph(r)
from_cartesian(::Representation{:Cartesian3}, r) = r
from_cartesian(::Representation{:Geodetic}, r) = car2gdz(r)

# frame whose axes are the unit vectors of `r` at position `𝐫`, given in `(f, r)`
_local_frame(f, ::Representation{:Cartesian3}, 𝐫) = f
_local_frame(f, ::Representation{:Spherical}, 𝐫) = ((_, θ, φ) = _components(𝐫); SphericalBasis(f, θ, φ))
_local_frame(_, ::Representation{:Geodetic}, 𝐫) = ((lat, lon) = _components(𝐫); ENUBasis(lat, lon))

function transform_position(f0, r0, f1, r1, 𝐫, t)
    f0 == f1 && return r0 == r1 ? 𝐫 : from_cartesian(r1, to_cartesian(r0, 𝐫))
    return transform((f0, r0) => (f1, r1), 𝐫, t)
end
