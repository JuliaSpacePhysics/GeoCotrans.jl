to_cartesian(::Representation{:Spherical}, r) = sph2car(r)
to_cartesian(::Representation{:Cartesian3}, r) = r
to_cartesian(::Representation{:Geodetic}, r) = gdz2car(r)
from_cartesian(::Representation{:Spherical}, r) = car2sph(r)
from_cartesian(::Representation{:Cartesian3}, r) = r
from_cartesian(::Representation{:Geodetic}, r) = car2gdz(r)

# rows: unit vectors of `rep` at position `𝐫` (given in `rep`), in Cartesian components
_basis(::Representation{:Cartesian3}, 𝐫) = I
_basis(::Representation{:Spherical}, 𝐫) = ((_, θ, φ) = _components(𝐫); _sph_basis(sincos(θ)..., sincos(φ)...))
_basis(::Representation{:Geodetic}, 𝐫) = ((lat, lon) = _components(𝐫); _enu_basis(lat, lon))

transform_to(f0, f1, pos, t) = f0 == f1 ? pos : transform(f0 => f1, pos, t)

function transform_position(f0, r0, f1, r1, 𝐫, t)
    return f0 == f1 && r0 == r1 ? 𝐫 : transform((f0, r0) => (f1, r1), 𝐫, t)
end
