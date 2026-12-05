# `_axes(b, w)`: rows are the basis vectors in `parent_frame(b)`, parameters mapped by `w`.
# Compare orientations for wrapped angles and 0/2π or -180°/+180° seams;
_basis_isapprox(a, b; kw...) =
    isapprox(parent_frame(a), parent_frame(b)) && isapprox(_axes(a, identity), _axes(b, identity); kw...)

"""
    ENUBasis(g::GeodeticPoint)
    ENUBasis(lat, lon)

Local East-North-Up axes at geodetic `(lat [deg], lon [deg])`.
Vector basis for fields and directions, not topocentric positions.
"""
struct ENUBasis{T} <: AbstractBasis
    lat::T
    lon::T
end
ENUBasis(lat, lon) = ENUBasis(promote(lat, lon)...)
ENUBasis(g::GeodeticPoint) = ENUBasis(g.lat, g.lon)

_frame_key(b::ENUBasis) = (ENUBasis, b.lat, b.lon)
Base.isapprox(a::ENUBasis, b::ENUBasis; kw...) = _basis_isapprox(a, b; kw...)
Base.show(io::IO, b::ENUBasis) = print(io, "ENUBasis(lat=", b.lat, ", lon=", b.lon, ")")

parent_frame(::ENUBasis) = GEO
_axes(b::ENUBasis, w) = _enu_basis(w(b.lat), w(b.lon))
rotation_from_parent(b::ENUBasis, _) = _axes(b, _wide)

"""
    SphericalBasis(pos)
    SphericalBasis(frame, θ, φ)

Local `(r̂, θ̂, φ̂)` axes of `frame` at colatitude `θ` and east longitude `φ` [rad], or at tagged position `pos`.
"""
struct SphericalBasis{F <: AbstractReferenceFrame, T} <: AbstractBasis
    frame::F
    θ::T
    φ::T
end
SphericalBasis(f::AbstractReferenceFrame, θ, φ) = SphericalBasis(f, promote(θ, φ)...)
SphericalBasis(s::SphericalPoint) = SphericalBasis(s.frame, s.θ, s.φ)
SphericalBasis(g::GeodeticPoint) = ((_, θ, φ) = gdz2sph(g); SphericalBasis(GEO, θ, φ))
SphericalBasis(v::FrameVector{<:AbstractReferenceFrame}) = ((_, θ, φ) = _sph_coords(v.x, v.y, v.z); SphericalBasis(v.frame, θ, φ))

_frame_key(b::SphericalBasis) = (SphericalBasis, b.frame, b.θ, b.φ)
Base.isapprox(a::SphericalBasis, b::SphericalBasis; kw...) = _basis_isapprox(a, b; kw...)
Base.show(io::IO, b::SphericalBasis) = print(io, "SphericalBasis(", b.frame, ", θ=", b.θ, ", φ=", b.φ, ")")

parent_frame(b::SphericalBasis) = b.frame
_axes(b::SphericalBasis, w) = _sph_basis(sincos(w(b.θ))..., sincos(w(b.φ))...)
rotation_from_parent(b::SphericalBasis, _) = _axes(b, _wide)
