"""
    car2sph(x, y, z) -> [r, θ, φ]
    car2sph(Bx, By, Bz, x, y, z) -> [Br, Bθ, Bφ]

Cartesian to spherical in radians: colatitude `θ ∈ [0, π]`, `φ ∈ [0, 2π)`. Undefined angles (polar axis, origin) are 0; `B` is projected onto the basis at those angles.
Also `car2sph(xyz)`, `car2sph(B, xyz)`.
"""
car2sph(x, y, z) = SA[_sph_coords(x, y, z)...]

function _sph_coords(x, y, z)
    ρ² = muladd(x, x, y * y)
    ρ = sqrt(ρ²)
    r = sqrt(muladd(z, z, ρ²))
    θ = atan(ρ, z)
    φ = iszero(ρ) ? zero(θ) : atan(y, x)
    (φ < 0) && (φ += oftype(φ, 2π))
    return iszero(r) ? (zero(r), zero(θ), zero(φ)) : (r, θ, φ)
end

function car2sph(Bx, By, Bz, x, y, z)
    ρ² = muladd(x, x, y * y)
    ρ = sqrt(ρ²)
    r = sqrt(muladd(z, z, ρ²))
    sinθ, cosθ = iszero(r) ? (zero(r), one(r)) : (ρ / r, z / r)
    sinφ, cosφ = iszero(ρ) ? (zero(ρ), one(ρ)) : (y / ρ, x / ρ)
    return _sph_basis(sinθ, cosθ, sinφ, cosφ) * SA[Bx, By, Bz]
end

"""
    sph2car(r, θ, φ) -> [x, y, z]
    sph2car(Br, Bθ, Bφ, r, θ, φ) -> [Bx, By, Bz]

Inverse of [`car2sph`](@ref).
"""
function sph2car(r, θ, φ)
    r, θ, φ = promote(r, θ, φ)
    sinθ, cosθ = sincos(θ)
    sinφ, cosφ = sincos(φ)
    return SA[r * sinθ * cosφ, r * sinθ * sinφ, r * cosθ]
end

sph2car(Br, Bθ, Bφ, _, θ, φ) = transpose(_sph_basis(sincos(θ)..., sincos(φ)...)) * SA[Br, Bθ, Bφ]
sph2car(s::SphericalPoint) = sph2car(s.r, s.θ, s.φ)
sph2car(r::_Tagged) = throw(ArgumentError("expected spherical coordinates, got $(typeof(r))"))
car2sph(r::AbstractPoint) = throw(ArgumentError("expected Cartesian coordinates, got $(typeof(r))"))

# rows: r̂, θ̂, φ̂
_sph_basis(sinθ, cosθ, sinφ, cosφ) = SA[
    sinθ * cosφ sinθ * sinφ cosθ
    cosθ * cosφ cosθ * sinφ -sinθ
    -sinφ cosφ zero(sinφ)
]

"""
    gdz2sph(lat, lon, alt) -> [r, θ, φ]

Geodetic `(lat [deg], lon [deg], alt [km])` to spherical GEO `(r [Re], θ [rad], φ [rad])`.
"""
function gdz2sph(lat, lon, alt)
    ρ, z = _gdz_meridian(lat, alt)
    return SA[hypot(ρ, z) / RE, atan(ρ, z), deg2rad(mod(lon, 360))]
end
gdz2sph(r) = (_pos_csys(r, (GEO, Geodetic)); gdz2sph(r...))
gdz2sph(g::GeodeticPoint) = gdz2sph(g.lat, g.lon, g.alt)

"""
    gdz2car(lat, lon, alt) -> [x, y, z]

Geodetic `(lat [deg], lon [deg], alt [km])` to Cartesian GEO [Re].
"""
function gdz2car(lat, lon, alt)
    ρ, z = _gdz_meridian(lat, alt)
    sinλ, cosλ = sincosd(lon)
    return SA[ρ * cosλ, ρ * sinλ, z] ./ RE
end
gdz2car(r) = (_pos_csys(r, (GEO, Geodetic)); gdz2car(r...))
gdz2car(g::GeodeticPoint) = gdz2car(g.lat, g.lon, g.alt)

# (ρ, z) [km] in the meridian plane
function _gdz_meridian(lat, alt)
    sinφ, cosφ = sincosd(lat)
    N = EARTH_A2 / sqrt(EARTH_A2 * cosφ^2 + EARTH_B2 * sinφ^2)  # prime vertical radius of curvature
    return (N + alt) * cosφ, (N * EARTH_B2 / EARTH_A2 + alt) * sinφ
end

"""
    car2gdz(x, y, z) -> [lat, lon, alt]

Inverse of [`gdz2car`](@ref) by Bowring's (1976) formula.
"""
function car2gdz(x, y, z)
    # Bowring (1976), matching https://github.com/JuliaEarth/CoordRefSystems.jl/blob/main/src/crs/geographic/geodetic.jl
    x, y, z = x * RE, y * RE, z * RE
    a, b = EARTH_A, EARTH_B
    e² = (a^2 - b^2) / a^2
    e′² = e² / (1 - e²)
    p = sqrt(x^2 + y^2)
    ψ = atan(a * z, b * p)  # parametric latitude
    φ = atan(z + b * e′² * sin(ψ)^3, p - a * e² * cos(ψ)^3)
    sinφ, cosφ = sincos(φ)
    # p / cosφ - N would divide by cosφ ≈ 0 at the poles
    h = p * cosφ + z * sinφ - a * sqrt(1 - e² * sinφ^2)
    return SA[rad2deg(φ), rad2deg(atan(y, x)), h]
end

car2gdz(r) = (_pos_csys(r, (GEO, Cartesian3)); car2gdz(r...))

# rows: ê, n̂, û at geodetic (lat, lon) [deg]
function _enu_basis(lat, lon)
    sinφ, cosφ = sincosd(lat)
    sinλ, cosλ = sincosd(lon)
    return SA[
        -sinλ cosλ zero(sinλ)
        -sinφ * cosλ -sinφ * sinλ cosφ
        cosφ * cosλ cosφ * sinλ sinφ
    ]
end

to_cartesian(::Representation{:Spherical}, r) = sph2car(r)
to_cartesian(::Representation{:Cartesian3}, r) = r
to_cartesian(::Representation{:Cartesian3}, v::FrameVector) = SVector(v)
to_cartesian(::Representation{:Geodetic}, r) = gdz2car(r)
from_cartesian(::Representation{:Spherical}, r) = car2sph(r)
from_cartesian(::Representation{:Cartesian3}, r) = r
from_cartesian(::Representation{:Geodetic}, r) = car2gdz(r)

_local_frame(f, ::Representation{:Cartesian3}, 𝐫) = f
_local_frame(f, ::Representation{:Spherical}, 𝐫) = ((_, θ, φ) = _components(𝐫); SphericalBasis(f, θ, φ))
_local_frame(_, ::Representation{:Geodetic}, 𝐫) = ((lat, lon) = _components(𝐫); ENUBasis(lat, lon))

function transform_position(f0, r0, f1, r1, 𝐫, t)
    f0 == f1 && r0 == r1 && return 𝐫
    return from_cartesian(r1, _rotate(f0, f1, to_cartesian(r0, 𝐫), t))
end
