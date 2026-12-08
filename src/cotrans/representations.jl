"""
    car2sph(x, y, z) -> [r, θ, φ]
    car2sph(Bx, By, Bz, x, y, z) -> [Br, Bθ, Bφ]

Cartesian position, or vector `B` at that position, to spherical, with `θ ∈ [0, π]` and `φ ∈ [0, 2π)` in radians (`φ = 0` on the polar axis).
Also `car2sph(xyz)`, `car2sph(B, xyz)`; likewise for [`sph2car`](@ref), [`car2sphd`](@ref), [`sphd2car`](@ref).
"""
car2sph(x, y, z) = SA[_sph_coords(x, y, z)...]

function _sph_coords(x, y, z)
    r = sqrt(x^2 + y^2 + z^2)
    θ = atan(hypot(x, y), z)
    φ = atan(y, x)
    (φ < 0) && (φ += oftype(φ, 2π))
    return r < 1.0e-10 * oneunit(r) ? (zero(r), zero(θ), zero(φ)) : (r, θ, φ)
end

function car2sph(Bx, By, Bz, x, y, z)
    r = sqrt(x^2 + y^2 + z^2)
    r < 1.0e-10 * oneunit(r) && return SA[float(Bz), zero(float(Bz)), zero(float(Bz))]
    ρ = sqrt(x^2 + y^2)
    sinφ, cosφ = iszero(ρ) ? (zero(ρ), one(ρ)) : (y / ρ, x / ρ)
    return _sph_basis(ρ / r, z / r, sinφ, cosφ) * SA[Bx, By, Bz]
end

"""
    sph2car(r, θ, φ) -> [x, y, z]
    sph2car(Br, Bθ, Bφ, r, θ, φ) -> [Bx, By, Bz]

Inverse of [`car2sph`](@ref).
"""
function sph2car(r, θ, φ)
    sinθ, cosθ = sincos(θ)
    sinφ, cosφ = sincos(φ)
    return SA[r * sinθ * cosφ, r * sinθ * sinφ, r * cosθ]
end

sph2car(Br, Bθ, Bφ, _, θ, φ) = transpose(_sph_basis(sincos(θ)..., sincos(φ)...)) * SA[Br, Bθ, Bφ]
sph2car(s::SphericalPoint) = sph2car(s.r, s.θ, s.φ)
sph2car(B, s::SphericalPoint) = sph2car(B..., s.r, s.θ, s.φ)

# rows: r̂, θ̂, φ̂
_sph_basis(sinθ, cosθ, sinφ, cosφ) = SA[
    sinθ * cosφ sinθ * sinφ cosθ
    cosθ * cosφ cosθ * sinφ -sinθ
    -sinφ cosφ zero(sinφ)
]

"""
    car2sphd(x, y, z) -> [r, θ, φ]
    car2sphd(Bx, By, Bz, x, y, z) -> [Br, Bθ, Bφ]

[`car2sph`](@ref) with angles in degrees.
"""
function car2sphd(x, y, z)
    r, θ, φ = car2sph(x, y, z)
    return SA[r, rad2deg(θ), rad2deg(φ)]
end
car2sphd(Bx, By, Bz, x, y, z) = car2sph(Bx, By, Bz, x, y, z)

"""
    sphd2car(r, θ, φ) -> [x, y, z]
    sphd2car(Br, Bθ, Bφ, r, θ, φ) -> [Bx, By, Bz]

[`sph2car`](@ref) with angles in degrees.
"""
sphd2car(r, θ, φ) = sph2car(r, deg2rad(θ), deg2rad(φ))
sphd2car(Br, Bθ, Bφ, r, θ, φ) = sph2car(Br, Bθ, Bφ, r, deg2rad(θ), deg2rad(φ))

"""
    gdz2sph(lat, lon, alt) -> [r, θ, φ]

Geodetic `(lat [deg], lon [deg], alt [km])` to spherical GEO `(r [Re], θ [rad], φ [rad])`.
"""
function gdz2sph(lat, lon, alt)
    ρ, z = _gdz_meridian(lat, alt)
    return SA[hypot(ρ, z) / R🜨, atan(ρ, z), deg2rad(lon)]
end
gdz2sph(r) = gdz2sph(r...)
gdz2sph(g::GeodeticPoint) = gdz2sph(g.lat, g.lon, g.alt)

"""
    gdz2car(lat, lon, alt; scale = R🜨) -> [x, y, z]

Geodetic to Cartesian GEO in units of `scale` [km].
"""
function gdz2car(lat, lon, alt; scale = R🜨)
    ρ, z = _gdz_meridian(lat, alt)
    sinλ, cosλ = sincosd(lon)
    return SA[ρ * cosλ, ρ * sinλ, z] ./ scale
end
gdz2car(r; kw...) = gdz2car(r...; kw...)
gdz2car(g::GeodeticPoint; kw...) = gdz2car(g.lat, g.lon, g.alt; kw...)

# (ρ, z) [km] in the meridian plane
function _gdz_meridian(lat, alt)
    sinφ, cosφ = sincosd(lat)
    N = EARTH_A2 / sqrt(EARTH_A2 * cosφ^2 + EARTH_B2 * sinφ^2)  # prime vertical radius of curvature
    return (N + alt) * cosφ, (N * EARTH_B2 / EARTH_A2 + alt) * sinφ
end

"""
    car2gdz(x, y, z; scale = R🜨) -> [lat, lon, alt]

Inverse of [`gdz2car`](@ref) by Bowring's (1976) formula, as in
[CoordRefSystems.jl](https://github.com/JuliaEarth/CoordRefSystems.jl/blob/main/src/crs/geographic/geodetic.jl).
"""
function car2gdz(x, y, z; scale = R🜨)
    x, y, z = x * scale, y * scale, z * scale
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

car2gdz(r; kw...) = car2gdz(r...; kw...)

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
to_cartesian(::Representation{:Geodetic}, r) = gdz2car(r)
from_cartesian(::Representation{:Spherical}, r) = car2sph(r)
from_cartesian(::Representation{:Cartesian3}, r) = r
from_cartesian(::Representation{:Geodetic}, r) = car2gdz(r)

_local_frame(f, ::Representation{:Cartesian3}, 𝐫) = f
_local_frame(f, ::Representation{:Spherical}, 𝐫) = ((_, θ, φ) = _components(𝐫); SphericalBasis(f, θ, φ))
_local_frame(_, ::Representation{:Geodetic}, 𝐫) = ((lat, lon) = _components(𝐫); ENUBasis(lat, lon))

function transform_position(f0, r0, f1, r1, 𝐫, t)
    f0 == f1 && return r0 == r1 ? 𝐫 : from_cartesian(r1, to_cartesian(r0, 𝐫))
    return transform((f0, r0) => (f1, r1), 𝐫, t)
end
