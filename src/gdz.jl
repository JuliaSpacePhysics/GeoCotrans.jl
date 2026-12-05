"""
    GDZ(lat, lon, alt = 0)
    GDZ(; lat, lon, alt = 0)

Geodetic (GDZ) coordinate in `GEO` on the WGS84 reference ellipsoid:
- `lat`: geodetic latitude [deg]
- `lon`: east longitude [deg]
- `alt`: ellipsoidal height [km]
"""
GDZ(ϕ, λ, h = 0) = CoordinateVector{typeof(GEO), Geodetic}(ϕ, λ, h)
# `GDZ()` is also the coordinate system `(GEO, Geodetic())`, so keywords can't be required
function GDZ(; lat = nothing, lon = nothing, alt = nothing)
    isnothing(lat) && isnothing(lon) && isnothing(alt) && return (GEO, Geodetic())
    (isnothing(lat) || isnothing(lon)) && throw(ArgumentError("GDZ: both `lat` and `lon` are required"))
    return GDZ(lat, lon, something(alt, 0))
end
getcsys(::typeof(GDZ)) = GDZ()
