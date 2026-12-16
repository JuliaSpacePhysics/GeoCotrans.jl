"""
    GeodeticPoint(lat, lon, alt = 0) <: AbstractPoint
    GeodeticPoint(; lat, lon, alt = 0)

Geodetic point in `GEO` on the WGS84 reference ellipsoid:
- `lat`: geodetic latitude [deg]
- `lon`: east longitude [deg]
- `alt`: ellipsoidal height [km]
"""
struct GeodeticPoint{T} <: AbstractPoint
    lat::T
    lon::T
    alt::T
end

GeodeticPoint(lat, lon, alt = 0) = GeodeticPoint(promote(lat, lon, alt)...)
GeodeticPoint(; lat, lon, alt = 0) = GeodeticPoint(lat, lon, alt)

frame(::GeodeticPoint) = GEO
representation(::GeodeticPoint) = Geodetic
_eltype_csys(::Type{<:GeodeticPoint}) = (GEO, Geodetic)
Base.Tuple(g::GeodeticPoint) = (g.lat, g.lon, g.alt)
Base.show(io::IO, g::GeodeticPoint) = print(io, "GeodeticPoint(lat=", g.lat, ", lon=", g.lon, ", alt=", g.alt, ")")
