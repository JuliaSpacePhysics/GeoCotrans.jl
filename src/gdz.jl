"""
    GeodeticPoint(lat, lon, alt = 0) <: AbstractPoint
    GeodeticPoint((lat, lon, alt))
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
GeodeticPoint(g::GeodeticPoint) = g
function GeodeticPoint(v)
    _pos_csys(v, (GEO, Geodetic))
    length(v) == 3 || throw(DimensionMismatch("expected 3 components, got $(length(v))"))
    return GeodeticPoint(v[1], v[2], v[3])
end

Base.promote_rule(::Type{GeodeticPoint{T1}}, ::Type{GeodeticPoint{T2}}) where {T1, T2} =
    GeodeticPoint{promote_type(T1, T2)}
Base.convert(::Type{GeodeticPoint{T}}, g::GeodeticPoint) where {T} =
    GeodeticPoint{T}(convert(T, g.lat), convert(T, g.lon), convert(T, g.alt))

frame(::GeodeticPoint) = GEO
representation(::GeodeticPoint) = Geodetic
_eltype_csys(::Type{<:GeodeticPoint}) = (GEO, Geodetic)
Base.Tuple(g::GeodeticPoint) = (g.lat, g.lon, g.alt)
Base.show(io::IO, g::GeodeticPoint) = print(io, "GeodeticPoint(lat=", g.lat, ", lon=", g.lon, ", alt=", g.alt, ")")
