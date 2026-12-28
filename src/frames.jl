"Supertype of 3D vector bases (reference frames and local bases)."
abstract type AbstractBasis end

"Supertype of geocentric reference frames (positions and vectors)."
abstract type AbstractReferenceFrame <: AbstractBasis end

"Supertype of coordinate representations (`Cartesian3`, `Spherical`, `Geodetic`)."
abstract type AbstractRepresentation end

"Named singleton reference frame (e.g. `GEO = Frame{:GEO}()`, `GSM = Frame{:GSM}()`)."
struct Frame{S} <: AbstractReferenceFrame end

"Named singleton coordinate representation (e.g. `Spherical = Representation{:Spherical}()`)."
struct Representation{S} <: AbstractRepresentation end

"Cartesian `(x, y, z)` coordinate representation."
const Cartesian3 = Representation{:Cartesian3}()

"Spherical `(r, θ colatitude [rad], φ east longitude [rad])` coordinate representation."
const Spherical = Representation{:Spherical}()

"Geodetic `(lat [deg], lon [deg], alt [km])` coordinate representation in `GEO` on WGS84."
const Geodetic = Representation{:Geodetic}()

Base.Symbol(::Frame{S}) where {S} = S
Base.show(io::IO, f::Frame) = print(io, Symbol(f))
Base.show(io::IO, ::Representation{S}) where {S} = print(io, S)
Base.broadcastable(b::AbstractBasis) = Ref(b)
Base.broadcastable(r::AbstractRepresentation) = Ref(r)
# Parametrized bases/frames opt into value equality/hashing by defining `_frame_key(f)` as a tuple of `(Type, fields...)`.
_frame_key(::AbstractBasis) = nothing
Base.:(==)(a::AbstractBasis, b::AbstractBasis) =
    (ka = _frame_key(a); isnothing(ka) ? a === b : ka == _frame_key(b))
Base.isequal(a::AbstractBasis, b::AbstractBasis) =
    (ka = _frame_key(a); isnothing(ka) ? a === b : isequal(ka, _frame_key(b)))
Base.hash(f::AbstractBasis, h::UInt) =
    (k = _frame_key(f); isnothing(k) ? invoke(hash, Tuple{Any, UInt}, f, h) : hash(k, h))
Base.isapprox(a::AbstractBasis, b::AbstractBasis; kw...) = a == b

const FrameDescriptions = Dict(
    :GEI => "Geocentric Equatorial Inertial (GEI) reference frame.",
    :GEO => "Geocentric Geographic (GEO) reference frame.",
    :GSM => "Geocentric Solar Magnetospheric (GSM) reference frame.",
    :GSE => "Geocentric Solar Ecliptic (GSE) reference frame.",
    :MAG => "Geomagnetic (MAG) reference frame.",
    :SM => "Solar Magnetic (SM) reference frame.",
    :J2000 => "J2000 Geocentric Equatorial (J2000, EME2000) reference frame.",
)

const FrameDefinitions = Dict(
    :GEI => "Z-axis is parallel to Earth's rotation axis (positive northward). X-axis points toward the vernal equinox (first point of Aries) of date. As in SPEDAS, mean and true of date (differing by nutation, < 20″, under the 0.01° accuracy) are not distinguished; J2000 maps to true of date.",
    :J2000 => "Like GEI, but fixed at the mean equator and equinox of the J2000.0 epoch (2000-01-01T12:00 TT). Inertial.",
    :GEO => "Z-axis is parallel to Earth's rotation axis (positive northward). X-axis passes through the intersection of the equator and the Greenwich meridian. Rotates with Earth.",
    :GSE => "X points sunward from Earth's center. Z-axis is perpendicular to the ecliptic plane (positive north).",
    :SM => "Z-axis is parallel to Earth's magnetic dipole axis (positive northward). The X-Z plane contains the Earth-Sun direction.",
    :GSM => "X points sunward from Earth's center. The X-Z plane is defined to contain Earth's dipole axis (positive North).",
    :MAG => "Z-axis is parallel to Earth's magnetic dipole axis (positive northward). Y-axis is perpendicular to the plane containing the dipole and Earth's rotation axis."
)

const FRAME_NAMES = (:GEI, :GEO, :GSM, :GSE, :MAG, :SM, :J2000)

for sys in FRAME_NAMES
    doc = """$(FrameDescriptions[sys])

    $(get(FrameDefinitions, sys, ""))
    """

    @eval begin
        const $sys = Frame{$(QuoteNode(sys))}()
        @doc $doc $sys
        export $sys
    end
end

description(::Frame{S}) where {S} = FrameDescriptions[S]

"""
    frame(x) :: AbstractBasis or Nothing

Reference frame or basis of coordinate, model, or spec `x`, or look up a frame by name (e.g. `frame("gse") === GSE`, case-insensitive).
Returns `nothing` for untagged values or unknown names.
"""
frame(::Any) = nothing
frame(f::AbstractBasis) = f
const NAMED_FRAMES = Dict(String(n) => Frame{n}() for n in FRAME_NAMES)
frame(s::AbstractString) = get(NAMED_FRAMES, uppercase(s), nothing)
frame(s::Symbol) = frame(String(s))

"""
    representation(x) :: AbstractRepresentation or Nothing

Coordinate representation (`Cartesian3`, `Spherical`, `Geodetic`) of coordinate, model, or spec `x`, or `nothing` if untagged.
"""
representation(::Any) = nothing
representation(::AbstractBasis) = Cartesian3
representation(r::AbstractRepresentation) = r
