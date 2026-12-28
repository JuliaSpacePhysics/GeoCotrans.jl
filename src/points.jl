"Supertype of non-Cartesian tagged positions"
abstract type AbstractPoint end

"""
    FrameVector(frame, x, y, z)

3-vector tagged with reference frame or local basis `frame`.

Supports within-frame 3D vector algebra (mixing frames throws) and broadcasts as a scalar.
Not an `AbstractVector`: destructure (`Br, Bθ, Bφ = B`), index (`v[i]`), or extract with
`SVector(v)`, `Vector(v)`, or `Tuple(v)`.
"""
struct FrameVector{F <: AbstractBasis, T}
    frame::F
    x::T
    y::T
    z::T
end
# Standalone value type (not `<: AbstractVector`): a FrameVector's identity includes its frame
# and it is a single datum for broadcasting, whereas AbstractArray assumes element-only equality
# and elementwise broadcasting/algebra across Base and LinearAlgebra.

FrameVector(f::AbstractBasis, x, y, z) = FrameVector(f, promote(x, y, z)...)
function FrameVector(f::AbstractBasis, v)
    _pos_csys(v, (f, Cartesian3))
    length(v) == 3 || throw(DimensionMismatch("expected 3 components, got $(length(v))"))
    return FrameVector(f, v[1], v[2], v[3])
end

Base.promote_rule(::Type{FrameVector{F, T1}}, ::Type{FrameVector{F, T2}}) where {F <: AbstractBasis, T1, T2} =
    FrameVector{F, promote_type(T1, T2)}
Base.convert(::Type{FrameVector{F, T}}, v::FrameVector{F}) where {F <: AbstractBasis, T} =
    FrameVector{F, T}(v.frame, convert(T, v.x), convert(T, v.y), convert(T, v.z))

Base.Tuple(v::FrameVector) = (v.x, v.y, v.z)
(::Type{SA})(v::FrameVector) where {SA <: SVector} = SA(Tuple(v))
Base.Vector(v::FrameVector) = [v.x, v.y, v.z]
Base.Vector{T}(v::FrameVector) where {T} = T[v.x, v.y, v.z]
Base.eltype(::Type{FrameVector{F, T}}) where {F, T} = T
Base.length(::FrameVector) = 3
Base.firstindex(::FrameVector) = 1
Base.lastindex(::FrameVector) = 3
Base.iterate(v::FrameVector, state...) = iterate(Tuple(v), state...)
Base.broadcastable(v::FrameVector) = Ref(v)

Base.@propagate_inbounds function Base.getindex(v::FrameVector, i::Integer)
    @boundscheck 1 <= i <= 3 || throw(BoundsError(v, i))
    return i == 1 ? v.x : i == 2 ? v.y : v.z
end
Base.show(io::IO, v::FrameVector) = print(io, v.frame, "(", v.x, ", ", v.y, ", ", v.z, ")")

frame(v::FrameVector) = v.frame
representation(::FrameVector) = Cartesian3

_same_frame(a::FrameVector, b::FrameVector) = a.frame == b.frame ? a.frame : _throw_same_frame(a.frame, b.frame)
@noinline _throw_same_frame(fa, fb) =
    throw(ArgumentError("frame mismatch: $(repr(fa)) vs $(repr(fb)); align with `transform($(repr(fa)), b, t)`"))

Base.:+(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), a.x + b.x, a.y + b.y, a.z + b.z)
Base.:-(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), a.x - b.x, a.y - b.y, a.z - b.z)
Base.:+(v::FrameVector) = v
Base.:-(v::FrameVector) = FrameVector(v.frame, -v.x, -v.y, -v.z)
Base.:*(s::Number, v::FrameVector) = FrameVector(v.frame, s * v.x, s * v.y, s * v.z)
Base.:*(v::FrameVector, s::Number) = FrameVector(v.frame, v.x * s, v.y * s, v.z * s)
Base.:/(v::FrameVector, s::Number) = FrameVector(v.frame, v.x / s, v.y / s, v.z / s)
LinearAlgebra.dot(a::FrameVector, b::FrameVector) = (_same_frame(a, b); dot(SVector(a), SVector(b)))
# Generic dot accepts iterables and would silently discard a lone frame tag.
LinearAlgebra.dot(a::FrameVector, b) = _throw_untagged_dot()
LinearAlgebra.dot(a, b::FrameVector) = _throw_untagged_dot()
@noinline _throw_untagged_dot() = throw(ArgumentError("dot requires two tagged vectors in the same frame; tag the other operand or extract components with SVector(v)"))
LinearAlgebra.cross(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), cross(SVector(a), SVector(b)))
LinearAlgebra.norm(v::FrameVector, p::Real = 2) = norm(SVector(v), p)
LinearAlgebra.normalize(v::FrameVector, p::Real = 2) = FrameVector(v.frame, normalize(SVector(v), p))
Base.zero(v::FrameVector) = FrameVector(v.frame, zero(v.x), zero(v.y), zero(v.z))
Base.zero(::Type{FrameVector{F, T}}) where {F <: AbstractBasis, T} =
    Base.issingletontype(F) ? FrameVector(F(), zero(T), zero(T), zero(T)) : throw(MethodError(zero, (FrameVector{F, T},)))

Base.:(==)(a::FrameVector, b::FrameVector) = a.frame == b.frame && Tuple(a) == Tuple(b)
Base.isequal(a::FrameVector, b::FrameVector) = isequal(a.frame, b.frame) && isequal(Tuple(a), Tuple(b))
Base.hash(v::FrameVector, h::UInt) = hash(Tuple(v), hash(v.frame, h))
Base.isapprox(a::FrameVector, b::FrameVector; kw...) = isapprox(a.frame, b.frame) && isapprox(SVector(a), SVector(b); kw...)

"""
    SphericalPoint(frame, r, θ, φ)
    SphericalPoint(frame, (r, θ, φ))

Point `(r, θ colatitude [rad], φ east longitude [rad])` in spherical coordinates of `frame`.
"""
struct SphericalPoint{F <: AbstractReferenceFrame, T} <: AbstractPoint
    frame::F
    r::T
    θ::T
    φ::T
end

SphericalPoint(f::AbstractReferenceFrame, r, θ, φ) = SphericalPoint(f, promote(r, θ, φ)...)
function SphericalPoint(f::AbstractReferenceFrame, rθφ)
    _pos_csys(rθφ, (f, Spherical))
    rθφ isa SphericalPoint && return SphericalPoint(f, rθφ.r, rθφ.θ, rθφ.φ)
    length(rθφ) == 3 || throw(DimensionMismatch("expected 3 components, got $(length(rθφ))"))
    return SphericalPoint(f, rθφ[1], rθφ[2], rθφ[3])
end

Base.promote_rule(::Type{SphericalPoint{F, T1}}, ::Type{SphericalPoint{F, T2}}) where {F <: AbstractReferenceFrame, T1, T2} =
    SphericalPoint{F, promote_type(T1, T2)}
Base.convert(::Type{SphericalPoint{F, T}}, s::SphericalPoint{F}) where {F <: AbstractReferenceFrame, T} =
    SphericalPoint{F, T}(s.frame, convert(T, s.r), convert(T, s.θ), convert(T, s.φ))

Base.Tuple(s::SphericalPoint) = (s.r, s.θ, s.φ)
Base.show(io::IO, s::SphericalPoint) =
    print(io, "SphericalPoint(", s.frame, ", r=", s.r, ", θ=", s.θ, ", φ=", s.φ, ")")

frame(s::SphericalPoint) = s.frame
representation(::SphericalPoint) = Spherical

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
Base.Tuple(g::GeodeticPoint) = (g.lat, g.lon, g.alt)
Base.show(io::IO, g::GeodeticPoint) = print(io, "GeodeticPoint(lat=", g.lat, ", lon=", g.lon, ", alt=", g.alt, ")")

Base.broadcastable(p::AbstractPoint) = Ref(p)
Base.:(==)(a::AbstractPoint, b::AbstractPoint) =
    frame(a) == frame(b) && representation(a) == representation(b) && Tuple(a) == Tuple(b)
Base.isequal(a::AbstractPoint, b::AbstractPoint) =
    isequal(frame(a), frame(b)) && representation(a) === representation(b) && isequal(Tuple(a), Tuple(b))
Base.hash(p::AbstractPoint, h::UInt) = hash(Tuple(p), hash(frame(p), hash(representation(p), h)))
Base.isapprox(a::AbstractPoint, b::AbstractPoint; kw...) =
    isapprox(frame(a), frame(b)) && representation(a) == representation(b) &&
    isapprox(to_cartesian(representation(a), a), to_cartesian(representation(b), b); kw...)

const _Tagged = Union{FrameVector, AbstractPoint}

# `==` and `≈` compare tagged `(frame, representation, components)` without implicit conversion
# (e.g. `GEO(1,0,0) ≈ SphericalPoint(GEO, 1, π/2, 0)` is `false`; convert with `GEO(s)` for geometric equality).
# Untagged operands remain `MethodError` on `≈`; array `≈` is per-sample so each point keeps its own tolerance.
Base.isapprox(::_Tagged, ::_Tagged; kw...) = false
_array_isapprox(a, b; kw...) = axes(a) == axes(b) && all(((x, y),) -> isapprox(x, y; kw...), zip(a, b))
Base.isapprox(a::AbstractArray{<:_Tagged}, b::AbstractArray{<:_Tagged}; kw...) = _array_isapprox(a, b; kw...)
Base.isapprox(a::AbstractArray{<:_Tagged}, b::AbstractArray; kw...) = _array_isapprox(a, b; kw...)
Base.isapprox(a::AbstractArray, b::AbstractArray{<:_Tagged}; kw...) = _array_isapprox(a, b; kw...)

(f::AbstractBasis)(x, y, z) = FrameVector(f, x, y, z)
(f::AbstractBasis)(𝐫) = FrameVector(f, 𝐫)
(f::AbstractBasis)(𝐫::AbstractPoint) = (_check_frame_match(f, frame(𝐫)); FrameVector(f, to_cartesian(representation(𝐫), 𝐫)))
