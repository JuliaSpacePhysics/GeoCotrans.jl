"Supertype of 3D vector bases (reference frames and local bases)."
abstract type AbstractBasis end

"Supertype of geocentric reference frames (positions and vectors)."
abstract type AbstractReferenceFrame <: AbstractBasis end

"Supertype of coordinate representations (`Cartesian3`, `Spherical`, `Geodetic`)."
abstract type AbstractRepresentation end

"Supertype of non-Cartesian tagged positions"
abstract type AbstractPoint end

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

Base.show(io::IO, ::Frame{S}) where {S} = print(io, S)
Base.show(io::IO, ::Representation{S}) where {S} = print(io, S)
# Parametrized bases/frames opt into value equality/hashing by defining `_frame_key(f)` as a tuple of `(Type, fields...)`.
_frame_key(::AbstractBasis) = nothing
Base.:(==)(a::AbstractBasis, b::AbstractBasis) =
    (ka = _frame_key(a); isnothing(ka) ? a === b : ka == _frame_key(b))
Base.isequal(a::AbstractBasis, b::AbstractBasis) =
    (ka = _frame_key(a); isnothing(ka) ? a === b : isequal(ka, _frame_key(b)))
Base.hash(f::AbstractBasis, h::UInt) =
    (k = _frame_key(f); isnothing(k) ? invoke(hash, Tuple{Any, UInt}, f, h) : hash(k, h))
Base.isapprox(a::AbstractBasis, b::AbstractBasis; kw...) = a == b
_require_frame(::AbstractReferenceFrame) = nothing
_require_frame(b::AbstractBasis) = throw(ArgumentError("$(repr(b)) is a vector basis, not a reference frame"))

"""
    FrameVector(frame, x, y, z)

Cartesian 3-vector tagged with reference frame or basis `frame`.

Supports within-frame 3D vector algebra (mixing frames throws) and broadcasts as a scalar.
Not an `AbstractVector`: access components via `v.x`/`v.y`/`v.z` or `v[i]`, or extract with `SVector(v)`, `Vector(v)`, or `Tuple(v)`.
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

_check_frame_match(expected, got) = expected == got || _throw_frame_mismatch(expected, got)
@noinline _throw_frame_mismatch(expected, got) =
    throw(ArgumentError("frame mismatch: expected $(repr(expected)), got $(repr(got))"))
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

_eltype_csys(::Type{<:FrameVector{F}}) where {F} = Base.issingletontype(F) ? (F(), Cartesian3) : nothing
_eltype_csys(::Type{<:SphericalPoint{F}}) where {F} = Base.issingletontype(F) ? (F(), Spherical) : nothing
_eltype_csys(::Type) = nothing

(f::AbstractBasis)(x, y, z) = FrameVector(f, x, y, z)
(f::AbstractBasis)(𝐫) = FrameVector(f, 𝐫)
(f::AbstractBasis)(𝐫::AbstractPoint) = (_check_frame_match(f, frame(𝐫)); FrameVector(f, to_cartesian(representation(𝐫), 𝐫)))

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
frame(v::FrameVector) = v.frame
frame(s::SphericalPoint) = s.frame
frame(f::AbstractBasis) = f
frame(csys::Tuple{AbstractBasis, AbstractRepresentation}) = csys[1]
# by name (`:GSE`, `"gse"`), e.g. from CDF `COORDINATE_SYSTEM` metadata. Symbols compare by identity so literals constant-fold.
@eval @inline function frame(s::Symbol)
    $((:(s === $(QuoteNode(n)) && return $n) for n in FRAME_NAMES)...)
    return nothing
end
@eval function frame(s::AbstractString)
    $((:(_iequal(s, $(String(n))) && return $n) for n in FRAME_NAMES)...)
    return nothing
end
# ASCII case-insensitive against an uppercase name; `⊻ 0x20` flips the case bit, valid only for letters
function _iequal(s, upper)
    s = codeunits(s)
    length(s) == ncodeunits(upper) || return false
    for i in eachindex(s)
        c, u = s[i], codeunit(upper, i)
        c == u || (c ⊻ 0x20 == u && UInt8('A') <= u <= UInt8('Z')) || return false
    end
    return true
end
@noinline _throw_unknown_frame(x) = throw(ArgumentError("unknown reference frame $(repr(x))"))
# geodetic coordinates are defined on the Earth's ellipsoid, so only in GEO
_check_csys(f::AbstractBasis, ::Representation{:Geodetic}) = f === GEO || throw(ArgumentError("geodetic coordinates are only defined in GEO, not $(repr(f))"))
_check_csys(::AbstractBasis, ::Representation{:Cartesian3}) = nothing
_check_csys(b::AbstractBasis, _) = _require_frame(b)
# Explicit constraints carried by a coordinate spec: `(frame | nothing, rep | nothing)`
_spec(::Nothing) = (nothing, nothing)
_spec(f::AbstractBasis) = (f, nothing)
_spec(r::AbstractRepresentation) = (r === Geodetic ? GEO : nothing, r)
_spec(csys::Tuple{AbstractBasis, AbstractRepresentation}) = csys
_spec(x) = _throw_unknown_frame(x)

@noinline _throw_rep_mismatch(expected, got) =
    throw(ArgumentError("representation mismatch: expected $(repr(expected)), got $(repr(got))"))
@noinline _throw_missing_frame(from) =
    throw(ArgumentError(isnothing(from) ? "missing reference frame" : "missing reference frame in $(repr(from))"))

# Merge user spec `from` against an input's intrinsic `(f_in, r_in)`, falling back to `default`. 
# A bare frame leaves `r_in` intact when known, else defaults to `Cartesian3`.
@inline function _merge_csys(from, (f_in, r_in), (f0, r0) = (nothing, Cartesian3))
    ff, rf = _spec(from)
    !isnothing(ff) && !isnothing(f_in) && _check_frame_match(ff, f_in)
    !isnothing(rf) && !isnothing(r_in) && (rf === r_in || _throw_rep_mismatch(rf, r_in))
    f = @something f_in ff f0 _throw_missing_frame(from)
    r = @something r_in rf (isnothing(ff) ? r0 : Cartesian3)
    _check_csys(f, r)
    return f, r
end

_csys(x, default = (nothing, Cartesian3)) = _merge_csys(x, (nothing, nothing), default)
_to_csys(to, f0) = (isnothing(to) && _throw_unknown_frame(to); _csys(to, (f0, Cartesian3)))
_pos_csys(x::_Tagged, from = nothing, _ = nothing) = _merge_csys(from, (frame(x), representation(x)))
_pos_csys(_, from, default = (nothing, Cartesian3)) = _csys(from, default)
"""
    representation(x) :: AbstractRepresentation or Nothing

Coordinate representation (`Cartesian3`, `Spherical`, `Geodetic`) of coordinate, model, or spec `x`, or `nothing` if untagged.
"""
representation(::Any) = nothing
representation(::AbstractBasis) = Cartesian3
representation(r::AbstractRepresentation) = r
representation(::FrameVector) = Cartesian3
representation(::SphericalPoint) = Spherical
representation(csys::Tuple{AbstractBasis, AbstractRepresentation}) = csys[2]
