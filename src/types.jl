abstract type AbstractBasis end
abstract type AbstractReferenceFrame <: AbstractBasis end
abstract type AbstractRepresentation end

"Supertype of non-Cartesian tagged positions"
abstract type AbstractPoint end

"Named singleton reference frame (e.g. `GEO = Frame{:GEO}()`, `GSM = Frame{:GSM}()`)."
struct Frame{S} <: AbstractReferenceFrame end

"Named singleton coordinate representation (e.g. `Spherical = Representation{:Spherical}()`)."
struct Representation{S} <: AbstractRepresentation end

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

Cartesian 3-vector (position or field vector) tagged with reference frame `frame`.
Frame callables build it directly: `GEO(x, y, z)`, `GSM(x, y, z)`.

Operations that commute with rotations keep the tag: `+`, `-`, scalar `*` and `/`, `×`, `normalize`;
`⋅`, `norm` give scalars.
Other operations (broadcasting, `M * v`, …) act on components and return an untagged `SVector`.
"""
struct FrameVector{F <: AbstractBasis, T} <: StaticVector{3, T}
    frame::F
    x::T
    y::T
    z::T
end

FrameVector(f::AbstractBasis, x, y, z) = FrameVector(f, promote(x, y, z)...)
FrameVector(f::AbstractBasis, v) = FrameVector(f, v[1], v[2], v[3])

Base.@propagate_inbounds function Base.getindex(v::FrameVector, i::Int)
    @boundscheck 1 <= i <= 3 || throw(BoundsError(v, i))
    return i == 1 ? v.x : i == 2 ? v.y : v.z
end
_svec(v::FrameVector) = SVector(v.x, v.y, v.z)
# the type alone hides a frame's parameters (`GSW(v)`, `ENUBasis(lat, lon)`)
Base.summary(io::IO, v::FrameVector) = print(io, "3-element FrameVector in ", v.frame, " (", eltype(v), ")")

_check_frame_match(expected, got) = expected == got || _throw_frame_mismatch(expected, got)
@noinline _throw_frame_mismatch(expected, got) =
    throw(ArgumentError("frame mismatch: expected $(repr(expected)), got $(repr(got))"))
_same_frame(a::FrameVector, b::FrameVector) = a.frame == b.frame ? a.frame : _throw_same_frame(a.frame, b.frame)
@noinline _throw_same_frame(fa, fb) =
    throw(ArgumentError("frame mismatch: $(repr(fa)) vs $(repr(fb)); align with `transform(frame(a), b, t)`"))

Base.:+(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), _svec(a) + _svec(b))
Base.:-(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), _svec(a) - _svec(b))
Base.:-(v::FrameVector) = FrameVector(v.frame, -_svec(v))
Base.:*(s::Number, v::FrameVector) = FrameVector(v.frame, s * _svec(v))
Base.:*(v::FrameVector, s::Number) = FrameVector(v.frame, _svec(v) * s)
Base.:/(v::FrameVector, s::Number) = FrameVector(v.frame, _svec(v) / s)
LinearAlgebra.dot(a::FrameVector, b::FrameVector) = (_same_frame(a, b); dot(_svec(a), _svec(b)))
LinearAlgebra.cross(a::FrameVector, b::FrameVector) = FrameVector(_same_frame(a, b), cross(_svec(a), _svec(b)))
LinearAlgebra.normalize(v::FrameVector) = FrameVector(v.frame, normalize(_svec(v)))

Base.:(==)(a::FrameVector, b::FrameVector) = a.frame == b.frame && _svec(a) == _svec(b)
Base.isequal(a::FrameVector, b::FrameVector) = isequal(a.frame, b.frame) && isequal(_svec(a), _svec(b))
Base.isapprox(a::FrameVector, b::FrameVector; kw...) = isapprox(a.frame, b.frame) && isapprox(_svec(a), _svec(b); kw...)

"""
    SphericalPoint(frame, r, θ, φ)
    SphericalPoint(frame, (r, θ, φ))

Point `(r, θ colatitude [rad], φ east longitude [rad])` in spherical coordinates of `frame`.
"""
struct SphericalPoint{F <: AbstractReferenceFrame, R, A} <: AbstractPoint
    frame::F
    r::R
    θ::A
    φ::A
end

function SphericalPoint(f::AbstractReferenceFrame, r, θ, φ)
    r, θ, φ = _promote_point(r, θ, φ)
    return SphericalPoint{typeof(f), typeof(r), typeof(θ)}(f, r, θ, φ)
end
SphericalPoint(f, rθφ) = SphericalPoint(f, rθφ[1], rθφ[2], rθφ[3])

Base.Tuple(s::SphericalPoint) = (s.r, s.θ, s.φ)
Base.show(io::IO, s::SphericalPoint) =
    print(io, "SphericalPoint(", s.frame, ", r=", s.r, ", θ=", s.θ, ", φ=", s.φ, ")")

# a length (possibly Unitful) and two angles; unitless components share one type
_promote_point(len::Real, a::Real, b::Real) = promote(len, a, b)
_promote_point(len, a, b) = (len, promote(a, b)...)

Base.broadcastable(p::AbstractPoint) = Ref(p)
Base.:(==)(a::AbstractPoint, b::AbstractPoint) =
    frame(a) == frame(b) && representation(a) == representation(b) && Tuple(a) == Tuple(b)
Base.isequal(a::AbstractPoint, b::AbstractPoint) =
    isequal(frame(a), frame(b)) && representation(a) === representation(b) && isequal(Tuple(a), Tuple(b))
Base.hash(p::AbstractPoint, h::UInt) = hash(Tuple(p), hash(frame(p), hash(representation(p), h)))
Base.isapprox(a::AbstractPoint, b::AbstractPoint; kw...) =
    isapprox(frame(a), frame(b)) && representation(a) == representation(b) && _tuple_isapprox(Tuple(a), Tuple(b); kw...)
_tuple_isapprox(a::Tuple{Real, Real, Real}, b::Tuple{Real, Real, Real}; kw...) =
    isapprox(SVector(a), SVector(b); kw...)
_tuple_isapprox(a::Tuple, b::Tuple; kw...) =
    all(((x, y),) -> isapprox(x, y; kw...), zip(a, b))

const _Tagged = Union{FrameVector, AbstractPoint}

_eltype_csys(::Type{<:FrameVector{F}}) where {F} = Base.issingletontype(F) ? (F(), Cartesian3) : nothing
_eltype_csys(::Type{<:SphericalPoint{F}}) where {F} = Base.issingletontype(F) ? (F(), Spherical) : nothing
_eltype_csys(::Type) = nothing

_cartesian(x) = x
_cartesian(x::AbstractPoint) = to_cartesian(representation(x), x)

(f::AbstractBasis)(x, y, z) = FrameVector(f, x, y, z)
function (f::AbstractBasis)(𝐫)
    c = frame(𝐫)
    isnothing(c) || _check_frame_match(f, c)
    x = _cartesian(𝐫)
    length(x) == 3 || throw(DimensionMismatch("expected 3 components, got $(length(x))"))
    return FrameVector(f, x)
end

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
"Canonical symbol name of reference frame `x` (e.g. `framename(GSM) === :GSM`)."
framename(::Frame{S}) where {S} = S
framename(f::AbstractBasis) = nameof(typeof(f))
framename(x) = framename(@something frame(x) _throw_unknown_frame(x))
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
