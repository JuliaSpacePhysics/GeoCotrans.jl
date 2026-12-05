using StaticArrays: Size

abstract type AbstractReferenceFrame end
abstract type AbstractRepresentation end

"Named singleton reference frame (e.g. `GEO = Frame{:GEO}()`, `GSM = Frame{:GSM}()`)."
struct Frame{S} <: AbstractReferenceFrame end

struct Cartesian3 <: AbstractRepresentation end
struct Spherical <: AbstractRepresentation end
struct Geodetic <: AbstractRepresentation end

"""
    getcsys(x)

Coordinate system `(frame, representation)` of coordinate `x`; `nothing` if unknown.
"""
getcsys(::Any) = nothing

include("FieldModels/FieldModels.jl")

"""
    CoordinateVector{F, R}(x, y, z) <: FieldVector{3}

`FieldVector` tagged with reference frame `F` and representation `R` (`Cartesian3` by default).

`getcsys(v)` returns `(F(), R())`.
"""
struct CoordinateVector{F, R, T} <: FieldVector{3, T}
    x::T
    y::T
    z::T
    CoordinateVector{F, R, T}(x, y, z) where {F, R, T} = (_check_csys(F(), R()); new{F, R, T}(x, y, z))
end

function CoordinateVector{F, R}(x::T, y::T, z::T) where {F, R, T}
    return CoordinateVector{F, R, T}(x, y, z)
end

CoordinateVector{F}(x, y, z) where {F} = CoordinateVector{F, Cartesian3}(x, y, z)
CoordinateVector{F, R}(x, y, z) where {F, R} =
    CoordinateVector{F, R}(promote(x, y, z)...)

_cartesian(x) = x
_cartesian(x::CoordinateVector{F, R}) where {F, R} = to_cartesian(R(), x)

StaticArrays.similar_type(::Type{CoordinateVector{C, R, T1}}, ::Type{T2}, ::Size{(3,)}) where {C, R, T1, T2} =
    CoordinateVector{C, R, T2}

(f::Frame)(x, y, z) = CoordinateVector{typeof(f)}(x, y, z)
function (f::Frame)(𝐫)
    @assert length(𝐫) == 3
    c = frame(𝐫)
    !isnothing(c) && @assert c === f
    x = _cartesian(𝐫)
    return CoordinateVector{typeof(f)}(x[1], x[2], x[3])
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

getcsys(::CoordinateVector{C, R}) where {C, R} = (C(), R())

# get the reference frame
frame(::Any) = nothing
frame(::CoordinateVector{F}) where {F} = F()
frame(f::AbstractReferenceFrame) = f
frame(csys::Tuple{AbstractReferenceFrame, AbstractRepresentation}) = csys[1]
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
framename(f::AbstractReferenceFrame) = nameof(typeof(f))
framename(x) = framename(_checked_frame(x))
_checked_frame(x) = @something frame(x) throw(ArgumentError("unknown reference frame $(repr(x))"))
# geodetic coordinates are defined on the Earth's ellipsoid, so only in GEO
_check_csys(f, ::Geodetic) = f === GEO || throw(ArgumentError("geodetic coordinates are only defined in GEO, not $(repr(f))"))
_check_csys(f, r) = nothing
# `(frame, representation)` of spec `x` (a frame, a representation, or
# a `(frame, representation)` tuple), filling what `x` leaves out from `default`
function _csys(x, (f0, r0) = (nothing, Cartesian3()))
    f, r = frame(x), representation(x)
    isnothing(f) && isnothing(r) && _checked_frame(x)
    r = something(r, r0)
    f = @something f (r isa Geodetic ? GEO : f0) _checked_frame(x)
    _check_csys(f, r)
    return f, r
end
# names give a runtime-typed frame; converting at the caller keeps everything downstream specialized
_csys(x::Union{Symbol, AbstractString}, _ = nothing) = throw(ArgumentError("frame names are not coordinate specs; use `GeoCotrans.frame($(repr(x)))`"))
_csys(::Nothing, (f0, r0) = (nothing, Cartesian3())) = (_checked_frame(f0), r0)
# untagged positions carry no coordinate system
_pos_csys(x::CoordinateVector, _) = (frame(x), representation(x))
_pos_csys(_, default) = default
# get the coordinate representation
representation(::Any) = nothing
representation(::AbstractReferenceFrame) = Cartesian3()
representation(r::AbstractRepresentation) = r
representation(::CoordinateVector{F, R}) where {F, R} = R()
representation(csys::Tuple{AbstractReferenceFrame, AbstractRepresentation}) = csys[2]
