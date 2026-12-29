# Resolve user coordinate specs (`from`/`to`: frame, representation, or tuple) against the tags inputs carry

_require_frame(::AbstractReferenceFrame) = nothing
_require_frame(b::AbstractBasis) = throw(ArgumentError("$(repr(b)) is a vector basis, not a reference frame"))

_check_frame_match(expected, got) = expected == got || _throw_frame_mismatch(expected, got)
@noinline _throw_frame_mismatch(expected, got) =
    throw(ArgumentError("frame mismatch: expected $(repr(expected)), got $(repr(got))"))

@deprecate frame(csys::Tuple{AbstractBasis, AbstractRepresentation}) csys[1] false
@deprecate representation(csys::Tuple{AbstractBasis, AbstractRepresentation}) csys[2] false

_eltype_csys(::Type{<:FrameVector{F}}) where {F} = Base.issingletontype(F) ? (F(), Cartesian3) : nothing
_eltype_csys(::Type{<:SphericalPoint{F}}) where {F} = Base.issingletontype(F) ? (F(), Spherical) : nothing
_eltype_csys(::Type{<:GeodeticPoint}) = (GEO, Geodetic)
_eltype_csys(::Type) = nothing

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
_pos_csys(x::_Tagged, from, _ = nothing) = _merge_csys(from, (frame(x), representation(x)))
_pos_csys(::Any, from, default = (nothing, Cartesian3)) = _csys(from, default)

# Components of `v`, tagged or not, as coordinates in `csys`
function _components_in(csys, v)
    _pos_csys(v, csys)
    c = _components(v)
    length(c) == 3 || throw(DimensionMismatch("expected 3 components, got $(length(c))"))
    return c[1], c[2], c[3]
end
_components(c::_Tagged) = Tuple(c)
_components(𝐫) = 𝐫
