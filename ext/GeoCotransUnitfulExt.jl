module GeoCotransUnitfulExt

using GeoCotrans: AbstractReferenceFrame, Cartesian3, Spherical, FrameVector, SphericalPoint, native_csys, reference_radius, _csys
import GeoCotrans: _evaluate
using StaticArrays: SA
using Unitful: Length, NoUnits, ustrip, @u_str

_radii(x::Length, R::Length) = NoUnits(x / R)
_radii(x::Length, R::Real) = ustrip(u"km", x) / R
# keep the frame tag so tagged input follows the same `from` rules as unitless input
_radii(𝐫::AbstractVector, R) = map(x -> _radii(x, R), 𝐫)
_radii(v::FrameVector, R) = FrameVector(v.frame, _radii(v.x, R), _radii(v.y, R), _radii(v.z, R))
# lengths fix the representation, so a bare frame (`GEO`) adds only the frame; an explicit representation must agree
function _from(m, from, r)
    bare = from isa AbstractReferenceFrame
    f, r_from = _csys(bare ? (from, r) : from, (native_csys(m)[1], r))
    r_from == r || throw(ArgumentError("length components are $(nameof(typeof(r))), but `from = $(repr(from))` is $(nameof(typeof(r_from)))"))
    return (f, r)
end

function _evaluate(m, r::Length, θ, φ, t; from = nothing, kw...)
    return _evaluate(m, _radii(r, reference_radius(m)), θ, φ, t; from = _from(m, from, Spherical()), kw...)
end

_evaluate(m, s::SphericalPoint{<:Any, <:Length}, t; kw...) =
    _evaluate(m, SphericalPoint(s.frame, _radii(s.r, reference_radius(m)), s.θ, s.φ), t; kw...)

function _evaluate(m, 𝐫::AbstractVector{<:Length}, t; from = nothing, kw...)
    return _evaluate(m, _radii(𝐫, reference_radius(m)), t; from = _from(m, from, Cartesian3()), kw...)
end

_evaluate(m, x::Length, y::Length, z::Length, t; kw...) = _evaluate(m, SA[x, y, z], t; kw...)

end
