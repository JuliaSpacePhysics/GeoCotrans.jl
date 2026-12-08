module GeoCotransUnitfulExt

using GeoCotrans: Cartesian3, Spherical, FrameVector, SphericalPoint, frame, reference_radius, _merge_csys
import GeoCotrans: _evaluate, _gdz_meridian
using StaticArrays: SA
using Unitful: Length, NoUnits, ustrip, @u_str

_radii(x::Length, R::Length) = NoUnits(x / R)
_radii(x::Length, R::Real) = ustrip(u"km", x) / R
# keep the frame tag so tagged input follows the same `from` rules as unitless input
_radii(𝐫::AbstractVector, R) = map(x -> _radii(x, R), 𝐫)
_radii(v::FrameVector, R) = FrameVector(v.frame, _radii(v.x, R), _radii(v.y, R), _radii(v.z, R))
_radii(s::SphericalPoint, R) = SphericalPoint(s.frame, _radii(s.r, R), s.θ, s.φ)

_gdz_meridian(lat, alt::Length) = _gdz_meridian(lat, ustrip(u"km", alt))

function _evaluate(m, r::Length, θ, φ, t; from = nothing, kw...)
    return _evaluate(m, _radii(r, reference_radius(m)), θ, φ, t; from = _merge_csys(from, (nothing, Spherical), (frame(m), Spherical)), kw...)
end

_evaluate(m, x::Union{SphericalPoint{<:Any, <:Length}, FrameVector{<:Any, <:Length}}, t; kw...) =
    _evaluate(m, _radii(x, reference_radius(m)), t; kw...)

function _evaluate(m, 𝐫::AbstractVector{<:Length}, t; from = nothing, kw...)
    return _evaluate(m, _radii(𝐫, reference_radius(m)), t; from = _merge_csys(from, (nothing, Cartesian3), (frame(m), Cartesian3)), kw...)
end

_evaluate(m, x::Length, y::Length, z::Length, t; kw...) = _evaluate(m, SA[x, y, z], t; kw...)

end
