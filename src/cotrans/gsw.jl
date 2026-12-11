"""
    GSW(v)

Geocentric Solar Wind (GSW) reference frame for solar wind velocity `v` relative to Earth (GSE components [km/s]):
X antiparallel to `v`; the X-Z plane contains Earth's dipole axis (positive north).
"""
struct GSW{T} <: AbstractReferenceFrame
    v::SVector{3, T}
end

GSW(v) = (_pos_csys(v, (GSE, Cartesian3)); GSW(SVector{3}(v)))
Base.show(io::IO, gsw::GSW) = print(io, "GSW(", gsw.v, ")")

# by value so frames built from Int, Float64 or -0.0 parameters are the same frame
_frame_key(f::GSW) = (GSW, f.v)
Base.isapprox(a::GSW, b::GSW; kw...) = isapprox(a.v, b.v; kw...)

export GSW

parent_frame(::GSW) = GSE
function rotation_from_parent(gsw::GSW, t)
    d = rotation(GEI, GSE, t) * calc_dipole_gei(t)
    x = -normalize(_wide(gsw.v))
    y = normalize(d × x)
    return transpose(hcat(x, y, x × y))
end
