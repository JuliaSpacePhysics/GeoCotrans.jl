"""
    GSW(v)

Geocentric Solar Wind (GSW) reference frame for solar wind velocity `v` relative to Earth (GSE components [km/s]):
X antiparallel to `v`; the X-Z plane contains Earth's dipole axis (positive north).
"""
struct GSW{T} <: AbstractReferenceFrame
    v::SVector{3, T}
end

GSW(v) = GSW(SVector{3}(v))

export GSW

# GSE → GSW: rows are the GSW axes in GSE
function rotation(::Frame{:GSE}, gsw::GSW, t)
    d = rotation(GEI, GSE, t) * calc_dipole_gei(t)
    x = -normalize(gsw.v)
    y = normalize(d × x)
    return transpose(hcat(x, y, x × y))
end

rotation(from::AbstractReferenceFrame, gsw::GSW, t) = rotation(GSE, gsw, t) * rotation(from, GSE, t)
rotation(gsw::GSW, to::AbstractReferenceFrame, t) = transpose(rotation(to, gsw, t))
rotation(a::GSW, b::GSW, t) = rotation(GSE, b, t) * rotation(a, GSE, t)
