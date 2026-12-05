# IRBEM implementation: https://github.com/IRBEM/IRBEM/blob/5c2c6c2/src/geo_tran.f

"""
    get_mlt(pos, time; from)
    get_mlt(pos::AbstractMatrix, [times]; dim, from)

Magnetic local time in hours, `[0, 24)`, of position(s) `pos`.
Untagged positions default to Cartesian `GEO`; tagged coordinates ([`FrameVector`](@ref), [`SphericalPoint`](@ref), [`GeodeticPoint`](@ref)) or `from` may be in any frame or representation.
"""
function get_mlt(pos, time; from = nothing)
    csys = _pos_csys(pos, _csys(from, (GEO, Cartesian3)))
    return _mlt_converter(csys, time)(pos)
end

function _mlt_converter((f, r), time)
    _require_frame(f)
    R_geo2mag = rotation(GEO, MAG, time)
    sun_mag = R_geo2mag * (rotation(GEI, GEO, time) * sun_gei(time))
    mlon_sun = atan(sun_mag[2], sun_mag[1])
    R = f === GEO ? R_geo2mag : rotation(f, MAG, time)
    return x -> begin
        r_mag = R * SVector{3}(to_cartesian(r, x))
        mod(rad2deg(atan(r_mag[2], r_mag[1]) - mlon_sun) / 15 + 12, 24)
    end
end

get_mlt(pos::AbstractMatrix; dim = nothing, kw...) = get_mlt(pos, times(pos, dim); dim, kw...)
function get_mlt(pos::_Batch, ts; dim = nothing, from = nothing)
    csys = _samples_csys(unwrap(pos), from, (GEO, Cartesian3))
    isnothing(csys) && return _map_samples(t -> x -> get_mlt(x, t; from), pos, ts; dim)
    return _map_samples(t -> _mlt_converter(csys, t), pos, ts; dim)
end
