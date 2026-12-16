"""
    magnetic_local_time(pos[, time]; from)
    magnetic_local_time(pos[, times]; dim, from)

Magnetic local time in hours, `[0, 24)`, of position(s) `pos`.
`from` is inferred for tagged coordinates ([`FrameVector`](@ref), [`SphericalPoint`](@ref), [`GeodeticPoint`](@ref)) and required for untagged inputs.
"""
function magnetic_local_time(pos, time = nothing; from = nothing)
    csys = _pos_csys(pos, from)
    return _mlt_converter(csys, time)(pos)
end

function _mlt_converter((f, r), time)
    _require_frame(f)
    R = rotation(f, SM, time)
    return x -> begin
        r_sm = R * SVector{3}(to_cartesian(r, x))
        mod(rad2deg(atan(r_sm[2], r_sm[1])) / 15 + 12, 24)
    end
end

magnetic_local_time(pos::_Batch; dim = nothing, kw...) = magnetic_local_time(pos, _maybe_times(pos, dim); dim, kw...)
function magnetic_local_time(pos::_Batch, ts; dim = nothing, from = nothing)
    csys = _samples_csys(unwrap(pos), from)
    isnothing(csys) && return _map_samples(t -> x -> magnetic_local_time(x, t; from), pos, ts; dim)
    return _map_samples(t -> _mlt_converter(csys, t), pos, ts; dim)
end
