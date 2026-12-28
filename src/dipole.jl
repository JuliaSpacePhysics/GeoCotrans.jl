_get_igrf_dipole_coeffs(::Nothing) = _throw_missing_time()
@inline function _get_igrf_dipole_coeffs(time)
    c = IGRF_COEFFS(time)
    return c.g[2, 1], c.g[2, 2], c.h[2, 2]
end

# Dipole unit vector in GEO coordinates (MAG +Z = geomagnetic north pole = -Gauss dipole vector).
function calc_dipole_geo(time)
    g10, g11, h11 = _get_igrf_dipole_coeffs(time)
    return -normalize(SA[g11, h11, g10])
end

calc_dipole_gei(time) = rotation(GEO, GEI, time) * calc_dipole_geo(time)

"""
    dipole_tilt(time[, frame = GSM])

Elevation angle [rad] of Earth's magnetic dipole axis above the `Y-Z` plane of `frame`;
in `GSM`, positive when the north magnetic pole tilts sunward.
"""
dipole_tilt(time) = asin(dot(calc_dipole_gei(time), sun_gei(time)))
dipole_tilt(time, frame::AbstractReferenceFrame) = asin((rotation(GEI, frame, time) * calc_dipole_gei(time))[1])
dipole_tilt(time, ::Frame{:GSM}) = dipole_tilt(time)
