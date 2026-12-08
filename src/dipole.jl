@inline function calc_dipole_angle(g10, g11, h11)
    b0 = sqrt(g10^2 + g11^2 + h11^2)
    θ = acos(-g10 / b0)
    # MAG +Z uses geomagnetic north pole: -Gauss dipole vector.
    φ = atan(-h11, -g11)
    return θ, φ, b0
end

"""
    calc_dipole_angle(time)

Return dipole colatitude `θ`, east longitude `φ` [rad], and strength `b0` [nT].
"""
calc_dipole_angle(time) = calc_dipole_angle(_get_igrf_dipole_coeffs(time)...)

"""
    calc_dipole_geo(time)

Compute dipole unit vector in GEO coordinates.
"""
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
