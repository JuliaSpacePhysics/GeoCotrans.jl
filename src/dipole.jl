# Compute dipole parameters (θ, φ, x0, y0, z0, b0) from IGRF coefficients.
function get_dipole_terms(g, h)
    # Extract coefficients
    g10, g11 = get_coeff(g, 1, 0), get_coeff(g, 1, 1)
    g20, g21, g22 = get_coeff(g, 2, 0), get_coeff(g, 2, 1), get_coeff(g, 2, 2)
    h11, h21, h22 = get_coeff(h, 1, 1), get_coeff(h, 2, 1), get_coeff(h, 2, 2)

    θ, φ, b0 = calc_dipole_angle(g10, g11, h11)
    b02 = b0^2

    l0 = 2g10 * g20 + √3(g11 * g21 + h11 * h21)
    l1 = -g11 * g20 + √3(g10 * g21 + g11 * g22 + h11 * h22)
    l2 = -h11 * g20 + √3(g10 * h21 - h11 * g22 + g11 * h22)
    e = (l0 * g10 + l1 * g11 + l2 * h11) / (4b02)

    z0 = (l0 - g10 * e) / (3b02)
    x0 = (l1 - g11 * e) / (3b02)
    y0 = (l2 - h11 * e) / (3b02)

    return (; θ, φ, x0, y0, z0, b0)
end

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

# elevation of the dipole axis above the frame's Y-Z plane in radians; in GSM, positive when the north pole tilts sunward
function dipole_tilt(time)
    # sin(μ) = dipole · sun
    return asin(dot(calc_dipole_gei(time), sun_gei(time)))
end
dipole_tilt(time, frame) = asin((rotation(GEI, frame, time) * calc_dipole_gei(time))[1])
dipole_tilt(time, ::Frame{:GSM}) = dipole_tilt(time)
