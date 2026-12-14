# `_R1`, `_R2`, `_R3` rotate axes about X, Y, Z
# Hapgood (1992) / UCL `geo_tran` `<ζ, X>`, `<ζ, Y>`, `<ζ, Z>` are `_R1(ζ)`, `_R2(-ζ)`, `_R3(ζ)`.
@inline _R1(s, c) = SA[1 0 0; 0 c s; 0 -s c]
@inline _R2(s, c) = SA[c 0 -s; 0 1 0; s 0 c]
@inline _R3(s, c) = SA[c s 0; -s c 0; 0 0 1]
@inline _R1(α) = _R1(sincos(α)...)
@inline _R2(α) = _R2(sincos(α)...)
@inline _R3(α) = _R3(sincos(α)...)

# GEI → GEO: T1 = <θ, Z> with Greenwich sidereal time θ.
rotation(::Frame{:GEI}, ::Frame{:GEO}, time) = _R3(gmst(time))

# Orthonormal triad rotations (rows are target axes in the source frame); first vector must be unit-length.
_triad_xy(x, d) = (y = normalize(d × x); transpose(hcat(x, y, x × y)))
_triad_zy(z, s) = (y = normalize(z × s); transpose(hcat(y × z, y, z)))

# GEI/GEO → GSM (X toward Sun, Z in dipole-Sun plane) and SM (Z along dipole, X in dipole-Sun plane)
rotation(::Frame{:GEI}, ::Frame{:GSM}, time) = _triad_xy(sun_gei(time), calc_dipole_gei(time))
rotation(::Frame{:GEO}, ::Frame{:GSM}, time) = _triad_xy(rotation(GEI, GEO, time) * sun_gei(time), calc_dipole_geo(time))
rotation(::Frame{:GEI}, ::Frame{:SM}, time) = _triad_zy(calc_dipole_gei(time), sun_gei(time))
rotation(::Frame{:GEO}, ::Frame{:SM}, time) = _triad_zy(calc_dipole_geo(time), rotation(GEI, GEO, time) * sun_gei(time))

function _ecliptic_pole_gei(ε)
    s, c = sincos(ε)
    return SA[0, -s, c]
end

# GEI → GSE: T2 = <λ, Z> * <ε, X>: tilt to the ecliptic by the obliquity ε, then turn X to the Sun's longitude λ.
function rotation(::Frame{:GEI}, ::Frame{:GSE}, time)
    λ, ε = sun_ecliptic(time)
    return _R3(λ) * _R1(ε)
end

# GSE → GSM: T3 = <-ψ, X>, aligning GSE Z with GSM Z.
function rotation(::Frame{:GSE}, ::Frame{:GSM}, time)
    λ, ε = sun_ecliptic(time)
    d = calc_dipole_gei(time)
    y = d × _sun_gei(λ, ε)  # ∥ GSM Y
    n = norm(y)
    pole = _ecliptic_pole_gei(ε)
    # pole ⟂ sun, so pole ⋅ (GSM Z) reduces to pole ⋅ d / n
    s, c = dot(pole, y) / n, dot(pole, d) / n
    return _R1(s, c)
end

# GEO → MAG: T5 = <lat - 90°, Y> * <long, Z> for dipole pole (lat, long); with dipole unit vector `d`,
# `_R3` brings the dipole meridian to XZ, `_R2` the dipole to Z.
function rotation(::Frame{:GEO}, ::Frame{:MAG}, time)
    d = calc_dipole_geo(time)
    ρ = hypot(d[1], d[2])
    sinφ, cosφ = iszero(ρ) ? (zero(ρ), one(ρ)) : (d[2] / ρ, d[1] / ρ)
    return _R2(ρ, d[3]) * _R3(sinφ, cosφ)
end

# GSM → SM: T4 = <-μ, Y> with dipole tilt μ.
function rotation(::Frame{:GSM}, ::Frame{:SM}, time)
    s = dot(calc_dipole_gei(time), sun_gei(time))
    return _R2(s, sqrt(1 - s^2))
end

# J2000 → GEI: IAU 1976 precession to the mean equator and equinox of date, then nutation to the true ones, as in
# SPEDAS `spd_make_j2000_matrix_vec`. Meeus (1998, ch. 22) four-term nutation is good to 0.5″, well under the
# 0.01° of the sun series; UTC stands in for TT (~1 min, < 0.001″ of precession).
function rotation(::Frame{:J2000}, ::Frame{:GEI}, time)
    T = (_days1900(time) - 36525) / 36525  # Julian centuries since J2000.0
    as = deg2rad(1 / 3600)
    ζ = as * T * (2306.2181 + T * (0.30188 + 0.017998T))
    z = as * T * (2306.2181 + T * (1.09468 + 0.018203T))
    θ = as * T * (2004.3109 - T * (0.42665 + 0.041833T))
    ε₀ = as * (84381.448 - T * (46.815 + T * (0.00059 - 0.001813T)))
    Ω = deg2rad(125.04452 - 1934.136261T)
    L = deg2rad(280.4665 + 36000.7698T)
    L′ = deg2rad(218.3165 + 481267.8813T)
    sΩ, cΩ = sincos(Ω)
    s2Ω, c2Ω = sincos(2Ω)
    s2L, c2L = sincos(2L)
    s2L′, c2L′ = sincos(2L′)
    Δψ = as * (-17.2 * sΩ - 1.32 * s2L - 0.23 * s2L′ + 0.21 * s2Ω)
    Δε = as * (9.2 * cΩ + 0.57 * c2L + 0.1 * c2L′ - 0.09 * c2Ω)
    P = _R3(-z) * _R2(θ) * _R3(-ζ)
    N = _R1(-(ε₀ + Δε)) * _R3(-Δψ) * _R1(ε₀)
    return N * P
end
