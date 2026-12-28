export rotation

"""
    rotation(from => to[, t])

Rotation matrix taking vectors from reference frame `from` to `to` at time `t`, e.g. `rotation(GEI => GSM, t)`.
"""
function rotation end

@inline rotation(p::Pair, t = nothing) = rotation(p.first, p.second, t)

# `_R1`, `_R2`, `_R3` rotate axes about X, Y, Z
# Hapgood (1992) / UCL `geo_tran` `<ζ, X>`, `<ζ, Y>`, `<ζ, Z>` are `_R1(ζ)`, `_R2(-ζ)`, `_R3(ζ)`.
@inline _R1(s, c) = SA[1 0 0; 0 c s; 0 -s c]
@inline _R2(s, c) = SA[c 0 -s; 0 1 0; s 0 c]
@inline _R3(s, c) = SA[c s 0; -s c 0; 0 0 1]
@inline _R1(α) = _R1(sincos(α)...)
@inline _R2(α) = _R2(sincos(α)...)
@inline _R3(α) = _R3(sincos(α)...)

# `_from_gei(f, time)` is the single definition of each named frame; every pair of named frames composes through GEI.
_from_gei(::Frame{:GEI}, _) = one(SMatrix{3, 3, Float64})
_from_gei(f::Frame, _) = throw(ArgumentError("no rotation is defined for $f"))

# GEI → GEO: T1 = <θ, Z> with Greenwich sidereal time θ.
_from_gei(::Frame{:GEO}, time) = _R3(gmst(time))

# Orthonormal triad rotations (rows are target axes in the source frame); first vector must be unit-length.
_triad_xy(x, d) = (y = normalize(d × x); transpose(hcat(x, y, x × y)))
_triad_zy(z, s) = (y = normalize(z × s); transpose(hcat(y × z, y, z)))

# GEI → GSM (X toward Sun, Z in dipole-Sun plane) and SM (Z along dipole, X in dipole-Sun plane)
_from_gei(::Frame{:GSM}, time) = _triad_xy(sun_gei(time), calc_dipole_gei(time))
_from_gei(::Frame{:SM}, time) = _triad_zy(calc_dipole_gei(time), sun_gei(time))

# GEI → GSE: T2 = <λ, Z> * <ε, X>: tilt to the ecliptic by the obliquity ε, then turn X to the Sun's longitude λ.
function _from_gei(::Frame{:GSE}, time)
    λ, ε = sun_ecliptic(time)
    return _R3(λ) * _R1(ε)
end

# GEO → MAG: T5 = <lat - 90°, Y> * <long, Z> for dipole pole (lat, long); with dipole unit vector `d`,
# `_R3` brings the dipole meridian to XZ, `_R2` the dipole to Z.
_from_gei(::Frame{:MAG}, time) = _geo2mag(time) * _from_gei(GEO, time)
function _geo2mag(time)
    d = calc_dipole_geo(time)
    ρ = hypot(d[1], d[2])
    sinφ, cosφ = iszero(ρ) ? (zero(ρ), one(ρ)) : (d[2] / ρ, d[1] / ρ)
    return _R2(ρ, d[3]) * _R3(sinφ, cosφ)
end

# GEI → J2000: transpose of IAU 1976 precession to the mean equator and equinox of date, then nutation to the true
# ones, as in SPEDAS `spd_make_j2000_matrix_vec`. Meeus (1998, ch. 22) four-term nutation is good to 0.5″, well under the
# 0.01° of the sun series; UTC stands in for TT (~1 min, < 0.001″ of precession).
function _from_gei(::Frame{:J2000}, time)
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
    return transpose(N * P)
end

# Parametrized frames and local bases (`GSW`, `ENUBasis`, `SphericalBasis`) are defined relative to a parent, and climb to
# a common ancestor so that shared, possibly time-dependent, rotations are never evaluated. Named frames don't climb:
# the deeper recursion defeats inference.

"Frame that a parametrized frame or local basis is defined relative to"
function parent_frame end

"""
    rotation_from_parent(f::AbstractBasis, t) :: SMatrix{3, 3}

Rotation matrix from `parent_frame(f)` to `f` at time `t`.
"""
function rotation_from_parent end

_depth(::Frame) = 0
_depth(f::AbstractBasis) = _depth(parent_frame(f)) + 1

_wide(x) = x * 1.0

rotation(a::AbstractBasis, b::AbstractBasis, t) = _rotate(a, b, one(SMatrix{3, 3, Float64}), t)

# Apply `rotation(a, b, t)` to `x`
@inline _rotate(a::Frame, b::Frame, x, t) = a === b ? x : _from_gei(b, t) * (transpose(_from_gei(a, t)) * x)
function _rotate(a::AbstractBasis, b::AbstractBasis, x, t)
    a == b && return x
    da, db = _depth(a), _depth(b)
    return if da > db
        _rotate(parent_frame(a), b, transpose(rotation_from_parent(a, t)) * x, t)
    elseif db > da
        rotation_from_parent(b, t) * _rotate(a, parent_frame(b), x, t)
    else
        rotation_from_parent(b, t) * _rotate(parent_frame(a), parent_frame(b), transpose(rotation_from_parent(a, t)) * x, t)
    end
end
