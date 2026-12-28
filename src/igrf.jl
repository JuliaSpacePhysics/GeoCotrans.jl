export IGRF

include("igrf_coef.jl")

const IGRF_max_year = 2030
const IGRF_min_year = 1965
const IGRF_degree = 13

function _unpack_coeffs(g)
    n = IGRF_degree
    length(g) == (n + 1) * (n + 2) ÷ 2 || throw(DimensionMismatch("IGRF table length $(length(g)) does not match degree $n"))
    return [m <= l ? g[l * (l + 1) ÷ 2 + 1 + m] : 0.0 for l in 0:n, m in 0:n]
end

const IGRF_COEFFS = let
    years = IGRF_min_year:5:IGRF_max_year
    table(c, dc, y) = haskey(c, y) ? c[y] : @. c[y - 5] + 5 * dc
    TimeVaryingGaussCoefficients(
        DateTime.(years),
        [GaussCoefficients(_unpack_coeffs(table(IGRF_G, IGRF_DG, y)), _unpack_coeffs(table(IGRF_H, IGRF_DH, y))) for y in years]
    )
end

"""
    IGRF(; degree = 13, order = degree) :: SphericalHarmonicModel

International Geomagnetic Reference Field (IGRF-14): Earth's main field with coefficients at 5-year epochs
from 1965 to 2030, linearly interpolated in time. Valid for years 1965–2030 (errors outside).
Truncate the spherical harmonic expansion with `degree` / `order` (e.g. `IGRF(; degree = 1)` for dipole).

    m(𝐫, t; from, to) :: FrameVector
    m(R, [times]; dim, kw...)

Magnetic field [nT] at position(s) `𝐫` and time(s) `t`.

# Keyword Arguments
- `from`: input coordinate system, a frame (`GSM`), representation (`Geodetic`), or `(frame, representation)` tuple.
  Inferred from `𝐫` for tagged coordinates (`FrameVector`, `SphericalPoint`, `GeodeticPoint`); required for untagged inputs.
- `to`: output coordinate system, defaults to `from`. Spherical gives `(Br, Bθ, Bφ)` in [`GeoCotrans.SphericalBasis`](@ref), geodetic `(Be, Bn, Bu)` in [`GeoCotrans.ENUBasis`](@ref).

# Examples
```julia
m = IGRF()
t = DateTime(2021, 3, 28)
m(SphericalPoint(GEO, 1.0, deg2rad(45), deg2rad(45)), t) # (Br, Bθ, Bφ) in spherical GEO
m(GeodeticPoint(60.39, 5.32, 0), t)                      # (Be, Bn, Bu), same as m([60.39, 5.32, 0], t; from = Geodetic)
m(GSM(3.0, 0.0, 1.0), t)                                 # Cartesian GSM in, Cartesian GSM out
transform(GSM, m(GeodeticPoint(60.39, 5.32, 0), t), t)   # East-North-Up to GSM, same as `to = GSM`
m(rand(3, 6), Date.(2015:2020); dim = 2, from = GSM)     # 3×6 matrix, one time per column
```
"""
IGRF(; degree = IGRF_degree, order = degree) =
    SphericalHarmonicModel("IGRF-14", IGRF_COEFFS; radius = RE, frame = GEO, degree, order)
