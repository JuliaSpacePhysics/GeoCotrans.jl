# GeoCotrans.jl

[![DOI](https://zenodo.org/badge/1004669370.svg)](https://doi.org/10.5281/zenodo.15709873)

Julia package for geocentric coordinate transformations (`GEI`, `GEO`, `GSE`, `GSM`, `MAG`, `SM`, `J2000`), IGRF-14 geomagnetic field evaluation, and magnetic field line tracing.

```julia
using Pkg; Pkg.add("GeoCotrans")
```

## Coordinate transformations

Frame rotations and `Spherical` (`r`, colatitude `θ` [rad], east longitude `φ` [rad]) are unit-agnostic. Conversions to/from `Geodetic` (`lat [deg], lon [deg], alt [km]` in `GEO`), `IGRF()`, and tracing use Earth radii (`RE = 6371.2 km`) for Cartesian and `Spherical` positions.

```julia
using GeoCotrans, Dates

t = Date(2020)
p = GEO(1.0, 0.0, 0.0)            # FrameVector (within-frame algebra; SVector(p) for raw components)
p_gsm = transform(GSM, p, t)      # frame change
p_sph = transform(Spherical, p)   # representation change (t omittable)
p_gdz = transform(Geodetic, p)    # GeodeticPoint in GEO
R = rotation(GEO => GSM, t)       # 3×3 rotation matrix
```

For matrices, pass `from => to` (or `from`) and the sample axis (`dim = 1` rows, `dim = 2` columns), with one time or one per sample. Containers with time axes/coordinates infer `dim` and `t`.

```julia
times = Date.(2015:2020)
x_geo = repeat([1.0, 0.0, 0.0], 1, length(times))
x_gsm = transform(GEO => GSM, x_geo, times; dim = 2)
mlt = magnetic_local_time(x_geo, times; dim = 2, from = GEO)  # hours in [0, 24)
ψ = dipole_tilt(t)                                            # radians
```

## Magnetic field evaluation

```julia
model = IGRF()                                    # IGRF-14, output in nT
B = model(p_sph, t)                               # local spherical components at p_sph
B_gsm = model(x_gsm, times; dim = 2, from = GSM)  # pass `to` to change output frame/basis
```

`GeoCotrans.at(model, t; from)` caches time-dependent state and rotation and returns a callable accepting either a position or three scalar coordinates (useful for broadcasting):

```julia
field = GeoCotrans.at(model, t; from = (GEO, Spherical))
φs = range(0, 2π; length = 37)
B_eq = field.(1.0, π/2, φs)
```

Pass `SphericalGrid(frame, r, θ, φ)` to evaluate on a grid (scalars add no axis). For harmonic models like `IGRF()` in their native frame (`GEO`), this is much faster than broadcasting across many longitudes:

```julia
grid = SphericalGrid(GEO, 1.0, range(0, π, 181), range(-π, π, 361))
B = model(grid, t)  # 181×361 local spherical [Br, Bθ, Bφ] (θ × φ)
```

Models combine by addition:

```julia
using TsyganenkoModels
model = T89(2) + IGRF() # Kp = 1
```

## Field line tracing

Requires a SciML ODE solver package (e.g. `OrdinaryDiffEqTsit5`).

```julia
using OrdinaryDiffEqTsit5

p0, t0 = GEO(3.0, 0.0, 0.5), DateTime(2020, 1, 1)
sol = trace(p0, t0, Tsit5(); model = IGRF(), dir = 1, rmin = 1.0, rmax = 10.0) # sol.u in p0's frame, sol.t arc length [Re]
fp = find_footpoint(p0, t0, Tsit5(); dir = -1)    # (; pos, s) at rmin, or nothing
eq = find_magnetic_equator(p0, t0, Tsit5())       # (; pos, Bmin, s) at |B| minimum, or nothing
```

## API

Full API map: `@doc(GeoCotrans)` or the [documentation](https://JuliaSpacePhysics.github.io/GeoCotrans.jl/dev/) ([comparison](https://juliaspacephysics.github.io/tutorials/coord_comparison/) with IRBEM and PySPEDAS).

## References

- [SSC Appendix C — Description of Coordinate Systems](https://sscweb.gsfc.nasa.gov/users_guide/Appendix_C.shtml)
- [SPEDAS.jl — Coordinates explanation](https://beforerr.github.io/SPEDAS.jl/dev/explanations/coords/)

## Related packages

- [TsyganenkoModels.jl](https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl) for external Tsyganenko magnetosphere models
- [GeoAACGM.jl](https://github.com/JuliaSpacePhysics/GeoAACGM.jl) for AACGM coordinates
- [SatelliteToolboxGeomagneticField.jl](https://github.com/JuliaSpace/SatelliteToolboxGeomagneticField.jl) — IGRF-13 and dipole models (Julia)
- [ppigrf](https://github.com/IAGA-VMOD/ppigrf) — pure Python IGRF
- [geopack](https://github.com/tsssss/geopack) — Python IGRF + Tsyganenko
- [TREPS](https://cdpp.irap.omp.eu/index.php/services/treps) — online SPICE-based transforms
- [pymaginverse](https://github.com/outfrenk/pymaginverse) — geomagnetic field inversion
