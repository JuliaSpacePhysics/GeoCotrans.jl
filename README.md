# GeoCotrans.jl

[![DOI](https://zenodo.org/badge/1004669370.svg)](https://doi.org/10.5281/zenodo.15709873)

Julia package for transformations between geocentric coordinate systems (GEI/GEO/GSE/GSM/MAG/SM/J2000), IGRF-14 geomagnetic field evaluation, and magnetic field line tracing.

## Quick Start

```julia
using Pkg; Pkg.add("GeoCotrans")
using GeoCotrans, Dates

times = Date.(2015:2020)
x_geo = rand(3, 6) # one position per column

x_gsm = transform(GEO => GSM, x_geo, times; dim = 2)
magnetic_local_time(x_geo, times; dim = 2, from = GEO)

model = IGRF()
B_gsm = model(x_gsm, times; dim = 2, from = GSM) # nT

using TsyganenkoModels
model = T89(2) + IGRF() # Kp level = 2

using OrdinaryDiffEqTsit5, CairoMakie

sol = trace(GEO(3.0, 0.0, 0.0), DateTime(2020, 1, 1), Tsit5()) # Trace from [3, 0, 0] Earth radii
plot(sol; idxs = (1, 2)) # Equatorial plane (X-Y)
find_footpoint(GEO(3.0, 0.0, 0.5), DateTime(2020, 1, 1), Tsit5(); dir = -1) # (; pos, s) at rmin, southern hemisphere
```

## API

Full API map with units and conventions: `@doc(GeoCotrans)`, or the [documentation](https://JuliaSpacePhysics.github.io/GeoCotrans.jl/dev/) ([comparison](https://juliaspacephysics.github.io/tutorials/coord_comparison/) with IRBEM and PySPEDAS).

## Reference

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
