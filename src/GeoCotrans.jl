"""
Transformations between geocentric reference frames, IGRF-14 geomagnetic field, and field line tracing.

## Conventions

- Positions: Cartesian `(x, y, z)` in Earth radii ([`GeoCotrans.RE`](@ref)` = 6371.2 km`); spherical `(r [Re], θ colatitude [rad], φ east longitude [rad])`; [`GeodeticPoint`](@ref) `(lat [deg], lon [deg], alt [km])`.
- Field models take positions in units of their reference radius (Re for IGRF).
- Batched input accepts a vector of samples or a matrix. For a plain matrix, pass `dim=1` for one sample per row or `dim=2` for one sample per column. Supply one time for all samples or one per sample. A container with a declared time axis can infer `dim`, and a container with time coordinates can also supply the times.
- Omit `t` when the input supplies its times or the operation is time-independent (e.g. `transform(GEO => Geodetic, x)`, local-basis rotations).

## Reference frames

- [`GEO`](@ref): $(description(GEO))
- [`GSM`](@ref): $(description(GSM))
- [`GSE`](@ref): $(description(GSE))
- [`GEI`](@ref): $(description(GEI))
- [`J2000`](@ref): $(description(J2000))
- [`MAG`](@ref): $(description(MAG))
- [`SM`](@ref): $(description(SM))
- [`GSW`](@ref)`(v)`: Geocentric Solar Wind reference frame.
- [`GeoCotrans.ENUBasis`](@ref)`(g)`, [`GeoCotrans.SphericalBasis`](@ref)`(pos)`: local East-North-Up and `(r̂, θ̂, φ̂)` axes at a point, e.g. `transform(GeoCotrans.ENUBasis(g) => GSM, B, t)`.

`GeoCotrans.frame(name)` converts a name (e.g. `"gse"` from CDF `COORDINATE_SYSTEM` metadata, case-insensitive) to its frame. `Symbol(GSE)` gives the canonical symbol `:GSE`.

`GEO(x, y, z)`, `GSW(v)(x, y, z)`, etc. build a Cartesian [`FrameVector`](@ref) tagged with its frame; [`SphericalPoint`](@ref)`(frame, r, θ, φ)` is a spherical point; [`GeodeticPoint`](@ref)`(lat, lon, alt)` is a geodetic point in `GEO`. Representations `Cartesian3`, `Spherical`, `Geodetic` follow the conventions above; `GeoCotrans.frame(x)` and `GeoCotrans.representation(x)` give those of a coordinate.

## Coordinate transformations

- [`transform`](@ref)`(from => to, x, t)`: generic frame/position transform.
- [`rotation`](@ref)`(from => to, t)`: the underlying 3×3 rotation matrix.
- `a2b(x, t)` shortcuts for every pair of frames, e.g. `GeoCotrans.gse2gei`, `GeoCotrans.geo2gsm`.
- Representation: [`car2sph`](@ref), [`sph2car`](@ref) (radians).

## Geomagnetic field

- [`IGRF`](@ref)`()`: IGRF-14 model. Call `model(𝐫, t; from, to)` (or on a [`SphericalGrid`](@ref)), combine models with `+`, or use [`GeoCotrans.at`](@ref) for repeated evaluation.
- Custom fields: subtype [`GeoCotrans.MagneticFieldModel`](@ref), or build one from [`GeoCotrans.GaussCoefficients`](@ref) with [`GeoCotrans.SphericalHarmonicModel`](@ref).
- [`magnetic_local_time`](@ref)`(pos, t; from)`: magnetic local time [h]; [`dipole_tilt`](@ref)`(t[, frame])`: dipole tilt [rad].

## Field line tracing

Requires an OrdinaryDiffEq solver package to be loaded (e.g. `using OrdinaryDiffEqTsit5`).

- [`trace`](@ref)`(pos[, t], solver; model, dir, rmin, rmax, maxs)`: integrate a field line.
- [`find_footpoint`](@ref)`(pos[, t], solver; dir, rmin, ...)`: trace to the inner boundary `rmin`.
- [`find_magnetic_equator`](@ref)`(pos[, t], solver)`: |B| minimum along the field line.

## References

- [Coordinate transformations between geocentric systems](https://www.mssl.ucl.ac.uk/grid/iau/extra/local_copy/SP_coords/geo_tran.htm)
- [IGRF - NOAA/NCEI](https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field), [IGRF-14 evaluation](https://iaga-vmod.github.io/IGRF14eval/README.html)
"""
module GeoCotrans
using Dates
using LinearAlgebra
using SolidHarmonicExpansions: Irregular, Schmidt, gradient, pack
using SolidHarmonicExpansions: SphericalGrid as SHESphericalGrid, SphericalPoint as SHESphericalPoint
using StaticArrays
using TimeseriesUtilities: axiskeys, mapsamples, rebuild, resolve_dim, unwrap
export Spherical, Cartesian3, Geodetic
export FrameVector, SphericalPoint, GeodeticPoint, SphericalGrid
export magnetic_local_time, dipole_tilt
export trace, find_footpoint, find_magnetic_equator
VERSION >= v"1.11" && eval(Meta.parse("""
    public RE, Frame, AbstractPoint, ENUBasis, SphericalBasis,
        frame, representation, gdz2sph, gdz2car, car2gdz,
        MagneticFieldModel, at, freeze, evalmodel,
        SphericalHarmonicModel, GaussCoefficients
"""))

include("constants.jl")
include("frames.jl")
include("points.jl")
include("csys.jl")
include("batch.jl")
include("field_models.jl")
include("spherical_harmonics.jl")
include("grid.jl")
include("igrf.jl")
include("dipole.jl")
include("sun.jl")
include("cotrans/cotrans.jl")

include("mlt.jl")
include("trace.jl")
include("workload.jl")

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if (exc.f === trace || exc.f === find_footpoint || exc.f === find_magnetic_equator) && isnothing(Base.get_extension(GeoCotrans, :GeoCotransSciMLExt))
            print(io, "\nField line tracing requires a SciML ODE solver package, e.g. `using OrdinaryDiffEqTsit5`.")
        end
    end
end

end
