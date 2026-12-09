"""
Transformations between geocentric reference frames, IGRF-14 geomagnetic field, and [field line tracing](@ref trace).

## Conventions

- Positions: Cartesian `(x, y, z)` in Earth radii (`R🜨 = 6371.2 km`); spherical `(r [Re], θ colatitude [rad], φ east longitude [rad])`; [`GeodeticPoint`](@ref) `(lat [deg], lon [deg], alt [km])`.
- Field models take positions in units of their reference radius (Re for IGRF). With Unitful loaded, positions may also use length units (`r`, Cartesian `x, y, z`, or `GeodeticPoint` `alt`).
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

`GeoCotrans.frame(name)` converts a name (e.g. `"gse"` from CDF `COORDINATE_SYSTEM` metadata, case-insensitive) to its frame.

`GEO(x, y, z)`, `GSW(v)(x, y, z)`, etc. build a Cartesian [`FrameVector`](@ref) tagged with its frame; [`SphericalPoint`](@ref)`(frame, r, θ, φ)` is a spherical point; [`GeodeticPoint`](@ref)`(lat, lon, alt)` is a geodetic point in `GEO`. Representations `Cartesian3`, `Spherical`, `Geodetic` follow the conventions above; `GeoCotrans.frame(x)` and `GeoCotrans.representation(x)` give those of a coordinate.

## Coordinate transformations

- [`transform`](@ref)`(from => to, x, t)`: generic frame/position transform.
- [`rotation`](@ref)`(from => to, t)`: the underlying 3×3 rotation matrix.
- `a2b(x, t)` shortcuts for every pair of frames, e.g. [`gse2gei`](@ref), [`geo2gsm`](@ref).
- Representation: [`car2sph`](@ref), [`sph2car`](@ref) (radians).

## Geomagnetic field

- [`IGRF`](@ref)`()`: IGRF-14 model, called as `model(𝐫, t; from, to)` (returns a [`FrameVector`](@ref)); combine models with `+`, bind a shared time with [`GeoCotrans.at`](@ref).
- [`get_mlt`](@ref)`(pos, t; from)`: magnetic local time [h]; [`GeoCotrans.dipole_tilt`](@ref)`(t[, frame])`: dipole tilt [rad].

## Field line tracing

Requires an OrdinaryDiffEq solver package to be loaded (e.g. `using OrdinaryDiffEqTsit5`).

- [`trace`](@ref)`(pos, t, solver; model, dir, rmin, rmax, maxs)`: integrate a field line.
- [`find_footpoint`](@ref)`(pos, t, solver; dir, rmin, ...)`: trace to the inner boundary `rmin`.
- [`find_magequator`](@ref)`(pos, t, solver)`: |B| minimum along the field line.

## References

- [Coordinate transformations between geocentric systems](https://www.mssl.ucl.ac.uk/grid/iau/extra/local_copy/SP_coords/geo_tran.htm)
- [IGRF - NOAA/NCEI](https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field), [IGRF-14 evaluation](https://iaga-vmod.github.io/IGRF14eval/README.html)
"""
module GeoCotrans
using Dates
using LinearAlgebra
using StaticArrays
using TimeseriesUtilities: axiskeys, mapsamples, rebuild, resolve_dim, unwrap
export Spherical, Cartesian3, Geodetic
export FrameVector, SphericalPoint, GeodeticPoint
export get_mlt
export trace, find_footpoint, find_magequator
VERSION >= v"1.11" && eval(Meta.parse("""
    public Frame, Representation, AbstractBasis, AbstractReferenceFrame, AbstractRepresentation, AbstractPoint,
        ENUBasis, SphericalBasis, parent_frame, rotation_from_parent,
        frame, representation, gdz2sph, gdz2car, car2gdz,
        MagneticFieldModel, at, freeze, evalmodel, reference_radius, dipole_tilt,
        SphericalHarmonicModel, GaussCoefficients, TimeVaryingGaussCoefficients
"""))

include("info.jl")
include("constants.jl")
include("types.jl")
include("batch.jl")
include("field_models.jl")
include("gdz.jl")
include("vec2.jl")
include("spherical_harmonics.jl")
include("igrf.jl")
include("dipole.jl")
include("sun.jl")
include("cotrans/cotrans.jl")

include("mlt.jl")
include("trace.jl")
include("workload.jl")

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if (exc.f === trace || exc.f === find_footpoint || exc.f === find_magequator) && isnothing(Base.get_extension(GeoCotrans, :GeoCotransSciMLExt))
            print(io, "\nField line tracing requires a SciML ODE solver package, e.g. `using OrdinaryDiffEqTsit5`.")
        end
    end
end

end
