# Changelog

## [0.4.4] - 2026-12-28

### Added

- `SphericalGrid(frame, r, θ, φ)` for fast field evaluation on grids.
- `t` may be omitted in `GeoCotrans.at` and the tracing functions for time-independent models.

### Deprecated

- Calling `GeoCotrans.at` fields with a vector of positions; broadcast instead.

## [0.4.0] - 2026-12-17

### Added

- `find_footpoint(pos, t, solver; ...)` to trace to the inner radial boundary `rmin`, returning `(; pos, s)` or `nothing`.
- Local vector bases `GeoCotrans.ENUBasis(g)` and `GeoCotrans.SphericalBasis(pos)` for vector component transforms and field outputs.
- Exported `dipole_tilt(t[, frame])`; `Symbol(frame)` for canonical frame names (e.g. `Symbol(GSE) === :GSE`); `GeoCotrans.RE` (`6371.2` km).
- `t` may be omitted for time-independent transforms (`transform(GEO => Geodetic, x)`, `rotation(ENUBasis(g) => GEO)`).
- A bare representation as target keeps the source frame: `transform(GSM => Spherical, x)`, `transform(Spherical, p)`.
- Vectors of tagged points in time-indexed containers supply their own times to `transform`, frame functions (`GeoCotrans.geo2gsm`), `magnetic_local_time`, and field models.
- `magnetic_local_time` supports batches in any frame and needs no time for `SM` positions.

### Changed

- **Breaking**: Frames and representations are values, not types (`GEO === Frame{:GEO}()`, `Spherical`, `Cartesian3`, `Geodetic`): `GEO()` → `GEO`, `Spherical()` → `Spherical`, `::GEO` → `::Frame{:GEO}`. Types are no longer coordinate specs.
- **Breaking**: `CoordinateVector` and `GDZ` are replaced by `FrameVector` (built via `GEO(x, y, z)`, `GSW(v)(x, y, z)`), `SphericalPoint(frame, r, θ, φ)`, and `GeodeticPoint(lat, lon, alt)` (`GDZ()` in `from`/`to` → `Geodetic`). None subtype `AbstractVector`: use `SVector(v)` / `Vector(v)` / `Tuple(v)` on `FrameVector`, and field access (`g.lat`) or `Tuple(g)` on points. `FrameVector` supports within-frame vector algebra, broadcasts as a scalar, and throws on cross-frame operations.
- **Breaking**: Field models return a `FrameVector` in the output frame (or local `SphericalBasis`/`ENUBasis`) for single positions instead of an untagged `SVector`, so `transform(GSM, model(𝐫, t), t)` works.
- **Breaking**: Untagged positions require explicit `from` in field models, `trace`, `find_magnetic_equator`, and `magnetic_local_time`.
- **Breaking**: Plain matrices passed as batches require explicit `dim` (no longer default to columns; deprecated `dims` removed): `GeoCotrans.geo2gsm(A, t; dim = 2)`.
- **Breaking**: Frame shortcuts are no longer exported; use `transform(GEO => GSM, x, t)` or `GeoCotrans.geo2gsm(x, t)`.
- **Breaking**: `get_mlt` → `magnetic_local_time`; `find_magequator` → `find_magnetic_equator` (returning `pos` as a `FrameVector`).
- **Breaking**: `trace` and `find_magnetic_equator` radial boundary keywords: `r0`, `rlim` → `rmin`, `rmax` (`rmax = Inf` disables the outer shell).

### Removed

- **Breaking**: `getcsys(x)` → `GeoCotrans.frame(x)` / `GeoCotrans.representation(x)`.
- **Breaking**: `InternalFieldModel`, `ExternalFieldModel`, `CompositeFieldModel` → subtype `MagneticFieldModel` (defining `frame` and `evalmodel`) and combine models with `+`.
- **Breaking**: `igrf`, `igrf_B`, `get_igrf_coeffs` → `IGRF()`.
- **Breaking**: 4-argument scalar call `model(x, y, z, t)` → pass a coordinate (`SphericalPoint`, `FrameVector`, `GeodeticPoint`, or a 3-vector with `from`).
- **Breaking**: Representation symbols (`:spherical`, `:cartesian`, `:geodetic`) and frame names (`:GSM`, `"gsm"`) as coordinate specs → use `Spherical`, `Cartesian3`, `Geodetic`, and `GeoCotrans.frame(name)`.
- **Breaking**: `car2sphd` and `sphd2car` → use `car2sph` / `sph2car` (radians).
- **Breaking**: `scale` keyword on field models and `gdz2car`/`car2gdz` → scale positions to Earth radii before the call.
- **Breaking**: Unitful extension → convert positions to model radii at the call site (e.g. `ustrip.(u"km", x) ./ GeoCotrans.RE`).

## [0.3.9] - 2026-11-06

### Changed

- `getcsys(model)` is deprecated; use `GeoCotrans.native_csys(model)` (`getcsys` now only describes coordinates).

### Fixed

- `callback` in `trace`/`find_magequator` sees `u` in the Cartesian frame of `from` now instead of in model's native frame.

## [0.3.7] - 2026-10-21

### Changed

- `transform` honors the representation in `from`/`to` (e.g. `GDZ() => GSM`, `GSM => GDZ()`); previously raw components were always read and returned as Cartesian.

## [0.3.3] - 2026-10-13

### Changed

- `evalsph` and IGRF evaluation are ~2.5× faster.
- `evalsph` at the exact poles (θ = 0, π) returns the limit along the meridian; previously B_θ and B_φ were wrong there.

## [0.3.0] - 2026-08-30

### Changed

- **Breaking**: `transform(from => to, x, t)` and `rotation(from => to, t)` are the only public forms; positional `transform(To, From, x, t)` / `rotation(From, To, t)` removed.
- **Breaking**: field-model and `trace`/`find_magequator` keywords `in`/`out` renamed to `from`/`to`.
- Frames are instances (`GSM()`); types (`GSM`) still accepted, see `rotation` docstring for the caveat.

## [0.2.0] - 2026-01-29

### Changed

- **Breaking**: refactor!: normalize IGRF radius input to Earth radii and extract spherical harmonics evaluation ([#21](https://github.com/JuliaSpacePhysics/GeoCotrans.jl/pull/21))
- **Breaking**: refactor!: seperate “Coordinate Representation and Reference Frame ([#20](https://github.com/JuliaSpacePhysics/GeoCotrans.jl/issues/20))

[0.4.0]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.4.0
[0.3.9]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.3.9
[0.3.7]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.3.7
[0.3.3]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.3.3
[0.3.0]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.3.0
[0.2.0]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.2.0
[0.1.1]: https://github.com/JuliaSpacePhysics/GeoCotrans.jl/releases/tag/v0.1.1
