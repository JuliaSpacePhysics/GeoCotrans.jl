"""
    trace(pos, t, solver; kwargs...) :: ODESolution

Trace the magnetic field line from `pos` at time `t` with a SciML ODE `solver`.
Returns an `ODESolution` where `sol.u` holds Cartesian positions in the frame of `pos` (or `from`) and `sol.t` is arc length. Both use model radii.

# Keyword Arguments
- `model = IGRF()`: magnetic field model
- `dir = 1`: `+1` parallel to B, `-1` anti-parallel
- `rmin = 1.0`, `rmax = 10.0`: inner and outer radial boundaries in model radii (`rmax = Inf` disables the outer boundary; WGS84 sea-level poles lie at ~0.9977 `R🜨`)
- `maxs = 100.0`: maximum arc length in model radii
- `from`: input coordinate system (inferred from `pos` if tagged, required for untagged positions)
- Additional keyword arguments are forwarded to `solve` (any `callback` is combined with the radial boundaries)

# Example
```julia
using GeoCotrans, OrdinaryDiffEqTsit5, Dates
sol = trace(GEO(3.0, 0.0, 0.0), DateTime(2020, 1, 1), Tsit5())
```
"""
function trace end

"""
    find_magequator(pos, t, solver; kwargs...) -> (; pos, Bmin, s) or nothing

Find the nearest local minimum of `|B|` (magnetic equator) along the field line through `pos` at time `t`.

Returns `(; pos, Bmin, s)` where `pos` is a [`FrameVector`](@ref) in the input frame, `Bmin` is `|B|` [nT], and `s` is the signed arc length in model radii from the start (positive along B); returns `nothing` if a boundary (`rmin`, `rmax`, `maxs`) is reached first.

Accepts the same keyword arguments as [`trace`](@ref) (except `dir`).

# Example
```julia
using GeoCotrans, OrdinaryDiffEqTsit5, Dates
eq = find_magequator(GEO(3.0, 0.0, 0.5), DateTime(2020, 1, 1), Tsit5())
eq.pos, eq.Bmin
```
"""
function find_magequator end
