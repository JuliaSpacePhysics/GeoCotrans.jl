"""
    trace(pos, t, solver; kwargs...) :: ODESolution

Trace the magnetic field line from `pos` at time `t` with a SciML ODE `solver`.
Returns an `ODESolution` with Cartesian `sol.u` in the frame of `pos` (or `from`) and arc length `sol.t`; all lengths are in model radii.

# Keyword Arguments
- `model = IGRF()`: magnetic field model
- `dir = 1`: `+1` parallel to B, `-1` anti-parallel
- `rmin = 1.0`, `rmax = 10.0`: radial boundaries (`rmax = Inf` disables outer; WGS84 sea-level poles lie at ~0.9977 `R🜨`)
- `maxs = 100.0`: maximum arc length
- `from`: input coordinate system (inferred if `pos` is tagged, required otherwise)
- Extra kwargs are forwarded to `solve` (`callback` combines with radial boundaries)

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
