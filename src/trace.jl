"""
    trace(pos, t, solver; model=IGRF(), dir=1, from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, kw...)

Trace the magnetic field line from `pos` at `t` with a SciML ODE `solver`, returning an `ODESolution` sol (`sol.u` Cartesian in `pos`/`from`'s frame, `sol.t` arc length; lengths in model radii).
`dir` is `±1` (parallel/anti-parallel to `B`); `rmax = Inf` disables the outer shell. Extra `kw` forward to `solve` (`callback` composes with `[rmin, rmax]`).
"""
function trace end

"""
    find_footpoint(pos, t, solver; kw...) -> (; pos, s) or nothing

Trace to `rmin` along `dir`, returning `(; pos, s)` (`FrameVector`, arc length in model radii) or `nothing` if stopped before `rmin`. Accepts [`trace`](@ref) keywords.
"""
function find_footpoint end

"""
    find_magnetic_equator(pos, t, solver; kw...) -> (; pos, Bmin, s) or nothing

Find the nearest local minimum of `|B|` along the field line through `pos` at `t`.
Returns `(; pos, Bmin, s)` (`FrameVector`, `|B|` [nT], signed arc length positive along `B`) or `nothing` if a boundary is reached first. Accepts [`trace`](@ref) keywords except `dir`.
"""
function find_magnetic_equator end
