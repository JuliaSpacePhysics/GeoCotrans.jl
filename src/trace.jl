"""
    trace(pos[, t], solver; model=IGRF(), dir=1, from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, kw...)

Trace the magnetic field line from `pos` with a SciML ODE `solver`, returning an `ODESolution` sol (`sol.u` Cartesian in `pos`/`from`'s frame, `sol.t` arc length; lengths in model radii).
`dir` is `±1` (parallel/anti-parallel to `B`); `rmax = Inf` disables the outer shell. Extra `kw` forward to `solve` (`callback` composes with `[rmin, rmax]`).

Omit `t` if the model and frame conversion are time-independent. 
"""
function trace end

"""
    find_footpoint(pos[, t], solver; kw...) -> (; pos, s) or nothing

Trace to `rmin` along `dir`, returning `(; pos, s)` (`FrameVector`, arc length in model radii) or `nothing` if stopped before `rmin`. `t` and keywords as in [`trace`](@ref).
"""
function find_footpoint end

"""
    find_magnetic_equator(pos[, t], solver; kw...) -> (; pos, Bmin, s) or nothing

Find the nearest local minimum of `|B|` along the field line through `pos`.
Returns `(; pos, Bmin, s)` (`FrameVector`, `|B|` [nT], signed arc length positive along `B`) or `nothing` if a boundary is reached first. `t` and keywords as in [`trace`](@ref), except `dir`.
"""
function find_magnetic_equator end
