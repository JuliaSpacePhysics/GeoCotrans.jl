module GeoCotransSciMLExt
using SciMLBase
using GeoCotrans: IGRF, at, to_cartesian, FrameVector, _pos_csys
using StaticArrays
using LinearAlgebra: dot, normalize, norm

import GeoCotrans: trace, find_footpoint, find_magnetic_equator

function trace_setup(model, pos, from, rmin, rmax, maxs; dir = 1)
    dir in (1, -1) || throw(ArgumentError("dir must be 1 or -1, got $dir"))
    SV3 = SVector{3,Float64}
    from = _pos_csys(pos, from)
    m = at(model; from = from[1])
    u0 = SV3(to_cartesian(from[2], pos))
    rmin, rmax, maxs = Float64.((rmin, rmax, maxs))
    0 <= rmin < rmax || throw(ArgumentError("expected 0 ≤ rmin < rmax, got [$rmin, $rmax]"))
    r = norm(u0)
    isfinite(r) && rmin - _boundary_tol(r) <= r <= rmax + _boundary_tol(r) ||
        throw(ArgumentError("start at r = $r is outside [rmin, rmax] = [$rmin, $rmax]"))
    B = r -> SV3(m(r))
    return (; u0, B, F = from[1], rmin, rmax, maxs)
end

# du/ds = ±B̂(u), s = arc length
function field_line_ode(u, p, s)
    B, sgn = p
    return sgn * normalize(B(u))
end

_boundary_tol(r) = 16 * eps(r)

# ContinuousCallback only fires on sign crossings, missing starts already on rmin/rmax
function leaves_domain(u0, B, dir, rmin, rmax)
    r = norm(u0)
    radial = dir * dot(u0, B(u0))
    return (r <= rmin + _boundary_tol(r) && radial < 0) ||
        (r >= rmax - _boundary_tol(r) && radial > 0)
end

function boundary_callback(rmin, rmax, stop! = terminate!)
    rmin2, rmax2 = rmin^2, rmax^2
    function shell(u, t, integrator)
        r2 = sum(abs2, u)
        return min(r2 - rmin2, rmax2 - r2)
    end
    return ContinuousCallback(shell, nothing, stop!)
end

function solve_field_line(st, dir, solver, callbacks...; stop! = terminate!, kw...)
    (; u0, B, rmin, rmax, maxs) = st
    smax = leaves_domain(u0, B, dir, rmin, rmax) ? 0.0 : maxs
    # FullSpecialize avoids DiffEqBase AutoSpecialize callback type-erasure
    prob = ODEProblem{false,SciMLBase.FullSpecialize}(field_line_ode, u0, (0.0, smax), (B, float(dir)))
    callback = CallbackSet(boundary_callback(rmin, rmax, stop!), callbacks...)
    return solve(prob, solver; callback, kw...)
end

trace(pos, t, solver; model=IGRF(), kw...) = trace(pos, solver; model=at(model, t), kw...)
function trace(pos, solver; model=IGRF(), dir=1, from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, callback=nothing, kw...)
    st = trace_setup(model, pos, from, rmin, rmax, maxs; dir)
    return solve_field_line(st, dir, solver, callback; kw...)
end

find_footpoint(pos, t, solver; model=IGRF(), kw...) = find_footpoint(pos, solver; model=at(model, t), kw...)
function find_footpoint(pos, solver; model=IGRF(), dir=1, from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, callback=nothing, kw...)
    st = trace_setup(model, pos, from, rmin, rmax, maxs; dir)
    (; u0, B, F, rmin, rmax) = st
    if leaves_domain(u0, B, dir, rmin, rmax)
        r = norm(u0)
        return r <= rmin + _boundary_tol(r) ? (; pos=FrameVector(F, u0), s=0.0) : nothing
    end
    hit = Ref(false)
    stop!(integrator) = (r = norm(integrator.u); hit[] = abs(r - rmin) < abs(r - rmax); terminate!(integrator))
    sol = solve_field_line(st, dir, solver, callback; stop!, save_everystep=false, kw...)
    return hit[] ? (; pos=FrameVector(F, sol.u[end]), s=sol.t[end]) : nothing
end

find_magnetic_equator(pos, t, solver; model=IGRF(), kw...) = find_magnetic_equator(pos, solver; model=at(model, t), kw...)
function find_magnetic_equator(pos, solver; model=IGRF(), from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, callback=nothing, kw...)
    st = trace_setup(model, pos, from, rmin, rmax, maxs)
    (; u0, B, F) = st
    dBds = let B = B, ε = 1.0e-6
        u -> (Bu=B(u); nb=norm(Bu); (norm(B(u + (ε / nb) * Bu)) - nb) / ε)
    end
    g0 = dBds(u0)
    g0 == 0 && return (; pos=FrameVector(F, u0), Bmin=norm(B(u0)), s=0.0)
    dir = -sign(g0)  # walk downhill in |B|
    found = Ref(false)
    # interp_points=2: |B| extrema are ~Re apart, much coarser than ODE steps
    equator = ContinuousCallback(
        (u, s, integrator) -> dir * dBds(u),
        integrator -> (found[] = true; terminate!(integrator)),
        nothing;
        interp_points = 2,
    )
    sol = solve_field_line(st, dir, solver, equator, callback; save_everystep=false, kw...)
    found[] || return nothing  # stopped at rmin/rmax/maxs, not at a minimum
    u, s = sol.u[end], sol.t[end]
    return (; pos=FrameVector(F, u), Bmin=norm(B(u)), s=dir * s)
end

end
