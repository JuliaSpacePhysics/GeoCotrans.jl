module GeoCotransSciMLExt
using SciMLBase
using GeoCotrans: IGRF, at, to_cartesian, FrameVector, _pos_csys
using StaticArrays
using LinearAlgebra: normalize, norm

import GeoCotrans: trace, find_magequator

# Integrate in Cartesian `from` with the model at `t`
function trace_setup(model, pos, t, from, rmin, rmax, maxs)
    SV3 = SVector{3,Float64}
    from = _pos_csys(pos, from)
    m = at(model, t; from = from[1])
    u0 = SV3(to_cartesian(from[2], pos))
    rmin, rmax, maxs = Float64.((rmin, rmax, maxs))
    0 <= rmin < rmax || throw(ArgumentError("expected 0 ≤ rmin < rmax, got [$rmin, $rmax]"))
    check_start(u0, rmin, rmax)
    B = r -> SV3(m(r))
    return (; u0, B, F = from[1], rmin, rmax, maxs)
end

# du/ds = ±B̂(u), s = arc length
function field_line_ode(u, p, s)
    B, sgn = p
    return sgn * normalize(B(u))
end

_boundary_tol(r) = 16 * eps(r)

function check_start(u0, rmin, rmax)
    r = norm(u0)
    isfinite(r) && rmin - _boundary_tol(r) <= r <= rmax + _boundary_tol(r) ||
        throw(ArgumentError("start at r = $r is outside [rmin, rmax] = [$rmin, $rmax]"))
end

function boundary_callback(rmin, rmax)
    rmin2, rmax2 = rmin^2, rmax^2
    function shell(u, t, integrator)
        r2 = sum(abs2, u)
        return min(r2 - rmin2, rmax2 - r2)
    end
    return ContinuousCallback(shell, nothing, terminate!)
end

function trace(
    pos, t, solver;
    model=IGRF(),
    dir=1,
    from=nothing,
    rmin=1.0,
    rmax=10.0,
    maxs=100.0,
    callback=nothing,
    kwargs...
)
    dir in (1, -1) || throw(ArgumentError("dir must be 1 or -1, got $dir"))
    (; u0, B, rmin, rmax, maxs) = trace_setup(model, pos, t, from, rmin, rmax, maxs)
    # FullSpecialize: DiffEqBase >= 7.21.2 type-erases callbacks of AutoSpecialize problems
    # and calls them via invokelatest (~3x allocations per trace)
    prob = ODEProblem{false,SciMLBase.FullSpecialize}(field_line_ode, u0, (0.0, maxs), (B, float(dir)))
    callback = CallbackSet(boundary_callback(rmin, rmax), callback)
    return solve(prob, solver; callback, kwargs...)
end

function find_magequator(pos, t, solver; model=IGRF(), from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, callback=nothing, kw...)
    (; u0, B, F, rmin, rmax, maxs) = trace_setup(model, pos, t, from, rmin, rmax, maxs)
    dBds = let B = B, ε = 1.0e-6
        u -> (Bu=B(u); nb=norm(Bu); (norm(B(u + (ε / nb) * Bu)) - nb) / ε)
    end
    g0 = dBds(u0)
    g0 == 0 && return (; pos=FrameVector(F, u0), Bmin=norm(B(u0)), s=0.0)
    dir = -sign(g0)  # walk downhill in |B|
    found = Ref(false)
    # terminate at the upcrossing of d|B|/ds along the trace;
    # interp_points=2 since |B| extrema are ~Re apart, far coarser than the steps
    equator = ContinuousCallback(
        (u, s, integrator) -> dir * dBds(u),
        integrator -> (found[] = true; terminate!(integrator)),
        nothing;
        interp_points = 2,
    )
    callback = CallbackSet(boundary_callback(rmin, rmax), equator, callback)
    prob = ODEProblem{false,SciMLBase.FullSpecialize}(field_line_ode, u0, (0.0, maxs), (B, dir))
    sol = solve(prob, solver; callback, save_everystep=false, kw...)
    found[] || return nothing  # stopped at rmin/rmax/maxs, not at a minimum
    u, s = sol.u[end], sol.t[end]
    return (; pos=FrameVector(F, u), Bmin=norm(B(u)), s=dir * s)
end

end
