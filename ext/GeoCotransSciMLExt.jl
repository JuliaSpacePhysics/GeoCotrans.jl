module GeoCotransSciMLExt
using SciMLBase
using GeoCotrans: IGRF, at, frame, transform, Cartesian3, FrameVector, _pos_csys
using StaticArrays
using LinearAlgebra: normalize, norm

import GeoCotrans: trace, find_magequator

# Integrate in Cartesian `from` with the model at `t`
function frozen_field(model, pos, t, from)
    SV3 = SVector{3,Float64}
    native = (frame(model), Cartesian3)  # untagged positions: Cartesian in the model's frame
    from = _pos_csys(pos, from, native)
    csys = (from[1], Cartesian3)
    m = at(model, t, from[1])
    u0 = SV3(transform(from => csys, pos, t))
    B = r -> SV3(m(r; from=csys, to=csys))
    return u0, B, from[1]
end

# du/ds = ±B̂(u), s = arc length
function field_line_ode(u, p, s)
    B, sgn = p
    return sgn * normalize(B(u))
end

# boundaries trigger on crossings, which a start outside [rmin, rmax] never makes
function check_start(u0, rmin, rmax)
    r = norm(u0)
    rmin <= r <= rmax || throw(ArgumentError("start at r = $r Re is outside [rmin, rmax] = [$rmin, $rmax]"))
end

boundary_callback(rmin, rmax) = ContinuousCallback(Shell(rmin, rmax), nothing, terminate!)

struct Shell
    rmin2::Float64
    rmax2::Float64
    Shell(rmin, rmax) = new(Float64(rmin)^2, Float64(rmax)^2)
end
(cb::Shell)(u, t, integrator) = (r2 = sum(abs2, u); (r2 - cb.rmin2) * (cb.rmax2 - r2))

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
    u0, B, _ = frozen_field(model, pos, t, from)
    check_start(u0, rmin, rmax)
    # FullSpecialize: DiffEqBase >= 7.21.2 type-erases callbacks of AutoSpecialize problems
    # and calls them via invokelatest (~3x allocations per trace)
    prob = ODEProblem{false,SciMLBase.FullSpecialize}(field_line_ode, u0, (0.0, maxs), (B, float(dir)))
    callback = CallbackSet(boundary_callback(rmin, rmax), callback)
    return solve(prob, solver; callback, kwargs...)
end

function find_magequator(pos, t, solver; model=IGRF(), from=nothing, rmin=1.0, rmax=10.0, maxs=100.0, callback=nothing, kw...)
    u0, B, F = frozen_field(model, pos, t, from)
    check_start(u0, rmin, rmax)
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
