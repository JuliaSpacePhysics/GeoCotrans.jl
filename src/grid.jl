"""
    SphericalGrid(frame, r, θ, φ)
    SphericalGrid(frame, rings, φ)

Every combination of radii `r`, colatitudes `θ` [rad], and east longitudes `φ` [rad] in `frame`,
or of `φ` with `(r, θ)` pairs in `rings`.

Field models evaluate on a `SphericalGrid` with the non-scalar coordinate axes in order,
returning [`FrameVector`](@ref)s in the output basis (local [`SphericalBasis`](@ref) by default).
"""
struct SphericalGrid{F <: AbstractReferenceFrame, G <: SHESphericalGrid}
    frame::F
    grid::G
end

SphericalGrid(f::AbstractReferenceFrame, args...) = SphericalGrid(f, SHESphericalGrid(args...))

frame(g::SphericalGrid) = g.frame
representation(::SphericalGrid) = Spherical
Base.size(g::SphericalGrid) = size(g.grid)
Base.show(io::IO, g::SphericalGrid) = print(io, "SphericalGrid(", g.frame, ", size=", size(g), ")")

(m::MagneticFieldModel)(g::SphericalGrid, t = nothing; kw...) = at(m, t)(g; kw...)

function (a::At)(g::SphericalGrid; from = nothing, to = nothing, kw...)
    csys = _merge_csys(from, (g.frame, Spherical))
    b = !isnothing(a.csys) && first(a.csys) == g.frame ? a : at(a; from = csys)
    B = _grid_values(b, g; kw...)
    return _grid_output(B, g, csys, _csys(to, csys), a.t)
end

# Field components in the grid's local SphericalBasis
_grid_values(a::At, g::SphericalGrid; kw...) = _pointwise_grid(a, g; kw...)

function _grid_values(a::At{<:SphericalHarmonicModel}, g::SphericalGrid)
    # In the model's own frame, longitude separates from the harmonic sums.
    return frame(a) == g.frame ? gradient(_expansion(a.model, a.t), g.grid) : _pointwise_grid(a, g)
end

_add_grids!(x, y) = eltype(x) === promote_type(eltype(x), eltype(y)) ? (x .+= y) : map(+, x, y)
_grid_values(a::At{<:FieldSum}, g::SphericalGrid; kw...) =
    reduce(_add_grids!, map((m, R) -> _grid_values(At(m, a.csys, R, a.t), g; kw...), a.model.models, a.R))

_pointwise_grid(a, g; kw...) = map(g.grid) do (; r, θ, φ)
    evaluate_model(a, SVector(r, θ, φ), (g.frame, Spherical), SphericalBasis(g.frame, θ, φ); kw...)
end

function _grid_output(B, g::SphericalGrid, csys, to, t)
    f = g.frame
    if to == csys
        return map((b, p) -> FrameVector(SphericalBasis(f, p.θ, p.φ), b), B, g.grid)
    end
    tf, rep = to
    R = f === tf ? I : rotation(f, tf, t)
    return map(B, g.grid) do b, (; r, θ, φ)
        src = SphericalBasis(f, θ, φ)
        out = rep === Cartesian3 ? tf : _local_frame(tf, rep, from_cartesian(rep, R * sph2car(r, θ, φ)))
        FrameVector(out, _rotate(tf, out, R * _rotate(src, f, b, t), t))
    end
end
