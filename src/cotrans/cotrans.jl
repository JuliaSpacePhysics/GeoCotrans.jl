export rotation, transform

"""
    rotation(from => to[, t])

Rotation matrix taking vectors from reference frame `from` to `to` at time `t`, e.g. `rotation(GEI => GSM, t)`.
"""
function rotation end

rotation(::F, ::F, ::Any) where {F <: Frame} = one(SMatrix{3, 3, Float64})
@inline rotation(p::Pair, t = nothing) = rotation(p.first, p.second, t)

"""
    transform(from => to, x[, t]; dim)
    transform(to, x[, t]; dim)

Transform `x` from `from` to `to` at time(s) `t`, e.g. `transform(GEO => GSM, x, t)`.
Tagged coordinates (and vectors of them) carry their own `from`; if given, it must match.

`from` and `to` can be a frame (Cartesian), a representation, or a `(frame, representation)` pair;
an unspecified `to` frame is the source frame (`transform(Spherical, x)`), except that `Geodetic` implies `GEO`.

Vectors transform by rotation only; velocities and electric fields between rotating frames also need `Ω × r` and `u × B` terms.
"""
function transform end

include("rotations.jl")
include("derived.jl")
include("bases.jl")
include("gsw.jl")
include("representations.jl")

for f in (:car2sph, :sph2car)
    @eval $f(rθφ) = $f(rθφ...)
    @eval $f(B, rθφ) = $f(B..., rθφ...)
    @eval export $f
end

# `rotations.jl` defines each edge in one direction; every other pair composes edges along a shortest path
const edges = (
    (:GEI, :GEO), (:GEI, :GSM), (:GEI, :GSE), (:GEI, :SM),
    (:GEO, :GSM), (:GEO, :SM), (:GSE, :GSM), (:GEO, :MAG), (:GSM, :SM), (:J2000, :GEI),
)

for (A, B) in edges
    @eval rotation(::Frame{$(QuoteNode(B))}, ::Frame{$(QuoteNode(A))}, t) = transpose(rotation($A, $B, t))
end

function _shortest_path(from, to)
    prev = Dict(from => from)
    queue = [from]
    while !haskey(prev, to)
        u = popfirst!(queue)
        for (a, b) in edges, (p, q) in ((a, b), (b, a))
            p == u && !haskey(prev, q) && (prev[q] = u; push!(queue, q))
        end
    end
    path = [to]
    while path[end] != from
        push!(path, prev[path[end]])
    end
    return reverse!(path)
end

for A in FRAME_NAMES, B in FRAME_NAMES
    path = _shortest_path(A, B)
    length(path) > 2 || continue
    R = foldl((R, i) -> :(rotation($(path[i]), $(path[i + 1]), t) * $R), 2:(length(path) - 1);
        init = :(rotation($(path[1]), $(path[2]), t)))
    @eval rotation(::Frame{$(QuoteNode(A))}, ::Frame{$(QuoteNode(B))}, t) = $R
end

@inline function _pair_csys(p::Pair)
    c0 = _csys(p.first)
    return c0, _to_csys(p.second, c0[1])
end

@inline transform(To, x::_Tagged, t = nothing) = transform(nothing => To, x, t)

@inline function transform(p::Pair, x::_Tagged, t = nothing)
    c0 = _pos_csys(x, p.first)
    c1 = _to_csys(p.second, c0[1])
    return _tagged(c1..., _converter(c0, c1, t)(x))
end

@inline transform(To, x::_SampleVector, t; dim = nothing) = _transform_samples(nothing => To, x, t; dim)
@inline transform(To, x::_SampleVector; dim = nothing) = _transform_samples(nothing => To, x, _maybe_times(x, dim); dim)
@inline transform(p::Pair, x::_SampleVector, t; dim = nothing) = _transform_samples(p, x, t; dim)
@inline transform(p::Pair, x::_SampleVector; dim = nothing) = _transform_samples(p, x, _maybe_times(x, dim); dim)

# one converter when the element type fixes the coordinate system, else per sample
@inline function _transform_samples((from, to)::Pair, x, t; dim = nothing)
    U = unwrap(x)
    c0 = _samples_csys(U, from)
    isnothing(c0) && return _map_samples(t -> v -> transform(from => to, v, t), x, t; dim)
    c1 = _to_csys(to, c0[1])
    tag = _may_have_tags(U) ? (v -> _tagged(c1..., v)) : identity
    return _map_samples(x, t; dim) do t
        g = _converter(c0, c1, t)
        v -> tag(g(v))
    end
end

_tagged(f, ::Representation{:Cartesian3}, x) = FrameVector(f, x)
_tagged(f, ::Representation{:Spherical}, x) = SphericalPoint(f, x)
_tagged(::Frame{:GEO}, ::Representation{:Geodetic}, x) = GeodeticPoint(x[1], x[2], x[3])

# per-sample map of components from `(f0, r0)` to `(f1, r1)` at time `t`
@inline _converter(p::Pair, t) = _converter(_pair_csys(p)..., t)
@inline function _converter((f0, r0), (f1, r1), t)
    # non-Cartesian representations are positions, so neither endpoint may be a vector-only basis
    (r0 !== Cartesian3 || r1 !== Cartesian3) && (_require_frame(f0); _require_frame(f1))
    R = rotation(f0, f1, t)
    return x -> from_cartesian(r1, R * to_cartesian(r0, x))
end

_check_raw_coords(x) = eltype(x) <: Number || all(c -> c isa Number, x) ||
    throw(ArgumentError("expected numeric 3-vector coordinates, got $(typeof(x))"))

@inline function transform(p::Pair, x, t = nothing)
    _check_raw_coords(x)
    return _apply(_converter(p, t), x)
end
transform(p::Pair, x::Tuple, t = nothing) = transform(p, SVector(x), t)
_apply(g, x) = g(x)
_apply(g, x::AbstractArray) = rebuild(x, g(unwrap(x)))

@inline function transform(p::Pair, A::AbstractMatrix, t; dim = nothing)
    c0, c1 = _pair_csys(p)
    bt = Base.broadcastable(t)
    # Cartesian at one time: rotate all samples in one product
    if isempty(axes(bt)) && c0[2] === Cartesian3 && c1[2] === Cartesian3
        d = resolve_dim(A, dim)
        d in (1, 2) || throw(ArgumentError("matrix sample dimension must be 1 or 2, got $d"))
        R, U = rotation(c0[1], c1[1], bt[]), unwrap(A)
        return rebuild(A, d == 2 ? R * U : U * transpose(R))
    end
    return _map_samples(t -> _converter(c0, c1, t), A, t; dim)
end

# containers carrying their own times (e.g. DimArray, KeyedArray) or time-independent transforms
@inline transform(p::Pair, A::AbstractMatrix; dim = nothing) = transform(p, A, _maybe_times(A, dim); dim)

for F1 in FRAME_NAMES, F2 in FRAME_NAMES
    F1 == F2 && continue
    a, b = Symbol(lowercase(String(F1))), Symbol(lowercase(String(F2)))
    func = Symbol(a, "2", b)
    from_text = chopsuffix(FrameDescriptions[F1], " reference frame.")
    to_text = chopsuffix(FrameDescriptions[F2], " reference frame.")
    doc = """GeoCotrans.$(func)(x[, t])

    Transforms coordinate(s) `x` from $(from_text) to $(to_text) reference frame at time(s) `t`.

    Equivalent to [`transform`](@ref)`($F1 => $F2, x[, t])`.
    """
    @eval $func(x, t; kw...) = transform($F1 => $F2, x, t; kw...)
    @eval $func(A; kw...) = transform($F1 => $F2, A; kw...)
    @eval @doc $doc $func
    VERSION >= v"1.11" && eval(Expr(:public, func))
end
