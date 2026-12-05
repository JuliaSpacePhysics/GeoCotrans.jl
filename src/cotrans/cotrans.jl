export rotation, transform

"""
    rotation(from => to, t)

Rotation matrix taking vectors from reference frame `from` to `to` at time `t`, e.g. `rotation(GEI => GSM, t)`.
"""
function rotation end

rotation(::F, ::F, ::Any) where {F <: Frame} = one(SMatrix{3, 3, Float64})
@inline rotation(p::Pair, t) = rotation(p.first, p.second, t)

"""
    transform(from => to, x, t; dim)
    transform(from => to, A; dim)
    transform(to, x::Union{FrameVector, AbstractPoint}, t)

Transform `x` from reference frame `from` to `to` at time(s) `t`, e.g. `transform(GEO => GSM, x, t)`.
`from` can be omitted for tagged coordinates (`GEO(...)`, `GeodeticPoint(...)`, `SphericalPoint(...)`) and vectors of them; a given `from` must match their frame.
`from`/`to` may carry a representation, e.g. `Geodetic => GSM` or `GSM => (GSE, Spherical)`; otherwise components are Cartesian.

For batched inputs and time arguments, see the [`GeoCotrans`](@ref) conventions.

Vectors transform by the frames' rotation only. Velocities and electric fields
between frames rotating relative to each other also need `Ω × r` and `u × B` terms.
"""
function transform end

include("rotations.jl")
include("derived.jl")
include("bases.jl")
include("gsw.jl")
include("representations.jl")

for f in (:car2sph, :car2sphd, :sph2car, :sphd2car)
    @eval $f(rθφ) = $f(rθφ...)
    @eval $f(B, rθφ) = $f(B..., rθφ...)
    @eval export $f
end

# `rotations.jl` defines each edge in one direction; every other pair composes edges along a shortest path
const edges = ((:GEI, :GEO), (:GEI, :GSM), (:GEI, :GSE), (:GSE, :GSM), (:GEO, :MAG), (:GSM, :SM), (:J2000, :GEI))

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

@inline transform(To, x::_Tagged, t) = transform(frame(x) => To, x, t)

@inline function transform(p::Pair, x::_Tagged, t)
    f0, r0 = frame(x), representation(x)
    _check_frame_match(_csys(p.first)[1], f0)
    f1, r1 = _csys(p.second)
    return _tagged(f1, r1, _converter((f0, r0), (f1, r1), t)(x))
end

@inline transform(To, x::_SampleVector, t) = _transform_tagged(To, x, t)

# one converter when the element type fixes the coordinate system, else per sample
@inline function _transform_tagged(spec, x, t)
    c0 = _eltype_csys(eltype(unwrap(x)))
    isnothing(c0) && return _map_samples(t -> v -> transform(spec, v, t), x, t)
    spec isa Pair && _check_frame_match(_csys(spec.first)[1], c0[1])
    c1 = _csys(spec isa Pair ? spec.second : spec)
    return _map_samples(x, t) do t
        g = _converter(c0, c1, t)
        v -> _tagged(c1..., g(v))
    end
end

_tagged(f, ::Representation{:Cartesian3}, x) = FrameVector(f, x)
_tagged(f, ::Representation{:Spherical}, x) = SphericalPoint(f, x)
_tagged(::Frame{:GEO}, ::Representation{:Geodetic}, x) = GeodeticPoint(x[1], x[2], x[3])

# per-sample map of components from `(f0, r0)` to `(f1, r1)` at time `t`
@inline _converter(p::Pair, t) = _converter(_csys(p.first), _csys(p.second), t)
@inline function _converter((f0, r0), (f1, r1), t)
    (r0 !== Cartesian3 || r1 !== Cartesian3) && (_require_frame(f0); _require_frame(f1))
    R = rotation(f0, f1, t)
    return x -> from_cartesian(r1, R * to_cartesian(r0, x))
end

@inline transform(p::Pair, x, t) = _apply(_converter(p, t), x)
transform(p::Pair, x::Tuple, t) = transform(p, SVector(x), t)
_apply(g, x) = g(x)
_apply(g, x::AbstractArray) = rebuild(x, g(unwrap(x)))

# resolve specs once, outside the per-sample loop
function transform(p::Pair, x::_SampleVector, t)
    _may_have_tags(unwrap(x)) && return _transform_tagged(p, x, t)
    c0, c1 = _csys(p.first), _csys(p.second)
    return _map_samples(t -> _converter(c0, c1, t), x, t)
end

@inline function transform(p::Pair, A::AbstractMatrix, t; dim = nothing)
    c0, c1 = _csys(p.first), _csys(p.second)
    bt = Base.broadcastable(t)
    # Cartesian at one time: rotate all samples in one product
    if isempty(axes(bt)) && c0[2] === Cartesian3 && c1[2] === Cartesian3
        d = resolve_dim(A, dim)
        d in (1, 2) || throw(ArgumentError("matrix sample dimension must be 1 or 2, got $d"))
        R, U = rotation(c0[1], c1[1], bt[]), unwrap(A)
        return rebuild(A, d == 2 ? R * U : transpose(R * transpose(U)))
    end
    return _map_samples(t -> _converter(c0, c1, t), A, t; dim)
end

# containers carrying their own times (e.g. DimArray, KeyedArray)
@inline transform(p::Pair, A::AbstractMatrix; dim=nothing) = transform(p, A, times(A, dim); dim)

for F1 in FRAME_NAMES, F2 in FRAME_NAMES
    F1 == F2 && continue
    a, b = Symbol(lowercase(String(F1))), Symbol(lowercase(String(F2)))
    func = Symbol(a, "2", b)
    from_text = chopsuffix(FrameDescriptions[F1], " reference frame.")
    to_text = chopsuffix(FrameDescriptions[F2], " reference frame.")
    doc = """$(func)(x, t)

    Transforms coordinate(s) `x` from $(from_text) to $(to_text) reference frame at time(s) `t`.

    Equivalent to [`transform`](@ref)`($F1 => $F2, x, t)`.
    """
    @eval $func(x, t; kw...) = transform($F1 => $F2, x, t; kw...)
    @eval $func(A; kw...) = transform($F1 => $F2, A; kw...)
    @eval @doc $doc $func
    @eval export $func
end
