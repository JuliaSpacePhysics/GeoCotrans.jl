"""
    MagneticFieldModel

Supertype of field models, called as `model(𝐫, t; from, to)` and summed with `+`.
Single-position calls return a [`FrameVector`](@ref) in the output basis.
Define [`frame`](@ref) and [`evalmodel`](@ref) on the model returned by [`freeze`](@ref).
[`representation`](@ref) defaults to `Cartesian3`.
"""
abstract type MagneticFieldModel end
Base.broadcastable(m::MagneticFieldModel) = Ref(m)

"""
    evalmodel(model, x₁, x₂, x₃, t) -> 3-vector

Evaluate `model` at position `(x₁, x₂, x₃)` in `(frame(model), representation(model))` at time `t`,
returning the magnetic field components in that coordinate system's local basis.
"""
function evalmodel end

representation(::MagneticFieldModel) = Cartesian3

"Return the model to evaluate at `t` (default `model`). [`at`](@ref) reuses the result across positions."
freeze(model, t) = model

_materialize(model) = model

"""
    field = at(model[, t]; from = nothing)

Return a callable `field(𝐫)` with time-dependent state precomputed at `t`.
Omit `t` when the model and frame conversions are time-independent.

`from` sets the default input coordinate system and caches its rotation.
`at(field; from)` rebinds `field` to another system.

For a matrix with one position per column, use `field(X; dim = 2)`.
"""
at(model, t = nothing; from = nothing) = _bind_from(_materialize(freeze(model, t)), t, from)

function _bind_from(m, t, from)
    isnothing(from) && return At(m, nothing, I, t)
    csys = _csys(from)
    _require_frame(csys[1])
    return At(m, csys, _rotation_to(m, csys[1], t), t)
end

function _native_frame(m)
    f = frame(m)
    isnothing(f) && throw(ArgumentError("$(typeof(m)) has no native reference frame"))
    return f
end

function _rotation_to(m, f, t)
    mf = _native_frame(m)
    # decided by type so `R` is inferable
    return Base.issingletontype(typeof(f)) && mf === f ? I : rotation(f, mf, t)
end

struct At{M, C, R, T}
    model::M
    csys::C
    R::R
    t::T
end
Base.broadcastable(a::At) = Ref(a)

function at(a::At, t = a.t; from = a.csys)
    isequal(t, a.t) && return _bind_from(a.model, t, from)
    isnothing(a.t) || throw(ArgumentError("model is already bound to $(a.t), got t = $t"))
    return at(a.model, t; from)
end

frame(a::At) = frame(a.model)
representation(a::At) = representation(a.model)

(m::MagneticFieldModel)(𝐫, t = nothing; kw...) = _bind_from(freeze(m, t), t, nothing)(𝐫; kw...)

function (a::At)(𝐫; from = nothing, to = nothing, kw...)
    from_csys = _pos_csys(𝐫, from, something(a.csys, (nothing, Cartesian3)))
    _require_frame(from_csys[1])
    to_csys = _csys(to, from_csys)
    pos = _sample(𝐫)
    out = to_csys[2] === Cartesian3 ? to_csys[1] : _local_frame(to_csys..., transform_position(from_csys..., to_csys..., pos, a.t))
    return FrameVector(out, evaluate_model(a, pos, from_csys, out; kw...))
end

(a::At)(x::Number, y::Number, z::Number; kw...) = a((x, y, z); kw...)
function (a::At)(xs::AbstractMatrix; dim = nothing, from = nothing, kw...)
    b = isnothing(a.csys) ? at(a; from = _csys(from)) : a
    return _map_samples(v -> b(v; from, kw...), xs; dim)
end
function (a::At)(xs::_SampleVector; dim = nothing, from = nothing, kw...)
    Base.depwarn("Passing a vector of positions to a field returned by at is deprecated. Use field.(positions) instead.", :At)
    b = isnothing(a.csys) ? at(a; from = _samples_csys(unwrap(xs), from)) : a
    return _map_samples(v -> b(v; from, kw...), xs; dim)
end

evaluate_model(a::At{<:Any, <:Any, <:UniformScaling}, pos, from, out; kw...) =
    evaluate_model(a.model, pos, a.t, from, out; kw...)

_ref_frame(f::AbstractReferenceFrame) = f
_ref_frame(b::AbstractBasis) = _ref_frame(parent_frame(b))

function evaluate_model(a::At, pos, from, out; kw...)
    f, mf = a.csys[1], frame(a.model)
    if from[1] == f
        pos = a.R * to_cartesian(from[2], pos)
        from = (mf, Cartesian3)
    end
    if _ref_frame(out) == f
        B = transpose(a.R) * evaluate_model(a.model, pos, a.t, from, mf; kw...)
        return _rotate(f, out, B, a.t)
    end
    return evaluate_model(a.model, pos, a.t, from, out; kw...)
end
function Base.show(io::IO, a::At)
    print(io, "at(", a.model)
    isnothing(a.t) || print(io, ", ", a.t)
    if !isnothing(a.csys)
        print(io, "; from = ", a.csys[2] === Cartesian3 ? a.csys[1] : a.csys)
    end
    return print(io, ")")
end

_components(c::_Tagged) = Tuple(c)
_components(𝐫) = 𝐫

(m::MagneticFieldModel)(xs::_Batch; dim = nothing, kw...) = m(xs, _maybe_times(xs, dim); dim, kw...)
# one time: bind it once with `at`, which hoists time-only work; per-sample times evaluate directly, as `at` costs more than one evaluation
function (m::MagneticFieldModel)(xs::_Batch, ts; dim = nothing, from = nothing, kw...)
    csys = _samples_csys(unwrap(xs), from)
    return _map_samples(xs, ts; dim, pointwise = (v, t) -> m(v, t; from, kw...)) do t
        a = at(m, t; from = csys)
        v -> a(v; from, kw...)
    end
end

function evaluate_model(model, pos, t, from, out; kw...)
    csys = eval_csys(model, from)
    model_pos = transform_position(from..., csys..., pos, t)
    B = evalmodel(model, csys[2], model_pos, t; kw...)
    return _rotate(_local_frame(csys..., model_pos), out, SVector{3}(B), t)
end

eval_csys(model, from) = (_native_frame(model), representation(model))
evalmodel(m, ::AbstractRepresentation, 𝐫, t; kw...) = evalmodel(m, _components(𝐫)..., t; kw...)

Base.:+(a::MagneticFieldModel, b::MagneticFieldModel) = FieldSum((_terms(a)..., _terms(b)...))

struct FieldSum{T} <: MagneticFieldModel
    models::T
end
_terms(m::FieldSum) = m.models
_terms(m) = (m,)
@static if VERSION >= v"1.11"
    _common(f, xs) = allequal(f, xs) ? f(first(xs)) : nothing
else
    _common(f, xs) = (vs = map(f, xs); allequal(vs) ? first(vs) : nothing)
end
frame(m::FieldSum) = _common(frame, m.models)
representation(m::FieldSum) = _common(representation, m.models)
freeze(m::FieldSum, t) = FieldSum(map(x -> freeze(x, t), m.models))
_materialize(m::FieldSum) = FieldSum(map(_materialize, m.models))
# one rotation per term, as native frames can differ
_rotation_to(m::FieldSum, f, t) = map(x -> _rotation_to(x, f, t), m.models)
evaluate_model(a::At{<:FieldSum, <:Any, <:Tuple}, pos, from, out; kw...) =
    mapreduce((m, R) -> evaluate_model(At(m, a.csys, R, a.t), pos, from, out; kw...), +, a.model.models, a.R)
evaluate_model(m::FieldSum, pos, t, from, out; kw...) = mapreduce(x -> evaluate_model(x, pos, t, from, out; kw...), +, m.models)
Base.show(io::IO, m::FieldSum) = join(io, m.models, " + ")
