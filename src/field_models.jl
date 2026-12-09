"""
    MagneticFieldModel

Supertype of field models, called as `model(𝐫, t; from, to)` and summed with `+`.
Single-position calls return a [`FrameVector`](@ref) in the output basis.
Subtypes define [`frame`](@ref)`(m)` and [`evalmodel`](@ref)`(m, x₁, x₂, x₃, t)`,
and optionally [`representation`](@ref)`(m)` (default `Cartesian3`) and [`freeze`](@ref)`(m, t)`.
"""
abstract type MagneticFieldModel end

"""
    evalmodel(model, x₁, x₂, x₃, t) -> 3-vector

Evaluate `model` at position `(x₁, x₂, x₃)` in `(frame(model), representation(model))` at time `t`,
returning the magnetic field components in that coordinate system's local basis.
"""
function evalmodel end

representation(::MagneticFieldModel) = Cartesian3

"""Precompute time-dependent state at `t`."""
freeze(model, t) = model

"""
    at(model, t; from = nothing) -> callable `(𝐫; from, to)`

Bind `model` to `t`, precomputing time-only state and (when `from` is given) the rotation from `from` to the model's frame.
"""
function at(model, t; from = nothing)
    m = freeze(model, t)
    isnothing(from) && return At(m, nothing, I, t)
    csys = _csys(from)
    f = csys[1]
    _require_frame(f)
    mf = frame(m)
    # decided by type so `R` is inferable
    R = Base.issingletontype(typeof(f)) && mf === f ? I : rotation(f, mf, t)
    return At(m, csys, R, t)
end

struct At{M, C, R, T}
    model::M
    csys::C
    R::R
    t::T
end

(a::At)(𝐫; kw...) = _evaluate(a, 𝐫, a.t; kw...)
(a::At)(xs::_Batch; dim = nothing, kw...) = mapsamples(v -> a(_sample(v); kw...), xs; dim)
_default_csys(::MagneticFieldModel) = (nothing, Cartesian3)
_default_csys(a::At) = something(a.csys, (nothing, Cartesian3))
evaluate_model(a::At{<:Any, <:Any, <:UniformScaling}, pos, ::Any, from, out; kw...) =
    evaluate_model(a.model, pos, a.t, from, out; kw...)

_ref_frame(f::AbstractReferenceFrame) = f
_ref_frame(b::AbstractBasis) = _ref_frame(parent_frame(b))

function evaluate_model(a::At, pos, ::Any, from, out; kw...)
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
    print(io, "at(", a.model, ", ", a.t)
    if !isnothing(a.csys)
        print(io, "; from = ", a.csys[2] === Cartesian3 ? a.csys[1] : a.csys)
    end
    return print(io, ")")
end

"""Length unit in km or as a Unitful length. Models defining it accept Unitful positions; returns `nothing` if undefined."""
reference_radius(::Any) = nothing
reference_radius(a::At) = reference_radius(a.model)

@inline (m::MagneticFieldModel)(𝐫, t = nothing; kw...) = _evaluate(m, 𝐫, t; kw...)

@inline function _evaluate(m, 𝐫, t; from = nothing, to = nothing, kw...)
    from_csys = _pos_csys(𝐫, from, _default_csys(m))
    _require_frame(from_csys[1])
    to_csys = _csys(to, from_csys)
    pos = _sample(𝐫)
    out = to_csys[2] === Cartesian3 ? to_csys[1] : _local_frame(to_csys..., transform_position(from_csys..., to_csys..., pos, t))
    return FrameVector(out, evaluate_model(m, pos, t, from_csys, out; kw...))
end

_components(c::AbstractPoint) = Tuple(c)
_components(𝐫) = 𝐫

@inline (m::MagneticFieldModel)(A::AbstractMatrix; dim = nothing, kw...) = m(A, times(A, dim); dim, kw...)
# one time: bind it once with `at`, which hoists time-only work; per-sample times evaluate directly, as `at` costs more than one evaluation
@inline function (m::MagneticFieldModel)(xs::_Batch, ts = nothing; dim = nothing, from = nothing, kw...)
    csys = _samples_csys(unwrap(xs), from)
    return _map_samples(xs, ts; dim, pointwise = (v, t) -> m(v, t; from, kw...)) do t
        a = at(m, t; from = csys)
        v -> a(v; from, kw...)
    end
end

# Evaluation pipeline: `_evaluate` (parse `from`/`to`, wrap `FrameVector`) ->
# `evaluate_model` (combinators like `At`, `FieldSum` operating on `(from, out)`) ->
# `evalmodel` / `eval_csys` (leaf models in their native frame).
function evaluate_model(model, pos, t, from, out; kw...)
    csys = eval_csys(model, from)
    model_pos = transform_position(from..., csys..., pos, t)
    B = evalmodel(model, csys[2], model_pos, t; kw...)
    return _rotate(_local_frame(csys..., model_pos), out, SVector{3}(B), t)
end

eval_csys(model, from) = (frame(model), representation(model))
evalmodel(m, ::AbstractRepresentation, 𝐫, t; kw...) = evalmodel(m, _components(𝐫)..., t; kw...)

"Sum of field models, each evaluated in its own coordinate system."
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
reference_radius(m::FieldSum) = _common(reference_radius, m.models)
freeze(m::FieldSum, t) = FieldSum(map(x -> freeze(x, t), m.models))
function at(m::FieldSum, t; from = nothing)
    isnothing(from) && return At(freeze(m, t), nothing, I, t)
    csys = _csys(from)
    _require_frame(csys[1])
    return At(FieldSum(map(x -> at(x, t; from = csys), m.models)), csys, I, t)
end
evaluate_model(m::FieldSum, pos, t, from, out; kw...) = mapreduce(x -> evaluate_model(x, pos, t, from, out; kw...), +, m.models)
Base.show(io::IO, m::FieldSum) = join(io, m.models, " + ")
