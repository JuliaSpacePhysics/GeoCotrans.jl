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
_model_csys(m) = (frame(m), representation(m))

"""Precompute time-dependent state at `t`."""
freeze(model, t) = model

"""
    at(model, t[, from]) -> callable `(𝐫; from, to)`

Bind `model` to `t`, precomputing time-only state and the rotation from `from` to the model's frame.
"""
function at(model, t, from = nothing)
    csys = _csys(from, _model_csys(model))
    f = csys[1]
    _require_frame(f)
    m = freeze(model, t)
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
(a::At)(x, y, z; kw...) = _evaluate(a, x, y, z, a.t; kw...)
(a::At)(xs::_Batch; dim = nothing, kw...) = mapsamples(v -> a(_sample(v); kw...), xs; dim)
frame(a::At) = a.csys[1]
representation(a::At) = a.csys[2]
eval_csys(a::At, from) = (a.csys[1], Cartesian3)
# without rotation the model may read any representation of its frame
eval_csys(a::At{<:Any, <:Any, <:UniformScaling}, from) = eval_csys(a.model, from)
function evalmodel(a::At, r::AbstractRepresentation, 𝐫, ::Any; kw...)
    csys = (frame(a.model), r)
    return transpose(a.R) * _evaluate(a.model, a.R * SVector{3}(_components(𝐫)), a.t; from = csys, to = csys, kw...)
end
Base.show(io::IO, a::At) = print(io, "at(", a.model, ", ", a.t, ", ", a.csys[1], ")")

"""Length unit in km or as a Unitful length. Models defining it accept Unitful positions."""
function reference_radius end
reference_radius(a::At) = reference_radius(a.model)

@inline (m::MagneticFieldModel)(𝐫, t = nothing; kw...) = _evaluate(m, 𝐫, t; kw...)

@inline function _evaluate(m, 𝐫, t; from = nothing, to = nothing, scale = nothing, kw...)
    from_csys = _pos_csys(𝐫, from, _model_csys(m))
    _require_frame(from_csys[1])
    to_csys = _csys(to, from_csys)
    𝐫 = _sample(𝐫)
    pos = isnothing(scale) ? 𝐫 : _scale_pos(from_csys[2], 𝐫, scale)
    out = to_csys[2] === Cartesian3 ? to_csys[1] : _local_frame(to_csys..., transform_position(from_csys..., to_csys..., pos, t))
    return FrameVector(out, evaluate_model(m, pos, t, from_csys, out; kw...))
end

@inline (m::MagneticFieldModel)(x, y, z, t = nothing; kw...) = _evaluate(m, x, y, z, t; kw...)
@inline _evaluate(m, x, y, z, t; kw...) = _evaluate(m, SA[x, y, z], t; kw...)

_components(c::AbstractPoint) = Tuple(c)
_components(𝐫) = 𝐫

@inline (m::MagneticFieldModel)(A::AbstractMatrix; dim = nothing, kw...) = m(A, times(A, dim); dim, kw...)
# one time: bind it once with `at`, which hoists time-only work; per-sample times evaluate directly, as `at` costs more than one evaluation
@inline function (m::MagneticFieldModel)(xs::_Batch, ts = nothing; dim = nothing, from = nothing, kw...)
    csys = _samples_csys(unwrap(xs), from, _model_csys(m))
    return _map_samples(xs, ts; dim, pointwise = (v, t) -> m(v, t; from, kw...)) do t
        a = at(m, t, isnothing(csys) ? from : csys)
        v -> a(v; from, kw...)
    end
end

_scale_pos(::Representation{:Spherical}, pos, s) = (c = _components(pos); SA[c[1] * s, c[2], c[3]])
_scale_pos(::Representation{:Cartesian3}, pos, s) = SA[pos[1] * s, pos[2] * s, pos[3] * s]

# Field at `pos` (given in `from`) as components in frame `out`
function evaluate_model(model, pos, t, from, out; kw...)
    csys = eval_csys(model, from)
    model_pos = transform_position(from..., csys..., pos, t)
    B = evalmodel(model, csys[2], model_pos, t; kw...)
    return _rotate(_local_frame(csys..., model_pos), out, SVector{3}(B), t)
end

eval_csys(model, from) = _model_csys(model)
evalmodel(m, ::AbstractRepresentation, 𝐫, t; kw...) = evalmodel(m, _components(𝐫)..., t; kw...)

"Sum of field models, each evaluated in its own coordinate system; untagged input defaults to that of the first term."
Base.:+(a::MagneticFieldModel, b::MagneticFieldModel) = FieldSum((_terms(a)..., _terms(b)...))

struct FieldSum{T} <: MagneticFieldModel
    models::T
end
_terms(m::FieldSum) = m.models
_terms(m) = (m,)
frame(m::FieldSum) = frame(first(m.models))
representation(m::FieldSum) = representation(first(m.models))
freeze(m::FieldSum, t) = FieldSum(map(x -> at(x, t, frame(m)), m.models))
evaluate_model(m::FieldSum, pos, t, from, out; kw...) = mapreduce(x -> evaluate_model(x, pos, t, from, out; kw...), +, m.models)
Base.show(io::IO, m::FieldSum) = join(io, m.models, " + ")
