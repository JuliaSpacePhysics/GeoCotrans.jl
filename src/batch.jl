# Batched input: a vector of samples, or a matrix with samples along `dim`, at one time `t` or one per sample.
# `factory(t)` builds the per-sample map for a shared time, so time-only work runs once;
# `pointwise(x, t)` maps one sample at its own time.
@inline _map_samples(f, x; dim = nothing) = mapsamples(v -> _sample_out(x, f(_sample(v))), x; dim)
@inline function _map_samples(factory, x, t; pointwise = (v, t) -> factory(t)(v), dim = nothing)
    bt = Base.broadcastable(t)
    isempty(axes(bt)) || return mapsamples((v, t) -> _sample_out(x, pointwise(_sample(v), t)), x, bt; dim)
    return _map_samples(factory(bt[]), x; dim)
end
_sample(v::_Tagged) = v
_sample(v) = SVector{3}(v)
_sample_out(::AbstractMatrix, v::FrameVector) = SVector(v)
_sample_out(_, v) = v

const _SampleVector = AbstractVector{<:Union{AbstractVector, NTuple{3, Any}, _Tagged}}
const _Batch = Union{_SampleVector, AbstractMatrix}
# Times from the sample axis when it holds time values
function _maybe_times(x, dim)
    k = axiskeys(x, resolve_dim(x, dim))
    return k isa AbstractVector{<:Dates.AbstractTime} ? k : nothing
end

# A wide vector element type can hide frame tags. Matrix samples are always component slices.
_may_have_tags(U::AbstractVector) = typeintersect(eltype(U), _Tagged) !== Union{}
_may_have_tags(::AbstractMatrix) = false
function _samples_csys(U, from)
    if _may_have_tags(U)
        csys = _eltype_csys(eltype(U))
        return isnothing(csys) ? nothing : _merge_csys(from, csys)
    end
    return _csys(from)
end
