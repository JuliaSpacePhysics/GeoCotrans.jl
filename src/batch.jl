# Batched input: a vector of samples, or a matrix with samples along `dim`, at one time `t` or one per sample.
# `factory(t)` builds the per-sample map for a shared time, so time-only work runs once;
# `pointwise(x, t)` maps one sample at its own time.
@inline function _map_samples(factory, x, t; pointwise = (v, t) -> factory(t)(v), dim = nothing)
    d, bt = _sampledim(x, dim), Base.broadcastable(t)
    isempty(axes(bt)) || return mapsamples((v, t) -> pointwise(_sample(v), t), x, bt; dim = d)
    g = factory(bt[])
    return mapsamples(v -> g(_sample(v)), x; dim = d)
end
_sample(v::_Tagged) = v
_sample(v) = SVector{3}(v)

const _Batch = Union{AbstractVector{<:AbstractVector}, AbstractVector{<:AbstractPoint}, AbstractMatrix}

# plain arrays stack samples along their last dimension; keyed containers (e.g. DimArray) declare their time dimension
_sampledim(A, dim) = dimnum(A, dim)
_sampledim(A, ::Nothing) = something(tdimnum(A), ndims(A))

# A wide vector element type can hide frame tags. Matrix samples are always component slices.
_may_have_tags(U::AbstractVector) = typeintersect(eltype(U), _Tagged) !== Union{}
