# Batched input: a vector of samples, or a matrix with samples along `dim`, at one time `t` or one per sample.
# `factory(t)` builds the per-sample map for a shared time, so time-only work runs once;
# `pointwise(x, t)` maps one sample at its own time.
@inline function _map_samples(factory, x, t; pointwise = (v, t) -> factory(t)(v), dim = nothing)
    bt = Base.broadcastable(t)
    isempty(axes(bt)) || return mapsamples((v, t) -> pointwise(_sample(v), t), x, bt; dim)
    g = factory(bt[])
    return mapsamples(v -> g(_sample(v)), x; dim)
end
_sample(v::_Tagged) = v
_sample(v) = SVector{3}(v)

const _SampleVector = AbstractVector{<:Union{AbstractVector, AbstractPoint}}
const _Batch = Union{_SampleVector, AbstractMatrix}

# A wide vector element type can hide frame tags. Matrix samples are always component slices.
_may_have_tags(U::AbstractVector) = typeintersect(eltype(U), _Tagged) !== Union{}
_may_have_tags(::AbstractMatrix) = false
function _samples_csys(U, from, default = (nothing, Cartesian3))
    if _may_have_tags(U)
        csys = _eltype_csys(eltype(U))
        return isnothing(csys) ? nothing : _merge_csys(from, csys)
    end
    return _csys(from, default)
end
