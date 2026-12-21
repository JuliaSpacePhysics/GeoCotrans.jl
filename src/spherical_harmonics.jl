# Σⱼ terms[j] αʲ⁻¹ elementwise, lazily: the harmonic kernel reads each coefficient once
struct LazyPoly{T, N, A <: Tuple{Vararg{AbstractArray{<:Any, N}}}, R} <: AbstractArray{T, N}
    terms::A
    α::R
    function LazyPoly(terms::Tuple{Vararg{AbstractArray}}, α)
        allequal(map(axes, terms)) || throw(DimensionMismatch("polynomial terms differ in axes"))
        T = promote_type(typeof(α), map(eltype, terms)...)
        return new{T, ndims(first(terms)), typeof(terms), typeof(α)}(terms, α)
    end
end

Base.size(p::LazyPoly) = size(first(p.terms))
Base.IndexStyle(::Type{<:LazyPoly{T, N, A}}) where {T, N, A} = _index_style(fieldtypes(A)...)
_index_style(A) = IndexStyle(A)
_index_style(A, B...) = IndexStyle(IndexStyle(A), _index_style(B...))
@inline function Base.getindex(p::LazyPoly, i::Int...)
    @boundscheck checkbounds(p, i...)
    return evalpoly(p.α, map(c -> @inbounds(c[i...]), p.terms))
end

_degree(g::AbstractMatrix) = size(g, 1) - 1
_order(g::AbstractMatrix) = size(g, 2) - 1

"""
    GaussCoefficients(g, h)

Schmidt semi-normalized Gauss coefficients; `c[n, m]` returns `(; g, h)`.
"""
struct GaussCoefficients{G <: AbstractMatrix, H <: AbstractMatrix}
    g::G
    h::H
    function GaussCoefficients(g::G, h::H) where {G <: AbstractMatrix, H <: AbstractMatrix}
        size(g) == size(h) || throw(DimensionMismatch("g has size $(size(g)), h has size $(size(h))"))
        return new{G, H}(g, h)
    end
end

function Base.getindex(c::GaussCoefficients, n::Int, m::Int)
    0 <= m <= n || throw(BoundsError(c, (n, m)))
    return (g = c.g[n + 1, m + 1], h = c.h[n + 1, m + 1])
end
Base.show(io::IO, c::GaussCoefficients) = print(io, "GaussCoefficients(degree=", _degree(c.g), ", order=", _order(c.g), ")")

"""
    TimeVaryingGaussCoefficients(epochs, pieces)
    TimeVaryingGaussCoefficients(epochs, coefficients)

Gauss coefficients piecewise polynomial in time between sorted `epochs` and throws outside them.
On `[epochs[i], epochs[i + 1]]`, `c(t) = Σⱼ pieces[i][j] αʲ⁻¹` with `α = (t - epochs[i]) / (epochs[i + 1] - epochs[i])`.
Given `coefficients` at the epochs, interpolates linearly.
"""
struct TimeVaryingGaussCoefficients{E <: AbstractVector, P <: AbstractVector{<:Tuple}}
    epochs::E
    pieces::P
    function TimeVaryingGaussCoefficients(epochs::E, pieces::P) where {E <: AbstractVector, P <: AbstractVector{<:Tuple}}
        Base.require_one_based_indexing(epochs, pieces)
        length(epochs) >= 2 || throw(ArgumentError("at least two epochs are required"))
        length(pieces) == length(epochs) - 1 || throw(DimensionMismatch("need one piece per interval between epochs"))
        all(i -> epochs[i] < epochs[i + 1], 1:(length(epochs) - 1)) || throw(ArgumentError("epochs must be strictly increasing"))
        allequal(size(c.g) for p in pieces for c in p) || throw(DimensionMismatch("coefficient sets must have the same size"))
        return new{E, P}(epochs, pieces)
    end
end

function TimeVaryingGaussCoefficients(epochs::AbstractVector, coefficients::AbstractVector{<:GaussCoefficients})
    Base.require_one_based_indexing(epochs, coefficients)
    length(epochs) >= 2 || throw(ArgumentError("at least two epochs are required"))
    length(coefficients) == length(epochs) || throw(DimensionMismatch("need one coefficient set per epoch"))
    pieces = [(c0, GaussCoefficients(c1.g - c0.g, c1.h - c0.h)) for (c0, c1) in zip(coefficients, @view coefficients[2:end])]
    return TimeVaryingGaussCoefficients(epochs, pieces)
end

@inline function (c::TimeVaryingGaussCoefficients)(t)
    eps = c.epochs
    t = eltype(eps)(t)
    first(eps) <= t <= last(eps) || _throw_epochs(c, t)
    i = min(searchsortedlast(eps, t), length(eps) - 1)
    p = c.pieces[i]
    α = (t - eps[i]) / (eps[i + 1] - eps[i])
    return GaussCoefficients(LazyPoly(map(x -> x.g, p), α), LazyPoly(map(x -> x.h, p), α))
end

(c::TimeVaryingGaussCoefficients)(::Nothing) =
    throw(ArgumentError("time is required for time-varying Gauss coefficients (epochs $(first(c.epochs)) to $(last(c.epochs)))"))

@noinline _throw_epochs(c, t) =
    throw(DomainError(t, "outside the coefficient epochs $(first(c.epochs)) to $(last(c.epochs))"))

"""
    SphericalHarmonicModel(name, coeffs; frame, radius = 1.0, degree = nothing, order = nothing)

Internal field model in `frame` from [`GaussCoefficients`](@ref) `coeffs`.
`radius` records the reference radius (metadata only; positions are passed in units of `radius`), and `degree`/`order` truncate the expansion.
"""
struct SphericalHarmonicModel{C, R, F <: AbstractReferenceFrame} <: MagneticFieldModel
    name::String
    coeffs::C
    radius::R
    degree::Int
    order::Int
    frame::F
end

function SphericalHarmonicModel(name, coeffs; frame, radius = 1.0, degree = nothing, order = nothing)
    g = _first_coeffs(coeffs).g
    degree = @something degree _degree(g)
    order = min(@something(order, _order(g)), degree)
    0 <= degree <= _degree(g) && 0 <= order <= _order(g) ||
        throw(ArgumentError("degree $degree and order $order exceed the coefficients' degree $(_degree(g)) and order $(_order(g))"))
    frame isa AbstractReferenceFrame || throw(ArgumentError("expected a reference frame, got $(repr(frame))"))
    return SphericalHarmonicModel(String(name), coeffs, radius, degree, order, frame)
end

_first_coeffs(c::GaussCoefficients) = c
_first_coeffs(c::TimeVaryingGaussCoefficients) = first(first(c.pieces))

frame(m::SphericalHarmonicModel) = m.frame
representation(::SphericalHarmonicModel) = Spherical

@inline _expansion(m::SphericalHarmonicModel, t) = _expansion(freeze(m, t).coeffs, m)
@inline _expansion(c::GaussCoefficients, m) = Irregular(Schmidt, c.g, c.h; scale = -1, degree = m.degree, order = m.order)
@inline _expansion(packed, m) = packed

evalmodel(m::SphericalHarmonicModel, r, θ, φ, t) =
    gradient(_expansion(m, t), SHESphericalPoint(r, θ, φ))
evalmodel(m::SphericalHarmonicModel, ::Representation{:Cartesian3}, 𝐫, t) =
    gradient(_expansion(m, t), 𝐫)

eval_csys(m::SphericalHarmonicModel, from) = from == (m.frame, Spherical) ? from : (m.frame, Cartesian3)

_with_coeffs(m::SphericalHarmonicModel, c) = SphericalHarmonicModel(m.name, c, m.radius, m.degree, m.order, m.frame)
freeze(m::SphericalHarmonicModel{<:TimeVaryingGaussCoefficients}, t) = _with_coeffs(m, m.coeffs(t))
function _materialize(m::SphericalHarmonicModel{<:GaussCoefficients})
    (; g, h) = m.coeffs
    # `pack` converts coefficients to Float64, which e.g. dual numbers do not support
    packable = promote_type(eltype(g), eltype(h)) <: Base.IEEEFloat
    return _with_coeffs(m, packable ? pack(_expansion(m.coeffs, m)) : GaussCoefficients(collect(g), collect(h)))
end

function Base.show(io::IO, m::SphericalHarmonicModel)
    print(io, "SphericalHarmonicModel(name=", m.name, ", radius=", m.radius, ", degree=", m.degree, ", order=", m.order)
    m.coeffs isa TimeVaryingGaussCoefficients && print(io, ", epochs=", first(m.coeffs.epochs), " to ", last(m.coeffs.epochs))
    return print(io, ")")
end
