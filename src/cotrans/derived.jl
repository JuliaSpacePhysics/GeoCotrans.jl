# Frames defined by `parent_frame(f)` and `rotation_from_parent(f, t)`.
# `rotation_from_parent` returns an `SMatrix{3, 3}` of eltype at least Float64
_depth(::Frame) = 0
_depth(f::AbstractBasis) = _depth(parent_frame(f)) + 1

_wide(x) = x * 1.0

# stops `Frame` pairs with no path from recursing via the method below
rotation(a::Frame, b::Frame, t) = throw(MethodError(rotation, (a, b, t)))
rotation(a::AbstractBasis, b::AbstractBasis, t) = _rotate(a, b, one(SMatrix{3, 3, Float64}), t)

# Apply `rotation(a, b, t)` to `x`
@inline _rotate(a::Frame, b::Frame, x, t) = a === b ? x : rotation(a, b, t) * x
function _rotate(a::AbstractBasis, b::AbstractBasis, x, t)
    a == b && return x
    da, db = _depth(a), _depth(b)
    return if da > db
        _rotate(parent_frame(a), b, transpose(rotation_from_parent(a, t)) * x, t)
    elseif db > da
        rotation_from_parent(b, t) * _rotate(a, parent_frame(b), x, t)
    else
        rotation_from_parent(b, t) * _rotate(parent_frame(a), parent_frame(b), transpose(rotation_from_parent(a, t)) * x, t)
    end
end
