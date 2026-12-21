"Parent frame in the rotation graph"
function parent_frame end

"""
    rotation_from_parent(f::AbstractBasis, t) :: SMatrix{3, 3}

Rotation matrix from `parent_frame(f)` to `f` at time `t`.
"""
function rotation_from_parent end

_depth(::Frame) = 0
_depth(f::AbstractBasis) = _depth(parent_frame(f)) + 1

_wide(x) = x * 1.0

# stops `Frame` pairs with no path from recursing via the method below
rotation(a::Frame, b::Frame, t) = throw(ArgumentError("no rotation is defined from $a to $b"))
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
