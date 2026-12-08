# Frames defined by `parent_frame(f)` and `rotation_from_parent(f, t)`.
# `rotation_from_parent` returns an `SMatrix{3, 3}` of eltype at least Float64
_depth(::Frame) = 0
_depth(f::AbstractReferenceFrame) = _depth(parent_frame(f)) + 1

_wide(x) = x * 1.0

function rotation(a::AbstractReferenceFrame, b::AbstractReferenceFrame, t)
    a == b && return one(SMatrix{3, 3, Float64})
    da, db = _depth(a), _depth(b)
    if da > db
        pa, Ra = parent_frame(a), transpose(rotation_from_parent(a, t))
        return pa == b ? Ra : rotation(pa, b, t) * Ra
    elseif db > da
        pb, Rb = parent_frame(b), rotation_from_parent(b, t)
        return a == pb ? Rb : Rb * rotation(a, pb, t)
    else
        da == 0 && throw(MethodError(rotation, (a, b, t)))
        pa, pb = parent_frame(a), parent_frame(b)
        Ra, Rb = transpose(rotation_from_parent(a, t)), rotation_from_parent(b, t)
        return pa == pb ? Rb * Ra : Rb * rotation(pa, pb, t) * Ra
    end
end
