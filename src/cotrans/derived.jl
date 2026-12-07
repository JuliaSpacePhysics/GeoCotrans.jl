# Frames defined by `parent_frame(f)` and `rotation_from_parent(f, t)`
_depth(::Frame) = 0
_depth(f::AbstractReferenceFrame) = _depth(parent_frame(f)) + 1

# widen narrower eltypes (e.g. Float32) so short-circuited branches match Float64 frame/identity rotations
_rot(R) = convert(SMatrix{3, 3, promote_type(eltype(R), Float64)}, R)

function rotation(a::AbstractReferenceFrame, b::AbstractReferenceFrame, t)
    a == b && return one(SMatrix{3, 3, Float64})
    da, db = _depth(a), _depth(b)
    if da > db
        pa, Ra = parent_frame(a), transpose(rotation_from_parent(a, t))
        return pa == b ? _rot(Ra) : rotation(pa, b, t) * Ra
    elseif db > da
        pb, Rb = parent_frame(b), rotation_from_parent(b, t)
        return a == pb ? _rot(Rb) : Rb * rotation(a, pb, t)
    else
        da == 0 && throw(MethodError(rotation, (a, b, t)))
        pa, pb = parent_frame(a), parent_frame(b)
        Ra, Rb = transpose(rotation_from_parent(a, t)), rotation_from_parent(b, t)
        return pa == pb ? _rot(Rb * Ra) : Rb * rotation(pa, pb, t) * Ra
    end
end
