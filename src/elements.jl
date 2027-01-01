"""
    AbstractElement{dim, T}

Abstract element of spatial dimension `dim` and coordinate type `T`.
"""
abstract type AbstractElement{dim, T} end

"""
    measure(e::AbstractElement)

Returns the measure of element `e`.
"""
function measure(e::AbstractElement) end

"""
    diameter(e::AbstractElement)

Returns the diameter of the circle bounding element `e`.
"""
function diameter(e::AbstractElement) end

"""
    same_support(a::AbstractElement, b::AbstractElement)

Returns `true` if elements `a` and `b` share the same support
"""
function same_support(a::AbstractElement, b::AbstractElement) end

"""
    distance(a::AbstractElement, b::AbstractElement)

Returns the distance between the elements `a` and `b`.
"""
function distance(a::AbstractElement, b::AbstractElement) end

"""
    parameterize(e::AbstractElement, t)

Parameterize the element `e` using parameter `t`.
"""
function parameterize(e::AbstractElement, t) end


"""
    LineElement{T}

A one-dimensional line element.
"""
struct LineElement{T} <: AbstractElement{1, T}
    x1::T
    x2::T
end

measure(e::LineElement) = norm(e.x2 - e.x1)
diameter(e::LineElement) = measure(e)
same_support(a::LineElement, b::LineElement) = (a.x1 == b.x1 && a.x2 == b.x2)

function distance(a::LineElement, b::LineElement)
    r = a.x1 - b.x1
    u = a.x2 - a.x1
    v = b.x2 - b.x1

    ru = dot(r, u)
    rv = dot(r, v)
    uu = dot(u, u)
    uv = dot(u, v)
    vv = dot(v, v)

    det = uu * vv - uv * uv

    if (det <= 1e-6 * uu * vv)
        s = clamp(ru / uu, 0, 1)
        t = 0
    else
        s = clamp((ru * vv - rv * uv) / det, 0, 1)
        t = clamp((ru * uv - rv * uu) / det, 0, 1)
    end

    S = clamp((t * uv + ru) / uu, 0, 1)
    T = clamp((s * uv - rv) / vv, 0, 1)

    return norm(r + S * u - T * v)
end

function parameterize(e::LineElement, t)
    dx = e.x2 - e.x1
    return e.x1 + dx * t
end
