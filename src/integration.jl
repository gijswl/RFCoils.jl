abstract type IntegrationStrategy end

struct SingularIntegration <: IntegrationStrategy
    rtol::Float64
end

struct NearIntegration <: IntegrationStrategy
    rtol::Float64
end

struct RegularIntegration <: IntegrationStrategy
    rtol::Float64
end

@kwdef struct IntegrationRules
    rtol_singular = 1e-3
    rtol_near = 1e-3
    rtol_regular = 1e-3
    regular_threshold = 2.0
end

function integration_strategy(target, source, rules)
    if (same_support(target, source))
        return SingularIntegration(rules.rtol_singular)
    end

    d = distance(target, source)
    h = max(diameter(target), diameter(source))

    if d / h > rules.regular_threshold
        return RegularIntegration(rules.rtol_regular)
    else
        return NearIntegration(rules.rtol_near)
    end
end

function laplace_kernel(xt, xs)
    r1, z1 = xt
    r2, z2 = xs

    return -2π * r1 * green_axisymmetric(r1, z1, r2, z2)
end

function integrate(target::AbstractElement, source::AbstractElement, strategy::Union{NearIntegration,RegularIntegration})
    function integrand(x)
        s, t = x
        iszero(s) && return 0.0

        x1 = parameterize(target, s)
        x2 = parameterize(source, s * t)
        x3 = parameterize(target, s * t)
        x4 = parameterize(source, s)

        return s * measure(target) * measure(source) * (laplace_kernel(x1, x2) + laplace_kernel(x3, x4))
    end

    value, _ = hcubature(integrand, [0.0, 0.0], [1.0, 1.0]; rtol = strategy.rtol)
    return value
end

function integrate(target::AbstractElement, source::AbstractElement, strategy::SingularIntegration)
    same_support(target, source) || throw(ArgumentError("Singular integration requires identical supports."))

    e = target
    ℓ = measure(e)

    function integrand(x)
        u, w = x
        iszero(w) && return 0.0

        t1 = u
        t2 = u * (1 - w^2)

        x1 = parameterize(e, t1)
        x2 = parameterize(e, t2)

        return 4ℓ^2 * u * w * laplace_kernel(x1, x2)
    end

    value, _ = hcubature(integrand, [0.0, 0.0], [1.0, 1.0]; strategy.rtol)
    return value
end
