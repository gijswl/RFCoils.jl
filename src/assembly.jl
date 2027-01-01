function impedance(ω, ρ; μ = μ0)
    return (1 + 1im) * √(ρ * μ * ω / 2)
end

function assemble_resistance(elements::Vector{<:AbstractElement}, ω, ρ; μ = μ0)
    M = length(elements)
    R = zeros(ComplexF64, M)

    Z = impedance(ω, ρ; μ)

    for (i, element) in enumerate(elements)
        rmean = (element.x1[1] + element.x2[1]) / 2
        R[i] = 2π * rmean * Z / measure(element)
    end

    return Diagonal(R)
end

function assemble_inductance(elements::Vector{<:AbstractElement}, rules::IntegrationRules; μ = μ0)
    M = length(elements)
    L = zeros(ComplexF64, M, M)

    for (i, target) in enumerate(elements)
        for (j, source) in enumerate(elements)
            strategy = integration_strategy(target, source, rules)
            L[i, j] += μ * integrate(target, source, strategy) / (measure(target) * measure(source))
        end
    end

    return L
end