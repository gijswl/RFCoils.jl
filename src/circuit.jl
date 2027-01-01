struct Circuit
    elements
    turn_ids
    L
    C
    ρ
end

function Circuit(elements, turn_ids, ρ; rules = IntegrationRules())
    @assert length(elements) == length(turn_ids)

    M = length(elements)
    N = maximum(turn_ids)

    L = assemble_inductance(elements, rules)

    C = zeros(M, N)
    for (el, turn) in enumerate(turn_ids)
        C[el, turn] = 1.0
    end

    return Circuit(elements, turn_ids, L, C, ρ)
end

function get_L(circuit::Circuit)
    return circuit.L
end

function get_C(circuit::Circuit)
    return circuit.C
end

function get_R(circuit::Circuit, ω::Real)
    return assemble_resistance(circuit.elements, ω, circuit.ρ)
end

function solve(circuit::Circuit, ω::Real, current::Vector)
    Z = im * ω * get_L(circuit) + get_R(circuit, ω)
    C = get_C(circuit)
    M, N = size(C)

    A = mortar((Z, C), (-transpose(C), zeros(N, N)))
    b = zeros(N + M)
    b[(M+1):end] = current

    u = A \ b
    i = u[1:M]
    v = u[M+1:end]
    return (; i, v)
end