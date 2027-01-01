function solenoid_round_surface(N, ID, p, d; nθ = 32)
    radius = (ID + d) / 2
    centers = [SVector{2}(radius, p * (i - 1)) for i in 1:N]

    elements = LineElement[]
    element_to_turn = Int[]

    for (i, c) in enumerate(centers)
        for k in 1:nθ
            x1 = c + SVector{2}(cos(2π * (k - 1) / nθ), sin(2π * (k - 1) / nθ)) .* (d / 2)
            x2 = c + SVector{2}(cos(2π * (k) / nθ), sin(2π * (k) / nθ)) .* (d / 2)

            push!(element_to_turn, i)
            push!(elements, LineElement(x1, x2))
        end
    end

    return (elements, element_to_turn)
end
