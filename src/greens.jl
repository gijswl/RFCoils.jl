"""
    green_axisymmetric(r1, z1, r2, z2)

Axisymmetric Green's function for Aφ, defined by
    Lφ Gφ = δ(r-r')δ(z-z')
and
    Aφ = -μ0 ∫ Gφ Jφ dr' dz'.
"""
function green_axisymmetric(r1, z1, r2, z2)
    m = 4(r1 * r2) / ((r1 + r2)^2 + (z1 - z2)^2)
    m >= 1 && return -Inf
    m == 0 && return 0.0
    
    Fm = (2 - m) * ellipk(m) - 2 * ellipe(m)
    return -sqrt(r2 / r1) * Fm / (2π * sqrt(m)) 
end