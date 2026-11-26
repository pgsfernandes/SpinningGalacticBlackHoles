# Smoothly truncated NFW profile in quasi-isotropic coordinates (Sec. II B).
function nfw_density(rh, rs, input_mass, tau)
    isfinite(rh) && rh > 0 || throw(ArgumentError("rh must be finite and positive"))
    isfinite(rs) && rs > 0 || throw(ArgumentError("the NFW scale radius must be finite and positive"))
    isfinite(input_mass) && input_mass >= 0 || throw(ArgumentError("the NFW input mass must be finite and nonnegative"))
    isfinite(tau) && tau > 0 || throw(ArgumentError("tau must be finite and positive"))
    iszero(input_mass) && return x -> zero(rh)

    # t = r/(r + rs). With v = 1-t, the dimensionless source q/ρs is
    # v^5/t times this kernel. For the reference density set N₊=N₋=1.
    function kernel(t, v, nplus, nminus)
        radius = t*nplus^2
        return nplus*nminus^2 / ((v + radius)^2 * (v^2 + (radius/tau)^2))
    end

    lo, hi = zero(rh), one(rh)
    rtol = Double64("1e-24")
    reference_mass, _ = quadgk(t -> t*(1-t)*kernel(t,1-t,hi,hi), lo, hi; rtol)
    rho_s = input_mass / (4*pi*rs^3*reference_mass)

    horizon = rh/(rh + rs)
    h = rh/rs
    function source_kernel(t)
        v = 1-t
        inverse_r = h*v/t
        return kernel(t,v,1+inverse_r,1-inverse_r)
    end
    mass_integrand(t) = t*(1-t)*source_kernel(t)
    potential_integrand(t) = (1-t)^2*source_kernel(t)
    horizon_potential, _ = quadgk(potential_integrand, horizon, hi; rtol)
    strength = 2*pi*rho_s*rs^2

    return function (x)
        (x == -1 || x == 1) && return zero(rh)
        inverse_r = (1-x)/2  # rh/r
        d = rs*(1-x)
        v = d/(2*rh + d)
        t = 2*rh/(2*rh + d)
        enclosed_mass, _ = quadgk(mass_integrand, horizon, t; rtol)
        outer_potential, _ = quadgk(potential_integrand, t, hi; rtol)

        # The Green-function solution of (r² b′)′ = -2πr²q with b(∞)=1.
        # The 1/r homogeneous term enforces b′(rh) = -b(rh)/(2rh).
        b = 1 + inverse_r*(1 + strength*horizon_potential) +
            strength*(v/t*enclosed_mass + outer_potential)
        q = rho_s*v^5/t*kernel(t,v,1+inverse_r,1-inverse_r)
        return q/b^5
    end
end
