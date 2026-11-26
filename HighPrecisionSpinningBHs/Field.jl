@changeprecision Double64 begin
mutable struct Field
    a::Matrix{Double64} #spectral coefficients
    type::Int8 #type for the angular expansion: 1 for even cosine, 2 for odd cosine, 3 for even sine, 4 for odd sine
    Field() = new(zeros(Nx,Ny),1)
end

function (F::Field)(x::Double64,y::Double64, Nx::Integer=Nx, Ny::Integer=Ny; dx::Integer=0,dy::Integer=0)
    s = zero(Double64)
    type = F.type
    a = F.a
    aux = type==3 ? 1 : 0

    angular = [dTrig(kk-1+aux,y,dy,type) for kk in 1:Ny]

    # Differentiate the Chebyshev recurrence alongside the basis itself.
    # Start at T₀=1 and T₋₁=T₁=x.
    previous, current = x, one(Double64)
    previous_dx, current_dx = one(Double64), zero(Double64)
    previous_dxx = current_dxx = zero(Double64)
    twice_x = 2*x
    for jj in 1:Nx
        radial = dx == 1 ? current_dx : dx == 2 ? current_dxx : current
        for kk in 1:Ny
            s += a[jj,kk]*radial*angular[kk]
        end
        previous_dxx, current_dxx = current_dxx, 4*current_dx + twice_x*current_dxx - previous_dxx
        previous_dx, current_dx = current_dx, 2*current + twice_x*current_dx - previous_dx
        previous, current = current, twice_x*current - previous
    end
    return s
end

function (F::Field)(j::Integer,k::Integer,Mx::Array{Double64, 3}=Mx,My::Array{Double64, 4}=My, Nx::Integer=Nx, Ny::Integer=Ny; dx::Integer=0,dy::Integer=0)
    s::Double64=0.0
    for jj in 1:Nx
        for kk in 1:Ny
            s+=(F.a)[jj,kk] * Mx[dx+1,jj,j] * My[dy+1,kk,k,F.type]
        end
    end
    return s
end
end