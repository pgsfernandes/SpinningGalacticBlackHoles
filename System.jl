#DO NOT FORGET TO INSTALL ALL THE NECESSARY JULIA LIBRARIES, BOTH THE ONES IN THE PACKAGE HighPrecisionSpinningBHs (CHECK THE FILE SpinningBlackHoles.jl) AND THOSE THAT SHOW UP IN THIS FILE, IF NOT INSTALLED YET

#THE METRIC FUNCTION W USED IN THE CODE DIFFERS FROM THE FUNCTION ω PRESENTED IN THE PAPER, BY A FACTOR OF r^2 FOR CONVENIENCE IN THE NUMERICAL METHOD. ω = W/r^2
using ChangePrecision, DoubleFloats

@changeprecision Double64 begin

#SMALL RESOLUTION TO PROVIDE AN EXAMPLE THAT RUNS QUICKLY
#DEFINE RESOLUTION IN x
global const Nx=120
#DEFINE RESOLUTION IN y
global const Ny=6

include("HighPrecisionSpinningBHs/SpinningBlackHoles.jl")
using .SpinningBlackHoles, NLsolve, DelimitedFiles, Cubature, Printf, LinearAlgebra

using QuadGK: quadgk
include("NFW.jl")

LoadSystem()

global const NFields=6
function boundary_residual!(R, idx, values, WBC, rh, spin, horizon)
    f, fx, _, _, _, g, gx, _, _, _, h, hx, _, _, _, W, Wx, _, _, _, T, Tx, _, _, _, U, Ux = values
    if horizon
        rotation = spin ? W - Wx : W - WBC
        R[idx] = fx
        R[idx+1] = gx
        R[idx+2] = hx
        R[idx+3] = rotation
        R[idx+4] = Tx
        R[idx+5] = Ux
    else
        rotation = spin ? rh*WBC*(2 + fx)^2 + Wx : W
        R[idx] = f - 1
        R[idx+1] = g - 1
        R[idx+2] = h - 1
        R[idx+3] = rotation
        R[idx+4] = T
        R[idx+5] = U
    end
    return nothing
end

#DEFINE THE FIELD EQUATIONS
function Field_Eqs!(j::Int64,f::Double64,dfdx::Double64,d2fdx2::Double64,dfdy::Double64,d2fdy2::Double64,g::Double64,dgdx::Double64,d2gdx2::Double64,dgdy::Double64,d2gdy2::Double64,h::Double64,dhdx::Double64,d2hdx2::Double64,dhdy::Double64,d2hdy2::Double64,W::Double64,dWdx::Double64,d2Wdx2::Double64,dWdy::Double64,d2Wdy2::Double64,T::Double64,dTdx::Double64,d2Tdx2::Double64,dTdy::Double64,d2Tdy2::Double64,U::Double64,dUdx::Double64,d2Udx2::Double64,dUdy::Double64,d2Udy2::Double64,haxis::Double64,siny::Double64,cosy::Double64,R::Matrix{Double64},idx::Int64,rh::Double64,x::Double64,density::Double64)
    R[idx+0] = g*h*(density - T + U)*dfdy + f*(h*(2*T - U)*dgdy + g*(T*dhdy + 2*h*(cosy/siny*T - cosy/siny*U + dTdy)))

    R[idx+1] = (-1 + x)*density*g*h*(-8*f + (-3 - 2*x + x^2)*dfdx) - (1 + x)*(-((3 - 4*x + x^2)*g*h*(T + U)*dfdx) + f*((3 - 4*x + x^2)*h*(T + U)*dgdx + g*(2*(1 + x)*h*(T + U) + (3 - 4*x + x^2)*T*dhdx)))

    R[idx+2] = 128*pi*rh^4*(-3 + x)^5*(1 + x)^2*density*f*g^2*h + 256*rh^2*(-1 + x)^4*(1 + x)*f^2*dgdx + (-3 + x)*(-1 + x)^2*g*(64*rh^2*(1 + x)^2*(dfdy^2 + (-1 + x)^2*dfdx^2) + (-3 + x)^6*(-1 + x)^2*g*siny^2*(4*W^2 + dWdy^2 + 4*(-1 + x)*W*dWdx + (-1 + x)^2*dWdx^2)) + 32*rh^2*(1 + x)*f*(4*pi*rh^2*(-3 + x)^5*(1 + x)*g^2*h*(T + U) - (-1 + x)^2*(-3 - 2*x + x^2)*(dfdy*dgdy + (-1 + x)^2*dfdx*dgdx) - 2*(-1 + x)^2*g*((-3 - 2*x + x^2)*cosy/siny*dfdy + (-3 - 2*x + x^2)*d2fdy2 + (-1 + x)^2*(2*(-1 + x)*dfdx + (-3 - 2*x + x^2)*d2fdx2)))

    R[idx+3] = 4*(-3 - 2*x + x^2)*g*siny*(dfdy*dWdy + (-1 + x)*dfdx*(2*W + (-1 + x)*dWdx)) - f*(3*(-3 - 2*x + x^2)*siny*(dgdy*dWdy + (-1 + x)*dgdx*(2*W + (-1 + x)*dWdx)) + 2*g*(2*(-7 + 6*x + 5*x^2)*siny*W + 3*(-3 - 2*x + x^2)*cosy*dWdy + siny*((-3 - 2*x + x^2)*d2Wdy2 + (-1 + x)*(8*(-2 + x^2)*dWdx + (3 - x - 3*x^2 + x^3)*d2Wdx2))))

    R[idx+4] = -8*pi*rh^2*(-3 + x)^5*(1 + x)*g^3*h*T - (-1 + x)^2*(-3 - 2*x + x^2)*f*(dgdy^2 + (-1 + x)^2*dgdx^2) + 2*(-1 + x)^2*f*g*(2*(-3 - 2*x + x^2)*cosy/siny*dgdy + (-3 - 2*x + x^2)*d2gdy2 + (-1 + x)*((7 - 6*x + 3*x^2)*dgdx + (3 - x - 3*x^2 + x^3)*d2gdx2))

    if j==2
        R[idx+5] = haxis-1
    else
        R[idx+5] = 512*rh^2*(1 + x)*f*g^2*h^2*(pi*rh^2*(-3 + x)^5*(1 + x)*g*h*(T - U) - 2*(-1 + x)^4*dfdx) - (-3 + x)*(-1 + x)^2*g^2*h^2*(-64*rh^2*(1 + x)^2*(dfdy^2 + (-1 + x)^2*dfdx^2) + 3*(-3 + x)^6*(-1 + x)^2*g*siny^2*(4*W^2 + dWdy^2 + 4*(-1 + x)*W*dWdx + (-1 + x)^2*dWdx^2)) + 64*rh^2*(-1 + x)^2*(1 + x)*f^2*(-4*g*h^2*((-3 - 2*x + x^2)*cosy/siny*dgdy + (-5 + 7*x - 3*x^2 + x^3)*dgdx) - (-3 - 2*x + x^2)*h^2*(dgdy^2 + (-1 + x)^2*dgdx^2) - 2*(-3 - 2*x + x^2)*g^2*(dhdy^2 + (-1 + x)^2*dhdx^2 - h*(d2hdy2 + (-1 + x)*(dhdx + (-1 + x)*d2hdx2))))
    end
end

# Fill the boundary rows for one column of the spectral Jacobian.
@inline function boundary_jacobian!(J, idx, column, field_index, angular, radial, radial_dx,
                                    fx, WBC, rh, spin, horizon)
    for eq in 1:NFields
        J[idx+eq-1,column] = 0
    end
    basis = radial*angular
    dx = radial_dx*angular
    if horizon
        J[idx+field_index-1,column] = field_index == 4 ? (spin ? (radial-radial_dx)*angular : basis) : dx
    else
        J[idx+field_index-1,column] = spin && field_index == 4 ? dx : basis
        if spin && field_index == 1
            J[idx+3,column] = 2*rh*WBC*dx*(2 + fx)
        end
    end
    return nothing
end

#DEFINE THE FIELD EQUATIONS
# Differentiate with respect to the local field values and derivatives once per grid point.
# Slots are value, x, xx, y, yy, and the value evaluated on the axis.
function field_partials!(i::Int64,j::Int64,f::Double64,dfdx::Double64,d2fdx2::Double64,dfdy::Double64,d2fdy2::Double64,g::Double64,dgdx::Double64,d2gdx2::Double64,dgdy::Double64,d2gdy2::Double64,h::Double64,dhdx::Double64,d2hdx2::Double64,dhdy::Double64,d2hdy2::Double64,W::Double64,dWdx::Double64,d2Wdx2::Double64,dWdy::Double64,d2Wdy2::Double64,T::Double64,dTdx::Double64,d2Tdx2::Double64,dTdy::Double64,d2Tdy2::Double64,U::Double64,dUdx::Double64,d2Udx2::Double64,dUdy::Double64,d2Udy2::Double64,siny::Double64,cosy::Double64,partials,funcidx::Int64,rh::Double64,x::Double64,density::Double64)
    if funcidx==1
        partials[1, 1, funcidx, j-1, i] = h * (2T - U) * dgdy + g * (T * dhdy + 2 * h * (((cosy / siny) * T - (cosy / siny) * U) + dTdy))
        partials[1, 4, funcidx, j-1, i] = g * h * ((density - T) + U)

        partials[2, 1, funcidx, j-1, i] = -8 * (-1 + x) * density * g * h - (1 + x) * (((3 - 4x) + x ^ 2) * h * (T + U) * dgdx + g * (2 * (1 + x) * h * (T + U) + ((3 - 4x) + x ^ 2) * T * dhdx))
        partials[2, 2, funcidx, j-1, i] = (-1 + x) * ((-3 - 2x) + x ^ 2) * density * g * h + (1 + x) * ((3 - 4x) + x ^ 2) * g * h * (T + U)

        partials[3, 1, funcidx, j-1, i] = 128 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * density * g ^ 2 * h + 512 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * f * dgdx + 32 * rh ^ 2 * (1 + x) * ((4 * pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g ^ 2 * h * (T + U) - (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * (dfdy * dgdy + (-1 + x) ^ 2 * dfdx * dgdx)) - 2 * (-1 + x) ^ 2 * g * (((((-3 - 2x) + x ^ 2) * cosy) / siny) * dfdy + ((-3 - 2x) + x ^ 2) * d2fdy2 + (-1 + x) ^ 2 * (2 * (-1 + x) * dfdx + ((-3 - 2x) + x ^ 2) * d2fdx2)))
        partials[3, 2, funcidx, j-1, i] = 128 * rh ^ 2 * (-3 + x) * (-1 + x) ^ 4 * (1 + x) ^ 2 * g * dfdx + 32 * rh ^ 2 * (1 + x) * f * (-4 * (-1 + x) ^ 5 * g - (-1 + x) ^ 4 * ((-3 - 2x) + x ^ 2) * dgdx)
        partials[3, 3, funcidx, j-1, i] = -64 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * ((-3 - 2x) + x ^ 2) * f * g
        partials[3, 4, funcidx, j-1, i] = 128 * rh ^ 2 * (-3 + x) * (-1 + x) ^ 2 * (1 + x) ^ 2 * g * dfdy + 32 * rh ^ 2 * (1 + x) * f * (((-2 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * cosy) / siny) * g - (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * dgdy)
        partials[3, 5, funcidx, j-1, i] = -(64 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * ((-3 - 2x) + x ^ 2) * f * g)

        partials[4, 1, funcidx, j-1, i] = -3 * ((-3 - 2x) + x ^ 2) * siny * (dgdy * dWdy + (-1 + x) * dgdx * (2W + (-1 + x) * dWdx)) - 2 * g * (2 * (-7 + 6x + 5 * x ^ 2) * siny * W + 3 * ((-3 - 2x) + x ^ 2) * cosy * dWdy + siny * (((-3 - 2x) + x ^ 2) * d2Wdy2 + (-1 + x) * (8 * (-2 + x ^ 2) * dWdx + (((3 - x) - 3 * x ^ 2) + x ^ 3) * d2Wdx2)))
        partials[4, 2, funcidx, j-1, i] = 4 * (-1 + x) * ((-3 - 2x) + x ^ 2) * g * siny * (2W + (-1 + x) * dWdx)
        partials[4, 4, funcidx, j-1, i] = 4 * ((-3 - 2x) + x ^ 2) * g * siny * dWdy

        partials[5, 1, funcidx, j-1, i] = -((-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * (dgdy ^ 2 + (-1 + x) ^ 2 * dgdx ^ 2)) + 2 * (-1 + x) ^ 2 * g * (((2 * ((-3 - 2x) + x ^ 2) * cosy) / siny) * dgdy + ((-3 - 2x) + x ^ 2) * d2gdy2 + (-1 + x) * (((7 - 6x) + 3 * x ^ 2) * dgdx + (((3 - x) - 3 * x ^ 2) + x ^ 3) * d2gdx2))

        if j==2
        else
            partials[6, 1, funcidx, j-1, i] = 512 * rh ^ 2 * (1 + x) * g ^ 2 * h ^ 2 * (pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g * h * (T - U) - 2 * (-1 + x) ^ 4 * dfdx) + 128 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * f * ((-4 * g * h ^ 2 * (((((-3 - 2x) + x ^ 2) * cosy) / siny) * dgdy + (((-5 + 7x) - 3 * x ^ 2) + x ^ 3) * dgdx) - ((-3 - 2x) + x ^ 2) * h ^ 2 * (dgdy ^ 2 + (-1 + x) ^ 2 * dgdx ^ 2)) - 2 * ((-3 - 2x) + x ^ 2) * g ^ 2 * ((dhdy ^ 2 + (-1 + x) ^ 2 * dhdx ^ 2) - h * (d2hdy2 + (-1 + x) * (dhdx + (-1 + x) * d2hdx2))))
            partials[6, 2, funcidx, j-1, i] = -1024 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * f * g ^ 2 * h ^ 2 + 128 * rh ^ 2 * (-3 + x) * (-1 + x) ^ 4 * (1 + x) ^ 2 * g ^ 2 * h ^ 2 * dfdx
            partials[6, 4, funcidx, j-1, i] = 128 * rh ^ 2 * (-3 + x) * (-1 + x) ^ 2 * (1 + x) ^ 2 * g ^ 2 * h ^ 2 * dfdy

        end
    elseif funcidx==2
        partials[1, 1, funcidx, j-1, i] = h * ((density - T) + U) * dfdy + f * (T * dhdy + 2 * h * (((cosy / siny) * T - (cosy / siny) * U) + dTdy))
        partials[1, 4, funcidx, j-1, i] = f * h * (2T - U)

        partials[2, 1, funcidx, j-1, i] = (-1 + x) * density * h * (-8 * f + ((-3 - 2x) + x ^ 2) * dfdx) - (1 + x) * (-(((3 - 4x) + x ^ 2) * h * (T + U) * dfdx) + f * (2 * (1 + x) * h * (T + U) + ((3 - 4x) + x ^ 2) * T * dhdx))
        partials[2, 2, funcidx, j-1, i] = -((1 + x) * ((3 - 4x) + x ^ 2) * f * h * (T + U))

        partials[3, 1, funcidx, j-1, i] = 256 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * density * f * g * h + (-3 + x) ^ 7 * (-1 + x) ^ 4 * g * siny ^ 2 * (4 * W ^ 2 + dWdy ^ 2 + 4 * (-1 + x) * W * dWdx + (-1 + x) ^ 2 * dWdx ^ 2) + (-3 + x) * (-1 + x) ^ 2 * (64 * rh ^ 2 * (1 + x) ^ 2 * (dfdy ^ 2 + (-1 + x) ^ 2 * dfdx ^ 2) + (-3 + x) ^ 6 * (-1 + x) ^ 2 * g * siny ^ 2 * (4 * W ^ 2 + dWdy ^ 2 + 4 * (-1 + x) * W * dWdx + (-1 + x) ^ 2 * dWdx ^ 2)) + 32 * rh ^ 2 * (1 + x) * f * (8 * pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g * h * (T + U) - 2 * (-1 + x) ^ 2 * (((((-3 - 2x) + x ^ 2) * cosy) / siny) * dfdy + ((-3 - 2x) + x ^ 2) * d2fdy2 + (-1 + x) ^ 2 * (2 * (-1 + x) * dfdx + ((-3 - 2x) + x ^ 2) * d2fdx2)))
        partials[3, 2, funcidx, j-1, i] = 256 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * f ^ 2 - 32 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * ((-3 - 2x) + x ^ 2) * f * dfdx
        partials[3, 4, funcidx, j-1, i] = -32 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * ((-3 - 2x) + x ^ 2) * f * dfdy

        partials[4, 1, funcidx, j-1, i] = 4 * ((-3 - 2x) + x ^ 2) * siny * (dfdy * dWdy + (-1 + x) * dfdx * (2W + (-1 + x) * dWdx)) - 2 * f * (2 * (-7 + 6x + 5 * x ^ 2) * siny * W + 3 * ((-3 - 2x) + x ^ 2) * cosy * dWdy + siny * (((-3 - 2x) + x ^ 2) * d2Wdy2 + (-1 + x) * (8 * (-2 + x ^ 2) * dWdx + (((3 - x) - 3 * x ^ 2) + x ^ 3) * d2Wdx2)))
        partials[4, 2, funcidx, j-1, i] = -(3 * (-1 + x) * ((-3 - 2x) + x ^ 2) * f * siny * (2W + (-1 + x) * dWdx))
        partials[4, 4, funcidx, j-1, i] = -3 * ((-3 - 2x) + x ^ 2) * f * siny * dWdy

        partials[5, 1, funcidx, j-1, i] = -24 * pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g ^ 2 * h * T + 2 * (-1 + x) ^ 2 * f * (((2 * ((-3 - 2x) + x ^ 2) * cosy) / siny) * dgdy + ((-3 - 2x) + x ^ 2) * d2gdy2 + (-1 + x) * (((7 - 6x) + 3 * x ^ 2) * dgdx + (((3 - x) - 3 * x ^ 2) + x ^ 3) * d2gdx2))
        partials[5, 2, funcidx, j-1, i] = 2 * (-1 + x) ^ 3 * ((7 - 6x) + 3 * x ^ 2) * f * g - 2 * (-1 + x) ^ 4 * ((-3 - 2x) + x ^ 2) * f * dgdx
        partials[5, 3, funcidx, j-1, i] = 2 * (-1 + x) ^ 3 * (((3 - x) - 3 * x ^ 2) + x ^ 3) * f * g
        partials[5, 4, funcidx, j-1, i] = ((4 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * cosy) / siny) * f * g - 2 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * f * dgdy
        partials[5, 5, funcidx, j-1, i] = 2 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * f * g

        if j==2
        else
            partials[6, 1, funcidx, j-1, i] = (((512 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 2 * h ^ 3 * (T - U) + 1024 * rh ^ 2 * (1 + x) * f * g * h ^ 2 * (pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g * h * (T - U) - 2 * (-1 + x) ^ 4 * dfdx)) - 3 * (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 2 * h ^ 2 * siny ^ 2 * (4 * W ^ 2 + dWdy ^ 2 + 4 * (-1 + x) * W * dWdx + (-1 + x) ^ 2 * dWdx ^ 2)) - 2 * (-3 + x) * (-1 + x) ^ 2 * g * h ^ 2 * (-64 * rh ^ 2 * (1 + x) ^ 2 * (dfdy ^ 2 + (-1 + x) ^ 2 * dfdx ^ 2) + 3 * (-3 + x) ^ 6 * (-1 + x) ^ 2 * g * siny ^ 2 * (4 * W ^ 2 + dWdy ^ 2 + 4 * (-1 + x) * W * dWdx + (-1 + x) ^ 2 * dWdx ^ 2))) + 64 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * f ^ 2 * (-4 * h ^ 2 * (((((-3 - 2x) + x ^ 2) * cosy) / siny) * dgdy + (((-5 + 7x) - 3 * x ^ 2) + x ^ 3) * dgdx) - 4 * ((-3 - 2x) + x ^ 2) * g * ((dhdy ^ 2 + (-1 + x) ^ 2 * dhdx ^ 2) - h * (d2hdy2 + (-1 + x) * (dhdx + (-1 + x) * d2hdx2))))
            partials[6, 2, funcidx, j-1, i] = 64 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * f ^ 2 * (-4 * (((-5 + 7x) - 3 * x ^ 2) + x ^ 3) * g * h ^ 2 - 2 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * h ^ 2 * dgdx)
            partials[6, 4, funcidx, j-1, i] = 64 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * f ^ 2 * (((-4 * ((-3 - 2x) + x ^ 2) * cosy) / siny) * g * h ^ 2 - 2 * ((-3 - 2x) + x ^ 2) * h ^ 2 * dgdy)

        end
    elseif funcidx==3
        partials[1, 1, funcidx, j-1, i] = g * ((density - T) + U) * dfdy + f * ((2T - U) * dgdy + 2 * g * (((cosy / siny) * T - (cosy / siny) * U) + dTdy))
        partials[1, 4, funcidx, j-1, i] = f * g * T

        partials[2, 1, funcidx, j-1, i] = (-1 + x) * density * g * (-8 * f + ((-3 - 2x) + x ^ 2) * dfdx) - (1 + x) * (-(((3 - 4x) + x ^ 2) * g * (T + U) * dfdx) + f * (2 * (1 + x) * g * (T + U) + ((3 - 4x) + x ^ 2) * (T + U) * dgdx))
        partials[2, 2, funcidx, j-1, i] = -((1 + x) * ((3 - 4x) + x ^ 2) * f * g * T)

        partials[3, 1, funcidx, j-1, i] = 128 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * density * f * g ^ 2 + 128 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 2 * (T + U)


        partials[5, 1, funcidx, j-1, i] = -8 * pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g ^ 3 * T

        if j==2
            partials[6, 6, funcidx, j-1, i] = 1
        else
            partials[6, 1, funcidx, j-1, i] = ((512 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 3 * h ^ 2 * (T - U) + 1024 * rh ^ 2 * (1 + x) * f * g ^ 2 * h * (pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g * h * (T - U) - 2 * (-1 + x) ^ 4 * dfdx)) - 2 * (-3 + x) * (-1 + x) ^ 2 * g ^ 2 * h * (-64 * rh ^ 2 * (1 + x) ^ 2 * (dfdy ^ 2 + (-1 + x) ^ 2 * dfdx ^ 2) + 3 * (-3 + x) ^ 6 * (-1 + x) ^ 2 * g * siny ^ 2 * (4 * W ^ 2 + dWdy ^ 2 + 4 * (-1 + x) * W * dWdx + (-1 + x) ^ 2 * dWdx ^ 2))) + 64 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * f ^ 2 * ((-8 * g * h * (((((-3 - 2x) + x ^ 2) * cosy) / siny) * dgdy + (((-5 + 7x) - 3 * x ^ 2) + x ^ 3) * dgdx) - 2 * ((-3 - 2x) + x ^ 2) * h * (dgdy ^ 2 + (-1 + x) ^ 2 * dgdx ^ 2)) + 2 * ((-3 - 2x) + x ^ 2) * g ^ 2 * (d2hdy2 + (-1 + x) * (dhdx + (-1 + x) * d2hdx2)))
            partials[6, 2, funcidx, j-1, i] = -(128 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * ((-3 - 2x) + x ^ 2) * f ^ 2 * g ^ 2 * (-((-1 + x) * h) + 2 * (-1 + x) ^ 2 * dhdx))
            partials[6, 3, funcidx, j-1, i] = 128 * rh ^ 2 * (-1 + x) ^ 4 * (1 + x) * ((-3 - 2x) + x ^ 2) * f ^ 2 * g ^ 2 * h
            partials[6, 4, funcidx, j-1, i] = -(256 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * ((-3 - 2x) + x ^ 2) * f ^ 2 * g ^ 2 * dhdy)
            partials[6, 5, funcidx, j-1, i] = 128 * rh ^ 2 * (-1 + x) ^ 2 * (1 + x) * ((-3 - 2x) + x ^ 2) * f ^ 2 * g ^ 2 * h

        end
    elseif funcidx==4


        partials[3, 1, funcidx, j-1, i] = (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 2 * siny ^ 2 * (8W + 4 * (-1 + x) * dWdx)
        partials[3, 2, funcidx, j-1, i] = (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 2 * siny ^ 2 * (4 * (-1 + x) * W + 2 * (-1 + x) ^ 2 * dWdx)
        partials[3, 4, funcidx, j-1, i] = 2 * (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 2 * siny ^ 2 * dWdy

        partials[4, 1, funcidx, j-1, i] = 8 * (-1 + x) * ((-3 - 2x) + x ^ 2) * g * siny * dfdx - f * (4 * (-7 + 6x + 5 * x ^ 2) * g * siny + 6 * (-1 + x) * ((-3 - 2x) + x ^ 2) * siny * dgdx)
        partials[4, 2, funcidx, j-1, i] = 4 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * g * siny * dfdx - f * (16 * (-1 + x) * (-2 + x ^ 2) * g * siny + 3 * (-1 + x) ^ 2 * ((-3 - 2x) + x ^ 2) * siny * dgdx)
        partials[4, 3, funcidx, j-1, i] = -2 * (-1 + x) * (((3 - x) - 3 * x ^ 2) + x ^ 3) * f * g * siny
        partials[4, 4, funcidx, j-1, i] = 4 * ((-3 - 2x) + x ^ 2) * g * siny * dfdy - f * (6 * ((-3 - 2x) + x ^ 2) * cosy * g + 3 * ((-3 - 2x) + x ^ 2) * siny * dgdy)
        partials[4, 5, funcidx, j-1, i] = -(2 * ((-3 - 2x) + x ^ 2) * f * g * siny)


        if j==2
        else
            partials[6, 1, funcidx, j-1, i] = -(3 * (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 3 * h ^ 2 * siny ^ 2 * (8W + 4 * (-1 + x) * dWdx))
            partials[6, 2, funcidx, j-1, i] = -(3 * (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 3 * h ^ 2 * siny ^ 2 * (4 * (-1 + x) * W + 2 * (-1 + x) ^ 2 * dWdx))
            partials[6, 4, funcidx, j-1, i] = -6 * (-3 + x) ^ 7 * (-1 + x) ^ 4 * g ^ 3 * h ^ 2 * siny ^ 2 * dWdy

        end
    elseif funcidx==5
        partials[1, 1, funcidx, j-1, i] = -(g * h * dfdy) + f * (2 * h * dgdy + g * (((2cosy) / siny) * h + dhdy))
        partials[1, 4, funcidx, j-1, i] = 2 * f * g * h

        partials[2, 1, funcidx, j-1, i] = -((1 + x) * (-(((3 - 4x) + x ^ 2) * g * h * dfdx) + f * (((3 - 4x) + x ^ 2) * h * dgdx + g * (2 * (1 + x) * h + ((3 - 4x) + x ^ 2) * dhdx))))

        partials[3, 1, funcidx, j-1, i] = 128 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 2 * h


        partials[5, 1, funcidx, j-1, i] = -8 * pi * rh ^ 2 * (-3 + x) ^ 5 * (1 + x) * g ^ 3 * h

        if j==2
        else
            partials[6, 1, funcidx, j-1, i] = 512 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 3 * h ^ 3

        end
    elseif funcidx==6
        partials[1, 1, funcidx, j-1, i] = g * h * dfdy + f * (((-2cosy) / siny) * g * h - h * dgdy)

        partials[2, 1, funcidx, j-1, i] = -((1 + x) * (-(((3 - 4x) + x ^ 2) * g * h * dfdx) + f * (2 * (1 + x) * g * h + ((3 - 4x) + x ^ 2) * h * dgdx)))

        partials[3, 1, funcidx, j-1, i] = 128 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 2 * h



        if j==2
        else
            partials[6, 1, funcidx, j-1, i] = -512 * pi * rh ^ 4 * (-3 + x) ^ 5 * (1 + x) ^ 2 * f * g ^ 3 * h ^ 3

        end
    end
end

struct CollocationWorkspace
    angular::Array{Double64,3}
    values::Array{Double64,3}
    partials::Array{Double64,5}
    haxis::Vector{Double64}
    density::Vector{Double64}
    siny::Vector{Double64}
    cosy::Vector{Double64}
end

function CollocationWorkspace(rh, Mh, a0, y=Y; profile::Symbol=:hernquist, tau::Real=10)
    density_profile = if profile === :hernquist
        x -> e(x, y[1], rh, Mh, a0)
    elseif profile === :nfw
        nfw_density(rh, a0, Mh, Double64(tau))
    else
        throw(ArgumentError("profile must be :hernquist or :nfw"))
    end
    density = zeros(Double64, Nx)
    for i in 2:Nx-1
        # The density profile is independent of angle and the Newton iterate.
        density[i] = density_profile(X[i])
    end
    angles = y[2:Ny+1]
    return CollocationWorkspace(
        zeros(Double64, Nx, Ny, 3),
        zeros(Double64, 5*NFields, Ny, Nx),
        zeros(Double64, NFields, 6, NFields, Ny, Nx),
        zeros(Double64, Nx), density, sin.(angles), cos.(angles),
    )
end

function evaluate_fields!(work, a, fields)
    # Contract the angular and radial bases separately.
    for (field_index, field) in enumerate(fields)
        type = field.type
        1 <= type <= size(My,4) || throw(ArgumentError("invalid angular basis type"))
        offset = (field_index - 1)*Nx
        copyto!(field.a, view(a, offset+1:offset+Nx, :))
        @inbounds for dy in 1:3, j in 1:Ny, m in 1:Nx
            value = zero(Double64)
            for n in 1:Ny
                value += field.a[m,n]*My[dy,n,j+1,type]
            end
            work.angular[m,j,dy] = value
        end
        @inbounds for i in 1:Nx, j in 1:Ny
            for (slot, dx, dy) in ((1,1,1), (2,2,1), (3,3,1), (4,1,2), (5,1,3))
                value = zero(Double64)
                for m in 1:Nx
                    value += work.angular[m,j,dy]*Mx[dx,m,i]
                end
                work.values[5*(field_index-1)+slot,j,i] = value
            end
        end
    end
    for i in 1:Nx
        work.haxis[i] = fields[3](i,1)
    end
    return nothing
end

@inline function point_values(work, i, j)
    return @inbounds ntuple(k -> work.values[k,j,i], Val(5*NFields))
end

function assemble_column!(J, v, fields, work, WBC, rh, spin)
    n, radial_index = divrem(v-1, NFields*Nx)
    field_index, m = divrem(radial_index, Nx)
    n += 1
    m += 1
    field_index += 1
    type = fields[field_index].type

    @inbounds for i in 1:Nx, j in 1:Ny
        idx = NFields*((i-1)*Ny+j-1)+1
        radial = Mx[1,m,i]
        angular = My[1,n,j+1,type]
        if i == 1 || i == Nx
            boundary_jacobian!(J,idx,v,field_index,angular,radial,Mx[2,m,i],
                               work.values[2,j,i],WBC,rh,spin,i==1)
        else
            value = radial*angular
            dx = Mx[2,m,i]*angular
            dxx = Mx[3,m,i]*angular
            dy = radial*My[2,n,j+1,type]
            dyy = radial*My[3,n,j+1,type]
            axis = radial*My[1,n,1,1]
            P = work.partials
            for eq in 1:NFields
                J[idx+eq-1,v] = P[eq,1,field_index,j,i]*value +
                               P[eq,2,field_index,j,i]*dx +
                               P[eq,3,field_index,j,i]*dxx +
                               P[eq,4,field_index,j,i]*dy +
                               P[eq,5,field_index,j,i]*dyy +
                               P[eq,6,field_index,j,i]*axis
            end
        end
    end
    return nothing
end

function residual_jac!(R::Union{Nothing,Matrix{Double64}}, J::Union{Nothing,Matrix{Double64}},
                       a::Matrix{Double64}, f::Field,g::Field,h::Field,W::Field,T::Field,U::Field,
                       WBC::Double64,rh::Double64,Mh::Double64,a0::Double64,spin::Bool,
                       x::Vector{Double64}=X,y::Vector{Double64}=Y; profile::Symbol=:hernquist, tau::Real=10)
    dims = (NFields*Nx, Ny)
    size(a) == dims || throw(DimensionMismatch("unexpected coefficient matrix size"))
    R === nothing || size(R) == dims || throw(DimensionMismatch("unexpected residual matrix size"))
    J === nothing || size(J) == (length(a), length(a)) ||
        throw(DimensionMismatch("unexpected Jacobian matrix size"))
    fields = (f,g,h,W,T,U)
    for field in fields
        field.a = Matrix{Double64}(undef,Nx,Ny)
    end
    work = CollocationWorkspace(rh,Mh,a0,y; profile,tau)
    return residual_jac!(R,J,a,fields,WBC,rh,spin,work)
end

function residual_jac!(R, J, a, fields, WBC, rh, spin, work)
    evaluate_fields!(work,a,fields)
    if R !== nothing
        for i in 1:Nx, j in 1:Ny
            idx = NFields*((i-1)*Ny+j-1)+1
            values = point_values(work,i,j)
            if i == 1 || i == Nx
                boundary_residual!(R,idx,values,WBC,rh,spin,i==1)
            else
                Field_Eqs!(j+1,values...,work.haxis[i],work.siny[j],work.cosy[j],
                           R,idx,rh,X[i],work.density[i])
            end
        end
    end
    if J !== nothing
        for i in 2:Nx-1, j in 1:Ny
            values = point_values(work,i,j)
            for field_index in 1:NFields
                field_partials!(i,j+1,values...,work.siny[j],work.cosy[j],
                                work.partials,field_index,rh,X[i],work.density[i])
            end
        end
        Threads.@threads for v in axes(J,2)
            assemble_column!(J,v,fields,work,WBC,rh,spin)
        end
    end
    return nothing
end

#SOLVE THE NON-LINEAR SYSTEM TO OBTAIN THE SOLUTIONS
function solve_system(f::Field,g::Field,h::Field,W::Field,T::Field,U::Field,tol::Double64,WBC::Double64,rh::Double64,Mh::Double64,a0::Double64,spin::Bool=false,show_trace::Bool=true,iterations::Int64=30,method = :newton; mixed_precision::Bool=true, profile::Symbol=:hernquist, tau::Real=10)
    fields = (f,g,h,W,T,U)
    all(field -> size(field.a) == (Nx, Ny), fields) ||
        throw(DimensionMismatch("unexpected field coefficient size"))
    work = CollocationWorkspace(rh,Mh,a0; profile,tau)
    equations = only_fj!((R,J,a)->residual_jac!(R,J,a,fields,WBC,rh,spin,work))
    initial = vcat(f.a,g.a,h.a,W.a,T.a,U.a)
    # Keep each field's callback storage independent of its input coefficients.
    for field in fields
        field.a = copy(field.a)
    end
    if method === :newton && mixed_precision
        linear_work = NewtonLinearWorkspace(length(initial))
        return nlsolve(equations, initial; ftol=0.0, xtol=tol, show_trace, iterations, method,
                       linsolve=(x,A,b)->refined_linsolve!(x,A,b,linear_work))
    end
    return nlsolve(equations, initial; ftol=0.0, xtol=tol, show_trace, iterations, method)
end
nothing
end

struct NewtonLinearWorkspace
    factors::Matrix{Float64}
    row_max::Vector{Float64}
    correction::Vector{Float64}
    residual::Vector{Double64}
end

function NewtonLinearWorkspace(n::Int)
    return NewtonLinearWorkspace(Matrix{Float64}(undef,n,n), zeros(n),
                                 zeros(n), zeros(Double64,n))
end

function refined_linsolve!(x, A, b, work)
    # Factor in Float64, but solve the original Double64 system by iterative
    # refinement. Keep the Double64 LU fallback for poorly conditioned steps.
    factors, row_max, correction, residual = work.factors, work.row_max, work.correction, work.residual
    fill!(row_max, 0)
    @inbounds for j in axes(A,2), i in axes(A,1)
        value = Float64(A[i,j])
        factors[i,j] = value
        row_max[i] = max(row_max[i], abs(value))
    end
    if any(v -> !isfinite(v) || v == 0, row_max)
        return copyto!(x, A\b)
    end
    @inbounds for j in axes(A,2), i in axes(A,1)
        factors[i,j] /= row_max[i]
    end
    factorization = lu!(factors; check=false)
    if !issuccess(factorization)
        return copyto!(x, A\b)
    end

    correction .= b ./ row_max
    rhs_norm = norm(correction, Inf)
    step = vec(x)
    fill!(step, 0)
    if iszero(rhs_norm)
        return all(iszero, b) ? x : copyto!(x, A\b)
    end
    if !isfinite(rhs_norm)
        return copyto!(x, A\b)
    end
    threshold = 1e-27 * rhs_norm
    previous = rhs_norm
    for _ in 1:8
        ldiv!(factorization, correction)
        step .+= correction
        # Independent row blocks keep the Jacobian reads contiguous.
        Threads.@threads for start in 1:64:length(residual)
            rows = start:min(start+63,length(residual))
            @inbounds for i in rows
                residual[i] = b[i]
            end
            @inbounds for j in axes(A,2)
                update = step[j]
                for i in rows
                    residual[i] -= A[i,j]*update
                end
            end
        end
        correction .= residual ./ row_max
        error = norm(correction, Inf)
        if error <= threshold && isfinite(error)
            return x
        end
        if !(error < previous)
            break
        end
        previous = error
    end
    return copyto!(x, A\b)
end
nothing