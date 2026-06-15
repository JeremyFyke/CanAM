!> This module contains calculations for water vapour
!> such as water vapour saturation pressure, conversions 
!> from dry mixing ratios to specific 
!!
!! @author Carsten Abraham
!
!


module water_vapour
    use phys_consts, only : tfrez   ! Temperature of freezing point 
    
    implicit none 

    private 

    public :: es, esw, esi
   
    !
    !* ADDED CONSTANTS FOR KNUT'S NEW SATURATION VAPOUR PRESSURE FORMULATION.
    !
    real, parameter :: rw1 = 53.67957
    real, parameter :: rw2 = - 6743.769
    real, parameter :: rw3 = - 4.8451
    real, parameter :: ri1 = 23.33086
    real, parameter :: ri2 = - 6111.72784
    real, parameter :: ri3 = 0.15215

    contains 

    pure elemental function es(temp) result(e_sat)
        !* This function calculates the saturation vapour pressure 
        !* over a water and ice mixture 

        implicit none 
        !* Input field
        real, intent(in) :: temp
        !* Output Field
        real :: e_sat
        !* internal work arrays 
        real :: ratio_liquid_phase ! Approximation of liquid phase ratio
        
        ! Ratio of water phase to ice phase 
        ratio_liquid_phase = merge(1.0, 0.0059 + 0.9941 * exp(-0.003102 * (tfrez-temp)**2), &
                 temp >= tfrez)
        ! Saturation water vapour over ice liquid mixture 
        e_sat = ratio_liquid_phase * esw(temp) + &
                (1. - ratio_liquid_phase) * esi(temp)
    end function es


    pure elemental function esw(temp) result(e_sat)
        !* This function calculates the saturation vapour pressure over water
    
        implicit none 
        !* Input fields
        real, intent(in) :: temp ! Temperature (K)
        !* output variable
        real :: e_sat  ! Saturation water vapour pressure 

        e_sat = sat_wat_pres_kernel(temp, rw1, rw2, rw3)
    end function esw

    pure elemental function esi(temp) result(e_sat)
        !* This function calculates the saturation vapour pressure over ice
        
        implicit none 
        !* input variable 
        real, intent(in) :: temp    ! Temperature (K)
        !* output variable
        real :: e_sat  ! Saturation water vapour pressure 
        e_sat = sat_wat_pres_kernel(temp, ri1, ri2, ri3)
    end function esi

    pure elemental function sat_wat_pres_kernel(temp, a1, a2, a3) result(e_sat)
        !* Kernel function for the saturation water vapour pressure calculation over the 
        !  different phases

        implicit none 
        !* Input variables 
        real, intent(in) :: temp         ! Temperature (K)
        real, intent(in) :: a1, a2, a3   ! coefficients for approximation function 
        !* Output variables 
        real :: e_sat   ! Saturation water vapour pressure 
        !* internal arrays 
        real :: inv_temp    ! Inverse of temperature 
        real :: log_temp    ! Logarithm of temperature

        inv_temp = 1.0 / temp
        log_temp = log(temp)
       
        e_sat = exp(a1 + a2 * inv_temp) * exp(a3 * log_temp)
    end function sat_wat_pres_kernel

end module water_vapour