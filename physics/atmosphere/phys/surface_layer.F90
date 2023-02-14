!> module: surface_layer.F90
!> The module contains functions and subroutines to 
!> calculate atmospheric boundary layer state in the
!> surface layer (constant flux layer)
!!
!! @author Carsten Abraham
!

module surface_layer

    use phys_consts, only : pi

    implicit none


    public :: stability_function_momentum
    public :: stability_function_heat

    contains


    function stability_function_momentum(zeta,stability_func_approx)
        ! This function calculates the corrections to the 
        ! neutral turbulent momentum fluxes for different atmospheric stabitlities
        implicit none

        real                           :: stability_function_momentum
        real, intent(in)               :: zeta                   !> height (z) divided by the 
                                                                 !> Monin-Obukhov length (L_M)
        character(*), intent(in)  :: stability_func_approx  !> stability function approximation       
        
        ! --- internal variables
        real :: x
        
        ! --- parameters
        real, parameter :: gamma_m = 15
        real, parameter :: a = 1.0
        real, parameter :: b = 0.667
        real, parameter :: c = 5.0
        real, parameter :: d = 0.35

        ! Approximation to the stability functions according to 
        ! Abedalla and McFarlane 1996
        if ( trim(stability_func_approx) == "abdella1996" ) then
            ! Calculation of the stable branch
            if ( zeta >= 0 ) then     
            ! Calculation of the unstable branch
                stability_function_momentum = -1*( a * zeta + b * (zeta - c/d) * exp(-d*zeta) + b*c/d )
            else
                x = (1-gamma_m * zeta ) ** 0.25
                stability_function_momentum = 2 * log( (1+x) / 2) &
                                              + log( (1+x**2) / 2) &
                                              - 2 * atan(x) + pi/2. 
            end if 
        ! Carsten will implement newer version in the future
        ! Approximation to the stabitlity functions according to 
        ! Abdella and Aseffa 2005
        !else if ( trim(stability_func_approx) == "abdella2005" ) then 
        !    if ( zeta >= 0 ) then
        !        
        !    else 
        !    end if 
        end if


    end function stability_function_momentum


    function stability_function_heat(zeta,stability_func_approx)
        ! This function calculates the corrections to the 
        ! neutral turbulent heat fuluxes for different stabitlities
        implicit none

        real                           :: stability_function_heat
        real, intent(in)               :: zeta                   !> height (z) divided by the 
                                                                 !> Monin-Obukhov length (L_M)
        character(*), intent(in)  :: stability_func_approx  !> stability function approximation       

        ! --- internal variables
        real :: x
        
        ! --- parameters
        real, parameter :: gamma_h = 9
        real, parameter :: a = 1.0
        real, parameter :: b = 0.667
        real, parameter :: c = 5.
        real, parameter :: d = 0.35

        ! Approximation to the stability functions according to 
        ! Abedalla and McFarlane 1996
        if ( stability_func_approx == "abdella1996" ) then
            ! Calculation of the stable branch
            if ( zeta >= 0 ) then     
                stability_function_heat = -1*(( 1 + 2./3. * a * zeta) ** 1.5 & 
                                          + b * (zeta - c/d) * exp(-d*zeta) + b*c/d - 1)
            ! Calculation of the unstable branch
            else
                x = ( 1 - gamma_h * zeta ) ** 0.5
                stability_function_heat = 2 * log( (1+x)/2 )
            end if 
        
        ! Carsten to implement in the future new stability functions
        ! Approximation to the stabitlity functions according to 
        ! Abdella and Aseffa 2005
        !else if ( trim(stability_func_approx) == "abdella2005" ) then 
        !    if ( zeta >= 0 ) then
        !    else 
        !    end if 
        end if

    end function stability_function_heat


end module surface_layer