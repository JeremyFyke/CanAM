!> This module contains calculations of erngetics such as 
!> dry static energy, liquid water static energy etc.  
!> 
!!
!! @author Carsten Abraham
!
module energy_diag

    use phys_consts, only : grav, &    !< Acceleration due to gravity 
                            cpres, &   !< specific heat capacity of dry air
                            hv         !< Latent heat of vaporization  
    implicit none 
    private


    public :: dry_static_energy
    public :: moist_static_energy
    !public :: liquid_water_static_energy
    

    contains 


    pure elemental function dry_static_energy(temp,z) result(dse)
        !* This function calculates the dry static energy 
    
        implicit none 
        !* input fields 
        real, intent(in)  :: temp  ! Temperature (K)
        real, intent(in)  :: z     ! Height of the level
        !* output fields 
        real  :: dse           !< dry static energy (J kg-1)  

        dse = cpres*temp+grav*z
        
    end function dry_static_energy



    pure elemental function moist_static_energy(temp, z, qv) result(mse)
        !* Moist static energy
        implicit none
    
        real, intent(in) :: temp  ! temperature (K)
        real, intent(in) :: z     ! height (m)
        real, intent(in) :: qv    ! specific humidity (kg/kg)
    
        real :: mse
    
        mse = dry_static_energy(temp,z) + hv*qv

    end function moist_static_energy




end module energy_diag