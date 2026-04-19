!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!
!
module phys_functions

    use phys_consts, only: rgas, &  !< gas constant of dry air \f$[J K^{-1} kg^{-1}]\f$
                           tvfa     !< factor to convert temperatures into virtual temperature 

    implicit none 

    private 

    public :: air_density_dry, air_density_moist 
    public :: physical_height
    public :: virtual_temperature
    public :: esw, esi, saturation_water_vapour_pressure
    public :: htvocp

    contains 

    subroutine physical_height(z_therm_mid, p_therm_mid , z_therm_interface, p_therm_interface,  &  
                               temp_therm_mid, temp_therm_interface, p_surf, t_surf,             &
                               eta_therm_mid, eta_therm_interface,                               &
                               ilg, il1, il2, ilev)
        !  * This routine calculates the physical height and pressure 
        !    of each model level
       
        use phys_consts, only : grav, &     !< acceleration due to gravity \f$[]\f$
                                rgas        !< gas constant of dry air \f$[J K-1 kg-1]\f$
     
        implicit none 
        ! * input integer
        integer, intent(in)   :: ilg    !< Total number of atmospheric columns \f$[unitless]\f$
        integer, intent(in)   :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in)   :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in)   :: ilev   !< Number of vertical levels \f$[unitless]\f$

        ! * output fields
        real, intent(out), dimension(ilg,ilev) :: p_therm_mid            !< Pressure on thermodynamic mid-levels \f$[Pa]\f$
        real, intent(out), dimension(ilg,ilev) :: z_therm_mid            !< Physical height of thermodynamic mid-levels \f$[m]\f$
        real, intent(out), dimension(ilg,ilev) :: p_therm_interface      !< Pressure on thermodynamic interface-levels \f$[Pa]\f$
        real, intent(out), dimension(ilg,ilev) :: z_therm_interface      !< Physical height of thermodynamic interface-levels \f$[m]\f$
        
        
        ! * input fields
        real, intent(in), dimension(ilg)        :: p_surf               !< Surface pressure \f$[Pa]\f$
        real, intent(in), dimension(ilg)        :: t_surf               !< Surface temperature \f$[K]\f$
        real, intent(in), dimension(ilg,ilev)   :: temp_therm_mid       !< Temperature on thermodynamic mid-levels \f$[K]\f$
        real, intent(in), dimension(ilg,ilev)   :: temp_therm_interface !< Temperature on thermodynamic interface-levels \f$[K]\f$
        real, intent(in), dimension(ilg,ilev+1) :: eta_therm_interface  !< Eta-level for top (interface) of thermodynamic layer, 
                                                                        !< plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
        real, intent(in), dimension(ilg,ilev)   :: eta_therm_mid        !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$

        ! * internal scalar 
        real      :: rog  !< gas constant of dry air divided by acceleration due to gravity \f$[m K-1]\f$

        ! * internal loop indices 
        integer :: l     !< Loop index for atmospheric levels
        integer :: il    !< Loop index for atmospheric columns
        integer :: ilevm !< Loop index for atmospheric levels -1

       
        !----------------------- Start calculation -----------------------

        rog=rgas/grav
        ilevm = ilev -1 
        !     * calculate local pressure (mbs) and heights (m).
        !
        do l=1,ilev
          do il=il1,il2
            p_therm_mid(il,l)       = eta_therm_mid(il,l) * p_surf(il) 
            p_therm_interface(il,l) = eta_therm_interface(il,l) * p_surf(il) 
          end do
        end do 
        !
        do il=il1,il2
          z_therm_mid(il,ilev)       = rog*t_surf(il)*log(p_surf(il) /p_therm_mid(il,ilev))
          z_therm_interface(il,ilev) = rog*temp_therm_mid(il,ilev)*log(p_surf(il) /p_therm_interface(il,ilev))
        end do 
      
        do l=ilevm,1,-1
          do il=il1,il2
            z_therm_mid (il,l)      = z_therm_mid(il,l+1)+rog*temp_therm_interface(il,l+1) & 
                                      *log(p_therm_mid(il,l+1)/p_therm_mid(il,l))
            z_therm_interface(il,l) = z_therm_interface(il,l+1)+rog*temp_therm_mid(il,l)   &
                                      *log(p_therm_interface(il,l+1)/p_therm_interface(il,l))
          end do
        end do 
        
        return
    end subroutine physical_height



    subroutine liquid_water_mixing_ratio() 
        !  * This routine calculates the liquid water mixing ratio as 
        !    from a mixture of liquid and solid wet water mixing ratios

        return
    end subroutine liquid_water_mixing_ratio

    real function saturation_water_vapour_pressure(tt)
      !  * This function calculates the saturation vapour pressure over water or ice

      use phys_consts, only : t1s, rw1, rw2, rw3, ri1, ri2, ri3
      implicit none
      real, intent(in) :: tt

      real :: uu

      uu = merge(1.0, 0.0059 + 0.9941 * exp(-0.003102 * (t1s - tt)**2), &
                 tt >= t1s)
      saturation_water_vapour_pressure = uu * esw(tt) + (1. - uu) * esi(tt)

      return 
    end function saturation_water_vapour_pressure

    real function esw(tt)
      !  * This function calculates the saturation vapour pressure over water

      use phys_consts, only : rw1, rw2, rw3
      implicit none
      real, intent(in) :: tt

      esw = exp(rw1 + rw2 / tt) * tt**rw3

      return
    end function esw

    real function esi(tt)
      !  * This function calculates the saturation vapour pressure over ice

      use phys_consts, only : ri1, ri2, ri3
      implicit none
      real, intent(in) :: tt

      esi = exp(ri1 + ri2 / tt) * tt**ri3

      return
    end function esi

    real function esw_aed(tt)
      !  * This function calculates the saturation vapour pressure over water

      implicit none
      real, intent(in) :: tt

      esw_aed = 6.11 * exp(19.843 * (1.0 - 273.16 / tt))

      return
    end function esw_aed

    real function esi_aed(tt)
      !  * This function calculates the saturation vapour pressure over ice

      use phys_consts, only : ri1, ri2, ri3
      implicit none
      real, intent(in) :: tt

      esi_aed = 6.11 * exp(22.493 * (1.0 - 273.16 / tt))

      return
    end function esi_aed

    real function htvocp(tt, uu)
      !  * This function computes the ratio of latent heat of vaporization of water or ice
      !  * to the specific heat of air at constant pressure cp

      use phys_consts, only : aw, bw, ai, bi
      implicit none
      real, intent(in) :: tt
      real, intent(in) :: uu

      real :: ti
      real :: tw

      tw = aw - bw * tt
      ti = ai - bi * tt
      htvocp = uu * tw + (1. - uu) * ti

      return
    end function htvocp


    pure elemental function air_density_moist(p,T,q) result(rho)
        ! Calculation of the air density of moist air accounting only for water vapour
        implicit none
        !* Input fields 
        real, intent(in) :: p     ! pressure (Pa)
        real, intent(in) :: T     ! temperature (K)
        real, intent(in) :: q     ! Specific humidity (kg-1 kg-1)
        !* Output fields
        real :: rho  ! Density (kg m-3)
        rho = density_kernel(p,virtual_temperature(T,q),rgas)
    end function 

    pure elemental function air_density_dry(p, T) result(rho)
        ! Calculation of the air density of dry air 
        implicit none
        !* Input fields 
        real, intent(in) :: p     ! pressure (Pa)
        real, intent(in) :: T     ! temperature (K)
        !* Output fields
        real :: rho ! Density (kg -m3)
    
        rho = density_kernel(p, T, rgas) 
    end function air_density_dry


    pure elemental function density_kernel(p, T, R_s) result(rho)
        ! Calculation of gas density 
        implicit none 
        !* Input fields
        real, intent(in) :: p     !< Pressure (Pa)
        real, intent(in) :: T     !< Temperature (K)
        real, intent(in) :: R_s   !< Specific gas constant of gas mixture (J K-1 kg-1)
        !* Output fields 
        real :: rho   ! Density  in (kg m-3)
        ! Calculation of density from ideal gas law 
        rho = p / (R_s * T)
    end function density_kernel


    pure elemental function virtual_temperature(T, qv) result(Tv)
        ! Calculates the virtual temperature accounting for water vapour
        implicit none
        !* Input fileds 
        real, intent(in) :: T     ! temperature (K)
        real, intent(in) :: qv    ! specific humidity (kg/kg)
        !* Output field
        real :: Tv                ! Virtual temperature (K)
        ! Virtual temperature calculation
        Tv = T * (1.0 + tvfa * qv)
    end function virtual_temperature

end module phys_functions
