!> This module contains calculations on the vertical grid
!> such as heights or pressures on a level 
!!
!! @author Carsten Abraham
!
!
module grid_calc
    implicit none
   
    private 

    public :: height_pressure_from_sigma
    public :: vertical_integral_hydrostatic_mass_weighted



    contains 

    pure subroutine height_pressure_from_sigma(z_therm_mid, p_therm_mid , z_therm_interface, p_therm_interface,  &  
                                          temp_therm_mid, temp_therm_interface, p_surf, t_surf,             &
                                          sigma_therm_mid, sigma_therm_interface,                               &
                                          ilg, il1, il2, ilev)
        !  * This routine calculates the physical height and pressure 
        !    of each model level where "_mid" indicates the thermodynamic mid-level points
        !    for temperature and tracers. "_interface" indicates the interfaces between 
        !    the thermodynamic levels which are the same as the momentum levels
       
        use phys_consts, only : rog      !< universal gas constant of dry air divided by gravity \f$[m K^{-1}]\f$
                                
     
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
        real, intent(in), dimension(ilg)        :: p_surf                 !< Surface pressure \f$[Pa]\f$
        real, intent(in), dimension(ilg)        :: t_surf                 !< Surface temperature \f$[K]\f$
        real, intent(in), dimension(ilg,ilev)   :: temp_therm_mid         !< Temperature on thermodynamic mid-levels \f$[K]\f$
        real, intent(in), dimension(ilg,ilev)   :: temp_therm_interface   !< Temperature on thermodynamic interface-levels \f$[K]\f$
        real, intent(in), dimension(ilg,ilev+1) :: sigma_therm_interface  !< Sigma-level for top (interface) of thermodynamic layer, 
                                                                          !< plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
        real, intent(in), dimension(ilg,ilev)   :: sigma_therm_mid        !< Sigma-level for mid-point of thermodynamic layer \f$[unitless]\f$

        ! * internal loop indices 
        integer :: l     !< Loop index for atmospheric levels
        integer :: il    !< Loop index for atmospheric columns
        integer :: ilevm !< Loop index for atmospheric levels -1

       
        !----------------------- Start calculation -----------------------
        ilevm = ilev -1 
        !     * calculate local pressure (mbs) and heights (m).
        !
        do l=1,ilev
          p_therm_mid(il1:il2,l)       = pressure_from_sigma(sigma_therm_mid(il1:il2,l), p_surf(il1:il2)) 
          p_therm_interface(il1:il2,l) = pressure_from_sigma(sigma_therm_interface(il1:il2,l), p_surf(il1:il2)) 
        end do 

        do concurrent (il = il1:il2)
          z_therm_mid(il,ilev)       = rog*t_surf(il)* (log(p_surf(il) / p_therm_mid(il,ilev)))  
          z_therm_interface(il,ilev) = rog*temp_therm_mid(il,ilev)* (log(p_surf(il) / p_therm_interface(il,ilev))) 
        end do
      
        do l=ilevm,1,-1
          do concurrent (il = il1:il2)
            z_therm_mid (il,l)      = z_therm_mid(il,l+1)+rog*temp_therm_interface(il,l+1) & 
                                      * (log(p_therm_mid(il,l+1) / p_therm_mid(il,l)))
            z_therm_interface(il,l) = z_therm_interface(il,l+1)+rog*temp_therm_mid(il,l)   &
                                      *(log(p_therm_interface(il,l+1) / p_therm_interface(il,l)))
          end do
        end do  

        return
    end subroutine height_pressure_from_sigma



    pure function height_from_pressure(p_lev,t_eff_lev,p_surf,t_eff_lowest_level,ilev) result(z_height)
      ! Calcultes the physical heigh in m for sigma levels 
      use phys_consts,   only: rog !< universal gas constant of dry air divided by gravity \f$[m K^{-1}]\f$
      implicit none 
      ! * input integer
      integer, intent(in)   :: ilev   !< Number of vertical levels \f$[unitless]\f$

      ! * input variables   
      real, intent(in) :: p_surf                        !< Surface pressure \f$[Pa]\f$
      real, intent(in) :: t_eff_lowest_level            !< effective temperature of layer below lowest level \f$[K]\f$
      real, intent(in), dimension(ilev) :: p_lev        !< pressure levels \f$[Pa]\f$
      real, intent(in), dimension(ilev) :: t_eff_lev    !< effective temperature of model layers \f$[K]\f$

      ! * output fields
      real, dimension(ilev) :: z_height
      ! * internal loop indices
      integer :: l

      z_height(ilev) = rog * t_eff_lowest_level * log(p_surf/p_lev(ilev))

      do l=ilev-1,1,-1
        z_height(l) = z_height(l+1) + rog * t_eff_lev(l+1) * log(p_lev(l+1)/p_lev(l))
      end do 

    
    end function height_from_pressure


    pure elemental function pressure_from_sigma(sigma_level, p_surf) result(press_from_sigma)
      implicit none 
      ! Calculates pressure at a level from sigma and surface pressure
      real, intent(in)  :: sigma_level  ! sigma at one level
      real, intent(in)  :: p_surf       ! surface pressure for this column
      ! Output variable
      real :: press_from_sigma          ! resulting pressure
    
      press_from_sigma = sigma_level * p_surf
    end function pressure_from_sigma



    pure function vertical_integral_hydrostatic_mass_weighted(field,dpog,ilev,ilg,il1,il2) result (vert_int)
      implicit none 
      ! Calcualtes a vertical integral in hydrostatic equilibrium 
      
      ! Integer inputs
      integer, intent(in)               :: ilev
      integer, intent(in)               :: ilg
      integer, intent(in)               :: il1 
      integer, intent(in)               :: il2

      ! Input arrays
      real, intent(in), dimension(ilg,ilev) :: field !< Input field to be vertically integrated
      real, intent(in), dimension(ilg,ilev) :: dpog  !< difference in pressure over the layer divided 
                                                     !< by acceleration due to gavity  (dp/g)
      ! Output array 
      real, dimension(ilg) :: vert_int  !< Vertical integral of the field provided
       
      ! * internal loop indices 
      integer :: l     !< Loop index for atmospheric levels
      integer :: il    !< Loop index for atmospheric columns

      ! Initialize field
      vert_int(il1:il2) = 0
      ! 
      do l=1,ilev
        do il=il1,il2
           vert_int(il) = vert_int(il) + dpog(il,l)*field(il,l)
        end do
      end do ! loop 650

    end function vertical_integral_hydrostatic_mass_weighted




end module grid_calc