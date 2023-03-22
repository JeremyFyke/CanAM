!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!
!
module phys_functions
    implicit none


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

        ! * input integer
        integer, intent(in)   :: ilg    !< Total number of atmospheric columns \f$[unitless]\f$
        integer, intent(in)   :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in)   :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in)   :: ilev   !< Number of vertical levels \f$[unitless]\f$
        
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

    subroutine saturation_water_vapour_pressure()
      !  * This routine calculates the saturation water vapour pressure

      return 
    end subroutine



end module phys_functions
