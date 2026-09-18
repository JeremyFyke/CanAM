!> This module contains calculations of vertical integrals of requested transports
!> such as moisture, dry static energy etc. 
!> 
!!
!! @author Carsten Abraham
!


module diag_ver_int_transport
    implicit none 
    private 

    public :: vert_int_transports_diag




    contains 


    
    subroutine vert_int_transports_diag(pa,pd,z_thermo,temp,u,v,q,dpog,ilg,il1,il2,ilev,saverad)
        ! Routine to calculate the vertical integrals of energy transport 
        use agcm_types_mod,  only: phys_arrays_type  !> derived type of physics variables
        use agcm_types_mod,  only: phys_diag_type    !> derived diagnostic switches
        use energy_diag, only: dry_static_energy     !> function to calculte the dry static energy 
        use grid_calc, only: vertical_integral_hydrostatic_mass_weighted !> calculation of vertical integral 

        implicit none 

        class(phys_arrays_type), intent(inout) :: pa    !> derived type for physical arrays
        class(phys_diag_type), intent(inout) :: pd           !> derived type for diangostic switches

        ! Array dimension information
        integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
        integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
        integer, intent(in) :: ilev  !< Number of vertical levels 

        ! Saving frequency information
        real, intent(in)   :: saverad  !< Accumulator weight for output 

        ! * Input arrays 
        real, intent(in), dimension(ilg,ilev) :: z_thermo
        real, intent(in), dimension(ilg,ilev) :: temp 
        real, intent(in), dimension(ilg,ilev) :: u 
        real, intent(in), dimension(ilg,ilev) :: v
        real, intent(in), dimension(ilg,ilev) :: dpog
        real, intent(in), dimension(ilg,ilev) :: q

        ! Work array 
        real, dimension(ilg,ilev)   ::  dse   !> Dry static energy 
        real, dimension(ilg,ilev)   ::  u_trans_dse   !> Eastward transport term of dry static energy (u* dse)
        real, dimension(ilg,ilev)   ::  v_trans_dse   !> Norhtward transport term of dry static energy  (v* ds)
        real, dimension(ilg,ilev)   ::  u_trans_q     !> Eastward moisture transport (u* q)
        real, dimension(ilg,ilev)   ::  v_trans_q     !> Northward moisture transport (u* q)
        real, dimension(ilg)        ::  u_trans_dse_mwgt !> Mass weighted u_trans_dse
        real, dimension(ilg)        ::  v_trans_dse_mwgt !> Mass weighted v_trans_dse
        real, dimension(ilg)        ::  u_trans_q_mwgt   !> Mass weighted u_trans_q
        real, dimension(ilg)        ::  v_trans_q_mwgt !> Mass weighted v_trans_q


        dse(il1:il2,:) =  dry_static_energy(temp(il1:il2,:),z_thermo(il1:il2,:))
        u_trans_dse(il1:il2,:) = u(il1:il2,:) * dse(il1:il2,:)
        v_trans_dse(il1:il2,:) = v(il1:il2,:) * dse(il1:il2,:)
        u_trans_q(il1:il2,:) = u(il1:il2,:) * q(il1:il2,:)
        v_trans_q(il1:il2,:) = v(il1:il2,:) * q(il1:il2,:)

        u_trans_dse_mwgt = vertical_integral_hydrostatic_mass_weighted(u_trans_dse, dpog, ilev, ilg, il1, il2)
        v_trans_dse_mwgt = vertical_integral_hydrostatic_mass_weighted(v_trans_dse, dpog, ilev, ilg, il1, il2)
        u_trans_q_mwgt   = vertical_integral_hydrostatic_mass_weighted(u_trans_q, dpog, ilev, ilg, il1, il2)
        v_trans_q_mwgt   = vertical_integral_hydrostatic_mass_weighted(v_trans_q, dpog, ilev, ilg, il1, il2)
        pa%vertinttrans01row(il1:il2) = pa%vertinttrans01row(il1:il2) + u_trans_dse_mwgt(il1:il2) * saverad
        pa%vertinttrans02row(il1:il2) = pa%vertinttrans02row(il1:il2) + v_trans_dse_mwgt(il1:il2) * saverad
        pa%vertinttrans03row(il1:il2) = pa%vertinttrans03row(il1:il2) + u_trans_q_mwgt(il1:il2) * saverad
        pa%vertinttrans04row(il1:il2) = pa%vertinttrans04row(il1:il2) + v_trans_q_mwgt(il1:il2) * saverad

        if (pd%extra_diag_6h) then
            pa%vertinttrans036irol(il1:il2) = u_trans_q_mwgt(il1:il2)
            pa%vertinttrans046irol(il1:il2) = v_trans_q_mwgt(il1:il2)
        end if
    end subroutine 
end module 
