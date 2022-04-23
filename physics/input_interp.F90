!> \file phystep_intfld_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module input_interp_mod

 implicit none

 public :: input_interp

 contains
 subroutine input_interp(phys_arrays, gmt, ivtau, il1, il2, ilg)
!
  use phys_arrays_mod,  only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilev, nbs, nbl, levox, levoz, levozc, levsa, levwf, levair, ntrac
  use times_mod,        only: delt, iday, mdayt
  use tracers_info_mod, only: modl_tracers, itraflx
  use chem_params_mod,  only: levssad, nlvarc, nlso4, nsfcem
  use phys_parm_defs,   only: pp_vtau_background,         &
                              pp_ext_sa_background,       &
                              pp_e_folding_strat_aerosol, &
                              switch_decay_strat_aerosol, &
                              switch_gas_chem
  implicit none

  real,    intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  
  class(phys_arrays_type), intent(inout) :: phys_arrays

  integer :: il
  integer :: jk
  integer :: ib
  integer :: nn
  real :: sa_decay_rate ! exponential decay rate for stratospheric aerosols
  ! weights to related the stratospheric aerosol extinction at 550 nm
  ! to that at each band in the radiation.  this is used for the "decay"
  ! option controlled by the switch "switch_decay_strat_aerosol".

  real, parameter :: sw_sa_weight(nbs) = (/1.0704744, 0.6936452, 0.2615633, 0.0870727/)
  real, parameter :: lw_sa_weight(nbl) = (/0.0573556, 0.0552949, 0.0532003, 0.1229232,&
                                           0.0880285, 0.0417163, 0.0282683, 0.0169088,&
                                           0.00001/)

  !
  !=======================================================================
  !     * interpolate ozone to current timestep.
  !
  if (phys_options%transient_ozone_concentrations) then
     call intranoz(phys_arrays%ozrow,phys_arrays%ozrol, ilg, il1, il2, levoz, delt, gmt, iday, mdayt)
     call intranoz(phys_arrays%o3crow,phys_arrays%o3crol, ilg, il1, il2, levozc, &
                   delt, gmt, iday, mdayt)
  end if
  !
  !=======================================================================
  if (phys_options%explvol) then
!
!     * interpolate tropopause pressure to current time step
!
     call intfld(phys_arrays%troprow,phys_arrays%troprol, il1, il2, ilg, delt, gmt, iday, mdayt)

     if (ivtau == 1) then
        if (switch_decay_strat_aerosol) then
          sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
          ! Exponential decay of initial optical depth to a user specified background
          do il = il1, il2
            if (phys_arrays%vtaurow(il) > 0.0) then
               phys_arrays%vtaurow(il) = max(sa_decay_rate*phys_arrays%vtaurow(il), &
                                         pp_vtau_background)
               phys_arrays%vtaurol(il) = pp_vtau_background
            end if
          end do ! il
        else
!
!     * interpolate sato volcanic optical depth to current time step
!
        call intfld(phys_arrays%vtaurow, phys_arrays%vtaurol, il1, il2, ilg, delt, gmt, iday, mdayt)
        end if

     else if (ivtau == 2) then

        if (switch_decay_strat_aerosol) then
          ! Exponential decay of initial extinction to a user specified background.
          ! This will be done uniformly for each level, grid-point and band for the
          ! extinction only.  The single-scattering albedo and asymmetry parameter
          ! will be kept constant.
           sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
           do ib = 1, nbs
             do jk = 1, levsa
               do il = il1, il2
                  if (phys_arrays%sw_ext_sa_row(il,jk,ib) > 0.0) then
                      phys_arrays%sw_ext_sa_row(il,jk,ib) = &
                           max(sa_decay_rate*phys_arrays%sw_ext_sa_row(il,jk,ib), &
                               pp_ext_sa_background*sw_sa_weight(ib))
                      phys_arrays%sw_ext_sa_rol(il,jk,ib) = pp_ext_sa_background &
                                        * sw_sa_weight(ib)
                  end if ! phys_arrays%sw_ext_sa_row
               end do ! il
             end do ! l
           end do ! ib

           do ib = 1, nbl
             do jk = 1, levsa
               do il = il1, il2
                  if (phys_arrays%lw_ext_sa_row(il,jk,ib) > 0.0) then
                     phys_arrays%lw_ext_sa_row(il,jk,ib) = max(sa_decay_rate*phys_arrays%lw_ext_sa_row(il,jk,ib), &
                                          pp_ext_sa_background * lw_sa_weight(ib))
                     phys_arrays%lw_ext_sa_rol(il,jk,ib) = pp_ext_sa_background * lw_sa_weight(ib)
                  end if ! phys_arrays%lw_ext_sa_row
               end do ! il
             end do ! l
           end do ! ib

          ! Scale the extinction at 11 microns using value for band 6
           ib = 6

           do jk = 1, levsa
             do il = il1, il2
               phys_arrays%w055_ext_sa_row(il,jk) = &
                       max(sa_decay_rate*phys_arrays%w055_ext_sa_row(il,jk), pp_ext_sa_background)

               phys_arrays%w110_ext_sa_row(il,jk) = &
                        max(sa_decay_rate*phys_arrays%w110_ext_sa_row(il,jk), &
                   pp_ext_sa_background*lw_sa_weight(ib))

               phys_arrays%w055_ext_sa_rol(il,jk) = pp_ext_sa_background
               phys_arrays%w110_ext_sa_rol(il,jk) = pp_ext_sa_background * lw_sa_weight(ib)

             end do ! il
           end do ! l

        else
!
!     * interpolate eth volcanic optical depth to current time step
!
           call int_time_strat_aerosol_eth(phys_arrays%sw_ext_sa_row, & ! output
                                     phys_arrays%sw_ssa_sa_row, &
                                     phys_arrays%sw_g_sa_row, &
                                     phys_arrays%lw_ext_sa_row, &
                                     phys_arrays%lw_ssa_sa_row, &
                                     phys_arrays%w055_ext_sa_row, &
                                     phys_arrays%w110_ext_sa_row, &
                                     phys_arrays%pressure_sa_row, &
                                     phys_arrays%sw_ext_sa_rol, & ! input
                                     phys_arrays%sw_ssa_sa_rol, &
                                     phys_arrays%sw_g_sa_rol, &
                                     phys_arrays%lw_ext_sa_rol, &
                                     phys_arrays%lw_ssa_sa_rol, &
                                     phys_arrays%w055_ext_sa_rol, &
                                     phys_arrays%w110_ext_sa_rol, &
                                     phys_arrays%pressure_sa_rol, &
                                     ilg, &
                                     il1, &
                                     il2, &
                                     levsa, &
                                     nbs, &
                                     nbl, &
                                     delt, &
                                     gmt, &
                                     iday, &
                                     mdayt)
        end if

     end if

  end if
  !
  if (itraflx /= 0) then
    ! * Connect the monthly tracer surface flux values by a straight line
    ! * to interpolate to current timestep.
    !
    do nn = 1, ntrac
      if (modl_tracers(nn)%srf == 1) then
        call intfld (phys_arrays%xsfxrow(:,nn), phys_arrays%xsfxrol(:,nn), &
                     il1, il2, ilg, delt, gmt, iday, mdayt)
      end if
    end do
  end if
  !
  !
  if (switch_gas_chem) then
  ! * Connect the monthly GAS-PHASE chemistry emissions by a straight line
  ! * to interpolate to the current timestep.

  ! Time interpolation for surface emissions
  ! While it would be better programming practise to call intranoz for the
  ! surface emissions field sfemrow (just as is done for all other arrays in
  ! this section), the type of input data used for sfemrow requires greater
  ! flexibility in which interpolation is called.
     do nn = 1, nsfcem
        call intfld (phys_arrays%sfemrow(:,nn), phys_arrays%sfemrol(:,nn), &
                     il1, il2, ilg, delt, gmt, iday, mdayt)
     end do

    ! Time interpolation for aircraft emissions:
     call intranoz (phys_arrays%acemrow, phys_arrays%acemrol, &
                    ilg, il1, il2, nlvarc, delt, gmt, iday, mdayt)

    ! Time interpolation for stratospheric aerosol fields.
    call intranoz (phys_arrays%ssadrow, phys_arrays%ssadrol, &
                   ilg, il1, il2, levssad, delt, gmt, iday, mdayt)

    ! Time interpolation for specified tropospheric sulphate aerosol.
    call intranoz (phys_arrays%sfsarow, phys_arrays%sfsarol, &
                   ilg, il1, il2, nlso4, delt, gmt, iday, mdayt)
  endif
  !
  ! * Connect the monthly DEFAULT chemistry forcing values by a straight line
  ! * to interpolate to the current timestep.
  !
  call intchem4(phys_arrays%dmsorow, phys_arrays%dmsorol, phys_arrays%edmsrow, phys_arrays%edmsrol, &
                phys_arrays%suz0row, phys_arrays%suz0rol, phys_arrays%pdsfrow, phys_arrays%pdsfrol, &
                phys_arrays%ohrow,  phys_arrays%ohrol, phys_arrays%h2o2row, phys_arrays%h2o2rol, &
                phys_arrays%o3row,  phys_arrays%o3rol, phys_arrays%no3row, phys_arrays%no3rol, &
                phys_arrays%hno3row, phys_arrays%hno3rol, phys_arrays%nh3row, phys_arrays%nh3rol, &
                phys_arrays%nh4row, phys_arrays%nh4rol, &
                il1, il2, ilg, levox, delt, gmt, iday, mdayt)
  !
  if (phys_options%pla) then
     if (phys_options%pfrc) then
!
!     * interpolate forcing data sets.
!
         call intfrc(phys_arrays%amldfrow, phys_arrays%reamfrow, phys_arrays%veamfrow, &
                     phys_arrays%fr1frow, phys_arrays%fr2frow, phys_arrays%ssldfrow,   &
                     phys_arrays%ressfrow, phys_arrays%vessfrow, phys_arrays%dsldfrow, &
                     phys_arrays%redsfrow, phys_arrays%vedsfrow, phys_arrays%bcldfrow, &
                     phys_arrays%rebcfrow, phys_arrays%vebcfrow, phys_arrays%ocldfrow, &
                     phys_arrays%reocfrow, phys_arrays%veocfrow, phys_arrays%zcdnfrow, &
                     phys_arrays%bcicfrow, phys_arrays%bcdpfrow, phys_arrays%amldfrol, &
                     phys_arrays%reamfrol, phys_arrays%veamfrol, phys_arrays%fr1frol,  &
                     phys_arrays%fr2frol, phys_arrays%ssldfrol, phys_arrays%ressfrol,  &
                     phys_arrays%vessfrol, phys_arrays%dsldfrol, phys_arrays%redsfrol, &
                     phys_arrays%vedsfrol, phys_arrays%bcldfrol, phys_arrays%rebcfrol, &
                     phys_arrays%vebcfrol, phys_arrays%ocldfrol, phys_arrays%reocfrol, &
                     phys_arrays%veocfrol, phys_arrays%zcdnfrol, phys_arrays%bcicfrol, &
                     phys_arrays%bcdpfrol, il1, il2, ilg, ilev, delt, gmt, iday, mdayt)
     end if
  end if
  !
  !     * interpolate emission fields.
  !
  !---------------------------------------------------------------------
  !     * interpolate basic tracer emission arrays.
  !
  call intcac(phys_arrays%eostrow, phys_arrays%eostrol, il1, il2, ilg, ilev, delt, gmt, iday, mdayt)
  !
  if (phys_options%transient_aerosol_emissions) then
     call intprf(phys_arrays%fbbcrow, phys_arrays%fbbcrol, phys_arrays%fairrow, phys_arrays%fairrol, &
                 ilg, il1, il2, levwf, levair, delt, gmt, iday, mdayt)
  end if

!     * interpolate emissions.
!
  if (phys_options%emists) then
     call inttemi2(phys_arrays%sairrow, phys_arrays%sairrol, phys_arrays%ssfcrow, &
                   phys_arrays%ssfcrol, phys_arrays%sbiorow, phys_arrays%sbiorol, &
                   phys_arrays%sshirow, phys_arrays%sshirol, phys_arrays%sstkrow, &
                   phys_arrays%sstkrol, phys_arrays%sfirrow, phys_arrays%sfirrol, &
                   phys_arrays%oairrow, phys_arrays%oairrol, phys_arrays%osfcrow, &
                   phys_arrays%osfcrol, phys_arrays%obiorow, phys_arrays%obiorol, &
                   phys_arrays%oshirow, phys_arrays%oshirol, phys_arrays%ostkrow, &
                   phys_arrays%ostkrol, phys_arrays%ofirrow, phys_arrays%ofirrol, &
                   phys_arrays%bairrow, phys_arrays%bairrol, phys_arrays%bsfcrow, &
                   phys_arrays%bsfcrol, phys_arrays%bbiorow, phys_arrays%bbiorol, &
                   phys_arrays%bshirow, phys_arrays%bshirol, phys_arrays%bstkrow, &
                   phys_arrays%bstkrol, phys_arrays%bfirrow, phys_arrays%bfirrol, &
                   ilg, il1, il2, delt, gmt, iday, mdayt)
  end if

  return
  end subroutine input_interp

 end module input_interp_mod
