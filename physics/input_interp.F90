!> \file input_interp.F90
!> \brief CanAM interface to Physics' input field time interpolation routines.
!!
!! @author Routine author name(s)
!
 module input_interp_mod

 implicit none

 public :: input_interp

 contains
 subroutine input_interp(pa, ivtau, il1, il2, ilg)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use psizes_19,        only: ilev, nbs, nbl, levox, levoz, levozc, levsa, levwf, levair, ntrac
  use times_mod,        only: stepsm, kount
  use intervals,        only: isbeg
  use tracers_info_mod, only: modl_tracers, itraflx
  use chem_params_mod,  only: levssad, nlvarc, nlso4, nsfcem
  implicit none

  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$

  type(phys_arrays_type), intent(inout) :: pa

  integer :: nn
  real :: stepsmx
  !
  !=======================================================================
  !     * interpolate ozone to current timestep.
  !
  if (phys_options%transient_ozone_concentrations) then
     call intfld2D(pa%ozrow, pa%ozrol, ilg, il1, il2, levoz, stepsm)
     call intfld2D(pa%o3crow, pa%o3crol, ilg, il1, il2, levozc, stepsm)
  end if
  !
  !=======================================================================
  if (phys_options%explvol) then
!
!     * interpolate tropopause pressure to current time step
!
     call intfld(pa%troprow, pa%troprol, il1, il2, ilg, stepsm)

     if (ivtau == 1) then
        if (.not. phys_options%decay_strat_aerosol) then
!
!     * interpolate sato volcanic optical depth to current time step
!
           call intfld(pa%vtaurow, pa%vtaurol, il1, il2, ilg, stepsm)
        end if

     else if (ivtau == 2) then
        if (.not. phys_options%decay_strat_aerosol) then
!
!     * interpolate eth volcanic optical depth to current time step
!
           call int_time_strat_aerosol_eth(pa%sw_ext_sa_row, & ! output
                                           pa%sw_ssa_sa_row, &
                                           pa%sw_g_sa_row, &
                                           pa%lw_ext_sa_row, &
                                           pa%lw_ssa_sa_row, &
                                           pa%w055_ext_sa_row, &
                                           pa%w110_ext_sa_row, &
                                           pa%pressure_sa_row, &
                                           pa%sw_ext_sa_rol, & ! input
                                           pa%sw_ssa_sa_rol, &
                                           pa%sw_g_sa_rol, &
                                           pa%lw_ext_sa_rol, &
                                           pa%lw_ssa_sa_rol, &
                                           pa%w055_ext_sa_rol, &
                                           pa%w110_ext_sa_rol, &
                                           pa%pressure_sa_rol, &
                                           ilg, &
                                           il1, &
                                           il2, &
                                           levsa, &
                                           nbs, &
                                           nbl, &
                                           stepsm)
        end if
     end if
  end if
  !
  if (phys_options%gas_chem) then
  ! * Connect the monthly GAS-PHASE chemistry emissions by a straight line
  ! * to interpolate to the current timestep.

  ! Time interpolation for surface emissions
  ! While it would be better programming practise to call intfld2D for the
  ! surface emissions field sfemrow (just as is done for all other arrays in
  ! this section), the type of input data used for sfemrow requires greater
  ! flexibility in which interpolation is called.
     do nn = 1, nsfcem
        call intfld (pa%sfemrow(:,nn), pa%sfemrol(:,nn), il1, il2, ilg, stepsm)
     end do

    ! Time interpolation for aircraft emissions:
     call intfld2D (pa%acemrow, pa%acemrol, ilg, il1, il2, nlvarc, stepsm)

    ! Time interpolation for stratospheric aerosol fields.
     call intfld2D (pa%ssadrow, pa%ssadrol, ilg, il1, il2, levssad, stepsm)

    ! Time interpolation for specified tropospheric sulphate aerosol.
     call intfld2D (pa%sfsarow, pa%sfsarol, ilg, il1, il2, nlso4, stepsm)
  end if
  !
  ! * Connect the monthly DEFAULT chemistry forcing values by a straight line
  ! * to interpolate to the current timestep.
  !
  call intchem4(pa%dmsorow, pa%dmsorol, pa%edmsrow, pa%edmsrol, &
                pa%suz0row, pa%suz0rol, pa%pdsfrow, pa%pdsfrol, &
                pa%ohrow,   pa%ohrol,   pa%h2o2row, pa%h2o2rol, &
                pa%o3row,   pa%o3rol,   pa%no3row,  pa%no3rol,  &
                pa%hno3row, pa%hno3rol, pa%nh3row,  pa%nh3rol,  &
                pa%nh4row, pa%nh4rol, &
                il1, il2, ilg, levox, stepsm)
  !
  if (phys_options%pla) then
     if (phys_diag%pfrc) then
!
!     * interpolate forcing data sets.
!
         call intfrc(pa%amldfrow, pa%reamfrow, pa%veamfrow, &
                     pa%fr1frow,  pa%fr2frow, pa%ssldfrow,  &
                     pa%ressfrow, pa%vessfrow, pa%dsldfrow, &
                     pa%redsfrow, pa%vedsfrow, pa%bcldfrow, &
                     pa%rebcfrow, pa%vebcfrow, pa%ocldfrow, &
                     pa%reocfrow, pa%veocfrow, pa%zcdnfrow, &
                     pa%bcicfrow, pa%bcdpfrow, pa%amldfrol, &
                     pa%reamfrol, pa%veamfrol, pa%fr1frol,  &
                     pa%fr2frol,  pa%ssldfrol, pa%ressfrol, &
                     pa%vessfrol, pa%dsldfrol, pa%redsfrol, &
                     pa%vedsfrol, pa%bcldfrol, pa%rebcfrol, &
                     pa%vebcfrol, pa%ocldfrol, pa%reocfrol, &
                     pa%veocfrol, pa%zcdnfrol, pa%bcicfrol, &
                     pa%bcdpfrol, il1, il2, ilg, ilev, stepsm)
     end if
  end if
  !
  !     * interpolate emission fields.
  !
  !---------------------------------------------------------------------
  !     * interpolate basic tracer emission arrays.
  !
  call intfld(pa%eostrow, pa%eostrol, il1, il2, ilg, stepsm)
  !
  if (phys_options%transient_aerosol_emissions) then
    ! Time interpolation for wildfire emissions:
     call intfld2D(pa%fbbcrow, pa%fbbcrol, ilg, il1, il2, levwf, stepsm)
    ! Time interpolation for aircraft emissions:
     call intfld2D(pa%fairrow, pa%fairrol, ilg, il1, il2, levair, stepsm)
  end if

!     * interpolate emissions.
!
  if (phys_options%emists) then
     call inttemi2(pa%sairrow, pa%sairrol, pa%ssfcrow, pa%ssfcrol, &
                   pa%sbiorow, pa%sbiorol, pa%sshirow, pa%sshirol, &
                   pa%sstkrow, pa%sstkrol, pa%sfirrow, pa%sfirrol, &
                   pa%oairrow, pa%oairrol, pa%osfcrow, pa%osfcrol, &
                   pa%obiorow, pa%obiorol, pa%oshirow, pa%oshirol, &
                   pa%ostkrow, pa%ostkrol, pa%ofirrow, pa%ofirrol, &
                   pa%bairrow, pa%bairrol, pa%bsfcrow, pa%bsfcrol, &
                   pa%bbiorow, pa%bbiorol, pa%bshirow, pa%bshirol, &
                   pa%bstkrow, pa%bstkrol, pa%bfirrow, pa%bfirrol, &
                   ilg, il1, il2, stepsm)
  end if

! * Interpolate CO2 surface emission values (at coupling intervals).
!
  if (phys_options%carbon .and. (.not. phys_options%specified_co2) .and. &
      mod(kount, isbeg) == 0) then
     stepsmx = stepsm / float(isbeg)
     call intfld(pa%eco2row, pa%eco2rol, il1, il2, ilg, stepsmx)
  end if
  
  return
  end subroutine input_interp

 end module input_interp_mod
