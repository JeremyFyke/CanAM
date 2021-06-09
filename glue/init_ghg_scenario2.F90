#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#ifdef use_spectral
 subroutine init_ghg_scenario2(interp_ghgts,mynode)
#elif defined use_gem
 subroutine init_ghg_scenario2(mynode, F_path_S)
#endif

  !***********************************************************************
  ! read ghg scenario values from a file named ghg_scenario
  !
  ! input
  !   integer*4 :: mynode  ...mpi node (used to restrict i/o to node 0)
  !
  ! output
  !   logical :: interp_ghgts ...flags interpolation of ghg time series in
  !                           the gcm driver.
  !
  ! jason cole....... jan 112016. removed initialization from internal
  !                                data statements.  always from file.
  !                                removed stuff that seemed unnecessary.
  ! larry solheim ... jun 23,2013. add interpolation of rcp6 and use
  !                                revised module "ghgts2_defs".
  ! larry solheim  ...jul 15,2009. original version init_ghg_scenario.
  !
  !***********************************************************************
  use ghgts2_defs

  implicit none

  !--- input
  integer*4, intent(in) :: mynode !< Variable description\f$[units]\f$

#ifdef use_spectral
  !--- output
  logical, intent(inout) :: interp_ghgts !< Determine if GHG input data time interpolations are needed
#elif defined use_gem
  character(len=*), intent(inout) :: F_path_S
  logical :: interp_ghgts !
#endif
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--- local
  integer, parameter :: verbose=1 !<

  integer :: iu !<
  integer :: newunit !<

  logical :: ok !<

  !--- ghg constants used by the radiation

  real :: solar_c !<
  real :: co2_ppm !<
  real :: ch4_ppm !<
  real :: n2o_ppm !<
  real :: f11_ppm !<
  real :: f12_ppm !<
  real :: f113_ppm !<
  real :: f114_ppm !<

  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
  !-----------------------------------------------------------------------

  !--- set default ghg values to use when parameters
  !--- co2_scn_mode, ch4_scn_mode, ... are set to zero
  !--- these will be the values set in radcons2
  co2_scn_default  = co2_ppm
  ch4_scn_default  = ch4_ppm
  n2o_scn_default  = n2o_ppm
  f11_scn_default  = f11_ppm
  f12_scn_default  = f12_ppm
  f113_scn_default = f113_ppm
  f114_scn_default = f114_ppm

  if (mynode==0 .and. verbose>1) then
    write(6,*)' co2_scn_default=',co2_scn_default
    write(6,*)' ch4_scn_default=',ch4_scn_default
    write(6,*)' n2o_scn_default=',n2o_scn_default
    write(6,*)' f11_scn_default=',f11_scn_default
    write(6,*)' f12_scn_default=',f12_scn_default
    write(6,*)'f113_scn_default=',f113_scn_default
    write(6,*)'f114_scn_default=',f114_scn_default
  end if

  !--- read ghg_*, ghg_*_offset, ... parmsub parameters from a namelist

  inquire(file='GHG_CONFIG',exist=ok)
  if (ok) then
    iu=newunit(0)
    open(iu,file='GHG_CONFIG',form='formatted')
    read(iu,nml=ghg_config)
    close(iu)
    if (mynode==0) then
      write(6,*)' '
      write(6,ghg_config)
      write(6,*)' '
      call flush(6)
    end if
  else
    write(6,*)'Namelist file GHG_CONFIG is missing.'
    call xit("INIT_GHG_SCENARIO",-1)
  end if

  if (mynode==0 .and. verbose>1) then
    write(6,*)' '
    write(6,*)' co2_scn_offset=',co2_scn_offset
    write(6,*)' ch4_scn_offset=',ch4_scn_offset
    write(6,*)' n2o_scn_offset=',n2o_scn_offset
    write(6,*)' f11_scn_offset=',f11_scn_offset
    write(6,*)' f12_scn_offset=',f12_scn_offset
    write(6,*)'f113_scn_offset=',f113_scn_offset
    write(6,*)'f114_scn_offset=',f114_scn_offset

    write(6,*)' '
    write(6,*)' co2_scn_mode=',co2_scn_mode
    write(6,*)' ch4_scn_mode=',ch4_scn_mode
    write(6,*)' n2o_scn_mode=',n2o_scn_mode
    write(6,*)' f11_scn_mode=',f11_scn_mode
    write(6,*)' f12_scn_mode=',f12_scn_mode
    write(6,*)'f113_scn_mode=',f113_scn_mode
    write(6,*)'f114_scn_mode=',f114_scn_mode
  end if

  !--- initialize all arrays to zero

  n_co2_scn = 0
  co2_scn(:)      = 0.0
  co2_scn_time(:) = 0.0

  n_ch4_scn = 0
  ch4_scn(:)      = 0.0
  ch4_scn_time(:) = 0.0

  n_n2o_scn = 0
  n2o_scn(:)      = 0.0
  n2o_scn_time(:) = 0.0

  n_f11_scn = 0
  f11_scn(:)      = 0.0
  f11_scn_time(:) = 0.0

  n_f12_scn = 0
  f12_scn(:)      = 0.0
  f12_scn_time(:) = 0.0

  n_f113_scn = 0
  f113_scn(:)      = 0.0
  f113_scn_time(:) = 0.0

  n_f114_scn = 0
  f114_scn(:)      = 0.0
  f114_scn_time(:) = 0.0

  !--- if any of the "*_scn_mode" parameters are non zero then
  !--- interpolation is required, and data must be read from a file
  !--- otherwise do not interpolate and it not necessary to read from
  !--- a file.

  interp_ghgts = .false.

  if (co2_scn_mode/=0) interp_ghgts = .true.
  if (ch4_scn_mode/=0) interp_ghgts = .true.
  if (n2o_scn_mode/=0) interp_ghgts = .true.
  if (f11_scn_mode/=0) interp_ghgts = .true.
  if (f12_scn_mode/=0) interp_ghgts = .true.
  if (f113_scn_mode/=0) interp_ghgts = .true.
  if (f114_scn_mode/=0) interp_ghgts = .true.

  !--- if there is interpolation then we need to read the information
  !--- from file ghg_scenario" and assign as appropriate.

  if (interp_ghgts) then

    !--- read ghg values from a file

    if (mynode==0) then
      write(6,*)' '
      write(6,*) &
       'INIT_GHG_SCENARIO: Initializing GHG time series from file.'
      write(6,*)' '
    end if

#ifdef use_spectral
    call read_ghg_timeseries()
#elif defined use_gem
    call read_ghg_timeseries(F_path_S, mynode)
#endif

    !--- put the data just read into the appropriate array
    co2_scn(1:n_co2_scn)      = ghgts_co2(1:n_co2_scn)
    co2_scn_time(1:n_co2_scn) = ghgts_time(1:n_co2_scn) &
                                      + co2_scn_offset

    ch4_scn(1:n_ch4_scn)      = ghgts_ch4(1:n_ch4_scn)
    ch4_scn_time(1:n_ch4_scn) = ghgts_time(1:n_ch4_scn) &
                                      + ch4_scn_offset

    n2o_scn(1:n_n2o_scn)      = ghgts_n2o(1:n_n2o_scn)
    n2o_scn_time(1:n_n2o_scn) = ghgts_time(1:n_n2o_scn) &
                                      + n2o_scn_offset

    ! for cfc-11 there is an option to use it directly or to use
    ! an "effective" cfc-11 that rolls in the effective of many
    ! trace gases not explicitly treated in the radiative transfer.
    ! controlled by a switch in the basefile.

#ifdef cfc11_effective
          f11_scn(1:n_f11_scn)      = ghgts_e11(1:n_f11_scn)
          f11_scn_time(1:n_f11_scn) = ghgts_time(1:n_f11_scn) &
                               + f11_scn_offset
#else
          f11_scn(1:n_f11_scn)      = ghgts_f11(1:n_f11_scn)
          f11_scn_time(1:n_f11_scn) = ghgts_time(1:n_f11_scn) &
                               + f11_scn_offset
#endif

    f12_scn(1:n_f12_scn)      = ghgts_f12(1:n_f12_scn)
    f12_scn_time(1:n_f12_scn) = ghgts_time(1:n_f12_scn) &
                                      + f12_scn_offset

    !--- note: f113 or f114 are initialized non-zero here but the
    !--- default mode is "0", that is, by default they will be fixed
    !--- at a prescribed value, namely the value set in radcons2.

    f113_scn(1:n_f113_scn)      = ghgts_f113(1:n_f113_scn)
    f113_scn_time(1:n_f113_scn) = ghgts_time(1:n_f113_scn) &
                                        + f113_scn_offset

    f114_scn(1:n_f114_scn)      = ghgts_f113(1:n_f114_scn)
    f114_scn_time(1:n_f114_scn) = ghgts_time(1:n_f114_scn) &
                                        + f114_scn_offset

  else ! interp_ghgts
    !--- do nothing.  the ghg time-series arrays will be returned
    !--- with all zeros.
  end if

  if (verbose>2 .and. mynode==0) then
    write(6,*)'CO2 time: n=',n_co2_scn
    write(6,'(1p10e12.4)')co2_scn_time(1:n_co2_scn)

    write(6,*)'CO2: n=',n_co2_scn
    write(6,'(1p10e12.4)')co2_scn(1:n_co2_scn)

    write(6,*)'CH4: n=',n_ch4_scn
    write(6,'(1p10e12.4)')ch4_scn(1:n_ch4_scn)

    write(6,*)'N2O: n=',n_n2o_scn
    write(6,'(1p10e12.4)')n2o_scn(1:n_n2o_scn)

    write(6,*)'F11: n=',n_f11_scn
    write(6,'(1p10e12.4)')f11_scn(1:n_f11_scn)

    write(6,*)'F12: n=',n_f12_scn
    write(6,'(1p10e12.4)')f12_scn(1:n_f12_scn)

    write(6,*)'F113: n=',n_f113_scn
    write(6,'(1p10e12.4)')f113_scn(1:n_f113_scn)

    write(6,*)'F114: n=',n_f114_scn
    write(6,'(1p10e12.4)')f114_scn(1:n_f114_scn)
  end if

  return

end subroutine init_ghg_scenario2
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
