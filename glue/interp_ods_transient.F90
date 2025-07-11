!> \file
!> \brief Interpolate ODS and GHG timeseries values to the correct time
!!
!! @author Kimberlee Dube, April 2024
!

subroutine interp_ods_transient (at_time, kount, mynode)

  ! ****************************************************************************
  ! Interpolate GHG scenario and ODS values for gas phase chemistry
  ! to the current time. Use this to update bndc in modl_tracers
  !
  ! input
  !   real(kind=8) :: at_time   ...time in years at which to interpolate
  !   integer(kind=4) :: mynode ...mpi node (used to restrict i/o to node 0)
  !
  ! ****************************************************************************

  use ghgts_defs
  use tracers_info_mod,  only: modl_tracers, itt5, itmm, itf1, &
                               itf2, itf3, itf4, itf5, itf6, itcb
  use agcm_types_mod,    only: phys_options
  use em_scenarios_defs, only: ghg_co2_scn_mode, ghg_ch4_scn_mode,  &
                               ghg_n2o_scn_mode, ods_mode
  
  implicit none
  
  ! input
  real(kind=8),    intent(in) :: at_time  !< Variable description\f$[units]\f$
  integer,   intent(in) :: kount    !< Current model timestep \f$[unitless]\f$
  integer(kind=4), intent(in) :: mynode   !< Variable description\f$[units]\f$
  
  ! local
  ! ods_vals : An array of length 9 for the ODS values interpolated to at_time
  !
  ! ods_vals(1) = ch4
  ! ods_vals(2) = n2o
  ! ods_vals(3) = f1
  ! ods_vals(4) = f2
  ! ods_vals(5) = f3
  ! ods_vals(6) = f4
  ! ods_vals(7) = f5
  ! ods_vals(8) = f6
  ! ods_vals(9) = cb
  real, dimension(9) :: ods_vals !<
  
  integer :: year !<
  integer :: mon !<
  integer :: day !<
  real :: delta_time !<
  real(kind=8) :: year8 !<
  real(kind=8) :: day8 !<
  real(kind=8) :: run_start_time !<
  
  ! Number of days from jan 01 00:00:00 to the start of each month
  real(kind=8), parameter, dimension(12) :: som = (/ 0.d0, 31.d0,  59.d0,  90.d0, &
            120.d0, 151.d0, 181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /) !<
  
  ! Number of days from jan 01 00:00:00 to the end of each month
  real(kind=8), parameter, dimension(12) :: eom = (/31.d0, 59.d0,  90.d0, 120.d0, &
            151.d0, 181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /) !<
  
  !----------------------------------------------------------------------------
  
  ! Interpolate each species (two GHG and seven ODS)
  call interp_ods_mode(ods_vals(1), at_time, ghg_ch4_scn_mode, 'CH4', mynode)
  call interp_ods_mode(ods_vals(2), at_time, ghg_n2o_scn_mode, 'N2O', mynode)
  call interp_ods_mode(ods_vals(3), at_time, ods_mode, 'F1', mynode)
  call interp_ods_mode(ods_vals(4), at_time, ods_mode, 'F2', mynode)
  call interp_ods_mode(ods_vals(5), at_time, ods_mode, 'F3', mynode)
  call interp_ods_mode(ods_vals(6), at_time, ods_mode, 'F4', mynode)
  call interp_ods_mode(ods_vals(7), at_time, ods_mode, 'F5', mynode)
  call interp_ods_mode(ods_vals(8), at_time, ods_mode, 'F6', mynode)
  call interp_ods_mode(ods_vals(9), at_time, ods_mode, 'CB', mynode)

  ! Update boundary conditions in modl_tracers
  modl_tracers(itmm)%bndc = ods_vals(1)
  modl_tracers(itt5)%bndc = ods_vals(2)
  modl_tracers(itf1)%bndc = ods_vals(3)
  modl_tracers(itf2)%bndc = ods_vals(4)
  modl_tracers(itf3)%bndc = ods_vals(5)
  modl_tracers(itf4)%bndc = ods_vals(6)
  modl_tracers(itf5)%bndc = ods_vals(7)
  modl_tracers(itf6)%bndc = ods_vals(8)
  modl_tracers(itcb)%bndc = ods_vals(9)

  if (mynode==0) then
    write(6,*)' '
    write(6,*) 'interp_ods_transient: Interpolating ODS values. ', &
               '  KOUNT = ', kount, '  CURR_TIME (years) = ', at_time
    write(6,101) ods_vals(1:9)
101 format ("  CH4=", e12.4,"  N2O=", e12.4, "  F1=", e12.4,"  F2=", e12.4, &
            "  F3=", e12.4,"  F4=", e12.4, "  F5=", e12.4,"  F6=", e12.4, &
            "  CB=", e12.4)
    write(6,*)' '
    flush(6)
  endif
  
  contains
  
! -----------------------------------------------------------------------------

  subroutine interp_ods_mode (val, at_time, interp_mode, gname, mynode)
! Interpolate a GHG/ODS amount according to the value of the interpolation
! flag interp_mode
  
  use ghgts_defs
  
  implicit none
  
  ! input
  real(kind=8),     intent(in) :: at_time !< time in years at which to interpolate
  integer,          intent(in) :: interp_mode !< mode flag
  character(len=*), intent(in) :: gname       !< name of gas (e.g. co2, ch4,...)
  integer(kind=4),  intent(in) :: mynode      !< mpi node (used to restrict i/o)
  
  ! output
  real,       intent(inout) :: val         !< GHG or ODS value
  
  ! local
  integer :: year, mon, day
  real(kind=8)  :: year8, day8, xtime, xtime1
  
  ! Number of days from jan 01 00:00:00 to the start of each month
  real(kind=8), parameter, dimension(12) :: som =(/   0.d0,  31.d0,  59.d0,  90.d0, &
               120.d0, 151.d0,181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /)
  
  ! Number of days from jan 01 00:00:00 to the end of each month
  real(kind=8), parameter, dimension(12) :: eom =(/  31.d0,  59.d0,  90.d0, 120.d0, &
               151.d0, 181.d0,212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /)

  !----------------------------------------------------------------------------
  ! When interp_mode=0, use the default values that are set on file
  ! gaschem_tracers_init

  if (interp_mode==0) then

    ! The GHG or ODS amount is set to a default value
    select case (trim(adjustl(gname)))
    case ('CH4')
      val = modl_tracers(itmm)%bndc
    case ('N2O')
      val = modl_tracers(itt5)%bndc
    case ('F1')
      val = modl_tracers(itf1)%bndc
    case ('F2')
      val = modl_tracers(itf2)%bndc
    case ('F3')
      val = modl_tracers(itf3)%bndc
    case ('F4')
      val = modl_tracers(itf4)%bndc
    case ('F5')
      val = modl_tracers(itf5)%bndc
    case ('F6')
      val = modl_tracers(itf6)%bndc
    case ('CB')
      val = modl_tracers(itcb)%bndc
    case default
      write(6,*) 'interp_ods_mode: Invalid input name: ', trim(gname)
      call xit("INTERP_ODS_MODE", -1)
    end select
    return
  endif
  
  ! Determine the appropriate time given the mode, and assign it to XTIME
  if (interp_mode > 0) then

    ! Use a single value. INTERP_MODE is assumed to be of the form YYYYMMDD.
    year = interp_mode/10000
    mon  = (interp_mode - 10000*year)/100
    day  = interp_mode - 10000*year - 100*mon

    if (mon<1 .or. mon>12) then
      write(6,*) "interp_ods_mode: Month is out of range: mon is ", mon
      call xit("INTERP_ODS_MODE", -2)
    end if

    if (day<1 .or. day>nint(eom(mon)-som(mon))) then
      write(6,*) 'interp_ods_mode: Day is out of range.'
      call xit("INTERP_ODS_MODE", -3)
    endif

    year8 = dble(year)
    ! Interpolate to the middle of the specified day
    day8  = dble(day)-0.5d0
    xtime = year8 + (som(mon) + day8)/365.d0

  elseif (interp_mode == -12) then
  ! Perpetually repeat the first 12 months of data

    select case (trim(adjustl(gname)))
    case ('CH4')
      xtime1 = ch4_scn_time(1)
    case ('N2O')
      xtime1 = n2o_scn_time(1)
    case ('F1')
      xtime1 = f1_time_ods(1)
    case ('F2')
      xtime1 = f2_time_ods(1)
    case ('F3')
      xtime1 = f3_time_ods(1)
    case ('F4')
      xtime1 = f4_time_ods(1)
    case ('F5')
      xtime1 = f5_time_ods(1)
    case ('F6')
      xtime1 = f6_time_ods(1)
    case ('CB')
      xtime1 = cb_time_ods(1)
    case default
      write(6,*) 'interp_ods_mode: Invalid input name: ', trim(gname)
      call xit("INTERP_ODS_MODE", -4)
    end select

    ! XTIME1 is the first time in the time series.
    ! If the time series does not start at the beginning of a year,
    ! then this will not work as expected.
    xtime = xtime1 + at_time - int(at_time)

  elseif (interp_mode < -99) then
  ! Perpetually repeat the 12 months of data starting from the beginning of a
  ! particular year.
  ! INTERP_MODE is assumed to be of the form -YYYYMM, however, MM is ignored.
  ! The six-digit format is required to distinguish this mode.
    year = abs(interp_mode)/100

    if (year <= 0) then
      write(6,*) 'interp_ods_mode: Year is out of range.'
      call xit("INTERP_ODS_MODE", -5)
    endif
    year8 = dble(year)
    xtime = year8 + at_time - int(at_time)

  else
  ! Interpolate to at_time
    xtime = at_time
  endif  ! End conditional on INTERP_MODE
  
  ! Interpolate to xtime using the appropriate GHG or ODS time series
  select case (trim(adjustl(gname)))
  case ('CH4')
    val = interp_ods(xtime, n_ch4_scn, ch4_scn, ch4_scn_time, 'CH4', mynode)
  case ('N2O')
    val = interp_ods(xtime, n_n2o_scn, n2o_scn, n2o_scn_time, 'N2O',mynode)
  case ('F1')
    val = interp_ods(xtime, n_f1_ods, f1_ods, f1_time_ods, 'F1', mynode)
  case ('F2')
    val = interp_ods(xtime, n_f2_ods, f2_ods, f2_time_ods, 'F2', mynode)      
  case ('F3')
    val = interp_ods(xtime, n_f3_ods, f3_ods, f3_time_ods, 'F3', mynode)   
  case ('F4')
    val = interp_ods(xtime, n_f4_ods, f4_ods, f4_time_ods, 'F4', mynode)   
  case ('F5')
    val = interp_ods(xtime, n_f5_ods, f5_ods, f5_time_ods, 'F5', mynode)
  case ('F6')
    val = interp_ods(xtime, n_f6_ods, f6_ods, f6_time_ods, 'F6', mynode) 
  case ('CB')
    val = interp_ods(xtime, n_cb_ods, cb_ods, cb_time_ods, 'CB', mynode)      
  case default
    write(6,*) 'interp_ods_mode: Invalid input name: ', trim(gname)
    call xit("INTERP_ODS_MODE", -6)
  end select
  
  end subroutine interp_ods_mode

  ! ---------------------------------------------------------------------------
  
  real function interp_ods( xtime, nt, fval, ftime, strng, mynode)
  
  implicit none
  
  ! Input
  integer(kind=4), intent(in) :: mynode       !< mpi node (used to restrict i/o)
  integer,         intent(in) :: nt           !< length of input arrays
  real(kind=8),    intent(in) :: xtime        !< time in years at which to interpolate
  real(kind=8), dimension(nt), intent(in) :: ftime !< time in years of function values
  real,         dimension(nt), intent(in) :: fval  !< function values

  character(len=*) :: strng !<
  
  ! Local / Output
  real, dimension(1)     :: xval    !< function value interpolated at xtime
  real, dimension(1,nt) :: fval_tmp !< function values

!-------------------------------------------------------------------------------
  
  if (nt <= 0) then
    write(6,*) 'interp_ods: No function values available for ', trim(strng)
    call xit("INTERP_ODS", -7)
  end if
  
  if (xtime>=ftime(1) .and. xtime<=ftime(nt)) then
  ! interpolate to xtime
    fval_tmp(1, :) = fval(:)
    call tsint (xval, xtime, ftime, fval_tmp, 1, 1, nt)

  elseif (xtime < ftime(1)) then
  ! For times earlier than the allowed range: 
  ! set them equal to the nearest end point value and issue a warning
    xval(1) = fval(1)

    if (mynode==0) then
      write(6,*) 'interp_ods: *** WARNING *** ODS value is fixed prior to the beginning of the available data. '
      write(6,*) 'min time (years) = ',ftime(1), ' for ', trim(strng)
    endif
    call xit("INTERP_ODS", -8)

  elseif (xtime > ftime(nt)) then
  ! For times later than the allowed range:
  ! set them equal to the nearest end point value and issue a warning
    xval(1) = fval(nt)

    if (mynode == 0) then
      write(6,*) 'interp_ods: *** WARNING *** ODS value is fixed beyond the end of the available data.'
      write(6,*) 'max time (years) =', ftime(nt), ' for ', trim(strng)
      call xit ("INTERP_ODS", -9)
    endif
  endif
  interp_ods = xval(1)
  
  end function interp_ods

!-------------------------------------------------------------------------------
  
end subroutine interp_ods_transient
