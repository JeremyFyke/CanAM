#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine interp_ghg_scenario2(at_time, kount, mynode)
  !***********************************************************************
  ! interpolate ghg scenario values to the current time
  !
  ! input
  !   real*8 :: at_time   ...time in years at which to interpolate
  !   integer*4 :: mynode ...mpi node (used to restrict i/o to node 0)
  !
  ! duo yang      ... apr 18,2019. add an optional section "co2_rev1ppy"
  ! mike lazare   ... jun 30,2015. add back in cpp optional sections
  !                                for "co2_x2", "co2_x4", "co2_x8"
  !                                and "co2_1ppyr", which were
  !                                inadventantly deleted in going from
  !                                interp_ghg_scenario (gcm16) to
  !                                interp_ghg_scenario2 (gcm17).
  ! larry solheim ... jun 23,2013. add interpolation of rcp6 and use
  !                                revised module "ghgts2_defs".
  ! larry solheim  ...jul 15,2009. initial version interp_ghg_scenario.
  !***********************************************************************
  use ghgts_defs
  use em_scenarios_defs, only: ghg_co2_scn_mode, ghg_ch4_scn_mode,  &
                               ghg_n2o_scn_mode, ghg_f11_scn_mode,  &
                               ghg_f12_scn_mode, ghg_f113_scn_mode, &
                               ghg_f114_scn_mode

  implicit none

  !--- input
  real*8, intent(in) :: at_time !< Variable description\f$[units]\f$
  integer, intent(in) :: kount   !< Current model timestep \f$[unitless]\f$
  integer*4, intent(in) :: mynode !< Variable description\f$[units]\f$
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

  !--- ghg_vals ...an array of length 7 which will contain
  !---             the ghg values interpolated to at_time
  !---     ghg_vals(1) = co2
  !---     ghg_vals(2) = ch4
  !---     ghg_vals(3) = n2o
  !---     ghg_vals(4) = cfc11
  !---     ghg_vals(5) = cfc12
  !---     ghg_vals(6) = cfc113
  !---     ghg_vals(7) = cfc114
  real, dimension(7) :: ghg_vals !<

  integer :: year !<
  integer :: mon !<
  integer :: day !<
  real :: delta_time !<
  real*8 :: year8 !<
  real*8 :: day8 !<
  real*8 :: run_start_time !<

  !--- number of days since jan 10:0:0 to the start of each month
  real*8, parameter, dimension(12) :: som = (/   0.d0,  31.d0,  59.d0,  90.d0, &
    120.d0, 151.d0, 181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /) !<

  !--- number of days since jan 10:0:0 to the end of each month
  real*8, parameter, dimension(12) :: eom = (/  31.d0,  59.d0,  90.d0, 120.d0, &
    151.d0, 181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /) !<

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

  !--- interpolate co2
  call interp_ghg_mode(ghg_vals(1),at_time, &
                           ghg_co2_scn_mode,'CO2',mynode)

  !--- interpolate ch4
  call interp_ghg_mode(ghg_vals(2),at_time, &
                           ghg_ch4_scn_mode,'CH4',mynode)

  !--- interpolate n2o
  call interp_ghg_mode(ghg_vals(3),at_time, &
                           ghg_n2o_scn_mode,'N2O',mynode)

  !--- interpolate f11
  call interp_ghg_mode(ghg_vals(4),at_time, &
                           ghg_f11_scn_mode,'F11',mynode)

  !--- interpolate f12
  call interp_ghg_mode(ghg_vals(5),at_time, &
                           ghg_f12_scn_mode,'F12',mynode)

  !--- interpolate f113
  call interp_ghg_mode(ghg_vals(6),at_time, &
                           ghg_f113_scn_mode,'F113',mynode)

  !--- interpolate f114
  call interp_ghg_mode(ghg_vals(7),at_time, &
                           ghg_f114_scn_mode,'F114',mynode)

  !--- update radcon common and mixing ratios in trace common
  co2_ppm =ghg_vals(1)
  ch4_ppm =ghg_vals(2)
  n2o_ppm =ghg_vals(3)
  f11_ppm =ghg_vals(4)
  f12_ppm =ghg_vals(5)
  f113_ppm=ghg_vals(6)
  f114_ppm=ghg_vals(7)

#if defined co2_x0d5
      !--- apply instanteous 0.5xco2.
      co2_ppm = 0.5*co2_ppm
#endif

#if defined co2_x2
      !--- apply instanteous 2xco2.
      co2_ppm = 2.*co2_ppm
#endif

#if defined co2_x4
      !--- apply instanteous 4xco2.
      co2_ppm = 4.*co2_ppm
#endif

#if defined co2_x8
      !--- apply instanteous 8xco2.
      co2_ppm = 8.*co2_ppm
#endif

#ifdef co2_1ppy
      if (ghg_co2_scn_mode>0) then
        !--- ghg_co2_scn_mode is assumed to be of the form yyyymmdd
        year = ghg_co2_scn_mode/10000
        mon  = (ghg_co2_scn_mode - 10000*year)/100
        day  = ghg_co2_scn_mode - 10000*year - 100*mon
        if (mon<1 .or. mon>12) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Month is out of range.'
          call xit("INTERP_GHG_SCENARIO",-3)
        end if
        if (day<1 .or. day>nint(eom(mon)-som(mon))) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Day is out of range.'
          call xit("INTERP_GHG_SCENARIO",-4)
        end if
        year8 = dble(year)
        !--- interpolate to the start of the specified day
        day8  = dble(day)-1.d0
        run_start_time = year8 + (som(mon) + day8)/365.d0
      else
        write(6,*)'Cannot define co2_1ppy with ghg_co2=',ghg_co2_scn_mode
        call xit("INTERP_GHG_SCENARIO",-5)
      end if

      !--- number of years since the start of the run
      delta_time = at_time - run_start_time

      !--- one percent per year increase in co2
      co2_ppm = co2_ppm*(1.01**delta_time)
#endif

#ifdef co2_rev1ppy
      if (ghg_co2_scn_mode>0) then
        !--- ghg_co2_scn_mode is assumed to be of the form yyyymmdd
        year = ghg_co2_scn_mode/10000
        mon  = (ghg_co2_scn_mode - 10000*year)/100
        day  = ghg_co2_scn_mode - 10000*year - 100*mon
        if (mon<1 .or. mon>12) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Month is out of range.'
          call xit("INTERP_GHG_SCENARIO",-6)
        end if
        if (day<1 .or. day>nint(eom(mon)-som(mon))) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Day is out of range.'
          call xit("INTERP_GHG_SCENARIO",-7)
        end if
        year8 = dble(year)
        !--- interpolate to the start of the specified day
        day8  = dble(day)-1.d0
        run_start_time = year8 + (som(mon) + day8)/365.d0
      else
        write(6,*)'Cannot define co2_rev1ppy with ghg_co2=',ghg_co2_scn_mode
        call xit("INTERP_GHG_SCENARIO",-8)
      end if

      !--- number of years since the start of the run
      delta_time = at_time - run_start_time

      !--- one percent per year decrease in co2 relative to 1137 ppm
      !--- and then keep at 284.317 ppm once reached.
      co2_ppm = max ( 284.317*1.e-6, 1137.*1.e-6*( 0.99**delta_time) )
#endif

  call set_mmr(co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                   f113_ppm, f114_ppm)

  if (mynode==0) then
    write(6,*)' '
    write(6,*)'INTERP_GHG_SCENARIO: Interpolating GHG values. ', &
             '  KOUNT = ',kount, &
             '  CURR_TIME (years) = ',at_time
    write(6,101)ghg_vals(1:7)
101 format(" CO2=",1pe12.4,"   CH4=",e12.4,"   N2O=",e12.4, &
          "   F11=",e12.4,"   F12=",e12.4, &
          "   F113=",e12.4,"   F114=",e12.4)
    write(6,*)' '
    call flush(6)
  end if

contains

  subroutine interp_ghg_mode(val,at_time,scn_mode,gname,mynode)
    !--- interpolate a ghg according to the value of scn_mode

    use ghgts_defs

    implicit none

    !--- input
    real*8, intent(in) :: at_time !--- time in years at which to interpolate
    integer, intent(in) :: scn_mode !--- mode flag
    character*(*), intent(in) :: gname !--- name of ghg (e.g. co2,ch4,...)
    integer*4, intent(in) :: mynode !--- mpi node (used to restrict i/o)

    !--- output
    real, intent(inout) :: val !--- ghg value

    !--- local
    integer :: year !<
    integer :: mon !<
    integer :: day !<
    real*8 :: year8 !<
    real*8 :: day8 !<
    real*8 :: xtime !<
    real*8 :: xtime1 !<

    !--- number of days since jan 10:0:0 to the start of each month
    real*8, parameter, dimension(12) :: som =(/   0.d0,  31.d0,  59.d0,  90.d0, &
      120.d0, 151.d0,181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /) !<

    !--- number of days since jan 10:0:0 to the end of each month
    real*8, parameter, dimension(12) :: eom =(/  31.d0,  59.d0,  90.d0, 120.d0, &
      151.d0, 181.d0,212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /) !<
    !-------------------------------------------------------------

    if (scn_mode==0) then
      !--- the ghg is set to a default value
      select case (trim(adjustl(gname)))
      case ('CO2')
        val = co2_scn_default
      case ('CH4')
        val = ch4_scn_default
      case ('N2O')
        val = n2o_scn_default
      case ('F11')
        val = f11_scn_default
      case ('F12')
        val = f12_scn_default
      case ('F113')
        val = f113_scn_default
      case ('F114')
        val = f114_scn_default
      case default
        write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> ' &
             ,trim(gname),' <-- input.'
        call xit("INTERP_GHG_MODE",-1)
      end select
      return
    end if

    !--- determine the appropriate time given the "mode"
    !--- and assign it to xtime
    if (scn_mode>0) then
      !--- use a single scenario value
      !--- scn_mode is assumed to be of the form yyyymmdd
      year = scn_mode/10000
      mon  = (scn_mode - 10000*year)/100
      day  = scn_mode - 10000*year - 100*mon
      if (mon<1 .or. mon>12) then
        write(6,'(a)')'INTERP_GHG_MODE: Month is out of range.'
        call xit("INTERP_GHG_MODE",-1)
      end if
      if (day<1 .or. day>nint(eom(mon)-som(mon))) then
        write(6,'(a)')'INTERP_GHG_MODE: Day is out of range.'
        call xit("INTERP_GHG_MODE",-2)
      end if
      year8 = dble(year)
      !--- interpolate to the middle of the specified day
      day8  = dble(day)-0.5d0
      xtime = year8 + (som(mon) + day8)/365.d0
    else
      if (scn_mode==-12) then
        !--- perpetually repeat the first 12 months of data
        select case (trim(adjustl(gname)))
        case ('CO2')
          xtime1 =  co2_scn_time(1)
        case ('CH4')
          xtime1 =  ch4_scn_time(1)
        case ('N2O')
          xtime1 =  n2o_scn_time(1)
        case ('F11')
          xtime1 =  f11_scn_time(1)
        case ('F12')
          xtime1 =  f12_scn_time(1)
        case ('F113')
          xtime1 = f113_scn_time(1)
        case ('F114')
          xtime1 = f114_scn_time(1)
        case default
          write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> ' &
               ,trim(gname),' <-- input.'
          call xit("INTERP_GHG_MODE",-3)
        end select
        !--- xtime1 is the first time in the time series. if the
        !--- time series does not start at the beginning of a
        !--- year then this will not work as expected.
        xtime = xtime1 + at_time - int(at_time)
      else if (scn_mode<-99) then
        !--- perpetually repeat the 12 months of data starting from
        !--- the beginning of a particular year
        !--- scn_mode is assumed to be of the form -yyyymm
        !--- however, the "MM" part is ignored. the 6 digit format
        !--- is required to distinguish this mode.
        year = abs(scn_mode)/100
        if (year<=0) then
          write(6,'(a)')'INTERP_GHG_MODE: Year is out of range.'
          call xit("INTERP_GHG_MODE",-4)
        end if
        year8 = dble(year)
        xtime = year8 + at_time - int(at_time)
      else
        !--- interpolate to at_time
        xtime = at_time
      end if
    end if

    !--- interpolate to xtime using the appropriate ghg time series
    select case (trim(adjustl(gname)))
    case ('CO2')
      val = interp_ghg(xtime,n_co2_scn, &
                    co2_scn,co2_scn_time,'CO2',mynode)
    case ('CH4')
      val = interp_ghg(xtime,n_ch4_scn, &
                    ch4_scn,ch4_scn_time,'CH4',mynode)
    case ('N2O')
      val = interp_ghg(xtime,n_n2o_scn, &
                    n2o_scn,n2o_scn_time,'N2O',mynode)
    case ('F11')
      val = interp_ghg(xtime,n_f11_scn, &
                    f11_scn,f11_scn_time,'F11',mynode)
    case ('F12')
      val = interp_ghg(xtime,n_f12_scn, &
                    f12_scn,f12_scn_time,'F12',mynode)
    case ('F113')
      val = interp_ghg(xtime,n_f113_scn, &
                    f113_scn,f113_scn_time,'F113',mynode)
    case ('F114')
      val = interp_ghg(xtime,n_f114_scn, &
                    f114_scn,f114_scn_time,'F114',mynode)
    case default
      write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> ' &
           ,trim(gname),' <-- input.'
      call xit("INTERP_GHG_MODE",-1)
    end select

  end subroutine interp_ghg_mode

  real function interp_ghg(xtime,nt,fval,ftime,strng,mynode)

    implicit none

    !--- input
    real*8  :: xtime !--- time in years at which to interpolate
    integer :: nt !--- length of input arrays
    real, dimension(nt) :: fval !--- function values
    real*8  , dimension(nt) :: ftime !--- time in years of function values
    character*(*) :: strng !<
    integer*4 :: mynode !--- mpi node (used to restrict i/o)

    !--- local/output
    real :: xval !--- function value interpolated at xtime
    !-------------------------------------------------------------

    if (nt<=0) then
      write(6,'(2a)') &
       'INTERP_GHG: No function values available for ',trim(strng)
      call xit("INTERP_GHG",-1)
    end if
    if (xtime>=ftime(1) .and. xtime<=ftime(nt)) then
      !--- interpolate to xtime
      call tsint(xval,xtime,ftime,fval,1,1,nt)
    else if (xtime < ftime(1)) then
      !--- for times out of range set equal to the nearest
      !--- end point value and issue a warning
      xval = fval(1)
      if (mynode==0) then
        write(6,*)'INTERP_GHG: *** WARNING *** GHG value fixed ', &
                   'prior to the beginning of available data. ', &
                   ' min time (years) =',ftime(1), &
                   ' for ',trim(strng)
      end if
      call xit("INTERP_GHG",-2)
    else if (xtime > ftime(nt)) then
      !--- for times out of range set equal to the nearest
      !--- end point value and issue a warning
      xval = fval(nt)
      if (mynode==0) then
        write(6,*)'INTERP_GHG: *** WARNING *** GHG value fixed ', &
                   'beyond the end of available data. ', &
                   ' max time (years) =',ftime(nt), &
                   ' for ',trim(strng)
        call xit("INTERP_GHG",-3)
      end if
    end if

    interp_ghg = xval

  end function interp_ghg

end subroutine interp_ghg_scenario2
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
