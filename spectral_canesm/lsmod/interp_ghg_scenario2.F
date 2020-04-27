#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      subroutine INTERP_GHG_SCENARIO2(at_time, kount, mynode)
c***********************************************************************
c Interpolate GHG scenario values to the current time
c
c Input
c   real*8 at_time   ...time in years at which to interpolate
c   integer*4 mynode ...mpi node (used to restrict I/O to node 0)
c
c Duo Yang      ... Apr 18,2019. Add an optional section "co2_rev1ppy"
c Mike Lazare   ... Jun 30,2015. Add back in cpp optional sections
c                                for "co2_x2", "co2_x4", "co2_x8"
c                                and "co2_1ppyr", which were
c                                inadventantly deleted in going from
c                                interp_ghg_scenario (gcm16) to
c                                interp_ghg_scenario2 (gcm17).
c Larry Solheim ... Jun 23,2013. Add interpolation of RCP6 and use
c                                revised module "ghgts2_defs".
c Larry Solheim  ...Jul 15,2009. Initial version interp_ghg_scenario.
c***********************************************************************
      use ghgts2_defs

      implicit none

      !--- Input
      real*8 :: at_time		!<Variable description\f$[units]\f$
      integer :: kount		!<Variable description\f$[units]\f$
      integer*4 :: mynode	!<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

      !--- Local

      !--- ghg_vals ...An array of length 7 which will contain
      !---             the GHG values interpolated to at_time
      !---     ghg_vals(1) = CO2
      !---     ghg_vals(2) = CH4
      !---     ghg_vals(3) = N2O
      !---     ghg_vals(4) = CFC11
      !---     ghg_vals(5) = CFC12
      !---     ghg_vals(6) = CFC113
      !---     ghg_vals(7) = CFC114
      real :: ghg_vals(7)

      integer :: year, mon, day
      real :: delta_time
      real*8 :: year8, day8, run_start_time

      !--- number of days since Jan 1 0:0:0 to the start of each month
      real*8, parameter, dimension(12) :: som =
     &  (/   0.d0,  31.d0,  59.d0,  90.d0, 120.d0, 151.d0,
     &     181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /)

      !--- number of days since Jan 1 0:0:0 to the end of each month
      real*8, parameter, dimension(12) :: eom =
     &  (/  31.d0,  59.d0,  90.d0, 120.d0, 151.d0, 181.d0,
     &     212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /)

      !--- GHG constants used by the radiation
      real :: solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,
     &        f12_ppm, f113_ppm, f114_ppm
      common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,
     &                f12_ppm, f113_ppm, f114_ppm
c-----------------------------------------------------------------------

      !--- Interpolate CO2
      call interp_ghg_mode(ghg_vals(1),at_time,
     &                     co2_scn_mode,'CO2',mynode)

      !--- Interpolate CH4
      call interp_ghg_mode(ghg_vals(2),at_time,
     &                     ch4_scn_mode,'CH4',mynode)

      !--- Interpolate N2O
      call interp_ghg_mode(ghg_vals(3),at_time,
     &                     n2o_scn_mode,'N2O',mynode)

      !--- Interpolate F11
      call interp_ghg_mode(ghg_vals(4),at_time,
     &                     f11_scn_mode,'F11',mynode)

      !--- Interpolate F12
      call interp_ghg_mode(ghg_vals(5),at_time,
     &                     f12_scn_mode,'F12',mynode)

      !--- Interpolate F113
      call interp_ghg_mode(ghg_vals(6),at_time,
     &                     f113_scn_mode,'F113',mynode)

      !--- Interpolate F114
      call interp_ghg_mode(ghg_vals(7),at_time,
     &                     f114_scn_mode,'F114',mynode)

      !--- Update radcon common and mixing ratios in trace common
      co2_ppm =ghg_vals(1)
      ch4_ppm =ghg_vals(2)
      n2o_ppm =ghg_vals(3)
      f11_ppm =ghg_vals(4)
      f12_ppm =ghg_vals(5)
      f113_ppm=ghg_vals(6)
      f114_ppm=ghg_vals(7)

#if defined co2_x0d5
      !--- Apply instanteous 0.5XCO2.
      co2_ppm = 0.5*co2_ppm
#endif

#if defined co2_x2
      !--- Apply instanteous 2XCO2.
      co2_ppm = 2.*co2_ppm
#endif

#if defined co2_x4
      !--- Apply instanteous 4XCO2.
      co2_ppm = 4.*co2_ppm
#endif

#if defined co2_x8
      !--- Apply instanteous 8XCO2.
      co2_ppm = 8.*co2_ppm
#endif

#ifdef co2_1ppy
      if (co2_scn_mode.gt.0) then
        !--- co2_scn_mode is assumed to be of the form YYYYMMDD
        year = co2_scn_mode/10000
        mon  = (co2_scn_mode - 10000*year)/100
        day  = co2_scn_mode - 10000*year - 100*mon
        if (mon.lt.1 .or. mon.gt.12) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Month is out of range.'
          call xit("INTERP_GHG_SCENARIO",-3)
        endif
        if (day.lt.1 .or. day.gt.nint(eom(mon)-som(mon))) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Day is out of range.'
          call xit("INTERP_GHG_SCENARIO",-4)
        endif
        year8 = dble(year)
        !--- Interpolate to the start of the specified day
        day8  = dble(day)-1.d0
        run_start_time = year8 + (som(mon) + day8)/365.d0
      else
        write(6,*)'Cannot define co2_1ppy with ghg_co2=',co2_scn_mode
        call xit("INTERP_GHG_SCENARIO",-5)
      endif

      !--- Number of years since the start of the run
      delta_time = at_time - run_start_time

      !--- One percent per year increase in CO2
      co2_ppm = co2_ppm*(1.01**delta_time)
#endif

#ifdef co2_rev1ppy
      if (co2_scn_mode.gt.0) then
        !--- co2_scn_mode is assumed to be of the form YYYYMMDD
        year = co2_scn_mode/10000
        mon  = (co2_scn_mode - 10000*year)/100
        day  = co2_scn_mode - 10000*year - 100*mon
        if (mon.lt.1 .or. mon.gt.12) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Month is out of range.'
          call xit("INTERP_GHG_SCENARIO",-6)
        endif
        if (day.lt.1 .or. day.gt.nint(eom(mon)-som(mon))) then
          write(6,'(a)')'INTERP_GHG_SCENARIO: Day is out of range.'
          call xit("INTERP_GHG_SCENARIO",-7)
        endif
        year8 = dble(year)
        !--- Interpolate to the start of the specified day
        day8  = dble(day)-1.d0
        run_start_time = year8 + (som(mon) + day8)/365.d0
      else
        write(6,*)'Cannot define co2_rev1ppy with ghg_co2=',co2_scn_mode
        call xit("INTERP_GHG_SCENARIO",-8)
      endif

      !--- Number of years since the start of the run
      delta_time = at_time - run_start_time

      !--- One percent per year decrease in CO2 relative to 1137 ppm 
      !--- and then keep at 284.317 ppm once reached.
      co2_ppm = max ( 284.317*1.e-6, 1137.*1.e-6*( 0.99**delta_time ) )
#endif

      call set_mmr(co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm,
     &             f113_ppm, f114_ppm)

      if (mynode.eq.0) then
        write(6,*)' '
        write(6,*)'INTERP_GHG_SCENARIO: Interpolating GHG values. ',
     &            '  KOUNT = ',kount,
     &            '  CURR_TIME (years) = ',at_time
        write(6,101)ghg_vals(1:7)
101     format(" CO2=",1PE12.4,"   CH4=",E12.4,"   N2O=",E12.4,
     &         "   F11=",E12.4,"   F12=",E12.4,
     &         "   F113=",E12.4,"   F114=",E12.4)
        write(6,*)' '
        call flush(6)
      endif

      contains

        subroutine interp_ghg_mode(val,at_time,scn_mode,gname,mynode)
        !--- Interpolate a GHG according to the value of scn_mode

          use ghgts2_defs

          implicit none

          !--- Input
          real*8 :: at_time      !--- time in years at which to interpolate
          integer :: scn_mode    !--- mode flag
          character*(*) :: gname !--- name of GHG (e.g. CO2,CH4,...)
          integer*4 :: mynode    !--- mpi node (used to restrict I/O)

          !--- Output
          real :: val  !--- GHG value

          !--- Local
          integer :: year, mon, day
          real*8 :: year8, day8, xtime, xtime1

          !--- number of days since Jan 1 0:0:0 to the start of each month
          real*8, parameter, dimension(12) :: som =
     &      (/   0.d0,  31.d0,  59.d0,  90.d0, 120.d0, 151.d0,
     &         181.d0, 212.d0, 243.d0, 273.d0, 304.d0, 334.d0 /)

          !--- number of days since Jan 1 0:0:0 to the end of each month
          real*8, parameter, dimension(12) :: eom =
     &      (/  31.d0,  59.d0,  90.d0, 120.d0, 151.d0, 181.d0,
     &         212.d0, 243.d0, 273.d0, 304.d0, 334.d0, 365.d0 /)
          !-------------------------------------------------------------

          if (scn_mode.eq.0) then
            !--- The GHG is set to a default value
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
                write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> '
     &            ,trim(gname),' <-- input.'
                call xit("INTERP_GHG_MODE",-1)
            end select
            return
          endif

          !--- Determine the appropriate time given the "mode"
          !--- and assign it to xtime
          if (scn_mode.gt.0) then
            !--- Use a single scenario value
            !--- scn_mode is assumed to be of the form YYYYMMDD
            year = scn_mode/10000
            mon  = (scn_mode - 10000*year)/100
            day  = scn_mode - 10000*year - 100*mon
            if (mon.lt.1 .or. mon.gt.12) then
              write(6,'(a)')'INTERP_GHG_MODE: Month is out of range.'
              call xit("INTERP_GHG_MODE",-1)
            endif
            if (day.lt.1 .or. day.gt.nint(eom(mon)-som(mon))) then
              write(6,'(a)')'INTERP_GHG_MODE: Day is out of range.'
              call xit("INTERP_GHG_MODE",-2)
            endif
            year8 = dble(year)
            !--- Interpolate to the middle of the specified day
            day8  = dble(day)-0.5d0
            xtime = year8 + (som(mon) + day8)/365.d0
          else
            if (scn_mode.eq.-12) then
              !--- Perpetually repeat the first 12 months of data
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
                  write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> '
     &              ,trim(gname),' <-- input.'
                  call xit("INTERP_GHG_MODE",-3)
              end select
              !--- xtime1 is the first time in the time series. If the
              !--- time series does not start at the beginning of a
              !--- year then this will not work as expected.
              xtime = xtime1 + at_time - int(at_time)
            else if (scn_mode.lt.-99) then
              !--- Perpetually repeat the 12 months of data starting from
              !--- the beginning of a particular year
              !--- scn_mode is assumed to be of the form -YYYYMM
              !--- however, the "MM" part is ignored. The 6 digit format
              !--- is required to distinguish this mode.
              year = abs(scn_mode)/100
              if (year.le.0) then
                write(6,'(a)')'INTERP_GHG_MODE: Year is out of range.'
                call xit("INTERP_GHG_MODE",-4)
              endif
              year8 = dble(year)
              xtime = year8 + at_time - int(at_time)
            else
              !--- Interpolate to at_time
              xtime = at_time
            endif
          endif

          !--- Interpolate to xtime using the appropriate GHG time series
          select case (trim(adjustl(gname)))
            case ('CO2')
              val = interp_ghg(xtime,n_co2_scn,
     &                co2_scn,co2_scn_time,'CO2',mynode)
            case ('CH4')
              val = interp_ghg(xtime,n_ch4_scn,
     &                ch4_scn,ch4_scn_time,'CH4',mynode)
            case ('N2O')
              val = interp_ghg(xtime,n_n2o_scn,
     &                n2o_scn,n2o_scn_time,'N2O',mynode)
            case ('F11')
              val = interp_ghg(xtime,n_f11_scn,
     &                f11_scn,f11_scn_time,'F11',mynode)
            case ('F12')
              val = interp_ghg(xtime,n_f12_scn,
     &                f12_scn,f12_scn_time,'F12',mynode)
            case ('F113')
              val = interp_ghg(xtime,n_f113_scn,
     &                f113_scn,f113_scn_time,'F113',mynode)
            case ('F114')
              val = interp_ghg(xtime,n_f114_scn,
     &                f114_scn,f114_scn_time,'F114',mynode)
            case default
              write(6,'(3a)')'INTERP_GHG_MODE: Invalid name  --> '
     &          ,trim(gname),' <-- input.'
              call xit("INTERP_GHG_MODE",-1)
          end select

        end subroutine interp_ghg_mode

        real function interp_ghg(xtime,nt,fval,ftime,strng,mynode)

          implicit none

          !--- Input
          real*8  :: xtime     !--- time in years at which to interpolate
          integer :: nt        !--- length of input arrays
          real    :: fval(nt)  !--- function values
          real*8  :: ftime(nt) !--- time in years of function values
          character*(*) :: strng
          integer*4 :: mynode  !--- mpi node (used to restrict I/O)

          !--- Local/Output
          real :: xval         !--- function value interpolated at xtime
          !-------------------------------------------------------------

          if (nt.le.0) then
            write(6,'(2a)')
     &      'INTERP_GHG: No function values available for ',trim(strng)
            call xit("INTERP_GHG",-1)
          endif
          if (xtime.ge.ftime(1) .and. xtime.le.ftime(nt)) then
            !--- Interpolate to xtime
            call tsint(xval,xtime,ftime,fval,1,1,nt)
          else if (xtime .lt. ftime(1)) then
            !--- For times out of range set equal to the nearest
            !--- end point value and issue a warning
            xval = fval(1)
            if (mynode.eq.0) then
              write(6,*)'INTERP_GHG: *** WARNING *** GHG value fixed ',
     &                  'prior to the beginning of available data. ',
     &                  ' min time (years) =',ftime(1),
     &                  ' for ',trim(strng)
            endif
            call xit("INTERP_GHG",-2)
          else if (xtime .gt. ftime(nt)) then
            !--- For times out of range set equal to the nearest
            !--- end point value and issue a warning
            xval = fval(nt)
            if (mynode.eq.0) then
              write(6,*)'INTERP_GHG: *** WARNING *** GHG value fixed ',
     &                  'beyond the end of available data. ',
     &                  ' max time (years) =',ftime(nt),
     &                  ' for ',trim(strng)
            call xit("INTERP_GHG",-3)
            endif
          endif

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
