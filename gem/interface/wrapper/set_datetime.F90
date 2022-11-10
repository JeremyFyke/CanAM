!>\file
!>\brief Read time interpolated input data and set date and time.
!!
!! @author Routine author name(s)
!

 subroutine set_datetime (F_stepcount, F_dt)
   use phy_options, only: jdateo, &
                          lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                          issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                          run_start_s
   use solvar, only: solv, solvtimes, solvts, sv_nts
   use msizes
   use em_scenarios_defs, only : interp_ghgts
   use gem_wrapper_mod, only: gmt, ismon, mynode, phys_step_kount
   use agcm_types_mod, only : options => phys_options
   use times_mod, only : delt, kstart, iday, lday, mday, mdayt, ndays, nsecs, &
                         ktotal, incd, ifdiff, newrun
   use mu_jdate_mod, only: jdate_to_cmc, jdate_to_print, jdate_day_of_year, jdate_from_print
   use sdet_mod, only : sdet4

   !GEMDYN module - THIS NEEDS TO BE REMOVED AS IT RESULTS IN A CIRCULAR DEPENDENCY TO
   ! GEM
   !use out_mod, only : Out_dirname_S

   implicit none

   integer, intent(in) :: F_stepcount     !< Step kount incrementing from 0
   real,    intent(in) :: F_dt            !< Time step length (secs)

   integer(kind=8) :: jdatev, jdate_init
   character(len=15) :: datetime_s  ! Current date.time (YYYYMMDD.HHMMSS)
   logical :: lsday
   logical, save:: first_call_L = .true.
!   logical, save:: ctem_done_L = .true.
   real    :: rday
   integer :: err
   real*8, parameter :: sid = 86400d0
   real*8, parameter :: hid = 24d0
   real*8 :: hours, seconds, tmp_out
  !     * 8 byte variables to hold time in years info used by interpolation
   real*8 :: steps_per_year !<
   real*8 :: steps_this_year !<
   real*8 :: curr_time !<
   integer :: year,day,i
   integer, dimension(14), parameter :: mmd = [ 0, 16, 46, 75,106,136,167,197,228,259,289,320,350,365]
   integer, dimension(12), parameter :: lmd = [32, 60, 91,121,152,182,213,244,274,305,335,1]
   integer, dimension(12), parameter :: nmd = [31,28,31,30,31,30,31,31,30,31,30,31]

   integer :: isst
   logical :: ls3hr,lsst

   integer, dimension(12), parameter :: start_days_of_months = &
                                        [1,32,60,91,121,152,182,213,244,274,305,335]
#include "ctem_time.h"
   !
   !---------------------------------------------------------------
   !
   isst=2
   delt = F_dt

   seconds = dble(F_stepcount) * delt
   hours = seconds / 3600.
   ndays   = hours / 24.

   gmt     = mod(seconds, sid)
   nsecs   = int(gmt)

   steps_per_year = 31536000.0 / delt

  ! Retrieve the current Julian date, as well as the current dattime info (in form of YYYYMMDD.HHMMSS)
   jdatev = jdateo + F_stepcount * nint(delt)
   iday = jdate_day_of_year(jdatev) ! DO NOT ADD MU_JDATE_HALFDAY
   datetime_s = adjustl(jdate_to_print(jdatev))
   read(datetime_s(1:4), '(I4)') year
   read(datetime_s(5:6), '(I2)') month

   do i=1,13
      if (iday >= mmd(i) .and. iday < mmd(i+1)) mday=mmd(i+1)
   end do
   if (mday == 365) mday=16

   lday = lmd(month)

   mdayt = mday

   rday = float(iday) + gmt / sid
   call sdet4(month, rday)

   ! Set other (unused) times_mod values
   incd = 1
   ifdiff = 1
   ktotal = F_stepcount
   newrun = 1
   if (jdatev > jdateo) newrun = 0

!  * get land cover for first step of each job (current and next month).

!   if (ctem_done_L) then
      lndcvryr2 = year + lndcvr_offset ! year for which we want to get the land cover
      call ctem_init_gem(c_clim_time,lndcvryr2, month,year,iday,       &
                         lndcvrmod,lndcvr_offset)

!      ctem_done_L=.false.
!   end if
!     * update ctem interpolation variables if have reach new
!     * mid-month on final coupling step of day.

!   if (gmt == 0. .and.                               &
!        iday == start_days_of_months(month)+14 .and. &
!        lndcvrmod == 12345) then
!      call getctemf_gem (c_clim_time,lndcvryr1,month,iday,lndcvryr2)
!   end if

   if (options%with_solvar) then
!
!     * interpolate solar constant variability to current time step.
!
      steps_this_year=mod(F_stepcount,nint(steps_per_year))
      curr_time = year + steps_this_year/steps_per_year
      call tsint(solv,curr_time,solvtimes,solvts,12,12,sv_nts)
   end if
!

   if (first_call_L) then
    ! Set the initial physics step count
    ! TODO: Below assumes an initialization run, which starts with phys_step_kount=0,
    !       needs to make provision for non-initialization run.
      jdate_init = jdate_from_print(run_start_s)
      phys_step_kount = int(jdatev - jdate_init) / nint(delt)
      kstart = phys_step_kount
      if (mynode == 0) write (*, *) 'Initial physics step count = ', phys_step_kount

      icsw   =max(1,nint( icsw/delt))  ! 1 hour
      iclw   =max(1,nint( iclw/delt))  ! 1 hour
      isbeg  =max(1,nint( isbeg/delt)) ! 1 day
      isgg   =max(1,nint( isgg/delt))  ! 1/2 day
      israd  =max(1,nint( israd/delt)) ! 6 or 24 hrs output for gemlam cryj
      issp   =max(1,nint( issp/delt))  ! 1/2 day
      istr   =max(1,nint( istr/delt))  ! 1 day

      ! Save the TRACERS_INFO file is a suitable output directory
      ! TODO: using Out_dirname_S from out_mod is not functional in CMake due
      !       to a circular dependency
      !if (mynode == 0) then
      !   call system('mv TRACERS_INFO ' // trim(Out_dirname_S) // '/../')
      !end if

   else
      ! Increment physics step count
      phys_step_kount = phys_step_kount + 1
   endif

   call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                 issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                 isst,lsday,ls3hr,lsst,delt,ndays,nsecs)
!
!     * calculate monthly saving frequency for current timestep.
!
   ismon = nint( nmd(month)*sid/delt )

!      * Ensure GHG interpolation can be done at the beginning of restarts
   if (first_call_L) then
      lsday = .true.
      rday = floor(rday)
   end if

   if (interp_ghgts .and. lsday) then
        !--- Interpolate GHG scenario values to the current time
      curr_time = year+rday/365.     ! change this when have info!!!
      call interp_ghg_scenario2(curr_time, F_stepcount, mynode)
   end if

   first_call_L = .false.

   if (lclw) lcsw=.true.
    !
    !---------------------------------------------------------------
    !
   return
 end subroutine set_datetime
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
