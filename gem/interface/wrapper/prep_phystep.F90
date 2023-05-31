!>\file
!>\brief Read time interpolated input data and set date and time.
!!
!! @author Routine author name(s)
!

 subroutine prep_phystep(F_basedir_S, F_basename_S, F_stepcount, F_dt, inputobj, nbvar_input)
   use phy_options,       only: jdateo, run_start_s, cplocn_l
   use solvar,            only: solv, solvtimes, solvts, sv_nts
   use msizes,            only: lndcvrmod
   use ctem_time,         only: c_clim_time, month, lndcvryr2
   use intervals
   use sdet_mod,          only: sdet4
   use em_scenarios_defs, only: interp_ghgts
   use agcm_types_mod,    only: options => phys_options
   use agcm_types_mod,    only: diag_options => phys_diag
   use times_mod,         only: delt, kstart, iday, lday, mday, mdayt, ndays, nsecs, &
                                ktotal, incd, ifdiff, newrun, gmt, kount, stepsm,    &
                                mid_month_days
   use phys_consts,       only: daylnt
   use phy_get_field_mod, only: phy_get_field
   use mu_jdate_mod,      only: jdate_to_cmc, jdate_to_print, jdate_day_of_year, jdate_from_print
   use inputio_mod,       only: inputio_t, inputio_add, inputio_nbvar
   use rpn_comm_itf_mod,  only: RPN_COMM_GRID
   use wb_itf_mod,        only: WB_OK, wb_get

   implicit none

   integer, intent(in) :: F_stepcount     !< Step count incrementing from 0
   real,    intent(in) :: F_dt            !< Time step length (secs)
   type(inputio_t), intent(inout) :: inputobj
   integer(kind=4), intent(inout) :: nbvar_input
   character(len=*), intent(in) :: F_basedir_S      !- base path for input data file
   character(len=*), intent(in) :: F_basename_S     !- name of geophys file

   integer(kind=8) :: jdatev, jdate_init
   character(len=15) :: datetime_s  ! Current date.time (YYYYMMDD.HHMMSS)
   logical, save:: first_call_L = .true.
   real   :: fmday
   real   :: rday
   real*8, parameter :: hid = 24.0d0
   real*8 :: hours, seconds
  !     * 8 byte variables to hold time in years info used by interpolation
   real*8 :: steps_per_year !<
   real*8 :: steps_this_year !<
   real*8 :: curr_time !<
   integer :: ii
   integer :: istat
   integer :: mynode
   integer :: year
   integer, dimension(12), parameter :: lmd = [32, 60, 91,121,152,182,213,244,274,305,335,1]
   integer, dimension(12), parameter :: nmd = [31,28,31,30,31,30,31,31,30,31,30,31]

   integer :: iscosp

   integer :: F_istat
   logical :: Grd_yinyang_L
   integer, parameter :: F_nvars = 14
   character(len=4), dimension(F_nvars) :: F_field_lbls
   character(len=7), dimension(F_nvars) :: F_bus_names
   character(len=128) :: incfg_S, freq_S
   !
   istat = 0

   call rpn_comm_rank(RPN_COMM_GRID, mynode, istat)

   !---------------------------------------------------------------
   !* Section 1: Date, time and interval settings
   !---------------------------------------------------------------
   !
   isst = 2
   delt = F_dt

   seconds = dble(F_stepcount) * dble(delt)
   hours = seconds / 3600.d0
   ndays   = nint(hours / hid)

   gmt     = real(mod(seconds, dble(daylnt)))
   nsecs   = int(gmt)

  ! Retrieve the current Julian date, as well as the current dattime info (in form of YYYYMMDD.HHMMSS)
   jdatev = jdateo + F_stepcount * nint(delt)
   iday = jdate_day_of_year(jdatev) ! DO NOT ADD MU_JDATE_HALFDAY
   datetime_s = adjustl(jdate_to_print(jdatev))
   read(datetime_s(1:4), '(I4)') year
   read(datetime_s(5:6), '(I2)') month

   do ii = 1, 13
      if (iday >= mid_month_days(ii) .and. iday < mid_month_days(ii + 1)) &
         mday = mid_month_days(ii + 1)
   end do
   if (mday == 365) mday=16

   lday = lmd(month)

   mdayt = mday

   rday = float(iday) + gmt / daylnt
   call sdet4(month, rday)
   !
   !--------------------------------------------------------------------
   !     * compute the number of timesteps from here to mdayt.
   !
   fmday = real(mdayt)
   if (fmday < rday) fmday = fmday + 365.
   stepsm = (fmday - rday) * daylnt / delt

   ! Set other (unused) times_mod values
   incd = 1
   ifdiff = 1
   ktotal = F_stepcount
   newrun = 1
   if (jdatev > jdateo) newrun = 0

   if (first_call_L) then
    ! Set the initial physics step count
      jdate_init = jdate_from_print(run_start_s)
      kstart = int(jdatev - jdate_init) / nint(delt)
      kount = kstart
      if (mynode == 0) write (*, *) 'Initial physics step count = ', kount

      ! Convert from units of seconds to unit of model time-step
      icsw  = max(1,nint(icsw / delt))  ! 1 hour
      iclw  = max(1,nint(iclw / delt))  ! 1 hour
      isbeg = max(1,nint(isbeg / delt)) ! 1 day
      israd = max(1,nint(israd / delt)) ! 6 or 24 hrs output for gemlam cryj
      lsrad_prev = .true.
      lsbeg_prev = .true.
      lsday_prev = .true.

   else
      ! Increment physics step count
      kount = kount + 1

      ! Save the state of selected interval switches in the previous model time-step
      ! before the call to saving9
      lsrad_prev = (lclw .or. lcsw)
      lsbeg_prev = lsbeg
      lsday_prev = lsday
   end if
!
   if (diag_options%use_cosp) then
      iscosp = icsw
   else
      iscosp = 0
   end if
   call saving9(iscosp)
   if (lclw) lcsw = .true.
   !
   ! * calculate monthly saving frequency for current timestep.
   ismon = nint(nmd(month) * daylnt / delt)
   !
   !---------------------------------------------------------------
   !* Section 2: Runtime physics input table manipulation
   !---------------------------------------------------------------
   !
   if (first_call_L) then
      ! Add SST, sea ice mass/concentration to the physics input list if not in coupled mode
      if (.not. cplocn_l) then
         incfg_S = '(prep_phystep) Adding SST, sea ice mass/concentration to the input list'
         if (mynode == 0) write(*, *) trim(incfg_S)
         incfg_S = 'freq=hour,0,24; search=MINPUT; hinterp=linear; tinterp=linear;'
         istat = min(inputio_add(inputobj%cfg, 'in=GT  ; ' // trim(incfg_S)), istat)
         istat = min(inputio_add(inputobj%cfg, 'in=SIC ; ' // trim(incfg_S)), istat)
         istat = min(inputio_add(inputobj%cfg, 'in=SICN; ' // trim(incfg_S)), istat)
      end if

      ! Add land cover fractions to the physics input list
      if (lndcvrmod == 12345) then
         incfg_S = '(prep_phystep) Adding land cover fractions to the input list'
         if (mynode == 0) write(*, *) trim(incfg_S)
         freq_S = 'freq=week,0,2; '
         incfg_S = 'search=MINPUT; hinterp=linear; tinterp=next; levels= 1,9;'
         istat = min(inputio_add(inputobj%cfg, 'in=FRAC; ' // trim(freq_S) // trim(incfg_S)), istat)
      end if

      ! Add lake nudging input reference data to the physics input list
      if (options%relax_lake > 0) then
         incfg_S = '(prep_phystep) Adding lake nudging input reference fields to the input list'
         if (mynode == 0) write(*, *) trim(incfg_S)
         if (options%relax_lake == 1) then
            incfg_S = 'in=AMSK; freq=0; search=MINPUT; hinterp=near; tinterp=any;'
            istat = min(inputio_add(inputobj%cfg, trim(incfg_S)), istat)
            incfg_S = 'freq=step,0,1; search=MINPUT; hinterp=near; tinterp=linear;'
            istat = min(inputio_add(inputobj%cfg, 'in=ARCT; ' // trim(incfg_S)), istat)
            istat = min(inputio_add(inputobj%cfg, 'in=ICON; ' // trim(incfg_S)), istat)
         else if (options%relax_lake == 2) then
            incfg_S = 'in=LSBC; freq=hour,0,24; search=MINPUT; hinterp=linear; tinterp=linear;'
            istat = min(inputio_add(inputobj%cfg, trim(incfg_S)), istat)
         end if
      end if

      nbvar_input = inputio_nbvar(inputobj)

      if (wb_get('model/Hgrid/Grd_yy_L', Grd_yinyang_L) /= WB_OK) istat = -1

      if (Grd_yinyang_L) then
         F_field_lbls = ["FLND", "FLKU", "FLKR", "PHIS", "LUIM", "LUIN", "LLAK", &
                         "BLAK", "LDEP", "LRIM", "LRIN", "GICN", "SOCI", "SNO "]
         F_bus_names = ["FLNDROW", "FLKUROW", "FLKRROW", "PHISROW", "LUIMROW", "LUINROW", "LLAKROW", &
                        "BLAKROW", "HLAKROW", "LRIMROW", "LRINROW", "GICNROW", "SOCIROT", "SNOROW "]

         call phy_get_field(F_basedir_S, F_basename_S, F_field_lbls, F_bus_names, F_nvars, F_istat)
         istat = min(F_istat, istat)
      end if

      if (istat < 0) then
         call physeterror('prep_phystep', 'error adding input initialization and forcing fields')
         return
      end if
   end if
   !
   !---------------------------------------------------------------
   !* Section 3: Per-Physics step input time-interpolations
   !---------------------------------------------------------------
   !
   !  * And, update ctem interpolation variables if have reach new
   !  * mid-month on final coupling step of day.

   if ((lndcvrmod == 12345) .or. first_call_L) then
      call getctemf_gem(c_clim_time, year, iday, lndcvryr2)
   end if
!
   if (options%with_solvar) then
!
!     * interpolate solar constant variability to current time step.
!
      steps_per_year = 31536000.0d0 / delt
      steps_this_year = mod(F_stepcount, nint(steps_per_year))
      curr_time = year + steps_this_year / steps_per_year
      call tsint(solv, curr_time, solvtimes, solvts, 12, 12, sv_nts)
   end if

!      * Ensure GHG interpolation can be done at the beginning of restarts
   if (first_call_L) then
      lsday = .true.
      rday = floor(rday)
   end if

   if (interp_ghgts .and. lsday) then
        !--- Interpolate GHG scenario values to the current time
      curr_time = year+rday/365.     ! change this when have info!!!
      call interp_ghg_scenario2(curr_time, kount, mynode)
   end if

   first_call_L = .false.
   !
   !---------------------------------------------------------------
   !* Section 4: Generate random seeds for Radiative transfer
   !---------------------------------------------------------------
   !
   call generate_random_seed(kount)
   !
   !---------------------------------------------------------------

   return
 end subroutine prep_phystep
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
