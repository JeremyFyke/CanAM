!>\file
!>\brief Read time interpolated input data and set date and time.
!!
!! @author Routine author name(s)
!

 subroutine prep_phystep(F_stepcount, F_dt, inputobj, nbvar_input, imonth)
   use phy_options,       only: jdateo, cplocn_l, phy_fst_restart_l, amip_bc_hint
   use msizes,            only: lndcvrmod
   use ctem_time,         only: c_clim_time, month, lndcvryr2
   use intervals
   use agcm_types_mod,    only: options => phys_options
   use times_mod,         only: delt, kstart, iday, lday, mday, mdayt, ndays, nsecs, &
                                ktotal, incd, ifdiff, gmt, kount, mid_month_days
   use phys_consts,       only: daylnt
   use classicParams,     only: c_switch
   use agcm_phys_init_mod, only: phys_curr_step_init
   use tracers_info_mod,  only: co2_mmr_lowlev
   use mu_jdate_mod,      only: jdate_to_cmc, jdate_to_print, jdate_day_of_year
   use inputio_mod,       only: inputio_t, inputio_add, inputio_nbvar
   use mpi_info_mod,      only: mynode
   use phy_restart_mod,   only: num_phy_restart_fields, phys_rstrt_mode
   use cpl_itf,           only: cpl_step_init

   implicit none

   integer, intent(in) :: F_stepcount     !< Step count incrementing from 0
   real,    intent(in) :: F_dt            !< Time step length (secs)
   type(inputio_t), intent(inout) :: inputobj
   integer(kind=4), intent(inout) :: nbvar_input
   integer(kind=4), intent(out)   :: imonth

   integer(kind=8) :: jdatev
   character(len=15) :: datetime_s  ! Current date.time (YYYYMMDD.HHMMSS)
   character(len=8) :: datetime2_s  ! Current date.time (YYYYMMDDHHMM)
   logical, save:: first_call_L = .true.
   real(kind=8), parameter :: hid = 24.0d0
   real(kind=8) :: hours, seconds
   integer :: ii
   integer :: istat
   integer :: iyear
   integer :: idatetime
   integer, dimension(12), parameter :: lmd = [32, 60, 91,121,152,182,213,244,274,305,335,1]

   character(len=128) :: incfg_S, freq_S
   !
   istat = 0

   !---------------------------------------------------------------
   !* Section 1: Date, time and interval settings
   !---------------------------------------------------------------
   !
   delt = F_dt

   seconds = dble(F_stepcount) * dble(delt)
   hours = seconds / 3600.d0
   ndays   = int(hours / hid) + 1

   gmt     = real(mod(seconds, dble(daylnt)))
   nsecs   = int(gmt)

  ! Retrieve the current Julian date, as well as the current dattime info (in form of YYYYMMDD.HHMMSS)
   jdatev = jdateo + F_stepcount * nint(delt)
   iday = jdate_day_of_year(jdatev) ! DO NOT ADD MU_JDATE_HALFDAY
   datetime_s = adjustl(jdate_to_print(jdatev))
   read(datetime_s(1:4), '(I4)') iyear
   read(datetime_s(5:6), '(I2)') month
   imonth = month

   do ii = 1, 13
      if (iday >= mid_month_days(ii) .and. iday < mid_month_days(ii + 1)) &
         mday = mid_month_days(ii + 1)
   end do
   if (mday == 365) mday=16

   lday = lmd(month)

   mdayt = mday

   ! Set other (unused) times_mod values
   incd = 1
   ifdiff = 1
   ktotal = F_stepcount

   if (first_call_L) then
      if (phys_rstrt_mode) then
         kount = F_stepcount
         kstart = 0
      else
         ! Set the initial physics step count
         kstart = F_stepcount
         kount = kstart
         if (mynode == 0) write (*, *) 'Initial physics step count = ', kount
      end if
      cpl_step_init = kount

      ! Convert from units of seconds to unit of model time-step
      icsw  = max(1,nint(icsw / delt))  ! 1 hour
      iclw  = max(1,nint(iclw / delt))  ! 1 hour
      isbeg = max(1,nint(isbeg / delt)) ! 1 day
      israd = max(1,nint(israd / delt)) ! 6 or 24 hrs output for gemlam cryj
      lsday_prev = .true.

   else
      ! Increment physics step count
      kount = kount + 1

      ! Save the state of selected interval switches in the previous model time-step
      ! before the call to saving9
      lsday_prev = lsday
   end if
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
         incfg_S = 'freq=hour,0,24; search=ANAL; tinterp=linear; hinterp=' // trim(amip_bc_hint) // ';'
         istat = min(inputio_add(inputobj%cfg, 'in=SST ; ' // trim(incfg_S)), istat)
         istat = min(inputio_add(inputobj%cfg, 'in=SIC ; ' // trim(incfg_S)), istat)
         istat = min(inputio_add(inputobj%cfg, 'in=SICN; ' // trim(incfg_S)), istat)
      end if

      ! Add land cover fractions to the physics input list
      incfg_S = '(prep_phystep) Adding land cover fractions to the input list'
      if (mynode == 0) write(*, *) trim(incfg_S)
      incfg_S = 'search=MINPUT; hinterp=near; levels= 1,9;'
      if (options%agcm_classic) then
         ! Always read these at the start of run for CLASSIC
         freq_S = 'freq=0;'   ! We need a way to also read this at the turn of a year within a run
         istat = min(inputio_add(inputobj%cfg, 'in=FCNN; ' // trim(freq_S) // &
                                 & trim(incfg_S) // ' tinterp=any;'), istat)
         freq_S = 'freq=0;'   ! We need a way to also read this at the turn of a year within a run
         istat = min(inputio_add(inputobj%cfg, 'in=FCNP; ' // trim(freq_S) // &
                                 & trim(incfg_S) // ' tinterp=any;'), istat)
      else
         if (lndcvrmod == 12345) then
            freq_S = 'freq=hour,0,24; '
             istat = min(inputio_add(inputobj%cfg, 'in=FRAC; ' // trim(freq_S) // &
                                   & trim(incfg_S) // ' tinterp=next;'), istat)
         end if
         if (options%phys_init_mode .and. kount == 0) then
            freq_S = 'freq=0;'
            istat = min(inputio_add(inputobj%cfg, 'in=FCNP; ' // trim(freq_S) // &
                                    & trim(incfg_S) // ' tinterp=any;'), istat)
         end if
      end if

      ! Add population density (and Fertilizer/ N-deposition, if N-cycle enabled) data
      ! to the physics input list
      if (options%agcm_classic) then
         incfg_S = 'search=MINPUT; hinterp=near; tinterp=any;'
         !write(freq_S, '("freq=",i0,"; ")') F_stepcount
         freq_S = 'freq=0;'   ! We need a way to also read this at the turn of a year within a run
         istat = min(inputio_add(inputobj%cfg, 'in=POPD; ' // trim(freq_S) // &
                                 & trim(incfg_S)), istat)
         if (c_switch%Ncycle_on) then
            istat = min(inputio_add(inputobj%cfg, 'in=NDEP; ' // trim(freq_S) // &
                                    & trim(incfg_S)), istat)
            istat = min(inputio_add(inputobj%cfg, 'in=NFER; ' // trim(freq_S) // &
                                    & trim(incfg_S)), istat)
         end if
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

      if (options%phys_init_mode .or. phy_fst_restart_l) then
         call canam_phy_incfgs(inputobj, nbvar_input, mynode)
         if (.not. phy_fst_restart_l) num_phy_restart_fields = 0
      else
         num_phy_restart_fields = 0
      end if
      
      nbvar_input = inputio_nbvar(inputobj)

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
   if (.not. options%agcm_classic) then
      if ((lndcvrmod == 12345) .or. first_call_L) then
         call getctemf_gem(c_clim_time, iyear, iday, lndcvryr2)
      end if
   end if
!
!      * Ensure GHG interpolation can be done at the beginning of restarts
   if (first_call_L .and. (.not. phys_rstrt_mode)) then
      lsday = .true.
   end if

    ! * Interpolate ghg scenario values, solar constant variability, and
    ! * intra-annual co2 (if "specified_anncycle_co2_lowlev") to the current time
    ! * Also set the solar declination for current day, and
    ! * call saving9() to set the output frequency intervals
   call phys_curr_step_init(iyear, imonth, co2_mmr_lowlev, mynode)
   
   first_call_L = .false.
   !
   !---------------------------------------------------------------
   !* Section 4: Generate random seeds for Radiative transfer
   !---------------------------------------------------------------
   !
   datetime2_s = datetime_s(5:8) // datetime_s(10:13)
   read(datetime2_s(1:8), '(I8)') idatetime
   idatetime = idatetime + iyear
   call generate_random_seed(idatetime)
   !
   !---------------------------------------------------------------
   phys_rstrt_mode = .false.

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
