!> \file agcm_phys_init.F90
!> \brief Define all the time-invariant constants for the physics/chemistry.
!!
!! @author Routine author name(s)
!
module agcm_phys_init_mod
 
 contains
 
 subroutine agcm_phys_init(mynode, shb, sg, ptoit, lh, inputdir)
  use psizes_19,         only : ntlk, nbs, nbl, ican, ilev, ip0j, nxloc, ioztyp, levsa, &
                                ioxtyp, levox
  use agcm_types_mod,    only : phys_options
  use agcm_types_mod,    only : phys_diag
  use comopen,           only : nurad1, nucoa, nuact, nughg, nujtab1, nujtab2, &
                                nuods, nualb, nusv, nusno
  use intervals,         only : icsw, icosp
  use em_scenarios_defs, only : interp_ghgts, ods_mode
  use rad_force2,        only : init_radforce_scenario, set_radforce_trop_idx
  use radcons_mod,       only : set_mmr, co2_ppm
  use xcw_data,          only : calc_xcw_data
  use gwdtabl,           only : gwlooku3
  use chem_params_mod,   only : jpnjt1, jpnjt2, jpnalb, jpntpl, jpntsza, jpntoz, &
                                jpidx1, jpidx2, qralb, qo3srat, qo3c, qpref, &
                                qzenang, rjvtab1, rjvtab2, dp
  use surface_albedo_data, only: albdif, albdir, trandif, trandir
  
  use psizes_19,         only : ntld, icanp1, ictem, ictemp1, ictemp2, ignd, l2max, ilg, ilgl                                
  ! To avoid name conflicts between CanAM and CLASSIC modules, variables
  ! with the same name are referenced locally from CanAM modules with
  ! an underscore appended to the name.
  use classicParams,     only : ican_ => ican, icc, l2max_ => l2max, icp1, iccp1, iccp2, &
                                ignd_ => ignd, nlat, nmos, ilg_ => ilg, nbs_ => nbs, &
                                albdif_lut, albdir_lut, trandif_lut, trandir_lut, &
                                use_tke_ => use_tke, switch_lightning => switch_lightning, &
				switch_ctem_fire => switch_ctem_fire, &
				switch_cffeps_plume => switch_cffeps_plume

  implicit none

  integer,                    intent(in)  :: mynode
  real,                       intent(in)  :: ptoit
  real,    dimension(ilev),   intent(in)  :: sg
  real,    dimension(ilev),   intent(in)  :: shb
  integer, dimension(ilev+1), intent(in)  :: lh
  character(len=*),           intent(in)  :: inputdir

  integer :: ksalb

  integer :: ii
  integer :: jj
  integer :: kk
  integer :: ll
  integer :: mm

  ! Additional variables related to gas-phase chemistry.
  integer :: itjtab
  integer (kind=dp) :: jp1, jp2, jp3, jp4, jp5   !< reference J-table dimensions
  !
  ! * Consistency checks for lakes.
  !
  ! 1) There are no lake tiles but one of lake cpp definitions is turned on !
  !
  if (phys_options%cslm) then
     if (ntlk == 0) then
        call xit('GCM_PHYS_INIT', -1)
     end if
  end if
  !
  ! 2) There are lake tiles but the lake cpp definition
  !    is not activated !
  !
  if (.not. phys_options%cslm) then
     if (ntlk /= 0) then
        call xit('GCM_PHYS_INIT', -2)
     end if
  end if
  !
  ! * Consistency checks for oxidants levels.
  !  * if oxidants are cmip6 ones on model thermodynamic levels, set levox to ilev
  if (ioxtyp == 0) levox = ilev
  !

  if (phys_diag%rad_flux_profs .or. phys_diag%radforce) then
     call init_radforce_scenario(mynode)
     if (phys_diag%radforce) call set_radforce_trop_idx(mynode, lh)
  end if
  !
  ! * Abort if this is not the correct number of bands for this model version.
  !
  if (nbs /= 4 .or. nbl /= 9) call xit('GCM_PHYS_INIT', -3)
  !
  ! * Abort if nbs>ican (lc is used for level index for i/o on salb in model).
  !
  if (nbs > ican)  call xit('GCM_PHYS_INIT', -4)
  !     * define level which serves as interface between full l/w radiation
  !     * and more simplified code above ("LEV1").
  !
  call toplw(shb, ptoit, ilev)
  !
  !     * initialize aerosol properties and set up pla calculations.
  !
  call init_aerosols(nucoa, nuact, nurad1, inputdir, mynode)
  !
  if (phys_options%gas_chem) then

    open(nujtab1,  file=trim(inputdir) // 'JTAB1',    form='unformatted')
    open(nujtab2,  file=trim(inputdir) // 'JTAB2',    form='unformatted')

    ! * Read in the first photolysis rate look-up table.
    write(6,*) "agcm_phys_init: reading albedo-independent J-table from unit", nujtab1
    read(nujtab1) jp1, jp2, jp3, jp4
    itjtab = abs(jp1-jpnjt1) + abs(jp2-jpntpl) + abs(jp3-jpntsza) &
           + abs(jp4-jpntoz)
    write(6,*) "agcm_phys_init: incoming jtable dimensions:"
    write(6,*) jp1, jp2, jp3, jp4
    write(6,*) "agcm_phys_init: compare to jpnjt1, jpntpl, jpntsza, jpntoz:"
    write(6,*) jpnjt1, jpntpl, jpntsza, jpntoz
    if (itjtab /= 0) then
      stop "agcm_phys_init gas-chem: A) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
    endif

    ! Read in the ancillary information from the table
    read(nujtab1) (jpidx1(ii),ii=1,jpnjt1)
    read(nujtab1) (qzenang(ii),ii=1,jpntsza)
    read(nujtab1) (qo3srat(ii),ii=1,jpntoz)
    read(nujtab1) (qo3c(ii),ii=1,jpntpl)
    read(nujtab1) (qpref(ii),ii=1,jpntpl)

    if (mynode == 0) then
      write(6,*) "agcm_phys_init gas-chem: A) Read from look-up table 1:"
      write(6,*) "                   jpidx1 indices"
      write(6,'(19i8)') (jpidx1(ii),ii=1,jpnjt1)
      write(6,*) "                   SZA (qzenang)"
      write(6,'(33f8.2)') (qzenang(ii),ii=1,jpntsza)
      write(6,*) "                   Fractions of standard O3 column (qo3srat)"
      write(6,'(8f8.2)') (qo3srat(ii),ii=1,jpntoz)
      write(6,*) "      qo3c, index 1, jpntl", qo3c(1), qo3c(jpntpl)
      write(6,*) "     qpref, index 1, jpntl", qpref(1), qpref(jpntpl)
    endif

    ! Check that vertical levels run from the ground (k=1) to the top (k=jpntpl)
    if (qo3c(1) < qo3c(jpntpl) .or. qpref(1) < qpref(jpntpl)) then
      write(6,*) "agcm_phys_init gas-chem: bad ordering of vertical levels in J-tables"
      write(6,*) "pressure:",  qpref(1),qpref(jpntpl)
      write(6,*) "ozone column", qo3c(1),qo3c(jpntpl)
      stop "agcm_phys_init: stopping"
    endif

    do ll = 1, jpntoz
      do kk = 1, jpntsza
        read(nujtab1) ( (rjvtab1(ii,jj,kk,ll),ii=1,jpnjt1), jj=1,jpntpl )
      enddo
    enddo

    ! Read in the rates dependent on surface albedo (second table)
    write(6,*) "agcm_phys_init: reading albedo-dependent J-table from unit", nujtab2
    read(nujtab2) jp1, jp2, jp3, jp4, jp5
    itjtab = abs(jp1-jpnjt2) + abs(jp2-jpntpl)        &
           + abs(jp3-jpntsza) + abs(jp4-jpntoz) + abs(jp5-jpnalb)
    write(6,*) "agcm_phys_init gas-chem: incoming jtable dimensions:"
    write(6,*) jp1, jp2, jp3, jp4, jp5
    write(6,*) "agcm_phys_init: compare to jpntjv, jpntpl, jpntsza, jpntoz, jpnalb:"
    write(6,*) jpnjt2, jpntpl, jpntsza, jpntoz, jpnalb

    if (itjtab /= 0) then
      stop "agcm_phys_init gas-chem: B) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
    endif

    ! Read in the ancillary information from the table
    read(nujtab2) (jpidx2(ii),ii=1,jpnjt2)
    read(nujtab2) (qzenang(ii),ii=1,jpntsza)
    read(nujtab2) (qo3srat(ii),ii=1,jpntoz)
    read(nujtab2) (qralb(ii),ii=1,jpnalb)
    read(nujtab2) (qo3c(ii),ii=1,jpntpl)
    read(nujtab2) (qpref(ii),ii=1,jpntpl)

    if (mynode == 0) then
      write(6,*) "agcm_phys_init gas-chem: B) Read in from look-up table 2:"
      write(6,*) "                   jpidx2 indices"
      write(6,'(22i8)') (jpidx2(ii),ii=1,jpnjt2)
      write(6,*) "                   SZA (qzenang)"
      write(6,'(33f8.2)') (qzenang(ii),ii=1,jpntsza)
      write(6,*) "                   Fractions of standard O3 column (qo3srat)"
      write(6,'(8f8.2)') (qo3srat(ii),ii=1,jpntoz)
      write(6,*) "                   Albedo (qralb)"
      write(6,'(4f8.2)') (qralb(ii),ii=1,jpnalb)
      write(6,*) "      qo3c at k=1, jpntl", qo3c(1), qo3c(jpntpl)
      write(6,*) "     qpref at k=1, jpntl", qpref(1), qpref(jpntpl)
    endif

    ! Check that vertical levels run from the ground (k=1) to the top (k=jpntpl)
    if (qo3c(1) < qo3c(jpntpl) .or. qpref(1) < qpref(jpntpl)) then
      write(6,*) "agcm_phys_init gas-chem: bad ordering of vertical levels in J-tables"
      write(6,*) "pressure:",  qpref(1),qpref(jpntpl)
      write(6,*) "ozone column", qo3c(1),qo3c(jpntpl)
      stop "agcm_phys_init: stopping"
    endif

    do mm = 1, jpnalb
      do ll = 1, jpntoz
        do kk = 1, jpntsza
          read(nujtab2) ( (rjvtab2(ii,jj,kk,ll,mm),ii=1,jpnjt2), jj=1,jpntpl )
        enddo
      enddo
    enddo

    ! Read the forcing file of transient ozone-depleting substances (ODS) if
    ! requested. Otherwise (ie when ods_mode=0), the fixed values specified in
    ! gaschem_tracers_init will be used.
    if (ods_mode /= 0) then
      call read_ods_timeseries (nuods, mynode)
      call init_ods (mynode)
    endif
    !
  endif  ! end conditional on phys_options%gas_chem
  !
  !     * call subroutines that fills look-up table for new gwd.
  !
  call gwlooku3
  !
  if (phys_options%use_mcica .or. phys_diag%switch_cosp_diag) then
! jnsc add call to read xcw
      call calc_xcw_data()
  end if

  icosp=0
  if (phys_diag%switch_cosp_diag) then
     icosp=icsw
     call init_cosp(ip0j, ilev, nxloc)
  end if
  if (mod(icosp, icsw) /= 0)  call xit ('GCM_PHYS_INIT', -6)
!
! * Initialize surface albedo parameters
! * ksalb = 0...surface albedo is calculated in class_
! * ksalb = 1...surface albedo is calculated from a lookup table
! * ksalb = 2...surface albedo is calculated from a formula
!
  if (phys_options%salbtable) then
     ksalb=1
  else if (phys_options%salbform1) then
     ksalb=2
  else
     ksalb=0
  end if

  call init_surface_albedo2 (nualb, ksalb, mynode)
  call init_snow_rt_lut(nusno, mynode)
  !
  if (interp_ghgts) then
      !--- Initialize GHG time series arrays
      !--- NOTE: If interp_ghgts (in em_scenarios_defs module) is set to .False. then
      !--- GHG time series arrays are initializated to zero
    call read_ghg_timeseries(nughg, mynode)
    call init_ghg_scenario2(mynode)
  else
    !-- Set GHG trace gas mass mixing ratios based on default ppmv values
    call set_mmr()
  end if
  !
  !     * error inconsistency checks.
  !
  if (phys_options%transient_ozone_concentrations) then
     !   * only randel and cmip6 ozone have transient data !
     if (ioztyp /= 4 .and. ioztyp /= 6) call xit("GCM_PHYS_INIT", -7)
  end if

  if (phys_options%mam) then
  ! Character string "scheme_nogwd" gives the choice of non-orographic
  ! gravity-wave drag scheme. It is set on canam-settings. The default scheme
  ! is SCINOCCA. Other options are HINES and MEDKLA (for Medvedev-Klaassen).
      write(6,*) "agcm_phys_init: choice of non-oro GWD scheme is ",trim(phys_options%scheme_nogwd)
      call mamrad_init3(sg, ptoit, co2_ppm)
  end if

  !.........READ TIME SERIES FOR VARIABILITY OF SOLAR CONTSTANT
  !         THERE IS ONE TIME SERIES FOR EACH RADIATION BAND
  if (phys_options%with_solvar) then
      call read_solar_variability(nusv, mynode)
  endif

  if (phys_options%agcm_classic) then
  !--- Check to ensure that equivalent parameters defined independently
  !    for CanAM and CLASSIC have the same values.
  !    In the future, consider using defining these in one place.

  ! Number of PFTs considered by the physics subroutines. 
  !ican = 4 
  ! Number of CTEM level PFTs.
  !icc = 9 
  ! Maximum number of level 2 CTEM PFTs. This is the maximum number of CTEM PFTs associated with a single CLASS PFT.
  !l2max = 3 
     nlat  = ilg
     nmos  = ntld
     ilg_  = ilgl
     ignd_ = ignd
     nbs_  = nbs
     if (ican  /= ican_)   call xit('AGCM_PHY_INIT:CLASSIC', -1)
     if (icc   /= ictem)   call xit('AGCM_PHY_INIT:CLASSIC', -2)
     if (l2max /= l2max_)  call xit('AGCM_PHY_INIT:CLASSIC', -3)
     if (icp1  /= icanp1)  call xit('AGCM_PHY_INIT:CLASSIC', -4)
     if (iccp1 /= ictemp1) call xit('AGCM_PHY_INIT:CLASSIC', -5)
     if (iccp2 /= ictemp2) call xit('AGCM_PHY_INIT:CLASSIC', -6)
  !
  ! Load the four-band albedo look-up table into CLASSIC parameters module
     albdif_lut(:,:,:,:,:,:)  = albdif(:,:,:,:,:,:)  
     albdir_lut(:,:,:,:,:,:)  = albdir(:,:,:,:,:,:)
     trandif_lut(:,:,:,:,:,:) = trandif(:,:,:,:,:,:)
     trandir_lut(:,:,:,:,:,:) = trandir(:,:,:,:,:,:)
     
     use_tke_ = phys_options%use_tke
     switch_lightning = phys_options%lightning
     switch_ctem_fire = phys_options%ctem_fire
     switch_cffeps_plume = phys_options%cffeps_plume
  end if

  return
 end subroutine agcm_phys_init
 
 subroutine phys_curr_step_init(iyear, imonth, co2_mmr_lowlev, mynode)

   use agcm_types_mod,    only: phys_options
   use intervals
   use solvar
   use em_scenarios_defs, only: interp_ghgts, ods_mode
   use times_mod,         only: delt, kstart, iday, mdayt, gmt, kount, stepsm
   use phys_consts,       only: daylnt
   use radcons_mod,       only: co2_ppm
   use sdet_mod,          only: sdet4
   use classicParams,     only: delt_ => delt
   implicit none
   
   integer, intent(in)  :: iyear
   integer, intent(out) :: imonth
   integer, intent(in)  :: mynode
   real,    intent(out) :: co2_mmr_lowlev
   
   real   :: fmday
   real   :: day
   real   :: daysm
   real   :: co2_lowlev_anncycle
  !     * 8 byte variables to hold time in years info used by interpolation
   real*8 :: steps_per_year !<
   real*8 :: steps_this_year !<
   real*8 :: curr_time !<
   integer :: mm
   integer :: month_end_days 
   integer, dimension(12), parameter :: nmd = [31,28,31,30,31,30,31,31,30,31,30,31]
   
    day = float(iday) + gmt / daylnt
    call sdet4(day)
    !
    ! * Evaluate current (numeric) month
    month_end_days = 0
    do mm = 1, 12
       month_end_days = month_end_days + nmd(mm)
       if (iday <= month_end_days) then
          imonth = mm
          exit
       end if
    end do
    !
    !--------------------------------------------------------------------
    !     * compute the number of timesteps from here to mdayt.
    !
    fmday = real(mdayt)
    if (fmday < day) fmday = fmday + 365.
    daysm = fmday - day
    stepsm = daysm * daylnt / delt
    !
    ! * interpolate GHG values to current day.
    !
    steps_per_year=31536000.0/delt
    steps_this_year=mod(kount,nint(steps_per_year))
    curr_time = iyear+steps_this_year/steps_per_year

    if (nint(steps_per_year) /= steps_per_year) then
      write(6,*)'GCM_PHYS_INIT: *** ERROR *** There is not an integer ', &
               'number of time steps in 1 year'
      write(6,*)'                        DELT = ',delt
      write(6,*)'              STEPS_PER_YEAR = ',steps_per_year
      call xit('GCM_PHYS_INIT:STEPS', -8)
    end if
   
    if (phys_options%with_solvar) then
        ! * interpolate solar constant variability to current time step.

        call tsint(solv, curr_time, solvtimes, solvts, 12, 12, sv_nts)
    end if
    !
    ! * Abort if shortwave calculations are not done at every full longwave
    ! * calculation (need ozone which is controlled by "ICSW", in longwave).
    ! * Also abort if shortwave calculations (and hence cloud calculations)
    ! * are not done at every save step for diagnostic fields (for calculation
    ! * of total cloud cover diagnostic, etc.).
    !
    if (mod(iclw, icsw)/=0)  call xit ('GCM_PHYS_INIT', -9)
    if (mod(israd,icsw)/=0)  call xit ('GCM_PHYS_INIT', -10)

    if (mod(isgg, icsw)/=0)  call xit ('GCM_PHYS_INIT', -11)
    !--- remove this line in order to couple more frequently than 1 day
    !     IF (MOD(KSTEPS, ISRAD)/=0)              CALL XIT ('GCM_PHYS_INIT', -12)
    ! Set output frequency logicals based on integer intervals
    call saving9()
  
    !
    ! * calculate monthly saving frequency for current timestep.
    ismon = nmd(imonth) * nint(daylnt / delt)
    
    !
    ! * Ensure calculating shortwave radiation if this is a full longwave
    ! * radiation step, since the full longwave radiation calculation requires
    ! * ozone, which is calculated at each shortwave radiation step.
    !
    if (lclw) lcsw = .true.
    !
    ! * Abort if first timestep of a run is not a full radiation calculation.
    ! * This is necessary since we don't save the intermediate instantaneous
    ! * radiative fluxes or heating rates in the restart !
    !
    if (kount <= kstart .and. (.not. lcsw .or. .not. lclw)) then
      call xit('GCM_PHYS_INIT', -13)
    endif
    !
    if (interp_ghgts .and. (lsday .or. kount<=kstart)) then

      !--- interpolate ghg scenario values to the current time
      call interp_ghg_scenario2(curr_time, kount, mynode)
    end if
    !
    if ( phys_options%gas_chem .and. (ods_mode /= 0) &
         .and. (lsday .or. kount<=kstart) ) then

      steps_this_year = mod(kount, nint(steps_per_year))
      curr_time = iyear + steps_this_year/steps_per_year

      ! Interpolate values of ozone-depleting substances (ODS) to
      ! the current time
      call interp_ods_transient (curr_time, kount, mynode)
    endif
    !
    if (phys_options%carbon) then
       if (phys_options%specified_anncycle_co2_lowlev) then
        !--- interpolate intra-annual co2 range to current day and add
        !--- to current daily ppm value.
        !--- for ppmv->mmr conversion for co2, 1.5188126 = 44. / 28.97

           call interp_specified_anncycle_co2(co2_lowlev_anncycle, day)
           co2_mmr_lowlev = 1.5188126*(co2_ppm + 1.e-6*co2_lowlev_anncycle)
       end if
    end if

    ! Set delt used in CLASSIC routines.
    delt_ = delt 
    !
    return
    
 end subroutine phys_curr_step_init
 
end module agcm_phys_init_mod
 !> \file
