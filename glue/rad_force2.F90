!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module rad_force2
  !
  !     * feb 07/2011 - m.lazare. unused "curr_time" removed.
  !     * may 08/2010 - m.lazare. radforce update directive changed to cpp.
  !     * feb 15/2009 - l.solheim. previous version radforce.
  implicit none

  !--- character variable to identify the set of perturbations to use
  character(len = 10) :: rf_scenario = " "

  !--- rf_adj and rf_inst flag the use of adjusted or instantaneous
  !--- radiative forcing, respectively
  logical :: rf_adj
  logical :: rf_inst

  !--- trop_idx is the model level index at which the tropopause is
  !--- assumed to exist. trop_idx=0 means use instantaneous radiative
  !--- forcing while trop_idx>0 means use adjusted radiative forcing
  integer :: trop_idx = 0

  !--- number of years to offset years_ghg array
  !--- so that the kount value at the start of the model run
  !--- corresponds with start_year_r
  integer :: start_year_r = 1850

  !--- character variables used to form variable names for output
  character(len = 4) :: rfname = "    "
  character(len = 2) :: rfp_id

  !--- number of ghg constituents
  integer, parameter :: nghg = 7

  !--- current values of time dependent ghg constituents
  real, dimension(nghg) :: curr_ghg

  !--- length of ghg time series
  integer, parameter :: ntghg = 22

  !--- time (in years) for ghg time series
  real*8 , dimension(ntghg), parameter :: years_ghg = &
                             [  0.0,  50.0,  70.0,  80.0,  90.0, 100.0, &
                              110.0, 120.0, 130.0, 140.0, 150.0, 160.0, &
                              170.0, 180.0, 190.0, 200.0, 210.0, 220.0, &
                              230.0, 240.0, 250.0, 251.0]

  !--- space for ghg time series (ntghg values for each constituent)
  real, dimension(nghg,ntghg) :: ghgts

  integer, dimension(1:2), parameter :: ghgts_order = [2, 1]
  !---------------------------------------------------------
  !--- ghg time series for ipcc ar4 scenario a1b (1850-2100)
  !---------------------------------------------------------

  real, dimension(5,ntghg), parameter :: ghgts_a1b = reshape( &
  !--- co2 -- ar4 scenario a1b ---
  [288.e-6, 296.e-6, 302.e-6, 305.e-6, 308.e-6, 311.e-6, &
   316.e-6, 325.e-6, 337.e-6, 352.e-6, 367.e-6, 388.e-6, &
   418.e-6, 447.e-6, 483.e-6, 522.e-6, 563.e-6, 601.e-6, &
   639.e-6, 674.e-6, 703.e-6, 706.e-6,                   &
      !--- ch4 -- ar4 scenario a1b ---
   0.792e-6, 0.879e-6, 0.978e-6, 1.036e-6, 1.088e-6, 1.147e-6, &
   1.247e-6, 1.420e-6, 1.570e-6, 1.700e-6, 1.760e-6, 1.871e-6, &
   2.026e-6, 2.202e-6, 2.337e-6, 2.400e-6, 2.386e-6, 2.301e-6, &
   2.191e-6, 2.078e-6, 1.974e-6, 1.9636e-6,                    &
      !--- n2o -- ar4 scenario a1b ---
   0.2755e-6, 0.2800e-6, 0.2815e-6, 0.2830e-6, 0.2850e-6, 0.2870e-6, &
   0.2910e-6, 0.2950e-6, 0.3010e-6, 0.3080e-6, 0.3160e-6, 0.3240e-6, &
   0.3310e-6, 0.3380e-6, 0.3440e-6, 0.3500e-6, 0.3560e-6, 0.3600e-6, &
   0.3650e-6, 0.3680e-6, 0.3720e-6, 0.3724e-6,                       &
      !--- cfc11 -- ar4 scenario a1b ---
   0.,        0.,       0.,       0.,        0.,       0.,       &
   0.0175e-9, 0.050e-9, 0.164e-9, 0.258e-9,  0.267e-9, 0.246e-9, &
   0.214e-9,  0.180e-9, 0.149e-9, 0.123e-9,  0.101e-9, 0.083e-9, &
   0.068e-9,  0.056e-9, 0.045e-9, 0.0439e-9,                     &
      !--- cfc12 -- ar4 scenario a1b ---
   0.,        0.,       0.,       0.,        0.,       0.,       &
   0.0303e-9, 0.109e-9, 0.290e-9, 0.467e-9,  0.535e-9, 0.527e-9, &
   0.486e-9,  0.441e-9, 0.400e-9, 0.362e-9,  0.328e-9, 0.298e-9, &
   0.270e-9,  0.245e-9, 0.222e-9, 0.2197e-9], [5,ntghg], order = ghgts_order)

  !--------------------------------------------------------
  !--- ghg time series for ipcc ar4 scenario a2 (1850-2100)
  !--------------------------------------------------------

  real, dimension(5,ntghg), parameter :: ghgts_a2 = reshape( &
  !--- co2 -- ar4 scenario a2 ---
  [288.e-6, 296.e-6, 302.e-6, 305.e-6, 308.e-6, 311.e-6, &
   316.e-6, 325.e-6, 337.e-6, 352.e-6, 367.e-6, 386.e-6, &
   414.e-6, 444.e-6, 481.e-6, 522.e-6, 568.e-6, 620.e-6, &
   682.e-6, 754.e-6, 836.e-6, 844.2e-6,                  &
       !--- ch4 -- ar4 scenario a2 ---
   0.792e-6, 0.879e-6, 0.978e-6, 1.036e-6, 1.088e-6, 1.147e-6, &
   1.247e-6, 1.420e-6, 1.570e-6, 1.700e-6, 1.760e-6, 1.861e-6, &
   1.997e-6, 2.163e-6, 2.357e-6, 2.562e-6, 2.779e-6, 3.011e-6, &
   3.252e-6, 3.493e-6, 3.731e-6, 3.7548e-6,                    &
       !--- n2o -- ar4 scenario a2 ---
   0.2755e-6, 0.2800e-6, 0.2815e-6, 0.2830e-6, 0.2850e-6, 0.2870e-6, &
   0.2910e-6, 0.2950e-6, 0.3010e-6, 0.3080e-6, 0.3160e-6, 0.3250e-6, &
   0.3350e-6, 0.3470e-6, 0.3600e-6, 0.3730e-6, 0.3870e-6, 0.4010e-6, &
   0.4160e-6, 0.4320e-6, 0.4470e-6, 0.4485e-6,                       &
       !--- cfc11 -- ar4 scenario a2 ---
   0.,        0.,       0.,       0.,        0.,       0.,       &
   0.0175e-9, 0.050e-9, 0.164e-9, 0.258e-9,  0.267e-9, 0.246e-9, &
   0.214e-9,  0.180e-9, 0.149e-9, 0.123e-9,  0.101e-9, 0.083e-9, &
   0.068e-9,  0.056e-9, 0.045e-9, 0.0439e-9,                     &
       !--- cfc12 -- ar4 scenario a2 ---
   0.,        0.,       0.,       0.,        0.,       0., &
   0.0303e-9, 0.109e-9, 0.290e-9, 0.467e-9,  0.535e-9, 0.527e-9, &
   0.486e-9,  0.441e-9, 0.400e-9, 0.362e-9,  0.328e-9, 0.298e-9, &
   0.270e-9,  0.245e-9, 0.222e-9, 0.2197e-9], [5,ntghg], order = ghgts_order)

  !--------------------------------------------------------
  !--- ghg time series for ipcc ar4 scenario b1 (1850-2100)
  !--------------------------------------------------------

  real, dimension(5,ntghg), parameter :: ghgts_b1 = reshape( &
  !--- co2 -- ar4 scenario b1 ---
  [288.e-6, 296.e-6, 302.e-6, 305.e-6, 308.e-6, 311.e-6, &
   316.e-6, 325.e-6, 337.e-6, 352.e-6, 367.e-6, 386.e-6, &
   410.e-6, 432.e-6, 457.e-6, 482.e-6, 503.e-6, 518.e-6, &
   530.e-6, 538.e-6, 540.e-6, 540.2e-6,                  &
       !--- ch4 -- ar4 scenario b1 ---
   0.792e-6, 0.879e-6, 0.978e-6, 1.036e-6, 1.088e-6, 1.147e-6, &
   1.247e-6, 1.420e-6, 1.570e-6, 1.700e-6, 1.760e-6, 1.827e-6, &
   1.891e-6, 1.927e-6, 1.919e-6, 1.881e-6, 1.836e-6, 1.797e-6, &
   1.741e-6, 1.663e-6, 1.574e-6, 1.5651e-6,                    &
       !--- n2o -- ar4 scenario b1 ---
   0.2755e-6, 0.2800e-6, 0.2815e-6, 0.2830e-6, 0.2850e-6, 0.2870e-6, &
   0.2910e-6, 0.2950e-6, 0.3010e-6, 0.3080e-6, 0.3160e-6, 0.3240e-6, &
   0.3330e-6, 0.3410e-6, 0.3490e-6, 0.3570e-6, 0.3630e-6, 0.3680e-6, &
   0.3710e-6, 0.3740e-6, 0.3750e-6, 0.3751e-6,                       &
       !--- cfc11 -- ar4 scenario b1 ---
   0.,        0.,       0.,       0.,        0.,       0.,       &
   0.0175e-9, 0.050e-9, 0.164e-9, 0.258e-9,  0.267e-9, 0.246e-9, &
   0.214e-9,  0.180e-9, 0.149e-9, 0.123e-9,  0.101e-9, 0.083e-9, &
   0.068e-9,  0.056e-9, 0.045e-9, 0.0439e-9,                     &
       !--- cfc12 -- ar4 scenario b1 ---
   0.,        0.,       0.,       0.,        0.,       0.,       &
   0.0303e-9, 0.109e-9, 0.290e-9, 0.467e-9,  0.535e-9, 0.527e-9, &
   0.486e-9,  0.441e-9, 0.400e-9, 0.362e-9,  0.328e-9, 0.298e-9, &
   0.270e-9,  0.245e-9, 0.222e-9, 0.2197e-9], [5,ntghg], order = ghgts_order)

  contains

  integer function read_radforce_namelist(mynode, nml_unit)
  implicit none

  integer, intent(in) :: mynode
  integer, intent(in) :: nml_unit

  integer :: istat
  character(len=512)  :: name_S

  !--- namelist used to modify run time parameters
  namelist /rf_rtp/ rf_scenario,trop_idx,start_year_r

  read_radforce_namelist = 1
  !--- read radiative forcing parameters from input namelist file
  read(nml_unit, nml=rf_rtp, iostat = istat)

  if (istat > 0) then
     if (mynode == 0) then
        backspace(nml_unit)
        read(nml_unit, '(a)') name_S
        write(6, '(a,a,a)') 'Error in reading RFP namelist ', &
                            'Invalid line is: ', trim(name_S)
     end if
     read_radforce_namelist = -1
     return
  else if (istat < 0) then
     if (mynode == 0) write(6, *) 'RF_RTP section not available in input namelist file '
     read_radforce_namelist = -1
     return
  end if

  return
  end function read_radforce_namelist

  subroutine init_radforce_scenario(mynode, lh, ilev)
  use psizes_19,      only : levrf, nrfp, max_sam
  use agcm_types_mod, only : phys_options
  implicit none

  integer, intent(in) :: mynode
  integer, intent(in) :: ilev
  integer, intent(in), dimension(ilev+1) :: lh

  integer :: ii

  !--- initialize green house gas time series array ghgts
  if (trim(adjustl(rf_scenario))=='SRESA1B') then
    ghgts(1:5,:) = ghgts_a1b(1:5,:)
  else if (trim(adjustl(rf_scenario))=='SRESA2') then
    ghgts(1:5,:) = ghgts_a2(1:5,:)
  else if (trim(adjustl(rf_scenario))=='SRESB1') then
    ghgts(1:5,:) = ghgts_b1(1:5,:)
  else
    !--- only certain scenarios use ghgts
    ghgts(:,:) = 0.0
  end if

  !--- start_year_r is used to offset kount under scenarios
  !--- sresa1b, sresa2 or sresb1. otherwise it is not used.
  if (start_year_r < -300 .or. start_year_r > 3000) then
    write(6,*)'START_YEAR_R is out of range. ', &
         'START_YEAR_R = ',start_year_r
    call xit('GCM:RF',-3)
  end if

  !---todo--- create a subroutine to set the tropopause height
  !---todo--- index array. this could read from a file or calculate
  !---todo--- tropopause height "on the fly" so that time dependent
  !---todo--- and/or a more realistic tropopause height may be used.

  !--- if trop_idx < 0 then the following conditional block will pick a level near 200mb.
  if (trop_idx < 0) then
    !--- determine the level index closest to 200 mb
    !--- and use this as the tropopause height
    trop_idx = 0
    do ii = 1,ilev
      if (lh(ii) <= 200 .and.lh(ii+1) >= 200) then
        if (abs(lh(ii)-200) < abs(200-lh(ii+1))) then
          trop_idx=ii
        else
          trop_idx=ii+1
        end if
        exit
      end if
    end do
    if (trop_idx==0) then
      write(6,*)'CANNOT DETERMINE LEVEL OF TROPOPAUSE'
      call xit('GCM:RF',-4)
    end if
  end if

  if (trop_idx > 0) then
    rf_adj=.true.
    rf_inst=.false.
  else
    rf_adj=.false.
    rf_inst=.true.
  end if

  ! Set number of radiative forcing perturbations employed
  select case (rf_scenario)
    case('2X4XCO2', '4XCO2_GHAN')
       nrfp = 2
    case('CFMIPA')
       nrfp = 3
    case('AERORF', 'PAMRF')
       nrfp = 6
    case default
       nrfp = 1
  end select

  ! Set number of levels in diagnostic output fields for radiative forcing.
  levrf = ilev + 2

  if (phys_options%use_mcica) then
! potential maximum number of samples that will be taken in the mcica computations
     max_sam = 600
  end if

  ! Enable the option to save radiative flux profiles
  phys_options%rad_flux_profs = .true.

  if (mynode == 0) then
    write(6,*)'======================================'
    write(6,*)'RF_SCENARIO :: ',rf_scenario
    write(6,*)'TROP_IDX    :: ',trop_idx
    write(6,*)'START YEAR  :: ',start_year_r
    write(6,*)'RF_ADJ=',rf_adj,'   RF_INST=',rf_inst
    write(6,*)'======================================'
  end if

  return
  end subroutine init_radforce_scenario

!
!     * interpolation of radiative forcing scenarios.
!
  subroutine interp_radforce_scenario(mynode, kount, steps_per_year)
  implicit none

  integer, intent(in) :: mynode
  integer, intent(in) :: kount
  real*8 , intent(in) :: steps_per_year

  integer :: koff
  real    :: curr_time

  if (trim(adjustl(rf_scenario)) == 'SRESA1B' .or. &
      trim(adjustl(rf_scenario)) == 'SRESA2'  .or. &
      trim(adjustl(rf_scenario)) == 'SRESB1') then
     !--- curr_time is the time in years and must fall within the range
     !--- of the years_ array. the years_ array begins at year 0 so the
     !--- kount value used in the calculation of curr_time must be
     !--- adjusted accordingly.
     koff = nint(steps_per_year) * (start_year_r - 1)
     curr_time = float(kount - koff) / steps_per_year
     if (mynode == 0) then
        write(6,*)'GCM: Interpolating GHG values at ', &
           ' KOUNT = ',kount,'  CURR_TIME = ',curr_time
     end if

     if (curr_time <= years_ghg(ntghg)) then
      !--- interpolate ghg constituents to curr_time
        call tsint(curr_ghg, curr_time, years_ghg, ghgts, nghg, nghg, ntghg)
     else
      !--- for times greater than years_ghg(ntghg) set the ghg
      !--- constituents to a fixed value equal to that at
      !--- time years_ghg(ntghg) and issue a warning
      curr_ghg(:) = ghgts(:,ntghg)
      if (mynode == 0) then
        write(6,*)'GCM: *** WARNING GHG constituent values fixed ', &
             'beyond the end of the available GHG time series'
      end if
    end if
    if (mynode == 0) then
      write(6,'(A,1P6E16.8)')'CURR_GHG(:) = ',curr_ghg(:)
    end if
  end if

  return
  end subroutine interp_radforce_scenario

end module rad_force2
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
