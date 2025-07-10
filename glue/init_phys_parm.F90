!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine init_phys_parm(phys_parm_iu, mynode)
  !***********************************************************************
  ! Read physical parameter values from a file named PHYS_PARM
  !
  ! Input
  !   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
  !
  ! Jason Cole ...8 Dec 2017
  !***********************************************************************

  use phys_parm_defs
  use agcm_types_mod,   only: phys_options
  use iso_fortran_env, only : STDERR=>error_unit
  use iso_fortran_env, only : STDOUT=>output_unit

  implicit none

  !--- Input
  integer(kind=4), intent(in) :: mynode       !<Variable description\f$[units]\f$
  integer,   intent(in) :: phys_parm_iu !<PHYS_PARM file unit number\f$[unit-less]\f$
  !==================================================================
  ! PHYSICAL (ADJUSTABLE) PARAMETERS
  !
  ! Define and document here any adjustable parameters.
  ! This should be variable described using the Doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! Here is an example,
  !
  ! REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--- Local
  integer :: phys_parm_err
  character(len=128) :: line

  !-----------------------------------------------------------------------
  !--- Set the physical parameter defaults
  pp_solar_const = 1361.0                   ! Units => W/m^2
  pp_rdm_num_pert = 0                       ! Unitless
  pp_mam_damp_gw_time = 1209600.0           ! Units => Seconds
  pp_vtau_background = 1.0E-4               ! Unitless (pre-CMIP6 value)
  pp_ext_sa_background = 14.0E-5            ! Units => m^-1
  pp_e_folding_strat_aerosol = 31536000.0   ! Units => seconds

  !--- Settings for the "moon layer" in the radiation code
  pp_moon_layer_CO2_fac = 1.0 ! Scaling factor for CO2 in moon layer \f$[unitless]\f$
  pp_moon_layer_N2O_fac = 0.2 ! Scaling factor for N2O in moon layer \f$[unitless]\f$
  pp_moon_layer_CH4_fac = 0.4 ! Scaling factor for methane in moon layer \f$[unitless]\f$
  pp_moon_layer_O3_fac = 0.3  ! Scaling factor for ozone in moon layer \f$[unitless]\f$
  pp_moon_layer_Q_fac = 1.0   ! Scaling factor for water vapour in moon layer \f$[unitless]\f$
  
  print_phys_checksums = .false.           ! If true, print checksums of physici

  !##############################################################################
  !--- Set the adjustable parameter defaults

  ! Dust emission
  ap_dust_cuscale = 1.6         ! scale factor for wind stress threshold in dust emiision \f$[]\f$
  ap_dust_soil_moisture_threshold = 0.25    ! soil moisture threshold for dust emissions \f$[]\f$

  ! Convection, precipitation, cloud paramters
  ap_uicefac = 4200.0           ! Ice crystal fall velocity in microphysics (cond11) \f$[s^{-1}]\f$
  ap_facaut = 0.1203704         ! Autoconversion in Microphysics (cond11) \f$[]\f$
  ap_facacc = 15.0              ! Accretion on cloud microphysics (cond11) \f$[]\f$
  ap_cdnc_fac = 60              ! Scaling factor for cloud droplet number concentration (cond11) \f$[]\f$
  ap_cdnc_exp = 0.2             ! Exponent for cloud droplet number concentration in (cond11) \f$[]\f$
  ap_scale_scmbf = 0.03         ! Shallow convection cloud base mass flux, CBMF (evalsc3) \f$[]\f$
  ap_weight = 0.75              ! Downdraft evaporation efficiency (cldprpc) \f$[]\f$
  ap_fmax = 0.0002              ! maximum updraft fractional entrainment rate (cldprpc) \f$[]\f$
  ap_alf = 5.0E+8               ! Prognostic closure limiting value of convective mass flux (closur10) \f$[]\f$
  ap_taus1 = 21600.0            ! Dissipation timescale (closur10) \f$[s]\f$
  ap_c0fac = 0.02               ! Magnitude of the updraft precipitation conversion rate (conv17, contra9, and cldprpc) \f$[]\f$
  ap_scale_cvsg = 3.0E-3        ! Convective variance in statistical cloud scheme (statcld5) \f$[]\f$
  ap_csigma = 0.2               ! Large-scale variance in statistical cloud scheme (statcld5) \f$[]\f$
  ap_gamma = 5                  !    (scprp8, transc10) \f$[]\f$
  ap_amu = 4.5                  ! lateral cloud mixing of shallow convection (scprp8) \f$[]\f$
  ap_aphi = 4.E-04              ! cloud-top mixing of shallow convection (scprp8) \f$[]\f$
  ap_deep_conv_vmasfc = 1.0     ! virtual mass parameter (cldprpcaed.F90)
  ap_deep_conv_dragfac = 1e-4   ! momentum drag factor caused by the vertical motions of the deep convection cells (cldprpcaed.F90)
  ap_deep_conv_c0sund = 2e-2    ! inverse length scale to obtain conversion rates of water vapour to liquid (cldprpcaed.F90)
  ap_deep_conv_qlthres = 5e-4   ! condensate mixing ratio threshold for precipitation production (cldprpcaed.F90)
  ap_deep_conv_wrkthres = 10.   ! minimal required energy for deep convection (closur10aed.F90)
  ap_deep_conv_lambda = 2.4e+6  ! proportionality relating vertically integrated convective kinetic energy to mass base flux (closur10aed.F90)
  ap_deep_conv_yp_pwr = 0.2     ! power of the vertically integrated convective kinetic energy and how it relates to the mass base flux (closur10aed.F90)
  ap_deep_conv_taudis = 18000.  ! Dissipation time scale for fixed decay of convection (closur10aed.F90)
  ap_deep_conv_tscalfac = 1.0   ! Sacling factor in dynamical depletion timescale of deep convection (closur10aed.F90)
  ap_deep_conv_mfref = 0.005    ! Reference mass flux through a deep convective cell (closur10aed.F90)
  ap_deep_conv_depmin = 0       ! Minimal deep convective cloud height in order to initiate the deep convection code (closur10aed.F90)
  ap_deep_conv_scale_cvmc = 0.  ! Scaling factor to scale the contribution of deep convection to the variance of statistical cloud scheme (conv17.F90)
  ap_deep_conv_mudyn = 0.33333  ! dynamical entrainment scaling in updraft (cldprpcaed.F90)
  ap_deep_conv_wmin = 0.5       ! Minumum vertical wind speed (conv17.F90)
  ap_deep_conv_lambw = 2.5

  ap_shallow_conv_vmasfc = 1.5


  ! Gravity wave drag
  ap_gwd_fcrit = 0.35     ! critical inverse Froude number (gwdfl17) \f$[unitless]\f$
  ap_gwd_gphil = 2.0      ! topographic sharpness parameter (gwdfl17) \f$[]\f$
  ap_gwd_cdblk2d = 1.0    ! bulk drag coefficients for the 2D components of the sub-grid orography (gwdfl17) \f$[]\f$
  ap_gwd_cdblk3d = 0.5    ! bulk drag coefficients for the 3D components of the sub-grid orography (gwdfl17) \f$[]\f$
  ap_gwd_qvcrit = 90.     ! critical wind speed that the excess velocity drag does not allow to surpass 
  ap_gwd_mam_qvcrit = 50. ! critical wind speed that the excess velocity drag does not allow to surpass in MAM mode/spin-up

  ! Vertical diffusion
  ap_vrtdf_rkxmin = 0.1           ! background vertical diffusivity of tracers (vrtdf22) \f$[m s^{-2}]\f$
  ap_vrtdf_rkmn = 0.1             ! background vertical diffusivity of momentum (vrtdf22) \f$[m s^{-2}]\f$
  ap_vrtdf_rkhmin = 0.1           ! background vertical diffusivity of temperature (vrtdf22) \f$[m s^{-2}]\f$
  ap_vrtdf_rkqmin = 0.1           ! background vertical diffusivity of moisture (vrtdf22) \f$[m s^{-2}]\f$
  ap_vrtdf_xlmin = 10.0           ! minimal turbulent mixing length (vrtdf22) \f$[m]\f$
  ap_vrtdf_almc_min_land = 600.0  ! Asymptotic cloudy mixing length over land (vrtdf22) \f$[m]\f$
  ap_vrtdf_almc_min_ocean = 600.0 ! Asymptotic cloudy mixing length over ocean (vrtdf22) \f$[m]\f$
  ap_vrtdf_riinf = 0.25           ! Asymptotic flux Richardson number for stability cut-off (vrtdf22) \f$[]\f$
  ap_vrtdf_prandtl_max = 3        ! Maximum Prandtl number (vrtdf22) \f$[]\f$
  ap_vrtdftke_c0 = 5.88           ! Proportionality factor to relate surface Reynolds stresses to surface-layer TKE (vrtdftke) \f$[]\f$
  ap_vrtdftke_an2min = 5e-6       ! (vrtdftke) \f$[]\f$
  ap_vrtdftke_tkefmin = 10        ! Minimal TKE-value (vrtdftke) \f$[m^{2} s^{-2}]\f$
  
  ! Land module
  ap_drngat = 0.1           ! soil drainage parameter \f$[]\f$
  ap_ct = 1.00E-3           ! Heat Ventilation Rate over water (hydcon5) \f$[]\f$

  ! Sea-ice module
  ap_seaice_cons = 0.3054645  ! Thermal conductivity of snow (oifpst10) \f$[W m^{-1} K^{-1}]\f$
  ap_seaice_coni = 2.25       ! Thermal conductivity of sea-ice (oifpst10) \f$[W m^{-1} K^{-1}]\f$


  !###################################################################################3
  !--- Read physical parameter set in parmsub from a namelist
  rewind(phys_parm_iu)
  read(phys_parm_iu,nml=phys_parm)
  if (mynode == 0) then
    write(STDOUT,*)' '
    write(STDOUT,phys_parm)
    write(STDOUT,*)' '
  endif

  rewind(PHYS_PARM_IU)
  read(PHYS_PARM_IU,nml=phys_debug,iostat=phys_parm_err)
  if (mynode == 0 .and. phys_parm_err /= 0) then
    write(STDOUT,*) "WARNING: Unable to read phys_debug namelist from PHYS_PARM"
  endif

  rewind(phys_parm_iu)
  read(phys_parm_iu, nml=adjustable_parm, iostat=phys_parm_err)
  if (mynode == 0) then
    write(STDOUT,*)' '
    if ( phys_parm_err == 0 ) then
      write(STDOUT,adjustable_parm)
    else if ( phys_parm_err > 0 ) then
      write(STDOUT, *) ' Error in reading the adjustable_parm namelist section '
      backspace(phys_parm_iu)
      read(phys_parm_iu, '(A)') line
      write(STDOUT, *) ' Invalid line in namelist is ', trim(line)
    else
      write(6,*) "WARNING: Unable to read the adjustable_parm", &
           " namelist from PHYS_PARM - using the default values."
    end if
    write(STDOUT,*)' '
  end if

end subroutine init_phys_parm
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
