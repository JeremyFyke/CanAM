!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module phys_parm_defs

!--- Jason Cole  ...8 Dec 2017

!-------------------------------------------------------------
!--- Set up namelists to hold physical parameters
!-------------------------------------------------------------

!--- This module will hold a list of physical parameters
!--- used in the AGCM.

!--- Define defaults.
implicit none

real ::  pp_solar_const !< Solar "constant", aka the total solar irradiance at 1 AU \f$[Wm^{-2}]\f$
integer :: pp_rdm_num_pert !< Perturbation to the random number generator "seed" \f$[unitless]\f$
real :: pp_mam_damp_gw_time !< Period of time to damp gravity waves at beginning of simulation \f$[s]\f$
real :: pp_vtau_background !< Target background stratospheric optical depth at 550 nm \f$[unitless]\f$
real :: pp_ext_sa_background !< Target background stratospheric extinction at 550 nm \f$[m^{-1}]\f$
real :: pp_e_folding_strat_aerosol !< e-folding for decay of stratospheric aerosols \f$[s]\f$

real :: pp_moon_layer_CO2_fac  !< Scaling factor for CO2 in moon layer \f$[unitless]\f$
real :: pp_moon_layer_N2O_fac  !< Scaling factor for N2O in moon layer \f$[unitless]\f$
real :: pp_moon_layer_CH4_fac  !< Scaling factor for methane in moon layer \f$[unitless]\f$
real :: pp_moon_layer_O3_fac   !< Scaling factor for ozone in moon layer \f$[unitless]\f$
real :: pp_moon_layer_Q_fac    !< Scaling factor for water vapour in moon layer \f$[unitless]\f$


!> If true, calculate, store, and print checksums at various points in the physics
logical :: print_phys_checksums


!--- Adjustable parameters

! Convection, precipitation, clouds
real :: ap_uicefac              ! Ice crystal fall velocity in microphysics (cond11) \f$[cm s$^{-1}]\f$
real :: ap_facaut               ! Autoconversion in Microphysics (cond11) \f$[]\f$
real :: ap_facacc               ! Accretion on cloud microphysics (cond11) \f$[]\f$
real :: ap_cdnc_fac             ! -->parameters for cloud droplet distribution? (cond11) \f$[]\f$
real :: ap_cdnc_exp             ! --> (cond11) \f$[]\f$
real :: ap_scale_scmbf          ! Shallow convection cloud base mass flux, CBMF (evalsc3) \f$[]\f$ 
real :: ap_weight               ! Downdraft evaporation efficiency (cldprpc) \f$[]\f$
real :: ap_fmax               ! maximum updraft fractional entrainment rate (cldprpc) \f$[]\f$
real :: ap_alf                  ! Prognostic closure limiting value of convective mass flux (closur10) \f$[]\f$
real :: ap_taus1                ! Dissipation timescale (closur10) \f$[s]\f$
real :: ap_c0fac                ! Magnitude of the updraft precipitation conversion rate (conv17, contra9, and cldprpc) \f$[]\f$ 
real :: ap_scale_cvsg           ! Convective variance in statistical cloud scheme (statcld5) \f$[]\f$
real :: ap_csigma               ! Large-scale variance in statistical cloud scheme (statcld5) \f$[]\f$
real :: ap_gamma                ! (scprp8, transc10)
real :: ap_amu                  ! lateral cloud mixing of shallow convection (scprp8) \f$[]\f$
real :: ap_aphi                 ! cloud-top mixing of shallow convection (scprp8) \f$[]\f$
real :: ap_deep_conv_vmasfc     ! virtual mass parameter (cldprpcaed.F90)
real :: ap_deep_conv_dragfac    ! momentum drag factor caused by the vertical motions of the deep convection cells (cldprpcaed.F90)
real :: ap_deep_conv_c0sund     ! inverse length scale to obtain conversion rates of water vapour to liquid (cldprpcaed.F90)
real :: ap_deep_conv_qlthres    ! condensate mixing ratio threshold for precipitation production (cldprpcaed.F90)
real :: ap_deep_conv_wrkthres   ! minimal required energy for deep convection (closur10aed.F90)
real :: ap_deep_conv_lambda     ! proportionality relating vertically integrated convective kinetic energy to mass base flux (closur10aed.F90)
real :: ap_deep_conv_yp_pwr     ! power of the vertically integrated convective kinetic energy and how it relates to the mass base flux (closur10aed.F90)
real :: ap_deep_conv_taudis     ! Dissipation time scale for fixed decay of convection (closur10aed.F90)
real :: ap_deep_conv_tscalfac   ! Sacling factor in dynamical depletion timescale of deep convection (closur10aed.F90)
real :: ap_deep_conv_mfref      ! Reference mass flux for a deep convective cell (closur10aed.F90)
real :: ap_deep_conv_depmin     ! Minimal deep convective cloud height in order to initiate the deep convection code (closur10aed.F90)
real :: ap_deep_conv_scale_cvmc ! Scaling factor to scale the contribution of deep convection to the variance of statistical cloud scheme (conv17.F90)
real :: ap_deep_conv_mudyn      ! dynamical entrainment scaling in updraft (cldprpcaed.F90) 
real :: ap_deep_conv_wmin       ! Minimum wind speed for vertical velocity in convective updraft
real :: ap_deep_conv_lambw
real :: ap_shallow_conv_vmasfc
  
! Gravity wave drag 
real :: ap_gwd_fcrit      ! critical inverse Froude number (gwdfl17) \f$[unitless]\f$                                 
real :: ap_gwd_gphil      ! topographic sharpness parameter  (gwdfl17) \f$[]\f$
real :: ap_gwd_cdblk2d    ! bulk drag coefficients for the 2D components of the sub-grid orography (gwdfl17) \f$[]\f$
real :: ap_gwd_cdblk3d    ! bulk drag coefficients for the 3D components of the sub-grid orography (gwdfl17) \f$[]\f$
real :: ap_gwd_qvcrit     ! critical wind speed that the excess velocity drag does not allow to surpass 
real :: ap_gwd_mam_qvcrit ! critical wind speed that the excess velocity drag does not allow to surpass in MAM mode/spin-up 

!--- Vertical diffusion
real :: ap_vrtdf_rkmin              ! background vertical diffusivity of momentum (vrtdf22) \f$[m s^{-2}]\f$
real :: ap_vrtdf_xlmin              ! minimal turbulent mixing length (vrtdf22) \f$[m]\f$
real :: ap_vrtdf_almc_min_land      ! Asymptotic cloudy mixing length over land (vrtdf22) \f$[m]\f$
real :: ap_vrtdf_almc_min_ocean     ! Asymptotic cloudy mixing length over ocean (vrtdf22) \f$[m]\f$
real :: ap_vrtdf_riinf              ! Asymptotic flux Richardson number for stability cut-off (vrtdf22) \f$[]\f$
real :: ap_vrtdf_prandtl_max        ! Maximum Prandtl number (vrtdf22) \f$[]\f$
real :: ap_vrtdftke_c0              ! Proportionality factor to relate surface Reynolds stresses to surface-layer TKE (vrtdftke) \f$[]\f$
real :: ap_vrtdftke_an2min          ! (vrtdftke) \f$[]\f$
real :: ap_vrtdftke_tkefmin         ! Minimal TKE-value (vrtdftke) \f$[m^{2} s^{-2}]\f$
real :: ap_vrtdf_background_Prandtl ! Prandtl number of the vertical background diffusion
real :: ap_vrtdf_background_Schmidt ! Schmidt number of the vertical background diffusion

!--- Dust emissions
real :: ap_dust_cuscale         ! scale factor for wind stress threshold for dust emissions
real :: ap_dust_soil_moisture_threshold ! soil moisture threshold for dust emissions

!--- Land module
real :: ap_drngat         ! soil drainage parameter \f$[]\f$
real :: ap_ct             ! Heat Ventilation Rate over water (hydcon5) \f$[]\f$

!--- Sea-ice module
real :: ap_seaice_cons    ! Thermal conductivity of snow (oifpst) \f$[W m^{-1} K^{-1}]\f$
real :: ap_seaice_coni    ! Thermal conductivity of sea-ice (oifpst) \f$[W m^{-1} K^{-1}]\f$


!--- namelist used to read in parmsub parameters
!--- This namelist is read in init_phys_parm

namelist /phys_parm/ pp_solar_const,       &
                     pp_rdm_num_pert,      &
                     pp_mam_damp_gw_time,  &
                     pp_vtau_background,   &
                     pp_ext_sa_background, &
                     pp_e_folding_strat_aerosol, &
                     pp_moon_layer_CO2_fac, &
                     pp_moon_layer_N2O_fac, &
                     pp_moon_layer_CH4_fac, &
                     pp_moon_layer_O3_fac, &
                     pp_moon_layer_Q_fac

namelist /adjustable_parm/ ap_uicefac,                  &
                           ap_facaut,                   &
                           ap_facacc,                   &
                           ap_cdnc_fac,                 &
                           ap_cdnc_exp,                 &
                           ap_ct,                       &
                           ap_scale_scmbf,              &
                           ap_weight,                   &
                           ap_fmax,                     &
                           ap_alf,                      &
                           ap_taus1,                    &
                           ap_c0fac,                    &
                           ap_amu,                      &
                           ap_aphi,                     &
                           ap_deep_conv_vmasfc,         & 
                           ap_deep_conv_dragfac,        & 
                           ap_deep_conv_c0sund,         & 
                           ap_deep_conv_qlthres,        &
                           ap_deep_conv_wrkthres,       &
                           ap_deep_conv_lambda,         &   
                           ap_deep_conv_yp_pwr,         &   
                           ap_deep_conv_taudis,         &   
                           ap_deep_conv_tscalfac,       &
                           ap_deep_conv_mfref,          &
                           ap_deep_conv_depmin,         &
                           ap_deep_conv_scale_cvmc,     &    
                           ap_deep_conv_mudyn,          &
                           ap_deep_conv_lambw,          &
                           ap_deep_conv_wmin,           &
                           ap_shallow_conv_vmasfc,      &    
                           ap_vrtdf_rkmin,              &
                           ap_vrtdf_background_Prandtl, &
                           ap_vrtdf_background_Schmidt, & 
                           ap_vrtdf_xlmin,              &
                           ap_vrtdf_almc_min_land,      &
                           ap_vrtdf_almc_min_ocean,     &
                           ap_vrtdf_riinf,              &
                           ap_vrtdf_prandtl_max,        &
                           ap_csigma,                   &
                           ap_scale_cvsg,               &
                           ap_drngat,                   &
                           ap_gwd_fcrit,                &
                           ap_gwd_gphil,                &
                           ap_gwd_cdblk2d,              &
                           ap_gwd_cdblk3d,              &
                           ap_gamma,                    &
                           ap_seaice_cons,              &
                           ap_seaice_coni,              & 
                           ap_dust_cuscale,             &
                           ap_dust_soil_moisture_threshold, &
                           ap_vrtdftke_c0,              &
                           ap_vrtdftke_an2min,          &     
                           ap_vrtdftke_tkefmin,         & 
                           ap_gwd_qvcrit,               &
                           ap_gwd_mam_qvcrit    

namelist /phys_debug/ print_phys_checksums


end module phys_parm_defs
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
