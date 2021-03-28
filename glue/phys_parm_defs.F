!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE PHYS_PARM_DEFS

      !--- Jason Cole  ...8 Dec 2017

      !-------------------------------------------------------------
      !--- Set up namelists to hold physical parameters
      !-------------------------------------------------------------

      !--- This module will hold a list of physical parameters
      !--- used in the AGCM.
      
      !--- Define defaults.

      real ::  pp_solar_const !< Solar "constant", aka the total solar irradiance at 1 AU \f$[Wm^{-2}]\f$
      integer :: pp_rdm_num_pert !< Perturbation to the random number generator "seed" \f$[unitless]\f$
      real :: pp_mam_damp_gw_time !< Period of time to damp gravity waves at beginning of simulation \f$[s]\f$
      real :: pp_vtau_background !< Target background stratospheric optical depth at 550 nm \f$[unitless]\f$
      real :: pp_ext_sa_background !< Target background stratospheric extinction for all wavelengths \f$[m^{-1}]\f$
      real :: pp_decay_rate_strat_aerosol !< Rate of decay for stratospheric aerosols. Value should be exp(-rate) \f$[unitless]\f$
      
      ! For now "switches" are being added to this module.  To be updated later.
      integer :: switch_decay_strat_aerosol !< Switch to control if the stratospheric aerosols decay from initial value \f$[unitless]\f$

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_phys_parm

      namelist /phys_parm/ pp_solar_const,
     &                     pp_rdm_num_pert,
     &                     pp_mam_damp_gw_time,
     &                     pp_vtau_background,
     &                     pp_ext_sa_background,
     &                     pp_decay_rate_strat_aerosol

      namelist /switches/ switch_decay_strat_aerosol
      
      END MODULE PHYS_PARM_DEFS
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
