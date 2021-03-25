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

      real ::  pp_solar_const
      integer :: pp_rdm_num_pert
      real :: pp_mam_damp_gw_time

      real :: ap_uicefac
      real :: ap_facaut
      real :: ap_facacc
      real :: ap_cdnc_fac
      real :: ap_cdnc_exp
      real :: ap_cdnc_scale
      real :: ap_ct
      real :: ap_scale_scmbf
      real :: ap_weight
      real*8 :: ap_fmax
      real :: ap_alf
      real :: ap_taus1
      real :: ap_c0fac
      real :: ap_rkxmin
      real :: ap_rkmn
      real :: ap_rkhmin
      real :: ap_rkqmin
      real :: ap_xlmin
      real :: ap_almc_min
      real :: ap_csigma
      real :: ap_scale_cvsg
      real :: ap_drngat

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_phys_parm

      namelist /phys_parm/ pp_solar_const,
     &                     pp_rdm_num_pert,
     &                     pp_mam_damp_gw_time

      namelist /adjustable_parm/ ap_uicefac,
     &                           ap_facaut,
     &                           ap_facacc,
     &                           ap_cdnc_fac,
     &                           ap_cdnc_exp,
     &                           ap_cdnc_scale,
     &                           ap_ct,
     &                           ap_scale_scmbf,
     &                           ap_weight,
     &                           ap_fmax,
     &                           ap_alf,
     &                           ap_taus1,
     &                           ap_c0fac,
     &                           ap_rkxmin,
     &                           ap_rkmn,
     &                           ap_rkhmin,
     &                           ap_rkqmin,
     &                           ap_xlmin,
     &                           ap_almc_min,
     &                           ap_csigma,
     &                           ap_scale_cvsg,
     &                           ap_drngat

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
