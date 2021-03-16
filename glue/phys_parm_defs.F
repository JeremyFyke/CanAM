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
      !> If true, calculate, store, and print checksums at various points in the physics
      logical :: print_phys_checksums

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_phys_parm

      namelist /phys_parm/ pp_solar_const,
     &                     pp_rdm_num_pert,
     &                     pp_mam_damp_gw_time

      namelist /phys_debug/ print_phys_checksums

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
