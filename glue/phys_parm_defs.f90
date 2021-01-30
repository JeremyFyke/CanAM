!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module phys_parm_defs

  !--- jason cole  ...8 dec 2017

  !-------------------------------------------------------------
  !--- set up namelists to hold physical parameters
  !-------------------------------------------------------------

  !--- this module will hold a list of physical parameters
  !--- used in the agcm.

  !--- define defaults.
  implicit none
  real :: pp_solar_const
  integer :: pp_rdm_num_pert

  !--- namelist used to read in parmsub parameters
  !--- this namelist is read in init_phys_parm

  namelist /phys_parm/ pp_solar_const, &
                      pp_rdm_num_pert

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
