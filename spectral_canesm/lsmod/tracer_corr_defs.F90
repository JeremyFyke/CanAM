!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module tracer_corr_defs

  !--- slava kharin  ...30 jul 2019

  !-------------------------------------------------------------
  !--- set up namelists to hold tracer correction parameters
  !-------------------------------------------------------------

  !--- this module will hold a list of tracer correction parameters
  !--- used in the agcm.

  !--- define defaults.
  implicit none
  integer :: reset_tracer_at_kount !<
  integer :: reset_tracer_corr !<
  integer :: reset_xsfx_corr !<

  !--- this namelist is read in init_tracer_corr

  namelist /tracer_corr/ reset_tracer_at_kount, &
                        reset_tracer_corr, &
                        reset_xsfx_corr

end module tracer_corr_defs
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
