!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module solvar2
  implicit none
  integer, parameter :: sv_nts_max = 5414
  integer, parameter :: sv_subands = 12
  real, dimension(sv_subands,sv_nts_max) :: solvts
  real*8, dimension(sv_nts_max) :: solvtimes
  real*8 :: sv_curr_time
  real, save, dimension(sv_subands) :: solv = 0.0
  real, dimension(sv_nts_max) :: sv_wrk
  integer, save :: sv_start_year
  integer, save :: sv_stop_year
  integer, save :: sv_start_month
  integer, save :: sv_stop_month
  integer, save :: sv_nts
  integer, save :: sv_ibuf2
  integer, save :: sv_ibuf7
  real :: sv_days
  character*4 :: sv_ib3
  logical :: found
  !ignoreLint(3)
  real, parameter, dimension(12) :: sv_mm_days = &
                                          (/ 15.5,  45.0,  74.5, 105.0, 135.5, 166.0, &
                                          196.5, 227.5, 258.0, 288.5, 319.0, 349.5/)
end module solvar2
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
