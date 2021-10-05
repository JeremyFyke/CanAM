!> \file
!> \brief Stores the various model timing and time-interval values.
!!
!! @author Routine author name(s)
!
module times_mod
  real :: delt               !< Timestep for atmospheric model \f$[seconds]\f$
  integer :: iday            !< Julian calendar day of year \f$[day]\f$
  integer :: ifdiff          !<  1 for forward step, 0 for leapfrog step.
  integer :: incd            !<  0 to keep iday fixed, 1 to increment iday normally.
  integer :: kstart
  integer :: ktotal
  integer :: lday            !<  Julian calendar day of next first-day-of-month \f$[day]\f$
  integer :: mday            !< Julian calendar day of next mid-month \f$[day]\f$
  integer :: mdayt           !< Julian calendar day of next mid-month for forcing fields \f$[day]\f$
  integer :: ndays
  integer :: newrun          !< 1 at the start of a new run
                             !< 0 for restart inside a run
  integer :: nsecs

  save
end module times_mod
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
