!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module debaexe
  implicit none

  integer, parameter :: tile_bigsize = 10
!
! Surface tiles information
!
  integer :: iltnam, iktnam, iwtnam
  common /iltile/ iltnam (tile_bigsize)
  common /iktile/ iktnam (tile_bigsize)
  common /iwtile/ iwtnam (tile_bigsize)

  integer :: iulak, irlwt, irlic, iowat, iosic
  common /istind  / iulak, irlwt, irlic, iowat, iosic

 end module debaexe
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
