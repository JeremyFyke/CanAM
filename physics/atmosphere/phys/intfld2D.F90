!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine intfld2D(row2D, rol2D, ilg, il1, il2, nlevs, stepsm)
  !
  !     * mike lazare - jul 31,2009. new routine to do interpolation
  !     *                            of transient ozone.
  !
  implicit none
  real, intent(in) :: stepsm  !< Number of timesteps from current step to date of target field \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: nlevs  !< Number of vertical levels for input 2D data \f$[unitless]\f$
  real, intent(inout), dimension(ilg,nlevs) :: row2D !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,nlevs) :: rol2D !< Variable description\f$[units]\f$
  integer :: i
  integer :: l
  !
  !     * general interpolation.
  !
  do l = 1, nlevs
    do i = il1, il2
      row2D(i,l) = ((stepsm - 1.0) * row2D(i,l) + rol2D(i,l)) / stepsm
    end do
  end do ! loop 20
  !
  return
end subroutine intfld2D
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
