!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine swapf1x(fout,fin,ilev,nlat,ilat,joff,ilh)

  !     * aug 3/2003 - m.lazare. like swapf1 except output array
  !     *                        is fout(2,ilh,nlat,ilev) instead of
  !     *                        f(ilev,nlat,2,ilh), and input array
  !     *                        is over all ilat latitudes (no
  !     *                        works work array).
  !     * nov 12/92. -  a.j.stacey. previous version swapf1.
  !
  !     * transpose fin(2,ilev,ilat,ilh) to fout(2,ilh,nlat,ilev) for
  !     * this task.
  !
  implicit none
  integer, intent(in) :: ilat
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilh
  integer, intent(in) :: joff
  integer, intent(in) :: nlat

  real, intent(in), dimension(2,ilev,ilat,ilh) :: fin !< Variable description\f$[units]\f$
  real, intent(out), dimension(2,ilh,nlat,ilev) :: fout !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  integer :: i
  integer :: j
  integer :: l
  !-----------------------------------------------------------------------
  do l=1,ilev
    do j=1,nlat
      do i=1,ilh
        fout(1,i,j,l) = fin(1,l,joff+j,i)
        fout(2,i,j,l) = fin(2,l,joff+j,i)
      end do
    end do
  end do
  !
  return
end subroutine swapf1x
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
