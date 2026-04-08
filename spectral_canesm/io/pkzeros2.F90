!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine pkzeros2(pkfld,ijpak,ilev)

  !     * may 27, 2003 - m. lazare. new version with "ROW" fields,
  !     *                           internal packing and "WRKS" removed.
  !     * nov 13/87 - r. menard - previous version pkzeros.
  !
  !     * initialize pkfld field to zero in the gcm packing format.
  !
  implicit none
  integer :: l
  integer :: ij
  integer, intent(in) :: ijpak !< Variable description\f$[units]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  real, intent(inout), dimension(ijpak,ilev) :: pkfld !< Variable description\f$[units]\f$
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
  !-------------------------------------------------------------------
  do l = 1,ilev
    do ij = 1,ijpak
      pkfld(ij,l) = 0.
    end do
  end do ! loop 100
  !
  return
end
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
