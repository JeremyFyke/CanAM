!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine sigxk2x(shtxkj,shxkj, shj,shtj, nk,nk1,ilg,il1,il2, &
                   rgocp)
  !
  !     * jun 10/03 - mlazare.  change 1,lon to il1,il2 (passed in).
  !     * jul 15/88 - m.lazare. previous version sigxk2.
  !
  !     * define sigma**(rgas/cpres) at layers centres and tops.
  !
  implicit none
  integer :: i
  integer, intent(inout) :: il1
  integer, intent(inout) :: il2
  integer, intent(inout) :: ilg
  integer :: k
  integer, intent(inout) :: nk
  integer, intent(inout) :: nk1
  real, intent(inout) :: rgocp

  real, intent(inout), dimension(ilg,nk) :: shtxkj !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,nk) :: shxkj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,nk1) :: shtj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,nk) :: shj !< Variable description\f$[units]\f$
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
  !-----------------------------------------------------------------------
  do  k = 1,nk
    do i = il1,il2
      shxkj (i,k) = shj (i,k) ** rgocp
      shtxkj(i,k) = shtj(i,k) ** rgocp
    end do ! loop 100
  end do ! loop 500

  return
  !-----------------------------------------------------------------------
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
