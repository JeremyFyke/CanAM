!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine name(nam,ic,int)

  !     * nov 04/97 - m.holzer,r.harvey. like "NOM" except writes out in
  !     *                                format "XM01".
  !     * april 26/90 - j. de grandpre (u.q.a.m.)
  !
  !     * subroutine qui definie le nom des champs associe aux differents
  !     * traceurs en fonction du nombre de traceurs.

  implicit none
  integer, intent(inout) :: int
  integer :: n1
  integer :: n2

  character*8, intent(inout) :: nam !<
  character*1, intent(inout) :: ic(2) !< Variable description\f$[units]\f$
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

  !----------------------------------------------------------------------
  !===  n3=int/100
  !===  nn=int-n3*100
  n2=int/10
  n1=int-n2*10
  if (int>99) call                           xit('NAME',-1)
  if (ic(2)==' ') ic(2)='0'
  write(nam,1000) ic,n2,n1

  1000 format(2a1,2i1,'    ')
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
