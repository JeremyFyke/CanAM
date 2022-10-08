!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getmdayt(mdayt,mdayt1,iday,mon,mon1)
  !
  !     * may 10/12 - m.lazare. new routine to get "MDAYT",
  !     *                       and previous value "MDAYT1",
  !     *                       (latter required at kount=0
  !     *                       only). "MON" and "MON1" are
  !     *                       also output for use in
  !     *                       getwfh2,getach2 where month
  !     *                       index (1-12) is used instead
  !     *                       in ibuf(2).
  !
  !     * sets "MDAYT", ie mid-month day of next target month.
  !     * also, for use at kount=0 only, determine previous
  !     * mid-month value.
  !     * "MON" and "MON1" are also output for use in
  !     * getwfh2,getach2 where month index (1-12) is used
  !     * instead in ibuf(2).
  !
  implicit none
  !
  integer, intent(in)  :: iday   !< Julian calendar day of year \f$[day]\f$
  integer, intent(out) :: mdayt   !< Julian calendar day of next mid-month for forcing fields \f$[day]\f$
  integer, intent(out) :: mdayt1  !< Variable description\f$[units]\f$
  integer, intent(out) :: mon !< Variable description\f$[units]\f$
  integer, intent(out) :: mon1 !< Variable description\f$[units]\f$
  integer*4 :: mynode !<
  integer, dimension(12) :: mmd !<
  integer :: l !<
  integer :: m !<
  integer :: n !<
  logical :: ok !<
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

  !
  common /mpinfo/ mynode
  !
  data  mmd/ 16, 46, 75,106,136,167,197,228,259,289,320,350/
  !----------------------------------------------------------------------
  !     * get new mid-month day.
  !
  m=0
  do n=1,12
    if (iday>=mmd(n)) m=n+1
  end do ! loop 5
  if (m==0 .or. m==13) m=1
  mdayt=mmd(m)
  mon=m
  if (mynode==0) write(6,6020) mdayt
  !
  !     * now, get previous mid-month target for initialization at kount=0.
  !
  l=m-1
  if (l==0) l=12
  mdayt1=mmd(l)
  mon1=l
  !---------------------------------------------------------------------
  6020 format('0',3x,' MDAYT RESET TO',i6)
  return
end subroutine getmdayt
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
