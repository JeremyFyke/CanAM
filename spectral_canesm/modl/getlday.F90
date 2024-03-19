!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getlday(lday,iday)
  !
  !     * jul 29/07 - m.lazare. new routine to get "LDAY", based
  !     *                       on "GETZON9" without the ozone.
  !
  !     * sets "LDAY", ie first day of next target month.
  !
  use times_mod, only: start_days_of_months
  implicit none
  !
  integer, intent(in)  :: iday   !< Julian calendar day of year \f$[day]\f$
  integer, intent(out) :: lday   !< Julian calendar day of next first-day-of-month \f$[day]\f$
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

  integer*4 :: mynode !<
  integer :: l !<
  integer :: n !<
  logical :: ok !<
  !
  common /mpinfo/ mynode
  !
  !---------------------------------------------------------------------
  !     * reset lday to first day of the next month.
  !
  l=0
  do n=1,12
    if (iday>=start_days_of_months(n)) l=n+1
  end do
  if (l==13) l=1
  lday=start_days_of_months(l)
  if (mynode==0) write(6,6020) lday
  !---------------------------------------------------------------------
  6020 format('0',3x,' LDAY RESET TO',i6)
  return
end subroutine getlday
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
