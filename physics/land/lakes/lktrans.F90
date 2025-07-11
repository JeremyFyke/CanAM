!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine lktrans (cq1a,cq1b,cq2a,cq2b,cq3a,cq3b, &
                    blak,il1,il2,ilg,cq1bi,cq2bi,cq3bi)
  !======================================================================
  !     * dec  7/07 - m.mackay.    computes light extinction coefficients
  !     *                         this routine kept for future dynamic
  !        changes to extinction
  !
  implicit none
  !
  ! ----* input fields *------------------------------------------------
  !
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in),dimension(ilg) :: blak !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq1a !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq1b !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq2a !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq2b !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq3a !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq3b !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq1bi !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq2bi !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: cq3bi !< Variable description\f$[units]\f$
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
  ! ----* local variables *------------------------------------------------
  !
  integer :: i

  !======================================================================
  !                cq1a,    cq1b,    cq2a,    cq2b,    cq3a,    cq3b
  ! rayner,1980    0.54,    0.561,   0.30,    6.89,    0.16,    69.0
  !======================================================================
  do i = il1,il2
    ! fixed water values
    cq1a(i) = 0.5817
    cq2a(i) = 0.4183
    cq2b(i) = 6.89
    cq3a(i) = 0.0
    cq3b(i) = 69.0
    ! fixed ice values (from patterson and hamblin, 1988, l &o)
    cq1bi(i) = 1.5
    cq2bi(i) = 20.0
    cq3bi(i) = 69.0

    !======================================================================
    ! cq1b now read in .ini file
    !----------------------------------------------------------------------
    cq1b(i) = blak(i)

  end do ! loop 100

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
