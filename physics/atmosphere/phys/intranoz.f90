!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine intranoz(ozrow,ozrol, &
                    ilg,il1,il2,levoz,delt,gmt,iday,mday)
  !
  !     * mike lazare - jul 31,2009. new routine to do interpolation
  !     *                            of transient ozone.
  !
  implicit none
  real, intent(inout) :: delt
  real :: fmsec
  real, intent(inout) :: gmt
  integer :: i
  integer, intent(inout) :: iday
  integer, intent(inout) :: il1
  integer, intent(inout) :: il2
  integer, intent(inout) :: ilg
  integer :: l
  integer, intent(inout) :: levoz
  integer, intent(inout) :: mday
  real :: sec0
  real :: secsm
  !
  real, intent(inout), dimension(ilg,levoz) :: ozrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levoz) :: ozrol !< Variable description\f$[units]\f$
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
  !--------------------------------------------------------------------
  !     * compute the number of timesteps from here to mday.
  !
  sec0 = real(iday) * 86400. + gmt
  !
  fmsec = real(mday) * 86400.
  if (fmsec < sec0) fmsec = fmsec + 365. * 86400.
  !
  secsm = fmsec - sec0
  !
  !     * general interpolation.
  !
  do l = 1,levoz
    do i = il1,il2
      ozrow(i,l) = ((secsm - delt) * ozrow(i,l) + delt * ozrol(i,l)) &
                   /secsm
    end do
  end do ! loop 20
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
