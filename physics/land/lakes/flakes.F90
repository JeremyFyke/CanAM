!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine flakes(lticrow,ltsnrow,ldmxrow,ltavrow,ltmxrow, &
                  ltwbrow,lshprow,lzicrow,lzsnrow, &
                  ikmos,jkmos,nmk,nl,ilg, &
                  lticgat,ltsngat,ldmxgat,ltavgat,ltmxgat, &
                  ltwbgat,lshpgat,lzicgat,lzsngat)
  !
  !     * dec 07/2016 - m.lazare. scatter operation for flake tile variables.
  !
  implicit none
  !
  integer, intent(in) :: nmk !< Variable description\f$[units]\f$
  integer, intent(in) :: nl !< Variable description\f$[units]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: k !< Variable description\f$[units]\f$
  !
  !     * lake tile parameters.
  !
  real, intent(inout), dimension(nl) :: lticrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: ltsnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: ldmxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: ltavrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: ltmxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: ltwbrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: lshprow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: lzicrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nl) :: lzsnrow !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg) :: lticgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ltsngat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ldmxgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ltavgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ltmxgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ltwbgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: lshpgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: lzicgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: lzsngat !< Variable description\f$[units]\f$
  !
  integer, intent(in), dimension(ilg) :: ikmos !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: jkmos !< Variable description\f$[units]\f$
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
  !     * scatter lake relevant variables out of
  !     * water-tile gat arrays
  !
  do k = 1,nmk
    lticrow (ikmos(k)) = lticgat (k)
    ltsnrow (ikmos(k)) = ltsngat (k)
    ldmxrow (ikmos(k)) = ldmxgat (k)
    ltavrow (ikmos(k)) = ltavgat (k)
    ltmxrow (ikmos(k)) = ltmxgat (k)
    ltwbrow (ikmos(k)) = ltwbgat (k)
    lshprow (ikmos(k)) = lshpgat (k)
    lzicrow (ikmos(k)) = lzicgat (k)
    lzsnrow (ikmos(k)) = lzsngat (k)
  end do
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
