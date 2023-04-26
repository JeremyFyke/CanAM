!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine cslm_bc_gat(sbc_gat, &
                       ikmos,nmk,nl,ilg, &
                       sbc_row)


  real, intent(in), dimension(nl) :: sbc_row !< skin-layer lake bc \f$[W/m^2]]\f$
  real, intent(out), dimension(ilg) :: sbc_gat !< gathered skin-layer lake bc \f$[W/m^2]]\f$


  integer, intent(in) :: nmk
  integer, intent(in) :: nl
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: k
  !
  integer, intent(in), dimension(ilg) :: ikmos

    do k = 1,nmk
       sbc_gat (k) = sbc_row (ikmos(k))
    enddo
return

end subroutine cslm_bc_gat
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
