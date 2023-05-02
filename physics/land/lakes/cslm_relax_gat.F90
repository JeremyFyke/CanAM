!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine cslm_relax_gat(tref_gat,ifracref_gat,amsk_gat, &
                          ikmos,nmk,nl,ilg, &
                          tref_row,ifracref_row,amsk_row)

  implicit none

  integer, intent(in) :: nmk
  integer, intent(in) :: nl
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in), dimension(nl) :: tref_row !< ref lake temperature \f$[K]\f$
  real, intent(in), dimension(nl) :: ifracref_row !< ref lake ice fraction [0,1] \f$[N/A]\f$
  real, intent(in), dimension(nl) :: amsk_row !< relaxation weight [0,1] \f$[N/A]\f$

  real, intent(out), dimension(ilg) :: tref_gat !< ref lake temperature \f$[K]\f$
  real, intent(out), dimension(ilg) :: ifracref_gat !< ref lake ice fraction [0,1] \f$[N/A]\f$
  real, intent(out), dimension(ilg) :: amsk_gat !< relaxation weight [0,1] \f$[N/A]\f$
  !
  integer, intent(in), dimension(ilg) :: ikmos

  integer :: k


  do k = 1,nmk
     tref_gat(k) = tref_row(ikmos(k))
     ifracref_gat(k) = ifracref_row(ikmos(k))
     amsk_gat(k) = amsk_row(ikmos(k))
  enddo

  return
end subroutine cslm_relax_gat
