!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine mslp(pmsl,tl,pressg,phis,shjl,ilg,il1,il2)
  !
  !     * july 27, 2005 - m.lazare.
  !
  !     * computes m.s.l. pressure (in mbs).
  !     * the code is pulled from the diagnostic calculation to maintain
  !     * consistency (program gsmslph called by deck mslpr_eta).
  !
  !     * we assume a uniform lapse rate of (dt/dz)=-gam, from reference
  !     * level (lowest layer) to the surface, and then from the surface to sea level.
  !     * the hydrostatic equation and constant-lapse rate equation are
  !     * used first to determine "SURFACE TEMPERATURE".
  !
  use phys_consts, only : grav, rgas
  implicit none
  integer, intent(inout) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg) :: pmsl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg) :: phis !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: shjl   !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter :: gam = 0.0065
  !==================================================================
  !
  !
  real :: fact
  real :: gamrgog
  integer :: il
  real :: tbar
  real :: ts
  !==========================================================================
  gamrgog = gam * rgas/grav
  fact    = 0.5 * gam /grav
  do il = il1,il2
    ts       = tl(il) / shjl(il) ** gamrgog
    tbar     = ts + fact * phis(il)
    pmsl(il) = 0.01 * pressg(il) * exp(phis(il)/(rgas * tbar))
  end do ! loop 200
  !
  return
end subroutine mslp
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
