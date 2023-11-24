!>\file
!>\brief Purpose:
!!
!! @author David Plummer
!
module trregrp_mod

implicit none ; private

public :: trregrpa, trregrpb

contains

! ------------------------------------------------------------------------------
subroutine trregrpa (xg, xaddrol, il1, il2)

! This subroutine corrects the concentration of certain species coming into
! physics by constraining their sum by an additional, more loosely defined
! family.
!
! The larger family does occasionally have 'holes', so a special case is
! required to deal with the partitioning to avoid returning extremely small
! values created by the product of two minimum values.
!
! NOTE: the HOLEFIL3 routine is called just before TRREGRPA so that each
!       individual tracer has positive values.
!
! Called by: core18p.F90
! ------------------------------------------------------------------------------

  use msizes, only : ilg, ilev, ntrac
  use tracers_info_mod, only: itnx, itny, itn5, itn7, itc4, itcy, itcz, &
                              itf1, itf2, itf3, itf4, itf5, itf6, itc7, &
                              itc9, itbz, itbx, ithb, itcb, itbf, itdb, &
                              modl_tracers

  implicit none

  integer, intent(in) :: il1, il2

  real, dimension(ilg,ilev,ntrac), intent(inout) :: xg
  real, dimension(ilg,ilev,ntrac), intent(out)   :: xaddrol

! Local variables
  integer :: i, l

  real :: wrk1, wrk2
  real, dimension(ilg,ilev) :: trrewrk
  real, dimension(ntrac)    :: tmin

! ------------------------------------------------------------------------------

! Minimum values for tracers
  tmin(1:ntrac) = modl_tracers(1:ntrac)%tmin

! NOx, HNO3, HNO4 and ClONO2 are constrained by advected NOy family
  do l=1,ilev
    do i=il1,il2
      if (xg(i,l,itny) > 10.0*tmin(itny)) then
        wrk1 = xg(i,l,itny) / ( xg(i,l,itnx) + xg(i,l,itn5) &
             + xg(i,l,itn7) + xg(i,l,itc4) )
        xg(i,l,itnx) = wrk1*xg(i,l,itnx)
        xg(i,l,itn5) = wrk1*xg(i,l,itn5)
        xg(i,l,itn7) = wrk1*xg(i,l,itn7)
        xg(i,l,itc4) = wrk1*xg(i,l,itc4)

      else
        xg(i,l,itnx) = 0.25*xg(i,l,itny)
        xg(i,l,itn5) = 0.25*xg(i,l,itny)
        xg(i,l,itn7) = 0.25*xg(i,l,itny)
        xg(i,l,itc4) = 0.25*xg(i,l,itny)
      endif
    enddo
  enddo

! Cl_tot constrained by advected Clz family
  do l = 1, ilev
    do i = il1, il2
      if (xg(i,l,itcz) > 10.0*tmin(itcz)) then
        wrk1 = xg(i,l,itcz) / ( xg(i,l,itcy)       + 3.0*xg(i,l,itf1) &
             + 2.0*xg(i,l,itf2) + 4.0*xg(i,l,itf3) + 3.0*xg(i,l,itf4) &
             + xg(i,l,itf5) +  xg(i,l,itf6) )
        xg(i,l,itcy) = wrk1*xg(i,l,itcy)
        xg(i,l,itf1) = wrk1*xg(i,l,itf1)
        xg(i,l,itf2) = wrk1*xg(i,l,itf2)
        xg(i,l,itf3) = wrk1*xg(i,l,itf3)
        xg(i,l,itf4) = wrk1*xg(i,l,itf4)
        xg(i,l,itf5) = wrk1*xg(i,l,itf5)
        xg(i,l,itf6) = wrk1*xg(i,l,itf6)

      else
        xg(i,l,itcy) = xg(i,l,itcz) / 7.0
        xg(i,l,itf1) = xg(i,l,itcz) / 21.0
        xg(i,l,itf2) = xg(i,l,itcz) / 14.0
        xg(i,l,itf3) = xg(i,l,itcz) / 28.0
        xg(i,l,itf4) = xg(i,l,itcz) / 21.0
        xg(i,l,itf5) = xg(i,l,itcz) / 7.0
        xg(i,l,itf6) = xg(i,l,itcz) / 7.0
      endif
    enddo
  enddo

! Apply constraint on reactive chlorine. This correction over-writes the
! earlier modification on ClONO2.
  do l = 1, ilev
    do i = il1, il2
      trrewrk(i,l) = xg(i,l,itc4)
    enddo
  enddo

  wrk2 = 1.0 / 3.0
  do l = 1, ilev
    do i = il1, il2
      if (xg(i,l,itcy) > 10.0*tmin(itcy)) then
        wrk1 = xg(i,l,itcy) / ( xg(i,l,itc9) + xg(i,l,itc7) + xg(i,l,itc4) )
        xg(i,l,itc9) = wrk1*xg(i,l,itc9)
        xg(i,l,itc7) = wrk1*xg(i,l,itc7)
        xg(i,l,itc4) = wrk1*xg(i,l,itc4)

      else
        xg(i,l,itc9) = wrk2*xg(i,l,itcy)
        xg(i,l,itc7) = wrk2*xg(i,l,itcy)
        xg(i,l,itc4) = wrk2*xg(i,l,itcy)
      endif
    enddo
  enddo

  do l = 1, ilev
    do i = il1, il2
      trrewrk(i,l) = trrewrk(i,l) - xg(i,l,itc4)
    enddo
  enddo

! For points with enough NOy, attempt to re-establish the constraints on NOy
! by correcting NOx, HNO4, and HNO3.
  do l = 1, ilev
    do i = il1, il2
      if (xg(i,l,itny) > 1.0e-09) then
        wrk1 = trrewrk(i,l) / ( xg(i,l,itnx) + xg(i,l,itn5) + xg(i,l,itn7) )
        xg(i,l,itnx) = (1.0 + wrk1)*xg(i,l,itnx)
        xg(i,l,itn5) = (1.0 + wrk1)*xg(i,l,itn5)
        xg(i,l,itn7) = (1.0 + wrk1)*xg(i,l,itn7)
      endif
    enddo
  enddo

! BrOy, HBr, CH3Br, CHBr3 and CH2Br2 are constrained by the advected
! total Br (Brz) family
  do l = 1, ilev
    do i = il1, il2
      if (xg(i,l,itbz) > 10.0*tmin(itbz)) then
        wrk1 = xg(i,l,itbz) / (xg(i,l,itbx) + xg(i,l,ithb) &
             + xg(i,l,itcb) + 3.0*xg(i,l,itbf) + 2.0*xg(i,l,itdb))
        xg(i,l,itbx) = wrk1*xg(i,l,itbx)
        xg(i,l,ithb) = wrk1*xg(i,l,ithb)
        xg(i,l,itcb) = wrk1*xg(i,l,itcb)
        xg(i,l,itbf) = wrk1*xg(i,l,itbf)
        xg(i,l,itdb) = wrk1*xg(i,l,itdb)

      else
        xg(i,l,itbx) = 0.2*xg(i,l,itbz)
        xg(i,l,ithb) = 0.2*xg(i,l,itbz)
        xg(i,l,itcb) = 0.2*xg(i,l,itbz)
        xg(i,l,itbf) = 0.2*xg(i,l,itbz)/3.0
        xg(i,l,itdb) = 0.2*xg(i,l,itbz)/2.0
      endif
    enddo
  enddo

! Set the hole-filling mass to zero to turn off the mass correction for
! the species constrained by the larger families
  xaddrol(:,:,itnx) = 0.0
  xaddrol(:,:,itn5) = 0.0
  xaddrol(:,:,itn7) = 0.0
  xaddrol(:,:,itc9) = 0.0
  xaddrol(:,:,itc7) = 0.0
  xaddrol(:,:,itc4) = 0.0
  xaddrol(:,:,itcy) = 0.0
  xaddrol(:,:,itf1) = 0.0
  xaddrol(:,:,itf2) = 0.0
  xaddrol(:,:,itf3) = 0.0
  xaddrol(:,:,itf4) = 0.0
  xaddrol(:,:,itf5) = 0.0
  xaddrol(:,:,itf6) = 0.0
  xaddrol(:,:,itbx) = 0.0
  xaddrol(:,:,ithb) = 0.0
  xaddrol(:,:,itcb) = 0.0
  xaddrol(:,:,itbf) = 0.0
  xaddrol(:,:,itdb) = 0.0

  return
end subroutine trregrpa

! -----------------------------------------------------------------------------

subroutine trregrpb (xorow, il1, il2)

! On exiting from physics, the larger families are set as the sum of the
! individual advected components.
!
! Advected NOy is the sum of advected NOx, HNO3, HNO4 and ClONO2
! Advected Cly is the sum of ClOy, HCl and ClONO2
! Advected Clz is the sum of advected Cly, F-11, F-12, CCl4, CH3CCl3,
!                                     HCFC-22 and CH3Cl
! Advected Brz is the sum of advected BrOy, HBr, CH3Br, CHBr3 and CH2Br2
!
! Called from core18p.F90
! -----------------------------------------------------------------------------

  use msizes, only : ilg, ilev, ntrac
  use tracers_info_mod, only: itnx, itny, itn5, itn7, itc4, itcy, itcz, &
                              itf1, itf2, itf3, itf4, itf5, itf6, itc7, &
                              itc9, itbz, itbx, ithb, itcb, itbf, itdb
  implicit none

  integer, intent(in) :: il1, il2

  real, dimension(ilg,ilev,ntrac), intent(inout) :: xorow

! Local variables
  integer :: i,l
  real :: wrk1

! -----------------------------------------------------------------------------

  do l=1,ilev
    do i=il1,il2
      xorow(i,l,itny) = xorow(i,l,itnx) + xorow(i,l,itn5)     &
                      + xorow(i,l,itn7) + xorow(i,l,itc4)
      xorow(i,l,itbz) = xorow(i,l,itbx) + xorow(i,l,ithb)     &
                      + xorow(i,l,itcb) + 3.0*xorow(i,l,itbf) &
                      + 2.0*xorow(i,l,itdb)
    enddo
  enddo

  do l = 1, ilev
    do i = il1, il2
      wrk1 = xorow(i,l,itc9) + xorow(i,l,itc7) + xorow(i,l,itc4)
      xorow(i,l,itcy) = wrk1
      xorow(i,l,itcz) = wrk1 + 3.0*xorow(i,l,itf1) + 2.0*xorow(i,l,itf2) &
                      + 4.0*xorow(i,l,itf3) + 3.0*xorow(i,l,itf4)        &
                      +     xorow(i,l,itf5) + xorow(i,l,itf6)
    enddo
  enddo

  return
end subroutine trregrpb

! -----------------------------------------------------------------------------

end module trregrp_mod
