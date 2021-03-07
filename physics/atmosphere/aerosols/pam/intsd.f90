subroutine intsd(fvolo,fphis0,fdphi0,pnum,pmas,pn0,phi0, &
                 psi,phis0,dphi0,wetrc,dryrc, &
                 isdiag,nfilt,ilga,leva,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     integration of aerosol size distribution for diagnostic purposes.
  !     a filter is available for removing unresolved/unrealistic features
  !     of the size distribution.
  !
  !     history:
  !     --------
  !     * feb 10/2010 - k.vonsalzen   newly installed.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  use sdcode
  !
  implicit none
  real :: alfgr
  real :: fdphi1
  real :: fgr
  real :: fph1
  real :: fph2
  real :: fphie1
  real :: fphis1
  real :: frac
  integer :: il
  integer, intent(in) :: ilga
  integer :: is
  integer :: isc
  integer :: isd
  integer, intent(in) :: isdiag
  integer, intent(in) :: isec
  integer :: ist
  integer :: isx
  integer :: l
  integer, intent(in) :: leva
  integer, intent(in) :: nfilt
  real :: phi0t
  real :: rmom3
  !
  real, intent(in), dimension(ilga,leva,isec) :: phis0 !<
  real, intent(in), dimension(ilga,leva,isec) :: dphi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: pnum !<
  real, intent(in), dimension(ilga,leva,isec) :: pmas !<
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !<
  real, intent(in), dimension(ilga,leva,isec) :: psi !<
  real, intent(in), dimension(ilga,leva,isec) :: phi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: wetrc !<
  real, intent(in), dimension(isec)              :: dryrc !<
  real, intent(in), dimension(ilga,leva,isdiag)  :: fphis0 !<
  real, intent(in), dimension(ilga,leva,isdiag)  :: fdphi0 !<
  real, intent(out), dimension(ilga,leva,isdiag) :: fvolo !<
  real, dimension(ilga,leva,isdiag) :: fmom3 !<
  !
  !-----------------------------------------------------------------------
  !     * integrate pla size distribution over given sub-sections.
  !
  rmom3 = 3.
  fmom3 = 0.
  if (isec > 0) then
    do is = 1,isec
      do isd = 1,isdiag
        do l = 1,leva
          do il = 1,ilga
            fph1 = phis0(il,l,is)
            fph2 = phis0(il,l,is) + dphi0(il,l,is)
            if (pnum(il,l,is) > ytiny .and. pmas(il,l,is) > ytiny &
                .and. abs(psi(il,l,is) - yna) > ytiny) then
              fgr = wetrc(il,l,is)/dryrc(is)
              alfgr = log(fgr)
              fph1 = fph1 + alfgr
              fph2 = fph2 + alfgr
            else
              alfgr = 0.
            end if
            if (    (fphis0(il,l,isd) >= fph1 &
                .and. fphis0(il,l,isd) <= fph2) &
                .or. ( (fphis0(il,l,isd) + fdphi0(il,l,isd)) >= fph1 &
                .and. (fphis0(il,l,isd) + fdphi0(il,l,isd)) <= fph2) ) then
              !
              !           * for first part of the section.
              !
              fphis1 = max(fphis0(il,l,isd),fph1)
              fphie1 = min(fphis0(il,l,isd) + fdphi0(il,l,isd),fph2)
              fdphi1 = max(fphie1 - fphis1,0.)
              phi0t = phi0(il,l,is) + alfgr
              if (abs(psi(il,l,is) - yna) > ytiny) then
                fmom3(il,l,isd) = fmom3(il,l,isd) + ycnst * pn0(il,l,is) &
                                  * sdintb(phi0t,psi(il,l,is),rmom3,fphis1,fdphi1)
              end if
            end if
          end do
        end do
      end do
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     * filter the volume size distribution. the number of sub-sections
  !     * over the which the filter is applied is 2*nfilt+1.
  !
  frac = 1./real(2 * nfilt + 1)
  fvolo = fmom3
  do isx = 1,isdiag
    do isc = 1,nfilt
      ist = isx + isc
      if (ist <= isdiag) then
        fvolo(:,:,isx) = fvolo(:,:,isx) + fmom3(:,:,ist)
      end if
    end do
    do isc = 1,nfilt
      ist = isx - isc
      if (ist >= 1) then
        fvolo(:,:,isx) = fvolo(:,:,isx) + fmom3(:,:,ist)
      end if
    end do
    fvolo(:,:,isx) = fvolo(:,:,isx) * frac
  end do
  !
end subroutine intsd
