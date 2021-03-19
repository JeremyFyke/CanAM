subroutine nm2parx (pen0,pephi0,pepsi,pephis0,pedphi0,pin0,piphi0, &
                    pipsi,piphis0,pidphi0,piddn,penum,pemas,peddn, &
                    pinum,pimas,pifrc, &
                    cnr,cmr,rn1r,rm1r,vn1r,vm1r, &
                    rn2r,rm2r,vn2r,vm2r,vi,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     transformation of number and mass to pla parameters, including
  !     calculation of aerosol density for internally mixed aerosol and
  !     mass and number corrections, if necessary.
  !
  !     history:
  !     --------
  !     * feb 04/2015 - k.vonsalzen   cosmetic change for gcm18:
  !     *                             penum,pemas and pinum,pimas declared
  !     *                             with intent(inout) instead of intent(in).
  !     * may 26/2010 - k.vonsalzen   change argument list
  !     * jan 12/2009 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer :: l
  integer, intent(in) :: leva
  !
  real, intent(inout), dimension(ilga,leva) :: cnr !<
  real, intent(inout), dimension(ilga,leva) :: cmr !<
  real, intent(inout), dimension(ilga,leva) :: rn1r !<
  real, intent(inout), dimension(ilga,leva) :: rm1r !<
  real, intent(inout), dimension(ilga,leva) :: rn2r !<
  real, intent(inout), dimension(ilga,leva) :: rm2r !<
  real, intent(inout), dimension(ilga) :: vn1r !<
  real, intent(inout), dimension(ilga) :: vm1r !<
  real, intent(inout), dimension(ilga) :: vn2r !<
  real, intent(inout), dimension(ilga) :: vm2r !<
  real, intent(inout), dimension(ilga,leva,isaext) :: penum !<
  real, intent(inout), dimension(ilga,leva,isaext) :: pemas !<
  real, intent(inout), dimension(ilga,leva,isaint) :: pinum !<
  real, intent(inout), dimension(ilga,leva,isaint) :: pimas !<
  real, intent(out), dimension(ilga,leva,isaext) :: pen0 !<
  real, intent(out), dimension(ilga,leva,isaext) :: pephi0 !<
  real, intent(out), dimension(ilga,leva,isaext) :: pepsi !<
  real, intent(out), dimension(ilga,leva,isaint) :: pin0 !<
  real, intent(out), dimension(ilga,leva,isaint) :: piphi0 !<
  real, intent(out), dimension(ilga,leva,isaint) :: pipsi !<
  real, intent(out), dimension(ilga,leva,isaint) :: piddn !<
  real, intent(in), dimension(ilga,leva) :: vi !<
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !<
  real, intent(in), dimension(ilga,leva,isaext) :: pephis0 !<
  real, intent(in), dimension(ilga,leva,isaext) :: pedphi0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: piphis0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: pidphi0 !<
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !<
  real, dimension(ilga,leva) :: corn !<
  real, dimension(ilga,leva) :: corm !<
  real, dimension(ilga,leva) :: resn !<
  real, dimension(ilga,leva) :: resm !<
  real, dimension(ilga,leva) :: cornt !<
  real, dimension(ilga,leva) :: cormt !<
  real, dimension(ilga,leva) :: resnt !<
  real, dimension(ilga,leva) :: resmt !<
  logical :: kargs1 !<
  logical :: kargs2 !<
  !
  !-----------------------------------------------------------------------
  !     * update dry particle density (internally mixed aerosol).
  !
  if (isaint > 0) call sddens(piddn,pifrc,ilga,leva)
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  kargs1 = .true.
  kargs2 = .true.
  !
  corn = 0.
  corm = 0.
  resn = 0.
  resm = 0.
  !
  !-----------------------------------------------------------------------
  !     * aerosol number and mass adjustments.
  !
  if (isaext > 0) then
    call cornmi(resmt,resnt,cormt,cornt,penum,pemas,peddn, &
                peismin,peismax,pephiss,pedphis,ilga,leva,isaext)
    corn = corn + cornt
    corm = corm + cormt
    resn = resn + resnt
    resm = resm + resmt
  end if
  if (isaint > 0) then
    call cornmi(resmt,resnt,cormt,cornt,pinum,pimas,piddn, &
                piismin,piismax,piphiss,pidphis,ilga,leva,isaint)
    corn = corn + cornt
    corm = corm + cormt
    resn = resn + resnt
    resm = resm + resmt
  end if
  !
  !     * diagnose number and mass correction terms.
  !
  if (kargs1) then
    cnr = cnr + corn
    cmr = cmr + corm
    rn1r = rn1r + resn
    rm1r = rm1r + resm
    do l = 1,leva
      vn1r(:) = vn1r(:) + vi(:,l) * resn(:,l)
      vm1r(:) = vm1r(:) + vi(:,l) * resm(:,l)
    end do
  end if
  !
  !     * update basic pla parameters.
  !
  if (isaext > 0) then
    call nm2pla(pen0,pephi0,pepsi,resn,resm,penum,pemas, &
                peddn,pephiss,pedphis,pephis0,pedphi0, &
                ilga,leva,isaext,kpext)
  end if
  if (isaint > 0) then
    call nm2pla(pin0,piphi0,pipsi,resn,resm,pinum,pimas, &
                piddn,piphiss,pidphis,piphis0,pidphi0, &
                ilga,leva,isaint,kpint)
  end if
  !
  !     * diagnose number and mass correction terms.
  !
  if (kargs2) then
    rn2r = rn2r + resn
    rm2r = rm2r + resm
    do l = 1,leva
      vn2r(:) = vn2r(:) + vi(:,l) * resn(:,l)
      vm2r(:) = vm2r(:) + vi(:,l) * resm(:,l)
    end do
  end if
  !
end subroutine nm2parx
