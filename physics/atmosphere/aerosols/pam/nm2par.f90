subroutine nm2par (pen0,pephi0,pepsi,pephis0,pedphi0,pin0,piphi0, &
                   pipsi,piphis0,pidphi0,piddn,penum,pemas,peddn, &
                   pinum,pimas,pifrc,ilga,leva)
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
  !     * may 26/2010 - k.vonsalzen   add ilga,leva, remove psizes
  !     * jan 12/2009 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer, intent(in) :: leva
  !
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
  !
  !-----------------------------------------------------------------------
  !     * update dry particle density (internally mixed aerosol).
  !
  if (isaint > 0) call sddens(piddn,pifrc,ilga,leva)
  !
  !-----------------------------------------------------------------------
  !     * initializations.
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
end subroutine nm2par
