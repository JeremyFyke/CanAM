subroutine nm2pari(pin0,piphi0,pipsi,piphis0,pidphi0,piddn, &
                   pinum,pimas,pifrc,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     transformation of number and mass to pla parameters for internally
  !     mixed types of aerosol, including calculation of aerosol density and
  !     mass and number corrections, if necessary.
  !
  !     history:
  !     --------
  !     * jul 25/2015 - k.vonsalzen   new, based on nm2par.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer, intent(in) :: leva
  !
  real, intent(inout), dimension(ilga,leva,isaint) :: pinum !<
  real, intent(inout), dimension(ilga,leva,isaint) :: pimas !<
  real, intent(out), dimension(ilga,leva,isaint) :: pin0 !<
  real, intent(out), dimension(ilga,leva,isaint) :: piphi0 !<
  real, intent(out), dimension(ilga,leva,isaint) :: pipsi !<
  real, intent(out), dimension(ilga,leva,isaint) :: piddn !<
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
  if (isaint > 0) then
    call nm2pla(pin0,piphi0,pipsi,resn,resm,pinum,pimas, &
                piddn,piphiss,pidphis,piphis0,pidphi0, &
                ilga,leva,isaint,kpint)
  end if
  !
end subroutine nm2pari
