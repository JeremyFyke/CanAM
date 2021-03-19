subroutine ssfcc (pn0,phi0,psi,zspd,fwat,ilga,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     caculation of sea salt concentrations in first model layer
  !
  !     history:
  !     --------
  !     * feb 05/2015 - m.lazare/     new version for gcm18:
  !     *               k.vonsalzen.  - fwat passed in instead of {gc,mask},
  !     *                             - change to "phi0" value.
  !     *                             - tuness increased from 6 to 12.
  !     * nov 14/2013 - m.lazare.     tuness changed to value of 6.
  !     * jun 14/2007 - k.vonsalzen   revised for new pla framework.
  !     * apr 19/2005 - x.y. ma       new
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer :: il
  integer, intent(in) :: ilga
  integer, intent(in) :: isec
  !
  real, intent(in),  dimension(ilga) :: zspd !<
  real, intent(in),  dimension(ilga) :: fwat !<
  real, intent(out), dimension(ilga,isec) :: pn0 !<
  real, intent(out), dimension(ilga,isec) :: phi0 !<
  real, intent(out), dimension(ilga,isec) :: psi !<
  !
  real, parameter :: tuness = 12. !<

  !-----------------------------------------------------------------------
  !     * initialization of pla parameters.
  !
  pn0 = 0.
  phi0 = yna
  psi = yna
  !
  !     * wind-speed dependent pla parameters based on parameterization
  !     * by lewis and schwartz. a growth factor of 2.1859 is assumed
  !     * to convert the particle size at 80% to 0% relative humidity.
  !
  do il = 1,ilga
    if (fwat(il) > 0.) then
      pn0 (il,:) = tuness * 30400. * zspd(il) ** 2
      !          phi0(il,:)=-0.3085e+01
      phi0(il,:) = - 0.2679e+01
      !          phi0(il,:)=-0.2391e+01
      !          phi0(il,:)=-0.1986e+01
      psi (il,:) = 0.4716e+00
    end if
  end do
  !
end subroutine ssfcc
