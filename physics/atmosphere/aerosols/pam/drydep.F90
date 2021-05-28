subroutine drydep(ilga,leva,zspd,fcan,cdml,cdmnl,flnd,ican, &
                  fcs,fgs,fc,fg,t,p,dp,dt,rhoa,grav, &
                  anum,amas,drydn,stick,wetrc,dryrc, &
                  phi0,phis0,dphi0,psi,isec, &
                  adndt,admdt,flxn,flxm,vdn,vdm)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     dry deposition velocities for aerosol number and mass
  !     concentrations. the parameterization schme of zhang et al.
  !     reference: zhang l. (2001), atmospheric enviorment,35,549-560
  !
  !     history:
  !     --------
  !     * apr 17/2015 - k.vonsalzen   changes to support single precision
  !     * feb 05/2015 - m.lazare.     new version for gcm18:
  !     *                             - {flnd,cdml,cdmnl} passed in and
  !     *                               used in call to vsrad instead of
  !     *                               {gc,cdm}, for fractional land mask
  !     *                               support.
  !     * feb 12/2010 - k.vonsalzen   removed zln and sim
  !     * jan 20/2008 - x.ma:         extract necessary fields from class
  !     * jun 21/2007 - x.ma:
  !-----------------------------------------------------------------------
  !
  use sdparm
  use sdcode
  !
  implicit none
  real :: alfgr
  real :: dephi
  real, intent(in) :: dt
  real :: dvdp
  real :: fgr
  real :: fgr3i
  real, intent(in) :: grav
  integer, intent(in) :: ican
  integer :: il
  integer, intent(in) :: ilga
  integer :: is
  integer, intent(in) :: isec
  integer :: l
  integer, intent(in) :: leva
  real :: rmom
  !
  real, intent(in), dimension(ilga) :: cdml !<
  real, intent(in), dimension(ilga) :: cdmnl !<
  real, intent(in), dimension(ilga) :: flnd !<
  real, intent(in), dimension(ilga) :: zspd !<
  real, intent(in), dimension(ilga) :: fcs !<
  real, intent(in), dimension(ilga) :: fgs !<
  real, intent(in), dimension(ilga) :: fc !<
  real, intent(in), dimension(ilga) :: fg !<
  real, intent(in), dimension(ilga,ican + 1) :: fcan !<
  real, intent(in), dimension(ilga,leva) :: t !<
  real, intent(in), dimension(ilga,leva) :: rhoa !<
  real, intent(in), dimension(ilga,leva) :: dp !<
  real, intent(in), dimension(ilga,leva) :: p !<
  !
  real, intent(in), dimension(isec) :: dryrc !<
  real, intent(in), dimension(ilga,leva,isec) :: drydn !<
  real, intent(in), dimension(ilga,leva,isec) :: wetrc !<
  real, intent(in), dimension(ilga,leva,isec) :: phi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: phis0 !<
  real, intent(in), dimension(ilga,leva,isec) :: dphi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: psi !<
  real, intent(in), dimension(ilga,leva,isec) :: anum !<
  real, intent(in), dimension(ilga,leva,isec) :: amas !<
  real, intent(in), dimension(ilga,leva,isec) :: stick !<
  real, intent(out), dimension(ilga,leva,isec) :: adndt !<
  real, intent(out), dimension(ilga,leva,isec) :: admdt !<
  real, intent(out), dimension(ilga,leva,isec) :: flxn !<
  real, intent(out), dimension(ilga,leva,isec) :: flxm !<
  real, intent(out), dimension(ilga,isec) :: vdn !<
  real, intent(out), dimension(ilga,isec) :: vdm !<
  real(r8), dimension(ilga,leva,isec) :: am0 !<
  real(r8), dimension(ilga,leva,isec) :: am1 !<
  real(r8), dimension(ilga,leva,isec) :: am2 !<
  real(r8), dimension(ilga,leva,isec) :: am3 !<
  real(r8), dimension(ilga,leva,isec) :: am4 !<
  real(r8), dimension(ilga,leva,isec) :: am5 !<
  real, dimension(ilga,leva,isec) :: phi0w !<
  real, dimension(ilga,leva,isec) :: phis0w !<
  real, dimension(ilga,leva,isec) :: wetdn !<
  real, dimension(ilga) :: vcfl !<
  real, dimension(ilga,leva,isec) :: rawl !<
  real, dimension(ilga,leva,isec) :: radl !<
  real, dimension(ilga,leva,isec) :: rawr !<
  real, dimension(ilga,leva,isec) :: radr !<
  real, dimension(ilga,leva,isec) :: ascn !<
  real, dimension(ilga,leva,isec) :: ascm !<
  real, dimension(ilga,leva,isec) :: asc !<
  real, dimension(ilga,isec) :: vdl !<
  real, dimension(ilga,isec) :: vdr !<
  !
  real, allocatable, dimension(:,:,:) :: pefn !<
  real, allocatable, dimension(:,:,:) :: pefm !<
  real, allocatable, dimension(:,:,:) :: dvdn !<
  real, allocatable, dimension(:,:,:) :: dvdm !<
  real, allocatable, dimension(:,:) :: pesfn !<
  real, allocatable, dimension(:,:) :: pesfm !<
  !
  !-----------------------------------------------------------------------
  !
  allocate(pefn   (ilga,leva,isec))
  allocate(pefm   (ilga,leva,isec))
  allocate(pesfn  (ilga,isec))
  allocate(pesfm  (ilga,isec))
  allocate(dvdn   (ilga,leva,isec))
  allocate(dvdm   (ilga,leva,isec))
  !
  !     * size-related parameters.
  !
  phi0w = phi0
  phis0w = phis0
  wetdn = drydn
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (anum(il,l,is) > ytiny .and. amas(il,l,is) > ytiny &
            .and. abs(psi(il,l,is) - yna) > ytiny) then
          fgr = wetrc(il,l,is)/dryrc(is)
          alfgr = log(fgr)
          phi0w (il,l,is) = phi0w (il,l,is) + alfgr
          phis0w(il,l,is) = phis0w(il,l,is) + alfgr
          fgr3i = 1./fgr ** 3
          wetdn(il,l,is) = dnh2o * (1. - fgr3i) + drydn(il,l,is) * fgr3i
        end if
      end do
    end do
  end do
  !
  am0 = sdint0(phi0w,psi,phis0w,dphi0,ilga,leva,isec)
  rmom = 1.
  am1 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  rmom = 2.
  am2 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  rmom = 3.
  am3 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  rmom = 4.
  am4 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  rmom = 5.
  am5 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  !
  !----------------------------------------------------------------------- &
  !      dry deposition velocity.
  !
  do is = 1,isec
    rawl(:,:,is) = r0 * exp(phis0w(:,:,is))
    radl(:,:,is) = r0 * exp(phis0 (:,:,is))
  end do
  call vsrad(rawl,radl,stick,t,p,rhoa,flnd,fcan, &
             fcs,fgs,fc,fg,zspd,cdml,cdmnl, &
             vdl,grav,ilga,leva,isec,ican)
  !
  do is = 1,isec
    rawr(:,:,is) = r0 * exp(phis0w(:,:,is) + dphi0(:,:,is))
    radr(:,:,is) = r0 * exp(phis0 (:,:,is) + dphi0(:,:,is))
  end do
  call vsrad(rawr,radr,stick,t,p,rhoa,flnd,fcan, &
             fcs,fgs,fc,fg,zspd,cdml,cdmnl, &
             vdr,grav,ilga,leva,isec,ican)
  !
  dvdm = 0.
  dvdn = 0.
  flxn = 0.
  flxm = 0.
  adndt = 0.
  admdt = 0.
  !
  l = leva
  do is = 1,isec
    do il = 1,ilga
      if (am0(il,l,is) > ytiny8 .and. am3(il,l,is) > ytiny8 &
          .and. abs(psi(il,l,is) - yna) > ytiny) then
        dvdp = vdr(il,is) - vdl(il,is)
        dephi = exp(phis0w(il,l,is) + dphi0(il,l,is)) &
                - exp(phis0w(il,l,is))
        dvdn(il,l,is) = vdl(il,is) &
                        + dvdp/dephi * (am1(il,l,is)/am0(il,l,is))/r0 &
                        - dvdp/dephi * exp(phis0w(il,l,is))
        dvdm(il,l,is) = vdl(il,is) &
                        + dvdp/dephi * (am4(il,l,is)/am3(il,l,is))/r0 &
                        - dvdp/dephi * exp(phis0w(il,l,is))
      end if
    end do
  end do
  !
  !     * maximum fall velocity according to cfl criterion.
  !
  vcfl = .999 * dp(:,leva)/(rhoa(:,leva) * grav * dt)
  ascm = 1.
  ascn = 1.
  do is = 1,isec
    do il = 1,ilga
      if (dvdm(il,leva,is) > max(vcfl(il)/ylarge,ytiny) ) then
        ascm(il,leva,is) = vcfl(il)/dvdm(il,leva,is)
      end if
      if (dvdn(il,leva,is) > max(vcfl(il)/ylarge,ytiny) ) then
        ascn(il,leva,is) = vcfl(il)/dvdn(il,leva,is)
      end if
    end do
  end do
  asc = min(1.,ascm,ascn)
  dvdm = max(dvdm * asc,0.)
  dvdn = max(dvdn * asc,0.)
  !
  !-----------------------------------------------------------------------
  !     * surface removal.
  !
  l = leva
  do is = 1,isec
    adndt(:,l,is) = - anum(:,l,is) * dvdn(:,l,is) * rhoa(:,l) * grav/dp(:,l)
    admdt(:,l,is) = - amas(:,l,is) * dvdm(:,l,is) * rhoa(:,l) * grav/dp(:,l)
  end do
  !
  !     * dry deposition flux.
  !
  do is = 1,isec
    flxn(:,l,is) = anum(:,l,is) * rhoa(:,l) * dvdn(:,l,is)
    flxm(:,l,is) = amas(:,l,is) * rhoa(:,l) * dvdm(:,l,is)
  end do
  !
  !     * dry deposition velocy (m/s).
  !
  do is = 1,isec
    vdn(:,is) = dvdn(:,l,is)
    vdm(:,is) = dvdm(:,l,is)
  end do
  !
  deallocate(pesfn)
  deallocate(pesfm)
  deallocate(pefn)
  deallocate(pefm)
  deallocate(dvdn)
  deallocate(dvdm)
  !
end subroutine drydep
