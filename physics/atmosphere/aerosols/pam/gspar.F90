subroutine gspar(gsvdn,gsvdm,rhoa,vcfl,amu,amfp,anum,amas,pn0, &
                 phi0,psi,phis0,dphi0,drydn,wetrc, &
                 dryrc,grav,ilga,leva,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     gravitational settling velocities for aerosol number and mass
  !     concentrations.
  !
  !     history:
  !     --------
  !     * dec 26/2007 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  use sdcode
  !
  implicit none
  real :: alfgr
  real :: apa
  real :: apb
  real :: fgr
  real :: fgr3i
  real, intent(in) :: grav
  integer :: il
  integer :: is
  integer :: l
  real :: rmom
  !
  real, intent(out), dimension(ilga,leva,isec) :: gsvdn !<
  real, intent(out), dimension(ilga,leva,isec) :: gsvdm !<
  real, intent(in), dimension(ilga,leva,isec) :: anum !<
  real, intent(in), dimension(ilga,leva,isec) :: amas !<
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !<
  real, intent(in), dimension(ilga,leva,isec) :: phi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: psi !<
  real, intent(in), dimension(ilga,leva,isec) :: wetrc !<
  real, intent(in), dimension(ilga,leva,isec) :: drydn !<
  real, intent(in), dimension(ilga,leva,isec) :: phis0 !<
  real, intent(in), dimension(ilga,leva,isec) :: dphi0 !<
  real, intent(in), dimension(ilga,leva) :: rhoa !<
  real, intent(in), dimension(ilga,leva) :: vcfl !<
  real, intent(in), dimension(ilga,leva) :: amu !<
  real, intent(in), dimension(ilga,leva) :: amfp !<
  real, intent(in), dimension(isec) :: dryrc !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  integer, intent(in) :: isec !<
  real, dimension(ilga,leva,isec) :: am0 !<
  real, dimension(ilga,leva,isec) :: am1 !<
  real, dimension(ilga,leva,isec) :: am2 !<
  real, dimension(ilga,leva,isec) :: am3 !<
  real, dimension(ilga,leva,isec) :: am4 !<
  real, dimension(ilga,leva,isec) :: am5 !<
  real, dimension(ilga,leva,isec) :: phi0w !<
  real, dimension(ilga,leva,isec) :: phis0w !<
  real, dimension(ilga,leva,isec) :: ascm !<
  real, dimension(ilga,leva,isec) :: ascn !<
  real, dimension(ilga,leva,isec) :: asc !<
  real, dimension(ilga,leva,isec) :: wetdn !<
  !
  !-----------------------------------------------------------------------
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
  !-----------------------------------------------------------------------
  !     * settling velocity.
  !
  gsvdm = 0.
  gsvdn = 0.
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (am0(il,l,is) > ytiny .and. am3(il,l,is) > ytiny) then
          apa = 2. * (wetdn(il,l,is) - rhoa(il,l)) * grav/(9. * amu(il,l))
          apb = apa * amfp(il,l) &
                * (1.257 + 0.4 * exp( - 1.1 * (2. * wetrc(il,l,is))/(2. * amfp(il,l))))
          gsvdm(il,l,is) = &
                           (apa * am5(il,l,is) + apb * am4(il,l,is))/am3(il,l,is)
          gsvdn(il,l,is) = &
                           (apa * am2(il,l,is) + apb * am1(il,l,is))/am0(il,l,is)
        end if
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     * ensure cfl criterion.
  !
  ascm = 1.
  ascn = 1.
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (gsvdm(il,l,is) > max(vcfl(il,l)/ylarge,ytiny) ) then
          ascm(il,l,is) = vcfl(il,l)/gsvdm(il,l,is)
        end if
        if (gsvdn(il,l,is) > max(vcfl(il,l)/ylarge,ytiny) ) then
          ascn(il,l,is) = vcfl(il,l)/gsvdn(il,l,is)
        end if
      end do
    end do
  end do
  asc = min(1.,ascm,ascn)
  gsvdm = gsvdm * asc
  gsvdn = gsvdn * asc
  !
end subroutine gspar
