subroutine colleff (pncef,pmcef,anum,amas,pn0,phi0, &
                    psi,phis0,dphi0,wetrc,dryrc,drydn, &
                    ilga,leva,isec)
  use sdparm
  use sdcode
  !
  implicit none
  real :: alfgr
  real :: am0t1
  real :: am0t2
  real :: am0t3
  real :: am3t1
  real :: am3t2
  real :: am3t3
  real :: dphit1
  real :: dphit2
  real :: dphit3
  real :: fgr
  real :: fgr3i
  integer :: il
  integer :: is
  integer :: l
  real :: offs
  real :: phi0t
  real :: phie
  real :: phih
  real :: phihi
  real :: phil
  real :: phili
  real :: phis
  real :: psit
  real :: rcuth
  real :: rcutl
  real :: rmom
  real :: slope
  real :: tmom
  !
  real, intent(out), dimension(ilga,leva,isec) :: pncef !<
  real, intent(out), dimension(ilga,leva,isec) :: pmcef !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  integer, intent(in) :: isec !<
  real, intent(in), dimension(ilga,leva,isec) :: anum !<
  real, intent(in), dimension(ilga,leva,isec) :: amas !<
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !<
  real, intent(in), dimension(ilga,leva,isec) :: phi0 !<
  real, intent(in), dimension(ilga,leva,isec) :: psi !<
  real, intent(in), dimension(ilga,leva,isec) :: wetrc !<
  real, intent(in), dimension(ilga,leva,isec) :: drydn !<
  real, intent(in), dimension(ilga,leva,isec) :: phis0 !<
  real, intent(in), dimension(ilga,leva,isec) :: dphi0 !<
  real, intent(in), dimension(isec) :: dryrc !<
  real, allocatable, dimension(:,:,:) :: am0 !<
  real, allocatable, dimension(:,:,:) :: am3 !<
  real, allocatable, dimension(:,:,:) :: am0n !<
  real, allocatable, dimension(:,:,:) :: am3n !<
  real, allocatable, dimension(:,:,:) :: phi0w !<
  real, allocatable, dimension(:,:,:) :: phis0w !<
  real, allocatable, dimension(:,:,:) :: wetdn !<
  !
  !---------------------------------------------------------------------
  !     * allocate memory.
  !
  allocate(phi0w (ilga,leva,isec))
  allocate(phis0w(ilga,leva,isec))
  allocate(wetdn (ilga,leva,isec))
  allocate(am0   (ilga,leva,isec))
  allocate(am3   (ilga,leva,isec))
  allocate(am0n  (ilga,leva,isec))
  allocate(am3n  (ilga,leva,isec))
  !
  !---------------------------------------------------------------------
  !     * hygroscopic growth effects on radius and particle density.
  !
  phi0w = phi0
  phis0w = phis0
  wetdn = drydn
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (anum(il,l,is) > ytiny .and. amas(il,l,is) > ytiny) then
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
  !---------------------------------------------------------------------
  !     * size-dependent collection efficiency. for radius smaller than
  !     * the low cutoff (rcutl) and larger than the high cutoff (rcuth),
  !     * a collection efficiency of unity is assumed. between the cutoffs,
  !     * a power law is applied (offs*r**slope).
  !
  slope = - 1.
  offs = 5.e-11
  rcutl = 1./offs ** (1./slope)
  rcuth = 2.e-06
  phil = log(rcutl/r0)
  phih = log(rcuth/r0)
  !
  !---------------------------------------------------------------------
  !     * integration over wet size distribution.
  !
  am0 = sdint0(phi0w,psi,phis0w,dphi0,ilga,leva,isec)
  rmom = 3.
  am3 = sdint (phi0w,psi,rmom,phis0w,dphi0,ilga,leva,isec)
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (anum(il,l,is) > ytiny .and. amas(il,l,is) > ytiny) then
          phis = phis0w(il,l,is)
          phie = phis + dphi0(il,l,is)
          psit = psi(il,l,is)
          phi0t = phi0w(il,l,is)
          phili = max(phis,min(phil,phie))
          phihi = min(phie,max(phih,phis))
          dphit1 = phili - phis
          am0t1 = sdintb0(phi0t,psit,phis,dphit1)
          am3t1 = sdintb (phi0t,psit,rmom,phis,dphit1)
          dphit2 = phihi - phili
          am0t2 = offs * sdintb(phi0t,psit,slope,phili,dphit2)
          tmom = rmom + slope
          am3t2 = offs * sdintb(phi0t,psit,tmom,phili,dphit2)
          dphit3 = phie - phihi
          am0t3 = sdintb0(phi0t,psit,phihi,dphit3)
          am3t3 = sdintb (phi0t,psit,rmom,phihi,dphit3)
          am0n(il,l,is) = am0t1 + am0t2 + am0t3
          am3n(il,l,is) = am3t1 + am3t2 + am3t3
        else
          am0n(il,l,is) = 0.
          am3n(il,l,is) = 0.
        end if
      end do
    end do
  end do
  !
  !     * collection efficiencies for number and mass.
  !
  where (am0 > ytiny .and. am3 > ytiny .and. abs(psi - yna) > ytiny)
    pncef = am0n/am0
    pmcef = am3n/am3
  else where
    pncef = 1.
    pmcef = 1.
  end where
  !
  !---------------------------------------------------------------------
  !     * deallocate memory.
  !
  deallocate(phis0w)
  deallocate(phi0w)
  deallocate(wetdn)
  deallocate(am0)
  deallocate(am3)
  deallocate(am0n)
  deallocate(am3n)
  !
end subroutine colleff
