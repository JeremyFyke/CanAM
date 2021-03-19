subroutine sddens(piddn,pifrc,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     calculation of dry aerosol density for internally mixed aerosol.
  !
  !     history:
  !     --------
  !     * apr 07/2006 - k.vonsalzen   new.
  !
  !     ************************ index of variables **********************
  !
  !     primary input/output variables (argument list):
  !
  ! i   ilga     number of grid points in horizontal direction
  ! i   leva     number of grid pointa in vertical direction
  ! i   pifrc    aerosol species mass fraction
  ! o   piddn    density of dry aerosol particle (kg/m3), int. mixture
  !
  !     secondary input/output variables (via modules and common blocks):
  !
  ! i   aintf%tp(:)%dens
  !              dry particle density (kg/m3), int. mixture
  ! i   isaint   number of aerosol tracers, int. mixture
  ! i   kint     number of internally mixed aerosol types, int. mixture
  ! i   sintf%isaer(:)%isi
  !              aerosol tracer index, int. mixture
  ! i   sintf%isaer(:)%ityp(:)
  !              aerosol type index, int. mixture
  ! i   sintf%isaer(:)%itypt
  !              number of aerosol types, int. mixture
  ! i   ytiny    smallest valid number
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer :: is
  integer :: isi
  integer :: kx
  integer :: kxt
  !
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !<
  real, intent(out), dimension(ilga,leva,isaint) :: piddn !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  real, allocatable, dimension(:,:,:) :: dm0 !<
  real, allocatable, dimension(:,:,:) :: dv0 !<
  !
  !-----------------------------------------------------------------------
  !
  if (isaint > 0) then
    !
    !       * allocate and initialize work arrays.
    !
    allocate(dm0(ilga,leva,isaint))
    allocate(dv0(ilga,leva,isaint))
    dm0 = 0.
    dv0 = 0.
    !
    !       * aerosol masses and volumes in each section.
    !
    do is = 1,isaint
      do kxt = 1,sintf%isaer(is)%itypt
        kx = sintf%isaer(is)%ityp(kxt)
        isi = sintf%isaer(is)%isi
        dm0(:,:,is) = dm0(:,:,is) + pifrc(:,:,isi,kx)
        dv0(:,:,is) = dv0(:,:,is) + pifrc(:,:,isi,kx)/aintf%tp(kx)%dens
      end do
    end do
    piddn = yna
    where (dv0 > max(dm0/ylarge,ytiny) )
      piddn = dm0/dv0
    end where
    !
    !       * deallocate work arrays.
    !
    deallocate(dm0)
    deallocate(dv0)
  end if
  !
end subroutine sddens
