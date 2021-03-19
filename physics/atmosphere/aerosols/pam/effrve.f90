subroutine effrve(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                  pewetrc,peddn,tre,tve,tload,ilga,leva,iextp, &
                  kexttp,isexttp)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     radiation parameters for externally mixed types of aerosols.
  !
  !     history:
  !     --------
  !     * jan 17/2012 - k. von salzen    based on effrv
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer :: is
  integer, intent(in) :: isexttp
  integer, intent(in) :: kexttp
  integer, intent(in) :: leva
  real, intent(in),  dimension(ilga,leva,isaext) :: penum !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pemas !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pewetrc !<
  real, intent(in),  dimension(ilga,leva,isaext) :: peddn !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pen0 !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pepsi !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pephi0 !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pephis0 !<
  real, intent(in),  dimension(ilga,leva,isaext) :: pedphi0 !<
  integer, intent(in), dimension(isexttp) :: iextp !<
  real, intent(out),  dimension(ilga,leva) :: tre !<
  real, intent(out),  dimension(ilga,leva) :: tve !<
  real, intent(out),  dimension(ilga,leva) :: tload !<
  real, allocatable, dimension(:,:,:) :: senum !<
  real, allocatable, dimension(:,:,:) :: semas !<
  real, allocatable, dimension(:,:,:) :: sewetrc !<
  real, allocatable, dimension(:,:,:) :: seddn !<
  real, allocatable, dimension(:,:,:) :: sen0 !<
  real, allocatable, dimension(:,:,:) :: sepsi !<
  real, allocatable, dimension(:,:,:) :: sephi0 !<
  real, allocatable, dimension(:,:,:) :: sephis0 !<
  real, allocatable, dimension(:,:,:) :: sedphi0 !<
  real, allocatable, dimension(:) :: sedryrc !<
  !
  !-----------------------------------------------------------------------
  !     * allocate memory.
  !
  if (kexttp > 0) then
    allocate (senum  (ilga,leva,isexttp))
    allocate (semas  (ilga,leva,isexttp))
    allocate (sen0   (ilga,leva,isexttp))
    allocate (sepsi  (ilga,leva,isexttp))
    allocate (sephi0 (ilga,leva,isexttp))
    allocate (sephis0(ilga,leva,isexttp))
    allocate (sedphi0(ilga,leva,isexttp))
    allocate (sewetrc(ilga,leva,isexttp))
    allocate (seddn  (ilga,leva,isexttp))
    allocate (sedryrc(isexttp))
  end if
  !
  !     * type-specific aerosol size distribution parameters.
  !
  if (kexttp > 0) then
    do is = 1,isexttp
      senum  (:,:,is) = penum  (:,:,iextp(is))
      semas  (:,:,is) = pemas  (:,:,iextp(is))
      sen0   (:,:,is) = pen0   (:,:,iextp(is))
      sepsi  (:,:,is) = pepsi  (:,:,iextp(is))
      sephi0 (:,:,is) = pephi0 (:,:,iextp(is))
      sephis0(:,:,is) = pephis0(:,:,iextp(is))
      sedphi0(:,:,is) = pedphi0(:,:,iextp(is))
      sewetrc(:,:,is) = pewetrc(:,:,iextp(is))
      seddn  (:,:,is) = peddn  (:,:,iextp(is))
      sedryrc(is) = pedryrc(iextp(is))
    end do
  end if
  !
  !      effective radius and variance for wet aerosol.
  !
  if (kexttp > 0) then
    call effrv(senum,semas,sen0,sephi0,sepsi,sephis0,sedphi0, &
               sewetrc,sedryrc,seddn,tload,tre,tve,ilga,leva, &
               isexttp)
  end if
  !
  !     * deallocate memory.
  !
  if (kexttp > 0) then
    deallocate (senum)
    deallocate (semas)
    deallocate (sen0)
    deallocate (sepsi)
    deallocate (sephi0)
    deallocate (sephis0)
    deallocate (sedphi0)
    deallocate (sewetrc)
    deallocate (sedryrc)
    deallocate (seddn)
  end if
  !
end subroutine effrve
