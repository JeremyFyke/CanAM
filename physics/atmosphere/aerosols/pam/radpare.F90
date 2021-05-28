subroutine radpare(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                   pewetrc,peddn,pere,peve,peload, &
                   ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     radiation parameters (load, effective radius, effective variance).
  !
  !     history:
  !     --------
  !     * nov 21/2012 - k. von salzen    remove internally mixed aerosol
  !     * jan 17/2012 - k. von salzen    based on ssrad
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer :: is
  integer :: isx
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
  real, intent(out),  dimension(ilga,leva,kext) :: pere !<
  real, intent(out),  dimension(ilga,leva,kext) :: peve !<
  real, intent(out),  dimension(ilga,leva,kext) :: peload !<
  real,  dimension(ilga,leva,isaext) :: pewetrt !<
  real,  dimension(ilga,leva) :: tre !<
  real,  dimension(ilga,leva) :: tve !<
  real,  dimension(ilga,leva) :: tload !<
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  if (kext > 0) then
    peload = 0.
    pere = 0.
    peve = 0.
  end if
  !
  !     * externally mixed sea salt aerosol.
  !
  if (kextss > 0) then
    call effrve(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                pewetrc,peddn,tre,tve,tload,ilga,leva,iexss, &
                kextss,isextss)
    peload(:,:,kextss) = tload
    pere(:,:,kextss) = tre
    peve(:,:,kextss) = tve
  end if
  !
  !     * externally mixed mineral dust aerosol. only consider
  !     * dry size distribution (for consistency with radiation).
  !
  if (kextmd > 0) then
    do is = 1,isextmd
      isx = iexmd(is)
      pewetrt(:,:,isx) = pedryrc(isx)
    end do
    call effrve(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                pewetrt,peddn,tre,tve,tload,ilga,leva,iexmd, &
                kextmd,isextmd)
    peload(:,:,kextmd) = tload
    pere(:,:,kextmd) = tre
    peve(:,:,kextmd) = tve
  end if
  !
  !     * externally mixed black carbon aerosol.
  !
  if (kextbc > 0) then
    do is = 1,isextbc
      isx = iexbc(is)
      pewetrt(:,:,isx) = pedryrc(isx)
    end do
    call effrve(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                pewetrt,peddn,tre,tve,tload,ilga,leva,iexbc, &
                kextbc,isextbc)
    peload(:,:,kextbc) = tload
    pere(:,:,kextbc) = tre
    peve(:,:,kextbc) = tve
  end if
  !
  !     * externally mixed organic carbon aerosol.
  !
  if (kextoc > 0) then
    do is = 1,isextoc
      isx = iexoc(is)
      pewetrt(:,:,isx) = pedryrc(isx)
    end do
    call effrve(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                pewetrt,peddn,tre,tve,tload,ilga,leva,iexoc, &
                kextoc,isextoc)
    peload(:,:,kextoc) = tload
    pere(:,:,kextoc) = tre
    peve(:,:,kextoc) = tve
  end if
  !
end subroutine radpare
