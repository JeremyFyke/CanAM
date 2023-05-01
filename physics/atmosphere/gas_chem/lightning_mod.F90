!>\file
!>\brief Purpose: Calculate NOx emission due to lightning
!!
!! @author David Plummer
!
module lightning_mod

implicit none ; private

public :: lflash

contains

subroutine lflash (emlngat, elnigat, flshgat, cgfgat, pressgg, pg, tg, &
                   zg, dp, mu, du, mb, jt, jb, msg, il1, il2)

! -----------------------------------------------------------------------------
! Calculate NOx emission from lightning
!
! Parameterization is from Allen and Pickering, JGR, 107, (D23), 2002
!
! Cloud-to-ground flash rate based on updraft mass flux through ~ sigma=0.4 
! predicted by the deep convection parameterization.
! The total flash rate is found using the parameterization of the fraction of
! total flashes that are cloud-to-ground based on the depth of convection 
! above freezing level.
!
! Called from conv17.F90
! -----------------------------------------------------------------------------

  use msizes, only : ilg, ilev
  use phys_consts, only: grav, mma_kg

  implicit none

  integer, intent(in) :: il1, il2, msg

  real, dimension(ilg), intent(in) :: pressgg !< gathered sfc pressure (Pa)
  real, dimension(ilg,ilev), intent(in) :: pg !< gathered pressure (mb)
  real, dimension(ilg,ilev), intent(in) :: tg !< gathered temperature (K)
  real, dimension(ilg,ilev), intent(in) :: zg !< gathered physical mid-layer height (m)
  real, dimension(ilg,ilev), intent(in) :: dp !< pressure thickness (hPa) of each level
  real, dimension(ilg,ilev), intent(in) :: mu !< normalized updraft mass flux
  real, dimension(ilg,ilev), intent(in) :: du !< detrainment of updraft (1/mb)
  real, dimension(ilg), intent(in) :: mb      !< updraft mass flux at cloud base (mb/s)
  integer, dimension(ilg), intent(in) :: jt   !< level index of cloud-top
  integer, dimension(ilg), intent(in) :: jb   !< level index of cloud-base

      ! Output
  real, dimension(ilg,ilev), intent(out) :: emlngat !< 3D lightning NOx emission in each model level (molec/cm^2/sec)
  real, dimension(ilg), intent(out) :: elnigat  !< vertically integrated NOx emission
  real, dimension(ilg), intent(out) :: flshgat  !< gathered total flash rate (flashes/cm^2/sec)
  real, dimension(ilg), intent(out) :: cgfgat !< gathered fraction of total flashes that are cloud-to-ground

! Local variables and work arrays
  integer :: i, k
  integer, dimension(ilg) :: inlev

  real :: ccenox,ccrate, cgenox,cgrate, cmflx, delc, pc1,pc2,pc3, prc1, tenox
  real, dimension(ilg) :: dtrsum, dtrdp

! Constants for parameterization of cloud-to-ground flash rate
  real :: ac1, bc1, cc1, dc1, ec1
  data    ac1,        bc1,  cc1,       dc1,       ec1  & 
       / -8.472e-01,  0.0, -7.19e-01,  6.54e-01, -4.86e-02 /

! Constants for parameterization of cloud-to-ground fraction
  real :: ac2, bc2, cc2, dc2, ec2
  data   ac2,    bc2,   cc2,    dc2,   ec2  &
       / 63.09, -36.54, 7.493, -0.648, 0.021 /
! -----------------------------------------------------------------------------

  do i = il1, il2
    elnigat(i) = 0.0
    dtrsum(i)  = 0.0
    dtrdp(i)   = 0.0
  enddo

  do k = msg+1, ilev
    do i = il1, il2
      emlngat(i,k) = 0.0
    enddo
  enddo

! Identify the level closest to, but above, sigma=0.45. This is currently
! calculated for each column individually, though perhaps only one level 
! index is needed globally.
  do k = msg+1, ilev-1
    do i = il1, il2
      if (pg(i,k) / (0.01*pressgg(i)) < 0.450) inlev(i) = k
    enddo
  enddo

! Conversion factor for updraft mass flux from mb/s to kg/m^2/min
  pc1 = 6.0e3/grav

! The original parameterization gives the flash rate in units of
! flashes/min per 2 x 2.5 degree grid box at 30 degrees N
! The constant pc2 is 1.0/area of 2 x 2.5 degree grid box (cm^2) plus a factor 
! of 60 to get flashes/cm^2/sec
! 2 x 2.5 degree grid box at 30N == 5.35400E10 m^2

  pc2 = 1.0 / (60.0 * 5.35400e+14)

! Calculate the cloud-to-ground flash rate
! No lightning is allowed for updrafts of less than 1.75 kg/m^2/min
! Modified parameterization giving flash rate as a function of updraft that
! rises from zero at 1.75 kg/m^2/min and increases faster than the original 
! Allen and Pickering form.

  do i = il1, il2
    cmflx = min(pc1*mu(i,inlev(i))*mb(i), 9.6)

    if (cmflx < 1.75) then
      flshgat(i) = 0.0
    else
      flshgat(i) = pc2*(ac1 + bc1*cmflx + cc1*cmflx**2 + dc1*cmflx**3 &
                            + ec1*cmflx**4)
    endif
  enddo

! Calculate cloud-to-ground flashes as a fraction of the total number of flashes
! parameterized as a function of the cold cloud depth (km).
!
! Calculate the level where temperature goes below freezing
  do k = msg+1, ilev-1
    do i = il1, il2
      if (tg(i,k) < 273.15) inlev(i) = k+1
    enddo
  enddo

  do i = il1, il2
    if (inlev(i) > jb(i)) inlev(i) = jb(i)
  enddo

  do i = il1, il2
    delc = 0.001 * (zg(i,jt(i)) - zg(i,inlev(i)))
    delc = max(delc, 5.5)

    if(delc < 14.0) then
      cgfgat(i) = 1.0 / &
                (ac2 + bc2*delc + cc2*delc**2 + dc2*delc**3 + ec2*delc**4 + 1.0)
    else
      cgfgat(i) = 0.02
    endif
  enddo

! Scale up the parameterized flash rate to get the observed annually- and 
! globally-averaged flash rate
  do i = il1, il2
    flshgat(i) = 2.0255 * flshgat(i)
  enddo

! Convert the flash rate to a NOx emission and distribute the NOx vertically
  do k = msg+1, ilev
    do i = il1, il2
      if (du(i,k) > 0.0) dtrsum(i) = dtrsum(i) + du(i,k)*dp(i,k)
      if (k <= jt(i) .and. k <= jb(i)) dtrdp(i) = dtrdp(i) + dp(i,k)
    enddo
  enddo

! Specify the NOx yield (moles N) for cloud-to-ground and cloud-to-cloud 
! lightning flashes
  cgenox = 360.0
  ccenox = 180.0

! Constant to convert the pressure thickness (dp in mb) to a thickness 
! expressed as the number of moles of air per cm^2 in the layer
  prc1 = 1.0e-02 / (grav*mma_kg)

! Fractional distribution of lightning NOx into different layers:
! 65% into the layers where the convective updraft detrains
! 25% evenly over the depth of the convection
! 10% in the layer where the downdraft detrains

  do i = il1, il2
    if (flshgat(i) > 0.0) then
      cgrate = flshgat(i)
      ccrate = flshgat(i)/cgfgat(i) - flshgat(i)
      tenox = cgrate*cgenox + ccrate*ccenox

      do k = msg+1, ilev
        emlngat(i,k) = 0.65*tenox*du(i,k) / (dtrsum(i)*prc1)

        if (k >= jt(i) .and. k <= jb(i)) then 
          emlngat(i,k) = emlngat(i,k) + 0.25*tenox/(dtrdp(i)*prc1)
        endif
      enddo

      emlngat(i,jb(i)) = emlngat(i,jb(i)) + 0.10*tenox/(dp(i,jb(i))*prc1)
    endif
  enddo

! Save a diagnostic 2-D field of lightning NOx emission
  do k = msg+1, ilev
    do i = il1, il2
      elnigat(i) = elnigat(i) + emlngat(i,k)*dp(i,k)
    enddo
  enddo

! For possible output, put the total flash rate into flshgat
  do i = il1, il2
    flshgat(i) = flshgat(i) / cgfgat(i)
  enddo

  return
end subroutine lflash

! -----------------------------------------------------------------------------
end module lightning_mod
