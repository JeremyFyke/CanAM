!>\file
!>\brief Purpose: Calculate wet deposition of trace gas-phase species
!!
!! @author David Plummer
!
module wetdep4gasphs_mod
contains

  subroutine wetdep4gasphs (pxtp10, pxtp1c, dshj, shj, pressg, th, pmratep,  &
                            zmlwc, pfrain, pdep3d, zclf,clrfr, phenry,pfevap,&
                            pdclr,pdcld, ztmst,pcons2,ibcwash, ilg,il1,il2,ilev)

! ------------------------------------------------------------------------------
! * July 19 2021 - B. Winter  - adjusted for CanAM5 with F90 syntax
! * June 14 2019 - D. Plummer - first version derived from WETDEP4
! *                             See historical notes in wetdep4.F90.
! *
! * Purpose  : Calculate the wet scavenging of gas-phase species in clouds.
! * Interface: This routine is called from xtchemie6.F90 when switch_gas_chem=T
! ------------------------------------------------------------------------------

  implicit none

  integer, intent(in) :: ibcwash, ilg, il1, il2, ilev
  real, intent(in) :: ztmst, pcons2

  real, dimension(ilg), intent(in) :: pressg
  real, dimension(ilg,ilev), intent(in) :: clrfr, dshj, pfevap, pfrain, phenry
  real, dimension(ilg,ilev), intent(in) :: pmratep, shj, th, zclf, zmlwc
  real, dimension(ilg,ilev), intent(inout) :: pdep3d, pxtp10, pxtp1c
  real, dimension(ilg,ilev), intent(out) :: pdclr, pdcld

  ! * locally defined workspace
  real, dimension(ilg) :: zdepr, zdeps
  real, dimension(ilg,ilev) :: pdepr, pdeps

  real :: ww, tw, rayon, asq, grav, rgas, rgocp, rgoasq
  real :: cpres, rgasv, cpresv
  common /params/ ww,tw,rayon,asq,grav,rgas,rgocp,rgoasq,cpres
  common /params/ rgasv,cpresv

  integer :: jk, il, ipt
  real :: vtmpc1, zicscav, tinv1, zbcscav, zmtof, zftom

  !* Physical constants
  real, parameter :: zmin=1.0E-20
  real, parameter :: zep=1.0
! ------------------------------------------------------------------------------

  vtmpc1 = rgasv / rgas - 1.0

  pdclr(:,:) = 0.0
  pdcld(:,:) = 0.0

  pdeps(:,:) = 0.0
  pdepr(:,:) = 0.0
  zdepr(:)   = 0.0
  zdeps(:)   = 0.0

  ! * Major vertical loop.
  ipt = il1 + (il2-il1)/2

  do jk = 1, ilev
    do il = il1, il2
      pxtp1c(il,jk) = max(0.0,pxtp1c(il,jk))
      pxtp10(il,jk) = max(0.0,pxtp10(il,jk))
    enddo  ! loop 110

    ! In-cloud scavenging (Giorgi + Chameides)
    !
    ! Note that pmratep is the precipitation production over this timestep
    ! (kg-h2o/kg-air), over the fraction of the grid square where rain is
    ! falling (zclf)

    do il = il1, il2
      if (pmratep(il,jk) > zmin) then
        zicscav = 1.0 - exp(-1.0e-04*ztmst - pmratep(il,jk)/zmlwc(il,jk))
        zicscav = zep * phenry(il,jk) * zicscav

        ! No scavenging in ice-clouds
        pdepr(il,jk) = pdepr(il,jk) + pxtp1c(il,jk) * zicscav * zclf(il,jk)
        pdcld(il,jk) = pdcld(il,jk) + pxtp1c(il,jk) * zicscav
      endif
    enddo  ! loop 120

    ! Below-cloud scavenging for ice and water clouds.
    !
    ! There is no below-cloud removal for ice clouds. Uptake to rain only 
    ! occurs for highly soluble species. Parameterization of first-order 
    ! loss rate is based on the rainfall rate (mm/hour)

    if (ibcwash == 1) then
      tinv1 = 1.0/298.0
      do il = il1, il2
        if (pfrain(il,jk) > zmin .and. clrfr(il,jk)>= 0.05) then
          zbcscav = 1.0 - exp(-1.0*ztmst*  &
                          (1.013E+05 / (pressg(il)*shj(il,jk)))**0.74  &
                        * (th(il,jk) * tinv1)**1.28 *                  &
                        6.10E-05 * (3600.0*pfrain(il,jk)/clrfr(il,jk))**0.626)

          pdepr(il,jk) = pdepr(il,jk) + zbcscav*pxtp10(il,jk)*clrfr(il,jk)

          if (zclf(il,jk) < 0.99 ) then
            pdclr(il,jk) = pdclr(il,jk) + zbcscav * pxtp10(il,jk)  &
                         * clrfr(il,jk) / (1.0-zclf(il,jk))
          endif
        endif
      enddo  ! loop 145
    endif

    do il = il1, il2
      zmtof = dshj(il,jk) * pressg(il) * pcons2
      zdepr(il) = zdepr(il) + pdepr(il,jk) * zmtof
    enddo

    ! Re-evaporation.
    !
    ! Only complete evaporation of precipitation in the clear-sky portion
    ! of the grid cell affected by rain will cause tracers to be released 
    ! into the environment.

    do il = il1, il2
      zftom = 1.0 / (dshj(il,jk)*pressg(il)*pcons2)
      pdepr(il,jk) = pdepr(il,jk) - zdepr(il)*zftom*pfevap(il,jk)
      if (zclf(il,jk) < 0.99 ) then
        pdclr(il,jk) = pdclr(il,jk) - zdepr(il) * zftom*pfevap(il,jk) &
                                                / (1.0-zclf(il,jk))
      endif
        zdepr(il) = zdepr(il) * (1.0 - pfevap(il,jk))
    enddo

    do il = il1, il2
      pdep3d(il,jk) = pdep3d(il,jk) + pdepr(il,jk) + pdeps(il,jk)
      pdclr (il,jk) = min(pdclr(il,jk),pxtp10(il,jk))
      pdcld (il,jk) = min(pdcld(il,jk),pxtp1c(il,jk))
    enddo
  enddo  ! loop 160, aka the major vertical loop
  !
  end subroutine wetdep4gasphs
end module wetdep4gasphs_mod
