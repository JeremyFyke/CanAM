!>\file
!>\brief Purpose: Calculate wet deposition of trace gas-phase species
!!
!! @author David Plummer
!
module wetdep4gasphs_mod
contains

  subroutine wetdep4gasphs (pxtp10, pxtp1c, zmtof, shj, pressg, th, pmratep,  &
                            zmlwc, pfrain, pdep3d, zclf,clrfr, phenry,pfevap,&
                            pdclr,pdcld, ztmst, ibcwash, ilg,il1,il2,ilev)

! ------------------------------------------------------------------------------
! * Purpose  : Calculate the wet scavenging of gas-phase species in clouds.
! * Interface: This routine is called from xtchemie6.F90 when switch_gas_chem=T
! ------------------------------------------------------------------------------
  implicit none

  integer, intent(in) :: ibcwash, ilg, il1, il2, ilev
  real, intent(in) :: ztmst

  real, dimension(ilg), intent(in) :: pressg
  real, dimension(ilg,ilev), intent(in) :: clrfr, zmtof, pfevap, pfrain, phenry
  real, dimension(ilg,ilev), intent(in) :: pmratep, shj, th, zclf, zmlwc
  real, dimension(ilg,ilev), intent(inout) :: pdep3d, pxtp10, pxtp1c
  real, dimension(ilg,ilev), intent(out) :: pdclr, pdcld

  ! * locally defined workspace
  real, dimension(ilg) :: zdepr, zdeps
  real, dimension(ilg,ilev) :: pdepr, pdeps

  integer :: jk, il, ipt
  real :: zicscav, tinv1, zbcscav, zftom

  !* Physical constants
  real, parameter :: zmin=1.0E-20
  real, parameter :: zep=1.0
! ------------------------------------------------------------------------------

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
      zdepr(il) = zdepr(il) + pdepr(il,jk) * zmtof(il,jk)
    enddo

    ! Re-evaporation.
    !
    ! Only complete evaporation of precipitation in the clear-sky portion
    ! of the grid cell affected by rain will cause tracers to be released
    ! into the environment.

    do il = il1, il2
      zftom = 1.0 / zmtof(il,jk)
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


!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
!!
!! Changes made before git 2018 and git version control can be found \ref wetdep4gasphs_mod_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="wetdep4gasphs_mod_change_log">Changelog for wetdep4gasphs_mod</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>July. 19. 2021</td>		<td>B. Winter</td>			<td><ul><li>Adjusted for canam5 with f90 syntax							</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June. 14. 2019</td>		<td>D. Plummer</td>			<td><ul><li>First version derived from wetdep4 see historical notes in wetdep4.F90.		</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
