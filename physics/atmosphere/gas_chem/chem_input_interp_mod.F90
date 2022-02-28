!>\file
!>\brief
!!
!! @author Barbara Winter
!
module chem_input_interp_mod

! Interpolate input field from pressure levels to model levels.
!
! The subroutines in this module are called from physici.F90 when the logical
! switch_gas_chem=TRUE. The purpose of the subroutines contained here is to
! interpolate the input fields for gas-phase chemistry from their native pressure
! to the model sigma levels. Incoming fields are months, so time interpolation is done as well.
!

implicit none ; private

public :: acemlev, ssadlev, sfsalev

contains

! ----------------------------------------------------------------------------

  subroutine acemlev (acemphs, acemrow, pressg, shtj, throw, rgas, &
                      grav, ilg, il1, il2, ilev, lev)

  ! --------------------------------------------------------------------------
  ! The original aircraft emissions are given on a geometric height grid
  ! and have units of molecules/cm^3/sec.
  ! This subroutine puts them onto model levels.
  ! NB: the heights are poorly defined as they come from aircraft altimeter
  !     (pressure) readings. They are therefore treated as heights above the
  !     surface, but transit to constant height at 10km.
  !
  ! Called by physici.F.
  ! --------------------------------------------------------------------------

  use chem_params_mod, only : nlvarc, zed

  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg, lev
  real, intent(in) :: rgas, grav
  real, dimension(ilg), intent(in)        :: pressg
  real, dimension(ilg,nlvarc), intent(in) :: acemrow
  real, dimension(ilg,ilev), intent(in)   :: throw
  real, dimension(ilg,lev), intent(in)    :: shtj

  real, dimension(ilg,ilev), intent(out)   :: acemphs

  ! Local variables and arrays
  integer ::  i, k, itg, iz
  real :: rog, zsfc, sfac, sifac, dz1
  real, dimension(lev)  :: xw1
  real, dimension(ilev) :: xw2
  real, dimension(nlvarc) ::  zace
  real, dimension(nlvarc+1) :: zedm, zedw

! -----------------------------------------------------------------------------

  rog = rgas/grav

  ! Calculate boundaries of AC emissions
  zedm(1) = 0.0
  do k = 2, nlvarc
    zedm(k) = 0.5 * (zed(k-1)+zed(k))
  enddo
  zedm(nlvarc+1) = zed(nlvarc) + 0.5*(zed(nlvarc)-zed(nlvarc-1))

  ! Find the level where the aircraft emissions transition to constant height
  itg = 1
  do k = 1, nlvarc
    if (zedm(k) < 10000.0) itg = k
  enddo

  do i = il1, il2
    ! Estimate height of the surface from the surface pressure,
    ! then calculate the heights of the layer interfaces
    zsfc = max(7500.0 * alog(1.012E+05/pressg(i)), 0.0)
    xw1(ilev+1) = zsfc
    do k = ilev, 1, -1
      xw1(k) = xw1(k+1) + rog*throw(i,k)*log(shtj(i,k+1)/shtj(i,k))
    enddo

    ! Modify the levels of the input aircraft emissions to acount for topography
    sfac = (zedm(itg) - zsfc)/zedm(itg)
    do k = 1, itg
      zedw(k) = zsfc + sfac*zedm(k)
    enddo
    do k = itg+1, nlvarc+1
      zedw(k) = zedm(k)
    enddo

    ! Modify the aircraft emissions for the modified levels in order to
    ! preserve the vertical integral
    sifac = 1.0/sfac
    do k=1,itg-1
      zace(k) = acemrow(i,k)*sifac
    enddo
    do k=itg,nlvarc
      zace(k) = acemrow(i,k)
    enddo

    ! Place the emissions onto the model grid, preserving the vertical integral
    do k = 1, ilev
      xw2(k) = 0.0
    enddo

    iz = 2
    do k = ilev, 1, -1

      if (xw1(k) >= zedw(nlvarc+1)) exit

      if (xw1(k) <= zedw(iz)) then
        xw2(k) = (xw1(k) - xw1(k+1))*zace(iz-1)
      else
        dz1 = min(zedw(iz)-zedw(iz-1), zedw(iz)-xw1(k+1))
        xw2(k) = dz1*zace(iz-1)

        do
          iz = iz + 1
          dz1 = min(zedw(iz)-zedw(iz-1), xw1(k)-zedw(iz-1))
          xw2(k) = xw2(k) + dz1*zace(iz-1)
          if (xw1(k) <= zedw(iz)) exit
        enddo

      endif
    enddo

    ! Finish up the last model level containing some of the AC emissions fields
    dz1 = min(zedw(iz)-zedw(iz-1), zedw(iz)-xw1(k+1))
    xw2(k) = dz1 * zace(iz-1)

    do
      iz = iz + 1
      if (iz > nlvarc+1) exit
      dz1 = min(zedw(iz)-zedw(iz-1), xw1(k)-zedw(iz-1))
      xw2(k) = xw2(k) + dz1*zace(iz-1)
    enddo

    do k=1,ilev
      acemphs(i,k) = xw2(k)/(xw1(k) - xw1(k+1))
    enddo

  enddo   ! end loop over levels i=il1,il2
  !
  end subroutine acemlev

! ----------------------------------------------------------------------------

  subroutine ssadlev (ssadphs, ssadrow, pressg, shj, ilev, il1, il2, ilg)

  ! --------------------------------------------------------------------------
  ! * This routine interpolates the input SSADROW for the current latitude
  ! * (corresponding to PREF grid) to the local pressure grid.
  !
  ! * Aug 30/21  - B. Winter. Syntax change to F90, adaptation for CanAM5
  ! * Sep 05/13  - D. Plummer.  SSAD coming in on pressure levels
  ! * Jun 04/08. - J. Scinocca. Change for CCMVal aerosols
  ! * Feb 22/05. - C. Curry. Inserted new "merged" p-levels (PREF=46)
  ! * Apr 29/04. - C. Curry. Fixed first entry in DATA PREF
  ! * Apr 14/04. - C. Curry. Removed unused ILAT from call list
  ! * Summer/03. - C. Curry. Fixed typo in DATA PREF
  ! * Apr 11/03. - J. Scinocca. After ozon9
  ! * Sep 12/96. - M. Lazare, J. De Grandpre.
  ! *              Like previous version OZON8 except incoming array is now
  ! *              ozone volume mixing ratio instead of integrated amount in
  ! *              CMSSTP from the top (revised initialization program INITOZ6
  ! *              instead of INITOZ5) to remove kinks in solar heating which
  ! *              result from interpolating the accumulated amount, then
  ! *              determining layer amounts by subtraction.
  ! * Jan 05/94. - M. Lazare. Previous version OZON8.
  !
  ! Called by physici.F.
  ! --------------------------------------------------------------------------

  use chem_params_mod, only : levssad, pref
  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg

  real, dimension(ilg), intent(in) :: pressg     !< surface pressure \f$[Pa]\f$
  real, dimension(ilg,ilev), intent(in) :: shj   !< eta-level for mid-point of thermodynamic layer
  real, dimension(ilg,levssad), intent(in) :: ssadrow

  real, dimension(ilg,ilev), intent(out) :: ssadphs

  ! * Local arrays
  integer :: i, k, l, lstart
  real :: slope, tercep
  real, dimension(ilg) ::  x, xm, y, ym, ploc, ris

! ------------------------------------------------------------------------------

  if (levssad /= 61) then
    print *, 'ssadlev: wrong value for LEVSSAD! Should be 61, not', levssad
    call xit('ssadlev',-1)
  endif

  ! Locate indices for interpolation at full pressure levels.
  ! Note: The code has been altered so that outside the range PREF(1:61)
  ! the interpolated field is assigned the value of zero.
  lstart = 1
  do l = 1, ilev

    do i = il1, il2
      ris(i) = 0.0
    enddo

    do k = lstart, levssad
      do i = il1, il2
        ploc(i) = shj(i,l) * pressg(i)

        if (pref(1) >= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = 1.0
          x(i)   = pref(2)
          xm(i)  = pref(1)
          y(i)   = 0.0
          ym(i)  = 0.0
        endif
        if (pref(k) >= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = real(k)
          x(i)   = pref(k)
          xm(i)  = pref(k-1)
          y(i)   = ssadrow(i,k)
          ym(i)  = ssadrow(i,k-1)
        endif
        if (pref(levssad) <= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = real(levssad)
          x(i)   = pref(levssad)
          xm(i)  = pref(levssad-1)
          y(i)   = 0.0
          ym(i)  = 0.0
        endif
      enddo ! loop 130
    enddo   ! loop 140

    ! Linear interpolation:
    lstart = levssad
    do i = il1, il2
      lstart = min(lstart, nint(ris(i)))
      slope   = (y(i) - ym(i)) / (x(i) - xm(i))
      tercep  = ym(i) - slope * xm(i)
      ssadphs(i,l) = slope * ploc(i) + tercep
    enddo

  enddo   ! end loop L=1,ILEV
  !
  end subroutine ssadlev

! ----------------------------------------------------------------------------

  subroutine sfsalev (sfsaphs, sfsarow, pressg, shj, ilev, il1, il2, ilg)

  ! --------------------------------------------------------------------------
  ! * This routine interpolates the input sulphate field (SFSAROW) to model
  ! * thermodynamic levels.
  !
  ! * Aug 23/21  - B. Winter  Adapted from oxp2e.F90 and ssadlev.F90
  !
  ! Called by physici.F90.
  ! --------------------------------------------------------------------------

  ! status: don't really get what these loops do. And why is pressure being
  ! interpolated linearly instead of logP ?

  use chem_params_mod, only : nlso4, pso4
  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg

  real, dimension(ilg), intent(in) :: pressg     !< surface pressure \f$[Pa]\f$
  real, dimension(ilg,ilev), intent(in) :: shj   !< eta-level for mid-point of thermodynamic layer
  real, dimension(ilg,nlso4), intent(in) :: sfsarow

  real, dimension(ilg,ilev), intent(out) :: sfsaphs

  ! * Local arrays
  integer :: i, k, l, lstart
  real :: slope, tercep
  real, dimension(ilg) ::  xa, xm, ya, ym, ploc, ris

! ------------------------------------------------------------------------------

  if (nlso4 /= 17) then
    print *, 'sfsalev: wrong value for NLSO4! Should be 17, not', nlso4
    call xit('sfsalev',-1)
  endif

  ! Pressure levels in the following calculations have to be in Pascals, not
  ! hPa, hence multiplication by 100.0 wherever pso4 appears.
  !
  ! Locate indices for interpolation at full pressure levels.
  lstart = 1
  do l = 1, ilev

    do i = il1, il2
      ris(i) = 0.0
    enddo

    do k = lstart, nlso4
      do i = il1, il2
        ploc(i) = shj(i,l) * pressg(i)

        if (pso4(1)*100.0 >= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = 1.0
          xa(i) = pso4(2)*100.0
          xm(i) = pso4(1)*100.0
          ya(i) = sfsarow(i,1)
          ym(i) = sfsarow(i,1)
        endif

        if (pso4(k)*100.0 >= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = real(k)
          xa(i)  = pso4(k)*100.0
          xm(i)  = pso4(k-1)*100.0
          ya(i)  = sfsarow(i,k)
          ym(i)  = sfsarow(i,k-1)
        endif

        if (pso4(nlso4)*100.0 <= ploc(i) .and. ris(i) == 0.0) then
          ris(i) = real(nlso4)
          xa(i) = pso4(nlso4)*100.0
          xm(i) = pso4(nlso4-1)*100.0
          ya(i) = sfsarow(i,nlso4)
          ym(i) = sfsarow(i,nlso4)
        endif
      enddo ! loop 130
    enddo   ! loop 140

    ! Linear interpolation (volume mixing ratio):
    lstart = nlso4
    do i = il1, il2
      lstart = min(lstart, nint(ris(i)))
      slope   = (ya(i) - ym(i)) / (xa(i) - xm(i))
      tercep  = ym(i) - slope * xm(i)

      ! Dave's email of 20.08.2021 suggests the following for model levels
      ! outside the range of the incoming field levels.
      if ( ploc(i) < pso4(1)*100.0 ) then
        sfsaphs(i,l) = 2.0e-07
      elseif ( ploc(i) > pso4(nlso4)*100.0 ) then
        sfsaphs(i,l) = sfsarow(i,nlso4)
      else
        sfsaphs(i,l) = slope * ploc(i) + tercep
      endif
    enddo

  enddo   ! end loop L=1,ILEV
  !
  end subroutine sfsalev

! ----------------------------------------------------------------------------

end module chem_input_interp_mod
