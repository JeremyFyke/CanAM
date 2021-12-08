!>\file
!>\brief
!!
!! @author David Plummer
!
module read_def_arrays_mod

! Read and define arrays coming from external files.
!
! The subroutines in this module are called from gcm18.F90 when the logical
! switch_gas_chem=TRUE. The purpose of the subroutines contained here is to
! read the input fields for gas-phase chemistry from external files, and, if
! required, interpolate from their native pressure to the model sigma levels .
! Incoming fields are months, so time interpolation is done as well.
!

implicit none ; private

public :: getacem, getssad, getsfsa, getemis
public :: acemlev, ssadlev, sfsalev

contains

! -----------------------------------------------------------------------------

  subroutine getssad (apak, apal, ai, am, lsad, kount,      &
                      nlat, lon, ilat, ijpak, levssad, nfext)
! ------------------------------------------------------------------------------
! Based on getzon9
!     * Jul 23, 2021 - B.Winter  : adapt to CanAM5 and F90 syntax
!     * Nov 23, 2015 - D.Plummer : modify to read transient fields
!     * Jun 04, 2008 - J.Scinocca: modify for CCMVAL sulphate aerosols
!
! Incoming fields are zonal means on 64 latitudes and 61 pressure levels.
! Called by gcm18_init.h and gcm18.F
! ------------------------------------------------------------------------------

  implicit none

  integer, intent(in) :: ijpak   !< ijpak = lonsl*ilat+1 (128*(64/32)+1)
  integer, intent(in) :: ilat, kount, lon, nlat
  integer, intent(in) :: levssad  !< no. levels of specified stratospheric aerosol surface area density
  integer, intent(in) :: nfext  !< unit number of external file: nussad=32
  !
  ! * Arrays for cross-sections read in from external file
  real, dimension(nlat,levssad), intent(in) :: ai, am
  integer, dimension(levssad), intent(in) :: lsad
  !
  ! * Output 3-D pak fields (current and target).
  real, dimension(ijpak,levssad), intent(out) :: apak, apal
  !
  integer :: iyear, imdh, myrssti, isavdts
  common /keeptim/ iyear, imdh, myrssti, isavdts
  !
  integer*4 :: mynode
  integer :: ibuf, idat, machine, intsize
  common /icom/ ibuf(8),idat(1) 
  common /machtyp/ machine, intsize
  common /mpinfo/ mynode
  !
  integer :: i, iiday, imo, imot, inday, j, jend, jne, jnp, jse, jsp, jstart
  integer :: l, maxx, nc4to8, ni, nl, nlatq, nlath
  logical :: ok

! ------------------------------------------------------------------------------

  if (levssad /= 61) then
    write(6,*)'getssad: the number of levels in SSAD data to read does not'
    write(6,*)'         match the expected number:', levssad
    call xit('getssad',-10)
  endif
  !
  imo = imdh / 10000
  iiday = (iyear*100) + imo
  if (imo /= 12) then
    imot = imo + 1
    inday = 100*iyear + imot
  else
    imot = 1
    inday = (iyear+1)*100 + imot
  endif

  ! Dave's workaround for CMIP6. Force using 1850 for any year before 1850.
  if (iyear < 1850) then
    iiday = 185000 + imo
    inday = 185000 + imot
  endif

  if (kount == 0) inday = iiday
  !
  ! * Find and read loss rate cross-sections.
  !
  maxx = (nlat+8) * machine
  rewind nfext
  call find (nfext, nc4to8("ZONL"), iiday, nc4to8("SSAD"), -1, ok) 
  if (.not. ok) call xit('getssad',-1)
  !
  do l = 1, levssad
    call getfld2 (nfext, ai(1,l), nc4to8("ZONL"), iiday, nc4to8("SSAD"), &
                  lsad(l), ibuf, maxx, ok)

    if (.not. ok) then
      print *, 'getssad: problem with namtm; l, levssad = ', l, levssad
      call xit('getssad',-2)
    endif
  enddo
  !
  rewind nfext
  call find (nfext, nc4to8("ZONL"), inday, nc4to8("SSAD"), -1, ok)
  if (.not. ok) call xit('getssad',-3)
  !
  do l = 1, levssad
    call getfld2 (nfext, am(1,l), nc4to8("ZONL"), inday, nc4to8("SSAD"), &
                  lsad(l), ibuf, maxx, ok)
    if (.not. ok) then
      print *, 'getssad: problem with namtm; l,levssad = ', l, levssad
      call xit('getssad',-4)
    endif
  enddo
  !
  ! * MPI hook.
  jstart = mynode*ilat + 1
  jend   = mynode*ilat + ilat
  !
  ! * Process the levels one at a time.
  !
  if (mod(nlat,4) /= 0) call xit('getssad',-9)
  nlath = nlat / 2 
  nlatq = nlat / 4

  do l = 1, levssad
    ni = 0
    nl = 0
    !
    ! * Create 3-D packed fields.
    !
    do j = 1, nlatq
    
      jsp = j
      nl = nl+1
      if (nl >= jstart .and. nl <= jend) then  
        do i = 1, lon
          ni = ni + 1
          apak(ni,l) = ai(jsp,l)
          apal(ni,l) = am(jsp,l)
        enddo
      endif
      !
      jnp = nlat-j+1 
      nl = nl+1
      if (nl >= jstart .and. nl <= jend) then
        do i = 1, lon
          ni = ni + 1
          apak(ni,l) = ai(jnp,l)
          apal(ni,l) = am(jnp,l)
        enddo
      endif
      !
      jse = nlath-j+1
      nl = nl + 1
      if (nl >= jstart .and. nl <= jend) then  
        do i = 1, lon
          ni = ni + 1
          apak(ni,l) = ai(jse,l)
          apal(ni,l) = am(jse,l)
        enddo
      endif
      !
      jne = nlath + j
      nl=nl + 1
      if(nl >= jstart .and. nl <= jend) then
        do i = 1, lon
          ni = ni + 1
          apak(ni,l) = ai(jne,l)
          apal(ni,l) = am(jne,l)
        enddo
      endif
    enddo  ! loop 500
  enddo    ! loop 600
  !
  end subroutine getssad

! -----------------------------------------------------------------------------

  subroutine getsfsa (sfsapak, sfsapal, nlon, nlat, ijpak, &
                      iday, kount, nf, gg, ngg)
  ! ----------------------------------------------------------------------------
  ! * Aug 19/2021 - B. Winter: modify to interpolate incoming SO4 horizontally
  ! * Sep 28/2004 - D. Plummer
  !               - modified GETZON9 for use with sulphate surface area fields
  !
  ! Incoming fields are on a 129x64 horizontal grid, with 17 pressure levels.
  ! Time and vertical interpolation are called from physici.F90.
  !
  ! Reference from msizes: size of gg array, whatever it is
  ! ngg = max(ilgsld * nlatd,((ilev + 2) ** 2) * nlatd
  !     = max((192+2)* 96   ,((  49 + 2) ** 2) * 96
  !
  ! Called by gcm18_init.h and gcm18.F90
  ! ----------------------------------------------------------------------------

  use chem_params_mod, only : nlso4, pso4, mmd
  implicit none

  integer, intent(in) :: nf      !< unit number of file to open: nuso4=33
  integer, intent(in) :: ijpak   !< ijpak = lonsl*ilat+1 = (128*(64/32)+1)
  integer, intent(in) :: iday, kount, ngg, nlat, nlon
  real, dimension(ngg), intent(in) :: gg
  real, dimension(ijpak,nlso4), intent(out) :: sfsapak, sfsapal

  integer*4 :: mynode
  common /mpinfo/ mynode

  integer :: l, m, mdayr, n, nc4to8

! ------------------------------------------------------------------------------

  m = 0 
  do n = 1, 12 
    if (iday >= mmd(n)) m = n + 1
  enddo
  if (m == 0 .or. m == 13) m = 1

  mdayr = mmd(m)
  !if (mynode == 0) then
  !  write(6,*) "getsfsa: Reading SO4 fields from unit =", nf 
  !  write(6,*) "         iday, mdayr, nlso4", iday, mdayr, nlso4
  !  write(6,*) "         gg(1:10)", gg(1:10)
  !endif

  rewind nf

  ! At start-up, the sulphate fields will be held constant for the first 
  ! half-month.

  if (kount == 0) then
    do l = 1, nlso4
      call getggbx (sfsapak(1,l), nc4to8(" SO4"), nf, nlon, nlat, &
                    mdayr, int(pso4(l)), gg)
    enddo
    rewind nf
    do l = 1, nlso4
      call getggbx (sfsapal(1,l), nc4to8(" SO4"), nf, nlon, nlat, &
                    mdayr, int(pso4(l)), gg)
    enddo
  else
    do l = 1, nlso4
      call getggbx (sfsapal(1,l), nc4to8(" SO4"), nf, nlon, nlat, &
                    mdayr, int(pso4(l)), gg)
    enddo
  endif
  !
  end subroutine getsfsa

! ----------------------------------------------------------------------------

  subroutine getemis (sfempak, sfempal, nf, nlon, nlat, &
                      ijpak, iday, kount, idyovr, gg, ngg, namts)

! ------------------------------------------------------------------------------
! Read in monthly 2-D emission files
!
! The date read cycles over year 2000 for a timeslice run and advances 
! through time based on iyear for a transient run.
! The idyovr flag allows for an override of the standard date calculation
! if it is greater than zero.
! Incoming horizontal grid is 129x64.
! Called by gcm18_init.h and gcm18.F90
! ------------------------------------------------------------------------------

  use chem_params_mod, only : mmd
  implicit none

  integer, intent(in) :: nf  !< unit number of file to read: nusfcem=30
  integer, intent(in) :: ijpak   !< ijpak = lonsl*ilat+1 (128*(64/32)+1)
  integer, intent(in) :: iday, idyovr, kount, namts, ngg, nlon, nlat
  real, dimension(ngg), intent(in) :: gg
  real, dimension(ijpak), intent(out) :: sfempak, sfempal

  integer :: incy, m, mbuf2, n

  integer :: iyear, imdh, myrssti, isavdts
  common /keeptim/ iyear, imdh, myrssti, isavdts

! ------------------------------------------------------------------------------

  m = 0
  incy = 0

  do n = 1, 12
    if (iday >= mmd(n)) m = n + 1
  enddo
  if (m == 0) m=1
  if (m == 13) then
    m = 1
    incy = 1
  endif
  !
  if (myrssti == 0) then
    mbuf2 = 200000 + m
  else
    mbuf2 = 100*(iyear+incy) + m
  endif

  if (idyovr > 0) mbuf2 = idyovr

 ! write(6,*) 'getemis: Reading new emission fields', iday, mbuf2

  if (kount == 0) then
    call getagbx (sfempak, namts, nf, nlon, nlat, mbuf2, gg)
    call getagbx (sfempal, namts, nf, nlon, nlat, mbuf2, gg)
  else
    call getagbx (sfempal, namts, nf, nlon, nlat, mbuf2, gg)
  endif
  !
  end subroutine getemis

! ----------------------------------------------------------------------------

  subroutine getacem (acempak, acempal, lace, nf, nlon, nlat, ijpak,  &
                      iday, kount, gg, ngg, namts)
  !
  ! Called by gcm18_init.h and gcm18.F90
  !
  use chem_params_mod, only : mmd, nlvarc

  implicit none

  integer, intent(in) :: nf  !< unit number of file to read: nuacftem=31
  integer, intent(in) :: ijpak   !< ijpak = lonsl*ilat+1 (128*(64/32)+1)
  integer, intent(in) :: iday, kount, namts, ngg, nlat, nlon
  integer, dimension(nlvarc), intent(in) :: lace
  real, dimension(ngg), intent(in) :: gg

  real, dimension(ijpak,nlvarc), intent(out) :: acempak, acempal

  integer :: i, k, m, n, incy, mbuf2

  integer :: iyear, imdh, myrssti, isavdts
  common /keeptim/ iyear, imdh, myrssti, isavdts

! -----------------------------------------------------------------------------
  m = 0
  incy = 0
  do n = 1, 12
    if (iday >= mmd(n)) m = n + 1
  enddo

  if (m == 0) m=1
  if (m == 13) then
    m = 1
    incy = 1
  endif

  if (myrssti == 0) then
    mbuf2 = 200000 + m
  else
    mbuf2 = 100*(iyear+incy) + m
  endif

!  write(6,*) "getemis: Reading new ACFT emission fields", iday, mbuf2
  rewind nf
  !
  ! Aircraft emissons are zero for years before 1920 and no fields have been 
  ! included in the AC emissions file.

  if (mbuf2 > 192000) then
    if (kount == 0) then
      do k = 1, nlvarc
        call getggbx (acempak(1,k), namts, nf, nlon, nlat, mbuf2, lace(k), gg)
      enddo

      rewind nf
      do k = 1, nlvarc
        call getggbx (acempal(1,k), namts, nf, nlon, nlat, mbuf2, lace(k), gg)
      enddo
    else
      do k = 1, nlvarc
        call getggbx (acempal(1,k), namts, nf, nlon, nlat, mbuf2, lace(k), gg)
      enddo
    endif

  else

    do k = 1, nlvarc
      do i = 1, ijpak
        acempak(i,k) = 0.0
      enddo
    enddo
    do k = 1, nlvarc
      do i = 1, ijpak
        acempal(i,k) = 0.0
      enddo
    enddo
  endif

  end subroutine getacem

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
  real, dimension(ilg,lev), intent(in)    :: shtj, throw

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
      xw1(k) = xw1(k+1) + rog*throw(i,k+1)*log(shtj(i,k+1)/shtj(i,k))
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

end module read_def_arrays_mod
