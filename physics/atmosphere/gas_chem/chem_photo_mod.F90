!>\file
!>\brief
!!
!! @author David Plummer
!
module chem_photo_mod

contains

! -----------------------------------------------------------------------------

  subroutine photolysis2 (ajv, zpos, apm, asza, ozcrow, csalrol, rjvtab1,   &
                          rjvtab2, qo3c, qpref, qzenang, qo3srat, qralb,    &
                          jpidx1, jpidx2, il1, il2, ilg, ilev, nbs, jpntjv, &
                          jpnjt1, jpnjt2, jpntpl, jpntsza, jpntoz, jpnalb)

  ! ---------------------------------------------------------------------------
  ! This subroutine finds appropriate values of photolysis rates in the 
  ! Js library and interpolates them for use in the chemical module.
  !
  ! Called by chem3.f.
  ! Calls interp2.f.
  ! ---------------------------------------------------------------------------

  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg, jpnalb, jpnjt1, jpnjt2, jpntjv
  integer, intent(in) :: jpntoz, jpntpl, jpntsza, nbs
  integer (kind=8), dimension(jpnjt1), intent(in) :: jpidx1
  integer (kind=8), dimension(jpnjt2), intent(in) :: jpidx2

  real, dimension(ilg),     intent(in) :: asza
  real (kind=8), dimension(jpntpl),  intent(in) :: qo3c, qpref
  real (kind=8), dimension(jpntsza), intent(in) :: qzenang
  real (kind=8), dimension(jpntoz),  intent(in) :: qo3srat
  real (kind=8), dimension(jpnalb),  intent(in) :: qralb
  real, dimension(ilg,ilev),intent(in) :: apm, ozcrow
  real, dimension(ilg,nbs), intent(in) :: csalrol
  real (kind=8), dimension(jpnjt1,jpntpl,jpntsza,jpntoz), intent(in) :: rjvtab1
  real (kind=8), dimension(jpnjt2,jpntpl,jpntsza,jpntoz,jpnalb), &
                                                          intent(in) :: rjvtab2

  real, dimension(ilg,ilev), intent(out) :: zpos
  real, dimension(jpntjv,ilg,ilev), intent(out) :: ajv

  ! Locally arrays and variables
  real, dimension(400) :: zs

  integer :: i, ii, ik, n, impt
  real :: sralb, rjmin, rjmax

  ! Common block to pass information of earth's eccentric orbit
  ! Used to factor J with earth's orbit.
  real rrsq
  common /eccent/ rrsq

  ! Log-pressure scale height (m)
  real, parameter :: qsh=7500.0

  ! ---------------------------------------------------------------------------

  if (jpntpl > 400) call xit ('photolysis: jpntpl error', -1)

  ajv(:,:,:) = 0.0

  ! Compute fixed standard-profile log-p height (once).
  ! ZS (alternative coordinate) is -H.ln(p/po), where H and po are arbitary.
  zs(1) = 0.0
  do i = 2, jpntpl
    zs(i) = -qsh * log( qpref(i)/qpref(1) )
  enddo

  ! Divide the SZA search in two to avoid always searching through the large 
  ! number of entries at high SZAs  [SZA = solar zenith angle]
  impt = 0
  do i = 1, jpntsza
    if (qzenang(i) <= 80.0) impt = i
  enddo

  ! Use the clear-sky albedo in the visible band for photolysis rate look-up.
  do ii = il1, il2
    if (asza(ii) < 100.0) then
      do ik = 1, ilev
        sralb = csalrol(ii,1)

        call interp2 (ajv(1,ii,ik), zpos(ii,ik), ozcrow(ii,ik), asza(ii),  &
                      apm(ii,ik), sralb, zs, qsh,                      &
                      rjvtab1, rjvtab2, qo3c, qpref, qzenang, qo3srat, &
                      qralb, jpidx1, jpidx2, jpntjv, jpnjt1, jpnjt2,   &
                      jpntpl, jpntsza, jpntoz, jpnalb, impt)
      enddo
    endif
  enddo

  ! Scale by orbital distance variation
  ajv(:,:,:) = rrsq * ajv(:,:,:)

  ! Set J-value limits
  rjmin = 1.0e-20
  rjmax = 1.0

  do ik = 1, ilev
    do ii = il1, il2
      do n = 1, jpntjv
        ajv(n,ii,ik) = max(ajv(n,ii,ik), rjmin)
        ajv(n,ii,ik) = min(ajv(n,ii,ik), rjmax)
      enddo
    enddo
  enddo
  !
  end subroutine photolysis2

! -----------------------------------------------------------------------------

  subroutine interp2 (ajv, zpos, pto3, pang, pr, sralb, zs, qsh,        &
                      rjvtab1, rjvtab2, qo3c, qpref, qzenang, qo3srat,  &
                      qralb, jpidx1, jpidx2, jpntjv, jpnjt1, jpnjt2,    &
                      jpntpl, jpntsza, jpntoz, jpnalb, impt)

  !----------------------------------------------------------------------

  implicit none

  integer, intent(in) :: impt, jpnalb, jpnjt1, jpnjt2, jpntjv, jpntoz
  integer, intent(in) :: jpntpl, jpntsza
  integer (kind=8), dimension(jpnjt1), intent(in) :: jpidx1
  integer (kind=8), dimension(jpnjt2), intent(in) :: jpidx2

  real, intent(in) :: pto3     !< ozone column
  real, intent(in) :: pang     !< solar zenith angle
  real, intent(in) :: pr       !< pressure of mid point of layer (Pa)
  real, intent(in) :: sralb    !< surface albedo
  real, intent(in) :: qsh
  real, dimension(400),     intent(in) :: zs
  real (kind=8), dimension(jpntpl),  intent(in) :: qo3c ,qpref
  real (kind=8), dimension(jpntsza), intent(in) :: qzenang
  real (kind=8), dimension(jpntoz),  intent(in) :: qo3srat
  real (kind=8), dimension(jpnalb),  intent(in) :: qralb
  real (kind=8), dimension(jpnjt1,jpntpl,jpntsza,jpntoz), intent(in) :: rjvtab1
  real (kind=8), dimension(jpnjt2,jpntpl,jpntsza,jpntoz,jpnalb),     &
                                                          intent(in) :: rjvtab2

  real, intent(out) :: zpos  !< position of current point in the height index of the J-value look-up table
  real, dimension(jpntjv), intent(out) :: ajv  !< photolysis rates

  ! Local work
  integer :: i, j, k, nn
  integer :: ia, ia1, ix, iz, iz1, i3, i31, is, is1, i1, j1, k1
  real :: qfak, p0, zstr, qdzr, qo3std, qo3rat, dalb
  real :: qsum, qsum1, qsum2
  real, dimension(3) :: delta
  real, dimension(2,2,2) :: weight
! ------------------------------------------------------------------

  if (jpntsza > 100) call xit ('interp2: jpntsza error', -1)
  if (jpntoz  > 100) call xit ('interp2: jpntoz error', -2)

  qfak = log(10.0)
  p0 = qpref(1)

  ! Find the position of the current solar zenith angle
  if (pang < qzenang(impt)) then
    ia = 1
    do i = 2, impt-1
      if (pang >= qzenang(i)) ia = i
    enddo
  else
    ia = impt
    do i = impt+1, jpntsza-1
      if (pang >= qzenang(i)) ia = i
    enddo
  endif

  ! Find the position of the current pressure
  !
  ! Compute Z* from reference P and local pressure.
  ! Interpolate table for local Z* relative to ref Z*.
  zstr = -qsh * log(pr/p0)
  if (zstr < 0.0) zstr = 0.0

  ! Slow search [sic]. The denominator of 575.0 is chosen to be close to, but
  ! below, the actual point.
  ix = int(zstr / 575.0)
  if (ix > jpntpl-1) ix = jpntpl - 1
  if (ix < 1) ix = 1

  do k = ix, jpntpl-1
    if (zs(k) > zstr) goto 210
  enddo
 210  iz = k-1 ! index of level below point

  if (iz == 0) iz = 1
  qdzr = (zstr-zs(iz)) / (zs(iz+1)-zs(iz))
  zpos = float(iz) + qdzr

  ! Find the position of the current overhead ozone column
  qo3std = qo3c(iz)  + (qo3c(iz+1)-qo3c(iz))*qdzr
  qo3rat = pto3/qo3std

  qo3rat = max(qo3rat, qo3srat(1)+0.00001)
  qo3rat = min(qo3rat, qo3srat(jpntoz))
  i3 = int(qo3rat*4)

  ! Find the position of the current albedo
  is = 1
  do i = 2, jpnalb-1
    if (sralb > qralb(i)) is = i
  enddo

  dalb = (sralb-qralb(is)) / (qralb(is+1)-qralb(is))
  dalb = max(dalb, 0.0)
  dalb = min(dalb, 1.0)

  delta(1) =  qdzr
  delta(2) = (pang - qzenang(ia))/(qzenang(ia+1)-qzenang(ia))

  if (i3 < jpntoz) then
    delta(3) = (qo3rat - qo3srat(i3))/(qo3srat(i3+1)-qo3srat(i3))
    i31 = i3 + 1
  else
    delta(3) = 0.0
    i31 = i3
  endif

  ia1 = ia + 1
  iz1 = iz + 1
  is1 = is + 1

  do i = 1,2
    i1 = mod(i,2)
    do j = 1,2
      j1 = mod(j,2)
      do k = 1,2
        k1 = mod(k,2)

        weight(i,j,k) = (2.0-i-delta(1)) * (2.0-j-delta(2)) * (2.0-k-delta(3))
        if (mod(i1+j1+k1,2) == 1) weight(i,j,k) = -weight(i,j,k)
      enddo
    enddo
  enddo

  do nn = 1, jpnjt1
    qsum = 0.e0
    qsum = weight(1,1,1)*rjvtab1(nn,iz,ia,i3)   &
         + weight(1,1,2)*rjvtab1(nn,iz,ia,i31)  &
         + weight(1,2,1)*rjvtab1(nn,iz,ia1,i3)  &
         + weight(1,2,2)*rjvtab1(nn,iz,ia1,i31) &
         + weight(2,1,1)*rjvtab1(nn,iz1,ia,i3)  &
         + weight(2,1,2)*rjvtab1(nn,iz1,ia,i31) &
         + weight(2,2,1)*rjvtab1(nn,iz1,ia1,i3) &
         + weight(2,2,2)*rjvtab1(nn,iz1,ia1,i31)

    if (qsum <= 0.0) qsum=0.
    ajv(jpidx1(nn)) = exp(-qfak*qsum)
  enddo

  do nn = 1, jpnjt2
    qsum1 = 0.e0
    qsum2 = 0.e0
    qsum1 = weight(1,1,1)*rjvtab2(nn,iz,ia,i3,is)   &
          + weight(1,1,2)*rjvtab2(nn,iz,ia,i31,is)  &
          + weight(1,2,1)*rjvtab2(nn,iz,ia1,i3,is)  &
          + weight(1,2,2)*rjvtab2(nn,iz,ia1,i31,is) &
          + weight(2,1,1)*rjvtab2(nn,iz1,ia,i3,is)  &
          + weight(2,1,2)*rjvtab2(nn,iz1,ia,i31,is) &
          + weight(2,2,1)*rjvtab2(nn,iz1,ia1,i3,is) &
          + weight(2,2,2)*rjvtab2(nn,iz1,ia1,i31,is)

    qsum2 = weight(1,1,1)*rjvtab2(nn,iz,ia,i3,is1)   &
          + weight(1,1,2)*rjvtab2(nn,iz,ia,i31,is1)  &
          + weight(1,2,1)*rjvtab2(nn,iz,ia1,i3,is1)  &
          + weight(1,2,2)*rjvtab2(nn,iz,ia1,i31,is1) &
          + weight(2,1,1)*rjvtab2(nn,iz1,ia,i3,is1)  &
          + weight(2,1,2)*rjvtab2(nn,iz1,ia,i31,is1) &
          + weight(2,2,1)*rjvtab2(nn,iz1,ia1,i3,is1) &
          + weight(2,2,2)*rjvtab2(nn,iz1,ia1,i31,is1)

    if (qsum1 <= 0.0) qsum1 = 0.0
    if (qsum2 <= 0.0) qsum2 = 0.0

    ajv(jpidx2(nn)) = exp( -qfak*((1.0-dalb)*qsum1 + dalb*qsum2) )
  enddo
  !
  return
  end subroutine interp2

! -----------------------------------------------------------------------------

  subroutine jayno (ajv, apm, airrow, cszchem, ozcrow, nocrow, qconst,  &
                   jpntjv, il1, il2, ilg, ilev)

  ! ----------------------------------------------------------------------------
  ! This subroutine calculates the photolysis rate for NO, which overwrites 
  ! the rate taken from the original photolysis rate look-up table.
  ! See Minschwaner and Siskind, JGR, 98, 20401-20412, 1993, for the algorithm.
  !
  ! D. Plummer, July 2004
  !
  ! Subroutine currently targeting photolysis reaction no. 36 
  ! Called by chem3.f.
  ! ---------------------------------------------------------------------------

  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg, jpntjv

  real, intent(in) :: apm(ilg,ilev)    !< pressure on model levels (Pa)
  real, intent(in) :: airrow(ilg,ilev) !< background number density (molecules cm-3)
  real, intent(in) :: cszchem(ilg)     !< cosine of solar zenith angle
  real, intent(in) :: ozcrow(ilg,ilev) !< vertical O3 column above each model level (molec. cm-2)
  real, intent(in) :: nocrow(ilg,ilev) !< vertical NO column above each model level (molec. cm-2)
  real, intent(in) :: qconst           !< scalar constant to convert pressure in Pa to a column of air in (molec. cm-2)

  real, intent(inout) :: ajv(jpntjv,ilg,ilev) !< photolysis rates on model levels (s-1)

  ! Local variables
  integer :: i, j, jz, k, l, m
  real :: o2tra, prx, scolo2, tauno

  real, save :: cwork(3)
!$OMP THREADPRIVATE (cwork)

  ! Constants for the NO photolysis parameterization
  ! Parameterization sums contribution to NO photolysis from three different 
  ! bands. The contribution from each of these three bands is calculated using
  ! a quadrature based on six sub-bands.
  real, save :: inot(3) = (/ 9.154e+11, 3.315e+11, 3.450e+11 /)
  real, save :: cso3(3) = (/ 4.80e-19,  6.88e-19,  7.29e-19 /)
  real, save :: cso2(3,6)
  real, save, dimension(3,6,2) :: wght, csno
!$OMP THREADPRIVATE (inot,cso3,cso2,wght,csno)

  ! 1)  the O2 (5-0) band, NO d(0-0) band, 190.2 - 192.5nm
  data cso2(1,:) /1.117e-23,2.447e-23,7.188e-23, 3.042e-22,1.748e-21,1.112e-20/
  data wght(1,:,1) /0.00e+00, 5.12e-02, 1.36e-01, 1.65e-01, 1.41e-01, 4.50e-02/
  data wght(1,:,2) /0.00e+00, 5.68e-03, 1.52e-02, 1.83e-02, 1.57e-02, 5.00e-03/
  data csno(1,:,1) /0.00e+00, 1.32e-18, 6.35e-19, 7.09e-19, 2.18e-19, 4.67e-19/
  data csno(1,:,2) /0.00e+00, 4.41e-17, 4.45e-17, 4.50e-17, 2.94e-17, 4.35e-17/

  ! 2) the O2 (9-0) band, NO d(1-0) band, 183.1 - 184.6nm
  data cso2(2,:) /1.350e-22,2.991e-22,7.334e-22, 3.074e-21,1.689e-20,1.658e-19/
  data wght(2,:,1) /0.00e+00, 0.00e+00, 1.93e-03, 9.73e-02, 9.75e-02, 3.48e-02/
  data wght(2,:,2) /0.00e+00, 0.00e+00, 2.14e-04, 1.08e-02, 1.08e-02, 3.86e-03/
  data csno(2,:,1) /0.00e+00, 0.00e+00, 3.05e-21, 5.76e-19, 2.29e-18, 2.21e-18/
  data csno(2,:,2) /0.00e+00, 0.00e+00, 3.20e-21, 5.71e-17, 9.09e-17, 6.00e-17/

  ! 3) the O2 (10-0) band, NO d(1-0) band, 181.6 - 183.1nm
  data cso2(3,:) /2.968e-22,5.831e-22,2.053e-21, 8.192e-21,4.802e-20,2.655e-19/
  data wght(3,:,1) /4.50e-02, 1.80e-01, 2.25e-01, 2.25e-01, 1.80e-01, 4.50e-02/
  data wght(3,:,2) /5.00e-03, 2.00e-02, 2.50e-02, 2.50e-02, 2.00e-02, 5.00e-03/
  data csno(3,:,1) /1.80e-18, 1.50e-18, 5.01e-19, 7.20e-20, 6.72e-20, 1.49e-21/
  data csno(3,:,2) /1.40e-16, 1.52e-16, 7.00e-17, 2.83e-17, 2.73e-17, 6.57e-18/

  ! ---------------------------------------------------------------------------

  do j = 1, ilev
    do i = il1, il2
      scolo2 = 0.21 * apm(i,j) * qconst / cszchem(i)
      if (cszchem(i) > 0.0 .and. scolo2 < 1.0e24) then

        do k = 1, 3
          cwork(k) = 0.0
          do l = 1, 6
            o2tra = exp(-1.0*scolo2*cso2(k,l))
            do m = 1, 2
              tauno = csno(k,l,m) * nocrow(i,j) / cszchem(i)
              if (tauno < 50.0) then
                cwork(k) = cwork(k)   &
                         + o2tra * csno(k,l,m) * wght(k,l,m) * exp(-1.0*tauno)
              endif
            enddo
          enddo
        enddo

        prx = 1.65e+09 / (5.1e+07 + 1.65e+09 + 1.5e-09*0.79*airrow(i,j))
        ajv(36,i,j) = prx*inot(1)*cwork(1) * exp( -1.0*cso3(1)*ozcrow(i,j) &
                    / cszchem(i) )   &
                    + inot(2)*cwork(2)*exp(-1.0*cso3(2)*ozcrow(i,j)/cszchem(i))&
                    + inot(3)*cwork(3)*exp(-1.0*cso3(3)*ozcrow(i,j)/cszchem(i))
        ajv(36,i,j) = max(ajv(36,i,j),1.0e-15)

      else
        ajv(36,i,j) = 1.0e-15
      endif
    enddo  ! loop 150 over i=il1,il2
  enddo  ! loop 100 over j=1,ilev
  !
  end subroutine jayno

! -----------------------------------------------------------------------------

  subroutine cldcorr (ajv, alswrol, cszchem, cmtx, tac, cg, omega, zpos,  &
                      shj, shtj, rjvtab2, vppi, lon, il1, il2, ilg, ilev, &
                      lev, ilevcs, ilevcf, ilevc, nintsw, jpntjv, jpnjt2, &
                      jpntpl, jpntsza, jpntoz, jpnalb)

  ! ---------------------------------------------------------------------------
  ! Purpose:
  ! Calculate a correction to the clear-sky photolysis rates to account for
  ! the effects of clouds. Based on approach of Chang et al. (1987).
  !
  ! Modified to include:
  ! 1- linear variation of in-cloud correction between cloud base and cloud top
  ! 2- height-varying correction above cloud
  !
  ! NB: this subroutine is as yet (August 2021) only aspirational. The call
  !     from chem3.F90 is blocked. "A work in progress", sez Dave.
  ! ---------------------------------------------------------------------------

  implicit none

  integer, intent(in) :: il1,il2, ilev,ilevc,ilevcf,ilevcs, ilg, jpnalb, lon
  integer, intent(in) :: jpnjt2, jpntjv, jpntoz, jpntpl, jpntsza, lev, nintsw

  real, intent(in) :: vppi
  real, dimension(ilg), intent(in) :: alswrol, cszchem
  real, dimension(ilg,ilev), intent(in) :: shj, zpos
  real, dimension(ilg, lev), intent(in) :: shtj
  real, dimension(ilg,lev+1,lev+1), intent(in) :: cmtx
  real, dimension(ilg,nintsw, lev), intent(in) :: cg, omega, tac
  real, dimension(jpnjt2,jpntpl,jpntsza,jpntoz,jpnalb), intent(in) :: rjvtab2

  real, dimension(jpntjv,lon,ilevc), intent(inout) :: ajv

  ! Locally defined work arrays
  integer, dimension(ilg) :: ibot, isun, itop

  real, dimension(ilg) :: sec, tauclw, taucum
  real, dimension(ilg,  lev) :: taulst, tauold
  real, dimension(ilg,lev+1) :: c1i
  real, dimension(ilg,lev+1,lev+1) :: cmtxg

  ! Number of photolysis rates for which a cloud correction is applied
  integer, parameter :: ncorr = 22

  ! Position in the J-value array (not the look-up tables, the array holding the
  ! interpolated values) for those reactions that require a cloud correction.
  ! This is all the reactions in the 'visible' look-up table.
  integer, save :: jindx(ncorr)
  data jindx /  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12,   &
               13, 14, 15, 16, 17, 19, 22, 23, 30, 34, 42 /

  ! Reaction-specific alpha parameter to tune the cloud correction for the 
  ! different photolysis reactions. In general, alpha < 1.0 for reactions 
  ! driven in the UV and alpha > 1.0 for reactions largely from light further 
  ! out into the visible.
  real, save :: alpha(ncorr)
  data alpha / 0.85, 1.15, 0.90, 1.00, 1.20, 1.20, 0.90, 0.90,  &
               0.90, 1.00, 0.95, 0.95, 1.00, 0.95, 1.00, 1.10,  &
               1.00, 0.90, 0.90, 0.90, 1.00, 0.85 /

  ! Reaction specific maximum solar zenith angle
  real, save :: szamax(ncorr)
  data szamax / 60.0, 75.0, 65.0, 70.0, 75.0, 75.0, 65.0, 65.0,  &
                65.0, 65.0, 65.0, 65.0, 65.0, 65.0, 65.0, 65.0,  &
                70.0, 60.0, 60.0, 60.0, 65.0, 60.0 /

  ! Local work arrays
  integer :: i, ipt, is, itc, j, jno, jyes, k, km1, kp1, kpct,kplc, lengath, n

  real :: alb, cneb, corr, crat, cut, epsi, facor, qfak, sza, szab, taux, zfac
  real, dimension(ncorr) :: alph2, alph3

  real, dimension(ncorr), save ::  acfac, bcfac, crat0, tcfac
!$OMP THREADPRIVATE (bcfac, tcfac, acfac, crat0)

  real, dimension(100), save :: jwork
!$OMP THREADPRIVATE (jwork)

  ! ---------------------------------------------------------------------------
  ! Threshold for fractional cloudiness in a single layer
  cut = 0.001

  ! Position of 1.0 standard ozone column in the J-table
  itc = 4

  ! Modified alpha coefficients used in the correction
  do i = 1, ncorr
    alph2(i) = alpha(i)
    if (alpha(i) > 1.0) alph2(i) = 0.5*(1.0 + alpha(i))
    alph3(i) = min(alpha(i), 1.0)
  enddo

  ! Determine which columns contain some cloud and are in daylight
  do i = il1, il2
    ibot(i) = 0
  enddo

  do k = 2, lev
    kp1 = k + 1
    do i = il1, il2
      if (cmtx(i,k,kp1) > cut) ibot(i) = 1
    enddo
  enddo

  jyes = 0
  jno  = il2 - il1 + 2
  do i = il1, il2
    if (ibot(i) == 1 .and. cszchem(i) > 0.02) then
      jyes = jyes + 1
      isun(jyes) = i
    else
      jno = jno - 1
      isun(jno) = i
    endif
  enddo
  lengath = jyes

  ! Only CMTX and the solar zenith angle are gathered as the other arrays 
  ! are only referenced once or twice per pass
  do k = 1, lev+1
    do j = 1, lev+1
      do i = 1, lengath
        cmtxg(i,j,k) = cmtx(isun(i),j,k)
      enddo
    enddo
  enddo

  ! Modified solar zenith angle as used in SHORTW8
  do i = 1, lengath
    sec(i) = 35.0 / sqrt( 1224.0*cszchem(isun(i))*cszchem(isun(i)) + 1.0 )
  enddo

  ! Perform a correction to the random overlap cloud; the same calculation as 
  ! is performed in SWCLDF2, called from SHORTW8.
  ! Note that here all arrays run from the top(k=1) to bottom (k=ilev)
  !
  ! Initialize  arrays
  do k = 1, lev
    do i = 1, lengath
      taulst(i,k) = 0.0
    enddo
  enddo

  do i = 1, lengath
    c1i(i,1)  = 0.0
    taucum(i) = 0.0
    tauclw(i) = 0.0
  enddo

  do k = 1, lev
    kp1 = k + 1
    do i = 1, lengath
      tauold(i,k) = cmtxg(i,k,kp1)
    enddo
  enddo

  do k = 1, lev
    kp1 = k + 1
    do i = 1, lengath
      if (cmtxg(i,k,kp1) <= cut) then
        taulst(i,k) = 0.0
        tauold(i,k) = 0.0
      else
        if (k == 1) then
          taulst(i,k) = -log(1.0 - cmtxg(i,k,kp1) + cut)
        else
          km1 = k - 1
          tauold(i,k) = max(tauold(i,k), tauold(i,km1))
          taulst(i,k) = taulst(i,km1) - log(1.0 - cmtxg(i,k,kp1) + cut)
        endif
      endif
    enddo
  enddo

  do k = lev-1, 1, -1
    kp1 = k + 1
    do i = 1, lengath
      if (cmtxg(i,k,kp1) > cut) then
        taulst(i,k) = max(taulst(i,k), taulst(i,kp1))
        tauold(i,k) = max(tauold(i,k), tauold(i,kp1))
      endif
    enddo
  enddo

  do k = 1, lev
    kp1 = k + 1
    do i = 1, lengath
      if (cmtxg(i,k,kp1) > cut) then
        epsi = -log(1.0 - tauold(i,k) + cut) / (taulst(i,k) + cut)
        cneb = 1.0 - (1.0 - cmtxg(i,k,kp1))**epsi
      else
        cneb = 0.0
      endif
      taux = tac(isun(i),1,k)
      taucum(i) = taucum(i) + taux
      facor = 1.0 - omega(isun(i),1,k)*cg(isun(i),1,k)*cg(isun(i),1,k)
      corr  = 1.0 - exp(-facor*taucum(i)*sec(i))
      c1i(i,kp1) = cmtxg(i,1,kp1)*corr
      tauclw(i) = tauclw(i) + taux*cneb*corr
    enddo
  enddo

  do i = 1, lengath
    if (c1i(i,lev+1) > 0.0) then
      tauclw(i) = tauclw(i) / c1i(i,lev+1)
    else
      tauclw(i) = 0.0
    endif
  enddo

  ! Find the top and bottom of the cloudy layer 
  do i = 1, lengath
    itop(i) = lev
    ibot(i) = 2
  enddo

  do k = 2, lev
    kp1 = k + 1
    do i = 1, lengath
      if (cmtxg(i,k,kp1) > cut .and. k < itop(i)) itop(i) = k
    enddo
  enddo

  do k = lev, 2, -1
    kp1 = k + 1
    do i = 1, lengath
      if (cmtxg(i,k,kp1) > cut .and. k > ibot(i)) ibot(i) = k
    enddo
  enddo

  ! Modify itop and ibot to account for fact CMTX runs from 2,lev
  do i = 1, lengath
    itop(i) = itop(i) - 1
    ibot(i) = ibot(i) - 1
  enddo

  ! Calculate the cloud transmission
  do i = 1, lengath
    taucum(i) = (5.0 - exp(-0.2*tauclw(i))) / (4.0 + 3.0*0.14*tauclw(i))
  enddo

  ! Correct the clear-sky photolysis rates for clouds
  ! Note that clear-sky rates are assumed for clouds with an optical depth of 
  ! less than 5.0. Corrected J-values are an average of the clear-sky and
  ! cloud-corrected rates weighted by cloudy sky fraction.
  ! J  = (fc*(Cr-1) + 1)Jo
  ! Cr = correction factor
  ! fc = cloud fraction
  ! Jo = clear-sky photolysis rate

  qfak = log(10.0)
  do i = 1, lengath
    if (tauclw(i) >= 5.0) then

      ipt = isun(i)
      sza = acos(cszchem(ipt)) * 180.0 / vppi
      alb = min(alswrol(ipt), 0.80)

      do k = ilevcs, ilevcf
        jwork(k) = ajv(2,ipt,k)
      enddo

      ! Calculate the below-cloud, top-of-cloud and above-cloud correction 
      ! factors for each reaction
      do n = 1, ncorr

        szab = min(sza, szamax(n)) * vppi / 180.0
        bcfac(n) = 0.65*(1.0 + alpha(n))*(taucum(i)+0.05)*cos(alph2(n)*szab) &
                 + 0.2 *(1.0 - taucum(i))*alb/(1.6/alpha(n) - alb)
        tcfac(n) = 1.0 + (1.8*alpha(n)*(0.85 - taucum(i))*cos(1.5*szab)      &
                 + 0.2*alpha(n)*taucum(i))*(1.1 - alb)
        acfac(n) = alpha(n) * (0.15 + (0.85 - taucum(i)) * cos(szab))*1.33   &
                 * (0.85 - alph3(n)*alb)
      enddo

      ! Apply below-cloud correction
      do k = ibot(i)+1, ilevcf
        kp1 = k - ilevcs + 1
        do n = 1, ncorr
          ajv(jindx(n),ipt,kp1) = ajv(jindx(n),ipt,kp1)  &
                                * (c1i(i,lev+1)*(bcfac(n)-1.0) + 1.0)
        enddo
      enddo

      ! Apply in-cloud correction, linearly varying over the depth of the cloud
      ! from the below-cloud factor to the top-of-cloud factor
      do k = itop(i), ibot(i)
        kp1 = k - ilevcs + 1
        zfac = (shj(ipt,k) - shtj(ipt,itop(i)))/(shtj(ipt,ibot(i)+1)  &
             - shtj(ipt,itop(i)))
        do n = 1, ncorr
          ajv(jindx(n),ipt,kp1) = ajv(jindx(n),ipt,kp1)*(c1i(i,lev+1) &
                                * (zfac*bcfac(n)                      &
                                + (1.0 - zfac)*tcfac(n) - 1.0) + 1.0)
        enddo
      enddo

      ! Apply above-cloud correction
      ! Above-cloud enhancement must be attenuated as the distance above
      ! cloud-top increases. Attenuation follows the change in the photolysis 
      ! rates in the look-up table to a change in surface albedo.
      kpct = ifix(zpos(ipt,itop(i)))
      zfac = zpos(ipt,itop(i)) - float(kpct)
      is   = ifix((sza+5.0)/10.0) + 1

      do n = 1, ncorr
        crat0(n) = exp( -qfak*((1.0 - zfac)*rjvtab2(n,kpct,is,itc,jpnalb)  &
                 + zfac*rjvtab2(n,kpct+1,is,itc,jpnalb)) )  &
                 / exp( -qfak*((1.0 - zfac)*rjvtab2(n,kpct,is,itc,1)       &
                 + zfac*rjvtab2(n,kpct+1,is,itc,1)) ) - 1.0
      enddo

      do k=1,itop(i)-1
        kp1 = k - ilevcs + 1
        kplc = ifix(zpos(ipt,k))

        do n = 1, ncorr
          crat = exp( -qfak*((1.0 - zfac)*rjvtab2(n,kplc,is,itc,jpnalb) &
               + zfac*rjvtab2(n,kplc+1,is,itc,jpnalb)) )                &
               / exp( -qfak*((1.0 - zfac)*rjvtab2(n,kplc,is,itc,1)      &
               + zfac*rjvtab2(n,kplc+1,is,itc,1)) ) - 1.0
          ajv(jindx(n),ipt,kp1) = ajv(jindx(n),ipt,kp1)    &
                                * (c1i(i,lev+1)*acfac(n)*crat/crat0(n) + 1.0)
        enddo
      enddo

      do k = ilevcs, ilevcf
        jwork(k) = ajv(2,ipt,k) / jwork(k)
      enddo

      do k = ilevcs, ilevcf
        if (jwork(k) < 1.0e-3) then
          write(6,*)"cldcorr: large corrections",i,lengath,ipt,k,ibot(i),itop(i)
          write(6,*) "cldcorr: tauc, sza, J", tauclw(i), sza, ajv(2,ipt,k)
          write(6,*) "cldcorr: cfac", jwork(k)
          write(6,'(1p6e12.4)') (acfac(n),n=1,ncorr)
          write(6,'(1p6e12.4)') (tcfac(n),n=1,ncorr)
          write(6,'(1p6e12.4)') (bcfac(n),n=1,ncorr)
        endif
      enddo

    endif
  enddo
  !
  end subroutine cldcorr

! -----------------------------------------------------------------------------

end module chem_photo_mod
