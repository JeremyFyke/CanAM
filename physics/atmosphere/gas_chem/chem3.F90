#include "cppdef_config.h"

!>\file
!>\brief Purpose: Main driver for gas-phase chemistry
!!
!! @author David Plummer

  subroutine chem3 (xrow, qrow, heatch, chltrow, chlsrow, chdgrow, csadrow,  &
                    wflxrow, emisln, acemphs, sfemrow, vddprow, vdsfrow,     &
                    sfsaphs, clifrow, csalrol, ssadphs, pressg,              &
                    shj, shtj, throw, tfrow, cszchem, rjvtab1, rjvtab2,      &
                    qo3c, qpref, qzenang, qo3srat, qralb, jpidx1, jpidx2,    &
                    dtadv, savetr, iday, kount, il1, il2, ilg, ilev, lev,    &
                    msg, ntrac, nbs, linto3, lpphc)

  ! NB: Called by physici.F90. Main point of entry for gas-phase chemistry.
  !     Calls photolysis2.f, jayno.f, mamchmf2.f, chemheat.f.
  ! ---------------------------------------------------------------------------

  use chem_photo_mod, only : photolysis2, jayno, cldcorr
  use chemistry_mod, only : chemheat
  use psizes_19, only : jpnjt1, jpnjt2, jpntjv, jpntpl, jpntsza, jpntoz, &
                        jpnalb, nsfcem, nvdep, nchdg, nwflx, nsgchem, jpnrks, &
                        indgchem

  implicit none

  integer*4 mynode
  common /mpinfo/ mynode

  integer, intent(in) :: iday, kount, il1, il2, ilg, ilev, lev, ntrac, msg, nbs
  integer (kind=8), dimension(jpnjt1), intent(in) :: jpidx1
  integer (kind=8), dimension(jpnjt2), intent(in) :: jpidx2

  logical, intent(in) :: linto3, lpphc

  real, intent(in) :: dtadv, savetr
  real, dimension(ilg), intent(in) :: cszchem, pressg, vdsfrow
  real (kind=8), dimension(jpntpl), intent(in) :: qo3c, qpref
  real (kind=8), dimension(jpntsza),intent(in) :: qzenang
  real (kind=8), dimension(jpntoz), intent(in) :: qo3srat
  real (kind=8), dimension(jpnalb), intent(in) :: qralb

  real, dimension(ilg,ilev), intent(in) :: acemphs, clifrow, emisln, sfsaphs
  real, dimension(ilg,ilev), intent(in) :: shj, ssadphs
  real, dimension(ilg, lev), intent(in) :: shtj, throw, tfrow
  real, dimension(ilg,nsfcem), intent(in) :: sfemrow
  real, dimension(ilg,nvdep) , intent(in) :: vddprow
  real, dimension(ilg,nbs)   , intent(in) :: csalrol
  real (kind=8), dimension(jpnjt1,jpntpl,jpntsza,jpntoz), intent(in) :: rjvtab1
  real (kind=8), dimension(jpnjt2,jpntpl,jpntsza,jpntoz,jpnalb),     &
                                                          intent(in) :: rjvtab2

  real, dimension(ilg,lev), intent(inout) :: qrow
  real, dimension(ilg,ntrac), intent(inout) :: chltrow, chlsrow
  real, dimension(ilg,nwflx), intent(inout) :: wflxrow
  real, dimension(ilg,lev, ntrac), intent(inout) :: xrow
  real, dimension(ilg,ilev,nchdg), intent(inout) :: chdgrow

  real, dimension(ilg,ilev), intent(out) :: heatch
  real, dimension(ilg,ilev,2), intent(out) :: csadrow

  ! Locally defined workspace
  real, dimension(ilg) :: asza, delzi
  real, dimension(ilg,ilev) :: apm, airrow, delm, ozcrow
  real, dimension(ilg,ilev) :: nocrow, zpos, oxlfr
  real, dimension(jpntjv,ilg,ilev) :: ajv
  real, dimension(jpnrks,ilg,ilev) :: ark
  integer, dimension(ilg) :: indxtrp, indxlst

  integer :: i, k, n, idx, intwv, kst1, kst2
  real :: prx1, prx2, qconst, rdelt, pre90em, sf6bc

  real :: ww, tw, a, asq, grav, rgas, rgocp, rgoasq, cpres, rgasv, cpresv
  common /params/ ww, tw, a, asq, grav, rgas,  rgocp,  &
                  rgoasq, cpres, rgasv, cpresv

  ! Constants related to the ideal gas law:
  real, parameter :: vpavno=6.0221409E+26 !< Avogadros Number [KMOL-1]
  real, parameter :: vpugc=8.31446E+03    !< Universal gas constant [JK-1KMOL-1]
  real, parameter :: vpmma=28.97          !< Molecular mass of dry air
  real, parameter :: vpbltz=vpugc/vpavno  !< Boltzmann's constant [JK-1 MOL-1]
  real, parameter :: vppi=3.1415926535898 !< pi [radians]
  real, parameter :: vplosch=2.69E+19     !< Loschmidt number [molec cm-3]
  real, parameter :: vpcv=18.0/28.964     !< ratio of molecular weight of water to dry air

  integer, parameter :: jpiter=99         !< maximum number of iterations in the chemistry solver

  ! Type declarations for the default tracer index numbers
  integer :: ilwc, iiwc, ibco, ibcy, ioco, iocy, issa, issc
  integer :: idua, iduc, idms, iso2, iso4, ihpo, ih2o, ico2
  ! Additional tracer index numbers required by gas-phase chemistry
  integer :: itox, itnx, itc9, itbx, itn5, ithx, itn7, itt5, ithb
  integer :: itmm, itco, itha, itmh, ithd, itc7, itc4, itf1, itf2
  integer :: itf3, itf4, itf5, itf6, itcb, itbf, itdb, itny, itcy
  integer :: itcz, itbz, itta, ittb, itx1, itx2, itx3, ito1, itoo
  integer :: ito3, itn1, itn2, itn3, itn4, itc1, itc6, itc3, itbc
  integer :: itc5, itbr, itbo, itob, itbn, itt6, ith0, ithh, itoc
  integer :: ith1, ith2, itm2, itc2, itbga1, itshno, itsh2o

  ! Common block itrind holds all those index numbers, until the day it
  ! will be rendered obsolete by a module (under construction).
#if (defined(pla) && defined(pam))
  common /itrind/ ilwc, iiwc, idms, iso2, ihpo, ih2o
  common /itrind/ iso4, ibco, ibcy, ioco, iocy, issa, issc, idua, iduc
  common /itrind/ ia01, ia02, ia03, ia04, ia05
  common /itrind/ ia06, ia07, ia08, ia09, ia10
  common /itrind/ ia11, ia12, ia13, ia14, ia15
  common /itrind/ ia16, ia17, ia18, ia19, ia20
  common /itrind/ ia21, ia22, ia23, ia24, ia25
  common /itrind/ ia26, ia27, ia28, ia29, ia30
  common /itrind/ ia31, ia32, ia33, ia34, ia35
  common /itrind/ ia36, ia37, ia38, ia39, ia40
  common /itrind/ ia41, ia42, ia43, ia44, ia45
  common /itrind/ ia46, ia47, ia48, ia49, ia50
  common /itrind/ igs6, igsp, ico2
#elif defined (gaschem)
  common /itrind/ ilwc, iiwc, ibco, ibcy, ioco, iocy, issa, issc
  common /itrind/ idua, iduc, idms, iso2, iso4, ihpo, ih2o, ico2
  common /itrind/ itox, itnx, itc9, itbx, itn5, ithx, itn7, itt5, ithb, itmm, &
                  itco, itha, itmh, ithd, itc7, itc4, itf1, itf2, itf3, itf4, &
                  itf5, itf6, itcb, itbf, itdb, itny, itcy, itcz, itbz, itta, &
                  ittb, itx1, itx2, itx3, ito1, itoo, ito3, itn1, itn2, itn3, &
                  itn4, itc1, itc6, itoc, itc3, itc5, itbr, itbo, itob, itbc, &
      itbn, itt6, ith0, ithh, ith1, ith2, itm2, itc2, itbga1, itshno, itsh2o
#else
  common /itrind/ ilwc, iiwc, ibco, ibcy, ioco, iocy, issa, issc
  common /itrind/ idua, iduc, idms, iso2, iso4, ihpo, ih2o, ico2
#endif

! -----------------------------------------------------------------------------

  ! Reality check...
  if (mynode == 0 .and. kount == 0) then
    write(6,*) "chem3.F90: total tracers:", ntrac
    write(6,*) "   no. chemistry tracers:", nsgchem
  endif

! Nice idea, but it has to be done at initialization, or better yet, on the new
! module, once that's up and merged in. Right now I've got it on psizes_19. 
  ! Set up an array of chemistry tracer indices.
!  if (kount == 0) then
!    allocate (indgchem(nsgchem))
!    do i = n_dflt_tr+1, ntrac
!      n = i - n_dflt_tr
!      indgchem(n) = i
!    enddo
!  endif

  ! Add new parameter to determine interactive water option
  if (linto3) then
    intwv = 1
  else
    intwv = 0
  endif

  ! Convert water vapour from specific humidity to VMR
  do k = 2, lev
    do i = il1, il2
      xrow(i,k,itt6) = (qrow(i,k) / (1.0 - qrow(i,k)))/vpcv
    enddo
  enddo

  ! Calculate pressure (Pa) at mid-layers 
  do k = 1, ilev
    do i = il1, il2
      apm(i,k) = shj(i,k) * pressg(i)
    enddo
  enddo
  !          !- - - - - - - - PM(2)
  !          !....(ETC).......
  !          !----------------PI(JPLEV)
  !          !- - - - - - - - PM(JPLEV) ,Z(JPLEV)
  !          !________________PRESSG
  !          !////////////////
  !
  ! Calculate the number density (molecules / cm^3)
  do k = 1, ilev
    do i = il1, il2
      airrow(i,k) = apm(i,k) * 1.e-06 / (vpbltz*throw(i,k+1))
    enddo
  enddo

  ! CALCULATE THE LAYER INDEX OF THE TROPOPAUSE
  !
  ! Using DELM as a workspace, calculate the temperature lapse rate dT/dZ 
  ! in units of k/km.
  prx1 = -0.001*vpugc/(vpmma*grav)
  do k = 2, ilev
    do i = il1, il2
      delm(i,k) = (throw(i,k+1) - throw(i,k)) / ( prx1*0.5*(throw(i,k+1) &
                + throw(i,k))*log(shj(i,k)/shj(i,k-1)) )
    enddo
  enddo

  kst1 = 0
  kst2 = 0
  do k = ilev, 1, -1
    if (shj(1,k) > 0.7)  kst1 = k
    if (shj(1,k) > 0.01) kst2 = k
  enddo

  ! Find the current thermal tropopause using the WMO definition
  do i = il1, il2
    indxtrp(i) = kst2
  enddo

  do i = il1, il2
    do k = kst1, kst2, -1
      if (delm(i,k) >= -2.0 .and. 0.5*(delm(i,k-1) + delm(i,k-2)) >= -2.0 &
                            .and. indxtrp(i) == 1) indxtrp(i)=k
    enddo
  enddo

  ! Set index for first model level below 100 hPa
  do i = il1, il2
    indxlst(i) = 1
  enddo

  do i = il1, il2
    do k = kst2, ilev
      if (apm(i,k) > 1.0e+04 .and. indxlst(i) == 1) indxlst(i)=k
    enddo
  enddo

  ! For the chemistry routines, calculate the thickness of each model layer
  ! in molecules/cm^2.
  prx1 = 1.0e-4 * vpavno / (grav*vpmma)
  do k = 1, ilev
    do i = il1, il2
      delm(i,k) = prx1*(shtj(i,k+1) - shtj(i,k))*pressg(i)
    enddo
  enddo

  ! For dry deposition, calculate the inverse of the geometric thickness of 
  ! the bottom layer (in units of m-1)
  prx1 = rgas / grav
  do i = il1, il2
    delzi(i) = 1.0 / ( prx1*throw(i,ilev+1)*log(1.0/shtj(i,ilev)) )
  enddo

  ! Get solar zenith angle from cosine array (units=degrees)
  do i = il1, il2
    asza(i) = acos(cszchem(i)) * 180.0 / vppi
  enddo
  !
  ! COLUMN OZONE CALCULATION FOR J-VALUE CALCULATION.
  !
  ! Column-integrated in units of molecules/cm^2
  qconst = vpavno * 1.0e-4 / (grav*vpmma)

  do i = il1, il2
    ozcrow(i,1) = xrow(i,2,ITO3) * qconst * pressg(i) * shj(i,1)
  enddo
  do k = 2, ilev
    do i = il1, il2
      ozcrow(i,k) = ozcrow(i,k-1) + 0.5*(xrow(i,k,ito3)  &
                  + xrow(i,k+1,ito3))*qconst*pressg(i) * (shj(i,k)-shj(i,k-1))
    enddo
  enddo

  ! Calculate NO column at each point for use in J(NO) calculation
  ! (calculated in units of molecules/cm^2)
  do i = il1, il2
    nocrow(i,1) = xrow(i,2,itn1) * qconst * pressg(i) * shj(i,1)
  enddo

  do k = 2, ilev
    do i = il1, il2
      nocrow(i,k) = nocrow(i,k-1) + 0.5*(xrow(i,k,itn1)   &
                  + xrow(i,k+1,itn1)) * qconst*pressg(i) * (shj(i,k)-shj(i,k-1))
    enddo
  enddo
  !
  !  CONVERT SPECIES VOLUME MIXING RATIO TO MOLECULES /CM**3:
  !
  do n = 1, nsgchem
    idx = indgchem(n)
    if (idx /= itbga1 .and. idx /= itsh2o .and. idx /= itshno   &
          .and. idx /= itx1 .and. idx /= itx2 .and. idx /= itx3) then

      do k = 1, ilev
        do i = il1, il2
          xrow(i,k+1,idx) = xrow(i,k+1,idx) * airrow(i,k)
        enddo
      enddo
    endif
  enddo
  !
  ! J-VALUE CALCULATION
  !
  ! Clear-sky rates interpolated from the look-up table
  call photolysis2 (ajv, zpos, apm, asza, ozcrow, csalrol, rjvtab1,    &
                    rjvtab2, qo3c, qpref, qzenang, qo3srat, qralb,     &
                    jpidx1, jpidx2, il1, il2, ilg, ilev, nbs, jpntjv,  &
                    jpnjt1, jpnjt2, jpntpl, jpntsza, jpntoz, jpnalb)

  ! In-line calculation of J(NO) (D.Plummer, fall 2004)
  call jayno (ajv, apm, airrow, cszchem, ozcrow, nocrow, qconst,  &
              jpntjv, il1, il2, ilg, ilev)

  ! Save clear-sky photolysis rates for diagnostics, targetting O3 -> (O1D) 
  ! and NO2 -> NO + O
  do k = 1, ilev
    do i = il1, il2
      chdgrow(i,k,5) = chdgrow(i,k,5) + savetr*ajv(2,i,k)
      chdgrow(i,k,6) = chdgrow(i,k,6) + savetr*ajv(5,i,k)
    enddo
  enddo

  ! Correction of clear-sky rates for clouds  BW: a work in progress sez Dave
  ! call cldcorr(ajv, csalrol, cszchem, cmtx, tac, cg, omega, zpos,  &
  !              shj, shtj, rjvtab2, vppi, lon, il1, il2, ilg, ilev, &
  !              lev, ilevcs, ilevcf, ilevc, nintsw, jpntjv, jpnjt2, &
  !              jpntpl, jpntsza, jpntoz, jpnalb)

  ! Save photolysis rates after cloud correction for diagnostics,
  ! targetting O3 -> (O1D) and NO2 -> NO + O
  do k = 1, ilev
    do i = il1, il2
      chdgrow(i,k,7) = chdgrow(i,k,7) + savetr*ajv(2,i,k)
      chdgrow(i,k,8) = chdgrow(i,k,8) + savetr*ajv(5,i,k)
    enddo
  enddo

  ! Pass the chemical tracers to subroutine mamchmf2 in the correct order.
  ! Note that the order of tracers is important in the call to mamchmf2!

  call mamchmf2 (ajv, ark, chltrow, chlsrow, chdgrow, csadrow, wflxrow,    &
                 emisln, acemphs, sfemrow, vddprow, vdsfrow, sfsaphs,      &
                 ssadphs, throw(1,2), airrow, delm, delzi, oxlfr, indxtrp, &
                 indxlst, dtadv, savetr, kount, il1, il2, ilg, ilev,       &
                 ntrac, jpntjv, msg, jpnrks, nsfcem, nvdep, nchdg,         &
                 nwflx, vpugc, vpbltz, vppi, lpphc,                        &
          xrow(1,2,itox),xrow(1,2,itnx),  xrow(1,2,itc9),  xrow(1,2,itbx), &
          xrow(1,2,itn5),xrow(1,2,ithx),  xrow(1,2,itn7),  xrow(1,2,itt5), &
          xrow(1,2,ithb),xrow(1,2,itmm),  xrow(1,2,itco),  xrow(1,2,itha), &
          xrow(1,2,itmh),xrow(1,2,ithd),  xrow(1,2,itc7),  xrow(1,2,itc4), &
          xrow(1,2,itf1),xrow(1,2,itf2),  xrow(1,2,itf3),  xrow(1,2,itf4), &
          xrow(1,2,itf5),xrow(1,2,itf6),  xrow(1,2,itcb),  xrow(1,2,itbf), &
          xrow(1,2,itdb),xrow(1,2,ito1),  xrow(1,2,itoo),  xrow(1,2,ito3), &
          xrow(1,2,itn1),xrow(1,2,itn2),  xrow(1,2,itn3),  xrow(1,2,itn4), &
          xrow(1,2,itc1),xrow(1,2,itc6),  xrow(1,2,itoc),  xrow(1,2,itc3), &
          xrow(1,2,itc5),xrow(1,2,itbr),  xrow(1,2,itbo),  xrow(1,2,itob), &
          xrow(1,2,itbc),xrow(1,2,itbn),  xrow(1,2,itt6),  xrow(1,2,ith0), &
          xrow(1,2,ithh),xrow(1,2,ith1),  xrow(1,2,ith2),  xrow(1,2,itm2), &
          xrow(1,2,itc2),xrow(1,2,itbga1),xrow(1,2,itshno),xrow(1,2,itsh2o))

  ! Chemical heating is calculated to correct the solar heating. If there is no
  ! chemical heating, use chemical potential (see switch CHHSWTCH in RADNEW6).
  call chemheat (heatch, xrow(1,2,itoo), xrow(1,2,ito3),   &
                 xrow(1,2,ith0), xrow(1,2,ith1), xrow(1,2,ith2), &
                 airrow, ark, il1, il2, ilg, ilev, jpnrks)

  ! Convert species molecules/cm^3 to volume mixing ratio
  do n = 1, nsgchem
    idx = indgchem(n)
    if (idx /= itbga1 .and. idx /= itsh2o .and. idx /= itshno   &
           .and. idx /= itx1 .and. idx /= itx2 .and. idx /= itx3)   then

      do k = 1, ilev
        do i = il1, il2
          xrow(i,k+1,idx) = xrow(i,k+1,idx) / airrow(i,k)
        enddo
      enddo
    endif
  enddo

  ! Diagnostic tracers
  !
  ! Stratospheric Ox: set to Ox in the stratosphere; decays as Ox and 
  ! deposits as ozone in the troposphere
  do i = il1, il2
    do k = 2, indxtrp(i)
      xrow(i,k,itx1) = xrow(i,k,itox)
    enddo
  enddo

  ! Half-step of dry deposition
   do i = il1, il2 
     xrow(i,lev,itx1) = xrow(i,lev,itx1)*exp(-1.0*rdelt*vddprow(i,1)*delzi(i))
   enddo

  ! Full step of chemistry in the troposphere
  do i = il1, il2
    do k = indxtrp(i), ilev
      xrow(i,k+1,itx1) = xrow(i,k+1,itx1) * exp(-2.0*rdelt*oxlfr(i,k))
    enddo
  enddo

  ! Half-step of dry deposition
  do i = il1, il2 
    xrow(i,lev,itx1) = xrow(i,lev,itx1) * exp(-1.0*rdelt*vddprow(i,1)*delzi(i))
  enddo
  !
  ! The E90 tracer
  !
  ! This follows the UCI specification of aiming for a 100 ppb average
  ! concentration, assuming the same molecular weight as dry air. 
  ! The calculation uses the GCM average surface pressure of 98480.197 Pa, a 
  ! global average 100 ppb mixing ratio and a 90-day lifetime.
  ! A global average emission of 2077.56 Tg/year is required to maintain the 
  ! steady-state burden. This is equal to a flux of 2.6847e+11 molecules/cm^2/s
  pre90em = 2.68470243e+11

  ! Half-step of emissions into the bottom two layers
  prx1 = 0.5 * pre90em * rdelt
  do k = lev-1, lev
    do i = il1, il2
      xrow(i,k,itx2) = xrow(i,k,itx2) + prx1/delm(i,k-1)
    enddo
  enddo

  ! Full step of chemistry
  prx2 = exp( -2.0*rdelt/(90.0*86400.0) )
  do k = 2, lev
    do i = il1, il2
      if(xrow(i,k,itx2) > 1.0e-16) xrow(i,k,itx2) = prx2*xrow(i,k,itx2)
    enddo
  enddo

  ! Half-step of emissions into the bottom two layers
  prx1 = 0.5 * pre90em * rdelt
  do k = lev-1, lev
    do i = il1, il2
      xrow(i,k,itx2) = xrow(i,k,itx2) + prx1/delm(i,k-1)
    enddo
  enddo

  ! Modified age of air tracer: now using inert SF6-like tracer with a 
  ! linearly increasing concentration at the surface. 
  sf6bc = 2.0e-12 + 2.0e-12*float(kount)*rdelt/(365.0*86400.0)
  do k = lev-6, lev
    do i = il1, il2
      xrow(i,k,itx3) = sf6bc
    enddo
  enddo

  ! Return updated chemical water to model water
  if (intwv == 1) then
    do k = 2, lev
      do i = il1, il2
        qrow(i,k) = vpcv * xrow(i,k,itt6) / (1.0 + vpcv*xrow(i,k,itt6))
      enddo
    enddo
  endif

  return
  end subroutine chem3
