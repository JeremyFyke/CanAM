#include "cppdef_config.h"
!! --- NEW: #define gaschem
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine trinfo10(sref,spow,itrvar,itraflx,itrinit,qmin, &
                          ntracp,iaindt)
  !
  !     * Mar 05/2021 - B.Winter     Add support for chemistry tracers.
  !     * aug 10/2017 - m.lazare.    add support for lakes.
  !     * aug 07/2017 - m.lazare.    initial git version.
  !     * apr 03/2015 - m.lazare.    new version for gcm18:
  !     *                            - itco2 always part of namelist.
  !     *                            - add support for tiles with namelists.
  !     * jul 13/2013 - k.vonsalzen. previous version trinfo9 for gcm17:
  !     *                            - add support for pam (different
  !     *                              number of tracers).
  !     *                            - uses psizes_17 instead of psizes_16.
  !     * may 08/2012 - m.lazare.    previous version trinfo8 for gcm16:
  !     *                            - uses psizes_16 instead of psizes_15i.
  !     * apr 26/2010 - m.lazare.    previous version trinfo7 for gcm15i:
  !     *                            - add co2 to list of tracers.
  !     *                            - add support for itsrf=2 (surface
  !     *                              flux from coupler).
  !     *                            - add new namelist for molecular weights.
  !     *                            - uses new psizes_15i module.
  !     * feb 23/2009 - m.lazare.    previous version trinfo6 for gcm15h:
  !     *                            - removal of qctoff (no longer used).
  !     *                            - uses new psizes_15h instead of
  !     *                              previous psizes_15g.
  !     *                            - bugfix to specification of xmin,
  !     *                              qmin and tmin.
  !     * dec 19/2007 - m.lazare.    previous version trinfo5 for gcm15g:
  !     *                            - qctoff same large value regardless of
  !     *                              32/64 bit to avoid inaccuracy at 32
  !     *                              bits.
  !     *                            - calls new psizes_15g.
  !     * sep 12/2006 - m.lazare.    previous version trinfo4 for gcm15f:
  !     *                            modified to support 32-bit mode for
  !     *                            model driver:
  !     *                            - qctoff defined and passed out
  !     *                              instead of in gcm15f, so can use
  !     *                              same methodology as qmin,tmin.
  !     *                            - include definition of common block
  !     *                              containing "MACHINE" and use this
  !     *                              to increase value of power for
  !     *                              qmin,tmin,qctoff in case of 32-bit
  !     *                              mode.
  !     *                            - uses new psizes_15i module.
  !     * jun 13/2006 - m.lazare.    - "USES" psizes_15f instead of
  !     *                              psizes_15d.
  !     *                            - define qmin here instead of spwcon.
  !     * dec 15/2005 - m.lazare.    previous version trinfo3 for gcm15d/e:
  !     *                            "USES" psizes_15d instead of psizes_15b.
  !     * apr 06, 2004 - m.lazare.   previous version trinfo2 for gcm15c.
  !
  !     * tracer specification routine for gcm15i.
  !
  use psizes_19
  use phys_parm_defs, only: chem_flag

  implicit none

  integer :: i
  integer, intent(inout) :: iaindt
  integer :: iktric
  integer :: iktrwt
  integer :: iktulk
  integer :: ilaun
  integer :: iltgen
  integer :: intsize
  integer :: iosic
  integer :: iowat
  integer :: irlic
  integer :: irlwt

  ! Namelist variables for default tracer index numbers
  integer :: ilwc
  integer :: iiwc
  integer :: ibco
  integer :: ibcy
  integer :: ioco
  integer :: iocy
  integer :: issa
  integer :: issc
  integer :: idua
  integer :: iduc
  integer :: idms
  integer :: iso2
  integer :: iso4
  integer :: ihpo
  integer :: ih2o
  integer :: ico2
#if defined gaschem
  ! Additional tracer index values for gas-phase chemistry tracers
  integer :: itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb
  integer :: itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2
  integer :: itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy
  integer :: itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo
  integer :: ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3
  integer :: itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh
  integer :: ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#endif

  integer :: itdum
  integer, intent(inout) :: itraflx
  integer, intent(inout) :: itrinit
  integer, intent(in) :: itrvar
  integer :: iulak
  integer :: iwtsic
  integer :: iwtwat
  integer :: machine
  integer :: n
  integer :: nc4to8
  integer :: nlinfo_dum
  integer, intent(inout) :: ntracp
  real :: pinv
  real, intent(inout) :: qmin
  real, intent(inout) :: spow
  real, intent(inout) :: sref
  real :: tficxm
  real :: tmin
  real :: xmin
  real :: xp0
  real :: xpm
  real :: xpow
  real :: xpp
  real :: xref
  real :: xscl0
  real :: xsclm
  real :: xsrc0
  real :: xsrcm
  real :: xsrcrat
  real :: xsrcrm1

  integer*4 :: mynode !<
  common /mpinfo/ mynode
  !
  !     * must have arrays in namelists passed in/out through common blocks.
  !
  integer :: itrnam !<
  integer :: itradv !<
  integer :: itrphs !<
  integer :: itrsrf !<
  integer :: itric !<
  integer :: itrwet !<
  integer :: itrcch !<
  integer :: itrdry !<
  integer :: itrlvs !<
  integer :: itrlvf !<
  real :: contrac !<
  real :: mw !<
  common /ixcont/ itrnam (ntrac), itradv (ntrac), &
                 itrphs (ntrac), itrsrf (ntrac), &
                 itric  (ntrac), itrwet (ntrac), &
                 itrcch (ntrac), itrdry (ntrac), &
                 itrlvs (ntrac), itrlvf (ntrac), &
                 contrac(ntrac), mw     (ntrac)
  !
  !     * common block for tracer conservation (itrvar/="   Q")
  !
  common /constr/xsrcrat(ntrac),xsrcrm1(ntrac),xpp(ntrac), &
                xp0(ntrac),xpm(ntrac),tficxm(ntrac), &
                xref(ntrac),xpow(ntrac),xmin(ntrac), &
                tmin(ntrac),xsrc0(ntrac),xsrcm(ntrac), &
                xscl0(ntrac),xsclm(ntrac)

  character*4 :: chmnam(ntrac) !<
  character*4 :: ltilnam(ntld) !<
  character*4 :: ktilnam(ntlkd) !<
  character*4 :: wtilnam(ntwt) !<
  !
  !     * hybrid information for moisture.
  !
  namelist /ingen/sref,spow,ilaun
  common /non_oro/ilaun
#if (defined(pla) && defined(pam))
      character*4 :: chtmp
integer, dimension(ntrac) :: iaindt !<
#endif
  !
  !     * specification of extra namelist "NLINFOLIST".
  !     * this may be used to pass information from the submission job
  !     * into the model related to the physical parameterizations that
  !     * employ the tracer logic.
  !
  namelist /nlinfolist/nlinfo_dum
  !
  !     * Namelist for tracer index numbers.
  !     * Each physical package (including generic tracers) must be included.
  namelist /indlist/ &
#if (defined(pla) && defined(pam))
            itlwc,itiwc,itdms,itso2,ithpo,ith2o, &
            itso4,itbco,itbcy,itoco,itocy,itssa,itssc,itdua,itduc, &
            ita01,ita02,ita03,ita04,ita05, &
            ita06,ita07,ita08,ita09,ita10, &
            ita11,ita12,ita13,ita14,ita15, &
            ita16,ita17,ita18,ita19,ita20, &
            ita21,ita22,ita23,ita24,ita25, &
            ita26,ita27,ita28,ita29,ita30, &
            ita31,ita32,ita33,ita34,ita35, &
            ita36,ita37,ita38,ita39,ita40, &
            ita41,ita42,ita43,ita44,ita45, &
            ita46,ita47,ita48,ita49,ita50, &
            itgs6,itgsp,itco2 &
#elif defined (gaschem)
            itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc, &
            itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2, &
            itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb,    &
            itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2,    &
            itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy,    &
            itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo,    &
            ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3,    &
            itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh,    &
            ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o,        &
#else
            itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc, &
            itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2
#endif

  namelist /namlist/chmnam
  namelist /advlist/itradv
  namelist /phslist/itrphs
  namelist /srflist/itrsrf
  namelist /conlist/contrac
  namelist /reflist/xref
  namelist /powlist/xpow
  namelist /wetlist/itrwet
  namelist /cchlist/itrcch
  namelist /drylist/itrdry
  namelist /iclist/itric
  namelist /mwlist/mw
  !
  !     * common block to hold index of tracers.
  !
#if (defined(pla) && defined(pam))
      common /itrind/ ilwc,iiwc,idms,iso2,ihpo,ih2o,iso4,
      common /itrind/ ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      common /itrind/ ita01,ita02,ita03,ita04,ita05
      common /itrind/ ita06,ita07,ita08,ita09,ita10
      common /itrind/ ita11,ita12,ita13,ita14,ita15
      common /itrind/ ita16,ita17,ita18,ita19,ita20
      common /itrind/ ita21,ita22,ita23,ita24,ita25
      common /itrind/ ita26,ita27,ita28,ita29,ita30
      common /itrind/ ita31,ita32,ita33,ita34,ita35
      common /itrind/ ita36,ita37,ita38,ita39,ita40
      common /itrind/ ita41,ita42,ita43,ita44,ita45
      common /itrind/ ita46,ita47,ita48,ita49,ita50
      common /itrind/ itgs6,itgsp,ico2
#elif defined (gaschem)
      common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
      common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
      common /itrind/ itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb,itmm, &
                      itco,itha,itmh,ithd,itc7,itc4,itf1,itf2,itf3,itf4, &
                      itf5,itf6,itcb,itbf,itdb,itny,itcy,itcz,itbz,itta, &
                      ittb,itx1,itx2,itx3,ito1,itoo,ito3,itn1,itn2,itn3, &
                      itn4,itc1,itc6,itoc,itc3,itc5,itbr,itbo,itob,itbc, &
            itbn,itt6,ith0,ithh,ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#else
      common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
      common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
#endif

  !     * Namelist information for tiling:
  !     *    1) namelist for tile numbers
  !     *    2) namelist for tile names
  !     *    3) common block to hold indices of tiles

  namelist /iltlist/ iltgen
  namelist /namltilist/ ltilnam
  common /iltilind/ iltgen
  !
  namelist /iktlist/ iktulk,iktrwt,iktric
  namelist /namktilist/ ktilnam
  common /iktilind/ iktulk,iktrwt,iktric
  !
  namelist /iwtlist/ iwtwat,iwtsic
  namelist /namwtilist/wtilnam
  common /iwtilind/ iwtwat,iwtsic
  common /istind  / iulak, irlwt, irlic, iowat, iosic
  
  !    * Tile arrays in namelists passed in/out through common blocks.
  integer :: iltnam !<
  integer :: iktnam !<
  integer :: iwtnam !<
  common /iltile/ iltnam (ntld)
  common /iktile/ iktnam (ntlkd)
  common /iwtile/ iwtnam (ntwt)
  !
  !     * Common block to hold word size.
  common /machtyp/ machine,intsize

  !--------------------------------------------------------------------
     if (mynode == 0) then
        write(6,*) "MARKER trinfo10.F subroutine arguments"
        write(6,*) "no. tracers, total and advected:", ntrac, ntraca
        write(6,*) " "
      endif

  !   * Check to make sure CHMNAM is large enough.
      if (ntrac > 1000) then
        write(6,*) "CHMNAM dimension is smaller than NTRAC"
        call xit('trinfo',-1)
      endif

  !  * Set defaults.
  ilaun=0
  itdum=0

  do i=1,ntrac
    chmnam(i)="    "
    itrphs(i)=1
    itradv(i)=0
    itrsrf(i)=0
    contrac(i)=0.
    itrlvs(i)=1
    itrlvf(i)=ilev
    xref(i)=0.
    xpow(i)=1.0
    itrwet(i)=0
    itrcch(i)=0
    itrdry(i)=0
    itric(i)=0
    mw(i)=0
  end do
  
  ! Read namelists.
  rewind(5) ; read(5,ingen,     end=1001)
  rewind(5) ; read(5,nlinfolist,end=1002)
  rewind(5) ; read(5,indlist,   end=1003)
  rewind(5) ; read(5,namlist,   end=1004)
  rewind(5) ; read(5,advlist,   end=1005)
  rewind(5) ; read(5,phslist,   end=1006)
  rewind(5) ; read(5,srflist,   end=1007)
  rewind(5) ; read(5,conlist,   end=1008)
  rewind(5) ; read(5,reflist,   end=1009)
  rewind(5) ; read(5,powlist,   end=1010)
  rewind(5) ; read(5,wetlist,   end=1011)
  rewind(5) ; read(5,cchlist,   end=1012)
  rewind(5) ; read(5,drylist,   end=1013)
  rewind(5) ; read(5,iclist,    end=1014)
  rewind(5) ; read(5,mwlist,    end=1015)
  rewind(5)

  if (chem_flag) then
  !   When running with chemistry, set molecular weights for gas tracers.
  !   The MW values are used to convert between mass and volume mixing ratios.
  !   Aerosol quantities are generally given as mass mixing ratios, but this
  !   makes little sense for gas tracers. Dave Plummer therefore worked around
  !   it by setting all gas-phase species to have the same molecular weight as 
  !   dry air (28.970 g/mol), so that mass and volume mixing ratios are
  !   numerically identical.
    do i = 1, ntrac
      if (i > 16 .and. itradv(i) == 1) mw(i) = 28.970
    enddo
  endif

  !   Set QMIN value.
  qmin = sref * (10.**(-16./real(machine)))

  !   Check that ITRSRF is consistent with CONTRAC,
  !   and set its value if CONTRAC is nonzero.
  do n = 1, ntrac
    if (contrac(n) > 0.0 .and. itrsrf(n) >= 1) call xit('trinfo',-2)
  enddo

!     Write namelists out to log file (master node only)
  if (mynode == 0) then
    write(6,*) "MARKER: trinfo10.F tracer namelists"
    write(6,ingen)
    write(6,nlinfolist)
    write(6,indlist)
    write(6,namlist)
    write(6,advlist)
    write(6,phslist)
    write(6,srflist)
    write(6,conlist)
    write(6,reflist)
    write(6,powlist)
    write(6,wetlist)
    write(6,cchlist)
    write(6,drylist)
    write(6,iclist)
    write(6,mwlist)
  endif

  ! Ensure that all tracer names have been set in namelist,
  ! and assign them to the integer array ITRNAM.
  do i = 1, ntrac
    if(chmnam(i) == "    ") call xit('trinfo',-9)
    itrnam(i) = nc4to8(chmnam(i))
  enddo
  !
  !     * redefine xref,xpow in case species not advected or is pure s/l,
  !     * so that hybrid variable will always be mixing ratio.
  !     * calculate lower bound for hole-filling for hybrid tracer
  !     * variable.
  !
  do n=1,ntrac
    if (itradv(n)==0 .or. &
        (itrvar/=nc4to8("QHYB") .and. itrvar/=nc4to8("SLQB"))) then
      xref(n)=0.
      xpow(n)=1.
    end if
    !
    tmin (n) = xref(n)*(10.**(-16./real(machine)))
    !
    if (xref(n)==0.) then
      xmin(n) = tmin(n)
    else
      pinv=1./xpow(n)
      xmin(n) = xref(n)/((1.+xpow(n)*log(xref(n)/tmin(n)))**pinv)
    end if
  end do

  !   Do a running sum over tracer IC or surface flux flags, to see if there
  !   are any tracers with prescribed surface fluxes or ICs. If not, certain
  !   parts of the code can be skipped to improve performance.
  itrinit = 0
  itraflx = 0
  do n = 1, ntrac
    if(itric (n) /= 0) itrinit = itrinit + 1
    if(itrsrf(n) == 1) itraflx = itraflx + 1
  enddo
  write(6,*) "MARKER trinfo10.F: running sums over flags IC, SRF"
  write(6,*) itrinit, itraflx
  write(6,*) " "

#if (defined(pla) && defined(pam))
!
!     * extract aerosol tracers for pla calculations. all tracers
!     * with names that start with an "A" and are followed by a number
!     * ARE CONSIDERED AEROSOL TRACERS (I.E. FORMAT ' A##').
!
      iaindt=-1
      ntracp=0
      do i=1,ntrac
         chtmp=chmnam(i)
         if (chtmp(2:2) == 'A' &
        .and. (chtmp(3:3) == '0' .or. chtmp(3:3) == '1' &
          .or. chtmp(3:3) == '2' .or. chtmp(3:3) == '3' &
          .or. chtmp(3:3) == '4' .or. chtmp(3:3) == '5' &
          .or. chtmp(3:3) == '6' .or. chtmp(3:3) == '7' &
          .or. chtmp(3:3) == '8' .or. chtmp(3:3) == '9') &
        .and. (chtmp(4:4) == '0' .or. chtmp(4:4) == '1' &
          .or. chtmp(4:4) == '2' .or. chtmp(4:4) == '3' &
          .or. chtmp(4:4) == '4' .or. chtmp(4:4) == '5' &
          .or. chtmp(4:4) == '6' .or. chtmp(4:4) == '7' &
          .or. chtmp(4:4) == '8' .or. chtmp(4:4) == '9') &
       ) then
           ntracp=ntracp+1
           iaindt(ntracp)=i
         end if
      end do
#endif
  !
  !     * tiles.
  !
  !     * first, set defaults.
  !
  do i=1,ntld
    ltilnam(i)="    "
  end do

  if (ntlk>0) then
    do i=1,ntlk
      ktilnam(i)="    "
    end do
  end if

  do i=1,ntwt
    wtilnam(i)="    "
  end do
  !
  !     * read namelists.
  !
  read(5,iltlist,end=1016)
  read(5,namltilist,end=1017)
  read(5,iktlist,end=1018)
  if (ntlk>0)  read(5,namktilist,end=1019)
  read(5,iwtlist,end=1020)
  read(5,namwtilist,end=1021)
  !
  !     * write namelists out to log file (master node only).
  !
  if (mynode==0) then
    write(6,iltlist)
    write(6,namltilist)
    write(6,iktlist)
    if (ntlk>0)  write(6,namktilist)
    write(6,iwtlist)
    write(6,namwtilist)
  end if
  !
  !     * ensure that all tracer names have been set in namelist
  !     * and assign these to the integer :: arrays {iltnam,iktnam,itwnam}.
  !
  do i=1,ntld
    IF (LTILNAM(I)=="    ") CALL XIT('TRINFO',-10)
    iltnam(i)=nc4to8(ltilnam(i))
  end do
  if (ntlk>0) then
    do i=1,ntlk
      IF (KTILNAM(I)=="    ") CALL XIT('TRINFO',-11)
      iktnam(i)=nc4to8(ktilnam(i))
    end do
  end if
  do i=1,ntwt
    IF (WTILNAM(I)=="    ") CALL XIT('TRINFO',-12)
    iwtnam(i)=nc4to8(wtilnam(i))
  end do
  !
  !     * calculate tile index locations for both unresolved and
  !     * resolved lake water/ice tiles referenced by the pat/rot
  !     * arrays like farepat/farerot.
  !
  !     * these are stored in the "ISTIND" common block
  !     * which is used in the physics.
  !
  if (iktulk>0) then
    iulak=ntld+iktulk
  else
    iulak=0
  end if
  !
  if (iktrwt>0) then
    irlwt=ntld+iktrwt
  else
    irlwt=0
  end if
  !
  if (iktric>0) then
    irlic=ntld+iktric
  else
    irlic=0
  end if
  !
  !     * calculate tile index locations for ocean
  !     * water/ice tiles referenced by the pat/rot
  !     * arrays like farepat/farerot.
  !
  !     * these are stored in the "ISTIND" common block
  !     * which is used in the physics.
  !
  iowat=ntld+ntlk+iwtwat
  iosic=ntld+ntlk+iwtsic
  !
  return
  !=======================================================================
  1001 call xit('TRINFO INGEN',-1)
  1002 call xit('TRINFO NLINFOLIST',-2)
  1003 call xit('TRINFO INDLIST',-3)
  1004 call xit('TRINFO NAMLIST',-4)
  1005 call xit('TRINFO ADVLIST',-5)
  1006 call xit('TRINFO PHSLIST',-6)
  1007 call xit('TRINFO SRFLIST',-7)
  1008 call xit('TRINFO CONLIST',-8)
  1009 call xit('TRINFO REFLIST',-9)
  1010 call xit('TRINFO POWLIST',-10)
  1011 call xit('TRINFO WETLIST',-11)
  1012 call xit('TRINFO CCHLIST',-12)
  1013 call xit('TRINFO DRYLIST',-13)
  1014 call xit('TRINFO ICLIST',-14)
  1015 call xit('TRINFO MWLIST',-15)
  1016 call xit('TRINFO ILTILIST',-16)
  1017 call xit('TRINFO NAMLTILIST',-17)
  1018 call xit('TRINFO IKTILIST',-18)
  1019 call xit('TRINFO NAMKTILIST',-19)
  1020 call xit('TRINFO IWTILIST',-20)
  1021 call xit('TRINFO NAMWTILIST',-21)

end subroutine trinfo10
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
