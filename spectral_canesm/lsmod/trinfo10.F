#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      subroutine trinfo10( sref, spow, itrvar, itraflx, itrinit, qmin,
     &                     ntracp, iaindt )
!
!     * Mar 05/2021 - B.Winter     Add support for chemistry tracers.
!     * Aug 10/2017 - M.Lazare.    Add support for lakes.
!     * Aug 07/2017 - M.Lazare.    Initial GIT version.
!     * Apr 03/2015 - M.Lazare.    New version for gcm18:
!     *                            - ITCO2 always part of namelist.
!     *                            - Add support for tiles with namelists.
!     * Jul 13/2013 - K.VonSalzen. Previous version trinfo109 for gcm17:
!     *                            - Add support for PAM (different
!     *                              number of tracers).
!     *                            - Uses PSIZES_17 instead of PSIZES_16.
!     * May 08/2012 - M.Lazare.    Previous version trinfo108 for GCM16:
!     *                            - uses psizes_16 instead of psizes_15I.
!     * Apr 26/2010 - M.Lazare.    Previous version trinfo107 for GCM15I:
!     *                            - add co2 to list of tracers
!     *                            - add support for itsrf=2 (surface flux
!     *                              from coupler)
!     *                            - add new namelist for molecular weights
!     *                            - uses new psizes_15i module.
!     * Feb 23/2009 - M.Lazare.    Previous version trinfo106 for GCM15H:
!     *                            - removal of qctoff (no longer used)
!     *                            - uses new psizes_15h instead of psizes_15g
!     *                            - bugfix to specification of xmin, qmin, tmin
!     * Dec 19/2007 - M.Lazare.    Previous version trinfo105 for GCM15G:
!     *                            - qctoff same large value regardless of
!     *                              32/64 bit to avoid inaccuracy at 32 bits
!     *                            - calls new psizes_15g
!     * Sep 12/2006 - M.Lazare.    Previous version trinfo104 FOR GCM15F:
!     *                            modified to support 32-bit mode for driver:
!     *                            - qctoff defined and passed out instead of
!     *                              in GCM15F, so can use same methodology as
!     *                              qmin, tmin
!     *                            - include definition of common block
!     *                              containing "machine" and use this to 
!     *                              increase value of power for qmin, tmin,
!     *                              qctoff in case of 32-bit mode
!     *                            - uses new psizes_15i module
!     * Jun 13/2006 - M.Lazare.    - "Uses" psizes_15f instead of psizes_15d.
!     *                            - Define qmin here instead of spwcon.
!     * Dec 15/2005 - M.Lazare.    Previous version trinfo103 for gcm15d/e:
!     *                            "uses" psizes_15d instead of psizes_15b
!     * Apr 06/2004 - M.Lazare.    Previous version trinfo102 for gcm15c.
!
!     * Tracer specification routine for canesm5.
! -----------------------------------------------------------------------------

      use psizes_19
      use phys_parm_defs, only: chem_flag 

      IMPLICIT REAL (A-H,O-Z), 
     +INTEGER (I-N)            

      integer*4 mynode
      common /mpinfo/ mynode
!
!     * Arrays in namelists must be passed in/out through common blocks.
      integer :: itrnam, itradv, itrphs, itrsrf, itric, itrwet, itrcch
      integer :: itrdry, itrlvs, itrlvf
      real    :: contrac, mw
      common /ixcont/ itrnam (ntrac), itradv (ntrac),
     1                itrphs (ntrac), itrsrf (ntrac),
     2                itric  (ntrac), itrwet (ntrac),
     3                itrcch (ntrac), itrdry (ntrac),
     4                itrlvs (ntrac), itrlvf (ntrac),
     5                contrac(ntrac), mw     (ntrac)

!     * Common block for tracer conservation (itrvar /= "   Q")     
      common /constr/ xsrcrat(ntrac), xsrcrm1(ntrac), xpp(ntrac),
     1                xp0(ntrac),     xpm(ntrac),     tficxm(ntrac),
     2                xref(ntrac),    xpow(ntrac),    xmin(ntrac),
     3                tmin(ntrac),    xsrc0(ntrac),   xsrcm(ntrac),
     4                xscl0(ntrac),   xsclm(ntrac)

      character(len=4) :: chmnam(ntrac)
      character(len=4) :: ltilnam(ntld), ktilnam(ntlkd), wtilnam(ntwt)

!     * Hybrid information for moisture.
      namelist /ingen/ sref, spow, ilaun
      common /non_oro/ ilaun

#if (defined(pla) && defined(pam))
      character(len=4) :: chtmp
      integer :: iaindt(ntrac)
#endif

!     * Specification of extra namelist "NLINFOLIST".
!     * This may be used to pass information from the submission job
!     * into the model related to the physical parameterizations that
!     * employ the tracer logic.
      namelist /nlinfolist/nlinfo_dum

!     * Namelist for tracer index numbers.
!     * Each physical package (including generic tracers) must be included.
      namelist /indlist/
#if (defined(pla) && defined(pam))
     1           itlwc,itiwc,itdms,itso2,ithpo,ith2o,
     2           itso4,itbco,itbcy,itoco,itocy,itssa,itssc,itdua,itduc,
     3           ita01,ita02,ita03,ita04,ita05,ita06,ita07,ita08,ita09,
     4           ita10,ita11,ita12,ita13,ita14,ita15,ita16,ita17,ita18,
     5           ita19,ita20,ita21,ita22,ita23,ita24,ita25,ita26,ita27,
     6           ita28,ita29,ita30,ita31,ita32,ita33,ita34,ita35,ita36,
     7           ita37,ita38,ita39,ita40,ita41,ita42,ita43,ita44,ita45,
     8           ita46,ita47,ita48,ita49,ita50,itgs6,itgsp,itco2
#elif defined (gaschem)
     1           itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc
     2          ,itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2
     A          ,itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb
     B          ,itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2
     C          ,itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy
     D          ,itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo
     E          ,ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3
     F          ,itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh
     G          ,ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#else
     1           itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc,
     2           itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2
#endif

      namelist /namlist/ chmnam
      namelist /advlist/ itradv
      namelist /phslist/ itrphs
      namelist /srflist/ itrsrf
      namelist /conlist/ contrac
      namelist /reflist/ xref
      namelist /powlist/ xpow
      namelist /wetlist/ itrwet
      namelist /cchlist/ itrcch
      namelist /drylist/ itrdry
      namelist /iclist/  itric
      namelist /mwlist/  mw

! Common block to hold index of tracers.
#if (defined(pla) && defined(pam))
      COMMON /ITRIND/ ITLWC,ITIWC,ITDMS,ITSO2,ITHPO,ITH2O 
      COMMON /ITRIND/ ITSO4,ITBCO,ITBCY,ITOCO,ITOCY,ITSSA,ITSSC,ITDUA,
     1                ITDUC
      COMMON /ITRIND/ ITA01,ITA02,ITA03,ITA04,ITA05
      COMMON /ITRIND/ ITA06,ITA07,ITA08,ITA09,ITA10
      COMMON /ITRIND/ ITA11,ITA12,ITA13,ITA14,ITA15
      COMMON /ITRIND/ ITA16,ITA17,ITA18,ITA19,ITA20
      COMMON /ITRIND/ ITA21,ITA22,ITA23,ITA24,ITA25
      COMMON /ITRIND/ ITA26,ITA27,ITA28,ITA29,ITA30
      COMMON /ITRIND/ ITA31,ITA32,ITA33,ITA34,ITA35
      COMMON /ITRIND/ ITA36,ITA37,ITA38,ITA39,ITA40
      COMMON /ITRIND/ ITA41,ITA42,ITA43,ITA44,ITA45
      COMMON /ITRIND/ ITA46,ITA47,ITA48,ITA49,ITA50
      COMMON /ITRIND/ ITGS6,ITGSP,ITCO2
#elif defined (gaschem)
      common /itrind/ itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc
      common /itrind/ itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2
      common /itrind/ itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb,itmm,
     A                itco,itha,itmh,ithd,itc7,itc4,itf1,itf2,itf3,itf4,
     B                itf5,itf6,itcb,itbf,itdb,itny,itcy,itcz,itbz,itta,
     C                ittb,itx1,itx2,itx3,ito1,itoo,ito3,itn1,itn2,itn3,
     D                itn4,itc1,itc6,itoc,itc3,itc5,itbr,itbo,itob,itbc,
     E      itbn,itt6,ith0,ithh,ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#else
      common /itrind/ itlwc,itiwc,itbco,itbcy,itoco,itocy,itssa,itssc
      common /itrind/ itdua,itduc,itdms,itso2,itso4,ithpo,ith2o,itco2
#endif

!     * Namelist information for tiling:
!     *    1) namelist for tile numbers
!     *    2) namelist for tile names
!     *    3) common block to hold indices of tiles

      namelist /iltlist/ iltgen
      namelist /namltilist/ ltilnam
      common /iltilind/ iltgen

      namelist /iktlist/ iktulk, iktrwt, iktric
      namelist /namktilist/ ktilnam
      common /iktilind/ iktulk, iktrwt, iktric

      namelist /iwtlist/ iwtwat, iwtsic
      namelist /namwtilist/ wtilnam
      common /iwtilind/ iwtwat, iwtsic
      common /istind  / iulak, irlwt, irlic, iowat, iosic

!     * Tile arrays in namelists passed in/out through common blocks.
      integer :: iltnam,iktnam,iwtnam
      common /iltile/ iltnam (ntld)
      common /iktile/ iktnam (ntlkd)
      common /iwtile/ iwtnam (ntwt)

!     * Common block to hold word size.
      common /machtyp/ machine, intsize

! --------------------------------------------------------------------
      if (mynode == 0) then
        write(6,*) "MARKER trinfo10.F subroutine arguments"
        write(6,*) "no. tracers, total and advected:", ntrac, ntraca
        write(6,*) " "
      endif

!     * Check to make sure CHMNAM is large enough.
      if (ntrac > 1000) then
        write(6,*) "CHMNAM dimension is smaller than NTRAC"
        call xit('trinfo',-1)
      endif

!     * Set defaults.
      ilaun = 0
      itdum = 0

      do i = 1, ntrac
        chmnam(i)  = "    "
        itrphs(i)  = 1
        itradv(i)  = 0
        itrsrf(i)  = 0
        contrac(i) = 0.0
        itrlvs(i)  = 1
        itrlvf(i)  = ilev
        xref(i)    = 0.0
        xpow(i)    = 1.0
        itrwet(i)  = 0
        itrcch(i)  = 0
        itrdry(i)  = 0
        itric(i)   = 0
        mw(i)      = 0
      enddo

!     Read namelists.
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
!     When running with chemistry, set molecular weights for gas tracers. The MW
!     values are used to convert between mass and volume mixing ratios. Aerosol
!     quantities are generally given as mass mixing ratios, but this makes 
!     little sense for gas tracers. Dave Plummer therefore worked around it by 
!     setting all gas-phase species to have the same molecular weight as dry air
!     (28.970 g/mol), so that mass and volume mixing ratios are numerically 
!     identical.
        do i = 1, ntrac
          if (i > 16 .and. itradv(i) == 1) mw(i) = 28.970
        enddo
      endif

!     Set QMIN value.
      qmin = sref * (10.**(-16./real(machine)))

!     Check that ITRSRF is consistent with CONTRAC,
!     and set its value if CONTRAC is nonzero.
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
        write(6,*) "MARKER: end trinfo10.F tracer namelists"
        write(6,*) " "
      endif

!     Ensure that all tracer names have been set in namelist,
!     and assign them to the integer array ITRNAM.
      do i = 1, ntrac
        if(chmnam(i) == "    ") call xit('trinfo',-9)
        itrnam(i) = nc4to8(chmnam(i))
      enddo

!     Redefine XREF,XPOW in case the species is not advected or is pure s/l,
!     so that the hybrid variable will always be mixing ratio. 
!     Calculate lower bound for hole-filling of the hybrid tracer variable.
      do n = 1, ntrac                                         

        if ( itradv(n) == 0 .or. (itrvar /= nc4to8("qhyb") .and.
     &    itrvar /= nc4to8("slqb")) ) then
          xref(n) = 0.0
          xpow(n) = 1.0
        endif

        tmin(n) = xref(n) * (10.**(-16./real(machine)))

        if (xref(n) == 0.0) then
          xmin(n) = tmin(n)
        else
          pinv = 1.0/xpow(n)
          xmin(n) = xref(n) / ((1.+xpow(n)*log(xref(n)/tmin(n)))**pinv)
        endif
      enddo

!     Do a running sum over tracer IC or surface flux flags, to see if there
!     are any tracers with prescribed surface fluxes or ICs. If not, certain
!     parts of the code can be skipped to improve performance.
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
!     Extract aerosol tracers for PLA calculations. All tracers with names that
!     start with an "A" and are followed by a number are considered to be
!     aerosol tracers (i.e. format ' A##').
      iaindt = -1
      ntracp = 0

      do i = 1, ntrac
        chtmp = chmnam(i)

        if ( chtmp(2:2) == 'A'
     1    .AND. (chtmp(3:3) == '0' .OR. chtmp(3:3) == '1' 
     2     .OR. chtmp(3:3) == '2' .OR. chtmp(3:3) == '3'
     3     .OR. chtmp(3:3) == '4' .OR. chtmp(3:3) == '5'
     4     .OR. chtmp(3:3) == '6' .OR. chtmp(3:3) == '7'
     5     .OR. chtmp(3:3) == '8' .OR. chtmp(3:3) == '9')
     6    .AND. (chtmp(4:4) == '0' .OR. chtmp(4:4) == '1' 
     7     .OR. chtmp(4:4) == '2' .OR. chtmp(4:4) == '3'
     8     .OR. chtmp(4:4) == '4' .OR. chtmp(4:4) == '5'
     9     .OR. chtmp(4:4) == '6' .OR. chtmp(4:4) == '7'
     1     .OR. chtmp(4:4) == '8' .OR. chtmp(4:4) == '9') ) THEN

           ntracp = ntracp + 1
           iaindt(ntracp) = i
        endif
      enddo
#endif

!     TILES.
!     Set defaults.
      do i = 1, ntld
        ltilnam(i) = "    "
      enddo
      if (ntlk > 0) then
        do i = 1, ntlk
          ktilnam(i) = "    "
        enddo
      endif
      do i = 1, ntwt
        wtilnam(i) = "    "
      enddo

!     Read namelists.
      read(5,iltlist,   end=1016)
      read(5,namltilist,end=1017)
      read(5,iktlist,   end=1018)
      if (ntlk > 0) read(5,namktilist,end=1019)
      read(5,iwtlist,   end=1020)
      read(5,namwtilist,end=1021)

!     Write namelists out to log file (master node only).
      if(mynode == 0) then
        write(6,*) "MARKER: trinfo10.F tile namelists"
        write(6,iltlist)
        write(6,namltilist)   
        write(6,iktlist)
        if (ntlk > 0)  write(6,namktilist)   
        write(6,iwtlist)
        write(6,namwtilist)   
        write(6,*) "MARKER: end trinfo10.F tile namelists"
        write(6,*) " "
      endif

!     Ensure that all tile names have been set in the namelist and assign
!     them to the integer arrays {ILTNAM,IKTNAM,ITWNAM}.
      do i = 1, ntld
         if(ltilnam(i) == "    ") call xit('trinfo',-10)
         iltnam(i) = nc4to8(ltilnam(i))
      enddo

      if(ntlk > 0) then
        do i = 1, ntlk
          if (ktilnam(i) == "    ") call xit('trinfo',-11)
          iktnam(i) = nc4to8(ktilnam(i))
        enddo
      endif

      do i = 1, ntwt
        if (wtilnam(i) == "    ") call xit('trinfo',-12)
        iwtnam(i) = nc4to8(wtilnam(i))
      enddo

!    Calculate tile index locations for both unresolved and resolved lake
!    water/ice tiles referenced by the pat/rot arrays like farepat/farerot.
!    These are stored in the "ISTIND" common block which is used in the physics.

      if (iktulk > 0) then
        iulak = ntld + iktulk
      else
        iulak = 0
      endif

      if (iktrwt > 0) then
        irlwt = ntld + iktrwt
      else
        irlwt = 0
      endif

      if (iktric > 0) then
        irlic = ntld + iktric
      else
        irlic = 0
      endif

!     Calculate tile index locations for ocean water/ice tiles referenced by
!     the pat/rot arrays like farepat/farerot.
!     These are stored in the "ISTIND" common block used in the physics.
      iowat = ntld + ntlk + iwtwat
      iosic = ntld + ntlk + iwtsic

      return

! =======================================================================
 1001 call xit('trinfo10 INGEN',-1)
 1002 call xit('trinfo10 NLINFOLIST',-2)
 1003 call xit('trinfo10 INDLIST',-3)
 1004 call xit('trinfo10 NAMLIST',-4)
 1005 call xit('trinfo10 ADVLIST',-5)
 1006 call xit('trinfo10 PHSLIST',-6)
 1007 call xit('trinfo10 SRFLIST',-7)
 1008 call xit('trinfo10 CONLIST',-8)
 1009 call xit('trinfo10 REFLIST',-9)
 1010 call xit('trinfo10 POWLIST',-10)
 1011 call xit('trinfo10 WETLIST',-11)
 1012 call xit('trinfo10 CCHLIST',-12)
 1013 call xit('trinfo10 DRYLIST',-13)
 1014 call xit('trinfo10 ICLIST',-14)
 1015 call xit('trinfo10 MWLIST',-15)
 1016 call xit('trinfo10 ILTILIST',-16)
 1017 call xit('trinfo10 NAMLTILIST',-17)
 1018 call xit('trinfo10 IKTILIST',-18)
 1019 call xit('trinfo10 NAMKTILIST',-19)
 1020 call xit('trinfo10 IWTILIST',-20)
 1021 call xit('trinfo10 NAMWTILIST',-21)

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
