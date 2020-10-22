#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE RSTARTH(
     1       IN,     LU,  
     2       LC,     LG,     LO,     LF,   LAIR,     LS,     LH,  LX,
     3      LSW,    LLW,    LCT,    LGT,  LCTEM,   LSWT,   LLWT, LTKET,
     4      LSA,    LEV,   IBUF,   IDAT,  IJPAK,
     5    KOUNT,  LRLMT,   KHEM,     SG,     SH,
     6     DELT,   IDAY,   LDAY,   MDAY,  MDAYT, NDAYS,  NSECS,  AVGPS, 
     7      LAY, ICOORD,  PTOIT,  MOIST, ITRVAR, 
     8    INDXA,
     9   INDXNA,   TNAP,   TNAM,
     A   ITRLVS, ITRLVF, IVTAU,
     B        P,      C,      T,     ES,                                
     C       PM,     CM,     TM,    ESM,                                
     D       PS,    PSM,   PHIS,   TRAC,  TRACM,   
     E      GLL,LSRTOTAL,
     F     XSRCRAT,XSRCRM1,    XPP,    XP0,    XPM, TFICXM,
     G     XSRC0,  XSRCM,      XSCL0,  XSCLM,  TMIN,  XREF, XPOW, XMIN)
C
C     * Feb 04/2019 - S.Kharin.    - Use XC* records only in free-CO2 runs.
C     * Dec 04/2018 - M.Lazare.    - Pass in and declare XMIN (bug that it wasn't done before,
C     *                              but not used currently since CO2 is not a hybrid tracer).
C     * Nov 03/2018 - J.Cole       - Remove radiative forcing flux variables since diagnostic
C     * Nov 20/2018 - M.Lazare.    - Ensure ECO2PAK and ECO2PAL are defined for all cases.
C     * Nov 11/2018 - S.Kharin     - Add read/write of XSFXCORR.
C     * Aug 19/2018 - M.Lazare.    - Store CO2_PPM equivilent values in {TRAC,TRACM} and
C     *                              {XPP,XP0,XPM} for "specified_co2" case (cosmetic).
C     *                              Need to pass in XREF and XPOW.
C     * Aug 14/2018 - M.Lazare.      Remove MASKPAK,GTPAL.
C     * Aug 14/2018 - M.Lazare.      Remove {GTM,SICP,SICM,SICNP,SICM}.
C     * Aug 01/2018 - M.Lazare.      Remove unused {RES,GC}.
C     * JUL 30/2018 - M.Lazare.      Removed non-transient aerosol emission cpp blocks.
C     * JUL 27/2018 - M.Lazare.      Remove {COM,CSP,CSN} parmsub variables.
C     * May 04/2018 - S.Kharin.    - Replace PUTSPN with PUTSPNR (re-ordered spectral fields)
C     * Apr 19/2018 - M.Lazare.    - Add ECO2 arrays (current and target).
C     * Nov 08/2017 - M.Lazare.    - Remove FNPAT (only output and not accumulated).
C     * Aug 12/2017 - M.Lazare.    - Add FNPAT.
C     *                            - Add lakes fields.
C     *                            - WSNOPAT dimension changed from
C     *                              to IM to support use over
C     *                              sea/lake ice.
C     * Aug 07/2017 - M.Lazare.    - Initial GIT.
C     * Mar 26/2015 - M.Lazare.    Final version for gcm18:
C     *                            - Unused {LSI,LHI} removed.
C     *                            - Unused {CSTPAL,CLTPAL} removed.
C     *                            - Add (for NEMO/CICE support):
C     *                              OBEGPAL,OBWGPAL,BEGOPAL,BWGOPAL,
C     *                              BEGIPAL,HFLIPAL,
C     *                              HSEAPAL,RAINSPAL,SNOWSPAL.
C     *                            - Accumulated diagnostic fields (not
C     *                              for coupler) are removed (many!).
C     *                            - Correct bug in labelling of LLWT
C     *                              index array (should be NBL, not NBS).
C     *                            - Call to new PSIZES_18.
C     *                            - Remove: FTILPAK. 
C     *                            - Add (for harmonization of field
C     *                              capacity and wilting point between
C     *                              CTEM and CLASS): THLWPAT.
C     *                            - Add (for soil colour index look-up
C     *                              for land surface albedo):
C     *                              ALGDVPAT,ALGDNPAT,
C     *                              ALGWVPAT,ALGWNPAT,SOCIPAT.
C     *                            - Add (for fractional land/water/ice):
C     *                              SALBPAT,CSALPAT,EMISPAK,EMISPAT,
C     *                              WRKAPAL,WRKBPAL,SNOPAKO.
C     *                            - Add (for PLA):
C     *                              PSVVPAK,PDEVPAK,PDIVPAK,PREVPAK,
C     *                              PRIVPAK.
C     *                            - Accumulated diagnostic fields not
C     *                              used for coupler removed.
C     * Feb 04/2014 - M.Lazare.    Interim version for gcm18:
C     *                            - Use NTLD instead of IM
C     *                              for CLASS land tiles (IM still
C     *                              used for fields having components
C     *                              from both land and water).
C     *                            - FLAKPAK,FLNDPAK,GTPAT,LICNPAK added.
C     *                            - Calls new COMPAK12.
C     *                            - Pass in LCTEM and use to dimension
C     *                              {CO2CG1PAT,CO2CG2PAT,CO2CS1PAT,CO2CS2PAT}
C     *                              instead of LCT.
C     *                            - Bugfix for {BBIOPAL,BSHIPAL}
C     *                              instead of {SBIOPAL,SSHIPAL} in
C     *                              WPKPHS4 calls in BC section.
C     *                            - New IBUF(4) labels, which were created
C     *                              for the radiation restart fields and
C     *                              are now passed in, are used instead of
C     *                              LC for these fields (this includes
C     *                              tiled ones as well).
C     * Nov 17/2013 - M.Lazare.    Remove erroneous second reference
C     *                            to ZNPAK (both read and write).
C     * Jul 13/2013 - M.Lazare/    New version for gcm17:
C     *               K.Vonsalzen/ - FSF added as prognostic field
C     *               J.Cole/        rather than residual.
C     *               M.Namazi.    - Many new aerosol diagnostic fields
C     *                              for PAM, including those for cpp options:
C     *                              "pfrc", "xtrapla1" and "xtrapla2".
C     *                            - Due to the implementation of the mosaic
C     *                              for CLASS_v3.6, prognostic fields
C     *                              were changed from PAK/ROW to PAT/ROT,
C     *                              with an extra "IM" dimension (for
C     *                              the number of mosaic tiles).
C     *                            - additional PAK fields, and some
C     *                              with corresponding PAT arrays, are also read
C     *                              are also read/written for the new 
C     *                              ISNOALB=1 formulation:
C     *                              (SNO,AN,TN,REF,RHON,ZN,BCSN,DEPB}.
C     *                            - The instantaneous band-mean values for  
C     *                              solar fields are now prognostic
C     *                              as well: {FSDB,FSFB,CSDB,CSFB,FSSB,FSSCB}.
C     *                            - The two constants for the
C     *                              "specified_anncycle_co2_lowlev" cpp
C     *                              option are now written out.
C     *                            - Revised calls to new PSIZES_17
C     *                              and RSTARTG.
C     *                            - Removed "histemi" fields.
C     * NB: The following are intermediate revisions to frozen gcm16 code
C     *     (upwardly compatible) to support the new CLASS version in development:                
C     * Nov 08/2011 - M.Lazare.    Include IM "level" dimension for tiles,
C     *                            passing in and using ICT and IGT.
C     * Oct 07/2011 - M.Lazare.    Add: GA,GFLX,HBL,ILMO,PET,ROFB,ROFS,
C     *                                 UE,WTAB.
C     * Jul 13/2011 - E.Chan.      - Add FARE, THLQ, THIC. Remove WGL, WGF.
C     *                            - Save packed tile (PAT) versions of
C     *                              selected CLASS variables.
C     *                            - Add TPND, ZPND, TAV, QAV, WSNO, TSFS.
C     *                            - Remove DZG,PORG.
C     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION RSTARTF FOR GCM16:
C     *               K.VONSALZEN/ - FLGPAL_R REPLACES FDLPAL_R 
C     *               J.COLE/        FOR RADIATIVE FORCING.
C     *               Y.PENG.      - "LC" REPLACES "LH" IN CALLS
C     *                              TO RPKPHS4/WPKPHS4 FOR CSALPAL.
C     *                            - REMOVE {FSA,FLA,FSTC,FLTC} AND
C     *                              REPLACE BY {FSR,OLR,FSRC,OLRC}.
C     *                            - ADDITIONAL MAM RADIATION OUTPUT
C     *                              FIELDS {FSAN,FLAN}.
C     *                            - ADDITIONAL CORRELATED-K OUTPUT
C     *                              FIELDS: "FLG", "FDLC" AND "FLAM".
C     * MAY 05/2010 - M.LAZARE/    PREVIOUS VERSION RSTARTEI FOR GCM15I:
C     *               J.COLE/      - LH becomes LC for vertical index
C     *               L.SOLHEIM/     array for SALBPAL(ie 1,2,3,4).
C     *               K.VONSALZEN/ - "XL"->"XK" for XSRFPAK name and
C     *               V.ARORA.       add new XSRFPAL array with name "XL".
C     *                            - If VTAU is missing from the restart
C     *                              then all 4 fields associated with
C     *                              "%df explvol" are missing and the 
C     *                              fields created in Section 0
C     *                              of the model are used. In this way,
C     *                              the model can be started from a
C     *                              restart which has, or doesn't have,
C     *                              the explosive volcanoes.   
C     *                            - update directives replaced by
c     *                              cpp directives.
C     * FEB 21/2009 - M.LAZARE.    PREVIOUS VERSION RSTARTEH FOR GCM15H:
C     *                            - REMOVES CALCULATION OF QCTOFF FROM
C     *                              MODEL AND CALCULATES TCTOFF FOR
C     *                              TRACERS WHICH **ONLY** HAS A LOWER
C     *                              BOUND APPLIED DURING SPIN-UP.
C     *                              PREVIOUS VALUE WAS MUCH TOO HIGH
C     *                              AND ONLY NEEDED DURING SPIN-UP.
C     *                            - ADD NEW FIELDS FOR EMISSIONS: EOFF,
C     *                              EBFF,EOBB,EBBB.
C     *                            - ADD NEW FIELDS FOR DIAGNOSTICS OF
C     *                              CONSERVATION: QTPT,XTPT.
C     *                            - ADD NEW FIELD FOR CHEMISTRY: SFRC.
C     *                            - ADD NEW DIAGNOSTIC CLOUD FIELDS
C     *                              (USING OPTICAL DEPTH CUTOFF):
C     *                              CLDO (BOTH PAK AND PAL).
C     *                            - REORGANIZE EMISSION FORCING FIELDS
C     *                              DEPENDANT WHETHER ARE UNDER
C     *                              HISTORICAL EMISSIONS (%DF HISTEMI)
C     *                              OR NOT.
C     *                            - ADD FIELDS FOR EXPLOSIVE VOLCANOES:
C     *                              VTAU AND TROP UNDER CONTROL OF
C     *                              "%DF EXPLVOL". EACH HAVE BOTH PAK
C     *                              AND PAL. 
C     *                            - A MODULE "SOLVAR2" IS "USED" TO
C     *                              OBTAIN NEW VALUES OF "SOLVTS" FOR
C     *                              SOLAR VARIABILITY.
C     *                            - NOW USES PSIZES_15H.
C     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION RSTARTEG FOR GCM15G:
C     *               M.LAZARE/    -  ADD NEW RADIATIVE FORCING ARRAYS
C     *               K.VONSALZEN/    (UNDER CONTROL OF "%DF RADFORCE").
C     *               X.MA.        - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
C     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
C     *                              TDEM->EDSO (UNDER CONTROL OF
C     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
C     *                              AND INSTANTANEOUS CLWT,CIDT.
C     *                            - NEW AEROCOM FORCING FIELDS:
C     *                              EBWA,EOWA,ESWA,EOST (EACH WITH ACCUMULATED
C     *                              AND TARGET),ESCV,EHCV,ESEV,EHEV,
C     *                              EBBT,EOBT,EBFT,EOFT,ESDT,ESIT,ESST,
C     *                              ESOT,ESPT,ESRT.
C     *                            - PASS IN AND USE "LF" INTEGER LABEL ARRAY
C     *                              FOR AEROCOM.
C     *                            - JBUF REMOVED (NOT USED).
C     *                            - S/L CODE REMOVED.
C     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,EBC,
C     *                              EOC,EOCF,ESO2,EVOL,HVOL.
C     * JAN 11/2006 - J.COLE/      PREVIOUS VERSION PACK7F FOR GCM15F:
C     *               M.LAZARE.    - ADD ISCCP SIMULATOR FIELDS FROM JASON.  
C     * DEC 22/2006 - F.MAJAESS.  CORRECT XIT PROCESSING ON SIZES
C     *                           (COMPARISON TO "MX").
C     * NOV 26/2006 - M.LAZARE.   CALLS NEW COMPAK9F WITH TWO EXTRA
C     *                           FIELDS ("DMC" AND "SMC"), UNDER
C     *                           CONTROL OF "%IF DEF,XTRALCONV".
C     * SEP 28/2006 - F.MAJAESS   - REPLACES DIRECT BINARY "DATA" RECORD 
C     *                             WRITES BY "PUTFLD2" CALLS.
C     * SEP 11/2006 - M.LAZARE.   CALLS "NAME2" INSTEAD OF "NAME".
C     * JUN 01/2006 - M.LAZARE.   NEW VERSION FOR GCM15F:
C     *                           - "USES" PSIZES_15F INSTEAD OF 
C     *                             PSIZES_15D.
C     * MAY 07/2006 - M.LAZARE.   PREVIOUS VERSION RSTARTEE FOR GCM15E.
C     * DEC 15/2005 - M.LAZARE/   PREVIOUS VERSION RSTARTEF FOR GCM15D:
C     *               K.VONSALZEN. 
C
C     * READ OR WRITE RE-START FILE FOR THE CCRN GCM.
C     * IN = +1, READ-IN
C     * IN = -1, WRITE-OUT
C
      USE PSIZES_19
#if (defined(pla) && defined(pam))
      USE COMPAR
      USE SDPARM
#endif
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)

      PARAMETER (IMX=2000)

      REAL F(IMX)
C
C     * ARRAYS IN COMMON WITH GCM PROGRAM (SEE ENSUING COMMENTS
C     * FOR ARRAY SIZES).
C

#include "compak12.h"

      COMPLEX  P(LA,ILEV) 	!<Variable description\f$[units]\f$
      COMPLEX  C(LA,ILEV)	!<Variable description\f$[units]\f$
      COMPLEX  T(LA,ILEV)	!<Variable description\f$[units]\f$
      COMPLEX  ES(LA,LEVS)  	!<Variable description\f$[units]\f$
      COMPLEX  PM(LA,ILEV) 	!<Variable description\f$[units]\f$
      COMPLEX  CM(LA,ILEV) 	!<Variable description\f$[units]\f$
      COMPLEX  TM(LA,ILEV)	!<Variable description\f$[units]\f$
      COMPLEX  ESM(LA,LEVS) 	!<Variable description\f$[units]\f$
      COMPLEX  TRAC(LA,ILEV,NTRACA)	!<Variable description\f$[units]\f$
      COMPLEX  TRACM(LA,ILEV,NTRACA)	!<Variable description\f$[units]\f$

      REAL XSRCRAT(NTRAC)	!<Variable description\f$[units]\f$
      REAL XSRCRM1(NTRAC)	!<Variable description\f$[units]\f$
      REAL     XPP(NTRAC)  	!<Variable description\f$[units]\f$
      REAL     XP0(NTRAC) 	!<Variable description\f$[units]\f$
      REAL     XPM(NTRAC)	!<Variable description\f$[units]\f$
      REAL  TFICXM(NTRAC) 	!<Variable description\f$[units]\f$
      REAL   XSRC0(NTRAC)	!<Variable description\f$[units]\f$
      REAL   XSRCM(NTRAC) 	!<Variable description\f$[units]\f$
      REAL   XSCL0(NTRAC) 	!<Variable description\f$[units]\f$
      REAL   XSCLM(NTRAC)	!<Variable description\f$[units]\f$
      REAL    TMIN(NTRAC) 	!<Variable description\f$[units]\f$
      REAL    XREF(NTRAC) 	!<Variable description\f$[units]\f$
      REAL    XPOW(NTRAC)	!<Variable description\f$[units]\f$
      REAL    XMIN(NTRAC)	!<Variable description\f$[units]\f$

      COMPLEX PS(LA)		!<Variable description\f$[units]\f$
      COMPLEX PSM(LA)		!<Variable description\f$[units]\f$
      COMPLEX PHIS(LA) 		!<Variable description\f$[units]\f$

      REAL SG(ILEV),SH(ILEV)
C
C     * WORK FIELD FOR SPECTRAL I/O.
C
      REAL GLL(*)			!<Variable description\f$[units]\f$

      INTEGER INDXA(NTRACA)		!<Variable description\f$[units]\f$
      REAL TNAP(IP0J,ILEV,NTRACN)	!<Variable description\f$[units]\f$
      REAL TNAM(IP0J,ILEV,NTRACN)	!<Variable description\f$[units]\f$
      INTEGER INDXNA(NTRACN)		!<Variable description\f$[units]\f$
      INTEGER ITRLVS(NTRAC)		!<Variable description\f$[units]\f$
      INTEGER ITRLVF(NTRAC)		!<Variable description\f$[units]\f$

C     * COMMON BLOCK TO HOLD INFORMATION PERTINENT TO MPI.
C     * IN PARTICULAR, THIS IS SHARED WITH THE I/O ROUTINES (FOR INPUT).
C     * THESE VARIABLES ARE DEFINED IN SECTION 0.
C
      INTEGER*4 MYNODE
      COMMON /MPINFO/ MYNODE

      INTEGER JBUF(8)		!<Variable description\f$[units]\f$
      INTEGER LS(ILEV) 		!<Variable description\f$[units]\f$
      INTEGER LH(ILEV) 		!<Variable description\f$[units]\f$
      INTEGER LC(ICANP1)	!<Variable description\f$[units]\f$
      INTEGER LG(IGND) 		!<Variable description\f$[units]\f$
      INTEGER LO(LEVOZ)		!<Variable description\f$[units]\f$
      INTEGER LX(LEVOX)		!<Variable description\f$[units]\f$      
      INTEGER LF(LEVWF)		!<Variable description\f$[units]\f$
      INTEGER LAIR(LEVAIR)	!<Variable description\f$[units]\f$
      INTEGER LSW(NBS) 		!<Variable description\f$[units]\f$
      INTEGER LLW(NBL)		!<Variable description\f$[units]\f$
      INTEGER LSA(LEVSA) 	!<Variable description\f$[units]\f$
      INTEGER LCT(NTLD*ICANP1)	!<Variable description\f$[units]\f$
      INTEGER LGT(NTLD*IGND)	!<Variable description\f$[units]\f$
      INTEGER LCTEM(NTLD*ICTEMP1)!<Variable description\f$[units]\f$
      INTEGER LSWT(IM*NBS)	!<Variable description\f$[units]\f$
      INTEGER LLWT(IM*NBL)	!<Variable description\f$[units]\f$
      INTEGER LTKET(IM*ILEV)	!<Variable description\f$[units]\f$      

#if defined (cslm)
C
C     * INTERNAL WORK ARRAY FOR CSLM LAKE LEVELS FOR TLAKPAK I/O.
C
      INTEGER LLAKE(NLKLM)
#endif

      CHARACTER(LEN=4) VNAM

      INTEGER, DIMENSION(8) :: LWRK
C
C     * INPUT/OUTPUT WORK ARRAYS (MUST BE CONTIGUOUS).
C
      INTEGER IBUF(8)		!<Variable description\f$[units]\f$
      INTEGER IDAT(1)		!<Variable description\f$[units]\f$
C
C     * SPECTRAL TRIANGLE INFORMATION.
C
      INTEGER LSRTOTAL(2,LMTOTAL+1)	!<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================
C
      LOGICAL OK

C     * COMMON BLOCK FOR MOISTURE CONSERVATION (SHARED WITH
C     * GCM,PHYSIC,INGCM AND ENERSV).
C
      COMMON /CONSQ/ QSRCRAT,QSRCRM1,WPP,WP0,WPM,TFICQM,QSRC0,QSRCM,
     1               QSCL0,QSCLM

C     * COMMON BLOCK FOR KEEPING TRACK OF "REAL" TIME, TO BE USED
C     * IN AMIP-LIKE RUNS.

      COMMON /KEEPTIM/ IYEAR,IMDH,MYRSSTI,ISAVDTS
C
C     * RADIATION CONSTANTS
C
      REAL   N2O_PPM
      COMMON /RADCON/ SOLAR_C, CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM,
     1                F12_PPM, F113_PPM, F114_PPM
C
C     * COMMON BLOCK TO HOLD INDEX OF TRACERS.
C
#if defined (pla)
      COMMON /ITRIND/ ILWC,IIWC,IDMS,ISO2,IHPO,IH2O
      COMMON /ITRIND/ ISO4,IBCO,IBCY,IOCO,IOCY,ISSA,ISSC,IDUA,IDUC
      COMMON /ITRIND/ IA01,IA02,IA03,IA04,IA05
      COMMON /ITRIND/ IA06,IA07,IA08,IA09,IA10
      COMMON /ITRIND/ IA11,IA12,IA13,IA14,IA15
      COMMON /ITRIND/ IA16,IA17,IA18,IA19,IA20
      COMMON /ITRIND/ IA21,IA22,IA23,IA24,IA25
      COMMON /ITRIND/ IA26,IA27,IA28,IA29,IA30
      COMMON /ITRIND/ IA31,IA32,IA33,IA34,IA35
      COMMON /ITRIND/ IA36,IA37,IA38,IA39,IA40
      COMMON /ITRIND/ IA41,IA42,IA43,IA44,IA45
      COMMON /ITRIND/ IA46,IA47,IA48,IA49,IA50
      COMMON /ITRIND/ IGS6,IGSP
#else
      COMMON /ITRIND/ ILWC,IIWC,IDMS,ISO2,ISO4,IHPO 
      COMMON /ITRIND/ IBCO,IBCY,IOCO,IOCY,ISSA,ISSC,IDUA,IDUC
      COMMON /ITRIND/ IH2O
#endif
      COMMON /ITRIND/ ICO2
C
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
c
c     * Common block to hold interpolated lowlevel co2 mmr
c     * value under this option, passed from model driver.
c
      common /lowlco2/ offset_co2_mmr_lowlev,
     1                 offset_co2_mmr_lowlevp
#endif
#endif

      common /ivrt / itke
  
      DATA MX/IMX/
C
C     * MACHINE CONSTANTS FOR PACKING ROUTINES.
C     * "MACHINE" HAS A VALUE OF 1 FOR 64-BIT MACHINES (INTEGER SIZE)
C     * AND A VALUE OF 2 FOR 32-BIT MACHINES (INTEGER SIZE).
C     * "INTSIZE" IS THE RATIO OF THE FLOATING-POINT WORD SIZE TO
C     * INTEGER SIZE (I.E. IS UNITY UNLESS RUNNING REAL*8 ON A 32-BIT
C     * MACHINE).
C
      COMMON /MACHTYP/ MACHINE,INTSIZE
C
C     * TRACER CORRECTION COMPUTED AS DIFFERENCE BETWEEN TRACER BURDENS
C     * AND CUMULATIVE SURFACE FLUX.
C
      REAL*8 XSFXT(NTRAC),XSFXTC(NTRAC)
      REAL*8 XTVIT(NTRAC),XTVIT0(NTRAC), XSFXCORR(NTRAC)
      COMMON /XSFXCORR/ XSFXT,XSFXTC,XTVIT0,XTVIT,XSFXCORR
      REAL*8 XSFXW8(5)
      REAL   XSFXW(10)
      EQUIVALENCE (XSFXW8,XSFXW)

! Zonal mean data for the CMIP6 stratospheric aerosols.  Used to read and write
! zonal mean data that had been expanded into all longitudes.

      REAL SA_DATA(IP0JZ,LEVSA)
      
C-----------------------------------------------------------------------
      MSG=ILEV-LEVS
      IF (IN.EQ.+1)                                              THEN

C                         ========================
C                         ========================
C                         * BEGINNING OF THE JOB *
C                         ========================
C                         ========================

C         *************************************************************
C         * READ-IN THE SPECTRAL FIELDS *******************************
C         *************************************************************

          CALL SETLAB (IBUF,NC4TO8("SPEC"),KOUNT,-1,-1,LA,1,LRLMT,0)

          DO 10 L=1,ILEV
             CALL GETSPN (LU,P(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8("   P"),LS(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-1)
   10     CONTINUE
C
          DO 20 L=1,ILEV
             CALL GETSPN (LU,C(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8("   C"),LS(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-2)
   20     CONTINUE
C
          DO 30 L=1,ILEV
             CALL GETSPN (LU,T(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8("   T"),LH(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-3)
   30     CONTINUE
C
          DO 40 L=1,LEVS
             CALL GETSPN (LU,ES(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8("  ES"),LH(L+MSG),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-4)
   40     CONTINUE
C
          DO 50 L=1,ILEV
             CALL GETSPN (LU,PM(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8(" PMA"),LS(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-5)
   50     CONTINUE
C
          DO 60 L=1,ILEV
             CALL GETSPN (LU,CM(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8(" CMA"),LS(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-6)
   60     CONTINUE
C
          DO 70 L=1,ILEV
             CALL GETSPN (LU,TM(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                    NC4TO8("SPEC"),KOUNT,NC4TO8(" TMA"),LH(L),
     2                    OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-7)
   70     CONTINUE
C
          DO 80 L=1,LEVS
             CALL GETSPN(LU,ESM(1,L),GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                   NC4TO8("SPEC"),KOUNT,NC4TO8("ESMA"),LH(L+MSG),
     2                   OK)
             IF (.NOT.OK)  CALL XIT('RSTARTH',-8)
   80     CONTINUE

          CALL GETSPN (LU,PS  ,GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                 NC4TO8("SPEC"), KOUNT, NC4TO8("  PS"),-1,
     2                 OK)
          IF (.NOT.OK)  CALL XIT('RSTARTH',-9)

          CALL GETSPN (LU,PSM ,GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                 NC4TO8("SPEC"), KOUNT, NC4TO8(" PSM"),-1,
     2                 OK)
          IF (.NOT.OK)  CALL XIT('RSTARTH',-10)

          CALL GETSPN (LU,PHIS,GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1                 NC4TO8("SPEC"), KOUNT, NC4TO8("PHIS"),-1,
     2                 OK)
          IF (.NOT.OK)  CALL XIT('RSTARTH',-11)

#if defined(pla)
C
C         * ATTEMPT TO READ TRACERS. IF INSUFFICIENT NUMBER OF TRACERS
C         * IS AVAILABLE IN RESTART FILE, OMIT ALL TRACERS AND INITIALIZE
C         * TO ZERO. THIS WILL PERMIT THE USE OF A RESTART FILE FROM 
C         * A SIMULATION WITH BULK AEROSOLS.
C
          IF(NTRACA.GT.0)                                           THEN
           DO 81 NA=1,NTRACA
             N=INDXA(NA)
             CALL NAME2(NAM,'X0',N)
             CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
             IF(KK.GE.0) THEN
               IBUFBAD=LWRK(3)
               GO TO 500
             ENDIF
             BACKSPACE (LU)
             IF (LWRK(3).NE.NAM) THEN
               WRITE(6,*) 'RSTARTEH: X0',N,' not in restart file.'
               WRITE(6,*) 'Setting all tracers to zero.'
               DO NAX=1,NTRACA
                 NX=INDXA(NAX)
                 TRAC(:,:,NAX)=TMIN(NX)
                 TRACM(:,:,NAX)=TMIN(NX)
               ENDDO
               TNAP(:,:,:)=0.
               TNAM(:,:,:)=0.
               GOTO 801
             END IF
C
             DO 82 L=1,ILEV
              CALL GETSPN(LU,TRAC(1,L,NA),GLL,LATOTAL,LMTOTAL,LA,LM,
     1                    LSRTOTAL,NC4TO8("SPEC"),KOUNT,NAM,LH(L),
     2                    OK)
              IF (.NOT.OK )  CALL XIT('RSTARTH',-12)
   82        CONTINUE
   81      CONTINUE

           DO 83 NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'XM',N)
             DO 84 L=1,ILEV
              CALL GETSPN(LU,TRACM(1,L,NA),GLL,LATOTAL,LMTOTAL,LA,LM,
     1                    LSRTOTAL,NC4TO8("SPEC"),KOUNT,NAM,LH(L),
     2                    OK)
              IF (.NOT.OK )  CALL XIT('RSTARTH',-13)
   84        CONTINUE
   83      CONTINUE
          ENDIF

          IF(NTRACN.GT.0)                                           THEN   
           CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,0,0)
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'X0',N)
            IBUF(3) = NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL RPKPHS4(LU,TNAP(1,ITRLVS(N),NN),NALEV,
     1                   IBUF,LONSL,NLAT,ILAT,NALEV+1,
     1                   LH(ITRLVS(N)),GLL,OK)   
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
           ENDDO
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'XM',N) 
            IBUF(3) = NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL RPKPHS4(LU,TNAM(1,ITRLVS(N),NN),NALEV,
     1                   IBUF,LONSL,NLAT,ILAT,NALEV+1,
     1                   LH(ITRLVS(N)),GLL,OK)   
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
           ENDDO
          ENDIF 
  801     CONTINUE
#else
          IF(NTRACA.GT.0)                                           THEN
           DO 85 NA=1,NTRACA
             N=INDXA(NA)
             CALL NAME2(NAM,'X0',N)
             DO 86 L=1,ILEV
              CALL GETSPN(LU,TRAC(1,L,NA),GLL,LATOTAL,LMTOTAL,LA,LM,
     1                    LSRTOTAL,NC4TO8("SPEC"),KOUNT,NAM,LH(L),
     2                    OK)
              IF (.NOT.OK )  CALL XIT('RSTARTH',-12)
   86        CONTINUE
   85      CONTINUE

           DO 87 NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'XM',N)
             DO 88 L=1,ILEV
              CALL GETSPN(LU,TRACM(1,L,NA),GLL,LATOTAL,LMTOTAL,LA,LM,
     1                    LSRTOTAL,NC4TO8("SPEC"),KOUNT,NAM,LH(L),
     2                    OK)
              IF (.NOT.OK )  CALL XIT('RSTARTH',-13)
   88        CONTINUE
   87      CONTINUE
          ENDIF

          IF(NTRACN.GT.0)                                           THEN   
           CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,0,0)
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'X0',N)
            IBUF(3) = NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL RPKPHS4(LU,TNAP(1,ITRLVS(N),NN),NALEV,
     1                   IBUF,LONSL,NLAT,ILAT,NALEV+1,
     1                   LH(ITRLVS(N)),GLL,OK)   
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
           ENDDO
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'XM',N) 
            IBUF(3) = NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL RPKPHS4(LU,TNAM(1,ITRLVS(N),NN),NALEV,
     1                   IBUF,LONSL,NLAT,ILAT,NALEV+1,
     1                   LH(ITRLVS(N)),GLL,OK)   
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
           ENDDO
          ENDIF 
#endif

C         *************************************************************
C         * READ THE PACKED PHYSICS ***********************************
C         *************************************************************

       CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,KHEM,0)

#if defined(pla)
          DO I=1,100000
            CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
            IF(KK.GE.0) THEN
              IBUFBAD=LWRK(3)
              GO TO 500
            ENDIF
            IF (LWRK(3).EQ.NC4TO8("CSAL")) THEN
              BACKSPACE (LU)
              GOTO 802
            END IF
          ENDDO
 802      CONTINUE
#endif
          NTBS=IM*NBS
          IBUF(3) = NC4TO8("CSAL")
          CALL RPKPHS4(LU,CSALPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,LSWT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SALB")
          CALL RPKPHS4(LU,SALBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,LSWT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTLC=NTLD*ICAN
          NTLCP1=NTLD*ICANP1
          IBUF(3) = NC4TO8("FCAN")
          CALL RPKPHS4(LU,FCANPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,LEV,LCT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ALVC")
          CALL RPKPHS4(LU,ALVCPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,LEV,LCT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ALIC")
          CALL RPKPHS4(LU,ALICPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,LEV,LCT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LNZ0")
          CALL RPKPHS4(LU,LNZ0PAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,LEV,LCT,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LAMX")
          CALL RPKPHS4(LU,LAMXPAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LAMN")
          CALL RPKPHS4(LU,LAMNPAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CMAS")
          CALL RPKPHS4(LU,CMASPAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ROOT")
          CALL RPKPHS4(LU,ROOTPAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  AN")
          CALL RPKPHS4(LU,  ANPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" SNO")
          CALL RPKPHS4(LU, SNOPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  GT")
          CALL RPKPHS4(LU,  GTPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EMIS")
          CALL RPKPHS4(LU,EMISPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RHON")
          CALL RPKPHS4(LU,RHONPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  TV")
          CALL RPKPHS4(LU,  TVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  TN")
          CALL RPKPHS4(LU,  TNPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  TT")
          CALL RPKPHS4(LU,  TTPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" WVL")
          CALL RPKPHS4(LU, WVLPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" WVF")
          CALL RPKPHS4(LU, WVFPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  MV")
          CALL RPKPHS4(LU,  MVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL, 
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTLG=NTLD*IGND
          IBUF(3) = NC4TO8("  TG")
          CALL RPKPHS4(LU,  TGPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("THLQ")
          CALL RPKPHS4(LU,THLQPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("THIC")
          CALL RPKPHS4(LU,THICPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DPTH")
          CALL RPKPHS4(LU,DPTHPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" DRN")
          CALL RPKPHS4(LU, DRNPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SOCI")
          CALL RPKPHS4(LU,SOCIPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("TBAS")
          CALL RPKPHS4(LU,TBASPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SAND")
          CALL RPKPHS4(LU,SANDPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CLAY")
          CALL RPKPHS4(LU,CLAYPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ORGM")
          CALL RPKPHS4(LU,ORGMPAT,NTLG,IBUF,LONSL,NLAT,ILAT,LEV,LGT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("TPND")   
          CALL RPKPHS4(LU,TPNDPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ZPND")   
          CALL RPKPHS4(LU,ZPNDPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" TAV")   
          CALL RPKPHS4(LU, TAVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" QAV")   
          CALL RPKPHS4(LU, QAVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("WSNO")   
          CALL RPKPHS4(LU,WSNOPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)       
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" REF")   
          CALL RPKPHS4(LU, REFPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)        
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCSN")   
          CALL RPKPHS4(LU,BCSNPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FARE")   
          CALL RPKPHS4(LU,FAREPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTL4=NTLD*4
          IBUF(3) = NC4TO8("TSFS")   
          CALL RPKPHS4(LU,TSFSPAT,NTL4,IBUF,LONSL,NLAT,ILAT,LEV,LCT,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          if(itke.eq.1) then
          IBUF(3) = NC4TO8("TKEM")             
          CALL RPKPHS4(LU,TKEMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
         
          IBUF(3) = NC4TO8(" XLM")
          CALL RPKPHS4(LU, XLMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SVAR")
          CALL RPKPHS4(LU,SVARPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTKET=IM*ILEV
          IBUF(3) = NC4TO8("XLMT")
          CALL RPKPHS4(LU, XLMPAT,NTKET,IBUF,LONSL,NLAT,ILAT,LEV,LTKET,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
          endif

          IBUF(3) = NC4TO8("FLND")
          CALL RPKPHS4(LU,FLNDPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FLKR")
          CALL RPKPHS4(LU,FLKRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FLKU")
          CALL RPKPHS4(LU,FLKUPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LRIM")
          CALL RPKPHS4(LU,LRIMPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LRIN")
          CALL RPKPHS4(LU,LRINPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LUIM")
          CALL RPKPHS4(LU,LUIMPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LUIN")
          CALL RPKPHS4(LU,LUINPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BLAK")
          CALL RPKPHS4(LU,BLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HLAK")
          CALL RPKPHS4(LU,HLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LLAK")
          CALL RPKPHS4(LU,LLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LDMX")
          CALL RPKPHS4(LU,LDMXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LZIC")
          CALL RPKPHS4(LU,LZICPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#if defined (cslm)

          IBUF(3) = NC4TO8("DELU")
          CALL RPKPHS4(LU,DELUPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DTMP")
          CALL RPKPHS4(LU,DTMPPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EXPW")
          CALL RPKPHS4(LU,EXPWPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("GRED")
          CALL RPKPHS4(LU,GREDPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("NLKL")
          CALL RPKPHS4(LU,NLKLPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RHOM")
          CALL RPKPHS4(LU,RHOMPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("T0LK")
          CALL RPKPHS4(LU,T0LKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("TKEL")
          CALL RPKPHS4(LU,TKELPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          DO L=1,NLKLM
            LLAKE(L)=L
          ENDDO
          IBUF(3) = NC4TO8("TLAK")
          CALL RPKPHS4(LU,TLAKPAK,NLKLM,IBUF,LONSL,NLAT,ILAT,LEV,LLAKE,
     1                 GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#endif
#if defined (flake)

          IBUF(3) = NC4TO8("LSHP")
          CALL RPKPHS4(LU,LSHPPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LTAV")
          CALL RPKPHS4(LU,LTAVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LTIC")
          CALL RPKPHS4(LU,LTICPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LTMX")
          CALL RPKPHS4(LU,LTMXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LTSN")
          CALL RPKPHS4(LU,LTSNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LTWB")
          CALL RPKPHS4(LU,LTWBPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("LZSN")
          CALL RPKPHS4(LU,LZSNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#endif

          IBUF(3) = NC4TO8(" SNO")
          CALL RPKPHS4(LU, SNOPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EMIS")
          CALL RPKPHS4(LU,EMISPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  AN")
          CALL RPKPHS4(LU,  ANPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  TN")
          CALL RPKPHS4(LU,  TNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" REF")
          CALL RPKPHS4(LU, REFPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RHON")
          CALL RPKPHS4(LU,RHONPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCSN")
          CALL RPKPHS4(LU,BCSNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DEPB")
          CALL RPKPHS4(LU,DEPBPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("CSAL")
          CALL RPKPHS4(LU,CSALPAL, NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SALB")
          CALL RPKPHS4(LU,SALBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CSD")
          CALL RPKPHS4(LU, CSDPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CSF")
          CALL RPKPHS4(LU, CSFPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSDB")
          CALL RPKPHS4(LU, FSDBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSFB")
          CALL RPKPHS4(LU, FSFBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSSB")
          CALL RPKPHS4(LU, FSSBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CSDB")
          CALL RPKPHS4(LU, CSDBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CSFB")
          CALL RPKPHS4(LU, CSFBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSCB")
          CALL RPKPHS4(LU,FSSCBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("WRKA")
          CALL RPKPHS4(LU, WRKAPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("WRKB")
          CALL RPKPHS4(LU, WRKBPAL,NBS,IBUF,LONSL,NLAT,ILAT,LEV,LSW,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  OZ")
          CALL RPKPHS4(LU,  OZPAK,LEVOZ,IBUF,LONSL,NLAT,ILAT,LEV,LO,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" OZL")
          CALL RPKPHS4(LU,  OZPAL,LEVOZ,IBUF,LONSL,NLAT,ILAT,LEV,LO,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" O3C")
          CALL RPKPHS4(LU,O3CPAK,LEVOZC,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("O3CL")
          CALL RPKPHS4(LU,O3CPAL,LEVOZC,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CLDT")
          CALL RPKPHS4(LU,CLDTPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CLDO")
          CALL RPKPHS4(LU,CLDOPAL,1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          !--- Read the label at the current file pointer then reposition
          !--- the pointer at the start of this label
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=JBUF(3)
            GO TO 500
          ENDIF
          BACKSPACE (LU)

           IF (JBUF(3).NE.NC4TO8("CLDA")) THEN
             !--- If CLDA missing, set to CLDT
              CLDAPAL(:) = CLDTPAL(:)
           ELSE

              IBUF(3) = NC4TO8("CLDA")
              CALL RPKPHS4(LU,CLDAPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                     GLL, OK)
              IF (.NOT.OK )  THEN
                 IBUFBAD=IBUF(3)
                 GO TO 500
              ENDIF
           END IF

          IBUF(3) = NC4TO8(" TFX")
          CALL RPKPHS4(LU, TFXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" QFX")
          CALL RPKPHS4(LU, QFXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CHFX")
          CALL RPKPHS4(LU,CHFXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CQFX")
          CALL RPKPHS4(LU,CQFXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CBMF")
          CALL RPKPHS4(LU,CBMFPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" HRL")
          CALL RPKPHS4(LU, HRLPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" HRS")
          CALL RPKPHS4(LU, HRSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CLD")
          CALL RPKPHS4(LU, CLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("TACN")
          CALL RPKPHS4(LU,TACNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  RH")
          CALL RPKPHS4(LU,  RHPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CLW")
          CALL RPKPHS4(LU, CLWPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CIC")
          CALL RPKPHS4(LU, CICPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CVAR")
          CALL RPKPHS4(LU,CVARPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CVMC")
          CALL RPKPHS4(LU,CVMCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CVSG")
          CALL RPKPHS4(LU,CVSGPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ALMX")
          CALL RPKPHS4(LU,ALMXPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ALMC")
          CALL RPKPHS4(LU,ALMCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EOST")
          CALL RPKPHS4(LU,EOSTPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OSTL")
          CALL RPKPHS4(LU,EOSTPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
C
          IBUF(3) = NC4TO8("ESCV")
          CALL RPKPHS4(LU,ESCVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EHCV")
          CALL RPKPHS4(LU,EHCVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ESEV")
          CALL RPKPHS4(LU,ESEVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
          IBUF(3) = NC4TO8("EHEV")
          CALL RPKPHS4(LU,EHEVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

#if defined transient_aerosol_emissions

          IBUF(3) = NC4TO8("EWAL")
          CALL RPKPHS4(LU,FBBCPAK,LEVWF,IBUF,LONSL,NLAT,ILAT,LEV,LF,GLL,
     1               OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FWAL")
          CALL RPKPHS4(LU,FBBCPAL,LEVWF,IBUF,LONSL,NLAT,ILAT,LEV,LF,GLL,
     1               OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EAIR")
          CALL RPKPHS4(LU,FAIRPAK,LEVAIR,IBUF,LONSL,NLAT,ILAT,LEV,LAIR,
     1               GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FAIR")
          CALL RPKPHS4(LU,FAIRPAL,LEVAIR,IBUF,LONSL,NLAT,ILAT,LEV,LAIR,
     1               GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#if defined emists

          IBUF(3) = NC4TO8("SAIR")
          CALL RPKPHS4(LU,SAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSFC")
          CALL RPKPHS4(LU,SSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SBIO")
          CALL RPKPHS4(LU,SBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSHI")
          CALL RPKPHS4(LU,SSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("SSTK")
          CALL RPKPHS4(LU,SSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SFIR")
          CALL RPKPHS4(LU,SFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SAIP")
          CALL RPKPHS4(LU,SAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSFP")
          CALL RPKPHS4(LU,SSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SBIP")
          CALL RPKPHS4(LU,SBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSHP")
          CALL RPKPHS4(LU,SSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("SSTP")
          CALL RPKPHS4(LU,SSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SFIP")
          CALL RPKPHS4(LU,SFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OAIR")
          CALL RPKPHS4(LU,OAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OSFC")
          CALL RPKPHS4(LU,OSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OBIO")
          CALL RPKPHS4(LU,OBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OSHI")
          CALL RPKPHS4(LU,OSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("OSTK")
          CALL RPKPHS4(LU,OSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OFIR")
          CALL RPKPHS4(LU,OFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OAIP")
          CALL RPKPHS4(LU,OAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OSFP")
          CALL RPKPHS4(LU,OSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OBIP")
          CALL RPKPHS4(LU,OBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OSPP")
          CALL RPKPHS4(LU,OSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("OSTP")
          CALL RPKPHS4(LU,OSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OFIP")
          CALL RPKPHS4(LU,OFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BAIR")
          CALL RPKPHS4(LU,BAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BSFC")
          CALL RPKPHS4(LU,BSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BBIO")
          CALL RPKPHS4(LU,BBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BSHI")
          CALL RPKPHS4(LU,BSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("BSTK")
          CALL RPKPHS4(LU,BSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BFIR")
          CALL RPKPHS4(LU,BFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BAIP")
          CALL RPKPHS4(LU,BAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BSFP")
          CALL RPKPHS4(LU,BSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BBIP")
          CALL RPKPHS4(LU,BBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BSPP")
          CALL RPKPHS4(LU,BSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("BSTP")
          CALL RPKPHS4(LU,BSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BFIP")
          CALL RPKPHS4(LU,BFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#endif
#endif
#if (defined (pla) && defined (pfrc))
          CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=LWRK(3)
            GO TO 500
          ENDIF
          BACKSPACE (LU)
          IF (LWRK(3).NE.NC4TO8("BCDK")) THEN
              WRITE(6,*) 'RSTARTH: PLA VARIABLES not in restart file.'
              WRITE(6,*) 'Setting to zero.'
              BCDPFPAK=0.
              BCDPFPAL=0.
              AMLDFPAK=0.
              AMLDFPAL=0.
              REAMFPAK=0.
              REAMFPAL=0.
              VEAMFPAK=0.
              VEAMFPAL=0.
              FR1FPAK =0.
              FR1FPAL =0.
              FR2FPAK =0.
              FR2FPAL =0.
              SSLDFPAK=0.
              SSLDFPAL=0.
              RESSFPAK=0.
              RESSFPAL=0.
              VESSFPAK=0.
              VESSFPAL=0.
              DSLDFPAK=0.
              DSLDFPAL=0.
              REDSFPAK=0.
              REDSFPAL=0.
              VEDSFPAK=0.
              VEDSFPAL=0.
              BCLDFPAK=0.
              BCLDFPAL=0.
              REBCFPAK=0.
              REBCFPAL=0.
              VEBCFPAK=0.
              VEBCFPAL=0.
              OCLDFPAK=0.
              OCLDFPAL=0.
              REOCFPAK=0.
              REOCFPAL=0.
              VEOCFPAK=0.
              VEOCFPAL=0.
              ZCDNFPAK=0.
              ZCDNFPAL=0.
              BCICFPAK=0.
              BCICFPAL=0.
              GOTO 601
          ENDIF

          IBUF(3) = NC4TO8("BCDK")
          CALL RPKPHS4(LU,BCDPFPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCDL")
          CALL RPKPHS4(LU,BCDPFPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("AMLK")
          CALL RPKPHS4(LU,AMLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("AMLL")
          CALL RPKPHS4(LU,AMLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RAMK")
          CALL RPKPHS4(LU,REAMFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RAML")
          CALL RPKPHS4(LU,REAMFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VAMK")
          CALL RPKPHS4(LU,VEAMFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VAML")
          CALL RPKPHS4(LU,VEAMFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FR1K")
          CALL RPKPHS4(LU,FR1FPAK ,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FR1L")
          CALL RPKPHS4(LU,FR1FPAL ,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FR2K")
          CALL RPKPHS4(LU,FR2FPAK ,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FR2L")
          CALL RPKPHS4(LU,FR2FPAL ,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSLK")
          CALL RPKPHS4(LU,SSLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SSLL")
          CALL RPKPHS4(LU,SSLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RSSK")
          CALL RPKPHS4(LU,RESSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RSSL")
          CALL RPKPHS4(LU,RESSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VSSK")
          CALL RPKPHS4(LU,VESSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VSSL")
          CALL RPKPHS4(LU,VESSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DSLK")
          CALL RPKPHS4(LU,DSLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DSLL")
          CALL RPKPHS4(LU,DSLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RDSK")
          CALL RPKPHS4(LU,REDSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RDSL")
          CALL RPKPHS4(LU,REDSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VDSK")
          CALL RPKPHS4(LU,VEDSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VDSL")
          CALL RPKPHS4(LU,VEDSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCLK")
          CALL RPKPHS4(LU,BCLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCLL")
          CALL RPKPHS4(LU,BCLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RBCK")
          CALL RPKPHS4(LU,REBCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RBCL")
          CALL RPKPHS4(LU,REBCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VBCK")
          CALL RPKPHS4(LU,VEBCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VBCL")
          CALL RPKPHS4(LU,VEBCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OCLK")
          CALL RPKPHS4(LU,OCLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OCLL")
          CALL RPKPHS4(LU,OCLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ROCK")
          CALL RPKPHS4(LU,REOCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ROCL")
          CALL RPKPHS4(LU,REOCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VOCK")
          CALL RPKPHS4(LU,VEOCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VOCL")
          CALL RPKPHS4(LU,VEOCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CDNK")
          CALL RPKPHS4(LU,ZCDNFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CDNL")
          CALL RPKPHS4(LU,ZCDNFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCIK")
          CALL RPKPHS4(LU,BCICFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCIL")
          CALL RPKPHS4(LU,BCICFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 601      CONTINUE
#endif


          IBUF(3) = NC4TO8("  SD")
          CALL RPKPHS4(LU, ENVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" GAM")
          CALL RPKPHS4(LU, GAMPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" PSI")
          CALL RPKPHS4(LU, PSIPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ALPH")
          CALL RPKPHS4(LU,ALPHPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DELT")
          CALL RPKPHS4(LU,DELTPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SIGX")
          CALL RPKPHS4(LU,SIGXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EDMS")
          CALL RPKPHS4(LU,EDMSPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DMSO")
          CALL RPKPHS4(LU,DMSOPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("EDML")
          CALL RPKPHS4(LU,EDMSPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DMSL")
          CALL RPKPHS4(LU,DMSOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  OH")
          CALL RPKPHS4(LU,  OHPAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("H2O2")
          CALL RPKPHS4(LU,H2O2PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  O3")
          CALL RPKPHS4(LU,  O3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" NO3")
          CALL RPKPHS4(LU, NO3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HNO3")
          CALL RPKPHS4(LU,HNO3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" NH3")
          CALL RPKPHS4(LU, NH3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" NH4")
          CALL RPKPHS4(LU, NH4PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" OHL")
          CALL RPKPHS4(LU,  OHPAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("H2OL")
          CALL RPKPHS4(LU,H2O2PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" O3L")
          CALL RPKPHS4(LU,  O3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("NO3L")
          CALL RPKPHS4(LU, NO3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HNOL")
          CALL RPKPHS4(LU,HNO3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("NH3L")
          CALL RPKPHS4(LU, NH3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("NH4L")
          CALL RPKPHS4(LU, NH4PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,LEV,LX,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SCLF")
          CALL RPKPHS4(LU,SCLFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SCDN")
          CALL RPKPHS4(LU,SCDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("SLWC")
          CALL RPKPHS4(LU,SLWCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("  GT")
          CALL RPKPHS4(LU,  GTPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" GTA")
          CALL RPKPHS4(LU, GTAPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" SIC")
          CALL RPKPHS4(LU, SICPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSO")
          CALL RPKPHS4(LU, FSOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8(" CSZ")
          CALL RPKPHS4(LU, CSZPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("PBLH")
          CALL RPKPHS4(LU,PBLHPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSG")
          CALL RPKPHS4(LU, FSGPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSD")
          CALL RPKPHS4(LU, FSDPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSF")
          CALL RPKPHS4(LU, FSFPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSV")
          CALL RPKPHS4(LU, FSVPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSI")
          CALL RPKPHS4(LU, FSIPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSR")
          CALL RPKPHS4(LU, FSRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSRC")
          CALL RPKPHS4(LU,FSRCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FDL")
          CALL RPKPHS4(LU, FDLPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FDLC")
          CALL RPKPHS4(LU,FDLCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FLG")
          CALL RPKPHS4(LU, FLGPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSLO")
          CALL RPKPHS4(LU,FSLOPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FLAM")
          CALL RPKPHS4(LU,FLAMPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSAM")
          CALL RPKPHS4(LU,FSAMPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

           IBUF(3) = NC4TO8("FLAN")
          CALL RPKPHS4(LU,FLANPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSAN")
          CALL RPKPHS4(LU,FSANPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" PAR")
          CALL RPKPHS4(LU, PARPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" OLR")
          CALL RPKPHS4(LU, OLRPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OLRC")
          CALL RPKPHS4(LU,OLRCPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
  
          IBUF(3) = NC4TO8(" CSB")
          CALL RPKPHS4(LU, CSBPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK) 
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
  
          IBUF(3) = NC4TO8(" CLB")
          CALL RPKPHS4(LU, CLBPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK) 
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("GICN")
          CALL RPKPHS4(LU,GICNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SICN")
          CALL RPKPHS4(LU,SICNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CLWT")
          CALL RPKPHS4(LU,CLWTPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CICT")
          CALL RPKPHS4(LU,CICTPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("STMX")
          CALL RPKPHS4(LU,STMXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("STMN")
          CALL RPKPHS4(LU,STMNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SRHN")
          CALL RPKPHS4(LU,SRHNPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SRHX")
          CALL RPKPHS4(LU,SRHXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" SWX")
          CALL RPKPHS4(LU, SWXPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SWXU")
          CALL RPKPHS4(LU,SWXUPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SWXV")
          CALL RPKPHS4(LU,SWXVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("PHIS")
          CALL RPKPHS4(LU,PHISPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("PBLT")
          CALL RPKPHS4(LU,PBLTPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" TCV")
          CALL RPKPHS4(LU, TCVPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" VER")
          CALL RPKPHS4(LU,OMETPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" DET")
          CALL RPKPHS4(LU,ZDETPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("WTAB")   
          CALL RPKPHS4(LU,WTABPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LG,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
C
C         * Read the label at the current file pointer then reposition the
C         * pointer at the start of this label. 
C
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) GO TO 500
          BACKSPACE (LU)
          IF (JBUF(3).NE.NC4TO8(" CLB")) THEN
            DO M=1,IM
              CLBPAT (:,M) = CLBPAL(:)
              CSBPAT (:,M) = CSBPAL(:)
              CSDPAT (:,M) = CSDPAL(:)
              CSFPAT (:,M) = CSFPAL (:)
              FDLPAT (:,M) = FDLPAL (:)
              FDLCPAT(:,M) = FDLCPAL(:)
              FLGPAT (:,M) = FLGPAL (:)
              FSDPAT (:,M) = FSDPAL (:)
              FSFPAT (:,M) = FSFPAL (:)
              FSGPAT (:,M) = FSGPAL (:)
              FSIPAT (:,M) = FSIPAL (:)
              FSVPAT (:,M) = FSVPAL (:)
              PARPAT (:,M) = PARPAL (:)
C
              DO L=1,NBS
                FSDBPAT (:,M,L) = FSDBPAL (:,L)
                FSFBPAT (:,M,L) = FSFBPAL (:,L)
                FSSBPAT (:,M,L) = FSSBPAL (:,L)
                CSDBPAT (:,M,L) = CSDBPAL (:,L)
                CSFBPAT (:,M,L) = CSFBPAL (:,L)
                FSSCBPAT(:,M,L) = FSSCBPAL(:,L)
              ENDDO
            ENDDO
            GO TO 430
          ELSE

          IBUF(3) = NC4TO8(" CLB")
          CALL RPKPHS4(LU, CLBPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LLWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CSB")
          CALL RPKPHS4(LU, CSBPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CSD")
          CALL RPKPHS4(LU, CSDPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" CSF")
          CALL RPKPHS4(LU, CSFPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FDL")
          CALL RPKPHS4(LU, FDLPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LLWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FDLC")
          CALL RPKPHS4(LU,FDLCPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LLWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FLG")
          CALL RPKPHS4(LU, FLGPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LLWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSD")
          CALL RPKPHS4(LU, FSDPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSF")
          CALL RPKPHS4(LU, FSFPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSG")
          CALL RPKPHS4(LU, FSGPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSI")
          CALL RPKPHS4(LU, FSIPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FSV")
          CALL RPKPHS4(LU, FSVPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" PAR")
          CALL RPKPHS4(LU, PARPAT,  IM,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTBS=IM*NBS
          IBUF(3) = NC4TO8("FSDB")
          CALL RPKPHS4(LU,FSDBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSFB")
          CALL RPKPHS4(LU,FSFBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSSB")
          CALL RPKPHS4(LU,FSSBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CSDB")
          CALL RPKPHS4(LU,CSDBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CSFB")
          CALL RPKPHS4(LU,CSFBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("FSCB")
          CALL RPKPHS4(LU,FSSCBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LSWT,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
          ENDIF
  430 CONTINUE


          DO N=1,NTRAC
            CALL NAME2(NAM,'SF',N)
#if defined(pla)
            CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
            IF(KK.GE.0) THEN
              IBUFBAD=LWRK(3)
              GO TO 500
            ENDIF
            BACKSPACE (LU)
            IF (LWRK(3).NE.NAM) THEN
              WRITE(6,*) 'RSTARTH: SF',N,' not in restart file.'
              WRITE(6,*) 'Setting to zero.'
              SFRCPAL(:,:,:)=0.
              GOTO 803
            ENDIF
#endif
            IBUF(3)=NAM
            CALL RPKPHS4(LU,SFRCPAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO
  803     CONTINUE

          IBUF(3) = NC4TO8(" CCV")
          CALL RPKPHS4(LU,CLCVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          !--- Read the label at the current file pointer then reposition
          !--- the pointer at the start of this label
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=JBUF(3)
            GO TO 500
          ENDIF
          BACKSPACE (LU)

          IF (JBUF(3).NE.NC4TO8("ECO2")) THEN
            !--- If ECO2 is missing from the restart then 
            !--- all 2 fields associated with CO2 emissions
            !--- are missing. Copy the PAL array into the PAK
            !--- array (ie the PAL arrays only is read in Section 0
            ! since KOUNT.ne.0).
            ECO2PAK(:)=ECO2PAL(:)
          ELSE
            !--- Otherwise read the 2 fields from the restart as usual.

           IBUF(3) = NC4TO8("ECO2")
           CALL RPKPHS4(LU,ECO2PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                  GLL, OK)
           IF (.NOT.OK )  THEN
             IBUFBAD=IBUF(3)
             GO TO 500
           ENDIF

           IBUF(3) = NC4TO8("ECOL")
           CALL RPKPHS4(LU,ECO2PAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                  GLL, OK)
           IF (.NOT.OK )  THEN
             IBUFBAD=IBUF(3)
             GO TO 500
           ENDIF

          ENDIF ! JBUF

          IBUF(3) = NC4TO8("QWF0")
          CALL RPKPHS4(LU,QWF0PAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("QWFM")
          CALL RPKPHS4(LU,QWFMPAL,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" PWM")
          CALL RPKPHS4(LU,PWATPAM,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" QHM")
          CALL RPKPHS4(LU,QTPHPAM,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" QFM")
          CALL RPKPHS4(LU,QTPFPAM,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" QTM")
          CALL RPKPHS4(LU,QTPTPAM,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("SPOT")                                     
          CALL RPKPHS4(LU,SPOTPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST01")                                     
          CALL RPKPHS4(LU,ST01PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST02")                                     
          CALL RPKPHS4(LU,ST02PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST03")                                     
          CALL RPKPHS4(LU,ST03PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST04")                                     
          CALL RPKPHS4(LU,ST04PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST06")                                     
          CALL RPKPHS4(LU,ST06PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF                                                         

          IBUF(3) = NC4TO8("ST13")                                     
          CALL RPKPHS4(LU,ST13PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST14")                                     
          CALL RPKPHS4(LU,ST14PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST15")                                     
          CALL RPKPHS4(LU,ST15PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 

          IBUF(3) = NC4TO8("ST16")                                     
          CALL RPKPHS4(LU,ST16PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF 
          IBUF(3) = NC4TO8("ST17")                                     
          CALL RPKPHS4(LU,ST17PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK)                                                
          IF (.NOT.OK )  THEN                                                
            IBUFBAD=IBUF(3)                                                    
            GO TO 500  
          ENDIF

          IBUF(3) = NC4TO8("SUZ0")         
          CALL RPKPHS4(LU,SUZ0PAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL, 
     1                 OK)   
          IF (.NOT.OK )  THEN  
            IBUFBAD=IBUF(3)   
            GO TO 500  
          ENDIF    

          IBUF(3) = NC4TO8("UZ0L")    
          CALL RPKPHS4(LU,SUZ0PAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK) 
          IF (.NOT.OK )  THEN  
            IBUFBAD=IBUF(3)  
            GO TO 500
          ENDIF 

          IBUF(3) = NC4TO8("SLAI")         
          CALL RPKPHS4(LU,PDSFPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL, 
     1                 OK)   
          IF (.NOT.OK )  THEN  
            IBUFBAD=IBUF(3)   
            GO TO 500  
          ENDIF

          IBUF(3) = NC4TO8("LAIL")    
          CALL RPKPHS4(LU,PDSFPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,   
     1                 OK) 
          IF (.NOT.OK )  THEN  
            IBUFBAD=IBUF(3)  
            GO TO 500
          ENDIF
C
C         * TRACER FIELDS.
C
          DO N=1,NTRAC

             CALL NAME2(NAM,'XS',N)
#if defined(pla)
             CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
             IF(KK.GE.0) THEN
               IBUFBAD=LWRK(3)
               GO TO 500
             ENDIF
             BACKSPACE (LU)
             IF (LWRK(3).NE.NAM) THEN
               WRITE(6,*) 'RSTARTH: XS',N,' not in restart file.'
               WRITE(6,*) 'Setting to zero.'
               XSFXPAK(:,:)=0.
               XSFXPAL(:,:)=0.
               XTVIPAM(:,:)=0.
               XTPHPAM(:,:)=0.
               XTPFPAM(:,:)=0.
               XTPTPAM(:,:)=0.
               XWF0PAL(:,:,:)=0.
               XWFMPAL(:,:,:)=0.
               WRITE(6,*) 'Resetting tracer mass conservation.'
               XSRCRAT(:)=1. 
               XSRCRM1(:)=1.
               XPP    (:)=0.
               XP0    (:)=0.
               XPM    (:)=0.
               TFICXM (:)=0.
               XSRC0  (:)=1.
               XSRCM  (:)=1.
               XSCL0  (:)=1.
               XSCLM  (:)=1.
               GOTO 805
             ENDIF
#endif
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XSFXPAK(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'XT',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XSFXPAL(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'VM',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XTVIPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'VH',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XTPHPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'VF',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XTPFPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'VT',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XTPTPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'W0',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XWF0PAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             CALL NAME2(NAM,'WM',N)
             IBUF(3)=NAM
             CALL RPKPHS4(LU,XWFMPAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                    LEV,LH,GLL,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

          ENDDO
  805 CONTINUE
C
C         * TRACER FLUX CORRECTIONS
C
#if defined carbon
          N=1
          CALL NAME2(NAM,'XC',N)
          CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=LWRK(3)
            GO TO 500
          ENDIF
          CALL PRTLAB(IBUF)
          BACKSPACE (LU)
          IF (LWRK(3).NE.NAM) THEN
            WRITE(6,*) 'RSTARTH: XC',N,' not in restart file.'
            WRITE(6,*) 'Setting to zero.'
            XSFXT(:)=0.
            XSFXTC(:)=0.
            XTVIT0(:)=0.
            XTVIT(:)=0.
            XSFXCORR(:)=0.
            GOTO 806
          ENDIF
          DO N=1,NTRAC
             CALL NAME2(NAM,'XC',N)
             IBUF(3)=NAM
             CALL GETFLD2(LU,XSFXW,-1,-1,NAM,1,IBUF,MX,OK)
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF
#if !defined(specified_co2) && !defined(specified_anncycle_co2_lowlev)
             !--- Use these records from restart files only in free-CO2 runs
             XSFXT(N)=XSFXW8(1)    ! CURRENT FLUX
             XSFXTC(N)=XSFXW8(2)   ! CUMULATIVE FLUX
             XTVIT0(N)=XSFXW8(3)   ! INITIAL BURDEN
             XTVIT(N)=XSFXW8(4)    ! CURRENT BURDEN
             XSFXCORR(N)=XSFXW8(5) ! FLUX CORRECTION
#else
             XSFXT(N)=0.
             XSFXTC(N)=0.
             XTVIT0(N)=0.
             XTVIT(N)=0.
             XSFXCORR(N)=0.
#endif
             IF (MYNODE.EQ.0) THEN
               WRITE(6,'(A,I2,5(A,E22.15))')'N=',N,
     &            ' XSFXT=',XSFXT(N),
     &            ' XSFXTC=',XSFXTC(N),
     &            ' XTVIT0=',XTVIT0(N),
     &            ' XTVIT=',XTVIT(N),
     &            ' XSFXCORR=',XSFXCORR(N)
             ENDIF
          ENDDO
  806 CONTINUE
#endif

#if defined explvol
C
          !--- Read the label at the current file pointer then reposition
          !--- the pointer at the start of this label
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=JBUF(3)
            GO TO 500
          ENDIF
          BACKSPACE (LU)

          IF (IVTAU .EQ. 1) THEN ! Sato-like data
             
           IF (JBUF(3).NE.NC4TO8("VTAU")) THEN
             !--- If VTAU is missing from the restart then 
             !--- all 4 fields associated with "%df explvol"
             !--- are missing and the fields created in Section 0
             !--- of the model are used!
           ELSE
             !--- Otherwise read the 4 fields from the restart as usual.

            IBUF(3) = NC4TO8("VTAU")
            CALL RPKPHS4(LU,VTAUPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("VTAL")
            CALL RPKPHS4(LU,VTAUPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("TROP")
            CALL RPKPHS4(LU,TROPPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("TROL")
            CALL RPKPHS4(LU,TROPPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
            ENDIF
           ENDIF ! JBUF
          ELSEIF (IVTAU .EQ. 2) THEN ! ETHZ data
           IF (JBUF(3).NE.NC4TO8("SWE1")) THEN
             !--- If SWE1 is missing from the restart then
             !--- all fields associated with "%df explvol"
             !--- and IVTAU=2 are missing and the fields 
             !--- created in Section 0 of the model are used!
             
             ! To avoid problems set the "pak" arrays to the "pal" arrays.

                SW_EXT_SA_PAK(:,:,:) = SW_EXT_SA_PAL(:,:,:)
                SW_SSA_SA_PAK(:,:,:) = SW_SSA_SA_PAL(:,:,:)
                SW_G_SA_PAK(:,:,:)   = SW_G_SA_PAL(:,:,:)

                LW_EXT_SA_PAK(:,:,:) = LW_EXT_SA_PAL(:,:,:)
                LW_SSA_SA_PAK(:,:,:) = LW_SSA_SA_PAL(:,:,:)
                LW_G_SA_PAK(:,:,:)   = LW_G_SA_PAL(:,:,:)

                W055_EXT_SA_PAK(:,:) = W055_EXT_SA_PAL(:,:)
                W110_EXT_SA_PAK(:,:) = W110_EXT_SA_PAL(:,:)
                PRESSURE_SA_PAK(:,:) = PRESSURE_SA_PAL(:,:)

                TROPPAK(:)           = TROPPAL(:)
           ELSE

! Read zonal fields
            CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSZ+1,NLAT,
     1                  KHEM,0)

            DO IB = 1, NBS

             WRITE(VNAM,'(A3,I1)') "SWE",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   SW_EXT_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_EXT_SA_PAK(IJ,IZ,IB) = SW_EXT_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "SLE",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   SW_EXT_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_EXT_SA_PAL(IJ,IZ,IB) = SW_EXT_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "SWS",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   SW_SSA_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_SSA_SA_PAK(IJ,IZ,IB) = SW_SSA_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "SLS",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1               
                   SW_SSA_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_SSA_SA_PAL(IJ,IZ,IB) = SW_SSA_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "SWG",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1               
                   SW_G_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_G_SA_PAK(IJ,IZ,IB) = SW_G_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "SLG",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1               
                   SW_G_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               SW_G_SA_PAL(IJ,IZ,IB) = SW_G_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

            END DO ! IB

            DO IB = 1, NBL

             WRITE(VNAM,'(A3,I1)') "LWE",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1               
                   LW_EXT_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_EXT_SA_PAK(IJ,IZ,IB) = LW_EXT_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "LLE",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                  LW_EXT_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_EXT_SA_PAL(IJ,IZ,IB) = LW_EXT_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "LWS",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   LW_SSA_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_SSA_SA_PAK(IJ,IZ,IB) = LW_SSA_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "LLS",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   LW_SSA_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_SSA_SA_PAL(IJ,IZ,IB) = LW_SSA_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "LWG",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   LW_G_SA_PAK(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_G_SA_PAK(IJ,IZ,IB) = LW_G_SA_PAK(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

             WRITE(VNAM,'(A3,I1)') "LLG",IB
             IBUF(3) =  NC4TO8(VNAM)
             CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                    NLAT,ILAT,LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   LW_G_SA_PAL(IJ,IZ,IB) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               LW_G_SA_PAL(IJ,IZ,IB) = LW_G_SA_PAL(1,IZ,IB)
             END DO ! IZ
             IF (.NOT.OK )  THEN
               IBUFBAD=IBUF(3)
               GO TO 500
             ENDIF

            END DO ! IB

            IBUF(3) = NC4TO8("W055")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   W055_EXT_SA_PAK(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               W055_EXT_SA_PAK(IJ,IZ) = W055_EXT_SA_PAK(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("WL55")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   W055_EXT_SA_PAL(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               W055_EXT_SA_PAL(IJ,IZ) = W055_EXT_SA_PAL(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
 
            IBUF(3) = NC4TO8("W110")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   W110_EXT_SA_PAK(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               W110_EXT_SA_PAK(IJ,IZ) = W110_EXT_SA_PAK(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("WL11")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   W110_EXT_SA_PAL(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               W110_EXT_SA_PAL(IJ,IZ) = W110_EXT_SA_PAL(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
            
            IBUF(3) = NC4TO8("PRSP")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   PRESSURE_SA_PAK(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               PRESSURE_SA_PAK(IJ,IZ) = PRESSURE_SA_PAK(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("PRSL")
            CALL RPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                   LEV,LSA,GLL,OK)
             DO IZ = 1, LEVSA
               IJ = 0
               DO J = 1, NLAT
                 DO I = 1, LONSL
                   IJ = IJ + 1
                   PRESSURE_SA_PAL(IJ,IZ) = SA_DATA(J,IZ)
                 END DO ! I
               END DO ! J
               IJ = IJ + 1
               PRESSURE_SA_PAL(IJ,IZ) = PRESSURE_SA_PAL(1,IZ)
             END DO ! IZ
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

! Read grid fields
            CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,
     1                  KHEM,0)

            IBUF(3) = NC4TO8("TROP")
            CALL RPKPHS4(LU,TROPPAK,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("TROL")
            CALL RPKPHS4(LU,TROPPAL,   1,IBUF,LONSL,NLAT,ILAT,LEV,LH,
     1                   GLL, OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

           END IF ! JBUF
          ENDIF ! IVTAU
#endif

#if (defined(pla) && defined(pam))
          CALL FBUFFIN (-LU,LWRK,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=LWRK(3)
            GO TO 500
          ENDIF
          BACKSPACE (LU)
          IF (LWRK(3).NE.NC4TO8("SSLD")) THEN
              WRITE(6,*) 'RSTARTH: PLA VARIABLES not in restart file.'
              WRITE(6,*) 'Setting to zero.'
              SSLDPAK=0.
              RESSPAK=0.
              VESSPAK=0.
              DSLDPAK=0.
              REDSPAK=0.
              VEDSPAK=0.
              BCLDPAK=0.
              REBCPAK=0.
              VEBCPAK=0.
              OCLDPAK=0.
              REOCPAK=0.
              VEOCPAK=0.
              AMLDPAK=0.
              REAMPAK=0.
              VEAMPAK=0.
              FR1PAK =0.
              FR2PAK =0.
              ZCDNPAK=0.
              BCICPAK=0.
              OEDNPAK=YNA
              OERCPAK=YNA
              OIDNPAK=YNA
              OIRCPAK=YNA
              SVVBPAK=0.
              PSVVPAK=YNA
              QGVBPAK=0.
              QDVBPAK=0.
              OGVBPAK=0.
              PNVBPAK=0.
              QNVBPAK=0.
              ONVBPAK=0.
              PSVBPAK=0.
              QSVBPAK=0.
              OSVBPAK=0.
              SVMBPAK=0.
              QGMBPAK=0.
              QDMBPAK=0.
              OGMBPAK=0.
              SVCBPAK=0.
              QGCBPAK=0.
              QDCBPAK=0.
              OGCBPAK=0.
              PNMBPAK=0.
              QNMBPAK=0.
              ONMBPAK=0.
              PNCBPAK=0.
              QNCBPAK=0.
              ONCBPAK=0.
              PSMBPAK=0.
              QSMBPAK=0.
              OSMBPAK=0.
              PSCBPAK=0.
              QSCBPAK=0.
              OSCBPAK=0.
              DEVBPAK=0.
              PDEVPAK=YNA
              DEMBPAK=0.
              DECBPAK=0.
              DIVBPAK=0.
              PDIVPAK=YNA
              DIMBPAK=0.
              DICBPAK=0.
              REVBPAK=YNA
              PREVPAK=YNA
              REMBPAK=0.
              RECBPAK=0.
              RIVBPAK=YNA
              PRIVPAK=YNA
              RIMBPAK=0.
              RICBPAK=0.
#if defined radforce
              SULIPAK=0.
              RSUIPAK=0.
              VSUIPAK=0.
              F1SUPAK=0.
              F2SUPAK=0.
              BCLIPAK=0.
              RBCIPAK=0.
              VBCIPAK=0.
              F1BCPAK=0.
              F2BCPAK=0.
              OCLIPAK=0.
              ROCIPAK=0.
              VOCIPAK=0.
              F1OCPAK=0.
              F2OCPAK=0. 
#endif
              GOTO 701
          END IF
          IBUF(3) = NC4TO8("SSLD")
          CALL RPKPHS4(LU,SSLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RESS")
          CALL RPKPHS4(LU,RESSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VESS")
          CALL RPKPHS4(LU,VESSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("DSLD")
          CALL RPKPHS4(LU,DSLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("REDS")
          CALL RPKPHS4(LU,REDSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VEDS")
          CALL RPKPHS4(LU,VEDSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCLD")
          CALL RPKPHS4(LU,BCLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("REBC")
          CALL RPKPHS4(LU,REBCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VEBC")
          CALL RPKPHS4(LU,VEBCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OCLD")
          CALL RPKPHS4(LU,OCLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("REOC")
          CALL RPKPHS4(LU,REOCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VEOC")
          CALL RPKPHS4(LU,VEOCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("AMLD")
          CALL RPKPHS4(LU,AMLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("REAM")
          CALL RPKPHS4(LU,REAMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VEAM")
          CALL RPKPHS4(LU,VEAMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FR1")
          CALL RPKPHS4(LU, FR1PAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8(" FR2")
          CALL RPKPHS4(LU, FR2PAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ZCDN")
          CALL RPKPHS4(LU,ZCDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCIC")
          CALL RPKPHS4(LU,BCICPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          INDT=0
          DO IND=1,KEXTT
            INDT=INDT+1
            CALL NAME2(NAM,'OE',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OEDNPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            INDT=INDT+1
            CALL NAME2(NAM,'OE',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OERCPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO

          IBUF(3) = NC4TO8("OI01")
          CALL RPKPHS4(LU,OIDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OI02")
          CALL RPKPHS4(LU,OIRCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("S100")
          CALL RPKPHS4(LU,SVVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("S101")
          CALL RPKPHS4(LU,PSVVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          IBUF(3) = NC4TO8("G100")
          CALL RPKPHS4(LU,QGVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("D100")
          CALL RPKPHS4(LU,QDVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("H100")
          CALL RPKPHS4(LU,OGVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          DO ISI=1,ISAINTT
            CALL NAME2(NAM,'P1',ISI)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PNVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q1',ISI)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QNVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O1',ISI)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,ONVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO

          INDT=0
          DO K=1,KINTT
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P2',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q2',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O2',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO
          ENDDO

          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            CALL NAME2(NAM,'S2',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,SVMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'G2',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QGMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'D2',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QDMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'H2',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OGMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'S3',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,SVCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'G3',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QGCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'D3',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QDCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'H3',IND)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OGCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO

          INDT=0
          DO I=1,NRMFLDL
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P3',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PNMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q3',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QNMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O3',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,ONMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'P4',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PNCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q4',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QNCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O4',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,ONCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO
          ENDDO

          INDT=0
          DO I=1,NRMFLDL
          DO K=1,KINTT
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P5',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q5',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O5',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'P6',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'Q6',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,QSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            CALL NAME2(NAM,'O6',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,OSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                              ILAT,LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO
          ENDDO
          ENDDO

          INDT=0
          DO KX=1,KEXTT
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,DEVBPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                  LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PDEVPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                  LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
 
            NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
            DO IND=1,NRMFLDL
              INDT=INDT+1
              CALL NAME3(NAM,'D',INDT)
              IBUF(3) = NAM
              CALL RPKPHS4(LU,DEMBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                             ILAT,LEV,LH,GLL,OK)
              IF (.NOT.OK )  THEN
                IBUFBAD=IBUF(3)
                GO TO 500
              ENDIF

              INDT=INDT+1
              CALL NAME3(NAM,'D',INDT)
              IBUF(3) = NAM
              CALL RPKPHS4(LU,DECBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                             ILAT,LEV,LH,GLL,OK)
              IF (.NOT.OK )  THEN
                IBUFBAD=IBUF(3)
                GO TO 500
              ENDIF
            ENDDO
          ENDDO

          INDT=INDT+1
          CALL NAME3(NAM,'D',INDT)
          IBUF(3) = NAM
          CALL RPKPHS4(LU,DIVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          INDT=INDT+1
          CALL NAME3(NAM,'D',INDT)
          IBUF(3) = NAM
          CALL RPKPHS4(LU,PDIVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,DIMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,DICBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO

          INDT=0
          DO KX=1,KEXTT
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,REVBPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                  LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,PREVPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                  LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
 
            NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
            DO IND=1,NRMFLDL
              INDT=INDT+1
              CALL NAME3(NAM,'R',INDT)
              IBUF(3) = NAM
              CALL RPKPHS4(LU,REMBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                             ILAT,LEV,LH,GLL,OK)
              IF (.NOT.OK )  THEN
                IBUFBAD=IBUF(3)
                GO TO 500
              ENDIF

              INDT=INDT+1
              CALL NAME3(NAM,'R',INDT)
              IBUF(3) = NAM
              CALL RPKPHS4(LU,RECBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                             ILAT,LEV,LH,GLL,OK)
              IF (.NOT.OK )  THEN
                IBUFBAD=IBUF(3)
                GO TO 500
              ENDIF
            ENDDO
          ENDDO

          INDT=INDT+1
          CALL NAME3(NAM,'R',INDT)
          IBUF(3) = NAM
          CALL RPKPHS4(LU,RIVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          INDT=INDT+1
          CALL NAME3(NAM,'R',INDT)
          IBUF(3) = NAM
          CALL RPKPHS4(LU,PRIVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
 
          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,RIMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL RPKPHS4(LU,RICBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                   LEV,LH,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF
          ENDDO
#if defined radforce
          IBUF(3) = NC4TO8("SULI")
          CALL RPKPHS4(LU,SULIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RSUI")
          CALL RPKPHS4(LU,RSUIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VSUI")
          CALL RPKPHS4(LU,VSUIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F1SU")
          CALL RPKPHS4(LU,F1SUPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F2SU")
          CALL RPKPHS4(LU,F2SUPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("BCLI")
          CALL RPKPHS4(LU,BCLIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("RBCI")
          CALL RPKPHS4(LU,RBCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VBCI")
          CALL RPKPHS4(LU,VBCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F1BC")
          CALL RPKPHS4(LU,F1BCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F2BC")
          CALL RPKPHS4(LU,F2BCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("OCLI")
          CALL RPKPHS4(LU,OCLIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("ROCI")
          CALL RPKPHS4(LU,ROCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("VOCI")
          CALL RPKPHS4(LU,VOCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F1OC")
          CALL RPKPHS4(LU,F1OCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("F2OC")
          CALL RPKPHS4(LU,F2OCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,LEV,LH,GLL,
     1                 OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
#endif

  701     CONTINUE
#endif
#if defined agcm_river_routing

          CALL GETFLD2(LU,YGWOGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YGWO"),
     1                 1,IBUF,NGLL,OK)
          if(.not.ok) then
          print *, '0no river routing fields in restart, so zeroed out!'
          ygwogrd=0.
          ygswgrd=0.
          yswogrd=0.
          yswsgrd=0.
          yswigrd=0.
          ydepgrd=0.
          else

          CALL GETFLD2(LU,YGWSGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YGWS"),
     1                 1,IBUF,NGLL,OK)
          CALL GETFLD2(LU,YSWOGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YSWO"),
     1                 1,IBUF,NGLL,OK)
          CALL GETFLD2(LU,YSWSGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YSWS"),
     1                 1,IBUF,NGLL,OK)
          CALL GETFLD2(LU,YSWIGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YSWI"),
     1                 1,IBUF,NGLL,OK)
          CALL GETFLD2(LU,YDEPGRD,NC4TO8("GRID"),KOUNT,NC4TO8("YDEP"),
     1                 1,IBUF,NGLL,OK)
          endif
          ok=.true.
#endif
  500     IF(.NOT.OK)                                 THEN
            PRINT *, '0BAD RESTART ORDER FOR FIELD: ',IBUFBAD
            CALL XIT('RSTARTH',-50)
          ENDIF

          CLOSE(LU)
C----------------------------------------------------------------------
      ELSE IF (IN.EQ.-1)                                         THEN

          OPEN(LU,FILE='NEWRS',FORM='UNFORMATTED')
          REWIND LU

C                         ========================
C                         ========================
C                         **** END OF THE JOB ****
C                         ========================
C                         ========================
C
C         * FOR SPECIFIED_CO2 RUNS, STORE EQUIVILENT OF CO2_PPM INTO
C         * TRAC/TRACM OF CO2 TRACER, AND CONSISTENTLY STORE VERTICALLY-INTEGRATED
C         * VALUE INTO XPP/XP0/XPM. THIS WILL PERMIT SMOOTH INITIATION OF RELAXED
C         * OR FREE-CO2 SIMULATIONS FROM SPECIFIED-CO2 RUNS WITHOUT HAVING TO
C         * RESORT TO ANY "DEKES".
C
#if defined specified_co2
          RMCO2  =  CO2_PPM * 1.5188126
          XPPCON =  CO2_PPM * 1.5188126 * 1.E+4  ! 1.E4 = (DP/G) = 1000HPA/G = 1.E5/10
          PRINT *, '0IN RSTARTH, XPPCON = ',XPPCON

          DO NA=1,NTRACA
            N=INDXA(NA)  
            IF(N.EQ.ICO2)                                           THEN
              XPP(N)     = XPPCON
              XP0(N)     = XPPCON
              XPM(N)     = XPPCON
              XSRCRAT(N) = 1.
              XSRCRM1(N) = 1.
              IF( ITRVAR.EQ.NC4TO8("   Q") .OR.
     1           (ITRVAR.EQ.NC4TO8("QHYB") .AND. XREF(N).EQ.0.) ) THEN
                IF(MYNODE.EQ.0) THEN
                  REAL_ZERO = SQRT(2.) * RMCO2
                  REAL_REST = 0.
                ELSE
                  REAL_ZERO = 0.
                  REAL_REST = 0.
                ENDIF
              ELSE
                PINV  = 1./XPOW(N)
                XXREF = XREF(N)/((1.+XPOW(N)*LOG(XREF(N)/RMCO2))**PINV)
                IF(MYNODE.EQ.0) THEN
                  REAL_ZERO = SQRT(2.) * XXREF
                  REAL_REST = XMIN(N)
                ELSE
                  REAL_ZERO = XMIN(N)
                  REAL_REST = XMIN(N)
                ENDIF
              ENDIF
C
              DO L=1,ILEV
                DO I=1,LA
                  TRAC (I,L,NA) = CMPLX(REAL_REST,0.)
                  TRACM(I,L,NA) = CMPLX(REAL_REST,0.)
                ENDDO
                IF(MYNODE.EQ.0)                                    THEN
                  TRAC (1,L,NA) = CMPLX(REAL_ZERO,0.)
                  TRACM(1,L,NA) = CMPLX(REAL_ZERO,0.)
                ENDIF
              ENDDO
            ENDIF
          ENDDO 
#endif
C
          IF(MYNODE.EQ.0)                                    THEN
C         *************************************************************
C         * WRITE-OUT CONSTANTS (READ BY INGCM_) **********************
C         *************************************************************

          IF(2*ILEV+6.GT.MX)  THEN
           print *,'RSTARTH-ILEV,MX,NTRAC=',ILEV,MX,NTRAC
           CALL               XIT('RSTARTH',-61)
          ENDIF
          IF(10*NTRAC+22.GT.MX) THEN
           print *,'RSTARTH-NTRAC,MX=',NTRAC,MX
           CALL              XIT('RSTARTH',-62)
          ENDIF

          CALL SETLAB (IBUF,NC4TO8("DATA"),KOUNT,NC4TO8("DATA"),1,
     1                                             6+2*ILEV,1,0,0)
          F(1)=FLOAT(KOUNT)
          F(2)=FLOAT(LRLMT)
          F(3)=FLOAT( KHEM)
          F(4)=FLOAT( ILEV)
          DO L=1,ILEV
           F(4+L)     =SG(L)
           F(4+ILEV+L)=SH(L)
          ENDDO
          F(4+2*ILEV+1)=FLOAT(LAY)
          F(4+2*ILEV+2)=PTOIT
          CALL PUTFLD2(LU,F,IBUF,MX)
C
          IBUF(4) = 2
          IBUF(5) = 22 + 10*NTRAC

          F(1)=REAL(  LONSL)
          F(2)=REAL( NLAT)
          F(3)=REAL( LEVS)
          F(4)=DELT
          F(5)=REAL( IDAY)
          F(6)=REAL( LDAY)
          F(7)=REAL( MDAY)
          F(8)=REAL(MDAYT)
          F(9)=REAL(NDAYS)
          F(10)=REAL(NSECS)
          F(11)=AVGPS
          F(12)=REAL(LEVOZ)
          F(13)=QSRCRAT
          F(14)=QSRCRM1
          F(15)=QSRC0 
          F(16)=QSRCM
          F(17)=QSCL0
          F(18)=QSCLM
          F(19)=WPP
          F(20)=WP0
          F(21)=WPM
          F(22)=TFICQM
          DO N=1,NTRAC
           F(22+        N)=XSRCRAT(N)
           F(22+  NTRAC+N)=XSRCRM1(N)
           F(22+2*NTRAC+N)=XPP(N)
           F(22+3*NTRAC+N)=XP0(N)
           F(22+4*NTRAC+N)=XPM(N)
           F(22+5*NTRAC+N)=TFICXM(N)
           F(22+6*NTRAC+N)=XSRC0(N)
           F(22+7*NTRAC+N)=XSRCM(N)
           F(22+8*NTRAC+N)=XSCL0(N)
           F(22+9*NTRAC+N)=XSCLM(N)
          ENDDO
          CALL PUTFLD2(LU,F,IBUF,MX)


          IBUF(4) = 3
          IBUF(5) = 2
          F(1)= REAL(IYEAR)
          F(2)= REAL(IMDH)
          CALL PUTFLD2(LU,F,IBUF,MX)
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)

          IBUF(4) = 4
          IBUF(5) = 2
          F(1)= OFFSET_CO2_MMR_LOWLEV
          F(2)= OFFSET_CO2_MMR_LOWLEVP
          CALL PUTFLD2(LU,F,IBUF,MX)
#endif
#endif

          ENDIF

C         *************************************************************
C         * WRITE-OUT THE SPECTRAL FIELDS *****************************
C         *************************************************************

          CALL SETLAB(IBUF,NC4TO8("SPEC"),KOUNT,-1,-1,LATOTAL,1,LRLMT,0)
C
C         * SET SWITCH SO THAT NO PARALLEL I/O IS DONE FOR RSTART FIELDS
C         * (PASSED TO "PUTSPN").
C
          IPIOS=0
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8("   P")
             IBUF(4)=LS(L)
             CALL PUTSPNR(LU,P(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8("   C")
             IBUF(4)=LS(L)
             CALL PUTSPNR(LU,C(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8("   T")
             IBUF(4)=LH(L)
             CALL PUTSPNR(LU,T(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,LEVS
             IBUF(3)=NC4TO8("  ES")
             IBUF(4)=LH(L+MSG)
             CALL PUTSPNR(LU,ES(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8(" PMA")
             IBUF(4)=LS(L)
             CALL PUTSPNR(LU,PM(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8(" CMA")
             IBUF(4)=LS(L)
             CALL PUTSPNR(LU,CM(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,ILEV
             IBUF(3)=NC4TO8(" TMA")
             IBUF(4)=LH(L)
             CALL PUTSPNR(LU,TM(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          DO L=1,LEVS
             IBUF(3)=NC4TO8("ESMA")
             IBUF(4)=LH(L+MSG)
             CALL PUTSPNR(LU,ESM(1,L),LA,
     1                   LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                   IBUF,IP0F,IPIOS,OK)
          ENDDO
C
          IBUF(3)=NC4TO8("  PS")
          IBUF(4)=1
          CALL PUTSPNR(LU,PS,LA,
     1                LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                IBUF,IP0F,IPIOS,OK)

          IBUF(3)=NC4TO8(" PSM")
          IBUF(4)=1
          CALL PUTSPNR(LU,PSM,LA,
     1                LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                IBUF,IP0F,IPIOS,OK)

          IBUF(3)=NC4TO8("PHIS")
          IBUF(4)=1
          CALL PUTSPNR(LU,PHIS,LA,
     1                LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                IBUF,IP0F,IPIOS,OK)

#if defined(pla)
          IF(NTRACA.GT.0)                                        THEN
           DO NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'X0',N)
             IBUF(3)=NAM
             DO L=1,ILEV
               IBUF(4)=LH(L)
               CALL PUTSPNR(LU,TRAC(1,L,NA),LA,
     1                     LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                     IBUF,IP0F,IPIOS,OK)
             ENDDO
           ENDDO

           DO NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'XM',N)
             IBUF(3)=NAM
             DO L=1,ILEV
               IBUF(4)=LH(L)
               CALL PUTSPNR(LU,TRACM(1,L,NA),LA,
     1                     LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                     IBUF,IP0F,IPIOS,OK)
             ENDDO
           ENDDO
          ENDIF 
C
          IF(NTRACN.GT.0)                                       THEN   
           CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,0,0)
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'X0',N)    
            IBUF(3)=NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL WPKPHS4(LU,TNAP(1,ITRLVS(N),NN),NALEV,IBUF,LONSL,
     1                   NLAT,ILAT,ILEV,NALEV+1,LH(ITRLVS(N)))
           ENDDO
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'XM',N)      
            IBUF(3)=NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL WPKPHS4(LU,TNAM(1,ITRLVS(N),NN),NALEV,IBUF,LONSL,
     1                   NLAT,ILAT,ILEV,NALEV+1,LH(ITRLVS(N)))
           ENDDO
          ENDIF 
#else
          IF(NTRACA.GT.0)                                        THEN
           DO NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'X0',N)
             IBUF(3)=NAM
             DO L=1,ILEV
               IBUF(4)=LH(L)
               CALL PUTSPNR(LU,TRAC(1,L,NA),LA,
     1                     LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                     IBUF,IP0F,IPIOS,OK)
             ENDDO
           ENDDO

           DO NA=1,NTRACA
             N=INDXA(NA)  
             CALL NAME2(NAM,'XM',N)
             IBUF(3)=NAM
             DO L=1,ILEV
               IBUF(4)=LH(L)
               CALL PUTSPNR(LU,TRACM(1,L,NA),LA,
     1                     LSRTOTAL,LATOTAL,LMTOTAL,GLL,
     2                     IBUF,IP0F,IPIOS,OK)
             ENDDO
           ENDDO
          ENDIF 
C
          IF(NTRACN.GT.0)                                       THEN   
           CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,0,0)
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'X0',N)    
            IBUF(3)=NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL WPKPHS4(LU,TNAP(1,ITRLVS(N),NN),NALEV,IBUF,LONSL,
     1                   NLAT,ILAT,ILEV,NALEV+1,LH(ITRLVS(N)))
           ENDDO
C
           DO NN=1,NTRACN
            N=INDXNA(NN)
            CALL NAME2(NAM,'XM',N)      
            IBUF(3)=NAM
            NALEV=ITRLVF(N)-ITRLVS(N)+1
            CALL WPKPHS4(LU,TNAM(1,ITRLVS(N),NN),NALEV,IBUF,LONSL,
     1                   NLAT,ILAT,ILEV,NALEV+1,LH(ITRLVS(N)))
           ENDDO
          ENDIF 
#endif

C         *************************************************************
C         * WRITE THE PACKED PHYSICS **********************************
C         *************************************************************

       CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,KHEM,0)

          NTBS=IM*NBS
          IBUF(3) = NC4TO8("CSAL")
          CALL WPKPHS4(LU,CSALPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("SALB")
          CALL WPKPHS4(LU,SALBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          NTLC=NTLD*ICAN
          NTLCP1=NTLD*ICANP1
          IBUF(3) = NC4TO8("FCAN")
          CALL WPKPHS4(LU,FCANPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("ALVC")
          CALL WPKPHS4(LU,ALVCPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("ALIC")
          CALL WPKPHS4(LU,ALICPAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("LNZ0")
          CALL WPKPHS4(LU,LNZ0PAT,NTLCP1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("LAMX")
          CALL WPKPHS4(LU,LAMXPAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("LAMN")
          CALL WPKPHS4(LU,LAMNPAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("CMAS")
          CALL WPKPHS4(LU,CMASPAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("ROOT")
          CALL WPKPHS4(LU,ROOTPAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("  AN")
          CALL WPKPHS4(LU,  ANPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" SNO")
          CALL WPKPHS4(LU, SNOPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("  GT")
          CALL WPKPHS4(LU,  GTPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("EMIS")
          CALL WPKPHS4(LU,EMISPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("RHON")
          CALL WPKPHS4(LU,RHONPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("  TV")
          CALL WPKPHS4(LU,  TVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("  TN")
          CALL WPKPHS4(LU,  TNPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("  TT")
          CALL WPKPHS4(LU,  TTPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8(" WVL")
          CALL WPKPHS4(LU, WVLPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8(" WVF")
          CALL WPKPHS4(LU, WVFPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("  MV")
          CALL WPKPHS4(LU,  MVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          NTLG=NTLD*IGND
          IBUF(3) = NC4TO8("  TG")
          CALL WPKPHS4(LU,  TGPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("THLQ")
          CALL WPKPHS4(LU,THLQPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("THIC")
          CALL WPKPHS4(LU,THICPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("DPTH")
          CALL WPKPHS4(LU,DPTHPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8(" DRN")
          CALL WPKPHS4(LU, DRNPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("SOCI")
          CALL WPKPHS4(LU,SOCIPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("TBAS")
          CALL WPKPHS4(LU,TBASPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("SAND")
          CALL WPKPHS4(LU,SANDPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("CLAY")
          CALL WPKPHS4(LU,CLAYPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("ORGM")
          CALL WPKPHS4(LU,ORGMPAT,NTLG,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LGT)

          IBUF(3) = NC4TO8("TPND")   
          CALL WPKPHS4(LU,TPNDPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("ZPND")   
          CALL WPKPHS4(LU,ZPNDPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8(" TAV")   
          CALL WPKPHS4(LU, TAVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8(" QAV")   
          CALL WPKPHS4(LU, QAVPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("WSNO")   
          CALL WPKPHS4(LU,WSNOPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" REF")              
          CALL WPKPHS4(LU,REFPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("BCSN")              
          CALL WPKPHS4(LU,BCSNPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("FARE")   
          CALL WPKPHS4(LU,FAREPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          NTL4=NTLD*4
          IBUF(3) = NC4TO8("TSFS")   
          CALL WPKPHS4(LU,TSFSPAT,NTL4,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          if(itke.eq.1) then
          IBUF(3) = NC4TO8("TKEM")
          CALL WPKPHS4(LU,TKEMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" XLM")
          CALL WPKPHS4(LU, XLMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SVAR")
          CALL WPKPHS4(LU,SVARPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          NTKET=IM*ILEV
          IBUF(3) = NC4TO8("XLMT")
          CALL WPKPHS4(LU, XLMPAT,NTKET,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                LEV,LTKET)          
          endif   

          IBUF(3) = NC4TO8("FLND")
          CALL WPKPHS4(LU,FLNDPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FLKR")
          CALL WPKPHS4(LU,FLKRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FLKU")
          CALL WPKPHS4(LU,FLKUPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LRIM")
          CALL WPKPHS4(LU,LRIMPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LRIN")
          CALL WPKPHS4(LU,LRINPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LUIM")
          CALL WPKPHS4(LU,LUIMPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LUIN")
          CALL WPKPHS4(LU,LUINPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("BLAK")
          CALL WPKPHS4(LU,BLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("HLAK")
          CALL WPKPHS4(LU,HLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LLAK")
          CALL WPKPHS4(LU,LLAKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LDMX")
          CALL WPKPHS4(LU,LDMXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LZIC")
          CALL WPKPHS4(LU,LZICPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
#if defined (cslm)

          IBUF(3) = NC4TO8("DELU")
          CALL WPKPHS4(LU,DELUPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DTMP")
          CALL WPKPHS4(LU,DTMPPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EXPW")
          CALL WPKPHS4(LU,EXPWPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("GRED")
          CALL WPKPHS4(LU,GREDPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("NLKL")
          CALL WPKPHS4(LU,NLKLPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("RHOM")
          CALL WPKPHS4(LU,RHOMPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("T0LK")
          CALL WPKPHS4(LU,T0LKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("TKEL")
          CALL WPKPHS4(LU,TKELPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          DO L=1,NLKLM
            LLAKE(L)=L
          ENDDO
          IBUF(3) = NC4TO8("TLAK")
          CALL WPKPHS4(LU,TLAKPAK,NLKLM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LLAKE)
#endif
#if defined (flake)
          IBUF(3) = NC4TO8("LSHP")
          CALL WPKPHS4(LU,LSHPPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LTAV")
          CALL WPKPHS4(LU,LTAVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LTIC")
          CALL WPKPHS4(LU,LTICPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LTMX")
          CALL WPKPHS4(LU,LTMXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LTSN")
          CALL WPKPHS4(LU,LTSNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LTWB")
          CALL WPKPHS4(LU,LTWBPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("LZSN")
          CALL WPKPHS4(LU,LZSNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
#endif

          IBUF(3) = NC4TO8(" SNO")
          CALL WPKPHS4(LU, SNOPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EMIS")
          CALL WPKPHS4(LU,EMISPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("  AN")
          CALL WPKPHS4(LU,  ANPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("  TN")
          CALL WPKPHS4(LU,  TNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" REF")
          CALL WPKPHS4(LU, REFPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("RHON")
          CALL WPKPHS4(LU,RHONPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("BCSN")
          CALL WPKPHS4(LU,BCSNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DEPB")
          CALL WPKPHS4(LU,DEPBPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CSAL")
          CALL WPKPHS4(LU,CSALPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("SALB")
          CALL WPKPHS4(LU,SALBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8(" CSD")
          CALL WPKPHS4(LU, CSDPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" CSF")
          CALL WPKPHS4(LU, CSFPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FSDB")
          CALL WPKPHS4(LU,FSDBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("FSFB")
          CALL WPKPHS4(LU,FSFBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("FSSB")
          CALL WPKPHS4(LU,FSSBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("CSDB")
          CALL WPKPHS4(LU,CSDBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("CSFB")
          CALL WPKPHS4(LU,CSFBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

         IBUF(3) = NC4TO8("FSCB")
         CALL WPKPHS4(LU,FSSCBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("WRKA")
          CALL WPKPHS4(LU,WRKAPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("WRKB")
          CALL WPKPHS4(LU,WRKBPAL,NBS,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LSW)

          IBUF(3) = NC4TO8("  OZ")
          CALL WPKPHS4(LU, OZPAK,LEVOZ,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LO)

          IBUF(3) = NC4TO8(" OZL")
          CALL WPKPHS4(LU, OZPAL,LEVOZ,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LO)

         IBUF(3) = NC4TO8(" O3C")
         CALL WPKPHS4(LU,O3CPAK,LEVOZC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

         IBUF(3) = NC4TO8("O3CL")
         CALL WPKPHS4(LU,O3CPAL,LEVOZC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CLDT")
          CALL WPKPHS4(LU,CLDTPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CLDO")
          CALL WPKPHS4(LU,CLDOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CLDA")
          CALL WPKPHS4(LU,CLDAPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" TFX")
          CALL WPKPHS4(LU, TFXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" QFX")
          CALL WPKPHS4(LU, QFXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CHFX")
          CALL WPKPHS4(LU,CHFXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CQFX")
          CALL WPKPHS4(LU,CQFXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CBMF")
          CALL WPKPHS4(LU,CBMFPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" HRL")
          CALL WPKPHS4(LU, HRLPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" HRS")
          CALL WPKPHS4(LU, HRSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" CLD")
          CALL WPKPHS4(LU, CLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("TACN")
          CALL WPKPHS4(LU,TACNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("  RH")
          CALL WPKPHS4(LU,  RHPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" CLW")
          CALL WPKPHS4(LU, CLWPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" CIC")
          CALL WPKPHS4(LU, CICPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CVAR")
          CALL WPKPHS4(LU,CVARPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CVMC")
          CALL WPKPHS4(LU,CVMCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CVSG")
          CALL WPKPHS4(LU,CVSGPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ALMX")
          CALL WPKPHS4(LU,ALMXPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ALMC")
          CALL WPKPHS4(LU,ALMCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EOST")
          CALL WPKPHS4(LU,EOSTPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("OSTL")
          CALL WPKPHS4(LU,EOSTPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ESCV")
          CALL WPKPHS4(LU,ESCVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EHCV")
          CALL WPKPHS4(LU,EHCVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ESEV")
          CALL WPKPHS4(LU,ESEVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EHEV")
          CALL WPKPHS4(LU,EHEVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

#if defined transient_aerosol_emissions
          IBUF(3) = NC4TO8("EWAL")
          CALL WPKPHS4(LU,FBBCPAK,LEVWF,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LF)

          IBUF(3) = NC4TO8("FWAL")
          CALL WPKPHS4(LU,FBBCPAL,LEVWF,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LF)
          IBUF(3) = NC4TO8("EAIR")
          CALL WPKPHS4(LU,FAIRPAK,LEVAIR,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LAIR)

          IBUF(3) = NC4TO8("FAIR")
          CALL WPKPHS4(LU,FAIRPAL,LEVAIR,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LAIR)
#if defined emists

          IBUF(3) = NC4TO8("SAIR")
          CALL WPKPHS4(LU,SAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSFC")
          CALL WPKPHS4(LU,SSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SBIO")
          CALL WPKPHS4(LU,SBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSHI")
          CALL WPKPHS4(LU,SSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("SSTK")
          CALL WPKPHS4(LU,SSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SFIR")
          CALL WPKPHS4(LU,SFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SAIP")
          CALL WPKPHS4(LU,SAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSFP")
          CALL WPKPHS4(LU,SSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SBIP")
          CALL WPKPHS4(LU,SBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSHP")
          CALL WPKPHS4(LU,SSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("SSTP")
          CALL WPKPHS4(LU,SSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SFIP")
          CALL WPKPHS4(LU,SFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OAIR")
          CALL WPKPHS4(LU,OAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OSFC")
          CALL WPKPHS4(LU,OSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OBIO")
          CALL WPKPHS4(LU,OBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OSHI")
          CALL WPKPHS4(LU,OSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("OSTK")
          CALL WPKPHS4(LU,OSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OFIR")
          CALL WPKPHS4(LU,OFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OAIP")
          CALL WPKPHS4(LU,OAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OSFP")
          CALL WPKPHS4(LU,OSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OBIP")
          CALL WPKPHS4(LU,OBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OSPP")
          CALL WPKPHS4(LU,OSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("OSTP")
          CALL WPKPHS4(LU,OSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OFIP")
          CALL WPKPHS4(LU,OFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BAIR")
          CALL WPKPHS4(LU,BAIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BSFC")
          CALL WPKPHS4(LU,BSFCPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BBIO")
          CALL WPKPHS4(LU,BBIOPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BSHI")
          CALL WPKPHS4(LU,BSHIPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("BSTK")
          CALL WPKPHS4(LU,BSTKPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BFIR")
          CALL WPKPHS4(LU,BFIRPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BAIP")
          CALL WPKPHS4(LU,BAIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BSFP")
          CALL WPKPHS4(LU,BSFCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BBIP")
          CALL WPKPHS4(LU,BBIOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BSPP")
          CALL WPKPHS4(LU,BSHIPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
 
          IBUF(3) = NC4TO8("BSTP")
          CALL WPKPHS4(LU,BSTKPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BFIP")
          CALL WPKPHS4(LU,BFIRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
#endif
#endif
#if (defined(pla) && defined(pfrc))
          IBUF(3) = NC4TO8("BCDK")
          CALL WPKPHS4(LU,BCDPFPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BCDL")
          CALL WPKPHS4(LU,BCDPFPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("AMLK")
          CALL WPKPHS4(LU,AMLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("AMLL")
          CALL WPKPHS4(LU,AMLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RAMK")
          CALL WPKPHS4(LU,REAMFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RAML")
          CALL WPKPHS4(LU,REAMFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VAMK")
          CALL WPKPHS4(LU,VEAMFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VAML")
          CALL WPKPHS4(LU,VEAMFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("FR1K")
          CALL WPKPHS4(LU,FR1FPAK ,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("FR1L")
          CALL WPKPHS4(LU,FR1FPAL ,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("FR2K")
          CALL WPKPHS4(LU,FR2FPAK ,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("FR2L")
          CALL WPKPHS4(LU,FR2FPAL ,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSLK")
          CALL WPKPHS4(LU,SSLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("SSLL")
          CALL WPKPHS4(LU,SSLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RSSK")
          CALL WPKPHS4(LU,RESSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RSSL")
          CALL WPKPHS4(LU,RESSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VSSK")
          CALL WPKPHS4(LU,VESSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VSSL")
          CALL WPKPHS4(LU,VESSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("DSLK")
          CALL WPKPHS4(LU,DSLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("DSLL")
          CALL WPKPHS4(LU,DSLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RDSK")
          CALL WPKPHS4(LU,REDSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RDSL")
          CALL WPKPHS4(LU,REDSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VDSK")
          CALL WPKPHS4(LU,VEDSFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VDSL")
          CALL WPKPHS4(LU,VEDSFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BCLK")
          CALL WPKPHS4(LU,BCLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BCLL")
          CALL WPKPHS4(LU,BCLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RBCK")
          CALL WPKPHS4(LU,REBCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("RBCL")
          CALL WPKPHS4(LU,REBCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VBCK")
          CALL WPKPHS4(LU,VEBCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VBCL")
          CALL WPKPHS4(LU,VEBCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OCLK")
          CALL WPKPHS4(LU,OCLDFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("OCLL")
          CALL WPKPHS4(LU,OCLDFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("ROCK")
          CALL WPKPHS4(LU,REOCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("ROCL")
          CALL WPKPHS4(LU,REOCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VOCK")
          CALL WPKPHS4(LU,VEOCFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("VOCL")
          CALL WPKPHS4(LU,VEOCFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("CDNK")
          CALL WPKPHS4(LU,ZCDNFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("CDNL")
          CALL WPKPHS4(LU,ZCDNFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BCIK")
          CALL WPKPHS4(LU,BCICFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)

          IBUF(3) = NC4TO8("BCIL")
          CALL WPKPHS4(LU,BCICFPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LH)
#endif

          IBUF(3) = NC4TO8("  SD")
          CALL WPKPHS4(LU, ENVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" GAM")
          CALL WPKPHS4(LU, GAMPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" PSI")
          CALL WPKPHS4(LU, PSIPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ALPH")
          CALL WPKPHS4(LU,ALPHPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DELT")
          CALL WPKPHS4(LU,DELTPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SIGX")
          CALL WPKPHS4(LU,SIGXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EDMS")
          CALL WPKPHS4(LU,EDMSPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DMSO")
          CALL WPKPHS4(LU,DMSOPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("EDML")
          CALL WPKPHS4(LU,EDMSPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DMSL")
          CALL WPKPHS4(LU,DMSOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("  OH")
         CALL WPKPHS4(LU,  OHPAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("H2O2")
         CALL WPKPHS4(LU,H2O2PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("  O3")
         CALL WPKPHS4(LU,  O3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8(" NO3")
         CALL WPKPHS4(LU, NO3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("HNO3")
         CALL WPKPHS4(LU,HNO3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8(" NH3")
         CALL WPKPHS4(LU, NH3PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8(" NH4")
         CALL WPKPHS4(LU, NH4PAK,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8(" OHL")
         CALL WPKPHS4(LU,  OHPAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("H2OL")
         CALL WPKPHS4(LU,H2O2PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8(" O3L")
         CALL WPKPHS4(LU,  O3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("NO3L")
         CALL WPKPHS4(LU, NO3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("HNOL")
         CALL WPKPHS4(LU,HNO3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("NH3L")
         CALL WPKPHS4(LU, NH3PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("NH4L")
         CALL WPKPHS4(LU, NH4PAL,LEVOX,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LX)

          IBUF(3) = NC4TO8("SCLF")
          CALL WPKPHS4(LU,SCLFPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SCDN")
          CALL WPKPHS4(LU,SCDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SLWC")
          CALL WPKPHS4(LU,SLWCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("  GT")
          CALL WPKPHS4(LU,  GTPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" GTA")
          CALL WPKPHS4(LU, GTAPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" SIC")
          CALL WPKPHS4(LU, SICPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSO")
          CALL WPKPHS4(LU, FSOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
 
          IBUF(3) = NC4TO8(" CSZ")
          CALL WPKPHS4(LU, CSZPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("PBLH")
          CALL WPKPHS4(LU,PBLHPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSG")
          CALL WPKPHS4(LU, FSGPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSD")
          CALL WPKPHS4(LU, FSDPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSF")
          CALL WPKPHS4(LU, FSFPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSV")
          CALL WPKPHS4(LU, FSVPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSI")
          CALL WPKPHS4(LU, FSIPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FSR")
          CALL WPKPHS4(LU, FSRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FSRC")
          CALL WPKPHS4(LU,FSRCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FDL")
          CALL WPKPHS4(LU, FDLPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FDLC")
          CALL WPKPHS4(LU,FDLCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FLG")
          CALL WPKPHS4(LU, FLGPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FSLO")
          CALL WPKPHS4(LU,FSLOPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FLAM")
          CALL WPKPHS4(LU,FLAMPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FSAM")
          CALL WPKPHS4(LU,FSAMPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FLAN")
          CALL WPKPHS4(LU,FLANPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("FSAN")
          CALL WPKPHS4(LU,FSANPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" PAR")
          CALL WPKPHS4(LU, PARPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" OLR")
          CALL WPKPHS4(LU, OLRPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("OLRC")
          CALL WPKPHS4(LU,OLRCPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
  
          IBUF(3) = NC4TO8(" CSB")
          CALL WPKPHS4(LU, CSBPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
  
          IBUF(3) = NC4TO8(" CLB")
          CALL WPKPHS4(LU, CLBPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("GICN")
          CALL WPKPHS4(LU,GICNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SICN")
          CALL WPKPHS4(LU,SICNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CLWT")
          CALL WPKPHS4(LU,CLWTPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("CICT")
          CALL WPKPHS4(LU,CICTPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)  

          IBUF(3) = NC4TO8("STMX")
          CALL WPKPHS4(LU,STMXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("STMN")
          CALL WPKPHS4(LU,STMNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SRHN")
          CALL WPKPHS4(LU,SRHNPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SRHX")
          CALL WPKPHS4(LU,SRHXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" SWX")
          CALL WPKPHS4(LU, SWXPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SWXU")
          CALL WPKPHS4(LU,SWXUPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SWXV")
          CALL WPKPHS4(LU,SWXVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("PHIS")
          CALL WPKPHS4(LU,PHISPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("PBLT")
          CALL WPKPHS4(LU,PBLTPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" TCV")
          CALL WPKPHS4(LU, TCVPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" VER")
          CALL WPKPHS4(LU,OMETPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" DET")
          CALL WPKPHS4(LU,ZDETPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("WTAB")   
          CALL WPKPHS4(LU,WTABPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
          IBUF(3) = NC4TO8(" CLB")
          CALL WPKPHS4(LU, CLBPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LLWT)

          IBUF(3) = NC4TO8(" CSB")
          CALL WPKPHS4(LU, CSBPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" CSD")
          CALL WPKPHS4(LU, CSDPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" CSF")
          CALL WPKPHS4(LU, CSFPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" FDL")
          CALL WPKPHS4(LU, FDLPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LLWT)

          IBUF(3) = NC4TO8("FDLC")
          CALL WPKPHS4(LU,FDLCPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LLWT)

          IBUF(3) = NC4TO8(" FLG")
          CALL WPKPHS4(LU, FLGPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LLWT)

          IBUF(3) = NC4TO8(" FSD")
          CALL WPKPHS4(LU, FSDPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" FSF")
          CALL WPKPHS4(LU, FSFPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" FSG")
          CALL WPKPHS4(LU, FSGPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" FSI")
          CALL WPKPHS4(LU, FSIPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" FSV")
          CALL WPKPHS4(LU, FSVPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8(" PAR")
          CALL WPKPHS4(LU, PARPAT,  IM,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          NTBS=IM*NBS
          IBUF(3) = NC4TO8("FSDB")
          CALL WPKPHS4(LU, FSDBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("FSFB")
          CALL WPKPHS4(LU, FSFBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("FSSB")
          CALL WPKPHS4(LU, FSSBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("CSDB")
          CALL WPKPHS4(LU, CSDBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("CSFB")
          CALL WPKPHS4(LU, CSFBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          IBUF(3) = NC4TO8("FSCB")
          CALL WPKPHS4(LU,FSSCBPAT,NTBS,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LSWT)

          DO N=1,NTRAC
            CALL NAME2(NAM,'SF',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,SFRCPAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                   ILEV,LEV,LH)
          ENDDO

          IBUF(3) = NC4TO8(" CCV")
          CALL WPKPHS4(LU,CLCVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ECO2")
          CALL WPKPHS4(LU,ECO2PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ECOL")
          CALL WPKPHS4(LU,ECO2PAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("QWF0")
          CALL WPKPHS4(LU,QWF0PAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("QWFM")
          CALL WPKPHS4(LU,QWFMPAL,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" PWM")
          CALL WPKPHS4(LU,PWATPAM,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" QHM")
          CALL WPKPHS4(LU,QTPHPAM,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" QFM")
          CALL WPKPHS4(LU,QTPFPAM,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" QTM")
          CALL WPKPHS4(LU,QTPTPAM,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SPOT")                                         
          CALL WPKPHS4(LU,SPOTPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST01")                                         
          CALL WPKPHS4(LU,ST01PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST02")                                         
          CALL WPKPHS4(LU,ST02PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST03")                                         
          CALL WPKPHS4(LU,ST03PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST04")                                         
          CALL WPKPHS4(LU,ST04PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST06")                                         
          CALL WPKPHS4(LU,ST06PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST13")                                         
          CALL WPKPHS4(LU,ST13PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST14")                                         
          CALL WPKPHS4(LU,ST14PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST15")                                         
          CALL WPKPHS4(LU,ST15PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST16")                                         
          CALL WPKPHS4(LU,ST16PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("ST17")                                         
          CALL WPKPHS4(LU,ST17PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("SUZ0")    
          CALL WPKPHS4(LU,SUZ0PAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("UZ0L")                           
          CALL WPKPHS4(LU,SUZ0PAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)  

          IBUF(3) = NC4TO8("SLAI")    
          CALL WPKPHS4(LU,PDSFPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 

          IBUF(3) = NC4TO8("LAIL")                           
          CALL WPKPHS4(LU,PDSFPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH) 
C
C         * TRACER FIELDS.
C
          DO N=1,NTRAC

            CALL NAME2(NAM,'XS',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XSFXPAK(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'XT',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XSFXPAL(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'VM',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XTVIPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'VH',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XTPHPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'VF',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XTPFPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'VT',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XTPTPAM(1,N),   1,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                   LEV,LH)

            CALL NAME2(NAM,'W0',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XWF0PAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                   ILEV,LEV,LH)

            CALL NAME2(NAM,'WM',N)
            IBUF(3) =NAM
            CALL WPKPHS4(LU,XWFMPAL(1,1,N),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                   ILEV,LEV,LH)

          ENDDO
C
C         * TRACER FLUX CORRECTIONS
C
#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
          IF(MYNODE.EQ.0) THEN
            DO N=1,NTRAC
              CALL NAME2(NAM,'XC',N)
              IBUF(3) =NAM
              XSFXW8(1)=XSFXT(N)    ! CURRENT FLUX
              XSFXW8(2)=XSFXTC(N)   ! CUMULATIVE FLUX
              XSFXW8(3)=XTVIT0(N)   ! INITIAL BURDEN
              XSFXW8(4)=XTVIT(N)    ! CURRENT BURDEN
              XSFXW8(5)=XSFXCORR(N) ! FLUX CORRECTION
              NWDS=5*MACHINE
              CALL SETLAB(IBUF,NC4TO8("DATA"),KOUNT,NAM,1,NWDS,1,0,0)
              CALL PUTFLD2(LU,XSFXW,IBUF,MX)
              WRITE(6,'(A,I2,5(A,E22.15))')'N=',N,
     &            ' XSFXT=',XSFXT(N),
     &            ' XSFXTC=',XSFXTC(N),
     &            ' XTVIT0=',XTVIT0(N),
     &            ' XTVIT=',XTVIT(N),
     &            ' XSFXCORR=',XSFXCORR(N)
            ENDDO
          ENDIF
#endif
#endif
#endif

#if defined explvol
      IF (IVTAU .EQ. 1) THEN ! Sato-like data
          IBUF(3) = NC4TO8("VTAU")
          CALL WPKPHS4(LU,VTAUPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VTAL")
          CALL WPKPHS4(LU,VTAUPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("TROP")
          CALL WPKPHS4(LU,TROPPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("TROL")
          CALL WPKPHS4(LU,TROPPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

      ELSEIF(IVTAU .EQ. 2) THEN ! ETHZ data

! Write zonal fields
          CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSZ+1,NLAT,
     1                KHEM,0)
     
         DO IB = 1, NBS

            WRITE(VNAM,'(A3,I1)') "SWE",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_EXT_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "SLE",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_EXT_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "SWS",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_SSA_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "SLS",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_SSA_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)
	    
            WRITE(VNAM,'(A3,I1)') "SWG",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_G_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "SLG",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = SW_G_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)
	    
         END DO

         DO IB = 1, NBL

            WRITE(VNAM,'(A3,I1)') "LWE",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_EXT_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "LLE",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_EXT_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "LWS",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_SSA_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "LLS",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_SSA_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)
	    
            WRITE(VNAM,'(A3,I1)') "LWG",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_G_SA_PAK(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)

            WRITE(VNAM,'(A3,I1)') "LLG",IB
            IBUF(3) =  NC4TO8(VNAM)
            SA_DATA(1:IP0JZ,1:LEVSA) = LW_G_SA_PAL(1:IP0JZ,1:LEVSA,IB)
            CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,
     1                   NLAT,ILAT,ILEV,LEV,LSA)
	    
         END DO ! IB

          IBUF(3) = NC4TO8("W055")
          SA_DATA(1:IP0JZ,1:LEVSA) = W055_EXT_SA_PAK(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)

          IBUF(3) = NC4TO8("WL55")
          SA_DATA(1:IP0JZ,1:LEVSA) = W055_EXT_SA_PAL(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)

          IBUF(3) = NC4TO8("W110")
          SA_DATA(1:IP0JZ,1:LEVSA) = W110_EXT_SA_PAK(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)

          IBUF(3) = NC4TO8("WL11")
          SA_DATA(1:IP0JZ,1:LEVSA) = W055_EXT_SA_PAL(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)

          IBUF(3) = NC4TO8("PRSP")
          SA_DATA(1:IP0JZ,1:LEVSA) = PRESSURE_SA_PAK(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)

          IBUF(3) = NC4TO8("PRSL")
          SA_DATA(1:IP0JZ,1:LEVSA) = PRESSURE_SA_PAL(1:IP0JZ,1:LEVSA)
          CALL WPKPHS4(LU,SA_DATA,LEVSA,IBUF,LONSZ,NLAT,ILAT,
     1                 ILEV,LEV,LSA)          

! Write grid fields
          CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,
     1                KHEM,0)

          IBUF(3) = NC4TO8("TROP")
          CALL WPKPHS4(LU,TROPPAK,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("TROL")
          CALL WPKPHS4(LU,TROPPAL,   1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)          

      END IF ! IVTAU

#endif

#if (defined(pla) && defined(pam))
          IBUF(3) = NC4TO8("SSLD")
          CALL WPKPHS4(LU,SSLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("RESS")
          CALL WPKPHS4(LU,RESSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VESS")
          CALL WPKPHS4(LU,VESSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("DSLD")
          CALL WPKPHS4(LU,DSLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("REDS")
          CALL WPKPHS4(LU,REDSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VEDS")
          CALL WPKPHS4(LU,VEDSPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("BCLD")
          CALL WPKPHS4(LU,BCLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("REBC")
          CALL WPKPHS4(LU,REBCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VEBC")
          CALL WPKPHS4(LU,VEBCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("OCLD")
          CALL WPKPHS4(LU,OCLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("REOC")
          CALL WPKPHS4(LU,REOCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VEOC")
          CALL WPKPHS4(LU,VEOCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("AMLD")
          CALL WPKPHS4(LU,AMLDPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("REAM")
          CALL WPKPHS4(LU,REAMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VEAM")
          CALL WPKPHS4(LU,VEAMPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FR1")
          CALL WPKPHS4(LU, FR1PAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8(" FR2")
          CALL WPKPHS4(LU, FR2PAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ZCDN")
          CALL WPKPHS4(LU,ZCDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("BCIC")
          CALL WPKPHS4(LU,BCICPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          INDT=0
          DO IND=1,KEXTT
            INDT=INDT+1
            CALL NAME2(NAM,'OE',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OEDNPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)

            INDT=INDT+1
            CALL NAME2(NAM,'OE',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OERCPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
          ENDDO

          IBUF(3) = NC4TO8("OI01")
          CALL WPKPHS4(LU,OIDNPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("OI02")
          CALL WPKPHS4(LU,OIRCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("S100")
          CALL WPKPHS4(LU,SVVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("S101")
          CALL WPKPHS4(LU,PSVVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
 
          IBUF(3) = NC4TO8("G100")
          CALL WPKPHS4(LU,QGVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("D100")
          CALL WPKPHS4(LU,QDVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("H100")
          CALL WPKPHS4(LU,OGVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          DO ISI=1,ISAINTT
            CALL NAME2(NAM,'P1',ISI)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PNVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)

            CALL NAME2(NAM,'Q1',ISI)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QNVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'O1',ISI)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,ONVBPAK(1,1,ISI),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
          ENDDO

          INDT=0
          DO K=1,KINTT
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P2',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'Q2',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'O2',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OSVBPAK(1,1,ISI,K),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
          ENDDO
          ENDDO

          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            CALL NAME2(NAM,'S2',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,SVMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'G2',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QGMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'D2',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QDMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'H2',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OGMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'S3',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,SVCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'G3',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QGCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'D3',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QDCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            CALL NAME2(NAM,'H3',IND)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OGCBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
          ENDDO

          INDT=0
          DO I=1,NRMFLDL
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P3',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PNMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'Q3',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QNMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'O3',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,ONMBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'P4',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PNCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'Q4',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QNCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'O4',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,ONCBPAK(1,1,ISI,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
          ENDDO
          ENDDO

          INDT=0
          DO I=1,NRMFLDL
          DO K=1,KINTT
          DO ISI=1,ISAINTT
            INDT=INDT+1
            CALL NAME2(NAM,'P5',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'Q5',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'O5',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OSMBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'P6',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'Q6',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,QSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
            CALL NAME2(NAM,'O6',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,OSCBPAK(1,1,ISI,K,I),ILEV,IBUF,LONSL,NLAT,
     1                                                ILAT,ILEV,LEV,LH)
          ENDDO
          ENDDO
          ENDDO

          INDT=0
          DO KX=1,KEXTT
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,DEVBPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                    ILEV,LEV,LH)
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PDEVPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                    ILEV,LEV,LH)
 
            NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
            DO IND=1,NRMFLDL
              INDT=INDT+1
              CALL NAME3(NAM,'D',INDT)
              IBUF(3) = NAM
              CALL WPKPHS4(LU,DEMBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                               ILAT,ILEV,LEV,LH)
              INDT=INDT+1
              CALL NAME3(NAM,'D',INDT)
              IBUF(3) = NAM
              CALL WPKPHS4(LU,DECBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                               ILAT,ILEV,LEV,LH)
            ENDDO
          ENDDO

          INDT=INDT+1
          CALL NAME3(NAM,'D',INDT)
          IBUF(3) = NAM
          CALL WPKPHS4(LU,DIVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          INDT=INDT+1
          CALL NAME3(NAM,'D',INDT)
          IBUF(3) = NAM
          CALL WPKPHS4(LU,PDIVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
 
          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,DIMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            INDT=INDT+1
            CALL NAME3(NAM,'D',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,DICBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
          ENDDO

          INDT=0
          DO KX=1,KEXTT
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,REVBPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                    ILEV,LEV,LH)
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,PREVPAK(1,1,KX),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                    ILEV,LEV,LH)
 
            NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
            DO IND=1,NRMFLDL
              INDT=INDT+1
              CALL NAME3(NAM,'R',INDT)
              IBUF(3) = NAM
              CALL WPKPHS4(LU,REMBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                               ILAT,ILEV,LEV,LH)
              INDT=INDT+1
              CALL NAME3(NAM,'R',INDT)
              IBUF(3) = NAM
              CALL WPKPHS4(LU,RECBPAK(1,1,KX,IND),ILEV,IBUF,LONSL,NLAT,
     1                                               ILAT,ILEV,LEV,LH)
            ENDDO
          ENDDO

          INDT=INDT+1
          CALL NAME3(NAM,'R',INDT)
          IBUF(3) = NAM
          CALL WPKPHS4(LU,RIVBPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          INDT=INDT+1
          CALL NAME3(NAM,'R',INDT)
          IBUF(3) = NAM
          CALL WPKPHS4(LU,PRIVPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
          NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
          DO IND=1,NRMFLDL
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,RIMBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
            INDT=INDT+1
            CALL NAME3(NAM,'R',INDT)
            IBUF(3) = NAM
            CALL WPKPHS4(LU,RICBPAK(1,1,IND),ILEV,IBUF,LONSL,NLAT,ILAT,
     1                                                     ILEV,LEV,LH)
          ENDDO
#if defined radforce
          IBUF(3) = NC4TO8("SULI")
          CALL WPKPHS4(LU,SULIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("RSUI")
          CALL WPKPHS4(LU,RSUIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VSUI")
          CALL WPKPHS4(LU,VSUIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F1SU")
          CALL WPKPHS4(LU,F1SUPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F2SU")
          CALL WPKPHS4(LU,F2SUPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("BCLI")
          CALL WPKPHS4(LU,BCLIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("RBCI")
          CALL WPKPHS4(LU,RBCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VBCI")
          CALL WPKPHS4(LU,VBCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F1BC")
          CALL WPKPHS4(LU,F1BCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F2BC")
          CALL WPKPHS4(LU,F2BCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("OCLI")
          CALL WPKPHS4(LU,OCLIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("ROCI")
          CALL WPKPHS4(LU,ROCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("VOCI")
          CALL WPKPHS4(LU,VOCIPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F1OC")
          CALL WPKPHS4(LU,F1OCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)

          IBUF(3) = NC4TO8("F2OC")
          CALL WPKPHS4(LU,F2OCPAK,ILEV,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,LH)
#endif
#endif
#if defined agcm_river_routing
C
      IF (MYNODE.EQ.0) THEN
       CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,1,LONSL+1,NLAT,10,0)

       IBUF(3) = NC4TO8("YGWO")
       CALL PUTFLD2(LU,YGWOGRD,IBUF,IP0F)

       IBUF(3) = NC4TO8("YGWS")
       CALL PUTFLD2(LU,YGWSGRD,IBUF,IP0F)

       IBUF(3) = NC4TO8("YSWO")
       CALL PUTFLD2(LU,YSWOGRD,IBUF,IP0F)

       IBUF(3) = NC4TO8("YSWS")
       CALL PUTFLD2(LU,YSWSGRD,IBUF,IP0F)

       IBUF(3) = NC4TO8("YSWI")
       CALL PUTFLD2(LU,YSWIGRD,IBUF,IP0F)

       IBUF(3) = NC4TO8("YDEP")
       CALL PUTFLD2(LU,YDEPGRD,IBUF,IP0F)
      ENDIF
#endif
 
          CLOSE(LU)
      ENDIF
C---------------------------------------------------------------------
      RETURN
      END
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
