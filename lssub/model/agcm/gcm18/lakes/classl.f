!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE CLASSL (HLAK, LLAK, BLAK, NLAK, TLAK,   
     1                   T0, HDPTH, LKICEH, SNICEH, ROFICEH, TSED,
     2                   EXPW, DTEMP, TKE, DELU, GRED, RHOMIX,   
     3                   SNO, RHOSNO, TSNOW, ALBSNO, WSNOW,
     4                   CDH, CDM, QSENS, TFLUX, QEVAP, EVAP, QFLUX,
     5                   EVPPOT, EVAPB, GT, QSURF, DRAG, TCSNOW, GSNOW,
     6                   ST, SU, SV, SQ, SH, QLWAVG, ALVS, ALIR, 
     7                   FSGL, FLGL, HFSL, HEVL, HMFL, HTCL,
     8                   FSGS, FLGS, HFSS, HEVS, HMFN, HTCS,
     9                   PCPL, PCPN, QFL, QFN, ROFN, FICE, FLS, GZEROSL,
     A                   QSWINV, QSWINI, QLWIN, UWIND, VWIND, TA, QA,
     B                   RHOAIR, PADRY, PRES, CSZ, ZREFM, ZREFH, 
     C                   ZDIAGM, ZDIAGH, R, TR, S, TS, RHOSNI, RADJ,
     D                   ASVDAT, ASIDAT, FSDB, FSFB, FSSB, REFSN, BCSN,
     E                   ILG, IL1, IL2, JL, NLAKMAX, ISLFD, IZREF, ITG,
     F                   IALS, NBS, ISNOALB, IGL, NCOUNT              )
C
C=======================================================================
C     * APR 06/18 - M.MACKAY.   - RESET SNICEH IF ICE HAS COMPLETELY MELTED;
C     *                           ENSURE CONSISTENCY BETWEEN FICE AND LKICEH.
C     *                         - IN SNOW/ICE SECTION, CHANGE CONDITIONS IN THE 
C     *                           INITIAL IF STATEMENT SO THAT THE CODE IS EXECUTED
C     *                           ONLY WHEN THE EXISTING LAKE ICE IS LESS THAN THE
C     *                           MINIMUM OF LAKE DEPTH AND 10.0M.
C     * NOV 09/17 - M.LAZARE.   DEFINE DUMMY ARRAY "ZPONDL", INITIALIZE
C     *                         IT TO ZERO AND PASS TO TSOLVE IN
C     *                         APPROPRIATE PLACE.
C     *                         THIS IS TO SUPPORT COMPATABILITY WITH
C     *                         THE CHANGES ON THE LAND SIDE FOR INCLUDING
C     *                         PONDING.                    
C     * JAN 21/17 - D.VERSEGHY. INCLUDE EFFECTS OF SNOW ICE PRODUCTION
C     *                         IN ROFN AND HTCS DIAGNOSTICS.
C     * DEC 19/16 - M.LAZARE/   - DEFINE INTERNAL VARIABLES {THLIQ,THLMIN,DELZW}
C     *                           TO SATISFY REVISED CALL TO TSOLVE SUPPORTING
C     *                           "WLOST" BUGFIX.
C     *                         - INITIALIZE SNOW-RELATED VARIABLES TO ZERO
C     *                           AT THE END OF LOOP 120, TO AVOID GETTING NAN'S
C     *                           LATER ON.
C     *                         - DEFINE {ALVSG,ALIRG} BASED ON ICE ALBEDOS
C     *                           REQUIRED AS INPUT TO SNOALBA.
C     *                         - CALCULATE {ALBW,ALBI} HERE (ALBI NEEDED
C     *                           TO DEFINE {ALVSG,ALIRG}) AND PASS IN TO
C     *                           TSOLVL, INSTEAD OF HAVING THEM LOCAL IN
C     *                           TSOLVL, FOR CONSISTENCY SAKE.
C     *                         - BUGFIX!!! RMELT->RALB IN CALL SNOALBW
C     *                                     AND RMELT REMOVED AS ARRAY.
C     * DEC 01/16 - M.LAZARE.   - PASS OUT {TCSNOW,GSNOW} IE NO LONGER
C     *                           INTERNAL, SO DO {BCSN,REF} CALCULATIONS
C     *                           SIMILAR TO LAND.
C     *                         - REMOVE UNNECESSARY "IRSTRT".
C     *                         - {NSTEP,IYEAR,IDAY,IHOUR,IMIN} REMOVED
C     *                           (ONLY DIAGNOSTIC FOR MURRAY).
C     *                         - "TSED" MOVED UP WITH OTHER FIELDS.
C     * MAY 05/16 - D.VERSEGHY. CLIMATE MODEL VERSION: MOVE UP EXPW TO
C     *                         RHOMIX INTO PROGNOSTIC VARIABLE SECTION;
C     *                         ZERO HEAT FLUX INTO BOTTOM SEDIMENT;
C     *                         REMOVE INITIALIZATION (DONE IN DRIVER);
C     *                         RESTORE LINEAR VARIATION OF FRACTIONAL
C     *                         ICE COVER: DISABLE WRITE STATEMENTS.
C     * APR 11/16 - M.MACKAY.   THERMAL EXPANSION OF ICE BUG CORRECTED
C     *                         ICE DRAFT,FREEBOARD NOW INCLUDED
C     *                         SW ATTENUATION THROUGH LEADS INCLUDED
C     * JAN  25/16 - M.MACKAY.  FRACTIONAL ICE COVER INCLUDED BUT SET
C     *                         TO 0 OR 100% FOR NOW
C     * SEP 09/15 - D.VERSEGHY. ADD CALLS TO CLASS SUBROUTINES AND
C     *                         SUPPLEMENTARY CODE FOR MODELLING OF
C     *                         SNOW ON LAKE ICE; ADDITIONAL DIAGNOSTIC 
C     *                         CALCULATIONS.
C     * APR 13/15 - D.VERSEGHY. RE-ORDERING OF SUBROUTINE CALL;
C     *                         COSMETIC CHANGES TO CODE AND NAMING.
C     * FEB 1/2013 - M.MACKAY.  SOLVES FOR LAKE TEMPERATURE PROFILES,
C     *                         MIXED LAYER DEPTH, AND FLUXES.
C     *                        	SFC ENERGY BALANCE COMPUTED OVER
C     *                         SKIN OF FINITE WIDTH
C=======================================================================
      IMPLICIT NONE
C
C ----* LAKE MODEL VARIABLES *----------------------------------------
C
      INTEGER NLAKMAX
      INTEGER,DIMENSION(ILG) :: NLAK            !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HLAK               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: LLAK               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: BLAK               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: T0                 !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HDPTH              !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: LKICEH             !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SNICEH             !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ROFICEH            !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: EXPW               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: DTEMP              !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TKE                !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: DELU               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: GRED               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: RHOMIX             !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TSED               !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SNO                !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: RHOSNO             !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TSNOW              !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ALBSNO             !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: WSNOW              !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG,NLAKMAX) :: TLAK       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG,NLAKMAX) :: QFLX       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG,NLAKMAX) :: FFLX       !<Variable description\f$[units]\f$
C
C ----* INTEGER CONSTANTS *-------------------------------------------
C
      INTEGER ISNOW             !<Variable description\f$[units]\f$                             
      INTEGER ISLFD             !<Variable description\f$[units]\f$
      INTEGER IZREF             !<Variable description\f$[units]\f$
      INTEGER ITG               !<Variable description\f$[units]\f$
      INTEGER ILG               !<Variable description\f$[units]\f$
      INTEGER IL1               !<Variable description\f$[units]\f$
      INTEGER IL2               !<Variable description\f$[units]\f$
      INTEGER JL                !<Variable description\f$[units]\f$
      INTEGER IALS              !<Variable description\f$[units]\f$
      INTEGER NBS               !<Variable description\f$[units]\f$
      INTEGER ISNOALB           !<Variable description\f$[units]\f$
      INTEGER IGL               !<Variable description\f$[units]\f$
      INTEGER IRSTRT            !<Variable description\f$[units]\f$
      INTEGER NCOUNT            !<Variable description\f$[units]\f$
C
C ----* INPUT FIELDS *------------------------------------------------
C       
      REAL,DIMENSION(ILG) :: QSWINV     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QSWINI     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QLWIN      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: UWIND      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: VWIND      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TA         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QA         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: RHOAIR     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: PADRY      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: PRES       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: CSZ        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ZREFM      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ZREFH,     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ZDIAGM     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ZDIAGH     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: R          !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TR         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: S          !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TS         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: RHOSNI     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: RADJ       !<Variable description\f$[units]\f$
C
      REAL   ASVDAT(ILG)                !<Variable description\f$[units]\f$
      REAL   ASIDAT(ILG)                !<Variable description\f$[units]\f$
      REAL   REFSN (ILG)                !<Variable description\f$[units]\f$
      REAL   BCSN  (ILG)                !<Variable description\f$[units]\f$
C
      REAL   FSDB(ILG,NBS)              !<Variable description\f$[units]\f$
      REAL   FSFB(ILG,NBS)              !<Variable description\f$[units]\f$
      REAL   FSSB(ILG,NBS)              !<Variable description\f$[units]\f$
C
C ----* DIAGNOSTIC OUTPUT FIELDS *-------------------------------------
C
      REAL,DIMENSION(ILG) :: FSGL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: FLGL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HFSL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HEVL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HMFL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HTCL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: DRAGL      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: FSGS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: FLGS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HFSS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HEVS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HMFN       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HTCS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: DRAGS      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: PCPL       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QFL        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: PCPN       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QFN        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ROFN       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: CDH        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: CDM        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QSENS      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TFLUX      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QEVAP      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: EVAP       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QFLUX      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: EVPPOT     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: EVAPB      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: GT         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QSURF      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: DRAG       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: TCSNOW     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: GSNOW      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ST         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SU         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SV         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SQ         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: SH         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: QLWAVG     !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ALVS       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ALIR       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: ILMO       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: HBL        !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: UE         !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: FTEMP      !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: FVAP       !<Variable description\f$[units]\f$
      REAL,DIMENSION(ILG) :: OSW        !<Variable description\f$[units]\f$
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
C ----* INTERNAL ARRAYS *----------------------------------------------
C
      REAL,DIMENSION(ILG) :: Q0,DISS,BFLX,FQU,FSHEAR,FENTRA,TRAN,
     1                       CQ1A, CQ1B, CQ2A, CQ2B, CQ3A, CQ3B,
     2                       CQ1BI, CQ2BI, CQ3BI, FICE, CDHL, CDML,
     3                       HRPCPL,HSPCPL,HCONV,ZPONDL
      REAL,DIMENSION(ILG) :: TCMIX, VA, QSWIN, G0, F0, USTAR, LKICEH0
      REAL,DIMENSION(NLAKMAX) :: TLAK0
C
      REAL   FLS   (ILG),  HCPSNO(ILG),  ZSNOW (ILG),
     1       ALBW  (ILG),  ALBI  (ILG)   
C
      REAL   ALVSSN(ILG),  ALIRSN(ILG),  ALVSSC(ILG),  ALIRSC(ILG),     
     1       ALVSG (ILG),  ALIRG (ILG),  TRSNOWC(ILG),
     2       ALVSL (ILG),  ALIRL (ILG)
C                                                                       
      REAL   GCONSTS(ILG), GCOEFFS(ILG), CPHCHS(ILG),
     1       ZRSLDM(ILG),  ZRSLDH(ILG),  ZRSLFM(ILG),  ZRSLFH(ILG),
     2       ZDSLM (ILG),  ZDSLH (ILG),  ZOSCLM(ILG),  ZOSCLH(ILG),
     3       ZOMLNS(ILG),  ZOELNS(ILG),  ZOM   (ILG),  ZOH   (ILG),
     4       TVIRTA(ILG),  TPOTA (ILG),  CRIBS (ILG),  CEVAP (ILG), 
     5       TSTART(ILG),  FCOR  (ILG),  PCP   (ILG),  FTOT  (ILG),
     6       TSURF (ILG),  QSURFL(ILG),  TSNBOT(ILG),  FSCALL(ILG),
     7       RPCN  (ILG),  TRPCN (ILG),  SPCN  (ILG),  TSPCN (ILG)
C
      REAL   QMELT (ILG),  RHOMAX(ILG),
     1       RALB  (ILG),  WLOST (ILG),  SN    (ILG),  SL    (ILG),
     2       RN    (ILG),  RL    (ILG),
     2       TRUNOF(ILG),  RUNOFF(ILG),  TOVRFL(ILG),  OVRFLW(ILG)
C
      REAL   HTC   (ILG,IGL),  THLIQ (ILG,IGL),  THLMIN (ILG,IGL),
     1       DELZW (ILG,IGL)
C
      INTEGER             IWATER(ILG),   ISAND (ILG,IGL)
C                                                                                 
C     * TSOLVE OUTPUT ARRAYS.                                                  
C                                                                       
      REAL QSWNS (ILG),    QLWOS (ILG),    QTRANSL(ILG),   QSENSS(ILG), 
     1     QEVAPS(ILG),    EVAPS (ILG),    TZEROS(ILG),    QZEROS(ILG), 
     2     GZEROSL(ILG),   QMELTS(ILG),    CDHS  (ILG),    CDMS  (ILG),
     3     RIBS  (ILG),    CFLUXS(ILG),    FTEMPS(ILG), 
     4     FVAPS (ILG),    ILMOS (ILG),    UES   (ILG),    HS    (ILG)  
C                                                                       
      INTEGER          ITERCT(ILG,6,50),   IEVAP (ILG)                  
C                                                                       
C     * RADIATION BAND-DEPENDENT ARRAYS.                                          
C                                                                       
      REAL TRSNOWG(ILG,NBS), ALSNO(ILG,NBS), 
     1     TRTOP  (ILG,NBS)                                             
C                                                                       
C     * INTERNAL WORK ARRAYS FOR TSOLVE.                                           
C                                                                       
      REAL TSTEP (ILG),    TVIRTS(ILG),    EVBETA(ILG),    Q0SAT (ILG), 
     1     RESID (ILG),    DCFLXM(ILG),    CFLUXM(ILG),    WZERO (ILG),
     2     A     (ILG),    B     (ILG),                                 
     3     LZZ0  (ILG),    LZZ0T (ILG),    FM    (ILG),    FH    (ILG) 
C                                                                       
      INTEGER              ITER  (ILG),    NITER (ILG),    JEVAP (ILG), 
     1                     KF    (ILG)                                  
C                                                                       
C ----* COMMON BLOCK PARAMETERS *--------------------------------------
C
      REAL DELT,TFREZ,RGAS,RGASV,GRAV,SBC,VKC,CT,VMIN,TCW,TCICE,
     1     TCSAND,TCCLAY,TCOM,TCDRYS,RHOSOL,RHOOM,HCPW,HCPICE,HCPSOL,
     2     HCPOM,HCPSND,HCPCLY,SPHW,SPHICE,SPHVEG,SPHAIR,RHOW,RHOICE,
     3     TCGLAC,CLHMLT,CLHVAP,DELTA,CGRAV,CKARM,CPD,AS,ASX,CI,BS,
     4     BETA,FACTN,HMIN,ANGMAX                          
      REAL TKECN,TKECF,TKECE,TKECS,TKECL,HDPTHMIN,
     1     TKEMIN,DELMAX,DELMIN,EMSW,DELZLK,DELSKIN,DHMAX,DUMAX
C
C ----* CLASS COMMON BLOCKS *------------------------------------------
C
      COMMON /CLASS1/ DELT,TFREZ                                       
      COMMON /CLASS2/ RGAS,RGASV,GRAV,SBC,VKC,CT,VMIN
      COMMON /CLASS3/ TCW,TCICE,TCSAND,TCCLAY,TCOM,TCDRYS,
     1                RHOSOL,RHOOM
      COMMON /CLASS4/ HCPW,HCPICE,HCPSOL,HCPOM,HCPSND,HCPCLY,
     1                SPHW,SPHICE,SPHVEG,SPHAIR,RHOW,RHOICE,
     2                TCGLAC,CLHMLT,CLHVAP
      COMMON /PHYCON/ DELTA,CGRAV,CKARM,CPD
      COMMON /CLASSD2/ AS,ASX,CI,BS,BETA,FACTN,HMIN,ANGMAX              

      COMMON /LAKECON/ TKECN,TKECF,TKECE,TKECS,HDPTHMIN,        
     2                 TKEMIN,DELMAX,DELMIN,EMSW,DELZLK,DELSKIN,
     3                 DHMAX,TKECL,DUMAX
C
C ----* LOCAL VARIABLES *---------------------------------------------
C
      INTEGER I,J,K,JBOT,JTOP,NLEV,JMIX,JMIXP1
      REAL Z,DAY,DECL,HOUR,TKE_OLD,ZBOT,TBOT,WEDB,
     1     Z2,TMIX,ZMIX,HTOP,HBOT,ZTOP,TTOP,
     2     RHO1,RHO2,TC1,TC2,TBAR,ATTEN1,ATTEN2,ATTEN3,DELTHRM,HCAP,
     3     EAVAIL,EHEAT,ECOOL,EFLUX,ZICE,NEWICE,TC,SNOLIM,ICELIM,
     4     FACTM,FACTH,RATIOM,RATIOH
      REAL TSEDT,TSEDB,TCSED,HCPSED,DSED,FFLXSED,ICEMASS
      REAL ICECAP,PORE,MASSL,SNO0,ALPHA,ETA,ZSNOW0,ICE0,BBLFAC
      REAL MASS,TC0,RHO0,RHOIW,ICETOP,ICEBOT,ICETOP0,ICEBOT0,ROFICE,
     1     HFREZ,HWARM,HFLX,HFLXI,HFLXS,HCPRAT,QMLTS,QSED,XXX
      INTEGER, PARAMETER :: DP=SELECTED_REAL_KIND(15,307)
Ctst  REAL(dp) :: TBAR,RHO1,RHO2,TC1,TC2
C
C SEDIMENT PROPERTIES  ------------------------------------------------
C     DSED=5.0       !THICKNESS OF SEDIMENT LAYER (m)  (STD)
C     TSEDB=TFREZ+6.0 !CONSTANT TEMP AT BOTTOM OF SEDIMENT (K)  (STD)
C     HCPSED=2.13E6  !VOLUMETRIC HEAT CAPACITY OF SEDIMENT      (STD)
C     TCSED=2.5      !THERMAL CONDUCTIVITY OF SEDIMENT (0 FOR ADIABATIC LOWER BC)
C----------------------------------------------------------------------
      DSED=5.0       !THICKNESS OF SEDIMENT LAYER (m)  test
      TSEDB=TFREZ+4.0 !CONSTANT TEMP AT BOTTOM OF SEDIMENT (K)  (STD)
      HCPSED=2.13E6  !VOLUMETRIC HEAT CAPACITY OF SEDIMENT 
      TCSED=0.0      !THERMAL CONDUCTIVITY OF SEDIMENT (0 FOR ADIABATIC LOWER BC)
      QSED=0.0       !SEDIMENT HEAT FLUX MULTIPLIER
C ---------------------------------------------------------------------
      ISNOW=1
      SNOLIM=0.10
C      SNOLIM=0.15   !test mdm
      RHOIW=RHOICE/RHOW
C
C======================================================================
C    * CLASS SMALL LAKE MODULE
C-----------------------------------------------------------------------
C     * ICE COVER AND SNOW PARAMETERS AT BEGINNING OF TIMESTEP
C---------------------------------------
      DO 120 I=IL1,IL2
          ZPONDL(I)=0.0
          LKICEH0(I)=LKICEH(I)
          ICELIM=LLAK(I)*1.0E-5        
          FICE(I)=MIN(ICELIM,LKICEH(I))/ICELIM    !Cmdm
          FTOT(I)=1.0
          IF(SNO(I).GT.0.0)    THEN
              ZSNOW(I)=SNO(I)/RHOSNO(I)
              IF(ZSNOW(I).GE.(SNOLIM-0.00001)) THEN
                  FLS(I)=1.0
              ELSE
                  FLS(I)=ZSNOW(I)/SNOLIM
                  ZSNOW(I)=SNOLIM
                  WSNOW(I)=WSNOW(I)/FLS(I)
              ENDIF
          ELSE
              ZSNOW(I)=0.0
              FLS(I)=0.0
          ENDIF
          IF(S(I).GT.0.0)                                THEN
              IF(LKICEH(I).GE.DELSKIN)          THEN
                  IF(FLS(I).GT.0.0)         THEN
                      SN(I)=S(I)*FICE(I)/FLS(I)
                  ELSE
                      SN(I)=S(I)
                  ENDIF
                  SL(I)=(1.0-FICE(I))*S(I)
              ELSE
                  SN(I)=0.0
                  SL(I)=S(I)
              ENDIF
          ELSE
              SN(I)=0.0
              SL(I)=0.0
          ENDIF
          IF(R(I).GT.0.0)                                THEN
              IF(FLS(I).GT.0.0)         THEN
                  RN(I)=R(I)
                  RL(I)=(1.0-FLS(I))*R(I)
              ELSE
                  RN(I)=0.0
                  RL(I)=R(I)
              ENDIF
          ELSE
              RN(I)=0.0
              RL(I)=0.0
          ENDIF
          IF(FLS(I).GT.0) THEN
              FSCALL(I)=FLS(I)
              TSTART(I)=TSNOW(I)
          ELSE
              FSCALL(I)=FICE(I)
              TSTART(I)=TFREZ
          ENDIF
C  test without snow
C          SN(I)=0.
C
          PCPN(I) =FLS(I)*RHOW*RN(I)+FSCALL(I)*RHOSNI(I)*SN(I)
          PCPL(I) =RHOW*RL(I)+RHOSNI(I)*SL(I)
          HTCS(I)=0.0
          HMFN(I)=0.0
          QFN(I)=0.0
          ROFN(I)=0.0
          GZEROSL(I)=0.0
          QMELTS(I)=0.0
          HRPCPL(I)=(TR(I)+TFREZ-T0(I))*RL(I)*HCPW
          HSPCPL(I)=(TS(I)+TFREZ-T0(I))*SL(I)*SPHICE*RHOSNI(I)
          HCONV(I)=CLHMLT*SL(I)*RHOSNI(I)
          HTCL(I)=HRPCPL(I)+HSPCPL(I)-HCONV(I)
C  test without adding precip energy content
C          HTCL(I)=0.0
C
C         * INITIALIZE OTHER SNOW-RELATED VARIABLES.
C
          SPCN  (I)=0.
          TSPCN (I)=0.
          RPCN  (I)=0.
          TRPCN (I)=0.
          CDMS  (I)=0.
          CDHS  (I)=0.
          DRAGS (I)=0.
          TZEROS(I)=0.
          QZEROS(I)=0.
          ALVSSN(I)=0.
          ALIRSN(I)=0.
          QLWOS (I)=0.
          QSENSS(I)=0.
          QEVAPS(I)=0.
          EVAPS (I)=0.
          HCPSNO(I)=0.
          TCSNOW(I)=0.
          GSNOW (I)=0.
120   CONTINUE
C-----------------------------------------------------------------------
C     * WIND SPEED AND PRECIP
C
      DO 140 I=IL1,IL2
          VA(I)=MAX(VMIN,SQRT(UWIND(I)*UWIND(I)+VWIND(I)*VWIND(I)))
          FCOR(I)=2.0*7.29E-5*SIN(RADJ(I))
          PCP(I)=R(I)+S(I)
140   CONTINUE
C
C     * DEFINE ICE AND WATER ALBEDOS, USED IN TSOLVL.
C     * STARTING "GROUND ALBEDOS" FOR ROUTINE SNOALBA.
C
      DO 145 I=IL1,IL2
        ALBW(I)=0.045/MAX(CSZ(I),0.1)          !std value for water
C
        ALBI(I)=0.08+0.44*(LKICEH(I))**0.28    !thin ice albedo (Vavrus et al 1996)
        ALBI(I)=MIN(ALBI(I),0.44)
C
        IF(LKICEH(I).GT.0.0)          THEN
          ALVSG(I)=ALBI(I)
          ALIRG(I)=ALBI(I)
        ELSE
          ALVSG(I)=0.0
          ALIRG(I)=0.0
        ENDIF
145   CONTINUE
C-----------------------------------------------------------------------
C     * SNOW PACK ENERGY AND WATER BALANCE
C
      CALL SNOALBA(ALVSSN,ALIRSN,ALVSSC,ALIRSC,ALBSNO,            
     1             TRSNOWC,ALSNO,TRSNOWG,FSDB,FSFB,RHOSNO,   
     2             REFSN,BCSN,SNO,CSZ,ZSNOW,FLS,ASVDAT,ASIDAT,  
     3             ALVSG,ALIRG,                                  
     4             ILG,IGL,IL1,IL2,JL,IALS,NBS,ISNOALB)            
      CALL TLSPREP(GCOEFFS,GCONSTS,CPHCHS,TCSNOW,HCPSNO,IWATER,
     1             ZRSLDM,ZRSLDH,ZRSLFM,ZRSLFH,ZDSLM,ZDSLH,
     2             ZOSCLM,ZOSCLH,ZOMLNS,ZOELNS,ZOM,ZOH,
     3             TVIRTA,TPOTA,CRIBS,DRAGS,CEVAP,IEVAP,ISAND,
     4             FLS,ZSNOW,TSNOW,RHOSNO,WSNOW,ZREFM,ZREFH,
     5             ZDIAGM,ZDIAGH,TA,QA,VA,IZREF,ILG,IL1,IL2,IGL,JL)
      CALL TSOLVE(ISNOW,FLS,                                       
     1            QSWNS,QLWOS,QTRANSL,QSENSS,QEVAPS,EVAPS,          
     2            TZEROS,QZEROS,GSNOW,QMELTS,CDHS,CDMS,RIBS,CFLUXS, 
     3            FTEMPS,FVAPS,ILMOS,UES,HS,                           
     4            QLWIN,TPOTA,QA,VA,PADRY,RHOAIR,                 
     5            ALVSSN,ALIRSN,CRIBS,CPHCHS,CEVAP,TVIRTA,          
     6            ZOSCLH,ZOSCLM,ZRSLFH,ZRSLFM,ZOH,ZOM,FCOR,       
     7            GCONSTS,GCOEFFS,TSTART,PCP,TRSNOWG,FSSB,ALSNO,   
     +            THLIQ,THLMIN,DELZW,RHOSNO,ZSNOW,ZPONDL,
     8            IWATER,IEVAP,ITERCT,ISAND,                      
     9            ISLFD,ITG,ILG,IGL,IL1,IL2,JL,NBS,ISNOALB,        
     A            TSTEP,TVIRTS,EVBETA,Q0SAT,RESID,                
     B            DCFLXM,CFLUXM,WZERO,TRTOP,A,B,                  
     C            LZZ0,LZZ0T,FM,FH,ITER,NITER,JEVAP,KF)           
C
      CALL TLSPOST(GSNOW,TSNOW,WSNOW,RHOSNO,QMELTS,GZEROSL,
     1            TSNBOT,HTCS,HMFN,QFN,EVAPS,RPCN,TRPCN,SPCN,TSPCN,
     2            GCONSTS,GCOEFFS,T0,ZSNOW,TCSNOW,HCPSNO,QTRANSL,
     3            RN,TR,SN,TS,TZEROS,RHOSNI,
     4            FLS,DELSKIN,ILG,IL1,IL2,JL   )
C                                                                       
      CALL SNOVAP(RHOSNO,ZSNOW,HCPSNO,TSNOW,EVAPS,QFN,QFL,HTCS,
     1            WLOST,TRUNOF,RUNOFF,TOVRFL,OVRFLW,
     2            FLS,RPCN,SPCN,RHOSNI,WSNOW,ILG,IL1,IL2,JL)
      CALL TMELT (ZSNOW,TSNOW,QMELTS,RPCN,TRPCN,GZEROSL,RALB,
     1            HMFN,HTCS,HTC,FLS,HCPSNO,RHOSNO,WSNOW,
     2            ISAND,IGL,ILG,IL1,IL2,JL)
      CALL SNINFL(RPCN,TRPCN,ZSNOW,TSNOW,RHOSNO,HCPSNO,WSNOW,
     1            HTCS,HMFN,PCPL,ROFN,FLS,ILG,IL1,IL2,JL)   
      CALL SNOALBW(ALBSNO,RHOSNO,ZSNOW,HCPSNO,TSNOW,              
     1             FLS,SPCN,RALB,WSNOW,RHOMAX,ISAND,                 
     2             ILG,IGL,IL1,IL2,JL)                             
      CALL SNOADD(ALBSNO,TSNOW,RHOSNO,ZSNOW,HCPSNO,HTCS,
     1            FSCALL,SPCN,TSPCN,RHOSNI,WSNOW,ILG,IL1,IL2,JL)
      DO I=IL1,IL2
          IF(ZSNOW(I).GT.0.0)                           THEN
              TSNOW(I)=TSNOW(I)+TFREZ
              SNO(I)=ZSNOW(I)*RHOSNO(I)*FSCALL(I)
              WSNOW(I)=WSNOW(I)*FLS(I)
          ELSE
              TSNOW(I)=0.0
              RHOSNO(I)=0.0
              SNO(I)=0.0
              WSNOW(I)=0.0
          ENDIF
C-----------------------------------------------------------
C Melt last bit of snow if below threshold or no ice exists
C
          IF(SNO(I).GT.0.0 .AND. (SNO(I).LT.1.0E-6 .OR. LKICEH(I)
     1        .LE.0.01))                                 THEN
              ROFN(I)=ROFN(I)+(SNO(I)+WSNOW(I))/DELT
              PCPL(I)=PCPL(I)+(SNO(I)+WSNOW(I))/DELT
              SL(I)=SL(I)+SNO(I)/(RHOSNO(I)*DELT)
              RL(I)=RL(I)+WSNOW(I)/(RHOW*DELT)
              HTCS(I)=HTCS(I)-TSNOW(I)*(SPHICE*SNO(I)+SPHW*WSNOW(I))/
     1                DELT
              TSNOW(I)=0.0
              RHOSNO(I)=0.0
              SNO(I)=0.0
              WSNOW(I)=0.0
          ENDIF
C---------------------------------------------------------------
C Heat capacity calculation for use if necessary by: (1) heat 
C added from snowmelt/rain runoff; and (2) snow ice production
C Any heat added goes into layer 1, not the skin layer.
C
          ICEBOT=RHOIW*LKICEH0(I)   !bottom of floating ice
          ZTOP=DELSKIN             !top of first layer
          ZBOT=DELSKIN + DELZLK    !bottom of first layer
          IF (ICEBOT .GE. ZBOT) THEN 
            HCAP=HCPICE
          ELSE IF (ICEBOT .LE. ZTOP) THEN
            HCAP=HCPW
          ELSE 
            Z=ICEBOT-ZTOP
            HCAP=(Z*HCPICE + (DELZLK-Z)*HCPW)/DELZLK
          ENDIF
C-----------------------------------------------------------
C Add heat of snow melt/rain reaching bottom of snowcover to ice
C Heat added to first layer below skin
C ROFN cools then runs off - ie does not add to LKICEH
C
C-----------------------------------------------------------
C RUNOFF ICE PRODUCTION/HEATING TURNED OFF: JUNE 2016, M.MACKAY
C
         IF (ROFN(I).GT.0.0 .AND. LKICEH0(I).GT.0.0) THEN
            ROFICE=0.0             !runoff ice production turned off
Cmdm         ROFICE=DELT*ROFN(I)/RHOICE    !ice production this timestep
C            ROFICEH(I)=ROFICEH(I)+ROFICE  !cumulative diagnostic
C Cool ROFN to TFREZ, then add heat to ice layer below skin
            HWARM=HCPW*(TRPCN(I)-0.0)*DELT*ROFN(I)/RHOW
            HFREZ=RHOICE*CLHMLT*ROFICE
            TLAK(I,1)=TLAK(I,1) + (HFREZ+HWARM)/(HCAP*DELZLK)
Cmdm         LKICEH(I)=LKICEH(I)+ROFICE
         ENDIF
C======================================================================
C SNOW ICE
C---------
C Produce snow-ice if weight of snow cover sufficient
C Pore volume in snow fills with water then freezes
C
          IF(SNO(I).GT.0.0)    THEN
              ROFN(I)=ROFN(I)+SNO(I)/DELT
              HTCS(I)=HTCS(I)-HCPSNO(I)*TSNOW(I)*SNO(I)/(RHOSNO(I)*DELT)
          ENDIF
          BBLFAC=1.0                         !non-bubble fraction in snow ice
          ICECAP =LKICEH0(I)*(RHOW-RHOICE)   !snow holding capacity of ice
          ZBOT = MIN(10.0, (NLAK(I)-1.)*DELZLK)   !limit snow ice production to 10m or depth of lake (less 0.5m)
          IF (SNO(I).GT.ICECAP .AND. LKICEH0(I).GT.0.0
     1       .AND. LKICEH0(I).LE.ZBOT ) THEN
             ICE0=LKICEH0(I)            !initial ice thickness
             SNO0=SNO(I)                     !initial snow mass
             ZSNOW0=SNO(I)/RHOSNO(I)         !initial mean snow depth 
             PORE=(RHOICE-RHOSNO(I))/RHOICE  !pore volume in snow
             ALPHA=(RHOW*PORE*BBLFAC + RHOICE*(1.0-PORE))/RHOICE
             ETA=(RHOW-RHOICE)/RHOSNO(I)
C Final snow cover mass equals new ice holding capacity
             SNO(I)=RHOSNO(I)*ETA*(ICE0+ALPHA*ZSNOW0)/
     1               (1.0+ALPHA*ETA)
             LKICEH(I)=SNO(I)/(RHOSNO(I)*ETA)
C Mass of liquid water that freezes in slush layer
             MASSL=RHOW*PORE*BBLFAC*(SNO0-SNO(I))/RHOSNO(I)
C Cumulative snow-ice diagnostic
             SNICEH(I)=SNICEH(I)+LKICEH(I)-ICE0
C Add heat of fusion to snow pack
C First warm snow to TFREZ, then freeze lake water
C Lake water is assumed to be at TFREZ already (ie comes from layer that
C contains ICEBOT, which is at TFREZ)
             HWARM=HCPSNO(I)*(TFREZ-TSNOW(I))*(SNO0-SNO(I))/
     1                    RHOSNO(I)
             HFREZ=CLHMLT*MASSL
             HFLX=HFREZ-HWARM
C Latent heat goes goes into snowpack unless snow too thin
             IF (SNO(I) .GE. 5.0E-3) THEN
C             IF (SNO(I) .GE. 15.0) THEN
C Partition latent heat between ice and snow based on heat capacities
Cmdm test    HCPRAT=HCPSNO(I)/HCPICE
Cmdm test    HFLXS=HFLX*(HCPRAT/(1.0+HCPRAT))
Cmdm test    HFLXS=HFLX/2.0
               HFLXS=HFLX         !all latent heat goes into snow cover

               HFLXI=HFLX-HFLXS
               TLAK(I,1)=TLAK(I,1) + HFLXI/(HCAP*DELZLK) !mdm test
               TSNOW(I)=TSNOW(I)+HFLXS/(HCPSNO(I)*SNO(I)/RHOSNO(I)) 
               IF(TSNOW(I).GT.TFREZ) THEN
                 QMLTS=(TSNOW(I)-TFREZ)*HCPSNO(I)*SNO(I)/RHOSNO(I) !J/m2
                 IF (QMLTS .GT. SNO(I)*CLHMLT) THEN
C All snow melts. Excess heat put in lake
                   HFLX=QMLTS-SNO(I)*CLHMLT
                   TLAK(I,1)=TLAK(I,1) + HFLX/(HCAP*DELZLK)
                   SNO(I)=0.0
                   TSNOW(I)=0.0
                   RHOSNO(I)=0.
                   WSNOW (I)=0.
                   ZSNOW (I)=0.
                 ELSE
C Some snow melts
                   SNO(I)=SNO(I)-QMLTS/CLHMLT
                   TSNOW(I)=TFREZ
                 ENDIF
               ENDIF                                                  
             ELSE
               TLAK(I,1)=TLAK(I,1) + (HFREZ-HWARM)/(HCAP*DELZLK)
             ENDIF
          ENDIF
          IF(SNO(I).GT.0.0)    THEN
              ROFN(I)=ROFN(I)-SNO(I)/DELT
              HTCS(I)=HTCS(I)+HCPSNO(I)*TSNOW(I)*SNO(I)/(RHOSNO(I)*DELT)
          ENDIF
      ENDDO
C
C-----------------------------------------------------------------------
C     * LAKE DRAG COEFFICIENTS 
C
      CALL DRCOEFL (CDML,CDHL,DRAGL,VA,T0,TA,QA,PRES,ZREFM,ZREFH,FICE,
     1              FLS,ILG,IL1,IL2)
C-----------------------------------------------------------------------
C     * TOTAL SOLAR RADIATION, AND WATER FRICTION VELOCITY
C
      DO 150 I=IL1,IL2
          QSWIN(I) = QSWINV(I) + QSWINI(I)
          IF (LKICEH(I) .LE. 0) THEN
              USTAR(I)=VA(I)*SQRT(CDML(I)*RHOAIR(I)/RHOW)
          ELSE
              USTAR(I)=0.0            !no wind stress through ice
          ENDIF
150   CONTINUE
C
C------------------------
C REMOVE STATIC INSTABILITY IF PRESENT BY MIXING WITH ADJACENT LAYER
C  - include skin layer if no ice is present
C  -  Sept 2, 2011 M MacKay
C
      CALL FREECONV(LKICEH,T0,TLAK,RHOIW,NLAK,NLAKMAX,ILG,IL1,IL2)
C
C-----------------------------------------------------------------------
C --- * COMPUTE WATER EXTINCTION COEFFICIENTS
C
      CALL LKTRANS (CQ1A,CQ1B,CQ2A,CQ2B,CQ3A,CQ3B,BLAK,IL1,IL2,ILG,
     1              CQ1BI,CQ2BI,CQ3BI)
C
C-----------------------------------------------------------------------
C --- * COMPUTE SURFACE ENERGY BALANCE FOR CURRENT TIMESTEP AND STEP
C --- * FORWARD SKIN TEMP T0.  COMPUTE ICE COVER IN SKIN LAYER.
C
      CALL TSOLVL(TLAK,T0,LKICEH,Q0,F0,QSURFL, 
     1            FSGL,FLGL,HFSL,HEVL,QFL,ALVSL,ALIRL,
     2            QSWIN,QLWIN,CSZ,TA,QA,VA,PRES,RHOAIR,CDHL,
     3            GZEROSL,QTRANSL,HTCL,FLS,FICE,ALBW,ALBI,
     4            CQ1A,CQ1B,CQ2A,CQ2B,CQ3A,CQ3B,
     5            CQ1BI,CQ2BI,CQ3BI,G0,
     6            NLAKMAX,ILG,IL1,IL2   )
C
C-----------------------------------------------------------------------
C --- * COMPUTE SOLAR FLUX (QFLX) FOR CURRENT TIMESTEP
C        include attenuation through ice (including leads) if present
C
      DO 200 I=IL1,IL2
          ICEBOT=RHOIW*LKICEH(I)
          ICETOP=LKICEH(I)-ICEBOT
          DO 180 J=1,NLAK(I)
              Z=DELSKIN + DELZLK*J 
              IF ( LKICEH(I) .LE. 0.0) THEN        !NO ICE 
                  ATTEN1=CQ1B(I)*Z
                  ATTEN2=CQ2B(I)*Z
                  ATTEN3=CQ3B(I)*Z
              ELSE 
                 IF (ICEBOT .GT. Z) THEN        !Z inside ice
                     ATTEN1=FICE(I)*(CQ1BI(I)*(Z+ICETOP)) +
     >                      (1.-FICE(I))*CQ1B(I)*Z
                     ATTEN2=FICE(I)*(CQ2BI(I)*(Z+ICETOP)) +
     >                      (1.-FICE(I))*CQ2B(I)*Z
                     ATTEN3=FICE(I)*(CQ3BI(I)*(Z+ICETOP)) +
     >                      (1.-FICE(I))*CQ3B(I)*Z
                 ELSE
                  ATTEN1=FICE(I)*(CQ1BI(I)*LKICEH(I)+CQ1B(I)*(Z-ICEBOT))
     >                 + (1.-FICE(I))*CQ1B(I)*Z
                  ATTEN2=FICE(I)*(CQ2BI(I)*LKICEH(I)+CQ2B(I)*(Z-ICEBOT))
     >                 + (1.-FICE(I))*CQ2B(I)*Z
                  ATTEN3=FICE(I)*(CQ3BI(I)*LKICEH(I)+CQ3B(I)*(Z-ICEBOT))
     >                 + (1.-FICE(I))*CQ3B(I)*Z
                 ENDIF
              ENDIF
              QFLX(I,J)=FSGL(I)*(CQ1A(I)*EXP(-ATTEN1) +
     >                        CQ2A(I)*EXP(-ATTEN2) +
     >                        CQ3A(I)*EXP(-ATTEN3) )
180       CONTINUE
200   CONTINUE
C
C-----------------------------------------------------------------------
C --- * COMPUTE CONDUCTIVE HEAT FLUX (FFLX) FOR CURRENT TIMESTEP
C --- * THERMAL CONDUCTIVITY IS WEIGHTED AVERAGE OF ICE AND WATER
C --- * IF ICE IS PRESENT IN LAYER
C
      DO 300 I=IL1,IL2
        ICEBOT=RHOIW*LKICEH(I)
        ICETOP=LKICEH(I)-ICEBOT
        DO 250, J=1,NLAK(I)-1
          ZTOP=DELSKIN + DELZLK*(J -1)
          ZBOT=DELSKIN + DELZLK*J
          IF (ICEBOT .GE. ZBOT) THEN 
            FFLX(I,J)=(-TCICE/DELZLK)*(TLAK(I,J+1)-TLAK(I,J))
          ELSE IF (ICEBOT .LT. ZBOT .AND. ICEBOT .GT. ZTOP) THEN
            TC=((ICEBOT-ZTOP)*TCICE + (ZBOT-ICEBOT)*TCW)/DELZLK
            FFLX(I,J)=(-TC/DELZLK)*(TLAK(I,J+1)-TLAK(I,J))
          ELSE
            FFLX(I,J)=(-TCW/DELZLK)*(TLAK(I,J+1)-TLAK(I,J))
          ENDIF
250     CONTINUE
        NLEV=NLAK(I)
C ---* COMPUTE THERMAL FLUX AT LAKE BOTTOM INTO SEDIMENT
C ---* ASSUMES LAKE DOES NOT FREEZE TO BOTTOM
C ---* (ADIABATIC BC RECOVERED WHEN TCSED=0)
        TSEDT=( (TCSED*TSED(I)/DSED)+(TCW*TLAK(I,NLEV)/DELZLK) )/
     >        ( (TCSED/DSED)+(TCW/DELZLK) )
        FFLX(I,NLEV)= (-2.0*TCW/DELZLK)*(TSEDT-TLAK(I,NLEV))
        FFLX(I,NLEV)=0.0    !adiabatic lower B.C.
300   CONTINUE
C
C-----------------------------------------------------------------------
C ---* COMPUTE TEMPERATURE PROFILE (TLAK) BEFORE TURBULENT MIXING 
C    * FOR NEXT TIMESTEP.  
C    * HEAT CAPACITY OF LAYER IS WEIGHTED AVERAGE OF WATER AND ICE IF
C    * NECESSARY
C
      DO 400 I=IL1,IL2
        ICEBOT=RHOIW*LKICEH(I)
        ICETOP=LKICEH(I)-ICEBOT
        ICEBOT0=RHOIW*LKICEH0(I)
        ICETOP0=LKICEH0(I)-ICEBOT
C
C --COLUMN  --- TEMP BEFORE MELT/FREEZE
        DO 310, J=1,NLAK(I)
          TLAK0(J)=TLAK(I,J)
          ZTOP=DELSKIN + DELZLK*(J -1)
          ZBOT=DELSKIN + DELZLK*J
          IF (ICEBOT .GE. ZBOT) THEN 
            HCAP=HCPICE
          ELSE IF (ICEBOT .LE. ZTOP) THEN
            HCAP=HCPW
          ELSE 
            Z=ICEBOT-ZTOP
            HCAP=(Z*HCPICE + (DELZLK-Z)*HCPW)/DELZLK
          ENDIF
          IF (J .EQ. 1) THEN
            EFLUX=F0(I)-FFLX(I,1)+Q0(I)-QFLX(I,1)
          ELSE
            EFLUX=FFLX(I,J-1)-FFLX(I,J)+QFLX(I,J-1)-QFLX(I,J)
          ENDIF
          TLAK(I,J)=TLAK(I,J) + (DELT/(DELZLK*HCAP))*EFLUX
310     CONTINUE
C --UPDATE SEDIMENT TEMPERATURE
        NLEV=NLAK(I)
        FFLXSED=(-2.0*TCSED/DSED)*(TSEDB-TSED(I))
        TSED(I)=TSED(I) + (DELT/(DSED*HCPSED))*
     >          (FFLX(I,NLEV)-FFLXSED+QSED*QFLX(I,NLEV))
C  
C   ICE GROWTH OR DECAY
C 
        DO 320, J=1,NLAK(I)
          ZTOP=DELSKIN + DELZLK*(J -1)
          ZBOT=DELSKIN + DELZLK*J
          IF (J .EQ. 1) THEN
            EFLUX=F0(I)-FFLX(I,1)+Q0(I)-QFLX(I,1)
          ELSE
            EFLUX=FFLX(I,J-1)-FFLX(I,J)+QFLX(I,J-1)-QFLX(I,J)
          ENDIF
C
C --- FREEZING --------------------
C
          IF (EFLUX .LT. 0.0 .AND. ICEBOT0 .LT. ZBOT .AND.
     >                             ICEBOT0 .GE. ZTOP) THEN
C ----Net energy flux used to lower T to TFREZ
            IF (TLAK0(J) .GT. TFREZ) THEN
              ECOOL=(ZBOT-ICEBOT0)*HCPW*(TLAK0(J)-TFREZ)/DELT
            ELSE
              ECOOL=0.0
            ENDIF
C ----Remaining energy flux (if any) used to freeze ice
            EAVAIL=EFLUX+ECOOL
            IF (EAVAIL .LT. 0.0) THEN
              NEWICE=-(DELT/(RHOICE*CLHMLT))*EAVAIL
              LKICEH(I)=LKICEH(I)+NEWICE
              ICEBOT=RHOIW*LKICEH(I)
              TLAK(I,J)=TFREZ
C-----LIMIT ICE GROWTH TO THE CURRENT LAYER
              IF (ICEBOT .GT. ZBOT) THEN
                EHEAT=(RHOICE*CLHMLT*(ICEBOT-ZBOT))/DELT
                TLAK(I,J)=TLAK(I,J) - (EHEAT*DELT)/(DELZLK*HCPICE)
                LKICEH(I)=ZBOT/RHOIW
              ENDIF
            ENDIF
          ENDIF
C
C --- MELTING --------------------
C
          IF (EFLUX .GT. 0.0 .AND. ICEBOT0 .GT. ZTOP) THEN
C ----Net energy flux used to raise T to TFREZ
            ZICE=MIN(DELZLK, ICEBOT0-ZTOP)
            EHEAT=ZICE*HCPICE*(TFREZ-TLAK0(J))/DELT
C ----Remaining energy flux (if any) used to melt ice
            EAVAIL=EFLUX-EHEAT
            IF (EAVAIL .GT. 0.0) THEN
              NEWICE=-(DELT/(RHOICE*CLHMLT))*EAVAIL
              LKICEH(I)=LKICEH(I)+NEWICE
              ICEBOT=RHOIW*LKICEH(I)
              TLAK(I,J)=TFREZ
C-----LIMIT ICE MELT TO THE CURRENT LAYER
              IF (ICEBOT .LT. ZTOP) THEN
                EHEAT=RHOICE*CLHMLT*(ZTOP-ICEBOT)/DELT
                TLAK(I,J)=TFREZ + (EHEAT*DELT)/(DELZLK*HCPW)
                LKICEH(I)=ZTOP/RHOIW
              ENDIF
            ENDIF
          ENDIF
320     CONTINUE
400   CONTINUE

C-----------------------------------------------------------------------
C ---* COMPUTE MIXED LAYER DEPTH (HDPTH), TKE, SHEAR FLOW (DELU)
C    * FOR NEXT TIMESTEP
C
      CALL MIXLYR(DTEMP,Q0,NLAK,USTAR,IL1,IL2,ILG,NLAKMAX,
     1              HDPTH,TKE,DELU,FQU,BFLX,DISS,EXPW,FSGL,
     2              FSHEAR,FENTRA,HLAK,LLAK,GRED,TRAN,
     3              CQ1A,CQ1B,CQ2A,CQ2B,CQ3A,CQ3B,RHOMIX,
     4              FLGL,HFSL,HEVL,LKICEH)
C
C-----------------------------------------------------------------------
C ---* MIX TEMP OVER MIXED LAYER (now mass weighted)
C
      DO 600 I=IL1,IL2
       ICEBOT=RHOIW*LKICEH(I)
C
       Z2=DELZLK+DELSKIN
       ZBOT=DELSKIN+DELZLK*NLAK(I)
       IF (HDPTH(I) .LT. Z2) THEN   !fully stratified: no mixing
         JMIX=1
         ZMIX=DELZLK+DELSKIN
       ELSE IF (HDPTH(I) .GE. ZBOT) THEN   !fully mixed
         JMIX=NLAK(I)
         ZMIX=ZBOT
       ELSE
         DO 510, J=2,NLAK(I)
           Z=DELSKIN + DELZLK*J
           IF (HDPTH(I) .LT. Z) EXIT
510      CONTINUE
         JMIX=J-1
         ZMIX=Z-DELZLK
       ENDIF
C ---------------------------------------------------------------------------
C -- MIXING UNDER ICE ALLOWED (ie temp mixed between bottom of mixed layer
C                              and bottom of ice cover)
C ---------------------------------------------------------------------------
        IF (LKICEH(I) .LE. 0.0) THEN
          TC1=T0(I)-TFREZ
          CALL EQNST(XXX,RHO1,TC1,0.05)
          TBAR=DELSKIN*RHO1*T0(I)
          MASS=DELSKIN*RHO1
        ELSE
          TBAR=0.0
          MASS=0.0
        ENDIF
        DO 520, J=1,JMIX
          ZTOP=DELSKIN + (J-1)*DELZLK
          ZBOT=ZTOP+DELZLK
          IF (ICEBOT .LE. ZTOP) THEN
           TC1=TLAK(I,J)-TFREZ
           CALL EQNST(XXX,RHO1,TC1,ZBOT)
           TBAR=TBAR + RHO1*TLAK(I,J)*DELZLK
           MASS=MASS + RHO1*DELZLK
          ENDIF
520     CONTINUE
        IF ((JMIX .GE. 2) .AND. ((ZMIX-ICEBOT).GE.DELZLK) ) THEN
          TMIX=TBAR/MASS
        ELSE
          TMIX=TLAK(I,1)
        ENDIF  
C-----------------------------------------------------------------------
C MIX TEMPERATURES: include skin layer if no ice 
C-----------------------------------------------------------------------
C--Mix skin with first layer temperature
C        IF ( (LKICEH(I).LE.0.0) .AND. (JMIX.LT.2) ) THEN
        IF ( (LKICEH(I).LE.0.0) .AND. (JMIX.EQ.1) ) THEN
          TC1=T0(I)-TFREZ
          TC2=TLAK(I,1)-TFREZ
          CALL EQNST(XXX,RHO1,TC1,0.05)
          CALL EQNST(XXX,RHO2,TC2,0.5)
          T0(I) = (RHO1*DELSKIN*T0(I) + RHO2*DELZLK*TLAK(I,1))/
     1             (RHO1*DELSKIN + RHO2*DELZLK)
          TLAK(I,1)=T0(I)
        ELSE IF ( (LKICEH(I).LE.0.0) .AND. (JMIX.GE.2) ) THEN
          T0(I)=TMIX
          DO 525, J=1,JMIX
             TLAK(I,J)=TMIX
525       CONTINUE
C
C--- MIXING UNDER ICE
        ELSE IF ((JMIX .GE. 2) .AND. ((ZMIX-ICEBOT).GE.DELZLK) ) THEN
C          print*, "MIXING UNDER ICE"
          DO 530, J=1,JMIX
            ZTOP=DELSKIN + (J-1)*DELZLK
            IF (ICEBOT .LE. ZTOP) THEN
             TLAK(I,J)=TMIX
            ENDIF
530       CONTINUE
        ENDIF
C======================================================================
C ---* COMPUTE TEMPERATURE, DENSITY, EXPANSIVITY OF MIXED LAYER WATER
C      EQN OF STATE FROM FARMER AND CARMACK, 1982
C
       TCMIX(I)=TMIX-TFREZ
       JMIXP1=MIN(NLAK(I),JMIX+1)
       CALL EQNST(EXPW(I),RHOMIX(I),TCMIX(I),HDPTH(I))
       CALL EQNST(XXX,RHO1,TLAK(I,JMIXP1)-TFREZ,HDPTH(I))
       GRED(I) = GRAV*ABS(RHO1-RHOMIX(I))/RHOW
       IF (GRED(I).LT.0.)        CALL XIT('CLASSL',-2)
C
C-----------------------------------------------------------------------
C ---* MIX TEMPERATURE IN THERMOCLINE LAYER 
C          DISABLED FOR NOW: JAN 2013 (M.MACKAY)
C
C--Compute thermocline layer thickness (DELTHRM)
C--Limit allowed values 
C
      IF (LKICEH(I) .LE. 0.0) THEN 
       IF (GRED(I) .GT. 0.0) THEN
        DELTHRM=0.3*DELU(I)*DELU(I)/GRED(I)
       ELSE
        DELTHRM=0.0
       ENDIF
       IF (DELTHRM.GT.DELMAX) DELTHRM=DELMAX 
       IF (DELTHRM.LT.DELMIN) DELTHRM=DELMIN 

       HTOP=HDPTH(I)-(DELTHRM/2.)
       HBOT=HDPTH(I)+(DELTHRM/2.)
       DO 540, J=1,NLAK(I)
         Z=DELZLK*J
         IF (HTOP .LT. Z) EXIT
540    CONTINUE
       JTOP=J-1
       IF (JTOP.LT.1) JTOP=1
       ZTOP=DELZLK*JTOP
       TTOP=TLAK(I,JTOP)

       DO 550, J=1,NLAK(I)
         Z=DELZLK*J
         IF (HBOT .LT. Z) EXIT
550    CONTINUE
       JBOT=J-1
       IF (JBOT.LT.1) JBOT=1
       ZBOT=DELZLK*JBOT
       TBOT=TLAK(I,JBOT)
       IF (JBOT.LT.JTOP)       CALL XIT('CLASSL',-3)

C-DISABLED
C-       IF (JBOT.GT.JTOP) THEN
C-        DO 560, J=JTOP,JBOT
C-          Z=DELZLK*J
C-          TLAK(I,J)=TTOP+((Z-ZTOP)*(TBOT-TTOP)/(ZBOT-ZTOP))
C-560     CONTINUE
C-       ENDIF

C--Compute temperature jump beneath mixed layer
C--
       IF (JMIX .LT. NLAK(I)) THEN
          DTEMP(I)=TMIX-TLAK(I,JBOT)   !see Spigel et al 1986
       ELSE 
          DTEMP(I)=0.
       ENDIF
      ELSE 
        DTEMP(I)=0.
        DELTHRM=0.
      ENDIF
600   CONTINUE
C--Compute Wedderburn number diagnostic
C--
      DO 605 I=IL1,IL2
       IF  (LKICEH(I) .LE. 0.0 .AND. USTAR(I) .GT. 0.0 ) THEN
         WEDB=GRED(I)*HDPTH(I)*HDPTH(I)/(LLAK(I)*USTAR(I)*USTAR(I))
       ELSE
         WEDB=-999   !because USTAR=0
       ENDIF
C--Compute heat of melting/freezing for energy balance diagnostic
C--
       HMFL(I) = (LKICEH(I)-LKICEH0(I))*RHOICE*CLHMLT/DELT
C
       OSW(I) = QSWIN(I) - FLS(I)*(QSWNS(I)-QTRANSL(I)) - FSGL(I)
C
C--RESET SNICEH IF ICE HAS COMPLETELY MELTED; ENSURE CONSISTENCY BETWEEN
C--FICE AND LKICEH
C
       IF  (LKICEH(I) .LE. 0.0 ) SNICEH(I)=0.0
       ICELIM=LLAK(I)*1.0E-5
       FICE(I)=MIN(ICELIM,LKICEH(I))/ICELIM
C-----------------------------------------------------------------------
C ---* WRITE OUTPUT FOR THIS TIMESTEP
C
C      WRITE(71,6010) G0(I),F0(I),FSGL(I),
C     1   Q0(I),FLGL(I),HFSL(I),HEVL(I),T0(I),LKICEH(I),SNO(I),
C     2   RHOSNI(I)*S(I),RHOW*R(I),OSW(I)
C      WRITE(72,6020) (TLAK(I,J)-TFREZ,J=1,NLAK(I))
C      WRITE(73,6030) FQU(I),BFLX(I),DISS(I),
C     1               TKE(I),DELU(I),HDPTH(I),JMIX,ZMIX,TMIX,DTEMP(I),
C     2               FSHEAR(I),FENTRA(I)
C      WRITE(74,6040) USTAR(I),GRED(I),WEDB,
C     1               HDPTH(I),DELTHRM,DELU(I),
C     2               ZREFM(I),VA(I),CDML(I)
C      WRITE(75,6050) TSNOW(I)-TFREZ,WSNOW(I),
C     1               RHOSNO(I), ZSNOW(I),FLS(I)
C      WRITE(76,6060) QSWNS(I),QTRANSL(I),
C     1               QLWIN(I)-QLWOS(I),QSENSS(I),QEVAPS(I),
C     2               QMELTS(I),GZEROSL(I),CFLUXS(I)

605   CONTINUE
6010  FORMAT(1X,8F8.2,2F6.3,3E10.3)
6020  FORMAT(1X,100F7.2)
6030  FORMAT(1X,4E10.2,F5.2,F6.2,I3,3F7.2,2E10.2)
6040  FORMAT(1X,3E10.3,3F7.2,F8.3,F8.3,E10.3)
6050  FORMAT(1X,5E10.3)
6060  FORMAT(1X,8E10.3)
C                                                                       
C     * SCREEN LEVEL DIAGNOSTICS.                                                    
C                                                                       
      DO I=IL1,IL2
          CDM(I)=FLS(I)*CDMS(I)+(1.0-FLS(I))*CDML(I)
          CDH(I)=FLS(I)*CDHS(I)+(1.0-FLS(I))*CDHL(I)
          DRAG(I)=FLS(I)*DRAGS(I)+(1.0-FLS(I))*DRAGL(I)
          ZOM(I)=ZREFM(I)/EXP(VKC/SQRT(DRAG(I)))
          ZOH(I)=ZOM(I)/3.0
          TSURF(I)=FLS(I)*TZEROS(I)+(1.0-FLS(I))*T0(I)
          QSURF(I)=FLS(I)*QZEROS(I)+(1.0-FLS(I))*QSURFL(I)
          ALVS(I)=FLS(I)*ALVSSN(I)+(1.0-FLS(I))*ALVSL(I)
          ALIR(I)=FLS(I)*ALIRSN(I)+(1.0-FLS(I))*ALIRL(I)
      ENDDO
C
      IF(ISLFD.EQ.0)                                         THEN   
          DO I=IL1,IL2                                            
              FACTM=ZDIAGM(I)+ZOM(I)  
              FACTH=ZDIAGH(I)+ZOM(I)   
              RATIOM=SQRT(CDM(I))*LOG(FACTM/ZOM(I))/VKC              
              RATIOM=MIN(RATIOM,1.)                                   
              RATIOH=SQRT(CDM(I))*LOG(FACTH/ZOH(I))/VKC              
              RATIOH=MIN(RATIOH,1.)                                   
              IF(TSURF(I).GT.TA(I))                THEN
                  RATIOH=RATIOH*CDH(I)/CDM(I)                         
                  RATIOH=MIN(RATIOH,(FACTH/ZREFH(I))**(1./3.))         
              ENDIF                                                   
              ST(I)=TSURF(I)-(MIN(RATIOH,1.))*(TSURF(I)-TA(I))       
              SQ(I)=QSURF(I)-(MIN(RATIOH,1.))*(QSURF(I)-QA(I))       
              SU(I)=RATIOM*UWIND(I)                                  
              SV(I)=RATIOM*VWIND(I)                                  
          ENDDO
C                                                                       
          CALL SCREENRH(SH,ST,SQ,PRES,FTOT,ILG,IL1,IL2)           
C                                                                       
      ELSEIF(ISLFD.EQ.1)                                        THEN
          CALL SLDIAG(SU,SV,ST,SQ,    
     1                CDM,CDH,UWIND,VWIND,TA,QA,                 
     2                TSURF,QSURF,ZOM,ZOH,FTOT,ZREFM,                 
     3                ZDIAGM,ZDIAGH,ILG,IL1,IL2,JL)                     
C                                                                       
          CALL SCREENRH(SH,ST,SQ,PRES,FTOT,ILG,IL1,IL2)           
C                                                                       
      ELSEIF(ISLFD.EQ.2)                                        THEN
          CALL DIASURFZ(SU,SV,ST,SQ,ILG,UWIND,VWIND,TSURF,QSURF,
     1                  ZOM,ZOH,ILMO,ZREFM,HBL,UE,FTEMP,FVAP,   
     2                  ZDIAGM,ZDIAGH,RADJ,FTOT,IL1,IL2,JL)     
      ENDIF                                                         
C                                                                       
      DO I=IL1,IL2                                              
          FSGS(I) =FLS(I)*(QSWNS(I)-QTRANSL(I))           
          FLGS(I) =FLS(I)*(QLWIN(I)-QLWOS(I))            
          HFSS(I) =FLS(I)*QSENSS(I)                     
          HEVS(I) =FLS(I)*QEVAPS(I)                     
          HTCS(I) =HTCS(I)-(FLS(I)*GZEROSL(I))
          HTCL(I) =HTCL(I)+(FLS(I)*GZEROSL(I))
          QLWAVG(I)=FLS(I)*QLWOS(I)+(1.0-FLS(I))*QLWIN(I)-FLGL(I)
          QSENS(I)=HFSL(I)+HFSS(I)
          TFLUX(I)=-QSENS(I)/(RHOAIR(I)*SPHAIR)
          QEVAP(I)=HEVL(I)+HEVS(I)
          EVAP(I)=QFL(I)+QFN(I)
          QFLUX(I)=-EVAP(I)/RHOAIR(I)
          EVPPOT(I)=EVAP(I)
          EVAPB(I)=1.0
          GT(I)=FLS(I)*TZEROS(I)+(1.0-FLS(I))*T0(I)
      ENDDO
C                                                                       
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
