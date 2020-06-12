#include "cppdef_config.h"
!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
C     * Mar 16/2019 - J. Cole     - Add  3-hour 2D fields (CF3hr,E3hr)
C     * Nov 29/2018 - J. Cole     - Add/adjust tendencies
C     * Nov 02/2018 - J. Cole     - Add radiative flux profiles
C     * Nov 03/2018 - M.Lazare.   - Added GSNO and FNLA.
C     *                           - Added 3HR save fields.
C     * Oct 01/2018 - S.Kharin.   - Add XTVIROS for sampled burdens.
C     * Aug 23/2018 - Vivek Arora - Remove PFHC and PEXF
C     * Aug 21/2018 - M.Lazare.     Remove {ALSW,ALLW}.
C     * Aug 14/2018 - M.Lazare.     Remove MASKROW,GTROL.
C     * Aug 14/2018 - M.Lazare.     Remove {GTM,SICP,SICM,SICNP,SICM}.
C     * Aug 01/2018 - M.Lazare.     Remove {OBEG,OBWG,RES,GC}.
C     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
C     *                           - Removed non-transient aerosol emission cpp blocks.
C     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to
C     *                             PAL/ROL.
C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
C     *                             PAL/ROL.
C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
C     * Feb 06/2018 - M.Lazare.    - Add {FTOX,FTOY} and {TDOX,TDOY}. Also PHIEROW.
C     * Nov 01/2017 - J. Cole.     - Add arrays to support CMIP6 stratospheric
C     *                              aerosols.
C     * Aug 10/2017 - M.Lazare.    - Add FNROT.
C     *                            - FLAK->{FLKR,FLKU}.
C     *                            - LICN->GICN.
C     *                            - Add lakes arrays.
C     *                            - WSNOROT dimension changed from
C     *                              to IM to support use over
C     *                              sea/lake ice.
C     * Aug 07/2017 - M.Lazare.    - Initial Git verison.
C     * Mar 26/2015 - M.Lazare.    Final version for gcm18:
C     *                            - Unused {CSTROL,CLTROL} removed.
C     *                            - Add (for NEMO/CICE support):
C     *                              HSEAROL,RAINSROL,SNOWSROL
C     *                              OBEGROL,OBWGROL,BEGOROL,BWGOROL,
C     *                              BEGIROL,HFLIROL,
C     *                              HSEAROL,RAINSROL,SNOWSROL.
C     *                            - Remove: FTILROW.
C     *                            - Add (for harmonization of field
C     *                              capacity and wilting point between
C     *                              CTEM and CLASS): THLWROT.
C     *                            - Add (for soil colour index look-up
C     *                              for land surface albedo):
C     *                              ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
C     *                              SOCIROT.
C     *                            - Add (for fractional land/water/ice):
C     *                              SALBROT,CSALROT,EMISROW,EMISROT,
C     *                              WRKAROL,WRKBROL,SNOROWO.
C     *                            - Add (for PLA):
C     *                              PSVVROW,PDEVROW,PDIVROW,PREVROW,PRIVROW.
C     * Feb 04/2014 - M.Lazare.    Interim version for gcm18:
C     *                            - NTLD used instead of IM for land-only
C     *                              mosaic fields.
C     *                            - FLAKROW,FLNDROW,GTROT,LICNROW added.
C     * Nov 19/2013 - M.Lazare.    Cosmetic: Remove {GFLX,GA,HBL,ILMO,PET,UE,
C     *                                      WTAB,ROFS,ROFB) "ROT" arrays.
C     * Jul 10/2013 - M.Lazare/    Previous version compak11 for gcm17:
C     *               K.Vonsalzen/ - FSF added as prognostic field
C     *               J.Cole/        rather than residual.
C     *                            - Extra diagnostic microphysics
C     *                              fields added:
C     *                              {SEDI,RLIQ,RICE,RLNC,CLIQ,CICE,
C     *                               VSEDI,RELIQ,REICE,CLDLIQ,CLDICE,CTLNC,CLLNC}.
C     *                            - New emission fields:
C     *                              {SBIO,SSHI,OBIO,OSHI,BBIO,BSHI} and
C     *                              required altitude field ALTI.
C     *                            - Many new aerosol diagnostic fields
C     *                              for PAM, including those for cpp options:
C     *                              "pfrc", "xtrapla1" and "xtrapla2".
C     *                            - The following fields were removed
C     *                              from the "aodpth" cpp option:
C     *                              {SAB1,SAB2,SAB3,SAB4,SAB5,SABT} and
C     *                              {SAS1,SAS2,SAS3,SAS4,SAS5,SAST},
C     *                              (both PAK and PAL).
C     *                            - Due to the implementation of the mosaic
C     *                              for CLASS_v3.6, prognostic fields
C     *                              were changed from PAK/ROW to PAT/ROT,
C     *                              with an extra "IM" dimension (for
C     *                              the number of mosaic tiles).
C     *                            - The instantaneous band-mean values for
C     *                              solar fields are now prognostic
C     *                              as well:{FSDB,FSFB,CSDB,CSFB,FSSB,FSSCB}.
C     *                            - Removed "histemi" fields.
C     * NB: The following are intermediate revisions to frozen gcm16 code
C     *     (upwardly compatible) to support the new CLASS version in development:
C     * Oct 19/2011 - M.Lazare.    - Add THR,THM,BI,PSIS,GRKS,THRA,HCPS,TCS,THFC,
C     *                              PSIW,ALGD,ALGW,ZBTW,ISND,IGDR.
C     * Oct 07/2011 - M.Lazare.    - Add GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
C     * Jul 13/2011 - E.Chan.      - For selected variables, add new tile
C     *                              versions (ROT) or convert from ROW to ROT.
C     *                            - Add TPND, ZPND, TAV, QAV, WSNO, TSFS.
C     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION COMROW10 FOR GCM16:
C     *               K.VONSALZEN/ - MODIFY FIELDS TO SUPPORT A NEWER
C     *               J.COLE/        VERSION OF COSP WHICH INCLUDES
C     *               Y.PENG.        THE MODIS, MISR AND CERES AND
C     *                              SAVE THE APPROPRIATE OUTPUT.
C     *                            - REMOVE {FSA,FLA,FSTC,FLTC} AND
C     *                              REPLACE BY {FSR,OLR,FSRC,OLRC}.
C     *                            - NEW CONDITIONAL DIAGNOSTIC OUTPUT
C     *                              UNDER CONTROL OF "XTRADUST" AND
C     *                              "AODPTH".
C     *                            - ADDITIONAL MAM RADIATION OUTPUT
C     *                              FIELDS {FSAN,FLAN}.
C     *                            - ADDITIONAL CORRELATED-K OUTPUT
C     *                              FIELDS: "FLG", "FDLC" AND "FLAM".
C     *                            - "FLGROL_R" IS ACTUAL CALCULATED
C     *                              RADIATIVE FORCING TERM INSTEAD
C     *                              OF "FDLROL_R-SIGMA*T**4".
C     *                            - INCLUDE "ISEED" FOR RANDOM NUMBER
C     *                              GENERATOR SEED NOW CALCULATED
C     *                              IN MODEL DRIVER INSTEAD OF PHYSICS.
C     * MAY 02/2010 - M.LAZARE/    PREVIOUS VERSION COMROW9I FOR GCM15I:
C     *               K.VONSALZEN/ - ADD FSOPAL/FSOROL ("FSOL").
C     *               J.COLE.      - ADD FIELDS {RMIX,SMIX,RREF,SREF}
C     *                              FOR COSP INPUT, MANY FIELDS FOR
C     *                              COSP OUTPUT (WITH DIFFERENT OPTIONS)
C     *                              AND REMOVE PREVIOUS DIRECT ISCCP
C     *                              FIELDS.
C     *                            - ADD NEW DIAGNOSTIC FIELDS:
C     *                              SWA (PAK/ROW AND PAL/ROL),SWX,SWXU,
C     *                              SWXV,SRH,SRHN,SRHX,FSDC,FSSC,FDLC
C     *                              AND REMOVE: SWMX.
C     *                            - FOR CONVECTION, ADD: DMCD,DMCU AND
C     *                              REMOVE: ACMT,DCMT,SCMT,PCPS,CLDS,
C     *                              LHRD,LHRS,SHRD,SHRS.
C     *                            - ADD FIELDS FOR CTEM UNDER CONTROL
C     *                              OF NEW CPP DIRECTIVE: "COUPLER_CTEM".
C     *                            - ADD NEW FIELDS FOR COUPLER: OFSG,
C     *                              PHIS,PMSL,XSRF.
C     *                            - PREVIOUS UPDATE DIRECIVE "HISTEMI"
C     *                              CONVERTED TO CPP:
C     *                              "TRANSIENT_AEROSOL_EMISSIONS" WITH
C     *                              FURTHER CHOICE OF CPP DIRECTIVES
C     *                              "HISTEMI" FOR HISTORICAL OR
C     *                              "EMISTS" FOR FUTURE EMISSIONS.
C     *                              THE "HISTEMI" FIELDS ARE THE
C     *                              SAME AS PREVIOUSLY. FOR "EMISTS",
C     *                              THE FOLLOWING ARE ADDED (BOTH PAK/ROW
C     *                              AND PAL/ROL SINCE INTERPOLATED):
C     *                              SAIR,SSFC,SSTK,SFIR,OAIR,OSFC,OSTK,OFIR,
C     *                              BAIR,BSFC,BSTK,BFIR. THE FIRST LETTER
C     *                              INDICATES THE SPECIES ("B" FOR BLACK
C     *                              CARBON, "O" FOR ORGANIC CARBON AND
C     *                              "S" FOR SULFUR), WHILE FOR EACH OF
C     *                              THESE, THERE ARE "AIR" FOR AIRCRAFT,
C     *                              "SFC" FOR SURFACE, "STK" FOR STACK
C     *                              AND "FIR" FOR FIRE, EACH HAVING
C     *                              DIFFERENT EMISSION HEIGHTS.
C     *                            - FOR THE CHEMISTRY, THE FOLLOWING
C     *                              FIELDS HAVE BEEN ADDED:
C     *                              DDD,DDB,DDO,DDS,WDLD,WDLB,WDLO,WDLS,
C     *                              WDDD,WDDB,WDDO,WDDS,WDSD,WDSB,WDSO,
C     *                              WDSS,ESD,ESFS,EAIS,ESTS,EFIS,ESFB,
C     *                              EAIB,ESTB,EFIB,ESFO,EAIO,ESTO,EFIO
C     *                              AND THE FOLLOWING HAVE BEEN REMOVED:
C     *                              ASFS,ASHP,ASO3,AWDS,DAFX,DCFX,DDA,DDC,
C     *                              ESBT,ESFF,EOFF,EBFF,EOBB,EBBB,ESWF,
C     *                              SFD,SFS,WDDA,WDDC,WDLA,WDLC,WDSA,WDSC,
C     *                              CDPH,CLPH,CSPH.
C     *                            - FAIRPAK/FAIRROW AND FAIRPAL/FAIRROL
C     *                              ADDED FOR AIRCRAFT EMISSIONS
C     *                            - O3CPAK/O3CROW AND O3CPAL/O3CROL
C     *                              ADDED FOR CHEMICAL OZONE INTERPOLATION.
C     *                            - UPDATE DIRECTIVES TURNED INTO
C     *                              CPP DIRECTIVES.
C     * FEB 20/2009 - M.LAZARE.    PREVIOUS VERSION COMROW9H FOR GCM15H:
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
C     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION COMROW9G FOR GCM15G:
C     *               M.LAZARE/    -  ADD NEW RADIATIVE FORCING ARRAYS
C     *               K.VONSALZEN/    (UNDER CONTROL OF "%DF RADFORCE").
C     *               X.MA.        - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
C     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
C     *                              TDEM->EDSO (UNDER CONTROL OF
C     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
C     *                              AND INSTANTANEOUS CLWT,CIDT.
C     *                            - New AEROCOM forcing fields:
C     *                              EBWA,EOWA,ESWA,EOST (each with accumulated
C     *                              and target),ESCV,EHCV,ESEV,EHEV,
C     *                              EBBT,EOBT,EBFT,EOFT,ESDT,ESIT,ESST,
C     *                              ESOT,ESPT,ESRT.
C     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,EBC,
C     *                              EOC,EOCF,ESO2,EVOL,HVOL.
c     * Jan 11/2007 - M.Lazare/    Previous version comrow9f for gcm15f:
c     *               J.Cole.      - Add isccp simulator fields from
c     *                              Jason.
c     *                            - Two extra new fields ("dmc" and "smc")
c     *                              under control of "%if def,xtraconv".
C     *                            - Remove "buoy" (now in physicff).
C===================================================================
C     * GENERAL PHYSICS ARRAYS.
C
      REAL LUINROW,LUIMROW,LRINROW,LRIMROW
      REAL ILMOROW,LLAKROW,LDMXROW,LZICROW
#if defined (flake)
      REAL LTAVROW,LTICROW,LTSNROW,LSHPROW
      REAL LTMXROW,LTWBROW,LZSNROW
#endif
#if defined (cslm)
      REAL NLKLROW
#endif
      REAL LAMNROT,LAMXROT,LNZ0ROT,MVROT
      REAL MVROW,NO3ROW,NH3ROW,NH4ROW,NO3ROL,NH3ROL,NH4ROL
      REAL LW_EXT_SA_ROW, LW_EXT_SA_ROL,
     &     LW_SSA_SA_ROW, LW_SSA_SA_ROL,
     &     LW_G_SA_ROW,   LW_G_SA_ROL
      REAL NTROW,N20ROW,N50ROW,N100ROW,N200ROW

      COMMON /ROW/ ALMCROW (ILG,ILEV) !< Description [units] ON="ALMC"
      COMMON /ROW/ ALMXROW (ILG,ILEV) !< Description [units] ON="ALMX"
      COMMON /ROW/ CICROW  (ILG,ILEV) !< Cloud ice [Kg/Kg] ON=" CIC"
      COMMON /ROW/ CLCVROW (ILG,ILEV) !< Deep convection cloud fraction [units] ON="CLCV"
      COMMON /ROW/ CLDROW  (ILG,ILEV) !< Cloud fraction [units] ON=" CLD"
      COMMON /ROW/ CLWROW  (ILG,ILEV) !< Cloud liquid water [Kg/Kg] ON=" CLW"
      COMMON /ROW/ CSALROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSALROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CVARROW (ILG,ILEV) !< Cloud variance [Kg/Kg] ON="CVAR"
      COMMON /ROW/ CVMCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ CVSGROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ H2O2ROL (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ H2O2ROW (ILG,ILEV) !< H2O2 Concentration [m3/m3(VMR)] ON="H2O2"
      COMMON /ROW/ HNO3ROL (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ HNO3ROW (ILG,ILEV) !< HNO3 Concentration [m3/m3(VMR)] ON="HNO3"
      COMMON /ROW/ HRLROW  (ILG,ILEV) !< Description [units] ON="HRLR"
      COMMON /ROW/ HRSROW  (ILG,ILEV) !< Description [units] ON="HRSR"
      COMMON /ROW/ HRLCROW (ILG,ILEV) !< Description [units] ON="HLCR"
      COMMON /ROW/ HRSCROW (ILG,ILEV) !< Description [units] ON="HSCR"
      COMMON /ROW/ NH3ROL  (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ NH3ROW  (ILG,ILEV) !< NH3 Concentration [m3/m3(VMR)] ON=" NH3"
      COMMON /ROW/ NH4ROL  (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ NH4ROW  (ILG,ILEV) !< NH4 Concentration [m3/m3(VMR)] ON=" NH4"
      COMMON /ROW/ NO3ROL  (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ NO3ROW  (ILG,ILEV) !< NO3 Concentration [m3/m3(VMR)] ON=" NO3"
      COMMON /ROW/ O3ROL   (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ O3ROW   (ILG,ILEV) !< O3 Concentration [m3/m3(VMR)] ON="  O3"
      COMMON /ROW/ O3CROL  (ILG,LEVOZC) !< Description [units] ON="LLLL"
      COMMON /ROW/ O3CROW  (ILG,LEVOZC) !< Description [units] ON="LLLL"
      COMMON /ROW/ OHROL   (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ OHROW   (ILG,ILEV) !< OH Concentration [m3/m3(VMR)] ON="  OH"
      COMMON /ROW/ OMETROW (ILG,ILEV) !< Vertical velocity (positive downwards) [Pa] ON="OMET"
      COMMON /ROW/ OZROL   (ILG,LEVOZ) !< Description [units] ON="LLLL"
      COMMON /ROW/ OZROW   (ILG,LEVOZ) !< Description [units] ON="LLLL"
      COMMON /ROW/ QWF0ROL (ILG,ILEV) !< Absolute value of moisture physics tendencies at time T0 [(Kg/Kg)/sec] ON="QWF0"
      COMMON /ROW/ QWFMROL (ILG,ILEV) !< Absolute value of moisture physics tendencies at time T-1 [(Kg/Kg)/sec] ON="QWFM"
      COMMON /ROW/ RHROW   (ILG,ILEV) !< Relative humidity [?] ON="  RH"
      COMMON /ROW/ SALBROL (ILG,NBS) !< SW band-specific surface albedo [units] ON="SALB"
      COMMON /ROW/ SALBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SCDNROW (ILG,ILEV) !< Shallow cumulus cloud droplet number concentration [1/m3] ON="SCDN"
      COMMON /ROW/ SCLFROW (ILG,ILEV) !< Shallow cumulus cloud fraction [units] ON="SCLF"
      COMMON /ROW/ SLWCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ SO4CROL (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ SO4CROW (ILG,ILEV) !< Sulphate MMR [Kg/Kg(MMR)] ON="SO4C"
      COMMON /ROW/ TACNROW (ILG,ILEV) !< Cloud optical depth [units] ON="TACN"
      COMMON /ROW/ TBNDROL (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBNDROW (ILG,ILEV) !< Description [units] ON="TBND"
      COMMON /ROW/ EA55ROL (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ EA55ROW (ILG,ILEV) !< Description [units] ON="EA55"
      COMMON /ROW/ WRKAROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ WRKBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ ZDETROW (ILG,ILEV) !< Convective liquid cloud water detrainment [Kg/Kg] ON="ZDET"
      COMMON /ROW/ SFRCROL (ILG,ILEV,NTRAC) !< Description [units] ON="   L"
      COMMON /ROW/ ALTIROW (ILG,ILEV) !< Description [units] ON="ALTI"
C
C     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
C     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
C
      COMMON /ROW/ FTOXROW (ILG,ILEV),FTOYROW (ILG,ILEV) !< Description [units] ON="FTOX"
      COMMON /ROW/ TDOXROW (ILG,ILEV),TDOYROW (ILG,ILEV) !< Description [units] ON="TDOX"
C
C     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
C     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
C     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
C
      COMMON /ROW/ PHIEROW(ILG) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ ALPHROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ BEGIROL (ILG) !< Net energy flux through bottom of atmosphere over seaice tile [W/m2] ON="BEGI"
      COMMON /ROW/ BEGKROL (ILG) !< Net energy flux through bottom of atmosphere over unresolved lake tile [W/m2] ON="BEGK"
      COMMON /ROW/ BEGLROL (ILG) !< Net energy flux through bottom of atmosphere over land tiles [W/m2] ON="BEGL"
      COMMON /ROW/ BEGOROL (ILG) !< Net energy flux through bottom of atmosphere over open ocean tile [W/m2] ON="BEGO"
      COMMON /ROW/ BEGROL  (ILG) !< Net energy flux through bottom of atmosphere [W/m2] ON=" BEG"
      COMMON /ROW/ BWGIROL (ILG) !< Net fresh water flux through bottom of atmosphere over seaice tile [Kg/(m2-sec)] ON="BWGI"
      COMMON /ROW/ BWGKROL (ILG) !< Net fresh water flux through bottom of atmosphere over unresolved lakes tile [Kg/(m2-sec)] ON="BWGK"
      COMMON /ROW/ BWGLROL (ILG) !< Net fresh water flux through bottom of atmosphere over land tiles [Kg/(m2-sec)] ON="BWGL"
      COMMON /ROW/ BWGOROL (ILG) !< Net fresh water flux through bottom of atmosphere over open ocean tile [Kg/(m2-sec)] ON="BWGO"
      COMMON /ROW/ BWGROL  (ILG) !< Net fresh water flux through bottom of atmosphere [Kg/(m2-sec)] ON=" BWG"
      COMMON /ROW/ CBMFROL (ILG) !< Cloud base mass flux [Mb/sec] ON="CBML"
      COMMON /ROW/ CHFXROW (ILG) !< Liquid water static energy at cloud base [J/(m2-sec)] ON="CHFX"
      COMMON /ROW/ CICTROW (ILG) !< Ice water path [Kg/m2] ON="CICT"
      COMMON /ROW/ CLBROL  (ILG) !< Instantaneous net clear- sky longwave flux at the surface [W/m2] ON="CLBL"
      COMMON /ROW/ CLBROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLDTROW (ILG) !< Total cloud fraction [units] ON="CLDT"
      COMMON /ROW/ CLDOROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLDOROW (ILG) !< Description [units] ON="CLDO"
      COMMON /ROW/ CLDAROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLDAROW (ILG) !< Description [units] ON="CLDA"
      COMMON /ROW/ CLWTROW (ILG) !< Liquid water path [Kg/m2] ON="CLWT"
      COMMON /ROW/ CQFXROW (ILG) !< Total water flux at cumulus cloud base [Kg/(m2-sec)] ON="CQFX"
      COMMON /ROW/ CSBROL  (ILG) !< Instantaneous net clear- sky solar flux at the surface [W/m2] ON="CSBL"
      COMMON /ROW/ CSBROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSDROL  (ILG) !< Instantaneous direct clear- sky solar flux at the surface [W/m2] ON="CSDL"
      COMMON /ROW/ CSDROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSFROL  (ILG) !< Instantaneous diffuse clear- sky solar flux at the surface [W/m2] ON="CSFL"
      COMMON /ROW/ CSFROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSZROL  (ILG) !< Instantaneous cosine of zenith angle [units] ON="CSZL"
      COMMON /ROW/ DELTROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ DMSOROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ DMSOROW (ILG) !< Oceanic DMS concentrations (Kettle) [Kg/Kg] ON="DMSO"
      COMMON /ROW/ EDMSROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EDMSROW (ILG) !< DMS land Emission [Kg/(m2-sec)] ON="EDMS"
      COMMON /ROW/ EMISROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EMISROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ ENVROW  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FDLCROW (ILG) !< Description [units] ON="FDLC"
      COMMON /ROW/ FDLCROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FDLROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FDLROW  (ILG) !< Incident longwave downward flux at the surface [W/m2] ON=" FDL"
      COMMON /ROW/ FLAMROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FLAMROW (ILG) !< Description [units] ON="FLAM"
      COMMON /ROW/ FLANROW (ILG) !< Description [units] ON="FLAN"
      COMMON /ROW/ FLANROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FLGCROW (ILG) !< Net clear-sky longwave flux at the surface [W/m2] ON="FLGC"
      COMMON /ROW/ FLGROW  (ILG) !< Net longwave downward flux at the surface [W/m2] ON=" FLG"
      COMMON /ROW/ FLGROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FLKRROW (ILG) !< Description [units] ON="FLKR"
      COMMON /ROW/ FLKUROW (ILG) !< Description [units] ON="FLKU"
      COMMON /ROW/ FLNDROW (ILG) !< Description [units] ON="FLND"
      COMMON /ROW/ FSAMROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSAMROW (ILG) !< Description [units] ON="FSAM"
      COMMON /ROW/ FSANROW (ILG) !< Description [units] ON="FSAN"
      COMMON /ROW/ FSANROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSDCROW (ILG) !< Description [units] ON="FSDC"
      COMMON /ROW/ FSDROL  (ILG) !< Instantaneous direct solar flux received at the surface [W/m2] ON="FSDL"
      COMMON /ROW/ FSDROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSDROW  (ILG) !< Direct solar flux received at the surface [W/m2] ON=" FSD"
      COMMON /ROW/ FSFROL  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSFROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSGCROW (ILG) !< Net clear-sky solar flux at the surface [W/m2] ON="FSGC"
      COMMON /ROW/ FSGIROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSGOROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSGROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSGROW  (ILG) !< Absorbed solar downward flux at the surface [W/m2] ON=" FSG"
      COMMON /ROW/ FSIROL  (ILG) !< Instantaneous near-IR solar flux received at the surface [W/m2] ON="FSIL"
      COMMON /ROW/ FSIROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSLOROL (ILG) !< Description [units] ON="FSLR"
      COMMON /ROW/ FSLOROW (ILG) !< Instantaneous solar flux at TOA in ?overlap? region between s/w and l/w [W/m2] ON="FSLO"
      COMMON /ROW/ FSOROW  (ILG) !< Incident solar flux at TOA [W/m2] ON=" FSO"
      COMMON /ROW/ FSRROW  (ILG) !< Description [units] ON=" FSR"
      COMMON /ROW/ FSRCROW (ILG) !< Description [units] ON="FSRC"
      COMMON /ROW/ FSSCROW (ILG) !< Description [units] ON="FSSC"
      COMMON /ROW/ FSSROW  (ILG) !< Incident solar downward flux at the surface [W/m2] ON=" FSS"
      COMMON /ROW/ FSVROL  (ILG) !< Instantaneous visible solar flux received at the surface [W/m2] ON="FSVL"
      COMMON /ROW/ FSVROW  (ILG) !< Incident visible solar downward flux at the surface [W/m2] ON=" FSV"
      COMMON /ROW/ FSVROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSDBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSDBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSFBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSFBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSDBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSDBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSFBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ CSFBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSSBROL (ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSSBROT (ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSSCBROL(ILG,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSSCBROT(ILG,IM,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ GAMROW  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ GICNROW (ILG) !< Description [units] ON="GICN"
      COMMON /ROW/ GTAROW  (ILG) !< Diurnally-averaged ground temperature [K] ON=" GTA"
      COMMON /ROW/ GTROW   (ILG) !< Ground temperature (current month) [K] ON="  GT"
      COMMON /ROW/ GTROT   (ILG,IM) !< Description [units] ON=" GTT"
      COMMON /ROW/ GTROX   (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ HFLROW  (ILG) !< Latent heat flux from surface into bottom of atmosphere [W/m2] ON=" HFL"
      COMMON /ROW/ HFSROW  (ILG) !< Sensible heat flux from surface into bottom of atmosphere [W/m2] ON=" HFS"
      COMMON /ROW/ HSEAROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFSGROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OLRROW  (ILG) !< Description [units] ON=" OLR"
      COMMON /ROW/ OLRCROW (ILG) !< Description [units] ON="OLRC"
      COMMON /ROW/ PARROL  (ILG) !< Instantaneous clear- sky solar flux in photosynthetic sub-band at the surface [W/m2] ON=" PAR"
      COMMON /ROW/ PARROT (ILG,IM) !< Description [units] ON="LLLL"
      COMMON /ROW/ PBLHROW (ILG) !< Height of planetary boundary layer [metres] ON="PBLH"
      COMMON /ROW/ PBLTROW (ILG) !< Top of planetary boundary layer level index [units] ON="PBLT"
      COMMON /ROW/ PCHFROW (ILG) !< Higher saving frequency convective precipitation rate [Kg/(m2-sec)] ON="PCHF"
      COMMON /ROW/ PCPCROW (ILG) !< Deep convective precipitation rate [Kg/(m2-sec)] ON="PCPC"
      COMMON /ROW/ PCPROW  (ILG) !< Total precipitation rate [Kg/(m2-sec)] ON=" PCP"
      COMMON /ROW/ PCPSROW (ILG) !< Shallow convection precipitation rate [Kg/(m2-sec)] ON="PCPS"
      COMMON /ROW/ PHISROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ PLHFROW (ILG) !< Higher saving frequency large-scale precipitation rate [Kg/(m2-sec)] ON="PLHF"
      COMMON /ROW/ PMSLROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSAROW  (ILG) !< Surface pressure [mb] ON=" PSA"
      COMMON /ROW/ PSHFROW (ILG) !< Description [units] ON="PSHF"
      COMMON /ROW/ PSIROW  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ PWATROM (ILG) !< Monthly-saved PWAT [Kg/m2] ON=" PWM"
      COMMON /ROW/ PWATROW (ILG) !< Atmosphere precipitable water [Kg/m2] ON="PWAT"
      COMMON /ROW/ QFSROW  (ILG) !< Moisture flux from surface into bottom of atmosphere [Kg/(m2-sec)] ON=" QFS"
      COMMON /ROW/ QFSLROL (ILG) !< Description [units] ON="QFSL"
      COMMON /ROW/ QFSOROL (ILG) !< Description [units] ON="QFSO"
      COMMON /ROW/ QFXROW  (ILG) !< Moisture surface flux (positive downward) [(Kg/Kg)  (m/sec)] ON=" QFX"
      COMMON /ROW/ QTPFROM (ILG) !< Monthly-saved vertically-integrated QTPF [Kg/(m2-sec)] ON=" QFM"
      COMMON /ROW/ QTPHROM (ILG) !< Monthly-saved vertically-integrated QTPH [Kg/(m2-sec)] ON=" QHM"
      COMMON /ROW/ QTPTROM (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ RAINSROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SICNROW (ILG) !< Sea-ice concentration (current month) [units] ON="SICN"
      COMMON /ROW/ SICROW  (ILG) !< Sea-ice mass (current month) [Kg/m2] ON=" SIC"
      COMMON /ROW/ SIGXROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SLIMROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SLIMRlw(ILG),SLIMRsh(ILG),SLIMRlh(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SNOROW  (ILG) !< Snow depth (water equivalent) (SK: should it be 'Snow mass'?) [Kg/m2] ON=" SNO"
      COMMON /ROW/ SNOROT  (ILG,IM) !< Description [units] ON="SNOT"
      COMMON /ROW/ SNOWSROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SQROW   (ILG) !< Screen level (2m) specific humidity [Kg/Kg] ON="  SQ"
      COMMON /ROW/ SRHROW  (ILG) !< Description [units] ON=" SRH"
      COMMON /ROW/ SRHNROW (ILG) !< Description [units] ON="SRHN"
      COMMON /ROW/ SRHXROW (ILG) !< Description [units] ON="SRHX"
      COMMON /ROW/ STMNROW (ILG) !< Daily minimum screen level (2m) temperaure [K] ON="STMN"
      COMMON /ROW/ STMXROW (ILG) !< Daily maximum screen- level (2m) temperature [K] ON="STMX"
      COMMON /ROW/ STROW   (ILG) !< Screen level (2m) temperature [K] ON="  ST"
      COMMON /ROW/ SUROW   (ILG) !< Anemometer-level (10m) zonal wind [m/sec] ON="  SU"
      COMMON /ROW/ SVROW   (ILG) !< Anemometer-level (10m) meridional wind [m/sec] ON="  SV"
      COMMON /ROW/ SWAROW  (ILG) !< Description [units] ON=" SWA"
      COMMON /ROW/ SWAROL  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SWXROW  (ILG) !< Description [units] ON=" SWX"
      COMMON /ROW/ SWXUROW (ILG) !< Description [units] ON="SWXU"
      COMMON /ROW/ SWXVROW (ILG) !< Description [units] ON="SWXV"
      COMMON /ROW/ TCVROW  (ILG) !< Top of convection level index [units] ON=" TCV"
      COMMON /ROW/ TFXROW  (ILG) !< Temperature surface flux (positive down) [K(m/sec)] ON=" TFX"
      COMMON /ROW/ UFSROW  (ILG) !< Zonal surface wind stress [N/m2] ON=" UFS"
      COMMON /ROW/ UFSROL  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ UFSIROL(ILG) !< Zonal surface wind stress over seaice tile [N/m2] ON="UFSI"
      COMMON /ROW/ UFSOROL(ILG) !< Zonal surface wind stress over open ocean tile [N/m2] ON="UFSO"
      COMMON /ROW/ VFSROW  (ILG) !< Meridional surface wind stress [N/m2] ON=" VFS"
      COMMON /ROW/ VFSROL  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ VFSIROL(ILG) !< Meridional surface wind stress over sea-ice tile [N/m2] ON="VFSI"
      COMMON /ROW/ VFSOROL(ILG) !< Meridional surface wind stress over open ocean tile [N/m2] ON="VFSO"
      COMMON /ROW/ RKMROW (ILG,ILEV) !< Momentum eddy diffusivities [units] ON=" RKM"
      COMMON /ROW/ RKHROW (ILG,ILEV) !< Temperature eddy diffusivities [units] ON=" RKH"
      COMMON /ROW/ RKQROW (ILG,ILEV) !< Water vapour eddy diffusivities [units] ON=" RKQ"

C     INSTANTANEOUS VARIABLES FOR SAMPLING

      COMMON /ROW/ SWROL(ILG) !< Wind speed [units] ON=" SWI"
      COMMON /ROW/ SRHROL(ILG) !< Near-surface Relative Humidity [units] ON="SRHI"
      COMMON /ROW/ PCPROL(ILG) !< Total precip [units] ON="PCPI"
      COMMON /ROW/ PCPNROL(ILG) !< Snow precip [units] ON="PCNI"
      COMMON /ROW/ PCPCROL(ILG) !< Convective precip [units] ON="PCCI"
      COMMON /ROW/ QFSIROL(ILG) !< Evaporation including Sublimation and Transpiration [units] ON="QFSI"
      COMMON /ROW/ QFNROL(ILG) !< Surface Snow and Ice Sublimation Flux [units] ON="QFNI"
      COMMON /ROW/ QFVFROL(ILG) !< Description [units] ON="QFVI"
      COMMON /ROW/ UFSINSTROL(ILG) !< Surface Downward Eastward Wind Stress [units] ON="UFSI"
      COMMON /ROW/ VFSINSTROL(ILG) !< Surface Downward Northward Wind Stress [units] ON="VFSI"
      COMMON /ROW/ HFLIROL(ILG) !< Surface Upward Latent Heat Flux [units] ON="HFLI"
      COMMON /ROW/ HFSIROL(ILG) !< Surface Upward Sensible Heat Flux [units] ON="HFSI"
      COMMON /ROW/ FDLROL(ILG) !< Instantaneous downward longwave radiation received at the surface [W/m2] ON="FDLL"
      COMMON /ROW/ FLGROL(ILG) !< Net Longwave Radiation (subtract from FDL to get upward flux) [units] ON="FLGI"
      COMMON /ROW/ FSSROL(ILG) !< Surface Downwelling Shortwave Radiation [units] ON="FSSI"
      COMMON /ROW/ FSGROL(ILG) !< Instantaneous solar flux absorbed at the surface [W/m2] ON="FSGL"
      COMMON /ROW/ FSSCROL(ILG) !< Surface Downwelling Clear-Sky Shortwave Radiation [units] ON="FSCI"
      COMMON /ROW/ FSGCROL(ILG) !< Surface Upwelling Clear-Sky Shortwave Radiation (subtract from FSSC to get upward flux) [units] ON="FGCI"
      COMMON /ROW/ FDLCROL (ILG) !< Surface Downwelling Clear-Sky Longwave Radiation [units] ON="FLCI"
      COMMON /ROW/ FSOROL  (ILG) !< TOA Incident Shortwave Radiation [units] ON="FSOI"
      COMMON /ROW/ FSRROL  (ILG) !< Top-of-Atmosphere Outgoing Shortwave Radiation [units] ON="FSRI"
      COMMON /ROW/ OLRROL  (ILG) !< TOA Outgoing Longwave Radiation [units] ON="OLRI"
      COMMON /ROW/ OLRCROL (ILG) !< TOA Outgoing Clear-Sky Longwave Radiation [units] ON="OLCI"
      COMMON /ROW/ FSRCROL (ILG) !< TOA Outgoing Clear-Sky Shortwave Radiation [units] ON="FRCI"
      COMMON /ROW/ PWATIROL(ILG) !< Water Vapor Path [units] ON="PWTI"
      COMMON /ROW/ CLDTROL (ILG) !< Instantaneous total cloud fraction [units] ON="CLDL"
      COMMON /ROW/ CLWTROL (ILG) !< Condensed Water Path (liquid) [units] ON="CLWI"
      COMMON /ROW/ CICTROL(ILG) !< Condensed Water Path (ice) [units] ON="CICI"
      COMMON /ROW/ BALTROL(ILG) !< Net Downward Radiative Flux at Top of Model [units] ON="BLTI"
      COMMON /ROW/ PMSLIROL(ILG) !< Sea Level Pressure [units] ON="PSMI"
      COMMON /ROW/ CDCBROL(ILG) !< Fraction of Time Convection Occurs in Cell [units] ON="CDCI"
      COMMON /ROW/ CSCBROL(ILG) !< Fraction of Time Shallow Convection Occurs [units] ON="CSCI"
      COMMON /ROW/ GTROL(ILG) !< Ground temperature (next month) [K] ON=" GTL"

      COMMON /ROW/ TCDROL(ILG) !< Pressure at top of convection [units] ON="LLLL"
      COMMON /ROW/ BCDROL(ILG) !< Pressure at bottom of convection [units] ON="LLLL"
      COMMON /ROW/ PSROL(ILG) !< Surface pressure [units] ON="LLLL"

      COMMON /ROW/ STROL  (ILG) !< Near surface temperature [units] ON="  ST"
      COMMON /ROW/ SUROL  (ILG) !< Near surface east wind [units] ON="  SU"
      COMMON /ROW/ SVROL  (ILG) !< Near surface north wind [units] ON="  SV"

C INSTANTANEOUS 3D FIELDS
      COMMON /ROW/ DMCROL(ILG,ILEV) !< Net convective mass flux [units] ON="LLLL"
      COMMON /ROW/ TAROL(ILG,ILEV) !< Temperature (from physics) [units] ON="LLLL"
      COMMON /ROW/ UAROL(ILG,ILEV) !< Eastward wind (from physics) [units] ON="LLLL"
      COMMON /ROW/ VAROL(ILG,ILEV) !< Northward wind (from physics) [units] ON="LLLL"
      COMMON /ROW/ QAROL(ILG,ILEV) !< Specific humidity (from physics) [units] ON="LLLL"
      COMMON /ROW/ RHROL(ILG,ILEV) !< Relative humidity (from physics) [units] ON="LLLL"
      COMMON /ROW/ ZGROL(ILG,ILEV) !< Geopotential height (from physics) [units] ON="LLLL"
      COMMON /ROW/ RKHROL(ILG,ILEV) !< Eddy coefficient for temperature [units] ON="LLLL"
      COMMON /ROW/ RKMROL(ILG,ILEV) !< Eddy coefficient for momentum [units] ON="LLLL"
      COMMON /ROW/ RKQROL(ILG,ILEV) !< Water vapour eddy diffusivities [units] ON="LLLL"
      COMMON /ROW/ TTLCROL(ILG,ILEV) !< Clear-sky LW heating rate [units] ON="LLLL"
      COMMON /ROW/ TTSCROL(ILG,ILEV) !< Clear-sky SW heating rate [units] ON="LLLL"

      COMMON /ROW/ TTPROL(ILG,ILEV) !< Temperature tendency from model physics [units] ON="LLLL"
      COMMON /ROW/ TTPPROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ TTPVROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ TTPLROL(ILG,ILEV) !< Temperature tendency from LW heating [units] ON="LLLL"
      COMMON /ROW/ TTPSROL(ILG,ILEV) !< Temperature tendency from SW heating [units] ON="LLLL"
      COMMON /ROW/ TTPCROL(ILG,ILEV) !< Temperature tendency from convection [units] ON="LLLL"
      COMMON /ROW/ TTPMROL(ILG,ILEV) !< Temperature tendency from convection [units] ON="LLLL"

      COMMON /ROW/ QTPCROL(ILG,ILEV) !< Specific humidity tendency from convection [units] ON="LLLL"
      COMMON /ROW/ QTPMROL(ILG,ILEV) !< Specific humidity tendency from convection [units] ON="LLLL"
      COMMON /ROW/ QTPPROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ QTPVROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ QTPROL(ILG,ILEV) !< Specific humidity tendency from model physics [units] ON="LLLL"

C
C     * 3-HOUR SAVE FIELDS.
C
      COMMON /ROW/ CLDT3HROW(ILG) !< Description [units] ON="CLDT"
      COMMON /ROW/ HFL3HROW (ILG) !< Description [units] ON=" HFL"
      COMMON /ROW/ HFS3HROW (ILG) !< Description [units] ON=" HFS"
      COMMON /ROW/ ROF3HROL (ILG) !< Description [units] ON=" ROF"
      COMMON /ROW/ WGL3HROW (ILG) !< Description [units] ON=" WGL"
      COMMON /ROW/ WGF3HROW (ILG) !< Description [units] ON=" WGF"
      COMMON /ROW/ PCP3HROW (ILG) !< Description [units] ON=" PCP"
      COMMON /ROW/ PCPC3HROW(ILG) !< Description [units] ON="PCPC"
      COMMON /ROW/ PCPL3HROW  (ILG) !< Description [units] ON="PCPL"
      COMMON /ROW/ PCPS3HROW(ILG) !< Description [units] ON="PCPS"
      COMMON /ROW/ PCPN3HROW(ILG) !< Description [units] ON="PCPN"
      COMMON /ROW/ FDL3HROW (ILG) !< Description [units] ON=" FDL"
      COMMON /ROW/ FDLC3HROW(ILG) !< Description [units] ON="FDLC"
      COMMON /ROW/ FLG3HROW (ILG) !< Description [units] ON=" FLG"
      COMMON /ROW/ FSS3HROW (ILG) !< Description [units] ON=" FSS"
      COMMON /ROW/ FSSC3HROW(ILG) !< Description [units] ON="FSSC"
      COMMON /ROW/ FSD3HROW (ILG) !< Description [units] ON=" FSD"
      COMMON /ROW/ FSG3HROW (ILG) !< Description [units] ON=" FSG"
      COMMON /ROW/ FSGC3HROW(ILG) !< Description [units] ON="FSGC"
      COMMON /ROW/ SQ3HROW  (ILG) !< Description [units] ON="  SQ"
      COMMON /ROW/ ST3HROW  (ILG) !< Description [units] ON=" STA"
      COMMON /ROW/ SU3HROW  (ILG) !< Description [units] ON=" SUA"
      COMMON /ROW/ SV3HROW  (ILG) !< Description [units] ON=" SVA"

      COMMON /ROW/ OLR3HROW  (ILG) !< All-sky outgoing thermal TOA [units] ON=" OLR"
      COMMON /ROW/ FSR3HROW  (ILG) !< All-sky outgoing solar TOA [units] ON=" FSR"
      COMMON /ROW/ OLRC3HROW (ILG) !< Clear-sky outgoing thermal TOA [units] ON="OLRC"
      COMMON /ROW/ FSRC3HROW (ILG) !< Clear-sky outgoing solar TOA [units] ON="FSRC"
      COMMON /ROW/ FSO3HROW  (ILG) !< Incident solar at TOA [units] ON=" FSO"
      COMMON /ROW/ PWAT3HROW (ILG) !< Precipitable water [units] ON="PWAT"
      COMMON /ROW/ CLWT3HROW (ILG) !< Vertically integrated non-precipitating liquid water [units] ON="CLWT"
      COMMON /ROW/ CICT3HROW (ILG) !< Vertically integrated non-precipitating ice water [units] ON="CICT"
      COMMON /ROW/ PMSL3HROW (ILG) !< Sea-level pressure [units] ON="PMSL"

C
C     * OTHERS.
C
      COMMON /ROW/ ISEEDROW(ILG,4) !< Description [units] ON="LLLL"
C
C     * LAKES.
C
      COMMON /ROW/ BLAKROW(ILG) !< Description [units] ON="BLAK"
      COMMON /ROW/ HLAKROW(ILG) !< Description [units] ON="HLAK"
      COMMON /ROW/ LDMXROW(ILG) !< Description [units] ON="LDMX"
      COMMON /ROW/ LLAKROW(ILG) !< Description [units] ON="LLAK"
      COMMON /ROW/ LRIMROW(ILG) !< Description [units] ON="LRIM"
      COMMON /ROW/ LRINROW(ILG) !< Description [units] ON="LRIN"
      COMMON /ROW/ LUIMROW(ILG) !< Description [units] ON="LUIM"
      COMMON /ROW/ LUINROW(ILG) !< Description [units] ON="LUIN"
      COMMON /ROW/ LZICROW(ILG) !< Description [units] ON="LZIC"
#if defined (cslm)
      COMMON /ROW/ DELUROW(ILG) !< Description [units] ON="DELU"
      COMMON /ROW/ DTMPROW(ILG) !< Description [units] ON="DTMP"
      COMMON /ROW/ EXPWROW(ILG) !< Description [units] ON="EXPW"
      COMMON /ROW/ GREDROW(ILG) !< Description [units] ON="GRED"
      COMMON /ROW/ NLKLROW(ILG) !< Description [units] ON="NLAK"
      COMMON /ROW/ RHOMROW(ILG) !< Description [units] ON="RHOM"
      COMMON /ROW/ T0LKROW(ILG) !< Description [units] ON="T0LK"
      COMMON /ROW/ TKELROW(ILG) !< Description [units] ON="TKEL"
      COMMON /ROW/ TLAKROW(ILG,NLKLM) !< Description [units] ON="TLAK"
C
      COMMON /ROW/ FLGLROW(ILG) !< Description [units] ON="FLGL"
      COMMON /ROW/ FNLROW (ILG) !< Description [units] ON=" FNL"
      COMMON /ROW/ FSGLROW(ILG) !< Description [units] ON="FSGL"
      COMMON /ROW/ HFCLROW(ILG) !< Description [units] ON="HFCL"
      COMMON /ROW/ HFLLROW(ILG) !< Description [units] ON="HFLL"
      COMMON /ROW/ HFSLROW(ILG) !< Description [units] ON="HFSL"
      COMMON /ROW/ HMFLROW(ILG) !< Description [units] ON="HMFL"
      COMMON /ROW/ PILROW (ILG) !< Description [units] ON=" PIL"
      COMMON /ROW/ QFLROW (ILG) !< Description [units] ON=" QFL"
#endif
#if defined (flake)
      COMMON /ROW/ LSHPROW (ILG) !< Description [units] ON="LSHP"
      COMMON /ROW/ LTAVROW (ILG) !< Description [units] ON="LTAV"
      COMMON /ROW/ LTICROW (ILG) !< Description [units] ON="LTIC"
      COMMON /ROW/ LTMXROW (ILG) !< Description [units] ON="LTMX"
      COMMON /ROW/ LTSNROW (ILG) !< Description [units] ON="LTSN"
      COMMON /ROW/ LTWBROW (ILG) !< Description [units] ON="LTWB"
      COMMON /ROW/ LZSNROW (ILG) !< Description [units] ON="LZSN"
#endif
C
C     * EMISSIONS.
C
      COMMON /ROW/ EOSTROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EOSTROL (ILG) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ ESCVROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EHCVROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ESEVROW (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EHEVROW (ILG) !< Description [units] ON="LLLL"
C
#if defined transient_aerosol_emissions
      COMMON /ROW/ FBBCROW (ILG,LEVWF) !< Description [units] ON="LLLL"
      COMMON /ROW/ FBBCROL (ILG,LEVWF) !< Description [units] ON="LLLL"
      COMMON /ROW/ FAIRROW (ILG,LEVAIR) !< Description [units] ON="LLLL"
      COMMON /ROW/ FAIRROL (ILG,LEVAIR) !< Description [units] ON="LLLL"
#if defined emists
      COMMON /ROW/  SAIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSFCROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SBIOROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSHIROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSTKROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SFIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SAIRROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSFCROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SBIOROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSHIROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSTKROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  SFIRROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OAIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSFCROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OBIOROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSHIROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSTKROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OFIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OAIRROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSFCROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OBIOROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSHIROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OSTKROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  OFIRROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BAIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSFCROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BBIOROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSHIROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSTKROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BFIRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BAIRROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSFCROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BBIOROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSHIROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BSTKROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BFIRROL(ILG) !< Description [units] ON="LLLL"
#endif
#endif
#if (defined(pla) && defined(pfrc))
      COMMON /ROW/  AMLDFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  AMLDFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REAMFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REAMFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEAMFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEAMFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  FR1FROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  FR1FROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  FR2FROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  FR2FROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSLDFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  SSLDFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  RESSFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  RESSFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VESSFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VESSFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  DSLDFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  DSLDFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REDSFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REDSFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEDSFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEDSFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCLDFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCLDFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REBCFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REBCFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEBCFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEBCFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  OCLDFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  OCLDFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REOCFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  REOCFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEOCFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  VEOCFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  ZCDNFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  ZCDNFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCICFROW(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCICFROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCDPFROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/  BCDPFROL(ILG) !< Description [units] ON="LLLL"
#endif
C
C     * GENERAL TRACER ARRAYS.
C
      COMMON /ROW/ XFSROW  (ILG,NTRAC) !< Accumulation of XSFXROW. [Kg/(m2-sec)] ON="XFxx"
      COMMON /ROW/ XSFXROL (ILG,NTRAC) !< Description [units] ON="LLLL"
      COMMON /ROW/ XSFXROW (ILG,NTRAC) !< Specified input surface tracer flux to model [Kg/(m2-sec)] ON="XSxx"
      COMMON /ROW/ XSRFROL (ILG,NTRAC) !< Description [units] ON="LLLL"
      COMMON /ROW/ XSRFROW (ILG,NTRAC) !< Lowest layer tracer amount [Kg/Kg] ON="XLxx"
      COMMON /ROW/ XTPFROM (ILG,NTRAC) !< Monthly-saved vertically-integrated tracer hole-filling tendency [Kg/(m2-sec)] ON="VFxx"
      COMMON /ROW/ XTPHROM (ILG,NTRAC) !< Monthly-saved vertically-integrated tracer conservation correction tendency [Kg/(m2-sec)] ON="VHxx"
      COMMON /ROW/ XTPTROM (ILG,NTRAC) !< Description [units] ON="LLLL"
      COMMON /ROW/ XTVIROS (ILG,NTRAC) !< Description [units] ON="LLLL"
      COMMON /ROW/ XTVIROW (ILG,NTRAC) !< Vertically-integrated tracer amount [Kg/m2] ON="VIxx"
      COMMON /ROW/ XTVIROM (ILG,NTRAC) !< Monthly-saved vertically-integrated tracer amount [Kg/m2] ON="VMxx"
      COMMON /ROW/ XWF0ROL (ILG,ILEV,NTRAC) !< Absolute value of tracer physics tendencies at time T0 [(Kg/Kg)/sec] ON="W0xx"
      COMMON /ROW/ XWFMROL (ILG,ILEV,NTRAC) !< Absolute value of tracer physics tendencies at time T-1 [(Kg/Kg)/sec] ON="WMxx"
C
C     * LAND SURFACE SCHEME ARRAYS.
C
      COMMON /ROW/ ALICROT(ILG,NTLD,ICAN+1) !< Description [units] ON="LLLL"
      COMMON /ROW/ ALVCROT(ILG,NTLD,ICAN+1) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLAYROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ CMASROT(ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ DZGROW (ILG,IGND) !< Depth of soil layer [m] ON=" DZG"
      COMMON /ROW/ FCANROT(ILG,NTLD,ICAN+1) !< Description [units] ON="LLLL"
      COMMON /ROW/ GFLXROW(ILG,IGND) !< Description [units] ON="GFLX"
      COMMON /ROW/ HFCGROW(ILG,IGND) !< Heat transfer through soil layers via percolation and conduction [W/m2] ON="HFCG"
      COMMON /ROW/ HMFGROW(ILG,IGND) !< Energy used in melting/ freezing of ice/water in soil layers [W/m2] ON="HMFG"
      COMMON /ROW/ LAMNROT(ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ LAMXROT(ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ LNZ0ROT(ILG,NTLD,ICAN+1) !< Description [units] ON="LLLL"
      COMMON /ROW/ ORGMROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ PORGROW(ILG,IGND) !< Layer porosity [units] ON="PORG"
      COMMON /ROW/ FCAPROW(ILG,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ DLZWROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ PORGROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THFCROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THLWROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THRROT (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THMROT (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ BIROT  (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSISROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ GRKSROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THRAROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ HCPSROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TCSROT (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSIWROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ ZBTWROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ ISNDROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ QFVGROW(ILG,IGND) !< Water extraction from soil layers due to transpiration [Kg/(m2-sec)] ON="QFVG"
      COMMON /ROW/ ROOTROT(ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ SANDROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TGROW  (ILG,IGND) !< Soil layer temperature [K] ON="  TG"
      COMMON /ROW/ TGROT  (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THICROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THLQROT(ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ WGFROW (ILG,IGND) !< Soil layer frozen water content [Kg/m2] ON=" WGF"
      COMMON /ROW/ WGLROW (ILG,IGND) !< Soil layer liquid water content [Kg/m2] ON=" WGL"
C
      COMMON /ROW/ ANROW  (ILG) !< Snow albedo [units] ON="  AN"
      COMMON /ROW/ ANROT  (ILG,IM) !< Description [units] ON=" ANT"
      COMMON /ROW/ DPTHROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ALGDVROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ALGDNROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ALGWVROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ALGWNROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ IGDRROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DPTHROW(ILG) !< Description [units] ON="DPTH"
      COMMON /ROW/ DRNROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DRROW  (ILG) !< Neutral drag coefficient [units] ON="  DR"
      COMMON /ROW/ FLGGROW(ILG) !< Net longwave flux across soil surface [W/m2] ON="FLGG"
      COMMON /ROW/ FLGNROW(ILG) !< Net longwave flux across snow surface [W/m2] ON="FLGN"
      COMMON /ROW/ FLGVROW(ILG) !< Net longwave flux into vegetation [W/m2] ON="FLGV"
      COMMON /ROW/ FNLAROW(ILG) !< Description [units] ON="FNLA"
      COMMON /ROW/ FNROW  (ILG) !< Snow fraction (SK: over land?) [units] ON="  FN"
      COMMON /ROW/ FNROT  (ILG,IM) !< Description [units] ON=" FNT"
      COMMON /ROW/ FSGGROW(ILG) !< Net shortwave flux across soil surface [W/m2] ON="FSGG"
      COMMON /ROW/ FSGNROW(ILG) !< Net shortwave flux across snow surface [W/m2] ON="FSGN"
      COMMON /ROW/ FSGVROW(ILG) !< Net shortwave flux into vegetation [W/m2] ON="FSGV"
      COMMON /ROW/ FVGROW (ILG) !< Fraction of canopy over bare ground [units] ON=" FVG"
      COMMON /ROW/ FVNROW (ILG) !< Fraction of canopy over snow [units] ON=" FVN"
      COMMON /ROW/ GAROW  (ILG) !< Description [units] ON="  GA"
      COMMON /ROW/ GSNOROW(ILG) !< Description [units] ON="GSNO"
      COMMON /ROW/ HBLROW (ILG) !< Description [units] ON=" HBL"
      COMMON /ROW/ HFCNROW(ILG) !< Heat transfer through snow via percolation and conduction [W/m2] ON="HFCN"
      COMMON /ROW/ HFCVROW(ILG) !< Heat transfer to vegetation via precipitation interception [W/m2] ON="HFCV"
      COMMON /ROW/ HFLGROW(ILG) !< Latent heat flux from soil surface [W/m2] ON="HFLG"
      COMMON /ROW/ HFLNROW(ILG) !< Latent heat flux from snow [W/m2] ON="HFLN"
      COMMON /ROW/ HFLVROW(ILG) !< Latent heat flux from vegetation [W/m2] ON="HFLV"
      COMMON /ROW/ HFSGROW(ILG) !< Sensible heat flux from soil surface [W/m2] ON="HFSG"
      COMMON /ROW/ HFSNROW(ILG) !< Sensible heat flux from snow [W/m2] ON="HFSN"
      COMMON /ROW/ HFSVROW(ILG) !< Sensible heat flux from vegetation [W/m2] ON="HFSV"
      COMMON /ROW/ HMFNROW(ILG) !< Energy used in melting/ freezing of ice/water in snow pack [W/m2] ON="HMFN"
      COMMON /ROW/ HMFVROW(ILG) !< Energy used in melting/ freezing of ice/water on vegetation [W/m2] ON="HMFV"
      COMMON /ROW/ ILMOROW(ILG) !< Description [units] ON="ILMO"
      COMMON /ROW/ MVROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ MVROW  (ILG) !< Instantaneous vegetation canopy mass [Kg/m2] ON="  MV"
      COMMON /ROW/ PCPNROW(ILG) !< Snowfall rate (water equivalent) [Kg/(m2-sec)] ON="PCPN"
      COMMON /ROW/ PETROW (ILG) !< Description [units] ON=" PET"
      COMMON /ROW/ PIGROW (ILG) !< Total water input (regardless of source) reaching soil surface [Kg/(m2-sec)] ON=" PIG"
      COMMON /ROW/ PINROW (ILG) !< Total water input (regardless of source) falling on snow [Kg/(m2-sec)] ON=" PIN"
      COMMON /ROW/ PIVFROW(ILG) !< Frozen water input to vegetation [Kg/(m2-sec)] ON="PIVF"
      COMMON /ROW/ PIVLROW(ILG) !< Liquid water input to vegetation [Kg/(m2-sec)] ON="PIVL"
      COMMON /ROW/ QFGROW (ILG) !< Evaporation rate from soil surface [Kg/(m2-sec)] ON=" QFG"
      COMMON /ROW/ QFNROW (ILG) !< Description [units] ON=" QFN"
      COMMON /ROW/ QFVFROW(ILG) !< Sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ON="QFVF"
      COMMON /ROW/ QFVLROW(ILG) !< Evaporation rate of liquid water from vegetation [Kg/(m2-sec)] ON="QFVL"
      COMMON /ROW/ RHONROW(ILG) !< Snow density [Kg/m3] ON="RHON"
      COMMON /ROW/ RHONROT(ILG,IM) !< Description [units] ON="RHNT"
      COMMON /ROW/ ROFBROW(ILG) !< Description [units] ON="ROFB"
      COMMON /ROW/ REFROT (ILG,IM) !< Description [units] ON="REFT"
      COMMON /ROW/ REFROW(ILG) !< Description [units] ON=" REF"
      COMMON /ROW/ BCSNROT(ILG,IM) !< Description [units] ON="BCNT"
      COMMON /ROW/ BCSNROW(ILG) !< Description [units] ON="BCSN"
      COMMON /ROW/ ROFNROW(ILG) !< Water flow from bottom of snow pack [Kg/(m2-sec)] ON="ROFN"
      COMMON /ROW/ ROFOROL(ILG) !< Overland runoff [Kg/(m2-sec)] ON="RFOL"
      COMMON /ROW/ ROFOROW(ILG) !< Overland runoff [Kg/(m2-sec)] ON="ROFO"
      COMMON /ROW/ ROFROL (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ROFROW (ILG) !< Total (surface outflow and bottom drainage) runoff [Kg/(m2-sec)] ON=" ROF"
      COMMON /ROW/ ROFSROW(ILG) !< Description [units] ON="ROFS"
      COMMON /ROW/ ROFVROW(ILG) !< Total water flow from bottom of vegetation canopy [Kg/(m2-sec)] ON="ROFV"
      COMMON /ROW/ ROVGROW(ILG) !< Water flow from bottom of vegetation canopy onto bare soil. [Kg/(m2-sec)] ON="ROVG"
      COMMON /ROW/ SKYGROW(ILG) !< Sky view factor for vegetation over ground [units] ON="SKYG"
      COMMON /ROW/ SKYNROW(ILG) !< Sky view factor for vegetation over snow [units] ON="SKYN"
      COMMON /ROW/ SMLTROW(ILG) !< Snow melting rate [Kg/(m2-sec)] ON="SMLT"
      COMMON /ROW/ SOCIROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBASROW(ILG) !< Bedrock temperature [K] ON="TBAS"
      COMMON /ROW/ TBASROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TNROW  (ILG) !< Snow temperature [K] ON="  TN"
      COMMON /ROW/ TNROT  (ILG,IM) !< Description [units] ON=" TNT"
      COMMON /ROW/ TTROW  (ILG) !< Growth index for trees [units] ON="  TT"
      COMMON /ROW/ TTROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TVROW  (ILG) !< Description [units] ON="  TV"
      COMMON /ROW/ TVROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ UEROW  (ILG) !< Description [units] ON="  UE"
      COMMON /ROW/ WTABROW(ILG) !< Description [units] ON="WTAB"
      COMMON /ROW/ WTRGROW(ILG) !< Gains or losses to surface soil water because of freezing of surface water or because of disappearance of vegetation canopy [Kg/(m2-sec)] ON="WTRG"
      COMMON /ROW/ WTRNROW(ILG) !< Gains or losses to snow pack because of freezing of surface water or because of disappearance of vegetation canopy. [Kg/(m2-sec)] ON="WTRN"
      COMMON /ROW/ WTRVROW(ILG) !< Intercepted water transferred from vegetation canopy to soil or snow because of canopy disappearance (harvesting, senescence or burying) [Kg/(m2-sec)] ON="WTRV"
      COMMON /ROW/ WVFROW (ILG) !< Frozen water on vegetation [Kg/m2] ON=" WVF"
      COMMON /ROW/ WVFROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ WVLROW (ILG) !< Liquid water on canopy [Kg/m2] ON=" WVL"
      COMMON /ROW/ WVLROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ZNROW  (ILG) !< Snow depth [m] ON="  ZN"
      COMMON /ROW/ DEPBROW(ILG) !< Description [units] ON="DEPB"
      COMMON /ROW/ TPNDROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ZPNDROW(ILG) !< Description [units] ON="ZPND"
      COMMON /ROW/ ZPNDROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TAVROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QAVROT (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ WSNOROW(ILG) !< Description [units] ON="WSNO"
      COMMON /ROW/ WSNOROT(ILG,IM) !< Description [units] ON="LLLL"

      COMMON /ROW/ FAREROT(ILG,IM) !< Description [units] ON="FARE"
      COMMON /ROW/ TSFSROT(ILG,NTLD,4) !< Description [units] ON="LLLL"
#if defined (agcm_ctem)
C
C     * CTEM RELATED VARIABLES
C
      COMMON /ROW/ CFCANROT  (ILG,NTLD,ICANP1) !< Description [units] ON="LLLL"
      COMMON /ROW/ CALVCROT  (ILG,NTLD,ICANP1) !< Description [units] ON="LLLL"
      COMMON /ROW/ CALICROT  (ILG,NTLD,ICANP1) !< Description [units] ON="LLLL"

      COMMON /ROW/ ZOLNCROT  (ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ CMASCROT  (ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ RMATCROT  (ILG,NTLD,ICAN,  IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ RTCTMROT  (ILG,NTLD,ICTEM, IGND) !< Description [units] ON="LLLL"

      COMMON /ROW/ AILCROT   (ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ PAICROT   (ILG,NTLD,ICAN) !< Description [units] ON="LLLL"
      COMMON /ROW/ SLAICROT  (ILG,NTLD,ICAN) !< Description [units] ON="LLLL"

      COMMON /ROW/ FCANCROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ TODFCROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ AILCGROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SLAIROT   (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CO2CG1ROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CO2CG2ROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CO2CS1ROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ CO2CS2ROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ ANCGRTL   (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ ANCSRTL   (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ RMLCGRTL  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ RMLCSRTL  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"

      COMMON /ROW/ FSNOWRTL  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TCANORTL  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TCANSRTL  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ TARTL     (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLUXCSROT(ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLUXCGROT(ILG,NTLD) !< Description [units] ON="LLLL"

      COMMON /ROW/ TBARRTL   (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBARCRTL  (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBARCSRTL (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBARGRTL  (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ TBARGSRTL (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THLIQCRTL (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THLIQGRTL (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
      COMMON /ROW/ THICECRTL (ILG,NTLD,IGND) !< Description [units] ON="LLLL"
C
      REAL LGHTROW,LITRCROT,LEAFSROT,LASTRROT,LASTSROT,NEWFROT
C
C     * INVARIANT.
C
      COMMON /ROW/ WETFROW  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ WETSROW  (ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ LGHTROW  (ILG) !< Description [units] ON="LLLL"
C
C     * TIME VARYING.
C
      COMMON /ROW/ SOILCROT (ILG,NTLD,ICTEMP1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LITRCROT (ILG,NTLD,ICTEMP1) !< Description [units] ON="LLLL"
      COMMON /ROW/ ROOTCROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ STEMCROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ GLEAFCROT(ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ BLEAFCROT(ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ FALLHROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ POSPHROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ LEAFSROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ GROWTROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ LASTRROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ LASTSROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ THISYLROT(ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ STEMHROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ ROOTHROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ TEMPCROT (ILG,NTLD,2) !< Description [units] ON="LLLL"
      COMMON /ROW/ AILCBROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ BMASVROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ VEGHROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ ROOTDROT (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ PREFROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
      COMMON /ROW/ NEWFROT  (ILG,NTLD,ICTEM) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ CVEGROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ CDEBROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ CHUMROT  (ILG,NTLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ FCOLROT  (ILG,NTLD) !< Description [units] ON="LLLL"
C
C     * CTEM DIAGNOSTIC OUTPUT FIELDS.
C
      COMMON /ROW/ CVEGROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CDEBROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CHUMROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLAIROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNPROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNEROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFRVROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFGPROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNBROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFFVROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFFDROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLVROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLDROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLHROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CBRNROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFRHROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFHTROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFLFROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFRDROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFRGROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFRMROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CVGLROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CVGSROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CVGRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNLROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNSROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CFNRROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CH4HROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CH4NROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ WFRAROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CW1DROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CW2DROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ FCOLROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CURFROW(ILG,ICTEM) !< Description [units] ON="LLLL"

C     Additional CTEM related CMIP6 output

      COMMON /ROW/ BRFRROW(ILG) !< baresoilFrac [units] ON="LLLL"
      COMMON /ROW/ C3CRROW(ILG) !< cropFracC3 [units] ON="LLLL"
      COMMON /ROW/ C4CRROW(ILG) !< cropFracC4 [units] ON="LLLL"
      COMMON /ROW/ CRPFROW(ILG) !< cropFrac [units] ON="LLLL"
      COMMON /ROW/ C3GRROW(ILG) !< grassFracC3 [units] ON="LLLL"
      COMMON /ROW/ C4GRROW(ILG) !< grassFracC4 [units] ON="LLLL"
      COMMON /ROW/ GRSFROW(ILG) !< grassFrac [units] ON="LLLL"
      COMMON /ROW/ BDTFROW(ILG) !< treeFracBdlDcd [units] ON="LLLL"
      COMMON /ROW/ BETFROW(ILG) !< treeFracBdlEvg [units] ON="LLLL"
      COMMON /ROW/ NDTFROW(ILG) !< treeFracNdlDcd [units] ON="LLLL"
      COMMON /ROW/ NETFROW(ILG) !< treeFracNdlEvg [units] ON="LLLL"
      COMMON /ROW/ TREEROW(ILG) !< treeFrac [units] ON="LLLL"
      COMMON /ROW/ VEGFROW(ILG) !< vegFrac [units] ON="LLLL"
      COMMON /ROW/ C3PFROW(ILG) !< c3PftFrac [units] ON="LLLL"
      COMMON /ROW/ C4PFROW(ILG) !< c4PftFrac [units] ON="LLLL"
      COMMON /ROW/ CLNDROW(ILG) !< cLand [units] ON="LLLL"

C
C Instantaneous output (used for subdaily output)
C
      COMMON /ROW/ CFGPROL (ILG) !< GPP [units] ON="CFGP"
      COMMON /ROW/ CFRVROL (ILG) !< RA [units] ON="CFRV"
      COMMON /ROW/ CFRHROL (ILG) !< RH [units] ON="CFRH"
      COMMON /ROW/ CFRDROL (ILG) !< RH [units] ON="CFRD"

#endif
C
#if defined explvol
      COMMON /ROW/ VTAUROW(ILG) !< Description [units] ON="VTAU"
      COMMON /ROW/ VTAUROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_EXT_SA_ROW(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_EXT_SA_ROL(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_SSA_SA_ROW(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_SSA_SA_ROL(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_G_SA_ROW(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_G_SA_ROL(ILGZ,LEVSA,NBS) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_EXT_SA_ROW(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_EXT_SA_ROL(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_SSA_SA_ROW(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_SSA_SA_ROL(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_G_SA_ROW(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_G_SA_ROL(ILGZ,LEVSA,NBL) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_SA_ROW(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_SA_ROL(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_VTAU_SA_ROW(ILG) !< Description [units] ON="W055"
      COMMON /ROW/ W055_VTAU_SA_ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_GCM_SA_ROW(ILG,ILEV) !< Description [units] ON="EV55"
      COMMON /ROW/ W055_EXT_GCM_SA_ROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_SA_ROW(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_SA_ROL(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_VTAU_SA_ROW(ILG) !< Description [units] ON="W110"
      COMMON /ROW/ W110_VTAU_SA_ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_GCM_SA_ROW(ILG,ILEV) !< Description [units] ON="EV11"
      COMMON /ROW/ W110_EXT_GCM_SA_ROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ PRESSURE_SA_ROW(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ PRESSURE_SA_ROL(ILGZ,LEVSA) !< Description [units] ON="LLLL"
      COMMON /ROW/ TROPROW(ILG) !< Description [units] ON="TROP"
      COMMON /ROW/ TROPROL(ILG) !< Description [units] ON="LLLL"
#else
      COMMON /ROW/ VTAUROW(1) !< Description [units] ON="VTAU"
      COMMON /ROW/ VTAUROL(1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_EXT_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_EXT_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_SSA_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_SSA_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_G_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ SW_G_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_EXT_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_EXT_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_SSA_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_SSA_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_G_SA_ROW(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ LW_G_SA_ROL(1,1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_SA_ROW(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_SA_ROL(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_VTAU_SA_ROW(1) !< Description [units] ON="W055"
      COMMON /ROW/ W055_VTAU_SA_ROL(1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W055_EXT_GCM_SA_ROW(1,1) !< Description [units] ON="EV55"
      COMMON /ROW/ W055_EXT_GCM_SA_ROL(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_SA_ROW(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_SA_ROL(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_VTAU_SA_ROW(1) !< Description [units] ON="W110"
      COMMON /ROW/ W110_VTAU_SA_ROL(1) !< Description [units] ON="LLLL"
      COMMON /ROW/ W110_EXT_GCM_SA_ROW(1,1) !< Description [units] ON="EV11"
      COMMON /ROW/ W110_EXT_GCM_SA_ROL(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ PRESSURE_SA_ROW(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ PRESSURE_SA_ROL(1,1) !< Description [units] ON="LLLL"
      COMMON /ROW/ TROPROW(1) !< Description [units] ON="TROP"
      COMMON /ROW/ TROPROL(1) !< Description [units] ON="LLLL"
#endif
      COMMON /ROW/ SPOTROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST01ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST02ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST03ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST04ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST06ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST13ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST14ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST15ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST16ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ST17ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SUZ0ROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ SUZ0ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ PDSFROW(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ PDSFROL(ILG) !< Description [units] ON="LLLL"

#ifdef rad_flux_profs
! Note that for vertical profiles
! Level 1 is the top of atmosphere
! Level 2 is the top of the model
! Level ILEV+2 is the surface
      COMMON /ROW/ FSAUROW (ILG,ILEV+2) !< Upward all-sky shortwave flux profile [units] ON="FSAU"
      COMMON /ROW/ FSADROW (ILG,ILEV+2) !< Downward all-sky shortwave flux profile [units] ON="FSAD"
      COMMON /ROW/ FLAUROW (ILG,ILEV+2) !< Upward all-sky longwave flux profile [units] ON="FLAU"
      COMMON /ROW/ FLADROW (ILG,ILEV+2) !< Downward all-sky longwave flux profile [units] ON="FLAD"
      COMMON /ROW/ FSCUROW (ILG,ILEV+2) !< Upward clear-sky shortwave flux profile [units] ON="FSCU"
      COMMON /ROW/ FSCDROW (ILG,ILEV+2) !< Downward clear-sky shortwave flux profile [units] ON="FSCD"
      COMMON /ROW/ FLCUROW (ILG,ILEV+2) !< Upward clear-sky longwave flux profile [units] ON="FLCU"
      COMMON /ROW/ FLCDROW (ILG,ILEV+2) !< Downward clear-sky longwave flux profile [units] ON="FLCD"
#endif
      COMMON /ROW/ FSAUROL (ILG,ILEV+2) !< Upward all-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSADROL (ILG,ILEV+2) !< Downward all-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLAUROL (ILG,ILEV+2) !< Upward all-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLADROL (ILG,ILEV+2) !< Downward all-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSCUROL (ILG,ILEV+2) !< Upward clear-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSCDROL (ILG,ILEV+2) !< Downward clear-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLCUROL (ILG,ILEV+2) !< Upward clear-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLCDROL (ILG,ILEV+2) !< Downward clear-sky longwave flux profile [units] ON="LLLL"

#if defined radforce

      COMMON /ROW/ FSAUROW_R (ILG,ILEV+2,NRFP) !< Upward all-sky shortwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FSADROW_R (ILG,ILEV+2,NRFP) !< Downward all-sky shortwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FLAUROW_R (ILG,ILEV+2,NRFP) !< Upward all-sky longwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FLADROW_R (ILG,ILEV+2,NRFP) !< Downward all-sky longwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FSCUROW_R (ILG,ILEV+2,NRFP) !< Upward clear-sky shortwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FSCDROW_R (ILG,ILEV+2,NRFP) !< Downward clear-sky shortwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FLCUROW_R (ILG,ILEV+2,NRFP) !< Upward clear-sky longwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FLCDROW_R (ILG,ILEV+2,NRFP) !< Downward clear-sky longwave flux profile [units] ON="RFNAME"
      COMMON /ROW/ FSAUROL_R (ILG,ILEV+2,NRFP) !< Upward all-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSADROL_R (ILG,ILEV+2,NRFP) !< Downward all-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLAUROL_R (ILG,ILEV+2,NRFP) !< Upward all-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLADROL_R (ILG,ILEV+2,NRFP) !< Downward all-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSCUROL_R (ILG,ILEV+2,NRFP) !< Upward clear-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FSCDROL_R (ILG,ILEV+2,NRFP) !< Downward clear-sky shortwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLCUROL_R (ILG,ILEV+2,NRFP) !< Upward clear-sky longwave flux profile [units] ON="LLLL"
      COMMON /ROW/ FLCDROL_R (ILG,ILEV+2,NRFP) !< Downward clear-sky longwave flux profile [units] ON="LLLL"
C
      COMMON /ROW/ RDTROW_R  (ILG,ILEV,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ RDTROL_R  (ILG,ILEV,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ RDTROM_R  (ILG,ILEV,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ HRSROW_R  (ILG,ILEV,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ HRLROW_R  (ILG,ILEV,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ HRSCROW_R (ILG,ILEV,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ HRLCROW_R (ILG,ILEV,NRFP) !< Description [units] ON="RFNAME"

      COMMON /ROW/ FSGROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ CSBROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSSROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSSCROL_R (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ CLBROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FLGROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FDLROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FDLCROL_R (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSRROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSRCROL_R (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSOROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ OLRROL_R  (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ OLRCROL_R (ILG,NRFP) !< Description [units] ON="RFNAME"
      COMMON /ROW/ FSLOROL_R (ILG,NRFP) !< Description [units] ON="RFNAME"

      COMMON /ROW/ CSBROT_R  (ILG,IM,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLBROT_R  (ILG,IM,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ FSGROT_R  (ILG,IM,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ FLGROT_R  (ILG,IM,NRFP) !< Description [units] ON="LLLL"
      COMMON /ROW/ KTHROL    (ILG) !< Description [units] ON="LLLL"
#endif
#if defined tprhs
      COMMON /ROW/ TTPROW (ILG,ILEV) !< Total physics temperature tendency [K/sec] ON=" TTP"
#endif
#if defined qprhs
      COMMON /ROW/ QTPROW (ILG,ILEV) !< Total physics moisture tendency [Kg/(m2-sec)] ON=" QTP"
#endif
#if defined uprhs
      COMMON /ROW/ UTPROW (ILG,ILEV) !< Total zonal wind tendency [m/sec2] ON=" UTP"
#endif
#if defined vprhs
      COMMON /ROW/ VTPROW (ILG,ILEV) !< Total meridional wind tendency [m/sec2] ON=" VTP"
#endif
#if defined qconsav
      COMMON /ROW/ QADDROW(ILG,2) !< Mean and variance of vertical integral of physics moisture sources/sinks [Kg/(m2-sec)] ON="QADD"
      COMMON /ROW/ QTPHROW(ILG,2) !< Mean and variance of vertical integral of moisture conservation [Kg/(m2-sec)] ON="QTPH"
      COMMON /ROW/ QTPFROW(ILG,ILEV) !< Specific humidity due to hole-filling [(Kg/Kg)/sec] ON="QTPF"
#endif
#if defined tprhsc
      COMMON /ROW/ TTPCROW(ILG,ILEV) !< Physics temperature tendency due to deep convection [K/sec] ON="TTPC"
      COMMON /ROW/ TTPKROW(ILG,ILEV) !< Physics temperature tendency due to frictional heating [K/sec] ON="TTPK"
      COMMON /ROW/ TTPMROW(ILG,ILEV) !< Physics temperature tendency due to shallow mixing [K/sec] ON="TTPM"
      COMMON /ROW/ TTPNROW(ILG,ILEV) !< Physics temperature tendency due to dry convective adjustment [K/sec] ON="TTPN"
      COMMON /ROW/ TTPPROW(ILG,ILEV) !< Physics temperature tendency due to large-scale condensation [K/sec] ON="TTPP"
      COMMON /ROW/ TTPVROW(ILG,ILEV) !< Physics temperature tendency due to vertical diffusion [K/sec] ON="TTPV"
#endif
#if (defined (tprhsc) || defined (radforce))
      COMMON /ROW/ TTPLROW(ILG,ILEV) !< Physics temperature tendency due to longwave radiation heating [K/sec] ON="TTPL"
      COMMON /ROW/ TTPSROW(ILG,ILEV) !< Physics temperature tendency due to solar radiation heating [K/sec] ON="TTPS"
      COMMON /ROW/ TTSCROW(ILG,ILEV) !< Description [units] ON="TTSC"
      COMMON /ROW/ TTLCROW(ILG,ILEV) !< Description [units] ON="TTLC"
#endif
#if defined qprhsc
      COMMON /ROW/ QTPCROW(ILG,ILEV) !< Physics specific humidity tendency due to deep convection [(Kg/Kg)/sec] ON="QTPC"
      COMMON /ROW/ QTPMROW(ILG,ILEV) !< Physics specific humidity tendency due to shallow mixing [(Kg/Kg)/sec] ON="QTPM"
      COMMON /ROW/ QTPPROW(ILG,ILEV) !< Physics specific humidity tendency due to large- scale precipitation [(Kg/Kg)/sec] ON="QTPP"
      COMMON /ROW/ QTPVROW(ILG,ILEV) !< Physics specific humidity tendency due to vertical diffusion [(Kg/Kg)/sec] ON="QTPV"
#endif
#if defined uprhsc
      COMMON /ROW/ UTPCROW(ILG,ILEV) !< Physics u-wind tendency due to deep convection [m/sec2] ON="UTPC"
      COMMON /ROW/ UTPGROW(ILG,ILEV) !< Physics u-wind tendency due to orographic gravity wave drag [m/sec2] ON="UTPG"
      COMMON /ROW/ UTPNROW(ILG,ILEV) !< Physics u-wind tendency due to non-orographic gravity wave drag [m/sec2] ON="UTPN"
      COMMON /ROW/ UTPSROW(ILG,ILEV) !< Physics u-wind tendency due to roof-drag and/or sponge [m/sec2] ON="UTPS"
      COMMON /ROW/ UTPVROW(ILG,ILEV) !< Physics u-wind tendency due to vertical diffusion [m/sec2] ON="UTPV"
#endif
#if defined vprhsc
      COMMON /ROW/ VTPCROW(ILG,ILEV) !< Physics v-wind tendency due to deep convection [m/sec2] ON="VTPC"
      COMMON /ROW/ VTPGROW(ILG,ILEV) !< Physics v-wind tendency due to orographic gravity wave drag [m/sec2] ON="VTPG"
      COMMON /ROW/ VTPNROW(ILG,ILEV) !< Physics v-wind tendency due to non-orographic gravity wave drag [m/sec2] ON="VTPN"
      COMMON /ROW/ VTPSROW(ILG,ILEV) !< Physics v-wind tendency due to roof-drag and/or sponge [m/sec2] ON="VTPS"
      COMMON /ROW/ VTPVROW(ILG,ILEV) !< Physics v-wind tendency due to vertical diffusion [m/sec2] ON="VTPV"
#endif
#if defined xconsav
      COMMON /ROW/ XADDROW(ILG,2,NTRAC) !< Mean and variance of vertical integral of physics tracer sources/sinks [Kg/(m2-sec)] ON="PAxx"
      COMMON /ROW/ XTPHROW(ILG,2,NTRAC) !< Mean and variance of vertical integral of tracer conservation [kg/(m2-sec)] ON="PHxx"
      COMMON /ROW/ XTPFROW(ILG,ILEV,NTRAC) !< Physics tracer tendency due to hole fillling [sec-1] ON="PFxx"
#endif
#if defined xprhs
      COMMON /ROW/ XTPROW (ILG,ILEV,NTRAC) !< Total physics tracer tendency [sec-1] ON="PTxx"
#endif
#if defined xprhsc
      COMMON /ROW/ XTPCROW(ILG,ILEV,NTRAC) !< Physics tracer tendency due to deep convection [sec-1] ON="PCxx"
      COMMON /ROW/ XTPMROW(ILG,ILEV,NTRAC) !< Physics tracer tendency due to shallow mixing [sec-1] ON="PMxx"
      COMMON /ROW/ XTPPROW(ILG,ILEV,NTRAC) !< Physics tracer tendency due to large-scale condensation [sec-1] ON="PPxx"
      COMMON /ROW/ XTPVROW(ILG,ILEV,NTRAC) !< Physics tracer tendency due to vertical diffusion [sec-1] ON="PVxx"
#endif
#if defined xtraconv
      COMMON /ROW/ BCDROW (ILG) !< LCL for deep convection [Pa] ON=" BCD"
      COMMON /ROW/ BCSROW (ILG) !< LCL for shallow convection [Pa] ON=" BCS"
      COMMON /ROW/ CAPEROW(ILG) !< Convective Available Potential Energy [J/Kg] ON="CAPE"
      COMMON /ROW/ CDCBROW(ILG) !< Counter for calculation of BCD and TCD (ie number of times a cloud has occurred since the last saving of results) [units] ON="CDCB"
      COMMON /ROW/ CINHROW(ILG) !< Convective Inhibition factor [J/Kg] ON="CINH"
      COMMON /ROW/ CSCBROW(ILG) !< Counter for calculation of BCS and TCS (ie number of times a cloud has occurred since the last saving of results) [units] ON="CSCB"
      COMMON /ROW/ DMCROW (ILG,ILEV) !< Description [units] ON=" DMC"
      COMMON /ROW/ DMCDROW(ILG,ILEV) !< Description [units] ON="DMCD"
      COMMON /ROW/ DMCUROW(ILG,ILEV) !< Description [units] ON="DMCU"
      COMMON /ROW/ SMCROW (ILG,ILEV) !< Description [units] ON=" SMC"
      COMMON /ROW/ TCDROW (ILG) !< Cloud top for deep convection [Pa] ON=" TCD"
      COMMON /ROW/ TCSROW (ILG) !< Cloud top for shallow convection [Pa] ON=" TCS"
#endif
#if defined xtrachem
      REAL NOXDROW
C
      COMMON /ROW/ DD4ROW (ILG) !< SO2 dry removal [Kg/(m2-sec)] ON=" DD4"
      COMMON /ROW/ DOX4ROW(ILG) !< Sulphate production in gas phase [Kg/(m2-sec)] ON="DOX4"
      COMMON /ROW/ DOXDROW(ILG) !< Daytime oxidation of DMS via OH radical [Kg/(m2-sec)] ON="DOXD"
      COMMON /ROW/ ESDROW (ILG) !< Description [units] ON=" ESD"
      COMMON /ROW/ ESFSROW(ILG) !< Description [units] ON="ESFS"
      COMMON /ROW/ EAISROW(ILG) !< Description [units] ON="EAIS"
      COMMON /ROW/ ESTSROW(ILG) !< Description [units] ON="ESTS"
      COMMON /ROW/ EFISROW(ILG) !< Description [units] ON="EFIS"
      COMMON /ROW/ ESFBROW(ILG) !< Description [units] ON="ESFB"
      COMMON /ROW/ EAIBROW(ILG) !< Description [units] ON="EAIB"
      COMMON /ROW/ ESTBROW(ILG) !< Description [units] ON="ESTB"
      COMMON /ROW/ EFIBROW(ILG) !< Description [units] ON="EFIB"
      COMMON /ROW/ ESFOROW(ILG) !< Description [units] ON="ESFO"
      COMMON /ROW/ EAIOROW(ILG) !< Description [units] ON="EAIO"
      COMMON /ROW/ ESTOROW(ILG) !< Description [units] ON="ESTO"
      COMMON /ROW/ EFIOROW(ILG) !< Description [units] ON="EFIO"
      COMMON /ROW/ EDSLROW(ILG) !< Description [units] ON="EDSL"
      COMMON /ROW/ EDSOROW(ILG) !< Description [units] ON="EDSO"
      COMMON /ROW/ ESVCROW(ILG) !< Description [units] ON="ESVC"
      COMMON /ROW/ ESVEROW(ILG) !< Description [units] ON="ESVE"
      COMMON /ROW/ NOXDROW(ILG) !< Nightime oxidation of DMS via NO3 radical [Kg/(m2-sec)] ON="NOXD"
      COMMON /ROW/ WDD4ROW(ILG) !< SO2 wet removal due to deep convection [Kg/(m2-sec)] ON="WDD4"
      COMMON /ROW/ WDL4ROW(ILG) !< SO2 wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDL4"
      COMMON /ROW/ WDS4ROW(ILG) !< Description [units] ON="WDS4"
#ifndef pla
      COMMON /ROW/ DDDROW (ILG) !< Description [units] ON=" DDD"
      COMMON /ROW/ DDBROW (ILG) !< Description [units] ON=" DDB"
      COMMON /ROW/ DDOROW (ILG) !< Description [units] ON=" DDO"
      COMMON /ROW/ DDSROW (ILG) !< Description [units] ON=" DDS"
      COMMON /ROW/ WDLDROW(ILG) !< Description [units] ON="WDLD"
      COMMON /ROW/ WDLBROW(ILG) !< Description [units] ON="WDLB"
      COMMON /ROW/ WDLOROW(ILG) !< Description [units] ON="WDLO"
      COMMON /ROW/ WDLSROW(ILG) !< Description [units] ON="WDLS"
      COMMON /ROW/ WDDDROW(ILG) !< Description [units] ON="WDDD"
      COMMON /ROW/ WDDBROW(ILG) !< Description [units] ON="WDDB"
      COMMON /ROW/ WDDOROW(ILG) !< Description [units] ON="WDDO"
      COMMON /ROW/ WDDSROW(ILG) !< Description [units] ON="WDDS"
      COMMON /ROW/ WDSDROW(ILG) !< Description [units] ON="WDSD"
      COMMON /ROW/ WDSBROW(ILG) !< Description [units] ON="WDSB"
      COMMON /ROW/ WDSOROW(ILG) !< Description [units] ON="WDSO"
      COMMON /ROW/ WDSSROW(ILG) !< Description [units] ON="WDSS"
      COMMON /ROW/ DD6ROW (ILG) !< Sulphate dry removal [Kg/(m2-sec)] ON=" DD6"
      COMMON /ROW/ PHDROW (ILG,ILEV) !< PH of cloud water for deep convective clouds [units] ON=" PHD"
      COMMON /ROW/ PHLROW (ILG,ILEV) !< PH of cloud water for large-scale clouds [units] ON=" PHL"
      COMMON /ROW/ PHSROW (ILG,ILEV) !< PH of cloud water for shallow convective clouds [units] ON=" PHS"
      COMMON /ROW/ SDHPROW(ILG) !< Sulphate production in deep convection due to hydrogen peroxide [Kg/(m2-sec)] ON="SDHP"
      COMMON /ROW/ SDO3ROW(ILG) !< Sulphate production in deep convection due to ozone [Kg/(m2-sec)] ON="SDO3"
      COMMON /ROW/ SLHPROW(ILG) !< Sulphate production in stratiform clouds due to hydrogen peroxide [Kg/(m2-sec)] ON="SLHP"
      COMMON /ROW/ SLO3ROW(ILG) !< Sulphate production in stratiform clouds due to ozone [Kg/(m2-sec)] ON="SLO3"
      COMMON /ROW/ SSHPROW(ILG) !< Sulphate production in shallow convection due to hydrogen peroxide [Kg/(m2-sec)] ON="SSHP"
      COMMON /ROW/ SSO3ROW(ILG) !< Sulphate production in shallow convection due to ozone [Kg/(m2-sec)] ON="SSO3"
      COMMON /ROW/ WDD6ROW(ILG) !< Sulphate wet removal due to deep convection [Kg/(m2-sec)] ON="WDD6"
      COMMON /ROW/ WDL6ROW(ILG) !< Sulphate wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDL6"
      COMMON /ROW/ WDS6ROW(ILG) !< Sulphate wet removal due to shallow convection [Kg/(m2-sec)] ON="WDS6"
#endif
#endif
#if (defined(pla) && defined(pam))
      COMMON /ROW/ SSLDROW (ILG,ILEV) !< Description [units] ON="SSLD"
      COMMON /ROW/ RESSROW (ILG,ILEV) !< Description [units] ON="RESS"
      COMMON /ROW/ VESSROW (ILG,ILEV) !< Description [units] ON="VESS"
      COMMON /ROW/ DSLDROW (ILG,ILEV) !< Description [units] ON="DSLD"
      COMMON /ROW/ REDSROW (ILG,ILEV) !< Description [units] ON="REDS"
      COMMON /ROW/ VEDSROW (ILG,ILEV) !< Description [units] ON="VEDS"
      COMMON /ROW/ BCLDROW (ILG,ILEV) !< Description [units] ON="BCLD"
      COMMON /ROW/ REBCROW (ILG,ILEV) !< Description [units] ON="REBC"
      COMMON /ROW/ VEBCROW (ILG,ILEV) !< Description [units] ON="VEBC"
      COMMON /ROW/ OCLDROW (ILG,ILEV) !< Description [units] ON="OCLD"
      COMMON /ROW/ REOCROW (ILG,ILEV) !< Description [units] ON="REOC"
      COMMON /ROW/ VEOCROW (ILG,ILEV) !< Description [units] ON="VEOC"
      COMMON /ROW/ AMLDROW (ILG,ILEV) !< Description [units] ON="AMLD"
      COMMON /ROW/ REAMROW (ILG,ILEV) !< Description [units] ON="REAM"
      COMMON /ROW/ VEAMROW (ILG,ILEV) !< Description [units] ON="VEAM"
      COMMON /ROW/ FR1ROW  (ILG,ILEV) !< Description [units] ON=" FR1"
      COMMON /ROW/ FR2ROW  (ILG,ILEV) !< Description [units] ON=" FR2"
      COMMON /ROW/ ZCDNROW (ILG,ILEV) !< Description [units] ON="ZCDN"
      COMMON /ROW/ BCICROW (ILG,ILEV) !< Description [units] ON="BCIC"
      COMMON /ROW/ OEDNROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ OERCROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ OIDNROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ OIRCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ SVVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSVVROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ SVMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ SVCBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ PNVBROW (ILG,ILEV,ISAINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ PNMBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ PNCBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSVBROW (ILG,ILEV,ISAINTT,KINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSMBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ PSCBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QNVBROW (ILG,ILEV,ISAINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ QNMBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QNCBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QSVBROW (ILG,ILEV,ISAINTT,KINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ QSMBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QSCBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QGVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ QGMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QGCBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QDVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ QDMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ QDCBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ONVBROW (ILG,ILEV,ISAINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ ONMBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ ONCBROW (ILG,ILEV,ISAINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ OSVBROW (ILG,ILEV,ISAINTT,KINTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ OSMBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ OSCBROW (ILG,ILEV,ISAINTT,KINTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ OGVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ OGMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ OGCBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DEVBROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ PDEVROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ DEMBROW (ILG,ILEV,KEXTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DECBROW (ILG,ILEV,KEXTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DIVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ PDIVROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ DIMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ DICBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ REVBROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ PREVROW (ILG,ILEV,KEXTT) !< Description [units] ON="LLLL"
      COMMON /ROW/ REMBROW (ILG,ILEV,KEXTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ RECBROW (ILG,ILEV,KEXTT,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ RIVBROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ PRIVROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ RIMBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ RICBROW (ILG,ILEV,NRMFLD) !< Description [units] ON="LLLL"
      COMMON /ROW/ SULIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ RSUIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ VSUIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F1SUROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F2SUROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ BCLIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ RBCIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ VBCIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F1BCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F2BCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ OCLIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ ROCIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ VOCIROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F1OCROW (ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ F2OCROW (ILG,ILEV) !< Description [units] ON="LLLL"
#if defined (xtrapla1)
      COMMON /ROW/ SNCNROW (ILG,ILEV) !< Description [units] ON="SNCN"
      COMMON /ROW/ SSUNROW (ILG,ILEV) !< Description [units] ON="SSUN"
      COMMON /ROW/ SCNDROW (ILG,ILEV) !< Description [units] ON="SCND"
      COMMON /ROW/ SGSPROW (ILG,ILEV) !< Description [units] ON="SGSP"
      COMMON /ROW/ CCNROW  (ILG,ILEV) !< Description [units] ON=" CCN"
      COMMON /ROW/ CC02ROW (ILG,ILEV) !< Description [units] ON="CC02"
      COMMON /ROW/ CC04ROW (ILG,ILEV) !< Description [units] ON="CC04"
      COMMON /ROW/ CC08ROW (ILG,ILEV) !< Description [units] ON="CC08"
      COMMON /ROW/ CC16ROW (ILG,ILEV) !< Description [units] ON="CC16"
      COMMON /ROW/ CCNEROW (ILG,ILEV) !< Description [units] ON="CCNE"
      COMMON /ROW/ ACASROW (ILG,ILEV) !< Description [units] ON="ACAS"
      COMMON /ROW/ ACOAROW (ILG,ILEV) !< Description [units] ON="ACOA"
      COMMON /ROW/ ACBCROW (ILG,ILEV) !< Description [units] ON="ACBC"
      COMMON /ROW/ ACSSROW (ILG,ILEV) !< Description [units] ON="ACSS"
      COMMON /ROW/ ACMDROW (ILG,ILEV) !< Description [units] ON="ACMD"
      COMMON /ROW/ NTROW   (ILG,ILEV) !< Description [units] ON=" N00"
      COMMON /ROW/ N20ROW  (ILG,ILEV) !< Description [units] ON=" N20"
      COMMON /ROW/ N50ROW  (ILG,ILEV) !< Description [units] ON=" N50"
      COMMON /ROW/ N100ROW (ILG,ILEV) !< Description [units] ON="N100"
      COMMON /ROW/ N200ROW (ILG,ILEV) !< Description [units] ON="N200"
      COMMON /ROW/ WTROW   (ILG,ILEV) !< Description [units] ON=" W00"
      COMMON /ROW/ W20ROW  (ILG,ILEV) !< Description [units] ON=" W20"
      COMMON /ROW/ W50ROW  (ILG,ILEV) !< Description [units] ON=" W50"
      COMMON /ROW/ W100ROW (ILG,ILEV) !< Description [units] ON="W100"
      COMMON /ROW/ W200ROW (ILG,ILEV) !< Description [units] ON="W200"
      COMMON /ROW/ RCRIROW (ILG,ILEV) !< Description [units] ON="RCRI"
      COMMON /ROW/ SUPSROW (ILG,ILEV) !< Description [units] ON="SUPS"
      COMMON /ROW/ HENRROW (ILG,ILEV) !< Description [units] ON="HENR"
      COMMON /ROW/ O3FRROW (ILG,ILEV) !< Description [units] ON="O3FR"
      COMMON /ROW/ H2O2FRROW(ILG,ILEV) !< Description [units] ON="HPFR"
      COMMON /ROW/ WPARROW (ILG,ILEV) !< Description [units] ON="WPAR"
      COMMON /ROW/ PM25ROW (ILG,ILEV) !< Description [units] ON="PM25"
      COMMON /ROW/ PM10ROW (ILG,ILEV) !< Description [units] ON="PM10"
      COMMON /ROW/ DM25ROW (ILG,ILEV) !< Description [units] ON="DM25"
      COMMON /ROW/ DM10ROW (ILG,ILEV) !< Description [units] ON="DM10"
      COMMON /ROW/ VNCNROW (ILG) !< Description [units] ON="VNCN"
      COMMON /ROW/ VASNROW (ILG) !< Description [units] ON="VASN"
      COMMON /ROW/ VSCDROW (ILG) !< Description [units] ON="VSCD"
      COMMON /ROW/ VGSPROW (ILG) !< Description [units] ON="VGSP"
      COMMON /ROW/ VOAEROW (ILG) !< Description [units] ON="VOAE"
      COMMON /ROW/ VBCEROW (ILG) !< Description [units] ON="VBCE"
      COMMON /ROW/ VASEROW (ILG) !< Description [units] ON="VASE"
      COMMON /ROW/ VMDEROW (ILG) !< Description [units] ON="VMDE"
      COMMON /ROW/ VSSEROW (ILG) !< Description [units] ON="VSSE"
      COMMON /ROW/ VOAWROW (ILG) !< Description [units] ON="VOAW"
      COMMON /ROW/ VBCWROW (ILG) !< Description [units] ON="VBCW"
      COMMON /ROW/ VASWROW (ILG) !< Description [units] ON="VASW"
      COMMON /ROW/ VMDWROW (ILG) !< Description [units] ON="VMDW"
      COMMON /ROW/ VSSWROW (ILG) !< Description [units] ON="VSSW"
      COMMON /ROW/ VOADROW (ILG) !< Description [units] ON="VOAD"
      COMMON /ROW/ VBCDROW (ILG) !< Description [units] ON="VBCD"
      COMMON /ROW/ VASDROW (ILG) !< Description [units] ON="VASD"
      COMMON /ROW/ VMDDROW (ILG) !< Description [units] ON="VMDD"
      COMMON /ROW/ VSSDROW (ILG) !< Description [units] ON="VSSD"
      COMMON /ROW/ VOAGROW (ILG) !< Description [units] ON="VOAG"
      COMMON /ROW/ VBCGROW (ILG) !< Description [units] ON="VBCG"
      COMMON /ROW/ VASGROW (ILG) !< Description [units] ON="VASG"
      COMMON /ROW/ VMDGROW (ILG) !< Description [units] ON="VMDG"
      COMMON /ROW/ VSSGROW (ILG) !< Description [units] ON="VSSG"
      COMMON /ROW/ VOACROW (ILG) !< Description [units] ON="VOAC"
      COMMON /ROW/ VBCCROW (ILG) !< Description [units] ON="VBCC"
      COMMON /ROW/ VASCROW (ILG) !< Description [units] ON="VASC"
      COMMON /ROW/ VMDCROW (ILG) !< Description [units] ON="VMDC"
      COMMON /ROW/ VSSCROW (ILG) !< Description [units] ON="VSSC"
      COMMON /ROW/ VASIROW (ILG) !< Description [units] ON="VASI"
      COMMON /ROW/ VAS1ROW (ILG) !< Description [units] ON="VAS1"
      COMMON /ROW/ VAS2ROW (ILG) !< Description [units] ON="VAS2"
      COMMON /ROW/ VAS3ROW (ILG) !< Description [units] ON="VAS3"
      COMMON /ROW/ VCCNROW (ILG) !< Description [units] ON="VCCN"
      COMMON /ROW/ VCNEROW (ILG) !< Description [units] ON="VCNE"
#endif
#if defined (xtrapla2)
      COMMON /ROW/ CORNROW (ILG,ILEV) !< Description [units] ON="CORN"
      COMMON /ROW/ CORMROW (ILG,ILEV) !< Description [units] ON="CORM"
      COMMON /ROW/ RSN1ROW (ILG,ILEV) !< Description [units] ON="RSN1"
      COMMON /ROW/ RSM1ROW (ILG,ILEV) !< Description [units] ON="RSM1"
      COMMON /ROW/ RSN2ROW (ILG,ILEV) !< Description [units] ON="RSN2"
      COMMON /ROW/ RSM2ROW (ILG,ILEV) !< Description [units] ON="RSM2"
      COMMON /ROW/ RSN3ROW (ILG,ILEV) !< Description [units] ON="RSN3"
      COMMON /ROW/ RSM3ROW (ILG,ILEV) !< Description [units] ON="RSM3"
      COMMON /ROW/ SDNUROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SDMAROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SDACROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SDCOROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SSSNROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SMDNROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SIANROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SSSMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SMDMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SEWMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SSUMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SOCMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SBCMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SIWMROW (ILG,ILEV,ISDNUM) !< Description [units] ON="LLLL"
      COMMON /ROW/ SDVLROW (ILG,ISDIAG) !< Description [units] ON="LLLL"
      COMMON /ROW/ VRN1ROW (ILG) !< Description [units] ON="VRN1"
      COMMON /ROW/ VRM1ROW (ILG) !< Description [units] ON="VRM1"
      COMMON /ROW/ VRN2ROW (ILG) !< Description [units] ON="VRN2"
      COMMON /ROW/ VRM2ROW (ILG) !< Description [units] ON="VRM2"
      COMMON /ROW/ VRN3ROW (ILG) !< Description [units] ON="VRN3"
      COMMON /ROW/ VRM3ROW (ILG) !< Description [units] ON="VRM3"
      COMMON /ROW/ DEFAROW(ILG) !< Description [units] ON="DEFA"
      COMMON /ROW/ DEFCROW(ILG) !< Description [units] ON="DEFC"
      COMMON /ROW/ DMACROW(ILG,ISDUST) !< Description [units] ON="LLLL"
      COMMON /ROW/ DMCOROW(ILG,ISDUST) !< Description [units] ON="LLLL"
      COMMON /ROW/ DNACROW(ILG,ISDUST) !< Description [units] ON="LLLL"
      COMMON /ROW/ DNCOROW(ILG,ISDUST) !< Description [units] ON="LLLL"
      COMMON /ROW/ DEFXROW(ILG,ISDIAG) !< Description [units] ON="LLLL"
      COMMON /ROW/ DEFNROW(ILG,ISDIAG) !< Description [units] ON="LLLL"
      COMMON /ROW/ TNSSROW(ILG) !< total number for sea salt [units] ON="LLLL"
      COMMON /ROW/ TNMDROW(ILG) !< total number for mineral dust [units] ON="LLLL"
      COMMON /ROW/ TNIAROW(ILG) !< total number for internally mixed aerosol [units] ON="LLLL"
      COMMON /ROW/ TMSSROW(ILG) !< total number for sea salt [units] ON="LLLL"
      COMMON /ROW/ TMMDROW(ILG) !< total mass for mineral dust [units] ON="LLLL"
      COMMON /ROW/ TMOCROW(ILG) !< total mass for organic carbon [units] ON="LLLL"
      COMMON /ROW/ TMBCROW(ILG) !< total mass for black carbon [units] ON="LLLL"
      COMMON /ROW/ TMSPROW(ILG) !< total mass for annonia sulphate [units] ON="LLLL"
      COMMON /ROW/ SNSSROW(ILG,ISDNUM) !< number size distribution for sea salt [units] ON="LLLL"
      COMMON /ROW/ SNMDROW(ILG,ISDNUM) !< number size distribution for mineral [units] ON="LLLL"
      COMMON /ROW/ SNIAROW(ILG,ISDNUM) !< number size distribution for internally mixed aerosol [units] ON="LLLL"
      COMMON /ROW/ SMSSROW(ILG,ISDNUM) !< mass size distribution for sea salt [units] ON="LLLL"
      COMMON /ROW/ SMMDROW(ILG,ISDNUM) !< mass size distribution for mineral dust [units] ON="LLLL"
      COMMON /ROW/ SMOCROW(ILG,ISDNUM) !< mass size distribution for organic carbon [units] ON="LLLL"
      COMMON /ROW/ SMBCROW(ILG,ISDNUM) !< mass size distribution for black carbon [units] ON="LLLL"
      COMMON /ROW/ SMSPROW(ILG,ISDNUM) !< mass size distribution for annonia sulphate [units] ON="LLLL"
      COMMON /ROW/ SIWHROW(ILG,ISDNUM) !< water for internally mixed aerosols [units] ON="LLLL"
      COMMON /ROW/ SEWHROW(ILG,ISDNUM) !< water for externally mixed aerosols [units] ON="LLLL"
#endif
#endif
#if defined xtrals
      REAL MLTIROW,MLTSROW
      COMMON /ROW/ AGGROW (ILG,ILEV) !< Aggregation of cloud ice to snow [(Kg/Kg)/sec] ON=" AGG"
      COMMON /ROW/ AUTROW (ILG,ILEV) !< Autoconversion of cloud liquid water to rain [(Kg/Kg)/sec] ON=" AUT"
      COMMON /ROW/ CNDROW (ILG,ILEV) !< Condensation and evaporation [(Kg/Kg)/sec] ON=" CND"
      COMMON /ROW/ DEPROW (ILG,ILEV) !< Removal and sublimation [(Kg/Kg)/sec] ON=" DEP"
      COMMON /ROW/ EVPROW (ILG,ILEV) !< Evaporation of rain water (clear-sky) [(Kg/Kg)/sec] ON=" EVP"
      COMMON /ROW/ FRHROW (ILG,ILEV) !< Homogeneous freezing(T ? 238.16) [(Kg/Kg)/sec] ON=" FRH"
      COMMON /ROW/ FRKROW (ILG,ILEV) !< Stochastic/heterogeneous freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ON=" FRK"
      COMMON /ROW/ FRSROW (ILG,ILEV) !< Contact freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ON=" FRS"
      COMMON /ROW/ MLTIROW(ILG,ILEV) !< Melting of cloud ice(T ? 273.16) [(Kg/Kg)/sec] ON="MLTI"
      COMMON /ROW/ MLTSROW(ILG,ILEV) !< Melting of snow(T ? 273.16) [(Kg/Kg)/sec] ON="MLTS"
      COMMON /ROW/ RACLROW(ILG,ILEV) !< Accretion of cloud water by rain [(Kg/Kg)/sec] ON="RACL"
      COMMON /ROW/ RAINROW(ILG,ILEV) !< Rainfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ON="RAIN"
      COMMON /ROW/ SACIROW(ILG,ILEV) !< Accretion of cloud ice by snow [(Kg/Kg)/sec] ON="SACI"
      COMMON /ROW/ SACLROW(ILG,ILEV) !< Accretion of cloud water by snow [(Kg/Kg)/sec] ON="SACL"
      COMMON /ROW/ SNOWROW(ILG,ILEV) !< Snowfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ON="SNOW"
      COMMON /ROW/ SUBROW (ILG,ILEV) !< Sublimation of snow (T ? 275.16) [(Kg/Kg)/sec] ON=" SUB"
      COMMON /ROW/ SEDIROW (ILG,ILEV) !< Description [units] ON="SEDI"
      COMMON /ROW/ RLIQROW(ILG,ILEV) !< Description [units] ON="RLIQ"
      COMMON /ROW/ RICEROW(ILG,ILEV) !< Description [units] ON="RICE"
      COMMON /ROW/ RLNCROW(ILG,ILEV) !< Description [units] ON=" LNC"
      COMMON /ROW/ CLIQROW(ILG,ILEV) !< Description [units] ON="CLIQ"
      COMMON /ROW/ CICEROW(ILG,ILEV) !< Description [units] ON="CICE"
      COMMON /ROW/ RLIQROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ RICEROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ RLNCROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLIQROL(ILG,ILEV) !< Description [units] ON="LLLL"
      COMMON /ROW/ CICEROL(ILG,ILEV) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ VAGGROW(ILG) !< Vertical integral of AGG [Kg/(m2-sec)] ON="VAGG"
      COMMON /ROW/ VAUTROW(ILG) !< Vertical integral of AUT [Kg/(m2-sec)] ON="VAUT"
      COMMON /ROW/ VCNDROW(ILG) !< Vertical integral of CND [Kg/(m2-sec)] ON="VCND"
      COMMON /ROW/ VDEPROW(ILG) !< Vertical integral of DEP [Kg/(m2-sec)] ON="VDEP"
      COMMON /ROW/ VEVPROW(ILG) !< Vertical integral of EVP [Kg/(m2-sec)] ON="VEVP"
      COMMON /ROW/ VFRHROW(ILG) !< Vertical integral of FRH [Kg/(m2-sec)] ON="VFRH"
      COMMON /ROW/ VFRKROW(ILG) !< Vertical integral of FRK [Kg/(m2-sec)] ON="VFRK"
      COMMON /ROW/ VFRSROW(ILG) !< Vertical integral of FRS [Kg/(m2-sec)] ON="VFRS"
      COMMON /ROW/ VMLIROW(ILG) !< Vertical integral of MLTI [Kg/(m2-sec)] ON="VMLI"
      COMMON /ROW/ VMLSROW(ILG) !< Vertical integral of MLTS [Kg/(m2-sec)] ON="VMLS"
      COMMON /ROW/ VRCLROW(ILG) !< Vertical integral of RACL [Kg/(m2-sec)] ON="VRCL"
      COMMON /ROW/ VSCIROW(ILG) !< Vertical integral of SACI [Kg/(m2-sec)] ON="VSCI"
      COMMON /ROW/ VSCLROW(ILG) !< Vertical integral of SACL [Kg/(m2-sec)] ON="VSCL"
      COMMON /ROW/ VSUBROW(ILG) !< Vertical integral of SUB [Kg/(m2-sec)] ON="VSUB"
      COMMON /ROW/ VSEDIROW(ILG) !< Description [units] ON="VSED"
      COMMON /ROW/ RELIQROW(ILG) !< Description [units] ON="RELL"
      COMMON /ROW/ REICEROW(ILG) !< Description [units] ON="RELI"
      COMMON /ROW/ CLDLIQROW(ILG) !< Description [units] ON="CLDL"
      COMMON /ROW/ CLDICEROW(ILG) !< Description [units] ON="CLDI"
      COMMON /ROW/ CTLNCROW(ILG) !< Description [units] ON="CTLN"
      COMMON /ROW/ CLLNCROW(ILG) !< Description [units] ON="CLLN"
      COMMON /ROW/ RELIQROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ REICEROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLDLIQROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLDICEROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CTLNCROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ CLLNCROL(ILG) !< Description [units] ON="LLLL"

#endif
#if defined (aodpth)
C
      COMMON /ROW/ EXB1ROW(ILG) !< Description [units] ON="EXB1"
      COMMON /ROW/ EXB2ROW(ILG) !< Description [units] ON="EXB2"
      COMMON /ROW/ EXB3ROW(ILG) !< Description [units] ON="EXB3"
      COMMON /ROW/ EXB4ROW(ILG) !< Description [units] ON="EXB4"
      COMMON /ROW/ EXB5ROW(ILG) !< Description [units] ON="EXB5"
      COMMON /ROW/ EXBTROW(ILG) !< Description [units] ON="EXBT"
      COMMON /ROW/ ODB1ROW(ILG) !< Description [units] ON="ODB1"
      COMMON /ROW/ ODB2ROW(ILG) !< Description [units] ON="ODB2"
      COMMON /ROW/ ODB3ROW(ILG) !< Description [units] ON="ODB3"
      COMMON /ROW/ ODB4ROW(ILG) !< Description [units] ON="ODB4"
      COMMON /ROW/ ODB5ROW(ILG) !< Description [units] ON="ODB5"
      COMMON /ROW/ ODBTROW(ILG) !< Description [units] ON="ODBT"
      COMMON /ROW/ ODBVROW(ILG) !< Description [units] ON="ODBV"
      COMMON /ROW/ OFB1ROW(ILG) !< Description [units] ON="OFB1"
      COMMON /ROW/ OFB2ROW(ILG) !< Description [units] ON="OFB2"
      COMMON /ROW/ OFB3ROW(ILG) !< Description [units] ON="OFB3"
      COMMON /ROW/ OFB4ROW(ILG) !< Description [units] ON="OFB4"
      COMMON /ROW/ OFB5ROW(ILG) !< Description [units] ON="OFB5"
      COMMON /ROW/ OFBTROW(ILG) !< Description [units] ON="OFBT"
      COMMON /ROW/ ABB1ROW(ILG) !< Description [units] ON="ABB1"
      COMMON /ROW/ ABB2ROW(ILG) !< Description [units] ON="ABB2"
      COMMON /ROW/ ABB3ROW(ILG) !< Description [units] ON="ABB3"
      COMMON /ROW/ ABB4ROW(ILG) !< Description [units] ON="ABB4"
      COMMON /ROW/ ABB5ROW(ILG) !< Description [units] ON="ABB5"
      COMMON /ROW/ ABBTROW(ILG) !< Description [units] ON="ABBT"
C
      COMMON /ROW/ EXB1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXB2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXB3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXB4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXB5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXBTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODB1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODB2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODB3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODB4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODB5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODBTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODBVROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFB1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFB2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFB3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFB4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFB5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFBTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABB1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABB2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABB3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABB4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABB5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABBTROL(ILG) !< Description [units] ON="LLLL"
C
      COMMON /ROW/ EXS1ROW(ILG) !< Description [units] ON="EXS1"
      COMMON /ROW/ EXS2ROW(ILG) !< Description [units] ON="EXS2"
      COMMON /ROW/ EXS3ROW(ILG) !< Description [units] ON="EXS3"
      COMMON /ROW/ EXS4ROW(ILG) !< Description [units] ON="EXS4"
      COMMON /ROW/ EXS5ROW(ILG) !< Description [units] ON="EXS5"
      COMMON /ROW/ EXSTROW(ILG) !< Description [units] ON="EXST"
      COMMON /ROW/ ODS1ROW(ILG) !< Description [units] ON="ODS1"
      COMMON /ROW/ ODS2ROW(ILG) !< Description [units] ON="ODS2"
      COMMON /ROW/ ODS3ROW(ILG) !< Description [units] ON="ODS3"
      COMMON /ROW/ ODS4ROW(ILG) !< Description [units] ON="ODS4"
      COMMON /ROW/ ODS5ROW(ILG) !< Description [units] ON="ODS5"
      COMMON /ROW/ ODSTROW(ILG) !< Description [units] ON="ODST"
      COMMON /ROW/ ODSVROW(ILG) !< Description [units] ON="ODSV"
      COMMON /ROW/ OFS1ROW(ILG) !< Description [units] ON="OFS1"
      COMMON /ROW/ OFS2ROW(ILG) !< Description [units] ON="OFS2"
      COMMON /ROW/ OFS3ROW(ILG) !< Description [units] ON="OFS3"
      COMMON /ROW/ OFS4ROW(ILG) !< Description [units] ON="OFS4"
      COMMON /ROW/ OFS5ROW(ILG) !< Description [units] ON="OFS5"
      COMMON /ROW/ OFSTROW(ILG) !< Description [units] ON="OFST"
      COMMON /ROW/ ABS1ROW(ILG) !< Description [units] ON="ABS1"
      COMMON /ROW/ ABS2ROW(ILG) !< Description [units] ON="ABS2"
      COMMON /ROW/ ABS3ROW(ILG) !< Description [units] ON="ABS3"
      COMMON /ROW/ ABS4ROW(ILG) !< Description [units] ON="ABS4"
      COMMON /ROW/ ABS5ROW(ILG) !< Description [units] ON="ABS5"
      COMMON /ROW/ ABSTROW(ILG) !< Description [units] ON="ABST"
C
      COMMON /ROW/ EXS1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXS2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXS3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXS4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXS5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ EXSTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODS1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODS2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODS3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODS4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODS5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODSTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ODSVROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFS1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFS2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFS3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFS4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFS5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ OFSTROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABS1ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABS2ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABS3ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABS4ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABS5ROL(ILG) !< Description [units] ON="LLLL"
      COMMON /ROW/ ABSTROL(ILG) !< Description [units] ON="LLLL"
C
#endif
#if defined use_cosp
! COSP INPUT
      COMMON /ROW/ RMIXROW(ILG,ILEV) !< RAIN MIXING RATIO [units] ON="RMIX"
      COMMON /ROW/ SMIXROW(ILG,ILEV) !< SNOW MIXING RATIO [units] ON="SMIX"
      COMMON /ROW/ RREFROW(ILG,ILEV) !< RAIN EFFECTIVE PARTICLE RADIUS [units] ON="RREF"
      COMMON /ROW/ SREFROW(ILG,ILEV) !< SNOW EFFECTIVE PARTICLE RADIUS [units] ON="SREF"
#endif
#if defined (xtradust)
      COMMON /ROW/ DUWDROW(ILG) !< Description [units] ON="DUWD"
      COMMON /ROW/ DUSTROW(ILG) !< Description [units] ON="DUST"
      COMMON /ROW/ DUTHROW(ILG) !< Description [units] ON="DUTH"
      COMMON /ROW/ USMKROW(ILG) !< Description [units] ON="USMK"
      COMMON /ROW/ FALLROW(ILG) !< Description [units] ON="FALL"
      COMMON /ROW/ FA10ROW(ILG) !< Description [units] ON="FA10"
      COMMON /ROW/ FA2ROW(ILG) !< Description [units] ON=" FA2"
      COMMON /ROW/ FA1ROW(ILG) !< Description [units] ON=" FA1"
      COMMON /ROW/ GUSTROW(ILG) !< Description [units] ON="GUST"
      COMMON /ROW/ ZSPDROW(ILG) !< Description [units] ON="ZSPD"
      COMMON /ROW/ VGFRROW(ILG) !< Description [units] ON="VGFR"
      COMMON /ROW/ SMFRROW(ILG) !< Description [units] ON="SMFR"
#endif
#if defined x01
      COMMON /ROW/ X01ROW (ILG,ILEV,NTRAC) !< Physics tracer field #1 specified by user [units] ON="X1xx"
#endif
#if defined x02
      COMMON /ROW/ X02ROW (ILG,ILEV,NTRAC) !< Physics tracer field #2 specified by user [units] ON="X2xx"
#endif
#if defined x03
      COMMON /ROW/ X03ROW (ILG,ILEV,NTRAC) !< Physics tracer field #3 specified by user [units] ON="X3xx"
#endif
#if defined x04
      COMMON /ROW/ X04ROW (ILG,ILEV,NTRAC) !< Physics tracer field #4 specified by user [units] ON="X4xx"
#endif
#if defined x05
      COMMON /ROW/ X05ROW (ILG,ILEV,NTRAC) !< Physics tracer field #5 specified by user [units] ON="X5xx"
#endif
#if defined x06
      COMMON /ROW/ X06ROW (ILG,ILEV,NTRAC) !< Physics tracer field #6 specified by user [units] ON="X6xx"
#endif
#if defined x07
      COMMON /ROW/ X07ROW (ILG,ILEV,NTRAC) !< Physics tracer field #7 specified by user [units] ON="X7xx"
#endif
#if defined x08
      COMMON /ROW/ X08ROW (ILG,ILEV,NTRAC) !< Physics tracer field #8 specified by user [units] ON="X8xx"
#endif
#if defined x09
      COMMON /ROW/ X09ROW (ILG,ILEV,NTRAC) !< Physics tracer field #9 specified by user [units] ON="X9xx"
#endif
!$OMP THREADPRIVATE (/ROW/)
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
