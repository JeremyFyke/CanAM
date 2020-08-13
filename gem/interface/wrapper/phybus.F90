#include "cppdef_config.h"
!!>\file
!!>\brief Brief description of the routine purpose.
!!!
!!! @author Routine author name(s)
!!
!C     * Mar 16/2019 - J. Cole     - Add  3-hour 2D fields (CF3hr,E3hr)
!C     * Nov 29/2018 - J. Cole     - Add/adjust tendencies
!C     * Nov 02/2018 - J. Cole     - Add radiative flux profiles
!C     * Nov 03/2018 - M.Lazare.   - Added GSNO and FNLA.
!C     *                           - Added 3HR save fields.
!C     * Oct 01/2018 - S.Kharin.   - Add XTVIROS for sampled burdens.
!C     * Aug 23/2018 - Vivek Arora - Remove PFHC and PEXF
!C     * Aug 21/2018 - M.Lazare.     Remove {ALSW,ALLW}.
!C     * Aug 14/2018 - M.Lazare.     Remove MASKROW,GTROL.
!C     * Aug 14/2018 - M.Lazare.     Remove {GTM,SICP,SICM,SICNP,SICM}.
!C     * Aug 01/2018 - M.Lazare.     Remove {OBEG,OBWG,RES,GC}.
!C     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
!C     *                           - Removed non-transient aerosol emission cpp blocks.
!C     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to
!C     *                             PAL/ROL.
!C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
!C     *                             PAL/ROL.
!C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
!C     * Feb 06/2018 - M.Lazare.    - Add {FTOX,FTOY} and {TDOX,TDOY}. Also PHIEROW.
!C     * Nov 01/2017 - J. Cole.     - Add arrays to support CMIP6 stratospheric
!C     *                              aerosols.
!C     * Aug 10/2017 - M.Lazare.    - Add FNROT.
!C     *                            - FLAK->{FLKR,FLKU}.
!C     *                            - LICN->GICN.
!C     *                            - Add lakes arrays.
!C     *                            - WSNOROT dimension changed from
!C     *                              to IM to support use over
!C     *                              sea/lake ice.
!C     * Aug 07/2017 - M.Lazare.    - Initial Git verison.
!C     * Mar 26/2015 - M.Lazare.    Final version for gcm18:
!C     *                            - Unused {CSTROL,CLTROL} removed.
!C     *                            - Add (for NEMO/CICE support):
!C     *                              HSEAROL,RAINSROL,SNOWSROL
!C     *                              OBEGROL,OBWGROL,BEGOROL,BWGOROL,
!C     *                              BEGIROL,HFLIROL,
!C     *                              HSEAROL,RAINSROL,SNOWSROL.
!C     *                            - Remove: FTILROW.
!C     *                            - Add (for harmonization of field
!C     *                              capacity and wilting point between
!C     *                              CTEM and CLASS): THLWROT.
!C     *                            - Add (for soil colour index look-up
!C     *                              for land surface albedo):
!C     *                              ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
!C     *                              SOCIROT.
!C     *                            - Add (for fractional land/water/ice):
!C     *                              SALBROT,CSALROT,EMISROW,EMISROT,
!C     *                              WRKAROL,WRKBROL,SNOROWO.
!C     *                            - Add (for PLA):
!C     *                              PSVVROW,PDEVROW,PDIVROW,PREVROW,PRIVROW.
!C     * Feb 04/2014 - M.Lazare.    Interim version for gcm18:
!C     *                            - NTLD used instead of IM for land-only
!C     *                              mosaic fields.
!C     *                            - FLAKROW,FLNDROW,GTROT,LICNROW added.
!C     * Nov 19/2013 - M.Lazare.    Cosmetic: Remove {GFLX,GA,HBL,ILMO,PET,UE,
!C     *                                      WTAB,ROFS,ROFB) "ROT" arrays.
!C     * Jul 10/2013 - M.Lazare/    Previous version compak11 for gcm17:
!C     *               K.Vonsalzen/ - FSF added as prognostic field
!C     *               J.Cole/        rather than residual.
!C     *                            - Extra diagnostic microphysics
!C     *                              fields added:
!C     *                              {SEDI,RLIQ,RICE,RLNC,CLIQ,CICE,
!C     *                               VSEDI,RELIQ,REICE,CLDLIQ,CLDICE,CTLNC,CLLNC}.
!C     *                            - New emission fields:
!C     *                              {SBIO,SSHI,OBIO,OSHI,BBIO,BSHI} and
!C     *                              required altitude field ALTI.
!C     *                            - Many new aerosol diagnostic fields
!C     *                              for PAM, including those for cpp options:
!C     *                              "pfrc", "xtrapla1" and "xtrapla2".
!C     *                            - The following fields were removed
!C     *                              from the "aodpth" cpp option:
!C     *                              {SAB1,SAB2,SAB3,SAB4,SAB5,SABT} and
!C     *                              {SAS1,SAS2,SAS3,SAS4,SAS5,SAST},
!C     *                              (both PAK and PAL).
!C     *                            - Due to the implementation of the mosaic
!C     *                              for CLASS_v3.6, prognostic fields
!C     *                              were changed from PAK/ROW to PAT/ROT,
!C     *                              with an extra "IM" dimension (for
!C     *                              the number of mosaic tiles).
!C     *                            - The instantaneous band-mean values for
!C     *                              solar fields are now prognostic
!C     *                              as well:{FSDB,FSFB,CSDB,CSFB,FSSB,FSSCB}.
!C     *                            - Removed "histemi" fields.
!C     * NB: The following are intermediate revisions to frozen gcm16 code
!C     *     (upwardly compatible) to support the new CLASS version in development:
!C     * Oct 19/2011 - M.Lazare.    - Add THR,THM,BI,PSIS,GRKS,THRA,HCPS,TCS,THFC,
!C     *                              PSIW,ALGD,ALGW,ZBTW,ISND,IGDR.
!C     * Oct 07/2011 - M.Lazare.    - Add GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
!C     * Jul 13/2011 - E.Chan.      - For selected variables, add new tile
!C     *                              versions (ROT) or convert from ROW to ROT.
!C     *                            - Add TPND, ZPND, TAV, QAV, WSNO, TSFS.
!C     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION COMROW10 FOR GCM16:
!C     *               K.VONSALZEN/ - MODIFY FIELDS TO SUPPORT A NEWER
!C     *               J.COLE/        VERSION OF COSP WHICH INCLUDES
!C     *               Y.PENG.        THE MODIS, MISR AND CERES AND
!C     *                              SAVE THE APPROPRIATE OUTPUT.
!C     *                            - REMOVE {FSA,FLA,FSTC,FLTC} AND
!C     *                              REPLACE BY {FSR,OLR,FSRC,OLRC}.
!C     *                            - NEW CONDITIONAL DIAGNOSTIC OUTPUT
!C     *                              UNDER CONTROL OF "XTRADUST" AND
!C     *                              "AODPTH".
!C     *                            - ADDITIONAL MAM RADIATION OUTPUT
!C     *                              FIELDS {FSAN,FLAN}.
!C     *                            - ADDITIONAL CORRELATED-K OUTPUT
!C     *                              FIELDS: "FLG", "FDLC" AND "FLAM".
!C     *                            - "FLGROL_R" IS ACTUAL CALCULATED
!C     *                              RADIATIVE FORCING TERM INSTEAD
!C     *                              OF "FDLROL_R-SIGMA*T**4".
!C     *                            - INCLUDE "ISEED" FOR RANDOM NUMBER
!C     *                              GENERATOR SEED NOW CALCULATED
!C     *                              IN MODEL DRIVER INSTEAD OF PHYSICS.
!C     * MAY 02/2010 - M.LAZARE/    PREVIOUS VERSION COMROW9I FOR GCM15I:
!C     *               K.VONSALZEN/ - ADD FSOPAL/FSOROL ("FSOL").
!C     *               J.COLE.      - ADD FIELDS {RMIX,SMIX,RREF,SREF}
!C     *                              FOR COSP INPUT, MANY FIELDS FOR
!C     *                              COSP OUTPUT (WITH DIFFERENT OPTIONS)
!C     *                              AND REMOVE PREVIOUS DIRECT ISCCP
!C     *                              FIELDS.
!C     *                            - ADD NEW DIAGNOSTIC FIELDS:
!C     *                              SWA (PAK/ROW AND PAL/ROL),SWX,SWXU,
!C     *                              SWXV,SRH,SRHN,SRHX,FSDC,FSSC,FDLC
!C     *                              AND REMOVE: SWMX.
!C     *                            - FOR CONVECTION, ADD: DMCD,DMCU AND
!C     *                              REMOVE: ACMT,DCMT,SCMT,PCPS,CLDS,
!C     *                              LHRD,LHRS,SHRD,SHRS.
!C     *                            - ADD FIELDS FOR CTEM UNDER CONTROL
!C     *                              OF NEW CPP DIRECTIVE: "COUPLER_CTEM".
!C     *                            - ADD NEW FIELDS FOR COUPLER: OFSG,
!C     *                              PHIS,PMSL,XSRF.
!C     *                            - PREVIOUS UPDATE DIRECIVE "HISTEMI"
!C     *                              CONVERTED TO CPP:
!C     *                              "TRANSIENT_AEROSOL_EMISSIONS" WITH
!C     *                              FURTHER CHOICE OF CPP DIRECTIVES
!C     *                              "HISTEMI" FOR HISTORICAL OR
!C     *                              "EMISTS" FOR FUTURE EMISSIONS.
!C     *                              THE "HISTEMI" FIELDS ARE THE
!C     *                              SAME AS PREVIOUSLY. FOR "EMISTS",
!C     *                              THE FOLLOWING ARE ADDED (BOTH PAK/ROW
!C     *                              AND PAL/ROL SINCE INTERPOLATED):
!C     *                              SAIR,SSFC,SSTK,SFIR,OAIR,OSFC,OSTK,OFIR,
!C     *                              BAIR,BSFC,BSTK,BFIR. THE FIRST LETTER
!C     *                              INDICATES THE SPECIES ("B" FOR BLACK
!C     *                              CARBON, "O" FOR ORGANIC CARBON AND
!C     *                              "S" FOR SULFUR), WHILE FOR EACH OF
!C     *                              THESE, THERE ARE "AIR" FOR AIRCRAFT,
!C     *                              "SFC" FOR SURFACE, "STK" FOR STACK
!C     *                              AND "FIR" FOR FIRE, EACH HAVING
!C     *                              DIFFERENT EMISSION HEIGHTS.
!C     *                            - FOR THE CHEMISTRY, THE FOLLOWING
!C     *                              FIELDS HAVE BEEN ADDED:
!C     *                              DDD,DDB,DDO,DDS,WDLD,WDLB,WDLO,WDLS,
!C     *                              WDDD,WDDB,WDDO,WDDS,WDSD,WDSB,WDSO,
!C     *                              WDSS,ESD,ESFS,EAIS,ESTS,EFIS,ESFB,
!C     *                              EAIB,ESTB,EFIB,ESFO,EAIO,ESTO,EFIO
!C     *                              AND THE FOLLOWING HAVE BEEN REMOVED:
!C     *                              ASFS,ASHP,ASO3,AWDS,DAFX,DCFX,DDA,DDC,
!C     *                              ESBT,ESFF,EOFF,EBFF,EOBB,EBBB,ESWF,
!C     *                              SFD,SFS,WDDA,WDDC,WDLA,WDLC,WDSA,WDSC,
!C     *                              CDPH,CLPH,CSPH.
!C     *                            - FAIRPAK/FAIRROW AND FAIRPAL/FAIRROL
!C     *                              ADDED FOR AIRCRAFT EMISSIONS
!C     *                            - O3CPAK/O3CROW AND O3CPAL/O3CROL
!C     *                              ADDED FOR CHEMICAL OZONE INTERPOLATION.
!C     *                            - UPDATE DIRECTIVES TURNED INTO
!C     *                              CPP DIRECTIVES.
!C     * FEB 20/2009 - M.LAZARE.    PREVIOUS VERSION COMROW9H FOR GCM15H:
!C     *                            - ADD NEW FIELDS FOR EMISSIONS: EOFF,
!C     *                              EBFF,EOBB,EBBB.
!C     *                            - ADD NEW FIELDS FOR DIAGNOSTICS OF
!C     *                              CONSERVATION: QTPT,XTPT.
!C     *                            - ADD NEW FIELD FOR CHEMISTRY: SFRC.
!C     *                            - ADD NEW DIAGNOSTIC CLOUD FIELDS
!C     *                              (USING OPTICAL DEPTH CUTOFF):
!C     *                              CLDO (BOTH PAK AND PAL).
!C     *                            - REORGANIZE EMISSION FORCING FIELDS
!C     *                              DEPENDANT WHETHER ARE UNDER
!C     *                              HISTORICAL EMISSIONS (%DF HISTEMI)
!C     *                              OR NOT.
!C     *                            - ADD FIELDS FOR EXPLOSIVE VOLCANOES:
!C     *                              VTAU AND TROP UNDER CONTROL OF
!C     *                              "%DF EXPLVOL". EACH HAVE BOTH PAK
!C     *                              AND PAL.
!C     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION COMROW9G FOR GCM15G:
!C     *               M.LAZARE/    -  ADD NEW RADIATIVE FORCING ARRAYS
!C     *               K.VONSALZEN/    (UNDER CONTROL OF "%DF RADFORCE").
!C     *               X.MA.        - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
!C     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
!C     *                              TDEM->EDSO (UNDER CONTROL OF
!C     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
!C     *                              AND INSTANTANEOUS CLWT,CIDT.
!C     *                            - New AEROCOM forcing fields:
!C     *                              EBWA,EOWA,ESWA,EOST (each with accumulated
!C     *                              and target),ESCV,EHCV,ESEV,EHEV,
!C     *                              EBBT,EOBT,EBFT,EOFT,ESDT,ESIT,ESST,
!C     *                              ESOT,ESPT,ESRT.
!C     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,EBC,
!C     *                              EOC,EOCF,ESO2,EVOL,HVOL.
!c     * Jan 11/2007 - M.Lazare/    Previous version comrow9f for gcm15f:
!c     *               J.Cole.      - Add isccp simulator fields from
!c     *                              Jason.
!c     *                            - Two extra new fields ("dmc" and "smc")
!c     *                              under control of "%if def,xtraconv".
!C     *                            - Remove "buoy" (now in physicff).
!C===================================================================
!C     * GENERAL PHYSICS ARRAYS.
!C
!      REAL LUINROW,LUIMROW,LRINROW,LRIMROW
!      REAL ILMOROW,LLAKROW,LDMXROW,LZICROW
#if defined (flake)
!      REAL LTAVROW,LTICROW,LTSNROW,LSHPROW
!      REAL LTMXROW,LTWBROW,LZSNROW
#endif
#if defined (cslm)
!      REAL NLKLROW
#endif
!      REAL LAMNROT,LAMXROT,LNZ0ROT,MVROT
!      REAL MVROW,NO3ROW,NH3ROW,NH4ROW,NO3ROL,NH3ROL,NH4ROL
!      REAL LW_EXT_SA_ROW, LW_EXT_SA_ROL,
!     &     LW_SSA_SA_ROW, LW_SSA_SA_ROL,
!     &     LW_G_SA_ROW,   LW_G_SA_ROL
!      REAL NTROW,N20ROW,N50ROW,N100ROW,N200ROW
!

module phybus
   public
   save

   real, pointer :: entbus(:,:) => null()
   real, pointer :: dynbus(:,:) => null()
   real, pointer :: perbus(:,:) => null()
   real, pointer :: volbus(:,:) => null()

        integer ::                 N_ALMCROW  =0
        integer ::                 N_ALMXROW  =0
        integer ::                  N_CICROW  =0
        integer ::                 N_CLCVROW  =0
        integer ::                  N_CLDROW  =0
        integer ::                  N_CLWROW  =0
        integer ::                 N_CSALROL  =0
        integer ::                 N_CSALROT  =0
        integer ::                 N_CVARROW  =0
        integer ::                 N_CVMCROW  =0
        integer ::                 N_CVSGROW  =0
        integer ::                 N_H2O2ROL  =0
        integer ::                 N_H2O2ROW  =0
        integer ::                 N_HNO3ROL  =0
        integer ::                 N_HNO3ROW  =0
        integer ::                  N_HRLROW  =0
        integer ::                  N_HRSROW  =0
        integer ::                 N_HRLCROW  =0
        integer ::                 N_HRSCROW  =0
        integer ::                  N_NH3ROL  =0
        integer ::                  N_NH3ROW  =0
        integer ::                  N_NH4ROL  =0
        integer ::                  N_NH4ROW  =0
        integer ::                  N_NO3ROL  =0
        integer ::                  N_NO3ROW  =0
        integer ::                   N_O3ROL  =0
        integer ::                   N_O3ROW  =0
        integer ::                  N_O3CROL  =0
        integer ::                  N_O3CROW  =0
        integer ::                   N_OHROL  =0
        integer ::                   N_OHROW  =0
        integer ::                 N_OMETROW  =0
        integer ::                   N_OZROL  =0
        integer ::                   N_OZROW  =0
        integer ::                 N_QWF0ROL  =0
        integer ::                 N_QWFMROL  =0
        integer ::                   N_RHROW  =0
        integer ::                 N_SALBROL  =0
        integer ::                 N_SALBROT  =0
        integer ::                 N_SCDNROW  =0
        integer ::                 N_SCLFROW  =0
        integer ::                 N_SLWCROW  =0
        integer ::                 N_SO4CROL  =0
        integer ::                 N_SO4CROW  =0
        integer ::                 N_TACNROW  =0
        integer ::                 N_TBNDROL  =0
        integer ::                 N_TBNDROW  =0
        integer ::                 N_EA55ROL  =0
        integer ::                 N_EA55ROW  =0
        integer ::                 N_WRKAROL  =0
        integer ::                 N_WRKBROL  =0
        integer ::                 N_ZDETROW  =0
        integer ::                 N_SFRCROL  =0
        integer ::                 N_ALTIROW  =0
!C
!C     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
!C     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
!C
        integer ::                 N_FTOXROW  =0
        integer ::                 N_FTOYROW  =0
        integer ::                 N_TDOXROW  =0
        integer ::                 N_TDOYROW  =0
!C
!C     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
!C     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
!C     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
!C
        integer ::                 N_PHIEROW  =0
!C
        integer ::                 N_ALPHROW  =0
        integer ::                 N_BEGIROL  =0
        integer ::                 N_BEGKROL  =0
        integer ::                 N_BEGLROL  =0
        integer ::                 N_BEGOROL  =0
        integer ::                  N_BEGROL  =0
        integer ::                 N_BWGIROL  =0
        integer ::                 N_BWGKROL  =0
        integer ::                 N_BWGLROL  =0
        integer ::                 N_BWGOROL  =0
        integer ::                  N_BWGROL  =0
        integer ::                 N_CBMFROL  =0
        integer ::                 N_CHFXROW  =0
        integer ::                 N_CICTROW  =0
        integer ::                  N_CLBROL  =0
        integer ::                  N_CLBROT  =0
        integer ::                 N_CLDTROW  =0
        integer ::                 N_CLDOROL  =0
        integer ::                 N_CLDOROW  =0
        integer ::                 N_CLDAROL  =0
        integer ::                 N_CLDAROW  =0
        integer ::                 N_CLWTROW  =0
        integer ::                 N_CQFXROW  =0
        integer ::                  N_CSBROL  =0
        integer ::                  N_CSBROT  =0
        integer ::                  N_CSDROL  =0
        integer ::                  N_CSDROT  =0
        integer ::                  N_CSFROL  =0
        integer ::                  N_CSFROT  =0
        integer ::                  N_CSZROL  =0
        integer ::                 N_DELTROW  =0
        integer ::                 N_DMSOROL  =0
        integer ::                 N_DMSOROW  =0
        integer ::                 N_EDMSROL  =0
        integer ::                 N_EDMSROW  =0
        integer ::                 N_EMISROW  =0
        integer ::                 N_EMISROT  =0
        integer ::                  N_ENVROW  =0
        integer ::                 N_FDLCROW  =0
        integer ::                 N_FDLCROT  =0
        integer ::                  N_FDLROT  =0
        integer ::                  N_FDLROW  =0
        integer ::                 N_FLAMROL  =0
        integer ::                 N_FLAMROW  =0
        integer ::                 N_FLANROW  =0
        integer ::                 N_FLANROL  =0
        integer ::                 N_FLGCROW  =0
        integer ::                  N_FLGROW  =0
        integer ::                  N_FLGROT  =0
        integer ::                 N_FLKRROW  =0
        integer ::                 N_FLKUROW  =0
        integer ::                 N_FLNDROW  =0
        integer ::                 N_FSAMROL  =0
        integer ::                 N_FSAMROW  =0
        integer ::                 N_FSANROW  =0
        integer ::                 N_FSANROL  =0
        integer ::                 N_FSDCROW  =0
        integer ::                  N_FSDROL  =0
        integer ::                  N_FSDROT  =0
        integer ::                  N_FSDROW  =0
        integer ::                  N_FSFROL  =0
        integer ::                  N_FSFROT  =0
        integer ::                 N_FSGCROW  =0
        integer ::                 N_FSGIROL  =0
        integer ::                 N_FSGOROL  =0
        integer ::                  N_FSGROT  =0
        integer ::                  N_FSGROW  =0
        integer ::                  N_FSIROL  =0
        integer ::                  N_FSIROT  =0
        integer ::                 N_FSLOROL  =0
        integer ::                 N_FSLOROW  =0
        integer ::                  N_FSOROW  =0
        integer ::                  N_FSRROW  =0
        integer ::                 N_FSRCROW  =0
        integer ::                 N_FSSCROW  =0
        integer ::                  N_FSSROW  =0
        integer ::                  N_FSVROL  =0
        integer ::                  N_FSVROW  =0
        integer ::                  N_FSVROT  =0
        integer ::                 N_FSDBROL  =0
        integer ::                 N_FSDBROT  =0
        integer ::                 N_FSFBROL  =0
        integer ::                 N_FSFBROT  =0
        integer ::                 N_CSDBROL  =0
        integer ::                 N_CSDBROT  =0
        integer ::                 N_CSFBROL  =0
        integer ::                 N_CSFBROT  =0
        integer ::                 N_FSSBROL  =0
        integer ::                 N_FSSBROT  =0
        integer ::                N_FSSCBROL  =0
        integer ::                N_FSSCBROT  =0
        integer ::                  N_GAMROW  =0
        integer ::                 N_GICNROW  =0
        integer ::                  N_GTAROW  =0
        integer ::                   N_GTROW  =0
        integer ::                   N_GTROT  =0
        integer ::                   N_GTROX  =0
        integer ::                  N_HFLROW  =0
        integer ::                  N_HFSROW  =0
        integer ::                 N_HSEAROL  =0
        integer ::                 N_OFSGROL  =0
        integer ::                  N_OLRROW  =0
        integer ::                 N_OLRCROW  =0
        integer ::                  N_PARROL  =0
        integer ::                  N_PARROT  =0
        integer ::                 N_PBLHROW  =0
        integer ::                 N_PBLTROW  =0
        integer ::                 N_PCHFROW  =0
        integer ::                 N_PCPCROW  =0
        integer ::                  N_PCPROW  =0
        integer ::                 N_PCPSROW  =0
        integer ::                 N_PHISROW  =0
        integer ::                 N_PLHFROW  =0
        integer ::                 N_PMSLROL  =0
        integer ::                  N_PSAROW  =0
        integer ::                 N_PSHFROW  =0
        integer ::                  N_PSIROW  =0
        integer ::                 N_PWATROM  =0
        integer ::                 N_PWATROW  =0
        integer ::                  N_QFSROW  =0
        integer ::                 N_QFSLROL  =0
        integer ::                 N_QFSOROL  =0
        integer ::                  N_QFXROW  =0
        integer ::                 N_QTPFROM  =0
        integer ::                 N_QTPHROM  =0
        integer ::                 N_QTPTROM  =0
        integer ::                N_RAINSROL  =0
        integer ::                 N_SICNROW  =0
        integer ::                  N_SICROW  =0
        integer ::                 N_SIGXROW  =0
        integer ::                 N_SLIMROL  =0
        integer ::                 N_SLIMRLW  =0
        integer ::                 N_SLIMRSH  =0
        integer ::                 N_SLIMRLH  =0
        integer ::                  N_SNOROW  =0
        integer ::                  N_SNOROT  =0
        integer ::                N_SNOWSROL  =0
        integer ::                   N_SQROW  =0
        integer ::                  N_SRHROW  =0
        integer ::                 N_SRHNROW  =0
        integer ::                 N_SRHXROW  =0
        integer ::                 N_STMNROW  =0
        integer ::                 N_STMXROW  =0
        integer ::                   N_STROW  =0
        integer ::                   N_SUROW  =0
        integer ::                   N_SVROW  =0
        integer ::                  N_SWAROW  =0
        integer ::                  N_SWAROL  =0
        integer ::                  N_SWXROW  =0
        integer ::                 N_SWXUROW  =0
        integer ::                 N_SWXVROW  =0
        integer ::                  N_TCVROW  =0
        integer ::                  N_TFXROW  =0
        integer ::                  N_UFSROW  =0
        integer ::                  N_UFSROL  =0
        integer ::                 N_UFSIROL  =0
        integer ::                 N_UFSOROL  =0
        integer ::                  N_VFSROW  =0
        integer ::                  N_VFSROL  =0
        integer ::                 N_VFSIROL  =0
        integer ::                 N_VFSOROL  =0
        integer ::                  N_RKMROW  =0
        integer ::                  N_RKHROW  =0
        integer ::                  N_RKQROW  =0
!
!C     INSTANTANEOUS VARIABLES FOR SAMPLING
!
        integer ::                   N_SWROL  =0
        integer ::                  N_SRHROL  =0
        integer ::                  N_PCPROL  =0
        integer ::                 N_PCPNROL  =0
        integer ::                 N_PCPCROL  =0
        integer ::                 N_QFSIROL  =0
        integer ::                  N_QFNROL  =0
        integer ::                 N_QFVFROL  =0
        integer ::              N_UFSINSTROL  =0
        integer ::              N_VFSINSTROL  =0
        integer ::                 N_HFLIROL  =0
        integer ::                 N_HFSIROL  =0
        integer ::                  N_FDLROL  =0
        integer ::                  N_FLGROL  =0
        integer ::                  N_FSSROL  =0
        integer ::                  N_FSGROL  =0
        integer ::                 N_FSSCROL  =0
        integer ::                 N_FSGCROL  =0
        integer ::                 N_FDLCROL  =0
        integer ::                  N_FSOROL  =0
        integer ::                  N_FSRROL  =0
        integer ::                  N_OLRROL  =0
        integer ::                 N_OLRCROL  =0
        integer ::                 N_FSRCROL  =0
        integer ::                N_PWATIROL  =0
        integer ::                 N_CLDTROL  =0
        integer ::                 N_CLWTROL  =0
        integer ::                 N_CICTROL  =0
        integer ::                 N_BALTROL  =0
        integer ::                N_PMSLIROL  =0
        integer ::                 N_CDCBROL  =0
        integer ::                 N_CSCBROL  =0
        integer ::                   N_GTROL  =0
!
        integer ::                  N_TCDROL  =0
        integer ::                  N_BCDROL  =0
        integer ::                   N_PSROL  =0
!
        integer ::                   N_STROL  =0
        integer ::                   N_SUROL  =0
        integer ::                   N_SVROL  =0
!
!C INSTANTANEOUS 3D FIELDS
        integer ::                  N_DMCROL  =0
        integer ::                   N_TAROL  =0
        integer ::                   N_UAROL  =0
        integer ::                   N_VAROL  =0
        integer ::                   N_QAROL  =0
        integer ::                   N_RHROL  =0
        integer ::                   N_ZGROL  =0
        integer ::                  N_RKHROL  =0
        integer ::                  N_RKMROL  =0
        integer ::                  N_RKQROL  =0
        integer ::                 N_TTLCROL  =0
        integer ::                 N_TTSCROL  =0
!
        integer ::                  N_TTPROL  =0
        integer ::                 N_TTPPROL  =0
        integer ::                 N_TTPVROL  =0
        integer ::                 N_TTPLROL  =0
        integer ::                 N_TTPSROL  =0
        integer ::                 N_TTPCROL  =0
        integer ::                 N_TTPMROL  =0
!
        integer ::                 N_QTPCROL  =0
        integer ::                 N_QTPMROL  =0
        integer ::                 N_QTPPROL  =0
        integer ::                 N_QTPVROL  =0
        integer ::                  N_QTPROL  =0
!
!C
!C     * 3-HOUR SAVE FIELDS.
!C
        integer ::               N_CLDT3HROW  =0
        integer ::                N_HFL3HROW  =0
        integer ::                N_HFS3HROW  =0
        integer ::                N_ROF3HROL  =0
        integer ::                N_WGL3HROW  =0
        integer ::                N_WGF3HROW  =0
        integer ::                N_PCP3HROW  =0
        integer ::               N_PCPC3HROW  =0
        integer ::               N_PCPL3HROW  =0
        integer ::               N_PCPS3HROW  =0
        integer ::               N_PCPN3HROW  =0
        integer ::                N_FDL3HROW  =0
        integer ::               N_FDLC3HROW  =0
        integer ::                N_FLG3HROW  =0
        integer ::                N_FSS3HROW  =0
        integer ::               N_FSSC3HROW  =0
        integer ::                N_FSD3HROW  =0
        integer ::                N_FSG3HROW  =0
        integer ::               N_FSGC3HROW  =0
        integer ::                 N_SQ3HROW  =0
        integer ::                 N_ST3HROW  =0
        integer ::                 N_SU3HROW  =0
        integer ::                 N_SV3HROW  =0
!
        integer ::                N_OLR3HROW  =0
        integer ::                N_FSR3HROW  =0
        integer ::               N_OLRC3HROW  =0
        integer ::               N_FSRC3HROW  =0
        integer ::                N_FSO3HROW  =0
        integer ::               N_PWAT3HROW  =0
        integer ::               N_CLWT3HROW  =0
        integer ::               N_CICT3HROW  =0
        integer ::               N_PMSL3HROW  =0
!
!C
!C     * OTHERS.
!C
        integer ::                N_ISEEDROW  =0
!C
!C     * LAKES.
!C
        integer ::                 N_BLAKROW  =0
        integer ::                 N_HLAKROW  =0
        integer ::                 N_LDMXROW  =0
        integer ::                 N_LLAKROW  =0
        integer ::                 N_LRIMROW  =0
        integer ::                 N_LRINROW  =0
        integer ::                 N_LUIMROW  =0
        integer ::                 N_LUINROW  =0
        integer ::                 N_LZICROW  =0
#if defined (cslm)
        integer ::                 N_DELUROW  =0
        integer ::                 N_DTMPROW  =0
        integer ::                 N_EXPWROW  =0
        integer ::                 N_GREDROW  =0
        integer ::                 N_NLKLROW  =0
        integer ::                 N_RHOMROW  =0
        integer ::                 N_T0LKROW  =0
        integer ::                 N_TKELROW  =0
        integer ::                 N_TLAKROW  =0
!C
        integer ::                 N_FLGLROW  =0
        integer ::                  N_FNLROW  =0
        integer ::                 N_FSGLROW  =0
        integer ::                 N_HFCLROW  =0
        integer ::                 N_HFLLROW  =0
        integer ::                 N_HFSLROW  =0
        integer ::                 N_HMFLROW  =0
        integer ::                  N_PILROW  =0
        integer ::                  N_QFLROW  =0
#endif
#if defined (flake)
        integer ::                 N_LSHPROW  =0
        integer ::                 N_LTAVROW  =0
        integer ::                 N_LTICROW  =0
        integer ::                 N_LTMXROW  =0
        integer ::                 N_LTSNROW  =0
        integer ::                 N_LTWBROW  =0
        integer ::                 N_LZSNROW  =0
#endif
!C
!C     * EMISSIONS.
!C
        integer ::                 N_EOSTROW  =0
        integer ::                 N_EOSTROL  =0
!C
        integer ::                 N_ESCVROW  =0
        integer ::                 N_EHCVROW  =0
        integer ::                 N_ESEVROW  =0
        integer ::                 N_EHEVROW  =0
!C
#if defined transient_aerosol_emissions
        integer ::                 N_FBBCROW  =0
        integer ::                 N_FBBCROL  =0
        integer ::                 N_FAIRROW  =0
        integer ::                 N_FAIRROL  =0
#if defined emists
        integer ::                 N_SAIRROW  =0
        integer ::                 N_SSFCROW  =0
        integer ::                 N_SBIOROW  =0
        integer ::                 N_SSHIROW  =0
        integer ::                 N_SSTKROW  =0
        integer ::                 N_SFIRROW  =0
        integer ::                 N_SAIRROL  =0
        integer ::                 N_SSFCROL  =0
        integer ::                 N_SBIOROL  =0
        integer ::                 N_SSHIROL  =0
        integer ::                 N_SSTKROL  =0
        integer ::                 N_SFIRROL  =0
        integer ::                 N_OAIRROW  =0
        integer ::                 N_OSFCROW  =0
        integer ::                 N_OBIOROW  =0
        integer ::                 N_OSHIROW  =0
        integer ::                 N_OSTKROW  =0
        integer ::                 N_OFIRROW  =0
        integer ::                 N_OAIRROL  =0
        integer ::                 N_OSFCROL  =0
        integer ::                 N_OBIOROL  =0
        integer ::                 N_OSHIROL  =0
        integer ::                 N_OSTKROL  =0
        integer ::                 N_OFIRROL  =0
        integer ::                 N_BAIRROW  =0
        integer ::                 N_BSFCROW  =0
        integer ::                 N_BBIOROW  =0
        integer ::                 N_BSHIROW  =0
        integer ::                 N_BSTKROW  =0
        integer ::                 N_BFIRROW  =0
        integer ::                 N_BAIRROL  =0
        integer ::                 N_BSFCROL  =0
        integer ::                 N_BBIOROL  =0
        integer ::                 N_BSHIROL  =0
        integer ::                 N_BSTKROL  =0
        integer ::                 N_BFIRROL  =0
#endif
#endif
#if (defined(pla) && defined(pfrc))
        integer ::                N_AMLDFROW  =0
        integer ::                N_AMLDFROL  =0
        integer ::                N_REAMFROW  =0
        integer ::                N_REAMFROL  =0
        integer ::                N_VEAMFROW  =0
        integer ::                N_VEAMFROL  =0
        integer ::                 N_FR1FROW  =0
        integer ::                 N_FR1FROL  =0
        integer ::                 N_FR2FROW  =0
        integer ::                 N_FR2FROL  =0
        integer ::                N_SSLDFROW  =0
        integer ::                N_SSLDFROL  =0
        integer ::                N_RESSFROW  =0
        integer ::                N_RESSFROL  =0
        integer ::                N_VESSFROW  =0
        integer ::                N_VESSFROL  =0
        integer ::                N_DSLDFROW  =0
        integer ::                N_DSLDFROL  =0
        integer ::                N_REDSFROW  =0
        integer ::                N_REDSFROL  =0
        integer ::                N_VEDSFROW  =0
        integer ::                N_VEDSFROL  =0
        integer ::                N_BCLDFROW  =0
        integer ::                N_BCLDFROL  =0
        integer ::                N_REBCFROW  =0
        integer ::                N_REBCFROL  =0
        integer ::                N_VEBCFROW  =0
        integer ::                N_VEBCFROL  =0
        integer ::                N_OCLDFROW  =0
        integer ::                N_OCLDFROL  =0
        integer ::                N_REOCFROW  =0
        integer ::                N_REOCFROL  =0
        integer ::                N_VEOCFROW  =0
        integer ::                N_VEOCFROL  =0
        integer ::                N_ZCDNFROW  =0
        integer ::                N_ZCDNFROL  =0
        integer ::                N_BCICFROW  =0
        integer ::                N_BCICFROL  =0
        integer ::                N_BCDPFROW  =0
        integer ::                N_BCDPFROL  =0
#endif
!C
!C     * GENERAL TRACER ARRAYS.
!C
        integer ::                  N_XFSROW  =0
        integer ::                 N_XSFXROL  =0
        integer ::                 N_XSFXROW  =0
        integer ::                 N_XSRFROL  =0
        integer ::                 N_XSRFROW  =0
        integer ::                 N_XTPFROM  =0
        integer ::                 N_XTPHROM  =0
        integer ::                 N_XTPTROM  =0
        integer ::                 N_XTVIROS  =0
        integer ::                 N_XTVIROW  =0
        integer ::                 N_XTVIROM  =0
        integer ::                 N_XWF0ROL  =0
        integer ::                 N_XWFMROL  =0
!C
!C     * LAND SURFACE SCHEME ARRAYS.
!C
        integer ::                 N_ALICROT  =0
        integer ::                 N_ALVCROT  =0
        integer ::                 N_CLAYROT  =0
        integer ::                 N_CMASROT  =0
        integer ::                  N_DZGROW  =0
        integer ::                 N_FCANROT  =0
        integer ::                 N_GFLXROW  =0
        integer ::                 N_HFCGROW  =0
        integer ::                 N_HMFGROW  =0
        integer ::                 N_LAMNROT  =0
        integer ::                 N_LAMXROT  =0
        integer ::                 N_LNZ0ROT  =0
        integer ::                 N_ORGMROT  =0
        integer ::                 N_PORGROW  =0
        integer ::                 N_FCAPROW  =0
        integer ::                 N_DLZWROT  =0
        integer ::                 N_PORGROT  =0
        integer ::                 N_THFCROT  =0
        integer ::                 N_THLWROT  =0
        integer ::                  N_THRROT  =0
        integer ::                  N_THMROT  =0
        integer ::                   N_BIROT  =0
        integer ::                 N_PSISROT  =0
        integer ::                 N_GRKSROT  =0
        integer ::                 N_THRAROT  =0
        integer ::                 N_HCPSROT  =0
        integer ::                  N_TCSROT  =0
        integer ::                 N_PSIWROT  =0
        integer ::                 N_ZBTWROT  =0
        integer ::                 N_ISNDROT  =0
        integer ::                 N_QFVGROW  =0
        integer ::                 N_ROOTROT  =0
        integer ::                 N_SANDROT  =0
        integer ::                   N_TGROW  =0
        integer ::                   N_TGROT  =0
        integer ::                 N_THICROT  =0
        integer ::                 N_THLQROT  =0
        integer ::                  N_WGFROW  =0
        integer ::                  N_WGLROW  =0
!C
        integer ::                   N_ANROW  =0
        integer ::                   N_ANROT  =0
        integer ::                 N_DPTHROT  =0
        integer ::                N_ALGDVROT  =0
        integer ::                N_ALGDNROT  =0
        integer ::                N_ALGWVROT  =0
        integer ::                N_ALGWNROT  =0
        integer ::                 N_IGDRROT  =0
        integer ::                 N_DPTHROW  =0
        integer ::                  N_DRNROT  =0
        integer ::                   N_DRROW  =0
        integer ::                 N_FLGGROW  =0
        integer ::                 N_FLGNROW  =0
        integer ::                 N_FLGVROW  =0
        integer ::                 N_FNLAROW  =0
        integer ::                   N_FNROW  =0
        integer ::                   N_FNROT  =0
        integer ::                 N_FSGGROW  =0
        integer ::                 N_FSGNROW  =0
        integer ::                 N_FSGVROW  =0
        integer ::                  N_FVGROW  =0
        integer ::                  N_FVNROW  =0
        integer ::                   N_GAROW  =0
        integer ::                 N_GSNOROW  =0
        integer ::                  N_HBLROW  =0
        integer ::                 N_HFCNROW  =0
        integer ::                 N_HFCVROW  =0
        integer ::                 N_HFLGROW  =0
        integer ::                 N_HFLNROW  =0
        integer ::                 N_HFLVROW  =0
        integer ::                 N_HFSGROW  =0
        integer ::                 N_HFSNROW  =0
        integer ::                 N_HFSVROW  =0
        integer ::                 N_HMFNROW  =0
        integer ::                 N_HMFVROW  =0
        integer ::                 N_ILMOROW  =0
        integer ::                   N_MVROT  =0
        integer ::                   N_MVROW  =0
        integer ::                 N_PCPNROW  =0
        integer ::                  N_PETROW  =0
        integer ::                  N_PIGROW  =0
        integer ::                  N_PINROW  =0
        integer ::                 N_PIVFROW  =0
        integer ::                 N_PIVLROW  =0
        integer ::                  N_QFGROW  =0
        integer ::                  N_QFNROW  =0
        integer ::                 N_QFVFROW  =0
        integer ::                 N_QFVLROW  =0
        integer ::                 N_RHONROW  =0
        integer ::                 N_RHONROT  =0
        integer ::                 N_ROFBROW  =0
        integer ::                  N_REFROT  =0
        integer ::                  N_REFROW  =0
        integer ::                 N_BCSNROT  =0
        integer ::                 N_BCSNROW  =0
        integer ::                 N_ROFNROW  =0
        integer ::                 N_ROFOROL  =0
        integer ::                 N_ROFOROW  =0
        integer ::                  N_ROFROL  =0
        integer ::                  N_ROFROW  =0
        integer ::                 N_ROFSROW  =0
        integer ::                 N_ROFVROW  =0
        integer ::                 N_ROVGROW  =0
        integer ::                 N_SKYGROW  =0
        integer ::                 N_SKYNROW  =0
        integer ::                 N_SMLTROW  =0
        integer ::                 N_SOCIROT  =0
        integer ::                 N_TBASROW  =0
        integer ::                 N_TBASROT  =0
        integer ::                   N_TNROW  =0
        integer ::                   N_TNROT  =0
        integer ::                   N_TTROW  =0
        integer ::                   N_TTROT  =0
        integer ::                   N_TVROW  =0
        integer ::                   N_TVROT  =0
        integer ::                   N_UEROW  =0
        integer ::                 N_WTABROW  =0
        integer ::                 N_WTRGROW  =0
        integer ::                 N_WTRNROW  =0
        integer ::                 N_WTRVROW  =0
        integer ::                  N_WVFROW  =0
        integer ::                  N_WVFROT  =0
        integer ::                  N_WVLROW  =0
        integer ::                  N_WVLROT  =0
        integer ::                   N_ZNROW  =0
        integer ::                 N_DEPBROW  =0
        integer ::                 N_TPNDROT  =0
        integer ::                 N_ZPNDROW  =0
        integer ::                 N_ZPNDROT  =0
        integer ::                  N_TAVROT  =0
        integer ::                  N_QAVROT  =0
        integer ::                 N_WSNOROW  =0
        integer ::                 N_WSNOROT  =0
!
        integer ::                 N_FAREROT  =0
        integer ::                 N_TSFSROT  =0
#if defined (agcm_ctem)
!C
!C     * CTEM RELATED VARIABLES
!C
        integer ::                N_CFCANROT  =0
        integer ::                N_CALVCROT  =0
        integer ::                N_CALICROT  =0
!
        integer ::                N_ZOLNCROT  =0
        integer ::                N_CMASCROT  =0
        integer ::                N_RMATCROT  =0
        integer ::                N_RTCTMROT  =0
!
        integer ::                 N_AILCROT  =0
        integer ::                 N_PAICROT  =0
        integer ::                N_SLAICROT  =0
!
        integer ::                N_FCANCROT  =0
        integer ::                N_TODFCROT  =0
        integer ::                N_AILCGROT  =0
        integer ::                 N_SLAIROT  =0
        integer ::               N_CO2CG1ROT  =0
        integer ::               N_CO2CG2ROT  =0
        integer ::               N_CO2CS1ROT  =0
        integer ::               N_CO2CS2ROT  =0
        integer ::                 N_ANCGRTL  =0
        integer ::                 N_ANCSRTL  =0
        integer ::                N_RMLCGRTL  =0
        integer ::                N_RMLCSRTL  =0
!
        integer ::                N_FSNOWRTL  =0
        integer ::                N_TCANORTL  =0
        integer ::                N_TCANSRTL  =0
        integer ::                   N_TARTL  =0
        integer ::              N_CFLUXCSROT  =0
        integer ::              N_CFLUXCGROT  =0
!
        integer ::                 N_TBARRTL  =0
        integer ::                N_TBARCRTL  =0
        integer ::               N_TBARCSRTL  =0
        integer ::                N_TBARGRTL  =0
        integer ::               N_TBARGSRTL  =0
        integer ::               N_THLIQCRTL  =0
        integer ::               N_THLIQGRTL  =0
        integer ::               N_THICECRTL  =0
!C
!      REAL LGHTROW,LITRCROT,LEAFSROT,LASTRROT,LASTSROT,NEWFROT
!C
!C     * INVARIANT.
!C
        integer ::                 N_WETFROW  =0
        integer ::                 N_WETSROW  =0
        integer ::                 N_LGHTROW  =0
!C
!C     * TIME VARYING.
!C
        integer ::                N_SOILCROT  =0
        integer ::                N_LITRCROT  =0
        integer ::                N_ROOTCROT  =0
        integer ::                N_STEMCROT  =0
        integer ::               N_GLEAFCROT  =0
        integer ::               N_BLEAFCROT  =0
        integer ::                N_FALLHROT  =0
        integer ::                N_POSPHROT  =0
        integer ::                N_LEAFSROT  =0
        integer ::                N_GROWTROT  =0
        integer ::                N_LASTRROT  =0
        integer ::                N_LASTSROT  =0
        integer ::               N_THISYLROT  =0
        integer ::                N_STEMHROT  =0
        integer ::                N_ROOTHROT  =0
        integer ::                N_TEMPCROT  =0
        integer ::                N_AILCBROT  =0
        integer ::                N_BMASVROT  =0
        integer ::                 N_VEGHROT  =0
        integer ::                N_ROOTDROT  =0
!C
        integer ::                 N_PREFROT  =0
        integer ::                 N_NEWFROT  =0
!C
        integer ::                 N_CVEGROT  =0
        integer ::                 N_CDEBROT  =0
        integer ::                 N_CHUMROT  =0
        integer ::                 N_FCOLROT  =0
!C
!C     * CTEM DIAGNOSTIC OUTPUT FIELDS.
!C
        integer ::                 N_CVEGROW  =0
        integer ::                 N_CDEBROW  =0
        integer ::                 N_CHUMROW  =0
        integer ::                 N_CLAIROW  =0
        integer ::                 N_CFNPROW  =0
        integer ::                 N_CFNEROW  =0
        integer ::                 N_CFRVROW  =0
        integer ::                 N_CFGPROW  =0
        integer ::                 N_CFNBROW  =0
        integer ::                 N_CFFVROW  =0
        integer ::                 N_CFFDROW  =0
        integer ::                 N_CFLVROW  =0
        integer ::                 N_CFLDROW  =0
        integer ::                 N_CFLHROW  =0
        integer ::                 N_CBRNROW  =0
        integer ::                 N_CFRHROW  =0
        integer ::                 N_CFHTROW  =0
        integer ::                 N_CFLFROW  =0
        integer ::                 N_CFRDROW  =0
        integer ::                 N_CFRGROW  =0
        integer ::                 N_CFRMROW  =0
        integer ::                 N_CVGLROW  =0
        integer ::                 N_CVGSROW  =0
        integer ::                 N_CVGRROW  =0
        integer ::                 N_CFNLROW  =0
        integer ::                 N_CFNSROW  =0
        integer ::                 N_CFNRROW  =0
        integer ::                 N_CH4HROW  =0
        integer ::                 N_CH4NROW  =0
        integer ::                 N_WFRAROW  =0
        integer ::                 N_CW1DROW  =0
        integer ::                 N_CW2DROW  =0
        integer ::                 N_FCOLROW  =0
        integer ::                 N_CURFROW  =0
!
!C     Additional CTEM related CMIP6 output
!
        integer ::                 N_BRFRROW  =0
        integer ::                 N_C3CRROW  =0
        integer ::                 N_C4CRROW  =0
        integer ::                 N_CRPFROW  =0
        integer ::                 N_C3GRROW  =0
        integer ::                 N_C4GRROW  =0
        integer ::                 N_GRSFROW  =0
        integer ::                 N_BDTFROW  =0
        integer ::                 N_BETFROW  =0
        integer ::                 N_NDTFROW  =0
        integer ::                 N_NETFROW  =0
        integer ::                 N_TREEROW  =0
        integer ::                 N_VEGFROW  =0
        integer ::                 N_C3PFROW  =0
        integer ::                 N_C4PFROW  =0
        integer ::                 N_CLNDROW  =0
!
!C
!C Instantaneous output (used for subdaily output)
!C
        integer ::                 N_CFGPROL  =0
        integer ::                 N_CFRVROL  =0
        integer ::                 N_CFRHROL  =0
        integer ::                 N_CFRDROL  =0
!
#endif
!C
#if defined explvol
        integer ::                 N_VTAUROW  =0
        integer ::                 N_VTAUROL  =0
        integer ::        N_W055_VTAU_SA_ROW  =0
        integer ::        N_W055_VTAU_SA_ROL  =0
        integer ::     N_W055_EXT_GCM_SA_ROW  =0
        integer ::     N_W055_EXT_GCM_SA_ROL  =0
        integer ::        N_W110_VTAU_SA_ROW  =0
        integer ::        N_W110_VTAU_SA_ROL  =0
        integer ::     N_W110_EXT_GCM_SA_ROW  =0
        integer ::     N_W110_EXT_GCM_SA_ROL  =0
        integer ::                 N_TROPROW  =0
        integer ::                 N_TROPROL  =0
#endif
        integer ::                 N_SPOTROW  =0
        integer ::                 N_ST01ROW  =0
        integer ::                 N_ST02ROW  =0
        integer ::                 N_ST03ROW  =0
        integer ::                 N_ST04ROW  =0
        integer ::                 N_ST06ROW  =0
        integer ::                 N_ST13ROW  =0
        integer ::                 N_ST14ROW  =0
        integer ::                 N_ST15ROW  =0
        integer ::                 N_ST16ROW  =0
        integer ::                 N_ST17ROW  =0
        integer ::                 N_SUZ0ROW  =0
        integer ::                 N_SUZ0ROL  =0
        integer ::                 N_PDSFROW  =0
        integer ::                 N_PDSFROL  =0
!
#ifdef rad_flux_profs
!! Note that for vertical profiles
!! Level 1 is the top of atmosphere
!! Level 2 is the top of the model
!! Level ILEV+2 is the surface
        integer ::                 N_FSAUROW  =0
        integer ::                 N_FSADROW  =0
        integer ::                 N_FLAUROW  =0
        integer ::                 N_FLADROW  =0
        integer ::                 N_FSCUROW  =0
        integer ::                 N_FSCDROW  =0
        integer ::                 N_FLCUROW  =0
        integer ::                 N_FLCDROW  =0
#endif
        integer ::                 N_FSAUROL  =0
        integer ::                 N_FSADROL  =0
        integer ::                 N_FLAUROL  =0
        integer ::                 N_FLADROL  =0
        integer ::                 N_FSCUROL  =0
        integer ::                 N_FSCDROL  =0
        integer ::                 N_FLCUROL  =0
        integer ::                 N_FLCDROL  =0
!
#if defined radforce
!
        integer ::               N_FSAUROW_R  =0
        integer ::               N_FSADROW_R  =0
        integer ::               N_FLAUROW_R  =0
        integer ::               N_FLADROW_R  =0
        integer ::               N_FSCUROW_R  =0
        integer ::               N_FSCDROW_R  =0
        integer ::               N_FLCUROW_R  =0
        integer ::               N_FLCDROW_R  =0
        integer ::               N_FSAUROL_R  =0
        integer ::               N_FSADROL_R  =0
        integer ::               N_FLAUROL_R  =0
        integer ::               N_FLADROL_R  =0
        integer ::               N_FSCUROL_R  =0
        integer ::               N_FSCDROL_R  =0
        integer ::               N_FLCUROL_R  =0
        integer ::               N_FLCDROL_R  =0
!C
        integer ::                N_RDTROW_R  =0
        integer ::                N_RDTROL_R  =0
        integer ::                N_RDTROM_R  =0
        integer ::                N_HRSROW_R  =0
        integer ::                N_HRLROW_R  =0
        integer ::               N_HRSCROW_R  =0
        integer ::               N_HRLCROW_R  =0
!
        integer ::                N_FSGROL_R  =0
        integer ::                N_CSBROL_R  =0
        integer ::                N_FSSROL_R  =0
        integer ::               N_FSSCROL_R  =0
        integer ::                N_CLBROL_R  =0
        integer ::                N_FLGROL_R  =0
        integer ::                N_FDLROL_R  =0
        integer ::               N_FDLCROL_R  =0
        integer ::                N_FSRROL_R  =0
        integer ::               N_FSRCROL_R  =0
        integer ::                N_FSOROL_R  =0
        integer ::                N_OLRROL_R  =0
        integer ::               N_OLRCROL_R  =0
        integer ::               N_FSLOROL_R  =0
!
        integer ::                N_CSBROT_R  =0
        integer ::                N_CLBROT_R  =0
        integer ::                N_FSGROT_R  =0
        integer ::                N_FLGROT_R  =0
        integer ::                  N_KTHROL  =0
#endif
#if defined tprhs
        integer ::                  N_TTPROW  =0
#endif
#if defined qprhs
        integer ::                  N_QTPROW  =0
#endif
#if defined uprhs
        integer ::                  N_UTPROW  =0
#endif
#if defined vprhs
        integer ::                  N_VTPROW  =0
#endif
#if defined qconsav
        integer ::                 N_QADDROW  =0
        integer ::                 N_QTPHROW  =0
        integer ::                 N_QTPFROW  =0
#endif
#if defined tprhsc
        integer ::                 N_TTPCROW  =0
        integer ::                 N_TTPKROW  =0
        integer ::                 N_TTPMROW  =0
        integer ::                 N_TTPNROW  =0
        integer ::                 N_TTPPROW  =0
        integer ::                 N_TTPVROW  =0
#endif
#if (defined (tprhsc) || defined (radforce))
        integer ::                 N_TTPLROW  =0
        integer ::                 N_TTPSROW  =0
        integer ::                 N_TTSCROW  =0
        integer ::                 N_TTLCROW  =0
#endif
#if defined qprhsc
        integer ::                 N_QTPCROW  =0
        integer ::                 N_QTPMROW  =0
        integer ::                 N_QTPPROW  =0
        integer ::                 N_QTPVROW  =0
#endif
#if defined uprhsc
        integer ::                 N_UTPCROW  =0
        integer ::                 N_UTPGROW  =0
        integer ::                 N_UTPNROW  =0
        integer ::                 N_UTPSROW  =0
        integer ::                 N_UTPVROW  =0
#endif
#if defined vprhsc
        integer ::                 N_VTPCROW  =0
        integer ::                 N_VTPGROW  =0
        integer ::                 N_VTPNROW  =0
        integer ::                 N_VTPSROW  =0
        integer ::                 N_VTPVROW  =0
#endif
#if defined xconsav
        integer ::                 N_XADDROW  =0
        integer ::                 N_XTPHROW  =0
        integer ::                 N_XTPFROW  =0
#endif
#if defined xprhs
        integer ::                  N_XTPROW  =0
#endif
#if defined xprhsc
        integer ::                 N_XTPCROW  =0
        integer ::                 N_XTPMROW  =0
        integer ::                 N_XTPPROW  =0
        integer ::                 N_XTPVROW  =0
#endif
#if defined xtraconv
        integer ::                  N_BCDROW  =0
        integer ::                  N_BCSROW  =0
        integer ::                 N_CAPEROW  =0
        integer ::                 N_CDCBROW  =0
        integer ::                 N_CINHROW  =0
        integer ::                 N_CSCBROW  =0
        integer ::                  N_DMCROW  =0
        integer ::                 N_DMCDROW  =0
        integer ::                 N_DMCUROW  =0
        integer ::                  N_SMCROW  =0
        integer ::                  N_TCDROW  =0
        integer ::                  N_TCSROW  =0
#endif
#if defined xtrachem
!      REAL NOXDROW
!C
        integer ::                  N_DD4ROW  =0
        integer ::                 N_DOX4ROW  =0
        integer ::                 N_DOXDROW  =0
        integer ::                  N_ESDROW  =0
        integer ::                 N_ESFSROW  =0
        integer ::                 N_EAISROW  =0
        integer ::                 N_ESTSROW  =0
        integer ::                 N_EFISROW  =0
        integer ::                 N_ESFBROW  =0
        integer ::                 N_EAIBROW  =0
        integer ::                 N_ESTBROW  =0
        integer ::                 N_EFIBROW  =0
        integer ::                 N_ESFOROW  =0
        integer ::                 N_EAIOROW  =0
        integer ::                 N_ESTOROW  =0
        integer ::                 N_EFIOROW  =0
        integer ::                 N_EDSLROW  =0
        integer ::                 N_EDSOROW  =0
        integer ::                 N_ESVCROW  =0
        integer ::                 N_ESVEROW  =0
        integer ::                 N_NOXDROW  =0
        integer ::                 N_WDD4ROW  =0
        integer ::                 N_WDL4ROW  =0
        integer ::                 N_WDS4ROW  =0
#ifndef pla
        integer ::                  N_DDDROW  =0
        integer ::                  N_DDBROW  =0
        integer ::                  N_DDOROW  =0
        integer ::                  N_DDSROW  =0
        integer ::                 N_WDLDROW  =0
        integer ::                 N_WDLBROW  =0
        integer ::                 N_WDLOROW  =0
        integer ::                 N_WDLSROW  =0
        integer ::                 N_WDDDROW  =0
        integer ::                 N_WDDBROW  =0
        integer ::                 N_WDDOROW  =0
        integer ::                 N_WDDSROW  =0
        integer ::                 N_WDSDROW  =0
        integer ::                 N_WDSBROW  =0
        integer ::                 N_WDSOROW  =0
        integer ::                 N_WDSSROW  =0
        integer ::                  N_DD6ROW  =0
        integer ::                  N_PHDROW  =0
        integer ::                  N_PHLROW  =0
        integer ::                  N_PHSROW  =0
        integer ::                 N_SDHPROW  =0
        integer ::                 N_SDO3ROW  =0
        integer ::                 N_SLHPROW  =0
        integer ::                 N_SLO3ROW  =0
        integer ::                 N_SSHPROW  =0
        integer ::                 N_SSO3ROW  =0
        integer ::                 N_WDD6ROW  =0
        integer ::                 N_WDL6ROW  =0
        integer ::                 N_WDS6ROW  =0
#endif
#endif
#if (defined(pla) && defined(pam))
        integer ::                 N_SSLDROW  =0
        integer ::                 N_RESSROW  =0
        integer ::                 N_VESSROW  =0
        integer ::                 N_DSLDROW  =0
        integer ::                 N_REDSROW  =0
        integer ::                 N_VEDSROW  =0
        integer ::                 N_BCLDROW  =0
        integer ::                 N_REBCROW  =0
        integer ::                 N_VEBCROW  =0
        integer ::                 N_OCLDROW  =0
        integer ::                 N_REOCROW  =0
        integer ::                 N_VEOCROW  =0
        integer ::                 N_AMLDROW  =0
        integer ::                 N_REAMROW  =0
        integer ::                 N_VEAMROW  =0
        integer ::                  N_FR1ROW  =0
        integer ::                  N_FR2ROW  =0
        integer ::                 N_ZCDNROW  =0
        integer ::                 N_BCICROW  =0
        integer ::                 N_OEDNROW  =0
        integer ::                 N_OERCROW  =0
        integer ::                 N_OIDNROW  =0
        integer ::                 N_OIRCROW  =0
        integer ::                 N_SVVBROW  =0
        integer ::                 N_PSVVROW  =0
        integer ::                 N_SVMBROW  =0
        integer ::                 N_SVCBROW  =0
        integer ::                 N_PNVBROW  =0
        integer ::                 N_PNMBROW  =0
        integer ::                 N_PNCBROW  =0
        integer ::                 N_PSVBROW  =0
        integer ::                 N_PSMBROW  =0
        integer ::                 N_PSCBROW  =0
        integer ::                 N_QNVBROW  =0
        integer ::                 N_QNMBROW  =0
        integer ::                 N_QNCBROW  =0
        integer ::                 N_QSVBROW  =0
        integer ::                 N_QSMBROW  =0
        integer ::                 N_QSCBROW  =0
        integer ::                 N_QGVBROW  =0
        integer ::                 N_QGMBROW  =0
        integer ::                 N_QGCBROW  =0
        integer ::                 N_QDVBROW  =0
        integer ::                 N_QDMBROW  =0
        integer ::                 N_QDCBROW  =0
        integer ::                 N_ONVBROW  =0
        integer ::                 N_ONMBROW  =0
        integer ::                 N_ONCBROW  =0
        integer ::                 N_OSVBROW  =0
        integer ::                 N_OSMBROW  =0
        integer ::                 N_OSCBROW  =0
        integer ::                 N_OGVBROW  =0
        integer ::                 N_OGMBROW  =0
        integer ::                 N_OGCBROW  =0
        integer ::                 N_DEVBROW  =0
        integer ::                 N_PDEVROW  =0
        integer ::                 N_DEMBROW  =0
        integer ::                 N_DECBROW  =0
        integer ::                 N_DIVBROW  =0
        integer ::                 N_PDIVROW  =0
        integer ::                 N_DIMBROW  =0
        integer ::                 N_DICBROW  =0
        integer ::                 N_REVBROW  =0
        integer ::                 N_PREVROW  =0
        integer ::                 N_REMBROW  =0
        integer ::                 N_RECBROW  =0
        integer ::                 N_RIVBROW  =0
        integer ::                 N_PRIVROW  =0
        integer ::                 N_RIMBROW  =0
        integer ::                 N_RICBROW  =0
        integer ::                 N_SULIROW  =0
        integer ::                 N_RSUIROW  =0
        integer ::                 N_VSUIROW  =0
        integer ::                 N_F1SUROW  =0
        integer ::                 N_F2SUROW  =0
        integer ::                 N_BCLIROW  =0
        integer ::                 N_RBCIROW  =0
        integer ::                 N_VBCIROW  =0
        integer ::                 N_F1BCROW  =0
        integer ::                 N_F2BCROW  =0
        integer ::                 N_OCLIROW  =0
        integer ::                 N_ROCIROW  =0
        integer ::                 N_VOCIROW  =0
        integer ::                 N_F1OCROW  =0
        integer ::                 N_F2OCROW  =0
#if defined (xtrapla1)
        integer ::                 N_SNCNROW  =0
        integer ::                 N_SSUNROW  =0
        integer ::                 N_SCNDROW  =0
        integer ::                 N_SGSPROW  =0
        integer ::                  N_CCNROW  =0
        integer ::                 N_CC02ROW  =0
        integer ::                 N_CC04ROW  =0
        integer ::                 N_CC08ROW  =0
        integer ::                 N_CC16ROW  =0
        integer ::                 N_CCNEROW  =0
        integer ::                 N_ACASROW  =0
        integer ::                 N_ACOAROW  =0
        integer ::                 N_ACBCROW  =0
        integer ::                 N_ACSSROW  =0
        integer ::                 N_ACMDROW  =0
        integer ::                   N_NTROW  =0
        integer ::                  N_N20ROW  =0
        integer ::                  N_N50ROW  =0
        integer ::                 N_N100ROW  =0
        integer ::                 N_N200ROW  =0
        integer ::                   N_WTROW  =0
        integer ::                  N_W20ROW  =0
        integer ::                  N_W50ROW  =0
        integer ::                 N_W100ROW  =0
        integer ::                 N_W200ROW  =0
        integer ::                 N_RCRIROW  =0
        integer ::                 N_SUPSROW  =0
        integer ::                 N_HENRROW  =0
        integer ::                 N_O3FRROW  =0
        integer ::               N_H2O2FRROW  =0
        integer ::                 N_WPARROW  =0
        integer ::                 N_PM25ROW  =0
        integer ::                 N_PM10ROW  =0
        integer ::                 N_DM25ROW  =0
        integer ::                 N_DM10ROW  =0
        integer ::                 N_VNCNROW  =0
        integer ::                 N_VASNROW  =0
        integer ::                 N_VSCDROW  =0
        integer ::                 N_VGSPROW  =0
        integer ::                 N_VOAEROW  =0
        integer ::                 N_VBCEROW  =0
        integer ::                 N_VASEROW  =0
        integer ::                 N_VMDEROW  =0
        integer ::                 N_VSSEROW  =0
        integer ::                 N_VOAWROW  =0
        integer ::                 N_VBCWROW  =0
        integer ::                 N_VASWROW  =0
        integer ::                 N_VMDWROW  =0
        integer ::                 N_VSSWROW  =0
        integer ::                 N_VOADROW  =0
        integer ::                 N_VBCDROW  =0
        integer ::                 N_VASDROW  =0
        integer ::                 N_VMDDROW  =0
        integer ::                 N_VSSDROW  =0
        integer ::                 N_VOAGROW  =0
        integer ::                 N_VBCGROW  =0
        integer ::                 N_VASGROW  =0
        integer ::                 N_VMDGROW  =0
        integer ::                 N_VSSGROW  =0
        integer ::                 N_VOACROW  =0
        integer ::                 N_VBCCROW  =0
        integer ::                 N_VASCROW  =0
        integer ::                 N_VMDCROW  =0
        integer ::                 N_VSSCROW  =0
        integer ::                 N_VASIROW  =0
        integer ::                 N_VAS1ROW  =0
        integer ::                 N_VAS2ROW  =0
        integer ::                 N_VAS3ROW  =0
        integer ::                 N_VCCNROW  =0
        integer ::                 N_VCNEROW  =0
#endif
#if defined (xtrapla2)
        integer ::                 N_CORNROW  =0
        integer ::                 N_CORMROW  =0
        integer ::                 N_RSN1ROW  =0
        integer ::                 N_RSM1ROW  =0
        integer ::                 N_RSN2ROW  =0
        integer ::                 N_RSM2ROW  =0
        integer ::                 N_RSN3ROW  =0
        integer ::                 N_RSM3ROW  =0
        integer ::                 N_SDNUROW  =0
        integer ::                 N_SDMAROW  =0
        integer ::                 N_SDACROW  =0
        integer ::                 N_SDCOROW  =0
        integer ::                 N_SSSNROW  =0
        integer ::                 N_SMDNROW  =0
        integer ::                 N_SIANROW  =0
        integer ::                 N_SSSMROW  =0
        integer ::                 N_SMDMROW  =0
        integer ::                 N_SEWMROW  =0
        integer ::                 N_SSUMROW  =0
        integer ::                 N_SOCMROW  =0
        integer ::                 N_SBCMROW  =0
        integer ::                 N_SIWMROW  =0
        integer ::                 N_SDVLROW  =0
        integer ::                 N_VRN1ROW  =0
        integer ::                 N_VRM1ROW  =0
        integer ::                 N_VRN2ROW  =0
        integer ::                 N_VRM2ROW  =0
        integer ::                 N_VRN3ROW  =0
        integer ::                 N_VRM3ROW  =0
        integer ::                 N_DEFAROW  =0
        integer ::                 N_DEFCROW  =0
        integer ::                 N_DMACROW  =0
        integer ::                 N_DMCOROW  =0
        integer ::                 N_DNACROW  =0
        integer ::                 N_DNCOROW  =0
        integer ::                 N_DEFXROW  =0
        integer ::                 N_DEFNROW  =0
        integer ::                 N_TNSSROW  =0
        integer ::                 N_TNMDROW  =0
        integer ::                 N_TNIAROW  =0
        integer ::                 N_TMSSROW  =0
        integer ::                 N_TMMDROW  =0
        integer ::                 N_TMOCROW  =0
        integer ::                 N_TMBCROW  =0
        integer ::                 N_TMSPROW  =0
        integer ::                 N_SNSSROW  =0
        integer ::                 N_SNMDROW  =0
        integer ::                 N_SNIAROW  =0
        integer ::                 N_SMSSROW  =0
        integer ::                 N_SMMDROW  =0
        integer ::                 N_SMOCROW  =0
        integer ::                 N_SMBCROW  =0
        integer ::                 N_SMSPROW  =0
        integer ::                 N_SIWHROW  =0
        integer ::                 N_SEWHROW  =0
#endif
#endif
#if defined xtrals
!      REAL MLTIROW,MLTSROW
        integer ::                  N_AGGROW  =0
        integer ::                  N_AUTROW  =0
        integer ::                  N_CNDROW  =0
        integer ::                  N_DEPROW  =0
        integer ::                  N_EVPROW  =0
        integer ::                  N_FRHROW  =0
        integer ::                  N_FRKROW  =0
        integer ::                  N_FRSROW  =0
        integer ::                 N_MLTIROW  =0
        integer ::                 N_MLTSROW  =0
        integer ::                 N_RACLROW  =0
        integer ::                 N_RAINROW  =0
        integer ::                 N_SACIROW  =0
        integer ::                 N_SACLROW  =0
        integer ::                 N_SNOWROW  =0
        integer ::                  N_SUBROW  =0
        integer ::                 N_SEDIROW  =0
        integer ::                 N_RLIQROW  =0
        integer ::                 N_RICEROW  =0
        integer ::                 N_RLNCROW  =0
        integer ::                 N_CLIQROW  =0
        integer ::                 N_CICEROW  =0
        integer ::                 N_RLIQROL  =0
        integer ::                 N_RICEROL  =0
        integer ::                 N_RLNCROL  =0
        integer ::                 N_CLIQROL  =0
        integer ::                 N_CICEROL  =0
!C
        integer ::                 N_VAGGROW  =0
        integer ::                 N_VAUTROW  =0
        integer ::                 N_VCNDROW  =0
        integer ::                 N_VDEPROW  =0
        integer ::                 N_VEVPROW  =0
        integer ::                 N_VFRHROW  =0
        integer ::                 N_VFRKROW  =0
        integer ::                 N_VFRSROW  =0
        integer ::                 N_VMLIROW  =0
        integer ::                 N_VMLSROW  =0
        integer ::                 N_VRCLROW  =0
        integer ::                 N_VSCIROW  =0
        integer ::                 N_VSCLROW  =0
        integer ::                 N_VSUBROW  =0
        integer ::                N_VSEDIROW  =0
        integer ::                N_RELIQROW  =0
        integer ::                N_REICEROW  =0
        integer ::               N_CLDLIQROW  =0
        integer ::               N_CLDICEROW  =0
        integer ::                N_CTLNCROW  =0
        integer ::                N_CLLNCROW  =0
        integer ::                N_RELIQROL  =0
        integer ::                N_REICEROL  =0
        integer ::               N_CLDLIQROL  =0
        integer ::               N_CLDICEROL  =0
        integer ::                N_CTLNCROL  =0
        integer ::                N_CLLNCROL  =0
!
#endif
#if defined (aodpth)
!C
        integer ::                 N_EXB1ROW  =0
        integer ::                 N_EXB2ROW  =0
        integer ::                 N_EXB3ROW  =0
        integer ::                 N_EXB4ROW  =0
        integer ::                 N_EXB5ROW  =0
        integer ::                 N_EXBTROW  =0
        integer ::                 N_ODB1ROW  =0
        integer ::                 N_ODB2ROW  =0
        integer ::                 N_ODB3ROW  =0
        integer ::                 N_ODB4ROW  =0
        integer ::                 N_ODB5ROW  =0
        integer ::                 N_ODBTROW  =0
        integer ::                 N_ODBVROW  =0
        integer ::                 N_OFB1ROW  =0
        integer ::                 N_OFB2ROW  =0
        integer ::                 N_OFB3ROW  =0
        integer ::                 N_OFB4ROW  =0
        integer ::                 N_OFB5ROW  =0
        integer ::                 N_OFBTROW  =0
        integer ::                 N_ABB1ROW  =0
        integer ::                 N_ABB2ROW  =0
        integer ::                 N_ABB3ROW  =0
        integer ::                 N_ABB4ROW  =0
        integer ::                 N_ABB5ROW  =0
        integer ::                 N_ABBTROW  =0
!C
        integer ::                 N_EXB1ROL  =0
        integer ::                 N_EXB2ROL  =0
        integer ::                 N_EXB3ROL  =0
        integer ::                 N_EXB4ROL  =0
        integer ::                 N_EXB5ROL  =0
        integer ::                 N_EXBTROL  =0
        integer ::                 N_ODB1ROL  =0
        integer ::                 N_ODB2ROL  =0
        integer ::                 N_ODB3ROL  =0
        integer ::                 N_ODB4ROL  =0
        integer ::                 N_ODB5ROL  =0
        integer ::                 N_ODBTROL  =0
        integer ::                 N_ODBVROL  =0
        integer ::                 N_OFB1ROL  =0
        integer ::                 N_OFB2ROL  =0
        integer ::                 N_OFB3ROL  =0
        integer ::                 N_OFB4ROL  =0
        integer ::                 N_OFB5ROL  =0
        integer ::                 N_OFBTROL  =0
        integer ::                 N_ABB1ROL  =0
        integer ::                 N_ABB2ROL  =0
        integer ::                 N_ABB3ROL  =0
        integer ::                 N_ABB4ROL  =0
        integer ::                 N_ABB5ROL  =0
        integer ::                 N_ABBTROL  =0
!C
        integer ::                 N_EXS1ROW  =0
        integer ::                 N_EXS2ROW  =0
        integer ::                 N_EXS3ROW  =0
        integer ::                 N_EXS4ROW  =0
        integer ::                 N_EXS5ROW  =0
        integer ::                 N_EXSTROW  =0
        integer ::                 N_ODS1ROW  =0
        integer ::                 N_ODS2ROW  =0
        integer ::                 N_ODS3ROW  =0
        integer ::                 N_ODS4ROW  =0
        integer ::                 N_ODS5ROW  =0
        integer ::                 N_ODSTROW  =0
        integer ::                 N_ODSVROW  =0
        integer ::                 N_OFS1ROW  =0
        integer ::                 N_OFS2ROW  =0
        integer ::                 N_OFS3ROW  =0
        integer ::                 N_OFS4ROW  =0
        integer ::                 N_OFS5ROW  =0
        integer ::                 N_OFSTROW  =0
        integer ::                 N_ABS1ROW  =0
        integer ::                 N_ABS2ROW  =0
        integer ::                 N_ABS3ROW  =0
        integer ::                 N_ABS4ROW  =0
        integer ::                 N_ABS5ROW  =0
        integer ::                 N_ABSTROW  =0
!C
        integer ::                 N_EXS1ROL  =0
        integer ::                 N_EXS2ROL  =0
        integer ::                 N_EXS3ROL  =0
        integer ::                 N_EXS4ROL  =0
        integer ::                 N_EXS5ROL  =0
        integer ::                 N_EXSTROL  =0
        integer ::                 N_ODS1ROL  =0
        integer ::                 N_ODS2ROL  =0
        integer ::                 N_ODS3ROL  =0
        integer ::                 N_ODS4ROL  =0
        integer ::                 N_ODS5ROL  =0
        integer ::                 N_ODSTROL  =0
        integer ::                 N_ODSVROL  =0
        integer ::                 N_OFS1ROL  =0
        integer ::                 N_OFS2ROL  =0
        integer ::                 N_OFS3ROL  =0
        integer ::                 N_OFS4ROL  =0
        integer ::                 N_OFS5ROL  =0
        integer ::                 N_OFSTROL  =0
        integer ::                 N_ABS1ROL  =0
        integer ::                 N_ABS2ROL  =0
        integer ::                 N_ABS3ROL  =0
        integer ::                 N_ABS4ROL  =0
        integer ::                 N_ABS5ROL  =0
        integer ::                 N_ABSTROL  =0
!C
#endif
#if defined use_cosp
!! COSP INPUT
        integer ::                 N_RMIXROW  =0
        integer ::                 N_SMIXROW  =0
        integer ::                 N_RREFROW  =0
        integer ::                 N_SREFROW  =0
#endif
#if defined (xtradust)
        integer ::                 N_DUWDROW  =0
        integer ::                 N_DUSTROW  =0
        integer ::                 N_DUTHROW  =0
        integer ::                 N_USMKROW  =0
        integer ::                 N_FALLROW  =0
        integer ::                 N_FA10ROW  =0
        integer ::                  N_FA2ROW  =0
        integer ::                  N_FA1ROW  =0
        integer ::                 N_GUSTROW  =0
        integer ::                 N_ZSPDROW  =0
        integer ::                 N_VGFRROW  =0
        integer ::                 N_SMFRROW  =0
#endif
#if defined x01
        integer ::                  N_X01ROW  =0
#endif
#if defined x02
        integer ::                  N_X02ROW  =0
#endif
#if defined x03
        integer ::                  N_X03ROW  =0
#endif
#if defined x04
        integer ::                  N_X04ROW  =0
#endif
#if defined x05
        integer ::                  N_X05ROW  =0
#endif
#if defined x06
        integer ::                  N_X06ROW  =0
#endif
#if defined x07
        integer ::                  N_X07ROW  =0
#endif
#if defined x08
        integer ::                  N_X08ROW  =0
#endif
#if defined x09
        integer ::                  N_X09ROW  =0
#endif

      integer :: seed1    =0
      integer :: seed2    =0
      integer :: seed3    =0
      integer :: seed4    =0
      integer :: seedt    =0
!
      integer :: allwen       =0
      integer :: alswen       =0

      integer :: hno3en       =0
      integer :: h2o2en       =0
      integer :: nh3en        =0
      integer :: nh4en        =0
      integer :: no3en        =0
      integer :: ohen         =0
      integer :: o3en         =0

      integer :: gz_plus      =0
      integer :: gz_moins     =0
      integer :: sigm         =0
      integer :: sigt         =0
      integer :: tmoins       =0
      integer :: tphytd       =0
      integer :: tplus        =0
      integer :: umoins       =0
      integer :: uphytd       =0
      integer :: uplus        =0
      integer :: vmoins       =0
      integer :: vphytd       =0
      integer :: vplus        =0
      integer :: wplus        =0
      integer :: dlat         =0
      integer :: dlon         =0
      integer :: dxdy         =0
      integer :: tdmask       =0
      integer :: humoins      =0
      integer :: huphytd      =0
      integer :: huplus       =0
      integer :: p0_moins     =0
      integer :: me_moins     =0

      integer :: ssamoins      =0
      integer :: ssaphytd      =0
      integer :: ssaplus       =0

      integer :: sscmoins      =0
      integer :: sscphytd      =0
      integer :: sscplus       =0

      integer :: duamoins      =0
      integer :: duaphytd      =0
      integer :: duaplus       =0

      integer :: ducmoins      =0
      integer :: ducphytd      =0
      integer :: ducplus       =0

      integer :: dmsmoins      =0
      integer :: dmsphytd      =0
      integer :: dmsplus       =0

      integer :: so2moins      =0
      integer :: so2phytd      =0
      integer :: so2plus       =0

      integer :: so4moins      =0
      integer :: so4phytd      =0
      integer :: so4plus       =0

      integer :: bcomoins      =0
      integer :: bcophytd      =0
      integer :: bcoplus       =0

      integer :: bcymoins      =0
      integer :: bcyphytd      =0
      integer :: bcyplus       =0

      integer :: ocomoins      =0
      integer :: ocophytd      =0
      integer :: ocoplus       =0

      integer :: ocymoins      =0
      integer :: ocyphytd      =0
      integer :: ocyplus       =0

      integer :: trnmoins      =0
      integer :: trnphytd      =0
      integer :: trnplus       =0

      integer :: tpbmoins      =0
      integer :: tpbphytd      =0
      integer :: tpbplus       =0

#if defined (carbon)
      integer :: co2moins      =0
      integer :: co2phytd      =0
      integer :: co2plus       =0
#endif

      integer :: lwc           =0
      integer :: iwc           =0
      integer :: hpo           =0
      integer :: h2o           =0

end module phybus
!!$OMP THREADPRIVATE (/ROW/)
!!> \file
!!> This is an example of adding text at the end of the routine.
!!! Your detailed description of the routine can be put here, including scientific
!!! numerics, and another other important information.
!!! Doxygen should be able to translate LaTeX and it is possible to include
!!! references using "\cite", for example, \cite vonSalzen2013.
!!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!!! or in the equation environment \n
!!! (NOTE that HTML will not number the equation but it will in LaTeX),
!!! \f{equation}{
!!!  F_1=ma_1
!!! \f}
