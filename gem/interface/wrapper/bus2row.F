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
      subroutine bus2rowi (f,v,d,ni,nk)
        use debaexe
        use phybus
        use psizes_19
!        use comrow12

      implicit none
!
      integer ni !<Variable description\f$[units]\f$
      integer nk !<Variable description\f$[units]\f$
      integer n !<Variable description\f$[units]\f$
      real f(*) !<Variable description\f$[units]\f$
      real v(*) !<Variable description\f$[units]\f$
      real d(*) !<Variable description\f$[units]\f$

#include "comrow12.cdk"

                     P_ALMCROW  = loc(f(              N_ALMCROW))
                     P_ALMXROW  = loc(f(              N_ALMXROW))
                      P_CICROW  = loc(f(               N_CICROW))
                     P_CLCVROW  = loc(f(              N_CLCVROW))
                      P_CLDROW  = loc(f(               N_CLDROW))
                      P_CLWROW  = loc(f(               N_CLWROW))
                     P_CSALROL  = loc(f(              N_CSALROL))
                     P_CSALROT  = loc(f(              N_CSALROT))
                     P_CVARROW  = loc(f(              N_CVARROW))
                     P_CVMCROW  = loc(f(              N_CVMCROW))
                     P_CVSGROW  = loc(f(              N_CVSGROW))
                     P_H2O2ROL  = loc(f(              N_H2O2ROL))
                     P_H2O2ROW  = loc(f(              N_H2O2ROW))
                     P_HNO3ROL  = loc(f(              N_HNO3ROL))
                     P_HNO3ROW  = loc(f(              N_HNO3ROW))
                      P_HRLROW  = loc(f(               N_HRLROW))
                      P_HRSROW  = loc(f(               N_HRSROW))
                     P_HRLCROW  = loc(f(              N_HRLCROW))
                     P_HRSCROW  = loc(f(              N_HRSCROW))
                      P_NH3ROL  = loc(f(               N_NH3ROL))
                      P_NH3ROW  = loc(f(               N_NH3ROW))
                      P_NH4ROL  = loc(f(               N_NH4ROL))
                      P_NH4ROW  = loc(f(               N_NH4ROW))
                      P_NO3ROL  = loc(f(               N_NO3ROL))
                      P_NO3ROW  = loc(f(               N_NO3ROW))
                       P_O3ROL  = loc(f(                N_O3ROL))
                       P_O3ROW  = loc(f(                N_O3ROW))
                      P_O3CROL  = loc(f(               N_O3CROL))
                      P_O3CROW  = loc(f(               N_O3CROW))
                       P_OHROL  = loc(f(                N_OHROL))
                       P_OHROW  = loc(f(                N_OHROW))
                     P_OMETROW  = loc(f(              N_OMETROW))
                       P_OZROL  = loc(f(                N_OZROL))
                       P_OZROW  = loc(f(                N_OZROW))
                     P_QWF0ROL  = loc(f(              N_QWF0ROL))
                     P_QWFMROL  = loc(f(              N_QWFMROL))
                       P_RHROW  = loc(f(                N_RHROW))
                     P_SALBROL  = loc(f(              N_SALBROL))
                     P_SALBROT  = loc(f(              N_SALBROT))
                     P_SCDNROW  = loc(f(              N_SCDNROW))
                     P_SCLFROW  = loc(f(              N_SCLFROW))
                     P_SLWCROW  = loc(f(              N_SLWCROW))
                     P_SO4CROL  = loc(f(              N_SO4CROL))
                     P_SO4CROW  = loc(f(              N_SO4CROW))
                     P_TACNROW  = loc(f(              N_TACNROW))
                     P_TBNDROL  = loc(f(              N_TBNDROL))
                     P_TBNDROW  = loc(f(              N_TBNDROW))
                     P_EA55ROL  = loc(f(              N_EA55ROL))
                     P_EA55ROW  = loc(f(              N_EA55ROW))
                     P_WRKAROL  = loc(f(              N_WRKAROL))
                     P_WRKBROL  = loc(f(              N_WRKBROL))
                     P_ZDETROW  = loc(f(              N_ZDETROW))
                     P_SFRCROL  = loc(f(              N_SFRCROL))
                     P_ALTIROW  = loc(f(              N_ALTIROW))
!C
!C     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
!C     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
!C
                     P_FTOXROW  = loc(f(              N_FTOXROW))
                     P_FTOYROW  = loc(f(              N_FTOYROW))
                     P_TDOXROW  = loc(f(              N_TDOXROW))
                     P_TDOYROW  = loc(f(              N_TDOYROW))
!C
!C     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
!C     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
!C     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
!C
                     P_PHIEROW  = loc(f(              N_PHIEROW))
!C
                     P_ALPHROW  = loc(f(              N_ALPHROW))
                     P_BEGIROL  = loc(f(              N_BEGIROL))
                     P_BEGKROL  = loc(f(              N_BEGKROL))
                     P_BEGLROL  = loc(f(              N_BEGLROL))
                     P_BEGOROL  = loc(f(              N_BEGOROL))
                      P_BEGROL  = loc(f(               N_BEGROL))
                     P_BWGIROL  = loc(f(              N_BWGIROL))
                     P_BWGKROL  = loc(f(              N_BWGKROL))
                     P_BWGLROL  = loc(f(              N_BWGLROL))
                     P_BWGOROL  = loc(f(              N_BWGOROL))
                      P_BWGROL  = loc(f(               N_BWGROL))
                     P_CBMFROL  = loc(f(              N_CBMFROL))
                     P_CHFXROW  = loc(f(              N_CHFXROW))
                     P_CICTROW  = loc(f(              N_CICTROW))
                      P_CLBROL  = loc(f(               N_CLBROL))
                      P_CLBROT  = loc(f(               N_CLBROT))
                     P_CLDTROW  = loc(f(              N_CLDTROW))
                     P_CLDOROL  = loc(f(              N_CLDOROL))
                     P_CLDOROW  = loc(f(              N_CLDOROW))
                     P_CLDAROL  = loc(f(              N_CLDAROL))
                     P_CLDAROW  = loc(f(              N_CLDAROW))
                     P_CLWTROW  = loc(f(              N_CLWTROW))
                     P_CQFXROW  = loc(f(              N_CQFXROW))
                      P_CSBROL  = loc(f(               N_CSBROL))
                      P_CSBROT  = loc(f(               N_CSBROT))
                      P_CSDROL  = loc(f(               N_CSDROL))
                      P_CSDROT  = loc(f(               N_CSDROT))
                      P_CSFROL  = loc(f(               N_CSFROL))
                      P_CSFROT  = loc(f(               N_CSFROT))
                      P_CSZROL  = loc(f(               N_CSZROL))
                     P_DELTROW  = loc(f(              N_DELTROW))
                     P_DMSOROL  = loc(f(              N_DMSOROL))
                     P_DMSOROW  = loc(f(              N_DMSOROW))
                     P_EDMSROL  = loc(f(              N_EDMSROL))
                     P_EDMSROW  = loc(f(              N_EDMSROW))
                     P_EMISROW  = loc(f(              N_EMISROW))
                     P_EMISROT  = loc(f(              N_EMISROT))
                      P_ENVROW  = loc(f(               N_ENVROW))
                     P_FDLCROW  = loc(f(              N_FDLCROW))
                     P_FDLCROT  = loc(f(              N_FDLCROT))
                      P_FDLROT  = loc(f(               N_FDLROT))
                      P_FDLROW  = loc(f(               N_FDLROW))
                     P_FLAMROL  = loc(f(              N_FLAMROL))
                     P_FLAMROW  = loc(f(              N_FLAMROW))
                     P_FLANROW  = loc(f(              N_FLANROW))
                     P_FLANROL  = loc(f(              N_FLANROL))
                     P_FLGCROW  = loc(f(              N_FLGCROW))
                      P_FLGROW  = loc(f(               N_FLGROW))
                      P_FLGROT  = loc(f(               N_FLGROT))
                     P_FLKRROW  = loc(f(              N_FLKRROW))
                     P_FLKUROW  = loc(f(              N_FLKUROW))
                     P_FLNDROW  = loc(f(              N_FLNDROW))
                     P_FSAMROL  = loc(f(              N_FSAMROL))
                     P_FSAMROW  = loc(f(              N_FSAMROW))
                     P_FSANROW  = loc(f(              N_FSANROW))
                     P_FSANROL  = loc(f(              N_FSANROL))
                     P_FSDCROW  = loc(f(              N_FSDCROW))
                      P_FSDROL  = loc(f(               N_FSDROL))
                      P_FSDROT  = loc(f(               N_FSDROT))
                      P_FSDROW  = loc(f(               N_FSDROW))
                      P_FSFROL  = loc(f(               N_FSFROL))
                      P_FSFROT  = loc(f(               N_FSFROT))
                     P_FSGCROW  = loc(f(              N_FSGCROW))
                     P_FSGIROL  = loc(f(              N_FSGIROL))
                     P_FSGOROL  = loc(f(              N_FSGOROL))
                      P_FSGROT  = loc(f(               N_FSGROT))
                      P_FSGROW  = loc(f(               N_FSGROW))
                      P_FSIROL  = loc(f(               N_FSIROL))
                      P_FSIROT  = loc(f(               N_FSIROT))
                     P_FSLOROL  = loc(f(              N_FSLOROL))
                     P_FSLOROW  = loc(f(              N_FSLOROW))
                      P_FSOROW  = loc(f(               N_FSOROW))
                      P_FSRROW  = loc(f(               N_FSRROW))
                     P_FSRCROW  = loc(f(              N_FSRCROW))
                     P_FSSCROW  = loc(f(              N_FSSCROW))
                      P_FSSROW  = loc(f(               N_FSSROW))
                      P_FSVROL  = loc(f(               N_FSVROL))
                      P_FSVROW  = loc(f(               N_FSVROW))
                      P_FSVROT  = loc(f(               N_FSVROT))
                     P_FSDBROL  = loc(f(              N_FSDBROL))
                     P_FSDBROT  = loc(f(              N_FSDBROT))
                     P_FSFBROL  = loc(f(              N_FSFBROL))
                     P_FSFBROT  = loc(f(              N_FSFBROT))
                     P_CSDBROL  = loc(f(              N_CSDBROL))
                     P_CSDBROT  = loc(f(              N_CSDBROT))
                     P_CSFBROL  = loc(f(              N_CSFBROL))
                     P_CSFBROT  = loc(f(              N_CSFBROT))
                     P_FSSBROL  = loc(f(              N_FSSBROL))
                     P_FSSBROT  = loc(f(              N_FSSBROT))
                    P_FSSCBROL  = loc(f(             N_FSSCBROL))
                    P_FSSCBROT  = loc(f(             N_FSSCBROT))
                      P_GAMROW  = loc(f(               N_GAMROW))
                     P_GICNROW  = loc(f(              N_GICNROW))
                      P_GTAROW  = loc(f(               N_GTAROW))
                       P_GTROW  = loc(f(                N_GTROW))
                       P_GTROT  = loc(f(                N_GTROT))
                       P_GTROX  = loc(f(                N_GTROX))
                      P_HFLROW  = loc(f(               N_HFLROW))
                      P_HFSROW  = loc(f(               N_HFSROW))
                     P_HSEAROL  = loc(f(              N_HSEAROL))
                     P_OFSGROL  = loc(f(              N_OFSGROL))
                      P_OLRROW  = loc(f(               N_OLRROW))
                     P_OLRCROW  = loc(f(              N_OLRCROW))
                      P_PARROL  = loc(f(               N_PARROL))
                      P_PARROT  = loc(f(               N_PARROT))
                     P_PBLHROW  = loc(f(              N_PBLHROW))
                     P_PBLTROW  = loc(f(              N_PBLTROW))
                     P_PCHFROW  = loc(f(              N_PCHFROW))
                     P_PCPCROW  = loc(f(              N_PCPCROW))
                      P_PCPROW  = loc(f(               N_PCPROW))
                     P_PCPSROW  = loc(f(              N_PCPSROW))
                     P_PHISROW  = loc(f(              N_PHISROW))
                     P_PLHFROW  = loc(f(              N_PLHFROW))
                     P_PMSLROL  = loc(f(              N_PMSLROL))
                      P_PSAROW  = loc(f(               N_PSAROW))
                     P_PSHFROW  = loc(f(              N_PSHFROW))
                      P_PSIROW  = loc(f(               N_PSIROW))
                     P_PWATROM  = loc(f(              N_PWATROM))
                     P_PWATROW  = loc(f(              N_PWATROW))
                      P_QFSROW  = loc(f(               N_QFSROW))
                     P_QFSLROL  = loc(f(              N_QFSLROL))
                     P_QFSOROL  = loc(f(              N_QFSOROL))
                      P_QFXROW  = loc(f(               N_QFXROW))
                     P_QTPFROM  = loc(f(              N_QTPFROM))
                     P_QTPHROM  = loc(f(              N_QTPHROM))
                     P_QTPTROM  = loc(f(              N_QTPTROM))
                    P_RAINSROL  = loc(f(             N_RAINSROL))
                     P_SICNROW  = loc(f(              N_SICNROW))
                      P_SICROW  = loc(f(               N_SICROW))
                     P_SIGXROW  = loc(f(              N_SIGXROW))
                     P_SLIMROL  = loc(f(              N_SLIMROL))
                     P_SLIMRLW  = loc(f(              N_SLIMRLW))
                     P_SLIMRSH  = loc(f(              N_SLIMRSH))
                     P_SLIMRLH  = loc(f(              N_SLIMRLH))
                      P_SNOROW  = loc(f(               N_SNOROW))
                      P_SNOROT  = loc(f(               N_SNOROT))
                    P_SNOWSROL  = loc(f(             N_SNOWSROL))
                       P_SQROW  = loc(f(                N_SQROW))
                      P_SRHROW  = loc(f(               N_SRHROW))
                     P_SRHNROW  = loc(f(              N_SRHNROW))
                     P_SRHXROW  = loc(f(              N_SRHXROW))
                     P_STMNROW  = loc(f(              N_STMNROW))
                     P_STMXROW  = loc(f(              N_STMXROW))
                       P_STROW  = loc(f(                N_STROW))
                       P_SUROW  = loc(f(                N_SUROW))
                       P_SVROW  = loc(f(                N_SVROW))
                      P_SWAROW  = loc(f(               N_SWAROW))
                      P_SWAROL  = loc(f(               N_SWAROL))
                      P_SWXROW  = loc(f(               N_SWXROW))
                     P_SWXUROW  = loc(f(              N_SWXUROW))
                     P_SWXVROW  = loc(f(              N_SWXVROW))
                      P_TCVROW  = loc(f(               N_TCVROW))
                      P_TFXROW  = loc(f(               N_TFXROW))
                      P_UFSROW  = loc(f(               N_UFSROW))
                      P_UFSROL  = loc(f(               N_UFSROL))
                     P_UFSIROL  = loc(f(              N_UFSIROL))
                     P_UFSOROL  = loc(f(              N_UFSOROL))
                      P_VFSROW  = loc(f(               N_VFSROW))
                      P_VFSROL  = loc(f(               N_VFSROL))
                     P_VFSIROL  = loc(f(              N_VFSIROL))
                     P_VFSOROL  = loc(f(              N_VFSOROL))
                      P_RKMROW  = loc(f(               N_RKMROW))
                      P_RKHROW  = loc(f(               N_RKHROW))
                      P_RKQROW  = loc(f(               N_RKQROW))
!
!C     INSTANTANEOUS VARIABLES FOR SAMPLING
!
                       P_SWROL  = loc(f(                N_SWROL))
                      P_SRHROL  = loc(f(               N_SRHROL))
                      P_PCPROL  = loc(f(               N_PCPROL))
                     P_PCPNROL  = loc(f(              N_PCPNROL))
                     P_PCPCROL  = loc(f(              N_PCPCROL))
                     P_QFSIROL  = loc(f(              N_QFSIROL))
                      P_QFNROL  = loc(f(               N_QFNROL))
                     P_QFVFROL  = loc(f(              N_QFVFROL))
                  P_UFSINSTROL  = loc(f(           N_UFSINSTROL))
                  P_VFSINSTROL  = loc(f(           N_VFSINSTROL))
                     P_HFLIROL  = loc(f(              N_HFLIROL))
                     P_HFSIROL  = loc(f(              N_HFSIROL))
                      P_FDLROL  = loc(f(               N_FDLROL))
                      P_FLGROL  = loc(f(               N_FLGROL))
                      P_FSSROL  = loc(f(               N_FSSROL))
                      P_FSGROL  = loc(f(               N_FSGROL))
                     P_FSSCROL  = loc(f(              N_FSSCROL))
                     P_FSGCROL  = loc(f(              N_FSGCROL))
                     P_FDLCROL  = loc(f(              N_FDLCROL))
                      P_FSOROL  = loc(f(               N_FSOROL))
                      P_FSRROL  = loc(f(               N_FSRROL))
                      P_OLRROL  = loc(f(               N_OLRROL))
                     P_OLRCROL  = loc(f(              N_OLRCROL))
                     P_FSRCROL  = loc(f(              N_FSRCROL))
                    P_PWATIROL  = loc(f(             N_PWATIROL))
                     P_CLDTROL  = loc(f(              N_CLDTROL))
                     P_CLWTROL  = loc(f(              N_CLWTROL))
                     P_CICTROL  = loc(f(              N_CICTROL))
                     P_BALTROL  = loc(f(              N_BALTROL))
                    P_PMSLIROL  = loc(f(             N_PMSLIROL))
                     P_CDCBROL  = loc(f(              N_CDCBROL))
                     P_CSCBROL  = loc(f(              N_CSCBROL))
                       P_GTROL  = loc(f(                N_GTROL))
!
                      P_TCDROL  = loc(f(               N_TCDROL))
                      P_BCDROL  = loc(f(               N_BCDROL))
                       P_PSROL  = loc(f(                N_PSROL))
!
                       P_STROL  = loc(f(                N_STROL))
                       P_SUROL  = loc(f(                N_SUROL))
                       P_SVROL  = loc(f(                N_SVROL))
!
!C INSTANTANEOUS 3D FIELDS
                      P_DMCROL  = loc(f(               N_DMCROL))
                       P_TAROL  = loc(f(                N_TAROL))
                       P_UAROL  = loc(f(                N_UAROL))
                       P_VAROL  = loc(f(                N_VAROL))
                       P_QAROL  = loc(f(                N_QAROL))
                       P_RHROL  = loc(f(                N_RHROL))
                       P_ZGROL  = loc(f(                N_ZGROL))
                      P_RKHROL  = loc(f(               N_RKHROL))
                      P_RKMROL  = loc(f(               N_RKMROL))
                      P_RKQROL  = loc(f(               N_RKQROL))
                     P_TTLCROL  = loc(f(              N_TTLCROL))
                     P_TTSCROL  = loc(f(              N_TTSCROL))
!
                      P_TTPROL  = loc(f(               N_TTPROL))
                     P_TTPPROL  = loc(f(              N_TTPPROL))
                     P_TTPVROL  = loc(f(              N_TTPVROL))
                     P_TTPLROL  = loc(f(              N_TTPLROL))
                     P_TTPSROL  = loc(f(              N_TTPSROL))
                     P_TTPCROL  = loc(f(              N_TTPCROL))
                     P_TTPMROL  = loc(f(              N_TTPMROL))
!
                     P_QTPCROL  = loc(f(              N_QTPCROL))
                     P_QTPMROL  = loc(f(              N_QTPMROL))
                     P_QTPPROL  = loc(f(              N_QTPPROL))
                     P_QTPVROL  = loc(f(              N_QTPVROL))
                      P_QTPROL  = loc(f(               N_QTPROL))
!
!C
!C     * 3-HOUR SAVE FIELDS.
!C
                   P_CLDT3HROW  = loc(f(            N_CLDT3HROW))
                    P_HFL3HROW  = loc(f(             N_HFL3HROW))
                    P_HFS3HROW  = loc(f(             N_HFS3HROW))
                    P_ROF3HROL  = loc(f(             N_ROF3HROL))
                    P_WGL3HROW  = loc(f(             N_WGL3HROW))
                    P_WGF3HROW  = loc(f(             N_WGF3HROW))
                    P_PCP3HROW  = loc(f(             N_PCP3HROW))
                   P_PCPC3HROW  = loc(f(            N_PCPC3HROW))
                   P_PCPL3HROW  = loc(f(            N_PCPL3HROW))
                   P_PCPS3HROW  = loc(f(            N_PCPS3HROW))
                   P_PCPN3HROW  = loc(f(            N_PCPN3HROW))
                    P_FDL3HROW  = loc(f(             N_FDL3HROW))
                   P_FDLC3HROW  = loc(f(            N_FDLC3HROW))
                    P_FLG3HROW  = loc(f(             N_FLG3HROW))
                    P_FSS3HROW  = loc(f(             N_FSS3HROW))
                   P_FSSC3HROW  = loc(f(            N_FSSC3HROW))
                    P_FSD3HROW  = loc(f(             N_FSD3HROW))
                    P_FSG3HROW  = loc(f(             N_FSG3HROW))
                   P_FSGC3HROW  = loc(f(            N_FSGC3HROW))
                     P_SQ3HROW  = loc(f(              N_SQ3HROW))
                     P_ST3HROW  = loc(f(              N_ST3HROW))
                     P_SU3HROW  = loc(f(              N_SU3HROW))
                     P_SV3HROW  = loc(f(              N_SV3HROW))
!
                    P_OLR3HROW  = loc(f(             N_OLR3HROW))
                    P_FSR3HROW  = loc(f(             N_FSR3HROW))
                   P_OLRC3HROW  = loc(f(            N_OLRC3HROW))
                   P_FSRC3HROW  = loc(f(            N_FSRC3HROW))
                    P_FSO3HROW  = loc(f(             N_FSO3HROW))
                   P_PWAT3HROW  = loc(f(            N_PWAT3HROW))
                   P_CLWT3HROW  = loc(f(            N_CLWT3HROW))
                   P_CICT3HROW  = loc(f(            N_CICT3HROW))
                   P_PMSL3HROW  = loc(f(            N_PMSL3HROW))
!
!C
!C     * OTHERS.
!C
                    P_ISEEDROW  = loc(f(             N_ISEEDROW))
!C
!C     * LAKES.
!C
                     P_BLAKROW  = loc(f(              N_BLAKROW))
                     P_HLAKROW  = loc(f(              N_HLAKROW))
                     P_LDMXROW  = loc(f(              N_LDMXROW))
                     P_LLAKROW  = loc(f(              N_LLAKROW))
                     P_LRIMROW  = loc(f(              N_LRIMROW))
                     P_LRINROW  = loc(f(              N_LRINROW))
                     P_LUIMROW  = loc(f(              N_LUIMROW))
                     P_LUINROW  = loc(f(              N_LUINROW))
                     P_LZICROW  = loc(f(              N_LZICROW))
#if defined (cslm)
                     P_DELUROW  = loc(f(              N_DELUROW))
                     P_DTMPROW  = loc(f(              N_DTMPROW))
                     P_EXPWROW  = loc(f(              N_EXPWROW))
                     P_GREDROW  = loc(f(              N_GREDROW))
                     P_NLKLROW  = loc(f(              N_NLKLROW))
                     P_RHOMROW  = loc(f(              N_RHOMROW))
                     P_T0LKROW  = loc(f(              N_T0LKROW))
                     P_TKELROW  = loc(f(              N_TKELROW))
                     P_TLAKROW  = loc(f(              N_TLAKROW))
!C
                     P_FLGLROW  = loc(f(              N_FLGLROW))
                      P_FNLROW  = loc(f(               N_FNLROW))
                     P_FSGLROW  = loc(f(              N_FSGLROW))
                     P_HFCLROW  = loc(f(              N_HFCLROW))
                     P_HFLLROW  = loc(f(              N_HFLLROW))
                     P_HFSLROW  = loc(f(              N_HFSLROW))
                     P_HMFLROW  = loc(f(              N_HMFLROW))
                      P_PILROW  = loc(f(               N_PILROW))
                      P_QFLROW  = loc(f(               N_QFLROW))
#endif
#if defined (flake)
                     P_LSHPROW  = loc(f(              N_LSHPROW))
                     P_LTAVROW  = loc(f(              N_LTAVROW))
                     P_LTICROW  = loc(f(              N_LTICROW))
                     P_LTMXROW  = loc(f(              N_LTMXROW))
                     P_LTSNROW  = loc(f(              N_LTSNROW))
                     P_LTWBROW  = loc(f(              N_LTWBROW))
                     P_LZSNROW  = loc(f(              N_LZSNROW))
#endif
!C
!C     * EMISSIONS.
!C
                     P_EOSTROW  = loc(f(              N_EOSTROW))
                     P_EOSTROL  = loc(f(              N_EOSTROL))
!C
                     P_ESCVROW  = loc(f(              N_ESCVROW))
                     P_EHCVROW  = loc(f(              N_EHCVROW))
                     P_ESEVROW  = loc(f(              N_ESEVROW))
                     P_EHEVROW  = loc(f(              N_EHEVROW))
!C
#if defined transient_aerosol_emissions
                     P_FBBCROW  = loc(f(              N_FBBCROW))
                     P_FBBCROL  = loc(f(              N_FBBCROL))
                     P_FAIRROW  = loc(f(              N_FAIRROW))
                     P_FAIRROL  = loc(f(              N_FAIRROL))
#if defined emists
                     P_SAIRROW  = loc(f(              N_SAIRROW))
                     P_SSFCROW  = loc(f(              N_SSFCROW))
                     P_SBIOROW  = loc(f(              N_SBIOROW))
                     P_SSHIROW  = loc(f(              N_SSHIROW))
                     P_SSTKROW  = loc(f(              N_SSTKROW))
                     P_SFIRROW  = loc(f(              N_SFIRROW))
                     P_SAIRROL  = loc(f(              N_SAIRROL))
                     P_SSFCROL  = loc(f(              N_SSFCROL))
                     P_SBIOROL  = loc(f(              N_SBIOROL))
                     P_SSHIROL  = loc(f(              N_SSHIROL))
                     P_SSTKROL  = loc(f(              N_SSTKROL))
                     P_SFIRROL  = loc(f(              N_SFIRROL))
                     P_OAIRROW  = loc(f(              N_OAIRROW))
                     P_OSFCROW  = loc(f(              N_OSFCROW))
                     P_OBIOROW  = loc(f(              N_OBIOROW))
                     P_OSHIROW  = loc(f(              N_OSHIROW))
                     P_OSTKROW  = loc(f(              N_OSTKROW))
                     P_OFIRROW  = loc(f(              N_OFIRROW))
                     P_OAIRROL  = loc(f(              N_OAIRROL))
                     P_OSFCROL  = loc(f(              N_OSFCROL))
                     P_OBIOROL  = loc(f(              N_OBIOROL))
                     P_OSHIROL  = loc(f(              N_OSHIROL))
                     P_OSTKROL  = loc(f(              N_OSTKROL))
                     P_OFIRROL  = loc(f(              N_OFIRROL))
                     P_BAIRROW  = loc(f(              N_BAIRROW))
                     P_BSFCROW  = loc(f(              N_BSFCROW))
                     P_BBIOROW  = loc(f(              N_BBIOROW))
                     P_BSHIROW  = loc(f(              N_BSHIROW))
                     P_BSTKROW  = loc(f(              N_BSTKROW))
                     P_BFIRROW  = loc(f(              N_BFIRROW))
                     P_BAIRROL  = loc(f(              N_BAIRROL))
                     P_BSFCROL  = loc(f(              N_BSFCROL))
                     P_BBIOROL  = loc(f(              N_BBIOROL))
                     P_BSHIROL  = loc(f(              N_BSHIROL))
                     P_BSTKROL  = loc(f(              N_BSTKROL))
                     P_BFIRROL  = loc(f(              N_BFIRROL))
#endif
#endif
#if (defined(pla) && defined(pfrc))
                    P_AMLDFROW  = loc(f(             N_AMLDFROW))
                    P_AMLDFROL  = loc(f(             N_AMLDFROL))
                    P_REAMFROW  = loc(f(             N_REAMFROW))
                    P_REAMFROL  = loc(f(             N_REAMFROL))
                    P_VEAMFROW  = loc(f(             N_VEAMFROW))
                    P_VEAMFROL  = loc(f(             N_VEAMFROL))
                     P_FR1FROW  = loc(f(              N_FR1FROW))
                     P_FR1FROL  = loc(f(              N_FR1FROL))
                     P_FR2FROW  = loc(f(              N_FR2FROW))
                     P_FR2FROL  = loc(f(              N_FR2FROL))
                    P_SSLDFROW  = loc(f(             N_SSLDFROW))
                    P_SSLDFROL  = loc(f(             N_SSLDFROL))
                    P_RESSFROW  = loc(f(             N_RESSFROW))
                    P_RESSFROL  = loc(f(             N_RESSFROL))
                    P_VESSFROW  = loc(f(             N_VESSFROW))
                    P_VESSFROL  = loc(f(             N_VESSFROL))
                    P_DSLDFROW  = loc(f(             N_DSLDFROW))
                    P_DSLDFROL  = loc(f(             N_DSLDFROL))
                    P_REDSFROW  = loc(f(             N_REDSFROW))
                    P_REDSFROL  = loc(f(             N_REDSFROL))
                    P_VEDSFROW  = loc(f(             N_VEDSFROW))
                    P_VEDSFROL  = loc(f(             N_VEDSFROL))
                    P_BCLDFROW  = loc(f(             N_BCLDFROW))
                    P_BCLDFROL  = loc(f(             N_BCLDFROL))
                    P_REBCFROW  = loc(f(             N_REBCFROW))
                    P_REBCFROL  = loc(f(             N_REBCFROL))
                    P_VEBCFROW  = loc(f(             N_VEBCFROW))
                    P_VEBCFROL  = loc(f(             N_VEBCFROL))
                    P_OCLDFROW  = loc(f(             N_OCLDFROW))
                    P_OCLDFROL  = loc(f(             N_OCLDFROL))
                    P_REOCFROW  = loc(f(             N_REOCFROW))
                    P_REOCFROL  = loc(f(             N_REOCFROL))
                    P_VEOCFROW  = loc(f(             N_VEOCFROW))
                    P_VEOCFROL  = loc(f(             N_VEOCFROL))
                    P_ZCDNFROW  = loc(f(             N_ZCDNFROW))
                    P_ZCDNFROL  = loc(f(             N_ZCDNFROL))
                    P_BCICFROW  = loc(f(             N_BCICFROW))
                    P_BCICFROL  = loc(f(             N_BCICFROL))
                    P_BCDPFROW  = loc(f(             N_BCDPFROW))
                    P_BCDPFROL  = loc(f(             N_BCDPFROL))
#endif
!C
!C     * GENERAL TRACER ARRAYS.
!C
                      P_XFSROW  = loc(f(               N_XFSROW))
                     P_XSFXROL  = loc(f(              N_XSFXROL))
                     P_XSFXROW  = loc(f(              N_XSFXROW))
                     P_XSRFROL  = loc(f(              N_XSRFROL))
                     P_XSRFROW  = loc(f(              N_XSRFROW))
                     P_XTPFROM  = loc(f(              N_XTPFROM))
                     P_XTPHROM  = loc(f(              N_XTPHROM))
                     P_XTPTROM  = loc(f(              N_XTPTROM))
                     P_XTVIROS  = loc(f(              N_XTVIROS))
                     P_XTVIROW  = loc(f(              N_XTVIROW))
                     P_XTVIROM  = loc(f(              N_XTVIROM))
                     P_XWF0ROL  = loc(f(              N_XWF0ROL))
                     P_XWFMROL  = loc(f(              N_XWFMROL))
!C
!C     * LAND SURFACE SCHEME ARRAYS.
!C
                     P_ALICROT  = loc(f(              N_ALICROT))
                     P_ALVCROT  = loc(f(              N_ALVCROT))
                     P_CLAYROT  = loc(f(              N_CLAYROT))
                     P_CMASROT  = loc(f(              N_CMASROT))
                      P_DZGROW  = loc(f(               N_DZGROW))
                     P_FCANROT  = loc(f(              N_FCANROT))
                     P_GFLXROW  = loc(f(              N_GFLXROW))
                     P_HFCGROW  = loc(f(              N_HFCGROW))
                     P_HMFGROW  = loc(f(              N_HMFGROW))
                     P_LAMNROT  = loc(f(              N_LAMNROT))
                     P_LAMXROT  = loc(f(              N_LAMXROT))
                     P_LNZ0ROT  = loc(f(              N_LNZ0ROT))
                     P_ORGMROT  = loc(f(              N_ORGMROT))
                     P_PORGROW  = loc(f(              N_PORGROW))
                     P_FCAPROW  = loc(f(              N_FCAPROW))
                     P_DLZWROT  = loc(f(              N_DLZWROT))
                     P_PORGROT  = loc(f(              N_PORGROT))
                     P_THFCROT  = loc(f(              N_THFCROT))
                     P_THLWROT  = loc(f(              N_THLWROT))
                      P_THRROT  = loc(f(               N_THRROT))
                      P_THMROT  = loc(f(               N_THMROT))
                       P_BIROT  = loc(f(                N_BIROT))
                     P_PSISROT  = loc(f(              N_PSISROT))
                     P_GRKSROT  = loc(f(              N_GRKSROT))
                     P_THRAROT  = loc(f(              N_THRAROT))
                     P_HCPSROT  = loc(f(              N_HCPSROT))
                      P_TCSROT  = loc(f(               N_TCSROT))
                     P_PSIWROT  = loc(f(              N_PSIWROT))
                     P_ZBTWROT  = loc(f(              N_ZBTWROT))
                     P_ISNDROT  = loc(f(              N_ISNDROT))
                     P_QFVGROW  = loc(f(              N_QFVGROW))
                     P_ROOTROT  = loc(f(              N_ROOTROT))
                     P_SANDROT  = loc(f(              N_SANDROT))
                       P_TGROW  = loc(f(                N_TGROW))
                       P_TGROT  = loc(f(                N_TGROT))
                     P_THICROT  = loc(f(              N_THICROT))
                     P_THLQROT  = loc(f(              N_THLQROT))
                      P_WGFROW  = loc(f(               N_WGFROW))
                      P_WGLROW  = loc(f(               N_WGLROW))
!C
                       P_ANROW  = loc(f(                N_ANROW))
                       P_ANROT  = loc(f(                N_ANROT))
                     P_DPTHROT  = loc(f(              N_DPTHROT))
                    P_ALGDVROT  = loc(f(             N_ALGDVROT))
                    P_ALGDNROT  = loc(f(             N_ALGDNROT))
                    P_ALGWVROT  = loc(f(             N_ALGWVROT))
                    P_ALGWNROT  = loc(f(             N_ALGWNROT))
                     P_IGDRROT  = loc(f(              N_IGDRROT))
                     P_DPTHROW  = loc(f(              N_DPTHROW))
                      P_DRNROT  = loc(f(               N_DRNROT))
                       P_DRROW  = loc(f(                N_DRROW))
                     P_FLGGROW  = loc(f(              N_FLGGROW))
                     P_FLGNROW  = loc(f(              N_FLGNROW))
                     P_FLGVROW  = loc(f(              N_FLGVROW))
                     P_FNLAROW  = loc(f(              N_FNLAROW))
                       P_FNROW  = loc(f(                N_FNROW))
                       P_FNROT  = loc(f(                N_FNROT))
                     P_FSGGROW  = loc(f(              N_FSGGROW))
                     P_FSGNROW  = loc(f(              N_FSGNROW))
                     P_FSGVROW  = loc(f(              N_FSGVROW))
                      P_FVGROW  = loc(f(               N_FVGROW))
                      P_FVNROW  = loc(f(               N_FVNROW))
                       P_GAROW  = loc(f(                N_GAROW))
                     P_GSNOROW  = loc(f(              N_GSNOROW))
                      P_HBLROW  = loc(f(               N_HBLROW))
                     P_HFCNROW  = loc(f(              N_HFCNROW))
                     P_HFCVROW  = loc(f(              N_HFCVROW))
                     P_HFLGROW  = loc(f(              N_HFLGROW))
                     P_HFLNROW  = loc(f(              N_HFLNROW))
                     P_HFLVROW  = loc(f(              N_HFLVROW))
                     P_HFSGROW  = loc(f(              N_HFSGROW))
                     P_HFSNROW  = loc(f(              N_HFSNROW))
                     P_HFSVROW  = loc(f(              N_HFSVROW))
                     P_HMFNROW  = loc(f(              N_HMFNROW))
                     P_HMFVROW  = loc(f(              N_HMFVROW))
                     P_ILMOROW  = loc(f(              N_ILMOROW))
                       P_MVROT  = loc(f(                N_MVROT))
                       P_MVROW  = loc(f(                N_MVROW))
                     P_PCPNROW  = loc(f(              N_PCPNROW))
                      P_PETROW  = loc(f(               N_PETROW))
                      P_PIGROW  = loc(f(               N_PIGROW))
                      P_PINROW  = loc(f(               N_PINROW))
                     P_PIVFROW  = loc(f(              N_PIVFROW))
                     P_PIVLROW  = loc(f(              N_PIVLROW))
                      P_QFGROW  = loc(f(               N_QFGROW))
                      P_QFNROW  = loc(f(               N_QFNROW))
                     P_QFVFROW  = loc(f(              N_QFVFROW))
                     P_QFVLROW  = loc(f(              N_QFVLROW))
                     P_RHONROW  = loc(f(              N_RHONROW))
                     P_RHONROT  = loc(f(              N_RHONROT))
                     P_ROFBROW  = loc(f(              N_ROFBROW))
                      P_REFROT  = loc(f(               N_REFROT))
                      P_REFROW  = loc(f(               N_REFROW))
                     P_BCSNROT  = loc(f(              N_BCSNROT))
                     P_BCSNROW  = loc(f(              N_BCSNROW))
                     P_ROFNROW  = loc(f(              N_ROFNROW))
                     P_ROFOROL  = loc(f(              N_ROFOROL))
                     P_ROFOROW  = loc(f(              N_ROFOROW))
                      P_ROFROL  = loc(f(               N_ROFROL))
                      P_ROFROW  = loc(f(               N_ROFROW))
                     P_ROFSROW  = loc(f(              N_ROFSROW))
                     P_ROFVROW  = loc(f(              N_ROFVROW))
                     P_ROVGROW  = loc(f(              N_ROVGROW))
                     P_SKYGROW  = loc(f(              N_SKYGROW))
                     P_SKYNROW  = loc(f(              N_SKYNROW))
                     P_SMLTROW  = loc(f(              N_SMLTROW))
                     P_SOCIROT  = loc(f(              N_SOCIROT))
                     P_TBASROW  = loc(f(              N_TBASROW))
                     P_TBASROT  = loc(f(              N_TBASROT))
                       P_TNROW  = loc(f(                N_TNROW))
                       P_TNROT  = loc(f(                N_TNROT))
                       P_TTROW  = loc(f(                N_TTROW))
                       P_TTROT  = loc(f(                N_TTROT))
                       P_TVROW  = loc(f(                N_TVROW))
                       P_TVROT  = loc(f(                N_TVROT))
                       P_UEROW  = loc(f(                N_UEROW))
                     P_WTABROW  = loc(f(              N_WTABROW))
                     P_WTRGROW  = loc(f(              N_WTRGROW))
                     P_WTRNROW  = loc(f(              N_WTRNROW))
                     P_WTRVROW  = loc(f(              N_WTRVROW))
                      P_WVFROW  = loc(f(               N_WVFROW))
                      P_WVFROT  = loc(f(               N_WVFROT))
                      P_WVLROW  = loc(f(               N_WVLROW))
                      P_WVLROT  = loc(f(               N_WVLROT))
                       P_ZNROW  = loc(f(                N_ZNROW))
                     P_DEPBROW  = loc(f(              N_DEPBROW))
                     P_TPNDROT  = loc(f(              N_TPNDROT))
                     P_ZPNDROW  = loc(f(              N_ZPNDROW))
                     P_ZPNDROT  = loc(f(              N_ZPNDROT))
                      P_TAVROT  = loc(f(               N_TAVROT))
                      P_QAVROT  = loc(f(               N_QAVROT))
                     P_WSNOROW  = loc(f(              N_WSNOROW))
                     P_WSNOROT  = loc(f(              N_WSNOROT))
!
                     P_FAREROT  = loc(f(              N_FAREROT))
                     P_TSFSROT  = loc(f(              N_TSFSROT))
#if defined (agcm_ctem)
!C
!C     * CTEM RELATED VARIABLES
!C
                    P_CFCANROT  = loc(f(             N_CFCANROT))
                    P_CALVCROT  = loc(f(             N_CALVCROT))
                    P_CALICROT  = loc(f(             N_CALICROT))
!
                    P_ZOLNCROT  = loc(f(             N_ZOLNCROT))
                    P_CMASCROT  = loc(f(             N_CMASCROT))
                    P_RMATCROT  = loc(f(             N_RMATCROT))
                    P_RTCTMROT  = loc(f(             N_RTCTMROT))
!
                     P_AILCROT  = loc(f(              N_AILCROT))
                     P_PAICROT  = loc(f(              N_PAICROT))
                    P_SLAICROT  = loc(f(             N_SLAICROT))
!
                    P_FCANCROT  = loc(f(             N_FCANCROT))
                    P_TODFCROT  = loc(f(             N_TODFCROT))
                    P_AILCGROT  = loc(f(             N_AILCGROT))
                     P_SLAIROT  = loc(f(              N_SLAIROT))
                   P_CO2CG1ROT  = loc(f(            N_CO2CG1ROT))
                   P_CO2CG2ROT  = loc(f(            N_CO2CG2ROT))
                   P_CO2CS1ROT  = loc(f(            N_CO2CS1ROT))
                   P_CO2CS2ROT  = loc(f(            N_CO2CS2ROT))
                     P_ANCGRTL  = loc(f(              N_ANCGRTL))
                     P_ANCSRTL  = loc(f(              N_ANCSRTL))
                    P_RMLCGRTL  = loc(f(             N_RMLCGRTL))
                    P_RMLCSRTL  = loc(f(             N_RMLCSRTL))
!
                    P_FSNOWRTL  = loc(f(             N_FSNOWRTL))
                    P_TCANORTL  = loc(f(             N_TCANORTL))
                    P_TCANSRTL  = loc(f(             N_TCANSRTL))
                       P_TARTL  = loc(f(                N_TARTL))
                  P_CFLUXCSROT  = loc(f(           N_CFLUXCSROT))
                  P_CFLUXCGROT  = loc(f(           N_CFLUXCGROT))
!
                     P_TBARRTL  = loc(f(              N_TBARRTL))
                    P_TBARCRTL  = loc(f(             N_TBARCRTL))
                   P_TBARCSRTL  = loc(f(            N_TBARCSRTL))
                    P_TBARGRTL  = loc(f(             N_TBARGRTL))
                   P_TBARGSRTL  = loc(f(            N_TBARGSRTL))
                   P_THLIQCRTL  = loc(f(            N_THLIQCRTL))
                   P_THLIQGRTL  = loc(f(            N_THLIQGRTL))
                   P_THICECRTL  = loc(f(            N_THICECRTL))
!C
!      REAL LGHTROW,LITRCROT,LEAFSROT,LASTRROT,LASTSROT,NEWFROT
!C
!C     * INVARIANT.
!C
                     P_WETFROW  = loc(f(              N_WETFROW))
                     P_WETSROW  = loc(f(              N_WETSROW))
                     P_LGHTROW  = loc(f(              N_LGHTROW))
!C
!C     * TIME VARYING.
!C
                    P_SOILCROT  = loc(f(             N_SOILCROT))
                    P_LITRCROT  = loc(f(             N_LITRCROT))
                    P_ROOTCROT  = loc(f(             N_ROOTCROT))
                    P_STEMCROT  = loc(f(             N_STEMCROT))
                   P_GLEAFCROT  = loc(f(            N_GLEAFCROT))
                   P_BLEAFCROT  = loc(f(            N_BLEAFCROT))
                    P_FALLHROT  = loc(f(             N_FALLHROT))
                    P_POSPHROT  = loc(f(             N_POSPHROT))
                    P_LEAFSROT  = loc(f(             N_LEAFSROT))
                    P_GROWTROT  = loc(f(             N_GROWTROT))
                    P_LASTRROT  = loc(f(             N_LASTRROT))
                    P_LASTSROT  = loc(f(             N_LASTSROT))
                   P_THISYLROT  = loc(f(            N_THISYLROT))
                    P_STEMHROT  = loc(f(             N_STEMHROT))
                    P_ROOTHROT  = loc(f(             N_ROOTHROT))
                    P_TEMPCROT  = loc(f(             N_TEMPCROT))
                    P_AILCBROT  = loc(f(             N_AILCBROT))
                    P_BMASVROT  = loc(f(             N_BMASVROT))
                     P_VEGHROT  = loc(f(              N_VEGHROT))
                    P_ROOTDROT  = loc(f(             N_ROOTDROT))
!C
                     P_PREFROT  = loc(f(              N_PREFROT))
                     P_NEWFROT  = loc(f(              N_NEWFROT))
!C
                     P_CVEGROT  = loc(f(              N_CVEGROT))
                     P_CDEBROT  = loc(f(              N_CDEBROT))
                     P_CHUMROT  = loc(f(              N_CHUMROT))
                     P_FCOLROT  = loc(f(              N_FCOLROT))
!C
!C     * CTEM DIAGNOSTIC OUTPUT FIELDS.
!C
                     P_CVEGROW  = loc(f(              N_CVEGROW))
                     P_CDEBROW  = loc(f(              N_CDEBROW))
                     P_CHUMROW  = loc(f(              N_CHUMROW))
                     P_CLAIROW  = loc(f(              N_CLAIROW))
                     P_CFNPROW  = loc(f(              N_CFNPROW))
                     P_CFNEROW  = loc(f(              N_CFNEROW))
                     P_CFRVROW  = loc(f(              N_CFRVROW))
                     P_CFGPROW  = loc(f(              N_CFGPROW))
                     P_CFNBROW  = loc(f(              N_CFNBROW))
                     P_CFFVROW  = loc(f(              N_CFFVROW))
                     P_CFFDROW  = loc(f(              N_CFFDROW))
                     P_CFLVROW  = loc(f(              N_CFLVROW))
                     P_CFLDROW  = loc(f(              N_CFLDROW))
                     P_CFLHROW  = loc(f(              N_CFLHROW))
                     P_CBRNROW  = loc(f(              N_CBRNROW))
                     P_CFRHROW  = loc(f(              N_CFRHROW))
                     P_CFHTROW  = loc(f(              N_CFHTROW))
                     P_CFLFROW  = loc(f(              N_CFLFROW))
                     P_CFRDROW  = loc(f(              N_CFRDROW))
                     P_CFRGROW  = loc(f(              N_CFRGROW))
                     P_CFRMROW  = loc(f(              N_CFRMROW))
                     P_CVGLROW  = loc(f(              N_CVGLROW))
                     P_CVGSROW  = loc(f(              N_CVGSROW))
                     P_CVGRROW  = loc(f(              N_CVGRROW))
                     P_CFNLROW  = loc(f(              N_CFNLROW))
                     P_CFNSROW  = loc(f(              N_CFNSROW))
                     P_CFNRROW  = loc(f(              N_CFNRROW))
                     P_CH4HROW  = loc(f(              N_CH4HROW))
                     P_CH4NROW  = loc(f(              N_CH4NROW))
                     P_WFRAROW  = loc(f(              N_WFRAROW))
                     P_CW1DROW  = loc(f(              N_CW1DROW))
                     P_CW2DROW  = loc(f(              N_CW2DROW))
                     P_FCOLROW  = loc(f(              N_FCOLROW))
                     P_CURFROW  = loc(f(              N_CURFROW))
!
!C     Additional CTEM related CMIP6 output
!
                     P_BRFRROW  = loc(f(              N_BRFRROW))
                     P_C3CRROW  = loc(f(              N_C3CRROW))
                     P_C4CRROW  = loc(f(              N_C4CRROW))
                     P_CRPFROW  = loc(f(              N_CRPFROW))
                     P_C3GRROW  = loc(f(              N_C3GRROW))
                     P_C4GRROW  = loc(f(              N_C4GRROW))
                     P_GRSFROW  = loc(f(              N_GRSFROW))
                     P_BDTFROW  = loc(f(              N_BDTFROW))
                     P_BETFROW  = loc(f(              N_BETFROW))
                     P_NDTFROW  = loc(f(              N_NDTFROW))
                     P_NETFROW  = loc(f(              N_NETFROW))
                     P_TREEROW  = loc(f(              N_TREEROW))
                     P_VEGFROW  = loc(f(              N_VEGFROW))
                     P_C3PFROW  = loc(f(              N_C3PFROW))
                     P_C4PFROW  = loc(f(              N_C4PFROW))
                     P_CLNDROW  = loc(f(              N_CLNDROW))
!
!C
!C Instantaneous output (used for subdaily output)
!C
                     P_CFGPROL  = loc(f(              N_CFGPROL))
                     P_CFRVROL  = loc(f(              N_CFRVROL))
                     P_CFRHROL  = loc(f(              N_CFRHROL))
                     P_CFRDROL  = loc(f(              N_CFRDROL))
!
#endif
!C
#if defined explvol
                     P_VTAUROW  = loc(f(              N_VTAUROW))
                     P_VTAUROL  = loc(f(              N_VTAUROL))
            P_W055_VTAU_SA_ROW  = loc(f(     N_W055_VTAU_SA_ROW))
            P_W055_VTAU_SA_ROL  = loc(f(     N_W055_VTAU_SA_ROL))
         P_W055_EXT_GCM_SA_ROW  = loc(f(  N_W055_EXT_GCM_SA_ROW))
         P_W055_EXT_GCM_SA_ROL  = loc(f(  N_W055_EXT_GCM_SA_ROL))
            P_W110_VTAU_SA_ROW  = loc(f(     N_W110_VTAU_SA_ROW))
            P_W110_VTAU_SA_ROL  = loc(f(     N_W110_VTAU_SA_ROL))
         P_W110_EXT_GCM_SA_ROW  = loc(f(  N_W110_EXT_GCM_SA_ROW))
         P_W110_EXT_GCM_SA_ROL  = loc(f(  N_W110_EXT_GCM_SA_ROL))
                     P_TROPROW  = loc(f(              N_TROPROW))
                     P_TROPROL  = loc(f(              N_TROPROL))
#endif
                     P_SPOTROW  = loc(f(              N_SPOTROW))
                     P_ST01ROW  = loc(f(              N_ST01ROW))
                     P_ST02ROW  = loc(f(              N_ST02ROW))
                     P_ST03ROW  = loc(f(              N_ST03ROW))
                     P_ST04ROW  = loc(f(              N_ST04ROW))
                     P_ST06ROW  = loc(f(              N_ST06ROW))
                     P_ST13ROW  = loc(f(              N_ST13ROW))
                     P_ST14ROW  = loc(f(              N_ST14ROW))
                     P_ST15ROW  = loc(f(              N_ST15ROW))
                     P_ST16ROW  = loc(f(              N_ST16ROW))
                     P_ST17ROW  = loc(f(              N_ST17ROW))
                     P_SUZ0ROW  = loc(f(              N_SUZ0ROW))
                     P_SUZ0ROL  = loc(f(              N_SUZ0ROL))
                     P_PDSFROW  = loc(f(              N_PDSFROW))
                     P_PDSFROL  = loc(f(              N_PDSFROL))
!
#ifdef rad_flux_profs
!! Note that for vertical profiles
!! Level 1 is the top of atmosphere
!! Level 2 is the top of the model
!! Level ILEV+2 is the surface
                     P_FSAUROW  = loc(f(              N_FSAUROW))
                     P_FSADROW  = loc(f(              N_FSADROW))
                     P_FLAUROW  = loc(f(              N_FLAUROW))
                     P_FLADROW  = loc(f(              N_FLADROW))
                     P_FSCUROW  = loc(f(              N_FSCUROW))
                     P_FSCDROW  = loc(f(              N_FSCDROW))
                     P_FLCUROW  = loc(f(              N_FLCUROW))
                     P_FLCDROW  = loc(f(              N_FLCDROW))
#endif
                     P_FSAUROL  = loc(f(              N_FSAUROL))
                     P_FSADROL  = loc(f(              N_FSADROL))
                     P_FLAUROL  = loc(f(              N_FLAUROL))
                     P_FLADROL  = loc(f(              N_FLADROL))
                     P_FSCUROL  = loc(f(              N_FSCUROL))
                     P_FSCDROL  = loc(f(              N_FSCDROL))
                     P_FLCUROL  = loc(f(              N_FLCUROL))
                     P_FLCDROL  = loc(f(              N_FLCDROL))
!
#if defined radforce
!
                   P_FSAUROW_R  = loc(f(            N_FSAUROW_R))
                   P_FSADROW_R  = loc(f(            N_FSADROW_R))
                   P_FLAUROW_R  = loc(f(            N_FLAUROW_R))
                   P_FLADROW_R  = loc(f(            N_FLADROW_R))
                   P_FSCUROW_R  = loc(f(            N_FSCUROW_R))
                   P_FSCDROW_R  = loc(f(            N_FSCDROW_R))
                   P_FLCUROW_R  = loc(f(            N_FLCUROW_R))
                   P_FLCDROW_R  = loc(f(            N_FLCDROW_R))
                   P_FSAUROL_R  = loc(f(            N_FSAUROL_R))
                   P_FSADROL_R  = loc(f(            N_FSADROL_R))
                   P_FLAUROL_R  = loc(f(            N_FLAUROL_R))
                   P_FLADROL_R  = loc(f(            N_FLADROL_R))
                   P_FSCUROL_R  = loc(f(            N_FSCUROL_R))
                   P_FSCDROL_R  = loc(f(            N_FSCDROL_R))
                   P_FLCUROL_R  = loc(f(            N_FLCUROL_R))
                   P_FLCDROL_R  = loc(f(            N_FLCDROL_R))
!C
                    P_RDTROW_R  = loc(f(             N_RDTROW_R))
                    P_RDTROL_R  = loc(f(             N_RDTROL_R))
                    P_RDTROM_R  = loc(f(             N_RDTROM_R))
                    P_HRSROW_R  = loc(f(             N_HRSROW_R))
                    P_HRLROW_R  = loc(f(             N_HRLROW_R))
                   P_HRSCROW_R  = loc(f(            N_HRSCROW_R))
                   P_HRLCROW_R  = loc(f(            N_HRLCROW_R))
!
                    P_FSGROL_R  = loc(f(             N_FSGROL_R))
                    P_CSBROL_R  = loc(f(             N_CSBROL_R))
                    P_FSSROL_R  = loc(f(             N_FSSROL_R))
                   P_FSSCROL_R  = loc(f(            N_FSSCROL_R))
                    P_CLBROL_R  = loc(f(             N_CLBROL_R))
                    P_FLGROL_R  = loc(f(             N_FLGROL_R))
                    P_FDLROL_R  = loc(f(             N_FDLROL_R))
                   P_FDLCROL_R  = loc(f(            N_FDLCROL_R))
                    P_FSRROL_R  = loc(f(             N_FSRROL_R))
                   P_FSRCROL_R  = loc(f(            N_FSRCROL_R))
                    P_FSOROL_R  = loc(f(             N_FSOROL_R))
                    P_OLRROL_R  = loc(f(             N_OLRROL_R))
                   P_OLRCROL_R  = loc(f(            N_OLRCROL_R))
                   P_FSLOROL_R  = loc(f(            N_FSLOROL_R))
!
                    P_CSBROT_R  = loc(f(             N_CSBROT_R))
                    P_CLBROT_R  = loc(f(             N_CLBROT_R))
                    P_FSGROT_R  = loc(f(             N_FSGROT_R))
                    P_FLGROT_R  = loc(f(             N_FLGROT_R))
                      P_KTHROL  = loc(f(               N_KTHROL))
#endif
#if defined tprhs
                      P_TTPROW  = loc(f(               N_TTPROW))
#endif
#if defined qprhs
                      P_QTPROW  = loc(f(               N_QTPROW))
#endif
#if defined uprhs
                      P_UTPROW  = loc(f(               N_UTPROW))
#endif
#if defined vprhs
                      P_VTPROW  = loc(f(               N_VTPROW))
#endif
#if defined qconsav
                     P_QADDROW  = loc(f(              N_QADDROW))
                     P_QTPHROW  = loc(f(              N_QTPHROW))
                     P_QTPFROW  = loc(f(              N_QTPFROW))
#endif
#if defined tprhsc
                     P_TTPCROW  = loc(f(              N_TTPCROW))
                     P_TTPKROW  = loc(f(              N_TTPKROW))
                     P_TTPMROW  = loc(f(              N_TTPMROW))
                     P_TTPNROW  = loc(f(              N_TTPNROW))
                     P_TTPPROW  = loc(f(              N_TTPPROW))
                     P_TTPVROW  = loc(f(              N_TTPVROW))
#endif
#if (defined (tprhsc) || defined (radforce))
                     P_TTPLROW  = loc(f(              N_TTPLROW))
                     P_TTPSROW  = loc(f(              N_TTPSROW))
                     P_TTSCROW  = loc(f(              N_TTSCROW))
                     P_TTLCROW  = loc(f(              N_TTLCROW))
#endif
#if defined qprhsc
                     P_QTPCROW  = loc(f(              N_QTPCROW))
                     P_QTPMROW  = loc(f(              N_QTPMROW))
                     P_QTPPROW  = loc(f(              N_QTPPROW))
                     P_QTPVROW  = loc(f(              N_QTPVROW))
#endif
#if defined uprhsc
                     P_UTPCROW  = loc(f(              N_UTPCROW))
                     P_UTPGROW  = loc(f(              N_UTPGROW))
                     P_UTPNROW  = loc(f(              N_UTPNROW))
                     P_UTPSROW  = loc(f(              N_UTPSROW))
                     P_UTPVROW  = loc(f(              N_UTPVROW))
#endif
#if defined vprhsc
                     P_VTPCROW  = loc(f(              N_VTPCROW))
                     P_VTPGROW  = loc(f(              N_VTPGROW))
                     P_VTPNROW  = loc(f(              N_VTPNROW))
                     P_VTPSROW  = loc(f(              N_VTPSROW))
                     P_VTPVROW  = loc(f(              N_VTPVROW))
#endif
#if defined xconsav
                     P_XADDROW  = loc(f(              N_XADDROW))
                     P_XTPHROW  = loc(f(              N_XTPHROW))
                     P_XTPFROW  = loc(f(              N_XTPFROW))
#endif
#if defined xprhs
                      P_XTPROW  = loc(f(               N_XTPROW))
#endif
#if defined xprhsc
                     P_XTPCROW  = loc(f(              N_XTPCROW))
                     P_XTPMROW  = loc(f(              N_XTPMROW))
                     P_XTPPROW  = loc(f(              N_XTPPROW))
                     P_XTPVROW  = loc(f(              N_XTPVROW))
#endif
#if defined xtraconv
                      P_BCDROW  = loc(f(               N_BCDROW))
                      P_BCSROW  = loc(f(               N_BCSROW))
                     P_CAPEROW  = loc(f(              N_CAPEROW))
                     P_CDCBROW  = loc(f(              N_CDCBROW))
                     P_CINHROW  = loc(f(              N_CINHROW))
                     P_CSCBROW  = loc(f(              N_CSCBROW))
                      P_DMCROW  = loc(f(               N_DMCROW))
                     P_DMCDROW  = loc(f(              N_DMCDROW))
                     P_DMCUROW  = loc(f(              N_DMCUROW))
                      P_SMCROW  = loc(f(               N_SMCROW))
                      P_TCDROW  = loc(f(               N_TCDROW))
                      P_TCSROW  = loc(f(               N_TCSROW))
#endif
#if defined xtrachem
!      REAL NOXDROW
!C
                      P_DD4ROW  = loc(f(               N_DD4ROW))
                     P_DOX4ROW  = loc(f(              N_DOX4ROW))
                     P_DOXDROW  = loc(f(              N_DOXDROW))
                      P_ESDROW  = loc(f(               N_ESDROW))
                     P_ESFSROW  = loc(f(              N_ESFSROW))
                     P_EAISROW  = loc(f(              N_EAISROW))
                     P_ESTSROW  = loc(f(              N_ESTSROW))
                     P_EFISROW  = loc(f(              N_EFISROW))
                     P_ESFBROW  = loc(f(              N_ESFBROW))
                     P_EAIBROW  = loc(f(              N_EAIBROW))
                     P_ESTBROW  = loc(f(              N_ESTBROW))
                     P_EFIBROW  = loc(f(              N_EFIBROW))
                     P_ESFOROW  = loc(f(              N_ESFOROW))
                     P_EAIOROW  = loc(f(              N_EAIOROW))
                     P_ESTOROW  = loc(f(              N_ESTOROW))
                     P_EFIOROW  = loc(f(              N_EFIOROW))
                     P_EDSLROW  = loc(f(              N_EDSLROW))
                     P_EDSOROW  = loc(f(              N_EDSOROW))
                     P_ESVCROW  = loc(f(              N_ESVCROW))
                     P_ESVEROW  = loc(f(              N_ESVEROW))
                     P_NOXDROW  = loc(f(              N_NOXDROW))
                     P_WDD4ROW  = loc(f(              N_WDD4ROW))
                     P_WDL4ROW  = loc(f(              N_WDL4ROW))
                     P_WDS4ROW  = loc(f(              N_WDS4ROW))
#ifndef pla
                      P_DDDROW  = loc(f(               N_DDDROW))
                      P_DDBROW  = loc(f(               N_DDBROW))
                      P_DDOROW  = loc(f(               N_DDOROW))
                      P_DDSROW  = loc(f(               N_DDSROW))
                     P_WDLDROW  = loc(f(              N_WDLDROW))
                     P_WDLBROW  = loc(f(              N_WDLBROW))
                     P_WDLOROW  = loc(f(              N_WDLOROW))
                     P_WDLSROW  = loc(f(              N_WDLSROW))
                     P_WDDDROW  = loc(f(              N_WDDDROW))
                     P_WDDBROW  = loc(f(              N_WDDBROW))
                     P_WDDOROW  = loc(f(              N_WDDOROW))
                     P_WDDSROW  = loc(f(              N_WDDSROW))
                     P_WDSDROW  = loc(f(              N_WDSDROW))
                     P_WDSBROW  = loc(f(              N_WDSBROW))
                     P_WDSOROW  = loc(f(              N_WDSOROW))
                     P_WDSSROW  = loc(f(              N_WDSSROW))
                      P_DD6ROW  = loc(f(               N_DD6ROW))
                      P_PHDROW  = loc(f(               N_PHDROW))
                      P_PHLROW  = loc(f(               N_PHLROW))
                      P_PHSROW  = loc(f(               N_PHSROW))
                     P_SDHPROW  = loc(f(              N_SDHPROW))
                     P_SDO3ROW  = loc(f(              N_SDO3ROW))
                     P_SLHPROW  = loc(f(              N_SLHPROW))
                     P_SLO3ROW  = loc(f(              N_SLO3ROW))
                     P_SSHPROW  = loc(f(              N_SSHPROW))
                     P_SSO3ROW  = loc(f(              N_SSO3ROW))
                     P_WDD6ROW  = loc(f(              N_WDD6ROW))
                     P_WDL6ROW  = loc(f(              N_WDL6ROW))
                     P_WDS6ROW  = loc(f(              N_WDS6ROW))
#endif
#endif
#if (defined(pla) && defined(pam))
                     P_SSLDROW  = loc(f(              N_SSLDROW))
                     P_RESSROW  = loc(f(              N_RESSROW))
                     P_VESSROW  = loc(f(              N_VESSROW))
                     P_DSLDROW  = loc(f(              N_DSLDROW))
                     P_REDSROW  = loc(f(              N_REDSROW))
                     P_VEDSROW  = loc(f(              N_VEDSROW))
                     P_BCLDROW  = loc(f(              N_BCLDROW))
                     P_REBCROW  = loc(f(              N_REBCROW))
                     P_VEBCROW  = loc(f(              N_VEBCROW))
                     P_OCLDROW  = loc(f(              N_OCLDROW))
                     P_REOCROW  = loc(f(              N_REOCROW))
                     P_VEOCROW  = loc(f(              N_VEOCROW))
                     P_AMLDROW  = loc(f(              N_AMLDROW))
                     P_REAMROW  = loc(f(              N_REAMROW))
                     P_VEAMROW  = loc(f(              N_VEAMROW))
                      P_FR1ROW  = loc(f(               N_FR1ROW))
                      P_FR2ROW  = loc(f(               N_FR2ROW))
                     P_ZCDNROW  = loc(f(              N_ZCDNROW))
                     P_BCICROW  = loc(f(              N_BCICROW))
                     P_OEDNROW  = loc(f(              N_OEDNROW))
                     P_OERCROW  = loc(f(              N_OERCROW))
                     P_OIDNROW  = loc(f(              N_OIDNROW))
                     P_OIRCROW  = loc(f(              N_OIRCROW))
                     P_SVVBROW  = loc(f(              N_SVVBROW))
                     P_PSVVROW  = loc(f(              N_PSVVROW))
                     P_SVMBROW  = loc(f(              N_SVMBROW))
                     P_SVCBROW  = loc(f(              N_SVCBROW))
                     P_PNVBROW  = loc(f(              N_PNVBROW))
                     P_PNMBROW  = loc(f(              N_PNMBROW))
                     P_PNCBROW  = loc(f(              N_PNCBROW))
                     P_PSVBROW  = loc(f(              N_PSVBROW))
                     P_PSMBROW  = loc(f(              N_PSMBROW))
                     P_PSCBROW  = loc(f(              N_PSCBROW))
                     P_QNVBROW  = loc(f(              N_QNVBROW))
                     P_QNMBROW  = loc(f(              N_QNMBROW))
                     P_QNCBROW  = loc(f(              N_QNCBROW))
                     P_QSVBROW  = loc(f(              N_QSVBROW))
                     P_QSMBROW  = loc(f(              N_QSMBROW))
                     P_QSCBROW  = loc(f(              N_QSCBROW))
                     P_QGVBROW  = loc(f(              N_QGVBROW))
                     P_QGMBROW  = loc(f(              N_QGMBROW))
                     P_QGCBROW  = loc(f(              N_QGCBROW))
                     P_QDVBROW  = loc(f(              N_QDVBROW))
                     P_QDMBROW  = loc(f(              N_QDMBROW))
                     P_QDCBROW  = loc(f(              N_QDCBROW))
                     P_ONVBROW  = loc(f(              N_ONVBROW))
                     P_ONMBROW  = loc(f(              N_ONMBROW))
                     P_ONCBROW  = loc(f(              N_ONCBROW))
                     P_OSVBROW  = loc(f(              N_OSVBROW))
                     P_OSMBROW  = loc(f(              N_OSMBROW))
                     P_OSCBROW  = loc(f(              N_OSCBROW))
                     P_OGVBROW  = loc(f(              N_OGVBROW))
                     P_OGMBROW  = loc(f(              N_OGMBROW))
                     P_OGCBROW  = loc(f(              N_OGCBROW))
                     P_DEVBROW  = loc(f(              N_DEVBROW))
                     P_PDEVROW  = loc(f(              N_PDEVROW))
                     P_DEMBROW  = loc(f(              N_DEMBROW))
                     P_DECBROW  = loc(f(              N_DECBROW))
                     P_DIVBROW  = loc(f(              N_DIVBROW))
                     P_PDIVROW  = loc(f(              N_PDIVROW))
                     P_DIMBROW  = loc(f(              N_DIMBROW))
                     P_DICBROW  = loc(f(              N_DICBROW))
                     P_REVBROW  = loc(f(              N_REVBROW))
                     P_PREVROW  = loc(f(              N_PREVROW))
                     P_REMBROW  = loc(f(              N_REMBROW))
                     P_RECBROW  = loc(f(              N_RECBROW))
                     P_RIVBROW  = loc(f(              N_RIVBROW))
                     P_PRIVROW  = loc(f(              N_PRIVROW))
                     P_RIMBROW  = loc(f(              N_RIMBROW))
                     P_RICBROW  = loc(f(              N_RICBROW))
                     P_SULIROW  = loc(f(              N_SULIROW))
                     P_RSUIROW  = loc(f(              N_RSUIROW))
                     P_VSUIROW  = loc(f(              N_VSUIROW))
                     P_F1SUROW  = loc(f(              N_F1SUROW))
                     P_F2SUROW  = loc(f(              N_F2SUROW))
                     P_BCLIROW  = loc(f(              N_BCLIROW))
                     P_RBCIROW  = loc(f(              N_RBCIROW))
                     P_VBCIROW  = loc(f(              N_VBCIROW))
                     P_F1BCROW  = loc(f(              N_F1BCROW))
                     P_F2BCROW  = loc(f(              N_F2BCROW))
                     P_OCLIROW  = loc(f(              N_OCLIROW))
                     P_ROCIROW  = loc(f(              N_ROCIROW))
                     P_VOCIROW  = loc(f(              N_VOCIROW))
                     P_F1OCROW  = loc(f(              N_F1OCROW))
                     P_F2OCROW  = loc(f(              N_F2OCROW))
#if defined (xtrapla1)
                     P_SNCNROW  = loc(f(              N_SNCNROW))
                     P_SSUNROW  = loc(f(              N_SSUNROW))
                     P_SCNDROW  = loc(f(              N_SCNDROW))
                     P_SGSPROW  = loc(f(              N_SGSPROW))
                      P_CCNROW  = loc(f(               N_CCNROW))
                     P_CC02ROW  = loc(f(              N_CC02ROW))
                     P_CC04ROW  = loc(f(              N_CC04ROW))
                     P_CC08ROW  = loc(f(              N_CC08ROW))
                     P_CC16ROW  = loc(f(              N_CC16ROW))
                     P_CCNEROW  = loc(f(              N_CCNEROW))
                     P_ACASROW  = loc(f(              N_ACASROW))
                     P_ACOAROW  = loc(f(              N_ACOAROW))
                     P_ACBCROW  = loc(f(              N_ACBCROW))
                     P_ACSSROW  = loc(f(              N_ACSSROW))
                     P_ACMDROW  = loc(f(              N_ACMDROW))
                       P_NTROW  = loc(f(                N_NTROW))
                      P_N20ROW  = loc(f(               N_N20ROW))
                      P_N50ROW  = loc(f(               N_N50ROW))
                     P_N100ROW  = loc(f(              N_N100ROW))
                     P_N200ROW  = loc(f(              N_N200ROW))
                       P_WTROW  = loc(f(                N_WTROW))
                      P_W20ROW  = loc(f(               N_W20ROW))
                      P_W50ROW  = loc(f(               N_W50ROW))
                     P_W100ROW  = loc(f(              N_W100ROW))
                     P_W200ROW  = loc(f(              N_W200ROW))
                     P_RCRIROW  = loc(f(              N_RCRIROW))
                     P_SUPSROW  = loc(f(              N_SUPSROW))
                     P_HENRROW  = loc(f(              N_HENRROW))
                     P_O3FRROW  = loc(f(              N_O3FRROW))
                   P_H2O2FRROW  = loc(f(            N_H2O2FRROW))
                     P_WPARROW  = loc(f(              N_WPARROW))
                     P_PM25ROW  = loc(f(              N_PM25ROW))
                     P_PM10ROW  = loc(f(              N_PM10ROW))
                     P_DM25ROW  = loc(f(              N_DM25ROW))
                     P_DM10ROW  = loc(f(              N_DM10ROW))
                     P_VNCNROW  = loc(f(              N_VNCNROW))
                     P_VASNROW  = loc(f(              N_VASNROW))
                     P_VSCDROW  = loc(f(              N_VSCDROW))
                     P_VGSPROW  = loc(f(              N_VGSPROW))
                     P_VOAEROW  = loc(f(              N_VOAEROW))
                     P_VBCEROW  = loc(f(              N_VBCEROW))
                     P_VASEROW  = loc(f(              N_VASEROW))
                     P_VMDEROW  = loc(f(              N_VMDEROW))
                     P_VSSEROW  = loc(f(              N_VSSEROW))
                     P_VOAWROW  = loc(f(              N_VOAWROW))
                     P_VBCWROW  = loc(f(              N_VBCWROW))
                     P_VASWROW  = loc(f(              N_VASWROW))
                     P_VMDWROW  = loc(f(              N_VMDWROW))
                     P_VSSWROW  = loc(f(              N_VSSWROW))
                     P_VOADROW  = loc(f(              N_VOADROW))
                     P_VBCDROW  = loc(f(              N_VBCDROW))
                     P_VASDROW  = loc(f(              N_VASDROW))
                     P_VMDDROW  = loc(f(              N_VMDDROW))
                     P_VSSDROW  = loc(f(              N_VSSDROW))
                     P_VOAGROW  = loc(f(              N_VOAGROW))
                     P_VBCGROW  = loc(f(              N_VBCGROW))
                     P_VASGROW  = loc(f(              N_VASGROW))
                     P_VMDGROW  = loc(f(              N_VMDGROW))
                     P_VSSGROW  = loc(f(              N_VSSGROW))
                     P_VOACROW  = loc(f(              N_VOACROW))
                     P_VBCCROW  = loc(f(              N_VBCCROW))
                     P_VASCROW  = loc(f(              N_VASCROW))
                     P_VMDCROW  = loc(f(              N_VMDCROW))
                     P_VSSCROW  = loc(f(              N_VSSCROW))
                     P_VASIROW  = loc(f(              N_VASIROW))
                     P_VAS1ROW  = loc(f(              N_VAS1ROW))
                     P_VAS2ROW  = loc(f(              N_VAS2ROW))
                     P_VAS3ROW  = loc(f(              N_VAS3ROW))
                     P_VCCNROW  = loc(f(              N_VCCNROW))
                     P_VCNEROW  = loc(f(              N_VCNEROW))
#endif
#if defined (xtrapla2)
                     P_CORNROW  = loc(f(              N_CORNROW))
                     P_CORMROW  = loc(f(              N_CORMROW))
                     P_RSN1ROW  = loc(f(              N_RSN1ROW))
                     P_RSM1ROW  = loc(f(              N_RSM1ROW))
                     P_RSN2ROW  = loc(f(              N_RSN2ROW))
                     P_RSM2ROW  = loc(f(              N_RSM2ROW))
                     P_RSN3ROW  = loc(f(              N_RSN3ROW))
                     P_RSM3ROW  = loc(f(              N_RSM3ROW))
                     P_SDNUROW  = loc(f(              N_SDNUROW))
                     P_SDMAROW  = loc(f(              N_SDMAROW))
                     P_SDACROW  = loc(f(              N_SDACROW))
                     P_SDCOROW  = loc(f(              N_SDCOROW))
                     P_SSSNROW  = loc(f(              N_SSSNROW))
                     P_SMDNROW  = loc(f(              N_SMDNROW))
                     P_SIANROW  = loc(f(              N_SIANROW))
                     P_SSSMROW  = loc(f(              N_SSSMROW))
                     P_SMDMROW  = loc(f(              N_SMDMROW))
                     P_SEWMROW  = loc(f(              N_SEWMROW))
                     P_SSUMROW  = loc(f(              N_SSUMROW))
                     P_SOCMROW  = loc(f(              N_SOCMROW))
                     P_SBCMROW  = loc(f(              N_SBCMROW))
                     P_SIWMROW  = loc(f(              N_SIWMROW))
                     P_SDVLROW  = loc(f(              N_SDVLROW))
                     P_VRN1ROW  = loc(f(              N_VRN1ROW))
                     P_VRM1ROW  = loc(f(              N_VRM1ROW))
                     P_VRN2ROW  = loc(f(              N_VRN2ROW))
                     P_VRM2ROW  = loc(f(              N_VRM2ROW))
                     P_VRN3ROW  = loc(f(              N_VRN3ROW))
                     P_VRM3ROW  = loc(f(              N_VRM3ROW))
                     P_DEFAROW  = loc(f(              N_DEFAROW))
                     P_DEFCROW  = loc(f(              N_DEFCROW))
                     P_DMACROW  = loc(f(              N_DMACROW))
                     P_DMCOROW  = loc(f(              N_DMCOROW))
                     P_DNACROW  = loc(f(              N_DNACROW))
                     P_DNCOROW  = loc(f(              N_DNCOROW))
                     P_DEFXROW  = loc(f(              N_DEFXROW))
                     P_DEFNROW  = loc(f(              N_DEFNROW))
                     P_TNSSROW  = loc(f(              N_TNSSROW))
                     P_TNMDROW  = loc(f(              N_TNMDROW))
                     P_TNIAROW  = loc(f(              N_TNIAROW))
                     P_TMSSROW  = loc(f(              N_TMSSROW))
                     P_TMMDROW  = loc(f(              N_TMMDROW))
                     P_TMOCROW  = loc(f(              N_TMOCROW))
                     P_TMBCROW  = loc(f(              N_TMBCROW))
                     P_TMSPROW  = loc(f(              N_TMSPROW))
                     P_SNSSROW  = loc(f(              N_SNSSROW))
                     P_SNMDROW  = loc(f(              N_SNMDROW))
                     P_SNIAROW  = loc(f(              N_SNIAROW))
                     P_SMSSROW  = loc(f(              N_SMSSROW))
                     P_SMMDROW  = loc(f(              N_SMMDROW))
                     P_SMOCROW  = loc(f(              N_SMOCROW))
                     P_SMBCROW  = loc(f(              N_SMBCROW))
                     P_SMSPROW  = loc(f(              N_SMSPROW))
                     P_SIWHROW  = loc(f(              N_SIWHROW))
                     P_SEWHROW  = loc(f(              N_SEWHROW))
#endif
#endif
#if defined xtrals
!      REAL MLTIROW,MLTSROW
                      P_AGGROW  = loc(f(               N_AGGROW))
                      P_AUTROW  = loc(f(               N_AUTROW))
                      P_CNDROW  = loc(f(               N_CNDROW))
                      P_DEPROW  = loc(f(               N_DEPROW))
                      P_EVPROW  = loc(f(               N_EVPROW))
                      P_FRHROW  = loc(f(               N_FRHROW))
                      P_FRKROW  = loc(f(               N_FRKROW))
                      P_FRSROW  = loc(f(               N_FRSROW))
                     P_MLTIROW  = loc(f(              N_MLTIROW))
                     P_MLTSROW  = loc(f(              N_MLTSROW))
                     P_RACLROW  = loc(f(              N_RACLROW))
                     P_RAINROW  = loc(f(              N_RAINROW))
                     P_SACIROW  = loc(f(              N_SACIROW))
                     P_SACLROW  = loc(f(              N_SACLROW))
                     P_SNOWROW  = loc(f(              N_SNOWROW))
                      P_SUBROW  = loc(f(               N_SUBROW))
                     P_SEDIROW  = loc(f(              N_SEDIROW))
                     P_RLIQROW  = loc(f(              N_RLIQROW))
                     P_RICEROW  = loc(f(              N_RICEROW))
                     P_RLNCROW  = loc(f(              N_RLNCROW))
                     P_CLIQROW  = loc(f(              N_CLIQROW))
                     P_CICEROW  = loc(f(              N_CICEROW))
                     P_RLIQROL  = loc(f(              N_RLIQROL))
                     P_RICEROL  = loc(f(              N_RICEROL))
                     P_RLNCROL  = loc(f(              N_RLNCROL))
                     P_CLIQROL  = loc(f(              N_CLIQROL))
                     P_CICEROL  = loc(f(              N_CICEROL))
!C
                     P_VAGGROW  = loc(f(              N_VAGGROW))
                     P_VAUTROW  = loc(f(              N_VAUTROW))
                     P_VCNDROW  = loc(f(              N_VCNDROW))
                     P_VDEPROW  = loc(f(              N_VDEPROW))
                     P_VEVPROW  = loc(f(              N_VEVPROW))
                     P_VFRHROW  = loc(f(              N_VFRHROW))
                     P_VFRKROW  = loc(f(              N_VFRKROW))
                     P_VFRSROW  = loc(f(              N_VFRSROW))
                     P_VMLIROW  = loc(f(              N_VMLIROW))
                     P_VMLSROW  = loc(f(              N_VMLSROW))
                     P_VRCLROW  = loc(f(              N_VRCLROW))
                     P_VSCIROW  = loc(f(              N_VSCIROW))
                     P_VSCLROW  = loc(f(              N_VSCLROW))
                     P_VSUBROW  = loc(f(              N_VSUBROW))
                    P_VSEDIROW  = loc(f(             N_VSEDIROW))
                    P_RELIQROW  = loc(f(             N_RELIQROW))
                    P_REICEROW  = loc(f(             N_REICEROW))
                   P_CLDLIQROW  = loc(f(            N_CLDLIQROW))
                   P_CLDICEROW  = loc(f(            N_CLDICEROW))
                    P_CTLNCROW  = loc(f(             N_CTLNCROW))
                    P_CLLNCROW  = loc(f(             N_CLLNCROW))
                    P_RELIQROL  = loc(f(             N_RELIQROL))
                    P_REICEROL  = loc(f(             N_REICEROL))
                   P_CLDLIQROL  = loc(f(            N_CLDLIQROL))
                   P_CLDICEROL  = loc(f(            N_CLDICEROL))
                    P_CTLNCROL  = loc(f(             N_CTLNCROL))
                    P_CLLNCROL  = loc(f(             N_CLLNCROL))
!
#endif
#if defined (aodpth)
!C
                     P_EXB1ROW  = loc(f(              N_EXB1ROW))
                     P_EXB2ROW  = loc(f(              N_EXB2ROW))
                     P_EXB3ROW  = loc(f(              N_EXB3ROW))
                     P_EXB4ROW  = loc(f(              N_EXB4ROW))
                     P_EXB5ROW  = loc(f(              N_EXB5ROW))
                     P_EXBTROW  = loc(f(              N_EXBTROW))
                     P_ODB1ROW  = loc(f(              N_ODB1ROW))
                     P_ODB2ROW  = loc(f(              N_ODB2ROW))
                     P_ODB3ROW  = loc(f(              N_ODB3ROW))
                     P_ODB4ROW  = loc(f(              N_ODB4ROW))
                     P_ODB5ROW  = loc(f(              N_ODB5ROW))
                     P_ODBTROW  = loc(f(              N_ODBTROW))
                     P_ODBVROW  = loc(f(              N_ODBVROW))
                     P_OFB1ROW  = loc(f(              N_OFB1ROW))
                     P_OFB2ROW  = loc(f(              N_OFB2ROW))
                     P_OFB3ROW  = loc(f(              N_OFB3ROW))
                     P_OFB4ROW  = loc(f(              N_OFB4ROW))
                     P_OFB5ROW  = loc(f(              N_OFB5ROW))
                     P_OFBTROW  = loc(f(              N_OFBTROW))
                     P_ABB1ROW  = loc(f(              N_ABB1ROW))
                     P_ABB2ROW  = loc(f(              N_ABB2ROW))
                     P_ABB3ROW  = loc(f(              N_ABB3ROW))
                     P_ABB4ROW  = loc(f(              N_ABB4ROW))
                     P_ABB5ROW  = loc(f(              N_ABB5ROW))
                     P_ABBTROW  = loc(f(              N_ABBTROW))
!C
                     P_EXB1ROL  = loc(f(              N_EXB1ROL))
                     P_EXB2ROL  = loc(f(              N_EXB2ROL))
                     P_EXB3ROL  = loc(f(              N_EXB3ROL))
                     P_EXB4ROL  = loc(f(              N_EXB4ROL))
                     P_EXB5ROL  = loc(f(              N_EXB5ROL))
                     P_EXBTROL  = loc(f(              N_EXBTROL))
                     P_ODB1ROL  = loc(f(              N_ODB1ROL))
                     P_ODB2ROL  = loc(f(              N_ODB2ROL))
                     P_ODB3ROL  = loc(f(              N_ODB3ROL))
                     P_ODB4ROL  = loc(f(              N_ODB4ROL))
                     P_ODB5ROL  = loc(f(              N_ODB5ROL))
                     P_ODBTROL  = loc(f(              N_ODBTROL))
                     P_ODBVROL  = loc(f(              N_ODBVROL))
                     P_OFB1ROL  = loc(f(              N_OFB1ROL))
                     P_OFB2ROL  = loc(f(              N_OFB2ROL))
                     P_OFB3ROL  = loc(f(              N_OFB3ROL))
                     P_OFB4ROL  = loc(f(              N_OFB4ROL))
                     P_OFB5ROL  = loc(f(              N_OFB5ROL))
                     P_OFBTROL  = loc(f(              N_OFBTROL))
                     P_ABB1ROL  = loc(f(              N_ABB1ROL))
                     P_ABB2ROL  = loc(f(              N_ABB2ROL))
                     P_ABB3ROL  = loc(f(              N_ABB3ROL))
                     P_ABB4ROL  = loc(f(              N_ABB4ROL))
                     P_ABB5ROL  = loc(f(              N_ABB5ROL))
                     P_ABBTROL  = loc(f(              N_ABBTROL))
!C
                     P_EXS1ROW  = loc(f(              N_EXS1ROW))
                     P_EXS2ROW  = loc(f(              N_EXS2ROW))
                     P_EXS3ROW  = loc(f(              N_EXS3ROW))
                     P_EXS4ROW  = loc(f(              N_EXS4ROW))
                     P_EXS5ROW  = loc(f(              N_EXS5ROW))
                     P_EXSTROW  = loc(f(              N_EXSTROW))
                     P_ODS1ROW  = loc(f(              N_ODS1ROW))
                     P_ODS2ROW  = loc(f(              N_ODS2ROW))
                     P_ODS3ROW  = loc(f(              N_ODS3ROW))
                     P_ODS4ROW  = loc(f(              N_ODS4ROW))
                     P_ODS5ROW  = loc(f(              N_ODS5ROW))
                     P_ODSTROW  = loc(f(              N_ODSTROW))
                     P_ODSVROW  = loc(f(              N_ODSVROW))
                     P_OFS1ROW  = loc(f(              N_OFS1ROW))
                     P_OFS2ROW  = loc(f(              N_OFS2ROW))
                     P_OFS3ROW  = loc(f(              N_OFS3ROW))
                     P_OFS4ROW  = loc(f(              N_OFS4ROW))
                     P_OFS5ROW  = loc(f(              N_OFS5ROW))
                     P_OFSTROW  = loc(f(              N_OFSTROW))
                     P_ABS1ROW  = loc(f(              N_ABS1ROW))
                     P_ABS2ROW  = loc(f(              N_ABS2ROW))
                     P_ABS3ROW  = loc(f(              N_ABS3ROW))
                     P_ABS4ROW  = loc(f(              N_ABS4ROW))
                     P_ABS5ROW  = loc(f(              N_ABS5ROW))
                     P_ABSTROW  = loc(f(              N_ABSTROW))
!C
                     P_EXS1ROL  = loc(f(              N_EXS1ROL))
                     P_EXS2ROL  = loc(f(              N_EXS2ROL))
                     P_EXS3ROL  = loc(f(              N_EXS3ROL))
                     P_EXS4ROL  = loc(f(              N_EXS4ROL))
                     P_EXS5ROL  = loc(f(              N_EXS5ROL))
                     P_EXSTROL  = loc(f(              N_EXSTROL))
                     P_ODS1ROL  = loc(f(              N_ODS1ROL))
                     P_ODS2ROL  = loc(f(              N_ODS2ROL))
                     P_ODS3ROL  = loc(f(              N_ODS3ROL))
                     P_ODS4ROL  = loc(f(              N_ODS4ROL))
                     P_ODS5ROL  = loc(f(              N_ODS5ROL))
                     P_ODSTROL  = loc(f(              N_ODSTROL))
                     P_ODSVROL  = loc(f(              N_ODSVROL))
                     P_OFS1ROL  = loc(f(              N_OFS1ROL))
                     P_OFS2ROL  = loc(f(              N_OFS2ROL))
                     P_OFS3ROL  = loc(f(              N_OFS3ROL))
                     P_OFS4ROL  = loc(f(              N_OFS4ROL))
                     P_OFS5ROL  = loc(f(              N_OFS5ROL))
                     P_OFSTROL  = loc(f(              N_OFSTROL))
                     P_ABS1ROL  = loc(f(              N_ABS1ROL))
                     P_ABS2ROL  = loc(f(              N_ABS2ROL))
                     P_ABS3ROL  = loc(f(              N_ABS3ROL))
                     P_ABS4ROL  = loc(f(              N_ABS4ROL))
                     P_ABS5ROL  = loc(f(              N_ABS5ROL))
                     P_ABSTROL  = loc(f(              N_ABSTROL))
!C
#endif
#if defined use_cosp
!! COSP INPUT
                     P_RMIXROW  = loc(f(              N_RMIXROW))
                     P_SMIXROW  = loc(f(              N_SMIXROW))
                     P_RREFROW  = loc(f(              N_RREFROW))
                     P_SREFROW  = loc(f(              N_SREFROW))
#endif
#if defined (xtradust)
                     P_DUWDROW  = loc(f(              N_DUWDROW))
                     P_DUSTROW  = loc(f(              N_DUSTROW))
                     P_DUTHROW  = loc(f(              N_DUTHROW))
                     P_USMKROW  = loc(f(              N_USMKROW))
                     P_FALLROW  = loc(f(              N_FALLROW))
                     P_FA10ROW  = loc(f(              N_FA10ROW))
                      P_FA2ROW  = loc(f(               N_FA2ROW))
                      P_FA1ROW  = loc(f(               N_FA1ROW))
                     P_GUSTROW  = loc(f(              N_GUSTROW))
                     P_ZSPDROW  = loc(f(              N_ZSPDROW))
                     P_VGFRROW  = loc(f(              N_VGFRROW))
                     P_SMFRROW  = loc(f(              N_SMFRROW))
#endif
#if defined x01
                      P_X01ROW  = loc(f(               N_X01ROW))
#endif
#if defined x02
                      P_X02ROW  = loc(f(               N_X02ROW))
#endif
#if defined x03
                      P_X03ROW  = loc(f(               N_X03ROW))
#endif
#if defined x04
                      P_X04ROW  = loc(f(               N_X04ROW))
#endif
#if defined x05
                      P_X05ROW  = loc(f(               N_X05ROW))
#endif
#if defined x06
                      P_X06ROW  = loc(f(               N_X06ROW))
#endif
#if defined x07
                      P_X07ROW  = loc(f(               N_X07ROW))
#endif
#if defined x08
                      P_X08ROW  = loc(f(               N_X08ROW))
#endif
#if defined x09
                      P_X09ROW  = loc(f(               N_X09ROW))
#endif

      return
      end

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
