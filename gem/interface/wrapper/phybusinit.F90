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
!
      Subroutine phybusinit (n,nk)
        use phy_options
        use phybus
        use psizes_19
      implicit none
#include <arch_specific.hf>
      Integer n,nk

!#include "psizes_18.cdk"
!#include "isizes.cdk"

        character*4 :: C_IM_NBS,C_NBS,C_IM,C_IGND,C_LEVOZ,C_LEVOZC,C_NTRAC,C_LEVWF,  &
                       C_LEVAIR,C_NTLD,C_NTLD_ICAN,C_NTLD_ICANP1,C_NTLD_IGND,C_NTLD_4,C_2_NTRAC,  &
                       C_NTLD_ICAN_IGND,C_NTLD_ICTEM_IGND,C_NTLD_ICTEM,N_NK
          
              
        character*4 :: C_4, C_2, C_NLKLM, C_NTLD_2, C_NTLD_ICTEMP1,  &
                       C_ILEVP2, C_ILEVP2_NRFP, C_NRFP, C_KEXTT,     &
                       C_KEXTT_NRMFLD, C_NRMFLD, C_ISAINTT,          &
                       C_ISAINTT_NRMFLD, C_ISAINTT_KINTT,            &
                       C_ISAINTT_KINTT_NRMFLD, C_ISDNUM,            &
                       C_ISDIAG, C_ISDUST,C_ICTEM


        write(C_IGND,'(i4)') ignd
        write(C_NBS,'(i4)') nbs
        write(C_NTLD,'(i4)') NTLD
        write(C_NTLD_4,'(i4)') NTLD*4
        write(C_NTLD_2,'(i4)') NTLD*2
        write(C_IM,'(i4)') IM
        write(C_IM_NBS,'(i4)') IM*nbs
        write(C_NTLD_ICAN,'(i4)') NTLD*ican
        write(C_NTLD_ICANP1,'(i4)') NTLD*(ican+1)
        write(C_NTLD_IGND,'(i4)') NTLD*ignd
        write(C_LEVOZ,'(i4)') levoz
        write(C_LEVOZC,'(i4)') levozc
        write(C_NTRAC,'(i4)') ntrac
        write(C_2_NTRAC,'(i4)') ntrac*2
        write(C_LEVWF,'(i4)') levwf
        write(C_LEVAIR,'(i4)') levair
        write(C_NTLD_ICAN_IGND,'(i4)') NTLD*ican*ignd
        write(C_NTLD_ICTEM_IGND,'(i4)') NTLD*ictem*ignd
        write(C_NTLD_ICTEM,'(i4)') NTLD*ictem
        write(C_NTLD_ICTEMP1,'(i4)') NTLD*ictemp1
        write(C_ICTEM,'(i4)') ictem
        write(N_NK,'(i4)') nk
        write(C_NLKLM,'(i4)') NLKLM
        write(C_ILEVP2,'(i4)') ilev+2
        C_4="   4"
        C_2="   2"


        call gesdict (n, nk,              N_ALMCROW , 'VN=             N_ALMCROW ;ON=ALMC ;VD=                                                ALMCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ALMXROW , 'VN=             N_ALMXROW ;ON=ALMX ;VD=                                                ALMXROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CICROW , 'VN=              N_CICROW ;ON= CIC ;VD=                                                   CICROW  Cloud ice [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLCVROW , 'VN=             N_CLCVROW ;ON=CLCV ;VD=                             CLCVROW  Deep convection cloud fraction [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLDROW , 'VN=              N_CLDROW ;ON= CLD ;VD=                                              CLDROW  Cloud fraction [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLWROW , 'VN=              N_CLWROW ;ON= CLW ;VD=                                          CLWROW  Cloud liquid water [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSALROL , 'VN=             N_CSALROL ;ON=CA34 ;VD=                                                CSALROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSALROT , 'VN=             N_CSALROT ;ON=CA35 ;VD=                                                CSALROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CVARROW , 'VN=             N_CVARROW ;ON=CVAR ;VD=                                             CVARROW  Cloud variance [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVMCROW , 'VN=             N_CVMCROW ;ON=CM37 ;VD=                                                CVMCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVSGROW , 'VN=             N_CVSGROW ;ON=CS38 ;VD=                                                CVSGROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_H2O2ROL , 'VN=             N_H2O2ROL ;ON=HO39 ;VD=                                                H2O2ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_H2O2ROW , 'VN=             N_H2O2ROW ;ON=H2O2 ;VD=                                    H2O2ROW  H2O2 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HNO3ROL , 'VN=             N_HNO3ROL ;ON=HO41 ;VD=                                                HNO3ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HNO3ROW , 'VN=             N_HNO3ROW ;ON=HNO3 ;VD=                                    HNO3ROW  HNO3 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HRLROW , 'VN=              N_HRLROW ;ON=HRLR ;VD=                                                 HRLROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HRSROW , 'VN=              N_HRSROW ;ON=HRSR ;VD=                                                 HRSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HRLCROW , 'VN=             N_HRLCROW ;ON=HLCR ;VD=                                                HRLCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HRSCROW , 'VN=             N_HRSCROW ;ON=HSCR ;VD=                                                HRSCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NH3ROL , 'VN=              N_NH3ROL ;ON=N347 ;VD=                                                 NH3ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NH3ROW , 'VN=              N_NH3ROW ;ON= NH3 ;VD=                                      NH3ROW  NH3 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NH4ROL , 'VN=              N_NH4ROL ;ON=N449 ;VD=                                                 NH4ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NH4ROW , 'VN=              N_NH4ROW ;ON= NH4 ;VD=                                      NH4ROW  NH4 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NO3ROL , 'VN=              N_NO3ROL ;ON=N351 ;VD=                                                 NO3ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NO3ROW , 'VN=              N_NO3ROW ;ON= NO3 ;VD=                                      NO3ROW  NO3 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_O3ROL , 'VN=               N_O3ROL ;ON=OR53 ;VD=                                                  O3ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_O3ROW , 'VN=               N_O3ROW ;ON=  O3 ;VD=                                        O3ROW  O3 Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk, N_O3CROL , 'VN= N_O3CROL ;ON=OC55 ;VD= O3CROL  Description [units] ;VS=row*'//C_LEVOZC//' ;VB=p1 ; IN=O3CL ' )
!
        call gesdict (n, nk,               N_O3CROW , 'VN=              N_O3CROW ;ON=OC56 ;VD=                                                 O3CROW  Description [units] ;VS=row*'//                C_LEVOZC//' ;VB=p1' )
!
        call gesdict (n, nk,                N_OHROL , 'VN=               N_OHROL ;ON=OR57 ;VD=                                                  OHROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_OHROW , 'VN=               N_OHROW ;ON=  OH ;VD=                                        OHROW  OH Concentration [m3/m3(VMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OMETROW , 'VN=             N_OMETROW ;ON=OMET ;VD=                        OMETROW  Vertical velocity (positive downwards) [Pa] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_OZROL , 'VN=               N_OZROL ;ON=OR60 ;VD=                                                  OZROL  Description [units] ;VS=row*'//                 C_LEVOZ//' ;VB=p1' )
!
        call gesdict (n, nk,                N_OZROW , 'VN=               N_OZROW ;ON=OR61 ;VD=                                                  OZROW  Description [units] ;VS=row*'//                 C_LEVOZ//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QWF0ROL , 'VN=             N_QWF0ROL ;ON=QWF0 ;VD= QWF0ROL  Absolute value of moisture physics tendencies at time T0 [(Kg/Kg)/ ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QWFMROL , 'VN=             N_QWFMROL ;ON=QWFM ;VD= QWFMROL  Absolute value of moisture physics tendencies at time T-1 [(Kg/Kg) ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_RHROW , 'VN=               N_RHROW ;ON=  RH ;VD=                                                RHROW  Relative humidity [?] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SALBROL , 'VN=             N_SALBROL ;ON=SALB ;VD=                            SALBROL  SW band-specific surface albedo [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SALBROT , 'VN=             N_SALBROT ;ON=SL66 ;VD=                                                SALBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SCDNROW , 'VN=             N_SCDNROW ;ON=SCDN ;VD=          SCDNROW  Shallow cumulus cloud droplet number concentration [1/m3] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SCLFROW , 'VN=             N_SCLFROW ;ON=SCLF ;VD=                             SCLFROW  Shallow cumulus cloud fraction [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLWCROW , 'VN=             N_SLWCROW ;ON=SW69 ;VD=                                                SLWCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SO4CROL , 'VN=             N_SO4CROL ;ON=S470 ;VD=                                                SO4CROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SO4CROW , 'VN=             N_SO4CROW ;ON=SO4C ;VD=                                          SO4CROW  Sulphate MMR [Kg/Kg(MMR)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TACNROW , 'VN=             N_TACNROW ;ON=TACN ;VD=                                        TACNROW  Cloud optical depth [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBNDROL , 'VN=             N_TBNDROL ;ON=TN73 ;VD=                                                TBNDROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBNDROW , 'VN=             N_TBNDROW ;ON=TBND ;VD=                                                TBNDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EA55ROL , 'VN=             N_EA55ROL ;ON=E575 ;VD=                                                EA55ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EA55ROW , 'VN=             N_EA55ROW ;ON=EA55 ;VD=                                                EA55ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WRKAROL , 'VN=             N_WRKAROL ;ON=WK77 ;VD=                                                WRKAROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_WRKBROL , 'VN=             N_WRKBROL ;ON=WK78 ;VD=                                                WRKBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZDETROW , 'VN=             N_ZDETROW ;ON=ZDET ;VD=                  ZDETROW  Convective liquid cloud water detrainment [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SFRCROL , 'VN=             N_SFRCROL ;ON=   L ;VD=                                                SFRCROL  Description [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ALTIROW , 'VN=             N_ALTIROW ;ON=ALTI ;VD=                                                ALTIROW  Description [units] ;VS=sls                                ;VB=p1' )
!C
!C     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
!C     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
!C
!
        call gesdict (n, nk,              N_FTOXROW , 'VN=             N_FTOXROW ;ON=FTOX ;VD=                                                FTOXROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FTOYROW , 'VN=             N_FTOYROW ;ON=FTOY ;VD=                                                FTOYROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TDOXROW , 'VN=             N_TDOXROW ;ON=TDOX ;VD=                                                TDOXROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TDOYROW , 'VN=             N_TDOYROW ;ON=TDOY ;VD=                                                TDOYROW  Description [units] ;VS=sls                                ;VB=p1' )
!C
!C     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
!C     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
!C     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
!C
!
        call gesdict (n, nk,              N_PHIEROW , 'VN=             N_PHIEROW ;ON=PI95 ;VD=                                                PHIEROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_ALPHROW , 'VN=             N_ALPHROW ;ON=AP97 ;VD=                                                ALPHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGIROL , 'VN=             N_BEGIROL ;ON=BEGI ;VD= BEGIROL  Net energy flux through bottom of atmosphere over seaice tile [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGKROL , 'VN=             N_BEGKROL ;ON=BEGK ;VD= BEGKROL  Net energy flux through bottom of atmosphere over unresolved lake  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGLROL , 'VN=             N_BEGLROL ;ON=BEGL ;VD= BEGLROL  Net energy flux through bottom of atmosphere over land tiles [W/m2 ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGOROL , 'VN=             N_BEGOROL ;ON=BEGO ;VD= BEGOROL  Net energy flux through bottom of atmosphere over open ocean tile  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BEGROL , 'VN=              N_BEGROL ;ON= BEG ;VD=                 BEGROL  Net energy flux through bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGIROL , 'VN=             N_BWGIROL ;ON=BWGI ;VD= BWGIROL  Net fresh water flux through bottom of atmosphere over seaice tile ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGKROL , 'VN=             N_BWGKROL ;ON=BWGK ;VD= BWGKROL  Net fresh water flux through bottom of atmosphere over unresolved  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGLROL , 'VN=             N_BWGLROL ;ON=BWGL ;VD= BWGLROL  Net fresh water flux through bottom of atmosphere over land tiles  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGOROL , 'VN=             N_BWGOROL ;ON=BWGO ;VD= BWGOROL  Net fresh water flux through bottom of atmosphere over open ocean  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BWGROL , 'VN=              N_BWGROL ;ON= BWG ;VD=     BWGROL  Net fresh water flux through bottom of atmosphere [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CBMFROL , 'VN=             N_CBMFROL ;ON=CBML ;VD=                                      CBMFROL  Cloud base mass flux [Mb/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CHFXROW , 'VN=             N_CHFXROW ;ON=CHFX ;VD=              CHFXROW  Liquid water static energy at cloud base [J/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICTROW , 'VN=             N_CICTROW ;ON=CICT ;VD=                                             CICTROW  Ice water path [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLBROL , 'VN=              N_CLBROL ;ON=CLBL ;VD=    CLBROL  Instantaneous net clear- sky longwave flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLBROT , 'VN=              N_CLBROT ;ON=CB12 ;VD=                                                 CLBROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDTROW , 'VN=             N_CLDTROW ;ON=CLDT ;VD=                                       CLDTROW  Total cloud fraction [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDOROL , 'VN=             N_CLDOROL ;ON=CD14 ;VD=                                                CLDOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDOROW , 'VN=             N_CLDOROW ;ON=CLDO ;VD=                                                CLDOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDAROL , 'VN=             N_CLDAROL ;ON=CD16 ;VD=                                                CLDAROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDAROW , 'VN=             N_CLDAROW ;ON=CLDA ;VD=                                                CLDAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLWTROW , 'VN=             N_CLWTROW ;ON=CLWT ;VD=                                          CLWTROW  Liquid water path [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CQFXROW , 'VN=             N_CQFXROW ;ON=CQFX ;VD=               CQFXROW  Total water flux at cumulus cloud base [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSBROL , 'VN=              N_CSBROL ;ON=CSBL ;VD=       CSBROL  Instantaneous net clear- sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSBROT , 'VN=              N_CSBROT ;ON=CB21 ;VD=                                                 CSBROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSDROL , 'VN=              N_CSDROL ;ON=CSDL ;VD=    CSDROL  Instantaneous direct clear- sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSDROT , 'VN=              N_CSDROT ;ON=CD23 ;VD=                                                 CSDROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSFROL , 'VN=              N_CSFROL ;ON=CSFL ;VD=   CSFROL  Instantaneous diffuse clear- sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSFROT , 'VN=              N_CSFROT ;ON=CF25 ;VD=                                                 CSFROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSZROL , 'VN=              N_CSZROL ;ON=CSZL ;VD=                        CSZROL  Instantaneous cosine of zenith angle [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DELTROW , 'VN=             N_DELTROW ;ON=DL27 ;VD=                                                DELTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMSOROL , 'VN=             N_DMSOROL ;ON=DS28 ;VD=                                                DMSOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMSOROW , 'VN=             N_DMSOROW ;ON=DMSO ;VD=                        DMSOROW  Oceanic DMS concentrations (Kettle) [Kg/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDMSROL , 'VN=             N_EDMSROL ;ON=EM30 ;VD=                                                EDMSROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDMSROW , 'VN=             N_EDMSROW ;ON=EDMS ;VD=                                    EDMSROW  DMS land Emission [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EMISROW , 'VN=             N_EMISROW ;ON=EI32 ;VD=                                                EMISROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EMISROT , 'VN=             N_EMISROT ;ON=EI33 ;VD=                                                EMISROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_ENVROW , 'VN=              N_ENVROW ;ON=EV34 ;VD=                                                 ENVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FDLCROW , 'VN=             N_FDLCROW ;ON=FDLC ;VD=                                                FDLCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FDLCROT , 'VN=             N_FDLCROT ;ON=FL36 ;VD=                                                FDLCROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROT , 'VN=              N_FDLROT ;ON=FL37 ;VD=                                                 FDLROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROW , 'VN=              N_FDLROW ;ON= FDL ;VD=               FDLROW  Incident longwave downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAMROL , 'VN=             N_FLAMROL ;ON=FA39 ;VD=                                                FLAMROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAMROW , 'VN=             N_FLAMROW ;ON=FLAM ;VD=                                                FLAMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLANROW , 'VN=             N_FLANROW ;ON=FLAN ;VD=                                                FLANROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLANROL , 'VN=             N_FLANROL ;ON=FA42 ;VD=                                                FLANROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGCROW , 'VN=             N_FLGCROW ;ON=FLGC ;VD=                  FLGCROW  Net clear-sky longwave flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROW , 'VN=              N_FLGROW ;ON= FLG ;VD=                    FLGROW  Net longwave downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROT , 'VN=              N_FLGROT ;ON=FG45 ;VD=                                                 FLGROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLKRROW , 'VN=             N_FLKRROW ;ON=FLKR ;VD=                                                FLKRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLKUROW , 'VN=             N_FLKUROW ;ON=FLKU ;VD=                                                FLKUROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLNDROW , 'VN=             N_FLNDROW ;ON=FLND ;VD=                                                FLNDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSAMROL , 'VN=             N_FSAMROL ;ON=FA49 ;VD=                                                FSAMROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSAMROW , 'VN=             N_FSAMROW ;ON=FSAM ;VD=                                                FSAMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSANROW , 'VN=             N_FSANROW ;ON=FSAN ;VD=                                                FSANROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSANROL , 'VN=             N_FSANROL ;ON=FA52 ;VD=                                                FSANROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDCROW , 'VN=             N_FSDCROW ;ON=FSDC ;VD=                                                FSDCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROL , 'VN=              N_FSDROL ;ON=FSDL ;VD=      FSDROL  Instantaneous direct solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROT , 'VN=              N_FSDROT ;ON=FD55 ;VD=                                                 FSDROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROW , 'VN=              N_FSDROW ;ON= FSD ;VD=                    FSDROW  Direct solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSFROL , 'VN=              N_FSFROL ;ON=FF57 ;VD=                                                 FSFROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSFROT , 'VN=              N_FSFROT ;ON=FF58 ;VD=                                                 FSFROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGCROW , 'VN=             N_FSGCROW ;ON=FSGC ;VD=                     FSGCROW  Net clear-sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGIROL , 'VN=             N_FSGIROL ;ON=FG60 ;VD=                                                FSGIROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGOROL , 'VN=             N_FSGOROL ;ON=FG61 ;VD=                                                FSGOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROT , 'VN=              N_FSGROT ;ON=FG62 ;VD=                                                 FSGROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROW , 'VN=              N_FSGROW ;ON= FSG ;VD=                  FSGROW  Absorbed solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSIROL , 'VN=              N_FSIROL ;ON=FSIL ;VD=     FSIROL  Instantaneous near-IR solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSIROT , 'VN=              N_FSIROT ;ON=FI65 ;VD=                                                 FSIROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSLOROL , 'VN=             N_FSLOROL ;ON=FSLR ;VD=                                                FSLOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSLOROW , 'VN=             N_FSLOROW ;ON=FSLO ;VD= FSLOROW  Instantaneous solar flux at TOA in ?overlap? region between s/w an ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSOROW , 'VN=              N_FSOROW ;ON= FSO ;VD=                                   FSOROW  Incident solar flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSRROW , 'VN=              N_FSRROW ;ON= FSR ;VD=                                                 FSRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSRCROW , 'VN=             N_FSRCROW ;ON=FSRC ;VD=                                                FSRCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSCROW , 'VN=             N_FSSCROW ;ON=FSSC ;VD=                                                FSSCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSSROW , 'VN=              N_FSSROW ;ON= FSS ;VD=                  FSSROW  Incident solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROL , 'VN=              N_FSVROL ;ON=FSVL ;VD=     FSVROL  Instantaneous visible solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROW , 'VN=              N_FSVROW ;ON= FSV ;VD=          FSVROW  Incident visible solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROT , 'VN=              N_FSVROT ;ON=FV75 ;VD=                                                 FSVROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDBROL , 'VN=             N_FSDBROL ;ON=FD76 ;VD=                                                FSDBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDBROT , 'VN=             N_FSDBROT ;ON=FD77 ;VD=                                                FSDBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSFBROL , 'VN=             N_FSFBROL ;ON=FF78 ;VD=                                                FSFBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSFBROT , 'VN=             N_FSFBROT ;ON=FF79 ;VD=                                                FSFBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSDBROL , 'VN=             N_CSDBROL ;ON=CD80 ;VD=                                                CSDBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSDBROT , 'VN=             N_CSDBROT ;ON=CD81 ;VD=                                                CSDBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSFBROL , 'VN=             N_CSFBROL ;ON=CF82 ;VD=                                                CSFBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSFBROT , 'VN=             N_CSFBROT ;ON=CF83 ;VD=                                                CSFBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSBROL , 'VN=             N_FSSBROL ;ON=FS84 ;VD=                                                FSSBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSBROT , 'VN=             N_FSSBROT ;ON=FS85 ;VD=                                                FSSBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSCBROL , 'VN=            N_FSSCBROL ;ON=FS86 ;VD=                                               FSSCBROL  Description [units] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSCBROT , 'VN=            N_FSSCBROT ;ON=FS87 ;VD=                                               FSSCBROT  Description [units] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,               N_GAMROW , 'VN=              N_GAMROW ;ON=GM88 ;VD=                                                 GAMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GICNROW , 'VN=             N_GICNROW ;ON=GICN ;VD=                                                GICNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_GTAROW , 'VN=              N_GTAROW ;ON= GTA ;VD=                           GTAROW  Diurnally-averaged ground temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROW , 'VN=               N_GTROW ;ON=  GT ;VD=                               GTROW  Ground temperature (current month) [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROT , 'VN=               N_GTROT ;ON= GTT ;VD=                                                  GTROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROX , 'VN=               N_GTROX ;ON=GR93 ;VD=                                                  GTROX  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_HFLROW , 'VN=              N_HFLROW ;ON= HFL ;VD=      HFLROW  Latent heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HFSROW , 'VN=              N_HFSROW ;ON= HFS ;VD=    HFSROW  Sensible heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HSEAROL , 'VN=             N_HSEAROL ;ON=HE96 ;VD=                                                HSEAROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSGROL , 'VN=             N_OFSGROL ;ON=OS97 ;VD=                                                OFSGROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_OLRROW , 'VN=              N_OLRROW ;ON= OLR ;VD=                                                 OLRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OLRCROW , 'VN=             N_OLRCROW ;ON=OLRC ;VD=                                                OLRCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PARROL , 'VN=              N_PARROL ;ON= PAR ;VD= PARROL  Instantaneous clear- sky solar flux in photosynthetic sub-band at t ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PARROT , 'VN=              N_PARROT ;ON=PR01 ;VD=                                                 PARROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PBLHROW , 'VN=             N_PBLHROW ;ON=PBLH ;VD=                        PBLHROW  Height of planetary boundary layer [metres] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PBLTROW , 'VN=             N_PBLTROW ;ON=PBLT ;VD=                PBLTROW  Top of planetary boundary layer level index [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCHFROW , 'VN=             N_PCHFROW ;ON=PCHF ;VD= PCHFROW  Higher saving frequency convective precipitation rate [Kg/(m2-sec) ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPCROW , 'VN=             N_PCPCROW ;ON=PCPC ;VD=                   PCPCROW  Deep convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PCPROW , 'VN=              N_PCPROW ;ON= PCP ;VD=                              PCPROW  Total precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPSROW , 'VN=             N_PCPSROW ;ON=PCPS ;VD=                PCPSROW  Shallow convection precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PHISROW , 'VN=             N_PHISROW ;ON=PI08 ;VD=                                                PHISROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PLHFROW , 'VN=             N_PLHFROW ;ON=PLHF ;VD= PLHFROW  Higher saving frequency large-scale precipitation rate [Kg/(m2-sec ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PMSLROL , 'VN=             N_PMSLROL ;ON=PS10 ;VD=                                                PMSLROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PSAROW , 'VN=              N_PSAROW ;ON= PSA ;VD=                                               PSAROW  Surface pressure [mb] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PSHFROW , 'VN=             N_PSHFROW ;ON=PSHF ;VD=                                                PSHFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PSIROW , 'VN=              N_PSIROW ;ON=PI13 ;VD=                                                 PSIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PWATROM , 'VN=             N_PWATROM ;ON= PWM ;VD=                                         PWATROM  Monthly-saved PWAT [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PWATROW , 'VN=             N_PWATROW ;ON=PWAT ;VD=                              PWATROW  Atmosphere precipitable water [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFSROW , 'VN=              N_QFSROW ;ON= QFS ;VD=  QFSROW  Moisture flux from surface into bottom of atmosphere [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSLROL , 'VN=             N_QFSLROL ;ON=QFSL ;VD=                                                QFSLROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSOROL , 'VN=             N_QFSOROL ;ON=QFSO ;VD=                                                QFSOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFXROW , 'VN=              N_QFXROW ;ON= QFX ;VD=        QFXROW  Moisture surface flux (positive downward) [(Kg/Kg)  (m/sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPFROM , 'VN=             N_QTPFROM ;ON= QFM ;VD=             QTPFROM  Monthly-saved vertically-integrated QTPF [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPHROM , 'VN=             N_QTPHROM ;ON= QHM ;VD=             QTPHROM  Monthly-saved vertically-integrated QTPH [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPTROM , 'VN=             N_QTPTROM ;ON=QP22 ;VD=                                                QTPTROM  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RAINSROL , 'VN=            N_RAINSROL ;ON=RI23 ;VD=                                               RAINSROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SICNROW , 'VN=             N_SICNROW ;ON=SICN ;VD=                      SICNROW  Sea-ice concentration (current month) [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SICROW , 'VN=              N_SICROW ;ON= SIC ;VD=                                SICROW  Sea-ice mass (current month) [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SIGXROW , 'VN=             N_SIGXROW ;ON=SG26 ;VD=                                                SIGXROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMROL , 'VN=             N_SLIMROL ;ON=SI27 ;VD=                                                SLIMROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRLW , 'VN=             N_SLIMRLW ;ON=SI28 ;VD=                                                SLIMRLW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRSH , 'VN=             N_SLIMRSH ;ON=SI29 ;VD=                                                SLIMRSH  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRLH , 'VN=             N_SLIMRLH ;ON=SI30 ;VD=                                                SLIMRLH  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SNOROW , 'VN=              N_SNOROW ;ON= SNO ;VD= SNOROW  Snow depth (water equivalent) (SK: should it be Snow mass?) [Kg/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SNOROT , 'VN=              N_SNOROT ;ON=SNOT ;VD=                                                 SNOROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_SNOWSROL , 'VN=            N_SNOWSROL ;ON=SO33 ;VD=                                               SNOWSROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SQROW , 'VN=               N_SQROW ;ON=  SQ ;VD=                          SQROW  Screen level (2m) specific humidity [Kg/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SRHROW , 'VN=              N_SRHROW ;ON= SRH ;VD=                                                 SRHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SRHNROW , 'VN=             N_SRHNROW ;ON=SRHN ;VD=                                                SRHNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SRHXROW , 'VN=             N_SRHXROW ;ON=SRHX ;VD=                                                SRHXROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_STMNROW , 'VN=             N_STMNROW ;ON=STMN ;VD=                     STMNROW  Daily minimum screen level (2m) temperaure [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_STMXROW , 'VN=             N_STMXROW ;ON=STMX ;VD=                   STMXROW  Daily maximum screen- level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_STROW , 'VN=               N_STROW ;ON= STL ;VD=                                    STROW  Screen level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SUROW , 'VN=               N_SUROW ;ON= SUL ;VD=                            SUROW  Anemometer-level (10m) zonal wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SVROW , 'VN=               N_SVROW ;ON= SVL ;VD=                       SVROW  Anemometer-level (10m) meridional wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWAROW , 'VN=              N_SWAROW ;ON= SWA ;VD=                                                 SWAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWAROL , 'VN=              N_SWAROL ;ON=SA44 ;VD=                                                 SWAROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWXROW , 'VN=              N_SWXROW ;ON= SWX ;VD=                                                 SWXROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SWXUROW , 'VN=             N_SWXUROW ;ON=SWXU ;VD=                                                SWXUROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SWXVROW , 'VN=             N_SWXVROW ;ON=SWXV ;VD=                                                SWXVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCVROW , 'VN=              N_TCVROW ;ON= TCV ;VD=                               TCVROW  Top of convection level index [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TFXROW , 'VN=              N_TFXROW ;ON= TFX ;VD=                 TFXROW  Temperature surface flux (positive down) [K(m/sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_UFSROW , 'VN=              N_UFSROW ;ON= UFS ;VD=                                    UFSROW  Zonal surface wind stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_UFSROL , 'VN=              N_UFSROL ;ON=US51 ;VD=                                                 UFSROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UFSIROL , 'VN=             N_UFSIROL ;ON=UFSI ;VD=                  UFSIROL  Zonal surface wind stress over seaice tile [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UFSOROL , 'VN=             N_UFSOROL ;ON=UFSO ;VD=              UFSOROL  Zonal surface wind stress over open ocean tile [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_VFSROW , 'VN=              N_VFSROW ;ON= VFS ;VD=                               VFSROW  Meridional surface wind stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_VFSROL , 'VN=              N_VFSROL ;ON=VS55 ;VD=                                                 VFSROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFSIROL , 'VN=             N_VFSIROL ;ON=VFSI ;VD=            VFSIROL  Meridional surface wind stress over sea-ice tile [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFSOROL , 'VN=             N_VFSOROL ;ON=VFSO ;VD=         VFSOROL  Meridional surface wind stress over open ocean tile [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKMROW , 'VN=              N_RKMROW ;ON= RKM ;VD=                                 RKMROW  Momentum eddy diffusivities [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKHROW , 'VN=              N_RKHROW ;ON= RKH ;VD=                              RKHROW  Temperature eddy diffusivities [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKQROW , 'VN=              N_RKQROW ;ON= RKQ ;VD=                             RKQROW  Water vapour eddy diffusivities [units] ;VS=sls                                ;VB=p1' )
!
!C     INSTANTANEOUS VARIABLES FOR SAMPLING
!
!
        call gesdict (n, nk,                N_SWROL , 'VN=               N_SWROL ;ON= SWI ;VD=                                                   SWROL  Wind speed [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SRHROL , 'VN=              N_SRHROL ;ON=SRHI ;VD=                              SRHROL  Near-surface Relative Humidity [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PCPROL , 'VN=              N_PCPROL ;ON=PCPI ;VD=                                                PCPROL  Total precip [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPNROL , 'VN=             N_PCPNROL ;ON=PCNI ;VD=                                                PCPNROL  Snow precip [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPCROL , 'VN=             N_PCPCROL ;ON=PCCI ;VD=                                          PCPCROL  Convective precip [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSIROL , 'VN=             N_QFSIROL ;ON=QFSI ;VD=        QFSIROL  Evaporation including Sublimation and Transpiration [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFNROL , 'VN=              N_QFNROL ;ON=QFNI ;VD=                       QFNROL  Surface Snow and Ice Sublimation Flux [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVFROL , 'VN=             N_QFVFROL ;ON=QFVI ;VD=                                                QFVFROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,           N_UFSINSTROL , 'VN=          N_UFSINSTROL ;ON=UFS2 ;VD=                   UFSINSTROL  Surface Downward Eastward Wind Stress [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,           N_VFSINSTROL , 'VN=          N_VFSINSTROL ;ON=VFS2 ;VD=                  VFSINSTROL  Surface Downward Northward Wind Stress [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLIROL , 'VN=             N_HFLIROL ;ON=HFLI ;VD=                            HFLIROL  Surface Upward Latent Heat Flux [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSIROL , 'VN=             N_HFSIROL ;ON=HFSI ;VD=                          HFSIROL  Surface Upward Sensible Heat Flux [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROL , 'VN=              N_FDLROL ;ON=FDLL ;VD= FDLROL  Instantaneous downward longwave radiation received at the surface [ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROL , 'VN=              N_FLGROL ;ON=FLGI ;VD= FLGROL  Net Longwave Radiation (subtract from FDL to get upward flux) [unit ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSSROL , 'VN=              N_FSSROL ;ON=FSSI ;VD=                     FSSROL  Surface Downwelling Shortwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROL , 'VN=              N_FSGROL ;ON=FSGL ;VD=             FSGROL  Instantaneous solar flux absorbed at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSCROL , 'VN=             N_FSSCROL ;ON=FSCI ;VD=          FSSCROL  Surface Downwelling Clear-Sky Shortwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGCROL , 'VN=             N_FSGCROL ;ON=FGCI ;VD= FSGCROL  Surface Upwelling Clear-Sky Shortwave Radiation (subtract from FSS ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FDLCROL , 'VN=             N_FDLCROL ;ON=FLCI ;VD=           FDLCROL  Surface Downwelling Clear-Sky Longwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSOROL , 'VN=              N_FSOROL ;ON=FSOI ;VD=                            FSOROL  TOA Incident Shortwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSRROL , 'VN=              N_FSRROL ;ON=FSRI ;VD=              FSRROL  Top-of-Atmosphere Outgoing Shortwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_OLRROL , 'VN=              N_OLRROL ;ON=OLRI ;VD=                             OLRROL  TOA Outgoing Longwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OLRCROL , 'VN=             N_OLRCROL ;ON=OLCI ;VD=                  OLRCROL  TOA Outgoing Clear-Sky Longwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSRCROL , 'VN=             N_FSRCROL ;ON=FRCI ;VD=                 FSRCROL  TOA Outgoing Clear-Sky Shortwave Radiation [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PWATIROL , 'VN=            N_PWATIROL ;ON=PWTI ;VD=                                          PWATIROL  Water Vapor Path [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDTROL , 'VN=             N_CLDTROL ;ON=CLDL ;VD=                         CLDTROL  Instantaneous total cloud fraction [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLWTROL , 'VN=             N_CLWTROL ;ON=CLWI ;VD=                              CLWTROL  Condensed Water Path (liquid) [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICTROL , 'VN=             N_CICTROL ;ON=CICI ;VD=                                 CICTROL  Condensed Water Path (ice) [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BALTROL , 'VN=             N_BALTROL ;ON=BLTI ;VD=                BALTROL  Net Downward Radiative Flux at Top of Model [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PMSLIROL , 'VN=            N_PMSLIROL ;ON=PSMI ;VD=                                        PMSLIROL  Sea Level Pressure [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDCBROL , 'VN=             N_CDCBROL ;ON=CDCI ;VD=                 CDCBROL  Fraction of Time Convection Occurs in Cell [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSCBROL , 'VN=             N_CSCBROL ;ON=CSCI ;VD=                 CSCBROL  Fraction of Time Shallow Convection Occurs [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROL , 'VN=               N_GTROL ;ON= GTL ;VD=                                  GTROL  Ground temperature (next month) [K] ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,               N_TCDROL , 'VN=              N_TCDROL ;ON=TD98 ;VD=                               TCDROL  Pressure at top of convection [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BCDROL , 'VN=              N_BCDROL ;ON=BD99 ;VD=                            BCDROL  Pressure at bottom of convection [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_PSROL , 'VN=               N_PSROL ;ON=PR00 ;VD=                                             PSROL  Surface pressure [units] ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,                N_STROL , 'VN=               N_STROL ;ON=  ST ;VD=                                     STROL  Near surface temperature [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SUROL , 'VN=               N_SUROL ;ON=  SU ;VD=                                       SUROL  Near surface east wind [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SVROL , 'VN=               N_SVROL ;ON=  SV ;VD=                                      SVROL  Near surface north wind [units] ;VS=row                                ;VB=p1' )
!
!C INSTANTANEOUS 3D FIELDS
!
        call gesdict (n, nk,               N_DMCROL , 'VN=              N_DMCROL ;ON=DC07 ;VD=                                    DMCROL  Net convective mass flux [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TAROL , 'VN=               N_TAROL ;ON=TR08 ;VD=                                   TAROL  Temperature (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_UAROL , 'VN=               N_UAROL ;ON=UR09 ;VD=                                 UAROL  Eastward wind (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_VAROL , 'VN=               N_VAROL ;ON=VR10 ;VD=                                VAROL  Northward wind (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_QAROL , 'VN=               N_QAROL ;ON=QR11 ;VD=                             QAROL  Specific humidity (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_RHROL , 'VN=               N_RHROL ;ON=RR12 ;VD=                             RHROL  Relative humidity (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_ZGROL , 'VN=               N_ZGROL ;ON=ZR13 ;VD=                           ZGROL  Geopotential height (from physics) [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKHROL , 'VN=              N_RKHROL ;ON=RH14 ;VD=                            RKHROL  Eddy coefficient for temperature [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKMROL , 'VN=              N_RKMROL ;ON=RM15 ;VD=                               RKMROL  Eddy coefficient for momentum [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKQROL , 'VN=              N_RKQROL ;ON=RQ16 ;VD=                             RKQROL  Water vapour eddy diffusivities [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTLCROL , 'VN=             N_TTLCROL ;ON=TL17 ;VD=                                  TTLCROL  Clear-sky LW heating rate [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTSCROL , 'VN=             N_TTSCROL ;ON=TS18 ;VD=                                  TTSCROL  Clear-sky SW heating rate [units] ;VS=sls                                ;VB=p1' )
!
!
        call gesdict (n, nk,               N_TTPROL , 'VN=              N_TTPROL ;ON=TP20 ;VD=                     TTPROL  Temperature tendency from model physics [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPPROL , 'VN=             N_TTPPROL ;ON=TP21 ;VD=                                                TTPPROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPVROL , 'VN=             N_TTPVROL ;ON=TP22 ;VD=                                                TTPVROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPLROL , 'VN=             N_TTPLROL ;ON=TP23 ;VD=                       TTPLROL  Temperature tendency from LW heating [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPSROL , 'VN=             N_TTPSROL ;ON=TP24 ;VD=                       TTPSROL  Temperature tendency from SW heating [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPCROL , 'VN=             N_TTPCROL ;ON=TP25 ;VD=                       TTPCROL  Temperature tendency from convection [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPMROL , 'VN=             N_TTPMROL ;ON=TP26 ;VD=                       TTPMROL  Temperature tendency from convection [units] ;VS=sls                                ;VB=p1' )
!
!
        call gesdict (n, nk,              N_QTPCROL , 'VN=             N_QTPCROL ;ON=QP28 ;VD=                 QTPCROL  Specific humidity tendency from convection [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPMROL , 'VN=             N_QTPMROL ;ON=QP29 ;VD=                 QTPMROL  Specific humidity tendency from convection [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPPROL , 'VN=             N_QTPPROL ;ON=QP30 ;VD=                                                QTPPROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPVROL , 'VN=             N_QTPVROL ;ON=QP31 ;VD=                                                QTPVROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QTPROL , 'VN=              N_QTPROL ;ON=QP32 ;VD=               QTPROL  Specific humidity tendency from model physics [units] ;VS=sls                                ;VB=p1' )
!
!C
!C     * 3-HOUR SAVE FIELDS.
!C
!
        call gesdict (n, nk,            N_CLDT3HROW , 'VN=           N_CLDT3HROW ;ON=CL6T ;VD=                                              CLDT3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_HFL3HROW , 'VN=            N_HFL3HROW ;ON= H6L ;VD=                                               HFL3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_HFS3HROW , 'VN=            N_HFS3HROW ;ON= H6S ;VD=                                               HFS3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ROF3HROL , 'VN=            N_ROF3HROL ;ON= R6F ;VD=                                               ROF3HROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_WGL3HROW , 'VN=            N_WGL3HROW ;ON= W6L ;VD=                                               WGL3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_WGF3HROW , 'VN=            N_WGF3HROW ;ON= W6F ;VD=                                               WGF3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PCP3HROW , 'VN=            N_PCP3HROW ;ON= P6P ;VD=                                               PCP3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPC3HROW , 'VN=           N_PCPC3HROW ;ON=PC6C ;VD=                                              PCPC3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPL3HROW , 'VN=           N_PCPL3HROW ;ON=PC6L ;VD=                                              PCPL3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPS3HROW , 'VN=           N_PCPS3HROW ;ON=PC6S ;VD=                                              PCPS3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPN3HROW , 'VN=           N_PCPN3HROW ;ON=PC6N ;VD=                                              PCPN3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FDL3HROW , 'VN=            N_FDL3HROW ;ON= F6L ;VD=                                               FDL3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FDLC3HROW , 'VN=           N_FDLC3HROW ;ON=FD6C ;VD=                                              FDLC3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FLG3HROW , 'VN=            N_FLG3HROW ;ON= F6G ;VD=                                               FLG3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSS3HROW , 'VN=            N_FSS3HROW ;ON= F6S ;VD=                                               FSS3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSSC3HROW , 'VN=           N_FSSC3HROW ;ON=FS8C ;VD=                                              FSSC3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSD3HROW , 'VN=            N_FSD3HROW ;ON= F6D ;VD=                                               FSD3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSG3HROW , 'VN=            N_FSG3HROW ;ON= F7G ;VD=                                               FSG3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSGC3HROW , 'VN=           N_FSGC3HROW ;ON=FS5C ;VD=                                              FSGC3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SQ3HROW , 'VN=             N_SQ3HROW ;ON=  S6 ;VD=                                                SQ3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST3HROW , 'VN=             N_ST3HROW ;ON= ST6 ;VD=                                                ST3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SU3HROW , 'VN=             N_SU3HROW ;ON= SU6 ;VD=                                                SU3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SV3HROW , 'VN=             N_SV3HROW ;ON= SV6 ;VD=                                                SV3HROW  Description [units] ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,             N_OLR3HROW , 'VN=            N_OLR3HROW ;ON= O6R ;VD=                              OLR3HROW  All-sky outgoing thermal TOA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSR3HROW , 'VN=            N_FSR3HROW ;ON= F6R ;VD=                                FSR3HROW  All-sky outgoing solar TOA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_OLRC3HROW , 'VN=           N_OLRC3HROW ;ON=OL6C ;VD=                           OLRC3HROW  Clear-sky outgoing thermal TOA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSRC3HROW , 'VN=           N_FSRC3HROW ;ON=FS7C ;VD=                             FSRC3HROW  Clear-sky outgoing solar TOA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSO3HROW , 'VN=            N_FSO3HROW ;ON= F6O ;VD=                                     FSO3HROW  Incident solar at TOA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PWAT3HROW , 'VN=           N_PWAT3HROW ;ON=PW6T ;VD=                                       PWAT3HROW  Precipitable water [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLWT3HROW , 'VN=           N_CLWT3HROW ;ON=CL7T ;VD=     CLWT3HROW  Vertically integrated non-precipitating liquid water [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CICT3HROW , 'VN=           N_CICT3HROW ;ON=CI6T ;VD=        CICT3HROW  Vertically integrated non-precipitating ice water [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PMSL3HROW , 'VN=           N_PMSL3HROW ;ON=PM6L ;VD=                                       PMSL3HROW  Sea-level pressure [units] ;VS=row                                ;VB=p1' )
!
!C
!C     * OTHERS.
!C
!
        call gesdict (n, nk,             N_ISEEDROW , 'VN=            N_ISEEDROW ;ON=IE74 ;VD=                                               ISEEDROW  Description [units] ;VS=row*'//                     C_4//' ;VB=p1' )
!C
!C     * LAKES.
!C
!
        call gesdict (n, nk,              N_BLAKROW , 'VN=             N_BLAKROW ;ON=BLAK ;VD=                                                BLAKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HLAKROW , 'VN=             N_HLAKROW ;ON=HLAK ;VD=                                                HLAKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LDMXROW , 'VN=             N_LDMXROW ;ON=LDMX ;VD=                                                LDMXROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LLAKROW , 'VN=             N_LLAKROW ;ON=LLAK ;VD=                                                LLAKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LRIMROW , 'VN=             N_LRIMROW ;ON=LRIM ;VD=                                                LRIMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LRINROW , 'VN=             N_LRINROW ;ON=LRIN ;VD=                                                LRINROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LUIMROW , 'VN=             N_LUIMROW ;ON=LUIM ;VD=                                                LUIMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LUINROW , 'VN=             N_LUINROW ;ON=LUIN ;VD=                                                LUINROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LZICROW , 'VN=             N_LZICROW ;ON=LZIC ;VD=                                                LZICROW  Description [units] ;VS=row                                ;VB=p1' )
#if defined (cslm)
!
        call gesdict (n, nk,              N_DELUROW , 'VN=             N_DELUROW ;ON=DELU ;VD=                                                DELUROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DTMPROW , 'VN=             N_DTMPROW ;ON=DTMP ;VD=                                                DTMPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXPWROW , 'VN=             N_EXPWROW ;ON=EXPW ;VD=                                                EXPWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GREDROW , 'VN=             N_GREDROW ;ON=GRED ;VD=                                                GREDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NLKLROW , 'VN=             N_NLKLROW ;ON=NLAK ;VD=                                                NLKLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHOMROW , 'VN=             N_RHOMROW ;ON=RHOM ;VD=                                                RHOMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_T0LKROW , 'VN=             N_T0LKROW ;ON=T0LK ;VD=                                                T0LKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TKELROW , 'VN=             N_TKELROW ;ON=TKEL ;VD=                                                TKELROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TLAKROW , 'VN=             N_TLAKROW ;ON=TLAK ;VD=                                                TLAKROW  Description [units] ;VS=row*'//                 C_NLKLM//' ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_FLGLROW , 'VN=             N_FLGLROW ;ON=FLGL ;VD=                                                FLGLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FNLROW , 'VN=              N_FNLROW ;ON= FNL ;VD=                                                 FNLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGLROW , 'VN=             N_FSGLROW ;ON=FSG2 ;VD=                                                FSGLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCLROW , 'VN=             N_HFCLROW ;ON=HFCL ;VD=                                                HFCLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLLROW , 'VN=             N_HFLLROW ;ON=HFLL ;VD=                                                HFLLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSLROW , 'VN=             N_HFSLROW ;ON=HFSL ;VD=                                                HFSLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFLROW , 'VN=             N_HMFLROW ;ON=HMFL ;VD=                                                HMFLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PILROW , 'VN=              N_PILROW ;ON= PIL ;VD=                                                 PILROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFLROW , 'VN=              N_QFLROW ;ON= QFL ;VD=                                                 QFLROW  Description [units] ;VS=row                                ;VB=p1' )
#endif
#if defined (flake)
!
        call gesdict (n, nk,              N_LSHPROW , 'VN=             N_LSHPROW ;ON=LSHP ;VD=                                                LSHPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTAVROW , 'VN=             N_LTAVROW ;ON=LTAV ;VD=                                                LTAVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTICROW , 'VN=             N_LTICROW ;ON=LTIC ;VD=                                                LTICROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTMXROW , 'VN=             N_LTMXROW ;ON=LTMX ;VD=                                                LTMXROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTSNROW , 'VN=             N_LTSNROW ;ON=LTSN ;VD=                                                LTSNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTWBROW , 'VN=             N_LTWBROW ;ON=LTWB ;VD=                                                LTWBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LZSNROW , 'VN=             N_LZSNROW ;ON=LZSN ;VD=                                                LZSNROW  Description [units] ;VS=row                                ;VB=p1' )
#endif
!C
!C     * EMISSIONS.
!C
!
        call gesdict (n, nk,              N_EOSTROW , 'VN=             N_EOSTROW ;ON=ES20 ;VD=                                                EOSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EOSTROL , 'VN=             N_EOSTROL ;ON=ES21 ;VD=                                                EOSTROL  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_ESCVROW , 'VN=             N_ESCVROW ;ON=EC23 ;VD=                                                ESCVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EHCVROW , 'VN=             N_EHCVROW ;ON=EC24 ;VD=                                                EHCVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESEVROW , 'VN=             N_ESEVROW ;ON=EE25 ;VD=                                                ESEVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EHEVROW , 'VN=             N_EHEVROW ;ON=EE26 ;VD=                                                EHEVROW  Description [units] ;VS=row                                ;VB=p1' )
!C
#if defined transient_aerosol_emissions
!
        call gesdict (n, nk,              N_FBBCROW , 'VN=             N_FBBCROW ;ON=FB29 ;VD=                                                FBBCROW  Description [units] ;VS=row*'//                 C_LEVWF//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FBBCROL , 'VN=             N_FBBCROL ;ON=FB30 ;VD=                                                FBBCROL  Description [units] ;VS=row*'//                 C_LEVWF//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FAIRROW , 'VN=             N_FAIRROW ;ON=FI31 ;VD=                                                FAIRROW  Description [units] ;VS=row*'//                C_LEVAIR//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FAIRROL , 'VN=             N_FAIRROL ;ON=FI32 ;VD=                                                FAIRROL  Description [units] ;VS=row*'//                C_LEVAIR//' ;VB=p1' )
#if defined emists
!
        call gesdict (n, nk,              N_SAIRROW , 'VN=             N_SAIRROW ;ON=SI34 ;VD=                                                SAIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSFCROW , 'VN=             N_SSFCROW ;ON=SF35 ;VD=                                                SSFCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SBIOROW , 'VN=             N_SBIOROW ;ON=SI36 ;VD=                                                SBIOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSHIROW , 'VN=             N_SSHIROW ;ON=SH37 ;VD=                                                SSHIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSTKROW , 'VN=             N_SSTKROW ;ON=ST38 ;VD=                                                SSTKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SFIRROW , 'VN=             N_SFIRROW ;ON=SI39 ;VD=                                                SFIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SAIRROL , 'VN=             N_SAIRROL ;ON=SI40 ;VD=                                                SAIRROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSFCROL , 'VN=             N_SSFCROL ;ON=SF41 ;VD=                                                SSFCROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SBIOROL , 'VN=             N_SBIOROL ;ON=SI42 ;VD=                                                SBIOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSHIROL , 'VN=             N_SSHIROL ;ON=SH43 ;VD=                                                SSHIROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSTKROL , 'VN=             N_SSTKROL ;ON=ST44 ;VD=                                                SSTKROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SFIRROL , 'VN=             N_SFIRROL ;ON=SI45 ;VD=                                                SFIRROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OAIRROW , 'VN=             N_OAIRROW ;ON=OI46 ;VD=                                                OAIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSFCROW , 'VN=             N_OSFCROW ;ON=OF47 ;VD=                                                OSFCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OBIOROW , 'VN=             N_OBIOROW ;ON=OI48 ;VD=                                                OBIOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSHIROW , 'VN=             N_OSHIROW ;ON=OH49 ;VD=                                                OSHIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSTKROW , 'VN=             N_OSTKROW ;ON=OT50 ;VD=                                                OSTKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFIRROW , 'VN=             N_OFIRROW ;ON=OI51 ;VD=                                                OFIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OAIRROL , 'VN=             N_OAIRROL ;ON=OI52 ;VD=                                                OAIRROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSFCROL , 'VN=             N_OSFCROL ;ON=OF53 ;VD=                                                OSFCROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OBIOROL , 'VN=             N_OBIOROL ;ON=OI54 ;VD=                                                OBIOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSHIROL , 'VN=             N_OSHIROL ;ON=OH55 ;VD=                                                OSHIROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSTKROL , 'VN=             N_OSTKROL ;ON=OT56 ;VD=                                                OSTKROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFIRROL , 'VN=             N_OFIRROL ;ON=OI57 ;VD=                                                OFIRROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BAIRROW , 'VN=             N_BAIRROW ;ON=BI58 ;VD=                                                BAIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSFCROW , 'VN=             N_BSFCROW ;ON=BF59 ;VD=                                                BSFCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BBIOROW , 'VN=             N_BBIOROW ;ON=BI60 ;VD=                                                BBIOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSHIROW , 'VN=             N_BSHIROW ;ON=BH61 ;VD=                                                BSHIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSTKROW , 'VN=             N_BSTKROW ;ON=BT62 ;VD=                                                BSTKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BFIRROW , 'VN=             N_BFIRROW ;ON=BI63 ;VD=                                                BFIRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BAIRROL , 'VN=             N_BAIRROL ;ON=BI64 ;VD=                                                BAIRROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSFCROL , 'VN=             N_BSFCROL ;ON=BF65 ;VD=                                                BSFCROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BBIOROL , 'VN=             N_BBIOROL ;ON=BI66 ;VD=                                                BBIOROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSHIROL , 'VN=             N_BSHIROL ;ON=BH67 ;VD=                                                BSHIROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSTKROL , 'VN=             N_BSTKROL ;ON=BT68 ;VD=                                                BSTKROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BFIRROL , 'VN=             N_BFIRROL ;ON=BI69 ;VD=                                                BFIRROL  Description [units] ;VS=row                                ;VB=p1' )
#endif
#endif
#if (defined(pla) && defined(pfrc))
!
        call gesdict (n, nk,             N_AMLDFROW , 'VN=            N_AMLDFROW ;ON=AL73 ;VD=                                               AMLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_AMLDFROL , 'VN=            N_AMLDFROL ;ON=AL74 ;VD=                                               AMLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REAMFROW , 'VN=            N_REAMFROW ;ON=RA75 ;VD=                                               REAMFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REAMFROL , 'VN=            N_REAMFROL ;ON=RA76 ;VD=                                               REAMFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEAMFROW , 'VN=            N_VEAMFROW ;ON=VA77 ;VD=                                               VEAMFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEAMFROL , 'VN=            N_VEAMFROL ;ON=VA78 ;VD=                                               VEAMFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR1FROW , 'VN=             N_FR1FROW ;ON=F179 ;VD=                                                FR1FROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR1FROL , 'VN=             N_FR1FROL ;ON=F180 ;VD=                                                FR1FROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR2FROW , 'VN=             N_FR2FROW ;ON=F281 ;VD=                                                FR2FROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR2FROL , 'VN=             N_FR2FROL ;ON=F282 ;VD=                                                FR2FROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_SSLDFROW , 'VN=            N_SSLDFROW ;ON=SL83 ;VD=                                               SSLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_SSLDFROL , 'VN=            N_SSLDFROL ;ON=SL84 ;VD=                                               SSLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RESSFROW , 'VN=            N_RESSFROW ;ON=RS85 ;VD=                                               RESSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RESSFROL , 'VN=            N_RESSFROL ;ON=RS86 ;VD=                                               RESSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VESSFROW , 'VN=            N_VESSFROW ;ON=VS87 ;VD=                                               VESSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VESSFROL , 'VN=            N_VESSFROL ;ON=VS88 ;VD=                                               VESSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_DSLDFROW , 'VN=            N_DSLDFROW ;ON=DL89 ;VD=                                               DSLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_DSLDFROL , 'VN=            N_DSLDFROL ;ON=DL90 ;VD=                                               DSLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REDSFROW , 'VN=            N_REDSFROW ;ON=RD91 ;VD=                                               REDSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REDSFROL , 'VN=            N_REDSFROL ;ON=RD92 ;VD=                                               REDSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEDSFROW , 'VN=            N_VEDSFROW ;ON=VD93 ;VD=                                               VEDSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEDSFROL , 'VN=            N_VEDSFROL ;ON=VD94 ;VD=                                               VEDSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCLDFROW , 'VN=            N_BCLDFROW ;ON=BL95 ;VD=                                               BCLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCLDFROL , 'VN=            N_BCLDFROL ;ON=BL96 ;VD=                                               BCLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REBCFROW , 'VN=            N_REBCFROW ;ON=RB97 ;VD=                                               REBCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REBCFROL , 'VN=            N_REBCFROL ;ON=RB98 ;VD=                                               REBCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEBCFROW , 'VN=            N_VEBCFROW ;ON=VB99 ;VD=                                               VEBCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEBCFROL , 'VN=            N_VEBCFROL ;ON=VB00 ;VD=                                               VEBCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_OCLDFROW , 'VN=            N_OCLDFROW ;ON=OL01 ;VD=                                               OCLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_OCLDFROL , 'VN=            N_OCLDFROL ;ON=OL02 ;VD=                                               OCLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REOCFROW , 'VN=            N_REOCFROW ;ON=RO03 ;VD=                                               REOCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REOCFROL , 'VN=            N_REOCFROL ;ON=RO04 ;VD=                                               REOCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEOCFROW , 'VN=            N_VEOCFROW ;ON=VO05 ;VD=                                               VEOCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEOCFROL , 'VN=            N_VEOCFROL ;ON=VO06 ;VD=                                               VEOCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ZCDNFROW , 'VN=            N_ZCDNFROW ;ON=ZD07 ;VD=                                               ZCDNFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ZCDNFROL , 'VN=            N_ZCDNFROL ;ON=ZD08 ;VD=                                               ZCDNFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCICFROW , 'VN=            N_BCICFROW ;ON=BI09 ;VD=                                               BCICFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCICFROL , 'VN=            N_BCICFROL ;ON=BI10 ;VD=                                               BCICFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCDPFROW , 'VN=            N_BCDPFROW ;ON=BD11 ;VD=                                               BCDPFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCDPFROL , 'VN=            N_BCDPFROL ;ON=BD12 ;VD=                                               BCDPFROL  Description [units] ;VS=row                                ;VB=p1' )
#endif
!C
!C     * GENERAL TRACER ARRAYS.
!C
!
        call gesdict (n, nk,               N_XFSROW , 'VN=              N_XFSROW ;ON=XFxx ;VD=                              XFSROW  Accumulation of XSFXROW. [Kg/(m2-sec)] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSFXROL , 'VN=             N_XSFXROL ;ON=XF18 ;VD=                                                XSFXROL  Description [units] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSFXROW , 'VN=             N_XSFXROW ;ON=XSxx ;VD=         XSFXROW  Specified input surface tracer flux to model [Kg/(m2-sec)] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSRFROL , 'VN=             N_XSRFROL ;ON=XR20 ;VD=                                                XSRFROL  Description [units] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSRFROW , 'VN=             N_XSRFROW ;ON=XLxx ;VD=                                 XSRFROW  Lowest layer tracer amount [Kg/Kg] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPFROM , 'VN=             N_XTPFROM ;ON=VFxx ;VD= XTPFROM  Monthly-saved vertically-integrated tracer hole-filling tendency [ ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPHROM , 'VN=             N_XTPHROM ;ON=VHxx ;VD= XTPHROM  Monthly-saved vertically-integrated tracer conservation correction ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPTROM , 'VN=             N_XTPTROM ;ON=XP24 ;VD=                                                XTPTROM  Description [units] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROS , 'VN=             N_XTVIROS ;ON=XV25 ;VD=                                                XTVIROS  Description [units] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROW , 'VN=             N_XTVIROW ;ON=VIxx ;VD=                        XTVIROW  Vertically-integrated tracer amount [Kg/m2] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROM , 'VN=             N_XTVIROM ;ON=VMxx ;VD=          XTVIROM  Monthly-saved vertically-integrated tracer amount [Kg/m2] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XWF0ROL , 'VN=             N_XWF0ROL ;ON=W0xx ;VD= XWF0ROL  Absolute value of tracer physics tendencies at time T0 [(Kg/Kg)/se ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XWFMROL , 'VN=             N_XWFMROL ;ON=WMxx ;VD= XWFMROL  Absolute value of tracer physics tendencies at time T-1 [(Kg/Kg)/s ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!C
!C     * LAND SURFACE SCHEME ARRAYS.
!C
!
        call gesdict (n, nk,              N_ALICROT , 'VN=             N_ALICROT ;ON=AI33 ;VD=                                                ALICROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ALVCROT , 'VN=             N_ALVCROT ;ON=AV34 ;VD=                                                ALVCROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CLAYROT , 'VN=             N_CLAYROT ;ON=CLA5 ;VD=                                                CLAYROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CMASROT , 'VN=             N_CMASROT ;ON=CA36 ;VD=                                                CMASROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,               N_DZGROW , 'VN=              N_DZGROW ;ON= DZG ;VD=                                             DZGROW  Depth of soil layer [m] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk, N_FCANROT , 'VN= N_FCANROT ;ON=FA38 ;VD=FCANROT  Description [units] ;VS=row*'//C_NTLD_ICANP1//' ;VB=p1 ; IN=FCAN' )
!
        call gesdict (n, nk,              N_GFLXROW , 'VN=             N_GFLXROW ;ON=GFLX ;VD=                                                GFLXROW  Description [units] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCGROW , 'VN=             N_HFCGROW ;ON=HFCG ;VD= HFCGROW  Heat transfer through soil layers via percolation and conduction [ ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFGROW , 'VN=             N_HMFGROW ;ON=HMFG ;VD= HMFGROW  Energy used in melting/ freezing of ice/water in soil layers [W/m2 ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_LAMNROT , 'VN=             N_LAMNROT ;ON=LM42 ;VD=                                                LAMNROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,              N_LAMXROT , 'VN=             N_LAMXROT ;ON=LM43 ;VD=                                                LAMXROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,              N_LNZ0ROT , 'VN=             N_LNZ0ROT ;ON=LZ44 ;VD=                                                LNZ0ROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ORGMROT , 'VN=             N_ORGMROT ;ON=OG45 ;VD=                                                ORGMROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PORGROW , 'VN=             N_PORGROW ;ON=PORG ;VD=                                             PORGROW  Layer porosity [units] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FCAPROW , 'VN=             N_FCAPROW ;ON=FA47 ;VD=                                                FCAPROW  Description [units] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DLZWROT , 'VN=             N_DLZWROT ;ON=DZ48 ;VD=                                                DLZWROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PORGROT , 'VN=             N_PORGROT ;ON=PR49 ;VD=                                                PORGROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THFCROT , 'VN=             N_THFCROT ;ON=TF50 ;VD=                                                THFCROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THLWROT , 'VN=             N_THLWROT ;ON=TL51 ;VD=                                                THLWROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_THRROT , 'VN=              N_THRROT ;ON=TR52 ;VD=                                                 THRROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_THMROT , 'VN=              N_THMROT ;ON=TM53 ;VD=                                                 THMROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,                N_BIROT , 'VN=               N_BIROT ;ON=BR54 ;VD=                                                  BIROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSISROT , 'VN=             N_PSISROT ;ON=PI55 ;VD=                                                PSISROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_GRKSROT , 'VN=             N_GRKSROT ;ON=GK56 ;VD=                                                GRKSROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THRAROT , 'VN=             N_THRAROT ;ON=TR57 ;VD=                                                THRAROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HCPSROT , 'VN=             N_HCPSROT ;ON=HP58 ;VD=                                                HCPSROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_TCSROT , 'VN=              N_TCSROT ;ON=TS59 ;VD=                                                 TCSROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSIWROT , 'VN=             N_PSIWROT ;ON=PI60 ;VD=                                                PSIWROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZBTWROT , 'VN=             N_ZBTWROT ;ON=ZT61 ;VD=                                                ZBTWROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ISNDROT , 'VN=             N_ISNDROT ;ON=IN62 ;VD=                                                ISNDROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVGROW , 'VN=             N_QFVGROW ;ON=QFVG ;VD= QFVGROW  Water extraction from soil layers due to transpiration [Kg/(m2-sec ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ROOTROT , 'VN=             N_ROOTROT ;ON=RO64 ;VD=                                                ROOTROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SANDROT , 'VN=             N_SANDROT ;ON=SN65 ;VD=                                                SANDROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TGROW , 'VN=               N_TGROW ;ON=  TG ;VD=                                           TGROW  Soil layer temperature [K] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TGROT , 'VN=               N_TGROT ;ON=TR67 ;VD=                                                  TGROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THICROT , 'VN=             N_THICROT ;ON=TI68 ;VD=                                                THICROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THLQROT , 'VN=             N_THLQROT ;ON=TL69 ;VD=                                                THLQROT  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_WGFROW , 'VN=              N_WGFROW ;ON= WGF ;VD=                             WGFROW  Soil layer frozen water content [Kg/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_WGLROW , 'VN=              N_WGLROW ;ON= WGL ;VD=                             WGLROW  Soil layer liquid water content [Kg/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!C
!
        call gesdict (n, nk,                N_ANROW , 'VN=               N_ANROW ;ON=  AN ;VD=                                                  ANROW  Snow albedo [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_ANROT , 'VN=               N_ANROT ;ON= ANT ;VD=                                                  ANROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DPTHROT , 'VN=             N_DPTHROT ;ON=DT75 ;VD=                                                DPTHROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGDVROT , 'VN=            N_ALGDVROT ;ON=AG76 ;VD=                                               ALGDVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGDNROT , 'VN=            N_ALGDNROT ;ON=AG77 ;VD=                                               ALGDNROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGWVROT , 'VN=            N_ALGWVROT ;ON=AG78 ;VD=                                               ALGWVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGWNROT , 'VN=            N_ALGWNROT ;ON=AG79 ;VD=                                               ALGWNROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_IGDRROT , 'VN=             N_IGDRROT ;ON=ID80 ;VD=                                                IGDRROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DPTHROW , 'VN=             N_DPTHROW ;ON=DPTH ;VD=                                                DPTHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DRNROT , 'VN=              N_DRNROT ;ON=DN82 ;VD=                                                 DRNROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_DRROW , 'VN=               N_DRROW ;ON=  DR ;VD=                                     DRROW  Neutral drag coefficient [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGGROW , 'VN=             N_FLGGROW ;ON=FLGG ;VD=                       FLGGROW  Net longwave flux across soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGNROW , 'VN=             N_FLGNROW ;ON=FLGN ;VD=                       FLGNROW  Net longwave flux across snow surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGVROW , 'VN=             N_FLGVROW ;ON=FLGV ;VD=                           FLGVROW  Net longwave flux into vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FNLAROW , 'VN=             N_FNLAROW ;ON=FNLA ;VD=                                                FNLAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_FNROW , 'VN=               N_FNROW ;ON=  FN ;VD=                               FNROW  Snow fraction (SK: over land?) [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_FNROT , 'VN=               N_FNROT ;ON= FNT ;VD=                                                  FNROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGGROW , 'VN=             N_FSGGROW ;ON=FSGG ;VD=                      FSGGROW  Net shortwave flux across soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGNROW , 'VN=             N_FSGNROW ;ON=FSGN ;VD=                      FSGNROW  Net shortwave flux across snow surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGVROW , 'VN=             N_FSGVROW ;ON=FSGV ;VD=                          FSGVROW  Net shortwave flux into vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FVGROW , 'VN=              N_FVGROW ;ON= FVG ;VD=                         FVGROW  Fraction of canopy over bare ground [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FVNROW , 'VN=              N_FVNROW ;ON= FVN ;VD=                                FVNROW  Fraction of canopy over snow [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GAROW , 'VN=               N_GAROW ;ON=  GA ;VD=                                                  GAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GSNOROW , 'VN=             N_GSNOROW ;ON=GSNO ;VD=                                                GSNOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HBLROW , 'VN=              N_HBLROW ;ON= HBL ;VD=                                                 HBLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCNROW , 'VN=             N_HFCNROW ;ON=HFCN ;VD=   HFCNROW  Heat transfer through snow via percolation and conduction [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCVROW , 'VN=             N_HFCVROW ;ON=HFCV ;VD=  HFCVROW  Heat transfer to vegetation via precipitation interception [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLGROW , 'VN=             N_HFLGROW ;ON=HFLG ;VD=                          HFLGROW  Latent heat flux from soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLNROW , 'VN=             N_HFLNROW ;ON=HFLN ;VD=                                  HFLNROW  Latent heat flux from snow [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLVROW , 'VN=             N_HFLVROW ;ON=HFLV ;VD=                            HFLVROW  Latent heat flux from vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSGROW , 'VN=             N_HFSGROW ;ON=HFSG ;VD=                        HFSGROW  Sensible heat flux from soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSNROW , 'VN=             N_HFSNROW ;ON=HFSN ;VD=                                HFSNROW  Sensible heat flux from snow [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSVROW , 'VN=             N_HFSVROW ;ON=HFSV ;VD=                          HFSVROW  Sensible heat flux from vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFNROW , 'VN=             N_HMFNROW ;ON=HMFN ;VD=  HMFNROW  Energy used in melting/ freezing of ice/water in snow pack [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFVROW , 'VN=             N_HMFVROW ;ON=HMFV ;VD= HMFVROW  Energy used in melting/ freezing of ice/water on vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ILMOROW , 'VN=             N_ILMOROW ;ON=ILMO ;VD=                                                ILMOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_MVROT , 'VN=               N_MVROT ;ON=MR09 ;VD=                                                  MVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_MVROW , 'VN=               N_MVROW ;ON=  MV ;VD=                         MVROW  Instantaneous vegetation canopy mass [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPNROW , 'VN=             N_PCPNROW ;ON=PCPN ;VD=                     PCPNROW  Snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PETROW , 'VN=              N_PETROW ;ON= PET ;VD=                                                 PETROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PIGROW , 'VN=              N_PIGROW ;ON= PIG ;VD= PIGROW  Total water input (regardless of source) reaching soil surface [Kg/ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PINROW , 'VN=              N_PINROW ;ON= PIN ;VD= PINROW  Total water input (regardless of source) falling on snow [Kg/(m2-se ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PIVFROW , 'VN=             N_PIVFROW ;ON=PIVF ;VD=                     PIVFROW  Frozen water input to vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PIVLROW , 'VN=             N_PIVLROW ;ON=PIVL ;VD=                     PIVLROW  Liquid water input to vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFGROW , 'VN=              N_QFGROW ;ON= QFG ;VD=                    QFGROW  Evaporation rate from soil surface [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFNROW , 'VN=              N_QFNROW ;ON= QFN ;VD=                                                 QFNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVFROW , 'VN=             N_QFVFROW ;ON=QFVF ;VD=     QFVFROW  Sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVLROW , 'VN=             N_QFVLROW ;ON=QFVL ;VD=     QFVLROW  Evaporation rate of liquid water from vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHONROW , 'VN=             N_RHONROW ;ON=RHON ;VD=                                               RHONROW  Snow density [Kg/m3] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHONROT , 'VN=             N_RHONROT ;ON=RHNT ;VD=                                                RHONROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFBROW , 'VN=             N_ROFBROW ;ON=ROFB ;VD=                                                ROFBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_REFROT , 'VN=              N_REFROT ;ON=REFT ;VD=                                                 REFROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_REFROW , 'VN=              N_REFROW ;ON= REF ;VD=                                                 REFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCSNROT , 'VN=             N_BCSNROT ;ON=BCNT ;VD=                                                BCSNROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_BCSNROW , 'VN=             N_BCSNROW ;ON=BCSN ;VD=                                                BCSNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFNROW , 'VN=             N_ROFNROW ;ON=ROFN ;VD=                  ROFNROW  Water flow from bottom of snow pack [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFOROL , 'VN=             N_ROFOROL ;ON=RFOL ;VD=                                      ROFOROL  Overland runoff [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFOROW , 'VN=             N_ROFOROW ;ON=ROFO ;VD=                                      ROFOROW  Overland runoff [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ROFROL , 'VN=              N_ROFROL ;ON=RF31 ;VD=                                                 ROFROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ROFROW , 'VN=              N_ROFROW ;ON= ROF ;VD=    ROFROW  Total (surface outflow and bottom drainage) runoff [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFSROW , 'VN=             N_ROFSROW ;ON=ROFS ;VD=                                                ROFSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFVROW , 'VN=             N_ROFVROW ;ON=ROFV ;VD=    ROFVROW  Total water flow from bottom of vegetation canopy [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROVGROW , 'VN=             N_ROVGROW ;ON=ROVG ;VD= ROVGROW  Water flow from bottom of vegetation canopy onto bare soil. [Kg/(m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SKYGROW , 'VN=             N_SKYGROW ;ON=SKYG ;VD=                 SKYGROW  Sky view factor for vegetation over ground [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SKYNROW , 'VN=             N_SKYNROW ;ON=SKYN ;VD=                   SKYNROW  Sky view factor for vegetation over snow [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMLTROW , 'VN=             N_SMLTROW ;ON=SMLT ;VD=                                    SMLTROW  Snow melting rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SOCIROT , 'VN=             N_SOCIROT ;ON=SC39 ;VD=                                                SOCIROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_TBASROW , 'VN=             N_TBASROW ;ON=TBAS ;VD=                                            TBASROW  Bedrock temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBASROT , 'VN=             N_TBASROT ;ON=TA41 ;VD=                                                TBASROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TNROW , 'VN=               N_TNROW ;ON=  TN ;VD=                                                 TNROW  Snow temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TNROT , 'VN=               N_TNROT ;ON= TNT ;VD=                                                  TNROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TTROW , 'VN=               N_TTROW ;ON=  TT ;VD=                                       TTROW  Growth index for trees [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TTROT , 'VN=               N_TTROT ;ON=TR45 ;VD=                                                  TTROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TVROW , 'VN=               N_TVROW ;ON=  TV ;VD=                                                  TVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TVROT , 'VN=               N_TVROT ;ON=TR47 ;VD=                                                  TVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_UEROW , 'VN=               N_UEROW ;ON=  UE ;VD=                                                  UEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTABROW , 'VN=             N_WTABROW ;ON=WTAB ;VD=                                                WTABROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRGROW , 'VN=             N_WTRGROW ;ON=WTRG ;VD= WTRGROW  Gains or losses to surface soil water because of freezing of surfa ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRNROW , 'VN=             N_WTRNROW ;ON=WTRN ;VD= WTRNROW  Gains or losses to snow pack because of freezing of surface water  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRVROW , 'VN=             N_WTRVROW ;ON=WTRV ;VD= WTRVROW  Intercepted water transferred from vegetation canopy to soil or sn ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVFROW , 'VN=              N_WVFROW ;ON= WVF ;VD=                                  WVFROW  Frozen water on vegetation [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVFROT , 'VN=              N_WVFROT ;ON=WF54 ;VD=                                                 WVFROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_WVLROW , 'VN=              N_WVLROW ;ON= WVL ;VD=                                      WVLROW  Liquid water on canopy [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVLROT , 'VN=              N_WVLROT ;ON=WL56 ;VD=                                                 WVLROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_ZNROW , 'VN=               N_ZNROW ;ON=  ZN ;VD=                                                       ZNROW  Snow depth [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEPBROW , 'VN=             N_DEPBROW ;ON=DEPB ;VD=                                                DEPBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TPNDROT , 'VN=             N_TPNDROT ;ON=TN59 ;VD=                                                TPNDROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZPNDROW , 'VN=             N_ZPNDROW ;ON=ZPND ;VD=                                                ZPNDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZPNDROT , 'VN=             N_ZPNDROT ;ON=ZN61 ;VD=                                                ZPNDROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_TAVROT , 'VN=              N_TAVROT ;ON=TV62 ;VD=                                                 TAVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_QAVROT , 'VN=              N_QAVROT ;ON=QV63 ;VD=                                                 QAVROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_WSNOROW , 'VN=             N_WSNOROW ;ON=WSNO ;VD=                                                WSNOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WSNOROT , 'VN=             N_WSNOROT ;ON=WN65 ;VD=                                                WSNOROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
!
        call gesdict (n, nk,              N_FAREROT , 'VN=             N_FAREROT ;ON=FARE ;VD=                                                FAREROT  Description [units] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_TSFSROT , 'VN=             N_TSFSROT ;ON=TF68 ;VD=                                                TSFSROT  Description [units] ;VS=row*'//                C_NTLD_4//' ;VB=p1' )
#if defined (agcm_ctem)
!C
!C     * CTEM RELATED VARIABLES
!C
!
        call gesdict (n, nk,             N_CFCANROT , 'VN=            N_CFCANROT ;ON=CC73 ;VD=                                               CFCANROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CALVCROT , 'VN=            N_CALVCROT ;ON=CL74 ;VD=                                               CALVCROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CALICROT , 'VN=            N_CALICROT ;ON=CL75 ;VD=                                               CALICROT  Description [units] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_ZOLNCROT , 'VN=            N_ZOLNCROT ;ON=ZL77 ;VD=                                               ZOLNCROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CMASCROT , 'VN=            N_CMASCROT ;ON=CA78 ;VD=                                               CMASCROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMATCROT , 'VN=            N_RMATCROT ;ON=RA79 ;VD=                                               RMATCROT  Description [units] ;VS=row*'//        C_NTLD_ICAN_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RTCTMROT , 'VN=            N_RTCTMROT ;ON=RC80 ;VD=                                               RTCTMROT  Description [units] ;VS=row*'//       C_NTLD_ICTEM_IGND//' ;VB=p1' )
!
!
        call gesdict (n, nk,              N_AILCROT , 'VN=             N_AILCROT ;ON=AL82 ;VD=                                                AILCROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PAICROT , 'VN=             N_PAICROT ;ON=PI83 ;VD=                                                PAICROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_SLAICROT , 'VN=            N_SLAICROT ;ON=SA84 ;VD=                                               SLAICROT  Description [units] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_FCANCROT , 'VN=            N_FCANCROT ;ON=FA86 ;VD=                                               FCANCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TODFCROT , 'VN=            N_TODFCROT ;ON=TD87 ;VD=                                               TODFCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_AILCGROT , 'VN=            N_AILCGROT ;ON=AL88 ;VD=                                               AILCGROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SLAIROT , 'VN=             N_SLAIROT ;ON=SA89 ;VD=                                                SLAIROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CG1ROT , 'VN=           N_CO2CG1ROT ;ON=C290 ;VD=                                              CO2CG1ROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CG2ROT , 'VN=           N_CO2CG2ROT ;ON=C291 ;VD=                                              CO2CG2ROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CS1ROT , 'VN=           N_CO2CS1ROT ;ON=C292 ;VD=                                              CO2CS1ROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CS2ROT , 'VN=           N_CO2CS2ROT ;ON=C293 ;VD=                                              CO2CS2ROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ANCGRTL , 'VN=             N_ANCGRTL ;ON=AC94 ;VD=                                                ANCGRTL  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ANCSRTL , 'VN=             N_ANCSRTL ;ON=AC95 ;VD=                                                ANCSRTL  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMLCGRTL , 'VN=            N_RMLCGRTL ;ON=RL96 ;VD=                                               RMLCGRTL  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMLCSRTL , 'VN=            N_RMLCSRTL ;ON=RL97 ;VD=                                               RMLCSRTL  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_FSNOWRTL , 'VN=            N_FSNOWRTL ;ON=FN99 ;VD=                                               FSNOWRTL  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TCANORTL , 'VN=            N_TCANORTL ;ON=TA00 ;VD=                                               TCANORTL  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TCANSRTL , 'VN=            N_TCANSRTL ;ON=TA01 ;VD=                                               TCANSRTL  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TARTL , 'VN=               N_TARTL ;ON=TR02 ;VD=                                                  TARTL  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,           N_CFLUXCSROT , 'VN=          N_CFLUXCSROT ;ON=CL03 ;VD=                                             CFLUXCSROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,           N_CFLUXCGROT , 'VN=          N_CFLUXCGROT ;ON=CL04 ;VD=                                             CFLUXCGROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
!
        call gesdict (n, nk,              N_TBARRTL , 'VN=             N_TBARRTL ;ON=TA06 ;VD=                                                TBARRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TBARCRTL , 'VN=            N_TBARCRTL ;ON=TA07 ;VD=                                               TBARCRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_TBARCSRTL , 'VN=           N_TBARCSRTL ;ON=TA08 ;VD=                                              TBARCSRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TBARGRTL , 'VN=            N_TBARGRTL ;ON=TA09 ;VD=                                               TBARGRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_TBARGSRTL , 'VN=           N_TBARGSRTL ;ON=TA10 ;VD=                                              TBARGSRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THLIQCRTL , 'VN=           N_THLIQCRTL ;ON=TL11 ;VD=                                              THLIQCRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THLIQGRTL , 'VN=           N_THLIQGRTL ;ON=TL12 ;VD=                                              THLIQGRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THICECRTL , 'VN=           N_THICECRTL ;ON=TI13 ;VD=                                              THICECRTL  Description [units] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!C
!      REAL LGHTROW,LITRCROT,LEAFSROT,LASTRROT,LASTSROT,NEWFROT
!C
!C     * INVARIANT.
!C
!
        call gesdict (n, nk,              N_WETFROW , 'VN=             N_WETFROW ;ON=WT19 ;VD=                                                WETFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WETSROW , 'VN=             N_WETSROW ;ON=WT20 ;VD=                                                WETSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LGHTROW , 'VN=             N_LGHTROW ;ON=LH21 ;VD=                                                LGHTROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!C     * TIME VARYING.
!C
!
        call gesdict (n, nk,             N_SOILCROT , 'VN=            N_SOILCROT ;ON=SI25 ;VD=                                               SOILCROT  Description [units] ;VS=row*'//          C_NTLD_ICTEMP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LITRCROT , 'VN=            N_LITRCROT ;ON=LT26 ;VD=                                               LITRCROT  Description [units] ;VS=row*'//          C_NTLD_ICTEMP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ROOTCROT , 'VN=            N_ROOTCROT ;ON=RO27 ;VD=                                               ROOTCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_STEMCROT , 'VN=            N_STEMCROT ;ON=SE28 ;VD=                                               STEMCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_GLEAFCROT , 'VN=           N_GLEAFCROT ;ON=GE29 ;VD=                                              GLEAFCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_BLEAFCROT , 'VN=           N_BLEAFCROT ;ON=BE30 ;VD=                                              BLEAFCROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FALLHROT , 'VN=            N_FALLHROT ;ON=FL31 ;VD=                                               FALLHROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_POSPHROT , 'VN=            N_POSPHROT ;ON=PS32 ;VD=                                               POSPHROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LEAFSROT , 'VN=            N_LEAFSROT ;ON=LA33 ;VD=                                               LEAFSROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_GROWTROT , 'VN=            N_GROWTROT ;ON=GO34 ;VD=                                               GROWTROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LASTRROT , 'VN=            N_LASTRROT ;ON=LS35 ;VD=                                               LASTRROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LASTSROT , 'VN=            N_LASTSROT ;ON=LS36 ;VD=                                               LASTSROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THISYLROT , 'VN=           N_THISYLROT ;ON=TI37 ;VD=                                              THISYLROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_STEMHROT , 'VN=            N_STEMHROT ;ON=SE38 ;VD=                                               STEMHROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ROOTHROT , 'VN=            N_ROOTHROT ;ON=RO39 ;VD=                                               ROOTHROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TEMPCROT , 'VN=            N_TEMPCROT ;ON=TM40 ;VD=                                               TEMPCROT  Description [units] ;VS=row*'//                C_NTLD_2//' ;VB=p1' )
!
        call gesdict (n, nk,             N_AILCBROT , 'VN=            N_AILCBROT ;ON=AL41 ;VD=                                               AILCBROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_BMASVROT , 'VN=            N_BMASVROT ;ON=BA42 ;VD=                                               BMASVROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_VEGHROT , 'VN=             N_VEGHROT ;ON=VG43 ;VD=                                                VEGHROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ROOTDROT , 'VN=            N_ROOTDROT ;ON=RO44 ;VD=                                               ROOTDROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_PREFROT , 'VN=             N_PREFROT ;ON=PE46 ;VD=                                                PREFROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_NEWFROT , 'VN=             N_NEWFROT ;ON=NW47 ;VD=                                                NEWFROT  Description [units] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_CVEGROT , 'VN=             N_CVEGROT ;ON=CE49 ;VD=                                                CVEGROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CDEBROT , 'VN=             N_CDEBROT ;ON=CE50 ;VD=                                                CDEBROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CHUMROT , 'VN=             N_CHUMROT ;ON=CU51 ;VD=                                                CHUMROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FCOLROT , 'VN=             N_FCOLROT ;ON=FO52 ;VD=                                                FCOLROT  Description [units] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!C
!C     * CTEM DIAGNOSTIC OUTPUT FIELDS.
!C
!
        call gesdict (n, nk,              N_CVEGROW , 'VN=             N_CVEGROW ;ON=CE56 ;VD=                                                CVEGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDEBROW , 'VN=             N_CDEBROW ;ON=CE57 ;VD=                                                CDEBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CHUMROW , 'VN=             N_CHUMROW ;ON=CU58 ;VD=                                                CHUMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLAIROW , 'VN=             N_CLAIROW ;ON=CA59 ;VD=                                                CLAIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNPROW , 'VN=             N_CFNPROW ;ON=CN60 ;VD=                                                CFNPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNEROW , 'VN=             N_CFNEROW ;ON=CN61 ;VD=                                                CFNEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRVROW , 'VN=             N_CFRVROW ;ON=CR62 ;VD=                                                CFRVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFGPROW , 'VN=             N_CFGPROW ;ON=CG63 ;VD=                                                CFGPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNBROW , 'VN=             N_CFNBROW ;ON=CN64 ;VD=                                                CFNBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFFVROW , 'VN=             N_CFFVROW ;ON=CF65 ;VD=                                                CFFVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFFDROW , 'VN=             N_CFFDROW ;ON=CF66 ;VD=                                                CFFDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLVROW , 'VN=             N_CFLVROW ;ON=CL67 ;VD=                                                CFLVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLDROW , 'VN=             N_CFLDROW ;ON=CL68 ;VD=                                                CFLDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLHROW , 'VN=             N_CFLHROW ;ON=CL69 ;VD=                                                CFLHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CBRNROW , 'VN=             N_CBRNROW ;ON=CR70 ;VD=                                                CBRNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRHROW , 'VN=             N_CFRHROW ;ON=CR71 ;VD=                                                CFRHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFHTROW , 'VN=             N_CFHTROW ;ON=CH72 ;VD=                                                CFHTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLFROW , 'VN=             N_CFLFROW ;ON=CL73 ;VD=                                                CFLFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRDROW , 'VN=             N_CFRDROW ;ON=CR74 ;VD=                                                CFRDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRGROW , 'VN=             N_CFRGROW ;ON=CR75 ;VD=                                                CFRGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRMROW , 'VN=             N_CFRMROW ;ON=CR76 ;VD=                                                CFRMROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGLROW , 'VN=             N_CVGLROW ;ON=CG77 ;VD=                                                CVGLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGSROW , 'VN=             N_CVGSROW ;ON=CG78 ;VD=                                                CVGSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGRROW , 'VN=             N_CVGRROW ;ON=CG79 ;VD=                                                CVGRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNLROW , 'VN=             N_CFNLROW ;ON=CN80 ;VD=                                                CFNLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNSROW , 'VN=             N_CFNSROW ;ON=CN81 ;VD=                                                CFNSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNRROW , 'VN=             N_CFNRROW ;ON=CN82 ;VD=                                                CFNRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CH4HROW , 'VN=             N_CH4HROW ;ON=C483 ;VD=                                                CH4HROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CH4NROW , 'VN=             N_CH4NROW ;ON=C484 ;VD=                                                CH4NROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WFRAROW , 'VN=             N_WFRAROW ;ON=WR85 ;VD=                                                WFRAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CW1DROW , 'VN=             N_CW1DROW ;ON=C186 ;VD=                                                CW1DROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CW2DROW , 'VN=             N_CW2DROW ;ON=C287 ;VD=                                                CW2DROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FCOLROW , 'VN=             N_FCOLROW ;ON=FO88 ;VD=                                                FCOLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CURFROW , 'VN=             N_CURFROW ;ON=CR89 ;VD=                                                CURFROW  Description [units] ;VS=row*'//                 C_ICTEM//' ;VB=p1' )
!
!C     Additional CTEM related CMIP6 output
!
!
        call gesdict (n, nk,              N_BRFRROW , 'VN=             N_BRFRROW ;ON=BF93 ;VD=                                               BRFRROW  baresoilFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3CRROW , 'VN=             N_C3CRROW ;ON=CC94 ;VD=                                                 C3CRROW  cropFracC3 [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4CRROW , 'VN=             N_C4CRROW ;ON=CC95 ;VD=                                                 C4CRROW  cropFracC4 [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CRPFROW , 'VN=             N_CRPFROW ;ON=CP96 ;VD=                                                   CRPFROW  cropFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3GRROW , 'VN=             N_C3GRROW ;ON=CG97 ;VD=                                                C3GRROW  grassFracC3 [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4GRROW , 'VN=             N_C4GRROW ;ON=CG98 ;VD=                                                C4GRROW  grassFracC4 [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GRSFROW , 'VN=             N_GRSFROW ;ON=GS99 ;VD=                                                  GRSFROW  grassFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BDTFROW , 'VN=             N_BDTFROW ;ON=BT00 ;VD=                                             BDTFROW  treeFracBdlDcd [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BETFROW , 'VN=             N_BETFROW ;ON=BT01 ;VD=                                             BETFROW  treeFracBdlEvg [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NDTFROW , 'VN=             N_NDTFROW ;ON=NT02 ;VD=                                             NDTFROW  treeFracNdlDcd [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NETFROW , 'VN=             N_NETFROW ;ON=NT03 ;VD=                                             NETFROW  treeFracNdlEvg [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TREEROW , 'VN=             N_TREEROW ;ON=TE04 ;VD=                                                   TREEROW  treeFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEGFROW , 'VN=             N_VEGFROW ;ON=VG05 ;VD=                                                    VEGFROW  vegFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3PFROW , 'VN=             N_C3PFROW ;ON=CP06 ;VD=                                                  C3PFROW  c3PftFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4PFROW , 'VN=             N_C4PFROW ;ON=CP07 ;VD=                                                  C4PFROW  c4PftFrac [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLNDROW , 'VN=             N_CLNDROW ;ON=CN08 ;VD=                                                      CLNDROW  cLand [units] ;VS=row                                ;VB=p1' )
!
!C
!C Instantaneous output (used for subdaily output)
!C
!
        call gesdict (n, nk,              N_CFGPROL , 'VN=             N_CFGPROL ;ON=CFGP ;VD=                                                        CFGPROL  GPP [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRVROL , 'VN=             N_CFRVROL ;ON=CFRV ;VD=                                                         CFRVROL  RA [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRHROL , 'VN=             N_CFRHROL ;ON=CFRH ;VD=                                                         CFRHROL  RH [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRDROL , 'VN=             N_CFRDROL ;ON=CFRD ;VD=                                                         CFRDROL  RH [units] ;VS=row                                ;VB=p1' )
!
#endif
!C
#if defined explvol
!
        call gesdict (n, nk,              N_VTAUROW , 'VN=             N_VTAUROW ;ON=VTAU ;VD=                                                VTAUROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTAUROL , 'VN=             N_VTAUROL ;ON=VA22 ;VD=                                                VTAUROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,     N_W055_VTAU_SA_ROW , 'VN=    N_W055_VTAU_SA_ROW ;ON=W055 ;VD=                                       W055_VTAU_SA_ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,     N_W055_VTAU_SA_ROL , 'VN=    N_W055_VTAU_SA_ROL ;ON=W524 ;VD=                                       W055_VTAU_SA_ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,  N_W055_EXT_GCM_SA_ROW , 'VN= N_W055_EXT_GCM_SA_ROW ;ON=EV55 ;VD=                                    W055_EXT_GCM_SA_ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,  N_W055_EXT_GCM_SA_ROL , 'VN= N_W055_EXT_GCM_SA_ROL ;ON=W526 ;VD=                                    W055_EXT_GCM_SA_ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,     N_W110_VTAU_SA_ROW , 'VN=    N_W110_VTAU_SA_ROW ;ON=W110 ;VD=                                       W110_VTAU_SA_ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,     N_W110_VTAU_SA_ROL , 'VN=    N_W110_VTAU_SA_ROL ;ON=W128 ;VD=                                       W110_VTAU_SA_ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,  N_W110_EXT_GCM_SA_ROW , 'VN= N_W110_EXT_GCM_SA_ROW ;ON=EV11 ;VD=                                    W110_EXT_GCM_SA_ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,  N_W110_EXT_GCM_SA_ROL , 'VN= N_W110_EXT_GCM_SA_ROL ;ON=W130 ;VD=                                    W110_EXT_GCM_SA_ROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TROPROW , 'VN=             N_TROPROW ;ON=TROP ;VD=                                                TROPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TROPROL , 'VN=             N_TROPROL ;ON=TO32 ;VD=                                                TROPROL  Description [units] ;VS=row                                ;VB=p1' )
#endif
!
        call gesdict (n, nk,              N_SPOTROW , 'VN=             N_SPOTROW ;ON=SO34 ;VD=                                                SPOTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST01ROW , 'VN=             N_ST01ROW ;ON=S035 ;VD=                                                ST01ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST02ROW , 'VN=             N_ST02ROW ;ON=S036 ;VD=                                                ST02ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST03ROW , 'VN=             N_ST03ROW ;ON=S037 ;VD=                                                ST03ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST04ROW , 'VN=             N_ST04ROW ;ON=S038 ;VD=                                                ST04ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST06ROW , 'VN=             N_ST06ROW ;ON=S039 ;VD=                                                ST06ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST13ROW , 'VN=             N_ST13ROW ;ON=S140 ;VD=                                                ST13ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST14ROW , 'VN=             N_ST14ROW ;ON=S141 ;VD=                                                ST14ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST15ROW , 'VN=             N_ST15ROW ;ON=S142 ;VD=                                                ST15ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST16ROW , 'VN=             N_ST16ROW ;ON=S143 ;VD=                                                ST16ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST17ROW , 'VN=             N_ST17ROW ;ON=S144 ;VD=                                                ST17ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SUZ0ROW , 'VN=             N_SUZ0ROW ;ON=SZ45 ;VD=                                                SUZ0ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SUZ0ROL , 'VN=             N_SUZ0ROL ;ON=SZ46 ;VD=                                                SUZ0ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PDSFROW , 'VN=             N_PDSFROW ;ON=PS47 ;VD=                                                PDSFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PDSFROL , 'VN=             N_PDSFROL ;ON=PS48 ;VD=                                                PDSFROL  Description [units] ;VS=row                                ;VB=p1' )
!
#ifdef rad_flux_profs
!! Note that for vertical profiles
!! Level 1 is the top of atmosphere
!! Level 2 is the top of the model
!! Level ILEV+2 is the surface
!
        call gesdict (n, nk,              N_FSAUROW , 'VN=             N_FSAUROW ;ON=FSAU ;VD=                      FSAUROW  Upward all-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSADROW , 'VN=             N_FSADROW ;ON=FSAD ;VD=                    FSADROW  Downward all-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAUROW , 'VN=             N_FLAUROW ;ON=FLAU ;VD=                       FLAUROW  Upward all-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLADROW , 'VN=             N_FLADROW ;ON=FLAD ;VD=                     FLADROW  Downward all-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCUROW , 'VN=             N_FSCUROW ;ON=FSCU ;VD=                    FSCUROW  Upward clear-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCDROW , 'VN=             N_FSCDROW ;ON=FSCD ;VD=                  FSCDROW  Downward clear-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCUROW , 'VN=             N_FLCUROW ;ON=FLCU ;VD=                     FLCUROW  Upward clear-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCDROW , 'VN=             N_FLCDROW ;ON=FLCD ;VD=                   FLCDROW  Downward clear-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
#endif
!
        call gesdict (n, nk,              N_FSAUROL , 'VN=             N_FSAUROL ;ON=FA64 ;VD=                      FSAUROL  Upward all-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSADROL , 'VN=             N_FSADROL ;ON=FA65 ;VD=                    FSADROL  Downward all-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAUROL , 'VN=             N_FLAUROL ;ON=FA66 ;VD=                       FLAUROL  Upward all-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLADROL , 'VN=             N_FLADROL ;ON=FA67 ;VD=                     FLADROL  Downward all-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCUROL , 'VN=             N_FSCUROL ;ON=FC68 ;VD=                    FSCUROL  Upward clear-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCDROL , 'VN=             N_FSCDROL ;ON=FC69 ;VD=                  FSCDROL  Downward clear-sky shortwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCUROL , 'VN=             N_FLCUROL ;ON=FC70 ;VD=                     FLCUROL  Upward clear-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCDROL , 'VN=             N_FLCDROL ;ON=FC71 ;VD=                   FLCDROL  Downward clear-sky longwave flux profile [units] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
#if defined radforce
!
!
        call gesdict (n, nk,            N_FSAUROW_R , 'VN=           N_FSAUROW_R ;ON=FA75 ;VD=                    FSAUROW_R  Upward all-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSADROW_R , 'VN=           N_FSADROW_R ;ON=FA76 ;VD=                  FSADROW_R  Downward all-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLAUROW_R , 'VN=           N_FLAUROW_R ;ON=FA77 ;VD=                     FLAUROW_R  Upward all-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLADROW_R , 'VN=           N_FLADROW_R ;ON=FA78 ;VD=                   FLADROW_R  Downward all-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCUROW_R , 'VN=           N_FSCUROW_R ;ON=FC79 ;VD=                  FSCUROW_R  Upward clear-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCDROW_R , 'VN=           N_FSCDROW_R ;ON=FC80 ;VD=                FSCDROW_R  Downward clear-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCUROW_R , 'VN=           N_FLCUROW_R ;ON=FC81 ;VD=                   FLCUROW_R  Upward clear-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCDROW_R , 'VN=           N_FLCDROW_R ;ON=FC82 ;VD=                 FLCDROW_R  Downward clear-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSAUROL_R , 'VN=           N_FSAUROL_R ;ON=FA83 ;VD=                    FSAUROL_R  Upward all-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSADROL_R , 'VN=           N_FSADROL_R ;ON=FA84 ;VD=                  FSADROL_R  Downward all-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLAUROL_R , 'VN=           N_FLAUROL_R ;ON=FA85 ;VD=                     FLAUROL_R  Upward all-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLADROL_R , 'VN=           N_FLADROL_R ;ON=FA86 ;VD=                   FLADROL_R  Downward all-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCUROL_R , 'VN=           N_FSCUROL_R ;ON=FC87 ;VD=                  FSCUROL_R  Upward clear-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCDROL_R , 'VN=           N_FSCDROL_R ;ON=FC88 ;VD=                FSCDROL_R  Downward clear-sky shortwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCUROL_R , 'VN=           N_FLCUROL_R ;ON=FC89 ;VD=                   FLCUROL_R  Upward clear-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCDROL_R , 'VN=           N_FLCDROL_R ;ON=FC90 ;VD=                 FLCDROL_R  Downward clear-sky longwave flux profile [units] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!C
!
        call gesdict (n, nk,             N_RDTROW_R , 'VN=            N_RDTROW_R ;ON=RT92 ;VD=                                               RDTROW_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RDTROL_R , 'VN=            N_RDTROL_R ;ON=RT93 ;VD=                                               RDTROL_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RDTROM_R , 'VN=            N_RDTROM_R ;ON=RT94 ;VD=                                               RDTROM_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_HRSROW_R , 'VN=            N_HRSROW_R ;ON=HS95 ;VD=                                               HRSROW_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_HRLROW_R , 'VN=            N_HRLROW_R ;ON=HL96 ;VD=                                               HRLROW_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_HRSCROW_R , 'VN=           N_HRSCROW_R ;ON=HS97 ;VD=                                              HRSCROW_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_HRLCROW_R , 'VN=           N_HRLCROW_R ;ON=HL98 ;VD=                                              HRLCROW_R  Description [units] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_FSGROL_R , 'VN=            N_FSGROL_R ;ON=FG00 ;VD=                                               FSGROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CSBROL_R , 'VN=            N_CSBROL_R ;ON=CB01 ;VD=                                               CSBROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSROL_R , 'VN=            N_FSSROL_R ;ON=FS02 ;VD=                                               FSSROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSSCROL_R , 'VN=           N_FSSCROL_R ;ON=FS03 ;VD=                                              FSSCROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CLBROL_R , 'VN=            N_CLBROL_R ;ON=CB04 ;VD=                                               CLBROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FLGROL_R , 'VN=            N_FLGROL_R ;ON=FG05 ;VD=                                               FLGROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FDLROL_R , 'VN=            N_FDLROL_R ;ON=FL06 ;VD=                                               FDLROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FDLCROL_R , 'VN=           N_FDLCROL_R ;ON=FL07 ;VD=                                              FDLCROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSRROL_R , 'VN=            N_FSRROL_R ;ON=FR08 ;VD=                                               FSRROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSRCROL_R , 'VN=           N_FSRCROL_R ;ON=FR09 ;VD=                                              FSRCROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSOROL_R , 'VN=            N_FSOROL_R ;ON=FO10 ;VD=                                               FSOROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_OLRROL_R , 'VN=            N_OLRROL_R ;ON=OR11 ;VD=                                               OLRROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_OLRCROL_R , 'VN=           N_OLRCROL_R ;ON=OR12 ;VD=                                              OLRCROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSLOROL_R , 'VN=           N_FSLOROL_R ;ON=FL13 ;VD=                                              FSLOROL_R  Description [units] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_CSBROT_R , 'VN=            N_CSBROT_R ;ON=CB15 ;VD=                                               CSBROT_R  Description [units] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CLBROT_R , 'VN=            N_CLBROT_R ;ON=CB16 ;VD=                                               CLBROT_R  Description [units] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSGROT_R , 'VN=            N_FSGROT_R ;ON=FG17 ;VD=                                               FSGROT_R  Description [units] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FLGROT_R , 'VN=            N_FLGROT_R ;ON=FG18 ;VD=                                               FLGROT_R  Description [units] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,               N_KTHROL , 'VN=              N_KTHROL ;ON=KH19 ;VD=                                                 KTHROL  Description [units] ;VS=row                                ;VB=p1' )
#endif
#if defined tprhs
!
        call gesdict (n, nk,               N_TTPROW , 'VN=              N_TTPROW ;ON= TTP ;VD=                          TTPROW  Total physics temperature tendency [K/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined qprhs
!
        call gesdict (n, nk,               N_QTPROW , 'VN=              N_QTPROW ;ON= QTP ;VD=                       QTPROW  Total physics moisture tendency [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
#endif
#if defined uprhs
!
        call gesdict (n, nk,               N_UTPROW , 'VN=              N_UTPROW ;ON= UTP ;VD=                                  UTPROW  Total zonal wind tendency [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined vprhs
!
        call gesdict (n, nk,               N_VTPROW , 'VN=              N_VTPROW ;ON= VTP ;VD=                             VTPROW  Total meridional wind tendency [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined qconsav
!
        call gesdict (n, nk,              N_QADDROW , 'VN=             N_QADDROW ;ON=QADD ;VD= QADDROW  Mean and variance of vertical integral of physics moisture sources ;VS=row*'//                     C_2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPHROW , 'VN=             N_QTPHROW ;ON=QTPH ;VD= QTPHROW  Mean and variance of vertical integral of moisture conservation [K ;VS=row*'//                     C_2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPFROW , 'VN=             N_QTPFROW ;ON=QTPF ;VD=                QTPFROW  Specific humidity due to hole-filling [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined tprhsc
!
        call gesdict (n, nk,              N_TTPCROW , 'VN=             N_TTPCROW ;ON=TTPC ;VD=        TTPCROW  Physics temperature tendency due to deep convection [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPKROW , 'VN=             N_TTPKROW ;ON=TTPK ;VD=     TTPKROW  Physics temperature tendency due to frictional heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPMROW , 'VN=             N_TTPMROW ;ON=TTPM ;VD=         TTPMROW  Physics temperature tendency due to shallow mixing [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPNROW , 'VN=             N_TTPNROW ;ON=TTPN ;VD= TTPNROW  Physics temperature tendency due to dry convective adjustment [K/s ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPPROW , 'VN=             N_TTPPROW ;ON=TTPP ;VD= TTPPROW  Physics temperature tendency due to large-scale condensation [K/se ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPVROW , 'VN=             N_TTPVROW ;ON=TTPV ;VD=     TTPVROW  Physics temperature tendency due to vertical diffusion [K/sec] ;VS=sls                                ;VB=p1' )
#endif
#if (defined (tprhsc) || defined (radforce))
!
        call gesdict (n, nk,              N_TTPLROW , 'VN=             N_TTPLROW ;ON=TTPL ;VD= TTPLROW  Physics temperature tendency due to longwave radiation heating [K/ ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPSROW , 'VN=             N_TTPSROW ;ON=TTPS ;VD= TTPSROW  Physics temperature tendency due to solar radiation heating [K/sec ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTSCROW , 'VN=             N_TTSCROW ;ON=TTSC ;VD=                                                TTSCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTLCROW , 'VN=             N_TTLCROW ;ON=TTLC ;VD=                                                TTLCROW  Description [units] ;VS=sls                                ;VB=p1' )
#endif
#if defined qprhsc
!
        call gesdict (n, nk,              N_QTPCROW , 'VN=             N_QTPCROW ;ON=QTPC ;VD= QTPCROW  Physics specific humidity tendency due to deep convection [(Kg/Kg) ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPMROW , 'VN=             N_QTPMROW ;ON=QTPM ;VD= QTPMROW  Physics specific humidity tendency due to shallow mixing [(Kg/Kg)/ ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPPROW , 'VN=             N_QTPPROW ;ON=QTPP ;VD= QTPPROW  Physics specific humidity tendency due to large- scale precipitati ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPVROW , 'VN=             N_QTPVROW ;ON=QTPV ;VD= QTPVROW  Physics specific humidity tendency due to vertical diffusion [(Kg/ ;VS=sls                                ;VB=p1' )
#endif
#if defined uprhsc
!
        call gesdict (n, nk,              N_UTPCROW , 'VN=             N_UTPCROW ;ON=UTPC ;VD=            UTPCROW  Physics u-wind tendency due to deep convection [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPGROW , 'VN=             N_UTPGROW ;ON=UTPG ;VD= UTPGROW  Physics u-wind tendency due to orographic gravity wave drag [m/sec ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPNROW , 'VN=             N_UTPNROW ;ON=UTPN ;VD= UTPNROW  Physics u-wind tendency due to non-orographic gravity wave drag [m ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPSROW , 'VN=             N_UTPSROW ;ON=UTPS ;VD=    UTPSROW  Physics u-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPVROW , 'VN=             N_UTPVROW ;ON=UTPV ;VD=         UTPVROW  Physics u-wind tendency due to vertical diffusion [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined vprhsc
!
        call gesdict (n, nk,              N_VTPCROW , 'VN=             N_VTPCROW ;ON=VTPC ;VD=            VTPCROW  Physics v-wind tendency due to deep convection [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPGROW , 'VN=             N_VTPGROW ;ON=VTPG ;VD= VTPGROW  Physics v-wind tendency due to orographic gravity wave drag [m/sec ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPNROW , 'VN=             N_VTPNROW ;ON=VTPN ;VD= VTPNROW  Physics v-wind tendency due to non-orographic gravity wave drag [m ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPSROW , 'VN=             N_VTPSROW ;ON=VTPS ;VD=    VTPSROW  Physics v-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPVROW , 'VN=             N_VTPVROW ;ON=VTPV ;VD=         VTPVROW  Physics v-wind tendency due to vertical diffusion [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined xconsav
!
        call gesdict (n, nk,              N_XADDROW , 'VN=             N_XADDROW ;ON=PAxx ;VD= XADDROW  Mean and variance of vertical integral of physics tracer sources/s ;VS=row*'//               C_2_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPHROW , 'VN=             N_XTPHROW ;ON=PHxx ;VD= XTPHROW  Mean and variance of vertical integral of tracer conservation [kg/ ;VS=row*'//               C_2_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPFROW , 'VN=             N_XTPFROW ;ON=PFxx ;VD=               XTPFROW  Physics tracer tendency due to hole fillling [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xprhs
!
        call gesdict (n, nk,               N_XTPROW , 'VN=              N_XTPROW ;ON=PTxx ;VD=                               XTPROW  Total physics tracer tendency [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xprhsc
!
        call gesdict (n, nk,              N_XTPCROW , 'VN=             N_XTPCROW ;ON=PCxx ;VD=             XTPCROW  Physics tracer tendency due to deep convection [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPMROW , 'VN=             N_XTPMROW ;ON=PMxx ;VD=              XTPMROW  Physics tracer tendency due to shallow mixing [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPPROW , 'VN=             N_XTPPROW ;ON=PPxx ;VD=    XTPPROW  Physics tracer tendency due to large-scale condensation [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPVROW , 'VN=             N_XTPVROW ;ON=PVxx ;VD=          XTPVROW  Physics tracer tendency due to vertical diffusion [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xtraconv
!
        call gesdict (n, nk,               N_BCDROW , 'VN=              N_BCDROW ;ON= BCD ;VD=                                        BCDROW  LCL for deep convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BCSROW , 'VN=              N_BCSROW ;ON= BCS ;VD=                                     BCSROW  LCL for shallow convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CAPEROW , 'VN=             N_CAPEROW ;ON=CAPE ;VD=                       CAPEROW  Convective Available Potential Energy [J/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDCBROW , 'VN=             N_CDCBROW ;ON=CDCB ;VD= CDCBROW  Counter for calculation of BCD and TCD (ie number of times a cloud ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CINHROW , 'VN=             N_CINHROW ;ON=CINH ;VD=                                CINHROW  Convective Inhibition factor [J/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSCBROW , 'VN=             N_CSCBROW ;ON=CSCB ;VD= CSCBROW  Counter for calculation of BCS and TCS (ie number of times a cloud ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DMCROW , 'VN=              N_DMCROW ;ON= DMC ;VD=                                                 DMCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCDROW , 'VN=             N_DMCDROW ;ON=DMCD ;VD=                                                DMCDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCUROW , 'VN=             N_DMCUROW ;ON=DMCU ;VD=                                                DMCUROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SMCROW , 'VN=              N_SMCROW ;ON= SMC ;VD=                                                 SMCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCDROW , 'VN=              N_TCDROW ;ON= TCD ;VD=                                  TCDROW  Cloud top for deep convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCSROW , 'VN=              N_TCSROW ;ON= TCS ;VD=                               TCSROW  Cloud top for shallow convection [Pa] ;VS=row                                ;VB=p1' )
#endif
#if defined xtrachem
!      REAL NOXDROW
!C
!
        call gesdict (n, nk,               N_DD4ROW , 'VN=              N_DD4ROW ;ON= DD4 ;VD=                                       DD4ROW  SO2 dry removal [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DOX4ROW , 'VN=             N_DOX4ROW ;ON=DOX4 ;VD=                     DOX4ROW  Sulphate production in gas phase [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DOXDROW , 'VN=             N_DOXDROW ;ON=DOXD ;VD=              DOXDROW  Daytime oxidation of DMS via OH radical [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ESDROW , 'VN=              N_ESDROW ;ON= ESD ;VD=                                                 ESDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFSROW , 'VN=             N_ESFSROW ;ON=ESFS ;VD=                                                ESFSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAISROW , 'VN=             N_EAISROW ;ON=EAIS ;VD=                                                EAISROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTSROW , 'VN=             N_ESTSROW ;ON=ESTS ;VD=                                                ESTSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFISROW , 'VN=             N_EFISROW ;ON=EFIS ;VD=                                                EFISROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFBROW , 'VN=             N_ESFBROW ;ON=ESFB ;VD=                                                ESFBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAIBROW , 'VN=             N_EAIBROW ;ON=EAIB ;VD=                                                EAIBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTBROW , 'VN=             N_ESTBROW ;ON=ESTB ;VD=                                                ESTBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFIBROW , 'VN=             N_EFIBROW ;ON=EFIB ;VD=                                                EFIBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFOROW , 'VN=             N_ESFOROW ;ON=ESFO ;VD=                                                ESFOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAIOROW , 'VN=             N_EAIOROW ;ON=EAIO ;VD=                                                EAIOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTOROW , 'VN=             N_ESTOROW ;ON=ESTO ;VD=                                                ESTOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFIOROW , 'VN=             N_EFIOROW ;ON=EFIO ;VD=                                                EFIOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDSLROW , 'VN=             N_EDSLROW ;ON=EDSL ;VD=                                                EDSLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDSOROW , 'VN=             N_EDSOROW ;ON=EDSO ;VD=                                                EDSOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESVCROW , 'VN=             N_ESVCROW ;ON=ESVC ;VD=                                                ESVCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESVEROW , 'VN=             N_ESVEROW ;ON=ESVE ;VD=                                                ESVEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NOXDROW , 'VN=             N_NOXDROW ;ON=NOXD ;VD=            NOXDROW  Nightime oxidation of DMS via NO3 radical [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDD4ROW , 'VN=             N_WDD4ROW ;ON=WDD4 ;VD=               WDD4ROW  SO2 wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDL4ROW , 'VN=             N_WDL4ROW ;ON=WDL4 ;VD=             WDL4ROW  SO2 wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDS4ROW , 'VN=             N_WDS4ROW ;ON=WDS4 ;VD=                                                WDS4ROW  Description [units] ;VS=row                                ;VB=p1' )
#ifndef pla
!
        call gesdict (n, nk,               N_DDDROW , 'VN=              N_DDDROW ;ON= DDD ;VD=                                                 DDDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDBROW , 'VN=              N_DDBROW ;ON= DDB ;VD=                                                 DDBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDOROW , 'VN=              N_DDOROW ;ON= DDO ;VD=                                                 DDOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDSROW , 'VN=              N_DDSROW ;ON= DDS ;VD=                                                 DDSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLDROW , 'VN=             N_WDLDROW ;ON=WDLD ;VD=                                                WDLDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLBROW , 'VN=             N_WDLBROW ;ON=WDLB ;VD=                                                WDLBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLOROW , 'VN=             N_WDLOROW ;ON=WDLO ;VD=                                                WDLOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLSROW , 'VN=             N_WDLSROW ;ON=WDLS ;VD=                                                WDLSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDDROW , 'VN=             N_WDDDROW ;ON=WDDD ;VD=                                                WDDDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDBROW , 'VN=             N_WDDBROW ;ON=WDDB ;VD=                                                WDDBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDOROW , 'VN=             N_WDDOROW ;ON=WDDO ;VD=                                                WDDOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDSROW , 'VN=             N_WDDSROW ;ON=WDDS ;VD=                                                WDDSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSDROW , 'VN=             N_WDSDROW ;ON=WDSD ;VD=                                                WDSDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSBROW , 'VN=             N_WDSBROW ;ON=WDSB ;VD=                                                WDSBROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSOROW , 'VN=             N_WDSOROW ;ON=WDSO ;VD=                                                WDSOROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSSROW , 'VN=             N_WDSSROW ;ON=WDSS ;VD=                                                WDSSROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DD6ROW , 'VN=              N_DD6ROW ;ON= DD6 ;VD=                                  DD6ROW  Sulphate dry removal [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHDROW , 'VN=              N_PHDROW ;ON= PHD ;VD=                PHDROW  PH of cloud water for deep convective clouds [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHLROW , 'VN=              N_PHLROW ;ON= PHL ;VD=                    PHLROW  PH of cloud water for large-scale clouds [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHSROW , 'VN=              N_PHSROW ;ON= PHS ;VD=             PHSROW  PH of cloud water for shallow convective clouds [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDHPROW , 'VN=             N_SDHPROW ;ON=SDHP ;VD= SDHPROW  Sulphate production in deep convection due to hydrogen peroxide [K ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDO3ROW , 'VN=             N_SDO3ROW ;ON=SDO3 ;VD=  SDO3ROW  Sulphate production in deep convection due to ozone [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLHPROW , 'VN=             N_SLHPROW ;ON=SLHP ;VD= SLHPROW  Sulphate production in stratiform clouds due to hydrogen peroxide  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLO3ROW , 'VN=             N_SLO3ROW ;ON=SLO3 ;VD= SLO3ROW  Sulphate production in stratiform clouds due to ozone [Kg/(m2-sec) ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSHPROW , 'VN=             N_SSHPROW ;ON=SSHP ;VD= SSHPROW  Sulphate production in shallow convection due to hydrogen peroxide ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSO3ROW , 'VN=             N_SSO3ROW ;ON=SSO3 ;VD= SSO3ROW  Sulphate production in shallow convection due to ozone [Kg/(m2-sec ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDD6ROW , 'VN=             N_WDD6ROW ;ON=WDD6 ;VD=          WDD6ROW  Sulphate wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDL6ROW , 'VN=             N_WDL6ROW ;ON=WDL6 ;VD=        WDL6ROW  Sulphate wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDS6ROW , 'VN=             N_WDS6ROW ;ON=WDS6 ;VD=       WDS6ROW  Sulphate wet removal due to shallow convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
#endif
#endif
#if (defined(pla) && defined(pam))
!
        call gesdict (n, nk,              N_SSLDROW , 'VN=             N_SSLDROW ;ON=SSLD ;VD=                                                SSLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RESSROW , 'VN=             N_RESSROW ;ON=RESS ;VD=                                                RESSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VESSROW , 'VN=             N_VESSROW ;ON=VESS ;VD=                                                VESSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DSLDROW , 'VN=             N_DSLDROW ;ON=DSLD ;VD=                                                DSLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REDSROW , 'VN=             N_REDSROW ;ON=REDS ;VD=                                                REDSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEDSROW , 'VN=             N_VEDSROW ;ON=VEDS ;VD=                                                VEDSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCLDROW , 'VN=             N_BCLDROW ;ON=BCLD ;VD=                                                BCLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REBCROW , 'VN=             N_REBCROW ;ON=REBC ;VD=                                                REBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEBCROW , 'VN=             N_VEBCROW ;ON=VEBC ;VD=                                                VEBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OCLDROW , 'VN=             N_OCLDROW ;ON=OCLD ;VD=                                                OCLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REOCROW , 'VN=             N_REOCROW ;ON=REOC ;VD=                                                REOCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEOCROW , 'VN=             N_VEOCROW ;ON=VEOC ;VD=                                                VEOCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_AMLDROW , 'VN=             N_AMLDROW ;ON=AMLD ;VD=                                                AMLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REAMROW , 'VN=             N_REAMROW ;ON=REAM ;VD=                                                REAMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEAMROW , 'VN=             N_VEAMROW ;ON=VEAM ;VD=                                                VEAMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FR1ROW , 'VN=              N_FR1ROW ;ON= FR1 ;VD=                                                 FR1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FR2ROW , 'VN=              N_FR2ROW ;ON= FR2 ;VD=                                                 FR2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZCDNROW , 'VN=             N_ZCDNROW ;ON=ZCDN ;VD=                                                ZCDNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCICROW , 'VN=             N_BCICROW ;ON=BCIC ;VD=                                                BCICROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OEDNROW , 'VN=             N_OEDNROW ;ON=OD79 ;VD=                                                OEDNROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OERCROW , 'VN=             N_OERCROW ;ON=OR80 ;VD=                                                OERCROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OIDNROW , 'VN=             N_OIDNROW ;ON=OD81 ;VD=                                                OIDNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OIRCROW , 'VN=             N_OIRCROW ;ON=OR82 ;VD=                                                OIRCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SVVBROW , 'VN=             N_SVVBROW ;ON=SV83 ;VD=                                                SVVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PSVVROW , 'VN=             N_PSVVROW ;ON=PV84 ;VD=                                                PSVVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SVMBROW , 'VN=             N_SVMBROW ;ON=SM85 ;VD=                                                SVMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SVCBROW , 'VN=             N_SVCBROW ;ON=SC86 ;VD=                                                SVCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNVBROW , 'VN=             N_PNVBROW ;ON=PV87 ;VD=                                                PNVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNMBROW , 'VN=             N_PNMBROW ;ON=PM88 ;VD=                                                PNMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNCBROW , 'VN=             N_PNCBROW ;ON=PC89 ;VD=                                                PNCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSVBROW , 'VN=             N_PSVBROW ;ON=PV90 ;VD=                                                PSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSMBROW , 'VN=             N_PSMBROW ;ON=PM91 ;VD=                                                PSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSCBROW , 'VN=             N_PSCBROW ;ON=PC92 ;VD=                                                PSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNVBROW , 'VN=             N_QNVBROW ;ON=QV93 ;VD=                                                QNVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNMBROW , 'VN=             N_QNMBROW ;ON=QM94 ;VD=                                                QNMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNCBROW , 'VN=             N_QNCBROW ;ON=QC95 ;VD=                                                QNCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSVBROW , 'VN=             N_QSVBROW ;ON=QV96 ;VD=                                                QSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSMBROW , 'VN=             N_QSMBROW ;ON=QM97 ;VD=                                                QSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSCBROW , 'VN=             N_QSCBROW ;ON=QC98 ;VD=                                                QSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QGVBROW , 'VN=             N_QGVBROW ;ON=QV99 ;VD=                                                QGVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QGMBROW , 'VN=             N_QGMBROW ;ON=QM00 ;VD=                                                QGMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QGCBROW , 'VN=             N_QGCBROW ;ON=QC01 ;VD=                                                QGCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QDVBROW , 'VN=             N_QDVBROW ;ON=QV02 ;VD=                                                QDVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QDMBROW , 'VN=             N_QDMBROW ;ON=QM03 ;VD=                                                QDMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QDCBROW , 'VN=             N_QDCBROW ;ON=QC04 ;VD=                                                QDCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONVBROW , 'VN=             N_ONVBROW ;ON=OV05 ;VD=                                                ONVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONMBROW , 'VN=             N_ONMBROW ;ON=OM06 ;VD=                                                ONMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONCBROW , 'VN=             N_ONCBROW ;ON=OC07 ;VD=                                                ONCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSVBROW , 'VN=             N_OSVBROW ;ON=OV08 ;VD=                                                OSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSMBROW , 'VN=             N_OSMBROW ;ON=OM09 ;VD=                                                OSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSCBROW , 'VN=             N_OSCBROW ;ON=OC10 ;VD=                                                OSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OGVBROW , 'VN=             N_OGVBROW ;ON=OV11 ;VD=                                                OGVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OGMBROW , 'VN=             N_OGMBROW ;ON=OM12 ;VD=                                                OGMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OGCBROW , 'VN=             N_OGCBROW ;ON=OC13 ;VD=                                                OGCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEVBROW , 'VN=             N_DEVBROW ;ON=DV14 ;VD=                                                DEVBROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PDEVROW , 'VN=             N_PDEVROW ;ON=PE15 ;VD=                                                PDEVROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEMBROW , 'VN=             N_DEMBROW ;ON=DM16 ;VD=                                                DEMBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DECBROW , 'VN=             N_DECBROW ;ON=DC17 ;VD=                                                DECBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DIVBROW , 'VN=             N_DIVBROW ;ON=DV18 ;VD=                                                DIVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PDIVROW , 'VN=             N_PDIVROW ;ON=PI19 ;VD=                                                PDIVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DIMBROW , 'VN=             N_DIMBROW ;ON=DM20 ;VD=                                                DIMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DICBROW , 'VN=             N_DICBROW ;ON=DC21 ;VD=                                                DICBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_REVBROW , 'VN=             N_REVBROW ;ON=RV22 ;VD=                                                REVBROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PREVROW , 'VN=             N_PREVROW ;ON=PE23 ;VD=                                                PREVROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_REMBROW , 'VN=             N_REMBROW ;ON=RM24 ;VD=                                                REMBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RECBROW , 'VN=             N_RECBROW ;ON=RC25 ;VD=                                                RECBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RIVBROW , 'VN=             N_RIVBROW ;ON=RV26 ;VD=                                                RIVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PRIVROW , 'VN=             N_PRIVROW ;ON=PI27 ;VD=                                                PRIVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RIMBROW , 'VN=             N_RIMBROW ;ON=RM28 ;VD=                                                RIMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RICBROW , 'VN=             N_RICBROW ;ON=RC29 ;VD=                                                RICBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SULIROW , 'VN=             N_SULIROW ;ON=SL30 ;VD=                                                SULIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSUIROW , 'VN=             N_RSUIROW ;ON=RU31 ;VD=                                                RSUIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSUIROW , 'VN=             N_VSUIROW ;ON=VU32 ;VD=                                                VSUIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1SUROW , 'VN=             N_F1SUROW ;ON=FS33 ;VD=                                                F1SUROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2SUROW , 'VN=             N_F2SUROW ;ON=FS34 ;VD=                                                F2SUROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCLIROW , 'VN=             N_BCLIROW ;ON=BL35 ;VD=                                                BCLIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RBCIROW , 'VN=             N_RBCIROW ;ON=RC36 ;VD=                                                RBCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCIROW , 'VN=             N_VBCIROW ;ON=VC37 ;VD=                                                VBCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1BCROW , 'VN=             N_F1BCROW ;ON=FB38 ;VD=                                                F1BCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2BCROW , 'VN=             N_F2BCROW ;ON=FB39 ;VD=                                                F2BCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OCLIROW , 'VN=             N_OCLIROW ;ON=OL40 ;VD=                                                OCLIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROCIROW , 'VN=             N_ROCIROW ;ON=RC41 ;VD=                                                ROCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOCIROW , 'VN=             N_VOCIROW ;ON=VC42 ;VD=                                                VOCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1OCROW , 'VN=             N_F1OCROW ;ON=FO43 ;VD=                                                F1OCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2OCROW , 'VN=             N_F2OCROW ;ON=FO44 ;VD=                                                F2OCROW  Description [units] ;VS=sls                                ;VB=p1' )
#if defined (xtrapla1)
!
        call gesdict (n, nk,              N_SNCNROW , 'VN=             N_SNCNROW ;ON=SNCN ;VD=                                                SNCNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSUNROW , 'VN=             N_SSUNROW ;ON=SSUN ;VD=                                                SSUNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SCNDROW , 'VN=             N_SCNDROW ;ON=SCND ;VD=                                                SCNDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SGSPROW , 'VN=             N_SGSPROW ;ON=SGSP ;VD=                                                SGSPROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CCNROW , 'VN=              N_CCNROW ;ON= CCN ;VD=                                                 CCNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC02ROW , 'VN=             N_CC02ROW ;ON=CC02 ;VD=                                                CC02ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC04ROW , 'VN=             N_CC04ROW ;ON=CC04 ;VD=                                                CC04ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC08ROW , 'VN=             N_CC08ROW ;ON=CC08 ;VD=                                                CC08ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC16ROW , 'VN=             N_CC16ROW ;ON=CC16 ;VD=                                                CC16ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CCNEROW , 'VN=             N_CCNEROW ;ON=CCNE ;VD=                                                CCNEROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACASROW , 'VN=             N_ACASROW ;ON=ACAS ;VD=                                                ACASROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACOAROW , 'VN=             N_ACOAROW ;ON=ACOA ;VD=                                                ACOAROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACBCROW , 'VN=             N_ACBCROW ;ON=ACBC ;VD=                                                ACBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACSSROW , 'VN=             N_ACSSROW ;ON=ACSS ;VD=                                                ACSSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACMDROW , 'VN=             N_ACMDROW ;ON=ACMD ;VD=                                                ACMDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_NTROW , 'VN=               N_NTROW ;ON= N00 ;VD=                                                  NTROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_N20ROW , 'VN=              N_N20ROW ;ON= N20 ;VD=                                                 N20ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_N50ROW , 'VN=              N_N50ROW ;ON= N50 ;VD=                                                 N50ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_N100ROW , 'VN=             N_N100ROW ;ON=N100 ;VD=                                                N100ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_N200ROW , 'VN=             N_N200ROW ;ON=N200 ;VD=                                                N200ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_WTROW , 'VN=               N_WTROW ;ON= W00 ;VD=                                                  WTROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_W20ROW , 'VN=              N_W20ROW ;ON= W20 ;VD=                                                 W20ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_W50ROW , 'VN=              N_W50ROW ;ON= W50 ;VD=                                                 W50ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_W100ROW , 'VN=             N_W100ROW ;ON=W100 ;VD=                                                W100ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_W200ROW , 'VN=             N_W200ROW ;ON=W200 ;VD=                                                W200ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RCRIROW , 'VN=             N_RCRIROW ;ON=RCRI ;VD=                                                RCRIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SUPSROW , 'VN=             N_SUPSROW ;ON=SUPS ;VD=                                                SUPSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HENRROW , 'VN=             N_HENRROW ;ON=HENR ;VD=                                                HENRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_O3FRROW , 'VN=             N_O3FRROW ;ON=O3FR ;VD=                                                O3FRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,            N_H2O2FRROW , 'VN=           N_H2O2FRROW ;ON=HPFR ;VD=                                              H2O2FRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WPARROW , 'VN=             N_WPARROW ;ON=WPAR ;VD=                                                WPARROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PM25ROW , 'VN=             N_PM25ROW ;ON=PM25 ;VD=                                                PM25ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PM10ROW , 'VN=             N_PM10ROW ;ON=PM10 ;VD=                                                PM10ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DM25ROW , 'VN=             N_DM25ROW ;ON=DM25 ;VD=                                                DM25ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DM10ROW , 'VN=             N_DM10ROW ;ON=DM10 ;VD=                                                DM10ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VNCNROW , 'VN=             N_VNCNROW ;ON=VNCN ;VD=                                                VNCNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASNROW , 'VN=             N_VASNROW ;ON=VASN ;VD=                                                VASNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCDROW , 'VN=             N_VSCDROW ;ON=VSCD ;VD=                                                VSCDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VGSPROW , 'VN=             N_VGSPROW ;ON=VGSP ;VD=                                                VGSPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAEROW , 'VN=             N_VOAEROW ;ON=VOAE ;VD=                                                VOAEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCEROW , 'VN=             N_VBCEROW ;ON=VBCE ;VD=                                                VBCEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASEROW , 'VN=             N_VASEROW ;ON=VASE ;VD=                                                VASEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDEROW , 'VN=             N_VMDEROW ;ON=VMDE ;VD=                                                VMDEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSEROW , 'VN=             N_VSSEROW ;ON=VSSE ;VD=                                                VSSEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAWROW , 'VN=             N_VOAWROW ;ON=VOAW ;VD=                                                VOAWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCWROW , 'VN=             N_VBCWROW ;ON=VBCW ;VD=                                                VBCWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASWROW , 'VN=             N_VASWROW ;ON=VASW ;VD=                                                VASWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDWROW , 'VN=             N_VMDWROW ;ON=VMDW ;VD=                                                VMDWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSWROW , 'VN=             N_VSSWROW ;ON=VSSW ;VD=                                                VSSWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOADROW , 'VN=             N_VOADROW ;ON=VOAD ;VD=                                                VOADROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCDROW , 'VN=             N_VBCDROW ;ON=VBCD ;VD=                                                VBCDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASDROW , 'VN=             N_VASDROW ;ON=VASD ;VD=                                                VASDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDDROW , 'VN=             N_VMDDROW ;ON=VMDD ;VD=                                                VMDDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSDROW , 'VN=             N_VSSDROW ;ON=VSSD ;VD=                                                VSSDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAGROW , 'VN=             N_VOAGROW ;ON=VOAG ;VD=                                                VOAGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCGROW , 'VN=             N_VBCGROW ;ON=VBCG ;VD=                                                VBCGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASGROW , 'VN=             N_VASGROW ;ON=VASG ;VD=                                                VASGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDGROW , 'VN=             N_VMDGROW ;ON=VMDG ;VD=                                                VMDGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSGROW , 'VN=             N_VSSGROW ;ON=VSSG ;VD=                                                VSSGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOACROW , 'VN=             N_VOACROW ;ON=VOAC ;VD=                                                VOACROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCCROW , 'VN=             N_VBCCROW ;ON=VBCC ;VD=                                                VBCCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASCROW , 'VN=             N_VASCROW ;ON=VASC ;VD=                                                VASCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDCROW , 'VN=             N_VMDCROW ;ON=VMDC ;VD=                                                VMDCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSCROW , 'VN=             N_VSSCROW ;ON=VSSC ;VD=                                                VSSCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASIROW , 'VN=             N_VASIROW ;ON=VASI ;VD=                                                VASIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS1ROW , 'VN=             N_VAS1ROW ;ON=VAS1 ;VD=                                                VAS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS2ROW , 'VN=             N_VAS2ROW ;ON=VAS2 ;VD=                                                VAS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS3ROW , 'VN=             N_VAS3ROW ;ON=VAS3 ;VD=                                                VAS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCCNROW , 'VN=             N_VCCNROW ;ON=VCCN ;VD=                                                VCCNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCNEROW , 'VN=             N_VCNEROW ;ON=VCNE ;VD=                                                VCNEROW  Description [units] ;VS=row                                ;VB=p1' )
#endif
#if defined (xtrapla2)
!
        call gesdict (n, nk,              N_CORNROW , 'VN=             N_CORNROW ;ON=CORN ;VD=                                                CORNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CORMROW , 'VN=             N_CORMROW ;ON=CORM ;VD=                                                CORMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN1ROW , 'VN=             N_RSN1ROW ;ON=RSN1 ;VD=                                                RSN1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM1ROW , 'VN=             N_RSM1ROW ;ON=RSM1 ;VD=                                                RSM1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN2ROW , 'VN=             N_RSN2ROW ;ON=RSN2 ;VD=                                                RSN2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM2ROW , 'VN=             N_RSM2ROW ;ON=RSM2 ;VD=                                                RSM2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN3ROW , 'VN=             N_RSN3ROW ;ON=RSN3 ;VD=                                                RSN3ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM3ROW , 'VN=             N_RSM3ROW ;ON=RSM3 ;VD=                                                RSM3ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDNUROW , 'VN=             N_SDNUROW ;ON=SN26 ;VD=                                                SDNUROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDMAROW , 'VN=             N_SDMAROW ;ON=SM27 ;VD=                                                SDMAROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDACROW , 'VN=             N_SDACROW ;ON=SA28 ;VD=                                                SDACROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDCOROW , 'VN=             N_SDCOROW ;ON=SC29 ;VD=                                                SDCOROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSSNROW , 'VN=             N_SSSNROW ;ON=SS30 ;VD=                                                SSSNROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMDNROW , 'VN=             N_SMDNROW ;ON=SD31 ;VD=                                                SMDNROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIANROW , 'VN=             N_SIANROW ;ON=SA32 ;VD=                                                SIANROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSSMROW , 'VN=             N_SSSMROW ;ON=SS33 ;VD=                                                SSSMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMDMROW , 'VN=             N_SMDMROW ;ON=SD34 ;VD=                                                SMDMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SEWMROW , 'VN=             N_SEWMROW ;ON=SW35 ;VD=                                                SEWMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSUMROW , 'VN=             N_SSUMROW ;ON=SU36 ;VD=                                                SSUMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SOCMROW , 'VN=             N_SOCMROW ;ON=SC37 ;VD=                                                SOCMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SBCMROW , 'VN=             N_SBCMROW ;ON=SC38 ;VD=                                                SBCMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIWMROW , 'VN=             N_SIWMROW ;ON=SW39 ;VD=                                                SIWMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDVLROW , 'VN=             N_SDVLROW ;ON=SV40 ;VD=                                                SDVLROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN1ROW , 'VN=             N_VRN1ROW ;ON=VRN1 ;VD=                                                VRN1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM1ROW , 'VN=             N_VRM1ROW ;ON=VRM1 ;VD=                                                VRM1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN2ROW , 'VN=             N_VRN2ROW ;ON=VRN2 ;VD=                                                VRN2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM2ROW , 'VN=             N_VRM2ROW ;ON=VRM2 ;VD=                                                VRM2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN3ROW , 'VN=             N_VRN3ROW ;ON=VRN3 ;VD=                                                VRN3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM3ROW , 'VN=             N_VRM3ROW ;ON=VRM3 ;VD=                                                VRM3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFAROW , 'VN=             N_DEFAROW ;ON=DEFA ;VD=                                                DEFAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFCROW , 'VN=             N_DEFCROW ;ON=DEFC ;VD=                                                DEFCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMACROW , 'VN=             N_DMACROW ;ON=DA49 ;VD=                                                DMACROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCOROW , 'VN=             N_DMCOROW ;ON=DC50 ;VD=                                                DMCOROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DNACROW , 'VN=             N_DNACROW ;ON=DA51 ;VD=                                                DNACROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DNCOROW , 'VN=             N_DNCOROW ;ON=DC52 ;VD=                                                DNCOROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFXROW , 'VN=             N_DEFXROW ;ON=DF53 ;VD=                                                DEFXROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFNROW , 'VN=             N_DEFNROW ;ON=DF54 ;VD=                                                DEFNROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
        call gesdict (n, nk,              N_TNSSROW , 'VN=             N_TNSSROW ;ON=TS55 ;VD=                                  TNSSROW  total number for sea salt [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TNMDROW , 'VN=             N_TNMDROW ;ON=TM56 ;VD=                              TNMDROW  total number for mineral dust [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TNIAROW , 'VN=             N_TNIAROW ;ON=TI57 ;VD=                  TNIAROW  total number for internally mixed aerosol [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMSSROW , 'VN=             N_TMSSROW ;ON=TS58 ;VD=                                  TMSSROW  total number for sea salt [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMMDROW , 'VN=             N_TMMDROW ;ON=TM59 ;VD=                                TMMDROW  total mass for mineral dust [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMOCROW , 'VN=             N_TMOCROW ;ON=TO60 ;VD=                              TMOCROW  total mass for organic carbon [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMBCROW , 'VN=             N_TMBCROW ;ON=TB61 ;VD=                                TMBCROW  total mass for black carbon [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMSPROW , 'VN=             N_TMSPROW ;ON=TS62 ;VD=                            TMSPROW  total mass for annonia sulphate [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SNSSROW , 'VN=             N_SNSSROW ;ON=SS63 ;VD=                      SNSSROW  number size distribution for sea salt [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SNMDROW , 'VN=             N_SNMDROW ;ON=SM64 ;VD=                       SNMDROW  number size distribution for mineral [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SNIAROW , 'VN=             N_SNIAROW ;ON=SI65 ;VD=      SNIAROW  number size distribution for internally mixed aerosol [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMSSROW , 'VN=             N_SMSSROW ;ON=SS66 ;VD=                        SMSSROW  mass size distribution for sea salt [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMMDROW , 'VN=             N_SMMDROW ;ON=SM67 ;VD=                    SMMDROW  mass size distribution for mineral dust [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMOCROW , 'VN=             N_SMOCROW ;ON=SO68 ;VD=                  SMOCROW  mass size distribution for organic carbon [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMBCROW , 'VN=             N_SMBCROW ;ON=SB69 ;VD=                    SMBCROW  mass size distribution for black carbon [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMSPROW , 'VN=             N_SMSPROW ;ON=SS70 ;VD=                SMSPROW  mass size distribution for annonia sulphate [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIWHROW , 'VN=             N_SIWHROW ;ON=SW71 ;VD=                        SIWHROW  water for internally mixed aerosols [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SEWHROW , 'VN=             N_SEWHROW ;ON=SW72 ;VD=                        SEWHROW  water for externally mixed aerosols [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
#endif
#endif
#if defined xtrals
!      REAL MLTIROW,MLTSROW
!
        call gesdict (n, nk,               N_AGGROW , 'VN=              N_AGGROW ;ON= AGG ;VD=                      AGGROW  Aggregation of cloud ice to snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_AUTROW , 'VN=              N_AUTROW ;ON= AUT ;VD=          AUTROW  Autoconversion of cloud liquid water to rain [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CNDROW , 'VN=              N_CNDROW ;ON= CND ;VD=                          CNDROW  Condensation and evaporation [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DEPROW , 'VN=              N_DEPROW ;ON= DEP ;VD=                               DEPROW  Removal and sublimation [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_EVPROW , 'VN=              N_EVPROW ;ON= EVP ;VD=                 EVPROW  Evaporation of rain water (clear-sky) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRHROW , 'VN=              N_FRHROW ;ON= FRH ;VD=                      FRHROW  Homogeneous freezing(T ? 238.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRKROW , 'VN=              N_FRKROW ;ON= FRK ;VD= FRKROW  Stochastic/heterogeneous freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRSROW , 'VN=              N_FRSROW ;ON= FRS ;VD=                 FRSROW  Contact freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_MLTIROW , 'VN=             N_MLTIROW ;ON=MLTI ;VD=                     MLTIROW  Melting of cloud ice(T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_MLTSROW , 'VN=             N_MLTSROW ;ON=MLTS ;VD=                          MLTSROW  Melting of snow(T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RACLROW , 'VN=             N_RACLROW ;ON=RACL ;VD=                     RACLROW  Accretion of cloud water by rain [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RAINROW , 'VN=             N_RAINROW ;ON=RAIN ;VD=   RAINROW  Rainfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SACIROW , 'VN=             N_SACIROW ;ON=SACI ;VD=                       SACIROW  Accretion of cloud ice by snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SACLROW , 'VN=             N_SACLROW ;ON=SACL ;VD=                     SACLROW  Accretion of cloud water by snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SNOWROW , 'VN=             N_SNOWROW ;ON=SNOW ;VD=   SNOWROW  Snowfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SUBROW , 'VN=              N_SUBROW ;ON= SUB ;VD=                      SUBROW  Sublimation of snow (T ? 275.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SEDIROW , 'VN=             N_SEDIROW ;ON=SEDI ;VD=                                                SEDIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLIQROW , 'VN=             N_RLIQROW ;ON=RLIQ ;VD=                                                RLIQROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RICEROW , 'VN=             N_RICEROW ;ON=RICE ;VD=                                                RICEROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLNCROW , 'VN=             N_RLNCROW ;ON= LNC ;VD=                                                RLNCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLIQROW , 'VN=             N_CLIQROW ;ON=CLIQ ;VD=                                                CLIQROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICEROW , 'VN=             N_CICEROW ;ON=CICE ;VD=                                                CICEROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLIQROL , 'VN=             N_RLIQROL ;ON=RI99 ;VD=                                                RLIQROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RICEROL , 'VN=             N_RICEROL ;ON=RC00 ;VD=                                                RICEROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLNCROL , 'VN=             N_RLNCROL ;ON=RN01 ;VD=                                                RLNCROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLIQROL , 'VN=             N_CLIQROL ;ON=CI02 ;VD=                                                CLIQROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICEROL , 'VN=             N_CICEROL ;ON=CC03 ;VD=                                                CICEROL  Description [units] ;VS=sls                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_VAGGROW , 'VN=             N_VAGGROW ;ON=VAGG ;VD=                             VAGGROW  Vertical integral of AGG [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAUTROW , 'VN=             N_VAUTROW ;ON=VAUT ;VD=                             VAUTROW  Vertical integral of AUT [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCNDROW , 'VN=             N_VCNDROW ;ON=VCND ;VD=                             VCNDROW  Vertical integral of CND [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VDEPROW , 'VN=             N_VDEPROW ;ON=VDEP ;VD=                             VDEPROW  Vertical integral of DEP [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEVPROW , 'VN=             N_VEVPROW ;ON=VEVP ;VD=                             VEVPROW  Vertical integral of EVP [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRHROW , 'VN=             N_VFRHROW ;ON=VFRH ;VD=                             VFRHROW  Vertical integral of FRH [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRKROW , 'VN=             N_VFRKROW ;ON=VFRK ;VD=                             VFRKROW  Vertical integral of FRK [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRSROW , 'VN=             N_VFRSROW ;ON=VFRS ;VD=                             VFRSROW  Vertical integral of FRS [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMLIROW , 'VN=             N_VMLIROW ;ON=VMLI ;VD=                            VMLIROW  Vertical integral of MLTI [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMLSROW , 'VN=             N_VMLSROW ;ON=VMLS ;VD=                            VMLSROW  Vertical integral of MLTS [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRCLROW , 'VN=             N_VRCLROW ;ON=VRCL ;VD=                            VRCLROW  Vertical integral of RACL [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCIROW , 'VN=             N_VSCIROW ;ON=VSCI ;VD=                            VSCIROW  Vertical integral of SACI [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCLROW , 'VN=             N_VSCLROW ;ON=VSCL ;VD=                            VSCLROW  Vertical integral of SACL [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSUBROW , 'VN=             N_VSUBROW ;ON=VSUB ;VD=                             VSUBROW  Vertical integral of SUB [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VSEDIROW , 'VN=            N_VSEDIROW ;ON=VSED ;VD=                                               VSEDIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RELIQROW , 'VN=            N_RELIQROW ;ON=RELL ;VD=                                               RELIQROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REICEROW , 'VN=            N_REICEROW ;ON=RELI ;VD=                                               REICEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDLIQROW , 'VN=           N_CLDLIQROW ;ON=CLD2 ;VD=                                              CLDLIQROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDICEROW , 'VN=           N_CLDICEROW ;ON=CLDI ;VD=                                              CLDICEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CTLNCROW , 'VN=            N_CTLNCROW ;ON=CTLN ;VD=                                               CTLNCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CLLNCROW , 'VN=            N_CLLNCROW ;ON=CLLN ;VD=                                               CLLNCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RELIQROL , 'VN=            N_RELIQROL ;ON=RL26 ;VD=                                               RELIQROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REICEROL , 'VN=            N_REICEROL ;ON=RI27 ;VD=                                               REICEROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDLIQROL , 'VN=           N_CLDLIQROL ;ON=CD28 ;VD=                                              CLDLIQROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDICEROL , 'VN=           N_CLDICEROL ;ON=CD29 ;VD=                                              CLDICEROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CTLNCROL , 'VN=            N_CTLNCROL ;ON=CL30 ;VD=                                               CTLNCROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CLLNCROL , 'VN=            N_CLLNCROL ;ON=CL31 ;VD=                                               CLLNCROL  Description [units] ;VS=row                                ;VB=p1' )
!
#endif
#if defined (aodpth)
!C
!
        call gesdict (n, nk,              N_EXB1ROW , 'VN=             N_EXB1ROW ;ON=EXB1 ;VD=                                                EXB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB2ROW , 'VN=             N_EXB2ROW ;ON=EXB2 ;VD=                                                EXB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB3ROW , 'VN=             N_EXB3ROW ;ON=EXB3 ;VD=                                                EXB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB4ROW , 'VN=             N_EXB4ROW ;ON=EXB4 ;VD=                                                EXB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB5ROW , 'VN=             N_EXB5ROW ;ON=EXB5 ;VD=                                                EXB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXBTROW , 'VN=             N_EXBTROW ;ON=EXBT ;VD=                                                EXBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB1ROW , 'VN=             N_ODB1ROW ;ON=ODB1 ;VD=                                                ODB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB2ROW , 'VN=             N_ODB2ROW ;ON=ODB2 ;VD=                                                ODB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB3ROW , 'VN=             N_ODB3ROW ;ON=ODB3 ;VD=                                                ODB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB4ROW , 'VN=             N_ODB4ROW ;ON=ODB4 ;VD=                                                ODB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB5ROW , 'VN=             N_ODB5ROW ;ON=ODB5 ;VD=                                                ODB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBTROW , 'VN=             N_ODBTROW ;ON=ODBT ;VD=                                                ODBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBVROW , 'VN=             N_ODBVROW ;ON=ODBV ;VD=                                                ODBVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB1ROW , 'VN=             N_OFB1ROW ;ON=OFB1 ;VD=                                                OFB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB2ROW , 'VN=             N_OFB2ROW ;ON=OFB2 ;VD=                                                OFB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB3ROW , 'VN=             N_OFB3ROW ;ON=OFB3 ;VD=                                                OFB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB4ROW , 'VN=             N_OFB4ROW ;ON=OFB4 ;VD=                                                OFB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB5ROW , 'VN=             N_OFB5ROW ;ON=OFB5 ;VD=                                                OFB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFBTROW , 'VN=             N_OFBTROW ;ON=OFBT ;VD=                                                OFBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB1ROW , 'VN=             N_ABB1ROW ;ON=ABB1 ;VD=                                                ABB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB2ROW , 'VN=             N_ABB2ROW ;ON=ABB2 ;VD=                                                ABB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB3ROW , 'VN=             N_ABB3ROW ;ON=ABB3 ;VD=                                                ABB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB4ROW , 'VN=             N_ABB4ROW ;ON=ABB4 ;VD=                                                ABB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB5ROW , 'VN=             N_ABB5ROW ;ON=ABB5 ;VD=                                                ABB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABBTROW , 'VN=             N_ABBTROW ;ON=ABBT ;VD=                                                ABBTROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXB1ROL , 'VN=             N_EXB1ROL ;ON=EB62 ;VD=                                                EXB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB2ROL , 'VN=             N_EXB2ROL ;ON=EB63 ;VD=                                                EXB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB3ROL , 'VN=             N_EXB3ROL ;ON=EB64 ;VD=                                                EXB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB4ROL , 'VN=             N_EXB4ROL ;ON=EB65 ;VD=                                                EXB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB5ROL , 'VN=             N_EXB5ROL ;ON=EB66 ;VD=                                                EXB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXBTROL , 'VN=             N_EXBTROL ;ON=EB67 ;VD=                                                EXBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB1ROL , 'VN=             N_ODB1ROL ;ON=OB68 ;VD=                                                ODB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB2ROL , 'VN=             N_ODB2ROL ;ON=OB69 ;VD=                                                ODB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB3ROL , 'VN=             N_ODB3ROL ;ON=OB70 ;VD=                                                ODB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB4ROL , 'VN=             N_ODB4ROL ;ON=OB71 ;VD=                                                ODB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB5ROL , 'VN=             N_ODB5ROL ;ON=OB72 ;VD=                                                ODB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBTROL , 'VN=             N_ODBTROL ;ON=OB73 ;VD=                                                ODBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBVROL , 'VN=             N_ODBVROL ;ON=OB74 ;VD=                                                ODBVROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB1ROL , 'VN=             N_OFB1ROL ;ON=OB75 ;VD=                                                OFB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB2ROL , 'VN=             N_OFB2ROL ;ON=OB76 ;VD=                                                OFB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB3ROL , 'VN=             N_OFB3ROL ;ON=OB77 ;VD=                                                OFB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB4ROL , 'VN=             N_OFB4ROL ;ON=OB78 ;VD=                                                OFB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB5ROL , 'VN=             N_OFB5ROL ;ON=OB79 ;VD=                                                OFB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFBTROL , 'VN=             N_OFBTROL ;ON=OB80 ;VD=                                                OFBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB1ROL , 'VN=             N_ABB1ROL ;ON=AB81 ;VD=                                                ABB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB2ROL , 'VN=             N_ABB2ROL ;ON=AB82 ;VD=                                                ABB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB3ROL , 'VN=             N_ABB3ROL ;ON=AB83 ;VD=                                                ABB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB4ROL , 'VN=             N_ABB4ROL ;ON=AB84 ;VD=                                                ABB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB5ROL , 'VN=             N_ABB5ROL ;ON=AB85 ;VD=                                                ABB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABBTROL , 'VN=             N_ABBTROL ;ON=AB86 ;VD=                                                ABBTROL  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXS1ROW , 'VN=             N_EXS1ROW ;ON=EXS1 ;VD=                                                EXS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS2ROW , 'VN=             N_EXS2ROW ;ON=EXS2 ;VD=                                                EXS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS3ROW , 'VN=             N_EXS3ROW ;ON=EXS3 ;VD=                                                EXS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS4ROW , 'VN=             N_EXS4ROW ;ON=EXS4 ;VD=                                                EXS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS5ROW , 'VN=             N_EXS5ROW ;ON=EXS5 ;VD=                                                EXS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXSTROW , 'VN=             N_EXSTROW ;ON=EXST ;VD=                                                EXSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS1ROW , 'VN=             N_ODS1ROW ;ON=ODS1 ;VD=                                                ODS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS2ROW , 'VN=             N_ODS2ROW ;ON=ODS2 ;VD=                                                ODS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS3ROW , 'VN=             N_ODS3ROW ;ON=ODS3 ;VD=                                                ODS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS4ROW , 'VN=             N_ODS4ROW ;ON=ODS4 ;VD=                                                ODS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS5ROW , 'VN=             N_ODS5ROW ;ON=ODS5 ;VD=                                                ODS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSTROW , 'VN=             N_ODSTROW ;ON=ODST ;VD=                                                ODSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSVROW , 'VN=             N_ODSVROW ;ON=ODSV ;VD=                                                ODSVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS1ROW , 'VN=             N_OFS1ROW ;ON=OFS1 ;VD=                                                OFS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS2ROW , 'VN=             N_OFS2ROW ;ON=OFS2 ;VD=                                                OFS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS3ROW , 'VN=             N_OFS3ROW ;ON=OFS3 ;VD=                                                OFS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS4ROW , 'VN=             N_OFS4ROW ;ON=OFS4 ;VD=                                                OFS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS5ROW , 'VN=             N_OFS5ROW ;ON=OFS5 ;VD=                                                OFS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSTROW , 'VN=             N_OFSTROW ;ON=OFST ;VD=                                                OFSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS1ROW , 'VN=             N_ABS1ROW ;ON=ABS1 ;VD=                                                ABS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS2ROW , 'VN=             N_ABS2ROW ;ON=ABS2 ;VD=                                                ABS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS3ROW , 'VN=             N_ABS3ROW ;ON=ABS3 ;VD=                                                ABS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS4ROW , 'VN=             N_ABS4ROW ;ON=ABS4 ;VD=                                                ABS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS5ROW , 'VN=             N_ABS5ROW ;ON=ABS5 ;VD=                                                ABS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABSTROW , 'VN=             N_ABSTROW ;ON=ABST ;VD=                                                ABSTROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXS1ROL , 'VN=             N_EXS1ROL ;ON=ES14 ;VD=                                                EXS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS2ROL , 'VN=             N_EXS2ROL ;ON=ES15 ;VD=                                                EXS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS3ROL , 'VN=             N_EXS3ROL ;ON=ES16 ;VD=                                                EXS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS4ROL , 'VN=             N_EXS4ROL ;ON=ES17 ;VD=                                                EXS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS5ROL , 'VN=             N_EXS5ROL ;ON=ES18 ;VD=                                                EXS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXSTROL , 'VN=             N_EXSTROL ;ON=ES19 ;VD=                                                EXSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS1ROL , 'VN=             N_ODS1ROL ;ON=OS20 ;VD=                                                ODS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS2ROL , 'VN=             N_ODS2ROL ;ON=OS21 ;VD=                                                ODS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS3ROL , 'VN=             N_ODS3ROL ;ON=OS22 ;VD=                                                ODS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS4ROL , 'VN=             N_ODS4ROL ;ON=OS23 ;VD=                                                ODS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS5ROL , 'VN=             N_ODS5ROL ;ON=OS24 ;VD=                                                ODS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSTROL , 'VN=             N_ODSTROL ;ON=OS25 ;VD=                                                ODSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSVROL , 'VN=             N_ODSVROL ;ON=OS26 ;VD=                                                ODSVROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS1ROL , 'VN=             N_OFS1ROL ;ON=OS27 ;VD=                                                OFS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS2ROL , 'VN=             N_OFS2ROL ;ON=OS28 ;VD=                                                OFS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS3ROL , 'VN=             N_OFS3ROL ;ON=OS29 ;VD=                                                OFS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS4ROL , 'VN=             N_OFS4ROL ;ON=OS30 ;VD=                                                OFS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS5ROL , 'VN=             N_OFS5ROL ;ON=OS31 ;VD=                                                OFS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSTROL , 'VN=             N_OFSTROL ;ON=OS32 ;VD=                                                OFSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS1ROL , 'VN=             N_ABS1ROL ;ON=AS33 ;VD=                                                ABS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS2ROL , 'VN=             N_ABS2ROL ;ON=AS34 ;VD=                                                ABS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS3ROL , 'VN=             N_ABS3ROL ;ON=AS35 ;VD=                                                ABS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS4ROL , 'VN=             N_ABS4ROL ;ON=AS36 ;VD=                                                ABS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS5ROL , 'VN=             N_ABS5ROL ;ON=AS37 ;VD=                                                ABS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABSTROL , 'VN=             N_ABSTROL ;ON=AS38 ;VD=                                                ABSTROL  Description [units] ;VS=row                                ;VB=p1' )
!C
#endif
#if defined use_cosp
!! COSP INPUT
!
        call gesdict (n, nk,              N_RMIXROW , 'VN=             N_RMIXROW ;ON=RMIX ;VD=                                          RMIXROW  RAIN MIXING RATIO [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMIXROW , 'VN=             N_SMIXROW ;ON=SMIX ;VD=                                          SMIXROW  SNOW MIXING RATIO [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RREFROW , 'VN=             N_RREFROW ;ON=RREF ;VD=                             RREFROW  RAIN EFFECTIVE PARTICLE RADIUS [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SREFROW , 'VN=             N_SREFROW ;ON=SREF ;VD=                             SREFROW  SNOW EFFECTIVE PARTICLE RADIUS [units] ;VS=sls                                ;VB=p1' )
#endif
#if defined (xtradust)
!
        call gesdict (n, nk,              N_DUWDROW , 'VN=             N_DUWDROW ;ON=DUWD ;VD=                                                DUWDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DUSTROW , 'VN=             N_DUSTROW ;ON=DUST ;VD=                                                DUSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DUTHROW , 'VN=             N_DUTHROW ;ON=DUTH ;VD=                                                DUTHROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_USMKROW , 'VN=             N_USMKROW ;ON=USMK ;VD=                                                USMKROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FALLROW , 'VN=             N_FALLROW ;ON=FALL ;VD=                                                FALLROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FA10ROW , 'VN=             N_FA10ROW ;ON=FA10 ;VD=                                                FA10ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FA2ROW , 'VN=              N_FA2ROW ;ON= FA2 ;VD=                                                 FA2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FA1ROW , 'VN=              N_FA1ROW ;ON= FA1 ;VD=                                                 FA1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GUSTROW , 'VN=             N_GUSTROW ;ON=GUST ;VD=                                                GUSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZSPDROW , 'VN=             N_ZSPDROW ;ON=ZSPD ;VD=                                                ZSPDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VGFRROW , 'VN=             N_VGFRROW ;ON=VGFR ;VD=                                                VGFRROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMFRROW , 'VN=             N_SMFRROW ;ON=SMFR ;VD=                                                SMFRROW  Description [units] ;VS=row                                ;VB=p1' )
#endif
#if defined x01
!
        call gesdict (n, nk,               N_X01ROW , 'VN=              N_X01ROW ;ON=X1xx ;VD=                   X01ROW  Physics tracer field #1 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x02
!
        call gesdict (n, nk,               N_X02ROW , 'VN=              N_X02ROW ;ON=X2xx ;VD=                   X02ROW  Physics tracer field #2 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x03
!
        call gesdict (n, nk,               N_X03ROW , 'VN=              N_X03ROW ;ON=X3xx ;VD=                   X03ROW  Physics tracer field #3 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x04
!
        call gesdict (n, nk,               N_X04ROW , 'VN=              N_X04ROW ;ON=X4xx ;VD=                   X04ROW  Physics tracer field #4 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x05
!
        call gesdict (n, nk,               N_X05ROW , 'VN=              N_X05ROW ;ON=X5xx ;VD=                   X05ROW  Physics tracer field #5 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x06
!
        call gesdict (n, nk,               N_X06ROW , 'VN=              N_X06ROW ;ON=X6xx ;VD=                   X06ROW  Physics tracer field #6 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x07
!
        call gesdict (n, nk,               N_X07ROW , 'VN=              N_X07ROW ;ON=X7xx ;VD=                   X07ROW  Physics tracer field #7 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x08
!
        call gesdict (n, nk,               N_X08ROW , 'VN=              N_X08ROW ;ON=X8xx ;VD=                   X08ROW  Physics tracer field #8 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x09
!
        call gesdict (n, nk,               N_X09ROW , 'VN=              N_X09ROW ;ON=X9xx ;VD=                   X09ROW  Physics tracer field #9 specified by user [units] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif

! BUS ENT
        call gesdict (n, nk, allwen  , 'VN=ALLWEN      ;ON=ALLW ;VD=NEAR-IR SURFACE ALBEDO, USED ONLY TO SET CSAL(2:4)           ;VS=row               ;VB=e1; IN=ALLW ' )
        call gesdict (n, nk, alswen  , 'VN=ALSWEN      ;ON=ALSW ;VD=VISIBLE SURFACE ALBEDO, USED ONLY TO SET CSAL(1)             ;VS=row               ;VB=e1; IN=ALSW ' )

        call gesdict (n, nk, hno3en  , 'VN=HNO3EN      ;ON=N3EN ;VD=ENT HNO3 CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=N3EN ' )
        call gesdict (n, nk, h2o2en  , 'VN=H2O2EN      ;ON=O2EN ;VD=ENT H2O2 CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=O2EN ' )
        call gesdict (n, nk, nh3en   , 'VN=NH3EN       ;ON=H3EN ;VD=ENT NH3  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=H3EN ' )
        call gesdict (n, nk, nh4en   , 'VN=NH4EN       ;ON=H4EN ;VD=ENT NH4  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=H4EN ' )
        call gesdict (n, nk, no3en   , 'VN=NO4EN       ;ON=NOEN ;VD=ENT NO3  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=NOEN ' )
        call gesdict (n, nk, ohen    , 'VN=OHEN        ;ON=OHEN ;VD=ENT OH   CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=OHEN ' )
        call gesdict (n, nk, o3en    , 'VN=O3EN        ;ON=O3EN ;VD=ENT O3   CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=O3EN ' )



! BUS DYN
        call gesdict (n, nk, gz_plus , 'VN=PW_GZ:P     ;ON=GZT  ;VD=geopotential at t+dt on momentum levels                      ;VS=slb               ;VB=d1;IN=GZ')
        call gesdict (n, nk, gz_moins, 'VN=PW_GZ:M     ;ON=GZM  ;VD=geopotential at t-dt on momentum levels                      ;VS=slb               ;VB=d1' )

        call gesdict (n, nk, humoins , 'VN=TR/hu:M     ;ON=H8   ;VD=specific humidity at t-dt                                    ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, huphytd , 'VN=phytd_hu    ;ON=QPHY ;VD=total Q tendency due to physics                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, huplus  , 'VN=TR/hu:P     ;ON=UH   ;VD=specific humidity at t+dt                                    ;VS=sls               ;VB=d1;IN=HU')


        call gesdict (n, nk, sigm    , 'VN=PW_PM:M     ;ON=SL   ;VD=local sigma values                                           ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, sigt    , 'VN=PW_PT:M     ;ON=SIGT ;VD=sigma thermo values                                          ;VS=sls               ;VB=d1' )

        call gesdict (n, nk, tmoins  , 'VN=PW_TT:M     ;ON=T8   ;VD=temperature at t-dt                                          ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, tphytd  , 'VN=phytd_tt    ;ON=TPHY ;VD=total T tendency due to physics                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, tplus   , 'VN=PW_TT:P     ;ON=2T   ;VD=temperature at t+dt                                          ;VS=sls               ;VB=d1;IN=TT')

        call gesdict (n, nk, umoins  , 'VN=PW_UU:M     ;ON=U8   ;VD=wind speed along-x at t-dt                                   ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, uphytd  , 'VN=phytd_uu    ;ON=UPHY ;VD=total U tendency due to physics                              ;VS=slb               ;VB=v1' )
        call gesdict (n, nk, uplus   , 'VN=PW_UU:P     ;ON=UP   ;VD=wind speed along-x at t+dt                                   ;VS=slb               ;VB=d1;IN=UU')

        call gesdict (n, nk, vmoins  , 'VN=PW_VV:M     ;ON=V8   ;VD=wind speed along-y at t-dt                                   ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, vphytd  , 'VN=phytd_vv    ;ON=VPHY ;VD=total V tendency due to physics                              ;VS=slb               ;VB=v1' )
        call gesdict (n, nk, vplus   , 'VN=PW_VV:P     ;ON=VP   ;VD=wind speed along-y at t+dt                                   ;VS=slb               ;VB=d1;IN=VV')
        call gesdict (n, nk, wplus   , 'VN=PW_WZ:P     ;ON=WP  ;VD=wind speed along-z at t+dt                                    ;VS=sls               ;VB=d1; IN=WW')

        call gesdict (n, nk, me_moins,     'VN=PW_ME:M      ;ON=MEM ;VD=driver topography at t-dt                      ;VS=row                    ;VB=d1')
        call gesdict (n, nk, p0_moins,     'VN=PW_P0:M      ;ON=P0M ;VD=driver surface pressure at t-dt                ;VS=row                    ;VB=d1')

        call gesdict (n, nk, dlat    , 'VN=dlat        ;ON=LA   ;VD=latitude                                                     ;VS=row               ;VB=p1' )
        call gesdict (n, nk, dlon    , 'VN=dlon        ;ON=LO   ;VD=longitude                                                    ;VS=row               ;VB=p1' )
        call gesdict (n, nk, dxdy    , 'VN=dxdy        ;ON=DX   ;VD=area of each model grid tile                                 ;VS=row               ;VB=p1' )
        call gesdict (n, nk, tdmask  , 'VN=tdmask      ;ON=BUMP ;VD=Horizontal weight for tendency application                   ;VS=row               ;VB=p1' )

        call gesdict (n, nk, ssamoins , 'VN=TR/ssa:M   ;ON=TRM1  ;VD=advective tracer number 1 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ssaphytd, 'VN=phytd_ssa   ;ON=TRT1  ;VD=advective tracer tendency number 1                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ssaplus , 'VN=TR/ssa:P    ;ON=TRP1  ;VD=advective tracer number 1 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, sscmoins , 'VN=TR/ssc:M   ;ON=TRM2  ;VD=advective tracer number 2 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, sscphytd, 'VN=phytd_ssc   ;ON=TRT2  ;VD=advective tracer tendency number 2                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, sscplus , 'VN=TR/ssc:P    ;ON=TRP2  ;VD=advective tracer number 2 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, duamoins , 'VN=TR/dua:M   ;ON=TRM3  ;VD=advective tracer number 3 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, duaphytd, 'VN=phytd_dua   ;ON=TRT3  ;VD=advective tracer tendency number 3                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, duaplus , 'VN=TR/dua:P    ;ON=TRP3  ;VD=advective tracer number 3 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, ducmoins , 'VN=TR/duc:M   ;ON=TRM4  ;VD=advective tracer number 4 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ducphytd, 'VN=phytd_duc   ;ON=TRT4  ;VD=advective tracer tendency number 4                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ducplus , 'VN=TR/duc:P    ;ON=TRP4  ;VD=advective tracer number 4 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, dmsmoins , 'VN=TR/dms:M   ;ON=TRM5  ;VD=advective tracer number 5 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, dmsphytd, 'VN=phytd_dms   ;ON=TRT5  ;VD=advective tracer tendency number 5                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, dmsplus , 'VN=TR/dms:P    ;ON=TRP5  ;VD=advective tracer number 5 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, so2moins , 'VN=TR/so2:M   ;ON=TRM6  ;VD=advective tracer number 6 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, so2phytd, 'VN=phytd_so2   ;ON=TRT6  ;VD=advective tracer tendency number 6                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, so2plus , 'VN=TR/so2:P    ;ON=TRP6  ;VD=advective tracer number 6 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, so4moins , 'VN=TR/so4:M   ;ON=TRM7  ;VD=advective tracer number 7 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, so4phytd, 'VN=phytd_so4   ;ON=TRT7  ;VD=advective tracer tendency number 7                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, so4plus , 'VN=TR/so4:P    ;ON=TRP7  ;VD=advective tracer number 7 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, bcomoins , 'VN=TR/bco:M   ;ON=TRM8  ;VD=advective tracer number 8 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, bcophytd, 'VN=phytd_bco   ;ON=TRT8  ;VD=advective tracer tendency number 8                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, bcoplus , 'VN=TR/bco:P    ;ON=TRP8  ;VD=advective tracer number 8 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, bcymoins , 'VN=TR/bcy:M   ;ON=TRM9  ;VD=advective tracer number 9 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, bcyphytd, 'VN=phytd_bcy   ;ON=TRT9  ;VD=advective tracer tendency number 9                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, bcyplus , 'VN=TR/bcy:P    ;ON=TRP9  ;VD=advective tracer number 9 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, ocomoins , 'VN=TR/oco:M   ;ON=TRMA  ;VD=advective tracer number 10 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ocophytd, 'VN=phytd_oco   ;ON=TRTA  ;VD=advective tracer tendency number 10                              ;VS=sls               ;VB=v1' )

        call gesdict (n, nk, ocymoins , 'VN=TR/ocy:M   ;ON=TRMB  ;VD=advective tracer number 11 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ocyphytd, 'VN=phytd_ocy   ;ON=TRTB  ;VD=advective tracer tendency number 11                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ocyplus , 'VN=TR/ocy:P    ;ON=TRPB  ;VD=advective tracer number 11 at t+dt                                    ;VS=sls               ;VB=d1')

#if defined (carbon)
        call gesdict (n, nk, co2moins , 'VN=TR/co2:M   ;ON=TRMC  ;VD=advective tracer number 12 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, co2phytd, 'VN=phytd_co2   ;ON=TRTC  ;VD=advective tracer tendency number 12                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, co2plus , 'VN=TR/co2:P    ;ON=TRPC  ;VD=advective tracer number 12 at t+dt                                    ;VS=sls               ;VB=d1')
#endif
        call gesdict (n, nk, trnmoins , 'VN=TR/trn:M   ;ON=TRMD  ;VD=advective tracer number 13 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, trnphytd, 'VN=phytd_trn   ;ON=TRTD  ;VD=advective tracer tendency number 13                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, trnplus , 'VN=TR/trn:P    ;ON=TRPD  ;VD=advective tracer number 13 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, tpbmoins , 'VN=TR/tpb:M   ;ON=TRME  ;VD=advective tracer number 14 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, tpbphytd, 'VN=phytd_tpb   ;ON=TRTE  ;VD=advective tracer tendency number 14                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, tpbplus , 'VN=TR/tpb:P    ;ON=TRPE  ;VD=advective tracer number 14 at t+dt                                    ;VS=sls               ;VB=d1' )

        call gesdict (n, nk, lwc     , 'VN=LWC         ;ON=LWC  ;VD=non advective tracer number 1 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, iwc     , 'VN=IWC         ;ON=IWC  ;VD=non advective tracer number 2 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, hpo     , 'VN=HPO         ;ON=HPO  ;VD=non advective tracer number 3 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, H2O     , 'VN=H2O         ;ON=H2O  ;VD=non advective tracer number 4 ;VS=sls               ;VB=p1' )

        call gesdict (n, nk, seed1      , 'VN=RSEED1          ;ON=SED1   ;VD=random seed number 1                                                ;VS=row               ;VB=d1') 

        call gesdict (n, nk, seed2      , 'VN=RSEED2          ;ON=SED2   ;VD=random seed number 2                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seed3      , 'VN=RSEED3          ;ON=SED3   ;VD=random seed number 3                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seed4      , 'VN=RSEED4          ;ON=SED4   ;VD=random seed number 4                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seedt      , 'VN=RSEEDT          ;ON=SEDT   ;VD=random seed number total                                                ;VS=row*4               ;VB=p1' )


!QMW        call update_tr_attributes2(phytracers_list_S, maxtracers)

        return

     End Subroutine phybusinit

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
