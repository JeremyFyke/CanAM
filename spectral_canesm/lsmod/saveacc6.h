#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

C     * Mar 23/2019 - J. Cole     - Save site data for CFMIP/CMIP6
C     * Nov 02/2018 - J. Cole     - Add radiative flux profiles
C     * Nov 20/2018 - M.Lazare.   - Ensure ECO2PAK and ECO2PAL are defined for all cases.
C     * Nov 07/2018 - M.Lazare.   - Added GSNO and FNLA.
C     *                           - Added 3HR save fields.
C     *                           - Now save all tiled fields, SIC and SICN
C     *                             at (LSGG.OR.LSBEG) frequency.
C     * Aug 14/2018 - M.Lazare.   - Remove GTPAL.
C     * Aug 14/2018 - M.Lazare.   - Remove {GTM,SICP,SICM,SICNP,SICM}.
C     * Jul 30/2018 - M.Lazare.   - Unused {FMI,GC} removed.
C     * Mar 09/2018 - M.Lazare.   - BEG changed from PAK to PAL
C     *                             and BWG removed.
C     * Mar 04/2018 - M.Lazare.   Remove unused IOCEAN=0 section.
C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
C     *                             PAL/ROL.
C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
C     * Apr 19/2018 - M.Lazare.    - Add FCOO and ECO2.
C     * Feb 06/2018 - M.Lazare.    - Add {FTOX,FTOY} and {TDOX,TDOY}.
C     * Aug 10/2017 - M.Lazare.    Add lakes saving.
C     * Aug 07/2017 - M.Lazare.    Initial Git verison.
C     * Aug 10/2017 - M.Lazare.    - Add saving of {FNPAT,TNPAT,RHONPAT,BCSNPAT,REFPAT}
C     *                              under cpp control of saving tiled
C     *                              fields.
C     *                            - {PHLPAK,PHSPAK,PHDPAK) are not
C     *                              accumulated for now, so zeroing
C     *                              removed.
C     *                            - Add lakes fields.
C     * Aug 07/2017 - M.Lazare.    - Initial Git version.
C     * Mar 14/2015 - M.Lazare/    New version for gcm18:
C     *               K.Vonsalzen/ - Add (for NEMO/CICE support):
C     *               J.Cole.        HFLIPAL,BEGIPAL,BEGOPAL,BWGOPAL,
C     *                              HSEAPAL,OBEGPAL,OBWGPAL,RAINSPAL,SNOWSPAL.
C     *                            - Bugfixes for ISCCP fields and additions
C     *                              for CALIPSO and MODIS.
C     * Jul 10/2013 - M.Lazare/    PREVIOUS VERSION SAVEACC5 FOR GCM17:
C     *               K.Vonsalzen/
C     *               J.Cole.
C     *                            - Extra diagnostic microphysics
C     *                              fields added:
C     *                              {SEDI,RLIQ,RICE,RLNC,CLIQ,CICE,
C     *                               VSEDI,RELIQ,REICE,CLDLIQ,CLDICE,CTLNC,CLLNC}.
C     *                            - Added: GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
C     *                            - Many new aerosol diagnostic fields
C     *                              for PAM, including those for cpp options:
C     *                              "pfrc", "xtrapla1" and "xtrapla2".
C     *                            - The following fields were removed
C     *                              from the "aodpth" cpp option:
C     *                              {SAB1,SAB2,SAB3,SAB4,SAB5,SABT} and
C     *                              {SAS1,SAS2,SAS3,SAS4,SAS5,SAST},
C     *                              (both PAK and PAL).
C     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION SAVEACC4 FOR GCM16:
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
C     * MAY 04/2010 - M.LAZARE.    PREVIOUS VERSION SAVEACC3I FOR GCM15I:
C     *                            - ADD/REMOVE FIELDS (SEE OTHER
C     *                              COMMON DECKS FOR DETAILS).
C     *                            - UPDATE DIRECTIVES TURNED INTO
C     *                              CPP DIRECTIVES.
C     * FEB 20/2009 - K.VONSALZEN/ PREVIOUS VERSION SAVEACC3H FOR GCM15H:
C     *               M.LAZARE.    - ADD NEW FIELDS FOR EMISSIONS: EOFF,
C     *                              EBFF,EOBB,EBBB.
C     *                            - ADD NEW FIELDS FOR DIAGNOSTICS OF
C     *                              CONSERVATION: QTPT,XTPT.
C     *                            - ADD NEW FIELD FOR CHEMISTRY: SFRC.
C     *                            - ADD NEW DIAGNOSTIC CLOUD FIELD
C     *                              (USING OPTICAL DEPTH CUTOFF): CLDO.
C     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION SAVEACC3G FOR GCM15G:
C     *               M.LAZARE/    - ADD NEW RADIATIVE FORCING ARRAYS
C     *               X.MA/          (UNDER CONTROL OF "%DF RADFORCE").
C     *               K.VONSALZEN. - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
C     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
C     *                              TDEM->EDSO (UNDER CONTROL OF
C     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
C     *                              AND INSTANTANEOUS CLWT,CIDT.
C     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM.
C     * JAN 11/2006 - J.COLE/      PREVIOUS VERSION SAVEACC3F FOR GCM15F:
C     *               M.LAZARE.    ADD ISCCP SIMULATOR FIELDS FROM JASON.
C     * NOV 26/2006 - M.LAZARE.    TWO EXTRA NEW FIELDS ("DMC" AND "SMC")
C     *                            UNDER CONTROL OF "%IF DEF,XTRACONV".
C     * SEP 11/2006 - M.LAZARE.    - CALLS "NAME2" INSTEAD OF "NAME".
C     *                            - SAVED NAME OF CSCBPAK NOW CONSISTENT
C     *                              (IE "CSCB") INSTEAD OF "SDCB".
C     * DEC 15/2005 - M.LAZARE/    PREVIOUS VERSION FOR GCM15D/E:
C     *               K.VONSALZEN. - ADD MONTHLY ACCUMULATION FIELDS (IE
C     *                              PAM/ROM) FOR PWAT,QTPH,QTPF,XTVI,XTPH,
C     *                              XTPF, FOR NEW MOISTURE/TRACER
C     *                              CONSERVATION DIAGNOSTICS.
C     *                            - BUGFIXES FOR XADDPAK AND QTPHPAK SAVINGS.
C
#if defined isavdts
C     * IF AT A NEW DAY BOUNDARY (NSECS=0), REDEFINE "IMDH" TO BE
C     * IN FORMAT "MMDD24"(WHERE "DD" IS THE PREVIOUS DAY), USING
C     * INFORMATION FROM PREVIOUS STEPS' "IMDH" (STORED IN "IMDHO"
C     * DEFINED JUST BEFORE CALL TO GCMTYM2). THIS WILL BE APPLIED
C     * IN THE ENSUING ROUTINES THROUGH THE "KEEPTIM" COMMON BLOCK
C     * AND "IMDH" WILL BE RESET BACK AT THE END OF THIS COMMON DECK.
C
      IF(NSECS.EQ.0)                                  THEN
         IMDHN=IMDH
         IMDO=IMDHO/100
         IMDH=IMDO*100 + 24
      ENDIF
#endif
#if defined (agcm_ctem)
C
C     * DEFINE TIME LABEL FOR CTEM RESTART AND OUTPUT FILES.
C     * SAVE CTEM OUTPUT.
C
      IYMD = IYEARO*10000+IMDHO/100
      IF (LSDAY)                                                 THEN
#include "save_ctem.h"
      ENDIF
#endif

C     * SAVE SCREEN LEVEL FIELDS ON FILE NUPR EVERY ISDAY STEPS.

      IF (LSDAY)                                                 THEN
          K=KOUNT
          CALL PUTGGB3(SRHNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SRHN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(SRHXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SRHX")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(STMXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("STMX")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(STMNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("STMN")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3( SWXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" SWX")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(SWXUPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SWXU")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(SWXVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SWXV")
     1                       , 1,GLL,WRKS)
      ENDIF

C     * SAVE SELECTED FIELDS ON FILE NU3HR EVERY IS3HR (3-HOUR) STEPS.

      IF (LS3HR) THEN
         K=KOUNT
         CALL PUTGGB3(CLDT3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CLDT"),1,GLL,WRKS)
         CALL PUTGGB3( HFL3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" HFL"),1,GLL,WRKS)
         CALL PUTGGB3( HFS3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" HFS"),1,GLL,WRKS)
         CALL PUTGGB3( ROF3HPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" ROF"),1,GLL,WRKS)
         CALL PUTGGB3( WGL3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" WGL"),1,GLL,WRKS)
         CALL PUTGGB3( WGF3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" WGF"),1,GLL,WRKS)
         CALL PUTGGB3( PCP3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" PCP"),1,GLL,WRKS)
         CALL PUTGGB3(PCPC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCPC"),1,GLL,WRKS)
         CALL PUTGGB3(PCPL3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCPL"),1,GLL,WRKS)
         CALL PUTGGB3(PCPS3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCPS"),1,GLL,WRKS)
         CALL PUTGGB3(PCPN3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCPN"),1,GLL,WRKS)
         CALL PUTGGB3( FDL3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FDL"),1,GLL,WRKS)
         CALL PUTGGB3(FDLC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FDLC"),1,GLL,WRKS)
         CALL PUTGGB3( FLG3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FLG"),1,GLL,WRKS)
         CALL PUTGGB3( FSS3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FSS"),1,GLL,WRKS)
         CALL PUTGGB3(FSSC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSSC"),1,GLL,WRKS)
         CALL PUTGGB3( FSD3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FSD"),1,GLL,WRKS)
         CALL PUTGGB3( FSG3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FSG"),1,GLL,WRKS)
         CALL PUTGGB3(FSGC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSGC"),1,GLL,WRKS)
         CALL PUTGGB3(  SQ3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("  SQ"),1,GLL,WRKS)
         CALL PUTGGB3(  ST3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" STA"),1,GLL,WRKS)
         CALL PUTGGB3(  SU3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" SUA"),1,GLL,WRKS)
         CALL PUTGGB3(  SV3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" SVA"),1,GLL,WRKS)
         CALL PUTGGB3( OLR3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" OLR"),1,GLL,WRKS)
         CALL PUTGGB3( FSR3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FSR"),1,GLL,WRKS)
         CALL PUTGGB3(OLRC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("OLRC"),1,GLL,WRKS)
         CALL PUTGGB3(FSRC3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSRC"),1,GLL,WRKS)
         CALL PUTGGB3(FSO3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" FSO"),1,GLL,WRKS)
         CALL PUTGGB3(PWAT3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PWAT"),1,GLL,WRKS)
         CALL PUTGGB3(CLWT3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CLWT"),1,GLL,WRKS)
         CALL PUTGGB3(CICT3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CICT"),1,GLL,WRKS)
         CALL PUTGGB3(PMSL3HPAK,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PMSL"),1,GLL,WRKS)

         DO M=1,IM
           CALL PUTGGB3(GTPAT  (1,M),LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                  NC4TO8(" GTT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(FAREPAT(1,M),LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                  NC4TO8("FARE"),M,GLL,WRKS)
         ENDDO
C
         CALL PKZEROS2(CLDT3HPAK,IJPAK,   1)
         CALL PKZEROS2( HFL3HPAK,IJPAK,   1)
         CALL PKZEROS2( HFS3HPAK,IJPAK,   1)
         CALL PKZEROS2( ROF3HPAL,IJPAK,   1)
         CALL PKZEROS2( PCP3HPAK,IJPAK,   1)
         CALL PKZEROS2(PCPC3HPAK,IJPAK,   1)
         CALL PKZEROS2(PCPL3HPAK,IJPAK,   1)
         CALL PKZEROS2(PCPS3HPAK,IJPAK,   1)
         CALL PKZEROS2(PCPN3HPAK,IJPAK,   1)
         CALL PKZEROS2( FDL3HPAK,IJPAK,   1)
         CALL PKZEROS2(FDLC3HPAK,IJPAK,   1)
         CALL PKZEROS2( FLG3HPAK,IJPAK,   1)
         CALL PKZEROS2( FSS3HPAK,IJPAK,   1)
         CALL PKZEROS2(FSSC3HPAK,IJPAK,   1)
         CALL PKZEROS2( FSD3HPAK,IJPAK,   1)
         CALL PKZEROS2( FSG3HPAK,IJPAK,   1)
         CALL PKZEROS2(FSGC3HPAK,IJPAK,   1)

         CALL PKZEROS2(OLR3HPAK,IJPAK,    1)
         CALL PKZEROS2(FSR3HPAK,IJPAK,    1)
         CALL PKZEROS2(OLRC3HPAK,IJPAK,   1)
         CALL PKZEROS2(FSRC3HPAK,IJPAK,   1)
         CALL PKZEROS2(FSO3HPAK,IJPAK,    1)
         CALL PKZEROS2(PWAT3HPAK,IJPAK,   1)
         CALL PKZEROS2(CLWT3HPAK,IJPAK,   1)
         CALL PKZEROS2(CICT3HPAK,IJPAK,   1)
         CALL PKZEROS2(PMSL3HPAK,IJPAK,   1)
         CALL PKZEROS2(ST3HPAK,IJPAK,     1)
         CALL PKZEROS2(SU3HPAK,IJPAK,     1)
         CALL PKZEROS2(SV3HPAK,IJPAK,     1)

C
C Sampled fields
C
         CALL PUTGGB3(STPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("  ST"),1,GLL,WRKS)
         CALL PUTGGB3(SUPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("  SU"),1,GLL,WRKS)
         CALL PUTGGB3(SVPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("  SV"),1,GLL,WRKS)
         CALL PUTGGB3(SWPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" SWI"),1,GLL,WRKS)
         CALL PUTGGB3(SRHPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("SRHI"),1,GLL,WRKS)
         CALL PUTGGB3(PCPPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCPI"),1,GLL,WRKS)
         CALL PUTGGB3(PCPNPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCNI"),1,GLL,WRKS)
         CALL PUTGGB3(PCPCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PCCI"),1,GLL,WRKS)
         CALL PUTGGB3(QFSIPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("QFSI"),1,GLL,WRKS)
         CALL PUTGGB3(QFNPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("QFNI"),1,GLL,WRKS)
         CALL PUTGGB3(QFVFPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("QFVI"),1,GLL,WRKS)
         CALL PUTGGB3(UFSINSTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("UFSI"),1,GLL,WRKS)
         CALL PUTGGB3(VFSINSTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("VFSI"),1,GLL,WRKS)
         CALL PUTGGB3(HFLIPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("HFLI"),1,GLL,WRKS)
         CALL PUTGGB3(HFSIPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("HFSI"),1,GLL,WRKS)
         CALL PUTGGB3(FDLPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FDLI"),1,GLL,WRKS)
         CALL PUTGGB3(FLGPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FLGI"),1,GLL,WRKS)
         CALL PUTGGB3(FSSPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSSI"),1,GLL,WRKS)
         CALL PUTGGB3(FSGPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSGI"),1,GLL,WRKS)
         CALL PUTGGB3(FSSCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSCI"),1,GLL,WRKS)
         CALL PUTGGB3(FSGCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FGCI"),1,GLL,WRKS)
         CALL PUTGGB3(FDLCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FLCI"),1,GLL,WRKS)
         CALL PUTGGB3(FSOPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSOI"),1,GLL,WRKS)
         CALL PUTGGB3(FSRPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FSRI"),1,GLL,WRKS)
         CALL PUTGGB3(OLRPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("OLRI"),1,GLL,WRKS)
         CALL PUTGGB3(OLRCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("OLCI"),1,GLL,WRKS)
         CALL PUTGGB3(FSRCPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("FRCI"),1,GLL,WRKS)
         CALL PUTGGB3(PWATIPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PWTI"),1,GLL,WRKS)
         CALL PUTGGB3(CLDTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CLTI"),1,GLL,WRKS)
         CALL PUTGGB3(CLWTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CLWI"),1,GLL,WRKS)
         CALL PUTGGB3(CICTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CICI"),1,GLL,WRKS)
         CALL PUTGGB3(BALTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("BLTI"),1,GLL,WRKS)
         CALL PUTGGB3(CDCBPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CDCI"),1,GLL,WRKS)
         CALL PUTGGB3(CSCBPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CSCI"),1,GLL,WRKS)
         CALL PUTGGB3(PMSLIPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("PSMI"),1,GLL,WRKS)
         CALL PUTGGB3(GTPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8(" GTI"),1,GLL,WRKS)

#if defined (agcm_ctem)
         CALL PUTGGB3(CFGPPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CFGP"),1,GLL,WRKS)
         CALL PUTGGB3(CFRVPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CFRV"),1,GLL,WRKS)
         CALL PUTGGB3(CFRHPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CFRH"),1,GLL,WRKS)
         CALL PUTGGB3(CFRDPAL,LON1,ILAT,KHEM,NPGG,K,NU3HR,
     1                NC4TO8("CFRD"),1,GLL,WRKS)
#endif

      ENDIF ! LS3HR
C
      IF (LSBEG) THEN
C
C        * SAVE I/O GRIDS ON FILE NUPR EVERY ISBEG STEPS, IF REQUESTED.
C
         K=KOUNT
         CALL PUTGGB3(ECO2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ECO2")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(FCOOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FCOO")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(QFSLPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("QFSL")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(QFSOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("QFSO")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(BEGKPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("BEGK")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(BEGLPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("BEGL")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(BWGKPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("BWGK")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(BWGLPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("BWGL")
     1                       ,1,GLL,WRKS)
         CALL PKZEROS2(QFSLPAL,IJPAK,   1)
C        CALL PKZEROS2(QFSOPAL,IJPAK,   1)    ! zeroed out after normalizing BWGO
         CALL PKZEROS2(BEGKPAL,IJPAK,   1)
         CALL PKZEROS2(BEGLPAL,IJPAK,   1)
C        CALL PKZEROS2(BWGKPAL,IJPAK,   1)    ! zeroed out after normalizing BWGO
C        CALL PKZEROS2(BWGLPAL,IJPAK,   1)    ! zeroed out after normalizing BWGO
C
         DO N=1,NTRAC
           IF(ITRSRF(N).NE.0) THEN
             CALL NAME2(NAM,'XS',N)
             CALL PUTGGB3(XSFXPAK(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,NAM,
     1                    1,GLL,WRKS)
           ENDIF
         ENDDO
      ENDIF
      IF (LSBEG.OR.LSGG) THEN
C
C        * SAVE SEA-ICE AND TILED FIELDS ON FILE NUPR EVERY (ISBEG.OR.ISGG) STEPS.
C
         K = KOUNT
         CALL PUTGGB3(SICNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SICN")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( SICPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" SIC")
     1                       ,1,GLL,WRKS)
C
         DO M=1,IM
           CALL PUTGGB3(FAREPAT(1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("FARE"),M,GLL,WRKS)
         ENDDO

         DO M=1,IM
           CALL PUTGGB3(GTPAT  (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8(" GTT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(SNOPAT (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("SNOT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(ANPAT  (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8(" ANT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(FNPAT  (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8(" FNT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(TNPAT  (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8(" TNT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(RHONPAT(1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("RHNT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(BCSNPAT(1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("BCNT"),M,GLL,WRKS)
         ENDDO
         DO M=1,IM
           CALL PUTGGB3(REFPAT (1,M),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("REFT"),M,GLL,WRKS)
         ENDDO
      ENDIF
      IF (LSGG) THEN
C
C        * SAVE I/O GRIDS ON FILE NUPR EVERY ISGG STEPS, IF REQUESTED.
C
         K=KOUNT
         CALL PUTGGB3(TBASPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("TBAS")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  GTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  GT")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( GTAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" GTA")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( SNOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" SNO")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(WSNOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WSNO")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(ZPNDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ZPND")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( REFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" REF")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(BCSNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("BCSN")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(DEPBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DEPB")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  ANPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  AN")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(RHONPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("RHON")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  TVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  TV")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  TNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  TN")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  TTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  TT")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( WVLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" WVL")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( WVFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" WVF")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  MVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  MV")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( TFXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" TFX")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( QFXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFX")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(CHFXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CHFX")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(CQFXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CQFX")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(CBMFPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CBML")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(PBLTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PBLT")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( TCVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" TCV")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(PBLHPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PBLH")
     1                       ,1,GLL,WRKS)
#if (defined(pla) && defined(pam))
#if defined (xtrapla2)
          IF ( ISDIAG > 1 ) THEN
           DO ISF=1,ISDIAG
            CALL NAME2(NAM,'SI',ISF)
            CALL PUTGGB3(SDVLPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
           ENDDO
          ENDIF
#endif
#endif
#if defined (aodpth)
C         CALL PUTGGB3(ODSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODST")
C     1                       ,1,GLL,WRKS)
C         CALL PUTGGB3(ABSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABST")
C     1                       ,1,GLL,WRKS)
C         CALL PUTGGB3(ODSVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODSV")
C     1                       ,1,GLL,WRKS)
C         CALL PUTGGB3(OFSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFST")
C     1                       ,1,GLL,WRKS)
#endif
C        DO L=1,NBS
C           CALL PUTGGB3(SALBPAL(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
C    1                                NC4TO8("SALB"),L,GLL,WRKS)
C        ENDDO

         DO L=1,IGND
            CALL PUTGGB3(  TGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("  TG"),LG(L),GLL,WRKS)
            CALL PUTGGB3( WGLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8(" WGL"),LG(L),GLL,WRKS)
            CALL PUTGGB3( WGFPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8(" WGF"),LG(L),GLL,WRKS)
         ENDDO
C
#if defined xtrals
         DO L=1,ILEV
            CALL PUTGGB3(RAINPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("RAIN"),LH(L),GLL,WRKS)
            CALL PUTGGB3(SNOWPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("SNOW"),LH(L),GLL,WRKS)
         ENDDO
#endif
C
#if (defined(pla) && defined(pam))
#if defined (xtraplafrc)
          DO L=1,ILEV
             CALL PUTGGB3(AMLDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("AMLD"),LH(L),GLL,WRKS)
             CALL PUTGGB3(REAMPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("REAM"),LH(L),GLL,WRKS)
             CALL PUTGGB3(VEAMPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("VEAM"),LH(L),GLL,WRKS)
             CALL PUTGGB3(FR1PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" FR1"),LH(L),GLL,WRKS)
             CALL PUTGGB3(FR2PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" FR2"),LH(L),GLL,WRKS)
             CALL PUTGGB3(SSLDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("SSLD"),LH(L),GLL,WRKS)
             CALL PUTGGB3(RESSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("RESS"),LH(L),GLL,WRKS)
             CALL PUTGGB3(VESSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("VESS"),LH(L),GLL,WRKS)
             CALL PUTGGB3(DSLDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("DSLD"),LH(L),GLL,WRKS)
             CALL PUTGGB3(REDSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("REDS"),LH(L),GLL,WRKS)
             CALL PUTGGB3(VEDSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("VEDS"),LH(L),GLL,WRKS)
             CALL PUTGGB3(BCLDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("BCLD"),LH(L),GLL,WRKS)
             CALL PUTGGB3(REBCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("REBC"),LH(L),GLL,WRKS)
             CALL PUTGGB3(VEBCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("VEBC"),LH(L),GLL,WRKS)
             CALL PUTGGB3(OCLDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("OCLD"),LH(L),GLL,WRKS)
             CALL PUTGGB3(REOCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("REOC"),LH(L),GLL,WRKS)
             CALL PUTGGB3(VEOCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("VEOC"),LH(L),GLL,WRKS)
             CALL PUTGGB3(BCICPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("BCIC"),LH(L),GLL,WRKS)
          ENDDO
#endif
#if (defined(xtraplafrc) || defined(xtrapla1))
          DO L=1,ILEV
             CALL PUTGGB3(ZCDNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ZCDN"),LH(L),GLL,WRKS)
          ENDDO
#endif
#endif
C
C     * SAVE SAMPLED BURDENS
C
          DO N=1,NTRAC
            CALL NAME2(NAM,'VS',N)
            CALL PUTGGB3(XTVIPAS(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NAM,1,GLL,WRKS)
          ENDDO
      ENDIF

C     * SAVE HIGH-FREQUENCY FIELDS ON FILE NUPR EVERY ISHF STEPS.

      IF (LSHF)                                                  THEN
          K=KOUNT
          CALL PUTGGB3(PCHFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PCHF")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(PLHFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PLHF")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(PSHFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PSHF")
     1                        ,1,GLL,WRKS)
          CALL PKZEROS2(PCHFPAK,IJPAK,   1)
          CALL PKZEROS2(PLHFPAK,IJPAK,   1)
          CALL PKZEROS2(PSHFPAK,IJPAK,   1)
      ENDIF

C     * SAVE MONTHLY-SAVED FIELDS ON FILE NUPR EVERY ISMON STEPS.

      IF (IDAY.EQ.LDAY .AND. NSECS.EQ.0)                            THEN
          K=KOUNT
          CALL PUTGGB3(PWATPAM,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PWM")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(QTPHPAM,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QHM")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(QTPFPAM,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFM")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(QTPTPAM,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QTM")
     1                       ,1,GLL,WRKS)
          CALL PKZEROS2(PWATPAM,IJPAK,   1)
          CALL PKZEROS2(QTPHPAM,IJPAK,   1)
          CALL PKZEROS2(QTPFPAM,IJPAK,   1)
          CALL PKZEROS2(QTPTPAM,IJPAK,   1)
C
          DO N=1,NTRAC
            CALL NAME2(NAM,'VM',N)
            CALL PUTGGB3(XTVIPAM(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'VH',N)
            CALL PUTGGB3(XTPHPAM(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'VF',N)
            CALL PUTGGB3(XTPFPAM(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'VT',N)
            CALL PUTGGB3(XTPTPAM(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NAM,1,GLL,WRKS)
            CALL PKZEROS2(XTVIPAM(1,N),IJPAK,   1)
            CALL PKZEROS2(XTPHPAM(1,N),IJPAK,   1)
            CALL PKZEROS2(XTPFPAM(1,N),IJPAK,   1)
            CALL PKZEROS2(XTPTPAM(1,N),IJPAK,   1)
          ENDDO
      ENDIF
C
C     * SAVE ACCUMULATED FIELDS ON FILE NUPR EVERY ISRAD STEPS, IF
C     * REQUESTED.
C
      IF (LSRAD)                                                 THEN
          K = KOUNT
          CALL PUTGGB3(  DRPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  DR")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSO")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSG")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSD")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSV")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSS")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSDCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSDC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSSCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSSC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FDLCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FDLC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( OLRPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" OLR")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(OLRCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OLRC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FLAMPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLAM")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FLANPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLAN")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FDLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FDL")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FLGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FLG")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSLOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSLO")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(CLDTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CLDT")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(CLDOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CLDO")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(CLDAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CLDA")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( FSRPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FSR")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSRCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSRC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSAMPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSAM")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSANPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSAN")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FSGCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSGC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FLGCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLGC")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(PWATPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PWAT")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(  FNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  FN")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(FNLAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FNLA")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(GSNOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("GSNO")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(SMLTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SMLT")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(CLWTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CLWT")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(CICTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CICT")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( HFLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" HFL")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( HFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" HFS")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( PCPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PCP")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(PCPCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PCPC")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(PCPSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PCPS")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(PIVFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PIVF")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(PCPNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PCPN")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(PIVLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("PIVL")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( PINPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PIN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( PIGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PIG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( QFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFS")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( BEGPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" BEG")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( UFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" UFS")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3( VFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" VFS")
     1                       ,1,GLL,WRKS)
          CALL PUTGGB3(  STPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  ST")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(  SQPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  SQ")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(  SUPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  SU")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(  SVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  SV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( SRHPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" SRH")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( SWAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" SWA")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FSGVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSGV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FSGGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSGG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FLGVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLGV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FLGGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLGG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFSVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFSV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFSGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFSG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFSNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFSN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HMFVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HMFV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HMFNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HMFN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFCVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFCV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFCNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFCN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( QFGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( QFNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(QFVLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("QFVL")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(QFVFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("QFVF")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FSGNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSGN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(FLGNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLGN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( ROFPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" ROF")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(ROFVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROFV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(ROFNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROFN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(ROFOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROFO")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(ROVGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROVG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(WTRVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WTRV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(WTRNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WTRN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(WTRGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WTRG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFLVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFLV")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFLNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFLN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(HFLGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFLG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(  ZNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  ZN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( PSAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PSA")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( FVNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FVN")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3( FVGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FVG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(SKYGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SKYG")
     1                       , 1,GLL,WRKS)
          CALL PUTGGB3(SKYNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SKYN")
     1                       , 1,GLL,WRKS)
         CALL PUTGGB3(  GAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  GA")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( HBLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" HBL")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(ILMOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ILMO")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3( PETPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PET")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(ROFBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROFB")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(ROFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ROFS")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(  UEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("  UE")
     1                       ,1,GLL,WRKS)
         CALL PUTGGB3(WTABPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WTAB")
     1                       ,1,GLL,WRKS)

          DO 530 L=1,IGND
              CALL PUTGGB3(HFCGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HFCG"),LG(L),GLL,WRKS)
              CALL PUTGGB3(GFLXPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("GFLX"),LG(L),GLL,WRKS)
              CALL PUTGGB3(QFVGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("QFVG"),LG(L),GLL,WRKS)
              CALL PUTGGB3(HMFGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HMFG"),LG(L),GLL,WRKS)
  530     CONTINUE
C
          CALL PKZEROS2(  DRPAK,IJPAK,   1)
          CALL PKZEROS2( FSOPAK,IJPAK,   1)
          CALL PKZEROS2( FSGPAK,IJPAK,   1)
          CALL PKZEROS2( FSDPAK,IJPAK,   1)
          CALL PKZEROS2( FSVPAK,IJPAK,   1)
          CALL PKZEROS2( FSSPAK,IJPAK,   1)
          CALL PKZEROS2(FSDCPAK,IJPAK,   1)
          CALL PKZEROS2(FSSCPAK,IJPAK,   1)
          CALL PKZEROS2(FDLCPAK,IJPAK,   1)
          CALL PKZEROS2( OLRPAK,IJPAK,   1)
          CALL PKZEROS2(OLRCPAK,IJPAK,   1)
          CALL PKZEROS2(FLAMPAK,IJPAK,   1)
          CALL PKZEROS2(FLANPAK,IJPAK,   1)
          CALL PKZEROS2( FDLPAK,IJPAK,   1)
          CALL PKZEROS2( FLGPAK,IJPAK,   1)
          CALL PKZEROS2(FSLOPAK,IJPAK,   1)
          CALL PKZEROS2(CLDTPAK,IJPAK,   1)
          CALL PKZEROS2(CLDOPAK,IJPAK,   1)
          CALL PKZEROS2(CLDAPAK,IJPAK,   1)
          CALL PKZEROS2( FSRPAK,IJPAK,   1)
          CALL PKZEROS2(FSRCPAK,IJPAK,   1)
          CALL PKZEROS2(FSAMPAK,IJPAK,   1)
          CALL PKZEROS2(FSANPAK,IJPAK,   1)
          CALL PKZEROS2(FSGCPAK,IJPAK,   1)
          CALL PKZEROS2(FLGCPAK,IJPAK,   1)
          CALL PKZEROS2(PWATPAK,IJPAK,   1)
          CALL PKZEROS2(SMLTPAK,IJPAK,   1)
          CALL PKZEROS2(  FNPAK,IJPAK,   1)
          CALL PKZEROS2(FNLAPAK,IJPAK,   1)
          CALL PKZEROS2(GSNOPAK,IJPAK,   1)
          CALL PKZEROS2(CLWTPAK,IJPAK,   1)
          CALL PKZEROS2(CICTPAK,IJPAK,   1)
          CALL PKZEROS2( HFLPAK,IJPAK,   1)
          CALL PKZEROS2( HFSPAK,IJPAK,   1)
          CALL PKZEROS2( QFSPAK,IJPAK,   1)
          CALL PKZEROS2( PCPPAK,IJPAK,   1)
          CALL PKZEROS2(PCPCPAK,IJPAK,   1)
          CALL PKZEROS2(PCPNPAK,IJPAK,   1)
          CALL PKZEROS2(PCPSPAK,IJPAK,   1)
          CALL PKZEROS2(PIVFPAK,IJPAK,   1)
          CALL PKZEROS2(PIVLPAK,IJPAK,   1)
          CALL PKZEROS2( PINPAK,IJPAK,   1)
          CALL PKZEROS2( PIGPAK,IJPAK,   1)
          CALL PKZEROS2( UFSPAK,IJPAK,   1)
          CALL PKZEROS2( VFSPAK,IJPAK,   1)
          CALL PKZEROS2( BEGPAL,IJPAK,   1)
          CALL PKZEROS2(  STPAK,IJPAK,   1)
          CALL PKZEROS2(  SQPAK,IJPAK,   1)
          CALL PKZEROS2(  SUPAK,IJPAK,   1)
          CALL PKZEROS2(  SVPAK,IJPAK,   1)
          CALL PKZEROS2( SRHPAK,IJPAK,   1)
          CALL PKZEROS2( SWAPAK,IJPAK,   1)
          CALL PKZEROS2(FSGVPAK,IJPAK,   1)
          CALL PKZEROS2(FSGGPAK,IJPAK,   1)
          CALL PKZEROS2(FLGVPAK,IJPAK,   1)
          CALL PKZEROS2(FLGGPAK,IJPAK,   1)
          CALL PKZEROS2(HFSVPAK,IJPAK,   1)
          CALL PKZEROS2(HFSGPAK,IJPAK,   1)
          CALL PKZEROS2(HFSNPAK,IJPAK,   1)
          CALL PKZEROS2(HMFVPAK,IJPAK,   1)
          CALL PKZEROS2(HMFNPAK,IJPAK,   1)
          CALL PKZEROS2(HFCGPAK,IJPAK,IGND)
          CALL PKZEROS2(HFCVPAK,IJPAK,   1)
          CALL PKZEROS2(HFCNPAK,IJPAK,   1)
          CALL PKZEROS2( QFGPAK,IJPAK,   1)
          CALL PKZEROS2( QFNPAK,IJPAK,   1)
          CALL PKZEROS2(QFVGPAK,IJPAK,IGND)
          CALL PKZEROS2(QFVLPAK,IJPAK,   1)
          CALL PKZEROS2(QFVFPAK,IJPAK,   1)
          CALL PKZEROS2(FSGNPAK,IJPAK,   1)
          CALL PKZEROS2(FLGNPAK,IJPAK,   1)
          CALL PKZEROS2( ROFPAK,IJPAK,   1)
          CALL PKZEROS2(ROFVPAK,IJPAK,   1)
          CALL PKZEROS2(ROFNPAK,IJPAK,   1)
          CALL PKZEROS2(ROFOPAK,IJPAK,   1)
          CALL PKZEROS2(ROVGPAK,IJPAK,   1)
          CALL PKZEROS2(WTRVPAK,IJPAK,   1)
          CALL PKZEROS2(WTRNPAK,IJPAK,   1)
          CALL PKZEROS2(WTRGPAK,IJPAK,   1)
          CALL PKZEROS2(HFLVPAK,IJPAK,   1)
          CALL PKZEROS2(HFLNPAK,IJPAK,   1)
          CALL PKZEROS2(HFLGPAK,IJPAK,   1)
          CALL PKZEROS2(  ZNPAK,IJPAK,   1)
          CALL PKZEROS2( PSAPAK,IJPAK,   1)
          CALL PKZEROS2( FVNPAK,IJPAK,   1)
          CALL PKZEROS2( FVGPAK,IJPAK,   1)
          CALL PKZEROS2(SKYGPAK,IJPAK,   1)
          CALL PKZEROS2(SKYNPAK,IJPAK,   1)
          CALL PKZEROS2(ROFBPAK,IJPAK,   1)
          CALL PKZEROS2(ROFSPAK,IJPAK,   1)
          CALL PKZEROS2(HMFGPAK,IJPAK,IGND)
          CALL PKZEROS2(  GAPAK,IJPAK,   1)
          CALL PKZEROS2(GFLXPAK,IJPAK,   1)
          CALL PKZEROS2( PETPAK,IJPAK,   1)
          CALL PKZEROS2(  UEPAK,IJPAK,   1)
C
          DO 534 N=1,NTRAC
              CALL NAME2(NAM,'XF',N)
              CALL PUTGGB3(XFSPAK (1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NAM,1,GLL,WRKS)
              CALL NAME2(NAM,'XK',N)
              CALL PUTGGB3(XSRFPAK(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NAM,1,GLL,WRKS)
              CALL NAME2(NAM,'VI',N)
              CALL PUTGGB3(XTVIPAK(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NAM,1,GLL,WRKS)
C
              CALL PKZEROS2(XFSPAK (1,N),IJPAK,   1)
              CALL PKZEROS2(XSRFPAK(1,N),IJPAK,   1)
              CALL PKZEROS2(XTVIPAK(1,N),IJPAK,   1)
  534     CONTINUE
          DO L=1,ILEV
             CALL PUTGGB3(ALTIPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ALTI"),LH(L),GLL,WRKS)
             CALL PUTGGB3(TBNDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("TBND"),LH(L),GLL,WRKS)
             CALL PUTGGB3(EA55PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("EA55"),LH(L),GLL,WRKS)
             CALL PUTGGB3(RKMPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" RKM"),LH(L),GLL,WRKS)
             CALL PUTGGB3(RKHPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" RKH"),LH(L),GLL,WRKS)
             CALL PUTGGB3(RKQPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" RKQ"),LH(L),GLL,WRKS)
          ENDDO

          CALL PKZEROS2(ALTIPAK,IJPAK,ILEV)
          CALL PKZEROS2(TBNDPAK,IJPAK,ILEV)
          CALL PKZEROS2(EA55PAK,IJPAK,ILEV)
          CALL PKZEROS2( RKMPAK,IJPAK,ILEV)
          CALL PKZEROS2( RKHPAK,IJPAK,ILEV)
          CALL PKZEROS2( RKQPAK,IJPAK,ILEV)
C
C         * GENERAL LAKE FIELDS.
C
          CALL PUTGGB3(LDMXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LDMX"),1,GLL,WRKS)
          CALL PUTGGB3(LRIMPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LRIM"),1,GLL,WRKS)
          CALL PUTGGB3(LRINPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LRIN"),1,GLL,WRKS)
          CALL PUTGGB3(LUIMPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LUIM"),1,GLL,WRKS)
          CALL PUTGGB3(LUINPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LUIN"),1,GLL,WRKS)
          CALL PUTGGB3(LZICPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LZIC"),1,GLL,WRKS)
#if defined (cslm)
C
C         * SAMPLED FIELDS.
C
          CALL PUTGGB3(DELUPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("DELU"),1,GLL,WRKS)
          CALL PUTGGB3(DTMPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("DTMP"),1,GLL,WRKS)
          CALL PUTGGB3(EXPWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("EXPW"),1,GLL,WRKS)
          CALL PUTGGB3(GREDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("GRED"),1,GLL,WRKS)
          CALL PUTGGB3(RHOMPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("RHOM"),1,GLL,WRKS)
          CALL PUTGGB3(T0LKPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("T0LK"),1,GLL,WRKS)
          CALL PUTGGB3(TKELPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("TKEL"),1,GLL,WRKS)
          DO L=1,100
           CALL PUTGGB3(TLAKPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                  NC4TO8("TLAK"),L,GLL,WRKS)
          ENDDO
C
C         * ACCUMULATED FIELDS.
C
          CALL PUTGGB3(FLGLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FLGL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(FNLPAK, LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FNL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(FSGLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FSGL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(HFCLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFCL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(HFLLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFLL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(HFSLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HFSL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(HMFLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("HMFL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(PILPAK, LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" PIL")
     1                        ,1,GLL,WRKS)
          CALL PUTGGB3(QFLPAK, LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" QFL")
     1                        ,1,GLL,WRKS)
C
          FLGLPAK=0.
          FNLPAK =0.
          FSGLPAK=0.
          HFCLPAK=0.
          HFLLPAK=0.
          HFSLPAK=0.
          HMFLPAK=0.
          PILPAK =0.
          QFLPAK =0.
#endif
#if defined (flake)
C
C        * SAMPLED FIELDS.
C
          CALL PUTGGB3(LSHPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LSHP"),1,GLL,WRKS)
          CALL PUTGGB3(LTAVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LTAV"),1,GLL,WRKS)
          CALL PUTGGB3(LTICPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LTIC"),1,GLL,WRKS)
          CALL PUTGGB3(LTMXPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LTMX"),1,GLL,WRKS)
          CALL PUTGGB3(LTSNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LTSN"),1,GLL,WRKS)
          CALL PUTGGB3(LTWBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LTWB"),1,GLL,WRKS)
          CALL PUTGGB3(LZSNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("LZSN"),1,GLL,WRKS)
#endif
#if defined xtraconv
C
          CALL PUTGGB3(CAPEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CAPE")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(CINHPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CINH")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( BCDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" BCD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( BCSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" BCS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( TCDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" TCD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( TCSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" TCS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(CDCBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CDCB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(CSCBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("CSCB")
     1                         ,1,GLL,WRKS)
C
          DO 535 L=1,ILEV
              CALL PUTGGB3( DMCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" DMC"),LH(L),GLL,WRKS)
              CALL PUTGGB3( SMCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" SMC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(DMCDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("DMCD"),LH(L),GLL,WRKS)
              CALL PUTGGB3(DMCUPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("DMCU"),LH(L),GLL,WRKS)
  535     CONTINUE
C
          CALL PKZEROS2(CAPEPAK,IJPAK,   1)
          CALL PKZEROS2(CINHPAK,IJPAK,   1)
          CALL PKZEROS2( BCDPAK,IJPAK,   1)
          CALL PKZEROS2( BCSPAK,IJPAK,   1)
          CALL PKZEROS2( TCDPAK,IJPAK,   1)
          CALL PKZEROS2( TCSPAK,IJPAK,   1)
          CALL PKZEROS2(CDCBPAK,IJPAK,   1)
          CALL PKZEROS2(CSCBPAK,IJPAK,   1)
          CALL PKZEROS2( DMCPAK,IJPAK,ILEV)
          CALL PKZEROS2( SMCPAK,IJPAK,ILEV)
          CALL PKZEROS2(DMCDPAK,IJPAK,ILEV)
          CALL PKZEROS2(DMCUPAK,IJPAK,ILEV)
#endif
#if defined xtrachem
          CALL PUTGGB3( DD4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DD4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(DOX4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DOX4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(DOXDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DOXD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESDPAK ,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" ESD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESFSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESFS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EAISPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EAIS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESTSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESTS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EFISPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EFIS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESFBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESFB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EAIBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EAIB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESTBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESTB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EFIBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EFIB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESFOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESFO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EAIOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EAIO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESTOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESTO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EFIOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EFIO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EDSLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EDSL")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EDSOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EDSO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESVCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESVC")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ESVEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ESVE")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(NOXDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("NOXD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDD4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDD4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDL4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDL4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDS4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDS4")
     1                         ,1,GLL,WRKS)
C
          CALL PKZEROS2( DD4PAK,IJPAK,   1)
          CALL PKZEROS2(DOX4PAK,IJPAK,   1)
          CALL PKZEROS2(DOXDPAK,IJPAK,   1)
          CALL PKZEROS2(ESDPAK, IJPAK,   1)
          CALL PKZEROS2(ESFSPAK,IJPAK,   1)
          CALL PKZEROS2(EAISPAK,IJPAK,   1)
          CALL PKZEROS2(ESTSPAK,IJPAK,   1)
          CALL PKZEROS2(EFISPAK,IJPAK,   1)
          CALL PKZEROS2(ESFBPAK,IJPAK,   1)
          CALL PKZEROS2(EAIBPAK,IJPAK,   1)
          CALL PKZEROS2(ESTBPAK,IJPAK,   1)
          CALL PKZEROS2(EFIBPAK,IJPAK,   1)
          CALL PKZEROS2(ESFOPAK,IJPAK,   1)
          CALL PKZEROS2(EAIOPAK,IJPAK,   1)
          CALL PKZEROS2(ESTOPAK,IJPAK,   1)
          CALL PKZEROS2(EFIOPAK,IJPAK,   1)
          CALL PKZEROS2(EDSLPAK,IJPAK,   1)
          CALL PKZEROS2(EDSOPAK,IJPAK,   1)
          CALL PKZEROS2(ESVCPAK,IJPAK,   1)
          CALL PKZEROS2(ESVEPAK,IJPAK,   1)
          CALL PKZEROS2(NOXDPAK,IJPAK,   1)
          CALL PKZEROS2(WDD4PAK,IJPAK,   1)
          CALL PKZEROS2(WDL4PAK,IJPAK,   1)
          CALL PKZEROS2(WDS4PAK,IJPAK,   1)
#ifndef pla
          CALL PUTGGB3(SLO3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SLO3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SLHPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SLHP")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SSO3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SSO3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SSHPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SSHP")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDS6PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDS6")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SDO3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SDO3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SDHPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SDHP")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( DD6PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DD6")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDL6PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDL6")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDD6PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDD6")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( DDDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DDD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( DDBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DDB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( DDOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DDO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( DDSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" DDS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDLDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDLD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDLBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDLB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDLOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDLO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDLSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDLS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDDDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDDD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDDBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDDB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDDOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDDO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDDSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDDS")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDSDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDSD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDSBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDSB")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDSOPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDSO")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(WDSSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("WDSS")
     1                         ,1,GLL,WRKS)
C
          DO 540 L=1,ILEV
              CALL PUTGGB3( PHLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                  NC4TO8(" PHL"),LH(L),GLL,WRKS)
              CALL PUTGGB3( PHSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                  NC4TO8(" PHS"),LH(L),GLL,WRKS)
              CALL PUTGGB3( PHDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                  NC4TO8(" PHD"),LH(L),GLL,WRKS)
  540     CONTINUE
C
          CALL PKZEROS2(SLO3PAK,IJPAK,   1)
          CALL PKZEROS2(SLHPPAK,IJPAK,   1)
          CALL PKZEROS2(SSO3PAK,IJPAK,   1)
          CALL PKZEROS2(SSHPPAK,IJPAK,   1)
          CALL PKZEROS2(WDS6PAK,IJPAK,   1)
          CALL PKZEROS2(SDO3PAK,IJPAK,   1)
          CALL PKZEROS2(SDHPPAK,IJPAK,   1)
          CALL PKZEROS2( DD6PAK,IJPAK,   1)
          CALL PKZEROS2(WDL6PAK,IJPAK,   1)
          CALL PKZEROS2(WDD6PAK,IJPAK,   1)
          CALL PKZEROS2(DDDPAK ,IJPAK,   1)
          CALL PKZEROS2(DDBPAK ,IJPAK,   1)
          CALL PKZEROS2(DDOPAK ,IJPAK,   1)
          CALL PKZEROS2(DDSPAK ,IJPAK,   1)
          CALL PKZEROS2(WDLDPAK,IJPAK,   1)
          CALL PKZEROS2(WDLBPAK,IJPAK,   1)
          CALL PKZEROS2(WDLOPAK,IJPAK,   1)
          CALL PKZEROS2(WDLSPAK,IJPAK,   1)
          CALL PKZEROS2(WDDDPAK,IJPAK,   1)
          CALL PKZEROS2(WDDBPAK,IJPAK,   1)
          CALL PKZEROS2(WDDOPAK,IJPAK,   1)
          CALL PKZEROS2(WDDSPAK,IJPAK,   1)
          CALL PKZEROS2(WDSDPAK,IJPAK,   1)
          CALL PKZEROS2(WDSBPAK,IJPAK,   1)
          CALL PKZEROS2(WDSOPAK,IJPAK,   1)
          CALL PKZEROS2(WDSSPAK,IJPAK,   1)
#endif
#endif
#if defined (xtradust)
          CALL PUTGGB3(DUWDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DUWD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(DUSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DUST")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(DUTHPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DUTH")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(USMKPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("USMK")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(FALLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FALL")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(FA10PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("FA10")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( FA2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FA2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3( FA1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8(" FA1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(GUSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("GUST")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ZSPDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ZSPD")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(VGFRPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("VGFR")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(SMFRPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("SMFR")
     1                         ,1,GLL,WRKS)
C
          CALL PKZEROS2(DUWDPAK,IJPAK,   1)
          CALL PKZEROS2(DUSTPAK,IJPAK,   1)
          CALL PKZEROS2(DUTHPAK,IJPAK,   1)
          CALL PKZEROS2(USMKPAK,IJPAK,   1)
          CALL PKZEROS2(FALLPAK,IJPAK,   1)
          CALL PKZEROS2(FA10PAK,IJPAK,   1)
          CALL PKZEROS2( FA2PAK,IJPAK,   1)
          CALL PKZEROS2( FA1PAK,IJPAK,   1)
          CALL PKZEROS2(GUSTPAK,IJPAK,   1)
          CALL PKZEROS2(ZSPDPAK,IJPAK,   1)
          CALL PKZEROS2(VGFRPAK,IJPAK,   1)
          CALL PKZEROS2(SMFRPAK,IJPAK,   1)
#endif
#if (defined(pla) && defined(pam))
#if defined (xtrapla1)
          DO L=1,ILEV
              CALL PUTGGB3(SNCNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SNCN"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SSUNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SSUN"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SCNDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SCND"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SGSPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SGSP"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CCNPAK(1,L) ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" CCN"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CC02PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CC02"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CC04PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CC04"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CC08PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CC08"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CC16PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CC16"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CCNEPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CCNE"),LH(L),GLL,WRKS)
              CALL PUTGGB3(ACASPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("ACAS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(ACOAPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("ACOA"),LH(L),GLL,WRKS)
              CALL PUTGGB3(ACBCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("ACBC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(ACSSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("ACSS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(ACMDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("ACMD"),LH(L),GLL,WRKS)
              CALL PUTGGB3(NTPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" N00"),LH(L),GLL,WRKS)
              CALL PUTGGB3(N20PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" N20"),LH(L),GLL,WRKS)
              CALL PUTGGB3(N50PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" N50"),LH(L),GLL,WRKS)
              CALL PUTGGB3(N100PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("N100"),LH(L),GLL,WRKS)
              CALL PUTGGB3(N200PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("N200"),LH(L),GLL,WRKS)
              CALL PUTGGB3(WTPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" W00"),LH(L),GLL,WRKS)
              CALL PUTGGB3(W20PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" W20"),LH(L),GLL,WRKS)
              CALL PUTGGB3(W50PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" W50"),LH(L),GLL,WRKS)
              CALL PUTGGB3(W100PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("W100"),LH(L),GLL,WRKS)
              CALL PUTGGB3(W200PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("W200"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RCRIPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RCRI"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SUPSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SUPS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(HENRPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("HENR"),LH(L),GLL,WRKS)
              CALL PUTGGB3(O3FRPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("O3FR"),LH(L),GLL,WRKS)
              CALL PUTGGB3(H2O2FRPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("HPFR"),LH(L),GLL,WRKS)
              CALL PUTGGB3(WPARPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("WPAR"),LH(L),GLL,WRKS)
              CALL PUTGGB3(PM25PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("PM25"),LH(L),GLL,WRKS)
              CALL PUTGGB3(PM10PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("PM10"),LH(L),GLL,WRKS)
              CALL PUTGGB3(DM25PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("DM25"),LH(L),GLL,WRKS)
              CALL PUTGGB3(DM10PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("DM10"),LH(L),GLL,WRKS)
          ENDDO
          CALL PUTGGB3(VNCNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VNCN"),1,GLL,WRKS)
          CALL PUTGGB3(VASNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASN"),1,GLL,WRKS)
          CALL PUTGGB3(VSCDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSCD"),1,GLL,WRKS)
          CALL PUTGGB3(VGSPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VGSP"),1,GLL,WRKS)
          CALL PUTGGB3(VOAEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VOAE"),1,GLL,WRKS)
          CALL PUTGGB3(VBCEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VBCE"),1,GLL,WRKS)
          CALL PUTGGB3(VASEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASE"),1,GLL,WRKS)
          CALL PUTGGB3(VMDEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMDE"),1,GLL,WRKS)
          CALL PUTGGB3(VSSEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSSE"),1,GLL,WRKS)
          CALL PUTGGB3(VOAWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VOAW"),1,GLL,WRKS)
          CALL PUTGGB3(VBCWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VBCW"),1,GLL,WRKS)
          CALL PUTGGB3(VASWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASW"),1,GLL,WRKS)
          CALL PUTGGB3(VMDWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMDW"),1,GLL,WRKS)
          CALL PUTGGB3(VSSWPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSSW"),1,GLL,WRKS)
          CALL PUTGGB3(VOADPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VOAD"),1,GLL,WRKS)
          CALL PUTGGB3(VBCDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VBCD"),1,GLL,WRKS)
          CALL PUTGGB3(VASDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASD"),1,GLL,WRKS)
          CALL PUTGGB3(VMDDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMDD"),1,GLL,WRKS)
          CALL PUTGGB3(VSSDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSSD"),1,GLL,WRKS)
          CALL PUTGGB3(VOAGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VOAG"),1,GLL,WRKS)
          CALL PUTGGB3(VBCGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VBCG"),1,GLL,WRKS)
          CALL PUTGGB3(VASGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASG"),1,GLL,WRKS)
          CALL PUTGGB3(VMDGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMDG"),1,GLL,WRKS)
          CALL PUTGGB3(VSSGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSSG"),1,GLL,WRKS)
          CALL PUTGGB3(VOACPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VOAC"),1,GLL,WRKS)
          CALL PUTGGB3(VBCCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VBCC"),1,GLL,WRKS)
          CALL PUTGGB3(VASCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASC"),1,GLL,WRKS)
          CALL PUTGGB3(VMDCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMDC"),1,GLL,WRKS)
          CALL PUTGGB3(VSSCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSSC"),1,GLL,WRKS)
          CALL PUTGGB3(VASIPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VASI"),1,GLL,WRKS)
          CALL PUTGGB3(VAS1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VAS1"),1,GLL,WRKS)
          CALL PUTGGB3(VAS2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VAS2"),1,GLL,WRKS)
          CALL PUTGGB3(VAS3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VAS3"),1,GLL,WRKS)
          CALL PUTGGB3(VCCNPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VCCN"),1,GLL,WRKS)
          CALL PUTGGB3(VCNEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VCNE"),1,GLL,WRKS)
C
C          CALL PKZEROS2(SNCNPAK,IJPAK,ILEV)
C          CALL PKZEROS2(SSUNPAK,IJPAK,ILEV)
C          CALL PKZEROS2(SCNDPAK,IJPAK,ILEV)
C          CALL PKZEROS2(SGSPPAK,IJPAK,ILEV)
          CALL PKZEROS2(CC02PAK,IJPAK,ILEV)
          CALL PKZEROS2(CC04PAK,IJPAK,ILEV)
          CALL PKZEROS2(CC08PAK,IJPAK,ILEV)
          CALL PKZEROS2(CC16PAK,IJPAK,ILEV)
          CALL PKZEROS2(ACASPAK,IJPAK,ILEV)
          CALL PKZEROS2(ACOAPAK,IJPAK,ILEV)
          CALL PKZEROS2(ACBCPAK,IJPAK,ILEV)
          CALL PKZEROS2(ACSSPAK,IJPAK,ILEV)
          CALL PKZEROS2(ACMDPAK,IJPAK,ILEV)
          CALL PKZEROS2(NTPAK,IJPAK,ILEV  )
          CALL PKZEROS2(N20PAK,IJPAK,ILEV )
          CALL PKZEROS2(N50PAK,IJPAK,ILEV )
          CALL PKZEROS2(N100PAK,IJPAK,ILEV)
          CALL PKZEROS2(N200PAK,IJPAK,ILEV)
          CALL PKZEROS2(WTPAK,IJPAK,ILEV  )
          CALL PKZEROS2(W20PAK,IJPAK,ILEV )
          CALL PKZEROS2(W50PAK,IJPAK,ILEV )
          CALL PKZEROS2(W100PAK,IJPAK,ILEV)
          CALL PKZEROS2(W200PAK,IJPAK,ILEV)
          CALL PKZEROS2(PM25PAK,IJPAK,ILEV)
          CALL PKZEROS2(PM10PAK,IJPAK,ILEV)
          CALL PKZEROS2(DM25PAK,IJPAK,ILEV)
          CALL PKZEROS2(DM10PAK,IJPAK,ILEV)
          CALL PKZEROS2(VNCNPAK,IJPAK,   1)
          CALL PKZEROS2(VASNPAK,IJPAK,   1)
          CALL PKZEROS2(VSCDPAK,IJPAK,   1)
          CALL PKZEROS2(VGSPPAK,IJPAK,   1)
          CALL PKZEROS2(VOAEPAK,IJPAK,   1)
          CALL PKZEROS2(VBCEPAK,IJPAK,   1)
          CALL PKZEROS2(VASEPAK,IJPAK,   1)
          CALL PKZEROS2(VMDEPAK,IJPAK,   1)
          CALL PKZEROS2(VSSEPAK,IJPAK,   1)
          CALL PKZEROS2(VOAWPAK,IJPAK,   1)
          CALL PKZEROS2(VBCWPAK,IJPAK,   1)
          CALL PKZEROS2(VASWPAK,IJPAK,   1)
          CALL PKZEROS2(VMDWPAK,IJPAK,   1)
          CALL PKZEROS2(VSSWPAK,IJPAK,   1)
          CALL PKZEROS2(VOADPAK,IJPAK,   1)
          CALL PKZEROS2(VBCDPAK,IJPAK,   1)
          CALL PKZEROS2(VASDPAK,IJPAK,   1)
          CALL PKZEROS2(VMDDPAK,IJPAK,   1)
          CALL PKZEROS2(VSSDPAK,IJPAK,   1)
          CALL PKZEROS2(VOAGPAK,IJPAK,   1)
          CALL PKZEROS2(VBCGPAK,IJPAK,   1)
          CALL PKZEROS2(VASGPAK,IJPAK,   1)
          CALL PKZEROS2(VMDGPAK,IJPAK,   1)
          CALL PKZEROS2(VSSGPAK,IJPAK,   1)
          CALL PKZEROS2(VOACPAK,IJPAK,   1)
          CALL PKZEROS2(VBCCPAK,IJPAK,   1)
          CALL PKZEROS2(VASCPAK,IJPAK,   1)
          CALL PKZEROS2(VMDCPAK,IJPAK,   1)
          CALL PKZEROS2(VSSCPAK,IJPAK,   1)
          CALL PKZEROS2(VASIPAK,IJPAK,   1)
          CALL PKZEROS2(VAS1PAK,IJPAK,   1)
          CALL PKZEROS2(VAS2PAK,IJPAK,   1)
          CALL PKZEROS2(VAS3PAK,IJPAK,   1)
C          CALL PKZEROS2(VCCNPAK,IJPAK,   1)
C          CALL PKZEROS2(VCNEPAK,IJPAK,   1)
#endif
#if defined (xtrapla2)
          DO L=1,ILEV
              CALL PUTGGB3(CORNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CORN"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CORMPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CORM"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSN1PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSN1"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSM1PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSM1"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSN2PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSN2"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSM2PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSM2"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSN3PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSN3"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RSM3PAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RSM3"),LH(L),GLL,WRKS)
              IF ( ISDNUM > 1 ) THEN
               DO ISF=1,ISDNUM
                CALL NAME2(NAM,'SN',ISF)
                CALL PUTGGB3(SDNUPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'SM',ISF)
                CALL PUTGGB3(SDMAPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'SA',ISF)
                CALL PUTGGB3(SDACPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'SC',ISF)
                CALL PUTGGB3(SDCOPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'N1',ISF)
                CALL PUTGGB3(SSSNPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'N2',ISF)
                CALL PUTGGB3(SMDNPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'N3',ISF)
                CALL PUTGGB3(SIANPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M1',ISF)
                CALL PUTGGB3(SSSMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M2',ISF)
                CALL PUTGGB3(SMDMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M3',ISF)
                CALL PUTGGB3(SEWMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M4',ISF)
                CALL PUTGGB3(SSUMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M5',ISF)
                CALL PUTGGB3(SOCMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M6',ISF)
                CALL PUTGGB3(SBCMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
                CALL NAME2(NAM,'M7',ISF)
                CALL PUTGGB3(SIWMPAK(1,L,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,LH(L),GLL,WRKS)
               ENDDO
              ENDIF
          ENDDO
          CALL PUTGGB3(VRN1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRN1"),1,GLL,WRKS)
          CALL PUTGGB3(VRM1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRM1"),1,GLL,WRKS)
          CALL PUTGGB3(VRN2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRN2"),1,GLL,WRKS)
          CALL PUTGGB3(VRM2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRM2"),1,GLL,WRKS)
          CALL PUTGGB3(VRN3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRN3"),1,GLL,WRKS)
          CALL PUTGGB3(VRM3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRM3"),1,GLL,WRKS)
          CALL PUTGGB3(DEFAPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DEFA")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(DEFCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("DEFC")
     1                         ,1,GLL,WRKS)
          DO ISF=1,ISDUST
            CALL NAME2(NAM,'MA',ISF)
            CALL PUTGGB3(DMACPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'MC',ISF)
            CALL PUTGGB3(DMCOPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'NA',ISF)
            CALL PUTGGB3(DNACPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'NC',ISF)
            CALL PUTGGB3(DNCOPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
          ENDDO
          IF ( ISDIAG > 1 ) THEN
           DO ISF=1,ISDIAG
            CALL NAME2(NAM,'EF',ISF)
            CALL PUTGGB3(DEFXPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
            CALL NAME2(NAM,'EN',ISF)
            CALL PUTGGB3(DEFNPAK(1,ISF),LON1,ILAT,KHEM,NPGG,K,
     1                                         NUPR,NAM,1,GLL,WRKS)
           ENDDO
          ENDIF
C
          CALL PKZEROS2(CORNPAK,IJPAK,ILEV)
          CALL PKZEROS2(CORMPAK,IJPAK,ILEV)
          CALL PKZEROS2(RSN1PAK,IJPAK,ILEV)
          CALL PKZEROS2(RSM1PAK,IJPAK,ILEV)
          CALL PKZEROS2(RSN2PAK,IJPAK,ILEV)
          CALL PKZEROS2(RSM2PAK,IJPAK,ILEV)
          CALL PKZEROS2(RSN3PAK,IJPAK,ILEV)
          CALL PKZEROS2(RSM3PAK,IJPAK,ILEV)
          DO ISF=1,ISDNUM
            CALL PKZEROS2(SDNUPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SDMAPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SDACPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SDCOPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SSSNPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SMDNPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SIANPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SSSMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SMDMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SEWMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SSUMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SOCMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SBCMPAK(1,1,ISF),IJPAK,ILEV)
            CALL PKZEROS2(SIWMPAK(1,1,ISF),IJPAK,ILEV)
          ENDDO
!          DO ISF=1,ISDIAG
!            CALL PKZEROS2(SDVLPAK(1,ISF),IJPAK,   1)
!          ENDDO
          CALL PKZEROS2(VRN1PAK,IJPAK,   1)
          CALL PKZEROS2(VRM1PAK,IJPAK,   1)
          CALL PKZEROS2(VRN2PAK,IJPAK,   1)
          CALL PKZEROS2(VRM2PAK,IJPAK,   1)
          CALL PKZEROS2(VRN3PAK,IJPAK,   1)
          CALL PKZEROS2(VRM3PAK,IJPAK,   1)
          CALL PKZEROS2(DEFAPAK,IJPAK,   1)
          CALL PKZEROS2(DEFCPAK,IJPAK,   1)
          DO ISF=1,ISDUST
            CALL PKZEROS2(DMACPAK(1,ISF),IJPAK,   1)
            CALL PKZEROS2(DMCOPAK(1,ISF),IJPAK,   1)
            CALL PKZEROS2(DNACPAK(1,ISF),IJPAK,   1)
            CALL PKZEROS2(DNCOPAK(1,ISF),IJPAK,   1)
          ENDDO
          DO ISF=1,ISDIAG
            CALL PKZEROS2(DEFXPAK(1,ISF),IJPAK,   1)
            CALL PKZEROS2(DEFNPAK(1,ISF),IJPAK,   1)
          ENDDO
#endif
#endif
#if defined xtrals
C
          DO L=1,ILEV
              CALL PUTGGB3(AGGPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" AGG"),LH(L),GLL,WRKS)
              CALL PUTGGB3(AUTPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" AUT"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CNDPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" CND"),LH(L),GLL,WRKS)
              CALL PUTGGB3(DEPPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" DEP"),LH(L),GLL,WRKS)
              CALL PUTGGB3(EVPPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" EVP"),LH(L),GLL,WRKS)
              CALL PUTGGB3(FRHPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" FRH"),LH(L),GLL,WRKS)
              CALL PUTGGB3(FRKPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" FRK"),LH(L),GLL,WRKS)
              CALL PUTGGB3(FRSPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" FRS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(MLTIPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("MLTI"),LH(L),GLL,WRKS)
              CALL PUTGGB3(MLTSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("MLTS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RACLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RACL"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SACIPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SACI"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SACLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SACL"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SUBPAK (1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" SUB"),LH(L),GLL,WRKS)
              CALL PUTGGB3(SEDIPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("SEDI"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RLIQPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RLIQ"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RICEPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("RICE"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CLIQPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CLIQ"),LH(L),GLL,WRKS)
              CALL PUTGGB3(CICEPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8("CICE"),LH(L),GLL,WRKS)
              CALL PUTGGB3(RLNCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                     NC4TO8(" LNC"),LH(L),GLL,WRKS)
          ENDDO
C
          CALL PUTGGB3(VAGGPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VAGG"),1,GLL,WRKS)
          CALL PUTGGB3(VAUTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VAUT"),1,GLL,WRKS)
          CALL PUTGGB3(VCNDPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VCND"),1,GLL,WRKS)
          CALL PUTGGB3(VDEPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VDEP"),1,GLL,WRKS)
          CALL PUTGGB3(VEVPPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VEVP"),1,GLL,WRKS)
          CALL PUTGGB3(VFRHPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VFRH"),1,GLL,WRKS)
          CALL PUTGGB3(VFRKPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VFRK"),1,GLL,WRKS)
          CALL PUTGGB3(VFRSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VFRS"),1,GLL,WRKS)
          CALL PUTGGB3(VMLIPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMLI"),1,GLL,WRKS)
          CALL PUTGGB3(VMLSPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VMLS"),1,GLL,WRKS)
          CALL PUTGGB3(VRCLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VRCL"),1,GLL,WRKS)
          CALL PUTGGB3(VSCIPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSCI"),1,GLL,WRKS)
          CALL PUTGGB3(VSCLPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSCL"),1,GLL,WRKS)
          CALL PUTGGB3(VSUBPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSUB"),1,GLL,WRKS)
          CALL PUTGGB3(VSEDIPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("VSED"),1,GLL,WRKS)
          CALL PUTGGB3(RELIQPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("RELL"),1,GLL,WRKS)
          CALL PUTGGB3(REICEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("RELI"),1,GLL,WRKS)
          CALL PUTGGB3(CLDLIQPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("CLDL"),1,GLL,WRKS)
          CALL PUTGGB3(CLDICEPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("CLDI"),1,GLL,WRKS)
          CALL PUTGGB3(CTLNCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("CTLN"),1,GLL,WRKS)
          CALL PUTGGB3(CLLNCPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("CLLN"),1,GLL,WRKS)
C
          CALL PKZEROS2(AGGPAK, IJPAK,ILEV)
          CALL PKZEROS2(AUTPAK, IJPAK,ILEV)
          CALL PKZEROS2(CNDPAK, IJPAK,ILEV)
          CALL PKZEROS2(DEPPAK, IJPAK,ILEV)
          CALL PKZEROS2(EVPPAK, IJPAK,ILEV)
          CALL PKZEROS2(FRHPAK, IJPAK,ILEV)
          CALL PKZEROS2(FRKPAK, IJPAK,ILEV)
          CALL PKZEROS2(FRSPAK, IJPAK,ILEV)
          CALL PKZEROS2(MLTIPAK,IJPAK,ILEV)
          CALL PKZEROS2(MLTSPAK,IJPAK,ILEV)
          CALL PKZEROS2(RACLPAK,IJPAK,ILEV)
          CALL PKZEROS2(SACIPAK,IJPAK,ILEV)
          CALL PKZEROS2(SACLPAK,IJPAK,ILEV)
          CALL PKZEROS2(SUBPAK, IJPAK,ILEV)
          CALL PKZEROS2(SEDIPAK,IJPAK,ILEV)
          CALL PKZEROS2(RLIQPAK,IJPAK,ILEV)
          CALL PKZEROS2(RICEPAK,IJPAK,ILEV)
          CALL PKZEROS2(CLIQPAK,IJPAK,ILEV)
          CALL PKZEROS2(CICEPAK,IJPAK,ILEV)
          CALL PKZEROS2(RLNCPAK,IJPAK,ILEV)
C
          CALL PKZEROS2(VAGGPAK,IJPAK,   1)
          CALL PKZEROS2(VAUTPAK,IJPAK,   1)
          CALL PKZEROS2(VCNDPAK,IJPAK,   1)
          CALL PKZEROS2(VDEPPAK,IJPAK,   1)
          CALL PKZEROS2(VEVPPAK,IJPAK,   1)
          CALL PKZEROS2(VFRHPAK,IJPAK,   1)
          CALL PKZEROS2(VFRKPAK,IJPAK,   1)
          CALL PKZEROS2(VFRSPAK,IJPAK,   1)
          CALL PKZEROS2(VMLIPAK,IJPAK,   1)
          CALL PKZEROS2(VMLSPAK,IJPAK,   1)
          CALL PKZEROS2(VRCLPAK,IJPAK,   1)
          CALL PKZEROS2(VSCIPAK,IJPAK,   1)
          CALL PKZEROS2(VSCLPAK,IJPAK,   1)
          CALL PKZEROS2(VSUBPAK,IJPAK,   1)
          CALL PKZEROS2(VSEDIPAK,IJPAK,  1)
          CALL PKZEROS2(RELIQPAK,IJPAK,  1)
          CALL PKZEROS2(REICEPAK,IJPAK,  1)
          CALL PKZEROS2(CLDLIQPAK,IJPAK, 1)
          CALL PKZEROS2(CLDICEPAK,IJPAK, 1)
          CALL PKZEROS2(CTLNCPAK,IJPAK,  1)
          CALL PKZEROS2(CLLNCPAK,IJPAK,  1)
#endif
C
#if defined use_cosp
! COSP INPUT FOR CLOUDSAT SIMULATOR
          IF (Lradar_sim) THEN
           DO L=1,ILEV
             CALL PUTGGB3(RMIXPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("RMIX"),LH(L),GLL,WRKS)
             CALL PUTGGB3(SMIXPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("SMIX"),LH(L),GLL,WRKS)
             CALL PUTGGB3(RREFPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("RREF"),LH(L),GLL,WRKS)
             CALL PUTGGB3(SREFPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("SREF"),LH(L),GLL,WRKS)
           END DO
          ENDIF
          CALL PKZEROS2(RMIXPAK,IJPAK,ILEV)
          CALL PKZEROS2(SMIXPAK,IJPAK,ILEV)
          CALL PKZEROS2(RREFPAK,IJPAK,ILEV)
          CALL PKZEROS2(SREFPAK,IJPAK,ILEV)

! COSP OUTPUT
! Save fields from the module cosp_defs and zero as needed

! ISCCP

! Total cloud from ISCCP
          IF (Lalbisccp) THEN
             CALL PUTGGB3(o_albisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ICCA"),1,GLL,WRKS)
             CALL PKZEROS2(o_albisccp,IJPAK,1)
          END IF

          IF (Lcltisccp) THEN
             CALL PUTGGB3(o_cltisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ICCF"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltisccp,IJPAK,1)
          END IF

          IF (Ltauisccp) THEN
             CALL PUTGGB3(o_tauisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ICCT"),1,GLL,WRKS)
             CALL PKZEROS2(o_tauisccp,IJPAK,1)
          END IF

          IF (Lpctisccp) THEN
             CALL PUTGGB3(o_pctisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ICCP"),1,GLL,WRKS)
             CALL PKZEROS2(o_pctisccp,IJPAK,1)
          END IF

          IF (Lmeantbisccp) THEN
             CALL PUTGGB3(o_meantbisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8(" ITB"),1,GLL,WRKS)
             CALL PKZEROS2(o_meantbisccp,IJPAK,1)
          END IF

          IF (Lmeantbclrisccp) THEN
             CALL PUTGGB3(o_meantbclrisccp,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("ITBC"),1,GLL,WRKS)
             CALL PKZEROS2(o_meantbclrisccp,IJPAK,1)
          END IF

          IF (Lisccp_sim) THEN
             CALL PUTGGB3(o_sunl,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("SUNL"),1,GLL,WRKS)
             CALL PKZEROS2(o_sunl,IJPAK,1)
          END IF

          IF (Lclisccp) THEN
             N = 1
             DO IP = 1,  7      !NPTOP
                DO IT = 1, 7    !NTAUCLD
                   CALL PUTGGB3(o_clisccp(1,IT,IP),LON1,ILAT,KHEM,NPGG,
     1                          K,NUPR,NC4TO8("ICTP"),N,GLL,WRKS)
                   CALL PKZEROS2(o_clisccp(1,IT,IP),IJPAK,1)
                   N = N + 1
                END DO ! IT
             END DO ! IP
          END IF

          IF (Lfracout) THEN
! Array too large to be saved globally
             o_frac_out = 0.0
          END IF

! CALIPSO fields
          IF (Lclhcalipso) THEN
             CALL PUTGGB3(o_clhcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLHC"),1,GLL,WRKS)
             CALL PKZEROS2(o_clhcalipso,IJPAK,1)

             CALL PUTGGB3(ocnt_clhcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLHM"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clhcalipso,IJPAK,1)
          END IF

          IF (Lclmcalipso) THEN
             CALL PUTGGB3(o_clmcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLMC"),1,GLL,WRKS)
             CALL PKZEROS2(o_clmcalipso,IJPAK,1)

             CALL PUTGGB3(ocnt_clmcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLMM"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clmcalipso,IJPAK,1)
          END IF

          IF (Lcllcalipso) THEN
             CALL PUTGGB3(o_cllcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLLC"),1,GLL,WRKS)
             CALL PKZEROS2(o_cllcalipso,IJPAK,1)

             CALL PUTGGB3(ocnt_cllcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLLM"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cllcalipso,IJPAK,1)
          END IF

          IF (Lcltcalipso) THEN
             CALL PUTGGB3(o_cltcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLTC"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltcalipso,IJPAK,1)

             CALL PUTGGB3(ocnt_cltcalipso,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CLTM"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cltcalipso,IJPAK,1)
          END IF

          IF (Lclhcalipsoliq) THEN
             CALL PUTGGB3(o_clhcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL1C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clhcalipsoliq,IJPAK,1)

             CALL PUTGGB3(ocnt_clhcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL1M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clhcalipsoliq,IJPAK,1)
          END IF

          IF (Lclmcalipsoliq) THEN
             CALL PUTGGB3(o_clmcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL2C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clmcalipsoliq,IJPAK,1)

             CALL PUTGGB3(ocnt_clmcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL2M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clmcalipsoliq,IJPAK,1)
          END IF

          IF (Lcllcalipsoliq) THEN
             CALL PUTGGB3(o_cllcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL3C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cllcalipsoliq,IJPAK,1)

             CALL PUTGGB3(ocnt_cllcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL3M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cllcalipsoliq,IJPAK,1)
          END IF

          IF (Lcltcalipsoliq) THEN
             CALL PUTGGB3(o_cltcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL4C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltcalipsoliq,IJPAK,1)

             CALL PUTGGB3(ocnt_cltcalipsoliq,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CL4M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cltcalipsoliq,IJPAK,1)
          END IF

          IF (Lclhcalipsoice) THEN
             CALL PUTGGB3(o_clhcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI1C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clhcalipsoice,IJPAK,1)

             CALL PUTGGB3(ocnt_clhcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI1M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clhcalipsoice,IJPAK,1)
          END IF

          IF (Lclmcalipsoice) THEN
             CALL PUTGGB3(o_clmcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI2C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clmcalipsoice,IJPAK,1)

             CALL PUTGGB3(ocnt_clmcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI2M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clmcalipsoice,IJPAK,1)
          END IF

          IF (Lcllcalipsoice) THEN
             CALL PUTGGB3(o_cllcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI3C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cllcalipsoice,IJPAK,1)

             CALL PUTGGB3(ocnt_cllcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI3M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cllcalipsoice,IJPAK,1)
          END IF

          IF (Lcltcalipsoice) THEN
             CALL PUTGGB3(o_cltcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI4C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltcalipsoice,IJPAK,1)

             CALL PUTGGB3(ocnt_cltcalipsoice,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CI4M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cltcalipsoice,IJPAK,1)
          END IF


          IF (Lclhcalipsoun) THEN
             CALL PUTGGB3(o_clhcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU1C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clhcalipsoun,IJPAK,1)

             CALL PUTGGB3(ocnt_clhcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU1M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clhcalipsoun,IJPAK,1)
          END IF

          IF (Lclmcalipsoun) THEN
             CALL PUTGGB3(o_clmcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU2C"),1,GLL,WRKS)
             CALL PKZEROS2(o_clmcalipsoun,IJPAK,1)

             CALL PUTGGB3(ocnt_clmcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU2M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_clmcalipsoun,IJPAK,1)
          END IF

          IF (Lcllcalipsoun) THEN
             CALL PUTGGB3(o_cllcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU3C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cllcalipsoun,IJPAK,1)

             CALL PUTGGB3(ocnt_cllcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU3M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cllcalipsoun,IJPAK,1)
          END IF

          IF (Lcltcalipsoun) THEN
             CALL PUTGGB3(o_cltcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU4C"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltcalipsoun,IJPAK,1)

             CALL PUTGGB3(ocnt_cltcalipsoun,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CU4M"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cltcalipsoun,IJPAK,1)
          END IF

! Need to handle potential of different vertical methods
          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (Lclcalipso) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipso(1,L),LON1,ILAT,KHEM,NPGG,K,
     1                          NUPR,NC4TO8("CLCP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipso(1,L),LON1,ILAT,KHEM,NPGG
     1                          ,K,NUPR,NC4TO8("CLCM"),LLIDAR(L),GLL,
     2                          WRKS)
                END DO
                CALL PKZEROS2(o_clcalipso,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipso,IJPAK,NLR)
             END IF

             IF (Lclcalipsoliq) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoliq(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CLPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoliq(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CLPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoliq,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoliq,IJPAK,NLR)
             END IF

             IF (Lclcalipsoice) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoice(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CIPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoice(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CIPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoice,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoice,IJPAK,NLR)
             END IF

             IF (Lclcalipsoun) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoun(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CUPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoun(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CUPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoun,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoun,IJPAK,NLR)
             END IF

          ELSE                  ! Output on GCM layers
             IF (Lclcalipso) THEN
                DO L=1,ILEV
                   CALL PUTGGB3(o_clcalipso(1,L),LON1,ILAT,KHEM,NPGG,K,
     1                           NUPR,NC4TO8("CLCP"),LLIDAR(L),GLL,WRKS)
                   CALL PUTGGB3(ocnt_clcalipso(1,L),LON1,ILAT,KHEM,NPGG
     1                          ,K,NUPR,NC4TO8("CLCM"),LLIDAR(L),GLL,
     2                          WRKS)
                END DO
                CALL PKZEROS2(o_clcalipso,IJPAK,ILEV)
                CALL PKZEROS2(ocnt_clcalipso,IJPAK,ILEV)
             END IF

             IF (Lclcalipsoliq) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoliq(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CLPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoliq(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CLPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoliq,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoliq,IJPAK,NLR)
             END IF

             IF (Lclcalipsoice) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoice(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CIPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoice(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CIPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoice,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoice,IJPAK,NLR)
             END IF

             IF (Lclcalipsoun) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipsoun(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CUPP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsoun(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CUPM"),LLIDAR(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsoun,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipsoun,IJPAK,NLR)
             END IF

          END IF

             IF (Lclcalipsotmp) THEN
                DO L=1,LIDAR_NTEMP
                   CALL PUTGGB3(o_clcalipsotmp(1,L),LON1,ILAT,KHEM,NPGG,
     1                          K,NUPR,NC4TO8("CT1P"),LLIDARTEMP(L),GLL,
     2                          WRKS)

                   CALL PUTGGB3(ocnt_clcalipsotmp(1,L),LON1,ILAT,KHEM,
     1                         NPGG,K,NUPR,NC4TO8("CT1M"),LLIDARTEMP(L),
     2                          GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsotmp,IJPAK,LIDAR_NTEMP)
                CALL PKZEROS2(ocnt_clcalipsotmp,IJPAK,LIDAR_NTEMP)
             END IF

             IF (Lclcalipsotmpliq) THEN
                DO L=1,LIDAR_NTEMP
                   CALL PUTGGB3(o_clcalipsotmpliq(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CT2P"),
     2                          LLIDARTEMP(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsotmpliq(1,L),LON1,ILAT,
     1                          KHEM,NPGG,K,NUPR,NC4TO8("CT2M"),
     2                          LLIDARTEMP(L),GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsotmpliq,IJPAK,LIDAR_NTEMP)
                CALL PKZEROS2(ocnt_clcalipsotmpliq,IJPAK,LIDAR_NTEMP)
             END IF

             IF (Lclcalipsotmpice) THEN
                DO L=1,LIDAR_NTEMP
                   CALL PUTGGB3(o_clcalipsotmpice(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CT3P"),
     2                          LLIDARTEMP(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsotmpice(1,L),LON1,ILAT,
     1                          KHEM,NPGG,K,NUPR,NC4TO8("CT3M"),
     2                          LLIDARTEMP(L),GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsotmpice,IJPAK,LIDAR_NTEMP)
                CALL PKZEROS2(ocnt_clcalipsotmpice,IJPAK,LIDAR_NTEMP)
             END IF

             IF (Lclcalipsotmpun) THEN
                DO L=1,LIDAR_NTEMP
                   CALL PUTGGB3(o_clcalipsotmpun(1,L),LON1,ILAT,KHEM,
     1                          NPGG,K,NUPR,NC4TO8("CT4P"),
     2                          LLIDARTEMP(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipsotmpun(1,L),LON1,ILAT,
     1                          KHEM,NPGG,K,NUPR,NC4TO8("CT4M"),
     2                          LLIDARTEMP(L),GLL,WRKS)
                END DO
                CALL PKZEROS2(o_clcalipsotmpun,IJPAK,LIDAR_NTEMP)
                CALL PKZEROS2(ocnt_clcalipsotmpun,IJPAK,LIDAR_NTEMP)
             END IF
          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (LcfadLidarsr532) THEN
                DO N = 1, SR_BINS
                   CALL NAME2(NAM,'SR',N)
                   DO L=1,NLR
                      CALL PUTGGB3(o_cfad_lidarsr532(1,L,N),LON1,ILAT,
     1                          KHEM,NPGG,K,NUPR,NAM,LLIDAR(L),GLL,WRKS)
                   END DO
                   CALL PKZEROS2(o_cfad_lidarsr532(1,1,N),IJPAK,NLR)
                END DO
             END IF
          ELSE                  ! Output on GCM layers
             IF (LcfadLidarsr532) THEN
                DO N = 1, SR_BINS
                   CALL NAME2(NAM,'SR',N)
                   DO L=1,ILEV
                      CALL PUTGGB3(o_cfad_lidarsr532(1,L,N),LON1,ILAT,
     1                          KHEM,NPGG,K,NUPR,NAM,LLIDAR(L),GLL,WRKS)
                   END DO
                   CALL PKZEROS2(o_cfad_lidarsr532(1,1,N),IJPAK,ILEV)
                END DO
             END IF
          END IF

          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (LlidarBetaMol532) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_beta_mol532(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("LDBS"),LLIDAR(L),GLL,WRKS)
                END DO
                CALL PKZEROS2(o_beta_mol532,IJPAK,NLR)
             END IF
          ELSE                  ! Output on GCM layers
             IF (LlidarBetaMol532) THEN
                DO L=1,ILEV
                   CALL PUTGGB3(o_beta_mol532(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("LDBS"),LLIDAR(L),GLL,WRKS)
                END DO
                CALL PKZEROS2(o_beta_mol532,IJPAK,ILEV)
             END IF
          END IF

          IF (Latb532) THEN
! Array too large to be saved globally
             o_atb532 = 0.0
          END IF

! CloudSat fields
          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (LcfadDbze94) THEN
                DO N = 1, DBZE_BINS
                   CALL NAME2(NAM,'ZE',N)
                   DO L=1,NLR
                      CALL PUTGGB3(o_cfad_dbze94(1,L,N),LON1,ILAT,KHEM,
     1                              NPGG,K,NUPR,NAM,LRADAR(L),GLL,WRKS)
                   END DO
                   CALL PKZEROS2(o_cfad_dbze94(1,1,N),IJPAK,NLR)
                END DO
             END IF
          ELSE                  ! Output on GCM layers
             IF (LcfadDbze94) THEN
                DO N = 1, DBZE_BINS
                   CALL NAME2(NAM,'ZE',N)
                   DO L=1,ILEV
                      CALL PUTGGB3(o_cfad_dbze94(1,L,N),LON1,ILAT,KHEM,
     1                             NPGG,K,NUPR,NAM,LRADAR(L),GLL,WRKS)
                   END DO
                   CALL PKZEROS2(o_cfad_dbze94(1,1,N),IJPAK,ILEV)
                END DO
             END IF
          END IF

          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (Ldbze94) THEN
! Array too large to save globally
                o_dbze94 = 0.0
             END IF
          ELSE                  ! Output on GCM layers
             IF (Ldbze94) THEN
! Array too large to save globally
                o_dbze94 = 0.0
             END IF
          END IF

! CloudSat+CALIPSO fields
          IF (Lcltlidarradar) THEN
             CALL PUTGGB3(o_cltlidarradar,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CCTC"),1,GLL,WRKS)
             CALL PKZEROS2(o_cltlidarradar,IJPAK,1)

             CALL PUTGGB3(ocnt_cltlidarradar,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                    NC4TO8("CCTM"),1,GLL,WRKS)
             CALL PKZEROS2(ocnt_cltlidarradar,IJPAK,1)
          END IF

          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (Lclcalipso2) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_clcalipso2(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CCCP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipso2(1,L),LON1,ILAT,KHEM,
     1                         NPGG,K,NUPR,NC4TO8("CCCM"),LLIDAR(L),GLL,
     2                         WRKS)
                END DO
                CALL PKZEROS2(o_clcalipso2,IJPAK,NLR)
                CALL PKZEROS2(ocnt_clcalipso2,IJPAK,NLR)
             END IF
          ELSE                  ! Output on GCM layers
             IF (Lclcalipso2) THEN
                DO L=1,ILEV
                   CALL PUTGGB3(o_clcalipso2(1,L),LON1,ILAT,KHEM,NPGG,
     1                         K,NUPR,NC4TO8("CCCP"),LLIDAR(L),GLL,WRKS)

                   CALL PUTGGB3(ocnt_clcalipso2(1,L),LON1,ILAT,KHEM,
     1                         NPGG,K,NUPR,NC4TO8("CCCM"),LLIDAR(L),GLL,
     2                         WRKS)
                END DO
                CALL PKZEROS2(o_clcalipso2,IJPAK,ILEV)
                CALL PKZEROS2(ocnt_clcalipso2,IJPAK,ILEV)
             END IF
          END IF
! COSP height mask
          IF (use_vgrid) THEN   ! Interpolate to specific heights
             IF (LcfadDbze94 .OR. LcfadLidarsr532) THEN
                DO L=1,NLR
                   CALL PUTGGB3(o_cosp_height_mask(1,L),LON1,ILAT,KHEM,
     1                         NPGG,K,NUPR,NC4TO8("CHMK"),LLIDAR(L),GLL,
     1                         WRKS)
                END DO
                CALL PKZEROS2(o_cosp_height_mask,IJPAK,NLR)
             END IF
          ELSE ! Output on GCM layers
             IF (LcfadDbze94 .OR. LcfadLidarsr532) THEN
                DO L=1,ILEV
                   CALL PUTGGB3(o_cosp_height_mask(1,L),LON1,ILAT,KHEM,
     1                         NPGG,K,NUPR,NC4TO8("CHMK"),LLIDAR(L),GLL,
     1                         WRKS)
                END DO
                CALL PKZEROS2(o_cosp_height_mask,IJPAK,ILEV)
             END IF
          ENDIF
! PARASOL
          IF (LparasolRefl) THEN
             DO N = 1, PARASOL_NREFL
                CALL NAME2(NAM,'PL',N)
                CALL PUTGGB3(o_parasol_refl(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NAM,1,GLL,WRKS)

                CALL NAME2(NAM,'ML',N)
                CALL PUTGGB3(ocnt_parasol_refl(1,N),LON1,ILAT,KHEM,NPGG
     1                       ,K,NUPR,NAM,1,GLL,WRKS)
             END DO
             CALL PKZEROS2(o_parasol_refl,IJPAK,PARASOL_NREFL)
             CALL PKZEROS2(ocnt_parasol_refl,IJPAK,PARASOL_NREFL)
          END IF

          IF (Lceres_sim) THEN
             DO N = 1, NCERES
                CALL PUTGGB3(o_ceres_cf(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCCF"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cnt(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCNT"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_ctp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCTP"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_tau(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCCT"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_lntau(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCLT"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cfl(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCFL"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cfi(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCFI"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_lwp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CLWP"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_iwp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CIWP"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cntl(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CNLC"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cnti(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CNIC"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_rel(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CREL"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cdnc(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCDD"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_clm(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CCFM"),N,GLL,WRKS)

                CALL PUTGGB3(o_ceres_cntlm(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CNLM"),N,GLL,WRKS)
             END DO

             CALL PKZEROS2(o_ceres_cf,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cnt,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_ctp,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_tau,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_lntau,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_lwp,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_iwp,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cfl,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cfi,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cntl,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cnti,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_rel,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cdnc,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_clm,IJPAK,NCERES)
             CALL PKZEROS2(o_ceres_cntlm,IJPAK,NCERES)

          END IF

          IF (Lceres_sim .AND. Lswath) THEN
             DO N = 1, NCERES
                CALL PUTGGB3(os_ceres_cf(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS01"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cnt(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS02"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_ctp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS03"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_tau(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS04"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_lntau(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS05"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cfl(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS06"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cfi(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS07"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_lwp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS08"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_iwp(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS09"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cntl(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS10"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cnti(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS11"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_rel(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS12"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cdnc(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS13"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_clm(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS14"),N,GLL,WRKS)

                CALL PUTGGB3(os_ceres_cntlm(1,N),LON1,ILAT,KHEM,NPGG,K,
     1                       NUPR,NC4TO8("CS15"),N,GLL,WRKS)

             END DO

             CALL PKZEROS2(os_ceres_cf,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cnt,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_ctp,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_tau,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_lntau,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_lwp,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_iwp,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cfl,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cfi,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cntl,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cnti,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_rel,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cdnc,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_clm,IJPAK,NCERES)
             CALL PKZEROS2(os_ceres_cntlm,IJPAK,NCERES)

          END IF

! MISR
          IF (LclMISR) THEN
             CALL PUTGGB3(o_MISR_cldarea,LON1,ILAT,KHEM,NPGG,K,
     1                    NUPR,NC4TO8("MSTC"),1,GLL,WRKS)
             CALL PUTGGB3(o_MISR_mean_ztop,LON1,ILAT,KHEM,NPGG,K,
     1                   NUPR,NC4TO8("MSMZ"),1,GLL,WRKS)

             CALL PKZEROS2(o_MISR_cldarea,IJPAK,1)
             CALL PKZEROS2(o_MISR_mean_ztop,IJPAK,1)

             NBOX = 16
             DO IBOX = 1, NBOX
             CALL PUTGGB3(o_dist_model_layertops(1,IBOX),LON1,ILAT,KHEM,
     1                    NPGG,K,NUPR,NC4TO8("MSDT"),IBOX,GLL,WRKS)
             END DO ! IBOX
             CALL PKZEROS2(o_dist_model_layertops,IJPAK,NBOX)

             NBOX = 7*16
             DO IBOX = 1, NBOX
                CALL PUTGGB3(o_fq_MISR_TAU_v_CTH(1,IBOX),LON1,ILAT,KHEM,
     1                       NPGG,K,NUPR,NC4TO8("MSTZ"),IBOX,GLL,WRKS)
             END DO ! IBOX
             CALL PKZEROS2(o_fq_MISR_TAU_v_CTH,IJPAK,NBOX)

          END IF ! LclMISR

! MODIS
          IF (Lcltmodis) THEN
          CALL PUTGGB3(o_MODIS_Cloud_Fraction_Total_Mean,LON1,ILAT,KHEM,
     1                 NPGG,K,NUPR,NC4TO8("MDTC"),1,GLL,WRKS)
          CALL PKZEROS2(o_MODIS_Cloud_Fraction_Total_Mean,IJPAK,1)
          END IF

          IF (Lclwmodis) THEN
          CALL PUTGGB3(o_MODIS_Cloud_Fraction_Water_Mean,LON1,ILAT,KHEM,
     1                 NPGG,K,NUPR,NC4TO8("MDWC"),1,GLL,WRKS)
          CALL PKZEROS2(o_MODIS_Cloud_Fraction_Water_Mean,IJPAK,1)
          END IF

          IF (Lclimodis) THEN
            CALL PUTGGB3(o_MODIS_Cloud_Fraction_Ice_Mean,LON1,ILAT,KHEM,
     1                  NPGG,K,NUPR,NC4TO8("MDIC"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Cloud_Fraction_Ice_Mean,IJPAK,1)
          END IF

          IF (Lclhmodis) THEN
           CALL PUTGGB3(o_MODIS_Cloud_Fraction_High_Mean,LON1,ILAT,KHEM,
     1                 NPGG,K,NUPR,NC4TO8("MDHC"),1,GLL,WRKS)
           CALL PKZEROS2(o_MODIS_Cloud_Fraction_High_Mean,IJPAK,1)
          END IF

          IF (Lclmmodis) THEN
            CALL PUTGGB3(o_MODIS_Cloud_Fraction_Mid_Mean,LON1,ILAT,KHEM,
     1                   NPGG,K,NUPR,NC4TO8("MDMC"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Cloud_Fraction_Mid_Mean,IJPAK,1)
          END IF

          IF (Lcllmodis) THEN
            CALL PUTGGB3(o_MODIS_Cloud_Fraction_Low_Mean,LON1,ILAT,KHEM,
     1                   NPGG,K,NUPR,NC4TO8("MDLC"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Cloud_Fraction_Low_Mean,IJPAK,1)
          END IF

          IF (Ltautmodis) THEN
            CALL PUTGGB3(o_MODIS_Optical_Thickness_Total_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDTT"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Optical_Thickness_Total_Mean,IJPAK,1)
          END IF

          IF (Ltauwmodis) THEN
            CALL PUTGGB3(o_MODIS_Optical_Thickness_Water_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDWT"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Optical_Thickness_Water_Mean,IJPAK,1)
          END IF

          IF (Ltauimodis) THEN
             CALL PUTGGB3(o_MODIS_Optical_Thickness_Ice_Mean,LON1,ILAT,
     1                    KHEM,NPGG,K,NUPR,NC4TO8("MDIT"),1,GLL,WRKS)
             CALL PKZEROS2(o_MODIS_Optical_Thickness_Ice_Mean,IJPAK,1)
          END IF

          IF (Ltautlogmodis) THEN
          CALL PUTGGB3(o_MODIS_Optical_Thickness_Total_LogMean,LON1,
     1                 ILAT,KHEM,NPGG,K,NUPR,NC4TO8("MDGT"),1,GLL,WRKS)
          CALL PKZEROS2(o_MODIS_Optical_Thickness_Total_LogMean,IJPAK,1)
          END IF

          IF (Ltauwlogmodis) THEN
          CALL PUTGGB3(o_MODIS_Optical_Thickness_Water_LogMean,LON1,
     1                ILAT,KHEM,NPGG,K,NUPR,NC4TO8("MDGW"),1,GLL,WRKS)
          CALL PKZEROS2(o_MODIS_Optical_Thickness_Water_LogMean,IJPAK,1)
          END IF

          IF (Ltauilogmodis) THEN
           CALL PUTGGB3(o_MODIS_Optical_Thickness_Ice_LogMean,LON1,ILAT,
     1                  KHEM,NPGG,K,NUPR,NC4TO8("MDGI"),1,GLL,WRKS)
           CALL PKZEROS2(o_MODIS_Optical_Thickness_Ice_LogMean,IJPAK,1)
          END IF

          IF (Lreffclwmodis) THEN
          CALL PUTGGB3(o_MODIS_Cloud_Particle_Size_Water_Mean,LON1,ILAT,
     1                 KHEM,NPGG,K,NUPR,NC4TO8("MDRE"),1,GLL,WRKS)
          CALL PKZEROS2(o_MODIS_Cloud_Particle_Size_Water_Mean,IJPAK,1)
          END IF

          IF (Lreffclimodis) THEN
            CALL PUTGGB3(o_MODIS_Cloud_Particle_Size_Ice_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDRI"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Cloud_Particle_Size_Ice_Mean,IJPAK,1)
          END IF

          IF (Lpctmodis) THEN
           CALL PUTGGB3(o_MODIS_Cloud_Top_Pressure_Total_Mean,LON1,ILAT,
     1                  KHEM,NPGG,K,NUPR,NC4TO8("MDPT"),1,GLL,WRKS)
           CALL PKZEROS2(o_MODIS_Cloud_Top_Pressure_Total_Mean,IJPAK,1)
          END IF

          IF (Llwpmodis) THEN
            CALL PUTGGB3(o_MODIS_Liquid_Water_Path_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDWP"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Liquid_Water_Path_Mean,IJPAK,1)
          END IF

          IF (Liwpmodis) THEN
            CALL PUTGGB3(o_MODIS_Ice_Water_Path_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDIP"),1,GLL,WRKS)
            CALL PKZEROS2(o_MODIS_Ice_Water_Path_Mean,IJPAK,1)
          END IF

          IF (Llcdncmodis) THEN
            CALL PUTGGB3(o_MODIS_Liq_CDNC_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MLN1"),1,GLL,WRKS)
            CALL PUTGGB3(o_MODIS_Liq_CDNC_GCM_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MLN2"),1,GLL,WRKS)
            CALL PUTGGB3(o_MODIS_Cloud_Fraction_Warm_Mean,LON1,ILAT,
     1                   KHEM,NPGG,K,NUPR,NC4TO8("MDLQ"),1,GLL,WRKS)

            CALL PKZEROS2(o_MODIS_Liq_CDNC_Mean,IJPAK,1)
            CALL PKZEROS2(o_MODIS_Liq_CDNC_GCM_Mean,IJPAK,1)
            CALL PKZEROS2(o_MODIS_Cloud_Fraction_Warm_Mean,IJPAK,1)
          END IF

          IF (Lclmodis) THEN
           NBOX = (a_numModisTauBins+1)*a_numModisPressureBins
           DO IBOX = 1, NBOX
           CALL PUTGGB3(o_MODIS_Optical_Thickness_vs_Cloud_Top_Pressure(
     1                                                           1,IBOX)
     2         ,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("MDTP"),IBOX,GLL,WRKS)
           END DO ! IBOX
           CALL PKZEROS2(o_MODIS_Optical_Thickness_vs_Cloud_Top_Pressure
     1                   ,IJPAK,NBOX)
          END IF

          IF (Lcrimodis) THEN
           NBOX = (a_numModisTauBins+1)*a_numModisReffIceBins
           DO IBOX = 1, NBOX
           CALL PUTGGB3(o_MODIS_Optical_Thickness_vs_reffICE(1,IBOX),
     2          LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("MDTI"),IBOX,GLL,WRKS)
           END DO ! IBOX
           CALL PKZEROS2(o_MODIS_Optical_Thickness_vs_reffICE,
     1                   IJPAK,NBOX)
          END IF

          IF (Lcrlmodis) THEN
           NBOX = (a_numModisTauBins+1)*a_numModisReffLiqBins
           DO IBOX = 1, NBOX
           CALL PUTGGB3(o_MODIS_Optical_Thickness_vs_reffLiq(1,IBOX),
     2          LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("MDTL"),IBOX,GLL,WRKS)
           END DO ! IBOX
           CALL PKZEROS2(o_MODIS_Optical_Thickness_vs_reffLiq,
     1                   IJPAK,NBOX)
          END IF

#endif
#if defined (aodpth)
C
          CALL PUTGGB3(EXB1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXB1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXB2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXB2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXB3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXB3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXB4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXB4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXB5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXB5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXBTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXBT")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODB1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODB1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODB2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODB2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODB3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODB3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODB4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODB4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODB5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODB5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODBTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODBT")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODBVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODBV")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFB1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFB1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFB2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFB2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFB3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFB3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFB4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFB4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFB5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFB5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFBTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFBT")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABB1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABB1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABB2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABB2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABB3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABB3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABB4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABB4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABB5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABB5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABBTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABBT")
     1                         ,1,GLL,WRKS)
C
          CALL PUTGGB3(EXS1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXS1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXS2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXS2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXS3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXS3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXS4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXS4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXS5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXS5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(EXSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("EXST")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODS1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODS1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODS2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODS2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODS3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODS3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODS4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODS4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODS5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODS5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODST")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ODSVPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ODSV")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFS1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFS1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFS2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFS2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFS3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFS3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFS4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFS4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFS5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFS5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(OFSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("OFST")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABS1PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABS1")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABS2PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABS2")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABS3PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABS3")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABS4PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABS4")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABS5PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABS5")
     1                         ,1,GLL,WRKS)
          CALL PUTGGB3(ABSTPAK,LON1,ILAT,KHEM,NPGG,K,NUPR,NC4TO8("ABST")
     1                         ,1,GLL,WRKS)
C
          CALL PKZEROS2(EXB1PAK,IJPAK,   1)
          CALL PKZEROS2(EXB2PAK,IJPAK,   1)
          CALL PKZEROS2(EXB3PAK,IJPAK,   1)
          CALL PKZEROS2(EXB4PAK,IJPAK,   1)
          CALL PKZEROS2(EXB5PAK,IJPAK,   1)
          CALL PKZEROS2(EXBTPAK,IJPAK,   1)
          CALL PKZEROS2(ODB1PAK,IJPAK,   1)
          CALL PKZEROS2(ODB2PAK,IJPAK,   1)
          CALL PKZEROS2(ODB3PAK,IJPAK,   1)
          CALL PKZEROS2(ODB4PAK,IJPAK,   1)
          CALL PKZEROS2(ODB5PAK,IJPAK,   1)
          CALL PKZEROS2(ODBTPAK,IJPAK,   1)
          CALL PKZEROS2(ODBVPAK,IJPAK,   1)
          CALL PKZEROS2(OFB1PAK,IJPAK,   1)
          CALL PKZEROS2(OFB2PAK,IJPAK,   1)
          CALL PKZEROS2(OFB3PAK,IJPAK,   1)
          CALL PKZEROS2(OFB4PAK,IJPAK,   1)
          CALL PKZEROS2(OFB5PAK,IJPAK,   1)
          CALL PKZEROS2(OFBTPAK,IJPAK,   1)
          CALL PKZEROS2(ABB1PAK,IJPAK,   1)
          CALL PKZEROS2(ABB2PAK,IJPAK,   1)
          CALL PKZEROS2(ABB3PAK,IJPAK,   1)
          CALL PKZEROS2(ABB4PAK,IJPAK,   1)
          CALL PKZEROS2(ABB5PAK,IJPAK,   1)
          CALL PKZEROS2(ABBTPAK,IJPAK,   1)
C
          CALL PKZEROS2(EXS1PAK,IJPAK,   1)
          CALL PKZEROS2(EXS2PAK,IJPAK,   1)
          CALL PKZEROS2(EXS3PAK,IJPAK,   1)
          CALL PKZEROS2(EXS4PAK,IJPAK,   1)
          CALL PKZEROS2(EXS5PAK,IJPAK,   1)
          CALL PKZEROS2(EXSTPAK,IJPAK,   1)
          CALL PKZEROS2(ODS1PAK,IJPAK,   1)
          CALL PKZEROS2(ODS2PAK,IJPAK,   1)
          CALL PKZEROS2(ODS3PAK,IJPAK,   1)
          CALL PKZEROS2(ODS4PAK,IJPAK,   1)
          CALL PKZEROS2(ODS5PAK,IJPAK,   1)
          CALL PKZEROS2(ODSTPAK,IJPAK,   1)
          CALL PKZEROS2(ODSVPAK,IJPAK,   1)
          CALL PKZEROS2(OFS1PAK,IJPAK,   1)
          CALL PKZEROS2(OFS2PAK,IJPAK,   1)
          CALL PKZEROS2(OFS3PAK,IJPAK,   1)
          CALL PKZEROS2(OFS4PAK,IJPAK,   1)
          CALL PKZEROS2(OFS5PAK,IJPAK,   1)
          CALL PKZEROS2(OFSTPAK,IJPAK,   1)
          CALL PKZEROS2(ABS1PAK,IJPAK,   1)
          CALL PKZEROS2(ABS2PAK,IJPAK,   1)
          CALL PKZEROS2(ABS3PAK,IJPAK,   1)
          CALL PKZEROS2(ABS4PAK,IJPAK,   1)
          CALL PKZEROS2(ABS5PAK,IJPAK,   1)
          CALL PKZEROS2(ABSTPAK,IJPAK,   1)
#endif
#if defined (explvol)
      IF (IVTAU .EQ. 2) THEN
         CALL PUTGGB3( W055_VTAU_SA_PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("W055"),1,GLL,WRKS)
         CALL PUTGGB3( W110_VTAU_SA_PAK,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("W110"),1,GLL,WRKS)

         CALL PKZEROS2( W055_VTAU_SA_PAK,IJPAK,   1)
         CALL PKZEROS2( W110_VTAU_SA_PAK,IJPAK,   1)

          DO L=1,ILEV
             CALL PUTGGB3(W055_EXT_GCM_SA_PAK(1,L),LON1,ILAT,KHEM,NPGG,
     1                    K,NUPR,NC4TO8("EV55"),LH(L),GLL,WRKS)
             CALL PUTGGB3(W110_EXT_GCM_SA_PAK(1,L),LON1,ILAT,KHEM,NPGG,
     1                    K,NUPR,NC4TO8("EV11"),LH(L),GLL,WRKS)
          ENDDO
          CALL PKZEROS2(W055_EXT_GCM_SA_PAK,IJPAK,ILEV)
	  CALL PKZEROS2(W110_EXT_GCM_SA_PAK,IJPAK,ILEV)
      END IF ! IVTAU
#endif
      ENDIF
C
C     * SAVE GWD DIAGNOSTIC FIELDS UNDER CONTROL OF SWITCH.
C
      IF (LSINST_EXTRAGWD) THEN
        KK = KOUNT_INST_EXTRAGWD
        DO L=1,ILEV
          CALL PUTGGB3( FTOXPAK(1,L),LON1,ILAT,KHEM,NPGG,KK,NUPR,
     1                                 NC4TO8("FTOX"),LHB(L),GLL,WRKS)
        ENDDO
        DO L=1,ILEV
          CALL PUTGGB3( FTOYPAK(1,L),LON1,ILAT,KHEM,NPGG,KK,NUPR,
     1                                 NC4TO8("FTOY"),LHB(L),GLL,WRKS)
        ENDDO
        DO L=1,ILEV
          CALL PUTGGB3( TDOXPAK(1,L),LON1,ILAT,KHEM,NPGG,KK,NUPR,
     1                                 NC4TO8("TDOX"),LH(L),GLL,WRKS)
        ENDDO
        DO L=1,ILEV
          CALL PUTGGB3( TDOYPAK(1,L),LON1,ILAT,KHEM,NPGG,KK,NUPR,
     1                                 NC4TO8("TDOY"),LH(L),GLL,WRKS)
        ENDDO
      ENDIF

#if defined rad_flux_profs
C     * SAVE LW/SW ALL-SKY/CLEAR-SKY UP/DOWN RADIATIVE FLUXES AT EVERY MODEL
C     * LEVEL, EVERY ISRAD STEPS THEN RESET ACCUMULATED FIELD TO ZERO
      IF (LSRAD) THEN
       K = KOUNT

        DO L=1,ILEV+2

          !--- Upward all-sky shortwave flux
          CALL PUTGGB3(FSAUPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FSAU"),LR(L),GLL,WRKS)
          !--- Downward all-sky shortwave flux
          CALL PUTGGB3(FSADPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FSAD"),LR(L),GLL,WRKS)
          !--- Upward all-sky longwave flux
          CALL PUTGGB3(FLAUPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FLAU"),LR(L),GLL,WRKS)
          !--- Downward all-sky longwave flux
          CALL PUTGGB3(FLADPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FLAD"),LR(L),GLL,WRKS)


          !--- Upward clear-sky shortwave flux
          CALL PUTGGB3(FSCUPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FSCU"),LR(L),GLL,WRKS)
          !--- Downward clear-sky shortwave flux
          CALL PUTGGB3(FSCDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FSCD"),LR(L),GLL,WRKS)
          !--- Upward clear-sky longwave flux
          CALL PUTGGB3(FLCUPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FLCU"),LR(L),GLL,WRKS)
          !--- Downward clear-sky longwave flux
          CALL PUTGGB3(FLCDPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                          NC4TO8("FLCD"),LR(L),GLL,WRKS)

       END DO ! L

       CALL PKZEROS2(FSAUPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FSADPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FLAUPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FLADPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FSCUPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FSCDPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FLCUPAK,IJPAK,ILEV+2)
       CALL PKZEROS2(FLCDPAK,IJPAK,ILEV+2)

      ENDIF ! LSRAD
#endif

#if defined radforce
C
C     * SAVE LW/SW ALL-SKY/CLEAR-SKY RADIATIVE FLUXES AT EVERY MODEL
C     * LEVEL, EVERY ISRAD STEPS THEN RESET ACCUMULATED FIELD TO ZERO

      IF (LSRAD) THEN
        K = KOUNT

C
C.......Save perturbation temperature and fluxes from the diagnostics radiation calls
C
        DO NRF=1,NRFP

          WRITE(RFP_ID,'(I2.2)') NRF

c.........T_* - T_o at all model levels
          DO L=1,ILEV
            !--- T_* - T_o
            RFNAME="DT"//RFP_ID(1:2)
            CALL PUTGGB3(RDTPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                   K,NUPR,NC4TO8(RFNAME(1:4)),LH(L),GLL,WRKS)
          ENDDO

          WRITE(RFP_ID,'(I1.1)') NRF

          DO L=1,ILEV+2

            !--- Upward all-sky shortwave flux
            RFNAME="SAU"//RFP_ID(1:1)
            CALL PUTGGB3(FSAUPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Downward all-sky shortwave flux
            RFNAME="SAD"//RFP_ID(1:1)
            CALL PUTGGB3(FSADPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Upward all-sky longwave flux
            RFNAME="LAU"//RFP_ID(1:1)
            CALL PUTGGB3(FLAUPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Downward all-sky longwave flux
            RFNAME="LAD"//RFP_ID(1:1)
            CALL PUTGGB3(FLADPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)


            !--- Upward clear-sky shortwave flux
            RFNAME="SCU"//RFP_ID(1:1)
            CALL PUTGGB3(FSCUPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Downward clear-sky shortwave flux
            RFNAME="SCD"//RFP_ID(1:1)
            CALL PUTGGB3(FSCDPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Upward clear-sky longwave flux
            RFNAME="LCU"//RFP_ID(1:1)
            CALL PUTGGB3(FLCUPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)

            !--- Downward clear-sky longwave flux
            RFNAME="LCD"//RFP_ID(1:1)
            CALL PUTGGB3(FLCDPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,
     1                 K,NUPR,NC4TO8(RFNAME(1:4)),LR(L),GLL,WRKS)
         END DO ! L

         RDTPAM_R(:,:,NRF) = RDTPAK_R(:,:,NRF)
         CALL PKZEROS2(RDTPAK_R(1,1,NRF),IJPAK,ILEV)
         CALL PKZEROS2(FSAUPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FSADPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FLAUPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FLADPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FSCUPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FSCDPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FLCUPAK_R(1,1,NRF),IJPAK,ILEV+2)
         CALL PKZEROS2(FLCDPAK_R(1,1,NRF),IJPAK,ILEV+2)
       END DO ! NRF

      ENDIF
#endif
#if defined tprhs

C     * SAVE PHYSICS TEMPERATURE TENDENCY EVERY ISRAD STEPS AND
C     * RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 565 L=1,ILEV
              CALL PUTGGB3(TTPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8(" TTP"),LH(L),GLL,WRKS)
  565     CONTINUE
          CALL PKZEROS2( TTPPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined qprhs

C     * SAVE PHYSICS MOISTURE TENDENCY EVERY ISRAD STEPS AND
C     * RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 566 L=1,ILEV
              CALL PUTGGB3(QTPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8(" QTP"),LH(L),GLL,WRKS)
  566     CONTINUE
          CALL PKZEROS2( QTPPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined uprhs

C     * SAVE PHYSICS U-WIND TENDENCY EVERY ISRAD STEPS AND
C     * RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 567 L=1,ILEV
              CALL PUTGGB3(UTPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8(" UTP"),LS(L),GLL,WRKS)
  567     CONTINUE
          CALL PKZEROS2( UTPPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined vprhs

C     * SAVE PHYSICS V-WIND TENDENCY EVERY ISRAD STEPS AND
C     * RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 568 L=1,ILEV
              CALL PUTGGB3(VTPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8(" VTP"),LS(L),GLL,WRKS)
  568     CONTINUE
          CALL PKZEROS2( VTPPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined qconsav

C     * SAVE PHYSICS MOISTURE CORRECTION TENDENCY EVERY ISRAD STEPS AND
C     * RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          CALL PUTGGB3(QADDPAK(1,1),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                        NC4TO8("QADD"),1,GLL,WRKS)
          CALL PUTGGB3(QADDPAK(1,2),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                        NC4TO8("QADD"),2,GLL,WRKS)
          CALL PUTGGB3(QTPHPAK(1,1),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                        NC4TO8("QTPH"),1,GLL,WRKS)
          CALL PUTGGB3(QTPHPAK(1,2),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                        NC4TO8("QTPH"),2,GLL,WRKS)
          DO 569 L=1,ILEV
              CALL PUTGGB3(QTPFPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("QTPF"),LH(L),GLL,WRKS)
  569     CONTINUE
          CALL PKZEROS2(QADDPAK,IJPAK,   2)
          CALL PKZEROS2(QTPHPAK,IJPAK,   2)
          CALL PKZEROS2(QTPFPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined tprhsc

C     * SAVE PHYSICS COMPONENT TEMPERATURE TENDENCIES EVERY ISRAD STEPS
C     * AND RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 570 L=1,ILEV
              CALL PUTGGB3(TTPVPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPV"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPMPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPM"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPP"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPKPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPK"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPN"),LH(L),GLL,WRKS)
  570     CONTINUE

          CALL PKZEROS2(TTPVPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPMPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPCPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPPPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPKPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPNPAK,IJPAK,ILEV)
       END IF
#endif
#if (defined (tprhsc) || defined (radforce))
      IF (LSRAD)                                                 THEN
          K = KOUNT

          DO L=1,ILEV
              CALL PUTGGB3(TTPSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTPLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTPL"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTSCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTSC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(TTLCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("TTLC"),LH(L),GLL,WRKS)
          END DO ! L

          CALL PKZEROS2(TTPSPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTPLPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTSCPAK,IJPAK,ILEV)
          CALL PKZEROS2(TTSCPAK,IJPAK,ILEV)
       END IF
#endif

#if defined (radforce)
C     * SAVE THE HEATING RATE DIAGNOSTIC CALCULATIONS WHICH WILL ALLOW ATTRIBUTION
C     * OF HEATING RATES TO DIFFERENT COMPONENTS.
C     * SINCE IT IS REQUESTED FOR VOLMIP ALSO SAVE THE FLUXES AT THE SURFACE AND
C     * TOA.
       IF (LSGG)                                                 THEN
          K = KOUNT

C     * THE UNPERTURBED HEATING RATES AND FLUX CALCULATIONS ARE SAVED HERE.
C     * THIS IS A BIT WASTEFUL SINCE THE HEATING RATE IS SAVED TO THE FILE AT
C     * LSGG FREQUENCY.
C     * BUT THIS IS REQUIRED SINCE THEY NEED TO BE SAMPLED AT EXACTLY THE SAME
C     * FREQUENCY FOR THE INSTANTANEOUS CALCULATIONS.

           DO L=1,ILEV

            CALL PUTGGB3( HRLPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HRLR"),LH(L),GLL,WRKS)
            CALL PUTGGB3( HRSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HRSR"),LH(L),GLL,WRKS)
            CALL PUTGGB3(HRLCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HLCR"),LH(L),GLL,WRKS)
            CALL PUTGGB3(HRSCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                                NC4TO8("HSCR"),LH(L),GLL,WRKS)

          END DO ! L

          CALL PUTGGB3(FSRPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSRR"),1,GLL,WRKS)
          CALL PUTGGB3(FSRCPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FRCR"),1,GLL,WRKS)
          CALL PUTGGB3(FSOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSOR"),1,GLL,WRKS)
          CALL PUTGGB3(OLRPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("OLRR"),1,GLL,WRKS)
          CALL PUTGGB3(OLRCPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("OLCR"),1,GLL,WRKS)
          CALL PUTGGB3(FSLOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSLR"),1,GLL,WRKS)
          CALL PUTGGB3(FSGPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSGR"),1,GLL,WRKS)
          CALL PUTGGB3(CSBPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FCSR"),1,GLL,WRKS)
          CALL PUTGGB3(FLGPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FLGR"),1,GLL,WRKS)
          CALL PUTGGB3(CLBPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FCLR"),1,GLL,WRKS)
          CALL PUTGGB3(FSSPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSSR"),1,GLL,WRKS)
          CALL PUTGGB3(FDLPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FDLR"),1,GLL,WRKS)
          CALL PUTGGB3(FSSCPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FSCR"),1,GLL,WRKS)
          CALL PUTGGB3(FDLCPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                 NC4TO8("FLCR"),1,GLL,WRKS)

          DO NRF=1,NRFP

           WRITE(RFP_ID,'(I1.1)') NRF

           DO L=1,ILEV

            RFNAME="HRS"//RFP_ID(1:1)
            CALL PUTGGB3(HRSPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NC4TO8(RFNAME(1:4)),LH(L),GLL,WRKS)

            RFNAME="HRL"//RFP_ID(1:1)
            CALL PUTGGB3(HRLPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NC4TO8(RFNAME(1:4)),LH(L),GLL,WRKS)

            RFNAME="HSC"//RFP_ID(1:1)
            CALL PUTGGB3(HRSCPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NC4TO8(RFNAME(1:4)),LH(L),GLL,WRKS)

            RFNAME="HLC"//RFP_ID(1:1)
            CALL PUTGGB3(HRLCPAK_R(1,L,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                   NC4TO8(RFNAME(1:4)),LH(L),GLL,WRKS)

         ENDDO ! L

         RFNAME="FSR"//RFP_ID(1:1)
         CALL PUTGGB3(FSRPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FRC"//RFP_ID(1:1)
         CALL PUTGGB3(FSRCPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FSO"//RFP_ID(1:1)
         CALL PUTGGB3(FSOPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="OLR"//RFP_ID(1:1)
         CALL PUTGGB3(OLRPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="OLC"//RFP_ID(1:1)
         CALL PUTGGB3(OLRCPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FSL"//RFP_ID(1:1)
         CALL PUTGGB3(FSLOPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)

         RFNAME="FSG"//RFP_ID(1:1)
         CALL PUTGGB3(FSGPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FCS"//RFP_ID(1:1)
         CALL PUTGGB3(CSBPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FLG"//RFP_ID(1:1)
         CALL PUTGGB3(FLGPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FCL"//RFP_ID(1:1)
         CALL PUTGGB3(CLBPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)

         RFNAME="FSS"//RFP_ID(1:1)
         CALL PUTGGB3(FSSPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FDL"//RFP_ID(1:1)
         CALL PUTGGB3(FDLPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FSC"//RFP_ID(1:1)
         CALL PUTGGB3(FSSCPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
         RFNAME="FLC"//RFP_ID(1:1)
         CALL PUTGGB3(FDLCPAL_R(1,NRF),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NC4TO8(RFNAME(1:4)),1,GLL,WRKS)
       ENDDO ! NRFP

       HRSPAK_R(:,:,:)  = 0.0
       HRLPAK_R(:,:,:)  = 0.0
       HRSCPAK_R(:,:,:) = 0.0
       HRLCPAK_R(:,:,:) = 0.0

      ENDIF
#endif

#if defined qprhsc

C     * SAVE PHYSICS COMPONENT SPEC. HUM. TENDENCIES EVERY ISRAD STEPS
C     * AND RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 571 L=1,ILEV
              CALL PUTGGB3(QTPVPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("QTPV"),LH(L),GLL,WRKS)
              CALL PUTGGB3(QTPMPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("QTPM"),LH(L),GLL,WRKS)
              CALL PUTGGB3(QTPCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("QTPC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(QTPPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("QTPP"),LH(L),GLL,WRKS)
  571     CONTINUE
          CALL PKZEROS2(QTPVPAK,IJPAK,ILEV)
          CALL PKZEROS2(QTPMPAK,IJPAK,ILEV)
          CALL PKZEROS2(QTPCPAK,IJPAK,ILEV)
          CALL PKZEROS2(QTPPPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined uprhsc

C     * SAVE PHYSICS COMPONENT U-WIND TENDENCIES EVERY ISRAD STEPS
C     * AND RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 572 L=1,ILEV
              CALL PUTGGB3(UTPVPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("UTPV"),LH(L),GLL,WRKS)
              CALL PUTGGB3(UTPGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("UTPG"),LH(L),GLL,WRKS)
              CALL PUTGGB3(UTPCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("UTPC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(UTPSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("UTPS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(UTPNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("UTPN"),LH(L),GLL,WRKS)
  572     CONTINUE
          CALL PKZEROS2(UTPVPAK,IJPAK,ILEV)
          CALL PKZEROS2(UTPGPAK,IJPAK,ILEV)
          CALL PKZEROS2(UTPCPAK,IJPAK,ILEV)
          CALL PKZEROS2(UTPSPAK,IJPAK,ILEV)
          CALL PKZEROS2(UTPNPAK,IJPAK,ILEV)
      ENDIF
#endif
#if defined vprhsc

C     * SAVE PHYSICS COMPONENT V-WIND TENDENCIES EVERY ISRAD STEPS
C     * AND RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

      IF (LSRAD)                                                 THEN
          K = KOUNT
          DO 573 L=1,ILEV
              CALL PUTGGB3(VTPVPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("VTPV"),LH(L),GLL,WRKS)
              CALL PUTGGB3(VTPGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("VTPG"),LH(L),GLL,WRKS)
              CALL PUTGGB3(VTPCPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("VTPC"),LH(L),GLL,WRKS)
              CALL PUTGGB3(VTPSPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("VTPS"),LH(L),GLL,WRKS)
              CALL PUTGGB3(VTPNPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                                NC4TO8("VTPN"),LH(L),GLL,WRKS)
  573     CONTINUE
          CALL PKZEROS2(VTPVPAK,IJPAK,ILEV)
          CALL PKZEROS2(VTPGPAK,IJPAK,ILEV)
          CALL PKZEROS2(VTPCPAK,IJPAK,ILEV)
          CALL PKZEROS2(VTPSPAK,IJPAK,ILEV)
          CALL PKZEROS2(VTPNPAK,IJPAK,ILEV)
      ENDIF
#endif

C       * SAVE PHYSICS COMPONENT TRACER TENDENCIES EVERY ISRAD STEPS
C       * AND RESET ACCUMULATED FIELD TO ZERO AFTER SAVING.

        IF (LSRAD)                                                THEN
          K = KOUNT
          DO 575 N=1,NTRAC
#if defined xconsav

              CALL NAME2(NAM,'PA',N)
              CALL PUTGGB3(XADDPAK(1,1,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,1,GLL,WRKS)
              CALL PUTGGB3(XADDPAK(1,2,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,2,GLL,WRKS)

              CALL NAME2(NAM,'PH',N)
              CALL PUTGGB3(XTPHPAK(1,1,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,1,GLL,WRKS)
              CALL PUTGGB3(XTPHPAK(1,2,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,2,GLL,WRKS)
#endif
            DO 574 L=1,ILEV
#if defined xprhs

              CALL NAME2(NAM,'PT',N)
              CALL PUTGGB3(XTPPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined xconsav

              CALL NAME2(NAM,'PF',N)
              CALL PUTGGB3(XTPFPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined xprhsc

              CALL NAME2(NAM,'PM',N)
              CALL PUTGGB3(XTPMPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)

              CALL NAME2(NAM,'PC',N)
              CALL PUTGGB3(XTPCPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)

              CALL NAME2(NAM,'PP',N)
              CALL PUTGGB3(XTPPPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)

              CALL NAME2(NAM,'PV',N)
              CALL PUTGGB3(XTPVPAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x01

              CALL NAME2(NAM,'X1',N)
              CALL PUTGGB3(X01PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x02

              CALL NAME2(NAM,'X2',N)
              CALL PUTGGB3(X02PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x03

              CALL NAME2(NAM,'X3',N)
              CALL PUTGGB3(X03PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x04

              CALL NAME2(NAM,'X4',N)
              CALL PUTGGB3(X04PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x05

              CALL NAME2(NAM,'X5',N)
              CALL PUTGGB3(X05PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x06

              CALL NAME2(NAM,'X6',N)
              CALL PUTGGB3(X06PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x07

              CALL NAME2(NAM,'X7',N)
              CALL PUTGGB3(X07PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x08

              CALL NAME2(NAM,'X8',N)
              CALL PUTGGB3(X08PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
#if defined x09

              CALL NAME2(NAM,'X9',N)
              CALL PUTGGB3(X09PAK(1,L,N),LON1,ILAT,KHEM,NPGG,K,NUTD,
     1                     NAM,LH(L),GLL,WRKS)
#endif
  574       CONTINUE

#if defined xprhs
            CALL PKZEROS2(XTPPAK(1,1,N),IJPAK,ILEV)
#endif
#if defined xconsav
            CALL PKZEROS2(XADDPAK(1,1,N),IJPAK,   2)
            CALL PKZEROS2(XTPHPAK(1,1,N),IJPAK,   2)
            CALL PKZEROS2(XTPFPAK(1,1,N),IJPAK,ILEV)
#endif
#if defined xprhsc
            CALL PKZEROS2(XTPVPAK(1,1,N),IJPAK,ILEV)
            CALL PKZEROS2(XTPMPAK(1,1,N),IJPAK,ILEV)
            CALL PKZEROS2(XTPCPAK(1,1,N),IJPAK,ILEV)
            CALL PKZEROS2(XTPPPAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x01
            CALL PKZEROS2( X01PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x02
            CALL PKZEROS2( X02PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x03
            CALL PKZEROS2( X03PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x04
            CALL PKZEROS2( X04PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x05
            CALL PKZEROS2( X05PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x06
            CALL PKZEROS2( X06PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x07
            CALL PKZEROS2( X07PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x08
            CALL PKZEROS2( X08PAK(1,1,N),IJPAK,ILEV)
#endif
#if defined x09
            CALL PKZEROS2( X09PAK(1,1,N),IJPAK,ILEV)
#endif
  575     CONTINUE
        ENDIF
C
#if defined isavdts
      IF(NSECS.EQ.0)                                  THEN
C
C        * RE-SET "IMDH" BACK TO CURRENT VALUE.
C
         IMDH=IMDHN
      ENDIF
#endif
#ifdef cf_sites
      IF (LSST) THEN
! SAVE THE DATA FROM A SELECT NUMBER OF POINTS TO FILE NUSITE
         K=KOUNT

! WRITE FIELDS TO A FILE

! APPROACH IS TO GATHER THE FIELDS FOR EACH LEVEL AND THEN EXTRACT
! THE DATA FROM THE FIELDS.  THE VARIABLE STNPAK CONTAINS AN INTEGER
! WHICH ASSOCIATES A POINT WITH A STATION NUMBER.

! GO THROUGH AND WRITE OUT THE FIELDS TO NUSITE

! GCM LONGITUDES
         VAR_NAME = "GLON"
         NNAME = NC4TO8(VAR_NAME)
         L = 1
         CALL WRITE_STATION_INFO(DLONPAK,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! GCM LONGITUDES
         VAR_NAME = "GLAT"
         NNAME = NC4TO8(VAR_NAME)
         L = 1
         CALL WRITE_STATION_INFO(DLATPAK,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 2D FIELDS
         L = 1

! 2m TEMPERATURE
        VAR_NAME ="  ST"
        NNAME = NC4TO8(VAR_NAME)
        CALL WRITE_STATION_INFO(STPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                          LON1,ILAT,L,NUM_SITES,NUSITE)

! SKIN TEMPERATURE
         VAR_NAME ="  GT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(GTPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! MEAN SEA LEVEL PRESSURE
         VAR_NAME ="PMSL"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(PMSLIPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SURFACE PRESSURE (TO ADD)
          VAR_NAME ="  PS"
          NNAME = NC4TO8(VAR_NAME)
          CALL WRITE_STATION_INFO(PSPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                            LON1,ILAT,L,NUM_SITES,NUSITE)

! 2M EAST WIND SPEED
         VAR_NAME ="  SU"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SUPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 2M NORTH WIND SPEED
         VAR_NAME ="  SV"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SVPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 2M WIND SPEED
         VAR_NAME ="  WS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SWPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 2M RELATIVE HUMIDITY
         VAR_NAME =" SRH"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SRHPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 2M SPECIFIC HUMIDITY
         VAR_NAME ="  SQ"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SQPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! TOTAL PRECIPITATION
         VAR_NAME =" PCP"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(PCPPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SNOW
         VAR_NAME ="PCPN"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(PCPNPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CONVECTIVE PRECIPITATION
         VAR_NAME ="PCPC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(PCPCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SURFACE EVAPORATION
         VAR_NAME =" QFS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QFSIPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SURFACE SUBLIMATION
         VAR_NAME =" QFN"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QFNPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

         VAR_NAME ="QFVF"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QFVFPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! DOWNWARD EASTWARD WINDSTRESS
         VAR_NAME =" UFS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(UFSPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! DOWNWARD NORTHWARD WINDSTRESS
         VAR_NAME =" VFS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(VFSPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! LATENT HEAT FLUX
         VAR_NAME =" HFL"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(HFLPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SENSIBLE HEAT FLUX
         VAR_NAME =" HFS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(HFSPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! LW DOWNWARD AT SURFACE
         VAR_NAME =" FDL"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FDLPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! NET LW DOWNWARD AT SURFACE
         VAR_NAME =" FLG"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FLGPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SW DOWNWARD AT SURFACE
         VAR_NAME =" FSS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSSPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! NET SW DOWNWARD AT SURFACE
         VAR_NAME =" FSG"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSGPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CLEAR-SKY SW DOWNWARD AT SURFACE
         VAR_NAME ="FSSC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSSCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CLEAR-SKY NET SW DOWNWARD AT SURFACE
         VAR_NAME ="FSGC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSGCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CLEAR-SKY LW DOWNWARD AT SURFACE
         VAR_NAME ="FDLC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FDLCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SW DOWNWARD AT TOA
         VAR_NAME =" FSO"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSOPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! SW UPWARD AT TOA
         VAR_NAME =" FSR"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSRPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! LW UPWARD AT TOA
         VAR_NAME =" OLR"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(OLRPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CLEAR-SKY LW UPWARD AT TOA
         VAR_NAME ="OLRC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(OLRCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! CLEAR-SKY SW UPWARD AT TOA
         VAR_NAME ="FSRC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(SRCPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! PRECIPITABLE WATER
         VAR_NAME ="PWAT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(PWATPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! TOTAL CLOUD FRACTION
         VAR_NAME ="CLDT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CLDTPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! LIQUID CLOUD WATER PATH (GRID-MEAN)
         VAR_NAME ="CLWT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CLWTPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! ICE CLOUD WATER PATH (GRID-MEAN)
         VAR_NAME ="CICT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CICTPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! NET RADIATIVE FLUX (SW+LW) AT TOA
         VAR_NAME ="BALT"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(BALTPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! PRESSURE AT CONVECTION BASE
         VAR_NAME =" BCD"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(BCDPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! PRESSURE AT CONVECTION TOP
         VAR_NAME =" TCD"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TCDPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! FRACTION OF TIME CONVECTION OCCURS
         VAR_NAME ="CDCB"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CDCBPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! FRACTION OF TIME SHALLOW CONVECTION OCCURS
         VAR_NAME ="CSCB"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CSCBPAL,CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,L,NUM_SITES,NUSITE)

! 3D FIELDS
      DO L = 1, ILEV

! CLOUD AMOUNT
         VAR_NAME =" CLD"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CLDPAK(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! LIQUID CLOUD WATER (GRID MEAN)
         VAR_NAME =" CLW"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CLWPAK(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! ICE CLOUD WATER (GRID MEAN)
         VAR_NAME =" CIC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CICPAK(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! NET CONVECTIVE MASS FLUX
         VAR_NAME =" DMC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(DMCPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE
         VAR_NAME ="   T"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TAPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! EASTWARD WIND
         VAR_NAME ="   U"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(UAPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! NORTHWARD WIND
         VAR_NAME ="   V"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(VAPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! SPECIFIC HUMIDITY
         VAR_NAME ="   Q"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QAPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! RELATIVE HUMIDITY
         VAR_NAME ="  RH"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(RHPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! OMEGA
         VAR_NAME ="OMET"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(OMETPAK(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! GEOPOTENTIAL HEIGHT
         VAR_NAME ="  ZG"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(ZGPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! EDDY VISCOSITY COEFFICIENT FOR MOMENTUM
         VAR_NAME =" RKM"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(RKMPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! EDDY VISCOSITY COEFFICIENT FOR TEMPERATURE
         VAR_NAME =" RKH"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(RKHPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! CLEAR-SKY LW HEATING
         VAR_NAME ="TTLC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTLCPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! CLEAR-SKY SW HEATING
         VAR_NAME ="TTSC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTSCPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! STRATIFORM LIQUID CLOUD EFFECTIVE RADIUS
         VAR_NAME ="RLIQ"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(RLIQPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="CLIQ"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CLIQPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! STRATIFORM ICE CLOUD EFFECTIVE RADIUS
         VAR_NAME ="RICE"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(RICEPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="CICE"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(CICEPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE TENDENCY DUE TO PHYSICS
         VAR_NAME =" TTP"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE TENDENCY DUE TO STRAT. CLOUD AND PBL MIXING
         VAR_NAME ="TTPP"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPPPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="TTPV"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPVPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE TENDENCY DUE TO LW HEATING
         VAR_NAME ="TTPL"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPLPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE TENDENCY DUE TO SW HEATING
         VAR_NAME ="TTPS"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPSPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! TEMPERATURE TENDENCY DUE TO CONVECTION
         VAR_NAME ="TTPC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPCPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="TTPM"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(TTPMPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! SPECIFIC HUMIDITY TENDENCY DUE TO CONVECTION
         VAR_NAME ="QTPC"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QTPCPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="QTPM"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QTPMPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! SPECIFIC HUMIDITY TENDENCY DUE TO STRAT. CLOUD AND PBL MIXING
         VAR_NAME ="QTPP"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QTPPPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

         VAR_NAME ="QTPV"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QTPVPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)

! SPECIFIC HUMIDITY TENDENCY DUE TO PHYSICS
         VAR_NAME =" QTP"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(QTPPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LH(L),NUM_SITES,NUSITE)
       END DO  ! L

! 3D RADIATIVE FLUX FIELDS
      DO L = 1, ILEV+2
! LW UPWARD
         VAR_NAME ="FLAU"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FLAUPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

! SW UPWARD
         VAR_NAME ="FSAU"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSAUPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

! CLEAR-SKY LW UPWARD
         VAR_NAME ="FLCU"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FLCUPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

! CLEAR-SKY SW UPWARD
         VAR_NAME ="FSCU"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSCUPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

! CLEAR-SKY LW DOWNWARD
         VAR_NAME ="FLCD"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FLCDPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

! CLEAR-SKY SW DOWNWARD
         VAR_NAME ="FSCD"
         NNAME = NC4TO8(VAR_NAME)
         CALL WRITE_STATION_INFO(FSCDPAL(1,L),CF_SITE_IND,NNAME,KOUNT, ! INPUT
     1                           LON1,ILAT,LR(L),NUM_SITES,NUSITE)

       END DO ! L

      ENDIF !LSST

#endif ! cf_sites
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
