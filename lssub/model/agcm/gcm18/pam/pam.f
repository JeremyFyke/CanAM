      SUBROUTINE PAM(TRAC,TRRAT,
     1               ZHA,ZFA,PHA,PFA,DPA,TA,RVA,QTNA,HMNA,RHA,WCTA,
     2               SPMREP,SZMLWC,SPFSNOW,SPFRAIN,SZCLF,SCLRFR,SCLRFS,
     3               SPFEVAP,SPFSUBL,SGPR,SOAP,DOCEM1S,DOCEM2S,DOCEM3S,
     4               DOCEM4S,DBCEM1S,DBCEM2S,DBCEM3S,DBCEM4S,DSUEM1S,
     5               DSUEM2S,DSUEM3S,DSUEM4S,
     6               XO3,XNA,XAM,XNH3,FCANA,PBLTS,SMFRDU,FCSA,FGSA,FCA,
     7               FGA,ZSPDDD,ZSPDSS,ZSPDDU,CDMLA,CDMNLA,USTARD,
     8               FLNDDU,FOCNDU,MASKSS,SICNDU,GTRDU,FNDU,
     9               SPOT,ST02,ST03,ST04,ST06,ST13,ST14,ST15,
     1               ST16,ST17,SUZ0,SLAI,ATAUS,ZFSA,PFSA,
     2               OEDNIO,OERCIO,OIDNIO,OIRCIO,SVVBIO,PSVVIO,SVMBIO,
     3               SVCBIO,PNVBIO,PNMBIO,PNCBIO,PSVBIO,PSMBIO,PSCBIO,
     4               QNVBIO,QNMBIO,QNCBIO,QSVBIO,QSMBIO,QSCBIO,QGVBIO,
     5               QGMBIO,QGCBIO,QDVBIO,QDMBIO,QDCBIO,ONVBIO,ONMBIO,
     6               ONCBIO,OSVBIO,OSMBIO,OSCBIO,OGVBIO,OGMBIO,OGCBIO,
     7               DEVBIO,PDEVIO,DEMBIO,DECBIO,DIVBIO,PDIVIO,DIMBIO,
     8               DICBIO,REVBIO,PREVIO,REMBIO,RECBIO,RIVBIO,PRIVIO,
     9               RIMBIO,RICBIO,
     1               CDNC,BCIC,
     2               CORN,CORM,RSN1,RSM1,RSN2,RSM2,RSN3,RSM3,SNCN,SSUN,
     3               SCND,SGSP,CCN,CCNE,CC02,CC04,CC08,CC16,RCRI,SUPS,
     4               VRN1,VRM1,VRN2,VRM2,VRN3,VRM3,VNCN,VASN,VCND,VGSP,
     5               DEFX,DEFN,VOAE,VBCE,VASE,VMDE,
     6               VSSE,VOAW,VBCW,VASW,VMDW,VSSW,VOAD,VBCD,VASD,VMDD,
     7               VSSD,VOAG,VBCG,VASG,VMDG,VSSG,VASI,VAS1,VAS2,VAS3,
     8               HENR,O3FRC,VCCN,VCNE,DMAC,DMCO,DNAC,DNCO,DUWD,DUST,
     9               DUTH,FALL,FA10,FA2,FA1,USMK,DEFA,DEFC,
     1               KAVGS,DT,SICN_CRT,CO2,ICANA,LEVA,ILGA,KNT,ISVDUST)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PLA AEROSOL MODEL (PAM).
C
C     HISTORY:
C     --------
C     * APR 22/2015 - K.VONSALZEN   VERSION 2 OF PAM FOR CANAM4.3: 
C     *                             CHANGES RELATED TO LAND-SURFACE, 
C     *                             CLOUD MICROPHYSICS, AND DIAGNOSTICS
C     * JUN 10/2014 - K.VONSALZEN   REVISED AVERAGING PROCEDURE FOR CLOUD
C     *                             RESULTS AND SUBRGRID SCALE TRACERS
C     * MAY 26/2010 - K.VONSALZEN   CHANGE CALL TO NM2PARX
C     * FEB 11/2010 - K.VONSALZEN   NEW, BASED ON GCM (VDO154+PLD030)
C
C-----------------------------------------------------------------------
C
      USE COMPAR
      USE SDPARM
      USE SDCODE
      USE SDEMI
      USE SCPARM
      USE SDPHYS
C
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
C
C     * LOCAL PARAMETERS.
C
      REAL, PARAMETER :: SVREF=0.002
      REAL, PARAMETER :: SVMIN=0.00001
      REAL, PARAMETER :: DNREF=50.E+06
      REAL, PARAMETER :: RCREF=0.1E-06
      REAL, PARAMETER :: ZCTHR=0.99
      INTEGER, PARAMETER :: ICFRQ=12     ! NUMBER OF TIME STEPS BETWEEN CALLS
                                         ! OF ACTIVATION CODE
C
C     * PAM IN/OUTPUT VARIABLES AND PARAMETERS
C
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)      ::
     1                                                           QNCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) ::
     1                                                           QSCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)      ::
     1                                                           ONCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) ::
     1                                                           OSCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)      ::
     1                                                           PNCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) ::
     1                                                           PSCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           QGCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           QDCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           OGCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           SVCBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT,NRMFLD)        ::
     1                                                           DECBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           DICBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT,NRMFLD)        ::
     1                                                           RECBIO
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)             ::
     1                                                           RICBIO
C
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NTRACT)                ::
     1                                                       TRAC,TRRAT
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT)                  ::
     1                                                    OEDNIO,OERCIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                      OIDNIO,OIRCIO,SVVBIO,PSVVIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           SVMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT)                ::
     1                                                           PNVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)         ::
     1                                                           PNMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT)           ::
     1                                                           PSVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD)    ::
     1                                                           PSMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT)                ::
     1                                                           QNVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)         ::
     1                                                           QNMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT)           ::
     1                                                           QSVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD)    ::
     1                                                           QSMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                                           QGVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           QGMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                                           QDVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           QDMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT)                ::
     1                                                           ONVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD)         ::
     1                                                           ONMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT)           ::
     1                                                           OSVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD)    ::
     1                                                           OSMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                                           OGVBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           OGMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT)                  ::
     1                                                    DEVBIO,PDEVIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT,NRMFLD)           ::
     1                                                           DEMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                                    DIVBIO,PDIVIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           DIMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT)                  ::
     1                                                    REVBIO,PREVIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT,NRMFLD)           ::
     1                                                           REMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)                       ::
     1                                                    RIVBIO,PRIVIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD)                ::
     1                                                           RIMBIO
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: SGPR,SOAP
C
C     * PAM INPUT VARIABLES AND PARAMETERS.
C
      INTEGER, INTENT(IN) :: ICANA,LEVA,ILGA,KNT,ISVDUST
      REAL,INTENT(IN) :: DT,SICN_CRT,CO2
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: ZHA,ZFA,PHA,PFA,DPA,TA,
     1                                          RVA,QTNA,HMNA,RHA,WCTA
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SPMREP,SZMLWC,SPFSNOW,
     1                                          SPFRAIN,SZCLF,SCLRFR,
     2                                          SCLRFS,SPFEVAP,SPFSUBL
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DOCEM1S,DOCEM2S,DOCEM3S,
     1                                          DOCEM4S,DBCEM1S,DBCEM2S,
     2                                          DBCEM3S,DBCEM4S,DSUEM1S,
     3                                          DSUEM2S,DSUEM3S,DSUEM4S
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: XO3,XNA,XAM,XNH3
      REAL, INTENT(IN), DIMENSION(ILGA,ICANA+1) :: FCANA
      REAL, INTENT(IN), DIMENSION(ILGA)     ::  SMFRDU,FCSA,FGSA,FCA,
     1                                          FGA,ZSPDDD,ZSPDSS,
     2                                          ZSPDDU,CDMLA,CDMNLA,
     3                                          USTARD
      REAL, INTENT(IN), DIMENSION(ILGA)     ::  FLNDDU,FOCNDU,MASKSS,
     1                                          SICNDU,GTRDU,FNDU
      REAL, INTENT(IN), DIMENSION(ILGA)      :: SUZ0,SLAI,SPOT,ST02,
     1                                          ST03,ST04,ST06,ST13,
     2                                          ST14,ST15,ST16,ST17
      REAL, INTENT(IN), DIMENSION(ILGA)      :: ATAUS,ZFSA,PFSA
      INTEGER, INTENT(IN), DIMENSION(ILGA)   :: PBLTS
C
C     * PAM OUTPUT VARIABLES.
C
      LOGICAL, INTENT(OUT) :: KAVGS
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA)   :: CORN,CORM,RSN1,RSM1,
     1                                             RSN2,RSM2,RSN3,RSM3,
     2                                             CDNC,BCIC
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: VRN1,VRM1,VRN2,VRM2,
     1                                             VRN3,VRM3
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: VNCN,VASN,VCND,VGSP
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA)   :: SNCN,SSUN,SCND,SGSP,
     1                                             CCN,CCNE,CC02,CC04,
     2                                             CC08,CC16,RCRI,SUPS,
     3                                             HENR,O3FRC
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: DEFX,DEFN
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: VOAE,VBCE,VASE,VMDE,
     1                                             VSSE,VOAW,VBCW,VASW,
     2                                             VMDW,VSSW,VOAD,VBCD,
     3                                             VASD,VMDD,VSSD,VOAG,
     4                                             VBCG,VASG,VMDG,VSSG,
     5                                             VCCN,VCNE,VASI,VAS1,
     6                                             VAS2,VAS3
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDUST) :: DMAC,DMCO,DNAC,DNCO
      REAL, INTENT(OUT), DIMENSION(ILGA) ::        DUWD,DUST,DUTH,FALL,
     1                                             FA10,FA2,FA1,USMK,
     2                                             DEFA,DEFC
C
C     * GENERAL PLA VARIABLES.
C
      REAL, DIMENSION(ILGA,LEVA)          :: DGDT,H2SO4,RESN,RESM,RHOA,
     1                                       SV,PIHENR,PEHENR,VITRM,
     2                                       SVB,SVF,SO2,H2O2,DSIVDT,
     3                                       DHPDT,SO2FRC,HPFRC,SCF,
     4                                       OGAS,O3FRT,RHAM
      REAL, DIMENSION(ILGA,LEVA)          :: DERSN,DERSM,DIRSN,DIRSMN,
     1                                       DIRSMS,DENNCL,DECNCL,
     2                                       DINNCL,DICNCL,DECND,DICND,
     3                                       DSICP,DWR1N,DWR2N,DWR3N,
     4                                       DWR1M,DWR2M,DWR3M,DWS1N,
     5                                       DWS2N,DWS3N,DWS1M,DWS2M,
     6                                       DWS3M,DNCLDT
      REAL, DIMENSION(ILGA,ISDUST*2)      :: DIAGMAS,DIAGNUM
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: DESIZE,DEFLUX,DEFNUM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0,PEPHIS0,PEDDN,
     1                                       PEWETRC,PEWETRB,PENFRC,
     2                                       PEMFRC,PESTICK,
     3                                       PIDPHI0,PIPHIS0,PIDDN,
     4                                       PIWETRC,PIWETRB,PINFRC,
     5                                       PISUM,PISTICK
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0,PEPHI0,PEPSI,PENUM,
     1                                       PEMAS,PEDNDT,PEDMDT,
     2                                       PIN0,PIPHI0,PIPSI,PINUM,
     3                                       PIMAS,PIDNDT,PIDMDT
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRC,PIMFRC,PIDFDT
      LOGICAL :: KAVGO
C
C     * DRY DEPOSITION.
C
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEFLXN,PEFLXM
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: PEVDRN,PEVDRM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PIFLXN,PIFLXM
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: PIVDRN,PIVDRM
C
C     * CCN-RELATED FIELDS.
C
      REAL, DIMENSION(ILGA,LEVA) :: TMPM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PECDNC,PERCI
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: PICDNC,PIRCI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CECDNC,CERCI,CERCIT
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: CICDNC,CIRCI,CIRCIT
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: SECDNC,SERCI
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: SICDNC,SIRCI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CEDDNSL,CEDDNIS,CEWETRB,
     1                                       CENUIO,CEEPSM,CEMOLW,
     2                                       CEDDNC,CERC,CESC,CEKAPPA,
     3                                       CEPHIS0,CEDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CIDDNSL,CIDDNIS,CIWETRB,
     1                                       CINUIO,CIEPSM,CIMOLW,
     2                                       CIDDNC,CIRC,CISC,CIKAPPA,
     3                                       CIPHIS0,CIDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: EMCDNC
C
C     * FOR EXTRA OUTPUT.
C
      LOGICAL, ALLOCATABLE, DIMENSION(:,:)     :: KCLDF
      REAL, DIMENSION(ILGA)                    :: VOAT,VBCT,VAST,VMDT,
     1                                            VSST
C
      INTEGER*4 :: LENG
C
C-----------------------------------------------------------------------
C     * SWITCHES.
C
      IF ( KAVG .AND. KEXTSO4==0 .AND. KINTSO4>0 ) THEN
        KAVGS=.TRUE.
      ELSE
        KAVGS=.FALSE.
      ENDIF
      IF ( KAVG .AND. KEXTOC==0 .AND. KINTOC>0 ) THEN
        KAVGO=.TRUE.
      ELSE
        KAVGO=.FALSE.
      ENDIF
C
C     * ALLOCATE MEMORY FOR PLA SECTION SIZE PARAMETER ARRAYS.
C
      IF ( KXTRA1 ) THEN
        ALLOCATE(KCLDF(ILGA,LEVA))
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHIS0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDPHI0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PESTICK(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEWETRC(ILGA,LEVA,ISAEXT))
        ALLOCATE(PENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDNDT (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDMDT (ILGA,LEVA,ISAEXT))
        ALLOCATE(PENFRC (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMFRC (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEFLXN (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEFLXM (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEVDRN (ILGA,ISAEXT))
        ALLOCATE(PEVDRM (ILGA,ISAEXT))
      ENDIF
      IF ( ISAEXTB > 0 ) THEN
        ALLOCATE(PEWETRB(ILGA,LEVA,ISAEXTB))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHIS0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDPHI0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PISTICK(ILGA,LEVA,ISAINT))
        ALLOCATE(PIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIWETRC(ILGA,LEVA,ISAINT))
        ALLOCATE(PINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIDNDT (ILGA,LEVA,ISAINT))
        ALLOCATE(PIDMDT (ILGA,LEVA,ISAINT))
        ALLOCATE(PINFRC (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIDFDT (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIMFRC (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIFLXN (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFLXM (ILGA,LEVA,ISAINT))
        ALLOCATE(PIVDRN (ILGA,ISAINT))
        ALLOCATE(PIVDRM (ILGA,ISAINT))
      ENDIF
      IF ( ISAINTB > 0 ) THEN
        ALLOCATE(PIWETRB(ILGA,LEVA,ISAINTB))
      ENDIF
C
C     * CCN-RELATED FIELDS.
C
      ALLOCATE(EMCDNC(ILGA,LEVA))
      IF ( KEXT > 0 ) THEN
        ALLOCATE(PECDNC(ILGA,LEVA,KEXT))
        ALLOCATE(PERCI (ILGA,LEVA,KEXT))
        ALLOCATE(CECDNC(ILGA,LEVA,KEXT))
        ALLOCATE(CERCI (ILGA,LEVA,KEXT))
        IF ( KXTRA1 ) THEN
          ALLOCATE(CERCIT(ILGA,LEVA,KEXT))
        ENDIF
        ALLOCATE(SECDNC(ILGA,LEVA,KEXT))
        ALLOCATE(SERCI (ILGA,LEVA,KEXT))
      ENDIF
      IF ( KINT > 0 ) THEN
        ALLOCATE(PICDNC(ILGA,LEVA))
        ALLOCATE(PIRCI (ILGA,LEVA))
        ALLOCATE(CICDNC(ILGA,LEVA))
        ALLOCATE(CIRCI (ILGA,LEVA))
        IF ( KXTRA1 ) THEN
          ALLOCATE(CIRCIT(ILGA,LEVA))
        ENDIF
        ALLOCATE(SICDNC(ILGA,LEVA))
        ALLOCATE(SIRCI (ILGA,LEVA))
      ENDIF
      IF ( ISEXT > 0 ) THEN
        ALLOCATE(CEPHIS0(ILGA,LEVA,ISEXT))
        ALLOCATE(CEDPHI0(ILGA,LEVA,ISEXT))
      ENDIF
      IF ( ISEXTB > 0 ) THEN
        ALLOCATE(CEWETRB(ILGA,LEVA,ISEXTB))
        ALLOCATE(CEDDNC (ILGA,LEVA,ISEXTB))
        ALLOCATE(CEDDNSL(ILGA,LEVA,ISEXTB))
        ALLOCATE(CEDDNIS(ILGA,LEVA,ISEXTB))
        ALLOCATE(CENUIO (ILGA,LEVA,ISEXTB))
        ALLOCATE(CEKAPPA(ILGA,LEVA,ISEXTB))
        ALLOCATE(CEMOLW (ILGA,LEVA,ISEXTB))
        ALLOCATE(CEEPSM (ILGA,LEVA,ISEXTB))
        ALLOCATE(CERC   (ILGA,LEVA,ISEXTB))
        ALLOCATE(CESC   (ILGA,LEVA,ISEXTB))
      ENDIF
      IF ( ISINT > 0 ) THEN
        ALLOCATE(CIPHIS0(ILGA,LEVA,ISINT))
        ALLOCATE(CIDPHI0(ILGA,LEVA,ISINT))
      ENDIF
      IF ( ISINTB > 0 ) THEN
        ALLOCATE(CIWETRB(ILGA,LEVA,ISINTB))
        ALLOCATE(CIDDNC (ILGA,LEVA,ISINTB))
        ALLOCATE(CIDDNSL(ILGA,LEVA,ISINTB))
        ALLOCATE(CIDDNIS(ILGA,LEVA,ISINTB))
        ALLOCATE(CINUIO (ILGA,LEVA,ISINTB))
        ALLOCATE(CIKAPPA(ILGA,LEVA,ISINTB))
        ALLOCATE(CIMOLW (ILGA,LEVA,ISINTB))
        ALLOCATE(CIEPSM (ILGA,LEVA,ISINTB))
        ALLOCATE(CIRC   (ILGA,LEVA,ISINTB))
        ALLOCATE(CISC   (ILGA,LEVA,ISINTB))
      ENDIF
C
C-----------------------------------------------------------------------
C     * AEROSOL SIZE INFORMATION.
C
      DO IS=1,ISAEXT
        PEDPHI0(:,:,IS)=PEDPHIS(IS)
        PEPHIS0(:,:,IS)=PEPHISS(IS)
      ENDDO
      DO IS=1,ISAINT
        PIDPHI0(:,:,IS)=PIDPHIS(IS)
        PIPHIS0(:,:,IS)=PIPHISS(IS)
      ENDDO
C
C     * DRY PARTICLE DENSITIES FOR EXTERNALLY MIXED AEROSOL TYPES.
C
      DO IS=1,ISAEXT
        KX=SEXTF%ISAER(IS)%ITYP
        PEDDN  (:,:,IS)=AEXTF%TP(KX)%DENS
        PESTICK(:,:,IS)=AEXTF%TP(KX)%STICK
      ENDDO
C
C     * INITIALIZE DRY PARTICLE DENSITIES FOR INTERNALLY MIXED
C     * AEROSOL TYPES. THE DENSITIES ARE LATER CALCULATED AS A
C     * FUNCTION OF AEROSOL MASS.
C
      DO IS=1,ISAINT
        PIDDN  (:,:,IS)=YNA
        PISTICK(:,:,IS)=AINTF%STICK
      ENDDO
C
C-----------------------------------------------------------------------
C     * AEROSOL SIZE INFORMATION FOR CCN-RELATED CALCULATIONS.
C
      DO IS=1,ISEXT
      DO L=1,LEVA
      DO IL=1,ILGA
        CEPHIS0(IL,L,IS)=CEPHI(IS)%VL
        CEDPHI0(IL,L,IS)=CEPHI(IS)%VR-CEPHI(IS)%VL
      ENDDO
      ENDDO
      ENDDO
      DO IS=1,ISINT
      DO L=1,LEVA
      DO IL=1,ILGA
        CIPHIS0(IL,L,IS)=CIPHI(IS)%VL
        CIDPHI0(IL,L,IS)=CIPHI(IS)%VR-CIPHI(IS)%VL
      ENDDO
      ENDDO
      ENDDO
C
C     * CALCULATE DENSITIES FOR EXTERNALLY MIXED AEROSOL TYPES AT
C     * CENTRES OF SUB-SECTIONS.
C
      IF ( ISEXT > 0 ) THEN
        ISC=0
        DO IS=1,ISWEXT
          KX=SEXTF%ISWET(IS)%ITYP
          DO IST=1,ISESC
            ISC=ISC+1
            CEDDNC(:,:,ISC)=AEXTF%TP(KX)%DENS
          ENDDO
        ENDDO
      ENDIF
C
C     * CALCULATE DENSITIES, NUMBER OF IONS IN SOLUTION AND THEIR
C     * MOLECULAR WEIGHT FOR DRY SIZE DISTRIBUTION FOR EXTERNALLY
C     * MIXED AEROSOL TYPES AT BOUNDARIES OF SUB-SECTIONS.
C
      IF ( ISEXTB > 0 ) THEN
        ISC=0
        DO IS=1,ISWEXT-1
          KX=SEXTF%ISWET(IS)%ITYP
          KXP=SEXTF%ISWET(IS+1)%ITYP
          DO IST=1,ISESC
            ISC=ISC+1
            CEDDNSL(:,:,ISC)=AEXTF%TP(KX)%DENS
            CENUIO (:,:,ISC)=AEXTF%TP(KX)%NUIO
            CEKAPPA(:,:,ISC)=AEXTF%TP(KX)%KAPPA
            CEMOLW (:,:,ISC)=AEXTF%TP(KX)%MOLW
          ENDDO
          IF ( KXP /= KX ) THEN
            ISC=ISC+1
            CEDDNSL(:,:,ISC)=AEXTF%TP(KX)%DENS
            CENUIO (:,:,ISC)=AEXTF%TP(KX)%NUIO
            CEKAPPA(:,:,ISC)=AEXTF%TP(KX)%KAPPA
            CEMOLW (:,:,ISC)=AEXTF%TP(KX)%MOLW
          ENDIF
        ENDDO
        KX=SEXTF%ISWET(ISWEXT)%ITYP
        DO IST=1,ISESC
          ISC=ISC+1
          CEDDNSL(:,:,ISC)=AEXTF%TP(KX)%DENS
          CENUIO (:,:,ISC)=AEXTF%TP(KX)%NUIO
          CEKAPPA(:,:,ISC)=AEXTF%TP(KX)%KAPPA
          CEMOLW (:,:,ISC)=AEXTF%TP(KX)%MOLW
        ENDDO
        ISC=ISC+1
        CEDDNSL(:,:,ISC)=AEXTF%TP(KX)%DENS
        CENUIO (:,:,ISC)=AEXTF%TP(KX)%NUIO
        CEKAPPA(:,:,ISC)=AEXTF%TP(KX)%KAPPA
        CEMOLW (:,:,ISC)=AEXTF%TP(KX)%MOLW
      ENDIF
C
C     * FRACTION OF SOLUBLE MASS AND DENSITY OF INSOLUBLE MATERIAL
C     * FOR EXTERNALLY MIXED AEROSOL TYPES AT BOUNDARIES OF
C     * SUB-SECTIONS.
C
      IF ( ISAEXT > 0 ) THEN
        CEEPSM=1.
        CEDDNIS=YNA
      ENDIF
C
C-----------------------------------------------------------------------
C     * PLA DIAGNOSTIC FIELDS.
C
      IF ( KXTRA2 ) THEN
        CORN=0.
        CORM=0.
        RSN1=0.
        RSM1=0.
        VRN1=0.
        VRM1=0.
        RSN2=0.
        RSM2=0.
        VRN2=0.
        VRM2=0.
      ENDIF
C
C     * METEOROLOGICAL VARIABLES FOR PLA CALCULATIONS.
C
      SV =MIN(RHA-1.,-0.01)
      RHOA=PHA/(RGAS*TA)
      VITRM=DPA/GRAV
C
C     * EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
C     * TRACER ARRAYS IN THE GCM.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=TRAC(:,:,INSEX:INFEX)
        PEMAS=TRAC(:,:,IMSEX:IMFEX)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=TRAC(:,:,INSIN:INFIN)
      ENDIF
C
C     * TOTAL MASS AND MASS FRACTIONS FOR INTERNALLY MIXED TYPES
C     * OF AEROSOL.
C
      IF ( ISAINT > 0 ) PIMAS=0.
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        PIMAS(:,:,IS)=PIMAS(:,:,IS)+TRAC(:,:,IMLIN)
      ENDDO
      ENDDO
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        DO L=1,LEVA
        DO IL=1,ILGA
          XRTMP=TRAC(IL,L,IMLIN)
          IF ( PIMAS(IL,L,IS) > MAX(XRTMP/YLARGE,YTINY) ) THEN
            IF ( XRTMP > YTINY ) THEN
              PIFRC(IL,L,IS,KX)=MIN(MAX(XRTMP/PIMAS(IL,L,IS),0.),1.)
            ELSE
              PIFRC(IL,L,IS,KX)=0.
            ENDIF
          ELSE
            PIFRC(IL,L,IS,KX)=1./REAL(SINTF%ISAER(IS)%ITYPT)
          ENDIF
        ENDDO
        ENDDO
      ENDDO
      ENDDO
C
C     * EXTRACT FRACTION OF CLOUDY-SKY/CLEAR-SKY FOR AEROSOL
C     * CONCENTRATIONS.
C
      IF ( ISAEXT > 0 ) THEN
        PENFRC=TRRAT(:,:,INSEX:INFEX)
        PEMFRC=TRRAT(:,:,IMSEX:IMFEX)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINFRC=TRRAT(:,:,INSIN:INFIN)
      ENDIF
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        DO L=1,LEVA
        DO IL=1,ILGA
          PIMFRC(IL,L,IS,KX)=PIFRC(IL,L,IS,KX)*TRRAT(IL,L,IMLIN)
        ENDDO
        ENDDO
      ENDDO
      ENDDO
C
C     * EXTRACT CONCENTRATIONS FOR GASES.
C
      SO2FRC=TRRAT(:,:,JSO2)
      HPFRC=TRRAT(:,:,JHPO)
      H2SO4=TRAC(:,:,JGS6)
      OGAS=TRAC(:,:,JGSP)
      SOAP=OGAS+SOAP*DT
      SO2=TRAC(:,:,JSO2)
      H2O2=TRAC(:,:,JHPO)
C
C-----------------------------------------------------------------------
C     * UPDATE DRY PARTICLE DENSITY (INTERNALLY MIXED AEROSOL).
C
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * SEA SALT CONCENTRATIONS IN FIRST MODEL LAYER.
C
      CALL SSGEN (PEDNDT,PEDMDT,PIDFDT,PIDNDT,PIDMDT,PEMAS,
     1            PENUM,PIMAS,PINUM,PEDPHI0,PEPHIS0,PIDPHI0,
     2            PIPHIS0,PIFRC,PIDDN,ZSPDSS,FLNDDU,FOCNDU,MASKSS,
     3            SICNDU,DT,SICN_CRT,ILGA,LEVA)
C
C     * DIAGNOSE TOTAL EMISSIONS FOR SEA SALT. FOR EXTERNALLY MIXED AEROSOL.
C
      VSSE=0.
      IF ( ISEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
        DO L=1,LEVA
          VSSE(:)=VSSE(:)+VITRM(:,L)*PEDMDT(:,L,IEXSS(IS))
        ENDDO
        ENDDO
      ENDIF
C
C     * THE SAME AS ABOVE FOR INTERNALLY MIXED AEROSOL.
C
      IF ( ISINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          ISX=IINSS(IS)
          DO L=1,LEVA
            VSSE(:)=VSSE(:)+VITRM(:,L)*(PIFRC(:,L,ISX,KINTSS)
     1            *PIDMDT(:,L,ISX)+PIMAS(:,L,ISX)
     2            *PIDFDT(:,L,ISX,KINTSS)+PIDMDT(:,L,ISX)
     3            *PIDFDT(:,L,ISX,KINTSS)*DT)
          ENDDO
        ENDDO
      ENDIF
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=MAX(PENUM+DT*PEDNDT,0.)
        PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
C
C-----------------------------------------------------------------------
C     * PRIMARY EMISSIONS OF AEROSOL.
C
      CALL PRIAEM (PEDNDT,PEDMDT,PIDFDT,PIDNDT,PIDMDT,PIMAS,PIFRC,
     1             DOCEM1S,DOCEM2S,DOCEM3S,DOCEM4S,
     2             DBCEM1S,DBCEM2S,DBCEM3S,DBCEM4S,
     3             DSUEM1S,DSUEM2S,DSUEM3S,DSUEM4S,DT,ILGA,LEVA)
C
C     * DIAGNOSE EMISSIONS FOR PRIMARY OC, BC, AND SULPHATE.
C
      CALL DIAGFLX(VOAE,VBCE,VASE,VMDE,VSST,
     1             PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2             VITRM,DT,ILGA,LEVA)
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=MAX(PENUM+DT*PEDNDT,0.)
        PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
C
C     * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
      IF ( KXTRA2 ) THEN
        CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                PINUM,PIMAS,PIFRC,
     3                CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
      ELSE
        CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1               PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2               PINUM,PIMAS,PIFRC,ILGA,LEVA)
      ENDIF
C
C-----------------------------------------------------------------------
C     * MINERAL DUST EMISSIONS.
C
      IF ( KEXTMD>0 .OR. KINTMD>0 ) THEN
        ALLOCATE (DESIZE(ILGA,ISDIAG))
        ALLOCATE (DEFLUX(ILGA,ISDIAG))
        ALLOCATE (DEFNUM(ILGA,ISDIAG))
C
        CALL DUSTEM (PEDNDT,PEDMDT,PIDFDT,PIDNDT,PIDMDT,PIMAS,
     1               PEDPHI0,PEPHIS0,PIDPHI0,PIPHIS0,
     2               PIFRC,DPA,DT,GRAV,ILGA,LEVA,
     3               FLNDDU,GTRDU,SMFRDU,FNDU,ZSPDDU,USTARD,
     4               SUZ0,SLAI,SPOT,ST02,ST03,ST04,ST06,
     5               ST13,ST14,ST15,ST16,ST17,
     6               ISVDUST,DEFA,DEFC,
     7               FALL,FA10,FA2,FA1,
     8               DUWD,DUST,DUTH,USMK,
     9               DIAGMAS,DIAGNUM,ISDUST,DESIZE,DEFLUX,DEFNUM,
     1               ISDIAG)
C
C       * WRITE TO DUST EMISSION SIZE DISTRIBUTION DIAGNOSTICS
C
        IF ( KXTRA2 ) THEN
C
C         * EMISSION SIZE DISTRIBUTION INFORMATION.
C
          DO ISF=1,ISDUST
            DMAC(:,ISF)=DIAGMAS(:,ISF)
            DMCO(:,ISF)=DIAGMAS(:,ISF+ISDUST)
            DNAC(:,ISF)=DIAGNUM(:,ISF)
            DNCO(:,ISF)=DIAGNUM(:,ISF+ISDUST)
          ENDDO
          DEFX=DEFLUX
          DEFN=DEFNUM
        ENDIF
        DEALLOCATE (DESIZE)
        DEALLOCATE (DEFLUX)
        DEALLOCATE (DEFNUM)
C
C       * DIAGNOSE TOTAL EMISSIONS FOR DUST. FOR EXTERNALLY MIXED AEROSOL.
C
        IF ( ISEXTMD > 0 ) THEN
          DO IS=1,ISEXTMD
          DO L=1,LEVA
            VMDE(:)=VMDE(:)+VITRM(:,L)*PEDMDT(:,L,IEXMD(IS))
          ENDDO
          ENDDO
        ENDIF
C
C       * THE SAME AS ABOVE FOR INTERNALLY MIXED AEROSOL.
C
        IF ( ISINTMD > 0 ) THEN
          DO IS=1,ISINTMD
            ISX=IINMD(IS)
            DO L=1,LEVA
              VMDE(:)=VMDE(:)+VITRM(:,L)*(PIFRC(:,L,ISX,KINTMD)
     1              *PIDMDT(:,L,ISX)+PIMAS(:,L,ISX)
     2              *PIDFDT(:,L,ISX,KINTMD)+PIDMDT(:,L,ISX)
     3              *PIDFDT(:,L,ISX,KINTMD)*DT)
            ENDDO
          ENDDO
        ENDIF
C
C       * UPDATE AEROSOL NUMBER AND MASS.
C
        IF ( ISAEXT > 0 ) THEN
          PENUM=MAX(PENUM+DT*PEDNDT,0.)
          PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PINUM=MAX(PINUM+DT*PIDNDT,0.)
          PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
          PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
        ENDIF
C
C       * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
        IF ( KXTRA2 ) THEN
          CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                  PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                  PINUM,PIMAS,PIFRC,
     3                  CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                  RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                 PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                 PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * CONVERT EXTERNALLY MIXED BLACK CARBON TO INTERNALLY MIXED
C     * AEROSOL TO MIMICK AGING OF HYDROPHOBIC BLACK CARBON.
C
      IF ( (KEXTBC>0 .AND. KINTBC>0) .OR. (KEXTOC>0 .AND. KINTOC>0)
     1                                                           ) THEN
        CALL AGEBC(PEDNDT,PEDMDT,PIDNDT,PIDMDT,PIDFDT,PEDDN,PEN0,
     1             PEPHI0,PEPSI,PIFRC,PIMAS,ATAUS,DT,ILGA,LEVA)
C
C       * UPDATE AEROSOL NUMBER AND MASS.
C
        IF ( ISAEXT > 0 ) THEN
          PENUM=MAX(PENUM+DT*PEDNDT,0.)
          PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PINUM=MAX(PINUM+DT*PIDNDT,0.)
          PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
          PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
        ENDIF
C
C       * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
        IF ( KXTRA2 ) THEN
          CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                  PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                  PINUM,PIMAS,PIFRC,
     3                  CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                  RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                 PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                 PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * WET PARTICLE SIZES.
C
      CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN,
     1              PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHA,
     2              ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * GAS-TO-PARTICLE TRANSFER FOR SULPHATE AEROSOL.
C
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
C
C       * SULPHURIC ACID MIXING RATIO AND PRODUCTION RATE.
C
        IF ( MOD(KNT,ICFRQ) == 0 .OR. .NOT.KAVGS ) THEN
C
C         * ENHANCED CLEAR-SKY RELATIVE HUMIDITY IN CLOUDY GRID CELLS.
C
          WHERE ( SZCLF > 0.2 )
            RHAM=1.
          ELSEWHERE
            RHAM=RHA
          ENDWHERE
C
C         * NUCLEATION AND CONDENSATION.
C
          CALL GTPCNV(DGDT,PEDNDT,PEDMDT,PIDNDT,PIDMDT,PIDFDT,
     1                PEDDN,PEMAS,PEN0,PENUM,PEPHI0,PEPSI,PEWETRC,
     2                PIFRC,PIDDN,PIMAS,PIN0,PINUM,PIPHI0,PIPSI,
     3                PIWETRC,TA,RHA,RHOA,H2SO4,XNH3,SGPR,SZCLF,PBLTS,
     4                DT,ILGA,LEVA,DERSN,DERSM,DIRSN,DIRSMN,DIRSMS,
     5                DENNCL,DECNCL,DINNCL,DICNCL,DECND,DICND,IERRSD)
          DNCLDT=DECNCL+DICNCL
        ENDIF
        IF ( KAVGS ) THEN
          SCF=1.
          CALL AVGTNDG(SCF,DGDT,SGPR,QGVBIO,QGCBIO,QGMBIO,H2SO4,DT,
     1                 KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          CALL AVGTND(SCF,PIDNDT,PIDMDT,PIDFDT,QNVBIO,QSVBIO,QNCBIO,
     1                QSCBIO,QNMBIO,QSMBIO,PINUM,PIMAS,PIFRC,DT,
     2                KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          DGDT=DGDT*SCF+SGPR*(1.-SCF)
          IF ( ISAEXT > 0 ) THEN
            PEDMDT=0.
            PEDNDT=0.
          ENDIF
          CALL AVGTNDD(DNCLDT,QDVBIO,QDCBIO,QDMBIO,
     1                 KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          DNCLDT=DNCLDT*SCF
        ENDIF
C
C       * DIAGNOSE GAS-TO-PARTICLE TRANSFER FOR OC, BC, AND SULPHATE.
C
        CALL DIAGFLX(VOAG,VBCG,VASG,VMDG,VSSG,
     1               PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2               VITRM,DT,ILGA,LEVA)
        IF ( KXTRA1 ) THEN
          SSUN=DNCLDT*RHOA
          VASN=0.
          DO L=1,LEVA
            VASN(:)=VASN(:)+VITRM(:,L)*DNCLDT(:,L)
          ENDDO
        ENDIF
        IF ( .NOT.KAVGS ) THEN
C
C         * UPDATE NUMBER AND MASS RESIDUALS.
C
          RESN=DERSN+DIRSN
          RESM=DERSM+DIRSMS+DIRSMN
          IF ( KXTRA1 ) THEN
C
C           * DIAGNOSE AEROSOL SOURCES AND SINKS.
C
            SNCN=(DENNCL+DINNCL)*RHOA
            SCND=(DECND+DICND)*RHOA
            SGSP=SGPR*RHOA
            VNCN=0.
            VCND=0.
            VGSP=0.
            DO L=1,LEVA
              VNCN(:)=VNCN(:)+VITRM(:,L)*(DENNCL(:,L)+DINNCL(:,L))
              VCND(:)=VCND(:)+VITRM(:,L)*(DECND (:,L)+DICND (:,L))
              VGSP(:)=VGSP(:)+VITRM(:,L)*SGPR(:,L)
            ENDDO
          ENDIF
          IF ( KXTRA2 ) THEN
C
C           * DIAGNOSE NUMBER AND MASS CORRECTION TERMS.
C
            RSN3=RESN*RHOA
            RSM3=RESM*RHOA
            VRN3=0.
            VRM3=0.
            DO L=1,LEVA
              VRN3(:)=VRN3(:)+VITRM(:,L)*RESN(:,L)
              VRM3(:)=VRM3(:)+VITRM(:,L)*RESM(:,L)
            ENDDO
          ENDIF
        ENDIF
C
C       * UPDATE AEROSOL NUMBER AND MASS.
C
        IF ( ISAEXT > 0 ) THEN
          PENUM=MAX(PENUM+DT*PEDNDT,0.)
          PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PINUM=MAX(PINUM+DT*PIDNDT,0.)
          PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
          PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
        ENDIF
        H2SO4=H2SO4+DT*DGDT
C
C       * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
        IF ( KXTRA2 ) THEN
          CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                  PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                  PINUM,PIMAS,PIFRC,
     3                  CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                  RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                 PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                 PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * GAS-TO-PARTICLE TRANSFER FOR SECONDARY ORGANIC AEROSOL (SOA).
C
      IF ( KEXTOC>0 .OR. KINTOC>0 ) THEN
        SGPR=0.
        IF ( MOD(KNT,ICFRQ) == 0 .OR. .NOT.KAVGO ) THEN
          CALL GTSOA (DGDT,PEDNDT,PEDMDT,PIDNDT,PIDMDT,PIDFDT,
     1                PEDDN,PEMAS,PEN0,PENUM,PEPHI0,PEPSI,PEWETRC,
     2                PIFRC,PIDDN,PIMAS,PIN0,PINUM,PIPHI0,PIPSI,
     3                PIWETRC,TA,RHOA,SOAP,SGPR,DT,ILGA,LEVA,
     4                DERSN,DERSM,DIRSN,DIRSMN,DIRSMS,DECND,DICND,
     5                IERR)
        ENDIF
        IF ( KAVGO ) THEN
          SCF=1.
          CALL AVGTNDG(SCF,DGDT,SGPR,OGVBIO,OGCBIO,OGMBIO,OGAS,DT,
     1                 KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          CALL AVGTND(SCF,PIDNDT,PIDMDT,PIDFDT,ONVBIO,OSVBIO,ONCBIO,
     1                OSCBIO,ONMBIO,OSMBIO,PINUM,PIMAS,PIFRC,DT,
     2                KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          DGDT=DGDT*SCF+SGPR*(1.-SCF)
          IF ( ISAEXT > 0 ) THEN
            PEDMDT=0.
            PEDNDT=0.
          ENDIF
        ENDIF
C
C       * DIAGNOSE GAS-TO-PARTICLE TRANSFER FOR OC, BC, AND SULPHATE.
C
        CALL DIAGFLX(VOAT,VBCT,VAST,VMDT,VSST,
     1               PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2               VITRM,DT,ILGA,LEVA)
        VOAG=VOAG+VOAT
        VBCG=VBCG+VBCT
        VASG=VASG+VAST
        VMDG=VMDG+VMDT
        VSSG=VSSG+VSST
C
C       * UPDATE AEROSOL NUMBER AND MASS.
C
        IF ( ISAEXT > 0 ) THEN
          PENUM=MAX(PENUM+DT*PEDNDT,0.)
          PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PINUM=MAX(PINUM+DT*PIDNDT,0.)
          PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
          PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
        ENDIF
        SOAP=SOAP+DT*DGDT
C
C       * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
        IF ( KXTRA2 ) THEN
          CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                  PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                  PINUM,PIMAS,PIFRC,
     3                  CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                  RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                 PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                 PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * COAGULATION.
C
      IF ( ISAINT > 0 ) THEN
        IF ( MOD(KNT,ICFRQ) == 0 .OR. .NOT.KAVG ) THEN
          CALL COAG(PIDNDT,PIDMDT,PIDFDT,PINUM,PIMAS,PIFRC,PIN0,
     1              PIPHI0,PIPSI,PIDDN,PIWETRC,TA,PHA,DT,ILGA,LEVA)
        ENDIF
        IF ( KAVG ) THEN
          SCF=1.
          CALL AVGTND(SCF,PIDNDT,PIDMDT,PIDFDT,PNVBIO,PSVBIO,PNCBIO,
     1                PSCBIO,PNMBIO,PSMBIO,PINUM,PIMAS,PIFRC,DT,
     2                KNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
          IF ( ISAEXT > 0 ) THEN
            PEDMDT=0.
            PEDNDT=0.
          ENDIF
        ENDIF
C
C       * UPDATE AEROSOL NUMBER AND MASS.
C
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
C
C       * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
        IF ( KXTRA2 ) THEN
          CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                  PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                  PINUM,PIMAS,PIFRC,
     3                  CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                  RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                 PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                 PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * AEROSOL MICROPHYSICAL PARAMETERS FOR CCN CALCULATIONS.
C
      CALL SCMICP(CIDDNC,CIDDNSL,CIDDNIS,CINUIO,CIKAPPA,CIEPSM,
     1            CIMOLW,CIWETRB,CEWETRB,PIFRC,PEWETRC,PIWETRC,
     2            ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * DIAGNOSE CCN AND CDN CONCENTRATIONS.
C
      SVB=YNA
      OEDNIO=YNA
      OERCIO=YNA
      OIDNIO=YNA
      OIRCIO=YNA
      IF ( MOD(KNT,ICFRQ) == 0 ) THEN
C
C       * DROPLET GROWTH CALCULATIONS TO OBTAIN SUPERSATURATION.
C
        CALL CCNACT(SVB,SV,CECDNC,CICDNC,QTNA,HMNA,TA,
     1              ZHA,ZFA,PHA,PFA,RHOA,WCTA,PEN0,PEPHI0,PEPSI,
     2              PEPHIS0,PEDPHI0,PIN0,PIPHI0,PIPSI,PIPHIS0,
     3              PIDPHI0,CEWETRB,CEDDNSL,CEDDNIS,CENUIO,CEKAPPA,
     4              CEMOLW,CEPHIS0,CEDPHI0,CIWETRB,CIDDNSL,CIDDNIS,
     5              CINUIO,CIKAPPA,CIMOLW,CIEPSM,CIPHIS0,CIDPHI0,
     6              ZFSA,PFSA,SZCLF,SZMLWC,ZCTHR,ILGA,LEVA)
C
C       * CLOUD CONDENSATION NUCLEI CONCENTRATIONS AND CRITICAL DROPLET
C       * RADIUS AT ACTUAL MAX. SUPERSATURATION IN THE CLOUD LAYERS.
C
        CALL CCNC(CECDNC,CERCI,CICDNC,CIRCI,CEWETRB,CEDDNSL,
     1            CEDDNIS,CENUIO,CEMOLW,CEKAPPA,CIWETRB,CIDDNSL,
     2            CIDDNIS,CINUIO,CIMOLW,CIKAPPA,CIEPSM,PEN0,
     3            PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     4            PIPSI,PIPHIS0,PIDPHI0,SZCLF,SZMLWC,SVB,TA,ZCTHR,
     5            ILGA,LEVA)
C
C       * SAVE INSTANTANEOUS RESULTS FOR CCN CONCENTRATION
C       * AND CRITICAL RADIUS.
C
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            OEDNIO(:,:,KX)=CECDNC(:,:,KX)
            OERCIO(:,:,KX)=CERCI (:,:,KX)
          ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          OIDNIO=CICDNC
          OIRCIO=CIRCI
        ENDIF
      ENDIF
C
C     * LOOP OVER ALL FIELDS INVOLVED IN CALCULATION OF RUNNING
C     * MEAN RESULTS.
C
      NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
      DO IND=1,NRMFLDL
C
C       * ACCUMULATE INSTANTANEOUS RESULT AND ADVANCE COUNTER.
C
        WHERE ( ABS(SVB(:,:)-YNA) > YTINY )
          SVMBIO(:,:,IND)=SVMBIO(:,:,IND)+MAX(SVB(:,:),SVMIN)
          SVCBIO(:,:,IND)=SVCBIO(:,:,IND)+1
        ENDWHERE
        WHERE ( ABS(OEDNIO(:,:,:)-YNA) > YTINY )
          DEMBIO(:,:,:,IND)=DEMBIO(:,:,:,IND)+OEDNIO(:,:,:)
          DECBIO(:,:,:,IND)=DECBIO(:,:,:,IND)+1
        ENDWHERE
        WHERE ( ABS(OIDNIO(:,:)-YNA) > YTINY )
          DIMBIO(:,:,IND)=DIMBIO(:,:,IND)+OIDNIO(:,:)
          DICBIO(:,:,IND)=DICBIO(:,:,IND)+1
        ENDWHERE
        WHERE ( ABS(OERCIO(:,:,:)-YNA) > YTINY )
          REMBIO(:,:,:,IND)=REMBIO(:,:,:,IND)+OERCIO(:,:,:)
          RECBIO(:,:,:,IND)=RECBIO(:,:,:,IND)+1
        ENDWHERE
        WHERE ( ABS(OIRCIO(:,:)-YNA) > YTINY )
          RIMBIO(:,:,IND)=RIMBIO(:,:,IND)+OIRCIO(:,:)
          RICBIO(:,:,IND)=RICBIO(:,:,IND)+1
        ENDWHERE
C
        IOFF=(KNT+IAVGPRD-1)-(IND-1)*IUPDATP
        IF ( IOFF >= 1 .AND. MOD(IOFF,IAVGPRD)==0 ) THEN
C
C         * RUNNING MEAN SUPERSATURATION.
C
          WHERE ( SVCBIO(:,:,IND) > 0 )
            SVVBIO(:,:)=SVMBIO(:,:,IND)/REAL(SVCBIO(:,:,IND))
          ELSEWHERE
            SVVBIO(:,:)=YNA
          ENDWHERE
C
C         * RUNNING MEAN CLOUD DROPLET NUMBER CONCENTRATION.
C
          WHERE ( DECBIO(:,:,:,IND) > 0 )
            DEVBIO(:,:,:)=DEMBIO(:,:,:,IND)/REAL(DECBIO(:,:,:,IND))
          ELSEWHERE
            DEVBIO(:,:,:)=YNA
          ENDWHERE
          WHERE ( DICBIO(:,:,IND) > 0 )
            DIVBIO(:,:)=DIMBIO(:,:,IND)/REAL(DICBIO(:,:,IND))
          ELSEWHERE
            DIVBIO(:,:)=YNA
          ENDWHERE
C
C         * RUNNING MEAN CRITICAL RADIUS.
C
          WHERE ( RECBIO(:,:,:,IND) > 0 )
            REVBIO(:,:,:)=REMBIO(:,:,:,IND)/REAL(RECBIO(:,:,:,IND))
          ELSEWHERE
            REVBIO(:,:,:)=YNA
          ENDWHERE
          WHERE ( RICBIO(:,:,IND) > 0 )
            RIVBIO(:,:)=RIMBIO(:,:,IND)/REAL(RICBIO(:,:,IND))
          ELSEWHERE
            RIVBIO(:,:)=YNA
          ENDWHERE
C
C         * FILL HOLES IN MEAN PROFILES, IF NO VALID RESULTS.
C
          CALL FILLH(SVVBIO,ZHA,YNA,ILGA,LEVA)
          DO KX=1,KEXT
            TMPM=DEVBIO(:,:,KX)
            CALL FILLH(TMPM,ZHA,YNA,ILGA,LEVA)
            DEVBIO(:,:,KX)=TMPM
            TMPM=REVBIO(:,:,KX)
            CALL FILLH(TMPM,ZHA,YNA,ILGA,LEVA)
            REVBIO(:,:,KX)=TMPM
          ENDDO
          CALL FILLH(DIVBIO,ZHA,YNA,ILGA,LEVA)
          CALL FILLH(RIVBIO,ZHA,YNA,ILGA,LEVA)
C
C         * RESET ACCUMULATED RESULT AND COUNTER.
C
          SVMBIO(:,:,  IND)=0.
          SVCBIO(:,:,  IND)=0
          DEMBIO(:,:,:,IND)=0.
          DECBIO(:,:,:,IND)=0
          DIMBIO(:,:,  IND)=0.
          DICBIO(:,:,  IND)=0
          REMBIO(:,:,:,IND)=0.
          RECBIO(:,:,:,IND)=0
          RIMBIO(:,:,  IND)=0.
          RICBIO(:,:,  IND)=0
        ENDIF
      ENDDO
C
C     * SAVE AVERAGED SUPERSATURATION, CLOUD DROPLET NUMBER,
C     * AND CRITICAL DROPLET RADIUS.
C
      WHERE ( ABS(SVVBIO-YNA) > YTINY )
        PSVVIO=SVVBIO
      ENDWHERE
      IF ( KEXT > 0 ) THEN
        WHERE ( ABS(DEVBIO-YNA) > YTINY )
          PDEVIO=DEVBIO
        ENDWHERE
        WHERE ( ABS(REVBIO-YNA) > YTINY )
          PREVIO=REVBIO
        ENDWHERE
      ENDIF
      IF ( KINT > 0 ) THEN
        WHERE ( ABS(DIVBIO-YNA) > YTINY )
          PDIVIO=DIVBIO
        ENDWHERE
        WHERE ( ABS(RIVBIO-YNA) > YTINY )
          PRIVIO=RIVBIO
        ENDWHERE
      ENDIF
C
C     * FINAL SUPERSATURATION, CLOUD DROPLET NUMBER AND CRITICAL DROPLET
C     * RADIUS. IF NO CURRENT AVERAGED VALUES ARE AVAILABLE OWING TO A
C     * LACK OF CLOUDY POINTS, USE SAVED VALUES FROM PREVIOUS
C     * CALCULATIONS (PERSISTENCE). IF NONE OF THESE ARE VALID, USE
C     * CONSTANTS.
C
      WHERE ( ABS(SVVBIO-YNA) > YTINY )
        SVF=SVVBIO
      ELSEWHERE ( ABS(PSVVIO-YNA) > YTINY )
        SVF=PSVVIO
      ELSEWHERE
        SVF=SVREF
      ENDWHERE
      IF ( KEXT > 0 ) THEN
        WHERE ( ABS(DEVBIO-YNA) > YTINY )
          PECDNC=DEVBIO
        ELSEWHERE ( ABS(PDEVIO-YNA) > YTINY )
          PECDNC=PDEVIO
        ELSEWHERE
          PECDNC=DNREF
        ENDWHERE
        WHERE ( ABS(REVBIO-YNA) > YTINY )
          PERCI=REVBIO
        ELSEWHERE ( ABS(PREVIO-YNA) > YTINY )
          PERCI=PREVIO
        ELSEWHERE
          PERCI=RCREF
        ENDWHERE
      ENDIF
      IF ( KINT > 0 ) THEN
        WHERE ( ABS(DIVBIO-YNA) > YTINY )
          PICDNC=DIVBIO
        ELSEWHERE ( ABS(PDIVIO-YNA) > YTINY )
          PICDNC=PDIVIO
        ELSEWHERE
          PICDNC=DNREF
        ENDWHERE
        WHERE ( ABS(RIVBIO-YNA) > YTINY )
          PIRCI=RIVBIO
        ELSEWHERE ( ABS(PRIVIO-YNA) > YTINY )
          PIRCI=PRIVIO
        ELSEWHERE
          PIRCI=RCREF
        ENDWHERE
      ENDIF
C
C     * MEAN CLOUD DROPLET NUMBER.
C
      CDNC=0.
      IF ( KEXT > 0 ) THEN
        DO KX=1,KEXT
          CDNC=CDNC+PECDNC(:,:,KX)*RHOA
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        CDNC=CDNC+PICDNC*RHOA
      ENDIF
C
C     * DIAGNOSTIC RESULTS.
C
      IF ( KXTRA1 ) THEN
C
C       * CLOUD INDICATOR FLAG.
C
        WHERE ( (1.-SZCLF) < ZCTHR .AND. SZMLWC > YSMALL )
          KCLDF=.TRUE.
        ELSEWHERE
          KCLDF=.FALSE.
        ENDWHERE
C
C       * DIAGNOSE SUPERSATURATION.
C
        WHERE ( KCLDF )
          SUPS=SVF
        ELSEWHERE
          SUPS=0.
        ENDWHERE
C
C       * DIAGNOSE CRITICAL RADIUS AND CLOUD DROPLET NUMBER.
C
        VCCN=0.
        CCN=0.
        RCRI=0.
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            WHERE ( KCLDF )
              CCN=CCN+PECDNC(:,:,KX)*RHOA*1.E-06
            ENDWHERE
            DO L=1,LEVA
            DO IL=1,ILGA
              IF ( KCLDF(IL,L) ) THEN
                VCCN(IL)=VCCN(IL)+VITRM(IL,L)*PECDNC(IL,L,KX)*1.E-06
              ENDIF
            ENDDO
            ENDDO
           ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          RMAX=PIDRYR(ISAINT)%VR
          WHERE ( KCLDF .AND. PIRCI < RMAX )
            RCRI=RCRI+PIRCI*1.E+06
          ENDWHERE
          WHERE ( KCLDF )
            CCN=CCN+PICDNC*RHOA*1.E-06
          ENDWHERE
          DO L=1,LEVA
          DO IL=1,ILGA
            IF ( KCLDF(IL,L) ) THEN
              VCCN(IL)=VCCN(IL)+VITRM(IL,L)*PICDNC(IL,L)*1.E-06
            ENDIF
          ENDDO
          ENDDO
        ENDIF
C
C       * CALCULATE CCN CONCENTRATIONS FOR 0.2% SUPERSATURATION.
C
        SV=SVREF
        CALL CCNPAR(CERC,CESC,CIRC,CISC,TA,CEDDNSL,CEDDNIS,
     1              CENUIO,CEKAPPA,CEMOLW,CIDDNSL,CIDDNIS,CINUIO,
     2              CIKAPPA,CIMOLW,CIEPSM,SV,ILGA,LEVA,
     3              IEXKAP,IINKAP)
        CALL CNCDNCA(CECDNC,CERCIT,CICDNC,CIRCIT,CEWETRB,CERC,CESC,
     1               CIWETRB,CIRC,CISC,PEN0,PEPHI0,PEPSI,PEPHIS0,
     2               PEDPHI0,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,SV,
     3               ILGA,LEVA)
C
C       * SAVE RESULTS.
C
        CC02=0.
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            CC02=CC02+CECDNC(:,:,KX)*RHOA*1.E-06
          ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          CC02=CC02+CICDNC*RHOA*1.E-06
        ENDIF
C
C       * CALCULATE CCN CONCENTRATIONS FOR 0.4% SUPERSATURATION.
C
        SV=0.004
        CALL CCNPAR(CERC,CESC,CIRC,CISC,TA,CEDDNSL,CEDDNIS,
     1              CENUIO,CEKAPPA,CEMOLW,CIDDNSL,CIDDNIS,CINUIO,
     2              CIKAPPA,CIMOLW,CIEPSM,SV,ILGA,LEVA,
     3              IEXKAP,IINKAP)
        CALL CNCDNCA(CECDNC,CERCIT,CICDNC,CIRCIT,CEWETRB,CERC,CESC,
     1               CIWETRB,CIRC,CISC,PEN0,PEPHI0,PEPSI,PEPHIS0,
     2               PEDPHI0,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,SV,
     3               ILGA,LEVA)
C
C       * SAVE RESULTS.
C
        CC04=0.
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            CC04=CC04+CECDNC(:,:,KX)*RHOA*1.E-06
          ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          CC04=CC04+CICDNC*RHOA*1.E-06
        ENDIF
C
C       * CALCULATE CCN CONCENTRATIONS FOR 0.8% SUPERSATURATION.
C
        SV=0.008
        CALL CCNPAR(CERC,CESC,CIRC,CISC,TA,CEDDNSL,CEDDNIS,
     1              CENUIO,CEKAPPA,CEMOLW,CIDDNSL,CIDDNIS,CINUIO,
     2              CIKAPPA,CIMOLW,CIEPSM,SV,ILGA,LEVA,
     3              IEXKAP,IINKAP)
        CALL CNCDNCA(CECDNC,CERCIT,CICDNC,CIRCIT,CEWETRB,CERC,CESC,
     1               CIWETRB,CIRC,CISC,PEN0,PEPHI0,PEPSI,PEPHIS0,
     2               PEDPHI0,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,SV,
     3               ILGA,LEVA)
C
C       * SAVE RESULTS.
C
        CC08=0.
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            CC08=CC08+CECDNC(:,:,KX)*RHOA*1.E-06
          ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          CC08=CC08+CICDNC*RHOA*1.E-06
        ENDIF
C
C       * CALCULATE CCN CONCENTRATIONS FOR 1.6% SUPERSATURATION.
C
        SV=0.016
        CALL CCNPAR(CERC,CESC,CIRC,CISC,TA,CEDDNSL,CEDDNIS,
     1              CENUIO,CEKAPPA,CEMOLW,CIDDNSL,CIDDNIS,CINUIO,
     2              CIKAPPA,CIMOLW,CIEPSM,SV,ILGA,LEVA,
     3              IEXKAP,IINKAP)
        CALL CNCDNCA(CECDNC,CERCIT,CICDNC,CIRCIT,CEWETRB,CERC,CESC,
     1               CIWETRB,CIRC,CISC,PEN0,PEPHI0,PEPSI,PEPHIS0,
     2               PEDPHI0,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,SV,
     3               ILGA,LEVA)
C
C       * SAVE RESULTS.
C
        CC16=0.
        IF ( KEXT > 0 ) THEN
          DO KX=1,KEXT
            CC16=CC16+CECDNC(:,:,KX)*RHOA*1.E-06
          ENDDO
        ENDIF
        IF ( KINT > 0 ) THEN
          CC16=CC16+CICDNC*RHOA*1.E-06
        ENDIF
C
C       * CLOUD DROPLET NUMBER BASED ON SEMI-EMPIRICAL RELATIONSHIP
C       * (OLD METHOD).
C
        CALL CDNCEM(EMCDNC,PEMAS,PEPSI,PIMAS,PIPSI,PIFRC,
     1              RHOA,ILGA,LEVA)
        VCNE=0.
        WHERE ( KCLDF )
          CCNE=EMCDNC*RHOA*1.E-06
        ELSEWHERE
          CCNE=0.
        ENDWHERE
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( KCLDF(IL,L) ) THEN
            VCNE(IL)=VCNE(IL)+VITRM(IL,L)*EMCDNC(IL,L)*1.E-06
          ENDIF
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * IN-CLOUD OXIDATION AND WET REMOVAL FOR AEROSOL.
C
      CALL SCLDSP(PEDNDT,PEDMDT,PIDNDT,PIDMDT,PIDFDT,DSIVDT,
     1            DHPDT,DERSN,DERSM,DIRSMN,DIRSN,DIRSMS,DSICP,
     2            DWR1N,DWR2N,DWR3N,DWR1M,DWR2M,DWR3M,DWS1N,
     3            DWS2N,DWS3N,DWS1M,DWS2M,DWS3M,PEHENR,PIHENR,
     4            PEMAS,PENUM,PEPHIS0,PEDPHI0,PEPSI,PEDDN,PENFRC,
     5            PEMFRC,PEWETRC,PERCI,PIMAS,PINUM,PIFRC,PIPHIS0,
     6            PIDPHI0,PIPSI,PINFRC,PIMFRC,PIWETRC,O3FRT,
     7            PIRCI,SO2FRC,HPFRC,BCIC,TA,RHOA,DPA,SPMREP,
     8            SZMLWC,SPFSNOW,SPFRAIN,SZCLF,SCLRFR,SCLRFS,SPFEVAP,
     9            SPFSUBL,SO2,H2O2,XO3,XNA,XAM,CO2,DT,
     1            ZCTHR,ILGA,LEVA,IERRSD)
C
C     * DIAGNOSE SULPHUR IN-CLOUD PRODUCTION AND WET REMOVAL TERMS.
C
      VASI=0.
      VAS1=0.
      VAS2=0.
      VAS3=0.
      DO L=1,LEVA
        VASI=VASI+VITRM(:,L)*DSICP(:,L)
        VAS1=VAS1+VITRM(:,L)*(DWS1M(:,L)+DWR1M(:,L))
        VAS2=VAS2+VITRM(:,L)*(DWS2M(:,L)+DWR2M(:,L))
        VAS3=VAS3+VITRM(:,L)*(DWS3M(:,L)+DWR3M(:,L))
      ENDDO
C
C     * DIAGNOSE WET DEPOSITION FROM NET CLOUD TENDENCIES.
C
      CALL DIAGFLX(VOAW,VBCW,VASW,VMDW,VSSW,
     1             PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2             VITRM,DT,ILGA,LEVA)
      VASW=VASW-VASI
      IF ( KXTRA1 ) THEN
C
C       * SCAVENGING EFFICIENCY FOR SULPHUR.
C
        HENR=0.
        IF ( ISAEXT > 0 ) THEN
          HENR=PEHENR
        ENDIF
        IF ( ISAINT > 0 ) THEN
          HENR=PIHENR
        ENDIF
C
C       * FRACTION OF O3 OXIDATION.
C
        O3FRC=O3FRT
      ENDIF
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=MAX(PENUM+DT*PEDNDT,0.)
        PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
      SO2=SO2+DT*DSIVDT
      H2O2=H2O2+DT*DHPDT
C
C     * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
      IF ( KXTRA2 ) THEN
        CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                PINUM,PIMAS,PIFRC,
     3                CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
      ELSE
        CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1               PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2               PINUM,PIMAS,PIFRC,ILGA,LEVA)
      ENDIF
C
C-----------------------------------------------------------------------
C     * GRAVITATIONAL SETTLING.
C
      CALL GRVSTL(PEDNDT,PEDMDT,PIDFDT,PIDNDT,PIDMDT,PENUM,PEMAS,
     1            PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PEDDN,
     2            PEWETRC,PIFRC,PINUM,PIMAS,PIN0,PIPHI0,
     3            PIPSI,PIPHIS0,PIDPHI0,PIDDN,PIWETRC,
     4            TA,PHA,DPA,RHOA,GRAV,DT,ILGA,LEVA)
C
C     * DIAGNOSE AEROSOL REMOVAL BY GRAVITATIONAL SETTLING.
C
      CALL DIAGFLX(VOAD,VBCD,VASD,VMDD,VSSD,
     1             PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2             VITRM,DT,ILGA,LEVA)
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=MAX(PENUM+DT*PEDNDT,0.)
        PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
C
C     * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
      IF ( KXTRA2 ) THEN
        CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                PINUM,PIMAS,PIFRC,
     3                CORN,CORM,RSN1,RSM1,VRN1,VRM1,
     4                RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
      ELSE
        CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1               PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2               PINUM,PIMAS,PIFRC,ILGA,LEVA)
      ENDIF
C
C-----------------------------------------------------------------------
C     * DRY DEPOSITION.
C
      IF ( ISAINT > 0 ) THEN
        CALL DRYDEP(ILGA,LEVA,ZSPDDD,FCANA,CDMLA,CDMNLA,FLNDDU,ICANA,
     1              FCSA,FGSA,FCA,FGA,TA,PHA,DPA,DT,RHOA,GRAV,
     2              PINUM,PIMAS,PIDDN,PISTICK,PIWETRC,PIDRYRC,
     3              PIPHI0,PIPHIS0,PIDPHI0,PIPSI,ISAINT,
     4              PIDNDT,PIDMDT,PIFLXN,PIFLXM,PIVDRN,PIVDRM)
        PIDFDT=0.
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        CALL DRYDEP(ILGA,LEVA,ZSPDDD,FCANA,CDMLA,CDMNLA,FLNDDU,ICANA,
     1              FCSA,FGSA,FCA,FGA,TA,PHA,DPA,DT,RHOA,GRAV,
     2              PENUM,PEMAS,PEDDN,PESTICK,PEWETRC,PEDRYRC,
     3              PEPHI0,PEPHIS0,PEDPHI0,PEPSI,ISAEXT,
     4              PEDNDT,PEDMDT,PEFLXN,PEFLXM,PEVDRN,PEVDRM)
      ENDIF
C
C     * DIAGNOSE DRY DEPOSITION OF AEROSOL (TOGETHER WITH GRAVITATIONAL
C     * SETTLING).
C
      CALL DIAGFLX(VOAT,VBCT,VAST,VMDT,VSST,
     1             PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2             VITRM,DT,ILGA,LEVA)
      VOAD=VOAD+VOAT
      VBCD=VBCD+VBCT
      VASD=VASD+VAST
      VMDD=VMDD+VMDT
      VSSD=VSSD+VSST
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PENUM=MAX(PENUM+DT*PEDNDT,0.)
        PEMAS=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=MAX(PINUM+DT*PIDNDT,0.)
        PIMAS=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRC=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
C
C-----------------------------------------------------------------------
C     * COPY RESULTS INTO TRACER FIELDS.
C
      TRAC(:,:,JGS6)=H2SO4
      TRAC(:,:,JSO2)=SO2
      TRAC(:,:,JHPO)=H2O2
      TRAC(:,:,JGSP)=SOAP
      IF ( ISAEXT > 0 ) THEN
        TRAC(:,:,INSEX:INFEX)=PENUM
        TRAC(:,:,IMSEX:IMFEX)=PEMAS
      ENDIF
      IF ( ISAINT > 0 ) THEN
        TRAC(:,:,INSIN:INFIN)=PINUM
      ENDIF
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        TRAC(:,:,IMLIN)=PIMAS(:,:,IS)*PIFRC(:,:,IS,KX)
      ENDDO
      ENDDO
C
C     * COPY RESULTS FOR CLOUDY-SKY/CLEAR-SKY FRACTION FOR AEROSOL
C     * CONCENTRATIONS INTO CORRESPONDING MODEL FIELD.
C
      IF ( ISAEXT > 0 ) THEN
        TRRAT(:,:,INSEX:INFEX)=PENFRC
        TRRAT(:,:,IMSEX:IMFEX)=PEMFRC
      ENDIF
      IF ( ISAINT > 0 ) THEN
        TRRAT(:,:,INSIN:INFIN)=PINFRC
      ENDIF
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        DO L=1,LEVA
        DO IL=1,ILGA
          TRRAT(IL,L,IMLIN)=PIMFRC(IL,L,IS,KX)
        ENDDO
        ENDDO
      ENDDO
      ENDDO
      IF ( ISAEXT > 0 .AND. ISAINT > 0 ) THEN
        TRRAT(:,:,JSO2)=SO2FRC
        TRRAT(:,:,JHPO)=HPFRC
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATION OF PLA ARRAYS.
C
      IF ( KXTRA1 ) THEN
        DEALLOCATE(KCLDF )
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEPHIS0)
        DEALLOCATE(PEDPHI0)
        DEALLOCATE(PEDDN  )
        DEALLOCATE(PESTICK)
        DEALLOCATE(PEN0   )
        DEALLOCATE(PEPHI0 )
        DEALLOCATE(PEPSI  )
        DEALLOCATE(PEWETRC)
        DEALLOCATE(PENUM  )
        DEALLOCATE(PEMAS  )
        DEALLOCATE(PEDNDT )
        DEALLOCATE(PEDMDT )
        DEALLOCATE(PENFRC )
        DEALLOCATE(PEMFRC )
        DEALLOCATE(PEFLXN )
        DEALLOCATE(PEFLXM )
        DEALLOCATE(PEVDRN )
        DEALLOCATE(PEVDRM )
      ENDIF
      IF ( ISAEXTB > 0 ) THEN
        DEALLOCATE(PEWETRB)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIPHIS0)
        DEALLOCATE(PIDPHI0)
        DEALLOCATE(PIDDN  )
        DEALLOCATE(PISTICK)
        DEALLOCATE(PIN0   )
        DEALLOCATE(PIPHI0 )
        DEALLOCATE(PIPSI  )
        DEALLOCATE(PIWETRC)
        DEALLOCATE(PINUM  )
        DEALLOCATE(PIMAS  )
        DEALLOCATE(PIDNDT )
        DEALLOCATE(PIDMDT )
        DEALLOCATE(PINFRC )
        DEALLOCATE(PIFRC  )
        DEALLOCATE(PIDFDT )
        DEALLOCATE(PIMFRC )
        DEALLOCATE(PIFLXN )
        DEALLOCATE(PIFLXM )
        DEALLOCATE(PIVDRN )
        DEALLOCATE(PIVDRM )
      ENDIF
      IF ( ISAINTB > 0 ) THEN
        DEALLOCATE(PIWETRB)
      ENDIF
C
C     * CCN-RELATED.
C
      DEALLOCATE(EMCDNC)
      IF ( KEXT > 0 ) THEN
        DEALLOCATE(PECDNC)
        DEALLOCATE(PERCI )
        DEALLOCATE(CECDNC)
        DEALLOCATE(CERCI )
        IF ( KXTRA1 ) THEN
          DEALLOCATE(CERCIT)
        ENDIF
        DEALLOCATE(SECDNC)
        DEALLOCATE(SERCI )
      ENDIF
      IF ( KINT > 0 ) THEN
        DEALLOCATE(PICDNC)
        DEALLOCATE(PIRCI )
        DEALLOCATE(CICDNC)
        DEALLOCATE(CIRCI )
        IF ( KXTRA1 ) THEN
          DEALLOCATE(CIRCIT)
        ENDIF
        DEALLOCATE(SICDNC)
        DEALLOCATE(SIRCI )
      ENDIF
      IF ( ISEXT > 0 ) THEN
        DEALLOCATE(CEPHIS0)
        DEALLOCATE(CEDPHI0)
      ENDIF
      IF ( ISEXTB > 0 ) THEN
        DEALLOCATE(CEWETRB)
        DEALLOCATE(CEDDNC )
        DEALLOCATE(CEDDNSL)
        DEALLOCATE(CEDDNIS)
        DEALLOCATE(CENUIO )
        DEALLOCATE(CEKAPPA)
        DEALLOCATE(CEMOLW )
        DEALLOCATE(CEEPSM )
        DEALLOCATE(CERC   )
        DEALLOCATE(CESC   )
      ENDIF
      IF ( ISINT > 0 ) THEN
        DEALLOCATE(CIPHIS0)
        DEALLOCATE(CIDPHI0)
      ENDIF
      IF ( ISINTB > 0 ) THEN
        DEALLOCATE(CIWETRB)
        DEALLOCATE(CIDDNC )
        DEALLOCATE(CIDDNSL)
        DEALLOCATE(CIDDNIS)
        DEALLOCATE(CINUIO )
        DEALLOCATE(CIKAPPA)
        DEALLOCATE(CIMOLW )
        DEALLOCATE(CIEPSM )
        DEALLOCATE(CIRC   )
        DEALLOCATE(CISC   )
      ENDIF
C
      END SUBROUTINE PAM
