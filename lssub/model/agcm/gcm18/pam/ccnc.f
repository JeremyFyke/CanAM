      SUBROUTINE CCNC(CECDNC,CERCI,CICDNC,CIRCI,CEWETRB,CEDDNSL,
     1                CEDDNIS,CENUIO,CEMOLW,CEKAPPA,CIWETRB,CIDDNSL,
     2                CIDDNIS,CINUIO,CIMOLW,CIKAPPA,CIEPSM,PEN0,
     3                PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     4                PIPSI,PIPHIS0,PIDPHI0,ZCLF,CLWC,SV,TA,ZCTHR,
     5                ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     CLOUD CONDENSATION NUMBER NUCLEI CONCENTRATION FOR GIVEN
C     MAXIMUM SUPERSATURATION IN CLOUD LAYER.
C
C     HISTORY:
C     --------
C     * JUN 10/2014 - K.VONSALZEN   CODE CLEAN-UP: EXTERNAL CLOUD
C     *                             THRESHOLD, REPLACE CALCULATIONS OF
C     *                             CLOUD DROPLET NUMBER AND CRITICAL
C     *                             SIZE BY INSTANTANEOUS VALUES
C     * FEB 27/2014 - K.VONSALZEN   MORE EFFICIENT GATHERING
C                                   OF CLOUD LAYERS
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SCPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,KEXT) :: CECDNC,CERCI
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA)      :: CICDNC,CIRCI
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: SV
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) ::    ZCLF,CLWC,TA
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                                             PEN0,PEPHI0,PEPSI,
     2                                             PEPHIS0,PEDPHI0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PIN0,PIPHI0,PIPSI,
     2                                             PIPHIS0,PIDPHI0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) ::
     1                                             CEWETRB,CEDDNSL,
     2                                             CEDDNIS,CENUIO,
     3                                             CEMOLW,CEKAPPA
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) ::
     1                                             CIWETRB,CIDDNSL,
     2                                             CIDDNIS,CINUIO,
     3                                             CIMOLW,CIKAPPA,
     4                                             CIEPSM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TEN0,TEPHI0,TEPSI,
     1                                             TEPHIS0,TEDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TERCI,TECDNC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TIN0,TIPHI0,TIPSI,
     1                                             TIPHIS0,TIDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:) ::         TIRCI,TICDNC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TEWETRB,TEDDNSL,
     1                                             TEDDNIS,TENUIO,
     2                                             TEMOLW,TEKAPPA,
     3                                             TERC,TESC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TIWETRB,TIDDNSL,
     1                                             TIDDNIS,TINUIO,
     2                                             TIMOLW,TIKAPPA,
     3                                             TIRC,TISC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::       TIEPSM
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SVT,TAT
      INTEGER, ALLOCATABLE, DIMENSION(:) :: ILGAT,LB,LT,L0
C
C     * PARAMETERS.
C
      INTEGER, PARAMETER :: LEVAT=1
      INTEGER, PARAMETER :: LOFFS=1
      LOGICAL :: KCLD
C
C-----------------------------------------------------------------------
C     * INITIALIZATIONS.
C
      IF ( KEXT > 0 ) THEN
        CECDNC=YNA
        DO KX=1,KEXT
          CERCI(:,:,KX)=YNA
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        CICDNC=YNA
        CIRCI=YNA
      ENDIF
C
C-----------------------------------------------------------------------
C     * FIND BOTTOM AND TOP INDEX FOR CLOUD LAYERS.
C
      ILGATT=0
      KCLD=.FALSE.
      DO IL=1,ILGA
C
C       * DETERMINE TOTAL NUMBER OF CLOUD LAYERS.
C
        IF ( (1.-ZCLF(IL,LEVA)) < ZCTHR .AND. CLWC(IL,LEVA) > YSMALL
     1                                                           ) THEN
          KCLD=.TRUE.
          ILGATT=ILGATT+1
        ENDIF
        DO L=LEVA,2,-1
          IF ( .NOT.KCLD .AND. ( (1.-ZCLF(IL,L-1)) < ZCTHR
     1                              .AND. CLWC(IL,L-1) > YSMALL) ) THEN
            KCLD=.TRUE.
            ILGATT=ILGATT+1
          ENDIF
          IF ( KCLD .AND. ((1.-ZCLF(IL,L-1)) >= ZCTHR
     1                              .OR. CLWC(IL,L-1) <= YSMALL) ) THEN
            KCLD=.FALSE.
          ENDIF
        ENDDO
        IF ( KCLD .AND. ( (1.-ZCLF(IL,1)) < ZCTHR
     1                                .AND. CLWC(IL,1) > YSMALL) ) THEN
          KCLD=.FALSE.
        ENDIF
      ENDDO
C
C     * ALLOCATE ARRAYS TO SAVE CLOUD LAYER LOCATION AND LEVEL INDICES.
C
      IF ( ILGATT > 0 ) THEN
        ALLOCATE(ILGAT(ILGATT))
        ALLOCATE(LB(ILGATT))
        ALLOCATE(LT(ILGATT))
        ALLOCATE(L0(ILGATT))
C
        ILGT=0
        KCLD=.FALSE.
        DO IL=1,ILGA
C
C         * DETECT BOTTOM AND TOP OF EACH CLOUD LAYER.
C
          IF ( (1.-ZCLF(IL,LEVA)) < ZCTHR .AND. CLWC(IL,LEVA) > YSMALL
     1                                                           ) THEN
            KCLD=.TRUE.
            ILGT=ILGT+1
            LB(ILGT)=LEVA
            L0(ILGT)=LEVA
            ILGAT(ILGT)=IL
          ENDIF
          DO L=LEVA,2,-1
            IF ( .NOT.KCLD .AND. ( (1.-ZCLF(IL,L-1)) < ZCTHR
     1                              .AND. CLWC(IL,L-1) > YSMALL) ) THEN
              KCLD=.TRUE.
              ILGT=ILGT+1
              LB(ILGT)=L-1
              L0(ILGT)=MIN(LB(ILGT)+LOFFS,LEVA)
              ILGAT(ILGT)=IL
            ENDIF
            IF ( KCLD .AND. ( (1.-ZCLF(IL,L-1)) >= ZCTHR
     1                              .OR. CLWC(IL,L-1) <= YSMALL) ) THEN
              KCLD=.FALSE.
              LT(ILGT)=L
            ENDIF
          ENDDO
          IF ( KCLD .AND. ( (1.-ZCLF(IL,1)) < ZCTHR
     1                                .AND. CLWC(IL,1) > YSMALL) ) THEN
            KCLD=.FALSE.
            LT(ILGT)=1
          ENDIF
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * ALLOCATION OF ARRAYS.
C
      IF ( ILGATT > 0 ) THEN
        ALLOCATE(SVT(ILGATT,LEVAT))
        ALLOCATE(TAT(ILGATT,LEVAT))
        IF ( ISEXTB > 0 ) THEN
          ALLOCATE(TEDDNSL(ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TEDDNIS(ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TENUIO (ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TEKAPPA(ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TEMOLW (ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TEWETRB(ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TERC   (ILGATT,LEVAT,ISEXTB))
          ALLOCATE(TESC   (ILGATT,LEVAT,ISEXTB))
        ENDIF
        IF ( ISAEXT > 0 ) THEN
          ALLOCATE(TEN0   (ILGATT,LEVAT,ISAEXT))
          ALLOCATE(TEPHI0 (ILGATT,LEVAT,ISAEXT))
          ALLOCATE(TEPSI  (ILGATT,LEVAT,ISAEXT))
          ALLOCATE(TEPHIS0(ILGATT,LEVAT,ISAEXT))
          ALLOCATE(TEDPHI0(ILGATT,LEVAT,ISAEXT))
        ENDIF
        IF ( KEXT > 0 ) THEN
          ALLOCATE(TECDNC (ILGATT,LEVAT,KEXT))
          ALLOCATE(TERCI  (ILGATT,LEVAT,KEXT))
        ENDIF
        IF ( ISINTB > 0 ) THEN
          ALLOCATE(TIDDNSL(ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIDDNIS(ILGATT,LEVAT,ISINTB))
          ALLOCATE(TINUIO (ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIKAPPA(ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIMOLW (ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIWETRB(ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIRC   (ILGATT,LEVAT,ISINTB))
          ALLOCATE(TISC   (ILGATT,LEVAT,ISINTB))
          ALLOCATE(TIEPSM (ILGATT,LEVAT,ISINTB))
        ENDIF
        IF ( ISAINT > 0 ) THEN
          ALLOCATE(TIN0   (ILGATT,LEVAT,ISAINT))
          ALLOCATE(TIPHI0 (ILGATT,LEVAT,ISAINT))
          ALLOCATE(TIPSI  (ILGATT,LEVAT,ISAINT))
          ALLOCATE(TIPHIS0(ILGATT,LEVAT,ISAINT))
          ALLOCATE(TIDPHI0(ILGATT,LEVAT,ISAINT))
        ENDIF
        IF ( KINT > 0 ) THEN
          ALLOCATE(TICDNC (ILGATT,LEVAT))
          ALLOCATE(TIRCI  (ILGATT,LEVAT))
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * INITIALIZATION OF AIR AND AEROSOL PROPERTIES FOR SUBCLOUD LAYER.
C
      DO IL=1,ILGATT
        ILO=ILGAT(IL)
        SVT(IL,1)=SV(ILO,LB(IL))
        TAT(IL,1)=TA(ILO,LB(IL))
        IF ( ISEXTB > 0 ) THEN
          TEDDNSL (IL,1,:)=CEDDNSL(ILO,L0(IL),:)
          TEDDNIS (IL,1,:)=CEDDNIS(ILO,L0(IL),:)
          TENUIO  (IL,1,:)=CENUIO (ILO,L0(IL),:)
          TEKAPPA (IL,1,:)=CEKAPPA(ILO,L0(IL),:)
          TEMOLW  (IL,1,:)=CEMOLW (ILO,L0(IL),:)
          TEWETRB (IL,1,:)=CEWETRB(ILO,L0(IL),:)
        ENDIF
        IF ( ISAEXT > 0 ) THEN
          TEN0   (IL,1,:)=PEN0   (ILO,L0(IL),:)
          TEPHI0 (IL,1,:)=PEPHI0 (ILO,L0(IL),:)
          TEPSI  (IL,1,:)=PEPSI  (ILO,L0(IL),:)
          TEPHIS0(IL,1,:)=PEPHIS0(ILO,L0(IL),:)
          TEDPHI0(IL,1,:)=PEDPHI0(ILO,L0(IL),:)
        ENDIF
        IF ( ISINTB > 0 ) THEN
          TIDDNSL (IL,1,:)=CIDDNSL(ILO,L0(IL),:)
          TIDDNIS (IL,1,:)=CIDDNIS(ILO,L0(IL),:)
          TINUIO  (IL,1,:)=CINUIO (ILO,L0(IL),:)
          TIKAPPA (IL,1,:)=CIKAPPA(ILO,L0(IL),:)
          TIMOLW  (IL,1,:)=CIMOLW (ILO,L0(IL),:)
          TIWETRB (IL,1,:)=CIWETRB(ILO,L0(IL),:)
          TIEPSM  (IL,1,:)=CIEPSM (ILO,L0(IL),:)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          TIN0   (IL,1,:)=PIN0   (ILO,L0(IL),:)
          TIPHI0 (IL,1,:)=PIPHI0 (ILO,L0(IL),:)
          TIPSI  (IL,1,:)=PIPSI  (ILO,L0(IL),:)
          TIPHIS0(IL,1,:)=PIPHIS0(ILO,L0(IL),:)
          TIDPHI0(IL,1,:)=PIDPHI0(ILO,L0(IL),:)
        ENDIF
      ENDDO
C
C     * DIAGNOSE CCN MASS MIXING RATIO AND CRITICAL RADIUS.
C
      IF ( ILGATT > 0 ) THEN
        CALL CCNPAR(TERC,TESC,TIRC,TISC,TAT,TEDDNSL,TEDDNIS,
     1              TENUIO,TEKAPPA,TEMOLW,TIDDNSL,TIDDNIS,TINUIO,
     2              TIKAPPA,TIMOLW,TIEPSM,SVT,ILGATT,LEVAT,
     3              IEXKAP,IINKAP)
        CALL CNCDNCA(TECDNC,TERCI,TICDNC,TIRCI,TEWETRB,TERC,TESC,
     1               TIWETRB,TIRC,TISC,TEN0,TEPHI0,TEPSI,TEPHIS0,
     2               TEDPHI0,TIN0,TIPHI0,TIPSI,TIPHIS0,TIDPHI0,SVT,
     3               ILGATT,LEVAT)
      ENDIF
C
C     * APPLY RESULTS TO ENTIRE CLOUD LAYER.
C
      IF ( KEXT > 0 ) THEN
        DO KX=1,KEXT
        DO IL=1,ILGATT
          ILO=ILGAT(IL)
          CECDNC(ILO,LT(IL):LB(IL),KX)=TECDNC(IL,1,KX)
          CERCI (ILO,LT(IL):LB(IL),KX)=TERCI (IL,1,KX)
        ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO IL=1,ILGATT
          ILO=ILGAT(IL)
          CICDNC(ILO,LT(IL):LB(IL))=TICDNC(IL,1)
          CIRCI (ILO,LT(IL):LB(IL))=TIRCI (IL,1)
        ENDDO
      ENDIF
      DO IL=1,ILGATT
        ILO=ILGAT(IL)
        SV(ILO,LT(IL):LB(IL))=SVT(IL,1)
      ENDDO
C
C     * DEALLOCATION OF ARRAYS.
C
      IF ( ILGATT > 0 ) THEN
        DEALLOCATE(ILGAT)
        DEALLOCATE(LB)
        DEALLOCATE(LT)
        DEALLOCATE(L0)
        DEALLOCATE(SVT)
        DEALLOCATE(TAT)
        IF ( ISEXTB > 0 ) THEN
          DEALLOCATE(TEDDNSL)
          DEALLOCATE(TEDDNIS)
          DEALLOCATE(TENUIO )
          DEALLOCATE(TEKAPPA)
          DEALLOCATE(TEMOLW )
          DEALLOCATE(TEWETRB)
          DEALLOCATE(TERC   )
          DEALLOCATE(TESC   )
        ENDIF
        IF ( ISAEXT > 0 ) THEN
          DEALLOCATE(TEN0   )
          DEALLOCATE(TEPHI0 )
          DEALLOCATE(TEPSI  )
          DEALLOCATE(TEPHIS0)
          DEALLOCATE(TEDPHI0)
        ENDIF
        IF ( KEXT > 0 ) THEN
          DEALLOCATE(TECDNC )
          DEALLOCATE(TERCI  )
        ENDIF
        IF ( ISINTB > 0 ) THEN
          DEALLOCATE(TIDDNSL)
          DEALLOCATE(TIDDNIS)
          DEALLOCATE(TINUIO )
          DEALLOCATE(TIKAPPA)
          DEALLOCATE(TIMOLW )
          DEALLOCATE(TIWETRB)
          DEALLOCATE(TIRC   )
          DEALLOCATE(TISC   )
          DEALLOCATE(TIEPSM )
        ENDIF
        IF ( ISAINT > 0 ) THEN
          DEALLOCATE(TIN0   )
          DEALLOCATE(TIPHI0 )
          DEALLOCATE(TIPSI  )
          DEALLOCATE(TIPHIS0)
          DEALLOCATE(TIDPHI0)
        ENDIF
        IF ( KINT > 0 ) THEN
          DEALLOCATE(TICDNC )
          DEALLOCATE(TIRCI  )
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * LIMIT RANGE FOR CRITICAL RADIUS RESULTS.
C
      IF ( KEXT > 0 ) THEN
        DO KX=1,KEXT
          ISMIN=PEISMNK(KX)
          ISMAX=PEISMXK(KX)
          RMIN=PEDRYR(ISMIN)%VL
          RMAX=PEDRYR(ISMAX)%VR
          WHERE ( ABS(CERCI(:,:,KX)-YNA) > YTINY )
            CERCI(:,:,KX)=MIN(MAX(CERCI(:,:,KX),RMIN),RMAX)
          ENDWHERE
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        RMIN=PIDRYR(1     )%VL
        RMAX=PIDRYR(ISAINT)%VR
        WHERE ( ABS(CIRCI-YNA) > YTINY )
          CIRCI=MIN(MAX(CIRCI,RMIN),RMAX)
        ENDWHERE
      ENDIF
C
      END SUBROUTINE CCNC
