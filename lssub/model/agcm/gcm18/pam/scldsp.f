      SUBROUTINE SCLDSP(PEDNDT,PEDMDT,PIDNDT,PIDMDT,PIDFDT,DSIVDT,
     1                  DHPDT,DERSN,DERSM,DIRSMN,DIRSN,DIRSMS,DSICP,
     2                  DWR1N,DWR2N,DWR3N,DWR1M,DWR2M,DWR3M,DWS1N,
     3                  DWS2N,DWS3N,DWS1M,DWS2M,DWS3M,PEHENR,PIHENR,
     4                  PEMAS,PENUM,PEPHIS0,PEDPHI0,PEPSI,PEDDN,PENFRC,
     5                  PEMFRC,PEWETRC,CERCI,PIMAS,PINUM,PIFRC,PIPHIS0,
     6                  PIDPHI0,PIPSI,PINFRC,PIMFRC,PIWETRC,O3FRC,
     7                  CIRCI,XSIVFRC,HPFRC,BCIC,TA,RHOA,DPA,PMREP,
     8                  ZMLWC,PFSNOW,PFRAIN,ZCLF,CLRFR,CLRFS,PFEVAP,
     9                  PFSUBL,XSIV,XHP,XO3,XNA,XAM,CO2_PPM,DT,
     1                  ZCTHR,ILGA,LEVA,IERR)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     CLOUD PROCESSES: WET REMOVAL AND SULPHATE IN-CLOUD PRODUCTION.
C
C     HISTORY:
C     --------
C     * JUN 10/2014 - K.VONSALZEN   SUBGRID TRACER PERTURBATION CONCENTRATION
C     * FEB 27/2012 - K.VONSALZEN   BUG FIX CLEAR/CLOUDY AND DIAGNOSTICS
C     * MAY 26/2010 - K.VONSALZEN   CHANGE CALL TO NM2PAR
C     * JAN 12/2009 - K.VONSALZEN   ACCOUNT FOR CONCENTRATION RATIOS
C     *                             CLOUDY-SKY/CLEAR-SKY
C     * JUN 12/2008 - K.VONSALZEN   INCLUDE CRITICAL PARTICLE SIZE
C     * OCT  2/2007 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, PARAMETER :: ALPHA = .5
      REAL, PARAMETER :: ASRSO4 = 1.
      REAL, PARAMETER :: ASRPHOB= 0.
      REAL, PARAMETER :: DRCRIT0= 0.05E-06
      INTEGER, PARAMETER :: ISX=1
      INTEGER, PARAMETER :: NEQP=13
      LOGICAL, PARAMETER :: KSCCN=.FALSE.
C      LOGICAL, PARAMETER :: KSCCN=.TRUE.
      LOGICAL, PARAMETER :: KIMP=.FALSE.
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: BCIC
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DSIVDT,DHPDT
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DERSN,DERSM
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DIRSMN,DIRSN,DIRSMS
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DSICP,DWR1N,DWR2N,
     1                                           DWR3N,DWR1M,DWR2M,
     2                                           DWR3M,DWS1N,DWS2N,
     3                                           DWS3N,DWS1M,DWS2M,
     4                                           DWS3M
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: PIHENR,PEHENR,O3FRC
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDNDT,PEDMDT
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIDNDT,PIDMDT
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIDFDT
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                     PENUM,PEMAS,PEDDN,PEPHIS0,PEDPHI0,PEPSI,
     2                     PEWETRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                     PINUM,PIMAS,PIPHIS0,PIDPHI0,PIPSI,
     2                     PIWETRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: TA,RHOA,DPA,PMREP,
     1                     ZMLWC,PFSNOW,PFRAIN,ZCLF,CLRFR,CLRFS,
     2                     PFEVAP,PFSUBL,XSIV,XHP,XO3,XNA,XAM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,KEXT) :: CERCI
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: CIRCI
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: XSIVFRC,HPFRC
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENFRC,PEMFRC
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINFRC
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIMFRC
      REAL, DIMENSION(ILGA,LEVA) :: PCESMAS,PCISMAS,ATERM,ATERMS,SDSM,
     1                      DXSIV,DXSVI,DXHP,ZHENRY,XSVI,XSS,XCSIV,
     2                      XASIV,XCHP,XAHP,TMPSCL
      REAL, DIMENSION(ILGA,LEVA,KEXT) :: PCERCI,PCEPCI
      REAL, DIMENSION(ILGA,LEVA) :: PCIRCI,PCIPCI
      REAL, DIMENSION(ILGA,LEVA,ISX) :: PXDMDT,DAXMAS,DCXMAS,DXWR1M,
     1                      DXWR2M,DXWR3M,DXWS1M,DXWS2M,DXWS3M,PAXMAS,
     2                      PCXMAS,PXHENM,PXMCEF
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PCEDNDT,PCEDMDT
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PCIDNDT,PCIDMDT
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PCIDFDT,PIMSCL
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::
     1                      PCENUM,PCEMAS,PCEN0,PCEPHI0,PCEPSI,PCEDDN,
     2                      PAENUM,PAEMAS,PAEN0,PAEPHI0,PAEPSI,PAEDDN,
     3                      PEHENN,PEHENM,DAENUM,DCENUM,DAEMAS,DCEMAS,
     4                      PENCEF,PEMCEF,PENSCL,PEMSCL
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::
     1                      PCINUM,PCIMAS,PCIN0,PCIPHI0,PCIPSI,PCIDDN,
     2                      PAINUM,PAIMAS,PAIN0,PAIPHI0,PAIPSI,PAIDDN,
     3                      PIHENN,PIHENM,DAINUM,DCINUM,DAIMAS,DCIMAS,
     4                      PINCEF,PIMCEF,PINSCL
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::
     1                      PSIMAS,PSHENM,PASMAS,PCSMAS,PSDMDT,DASMAS,
     2                      DCSMAS,PSMCEF
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PCIFRC,PAIFRC,PSIFRC,
     1                                         PAITMP,PCITMP,PITMPC,
     2                                         PIMASI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: TEM,TIM,TEMS,TIMS,TEMSS,
     1                                       TIMSS,PIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::
     1                      DEWR1N,DEWR2N,DEWR3N,DEWR1M,DEWR2M,DEWR3M,
     2                      DEWS1N,DEWS2N,DEWS3N,DEWS1M,DEWS2M,DEWS3M
      REAL, ALLOCATABLE, DIMENSION(:,:,:) ::
     1                      DIWR1N,DIWR2N,DIWR3N,DIWR1M,DIWR2M,DIWR3M,
     2                      DIWS1N,DIWS2N,DIWS3N,DIWS1M,DIWS2M,DIWS3M
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: PEICRIT,PEICRO
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: PIICRIT
      INTEGER*4 :: LENG
C-----------------------------------------------------------------------
C     * ALLOCATION.
C
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PCENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DCENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DCEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEDNDT (ILGA,LEVA,ISAEXT))
        ALLOCATE(PCEDMDT (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DAENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DAEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PAEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEHENN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEHENM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PENCEF  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMCEF  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PENSCL  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMSCL  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEICRIT (ILGA,LEVA,KEXT))
        ALLOCATE(PEICRO  (ILGA,LEVA,KEXT))
        ALLOCATE(DEWR1N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWR2N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWR3N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS1N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS2N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS3N  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWR1M  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWR2M  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWR3M  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS1M  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS2M  (ILGA,LEVA,ISAEXT))
        ALLOCATE(DEWS3M  (ILGA,LEVA,ISAEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PCINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(DCINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(DCIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIDNDT (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIDMDT (ILGA,LEVA,ISAINT))
        ALLOCATE(PCIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PCIDFDT (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PAITMP  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PCITMP  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PITMPC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIMASI  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PAINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(DAINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(DAIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PAIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIMAST  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIHENN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIHENM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PSIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PSHENM  (ILGA,LEVA,ISX))
        ALLOCATE(PASMAS  (ILGA,LEVA,ISX))
        ALLOCATE(PCSMAS  (ILGA,LEVA,ISX))
        ALLOCATE(PSDMDT  (ILGA,LEVA,ISX))
        ALLOCATE(DASMAS  (ILGA,LEVA,ISX))
        ALLOCATE(DCSMAS  (ILGA,LEVA,ISX))
        ALLOCATE(PSMCEF  (ILGA,LEVA,ISX))
        ALLOCATE(PSIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PINCEF  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMCEF  (ILGA,LEVA,ISAINT))
        ALLOCATE(PINSCL  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMSCL  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIICRIT (ILGA,LEVA))
        ALLOCATE(DIWR1N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWR2N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWR3N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWS1N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWS2N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWS3N  (ILGA,LEVA,ISAINT))
        ALLOCATE(DIWR1M  (ILGA,LEVA,ISX))
        ALLOCATE(DIWR2M  (ILGA,LEVA,ISX))
        ALLOCATE(DIWR3M  (ILGA,LEVA,ISX))
        ALLOCATE(DIWS1M  (ILGA,LEVA,ISX))
        ALLOCATE(DIWS2M  (ILGA,LEVA,ISX))
        ALLOCATE(DIWS3M  (ILGA,LEVA,ISX))
      ENDIF
      IF ( KEXTSO4 > 0 ) THEN
        ALLOCATE(TEM  (ILGA,LEVA,ISEXTSO4))
        ALLOCATE(TEMS (ILGA,LEVA,ISEXTSO4))
      ENDIF
      IF ( KEXTSS > 0 ) THEN
        ALLOCATE(TEMSS(ILGA,LEVA,ISEXTSS))
      ENDIF
      IF ( KINTSO4 > 0 ) THEN
        ALLOCATE(TIM  (ILGA,LEVA,ISINTSO4))
        ALLOCATE(TIMS (ILGA,LEVA,ISINTSO4))
      ENDIF
      IF ( KINTSS > 0 ) THEN
        ALLOCATE(TIMSS(ILGA,LEVA,ISINTSS))
      ENDIF
C
C     INITIALIZATIONS.
C
      BCIC=0.
      DERSN =0.
      DERSM =0.
      DIRSMN=0.
      DIRSN =0.
      DIRSMS=0.
      DWR1N =0.
      DWR2N =0.
      DWR3N =0.
      DWR1M =0.
      DWR2M =0.
      DWR3M =0.
      DWS1N =0.
      DWS2N =0.
      DWS3N =0.
      DWS1M =0.
      DWS2M =0.
      DWS3M =0.
C
C-----------------------------------------------------------------------
C     * CRITICAL PARTICLE RADIUS (DRY) FOR CLOUD PROCESSING.
C
      IF ( KSCCN ) THEN
C
C       * USE SPECIFIED CRITICAL RADIUS.
C
        IF ( ISAEXT > 0 ) THEN
          PCERCI=DRCRIT0
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PCIRCI=DRCRIT0
        ENDIF
      ELSE
C
C       * SEARCH FOR CRITICAL RADIUS NEAR BASE OF CLOUD LAYER
C       * AND APPLY TO REST OF THE CLOUD.
C
        IF ( ISAEXT > 0 ) THEN
          PCERCI=CERCI

C          DO KX=1,KEXT
C            PCERCI(:,LEVA,KX)=CERCI(:,LEVA,KX)
C            DO L=LEVA-1,1,-1
C              WHERE ( ZCLF(:,L) > YSMALL )
C                PCERCI(:,L,KX)=PCERCI(:,L+1,KX)
C              ELSEWHERE
C                PCERCI(:,L,KX)=CERCI(:,L,KX)
C              ENDWHERE
C            ENDDO
C          ENDDO
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PCIRCI=CIRCI

C          PCIRCI(:,LEVA)=CIRCI(:,LEVA)
C          DO L=LEVA-1,1,-1
C            WHERE ( ZCLF(:,L) > YSMALL )
C              PCIRCI(:,L)=PCIRCI(:,L+1)
C            ELSEWHERE
C              PCIRCI(:,L)=CIRCI(:,L)
C            ENDWHERE
C          ENDDO
        ENDIF
      ENDIF
C
C     * CORRESPONDING PLA SIZE PARAMETER.
C
      LENG=ILGA*LEVA
      IF ( ISAEXT > 0 ) THEN
        DO KX=1,KEXT
          ATERM=PCERCI(:,:,KX)/R0
          IF ( KDBL ) THEN
            CALL VLOG(ATERMS,ATERM,LENG)
          ELSE
            CALL VSLOG(ATERMS,ATERM,LENG)
          ENDIF
          PCEPCI(:,:,KX)=ATERMS
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ATERM=PCIRCI/R0
        IF ( KDBL ) THEN
          CALL VLOG(PCIPCI,ATERM,LENG)
        ELSE
          CALL VSLOG(PCIPCI,ATERM,LENG)
        ENDIF
      ENDIF
C
C     * COPY GRID-CELL MEAN RESULTS INTO CLOUD (PC..) AND CLEAR-SKY (PA..)
C     * ARRAYS. CONCENTRATIONS DIFFERENCES BETWEEN CLOUDY AND CLEAR-SKY
C     * ARE GIVEN BY PENFRC AND PEMFRC FOR NUMBER RESP. MASS. FOR
C     * EXTERNALLY MIXED AEROSOL AND PINFRC AND PIMFRC FOR NUMBER RESP.
C     * MASS. FOR INTERNALLY MIXED AEROSOL (FROM PREVIOUS TIME STEP).
C     * THESE DIFFERENCES ARE ADDED TO THE GRID-CELL MEAN VALUE TO OBTAIN
C     * VALUES FOR CLEAR- AND CLOUDY-SKY.
C
      IF ( ISAEXT > 0 ) THEN
C
C       * FIRST, LIMIT CLEAR/CLOUD CONCENTRATION DIFFERENCES TO ENSURE
C       * POSITIVE CONCENTRATIONS IN THE ENTIRE GRID CELL.
C
        PENSCL=1.
        PEMSCL=1.
        DO IS=1,ISAEXT
          WHERE ( ABS(PEPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              WHERE ( PENFRC(:,:,IS) < -YSMALL )
                PENSCL(:,:,IS)=-PENUM(:,:,IS)*(1.-ZCLF(:,:))
     1                                                  /PENFRC(:,:,IS)
              ELSEWHERE ( PENFRC(:,:,IS) > YSMALL )
                PENSCL(:,:,IS)=PENUM(:,:,IS)*ZCLF(:,:)/PENFRC(:,:,IS)
              ELSEWHERE
                PENSCL(:,:,IS)=0.
              ENDWHERE
              WHERE ( PEMFRC(:,:,IS) < -YSMALL )
                PEMSCL(:,:,IS)=-PEMAS(:,:,IS)*(1.-ZCLF(:,:))
     1                                                  /PEMFRC(:,:,IS)
              ELSEWHERE ( PEMFRC(:,:,IS) > YSMALL )
                PEMSCL(:,:,IS)=PEMAS(:,:,IS)*ZCLF(:,:)/PEMFRC(:,:,IS)
              ELSEWHERE
                PEMSCL(:,:,IS)=0.
              ENDWHERE
            ENDWHERE
          ENDWHERE
        ENDDO
        PENSCL=MAX(MIN(PENSCL,1.),0.)
        PEMSCL=MAX(MIN(PEMSCL,1.),0.)
        PENSCL=MIN(PENSCL,PEMSCL)
        PEMSCL=PENSCL
        PENFRC=PENSCL*PENFRC
        PEMFRC=PEMSCL*PEMFRC
C
C       * NUMBER AND MASS FOR EXTERNALLY MIXED AEROSOL.
C
        PAENUM=0.
        PAEMAS=0.
        PCENUM=0.
        PCEMAS=0.
        DO IS=1,ISAEXT
          WHERE ( ABS(PEPSI(:,:,IS)-YNA) > YTINY )
            PAENUM(:,:,IS) = PENUM(:,:,IS)
            PAEMAS(:,:,IS) = PEMAS(:,:,IS)
            PCENUM(:,:,IS) = PENUM(:,:,IS)
            PCEMAS(:,:,IS) = PEMAS(:,:,IS)
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PAENUM(:,:,IS) = PAENUM(:,:,IS)
     1                                   +PENFRC(:,:,IS)/(1.-ZCLF(:,:))
              PAEMAS(:,:,IS) = PAEMAS(:,:,IS)
     1                                   +PEMFRC(:,:,IS)/(1.-ZCLF(:,:))
              PCENUM(:,:,IS) = PCENUM(:,:,IS)
     1                                   -PENFRC(:,:,IS)/ZCLF(:,:)
              PCEMAS(:,:,IS) = PCEMAS(:,:,IS)
     1                                   -PEMFRC(:,:,IS)/ZCLF(:,:)
            ENDWHERE
          ENDWHERE
        ENDDO
C
C       * DENSITY.
C
        PAEDDN=PEDDN
        PCEDDN=PEDDN
C
C       * TENDENCIES AND OTHER FIELDS.
C
        PEDNDT =0.
        PEDMDT =0.
        PCEDMDT=0.
        PCEDNDT=0.
        DAENUM =0.
        DCENUM =0.
        DAEMAS =0.
        DCEMAS =0.
      ENDIF
      IF ( ISAINT > 0 ) THEN
C
C       * FIRST, LIMIT CLEAR/CLOUD CONCENTRATION DIFFERENCES TO ENSURE
C       * POSITIVE CONCENTRATIONS IN THE ENTIRE GRID CELL.
C
        PINSCL=1.
        PIMSCL=1.
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              WHERE ( PINFRC(:,:,IS) < -YSMALL )
                PINSCL(:,:,IS)=-PINUM(:,:,IS)*(1.-ZCLF(:,:))
     1                                                  /PINFRC(:,:,IS)
              ELSEWHERE ( PINFRC(:,:,IS) > YSMALL )
                PINSCL(:,:,IS)=PINUM(:,:,IS)*ZCLF(:,:)/PINFRC(:,:,IS)
              ELSEWHERE
                PINSCL(:,:,IS)=0.
              ENDWHERE
            ENDWHERE
          ENDWHERE
        ENDDO
        DO KX=1,KINT
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              WHERE ( PIMFRC(:,:,IS,KX) < -YSMALL )
                PIMSCL(:,:,IS,KX)=-PIFRC(:,:,IS,KX)*PIMAS(:,:,IS)
     1                                *(1.-ZCLF(:,:))/PIMFRC(:,:,IS,KX)
              ELSEWHERE ( PIMFRC(:,:,IS,KX) > YSMALL )
                PIMSCL(:,:,IS,KX)=PIFRC(:,:,IS,KX)*PIMAS(:,:,IS)
     1                                     *ZCLF(:,:)/PIMFRC(:,:,IS,KX)
              ELSEWHERE
                PIMSCL(:,:,IS,KX)=0.
              ENDWHERE
            ENDWHERE
          ENDWHERE
        ENDDO
        ENDDO
        PINSCL=MAX(MIN(PINSCL,1.),0.)
        PIMSCL=MAX(MIN(PIMSCL,1.),0.)
        DO KX=1,KINT
          PINSCL=MIN(PINSCL,PIMSCL(:,:,:,KX))
          PIMSCL(:,:,:,KX)=PINSCL(:,:,:)
        ENDDO
        PINFRC=PINSCL*PINFRC
        PIMFRC=PIMSCL*PIMFRC
C
C       * NUMBER, MASS, AND MASS FRACTIONS FOR INTERNALLY MIXED AEROSOL
C       * FOR CLEAR-SKY.
C
        PAINUM=0.
        PAIMAS=0.
        PITMPC=0.
        PIMASI=0.
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            PAINUM(:,:,IS) = PINUM(:,:,IS)
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PAINUM(:,:,IS) = PAINUM(:,:,IS)
     1                                   +PINFRC(:,:,IS)/(1.-ZCLF(:,:))
            ENDWHERE
          ENDWHERE
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
              PITMPC(:,:,IS,KX)=PIFRC(:,:,IS,KX)*PIMAS(:,:,IS)
              PIMASI(:,:,IS,KX)=PITMPC(:,:,IS,KX)
              WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
                PITMPC(:,:,IS,KX) = PITMPC(:,:,IS,KX)
     1                                 +PIMFRC(:,:,IS,KX)/(1.-ZCLF(:,:))
              ENDWHERE
              PAIMAS(:,:,IS)=PAIMAS(:,:,IS)+PITMPC(:,:,IS,KX)
            ENDWHERE
          ENDDO
        ENDDO
        DO IT=1,KINT
          WHERE ( PAIMAS > MAX(PITMPC(:,:,:,IT)/YLARGE,YTINY) )
            PAIFRC(:,:,:,IT)=MAX(MIN(PITMPC(:,:,:,IT)/PAIMAS,1.),0.)
          ELSEWHERE
            PAIFRC(:,:,:,IT)=1./REAL(KINT)
          ENDWHERE
          PAITMP(:,:,:,IT)=PITMPC(:,:,:,IT)
        ENDDO
C
C       * NUMBER, MASS, AND MASS FRACTIONS FOR INTERNALLY MIXED AEROSOL
C       * FOR CLOUDY-SKY.
C
        PCINUM=0.
        PCIMAS=0.
        PITMPC=0.
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            PCINUM(:,:,IS) = PINUM(:,:,IS)
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PCINUM(:,:,IS) = PCINUM(:,:,IS)-PINFRC(:,:,IS)/ZCLF(:,:)
            ENDWHERE
          ENDWHERE
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
              PITMPC(:,:,IS,KX)=PIFRC(:,:,IS,KX)*PIMAS(:,:,IS)
              WHERE ( ZCLF(:,:) > YSMALL
     1                                  .AND. (1.-ZCLF(:,:)) > YSMALL )
                PITMPC(:,:,IS,KX) = PITMPC(:,:,IS,KX)
     1                                     -PIMFRC(:,:,IS,KX)/ZCLF(:,:)
              ENDWHERE
              PCIMAS(:,:,IS)=PCIMAS(:,:,IS)+PITMPC(:,:,IS,KX)
            ENDWHERE
          ENDDO
        ENDDO
        DO IT=1,KINT
          WHERE ( PCIMAS > MAX(PITMPC(:,:,:,IT)/YLARGE,YTINY) )
            PCIFRC(:,:,:,IT)=MAX(MIN(PITMPC(:,:,:,IT)/PCIMAS,1.),0.)
          ELSEWHERE
            PCIFRC(:,:,:,IT)=1./REAL(KINT)
          ENDWHERE
          PCITMP(:,:,:,IT)=PITMPC(:,:,:,IT)
        ENDDO
        PSIMAS=PCIMAS
        PSIFRC=PCIFRC
C
C       * TENDENCIES AND OTHER FIELDS.
C
        PIDNDT =0.
        PIDMDT =0.
        PIDFDT =0.
        PCIDNDT=0.
        PCIDMDT=0.
        PCIDFDT=0.
        DAINUM =0.
        DCINUM =0.
        DAIMAS =0.
        DCIMAS =0.
      ENDIF
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
        PXDMDT=0.
        DAXMAS=0.
        DCXMAS=0.
      ENDIF
C
C     * CLEAR-SKY AND CLOUDY-SKY CONCENTRATIONS FOR SULPHUR DIOXIDE.
C
      TMPSCL=1.
      WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
        WHERE ( XSIVFRC < -YSMALL )
          TMPSCL=-XSIV*(1.-ZCLF)/XSIVFRC
        ELSEWHERE ( XSIVFRC > YSMALL )
          TMPSCL=XSIV*ZCLF/XSIVFRC
        ELSEWHERE
          TMPSCL=0.
        ENDWHERE
      ENDWHERE
      TMPSCL=MAX(MIN(TMPSCL,1.),0.)
      XSIVFRC=TMPSCL*XSIVFRC
      XASIV=XSIV
      XCSIV=XSIV
      WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
        XASIV=XASIV+XSIVFRC/(1.-ZCLF)
        XCSIV=XCSIV-XSIVFRC/ZCLF
      ENDWHERE
C
C     * CLEAR-SKY AND CLOUDY-SKY CONCENTRATIONS FOR HYDROGEN PEROXIDE.
C
      TMPSCL=1.
      WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
        WHERE ( HPFRC < -YSMALL )
          TMPSCL=-XHP*(1.-ZCLF)/HPFRC
        ELSEWHERE ( HPFRC > YSMALL )
          TMPSCL=XHP*ZCLF/HPFRC
        ELSEWHERE
          TMPSCL=0.
        ENDWHERE
      ENDWHERE
      TMPSCL=MAX(MIN(TMPSCL,1.),0.)
      HPFRC=TMPSCL*HPFRC
      XAHP=XHP
      XCHP=XHP
      WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
        XAHP=XAHP+HPFRC/(1.-ZCLF)
        XCHP=XCHP-HPFRC/ZCLF
      ENDWHERE
C
C-----------------------------------------------------------------------
C     * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS FOR
C     * CLEAR-SKY AND CLOUDY-SKY.
C
      CALL NM2PAR (PAEN0,PAEPHI0,PAEPSI,PEPHIS0,PEDPHI0,PAIN0,PAIPHI0,
     1             PAIPSI,PIPHIS0,PIDPHI0,PAIDDN,PAENUM,PAEMAS,PAEDDN,
     2             PAINUM,PAIMAS,PAIFRC,ILGA,LEVA)
      CALL NM2PAR (PCEN0,PCEPHI0,PCEPSI,PEPHIS0,PEDPHI0,PCIN0,PCIPHI0,
     1             PCIPSI,PIPHIS0,PIDPHI0,PCIDDN,PCENUM,PCEMAS,PCEDDN,
     2             PCINUM,PCIMAS,PCIFRC,ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * COLLECTION EFFICIENCY FOR BELOW-CLOUD SCAVENGING.
C
      CALL COLLEFF (PENCEF,PEMCEF,PAENUM,PAEMAS,PAEN0,PAEPHI0,
     1              PAEPSI,PEPHIS0,PEDPHI0,PEWETRC,PEDRYRC,PAEDDN,
     2              ILGA,LEVA,ISAEXT)
      CALL COLLEFF (PINCEF,PIMCEF,PAINUM,PAIMAS,PAIN0,PAIPHI0,
     1              PAIPSI,PIPHIS0,PIDPHI0,PIWETRC,PIDRYRC,PAIDDN,
     2              ILGA,LEVA,ISAINT)
C
C-----------------------------------------------------------------------
C     * IN-CLOUD OXIDATION.
C
      DSIVDT=0.
      DHPDT=0.
      O3FRC=0.
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
C
C       * UPDATED TOTAL IN-CLOUD AEROSOL MASS BEFORE OXIDATION.
C
        IF ( KEXTSO4 > 0 ) THEN
          TEM=0.
          DO IS=1,ISEXTSO4
            TEM(:,:,IS)=PCEMAS(:,:,IEXSO4(IS))
          ENDDO
        ENDIF
        IF ( KINTSO4 > 0 ) THEN
          TIM=0.
          DO IS=1,ISINTSO4
            TIM(:,:,IS)=PCIMAS(:,:,IINSO4(IS))
          ENDDO
        ENDIF
C
C       * UPDATED TOTAL IN-CLOUD SULPHATE AEROSOL MASS BEFORE OXIDATION.
C
        IF ( KEXTSO4 > 0 ) THEN
          TEMS=0.
          DO IS=1,ISEXTSO4
            TEMS(:,:,IS)=PCEMAS(:,:,IEXSO4(IS))
          ENDDO
        ENDIF
        IF ( KINTSO4 > 0 ) THEN
          TIMS=0.
          DO IS=1,ISINTSO4
            TIMS(:,:,IS)=PCIMAS(:,:,IINSO4(IS))
     1                                  *PCIFRC(:,:,IINSO4(IS),KINTSO4)
          ENDDO
        ENDIF
C
C       * TOTAL SEA SALT AEROSOL MASS.
C
        IF ( KEXTSS > 0 ) THEN
          TEMSS=0.
          DO IS=1,ISEXTSS
            TEMSS(:,:,IS)=PCEMAS(:,:,IEXSS(IS))
          ENDDO
        ENDIF
        IF ( KINTSS > 0 ) THEN
          TIMSS=0.
          DO IS=1,ISINTSS
            TIMSS(:,:,IS)=PCIMAS(:,:,IINSS(IS))
     1                                    *PCIFRC(:,:,IINSS(IS),KINTSS)
          ENDDO
        ENDIF
C
C       * CHANGES IN SO2, SO4, AND H2O2 CONCENTRATIONS FROM IN-CLOUD
C       * OXIDATION.
C
        XSVI=0.
        IF ( KEXTSO4 > 0  ) THEN
          XSVI=SUM(TEMS,DIM=3)
        ENDIF
        IF ( KINTSO4 > 0  ) THEN
          XSVI=XSVI+SUM(TIMS,DIM=3)
        ENDIF
        XSVI=XSVI*WS/WAMSUL
        XSS=0.
        IF ( KEXTSS > 0  ) THEN
          XSS=SUM(TEMSS,DIM=3)
        ENDIF
        IF ( KINTSS > 0  ) THEN
          XSS=XSS+SUM(TIMSS,DIM=3)
        ENDIF
        CALL SULOXI (DXSIV,DXSVI,DXHP,ZHENRY,O3FRC,XSIV,XSVI,XO3,
     1               XCHP,XNA,XAM,XSS,ZCLF,ZMLWC,TA,RHOA,CO2_PPM,
     2               DT,ILGA,LEVA,NEQP)
        SDSM=DXSVI*WAMSUL/WS
C
C       * CHANGE IN TOTAL IN-CLOUD AEROSOL MASS AFTER OXIDATION.
C
        PCESMAS=0.
        PCISMAS=0.
        IF ( KEXT > 0 ) THEN
          PCESMAS=SDSM
        ENDIF
        IF ( KINT > 0 ) THEN
          PCISMAS=SDSM
        ENDIF
C
C       * ACCOUNT FOR CHANGES IN SIZE DISTRIBUTIONS FROM IN-CLOUD
C       * PRODUCTION OF SULPHATE. THE ADDITIONAL MASS IS DISTRIBUTED
C       * ACCORDING TO THE ASSUMPTION OF VOLUME-CONTROLLED GROWTH
C       * OF DROPLETS FROM IN-CLOUD OXIDATION.
C
        CALL SICPRD (PCEDNDT,PCEDMDT,PCIDNDT,PCIDMDT,PCIDFDT,
     1               DERSN,DERSM,DIRSMN,DIRSN,DIRSMS,PCESMAS,
     2               PCERCI,PCEPCI,PCEMAS,PCENUM,PCEN0,PCEPHI0,
     3               PCEPSI,PCEDDN,PCISMAS,PCIRCI,PCIPCI,PCIMAS,
     4               PCINUM,PCIN0,PCIPHI0,PCIPSI,PCIDDN,PCIFRC,
     5               DT,ILGA,LEVA,IERR)
C
C       * UPDATE RESIDUAL TERMS FOR DIAGNOSTIC PURPOSES.
C
        DERSN =ZCLF*DERSN
        DERSM =ZCLF*DERSM
        DIRSMN=ZCLF*DIRSMN
        DIRSN =ZCLF*DIRSN
        DIRSMS=ZCLF*DIRSMS
C
C       * UPDATE AEROSOL NUMBER AND MASS FOR IN-CLOUD SPECIES TO
C       * ACCOUNT FOR IN-CLOUD CHEMICAL PRODUCTION.
C
        IF ( ISAEXT > 0 ) THEN
          PCENUM=MAX(PCENUM+DT*PCEDNDT,0.)
          PCEMAS=MAX(PCEMAS+DT*PCEDMDT,0.)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PCINUM=MAX(PCINUM+DT*PCIDNDT,0.)
          PCIMAS=MAX(PCIMAS+DT*PCIDMDT,0.)
          PCIFRC=MAX(MIN(PCIFRC+DT*PCIDFDT,1.),0.)
          DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            PIMASI(:,:,IS,KX)=PIMASI(:,:,IS,KX)
     1                    +ZCLF(:,:)*(PCIFRC(:,:,IS,KX)*PCIMAS(:,:,IS)
     2                               -PSIFRC(:,:,IS,KX)*PSIMAS(:,:,IS))
            PCITMP(:,:,IS,KX)=PCIFRC(:,:,IS,KX)*PCIMAS(:,:,IS)
          ENDDO
          ENDDO
        ENDIF
        XCSIV=XCSIV+DXSIV
        XCHP=XCHP+DXHP
      ENDIF
C
C     * DIAGNOSE IN-CLOUD PRODUCTION RATE FOR SULPHATE.
C
      DSICP=0.
      IF ( KEXTSO4 > 0 ) THEN
        DO IS=1,ISEXTSO4
          DSICP(:,:)=DSICP(:,:)+PCEDMDT(:,:,IEXSO4(IS))
        ENDDO
      ENDIF
      IF ( KINTSO4 > 0 ) THEN
        DO IS=1,ISINTSO4
          DSICP(:,:)=DSICP(:,:)+ZCLF(:,:)
     1      *(PCIFRC(:,:,IINSO4(IS),KINTSO4)*PCIMAS(:,:,IINSO4(IS))
     2       -PSIFRC(:,:,IINSO4(IS),KINTSO4)*PSIMAS(:,:,IINSO4(IS)))/DT
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * WET REMOVAL.
C
      IF ( ISAEXT > 0 ) THEN
C
C       * DETERMINE SECTION THAT INCLUDES THE CRITICAL PARTICLE SIZE.
C
        PEICRO=INA
        DO KX=1,KEXT
          PEICRIT(:,:,KX)=AEXTF%TP(KX)%ISEC+1
        ENDDO
        DO IS=1,ISAEXT
          ISI=SEXTF%ISAER(IS)%ISI
          KX=SEXTF%ISAER(IS)%ITYP
          DO L=1,LEVA
          DO IL=1,ILGA
            IF (      PCEPCI(IL,L,KX) >= PEPHISS(IS)
     1          .AND. PCEPCI(IL,L,KX) <  PEPHISS(IS)+PEDPHIS(IS) ) THEN
              PEICRIT(IL,L,KX)=ISI
              PEICRO (IL,L,KX)=IS
            ENDIF
          ENDDO
          ENDDO
        ENDDO
        IS=1
        DO KX=1,KEXT
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( PCEPCI(IL,L,KX) < AEXTF%TP(KX)%PHI(IS)%VL )
     1         PEICRIT(IL,L,KX)=0
        ENDDO
        ENDDO
        ENDDO
C
C       * SCAVENGING EFFICIENCY. COMPLETELY EFFICIENT IN-CLOUD REMOVAL
C       * IS ASSUMED FOR PARICLES CONTAINING SOLUBLE MATERIAL WITH
C       * RADII THAT EXCEED THE CRITICAL PARTICLE SIZE FOR IN-CLOUD
C       * PROCESSING. NO IN-CLOUD REMOVAL FOR COMPLETELY INSOLUBLE
C       * AEROSOL.
C
        PEHENN=ASRPHOB
        PEHENM=ASRPHOB
        DO IS=1,ISAEXT
          ISI=SEXTF%ISAER(IS)%ISI
          KX=SEXTF%ISAER(IS)%ITYP
          DO L=1,LEVA
          DO IL=1,ILGA
            IF ( ISI >= PEICRIT(IL,L,KX) ) THEN
              PEHENN(IL,L,IS)=ASRSO4
              PEHENM(IL,L,IS)=ASRSO4
            ENDIF
          ENDDO
          ENDDO
        ENDDO
C
C       * OVERWRITE RESULTS FOR SECTION CONTAINING CRITICAL PARICLE
C       * SIZE TO ACCOUNT FOR PARTIAL REMOVAL IN THAT SECTION. THE
C       * REMOVAL EFFICIENCIES ARE DETERMINED AS THE FRACTION OF
C       * THE AEROSOL WHOSE PARTICLE SIZES ARE GREATER THAN THE
C       * CRITICAL SIZE RELATIVE TO THE TOTAL AEROSOL IN THE SECTION.
C       * THE UNPROCESSED CLEAR-SKY AEROSOL CONCENTRATIONS ARE
C       * USED FOR THESE CALCULATIONS.
C
        RMOM=3.
        DO KX=1,KEXT
        DO L=1,LEVA
        DO IL=1,ILGA
          ISI=PEICRIT(IL,L,KX)
          IF ( ISI >= 1 .AND. ISI <= AEXTF%TP(KX)%ISEC ) THEN
            IS=PEICRO(IL,L,KX)
            DPHIS=MAX(PCEPCI(IL,L,KX)-PEPHISS(IS),0.)
            AEXTSN=PAEN0(IL,L,IS)
     1            *SDINTB0(PAEPHI0(IL,L,IS),PAEPSI(IL,L,IS),
     2                     PEPHISS(IS),DPHIS)
            AEXTSM=PAEDDN(IL,L,IS)*YCNST*PAEN0(IL,L,IS)
     1            *SDINTB(PAEPHI0(IL,L,IS),PAEPSI(IL,L,IS),RMOM,
     2                    PEPHISS(IS),DPHIS)
            IF (        PCENUM(IL,L,IS) > YSMALL
     1            .AND. PCEMAS(IL,L,IS) > YSMALL
     2            .AND. ABS(PAEPSI(IL,L,IS)-YNA) > YTINY         ) THEN
              PEHENN(IL,L,IS)=ASRSO4*MIN(MAX(1.-AEXTSN/PCENUM(IL,L,IS)
     1                                  ,0.),1.)
              PEHENM(IL,L,IS)=ASRSO4*MIN(MAX(1.-AEXTSM/PCEMAS(IL,L,IS)
     1                                  ,0.),1.)
            ENDIF
          ENDIF
        ENDDO
        ENDDO
        ENDDO
C
C       * ACCOUNT FOR IMPERFECT SCAVENGING FOR ACTIVATED PARTICLES.
C       * THE APPROACH IS TO SCALE THE REMOVAL EFFICIENCIES BY
C       * ERF(ALPHA*(R-R_CRIT)), WHERE R_CRIT IS THE CRITICAL RADIUS.
C
        IF ( KIMP ) THEN
          DO KX=1,KEXT
          DO L=1,LEVA
          DO IL=1,ILGA
            ISI=PEICRIT(IL,L,KX)
            IF ( ISI >= 1 .AND. ISI <= AEXTF%TP(KX)%ISEC ) THEN
              IS=PEICRO(IL,L,KX)
              IF ( ABS(PCEPSI(IL,L,IS)-YNA) > YTINY ) THEN
                DPHIS=MAX(PEDPHIS(IS)-(PCEPCI(IL,L,KX)-PEPHISS(IS)),
     1                    YSECS)
                SCAL=ERF(ALPHA*DPHIS)+(EXP(-(ALPHA*DPHIS)**2)-1.)
     1                                            /(SQRTPI*ALPHA*DPHIS)
                SCAL=MAX(MIN(SCAL,1.),0.)
                PEHENN(IL,L,IS)=SCAL*PEHENN(IL,L,IS)
                PEHENM(IL,L,IS)=SCAL*PEHENM(IL,L,IS)
                DO ISR=IS+1,AEXTF%TP(KX)%ISEC
                  DPHIS=PEDPHIS(ISR)
                  PHIS=MAX(PEPHISS(ISR)-PCEPCI(IL,L,KX),0.)
                  PHIE=PHIS+DPHIS
                  SCAL=(PHIE*ERF(ALPHA*PHIE)-PHIS*ERF(ALPHA*PHIS))
     1                 /DPHIS+(EXP(-(ALPHA*PHIE)**2)
     2                     -EXP(-(ALPHA*PHIS)**2))/(SQRTPI*ALPHA*DPHIS)
                  SCAL=MAX(MIN(SCAL,1.),0.)
                  PEHENN(IL,L,ISR)=SCAL*PEHENN(IL,L,ISR)
                  PEHENM(IL,L,ISR)=SCAL*PEHENM(IL,L,ISR)
                ENDDO
              ENDIF
            ENDIF
          ENDDO
          ENDDO
          ENDDO
        ENDIF
C
C       * MEAN REMOVAL EFFICIENCY FOR SULPHATE FOR DIAGNOSTIC
C       * PURPOSES.
C
        IF ( KEXTSO4 > 0 ) THEN
          ATERM=0.
          ATERMS=0.
          DO IS=1,ISEXTSO4
            ATERM (:,:)=ATERM (:,:)+PCEMAS(:,:,IEXSO4(IS))
            ATERMS(:,:)=ATERMS(:,:)+PCEMAS(:,:,IEXSO4(IS))
     1                             *PEHENM(:,:,IEXSO4(IS))
          ENDDO
          WHERE ( ATERM > MAX(ATERMS/YLARGE,YTINY) .AND. ZCLF > YTINY )
            PEHENR=ATERMS/ATERM
          ELSEWHERE
            PEHENR=0.
          ENDWHERE
        ENDIF
C
C       * CALCULATE TENDENCIES FOR WET REMOVAL FOR NUMBER.
C
        CALL SWETDEP(PEDNDT,DAENUM,DCENUM,DEWR1N,DEWR2N,DEWR3N,
     1               DEWS1N,DEWS2N,DEWS3N,PAENUM,PCENUM,PEHENN,
     2               PENCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN,
     3               ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT,
     4               ILGA,LEVA,ISAEXT)
C
C       * DIAGNOSE WET REMOVAL TENDENCIES FOR SULPHATE.
C
        IF ( KEXTSO4 > 0 ) THEN
          DO IS=1,ISEXTSO4
            DWR1N(:,:)=DWR1N(:,:)+DEWR1N(:,:,IEXSO4(IS))
            DWR2N(:,:)=DWR2N(:,:)+DEWR2N(:,:,IEXSO4(IS))
            DWR3N(:,:)=DWR3N(:,:)+DEWR3N(:,:,IEXSO4(IS))
            DWS1N(:,:)=DWS1N(:,:)+DEWS1N(:,:,IEXSO4(IS))
            DWS2N(:,:)=DWS2N(:,:)+DEWS2N(:,:,IEXSO4(IS))
            DWS3N(:,:)=DWS3N(:,:)+DEWS3N(:,:,IEXSO4(IS))
          ENDDO
        ENDIF
C
C       * CALCULATE TENDENCIES FOR WET REMOVAL FOR MASS.
C
        CALL SWETDEP(PEDMDT,DAEMAS,DCEMAS,DEWR1M,DEWR2M,DEWR3M,
     1               DEWS1M,DEWS2M,DEWS3M,PAEMAS,PCEMAS,PEHENM,
     2               PEMCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN,
     3               ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT,
     4               ILGA,LEVA,ISAEXT)
C
C       * DIAGNOSE WET REMOVAL TENDENCIES FOR SULPHATE.
C
        IF ( KEXTSO4 > 0 ) THEN
          DO IS=1,ISEXTSO4
            DWR1M(:,:)=DWR1M(:,:)+DEWR1M(:,:,IEXSO4(IS))
            DWR2M(:,:)=DWR2M(:,:)+DEWR2M(:,:,IEXSO4(IS))
            DWR3M(:,:)=DWR3M(:,:)+DEWR3M(:,:,IEXSO4(IS))
            DWS1M(:,:)=DWS1M(:,:)+DEWS1M(:,:,IEXSO4(IS))
            DWS2M(:,:)=DWS2M(:,:)+DEWS2M(:,:,IEXSO4(IS))
            DWS3M(:,:)=DWS3M(:,:)+DEWS3M(:,:,IEXSO4(IS))
          ENDDO
        ENDIF
      ENDIF
      IF ( ISAINT > 0 ) THEN
C
C       * DETERMINE SECTION THAT INCLUDES THE CRITICAL PARTICLE SIZE.
C
        PIICRIT=ISAINT+1
        DO IS=1,ISAINT
        DO L=1,LEVA
        DO IL=1,ILGA
          IF (       PCIPCI(IL,L) >= PIPHISS(IS)
     1         .AND. PCIPCI(IL,L) <  PIPHISS(IS)+PIDPHIS(IS) )
     2      PIICRIT(IL,L)=IS
        ENDDO
        ENDDO
        ENDDO
        IS=1
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( PCIPCI(IL,L) < PIPHISS(IS) ) PIICRIT(IL,L)=0
        ENDDO
        ENDDO
C
C       * SCAVENGING EFFICIENCY.
C
        PIHENN=ASRPHOB
        PIHENM=ASRPHOB
        DO IS=1,ISAINT
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( IS >= PIICRIT(IL,L) ) THEN
            PIHENN(IL,L,IS)=ASRSO4
            PIHENM(IL,L,IS)=ASRSO4
          ENDIF
        ENDDO
        ENDDO
        ENDDO
C
C       * OVERWRITE RESULTS FOR SECTION CONTAINING CRITICAL PARICLE
C       * SIZE TO ACCOUNT FOR PARTIAL REMOVAL IN THAT SECTION.
C
        RMOM=3.
        DO L=1,LEVA
        DO IL=1,ILGA
          IS=PIICRIT(IL,L)
          IF ( IS >= 1 .AND. IS <= ISAINT ) THEN
            IF ( ABS(PAIPSI(IL,L,IS)-YNA) > YTINY ) THEN
              DPHIS=MAX(PCIPCI(IL,L)-PIPHISS(IS),0.)
              AINTSN=PAIN0(IL,L,IS)
     1            *SDINTB0(PAIPHI0(IL,L,IS),PAIPSI(IL,L,IS),
     2                     PIPHISS(IS),DPHIS)
              AINTSM=PAIDDN(IL,L,IS)*YCNST*PAIN0(IL,L,IS)
     1            *SDINTB(PAIPHI0(IL,L,IS),PAIPSI(IL,L,IS),RMOM,
     2                    PIPHISS(IS),DPHIS)
              IF (        PCINUM(IL,L,IS) > YSMALL
     1              .AND. PCIMAS(IL,L,IS) > YSMALL               ) THEN
                PIHENN(IL,L,IS)=ASRSO4
     1                       *MIN(MAX(1.-AINTSN/PCINUM(IL,L,IS),0.),1.)
                PIHENM(IL,L,IS)=ASRSO4
     1                       *MIN(MAX(1.-AINTSM/PCIMAS(IL,L,IS),0.),1.)
              ENDIF
            ENDIF
          ENDIF
        ENDDO
        ENDDO
C
C       * ACCOUNT FOR IMPERFECT SCAVENGING FOR ACTIVATED PARTICLES.
C       * THE APPROACH IS TO SCALE THE REMOVAL EFFICIENCIES BY
C       * ERF(ALPHA*(R-R_CRIT)), WHERE R_CRIT IS THE CRITICAL RADIUS.
C
        IF ( KIMP ) THEN
          DO L=1,LEVA
          DO IL=1,ILGA
            IS=PIICRIT(IL,L)
            IF ( IS >= 1 .AND. IS <= ISAINT ) THEN
              IF ( ABS(PCIPSI(IL,L,IS)-YNA) > YTINY ) THEN
                DPHIS=MAX(PIDPHIS(IS)-(PCIPCI(IL,L)-PIPHISS(IS)),YSECS)
                SCAL=ERF(ALPHA*DPHIS)+(EXP(-(ALPHA*DPHIS)**2)-1.)
     1                                            /(SQRTPI*ALPHA*DPHIS)
                SCAL=MAX(MIN(SCAL,1.),0.)
                PIHENN(IL,L,IS)=SCAL*PIHENN(IL,L,IS)
                PIHENM(IL,L,IS)=SCAL*PIHENM(IL,L,IS)
                DO ISR=IS+1,ISAINT
                  DPHIS=PIDPHIS(ISR)
                  PHIS=MAX(PIPHISS(ISR)-PCIPCI(IL,L),0.)
                  PHIE=PHIS+DPHIS
                  SCAL=(PHIE*ERF(ALPHA*PHIE)-PHIS*ERF(ALPHA*PHIS))
     1                 /DPHIS+(EXP(-(ALPHA*PHIE)**2)
     2                     -EXP(-(ALPHA*PHIS)**2))/(SQRTPI*ALPHA*DPHIS)
                  SCAL=MAX(MIN(SCAL,1.),0.)
                  PIHENN(IL,L,ISR)=SCAL*PIHENN(IL,L,ISR)
                  PIHENM(IL,L,ISR)=SCAL*PIHENM(IL,L,ISR)
                ENDDO
              ENDIF
            ENDIF
          ENDDO
          ENDDO
        ENDIF
C
C       * MEAN REMOVAL EFFICIENCY FOR DIAGNOSTIC PURPOSES.
C
        ATERM=SUM(PCIMAS,DIM=3)
        ATERMS=SUM(PCIMAS*PIHENM,DIM=3)
        WHERE ( ATERM > MAX(ATERMS/YLARGE,YTINY) .AND. ZCLF > YTINY )
          PIHENR=ATERMS/ATERM
        ELSEWHERE
          PIHENR=0.
        ENDWHERE
C
C       * CALCULATE TENDENCIES FOR WET REMOVAL FOR NUMBER.
C
        CALL SWETDEP(PIDNDT,DAINUM,DCINUM,DIWR1N,DIWR2N,DIWR3N,
     1               DIWS1N,DIWS2N,DIWS3N,PAINUM,PCINUM,PIHENN,
     2               PINCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN,
     3               ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT,
     4               ILGA,LEVA,ISAINT)
C
C       * DIAGNOSE WET REMOVAL TENDENCIES FOR SULPHATE.
C
        IF ( KINTSO4 > 0 ) THEN
          DO IS=1,ISINTSO4
            DWR1N(:,:)=DWR1N(:,:)+DIWR1N(:,:,IINSO4(IS))
            DWR2N(:,:)=DWR2N(:,:)+DIWR2N(:,:,IINSO4(IS))
            DWR3N(:,:)=DWR3N(:,:)+DIWR3N(:,:,IINSO4(IS))
            DWS1N(:,:)=DWS1N(:,:)+DIWS1N(:,:,IINSO4(IS))
            DWS2N(:,:)=DWS2N(:,:)+DIWS2N(:,:,IINSO4(IS))
            DWS3N(:,:)=DWS3N(:,:)+DIWS3N(:,:,IINSO4(IS))
          ENDDO
        ENDIF
        DO IS=1,ISAINT
        DO IST=1,SINTF%ISAER(IS)%ITYPT
          KX=SINTF%ISAER(IS)%ITYP(IST)
C
C         * SAVE RESULTS FOR EACH INDIVIDUAL CHEMICAL SPECIES AND
C         * EACH SECTION.
C
          PSHENM(:,:,ISX)=PIHENM(:,:,IS)
          PASMAS(:,:,ISX)=PAIMAS(:,:,IS)*PAIFRC(:,:,IS,KX)
          PCSMAS(:,:,ISX)=PCIMAS(:,:,IS)*PCIFRC(:,:,IS,KX)
          PSMCEF(:,:,ISX)=PIMCEF(:,:,IS)
C
C         * CALCULATE TENDENCIES FOR WET REMOVAL FOR MASS.
C
          CALL SWETDEP(PSDMDT,DASMAS,DCSMAS,DIWR1M,DIWR2M,DIWR3M,
     1                 DIWS1M,DIWS2M,DIWS3M,PASMAS,PCSMAS,PSHENM,
     2                 PSMCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN,
     3                 ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT,
     4                 ILGA,LEVA,ISX)
C
C         * CALCULATE TOTAL TENDENCIES FOR ALL SPECIES IN EACH SECTION.
C
          PIDMDT(:,:,IS)=PIDMDT(:,:,IS)+PSDMDT(:,:,ISX)
          DCIMAS(:,:,IS)=DCIMAS(:,:,IS)+DCSMAS(:,:,ISX)
          DAIMAS(:,:,IS)=DAIMAS(:,:,IS)+DASMAS(:,:,ISX)
C
C         * CALCULATE NEW MASSES FOR EACH SPECIES AFTER IN-CLOUD PRODUCTION
C         * AND WET REMOVAL. FOR ALL-SKY, CLEAR-SKY, AND CLOUDY SKY.
C
          PIMASI(:,:,IS,KX)=PIMASI(:,:,IS,KX)+DT*PSDMDT(:,:,ISX)
          PAITMP(:,:,IS,KX)=PASMAS(:,:,ISX)-DASMAS(:,:,ISX)
          PCITMP(:,:,IS,KX)=PCSMAS(:,:,ISX)-DCSMAS(:,:,ISX)
C
C         * DIAGNOSE IN-CLOUD CONCENTRATION OF BLACK CARBON.
C
          IF ( KX == KINTBC ) THEN
            BCIC(:,:)=BCIC(:,:)+PCITMP(:,:,IS,KX)
          ENDIF
C
C         * DIAGNOSE WET REMOVAL TENDENCIES FOR SULPHATE.
C
          IF ( KX == KINTSO4 ) THEN
            DWR1M(:,:)=DWR1M(:,:)+DIWR1M(:,:,ISX)
            DWR2M(:,:)=DWR2M(:,:)+DIWR2M(:,:,ISX)
            DWR3M(:,:)=DWR3M(:,:)+DIWR3M(:,:,ISX)
            DWS1M(:,:)=DWS1M(:,:)+DIWS1M(:,:,ISX)
            DWS2M(:,:)=DWS2M(:,:)+DIWS2M(:,:,ISX)
            DWS3M(:,:)=DWS3M(:,:)+DIWS3M(:,:,ISX)
          ENDIF
        ENDDO
        ENDDO
      ENDIF
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
C
C       * WET REMOVAL FOR SULPHUR DIOXIDE. NO BELOW-CLOUD SCAVENGING.
C
        PAXMAS(:,:,ISX)=XASIV
        PCXMAS(:,:,ISX)=XCSIV
        PXHENM(:,:,ISX)=ZHENRY
        PXMCEF(:,:,ISX)=0.
        CALL SWETDEP(PXDMDT,DAXMAS,DCXMAS,DXWR1M,DXWR2M,DXWR3M,
     1               DXWS1M,DXWS2M,DXWS3M,PAXMAS,PCXMAS,PXHENM,
     2               PXMCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN,
     3               ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT,
     4               ILGA,LEVA,ISX)
      ENDIF
C
C-----------------------------------------------------------------------
C     * UPDATE AEROSOL NUMBER AND MASS FOR CLEAR-SKY AND IN-CLOUD
C     * AEROSOL SPECIES TO ACCOUNT FOR EFFECTS OF WET REMOVAL. FOR
C     * INTERNALLY MIXED SPECIES, THE MASS FRACTIONS MAY CHANGE
C     * DUE TO WET REMOVAL SO THAT THE CORRESPONDING RESULTS FOR
C     * MASS WILL BE CALCULATED LATER.
C
      IF ( ISAEXT > 0 ) THEN
        PCENUM=MAX(PCENUM-DCENUM,0.)
        PCEMAS=MAX(PCEMAS-DCEMAS,0.)
        PAENUM=MAX(PAENUM-DAENUM,0.)
        PAEMAS=MAX(PAEMAS-DAEMAS,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PCINUM=MAX(PCINUM-DCINUM,0.)
        PAINUM=MAX(PAINUM-DAINUM,0.)
      ENDIF
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
        XCSIV=MAX(XCSIV-DCXMAS(:,:,1),0.)
        XASIV=MAX(XASIV-DAXMAS(:,:,1),0.)
      ENDIF
C
C     * DIAGNOSE IN-CLOUD CONCENTRATION OF BLACK CARBON.
C
      IF ( KEXTBC > 0 ) THEN
        DO IS=1,ISEXTBC
          BCIC(:,:)=BCIC(:,:)+PCEMAS(:,:,IEXBC(IS))
        ENDDO
      ENDIF
C
C     * UPDATE NUMBER AND MASS TENDENCIES FOR EXTERNALLY MIXED AEROSOL
C     * FOR EACH EXTERNALLY MIXED SPECIES AFTER IN-CLOUD PRODUCTION
C     * AND WET REMOVAL. FOR GRID-CELL MEAN RESULTS.
C
      IF ( ISAEXT > 0 ) THEN
        DO IS=1,ISAEXT
          PEDNDT(:,:,IS)=PEDNDT(:,:,IS)+ZCLF(:,:)*PCEDNDT(:,:,IS)
          PEDMDT(:,:,IS)=PEDMDT(:,:,IS)+ZCLF(:,:)*PCEDMDT(:,:,IS)
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
C
C       * TOTAL MASS FOR ALL SPECIES.
C
        PIMAST=0.
        DO IS=1,ISAINT
        DO IST=1,SINTF%ISAER(IS)%ITYPT
          KX=SINTF%ISAER(IS)%ITYP(IST)
          PIMAST(:,:,IS)=PIMAST(:,:,IS)+PIMASI(:,:,IS,KX)
        ENDDO
        ENDDO
C
C       * CHANGE IN MASS FRACTION FOR EACH SPECIES.
C
        DO IS=1,ISAINT
        DO IST=1,SINTF%ISAER(IS)%ITYPT
          KX=SINTF%ISAER(IS)%ITYP(IST)
          DO L=1,LEVA
          DO IL=1,ILGA
            IF ( PIMAST(IL,L,IS) > MAX(PIMASI(IL,L,IS,KX)/YLARGE,YTINY)
     1                     .AND. ABS(PIPSI(IL,L,IS)-YNA) > YTINY ) THEN
              FRCN=MAX(MIN(PIMASI(IL,L,IS,KX)/PIMAST(IL,L,IS),1.),0.)
              PIDFDT(IL,L,IS,KX)=(FRCN-PIFRC(IL,L,IS,KX))/DT
            ELSE
              PIDFDT(IL,L,IS,KX)=0.
            ENDIF
          ENDDO
          ENDDO
        ENDDO
        ENDDO
C
C       * UPDATE NUMBER AND MASS TENDENCIES FOR INTERNALLY MIXED AEROSOL.
C
        DO IS=1,ISAINT
          PIDNDT(:,:,IS)=PIDNDT(:,:,IS)+ZCLF(:,:)*PCIDNDT(:,:,IS)
          PIDMDT(:,:,IS)=PIDMDT(:,:,IS)+ZCLF(:,:)*PCIDMDT(:,:,IS)
        ENDDO
      ENDIF
C
C       * UPDATE TENDENCIES FOR GASES.
C
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
        DSIVDT=PXDMDT(:,:,1)+ZCLF*DXSIV/DT
        DHPDT=ZCLF*DXHP/DT
      ENDIF
C
C-----------------------------------------------------------------------
C     * UPDATE CLEAR/CLOUD CONCENTRATION DIFFERENCES.
C
      IF ( ISAEXT > 0 ) THEN
        PENFRC=0.
        PEMFRC=0.
        DO IS=1,ISAEXT
          WHERE ( ABS(PEPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PENFRC(:,:,IS)=ZCLF(:,:)*(1.-ZCLF(:,:))
     1                                 *(PAENUM(:,:,IS)-PCENUM(:,:,IS))
              PEMFRC(:,:,IS)=ZCLF(:,:)*(1.-ZCLF(:,:))
     1                                 *(PAEMAS(:,:,IS)-PCEMAS(:,:,IS))
            ENDWHERE
          ENDWHERE
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINFRC=0.
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PINFRC(:,:,IS)=ZCLF(:,:)*(1.-ZCLF(:,:))
     1                                 *(PAINUM(:,:,IS)-PCINUM(:,:,IS))
            ENDWHERE
          ENDWHERE
        ENDDO
        PIMFRC=0.
        DO IT=1,KINT
        DO IS=1,ISAINT
          WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
            WHERE ( ZCLF(:,:) < ZCTHR .AND. (1.-ZCLF(:,:)) < ZCTHR )
              PIMFRC(:,:,IS,IT)=ZCLF(:,:)*(1.-ZCLF(:,:))
     1                           *(PAITMP(:,:,IS,IT)-PCITMP(:,:,IS,IT))
            ENDWHERE
          ENDWHERE
        ENDDO
        ENDDO
      ENDIF
      IF ( KEXTSO4>0 .OR. KINTSO4>0 ) THEN
        XSIVFRC=0.
        WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
          XSIVFRC=ZCLF*(1.-ZCLF)*(XASIV-XCSIV)
        ENDWHERE
        HPFRC=0.
        WHERE ( ZCLF < ZCTHR .AND. (1.-ZCLF) < ZCTHR )
          HPFRC=ZCLF*(1.-ZCLF)*(XAHP-XCHP)
        ENDWHERE
      ENDIF
C
C     * RESET IF NECESSARY.
C
      IF ( ISAEXT > 0 ) THEN
        WHERE ( ABS(PEPSI-YNA) <= YTINY )
          PEDNDT=0.
          PEDMDT=0.
        ENDWHERE
      ENDIF
      IF ( ISAINT > 0 ) THEN
        WHERE ( ABS(PIPSI-YNA) <= YTINY )
          PIDNDT=0.
          PIDMDT=0.
        ENDWHERE
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATION.
C
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PCENUM  )
        DEALLOCATE(PCEMAS  )
        DEALLOCATE(DCENUM  )
        DEALLOCATE(DCEMAS  )
        DEALLOCATE(PCEN0   )
        DEALLOCATE(PCEPHI0 )
        DEALLOCATE(PCEPSI  )
        DEALLOCATE(PCEDDN  )
        DEALLOCATE(PCEDNDT )
        DEALLOCATE(PCEDMDT )
        DEALLOCATE(PAENUM  )
        DEALLOCATE(PAEMAS  )
        DEALLOCATE(DAENUM  )
        DEALLOCATE(DAEMAS  )
        DEALLOCATE(PAEN0   )
        DEALLOCATE(PAEPHI0 )
        DEALLOCATE(PAEPSI  )
        DEALLOCATE(PAEDDN  )
        DEALLOCATE(PEHENN  )
        DEALLOCATE(PEHENM  )
        DEALLOCATE(PENCEF  )
        DEALLOCATE(PEMCEF  )
        DEALLOCATE(PENSCL  )
        DEALLOCATE(PEMSCL  )
        DEALLOCATE(PEICRIT )
        DEALLOCATE(PEICRO  )
        DEALLOCATE(DEWR1N  )
        DEALLOCATE(DEWR2N  )
        DEALLOCATE(DEWR3N  )
        DEALLOCATE(DEWS1N  )
        DEALLOCATE(DEWS2N  )
        DEALLOCATE(DEWS3N  )
        DEALLOCATE(DEWR1M  )
        DEALLOCATE(DEWR2M  )
        DEALLOCATE(DEWR3M  )
        DEALLOCATE(DEWS1M  )
        DEALLOCATE(DEWS2M  )
        DEALLOCATE(DEWS3M  )
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PCINUM  )
        DEALLOCATE(PCIMAS  )
        DEALLOCATE(DCINUM  )
        DEALLOCATE(DCIMAS  )
        DEALLOCATE(PCIN0   )
        DEALLOCATE(PCIPHI0 )
        DEALLOCATE(PCIPSI  )
        DEALLOCATE(PCIDDN  )
        DEALLOCATE(PCIDNDT )
        DEALLOCATE(PCIDMDT )
        DEALLOCATE(PCIFRC  )
        DEALLOCATE(PCIDFDT )
        DEALLOCATE(PAITMP  )
        DEALLOCATE(PCITMP  )
        DEALLOCATE(PITMPC  )
        DEALLOCATE(PIMASI  )
        DEALLOCATE(PAINUM  )
        DEALLOCATE(PAIMAS  )
        DEALLOCATE(DAINUM  )
        DEALLOCATE(DAIMAS  )
        DEALLOCATE(PAIN0   )
        DEALLOCATE(PAIPHI0 )
        DEALLOCATE(PAIPSI  )
        DEALLOCATE(PAIDDN  )
        DEALLOCATE(PAIFRC  )
        DEALLOCATE(PIMAST  )
        DEALLOCATE(PIHENN  )
        DEALLOCATE(PIHENM  )
        DEALLOCATE(PSIMAS  )
        DEALLOCATE(PSHENM  )
        DEALLOCATE(PASMAS  )
        DEALLOCATE(PCSMAS  )
        DEALLOCATE(PSDMDT  )
        DEALLOCATE(DASMAS  )
        DEALLOCATE(DCSMAS  )
        DEALLOCATE(PSMCEF  )
        DEALLOCATE(PSIFRC  )
        DEALLOCATE(PINCEF  )
        DEALLOCATE(PIMCEF  )
        DEALLOCATE(PINSCL  )
        DEALLOCATE(PIMSCL  )
        DEALLOCATE(PIICRIT )
        DEALLOCATE(DIWR1N  )
        DEALLOCATE(DIWR2N  )
        DEALLOCATE(DIWR3N  )
        DEALLOCATE(DIWS1N  )
        DEALLOCATE(DIWS2N  )
        DEALLOCATE(DIWS3N  )
        DEALLOCATE(DIWR1M  )
        DEALLOCATE(DIWR2M  )
        DEALLOCATE(DIWR3M  )
        DEALLOCATE(DIWS1M  )
        DEALLOCATE(DIWS2M  )
        DEALLOCATE(DIWS3M  )
      ENDIF
      IF ( KEXTSO4 > 0 ) THEN
        DEALLOCATE(TEM )
        DEALLOCATE(TEMS)
      ENDIF
      IF ( KEXTSS > 0 ) THEN
        DEALLOCATE(TEMSS)
      ENDIF
      IF ( KINTSO4 > 0 ) THEN
        DEALLOCATE(TIM )
        DEALLOCATE(TIMS)
      ENDIF
      IF ( KINTSS > 0 ) THEN
        DEALLOCATE(TIMSS)
      ENDIF
C
      END SUBROUTINE SCLDSP
