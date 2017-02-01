      SUBROUTINE PAMD(TRAC,TA,RHA,SSLD,RESS,VESS,MDLD,REMD,VEMD,
     1                BCLD,REBC,VEBC,OCLD,REOC,VEOC,AMLD,REAM,VEAM,
     2                FR1,FR2,SO4LDI,RESO4I,VESO4I,FR1SO4I,FR2SO4I,
     3                BCLDI,REBCI,VEBCI,FR1BCI,FR2BCI,OCLDI,
     4                REOCI,VEOCI,FR1OCI,FR2OCI,DPA,
     5                TNSS,TNMD,TNIA,TMSS,TMMD,TMOC,TMBC,TMSP,SNSS,
     6                SNMD,SNIA,SMSS,SMMD,SMOC,SMBC,SMSP,SIWH,SEWH,
     7                SDNU,SDMA,SDAC,SDCO,SSSN,SMDN,SIAN,SSSM,SMDM,
     8                SEWM,SSUM,SOCM,SBCM,SIWM,SDVL,
     9                LEVA,ILGA,IRFRC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     DIAGNOSTIC AEROSOL PARAMETERS FOR RADIATION AND OTHER MODEL
C     COMPONENTS EXTERNAL TO PAM.
C
C     HISTORY:
C     --------
C     * JUN 10/2014 - K.VONSALZEN   UPPER BOUND ON RELATIVE HUMIDITY,
C     *                             ADDITION OF DIAGNOSTIC CODE FOR
C     *                             SIZE DISTRIBUTIONS FROM PAM,
C     *                             SEPARATION OF DIAGNOSTIC CALCULATIONS
C     *                             FROM REST OF PAM
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDPHYS
      USE COMPAR
C
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
C
C     * PAM INPUT VARIABLES.
C
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: TA,RHA,DPA
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,NTRACT) :: TRAC
C
C     * PAM OUTPUT VARIABLES.
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SSLD,RESS,VESS,
     1                                           MDLD,REMD,VEMD,AMLD,
     2                                           REAM,VEAM,FR1,FR2,
     3                                           BCLD,REBC,VEBC,OCLD,
     4                                           REOC,VEOC
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SO4LDI,RESO4I,
     1                                           VESO4I,FR1SO4I,FR2SO4I,
     2                                           BCLDI,REBCI,
     3                                           VEBCI,FR1BCI,FR2BCI,
     4                                           OCLDI,REOCI,
     5                                           VEOCI,FR1OCI,FR2OCI
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) ::
     1                                             SDNU,SDMA,SDAC,SDCO,
     2                                             SSSN,SMDN,SIAN,SSSM,
     3                                             SMDM,SEWM,SSUM,SOCM,
     4                                             SBCM,SIWM
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TNSS,TNMD,TNIA,TMSS,
     1                                             TMMD,TMOC,TMBC,TMSP
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SNSS,SNMD,SNIA,SMSS,
     1                                             SMMD,SMOC,SMBC,SMSP,
     2                                             SIWH,SEWH
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: SDVL
C
C     * WORK ARRAYS.
C
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0,PEPHIS0,PEDDN,
     1                                       PEWETRC,
     2                                       PIDPHI0,PIPHIS0,PIDDN,
     3                                       PIWETRC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0,PEPHI0,PEPSI,PENUM,
     1                                       PEMAS,
     2                                       PIN0,PIPHI0,PIPSI,PINUM,
     3                                       PIMAS
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PERE,PEVE,PELOAD
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: PIRE,PIVE,PILOAD
      REAL, ALLOCATABLE, DIMENSION(:,:) :: RHC,VITRM
      REAL,    ALLOCATABLE, DIMENSION(:,:)     :: VVOL
      REAL,    ALLOCATABLE, DIMENSION(:,:,:,:) :: FNUMO,FMASO
      CHARACTER(LEN=70) :: CNAME
C
C-----------------------------------------------------------------------
C     * ALLOCATE MEMORY FOR PLA SECTION SIZE PARAMETER ARRAYS.
C
      ALLOCATE(RHC  (ILGA,LEVA))
      ALLOCATE(VITRM(ILGA,LEVA))
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHIS0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDPHI0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEWETRC(ILGA,LEVA,ISAEXT))
        ALLOCATE(PENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PERE   (ILGA,LEVA,KEXT))
        ALLOCATE(PEVE   (ILGA,LEVA,KEXT))
        ALLOCATE(PELOAD (ILGA,LEVA,KEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHIS0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDPHI0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIWETRC(ILGA,LEVA,ISAINT))
        ALLOCATE(PINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIRE   (ILGA,LEVA))
        ALLOCATE(PIVE   (ILGA,LEVA))
        ALLOCATE(PILOAD (ILGA,LEVA))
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
      ENDDO
C
C     * INITIALIZE DRY PARTICLE DENSITIES FOR INTERNALLY MIXED
C     * AEROSOL TYPES. THE DENSITIES ARE LATER CALCULATED AS A
C     * FUNCTION OF AEROSOL MASS.
C
      DO IS=1,ISAINT
        PIDDN  (:,:,IS)=YNA
      ENDDO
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
C-----------------------------------------------------------------------
C     * DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
C
      CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1             PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2             PINUM,PIMAS,PIFRC,ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * AEROSOL RADIATIVE PROPERTIES FOR EXTERNALLY MIXED AEROSOL SPECIES.
C
      RHC=MAX(MIN(RHA,0.95),0.1)
      CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN,
     1              PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHC,
     2              ILGA,LEVA)
      IF ( KEXT > 0 ) THEN
        CALL RADPARE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,
     1               PEWETRC,PEDDN,PERE,PEVE,PELOAD,
     2               ILGA,LEVA)
      ENDIF
      SSLD=0.
      RESS=0.
      VESS=0.
      IF ( KEXTSS > 0 ) THEN
        SSLD=PELOAD(:,:,KEXTSS)
        RESS=PERE(:,:,KEXTSS)
        VESS=PEVE(:,:,KEXTSS)
      ENDIF
      MDLD=0.
      REMD=0.
      VEMD=0.
      IF ( KEXTMD > 0 ) THEN
        MDLD=PELOAD(:,:,KEXTMD)
        REMD=PERE(:,:,KEXTMD)
        VEMD=PEVE(:,:,KEXTMD)
      ENDIF
      BCLD=0.
      REBC=0.
      VEBC=0.
      IF ( KEXTBC > 0 ) THEN
        BCLD=PELOAD(:,:,KEXTBC)
        REBC=PERE(:,:,KEXTBC)
        VEBC=PEVE(:,:,KEXTBC)
      ENDIF
      OCLD=0.
      REOC=0.
      VEOC=0.
      IF ( KEXTOC > 0 ) THEN
        OCLD=PELOAD(:,:,KEXTOC)
        REOC=PERE(:,:,KEXTOC)
        VEOC=PEVE(:,:,KEXTOC)
      ENDIF
C
C-----------------------------------------------------------------------
C     * AEROSOL RADIATIVE PROPERTIES FOR INTERNALLY MIXED AEROSOL SPECIES.
C
      RHC=MAX(MIN(RHA,0.95),0.1)
      CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN,
     1              PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHC,
     2              ILGA,LEVA)
      FR1=1.
      FR2=0.
      IF ( KINT > 0 ) THEN
        CALL RADPARI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,
     1               PIWETRC,PIDDN,PIRE,PIVE,PILOAD,
     2               PIFRC,FR1,FR2,ILGA,LEVA)
      ENDIF
      AMLD=0.
      REAM=0.
      VEAM=0.
      IF ( KINT > 0 ) THEN
        AMLD=PILOAD
        REAM=PIRE
        VEAM=PIVE
      ENDIF
C
C-----------------------------------------------------------------------
C     * SIZE DISTRIBUTIONS FOR INTERNALLY MIXED AEROSOL WITH
C     * COMPONENTS REMOVED (FOR CALCULATION OF RADIATIVE FORCINGS).
C
      SO4LDI=0.
      RESO4I=0.
      VESO4I=0.
      FR1SO4I=0.
      FR2SO4I=0.
      BCLDI=0.
      REBCI=0.
      VEBCI=0.
      FR1BCI=0.
      FR2BCI=0.
      OCLDI=0.
      REOCI=0.
      VEOCI=0.
      FR1OCI=0.
      FR2OCI=0.
C
C-----------------------------------------------------------------------
C       * DIAGNOSE AND FILTER SIZE DISTRIBUTION.
C
      VITRM=DPA/GRAV
      IF ( KXTRA2 ) THEN
        IF ( ISAINT > 0 .OR. ISAEXT > 0 .AND. ISDNUM > 1 ) THEN
          CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN,
     1                  PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHA,
     2                  ILGA,LEVA)
C
C         * ARRAYS FOR TOTAL AEROSOL NUMBER SIZE DISTRIBUTION AND
C         * AEROSOL MASS FOR EACH SEPARATE AEROSOL SPECIES. AEROSOL
C         * WATER IS ALSO PROVIDED. THE FOLLOWING INDICES ARE USED
C         * FOR AEROSOL MASS:
C         * 1 - 1ST EXTERNALLY MIXED SPECIES
C         * 2 - 2ND EXTERNALLY MIXED SPECIES
C         * ...
C         * KEXT - LAST EXTERNALLY MIXED SPECIES
C         * KEXT+1 - AEROSOL WATER FOR EXTERNALLY MIXED AEROSOL
C         * KEXT+2 - 1ST INTERNALLY MIXED SPECIES
C         * ...
C         * KEXT+KINT+1 - LAST INTERNALLY MIXED SPECIES
C         * KEXT+KINT+2 - AEROSOL WATER FOR INTERNALLY MIXED AEROSOL
C
          ALLOCATE (FNUMO(ILGA,LEVA,ISDNUM,KEXT+1))
          ALLOCATE (FMASO(ILGA,LEVA,ISDNUM,KEXT+KINT+2))
C
          CALL SDFILT(FNUMO,FMASO,PEN0,PEPHI0,PEPSI,PEDDN,PEDPHI0,
     1                PEPHIS0,PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI,
     2                PIDDN,PIDPHI0,PIPHIS0,PIFRC,PIWETRC,PINUM,
     3                PIMAS,ISDNUM,ILGA,LEVA)
C
C         * AEROSOL NUMBER FOR EXTERNALLY MIXED TYPES OF AEROSOL.
C
          IF ( KEXT > 0 ) THEN
            TNSS=0.
            TNMD=0.
            DO KX=1,KEXT
              CNAME=AEXTF%TP(KX)%NAME
              IF ( CNAME(1:7) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSN(:,:,ISD)=FNUMO(:,:,ISD,KX)
                  SNSS(:,ISD)=FNUMO(:,LEVA,ISD,KX)
                  TNSS(:)=TNSS(:)+FNUMO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDN(:,:,ISD)=FNUMO(:,:,ISD,KX)
                  SNMD(:,ISD)=FNUMO(:,LEVA,ISD,KX)
                  TNMD(:)=TNMD(:)+FNUMO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
C
C         * AEROSOL NUMBER FOR INTERNALLY MIXED TYPES OF AEROSOL.
C
          IF ( KINT > 0 ) THEN
            TNIA=0.
            DO ISD=1,ISDNUM
              SIAN(:,:,ISD)=FNUMO(:,:,ISD,KEXT+1)
              SNIA(:,ISD)=FNUMO(:,LEVA,ISD,KEXT+1)
              TNIA(:)=TNIA(:)+FNUMO(:,LEVA,ISD,KEXT+1)
            ENDDO
          ENDIF
C
C         * AEROSOL MASS FOR EXTERNALLY MIXED TYPES OF AEROSOL.
C
          SSSM=0.
          SMSS=0.
          TMSS=0.
          SMDM=0.
          SMMD=0.
          TMMD=0.
          SSUM=0.
          SMSP=0.
          TMSP=0.
          SOCM=0.
          SMOC=0.
          TMOC=0.
          SBCM=0.
          SMBC=0.
          TMBC=0.
          IF ( KEXT > 0 ) THEN
            DO KX=1,KEXT
              CNAME=AEXTF%TP(KX)%NAME
              IF ( CNAME(1:7) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMSS(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMSS(:)=TMSS(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMMD(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMMD(:)=TMMD(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == '(NH4)2SO4' ) THEN
                DO ISD=1,ISDNUM
                  SSUM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMSP(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMSP(:)=TMSP(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SOCM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMOC(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMOC(:)=TMOC(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SBCM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMBC(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMBC(:)=TMBC(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
C
C         * AEROSOL MASS FOR INTERNALLY MIXED TYPES OF AEROSOL.
C
          IF ( KINT > 0 ) THEN
            DO KX=1,KINT
              IKF=KEXT+KX+1
              CNAME=AINTF%TP(KX)%NAME
              IF ( CNAME(1:9) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSM(:,:,ISD)=SSSM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMSS(:,ISD)=SMSS(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMSS(:)=TMSS(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:9) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDM(:,:,ISD)=SMDM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMMD(:,ISD)=SMMD(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMMD(:)=TMMD(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:9) == '(NH4)2SO4'   ) THEN
                DO ISD=1,ISDNUM
                  SSUM(:,:,ISD)=SSUM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMSP(:,ISD)=SMSP(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMSP(:)=TMSP(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SOCM(:,:,ISD)=SOCM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMOC(:,ISD)=SMOC(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMOC(:)=TMOC(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SBCM(:,:,ISD)=SBCM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMBC(:,ISD)=SMBC(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMBC(:)=TMBC(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
C
C         * AEROSOL WATER CONTENT.
C
          IF ( KEXT > 0 ) THEN
            DO ISD=1,ISDNUM
              SEWM(:,:,ISD)=FMASO(:,:,ISD,KEXT+1)
              SEWH(:,ISD)=FMASO(:,LEVA,ISD,KEXT+1)
            ENDDO
          ENDIF
          IF ( KINT > 0 ) THEN
            IKF=KEXT+KINT+2
            DO ISD=1,ISDNUM
              SIWM(:,:,ISD)=FMASO(:,:,ISD,IKF)
              SIWH(:,ISD)=FMASO(:,LEVA,ISD,IKF)
            ENDDO
          ENDIF
C
          DO ISD=1,ISDNUM
C
C           * AEROSOL NUMBER AND DRY MASS FOR ALL TYPES OF AEROSOL.
C
            SDNU(:,:,ISD)=SUM(FNUMO(:,:,ISD,1:KEXT),DIM=3)
     1                   +FNUMO(:,:,ISD,KEXT+1)
            SDMA(:,:,ISD)=SUM(FMASO(:,:,ISD,1:KEXT),DIM=3)
     1                   +SUM(FMASO(:,:,ISD,KEXT+2:KEXT+KINT+1),DIM=3)
C
C           * TOTAL DRY AEROSOL MASS FOR EXTERNALLY MIXED TYPES.
C
            DO KX=1,KEXT
              SDCO(:,:,ISD)=FMASO(:,:,ISD,KX)
            ENDDO
C
C           * TOTAL DRY AEROSOL MASS FOR INTERNALLY MIXED TYPES.
C
            DO KXX=1,KINT
              KX=KXX+KEXT+1
              SDAC(:,:,ISD)=FMASO(:,:,ISD,KX)
            ENDDO
          ENDDO
C
          DEALLOCATE (FNUMO)
          DEALLOCATE (FMASO)
C
C         * VERTICALLY INTEGRATED VOLUME SIZE DISTRIBUTION.
C
          RADS=0.01E-06
          RADE=10.E-06
C
          ALLOCATE (VVOL(ILGA,ISDIAG))
C
          CALL VINTSD (VVOL,PEN0,PEPHI0,PEPSI,PEDPHI0,PEPHIS0,
     1                 PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI,
     2                 PIDPHI0,PIPHIS0,PIWETRC,PINUM,PIMAS,VITRM,
     3                 RADS,RADE,ISDIAG,ILGA,LEVA)
C
C         * SAVE VOLUME SIZE DISTRIBUTION.
C
          SDVL=VVOL
C
          DEALLOCATE (VVOL)
C
        ENDIF
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATION OF PLA ARRAYS.
C
      DEALLOCATE(RHC  )
      DEALLOCATE(VITRM)
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEPHIS0)
        DEALLOCATE(PEDPHI0)
        DEALLOCATE(PEDDN  )
        DEALLOCATE(PEN0   )
        DEALLOCATE(PEPHI0 )
        DEALLOCATE(PEPSI  )
        DEALLOCATE(PEWETRC)
        DEALLOCATE(PENUM  )
        DEALLOCATE(PEMAS  )
        DEALLOCATE(PERE   )
        DEALLOCATE(PEVE   )
        DEALLOCATE(PELOAD )
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIPHIS0)
        DEALLOCATE(PIDPHI0)
        DEALLOCATE(PIDDN  )
        DEALLOCATE(PIN0   )
        DEALLOCATE(PIPHI0 )
        DEALLOCATE(PIPSI  )
        DEALLOCATE(PIWETRC)
        DEALLOCATE(PINUM  )
        DEALLOCATE(PIMAS  )
        DEALLOCATE(PIFRC  )
        DEALLOCATE(PIRE   )
        DEALLOCATE(PIVE   )
        DEALLOCATE(PILOAD )
      ENDIF
C
      END SUBROUTINE PAMD
