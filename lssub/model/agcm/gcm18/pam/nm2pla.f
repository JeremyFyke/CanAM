      SUBROUTINE NM2PLA (PN0,PHI0,PSI,RESN,RESM,BNUM,BMASS,
     1                   DRYDN,PHISS,DPHIS,PHIS0,DPHI0,
     2                   ILGA,LEVA,ISEC,KPT)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     TRANSFORMATION OF NUMBER AND MASS TO PLA-PARAMETERS. SUBROUTINE
C     CORNM SHOULD BE CALLED BEFORE THIS SUBROUTINE.
C
C     HISTORY:
C     --------
C     * JAN 07/2008 - K.VONSALZEN   IMPROVE NUMERICAL STABILITY.
C     * APR 13/2006 - K.VONSALZEN   COMPLETELY REVISED FOR USE WITH
C     *                             INTERNALLY AND EXTERNALLY MIXED
C     *                             TYPES OF AEROSOLS.
C     * DEC 11/2005 - K.VONSALZEN   NEW.
C
C     ************************ INDEX OF VARIABLES **********************
C
C     PRIMARY INPUT/OUTPUT VARIABLES (ARGUMENT LIST):
C
C I   BMASS    AEROSOL MASS CONCENTRATION (KG/KG)
C I   BNUM     AEROSOL NUMBER CONCENTRATION (1/KG)
C I   DPHI0    SECTION WIDTH
C I   DPHIS    SECTION WIDTH
C I   DRYDN    DENSITY OF DRY AEROSOL PARTICLE (KG/M3)
C I   ILGA     NUMBER OF GRID POINTS IN HORIZONTAL DIRECTION
C I   ISEC     NUMBER OF SEPARATE AEROSOL TRACERS
C I   KPT      FLAG TO DISTINGUISH BETWEEN EXTERNALLY
C              RESP. INTERNALLY MIXED TYPES OF AEROSOL
C I   LEVA     NUMBER OF GRID POINTA IN VERTICAL DIRECTION
C O   PHI0     3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE)
C I   PHIS0    LOWER DRY PARTICLE SIZE (=LOG(R/R0))
C I   PHISS    LOWER DRY PARTICLE SIZE (=LOG(R/R0))
C O   PN0      1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE)
C O   PSI      2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH)
C I   PTRANS(:)%FLG(:)
C              FLAG TO INDICATE VALID DATA IN PLA DATA TABLE
C I   PTRANS(:)%IDRB
C              NUMBER OF POINTS IN PLA DATA TABLE
C I   PTRANS(:)%DPHIB(:)%VL
C              TABULATED DERIVATIVE OF DELTA-PHI AT LOWER SECTION
C              BOUNDARY
C I   PTRANS(:)%DPHIB(:)%VR
C              TABULATED DERIVATIVE OF DELTA-PHI AT UPPER SECTION
C              BOUNDARY
C I   PTRANS(:)%PHIB(:)%VL
C              TABULATED RESULTS FOR DELTA-PHI AT LOWER SECTION
C              BOUNDARY
C I   PTRANS(:)%PHIB(:)%VR
C              TABULATED RESULTS FOR DELTA-PHI AT UPPER SECTION
C              BOUNDARY
C I   PTRANS(:)%PSIB(:)%VL
C              TABULATED RESULTS FOR PSI AT LOWER SECTION BOUNDARY
C O   RESM     MASS RESIDUUM FROM NUMERICAL TRUNCATION (KG/KG)
C O   RESN     NUMBER RESIDUUM FROM NUMERICAL TRUNCATION (KG/KG)
C
C     SECONDARY INPUT/OUTPUT VARIABLES (VIA MODULES AND COMMON BLOCKS):
C
C I   ILARGE   INTEGER EQUIVALENT TO YLARGE
C I   R0       PARTICLE RADIUS REFERENCE RADIUS (1.E-06 M)
C I   YCNST    4*PI/3
C I   YLARGE   LARGE NUMBER
C I   YNA      DEFAULT FOR UNDEFINED VALUE
C I   YTINY    SMALLEST VALID NUMBER
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER*4 :: LENG
      LOGICAL, INTENT(IN) :: KPT
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      REAL, INTENT(IN), DIMENSION(ISEC) :: PHISS,DPHIS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: BNUM,BMASS,DRYDN,
     1                                               PHIS0,DPHI0
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RESN,RESM
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: PN0,PHI0,PSI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PN0N,PN0M,SDFN,SDFM,RAT0S,
     1                                       ARG,PHIHAT,ATMP,AMASS
      REAL, ALLOCATABLE, DIMENSION(:,:) :: TOTN,TOTM
      TYPE(PTRANT), ALLOCATABLE, DIMENSION(:) :: PTRANS
C
      REAL, PARAMETER :: ONETHIRD=1./3.
      REAL, PARAMETER :: YSCAL=1.E+09
      REAL, PARAMETER :: RWEIGH=1.         ! WEIGHTING FACTOR
      INTEGER, PARAMETER :: ITMAX=5        ! NUMBER OF ITERATIONS FOR
                                           ! INCREASED ACCURACY
      INTEGER, PARAMETER :: ICONSM=2       ! DETERMINES IF NUMERICAL
                                           ! TRUNCATION WILL PRIMARILY
                                           ! AFFECT MASS OR NUMBER RESULTS
      LOGICAL, PARAMETER :: KITER=.FALSE.  ! ITERATIONS FOR INCREASED
                                           ! ACCURACY
      REAL(R8) :: RMOM3,TRM1,TRM2,SQRTPSI,DPHI,ARG1,ARG2,ARG3,ARG4,
     1            AERF1,AERF2,AERF3,AERF4,ATERM1,ADERF1,ADERF2,
     2            ADERF3,ADERF4,ADFUN,AFUN
C
C-----------------------------------------------------------------------
C     * ALLOCATE WORK ARRAYS.
C
      ALLOCATE(PN0N  (ILGA,LEVA,ISEC))
      ALLOCATE(PN0M  (ILGA,LEVA,ISEC))
      ALLOCATE(SDFN  (ILGA,LEVA,ISEC))
      ALLOCATE(SDFM  (ILGA,LEVA,ISEC))
      ALLOCATE(RAT0S (ILGA,LEVA,ISEC))
      ALLOCATE(ARG   (ILGA,LEVA,ISEC))
      ALLOCATE(PHIHAT(ILGA,LEVA,ISEC))
      ALLOCATE(ATMP  (ILGA,LEVA,ISEC))
      ALLOCATE(AMASS (ILGA,LEVA,ISEC))
      ALLOCATE(PTRANS(ISATR))
      DO IS=1,ISATR
        ALLOCATE(PTRANS(IS)%FLG  (IDRBM))
        ALLOCATE(PTRANS(IS)%PSIB (IDRBM))
        ALLOCATE(PTRANS(IS)%PHIB (IDRBM))
        ALLOCATE(PTRANS(IS)%DPHIB(IDRBM))
      ENDDO
C
C-----------------------------------------------------------------------
C     * INITIALIZATIONS.
C
      PN0 =0.
      PN0M=0.
      PN0N=0.
      PSI =YNA
      PHI0=YNA
      R0P=R0**3
      ACNST=YCNST*R0P*YSCAL
C
C     * COPY PARAMETERS SPECIFIC TO INTERNALLY RESP. EXTERNALLY
C     * MIXED TYPES OF AEROSOL FROM PERMANENT TO TEMPORARY MEMORY.
C
      IF ( KPT .EQV. KPEXT ) THEN
        DO IS=1,ISATR
          PTRANS(IS)%IDRB       =PEXT(IS)%IDRB
          PTRANS(IS)%FLG  (:)   =PEXT(IS)%FLG  (:)
          PTRANS(IS)%PSIB (:)%VL=PEXT(IS)%PSIB (:)%VL
          PTRANS(IS)%PSIB (:)%VR=PEXT(IS)%PSIB (:)%VR
          PTRANS(IS)%PHIB (:)%VL=PEXT(IS)%PHIB (:)%VL
          PTRANS(IS)%PHIB (:)%VR=PEXT(IS)%PHIB (:)%VR
          PTRANS(IS)%DPHIB(:)%VL=PEXT(IS)%DPHIB(:)%VL
          PTRANS(IS)%DPHIB(:)%VR=PEXT(IS)%DPHIB(:)%VR
        ENDDO
      ELSE
        DO IS=1,ISATR
          PTRANS(IS)%IDRB       =PINT(IS)%IDRB
          PTRANS(IS)%FLG  (:)   =PINT(IS)%FLG  (:)
          PTRANS(IS)%PSIB (:)%VL=PINT(IS)%PSIB (:)%VL
          PTRANS(IS)%PSIB (:)%VR=PINT(IS)%PSIB (:)%VR
          PTRANS(IS)%PHIB (:)%VL=PINT(IS)%PHIB (:)%VL
          PTRANS(IS)%PHIB (:)%VR=PINT(IS)%PHIB (:)%VR
          PTRANS(IS)%DPHIB(:)%VL=PINT(IS)%DPHIB(:)%VL
          PTRANS(IS)%DPHIB(:)%VR=PINT(IS)%DPHIB(:)%VR
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * VALUES OF PSI AND PHI0.
C
      ARG=1.
      ATMP=ACNST*DRYDN*BNUM
      AMASS=BMASS*YSCAL
      WHERE ( BNUM > YTINY .AND. BMASS > YTINY
     1                           .AND. ATMP > MAX(AMASS/YLARGE,YTINY) )
        ARG=AMASS/ATMP
      ENDWHERE
      LENG=ILGA*LEVA*ISEC
      IF ( KDBL ) THEN
        CALL VLOG(PHIHAT,ARG,LENG)
      ELSE
        CALL VSLOG(PHIHAT,ARG,LENG)
      ENDIF
      PHIHAT=ONETHIRD*PHIHAT
      DO IS=1,ISEC
        IDRB=PTRANS(IS)%IDRB
        DRATB=1./REAL(IDRB)
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( BNUM(IL,L,IS) > YTINY .AND. BMASS(IL,L,IS) > YTINY
     1                                                          ) THEN
C
C           * SIZE RATIO FROM MASS AND NUMBER IN EACH SECTION.
C
            RAT0=(PHIHAT(IL,L,IS)-PHISS(IS))/DPHIS(IS)
            RAT0S(IL,L,IS)=RAT0
            IR=MIN(NINT(RAT0*IDRB+0.5),IDRB)
C
C           * CHECK IF SIZE RATIO IS VALID. ABORT IF THIS IS NOT THE CASE
C           * SUBROUTINE CORNM WILL PREVENT THIS FROM HAPPENING IF
C           * CALLED BEFORE THIS SUBROUTINE.
C
            IF ( INT(RAT0) /= 0 .OR. RAT0 < 0. ) CALL XIT ('NM2PLA',-1)
            IF ( PTRANS(IS)%FLG(IR) ) THEN
C
C             * USE TABULATED RESULTS TO CALCULATE PHI-PARAMETER FROM
C             * LINEAR INTERPOLATION AND TO SET PSI-PARAMETER.
C
              PSI(IL,L,IS)=PTRANS(IS)%PSIB(IR)%VL
              DRATX=RAT0-REAL(IR-1)*DRATB
              WEIGF=1.-DRATX/DRATB
              PHILX=PTRANS(IS)%PHIB(IR)%VL
     1                                  +DRATX*PTRANS(IS)%DPHIB(IR)%VL
              PHIRX=PTRANS(IS)%PHIB(IR)%VR
     1                          -(DRATB-DRATX)*PTRANS(IS)%DPHIB(IR)%VR
              PHI0(IL,L,IS)=PHISS(IS)+WEIGF*PHILX+(1.-WEIGF)*PHIRX
            ELSE
C
C             * SIZE DISTRIBUTION IS A DELTA-FUNCTION
C
              PSI(IL,L,IS)=YLARGE
              PHI0(IL,L,IS)=PHIHAT(IL,L,IS)
            ENDIF
          ENDIF
        ENDDO
        ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAYS.
C
      DEALLOCATE(ARG)
      DEALLOCATE(PHIHAT)
      DEALLOCATE(PTRANS)
C
C-----------------------------------------------------------------------
C     * ITERATIONS TO INCREASE ACCURACY.
C
      IF ( KITER ) THEN
        RMOM=3.
        TRM1=.5*RMOM
        TRM2=0.25*RMOM**2
        DO IS=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( PSI(IL,L,IS) < YLARGES
     1                       .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
            SQRTPSI=SQRT(ABS(PSI(IL,L,IS)))
            DPHI=PHI0(IL,L,IS)-PHISS(IS)
            IOK=1
            DO IT=1,ITMAX
              ARG3= SQRTPSI*(DPHIS(IS)-DPHI)
              ARG4=-SQRTPSI*DPHI
              IF ( PSI(IL,L,IS) > YTINY ) THEN
                ARG1=ARG3-TRM1/SQRTPSI
                ARG2=ARG4-TRM1/SQRTPSI
                AERF1=                                                  !PROC-DEPEND
     1                ERF(ARG1)
                AERF2=                                                  !PROC-DEPEND
     1                ERF(ARG2)
                AERF3=                                                  !PROC-DEPEND
     1                ERF(ARG3)
                AERF4=                                                  !PROC-DEPEND
     1                ERF(ARG4)
                SIGP=1.
              ELSE
                ARG1=ARG3+TRM1/SQRTPSI
                ARG2=ARG4+TRM1/SQRTPSI
                AERF1=ERFI(ARG1)
                AERF2=ERFI(ARG2)
                AERF3=ERFI(ARG3)
                AERF4=ERFI(ARG4)
                SIGP=-1.
              ENDIF
C
C             * CRITICAL FUNCTION.
C
              ARG1=3.*(RAT0S(IL,L,IS)*DPHIS(IS)-DPHI)
     1                                            -9./(4.*PSI(IL,L,IS))
              ATERM1=                                                   !PROC-DEPEND
     1               EXP(ARG1)
              IF ( ABS(AERF3-AERF4) > YTINY ) THEN
                ATERM2=(AERF1-AERF2)/(AERF3-AERF4)
                AFUN=ATERM1-ATERM2
C
C               * DERIVATIVE.
C
                ARG1=-SIGP*ARG1**2
                ARG2=-SIGP*ARG2**2
                ARG3=-SIGP*ARG3**2
                ARG4=-SIGP*ARG4**2
                ADERF1=-2.*                                             !PROC-DEPEND
     1                     EXP(ARG1)*SQRTPSI/SQRTPI
                ADERF2=-2.*                                             !PROC-DEPEND
     1                     EXP(ARG2)*SQRTPSI/SQRTPI
                ADERF3=-2.*                                             !PROC-DEPEND
     1                     EXP(ARG3)*SQRTPSI/SQRTPI
                ADERF4=-2.*                                             !PROC-DEPEND
     1                     EXP(ARG4)*SQRTPSI/SQRTPI
                ADFUN=-3.*ATERM1-((ADERF1-ADERF2)*(AERF3-AERF4)
     1                           -(ADERF3-ADERF4)*(AERF1-AERF2))
     2                          /(AERF3-AERF4)**2
C
C               * UPDATE DPHI
C
                DPHI=DPHI-AFUN/ADFUN
              ELSE
                IOK=IDEF
              ENDIF
            ENDDO
            IF ( IOK /= IDEF ) PHI0(IL,L,IS)=PHISS(IS)+DPHI
          ENDIF
        ENDDO
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAY.
C
      DEALLOCATE(RAT0S)
C
C-----------------------------------------------------------------------
C     * CALCULATE REMAINING THIRD PARAMETER OF GAUSSIAN DISTRIBUTION.
C     * THE CALCULATION OF THE PHI-PARAMETER FROM TABULATED RESULTS
C     * WILL LEAD TO INACCURACIES FOR THIS PARAMETER.
C
      SDFN=SDINT0(PHI0,PSI,PHIS0,DPHI0,ILGA,LEVA,ISEC)
      RMOM=3.
      SDFM=DRYDN*YCNST*SDINT(PHI0,PSI,RMOM,PHIS0,DPHI0,ILGA,LEVA,ISEC)
      WHERE (          SDFN > MAX(BNUM /YLARGE,YTINY)
     1           .AND. SDFM > MAX(BMASS/YLARGE,YTINY) )
        PN0N=BNUM /SDFN
        PN0M=BMASS/SDFM
      ENDWHERE
      IF ( ICONSM==1 ) THEN
C
C       * TRUNCATION ERRORS ARE ASSUMED TO ONLY AFFECT THE MASS
C       * SIZE DISTRIBUTION.
C
        PN0=PN0N
        RESN=0.
        RESM=SUM(PN0*SDFM-BMASS,DIM=3)
      ELSE IF ( ICONSM==2 ) THEN
C
C       * TRUNCATION ERRORS ARE ASSUMED TO ONLY AFFECT THE NUMBER
C       * SIZE DISTRIBUTION.
C
        PN0=PN0M
        RESN=SUM(PN0*SDFN-BNUM ,DIM=3)
        RESM=0.
      ELSE IF ( ICONSM==3 ) THEN
C
C       * REDUCE THE IMPACT OF INACCURACIES ON TOTAL MASS AND NUMBER
C       * BY USING A WEIGHTED AVERAGE OF THE PARAMETERS THAT WOULD
C       * RESULT FOR MASS AND NUMBER ONLY.
C
        ALLOCATE(TOTN(ILGA,LEVA))
        ALLOCATE(TOTM(ILGA,LEVA))
        TOTM=SUM(BMASS,DIM=3)
        TOTN=SUM(BNUM ,DIM=3)
        DO IS=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
          IF ( BNUM(IL,L,IS) > YTINY .AND. BMASS(IL,L,IS) > YTINY
     1                                                          ) THEN
            FRCM=RWEIGH*BMASS(IL,L,IS)/TOTM(IL,L)
            FRCN=BNUM(IL,L,IS)/TOTN(IL,L)
            WEIGF=FRCN/(FRCN+FRCM)
            PN0(IL,L,IS)=WEIGF*PN0N(IL,L,IS)+(1.-WEIGF)*PN0M(IL,L,IS)
          ENDIF
        ENDDO
        ENDDO
        ENDDO
        RESN=SUM(PN0*SDFN-BNUM ,DIM=3)
        RESM=SUM(PN0*SDFM-BMASS,DIM=3)
        DEALLOCATE(TOTN)
        DEALLOCATE(TOTM)
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAYS.
C
      DEALLOCATE(PN0N )
      DEALLOCATE(PN0M )
      DEALLOCATE(SDFN )
      DEALLOCATE(SDFM )
      DEALLOCATE(ATMP )
      DEALLOCATE(AMASS)
C
      END SUBROUTINE NM2PLA
