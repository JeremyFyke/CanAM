      SUBROUTINE SDCONF(NUCOA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     INITIALIZATION OF BASIC PARAMETERS FOR AEROSOL CALCULATIONS.
C
C     HISTORY:
C     --------
C     * OCT 31/2011 - K.VONSALZEN   REMOVE PETYPE/PITYPE, ADD TEST
C     *                             PARTICLES FOR HYGROSCOPIC GROWTH
C     *                             CALCULATIONS.
C     * MAR 29/2006 - K.VONSALZEN   COMPLETELY REVISED FOR TREATMENT
C     *                             OF INTERNALLY AND EXTERNALLY MIXED
C     *                             AEROSOLS.
C     * DEC 11/2005 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDCODE
      USE SDPARM
      USE SDTMP
      USE SDTBLF
      USE COADAT
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER, INTENT(IN) :: NUCOA
C
      INTEGER*4 MYNODE
      COMMON /MPINFO/ MYNODE
C
      INTEGER, ALLOCATABLE, DIMENSION(:) :: IOK,IOKI
      INTEGER, PARAMETER :: NTAB=4    ! NUMBER OF TABLES FOR PLA CONVERSIONS
      REAL, PARAMETER :: YPREC=0.1_R4
      REAL :: REA1
      REAL(R8) :: AX,AY,YTHR1,YTHR2,YTHR1T,YTHR2T
      CHARACTER(LEN=70) :: CNAME
      REAL(R8), PARAMETER :: TSTT2=1.
      REAL(R4), PARAMETER :: TSTT1=1.
      REAL, PARAMETER :: TSTT=1.
      CHARACTER(LEN=1) :: CCHCK
      INTEGER :: ICNT
C
      INTEGER, PARAMETER :: NUMTPE=2  ! NUMBER OF TEST PARTICLES
                                      ! FOR EXTERNALLY MIXED AEROSOL
      INTEGER, PARAMETER :: NUMTPI=6  ! NUMBER OF TEST PARTICLES
                                      ! FOR INTERNALLY MIXED AEROSOL
      INTEGER, PARAMETER :: IDP=100
      REAL, DIMENSION(IDP) ::  RDRY
      INTEGER, ALLOCATABLE, DIMENSION(:) ::  INTP
      REAL, ALLOCATABLE, DIMENSION(:) ::  FGRWS,RDRYS,RDRYM
      REAL, ALLOCATABLE, DIMENSION(:,:) ::  RDRYME,RDRYMO
      DATA  RDRY(1:100) /                                               &
     &0.100000E-08,0.109750E-08,0.120450E-08,0.132194E-08,0.145083E-08, &
     &0.159228E-08,0.174753E-08,0.191791E-08,0.210490E-08,0.231013E-08, &
     &0.253537E-08,0.278256E-08,0.305386E-08,0.335160E-08,0.367838E-08, &
     &0.403702E-08,0.443062E-08,0.486260E-08,0.533670E-08,0.585702E-08, &
     &0.642807E-08,0.705480E-08,0.774264E-08,0.849753E-08,0.932602E-08, &
     &0.102353E-07,0.112332E-07,0.123285E-07,0.135305E-07,0.148497E-07, &
     &0.162975E-07,0.178865E-07,0.196304E-07,0.215444E-07,0.236449E-07, &
     &0.259503E-07,0.284803E-07,0.312572E-07,0.343047E-07,0.376494E-07, &
     &0.413201E-07,0.453487E-07,0.497702E-07,0.546228E-07,0.599484E-07, &
     &0.657933E-07,0.722081E-07,0.792483E-07,0.869749E-07,0.954548E-07, &
     &0.104762E-06,0.114976E-06,0.126186E-06,0.138489E-06,0.151991E-06, &
     &0.166810E-06,0.183074E-06,0.200923E-06,0.220513E-06,0.242013E-06, &
     &0.265609E-06,0.291505E-06,0.319927E-06,0.351119E-06,0.385353E-06, &
     &0.422924E-06,0.464159E-06,0.509414E-06,0.559081E-06,0.613591E-06, &
     &0.673415E-06,0.739072E-06,0.811130E-06,0.890216E-06,0.977010E-06, &
     &0.107227E-05,0.117681E-05,0.129155E-05,0.141747E-05,0.155568E-05, &
     &0.170735E-05,0.187382E-05,0.205651E-05,0.225702E-05,0.247708E-05, &
     &0.271859E-05,0.298365E-05,0.327455E-05,0.359381E-05,0.394421E-05, &
     &0.432876E-05,0.475081E-05,0.521401E-05,0.572237E-05,0.628030E-05, &
     &0.689262E-05,0.756464E-05,0.830217E-05,0.911163E-05,0.100000E-04  &
     &/
      REAL, DIMENSION(IDP) ::  FGRW
      DATA  FGRW(1:100) /                                               &
     &0.979986E-02,0.108759E-01,0.120165E-01,0.132198E-01,0.144798E-01, &
     &0.157902E-01,0.171394E-01,0.185155E-01,0.199008E-01,0.212778E-01, &
     &0.226232E-01,0.239160E-01,0.251301E-01,0.262436E-01,0.272314E-01, &
     &0.280761E-01,0.287576E-01,0.292659E-01,0.295900E-01,0.297283E-01, &
     &0.296827E-01,0.294578E-01,0.290645E-01,0.285159E-01,0.278300E-01, &
     &0.270215E-01,0.261123E-01,0.251190E-01,0.240619E-01,0.229575E-01, &
     &0.218233E-01,0.206738E-01,0.195229E-01,0.183813E-01,0.172590E-01, &
     &0.161643E-01,0.151054E-01,0.140829E-01,0.131066E-01,0.121742E-01, &
     &0.112906E-01,0.104541E-01,0.966720E-02,0.892710E-02,0.823470E-02, &
     &0.758752E-02,0.698431E-02,0.642395E-02,0.590274E-02,0.542033E-02, &
     &0.497481E-02,0.456135E-02,0.418141E-02,0.382891E-02,0.350835E-02, &
     &0.320883E-02,0.293619E-02,0.268525E-02,0.245569E-02,0.224390E-02, &
     &0.205055E-02,0.187295E-02,0.171121E-02,0.156173E-02,0.142676E-02, &
     &0.130112E-02,0.118763E-02,0.108393E-02,0.989789E-03,0.901607E-03, &
     &0.823886E-03,0.750215E-03,0.685204E-03,0.624017E-03,0.569016E-03, &
     &0.518852E-03,0.473861E-03,0.431008E-03,0.392879E-03,0.359698E-03, &
     &0.326293E-03,0.298624E-03,0.271405E-03,0.246997E-03,0.225402E-03, &
     &0.205156E-03,0.187835E-03,0.171638E-03,0.154992E-03,0.141607E-03, &
     &0.129685E-03,0.117875E-03,0.107302E-03,0.983040E-04,0.884061E-04, &
     &0.821075E-04,0.729969E-04,0.681604E-04,0.610745E-04,0.569128E-04  &
     &/
C
C-----------------------------------------------------------------------
C     * MATHEMATICAL CONSTANTS.
C
      ILARGE=HUGE(1)
      YLARGE=1.E-01_R8*HUGE(REA1)
      YLARGES=0.99_R8*YLARGE
      YNA=-99999._R8
      INA=NINT(YNA)
      YTINY=10._R8*TINY(REA1)
      R0=1.E-06_R8
      YPI=3.141592653589793_R8
      SQRTPI=1.772453850905516_R8
      YCNST=4._R8*YPI/3._R8
      YLARGE8=1.E-09_R8*HUGE(TSTT2)
      YTINY8=10._R8*TINY(TSTT2)
C
C     * DETERMINE WHETHER AUTOPROMOTION TO DOUBLE PRECISION
C     * (8 BYTE REAL) IS USED AND CHECK FOR CODE COMPLIANCY.
C     * HERE AND IN ALL OTHER ROUTINES, FLAGS "D!PROC-DEPEND"
C     * (FOR 4 BYTE REAL) OR " !PROC-DEPEND" (FOR 8 BYTE REAL)
C     * INDICATE ASSOCIATED COMPILER-DEPENDENT PROGRAMMING
C     * OPTIONS. TO SELECT A DIFFERENT OPTION, REPLACE ONE FLAG
C     * BY THE OTHER. FOR EXAMPLE, AUTOPROMOTION USING THE
C     * XLF COMPILER NECESSITATES THE USE OF FUNCTIONS SUCH AS
C     * ERF() AND EXP() INSTEAD OF THEIR DOUBLE-PRECISION
C     * EQUIVALENTS DERF() AND DEXP(). THE LATTER MAY BE
C     * REQUIRED WHEN USING THE XLF COMPILER WITHOUT
C     * AUTOPROMOTION.
C
      IF ( DIGITS(TSTT)==DIGITS(TSTT2) ) THEN
        KDBL=.TRUE.
      ELSE IF ( DIGITS(TSTT)==DIGITS(TSTT1) ) THEN
        KDBL=.FALSE.
      ELSE
        CALL XIT('SDCONF',-1)
      ENDIF
C      CCHCK=                                                          'D!PROC-DEPEND
C     1'
C      CCHCK=                                                          ' !PROC-DEPEND
C     1'
C      IF ( .NOT.((KDBL.AND.CCHCK==' ').OR.(.NOT.KDBL.AND.CCHCK=='D')) )
C     1  CALL XIT('SDCONF',-2)
C
C-----------------------------------------------------------------------
C     * READ AND SAVE PARAMETERS FOR INDIVIDUAL AEROSOL CHEMICAL TYPES.
C
      CALL SDREAD
C
C-----------------------------------------------------------------------
C     * DETERMINE NUMBER OF EXTERNALLY MIXED AEROSOL TRACERS.
C
      ISAEXT=0
      DO KX=1,KEXT
        ISAEXT=ISAEXT+AEXTF%TP(KX)%ISEC
      ENDDO
      ISAEXTB=ISAEXT+KEXT
C
C     * AEROSOL TYPE AND SECTION INDICES FOR EXTERNALLY MIXED
C     * AEROSOL TRACERS.
C
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(SEXTF%ISAER(ISAEXT))
      ENDIF
      ISI=0
      DO KX=1,KEXT
      DO IS=1,AEXTF%TP(KX)%ISEC
        ISI=ISI+1
        ISM=ISI
        SEXTF%ISAER(ISI)%ITYP=KX
        SEXTF%ISAER(ISI)%ISI=IS
        SEXTF%ISAER(ISI)%ISM=ISM
      ENDDO
      ENDDO
      ISAINT=0
      IF ( KINT > 0 ) THEN
C
C       * DETERMINE NUMBER OF INTERNALLY MIXED AEROSOL TRACERS.
C
        ALLOCATE(IOK(AINTF%ISEC))
        DO IST=1,AINTF%ISEC
          IOK(IST)=0
          DO KX=1,KINT
            IF (       IST >= AINTF%TP(KX)%ISCB
     1           .AND. IST <= AINTF%TP(KX)%ISCE                  ) THEN
              IOK(IST)=IOK(IST)+1
            ENDIF
          ENDDO
          IF ( IOK(IST) /= 0 ) THEN
            ISAINT=ISAINT+1
          ELSE
            CALL XIT('SDCONF',-3)
          ENDIF
        ENDDO
C
C       * AEROSOL TYPE AND SECTION INDICES FOR INTERNALLY MIXED
C       * AEROSOL TRACERS.
C
        IF ( ISAINT > 0 ) THEN
          ALLOCATE(SINTF%ISAER(ISAINT))
          ISM=ISAEXT
          DO IS=1,AINTF%ISEC
            SINTF%ISAER(IS)%ISI=IS
            SINTF%ISAER(IS)%ITYPT=IOK(IS)
            ALLOCATE(SINTF%ISAER(IS)%ITYP(IOK(IS)))
            ALLOCATE(SINTF%ISAER(IS)%ISM (IOK(IS)))
            KXT=0
            DO KX=1,KINT
              IF (       IS >= AINTF%TP(KX)%ISCB
     1             .AND. IS <= AINTF%TP(KX)%ISCE                ) THEN
                KXT=KXT+1
                ISM=ISM+1
                SINTF%ISAER(IS)%ITYP(KXT)=KX
                SINTF%ISAER(IS)%ISM (KXT)=ISM
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        DEALLOCATE(IOK)
        ISAINTB=ISAINT+1
      ENDIF
C
C-----------------------------------------------------------------------
C     * DETERMINE NUMBER OF WETTABLE, EXTERNALLY MIXED AEROSOL TRACERS.
C
      ISWEXT=0
      KWEXT=0
      DO KX=1,KEXT
        IF (     (ABS(AEXTF%TP(KX)%NUIO-YNA) > YTINY
     1                                 .AND. AEXTF%TP(KX)%NUIO > YTINY)
     2      .OR. (ABS(AEXTF%TP(KX)%KAPPA-YNA) > YTINY
     3                         .AND. AEXTF%TP(KX)%KAPPA > YTINY) ) THEN
          ISWEXT=ISWEXT+AEXTF%TP(KX)%ISEC
          KWEXT=KWEXT+1
        ENDIF
      ENDDO
C
C     * AEROSOL TYPE AND SECTION INDICES FOR WETTABLE, EXTERNALLY MIXED
C     * AEROSOL TRACERS.
C
      IF ( KWEXT > 0 ) THEN
        ALLOCATE(SEXTF%ISWET(ISWEXT))
      ENDIF
      ISI=0
      ISM=0
      DO KX=1,KEXT
        IF (     (ABS(AEXTF%TP(KX)%NUIO-YNA) > YTINY
     1                                .AND. AEXTF%TP(KX)%NUIO  > YTINY)
     2      .OR. (ABS(AEXTF%TP(KX)%KAPPA-YNA) > YTINY
     3                         .AND. AEXTF%TP(KX)%KAPPA > YTINY) ) THEN
          DO IS=1,AEXTF%TP(KX)%ISEC
            ISI=ISI+1
            ISM=ISM+1
            SEXTF%ISWET(ISI)%ITYP=KX
            SEXTF%ISWET(ISI)%ISI=IS
            SEXTF%ISWET(ISI)%ISM=ISM
          ENDDO
        ELSE
          DO IS=1,AEXTF%TP(KX)%ISEC
            ISM=ISM+1
          ENDDO
        ENDIF
      ENDDO
      ISWINT=0
      KWINT=0
      IF ( KINT > 0 ) THEN
C
C       * DETERMINE NUMBER OF WETTABLE, INTERNALLY MIXED AEROSOL TRACERS.
C
        ALLOCATE(IOK(AINTF%ISEC))
        ALLOCATE(IOKI(AINTF%ISEC))
        DO IST=1,AINTF%ISEC
          IOK(IST)=0
          IOKI(IST)=0
          DO KX=1,KINT
            IF (       IST >= AINTF%TP(KX)%ISCB
     1           .AND. IST <= AINTF%TP(KX)%ISCE                  ) THEN
              IOK(IST)=IOK(IST)+1
              IF (     (ABS(AINTF%TP(KX)%NUIO-YNA) > YTINY
     1                                .AND. AINTF%TP(KX)%NUIO  > YTINY)
     2            .OR. (ABS(AINTF%TP(KX)%KAPPA-YNA) > YTINY
     3                         .AND. AINTF%TP(KX)%KAPPA > YTINY) ) THEN
                IOKI(IST)=1
              ENDIF
            ENDIF
          ENDDO
          IF ( IOKI(IST) /= 0 ) THEN
            ISWINT=ISWINT+1
          ENDIF
        ENDDO
        IF ( ISWINT > 0 ) KWINT=1
C
C       * AEROSOL TYPE AND TRACER INDICES FOR WETTABLE, INTERNALLY MIXED
C       * AEROSOL TRACERS. AN AEROSOL IS CONSIDERED WETTABLE IF AT LEAST
C       * ONE CHEMICAL SPECIES IN A SECTION DISSOLVES INTO A NUMBER OF IONS
C       * THAT IS GREATER THAN 0.
C
        IF ( ISWINT > 0 ) THEN
          ALLOCATE(SINTF%ISWET(ISWINT))
          IS=0
          ISM=ISAEXT
          DO IST=1,AINTF%ISEC
            IF ( IOKI(IST) /= 0 ) THEN
              IS=IS+1
              SINTF%ISWET(IS)%ISI=IST
              SINTF%ISWET(IS)%ITYPT=IOK(IST)
              ALLOCATE(SINTF%ISWET(IS)%ITYP(IOK(IST)))
              ALLOCATE(SINTF%ISWET(IS)%ISM (IOK(IST)))
              KXT=0
              DO KX=1,KINT
                IF (       IST >= AINTF%TP(KX)%ISCB
     1               .AND. IST <= AINTF%TP(KX)%ISCE              ) THEN
                  ISM=ISM+1
                  KXT=KXT+1
                  SINTF%ISWET(IS)%ITYP(KXT)=KX
                  SINTF%ISWET(IS)%ISM (KXT)=ISM
                ENDIF
              ENDDO
            ELSE
              DO KX=1,KINT
                IF (       IST >= AINTF%TP(KX)%ISCB
     1               .AND. IST <= AINTF%TP(KX)%ISCE              ) THEN
                  ISM=ISM+1
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDIF
        DEALLOCATE(IOK)
      ENDIF
C
C-----------------------------------------------------------------------
C     * CALCULATE NUMBER OF TRACERS FOR AEROSOL MASS.
C
      ISAERT=ISAEXT
      DO IS=1,ISAINT
        ISAERT=ISAERT+SINTF%ISAER(IS)%ITYPT
      ENDDO
      ISWETT=ISWEXT
      DO IS=1,ISWINT
        ISWETT=ISWETT+SINTF%ISWET(IS)%ITYPT
      ENDDO
C
C-----------------------------------------------------------------------
C     * TRACER INDEX FOR AEROSOL NUMBER CONCENTRATION FOR ALL AEROSOLS.
C     * AEROSOL NUMBER CONCENTRATIONS ARE SAVED AFTER AEROSOL MASS
C     * CONCENTRATIONS.
C
      ISI=ISAERT
      DO KX=1,KEXT
      DO IS=1,AEXTF%TP(KX)%ISEC
        ISI=ISI+1
        SEXTF%ISAER(ISI-ISAERT)%ISN=ISI
      ENDDO
      ENDDO
      DO IS=1,AINTF%ISEC
        ISI=ISI+1
        SINTF%ISAER(IS)%ISN=ISI
      ENDDO
C
C     * TRACER INDEX FOR AEROSOL NUMBER CONCENTRATION FOR WETTABLE
C     * AEROSOLS.
C
      ISI=ISAERT
      DO KX=1,KEXT
      DO IS=1,AEXTF%TP(KX)%ISEC
        ISI=ISI+1
        IF (     (ABS(AEXTF%TP(KX)%NUIO-YNA) > YTINY
     1                                .AND. AEXTF%TP(KX)%NUIO  > YTINY)
     2      .OR. (ABS(AEXTF%TP(KX)%KAPPA-YNA) > YTINY
     3                         .AND. AEXTF%TP(KX)%KAPPA > YTINY) ) THEN
          SEXTF%ISWET(ISI-ISAERT)%ISN=ISI
        ENDIF
      ENDDO
      ENDDO
      ISX=0
      DO IS=1,AINTF%ISEC
        ISI=ISI+1
        IF ( IOKI(IS) /= 0 ) THEN
          ISX=ISX+1
          SINTF%ISWET(ISX)%ISN=ISI
        ENDIF
      ENDDO
      IF ( ALLOCATED(IOKI) ) THEN
        DEALLOCATE(IOKI)
      ENDIF
C
C-----------------------------------------------------------------------
C     * INDEX RANGES FOR MAIN AEROSOL TRACER ARRAY.
C
      IF ( ISAEXT > 0 ) THEN
        INSEX=SEXTF%ISAER(1)%ISN
        INFEX=SEXTF%ISAER(ISAEXT)%ISN
        IMSEX=SEXTF%ISAER(1)%ISM
        IMFEX=SEXTF%ISAER(ISAEXT)%ISM
      ENDIF
      IF ( ISAINT > 0 ) THEN
        INSIN=SINTF%ISAER(1)%ISN
        INFIN=SINTF%ISAER(ISAINT)%ISN
      ENDIF
C
C-----------------------------------------------------------------------
C     * TOTAL NUMBER OF AEROSOL TRACERS FOR PAM.
C
      NTRACS=ISAERT+ISAEXT+ISAINT
C
C     * TRACER INDICES FOR GASES.
C
      JGS6=NTRACS+1
      JGSP=NTRACS+2
      JSO2=NTRACS+3
      JHPO=NTRACS+4
      NGAS=4
C
C     * TOTAL NUMBER OF AEROSOL + GAS TRACERS.
C
      NTRACT=NTRACS+NGAS
C
C-----------------------------------------------------------------------
C     * ACCESS AND SAVE TABULATED DATA FOR PLA TRANSFORMATIONS FOR
C     * ARBITRARY NUMBER OF DIFFERENT TABLES. NEW TABLES CAN BE ADDED
C     * BY CREATING AND CALLING A CORRESPONDING SUBROUTINE. THE TOTAL
C     * NUMBER OF TABLES (NTAB) NEEDS TO BE CONSISTENT WITH THE NUMBER
C     * OF SUBROUTINE CALLS IN THIS SECTION. CORRECT NTAB, IF NECESSARY.
C
      ALLOCATE(TBLT(NTAB))
      YTHR1T=YNA
      YTHR2T=YNA
      ICNT=0
      CALL SDTBL0(ICNT,YTHR1T,YTHR2T,NTAB)
      CALL SDTBL1(ICNT,YTHR1T,YTHR2T,NTAB)
      CALL SDTBL2(ICNT,YTHR1T,YTHR2T,NTAB)
      CALL SDTBL3(ICNT,YTHR1T,YTHR2T,NTAB)
      IF ( ICNT /= NTAB ) CALL XIT ('SDCONF',-4)
C
C     * DETERMINE ACCURACY TO PREVENT FLOATING POINT OVER/UNDERFLOW
C     * IN CALCULATIONS INVOLVING ERF().
C
      AINCR=0.05
      AX=0.
      YTHR1=YNA
      DO IND=1,1000
        AX=AX+AINCR
        AY=                                                             !PROC-DEPEND
     1     ERF(AX)
        IF ( ABS(AY-1.) <= EPSILON(AY) .AND. ABS(YTHR1-YNA) <= YTINY
     1                                                          ) THEN
          YTHR1=AX-AINCR
        ENDIF
      ENDDO
C
C     * DETERMINE ACCURACY TO PREVENT FLOATING POINT OVER/UNDERFLOW
C     * IN CALCULATIONS INVOLVING ERFI().THE FIRST CHECK PREVENTS
C     * FLOATING POINT OVERFLOW IN CALCULATION OF EXP(ARG**2) IN ERFI(),
C     * THE SECOND FLOATING POINT OVERFLOW IN APPLICATIONS OF ERFI().
C     * NOTE THAT THE FIRST CHECK IS SPECIFIC TO THE METHOD THAT IS USED
C     * TO NUMERICALLY DETERMINE ERFI().
C
C      AX=0.
C      YTHR2=YNA
C      DO IND=1,1000
C        AX=AX+AINCR
C        IF ( AX**2 >= 88.7228 .AND. ABS(YTHR2-YNA) <= YTINY ) THEN
C          YTHR2=AX-AINCR
C        ENDIF
C        AY=ERFI(AX)
C        IF ( ABS(AY)**2 >= HUGE(AY) .AND. ABS(YTHR2-YNA) <= YTINY ) THEN
C          YTHR2=AX-AINCR
C        ENDIF
C      ENDDO
C
C      * USE THE FOLLOWING INSTEAD IF ERFI() IS NOT USED...
C
       YTHR2=YTHR2T
C
C     * COMPARE TO MAXINUM ACCURACY IN TABLES AND EXIT IF ACCURACY
C     * OF CALCULATIONS IN THE CURRENT CODE IS NOT SUFFICIENT.
C
      IF ( ABS(YTHR1-YTHR1T) > YPREC .OR. ABS(YTHR2-YTHR2T) > YPREC
     1                                                          ) THEN
        CALL XIT('SDCONF',-5)
      ENDIF
C
C-----------------------------------------------------------------------
C     * FIND THE TABLE RESULT THAT CORRESPONDS TO (OR MATCHES CLOSELY) THE
C     * REQUESTED SECTION WIDTHS.
C
      DO KX=1,KEXT
        IF ( ABS(AEXTF%TP(KX)%DPST-YNA) > YTINY ) THEN
          ADST=YLARGE
          DO NT=1,NTAB
            ADSTT=ABS(AEXTF%TP(KX)%DPST-TBLT(NT)%DPSTAR0)
            IF ( ADSTT < ADST ) THEN
              ADST=ADSTT
              AEXTF%TP(KX)%NTBL=NT
            ENDIF
          ENDDO
        ELSE
          AEXTF%TP(KX)%NTBL=1
        ENDIF
      ENDDO
      IF ( KINT > 0 ) THEN
        IF ( ABS(AINTF%DPST-YNA) > YTINY ) THEN
          ADST=YLARGE
          DO NT=1,NTAB
            ADSTT=ABS(AINTF%DPST-TBLT(NT)%DPSTAR0)
            IF ( ADSTT < ADST ) THEN
              ADST=ADSTT
              AINTF%NTBL=NT
            ENDIF
          ENDDO
        ELSE
          AINTF%NTBL=1
        ENDIF
      ENDIF
      DO KX=1,KEXT
        NT=AEXTF%TP(KX)%NTBL
        AEXTF%TP(KX)%IDRB=TBLT(NT)%IDRM
        AEXTF%TP(KX)%DPSTAR=TBLT(NT)%DPSTAR0
      ENDDO
      IF ( KINT /= 0 ) THEN
        NT=AINTF%NTBL
        AINTF%IDRB=TBLT(NT)%IDRM
        AINTF%DPSTAR=TBLT(NT)%DPSTAR0
      ENDIF
C
C     * CHECK IF SECTION WIDTH IS MULTIPLE OF SECTION WITDTH
C     * CORRESPONDING TO DOUBLING OF PARTICLE VOLUME. THIS IS
C     * REQUIRED FOR COAGULATION CALCULATIONS AT PRESENT. THE FOLLOWING
C     * CAN BE REMOVED IF COAGULATION IS NOT ACCOUNTED FOR IN THE MODEL.
C
      IF ( KINT /= 0 .AND. KCOAG ) KCOAG=.TRUE.
      IF ( KCOAG ) THEN
        COAGP%DPSTAR=LOG(2.)/3.
        IF ( KINT /= 0 ) THEN
          COAGP%ISEC=NINT(AINTF%DPSTAR/COAGP%DPSTAR)
          REST=AINTF%DPSTAR-COAGP%ISEC*COAGP%DPSTAR
          IF ( ABS(REST) > YSECS*COAGP%DPSTAR ) THEN
            CALL XIT('SDCONF',-6)
          ENDIF
        ENDIF
        ISFINT =ISAINT*COAGP%ISEC
        ISFINTB=ISFINT+1
        ISFINTM=ISFINT-1
        RISFINT=REAL(ISFINT)
        ISFTRI =NINT(RISFINT*(RISFINT+1.)/2.)
        ISFTRIM=NINT(RISFINT*(RISFINT-1.)/2.)
C
C       * READ FOR COAGULATION COEFFICIENT.
C
        READ(NUCOA,'(4(1X,I3))') IDB,IDC,IDA,IDD
        ALLOCATE(CKER(IDB,IDC,IDA,IDD))
        ALLOCATE(CPRE(IDD))
        ALLOCATE(CTEM(IDA))
        ALLOCATE(CPHI(IDB))
        DO I4=1,IDD
        DO I3=1,IDA
        DO I2=1,IDC
        DO I1=1,IDB
          READ(NUCOA,'(1X,E12.6)') CKER(I1,I2,I3,I4)
        ENDDO
        ENDDO
        ENDDO
        ENDDO
        DO I4=1,IDD
          READ(NUCOA,'(1X,E12.6)') CPRE(I4)
        ENDDO
        DO I3=1,IDA
          READ(NUCOA,'(1X,E12.6)') CTEM(I3)
        ENDDO
        DO I1=1,IDB
          READ(NUCOA,'(1X,E12.6)') CPHI(I1)
        ENDDO
      ELSE
        COAGP%DPSTAR=YNA
        COAGP%ISEC=INA
      ENDIF
C
C-----------------------------------------------------------------------
C     * ALLOCATE AND INITIALIZE WORK ARRAYS FOR TABULATED PLA DATA.
C
      DO KX=1,KEXT
        ALLOCATE (AEXTF%TP(KX)%FLG  (AEXTF%TP(KX)%ISEC
     1                                             ,AEXTF%TP(KX)%IDRB))
        ALLOCATE (AEXTF%TP(KX)%PSIB (AEXTF%TP(KX)%ISEC
     1                                             ,AEXTF%TP(KX)%IDRB))
        ALLOCATE (AEXTF%TP(KX)%PHIB (AEXTF%TP(KX)%ISEC
     1                                             ,AEXTF%TP(KX)%IDRB))
        ALLOCATE (AEXTF%TP(KX)%DPHIB(AEXTF%TP(KX)%ISEC
     1                                             ,AEXTF%TP(KX)%IDRB))
        DO IS=1,AEXTF%TP(KX)%ISEC
        DO IR=1,AEXTF%TP(KX)%IDRB
          AEXTF%TP(KX)%FLG(IS,IR)     =.FALSE.
          AEXTF%TP(KX)%PSIB(IS,IR)%VL =YNA
          AEXTF%TP(KX)%PSIB(IS,IR)%VR =YNA
          AEXTF%TP(KX)%PHIB(IS,IR)%VL =YNA
          AEXTF%TP(KX)%PHIB(IS,IR)%VR =YNA
          AEXTF%TP(KX)%DPHIB(IS,IR)%VL=YNA
          AEXTF%TP(KX)%DPHIB(IS,IR)%VR=YNA
        ENDDO
        ENDDO
      ENDDO
      IF ( KINT /= 0 ) THEN
        ALLOCATE (AINTF%FLG  (AINTF%ISEC,AINTF%IDRB))
        ALLOCATE (AINTF%PSIB (AINTF%ISEC,AINTF%IDRB))
        ALLOCATE (AINTF%PHIB (AINTF%ISEC,AINTF%IDRB))
        ALLOCATE (AINTF%DPHIB(AINTF%ISEC,AINTF%IDRB))
        DO IS=1,AINTF%ISEC
        DO IR=1,AINTF%IDRB
          AINTF%FLG(IS,IR)     =.FALSE.
          AINTF%PSIB(IS,IR)%VL =YNA
          AINTF%PSIB(IS,IR)%VR =YNA
          AINTF%PHIB(IS,IR)%VL =YNA
          AINTF%PHIB(IS,IR)%VR =YNA
          AINTF%DPHIB(IS,IR)%VL=YNA
          AINTF%DPHIB(IS,IR)%VR=YNA
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * SIZES AND BOUNDARIES OF SECTIONS.
C
C     * ALLOCATE SIZE ARRAYS.
C
      DO KX=1,KEXT
        ISECT=AEXTF%TP(KX)%ISEC
        ALLOCATE(AEXTF%TP(KX)%PHI(ISECT))
        ALLOCATE(AEXTF%TP(KX)%DRYR(ISECT))
        ALLOCATE(AEXTF%TP(KX)%DRYRC(ISECT))
      ENDDO
      IF ( KINT > 0 ) THEN
        ISECT=AINTF%ISEC
        ALLOCATE(AINTF%PHI(ISECT))
        ALLOCATE(AINTF%DRYR(ISECT))
        ALLOCATE(AINTF%DRYRC(ISECT))
      ENDIF
C
C     * ASSIGN VALUES.
C
      DO KX=1,KEXT
        APHIB=LOG(AEXTF%TP(KX)%RADB/R0)
        DPSTART=AEXTF%TP(KX)%DPSTAR
        ISECT=AEXTF%TP(KX)%ISEC
        APHIE=APHIB+REAL(ISECT)*DPSTART
        AEXTF%TP(KX)%RADE=R0*EXP(APHIE)
        AEXTF%TP(KX)%PHI(1)%VL=APHIB
        AEXTF%TP(KX)%PHI(1)%VR=APHIB+DPSTART
        DO IS=2,ISECT
          AEXTF%TP(KX)%PHI(IS)%VL=AEXTF%TP(KX)%PHI(IS-1)%VR
          AEXTF%TP(KX)%PHI(IS)%VR=AEXTF%TP(KX)%PHI(IS-1)%VR+DPSTART
        ENDDO
        DO IS=1,ISECT
          AEXTF%TP(KX)%DRYR(IS)%VL=R0*EXP(AEXTF%TP(KX)%PHI(IS)%VL)
          AEXTF%TP(KX)%DRYR(IS)%VR=R0*EXP(AEXTF%TP(KX)%PHI(IS)%VR)
          AEXTF%TP(KX)%DRYRC(IS)=R0*EXP(AEXTF%TP(KX)%PHI(IS)%VL
     1                          +.5*DPSTART)
        ENDDO
      ENDDO
      IF ( KINT > 0 ) THEN
        APHIB=LOG(AINTF%RADB/R0)
        DPSTART=AINTF%DPSTAR
        ISECT=AINTF%ISEC
        APHIE=APHIB+REAL(ISECT)*DPSTART
        AINTF%RADE=R0*EXP(APHIE)
        AINTF%PHI(1)%VL=APHIB
        AINTF%PHI(1)%VR=APHIB+DPSTART
        DO IS=2,ISECT
          AINTF%PHI(IS)%VL=AINTF%PHI(IS-1)%VR
          AINTF%PHI(IS)%VR=AINTF%PHI(IS-1)%VR+DPSTART
        ENDDO
        DO IS=1,ISECT
          AINTF%DRYR(IS)%VL=R0*EXP(AINTF%PHI(IS)%VL)
          AINTF%DRYR(IS)%VR=R0*EXP(AINTF%PHI(IS)%VR)
          AINTF%DRYRC(IS)=R0*EXP(AINTF%PHI(IS)%VL+.5*DPSTART)
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * ALLOCATE MEMORY FOR PLA SECTION SIZE PARAMETER ARRAYS.
C
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHISS(ISAEXT))
        ALLOCATE(PEDPHIS(ISAEXT))
        ALLOCATE(PEDRYR (ISAEXT))
        ALLOCATE(PEDRYRC(ISAEXT))
        ALLOCATE(PEISMIN(ISAEXT))
        ALLOCATE(PEISMAX(ISAEXT))
        ALLOCATE(PEISMNK(KEXT))
        ALLOCATE(PEISMXK(KEXT))
      ENDIF
      IF ( ISAEXTB > 0 ) THEN
        ALLOCATE(PEDRYRB(ISAEXTB))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHISS(ISAINT))
        ALLOCATE(PIDPHIS(ISAINT))
        ALLOCATE(PIDRYR (ISAINT))
        ALLOCATE(PIDRYRC(ISAINT))
        ALLOCATE(PIISMIN(ISAINT))
        ALLOCATE(PIISMAX(ISAINT))
      ENDIF
      IF ( ISAINTB > 0 ) THEN
        ALLOCATE(PIDRYRB(ISAINTB))
      ENDIF
C
C-----------------------------------------------------------------------
C     * BOUNDARIES AND SECTION WIDTHS FOR EXTERNALLY AND INTERNALLY
C     * MIXED AEROSOL TYPES.
C
      KXOLD=INA
      ISMIN=1
      DO IS=1,ISAEXT
        ISI=SEXTF%ISAER(IS)%ISI
        KX=SEXTF%ISAER(IS)%ITYP
        PEDPHIS(IS)=AEXTF%TP(KX)%DPSTAR
        PEPHISS(IS)=AEXTF%TP(KX)%PHI(ISI)%VL
        PEDRYR(IS)%VL=AEXTF%TP(KX)%DRYR(ISI)%VL
        PEDRYR(IS)%VR=AEXTF%TP(KX)%DRYR(ISI)%VR
        PEDRYRC(IS)=AEXTF%TP(KX)%DRYRC(ISI)
C
        IF ( KX /= KXOLD .AND. KXOLD /= INA ) THEN
          ISMAX=IS-1
          PEISMAX(ISMIN:ISMAX)=ISMAX
          PEISMIN(ISMIN:ISMAX)=ISMIN
          PEISMXK(KXOLD)=ISMAX
          PEISMNK(KXOLD)=ISMIN
          ISMIN=IS
        ENDIF
        KXOLD=KX
      ENDDO
      IF ( ISAEXT > 0 ) THEN
        KX=SEXTF%ISAER(ISAEXT)%ITYP
        ISMAX=ISAEXT
        PEISMAX(ISMIN:ISMAX)=ISMAX
        PEISMIN(ISMIN:ISMAX)=ISMIN
        PEISMXK(KX)=ISMAX
        PEISMNK(KX)=ISMIN
      ENDIF
      DO IS=1,ISAINT
        ISI=SINTF%ISAER(IS)%ISI
        PIDPHIS(IS)=AINTF%DPSTAR
        PIPHISS(IS)=AINTF%PHI(ISI)%VL
        PIDRYR(IS)%VL=AINTF%DRYR(ISI)%VL
        PIDRYR(IS)%VR=AINTF%DRYR(ISI)%VR
        PIDRYRC(IS)=AINTF%DRYRC(ISI)
        PIISMIN(IS)=1
        PIISMAX(IS)=ISAINT
      ENDDO
C
C     * DRY PARTICLE SIZES AT SECTION BOUNDARIES FOR EXTERNALLY
C     * MIXED AEROSOL TYPES.
C
      IF ( ISAEXTB > 0 ) THEN
        ISC=0
        ISX=0
        DO IS=1,ISAEXT-1
          KX=SEXTF%ISAER(IS)%ITYP
          KXP=SEXTF%ISAER(IS+1)%ITYP
          ISC=ISC+1
          ISX=ISX+1
          PEDRYRB(ISC)=PEDRYR(ISX)%VL
          IF ( KXP /= KX ) THEN
            ISC=ISC+1
            PEDRYRB(ISC)=PEDRYR(ISX)%VR
          ENDIF
        ENDDO
        ISC=ISC+1
        ISX=ISX+1
        PEDRYRB(ISC)=PEDRYR(ISX)%VL
        ISC=ISC+1
        PEDRYRB(ISC)=PEDRYR(ISX)%VR
      ENDIF
C
C     * DRY PARTICLE SIZES AT SECTION BOUNDARIES FOR INTERNALLY
C     * MIXED AEROSOL TYPE.
C
      IF ( ISAINTB > 0 ) THEN
        ISC=0
        ISX=0
        DO IS=1,ISAINT-1
          ISC=ISC+1
          ISX=ISX+1
          PIDRYRB(ISC)=PIDRYR(ISX)%VL
        ENDDO
        ISC=ISC+1
        ISX=ISX+1
        PIDRYRB(ISC)=PIDRYR(ISX)%VL
        ISC=ISC+1
        PIDRYRB(ISC)=PIDRYR(ISX)%VR
      ENDIF
C
C-----------------------------------------------------------------------
C     * SEARCH FOR NEAREST VALUE OF PSI RELATIVE TO THE REFERENCE
C     * (MASTER-PSI) FROM THE INPUT THAT IS NOT ASSOCIATED WITH ANY
C     * UNDEFINED VALUE OF PHI FOR GIVEN RATIO RAT IN THE TABLE. NO
C     * RESULT IS RETURNED IN CASE ONLY UNDEFINED VALUE OF PHI EXISTS
C     * IN THE TABLE. IN THAT CASE, A DELTA-FUNCTION WILL BE USED FOR
C     * THE SIZE DISTRIBUTION IN OTHER PARTS OF THE CODE.
C
      DO ISI=1,ISAEXT
        KX=SEXTF%ISAER(ISI)%ITYP
        IS=SEXTF%ISAER(ISI)%ISI
        NT=AEXTF%TP(KX)%NTBL
        IF ( AEXTF%TP(KX)%PSIM(IS) < YLARGES ) THEN
          IF ( AEXTF%TP(KX)%PSIM(IS) > YTINY ) THEN
C
C           * DETERMINE INDEX OF NEAREST POINT.
C
            IDPR=INA
            ADIST=YLARGE
            DO IP=1,TBLT(NT)%IDP
              ADTMP=ABS(TBLT(NT)%PSIP(IP)-AEXTF%TP(KX)%PSIM(IS))
              IF ( ADTMP < ADIST ) THEN
                ADIST=ADTMP
                IDPR=IP
              ENDIF
            ENDDO
C
C           * CHECK WHETHER THE RANGE OF PSI IS SUFFICIENT.
C
            IF ( IDPR == INA  ) THEN
              CALL XIT ('SDCONF',-7)
            ENDIF
            IF ( (IDPR == 1
     1      .AND. (TBLT(NT)%PSIP(IDPR)-AEXTF%TP(KX)%PSIM(IS)) > YTINY )
     2        .OR. (IDPR == TBLT(NT)%IDP
     3      .AND. (TBLT(NT)%PSIP(IDPR)-AEXTF%TP(KX)%PSIM(IS)) <-YTINY )
     4                                                           ) THEN
              PSIT=TBLT(NT)%PSIP(IDPR)
              IF ( MYNODE.EQ.0 ) THEN
                CALL WRN('SDCONF',-2)
                WRITE(6,'(A22,A12,1X,I3,1X,F5.2,1X,F5.2)')
     1            '  TYPE,IS,PSIM,PSIP = ',AEXTF%TP(KX)%NAME(1:12),IS,
     2                                     AEXTF%TP(KX)%PSIM(IS),PSIT
              ENDIF
            ENDIF
          ELSE
C
C           * DETERMINE INDEX OF NEAREST POINT.
C
            IDPR=INA
            ADIST=YLARGE
            DO IP=1,TBLT(NT)%IDP
              ADTMP=ABS(TBLT(NT)%PSIN(IP)-AEXTF%TP(KX)%PSIM(IS))
              IF ( ADTMP < ADIST ) THEN
                ADIST=ADTMP
                IDPR=IP
              ENDIF
            ENDDO
C
C           * CHECK WHETHER THE RANGE OF PSI IS SUFFICIENT.
C
            IF ( IDPR == INA  ) THEN
              CALL XIT ('SDCONF',-8)
            ENDIF
            IF ( (IDPR == 1
     1       .AND. (TBLT(NT)%PSIN(IDPR)-AEXTF%TP(KX)%PSIM(IS)) < YTINY)
     2        .OR. (IDPR == TBLT(NT)%IDP
     3       .AND. (TBLT(NT)%PSIN(IDPR)-AEXTF%TP(KX)%PSIM(IS)) >-YTINY)
     4                                                           ) THEN
              PSIT=TBLT(NT)%PSIN(IDPR)
              IF ( MYNODE.EQ.0 ) THEN
                CALL WRN('SDCONF',-3)
                WRITE(6,'(A22,A12,1X,I3,1X,F5.2,1X,F5.2)')
     1            '  TYPE,IS,PSIM,PSIN = ',AEXTF%TP(KX)%NAME(1:12),IS,
     2                                     AEXTF%TP(KX)%PSIM(IS),PSIT
              ENDIF
            ENDIF
          ENDIF
C
C         * FIRST SEARCH IN DIRECTION OF PSI > PSIM.
C
          IF ( AEXTF%TP(KX)%PSIM(IS) > YTINY ) THEN
            DO IR=1,TBLT(NT)%IDRM
            DO IDPRX=IDPR,TBLT(NT)%IDP
              IF (
     1              NINT(TBLT(NT)%PHIP(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIP(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AEXTF%TP(KX)%FLG(IS,IR)                 ) THEN
                AEXTF%TP(KX)%PSIB(IS,IR)%VL=TBLT(NT)%PSIP(IDPRX)
                AEXTF%TP(KX)%PSIB(IS,IR)%VR=TBLT(NT)%PSIP(IDPRX)
                AEXTF%TP(KX)%PHIB(IS,IR)%VL=TBLT(NT)%PHIP(IDPRX,IR  )
                AEXTF%TP(KX)%PHIB(IS,IR)%VR=TBLT(NT)%PHIP(IDPRX,IR+1)
                AEXTF%TP(KX)%DPHIB(IS,IR)%VL=
     1                                        TBLT(NT)%DPHIP(IDPRX,IR  )
                AEXTF%TP(KX)%DPHIB(IS,IR)%VR=
     1                                        TBLT(NT)%DPHIP(IDPRX,IR+1)
                AEXTF%TP(KX)%FLG(IS,IR)=.TRUE.
              ENDIF
            ENDDO
            ENDDO
          ELSE
            DO IR=1,TBLT(NT)%IDRM
            DO IDPRX=IDPR,TBLT(NT)%IDP
              IF (
     1              NINT(TBLT(NT)%PHIN(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIN(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AEXTF%TP(KX)%FLG(IS,IR)                 ) THEN
                AEXTF%TP(KX)%PSIB(IS,IR)%VL=TBLT(NT)%PSIN(IDPRX)
                AEXTF%TP(KX)%PSIB(IS,IR)%VR=TBLT(NT)%PSIN(IDPRX)
                AEXTF%TP(KX)%PHIB(IS,IR)%VL=TBLT(NT)%PHIN(IDPRX,IR  )
                AEXTF%TP(KX)%PHIB(IS,IR)%VR=TBLT(NT)%PHIN(IDPRX,IR+1)
                AEXTF%TP(KX)%DPHIB(IS,IR)%VL=
     1                                        TBLT(NT)%DPHIN(IDPRX,IR  )
                AEXTF%TP(KX)%DPHIB(IS,IR)%VR=
     1                                        TBLT(NT)%DPHIN(IDPRX,IR+1)
                AEXTF%TP(KX)%FLG(IS,IR)=.TRUE.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
C
C         * THEN SEARCH IN DIRECTION OF PSI < PSIM, IF FIRST SEARCH
C         * UNSUCCESSFUL.
C
          IF ( AEXTF%TP(KX)%PSIM(IS) > YTINY ) THEN
            DO IR=1,TBLT(NT)%IDRM
            DO IDPRX=IDPR-1,1,-1
              IF (
     1              NINT(TBLT(NT)%PHIP(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIP(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AEXTF%TP(KX)%FLG(IS,IR)                 ) THEN
                AEXTF%TP(KX)%PSIB(IS,IR)%VL=TBLT(NT)%PSIP(IDPRX)
                AEXTF%TP(KX)%PSIB(IS,IR)%VR=TBLT(NT)%PSIP(IDPRX)
                AEXTF%TP(KX)%PHIB(IS,IR)%VL=TBLT(NT)%PHIP(IDPRX,IR  )
                AEXTF%TP(KX)%PHIB(IS,IR)%VR=TBLT(NT)%PHIP(IDPRX,IR+1)
                AEXTF%TP(KX)%DPHIB(IS,IR)%VL=
     1                                        TBLT(NT)%DPHIP(IDPRX,IR  )
                AEXTF%TP(KX)%DPHIB(IS,IR)%VR=
     1                                        TBLT(NT)%DPHIP(IDPRX,IR+1)
                AEXTF%TP(KX)%FLG(IS,IR)=.TRUE.
              ENDIF
            ENDDO
            ENDDO
          ELSE
            DO IR=1,TBLT(NT)%IDRM
            DO IDPRX=IDPR-1,1,-1
              IF (
     1              NINT(TBLT(NT)%PHIN(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIN(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AEXTF%TP(KX)%FLG(IS,IR)                 ) THEN
                AEXTF%TP(KX)%PSIB(IS,IR)%VL=TBLT(NT)%PSIN(IDPRX)
                AEXTF%TP(KX)%PSIB(IS,IR)%VR=TBLT(NT)%PSIN(IDPRX)
                AEXTF%TP(KX)%PHIB(IS,IR)%VL=TBLT(NT)%PHIN(IDPRX,IR  )
                AEXTF%TP(KX)%PHIB(IS,IR)%VR=TBLT(NT)%PHIN(IDPRX,IR+1)
                AEXTF%TP(KX)%DPHIB(IS,IR)%VL=
     1                                        TBLT(NT)%DPHIN(IDPRX,IR  )
                AEXTF%TP(KX)%DPHIB(IS,IR)%VR=
     1                                        TBLT(NT)%DPHIN(IDPRX,IR+1)
                AEXTF%TP(KX)%FLG(IS,IR)=.TRUE.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
      IF ( KINT > 0 ) THEN
        NT=AINTF%NTBL
        DO ISI=1,ISAINT
          IS=SINTF%ISAER(ISI)%ISI
          IF ( AINTF%PSIM(IS) < YLARGES ) THEN
            IF ( AINTF%PSIM(IS) > YTINY ) THEN
C
C             * DETERMINE INDEX OF NEAREST POINT.
C
              IDPR=INA
              ADIST=YLARGE
              DO IP=1,TBLT(NT)%IDP
                ADTMP=ABS(TBLT(NT)%PSIP(IP)-AINTF%PSIM(IS))
                IF ( ADTMP < ADIST ) THEN
                  ADIST=ADTMP
                  IDPR=IP
                ENDIF
              ENDDO
C
C             * CHECK WHETHER THE RANGE OF PSI IS SUFFICIENT.
C
              IF ( IDPR == INA  ) THEN
                CALL XIT ('SDCONF',-9)
              ENDIF
              IF ( (IDPR == 1
     1          .AND. (TBLT(NT)%PSIP(IDPR)-AINTF%PSIM(IS)) >  YTINY)
     2        .OR. (IDPR == TBLT(NT)%IDP
     3          .AND. (TBLT(NT)%PSIP(IDPR)-AINTF%PSIM(IS)) < -YTINY)
     4                                                           ) THEN
                PSIT=TBLT(NT)%PSIP(IDPR)
                IF ( MYNODE.EQ.0 ) THEN
                  CALL WRN('SDCONF',-4)
                  WRITE(6,'(A22,A12,1X,I3,1X,F5.2,1X,F5.2)')
     1              '  TYPE,IS,PSIM,PSIP = ','INTERNAL MIX',IS,
     2                                       AINTF%PSIM(IS),PSIT
                ENDIF
              ENDIF
            ELSE
C
C             * DETERMINE INDEX OF NEAREST POINT.
C
              IDPR=INA
              ADIST=YLARGE
              DO IP=1,TBLT(NT)%IDP
                ADTMP=ABS(TBLT(NT)%PSIN(IP)-AINTF%PSIM(IS))
                IF ( ADTMP < ADIST ) THEN
                  ADIST=ADTMP
                  IDPR=IP
                ENDIF
              ENDDO
C
C             * CHECK WHETHER THE RANGE OF PSI IS SUFFICIENT.
C
              IF ( IDPR == INA  ) THEN
                CALL XIT ('SDCONF',-10)
              ENDIF
              IF ( (IDPR == 1
     1          .AND. (TBLT(NT)%PSIN(IDPR)-AINTF%PSIM(IS)) <  YTINY)
     2        .OR. (IDPR == TBLT(NT)%IDP
     3          .AND. (TBLT(NT)%PSIN(IDPR)-AINTF%PSIM(IS)) > -YTINY)
     4                                                           ) THEN
                PSIT=TBLT(NT)%PSIN(IDPR)
                IF ( MYNODE.EQ.0 ) THEN
                  CALL WRN('SDCONF',-5)
                  WRITE(6,'(A22,A12,1X,I3,1X,F5.2,1X,F5.2)')
     1              '  TYPE,IS,PSIM,PSIN = ','INTERNAL MIX' ,IS,
     2                                       AINTF%PSIM(IS),PSIT
                ENDIF
              ENDIF
            ENDIF
C
C           * FIRST SEARCH IN DIRECTION OF PSI > PSIM.
C
            IF ( AINTF%PSIM(IS) > YTINY ) THEN

              DO IR=1,TBLT(NT)%IDRM
              DO IDPRX=IDPR,TBLT(NT)%IDP
                IF (
     1              NINT(TBLT(NT)%PHIP(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIP(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AINTF%FLG(IS,IR)                        ) THEN
                  AINTF%PSIB(IS,IR)%VL=TBLT(NT)%PSIP(IDPRX)
                  AINTF%PSIB(IS,IR)%VR=TBLT(NT)%PSIP(IDPRX)
                  AINTF%PHIB(IS,IR)%VL=TBLT(NT)%PHIP(IDPRX,IR  )
                  AINTF%PHIB(IS,IR)%VR=TBLT(NT)%PHIP(IDPRX,IR+1)
                  AINTF%DPHIB(IS,IR)%VL=TBLT(NT)%DPHIP(IDPRX,IR  )
                  AINTF%DPHIB(IS,IR)%VR=TBLT(NT)%DPHIP(IDPRX,IR+1)
                  AINTF%FLG(IS,IR)=.TRUE.
                ENDIF
              ENDDO
              ENDDO
            ELSE
              DO IR=1,TBLT(NT)%IDRM
              DO IDPRX=IDPR,TBLT(NT)%IDP
                IF (
     1              NINT(TBLT(NT)%PHIN(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIN(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AINTF%FLG(IS,IR)                        ) THEN
                  AINTF%PSIB(IS,IR)%VL=TBLT(NT)%PSIN(IDPRX)
                  AINTF%PSIB(IS,IR)%VR=TBLT(NT)%PSIN(IDPRX)
                  AINTF%PHIB(IS,IR)%VL=TBLT(NT)%PHIN(IDPRX,IR  )
                  AINTF%PHIB(IS,IR)%VR=TBLT(NT)%PHIN(IDPRX,IR+1)
                  AINTF%DPHIB(IS,IR)%VL=TBLT(NT)%DPHIN(IDPRX,IR  )
                  AINTF%DPHIB(IS,IR)%VR=TBLT(NT)%DPHIN(IDPRX,IR+1)
                  AINTF%FLG(IS,IR)=.TRUE.
                ENDIF
              ENDDO
              ENDDO
            ENDIF
C
C           * THEN SEARCH IN DIRECTION OF PSI < PSIM, IF FIRST SEARCH
C           * UNSUCCESSFUL.
C
            IF ( AINTF%PSIM(IS) > YTINY ) THEN
              DO IR=1,TBLT(NT)%IDRM
              DO IDPRX=IDPR-1,1,-1
                IF (
     1              NINT(TBLT(NT)%PHIP(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIP(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AINTF%FLG(IS,IR)                        ) THEN
                  AINTF%PSIB(IS,IR)%VL=TBLT(NT)%PSIP(IDPRX)
                  AINTF%PSIB(IS,IR)%VR=TBLT(NT)%PSIP(IDPRX)
                  AINTF%PHIB(IS,IR)%VL=TBLT(NT)%PHIP(IDPRX,IR  )
                  AINTF%PHIB(IS,IR)%VR=TBLT(NT)%PHIP(IDPRX,IR+1)
                  AINTF%DPHIB(IS,IR)%VL=TBLT(NT)%DPHIP(IDPRX,IR  )
                  AINTF%DPHIB(IS,IR)%VR=TBLT(NT)%DPHIP(IDPRX,IR+1)
                  AINTF%FLG(IS,IR)=.TRUE.
                ENDIF
              ENDDO
              ENDDO
            ELSE
              DO IR=1,TBLT(NT)%IDRM
              DO IDPRX=IDPR-1,1,-1
                IF (
     1              NINT(TBLT(NT)%PHIN(IDPRX,IR  )-TBLT(NT)%YNDEF) /= 0
     2        .AND. NINT(TBLT(NT)%PHIN(IDPRX,IR+1)-TBLT(NT)%YNDEF) /= 0
     3        .AND. .NOT.AINTF%FLG(IS,IR)                        ) THEN
                  AINTF%PSIB(IS,IR)%VL=TBLT(NT)%PSIN(IDPRX)
                  AINTF%PSIB(IS,IR)%VR=TBLT(NT)%PSIN(IDPRX)
                  AINTF%PHIB(IS,IR)%VL=TBLT(NT)%PHIN(IDPRX,IR  )
                  AINTF%PHIB(IS,IR)%VR=TBLT(NT)%PHIN(IDPRX,IR+1)
                  AINTF%DPHIB(IS,IR)%VL=TBLT(NT)%DPHIN(IDPRX,IR  )
                  AINTF%DPHIB(IS,IR)%VR=TBLT(NT)%DPHIN(IDPRX,IR+1)
                  AINTF%FLG(IS,IR)=.TRUE.
                ENDIF
              ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF
C
C     * ALLOCATE ARRAYS FOR PLA TRANFORMATION PARAMETERS AND INITIALIZE.
C
      IDRBM=0
      IF ( ISAEXT > 0 ) THEN
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IDRBM=MAX(IDRBM,AEXTF%TP(KX)%IDRB)
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DO IS=1,ISAINT
          IDRBM=MAX(IDRBM,AINTF%IDRB)
        ENDDO
      ENDIF
      ISATR=MAX(ISAEXT,ISAINT)
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEXT(ISATR))
        DO IS=1,ISATR
          ALLOCATE(PEXT(IS)%FLG  (IDRBM))
          ALLOCATE(PEXT(IS)%PSIB (IDRBM))
          ALLOCATE(PEXT(IS)%PHIB (IDRBM))
          ALLOCATE(PEXT(IS)%DPHIB(IDRBM))
        ENDDO
        DO IS=1,ISATR
          PEXT(IS)%IDRB    =INA
          PEXT(IS)%FLG  (:)=.FALSE.
          PEXT(IS)%PSIB (:)%VL=YNA
          PEXT(IS)%PSIB (:)%VR=YNA
          PEXT(IS)%PHIB (:)%VL=YNA
          PEXT(IS)%PHIB (:)%VR=YNA
          PEXT(IS)%DPHIB(:)%VL=YNA
          PEXT(IS)%DPHIB(:)%VR=YNA
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PINT(ISATR))
        DO IS=1,ISATR
          ALLOCATE(PINT(IS)%FLG  (IDRBM))
          ALLOCATE(PINT(IS)%PSIB (IDRBM))
          ALLOCATE(PINT(IS)%PHIB (IDRBM))
          ALLOCATE(PINT(IS)%DPHIB(IDRBM))
        ENDDO
        DO IS=1,ISATR
          PINT(IS)%IDRB    =INA
          PINT(IS)%FLG  (:)=.FALSE.
          PINT(IS)%PSIB (:)%VL=YNA
          PINT(IS)%PSIB (:)%VR=YNA
          PINT(IS)%PHIB (:)%VL=YNA
          PINT(IS)%PHIB (:)%VR=YNA
          PINT(IS)%DPHIB(:)%VL=YNA
          PINT(IS)%DPHIB(:)%VR=YNA
        ENDDO
      ENDIF
C
C     * COPY RESULTS FOR PLA TRANFORMATION PARAMETERS.
C
      IF ( ISAEXT > 0 ) THEN
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          PEXT(IS)%IDRB=AEXTF%TP(KX)%IDRB
        ENDDO
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          ISI=SEXTF%ISAER(IS)%ISI
          DO IR=1,PEXT(IS)%IDRB
            PEXT(IS)%FLG  (IR)=AEXTF%TP(KX)%FLG  (ISI,IR)
            PEXT(IS)%PSIB (IR)=AEXTF%TP(KX)%PSIB (ISI,IR)
            PEXT(IS)%PHIB (IR)=AEXTF%TP(KX)%PHIB (ISI,IR)
            PEXT(IS)%DPHIB(IR)=AEXTF%TP(KX)%DPHIB(ISI,IR)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DO IS=1,ISAINT
          PINT(IS)%IDRB=AINTF%IDRB
        ENDDO
        DO IS=1,ISAINT
          ISI=SINTF%ISAER(IS)%ISI
          DO IR=1,PINT(IS)%IDRB
            PINT(IS)%FLG  (IR)=AINTF%FLG  (ISI,IR)
            PINT(IS)%PSIB (IR)=AINTF%PSIB (ISI,IR)
            PINT(IS)%PHIB (IR)=AINTF%PHIB (ISI,IR)
            PINT(IS)%DPHIB(IR)=AINTF%DPHIB(ISI,IR)
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * ENSEMBLE OF TEST PARTICLES FOR AEROSOL WATER CONTENT
C     * CALCULATIONS. A LARGER NUMBER OF TEST PARTICLES WILL
C     * BE USED AT SMALL PARTICLE SIZES TO INCREASE THE ACCURACY
C     * FOR THE KELVIN EFFECT.
C
      IF ( KEXT > 0 ) THEN
        ALLOCATE (AEXTFG%SEC(ISAEXT))
        ALLOCATE (RDRYME(NUMTPE,KEXT))
        DO KX=1,KEXT
C
C         * SELECT RANGE OF TABULATED PARTICLE DENSITY DATA CORRESPONDING
C         * TO SIMULATED PARTICLE SIZE SPECTRUM.
C
          ITS=1
          DO IT=1,IDP-1
            IF ( AEXTF%TP(KX)%RADB > RDRY(IT) ) ITS=IT+1
          END DO
          ITE=IDP
          DO IT=IDP,2,-1
            IF ( AEXTF%TP(KX)%RADE < RDRY(IT) ) ITE=IT-1
          END DO
          ITT=ITE-ITS+1
          IF ( ITT < 1 ) CALL XIT('SDCONF',-11)
C
C         * NORMALIZED PARTICLE DENSITY DATA.
C
          FGRWT=0.
          DO IT=ITS,ITE
            FGRWT=FGRWT+FGRW(IT)
          ENDDO
          ALLOCATE (FGRWS(ITT))
          ALLOCATE (RDRYS(ITT))
          ITX=0
          DO IT=ITS,ITE
            ITX=ITX+1
            FGRWS(ITX)=REAL(NUMTPE)*FGRW(IT)/FGRWT
            RDRYS(ITX)=RDRY(IT)
          ENDDO
C
C         * SELECT TEST PARTICLES BASED ON CRITERION OF EQUAL
C         * PARTICLE DENSITIES.
C
          RDRYB=RDRYS(1)
          ITX=0
          FGRWT=FGRWS(1)
          DO IT=2,ITT-1
            FGRWT=FGRWT+FGRWS(IT)
            IF ( FGRWT >= 1. ) THEN
              RDRYE=RDRYS(IT-1)
              ITX=ITX+1
              RDRYME(ITX,KX)=SQRT(RDRYB*RDRYE)
              RDRYB=RDRYS(IT)
              FGRWT=FGRWT-1.
            ENDIF
          ENDDO
          RDRYME(NUMTPE,KX)=SQRT(RDRYB*RDRYS(ITT))
          DEALLOCATE (FGRWS)
          DEALLOCATE (RDRYS)
        ENDDO
        ALLOCATE (INTP(ISAEXT))
        ALLOCATE (RDRYMO(NUMTPE,ISAEXT))
        INTP=0
        DO IS=1,ISAEXT
          ISI=SEXTF%ISAER(IS)%ISI
          KX=SEXTF%ISAER(IS)%ITYP
C
C         * CHECK WHETHER THERE IS AT LEAST ONE TEST PARTICLE
C         * PER PLA SIZE SECTION.
C
          DO IT=1,NUMTPE
            IF (    RDRYME(IT,KX) >= AEXTF%TP(KX)%DRYR(ISI)%VL
     1        .AND. RDRYME(IT,KX) <  AEXTF%TP(KX)%DRYR(ISI)%VR ) THEN
              INTP(IS)=INTP(IS)+1
              RDRYMO(INTP(IS),IS)=RDRYME(IT,KX)
            ENDIF
          ENDDO
C
C         * IF THE METHOD ABOVE DOES NOT PRODUCE ANY TEST
C         * PARTICLES, ADD ONE PARTICLE PER SECTION.
C
          IF ( INTP(IS) == 0 ) THEN
            INTP(IS)=INTP(IS)+1
            RDRYMO(INTP(IS),IS)=SQRT(AEXTF%TP(KX)%DRYR(ISI)%VL
     1                              *AEXTF%TP(KX)%DRYR(ISI)%VR)
          ENDIF
          ALLOCATE (AEXTFG%SEC(IS)%RADT(INTP(IS)))
          AEXTFG%SEC(IS)%NTSTP=INTP(IS)
          DO ITX=1,INTP(IS)
            AEXTFG%SEC(IS)%RADT(ITX)=RDRYMO(ITX,IS)
          ENDDO
        ENDDO
C
C       * DEALLOCATION OF WORK ARRAYS.
C
        DEALLOCATE (RDRYME)
        DEALLOCATE (INTP)
        DEALLOCATE (RDRYMO)
      ENDIF
      IF ( KINT > 0 ) THEN
        ALLOCATE(AINTFG%SEC(ISAINT))
C
C       * SELECT RANGE OF TABULATED PARTICLE DENSITY DATA CORRESPONDING
C       * TO SIMULATED PARTICLE SIZE SPECTRUM.
C
        ITS=1
        DO IT=1,IDP-1
          IF ( AINTF%RADB > RDRY(IT) ) ITS=IT+1
        END DO
        ITE=IDP
        DO IT=IDP,2,-1
          IF ( AINTF%RADE < RDRY(IT) ) ITE=IT-1
        END DO
        ITT=ITE-ITS+1
        IF ( ITT < 1 ) CALL XIT('SDCONF',-12)
C
C       * NORMALIZED PARTICLE DENSITY DATA.
C
        FGRWT=0.
        DO IT=ITS,ITE
          FGRWT=FGRWT+FGRW(IT)
        ENDDO
        ALLOCATE (FGRWS(ITT))
        ALLOCATE (RDRYS(ITT))
        ALLOCATE (RDRYM(NUMTPI))
        ITX=0
        DO IT=ITS,ITE
          ITX=ITX+1
          FGRWS(ITX)=REAL(NUMTPI)*FGRW(IT)/FGRWT
          RDRYS(ITX)=RDRY(IT)
        ENDDO
C
C       * SELECT TEST PARTICLES BASED ON CRITERION OF EQUAL
C       * PARTICLE DENSITIES.
C
        RDRYB=RDRYS(1)
        ITX=0
        FGRWT=FGRWS(1)
        DO IT=2,ITT-1
          FGRWT=FGRWT+FGRWS(IT)
          IF ( FGRWT >= 1. ) THEN
            RDRYE=RDRYS(IT-1)
            ITX=ITX+1
            RDRYM(ITX)=SQRT(RDRYB*RDRYE)
            RDRYB=RDRYS(IT)
            FGRWT=FGRWT-1.
          ENDIF
        ENDDO
        RDRYM(NUMTPI)=SQRT(RDRYB*RDRYS(ITT))
C
C       * CHECK WHETHER THERE IS AT LEAST ONE TEST PARTICLE
C       * PER PLA SIZE SECTION.
C
        ALLOCATE (INTP(ISAINT))
        ALLOCATE (RDRYMO(NUMTPI,ISAINT))
        INTP=0
        DO IS=1,ISAINT
          ISI=SINTF%ISAER(IS)%ISI
          DO IT=1,NUMTPI
            IF (    RDRYM(IT) >= AINTF%DRYR(ISI)%VL
     1        .AND. RDRYM(IT) <  AINTF%DRYR(ISI)%VR ) THEN
              INTP(IS)=INTP(IS)+1
              RDRYMO(INTP(IS),IS)=RDRYM(IT)
            ENDIF
          ENDDO
C
C         * IF THE METHOD ABOVE DOES NOT PRODUCE ANY TEST
C         * PARTICLES, ADD ONE PARTICLE PER SECTION.
C
          IF ( INTP(IS) == 0 ) THEN
            INTP(IS)=INTP(IS)+1
            RDRYMO(INTP(IS),IS)=SQRT(AINTF%DRYR(ISI)%VL
     1                              *AINTF%DRYR(ISI)%VR)
          ENDIF
          ALLOCATE (AINTFG%SEC(IS)%RADT(INTP(IS)))
        ENDDO
        DO IS=1,ISAINT
          AINTFG%SEC(IS)%NTSTP=INTP(IS)
          DO ITX=1,INTP(IS)
            AINTFG%SEC(IS)%RADT(ITX)=RDRYMO(ITX,IS)
          ENDDO
        ENDDO
C
C       * DEALLOCATION OF WORK ARRAYS.
C
        DEALLOCATE (FGRWS)
        DEALLOCATE (RDRYS)
        DEALLOCATE (RDRYM)
        DEALLOCATE (INTP)
        DEALLOCATE (RDRYMO)
      ENDIF
C
C-----------------------------------------------------------------------
C     * DETERMINE INDEX FOR PRE-DETERMINED AEROSOL TYPES. THE INDEX FOR
C     * SULPHATE AEROSOL WILL BE USED TO IDENTIFY THE SULPHATE AEROSOL
C     * IN THE GAS-TO-PARTICLE CONVERSION CALCULATIONS. INDICES WILL
C     * ALSO BE USED IN THE AEROSOL GROWTH CALCULATIONS.
C
      KEXTSO4=0
      DO KX=1,KEXT
        CNAME=AEXTF%TP(KX)%NAME
        IF ( CNAME(1:7) == 'SEASALT'   ) THEN
          KEXTSS =KX
        ENDIF
        IF ( CNAME(1:9) == '(NH4)2SO4' ) THEN
          KEXTSO4=KX
        ENDIF
        IF ( CNAME(1:6) == 'NH4NO3'    ) THEN
          KEXTNO3=KX
        ENDIF
        IF ( CNAME(1:5) == 'NH4CL'     ) THEN
          KEXTCL=KX
        ENDIF
        IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
          KEXTOC =KX
        ENDIF
        IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
          KEXTBC =KX
        ENDIF
        IF ( CNAME(1:7) == 'MINDUST'   ) THEN
          KEXTMD =KX
        ENDIF
      ENDDO
      KINTSO4=0
      DO KX=1,KINT
        CNAME=AINTF%TP(KX)%NAME
        IF ( CNAME(1:7) == 'SEASALT'   ) THEN
          KINTSS =KX
        ENDIF
        IF ( CNAME(1:9) == '(NH4)2SO4' ) THEN
          KINTSO4=KX
        ENDIF
        IF ( CNAME(1:6) == 'NH4NO3'    ) THEN
          KINTNO3=KX
        ENDIF
        IF ( CNAME(1:5) == 'NH4CL'     ) THEN
          KINTCL=KX
        ENDIF
        IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
          KINTOC =KX
        ENDIF
        IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
          KINTBC =KX
        ENDIF
        IF ( CNAME(1:7) == 'MINDUST'   ) THEN
          KINTMD =KX
        ENDIF
      ENDDO
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * SEA SALT AEROSOL.
C
      ISEXTSS=0
      ISINTSS=0
      IF ( KEXTSS > 0 ) ISEXTSS=AEXTF%TP(KEXTSS)%ISEC
      IF ( KINTSS > 0 ) ISINTSS=AINTF%TP(KINTSS)%ISCE
     1                         -AINTF%TP(KINTSS)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE SEA SALT AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * SEA SALT SIZE DISTRIBUTION.
C
      ISSS=INA
      IF ( KINTSS > 0 ) THEN
        IS=AINTF%TP(KINTSS)%ISCB
        ISSS=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTSS)%ISCB+1,AINTF%TP(KINTSS)%ISCE
          ISSST=SINTF%ISAER(IS)%ITYPT
          IF ( ISSST /= ISSS ) THEN
            CALL XIT('SDCONF',-13)
          ELSE
            DO IT=1,ISSST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-14)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        ISSS=ISSS-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTSS > 0 ) THEN
        ALLOCATE(ITSS(ISSS))
        IS=AINTF%TP(KINTSS)%ISCB
        ITT=0
        DO IT=1,ISSS+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTSS ) THEN
            ITT=ITT+1
            ITSS(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF SEA SALT AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTSS > 0 ) THEN
        ALLOCATE(IEXSS(ISEXTSS))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTSS ) THEN
            ISC=ISC+1
            IEXSS(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTSS > 0 ) THEN
        ALLOCATE(IINSS(ISINTSS))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTSS ) THEN
              ISC=ISC+1
              IINSS(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * SULPHATE AEROSOL.
C
      ISEXTSO4=0
      ISINTSO4=0
      IF ( KEXTSO4 > 0 ) ISEXTSO4=AEXTF%TP(KEXTSO4)%ISEC
      IF ( KINTSO4 > 0 ) ISINTSO4=AINTF%TP(KINTSO4)%ISCE
     1                           -AINTF%TP(KINTSO4)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE SULPHATE AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * SULPHATE SIZE DISTRIBUTION.
C
      ISO4S=INA
      IF ( KINTSO4 > 0 ) THEN
        IS=AINTF%TP(KINTSO4)%ISCB
        ISO4S=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTSO4)%ISCB+1,AINTF%TP(KINTSO4)%ISCE
          ISO4ST=SINTF%ISAER(IS)%ITYPT
          IF ( ISO4ST /= ISO4S ) THEN
            CALL XIT('SDCONF',-15)
          ELSE
            DO IT=1,ISO4ST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-16)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        ISO4S=ISO4S-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTSO4 > 0 ) THEN
        ALLOCATE(ITSO4(ISO4S))
        IS=AINTF%TP(KINTSO4)%ISCB
        ITT=0
        DO IT=1,ISO4S+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTSO4 ) THEN
            ITT=ITT+1
            ITSO4(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF SULPHATE AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTSO4 > 0 ) THEN
        ALLOCATE(IEXSO4(ISEXTSO4))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTSO4 ) THEN
            ISC=ISC+1
            IEXSO4(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTSO4 > 0 ) THEN
        ALLOCATE(IINSO4(ISINTSO4))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTSO4 ) THEN
              ISC=ISC+1
              IINSO4(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * NITRATE AEROSOL.
C
      ISEXTNO3=0
      ISINTNO3=0
      IF ( KEXTNO3 > 0 ) ISEXTNO3=AEXTF%TP(KEXTNO3)%ISEC
      IF ( KINTNO3 > 0 ) ISINTNO3=AINTF%TP(KINTNO3)%ISCE
     1                           -AINTF%TP(KINTNO3)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE NITRATE AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * NITRATE SIZE DISTRIBUTION.
C
      INO3S=INA
      IF ( KINTNO3 > 0 ) THEN
        IS=AINTF%TP(KINTNO3)%ISCB
        INO3S=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTNO3)%ISCB+1,AINTF%TP(KINTNO3)%ISCE
          INO3ST=SINTF%ISAER(IS)%ITYPT
          IF ( INO3ST /= INO3S ) THEN
            CALL XIT('SDCONF',-17)
          ELSE
            DO IT=1,INO3ST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-18)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        INO3S=INO3S-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTNO3 > 0 ) THEN
        ALLOCATE(ITNO3(INO3S))
        IS=AINTF%TP(KINTNO3)%ISCB
        ITT=0
        DO IT=1,INO3S+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTNO3 ) THEN
            ITT=ITT+1
            ITNO3(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF NITRATE AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTNO3 > 0 ) THEN
        ALLOCATE(IEXNO3(ISEXTNO3))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTNO3 ) THEN
            ISC=ISC+1
            IEXNO3(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTNO3 > 0 ) THEN
        ALLOCATE(IINNO3(ISINTNO3))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTNO3 ) THEN
              ISC=ISC+1
              IINNO3(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * CHLORIDE AEROSOL.
C
      ISEXTCL=0
      ISINTCL=0
      IF ( KEXTCL > 0 ) ISEXTCL=AEXTF%TP(KEXTCL)%ISEC
      IF ( KINTCL > 0 ) ISINTCL=AINTF%TP(KINTCL)%ISCE
     1                         -AINTF%TP(KINTCL)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE CHLORIDE AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * CHLORIDE SIZE DISTRIBUTION.
C
      ICLS=INA
      IF ( KINTCL > 0 ) THEN
        IS=AINTF%TP(KINTCL)%ISCB
        ICLS=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTCL)%ISCB+1,AINTF%TP(KINTCL)%ISCE
          ICLST=SINTF%ISAER(IS)%ITYPT
          IF ( ICLST /= ICLS ) THEN
            CALL XIT('SDCONF',-19)
          ELSE
            DO IT=1,ICLST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-20)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        ICLS=ICLS-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTCL > 0 ) THEN
        ALLOCATE(ITCL(ICLS))
        IS=AINTF%TP(KINTCL)%ISCB
        ITT=0
        DO IT=1,ICLS+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTCL ) THEN
            ITT=ITT+1
            ITCL(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF CHLORIDE AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTCL > 0 ) THEN
        ALLOCATE(IEXCL(ISEXTCL))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTCL ) THEN
            ISC=ISC+1
            IEXCL(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTCL > 0 ) THEN
        ALLOCATE(IINCL(ISINTCL))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTCL ) THEN
              ISC=ISC+1
              IINCL(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * ORGANIC CARBON AEROSOL.
C
      ISEXTOC=0
      ISINTOC=0
      IF ( KEXTOC > 0 ) ISEXTOC=AEXTF%TP(KEXTOC)%ISEC
      IF ( KINTOC > 0 ) ISINTOC=AINTF%TP(KINTOC)%ISCE
     1                         -AINTF%TP(KINTOC)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE ORGANIC CARBON AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * ORGANIC CARBON SIZE DISTRIBUTION.
C
      IOCS=INA
      IF ( KINTOC > 0 ) THEN
        IS=AINTF%TP(KINTOC)%ISCB
        IOCS=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTOC)%ISCB+1,AINTF%TP(KINTOC)%ISCE
          IOCST=SINTF%ISAER(IS)%ITYPT
          IF ( IOCST /= IOCS ) THEN
            CALL XIT('SDCONF',-21)
          ELSE
            DO IT=1,IOCST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-22)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        IOCS=IOCS-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTOC > 0 ) THEN
        ALLOCATE(ITOC(IOCS))
        IS=AINTF%TP(KINTOC)%ISCB
        ITT=0
        DO IT=1,IOCS+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTOC ) THEN
            ITT=ITT+1
            ITOC(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF ORGANIC CARBON AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTOC > 0 ) THEN
        ALLOCATE(IEXOC(ISEXTOC))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTOC ) THEN
            ISC=ISC+1
            IEXOC(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTOC > 0 ) THEN
        ALLOCATE(IINOC(ISINTOC))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTOC ) THEN
              ISC=ISC+1
              IINOC(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * BLACK CARBON AEROSOL.
C
      ISEXTBC=0
      ISINTBC=0
      IF ( KEXTBC > 0 ) ISEXTBC=AEXTF%TP(KEXTBC)%ISEC
      IF ( KINTBC > 0 ) ISINTBC=AINTF%TP(KINTBC)%ISCE
     1                         -AINTF%TP(KINTBC)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE BLACK CARBON AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * BLACK CARBON SIZE DISTRIBUTION.
C
      IBCS=INA
      IF ( KINTBC > 0 ) THEN
        IS=AINTF%TP(KINTBC)%ISCB
        IBCS=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTBC)%ISCB+1,AINTF%TP(KINTBC)%ISCE
          IBCST=SINTF%ISAER(IS)%ITYPT
          IF ( IBCST /= IBCS ) THEN
            CALL XIT('SDCONF',-23)
          ELSE
            DO IT=1,IBCST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-24)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        IBCS=IBCS-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTBC > 0 ) THEN
        ALLOCATE(ITBC(IBCS))
        IS=AINTF%TP(KINTBC)%ISCB
        ITT=0
        DO IT=1,IBCS+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTBC ) THEN
            ITT=ITT+1
            ITBC(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF BLACK CARBON AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTBC > 0 ) THEN
        ALLOCATE(IEXBC(ISEXTBC))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTBC ) THEN
            ISC=ISC+1
            IEXBC(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTBC > 0 ) THEN
        ALLOCATE(IINBC(ISINTBC))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTBC ) THEN
              ISC=ISC+1
              IINBC(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * NUMBER OF SECTIONS FOR EXTERNALLY RESP. INTERNALLY MIXED
C     * MIN. DUST AEROSOL.
C
      ISEXTMD=0
      ISINTMD=0
      IF ( KEXTMD > 0 ) ISEXTMD=AEXTF%TP(KEXTMD)%ISEC
      IF ( KINTMD > 0 ) ISINTMD=AINTF%TP(KINTMD)%ISCE
     1                         -AINTF%TP(KINTMD)%ISCB+1
C
C     * NUMBER OF ADDITIONAL CHEMICAL SPECIES FOR INTERALLY MIXED AEROSOL
C     * WITHIN THE PARTICLE SIZE RANGE OF THE MIN. DUST AEROSOL. MAKE SURE
C     * THAT THE OTHER INTERNAL AEROSOL SPECIES FULLY OVERLAP WITH THE
C     * MIN. DUST SIZE DISTRIBUTION.
C
      IMDS=INA
      IF ( KINTMD > 0 ) THEN
        IS=AINTF%TP(KINTMD)%ISCB
        IMDS=SINTF%ISAER(IS)%ITYPT
        DO IS=AINTF%TP(KINTMD)%ISCB+1,AINTF%TP(KINTMD)%ISCE
          IMDST=SINTF%ISAER(IS)%ITYPT
          IF ( IMDST /= IMDS ) THEN
            CALL XIT('SDCONF',-25)
          ELSE
            DO IT=1,IMDST
              IF ( SINTF%ISAER(IS)%ITYP(IT)
     1                             /= SINTF%ISAER(IS-1)%ITYP(IT) ) THEN
                CALL XIT('SDCONF',-26)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        IMDS=IMDS-1
      ENDIF
C
C     * AEROSOL TRACER INDEX FOR ADDITIONAL CHEMICAL SPECIES.
C
      IF ( KINTMD > 0 ) THEN
        ALLOCATE(ITMD(IMDS))
        IS=AINTF%TP(KINTMD)%ISCB
        ITT=0
        DO IT=1,IMDS+1
          KX=SINTF%ISAER(IS)%ITYP(IT)
          IF ( KX /= KINTMD ) THEN
            ITT=ITT+1
            ITMD(ITT)=KX
          ENDIF
        ENDDO
      ENDIF
C
C     * INDEX OF MIN. DUST AEROSOL TRACERS IN AEROSOL MASS AND NUMBER
C     * ARRAYS.
C
      IF ( KEXTMD > 0 ) THEN
        ALLOCATE(IEXMD(ISEXTMD))
        ISC=0
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          IF ( KX == KEXTMD ) THEN
            ISC=ISC+1
            IEXMD(ISC)=IS
          ENDIF
        ENDDO
      ENDIF
      IF ( KINTMD > 0 ) THEN
        ALLOCATE(IINMD(ISINTMD))
        ISC=0
        DO IS=1,ISAINT
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTMD ) THEN
              ISC=ISC+1
              IINMD(ISC)=IS
            ENDIF
          ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * DENSITY AND MOLECULAR WEIGHT FOR NUCLEATION PARTICLE. CHECK IF
C     * THE SPECIFIED MOLECULAR WEIGHT FROM THE MODEL INPUT AGREES
C     * WITH THE INTERNALLY ASSUMED MOLECULAR WEIGHT FOR NUCLEATION
C     * PARTICLES.
C
      IF ( KEXTSO4>0 ) THEN
        DRYDN0=AEXTF%TP(KEXTSO4)%DENS
        IF ( ABS(AEXTF%TP(KEXTSO4)%MOLW-YNA) > YTINY
     1       .AND. ABS(AEXTF%TP(KEXTSO4)%MOLW/WAMSUL-1.) > YSECS ) THEN
          CALL XIT('SDCONF',-27)
        ENDIF
      ELSE IF ( KINTSO4>0 ) THEN
        DRYDN0=AINTF%TP(KINTSO4)%DENS
        IF ( ABS(AINTF%TP(KINTSO4)%MOLW-YNA) > YTINY
     1       .AND. ABS(AINTF%TP(KINTSO4)%MOLW/WAMSUL-1.) > YSECS ) THEN
          CALL XIT('SDCONF',-28)
        ENDIF
      ENDIF
C
C     * ARRAYS FOR COAGULATION.
C
      IF ( KCOAG ) THEN
        IF ( ISFINT > 0 ) THEN
          ALLOCATE(FIPHI  (ISFINT))
          ALLOCATE(FIDRYR (ISFINT))
          ALLOCATE(FIDRYRC(ISFINT))
          ALLOCATE(IRO0   (ISFINT))
          ALLOCATE(IRO    (ISFINT,ISFINT))
          ALLOCATE(ITR    (ISFINT,ISFINT))
          ALLOCATE(ITRM   (ISFINT,ISFINT))
        ENDIF
        IF ( ISFINTB > 0 ) THEN
          ALLOCATE(FIDRYRB(ISFINTB))
          ALLOCATE(FIDRYVB(ISFINTB))
          ALLOCATE(FIPHIB0(ISFINT,ISFINT))
        ENDIF
C
C       * PLA SECTION INDEX CORRESPONDING TO INDICES FOR COAGULATION
C       * SIZE DISTRIBUTIONS.
C
        ISC=0
        DO IS=1,ISAINT
        DO IST=1,COAGP%ISEC
          ISC=ISC+1
          IRO0(ISC)=IS
        ENDDO
        ENDDO
        DO IS=1,ISAINT
          ISI=SINTF%ISAER(IS)%ISI
          ISCS=(ISI-1)*COAGP%ISEC+1
          ISCE=ISI*COAGP%ISEC
          IRO(ISCS:ISCE,ISCS:ISFINT)=ISI
          IRO(ISCS:ISFINT,ISCS:ISCE)=ISI
        ENDDO
        ITR=INA
        ITRM=INA
        ITRI=0
        ITRIM=0
        DO IS=1,ISFINT
          DO IK=1,IS-1
            ITRI=ITRI+1
            ITRIM=ITRIM+1
            ITR (IS,IK)=ITRI
            ITRM(IS,IK)=ITRIM
          ENDDO
          IK=IS
          ITRI=ITRI+1
          ITR (IS,IK)=ITRI
        ENDDO
C
C       * CALCULATE SIZES FOR DRY SIZE DISTRIBUTION FOR INTERNALLY MIXED
C       * AEROSOL TYPES FOR COAGULATION CALCULATIONS.
C
        DPHIC=COAGP%DPSTAR
        ISC=0
        DO IS=1,ISAINT
          ISI=SINTF%ISAER(IS)%ISI
          ISC=ISC+1
          FIPHI(ISC)%VL=AINTF%PHI(ISI)%VL
          FIPHI(ISC)%VR=AINTF%PHI(ISI)%VL+DPHIC
          DO IST=2,COAGP%ISEC
            ISC=ISC+1
            FIPHI(ISC)%VL=FIPHI(ISC-1)%VR
            FIPHI(ISC)%VR=FIPHI(ISC-1)%VR+DPHIC
          ENDDO
        ENDDO
C
C       * CALCULATE RADII FOR DRY SIZE DISTRIBUTION FOR INTERNALLY MIXED
C       * AEROSOL TYPES FOR COAGULATION CALCULATIONS.
C
        DO ISC=1,ISFINT
          FIDRYR(ISC)%VL=R0*EXP(FIPHI(ISC)%VL)
          FIDRYR(ISC)%VR=R0*EXP(FIPHI(ISC)%VR)
        ENDDO
        DO ISC=1,ISFINT
          DPHIC=FIPHI(ISC)%VR-FIPHI(ISC)%VL
          FIDRYRC(ISC)=R0*EXP(FIPHI(ISC)%VL+.5*DPHIC)
        ENDDO
        IF ( ISFINTB > 0 ) THEN
          ISC=0
          ISX=0
          DO IS=1,ISAINT-1
          DO IST=1,COAGP%ISEC
            ISC=ISC+1
            ISX=ISX+1
            FIDRYRB(ISC)=FIDRYR(ISX)%VL
          ENDDO
          ENDDO
          DO IST=1,COAGP%ISEC
            ISC=ISC+1
            ISX=ISX+1
            FIDRYRB(ISC)=FIDRYR(ISX)%VL
          ENDDO
          ISC=ISC+1
          FIDRYRB(ISC)=FIDRYR(ISX)%VR
        ENDIF
        FIDRYVB=FIDRYRB**3
C
C       * PROJECTED PARTICLE SIZES FOR DRY SIZES. IT IS ASSUMED
C       * THAT THE GROWTH FACTORS FOR THE WET PARTICLE SIZE ARE
C       * IDENTICAL FOR EACH SECTION SO THAT THE FOLLOWING PARTICLE
C       * SIZES CAN EASILY CONVERTED INTO PROJECTED WET PARTICLE
C       * SIZES.
C
        FIPHIB0=YNA
        DO IS=1,ISFINT
        DO IK=1,IS
          FIPHIB0(IS,IK)=FIPHI(1)%VL+(1./3.)*LOG(REAL(2**(IS))
     1                             -EXP(3.*(FIPHI(IK)%VL-FIPHI(1)%VL)))
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * SUMMARIZE AEROSOL PARAMETERS.
C
      IF ( MYNODE.EQ.0 ) CALL SDSUM
C
      END SUBROUTINE SDCONF
