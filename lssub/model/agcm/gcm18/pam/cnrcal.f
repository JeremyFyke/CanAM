      SUBROUTINE CNRCAL (XPN,XP,DU,XPS,TPS,KOP,KGR,IRS,IRSMAX,ILGA,
     1                   LEVA,ISEC,IRSTMAX)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     SCALED PARTICLE SIZE FROM NON-DIMENSIONALIZED PARTICLE GROWTH
C     CURVES AFTER SCALED TIME INTERVAL.
C
C     HISTORY:
C     --------
C     * APR 21/2006 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE CNPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC,IRSTMAX) :: XPS,TPS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: XP,DU
      LOGICAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: KOP,KGR
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: IRS
      INTEGER, INTENT(IN), DIMENSION(LEVA,ISEC) :: IRSMAX
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: XPN
      LOGICAL, ALLOCATABLE, DIMENSION(:) :: KGRL
      INTEGER, ALLOCATABLE, DIMENSION(:) :: IRXL,IRXU,IRSL
      REAL, ALLOCATABLE, DIMENSION(:) :: DUT,UPN,XPL,DUL
C
C-----------------------------------------------------------------------
C
C     * ALLOCATE TEMPORARY ARRAYS.
C
      ALLOCATE(IRXU(ILGA))
      ALLOCATE(IRXL(ILGA))
      ALLOCATE(DUT (ILGA))
      ALLOCATE(UPN (ILGA))
      ALLOCATE(XPL (ILGA))
      ALLOCATE(KGRL(ILGA))
      ALLOCATE(IRSL(ILGA))
      ALLOCATE(DUL (ILGA))
C
      DO IS=1,ISEC
      DO L=1,LEVA
C
C-----------------------------------------------------------------------
C       * FIND DISCRETE SCALED PARTICLE SIZE ON GROWTH CURVE THAT IS NEXT
C       * TO THE INITIAL SCALED PARTICLE SIZE.
C
        XPL(:)=XP(:,L,IS)
        IRXL=IDEF
        DO IR=1,IRSMAX(L,IS)-1
        DO IL=1,ILGA
          IF ( IR <= IRS(IL,L,IS)-1 ) THEN
            IF (       XPL(IL) >= XPS(IL,L,IS,IR)
     1           .AND. XPL(IL)  < XPS(IL,L,IS,IR+1)              ) THEN
              IRXL(IL)=IR
            ENDIF
          ENDIF
        ENDDO
        ENDDO
C
        IRXMIN=ILARGE
        IRXMAX=ISMALL
        UPN=YNA
        DUT=YNA
        IRXU=INA
        DO IL=1,ILGA
          IRST=IRS(IL,L,IS)
          IF ( IRST > 0 ) THEN
            IRXLT=IRXL(IL)
C
C           * NORMALIZED START TIME AT BEGINNING OF TIME STEP.
C
            IF ( IRXLT /= IDEF ) THEN
              IRXMIN=MIN(IRXMIN,IRXLT)
              IRXMAX=MAX(IRXMAX,IRXLT)
C
C             * THE INITIAL PARTICLE SIZE IS WITHIN THE RANGE OF THE ARRAYS
C             * FOR THE GROWTH DATA.
C
              UP=TPS(IL,L,IS,IRXLT)
     1          +(XP(IL,L,IS)-XPS(IL,L,IS,IRXLT))
     2            /(XPS(IL,L,IS,IRXLT+1)-XPS(IL,L,IS,IRXLT))
     3            *(TPS(IL,L,IS,IRXLT+1)-TPS(IL,L,IS,IRXLT))
            ELSE
C
C             * THE INITIAL PARTICLE IS BIGGER THAN THE BIGGEST SIZE
C             * ACCORDING TO THE GROWTH DATA. THIS IS BASED ON A SIMPLE
C             * EXTRAPOLATION OF THE GROWTH DATA UNDER THE ASSUMPTION
C             * OF A VANISHING SURFACE VPOUR CONCENTRATION, WHICH MEANS
C             * THAT THE DIFFERENCE IN NORMALIZED TIME EQUALS THE
C             * DIFFERENCE IN NORMALIZED PARTICLE SIZE.
C
              IF ( KGR(IL,L,IS) ) THEN
                UP=TPS(IL,L,IS,IRST)+(XP(IL,L,IS)-XPS(IL,L,IS,IRST))
              ELSE
                UP=TPS(IL,L,IS,IRST)-(XP(IL,L,IS)-XPS(IL,L,IS,IRST))
              ENDIF
            ENDIF
C
C           * NORMALIZED TIME AT END OF TIME STEP.
C
            UPN(IL)=UP+DU(IL,L,IS)
C
C           * DETERMINE FIRST SCALED TIME INCREMENT. DISTINGUISH BETWEEN
C           * SITUATIONS IN WHICH THE PARTICLE WILL BE LIMITED TO
C           * BE WITHIN THE BOUNDARIES OF THE GROWTH DATA AND OTHERWISE.
C
            IF ( KGR(IL,L,IS) ) THEN
              IF ( UPN(IL) >= TPS(IL,L,IS,IRST) ) THEN
C
C               * PARTICLES COULD GROW TO SIZES BIGGER THAN THE MAXIMUM SIZE
C               * FROM THE GROWTH DATA BECAUSE THE TIME INTERVAL FOR
C               * PARICLE GROWTH IS SUFFICIENTLY LONG. LIMIT GROWTH TO
C               * MAXIMUM SIZE IN CASE THE BOUNDARY AT THAT SIZE IS NOT
C               * OPEN.
C
                IF ( KOP(IL,L,IS) ) THEN
                  DUT(IL)=UPN(IL)-TPS(IL,L,IS,IRST)
                ELSE
                  DUT(IL)=0.
                ENDIF
                IRXU(IL)=IRST
              ELSE
C
C               * IF FINAL PARTICLE SIZES ARE SMALLER THAN MAXIMUM SIZE,
C               * LET PARTICLE GROW TO NEXT AVAILABLE SIZE.
C
                DUT(IL)=TPS(IL,L,IS,IRXLT+1)-UP
                IRXU(IL)=IRXLT
              ENDIF
            ELSE
              IF ( UPN(IL) <= TPS(IL,L,IS,IRST) ) THEN
C
C               * PARTICLES WILL SHRINK TO SIZES THAT ARE STILL BIGGER
C               * THAN THE MAXIMUM SIZE ACCORDING TO THE GROWTH DATA.
C
                DUT(IL)=DU(IL,L,IS)
                IRXU(IL)=IRST+1
              ELSE
                IF ( UP < TPS(IL,L,IS,IRST) ) THEN
C
C                 * THE PARTICLE WILL SHRINK AT LEAST TO THE MAXIMUM
C                 * SIZE ACCORDING TO THE GROWTH DATA. SAVE THE TIME
C                 * IT TAKES THE PARICLES TO SHRINK TO THAT SIZE.
C
                  DUT(IL)=TPS(IL,L,IS,IRST)-UP
                  IRXU(IL)=IRST
                ELSE
C
C                 * THE PARTICLES ARE INITIALLY SMALLER THAN THE MAXIMUM
C                 * SIZE AND WILL CONTINUE TO SHRINK. SAVE THE FIRST TIME
C                 * INTERVAL.
C
                  DUT(IL)=TPS(IL,L,IS,IRXLT)-UP
                  IRXU(IL)=IRXLT
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDDO
C
C-----------------------------------------------------------------------
C       * INCREMENT SCALED TIME UNTIL IT IS ALMOST REACHES THE TOTAL
C       * SCALED TIME FOR POSITIVE PARTICLE GROWTH.
C
        KGRL(:)=KGR(:,L,IS)
        IRSL(:)=IRS(:,L,IS)
        DUL(:)=DU(:,L,IS)
        DO IR=IRXMIN+1,IRSMAX(L,IS)-1
        DO IL=1,ILGA
          IF ( IRSL(IL) > 0 .AND. KGRL(IL)
     1         .AND. IR >= IRXU(IL)+1 .AND. IR <= IRSL(IL)-1
     2         .AND. DUT(IL) < DUL(IL)                           ) THEN
            DUT(IL)=DUT(IL)
     1             +(TPS(IL,L,IS,IR+1)-TPS(IL,L,IS,IR))
            IRXU(IL)=IR
          ENDIF
        ENDDO
        ENDDO
C
C       * INCREMENT SCALED TIME UNTIL IT IS ALMOST REACHES THE TOTAL
C       * SCALED TIME FOR NEGATIVE PARTICLE GROWTH.
C
C        DO IR=IRXMAX,2,-1
        DO IR=IRXMAX,1,-1
        DO IL=1,ILGA
          IF ( IRSL(IL) > 0 .AND. .NOT.KGRL(IL)
     1         .AND. IR <= IRXU(IL)-1 .AND. IR <= IRSL(IL)-1
     2         .AND. DUT(IL) < DUL(IL)                           ) THEN
            DUT(IL)=DUT(IL)+(TPS(IL,L,IS,IR)-TPS(IL,L,IS,IR+1))
            IRXU(IL)=IR
          ENDIF
        ENDDO
        ENDDO
C
C-----------------------------------------------------------------------
C       * FINAL SCALED PARTICLE SIZE.
C
        DO IL=1,ILGA
          IRST=IRS(IL,L,IS)
          IF ( IRST > 0 ) THEN
            IF ( IRXU(IL) < IRST ) THEN
C
C             * NEW SCALED PARTICLE SIZE FROM INTERPOLATION FOR POSITIVE
C             * PARTICLE GROWTH.
C
              IRT=IRXU(IL)
              DTIM=TPS(IL,L,IS,IRT+1)-TPS(IL,L,IS,IRT)
              IF ( ABS(DTIM) > YSMALL ) THEN
                XPNN=XPS(IL,L,IS,IRT)
     1            +(UPN(IL)-TPS(IL,L,IS,IRT))
     2               /(TPS(IL,L,IS,IRT+1)-TPS(IL,L,IS,IRT))
     3               *(XPS(IL,L,IS,IRT+1)-XPS(IL,L,IS,IRT))
              ELSE
                IF ( KGR(IL,L,IS) ) THEN
                  XPNN=XPS(IL,L,IS,IRT+1)
                ELSE
                  XPNN=XPS(IL,L,IS,IRT)
                ENDIF
              ENDIF
              XPN(IL,L,IS)=MAX(XPNN,XPS(IL,L,IS,1))
            ELSE
              IF ( KGR(IL,L,IS) ) THEN
C
C               * CONTINUE PARTICLE GROWTH UNDER ASSUMPTION OF VANISHING
C               * PARTICLE SURFACE SUPERSATURATION.
C
                XPN(IL,L,IS)=XPS(IL,L,IS,IRST)+DUT(IL)
              ELSE
C
C               * PARTICLE GROWTH UNDER ASSUMPTION OF VANISHING PARTICLE
C               * SURFACE CONCENTRATION.
C
                XPN(IL,L,IS)=XP(IL,L,IS)-DUT(IL)
              ENDIF
            ENDIF
          ELSE
C
C           * PARTICLE SIZE IS NEAR EQUILIBRIUM SIZE.
C
            XPN(IL,L,IS)=XP(IL,L,IS)
          ENDIF
        ENDDO
      ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C     * DEALLOCATE TEMPORARY ARRAYS.
C
      DEALLOCATE(IRXU)
      DEALLOCATE(IRXL)
      DEALLOCATE(DUT)
      DEALLOCATE(UPN)
      DEALLOCATE(XPL)
      DEALLOCATE(KGRL)
      DEALLOCATE(IRSL)
      DEALLOCATE(DUL)
C
      END SUBROUTINE CNRCAL
