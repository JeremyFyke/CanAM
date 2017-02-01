      SUBROUTINE CNBNDS (IBTM,IRD,YNDEF)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     EXTRACTION OF INTERNAL BOUNDARIES FOR DIFFERENT GROWTH REGIMES
C     FROM TABULATED GROWTH DATA. THIS WILL PROVIDE THE TABULATED IN
C     THE NECESSARY FORMAT FOR SUBSEQUENT CALCULATIONS.
C
C     HISTORY:
C     --------
C     * AUG 11/2006 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE CNPARM
      USE CNPARMT
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER, DIMENSION(IREG) :: IBTM
C
C     * ALLOCATE AND INITIALIZE TEMPORARY ARRAYS.
C
      ALLOCATE (RGBT(IREG))
      DO IRG=1,IREG
        ALLOCATE (RGBT(IRG)%PNTL(IRD))
        ALLOCATE (RGBT(IRG)%PNTU(IRD))
        ALLOCATE (RGBT(IRG)%DERL(IRD))
        ALLOCATE (RGBT(IRG)%DERU(IRD))
      ENDDO
      DO IRG=1,IREG
        RGBT(IRG)%PNTL(:)=YNDEF
        RGBT(IRG)%PNTU(:)=YNDEF
        RGBT(IRG)%DERL(:)=YNDEF
        RGBT(IRG)%DERU(:)=YNDEF
      ENDDO
C
C     * ALLOCATE AND INITIALIZE OUTPUT ARRAYS.
C
      ALLOCATE (BSMINP(IRD))
      ALLOCATE (BSMAXP(IRD))
      ALLOCATE (BSMINN(IRD))
      ALLOCATE (BSMAXN(IRD))
      ALLOCATE (XPMIN(IRD))
      ALLOCATE (XPMAX(IRD))
      ALLOCATE (RPMIN(IRD))
      ALLOCATE (RPMAX(IRD))
      BSMINP(:)=YNDEF
      BSMAXP(:)=YNDEF
      BSMINN(:)=YNDEF
      BSMAXN(:)=YNDEF
      XPMIN(:)=YNDEF
      XPMAX(:)=YNDEF
      RPMIN(:)=YNDEF
      RPMAX(:)=YNDEF
      ALLOCATE (RGB(IREG))
      DO IRG=1,IREG
        ALLOCATE (RGB(IRG)%FLG(IRD))
        ALLOCATE (RGB(IRG)%BSBMIN(IRD))
        ALLOCATE (RGB(IRG)%BSBMAX(IRD))
        ALLOCATE (RGB(IRG)%BSB(IBTM(IRG),IRD))
        ALLOCATE (RGB(IRG)%PNTL(IBTM(IRG),IRD))
        ALLOCATE (RGB(IRG)%PNTU(IBTM(IRG),IRD))
        ALLOCATE (RGB(IRG)%DERL(IBTM(IRG),IRD))
        ALLOCATE (RGB(IRG)%DERU(IBTM(IRG),IRD))
      ENDDO
      IDBSBT=0
      IBTMAX=0
      DO IRG=1,IREG
        RGB(IRG)%FLG(1:IRD)=.FALSE.
        RGB(IRG)%BSBMIN(1:IRD)=YNDEF
        RGB(IRG)%BSBMAX(1:IRD)=YNDEF
        RGB(IRG)%BSB(1:IBTM(IRG),1:IRD)=YNDEF
        RGB(IRG)%PNTL(1:IBTM(IRG),1:IRD)=YNDEF
        RGB(IRG)%PNTU(1:IBTM(IRG),1:IRD)=YNDEF
        RGB(IRG)%DERL(1:IBTM(IRG),1:IRD)=YNDEF
        RGB(IRG)%DERU(1:IBTM(IRG),1:IRD)=YNDEF
        RGB(IRG)%IBT=IBTM(IRG)
        IBTMAX=MAX(IBTMAX,IBTM(IRG))
        IDBSBT=IDBSBT+IBTM(IRG)
      ENDDO
      IDBSBT=IDBSBT*IRD
C
C     * DETERMINE BS RANGE.
C
      DO IRAT=1,IRD
        BSMIN=MIN(RGPNO(1)%BS(1,IRAT),RGPNO(2)%BS(1,IRAT),
     1                                             RGPNO(3)%BS(1,IRAT))
        BSMAX=MAX(RGPNO(1)%BS(IBTM(1)+1,IRAT),
     1         RGPNO(2)%BS(IBTM(2)+1,IRAT),RGPNO(3)%BS(IBTM(3)+1,IRAT))
        IF ( BSMIN > BSMAX ) CALL XIT ('CNBNDS',-1)
        BSMINP(IRAT)=BSMIN
        BSMAXP(IRAT)=BSMAX
      ENDDO
      DO IRAT=1,IRD
        BSMIN=MIN(RGPNO(4)%BS(1,IRAT),RGPNO(5)%BS(1,IRAT))
        BSMAX=MAX(RGPNO(4)%BS(IBTM(4)+1,IRAT),
     1                                     RGPNO(5)%BS(IBTM(5)+1,IRAT))
        IF ( BSMIN > BSMAX ) CALL XIT ('CNBNDS',-2)
        BSMINN(IRAT)=BSMIN
        BSMAXN(IRAT)=BSMAX
      ENDDO
C
C     * DETERMINE PARTICLE SIZE RANGE.
C
      DO IRAT=1,IRD
        IF ( RGPNO(1)%XP(1,1,IRAT)
     1                        > RGPNO(3)%XP(RGPNO(3)%IRT,1,IRAT) ) THEN
          CALL XIT ('CNBNDS',-3)
        ENDIF
        XPMIN(IRAT)=RGPNO(1)%XP(1,1,IRAT)
        XPMAX(IRAT)=RGPNO(3)%XP(RGPNO(3)%IRT,1,IRAT)
        RPMIN(IRAT)=SQRT(2.*XPMIN(IRAT))
        RPMAX(IRAT)=SQRT(2.*XPMAX(IRAT))
      ENDDO
      IF ( IDBSBT < 1 ) CALL XIT('CNBNDS',-4)
      ALLOCATE(RBSB(IDBSBT))
      ALLOCATE(IDBSB(IREG,IRD,IBTMAX))
      ID=0
      DO IRG=1,IREG
C
C       * COPY ORIGINAL DATA INTO OUTPUT ARRAYS.
C
        DO IRAT=1,IRD
        DO IB=1,IBTM(IRG)
          RGB(IRG)%BSB(IB,IRAT)=RGPNO(IRG)%BS(IB,IRAT)
          ID=ID+1
          RBSB(ID)=RGPNO(IRG)%BS(IB,IRAT)
          IDBSB(IRG,IRAT,IB)=ID
        ENDDO
        ENDDO
C
C       * EXTRACT POINTS XP AT THE LOWER BOUNDARY OF THE DOMAIN.
C
        DO IRAT=1,IRD
          DO IB=1,IBTM(IRG)
          DO IR=1,RGPNO(IRG)%IRT
            IF ( NINT(RGPNO(IRG)%TP(IR,IB,IRAT)-YNDEF) /= 0
     1             .AND. NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) == 0 ) THEN
              RGB(IRG)%PNTL(IB,IRAT)=RGPNO(IRG)%XP(IR,IB,IRAT)
            ENDIF
          ENDDO
          ENDDO
          IB=IBTM(IRG)+1
          DO IR=1,RGPNO(IRG)%IRT
            IF ( NINT(RGPNO(IRG)%TP(IR,IB,IRAT)-YNDEF) /= 0
     1               .AND. NINT(RGBT(IRG)%PNTL(IRAT)-YNDEF) == 0 ) THEN
              RGBT(IRG)%PNTL(IRAT)=RGPNO(IRG)%XP(IR,IB,IRAT)
            ENDIF
          ENDDO
        ENDDO
C
C       * EXTRACT POINTS XP AT THE UPPER BOUNDARY OF THE DOMAIN.
C
        DO IRAT=1,IRD
          DO IB=1,IBTM(IRG)
          DO IR=RGPNO(IRG)%IRT,1,-1
            IF ( NINT(RGPNO(IRG)%TP(IR,IB,IRAT)-YNDEF) /= 0
     1             .AND. NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) == 0 ) THEN
              RGB(IRG)%PNTU(IB,IRAT)=RGPNO(IRG)%XP(IR,IB,IRAT)
            ENDIF
          ENDDO
          ENDDO
          IB=IBTM(IRG)+1
          DO IR=RGPNO(IRG)%IRT,1,-1
            IF ( NINT(RGPNO(IRG)%TP(IR,IB,IRAT)-YNDEF) /= 0
     1               .AND. NINT(RGBT(IRG)%PNTU(IRAT)-YNDEF) == 0 ) THEN
              RGBT(IRG)%PNTU(IRAT)=RGPNO(IRG)%XP(IR,IB,IRAT)
            ENDIF
          ENDDO
        ENDDO
C
C       * DETERMINE DERIVATIVES (D XP/D BS) FOR LOWER BOUNDARY.
C
        DO IRAT=1,IRD
          DO IB=1,IBTM(IRG)-1
            IF ( NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0
     1           .AND. NINT(RGB(IRG)%PNTL(IB+1,IRAT)-YNDEF) /= 0 ) THEN
              RGB(IRG)%DERL(IB,IRAT)=
     1                (RGB(IRG)%PNTL(IB+1,IRAT)-RGB(IRG)%PNTL(IB,IRAT))
     2               /(RGPNO(IRG)%BS(IB+1,IRAT)-RGPNO(IRG)%BS(IB,IRAT))
            ENDIF
          ENDDO
          IB=IBTM(IRG)
          IF ( NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0
     1               .AND. NINT(RGBT(IRG)%PNTL(IRAT)-YNDEF) /= 0 ) THEN
            RGB(IRG)%DERL(IB,IRAT)=
     1                (RGBT(IRG)%PNTL(IRAT)-RGB(IRG)%PNTL(IB,IRAT))
     2               /(RGPNO(IRG)%BS(IB+1,IRAT)-RGPNO(IRG)%BS(IB,IRAT))
          ENDIF
        ENDDO
C
C       * DETERMINE DERIVATIVES (D XP/D BS) FOR UPPER BOUNDARY.
C
        DO IRAT=1,IRD
          DO IB=1,IBTM(IRG)-1
            IF ( NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0
     1           .AND. NINT(RGB(IRG)%PNTU(IB+1,IRAT)-YNDEF) /= 0 ) THEN
              RGB(IRG)%DERU(IB,IRAT)=
     1                (RGB(IRG)%PNTU(IB+1,IRAT)-RGB(IRG)%PNTU(IB,IRAT))
     2               /(RGPNO(IRG)%BS(IB+1,IRAT)-RGPNO(IRG)%BS(IB,IRAT))
            ENDIF
          ENDDO
          IB=IBTM(IRG)
          IF ( NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0
     1               .AND. NINT(RGBT(IRG)%PNTU(IRAT)-YNDEF) /= 0 ) THEN
            RGB(IRG)%DERU(IB,IRAT)=
     1                (RGBT(IRG)%PNTU(IRAT)-RGB(IRG)%PNTU(IB,IRAT))
     2               /(RGPNO(IRG)%BS(IB+1,IRAT)-RGPNO(IRG)%BS(IB,IRAT))
          ENDIF
        ENDDO
      ENDDO
C
C     * OVERWRITE RESULTS FOR REGION 1 TO ACCOUNT FOR CRITICAL SIZE.
C
      DO IRAT=1,IRD
        IBM=SPP(IRAT)%IBS
        IF ( IBM /= IDEF ) THEN
          IF ( IBM <= IBTM(1) ) THEN
            RGB(1)%PNTU(IBM,IRAT)=SPP(IRAT)%XP
          ELSE
            RGBT(1)%PNTU(IRAT)=SPP(IRAT)%XP
          ENDIF
        ENDIF
      ENDDO
      DO IRAT=1,IRD
        IBM=SPP(IRAT)%IBS
        IF ( IBM /= IDEF ) THEN
          IF ( IBM <= (IBTM(1)-1) ) THEN
            IF ( NINT(RGB(1)%PNTU(IBM+1,IRAT)-YNDEF) /= 0 ) THEN
              RGB(1)%DERU(IBM,IRAT)=
     1                (RGB(1)%PNTU(IBM+1,IRAT)-SPP(IRAT)%XP)
     2               /(RGPNO(1)%BS(IBM+1,IRAT)-RGPNO(1)%BS(IBM,IRAT))
            ENDIF
          ELSE
            IF ( NINT(RGBT(1)%PNTU(IRAT)-YNDEF) /= 0 ) THEN
              RGB(1)%DERU(IBM,IRAT)=
     1                (RGBT(1)%PNTU(IRAT)-SPP(IRAT)%XP)
     2               /(RGPNO(1)%BS(IBM+1,IRAT)-RGPNO(1)%BS(IBM,IRAT))
            ENDIF
          ENDIF
        ENDIF
      ENDDO
C
C     * DETERMINE BS RANGE FOR EACH GROWTH REGIME.
C
      DO IRG=1,IREG
      DO IRAT=1,IRD
        IF ( RGPNO(IRG)%BS(1,IRAT) > RGPNO(IRG)%BS(IBTM(IRG)+1,IRAT)
     1                                                           ) THEN
          CALL XIT ('CNBNDS',-5)
        ENDIF
        DO IB=1,IBTM(IRG)
          IF (       NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0
     1         .AND. NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0
     2              .AND. NINT(RGB(IRG)%BSBMIN(IRAT)-YNDEF) == 0 ) THEN
            RGB(IRG)%BSBMIN(IRAT)=RGPNO(IRG)%BS(IB,IRAT)
          ENDIF
        ENDDO
        DO IB=IBTM(IRG),1,-1
          IF (       NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0
     1         .AND. NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0
     2              .AND. NINT(RGB(IRG)%BSBMAX(IRAT)-YNDEF) == 0 ) THEN
            RGB(IRG)%BSBMAX(IRAT)=RGPNO(IRG)%BS(IB+1,IRAT)
          ENDIF
        ENDDO
        IF (         NINT(RGB(IRG)%BSBMIN(IRAT)-YNDEF) /= 0
     1         .AND. NINT(RGB(IRG)%BSBMAX(IRAT)-YNDEF) /= 0      ) THEN
            RGB(IRG)%FLG(IRAT)=.TRUE.
        ENDIF
      ENDDO
      ENDDO
      IDPLT=0
      IDPUT=0
      DO IRG=1,IREG
C
C       * REORDER TERMS TO PRODUCE A SIMPLE LINEAR EXPRESSION FOR
C       * EXTRAPOLATION FOR LOWER BOUNDARY.
C
        DO IRAT=1,IRD
        DO IB=1,IBTM(IRG)
          IF ( NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0 ) THEN
            RGB(IRG)%PNTL(IB,IRAT)=RGB(IRG)%PNTL(IB,IRAT)
     1                   -RGB(IRG)%DERL(IB,IRAT)*RGPNO(IRG)%BS(IB,IRAT)
            IDPLT=IDPLT+1
          ENDIF
        ENDDO
        ENDDO
C
C       * REORDER TERMS TO PRODUCE A SIMPLE LINEAR EXPRESSION FOR
C       * EXTRAPOLATION FOR UPPER BOUNDARY.
C
        DO IRAT=1,IRD
        DO IB=1,IBTM(IRG)
          IF ( NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0 ) THEN
            RGB(IRG)%PNTU(IB,IRAT)=RGB(IRG)%PNTU(IB,IRAT)
     1                   -RGB(IRG)%DERU(IB,IRAT)*RGPNO(IRG)%BS(IB,IRAT)
            IDPUT=IDPUT+1
          ENDIF
        ENDDO
        ENDDO
      ENDDO
C
C     * COPY RESULTS FOR REFERENCE POINT (PNTU/L) AND DERIVATIVE (DERU/L)
C     * INTO HOLDING ARRAYS. THE USE OF HOLDING ARRAYS WILL SPEED
C     * UP THE LOOK-UP OF THE RESULTS FROM MEMORY IN SUBSEQUENT
C     * CALCULATIONS.
C
      IF ( IDPLT < 1 .OR. IDPUT < 1 .OR. IBTMAX < 1 )
     1                                            CALL XIT('CNBNDS',-6)
      ALLOCATE(XPPNTL(IDPLT))
      ALLOCATE(XPPNTU(IDPUT))
      ALLOCATE(XPDERL(IDPLT))
      ALLOCATE(XPDERU(IDPUT))
      ALLOCATE(IDPL(IREG,IRD,IBTMAX))
      ALLOCATE(IDPU(IREG,IRD,IBTMAX))
      IDPL=IDEF
      IDPU=IDEF
      IDL=0
      IDU=0
      DO IRG=1,IREG
        DO IRAT=1,IRD
        DO IB=1,IBTM(IRG)
          IF ( NINT(RGB(IRG)%PNTL(IB,IRAT)-YNDEF) /= 0 ) THEN
            IDL=IDL+1
            XPPNTL(IDL)=RGB(IRG)%PNTL(IB,IRAT)
            XPDERL(IDL)=RGB(IRG)%DERL(IB,IRAT)
            IDPL(IRG,IRAT,IB)=IDL
          ENDIF
          IF ( NINT(RGB(IRG)%PNTU(IB,IRAT)-YNDEF) /= 0 ) THEN
            IDU=IDU+1
            XPPNTU(IDU)=RGB(IRG)%PNTU(IB,IRAT)
            XPDERU(IDU)=RGB(IRG)%DERU(IB,IRAT)
            IDPU(IRG,IRAT,IB)=IDU
          ENDIF
        ENDDO
        ENDDO
      ENDDO
C
C     * DEALLOCATE TEMPORARY ARRAY.
C
      DEALLOCATE(RGBT)
C
      END SUBROUTINE CNBNDS
