      SUBROUTINE DUINIT1(UTH,SREL,SRELV,SU_SRELV,CUSCAL)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     INITIALIZE SOIL FIELDS FOR DUST EMISSION.
C
C     HISTORY:
C     --------
C     * MAY 28/2013 - M. LAZARE. NEW VERSION FOR GCM17:
C     *                          - "CUSCAL" PASSED IN (FROM DUSTEMI FOR
C     *                            BULK, AS "CUSCALE", OR FROM DUFCC FOR
C     *                            PLA, AS "CUSCPLA") RATHER THAN BEING
C     *                            OBTAINED FROM MODULE "DUPARM", SO THAT
C     *                            THIS ROUTINE WORKS WITH BULK OR PLA
C     *                            APPROACHES.
C     * JAN 29/2008 - Y. PENG    PREVIOUS VERSION DUINIT.
C
C-----------------------------------------------------------------------
C
      USE DUPARM1
C
C      * INTERNAL WORK FIELDS.
C
        REAL UTH(NCLASS)
        REAL SREL(NATS,NCLASS),SRELV(NATS,NCLASS)
        REAL SU_SRELV(NATS,NCLASS)
C
C      * AUXILIARY VARIABLES
C
        REAL AAA, BB, CCC, DDD, EE, FF
        REAL RDP, RSIZE(NCLASS), DLASTJ(NCLASS)
        REAL XKU, XK, XL, XM, XN, XNV
        REAL STOTAL,STOTALV,SU,SUV,SU_LOC,SU_LOCV
        REAL SU_CLASS(NCLASS),SU_CLASSV(NCLASS)
        REAL UTEST(NATS)
        REAL CUSCAL
C
        INTEGER I,J,KK
        INTEGER NS
        INTEGER ND,NSI,NP
C
C     * INITIALIZATION
C
C      ! THRESHOLD FRICTION VELOCITY UTH
C      ! MARTICORENA AND BERGAMETTI 1995 EQUATIONS (3) and (4)
C
       I=0
C
       RDP=DMIN
       DO WHILE(RDP .LE. DMAX+1.E-5)
        I=I+1
        RSIZE(I)=RDP
        BB = A_RNOLDS * (RDP ** X_RNOLDS) + B_RNOLDS
        XKU = SQRT(ROP * GRAVI * RDP / ROA)
        CCC = SQRT(1. + D_THRSLD /(RDP ** 2.5))
         IF (BB.LT.10.) THEN
          DDD=SQRT(1.928 * (BB ** 0.092) - 1.)
          UTH(I) = 0.129 * XKU * CCC / DDD
         ELSE
          EE = -0.0617 * (BB - 10.)
          FF = 1. -0.0858 * EXP(EE)
          UTH(I) = 0.12 * XKU * CCC * FF
         ENDIF
        RDP = RDP * EXP(DSTEP)
       END DO
C
C      ! SCALE THE WIND STRESS THRESHOLD
C
       DO I=1, NCLASS
        UTH(I)=UTH(I)*CUSCAL
       END DO
C
C      ! LOOP OVER SOIL TYPES NS
C      ! CALCULATE SOIL DISTRIBUTION AND RELATED SURFACES
C
       DO NS=1,NATS
        UTEST(NS)=0.
C      ! initial surface values
        RDP = DMIN
        KK = 0
        STOTAL = 0.
        STOTALV = 0.
        DO I=1,NCLASS
         SU_CLASS(I) = 0.
         SU_CLASSV(I) = 0.
        END DO  ! I NCLASS
C      ! surface calculation
        DO WHILE (RDP.LE.DMAX+1.E-5)
         KK = KK + 1
         SU = 0.
         SUV = 0.
C
         DO I = 1, NMODE
          ND  = ((I - 1) *3 ) + 1
          NSI = ND + 1
          NP  = ND + 2
          IF (SOLSPE(ND,NS).EQ.0.) THEN
           SU_LOC =0.
           SU_LOCV=0.
          ELSE
           XK = SOLSPE(NP,NS)/(SQRT(2.*PI)*LOG(SOLSPE(NSI,NS)))
           XL = ((LOG(RDP)-LOG(SOLSPE(ND,NS)))**2)/
     &          (2.*(LOG(SOLSPE(NSI,NS)))**2)
           XM = XK * EXP(-XL)
           XN = ROP*(2./3.)*(RDP/2.)
           XNV = 1.
           SU_LOC = (XM*DSTEP/XN)
           SU_LOCV = (XM*DSTEP/XNV)
          ENDIF
          SU  = SU  + SU_LOC
          SUV = SUV + SU_LOCV
         END DO
C
         SU_CLASS(KK) = SU
         SU_CLASSV(KK)= SUV
         STOTAL = STOTAL + SU
         STOTALV= STOTALV+SUV
         DLASTJ(KK)=RDP*5000.
         RDP=RDP*EXP(DSTEP)
        END DO     ! RDP<=DMAX
C      ! related surface
        DO J = 1,NCLASS
         IF (STOTAL.EQ.0.) THEN
          SREL(NS,J) = 0.
          SRELV(NS,J)= 0.
         ELSE
          SREL(NS,J) = SU_CLASS(J) /STOTAL
          SRELV(NS,J)= SU_CLASSV(J)/STOTALV
          UTEST(NS) = UTEST(NS)+SRELV(NS,J)
          SU_SRELV(NS,J) = UTEST(NS)
         ENDIF
        END DO    ! J NCLASS
C
       END DO     ! NS NATS
C
C      ! LOOP OVER SOIL TYPES NS ENDS
C
      END SUBROUTINE DUINIT1
