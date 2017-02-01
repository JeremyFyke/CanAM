      SUBROUTINE PGRWTHC (TMAS,RESM,FRC,I0L,I0R,
     1                    DP3L,DP4L,DP5L,DP6L,DP3R,DP4R,DP5R,
     2                    DP6R,DP3S,DP4S,DP5S,DP6S,
     3                    CGR1,CGR2,PN0,DRYDN,ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PARTICLE GROWTH FROM IN-SITU CHEMICAL PRODUCTION OF AEROSOL MASS
C     WITH AN ASSOCIATED CHANGE IN PARTICLE RADIUS R -> C*R.
C
C     IT IS ASSUMED THAT SECTIONS INITIALLY HAVE THE SAME SIZE AND THAT
C     GROWTH LEADS TO A AN EQUAL OR SMALLER WIDTH OF EACH SECTION.
C     THE SUBROUTINE TREATS GROWTH IN PARTICLE SIZE SPACE BASED ON
C     A LAGRANGIAN APPROACH.
C
C     HISTORY:
C     --------
C     * SEP 27/2007 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TMAS
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RESM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::
     1                              CGR1,CGR2,PN0,DRYDN,FRC
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::
     1                              DP3L,DP4L,DP5L,DP6L,
     2                              DP3R,DP4R,DP5R,DP6R,
     3                              DP3S,DP4S,DP5S,DP6S
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L,I0R
      REAL(R8) :: C0,C1,C2,TP3L,TP4L,TP5L,TP6L,TP3R,TP4R,TP5R,TP6R,
     1            TP3S,TP4S,TP5S,TP6S
C
C-----------------------------------------------------------------------
C     * INITIALIZATION.
C
      TMAS=0.
C
C-----------------------------------------------------------------------
C     * CALCULATE NUMBER AND MASS IN EACH SECTION.
C
      DO ISI=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
C
C        * CALCULATE CONTRIBUTION IN EACH SECTION FROM THE LEFT-HAND
C        * SIDE PART OF THE MODIFIED SECTION.
C
         IS=I0L(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY
     1                                                          )  THEN
C
C          * MASS SIZE DISTRIBUTION FROM
C          * M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3L=DP3L(IL,L,ISI)
           TP4L=DP4L(IL,L,ISI)
           TP5L=DP5L(IL,L,ISI)
           TP6L=DP6L(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3L
     1                     +CT*(TP3L*(C1**3-1.)+3._R8*TP4L*C2*C1**2
     2                              +3._R8*TP5L*C1*C2**2+TP6L*C2**3)
         ENDIF
C
C        * CALCULATE CONTRIBUTION IN EACH SECTION FROM THE RIGHT-HAND
C        * SIDE PART OF THE MODIFIED SECTION.
C
         IS=I0R(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY
     1       .AND. I0L(IL,L,ISI) /= IS                          )  THEN
C
C          * MASS SIZE DISTRIBUTION FROM
C          * M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3R=DP3R(IL,L,ISI)
           TP4R=DP4R(IL,L,ISI)
           TP5R=DP5R(IL,L,ISI)
           TP6R=DP6R(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3R
     1                     +CT*(TP3R*(C1**3-1.)+3._R8*TP4R*C2*C1**2
     2                              +3._R8*TP5R*C1*C2**2+TP6R*C2**3)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C     * RESIDUUM DUE TO PARTICLES GROWING TO SIZES LARGER THAN
C     * THE SPECTRUM CUTOFF.
C
      DO ISI=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
         IS=I0R(IL,L,ISI)
         IF ( IS == (ISEC+1) .AND. PN0(IL,L,ISI) > YTINY ) THEN
C
C          * MASS SIZE DISTRIBUTION FROM
C          * M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3S=DP3S(IL,L,ISI)
           TP4S=DP4S(IL,L,ISI)
           TP5S=DP5S(IL,L,ISI)
           TP6S=DP6S(IL,L,ISI)
           RESM(IL,L)=RESM(IL,L)+C0*TP3S
     1                     +CT*(TP3S*(C1**3-1.)+3._R8*TP4S*C2*C1**2
     2                              +3._R8*TP5S*C1*C2**2+TP6S*C2**3)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
C
      END SUBROUTINE PGRWTHC
