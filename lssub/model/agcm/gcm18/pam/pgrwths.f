      SUBROUTINE PGRWTHS (TMAS,RESM,FRC,I0L,I0R,
     1                    DP0L,DP1L,DP2L,DP3L,DM1L,DM2L,DM3L,
     2                    DP0R,DP1R,DP2R,DP3R,DM1R,DM2R,DM3R,
     3                    DP0S,DP1S,DP2S,DP3S,DM1S,DM2S,DM3S,
     4                    CGR1,CGR2,PN0,DRYDN,ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PARTICLE GROWTH FROM CONDENSATION OF AEROSOL MASS WITH AN
C     ASSOCIATED CHANGE IN PARTICLE RADIUS R -> R+C/R.
C
C     IT IS ASSUMED THAT SECTIONS INITIALLY HAVE THE SAME SIZE AND THAT
C     GROWTH LEADS TO A AN EQUAL OR SMALLER WIDTH OF EACH SECTION.
C     THE SUBROUTINE TREATS GROWTH IN PARTICLE SIZE SPACE BASED ON
C     A LAGRANGIAN APPROACH.
C
C     HISTORY:
C     --------
C     * FEB 19/2010 - K.VONSALZEN   CORRECT USE OF MASS FRACTION
C     * FEB 20/2005 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TMAS
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RESM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::
     1                              CGR1,CGR2,PN0,DRYDN,FRC
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::
     1                              DP0L,DP1L,DP2L,DP3L,DM1L,DM2L,DM3L,
     2                              DP0R,DP1R,DP2R,DP3R,DM1R,DM2R,DM3R,
     3                              DP0S,DP1S,DP2S,DP3S,DM1S,DM2S,DM3S
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L,I0R
      REAL(R8) :: C0,C1,C2,TP0L,TP1L,TP2L,TP3L,TP0R,TP1R,TP2R,TP3R,
     1            TP0S,TP1S,TP2S,TP3S,TM1L,TM2L,TM3L,TM1R,TM2R,TM3R,
     2            TM1S,TM2S,TM3S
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
C          * M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0L=DP0L(IL,L,ISI)
           TP1L=DP1L(IL,L,ISI)
           TP2L=DP2L(IL,L,ISI)
           TP3L=DP3L(IL,L,ISI)
           TM1L=DM1L(IL,L,ISI)
           TM2L=DM2L(IL,L,ISI)
           TM3L=DM3L(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3L
     1                              +CT*(3._R8*TP2L*C2+3._R8*TP1L*(C1
     2                              +C2**2)+TP0L*C2*(6._R8*C1+C2**2)
     3                              +3._R8*TM1L*C1*(C1+C2**2)
     4                              +3._R8*TM2L*(C1**2*C2)+TM3L*C1**3)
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
C          * M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0R=DP0R(IL,L,ISI)
           TP1R=DP1R(IL,L,ISI)
           TP2R=DP2R(IL,L,ISI)
           TP3R=DP3R(IL,L,ISI)
           TM1R=DM1R(IL,L,ISI)
           TM2R=DM2R(IL,L,ISI)
           TM3R=DM3R(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3R
     1                              +CT*(3._R8*TP2R*C2+3._R8*TP1R*(C1
     2                              +C2**2)+TP0R*C2*(6._R8*C1+C2**2)
     3                              +3._R8*TM1R*C1*(C1+C2**2)
     4                              +3._R8*TM2R*(C1**2*C2)+TM3R*C1**3)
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
C          * M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
C
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0S=DP0S(IL,L,ISI)
           TP1S=DP1S(IL,L,ISI)
           TP2S=DP2S(IL,L,ISI)
           TP3S=DP3S(IL,L,ISI)
           TM1S=DM1S(IL,L,ISI)
           TM2S=DM2S(IL,L,ISI)
           TM3S=DM3S(IL,L,ISI)
           RESM(IL,L)=RESM(IL,L)+C0*TP3S
     1                              +CT*(3._R8*TP2S*C2+3._R8*TP1S*(C1
     2                              +C2**2)+TP0S*C2*(6._R8*C1+C2**2)
     3                              +3._R8*TM1S*C1*(C1+C2**2)
     4                              +3._R8*TM2S*(C1**2*C2)+TM3S*C1**3)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
C
      END SUBROUTINE PGRWTHS
