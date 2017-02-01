      SUBROUTINE PGRWTH0 (TNUM,RESN,I0L,I0R,DP0L,DP0R,DP0S,
     1                    PN0,ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PARTICLE GROWTH FOR PARTICLE NUMBER.
C
C     IT IS ASSUMED THAT SECTIONS INITIALLY HAVE THE SAME SIZE AND THAT
C     GROWTH LEADS TO A AN EQUAL OR SMALLER WIDTH OF EACH SECTION.
C     THE SUBROUTINE TREATS GROWTH IN PARTICLE SIZE SPACE BASED ON
C     A LAGRANGIAN APPROACH.
C
C     HISTORY:
C     --------
C     * FEB 20/2005 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TNUM
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RESN
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0L,DP0R,DP0S
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L,I0R
C
C-----------------------------------------------------------------------
C     * INITIALIZATION.
C
      TNUM=0.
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
C          * NUMBER SIZE DISTRIBUTION FROM N(PHI(T))=N(PHI(T=0))
C
           TNUM(IL,L,IS)=TNUM(IL,L,IS)+PN0(IL,L,ISI)*DP0L(IL,L,ISI)
         ENDIF
C
C        * CALCULATE CONTRIBUTION IN EACH SECTION FROM THE RIGHT-HAND
C        * SIDE PART OF THE MODIFIED SECTION.
C
         IS=I0R(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY
     1       .AND. I0L(IL,L,ISI) /= IS                          )  THEN
C
C          * NUMBER SIZE DISTRIBUTION FROM N(PHI(T))=N(PHI(T=0))
C
           TNUM(IL,L,IS)=TNUM(IL,L,IS)+PN0(IL,L,ISI)*DP0R(IL,L,ISI)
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
C          * NUMBER SIZE DISTRIBUTION FROM N(PHI(T))=N(PHI(T=0))
C
           RESN(IL,L)=RESN(IL,L)+PN0(IL,L,ISI)*DP0S(IL,L,ISI)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
C
      END SUBROUTINE PGRWTH0
