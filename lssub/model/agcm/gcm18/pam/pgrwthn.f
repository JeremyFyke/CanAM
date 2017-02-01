      SUBROUTINE PGRWTHN (TMAS,RESM,FRC,I0L,I0R,DP3L,DP3R,
     1                    DP3S,PN0,DRYDN,ILGA,LEVA,ITRS,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PARTICLE GROWTH FROM CONDENSATION OF AEROSOL MASS FOR PASSIVE
C     AEROSOL SPECIES WITHOUT CHANGE IN SPECIES MASS.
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
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC,ITRS) :: TMAS
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ITRS) :: RESM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC,ITRS) :: FRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0,DRYDN
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3L,DP3R,DP3S
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L,I0R
C
C-----------------------------------------------------------------------
C     * INITIALIZATION.
C
      TMAS=0.
C
C-----------------------------------------------------------------------
C     * CALCULATE NUMBER AND MASS IN EACH SECTION.
C
      DO IT=1,ITRS
        DO ISI=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
C
C          * CALCULATE CONTRIBUTION IN EACH SECTION FROM THE LEFT-HAND
C          * SIDE PART OF THE MODIFIED SECTION.
C
           IS=I0L(IL,L,ISI)
           IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY
     1                                                          )  THEN
C
C            * MASS SIZE DISTRIBUTION FROM
C            * M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
C
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             TMAS(IL,L,IS,IT)=TMAS(IL,L,IS,IT)+C0*DP3L(IL,L,ISI)
           ENDIF
C
C          * CALCULATE CONTRIBUTION IN EACH SECTION FROM THE RIGHT-HAND
C          * SIDE PART OF THE MODIFIED SECTION.
C
           IS=I0R(IL,L,ISI)
           IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY
     1       .AND. I0L(IL,L,ISI) /= IS                          )  THEN
C
C            * MASS SIZE DISTRIBUTION FROM
C            * M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
C
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             TMAS(IL,L,IS,IT)=TMAS(IL,L,IS,IT)+C0*DP3R(IL,L,ISI)
           ENDIF
        ENDDO
        ENDDO
        ENDDO
C
C-----------------------------------------------------------------------
C       * RESIDUUM DUE TO PARTICLES GROWING TO SIZES LARGER THAN
C       * THE SPECTRUM CUTOFF.
C
        DO ISI=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
           IS=I0R(IL,L,ISI)
           IF ( IS == (ISEC+1) .AND. PN0(IL,L,ISI) > YTINY ) THEN
C
C            * MASS SIZE DISTRIBUTION FROM
C            * M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
C
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             RESM(IL,L,IT)=RESM(IL,L,IT)+C0*DP3S(IL,L,ISI)
           ENDIF
        ENDDO
        ENDDO
        ENDDO
      ENDDO
C
      END SUBROUTINE PGRWTHN
