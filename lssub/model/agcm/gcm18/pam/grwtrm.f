      SUBROUTINE GRWTRM(CNDGP,CGR1,CGR2,CT1,CT2,PN0,ANUM,WETRC,
     1                  DRYRC,DRYR,DDN,PHI0,PSI,PHISS,DPHIS,
     2                  FRP,DFSO4,RHOA,LEVA,ILGA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     RATE COEFFICIENT FOR CONDENSATION OF H2SO4 ONTO PRE-EXISTING
C     AEROSOL (CNDGP, IN 1/S).
C
C     HISTORY:
C     --------
C     * NOV 17/2006 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) ::
     1                                          CNDGP,CGR1,CGR2,CT1,CT2
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::
     1                                          ANUM,WETRC,DDN,PHI0,
     2                                          PSI,PHISS,DPHIS,PN0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: FRP,DFSO4,RHOA
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC
      REAL, INTENT(IN), DIMENSION(ISEC+1) :: DRYR
C
C     * INTRINSIC FUNCTIONS.
C
      ZFN(AG1)=(1.+AG1)/(1.+1.71*AG1+1.33*AG1*AG1)
      ZAN(AG1,AG2)=1./(1.+1.33*AG1*AG2*(1./ACE-1.))
C
C-----------------------------------------------------------------------
C
      CGR1=0.
      CGR2=0.
      CT1=0.
      CT2=0.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY ) THEN
          FGR=WETRC(IL,L,IS)/DRYRC(IS)
C
C         * TERM A*F IN GROWTH EQUATION AT LOWER AND UPPER BOUNDARIES
C         * OF THE SECTION FROM LINEARIZATION.
C
          WETRL=FGR*DRYR(IS)
          AKNL=FRP(IL,L)/WETRL
          FNL=ZFN(AKNL)
          ANL=ZAN(AKNL,FNL)
          WETRR=FGR*DRYR(IS+1)
          AKNR=FRP(IL,L)/WETRR
          FNR=ZFN(AKNR)
          ANR=ZAN(AKNR,FNR)
          AFL=FNL*ANL
          DR=DRYR(IS+1)-DRYR(IS)
          DAFDR=(FNR*ANR-AFL)/DR
C
C         * TERMS FOR CALCULATION OF SECTION-MEAN CONDENSATION RATE.
C
          CTERM=4.*YPI*DFSO4(IL,L)*FGR*RHOA(IL,L)
          CT1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CT2(IL,L,IS)=CTERM*DAFDR
C
C         * TERMS FOR CALCULATION OF GROWTH FACTOR.
C
          CTERM=DFSO4(IL,L)*FGR*WAMSUL/(DDN(IL,L,IS)*WH2SO4)
          CGR1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CGR2(IL,L,IS)=CTERM*DAFDR
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      RMOM1=1.
      RMOM2=2.
      CNDGP=PN0*(CT1*SDINT(PHI0,PSI,RMOM1,PHISS,DPHIS,ILGA,LEVA,ISEC)
     1          +CT2*SDINT(PHI0,PSI,RMOM2,PHISS,DPHIS,ILGA,LEVA,ISEC))
      CNDGP=MAX(0.,CNDGP)
C
      END SUBROUTINE GRWTRM
