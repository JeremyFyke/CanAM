      SUBROUTINE NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0,
     1                    PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN,
     2                    PINUM,PIMAS,PIFRC,
     3                    CNR,CMR,RN1R,RM1R,VN1R,VM1R,
     4                    RN2R,RM2R,VN2R,VM2R,VI,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     TRANSFORMATION OF NUMBER AND MASS TO PLA PARAMETERS, INCLUDING
C     CALCULATION OF AEROSOL DENSITY FOR INTERNALLY MIXED AEROSOL AND
C     MASS AND NUMBER CORRECTIONS, IF NECESSARY.
C
C     HISTORY:
C     --------
C     * FEB 04/2015 - K.VONSALZEN   COSMETIC CHANGE FOR GCM18:
C     *                             PENUM,PEMAS AND PINUM,PIMAS DECLARED
C     *                             WITH INTENT(INOUT) INSTEAD OF INTENT(IN).
C     * MAY 26/2010 - K.VONSALZEN   CHANGE ARGUMENT LIST
C     * JAN 12/2009 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) ::   CNR,CMR,RN1R,RM1R,
     1                                               RN2R,RM2R
      REAL, INTENT(INOUT), DIMENSION(ILGA) ::        VN1R,VM1R,VN2R,
     1                                               VM2R
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                                             PENUM,PEMAS
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PINUM,PIMAS
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                                             PEN0,PEPHI0,PEPSI
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PIN0,PIPHI0,PIPSI,
     2                                             PIDDN
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VI
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                                             PEDDN,PEPHIS0,PEDPHI0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PIPHIS0,PIDPHI0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
      REAL, DIMENSION(ILGA,LEVA) :: CORN,CORM,RESN,RESM,CORNT,CORMT,
     1                              RESNT,RESMT
      LOGICAL :: KARGS1,KARGS2
C
C-----------------------------------------------------------------------
C     * UPDATE DRY PARTICLE DENSITY (INTERNALLY MIXED AEROSOL).
C
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,ILGA,LEVA)
C
C-----------------------------------------------------------------------
C     * INITIALIZATIONS.
C
      KARGS1=.TRUE.
      KARGS2=.TRUE.
C
      CORN=0.
      CORM=0.
      RESN=0.
      RESM=0.
C
C-----------------------------------------------------------------------
C     * AEROSOL NUMBER AND MASS ADJUSTMENTS.
C
      IF ( ISAEXT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PENUM,PEMAS,PEDDN,
     1              PEISMIN,PEISMAX,PEPHISS,PEDPHIS,ILGA,LEVA,ISAEXT)
        CORN=CORN+CORNT
        CORM=CORM+CORMT
        RESN=RESN+RESNT
        RESM=RESM+RESMT
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PINUM,PIMAS,PIDDN,
     1              PIISMIN,PIISMAX,PIPHISS,PIDPHIS,ILGA,LEVA,ISAINT)
        CORN=CORN+CORNT
        CORM=CORM+CORMT
        RESN=RESN+RESNT
        RESM=RESM+RESMT
      ENDIF
C
C     * DIAGNOSE NUMBER AND MASS CORRECTION TERMS.
C
      IF ( KARGS1 ) THEN
        CNR=CNR+CORN
        CMR=CMR+CORM
        RN1R=RN1R+RESN
        RM1R=RM1R+RESM
        DO L=1,LEVA
          VN1R(:)=VN1R(:)+VI(:,L)*RESN(:,L)
          VM1R(:)=VM1R(:)+VI(:,L)*RESM(:,L)
        ENDDO
      ENDIF
C
C     * UPDATE BASIC PLA PARAMETERS.
C
      IF ( ISAEXT > 0 ) THEN
        CALL NM2PLA(PEN0,PEPHI0,PEPSI,RESN,RESM,PENUM,PEMAS,
     1              PEDDN,PEPHISS,PEDPHIS,PEPHIS0,PEDPHI0,
     2              ILGA,LEVA,ISAEXT,KPEXT)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL NM2PLA(PIN0,PIPHI0,PIPSI,RESN,RESM,PINUM,PIMAS,
     1              PIDDN,PIPHISS,PIDPHIS,PIPHIS0,PIDPHI0,
     2              ILGA,LEVA,ISAINT,KPINT)
      ENDIF
C
C     * DIAGNOSE NUMBER AND MASS CORRECTION TERMS.
C
      IF ( KARGS2 ) THEN
        RN2R=RN2R+RESN
        RM2R=RM2R+RESM
        DO L=1,LEVA
          VN2R(:)=VN2R(:)+VI(:,L)*RESN(:,L)
          VM2R(:)=VM2R(:)+VI(:,L)*RESM(:,L)
        ENDDO
      ENDIF
C
      END SUBROUTINE NM2PARX
