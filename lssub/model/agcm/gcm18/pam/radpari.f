      SUBROUTINE RADPARI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,
     1                   PIWETRC,PIDDN,PIRE,PIVE,PILOAD,
     2                   PIFRC,FR1,FR2,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     RADIATION PARAMETERS (LOAD, EFFECTIVE RADIUS, EFFECTIVE VARIANCE).
C
C     HISTORY:
C     --------
C     * NOV 21/2012 - K. VON SALZEN    REMOVE EXTERNALLY MIXED AEROSOL
C     * JAN 17/2012 - K. VON SALZEN    BASED ON SSRAD
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                PINUM,PIMAS,PIWETRC,PIDDN,
     2                                PIN0,PIPSI,PIPHI0,PIPHIS0,PIDPHI0
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: PIRE,PIVE,PILOAD,FR1,
     1                                            FR2
      REAL,  DIMENSION(ILGA,LEVA) :: TRE,TVE,TLOAD,ATMP1,ATMP2,ATMP3
C
C-----------------------------------------------------------------------
C     * INITIALIZATIONS.
C
      IF ( KINT > 0 ) THEN
        FR1=1.
        FR2=0.
        PILOAD=0.
        PIRE=0.
        PIVE=0.
      ENDIF
C
C     * INTERNALLY MIXED AEROSOL.
C
      IF ( KINT > 0 ) THEN
        CALL EFFRV(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0,
     1             PIWETRC,PIDRYRC,PIDDN,TLOAD,TRE,TVE,ILGA,LEVA,
     2             ISAINT)
        PILOAD=TLOAD
        PIRE=TRE
        PIVE=TVE
C
C       * MASS FRACTIONS FOR AMMONIUM SULPHATE AND BLACK CARBON.
C
        ATMP1=0.
        ATMP2=0.
        ATMP3=0.
        DO IS=1,ISAINT
          ATMP1=ATMP1+PIMAS(:,:,IS)
        ENDDO
        IF ( KINTSO4 > 0 ) THEN
          DO IS=1,ISAINT
            ATMP2=ATMP2+PIMAS(:,:,IS)*PIFRC(:,:,IS,KINTSO4)
          ENDDO
        ENDIF
        IF ( KINTBC > 0 ) THEN
          DO IS=1,ISAINT
            ATMP3=ATMP3+PIMAS(:,:,IS)*PIFRC(:,:,IS,KINTBC)
          ENDDO
        ENDIF
        WHERE ( ATMP1 > YTINY )
          FR1=MAX(ATMP2/ATMP1,0.)
          FR2=MAX(ATMP3/ATMP1,0.)
        ENDWHERE
        ATMP1=FR1+FR2
        WHERE ( ATMP1 > .9999 )
          ATMP2=1./ATMP1
          FR1=FR1*ATMP2
          FR2=FR2*ATMP2
        ENDWHERE
      ENDIF
C
      END SUBROUTINE RADPARI
