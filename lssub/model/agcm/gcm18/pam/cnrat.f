      SUBROUTINE CNRAT(RATP0,IRDS,AK,BK,ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     SELECTION OF APPROPRIATE LOOK-UP-TABLE FOR GIVEN KOEHLER TERMS
C     FOR DROPLET GROWTH CALCULATIONS.
C
C     HISTORY:
C     --------
C     * AUG 11/2006 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE CNPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      LOGICAL, PARAMETER :: KIO=.FALSE.
C      LOGICAL, PARAMETER :: KIO=.TRUE.
      INTEGER, PARAMETER :: IOF=50
C
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: AK
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: BK
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: IRDS
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: RATP0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: RAT0,RDIFF,RDIFFT
C
C-----------------------------------------------------------------------
C     * ALLOCATE WORK ARRAYS.
C
      ALLOCATE(RAT0  (ILGA,LEVA,ISEC))
      ALLOCATE(RDIFF (ILGA,LEVA,ISEC))
      ALLOCATE(RDIFFT(ILGA,LEVA,ISEC))
C
C-----------------------------------------------------------------------
C     * KOEHLER PARAMETER RATIO TO DETERMINE THE APPROPRIATE DATA TABLE.
C     * THE APPROACH IS TO SELECT THE TABLE THAT PRODUCES THE BEST
C     * AGREEMENT FOR THE PARAMETER RATIO.
C
      RAT0=YNA
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ABS(BK(IL,L,IS)-YNA) > YSMALL ) THEN
          RAT0(IL,L,IS)=BK(IL,L,IS)/(2.*AK(IL,L))
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      RDIFF=YLARGE
      RATP0=YNA
      IRDS=IDEF
      DO IRAT=1,IRDP
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ABS(RAT0(IL,L,IS)-YNA) > YSMALL ) THEN
          RDIFFT(IL,L,IS)=ABS(RAT0(IL,L,IS)-RATP(IRAT))
          IF ( RDIFFT(IL,L,IS) < RDIFF(IL,L,IS) ) THEN
            RDIFF(IL,L,IS)=RDIFFT(IL,L,IS)
            IRDS(IL,L,IS)=IRAT
            RATP0(IL,L,IS)=RATP(IRAT)
          ENDIF
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C     * WRITE OUT POINTS.
C
      IF ( KIO ) THEN
        DO IS=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
          WRITE(IOF,
     1      '(A30,I3,1X,I3,1X,I3,I3,E10.4,1X,E10.4,1X,E10.4,1X,E10.4)')
     2           'IL,L,IS,IRDS,RAT0,RATP0,AK,BK=',IL,L,IS,
     3           IRDS(IL,L,IS),RAT0(IL,L,IS),RATP0(IL,L,IS),
     4           AK(IL,L),BK(IL,L,IS)
        ENDDO
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAYS.
C
      DEALLOCATE(RAT0)
      DEALLOCATE(RDIFF)
      DEALLOCATE(RDIFFT)
C
      END SUBROUTINE CNRAT
