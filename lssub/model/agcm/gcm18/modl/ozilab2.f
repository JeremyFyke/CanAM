      SUBROUTINE OZILAB2(LO,LEVOZ,IOZTYP)
  
C     * JUN 28/2009 - M.LAZARE. NEW VERSION FOR GCM15I:
C     *                         - FOR RANDEL OZONE DATA (IOZTYP=4),
C     *                           USE ACTUAL PRESSURE LEVELS RATHER
C     *                           THAN {1,LEVOZ}. 
C     *                           **NOTE**! EXTRA FIELD IOZTYP PASSED IN!
C     * APR 30/2003 - M.LAZARE. PREVIOUS VERSION OZILAB UP TO GCM15H.
C 
C     * DEFINES LEVEL INDEX VALUES FOR INPUT OZONE FIELDS.
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)                                         
C 
      INTEGER LO(LEVOZ)
C
C     * PRESSURE-LEVEL DATA FOR IOZTYP=4 (RANDEL).
C
      INTEGER P(24)
C
      DATA P/
     &  -100, -150, -200, -300, -500,
     &  -700,   10,   15,   20,   30,  
     &    50,   70,   80,  100,  150,
     &   200,  250,  300,  400,  500,  
     &   600,  700,  850, 1000/   
C-----------------------------------------------------------------------
      IF(IOZTYP.EQ.4)                         THEN
        DO 100 L=1,LEVOZ
          LO(L)=P(L) 
  100   CONTINUE
      ELSE
        DO 200 L=1,LEVOZ
          LO(L)=L 
  200   CONTINUE
      ENDIF
  
      RETURN
      END 
