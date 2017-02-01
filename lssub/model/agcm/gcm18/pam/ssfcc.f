      SUBROUTINE SSFCC (PN0,PHI0,PSI,ZSPD,FWAT,ILGA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     CACULATION OF SEA SALT CONCENTRATIONS IN FIRST MODEL LAYER
C
C     HISTORY:
C     --------
C     * FEB 05/2015 - M.LAZARE/     NEW VERSION FOR GCM18:
C     *               K.VONSALZEN.  - FWAT PASSED IN INSTEAD OF {GC,MASK},
C     *                             - CHANGE TO "PHI0" VALUE.
C     *                             - TUNESS INCREASED FROM 6 TO 12.
C     * NOV 14/2013 - M.LAZARE.     TUNESS CHANGED TO VALUE OF 6.
C     * JUN 14/2007 - K.VONSALZEN   REVISED FOR NEW PLA FRAMEWORK.
C     * APR 19/2005 - X.Y. MA       NEW
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ZSPD,FWAT
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PN0,PHI0,PSI
C
      REAL, PARAMETER :: TUNESS=12.
C-----------------------------------------------------------------------
C     * INITIALIZATION OF PLA PARAMETERS.
C
      PN0 =0.
      PHI0=YNA
      PSI =YNA
C
C     * WIND-SPEED DEPENDENT PLA PARAMETERS BASED ON PARAMETERIZATION
C     * BY LEWIS AND SCHWARTZ. A GROWTH FACTOR OF 2.1859 IS ASSUMED
C     * TO CONVERT THE PARTICLE SIZE AT 80% TO 0% RELATIVE HUMIDITY.
C
      DO IL=1,ILGA
        IF (FWAT(IL).GT.0.) THEN
          PN0 (IL,:)=TUNESS*30400.*ZSPD(IL)**2
          PHI0(IL,:)=-0.3085E+01
C          PHI0(IL,:)=-0.2679E+01
C          PHI0(IL,:)=-0.2391E+01
C          PHI0(IL,:)=-0.1986E+01
          PSI (IL,:)=0.4716E+00
        ENDIF
      ENDDO
C
      END SUBROUTINE SSFCC
