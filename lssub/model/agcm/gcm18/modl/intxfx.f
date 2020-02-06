!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE INTXFX(XSFXPAM,XSFXPAK,XSFXPAL,XSFXROW,XSFXROL,
     1                  NPPS,NPGG,LON,LAT,MDAY1,IDAY,MDAY,GG) 
C 
C     * NOV 05/97 - M.HOLZER. INTERPOLATES SURFACE TRACER FLUX TO GET
C     *                       THE FLUX AT THE FIRST TIME STEP.     
C     *                       BASED ON ROUTINE INTGT. 
C
C     * INTERPOLATE XSFX FOR DAY=IDAY (INTO XSFXPAM), BETWEEN 
C     * MDAY1 (INTO XSFXPAK) AND MDAY (INTO XSFXPAL).
C 
      IMPLICIT NONE
      REAL XSFXPAK(1)   !<Variable description\f$[units]\f$
      REAL XSFXPAL(1)   !<Variable description\f$[units]\f$
      REAL XSFXROW(1)   !<Variable description\f$[units]\f$
      REAL XSFXROL(1)   !<Variable description\f$[units]\f$
      REAL XSFXPAM(1)   !<Variable description\f$[units]\f$
      REAL GG(1)        !<Variable description\f$[units]\f$
      INTEGER NPPS      !<Variable description\f$[units]\f$
      INTEGER NPGG      !<Variable description\f$[units]\f$
      INTEGER LON       !<Variable description\f$[units]\f$
      INTEGER LAT       !<Variable description\f$[units]\f$
      INTEGER MDAY1     !<Variable description\f$[units]\f$
      INTEGER IDAY      !<Variable description\f$[units]\f$
      INTEGER MDAY      !<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

      REAL DAY1, DAY2, DAY3
      REAL W1, W2
      REAL FLOAT
      INTEGER I, J
C---------------------------------------------------------------------
      DAY1=FLOAT(MDAY1) 
      DAY2=FLOAT(IDAY)
      DAY3=FLOAT(MDAY)
      IF(DAY2.LT.DAY1) DAY2=DAY2+365. 
      IF(DAY3.LT.DAY2) DAY3=DAY3+365. 
      W1=(DAY2-DAY1)/(DAY3-DAY1)
      W2=(DAY3-DAY2)/(DAY3-DAY1)
      WRITE(6,6000) IDAY,MDAY1,MDAY,W1,W2 
C 
C 
      DO 200 J=1,LAT
        CALL UPGR(XSFXROW,LON,XSFXPAK,J,NPPS,GG)
        CALL UPGR(XSFXROL,LON,XSFXPAL,J,NPPS,GG)
C 
        DO 100 I=1,LON
          XSFXROW(I)=W1*XSFXROL(I) + W2*XSFXROW(I)
  100   CONTINUE
C 
        CALL PKGR(XSFXPAM,J,XSFXROW,LON,NPPS,GG)
  200 CONTINUE
      RETURN
C---------------------------------------------------------------------- 
 6000 FORMAT(' INTERPOLATING FOR', I5, ' BETWEEN', I5, ' AND',
     1       I5, ' WITH WEIGHTS=', 2F7.3)
      END 
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.  
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
