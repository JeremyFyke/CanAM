!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE OIFPRP10(SNO,EVAPF,QG,ALBS,DENS,                   !output
     1                    SNOW,GT,GC,PS,                            !input
     2                    DELT,ILG,IS,IF)
C
C     * Feb 13/21 - M.Lazare. Pass in snow density and define to LIM2
C     *                       value when new snow falls. 
C     * May 06/14 - M.Lazare. New version for gcm18+:
C     *                       Based on oifprp9 but only calculations
C     *                       left are for EVAPF,QG, updating
C     *                       SNO with SNOW over seaice.
C     *                       The updating of RUNOFF with RAIN over
C     *                       seaice has been moved out to sfcproc2
C     *                       before the call to OIFPST9.
C     *                       All albedo calculations have
C     *                       been moved to SNOSICA for seaice and
C     *                       to OCNALB for open water.
C
C     * PERFORMS PRELIMINARY CALCULATIONS OVER OPEN WATER AND SEA-ICE.
C
      IMPLICIT NONE
C 
C     * OUTPUT OR I/O FIELDS:
C
      REAL   SNO    (ILG)       !<Variable description\f$[units]\f$
      REAL   EVAPF  (ILG)       !<Variable description\f$[units]\f$
      REAL   QG     (ILG)       !<Variable description\f$[units]\f$
      REAL   ALBS   (ILG)       !<Variable description\f$[units]\f$
      REAL   DENS   (ILG)       !<Variable description\f$[units]\f$      
C
C     * INPUT FIELDS:
C
      REAL   SNOW   (ILG)       !<Variable description\f$[units]\f$
      REAL   GT     (ILG)       !<Variable description\f$[units]\f$
      REAL   GC     (ILG)       !<Variable description\f$[units]\f$
      REAL   PS     (ILG)       !<Variable description\f$[units]\f$
C
      REAL DELT         !<Variable description\f$[units]\f$
      REAL FRACW        !<Variable description\f$[units]\f$
      INTEGER ILG       !<Variable description\f$[units]\f$
      INTEGER IS        !<Variable description\f$[units]\f$
      INTEGER IF        !<Variable description\f$[units]\f$
      INTEGER I         !<Variable description\f$[units]\f$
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


      REAL A,B,EPS1,EPS2,T1S,T2S,AI,BI,AW,BW,SLPE
      COMMON /EPS/ A,B,EPS1,EPS2               
      COMMON /HTCP  / T1S,T2S,AI,BI,AW,BW,SLPE               
C
C     * PARAMETERS USED IN NEW SATURATION VAPOUR PRESSURE FORMULATION.
C
      REAL RW1,RW2,RW3,RI1,RI2,RI3
      COMMON /ESTWI/ RW1,RW2,RW3,RI1,RI2,RI3
C
C     * IN-LINE FUNCTIONS:
C
C     * COMPUTES THE SATURATION VAPOUR PRESSURE OVER WATER OR ICE.             
C
      REAL TTT,UUU,ESW,ESI,ESTEFF,Q,EEE,P,EST
      ESW(TTT)    = EXP(RW1+RW2/TTT)*TTT**RW3
      ESI(TTT)    = EXP(RI1+RI2/TTT)*TTT**RI3
      ESTEFF(TTT,UUU) = UUU*ESW(TTT) + (1.-UUU)*ESI(TTT)
      Q(EEE,P,EPS1,EPS2)=EPS1*EEE/(P-EPS2*EEE)               
C-----------------------------------------------------------------------
      DO 100 I=IS,IF
C                                                                             
C       * GROUND EVAPORATION EFFICIENCY.                                       
C       * =1. OVER OPEN WATER AND PACK ICE, GC=0.,1.                          
C
        EVAPF(I)=1.                               
C
C       * SATURATION SPECIFIC HUMIDITY AT GROUND TEMPERATURE AND PRESSURE.
C       * COMPUTE THE FRACTIONAL PROBABILITY OF WATER PHASE EXISTING
C       * AS A FUNCTION OF TEMPERATURE (FROM ROCKEL,                  
C       * RASCHKE AND WEYRES, BEITR. PHYS. ATMOSPH., 1991.)                    
C
        FRACW = 1.
        IF(GT(I).LT.T1S)          THEN
          FRACW = 0.0059+0.9941*EXP(-0.003102*(T1S-GT(I))**2)
        ENDIF      
        EST=ESTEFF(GT(I),FRACW)
        QG(I)=Q(EST, .01*PS(I), EPS1, EPS2)                                
C
C       * UPDATE SNOW AMOUNT AND POSSIBLY SNOW ALBEDO AND SNOW DENSITY.
C       * SNOW ACCUMULATES OVER PACK ICE.
C       * Set density of snow to 330 kg/m^3 to match that in LIM2.
C     
        IF(GC(I).EQ.1.)                                          THEN
          DENS(I)=0.
          IF(SNOW(I).GT.0.)                                  THEN
            SNO(I)=SNO(I)+SNOW(I)*DELT
            ALBS(I)=0.84
          ENDIF
          IF(SNO(I).GT.0.)                                   THEN
            DENS(I)=330. 
          ENDIF
        ENDIF
  100 CONTINUE
C--------------------------------------------------------------------
      RETURN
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
