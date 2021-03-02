!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE ENER9 (TKINE,TCPT,TTOTE,TVOR2,TDIV2,TFICX,
     1                  TPHSX,XADD,XTG,XREF,ITRAC,NTRAC,ITRVAR,
     2                  TFICQ,QADD,
     3                  PG,CG,TG,UG,VG,PRESSG,MOIST,
     4                  DSGJ,DSHJ,ILG,LON,ILEV,LONSL,WJ,WX)
C
C     * APR 25/2010 - M.LAZARE. NEW VERSION FOR GCM15I:
C     *                         - PASSES IN XTG AND USES IT TO
C     *                           DO QUADRATURE FOR NEW OUTPUT
C     *                           FIELD TPHSX.
C     * DEC 07/2004 - M.LAZARE. PREVIOUS VERSION FOR GCM15C/D/E/F/G/H:
C     *                         - TFICQ,TFICX NOW DEFINED FOR EACH
C     *                           LEVEL (VERTICAL SUM NOW DONE IN
C     *                           NEW ENERSV9 LIKE OTHER FIELDS).
C     *                         - CALCULATION IS SAME NO MATTER
C     *                           WHAT CHOICE OF MOISTURE/TRACER
C     *                           VARIABLE (MUCH CLEANER).
C     * APR 01/2004 - M.LAZARE. PREVIOUS VERSION ENER7X FOR GCM15B.
C 
C     * THIS SUBROUTINE IS PURELY DIAGNOSTIC. 
C     * IN THE LATITUDE LOOP IT ACCUMULATES THE FOLLOWING:  
C     * 
C     * TKINE  = KINETIC ENERGY.
C     * TCPT   = CP*T, WILL FORM POTENTIAL ENERGY ONCE PHIS ADDED TO IT.
C     * TTOTE  = (UNUSED HERE). 
C     * TVOR2  = VORTICITY  SQUARED /2. 
C     * TDIV2  = DIVERGENCE SQUARED /2. 
C     * TFICQ  = TOTAL FICTITIOUS WATER VAPOUR ADDED TO FILL HOLES(Q) 
C     *        = TOTAL (E-P) (OTHERWISE). 
C     * TPHSX  = PHYSICS TRACER TENDENCIES.
C     * QADD   = FICTITIOUS WATER VAPOUR ADDED TO FILL HOLES(Q) 
C     *        = (E-P) (OTHERWISE). 
C     * WJ     = MULTIPLE-LATITUDE ARRAY OF GAUSSIAN WEIGHTS. 
C     * ILG    = FIRST DIMENSION OF REAL GRID ARRAYS. 
C     * LON    = NUMBER OF DISTINCT LONGITUDES. 
C     * LONSL  = NUMBER OF DISTINCT LONGITUDES IN A SINGLE LATITUDE. 
C     * JLAT   = INDEX OF CURRENT LATITUDE(S).
C     * MOIST  = MOISTURE VARIABLE. 
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C 
      REAL DSGJ  (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL DSHJ(ILG,ILEV)       !<Variable description\f$[units]\f$
      REAL XREF(NTRAC)          !<Variable description\f$[units]\f$
      REAL QADD(ILG,ILEV)       !<Variable description\f$[units]\f$
      REAL XADD(ILG,ILEV,NTRAC) !<Variable description\f$[units]\f$
      REAL XTG(ILG,ILEV,NTRAC)  !<Variable description\f$[units]\f$
      REAL TFICQ(ILEV)          !<Variable description\f$[units]\f$
      REAL TFICX(ILEV,NTRAC)    !<Variable description\f$[units]\f$
      REAL TPHSX(ILEV,NTRAC)    !<Variable description\f$[units]\f$
      REAL PG    (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL CG    (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL TG    (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL UG    (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL VG    (ILG,ILEV)     !<Variable description\f$[units]\f$
      REAL PRESSG(ILG)          !<Variable description\f$[units]\f$
      REAL*8 WJ(ILG)            !<Variable description\f$[units]\f$
      REAL TKINE(ILEV)          !<Variable description\f$[units]\f$
      REAL TCPT (ILEV)          !<Variable description\f$[units]\f$
      REAL TTOTE(ILEV)          !<Variable description\f$[units]\f$
      REAL TVOR2(ILEV)          !<Variable description\f$[units]\f$
      REAL TDIV2(ILEV)          !<Variable description\f$[units]\f$
C
C     * WORK ARRAY:
C
      REAL WX(ILG)              !<Variable description\f$[units]\f$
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
C 
      COMMON /PARAMS/ WW,TW,A,ASQ,GRAV,RGAS,RGOCP,RGOASQ,CPRES
      COMMON /PARAMS/ RGASV,CPRESV
C-----------------------------------------------------------------------
C     * SET UP ARRAY OF "EFFECTIVE" WEIGHTS USED IN QUADRATURE.
C
      DO 50 IL=1,LON
         WX(IL)=.5*WJ(IL)/REAL(LONSL)
   50 CONTINUE     
C 
C     * ACCUMULATE THE ENERGETICS.
C 
      DO 200 L=1,ILEV 
      DO IL=1,LON 
         TKINE(L)=TKINE(L) + DSGJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)* 
     1                        (UG(IL,L)**2+VG(IL,L)**2)*0.5 
         TCPT (L)=TCPT (L) + DSHJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)* 
     1                         TG(IL,L)*CPRES 
         TVOR2(L)=TVOR2(L) + DSGJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)* 
     1                        (PG(IL,L)**2)*0.5 
         TDIV2(L)=TDIV2(L) + DSGJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)* 
     1                        (CG(IL,L)**2)*0.5
      END DO
  200 CONTINUE
C 
C     * OBTAIN GLOBAL AVERAGE OF TFICQ (FOR EACH LEVEL).
C     * IF MOIST=4H   Q, THIS REPRESENTS FICTITIOUS MOISTURE SOURCE
C     * REQUIRED TO FILL HOLES. OTHERWISE, IT REPRESENTS PHYSICS 
C     * SOURCES/SINKS.
C 
      DO 330 L=1,ILEV
      DO IL=1,LON 
          TFICQ(L) = TFICQ(L) + DSHJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)*
     1                          QADD(IL,L)
      END DO
  330 CONTINUE
C 
C     * OBTAIN GLOBAL AVERAGE OF TFICX AND TPHSX (FOR EACH LEVEL).
C  
      IF(ITRAC.NE.0)THEN
       DO 350 N=1,NTRAC 
       DO L=1,ILEV
       DO IL=1,LON
         TFICX(L,N) = TFICX(L,N) + DSHJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)*
     1                             XADD(IL,L,N)
         TPHSX(L,N) = TPHSX(L,N) + DSHJ(IL,L)* PRESSG(IL)*(WX(IL)/GRAV)*
     1                             XTG (IL,L,N)
       END DO
       END DO
  350  CONTINUE 
      ENDIF
C 
      RETURN
C-----------------------------------------------------------------------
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
