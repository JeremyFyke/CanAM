!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE CORE15DI(J, JOFF,
     1  FOUR1D,   NLEVI,
     2 ITRSPEC, NTRSPEC,  
     3  ALFMOD,    SREF,    SPOW,    SMIN,   QMIN,
     4  FOURD1,  FOURD2,  FOURD3,  NLEVO1, NLEVO2,  NLEVO3             )
C
C     * JUL 27/2019 - M.LAZARE. Remove {COM,CSP,CSN} parmsub variables.
C     * MAY 04/2010 - M.LAZARE. NEW VERSION FOR GCM15I:
C     *                         - CALL TO NEW COM15I.
C     * FEB 23/2009 - M.LAZARE. PREVIOUS VERSION CORE15DH FOR GCM15H:
C     *                         - CALL TO NEW COM15H.
C     * DEC 21/2007 - M.LAZARE. PREVIOUS VERSION CORE15DG FOR GCM15G:
C     *                         - REVISED CALL TO NEW HSCALA5.
C     *                         - REMOVE CODE RELATED TO S/L. 
C     *                         - CALL TO NEW COM15G. 
C     * JUN 13/2006 - M.LAZARE. PREVIOUS VERSION CORE15DF FOR GCM15F:
C     *                         - QMIN PASSED IN AS WELL.
C     *                         - CALLS "COM15F" INSTEAD OF "COM13C".
C     *                         - CALLS NEW HSCALA4 WITH NO AH,BH,
C     *                           TGD,PRESSGD.
C     * MAY 07/2006 - M.LAZARE. PREVIOUS VERSION CORE15DC FOR GCM15E: 
C     *                         - BASED ON CORE15DB EXCEPT CALLS 
C     *                           HSCALA3 INSTEAD OF HSCALA2.
C     * FEB 21/2004 - M.LAZARE. PREVIOUS VERSION CORE15DB FOR GCM15D.
C     
C     * THIS ROUTINE DOES THE SPECTRAL TRANSFORM (SP->GG) COMPONENT
C     * OF THE NON-LINEAR DYNAMICS CORE. IT IS EXECUTED IN PARALLEL.
C     * WORK ARRAYS HAD TO BE MADE PRIVATE FOR EACH PROCESSOR.
C     * THE USE OF DYNAMIC MEMORY ALLOCATION FOR THESE ARRAYS PROVIDES 
C     * THAT AND ALSO A BETTER USE OF THE MEMORY. SOME WORK ARRAYS ARE 
C     * STILL DECLARED BY COMMON BLOCKS BUT THE USE OF "THREADPRIVATE"
C     * MAKES THEM PRIVATE TOO.
C
C     * DICTIONARY FOR THE ARGUMENTS OF THIS ROUTINE
C     * --------------------------------------------
C
C            ***  INPUT ARGUMENTS ***
C                 ---------------
C
C     -------------------------------------------------------------------
C
C         NAME       TYPE    SIGNIFICATION
C     * ---------  -------   ------------- 
C     * J        : INTEGER  : CURRENT LATITUDE SET INDEX.
C     *
C     * FOUR1D   : REAL     : FOURIER COMPONENTS OF PROGNOSTIC VARIABLES
C     *                       FOR THIS NODE LATITUDE SET (SIZE 
C     *                       (2,NLEVI,ILATD,ILHD)
C     * JOFF     : INTEGER  : OFFSET INTO NODE LATITUDE SPACE FOR A
C     *                       GIVEN TASK.
C     * ITRSPEC  : INTEGER  : SWITCH FOR SPECTRAL TRACERS.
C     * NTRSPEC  : INTEGER  : NUMBER OF SPECTRALLY-ADVECTED TRACERS.
C     * ALFMOD   : REAL     : WEIGHT USE IN VERTICAL DISCRETIZATION.
C     * SREF     : REAL     : REFERENCE MOISTURE VALUE FOR QHYB.
C     * SPOW     : REAL     : REFERENCE POWER    VALUE FOR QHYB.
C     * SMIN     : REAL     : MINIMUM   MOISTURE VALUE FOR QHYB.

C            ***  OUTPUT  ARGUMENTS ***
C                 -----------------

C     * FOURD1   : REAL     : FOURIER COMPONENTS OF VARIABLE SET #1
C     *                       FOR THIS NODE LATITUDE SET (SIZE 
C     *                       (2,NLEVO1,ILATD,ILHD)
C     * FOURD2   : REAL     : FOURIER COMPONENTS OF VARIABLE SET #2
C     *                       FOR THIS NODE LATITUDE SET (SIZE 
C     *                       (2,NLEVO2,ILATD,ILHD)
C     * FOURD3   : REAL     : FOURIER COMPONENTS OF VARIABLE SET #3
C     *                       FOR THIS NODE LATITUDE SET (SIZE 
C     *                       (2,NLEVO3,ILATD,ILHD)
C
C     -------------------------------------------------------------------
C
      USE MSIZES
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
C     * OUTPUT FOURIER ARRAYS (PASSED AND USED AS REAL).
C
      REAL FOURD1(2,NLEVO1,ILATD,ILHD)
      REAL FOURD2(2,NLEVO2,ILATD,ILHD)
      REAL FOURD3(2,NLEVO3,ILATD,ILHD)
C
C     * INPUT FOURIER ARRAY (PASSED AND USED AS REAL).
C
      REAL FOUR1D(2,NLEVI, ILATD,ILHD)	!<Variable description\f$[units]\f$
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

C     * DYNAMIC MEMORY POINTER FOR SCRATCH ARRAY "SC".

      REAL, ALLOCATABLE, DIMENSION(:) :: SC
C
C     * ASSOCIATED "ROW" VECTORS FOR MULTI-LATITUDE FORMULATION.
C
      REAL*8 COSJD(ILG_TD)

#include "com15i.h"
#include "com13dc.h"
C---------------------------------------------------------------------
C     * GET MEMORY DYNAMICALLY FOR THE SCRATCH ARRAY "SC".

      ALLOCATE(SC(LEN_MAXD))
C
C     * CALCULATE COSJD FOR EACH POINT IN A MULTI-LATITUDE FORMULATION.
C     * THIS IS USED FOR CONVERSION FROM MODEL <-> REAL WINDS.
C     * *** NOTE!!! *** NO CHAINING DONE FOR DYNAMICS!!!
C
      NI=0
      DO 110 NJ=1,NLATJD
          DO 100 I=1,LONSLD
              NI=NI+1 
              COSJD(NI) = CLD(NJ,J)
  100     CONTINUE      
  110 CONTINUE
C
C     * ZERO OUT TENDENCIES BEFORE STARTING TO ACCUMULATE.
C
      DO 260 L=1,ILEV
      DO 260 I=1,ILGD
          TTGD(I,L) = 0.
          UTGD(I,L) = 0.
          VTGD(I,L) = 0.
 260  CONTINUE 

      DO 265 L=1,LEVS
      DO 265 I=1,ILGD
          ESTGD(I,L) = 0.
 265  CONTINUE

      DO 270 N=1,NTRSPEC
      DO 270 L=1,ILEV
      DO 270 I=1,ILGD
          TRACTGD(I,L,N) = 0.
 270  CONTINUE
C
C     * COMPUTE GRID POINT VALUES FROM SPECTRAL COEFF.
C     * CONVERT WIND IMAGES TO REAL WINDS FOR NON-LINEAR DYNAMICS.
C
      CALL FOURF(PRESSGD,FOUR1D,NLEVI,
     1           ILHD,LONSLD,LMTOTAL,
     2           IFAXD,TRIGSD,NLATJD,ILATD,JOFF,
     3           SC(IXD(1)),SC(IXD(2))          )
      CALL IMVRAI2 (UGD,VGD,PSDLGD,PSDPGD,COSJD,ILGD,LOND,ILEV,A)
C
      DO 320 I=1,LOND
          PRESSGD(I)=EXP(PRESSGD(I))
  320 CONTINUE
C
C     * MAIN CALCULATIONS.
C
      CALL SIGCALH (
     1              DSGJ,DSHJ,DLNSGJ,
     2              D1SGJ,A1SGJ,B1SGJ,
     3              D2SGJ,A2SGJ,B2SGJ,
     4              ILGD, LOND, ILEV,
     5              PTOIT,
     6              PRESSGD,AG,BG,AH,BH,ALFMOD
     7              )
C
      CALL HSCALA5 (
     1              SC(ID(16)),ESGD,1,LOND,ILGD,ILEV,LEVS,
     2              MOIST,.TRUE.,SREF,SPOW,QMIN,SMIN)

      CALL DYNCAL4D(
     1              UTGD, VTGD, TTGD, ESTGD,  PSTGD, TRACTGD,
     2              XUTG, XVTG, EG,   TUTG,   TVTG,
     3              SUTG, SVTG,
     4              ILGD, LOND, ILEV, LEVS,ITRSPEC,  NTRSPEC,
     5              PGD,  CGD,  UGD,  VGD,     TGD,  ESGD, 
     6              PRESSGD, PSDLGD, PSDPGD, TRACGD,
     7              SC(ID( 1)),SC(ID( 2)),SC(ID( 3)),SC(ID( 4)),
     8              SC(ID( 5)),SC(ID(16)),SC(ID(17)),SC(ID(18)),
     9              SC(ID(19)), DSGJ, DSHJ, DLNSGJ,
     A              D1SGJ, A1SGJ, B1SGJ, D2SGJ, A2SGJ, B2SGJ,
     B              DB, D2B, 0., RGAS,RGASV,CPRES,CPRESV,GRAV,J)
C
C     * RESCALE TENDENCY TERMS IN OLD TRADITION.
C
      CALL VRAIMA3(VTGD,UTGD,TUTG,TVTG,EG,TTGD,SUTG,SVTG,XUTG,XVTG,
     1             ITRSPEC,NTRSPEC,ILGD,LOND,ILEV,LEVS,COSJD,A)
C
C     * FOURIER TRANSFORM OF DYNAMICS GRID TENDENCIES.
C  
      CALL FOURB(FOURD1,TTGD,NLEVO1,
     1           ILHD,NLATJD,ILATD,JOFF,LMTOTAL,
     2           LONSLD,IFAXD,TRIGSD,
     3           SC(IXD(1)),SC(IXD(2))               )
      CALL FOURB(FOURD2,TVTG,NLEVO2,
     1           ILHD,NLATJD,ILATD,JOFF,LMTOTAL,
     2           LONSLD,IFAXD,TRIGSD,
     3           SC(IXD(1)),SC(IXD(2))               )
      CALL FOURB(FOURD3,TUTG,NLEVO3,
     1           ILHD,NLATJD,ILATD,JOFF,LMTOTAL,
     2           LONSLD,IFAXD,TRIGSD,
     3           SC(IXD(1)),SC(IXD(2))               )

      DEALLOCATE(SC)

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
