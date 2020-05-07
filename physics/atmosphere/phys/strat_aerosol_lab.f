!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE STRAT_AEROSOL_LAB(LSA,LEVSA,IVTAU)
  
C     * DEC 20/2016 - J. COLE
C 
C     * DEFINES LEVEL INDEX VALUES FOR INPUT STRATOSPHERIC AEROSOL FIELDS.

      IMPLICIT NONE

! OUTPUT DATA
      INTEGER, INTENT(OUT), DIMENSION(LEVSA) :: LSA     !<Variable description\f$[units]\f$

! INPUT DATA
      INTEGER, INTENT(IN) :: LEVSA      !<Variable description\f$[units]\f$
      INTEGER, INTENT(IN) :: IVTAU      !<Variable description\f$[units]\f$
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

! LOCAL DATA
      INTEGER ::
     & L

      DO L=1,LEVSA
         LSA(L)=L 
      END DO ! L
  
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
