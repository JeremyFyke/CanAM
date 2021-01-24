!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE SOLVAR
        INTEGER, PARAMETER :: SV_NTS_MAX=5414
        INTEGER, PARAMETER :: SV_SUBANDS=12
        REAL, DIMENSION(SV_SUBANDS,SV_NTS_MAX) :: SOLVTS
        REAL*8, DIMENSION(SV_NTS_MAX) :: SOLVTIMES
        REAL, SAVE, DIMENSION(SV_SUBANDS) :: SOLV=0.0
        INTEGER, SAVE :: SV_NTS
        CHARACTER(LEN=4), PARAMETER, DIMENSION(SV_SUBANDS) :: 
     &  SV_BNDNAMES = (/"B101","B102","B103","B104","B105","B106","B107",
     &                  "B108","B109","BND2","BND3","BND4"/)
      END MODULE SOLVAR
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
