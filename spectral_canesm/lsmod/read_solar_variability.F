#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      subroutine read_solar_variability()

! Purpose:
!
!-----------------------------------------------------------
! Read in the greenhouse gas time-series file selected.
!-----------------------------------------------------------

! Method:
!
!-----------------------------------------------------------
! Read in all data from the specified file.  The expectation
! is that the following data will be in the file in the 
! following order with the following variable names.
!
! It is also assumed that the time-series are "padded" with an
! extra points at the beginning and end so the values can be
! interpolated.
!
! YRFR - Years associated with each time-series as year fractions
!        i.e., 1990.5
! B101 - Solar irradiance anomaly for band 1, quadrature point 1
! B102 - Solar irradiance anomaly for band 1, quadrature point 2
! B103 - Solar irradiance anomaly for band 1, quadrature point 3
! B104 - Solar irradiance anomaly for band 1, quadrature point 4
! B105 - Solar irradiance anomaly for band 1, quadrature point 5
! B106 - Solar irradiance anomaly for band 1, quadrature point 6
! B107 - Solar irradiance anomaly for band 1, quadrature point 7
! B108 - Solar irradiance anomaly for band 1, quadrature point 8
! B109 - Solar irradiance anomaly for band 1, quadrature point 9
! BND2 - Solar irradiance anomaly for band 2
! BND3 - Solar irradiance anomaly for band 3
! BND4 - Solar irradiance anomaly for band 4
      
      USE SOLVAR, ONLY : SV_NTS_MAX, SV_NTS, SOLVTS, SV_BNDNAMES, 
     &                   SV_SUBANDS, SOLVTIMES
      
      IMPLICIT NONE

! INPUT

! OUTPUT

! LOCAL

! ARRAY

      INTEGER :: IBUF(8), IDAT(1)
      COMMON /ICOM/ IBUF,IDAT

      REAL, DIMENSION(SV_NTS_MAX) :: SV_WRK
      
! SCALAR

      INTEGER :: 
     & NUSV,
     & NEWUNIT,
     & NC4TO8,
     & IBND
      
      LOGICAL :: 
     & FOUND,
     & OK
     
      CHARACTER*4 :: SV_IB3
     
      ! Open the solar variability file.
      INQUIRE(FILE='SOLVAR',EXIST=FOUND)
      IF (FOUND) THEN
        NUSV=NEWUNIT(70)
        OPEN(NUSV,FILE='SOLVAR',FORM='UNFORMATTED')
      ELSE
        WRITE(6,*)'FILE SOLVAR IS MISSING.'
        CALL XIT('GCM:SOLV',-1)
      ENDIF

      ! Loop over each of the bands represented in the solar variability dataset.
      
      DO IBND = 1, SV_SUBANDS
        ! Get the current solar variability band name
        SV_IB3 = SV_BNDNAMES(IBND)
        
        ! Read the data from file.
        SV_WRK(:) = 0.0
        CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,
     &               NC4TO8(SV_IB3(1:4)),-1,IBUF,2*SV_NTS_MAX,OK)
        IF (.NOT.OK) CALL XIT('GCM:SOLV',-2)
        IF (IBUF(5).GT.SV_NTS_MAX) THEN
        WRITE(6,*)
     &   'INCREASE THE VALUE OF SV_NTS_MAX IN MODULE SOLVAR',
     &   ' TO AT LEAST ',IBUF(5)
          CALL XIT('GCM:SOLV',-3)
        ENDIF

        ! Put the data for this particular band into an array holding the data
        ! for all of the solar variability.
        SOLVTS(IBND,1:IBUF(5)) = SV_WRK(1:IBUF(5))

      ENDDO

      REWIND(NUSV)
      SV_WRK(:) = 0.0
      CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,NC4TO8("YRFR"),
     &             -1,IBUF,2*SV_NTS_MAX,OK)
      IF (.NOT.OK) CALL XIT('GCM:SOLV',-4)

      ! The times from the file are in fraction of year.
      SOLVTIMES(1:IBUF(5)) = SV_WRK(1:IBUF(5))
      
      ! The number of points in the time-series.
      SV_NTS = IBUF(5)
      
      ! Close up the solar variability file.
      CLOSE(NUSV)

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
