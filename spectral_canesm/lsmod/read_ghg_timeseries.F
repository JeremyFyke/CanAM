!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE READ_GHG_TIMESERIES()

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
!  CO2 - Carbon dioxide
!  CH4 - Methane
!  N2O - Nitrous Oxide
! CE11 - Effective CFC-11
! CF11 - CFC-11
! CF12 - CFC-12
! F113 - CFC-113
! F114 - CFC-114
!-----------------------------------------------------------

      USE ghgts2_defs

      IMPLICIT NONE

! INPUT

! OUTPUT

! LOCAL

! ARRAY

      REAL :: WRK(MAX_GHG_SCN)
      INTEGER :: IBUF(8), IDAT(2*MAX_GHG_SCN)
      COMMON /ICOM/ IBUF,IDAT

! SCALAR

      INTEGER :: 
     & NUGHG,
     & NEWUNIT,
     & NC4TO8
      
      LOGICAL :: 
     & FOUND,
     & OK

! Open the file

      INQUIRE(FILE=ghgts_fn,EXIST=FOUND)

      IF (FOUND) THEN
         NUGHG=NEWUNIT(70)
         OPEN(NUGHG,FILE=ghgts_fn,FORM='UNFORMATTED')
      ELSE
         WRITE(6,*)'FILE GHGTS IS MISSING.'
         CALL XIT('GCM:GHGTS',-1)
      ENDIF

! Read in the time

      GHGTS_TIME(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_TIME,NC4TO8("TIME"),-1,NC4TO8("YRFR"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT. OK) CALL XIT('GCM:GHGTS',-2)

      IF (IBUF(5) > max_ghg_scn ) THEN
         WRITE(6,*)
     &       'INCREASE THE VALUE OF MAX_GHG_SCN IN MODULE GHGTS2_DEFS',
     &       ' TO AT LEAST ',IBUF(5)
         CALL XIT('GCM:GHGTS',-3)
      ENDIF

! Set the number of timesteps to IBUF(5) for all gases
! Note that "f11" will cover CFC-11 and effective CFC-11
      n_co2_scn  = IBUF(5)
      n_ch4_scn  = IBUF(5)
      n_n2o_scn  = IBUF(5)
      n_f11_scn  = IBUF(5)
      n_f12_scn  = IBUF(5)
      n_f113_scn = IBUF(5)
      n_f114_scn = IBUF(5)
      
! Now read in the gases from the file

! CO2
      GHGTS_CO2(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_CO2,NC4TO8("TIME"),-1,NC4TO8(" CO2"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! CH4
      GHGTS_CH4(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_CH4,NC4TO8("TIME"),-1,NC4TO8(" CH4"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-6)

! N2O
      GHGTS_N2O(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_N2O,NC4TO8("TIME"),-1,NC4TO8(" N2O"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! CE11
      GHGTS_E11(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_E11,NC4TO8("TIME"),-1,NC4TO8("CE11"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! CF11
      GHGTS_F11(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_F11,NC4TO8("TIME"),-1,NC4TO8("CF11"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! CF12
      GHGTS_F12(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_F12,NC4TO8("TIME"),-1,NC4TO8("CF12"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! F113
      GHGTS_F113(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_F113,NC4TO8("TIME"),-1,NC4TO8("F113"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

! F114
      GHGTS_F114(:) = 0.0
      CALL GETFLD2(NUGHG,GHGTS_F114,NC4TO8("TIME"),-1,NC4TO8("F114"),
     &             -1,IBUF,2*MAX_GHG_SCN,OK)

      IF (.NOT.OK) CALL XIT('GCM:GHGTS',-5)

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
