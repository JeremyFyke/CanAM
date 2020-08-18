!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
#include "cppdef_config.h"

#ifdef use_spectral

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

#elif defined use_gem
      SUBROUTINE READ_GHG_TIMESERIES(F_path_S)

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

      implicit none

      character*(*) F_path_S
      character*1024 fichier

      integer*4 mynode
      common /mpinfo/ mynode

      integer  iu,newunit
      integer  wkoffit,ftyp
      external wkoffit
      integer  ier,cle,ni,nj,nk
      integer  fnom,fstouv,fstlirx,fstfrm,fclos
      external fnom,fstouv,fstlirx,fstfrm,fclos

!.... Get an available unit number
      iu=newunit(80)

!.... Read data from albedo lookup tables
      fichier= trim(F_path_S)//'rad_table.fst'

      if (mynode.eq.0) then
        WRITE(6,*)'GEM:GHGTS: Initializing ghg from a file '
      endif

!.... Check file type
      ftyp = wkoffit ( fichier )
      if (ftyp.ne.1 .and. ftyp.ne.33) then
         WRITE(6,*)'GEM:GHGTS: ',
     +             'Either the ghg timeseries is ',
     +             'empty or not the right type.'
         CALL XIT('GEM:GHGTS:',-1)
      endif

!.... Open the file containing the ghg timeseries 
      iu = 0
      ier = fnom( iu,fichier,'STD+RND+R/O', 0 )
      IF (ier.ne.0) THEN
         WRITE(6,*)'GEM:GHGTS: fnom,',
     +             'Error accessing ghg timeseries file'
         CALL XIT('GEM:GHGTS:',-1)
      ENDIF

      ier = fstouv( iu, 'RND' )
      IF (ier.lt.0) THEN
         WRITE(6,*)'GEM:GHGTS: fstouv ,',ier,
     +             'Error accessing ghg timeseriess'
         CALL XIT('GEM:GHGTS:',-1)
      ENDIF

!.... Read in the time
      GHGTS_TIME(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_time,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','YRFR')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-2)
      if (ni.gt.max_ghg_scn) then
         WRITE(6,*)
     +     'INCREASE THE VALUE OF MAX_GHG_SCN IN MODULE GHGTS2_DEFS',
     +     ' TO AT LEAST ', ni
         CALL XIT('GEM:GHGTS',-3)
      endif

!.... Set the number of timesteps to IBUF(5) for all gases
!.... Note that "f11" will cover CFC-11 and effective CFC-11
      n_co2_scn  = nj
      n_ch4_scn  = nj
      n_n2o_scn  = nj
      n_f11_scn  = nj
      n_f12_scn  = nj
      n_f113_scn = nj
      n_f114_scn = nj

!.... Now read in the gases from the file

! CO2
      GHGTS_CO2(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_co2,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CO2')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! CH4
      GHGTS_CH4(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_ch4,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CH4')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! N2O
      GHGTS_N2O(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_n2o,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','N2O')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! CE11
      GHGTS_E11(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_e11,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CE11')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! CF11
      GHGTS_F11(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_f11,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CF11')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! CF12
      GHGTS_F12(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_f12,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CF12')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! F113
      GHGTS_F113(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_f113,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','F113')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

! F114
      GHGTS_F114(:) = 0.0
      cle = 0
      cle = fstlirx(ghgts_f114,
     +      cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','F114')
      if (cle.lt.0 ) CALL XIT('GEM:GHGTS',-5)

      ier = fstfrm( iu )
      ier = fclos( iu )

      RETURN

      END
#endif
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
