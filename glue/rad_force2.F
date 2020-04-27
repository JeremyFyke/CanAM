#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE RAD_FORCE2
C
C     * Feb 07/2011 - M.Lazare. Unused "curr_time" removed.
C     * May 08/2010 - M.Lazare. RADFORCE update directive changed to cpp.
C     * Feb 15/2009 - L.Solheim. Previous version radforce.
#if defined radforce

      USE MSIZES, ONLY : IP0J

      !--- character variable to identify the set of perturbations to use
      CHARACTER(LEN=10) :: RF_SCENARIO = " "

      !--- RF_ADJ and RF_INST flag the use of adjusted or instantaneous
      !--- radiative forcing, respectively
      LOGICAL :: RF_ADJ, RF_INST

      !--- TROP_IDX is the model level index at which the tropopause is
      !--- assumed to exist. TROP_IDX=0 means use instantaneous radiative
      !--- forcing while TROP_IDX>0 means use adjusted radiative forcing
      INTEGER :: TROP_IDX = 0

      !--- number of years to offset YEARS_GHG array
      !--- so that the KOUNT value at the start of the model run
      !--- corresponds with START_YEAR_R
      INTEGER :: START_YEAR_R = 1850

      !--- character variables used to form variable names for output
      CHARACTER(LEN=4) :: RFNAME = "    "
      CHARACTER(LEN=2) :: RFP_ID

      !--- FOUND_RF is used to flag existence of certain files
      LOGICAL :: FOUND_RF

      !--- number of GHG constituents
      INTEGER, PARAMETER :: NGHG=7

      !--- Current values of time dependent GHG constituents
      REAL :: CURR_GHG(NGHG)

      !--- length of GHG time series
      INTEGER, PARAMETER :: NTGHG=22

      !--- Time (in years) for GHG time series
      REAL*8 :: YEARS_GHG(NTGHG)
      DATA YEARS_GHG /
     1    0.0,  50.0,  70.0,  80.0,  90.0, 100.0,
     2  110.0, 120.0, 130.0, 140.0, 150.0, 160.0,
     3  170.0, 180.0, 190.0, 200.0, 210.0, 220.0,
     4  230.0, 240.0, 250.0, 251.0/

      !--- space for GHG time series (NTGHG values for each constituent)
      REAL :: GHGTS(NGHG,NTGHG)

      !---------------------------------------------------------
      !--- GHG time series for IPCC AR4 scenario A1B (1850-2100)
      !---------------------------------------------------------

      REAL :: GHGTS_A1B(5,NTGHG)

      !--- CO2 -- AR4 scenario A1B ---
      DATA GHGTS_A1B(1,:) /
     1  288.E-6, 296.E-6, 302.E-6, 305.E-6, 308.E-6, 311.E-6,
     2  316.E-6, 325.E-6, 337.E-6, 352.E-6, 367.E-6, 388.E-6,
     3  418.E-6, 447.E-6, 483.E-6, 522.E-6, 563.E-6, 601.E-6,
     4  639.E-6, 674.E-6, 703.E-6, 706.E-6/
 
      !--- CH4 -- AR4 scenario A1B ---
      DATA GHGTS_A1B(2,:) /
     1  0.792E-6, 0.879E-6, 0.978E-6, 1.036E-6, 1.088E-6, 1.147E-6,
     2  1.247E-6, 1.420E-6, 1.570E-6, 1.700E-6, 1.760E-6, 1.871E-6,
     3  2.026E-6, 2.202E-6, 2.337E-6, 2.400E-6, 2.386E-6, 2.301E-6,
     4  2.191E-6, 2.078E-6, 1.974E-6, 1.9636E-6/

      !--- N2O -- AR4 scenario A1B ---
      DATA GHGTS_A1B(3,:) /
     1 0.2755E-6, 0.2800E-6, 0.2815E-6, 0.2830E-6, 0.2850E-6, 0.2870E-6,
     2 0.2910E-6, 0.2950E-6, 0.3010E-6, 0.3080E-6, 0.3160E-6, 0.3240E-6,
     3 0.3310E-6, 0.3380E-6, 0.3440E-6, 0.3500E-6, 0.3560E-6, 0.3600E-6,
     4 0.3650E-6, 0.3680E-6, 0.3720E-6, 0.3724E-6/

      !--- CFC11 -- AR4 scenario A1B ---
      DATA GHGTS_A1B(4,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0175E-9, 0.050E-9, 0.164E-9, 0.258E-9,  0.267E-9, 0.246E-9,
     3 0.214E-9,  0.180E-9, 0.149E-9, 0.123E-9,  0.101E-9, 0.083E-9,
     4 0.068E-9,  0.056E-9, 0.045E-9, 0.0439E-9/

      !--- CFC12 -- AR4 scenario A1B ---
      DATA GHGTS_A1B(5,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0303E-9, 0.109E-9, 0.290E-9, 0.467E-9,  0.535E-9, 0.527E-9,
     3 0.486E-9,  0.441E-9, 0.400E-9, 0.362E-9,  0.328E-9, 0.298E-9,
     4 0.270E-9,  0.245E-9, 0.222E-9, 0.2197E-9/

      !--------------------------------------------------------
      !--- GHG time series for IPCC AR4 scenario A2 (1850-2100)
      !--------------------------------------------------------

      REAL :: GHGTS_A2(5,NTGHG)
 
      !--- CO2 -- AR4 scenario A2 ---
      DATA GHGTS_A2(1,:) /
     1 288.E-6, 296.E-6, 302.E-6, 305.E-6, 308.E-6, 311.E-6,
     2 316.E-6, 325.E-6, 337.E-6, 352.E-6, 367.E-6, 386.E-6,
     3 414.E-6, 444.E-6, 481.E-6, 522.E-6, 568.E-6, 620.E-6,
     4 682.E-6, 754.E-6, 836.E-6, 844.2E-6/
 
      !--- CH4 -- AR4 scenario A2 ---
      DATA GHGTS_A2(2,:) /
     1 0.792E-6, 0.879E-6, 0.978E-6, 1.036E-6, 1.088E-6, 1.147E-6,
     2 1.247E-6, 1.420E-6, 1.570E-6, 1.700E-6, 1.760E-6, 1.861E-6,
     3 1.997E-6, 2.163E-6, 2.357E-6, 2.562E-6, 2.779E-6, 3.011E-6,
     4 3.252E-6, 3.493E-6, 3.731E-6, 3.7548E-6/ 

      !--- N2O -- AR4 scenario A2 ---
      DATA GHGTS_A2(3,:) /
     1 0.2755E-6, 0.2800E-6, 0.2815E-6, 0.2830E-6, 0.2850E-6, 0.2870E-6,
     2 0.2910E-6, 0.2950E-6, 0.3010E-6, 0.3080E-6, 0.3160E-6, 0.3250E-6,
     3 0.3350E-6, 0.3470E-6, 0.3600E-6, 0.3730E-6, 0.3870E-6, 0.4010E-6,
     4 0.4160E-6, 0.4320E-6, 0.4470E-6, 0.4485E-6/

      !--- CFC11 -- AR4 scenario A2 ---
      DATA GHGTS_A2(4,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0175E-9, 0.050E-9, 0.164E-9, 0.258E-9,  0.267E-9, 0.246E-9,
     3 0.214E-9,  0.180E-9, 0.149E-9, 0.123E-9,  0.101E-9, 0.083E-9,
     4 0.068E-9,  0.056E-9, 0.045E-9, 0.0439E-9/

      !--- CFC12 -- AR4 scenario A2 ---
      DATA GHGTS_A2(5,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0303E-9, 0.109E-9, 0.290E-9, 0.467E-9,  0.535E-9, 0.527E-9,
     3 0.486E-9,  0.441E-9, 0.400E-9, 0.362E-9,  0.328E-9, 0.298E-9,
     4 0.270E-9,  0.245E-9, 0.222E-9, 0.2197E-9/

      !--------------------------------------------------------
      !--- GHG time series for IPCC AR4 scenario B1 (1850-2100)
      !--------------------------------------------------------

      REAL :: GHGTS_B1(5,NTGHG)
 
      !--- CO2 -- AR4 scenario B1 ---
      DATA GHGTS_B1(1,:) /
     1 288.E-6, 296.E-6, 302.E-6, 305.E-6, 308.E-6, 311.E-6,
     2 316.E-6, 325.E-6, 337.E-6, 352.E-6, 367.E-6, 386.E-6,
     4 410.E-6, 432.E-6, 457.E-6, 482.E-6, 503.E-6, 518.E-6,
     6 530.E-6, 538.E-6, 540.E-6, 540.2E-6/
 
      !--- CH4 -- AR4 scenario B1 ---
      DATA GHGTS_B1(2,:) /
     1 0.792E-6, 0.879E-6, 0.978E-6, 1.036E-6, 1.088E-6, 1.147E-6,
     2 1.247E-6, 1.420E-6, 1.570E-6, 1.700E-6, 1.760E-6, 1.827E-6,
     4 1.891E-6, 1.927E-6, 1.919E-6, 1.881E-6, 1.836E-6, 1.797E-6,
     6 1.741E-6, 1.663E-6, 1.574E-6, 1.5651E-6/ 

      !--- N2O -- AR4 scenario B1 ---
      DATA GHGTS_B1(3,:) /
     1 0.2755E-6, 0.2800E-6, 0.2815E-6, 0.2830E-6, 0.2850E-6, 0.2870E-6,
     2 0.2910E-6, 0.2950E-6, 0.3010E-6, 0.3080E-6, 0.3160E-6, 0.3240E-6,
     4 0.3330E-6, 0.3410E-6, 0.3490E-6, 0.3570E-6, 0.3630E-6, 0.3680E-6,
     6 0.3710E-6, 0.3740E-6, 0.3750E-6, 0.3751E-6/

      !--- CFC11 -- AR4 scenario B1 ---
      DATA GHGTS_B1(4,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0175E-9, 0.050E-9, 0.164E-9, 0.258E-9,  0.267E-9, 0.246E-9,
     4 0.214E-9,  0.180E-9, 0.149E-9, 0.123E-9,  0.101E-9, 0.083E-9,
     6 0.068E-9,  0.056E-9, 0.045E-9, 0.0439E-9/

      !--- CFC12 -- AR4 scenario B1 ---
      DATA GHGTS_B1(5,:) /
     1 0.,        0.,       0.,       0.,        0.,       0.,
     2 0.0303E-9, 0.109E-9, 0.290E-9, 0.467E-9,  0.535E-9, 0.527E-9,
     4 0.486E-9,  0.441E-9, 0.400E-9, 0.362E-9,  0.328E-9, 0.298E-9,
     6 0.270E-9,  0.245E-9, 0.222E-9, 0.2197E-9/

      !--- namelist used to modify run time parameters
      NAMELIST /RF_RTP/ RF_SCENARIO,TROP_IDX,START_YEAR_R
#else
      !--- stub for module used with radiative forcing option
#endif
      END MODULE RAD_FORCE2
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
