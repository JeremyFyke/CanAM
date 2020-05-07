!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE GHGTS2_DEFS
   
      !--- Jason Cole     ...Jan 10, 2018 Read GHG time-series from a file rather than
      !---                                data statement.
      !--- Larry Solheim  ...Jun 23,2013. Add RCP6.
      !--- Larry Solheim  ...Dec 2,2009.  Previous ghgts_defs.

      !-------------------------------------------------------------
      !--- Set up space for GHG values assigned according to certain
      !--- predetermined scenarios
      !--- These values may be set to zero, initialized from a file
      !--- or initialized from data in this module
      !-------------------------------------------------------------

      !--- Counters to indicate the number of values in each array
      integer :: n_co2_scn, n_ch4_scn, n_n2o_scn
      integer :: n_f11_scn, n_f12_scn, n_f113_scn, n_f114_scn

      !--- Allocate enough space for 800 years of monthly values
      integer, parameter :: max_ghg_scn=9602
      real   ::  co2_scn     (max_ghg_scn)
      real*8 ::  co2_scn_time(max_ghg_scn)
      real   ::  ch4_scn     (max_ghg_scn)
      real*8 ::  ch4_scn_time(max_ghg_scn)
      real   ::  n2o_scn     (max_ghg_scn)
      real*8 ::  n2o_scn_time(max_ghg_scn)
      real   ::  f11_scn     (max_ghg_scn)
      real*8 ::  f11_scn_time(max_ghg_scn)
      real   ::  f12_scn     (max_ghg_scn)
      real*8 ::  f12_scn_time(max_ghg_scn)
      real   :: f113_scn     (max_ghg_scn)
      real*8 :: f113_scn_time(max_ghg_scn)
      real   :: f114_scn     (max_ghg_scn)
      real*8 :: f114_scn_time(max_ghg_scn)

      !--- These arrays hold the variables that might be read in
      !--- from a file.

      real   ::  ghgts_time (max_ghg_scn)
      real   ::  ghgts_co2  (max_ghg_scn)
      real   ::  ghgts_ch4  (max_ghg_scn)
      real   ::  ghgts_n2o  (max_ghg_scn)
      real   ::  ghgts_f11  (max_ghg_scn)
      real   ::  ghgts_e11  (max_ghg_scn)
      real   ::  ghgts_f12  (max_ghg_scn)
      real   :: ghgts_f113  (max_ghg_scn)
      real   :: ghgts_f114  (max_ghg_scn)

      !--- Flags to indicate how values are to be interpolated
      !--- These correspond with parmsub parameters ghg_co2, ghg_ch4,...
      !--- which have the following meaning
      !--- ghg_xxx =   -1     continuously update emission from GHG time series
      !---         = YYYYMMDD use the emission for day "DD" of month "MM" of the year "YYYY" 
      !---         =  -12     use first year in GHG time series for a repeating annual cycle 
      !---         =    0     use a default value (the value set in radcons2)
      integer ::  co2_scn_mode=0
      integer ::  ch4_scn_mode=0
      integer ::  n2o_scn_mode=0
      integer ::  f11_scn_mode=0
      integer ::  f12_scn_mode=0
      integer :: f113_scn_mode=0
      integer :: f114_scn_mode=0

      !--- A year offset that is added to each GHG time array
      real*8 ::  co2_scn_offset=0.d0
      real*8 ::  ch4_scn_offset=0.d0
      real*8 ::  n2o_scn_offset=0.d0
      real*8 ::  f11_scn_offset=0.d0
      real*8 ::  f12_scn_offset=0.d0
      real*8 :: f113_scn_offset=0.d0
      real*8 :: f114_scn_offset=0.d0

      !--- namelist used to read in ghg_xxx and ghg_xxx_offset parmsub parameters
      !--- This namelist is read in init_ghg_scenario
      namelist /ghg_config/ co2_scn_offset, ch4_scn_offset,
     &  n2o_scn_offset, f11_scn_offset, f12_scn_offset, f113_scn_offset,
     &  f114_scn_offset, co2_scn_mode, ch4_scn_mode, n2o_scn_mode,
     &  f11_scn_mode, f12_scn_mode, f113_scn_mode, f114_scn_mode

      !--- Default values to use when ghg_xxx_mode=0
      !--- These default values are set in init_ghg_scenario
      real ::  co2_scn_default,  ch4_scn_default, n2o_scn_default
      real ::  f11_scn_default,  f12_scn_default
      real :: f113_scn_default, f114_scn_default
      
      !--- Name of file with the GHG time-series.  Note that
      !--- this is currently hard-coded in the AGCM setup to 
      !--- be "GHG_SCENARIO".  However, we define it here
      !--- to make it easier to find in the future.
      character(len=12) :: ghgts_fn = "GHG_SCENARIO"

      END MODULE GHGTS2_DEFS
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
