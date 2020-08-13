!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE OZONE_DEFS

      !--- Mike Lazare  ...Sep 16,2009

      !-------------------------------------------------------------
      !--- Set up namelists for ozone run-time options
      !-------------------------------------------------------------

      !--- Flag to indicate how values are to be interpolated
      !--- This corresponds to parmsub parameter "conc_ozone"
      !--- which has the following meaning:
      !---         =   -1     continuously update from time series
      !---         = -YYYYMM  use the data from year "YYYY" (timeslice)
      !---         =    0     use climatology (non-transient)
      integer ::  ozone_scn_mode=0

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_ozone_scenario
      namelist /ozone_config/ ozone_scn_mode

      END MODULE OZONE_DEFS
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
