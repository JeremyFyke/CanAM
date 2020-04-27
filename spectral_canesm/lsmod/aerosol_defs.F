!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE AEROSOL_DEFS

      !--- Mike Lazare  ...Sep 16,2009

      !-------------------------------------------------------------
      !--- Set up namelists for aerosol run-time options
      !-------------------------------------------------------------

      !--- Flags to indicate how values are to be interpolated
      !--- This corresponds to parmsub parameter "em_aerosols"
      !--- which has the following meaning:
      !---         =   -1     continuously update from time series
      !---         = -YYYYMM  use the data from year "YYYY" (timeslice)
      !---         =    0     use climatology (non-transient)
      integer ::  aerosol_scn_mode=0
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

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_aerosol_scenario
      namelist /aerosol_config/ aerosol_scn_mode

      END MODULE AEROSOL_DEFS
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
