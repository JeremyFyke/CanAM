%deck AEROSOL_DEFS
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

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_aerosol_scenario
      namelist /aerosol_config/ aerosol_scn_mode

      END MODULE AEROSOL_DEFS
