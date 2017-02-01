%deck OZONE_DEFS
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
