%deck EM_DEFS
      MODULE EM_DEFS

      !--- Mike Lazare ...30 Apr 2018. New routine based on VTAU, but for surface CO2 emissions.

      !-------------------------------------------------------------
      !--- Set up namelists for surface CO2 emissions.
      !-------------------------------------------------------------

      !--- Flag to indicate how values are to be interpolated
      !--- This corresponds to parmsub parameter "em_scn_mode"
      !--- which has the following meaning:
      !---         =   -1     continuously update stratospheric aerosols form data in the file "em"
      !---         =  YYYYMM  use a constant value from YYYY/MM in the file "em"
      !---         = -YYYYMM  use an annual cycle from year abs(YYYYMM)/100 in the file "em"

      integer :: em_scn_mode=-1

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_em_co2_scenario
      namelist /em_config/ em_scn_mode

      END MODULE EM_DEFS
