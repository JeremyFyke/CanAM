#include "cppdef_config.h"
!>\file
!>\brief Initialization function for atmospheric (Physics) tracers.
!!
!! @author Routine author name(s)
!

 integer function phys_tracers_init()
   ! Called from trinfo.F90

   use tracers_info_mod
   use phys_parm_defs,  only: switch_gas_chem
   implicit none

   integer :: idx

   integer, external :: pam_tracers_init, gaschem_tracers_init

   phys_tracers_init = -1

   idx = 0
   !                    |indx| Name  |   Description             |ADV|PHS|SRF|WET|DRY|CCH|IC | MW   |XREF     |XPOW|
   call tracer_add(idx, ilwc, ' LWC', 'Liquid Water Content      ', 0,  0,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)
   call tracer_add(idx, iiwc, ' IWC', 'Ice Water Content         ', 0,  0,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)

#if (defined(pla) && defined(pam))

  ! The pam_tracers_init function sets up the PLA/PAM tracer indices and sets 
  ! their Physics and dynamics attributes. It returns the index of the last 
  ! tracer defined in PLA/PAM.
  idx = pam_tracers_init(idx)

#else

  ntracp = 0
  iaindt = tracers_indx_last + 1

  !  Set tracer indices for bulk aerosols.
  call tracer_add(idx, ibco, ' BCO', 'Hydrophobic Black Carbon  ', 1,  1,  0, -1,  1, -1, 0 , -1.000, 5.03e-10, 1.0)
  call tracer_add(idx, ibcy, ' BCY', 'Hydrophilic Black Carbon  ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 3.93e-10, 1.0)
  call tracer_add(idx, ioco, ' OCO', 'Hydrophobic Organic Carbon', 1,  1,  0, -1,  1, -1, 0 , -1.000, 2.27e-09, 1.0)
  call tracer_add(idx, iocy, ' OCY', 'Hydrophilic Organic Carbon', 1,  1,  0,  1,  1,  1, 0 , -1.000, 3.35e-09, 1.0)
  call tracer_add(idx, issa, ' SSA', 'Sea Salt (Accumulation)   ', 1,  1,  0,  1,  1,  1, 0 , 58.443, 1.35e-08, 1.0)
  call tracer_add(idx, issc, ' SSC', 'Sea Salt (Coarse)         ', 1,  1,  0,  1,  1,  1, 0 , 58.443, 1.07e-07, 1.0)
  call tracer_add(idx, idua, ' DUA', 'Dust (Accumulation)       ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 3.57e-06, 1.0)
  call tracer_add(idx, iduc, ' DUC', 'Dust (Coarse)             ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 2.79e-05, 1.0)
#endif

  call tracer_add(idx, idms, ' DMS', 'Dimethyl Sulfide          ', 1,  1,  0,  0,  0,  0, 0 , 62.140, 2.91e-10, 1.0)
  call tracer_add(idx, iso2, ' SO2', 'Sulphur Dioxide           ', 1,  1,  0,  1,  1,  1, 0 , 64.000, 5.72e-09, 1.0)
#ifndef pla
  call tracer_add(idx, iso4, ' SO4', 'Sulphuric Acid (gas)      ', 1,  1,  0,  1,  1,  1, 0 , 96.000, 1.41e-09, 1.0)
#endif
  call tracer_add(idx, ihpo, ' HPO', 'Hydrogen Peroxide         ', 0,  1,  0,  0,  0,  1, 0 , -1.000, 0.0     , 1.0)
  call tracer_add(idx, ih2o, ' H2O', 'Water Vapour              ', 0, -1,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)
  call tracer_add(idx, ico2, ' CO2', 'Carbon Dioxide            ', 1,  1,  2,  0,  0,  0, 0 , 44.011, 0.0     , 1.0)

  if (switch_gas_chem) then
  ! Similar to the pam_tracers_init function above, call gaschem_tracers_init 
  ! function to set up the indices of the gas-phase chemistry tracers and set 
  ! their Physics and dynamics attributes.
    idx = gaschem_tracers_init(idx)
  endif

  tracers_indx_last = idx   ! Save the last index
  phys_tracers_init = tracers_indx_last

  return
end function phys_tracers_init
