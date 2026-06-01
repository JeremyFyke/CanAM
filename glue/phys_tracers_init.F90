!>\file
!>\brief Initialization function for atmospheric (Physics) tracers.
!!
!! @author Routine author name(s)
!

 integer function phys_tracers_init()
   ! Called from trinfo.F90

   use tracers_info_mod
   use agcm_types_mod,  only: phys_options
   implicit none

   integer :: idx

   integer, external :: pam_tracers_init, gaschem_tracers_init

   phys_tracers_init = -1

   idx = 0
   !                    |indx| Name  |   Description             |ADV|PHS|SRF|WET|DRY|CCH|IC | MW   |XREF     |XPOW|
   call tracer_add(idx, ilwc, ' LWC', 'Liquid Water Content      ', 0,  0,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)
   call tracer_add(idx, iiwc, ' IWC', 'Ice Water Content         ', 0,  0,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)

   if (phys_options%pla .and. phys_options%pam) then

     ! The pam_tracers_init function sets up the PLA/PAM tracer indices and sets
     ! their Physics and dynamics attributes. It returns the index of the last
     ! tracer defined in PLA/PAM.
     idx = pam_tracers_init(idx)
     if (phys_options%pam_knitrate) then
        call tracer_add(idx, ihno3, 'HNO3', 'NITRIC ACID               ', 1,  1,  0,  0,  1,  1,  0, -1.00, 2.00E-11, 1.00)
        call tracer_add(idx, inh3,  ' NH3', 'AMMONIA                   ', 1,  1,  0,  0,  1,  1,  0, -1.00, 2.20E-10, 1.00)
     end if

   else

     ntracp = 0
     iaindt = tracers_indx_last + 1

   !  Set tracer indices for bulk aerosols.
   call tracer_add(idx, ibco, ' BCO', 'Hydrophobic Black Carbon  ', 1,  1,  0, -1,  1, -1, 0 , -1.000, 4.40e-10, 1.0)
   call tracer_add(idx, ibcy, ' BCY', 'Hydrophylic Black Carbon  ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 3.97e-10, 1.0)
   call tracer_add(idx, ioco, ' OCO', 'Hydrophobic Organic Carbon', 1,  1,  0, -1,  1, -1, 0 , -1.000, 1.38e-09, 1.0)
   call tracer_add(idx, iocy, ' OCY', 'Hydrophylic Organic Carbon', 1,  1,  0,  1,  1,  1, 0 , -1.000, 2.38e-09, 1.0)
   call tracer_add(idx, issa, ' SSA', 'Sea Salt (Accumulation)   ', 1,  1,  0,  1,  1,  1, 0 , 58.443, 1.19e-08, 1.0)
   call tracer_add(idx, issc, ' SSC', 'Sea Salt (Coarse)         ', 1,  1,  0,  1,  1,  1, 0 , 58.443, 1.01e-07, 1.0)
   call tracer_add(idx, idua, ' DUA', 'Dust (Accumulation)       ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 4.30e-07, 1.0)
   call tracer_add(idx, iduc, ' DUC', 'Dust (Coarse)             ', 1,  1,  0,  1,  1,  1, 0 , -1.000, 3.08e-06, 1.0)
   end if

   call tracer_add(idx, idms, ' DMS', 'Dimethyl Sulfide          ', 1,  1,  0,  0,  0,  0, 0 , 62.140, 1.25e-10, 1.0)
   call tracer_add(idx, iso2, ' SO2', 'Sulphur Dioxide           ', 1,  1,  0,  1,  1,  1, 0 , 64.000, 6.80e-09, 1.0)
   if (.not. phys_options%pla) then
   call tracer_add(idx, iso4, ' SO4', 'Sulphuric Acid (gas)      ', 1,  1,  0,  1,  1,  1, 0 , 96.000, 1.39e-09, 1.0)
   end if
   call tracer_add(idx, ihpo, ' HPO', 'Hydrogen Peroxide         ', 0,  1,  0,  0,  0,  1, 0 , -1.000, 0.0     , 1.0)
   call tracer_add(idx, ih2o, ' H2O', 'Water Vapour              ', 0, -1,  0,  0,  0,  0, 0 , 18.015, 0.0     , 1.0)
   if (phys_options%specified_co2 .and. phys_options%use_gem) then
   call tracer_add(idx, ico2, ' CO2', 'Carbon Dioxide            ', 0,  0,  0,  0,  0,  0, 0 , 44.011, 0.0     , 1.0)
   else
   call tracer_add(idx, ico2, ' CO2', 'Carbon Dioxide            ', 1,  1,  2,  0,  0,  0, 0 , 44.011, 0.0     , 1.0)
   end if

   if (phys_options%gas_chem) then
   ! Similar to the pam_tracers_init function above, call gaschem_tracers_init
   ! function to set up the indices of the gas-phase chemistry tracers and set
   ! their Physics and dynamics attributes.
     idx = gaschem_tracers_init(idx)
   end if

   if (phys_options%enable_radon_lead) then
   !  Setup radon and 210-Pb tracers
   call tracer_add(idx, itpb, ' LPB', '210-Pb                    ', 1,  0,  0,  1,  1,  0, 0 ,209.984, 0.0     , 1.0)
   call tracer_add(idx, itrn, ' RDN', 'Radon                     ', 1,  0,  0,  1,  1,  0, 0 ,222.018, 0.0     , 1.0)
   end if
   if (phys_options%prognostic_ch4) then
   call tracer_add(idx, ich4, ' CH4', 'Prognostic methane        ', 1,  1,  2,  0,  0,  0, 0 , 16.043, 0.0, 1.0)
   else
   call tracer_add(idx, ich4, ' CH4', 'Prescribed methane        ', 0,  0,  0,  0,  0,  0, 0 , 16.043, 0.0, 1.0)
   end if

   tracers_indx_last = idx   ! Save the last index
   phys_tracers_init = tracers_indx_last

   return
 end function phys_tracers_init
