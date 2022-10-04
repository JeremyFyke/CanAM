!> \file
!> \brief Routine to set cslm relaxation parameters
!!
!! John Scinocca
!

module relax_cslm_param_defs

  !-------------------------------------------------------------
  !--- set up namelists to hold cslm relaxation/bc parameters
  !-------------------------------------------------------------

  !--- this module will hold a list of cslm relaxation parameters
  !--- used in the agcm.

  !--- define defaults.
  implicit none
  integer :: lake_param !<  0 - use lake parameters in restart, 1 - read in new set, 2 - read in just LLAK (scaled)
  integer :: iperiod_lake_cor !< how often reference lake data gets read in from files [hr]
  integer :: iperiod_lake_bc  !< how often bias corrected lake data gets read in from files [hr]
  integer :: lake_ref_year    !< the timestamp year of repeated annual cycle reference and bias corrected data [yr]
  real :: tau_lake_sref ! lake skin-layer relaxation time scale [hr]
  real :: tau_lake_bref ! lake base-layer relaxation time scale [hr]
  real :: ithresh !< ice fraction threshold at which to enforce reference temperature = tfrez in nudging
  real :: llak_max !< if llak_max > 0., llak=min(llak,llak_max).  unaltered otherwise

  !< indices of time endpoints of lake input reference data for time interpolation
  integer :: ind1_cslm = 0
  integer :: ind2_cslm = 0
  integer :: ind3_cslm = 0
  integer :: cslm_kount_re !<  kount value of next read of cslm nudging reference data
  integer :: kchunk        !< iperiod_lake_cor in model timesteps

  !--- namelist used to read in parmsub parameters
  !--- this namelist is read in init_relax_parm_cslm

  namelist /relax_cslm_param/ &
       lake_param, &
       iperiod_lake_cor, &
       lake_ref_year, &
       tau_lake_sref, &
       tau_lake_bref, &
       ithresh, &
       llak_max

end module relax_cslm_param_defs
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
