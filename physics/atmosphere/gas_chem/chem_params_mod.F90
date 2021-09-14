!>\file
!>\brief
!!
!! @author Barbara Winter, David Plummer
!
module chem_params_mod

  ! This module contains all parameters required by the gas-phase chemistry
  ! routines. They used to be spread out among the subroutines or in the sizes
  ! file psizes_19. Parameter nsgchem will have its final home on the new
  ! general tracer input module.

  implicit none

  ! Array dimensions for gas-phase chemistry
  integer, parameter :: jpntjv=43  !< total size of J-value look-up table
  integer, parameter :: jpnjt1=19  !< no. of J-values in EUV look-up table
  integer, parameter :: jpnjt2=22  !< no. of J-values in vis look-up table
  integer, parameter :: jpntpl=201 !< vertical dimension of look-up table
  integer, parameter :: jpntsza=33 !< number of solar zenith angle entries
  integer, parameter :: jpntoz=8   !< number of overhead ozone amounts
  integer, parameter :: jpnalb=4   !< number of sfc albedo entries for vis table
  integer, parameter :: levssad=61 !< no. levels of specified stratospheric aerosol surface area density
  integer, parameter :: nlvarc=25  !< no. levels in aircraft emission file
  integer, parameter :: nlso4=17   !< no. levels on external sulphate file
  integer, parameter :: nsfcem=6   !< number of separate categories for surface-based emissions
  integer, parameter :: nvdep=6    !< number of dry deposition velocities
  integer, parameter :: nchdg=14   !< number of 3-D chemical diagnostic fields
  integer, parameter :: nwflx=6    !< no. diagnostic chem fluxes accumulated
  !integer, parameter :: nsgchem=61 !< total number of gas-phase chem tracers
  integer, parameter :: jpnrks=114 !< total gas-phase chemical reactions
  integer, parameter :: jpwetr=7   !< no. species undergoing wet deposition

  ! Emergency solution until parameter nsgchem is on the new tracer module.
  !integer, dimension(nsgchem) :: indgchem  !< array of indices for gas tracers
  !data indgchem / 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19,20, &
  !               21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40, &
  !              41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61/

  ! Julian mid-month days, required by subroutines getsfsa, getemis, getacem
  integer, dimension(12) :: mmd
  data mmd / 16, 46, 75, 106, 136, 167, 197, 228, 259, 289, 320, 350/

  ! Heights at which aircraft emissions are given (metres)
  ! Required by subroutines acemlab and acemlev.
  real, dimension(nlvarc) :: zed
  data zed /   305.0,   915.0,  1525.0,  2135.0,  2745.0,  &
              3355.0,  3965.0,  4575.0,  5185.0,  5795.0,  &
              6405.0,  7015.0,  7625.0,  8235.0,  8845.0,  &
              9455.0, 10065.0, 10675.0, 11285.0, 11895.0,  &
             12505.0, 13115.0, 13725.0, 14335.0, 14945.0 /

  ! Pressure levels on the SO4 (SFSA) file
  ! Required by subroutines getsfsa and sfsalev.
  real, dimension(nlso4) :: pso4
  data pso4 / 10.0,  20.0,  30.0,  50.0,  70.0, 100.0, 150.0, 200.0, &
             250.0, 300.0, 400.0, 500.0, 600.0, 700.0, 850.0, 925.0, 1000.0 /

  ! Pressure levels on the SSAD file. Required by subroutine getssad.
  real, dimension(levssad) :: pref
  data pref /  268.7, 292.1, 317.5, 345.1, 375.1,          &
               407.8, 443.2, 481.7, 523.6, 569.2,          &
               618.7, 672.5, 730.9, 794.5, 863.6,          &
               938.7, 1020.3, 1109.0, 1205.5, 1310.3,      &
              1424.2, 1548.1, 1682.7, 1829.0, 1988.0,      &
              2160.9, 2348.8, 2553.0, 2775.1, 3016.4,      &
              3278.7, 3563.8, 3873.6, 4210.5, 4576.6,      &
              4974.6, 5407.1, 5877.3, 6388.4, 6943.9,      &
              7547.7, 8204.1, 8917.5, 9692.9, 10535.7,     &
             11451.9, 12447.7, 13530.1, 14706.7, 15985.5,  &
             17375.5, 18886.5, 20528.8, 22313.9, 24254.2,  &
             26363.3, 28655.7, 31147.5, 33856.0, 36800.0, 40000.0 /

end module chem_params_mod
