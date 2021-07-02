!>\file
!>\brief Holds the parameters/constants used in single column radiative transfer model
!! calculations.
!!
!! @author Jason Cole
!

module parameters_mod
  implicit none

  !=============================================================================
  ! Subset of parameters from msizes and psizes
  integer, parameter :: nbs = 4 !< Number of bands for solar
  integer, parameter :: nbl = 9 !< Number of bands for thermal
  integer, parameter :: levsa = 70 !< number of vertical layers for stratospheric aerosols
  
  !=============================================================================
  ! misc parameters
  integer, parameter :: maxlen_char = 1024 !< Maximum size for string
  integer, parameter :: allocate_ok = 0    !< Value of status for a successful array allocation
  integer, parameter :: deallocate_ok = 0  !< Value of status for a successful array deallocation
  integer, parameter :: num_args = 1       !< Expected number of command line arguments
  integer, parameter :: i_zero = 0         !< Integer zero
  integer, parameter :: r_zero = 0.0       !< Real zero
  integer, parameter :: r_one = 1.0        !< Real one
  integer, parameter :: mtop = 1           !< Model top index

  real, parameter :: p_thresh = 0.99    !< Pressure which defines lev1 [hpa]
  real, parameter :: cldwatmin = r_zero !< Minimum cloud condensate threshold to define a cloud being present
  real, parameter :: pi = 3.14159265359 !< Approximate value of pi
  real, parameter :: deg2rad = pi/180.0 !< Convert angle in degrees to radians
  
  !=============================================================================
  ! physical parameters
  real, parameter :: m_h2o = 18.01534    !< Molar mass of water [g/mol]
  real, parameter :: m_dry_air = 28.9644 !< Molar mass of dry air [g/mol]
  
  !=============================================================================
  ! exit codes  
  integer, parameter :: exit_code_config = 10       !< Exit code for issue with reading configuration file
  integer, parameter :: exit_code_runinfo = 11      !< Exit code for issue with reading run information file
  integer, parameter :: exit_code_allocate = 12     !< Exit code for issue allocting array
  integer, parameter :: exit_code_deallocate = 13   !< Exit code for issue deallocting array
  integer, parameter :: exit_code_read_input = 14   !< Exit code for issue when reading the input(s)
  integer, parameter :: exit_code_read_output = 15  !< Exit code for issue when reading the output files(s)
  integer, parameter :: exit_code_read_command = 16 !< Exit code for issue when reading the commnad line argument(s)
  
end module parameters_mod

!> \file
!> Holds the parameters related to configuration of the radiative transfer
!! calculations.
