!>\file
!>\brief Holds the parameters/constants used in single column radiative transfer model
!! calculations.
!!
!! @author Jason Cole
!

MODULE parameters_mod

  !=============================================================================
  ! Subset of parameters from msizes and psizes
  INTEGER, PARAMETER :: NBS = 4 !< Number of bands for solar
  INTEGER, PARAMETER :: NBL = 9 !< Number of bands for thermal
  INTEGER, PARAMETER :: LEVSA = 70 !< Number of vertical layers for stratospheric aerosols
  
  !=============================================================================
  ! Misc parameters
  INTEGER, PARAMETER :: MAXLEN_CHAR = 1024 !< Maximum size for string
  INTEGER, PARAMETER :: ALLOCATE_OK = 0    !< Value of status for a successful array allocation
  INTEGER, PARAMETER :: DEALLOCATE_OK = 0  !< Value of status for a successful array deallocation
  INTEGER, PARAMETER :: NUM_ARGS = 1       !< Expected number of command line arguments
  INTEGER, PARAMETER :: I_ZERO = 0         !< Integer zero
  INTEGER, PARAMETER :: R_ZERO = 0.0       !< Real zero
  INTEGER, PARAMETER :: R_ONE = 1.0       !< Real one
  INTEGER, PARAMETER :: MTOP = 1           !< Model top index

  REAL, PARAMETER :: P_THRESH = 0.99 !< Pressure which defines LEV1 [hPa]
  REAL, PARAMETER :: CLDWATMIN = R_ZERO !< Minimum cloud condensate threshold to define a cloud being present
  REAL, PARAMETER :: PI = 3.14159265359 !< Approximate value of pi
  REAL, PARAMETER :: DEG2RAD = PI/180.0 !< Convert angle in degrees to radians
  
  !=============================================================================
  ! Physical parameters
  REAL, PARAMETER :: M_h2o = 18.01534 !< Molar mass of water [g/mol]
  REAL, PARAMETER :: M_dry_air = 28.9644 !< Molar mass of dry air [g/mol]
  
  !=============================================================================
  ! Exit codes  
  INTEGER, PARAMETER :: EXIT_CODE_CONFIG = 10 !< Exit code for issue with reading configuration file
  INTEGER, PARAMETER :: EXIT_CODE_RUNINFO = 11 !< Exit code for issue with reading run information file
  INTEGER, PARAMETER :: EXIT_CODE_ALLOCATE = 12 !< Exit code for issue allocting array
  INTEGER, PARAMETER :: EXIT_CODE_DEALLOCATE = 13 !< Exit code for issue deallocting array
  INTEGER, PARAMETER :: EXIT_CODE_READ_INPUT = 14 !< Exit code for issue when reading the input(s)
  INTEGER, PARAMETER :: EXIT_CODE_READ_OUTPUT = 15 !< Exit code for issue when reading the output files(s)
  INTEGER, PARAMETER :: EXIT_CODE_READ_COMMAND = 16 !< Exit code for issue when reading the commnad line argument(s)
  
END MODULE parameters_mod

!> \file
!> Holds the parameters related to configuration of the radiative transfer
!! calculations.
