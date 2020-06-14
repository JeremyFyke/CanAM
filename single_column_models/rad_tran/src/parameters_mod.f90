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
  INTEGER, PARAMETER :: I_ZERO = 0         !< Integer zero
  INTEGER, PARAMETER :: R_ZERO = 0.0       !< Real zero
  INTEGER, PARAMETER :: MTOP = 1           !< Model top index
  
  !=============================================================================
  ! Exit codes  
  INTEGER, PARAMETER :: EXIT_CODE_CONFIG = 10 !< Exit code for issue with reading configuration file
  INTEGER, PARAMETER :: EXIT_CODE_ALLOCATE = 11 !< Exit code for issue allocting array
  INTEGER, PARAMETER :: EXIT_CODE_DEALLOCATE = 12 !< Exit code for issue deallocting array
  
  

END MODULE parameters_mod

!> \file
!> Holds the parameters related to configuration of the radiative transfer
!! calculations.
