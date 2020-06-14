!>\file
!>\brief Routines needed to initialize input for the radiative transfer.
!!
!! @author Jason Cole
!

MODULE initialization_rt_mod
  
CONTAINS
  
  
  SUBROUTINE init_rng(cfg)
    
    ! Initialize the seeds for the kissvec random number generator.
    
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod, only : iseedrow
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg
    
    ! LOCAL
    integer :: il     ! Counter over columns
    integer :: iloop  ! Counter

    REAL(KIND=8), DIMENSION(cfg%ilg) :: randumb

    iseedrow(:,1) = cfg%iseedrow
    iseedrow(:,2) = cfg%iseedrow
    iseedrow(:,3) = cfg%iseedrow
    iseedrow(:,4) = cfg%iseedrow
    
    ! "Prime" the random number generator
    DO iloop = 1, 100
      CALL KISSVEC(iseedrow(1,1), & ! INOUT
                   iseedrow(1,2), &
                   iseedrow(1,3), &
                   iseedrow(1,4), &
                   randumb,       & ! OUTPUT
                   cfg%il1,       & ! INPUT
                   cfg%il2,       &
                   cfg%ilg        )
    END DO ! iloop
        
    
  END SUBROUTINE init_rng
  
END MODULE initialization_rt_mod

!> \file
!> Routines to read in the inputs needed for the radiative transfer 
!! calculations.
