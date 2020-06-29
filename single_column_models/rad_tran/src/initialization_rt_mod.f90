!>\file
!>\brief Routines needed to initialize input for the radiative transfer.
!!
!! @author Jason Cole
!

MODULE initialization_rt_mod
  
CONTAINS
  
!===============================================================================
!===============================================================================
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
        
    RETURN
    
  END SUBROUTINE init_rng
  
!===============================================================================
!===============================================================================
  SUBROUTINE init_common_blocks(cfg)
    
    ! Initialize the common blocks needed for the radiative transfer
    
    USE read_config_file_mod, only : cfg_values
    USE parameters_mod, only : p_thresh
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    ! LOCAL
    REAL :: pii
    REAL :: fvort
    REAL :: rrsq
    REAL :: cosd
    REAL :: sind

    COMMON /ECCENT/ rrsq,cosd,sind

    INTEGER :: lev1
  
    COMMON /ITOPLW/ lev1

    ! COMMON BLOCK FOR ABSORBER MIXING RATIOS.

    REAL :: rmco2, rmch4, rmn2o, rmo2, rmf11, rmf12, rmf113, rmf114
    COMMON /TRACE / rmco2, rmch4, rmn2o, rmo2, rmf11, rmf12, rmf113, rmf114

    CALL XCW2_DATA(cfg%idist)
    CALL RADCONS4()
    CALL SPWCON11(fvort,pii)
    CALL CKDSW4
    CALL CKDLW4
    CALL DATCLDOP3
    
    ! Initialize
    ! Add code here to set value of lev1
    ! It is the level at which the pressure is greater than p_thresh (0.99 hPa)
  END SUBROUTINE init_common_blocks
  
END MODULE initialization_rt_mod

!> \file
!> Routines to read in the inputs needed for the radiative transfer 
!! calculations.
