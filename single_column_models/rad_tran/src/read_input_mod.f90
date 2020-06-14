!>\file
!>\brief Routines to read in the inputs needed for the radiative transfer 
!! calculations.
!!
!! @author Jason Cole
!

MODULE read_input_mod

  PRIVATE :: read_rfmip_input
  
CONTAINS
  
  
  SUBROUTINE read_input_data(cfg)
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg
    
    IF (cfg%input_type == 1) THEN ! RFMIP type input
      CALL read_rfmip_input(cfg)
    ENDIF ! input_type
    
  END SUBROUTINE read_input_data

  
  SUBROUTINE read_rfmip_input(cfg)
    
    USE arrays_mod
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    RETURN
    
  END SUBROUTINE read_rfmip_input
  
END MODULE read_input_mod

!> \file
!> Routines to read in the inputs needed for the radiative transfer 
!! calculations.
