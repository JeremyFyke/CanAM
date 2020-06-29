!>\file
!>\brief Routines to read in the inputs needed for the radiative transfer 
!! calculations.
!!
!! @author Jason Cole
!

MODULE read_input_mod

  PRIVATE :: read_rfmip_input
  PUBLIC  :: rfmip_number_expt
  PUBLIC  :: rfmip_number_site
  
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
    
    ! Read in the data for the CMIP6/RFMIP profiles
    ! The data contains a number of sites and a number of experiments for each
    ! site.  The profiles for experiments and sites will be "unfolded" into the
    ! single column number dimension and manipulated as needed for the output.
    
    USE arrays_mod
    USE read_config_file_mod, only : cfg_values
    USE netcdf
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    ! LOCAL
    INTEGER :: ilg     ! Number of profiles
    INTEGER :: ilev    ! Number of vertical layers
    INTEGER :: lev     ! Number of vertical layer interfaces
    INTEGER :: n_sites ! Number of sites
    INTEGER :: n_expt  ! Number of experiments
    
    INTEGER :: i_site  ! Counter over site
    INTEGER :: i_expt  ! Counter over experiments
    INTEGER :: il      ! Counter over profiles
    
    ! Open the input file.
    
    ! First read in the dimensions, checking that they match those set in the 
    ! configuration file.  If not exit the program.
    
    ! Now read in the data.
    
    ! First get the 1D data for the experiments (same for all sites)
    ! Put it into the appropriate array for the RT experiment
    
    ! Now get the profile data (different for each site and potentially experiment)
    ! Put it into the appropriate array for the RT experiment
    
    
    ! Close the input file
    
    RETURN
    
  END SUBROUTINE read_rfmip_input
  
END MODULE read_input_mod

!> \file
!> Routines to read in the inputs needed for the radiative transfer 
!! calculations.
