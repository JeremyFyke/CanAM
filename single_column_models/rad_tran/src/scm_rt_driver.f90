!>\file
!>\brief A driver to run the CCCma radiative transfer model in an "offline" single 
!! column model.
!! @author Jason Cole
!

PROGRAM SCM_RT_DRIVER

!===============================================================================
! This code is the driver of calls to run the CCCma radiative transfer model in
! a single column mode.
! It has 3 main parts.
!
! 1. Read in the required profile information and set variables needed for the
!    radiative transfer calculations.
!
! 2. Perform the radiative transfer calculations.  This will use calls to the
!    radiative transfer routines in CanAM to the fullest extent possible.
!
! 3. Write out the results of the radiative transfer calculations.
!
! The input will be a combination of netCDF, namelists and perhaps text files.
! The output will be a netCDF file.
!===============================================================================
  
  USE read_config_file_mod, only : cfg_values, &
                                   read_config_file
  
  USE arrays_mod
  
  USE read_input_mod, only : read_input_data
  
  USE write_output_mod, only : write_rfmip_output
  
  USE manipulate_arrays_mod, only : alloc_dealloc_arrays, &
                                    zero_arrays
  
  USE initialization_rt_mod, only : init_rng
  
  USE parameters_mod, only : MAXLEN_CHAR
  
  IMPLICIT NONE

! Local variables

  type(cfg_values) :: &
  cfg_settings

  CHARACTER(LEN=MAXLEN_CHAR) :: &
  cfg_filename
  
  LOGICAL :: &
  allocate_arrays ! Indicate if arrays should allocated (true) or deallocated (false)
  
!    INTEGER, INTENT(OUT) :: LCSW      !< Perform solar calculation, no=0, yes=1 [1] ! set in driver
!    INTEGER, INTENT(OUT) :: LCLW      !< Perform thermal calculation, no=0, yes=1 [1] ! set in driver
!    INTEGER, INTENT(OUT) :: JLAT      !< Point for printing diagnostic output [1]
!    INTEGER, INTENT(OUT) :: KOUNT     !< CanAM timestep count [1]
!    REAL, INTENT(OUT) :: SOLV !< Is there variability in the incident solar radiation for each band [1]
!    REAL, INTENT(OUT) :: CLDWATMIN !< Minimum amount for cloud water content [1]
  
!===============================================================================
! Read the command line arguments.
!===============================================================================
cfg_filename = "../cfg/rfmip.cfg" ! Temporary hard code for now.

!===============================================================================
! Read the configuration file.
!===============================================================================

  CALL read_config_file(cfg_filename,    & ! INPUT
                        cfg_settings     ) ! OUTPUT

!===============================================================================
! Allocate arrays as needed and initialize all to zero.
!===============================================================================
  allocate_arrays = .true.
  
  CALL alloc_dealloc_arrays(allocate_arrays, & ! INPUT
                            cfg_settings     )
  CALL zero_arrays()

!===============================================================================
! Read in the input.
!===============================================================================

  CALL read_input_data(cfg_settings)

!===============================================================================
! Set up for the radiative transfer calculations.
!===============================================================================

  CALL init_rng(cfg_settings)
!  CALL init_common_blocks()
  
!  CALL subgrid_clouds(cfg_settings)
!  CALL set_aerosols(cfg_settings)
!  CALL set_gases(cfg_settings)
  
!===============================================================================
! Perform the radiative transfer calculations.
!===============================================================================


!===============================================================================
! Save the results to a file.
!===============================================================================

  ! CALL write_rfmip_output()

!===============================================================================
! Clean up things so the code exits in a nice clean state.
!===============================================================================
  allocate_arrays = .false.
  
  CALL alloc_dealloc_arrays(allocate_arrays, & ! INPUT
                            cfg_settings     )

END PROGRAM scm_rt_driver

!> \file
!> This routine drives the CCCma atmiospheric radiative transfer code in an
!! offline single column mode.
