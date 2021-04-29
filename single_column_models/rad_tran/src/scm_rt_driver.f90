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
  
  USE read_command_line_mod, only : read_command_line
  
  USE read_runinfo_file_mod, only : read_runinfo_file
  
  USE read_config_file_mod, only : cfg_values, &
                                   read_config_file
  
  USE arrays_mod
  
  USE read_input_mod, only : read_input_data
  
  USE write_output_mod, only : write_output
  
  USE manipulate_arrays_mod, only : alloc_dealloc_arrays, &
                                    zero_arrays
  
  USE initialization_rt_mod, only : init_rng, &
                                    init_common_blocks
  
  USE parameters_mod, only : MAXLEN_CHAR
  
  USE subgrid_clouds_mod, only : subgrid_clouds
  
  USE rad_tran_calc_mod, only : rad_tran_calc
  
  IMPLICIT NONE

! Local variables

  type(cfg_values) :: &
  cfg_settings

  CHARACTER(LEN=MAXLEN_CHAR) :: &
  runinfo_filename,             &
  cfg_filename,                 &
  input_filename,               &
  output_dir,                   &
  output_filename
  
  LOGICAL :: &
  allocate_arrays ! Indicate if arrays should allocated (true) or deallocated (false)
  
!    INTEGER, INTENT(OUT) :: LCSW      !< Perform solar calculation, no=0, yes=1 [1] ! set in driver
!    INTEGER, INTENT(OUT) :: LCLW      !< Perform thermal calculation, no=0, yes=1 [1] ! set in driver
!    INTEGER, INTENT(OUT) :: JLAT      !< Point for printing diagnostic output [1]
!    INTEGER, INTENT(OUT) :: KOUNT     !< CanAM timestep count [1]
  
!===============================================================================
! Read in the command line information.
!===============================================================================

  CALL read_command_line(runinfo_filename)  
  
!===============================================================================
! Read the file with the run information.
!===============================================================================
  
  CALL read_runinfo_file(runinfo_filename, & ! INPUT
                         cfg_filename,     & ! OUTPUT
                         input_filename,   &
                         output_dir,       &
                         output_filename   )
  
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
! Initialize variables as needed.
!===============================================================================

  CALL init_rng(cfg_settings)
  CALL init_common_blocks(cfg_settings) ! Need to also send in pressures to set lev1

!===============================================================================
! Read in the input.
!===============================================================================

  CALL read_input_data(input_filename, &
                       cfg_settings    )

!===============================================================================
! Set up for the radiative transfer calculations.
!===============================================================================
  if (cfg_settings%compute_subgrid_clouds) then

    CALL subgrid_clouds(cfg_settings)

  end if 
  
!===============================================================================
! Perform the radiative transfer calculations.
!===============================================================================

  CALL rad_tran_calc(cfg_settings)
  
!===============================================================================
! Save the results to file(s).
!===============================================================================

 CALL write_output(output_dir,      &
                   output_filename, &
                   cfg_settings     )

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
