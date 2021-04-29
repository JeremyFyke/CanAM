!>\file
!>\brief Routines to read in the command line arguments
!!
!! @author Jason Cole
!

MODULE read_command_line_mod

  PRIVATE :: print_help
  PUBLIC  :: read_command_line

CONTAINS

  SUBROUTINE read_command_line(runinfo_filename)
  
    USE parameters_mod, only : MAXLEN_CHAR, &
                               NUM_ARGS,    &
                               EXIT_CODE_READ_COMMAND
    
   
    IMPLICIT NONE
    
    ! OUTPUT 
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(OUT) :: runinfo_filename !< Name of file with the information about the run/calculation
    
    ! LOCAL
    INTEGER :: n_args
    
    ! Figure out the number of command line argument(s)
    
    n_args = command_argument_count()
    
    ! Read the command line argument
    if (n_args /= NUM_ARGS) then
      WRITE(*,*) 'Expected 1 argument on command line.  Exiting.'
      STOP EXIT_CODE_READ_COMMAND
    else 
      CALL get_command_argument(1,runinfo_filename)
    end if
    
    RETURN
    
  END SUBROUTINE read_command_line
  
END MODULE read_command_line_mod
    
  
