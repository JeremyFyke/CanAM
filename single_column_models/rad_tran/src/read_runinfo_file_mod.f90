!>\file
!>\brief Read in the information from the file with the run information
!!
!! @author Jason Cole
!

MODULE read_runinfo_file_mod
    
CONTAINS
  
  SUBROUTINE read_runinfo_file(runinfo_filename,  & ! INPUT
                               cfg_filename,      & ! OUTPUT
                               input_filename,    &
                               output_dir,        &
                               output_filename    )
                                   
    USE parameters_mod, only : MAXLEN_CHAR, &
                               EXIT_CODE_RUNINFO

    IMPLICIT NONE
    
    ! INPUT 
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: runinfo_filename !< Name of the run information file
            
    ! OUTPUT
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(OUT) :: cfg_filename !< Name of the configuration file
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(OUT) :: input_filename !< Name of the input file
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(OUT) :: output_dir !< Name of the input file
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(OUT) :: output_filename !< Name of the output file
    
    ! LOCAL
    INTEGER :: iu
    LOGICAL :: ok
    
    ! Define the configuration namelist
    namelist /runinfo/ cfg_filename,   &
                       input_filename, &
                       output_dir,     &
                       output_filename
                             
    ! Read in the configuration file namelist.
    
    INQUIRE(file=TRIM(runinfo_filename),exist=ok)
    
    IF (ok) THEN
      iu = 16
      OPEN(iu,file=TRIM(runinfo_filename),form='formatted')
      READ(iu,nml=runinfo)
      CLOSE(iu)
    ELSE
      WRITE(6,*) 'Error opening run information file ',TRIM(runinfo_filename)
      STOP EXIT_CODE_RUNINFO
    ENDIF ! ok
        
    RETURN
    
  END SUBROUTINE read_runinfo_file
  
  
END MODULE read_runinfo_file_mod

!> \file
!> Read in the information from the run information file.  The information is 
!! provided in a namelist.
