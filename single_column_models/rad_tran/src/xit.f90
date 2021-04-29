!>\file
!>\brief Exit routine for single column model
!!
!! @author Jason Cole
!

  SUBROUTINE XIT(NAME,N)

    IMPLICIT NONE
    
    ! INPUT
    INTEGER, INTENT(IN) :: N !< Exit value [1]
    CHARACTER(LEN=*), INTENT(IN) :: NAME !< Exit message [1]
    
    WRITE(*,*) TRIM(NAME), N
    stop 
    
    RETURN
  END SUBROUTINE XIT
