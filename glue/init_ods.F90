!> \file
!> \brief Copy ODS scenario values for gas-phase chem into arrays
!!
!! @author Kimberlee Dube (Spring 2024)
!

subroutine init_ods (mynode)
    !***********************************************************************
    ! Copy ODS values from the arrays into which they were read off a file 
    !                 to   the model arrays
    !
    ! This subroutine is called only when gas-phase chemistry is active, and
    ! then only when chemistry uses transient ozone-depleting substances (ODS)
    !
    ! input
    !   integer*4 :: mynode  mpi node (used to restrict i/o to node 0)
    !
    !***********************************************************************
    use ghgts_defs
    use em_scenarios_defs, only : ods_offset

    use agcm_types_mod,    only : phys_options
  
  
    implicit none
  
    !--- input
    integer(kind=4), intent(in) :: mynode !< mpi node used to restrict i/o to node 0
  
    !--- local
    integer, parameter :: verbose=0 !< 0: silent mode, >0: verbose mode
  
    !-----------------------------------------------------------------------
    ! If time interpolation of transient ODS amounts is required, then read
    ! the appropriate values from the ODSTS_fN arrays (coming from file 
    ! ODS_TRANSIENT_FILE) and assign them to the model arrays.
    !
    f1_ods(1:n_f1_ods)      = odsts_f1(1:n_f1_ods)
    f1_time_ods(1:n_f1_ods) = odsts_time(1:n_f1_ods) + ods_offset
  
    f2_ods(1:n_f2_ods)      = odsts_f2(1:n_f2_ods)
    f2_time_ods(1:n_f2_ods) = odsts_time(1:n_f2_ods) + ods_offset

    f3_ods(1:n_f3_ods)      = odsts_f3(1:n_f3_ods)
    f3_time_ods(1:n_f3_ods) = odsts_time(1:n_f3_ods) + ods_offset   
                                      
    f4_ods(1:n_f4_ods)      = odsts_f4(1:n_f4_ods)
    f4_time_ods(1:n_f4_ods) = odsts_time(1:n_f4_ods) + ods_offset

    f5_ods(1:n_f5_ods)      = odsts_f5(1:n_f5_ods)
    f5_time_ods(1:n_f5_ods) = odsts_time(1:n_f5_ods) + ods_offset

    f6_ods(1:n_f6_ods)      = odsts_f6(1:n_f6_ods)
    f6_time_ods(1:n_f6_ods) = odsts_time(1:n_f6_ods) + ods_offset

    cb_ods(1:n_cb_ods)      = odsts_cb(1:n_cb_ods)
    cb_time_ods(1:n_cb_ods) = odsts_time(1:n_cb_ods) + ods_offset
  
    if (verbose>0 .and. mynode==0) then
      write(6,*) 'F1: n=', n_f1_ods
      write(6,'(1p10e12.4)') f1_ods(1:n_f1_ods)
  
      write(6,*) 'F2: n=', n_f2_ods
      write(6,'(1p10e12.4)') f2_ods(1:n_f2_ods)

      write(6,*) 'F3: n=', n_f3_ods
      write(6,'(1p10e12.4)') f3_ods(1:n_f3_ods)

      write(6,*) 'F4: n=', n_f4_ods
      write(6,'(1p10e12.4)') f4_ods(1:n_f4_ods)
      
      write(6,*) 'F5: n=', n_f5_ods
      write(6,'(1p10e12.4)') f5_ods(1:n_f5_ods)

      write(6,*) 'F6: n=', n_f6_ods
      write(6,'(1p10e12.4)') f6_ods(1:n_f6_ods)

      write(6,*) 'CB: n=', n_cb_ods
      write(6,'(1p10e12.4)') cb_ods(1:n_cb_ods)

    endif
  
    return
  
  end subroutine init_ods
