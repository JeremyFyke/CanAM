 program canamg_regrid2nc
  use read_outcfg_vars,  only: read_outcfg
  use regrid_canamg_mod, only: esmf_regrid_canamg
  use mpi

  implicit none
  integer :: err
  integer :: istat
  integer :: imonth
  integer :: numS
  integer :: numDays
  character(len=256) :: Path_workdir_S
  character(len=10)  :: runDate_S, month_S, totalDays_S
  character(len=3)   :: outfile_type

  if (command_argument_count() < 3) then
     write(*, *) "*** This program requires at least 3 arguments ***"
     write(*, *) " The first argument must be the path to the model directory"
     write(*, *) " The second argument must be the type of file to output ('ncf' or 'ccc' or 'fst')"
     write(*, *) " The third argument must be model start date in the form YYYYMMDDHH"
     write(*, *) " And the fourth argument must be the total number of days of model output to process"
     stop
  end if

! Get positional command line arguments
! 1. The Path to the model fst output directory and output_cfg file (contained in "input/" sub-folder)
  call get_command_argument(1, Path_workdir_S)
! 2. The Path to the model fst output directory and output_cfg file (contained in "input/" sub-folder)
  call get_command_argument(2, outfile_type)
! 3. The datetime string for the model run in the form YYYYMMDDHH
  call get_command_argument(3, runDate_S, numS)
  if (numS /= 10) then
     write(*, *) " The second argument must be a character type of the form YYYYMMDDHH"
     stop
  end if
! 4. The month of the year to process [Use zero to specify number of days starting from Jan. 1]
  call get_command_argument(4, month_S)
  read(month_S, '(I2)') imonth
! 5. If argument (3) above is < 1 or > 12, use this argument to specify the total number of
!    days in the model output to process (starting from January 1st)
  if (command_argument_count() >= 5) then
     call get_command_argument(5, totalDays_S)
     read(totalDays_S, '(I3)') numDays
  else
     numDays = 0
  end if

  call MPI_init(err)

  istat = read_outcfg(trim(Path_workdir_S) // "/input/output_settings")

  call esmf_regrid_canamg(Path_workdir_S, runDate_S, imonth, numDays, outfile_type)

  call MPI_finalize(err)

 end program canamg_regrid2nc
