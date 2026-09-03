 program canamg_regrid2nc
  use read_outcfg_vars,  only: read_outcfg
  use regrid_canamg_mod, only: esmf_regrid_canamg, ni_g, nj_g
  use mpi

  implicit none
  integer :: err
  integer :: nml_iu
  integer :: indx
  integer :: numDays = 0
  logical :: nc_deflate_L = .false.
  real :: model_resol = 1.0  ! In degrees
  character(len=256) :: Path_workdir_S = "$$$$"
  character(len=10)  :: expDate_S = "1850010101", runStart_S = "1850010101"
  character(len=10)  :: segment_start_date_S
  character(len=3)   :: outfile_type = "ncf"
  character(len=5)   :: level_type
  character(len=2)   :: index_S

  namelist /regrid_opt/ Path_workdir_S, &
                        outfile_type,   &
                        runStart_S,     &
                        expDate_S,      &
                        numDays,        &
                        model_resol,    &
                        nc_deflate_L

  nml_iu = 15
  open(nml_iu, file="regridding_settings.nml", action="READ")
  read(nml_iu, nml = regrid_opt)
  write(*, regrid_opt)
  close(nml_iu)
  call get_command_argument(1, index_S)
  read(index_S, '(I2)') indx
  call get_command_argument(2, segment_start_date_S)
  call get_command_argument(3, level_type)
  if (level_type(1:4) == "pres") level_type = "pres "

  call MPI_init(err)

  write(6,*) "canamg_fst2nc.F90: reading output_settings namelist"
  write(6,*) " "
  err = read_outcfg(trim(Path_workdir_S) // "/input/output_settings")

  ni_g = nint(360.0 / model_resol)
  nj_g = nint(180.0 / model_resol)
  call esmf_regrid_canamg(Path_workdir_S, segment_start_date_S, runStart_S, expDate_S, &
                          indx, numDays, outfile_type, level_type, nc_deflate_L)

  call MPI_finalize(err)

 end program canamg_regrid2nc
