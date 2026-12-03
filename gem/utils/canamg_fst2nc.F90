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
  ! Precomputed regridding weights (see docs/source/development_plans/inline_netcdf_output.md, Phase 2)
  character(len=8)    :: regrid_method = "ESMF"  ! "ESMF" (default) or "SMM" (apply weights_file)
  character(len=1024) :: weights_file = ""       ! Weight file to read ("SMM") or to write (write_weights)
  logical             :: write_weights = .false. ! Also save the ESMF regridding to weights_file
  logical             :: weights_only = .false.  ! Only write weights_file, then stop
  character(len=1024) :: weights_src_file = ""   ! With weights_only: model output file that defines the grid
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
                        nc_deflate_L,   &
                        regrid_method,  &
                        weights_file,   &
                        write_weights,  &
                        weights_only,   &
                        weights_src_file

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

  ! The output settings list the variables to convert; making weights needs only the grid
  if (.not. weights_only) then
     write(6,*) "canamg_fst2nc.F90: reading output_settings namelist"
     write(6,*) " "
     err = read_outcfg(trim(Path_workdir_S) // "/input/output_settings")
  end if

  ni_g = nint(360.0 / model_resol)
  nj_g = nint(180.0 / model_resol)
  call esmf_regrid_canamg(Path_workdir_S, segment_start_date_S, runStart_S, expDate_S, &
                          indx, numDays, outfile_type, level_type, nc_deflate_L,     &
                          regrid_method, weights_file, write_weights, weights_only,  &
                          weights_src_file)

  call MPI_finalize(err)

 end program canamg_regrid2nc
