!> \file test_ncout_abort.F90
!> \brief Error paths of the canam_ncout library. Each case must stop through ncout_abort
!! with a specific message; CTest checks the message (see CMakeLists.txt). A case that
!! returns normally prints "NOT ABORTED" and fails.
!!
!! Usage: test_ncout_abort <case>
program test_ncout_abort

  use, intrinsic :: iso_fortran_env, only: real32, real64, output_unit
  use canam_ncout_util_mod
  use canam_ncout_writer_mod

  implicit none

  integer, parameter :: nx = 2       ! Points along x on each panel
  integer, parameter :: ny = 2       ! Rows on each panel
  character(len=64) :: test_case
  type(ncout_file_t) :: file
  type(ncout_grid_t) :: grid
  type(ncout_var_meta_t) :: var
  type(ncout_options_t) :: options
  type(ncout_axis_t) :: axis
  real(real64), dimension(nx, 2 * ny) :: lon, lat, weight
  real(real64), dimension(4, nx, 2 * ny) :: corners
  real(real32), dimension(nx, 2 * ny) :: plane
  character(len=:), allocatable :: name
  integer :: i, j
  integer, dimension(3) :: ymd

  call get_command_argument(1, test_case)
  do j = 1, 2 * ny
    do i = 1, nx
      lon(i, j) = 10.0_real64 * i
      lat(i, j) = 10.0_real64 * j - 45.0_real64
    end do
  end do
  grid = ncout_make_grid_yinyang(lon, lat)
  axis%name = 'alevel'
  axis%values = [0.5_real64, 0.7_real64, 1.0_real64]
  var%name = 'TT'
  var%operation = NCOUT_OP_INST
  plane = 1.0_real32

  select case (trim(test_case))
  case ('plane_earlier')
    call ncout_file_create(file, 'abort_plane_earlier.nc', var, grid, options, axis)
    call ncout_write_plane(file, 2.0_real64, 1, plane)
    call ncout_write_plane(file, 1.0_real64, 1, plane)
  case ('level_twice')
    call ncout_file_create(file, 'abort_level_twice.nc', var, grid, options, axis)
    call ncout_write_plane(file, 1.0_real64, 2, plane)
    call ncout_write_plane(file, 1.0_real64, 2, plane)
  case ('level_range')
    call ncout_file_create(file, 'abort_level_range.nc', var, grid, options, axis)
    call ncout_write_plane(file, 1.0_real64, 4, plane)
  case ('bounds_differ')
    var%operation = NCOUT_OP_MEAN
    call ncout_file_create(file, 'abort_bounds_differ.nc', var, grid, options, axis)
    call ncout_write_plane(file, 1.0_real64, 1, plane, [0.0_real64, 1.0_real64])
    call ncout_write_plane(file, 1.0_real64, 2, plane, [0.5_real64, 1.0_real64])
  case ('record_earlier')
    call ncout_file_create(file, 'abort_record_earlier.nc', var, grid, options)
    call ncout_write_record(file, 2.0_real64, plane)
    call ncout_write_record(file, 2.0_real64, plane)
  case ('dlev_plev')
    name = ncout_file_name('run', '1d', [2003, 1, 1], [2003, 1, 31], 'TT', .true., 'mean', .true., &
                           on_diag_level=.true.)
  case ('token_plev')
    name = ncout_file_name('run', '1d', [2003, 1, 1], [2003, 1, 31], 'GZ', .true., 'mean', .true., &
                           level_token='mom')
  case ('token_chars')
    name = ncout_file_name('run', '1d', [2003, 1, 1], [2003, 1, 31], 'GZ', .false., 'mean', .true., &
                           level_token='a_b')
  case ('bad_vertices')
    call ncout_grid_set_vertices(grid, corners(:, :, 1:ny), corners(:, :, 1:ny))
  case ('weight_range')
    weight = 1.5_real64
    call ncout_grid_set_overlap_weight(grid, weight)
  case ('height_axis')
    var%height = 2.0_real64
    call ncout_file_create(file, 'abort_height_axis.nc', var, grid, options, axis)
  case ('bad_date')
    ymd = ncout_noleap_date([2003, 2, 29], 0.0_real64, 1.0_real64)
  case ('env_unset')
    write(output_unit, '(a)') ncout_expand_env('/a/${NCOUT_TEST_UNSET_VARIABLE}/b')
  case ('env_brace')
    write(output_unit, '(a)') ncout_expand_env('/a/${NCOUT_TEST_VAR/b')
  case default
    write(output_unit, '(a)') 'test_ncout_abort: unknown case "' // trim(test_case) // '"'
    error stop 2
  end select
  write(output_unit, '(a)') 'test_ncout_abort: NOT ABORTED: ' // trim(test_case)
  error stop 3

end program test_ncout_abort
