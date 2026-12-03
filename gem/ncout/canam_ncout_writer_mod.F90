!> \file canam_ncout_writer_mod.F90
!> \brief Per-variable CF netCDF output files for CanAM (one variable, many time records).
!!
!! Each file holds one output variable on either
!!  - a regular lat-lon grid: dimensions (lon, lat[, <level>], time), or
!!  - the native GEM Yin-Yang grid: dimensions (x, y, panel[, <level>], time), with 2-D
!!    auxiliary coordinates lon(x, y, panel) and lat(x, y, panel).
!! Yin-Yang data are passed in the layout of a GEM 'U'-grid record, (nip, njp[, nk]) with
!! the Yin panel in rows 1..njp/2; in memory this is the same as (nip, njp/2, 2[, nk]),
!! so no copy is needed.
!!
!! Optional grid information, set with the ncout_grid_set_* routines:
!!  - cell corners (Yin-Yang): lon_vertices and lat_vertices(nv=4, x, y, panel), named by
!!    the bounds attribute of lon and lat, so that CDO, xESMF or ncremap can regrid;
!!  - cell areas: cell_area, named by the data variable's cell_measures;
!!  - the Yin-Yang overlap weight: yy_weight, named by ancillary_variables. A global mean
!!    on the native grid is sum(cell_area * yy_weight * f) / sum(cell_area * yy_weight).
!!
!! The time axis is unlimited and double precision, with optional CF time bounds. Data
!! variables are float with _FillValue, cell_methods, one horizontal plane per chunk and
!! optional deflate. Quantization (netCDF-Fortran 4.6 or later) is compiled in only with
!! -DNCOUT_HAVE_QUANTIZE.
!!
!! Records are written whole (ncout_write_record) or one level at a time
!! (ncout_write_plane), as the model's output ranks receive them.
!!
!! See docs/source/development_plans/inline_netcdf_output.md (D5, D6 and Phase 2).
module canam_ncout_writer_mod

  use, intrinsic :: iso_fortran_env, only: real32, real64
  use netcdf
  use canam_ncout_util_mod, only: ncout_check, ncout_abort, ncout_cell_methods, ncout_is_valid_operation, &
                                  NCOUT_FILL_VALUE, NCOUT_OP_MEAN, NCOUT_OP_INST

  implicit none

  private

  !> Kinds of horizontal grid
  integer, parameter, public :: NCOUT_GRID_NONE = 0     !< Not defined
  integer, parameter, public :: NCOUT_GRID_LATLON = 1   !< Regular longitude-latitude grid
  integer, parameter, public :: NCOUT_GRID_YINYANG = 2  !< Native GEM Yin-Yang grid

  !> Length of short text fields (names, units)
  integer, parameter, public :: NCOUT_SHORT_LEN = 64
  !> Length of long text fields (descriptions, formulas)
  integer, parameter, public :: NCOUT_LONG_LEN = 256

  !> Horizontal grid description.
  type, public :: ncout_grid_t
    integer :: kind = NCOUT_GRID_NONE                       !< NCOUT_GRID_LATLON or NCOUT_GRID_YINYANG
    integer :: nx = 0                                       !< Points along x (lon, or x on each panel)
    integer :: ny = 0                                       !< Points along y (lat, or y on each panel)
    integer :: npanel = 1                                   !< 1 for lat-lon, 2 for Yin-Yang
    real(real64), dimension(:),     allocatable :: lon      !< Lat-lon: longitudes (nx)
    real(real64), dimension(:),     allocatable :: lat      !< Lat-lon: latitudes (ny)
    real(real64), dimension(:,:),   allocatable :: lon_bnds !< Lat-lon: longitude bounds (2, nx)
    real(real64), dimension(:,:),   allocatable :: lat_bnds !< Lat-lon: latitude bounds (2, ny)
    real(real64), dimension(:,:,:), allocatable :: lon2d    !< Yin-Yang: longitudes (nx, ny, 2)
    real(real64), dimension(:,:,:), allocatable :: lat2d    !< Yin-Yang: latitudes (nx, ny, 2)
    real(real64), dimension(:,:,:,:), allocatable :: lon_vertices !< Yin-Yang: corner longitudes (4, nx, ny, 2)
    real(real64), dimension(:,:,:,:), allocatable :: lat_vertices !< Yin-Yang: corner latitudes (4, nx, ny, 2)
    real(real64), dimension(:,:,:), allocatable :: cell_area !< Cell areas in m2 (nx, ny, npanel)
    real(real64), dimension(:,:,:), allocatable :: overlap_weight !< Yin-Yang overlap weight (nx, ny, 2)
  end type ncout_grid_t

  !> Vertical (or other non-horizontal, non-time) axis description.
  type, public :: ncout_axis_t
    character(len=NCOUT_SHORT_LEN) :: name = ''           !< Dimension and coordinate name, e.g. 'plev'
    character(len=NCOUT_LONG_LEN)  :: long_name = ''      !< long_name attribute
    character(len=NCOUT_SHORT_LEN) :: units = ''          !< units attribute ('' for none)
    character(len=NCOUT_LONG_LEN)  :: standard_name = ''  !< standard_name attribute ('' for none)
    character(len=8)               :: positive = ''       !< 'up', 'down' or '' (none)
    logical                        :: is_vertical = .true. !< Adds axis = "Z" when true
    character(len=NCOUT_LONG_LEN)  :: formula = ''        !< Optional formula attribute
    character(len=NCOUT_LONG_LEN)  :: formula_terms = ''  !< Optional formula_terms attribute
    real(real64), dimension(:),   allocatable :: values   !< Coordinate values (n)
    real(real64), dimension(:,:), allocatable :: bounds   !< Optional CF bounds (2, n)
    real(real64), dimension(:),   allocatable :: ap       !< Optional formula term 'ap' (n)
    real(real64), dimension(:),   allocatable :: b        !< Optional formula term 'b' (n)
    character(len=NCOUT_SHORT_LEN), dimension(:), allocatable :: labels !< Optional text label of each level
  end type ncout_axis_t

  !> Description of the output variable.
  type, public :: ncout_var_meta_t
    character(len=NCOUT_SHORT_LEN) :: name = ''              !< Variable name in the file, e.g. 'TT'
    character(len=NCOUT_LONG_LEN)  :: long_name = ''         !< long_name attribute
    character(len=NCOUT_SHORT_LEN) :: units = ''             !< units attribute
    character(len=NCOUT_LONG_LEN)  :: standard_name = ''     !< CF standard_name ('' for none)
    character(len=16)              :: operation = NCOUT_OP_MEAN !< Time operation (mean, inst, max, min, sum)
    real(real64)                   :: height = -1.0_real64   !< Height above the surface (m) of a field on
                                                             !! a single near-surface level; < 0 for none
    character(len=NCOUT_SHORT_LEN), dimension(:), allocatable :: att_names  !< Extra text attributes: names
    character(len=NCOUT_LONG_LEN),  dimension(:), allocatable :: att_values !< Extra text attributes: values
  end type ncout_var_meta_t

  !> File-level options.
  type, public :: ncout_options_t
    character(len=NCOUT_LONG_LEN)  :: time_units = 'days since 1850-01-01 00:00:00' !< Units of the time axis
    character(len=32)              :: calendar = 'noleap'  !< CF calendar
    logical                        :: time_bounds = .true. !< Write time_bnds (never for instantaneous values)
    integer                        :: deflate_level = 0    !< 0 (off) to 9
    logical                        :: shuffle = .true.     !< Byte shuffle before deflate
    integer                        :: quantize_nsd = 0     !< Significant digits kept by quantization; 0 = off
  end type ncout_options_t

  !> An open output file.
  type, public :: ncout_file_t
    integer :: ncid = -1               !< netCDF id (-1 when closed)
    character(len=:), allocatable :: path !< File path
    integer :: varid = -1              !< Data variable id
    integer :: time_varid = -1         !< time variable id
    integer :: time_bnds_varid = -1    !< time_bnds variable id (-1 if none)
    integer :: grid_kind = NCOUT_GRID_NONE !< Horizontal grid kind
    integer :: nx = 0                  !< Points along x
    integer :: ny = 0                  !< Points along y (per panel)
    integer :: npanel = 1              !< Panels (2 for Yin-Yang)
    integer :: nz = 0                  !< Levels (0 if no vertical axis)
    integer :: nrec = 0                !< Time records written so far
    real(real64) :: last_time = 0.0_real64              !< Time of the last record
    real(real64), dimension(2) :: last_bounds = 0.0_real64 !< Time bounds of the last record
    logical, dimension(:), allocatable :: level_written !< Levels written in the last record (max(nz, 1))
    integer :: nincomplete = 0         !< Records closed with levels missing (ncout_write_plane)
  end type ncout_file_t

  public :: ncout_make_grid_latlon
  public :: ncout_make_grid_yinyang
  public :: ncout_grid_set_vertices
  public :: ncout_grid_set_cell_area
  public :: ncout_grid_set_overlap_weight
  public :: ncout_file_create
  public :: ncout_write_record
  public :: ncout_write_plane
  public :: ncout_record_is_complete
  public :: ncout_file_sync
  public :: ncout_file_close

  !> Append one time record (2-D field, or 3-D field with levels last).
  interface ncout_write_record
    module procedure :: write_record_2d_r4
    module procedure :: write_record_3d_r4
  end interface ncout_write_record

contains

  !> Regular lat-lon grid from 1-D axes and CF bounds.
  function ncout_make_grid_latlon(lon, lat, lon_bnds, lat_bnds) result(grid)
    implicit none

    real(real64), dimension(:),   intent(in) :: lon      !< Longitudes (degrees_east)
    real(real64), dimension(:),   intent(in) :: lat      !< Latitudes (degrees_north)
    real(real64), dimension(:,:), intent(in) :: lon_bnds !< Longitude bounds (2, nlon)
    real(real64), dimension(:,:), intent(in) :: lat_bnds !< Latitude bounds (2, nlat)
    type(ncout_grid_t)                       :: grid     !< Grid description

    if (size(lon_bnds, 1) /= 2 .or. size(lon_bnds, 2) /= size(lon)) then
      call ncout_abort('ncout_make_grid_latlon: lon_bnds must have shape (2, nlon)')
    end if
    if (size(lat_bnds, 1) /= 2 .or. size(lat_bnds, 2) /= size(lat)) then
      call ncout_abort('ncout_make_grid_latlon: lat_bnds must have shape (2, nlat)')
    end if
    grid%kind = NCOUT_GRID_LATLON
    grid%nx = size(lon)
    grid%ny = size(lat)
    grid%npanel = 1
    allocate(grid%lon(size(lon)), grid%lat(size(lat)))
    allocate(grid%lon_bnds(2, size(lon)), grid%lat_bnds(2, size(lat)))
    grid%lon(:) = lon
    grid%lat(:) = lat
    grid%lon_bnds(:, :) = lon_bnds
    grid%lat_bnds(:, :) = lat_bnds
  end function ncout_make_grid_latlon

  !> Native Yin-Yang grid from centre coordinates in GEM 'U'-grid layout (nip, njp).
  function ncout_make_grid_yinyang(lon, lat) result(grid)
    implicit none

    real(real64), dimension(:,:), intent(in) :: lon  !< Longitudes (degrees_east), (nip, njp)
    real(real64), dimension(:,:), intent(in) :: lat  !< Latitudes (degrees_north), (nip, njp)
    type(ncout_grid_t)                       :: grid !< Grid description

    integer :: nip, njpo2

    if (any(shape(lon) /= shape(lat))) call ncout_abort('ncout_make_grid_yinyang: lon and lat differ in shape')
    if (mod(size(lon, 2), 2) /= 0) call ncout_abort('ncout_make_grid_yinyang: njp must be even')
    nip = size(lon, 1)
    njpo2 = size(lon, 2) / 2
    grid%kind = NCOUT_GRID_YINYANG
    grid%nx = nip
    grid%ny = njpo2
    grid%npanel = 2
    allocate(grid%lon2d(nip, njpo2, 2), grid%lat2d(nip, njpo2, 2))
    grid%lon2d(:, :, :) = reshape(lon, [nip, njpo2, 2])
    grid%lat2d(:, :, :) = reshape(lat, [nip, njpo2, 2])
  end function ncout_make_grid_yinyang

  !> Add cell corners to a Yin-Yang grid, in GEM 'U'-grid layout (4, nip, njp). The four
  !! corners of each cell go round the cell in order (either direction), as CF requires.
  subroutine ncout_grid_set_vertices(grid, lon_vertices, lat_vertices)
    implicit none

    type(ncout_grid_t),             intent(inout) :: grid         !< Yin-Yang grid
    real(real64), dimension(:,:,:), intent(in)    :: lon_vertices !< Corner longitudes (4, nip, njp)
    real(real64), dimension(:,:,:), intent(in)    :: lat_vertices !< Corner latitudes (4, nip, njp)

    if (grid%kind /= NCOUT_GRID_YINYANG) then
      call ncout_abort('ncout_grid_set_vertices: only Yin-Yang grids take cell corners (lat-lon grids have bounds)')
    end if
    if (any(shape(lon_vertices) /= [4, grid%nx, 2 * grid%ny]) .or. &
        any(shape(lat_vertices) /= [4, grid%nx, 2 * grid%ny])) then
      call ncout_abort('ncout_grid_set_vertices: corners must have shape (4, nip, njp) of the grid')
    end if
    if (allocated(grid%lon_vertices)) deallocate(grid%lon_vertices)
    if (allocated(grid%lat_vertices)) deallocate(grid%lat_vertices)
    allocate(grid%lon_vertices(4, grid%nx, grid%ny, 2), grid%lat_vertices(4, grid%nx, grid%ny, 2))
    grid%lon_vertices(:, :, :, :) = reshape(lon_vertices, [4, grid%nx, grid%ny, 2])
    grid%lat_vertices(:, :, :, :) = reshape(lat_vertices, [4, grid%nx, grid%ny, 2])
  end subroutine ncout_grid_set_vertices

  !> Add cell areas (m2): (nlon, nlat) for a lat-lon grid, (nip, njp) for a Yin-Yang grid.
  subroutine ncout_grid_set_cell_area(grid, area)
    implicit none

    type(ncout_grid_t),           intent(inout) :: grid !< Grid
    real(real64), dimension(:,:), intent(in)    :: area !< Cell areas (m2)

    if (grid%kind == NCOUT_GRID_NONE) call ncout_abort('ncout_grid_set_cell_area: grid not defined')
    if (any(shape(area) /= [grid%nx, grid%ny * grid%npanel])) then
      call ncout_abort('ncout_grid_set_cell_area: area does not have the shape of the grid')
    end if
    if (any(area < 0.0_real64)) call ncout_abort('ncout_grid_set_cell_area: negative cell area')
    if (allocated(grid%cell_area)) deallocate(grid%cell_area)
    allocate(grid%cell_area(grid%nx, grid%ny, grid%npanel))
    grid%cell_area(:, :, :) = reshape(area, [grid%nx, grid%ny, grid%npanel])
  end subroutine ncout_grid_set_cell_area

  !> Add the Yin-Yang overlap weight (GEM's GMSK), in GEM 'U'-grid layout (nip, njp).
  !! The weights of a point and of its copy on the other panel add up to 1.
  subroutine ncout_grid_set_overlap_weight(grid, weight)
    implicit none

    type(ncout_grid_t),           intent(inout) :: grid   !< Yin-Yang grid
    real(real64), dimension(:,:), intent(in)    :: weight !< Overlap weights, 0 to 1

    if (grid%kind /= NCOUT_GRID_YINYANG) then
      call ncout_abort('ncout_grid_set_overlap_weight: only Yin-Yang grids have an overlap weight')
    end if
    if (any(shape(weight) /= [grid%nx, 2 * grid%ny])) then
      call ncout_abort('ncout_grid_set_overlap_weight: weight does not have the shape of the grid')
    end if
    if (any(weight < 0.0_real64) .or. any(weight > 1.0_real64)) then
      call ncout_abort('ncout_grid_set_overlap_weight: weights must be between 0 and 1')
    end if
    if (allocated(grid%overlap_weight)) deallocate(grid%overlap_weight)
    allocate(grid%overlap_weight(grid%nx, grid%ny, 2))
    grid%overlap_weight(:, :, :) = reshape(weight, [grid%nx, grid%ny, 2])
  end subroutine ncout_grid_set_overlap_weight

  !> Create an output file for one variable and write its coordinates.
  !! The file is left open for ncout_write_record.
  subroutine ncout_file_create(file, path, var, grid, options, axis, global_names, global_values)
    implicit none

    type(ncout_file_t),                       intent(out) :: file          !< New open file
    character(len=*),                         intent(in)  :: path          !< File path (overwritten if present)
    type(ncout_var_meta_t),                   intent(in)  :: var           !< Variable description
    type(ncout_grid_t),                       intent(in)  :: grid          !< Horizontal grid
    type(ncout_options_t),                    intent(in)  :: options       !< File options
    type(ncout_axis_t), optional,             intent(in)  :: axis          !< Vertical (or category) axis
    character(len=*), dimension(:), optional, intent(in)  :: global_names  !< Extra global attribute names
    character(len=*), dimension(:), optional, intent(in)  :: global_values !< Extra global attribute values

    integer :: ncid, dim_x, dim_y, dim_panel, dim_z, dim_t, dim_bnds, dim_label, dim_nv
    integer :: id_lon, id_lat, id_lon_bnds, id_lat_bnds, id_panel, id_z, id_z_bnds, id_ap, id_b, id_label
    integer :: id_lon_v, id_lat_v, id_area, id_weight, id_height
    integer :: ndims, k, nz, shuffle
    integer, dimension(5) :: dims, chunks
    integer, dimension(:), allocatable :: horiz_dims
    logical :: has_axis, need_bnds_dim, write_time_bounds, has_vertices, has_area, has_weight, has_height
    character(len=:), allocatable :: ctx, coordinates

    ctx = 'ncout_file_create(' // trim(path) // ')'
    call validate_inputs()

    has_axis = present(axis)
    nz = 0
    if (has_axis) nz = size(axis%values)
    write_time_bounds = options%time_bounds .and. trim(var%operation) /= NCOUT_OP_INST
    has_vertices = allocated(grid%lon_vertices)
    has_area = allocated(grid%cell_area)
    has_weight = allocated(grid%overlap_weight)
    has_height = var%height >= 0.0_real64
    need_bnds_dim = write_time_bounds .or. grid%kind == NCOUT_GRID_LATLON
    if (has_axis) need_bnds_dim = need_bnds_dim .or. allocated(axis%bounds)

    call ncout_check(nf90_create(path, ior(nf90_netcdf4, nf90_clobber), ncid), ctx // ' create')
    file%ncid = ncid
    file%path = trim(path)
    file%grid_kind = grid%kind
    file%nx = grid%nx
    file%ny = grid%ny
    file%npanel = grid%npanel
    file%nz = nz
    file%nrec = 0
    file%nincomplete = 0
    allocate(file%level_written(max(nz, 1)))
    file%level_written(:) = .false.

    ! Dimensions
    if (grid%kind == NCOUT_GRID_LATLON) then
      call ncout_check(nf90_def_dim(ncid, 'lon', grid%nx, dim_x), ctx // ' dimension lon')
      call ncout_check(nf90_def_dim(ncid, 'lat', grid%ny, dim_y), ctx // ' dimension lat')
    else
      call ncout_check(nf90_def_dim(ncid, 'x', grid%nx, dim_x), ctx // ' dimension x')
      call ncout_check(nf90_def_dim(ncid, 'y', grid%ny, dim_y), ctx // ' dimension y')
      call ncout_check(nf90_def_dim(ncid, 'panel', 2, dim_panel), ctx // ' dimension panel')
    end if
    if (has_axis) then
      call ncout_check(nf90_def_dim(ncid, trim(axis%name), nz, dim_z), ctx // ' dimension ' // trim(axis%name))
    end if
    call ncout_check(nf90_def_dim(ncid, 'time', nf90_unlimited, dim_t), ctx // ' dimension time')
    if (need_bnds_dim) call ncout_check(nf90_def_dim(ncid, 'bnds', 2, dim_bnds), ctx // ' dimension bnds')
    if (has_vertices) call ncout_check(nf90_def_dim(ncid, 'nv', 4, dim_nv), ctx // ' dimension nv')
    if (grid%kind == NCOUT_GRID_LATLON) then
      horiz_dims = [dim_x, dim_y]
    else
      horiz_dims = [dim_x, dim_y, dim_panel]
    end if

    ! Horizontal coordinates
    if (grid%kind == NCOUT_GRID_LATLON) then
      call def_coord(ncid, 'lon', [dim_x], 'longitude', 'degrees_east', 'longitude', 'X', 'lon_bnds', id_lon, ctx)
      call def_coord(ncid, 'lat', [dim_y], 'latitude', 'degrees_north', 'latitude', 'Y', 'lat_bnds', id_lat, ctx)
      call ncout_check(nf90_def_var(ncid, 'lon_bnds', nf90_double, [dim_bnds, dim_x], id_lon_bnds), ctx // ' lon_bnds')
      call ncout_check(nf90_def_var(ncid, 'lat_bnds', nf90_double, [dim_bnds, dim_y], id_lat_bnds), ctx // ' lat_bnds')
    else if (has_vertices) then
      call def_coord(ncid, 'lon', [dim_x, dim_y, dim_panel], 'longitude', 'degrees_east', 'longitude', '', &
                     'lon_vertices', id_lon, ctx)
      call def_coord(ncid, 'lat', [dim_x, dim_y, dim_panel], 'latitude', 'degrees_north', 'latitude', '', &
                     'lat_vertices', id_lat, ctx)
      call ncout_check(nf90_def_var(ncid, 'lon_vertices', nf90_double, [dim_nv, dim_x, dim_y, dim_panel], &
                                    id_lon_v), ctx // ' lon_vertices')
      call ncout_check(nf90_def_var(ncid, 'lat_vertices', nf90_double, [dim_nv, dim_x, dim_y, dim_panel], &
                                    id_lat_v), ctx // ' lat_vertices')
      ! CF 7.1: boundary variables take their units from lon and lat
    else
      call def_coord(ncid, 'lon', [dim_x, dim_y, dim_panel], 'longitude', 'degrees_east', 'longitude', '', '', &
                     id_lon, ctx)
      call def_coord(ncid, 'lat', [dim_x, dim_y, dim_panel], 'latitude', 'degrees_north', 'latitude', '', '', &
                     id_lat, ctx)
    end if
    if (grid%kind == NCOUT_GRID_YINYANG) then
      call ncout_check(nf90_def_var(ncid, 'panel', nf90_int, [dim_panel], id_panel), ctx // ' panel')
      call put_text_att(ncid, id_panel, 'long_name', 'Yin-Yang panel', ctx)
      call ncout_check(nf90_put_att(ncid, id_panel, 'flag_values', [1, 2]), ctx // ' panel flag_values')
      call put_text_att(ncid, id_panel, 'flag_meanings', 'yin yang', ctx)
    end if

    ! Cell areas and the Yin-Yang overlap weight
    id_area = -1
    id_weight = -1
    if (has_area) then
      call ncout_check(nf90_def_var(ncid, 'cell_area', nf90_double, horiz_dims, id_area), ctx // ' cell_area')
      call put_text_att(ncid, id_area, 'standard_name', 'cell_area', ctx)
      call put_text_att(ncid, id_area, 'long_name', 'area of grid cell', ctx)
      call put_text_att(ncid, id_area, 'units', 'm2', ctx)
      if (grid%kind == NCOUT_GRID_YINYANG) call put_text_att(ncid, id_area, 'coordinates', 'lon lat', ctx)
    end if
    if (has_weight) then
      call ncout_check(nf90_def_var(ncid, 'yy_weight', nf90_double, horiz_dims, id_weight), ctx // ' yy_weight')
      call put_text_att(ncid, id_weight, 'long_name', 'Yin-Yang overlap weight', ctx)
      call put_text_att(ncid, id_weight, 'units', '1', ctx)
      call put_text_att(ncid, id_weight, 'coordinates', 'lon lat', ctx)
      call put_text_att(ncid, id_weight, 'comment', 'Weight of each point where the Yin and Yang panels ' // &
                        'overlap (GEM GMSK); the weights of a point and of its copy on the other panel add ' // &
                        'up to 1. Area means: sum(cell_area * yy_weight * f) / sum(cell_area * yy_weight).', ctx)
    end if

    ! Height of a field on a single near-surface level (scalar coordinate)
    id_height = -1
    if (has_height) then
      call ncout_check(nf90_def_var(ncid, 'height', nf90_double, id_height), ctx // ' height')
      call put_text_att(ncid, id_height, 'standard_name', 'height', ctx)
      call put_text_att(ncid, id_height, 'long_name', 'height above the surface', ctx)
      call put_text_att(ncid, id_height, 'units', 'm', ctx)
      call put_text_att(ncid, id_height, 'positive', 'up', ctx)
      call put_text_att(ncid, id_height, 'axis', 'Z', ctx)
    end if

    ! Vertical (or category) axis
    id_z_bnds = -1
    id_ap = -1
    id_b = -1
    id_label = -1
    if (has_axis) then
      if (axis%is_vertical) then
        call def_coord(ncid, trim(axis%name), [dim_z], trim(axis%long_name), trim(axis%units), &
                       trim(axis%standard_name), 'Z', '', id_z, ctx)
      else
        call def_coord(ncid, trim(axis%name), [dim_z], trim(axis%long_name), trim(axis%units), &
                       trim(axis%standard_name), '', '', id_z, ctx)
      end if
      if (len_trim(axis%positive) > 0) call put_text_att(ncid, id_z, 'positive', trim(axis%positive), ctx)
      if (len_trim(axis%formula) > 0) call put_text_att(ncid, id_z, 'formula', trim(axis%formula), ctx)
      if (len_trim(axis%formula_terms) > 0) then
        call put_text_att(ncid, id_z, 'formula_terms', trim(axis%formula_terms), ctx)
      end if
      if (allocated(axis%bounds)) then
        call put_text_att(ncid, id_z, 'bounds', trim(axis%name) // '_bnds', ctx)
        call ncout_check(nf90_def_var(ncid, trim(axis%name) // '_bnds', nf90_double, [dim_bnds, dim_z], id_z_bnds), &
                         ctx // ' ' // trim(axis%name) // '_bnds')
      end if
      if (allocated(axis%ap)) then
        call ncout_check(nf90_def_var(ncid, 'ap', nf90_double, [dim_z], id_ap), ctx // ' ap')
        call put_text_att(ncid, id_ap, 'long_name', 'vertical coordinate formula term: ap(k)', ctx)
      end if
      if (allocated(axis%b)) then
        call ncout_check(nf90_def_var(ncid, 'b', nf90_double, [dim_z], id_b), ctx // ' b')
        call put_text_att(ncid, id_b, 'long_name', 'vertical coordinate formula term: b(k)', ctx)
      end if
      if (allocated(axis%labels)) then
        call ncout_check(nf90_def_dim(ncid, trim(axis%name) // '_strlen', NCOUT_SHORT_LEN, dim_label), &
                         ctx // ' label length')
        call ncout_check(nf90_def_var(ncid, trim(axis%name) // '_label', nf90_char, [dim_label, dim_z], id_label), &
                         ctx // ' ' // trim(axis%name) // '_label')
        call put_text_att(ncid, id_label, 'long_name', trim(axis%long_name), ctx)
      end if
    end if

    ! Time
    call ncout_check(nf90_def_var(ncid, 'time', nf90_double, [dim_t], file%time_varid), ctx // ' time')
    call put_text_att(ncid, file%time_varid, 'standard_name', 'time', ctx)
    call put_text_att(ncid, file%time_varid, 'long_name', 'time', ctx)
    call put_text_att(ncid, file%time_varid, 'units', trim(options%time_units), ctx)
    call put_text_att(ncid, file%time_varid, 'calendar', trim(options%calendar), ctx)
    call put_text_att(ncid, file%time_varid, 'axis', 'T', ctx)
    file%time_bnds_varid = -1
    if (write_time_bounds) then
      call put_text_att(ncid, file%time_varid, 'bounds', 'time_bnds', ctx)
      call ncout_check(nf90_def_var(ncid, 'time_bnds', nf90_double, [dim_bnds, dim_t], file%time_bnds_varid), &
                       ctx // ' time_bnds')
    end if

    ! Data variable: dimensions and chunks of one horizontal plane
    ndims = 0
    call add_dim(dim_x, grid%nx)
    call add_dim(dim_y, grid%ny)
    if (grid%kind == NCOUT_GRID_YINYANG) call add_dim(dim_panel, 2)
    if (has_axis) call add_dim(dim_z, 1)
    call add_dim(dim_t, 1)
    call ncout_check(nf90_def_var(ncid, trim(var%name), nf90_float, dims(1:ndims), file%varid), &
                     ctx // ' variable ' // trim(var%name))
    call ncout_check(nf90_def_var_chunking(ncid, file%varid, nf90_chunked, chunks(1:ndims)), ctx // ' chunking')
    if (options%deflate_level > 0) then
      shuffle = 0
      if (options%shuffle) shuffle = 1
      call ncout_check(nf90_def_var_deflate(ncid, file%varid, shuffle, 1, options%deflate_level), ctx // ' deflate')
    end if
    if (options%quantize_nsd > 0) then
#ifdef NCOUT_HAVE_QUANTIZE
      call ncout_check(nf90_def_var_quantize(ncid, file%varid, nf90_quantize_granularbr, options%quantize_nsd), &
                       ctx // ' quantize')
#else
      call ncout_abort(ctx // ': quantization requested but canam_ncout was built without NCOUT_HAVE_QUANTIZE ' // &
                       '(needs netCDF-Fortran 4.6 or later)')
#endif
    end if
    call ncout_check(nf90_put_att(ncid, file%varid, '_FillValue', NCOUT_FILL_VALUE), ctx // ' _FillValue')
    call ncout_check(nf90_put_att(ncid, file%varid, 'missing_value', NCOUT_FILL_VALUE), ctx // ' missing_value')
    if (len_trim(var%standard_name) > 0) then
      call put_text_att(ncid, file%varid, 'standard_name', trim(var%standard_name), ctx)
    end if
    if (len_trim(var%long_name) > 0) call put_text_att(ncid, file%varid, 'long_name', trim(var%long_name), ctx)
    if (len_trim(var%units) > 0) call put_text_att(ncid, file%varid, 'units', trim(var%units), ctx)
    call put_text_att(ncid, file%varid, 'cell_methods', ncout_cell_methods(var%operation), ctx)
    coordinates = ''
    if (grid%kind == NCOUT_GRID_YINYANG) coordinates = 'lon lat'
    if (id_label > 0) coordinates = trim(coordinates // ' ' // trim(axis%name) // '_label')
    if (has_height) coordinates = trim(coordinates // ' height')
    if (len_trim(coordinates) > 0) then
      call put_text_att(ncid, file%varid, 'coordinates', trim(adjustl(coordinates)), ctx)
    end if
    if (has_area) call put_text_att(ncid, file%varid, 'cell_measures', 'area: cell_area', ctx)
    if (has_weight) call put_text_att(ncid, file%varid, 'ancillary_variables', 'yy_weight', ctx)
    if (allocated(var%att_names)) then
      do k = 1, size(var%att_names)
        call put_text_att(ncid, file%varid, trim(var%att_names(k)), trim(var%att_values(k)), ctx)
      end do
    end if

    ! Global attributes
    call put_text_att(ncid, nf90_global, 'Conventions', 'CF-1.8', ctx)
    if (present(global_names)) then
      do k = 1, size(global_names)
        call put_text_att(ncid, nf90_global, trim(global_names(k)), trim(global_values(k)), ctx)
      end do
    end if

    call ncout_check(nf90_enddef(ncid), ctx // ' enddef')

    ! Coordinate values
    if (grid%kind == NCOUT_GRID_LATLON) then
      call ncout_check(nf90_put_var(ncid, id_lon, grid%lon), ctx // ' write lon')
      call ncout_check(nf90_put_var(ncid, id_lat, grid%lat), ctx // ' write lat')
      call ncout_check(nf90_put_var(ncid, id_lon_bnds, grid%lon_bnds), ctx // ' write lon_bnds')
      call ncout_check(nf90_put_var(ncid, id_lat_bnds, grid%lat_bnds), ctx // ' write lat_bnds')
    else
      call ncout_check(nf90_put_var(ncid, id_lon, grid%lon2d), ctx // ' write lon')
      call ncout_check(nf90_put_var(ncid, id_lat, grid%lat2d), ctx // ' write lat')
      call ncout_check(nf90_put_var(ncid, id_panel, [1, 2]), ctx // ' write panel')
      if (has_vertices) then
        call ncout_check(nf90_put_var(ncid, id_lon_v, grid%lon_vertices), ctx // ' write lon_vertices')
        call ncout_check(nf90_put_var(ncid, id_lat_v, grid%lat_vertices), ctx // ' write lat_vertices')
      end if
      if (has_weight) call ncout_check(nf90_put_var(ncid, id_weight, grid%overlap_weight), ctx // ' write yy_weight')
    end if
    if (has_area) then
      if (grid%kind == NCOUT_GRID_LATLON) then
        call ncout_check(nf90_put_var(ncid, id_area, grid%cell_area(:, :, 1)), ctx // ' write cell_area')
      else
        call ncout_check(nf90_put_var(ncid, id_area, grid%cell_area), ctx // ' write cell_area')
      end if
    end if
    if (has_height) call ncout_check(nf90_put_var(ncid, id_height, var%height), ctx // ' write height')
    if (has_axis) then
      call ncout_check(nf90_put_var(ncid, id_z, axis%values), ctx // ' write ' // trim(axis%name))
      if (id_z_bnds > 0) call ncout_check(nf90_put_var(ncid, id_z_bnds, axis%bounds), ctx // ' write level bounds')
      if (id_ap > 0) call ncout_check(nf90_put_var(ncid, id_ap, axis%ap), ctx // ' write ap')
      if (id_b > 0) call ncout_check(nf90_put_var(ncid, id_b, axis%b), ctx // ' write b')
      if (id_label > 0) call ncout_check(nf90_put_var(ncid, id_label, axis%labels), ctx // ' write labels')
    end if

  contains

    !> Append a dimension to the data variable's dimension and chunk lists.
    subroutine add_dim(dimid, chunk)
      implicit none

      integer, intent(in) :: dimid !< Dimension id
      integer, intent(in) :: chunk !< Chunk length along this dimension

      ndims = ndims + 1
      dims(ndims) = dimid
      chunks(ndims) = chunk
    end subroutine add_dim

    !> Check the arguments before anything is created.
    subroutine validate_inputs()
      implicit none

      if (len_trim(var%name) == 0) call ncout_abort(ctx // ': empty variable name')
      if (.not. ncout_is_valid_operation(var%operation)) then
        call ncout_abort(ctx // ': unknown time operation "' // trim(var%operation) // '"')
      end if
      select case (grid%kind)
      case (NCOUT_GRID_LATLON)
        if (.not. (allocated(grid%lon) .and. allocated(grid%lat) .and. &
                   allocated(grid%lon_bnds) .and. allocated(grid%lat_bnds))) then
          call ncout_abort(ctx // ': incomplete lat-lon grid (use ncout_make_grid_latlon)')
        end if
      case (NCOUT_GRID_YINYANG)
        if (.not. (allocated(grid%lon2d) .and. allocated(grid%lat2d))) then
          call ncout_abort(ctx // ': incomplete Yin-Yang grid (use ncout_make_grid_yinyang)')
        end if
      case default
        call ncout_abort(ctx // ': grid not defined')
      end select
      if (options%deflate_level < 0 .or. options%deflate_level > 9) then
        call ncout_abort(ctx // ': deflate_level must be between 0 and 9')
      end if
      if (options%quantize_nsd < 0) call ncout_abort(ctx // ': quantize_nsd must not be negative')
      if (allocated(var%att_names) .neqv. allocated(var%att_values)) then
        call ncout_abort(ctx // ': var%att_names and var%att_values must be given together')
      end if
      if (allocated(var%att_names)) then
        if (size(var%att_names) /= size(var%att_values)) then
          call ncout_abort(ctx // ': var%att_names and var%att_values differ in length')
        end if
      end if
      if (var%height >= 0.0_real64 .and. present(axis)) then
        call ncout_abort(ctx // ': a field with a height (single near-surface level) cannot have a level axis')
      end if
      if (present(global_names) .neqv. present(global_values)) then
        call ncout_abort(ctx // ': global_names and global_values must be given together')
      end if
      if (present(global_names)) then
        if (size(global_names) /= size(global_values)) then
          call ncout_abort(ctx // ': global_names and global_values differ in length')
        end if
      end if
      if (present(axis)) then
        if (len_trim(axis%name) == 0) call ncout_abort(ctx // ': axis has no name')
        if (.not. allocated(axis%values)) call ncout_abort(ctx // ': axis has no values')
        if (size(axis%values) < 1) call ncout_abort(ctx // ': axis is empty')
        if (allocated(axis%bounds)) then
          if (size(axis%bounds, 1) /= 2 .or. size(axis%bounds, 2) /= size(axis%values)) then
            call ncout_abort(ctx // ': axis bounds must have shape (2, n)')
          end if
        end if
        if (allocated(axis%ap)) then
          if (size(axis%ap) /= size(axis%values)) call ncout_abort(ctx // ': axis ap has the wrong length')
        end if
        if (allocated(axis%b)) then
          if (size(axis%b) /= size(axis%values)) call ncout_abort(ctx // ': axis b has the wrong length')
        end if
        if (allocated(axis%labels)) then
          if (size(axis%labels) /= size(axis%values)) call ncout_abort(ctx // ': axis labels have the wrong length')
        end if
      end if
    end subroutine validate_inputs

  end subroutine ncout_file_create

  !> Define a coordinate variable (double) with its usual attributes; empty strings are skipped.
  subroutine def_coord(ncid, name, dimids, long_name, units, standard_name, axis, bounds, varid, ctx)
    implicit none

    integer,               intent(in)  :: ncid          !< File id
    character(len=*),      intent(in)  :: name          !< Variable name
    integer, dimension(:), intent(in)  :: dimids        !< Dimension ids
    character(len=*),      intent(in)  :: long_name     !< long_name attribute
    character(len=*),      intent(in)  :: units         !< units attribute
    character(len=*),      intent(in)  :: standard_name !< standard_name attribute
    character(len=*),      intent(in)  :: axis          !< axis attribute (X, Y, Z)
    character(len=*),      intent(in)  :: bounds        !< Name of the bounds variable
    integer,               intent(out) :: varid         !< New variable id
    character(len=*),      intent(in)  :: ctx           !< Context for error messages

    call ncout_check(nf90_def_var(ncid, name, nf90_double, dimids, varid), ctx // ' define ' // name)
    if (len(standard_name) > 0) call put_text_att(ncid, varid, 'standard_name', standard_name, ctx)
    if (len(long_name) > 0) call put_text_att(ncid, varid, 'long_name', long_name, ctx)
    if (len(units) > 0) call put_text_att(ncid, varid, 'units', units, ctx)
    if (len(axis) > 0) call put_text_att(ncid, varid, 'axis', axis, ctx)
    if (len(bounds) > 0) call put_text_att(ncid, varid, 'bounds', bounds, ctx)
  end subroutine def_coord

  !> Write one text attribute.
  subroutine put_text_att(ncid, varid, name, value, ctx)
    implicit none

    integer,          intent(in) :: ncid  !< File id
    integer,          intent(in) :: varid !< Variable id or nf90_global
    character(len=*), intent(in) :: name  !< Attribute name
    character(len=*), intent(in) :: value !< Attribute value
    character(len=*), intent(in) :: ctx   !< Context for error messages

    call ncout_check(nf90_put_att(ncid, varid, name, value), ctx // ' attribute ' // name)
  end subroutine put_text_att

  !> Write the time coordinate (and bounds) of a new record; returns the record number.
  subroutine write_time(file, time, time_bounds, ctx)
    implicit none

    type(ncout_file_t),                   intent(inout) :: file        !< Open file
    real(real64),                         intent(in)    :: time        !< Time of the record (file time units)
    real(real64), dimension(2), optional, intent(in)    :: time_bounds !< Start and end of the averaging interval
    character(len=*),                     intent(in)    :: ctx         !< Context for error messages

    if (file%ncid < 0) call ncout_abort(ctx // ': file is not open')
    if (file%time_bnds_varid > 0 .and. .not. present(time_bounds)) then
      call ncout_abort(ctx // ': this file has time bounds; pass time_bounds')
    end if
    if (file%nrec > 0 .and. time <= file%last_time) then
      call ncout_abort(ctx // ': records must be written in increasing time')
    end if
    if (file%nrec > 0 .and. .not. all(file%level_written)) file%nincomplete = file%nincomplete + 1
    file%nrec = file%nrec + 1
    file%last_time = time
    file%last_bounds(:) = 0.0_real64
    if (present(time_bounds)) file%last_bounds(:) = time_bounds
    file%level_written(:) = .false.
    call ncout_check(nf90_put_var(file%ncid, file%time_varid, [time], start=[file%nrec], count=[1]), ctx // ' time')
    if (file%time_bnds_varid > 0) then
      call ncout_check(nf90_put_var(file%ncid, file%time_bnds_varid, time_bounds, start=[1, file%nrec], &
                                    count=[2, 1]), ctx // ' time_bnds')
    end if
  end subroutine write_time

  !> Append one record of a field without levels. Lat-lon data are (nlon, nlat); Yin-Yang
  !! data are (nip, njp) in GEM 'U'-grid layout.
  subroutine write_record_2d_r4(file, time, data, time_bounds)
    implicit none

    type(ncout_file_t),                   intent(inout) :: file        !< Open file
    real(real64),                         intent(in)    :: time        !< Time of the record (file time units)
    real(real32), dimension(:,:),         intent(in)    :: data        !< Field values
    real(real64), dimension(2), optional, intent(in)    :: time_bounds !< Start and end of the averaging interval

    character(len=:), allocatable :: ctx

    if (file%ncid < 0) call ncout_abort('ncout_write_record: the file is not open')
    ctx = 'ncout_write_record(' // file%path // ')'
    if (file%nz /= 0) call ncout_abort(ctx // ': the file has a vertical axis; pass a 3-D field')
    call check_plane(file, size(data, 1), size(data, 2), ctx)
    call write_time(file, time, time_bounds, ctx)
    if (file%grid_kind == NCOUT_GRID_YINYANG) then
      call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, 1, file%nrec], &
                                    count=[file%nx, file%ny, 2, 1]), ctx // ' data')
    else
      call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, file%nrec], &
                                    count=[file%nx, file%ny, 1]), ctx // ' data')
    end if
    file%level_written(:) = .true.
  end subroutine write_record_2d_r4

  !> Append one record of a field with levels (last dimension).
  subroutine write_record_3d_r4(file, time, data, time_bounds)
    implicit none

    type(ncout_file_t),                   intent(inout) :: file        !< Open file
    real(real64),                         intent(in)    :: time        !< Time of the record (file time units)
    real(real32), dimension(:,:,:),       intent(in)    :: data        !< Field values, (.., .., nz)
    real(real64), dimension(2), optional, intent(in)    :: time_bounds !< Start and end of the averaging interval

    character(len=:), allocatable :: ctx

    if (file%ncid < 0) call ncout_abort('ncout_write_record: the file is not open')
    ctx = 'ncout_write_record(' // file%path // ')'
    if (file%nz == 0) call ncout_abort(ctx // ': the file has no vertical axis; pass a 2-D field')
    if (size(data, 3) /= file%nz) call ncout_abort(ctx // ': wrong number of levels')
    call check_plane(file, size(data, 1), size(data, 2), ctx)
    call write_time(file, time, time_bounds, ctx)
    if (file%grid_kind == NCOUT_GRID_YINYANG) then
      call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, 1, 1, file%nrec], &
                                    count=[file%nx, file%ny, 2, file%nz, 1]), ctx // ' data')
    else
      call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, 1, file%nrec], &
                                    count=[file%nx, file%ny, file%nz, 1]), ctx // ' data')
    end if
    file%level_written(:) = .true.
  end subroutine write_record_3d_r4

  !> Write one horizontal plane (one level) of a record. The record is chosen by time:
  !! the same time as the last record adds to it; a later time starts a new record
  !! (earlier times are an error). Levels may arrive in any order, each at most once per
  !! record. Lat-lon data are (nlon, nlat); Yin-Yang data are (nip, njp) in GEM 'U'-grid
  !! layout. For a file without a level axis, level must be 1.
  subroutine ncout_write_plane(file, time, level, data, time_bounds, new_record)
    implicit none

    type(ncout_file_t),                   intent(inout) :: file        !< Open file
    real(real64),                         intent(in)    :: time        !< Time of the record (file time units)
    integer,                              intent(in)    :: level       !< Level index, 1..nz (1 without levels)
    real(real32), dimension(:,:),         intent(in)    :: data        !< One horizontal plane
    real(real64), dimension(2), optional, intent(in)    :: time_bounds !< Start and end of the averaging interval
    logical,                    optional, intent(out)   :: new_record  !< True if this plane started a record

    character(len=:), allocatable :: ctx
    character(len=64) :: buffer
    logical :: starts_record

    if (file%ncid < 0) call ncout_abort('ncout_write_plane: the file is not open')
    ctx = 'ncout_write_plane(' // file%path // ')'
    if (level < 1 .or. level > max(file%nz, 1)) then
      write(buffer, '(a, i0, a, i0)') 'level ', level, ' outside 1..', max(file%nz, 1)
      call ncout_abort(ctx // ': ' // trim(buffer))
    end if
    call check_plane(file, size(data, 1), size(data, 2), ctx)
    starts_record = file%nrec == 0
    if (.not. starts_record) starts_record = time > file%last_time
    if (starts_record) then
      call write_time(file, time, time_bounds, ctx)
    else
      if (time < file%last_time) call ncout_abort(ctx // ': plane is earlier than the last record')
      if (file%time_bnds_varid > 0) then
        if (.not. present(time_bounds)) call ncout_abort(ctx // ': this file has time bounds; pass time_bounds')
        if (any(time_bounds /= file%last_bounds)) then
          call ncout_abort(ctx // ': time bounds differ from those of the record')
        end if
      end if
      if (file%level_written(level)) then
        write(buffer, '(a, i0)') 'level written twice in one record: ', level
        call ncout_abort(ctx // ': ' // trim(buffer))
      end if
    end if
    if (file%grid_kind == NCOUT_GRID_YINYANG) then
      if (file%nz > 0) then
        call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, 1, level, file%nrec], &
                                      count=[file%nx, file%ny, 2, 1, 1]), ctx // ' data')
      else
        call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, 1, file%nrec], &
                                      count=[file%nx, file%ny, 2, 1]), ctx // ' data')
      end if
    else
      if (file%nz > 0) then
        call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, level, file%nrec], &
                                      count=[file%nx, file%ny, 1, 1]), ctx // ' data')
      else
        call ncout_check(nf90_put_var(file%ncid, file%varid, data, start=[1, 1, file%nrec], &
                                      count=[file%nx, file%ny, 1]), ctx // ' data')
      end if
    end if
    file%level_written(level) = .true.
    if (present(new_record)) new_record = starts_record
  end subroutine ncout_write_plane

  !> True if every level of the last record has been written (true for a file without records).
  logical function ncout_record_is_complete(file)
    implicit none

    type(ncout_file_t), intent(in) :: file !< File

    ncout_record_is_complete = .true.
    if (file%nrec > 0 .and. allocated(file%level_written)) ncout_record_is_complete = all(file%level_written)
  end function ncout_record_is_complete

  !> Abort unless a horizontal plane has the file's shape.
  subroutine check_plane(file, n1, n2, ctx)
    implicit none

    type(ncout_file_t), intent(in) :: file !< Open file
    integer,            intent(in) :: n1   !< First dimension of the data
    integer,            intent(in) :: n2   !< Second dimension of the data
    character(len=*),   intent(in) :: ctx  !< Context for error messages

    character(len=128) :: buffer

    if (n1 /= file%nx .or. n2 /= file%ny * file%npanel) then
      write(buffer, '(a, i0, a, i0, a, i0, a, i0, a)') 'data plane is (', n1, ', ', n2, '), expected (', &
                                                       file%nx, ', ', file%ny * file%npanel, ')'
      call ncout_abort(ctx // ': ' // trim(buffer))
    end if
  end subroutine check_plane

  !> Flush buffered data to disk (e.g. after each output step, so a crash loses little).
  subroutine ncout_file_sync(file)
    implicit none

    type(ncout_file_t), intent(in) :: file !< Open file

    if (file%ncid < 0) return
    call ncout_check(nf90_sync(file%ncid), 'ncout_file_sync(' // file%path // ')')
  end subroutine ncout_file_sync

  !> Close a file (no-op if already closed). Afterwards file%nincomplete counts the
  !! records that were left with levels missing.
  subroutine ncout_file_close(file)
    implicit none

    type(ncout_file_t), intent(inout) :: file !< File to close

    if (file%ncid < 0) return
    if (.not. ncout_record_is_complete(file)) file%nincomplete = file%nincomplete + 1
    call ncout_check(nf90_close(file%ncid), 'ncout_file_close(' // file%path // ')')
    file%ncid = -1
  end subroutine ncout_file_close

end module canam_ncout_writer_mod
