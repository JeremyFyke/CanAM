!> \file canam_ncout_model_mod.F90
!> \brief Native Yin-Yang netCDF output written by the running model (CanAM, inline output).
!!
!! This module is the model-independent half of the inline netCDF output; the GEM half is
!! gemdyn's out_ncout module, which captures the planes that GEM's regular output passes to
!! out_fstecr, collects them on the output ranks of the Yin panel and calls this module. See
!! docs/source/development_plans/inline_netcdf_output.md (Phase 3).
!!
!! - Options come from the namelist group &canam_ncout in the model's namelist file (with
!!   GEM, model_settings.nml, to which CanAM's canam_settings template is appended).
!! - Every output field (variable, level type, frequency, time operation) is registered on
!!   every rank with ncout_model_field, in the same order everywhere, so that the field
!!   table and the metadata of every plane are the same on all ranks and need not be sent.
!! - Each field is written by one "owner" among the writers (the output ranks of the Yin
!!   panel), chosen from a hash of the field's key. ncout_model_write sends each collected
!!   plane from the writer that holds it to the owner of its file.
!! - Files are monthly: a record belongs to the month given by ncout_file_month. A file is
!!   created with the last day of its month in its name, closed when a record of a later
!!   month arrives or at the end of the run, and renamed if its data end earlier.
module canam_ncout_model_mod

  use, intrinsic :: iso_fortran_env, only: real32, real64, int64, output_unit, error_unit
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  use mpi
  use canam_ncout_util_mod, only: ncout_abort, ncout_set_abort_handler, ncout_file_name, ncout_file_month, &
                                  ncout_noleap_date, ncout_month_end, ncout_is_valid_operation, NCOUT_OP_INST, &
                                  ncout_expand_env
  use canam_ncout_writer_mod, only: ncout_grid_t, ncout_axis_t, ncout_var_meta_t, ncout_options_t, ncout_file_t, &
                                    ncout_make_grid_yinyang, ncout_grid_set_vertices, ncout_grid_set_cell_area, &
                                    ncout_grid_set_overlap_weight, ncout_file_create, ncout_write_plane, &
                                    ncout_record_is_complete, ncout_file_close, NCOUT_SHORT_LEN, NCOUT_LONG_LEN

  implicit none

  private

  !> Level types of an output field
  integer, parameter, public :: NCOUT_LEV_2D = 1        !< 2-D field, no level
  integer, parameter, public :: NCOUT_LEV_THERMO = 2    !< Model thermodynamic levels (hybrid values)
  integer, parameter, public :: NCOUT_LEV_MOMENTUM = 3  !< Model momentum levels (hybrid values)
  integer, parameter, public :: NCOUT_LEV_PRESSURE = 4  !< Pressure levels (values in hPa, as in GEM)
  integer, parameter, public :: NCOUT_LEV_DIAG = 5      !< Near-surface diagnostic level (value: height in m)
  integer, parameter, public :: NCOUT_LEV_SURFACE = 6   !< Lowest model level, at the surface (one plane)
  integer, parameter, public :: NCOUT_LEV_CATEGORY = 7  !< Physics multi-plane field (soil layers, PFTs, tiles)

  !> Output formats (ncout_format)
  integer, parameter, public :: NCOUT_FORMAT_FST = 0  !< FST only (netCDF off)
  integer, parameter, public :: NCOUT_FORMAT_NC = 1   !< netCDF only (regular output; restarts stay FST)
  integer, parameter, public :: NCOUT_FORMAT_BOTH = 2 !< FST and netCDF

  !> Metadata of one plane of the output stack (the same on every rank)
  type, public :: ncout_plane_t
    integer :: field = 0       !< Field index from ncout_model_field
    integer :: level = 1       !< Level index in the field's axis (1 without levels)
    integer :: step = 0        !< Time step of the values
    integer :: start_step = -1 !< First step of the interval (fields with a time operation other than inst)
  end type ncout_plane_t

  public :: ncout_model_read_options
  public :: ncout_model_format
  public :: ncout_model_init
  public :: ncout_model_field
  public :: ncout_model_nfields
  public :: ncout_model_field_name
  public :: ncout_model_set_grid
  public :: ncout_model_has_grid
  public :: ncout_model_write
  public :: ncout_model_finalize

  ! Soil layers and plant functional types of CLASSIC, as the FST-to-netCDF converter
  ! (gem/utils/regrid_canamg_mod.F90) describes multi-plane physics fields
  integer, parameter :: SOIL_NLEV = 20
  real(real64), dimension(SOIL_NLEV), parameter :: SOIL_BOTTOM = &
    [0.1_real64, 0.2_real64, 0.3_real64, 0.4_real64, 0.5_real64, 0.6_real64, 0.7_real64, 0.8_real64, &
     0.9_real64, 1.0_real64, 1.2_real64, 1.6_real64, 2.2_real64, 3.0_real64, 4.0_real64, 7.0_real64, &
     12.0_real64, 22.0_real64, 42.0_real64, 62.0_real64]
  integer, parameter :: NUM_PFT = 9
  character(len=30), dimension(NUM_PFT), parameter :: PFT_NAMES = &
    ['Needleleaf evergreen trees    ', 'Needleleaf deciduous trees    ', &
     'Broadleaf evergreen trees     ', 'Broadleaf deciduous cold trees', &
     'Broadleaf deciduous dry trees ', 'C3 crops                      ', &
     'C4 crops                      ', 'C3 grasses                    ', &
     'C4 grasses                    ']
  ! Physics fields on thermodynamic levels that are fluxes at layer interfaces ("alevhalf"
  ! axis in the converter)
  character(len=4), dimension(4), parameter :: ALEVHALF_VARS = ['DMC ', 'DMCD', 'DMCU', 'SMC ']
  ! Variables that GEM writes on both momentum and thermodynamic levels in one output set
  ! (out_thm.F90): their momentum-level version gets the file-name token "mom"
  character(len=4), dimension(2), parameter :: BOTH_LEVEL_VARS = ['GZ  ', 'PX  ']

  !> One output field and, on its owner, its open file
  type :: field_t
    character(len=NCOUT_SHORT_LEN) :: name = ''      !< Variable name (GEM output name)
    integer :: level_class = NCOUT_LEV_2D           !< One of NCOUT_LEV_*
    character(len=16) :: operation = NCOUT_OP_INST  !< Time operation
    character(len=16) :: freq = ''                  !< Frequency token, e.g. '6h'
    character(len=16) :: token = ''                 !< Level token in the file name ('', 'mom', 'sfc')
    character(len=NCOUT_LONG_LEN) :: key = ''       !< Unique key of the field
    character(len=NCOUT_LONG_LEN) :: stem = ''      !< Variable part of the file name (for clash checks)
    integer :: owner = 0                            !< Writer that owns the file
    integer :: nlev = 1                             !< Levels (1 without an axis)
    logical :: has_axis = .false.                   !< True if the file has a level axis
    type(ncout_axis_t) :: axis                      !< Level axis
    type(ncout_var_meta_t) :: meta                  !< Variable attributes
    ! Owner only
    type(ncout_file_t) :: file                      !< Open file
    logical :: is_open = .false.                    !< True while a file is open
    integer, dimension(2) :: ym = 0                 !< [year, month] of the open file
    integer, dimension(3) :: first_ymd = 0          !< First day of data in the open file
    integer, dimension(3) :: last_ymd = 0           !< Last day of data in the open file
    character(len=:), allocatable :: path           !< Path the file was created with
    integer :: nduplicate = 0                       !< Planes skipped as already written
  end type field_t

  ! Options (namelist &canam_ncout)
  character(len=8)    :: ncout_format = 'FST'      ! 'FST' (default), 'NC' or 'BOTH'
  character(len=64)   :: ncout_expname = ''        ! Run identifier in file names (default: from the model)
  character(len=1024) :: ncout_dir = ''            ! Absolute output directory ($VAR, ${VAR} expanded; default: from the model)
  integer             :: ncout_deflate_level = 1   ! 0 (off) to 9
  integer             :: ncout_quantize_nsd = 0    ! Significant digits kept by quantization; 0 = off
  namelist /canam_ncout/ ncout_format, ncout_expname, ncout_dir, ncout_deflate_level, ncout_quantize_nsd

  integer, save :: format_code = NCOUT_FORMAT_FST
  logical, save :: options_read = .false.
  logical, save :: initialised = .false.

  ! Run description
  character(len=64), save :: expname = ''
  character(len=1024), save :: outdir = ''
  integer, dimension(3), save :: ref_ymd = [1, 1, 1]
  real(real64), save :: ref_seconds = 0.0_real64
  real(real64), save :: dt_seconds = 0.0_real64
  integer, save :: lun = output_unit

  ! Writers (output ranks of the Yin panel)
  logical, save :: is_writer = .false.
  integer, save :: writer_comm = MPI_COMM_NULL
  integer, save :: nwriter = 0
  integer, save :: my_writer = -1

  ! Fields and grid
  type(field_t), dimension(:), allocatable, save :: fields
  integer, save :: nfields = 0
  type(ncout_grid_t), save :: grid
  logical, save :: grid_set = .false.
  type(ncout_options_t), save :: file_options

  interface
    function c_mkdir(path, mode) bind(c, name='mkdir') result(status)
      import :: c_int, c_char
      character(kind=c_char), dimension(*), intent(in) :: path
      integer(c_int), value, intent(in) :: mode
      integer(c_int) :: status
    end function c_mkdir
    function c_rename(old, new) bind(c, name='rename') result(status)
      import :: c_int, c_char
      character(kind=c_char), dimension(*), intent(in) :: old
      character(kind=c_char), dimension(*), intent(in) :: new
      integer(c_int) :: status
    end function c_rename
  end interface

contains

  !> Read &canam_ncout from the model's namelist file, if present (read once; later calls
  !! return the same code). Without the file or the group, the output stays FST only.
  function ncout_model_read_options(nml_file, lun_out) result(code)
    implicit none

    character(len=*), intent(in) :: nml_file !< Namelist file (GEM: model_settings.nml)
    integer,          intent(in) :: lun_out  !< Unit for messages (<= 0: no messages)
    integer                      :: code     !< NCOUT_FORMAT_FST, _NC or _BOTH

    logical :: exists
    integer :: iun, ios
    character(len=256) :: iomsg

    if (.not. options_read) then
      options_read = .true.
      inquire(file=trim(nml_file), exist=exists)
      if (exists) then
        open(newunit=iun, file=trim(nml_file), form='formatted', action='read', status='old', iostat=ios)
        if (ios /= 0) call ncout_abort('ncout_model_read_options: cannot open ' // trim(nml_file))
        read(iun, nml=canam_ncout, iostat=ios, iomsg=iomsg)
        if (ios > 0) then
          call ncout_abort('ncout_model_read_options: error in namelist &canam_ncout of ' // trim(nml_file) // &
                           ': ' // trim(iomsg))
        end if
        close(iun)
      end if
      select case (upper(ncout_format))
      case ('FST')
        format_code = NCOUT_FORMAT_FST
      case ('NC', 'NETCDF')
        format_code = NCOUT_FORMAT_NC
      case ('BOTH')
        format_code = NCOUT_FORMAT_BOTH
      case default
        call ncout_abort('ncout_model_read_options: ncout_format must be FST, NC or BOTH, not "' // &
                         trim(ncout_format) // '"')
      end select
      if (ncout_deflate_level < 0 .or. ncout_deflate_level > 9) then
        call ncout_abort('ncout_model_read_options: ncout_deflate_level must be between 0 and 9')
      end if
      if (ncout_quantize_nsd < 0) call ncout_abort('ncout_model_read_options: ncout_quantize_nsd must be >= 0')
      if (lun_out > 0) then
        write(lun_out, '(a)') ' canam_ncout: ncout_format = ' // trim(upper(ncout_format))
      end if
    end if
    code = format_code
  end function ncout_model_read_options

  !> Output format code (NCOUT_FORMAT_*), after ncout_model_read_options.
  integer function ncout_model_format()
    implicit none

    ncout_model_format = format_code
  end function ncout_model_format

  !> Set up the netCDF output (every rank, once, after ncout_model_read_options).
  subroutine ncout_model_init(default_expname, default_dir, start_ymd, start_seconds, dt, writer, comm, lun_out)
    implicit none

    character(len=*),      intent(in) :: default_expname !< Run identifier if ncout_expname is not set
    character(len=*),      intent(in) :: default_dir     !< Output directory if ncout_dir is not set
    integer, dimension(3), intent(in) :: start_ymd       !< Date of time step 0, [year, month, day]
    real(real64),          intent(in) :: start_seconds   !< Time of day of step 0 (s)
    real(real64),          intent(in) :: dt              !< Model time step (s)
    logical,               intent(in) :: writer          !< True on the ranks that write files
    integer,               intent(in) :: comm            !< Communicator of the writers (used on writers)
    integer,               intent(in) :: lun_out         !< Unit for messages (<= 0: no messages)

    integer :: ierr, i
    character(len=32) :: buffer

    if (initialised) return
    if (.not. options_read) call ncout_abort('ncout_model_init: call ncout_model_read_options first')
    if (format_code == NCOUT_FORMAT_FST) return
    initialised = .true.
    call ncout_set_abort_handler(abort_all)

    expname = ncout_expname
    if (len_trim(expname) == 0) expname = default_expname
    expname = adjustl(expname)
    do i = 1, len_trim(expname)
      if (expname(i:i) == ' ' .or. expname(i:i) == '/') expname(i:i) = '-'
    end do
    if (len_trim(expname) == 0) expname = 'canam'
    outdir = ncout_expand_env(trim(ncout_dir))
    if (len_trim(outdir) == 0) outdir = default_dir
    if (len_trim(ncout_dir) > 0 .and. outdir(1:1) /= '/') then
      call ncout_abort('ncout_model_init: ncout_dir must be an absolute path, not "' // trim(outdir) // '"')
    end if
    ref_ymd = start_ymd
    ref_seconds = start_seconds
    dt_seconds = dt
    lun = lun_out
    if (dt <= 0.0_real64) call ncout_abort('ncout_model_init: the time step must be positive')
    ! The date must be valid in the noleap calendar
    ref_ymd = ncout_noleap_date(start_ymd, start_seconds, 0.0_real64)

    is_writer = writer
    if (is_writer) then
      writer_comm = comm
      call mpi_comm_size(writer_comm, nwriter, ierr)
      call mpi_comm_rank(writer_comm, my_writer, ierr)
      if (my_writer == 0) call make_directory(trim(outdir))
      call mpi_barrier(writer_comm, ierr)
    end if

    write(buffer, '(i4.4, "-", i2.2, "-", i2.2, " ", i2.2, ":", i2.2, ":", i2.2)') ref_ymd, &
      int(start_seconds) / 3600, mod(int(start_seconds), 3600) / 60, mod(int(start_seconds), 60)
    file_options%time_units = 'days since ' // trim(buffer)
    file_options%calendar = 'noleap'
    file_options%time_bounds = .true.
    file_options%deflate_level = ncout_deflate_level
    file_options%shuffle = .true.
    file_options%quantize_nsd = ncout_quantize_nsd

    ! Messages: lun_out is the model's log unit (set on its master rank only); warnings
    ! from the writers go to standard output
    if (lun > 0) then
      write(lun, '(a)') ' canam_ncout: netCDF output in ' // trim(outdir) // ', run identifier ' // trim(expname)
      write(lun, '(a)') ' canam_ncout: time axis in ' // trim(file_options%time_units) // ', noleap calendar'
      if (is_writer) write(lun, '(a, i0, a)') ' canam_ncout: ', nwriter, ' writer(s) on the Yin panel'
      if (format_code == NCOUT_FORMAT_NC) write(lun, '(a)') ' canam_ncout: regular FST output is off (restarts stay FST)'
    end if
  end subroutine ncout_model_init

  !> Register an output field, or find it if it is already registered (every rank, same
  !! order). Returns its index, for the field member of ncout_plane_t.
  function ncout_model_field(name, level_class, operation, freq, levels, ap, b, pref, long_name, units, &
                             standard_name) result(id)
    implicit none

    character(len=*),                     intent(in) :: name          !< Variable name
    integer,                              intent(in) :: level_class   !< One of NCOUT_LEV_*
    character(len=*),                     intent(in) :: operation     !< Time operation (inst, mean, sum, ...)
    character(len=*),                     intent(in) :: freq          !< Frequency token
    real(real64), dimension(:), optional, intent(in) :: levels        !< Level values (see NCOUT_LEV_*)
    real(real64), dimension(:), optional, intent(in) :: ap            !< Model levels: ap(k), ln(Pa)
    real(real64), dimension(:), optional, intent(in) :: b             !< Model levels: b(k)
    real(real64),               optional, intent(in) :: pref          !< Model levels: reference pressure (Pa)
    character(len=*),           optional, intent(in) :: long_name     !< long_name ('' or absent: the name)
    character(len=*),           optional, intent(in) :: units         !< units ('' or absent: none)
    character(len=*),           optional, intent(in) :: standard_name !< CF standard name
    integer                                          :: id            !< Field index

    type(field_t) :: f
    character(len=32) :: buffer
    integer :: k, n

    if (.not. initialised) call ncout_abort('ncout_model_field: netCDF output not initialised')
    if (.not. ncout_is_valid_operation(operation)) then
      call ncout_abort('ncout_model_field: unknown time operation "' // trim(operation) // '" for ' // trim(name))
    end if

    f%name = name
    f%level_class = level_class
    f%operation = operation
    f%freq = freq
    f%token = ''
    if (level_class == NCOUT_LEV_SURFACE) f%token = 'sfc'
    if (level_class == NCOUT_LEV_MOMENTUM .and. any(BOTH_LEVEL_VARS == name)) f%token = 'mom'
    write(buffer, '(i0)') level_class
    f%key = trim(name) // '|' // trim(buffer) // '|' // trim(operation) // '|' // trim(freq)
    f%stem = trim(name) // '|' // trim(level_stem(level_class)) // '|' // trim(f%token) // '|' // &
             trim(operation) // '|' // trim(freq)

    ! Already registered?
    do id = 1, nfields
      if (fields(id)%key == f%key) then
        call check_same_levels(fields(id), levels)
        return
      end if
      if (fields(id)%stem == f%stem) then
        call ncout_abort('ncout_model_field: ' // trim(name) // ' is written on two kinds of level ' // &
                         'that would share one netCDF file; add it to BOTH_LEVEL_VARS')
      end if
    end do

    ! Levels and axis
    n = 1
    if (present(levels)) n = size(levels)
    select case (level_class)
    case (NCOUT_LEV_2D, NCOUT_LEV_SURFACE)
      if (n /= 1) call ncout_abort('ncout_model_field: ' // trim(name) // ' must have one level')
      f%has_axis = .false.
    case (NCOUT_LEV_DIAG)
      if (.not. present(levels) .or. n /= 1) then
        call ncout_abort('ncout_model_field: ' // trim(name) // ' on the diagnostic level needs its height')
      end if
      f%has_axis = .false.
      f%meta%height = levels(1)
    case (NCOUT_LEV_THERMO, NCOUT_LEV_MOMENTUM)
      if (.not. present(levels)) call ncout_abort('ncout_model_field: model levels of ' // trim(name) // ' missing')
      f%has_axis = .true.
      f%axis%name = 'alevel'
      if (level_class == NCOUT_LEV_THERMO .and. any(ALEVHALF_VARS == name)) f%axis%name = 'alevhalf'
      if (level_class == NCOUT_LEV_THERMO) then
        f%axis%long_name = 'hybrid sigma log-pressure coordinate (thermodynamic levels)'
      else
        f%axis%long_name = 'hybrid sigma log-pressure coordinate (momentum levels)'
      end if
      f%axis%units = '1'
      f%axis%positive = 'down'
      allocate(f%axis%values(n))
      f%axis%values(:) = levels
      if (present(ap) .and. present(b)) then
        if (size(ap) /= n .or. size(b) /= n) call ncout_abort('ncout_model_field: ap or b of ' // trim(name) // &
                                                              ' has the wrong length')
        allocate(f%axis%ap(n), f%axis%b(n))
        f%axis%ap(:) = ap
        f%axis%b(:) = b
        if (present(pref)) then
          write(buffer, '(f0.1)') pref
          f%axis%formula = 'ln(p) = ap + b*ln(ps/pref), with p and ps in Pa and pref = ' // trim(buffer) // ' Pa'
        else
          f%axis%formula = 'ln(p) = ap + b*ln(ps/pref), with p and ps in Pa'
        end if
      end if
    case (NCOUT_LEV_PRESSURE)
      if (.not. present(levels)) call ncout_abort('ncout_model_field: pressure levels of ' // trim(name) // ' missing')
      f%has_axis = .true.
      f%axis%name = 'plev'
      f%axis%long_name = 'pressure'
      f%axis%standard_name = 'air_pressure'
      f%axis%units = 'Pa'
      f%axis%positive = 'down'
      allocate(f%axis%values(n))
      f%axis%values(:) = levels * 100.0_real64
    case (NCOUT_LEV_CATEGORY)
      f%has_axis = .true.
      allocate(f%axis%values(n))
      if (n == SOIL_NLEV) then
        f%axis%name = 'sdepth'
        f%axis%long_name = 'depth of the bottom of the soil layer'
        f%axis%standard_name = 'depth'
        f%axis%units = 'm'
        f%axis%positive = 'down'
        f%axis%values(:) = SOIL_BOTTOM
        allocate(f%axis%bounds(2, n))
        f%axis%bounds(1, 1) = 0.0_real64
        f%axis%bounds(1, 2:n) = SOIL_BOTTOM(1:n-1)
        f%axis%bounds(2, :) = SOIL_BOTTOM
      else if (n == NUM_PFT) then
        f%axis%name = 'vegtype'
        f%axis%long_name = 'plant functional type'
        f%axis%units = '1'
        f%axis%is_vertical = .false.
        f%axis%values(:) = [(real(k, real64), k = 1, n)]
        allocate(f%axis%labels(n))
        f%axis%labels(:) = PFT_NAMES
      else
        f%axis%name = 'level'
        f%axis%long_name = 'index of the sub-plane of a physics field (tile, layer or category)'
        f%axis%units = '1'
        f%axis%is_vertical = .false.
        f%axis%values(:) = [(real(k, real64), k = 1, n)]
      end if
    case default
      call ncout_abort('ncout_model_field: unknown level type for ' // trim(name))
    end select
    f%nlev = n
    if (.not. f%has_axis) f%nlev = 1

    ! Variable attributes
    f%meta%name = name
    f%meta%long_name = name
    if (present(long_name)) then
      if (len_trim(long_name) > 0) f%meta%long_name = long_name
    end if
    if (present(units)) f%meta%units = units
    if (present(standard_name)) f%meta%standard_name = standard_name
    f%meta%operation = operation
    if (level_class == NCOUT_LEV_SURFACE) f%meta%long_name = trim(f%meta%long_name) // ' at the surface'

    f%owner = 0
    if (nwriter > 0) f%owner = owner_of(f%key, nwriter)

    if (.not. allocated(fields)) allocate(fields(64))
    if (nfields == size(fields)) call grow_fields()
    nfields = nfields + 1
    fields(nfields) = f
    id = nfields
  end function ncout_model_field

  !> Number of registered fields.
  integer function ncout_model_nfields()
    implicit none

    ncout_model_nfields = nfields
  end function ncout_model_nfields

  !> Name of a registered field.
  function ncout_model_field_name(id) result(name)
    implicit none

    integer, intent(in) :: id                !< Field index
    character(len=:), allocatable :: name    !< Variable name

    name = trim(fields(id)%name)
  end function ncout_model_field_name

  !> Set the horizontal grid from planes in GEM 'U'-grid layout (nip, njp), held by the
  !! writers. Each writer passes the planes it holds (nmine of nplane, with their indices
  !! in kmine); every writer receives all of them. The 12 quantities, in order: lon, lat,
  !! the 4 corner longitudes, the 4 corner latitudes, cell area (m2) and overlap weight.
  !! Each comes as two real32 planes, hi and lo, whose sum is the double precision value
  !! (the planes travel through the model's real32 collection).
  subroutine ncout_model_set_grid(nplane, kmine, data)
    implicit none

    integer,                          intent(in) :: nplane !< Number of grid planes (24)
    integer,      dimension(:),       intent(in) :: kmine  !< Indices of the planes held here
    real(real32), dimension(:,:,:),   intent(in) :: data   !< Planes held here (nip, njp, size(kmine))

    integer, parameter :: NQ = 12, NGRID = 2 * NQ
    real(real64), dimension(:,:,:), allocatable :: g
    real(real64), dimension(:,:,:), allocatable :: corners_lon, corners_lat
    real(real32), dimension(:,:), allocatable :: buf
    integer, dimension(:), allocatable :: holder
    integer :: nip, njp, k, m, ierr

    if (.not. is_writer) return
    if (nplane /= NGRID) call ncout_abort('ncout_model_set_grid: expected 24 grid planes')
    nip = size(data, 1)
    njp = size(data, 2)
    call gather_holders(nplane, kmine, holder, nip, njp)
    allocate(g(nip, njp, NQ), buf(nip, njp))
    g(:, :, :) = 0.0_real64
    do k = 1, NGRID
      if (holder(k) == my_writer) then
        m = findloc(kmine, k, dim=1)
        buf(:, :) = data(:, :, m)
      end if
      call mpi_bcast(buf, nip * njp, MPI_REAL, holder(k), writer_comm, ierr)
      g(:, :, (k + 1) / 2) = g(:, :, (k + 1) / 2) + real(buf, real64)
    end do
    grid = ncout_make_grid_yinyang(g(:, :, 1), g(:, :, 2))
    allocate(corners_lon(4, nip, njp), corners_lat(4, nip, njp))
    do k = 1, 4
      corners_lon(k, :, :) = g(:, :, 2 + k)
      corners_lat(k, :, :) = g(:, :, 6 + k)
    end do
    call ncout_grid_set_vertices(grid, corners_lon, corners_lat)
    call ncout_grid_set_cell_area(grid, g(:, :, 11))
    call ncout_grid_set_overlap_weight(grid, min(1.0_real64, max(0.0_real64, g(:, :, 12))))
    grid_set = .true.
  end subroutine ncout_model_set_grid

  !> True once the grid has been set (writers).
  logical function ncout_model_has_grid()
    implicit none

    ncout_model_has_grid = grid_set
  end function ncout_model_has_grid

  !> Write one stack of collected planes (writers only). meta describes all nstack planes of
  !! the stack (the same on every writer); each writer passes the planes it holds, in GEM
  !! 'U'-grid layout, with their stack indices in kmine. Planes are sent to the owners of
  !! their files and written there, in stack order.
  subroutine ncout_model_write(meta, kmine, data)
    implicit none

    type(ncout_plane_t), dimension(:),     intent(in) :: meta  !< All planes of the stack
    integer,             dimension(:),     intent(in) :: kmine !< Stack indices of the planes held here
    real(real32),        dimension(:,:,:), intent(in) :: data  !< Planes held here (nip, njp, size(kmine))

    integer, dimension(:), allocatable :: holder, slot, requests
    real(real32), dimension(:,:,:), allocatable :: recv
    integer :: nstack, nip, njp, k, m, nrecv, nreq, owner, ierr

    if (.not. is_writer) return
    if (.not. grid_set) call ncout_abort('ncout_model_write: the grid has not been set')
    nstack = size(meta)
    nip = grid%nx
    njp = 2 * grid%ny
    if (size(kmine) > 0) then
      if (size(data, 1) /= nip .or. size(data, 2) /= njp) then
        call ncout_abort('ncout_model_write: planes do not have the shape of the grid')
      end if
    end if
    call gather_holders(nstack, kmine, holder, nip, njp)

    ! Receive the planes this writer owns from the writers that hold them
    allocate(slot(nstack), requests(2 * nstack))
    slot(:) = 0
    nrecv = 0
    do k = 1, nstack
      owner = fields(meta(k)%field)%owner
      if (owner == my_writer .and. holder(k) /= my_writer) then
        nrecv = nrecv + 1
        slot(k) = nrecv
      end if
    end do
    allocate(recv(nip, njp, max(nrecv, 1)))
    nreq = 0
    do k = 1, nstack
      if (slot(k) > 0) then
        nreq = nreq + 1
        call mpi_irecv(recv(1, 1, slot(k)), nip * njp, MPI_REAL, holder(k), k, writer_comm, requests(nreq), ierr)
      end if
    end do
    do k = 1, nstack
      owner = fields(meta(k)%field)%owner
      if (holder(k) == my_writer .and. owner /= my_writer) then
        m = findloc(kmine, k, dim=1)
        nreq = nreq + 1
        call mpi_isend(data(1, 1, m), nip * njp, MPI_REAL, owner, k, writer_comm, requests(nreq), ierr)
      end if
    end do
    call mpi_waitall(nreq, requests, MPI_STATUSES_IGNORE, ierr)

    ! Write, in stack order
    do k = 1, nstack
      if (fields(meta(k)%field)%owner /= my_writer) cycle
      if (slot(k) > 0) then
        call write_plane(fields(meta(k)%field), meta(k), recv(:, :, slot(k)))
      else
        m = findloc(kmine, k, dim=1)
        call write_plane(fields(meta(k)%field), meta(k), data(:, :, m))
      end if
    end do
  end subroutine ncout_model_write

  !> Close all files (end of the run; every rank may call it).
  subroutine ncout_model_finalize()
    implicit none

    integer :: id

    if (.not. initialised) return
    do id = 1, nfields
      if (fields(id)%is_open) call close_field_file(fields(id))
    end do
    if (lun > 0) then
      write(lun, '(a, i0, a)') ' canam_ncout: end of run, ', nfields, ' netCDF output field(s) registered'
    end if
  end subroutine ncout_model_finalize

  ! ---------------------------------------------------------------------------------------

  !> Write one plane of a field (owner), opening or changing its monthly file as needed.
  subroutine write_plane(f, p, plane)
    implicit none

    type(field_t),                intent(inout) :: f     !< Field (owned here)
    type(ncout_plane_t),          intent(in)    :: p     !< Plane metadata
    real(real32), dimension(:,:), intent(in)    :: plane !< Values (nip, njp)

    real(real64) :: time, half_step
    real(real64), dimension(2) :: bounds
    integer, dimension(2) :: ym
    integer, dimension(3) :: day_first, day_last
    logical :: has_bounds, at_start

    if (p%level < 1 .or. p%level > f%nlev) call ncout_abort('canam_ncout: level index out of range for ' // &
                                                             trim(f%name))
    half_step = 0.5_real64 * dt_seconds / 86400.0_real64
    time = real(p%step, real64) * dt_seconds / 86400.0_real64
    has_bounds = trim(f%operation) /= NCOUT_OP_INST
    at_start = p%step == 0
    if (has_bounds) then
      if (p%start_step < 0 .or. p%start_step > p%step) then
        call ncout_abort('canam_ncout: no valid interval for ' // trim(f%name) // ' (' // trim(f%operation) // ')')
      end if
      bounds = [real(p%start_step, real64), real(p%step, real64)] * dt_seconds / 86400.0_real64
      ym = ncout_file_month(ref_ymd, ref_seconds, time, half_step, time_bounds=bounds)
      day_first = ncout_noleap_date(ref_ymd, ref_seconds, bounds(1))
      day_last = ncout_noleap_date(ref_ymd, ref_seconds, max(bounds(1), bounds(2) - half_step))
    else
      ym = ncout_file_month(ref_ymd, ref_seconds, time, half_step, at_run_start=at_start)
      if (at_start) then
        day_first = ncout_noleap_date(ref_ymd, ref_seconds, time)
      else
        day_first = ncout_noleap_date(ref_ymd, ref_seconds, time - half_step)
      end if
      day_last = day_first
    end if

    if (f%is_open) then
      if (ym(1) * 12 + ym(2) > f%ym(1) * 12 + f%ym(2)) then
        call close_field_file(f)
      else if (ym(1) * 12 + ym(2) < f%ym(1) * 12 + f%ym(2)) then
        call ncout_abort('canam_ncout: ' // trim(f%name) // ' record of an earlier month than its open file')
      end if
    end if
    if (.not. f%is_open) call open_field_file(f, ym, day_first)

    ! A plane already written for this record (the same field in two output sets with the
    ! same frequency) is skipped
    if (f%file%nrec > 0) then
      if (time == f%file%last_time) then
        if (f%file%level_written(p%level)) then
          f%nduplicate = f%nduplicate + 1
          if (f%nduplicate == 1) then
            write(output_unit, '(a)') ' canam_ncout: ' // trim(f%name) // ' is written twice at one time (two output ' // &
                              'sets with the same frequency); the repeats are skipped'
          end if
          return
        end if
      end if
    end if

    if (has_bounds) then
      call ncout_write_plane(f%file, time, p%level, plane, bounds)
    else
      call ncout_write_plane(f%file, time, p%level, plane)
    end if
    if (ymd_number(day_first) < ymd_number(f%first_ymd)) f%first_ymd = day_first
    if (ymd_number(day_last) > ymd_number(f%last_ymd)) f%last_ymd = day_last
  end subroutine write_plane

  !> Create the monthly file of a field; its name ends with the last day of the month.
  subroutine open_field_file(f, ym, day_first)
    implicit none

    type(field_t),         intent(inout) :: f         !< Field
    integer, dimension(2), intent(in)    :: ym        !< [year, month] of the file
    integer, dimension(3), intent(in)    :: day_first !< First day of data

    character(len=NCOUT_LONG_LEN), dimension(6) :: gnames, gvalues

    f%ym = ym
    f%first_ymd = day_first
    f%last_ymd = day_first
    f%path = file_path(f, day_first, ncout_month_end(ym(1), ym(2)))
    gnames = [character(len=NCOUT_LONG_LEN) :: 'title', 'source', 'expname', 'frequency', 'grid', 'comment']
    gvalues(1) = trim(f%name) // ' from ' // trim(expname)
    gvalues(2) = 'CanAM (GEM dynamics), inline netCDF output'
    gvalues(3) = trim(expname)
    gvalues(4) = trim(f%freq)
    gvalues(5) = 'native GEM Yin-Yang grid: (x, y) on each panel, panel 1 = Yin, panel 2 = Yang'
    gvalues(6) = 'Written by the model (canam_ncout); the Yin-Yang overlap is in both panels, see yy_weight'
    if (f%has_axis) then
      call ncout_file_create(f%file, f%path, f%meta, grid, file_options, f%axis, gnames, gvalues)
    else
      call ncout_file_create(f%file, f%path, f%meta, grid, file_options, global_names=gnames, &
                             global_values=gvalues)
    end if
    f%is_open = .true.
  end subroutine open_field_file

  !> Close the open file of a field and give it its final name.
  subroutine close_field_file(f)
    implicit none

    type(field_t), intent(inout) :: f !< Field with an open file

    character(len=:), allocatable :: final_path
    integer :: status

    if (.not. ncout_record_is_complete(f%file)) f%file%nincomplete = f%file%nincomplete + 1
    if (f%file%nincomplete > 0) then
      write(output_unit, '(a, i0, a)') ' canam_ncout: WARNING ', f%file%nincomplete, &
                               ' record(s) with missing levels in ' // f%path
    end if
    call ncout_file_close(f%file)
    f%is_open = .false.
    final_path = file_path(f, f%first_ymd, f%last_ymd)
    if (final_path /= f%path) then
      status = c_rename(f%path // c_null_char, final_path // c_null_char)
      if (status /= 0) call ncout_abort('canam_ncout: cannot rename ' // f%path // ' to ' // final_path)
    end if
  end subroutine close_field_file

  !> Path of a field's file covering the given days.
  function file_path(f, day_first, day_last) result(path)
    implicit none

    type(field_t),         intent(in) :: f         !< Field
    integer, dimension(3), intent(in) :: day_first !< First day
    integer, dimension(3), intent(in) :: day_last  !< Last day
    character(len=:), allocatable     :: path      !< Full path

    path = trim(outdir) // '/' // ncout_file_name(trim(expname), trim(f%freq), day_first, day_last, trim(f%name), &
                                                  f%level_class == NCOUT_LEV_PRESSURE, trim(f%operation), .true., &
                                                  on_diag_level=f%level_class == NCOUT_LEV_DIAG, &
                                                  level_token=trim(f%token))
  end function file_path

  !> All writers learn which writer holds each plane of a stack.
  subroutine gather_holders(nstack, kmine, holder, nip, njp)
    implicit none

    integer,                            intent(in)  :: nstack !< Planes in the stack
    integer, dimension(:),              intent(in)  :: kmine  !< Indices of the planes held here
    integer, dimension(:), allocatable, intent(out) :: holder !< Writer holding each plane
    integer,                            intent(in)  :: nip    !< Plane size along x
    integer,                            intent(in)  :: njp    !< Plane size along y

    integer, dimension(:), allocatable :: counts, displs, all_k
    integer :: n, w, k, ierr

    allocate(counts(0:nwriter-1), displs(0:nwriter-1))
    n = size(kmine)
    call mpi_allgather(n, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, writer_comm, ierr)
    displs(0) = 0
    do w = 1, nwriter - 1
      displs(w) = displs(w-1) + counts(w-1)
    end do
    allocate(all_k(max(1, sum(counts))))
    call mpi_allgatherv(kmine, n, MPI_INTEGER, all_k, counts, displs, MPI_INTEGER, writer_comm, ierr)
    allocate(holder(nstack))
    holder(:) = -1
    do w = 0, nwriter - 1
      do k = displs(w) + 1, displs(w) + counts(w)
        if (all_k(k) < 1 .or. all_k(k) > nstack) call ncout_abort('canam_ncout: plane index out of range')
        if (holder(all_k(k)) >= 0) call ncout_abort('canam_ncout: a plane is held by two writers')
        holder(all_k(k)) = w
      end do
    end do
    if (any(holder < 0)) call ncout_abort('canam_ncout: a plane of the output stack was not collected')
    if (nip < 1 .or. njp < 1) call ncout_abort('canam_ncout: empty planes')
  end subroutine gather_holders

  !> The registered levels of a field must not change between calls.
  subroutine check_same_levels(f, levels)
    implicit none

    type(field_t),                        intent(in) :: f      !< Registered field
    real(real64), dimension(:), optional, intent(in) :: levels !< Levels of the new call

    logical :: same
    real(real64) :: scale

    same = .true.
    if (present(levels)) then
      select case (f%level_class)
      case (NCOUT_LEV_THERMO, NCOUT_LEV_MOMENTUM, NCOUT_LEV_PRESSURE)
        scale = 1.0_real64
        if (f%level_class == NCOUT_LEV_PRESSURE) scale = 100.0_real64
        if (size(levels) /= size(f%axis%values)) then
          same = .false.
        else
          same = all(levels * scale == f%axis%values)
        end if
      case (NCOUT_LEV_CATEGORY)
        same = size(levels) == size(f%axis%values)
      case (NCOUT_LEV_DIAG)
        same = levels(1) == f%meta%height
      end select
    end if
    if (.not. same) then
      call ncout_abort('canam_ncout: ' // trim(f%name) // ' is written on different levels by output sets ' // &
                       'with the same frequency and operation; netCDF output needs one level list per file')
    end if
  end subroutine check_same_levels

  !> Writer that owns a field: FNV-1a hash of its key modulo the number of writers.
  integer function owner_of(key, n)
    implicit none

    character(len=*), intent(in) :: key !< Field key
    integer,          intent(in) :: n   !< Number of writers

    integer(int64), parameter :: MASK32 = 4294967295_int64
    integer(int64) :: h
    integer :: i

    h = 2166136261_int64
    do i = 1, len_trim(key)
      h = ieor(h, int(ichar(key(i:i)), int64))
      h = iand(h * 16777619_int64, MASK32)
    end do
    owner_of = int(mod(h, int(n, int64)))
  end function owner_of

  !> Level kind as it shows in the file name (for clash checks).
  function level_stem(level_class) result(stem)
    implicit none

    integer, intent(in) :: level_class !< One of NCOUT_LEV_*
    character(len=8)    :: stem        !< 'plev', 'dlev' or ''

    select case (level_class)
    case (NCOUT_LEV_PRESSURE)
      stem = 'plev'
    case (NCOUT_LEV_DIAG)
      stem = 'dlev'
    case default
      stem = ''
    end select
  end function level_stem

  !> Day number used to order dates.
  pure integer function ymd_number(ymd)
    implicit none

    integer, dimension(3), intent(in) :: ymd !< [year, month, day]

    ymd_number = (ymd(1) * 100 + ymd(2)) * 100 + ymd(3)
  end function ymd_number

  !> Double the capacity of the field table.
  subroutine grow_fields()
    implicit none

    type(field_t), dimension(:), allocatable :: bigger

    allocate(bigger(2 * size(fields)))
    bigger(1:nfields) = fields(1:nfields)
    call move_alloc(bigger, fields)
  end subroutine grow_fields

  !> Create a directory and its parents (errors other than "exists" show when files are created).
  subroutine make_directory(path)
    implicit none

    character(len=*), intent(in) :: path !< Directory

    integer :: i, status

    do i = 2, len_trim(path)
      if (path(i:i) == '/') status = c_mkdir(path(1:i-1) // c_null_char, int(o'755', c_int))
    end do
    status = c_mkdir(trim(path) // c_null_char, int(o'755', c_int))
  end subroutine make_directory

  !> Fatal-error handler for the model: report and stop every MPI rank.
  subroutine abort_all(message)
    implicit none

    character(len=*), intent(in) :: message !< Description of the error

    integer :: ierr

    write(error_unit, '(a)') 'canam_ncout FATAL: ' // trim(message)
    write(output_unit, '(a)') 'canam_ncout FATAL: ' // trim(message)
    flush(output_unit)
    call mpi_abort(MPI_COMM_WORLD, 1, ierr)
    error stop 1
  end subroutine abort_all

  !> Upper-case copy of a string.
  function upper(text) result(up)
    implicit none

    character(len=*), intent(in) :: text !< Text
    character(len=len(text))     :: up   !< Upper-case text

    integer :: i

    up = text
    do i = 1, len(text)
      if (lge(text(i:i), 'a') .and. lle(text(i:i), 'z')) up(i:i) = achar(iachar(text(i:i)) - 32)
    end do
  end function upper

end module canam_ncout_model_mod
