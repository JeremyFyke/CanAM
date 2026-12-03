!> \file canam_ncout_util_mod.F90
!> \brief Shared utilities for the CanAM netCDF output library (canam_ncout).
!!
!! Provides:
!!  - netCDF status checking and a replaceable abort handler,
!!  - "noleap" (365-day) calendar helpers,
!!  - NEMO-consistent output file naming:
!!      <expname>_<freq>_<startdate>_<enddate>_<VAR>[_plev][_<op>][_yy].nc
!!    (see docs/source/development_plans/inline_netcdf_output.md, decision D6),
!!  - mapping of time operations to file-name tags and CF cell_methods.
!!
!! This module depends only on netCDF-Fortran.
module canam_ncout_util_mod

  use, intrinsic :: iso_fortran_env, only: error_unit, real32
  use netcdf, only: nf90_noerr, nf90_strerror

  implicit none

  private

  public :: ncout_check
  public :: ncout_abort
  public :: ncout_set_abort_handler
  public :: ncout_abort_handler_interface
  public :: ncout_days_in_month
  public :: ncout_month_end
  public :: ncout_date_string
  public :: ncout_freq_token
  public :: ncout_file_name
  public :: ncout_operation_tag
  public :: ncout_cell_methods
  public :: ncout_is_valid_operation

  !> Value written where no data exists (e.g. lat-lon cells not covered by the source grid).
  !! The same value is used by CMIP and XIOS, so downstream tools recognise it.
  real(real32), parameter, public :: NCOUT_FILL_VALUE = 1.0e20_real32

  !> Supported time operations (see decision D4 of the development plan).
  character(len=*), parameter, public :: NCOUT_OP_MEAN = 'mean'
  character(len=*), parameter, public :: NCOUT_OP_INST = 'inst'
  character(len=*), parameter, public :: NCOUT_OP_MAX  = 'max'
  character(len=*), parameter, public :: NCOUT_OP_MIN  = 'min'
  character(len=*), parameter, public :: NCOUT_OP_SUM  = 'sum'

  abstract interface
    !> Signature of a routine that reports a fatal error and does not return.
    subroutine ncout_abort_handler_interface(message)
      implicit none

      character(len=*), intent(in) :: message !< Description of the fatal error
    end subroutine ncout_abort_handler_interface
  end interface

  !> Handler called by ncout_abort. The model can install its own (e.g. one that aborts all MPI ranks).
  procedure(ncout_abort_handler_interface), pointer, save :: abort_handler => default_abort_handler

contains

  !> Default fatal-error handler: write the message to stderr and stop with a non-zero code.
  subroutine default_abort_handler(message)
    implicit none

    character(len=*), intent(in) :: message !< Description of the fatal error

    write(error_unit, '(a)') 'canam_ncout FATAL: ' // trim(message)
    error stop 1
  end subroutine default_abort_handler

  !> Install a different fatal-error handler (pass nothing to restore the default).
  subroutine ncout_set_abort_handler(handler)
    implicit none

    procedure(ncout_abort_handler_interface), optional :: handler !< New handler; default handler if absent

    if (present(handler)) then
      abort_handler => handler
    else
      abort_handler => default_abort_handler
    end if
  end subroutine ncout_set_abort_handler

  !> Report a fatal error through the installed handler.
  subroutine ncout_abort(message)
    implicit none

    character(len=*), intent(in) :: message !< Description of the fatal error

    call abort_handler(message)
    ! The handler must not return; stop here in case a custom handler does.
    error stop 1
  end subroutine ncout_abort

  !> Abort with a descriptive message if a netCDF call failed.
  subroutine ncout_check(status, context)
    implicit none

    integer,          intent(in) :: status  !< Status returned by a netCDF call
    character(len=*), intent(in) :: context !< What was being done (file and variable names help)

    if (status /= nf90_noerr) then
      call ncout_abort(trim(context) // ': ' // trim(nf90_strerror(status)))
    end if
  end subroutine ncout_check

  !> Number of days in a month of the 365-day ("noleap") calendar used by CanESM.
  pure integer function ncout_days_in_month(month)
    implicit none

    integer, intent(in) :: month !< Month number, 1-12

    integer, dimension(12), parameter :: month_days = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

    if (month >= 1 .and. month <= 12) then
      ncout_days_in_month = month_days(month)
    else
      ncout_days_in_month = -1
    end if
  end function ncout_days_in_month

  !> Last day of a calendar month in the noleap calendar, as [year, month, day].
  pure function ncout_month_end(year, month) result(ymd)
    implicit none

    integer, intent(in) :: year  !< Year
    integer, intent(in) :: month !< Month number, 1-12
    integer, dimension(3) :: ymd !< [year, month, last day of month]

    ymd = [year, month, ncout_days_in_month(month)]
  end function ncout_month_end

  !> Date as YYYYMMDD, with at least four digits for the year (as XIOS/NEMO write it).
  function ncout_date_string(ymd) result(str)
    implicit none

    integer, dimension(3), intent(in) :: ymd !< [year, month, day]
    character(len=:), allocatable :: str     !< e.g. "18500101"

    character(len=32) :: buffer

    if (ymd(1) < 0) then
      call ncout_abort('ncout_date_string: negative years are not supported')
    end if
    if (ymd(1) < 10000) then
      write(buffer, '(i4.4, i2.2, i2.2)') ymd(1), ymd(2), ymd(3)
    else
      write(buffer, '(i0, i2.2, i2.2)') ymd(1), ymd(2), ymd(3)
    end if
    str = trim(buffer)
  end function ncout_date_string

  !> XIOS/NEMO frequency token, e.g. (3, 'hour') -> '3h', (1, 'month') -> '1m'.
  function ncout_freq_token(count, unit) result(token)
    implicit none

    integer,          intent(in) :: count !< Number of units in one output interval (> 0)
    character(len=*), intent(in) :: unit  !< One of 'hour', 'day', 'month', 'year' (or 'h', 'd', 'm', 'y')
    character(len=:), allocatable :: token !< Frequency token used in file names

    character(len=1)  :: letter
    character(len=32) :: buffer

    if (count <= 0) then
      call ncout_abort('ncout_freq_token: count must be positive')
    end if
    select case (trim(unit))
    case ('hour', 'hours', 'h')
      letter = 'h'
    case ('day', 'days', 'd')
      letter = 'd'
    case ('month', 'months', 'm', 'mo')
      letter = 'm'
    case ('year', 'years', 'y')
      letter = 'y'
    case default
      call ncout_abort('ncout_freq_token: unknown unit "' // trim(unit) // '"')
    end select
    write(buffer, '(i0, a)') count, letter
    token = trim(buffer)
  end function ncout_freq_token

  !> True if operation is one of the supported time operations.
  pure logical function ncout_is_valid_operation(operation)
    implicit none

    character(len=*), intent(in) :: operation !< Time operation name

    select case (trim(operation))
    case (NCOUT_OP_MEAN, NCOUT_OP_INST, NCOUT_OP_MAX, NCOUT_OP_MIN, NCOUT_OP_SUM)
      ncout_is_valid_operation = .true.
    case default
      ncout_is_valid_operation = .false.
    end select
  end function ncout_is_valid_operation

  !> File-name tag for a time operation: means carry no tag (as NEMO output), others "_<op>".
  function ncout_operation_tag(operation) result(tag)
    implicit none

    character(len=*), intent(in) :: operation !< Time operation name
    character(len=:), allocatable :: tag      !< '' for means, e.g. '_max' otherwise

    if (.not. ncout_is_valid_operation(operation)) then
      call ncout_abort('ncout_operation_tag: unknown time operation "' // trim(operation) // '"')
    end if
    if (trim(operation) == NCOUT_OP_MEAN) then
      tag = ''
    else
      tag = '_' // trim(operation)
    end if
  end function ncout_operation_tag

  !> CF cell_methods string for a time operation.
  function ncout_cell_methods(operation) result(methods)
    implicit none

    character(len=*), intent(in) :: operation !< Time operation name
    character(len=:), allocatable :: methods  !< e.g. 'time: mean'

    select case (trim(operation))
    case (NCOUT_OP_MEAN)
      methods = 'time: mean'
    case (NCOUT_OP_INST)
      methods = 'time: point'
    case (NCOUT_OP_MAX)
      methods = 'time: maximum'
    case (NCOUT_OP_MIN)
      methods = 'time: minimum'
    case (NCOUT_OP_SUM)
      methods = 'time: sum'
    case default
      call ncout_abort('ncout_cell_methods: unknown time operation "' // trim(operation) // '"')
    end select
  end function ncout_cell_methods

  !> NEMO-consistent output file name (decision D6 of the development plan):
  !!   <expname>_<freq>_<startdate>_<enddate>_<VAR>[_plev][_<op>][_yy].nc
  function ncout_file_name(expname, freq_token, start_ymd, end_ymd, var_name, &
                           on_pressure_levels, operation, native_yinyang) result(name)
    implicit none

    character(len=*),      intent(in) :: expname            !< Run identifier (NEMO's @expname@)
    character(len=*),      intent(in) :: freq_token         !< From ncout_freq_token, e.g. '1m'
    integer, dimension(3), intent(in) :: start_ymd          !< First day in the file, [year, month, day]
    integer, dimension(3), intent(in) :: end_ymd            !< Last day in the file, [year, month, day]
    character(len=*),      intent(in) :: var_name           !< GEM/CanAM output name, e.g. 'TT'
    logical,               intent(in) :: on_pressure_levels !< True for fields on pressure levels
    character(len=*),      intent(in) :: operation          !< Time operation (mean, inst, max, min, sum)
    logical,               intent(in) :: native_yinyang     !< True for native Yin-Yang grid output
    character(len=:), allocatable     :: name               !< File name, without directory

    if (len_trim(expname) == 0) call ncout_abort('ncout_file_name: empty expname')
    if (len_trim(var_name) == 0) call ncout_abort('ncout_file_name: empty variable name')
    if (index(trim(expname), ' ') > 0 .or. index(expname, '/') > 0) then
      call ncout_abort('ncout_file_name: expname must not contain blanks or "/": ' // trim(expname))
    end if
    if (index(trim(var_name), ' ') > 0 .or. index(var_name, '/') > 0) then
      call ncout_abort('ncout_file_name: variable name must not contain blanks or "/": ' // trim(var_name))
    end if

    name = trim(expname) // '_' // trim(freq_token) // '_' // ncout_date_string(start_ymd) // '_' // &
           ncout_date_string(end_ymd) // '_' // trim(var_name)
    if (on_pressure_levels) name = name // '_plev'
    name = name // ncout_operation_tag(operation)
    if (native_yinyang) name = name // '_yy'
    name = name // '.nc'
  end function ncout_file_name

end module canam_ncout_util_mod
