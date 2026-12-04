!> \file canam_ncout_util_mod.F90
!> \brief Shared utilities for the CanAM netCDF output library (canam_ncout).
!!
!! Provides:
!!  - netCDF status checking and a replaceable abort handler,
!!  - "noleap" (365-day) calendar helpers, including the rule that assigns an output
!!    record to a monthly file,
!!  - NEMO-consistent output file naming:
!!      <expname>_<freq>_<startdate>_<enddate>_<VAR>[_plev|_dlev][_<op>][_yy].nc
!!    (see docs/source/development_plans/inline_netcdf_output.md, decision D6),
!!  - mapping of time operations to file-name tags and CF cell_methods.
!!
!! This module depends only on netCDF-Fortran.
module canam_ncout_util_mod

  use, intrinsic :: iso_fortran_env, only: error_unit, real32, real64
  use netcdf, only: nf90_noerr, nf90_strerror

  implicit none

  private

  public :: ncout_check
  public :: ncout_abort
  public :: ncout_set_abort_handler
  public :: ncout_abort_handler_interface
  public :: ncout_days_in_month
  public :: ncout_month_end
  public :: ncout_noleap_date
  public :: ncout_file_month
  public :: ncout_date_string
  public :: ncout_freq_token
  public :: ncout_file_name
  public :: ncout_operation_tag
  public :: ncout_cell_methods
  public :: ncout_is_valid_operation
  public :: ncout_expand_env

  !> Value written where no data exists (e.g. lat-lon cells not covered by the source grid).
  !! The same value is used by CMIP and XIOS, so downstream tools recognise it.
  real(real32), parameter, public :: NCOUT_FILL_VALUE = 1.0e20_real32

  !> Supported time operations (see decision D4 of the development plan).
  character(len=*), parameter, public :: NCOUT_OP_MEAN = 'mean'
  character(len=*), parameter, public :: NCOUT_OP_INST = 'inst'
  character(len=*), parameter, public :: NCOUT_OP_MAX  = 'max'
  character(len=*), parameter, public :: NCOUT_OP_MIN  = 'min'
  character(len=*), parameter, public :: NCOUT_OP_SUM  = 'sum'

  !> Frequency token of time-invariant fields (as CMIP's "fx")
  character(len=*), parameter, public :: NCOUT_FREQ_FIXED = 'fx'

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

  !> Day number of a date in the noleap calendar (days since 0000-01-01).
  pure integer function noleap_day_number(ymd)
    implicit none

    integer, dimension(3), intent(in) :: ymd !< [year, month, day]

    integer, dimension(12), parameter :: days_before = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]

    noleap_day_number = 365 * ymd(1) + days_before(ymd(2)) + ymd(3) - 1
  end function noleap_day_number

  !> Date [year, month, day] of the instant ref + days in the noleap calendar.
  !! ref is the date ref_ymd at ref_seconds after midnight; days may be negative.
  !! Seconds are rounded to the millisecond first, so instants computed as
  !! step * dt / 86400 fall on the right side of midnight.
  function ncout_noleap_date(ref_ymd, ref_seconds, days) result(ymd)
    implicit none

    integer, dimension(3), intent(in) :: ref_ymd     !< Reference date [year, month, day]
    real(real64),          intent(in) :: ref_seconds !< Reference time of day (s), 0 <= ref_seconds < 86400
    real(real64),          intent(in) :: days        !< Days after the reference instant
    integer, dimension(3)             :: ymd         !< [year, month, day] of the instant

    real(real64) :: seconds
    integer :: day_number, doy, m

    if (ref_ymd(2) < 1 .or. ref_ymd(2) > 12) call ncout_abort('ncout_noleap_date: month must be 1-12')
    if (ref_ymd(3) < 1 .or. ref_ymd(3) > ncout_days_in_month(ref_ymd(2))) then
      call ncout_abort('ncout_noleap_date: day out of range for the month')
    end if
    if (ref_seconds < 0.0_real64 .or. ref_seconds >= 86400.0_real64) then
      call ncout_abort('ncout_noleap_date: ref_seconds must be in [0, 86400)')
    end if
    seconds = anint((ref_seconds + days * 86400.0_real64) * 1000.0_real64) / 1000.0_real64
    day_number = noleap_day_number(ref_ymd) + floor(seconds / 86400.0_real64)
    ymd(1) = floor(real(day_number, real64) / 365.0_real64)
    doy = day_number - 365 * ymd(1) + 1
    m = 1
    do while (doy > ncout_days_in_month(m))
      doy = doy - ncout_days_in_month(m)
      m = m + 1
    end do
    ymd(2) = m
    ymd(3) = doy
  end function ncout_noleap_date

  !> Month [year, month] of the monthly file that holds an output record.
  !!  - A record with an interval (time_bounds) belongs to the month of its midpoint.
  !!  - An instantaneous record at time t belongs to the month containing t - half_step,
  !!    so the record at 00Z on the 1st ends the previous month (as XIOS writes it),
  !!    except at the very start of a run (at_run_start), where it opens its own month.
  !! Times are in days after the reference instant (see ncout_noleap_date).
  function ncout_file_month(ref_ymd, ref_seconds, time, half_step, time_bounds, at_run_start) result(ym)
    implicit none

    integer, dimension(3),                intent(in) :: ref_ymd      !< Reference date [year, month, day]
    real(real64),                         intent(in) :: ref_seconds  !< Reference time of day (s)
    real(real64),                         intent(in) :: time         !< Time of the record (days after ref)
    real(real64),                         intent(in) :: half_step    !< Half a model time step (days)
    real(real64), dimension(2), optional, intent(in) :: time_bounds  !< Interval of the record (days after ref)
    logical,                    optional, intent(in) :: at_run_start !< True for the first record of a run
    integer, dimension(2)                            :: ym           !< [year, month]

    integer, dimension(3) :: ymd
    real(real64) :: instant
    logical :: first

    first = .false.
    if (present(at_run_start)) first = at_run_start
    if (half_step < 0.0_real64) call ncout_abort('ncout_file_month: half_step must not be negative')
    if (present(time_bounds)) then
      if (time_bounds(2) < time_bounds(1)) call ncout_abort('ncout_file_month: time bounds are reversed')
      instant = 0.5_real64 * (time_bounds(1) + time_bounds(2))
    else if (first) then
      instant = time
    else
      instant = time - half_step
    end if
    ymd = ncout_noleap_date(ref_ymd, ref_seconds, instant)
    ym = ymd(1:2)
  end function ncout_file_month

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

  !> XIOS/NEMO frequency token, e.g. (3, 'hour') -> '3h', (1, 'month') -> '1m', (4, 'step') -> '4ts'.
  function ncout_freq_token(count, unit) result(token)
    implicit none

    integer,          intent(in) :: count !< Number of units in one output interval (> 0)
    character(len=*), intent(in) :: unit  !< One of 'step', 'hour', 'day', 'month', 'year'
                                          !! (or 'ts', 'h', 'd', 'm', 'y')
    character(len=:), allocatable :: token !< Frequency token used in file names

    character(len=2)  :: letter
    character(len=32) :: buffer

    if (count <= 0) then
      call ncout_abort('ncout_freq_token: count must be positive')
    end if
    select case (trim(unit))
    case ('step', 'steps', 'ts')
      letter = 'ts'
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
    write(buffer, '(i0, a)') count, trim(letter)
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
  !!   <expname>_<freq>_<startdate>_<enddate>_<VAR>[_plev|_dlev|_<level_token>][_<op>][_yy].nc
  !! "_dlev" marks a field on the near-surface diagnostic level (screen level). level_token
  !! tells apart other versions of a variable on different levels, e.g. 'sfc' or 'mom'.
  function ncout_file_name(expname, freq_token, start_ymd, end_ymd, var_name, &
                           on_pressure_levels, operation, native_yinyang, on_diag_level, level_token) result(name)
    implicit none

    character(len=*),      intent(in) :: expname            !< Run identifier (NEMO's @expname@)
    character(len=*),      intent(in) :: freq_token         !< From ncout_freq_token, e.g. '1m'
    integer, dimension(3), intent(in) :: start_ymd          !< First day in the file, [year, month, day]
    integer, dimension(3), intent(in) :: end_ymd            !< Last day in the file, [year, month, day]
    character(len=*),      intent(in) :: var_name           !< GEM/CanAM output name, e.g. 'TT'
    logical,               intent(in) :: on_pressure_levels !< True for fields on pressure levels
    character(len=*),      intent(in) :: operation          !< Time operation (mean, inst, max, min, sum)
    logical,               intent(in) :: native_yinyang     !< True for native Yin-Yang grid output
    logical, optional,     intent(in) :: on_diag_level      !< True for the near-surface diagnostic level
    character(len=*), optional, intent(in) :: level_token   !< Other level tag (letters and digits), e.g. 'sfc'
    character(len=:), allocatable     :: name               !< File name, without directory

    logical :: diag_level
    character(len=:), allocatable :: token
    integer :: i

    diag_level = .false.
    if (present(on_diag_level)) diag_level = on_diag_level
    if (diag_level .and. on_pressure_levels) then
      call ncout_abort('ncout_file_name: a field cannot be on pressure levels and on the diagnostic level')
    end if
    token = ''
    if (present(level_token)) token = trim(level_token)
    if (len(token) > 0) then
      if (diag_level .or. on_pressure_levels) then
        call ncout_abort('ncout_file_name: a level token cannot be combined with plev or dlev')
      end if
      do i = 1, len(token)
        if (.not. (lge(token(i:i), 'a') .and. lle(token(i:i), 'z')) .and. &
            .not. (lge(token(i:i), 'A') .and. lle(token(i:i), 'Z')) .and. &
            .not. (lge(token(i:i), '0') .and. lle(token(i:i), '9'))) then
          call ncout_abort('ncout_file_name: the level token must hold only letters and digits: "' // token // '"')
        end if
      end do
    end if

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
    if (diag_level) name = name // '_dlev'
    if (len(token) > 0) name = name // '_' // token
    name = name // ncout_operation_tag(operation)
    if (native_yinyang) name = name // '_yy'
    name = name // '.nc'
  end function ncout_file_name

  !> Replace the environment variables in a string: $NAME or ${NAME} (NAME: letters, digits
  !! and underscores, not starting with a digit). A backslash just before '$' is dropped
  !! (configuration tools write \${USER} to keep a shell from expanding it). A '$' not
  !! followed by a name is kept. An unset or empty variable stops the run.
  function ncout_expand_env(text) result(expanded)
    implicit none

    character(len=*), intent(in)  :: text     !< e.g. '/space/users/${USER}/ncout'
    character(len=:), allocatable :: expanded !< e.g. '/space/users/abc123/ncout'

    character(len=:), allocatable :: name, value
    integer :: i, j, n, length, status
    logical :: braces

    expanded = ''
    n = len_trim(text)
    i = 1
    do while (i <= n)
      if (text(i:i) == '\' .and. i < n) then
        if (text(i+1:i+1) == '$') then
          i = i + 1
          cycle
        end if
      end if
      if (text(i:i) /= '$' .or. i == n) then
        expanded = expanded // text(i:i)
        i = i + 1
        cycle
      end if
      braces = text(i+1:i+1) == '{'
      j = i + 1
      if (braces) j = i + 2
      length = 0
      do while (j + length <= n)
        if (.not. is_name_char(text(j+length:j+length), length == 0)) exit
        length = length + 1
      end do
      if (length == 0) then
        expanded = expanded // text(i:i)
        i = i + 1
        cycle
      end if
      name = text(j:j+length-1)
      if (braces) then
        if (j + length > n) call ncout_abort('ncout_expand_env: no closing brace after ${' // name // ' in "' // &
                                             trim(text) // '"')
        if (text(j+length:j+length) /= '}') then
          call ncout_abort('ncout_expand_env: no closing brace after ${' // name // ' in "' // trim(text) // '"')
        end if
      end if
      call get_environment_variable(name, length=length, status=status)
      if (status /= 0 .or. length == 0) then
        call ncout_abort('ncout_expand_env: environment variable ' // name // ' (in "' // trim(text) // &
                         '") is not set or empty')
      end if
      allocate(character(len=length) :: value)
      call get_environment_variable(name, value)
      expanded = expanded // value
      deallocate(value)
      i = j + len(name)
      if (braces) i = i + 1
    end do
  contains
    logical function is_name_char(c, first)
      character(len=1), intent(in) :: c
      logical,          intent(in) :: first
      is_name_char = (lge(c, 'A') .and. lle(c, 'Z')) .or. (lge(c, 'a') .and. lle(c, 'z')) .or. c == '_' .or. &
                     (.not. first .and. lge(c, '0') .and. lle(c, '9'))
    end function is_name_char
  end function ncout_expand_env

end module canam_ncout_util_mod
