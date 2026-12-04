!> \file test_canam_ncout.F90
!> \brief Unit tests for the canam_ncout library (no ESMF, librmn or MPI needed).
!!
!! The regridding tests use a synthetic two-panel grid that mimics Yin-Yang:
!!  - destination: global 30 x 30 degree lat-lon grid (12 x 6);
!!  - "Yin" panel: 20 x 30 degree cells covering longitudes 0-240 (12 x 6);
!!  - "Yang" panel: the same cells covering longitudes 120-360, numbered westwards, so
!!    that the overlap (120-240) is cells 7-12 on both panels and one Goddard-weight
!!    array serves both panels, as on the real Yin-Yang grid.
!! Latitude rows of both grids coincide, so the conservative (FRACAREA) weights are the
!! longitude overlap divided by the destination cell width, which can be written down.
program test_canam_ncout

  use, intrinsic :: iso_fortran_env, only: int32, real32, real64, output_unit
  use netcdf
  use canam_ncout_util_mod
  use canam_regrid_weights_mod
  use canam_ncout_writer_mod

  implicit none

  integer, parameter :: nip = 12      ! Source cells along x on each panel
  integer, parameter :: njpo2 = 6     ! Source rows on each panel
  integer, parameter :: njp = 2 * njpo2
  integer, parameter :: nlon = 12     ! Destination longitudes
  integer, parameter :: nlat = 6      ! Destination latitudes
  real(real64), parameter :: dlon_src = 20.0_real64
  real(real64), parameter :: dlon_dst = 30.0_real64
  real(real64), parameter :: dlat = 30.0_real64
  real(real64), parameter :: pi = 3.14159265358979323846_real64

  integer :: n_failed = 0
  integer :: n_checks = 0

  real(real64), dimension(:),   allocatable :: yin_w, yang_w
  integer(int32), dimension(:,:), allocatable :: yin_idx, yang_idx
  real(real64), dimension(nip, njpo2) :: goddard

  call build_synthetic_factors(yin_w, yin_idx, yang_w, yang_idx)
  call build_goddard(goddard)

  call test_util()
  call test_fold_and_apply()
  call test_uncovered()
  call test_rotation()
  call test_round_trip()
  call test_dst_axes()
  call test_writer_latlon()
  call test_writer_yinyang()
  call test_dates()
  call test_writer_geometry_and_planes()
  call test_writer_latlon_area()
  deallocate(yin_w, yin_idx, yang_w, yang_idx)

  write(output_unit, '(a, i0, a, i0, a)') 'test_canam_ncout: ', n_checks - n_failed, ' of ', n_checks, ' checks passed'
  if (n_failed > 0) error stop 1

contains

  !> Record one check.
  subroutine check(condition, description)
    implicit none

    logical,          intent(in) :: condition   !< True if the check passed
    character(len=*), intent(in) :: description !< What was checked

    n_checks = n_checks + 1
    if (.not. condition) then
      n_failed = n_failed + 1
      write(output_unit, '(a)') 'FAILED: ' // description
    end if
  end subroutine check

  !> Longitude range [west, east] of a source cell on a panel.
  subroutine source_cell_lon(panel, ii, west, east)
    implicit none

    integer,      intent(in)  :: panel !< 1 = Yin, 2 = Yang
    integer,      intent(in)  :: ii    !< Cell index along x
    real(real64), intent(out) :: west  !< Western edge (degrees)
    real(real64), intent(out) :: east  !< Eastern edge (degrees)

    if (panel == 1) then
      west = (ii - 1) * dlon_src
    else
      west = 360.0_real64 - ii * dlon_src
    end if
    east = west + dlon_src
  end subroutine source_cell_lon

  !> Conservative factor lists for both panels, in ESMF factorList/factorIndexList layout.
  subroutine build_synthetic_factors(yin_w, yin_idx, yang_w, yang_idx)
    implicit none

    real(real64), dimension(:),     allocatable, intent(out) :: yin_w    !< Yin weights
    integer(int32), dimension(:,:), allocatable, intent(out) :: yin_idx  !< Yin (source, destination) indices
    real(real64), dimension(:),     allocatable, intent(out) :: yang_w   !< Yang weights
    integer(int32), dimension(:,:), allocatable, intent(out) :: yang_idx !< Yang (source, destination) indices

    call panel_factors(1, yin_w, yin_idx)
    call panel_factors(2, yang_w, yang_idx)
  end subroutine build_synthetic_factors

  !> Factor list of one panel.
  subroutine panel_factors(panel, w, idx)
    implicit none

    integer,                                     intent(in)  :: panel !< 1 = Yin, 2 = Yang
    real(real64), dimension(:),     allocatable, intent(out) :: w     !< Weights
    integer(int32), dimension(:,:), allocatable, intent(out) :: idx   !< (source, destination) indices

    real(real64), dimension(nip * nlon * njpo2) :: w_tmp
    integer, dimension(2, nip * nlon * njpo2) :: idx_tmp
    integer :: ii, jj, i, n
    real(real64) :: west, east, overlap

    n = 0
    do jj = 1, njpo2
      do ii = 1, nip
        call source_cell_lon(panel, ii, west, east)
        do i = 1, nlon
          overlap = min(east, i * dlon_dst) - max(west, (i - 1) * dlon_dst)
          if (overlap > 0.0_real64) then
            n = n + 1
            w_tmp(n) = overlap / dlon_dst
            idx_tmp(1, n) = ii + (jj - 1) * nip
            idx_tmp(2, n) = i + (jj - 1) * nlon
          end if
        end do
      end do
    end do
    allocate(w(n), idx(2, n))
    w = w_tmp(1:n)
    idx = int(idx_tmp(:, 1:n), int32)
  end subroutine panel_factors

  !> Goddard-like weights: 1 outside the overlap, varying inside it and not summing to one,
  !! so that the correction c differs from one.
  subroutine build_goddard(g)
    implicit none

    real(real64), dimension(nip, njpo2), intent(out) :: g !< Weights on one panel

    integer :: ii

    g = 1.0_real64
    do ii = 7, nip
      g(ii, :) = 0.25_real64 + 0.1_real64 * ii
    end do
    g(:, 2) = 0.5_real64 * g(:, 2)
  end subroutine build_goddard

  !> A smooth test field on the full two-panel array.
  subroutine test_field(f)
    implicit none

    real(real64), dimension(nip, njp), intent(out) :: f !< Field values

    integer :: ii, jj

    do jj = 1, njp
      do ii = 1, nip
        f(ii, jj) = 2.0_real64 + sin(0.37_real64 * ii) * cos(0.21_real64 * jj) + 0.01_real64 * ii * jj
      end do
    end do
  end subroutine test_field

  !> Brute-force regridding: out_i = sum_j w_ij g_j f_j / sum_j w_ij g_j over both panels.
  subroutine brute_force(f, out)
    implicit none

    real(real64), dimension(nip, njp),   intent(in)  :: f   !< Source field
    real(real64), dimension(nlon, nlat), intent(out) :: out !< Regridded field

    real(real64), dimension(nlon * nlat) :: num, den
    real(real64), dimension(nip * njpo2) :: g
    real(real64), dimension(nip * njp) :: ff
    integer :: k

    g = reshape(goddard, [nip * njpo2])
    ff = reshape(f, [nip * njp])
    num = 0.0_real64
    den = 0.0_real64
    do k = 1, size(yin_w)
      num(yin_idx(2, k)) = num(yin_idx(2, k)) + yin_w(k) * g(yin_idx(1, k)) * ff(yin_idx(1, k))
      den(yin_idx(2, k)) = den(yin_idx(2, k)) + yin_w(k) * g(yin_idx(1, k))
    end do
    do k = 1, size(yang_w)
      num(yang_idx(2, k)) = num(yang_idx(2, k)) + &
                            yang_w(k) * g(yang_idx(1, k)) * ff(yang_idx(1, k) + nip * njpo2)
      den(yang_idx(2, k)) = den(yang_idx(2, k)) + yang_w(k) * g(yang_idx(1, k))
    end do
    out = reshape(num / den, [nlon, nlat])
  end subroutine brute_force

  !> File names, calendar and metadata helpers.
  subroutine test_util()
    implicit none

    integer :: m

    call check(ncout_file_name('canesm-test', '1m', [1850, 1, 1], [1850, 1, 31], 'TT', .false., 'mean', .false.) &
               == 'canesm-test_1m_18500101_18500131_TT.nc', 'file name of a monthly mean')
    call check(ncout_file_name('run1', ncout_freq_token(3, 'hour'), [2001, 2, 1], ncout_month_end(2001, 2), 'UU', &
                               .true., 'max', .true.) == 'run1_3h_20010201_20010228_UU_plev_max_yy.nc', &
               'file name with pressure levels, an operation and the native grid')
    call check(ncout_freq_token(1, 'day') == '1d', 'frequency token for days')
    call check(ncout_freq_token(1, 'month') == '1m', 'frequency token for months')
    call check(ncout_freq_token(1, 'year') == '1y', 'frequency token for years')
    call check(ncout_freq_token(4, 'step') == '4ts', 'frequency token for model time steps')
    call check(ncout_file_name('run1', '6h', [2003, 1, 1], [2003, 1, 31], 'GZ', .false., 'inst', .true., &
                               level_token='mom') == 'run1_6h_20030101_20030131_GZ_mom_inst_yy.nc', &
               'file name with a level token')
    call check(ncout_file_name('run1', '6h', [2003, 1, 1], [2003, 1, 31], 'GZ', .false., 'inst', .true., &
                               level_token='') == 'run1_6h_20030101_20030131_GZ_inst_yy.nc', &
               'an empty level token adds nothing')
    call check(ncout_date_string([850, 3, 9]) == '08500309', 'date string pads the year to four digits')
    call check(ncout_days_in_month(2) == 28, 'noleap February has 28 days')
    call check(sum([(ncout_days_in_month(m), m = 1, 12)]) == 365, 'noleap year has 365 days')
    call check(ncout_operation_tag('mean') == '', 'means carry no file-name tag')
    call check(ncout_operation_tag('inst') == '_inst', 'instantaneous tag')
    call check(ncout_cell_methods('max') == 'time: maximum', 'cell_methods for maxima')
    call check(ncout_cell_methods('inst') == 'time: point', 'cell_methods for instantaneous values')
    call check(.not. ncout_is_valid_operation('median'), 'unknown operations are rejected')
    call check(ncout_file_name('run1', ncout_freq_token(1, 'day'), [2003, 1, 1], [2003, 1, 31], 'TJ', .false., &
                               'max', .true., on_diag_level=.true.) == 'run1_1d_20030101_20030131_TJ_dlev_max_yy.nc', &
               'file name of a field on the diagnostic level')
    call check(ncout_file_name('run1', NCOUT_FREQ_FIXED, [2003, 1, 1], [2003, 1, 1], 'GMSK', .false., 'inst', &
                               .true., on_diag_level=.false.) == 'run1_fx_20030101_20030101_GMSK_inst_yy.nc', &
               'file name of a time-invariant field')
    call check(ncout_expand_env('/a/${NCOUT_TEST_VAR}/b') == '/a/xy z/b', 'expands ${NAME}')
    call check(ncout_expand_env('/a/$NCOUT_TEST_VAR/b') == '/a/xy z/b', 'expands $NAME')
    call check(ncout_expand_env('/a/\${NCOUT_TEST_VAR}') == '/a/xy z', 'drops a backslash before $')
    call check(ncout_expand_env('/a/$/b$') == '/a/$/b$', 'keeps a $ not followed by a name')
    call check(ncout_expand_env('/plain/path') == '/plain/path', 'leaves a path without variables unchanged')
    call check(ncout_expand_env('') == '', 'empty string')
  end subroutine test_util

  !> Noleap date arithmetic and the rule that assigns records to monthly files.
  subroutine test_dates()
    implicit none

    real(real64), parameter :: dt_days = 1800.0_real64 / 86400.0_real64 ! 30-minute step
    real(real64), parameter :: half = 0.5_real64 * dt_days
    integer, dimension(3), parameter :: ref = [2003, 1, 1]

    call check(all(ncout_noleap_date(ref, 0.0_real64, 31.0_real64) == [2003, 2, 1]), 'noleap: 31 days after 1 Jan')
    call check(all(ncout_noleap_date(ref, 0.0_real64, 31.0_real64 - dt_days) == [2003, 1, 31]), &
               'noleap: one step before 1 Feb')
    call check(all(ncout_noleap_date(ref, 0.0_real64, 59.0_real64) == [2003, 3, 1]), &
               'noleap: February has 28 days')
    call check(all(ncout_noleap_date(ref, 0.0_real64, 365.0_real64) == [2004, 1, 1]), 'noleap: one year')
    call check(all(ncout_noleap_date(ref, 0.0_real64, -0.5_real64) == [2002, 12, 31]), 'noleap: negative days')
    call check(all(ncout_noleap_date([2003, 1, 31], 43200.0_real64, 0.5_real64) == [2003, 2, 1]), &
               'noleap: reference at noon')
    call check(all(ncout_noleap_date(ref, 0.0_real64, real(1488 * 1800, real64) / 86400.0_real64) == [2003, 2, 1]), &
               'noleap: instant computed from steps lands on midnight')
    call check(all(ncout_noleap_date([1, 1, 1], 0.0_real64, 365.0_real64 * 2002.0_real64) == [2003, 1, 1]), &
               'noleap: long spans')

    call check(all(ncout_file_month(ref, 0.0_real64, 31.0_real64, half) == [2003, 1]), &
               'file month: 00Z on 1 Feb closes January')
    call check(all(ncout_file_month(ref, 0.0_real64, 31.0_real64 + dt_days, half) == [2003, 2]), &
               'file month: the next step opens February')
    call check(all(ncout_file_month(ref, 0.0_real64, 0.0_real64, half, at_run_start=.true.) == [2003, 1]), &
               'file month: step 0 of a run opens its own month')
    call check(all(ncout_file_month(ref, 0.0_real64, 0.0_real64, half) == [2002, 12]), &
               'file month: without at_run_start, 00Z on 1 Jan closes December')
    call check(all(ncout_file_month(ref, 0.0_real64, 31.0_real64, half, [30.0_real64, 31.0_real64]) == [2003, 1]), &
               'file month: a daily interval ending 1 Feb is January')
    call check(all(ncout_file_month(ref, 0.0_real64, 32.0_real64, half, [31.0_real64, 32.0_real64]) == [2003, 2]), &
               'file month: the first daily interval of February')
    call check(all(ncout_file_month(ref, 0.0_real64, 59.0_real64, half, [31.0_real64, 59.0_real64]) == [2003, 2]), &
               'file month: a monthly interval is its own month')
  end subroutine test_dates

  !> Folding, constant preservation, agreement with the brute-force formula, linearity.
  subroutine test_fold_and_apply()
    implicit none

    type(regrid_weights_t) :: w
    integer :: n_uncovered, k
    real(real64), dimension(nip, njp) :: f, f2
    real(real64), dimension(nlon, nlat) :: out, expected, out2, out_sum
    real(real32), dimension(nip, njp) :: f32
    real(real32), dimension(nlon, nlat) :: out32
    real(real32), dimension(nip, njp, 3) :: f3d
    real(real32), dimension(nlon, nlat, 3) :: out3d

    call regrid_weights_fold_yinyang(w, nip, njp, [nlon, nlat], yin_w, yin_idx, yang_w, yang_idx, goddard, &
                                     n_uncovered)
    call check(n_uncovered == 0, 'all destination cells are covered')
    call check(regrid_weights_n_uncovered(w) == 0, 'no destination row is empty')
    call check(w%n_src == nip * njp .and. w%n_dst == nlon * nlat, 'matrix dimensions')
    call check(regrid_weights_row_sum_error(w) < 1.0e-14_real64, 'rows sum to one')
    call check(maxval(abs(w%goddard_corr_dst - 1.0_real64)) > 0.01_real64, &
               'the synthetic Goddard correction differs from one (non-trivial test)')

    ! Constant field
    f = 3.5_real64
    call regrid_apply(w, f, out)
    call check(maxval(abs(out - 3.5_real64)) < 1.0e-13_real64, 'a constant field is preserved')

    ! Brute-force formula
    call test_field(f)
    call brute_force(f, expected)
    call regrid_apply(w, f, out)
    call check(maxval(abs(out - expected)) < 1.0e-13_real64, 'apply matches the brute-force formula (real64)')

    f32 = real(f, real32)
    call regrid_apply(w, f32, out32)
    call check(maxval(abs(real(out32, real64) - expected)) < 1.0e-5_real64 * maxval(abs(expected)), &
               'apply matches the brute-force formula (real32)')

    ! Linearity
    f2 = cos(f)
    call regrid_apply(w, f2, out2)
    call regrid_apply(w, 2.0_real64 * f - 3.0_real64 * f2, out_sum)
    call check(maxval(abs(out_sum - (2.0_real64 * out - 3.0_real64 * out2))) < 1.0e-12_real64, 'apply is linear')

    ! 3-D apply equals plane-by-plane apply
    do k = 1, 3
      f3d(:, :, k) = real(f * k, real32)
    end do
    call regrid_apply(w, f3d, out3d)
    do k = 1, 3
      call regrid_apply(w, f3d(:, :, k), out32)
      call check(all(out3d(:, :, k) == out32), '3-D apply equals 2-D apply on each level')
    end do
  end subroutine test_fold_and_apply

  !> Destination cells that no panel covers get the fill value.
  subroutine test_uncovered()
    implicit none

    type(regrid_weights_t) :: w
    integer :: n_uncovered, k, n
    real(real64), dimension(:), allocatable :: w_cut
    integer(int32), dimension(:,:), allocatable :: idx_cut
    real(real32), dimension(nip, njp) :: f
    real(real32), dimension(nlon, nlat) :: out
    logical, dimension(size(yang_w)) :: keep

    ! Drop the Yang weights into the last destination column (330-360 degrees)
    do k = 1, size(yang_w)
      keep(k) = mod(yang_idx(2, k) - 1, nlon) + 1 /= nlon
    end do
    n = count(keep)
    allocate(w_cut(n), idx_cut(2, n))
    w_cut = pack(yang_w, keep)
    idx_cut(1, :) = pack(yang_idx(1, :), keep)
    idx_cut(2, :) = pack(yang_idx(2, :), keep)

    call regrid_weights_fold_yinyang(w, nip, njp, [nlon, nlat], yin_w, yin_idx, w_cut, idx_cut, goddard, &
                                     n_uncovered)
    call check(n_uncovered == nlat, 'uncovered destination cells are counted')
    call check(regrid_weights_n_uncovered(w) == nlat, 'uncovered destination rows are empty')
    f = 1.0_real32
    call regrid_apply(w, f, out)
    call check(all(out(nlon, :) == NCOUT_FILL_VALUE), 'uncovered cells get the default fill value')
    call check(all(abs(out(1:nlon-1, :) - 1.0_real32) < 1.0e-6_real32), 'covered cells keep the constant')
    call regrid_apply(w, f, out, -999.0_real32)
    call check(all(out(nlon, :) == -999.0_real32), 'uncovered cells get a caller-supplied fill value')
  end subroutine test_uncovered

  !> Wind rotation by known angles.
  subroutine test_rotation()
    implicit none

    type(regrid_weights_t) :: w
    integer :: n_uncovered, ii, jj
    real(real64), dimension(nip, njp) :: angle, r11, r12, r21, r22
    real(real32), dimension(nip, njp) :: u, v, u0, v0
    real(real32), dimension(nip, njp, 2) :: u3, v3

    call regrid_weights_fold_yinyang(w, nip, njp, [nlon, nlat], yin_w, yin_idx, yang_w, yang_idx, goddard, &
                                     n_uncovered)
    do jj = 1, njp
      do ii = 1, nip
        angle(ii, jj) = 0.1_real64 * (ii + 3 * jj)
        u0(ii, jj) = real(ii, real32)
        v0(ii, jj) = real(-jj, real32)
      end do
    end do

    ! Identity
    r11 = 1.0_real64
    r12 = 0.0_real64
    r21 = 0.0_real64
    r22 = 1.0_real64
    call regrid_weights_set_wind_rotation(w, r11, r12, r21, r22)
    u = u0
    v = v0
    call regrid_rotate_winds(w, u, v)
    call check(all(u == u0) .and. all(v == v0), 'identity rotation leaves winds unchanged')

    ! Rotation by angle: u' = cos(a) u - sin(a) v, v' = sin(a) u + cos(a) v
    r11 = cos(angle)
    r12 = -sin(angle)
    r21 = sin(angle)
    r22 = cos(angle)
    call regrid_weights_set_wind_rotation(w, r11, r12, r21, r22)
    u = u0
    v = v0
    call regrid_rotate_winds(w, u, v)
    call check(maxval(abs(real(u, real64) - (cos(angle) * u0 - sin(angle) * v0))) < 1.0e-5_real64 .and. &
               maxval(abs(real(v, real64) - (sin(angle) * u0 + cos(angle) * v0))) < 1.0e-5_real64, &
               'rotation by known angles')
    call check(maxval(abs(sqrt(real(u, real64)**2 + real(v, real64)**2) - &
                          sqrt(real(u0, real64)**2 + real(v0, real64)**2))) < 1.0e-4_real64, &
               'rotation preserves wind speed')

    ! 3-D rotation equals 2-D rotation on each level
    u3(:, :, 1) = u0
    u3(:, :, 2) = 2.0_real32 * u0
    v3(:, :, 1) = v0
    v3(:, :, 2) = 2.0_real32 * v0
    call regrid_rotate_winds(w, u3, v3)
    call check(all(u3(:, :, 1) == u) .and. all(v3(:, :, 1) == v), '3-D rotation equals 2-D rotation')
  end subroutine test_rotation

  !> Write, read back and compare a weights object with all optional metadata.
  subroutine test_round_trip()
    implicit none

    type(regrid_weights_t) :: w, r
    integer :: n_uncovered, ii, jj
    real(real64), dimension(nip, njp) :: src_lon, src_lat, rot
    real(real64), dimension(nlon, nlat) :: dst_lon, dst_lat, area
    real(real64), dimension(nlon + 1, nlat + 1) :: vlon, vlat
    real(real64), dimension(nip, njp) :: f
    real(real64), dimension(nlon, nlat) :: out_w, out_r
    real(real64) :: west, east

    call regrid_weights_fold_yinyang(w, nip, njp, [nlon, nlat], yin_w, yin_idx, yang_w, yang_idx, goddard, &
                                     n_uncovered)
    do jj = 1, njp
      do ii = 1, nip
        call source_cell_lon(1 + (jj - 1) / njpo2, ii, west, east)
        src_lon(ii, jj) = 0.5_real64 * (west + east)
        src_lat(ii, jj) = -90.0_real64 + (mod(jj - 1, njpo2) + 0.5_real64) * dlat
        rot(ii, jj) = 0.01_real64 * ii * jj
      end do
    end do
    call make_dst_grid(dst_lon, dst_lat, vlon, vlat, area)
    call regrid_weights_set_src_coords(w, src_lon, src_lat)
    call regrid_weights_set_dst_grid(w, dst_lon, dst_lat, vlon, vlat, area)
    call regrid_weights_set_wind_rotation(w, cos(rot), -sin(rot), sin(rot), cos(rot))

    call regrid_weights_write(w, 'test_weights.nc', ['source_file'], ['synthetic'])
    call regrid_weights_read(r, 'test_weights.nc')

    call check(all(r%src_dims == w%src_dims) .and. all(r%dst_dims == w%dst_dims), 'round trip: grid shapes')
    call check(r%n_s == w%n_s, 'round trip: number of weights')
    call check(all(r%row_start == w%row_start), 'round trip: row pointers')
    call check(all(r%col == w%col), 'round trip: source indices')
    call check(all(r%s == w%s), 'round trip: weights are bit-identical')
    call check(all(r%src_lon == w%src_lon) .and. all(r%src_lat == w%src_lat), 'round trip: source coordinates')
    call check(all(r%dst_lon == w%dst_lon) .and. all(r%dst_lat == w%dst_lat), 'round trip: destination coordinates')
    call check(all(r%dst_corner_lon == w%dst_corner_lon) .and. all(r%dst_corner_lat == w%dst_corner_lat), &
               'round trip: destination corners')
    call check(all(r%dst_area == w%dst_area), 'round trip: destination areas')
    call check(all(r%goddard_src == w%goddard_src), 'round trip: Goddard weights')
    call check(all(r%goddard_corr_dst == w%goddard_corr_dst), 'round trip: Goddard correction')
    call check(all(r%rot11 == w%rot11) .and. all(r%rot12 == w%rot12) .and. &
               all(r%rot21 == w%rot21) .and. all(r%rot22 == w%rot22), 'round trip: wind rotation')

    call test_field(f)
    call regrid_apply(w, f, out_w)
    call regrid_apply(r, f, out_r)
    call check(all(out_w == out_r), 'round trip: identical regridding results')

    call regrid_weights_free(r)
    call check(.not. allocated(r%s) .and. r%n_s == 0, 'free releases the weights')
  end subroutine test_round_trip

  !> Destination grid of the synthetic case: centres, vertices and areas.
  subroutine make_dst_grid(lon, lat, vlon, vlat, area)
    implicit none

    real(real64), dimension(nlon, nlat),         intent(out) :: lon  !< Centre longitudes
    real(real64), dimension(nlon, nlat),         intent(out) :: lat  !< Centre latitudes
    real(real64), dimension(nlon + 1, nlat + 1), intent(out) :: vlon !< Vertex longitudes
    real(real64), dimension(nlon + 1, nlat + 1), intent(out) :: vlat !< Vertex latitudes
    real(real64), dimension(nlon, nlat),         intent(out) :: area !< Cell areas (unit sphere)

    integer :: i, j

    do j = 1, nlat + 1
      do i = 1, nlon + 1
        vlon(i, j) = (i - 1) * dlon_dst
        vlat(i, j) = -90.0_real64 + (j - 1) * dlat
      end do
    end do
    do j = 1, nlat
      do i = 1, nlon
        lon(i, j) = (i - 0.5_real64) * dlon_dst
        lat(i, j) = -90.0_real64 + (j - 0.5_real64) * dlat
        area(i, j) = dlon_dst * pi / 180.0_real64 * (sin(vlat(i, j + 1) * pi / 180.0_real64) - &
                                                     sin(vlat(i, j) * pi / 180.0_real64))
      end do
    end do
  end subroutine make_dst_grid

  !> 1-D axes and CF bounds of the destination grid.
  subroutine test_dst_axes()
    implicit none

    type(regrid_weights_t) :: w
    integer :: n_uncovered
    real(real64), dimension(nlon, nlat) :: lon, lat, area
    real(real64), dimension(nlon + 1, nlat + 1) :: vlon, vlat
    real(real64), dimension(:),   allocatable :: lon1d, lat1d
    real(real64), dimension(:,:), allocatable :: lon_bnds, lat_bnds

    call regrid_weights_fold_yinyang(w, nip, njp, [nlon, nlat], yin_w, yin_idx, yang_w, yang_idx, goddard, &
                                     n_uncovered)
    call make_dst_grid(lon, lat, vlon, vlat, area)
    ! A western vertex reported as 360 instead of 0 (as a grid library may) must still give
    ! bounds next to the cell centre
    vlon(1, :) = 360.0_real64
    call regrid_weights_set_dst_grid(w, lon, lat, vlon, vlat)
    call regrid_weights_dst_axes(w, lon1d, lat1d, lon_bnds, lat_bnds)
    call check(all(abs(lon1d - lon(:, 1)) < 1.0e-12_real64), 'axes: longitudes')
    call check(all(abs(lat1d - lat(1, :)) < 1.0e-12_real64), 'axes: latitudes')
    call check(abs(lon_bnds(1, 1)) < 1.0e-12_real64 .and. abs(lon_bnds(2, 1) - dlon_dst) < 1.0e-12_real64, &
               'axes: first longitude bounds are wrapped next to the centre')
    call check(abs(lon_bnds(2, nlon) - 360.0_real64) < 1.0e-12_real64, 'axes: last longitude bound')
    call check(abs(lat_bnds(1, 1) + 90.0_real64) < 1.0e-12_real64 .and. &
               abs(lat_bnds(2, nlat) - 90.0_real64) < 1.0e-12_real64, 'axes: latitude bounds reach the poles')
    call check(all(abs(lat_bnds(2, 1:nlat-1) - lat_bnds(1, 2:nlat)) < 1.0e-12_real64), 'axes: latitude bounds touch')
  end subroutine test_dst_axes

  !> A lat-lon file with a hybrid vertical axis and time bounds, read back.
  subroutine test_writer_latlon()
    implicit none

    type(ncout_file_t) :: file
    type(ncout_grid_t) :: grid
    type(ncout_axis_t) :: axis
    type(ncout_var_meta_t) :: var
    type(ncout_options_t) :: options
    real(real64), dimension(nlon) :: lon
    real(real64), dimension(nlat) :: lat
    real(real64), dimension(2, nlon) :: lon_bnds
    real(real64), dimension(2, nlat) :: lat_bnds
    real(real32), dimension(nlon, nlat, 3) :: data, back
    real(real64), dimension(2) :: times
    real(real64), dimension(2, 2) :: tb
    integer :: i, ncid, varid, ndims, status, deflate_level, nrec, dimid
    integer, dimension(5) :: dimids, chunks
    logical :: shuffle, contiguous
    character(len=64) :: text
    character(len=:), allocatable :: path
    real(real32) :: fill

    do i = 1, nlon
      lon(i) = (i - 0.5_real64) * dlon_dst
      lon_bnds(:, i) = [(i - 1) * dlon_dst, i * dlon_dst]
    end do
    do i = 1, nlat
      lat(i) = -90.0_real64 + (i - 0.5_real64) * dlat
      lat_bnds(:, i) = [lat(i) - 0.5_real64 * dlat, lat(i) + 0.5_real64 * dlat]
    end do
    grid = ncout_make_grid_latlon(lon, lat, lon_bnds, lat_bnds)

    axis%name = 'alevel'
    axis%long_name = 'hybrid level at layer midpoints'
    axis%units = '1'
    axis%positive = 'down'
    axis%values = [0.1_real64, 0.5_real64, 0.9_real64]
    axis%bounds = reshape([0.0_real64, 0.3_real64, 0.3_real64, 0.7_real64, 0.7_real64, 1.0_real64], [2, 3])
    axis%ap = [1000.0_real64, 500.0_real64, 0.0_real64]
    axis%b = [0.0_real64, 0.5_real64, 1.0_real64]

    var%name = 'TT'
    var%long_name = 'air temperature'
    var%units = 'K'
    var%standard_name = 'air_temperature'
    var%operation = NCOUT_OP_MEAN
    options%time_units = 'days since 1850-01-01 00:00:00'
    options%deflate_level = 1

    path = ncout_file_name('unittest', '1d', [1850, 1, 1], [1850, 1, 2], 'TT', .false., 'mean', .false.)
    call ncout_file_create(file, path, var, grid, options, axis, ['title'], ['canam_ncout unit test'])
    do i = 1, 3
      data(:, :, i) = 200.0_real32 + i
    end do
    data(1, 1, 1) = NCOUT_FILL_VALUE
    call ncout_write_record(file, 0.5_real64, data, [0.0_real64, 1.0_real64])
    call ncout_write_record(file, 1.5_real64, data + 1.0_real32, [1.0_real64, 2.0_real64])
    call ncout_file_close(file)
    call check(file%ncid < 0, 'writer: file closed')

    ! Read back
    call ncout_check(nf90_open(path, nf90_nowrite, ncid), 'open ' // path)
    call ncout_check(nf90_inq_varid(ncid, 'TT', varid), 'TT')
    call ncout_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids, contiguous=contiguous, &
                                           chunksizes=chunks, deflate_level=deflate_level, shuffle=shuffle), &
                     'inquire TT')
    call check(ndims == 4, 'writer: TT is (lon, lat, alevel, time)')
    call check(.not. contiguous .and. all(chunks(1:4) == [nlon, nlat, 1, 1]), &
               'writer: one horizontal plane per chunk')
    call check(deflate_level == 1 .and. shuffle, 'writer: deflate and shuffle')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(1), name=text), 'dim 1')
    call check(trim(text) == 'lon', 'writer: first dimension is lon')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(3), name=text), 'dim 3')
    call check(trim(text) == 'alevel', 'writer: third dimension is alevel')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(4), name=text, len=nrec), 'dim 4')
    call check(trim(text) == 'time' .and. nrec == 2, 'writer: two time records')
    status = nf90_inquire(ncid, unlimiteddimid=dimid)
    call check(dimid == dimids(4), 'writer: time is the unlimited dimension')

    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 2], count=[nlon, nlat, 3, 1]), 'read TT')
    call check(all(back(2:, :, :) == data(2:, :, :) + 1.0_real32), 'writer: second record read back')
    call ncout_check(nf90_get_att(ncid, varid, '_FillValue', fill), '_FillValue')
    call check(fill == NCOUT_FILL_VALUE, 'writer: _FillValue')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'cell_methods', text), 'cell_methods')
    call check(trim(text) == 'time: mean', 'writer: cell_methods')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'standard_name', text), 'standard_name')
    call check(trim(text) == 'air_temperature', 'writer: standard_name')
    text = ''
    call ncout_check(nf90_get_att(ncid, nf90_global, 'Conventions', text), 'Conventions')
    call check(trim(text) == 'CF-1.8', 'writer: Conventions')
    text = ''
    call ncout_check(nf90_get_att(ncid, nf90_global, 'title', text), 'title')
    call check(trim(text) == 'canam_ncout unit test', 'writer: extra global attribute')

    call ncout_check(nf90_inq_varid(ncid, 'time', varid), 'time')
    call ncout_check(nf90_get_var(ncid, varid, times), 'read time')
    call check(all(times == [0.5_real64, 1.5_real64]), 'writer: time values')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'calendar', text), 'calendar')
    call check(trim(text) == 'noleap', 'writer: noleap calendar')
    call ncout_check(nf90_inq_varid(ncid, 'time_bnds', varid), 'time_bnds')
    call ncout_check(nf90_get_var(ncid, varid, tb), 'read time_bnds')
    call check(all(tb == reshape([0.0_real64, 1.0_real64, 1.0_real64, 2.0_real64], [2, 2])), 'writer: time bounds')

    call check(nf90_inq_varid(ncid, 'lon_bnds', varid) == nf90_noerr, 'writer: lon_bnds present')
    call ncout_check(nf90_inquire_variable(ncid, varid, dimids=dimids), 'inquire lon_bnds')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(1), name=text), 'lon_bnds dim 1')
    call check(trim(text) == 'bnds', 'writer: CF bounds dimension comes last in C order')
    call check(nf90_inq_varid(ncid, 'alevel_bnds', varid) == nf90_noerr, 'writer: level bounds present')
    call check(nf90_inq_varid(ncid, 'ap', varid) == nf90_noerr, 'writer: ap present')
    call check(nf90_inq_varid(ncid, 'b', varid) == nf90_noerr, 'writer: b present')
    call ncout_check(nf90_close(ncid), 'close ' // path)
  end subroutine test_writer_latlon

  !> A native Yin-Yang file of instantaneous values (no time bounds), read back.
  subroutine test_writer_yinyang()
    implicit none

    type(ncout_file_t) :: file
    type(ncout_grid_t) :: grid
    type(ncout_var_meta_t) :: var
    type(ncout_options_t) :: options
    type(ncout_axis_t) :: axis
    real(real64), dimension(nip, njp) :: lon, lat
    real(real32), dimension(nip, njp) :: data
    real(real32), dimension(nip, njpo2, 2) :: back
    real(real32), dimension(nip, njp, 2) :: data3
    integer :: ii, jj, ncid, varid, ndims, status
    integer, dimension(5) :: dimids
    character(len=64) :: text
    character(len=NCOUT_SHORT_LEN), dimension(2) :: labels
    real(real64) :: west, east

    do jj = 1, njp
      do ii = 1, nip
        call source_cell_lon(1 + (jj - 1) / njpo2, ii, west, east)
        lon(ii, jj) = 0.5_real64 * (west + east)
        lat(ii, jj) = -90.0_real64 + (mod(jj - 1, njpo2) + 0.5_real64) * dlat
        data(ii, jj) = real(ii + 100 * jj, real32)
      end do
    end do
    grid = ncout_make_grid_yinyang(lon, lat)
    var%name = 'PN'
    var%long_name = 'sea level pressure'
    var%units = 'Pa'
    var%operation = NCOUT_OP_INST
    options%time_units = 'hours since 1850-01-01 00:00:00'

    call ncout_file_create(file, 'unittest_yy.nc', var, grid, options)
    call ncout_write_record(file, 3.0_real64, data)
    call ncout_file_sync(file)
    call ncout_file_close(file)

    call ncout_check(nf90_open('unittest_yy.nc', nf90_nowrite, ncid), 'open unittest_yy.nc')
    call ncout_check(nf90_inq_varid(ncid, 'PN', varid), 'PN')
    call ncout_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), 'inquire PN')
    call check(ndims == 4, 'writer YY: PN is (x, y, panel, time)')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(3), name=text), 'dim 3')
    call check(trim(text) == 'panel', 'writer YY: third dimension is panel')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 1], count=[nip, njpo2, 2, 1]), 'read PN')
    call check(all(back(:, :, 1) == data(:, 1:njpo2)), 'writer YY: Yin panel = rows 1..njp/2')
    call check(all(back(:, :, 2) == data(:, njpo2+1:njp)), 'writer YY: Yang panel = rows njp/2+1..njp')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'coordinates', text), 'coordinates')
    call check(trim(text) == 'lon lat', 'writer YY: auxiliary coordinates')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'cell_methods', text), 'cell_methods')
    call check(trim(text) == 'time: point', 'writer YY: cell_methods of instantaneous values')
    status = nf90_inq_varid(ncid, 'time_bnds', varid)
    call check(status /= nf90_noerr, 'writer YY: no time bounds for instantaneous values')
    call ncout_check(nf90_close(ncid), 'close unittest_yy.nc')

    ! Category axis with labels, on the Yin-Yang grid
    axis%name = 'pft'
    axis%long_name = 'plant functional type'
    axis%is_vertical = .false.
    axis%values = [1.0_real64, 2.0_real64]
    labels = [character(len=NCOUT_SHORT_LEN) :: 'Needleleaf evergreen trees', 'C3 crops']
    axis%labels = labels
    var%name = 'FCAN'
    var%operation = NCOUT_OP_MEAN
    options%time_bounds = .false.
    call ncout_file_create(file, 'unittest_yy_pft.nc', var, grid, options, axis)
    data3(:, :, 1) = data
    data3(:, :, 2) = -data
    call ncout_write_record(file, 1.0_real64, data3)
    call ncout_file_close(file)

    call ncout_check(nf90_open('unittest_yy_pft.nc', nf90_nowrite, ncid), 'open unittest_yy_pft.nc')
    call ncout_check(nf90_inq_varid(ncid, 'pft_label', varid), 'pft_label')
    labels = ''
    call ncout_check(nf90_get_var(ncid, varid, labels), 'read pft_label')
    call check(trim(labels(2)) == 'C3 crops', 'writer: category labels')
    call ncout_check(nf90_inq_varid(ncid, 'FCAN', varid), 'FCAN')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 2, 1], count=[nip, njpo2, 2, 1, 1]), &
                     'read FCAN')
    call check(all(back(:, :, 2) == -data(:, njpo2+1:njp)), 'writer YY: second category, Yang panel')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'coordinates', text), 'coordinates')
    call check(trim(text) == 'lon lat pft_label', 'writer YY: label coordinate listed')
    call ncout_check(nf90_close(ncid), 'close unittest_yy_pft.nc')
  end subroutine test_writer_yinyang

  !> Synthetic Yin-Yang geometry in GEM 'U'-grid layout: centres, corners, areas, weights.
  subroutine make_yy_geometry(lon, lat, lon_v, lat_v, area, weight)
    implicit none

    real(real64), dimension(nip, njp),    intent(out) :: lon, lat     !< Cell centres
    real(real64), dimension(4, nip, njp), intent(out) :: lon_v, lat_v !< Cell corners
    real(real64), dimension(nip, njp),    intent(out) :: area         !< Cell areas (m2)
    real(real64), dimension(nip, njp),    intent(out) :: weight       !< Overlap weights

    real(real64), parameter :: radius = 6371229.0_real64
    real(real64) :: west, east, south, north
    integer :: ii, jj

    do jj = 1, njp
      do ii = 1, nip
        call source_cell_lon(1 + (jj - 1) / njpo2, ii, west, east)
        south = -90.0_real64 + mod(jj - 1, njpo2) * dlat
        north = south + dlat
        lon(ii, jj) = 0.5_real64 * (west + east)
        lat(ii, jj) = 0.5_real64 * (south + north)
        lon_v(:, ii, jj) = [west, east, east, west]
        lat_v(:, ii, jj) = [south, south, north, north]
        area(ii, jj) = radius**2 * (east - west) * pi / 180.0_real64 * &
                       (sin(north * pi / 180.0_real64) - sin(south * pi / 180.0_real64))
        ! Overlap (cells 7-12 on both panels) shared half and half, as a partition of unity
        if (ii >= 7) then
          weight(ii, jj) = 0.5_real64
        else
          weight(ii, jj) = 1.0_real64
        end if
      end do
    end do
  end subroutine make_yy_geometry

  !> Yin-Yang file with corners, cell areas and overlap weights, written one level at a time.
  subroutine test_writer_geometry_and_planes()
    implicit none

    type(ncout_file_t) :: file
    type(ncout_grid_t) :: grid
    type(ncout_var_meta_t) :: var
    type(ncout_options_t) :: options
    type(ncout_axis_t) :: axis
    real(real64), dimension(nip, njp) :: lon, lat, area, weight
    real(real64), dimension(4, nip, njp) :: lon_v, lat_v
    real(real64), dimension(4, nip, njpo2, 2) :: back_v
    real(real64), dimension(nip, njpo2, 2) :: back_d
    real(real32), dimension(nip, njp) :: plane
    real(real32), dimension(nip, njpo2, 2) :: back
    real(real64), dimension(3) :: times
    real(real64) :: height
    integer :: ncid, varid, ndims, k, nrec, dimid
    integer, dimension(5) :: dimids
    character(len=64) :: text
    character(len=NCOUT_LONG_LEN) :: long_text
    logical :: started
    logical, dimension(8) :: starts

    call make_yy_geometry(lon, lat, lon_v, lat_v, area, weight)
    grid = ncout_make_grid_yinyang(lon, lat)
    call ncout_grid_set_vertices(grid, lon_v, lat_v)
    call ncout_grid_set_cell_area(grid, area)
    call ncout_grid_set_overlap_weight(grid, weight)

    axis%name = 'alevel'
    axis%long_name = 'hybrid level'
    axis%units = '1'
    axis%positive = 'down'
    axis%values = [0.1_real64, 0.5_real64, 1.0_real64]
    var%name = 'TT'
    var%units = 'K'
    var%operation = NCOUT_OP_INST
    options%time_units = 'days since 2003-01-01 00:00:00'

    ! Record 1: levels in the order 3, 1, 2; record 2: levels 2 and 1 only (incomplete);
    ! record 3: all levels. The value of a plane encodes its record and level.
    call ncout_file_create(file, 'unittest_yy_planes.nc', var, grid, options, axis)
    call write_test_plane(file, 0.25_real64, 3, starts(1))
    call write_test_plane(file, 0.25_real64, 1, starts(2))
    call write_test_plane(file, 0.25_real64, 2, starts(3))
    call check(ncout_record_is_complete(file), 'planes: record 1 complete')
    call write_test_plane(file, 0.50_real64, 2, starts(4))
    call write_test_plane(file, 0.50_real64, 1, starts(5))
    call check(.not. ncout_record_is_complete(file), 'planes: record 2 incomplete')
    call write_test_plane(file, 0.75_real64, 1, starts(6))
    call write_test_plane(file, 0.75_real64, 2, starts(7))
    call write_test_plane(file, 0.75_real64, 3, starts(8))
    call check(file%nrec == 3, 'planes: three records')
    call check(all(starts(1:8) .eqv. [.true., .false., .false., .true., .false., .true., .false., .false.]), &
               'planes: new_record set by the first plane of each record')
    call ncout_file_close(file)
    call check(file%nincomplete == 1, 'planes: one incomplete record counted')

    call ncout_check(nf90_open('unittest_yy_planes.nc', nf90_nowrite, ncid), 'open unittest_yy_planes.nc')
    call ncout_check(nf90_inquire_dimension(ncid, find_dim(ncid, 'time'), len=nrec), 'time length')
    call check(nrec == 3, 'planes: three records on disk')
    call ncout_check(nf90_inq_varid(ncid, 'time', varid), 'time')
    call ncout_check(nf90_get_var(ncid, varid, times), 'read time')
    call check(all(times == [0.25_real64, 0.50_real64, 0.75_real64]), 'planes: time values')
    call ncout_check(nf90_inq_varid(ncid, 'TT', varid), 'TT')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 3, 1], count=[nip, njpo2, 2, 1, 1]), &
                     'read TT')
    call check(all(back(:, :, 1) == expected(1, 3, 1)) .and. all(back(:, :, 2) == expected(1, 3, 2)), &
               'planes: record 1, level 3 (written first)')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 1, 2], count=[nip, njpo2, 2, 1, 1]), &
                     'read TT')
    call check(all(back(:, :, 2) == expected(2, 1, 2)), 'planes: record 2, level 1')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 3, 2], count=[nip, njpo2, 2, 1, 1]), &
                     'read TT')
    call check(all(back == NCOUT_FILL_VALUE), 'planes: missing level is _FillValue')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 2, 3], count=[nip, njpo2, 2, 1, 1]), &
                     'read TT')
    call check(all(back(:, :, 1) == expected(3, 2, 1)), 'planes: record 3, level 2')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'cell_measures', text), 'cell_measures')
    call check(trim(text) == 'area: cell_area', 'geometry: cell_measures')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'ancillary_variables', text), 'ancillary_variables')
    call check(trim(text) == 'yy_weight', 'geometry: overlap weight named by ancillary_variables')

    call ncout_check(nf90_inq_varid(ncid, 'lon', varid), 'lon')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'bounds', text), 'lon bounds')
    call check(trim(text) == 'lon_vertices', 'geometry: lon names its corners')
    call ncout_check(nf90_inq_varid(ncid, 'lat_vertices', varid), 'lat_vertices')
    call ncout_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), 'inquire lat_vertices')
    call check(ndims == 4, 'geometry: corners have four dimensions')
    call ncout_check(nf90_inquire_dimension(ncid, dimids(1), name=text, len=k), 'corner dimension')
    call check(trim(text) == 'nv' .and. k == 4, 'geometry: corner dimension nv = 4 varies fastest')
    call ncout_check(nf90_get_var(ncid, varid, back_v), 'read lat_vertices')
    call check(all(back_v == reshape(lat_v, [4, nip, njpo2, 2])), 'geometry: corner latitudes')
    call ncout_check(nf90_inq_varid(ncid, 'lon_vertices', varid), 'lon_vertices')
    call ncout_check(nf90_get_var(ncid, varid, back_v), 'read lon_vertices')
    call check(all(back_v(:, :, :, 2) == reshape(lon_v(:, :, njpo2+1:njp), [4, nip, njpo2])), &
               'geometry: Yang corner longitudes')
    call ncout_check(nf90_inq_varid(ncid, 'cell_area', varid), 'cell_area')
    call ncout_check(nf90_get_var(ncid, varid, back_d), 'read cell_area')
    call check(all(back_d == reshape(area, [nip, njpo2, 2])), 'geometry: cell areas')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'standard_name', text), 'cell_area standard_name')
    call check(trim(text) == 'cell_area', 'geometry: cell_area standard_name')
    call ncout_check(nf90_inq_varid(ncid, 'yy_weight', varid), 'yy_weight')
    call ncout_check(nf90_get_var(ncid, varid, back_d), 'read yy_weight')
    call check(all(back_d == reshape(weight, [nip, njpo2, 2])), 'geometry: overlap weights')
    call check(abs(sum(back_d * reshape(area, [nip, njpo2, 2])) - 4.0_real64 * pi * 6371229.0_real64**2) < &
               1.0e-9_real64 * 4.0_real64 * pi * 6371229.0_real64**2, &
               'geometry: weighted areas add up to the sphere (overlap counted once)')
    call ncout_check(nf90_close(ncid), 'close unittest_yy_planes.nc')

    ! A field on one near-surface level, with extra attributes and time bounds
    var%name = 'TJ'
    var%operation = NCOUT_OP_MEAN
    var%height = 1.5_real64
    var%att_names = [character(len=NCOUT_SHORT_LEN) :: 'gem_name', 'comment']
    var%att_values = [character(len=NCOUT_LONG_LEN) :: 'TJ', 'screen-level temperature']
    options%time_bounds = .true.
    call ncout_file_create(file, 'unittest_yy_height.nc', var, grid, options)
    plane = 280.0_real32
    call ncout_write_plane(file, 1.0_real64, 1, plane, [0.0_real64, 1.0_real64], started)
    call check(started, 'height: the first plane starts a record')
    call ncout_write_plane(file, 2.0_real64, 1, plane + 1.0_real32, [1.0_real64, 2.0_real64])
    call ncout_file_close(file)
    call check(file%nincomplete == 0, 'height: no incomplete records')

    call ncout_check(nf90_open('unittest_yy_height.nc', nf90_nowrite, ncid), 'open unittest_yy_height.nc')
    call ncout_check(nf90_inq_varid(ncid, 'height', varid), 'height')
    call ncout_check(nf90_inquire_variable(ncid, varid, ndims=ndims), 'inquire height')
    call ncout_check(nf90_get_var(ncid, varid, height), 'read height')
    call check(ndims == 0 .and. height == 1.5_real64, 'height: scalar coordinate')
    call ncout_check(nf90_inq_varid(ncid, 'TJ', varid), 'TJ')
    text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'coordinates', text), 'TJ coordinates')
    call check(trim(text) == 'lon lat height', 'height: listed in coordinates')
    long_text = ''
    call ncout_check(nf90_get_att(ncid, varid, 'comment', long_text), 'TJ comment')
    call check(trim(long_text) == 'screen-level temperature', 'extra attributes written')
    call ncout_check(nf90_inquire_variable(ncid, varid, ndims=ndims), 'inquire TJ')
    call check(ndims == 4, 'height: field is (x, y, panel, time)')
    call ncout_check(nf90_get_var(ncid, varid, back, start=[1, 1, 1, 2], count=[nip, njpo2, 2, 1]), 'read TJ')
    call check(all(back == 281.0_real32), 'height: second record')
    status_ok: block
      integer :: status
      status = nf90_inq_dimid(ncid, 'nv', dimid)
      call check(status == nf90_noerr, 'height: file also carries the corners')
    end block status_ok
    call ncout_check(nf90_close(ncid), 'close unittest_yy_height.nc')

  end subroutine test_writer_geometry_and_planes

  !> Value of the test plane of record irec, level lev, panel ipan.
  real(real32) function expected(irec, lev, ipan)
    implicit none

    integer, intent(in) :: irec !< Record
    integer, intent(in) :: lev  !< Level
    integer, intent(in) :: ipan !< Panel

    expected = real(100 * irec + 10 * lev + ipan, real32)
  end function expected

  !> Write the test plane of one level at time (record = 4 * time).
  subroutine write_test_plane(file, time, lev, started)
    implicit none

    type(ncout_file_t), intent(inout) :: file    !< Open file
    real(real64),       intent(in)    :: time    !< Record time
    integer,            intent(in)    :: lev     !< Level
    logical,            intent(out)   :: started !< True if the plane started a record

    real(real32), dimension(nip, njp) :: plane
    integer :: irec

    irec = nint(time * 4.0_real64)
    plane(:, 1:njpo2) = expected(irec, lev, 1)
    plane(:, njpo2+1:njp) = expected(irec, lev, 2)
    call ncout_write_plane(file, time, lev, plane, new_record=started)
  end subroutine write_test_plane

  !> Cell areas on a lat-lon grid.
  subroutine test_writer_latlon_area()
    implicit none

    type(ncout_file_t) :: file
    type(ncout_grid_t) :: grid
    type(ncout_var_meta_t) :: var
    type(ncout_options_t) :: options
    real(real64), parameter :: radius = 6371229.0_real64
    real(real64), dimension(nlon) :: lon
    real(real64), dimension(nlat) :: lat
    real(real64), dimension(2, nlon) :: blon
    real(real64), dimension(2, nlat) :: blat
    real(real64), dimension(nlon, nlat) :: area, back
    real(real32), dimension(nlon, nlat) :: plane
    integer :: ncid, varid, i, j

    do i = 1, nlon
      blon(:, i) = [(i - 1) * dlon_dst, i * dlon_dst]
      lon(i) = 0.5_real64 * sum(blon(:, i))
    end do
    do j = 1, nlat
      blat(:, j) = [-90.0_real64 + (j - 1) * dlat, -90.0_real64 + j * dlat]
      lat(j) = 0.5_real64 * sum(blat(:, j))
    end do
    do j = 1, nlat
      do i = 1, nlon
        area(i, j) = radius**2 * dlon_dst * pi / 180.0_real64 * &
                     (sin(blat(2, j) * pi / 180.0_real64) - sin(blat(1, j) * pi / 180.0_real64))
      end do
    end do
    grid = ncout_make_grid_latlon(lon, lat, blon, blat)
    call ncout_grid_set_cell_area(grid, area)
    var%name = 'PR'
    var%operation = NCOUT_OP_INST
    call ncout_file_create(file, 'unittest_ll_area.nc', var, grid, options)
    plane = 1.0_real32
    call ncout_write_plane(file, 0.5_real64, 1, plane)
    call ncout_file_close(file)

    call ncout_check(nf90_open('unittest_ll_area.nc', nf90_nowrite, ncid), 'open unittest_ll_area.nc')
    call ncout_check(nf90_inq_varid(ncid, 'cell_area', varid), 'cell_area')
    call ncout_check(nf90_get_var(ncid, varid, back), 'read cell_area')
    call check(all(back == area), 'lat-lon: cell areas')
    call ncout_check(nf90_close(ncid), 'close unittest_ll_area.nc')
  end subroutine test_writer_latlon_area

  !> Id of a dimension by name.
  integer function find_dim(ncid, name)
    implicit none

    integer,          intent(in) :: ncid !< File id
    character(len=*), intent(in) :: name !< Dimension name

    call ncout_check(nf90_inq_dimid(ncid, name, find_dim), 'dimension ' // name)
  end function find_dim

end program test_canam_ncout
