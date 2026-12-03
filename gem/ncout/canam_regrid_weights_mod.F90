!> \file canam_regrid_weights_mod.F90
!> \brief Precomputed regridding weights: build, read, write and apply without ESMF.
!!
!! The converter (canam_fst2nc) regrids Yin-Yang output to a regular lat-lon grid as
!!
!!   out_i = ( sum_j w_ij g_j f_j ) / c_i ,   c_i = sum_j w_ij g_j
!!
!! where w are ESMF first-order conservative (FRACAREA-normalised) weights for each panel,
!! g is the Goddard overlap weight (GMSK) and the sum runs over both panels. This is one
!! sparse matrix S_ij = w_ij g_j / c_i from the full Yin-Yang array to the lat-lon grid.
!! This module stores S in compressed-row form and applies it with a plain sparse
!! matrix-vector product (no ESMF, no MPI). See
!! docs/source/development_plans/inline_netcdf_output.md, Phase 2.
!!
!! Index conventions (1-based, column-major, as in the weight file):
!!  - source:      col = i + (j-1)*nip, j = 1..njp, Yin panel rows 1..njp/2 and
!!                 Yang panel rows njp/2+1..njp (the layout of a GEM 'U'-grid record);
!!  - destination: row = i + (j-1)*nlon.
!!
!! The weight file follows the ESMF/SCRIP offline weight-file conventions (n_a, n_b, n_s,
!! col, row, S, ...) with CanAM additions (Goddard weights and wind-rotation coefficients).
!!
!! This module depends only on netCDF-Fortran.
module canam_regrid_weights_mod

  use, intrinsic :: iso_fortran_env, only: int32, real32, real64
  use netcdf
  use canam_ncout_util_mod, only: ncout_check, ncout_abort, NCOUT_FILL_VALUE

  implicit none

  private

  !> Version of the CanAM additions to the weight-file format.
  integer, parameter, public :: REGRID_WEIGHTS_FORMAT_VERSION = 1

  !> Sparse regridding matrix with optional grid metadata.
  type, public :: regrid_weights_t
    integer :: n_src = 0                       !< Number of source points (n_a)
    integer :: n_dst = 0                       !< Number of destination points (n_b)
    integer :: n_s = 0                         !< Number of stored weights
    integer, dimension(2) :: src_dims = 0      !< Source array shape, e.g. [nip, njp]
    integer, dimension(2) :: dst_dims = 0      !< Destination array shape, [nlon, nlat]
    !> Compressed-row storage: the weights of destination point i are
    !! s(row_start(i) : row_start(i+1)-1), applied to source points col(...).
    integer, dimension(:), allocatable :: row_start
    integer, dimension(:), allocatable :: col  !< Source index of each weight
    real(real64), dimension(:), allocatable :: s !< Weight values
    ! Optional metadata (allocated only when known)
    real(real64), dimension(:), allocatable :: src_lon          !< Source centre longitudes (degrees, n_src)
    real(real64), dimension(:), allocatable :: src_lat          !< Source centre latitudes (degrees, n_src)
    real(real64), dimension(:), allocatable :: dst_lon          !< Destination centre longitudes (degrees, n_dst)
    real(real64), dimension(:), allocatable :: dst_lat          !< Destination centre latitudes (degrees, n_dst)
    real(real64), dimension(:,:), allocatable :: dst_corner_lon !< Destination corner longitudes (4, n_dst)
    real(real64), dimension(:,:), allocatable :: dst_corner_lat !< Destination corner latitudes (4, n_dst)
    real(real64), dimension(:), allocatable :: dst_area         !< Destination cell areas (n_dst)
    real(real64), dimension(:), allocatable :: goddard_src      !< Goddard weight g (n_src)
    real(real64), dimension(:), allocatable :: goddard_corr_dst !< Goddard correction c (n_dst)
    real(real64), dimension(:), allocatable :: rot11            !< Wind rotation, u_geo = rot11*u + rot12*v
    real(real64), dimension(:), allocatable :: rot12            !< Wind rotation (see rot11)
    real(real64), dimension(:), allocatable :: rot21            !< Wind rotation, v_geo = rot21*u + rot22*v
    real(real64), dimension(:), allocatable :: rot22            !< Wind rotation (see rot21)
  end type regrid_weights_t

  public :: regrid_weights_from_triplets
  public :: regrid_weights_fold_yinyang
  public :: regrid_weights_set_src_coords
  public :: regrid_weights_set_dst_grid
  public :: regrid_weights_set_wind_rotation
  public :: regrid_weights_write
  public :: regrid_weights_read
  public :: regrid_weights_free
  public :: regrid_weights_row_sum_error
  public :: regrid_weights_n_uncovered
  public :: regrid_weights_dst_axes
  public :: regrid_apply
  public :: regrid_rotate_winds

  !> Apply the weights to a source field: dst = S * src, one horizontal plane at a time.
  interface regrid_apply
    module procedure :: regrid_apply_2d_r4
    module procedure :: regrid_apply_3d_r4
    module procedure :: regrid_apply_2d_r8
  end interface regrid_apply

  !> Rotate grid-relative winds (u, v) on the source grid to geographic (eastward, northward).
  interface regrid_rotate_winds
    module procedure :: regrid_rotate_winds_2d_r4
    module procedure :: regrid_rotate_winds_3d_r4
  end interface regrid_rotate_winds

  ! Names of the variables and dimensions in the weight file
  character(len=*), parameter :: DIMNAME_N_A = 'n_a'
  character(len=*), parameter :: DIMNAME_N_B = 'n_b'
  character(len=*), parameter :: DIMNAME_N_S = 'n_s'
  character(len=*), parameter :: DIMNAME_NV_B = 'nv_b'
  character(len=*), parameter :: DIMNAME_SRC_RANK = 'src_grid_rank'
  character(len=*), parameter :: DIMNAME_DST_RANK = 'dst_grid_rank'

contains

  !> Release all memory held by a weights object and reset it.
  subroutine regrid_weights_free(weights)
    implicit none

    type(regrid_weights_t), intent(inout) :: weights !< Weights to reset

    type(regrid_weights_t) :: empty

    weights = empty
  end subroutine regrid_weights_free

  !> Build a weights object from (col, row, S) triplets in any order.
  !! Entries keep their input order within each destination row, so results are reproducible.
  subroutine regrid_weights_from_triplets(weights, src_dims, dst_dims, col, row, s)
    implicit none

    type(regrid_weights_t),     intent(out) :: weights  !< Weights to build
    integer, dimension(2),      intent(in)  :: src_dims !< Source array shape
    integer, dimension(2),      intent(in)  :: dst_dims !< Destination array shape
    integer, dimension(:),      intent(in)  :: col      !< Source index of each weight
    integer, dimension(:),      intent(in)  :: row      !< Destination index of each weight
    real(real64), dimension(:), intent(in)  :: s        !< Weight values

    integer, dimension(:), allocatable :: counts, next
    integer :: k, i, p, n

    if (any(src_dims < 1) .or. any(dst_dims < 1)) then
      call ncout_abort('regrid_weights_from_triplets: grid dimensions must be positive')
    end if
    n = size(s)
    if (size(col) /= n .or. size(row) /= n) then
      call ncout_abort('regrid_weights_from_triplets: col, row and s must have the same length')
    end if

    weights%src_dims = src_dims
    weights%dst_dims = dst_dims
    weights%n_src = src_dims(1) * src_dims(2)
    weights%n_dst = dst_dims(1) * dst_dims(2)
    weights%n_s = n

    if (n > 0) then
      if (minval(col) < 1 .or. maxval(col) > weights%n_src) then
        call ncout_abort('regrid_weights_from_triplets: source index out of range')
      end if
      if (minval(row) < 1 .or. maxval(row) > weights%n_dst) then
        call ncout_abort('regrid_weights_from_triplets: destination index out of range')
      end if
    end if

    ! Counting sort by destination row (stable)
    allocate(counts(weights%n_dst), next(weights%n_dst))
    counts = 0
    do k = 1, n
      counts(row(k)) = counts(row(k)) + 1
    end do
    allocate(weights%row_start(weights%n_dst + 1))
    weights%row_start(1) = 1
    do i = 1, weights%n_dst
      weights%row_start(i + 1) = weights%row_start(i) + counts(i)
    end do
    next(:) = weights%row_start(1:weights%n_dst)
    allocate(weights%col(n), weights%s(n))
    do k = 1, n
      p = next(row(k))
      weights%col(p) = col(k)
      weights%s(p) = s(k)
      next(row(k)) = p + 1
    end do
    deallocate(counts, next)
  end subroutine regrid_weights_from_triplets

  !> Fold per-panel conservative weights and the Goddard overlap weights into one matrix
  !! S_ij = w_ij g_j / c_i over the full Yin-Yang array, with c_i = sum_j w_ij g_j.
  !!
  !! The factor and index lists are those returned by ESMF_FieldRegridStore
  !! (factorList, factorIndexList): index(1,k) is the source sequence index within the
  !! panel (i + (j-1)*nip, j = 1..njp/2) and index(2,k) the destination sequence index.
  !! Destination points with c_i <= 0 are not covered by either panel and get no weights.
  subroutine regrid_weights_fold_yinyang(weights, nip, njp, dst_dims, yin_factors, yin_index, &
                                         yang_factors, yang_index, goddard, n_uncovered)
    implicit none

    type(regrid_weights_t),               intent(out) :: weights      !< Folded weights
    integer,                              intent(in)  :: nip          !< Points along x on each panel
    integer,                              intent(in)  :: njp          !< Rows of both panels together (2 x panel rows)
    integer, dimension(2),                intent(in)  :: dst_dims     !< Destination array shape [nlon, nlat]
    real(real64), dimension(:),           intent(in)  :: yin_factors  !< Yin-panel weights w
    integer(int32), dimension(:,:),       intent(in)  :: yin_index    !< Yin-panel (source, destination) indices (2, n)
    real(real64), dimension(:),           intent(in)  :: yang_factors !< Yang-panel weights w
    integer(int32), dimension(:,:),       intent(in)  :: yang_index   !< Yang-panel (source, destination) indices (2, n)
    real(real64), dimension(:,:),         intent(in)  :: goddard      !< Goddard weight g on one panel, (nip, njp/2);
                                                                      !! the same values apply to both panels
    integer,                              intent(out) :: n_uncovered  !< Destination points covered by neither panel

    integer :: npanel, n_dst, njpo2, nnz, k, js, id, p
    real(real64) :: wg
    real(real64), dimension(:), allocatable :: g, c, s
    integer, dimension(:), allocatable :: col, row

    if (mod(njp, 2) /= 0) call ncout_abort('regrid_weights_fold_yinyang: njp must be even')
    njpo2 = njp / 2
    npanel = nip * njpo2
    n_dst = dst_dims(1) * dst_dims(2)
    if (size(goddard, 1) /= nip .or. size(goddard, 2) /= njpo2) then
      call ncout_abort('regrid_weights_fold_yinyang: goddard must have shape (nip, njp/2)')
    end if
    call check_factor_list('Yin', yin_factors, yin_index, npanel, n_dst)
    call check_factor_list('Yang', yang_factors, yang_index, npanel, n_dst)

    allocate(g(npanel))
    g = reshape(goddard, [npanel])

    ! Goddard correction c_i: the Goddard weights regridded from both panels
    allocate(c(n_dst))
    c = 0.0_real64
    do k = 1, size(yin_factors)
      id = yin_index(2, k)
      c(id) = c(id) + yin_factors(k) * g(yin_index(1, k))
    end do
    do k = 1, size(yang_factors)
      id = yang_index(2, k)
      c(id) = c(id) + yang_factors(k) * g(yang_index(1, k))
    end do

    ! Count the non-zero folded weights
    nnz = 0
    do k = 1, size(yin_factors)
      if (yin_factors(k) * g(yin_index(1, k)) /= 0.0_real64 .and. &
          c(yin_index(2, k)) > 0.0_real64) nnz = nnz + 1
    end do
    do k = 1, size(yang_factors)
      if (yang_factors(k) * g(yang_index(1, k)) /= 0.0_real64 .and. &
          c(yang_index(2, k)) > 0.0_real64) nnz = nnz + 1
    end do

    allocate(col(nnz), row(nnz), s(nnz))
    p = 0
    do k = 1, size(yin_factors)
      js = yin_index(1, k)
      id = yin_index(2, k)
      wg = yin_factors(k) * g(js)
      if (wg /= 0.0_real64 .and. c(id) > 0.0_real64) then
        p = p + 1
        col(p) = js
        row(p) = id
        s(p) = wg / c(id)
      end if
    end do
    do k = 1, size(yang_factors)
      js = yang_index(1, k)
      id = yang_index(2, k)
      wg = yang_factors(k) * g(js)
      if (wg /= 0.0_real64 .and. c(id) > 0.0_real64) then
        p = p + 1
        col(p) = js + npanel   ! Yang rows follow the Yin rows in the full array
        row(p) = id
        s(p) = wg / c(id)
      end if
    end do

    call regrid_weights_from_triplets(weights, [nip, njp], dst_dims, col, row, s)

    allocate(weights%goddard_src(2 * npanel))
    weights%goddard_src(1:npanel) = g
    weights%goddard_src(npanel+1:2*npanel) = g
    allocate(weights%goddard_corr_dst(n_dst))
    weights%goddard_corr_dst = c

    n_uncovered = count(.not. (c > 0.0_real64))
    deallocate(g, c, col, row, s)
  end subroutine regrid_weights_fold_yinyang

  !> Check the shape and index ranges of one ESMF factor list.
  subroutine check_factor_list(panel, factors, indices, n_src, n_dst)
    implicit none

    character(len=*),               intent(in) :: panel   !< Panel name, for messages
    real(real64), dimension(:),     intent(in) :: factors !< Weights
    integer(int32), dimension(:,:), intent(in) :: indices !< (source, destination) indices, (2, n)
    integer,                        intent(in) :: n_src   !< Number of source points on the panel
    integer,                        intent(in) :: n_dst   !< Number of destination points

    if (size(indices, 1) /= 2 .or. size(indices, 2) /= size(factors)) then
      call ncout_abort('regrid_weights_fold_yinyang: ' // panel // ' index list must have shape (2, n_factors)')
    end if
    if (size(factors) == 0) return
    if (minval(indices(1, :)) < 1 .or. maxval(indices(1, :)) > n_src) then
      call ncout_abort('regrid_weights_fold_yinyang: ' // panel // ' source index out of range')
    end if
    if (minval(indices(2, :)) < 1 .or. maxval(indices(2, :)) > n_dst) then
      call ncout_abort('regrid_weights_fold_yinyang: ' // panel // ' destination index out of range')
    end if
  end subroutine check_factor_list

  !> Store the source-grid centre coordinates (degrees).
  subroutine regrid_weights_set_src_coords(weights, lon, lat)
    implicit none

    type(regrid_weights_t),       intent(inout) :: weights !< Weights to update
    real(real64), dimension(:,:), intent(in)    :: lon     !< Longitudes, shape src_dims
    real(real64), dimension(:,:), intent(in)    :: lat     !< Latitudes, shape src_dims

    call check_shape('regrid_weights_set_src_coords: lon', shape(lon), weights%src_dims)
    call check_shape('regrid_weights_set_src_coords: lat', shape(lat), weights%src_dims)
    weights%src_lon = reshape(lon, [weights%n_src])
    weights%src_lat = reshape(lat, [weights%n_src])
  end subroutine regrid_weights_set_src_coords

  !> Store the destination-grid geometry (degrees; area in the caller's units).
  !! Corners are given at the cell vertices, as the converter computes them with gdllfxy:
  !! vertex (i, j) is the south-west corner of cell (i, j).
  subroutine regrid_weights_set_dst_grid(weights, lon, lat, vertex_lon, vertex_lat, area)
    implicit none

    type(regrid_weights_t),                 intent(inout) :: weights    !< Weights to update
    real(real64), dimension(:,:),           intent(in)    :: lon        !< Centre longitudes, (nlon, nlat)
    real(real64), dimension(:,:),           intent(in)    :: lat        !< Centre latitudes, (nlon, nlat)
    real(real64), dimension(:,:),           intent(in)    :: vertex_lon !< Vertex longitudes, (nlon+1, nlat+1)
    real(real64), dimension(:,:),           intent(in)    :: vertex_lat !< Vertex latitudes, (nlon+1, nlat+1)
    real(real64), dimension(:,:), optional, intent(in)    :: area       !< Cell areas, (nlon, nlat)

    integer :: i, j, n, nlon, nlat

    nlon = weights%dst_dims(1)
    nlat = weights%dst_dims(2)
    call check_shape('regrid_weights_set_dst_grid: lon', shape(lon), weights%dst_dims)
    call check_shape('regrid_weights_set_dst_grid: lat', shape(lat), weights%dst_dims)
    call check_shape('regrid_weights_set_dst_grid: vertex_lon', shape(vertex_lon), weights%dst_dims + 1)
    call check_shape('regrid_weights_set_dst_grid: vertex_lat', shape(vertex_lat), weights%dst_dims + 1)

    weights%dst_lon = reshape(lon, [weights%n_dst])
    weights%dst_lat = reshape(lat, [weights%n_dst])
    if (allocated(weights%dst_corner_lon)) deallocate(weights%dst_corner_lon)
    if (allocated(weights%dst_corner_lat)) deallocate(weights%dst_corner_lat)
    allocate(weights%dst_corner_lon(4, weights%n_dst), weights%dst_corner_lat(4, weights%n_dst))
    ! Corners counter-clockwise from the south-west one (SCRIP convention)
    do j = 1, nlat
      do i = 1, nlon
        n = i + (j - 1) * nlon
        weights%dst_corner_lon(:, n) = [vertex_lon(i, j), vertex_lon(i+1, j), vertex_lon(i+1, j+1), vertex_lon(i, j+1)]
        weights%dst_corner_lat(:, n) = [vertex_lat(i, j), vertex_lat(i+1, j), vertex_lat(i+1, j+1), vertex_lat(i, j+1)]
      end do
    end do
    if (present(area)) then
      call check_shape('regrid_weights_set_dst_grid: area', shape(area), weights%dst_dims)
      weights%dst_area = reshape(area, [weights%n_dst])
    end if
  end subroutine regrid_weights_set_dst_grid

  !> Store per-point wind-rotation coefficients on the source grid:
  !! u_geo = r11*u + r12*v and v_geo = r21*u + r22*v.
  subroutine regrid_weights_set_wind_rotation(weights, r11, r12, r21, r22)
    implicit none

    type(regrid_weights_t),       intent(inout) :: weights !< Weights to update
    real(real64), dimension(:,:), intent(in)    :: r11     !< Coefficient of u in u_geo, shape src_dims
    real(real64), dimension(:,:), intent(in)    :: r12     !< Coefficient of v in u_geo, shape src_dims
    real(real64), dimension(:,:), intent(in)    :: r21     !< Coefficient of u in v_geo, shape src_dims
    real(real64), dimension(:,:), intent(in)    :: r22     !< Coefficient of v in v_geo, shape src_dims

    call check_shape('regrid_weights_set_wind_rotation: r11', shape(r11), weights%src_dims)
    call check_shape('regrid_weights_set_wind_rotation: r12', shape(r12), weights%src_dims)
    call check_shape('regrid_weights_set_wind_rotation: r21', shape(r21), weights%src_dims)
    call check_shape('regrid_weights_set_wind_rotation: r22', shape(r22), weights%src_dims)
    weights%rot11 = reshape(r11, [weights%n_src])
    weights%rot12 = reshape(r12, [weights%n_src])
    weights%rot21 = reshape(r21, [weights%n_src])
    weights%rot22 = reshape(r22, [weights%n_src])
  end subroutine regrid_weights_set_wind_rotation

  !> Abort unless an array shape matches the expected one.
  subroutine check_shape(context, actual, expected)
    implicit none

    character(len=*),      intent(in) :: context  !< What is being checked, for the message
    integer, dimension(:), intent(in) :: actual   !< Actual shape
    integer, dimension(:), intent(in) :: expected !< Expected shape

    character(len=128) :: buffer

    if (size(actual) /= size(expected)) then
      call ncout_abort(context // ': wrong rank')
    end if
    if (any(actual /= expected)) then
      write(buffer, '(a, 2(1x, i0), a, 2(1x, i0))') 'shape', actual(1:min(2, size(actual))), &
                                                    ' expected', expected(1:min(2, size(expected)))
      call ncout_abort(context // ': ' // trim(buffer))
    end if
  end subroutine check_shape

  !> Largest |sum_j S_ij - 1| over covered destination points. For FRACAREA-normalised
  !! conservative weights this is round-off; a constant field is then reproduced.
  real(real64) function regrid_weights_row_sum_error(weights)
    implicit none

    type(regrid_weights_t), intent(in) :: weights !< Weights to check

    integer :: i
    real(real64) :: total

    regrid_weights_row_sum_error = 0.0_real64
    do i = 1, weights%n_dst
      if (weights%row_start(i+1) == weights%row_start(i)) cycle
      total = sum(weights%s(weights%row_start(i):weights%row_start(i+1)-1))
      regrid_weights_row_sum_error = max(regrid_weights_row_sum_error, abs(total - 1.0_real64))
    end do
  end function regrid_weights_row_sum_error

  !> Number of destination points that receive no weights (they are set to the fill value).
  integer function regrid_weights_n_uncovered(weights)
    implicit none

    type(regrid_weights_t), intent(in) :: weights !< Weights to check

    integer :: i

    regrid_weights_n_uncovered = 0
    do i = 1, weights%n_dst
      if (weights%row_start(i+1) == weights%row_start(i)) then
        regrid_weights_n_uncovered = regrid_weights_n_uncovered + 1
      end if
    end do
  end function regrid_weights_n_uncovered

  !----------------------------------------------------------------------------------------
  ! Applying the weights
  !----------------------------------------------------------------------------------------

  !> Regrid one real32 plane. Uncovered destination points get fill_value (default NCOUT_FILL_VALUE).
  subroutine regrid_apply_2d_r4(weights, src, dst, fill_value)
    implicit none

    type(regrid_weights_t),         intent(in)  :: weights    !< Weights
    real(real32), dimension(:,:),   intent(in)  :: src        !< Source field, shape src_dims
    real(real32), dimension(:,:),   intent(out) :: dst        !< Regridded field, shape dst_dims
    real(real32), optional,         intent(in)  :: fill_value !< Value for uncovered points

    real(real32) :: fill

    call check_ready(weights, 'regrid_apply')
    call check_shape('regrid_apply: source', shape(src), weights%src_dims)
    call check_shape('regrid_apply: destination', shape(dst), weights%dst_dims)
    fill = NCOUT_FILL_VALUE
    if (present(fill_value)) fill = fill_value
    call apply_flat_r4(weights, src, dst, fill)
  end subroutine regrid_apply_2d_r4

  !> Regrid a real32 field level by level (third dimension = levels).
  subroutine regrid_apply_3d_r4(weights, src, dst, fill_value)
    implicit none

    type(regrid_weights_t),         intent(in)  :: weights    !< Weights
    real(real32), dimension(:,:,:), intent(in)  :: src        !< Source field, (src_dims, nk)
    real(real32), dimension(:,:,:), intent(out) :: dst        !< Regridded field, (dst_dims, nk)
    real(real32), optional,         intent(in)  :: fill_value !< Value for uncovered points

    real(real32) :: fill
    integer :: k

    call check_ready(weights, 'regrid_apply')
    call check_shape('regrid_apply: source', [size(src, 1), size(src, 2)], weights%src_dims)
    call check_shape('regrid_apply: destination', [size(dst, 1), size(dst, 2)], weights%dst_dims)
    if (size(src, 3) /= size(dst, 3)) then
      call ncout_abort('regrid_apply: source and destination have different numbers of levels')
    end if
    fill = NCOUT_FILL_VALUE
    if (present(fill_value)) fill = fill_value
    do k = 1, size(src, 3)
      call apply_flat_r4(weights, src(:, :, k), dst(:, :, k), fill)
    end do
  end subroutine regrid_apply_3d_r4

  !> Regrid one real64 plane (used by self-checks and tests).
  subroutine regrid_apply_2d_r8(weights, src, dst, fill_value)
    implicit none

    type(regrid_weights_t),         intent(in)  :: weights    !< Weights
    real(real64), dimension(:,:),   intent(in)  :: src        !< Source field, shape src_dims
    real(real64), dimension(:,:),   intent(out) :: dst        !< Regridded field, shape dst_dims
    real(real64), optional,         intent(in)  :: fill_value !< Value for uncovered points

    real(real64) :: fill

    call check_ready(weights, 'regrid_apply')
    call check_shape('regrid_apply: source', shape(src), weights%src_dims)
    call check_shape('regrid_apply: destination', shape(dst), weights%dst_dims)
    fill = real(NCOUT_FILL_VALUE, real64)
    if (present(fill_value)) fill = fill_value
    call apply_flat_r8(weights, src, dst, fill)
  end subroutine regrid_apply_2d_r8

  !> Abort if the weights have not been built or read.
  subroutine check_ready(weights, context)
    implicit none

    type(regrid_weights_t), intent(in) :: weights !< Weights to check
    character(len=*),       intent(in) :: context !< Caller name, for the message

    if (.not. allocated(weights%row_start)) then
      call ncout_abort(context // ': weights have not been built or read')
    end if
  end subroutine check_ready

  !> Sparse matrix-vector product on flattened real32 arrays, accumulated in real64.
  subroutine apply_flat_r4(weights, src, dst, fill)
    implicit none

    type(regrid_weights_t),                     intent(in)  :: weights !< Weights
    real(real32), dimension(weights%n_src),     intent(in)  :: src     !< Flattened source field
    real(real32), dimension(weights%n_dst),     intent(out) :: dst     !< Flattened destination field
    real(real32),                               intent(in)  :: fill    !< Value for uncovered points

    integer :: i, p
    real(real64) :: acc

    !$omp parallel do private(i, p, acc) schedule(static)
    do i = 1, weights%n_dst
      if (weights%row_start(i+1) == weights%row_start(i)) then
        dst(i) = fill
      else
        acc = 0.0_real64
        do p = weights%row_start(i), weights%row_start(i+1) - 1
          acc = acc + weights%s(p) * real(src(weights%col(p)), real64)
        end do
        dst(i) = real(acc, real32)
      end if
    end do
    !$omp end parallel do
  end subroutine apply_flat_r4

  !> Sparse matrix-vector product on flattened real64 arrays.
  subroutine apply_flat_r8(weights, src, dst, fill)
    implicit none

    type(regrid_weights_t),                     intent(in)  :: weights !< Weights
    real(real64), dimension(weights%n_src),     intent(in)  :: src     !< Flattened source field
    real(real64), dimension(weights%n_dst),     intent(out) :: dst     !< Flattened destination field
    real(real64),                               intent(in)  :: fill    !< Value for uncovered points

    integer :: i, p
    real(real64) :: acc

    !$omp parallel do private(i, p, acc) schedule(static)
    do i = 1, weights%n_dst
      if (weights%row_start(i+1) == weights%row_start(i)) then
        dst(i) = fill
      else
        acc = 0.0_real64
        do p = weights%row_start(i), weights%row_start(i+1) - 1
          acc = acc + weights%s(p) * src(weights%col(p))
        end do
        dst(i) = acc
      end if
    end do
    !$omp end parallel do
  end subroutine apply_flat_r8

  !> Rotate one plane of grid-relative winds to geographic winds, in place.
  subroutine regrid_rotate_winds_2d_r4(weights, u, v)
    implicit none

    type(regrid_weights_t),       intent(in)    :: weights !< Weights holding the rotation coefficients
    real(real32), dimension(:,:), intent(inout) :: u       !< Grid x-wind in, eastward wind out
    real(real32), dimension(:,:), intent(inout) :: v       !< Grid y-wind in, northward wind out

    call check_rotation(weights)
    call check_shape('regrid_rotate_winds: u', shape(u), weights%src_dims)
    call check_shape('regrid_rotate_winds: v', shape(v), weights%src_dims)
    call rotate_flat_r4(weights, u, v)
  end subroutine regrid_rotate_winds_2d_r4

  !> Rotate grid-relative winds to geographic winds level by level, in place.
  subroutine regrid_rotate_winds_3d_r4(weights, u, v)
    implicit none

    type(regrid_weights_t),         intent(in)    :: weights !< Weights holding the rotation coefficients
    real(real32), dimension(:,:,:), intent(inout) :: u       !< Grid x-wind in, eastward wind out
    real(real32), dimension(:,:,:), intent(inout) :: v       !< Grid y-wind in, northward wind out

    integer :: k

    call check_rotation(weights)
    call check_shape('regrid_rotate_winds: u', [size(u, 1), size(u, 2)], weights%src_dims)
    call check_shape('regrid_rotate_winds: v', [size(v, 1), size(v, 2)], weights%src_dims)
    if (size(u, 3) /= size(v, 3)) call ncout_abort('regrid_rotate_winds: u and v have different numbers of levels')
    do k = 1, size(u, 3)
      call rotate_flat_r4(weights, u(:, :, k), v(:, :, k))
    end do
  end subroutine regrid_rotate_winds_3d_r4

  !> Abort if no wind-rotation coefficients are stored.
  subroutine check_rotation(weights)
    implicit none

    type(regrid_weights_t), intent(in) :: weights !< Weights to check

    if (.not. (allocated(weights%rot11) .and. allocated(weights%rot12) .and. &
               allocated(weights%rot21) .and. allocated(weights%rot22))) then
      call ncout_abort('regrid_rotate_winds: the weights hold no wind-rotation coefficients')
    end if
  end subroutine check_rotation

  !> Per-point 2x2 rotation on flattened arrays, computed in real64.
  subroutine rotate_flat_r4(weights, u, v)
    implicit none

    type(regrid_weights_t),                 intent(in)    :: weights !< Weights holding the rotation coefficients
    real(real32), dimension(weights%n_src), intent(inout) :: u       !< Flattened x-wind / eastward wind
    real(real32), dimension(weights%n_src), intent(inout) :: v       !< Flattened y-wind / northward wind

    integer :: n
    real(real64) :: uu, vv

    !$omp parallel do private(n, uu, vv) schedule(static)
    do n = 1, weights%n_src
      uu = real(u(n), real64)
      vv = real(v(n), real64)
      u(n) = real(weights%rot11(n) * uu + weights%rot12(n) * vv, real32)
      v(n) = real(weights%rot21(n) * uu + weights%rot22(n) * vv, real32)
    end do
    !$omp end parallel do
  end subroutine rotate_flat_r4

  !----------------------------------------------------------------------------------------
  ! Destination axes for writing
  !----------------------------------------------------------------------------------------

  !> One-dimensional longitude and latitude axes, with CF bounds (2, n), of a rectilinear
  !! destination grid. Aborts if the grid is not rectilinear. Longitude bounds are put
  !! within 180 degrees of their cell centre, so a cell never spans the whole globe.
  subroutine regrid_weights_dst_axes(weights, lon, lat, lon_bnds, lat_bnds)
    implicit none

    type(regrid_weights_t),                    intent(in)  :: weights  !< Weights with destination coordinates
    real(real64), dimension(:),   allocatable, intent(out) :: lon      !< Longitudes (nlon)
    real(real64), dimension(:),   allocatable, intent(out) :: lat      !< Latitudes (nlat)
    real(real64), dimension(:,:), allocatable, intent(out) :: lon_bnds !< Longitude bounds (2, nlon)
    real(real64), dimension(:,:), allocatable, intent(out) :: lat_bnds !< Latitude bounds (2, nlat)

    real(real64), parameter :: tolerance = 1.0e-4_real64 ! degrees; coordinates may come from real32
    integer :: i, j, nlon, nlat

    if (.not. (allocated(weights%dst_lon) .and. allocated(weights%dst_lat))) then
      call ncout_abort('regrid_weights_dst_axes: the weights hold no destination coordinates')
    end if
    nlon = weights%dst_dims(1)
    nlat = weights%dst_dims(2)
    allocate(lon(nlon), lat(nlat), lon_bnds(2, nlon), lat_bnds(2, nlat))
    lon = weights%dst_lon(1:nlon)
    do j = 1, nlat
      lat(j) = weights%dst_lat(1 + (j - 1) * nlon)
    end do
    do j = 1, nlat
      do i = 1, nlon
        if (abs(lon_difference(weights%dst_lon(i + (j - 1) * nlon), lon(i))) > tolerance .or. &
            abs(weights%dst_lat(i + (j - 1) * nlon) - lat(j)) > tolerance) then
          call ncout_abort('regrid_weights_dst_axes: the destination grid is not rectilinear')
        end if
      end do
    end do

    if (allocated(weights%dst_corner_lon) .and. allocated(weights%dst_corner_lat)) then
      do i = 1, nlon
        lon_bnds(1, i) = weights%dst_corner_lon(1, i)
        lon_bnds(2, i) = weights%dst_corner_lon(2, i)
      end do
      do j = 1, nlat
        lat_bnds(1, j) = weights%dst_corner_lat(1, 1 + (j - 1) * nlon)
        lat_bnds(2, j) = weights%dst_corner_lat(4, 1 + (j - 1) * nlon)
      end do
    else
      ! No corners stored: use midpoints between centres
      call midpoint_bounds(lon, lon_bnds)
      call midpoint_bounds(lat, lat_bnds)
      lat_bnds = max(-90.0_real64, min(90.0_real64, lat_bnds))
    end if
    do i = 1, nlon
      lon_bnds(1, i) = lon(i) + lon_difference(lon_bnds(1, i), lon(i))
      lon_bnds(2, i) = lon(i) + lon_difference(lon_bnds(2, i), lon(i))
    end do
  end subroutine regrid_weights_dst_axes

  !> Signed longitude difference a - b in [-180, 180) degrees.
  pure real(real64) function lon_difference(a, b)
    implicit none

    real(real64), intent(in) :: a !< Longitude (degrees)
    real(real64), intent(in) :: b !< Longitude (degrees)

    lon_difference = modulo(a - b + 180.0_real64, 360.0_real64) - 180.0_real64
  end function lon_difference

  !> Cell bounds halfway between neighbouring centres, extrapolated at the ends.
  subroutine midpoint_bounds(centres, bounds)
    implicit none

    real(real64), dimension(:),   intent(in)  :: centres !< Cell centres (n)
    real(real64), dimension(:,:), intent(out) :: bounds  !< Bounds (2, n)

    integer :: n, i

    n = size(centres)
    if (n == 1) then
      bounds(:, 1) = centres(1)
      return
    end if
    do i = 2, n
      bounds(1, i) = 0.5_real64 * (centres(i - 1) + centres(i))
      bounds(2, i - 1) = bounds(1, i)
    end do
    bounds(1, 1) = centres(1) - (bounds(2, 1) - centres(1))
    bounds(2, n) = centres(n) + (centres(n) - bounds(1, n))
  end subroutine midpoint_bounds

  !----------------------------------------------------------------------------------------
  ! Weight file input/output
  !----------------------------------------------------------------------------------------

  !> Write the weights to a netCDF file in ESMF/SCRIP offline-weight layout.
  !! Extra global attributes (e.g. the source file and creating program) can be passed as
  !! parallel arrays of names and values.
  subroutine regrid_weights_write(weights, path, attribute_names, attribute_values)
    implicit none

    type(regrid_weights_t),                   intent(in) :: weights          !< Weights to write
    character(len=*),                         intent(in) :: path             !< Output file path
    character(len=*), dimension(:), optional, intent(in) :: attribute_names  !< Extra global attribute names
    character(len=*), dimension(:), optional, intent(in) :: attribute_values !< Extra global attribute values

    integer :: ncid, dim_a, dim_b, dim_s, dim_nv, dim_src_rank, dim_dst_rank
    integer :: id_col, id_row, id_s, id_src_dims, id_dst_dims, id_frac
    integer :: id_xc_a, id_yc_a, id_xc_b, id_yc_b, id_xv_b, id_yv_b, id_area
    integer :: id_god_a, id_god_b, id_r11, id_r12, id_r21, id_r22
    integer :: i, k
    integer, dimension(:), allocatable :: row
    real(real64), dimension(:), allocatable :: frac
    logical :: has_corners, has_rotation
    character(len=:), allocatable :: ctx

    call check_ready(weights, 'regrid_weights_write')
    ctx = 'regrid_weights_write(' // trim(path) // ')'
    if (present(attribute_names) .neqv. present(attribute_values)) then
      call ncout_abort(ctx // ': attribute_names and attribute_values must be given together')
    end if
    if (present(attribute_names)) then
      if (size(attribute_names) /= size(attribute_values)) then
        call ncout_abort(ctx // ': attribute_names and attribute_values differ in length')
      end if
    end if
    has_corners = allocated(weights%dst_corner_lon) .and. allocated(weights%dst_corner_lat)
    has_rotation = allocated(weights%rot11) .and. allocated(weights%rot12) .and. &
                   allocated(weights%rot21) .and. allocated(weights%rot22)

    call ncout_check(nf90_create(path, ior(nf90_netcdf4, nf90_clobber), ncid), ctx // ' create')

    ! Dimensions
    call ncout_check(nf90_def_dim(ncid, DIMNAME_N_A, weights%n_src, dim_a), ctx // ' n_a')
    call ncout_check(nf90_def_dim(ncid, DIMNAME_N_B, weights%n_dst, dim_b), ctx // ' n_b')
    call ncout_check(nf90_def_dim(ncid, DIMNAME_N_S, max(weights%n_s, 1), dim_s), ctx // ' n_s')
    call ncout_check(nf90_def_dim(ncid, DIMNAME_SRC_RANK, 2, dim_src_rank), ctx // ' src_grid_rank')
    call ncout_check(nf90_def_dim(ncid, DIMNAME_DST_RANK, 2, dim_dst_rank), ctx // ' dst_grid_rank')
    if (has_corners) call ncout_check(nf90_def_dim(ncid, DIMNAME_NV_B, 4, dim_nv), ctx // ' nv_b')

    ! The sparse matrix
    call def_var(ncid, 'col', nf90_int, [dim_s], 'source point index (1-based)', '', id_col, ctx)
    call def_var(ncid, 'row', nf90_int, [dim_s], 'destination point index (1-based)', '', id_row, ctx)
    call def_var(ncid, 'S', nf90_double, [dim_s], 'remapping weight', '1', id_s, ctx)
    call def_var(ncid, 'src_grid_dims', nf90_int, [dim_src_rank], 'source grid shape', '', id_src_dims, ctx)
    call def_var(ncid, 'dst_grid_dims', nf90_int, [dim_dst_rank], 'destination grid shape', '', id_dst_dims, ctx)
    call def_var(ncid, 'frac_b', nf90_double, [dim_b], &
                 'destination cell covered by the source grid (1) or not (0)', '1', id_frac, ctx)

    ! Optional grid metadata
    id_xc_a = -1
    id_yc_a = -1
    id_xc_b = -1
    id_yc_b = -1
    id_xv_b = -1
    id_yv_b = -1
    id_area = -1
    id_god_a = -1
    id_god_b = -1
    if (allocated(weights%src_lon)) then
      call def_var(ncid, 'xc_a', nf90_double, [dim_a], 'source cell centre longitude', 'degrees', id_xc_a, ctx)
      call def_var(ncid, 'yc_a', nf90_double, [dim_a], 'source cell centre latitude', 'degrees', id_yc_a, ctx)
    end if
    if (allocated(weights%dst_lon)) then
      call def_var(ncid, 'xc_b', nf90_double, [dim_b], 'destination cell centre longitude', 'degrees', id_xc_b, ctx)
      call def_var(ncid, 'yc_b', nf90_double, [dim_b], 'destination cell centre latitude', 'degrees', id_yc_b, ctx)
    end if
    if (has_corners) then
      call def_var(ncid, 'xv_b', nf90_double, [dim_nv, dim_b], 'destination cell corner longitudes', 'degrees', &
                   id_xv_b, ctx)
      call def_var(ncid, 'yv_b', nf90_double, [dim_nv, dim_b], 'destination cell corner latitudes', 'degrees', &
                   id_yv_b, ctx)
    end if
    if (allocated(weights%dst_area)) then
      call def_var(ncid, 'area_b', nf90_double, [dim_b], 'destination cell area', 'm2', id_area, ctx)
    end if
    if (allocated(weights%goddard_src)) then
      call def_var(ncid, 'goddard_weight_a', nf90_double, [dim_a], &
                   'Yin-Yang overlap (Goddard) weight g of each source point', '1', id_god_a, ctx)
    end if
    if (allocated(weights%goddard_corr_dst)) then
      call def_var(ncid, 'goddard_correction_b', nf90_double, [dim_b], &
                   'Goddard weights regridded from both panels, c = sum_j w_ij g_j', '1', id_god_b, ctx)
    end if
    if (has_rotation) then
      call def_var(ncid, 'wind_rot_11_a', nf90_double, [dim_a], 'u_geo = r11*u + r12*v: r11', '1', id_r11, ctx)
      call def_var(ncid, 'wind_rot_12_a', nf90_double, [dim_a], 'u_geo = r11*u + r12*v: r12', '1', id_r12, ctx)
      call def_var(ncid, 'wind_rot_21_a', nf90_double, [dim_a], 'v_geo = r21*u + r22*v: r21', '1', id_r21, ctx)
      call def_var(ncid, 'wind_rot_22_a', nf90_double, [dim_a], 'v_geo = r21*u + r22*v: r22', '1', id_r22, ctx)
    end if

    ! Global attributes
    call put_global(ncid, 'title', 'CanAM remapping weights', ctx)
    call put_global(ncid, 'conventions', 'SCRIP', ctx)
    call put_global(ncid, 'map_method', 'Conservative remapping', ctx)
    call put_global(ncid, 'normalization', 'fracarea', ctx)
    call put_global(ncid, 'canam_S_definition', &
                    'S_ij = w_ij*g_j/c_i with w the per-panel ESMF conservative FRACAREA weights, ' // &
                    'g the Goddard overlap weight and c_i = sum_j w_ij*g_j over both panels', ctx)
    call put_global(ncid, 'canam_src_layout', &
                    'col = i + (j-1)*nip; Yin panel rows 1..njp/2, Yang panel rows njp/2+1..njp ' // &
                    '(GEM U-grid record layout)', ctx)
    call ncout_check(nf90_put_att(ncid, nf90_global, 'canam_weights_format_version', &
                                  REGRID_WEIGHTS_FORMAT_VERSION), ctx // ' version attribute')
    if (present(attribute_names)) then
      do k = 1, size(attribute_names)
        call put_global(ncid, trim(attribute_names(k)), trim(attribute_values(k)), ctx)
      end do
    end if

    call ncout_check(nf90_enddef(ncid), ctx // ' enddef')

    ! Data
    allocate(row(max(weights%n_s, 1)), frac(weights%n_dst))
    row = 0
    frac = 0.0_real64
    do i = 1, weights%n_dst
      if (weights%row_start(i+1) > weights%row_start(i)) then
        row(weights%row_start(i):weights%row_start(i+1)-1) = i
        frac(i) = 1.0_real64
      end if
    end do
    if (weights%n_s > 0) then
      call ncout_check(nf90_put_var(ncid, id_col, weights%col), ctx // ' col')
      call ncout_check(nf90_put_var(ncid, id_row, row(1:weights%n_s)), ctx // ' row')
      call ncout_check(nf90_put_var(ncid, id_s, weights%s), ctx // ' S')
    else
      ! netCDF dimensions cannot be empty here: store one dummy entry with row 0
      call ncout_check(nf90_put_var(ncid, id_col, [1]), ctx // ' col')
      call ncout_check(nf90_put_var(ncid, id_row, [0]), ctx // ' row')
      call ncout_check(nf90_put_var(ncid, id_s, [0.0_real64]), ctx // ' S')
    end if
    call ncout_check(nf90_put_var(ncid, id_src_dims, weights%src_dims), ctx // ' src_grid_dims')
    call ncout_check(nf90_put_var(ncid, id_dst_dims, weights%dst_dims), ctx // ' dst_grid_dims')
    call ncout_check(nf90_put_var(ncid, id_frac, frac), ctx // ' frac_b')
    if (id_xc_a > 0) then
      call ncout_check(nf90_put_var(ncid, id_xc_a, weights%src_lon), ctx // ' xc_a')
      call ncout_check(nf90_put_var(ncid, id_yc_a, weights%src_lat), ctx // ' yc_a')
    end if
    if (id_xc_b > 0) then
      call ncout_check(nf90_put_var(ncid, id_xc_b, weights%dst_lon), ctx // ' xc_b')
      call ncout_check(nf90_put_var(ncid, id_yc_b, weights%dst_lat), ctx // ' yc_b')
    end if
    if (has_corners) then
      call ncout_check(nf90_put_var(ncid, id_xv_b, weights%dst_corner_lon), ctx // ' xv_b')
      call ncout_check(nf90_put_var(ncid, id_yv_b, weights%dst_corner_lat), ctx // ' yv_b')
    end if
    if (id_area > 0) call ncout_check(nf90_put_var(ncid, id_area, weights%dst_area), ctx // ' area_b')
    if (id_god_a > 0) call ncout_check(nf90_put_var(ncid, id_god_a, weights%goddard_src), ctx // ' goddard_weight_a')
    if (id_god_b > 0) then
      call ncout_check(nf90_put_var(ncid, id_god_b, weights%goddard_corr_dst), ctx // ' goddard_correction_b')
    end if
    if (has_rotation) then
      call ncout_check(nf90_put_var(ncid, id_r11, weights%rot11), ctx // ' wind_rot_11_a')
      call ncout_check(nf90_put_var(ncid, id_r12, weights%rot12), ctx // ' wind_rot_12_a')
      call ncout_check(nf90_put_var(ncid, id_r21, weights%rot21), ctx // ' wind_rot_21_a')
      call ncout_check(nf90_put_var(ncid, id_r22, weights%rot22), ctx // ' wind_rot_22_a')
    end if

    call ncout_check(nf90_close(ncid), ctx // ' close')
    deallocate(row, frac)
  end subroutine regrid_weights_write

  !> Define one variable of the weight file, with long_name and (if not empty) units.
  subroutine def_var(ncid, name, xtype, dimids, long_name, units, varid, ctx)
    implicit none

    integer,               intent(in)  :: ncid      !< File id
    character(len=*),      intent(in)  :: name      !< Variable name
    integer,               intent(in)  :: xtype     !< netCDF type
    integer, dimension(:), intent(in)  :: dimids    !< Dimension ids (Fortran order)
    character(len=*),      intent(in)  :: long_name !< long_name attribute
    character(len=*),      intent(in)  :: units     !< units attribute ('' for none)
    integer,               intent(out) :: varid     !< New variable id
    character(len=*),      intent(in)  :: ctx       !< Context for error messages

    call ncout_check(nf90_def_var(ncid, name, xtype, dimids, varid), ctx // ' define ' // name)
    if (size(dimids) == 1) then
      ! Large 1-D arrays compress well (indices, repeated Goddard weights)
      call ncout_check(nf90_def_var_deflate(ncid, varid, 1, 1, 1), ctx // ' deflate ' // name)
    end if
    call ncout_check(nf90_put_att(ncid, varid, 'long_name', long_name), ctx // ' long_name of ' // name)
    if (len(units) > 0) then
      call ncout_check(nf90_put_att(ncid, varid, 'units', units), ctx // ' units of ' // name)
    end if
  end subroutine def_var

  !> Write one text global attribute.
  subroutine put_global(ncid, name, value, ctx)
    implicit none

    integer,          intent(in) :: ncid  !< File id
    character(len=*), intent(in) :: name  !< Attribute name
    character(len=*), intent(in) :: value !< Attribute value
    character(len=*), intent(in) :: ctx   !< Context for error messages

    call ncout_check(nf90_put_att(ncid, nf90_global, name, value), ctx // ' attribute ' // name)
  end subroutine put_global

  !> Read weights from an ESMF/SCRIP-style weight file. CanAM additions (Goddard weights,
  !! wind rotation) and grid coordinates are read when present.
  subroutine regrid_weights_read(weights, path)
    implicit none

    type(regrid_weights_t), intent(out) :: weights !< Weights read from the file
    character(len=*),       intent(in)  :: path    !< Weight file path

    integer :: ncid, n_a, n_b, n_s, varid, status
    integer, dimension(2) :: src_dims, dst_dims
    integer, dimension(:), allocatable :: col, row
    real(real64), dimension(:), allocatable :: s
    character(len=:), allocatable :: ctx

    ctx = 'regrid_weights_read(' // trim(path) // ')'
    call ncout_check(nf90_open(path, nf90_nowrite, ncid), ctx // ' open')

    n_a = dim_length(ncid, DIMNAME_N_A, ctx)
    n_b = dim_length(ncid, DIMNAME_N_B, ctx)
    n_s = dim_length(ncid, DIMNAME_N_S, ctx)
    if (dim_length(ncid, DIMNAME_SRC_RANK, ctx) /= 2 .or. dim_length(ncid, DIMNAME_DST_RANK, ctx) /= 2) then
      call ncout_abort(ctx // ': only rank-2 source and destination grids are supported')
    end if
    call ncout_check(nf90_inq_varid(ncid, 'src_grid_dims', varid), ctx // ' src_grid_dims')
    call ncout_check(nf90_get_var(ncid, varid, src_dims), ctx // ' read src_grid_dims')
    call ncout_check(nf90_inq_varid(ncid, 'dst_grid_dims', varid), ctx // ' dst_grid_dims')
    call ncout_check(nf90_get_var(ncid, varid, dst_dims), ctx // ' read dst_grid_dims')
    if (src_dims(1) * src_dims(2) /= n_a .or. dst_dims(1) * dst_dims(2) /= n_b) then
      call ncout_abort(ctx // ': grid dimensions do not match n_a and n_b')
    end if

    allocate(col(n_s), row(n_s), s(n_s))
    call ncout_check(nf90_inq_varid(ncid, 'col', varid), ctx // ' col')
    call ncout_check(nf90_get_var(ncid, varid, col), ctx // ' read col')
    call ncout_check(nf90_inq_varid(ncid, 'row', varid), ctx // ' row')
    call ncout_check(nf90_get_var(ncid, varid, row), ctx // ' read row')
    call ncout_check(nf90_inq_varid(ncid, 'S', varid), ctx // ' S')
    call ncout_check(nf90_get_var(ncid, varid, s), ctx // ' read S')

    ! A file written for an empty matrix holds one dummy entry with row 0
    if (n_s == 1) then
      if (row(1) == 0) then
        deallocate(col, row, s)
        allocate(col(0), row(0), s(0))
      end if
    end if

    call regrid_weights_from_triplets(weights, src_dims, dst_dims, col, row, s)
    deallocate(col, row, s)

    call read_optional_1d(ncid, 'xc_a', n_a, weights%src_lon, ctx)
    call read_optional_1d(ncid, 'yc_a', n_a, weights%src_lat, ctx)
    call read_optional_1d(ncid, 'xc_b', n_b, weights%dst_lon, ctx)
    call read_optional_1d(ncid, 'yc_b', n_b, weights%dst_lat, ctx)
    call read_optional_1d(ncid, 'area_b', n_b, weights%dst_area, ctx)
    call read_optional_1d(ncid, 'goddard_weight_a', n_a, weights%goddard_src, ctx)
    call read_optional_1d(ncid, 'goddard_correction_b', n_b, weights%goddard_corr_dst, ctx)
    call read_optional_1d(ncid, 'wind_rot_11_a', n_a, weights%rot11, ctx)
    call read_optional_1d(ncid, 'wind_rot_12_a', n_a, weights%rot12, ctx)
    call read_optional_1d(ncid, 'wind_rot_21_a', n_a, weights%rot21, ctx)
    call read_optional_1d(ncid, 'wind_rot_22_a', n_a, weights%rot22, ctx)
    if (.not. (allocated(weights%rot11) .and. allocated(weights%rot12) .and. &
               allocated(weights%rot21) .and. allocated(weights%rot22))) then
      ! An incomplete set of rotation coefficients cannot be used
      if (allocated(weights%rot11)) deallocate(weights%rot11)
      if (allocated(weights%rot12)) deallocate(weights%rot12)
      if (allocated(weights%rot21)) deallocate(weights%rot21)
      if (allocated(weights%rot22)) deallocate(weights%rot22)
    end if

    status = nf90_inq_varid(ncid, 'xv_b', varid)
    if (status == nf90_noerr) then
      if (dim_length(ncid, DIMNAME_NV_B, ctx) == 4) then
        allocate(weights%dst_corner_lon(4, n_b), weights%dst_corner_lat(4, n_b))
        call ncout_check(nf90_get_var(ncid, varid, weights%dst_corner_lon), ctx // ' read xv_b')
        call ncout_check(nf90_inq_varid(ncid, 'yv_b', varid), ctx // ' yv_b')
        call ncout_check(nf90_get_var(ncid, varid, weights%dst_corner_lat), ctx // ' read yv_b')
      end if
    end if

    call ncout_check(nf90_close(ncid), ctx // ' close')
  end subroutine regrid_weights_read

  !> Length of a named dimension (aborts if it does not exist).
  integer function dim_length(ncid, name, ctx)
    implicit none

    integer,          intent(in) :: ncid !< File id
    character(len=*), intent(in) :: name !< Dimension name
    character(len=*), intent(in) :: ctx  !< Context for error messages

    integer :: dimid

    call ncout_check(nf90_inq_dimid(ncid, name, dimid), ctx // ' dimension ' // name)
    call ncout_check(nf90_inquire_dimension(ncid, dimid, len=dim_length), ctx // ' length of ' // name)
  end function dim_length

  !> Read a 1-D double variable of known length if the file has it.
  subroutine read_optional_1d(ncid, name, n, values, ctx)
    implicit none

    integer,                                 intent(in)    :: ncid   !< File id
    character(len=*),                        intent(in)    :: name   !< Variable name
    integer,                                 intent(in)    :: n      !< Expected length
    real(real64), dimension(:), allocatable, intent(inout) :: values !< Allocated and filled if present
    character(len=*),                        intent(in)    :: ctx    !< Context for error messages

    integer :: varid

    if (nf90_inq_varid(ncid, name, varid) /= nf90_noerr) return
    if (allocated(values)) deallocate(values)
    allocate(values(n))
    call ncout_check(nf90_get_var(ncid, varid, values), ctx // ' read ' // name)
  end subroutine read_optional_1d

end module canam_regrid_weights_mod
