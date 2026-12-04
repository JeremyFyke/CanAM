!---------------------------------- LICENCE BEGIN -------------------------------
! CanAM-ncout: this file is not part of GEM. It is CanAM code placed in gemdyn
! because it needs gemdyn's modules. See CanAM/gem/interface/io/canam_ncout_model_mod.F90
! and docs/source/development_plans/inline_netcdf_output.md (Phase 3).
!---------------------------------- LICENCE END ---------------------------------

!> \file out_ncout.F90
!> \brief GEM side of the inline netCDF output: captures the planes of GEM's regular
!! output in out_fstecr and passes them to canam_ncout_model_mod.
!!
!! - out_dyn's regular block and itf_phy_output call out_ncout_begin, out_ncout_set (one
!!   call per output set) and out_ncout_end. Between begin and end, out_fstecr calls
!!   out_ncout_fstecr with every field it is given. Restarts and cascade output never
!!   call begin, so they are never captured.
!! - Each call is classified by level type, registered (canam_ncout_model_mod), converted
!!   to SI units where GEM's FST output uses its usual non-SI units, and its planes are
!!   stacked. Wind components are held until their partner arrives, then rotated from the
!!   panel's grid directions to east and north.
!! - A full stack, and the stack at each flush of GEM's own stack, is gathered on the
!!   output ranks of each panel with RPN_COMM_shuf_ezcoll, as out_stkecr does; the Yang
!!   output ranks send their part to their Yin peers, and the Yin output ranks (the
!!   writers) hand the whole Yin-Yang planes to canam_ncout_model_mod.
!! - Before the first stack, the grid (centres, corners, cell area, overlap weight) is
!!   gathered the same way, in double precision (collect_grid). The netCDF grid is the
!!   physics domain, which the dynamics output also covers (flush_stack).
!! - With ncout_format = 'NC', out_ncout_skip_fst turns GEM's regular FST output off,
!!   except the dynamics output of the run's last step (the step at which gem_muststop
!!   ends the run: Step_total or Fcst_rstrt_S). CanAM builds its dynamics restart from
!!   the dm files of that step (CanAM/scripts/gem_bundle_restart.sh).
!!
!! GEM must build and run unchanged outside CanAM (standalone GEM with rpnphy or without
!! physics), with no dependency on CanAM or netCDF. The hooks in GEM's files therefore
!! call only this module, and the CanAM-dependent code here is compiled only when
!! HAVE_CANAM_NCOUT is defined, which GEM's src/CMakeLists.txt does only when it builds
!! with CanAM's physics (cccmaphy). Without it this module is a stub: out_ncout_active
!! and out_ncout_skip_fst return .false. and the other routines do nothing.
module out_ncout

#if defined(HAVE_CANAM_NCOUT)
   use, intrinsic :: iso_fortran_env, only: real32, real64
   use canam_ncout_model_mod, only: ncout_plane_t, ncout_model_read_options, ncout_model_init, &
        ncout_model_field, ncout_model_set_grid, ncout_model_write, ncout_model_finalize, &
        NCOUT_FORMAT_FST, NCOUT_FORMAT_NC, NCOUT_LEV_2D, NCOUT_LEV_THERMO, NCOUT_LEV_MOMENTUM, &
        NCOUT_LEV_PRESSURE, NCOUT_LEV_DIAG, NCOUT_LEV_SURFACE, NCOUT_LEV_CATEGORY
   use canam_ncout_util_mod, only: ncout_abort, ncout_freq_token, ncout_noleap_date, NCOUT_FREQ_FIXED
#endif
   implicit none
   private

   public :: out_ncout_begin
   public :: out_ncout_set
   public :: out_ncout_end
   public :: out_ncout_active
   public :: out_ncout_skip_fst
   public :: out_ncout_fstecr
   public :: out_ncout_terminate

#if defined(HAVE_CANAM_NCOUT)
   ! Wind components written separately by GEM and rotated together here: (u, v) pairs.
   ! UU/VV are GEM's dynamics winds; the others are the physics pairs of the FST-to-netCDF
   ! converter (gem/utils/regrid_canamg_mod.F90, phy_wind_flds).
   integer, parameter :: NPAIR = 19
   character(len=4), dimension(2, NPAIR), parameter :: WIND_PAIRS = reshape( &
        ['UU  ', 'VV  ', 'SU  ', 'SV  ', 'UFS ', 'VFS ', 'OUFS', 'OVFS', 'UFSI', 'VFSI', &
         'UFSO', 'VFSO', 'UFII', 'VFII', 'SUL ', 'SVL ', 'UAI ', 'VAI ', '3H22', '3H23', &
         '3H35', '3H36', 'SWXU', 'SWXV', '6H07', '6H08', '6I02', '6I03', '1I02', '1I03', &
         '1I04', '1I05', 'IT01', 'IT02', 'IT03', 'IT04', '6I07', '6I08'], [2, NPAIR])

   !> A wind component waiting for its partner
   type :: pending_t
      character(len=4) :: name = ''
      integer :: pair = 0                    !< Index in WIND_PAIRS
      integer :: comp = 0                    !< 1 for u, 2 for v
      integer :: nk = 0                      !< Number of planes
      integer, dimension(:), allocatable :: field, level !< Field and level index of each plane
      real(real64), dimension(:), allocatable :: rf      !< Level values (for matching)
      integer :: level_class = 0
      real(real32), dimension(:,:,:), allocatable :: values !< (l_ni, l_nj, nk)
   end type pending_t

   logical, save :: initialised = .false.
   logical, save :: enabled = .false.
   logical, save :: capture_L = .false.
   logical, save :: keep_fst_L = .false.   ! FST output of the captured step is kept in 'NC' mode
   integer, save :: format_code = NCOUT_FORMAT_FST

   ! Context of the output set being written
   character(len=6), save :: ctx_component = ''
   integer, save :: ctx_step = 0
   integer, save :: ctx_start = -1
   character(len=16), save :: ctx_operation = 'inst'
   character(len=16), save :: ctx_freq = ''

   ! Stack of local planes
   integer, save :: stk_size = 0
   integer, save :: nstk = 0
   real(real32), dimension(:,:,:), allocatable, save :: stk
   type(ncout_plane_t), dimension(:), allocatable, save :: stk_meta

   ! Grid
   logical, save :: grid_done = .false.
   integer, dimension(4), save :: window = 0          ! i0, in, j0, jn of the netCDF grid

   ! Vertical coordinate
   real(real64), dimension(:), allocatable, save :: hybm, hybt, am, bm, at, bt
   real(real64), save :: pref = -1.0_real64
   logical, save :: have_ab = .false.

   ! Wind rotation at the local points: (u_east, v_north) = R (u_grid, v_grid)
   real(real64), dimension(:,:), allocatable, save :: r11, r12, r21, r22
   type(pending_t), dimension(4), save :: pending
   integer, save :: npending = 0

   ! Frequency tokens of the GEM step sets
   character(len=16), dimension(:), allocatable, save :: set_freq
#endif

contains

#if defined(HAVE_CANAM_NCOUT)

   !> Start capturing the regular output of one step (every rank).
   subroutine out_ncout_begin(F_component_S, F_step)
      use lun, only: Lun_out
      implicit none

      character(len=*), intent(in) :: F_component_S !< 'REGDYN' or 'REGPHY'
      integer,          intent(in) :: F_step        !< Time step of the output

      if (.not. initialised) call init()
      if (.not. enabled) return
      ctx_component = F_component_S
      ctx_step = F_step
      ctx_operation = 'inst'
      ctx_start = -1
      ctx_freq = ''
      capture_L = .true.
      keep_fst_L = format_code == NCOUT_FORMAT_NC .and. trim(F_component_S) == 'REGDYN' .and. run_ends_now()
      if (Lun_out > 0) write(Lun_out, '(a, i0)') ' canam_ncout: capturing ' // trim(F_component_S) // &
                                                 ' output of step ', F_step
      if (keep_fst_L .and. Lun_out > 0) then
         write(Lun_out, '(a)') ' canam_ncout: last step of the run: its dynamics output is also written ' // &
                               'to FST (CanAM dynamics restart)'
      end if
   end subroutine out_ncout_begin

   !> Describe the output set whose fields follow (every rank).
   subroutine out_ncout_set(F_stepset, F_operation_S, F_start_step)
      implicit none

      integer,          intent(in) :: F_stepset     !< Index of the set's step list (Outd_step, Outp_step)
      character(len=*), intent(in) :: F_operation_S !< 'inst', 'mean' or 'sum'
      integer,          intent(in) :: F_start_step  !< First step of the interval (time operations)

      if (.not. capture_L) return
      ctx_operation = F_operation_S
      ctx_start = F_start_step
      ctx_freq = set_frequency(F_stepset)
   end subroutine out_ncout_set

   !> Stop capturing: flush the stack (every rank).
   subroutine out_ncout_end()
      implicit none

      if (.not. capture_L) return
      if (npending > 0) then
         call ncout_abort('out_ncout: wind component ' // trim(pending(1)%name) // ' was output without ' // &
              trim(WIND_PAIRS(3 - pending(1)%comp, pending(1)%pair)) // ' in the same output set and step; ' // &
              'netCDF output needs both components to rotate them to east and north')
      end if
      call flush_stack()
      capture_L = .false.
      keep_fst_L = .false.
   end subroutine out_ncout_end

   !> True while regular output is being captured.
   logical function out_ncout_active()
      implicit none

      out_ncout_active = capture_L
   end function out_ncout_active

   !> True while regular output is captured and FST output is off (ncout_format = 'NC'),
   !! except for the dynamics output of the run's last step.
   logical function out_ncout_skip_fst()
      implicit none

      out_ncout_skip_fst = capture_L .and. format_code == NCOUT_FORMAT_NC .and. .not. keep_fst_L
   end function out_ncout_skip_fst

   !> True at the step after which the time loop ends: the tests of gem_muststop that can
   !! be known in advance (the end of the forecast, or a step of Fcst_rstrt_S, at which
   !! CanAM's chunks end). A stop on wall-clock time (Lctl_cktimeleft_L) or app_isdone
   !! cannot be foreseen; GEM then restarts from its own restart files.
   logical function run_ends_now()
      use step_options, only: Step_kount, Step_total, Step_CMCdate0, Fcst_rstrt_S
      use init_options, only: Init_mode_L, Init_halfspan
      use cstv, only: Cstv_dt_8
      use timestr_mod, only: timestr_isstep, TIMESTR_MATCH
      implicit none

      run_ends_now = Step_kount == Step_total .and. .not. Init_mode_L
      if (Fcst_rstrt_S /= 'NIL') then
         if (Step_kount > 0 .and. (.not. Init_mode_L .or. Step_kount < Init_halfspan)) then
            run_ends_now = run_ends_now .or. &
                 timestr_isstep(Fcst_rstrt_S, Step_CMCdate0, real(Cstv_dt_8), Step_kount) == TIMESTR_MATCH
         end if
      end if
   end function run_ends_now

   !> Close the netCDF files (end of the run, every rank).
   subroutine out_ncout_terminate()
      implicit none

      if (enabled) call ncout_model_finalize()
   end subroutine out_ncout_terminate

   !> Capture one call of out_fstecr (same arguments), or flush the stack.
   !! GEM's flush calls (out_cfile, out_href) pass F_empty_stk_L = .true. with
   !! placeholder, possibly undefined, values for the other arguments: they must not be
   !! used, so nothing here is sized by them; the capture itself is in capture_planes.
   subroutine out_ncout_fstecr(fa, lminx, lmaxx, lminy, lmaxy, rf, nomvar, mul, add, kind, nkfa, ind_o, nk_o, &
                               F_empty_stk_L)
      implicit none

      character(len=*), intent(in) :: nomvar
      logical,          intent(in) :: F_empty_stk_L
      integer,          intent(in) :: lminx, lmaxx, lminy, lmaxy, nkfa, nk_o, kind
      integer,          intent(in) :: ind_o(*)
      real,             intent(in) :: fa(*), rf(*), mul, add

      if (.not. capture_L) return
      if (F_empty_stk_L) then
         call flush_stack()
         return
      end if
      if (nk_o < 1) return
      call capture_planes(fa, lminx, lmaxx, lminy, lmaxy, rf, nomvar, mul, add, kind, nkfa, ind_o, nk_o)
   end subroutine out_ncout_fstecr

   !> Classify, register, convert and stack the planes of one out_fstecr call.
   subroutine capture_planes(fa, lminx, lmaxx, lminy, lmaxy, rf, nomvar, mul, add, kind, nkfa, ind_o, nk_o)
      use glb_ld, only: l_ni, l_nj, G_nk
      use levels, only: Level_kind_ip1, Level_kind_diag
      implicit none

      character(len=*), intent(in) :: nomvar
      integer,          intent(in) :: lminx, lmaxx, lminy, lmaxy, nkfa, nk_o, kind
      integer,          intent(in) :: ind_o(nk_o)
      real,             intent(in) :: fa(lminx:lmaxx, lminy:lmaxy, nkfa), rf(nkfa), mul, add

      character(len=4) :: name
      character(len=64) :: units, std_name
      character(len=256) :: long_name
      integer :: level_class, k, i, j, pair, comp, ip, field
      integer, dimension(nk_o) :: level_index
      real(real64), dimension(nk_o) :: lev, ap, b
      real(real64) :: mul8, add8
      logical :: si, use_ab
      real(real32), dimension(:,:,:), allocatable :: values

      name = nomvar

      ! Level type and values
      lev = [(real(rf(ind_o(k)), real64), k = 1, nk_o)]
      use_ab = .false.
      if (kind == Level_kind_diag) then
         if (nk_o /= 1) call ncout_abort('out_ncout: ' // trim(name) // ' has several diagnostic levels')
         level_class = NCOUT_LEV_DIAG
      else if (kind == 2) then
         if (nk_o == 1 .and. lev(1) == 0.0_real64) then
            level_class = NCOUT_LEV_2D
         else
            level_class = NCOUT_LEV_PRESSURE
         end if
      else if (kind == 3) then
         level_class = NCOUT_LEV_CATEGORY
      else if (kind == Level_kind_ip1) then
         level_class = model_level_class(name, lev, nkfa, level_index)
         if (level_class == NCOUT_LEV_THERMO .and. have_ab) then
            ap = at(level_index)
            b = bt(level_index)
            use_ab = .true.
         else if (level_class == NCOUT_LEV_MOMENTUM .and. have_ab) then
            ap = am(level_index)
            b = bm(level_index)
            use_ab = .true.
         end if
      else
         write(long_name, '(a, i0)') 'out_ncout: unknown level kind for ' // trim(name) // ': ', kind
         call ncout_abort(trim(long_name))
      end if

      ! Units and attributes
      call describe(name, mul, add, mul8, add8, si, long_name, units, std_name)

      ! Register the field (every rank, same order)
      select case (level_class)
      case (NCOUT_LEV_2D, NCOUT_LEV_SURFACE)
         field = ncout_model_field(name, level_class, ctx_operation, ctx_freq, long_name=long_name, &
                                   units=units, standard_name=std_name)
      case (NCOUT_LEV_THERMO, NCOUT_LEV_MOMENTUM)
         if (use_ab .and. pref > 0.0_real64) then
            field = ncout_model_field(name, level_class, ctx_operation, ctx_freq, lev, ap, b, pref, &
                                      long_name=long_name, units=units, standard_name=std_name)
         else if (use_ab) then
            field = ncout_model_field(name, level_class, ctx_operation, ctx_freq, lev, ap, b, &
                                      long_name=long_name, units=units, standard_name=std_name)
         else
            field = ncout_model_field(name, level_class, ctx_operation, ctx_freq, lev, &
                                      long_name=long_name, units=units, standard_name=std_name)
         end if
      case default
         field = ncout_model_field(name, level_class, ctx_operation, ctx_freq, lev, &
                                   long_name=long_name, units=units, standard_name=std_name)
      end select

      ! Values of the planes, in the units of the netCDF file
      allocate(values(l_ni, l_nj, nk_o))
      do k = 1, nk_o
         if (si) then
            do j = 1, l_nj
               do i = 1, l_ni
                  values(i, j, k) = real(real(fa(i, j, ind_o(k)), real64) * mul8 + add8, real32)
               end do
            end do
         else
            ! Exactly as out_fstecr computes the FST values
            do j = 1, l_nj
               do i = 1, l_ni
                  values(i, j, k) = fa(i, j, ind_o(k)) * mul + add
               end do
            end do
         end if
      end do

      ! Wind components wait for their partner
      call find_pair(name, pair, comp)
      if (pair > 0) then
         ip = 0
         do k = 1, npending
            if (pending(k)%pair == pair .and. pending(k)%comp /= comp .and. &
                 pending(k)%level_class == level_class .and. pending(k)%nk == nk_o) then
               if (all(pending(k)%rf == lev)) ip = k
            end if
         end do
         if (ip == 0) then
            if (npending == size(pending)) call ncout_abort('out_ncout: too many unpaired wind components')
            npending = npending + 1
            pending(npending)%name = name
            pending(npending)%pair = pair
            pending(npending)%comp = comp
            pending(npending)%nk = nk_o
            pending(npending)%level_class = level_class
            pending(npending)%rf = lev
            pending(npending)%field = [(field, k = 1, nk_o)]
            pending(npending)%level = [(k, k = 1, nk_o)]
            call move_alloc(values, pending(npending)%values)
            return
         end if
         call push_rotated(pending(ip), field, values, comp)
         pending(ip:npending-1) = pending(ip+1:npending)
         npending = npending - 1
         return
      end if

      do k = 1, nk_o
         call push_plane(values(:, :, k), field, k)
      end do
   end subroutine capture_planes

   ! -----------------------------------------------------------------------------------

   !> First use: read the options and, if netCDF output is on, set everything up.
   subroutine init()
      use step_options, only: Step_runstrt_S, Step_leapyears_L
      use path, only: Path_output_S, Path_nml_S
      use out_options, only: Out3_etik_S
      use out3, only: Out3_iome, Out3_comm_io
      use out_mod, only: Out_reduc_l, Out_deet
      use ptopo, only: Ptopo_couleur, Ptopo_npex, Ptopo_npey
      use HORgrid_options, only: Grd_yinyang_L
      use glb_ld, only: l_minx, l_maxx, l_miny, l_maxy
      use lun, only: Lun_out
      use timestep, only: Timestep_sets
      implicit none

      integer, dimension(3) :: ymd
      integer :: hh, mm, ss, ios, npes
      real(real64) :: seconds

      initialised = .true.
      format_code = ncout_model_read_options(trim(Path_nml_S), Lun_out)
      call check_same_format()
      if (format_code == NCOUT_FORMAT_FST) return
      enabled = .true.

      if (.not. Grd_yinyang_L) call ncout_abort('out_ncout: inline netCDF output needs a Yin-Yang grid')
      if (Out_reduc_l) call ncout_abort('out_ncout: inline netCDF output does not support reduced output grids')
      if (Step_leapyears_L) then
         call ncout_abort('out_ncout: inline netCDF output uses the noleap calendar; set Step_leapyears_L = .false.')
      end if
      read(Step_runstrt_S, '(i4, i2, i2, 1x, i2, i2, i2)', iostat=ios) ymd, hh, mm, ss
      if (ios /= 0) call ncout_abort('out_ncout: cannot read the start date Step_runstrt_S = ' // trim(Step_runstrt_S))
      seconds = real(hh * 3600 + mm * 60 + ss, real64)

      ! Time step of the time axis: GEM's FST output interval Out_deet (set_sor), which is
      ! Step_dt except in the DCMIP small-planet cases, where FST times are scaled to Earth's
      call ncout_model_init(trim(Out3_etik_S), trim(Path_output_S) // '/netcdf', ymd, seconds, &
                            real(Out_deet, real64), (Out3_iome >= 0) .and. (Ptopo_couleur == 0), Out3_comm_io, &
                            Lun_out)

      ! Stack of local planes
      npes = max(1, min(Ptopo_npex, Ptopo_npey)**2)
      call stack_size(npes)
      allocate(stk(l_minx:l_maxx, l_miny:l_maxy, stk_size), stk_meta(stk_size))
      stk(:, :, :) = 0.0
      nstk = 0

      allocate(set_freq(Timestep_sets))
      set_freq(:) = ''
      call init_vertical()
      call init_wind_rotation()
   end subroutine init

   !> All ranks of both panels must have read the same output format (they read the same
   !! namelist file): stop otherwise, rather than hang in the collective operations.
   subroutine check_same_format()
      use path, only: Path_nml_S
      use, intrinsic :: iso_c_binding
      implicit none

      integer, dimension(2) :: codes, extremes
      integer :: err
      include 'mpif.h'
      include 'rpn_comm.inc'

      codes = [format_code, -format_code]
      call RPN_COMM_allreduce(codes, extremes, 2, 'MPI_INTEGER', 'MPI_MAX', 'MULTIGRID', err)
      if (extremes(1) /= -extremes(2)) then
         call ncout_abort('out_ncout: the ranks read different ncout_format values from ' // trim(Path_nml_S))
      end if
   end subroutine check_same_format

   !> Stack size: four planes per output rank, as a multiple of GEM's own stack.
   subroutine stack_size(npes_max)
      use out3, only: Out3_comm_setno
      use, intrinsic :: iso_c_binding
      implicit none

      integer, intent(in) :: npes_max !< Upper bound of the number of output ranks

      integer :: n
      include 'mpif.h'
      include 'rpn_comm.inc'

      n = RPN_COMM_io_pe_size(Out3_comm_setno)
      if (n < 1) n = npes_max
      stk_size = 4 * n
   end subroutine stack_size

   !> Hybrid level values and the ap, b coefficients of the model levels.
   subroutine init_vertical()
      use vGrid_Descriptors, only: vgrid_descriptor, vgd_get, vgd_free, VGD_OK
      use vgrid_wb, only: vgrid_wb_get
      implicit none

      type(vgrid_descriptor) :: vcoord
      integer, dimension(:), pointer :: ip1m
      real, dimension(:), pointer :: hm, ht
      real(real64), dimension(:), pointer :: a_m, b_m, a_t, b_t
      real(real64) :: p
      integer :: istat

      nullify(ip1m, hm, ht, a_m, b_m, a_t, b_t)
      istat = vgrid_wb_get('ref-m', vcoord, ip1m)
      if (associated(ip1m)) deallocate(ip1m)
      if (vgd_get(vcoord, 'VCDM - vertical coordinate (m)', hm, quiet=.true.) /= VGD_OK .or. &
          vgd_get(vcoord, 'VCDT - vertical coordinate (t)', ht, quiet=.true.) /= VGD_OK) then
         call ncout_abort('out_ncout: cannot get the model levels from the vertical grid descriptor')
      end if
      hybm = real(hm, real64)
      hybt = real(ht, real64)
      have_ab = vgd_get(vcoord, 'CA_M - vertical A coefficient (m)', a_m, quiet=.true.) == VGD_OK .and. &
                vgd_get(vcoord, 'CB_M - vertical B coefficient (m)', b_m, quiet=.true.) == VGD_OK .and. &
                vgd_get(vcoord, 'CA_T - vertical A coefficient (t)', a_t, quiet=.true.) == VGD_OK .and. &
                vgd_get(vcoord, 'CB_T - vertical B coefficient (t)', b_t, quiet=.true.) == VGD_OK
      if (have_ab) then
         have_ab = size(a_m) >= size(hybm) .and. size(b_m) >= size(hybm) .and. &
                   size(a_t) >= size(hybt) .and. size(b_t) >= size(hybt)
      end if
      if (have_ab) then
         am = a_m(1:size(hybm))
         bm = b_m(1:size(hybm))
         at = a_t(1:size(hybt))
         bt = b_t(1:size(hybt))
      end if
      if (vgd_get(vcoord, 'PREF - reference pressure', p, quiet=.true.) == VGD_OK) pref = p
      istat = vgd_free(vcoord)
      if (associated(hm)) deallocate(hm)
      if (associated(ht)) deallocate(ht)
      if (associated(a_m)) deallocate(a_m)
      if (associated(b_m)) deallocate(b_m)
      if (associated(a_t)) deallocate(a_t)
      if (associated(b_t)) deallocate(b_t)
   end subroutine init_vertical

   !> 2x2 rotation from the panel's grid directions to east and north at each local point.
   !! gdlluvfuv is linear, so rotating unit vectors gives its matrix (as the Phase 2 weight
   !! generator does).
   subroutine init_wind_rotation()
      use glb_ld, only: l_ni, l_nj
      use geomh, only: geomh_latrx, geomh_lonrx
      use HORgrid_options, only: Grd_local_gid
      implicit none

      real, dimension(l_ni, l_nj) :: uin, vin, uout, vout, lat, lon
      integer :: err
      integer, external :: gdlluvfuv

      allocate(r11(l_ni, l_nj), r12(l_ni, l_nj), r21(l_ni, l_nj), r22(l_ni, l_nj))
      lat(:, :) = geomh_latrx(1:l_ni, 1:l_nj)
      lon(:, :) = geomh_lonrx(1:l_ni, 1:l_nj)
      uin = 1.0 ; vin = 0.0
      err = gdlluvfuv(Grd_local_gid, uout, vout, uin, vin, lat, lon, l_ni * l_nj)
      if (err < 0) call ncout_abort('out_ncout: gdlluvfuv failed')
      r11 = real(uout, real64)
      r21 = real(vout, real64)
      uin = 0.0 ; vin = 1.0
      err = gdlluvfuv(Grd_local_gid, uout, vout, uin, vin, lat, lon, l_ni * l_nj)
      if (err < 0) call ncout_abort('out_ncout: gdlluvfuv failed')
      r12 = real(uout, real64)
      r22 = real(vout, real64)
   end subroutine init_wind_rotation

   !> Class of a call on model levels: thermodynamic or momentum levels (found by value),
   !! or the single plane at the surface. level_index returns the index of each level in
   !! the descriptor's arrays.
   integer function model_level_class(name, levels, nkfa, level_index)
      use glb_ld, only: G_nk
      implicit none

      character(len=*),           intent(in)  :: name
      real(real64), dimension(:), intent(in)  :: levels
      integer,                    intent(in)  :: nkfa
      integer, dimension(:),      intent(out) :: level_index

      integer, dimension(size(levels)) :: it, im
      integer :: k
      logical :: in_t, in_m

      level_index(:) = 0
      ! A 2-D field in model-level output (out_gmm writes it at hybrid level 0)
      if (size(levels) == 1 .and. nkfa == 1 .and. levels(1) == 0.0_real64) then
         model_level_class = NCOUT_LEV_2D
         return
      end if
      if (size(levels) == 1 .and. nkfa == 1 .and. levels(1) == hybt(G_nk + 1)) then
         model_level_class = NCOUT_LEV_SURFACE
         return
      end if
      do k = 1, size(levels)
         it(k) = findloc(hybt(1:G_nk + 1), levels(k), dim=1)
         im(k) = findloc(hybm(1:G_nk + 1), levels(k), dim=1)
      end do
      in_t = all(it > 0)
      in_m = all(im > 0)
      if (in_t .and. (.not. in_m .or. size(levels) == 1)) then
         model_level_class = NCOUT_LEV_THERMO
         level_index = it
      else if (in_m .and. .not. in_t) then
         model_level_class = NCOUT_LEV_MOMENTUM
         level_index = im
      else if (in_t .and. in_m) then
         ! Ambiguous (only if the two level sets coincide): thermodynamic
         model_level_class = NCOUT_LEV_THERMO
         level_index = it
      else
         call ncout_abort('out_ncout: levels of ' // trim(name) // ' are neither momentum nor thermodynamic levels')
         model_level_class = 0
      end if
   end function model_level_class

   !> Units and attributes of a variable. For GEM dynamics fields whose FST output uses a
   !! non-SI unit by default (degC, knots, dam, hPa), the netCDF values are computed in SI
   !! units directly from the model values (si = .true., with mul8, add8); any other
   !! field gets exactly the FST values (si = .false.), with units only when known.
   subroutine describe(name, mul, add, mul8, add8, si, long_name, units, std_name)
      use tdpack, only: grav_8, tcdk_8, knams_8
      use phy_itf, only: phymeta, phy_getmeta
      implicit none

      character(len=*),   intent(in)  :: name
      real,               intent(in)  :: mul, add
      real(real64),       intent(out) :: mul8, add8
      logical,            intent(out) :: si
      character(len=*),   intent(out) :: long_name, units, std_name

      type(phymeta) :: pmeta
      real :: def_mul, def_add
      logical :: known

      mul8 = 1.0_real64
      add8 = 0.0_real64
      si = .false.
      long_name = ''
      units = ''
      std_name = ''

      if (ctx_component == 'REGPHY') then
         if (phy_getmeta(pmeta, name, F_npath='O', F_bpath='PVED', F_quiet=.true.) > 0) then
            long_name = pmeta%desc
         end if
         return
      end if

      ! Dynamics: GEM's default FST conversion (set_var.F90), and the SI description
      known = .true.
      def_mul = 1.0
      def_add = 0.0
      select case (name)
      case ('UU')
         def_mul = 1.0 / knams_8
         long_name = 'eastward wind' ; units = 'm s-1' ; std_name = 'eastward_wind'
      case ('VV')
         def_mul = 1.0 / knams_8
         long_name = 'northward wind' ; units = 'm s-1' ; std_name = 'northward_wind'
      case ('UV')
         def_mul = 1.0 / knams_8
         long_name = 'wind speed' ; units = 'm s-1' ; std_name = 'wind_speed'
      case ('TT')
         def_add = -tcdk_8
         long_name = 'air temperature' ; units = 'K' ; std_name = 'air_temperature'
      case ('VT')
         def_add = -tcdk_8
         long_name = 'virtual temperature' ; units = 'K' ; std_name = 'virtual_temperature'
      case ('TD')
         def_add = -tcdk_8
         long_name = 'dew point temperature' ; units = 'K' ; std_name = 'dew_point_temperature'
      case ('TH')
         long_name = 'potential temperature' ; units = 'K' ; std_name = 'air_potential_temperature'
      case ('ES')
         long_name = 'dew point depression' ; units = 'K'
      case ('HU')
         long_name = 'specific humidity' ; units = 'kg kg-1' ; std_name = 'specific_humidity'
      case ('HR')
         long_name = 'relative humidity' ; units = '1' ; std_name = 'relative_humidity'
      case ('GZ')
         def_mul = 0.1 / grav_8
         long_name = 'geopotential height' ; units = 'm' ; std_name = 'geopotential_height'
      case ('ME')
         def_mul = 1.0 / grav_8
         long_name = 'surface altitude' ; units = 'm' ; std_name = 'surface_altitude'
      case ('MX')
         long_name = 'surface geopotential' ; units = 'm2 s-2' ; std_name = 'surface_geopotential'
      case ('PX')
         def_mul = .01
         long_name = 'air pressure' ; units = 'Pa' ; std_name = 'air_pressure'
      case ('P0')
         def_mul = .01
         long_name = 'surface air pressure' ; units = 'Pa' ; std_name = 'surface_air_pressure'
      case ('PT')
         def_mul = .01
         long_name = 'air pressure at the model top' ; units = 'Pa'
      case ('PN')
         def_mul = .01
         long_name = 'air pressure at mean sea level' ; units = 'Pa' ; std_name = 'air_pressure_at_mean_sea_level'
      case ('WW')
         long_name = 'vertical velocity (omega)' ; units = 'Pa s-1' ; std_name = 'lagrangian_tendency_of_air_pressure'
      case ('LA')
         long_name = 'latitude' ; units = 'degrees_north'
      case ('LO')
         long_name = 'longitude' ; units = 'degrees_east'
      case default
         known = .false.
      end select
      if (.not. known) return

      if (mul == def_mul .and. add == def_add) then
         ! GEM's default conversion: SI values from the model values. The physical
         ! quantities are the same; only GZ changes meaning slightly (geopotential / g).
         select case (name)
         case ('GZ', 'ME')
            mul8 = 1.0_real64 / grav_8
         case default
            mul8 = 1.0_real64
         end select
         add8 = 0.0_real64
         si = .true.
      else
         ! A conversion set in outcfg.out: keep it, without units
         units = ''
         std_name = ''
      end if
   end subroutine describe

   !> Wind pair and component of a variable name (0 if not a wind component).
   subroutine find_pair(name, pair, comp)
      implicit none

      character(len=*), intent(in)  :: name
      integer,          intent(out) :: pair, comp

      integer :: p, c

      pair = 0
      comp = 0
      do p = 1, NPAIR
         do c = 1, 2
            if (WIND_PAIRS(c, p) == name) then
               pair = p
               comp = c
               return
            end if
         end do
      end do
   end subroutine find_pair

   !> Rotate a wind pair to east and north, and stack u then v.
   subroutine push_rotated(held, field, values, comp)
      use glb_ld, only: l_ni, l_nj
      implicit none

      type(pending_t),                intent(in) :: held   !< The component that arrived first
      integer,                        intent(in) :: field  !< Field of the component just arrived
      real(real32), dimension(:,:,:), intent(in) :: values !< Values of the component just arrived
      integer,                        intent(in) :: comp   !< Component just arrived (1 u, 2 v)

      real(real32), dimension(l_ni, l_nj) :: ue, vn
      real(real64) :: u, v
      integer :: i, j, k, field_u, field_v

      if (comp == 2) then
         field_u = held%field(1)
         field_v = field
      else
         field_u = field
         field_v = held%field(1)
      end if
      do k = 1, held%nk
         do j = 1, l_nj
            do i = 1, l_ni
               if (comp == 2) then
                  u = held%values(i, j, k) ; v = values(i, j, k)
               else
                  u = values(i, j, k) ; v = held%values(i, j, k)
               end if
               ue(i, j) = real(r11(i, j) * u + r12(i, j) * v, real32)
               vn(i, j) = real(r21(i, j) * u + r22(i, j) * v, real32)
            end do
         end do
         call push_plane(ue, field_u, k)
         call push_plane(vn, field_v, k)
      end do
   end subroutine push_rotated

   !> Put one plane on the stack; flush it when full.
   subroutine push_plane(values, field, level)
      use glb_ld, only: l_ni, l_nj
      implicit none

      real(real32), dimension(:,:), intent(in) :: values !< (l_ni, l_nj)
      integer,                      intent(in) :: field  !< Field index
      integer,                      intent(in) :: level  !< Level index

      nstk = nstk + 1
      stk(1:l_ni, 1:l_nj, nstk) = values
      stk_meta(nstk)%field = field
      stk_meta(nstk)%level = level
      stk_meta(nstk)%step = ctx_step
      stk_meta(nstk)%start_step = ctx_start
      if (nstk == stk_size) call flush_stack()
   end subroutine push_plane

   !> Collect the stack and write it (every rank).
   !! The netCDF grid is the part of the output grid inside the physics domain: GEM's
   !! dynamics output covers the whole panel (G_ni x G_nj), its physics output leaves out
   !! the Grd_bsc_ext1 points on each side (itf_phy_output), which are there only to
   !! de-stagger u and v for the physics. They are outside the panel's own part of the
   !! sphere (yy_weight 0), so cutting them from the dynamics output loses nothing.
   subroutine flush_stack()
      use out_mod, only: Out_gridi0, Out_gridin, Out_gridj0, Out_gridjn
      use glb_ld, only: G_ni, G_nj
      use HORgrid_options, only: Grd_bsc_ext1
      implicit none

      integer, dimension(:), allocatable :: kmine
      real(real32), dimension(:,:,:), allocatable :: data
      integer, dimension(4) :: w
      character(len=160) :: msg

      if (nstk == 0) return
      w = [max(Out_gridi0, 1 + Grd_bsc_ext1), min(Out_gridin, G_ni - Grd_bsc_ext1), &
           max(Out_gridj0, 1 + Grd_bsc_ext1), min(Out_gridjn, G_nj - Grd_bsc_ext1)]
      if (w(2) < w(1) .or. w(4) < w(3)) then
         write(msg, '(a, 4i6, a)') 'output window ', Out_gridi0, Out_gridin, Out_gridj0, Out_gridjn, &
                                   ' has no point inside the physics domain'
         call ncout_abort('out_ncout: ' // trim(msg))
      end if
      if (.not. grid_done) then
         window = w
         call collect_grid()
         grid_done = .true.
      end if
      if (any(window /= w)) then
         write(msg, '(a, 4i6, a, 4i6)') 'output window ', Out_gridi0, Out_gridin, Out_gridj0, Out_gridjn, &
                                        ' gives a netCDF grid other than ', window
         call ncout_abort('out_ncout: ' // trim(msg) // '; inline netCDF output needs one output grid')
      end if
      call collect(nstk, stk, kmine, data)
      if (allocated(kmine)) call ncout_model_write(stk_meta(1:nstk), kmine, data)
      nstk = 0
   end subroutine flush_stack

   !> Gather planes of the local stack on the output ranks; the Yin output ranks get the
   !! whole Yin-Yang planes of the output window (kmine: their stack indices).
   subroutine collect(nplanes, src, kmine, data)
      use glb_ld, only: G_ni, G_nj
      use out3, only: Out3_iome, Out3_comm_setno, Out3_comm_id
      use ptopo, only: Ptopo_couleur
      use, intrinsic :: iso_c_binding
      implicit none

      integer,                                      intent(in)  :: nplanes
      real(real32), dimension(:,:,:),               intent(in)  :: src
      integer, dimension(:), allocatable,           intent(out) :: kmine
      real(real32), dimension(:,:,:), allocatable,  intent(out) :: data

      real(real32), dimension(:,:,:), allocatable :: glb
      real(real32), dimension(:,:), allocatable :: part
      integer, dimension(:), allocatable :: zlist
      integer :: nz, err, stat, m, n, nis, njs, i0, in, j0, jn, npes
      integer, parameter :: TAG = 402
      include 'mpif.h'
      include 'rpn_comm.inc'

      i0 = window(1) ; in = window(2) ; j0 = window(3) ; jn = window(4)
      nis = in - i0 + 1
      njs = jn - j0 + 1
      npes = stk_size / 4
      nz = (nplanes + npes - 1) / npes
      if (Out3_iome >= 0) then
         allocate(glb(G_ni, G_nj, nz), zlist(nz))
      else
         allocate(glb(1, 1, 1), zlist(1))
      end if
      zlist(:) = -1
      err = RPN_COMM_shuf_ezcoll(Out3_comm_setno, Out3_comm_id, glb, nz, src, nplanes, zlist)
      if (Out3_iome < 0) return

      n = count(zlist > 0)
      if (Ptopo_couleur == 0) then
         allocate(kmine(n), data(nis, 2 * njs, n))
         allocate(part(nis, njs))
         n = 0
         do m = 1, nz
            if (zlist(m) <= 0) cycle
            n = n + 1
            kmine(n) = zlist(m)
            data(:, 1:njs, n) = glb(i0:in, j0:jn, m)
            call RPN_COMM_recv(part, nis * njs, 'MPI_REAL', 1, TAG, 'GRIDPEERS', stat, err)
            data(:, njs+1:2*njs, n) = part
         end do
      else
         allocate(part(nis, njs))
         do m = 1, nz
            if (zlist(m) <= 0) cycle
            part(:, :) = glb(i0:in, j0:jn, m)
            call RPN_COMM_send(part, nis * njs, 'MPI_REAL', 0, TAG, 'GRIDPEERS', err)
         end do
      end if
   end subroutine collect

   !> Gather the grid: centres, corners, cell areas and the Yin-Yang overlap weight.
   !! Centres and corners are computed in double precision from GEM's own definition of
   !! the panel grid (global rotated coordinates G_xg_8, G_yg_8 and rotation Grd_rot_8),
   !! so they depend only on the global index, not on the MPI layout; corners are at the
   !! midpoints of neighbouring rotated coordinates, as GEM's u and v positions are. Each
   !! quantity travels as two real32 planes (hi, lo = x - hi), which the writers add back
   !! up (canam_ncout_model_mod, ncout_model_set_grid).
   subroutine collect_grid()
      use glb_ld, only: l_minx, l_maxx, l_miny, l_maxy, l_ni, l_nj, G_xg_8, G_yg_8
      use geomh, only: geomh_hx_8, geomh_hy_8, geomh_cy_8, geomh_mask_8
      use dcst, only: Dcst_rayt_8
      use HORgrid_options, only: Grd_rot_8
      use ptopo, only: Ptopo_gindx, Ptopo_myproc
      implicit none

      integer, parameter :: NQ = 12, NGRID = 2 * NQ
      real(real64), dimension(l_ni, l_nj, NQ) :: q
      real(real32), dimension(:,:,:), allocatable :: g
      integer, dimension(:), allocatable :: kmine
      real(real32), dimension(:,:,:), allocatable :: data
      integer, dimension(4), parameter :: di = [-1, 1, 1, -1], dj = [-1, -1, 1, 1]
      real(real64) :: xr, yr
      integer :: i, j, c, m, ig, jg, offi, offj

      ! Planes: lon, lat, the 4 corner longitudes, the 4 corner latitudes (corners
      ! south-west, south-east, north-east, north-west), cell area, overlap weight
      offi = Ptopo_gindx(1, Ptopo_myproc + 1) - 1
      offj = Ptopo_gindx(3, Ptopo_myproc + 1) - 1
      do j = 1, l_nj
         jg = offj + j
         do i = 1, l_ni
            ig = offi + i
            call rotated_to_geographic(G_xg_8(ig), G_yg_8(jg), q(i, j, 1), q(i, j, 2))
            do c = 1, 4
               xr = 0.5_real64 * (G_xg_8(ig) + G_xg_8(ig + di(c)))
               yr = 0.5_real64 * (G_yg_8(jg) + G_yg_8(jg + dj(c)))
               call rotated_to_geographic(xr, yr, q(i, j, 2 + c), q(i, j, 6 + c))
            end do
         end do
      end do
      ! Cell area as the physics computes DXDY (itf_phy_geom.F90), and GEM's overlap weight
      do j = 1, l_nj
         q(:, j, 11) = geomh_hx_8 * geomh_hy_8 * Dcst_rayt_8**2 * geomh_cy_8(j)
      end do
      q(:, :, 12) = geomh_mask_8(1:l_ni, 1:l_nj)

      allocate(g(l_minx:l_maxx, l_miny:l_maxy, NGRID))
      g(:, :, :) = 0.0
      do m = 1, NQ
         g(1:l_ni, 1:l_nj, 2*m-1) = real(q(:, :, m), real32)
         g(1:l_ni, 1:l_nj, 2*m)   = real(q(:, :, m) - real(g(1:l_ni, 1:l_nj, 2*m-1), real64), real32)
      end do
      call collect(NGRID, g, kmine, data)
      if (allocated(kmine)) call ncout_model_set_grid(NGRID, kmine, data)

   contains

      !> Geographic longitude in [-180, 180) and latitude (degrees) of a point of the
      !! panel's rotated grid (radians): GEM's rotation takes geographic to rotated
      !! Cartesian coordinates (HORgrid_options), so its transpose goes back.
      subroutine rotated_to_geographic(x, y, lon, lat)
         real(real64), intent(in)  :: x, y
         real(real64), intent(out) :: lon, lat
         real(real64), parameter :: RAD2DEG = 180.0_real64 / acos(-1.0_real64)
         real(real64), dimension(3) :: r, e

         r = [cos(y) * cos(x), cos(y) * sin(x), sin(y)]
         e = matmul(transpose(Grd_rot_8), r)
         lat = RAD2DEG * asin(max(-1.0_real64, min(1.0_real64, e(3))))
         lon = RAD2DEG * atan2(e(2), e(1))
         if (lon >= 180.0_real64) lon = lon - 360.0_real64
      end subroutine rotated_to_geographic
   end subroutine collect_grid

   !> Frequency token of a GEM step set, from its list of steps.
   function set_frequency(j) result(token)
      use timestep, only: Timestep_tbl, Timestep_max
      use step_options, only: Step_runstrt_S
      use out_mod, only: Out_deet
      implicit none

      integer, intent(in) :: j            !< Step set index
      character(len=16)   :: token        !< Frequency token

      integer, dimension(:), allocatable :: steps, d
      integer :: n, k, hh, mm, ss, ios, nmon, m, mprev
      integer, dimension(3) :: ymd0, ymd
      integer(kind=8) :: seconds
      real(real64) :: start_seconds, days, tod
      logical :: monthly

      if (j < 1 .or. j > size(set_freq)) call ncout_abort('out_ncout: step set out of range')
      if (len_trim(set_freq(j)) > 0) then
         token = set_freq(j)
         return
      end if
      n = Timestep_max(j)
      if (n <= 1) then
         token = NCOUT_FREQ_FIXED
         set_freq(j) = token
         return
      end if
      steps = Timestep_tbl(1:n, j)
      call sort_int(steps)
      d = steps(2:n) - steps(1:n-1)
      if (all(d == d(1))) then
         seconds = nint(real(d(1), real64) * real(Out_deet, real64), kind=8)
         if (mod(seconds, 86400_8) == 0) then
            token = ncout_freq_token(int(seconds / 86400_8), 'day')
         else if (mod(seconds, 3600_8) == 0) then
            token = ncout_freq_token(int(seconds / 3600_8), 'hour')
         else
            token = ncout_freq_token(d(1), 'step')
         end if
      else
         ! Monthly sets: every step at 00:00 on the first of a month, the same number of
         ! months apart
         read(Step_runstrt_S, '(i4, i2, i2, 1x, i2, i2, i2)', iostat=ios) ymd0, hh, mm, ss
         if (ios /= 0) call ncout_abort('out_ncout: cannot read Step_runstrt_S = ' // trim(Step_runstrt_S))
         start_seconds = real(hh * 3600 + mm * 60 + ss, real64)
         monthly = .true.
         nmon = -1
         mprev = 0
         do k = 1, n
            days = real(steps(k), real64) * real(Out_deet, real64) / 86400.0_real64
            ymd = ncout_noleap_date(ymd0, start_seconds, days)
            tod = modulo(start_seconds + days * 86400.0_real64, 86400.0_real64)
            if (ymd(3) /= 1 .or. (tod > 0.5_real64 .and. tod < 86399.5_real64)) monthly = .false.
            m = ymd(1) * 12 + ymd(2)
            if (k > 1) then
               if (nmon < 0) nmon = m - mprev
               if (m - mprev /= nmon) monthly = .false.
            end if
            mprev = m
         end do
         if (monthly .and. nmon > 0) then
            if (mod(nmon, 12) == 0) then
               token = ncout_freq_token(nmon / 12, 'year')
            else
               token = ncout_freq_token(nmon, 'month')
            end if
         else
            ! Irregular: name the files after the shortest interval
            token = ncout_freq_token(minval(d), 'step')
         end if
      end if
      set_freq(j) = token
   end function set_frequency

   !> Sort integers in increasing order (short lists).
   subroutine sort_int(a)
      implicit none

      integer, dimension(:), intent(inout) :: a

      integer :: i, j, t

      do i = 2, size(a)
         t = a(i)
         j = i - 1
         do while (j >= 1)
            if (a(j) <= t) exit
            a(j + 1) = a(j)
            j = j - 1
         end do
         a(j + 1) = t
      end do
   end subroutine sort_int

#else

   ! Stub for GEM without CanAM: no netCDF output, FST output unchanged.

   subroutine out_ncout_begin(F_component_S, F_step)
      implicit none
      character(len=*), intent(in) :: F_component_S
      integer,          intent(in) :: F_step
   end subroutine out_ncout_begin

   subroutine out_ncout_set(F_stepset, F_operation_S, F_start_step)
      implicit none
      integer,          intent(in) :: F_stepset
      character(len=*), intent(in) :: F_operation_S
      integer,          intent(in) :: F_start_step
   end subroutine out_ncout_set

   subroutine out_ncout_end()
      implicit none
   end subroutine out_ncout_end

   logical function out_ncout_active()
      implicit none
      out_ncout_active = .false.
   end function out_ncout_active

   logical function out_ncout_skip_fst()
      implicit none
      out_ncout_skip_fst = .false.
   end function out_ncout_skip_fst

   subroutine out_ncout_terminate()
      implicit none
   end subroutine out_ncout_terminate

   subroutine out_ncout_fstecr(fa, lminx, lmaxx, lminy, lmaxy, rf, nomvar, mul, add, kind, nkfa, ind_o, nk_o, &
                               F_empty_stk_L)
      implicit none
      character(len=*), intent(in) :: nomvar
      logical,          intent(in) :: F_empty_stk_L
      integer,          intent(in) :: lminx, lmaxx, lminy, lmaxy, nkfa, nk_o, kind
      integer,          intent(in) :: ind_o(*)
      real,             intent(in) :: fa(*), rf(*), mul, add
   end subroutine out_ncout_fstecr

#endif

end module out_ncout
