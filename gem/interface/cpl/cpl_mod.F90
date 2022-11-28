!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module cpl_mod
  implicit none

  logical :: cpl_ocn_L             ! Activate coupling with ocean
  logical :: cpl_rstn_L            ! Restart logic
  logical :: cpl_init_L = .false.  ! Initialization check

  !Global and Physics grid dimensions
  integer :: cpl_drv_gni, cpl_drv_gnj, cpl_drv_lni, cpl_drv_lnj
  integer :: cpl_drv_i0,  cpl_drv_j0,  cpl_drv_in,  cpl_drv_jn
  integer :: cpl_drv_gnk, cpl_ntrac

  integer :: cpl_minx, cpl_maxx, cpl_miny, cpl_maxy

  integer :: cpl_myproc

  integer :: iosic, iowat, ico2

  real    :: cpl_drv_delt

  ! Coupler-init field arrays indices
  integer :: ind_flnd = 0
  integer :: ind_flku = 0
  integer :: ind_dlat = 0
  integer :: ind_dlon = 0
  integer :: ind_dxdy = 0
  integer :: cpl_init_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_init_names
  real, allocatable, target, dimension(:, :, :) :: cpl_init_vars

  ! Coupler-in field array indices
  integer :: ind_ufso = 0
  integer :: ind_vfso = 0
  integer :: ind_ufsi = 0
  integer :: ind_vfsi = 0
  integer :: ind_fsgo = 0
  integer :: ind_fsgi = 0
  integer :: ind_bego = 0
  integer :: ind_begi = 0
  integer :: ind_rail = 0
  integer :: ind_snol = 0
  integer :: ind_bwgo = 0
  integer :: ind_bwgi = 0
  integer :: ind_slim = 0
  integer :: ind_swal = 0
  integer :: ind_psll = 0
  integer :: ind_xsrf = 0
  integer :: cpl_in_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_in_names
  real, allocatable, target, dimension(:, :, :) :: cpl_in_vars

  ! Coupler-out field array indices
  integer :: ind_sicn = 0
  integer :: ind_sic  = 0
  integer :: ind_snot = 0
  integer :: ind_gtt  = 0
  integer :: ind_gtx  = 0
  integer :: ind_fco2 = 0
  integer :: cpl_out_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_out_names
  real, allocatable, target, dimension(:, :, :) :: cpl_out_vars

end module
