!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module cpl_gem_vars
  implicit none

  logical :: cpl_ocn_L = .false.   ! Activate coupling with ocean
  logical :: cpl_rstn_L            ! Restart logic

  ! Global and Physics grid dimensions
  integer :: cpl_phy_gni, cpl_phy_gnj, cpl_phy_lni, cpl_phy_lnj
  integer :: cpl_lni_max, cpl_lnj_max
  integer :: cpl_lcl_i0, cpl_lcl_j0
  integer :: cpl_drv_gnk

  integer :: cpl_myproc
  integer :: cpl_numproc
  integer :: cpl_ptopo_color

  logical :: Grd_yinyang_L

  real    :: cpl_drv_delt

  integer, allocatable, dimension(:, :) :: glb_i0_j0

  ! MPI RMA communication variables (in dev)
  real, pointer, dimension(:) :: cpl_comm_data
  integer :: cpl_window

  ! Coupler-init field arrays indices
  integer :: ind_flnd = 0
  integer :: ind_flkr = 0
  integer :: ind_flku = 0
  integer :: cpl_init_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_init_bus_names
  character(len=16), allocatable, dimension(:)  :: cpl_init_xch_names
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
  integer :: ind_co2s = 0
  integer :: ind_rivo = 0
  integer :: ind_rof = 0
  integer :: ind_rofo = 0
  integer :: ind_bwgk = 0
  integer :: ind_bwgl = 0
  integer :: ind_qfso = 0
  integer :: cpl_send_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_send_bus_names
  character(len=16), allocatable, dimension(:)  :: cpl_send_xch_names
  real, allocatable, target, dimension(:, :, :) :: cpl_send_vars

  ! Coupler-out field array indices
  integer :: ind_sicn = 0
  integer :: ind_sic  = 0
  integer :: ind_snot = 0
  integer :: ind_gtt  = 0
  integer :: ind_gtx  = 0
  integer :: ind_fco2 = 0
  integer :: cpl_recv_nvars = 0

  character(len=16), allocatable, dimension(:)  :: cpl_recv_bus_names
  character(len=16), allocatable, dimension(:)  :: cpl_recv_xch_names
  real, allocatable, target, dimension(:, :, :) :: cpl_recv_vars

  real :: xlon1, xlat1, xlon2, xlat2
  real, dimension(3, 3) :: rot_matrix

  ! Model sizes and indices from Physics
  integer :: im, iulak, iowat, iosic

end module
