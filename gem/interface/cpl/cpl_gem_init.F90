!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 integer function cpl_gem_init (F_path_S, F_print_L, F_unout, F_dateo, F_dt,   &
                                F_ni, F_nj, F_phy_gni, F_phy_gnj, F_nk,        &
                                F_phy_i0, F_phy_j0, phy_lcl_gid, phy_glb_gid,  &
                                F_im, F_iulak, F_iowat, F_iosic, F_biogeochem_l, F_cplocn_l)
   use cpl_gem_vars
   use wb_itf_mod,       only: WB_OK, wb_get
   use hgrid_wb,         only: hgrid_wb_get
   use mpi
   use ezgrid_mod,       only: ezgrid_find_ij0
   use rpn_comm_itf_mod, only: RPN_COMM_GRID, RPN_COMM_comm
   use iso_c_binding,    only: c_f_pointer, c_ptr

   implicit none

   ! ROUTINE ARGS
   !--- intent(in)
   character(len=*), intent(in) :: F_path_S
   logical, intent(in)          :: F_print_L
   integer, intent(in)          :: F_dateo, F_unout, F_nk, F_ni, F_nj, &
                                   F_phy_gni, F_phy_gnj, F_phy_i0, F_phy_j0
   integer, intent(in)          :: phy_lcl_gid, phy_glb_gid
   integer, intent(in)          :: F_im, F_iulak, F_iowat, F_iosic
   logical, intent(in)          :: F_biogeochem_l, F_cplocn_l
   real   , intent(in)          :: F_dt

   ! LOCAL
   integer :: p_lcl_i0, p_lcl_j0, p_lni, p_lnj
   integer :: istat
   integer :: nvars
   integer, parameter :: maxvars = 30
   character(len=16), dimension(maxvars) :: vars_btmp
   character(len=16), dimension(maxvars) :: vars_ctmp
   integer, allocatable, dimension(:, :) :: lcl_i0_j0
   integer, dimension(2,2)        :: lcl_dim, glb_max_dim
   integer(kind=MPI_ADDRESS_KIND) :: winsize
   type(c_ptr), save :: basepntr
   integer :: sizeofreal
   integer :: disp_unit
   integer :: cpl_COMM

#define CPL_VAR(ivar, BNAME, CNAME, DESC) nvars = nvars + 1 ; ivar = nvars ; \
   vars_btmp(ivar) = BNAME ; vars_ctmp(ivar) = CNAME

   cpl_gem_init = -1

   cpl_drv_gnk = F_nk     ; cpl_drv_delt = F_dt
   cpl_phy_lni = F_ni     ; cpl_phy_lnj  = F_nj
   cpl_phy_gni = F_phy_gni; cpl_phy_gnj  = F_phy_gnj
   cpl_lcl_i0  = F_phy_i0 ; cpl_lcl_j0   = F_phy_j0

   im = F_im; iosic = F_iosic; iowat = F_iowat; iulak = F_iulak

   call rpn_comm_rank(RPN_COMM_GRID, cpl_myproc, istat)
   call rpn_comm_size(RPN_COMM_GRID, cpl_numproc, istat)

   !Setup coupler_init fields' array indices and names
   nvars = 0
   CPL_VAR(ind_flnd, 'FLNDROW', 'FLND', 'Land mask')
   CPL_VAR(ind_flku, 'FLKUROW', 'FLKU', 'Unresolved Lake Fraction')
   CPL_VAR(ind_flkr, 'FLKRROW', 'FLKR', 'Resolved Lake Fraction')
   cpl_init_nvars = nvars
   ! Allocate memory space for the 2D coupler_in array
   allocate(cpl_init_bus_names(cpl_init_nvars), cpl_init_xch_names(cpl_init_nvars))
   cpl_init_bus_names(1:cpl_init_nvars) = vars_btmp(1:cpl_init_nvars)
   cpl_init_xch_names(1:cpl_init_nvars) = vars_ctmp(1:cpl_init_nvars)

   !Setup coupler_in fields' array indices and names
   ! Fields sent from the atmosphere to the coupler
   nvars = 0
   CPL_VAR(ind_ufso, 'UFSOROL',  'UFSO', 'atm-ocn wind stress (x)')
   CPL_VAR(ind_vfso, 'VFSOROL',  'VFSO', 'atm-ocn wind stress (y)')
   CPL_VAR(ind_ufsi, 'UFSIROL',  'UFSI', 'atm-ice wind stress (x)')
   CPL_VAR(ind_vfsi, 'VFSIROL',  'VFSI', 'atm-ice wind stress (y)')
   CPL_VAR(ind_fsgo, 'FSGOROL',  'FSGO', 'solar heat flux over ocean')
   CPL_VAR(ind_fsgi, 'FSGIROL',  'FSGI', 'solar heat flux over ice')
   CPL_VAR(ind_bego, 'BEGOROL',  'BEGO', 'total heat flux over ocean')
   CPL_VAR(ind_begi, 'BEGIROL',  'BEGI', 'total heat flux over sea ice')
   CPL_VAR(ind_rail, 'RAINSROL', 'RAIN', 'total liquid precipitation')
   CPL_VAR(ind_snol, 'SNOWSROL', 'SNOW', 'total solid precipitation')
   CPL_VAR(ind_bwgo, 'BWGOROL',  'BWGO', 'ocean freshwater budge (P-E)')
   CPL_VAR(ind_bwgi, 'BWGIROL',  'BWGI', 'sea ice fresh water budget')
   CPL_VAR(ind_slim, 'SLIMROL',  'SLIM', 'non-solar sensitivity to temperature over sea ice')
   CPL_VAR(ind_swal, 'SWAROL',   'SWMX', 'mixed 10 meter wind')
   CPL_VAR(ind_psll, 'PMSLROL',  'PMSL', 'mean sea level pressure')
   if (F_biogeochem_l) then
     CPL_VAR(ind_co2s, 'CO2SRFROL','CO2 ', 'atm co2 concentration')
   end if
   CPL_VAR(ind_rof,  'ROFROL',   'ROF ', 'total runoff')
   CPL_VAR(ind_rofo, 'ROFOROL',  'ROFO', 'overland runoff')
   ! Other fields needed for conservation of fresh water with lakes
   CPL_VAR(ind_bwgk, 'BWGKROL',  'BWGK', 'Net lake freshwater budget')
   CPL_VAR(ind_bwgl, 'BWGLROL',  'BWGL', 'Net land freshwater budget')
   CPL_VAR(ind_qfso, 'QFSOROL',  'QFSO', 'moisture flux over open ocean')
   cpl_send_nvars = nvars
   !
   ! Allocate memory space for the 2D coupler_in array
   allocate(cpl_send_bus_names(cpl_send_nvars), cpl_send_xch_names(cpl_send_nvars))
   cpl_send_bus_names(1:cpl_send_nvars) = vars_btmp(1:cpl_send_nvars)
   cpl_send_xch_names(1:cpl_send_nvars) = vars_ctmp(1:cpl_send_nvars)

   !Setup coupler_in fields' array indices and names
   nvars = 0
   CPL_VAR(ind_sicn, 'SICNROW', 'SICN  ', 'sea ice fraction')
   CPL_VAR(ind_sic,  'SICROW',  'SIC   ', 'ice water equivalent of sea ice (avg over ocn and ice')
   CPL_VAR(ind_snot, 'CPL_SNO', 'SNO   ', 'snow water equivalent over sea ice')
   CPL_VAR(ind_sst,  'SSTROW',  'GT    ', 'sea surface temperatures')
   if (F_biogeochem_l) then
   CPL_VAR(ind_fco2, 'FCOOROW', 'CO2flx', 'CO2 flux')
   end if
   CPL_VAR(ind_gtx,  'CPL_GTI', 'GTIO  ', 'Ground temperature over the sea-ice')
   cpl_recv_nvars = nvars
   !
   ! Allocate memory space for the 2D coupler_in array
   if (F_cplocn_l) then
      allocate(cpl_recv_bus_names(cpl_recv_nvars), cpl_recv_xch_names(cpl_recv_nvars))
      cpl_recv_bus_names(1:cpl_recv_nvars) = vars_btmp(1:cpl_recv_nvars)
      cpl_recv_xch_names(1:cpl_recv_nvars) = vars_ctmp(1:cpl_recv_nvars)
   end if

   if (F_print_L) then
     write(F_unout, *) 'cpl_init INFO: cpl_init_nvars=', cpl_init_nvars
     write(F_unout, *) 'cpl_init INFO: cpl_send_nvars=', cpl_send_nvars
     write(F_unout, *) 'cpl_init INFO: cpl_recv_nvars=', cpl_recv_nvars
   end if

   ! Setup the global array of physics grid tile starting indices
   allocate(lcl_i0_j0(4, cpl_numproc), glb_i0_j0(4, cpl_numproc))
   lcl_i0_j0 = 0
   glb_i0_j0 = 0

   istat = ezgrid_find_ij0(phy_lcl_gid, phy_glb_gid, p_lcl_i0, p_lcl_j0, p_lni, p_lnj)

   lcl_i0_j0(1, cpl_myproc + 1) = p_lcl_i0
   lcl_i0_j0(2, cpl_myproc + 1) = p_lcl_j0
   lcl_i0_j0(3, cpl_myproc + 1) = p_lcl_i0 + cpl_phy_lni - 1
   lcl_i0_j0(4, cpl_myproc + 1) = p_lcl_j0 + cpl_phy_lnj - 1
   call rpn_comm_reduce(lcl_i0_j0, glb_i0_j0, 4 * cpl_numproc, "MPI_INTEGER", &
                        "MPI_SUM", 0, RPN_COMM_GRID, istat)
   deallocate(lcl_i0_j0)

   ! Find the maximum cpl_phy_lni and cpl_phy_lnj in the grid
   lcl_dim(1, 1) = cpl_phy_lni; lcl_dim(1, 2) = cpl_phy_lnj
   lcl_dim(2, :) = cpl_myproc
   call rpn_comm_reduce(lcl_dim, glb_max_dim, 2, "MPI_2INTEGER", &
                        "MPI_MAXLOC", 0, RPN_COMM_GRID, istat)
   if (cpl_myproc == 0) then
      cpl_lni_max = glb_max_dim(1, 1)
      cpl_lnj_max = glb_max_dim(1, 2)
   else
      cpl_lni_max = cpl_phy_lni
      cpl_lnj_max = cpl_phy_lnj
   end if

   ! Initialize MPI RMA window
   cpl_COMM= RPN_COMM_comm('GRID')
   call MPI_sizeof(F_dt, sizeofreal, istat)
   winsize   = cpl_phy_lni * cpl_phy_lnj * sizeofreal ! will allocate dim reals of 4 bytes each
   disp_unit = sizeofreal                             ! window displacement unit = size of an integer

   call MPI_WIN_ALLOCATE(winsize, disp_unit, MPI_INFO_NULL, cpl_COMM, &
                         basepntr, cpl_window, istat)
   call c_f_pointer(basepntr, cpl_comm_data, shape=[cpl_phy_lni * cpl_phy_lnj] )
   cpl_comm_data = 0.0

   if (.not. F_cplocn_l) then
      cpl_gem_init = 1
      return
   end if

   istat = WB_OK
   istat = min(wb_get('model/pe_color', cpl_ptopo_color), istat)
   istat = min(wb_get('model/Hgrid/is_yinyang', Grd_yinyang_L), istat)
   if (istat /= WB_OK) return

   cpl_gem_init = 1

   return
 end function cpl_gem_init
