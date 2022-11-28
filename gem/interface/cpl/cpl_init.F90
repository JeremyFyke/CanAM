!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_init_mod

 contains

 integer function cpl_init (F_path_S, F_print_L, F_unout, F_dateo, F_dt, &
                            F_glb_ni, F_glb_nj, F_lcl_ni, F_lcl_nj     , &
                            F_i0, F_j0, F_in, F_jn, F_nk, F_ntrac      , &
                            F_iosic, F_iowat, itrac_co2)
   use cpl_mod
   use wb_itf_mod,       only: WB_OK, wb_get
   use rpn_comm_itf_mod, only: RPN_COMM_GRID

   implicit none
   character(len=*), intent(in) :: F_path_S
   logical, intent(in)          :: F_print_L
   integer, intent(in)          :: F_dateo, F_unout                , &
                                   F_glb_ni,F_glb_nj,F_lcl_ni,F_lcl_nj, &
                                   F_i0, F_j0, F_in, F_jn, F_nk, &
                                   F_ntrac, F_iosic, F_iowat, itrac_co2
   real   , intent(in)          :: F_dt

   integer :: istat
   integer :: nvars
   integer, parameter :: maxvars = 20
   character(len=16), dimension(maxvars) :: vars_tmp

#define CPL_VAR(idx, ivar, VNAME) ivar = idx ; vars_tmp(idx) = VNAME ; nvars = nvars + 1

   cpl_init = -1

   if (F_print_L) then
     write(F_unout, *) 'cpl_init INFO: F_glb_ni=', F_glb_ni
     write(F_unout, *) 'cpl_init INFO: F_glb_nj=', F_glb_nj
     write(F_unout, *) 'cpl_init INFO: F_lcl_ni=', F_lcl_ni
     write(F_unout, *) 'cpl_init INFO: F_lcl_nj=', F_lcl_nj
     write(F_unout, *) 'cpl_init INFO: F_i0=', F_i0
     write(F_unout, *) 'cpl_init INFO: F_j0=', F_j0
     write(F_unout, *) 'cpl_init INFO: F_in=', F_in
     write(F_unout, *) 'cpl_init INFO: F_jn=', F_jn
   end if

   cpl_drv_gni = F_glb_ni ; cpl_drv_gnj  = F_glb_nj
   cpl_drv_lni = F_lcl_ni ; cpl_drv_lnj  = F_lcl_nj
   cpl_drv_i0  = F_i0     ; cpl_drv_j0   = F_j0
   cpl_drv_in  = F_in     ; cpl_drv_jn   = F_jn
   cpl_drv_gnk = F_nk     ; cpl_drv_delt = F_dt
   cpl_ntrac   = F_ntrac
   iosic = F_iosic        ; iowat = F_iowat ; ico2 = itrac_co2

   istat = WB_OK
   istat = min(wb_get('model/l_minx',cpl_minx), istat)
   istat = min(wb_get('model/l_maxx',cpl_maxx), istat)
   istat = min(wb_get('model/l_miny',cpl_miny), istat)
   istat = min(wb_get('model/l_maxy',cpl_maxy), istat)

   if (istat /= WB_OK) return

   call rpn_comm_rank(RPN_COMM_GRID, cpl_myproc, istat)
   cpl_ocn_l = .true.

   !Setup coupler_init fields' array indices and names
   nvars = 0
   CPL_VAR(1,  ind_flnd, 'FLNDROW')
   CPL_VAR(2,  ind_flku, 'FLKUROW')
   CPL_VAR(3,  ind_dlat, 'DLAT')
   CPL_VAR(4,  ind_dlon, 'DLON')
   CPL_VAR(5,  ind_dxdy, 'DXDY')
   cpl_init_nvars = nvars
   ! Allocate memory space for the 2D coupler_in array
   allocate(cpl_init_vars(cpl_drv_lni, cpl_drv_lnj, cpl_init_nvars))
   allocate(cpl_init_names(cpl_init_nvars))
   cpl_init_vars = 0.0
   cpl_init_names(1:cpl_init_nvars) = vars_tmp(1:cpl_init_nvars)

   !Setup coupler_in fields' array indices and names
   nvars = 0
   CPL_VAR(1,  ind_ufso, 'UFSOROL')
   CPL_VAR(2,  ind_vfso, 'VFSOROL')
   CPL_VAR(3,  ind_ufsi, 'UFSIROL')
   CPL_VAR(4,  ind_vfsi, 'VFSIROL')
   CPL_VAR(5,  ind_fsgo, 'FSGOROL')
   CPL_VAR(6,  ind_fsgi, 'FSGIROL')
   CPL_VAR(7,  ind_bego, 'BEGOROL')
   CPL_VAR(8,  ind_begi, 'BEGIROL')
   CPL_VAR(9,  ind_rail, 'RAINSROL')
   CPL_VAR(10, ind_snol, 'SNOWSROL')
   CPL_VAR(11, ind_bwgo, 'BWGOROL')
   CPL_VAR(12, ind_bwgi, 'BWGIROL')
   CPL_VAR(13, ind_slim, 'SLIMROL')
   CPL_VAR(14, ind_swal, 'SWAROL')
   CPL_VAR(15, ind_psll, 'PMSLROL')
   CPL_VAR(16, ind_xsrf, 'XSRFROL')
   cpl_in_nvars = nvars
   !
   ! Allocate memory space for the 2D coupler_in array
   allocate(cpl_in_vars(cpl_drv_lni, cpl_drv_lnj, cpl_in_nvars))
   allocate(cpl_in_names(cpl_in_nvars))
   cpl_in_vars = 0.0
   cpl_in_names(1:cpl_in_nvars) = vars_tmp(1:cpl_in_nvars)

   if (F_print_L) then
     write(F_unout, *) 'cpl_init INFO: cpl_in_nvars=', cpl_in_nvars
   end if

   !Setup coupler_in fields' array indices and names
   nvars = 0
   CPL_VAR(1,  ind_sicn, 'SICNROW')
   CPL_VAR(2,  ind_sic,  'SICROW')
   CPL_VAR(3,  ind_snot, 'SNOROT')
   CPL_VAR(4,  ind_gtt,  'GTROT')
   CPL_VAR(5,  ind_gtx,  'GTROX')
   CPL_VAR(6,  ind_fco2, 'FSGOROL')
   cpl_out_nvars = nvars
   !
   ! Allocate memory space for the 2D coupler_in array
   allocate(cpl_out_vars(cpl_drv_lni, cpl_drv_lnj, cpl_out_nvars))
   allocate(cpl_out_names(cpl_out_nvars))
   cpl_out_names(1:cpl_out_nvars) = vars_tmp(1:cpl_out_nvars)

   cpl_init = 1

   return
 end function cpl_init

 end module cpl_init_mod
