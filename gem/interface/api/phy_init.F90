!-------------------------------------- LICENCE BEGIN -------------------------
!Environment Canada - Atmospheric Science and Technology License/Disclaimer,
!                     version 3; Last Modified: May 7, 2008.
!This is free but copyrighted software; you can use/redistribute/modify it under the terms
!of the Environment Canada - Atmospheric Science and Technology License/Disclaimer
!version 3 or (at your option) any later version that should be found at:
!http://collaboration.cmc.ec.gc.ca/science/rpn.comm/license.html
!
!This software is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
!without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!See the above mentioned License/Disclaimer for more details.
!You should have received a copy of the License/Disclaimer along with this software;
!if not, you can write to: EC-RPN COMM Group, 2121 TransCanada, suite 500, Dorval (Quebec),
!CANADA, H9P 1J3; or send e-mail to service.rpn@ec.gc.ca
!-------------------------------------- LICENCE END ---------------------------

module phy_init_mod
   use iso_c_binding
   use rpn_comm_itf_mod
   use wb_itf_mod
   use mu_jdate_mod, only: jdate_from_cmc
   use ptopo_utils, only: ptopo_grid_ipe

   use phy_status, only: PHY_ERROR, PHY_NONE, PHY_CTRL_NML_OK, PHY_CTRL_INI_OK, phy_init_ctrl, phy_error_L
   use phy_options
   use phygridmap
   private
   public :: phy_init

   interface phy_init
      module procedure phy_init_2grids
      module procedure phy_init_4grids
      module procedure phy_init_6grids
   end interface phy_init

!!!#include <arch_specific.hf>
#include <rmnlib_basics.hf>
#include <rmn/msg.h>

   include "tables.inc"

   integer, parameter :: HALO = 0
   integer, parameter :: RELAX_MODE = 0
   logical, parameter :: ALONGX = .true.
   logical, parameter :: FILL = .true.
   logical, parameter :: DO_ABORT = .true.

contains

   !/@*
   function phy_init_2grids(F_path_S, F_dateo, F_dt, F_phygrid_S, &
        F_lclcore_S, F_nk, F_std_pres, F_vgrid_M_S, F_vgrid_T_S) result(F_istat)
      implicit none

      character(len=*), intent(in) :: F_path_S
      character(len=*), intent(in) :: F_phygrid_S,F_lclcore_S
      integer, intent(in) :: F_dateo
      integer, intent(in) :: F_nk
      real,    intent(in) :: F_dt, F_std_pres(F_nk)
      character(len=*), intent(in), optional :: F_vgrid_M_S, F_vgrid_T_S
      integer :: F_istat !Return status
      !*@/
      ! --------------------------------------------------------------------
      if (present(F_vgrid_M_S) .and. present(F_vgrid_T_S)) then
         F_istat = phy_init_4grids(F_path_S, F_dateo, F_dt, F_phygrid_S, &
              F_lclcore_S, 'NULL' ,'NULL', F_nk, F_std_pres, &
              F_vgrid_M_S, F_vgrid_T_S)
      else
         F_istat = phy_init_4grids(F_path_S, F_dateo, F_dt, F_phygrid_S, &
              F_lclcore_S, 'NULL' ,'NULL', F_nk, F_std_pres)
      endif
      ! --------------------------------------------------------------------
      return
   end function phy_init_2grids


   !/@*
   function phy_init_6grids(F_path_S, F_dateo, F_dt, F_phygrid_S , &
        F_lclcore_S, F_drv_glb_S, F_drv_lcl_S, &
        F_phy_glb_S, F_phy_glbcore_S, &
        F_nk, F_std_pres, F_vgrid_M_S, F_vgrid_T_S) result(F_istat)
      use hgrid_wb, only: hgrid_wb_get
      implicit none
      character(len=*), intent(in) :: F_path_S
      character(len=*), intent(in) :: F_phygrid_S, F_lclcore_S, F_drv_glb_S, &
           F_drv_lcl_S, F_phy_glb_S, F_phy_glbcore_S
      integer, intent(in) :: F_dateo
      integer, intent(in) :: F_nk
      real,    intent(in) :: F_dt, F_std_pres(F_nk)
      character(len=*), intent(in), optional :: F_vgrid_M_S, F_vgrid_T_S
      integer :: F_istat  !Return status
      !*@/
      ! --------------------------------------------------------------------
      !# Store phy global and blg core grid information
      F_istat = hgrid_wb_get(F_phy_glb_S, phy_glb_gid, &
           F_lni=phy_glb_ni, F_lnj=phy_glb_nj)
      if (.not.RMN_IS_OK(F_istat)) then
         call msg_toall(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '// &
              trim(F_phy_glb_S))
      endif
      if (RMN_IS_OK(F_istat)) &
           F_istat = hgrid_wb_get(F_phy_glbcore_S, phy_glbcore_gid)
      call collect_error(F_istat)
      if (.not.RMN_IS_OK(F_istat)) then
         call msg(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '// &
              trim(F_phy_glbcore_S))
         return
      endif

      if (present(F_vgrid_M_S) .and. present(F_vgrid_T_S)) then
         F_istat = phy_init_4grids(F_path_S, F_dateo, F_dt, F_phygrid_S , &
              F_lclcore_S, F_drv_glb_S, F_drv_lcl_S, F_nk, F_std_pres, &
              F_vgrid_M_S, F_vgrid_T_S)
      else
         F_istat = phy_init_4grids(F_path_S, F_dateo, F_dt, F_phygrid_S , &
              F_lclcore_S, F_drv_glb_S, F_drv_lcl_S, F_nk, F_std_pres)
      endif
     ! --------------------------------------------------------------------
      return
   end function phy_init_6grids


   !/@*
   function phy_init_4grids(F_path_S, F_dateo, F_dt, F_phygrid_S , &
        F_lclcore_S, F_drv_glb_S, F_drv_lcl_S, &
        F_nk, F_std_pres, F_vgrid_M_S, F_vgrid_T_S) result(F_istat)
      use hgrid_wb, only: hgrid_wb_get
      implicit none
      character(len=*), intent(in) :: F_path_S
      character(len=*), intent(in) :: F_phygrid_S,F_lclcore_S,F_drv_glb_S, F_drv_lcl_S
      integer, intent(in) :: F_dateo
      integer, intent(in) :: F_nk
      real,    intent(in) :: F_dt, F_std_pres(F_nk)
      character(len=*), intent(in), optional :: F_vgrid_M_S, F_vgrid_T_S
      integer :: F_istat !Return status
      !@authors Desgagne, Chamberland, McTaggart-Cowan, Spacek -- Spring 2014
      !*@/
      integer, external :: msg_getUnit, phydebu2, itf_cpl_init

      logical :: print_L
      integer :: unout, options, itype, isizeof, ntr, nsurf
      integer :: ier, p_ni, p_nj, master_pe
      integer :: type1, sizeof1, options1
      integer :: mini, maxi, lni, lnimax, li0
      integer :: minj, maxj, lnj, lnjmax, lj0

      ! --------------------------------------------------------------------
      F_istat = RMN_ERR

      call fpe_setup()

      if (phy_init_ctrl /= PHY_CTRL_NML_OK) then
         if (phy_init_ctrl == PHY_NONE .or. &
             phy_init_ctrl == PHY_CTRL_INI_OK) then
            F_istat = PHY_NONE
         else
            call msg(MSG_ERROR, '(phy_init) Must call phy_nml first!')
         endif
         return
      endif
      phy_init_ctrl = PHY_ERROR

      unout   = msg_getUnit(MSG_INFO)
      print_L = (unout > 0)

      jdateo = jdate_from_cmc(F_dateo)

      delt   = F_dt

      nphyoutlist = 0
      ier = wb_get_meta('itf_phy/PHYOUT', type1, sizeof1, nphyoutlist, options1)
      if (.not.WB_IS_OK(ier)) nphyoutlist = 0
      allocate(phyoutlist_S(max(1,nphyoutlist)))
      phyoutlist_S(:) = ' '
      if (nphyoutlist > 0) then
         ier = wb_get('itf_phy/PHYOUT', phyoutlist_S, nphyoutlist)
         if (.not.WB_IS_OK(ier)) nphyoutlist = 0
      endif

      ier = wb_get('itf_phy/DYNOUT', dynout)
      if (.not.WB_IS_OK(ier)) dynout = .false.

      ier = wb_get('itf_phy/TLIFT', Tlift)
      if (.not.WB_IS_OK(ier)) Tlift = 0

      ier = wb_get('itf_phy/slt_winds', slt_winds)
      if (.not.WB_IS_OK(ier)) slt_winds = .false.

      !# Store local core grid information
      ier = hgrid_wb_get(F_lclcore_S, phy_lclcore_gid)
      if (.not.RMN_IS_OK(ier)) then
         call msg_toall(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '&
              //trim(F_lclcore_S))
         return
      endif

      !# Establish physics v-grid information
      if (present(F_vgrid_M_S)) vgrid_M_S = F_vgrid_M_S
      if (present(F_vgrid_T_S)) vgrid_T_S = F_vgrid_T_S

      !# Establish physics h-grid information
      ier = hgrid_wb_get(F_phygrid_S, phy_lcl_gid, F_i0=phy_lcl_i0, &
           F_j0=phy_lcl_j0, F_lni=phy_lcl_ni, F_lnj=phy_lcl_nj)
      if (.not.RMN_IS_OK(ier)) then
         call msg_toall(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '&
              //trim(F_phygrid_S))
         return
      endif

      phy_lcl_in = phy_lcl_i0 + phy_lcl_ni - 1
      phy_lcl_jn = phy_lcl_j0 + phy_lcl_nj - 1

      if (F_drv_glb_S /= 'NULL') then
         ier = hgrid_wb_get(F_drv_glb_S, drv_glb_gid, &
              F_lni=drv_glb_ni, F_lnj=drv_glb_nj)
         if (.not.RMN_IS_OK(ier)) then
            call msg_toall(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '&
                 //trim(F_drv_glb_S))
            return
         endif
      else
         drv_glb_gid = -99
      endif

      if (F_drv_lcl_S /= 'NULL') then
         ier = hgrid_wb_get(F_drv_lcl_S, drv_lcl_gid, F_i0=drv_lcl_i0, &
              F_j0=drv_lcl_j0, F_lni=drv_lcl_ni, F_lnj=drv_lcl_nj)
         if (.not.RMN_IS_OK(ier)) then
            call msg_toall(MSG_ERROR, '(phy_init) Unable to retrieve grid info for '&
                 //trim(F_drv_lcl_S))
            return
         endif
         drv_lcl_in = drv_lcl_i0 + drv_lcl_ni - 1
         drv_lcl_jn = drv_lcl_j0 + drv_lcl_nj - 1
      else
         drv_lcl_gid = -99
      endif

      if (p_runlgt <= 0) p_runlgt = phy_lcl_ni
      p_runlgt = min(phy_lcl_ni*phy_lcl_nj,max(1,p_runlgt))
      p_ni = p_runlgt
      p_nj = phy_lcl_ni*phy_lcl_nj/p_ni
      if (p_ni*p_nj < phy_lcl_ni*phy_lcl_nj) p_nj = p_nj + 1

      phydim_ni = p_ni
      phydim_nj = p_nj

      call mapping2drivergrid()

      !# Establish physics v-grid information
      phydim_nk = F_nk

      allocate(std_p_prof(F_nk))
      std_p_prof = F_std_pres

      !# Share params with other components
      options = WB_REWRITE_NONE+WB_IS_LOCAL
      ier = WB_OK
      ier = min(wb_put('phy/jdateo'  ,jdateo   , options),ier)
      ier = min(wb_put('phy/climat'  ,climat   , options),ier)
      ier = min(wb_put('phy/delt'    ,delt     , options),ier)
      ier = min(wb_put('phy/timings', timings_L, options), ier)
      ier = min(wb_put('phy/nphyoutlist', nphyoutlist, options), ier)
      if (nphyoutlist > 0) ier = min(wb_put('phy/phyoutlist', phyoutlist_S, options), ier)
      ier = min(wb_put('phy/debug_alldiag', debug_alldiag_L, options), ier)
      ier = min(wb_put('phy/input_type', input_type, options), ier)
      if (.not.WB_IS_OK(ier)) then
         call msg_toall(MSG_ERROR,'(phy_init) Problem with WB_put')
      endif

      call collect_error(ier)
      if (.not.WB_IS_OK(ier)) then
         call msg(MSG_ERROR,'(phy_init) Problem initializing stochastic physics')
         return
      endif

      !# Main physic init
      ier = phydebu2(p_ni, p_nj, F_nk, F_path_S)
      if (phy_error_L) ier = RMN_ERR

      call collect_error(ier)
      if (.not.RMN_IS_OK(ier)) then
         call msg(MSG_ERROR,'(phy_init) Problem in phydebu')
         return
      endif

      ier = min(wb_put('phy/zu',zu,options),ier)
      ier = min(wb_put('phy/zt',zt,options),ier)

      !# Print list of physics var
      if (print_L) then
         call printbus('E')
         call printbus('D')
         call printbus('P')
         call printbus('V')
      endif
      F_istat = 0

      !# Init other components
      ier = wb_get('model/outout/pe_master', master_pe)

      !# Init input I/O ezshufl distribution
      IF_INPUTIO: if (drv_glb_gid >= 0 .and. input_type == 'DIST' ) then

         ier = rpn_comm_topo_2(drv_glb_ni, mini, maxi, lni, lnimax, HALO, li0, &
              ALONGX, .not.FILL, RELAX_MODE, .not.DO_ABORT)
         if (RMN_IS_OK(ier)) then
            ier = rpn_comm_topo_2(drv_glb_nj, minj, maxj, lnj, lnjmax, HALO, lj0, &
                 .not.ALONGX, .not.FILL, RELAX_MODE, .not.DO_ABORT)
         endif
         if (.not.(RMN_IS_OK(ier) .and. &
              all((/mini, minj/) == (/1, 1/)) .and. &
              maxi >=phy_lcl_ni .and. maxj >= phy_lcl_nj)) then
            call msg_toall(MSG_ERROR, '(phy_init) Problem decomposing the domain')
            print *, ptopo_grid_ipe, '(phy_init) grd0: ', drv_glb_ni, drv_glb_nj, ":", phy_lcl_ni, phy_lcl_nj
            print *, ptopo_grid_ipe, '(phy_init) grd1: ', mini, minj, lni, lnj
            call flush(6)
            F_istat = RMN_ERR
         endif

         if (RMN_IS_OK(F_istat)) then
            phy_comm_io_id = rpn_comm_create_2dgrid(drv_glb_ni, drv_glb_nj, &
                 mini, maxi, minj, maxj)
            if (.not.RMN_IS_OK(phy_comm_io_id)) then
               call msg_toall(MSG_ERROR, '(phy_init) Unable to create an rpn_comm_2d grid')
               print *, ptopo_grid_ipe, '(phy_init) rpn_comm_create_2dgrid: ', phy_comm_io_id
               print *, ptopo_grid_ipe, '(phy_init) glb grd: ', drv_glb_ni, drv_glb_nj, ":", phy_lcl_ni, phy_lcl_nj
               print *, ptopo_grid_ipe, '(phy_init) drv grid i=', drv_lcl_ni, ":", drv_lcl_i0, drv_lcl_in
               print *, ptopo_grid_ipe, '(phy_init) drv grid j=', drv_lcl_nj, ":", drv_lcl_j0, drv_lcl_jn
               call flush(6)
               F_istat = RMN_ERR
            endif
         endif
         if (.not.RMN_IS_OK(F_istat)) then
            call msg_toall(MSG_ERROR,'(phy_init) Problem with I/O initialization')
         endif
      endif IF_INPUTIO
      call collect_error(F_istat)

      if (RMN_IS_OK(F_istat)) &
           F_istat = itf_cpl_init(F_path_S, print_L, unout, F_dateo, F_dt)

      phy_init_ctrl = PHY_CTRL_INI_OK
      ! --------------------------------------------------------------------
      return
   end function phy_init_4grids

end module phy_init_mod
