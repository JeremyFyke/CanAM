!---------------------------------- LICENCE BEGIN -------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END ---------------------------------

function itf_cpl_init(F_path_S, F_print_L, F_unout, F_dateo, F_dt) result(F_istat)
   use cpl_itf,          only: cpl_init
   use phygridmap,       only: phydim_nk, phydim_ni, phydim_nj, phy_glb_ni, phy_glb_nj
   use phygridmap,       only: phy_lcl_gid, phy_glb_gid
   use ezgrid_mod,       only: ezgrid_find_ij0
   use msizes,           only: ntrac, im
   use phys_consts,      only: earths_radius => rayon
   use tileinfo_mod,     only: iosic, iowat
   use tracers_info_mod, only: ico2
   use intervals,        only: isbeg
   use phy_options,      only: cplocn_l, biogeochem_l, river_routing_l
   implicit none

   character(len=*), intent(in) :: F_path_S
   logical, intent(in)          :: F_print_L
   integer, intent(in)          :: F_dateo, F_unout
   real, intent(in)             :: F_dt
   !@return
   integer :: F_istat
   integer :: phy_lcl_i0, phy_lcl_j0
   integer :: lni, lnj, ier

   !@object     interface to cpl_init
   !@authors    Francois Roy -- spring 2014, Deji Akingunola - Fall 2022
   !@revision
   ! v4_70 - Roy, F.  - initial version

   integer :: istat
   !---------------------------------------------------------------
   F_istat = 0
   if (.not. cplocn_l) return

   istat = ezgrid_find_ij0(phy_lcl_gid, phy_glb_gid, phy_lcl_i0, phy_lcl_j0, lni, lnj)

   istat = cpl_init(F_path_S, F_print_L, F_unout, F_dateo, F_dt,  &
                    phydim_ni, phydim_nj, phy_glb_ni, phy_glb_nj, &
                    phydim_nk, phy_lcl_i0, phy_lcl_j0, isbeg,     &
                    ntrac, im, iosic, iowat, ico2, earths_radius, &
                    biogeochem_l, river_routing_l)

   if (F_print_L) then
     write(F_unout, *) 'itf_cpl_init INFO: phy_glb_ni=', phy_glb_ni
     write(F_unout, *) 'itf_cpl_init INFO: phy_glb_nj=', phy_glb_nj
     write(F_unout, *) 'itf_cpl_init INFO: phydim_ni=',  phydim_ni
     write(F_unout, *) 'itf_cpl_init INFO: phydim_nj=',  phydim_nj
     write(F_unout, *) 'itf_cpl_init INFO: phy_lcl_i0=', phy_lcl_i0
     write(F_unout, *) 'itf_cpl_init INFO: phy_lcl_j0=', phy_lcl_j0
   end if

   if (istat < 0) then
      F_istat = -1
   else
      F_istat = 0
   end if
   !---------------------------------------------------------------
   return
end function itf_cpl_init
