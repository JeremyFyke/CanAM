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
!---------------------------------- LICENCE END ----------------------

!*s/r spn_init - initialize spectral nudging profile, filter

      subroutine spn_init()
      use spn_work_mod
      use HORgrid_options
      use spn_options
      use glb_ld
      use cstv
      use lun
      use ver
      use ldnh
      use glb_pil
      implicit none
#include <arch_specific.hf>

!author
!     Minwei Qian (CCRD) & Bernard Dugas, Syed Husain  (MRB)  - summer 2015
!
!revision
! v4_80 - Qian, Dugas, Hussain            - initial version
! v4_80 - Baek - correction for NK


      integer :: k,err1
      real :: t_turn, b_turn, pi2
!
!----------------------------------------------------------------------
!
      if ( Grd_yinyang_L .or. (Spn_nudging_S == ' ') ) return

      err1 = 0

      pi2 = atan( 1.d0 )*2.d0

      call up2low( Spn_nudging_S, Spn_nudging_S )
      call low2up( Spn_trans_shape_S, Spn_trans_shape_S )

      if (Lun_out > 0) write(Lun_out,1000) Spn_nudging_S

      ! Allocate once and for all

      allocate( prof_uv(G_nk),prof_t(G_nk),prof_q(G_nk), &
      nudging_tau_uv(G_nk),nudging_tau_t(G_nk),nudging_tau_q(G_nk), &
      fxy_uv(G_ni+2,G_nj+2),fxy_t(G_ni+2,G_nj+2),fxy_q(G_ni+2,G_nj+2), &
                Ldiff3D(ldnh_minx:ldnh_maxx,ldnh_miny:ldnh_maxy,G_nk), &
                stat=err1 )

      if (err1 > 0) call stop_mpi(-1,'spn_init','Error in spn_init')

      call spn_calfiltre (G_ni-Lam_pil_w-Lam_pil_e, &
                          G_nj-Lam_pil_s-Lam_pil_n)

        do k=1,G_nk
        if (Spn_trans_shape_S == 'COS2' ) then
          if(Ver_hyb%m(k) .gt. Spn_bottom_lev_uv) then
                  prof_uv(k)=cos(pi2*(Ver_hyb%m(k)-Spn_bottom_lev_uv)/  &
                  (1.-Spn_bottom_lev_uv))
                  prof_uv(k)=max(prof_uv(k),0.)
                  prof_uv(k)=prof_uv(k)*prof_uv(k)*1./Spn_relax_hours_bottom_uv
          elseif(Ver_hyb%m(k) .lt. Spn_top_lev_uv) then
                  prof_uv(k)=cos(pi2*(Spn_top_lev_uv-Ver_hyb%m(k))/(Spn_top_lev_uv))
                  prof_uv(k)=max(prof_uv(k),0.)
                  prof_uv(k)=prof_uv(k)*prof_uv(k)*1./Spn_relax_hours_top_uv
          else
                  prof_uv(k)=1./Spn_relax_hours_bottom_uv+  &
                  (1./Spn_relax_hours_top_uv-1./Spn_relax_hours_bottom_uv)*  &
                  (Spn_bottom_lev_uv-Ver_hyb%m(k))/(Spn_bottom_lev_uv-Spn_top_lev_uv)
          endif
        else
          if(Ver_hyb%m(k) .gt. Spn_bottom_lev_uv) then
                  prof_uv(k)=(Ver_hyb%m(k)-Spn_bottom_lev_uv)/(1.-Spn_bottom_lev_uv)
                  prof_uv(k)=max(prof_uv(k),0.)
                  prof_uv(k)=(1.-prof_uv(k))*1./Spn_relax_hours_bottom_uv
          elseif(Ver_hyb%m(k) .lt. Spn_top_lev_uv) then
                  prof_uv(k)=(Spn_top_lev_uv-Ver_hyb%m(k))/(Spn_top_lev_uv)
                  prof_uv(k)=max(prof_uv(k),0.)
                  prof_uv(k)=(1.-prof_uv(k))*1./Spn_relax_hours_top_uv
          else
                  prof_uv(k)=1./Spn_relax_hours_bottom_uv+  &
                  (1./Spn_relax_hours_top_uv-1./Spn_relax_hours_bottom_uv)*  &
                  (Spn_bottom_lev_uv-Ver_hyb%m(k))/(Spn_bottom_lev_uv-Spn_top_lev_uv)
          endif
        endif
        enddo

        do k=1,G_nk
        if (Spn_trans_shape_S == 'COS2' ) then
          if(Ver_hyb%t(k) .gt. Spn_bottom_lev_t) then
                  prof_t(k)=cos(pi2*(Ver_hyb%t(k)-Spn_bottom_lev_t)/  &
                  (1.-Spn_bottom_lev_t))
                  prof_t(k)=max(prof_t(k),0.)
                  prof_t(k)=prof_t(k)*prof_t(k)*1./Spn_relax_hours_bottom_t
          elseif(Ver_hyb%t(k) .lt. Spn_top_lev_t) then
                  prof_t(k)=cos(pi2*(Spn_top_lev_t-Ver_hyb%t(k))/(Spn_top_lev_t))
                  prof_t(k)=max(prof_t(k),0.)
                  prof_t(k)=prof_t(k)*prof_t(k)*1./Spn_relax_hours_top_t
          else
                  prof_t(k)=1./Spn_relax_hours_bottom_t+  &
                  (1./Spn_relax_hours_top_t-1./Spn_relax_hours_bottom_t)*  &
                  (Spn_bottom_lev_t-Ver_hyb%t(k))/(Spn_bottom_lev_t-Spn_top_lev_t)
          endif
        else
          if(Ver_hyb%t(k) .gt. Spn_bottom_lev_t) then
                  prof_t(k)=(Ver_hyb%t(k)-Spn_bottom_lev_t)/(1.-Spn_bottom_lev_t)
                  prof_t(k)=max(prof_t(k),0.)
                  prof_t(k)=(1.-prof_t(k))*1./Spn_relax_hours_bottom_t
          elseif(Ver_hyb%t(k) .lt. Spn_top_lev_t) then
                  prof_t(k)=(Spn_top_lev_t-Ver_hyb%t(k))/(Spn_top_lev_t)
                  prof_t(k)=max(prof_t(k),0.)
                  prof_t(k)=(1.-prof_t(k))*1./Spn_relax_hours_top_t
          else
                  prof_t(k)=1./Spn_relax_hours_bottom_t+  &
                  (1./Spn_relax_hours_top_t-1./Spn_relax_hours_bottom_t)*  &
                  (Spn_bottom_lev_t-Ver_hyb%t(k))/(Spn_bottom_lev_t-Spn_top_lev_t)
          endif
        endif
        enddo

        do k=1,G_nk
        if (Spn_trans_shape_S == 'COS2' ) then
          if(Ver_hyb%t(k) .gt. Spn_bottom_lev_q) then
                  prof_q(k)=cos(pi2*(Ver_hyb%t(k)-Spn_bottom_lev_q)/  &
                  (1.-Spn_bottom_lev_q))
                  prof_q(k)=max(prof_q(k),0.)
                  prof_q(k)=prof_q(k)*prof_q(k)*1./Spn_relax_hours_bottom_q
          elseif(Ver_hyb%t(k) .lt. Spn_top_lev_q) then
                  prof_q(k)=cos(pi2*(Spn_top_lev_q-Ver_hyb%t(k))/(Spn_top_lev_q))
                  prof_q(k)=max(prof_q(k),0.)
                  prof_q(k)=prof_q(k)*prof_q(k)*1./Spn_relax_hours_top_q
          else
                  prof_q(k)=1./Spn_relax_hours_bottom_q+  &
                  (1./Spn_relax_hours_top_q-1./Spn_relax_hours_bottom_q)*  &
                  (Spn_bottom_lev_q-Ver_hyb%t(k))/(Spn_bottom_lev_q-Spn_top_lev_q)
          endif
        else
          if(Ver_hyb%t(k) .gt. Spn_bottom_lev_q) then
                  prof_q(k)=(Ver_hyb%t(k)-Spn_bottom_lev_q)/(1.-Spn_bottom_lev_q)
                  prof_q(k)=max(prof_q(k),0.)
                  prof_q(k)=(1.-prof_q(k))*1./Spn_relax_hours_bottom_q
          elseif(Ver_hyb%t(k) .lt. Spn_top_lev_q) then
                  prof_q(k)=(Spn_top_lev_q-Ver_hyb%t(k))/(Spn_top_lev_q)
                  prof_q(k)=max(prof_q(k),0.)
                  prof_q(k)=(1.-prof_q(k))*1./Spn_relax_hours_top_q
          else
                  prof_q(k)=1./Spn_relax_hours_bottom_q+  &
                  (1./Spn_relax_hours_top_q-1./Spn_relax_hours_bottom_q)*  &
                  (Spn_bottom_lev_q-Ver_hyb%t(k))/(Spn_bottom_lev_q-Spn_top_lev_q)
          endif
        endif
        enddo

!        do k=1,G_nk
!        write(*,'(i5,5f12.6)') k,Ver_hyb%m(k),Ver_hyb%t(k),prof_uv(k),prof_t(k),prof_q(k)
!        enddo
!        stop

 1000 format(/' In SPN_INIT, Spn_nudging_S = ',A8/)
 1001 format(/' In SPN_INIT, unknown Spn_trans_shape_S ',A8/)
!
!----------------------------------------------------------------------
!
      return
      end subroutine spn_init
