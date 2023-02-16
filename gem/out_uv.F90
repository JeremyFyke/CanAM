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

!**s/r out_uv - output winds

      subroutine out_uv (levset, set)
      use vertical_interpolation, only: vertint2
      use vGrid_Descriptors, only: vgrid_descriptor,vgd_get,vgd_free,VGD_OK,VGD_ERROR
      use vgrid_wb, only: vgrid_wb_get
      use gmm_vt1
      use gmm_pw
      use mem_nest
      use out_options
      use glb_ld
      use out_mod
      use out3
      use levels
      use outp
      use outd
      use gmm_itf_mod
      implicit none
#include <arch_specific.hf>

      integer levset, set


      type(vgrid_descriptor) :: vcoord
      logical :: write_diag_lev,near_sfc_L
      integer ii,i,j,k,istat,kind,nko
      integer i0,in,j0,jn,pnuu,pnvv,pnuv,psum
      integer pnutnd,pnvtnd,pnttnd,pnqtnd
!      integer pnsuu,pnsvv,pnstt,pnshu
      integer pnsuu,pnsvv,pnsqq
      integer pnsuum,pnsvvm,pnsttm,pnsqqm
      integer, dimension(:), allocatable :: indo
      integer, dimension(:), pointer     :: ip1m
      real uu(l_minx:l_maxx,l_miny:l_maxy,G_nk+1),&
           vv(l_minx:l_maxx,l_miny:l_maxy,G_nk+1)

      real erau_model_wrk (l_minx:l_maxx,l_miny:l_maxy,G_nk+1)
      real erav_model_wrk (l_minx:l_maxx,l_miny:l_maxy,G_nk+1)
      real eraq_model_wrk (l_minx:l_maxx,l_miny:l_maxy,G_nk+1)

      real, dimension(:    ), allocatable::prprlvl,rf
      real, dimension(:    ), pointer, save :: hybm  => null()
      real, dimension(:    ), pointer, save :: hybt  => null()
      real, dimension(:,:  ), pointer :: udiag,vdiag => null()
      real, dimension(:,:,:), allocatable:: uv_pres,uu_pres,vv_pres,cible
      real, dimension(:,:,:), allocatable:: erau_pres,erav_pres
!      real, dimension(:,:,:), allocatable:: erat_pres,eraq_pres
      real, dimension(:,:,:), allocatable:: eraq_pres
      real hybm_gnk2(1)
      integer ind0(1)
!
!-------------------------------------------------------------------
!
      pnuu=0 ; pnvv=0 ; pnuv=0
      pnutnd=0 ; pnvtnd=0; pnttnd=0; pnqtnd=0
!      pnsuu=0 ; pnsvv=0 ; pnstt=0 ; pnshu=0
      pnsuu=0 ; pnsvv=0 ; pnsqq=0
      pnsuum=0 ; pnsvvm=0 ; pnsttm=0 ; pnsqqm=0

      do ii=1,Outd_var_max(set)
         if (Outd_var_S(ii,set) == 'UU')then
            pnuu=ii
         end if
         if (Outd_var_S(ii,set) == 'VV')then
            pnvv=ii
         end if
         if (Outd_var_S(ii,set) == 'UV')then
            pnuv=ii
         end if

         if (Outd_var_S(ii,set) == 'SPNU')then
            pnutnd=ii
         end if
         if (Outd_var_S(ii,set) == 'SPNV')then
            pnvtnd=ii
         end if
         if (Outd_var_S(ii,set) == 'SPNT')then
            pnttnd=ii
         end if
         if (Outd_var_S(ii,set) == 'SPNQ')then
            pnqtnd=ii
         end if

         if (Outd_var_S(ii,set) == 'SUU')then
            pnsuu=ii
         end if
         if (Outd_var_S(ii,set) == 'SVV')then
            pnsvv=ii
         end if
!         if (Outd_var_S(ii,set) == 'STT')then
!            pnstt=ii
!         end if
         if (Outd_var_S(ii,set) == 'SQQ')then
            pnsqq=ii
         end if

         if (Outd_var_S(ii,set) == 'SUUM')then
            pnsuum=ii
         end if
         if (Outd_var_S(ii,set) == 'SVVM')then
            pnsvvm=ii
         end if
         if (Outd_var_S(ii,set) == 'STTM')then
            pnsttm=ii
         end if
         if (Outd_var_S(ii,set) == 'SQQM')then
            pnsqqm=ii
         end if

      end do

      psum=pnuu+pnuv+pnvv+pnutnd+pnvtnd+pnttnd+pnqtnd
!      psum=psum+pnsuu+pnsvv+pnstt+pnshu
      psum=psum+pnsuu+pnsvv+pnsqq
      psum=psum+pnsuum+pnsvvm+pnsttm+pnsqqm

      if (psum == 0)return

      i0 = 1 ; in = l_ni
      j0 = 1 ; jn = l_nj

      nullify (pw_uu_plus, pw_vv_plus, udiag, vdiag)
      istat = gmm_get(gmmk_pw_uu_plus_s, pw_uu_plus)
      istat = gmm_get(gmmk_pw_vv_plus_s, pw_vv_plus)
      istat = gmm_get(gmmk_diag_uu_s   , udiag     )
      istat = gmm_get(gmmk_diag_vv_s   , vdiag     )

      nullify (pw_utnd_plus,pw_vtnd_plus,pw_ttnd_plus,pw_qtnd_plus)
      istat = gmm_get(gmmk_pw_utnd_plus_s, pw_utnd_plus)
      istat = gmm_get(gmmk_pw_vtnd_plus_s, pw_vtnd_plus)
      istat = gmm_get(gmmk_pw_ttnd_plus_s, pw_ttnd_plus)
      istat = gmm_get(gmmk_pw_qtnd_plus_s, pw_qtnd_plus)

      if (Level_typ_S(levset) == 'M') then  ! Output on model levels

         kind=Level_kind_ip1
!        Setup the indexing for output
         allocate (indo(G_nk+1))
         call out_slev ( Level(1,levset), Level_max(levset), &
                          Level_momentum,indo,nko,near_sfc_L)

         write_diag_lev= near_sfc_L .and. out3_sfcdiag_L

!        Retreieve vertical coordinate description
         if ( .not. associated(hybm) ) then
            nullify(ip1m,hybm,hybt)
            istat = vgrid_wb_get('ref-m',vcoord,ip1m)
            deallocate(ip1m); nullify(ip1m)
            if (vgd_get(vcoord,'VCDM - vertical coordinate (m)',hybm) /= VGD_OK) istat = VGD_ERROR
            if (vgd_get(vcoord,'VCDT - vertical coordinate (t)',hybt) /= VGD_OK) istat = VGD_ERROR
         end if
         istat = vgd_free(vcoord)
         hybm_gnk2(1)=hybm(G_nk+2)
         ind0(1)=1

         if ( (pnuu /= 0) .or. (pnvv /= 0) ) then
            call out_fstecr(pw_uu_plus,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'UU  ',Outd_convmult(pnuu,set),Outd_convadd(pnuu,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnuu,set),.false. )
            call out_fstecr(pw_vv_plus,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'VV  ',Outd_convmult(pnvv,set),Outd_convadd(pnvv,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnvv,set),.false. )
            if (write_diag_lev) then
               call out_fstecr(udiag, l_minx,l_maxx,l_miny,l_maxy,&
                                hybm_gnk2, 'UU', Outd_convmult(pnuu,set),&
                                Outd_convadd(pnuu,set),Level_kind_diag,-1,1,&
                                ind0,1,Outd_nbit(pnuu,set),.false. )
               call out_fstecr(vdiag, l_minx,l_maxx,l_miny,l_maxy,&
                                hybm_gnk2, 'VV', Outd_convmult(pnuu,set),&
                                Outd_convadd(pnuu,set),Level_kind_diag,-1,1,&
                                ind0,1,Outd_nbit(pnuu,set),.false. )
            end if
         end if

         if (naccu == 0 ) then
         naccu=1; naccv=1; nacct=1; naccq=1
         end if

           if ( (pnutnd /= 0) .or. (pnvtnd /= 0) ) then
           pw_utnd_plus(:,:,:)=pw_utnd_plus(:,:,:)/float(naccu)
           pw_vtnd_plus(:,:,:)=pw_vtnd_plus(:,:,:)/float(naccv)
           call out_fstecr(pw_utnd_plus,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'SPNU',Outd_convmult(pnutnd,set),Outd_convadd(pnutnd,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnutnd,set),.false. )
           call out_fstecr(pw_vtnd_plus,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'SPNV',Outd_convmult(pnvtnd,set),Outd_convadd(pnvtnd,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnvtnd,set),.false. )
           pw_utnd_plus(:,:,:)=0.
           pw_vtnd_plus(:,:,:)=0.
           naccu=0; naccv=0
           end if
           if ( pnttnd /= 0 ) then
           pw_ttnd_plus(:,:,:)=pw_ttnd_plus(:,:,:)/float(nacct)
           call out_fstecr(pw_ttnd_plus,l_minx,l_maxx,l_miny,l_maxy,hybt,&
                   'SPNT',Outd_convmult(pnutnd,set),Outd_convadd(pnutnd,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnttnd,set),.false. )
           pw_ttnd_plus(:,:,:)=0.
           nacct=0
           end if
           if ( pnqtnd /= 0 ) then
           pw_qtnd_plus(:,:,:)=pw_qtnd_plus(:,:,:)/float(naccq)
           call out_fstecr(pw_qtnd_plus,l_minx,l_maxx,l_miny,l_maxy,hybt,&
                   'SPNQ',Outd_convmult(pnutnd,set),Outd_convadd(pnutnd,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnqtnd,set),.false. )
           pw_qtnd_plus(:,:,:)=0.
           naccq=0
           end if

          if ( (pnsuum /= 0) .or. (pnsvvm /= 0) ) then
           call out_fstecr(pw_unest_wrk,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'SUUM',Outd_convmult(pnsuum,set),Outd_convadd(pnsuum,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnsuum,set),.false. )
           call out_fstecr(pw_vnest_wrk,l_minx,l_maxx,l_miny,l_maxy,hybm,&
                   'SVVM',Outd_convmult(pnsvvm,set),Outd_convadd(pnsvvm,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnsvvm,set),.false. )
          endif
           if ( pnsttm /= 0 ) then
           call out_fstecr(nest_t,l_minx,l_maxx,l_miny,l_maxy,hybt,&
                   'STTM',Outd_convmult(pnsttm,set),Outd_convadd(pnsttm,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnsttm,set),.false. )
           end if
           if ( pnsqqm /= 0 ) then
           call out_fstecr(nest_tr,l_minx,l_maxx,l_miny,l_maxy,hybt,&
                   'SQQM',Outd_convmult(pnsqqm,set),Outd_convadd(pnsqqm,set),&
                   kind,-1,G_nk, indo, nko,Outd_nbit(pnsqqm,set),.false. )
           end if


         if (pnuv /= 0) then
            do k = 1, G_nk
               do j = j0, jn
               do i = i0, in
                  uu(i,j,k) = sqrt(pw_uu_plus(i,j,k)*pw_uu_plus(i,j,k)+ &
                                   pw_vv_plus(i,j,k)*pw_vv_plus(i,j,k))
               end do
               end do
            end do
            call out_fstecr(uu,l_minx,l_maxx,l_miny,l_maxy,hybm      ,&
                 'UV  ',Outd_convmult(pnuv,set),Outd_convadd(pnuv,set),&
                 kind,-1,G_nk, indo, nko, Outd_nbit(pnuv,set),.false. )
            if (write_diag_lev) then
               do j = j0, jn
               do i = i0, in
                  uu(i,j,1) = sqrt(udiag(i,j)*udiag(i,j)+ &
                                   vdiag(i,j)*vdiag(i,j))
               end do
               end do
               call out_fstecr(uu,l_minx,l_maxx,l_miny,l_maxy, hybm_gnk2,&
                       'UV  ',Outd_convmult(pnuv,set),Outd_convadd(pnuv,set),&
                       Level_kind_diag,-1,1,ind0,1,Outd_nbit(pnuv,set),.false. )
            end if
         end if
         deallocate(indo)

      else   ! Output on pressure levels

         nullify (pw_log_pm)
         istat= gmm_get(gmmk_pw_log_pm_s, pw_log_pm)

!        Set kind to 2 for pressure output
         kind=2
!        Setup the indexing for output
         nko=Level_max(levset)
         allocate ( indo(nko), rf(nko) , prprlvl(nko), &
                    cible(l_minx:l_maxx,l_miny:l_maxy,nko) )
         do i = 1, nko
            indo(i)=i
            rf(i)= Level(i,levset)
            prprlvl(i) = rf(i) * 100.0
            cible(:,:,i) = log(prprlvl(i))
         end do

         allocate(uu_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
         allocate(vv_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
         uu(:,:,1:G_nk) = pw_uu_plus(:,:,1:G_nk)
         vv(:,:,1:G_nk) = pw_vv_plus(:,:,1:G_nk)
         if (out3_sfcdiag_L) then
            uu(:,:,G_nk+1) = udiag
            vv(:,:,G_nk+1) = vdiag
         else
            uu(:,:,G_nk+1) = pw_uu_plus(:,:,G_nk)
            vv(:,:,G_nk+1) = pw_vv_plus(:,:,G_nk)
         end if

      erau_model_wrk(:,:,1:l_nk)=pw_unest_wrk(:,:,1:l_nk)
      erau_model_wrk(:,:,l_nk+1)=pw_unest_wrk(:,:,l_nk)
      call out_padbuf(erau_model_wrk,l_minx,l_maxx,l_miny,l_maxy,l_nk+1)

      erav_model_wrk(:,:,1:l_nk)=pw_vnest_wrk(:,:,1:l_nk)
      erav_model_wrk(:,:,l_nk+1)=pw_vnest_wrk(:,:,l_nk)
      call out_padbuf(erav_model_wrk,l_minx,l_maxx,l_miny,l_maxy,l_nk+1)

      eraq_model_wrk(:,:,1:l_nk)=nest_tr(:,:,1:l_nk)
      eraq_model_wrk(:,:,l_nk+1)=nest_tr(:,:,l_nk)
      call out_padbuf(eraq_model_wrk,l_minx,l_maxx,l_miny,l_maxy,l_nk+1)

!        Vertical interpolation

         call vertint2 ( uu_pres, cible, nko, uu, pw_log_pm, G_nk+1,&
                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
                         inttype=Out3_vinterp_type_S )
         call vertint2 ( vv_pres, cible, nko, vv, pw_log_pm, G_nk+1,&
                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
                         inttype=Out3_vinterp_type_S )

         if (pnuv /= 0) then
            allocate(uv_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
            do k =  1, nko
            do j = j0, jn
            do i = i0, in
              uv_pres(i,j,k) = sqrt(uu_pres(i,j,k)*uu_pres(i,j,k)+ &
                                    vv_pres(i,j,k)*vv_pres(i,j,k))
            end do
            end do
            end do
            if (Outd_filtpass(pnuv,set) > 0) &
               call filter( uv_pres,Outd_filtpass(pnuv,set),&
                             Outd_filtcoef(pnuv,set), &
                             l_minx,l_maxx,l_miny,l_maxy,nko)
            call out_fstecr(uv_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'UV  ',Outd_convmult(pnuv,set),Outd_convadd(pnuv,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnuv,set),.false. )
            deallocate (uv_pres)
         end if

         if ( (pnuu /= 0) .or. (pnvv /= 0) )then
            if (Outd_filtpass(pnuu,set) > 0) &
                call filter( uu_pres,Outd_filtpass(pnuu,set),&
                              Outd_filtcoef(pnuu,set), &
                              l_minx,l_maxx,l_miny,l_maxy,nko)
            call out_fstecr(uu_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'UU  ',Outd_convmult(pnuu,set),Outd_convadd(pnuu,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnuu,set),.false. )
            if (Outd_filtpass(pnvv,set) > 0) &
                 call filter( vv_pres,Outd_filtpass(pnvv,set),&
                               Outd_filtcoef(pnvv,set), &
                               l_minx,l_maxx,l_miny,l_maxy,nko)
            call out_fstecr(vv_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'VV  ',Outd_convmult(pnvv,set),Outd_convadd(pnvv,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnvv,set),.false. )
         end if

           allocate(erau_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
           allocate(erav_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
!           allocate(erat_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))
           allocate(eraq_pres(l_minx:l_maxx,l_miny:l_maxy,nko   ))

           if ( (pnsuu /= 0) .or. (pnsvv /= 0) ) then
         call vertint2 ( erau_pres, cible, nko, erau_model_wrk, pw_log_pm, G_nk+1,&
                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
                         inttype=Out3_vinterp_type_S )
         call vertint2 ( erav_pres, cible, nko, erav_model_wrk, pw_log_pm, G_nk+1,&
                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
                         inttype=Out3_vinterp_type_S )

            call out_fstecr(erau_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'SUU',Outd_convmult(pnsuu,set),Outd_convadd(pnsuu,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnsuu,set),.false. )
            call out_fstecr(erav_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'SVV',Outd_convmult(pnsvv,set),Outd_convadd(pnsvv,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnsvv,set),.false. )
           endif
           if ( pnsqq /= 0 ) then
!           call vertint2 ( eraq_pres, cible, nko, nest_tr, pw_log_pt, G_nk+1,&
!                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
!                         inttype=Out3_vinterp_type_S )
           call vertint2 ( eraq_pres, cible, nko, eraq_model_wrk, pw_log_pt, G_nk+1,&
                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
                         inttype=Out3_vinterp_type_S )
            call out_fstecr(eraq_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
                 'SQQ',Outd_convmult(pnsqq,set),Outd_convadd(pnsqq,set),&
                 kind,-1,nko, indo, nko, Outd_nbit(pnsqq,set),.false. )
           end if

!           if ( pnstt /= 0 ) then
!           call vertint2 ( erat_pres, cible, nko, nest_t, pw_log_pt, G_nk+1,&
!                         l_minx,l_maxx,l_miny,l_maxy, 1,l_ni,1,l_nj,&
!                         inttype=Out3_vinterp_type_S )
!            call out_fstecr(erat_pres,l_minx,l_maxx,l_miny,l_maxy,rf   ,&
!                 'STT',Outd_convmult(pnstt,set),Outd_convadd(pnstt,set),&
!                 kind,-1,nko, indo, nko, Outd_nbit(pnstt,set),.false. )
!           end if

!           deallocate(erau_pres,erav_pres,erat_pres,eraq_pres)
           deallocate(erau_pres,erav_pres,eraq_pres)

         deallocate(indo,rf,prprlvl,uu_pres,vv_pres,cible)

      end if
!
!-------------------------------------------------------------------
!
      return
      end subroutine out_uv
