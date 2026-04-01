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
!---------------------------------- LICENCE END --------------------------------

!*s/r bias_fld - 
!             - and applying bias tendency directly

      subroutine bias_fld ( F_Minx, F_Maxx, F_Miny, F_Maxy,  &
                           F_Nk,  Fld_S )
      use spn_options
      use gmm_vt1
      use gmm_pw
      use phy_itf, only: phy_get
      use, intrinsic :: iso_fortran_env
      implicit none
#include <arch_specific.hf>

      integer  F_Minx, F_Maxx, F_Miny, F_Maxy
      integer  F_Nk
      character (len=1) Fld_S


      real, dimension(:,:,:), pointer :: fld3d=>null()

      integer istat

      integer kk

!
!----------------------------------------------------------------------
!
!
      if (Fld_S == 't') then
!
         fld3d => tt1
         istat = phy_get(nest_biast, 'BIAST')
         do kk=1, F_Nk
         fld3d (F_Minx:F_Maxx,F_Miny:F_Maxy,kk)= -prof_bt(kk)*  &
              nest_biast(F_Minx:F_Maxx,F_Miny:F_Maxy,kk) + &
                   fld3d(F_Minx:F_Maxx,F_Miny:F_Maxy,kk)
         enddo
      end if
!
      if (Fld_S == 'u') then
!
         fld3d => ut1
         istat = phy_get(nest_biasu, 'BIASU')
         do kk=1, F_Nk
         fld3d (F_Minx:F_Maxx,F_Miny:F_Maxy,kk)= -prof_buv(kk)* &
         1.94384*nest_biasu(F_Minx:F_Maxx,F_Miny:F_Maxy,kk) + &
                   fld3d(F_Minx:F_Maxx,F_Miny:F_Maxy,kk)
         enddo
      end if
!
      if (Fld_S == 'v') then
!
         fld3d => vt1
         istat = phy_get(nest_biasv, 'BIASV')
         do kk=1, F_Nk
         fld3d (F_Minx:F_Maxx,F_Miny:F_Maxy,kk)= -prof_buv(kk)* &
         1.94384*nest_biasv(F_Minx:F_Maxx,F_Miny:F_Maxy,kk) + &
                   fld3d(F_Minx:F_Maxx,F_Miny:F_Maxy,kk)
         enddo
      end if
!
!----------------------------------------------------------------------
!
      return
      end subroutine bias_fld

