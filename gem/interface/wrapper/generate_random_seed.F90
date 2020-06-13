!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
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

!**s/r generate_random_seed - generate random seeds 
!
      subroutine generate_random_seed ( Minx,Maxx,Miny,Maxy,KOUNT)
      use phy_typedef
      use phy_getmeta_mod, only: phy_getmeta
      implicit none
#include <arch_specific.hf>

      integer Minx,Maxx,Miny,Maxy
      integer KOUNT

!author
!     Minwei QIAN Summer 2017
!

#include "gmm.hf"
#include "var_gmm.cdk"
#include "cccma_seed.cdk"

      integer i, j, k, istat
      integer N_SIZE
      integer, allocatable :: ISEED(:)
      real R_MAX, R_ONE
      real F_ran1(Minx:Maxx,Miny:Maxy)
      real F_ran2(Minx:Maxx,Miny:Maxy)
      real F_ran3(Minx:Maxx,Miny:Maxy)
      real F_ran4(Minx:Maxx,Miny:Maxy)

      R_MAX=2**30
      R_ONE=1.

      call random_seed (SIZE = N_SIZE)
      allocate ( ISEED(N_SIZE) )

      ISEED(:) = ABS(KOUNT)*2+2
      call random_seed( PUT=ISEED(1:N_SIZE) )

      call random_number( F_ran1 )
      call random_number( F_ran2 )
      call random_number( F_ran3 )
      call random_number( F_ran4 )

      F_ran1(:,:)=F_ran1(:,:)*R_MAX
      F_ran2(:,:)=F_ran2(:,:)*R_MAX
      F_ran3(:,:)=F_ran3(:,:)*R_MAX
      F_ran4(:,:)=F_ran4(:,:)*R_MAX

        do i=Minx,Maxx
          do j=Miny,Maxy
	  F_ran1(i,j)=max(F_ran1(i,j),R_ONE)
          F_ran2(i,j)=max(F_ran2(i,j),R_ONE)
          F_ran3(i,j)=max(F_ran3(i,j),R_ONE)
          F_ran4(i,j)=max(F_ran4(i,j),R_ONE)
!
	  F_ran1(i,j)=min(F_ran1(i,j),R_MAX)
          F_ran2(i,j)=min(F_ran2(i,j),R_MAX)
          F_ran3(i,j)=min(F_ran3(i,j),R_MAX)
          F_ran4(i,j)=min(F_ran4(i,j),R_MAX)
          enddo
        enddo

      istat = gmm_get (gmmk_seed1_s,iseed1,meta2d)
      iseed1=F_ran1
      istat = gmm_get (gmmk_seed2_s,iseed2,meta2d)
      iseed2=F_ran2
      istat = gmm_get (gmmk_seed3_s,iseed3,meta2d)
      iseed3=F_ran3
      istat = gmm_get (gmmk_seed4_s,iseed4,meta2d)
      iseed4=F_ran4

      return
      end
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.  
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
