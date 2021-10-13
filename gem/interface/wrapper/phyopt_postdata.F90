!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#include "cppdef_config.h"

 subroutine phyopt_postdata
   use debaexe
   use phy_options
   use psizes_19
   implicit none
!
   integer :: i, ier
   integer, external :: nc4to8


!     ntld=0
!     do i=1,tile_MAX
!     if(tile_ilt_S(i).ne.'') ntld=ntld+1
!     enddo
   do i = 1, ntld
      iltnam(i) = nc4to8(tile_ilt_S(i))
   end do

!     ntlk=0
!     do i=1,tile_MAX
!     if(tile_ikt_S(i).ne.'') ntlk=ntlk+1
!     enddo
   do i = 1, ntlk
      iktnam(i) = nc4to8(tile_ikt_S(i))
   end do

!     ntwt=0
!     do i=1,tile_MAX
!     if(tile_iwt_S(i).ne.'') ntwt=ntwt+1
!     enddo
   do i = 1, ntwt
      iwtnam(i) = nc4to8(tile_iwt_S(i))
   end do

!   im=ntld+ntlk+ntwt
!   ntlkd = max (ntlk, 1)

!    ilgl=ilg*ntld
!    ilgk=ilg*ntlk
!    ilgw=ilg*ntwt
!    ilgm=max(ilgl,ilgk,ilgw)
!    ilglc=ilgl*ican

   iulak = 2
   irlwt = 3
   irlic = 4
   iowat = 5
   iosic = 6

   return
 end subroutine phyopt_postdata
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
