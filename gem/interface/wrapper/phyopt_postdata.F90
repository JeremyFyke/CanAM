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

   nadv_Tr3d_ntr=0
   adv_Tr3d_ntr=0

   do i = 1, nadv_MAXTR3D
      if( nadv_Tr3d_name_S(i) /= '' ) nadv_Tr3d_ntr = nadv_Tr3d_ntr+1
   end do
   do i = 1,adv_MAXTR3D
      if( adv_Tr3d_name_S(i) /= '' ) adv_Tr3d_ntr = adv_Tr3d_ntr+1
   end do

   if (ntraca /= (adv_Tr3d_ntr-1)) then
      write(*,*) "checking advective tracer number"
      stop
   end if

   if (ntracna /= nadv_Tr3d_ntr) then
      write(*,*) "checking non-advective tracer number"
      stop
   end if

   do i = 1, adv_Tr3d_ntr-1
      read(adv_trmw(i+1), *) adv_itrmw(i)
      read(adv_trphs(i+1), '(i2)') adv_itrphs(i)
      read(adv_trwet(i+1), '(i2)') adv_itrwet(i)
      read(adv_trdry(i+1), '(i2)') adv_itrdry(i)
      read(adv_trcch(i+1), '(i2)') adv_itrcch(i)
      itradv(i) = 1
      itrphs(i) = adv_itrphs(i)
      itrwet(i) = adv_itrwet(i)
      itrdry(i) = adv_itrdry(i)
      itrcch(i) = adv_itrcch(i)
   end do

   do i = 1, nadv_Tr3d_ntr
      read(nadv_trmw(i), *) nadv_itrmw(i)
      read(nadv_trphs(i), '(i2)') nadv_itrphs(i)
      read(nadv_trwet(i), '(i2)') nadv_itrwet(i)
      read(nadv_trdry(i), '(i2)') nadv_itrdry(i)
      read(nadv_trcch(i), '(i2)') nadv_itrcch(i)
      itradv(adv_Tr3d_ntr+i-1) = 0
      itrphs(adv_Tr3d_ntr+i-1) = nadv_itrphs(i)
      itrwet(adv_Tr3d_ntr+i-1) = nadv_itrwet(i)
      itrdry(adv_Tr3d_ntr+i-1) = nadv_itrdry(i)
      itrcch(adv_Tr3d_ntr+i-1) = nadv_itrcch(i)
   end do

   call get_tr_rank ('LWC',  ilwc)
   call get_tr_rank ('IWC',  iiwc)
   call get_tr_rank ('BCO',  ibco)
   call get_tr_rank ('BCY',  ibcy)
   call get_tr_rank ('OCO',  ioco)
   call get_tr_rank ('OCY',  iocy)
   call get_tr_rank ('SSA',  issa)
   call get_tr_rank ('SSC',  issc)
   call get_tr_rank ('DUA',  idua)
   call get_tr_rank ('DUC',  iduc)
   call get_tr_rank ('DMS',  idms)
   call get_tr_rank ('SO2',  iso2)
   call get_tr_rank ('SO4',  iso4)
   call get_tr_rank ('HPO',  ihpo)
   call get_tr_rank ('H2O',  ih2o)
#if defined (carbon)
   call get_tr_rank ('CO2',  ico2)
#endif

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
