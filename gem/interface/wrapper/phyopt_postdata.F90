!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#include "cppdef_config.h"

      SUBROUTINE PHYOPT_POSTDATA
      use debaexe
      use phy_options
      use psizes_19
!      use comrow12
      implicit none
!
!#include "debaexe.cdk"
!#include "psizes_18.cdk"

#include <WhiteBoard.hf>
!
        integer i, ier, nc4to8


        nadv_Tr3d_ntr=0
        adv_Tr3d_ntr=0

        do i=1,nadv_MAXTR3D
          if( nadv_Tr3d_name_S(i) .ne. '' ) nadv_Tr3d_ntr = nadv_Tr3d_ntr+1
        enddo
        do i=1,adv_MAXTR3D
          if( adv_Tr3d_name_S(i) .ne. '' ) adv_Tr3d_ntr = adv_Tr3d_ntr+1
        enddo

        if(ntraca.ne.(adv_Tr3d_ntr-1)) then
                write(*,*) "checking advective tracer number"
                stop
        endif

        if(ntracna.ne.nadv_Tr3d_ntr) then
                write(*,*) "checking non-advective tracer number"
                stop
        endif

        do i=1,adv_Tr3d_ntr-1
        read(adv_trmw(i+1),*) adv_itrmw(i)
        read(adv_trphs(i+1),'(i2)') adv_itrphs(i)
        read(adv_trwet(i+1),'(i2)') adv_itrwet(i)
        read(adv_trdry(i+1),'(i2)') adv_itrdry(i)
        read(adv_trcch(i+1),'(i2)') adv_itrcch(i)
        itradv(i) = 1
        itrphs(i) = adv_itrphs(i)
        itrwet(i) = adv_itrwet(i)
        itrdry(i) = adv_itrdry(i)
        itrcch(i) = adv_itrcch(i)
        enddo

        do i=1,nadv_Tr3d_ntr
        read(nadv_trmw(i),*) nadv_itrmw(i)
        read(nadv_trphs(i),'(i2)') nadv_itrphs(i)
        read(nadv_trwet(i),'(i2)') nadv_itrwet(i)
        read(nadv_trdry(i),'(i2)') nadv_itrdry(i)
        read(nadv_trcch(i),'(i2)') nadv_itrcch(i)
        itradv(adv_Tr3d_ntr+i-1) = 0
        itrphs(adv_Tr3d_ntr+i-1) = nadv_itrphs(i)
        itrwet(adv_Tr3d_ntr+i-1) = nadv_itrwet(i)
        itrdry(adv_Tr3d_ntr+i-1) = nadv_itrdry(i)
        itrcch(adv_Tr3d_ntr+i-1) = nadv_itrcch(i)
        enddo

      call get_tr_rank ('LWC'  ,ILWC)
      call get_tr_rank ('IWC'  ,IIWC)
      call get_tr_rank ('BCO'  ,IBCO)
      call get_tr_rank ('BCY'  ,IBCY)
      call get_tr_rank ('OCO'  ,IOCO)
      call get_tr_rank ('OCY'  ,IOCY)
      call get_tr_rank ('SSA'  ,ISSA)
      call get_tr_rank ('SSC'  ,ISSC)
      call get_tr_rank ('DUA'  ,IDUA)
      call get_tr_rank ('DUC'  ,IDUC)
      call get_tr_rank ('DMS'  ,IDMS)
      call get_tr_rank ('SO2'  ,ISO2)
      call get_tr_rank ('SO4'  ,ISO4)
      call get_tr_rank ('HPO'  ,IHPO)
      call get_tr_rank ('H2O'  ,IH2O)
#if defined (carbon)
      call get_tr_rank ('CO2'  ,ICO2)
#endif
!      call get_tr_rank ('HU'   ,IRHU)



!     ntld=0
!     do i=1,tile_MAX
!     if(tile_ilt_S(i).ne.'') ntld=ntld+1
!     enddo
	    do i=1,ntld
	    iltnam(i)=nc4to8(tile_ilt_S(i))
	    enddo

!     ntlk=0
!     do i=1,tile_MAX
!     if(tile_ikt_S(i).ne.'') ntlk=ntlk+1
!     enddo
     do i=1,ntlk
     iktnam(i)=nc4to8(tile_ikt_S(i))
     enddo

!     ntwt=0
!     do i=1,tile_MAX
!     if(tile_iwt_S(i).ne.'') ntwt=ntwt+1
!     enddo
     do i=1,ntwt
     iwtnam(i)=nc4to8(tile_iwt_S(i))
     enddo

!	    im=ntld+ntlk+ntwt
!     ntlkd = max (ntlk, 1)

!	    ilgl=ilg*ntld
!	    ilgk=ilg*ntlk
!	    ilgw=ilg*ntwt
!	    ilgm=max(ilgl,ilgk,ilgw)
!     ilglc=ilgl*ican

      IULAK=2
      IRLWT=3
      IRLIC=4
      IOWAT=5
      IOSIC=6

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
