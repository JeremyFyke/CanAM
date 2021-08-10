!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine get_tr_rank(F_vn_S, F_rank)
   use phy_options
   implicit none
!
   character*(*) :: F_vn_S !<Variable description\f$[units]\f$
   integer :: F_rank       !<Variable description\f$[units]\f$

   integer :: i

   do i = 1, adv_Tr3d_ntr
      if (trim(adv_Tr3d_name_S(i)) == trim(F_vn_S)) F_rank = i - 1
   end do
   do i = 1, nadv_Tr3d_ntr
      if (trim(nadv_Tr3d_name_S(i)) == trim(F_vn_S)) F_rank = i + adv_Tr3d_ntr-1
   end do

   return
 end subroutine get_tr_rank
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
