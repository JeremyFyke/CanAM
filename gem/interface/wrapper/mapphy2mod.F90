!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      function mapphy2mod(F_iphy,F_jphy,F_offi,F_offj,F_lcl_ni,F_lcl_nj,F_dim_ni)
      implicit none

      integer, dimension(2) :: mapphy2mod
      integer, intent(in)  :: F_iphy   !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_jphy   !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_offi   !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_offj   !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_lcl_ni !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_lcl_nj !<Variable description\f$[units]\f$
      integer, intent(in)  :: F_dim_ni !<Variable description\f$[units]\f$

      integer :: nphy,ijp,jmod
!
!     ---------------------------------------------------------------
!
      nphy = (F_jphy-1) * F_dim_ni
      ijp = min (nphy+F_iphy,F_lcl_ni*F_lcl_nj)
      jmod= ijp/F_lcl_ni + min(1,mod(ijp,F_lcl_ni))
      mapphy2mod(1)= ijp - (jmod-1)*F_lcl_ni + F_offi
      mapphy2mod(2)= jmod + F_offj

!
      end function mapphy2mod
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
