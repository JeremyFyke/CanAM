!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      function mapmod2phy(F_imod,F_jmod,F_lcl_ni,F_dim_ni)
      implicit none

      integer, dimension(2) :: mapmod2phy
      integer :: F_imod   !<Variable description\f$[units]\f$
      integer :: F_jmod   !<Variable description\f$[units]\f$
      integer :: F_lcl_ni !<Variable description\f$[units]\f$
      integer :: F_dim_ni !<Variable description\f$[units]\f$

      integer :: nmod,ijm,iphy,jphy
!
!     ---------------------------------------------------------------
!

      nmod = (F_jmod-1) * F_lcl_ni
      ijm = nmod+F_imod
      jphy= ijm/F_dim_ni + min(1,mod(ijm,F_dim_ni))
      iphy= ijm - (jphy-1)*F_dim_ni
      mapmod2phy(1) = iphy
      mapmod2phy(2) = jphy
!
      end function mapmod2phy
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
