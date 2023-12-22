!> \file
!> \brief Option to calculated CFFEPS wild fire plume height from fire energy.
!!
!! @author Cynthia Whaley
!   

subroutine plumeheight( )

implicit none

use agcm_types_mod,   only: phys_options


  return
end subroutine plumeheight
!> \file
!> Plume height calculation was modelled off of that for the Canadian Forest Fire Emission 
!! Prediction System (CFFEPS). See Chen et al (2019)
!! 
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
