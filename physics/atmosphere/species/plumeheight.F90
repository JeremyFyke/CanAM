!> \file
!> \brief Option to calculate CFFEPS-based wild fire plume height from fire energy.
!!
!! @author Cynthia Whaley
!   

subroutine plumeheight(ilg,il1,il2,ilev)
  
  use agcm_types_mod,   only: phys_options

  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$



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
