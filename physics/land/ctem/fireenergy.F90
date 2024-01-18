!> \fireenergy.F90
!> \This subroutine uses burned area and fuel consumed per area to calculate fire energy, 
!>  which will be used in CanAM/atmosphere for fire plume rise.
!!
!! @author Cynthia Whaley
!
! This subroutine is called by disturb.F90 when cffeps_plume=.true.

subroutine fireenergy (ilg,il1,il2,tot_emit_dom,burnarea,fienrol)
  
  use phys_consts, only : grav
  
  implicit none

  integer, intent(in)    :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in)    :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)    :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  real, intent(in), dimension(ilg)  :: burnarea        !< total area burned, km^2 \f$[km^2]\f$
  real, intent(in), dimension(ilg)  :: tot_emit_dom    !< fuel (dry organic matter, dom) consumed per area \f$[kg/m^2]\f$
  real, intent(out), dimension(ilg) :: fienrol         !< fire energy that goes into the plume \f$[J]\f$
  
  ! internal work fields
  integer :: i
  real, dimension(ilg) :: toten !< total fire energy \f$[joules]\f$
  real, dimension(ilg) :: A     !< burned area in \f$[m^2]\f$

  ! Coefficients for the energy equation:
  real, parameter :: H = 18000.0 * 1.0e3 !< heat of combustion = 18 000 kJ/kg for dry wood, converted to \f$[J/kg]\f$

  ! initialize
  do i = il1, il2
    toten(i) = 0.0
    A(i) = 0.0
  end do

  ! Fire energy calculation
  do i = il1, il2
    if(burnarea(i)>0.0 .and. tot_emit_dom(i)>0.0) then
       A(i) = 1000.0 * 1000.0 * burnarea(i)     ! convert from km^2 to m^2 
       toten(i) = H * tot_emit_dom(i) * A(i)
       fienrol(i) = 0.2 * toten(i)  ! [CW] see note below.
    else
       fienrol(i) = 0.0
    end if
  end do
  ! Note: not all fire energy goes into the plume. There are 5 other 'compartments' for the fire energy. See
  ! mach_cffeps_energy.F90 on how to calculate the plume energy specifically. For now, just to get the 'plumbing'
  ! working, a simplification of 0.2*toten is used, as its dry fuel consumed, but energy calculation expects wet. 
  ! This is noted in the CFFEPS report to be a reasonable value (they say 10-20%). 
  
  
  return
end subroutine fireenergy
!> \file
!> Energy Balance of a Fire required for Plume Rise
!!     Anderson, K.R.; Pankratz, A; Mooney, C. 2011.   
!!     A thermodynamic approach to estimating smoke plume heights.
!!     In 9th Symp. on Fire and Forest Meteorology, 
!!     Oct 18-20, 2011.  Palm Springs, CA.
!!     Am. Meteorol. Soc., Boston, MS.
!!
