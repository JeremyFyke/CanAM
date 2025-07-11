!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine qglake(qg, & ! output
                  gt,ps, & ! input
                  delt,ilg,iis,iif)
  !
  !     * nov 24/16 - m.lazare. new version for gcm19+:
  !     *                       based on oifprp10, but only calculates qg.
  !
  !     * calculates ground specific humidity over water and ice.
  !
  use phys_consts, only : eps1, eps2
  use phys_functions, only: saturation_water_vapour_pressure
  implicit none
  !
  real, intent(in) :: delt  !< Variable description\f$[units]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iis !< Variable description\f$[units]\f$
  integer, intent(in) :: iif !< Variable description\f$[units]\f$
  !
  !     * output or i/o fields:
  !
  real, intent(inout), dimension(ilg) :: qg !< Variable description\f$[units]\f$
  !
  !     * input fields:
  !
  real, intent(in), dimension(ilg) :: gt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ps !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  integer :: i !< Variable description\f$[units]\f$
  real :: est
  !
  !-----------------------------------------------------------------------
  do i = iis,iif
    !
    !       * saturation specific humidity at ground temperature and pressure.
    !       * compute the fractional probability of water phase existing
    !       * as a function of temperature (from rockel,
    !       * raschke and weyres, beitr. phys. atmosph., 1991.)
    !
    est = saturation_water_vapour_pressure(gt(i))
    qg(i) = eps1 * est / ((0.01*ps(i)) - eps2 * est)
  end do ! loop 100
  !--------------------------------------------------------------------
  return
end subroutine qglake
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

