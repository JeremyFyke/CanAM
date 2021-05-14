!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine lattenu6(atten, ib, ig, o3, q, co2, dp, dip, dt, dt0, &
                    inpt, il1, il2, ilg)
  !
  !     * jun 22,2013 - j.cole.   set the radiative effect of the moon
  !     *                         layer to zero at end (atten=0.),
  !     *                         so that balt=balx.
  !     * may 01,2012 - m.lazare. previous version lattenu5 for gcm16:
  !     *                         - calls attenue5 instead of attenue4.
  !     * feb 09,2009 - j.li.     previous version lattenu4 for gcm15h/i:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     *                         - calls attenue4 instead of attenue3.
  !     * apr 18,2008 - m.lazare/ previous version lattenu3 for gcm15g:
  !     *               j.li.     - calls attenue3 instead of attenue2.
  !     * may 05,2006 - m.lazare. previous version lattenu2 for gcm15e/f:
  !     *                         - pass integer :: variables "init" and
  !     *                           "nit" instead of actual integer
  !     *                           values, to "attenue" routines.
  !     * original version lattenu by jiangnan li.
  !----------------------------------------------------------------------c
  !     calculation of the attenuation for the downward flux above the   c
  !     model top level. since the temperature at 0.005 mb is unknown we c
  !     assume it is the same as that of model top level                 c
  !                                                                      c
  !     atten: for solar: the attenuation factor for downward flux from  c
  !            toa to the model top level; for longwave: the optical     c
  !            / diffuse factor                                          c
  !     dp:    here dp is only the pressure difference, different from   c
  !            that defined in raddriv. so there is a factor 1.02        c
  !     o3:    o3 mass mixing ratio                                      c
  !     q:     water vapor mass mixing ratio                             c
  !     dip:   interpretation factor for pressure between two            c
  !            neighboring standard input data pressure levels           c
  !     dt:    layer temperature - 250 k                                 c
  !     dt0:   temperature in moon layer - 250 k                         c
  !----------------------------------------------------------------------c
  implicit none
  real, dimension(5,28,5) :: cl1co2gh
  real, dimension(5,4) :: cl3cfgh
  real, dimension(5,4) :: cl3csgh
  real, dimension(5,28,3) :: cl3h2ogh
  real, dimension(5,4,2) :: cl5cfgh
  real, dimension(5,4,2) :: cl5csgh
  real, dimension(5,28,4) :: cl5h2ogh
  real, dimension(5,28,4) :: cl5o3gh
  real, dimension(5,28,7) :: cl7co2gh
  real, dimension(5,28,4) :: cl7h2ogh
  real, dimension(2) :: cl7o3gh
  real, dimension(5,28,3) :: cl8h2ogh
  real, dimension(5,28,6) :: cl9h2ogh
  real, dimension(5) :: gw1gh
  real, dimension(3) :: gw3gh
  real, dimension(4) :: gw5gh
  real, dimension(7) :: gw7gh
  real, dimension(3) :: gw8gh
  real, dimension(6) :: gw9gh
  integer :: i
  integer, intent(in) :: ib
  integer, intent(in) :: ig
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: isl
  integer :: ntl
  !
  real, intent(inout), dimension(ilg) :: atten !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: o3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: q !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dip !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dt0 !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rmu !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: inpt !< Variable description\f$[units]\f$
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
  !
  common /bandl1gh/  gw1gh,  cl1co2gh
  common /bandl3gh/  gw3gh,  cl3h2ogh, cl3csgh, cl3cfgh
  common /bandl5gh/  gw5gh,  cl5h2ogh, cl5o3gh, cl5csgh, cl5cfgh
  common /bandl7gh/  gw7gh,  cl7h2ogh, cl7co2gh, cl7o3gh
  common /bandl8gh/  gw8gh,  cl8h2ogh
  common /bandl9gh/  gw9gh,  cl9h2ogh
  !
  !     * number of vertical levels in absorber pressure-based coefficient
  !     * array.
  !
  data ntl /28/
  !=======================================================================
  if (ib == 1) then
    isl = 2
    call attenue5(atten, cl1co2gh(1,1,ig), co2, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 2) then
    do i = il1, il2
      atten(i) =  0.0
    end do ! loop 200
    !
  else if (ib == 3) then
    isl = 2
    call attenue5(atten, cl3h2ogh(1,1,ig), q, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 4) then
    do i = il1, il2
      atten(i) =  0.0
    end do ! loop 400
    !
  else if (ib == 5) then
    isl = 2
    call attenue5(atten, cl5o3gh(1,1,ig), o3, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 7) then
    isl = 2
    call attenue5(atten, cl7co2gh(1,1,ig), co2, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 8) then
    isl = 2
    call attenue5(atten, cl8h2ogh(1,1,ig), q, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 9) then
    isl = 2
    call attenue5(atten, cl9h2ogh(1,1,ig), q, dp, dip, dt, dt0, &
                  rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  end if
  !
  !     * set the radiative effect of the moon layer to zero.
  !
  do i = il1, il2
    atten(i) =  0.0
  end do
  !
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
