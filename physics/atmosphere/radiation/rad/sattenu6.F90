!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine sattenu6 (atten, ib, ig, rmu, o3, co2, ch4, o2, dp, &
                     dip, dt, dt0, inpt, gh, il1, il2, ilg)
  !
  !     * jun 22,2013 - j.cole.   set the radiative effect of the moon
  !     *                         layer to zero at end (atten=1.),
  !     *                         so that balt=balx (full transmission).
  !     * may 01,2012 - m.lazare. previous version sattenu5 for gcm16:
  !     *                         - calls attenue5 instead of attenue4.
  !     * feb 09,2009 - j.li.     previous version sattenu4 for gcm15h/i:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     *                         - calls attenue4 instead of attenue3.
  !     * apr 21,2008 - l.solheim/ previous version sattenu3 for gcm15g:
  !     *               m.lazare/  - cosmetic change to add threadprivate
  !     *               j.li.        for common block "trace", in support
  !     *                            of "radforce" model option.
  !     *                          - calls attenue3 instead of attenue2.
  !     *                          - update o3 and add ch4 effect.
  !     * may 05,2006 - m.lazare. previous version sattenu2 for gcm15e/f:
  !     *                         - pass integer :: variables "init" and
  !     *                           "nit" instead of actual integer
  !     *                           values, to "attenue" routines.
  !     * original version sattenu by jiangnan li.
  !----------------------------------------------------------------------c
  !     calculation of solar attenuation above the model top level. for  c
  !     band1 only o3 and o2 are considered, the contribution of other   c
  !     gases is small. for band 3 and 4, co2 is considered for gh       c
  !                                                                      c
  !     atten: attenuation factor for downward flux from toa to the      c
  !            model top level                                           c
  !     o3:    averged o3 mass mixing ratio above the model top level    c
  !     co2:   co2 mass mixing ratio at model top layer                  c
  !     o2:    o2 mass mixing ratio at model top layer                   c
  !     dp:    here dp is only the pressure difference, different from   c
  !            that defined in raddriv. so there is a factor 1.02        c
  !     dip:   interpretation factor for pressure                        c
  !     dt:    layer temperature - 250 k                                 c
  !     dt0:   temperature in moon layer - 250 k                         c
  !----------------------------------------------------------------------c
  implicit none
  real :: cs1o21
  real :: cs1o2gh3
  real, dimension(3,6) :: cs1o3
  real, dimension(3,3) :: cs1o3gh
  real, dimension(5,28) :: cs2h2ogh
  real, dimension(5,28,3) :: cs2o2gh
  real, dimension(5,28,4) :: cs3co2gh
  real, dimension(5,28,2) :: cs3h2ogh
  real, dimension(5,28) :: cs4ch4gh
  real, dimension(5,28,6) :: cs4co2gh
  real, dimension(5,28,6) :: cs4h2ogh
  real :: dto3
  real, dimension(6) :: gws1
  real, dimension(3) :: gws1gh
  real, dimension(4) :: gws2gh
  real, dimension(4) :: gws3gh
  real, dimension(9) :: gws4gh
  integer :: i
  integer, intent(in) :: ib
  integer, intent(in) :: ig
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: im
  integer :: isl
  integer :: ntl
  real :: tau
  !
  real, intent(inout), dimension(ilg) :: atten !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rmu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: o3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ch4 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: o2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dip !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dt0 !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: inpt !< Variable description\f$[units]\f$
  logical, intent(in) :: gh !< Variable description\f$[units]\f$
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
  common /bands1/ gws1, cs1o3, cs1o21
  !
  common /bands1gh/ gws1gh, cs1o3gh, cs1o2gh3
  common /bands2gh/ gws2gh, cs2h2ogh, cs2o2gh
  common /bands3gh/ gws3gh, cs3h2ogh, cs3co2gh
  common /bands4gh/ gws4gh, cs4h2ogh, cs4co2gh, cs4ch4gh
  !
  !     * number of vertical levels in absorber pressure-based coefficient
  !     * array.
  !
  data ntl /28/
  !=======================================================================
  if (ib == 1) then
    if (gh) then
      if (ig == 3) then
        do i = il1, il2
          dto3     =  dt(i) + 23.13
          tau      =  1.02 * ((cs1o3gh(1,ig) + dto3 * &
                     (cs1o3gh(2,ig) + dto3 * cs1o3gh(3,ig))) * &
                     o3(i) +  cs1o2gh3 * o2(i)) * dp(i)
          atten(i) =  exp( - tau / rmu(i))
        end do ! loop 100
      else
        do i = il1, il2
          dto3     =  dt(i) + 23.13
          tau      =  1.02 * (cs1o3gh(1,ig) + dto3 * &
                     (cs1o3gh(2,ig) + dto3 * cs1o3gh(3,ig))) * &
                     o3(i) * dp(i)
          atten(i) =  exp( - tau / rmu(i))
        end do ! loop 110
      end if
    else
      !
      if (ig == 1) then
        do i = il1, il2
          dto3     =  dt(i) + 23.13
          tau      =  1.02 * ((cs1o3(1,ig) + dto3 * (cs1o3(2,ig) + &
                     dto3 * cs1o3(3,ig))) * o3(i) + &
                     cs1o21 * o2(i)) * dp(i)
          atten(i) =  exp( - tau / rmu(i))
        end do ! loop 120
      else
        do i = il1, il2
          dto3     =  dt(i) + 23.13
          tau      =  1.02 * (cs1o3(1,ig) + dto3 * (cs1o3(2,ig) + &
                     dto3 * cs1o3(3,ig))) * o3(i) * dp(i)
          atten(i) =  exp( - tau / rmu(i))
        end do ! loop 130
      end if
    end if
    !
  else if (ib == 2) then
    if (ig == 1) then
      do i = il1, il2
        atten(i)   =  1.0
      end do ! loop 200
    else
      im = ig - 1
      isl = 1
      call attenue5 (atten, cs2o2gh(1,1,im), o2, dp, dip, dt, &
                     dt0, rmu, inpt, ntl, isl, il1, il2, ilg)
    end if
    !
  else if (ib == 3) then
    isl = 1
    call attenue5 (atten, cs3co2gh(1,1,ig), co2, dp, dip, dt, dt0, &
                   rmu, inpt, ntl, isl, il1, il2, ilg)
    !
  else if (ib == 4) then
    isl = 1
    if (ig /= 4 .and. ig /= 6 .and. ig /= 8) then
      if (ig <= 3)  im =  ig
      if (ig == 5)  im =  ig - 1
      if (ig == 7)  im =  ig - 2
      if (ig == 9)  im =  ig - 3
      call attenue5 (atten, cs4co2gh(1,1,im), co2, dp, dip, dt, &
                     dt0, rmu, inpt, ntl, isl, il1, il2, ilg)
    else if (ig == 4) then
      call attenue5 (atten, cs4ch4gh, ch4, dp, dip, dt, dt0, rmu, &
                     inpt, ntl, isl, il1, il2, ilg)
    else
      do i = il1, il2
        atten(i)   =  1.0
      end do ! loop 400
    end if
  end if
  !
  !     * set the radiative effect of the moon layer to one (full
  !     * transmission).
  !
  do i = il1, il2
    atten(i) =  1.0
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
