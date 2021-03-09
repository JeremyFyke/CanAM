!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine sdet4 (mnth, day)
  !
  !     * jun 13/06 - m.lazare. new version for gcm15f:
  !     *                       cossd,sinsd,rrsq now real(8) :: and all
  !     *                       (not just ecc) in common block, ie
  !     *                       cossd and sinsd not passed back out.
  !     * sep 30/97 - m.lazare. previous version sdet3.
  !     *                       eccentricity, obliquity and procession
  !     *                       period values modified slightly to
  !     *                       match amip2 standards.
  !     * oct 28/93 - b.denis. previous version sdet2 for gcm11.
  !     * apr 10/81 - j.d.henderson. original version sdet.
  !
  !     this routine calculates for a given day the solar declination
  !     and a ratio factor that modulates the solar constant. it also
  !     calculates the month of which the day belong.
  !     -----------------------------------------------------------------
  !
  !                       d  i  c  t  i  o  n  a  r  y
  !
  !       cossd --> cosine of solar declination.
  !       day ----> value of (real) iday passed from main.
  !       daypyr -> days in year.
  !       deg2rad-> conversion factor from degrees to radians.
  !       dec ----> solar declination.
  !       dy -----> day counter.
  !       ECC ----> ECCENTRICITY OF EARTH'S ORBIT.
  !       eqnx ---> vernal equinox, 21 march at noon (=80.5)
  !       jdy ----> integer :: value of julian day.
  !       jdyacc -> variable for day of month determination.
  !       jyr ----> integer :: value of year.
  !       lval ---> month index.
  !       maxday -> maximum allowed day in year.
  !       mnth ---> month of the year for given day(jan=1,feb=2..,dec=12)
  !       mnthdy -> identification for day of month.
  !       month --> days in each month, beginning with january.
  !       obq ----> obliquity factor in degres.
  !       obqr ---> obliquity factor in radians.
  !       omega --> precession factor in degres (=angle between equinox
  !                 and perihelion mesured conterclockwise).
  !       omegar -> precession factor in radians.
  !       rrsq ---> ratio of square mean annual value orbital radius
  !                 (due eccentricc orbit) to the current value.
  !                 passed through common block to shortwave radiation.
  !       sinsd --> sine of solar declination.
  !       tanomal-> true anomaly (real :: angle between perihelion and
  !                 the current position of the earth on its orbit.
  !       tlambda-> true longitude( real :: angle between vernal equinox
  !                 and the current position of the earth on its orbit.
  !     -----------------------------------------------------------------

  implicit none
  real, intent(inout) :: day
  real :: daypyr
  real :: dec
  real :: deg2rad
  real :: ecc
  real :: eqnx
  integer :: jdy
  integer :: jdyacc
  integer :: jyr
  integer :: l
  integer :: lval
  integer :: maxday
  integer, intent(inout) :: mnth
  real :: obq
  real :: obqr
  real :: omega
  real :: omegar
  real :: pi
  real :: tanomal
  real :: tlambda

  integer, dimension(12) :: month
  !
  !     * COMMON BLOCK TO PASS INFORMATION OF EARTH'S ECCENTRIC ORBIT
  !     * to physics and radiation.
  !
  real           :: rrsq
  real           :: cossd
  real           :: sinsd
  common /eccent/rrsq,cossd,sinsd
  !
  data month/31,28,31,30,31,30,31,31,30,31,30,31/
  data pi/3.1415926535898/
  !
  !     * astronomical parameters (1950 ad values) (angles are in degrees).
  !
  data daypyr/365./
  data eqnx/80.5/
  data ecc/.016715/
  data omega/282.7/
  data obq/23.441/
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
  !     -----------------------------------------------------------------
  deg2rad = pi/180.
  obqr = obq * deg2rad
  omegar = omega * deg2rad
  !
  !     * all angles are in radians beyond here.
  !
  maxday = daypyr + 1.0e-2
  jdy = day + 1.0e-2
  jyr = jdy/maxday
  jdy = jdy - jyr * maxday
  !
  !     * to keep all days which are multiple of 365 in december
  !
  if (jdy == 0) jdy = 365
  !
  jdyacc = 0
  do l = 1,12
    lval = l
    jdyacc = jdyacc + month(l)
    if (jdy <= jdyacc) go to 241
  end do ! loop 251
241 mnth = lval
  !
  !     * get the true anomaly(tanomal) and the true longitude (tlambda).
  !
  call angles(tanomal,tlambda, daypyr,eqnx,ecc,omegar,day)
  !
  !     * determine factor to scale mean solar constant by in shortwave
  !     * RADIATION, TO ACCOUNT FOR EARTH'S ECCENTRICITY (PASSED THROUGH
  !     * common block "ECCENT").
  !
  rrsq = ((1. + ecc * cos(tanomal)) ** 2)/((1. - ecc ** 2) ** (3./2.))
  !
  !     * determine declination.
  !
  sinsd = sin(tlambda) * sin(obqr)
  dec = asin(sinsd)
  cossd = cos(dec)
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
