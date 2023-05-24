!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module sdet_mod
  !
  !     this routine calculates for a given day the solar declination
  !     and a ratio factor that modulates the solar constant. it also
  !     calculates the month of which the day belong.
  !     -----------------------------------------------------------------
  !
  !                       D  i  c  t  i  o  n  a  r  y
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
  !       sinsd --> sine of solar declination.
  !       tanomal-> true anomaly (real :: angle between perihelion and
  !                 the current position of the earth on its orbit.
  !       tlambda-> true longitude( real :: angle between vernal equinox
  !                 and the current position of the earth on its orbit.
  !     -----------------------------------------------------------------
  use phys_consts, only : pi

  implicit none
  !
  !     * MODULE SAVED INFORMATION OF EARTH'S ECCENTRIC ORBIT
  !
  real :: dec
  real :: rrsq
  real :: cossd
  real :: sinsd
  !
  real, parameter :: deg2rad = pi/180.
  !
  !     * astronomical parameters (1950 ad values) (angles are in degrees).
  !
  real, parameter :: daypyr = 365.
  real, parameter :: eqnx = 80.5
  real, parameter :: ecc = .016715
  real, parameter :: omega = 282.7
  real, parameter :: obq = 23.441

  real, parameter :: omegar = omega * deg2rad
  real, parameter :: obqr = obq * deg2rad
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
 contains

  subroutine sdet4 (mnth, day)
   implicit none
   real, intent(inout) :: day
   integer, intent(inout) :: mnth

   integer, dimension(12) :: month = [31,28,31,30,31,30,31,31,30,31,30,31]
   integer :: jdy
   integer :: jdyacc
   integer :: jyr
   integer :: l
   integer :: lval
   integer :: maxday
   real :: tanomal
   real :: tlambda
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
      if (jdy <= jdyacc) exit
   end do ! loop 251
   mnth = lval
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
  end subroutine sdet4
end module sdet_mod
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
!!
!! Changes made before git 2018 and git version control can be found \ref sdet_mod_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="sdet_mod_change_log">Changelog for sdet_mod</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>			<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 21/21</td>		<td>D</td>			<td>Akingunola. convert to sdet_mod module									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 13/06</td>		<td>M. Lazare</td>		<td>New version for gcm15f:											<br>
!!									    cossd,sinsd,rrsq now real(8) :: and all (not just ecc) in common block, ie cossd and sinsd not passed back out.</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 30/97</td>		<td>M. Lazare</td>		<td>Previous version sdet3. eccentricity, obliquity and procession period values modified slightly to match amip2 standards.</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 28/93</td>		<td>B. Denis</td>		<td>Previous version sdet2 for gcm11.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 10/81</td>		<td>J. D. Henderson</td>	<td>Original version sdet.											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
