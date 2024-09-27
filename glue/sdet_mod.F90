!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module sdet_mod
  !
  !     this routine calculates for a given day the solar declination
  !     and a ratio factor that modulates the solar constant. 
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

  implicit none ; private
  !
  !     * MODULE SAVED INFORMATION OF EARTH'S ECCENTRIC ORBIT
  !
  public :: sdet4
  public :: dec, cossd, sinsd, rrsq
  
  real :: dec
  real :: rrsq
  real :: cossd
  real :: sinsd
  !
  real, parameter :: deg2rad = pi / 180.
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

  subroutine sdet4 (day)
   implicit none
   real, intent(in) :: day

   real :: tanomal
   real :: tlambda
  !
  !     * all angles are in radians beyond here.
  !
  !     * get the true anomaly(tanomal) and the true longitude (tlambda).
  !
   call angles(tanomal, tlambda, day)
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
!> \brief Calculates for a given day and for given orbital parameters the true anomaly
!!       and the true longitude.
!!
!> @author B.DENIS. (NOV 02/93)
!
 subroutine angles(tanomal, tlambda, day)
!

!     ----------------------------------------------------------------
!     D  I  C  T  I  O  N  A  R  Y
!
!       DAY ----> VALUE OF (REAL).
!       DAYPYR -> DAYS IN YEAR.
!       ECC ----> ECCENTRICITY OF EARTH'S ORBIT.
!       EQNX ---> VERNAL EQUINOX, 21 MARCH AT NOON (=80.5).
!       OMEGA --> PRECESSION FACTOR (ANGLE MESURED FROM VERNAL EQUINOX
!                 TO PERIHELION).
!       MANOMAL-> MEAN ANOMALY (ANGLE MESURED FROM PERIHELION TO A
!                 IMAGINATED POSITION OF THE EARTH IF THE ANGULAR SPEED
!                 WAS CONSTANT).
!       TANOMAL-> TRUE ANOMALY (ANGLE MESURED FROM PERIHELION TO THE
!                 THE CURRENT POSITION OF THE EARTH).
!       ITANOM -> TRUE ANOMALY OF THE VERNAL EQUINOX POSITION.
!                 (ANGLE MESURED FROM PERIHELION TO THE VERNAL
!                 EQUINOX POSITION).
!       MLAMBDA-> MEAN LONGITUDE. (AS MANOMAL BUT MESURED FROM THE
!                 VERNAL EQUINOX)
!       TLAMBDA-> TRUE LONGITUDE (ANGLE MESURED WISE FROM THE VERNAL
!                 EQUINOX TO THE CURRENT POSITION OF THE EARTH).
!       IMLAMB -> MEAN ANOMALY OF THE VERNAL EQUINOX MESURED
!                 FROM THE VERNAL EQUINOX POSITION. THIS ANGLE IS A
!                 CONSTANT FOR ANY DAY OF THE YEAR BECAUSE IT DEPENDS
!                 ONLY ON THE PRECESSION.
!     ----------------------------------------------------------------
   implicit none

   real, intent(in)  :: day      !<
   real, intent(out) :: tanomal  !<
   real, intent(out) :: tlambda  !<

   real :: beta
   real :: cfi
   real :: imlamb
   real :: mlambda
   real :: manomal
   real :: itanom

!
!  * determine the true anomaly for the vernal equinox.
!
   itanom = 2.0 * pi - omegar
!
   if (ecc == 0.0) then
!
!    * do trivial calculation for the null eccentricity case.
!
     tlambda = (day - eqnx) * (2.0 * pi / daypyr)
     tanomal = tlambda + itanom
!
   else
!
!    * for cases of non null eccentricity.
!    * 1-determine the mean longitude.
!
     cfi = sqrt(1.0 - ecc**2)
     beta = (1.0 - cfi) / ecc
     imlamb = 2.0 * (beta * (1.0 + cfi) * sin(itanom) -      &
              (beta**2) * (0.50 + cfi) * sin(2.0 * itanom) + &
              (beta**3) * (1.0 / 3.0 + cfi) * sin(3.0 * itanom))
     mlambda = (day - eqnx) * (2.0 * pi / daypyr) - imlamb
!
!    * 2-determine the mean anomaly.
!
     manomal = itanom + mlambda
!
!    * 3-determine the true longitude. passed back to sdet3
!    *   for the declination's calculation.
!
     tlambda = mlambda + (2.0 * ecc - (ecc**3) / 4.0 + &
                         (ecc**5) * 5.0 / 96.0 + (ecc**7) * 107.0 / 4608.0) * sin(manomal) + &
                         ((ecc**2) * 5.0 / 4.0 + (ecc**4) * 11.0 / 24.0   + &
                         (ecc**6) * 17.0 / 192.0) * sin(2.e0*manomal)     + &
                         ((ecc**3) * 13.0 / 12.0 + (ecc**5) * 43.0 / 64.0 + &
                         (ecc**6) * 95.0 / 512.0) * sin(3.0 * manomal)
!
!    * 4- determine the true anomaly. passed back to sdet3
!    *    for the rrqs ratio's calculation.
!
     tanomal = itanom + tlambda
!
   end if

   return
 end subroutine angles
!> \file
!>     -The True Anomaly Is Defined As The Angle Mesured Conterclock
!!      Wise From The Perihelion To The Current Earth'S Position Along
!!      Its Orbit.
!!     -The True Longitude Is Defined As The Angle Mesured Conterclock
!!      Wise From The Vernal Equinox To The Current Earth'S Position
!!      Along Its Orbit.
!> \n
!>     Notes: -Aproximations Used Here Which Solve The Kepler'S Equation
!!             Are From Berger 1993. They Only Are Good For Eccentricity
!!             Smaller Than 0.1 .
!!            -Orbital'S Parameters Are Setted By Subroutine Sdet2.
!!            -All Angles Are In Radians And Mesured Conterclock Wise.
!!             Most Of All Can Become Greater Than 2 Pi Radians As
!!             "Day" Increases (They Are Not Setted To Zero After Each
!!             Complete Revolution.
!!
!! Changes made before git 2018 and git version control can be found \ref angles_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="angles_change_log">Changelog for angles</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Ov. 02/1993</td>		<td>B. Denis</td>			<td>Initial commit											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
end module sdet_mod
