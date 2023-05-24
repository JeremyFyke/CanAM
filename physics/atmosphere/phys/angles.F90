!> \brief Calculates for a given day and for given orbital parameters the true anomaly
!!       and the true longitude.
!!
!> @author B.DENIS. (NOV 02/93)
!
 subroutine angles(tanomal, tlambda, daypyr, eqnx, ecc, omega, day)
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
   use phys_consts, only : pi

   implicit none

   real, intent(in)  :: daypyr   !<
   real, intent(in)  :: eqnx     !<
   real, intent(in)  :: ecc      !<
   real, intent(in)  :: day      !<
   real, intent(in)  :: omega    !<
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
   itanom = 2.0 * pi - omega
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
