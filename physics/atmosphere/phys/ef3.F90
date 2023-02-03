!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
function ef3(rk,arg)
  !
  !     * function called by gwlooku2
  !     * used to evaluate incomplete elliptic integrals
  !     * based on elle of numerical recipes
  !

  implicit none
  real*8, intent(in) :: rk !< Variable description\f$[units]\f$
  real*8, intent(in) :: arg !< Variable description\f$[units]\f$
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

  real*8 :: ef3
  real*8 :: x
  real*8 :: y
  real*8 :: z
  real*8 :: rksq

  real*8 :: rf3
  real*8 :: rd3
  external rf3,rd3
  !====================================================================
  rksq = rk ** 2

  x = cos(arg) ** 2
  y = 1.e0 - rksq * sin(arg) ** 2
  z = 1.e0

  ef3 = sin(arg) * rf3(x,y,z) &
        - rksq * sin(arg) ** 3 * rd3(x,y,z)/3.e0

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
!!
!! Changes made before git 2018 and git version control can be found \ref ef3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="ef3_change_log">Changelog for ef3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 15/2013</td>		<td>M. Lazare</td>			<td>New version for gcm17+:										<br>
!!									    <ul><li>Uses {rf3,rd3} instead of {rf2,rd2}.								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 11/2006</td>		<td>F. Majaess</td>			<td>Previous version ef2, hard-coding									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 11/2006</td>		<td>F. Majaess</td>			<td>New version in "model" hard-coding real(8).								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 24/1999</td>		<td>J. Scinocca</td>			<td>Original version ef in "comm".									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
