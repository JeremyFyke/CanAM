!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gwlooku3
  !
  !     * this subroutine fills two look-up tables dp and tp
  !     * used by gwdfl14. dp and tp are derived by numerically
  !     * integrating incomplete elliptic integrals.  the numerical
  !     * integration is performed using the functions ef2,kf2,rf2
  !     * and rd2 obtained from numerical recipes.
  !     * other quantities output through the common group gwdtabl are
  !     * pi - one half the circumference of the unit circle
  !     * npsi,ngam - the dimensions of dp and tp
  !     * dpsi,dgam - grid increments in each direction
  !     * psist,gamst - starting value of each dimension
  !
  implicit none
  real*8 :: apsi
  real*8 :: b1
  real*8 :: b2
  real*8 :: ba1
  real*8 :: c1
  real*8 :: c2
  real*8 :: gam
  integer :: i
  integer :: j
  integer :: ngam
  integer :: npsi
  real*8 :: psi
  real*8 :: pi
  real*8 :: dpsi
  real*8 :: dgam
  real*8 :: psist
  real*8 :: gamst
  real*8, dimension(100,100) :: dp
  real*8, dimension(100,100) :: tp
  real*8 :: d3p
  real*8 :: d3m
  real*8 :: t3p
  real*8 :: t3m
  real*8 :: bp
  real*8 :: bm
  real*8 :: cp
  real*8 :: cm
  real*8 :: bb
  real*8 :: cc
  real*8 :: bpi
  real*8 :: cpi
  real*8 :: csp
  real*8 :: snp
  real*8 :: fct1
  real*8 :: fct2
  real*8 :: gams
  real*8 :: ef3
  real*8 :: kf3
  real*8 :: rf3
  real*8 :: rd3
  common /gwdtabl/pi,npsi,ngam,dpsi,dgam,psist,gamst, &
                 dp,tp

  external ef3,kf3,rf3,rd3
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
  !------------------------------------------------------------------
  pi = 2 * asin(1.)
  npsi = 100
  ngam = 100
  gamst = 0.
  dgam = 0.999/float(ngam - 1)
  psist = - pi/2
  dpsi = pi/float(npsi - 1)

  do i = 1,ngam
    gam = real(i - 1) * dgam + gamst
    gams = gam ** 2
    do j = 1,npsi
      psi = real(j - 1) * dpsi + psist
      csp = cos(psi)
      snp = sin(psi)
      fct1 = sqrt(csp ** 2 + gams * snp ** 2)
      fct2 = sqrt(snp ** 2 + gams * csp ** 2)
      apsi = abs(psi)
      ba1 = sqrt(1. - gam ** 2)
      b1 = (ef3(ba1,apsi) - kf3(ba1,apsi) * gam ** 2)/(ba1 ** 2)
      b2 = (ef3(ba1,pi/2. - apsi) - kf3(ba1,pi/2. - apsi) * gam ** 2) &
           /(ba1 ** 2)
      bb = b1 + b2
      bpi = (ef3(ba1,pi/2.) - kf3(ba1,pi/2.) * gam ** 2)/(ba1 ** 2)
      c1 = (kf3(ba1,apsi) - ef3(ba1,apsi))/(ba1 ** 2)
      c2 = (kf3(ba1,pi/2. - apsi) - ef3(ba1,pi/2. - apsi))/(ba1 ** 2)
      cc = c1 + c2
      cpi = (kf3(ba1,pi/2.) - ef3(ba1,pi/2.))/(ba1 ** 2)
      if (psi >= 0.) then
        bp = bb
        cp = cc
        bm = 2. * bpi - bb
        cm = 2. * cpi - cc
      else
        bp = 2. * bpi - bb
        cp = 2. * cpi - cc
        bm = bb
        cm = cc
      end if
      dp(i,j) = csp ** 2 * bp + gams * snp ** 2 * cp &
                - 2. * gam * csp * snp * (fct2 - fct1)/(gams - 1.)
      tp(i,j) = csp * snp * bp - gams * csp * snp * cp &
                + gam * (csp ** 2 - snp ** 2) * (fct2 - fct1)/(gams - 1.)
    end do
  end do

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
!! Changes made before git 2018 and git version control can be found \ref gwlooku3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="gwlooku3_change_log">Changelog for gwlooku3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 15/2013</td>		<td>M. Lazare</td>			<td>New version for gcm17+:										<br>
!!									    <ul><li>Numerical recipe functions which this routine uses have been upgraded for accuracy, so new names 	</br>
!!										    called {ef3,kf3,rf3,rd3}.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 11/2006</td>		<td>F. Majaess</td>			<td>Previous version for gcm15f:									<br>
!!									    <ul><li>Hard-coded to real*8 ::and calls new function names now is "model" instead of "comm", treated similarily.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 24/1999</td>		<td>J. Scinocca</td>			<td>Original version gwlooku.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
