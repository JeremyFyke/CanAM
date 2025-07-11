!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module gwdtabl

  implicit none
  integer, parameter :: ngam = 100
  integer, parameter :: npsi = 100
  real :: dpsi
  real :: dgam
  real :: psist
  real :: gamst
  real, dimension(ngam, npsi) :: dp
  real, dimension(ngam, npsi) :: tp

  private :: ef3
  private :: kf3
  private :: rf3
  private :: rd3

 contains

 subroutine gwlooku3
  !
  !     * this subroutine fills two look-up tables dp and tp
  !     * used by gwdfl14. dp and tp are derived by numerically
  !     * integrating incomplete elliptic integrals.  the numerical
  !     * integration is performed using the functions ef2,kf2,rf2
  !     * and rd2 obtained from numerical recipes.
  !     * other quantities output through the module gwdtabl are
  !     * npsi,ngam - the dimensions of dp and tp
  !     * dpsi,dgam - grid increments in each direction
  !     * psist,gamst - starting value of each dimension
  !
  use phys_consts, only: pi
  implicit none
  real(kind=8) :: apsi
  real(kind=8) :: b1
  real(kind=8) :: b2
  real(kind=8) :: ba1
  real(kind=8) :: c1
  real(kind=8) :: c2
  real(kind=8) :: gam
  integer :: i
  integer :: j
  real(kind=8) :: pih
  real(kind=8) :: psi
  real(kind=8) :: d3p
  real(kind=8) :: d3m
  real(kind=8) :: t3p
  real(kind=8) :: t3m
  real(kind=8) :: bp
  real(kind=8) :: bm
  real(kind=8) :: cp
  real(kind=8) :: cm
  real(kind=8) :: bb
  real(kind=8) :: cc
  real(kind=8) :: bpi
  real(kind=8) :: cpi
  real(kind=8) :: csp
  real(kind=8) :: snp
  real(kind=8) :: fct1
  real(kind=8) :: fct2
  real(kind=8) :: gams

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
  gamst = 0.
  dgam = 0.999/float(ngam - 1)
  psist = - pi * 0.5
  dpsi = pi/float(npsi - 1)
  pih = dble(pi * 0.5)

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
      ba1 = sqrt(1.0d0 - gam ** 2)
      b1 = (ef3(ba1,apsi) - kf3(ba1,apsi) * gam ** 2)/(ba1 ** 2)
      b2 = (ef3(ba1,pih - apsi) - kf3(ba1,pih - apsi) * gam ** 2) &
           /(ba1 ** 2)
      bb = b1 + b2
      bpi = (ef3(ba1,pih) - kf3(ba1,pih) * gam ** 2)/(ba1 ** 2)
      c1 = (kf3(ba1,apsi) - ef3(ba1,apsi))/(ba1 ** 2)
      c2 = (kf3(ba1,pih - apsi) - ef3(ba1,pih - apsi))/(ba1 ** 2)
      cc = c1 + c2
      cpi = (kf3(ba1,pih) - ef3(ba1,pih))/(ba1 ** 2)
      if (psi >= 0.0d0) then
        bp = bb
        cp = cc
        bm = 2.d0 * bpi - bb
        cm = 2.d0 * cpi - cc
      else
        bp = 2.d0 * bpi - bb
        cp = 2.d0 * cpi - cc
        bm = bb
        cm = cc
      end if
      dp(i,j) = csp ** 2 * bp + gams * snp ** 2 * cp &
                - 2.0d0 * gam * csp * snp * (fct2 - fct1)/(gams - 1.0d0)
      tp(i,j) = csp * snp * bp - gams * csp * snp * cp &
                + gam * (csp ** 2 - snp ** 2) * (fct2 - fct1)/(gams - 1.0d0)
    end do
  end do

  return
 end subroutine gwlooku3

 real(kind=8) function ef3(rk,arg)
  !
  !     * function used to evaluate incomplete elliptic integrals
  !     * based on elle of numerical recipes
  !

  implicit none
  real(kind=8), intent(in) :: rk !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: arg !< Variable description\f$[units]\f$

  real(kind=8) :: x
  real(kind=8) :: y
  real(kind=8) :: z
  real(kind=8) :: rksq

  !====================================================================
  rksq = rk ** 2

  x = cos(arg) ** 2
  y = 1.d0 - rksq * sin(arg) ** 2
  z = 1.d0

  ef3 = sin(arg) * rf3(x,y,z) - rksq * sin(arg) ** 3 * rd3(x,y,z) / 3.d0

  return
 end function ef3

 real(kind=8) function kf3(rk,arg)
  !
  !     * function used to evaluate incomplete elliptic integrals
  !     * based on ellf of numerical recipes
  !
  implicit none
  real(kind=8), intent(in) :: rk !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: arg !< Variable description\f$[units]\f$
  !
  real(kind=8) :: x
  real(kind=8) :: y
  real(kind=8) :: z
  real(kind=8) :: rksq

  !==============================================================
  rksq = rk ** 2

  x = cos(arg) ** 2
  y = 1.d0 - rksq * sin(arg) ** 2
  z = 1.d0

  kf3 = sin(arg) * rf3(x,y,z)

  return
 end function kf3

 real(kind=8) function rd3(x,y,z)
  !
  !     * numerical recipes routine used to evaluate incomplete
  !     * elliptic integrals. called by gwlooku2 through functions
  !     * ef kf
  !     * "PAUSE" statement is replaced with with a call to the
  !     * "XIT" subroutine.
  !     (c) copr. 1986-92 numerical recipes software #=! e=#,)]ubcj
  !
  implicit none
  real(kind=8), intent(in) :: x !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: y !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: z !< Variable description\f$[units]\f$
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

  real(kind=8), parameter :: errtol = 0.05d0, dtiny = 1.d-50, big = 4.5d42, &
                       c1 = 3.d0/14.d0, c2 = 1.d0/6.d0, c3 = 9.d0/22.d0, &
                       c4 = 3.d0/26.d0, c5 = 0.25d0 * c3, c6 = 1.5d0 * c4

  real(kind=8) :: alamb
  real(kind=8) :: ave
  real(kind=8) :: delx
  real(kind=8) :: dely
  real(kind=8) :: delz
  real(kind=8) :: ea
  real(kind=8) :: eb
  real(kind=8) :: ec
  real(kind=8) :: ed
  real(kind=8) :: ee
  real(kind=8) :: fac
  real(kind=8) :: sqrtx
  real(kind=8) :: sqrty
  real(kind=8) :: sqrtz
  real(kind=8) :: ssum
  real(kind=8) :: xt
  real(kind=8) :: yt
  real(kind=8) :: zt
  !======================================================================
  if (min(x,y) < 0.d0 .or. min(x + y,z) < dtiny .or. max(x,y,z) > big) then
    write(6,'(A)') ' INVALID ARGUMENTS IN RD'
    call xit ('RD3', - 1)
  end if

  xt = x
  yt = y
  zt = z
  ssum = 0.d0
  fac = 1.d0

  delx = big
  dely = big
  delz = big
  do while (max(abs(delx),abs(dely),abs(delz)) > errtol)
     sqrtx = sqrt(xt)
     sqrty = sqrt(yt)
     sqrtz = sqrt(zt)
     alamb = sqrtx * (sqrty + sqrtz) + sqrty * sqrtz
     ssum = ssum + fac/(sqrtz * (zt + alamb))
     fac = 0.25d0 * fac
     xt = 0.25d0 * (xt + alamb)
     yt = 0.25d0 * (yt + alamb)
     zt = 0.25d0 * (zt + alamb)
     ave = 0.2d0 * (xt + yt + 3.d0 * zt)
     delx = (ave - xt)/ave
     dely = (ave - yt)/ave
     delz = (ave - zt)/ave
  end do

  ea = delx * dely
  eb = delz * delz
  ec = ea - eb
  ed = ea - 6.d0 * eb
  ee = ed + ec + ec
  rd3 = 3.d0 * ssum + fac * (1.d0 + ed * ( - c1 + c5 * ed - c6 * delz * ee) &
        + delz * (c2 * ee + delz * ( - c3 * ec + delz * c4 * ea))) &
        / (ave * sqrt(ave))

  return
 end function rd3

 real(kind=8) function rf3(x,y,z)
  !
  !     * numerical recipes routine used to evaluate incomplete
  !     * elliptic integrals. called by gwlooku2 through functions
  !     * ef2,kf2
  !     * "PAUSE" statement is replaced with with a call to the
  !     * "XIT" subroutine.
  !     (c) copr. 1986-92 numerical recipes software #=! e=#,)]ubcj
  !
  implicit none
  real(kind=8), intent(in) :: x !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: y !< Variable description\f$[units]\f$
  real(kind=8), intent(in) :: z !< Variable description\f$[units]\f$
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

  real(kind=8), parameter :: errtol = 0.08d0, dtiny = 1.5d-42, big = 3.d42, third = 1.d0/3.d0, &
                       c1 = 1.d0/24.d0, c2 = 0.1d0, c3 = 3.d0/44.d0, c4 = 1.d0/14.d0

  real(kind=8) :: alamb
  real(kind=8) :: ave
  real(kind=8) :: delx
  real(kind=8) :: dely
  real(kind=8) :: delz
  real(kind=8) :: e2
  real(kind=8) :: e3
  real(kind=8) :: sqrtx
  real(kind=8) :: sqrty
  real(kind=8) :: sqrtz
  real(kind=8) :: xt
  real(kind=8) :: yt
  real(kind=8) :: zt
  !======================================================================
  if (min(x,y,z) < 0.d0 .or. min(x + y,x + z,y + z) < dtiny .or. max(x,y,z) > big) then
    write(6,'(A)') ' INVALID ARGUMENTS IN RF3'
    call xit ('RF3', - 1)
  end if

  xt = x
  yt = y
  zt = z

  delx = big
  dely = big
  delz = big
  do while (max(abs(delx),abs(dely),abs(delz)) > errtol)
     sqrtx = sqrt(xt)
     sqrty = sqrt(yt)
     sqrtz = sqrt(zt)
     alamb = sqrtx * (sqrty + sqrtz) + sqrty * sqrtz
     xt = 0.25d0 * (xt + alamb)
     yt = 0.25d0 * (yt + alamb)
     zt = 0.25d0 * (zt + alamb)
     ave = third * (xt + yt + zt)
     delx = (ave - xt)/ave
     dely = (ave - yt)/ave
     delz = (ave - zt)/ave
  end do

  e2 = delx * dely - delz ** 2
  e3 = delx * dely * delz
  rf3 = (1.d0 + (c1 * e2 - c2 - c3 * e3) * e2 + c4 * e3)/sqrt(ave)

  return
 end function rf3

end module gwdtabl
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
!!									    <ul><li>Hard-coded to real(kind=8) ::and calls new function names now is "model" instead of "comm", treated similarily.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 24/1999</td>		<td>J. Scinocca</td>			<td>Original version gwlooku.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
