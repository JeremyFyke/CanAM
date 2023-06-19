!> \file
!>\brief Calculate optical depth for three gases (line contribution only).
!!
!! @author Jiangnan Li
!
subroutine tline3z(taug, coef1, coef2, coef3, s1, s2, s3, &
                   dp, dip, dt, inpt, lev1, gh, lc, &
                   il1, il2, ilg, lay)
  !----------------------------------------------------------------------c
  !     the same as tlinel, but with three mixed gases. one with varying c
  !     mixing ratio the other two with constant mixing ratio            c
  !                                                                      c
  !     taug: gaseous optical depth                                      c
  !     s1:   input h2o mixing ratio for each layer                      c
  !     dp:   air mass path for a model layer (exlained in raddriv).     c
  !     dip:  interpretation factor for pressure between two neighboring c
  !           standard input data pressure levels                        c
  !     dt:   layer temperature - 250 k                                  c
  !     inpt: number of the level for the standard input data pressures  c
  !----------------------------------------------------------------------c
  implicit none
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: k
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer :: lay1
  integer :: lay2
  integer, intent(in) :: lc
  integer, intent(in) :: lev1  !< Vertical level at which pressure becomes greater than 1 hPa \f$[unitless]\f$
  integer :: m
  integer :: n
  real :: x1
  real :: x2
  real :: y1
  real :: y2
  real :: z1
  real :: z2
  !
  real, intent(inout), dimension(ilg,lay) :: taug !< Gas optical thickness \f$[0]\f$
  real, intent(in), dimension(5,lc) :: coef1 !< Polynomial coefficients for gas 1
                                             !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                             !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                             !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$
  real, intent(in), dimension(5,lc) :: coef2 !< Polynomial coefficients for gas 2
                                             !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                             !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                             !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(5,lc) :: coef3 !< Polynomial coefficients for gas 3
                                             !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                             !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                             !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(ilg,lay) :: s1 !< Gas 1 mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: s2 !< Gas 2 mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: s3 !< Gas 3 mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: dp !< Airmass path of a layer \f$[gram/cm^2]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Interpretation between adjancent standard input pressure levels \f$[0]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Layer temperature - 250 K \f$[K]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Level number of the slected standard input pressures\f$[0]\f$
  logical, intent(in) :: gh !< Switch to use large gaseous optical depth group, if true \f$[1]\f$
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
  !=======================================================================
  !
  if (gh) then
    lay1 =  1
  else
    lay1 =  lev1
  end if
  lay2   =  lay
  !
  do k = lay1, lay2
    if (inpt(1,k) < 950) then
      do i = il1, il2
        m  =  inpt(i,k)
        n  =  m + 1
        x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + dt(i,k) * &
                    (coef1(3,n) + dt(i,k) * (coef1(4,n) + &
                    dt(i,k) * coef1(5,n))))
        !
        y2        =  coef2(1,n) + dt(i,k) * (coef2(2,n) + dt(i,k) * &
                    (coef2(3,n) + dt(i,k) * (coef2(4,n) + &
                    dt(i,k) * coef2(5,n))))
        !
        z2        =  coef3(1,n) + dt(i,k) * (coef3(2,n) + dt(i,k) * &
                    (coef3(3,n) + dt(i,k) * (coef3(4,n) + &
                    dt(i,k) * coef3(5,n))))
        if (m > 0) then
          x1      =  coef1(1,m) + dt(i,k) * (coef1(2,m) + dt(i,k) * &
                    (coef1(3,m) + dt(i,k) * (coef1(4,m) + &
                    dt(i,k) * coef1(5,m))))
          !
          y1      =  coef2(1,m) + dt(i,k) * (coef2(2,m) + dt(i,k) * &
                    (coef2(3,m) + dt(i,k) * (coef2(4,m) + &
                    dt(i,k) * coef2(5,m))))
          !
          z1      =  coef3(1,m) + dt(i,k) * (coef3(2,m) + dt(i,k) * &
                    (coef3(3,m) + dt(i,k) * (coef3(4,m) + &
                    dt(i,k) * coef3(5,m))))
        else
          x1      =  0.0
          y1      =  0.0
          z1      =  0.0
        end if
        !
        taug(i,k) = ( (x1 + (x2 - x1) * dip(i,k)) * s1(i,k) + &
                    (y1 + (y2 - y1) * dip(i,k)) * s2(i,k) + &
                    (z1 + (z2 - z1) * dip(i,k)) * s3(i,k) ) * &
                    dp(i,k)
      end do ! loop 100
    else
      m  =  inpt(1,k) - 1000
      n  =  m + 1
      do i = il1, il2
        x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + dt(i,k) * &
                    (coef1(3,n) + dt(i,k) * (coef1(4,n) + &
                    dt(i,k) * coef1(5,n))))
        !
        y2        =  coef2(1,n) + dt(i,k) * (coef2(2,n) + dt(i,k) * &
                    (coef2(3,n) + dt(i,k) * (coef2(4,n) + &
                    dt(i,k) * coef2(5,n))))
        !
        z2        =  coef3(1,n) + dt(i,k) * (coef3(2,n) + dt(i,k) * &
                    (coef3(3,n) + dt(i,k) * (coef3(4,n) + &
                    dt(i,k) * coef3(5,n))))
        if (m > 0) then
          x1      =  coef1(1,m) + dt(i,k) * (coef1(2,m) + dt(i,k) * &
                    (coef1(3,m) + dt(i,k) * (coef1(4,m) + &
                    dt(i,k) * coef1(5,m))))
          !
          y1      =  coef2(1,m) + dt(i,k) * (coef2(2,m) + dt(i,k) * &
                    (coef2(3,m) + dt(i,k) * (coef2(4,m) + &
                    dt(i,k) * coef2(5,m))))
          !
          z1      =  coef3(1,m) + dt(i,k) * (coef3(2,m) + dt(i,k) * &
                    (coef3(3,m) + dt(i,k) * (coef3(4,m) + &
                    dt(i,k) * coef3(5,m))))
        else
          x1      =  0.0
          y1      =  0.0
          z1      =  0.0
        end if
        !
        taug(i,k) = ( (x1 + (x2 - x1) * dip(i,k)) * s1(i,k) + &
                    (y1 + (y2 - y1) * dip(i,k)) * s2(i,k) + &
                    (z1 + (z2 - z1) * dip(i,k)) * s3(i,k)  ) * &
                    dp(i,k)
      end do ! loop 150
    end if
  end do ! loop 200
  !
  return
end
!> \file
!> Calculation of optical depth for three gases (line contribution only), the
!! gaseous absorption coefficients in units of cm2 / gram. The absorption 
!! coefficients are calculated at the temperature T for the 18 (28 for GH)
!! pressure levels. 
!! First use the polynomial interpolation to get results at the
!! temperature T based on the pre-calculated results at 5 temperatures. 
!! Then, do the linear interoplation for between two pressure levels,
!! as X1 and X2.
!!
!! Changes made before git 2018 and git version control can be found \ref tline3z_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tline3z_change_log">Changelog for tline3z</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 09,2009</td>		<td>J. Li</td>				<td>New version for gcm15h:										<br>
!!									    <ul><li>3d ghg implemented, thus no need for "trace" common block or temporary work arrays to hold 		<br>
!!										    mixing ratios of ghg depending on a passed, specified option.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 18,2008</td>		<td>M. Lazare</td>			<td>Previous version tline3y for gcm15g:								<br>
!!									    <ul><li>Cosmetic change of n->lc passed in and used in dimension of coef array(s), so that it is not 	<br>
!!										    redefined and passed back out to calling routine, changing value in data statement!			</li>
!!										<li>Add threadprivate for common block "trace", in support of "radforce" model option.			<br>
!!										    This requires a new version so that gcm15f remains undisturbed.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 05,2006</td>		<td>M. Lazare</td>			<td>Previous version tline3x for gcm15e:								<br>
!!									    <ul><li>Implement rpn fix for inpt.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 24,2003</td>		<td>J. Li</td>				<td>Previous version tline3 for gcm15d.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
