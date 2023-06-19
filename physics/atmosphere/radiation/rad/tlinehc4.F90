!> \file
!>\brief Compute optical thickness due to H2O and CO2 in 540-800 cm\f$^{-1}\f$
!!
!! @author Jiangnan Li
!
subroutine tlinehc4(taug, coef1u, coef1d, coef2u, coef2d, q, co2, &
                    dp, dip, dir, dt, inptr, inpt, lev1, &
                    il1, il2, ilg, lay)
  !----------------------------------------------------------------------c
  !     this subroutine determines the optical depth for h2o and co2 in  c
  !     the region of 540-800 cm-1                                      c
  !                                                                      c
  !     taug: gaseous optical depth                                      c
  !     s:    input h2o mixing ratio for each layer                      c
  !     dp:   air mass path for a model layer (exlained in raddriv).     c
  !     dip:  interpretation factor for pressure between two neighboring c
  !           standard input data pressure levels                        c
  !     dir:  interpretation factor for mass ratio of h2o / co2 between  c
  !           two neighboring standard input ratios                      c
  !     dt:   layer temperature - 250 k                                  c
  !     inpr: number of the ratio level for the standard 5 ratios        c
  !     inpt: number of the level for the standard input data pressures  c
  !----------------------------------------------------------------------c
  implicit none
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: j
  integer :: k
  integer :: l
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lev1  !< Vertical level at which pressure becomes greater than 1 hPa \f$[unitless]\f$
  integer :: lp1
  integer :: m
  integer :: n
  real :: x1
  real :: x11
  real :: x12
  real :: x2
  real :: x21
  real :: x22
  real :: y1
  real :: y11
  real :: y12
  real :: y2
  real :: y21
  real :: y22
  !
  real, intent(inout), dimension(ilg,lay) :: taug !< Gas optical thickness \f$[1]\f$
  real, intent(in), dimension(5,11) :: coef1u !< Polynomial coefficients for H2O by alternate sorting
                                              !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                              !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                              !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(5,5,7) :: coef1d !< Polynomial coefficients for H2O by direct mapping
                                               !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                               !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                               !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(5,11) :: coef2u !< Polynomial coefficients for CO2 by alternate sorting
                                              !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                              !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                              !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(5,5,7) :: coef2d !< Polynomial coefficients for CO2 by direct mapping
                                               !! \f$[cm^2/gram,cm^2/gram K^{-1},cm^2/gram
                                               !! K^{-2},cm^2/gram K^{-3},cm^2/gram K^{-4}]\f$
                                               !! \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$

  real, intent(in), dimension(ilg,lay) :: q !< H2O mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: co2 !< CO2 mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: dp !< Airmass path of a layer \f$[gram/cm^2]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Interpretation between adjancent standard pressure levels \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: dir !< Interpretation factor for H2O/CO2 ratio \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Layer temperature - 250 K \f$[K]\f$
  integer, intent(in), dimension(ilg,lay) :: inptr !< Index of the selected standard input H2O/CO2 ratio \f$[1]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Level number of the standard input pressures \f$[1]\f$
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
  do k = lev1, lay
    if (inpt(1,k) < 950) then
      do i = il1, il2
        m =  inpt(i,k)
        if (m <= 11) then
          n     =  m + 1
          if (m > 0) then
            x1  =  coef1u(1,m) + dt(i,k) * (coef1u(2,m) + dt(i,k) * &
                  (coef1u(3,m) + dt(i,k) * (coef1u(4,m) + &
                  dt(i,k) * coef1u(5,m))))
            y1  =  coef2u(1,m) + dt(i,k) * (coef2u(2,m) + dt(i,k) * &
                  (coef2u(3,m) + dt(i,k) * (coef2u(4,m) + &
                  dt(i,k) * coef2u(5,m))))
          else
            x1  =  0.0
            y1  =  0.0
          end if
          if (m < 11) then
            x2  =  coef1u(1,n) + dt(i,k) * (coef1u(2,n) + dt(i,k) * &
                  (coef1u(3,n) + dt(i,k) * (coef1u(4,n) + &
                  dt(i,k) * coef1u(5,n))))
            y2  =  coef2u(1,n) + dt(i,k) * (coef2u(2,n) + dt(i,k) * &
                  (coef2u(3,n) + dt(i,k) * (coef2u(4,n) + &
                  dt(i,k) * coef2u(5,n))))
          else
            x2  =  coef1d(1,1,1) + dt(i,k) * (coef1d(2,1,1) + dt(i,k) * &
                  (coef1d(3,1,1) + dt(i,k) * (coef1d(4,1,1) + &
                  dt(i,k) * coef1d(5,1,1))))
            y2  =  coef2d(1,1,1) + dt(i,k) * (coef2d(2,1,1) + dt(i,k) * &
                  (coef2d(3,1,1) + dt(i,k) * (coef2d(4,1,1) + &
                  dt(i,k) * coef2d(5,1,1))))
          end if
        else
          j     =  m - 11
          n     =  j + 1
          l     =  inptr(i,k)
          if (l < 1) then
            x1  =  coef1d(1,1,j) + dt(i,k) * (coef1d(2,1,j) + dt(i,k) * &
                  (coef1d(3,1,j) + dt(i,k) * (coef1d(4,1,j) + &
                  dt(i,k) * coef1d(5,1,j))))
            x2  =  coef1d(1,1,n) + dt(i,k) * (coef1d(2,1,n) + dt(i,k) * &
                  (coef1d(3,1,n) + dt(i,k) * (coef1d(4,1,n) + &
                  dt(i,k) * coef1d(5,1,n))))
            !
            y1  =  coef2d(1,1,j) + dt(i,k) * (coef2d(2,1,j) + dt(i,k) * &
                  (coef2d(3,1,j) + dt(i,k) * (coef2d(4,1,j) + &
                  dt(i,k) * coef2d(5,1,j))))
            y2  =  coef2d(1,1,n) + dt(i,k) * (coef2d(2,1,n) + dt(i,k) * &
                  (coef2d(3,1,n) + dt(i,k) * (coef2d(4,1,n) + &
                  dt(i,k) * coef2d(5,1,n))))
            !
          else if (l < 5) then
            lp1 =  l + 1
            x11 =  coef1d(1,l,j) + dt(i,k) * (coef1d(2,l,j) + dt(i,k) * &
                  (coef1d(3,l,j) + dt(i,k) * (coef1d(4,l,j) + &
                  dt(i,k) * coef1d(5,l,j))))
            x21 =  coef1d(1,l,n) + dt(i,k) * (coef1d(2,l,n) + dt(i,k) * &
                  (coef1d(3,l,n) + dt(i,k) * (coef1d(4,l,n) + &
                  dt(i,k) * coef1d(5,l,n))))
            !
            y11 =  coef2d(1,l,j) + dt(i,k) * (coef2d(2,l,j) + dt(i,k) * &
                  (coef2d(3,l,j) + dt(i,k) * (coef2d(4,l,j) + &
                  dt(i,k) * coef2d(5,l,j))))
            y21 =  coef2d(1,l,n) + dt(i,k) * (coef2d(2,l,n) + dt(i,k) * &
                  (coef2d(3,l,n) + dt(i,k) * (coef2d(4,l,n) + &
                  dt(i,k) * coef2d(5,l,n))))
            !
            x12 =  coef1d(1,lp1,j) + dt(i,k) * (coef1d(2,lp1,j) + &
                  dt(i,k) * (coef1d(3,lp1,j) + &
                  dt(i,k) * (coef1d(4,lp1,j) + &
                  dt(i,k) * coef1d(5,lp1,j))))
            x22 =  coef1d(1,lp1,n) + dt(i,k) * (coef1d(2,lp1,n) + &
                  dt(i,k) * (coef1d(3,lp1,n) + &
                  dt(i,k) * (coef1d(4,lp1,n) + &
                  dt(i,k) * coef1d(5,lp1,n))))
            !
            y12 =  coef2d(1,lp1,j) + dt(i,k) * (coef2d(2,lp1,j) + &
                  dt(i,k) * (coef2d(3,lp1,j) + &
                  dt(i,k) * (coef2d(4,lp1,j) + &
                  dt(i,k) * coef2d(5,lp1,j))))
            y22 =  coef2d(1,lp1,n) + dt(i,k) * (coef2d(2,lp1,n) + &
                  dt(i,k) * (coef2d(3,lp1,n) + &
                  dt(i,k) * (coef2d(4,lp1,n) + &
                  dt(i,k) * coef2d(5,lp1,n))))
            !
            x1  =  x11 + (x12 - x11) * dir(i,k)
            x2  =  x21 + (x22 - x21) * dir(i,k)
            y1  =  y11 + (y12 - y11) * dir(i,k)
            y2  =  y21 + (y22 - y21) * dir(i,k)
          else
            x1  =  coef1d(1,5,j) + dt(i,k) * (coef1d(2,5,j) + dt(i,k) * &
                  (coef1d(3,5,j) + dt(i,k) * (coef1d(4,5,j) + &
                  dt(i,k) * coef1d(5,5,j))))
            x2  =  coef1d(1,5,n) + dt(i,k) * (coef1d(2,5,n) + dt(i,k) * &
                  (coef1d(3,5,n) + dt(i,k) * (coef1d(4,5,n) + &
                  dt(i,k) * coef1d(5,5,n))))
            y1  =  coef2d(1,5,j) + dt(i,k) * (coef2d(2,5,j) + dt(i,k) * &
                  (coef2d(3,5,j) + dt(i,k) * (coef2d(4,5,j) + &
                  dt(i,k) * coef2d(5,5,j))))
            y2  =  coef2d(1,5,n) + dt(i,k) * (coef2d(2,5,n) + dt(i,k) * &
                  (coef2d(3,5,n) + dt(i,k) * (coef2d(4,5,n) + &
                  dt(i,k) * coef2d(5,5,n))))
          end if
        end if
        !
        taug(i,k) = ( (x1 + (x2 - x1) * dip(i,k)) * q(i,k) + &
                    (y1 + (y2 - y1) * dip(i,k)) * co2(i,k) ) * &
                    dp(i,k)
      end do ! loop 100

    else
      m =  inpt(1,k) - 1000
      do i = il1, il2
        if (m <= 11) then
          n     =  m + 1
          if (m > 0) then
            x1  =  coef1u(1,m) + dt(i,k) * (coef1u(2,m) + dt(i,k) * &
                  (coef1u(3,m) + dt(i,k) * (coef1u(4,m) + &
                  dt(i,k) * coef1u(5,m))))
            y1  =  coef2u(1,m) + dt(i,k) * (coef2u(2,m) + dt(i,k) * &
                  (coef2u(3,m) + dt(i,k) * (coef2u(4,m) + &
                  dt(i,k) * coef2u(5,m))))
          else
            x1  =  0.0
            y1  =  0.0
          end if
          if (m < 11) then
            x2  =  coef1u(1,n) + dt(i,k) * (coef1u(2,n) + dt(i,k) * &
                  (coef1u(3,n) + dt(i,k) * (coef1u(4,n) + &
                  dt(i,k) * coef1u(5,n))))
            y2  =  coef2u(1,n) + dt(i,k) * (coef2u(2,n) + dt(i,k) * &
                  (coef2u(3,n) + dt(i,k) * (coef2u(4,n) + &
                  dt(i,k) * coef2u(5,n))))
          else
            x2  =  coef1d(1,1,1) + dt(i,k) * (coef1d(2,1,1) + dt(i,k) * &
                  (coef1d(3,1,1) + dt(i,k) * (coef1d(4,1,1) + &
                  dt(i,k) * coef1d(5,1,1))))
            y2  =  coef2d(1,1,1) + dt(i,k) * (coef2d(2,1,1) + dt(i,k) * &
                  (coef2d(3,1,1) + dt(i,k) * (coef2d(4,1,1) + &
                  dt(i,k) * coef2d(5,1,1))))
          end if
        else
          j     =  m - 11
          n     =  j + 1
          l     =  inptr(i,k)
          if (l < 1) then
            x1  =  coef1d(1,1,j) + dt(i,k) * (coef1d(2,1,j) + dt(i,k) * &
                  (coef1d(3,1,j) + dt(i,k) * (coef1d(4,1,j) + &
                  dt(i,k) * coef1d(5,1,j))))
            x2  =  coef1d(1,1,n) + dt(i,k) * (coef1d(2,1,n) + dt(i,k) * &
                  (coef1d(3,1,n) + dt(i,k) * (coef1d(4,1,n) + &
                  dt(i,k) * coef1d(5,1,n))))
            !
            y1  =  coef2d(1,1,j) + dt(i,k) * (coef2d(2,1,j) + dt(i,k) * &
                  (coef2d(3,1,j) + dt(i,k) * (coef2d(4,1,j) + &
                  dt(i,k) * coef2d(5,1,j))))
            y2  =  coef2d(1,1,n) + dt(i,k) * (coef2d(2,1,n) + dt(i,k) * &
                  (coef2d(3,1,n) + dt(i,k) * (coef2d(4,1,n) + &
                  dt(i,k) * coef2d(5,1,n))))
            !
          else if (l < 5) then
            lp1 =  l + 1
            x11 =  coef1d(1,l,j) + dt(i,k) * (coef1d(2,l,j) + dt(i,k) * &
                  (coef1d(3,l,j) + dt(i,k) * (coef1d(4,l,j) + &
                  dt(i,k) * coef1d(5,l,j))))
            x21 =  coef1d(1,l,n) + dt(i,k) * (coef1d(2,l,n) + dt(i,k) * &
                  (coef1d(3,l,n) + dt(i,k) * (coef1d(4,l,n) + &
                  dt(i,k) * coef1d(5,l,n))))
            !
            y11 =  coef2d(1,l,j) + dt(i,k) * (coef2d(2,l,j) + dt(i,k) * &
                  (coef2d(3,l,j) + dt(i,k) * (coef2d(4,l,j) + &
                  dt(i,k) * coef2d(5,l,j))))
            y21 =  coef2d(1,l,n) + dt(i,k) * (coef2d(2,l,n) + dt(i,k) * &
                  (coef2d(3,l,n) + dt(i,k) * (coef2d(4,l,n) + &
                  dt(i,k) * coef2d(5,l,n))))
            !
            x12 =  coef1d(1,lp1,j) + dt(i,k) * (coef1d(2,lp1,j) + &
                  dt(i,k) * (coef1d(3,lp1,j) + &
                  dt(i,k) * (coef1d(4,lp1,j) + &
                  dt(i,k) * coef1d(5,lp1,j))))
            x22 =  coef1d(1,lp1,n) + dt(i,k) * (coef1d(2,lp1,n) + &
                  dt(i,k) * (coef1d(3,lp1,n) + &
                  dt(i,k) * (coef1d(4,lp1,n) + &
                  dt(i,k) * coef1d(5,lp1,n))))
            !
            y12 =  coef2d(1,lp1,j) + dt(i,k) * (coef2d(2,lp1,j) + &
                  dt(i,k) * (coef2d(3,lp1,j) + &
                  dt(i,k) * (coef2d(4,lp1,j) + &
                  dt(i,k) * coef2d(5,lp1,j))))
            y22 =  coef2d(1,lp1,n) + dt(i,k) * (coef2d(2,lp1,n) + &
                  dt(i,k) * (coef2d(3,lp1,n) + &
                  dt(i,k) * (coef2d(4,lp1,n) + &
                  dt(i,k) * coef2d(5,lp1,n))))
            !
            x1  =  x11 + (x12 - x11) * dir(i,k)
            x2  =  x21 + (x22 - x21) * dir(i,k)
            y1  =  y11 + (y12 - y11) * dir(i,k)
            y2  =  y21 + (y22 - y21) * dir(i,k)
          else
            x1  =  coef1d(1,5,j) + dt(i,k) * (coef1d(2,5,j) + dt(i,k) * &
                  (coef1d(3,5,j) + dt(i,k) * (coef1d(4,5,j) + &
                  dt(i,k) * coef1d(5,5,j))))
            x2  =  coef1d(1,5,n) + dt(i,k) * (coef1d(2,5,n) + dt(i,k) * &
                  (coef1d(3,5,n) + dt(i,k) * (coef1d(4,5,n) + &
                  dt(i,k) * coef1d(5,5,n))))
            y1  =  coef2d(1,5,j) + dt(i,k) * (coef2d(2,5,j) + dt(i,k) * &
                  (coef2d(3,5,j) + dt(i,k) * (coef2d(4,5,j) + &
                  dt(i,k) * coef2d(5,5,j))))
            y2  =  coef2d(1,5,n) + dt(i,k) * (coef2d(2,5,n) + dt(i,k) * &
                  (coef2d(3,5,n) + dt(i,k) * (coef2d(4,5,n) + &
                  dt(i,k) * coef2d(5,5,n))))
          end if
        end if
        !
        taug(i,k) = ( (x1 + (x2 - x1) * dip(i,k)) * q(i,k) + &
                    (y1 + (y2 - y1) * dip(i,k)) * co2(i,k) ) * &
                    dp(i,k)
      end do ! loop 200
    end if
  end do ! loop 300

  return
end
!> \file
!> Calculation of optical depth for h2o and co2 (in 540-800 cm, line 
!! contribution only), since this two gases are overlapped very strong,
!! we can not use the alternate sorting method, but use the direct
!! mapping method by sorting the two gases together. The pre-calculations
!! are done for 5 h2o/co2 ratios of .06,  .24,  1., 4., 16, then using
!! the interpolation to obtain results of other ratios. This method is
!! much more expensive than alternate sorting, we only applied it to the 
!! lower atmosphere with INPT > 11, above this level we still use alternate sorting      
!! The absorption coefficients are calculated at the temperature T for the 18 (not for GH)
!! pressure levels.
!!\n
!! First use the polynomial interpolation to get results at the
!! temperature T based on the pre-calculated results at 5 temperatures. 
!! Then, do the linear interoplation for between two pressure levels,
!! X1 and X2 for h2o, Y1 and Y2 for co2, are the absoption coefficients 
!! in unit cm^2/gram.
!!\n
!! The more details are in \cite Li2005a.
!!
!! Changes made before git 2018 and git version control can be found \ref tlinehc4_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tlinehc4_change_log">Changelog for tlinehc4</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 09,2009</td>		<td>J. Li</td>				<td>New version for gcm15h:										<br>
!!									    <ul><li>3d ghg implemented, thus no need for "trace" common block or temporary work arrays to hold 
!!										    mixing ratios of ghg depending on a passed, specified option.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 18,2008</td>		<td>M. Lazare</td>			<td>Previous version tlinehc3 for gcm15g:								<br>
!!									    <ul><li>Cosmetic change to add threadprivate for common block "trace", in support of "radforce" model option.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 05,2006</td>		<td>M. Lazare</td>			<td>Previoius version tlinehc2 for gcm15e:								<br>
!!									    <ul><li>Implement rpn fix for inpt.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 25,2003</td>		<td>J. Li</td>				<td>Previous version tlinehc for gcm15d.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
