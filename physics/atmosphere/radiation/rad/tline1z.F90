!> \file
!>\brief Calculate optical depth for one gas (line contribution only).
!!
!! @author Jiangnan Li
!
subroutine tline1z(taug, coef1, s, dp, dip, dt, inpt, lev1, gh, &
                   lc, iplus, il1, il2, ilg, lay)
  !----------------------------------------------------------------------c
  !     calculation of optical depth for one gas (line contribution only)c
  !     the gaseous absorption coefficients in units of cm2 / gram.     c
  !     s in mass mixing ratio. absorption coefficient are calculated    c
  !     at the temperature t for the 18 or 26 (28) pressure levels.      c
  !     isl = 1 for solar, isl = 2 for infrared.                         c
  !                                                                      c
  !     taug: gaseous optical depth                                      c
  !     s:    input gas mixing ratio for each layer                      c
  !     dp:   air mass path for a model layer (exlained in raddriv).     c
  !     dip:  interpretation factor for pressure between two neighboring c
  !           standard input data pressure levels                        c
  !     dt:   layer temperature - 250 k                                  c
  !     inpt: number of the level for the standard input data pressures  c
  !----------------------------------------------------------------------c
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iplus
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lc
  integer, intent(in) :: lev1  !< Vertical level at which pressure becomes greater than 1 hPa \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg,lay) :: taug !< Gaseous optical depth \f$[1]\f$
  real, intent(in), dimension(5,lc) :: coef1 !< Polynomial coefficients for temperature \f$[0,K^{-1},K^{-2},K^{-3},K^{-4}]\f$
  real, intent(in), dimension(ilg,lay) :: s !< Gaseous mixing ratio  \f$[g/g]\f$
  real, intent(in), dimension(ilg,lay) :: dp !< Airmass path of a layer \f$[g/cm^2]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Interpretation factor for pressure \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Layer temperature minus 250 K \f$[K]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Index of the selected standard input pressure \f$[1]\f$
  !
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
  integer :: i
  integer :: k
  integer :: lay1
  integer :: lay2
  integer :: m
  integer :: n
  real :: x1
  real :: x2
  !
  !=======================================================================
  if (gh) then
    lay1 =  1
  else
    lay1 =  lev1
  end if
  lay2   =  lay
  !
  !     * initialize taug if iplus=2.
  !
  if (iplus == 2) then
    do k = lay1, lay2
      do i = il1, il2
        taug(i,k)     =  0.
      end do
    end do ! loop 50
  end if
  !
  do k = lay1, lay2
    if (inpt(1,k) < 950) then
      do i = il1, il2
        m  =  inpt(i,k)
        n  =  m + 1
        x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + &
                    dt(i,k) * (coef1(3,n) + dt(i,k) * &
                    (coef1(4,n) + dt(i,k) * coef1(5,n))))
        if (m > 0) then
          x1      =  coef1(1,m) + dt(i,k) * (coef1(2,m) + &
                    dt(i,k) * (coef1(3,m) + dt(i,k) * &
                    (coef1(4,m) + dt(i,k) * coef1(5,m))))
        else
          x1      =  0.0
        end if
        !
        taug(i,k) =  taug(i,k) + (x1 + (x2 - x1) * dip(i,k)) * &
                    s(i,k) * dp(i,k)
      end do ! loop 1000
    else
      m  =  inpt(1,k) - 1000
      n  =  m + 1
      do i = il1, il2
        x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + &
                    dt(i,k) * (coef1(3,n) + dt(i,k) * &
                    (coef1(4,n) + dt(i,k) * coef1(5,n))))
        if (m > 0) then
          x1      =  coef1(1,m) + dt(i,k) * (coef1(2,m) + &
                    dt(i,k) * (coef1(3,m) + dt(i,k) * &
                    (coef1(4,m) + dt(i,k) * coef1(5,m))))
        else
          x1      =  0.0
        end if
        !
        taug(i,k) =  taug(i,k) + (x1 + (x2 - x1) * dip(i,k)) * &
                    s(i,k) * dp(i,k)
      end do ! loop 1500
    end if
  end do ! loop 2000
  !
  return
end subroutine tline1z
!> \file
!> Calculate the optical depth for one gas due to line contribution only for a particular
!! temperature and pressure.
!!\n
!! The absorption coefficients are computed by first using polynomial interpolation
!! to get results at the temperature \f$ T \f$ based on the pre-calculated results at
!! 5 temperatures.  We then linearly interpolate the resulting absorption coefficients
!! X1 and X2 between two pressure levels, multiply by the gas mass path, and return the
!! gas optical depth.
!!\n
!!\n
!! The gas mass path is defined as follows:
!!\n
!! Note that the layer thickness \f$ DP \f$ is given by hydrostatic law,
!!\n
!! \f{equation}{
!!  DP = DIFP / G = RHO * DZ,
!! \f}
!!\n
!! where \f$ DP \f$ is the airmass path, \f$ DIFP \f$ is the layer pressure difference (in hPa),
!! \f$ G \f$ is the gravity constant in m/s^2, \f$ RHO \f$ is air density in kg/m^3, and
!! \f$ DZ \f$ is layer thickness (in cm). If \f$ S \f$ is the gaseous mixing ratio,
!! the considered gas to air is then
!!\n
!! \f{equation}{
!!   S * DP = M_{gas} * DZ
!! \f}
!!\n
!! which we call the gas mass path for a model layer.
!!\n
!! The absorption coefficients are computed by first using polynomial interpolation
!! to get results at the temperature \f$ T \f$ based on the pre-calculated results at
!! 5 temperatures.  We then linearly interpolate between two pressure levels,
!! as X1 and X2 (where X1 and X2 are absorption coefficients in unit cm^2/g).
!!
!! Changes made before git 2018 and git version control can be found \ref tline1z_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tline1z_change_log">Changelog for tline1z</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 09,2009</td>		<td>J. Li</td>				<td>New version for gcm15h:										<br>
!!									    <ul><li>3d ghg implemented, thus no need for "trace" common block or temporary work arrays to 		<br>
!!										    hold mixing ratios of ghg depending on a passed, specified option.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 18,2008</td>		<td>M. Lazare</td>			<td>Previous version tline1y for gcm15g:								<br>
!!									    <ul><li>Cosmetic change of n->lc passed in and used in dimension of coef array(s), so that it is not 	<br>
!!										    redefined and passed back out to calling routine, changing value in data statement!			</li>
!!										<li>Cosmetic change to add threadprivate for common block "trace", in support of "radforce" model option.</li>
!!										<li>Work array "s1" now local instead of passed-in workspace.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 05,2006</td>		<td>M. Lazare</td>			<td>Previous version tline1x for gcm15e/f:								<br>
!!									    <ul><li>Cosmetic cleanup to eliminate duplicate coding between iplus=1 and iplus=2, by 			<br>
!!										    initializing taug if iplus=2 (this was the only difference between the two sections).		</li>
!!										<li>Implement rpn fix for inpt.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 25,2003</td>		<td>J. Li</td>				<td>Previous version tline1 for gcm15d.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
