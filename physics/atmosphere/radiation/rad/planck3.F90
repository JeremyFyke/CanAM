!> \file
!>\brief Compute Planck function for surface and atmosphere levels and layers
!!
!! @author Jiangnan Li
!
subroutine planck3(bf, bst, urbf, bf0, urbf0, dbf, tfull, gtt, &
                   ib, itile, &
                   il1, il2, ilg, lay, lev, ntile)
  !----------------------------------------------------------------------c
  !     calculation of planck function in valid range 120 - 360 k        c
  !                                                                      c
  !     bf:    blackbody intensity integrated over each band at each     c
  !            level in units w / m^2 / sr.                              c
  !     bs:    the blackbody intensity at each tiled surface.             c
  !     bf0:   the blackbody intensity at the toa (assume 210 k).        c
  !     tfull: temperature at each level                                 c
  !     gt:    temperature at ground                                     c
  !     u:     1 / diffusivity factor                                    c
  !     urbf:  u times the difference of log(bf) for two neighbor levels c
  !            used for exponential source function (li, 2002 jas p3302) c
  !     urbf0: u times the difference of log(bf) for toa and level 1     c
  !     dbf:   difference of bf for two neighbor levels used for linear  c
  !            source function (li, 2002 jas p3302)                      c
  !                                                                      c
  !     0.0040816327 = 1 / 245 (245 the standard temperature for poly.   c
  !     fit)                                                             c
  !----------------------------------------------------------------------c
  implicit none
  integer, intent(in) :: ib
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: ntile  !< Number of surface tiles in an atmospheric column \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg,lev) :: bf !< Blackbody intensity integrated over each
                                                !! band at each level \f$[W/m^2/sr]\f$
  real, intent(inout), dimension(ilg) :: bf0 !< BF at TOA \f$[W/m^2/sr]\f$
  real, intent(inout), dimension(ilg,lay) :: urbf !< Diffuse factor times the difference of
                                                  !! log(BF) for two neighbor levels used in
                                                  !! exponential source function \f$[units]\f$
  real, intent(inout), dimension(ilg) :: urbf0 !< This is something \f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: dbf !< Difference of bf for two neighbor levels
                                                 !! used in linear source function \f$[W/m^2/sr]\f$
  real, intent(in), dimension(ilg,lev) :: tfull !< Temperature at each level \f$[K]\f$
  real, intent(inout), dimension(ilg,ntile) :: bst !< Blackbody intensity integrated over each band for each tiled surface \f$[W/m^2/sr]\f$
  real, intent(in), dimension(ilg,ntile) :: gtt !< Ground temperature for each tile \f$[K]\f$
  integer, intent(in), dimension(ilg,ntile) :: itile !< Surface tile number \f$[1]\f$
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
  real :: dt
  integer :: i
  integer :: j
  integer :: k
  integer :: km1
  integer :: kp1
  integer :: m
  real :: xx0
  real :: xxt
  !
  !     * internal work array.
  !
  real, dimension(ilg,lay) :: xx
  real, parameter :: u = 0.60653066
  real, parameter :: rtstand = 0.0040816327
  real, parameter, dimension(6, 9) :: xp = reshape( &
                    [ - 2.9876423e+00,    1.3660089e+01, - 1.2944461e+01, &
                      1.1775748e+01,   - 1.9236798e+01,    2.3584435e+01, &
                      - 1.6414103e+00,    1.1898535e+01, - 1.1262182e+01, &
                      1.0236863e+01,   - 1.6677772e+01,    2.0423136e+01, &
                      6.5215205e-01,    9.2657366e+00,   - 8.5872301e+00, &
                      7.6765044e+00,   - 1.2287254e+01,    1.4990547e+01, &
                      1.5442143e+00,    7.2253228e+00,   - 6.7811515e+00, &
                      6.1572299e+00,   - 9.8725011e+00,    1.1997278e+01, &
                      1.2777580e+00,    6.1257638e+00,   - 5.7906013e+00, &
                      5.3296782e+00,   - 8.7529282e+00,    1.0741367e+01, &
                      2.1005257e+00,    5.2376301e+00,   - 4.8915631e+00, &
                      4.5030997e+00,   - 7.3199981e+00,    8.9204038e+00, &
                      2.9091223e+00,    3.9860795e+00,   - 3.5829565e+00, &
                      3.2692193e+00,   - 5.1799711e+00,    6.2157752e+00, &
                      2.7856424e+00,    2.8179582e+00,   - 2.3780464e+00, &
                      2.1432949e+00,   - 3.4540206e+00,    4.1814100e+00, &
                      2.4623332e+00,    1.8731841e+00,   - 1.3659538e+00, &
                      1.1484948e+00,   - 1.5975564e+00,    1.7791135e+00], [6,9])
  !
  do i = il1, il2
    dt          =  tfull(i,1) * rtstand - 1.0
    xxt         =  xp(1,ib) + dt * (xp(2,ib) + dt * (xp(3,ib) + &
                  dt * (xp(4,ib) + dt * (xp(5,ib) + &
                  dt *  xp(6,ib) ))))
    !
    dt          =  tfull(i,1) * rtstand - 1.0
    xx0         =  xp(1,ib) + dt * (xp(2,ib) + dt * (xp(3,ib) + &
                  dt * (xp(4,ib) + dt * (xp(5,ib) + &
                  dt *  xp(6,ib) ))))
    dt          =  tfull(i,2) * rtstand - 1.
    xx(i,1)     =  xp(1,ib) + dt * (xp(2,ib) + dt * (xp(3,ib) + &
                  dt * (xp(4,ib) + dt * (xp(5,ib) + &
                  dt *  xp(6,ib) ))))
    !
    bf0(i)      =  exp(xxt)
    urbf0(i)    =  u * (xx0 - xxt)
    bf(i,1)     =  exp(xx0)
    bf(i,2)     =  exp(xx(i,1))
    dbf(i,1)    =  bf(i,2) - bf(i,1)
    urbf(i,1)   =  u * (xx(i,1) - xx0)
  end do ! loop 100
  do m = 1, ntile
    do i = il1, il2
      if (itile(i,m) > 0) then
        dt       =  gtt(i,m) * rtstand - 1.0
        bst(i,m) =  exp( xp(1,ib) + &
                   dt * (xp(2,ib) + dt * (xp(3,ib) + &
                   dt * (xp(4,ib) + dt * (xp(5,ib) + &
                   dt *  xp(6,ib) )))) )
      end if
    end do ! i
  end do ! m
  !
  do k = 2, lay
    km1 = k - 1
    kp1 = k + 1
    do i = il1, il2
      dt        =  tfull(i,kp1) * rtstand - 1.0
      xx(i,k)   =  xp(1,ib) + dt * (xp(2,ib) + dt * (xp(3,ib) + &
                  dt * (xp(4,ib) + dt * (xp(5,ib) + &
                  dt *  xp(6,ib) ))))
      !
      bf(i,kp1) =  exp(xx(i,k))
      dbf(i,k)  =  bf(i,kp1) - bf(i,k)
      urbf(i,k) =  u * (xx(i,k) - xx(i,km1))
    end do ! loop 200
  end do ! loop 205
  !
  return
end subroutine planck3
!> \file
!> Calculation of Planck function which is valid in the range 120 - 360 K.
!! There are two types of solutions, linear and logrithm assumption
!! for Planck to optical depth, DBF for linear and URBF for logrithm.
!! The blackbody intensity is in unit W/m^2/sr, in later flux
!! calculation, the angular integral results a factor of \f$\pi\f$.
!!
!! Changes made before git 2018 and git version control can be found \ref planck3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="planck3_change_log">Changelog for planck3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 01,2012</td>		<td>M. Lazare</td>			<td>New version for gcm16:										<br>
!!									    <ul><li>Assume isothermal lapse rate for moon layer instead of extrapolation.				</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 05,2007</td>		<td>M. Lazare</td>			<td>Previous version planck2 for gcm15g/h/i:								<br>
!!									    <ul><li>Xx now internal work array.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2003</td>		<td>J. Li</td>				<td>Previous version planck up to gcm15f.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
