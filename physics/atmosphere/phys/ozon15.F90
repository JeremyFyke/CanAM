!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine ozon15(oz, o3top, ozzxj, pressg, shtj1, shj, &
                  levoz, ilev, il1, il2, ilg, ioztyp)
  !
  !     * this routine interpolates the input ozone volume mixing ratio
  !     * for the current latitude (ozzxj corresponding to pref grid) to
  !     * the local pressure grid.
  !

  use phys_consts, only: mma_g
  use phys_parm_defs, only : pp_moon_layer_O3_fac
  implicit none
  !
  !     * output array...

  real, intent(out) , dimension(ilg,ilev) :: oz !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg) :: o3top !< Variable description\f$[units]\f$
  !     * input

  integer, intent(in) :: levoz   !< Number of vertical layers for ozone input data (other than chemistry) \f$[unitless]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ioztyp   !< Switch to control the type of ozone input data \f$[unitless]\f$
  real, intent(in) , dimension(ilg,levoz) :: ozzxj !< Variable description\f$[units]\f$
  real, intent(in) , dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in) , dimension(ilg) :: shtj1   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in) :: shj(ilg,ilev)   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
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

  !     * local work space

  integer :: i
  integer :: k
  integer :: l
  integer :: lstart
  real :: ptop
  real :: o3moon
  real :: slope
  real :: tercep
  real :: dp
  real, dimension(ilg) :: xa
  real, dimension(ilg) :: xm
  real, dimension(ilg) :: ya
  real, dimension(ilg) :: ym
  real, dimension(ilg) :: ploc
  real, dimension(ilg) :: ris
  real, dimension(200) :: pref
  !
  !     * pressure levels of input ozzx field used for interpolation.
  !
  real, dimension(37), parameter :: pref1 = &
     [ .3, .4, .5, .7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, &
      7.0, 10., 15., 20., 30., 40., 50., 70., 100., 150., &
      200., 300., 400., 500., 700., 1000., 1500., 2000., &
      3100., 4400., 8800., 17600., 26000., 37800., 53700., &
      75000., 101325.]
  !
  real, dimension(59), parameter :: pref2 = &
     [2.84191e+01, 3.25350e+01, 3.71936e+01, 4.24615e+01, 4.84153e+01, &
      5.51432e+01, 6.27490e+01, 7.13542e+01, 8.11039e+01, 9.21699e+01, &
      1.04757e+02, 1.19108e+02, 1.35511e+02, 1.54305e+02, 1.75891e+02, &
      2.00739e+02, 2.29403e+02, 2.62529e+02, 3.00884e+02, 3.45369e+02, &
      3.97050e+02, 4.57190e+02, 5.27278e+02, 6.09073e+02, 7.04636e+02, &
      8.16371e+02, 9.47075e+02, 1.10000e+03, 1.27894e+03, 1.48832e+03, &
      1.73342e+03, 2.02039e+03, 2.35659e+03, 2.75066e+03, 3.21283e+03, &
      3.75509e+03, 4.39150e+03, 5.13840e+03, 6.01483e+03, 7.04289e+03, &
      8.24830e+03, 9.66096e+03, 1.13155e+04, 1.32514e+04, 1.55122e+04, &
      1.81445e+04, 2.11947e+04, 2.47079e+04, 2.87273e+04, 3.32956e+04, &
      3.84573e+04, 4.42610e+04, 5.07601e+04, 5.80132e+04, 6.60837e+04, &
      7.50393e+04, 8.49521e+04, 9.58981e+04, 1.00369e+05]
  !
  real, dimension(28), parameter :: pref3 = &
  [   1.,     1.5,     2.2,     3.2,     4.6,     6.8,      10., &
     15.,     20.,     30.,     50.,    100.,    200.,     300., &
    500.,    700.,   1000.,   2000.,   3000.,   5000.,    7000., &
  10000.,  15000.,  20000.,  30000.,  50000.,  70000.,  100000.]
  !
  real, dimension(24), parameter :: pref4 = &
  [ 100.,    150.,    200.,    300.,    500.,    700.,    1000., &
   1500.,   2000.,   3000.,   5000.,   7000.,   8000.,   10000., &
  15000.,  20000.,  25000.,  30000.,  40000.,  50000.,   60000., &
  70000.,  85000., 100000.]
  !
  real, dimension(45), parameter :: pref5 = &
    [ 0.10,    0.15,    0.20,    0.30,    0.40, &
      0.50,    0.70,    1.00,    1.50,    2.00, &
      3.00,    4.00,    5.00,    7.00,    10.0, &
      15.0,    20.0,    30.0,    40.0,    50.0, &
      70.0,    100.,    150.,    200.,    300., &
      500.,    700.,   1000.,   1500.,   2000., &
     3000.,   5000.,   7000.,   8000.,  10000., &
    15000.,  20000.,  25000.,  30000.,  40000., &
    50000.,  60000.,  70000.,  85000., 100000.]
  !
  real, dimension(49), parameter :: pref6 = &
   [  0.05,     0.10,    0.20,    0.40,    0.70, &
      1.00,     2.00,    4.00,    7.00,    10.0, &
      20.0,     40.0,    70.0,   100.0,   150.0, &
     200.0,    300.0,   400.0,   500.0,   700.0, &
    1000.0,   1500.0,  2000.0,  2500.0,  3000.0, &
    3500.0,   4000.0,  5000.0,  6000.0,  7000.0, &
    8000.0,   9000.0, 10000.0, 11500.0, 13000.0, &
   15000.0,  17000.0, 20000.0, 25000.0, 30000.0, &
   35000.0,  40000.0, 50000.0, 60000.0, 70000.0, &
   80000.0,  85000.0, 92500.0,100000.0]
  !
  integer, parameter :: ioztgrd = 0
  !----------------------------------------------------------------------
  !
  !     * define working pressure level reference vertical grid, based on
  !     * choice of ioztyp.
  !
  if (ioztyp == 1) then
    if (levoz /= 37) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 1)
    end if
    !
    do k = 1,37
      pref(k) = pref1(k)
    end do
  else if (ioztyp == 2) then
    if (levoz /= 59) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 2)
    end if
    !
    do k = 1,59
      pref(k) = pref2(k)
    end do
  else if (ioztyp == 3) then
    if (levoz /= 28) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 3)
    end if
    !
    do k = 1,28
      pref(k) = pref3(k)
    end do
  else if (ioztyp == 4) then
    if (levoz /= 24) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 4)
    end if
    !
    do k = 1,24
      pref(k) = pref4(k)
    end do
  else if (ioztyp == 5) then
    if (levoz /= 45) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 5)
    end if
    !
    do k = 1,45
      pref(k) = pref5(k)
    end do
  else if (ioztyp == 6) then
    if (levoz /= 49) then
      print * , '0WRONG VALUE FOR LEVOZ !: IOZTYP,LEVOZ = ',IOZTYP,LEVOZ
      call xit('OZON15', - 6)
    end if
    !
    do k = 1,49
      pref(k) = pref6(k)
    end do
  else
    call xit('OZON15', - 7)
  end if
  !
  !     * locate indices for interpolation at full pressure levels.
  !
  lstart = 1
  do l = 1, ilev
    do i = il1, il2
      ris(i) = 0.
    end do ! loop 120

    do k = lstart, levoz
      do i = il1, il2
         ploc(i) = shj(i,l) * pressg(i)

        if (pref(1) >= ploc(i) .and. ris(i) == 0.) then
          ris(i) = 1.
          xa (i) = pref(2)
          xm (i) = pref(1)
          ya (i) = ozzxj(i,1)
          ym (i) = ozzxj(i,1)
        end if
        if (pref(k) >= ploc(i) .and. ris(i) == 0. ) then
          ris(i) = real(k)
          xa (i) = pref(k)
          xm (i) = pref(k - 1)
          ya (i) = ozzxj(i,k)
          ym (i) = ozzxj(i,k - 1)
        end if
        if (pref(levoz) <= ploc(i) .and. ris(i) == 0. ) then
          ris(i) = real(levoz)
          xa (i) = pref(levoz)
          xm (i) = pref(levoz - 1)
          ya (i) = ozzxj(i,levoz)
          ym (i) = ozzxj(i,levoz)
        end if
      end do ! loop 130
    end do ! loop 140
    !
    !         * linear interpolation (volume mixing ratio)
    !
    lstart = levoz
    do i = il1,il2
      lstart = min(lstart, nint(ris(i)))
      slope   = (ya(i) - ym(i)) / (xa(i) - xm(i))
      tercep  = ym(i) - slope * xm(i)
      !oz(i,l) = 48. / mma_g * (slope * ploc(i) + tercep)
      oz(i,l) = 48. / 28.97 * (slope * ploc(i) + tercep)
    end do ! loop 160
  end do ! loop 180
  !
  !     * calculating the o3 averaged mixing ratio above model top layer.
  !
  if (ioztgrd /= 0) then
    !
    !       * usual calculation.
    !
    do i = il1, il2
      ptop = shtj1(i) * pressg(i)
      !
      if (pref(1) <= ptop) then
        do k = 1, levoz
          if (pref(k) <= ptop) then
            if (k == 1) then
              o3moon =  ozzxj(i,k) * pref(k)
            else
              o3moon =  o3moon + 0.5 * (ozzxj(i,k - 1) + &
                       ozzxj(i,k)) * (pref(k) - pref(k - 1))
            end if
            dp       =  pref(k)
          end if
          !o3top(i)   = 48. / mma_g * o3moon / dp
          o3top(i)   = 48. / 28.97 * o3moon / dp
        end do ! loop 210
      else
        !
        !           * assumed linear interpolation to small representative value at p=0,
        !           * obtained from our initial data).
        !
        o3moon   = 0.5 * (ozzxj(i,1) + 1.e-8)
        !o3top(i) = 48. / mma_g * o3moon
        o3top(i) = 48. / 28.97 * o3moon
      end if
    end do ! loop 220

  else
    !
    !       * assume zero vertical gradient for lack of definite vertical structure
    !       * (new default).
    !
    do i = il1, il2
      o3top(i) = pp_moon_layer_O3_fac*oz(i,1)
    end do ! loop 230

  end if
  !
  return
end subroutine ozon15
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
!! Changes made before git 2018 and git version control can be found \ref ozon15_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="ozon15_change_log">Changelog for ozon15</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 26/2018</td>		<td>D. Plummer</td>			<td>New version for gcm18+:										<br>
!!									    <ul><li>Added cmip6 ozone (ioztyp=6)</li><li>Implicit none and removed ilat and jl as they were not being used</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 22/2013</td>		<td>M. Lazare</td>			<td>New version for gcm17+:										<br>
!!									    <ul><li>Add new switch "ioztgrd" with default set to zero so that there is no vertical gradient into 	<br>
!!										    moon layer, for lack of a more accurate representation.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 13/2011</td>		<td>M. Lazare</td>			<td>Previous version ozon14 for gcm16:									<br>
!!									    <ul><li>Updated to add ioztyp=5 for combined randel/cmam ozone.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 21/2009</td>		<td>M. Lazare</td>			<td>Previous version ozon13 for gcm15i:									<br>
!!									    <ul><li>Revise calculation of ozone above model top ("o3top") to handle case where ozone data doesn't 	<br>
!!										    exist above model top (ie randel).									</li>
!!										<li>Bugfix when ploc>pref(levoz).									</li>
!!										<li>Updated to add ioztyp=4 for randel ozone.								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 31/2007</td>		<td>M. Lazare</td>			<td>Previous version ozon12 for gcm15g/h. 								<br>
!!										    Updated to add ioztyp=3 for fortuin and kelder (with haloe above 0.3 mbs).				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 22/2006</td>		<td>M. Lazare</td>			<td>New version for gcm15f:										<br>
!!									    <ul><li>Work arrays now local.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 18/2002</td>		<td>M. Lazare <br> J. Li</td>		<td>Previous version ozon11 for gcm15c->gcm15e. calculates new output array "o3top", representing 	<br>
!!										    cumulative ozone in the moon layer, used in attenuating solar beam before reaching first model 	<br>
!!										    layer in new radiation.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
