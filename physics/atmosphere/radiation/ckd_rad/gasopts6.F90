!> \file gasopts6.F90
!>\brief Compute the gas optical thickness for solar wavelengths
!!
!! @author Jiangnan Li
!
subroutine gasopts6 (taug, gw, dp, ib, ig, o3, q, co2, ch4, o2, &
                     inpt, mcont, dip, dt, rmu3, il1, il2, ilg, lay)
  !
  !     * JUN 18,2021 - J.LI.     FOR NEW CKD
  !     * may 01,2012 - j.li.     new version for gcm16:
  !     *                         - include water vapour continuum
  !     *                           (bands 2-4).
  !     * feb 09,2009 - j.li.     previous version gasopts4 for gcm15h/i:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     *                         - calls tline{1,2,3}z instead of
  !     *                           tline{1,2,3}y.
  !     * apr 18,2008 - m.lazare/ previous version gasopts3 for gcm15g:
  !     *               l.solheim/- cosmetic change to add threadprivate
  !     *               j.li.       for common block "trace", in support
  !     *                         - calls tline{1,2,3}y instead of
  !     *                           tline{1,2,3}x.
  !     *                         - using temperture dependent o3 absorption
  !     *                           data, adding ch4 in solar range, using
  !     *                           kuruz solar function.
  !     * may 05,2006 - m.lazare. previous version gasopts2 for gcm15e/f:
  !     *                         - pass integer :: variables "init" and
  !     *                           "mit" instead of actual integer
  !     *                           values, to "tline_" routines.
  !     * apr 25,2003 - j.li.     previous version gasopts for gcm15d.
  !----------------------------------------------------------------------
  use ckdsw5, only: gws1, cs1o3, cs1o21, &
                    gws2, cs2h2o, cs2o2, cs2o3, cs2cs, cs2cf, &
                    gws3, cs3h2o, cs3co2, cs3ch4, cs3cs, cs3cf, &
                    gws4, cs4h2o, cs4co2, cs4ch4, cs4cs, cs4cf

  implicit none
  real, intent(inout) :: gw
  integer, intent(in) :: ib
  integer, intent(in) :: ig
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  !
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: mcont!< Highest level for water vapor continuum calculation \f$[1]\f$
  !
  real, intent(out), dimension(ilg,lay) :: taug !< Gaseous optical thickness \f$[1]\f$
  !
  real, intent(in), dimension(ilg,lay) :: dp !< Airmass path of layer \f$[gram/cm^2]\f$
  real, intent(in), dimension(ilg,lay) :: o3 !< O3 mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: q !< H2O mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: co2 !< CO2 mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: ch4 !< CH4 mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: o2 !< O2 mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Interpretation between two neighboring standard input pressure levels \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Layer temperature - 250 K \f$[K]\f$
  real, intent(in), dimension(ilg) :: rmu3 !< Adjust factor of solar zenith angle for O2 absorption coefficient \f$[cm^2/gram]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Level number of the standard input pressures \f$[1]\f$
  !==================================================================
  !     calculation of the optical depths due to nongray gaseous
  !     absorption for the solar, in each layer for a given band ib and
  !     cumulative probability gw.
  !     relative solar energy in each solar band are
  !     band 1: 630.4401 W
  !     band 2: 438.2035 W
  !     band 3: 246.9550 W
  !     band 4:  40.5571 W
  !
  !     total relative solar energy in from 0.2 - 4 um is
  !     1356.1556 w / m2, plus 11.9096 w / m2 in 4 - 10 um.
  !     total  1368.0652 w / m2
  !
  !==================================================================
  !
  real :: dto3
  integer :: i
  integer :: k
  integer :: lc
  integer :: m
  real :: x
  real, pointer, dimension(:, :) :: coeff1, coeff2, coeff3
  !
  real, parameter :: r_zero = 0.0
  integer, parameter :: initaug = 2
  !
  !     * number of vertical levels in absorber pressure-based coefficient
  !     * array ("m" references non-saturated bands active below 1 mb only).
  !
  !=======================================================================
  taug = r_zero

  if (ib == 1) then
  !
  !----------------------------------------------------------------------  !
  !     band (14500 - 50000 cm^-1), nongray gaseous absorption of o3,      !
  !     h2o and o2.                                                        !
  !     relative solar energy 630.4401 wm^-2.                              !
  !     ig12 (50000-43000)  uvc                          1.21072 (wm^-2)   !
  !     ig11 (43000-37500)  uvc                          3.17209           !
  !     ig10 (37500-35714)  uvc                          3.19767           !
  !     uvc all included in gh part                                        !
  !                                                                        !
  !     ig9  (35714-33557)  uvb                          7.93304           !
  !     ig8  (33557-32895)  uvb                          2.93592           !
  !     ig7  (32895-32185)  uvb                          4.00125           !
  !     ig6  (32185-31746)  uvb  j value: 32185 cm^-1    3.10603           !
  !                                                                        !
  !     ig5  (31746-30488)  uva                         10.25497           !
  !     ig4  (30488-27473)  uva                         36.69217           !
  !     ig3  (27473-25000)  uva                         40.01851           !
  !                                                                        !
  !     ig2 (25000-19000)   par                        236.92038           !
  !     ig1 (19000-14500)   par                        280.78678           !
  !     par: photosynthetic active radiation                               !
  !     note the spectral structure is slightly diff from li & barker      !
  !     (2005 jas)                                                         !
  !                                                                        !
  !     The effect of h2o and o2 is added with simple method               !
  !----------------------------------------------------------------------  !
    !
    if (ig == 1) then
      do k = 1, lay
        do i = il1, il2
          if (inpt(1,k) < 950) then
            m =  inpt(i,k)
          else
            m =  inpt(i,k) - 1000
          end if
          !
          if (m < 7) then
            x       = (cs1o21 - 0.881e-05 * rmu3(i)) * o2(i,k)
          else
            x       = (0.108e-04 - 0.881e-05 * rmu3(i)) * o2(i,k)
          end if
          !
          if (m < 15) then
            x       =  x + (0.199e-02 - 0.952e-03 * rmu3(i)) * q(i,k)
          else
            x       =  x + (0.208e-02 - 0.952e-03 * rmu3(i)) * q(i,k)
          end if
          !
          dto3      =  dt(i,k) + 23.13
          taug(i,k) = ((cs1o3(1,ig) + dto3 * (cs1o3(2,ig) + &
                      dto3 * cs1o3(3,ig))) * o3(i,k) + x) * dp(i,k)
        end do
      end do
    else
      do k = 1, lay
        do i = il1, il2
          dto3      =  dt(i,k) + 23.13
          taug(i,k) = (cs1o3(1,ig) + dto3 * (cs1o3(2,ig) + &
                      dto3 * cs1o3(3,ig))) * o3(i,k) * dp(i,k)
        end do
      end do
    end if
    !
    gw =  gws1(ig)
    !
  else if (ib == 2) then
    !
    !----------------------------------------------------------------------
    !     band (8400 - 14500 cm-1), nongray gaseous absorption of h2o,
    !     o2 and o3
    !----------------------------------------------------------------------
    !
    if (ig <= 2) then
      coeff1 => cs2h2o(:, :, ig)
      coeff2 => cs2o2(:, :, ig)
      call tline2a (taug, coeff1, coeff2, q, o2, dp, dip, dt, inpt, initaug, &
                    il1, il2, ilg, lay)
    else
      coeff1 => cs2h2o(:, :, ig)
      call tline1a (taug, coeff1, q, dp, dip, dt, inpt, initaug, il1, il2, ilg, lay)
    end if
    !
    !----------------------------------------------------------------------
    !     simply add o3 effect
    !----------------------------------------------------------------------
    !
    if (ig <= 4) then
       do k = 1, lay
         do i = il1, il2
           taug(i,k)   =  taug(i,k) + cs2o3(ig) * o3(i,k) * dp(i,k)
         end do
       end do
    !
    !----------------------------------------------------------------------
    !     water vapour continuum
    !----------------------------------------------------------------------
    !
       lc =  5
       coeff1 => cs2cs(:, :, ig)
       coeff2 => cs2cf(:, :, ig)
       call tcontl2 (taug, coeff1, coeff2, q, dp, dip, dt, lc, inpt, mcont, &
                     il1, il2, ilg, lay)
    !
    end if
    gw =  gws2(ig)
    !
  else if (ib == 3) then
    !
    !----------------------------------------------------------------------
    !     band (4200 - 8400 cm-1), nongray gaseous absorption of h2o, co2
    !     and ch4
    !----------------------------------------------------------------------
    !
    coeff1 => cs3h2o(:, :, ig)
    coeff2 => cs3co2(:, :, ig)
    if (ig <= 6) then
      coeff3 => cs3ch4(:, :, ig)
      call tline3a (taug, coeff1, coeff2, coeff3, q, co2, ch4, dp, dip, dt, inpt, &
                    il1, il2, ilg, lay)
    else
      call tline2a (taug, coeff1, coeff2, q, co2, dp, dip, dt, inpt, initaug, &
                    il1, il2, ilg, lay)
    end if
    !
    !----------------------------------------------------------------------
    !     water vapour continuum
    !----------------------------------------------------------------------
    !
    lc =  5
    if (ig <= 6) then
       coeff1 => cs3cs(:, :, ig)
       coeff2 => cs3cf(:, :, ig)
       call tcontl2 (taug, coeff1, coeff2, q, dp, dip, dt, lc, inpt, mcont, &
                     il1, il2, ilg, lay)
    end if
    !
    gw =  gws3(ig)
    !
  else if (ib == 4) then
    !
    !----------------------------------------------------------------------
    !     band (2500 - 4200 cm-1), nongray gaseous absorption of h2o
    !     and co2
    !----------------------------------------------------------------------
    !
    coeff1 => cs4h2o(:, :, ig)
    coeff2 => cs4co2(:, :, ig)
    if (ig <= 2) then
      coeff3  => cs4ch4(:, :, ig)
      call tline3a (taug, coeff1, coeff2, coeff3, q, co2, ch4, dp, dip, dt, inpt, &
                    il1, il2, ilg, lay)
    else
      call tline2a (taug, coeff1, coeff2, q, co2, dp, dip, dt, inpt, initaug, &
                    il1, il2, ilg, lay)
    end if
    !
    !----------------------------------------------------------------------
    !     water vapour continuum
    !----------------------------------------------------------------------
    !
    lc =  5
    coeff1 => cs4cs(:, :, ig)
    coeff2 => cs4cf(:, :, ig)
    call tcontl2 (taug, coeff1, coeff2, q, dp, dip, &
                  dt, lc, inpt, mcont, il1, il2, ilg, lay)
    !
    gw =  gws4(ig)
    !
  end if
  !
  ! check to verify that taug is greater than 0.0

  do k = 1, lay
    do i = il1, il2
      if (taug(i,k) < r_zero) taug(i,k) = r_zero
    end do ! i
  end do ! i

  return
end subroutine gasopts6
!> \file
!> Calculation of the optical depths due to nongray gaseous below 1 hPa,
!! in each layer for a given band ib and cumulative probability gw.
!!\n
!! Note that relative solar energy in each solar band are
!! - band 1:   622.8483 W/m2
!! - band 1gh:   7.5917 W/m2
!! - band 2:   430.0919 W/m2
!! - band 2gh:   8.9036 W/m2
!! - band 3:   238.6979 W/m2
!! - band 3gh:   7.4453 W/m2
!! - band 4:    33.4129 W/m2
!! - band 4gh:   7.0384 W/m2
!!\n
!! This results in a total relative solar energy from 0.2 - 4 \f$\mu\f$m of
!! 1356.0300 W/m2 and there is 11.9096 W/m2 for wavelengths greater than 4 \f$\mu\f$m,
!! with a total of 1367.9396 W/m2.
