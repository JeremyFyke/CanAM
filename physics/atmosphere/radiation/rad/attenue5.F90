!> \file
!>\brief Attenuation of radiation between the top of model and top of atmosphere.
!!
!! @author Jiangnan Li
!
subroutine attenue5(atten, coef1, s1, dp, dip, dt, dt0, rmu, &
                    inpt, lc, isl, il1, il2, ilg)
  !
  !     * may 01,2012 - m.lazare. new version for gcm16:
  !     *                         - corrects bug which (it turns out)
  !     *                           doesn't change the bit-pattern
  !     *                           because of pfull(1)~0.5 being
  !     *                           between pressure levels in
  !     *                           standp of routine preintp2, this
  !     *                           part of the routine is never
  !     *                           activated at the moment.
  !     *                           otherwise, there would have been a
  !     *                           memory fault. this refers to the
  !     *                           calculation of "n" at the start of
  !     *                           loop 2000.
  !     * feb 09,2009 - j.li.     previous version attenue4 for gcm15h/i:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     * apr 18,2008 - m.lazare. previous version attenue3 for gcm15g:
  !     *                         - cosmetic change of n->lc passed
  !     *                           in and used in dimension of coef
  !     *                           array(s), so that it is not redefined
  !     *                           and passed back out to calling
  !     *                           routine, changing value in data
  !     *                           statement !
  !     *                         - cosmetic change to add threadprivate
  !     *                           for common block "trace", in support
  !     *                           of "radforce" model option.
  !     * dec 05,2007 - m.lazare/ new version for gcm15g:
  !     *               j.li.     - work array "s1" now local instead
  !     *                           of passed in.
  !     *                         - methane contribution added through
  !     *                           ng=4.
  !     * may 05,2006 - m.lazare. previous version attenue2 for gcm15e/f:
  !     *                         - implement rpn fix for inpt.
  !     *                         previous version attenue by jiangnan li.
  !----------------------------------------------------------------------c
  !     this subroutine calculates the downward flux attenuation above   c
  !     the model top level                                              c
  !     isl = 1 for solar, isl = 2 for infrared.                         c
  !     ng = 1, h2o; ng = 2, o3; ng = 3, co2; ng = 6, o2                 c
  !     assuming the temperature at 0.0005 mb is 210 k                   c
  !                                                                      c
  !     atten: for solar: the attenuation factor for downward flux from  c
  !            toa to the model top level; for longwave: the optical     c
  !            / diffuse factor                                          c
  !     dp:    air mass path for a model layer (exlained in raddriv).    c
  !     o3:    o3 mass mixing ratio                                      c
  !     q:     water vapor mass mixing ratio                             c
  !     dip:   interpretation factor for pressure between two            c
  !            neighboring standard input data pressure levels           c
  !     dt:    layer temperature - 250 k                                 c
  !     dt0:   temperature in moon layer - 250 k                         c
  !     rmu:   cos of solar zenith angle                                 c
  !----------------------------------------------------------------------c
  !
  implicit none
  !
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: isl
  integer, intent(in) :: lc
  real, intent(inout), dimension(ilg) :: atten !< Attenuated transmission factor for solar and thermal radiation \f$[1]\f$
  real, intent(in), dimension(5, lc) :: coef1 !< Polynomial coefficients used in equation for extinction
                                             !! \f$[cm^2/gram,cm^2/gram K^(-1),cm^2/gram
                                             !! K^(-2),cm^2/gram K^(-3),cm^2/gram K^(-4)]\f$
  real, intent(in), dimension(ilg) :: dp !< Airmass path of a layer \f$[gram/cm^2]\f$
  real, intent(in), dimension(ilg) :: s1 !< Gas mixing ratio  \f$[gram/gram]\f$
  real, intent(in), dimension(ilg) :: dip !< Interpretation between two neighboring standard
                                          !! input pressure levels \f$[0]\f$
  real, intent(in), dimension(ilg) :: dt !< Temperature in moon layer - 250 K \f$[K]\f$
  real, intent(in), dimension(ilg) :: dt0 !< Temperature in moon layer - 250 K \f$[K]\f$
  real, intent(in), dimension(ilg) :: rmu !< Cosine of zenith angle (\f$\mu\f$) \f$[1]\f$
  integer, intent(in), dimension(ilg) :: inpt !< Level number of the slected standard input
                                              !! pressures\f$[0]\f$
  integer :: i
  integer :: n
  integer :: nm1
  real :: tau
  real :: x1
  real :: x2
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
  real, parameter :: ru = 1.6487213
  !=======================================================================
  !
  if (isl == 1) then
    if (inpt(1) < 950) then
      do i = il1, il2
        n =  inpt(i)
        nm1 =  max (n - 1, 1)
        x1       =   coef1(1,nm1) + dt0(i) * (coef1(2,nm1) + dt0(i) * &
                   (coef1(3,nm1) + dt0(i) * (coef1(4,nm1) + dt0(i) * &
                   coef1(5,1))))
        x2       =   coef1(1,n) + dt(i) * (coef1(2,n) + dt(i) * &
                   (coef1(3,n) + dt(i) * (coef1(4,n) + dt(i) * &
                   coef1(5,n))))
        !
        tau      =  (x1 + (x2 - x1) * dip(i)) * 1.02 * s1(i) * dp(i)
        !
        atten(i) =   exp( - tau / rmu(i))
      end do ! loop 1000
    else
      n =  inpt(1) - 1000
      nm1 =  max (n - 1, 1)
      do i = il1, il2
        x1       =   coef1(1,nm1) + dt0(i) * (coef1(2,nm1) + dt0(i) * &
                   (coef1(3,nm1) + dt0(i) * (coef1(4,nm1) + dt0(i) * &
                   coef1(5,1))))
        x2       =   coef1(1,n) + dt(i) * (coef1(2,n) + dt(i) * &
                   (coef1(3,n) + dt(i) * (coef1(4,n) + dt(i) * &
                   coef1(5,n))))
        !
        tau      =  (x1 + (x2 - x1) * dip(i)) * 1.02 * s1(i) * dp(i)
        !
        atten(i) =   exp( - tau / rmu(i))
      end do ! loop 1002
    end if
    !
  else
    if (inpt(1) < 950) then
      do i = il1, il2
        n =  inpt(i)
        nm1 =  max (n - 1, 1)
        x1       =   coef1(1,nm1) + dt0(i) * (coef1(2,nm1) + dt0(i) * &
                   (coef1(3,nm1) + dt0(i) * (coef1(4,nm1) + dt0(i) * &
                   coef1(5,1))))
        x2       =   coef1(1,n) + dt(i) * (coef1(2,n) + dt(i) * &
                   (coef1(3,n) + dt(i) * (coef1(4,n) + dt(i) * &
                   coef1(5,n))))
        !
        tau      =  (x1 + (x2 - x1) * dip(i)) * 1.02 * s1(i) * dp(i)
        !
        atten(i) =   ru * tau
      end do ! loop 2000
    else
      n =  inpt(1) - 1000
      nm1 =  max (n - 1, 1)
      do i = il1, il2
        x1       =   coef1(1,nm1) + dt0(i) * (coef1(2,nm1) + dt0(i) * &
                   (coef1(3,nm1) + dt0(i) * (coef1(4,nm1) + dt0(i) * &
                   coef1(5,1))))
        x2       =   coef1(1,n) + dt(i) * (coef1(2,n) + dt(i) * &
                   (coef1(3,n) + dt(i) * (coef1(4,n) + dt(i) * &
                   coef1(5,n))))
        !
        tau      =  (x1 + (x2 - x1) * dip(i)) * 1.02 * s1(i) * dp(i)
        !
        atten(i) =   ru * tau
      end do ! loop 2002
    end if
  end if
  !
  return
end subroutine attenue5
!> \file
!> Calculates the transmission factor for downward flux attenuation between the 
!! the model top level and the top of the atmosphere for both solar and
!! thermal radiation.  For solar radiation Beer's law is used and the attenuation
!! is \f$exp(\frac{\tau}{\mu})\f$ and for thermal radiation the radiation is 
!! diffuse and the attenuation is computed using \f$exp(\frac{\tau}{\mu_{diffuse}})\f$
!! where \f$\mu_{diffuse}f$ is the diffuse factor.
!!\n
!! It is assumed that the top of atmosphere has a pressure of 0.0005 hPa and a 
!! temperature of 210 K.
