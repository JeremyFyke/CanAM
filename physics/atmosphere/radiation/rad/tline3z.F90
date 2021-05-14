!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tline3z(taug, coef1, coef2, coef3, s1, s2, s3, &
                   dp, dip, dt, inpt, lev1, gh, lc, &
                   il1, il2, ilg, lay)
  !
  !     * feb 09,2009 - j.li.     new version for gcm15h:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     * apr 18,2008 - m.lazare. previous version tline3y for gcm15g:
  !     *                         - cosmetic change of n->lc passed
  !     *                           in and used in dimension of coef
  !     *                           array(s), so that it is not redefined
  !     *                           and passed back out to calling
  !     *                           routine, changing value in data
  !     *                           statement !
  !     *                         - add threadprivate for common block
  !     *                           "trace", in support of "radforce"
  !     *                           model option. this requires a new
  !     *                           version so that gcm15f remains
  !     *                           undisturbed.
  !     * may 05,2006 - m.lazare. previous version tline3x for gcm15e:
  !     *                         - implement rpn fix for inpt.
  !     * oct 24,2003 - j.li.     previous version tline3 for gcm15d.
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
  real, intent(inout), dimension(ilg,lay) :: taug !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,lc) :: coef1 !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,lc) :: coef2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,lc) :: coef3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: s1 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: s2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: s3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Variable description\f$[units]\f$
  logical, intent(in) :: gh !< Variable description\f$[units]\f$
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
