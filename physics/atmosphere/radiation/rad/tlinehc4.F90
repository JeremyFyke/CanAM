!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tlinehc4(taug, coef1u, coef1d, coef2u, coef2d, q, co2, &
                    dp, dip, dir, dt, inptr, inpt, lev1, &
                    il1, il2, ilg, lay)
  !
  !     * feb 09,2009 - j.li.     new version for gcm15h:
  !     *                         - 3d ghg implemented, thus no need
  !     *                           for "trace" common block or
  !     *                           temporary work arrays to hold
  !     *                           mixing ratios of ghg depending on
  !     *                           a passed, specified option.
  !     * apr 18,2008 - m.lazare. previous version tlinehc3 for gcm15g:
  !     *                         - cosmetic change to add threadprivate
  !     *                           for common block "trace", in support
  !     *                           of "radforce" model option.
  !     * may 05,2006 - m.lazare. previoius version tlinehc2 for gcm15e:
  !     *                         - implement rpn fix for inpt.
  !     * apr 25,2003 - j.li.     previous version tlinehc for gcm15d.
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
  real, intent(inout), dimension(ilg,lay) :: taug !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,11) :: coef1u !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,5,7) :: coef1d !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,11) :: coef2u !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,5,7) :: coef2d !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: q !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: co2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dip !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dir !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: dt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg,lay) :: inptr !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg,lay) :: inpt !< Variable description\f$[units]\f$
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
