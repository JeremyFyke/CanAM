!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tcontl1(taug, coef1, coef2, s, dp, dip, dt, lc, inpt, &
                   mcont, gh, il1, il2, ilg, lay)
  !
  !     * may 05,2006 - m.lazare. new version for gcm15e:
  !     *                         - implement rpn fix for inpt.
  !     * apr 25,2003 - j.li.     previous version tcontl for gcm15d.
  !----------------------------------------------------------------------c
  !     infrared water vapor continuum, coef1 is the coefficient for     c
  !     self, coef2 is the coefficient for foreign. the continuum only   c
  !     applies to the layers below 138.9440 mb or even lower region     c
  !     depending on each band. lc is number of level for standard       c
  !     pressure considered in calculating the continuum.                c
  !     1.608 = 28.97 / 18.016, a fctr for water vapor partial pressure  c
  !                                                                      c
  !     taug:  gaseous optical depth                                     c
  !     s:     input h2o mixing ratio for each layer                     c
  !     dp:    air mass path for a model layer (exlained in raddriv).    c
  !     dip:   interpretation factor for pressure between two            c
  !            neighboring standard input data pressure levels           c
  !     dt:    layer temperature - 250 k                                 c
  !     inpt:  number of the level for the standard input data pressures c
  !     mcont: the highest level for water vapor continuum calculation   c
  !----------------------------------------------------------------------c
  implicit none
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: j
  integer :: k
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lc
  integer :: m
  integer, intent(in) :: mcont
  integer :: n
  integer :: nc
  real :: x1
  real :: x2
  real :: y1
  real :: y2
  !
  real, intent(inout), dimension(ilg,lay) :: taug !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,lc) :: coef1 !< Variable description\f$[units]\f$
  real, intent(in), dimension(5,lc) :: coef2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: s !< Variable description\f$[units]\f$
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
  !=======================================================================
  if (gh) then
    nc =  29 - lc
  else
    nc =  19 - lc
  end if
  !
  do k = mcont, lay
    if (inpt(1,k) < 950) then
      do i = il1, il2
        j =  inpt(i,k)
        if (j >= nc) then
          m  =  j - nc + 1
          n  =  m + 1
          x1        =  coef1(1,m) + dt(i,k) * (coef1(2,m) + &
                      dt(i,k) * (coef1(3,m) + dt(i,k) * &
                      (coef1(4,m) + dt(i,k) * coef1(5,m))))
          !
          x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + &
                      dt(i,k) * (coef1(3,n) + dt(i,k) * &
                      (coef1(4,n) + dt(i,k) * coef1(5,n))))
          !
          y1        =  coef2(1,m) + dt(i,k) * (coef2(2,m) + &
                      dt(i,k) * (coef2(3,m) + dt(i,k) * &
                      (coef2(4,m) + dt(i,k) * coef2(5,m))))
          !
          y2        =  coef2(1,n) + dt(i,k) * (coef2(2,n) + &
                      dt(i,k) * (coef2(3,n) + dt(i,k) * &
                      (coef2(4,n) + dt(i,k) * coef2(5,n))))
          !
          taug(i,k) =  taug(i,k) + &
                      ( (x1 - y1 + (x2 - x1 - y2 + y1) * &
                      dip(i,k)) * 1.608 * s(i,k) + &
                      y1 + (y2 - y1) * dip(i,k) ) * &
                      s(i,k) * dp(i,k)
        end if
      end do ! loop 100
    else
      j  =  inpt(1,k) - 1000
      m  =  j - nc + 1
      n  =  m + 1
      do i = il1, il2
        if (j >= nc) then
          x1        =  coef1(1,m) + dt(i,k) * (coef1(2,m) + &
                      dt(i,k) * (coef1(3,m) + dt(i,k) * &
                      (coef1(4,m) + dt(i,k) * coef1(5,m))))
          !
          x2        =  coef1(1,n) + dt(i,k) * (coef1(2,n) + &
                      dt(i,k) * (coef1(3,n) + dt(i,k) * &
                      (coef1(4,n) + dt(i,k) * coef1(5,n))))
          !
          y1        =  coef2(1,m) + dt(i,k) * (coef2(2,m) + &
                      dt(i,k) * (coef2(3,m) + dt(i,k) * &
                      (coef2(4,m) + dt(i,k) * coef2(5,m))))
          !
          y2        =  coef2(1,n) + dt(i,k) * (coef2(2,n) + &
                      dt(i,k) * (coef2(3,n) + dt(i,k) * &
                      (coef2(4,n) + dt(i,k) * coef2(5,n))))
          !
          taug(i,k) =  taug(i,k) + &
                      ( (x1 - y1 + (x2 - x1 - y2 + y1) * &
                      dip(i,k)) * 1.608 * s(i,k) + &
                      y1 + (y2 - y1) * dip(i,k) ) * &
                      s(i,k) * dp(i,k)
        end if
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
