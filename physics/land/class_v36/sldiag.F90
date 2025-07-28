subroutine sldiag(sut,svt,stt,sqt,cdm,cdh,ua,va,ta,qa,t0,q0, &
                        z0m,z0e,f,za,zu,zt,ilg,il1,il2,jl)

  !     * jun 23/14 - m.lazare.   new version for gcm18+:
  !     *                         - bugfix to calculation of
  !     *                           screen temperature and
  !     *                           screen specific humidity.
  !     *                         - accumulation removed (now
  !     *                           done in classt/oiflux11) so
  !     *                           that a screen relative humidity
  !     *                           can be calculation. therefore,
  !     *                           "instantaneous" fields are
  !     *                           calculated and passed out
  !     *                           instead.
  !     * oct 17/11 - d.verseghy. add code to circumvent special
  !     *                         case where ta~t0 or qa~qo, thus
  !     *                         avoiding a divide by zero.
  !     * nov 04/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * jul 19/96 - y. delage.

  !     * calculates near surface output variables

  !     * output fields are:
  !     *   sut  : u component of the wind at zu
  !     *   svt  : v component of the wind at zu
  !     *   stt  : temperature at zt
  !     *   sqt  : specific humidity at zt

  !     * input fields are:
  !     *   cdm : drag coefficient
  !     *   cdh : trasfer coefficient for heat and moisture
  !     *   ua  : u component of the wind at za
  !     *   va  : v component of the wind at za
  !     *   ta  : potential temperature at za
  !     *   t0  : temperature at bottom of surface layer
  !     *   q0  : specific humidity at bottom of surface layer
  !     *   z0m : roughness length for momentum
  !     *   z0e : roughness length for heat and moisture
  !     *   f   : fraction of grid point affected by process
  !     *   za  : top of surface layer
  !     *   zu  : height of output wind
  !     *   zt  : height of output temperature and humidity
  !     *   ilg : number of points to be treated
  !
  use hydcon, only : grav, vkc, vmin
  !
  implicit none
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  !
  real, intent(inout)  :: sut(ilg) !<
  real, intent(inout)  :: svt(ilg) !<
  real, intent(inout)  :: stt(ilg) !<
  real, intent(inout)  :: sqt(ilg) !<
  real, intent(in)  :: cdm(ilg) !<
  real, intent(in)  :: cdh(ilg) !<
  real, intent(in)  :: ua(ilg) !<
  real, intent(in)  :: va(ilg) !<
  real, intent(in)  :: ta(ilg) !<
  real, intent(in)  :: qa(ilg) !<
  real, intent(in)  :: z0m(ilg) !<
  real, intent(in)  :: z0e(ilg) !<
  real, intent(in)  :: f(ilg) !<
  real, intent(in)  :: t0(ilg) !<
  real, intent(in)  :: q0(ilg) !<
  real, intent(in)  :: za(ilg) !<
  real, intent(in)  :: zu(ilg) !<
  real, intent(in)  :: zt(ilg) !<
  !
  integer :: i !<
  real :: pr !<
  real :: wspd !<
  real :: cm !<
  real :: us !<
  real :: ts !<
  real :: qs !<
  real :: l !<
  real :: uva !<
  real :: ratio !<
  real :: uvu !<
  real :: tta !<
  real :: ce !<
  !
  pr=1.0
  do i=il1,il2
    if (f(i)>0.) then


      !     * calculation of surface fluxes and monin-obukhov length

      wspd=max(vmin,sqrt(ua(i)**2+va(i)**2))
      cm=sqrt(cdm(i))
      us=cm*wspd

      if (abs(ta(i)-t0(i))<0.01) then
        ts=-0.01*cdh(i)/cm
      else
        ts=cdh(i)*(ta(i)-t0(i))/cm
      end if
      if (abs(qa(i)-q0(i))<1.0e-7) then
        qs=-1.0e-7*cdh(i)/cm
      else
        qs=cdh(i)*(qa(i)-q0(i))/cm
      end if

      l=ta(i)*us**2/(vkc*grav*(ts*(1+.61*qa(i))+.61*ta(i)*qs))

      !     * calculate correction factors to take into account the approximations
      !     * in drcoef

      if (l>0.) then

        !     * stable case

        uva=us/vkc*(log(za(i)/z0m(i))-psm(za(i)/l)+psm(z0m(i)/l))
        ratio=wspd/uva
        uvu=us/vkc*(log((zu(i)+z0m(i))/z0m(i))-psm((zu(i)+z0m(i))/l) &
        +psm(z0m(i)/l))*ratio

        tta=t0(i)+ts/vkc*pr*(log(za(i)/z0e(i))-pse(za(i)/l)+ &
           pse(z0e(i)/l))
        ratio=(ta(i)-t0(i))/sign(max(abs(tta-t0(i)),1.e-4),tta-t0(i))
        ce=(log((zt(i)+z0m(i))/z0e(i))-pse((zt(i)+z0m(i))/l) &
       +pse(z0e(i)/l))*ratio*pr/vkc
      else

        !     * unstable case

        uva=us/vkc*(log(za(i)/z0m(i))-pim(y(za(i)/l))+pim(y(z0m(i)/l)))
        ratio=wspd/uva
        uvu=us/vkc*(log((zu(i)+z0m(i))/z0m(i))-pim(y((zu(i)+z0m(i))/l)) &
         +pim(y(z0m(i)/l)))*ratio

        tta=t0(i)+ts/vkc*pr*(log(za(i)/z0e(i))-pie(y(za(i)/l))+ &
           pie(y(z0e(i)/l)))
        ratio=(ta(i)-t0(i))/sign(max(abs(tta-t0(i)),1.e-4),tta-t0(i))
        ce=(log((zt(i)+z0m(i))/z0e(i))-pie(y((zt(i)+z0m(i))/l)) &
       +pie(y(z0e(i)/l)))*ratio*pr/vkc
      end if
      !
      sut(i)=uvu*ua(i)/wspd
      svt(i)=uvu*va(i)/wspd
      stt(i)=t0(i)+ts*ce
      sqt(i)=q0(i)+qs*ce

    end if
  end do ! loop 100

  return

  contains

  !
  !     * stability functions for the stable case
  !
  real function psm(x)
    implicit none

    real, intent(in) :: x

    psm = -x -.667 * (x-5.0/.35)*exp(-.35*x)

    return
  end function psm

  real function pse(x)
    implicit none

    real, intent(in) :: x

    pse = -(1+.667*x)**1.5 -.667*(x-5/.35)*exp(-.35*x)

    return
  end function pse

  !     * stability functions for the unstable case

  real function y(x)
    implicit none

    real, intent(in) :: x

    y = (1-16*x)**.25
    return
  end function y

  real function pim(x)
    implicit none

    real, intent(in) :: x

    pim = log((1+x)**2*(1+x**2)) -2*atan(x)

    return
  end function pim

  real function pie(x)
    implicit none

    real, intent(in) :: x

    pie = 2*log(1+x**2)

    return
  end function pie
  !

end subroutine sldiag
