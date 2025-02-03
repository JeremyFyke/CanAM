subroutine screenrh(srh,stda,st,sq,pressg,fmask,ilg,il1,il2)
  !
  !     * dec 16, 2014 - v.fortin.  remove merge in calculation of fracw.
  !     * apr 30, 2009 - m.lazare.
  !
  !     * calculates screen relative humidity based on input screen
  !     * temperature, screen specific humidity and surface pressure.
  !     * the formulae used here are consistent with that used else where
  !     * in the gcm physics.
  !
  use phys_consts, only : eps1, eps2, t1s, rw1, rw2, rw3, ri1, ri2, ri3, tfrez
  implicit none
  !
  !     * output field:
  !
  real, intent(inout),   dimension(ilg)              :: srh !< surface relative humidity
  real, intent(inout),   dimension(ilg)              :: stda !< surface dew point temperature 
  !
  !     * input fields.
  !
  real, intent(in),   dimension(ilg)              :: st !<
  real, intent(in),   dimension(ilg)              :: sq !<
  real, intent(in),   dimension(ilg)              :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in),   dimension(ilg)              :: fmask !<
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  !
  real :: facte !<
  real :: epslim !<
  real :: fracw !<
  real :: etmp !<
  real :: estref !<
  real :: esat !<
  real :: qsw !<
  real :: esw !<
  real :: esi !<
  real :: esteff !<
  real :: ttt !<
  real :: uuu !<
  real, parameter :: a = 237.7 !< parameter for dew point temperature calculation
  real, parameter :: b = 17.27 !< parameter for dew point temperature calculation
  real :: fac_A  !< surrogate factor for dew point temperature calculation  
  real :: temp_C !< temperature in Celcius as need for dew point temperature calculation
  real :: sdp    !< Surface dew point temperature  
  !
  integer :: il !<
  !
  !     * computes the saturation vapour pressure over water or ice.
  !
  esw(ttt)        = exp(rw1+rw2/ttt)*ttt**rw3
  esi(ttt)        = exp(ri1+ri2/ttt)*ttt**ri3
  esteff(ttt,uuu) = uuu*esw(ttt) + (1.-uuu)*esi(ttt)
  !========================================================================
  epslim=0.001
  facte=1./eps1-1.
  do il=il1,il2
    if (fmask(il)>0.) then
      !
      !       * compute the fractional probability of water phase
      !       * existing as a function of temperature (from rockel,
      !       * raschke and weyres, beitr. phys. atmosph., 1991.)
      !
      if (st(il)>=t1s) then
        fracw=1.0
      else
        fracw=0.0059+0.9941*exp(-0.003102*(t1s-st(il))**2)
      end if
      !
      etmp=esteff(st(il),fracw)
      estref=0.01*pressg(il)*(1.-epslim)/(1.-epslim*eps2)
      if (etmp<estref) then
        esat=etmp
      else
        esat=estref
      end if
      !
      qsw=eps1*esat/(0.01*pressg(il)-eps2*esat)
      srh(il)=min(max((sq(il)*(1.+qsw*facte)) &
          /(qsw*(1.+sq(il)*facte)),0.001),1.)

      temp_C = st(il) -tfrez
      fac_A = log(srh(il)) + (b * temp_C) / (a + temp_C)
      sdp = tfrez + a * fac_A / (b - fac_A)
      stda(il) = min(sdp, st(il)) 
    end if
  end do
  !
  return
end subroutine screenrh
