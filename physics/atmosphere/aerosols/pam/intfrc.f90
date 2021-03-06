subroutine intfrc (amldfrow,reamfrow,veamfrow,fr1frow,fr2frow, &
                         ssldfrow,ressfrow,vessfrow,dsldfrow,redsfrow, &
                         vedsfrow,bcldfrow,rebcfrow,vebcfrow,ocldfrow, &
                         reocfrow,veocfrow,zcdnfrow,bcicfrow,bcdpfrow, &
                         amldfrol,reamfrol,veamfrol,fr1frol,fr2frol, &
                         ssldfrol,ressfrol,vessfrol,dsldfrol,redsfrol, &
                         vedsfrol,bcldfrol,rebcfrol,vebcfrol,ocldfrol, &
                         reocfrol,veocfrol,zcdnfrol,bcicfrol,bcdpfrol, &
                         il1,il2,ilg,ilev,delt,gmt,iday,mday)
  !
  !     * apr  3/13 - k.von salzen. new
  !     *                       interpolation of forcing fields.
  !
  !     * xxrow  = chemistry field    for previous timestep.
  !     * xxrol  = chemistry field    at next physics time.
  !
  !     * delt   = model timestep in seconds.
  !     * gmt    = number of seconds in current day.
  !     * iday   = current julian day.
  !     * mday   = date of target sst.
  !
  implicit real   (a-h,o-z),  integer (i-n)
  !
  !     * single-level fields.
  !
  real :: bcdpfrow(ilg) !<
  real :: bcdpfrol(ilg) !<
  !
  !     * multi-level fields.
  !
  real   :: amldfrow(ilg,ilev) !<
  real   :: amldfrol(ilg,ilev) !<
  real   :: reamfrow(ilg,ilev) !<
  real   :: reamfrol(ilg,ilev) !<
  real   :: veamfrow(ilg,ilev) !<
  real   :: veamfrol(ilg,ilev) !<
  real   :: fr1frow (ilg,ilev) !<
  real   :: fr1frol (ilg,ilev) !<
  real   :: fr2frow (ilg,ilev) !<
  real   :: fr2frol (ilg,ilev) !<
  real   :: ssldfrow(ilg,ilev) !<
  real   :: ssldfrol(ilg,ilev) !<
  real   :: ressfrow(ilg,ilev) !<
  real   :: ressfrol(ilg,ilev) !<
  real   :: vessfrow(ilg,ilev) !<
  real   :: vessfrol(ilg,ilev) !<
  real   :: dsldfrow(ilg,ilev) !<
  real   :: dsldfrol(ilg,ilev) !<
  real   :: redsfrow(ilg,ilev) !<
  real   :: redsfrol(ilg,ilev) !<
  real   :: vedsfrow(ilg,ilev) !<
  real   :: vedsfrol(ilg,ilev) !<
  real   :: bcldfrow(ilg,ilev) !<
  real   :: bcldfrol(ilg,ilev) !<
  real   :: rebcfrow(ilg,ilev) !<
  real   :: rebcfrol(ilg,ilev) !<
  real   :: vebcfrow(ilg,ilev) !<
  real   :: vebcfrol(ilg,ilev) !<
  real   :: ocldfrow(ilg,ilev) !<
  real   :: ocldfrol(ilg,ilev) !<
  real   :: reocfrow(ilg,ilev) !<
  real   :: reocfrol(ilg,ilev) !<
  real   :: veocfrow(ilg,ilev) !<
  real   :: veocfrol(ilg,ilev) !<
  real   :: zcdnfrow(ilg,ilev) !<
  real   :: zcdnfrol(ilg,ilev) !<
  real   :: bcicfrow(ilg,ilev) !<
  real   :: bcicfrol(ilg,ilev) !<
  !--------------------------------------------------------------------
  !     * compute the number of timesteps from here to mday.
  !
  day=real(iday)+gmt/86400.
  fmday=real(mday)
  if (fmday<day) fmday=fmday+365.
  daysm=fmday-day
  istepsm=nint(daysm*86400./delt)
  stepsm=real(istepsm)
  !
  !     * general interpolation.
  !
  do i=il1,il2
    bcdpfrow(i)=((stepsm-1.)*bcdpfrow(i)+bcdpfrol(i))/stepsm
  end do ! loop 210
  !
  do l=1,ilev
    do i=il1,il2
      amldfrow(i,l)=((stepsm-1.)*amldfrow(i,l)+amldfrol(i,l))/stepsm
      reamfrow(i,l)=((stepsm-1.)*reamfrow(i,l)+reamfrol(i,l))/stepsm
      veamfrow(i,l)=((stepsm-1.)*veamfrow(i,l)+veamfrol(i,l))/stepsm
      fr1frow (i,l)=((stepsm-1.)*fr1frow (i,l)+fr1frol (i,l))/stepsm
      fr2frow (i,l)=((stepsm-1.)*fr2frow (i,l)+fr2frol (i,l))/stepsm
      ssldfrow(i,l)=((stepsm-1.)*ssldfrow(i,l)+ssldfrol(i,l))/stepsm
      ressfrow(i,l)=((stepsm-1.)*ressfrow(i,l)+ressfrol(i,l))/stepsm
      vessfrow(i,l)=((stepsm-1.)*vessfrow(i,l)+vessfrol(i,l))/stepsm
      dsldfrow(i,l)=((stepsm-1.)*dsldfrow(i,l)+dsldfrol(i,l))/stepsm
      redsfrow(i,l)=((stepsm-1.)*redsfrow(i,l)+redsfrol(i,l))/stepsm
      vedsfrow(i,l)=((stepsm-1.)*vedsfrow(i,l)+vedsfrol(i,l))/stepsm
      bcldfrow(i,l)=((stepsm-1.)*bcldfrow(i,l)+bcldfrol(i,l))/stepsm
      rebcfrow(i,l)=((stepsm-1.)*rebcfrow(i,l)+rebcfrol(i,l))/stepsm
      vebcfrow(i,l)=((stepsm-1.)*vebcfrow(i,l)+vebcfrol(i,l))/stepsm
      ocldfrow(i,l)=((stepsm-1.)*ocldfrow(i,l)+ocldfrol(i,l))/stepsm
      reocfrow(i,l)=((stepsm-1.)*reocfrow(i,l)+reocfrol(i,l))/stepsm
      veocfrow(i,l)=((stepsm-1.)*veocfrow(i,l)+veocfrol(i,l))/stepsm
      zcdnfrow(i,l)=((stepsm-1.)*zcdnfrow(i,l)+zcdnfrol(i,l))/stepsm
      bcicfrow(i,l)=((stepsm-1.)*bcicfrow(i,l)+bcicfrol(i,l))/stepsm
    end do
  end do ! loop 250
  !
  return
end
