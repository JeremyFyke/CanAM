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
  implicit none
  real :: day
  real :: daysm
  real :: delt
  real :: fmday
  real :: gmt
  integer :: i
  integer :: iday
  integer :: il1
  integer :: il2
  integer :: ilev
  integer :: ilg
  integer :: istepsm
  integer :: l
  integer :: mday
  real :: stepsm
  !
  !     * single-level fields.
  !
  real, dimension(ilg) :: bcdpfrow !<
  real, dimension(ilg) :: bcdpfrol !<
  !
  !     * multi-level fields.
  !
  real, dimension(ilg,ilev) :: amldfrow !<
  real, dimension(ilg,ilev) :: amldfrol !<
  real, dimension(ilg,ilev) :: reamfrow !<
  real, dimension(ilg,ilev) :: reamfrol !<
  real, dimension(ilg,ilev) :: veamfrow !<
  real, dimension(ilg,ilev) :: veamfrol !<
  real, dimension(ilg,ilev) :: fr1frow !<
  real, dimension(ilg,ilev) :: fr1frol !<
  real, dimension(ilg,ilev) :: fr2frow !<
  real, dimension(ilg,ilev) :: fr2frol !<
  real, dimension(ilg,ilev) :: ssldfrow !<
  real, dimension(ilg,ilev) :: ssldfrol !<
  real, dimension(ilg,ilev) :: ressfrow !<
  real, dimension(ilg,ilev) :: ressfrol !<
  real, dimension(ilg,ilev) :: vessfrow !<
  real, dimension(ilg,ilev) :: vessfrol !<
  real, dimension(ilg,ilev) :: dsldfrow !<
  real, dimension(ilg,ilev) :: dsldfrol !<
  real, dimension(ilg,ilev) :: redsfrow !<
  real, dimension(ilg,ilev) :: redsfrol !<
  real, dimension(ilg,ilev) :: vedsfrow !<
  real, dimension(ilg,ilev) :: vedsfrol !<
  real, dimension(ilg,ilev) :: bcldfrow !<
  real, dimension(ilg,ilev) :: bcldfrol !<
  real, dimension(ilg,ilev) :: rebcfrow !<
  real, dimension(ilg,ilev) :: rebcfrol !<
  real, dimension(ilg,ilev) :: vebcfrow !<
  real, dimension(ilg,ilev) :: vebcfrol !<
  real, dimension(ilg,ilev) :: ocldfrow !<
  real, dimension(ilg,ilev) :: ocldfrol !<
  real, dimension(ilg,ilev) :: reocfrow !<
  real, dimension(ilg,ilev) :: reocfrol !<
  real, dimension(ilg,ilev) :: veocfrow !<
  real, dimension(ilg,ilev) :: veocfrol !<
  real, dimension(ilg,ilev) :: zcdnfrow !<
  real, dimension(ilg,ilev) :: zcdnfrol !<
  real, dimension(ilg,ilev) :: bcicfrow !<
  real, dimension(ilg,ilev) :: bcicfrol !<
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
