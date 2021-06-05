subroutine phsil6 (gtrow,  gtrol,  gtrom, &
                         sicrow, sicrol, sicrom, &
                         sicnrow,sicnrol,sicnrom, &
                         maskrow,  gcrow,dsicrow, &
                         ilg,il1,il2,delt,gmt,iday,mday,sicn_crt)
  !
  !     * apr 23/10 - m.lazare. new version for gcm15i:
  !     *                       - set gtrow=gtrol when end interpolation
  !     *                         target date is reached, for transition
  !     *                         from seaice to water, to avoid roundoff
  !     *                         error.
  !     * apr 02/08 - m.lazare. revised (cosmetic) version phsil5
  !     *                       for gcm15f/g/h:
  !     *                       - initialize dsicrow to zero !
  !     * jun 15/06 - m.lazare. previous version phsil5 for gcm15f:
  !     *                       - "ZERO","ONE" data constants added and
  !     *                         used in calls to intrinsics.
  !     * nov 01/04 - m.lazare. pevious version phsil4 up to and incl gcm15e.
  !     *                       -  cosmetic change: force sicn=0. over land.
  !     * jun 10/03 - mlazare.  change 1,lon to il1,il2 (passed in).
  !     * mar 17/99 - m.lazare. previous version phsil3.
  !
  !     * gtrow  = ground temperature    for previous timestep.
  !     * gtrol  = ground temperature    at next physics time.
  !     * gtrom  = ground temperature    at previous physics time.
  !     * sicrow = sea-ice mass          for previous timestep.
  !     * sicrol = sea-ice mass          at next physics time.
  !     * sicrom = sea-ice mass          at previous physics time.
  !     * sicnrow= sea-ice concentration for previous timestep.
  !     * sicnrol= sea-ice concentration at next physics time.
  !     * sicnrom= sea-ice concentration at previous physics time.
  !     * maskrow= land mask (invariant; -1=land, 0 otherwise).
  !     * gcrow  = ground cover (-1.,0,+1.).
  !     * dsicrow= change in sea-ice mass over timestep, to be
  !     *          used in calculation of energy balance at
  !     *          bottom of sea-ice in routine oifpst3.
  !
  !     * ilg    = size of longitude slice.
  !     * il1    = start of longitude slice.
  !     * il2    = end of longitude slice.
  !     * delt   = model timestep in seconds.
  !     * gmt    = number of seconds in current day.
  !     * iday   = current julian day.
  !     * day    = current time (iday plus time of day).
  !     * mday   = date of next      mid-month physics.
  !     * mdaym  = date of previous  mid-month physics.
  !     * sicn_crt=threshold of sea-ice fraction above which point is
  !     *          considered to be ice-covered.
  !
  implicit none
  real :: conf
  real :: coni
  real :: cpack
  real :: csno
  real :: day
  real :: days
  real, intent(in) :: delt !<
  real :: deni
  real :: dfsic
  real :: dt1
  real :: dt2
  real :: dt3
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real :: gtfsw
  integer :: i
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: m
  integer, intent(in) :: mday  !< Julian calendar day of next mid-month \f$[day]\f$
  integer :: mdaym
  integer :: mm1
  integer :: n
  real :: one
  real :: rkhi
  real :: sbc
  real :: sic_min
  real, intent(in) :: sicn_crt
  real :: sicold
  real :: snomax
  real :: zero

  real, intent(inout)     :: gtrow(ilg) !<
  real, intent(in)     :: gtrol(ilg) !<
  real, intent(in)     :: gtrom(ilg) !<
  real, intent(inout)    :: sicrow(ilg) !<
  real, intent(in)    :: sicrol(ilg) !<
  real, intent(in)    :: sicrom(ilg) !<
  real, intent(inout)   :: sicnrow(ilg) !<
  real, intent(in)   :: sicnrol(ilg) !<
  real, intent(in)   :: sicnrom(ilg) !<
  real, intent(in)   :: maskrow(ilg) !<
  real, intent(inout)   :: gcrow(ilg) !<
  real, intent(inout)   :: dsicrow(ilg) !<
  !
  integer, dimension(12) :: mmd !<
  !
  common /param3/ csno,   cpack, gtfsw,  rkhi, sbc,  snomax
  common /param5/ coni,   deni,  sic_min,dfsic,conf
  !
  data  mmd/ 16, 46, 75,106,136,167,197,228,259,289,320,350/
  data zero,one / 0., 1. /
  !--------------------------------------------------------------------
  m=0
  do n=1,12
    if (mday==mmd(n))m=n
  end do ! loop 150
  if (m==0)call xit('PHSIL6',-1)
  mm1=m-1
  if (mm1==0)mm1=12
  mdaym=mmd(mm1)
  !
  !     * compute the time differences.
  !
  day=real(iday)+(gmt+delt)/86400.0
  dt1=day-real(mdaym)
  dt2=real(mday)-day
  dt3=real(mday-mdaym)
  if (dt1<0.0)dt1=dt1+365.0
  if (dt2<0.0)dt2=dt2+365.0
  if (dt3<0.0)dt3=dt3+365.0
  !
  do i=il1,il2
    !
    !     * case 1: over land (note: force sea-ice concentrations to zero)
    !
    if (maskrow(i)<-0.5) then
      gcrow(i)=-1.0
      sicnrow(i)=0.
      dsicrow(i)=0.
    else
      !
      !     * case 2: over ocean/ice.
      !
      !     * interpolate sicn to present time and insure a smooth transition
      !
      dsicrow(i)=0.
      sicnrow(i)=sicnrom(i)+(sicnrol(i)-sicnrom(i))*dt1/dt3
      sicnrow(i)=max (zero , min(sicnrow(i),one) )
      !
      !     * determine gc according to sicn > = < sicn_crt, and then
      !     * interpolate gt and sic
      !
      !     * case 2.a: sicn > sicn_crt
      !
      if (sicnrow(i)>sicn_crt) then
        gcrow(i)=1.0
        sicold=sicrow(i)
        !
        !     * case 2.a.1: continuous ice
        !
        if (sicnrom(i)>sicn_crt.and.sicnrol(i)>sicn_crt) then
          sicrow(i)=sicrom(i)+(sicrol(i)-sicrom(i))*dt1/dt3
          !
          !     * case 2.a.2: transition from water to ice
          !
        else if (sicnrom(i)<=sicn_crt.and.sicnrol(i)>sicn_crt) then
          days=dt3*(sicnrol(i)-sicn_crt)/(sicnrol(i)-sicnrom(i))
          sicrow(i)=sicrol(i)+dt2*(sic_min-sicrol(i))/days
          !
          !     * case 2.a.3: transition from ice to water
          !
        else if (sicnrom(i)>sicn_crt.and.sicnrol(i)<=sicn_crt) then
          days=dt3*(sicnrom(i)-sicn_crt)/(sicnrom(i)-sicnrol(i))
          sicrow(i)=sicrom(i)+dt1*(sic_min-sicrom(i))/days
        end if
        sicrow(i)=max(sicrow(i),sic_min)
        dsicrow(i)=sicrow(i)-sicold

      else
        !
        !     * case 2.b: sicn = < sicn_crt
        !
        gcrow(i)=0.0
        !
        !     * case 2.b.1: continuous water
        !
        if (sicnrom(i)<=sicn_crt.and.sicnrol(i)<=sicn_crt) then
          gtrow(i)=gtrom(i)+(gtrol(i)-gtrom(i))*dt1/dt3
          !
          !     * case 2.b.2: transition from ice to water
          !
        else if (sicnrom(i)>sicn_crt.and.sicnrol(i)<=sicn_crt) then
          days=dt3-dt3*(sicnrom(i)-sicn_crt)/(sicnrom(i)-sicnrol(i))
          if (dt2==0.) then
            gtrow(i)=gtrol(i)
          else
            gtrow(i)=gtrol(i)+dt2*(gtfsw-gtrol(i))/days
          end if
          !
          !     * case 2.b.3: transition from water to ice
          !
        else if (sicnrom(i)<=sicn_crt.and.sicnrol(i)>sicn_crt) then
          days=dt3-dt3*(sicnrol(i)-sicn_crt)/(sicnrol(i)-sicnrom(i))
          gtrow(i)=gtrom(i)+dt1*(gtfsw-gtrom(i))/days
        end if
        gtrow(i)=max(gtrow(i),gtfsw)
      end if
    end if
  end do ! loop 210
  !
  return
end
