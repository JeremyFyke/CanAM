!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine phsil7 (gtrow,  gtrol,  gtrom, &
                         sicrow, sicrol, sicrom, &
                         sicnrow,sicnrol,sicnrom, &
                         maskrow,  gcrow,dsicrow, &
                         ilg,il1,il2,delt,gmt,iday,mday,sicn_crt)
  !
  !     * mar 03/17 - s.kharin. new version for gcm19 onward:
  !     *                       - simplified to remove previous tracking
  !     *                         of sicn intersecting sicn_crt to
  !     *                         ensure consistencies in fields when
  !     *                         ground cover changes (no such
  !     *                         criteria in new model version).
  !     *                       - restrict sic from above when sicn<=0.15.
  !     * apr 23/10 - m.lazare. previous version phsil7 for gcm15i->gcm18:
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

  real, intent(out), dimension(ilg) :: gtrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gtrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gtrom !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sicrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sicrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sicrom !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sicnrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sicnrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sicnrom !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: maskrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: gcrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dsicrow !< Variable description\f$[units]\f$

  integer, intent(in) :: ilg
  integer, intent(in) :: il1
  integer, intent(in) :: il2
  integer, intent(in) :: iday
  
  real, intent(in) :: delt
  real, intent(in) :: gmt
  real, intent(in) :: mday
  real, intent(in) :: sicn_crt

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
  integer, dimension(12) :: mmd !<

  integer :: m, n, mm1, mdaym
  real :: day, dt1, dt2, dt3, i, sicold

  ! Common block declarations
  real :: csno,   cpack, gtfsw,  rkhi, sbc,  snomax
  real :: coni,   deni,  sic_min,dfsic,conf
  real :: zero, one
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
  if (m==0)call xit('PHSIL7',-1)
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
      if (sicnrow(i)>sicn_crt) then
        gcrow(i)=1.0
      else
        gcrow(i)=0.0
      end if
      !
      !       * interpolated sst
      !
      gtrow(i)=gtrom(i)+(gtrol(i)-gtrom(i))*dt1/dt3
      !
      !       * clip at freezing point
      !
      gtrow(i)=max(gtrow(i),gtfsw)
      !
      !       * interpolated sicn
      !
      sicnrow(i)=sicnrom(i)+(sicnrol(i)-sicnrom(i))*dt1/dt3
      !
      !       * clip at (0...1)
      !
      sicnrow(i)=max(zero,min(sicnrow(i),one))
      !
      !       * interpolated sic
      !
      sicold=sicrow(i)
      sicrow(i)=sicrom(i)+(sicrol(i)-sicrom(i))*dt1/dt3
      if (sicnrow(i)>0.15) then
        !
        !       * restrict from below when sicn>0.15
        !
        sicrow(i)=max(sicrow(i),sic_min)
      else
        !
        !       * restrict from above when sicn<=0.15
        !
        sicrow(i)=(sic_min/0.15)*sicnrow(i)
      end if
      dsicrow(i)=sicrow(i)-sicold
    end if
  end do ! loop 210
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
