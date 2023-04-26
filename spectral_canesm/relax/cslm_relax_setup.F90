!> \file
!> \brief Routine to selectively nudge, or bias correct, cslm lake temperature and lake ice
!!
!! @author John Scinocca
!
subroutine cslm_relax_setup(tref_in, iref_in, sbc_in, kount, work_io, relax_lake)

  use times_mod, only : delt
  use psizes_19, only : ip0j, ngll, lonsl, nlat, ilat
  use compak,    only : tref_pak, ifracref_pak, laksbc_pak, amsk_pak, &
                        llakpak, hlakpak, blakpak
  use comopen,   only : iorelax_cslm_amsk, iorelax_cslm_iref, &
                        iorelax_cslm_sbc, iorelax_cslm_tref,iorelax_cslm_param
  use relax_cslm_param_defs, only : iperiod_lake_cor, lake_ref_year, lake_param, &
                                    kchunk, kount_re => cslm_kount_re, &
                                    ind1 => ind1_cslm, ind2 => ind2_cslm, ind3 => ind3_cslm
! iperiod_lake_cor - time in hours between lake reference data saves
! lake_ref_year - year timestamp of repeated annual cycle in lake reference data file
  implicit none

  integer, intent(in)    :: kount !< timestep number [-]
  integer, intent(in)    :: relax_lake !< Model option: 1 relaxation, 2 bias correction, 0 return
  real, intent (inout), dimension(ngll) :: work_io ! i/o work array


  real, intent(inout), dimension(ip0j,2) :: tref_in !< time end points of reference lake teperature  [K]
  real, intent(inout), dimension(ip0j,2) :: iref_in !< time end points of reference lake ice fraction [%]
  real, intent(inout), dimension(ip0j,2) :: sbc_in !< time end points of skin layer bias correction [W/m^2]

  integer :: i,j !< latitude, longitude indices
  integer :: k
  real :: wt1,wt2 !< weights for the time interpolation
  integer :: iyr,iyrk !< year
  integer :: imn,imnk !< month
  integer :: idy,idyk !< day
  integer :: ihr,ihrk !< hour
  integer :: iymdh,iymdhk !< time stamp
  integer :: iymd !< time stamp without hour
  integer :: tstamp_nohr !< time stamp with no hour
  integer :: nc4to8
  integer :: iflg

! optional read of lake parameters
  if(lake_param == 1) then
     call getggbx(hlakpak,nc4to8("LDPT"), &
          -iorelax_cslm_param,lonsl+1,nlat,-1,-1,work_io)
     call getggbx(llakpak,nc4to8("LLAK"), &
          -iorelax_cslm_param,lonsl+1,nlat,-1,-1,work_io)
     call getggbx(blakpak,nc4to8("BLAK"), &
          -iorelax_cslm_param,lonsl+1,nlat,-1,-1,work_io)
  elseif(lake_param == 2) then
     call getggbx(llakpak,nc4to8("LLAK"), &
          -iorelax_cslm_param,lonsl+1,nlat,-1,-1,work_io)
  endif

! check if lake nudging/bc active
  if(relax_lake == 0) return

! nudging should only be applied when model started from a restart not initialization
! check for initialization run
  if (kount == 0) then
     write(6,*) "kount = 0"
     write(6,*) "relaxation/bc may only be applied when kount /=0"
     stop
  end if

  if (ind1 == 0) then
     iflg=1
  else
     iflg=0
  end if

! Assumptions:
!   - upon model restart, ind1 needs to be set to zero in the calling program.
!   - when restarting, the model begins at 00Z
!   - lake reference data and bias correction data are daily centered on 12Z
  if(ind1 == 0) then ! model has just been restarted
     kchunk=iperiod_lake_cor*3600/nint(delt) ! initilize value of chunk size for lake relaxation after restart
     kount_re=kount-kchunk/2 ! set kounr_re to previous 12Z kount value
     ind1=1 ! set initial values of ref/bc time boundary values (for time interpolation,
     ind2=2 ! value at ind1 always preceeds value at ind2)
     call tstamp(kount_re,delt,iyr,imn,idy,ihr,iymdh) ! get timestamp of boundary prior to current kount (eg Dec 31 12Z)
     tstamp_nohr=lake_ref_year*10000+imn*100+idy ! time stamp absent hour information
     if(relax_lake == 1) then ! read in reference temp and ice info for relaxation
        call getggbx(tref_in(1,ind1),nc4to8("ARCT"), &
             iorelax_cslm_tref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
        call getggbx(iref_in(1,ind1),nc4to8("ICON"), &
             iorelax_cslm_iref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
        call getggbx(amsk_pak,nc4to8("AMSK"), &
             iorelax_cslm_amsk,lonsl+1,nlat,-1,-1,work_io)
     else ! read in bias-correction temp and ice tendency info reference temp and ice info
        tstamp_nohr=100*tstamp_nohr+24
        call getggbx(sbc_in(1,ind1),nc4to8("LSBC"), &
             iorelax_cslm_sbc,lonsl+1,nlat,tstamp_nohr,-1,work_io)
     endif
     ! the above reads are always guaranteed to find values in the
     ! sequential file as this is the first read after opening the file
     ! the units must be rewound in case current kount_re and next kount_re cross the cyclic year boundary
     ! this would occur for instance on starting the model on Jan 1 00Z, which is the usual case
     if(relax_lake == 1) then
        rewind iorelax_cslm_tref ! rewind in case first read was at end of file
        rewind iorelax_cslm_iref
     else
        rewind iorelax_cslm_sbc
     endif
     kount_re=kount_re+kchunk ! set up kount_re second boundary value after startup
     call tstamp(kount_re,delt,iyr,imn,idy,ihr,iymdh) ! get timestamp of kount_re (eg Jan 1 12Z)
     tstamp_nohr=lake_ref_year*10000+imn*100+idy ! time stamp absent hour information
     if(relax_lake == 1) then ! read in reference temp and ice info
        call getggbx(tref_in(1,ind2),nc4to8("ARCT"), &
             iorelax_cslm_tref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
        call getggbx(iref_in(1,ind2),nc4to8("ICON"), &
             iorelax_cslm_iref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
     else ! read in bias-correction temp and ice tendency info reference temp and ice info
        tstamp_nohr=100*tstamp_nohr+24
        call getggbx(sbc_in(1,ind2),nc4to8("LSBC"), &
             iorelax_cslm_sbc,lonsl+1,nlat,tstamp_nohr,-1,work_io)
     endif
  else
! this is the conditional section that will be seem most often (ie at every timestep after restarting)
     if(kount == kount_re) then ! check to see if this is the kount where a new set of
                                ! reference/bc bounds needs to be read in
        ind3=ind1 ! permute indices prior to read
        ind1=ind2
        ind2=ind3
        kount_re=kount_re+kchunk ! set up next kount_re for reading in data
        call tstamp(kount_re,delt,iyr,imn,idy,ihr,iymdh) ! get timestamp for next kount_re
        call tstamp(kount,delt,iyrk,imnk,idyk,ihrk,iymdhk) ! get timestamp for current kount
                                                            ! to see if cyclic year boundary is crossed
        if(imn == 1 .and. imnk == 12) then ! if next value required across year boundary rewind the files
           if(relax_lake == 1) then
              rewind iorelax_cslm_tref ! rewind in case first read was at end of file
              rewind iorelax_cslm_iref
           else
              rewind iorelax_cslm_sbc
           endif
        endif
        tstamp_nohr=lake_ref_year*10000+imn*100+idy ! time stamp absent hour information
        if(relax_lake == 1) then ! read in reference temp and ice info
           call getggbx(tref_in(1,ind2),nc4to8("ARCT"), &
                iorelax_cslm_tref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
           call getggbx(iref_in(1,ind2),nc4to8("ICON"), &
                iorelax_cslm_iref,lonsl+1,nlat,tstamp_nohr,-1,work_io)
        else ! read in bias-correction temp and ice tendency info reference temp and ice info
           tstamp_nohr=100*tstamp_nohr+24
           call getggbx(sbc_in(1,ind2),nc4to8("LSBC"), &
                iorelax_cslm_sbc,lonsl+1,nlat,tstamp_nohr,-1,work_io)
        endif
     endif
  endif
! perform time interpolation of the reference/bc data down to the current timestep
  wt1=float(kount_re-kount)/float(kchunk)
  wt2=1.-wt1
  if(relax_lake == 1) then
     do i=1,lonsl*ilat
        tref_pak(i)=wt1*tref_in(i,ind1)+wt2*tref_in(i,ind2)
        ifracref_pak(i)=wt1*iref_in(i,ind1)+wt2*iref_in(i,ind2)
     enddo
  else
     do i=1,lonsl*ilat
        laksbc_pak(i)=wt1*sbc_in(i,ind1)+wt2*sbc_in(i,ind2)
     enddo
  endif

  return
end subroutine cslm_relax_setup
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
