!> \file relax_init.F90
!> \brief Spectral, ocean, and land nudging (initialization, read, time-stepping, and tendencies output) routines.
!!
!! @author Routine author name(s)
!
 module agcm_relax
  use relax_parm_defs
  implicit none

  contains

  subroutine relax_init(mynode, sg, sh, fgprof_c, fgprof_p, fhprof_t, fhprof_e, &
                        truncf_c, truncf_es, truncf_p, truncf_ps, truncf_t, &
                        tnd_tg1, tnd_wg1)
   use times_mod, only : delt, kstart
   use psizes_19, only : ilev, levs, ip0j, lm, la, latotal, lmtotal
   use io_labels, only : lsrtotal
   implicit none

   integer,               intent(in)  :: mynode
   real, dimension(ilev), intent(in)  :: sg
   real, dimension(ilev), intent(in)  :: sh
   real, dimension(ilev), intent(out) :: fgprof_p !<
   real, dimension(ilev), intent(out) :: fgprof_c !<
   real, dimension(ilev), intent(out) :: fhprof_t !<
   real, dimension(levs), intent(out) :: fhprof_e !<
   real, dimension(ip0j), intent(out) :: tnd_tg1 !<
   real, dimension(ip0j), intent(out) :: tnd_wg1 !<
   complex, dimension(la), intent(out) :: truncf_p(la) !<
   complex, dimension(la), intent(out) :: truncf_c(la) !<
   complex, dimension(la), intent(out) :: truncf_t(la) !<
   complex, dimension(la), intent(out) :: truncf_es(la) !<
   complex, dimension(la), intent(out) :: truncf_ps(la) !<

   complex :: tfwrk(latotal) !<
   integer :: l
!
!  spectral nudging
!
   irx1=1
   irx2=2
!
!  * taui - inverse timescale of nudging in seconds.
!
   taui_p=1./(tauh_p*3600.)
   taui_c=1./(tauh_c*3600.)
   taui_t=1./(tauh_t*3600.)
   taui_es=1./(tauh_es*3600.)
   taui_ps=1./(tauh_ps*3600.)
!
!  * derived quantities:
!
! kchunk - number of time steps in relax segment (iperiod_spc hrs)
! set starting values
   kchunk=iperiod_spc*3600/nint(delt)
   rkchunk=float(kchunk)
   kount_rs=kstart
   kount_re=kstart+kchunk
   if (mynode==0)print *,'kchunk=',kchunk
   if (mynode==0)print *,'kount_rs=',kount_rs
   if (mynode==0)print *,'kount_re=',kount_re

   if (sgdampt_p==1.0) then
     sghalft_p=1.e12
   else
     sghalft_p=(sgfullt_p-sgtop)/sqrt(-log(sgdampt_p)) ! gaussian half width
   end if
   if (sgdampt_c==1.0) then
     sghalft_c=1.e12
   else
     sghalft_c=(sgfullt_c-sgtop)/sqrt(-log(sgdampt_c)) ! gaussian half width
   end if
   if (shdampt_t==1.0) then
     shhalft_t=1.e12
   else
     shhalft_t=(shfullt_t-shtop)/sqrt(-log(shdampt_t)) ! gaussian half width
   end if
   if (shdampt_e==1.0) then
     shhalft_e=1.e12
   else
     shhalft_e=(shfullt_e-shtop)/sqrt(-log(shdampt_e)) ! gaussian half width
   end if

   if (sgdampb_p==1.0) then
     sghalfb_p=1.e12
   else
     sghalfb_p=(sgfullb_p-sgbot)/sqrt(-log(sgdampb_p)) ! gaussian half width
   end if
   if (sgdampb_c==1.0) then
     sghalfb_c=1.e12
   else
     sghalfb_c=(sgfullb_c-sgbot)/sqrt(-log(sgdampb_c)) ! gaussian half width
   end if
   if (shdampb_t==1.0) then
     shhalfb_t=1.e12
   else
     shhalfb_t=(shfullb_t-shbot)/sqrt(-log(shdampb_t)) ! gaussian half width
   end if
   if (shdampb_e==1.0) then
     shhalfb_e=1.e12
   else
     shhalfb_e=(shfullb_e-shbot)/sqrt(-log(shdampb_e)) ! gaussian half width
   end if

   if (ivfp==1) then
! ccc     reduce nudging near the top
      do l=ilev,1,-1
         if (sg(l)<=sgfullt_p.and.sgdampt_p<1.0) then
            fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
         else
            fgprof_p(l)=1.
         end if
         if (sg(l)<=sgfullt_c.and.sgdampt_c<1.0) then
            fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
         else
            fgprof_c(l)=1.
         end if
         if (sh(l)<=shfullt_t.and.shdampt_t<1.0) then
            fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
         else
            fhprof_t(l)=1.
         end if
      end do
      do l=levs,1,-1
         if (sh(l)<=shfullt_e.and.shdampt_e<1.0) then
            fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
         else
            fhprof_e(l)=1.
         end if
      end do
   else if (ivfp==2) then
! ccc     reduce nudging near the surface
      do l=ilev,1,-1
         if (sg(l)>=sgfullb_p.and.sgdampb_p<1.0) then
            fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
         else
            fgprof_p(l)=1.
         end if
         if (sg(l)>=sgfullb_c.and.sgdampb_c<1.0) then
            fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
         else
            fgprof_c(l)=1.
         end if
         if (sh(l)>=shfullb_t.and.shdampb_t<1.0) then
            fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
         else
            fhprof_t(l)=1.
         end if
      end do
      do l=levs,1,-1
         if (sh(l)>=shfullb_e.and.shdampb_e<1.0) then
            fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
         else
            fhprof_e(l)=1.
         end if
      end do
   else if (ivfp==3) then
! ccc     reduce nudging near the top and near surface
      do l=ilev,1,-1
         if (sg(l)<=sgfullt_p.and.sgdampt_p<1.0) then
            fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
         else if (sg(l)>=sgfullb_p.and.sgdampb_p<1.0) then
            fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
         else
            fgprof_p(l)=1.
         end if
         if (sg(l)<=sgfullt_c.and.sgdampt_c<1.0) then
            fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
         else if (sg(l)>=sgfullb_c.and.sgdampb_c<1.0) then
            fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
         else
            fgprof_c(l)=1.
         end if
         if (sh(l)<=shfullt_t.and.shdampt_t<1.0) then
            fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
         else if (sh(l)>=shfullb_t.and.shdampb_t<1.0) then
            fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
         else
            fhprof_t(l)=1.
         end if
      end do
      do l=levs,1,-1
         if (sh(l)<=shfullt_e.and.shdampt_e<1.0) then
            fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
         else if (sh(l)>=shfullb_e.and.shdampb_e<1.0) then
            fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
         else
            fhprof_e(l)=1.
         end if
      end do
   else
! ccc     use full nudging at all levels
      do l=ilev,1,-1
         fgprof_p(l)=1.0
         fgprof_c(l)=1.0
         fhprof_t(l)=1.0
      end do
      do l=levs,1,-1
         fhprof_e(l)=1.0
      end do
   end if
!
!     * ocean nudging
!
   taui_sst=1./(tauh_sst*3600.)
   taui_sic=1./(tauh_sic*3600.)
   taui_edge=1./(tauh_edge*3600.)

   irx1_ocn=1
   irx2_ocn=2
!
! kchunk - number of time steps in relax segment
! set starting values
   kchunk_ocn=iperiod_ocn*3600/nint(delt)
   rkchunk_ocn=float(kchunk_ocn)
   kount_rs_ocn=kstart
   kount_re_ocn=kstart+kchunk_ocn

   irx1_ocn_clm=1
   irx2_ocn_clm=2
!
! kchunk - number of time steps in relax segment
! set starting values
   kchunk_ocn_clm=iperiod_ocn_clm*3600/nint(delt)
   rkchunk_ocn_clm=float(kchunk_ocn_clm)
   kount_rs_ocn_clm=kstart
   kount_re_ocn_clm=kstart+kchunk_ocn_clm
   if (mynode==0)print *,'kount_rs_ocn_clm=',kount_rs_ocn_clm
   if (mynode==0)print *,'kount_re_ocn_clm=',kount_re_ocn_clm

!     land nudging

   taui_tg1=1./(tauh_tg1*3600.)
   taui_wg1=1./(tauh_wg1*3600.)

   irx1_lnd=1
   irx2_lnd=2
!
! kchunk - number of time steps in relax segment
! set starting values
   kchunk_lnd=iperiod_lnd*3600/nint(delt)
   rkchunk_lnd=float(kchunk_lnd)
   kount_rs_lnd=kstart
   kount_re_lnd=kstart+kchunk_lnd
   if (mynode==0)print *,'kchunk_lnd=',kchunk_lnd
   if (mynode==0)print *,'kount_rs_lnd=',kount_rs_lnd
   if (mynode==0)print *,'kount_re_lnd=',kount_re_lnd

   irx1_lnd_clm=1
   irx2_lnd_clm=2
!
! kchunk - number of time steps in relax segment
! set starting values
   kchunk_lnd_clm=iperiod_lnd_clm*3600/nint(delt)
   rkchunk_lnd_clm=float(kchunk_lnd_clm)
   kount_rs_lnd_clm=kstart
   kount_re_lnd_clm=kstart+kchunk_lnd_clm
   if (mynode==0)print *,'kchunk_lnd_clm=',kchunk_lnd_clm
   if (mynode==0)print *,'kount_rs_lnd_clm=',kount_rs_lnd_clm
   if (mynode==0)print *,'kount_re_lnd_clm=',kount_re_lnd_clm
!
!  irelax_kount - (1/0) time stamp on forcing data
!                  1 - kount value with offset kount_offset
!                      (perfect model experiments)
!                  0 - iymdh value
   irelax_kount_lnd_clm=0
   kount_offset_lnd_clm=365*86400/nint(delt)

   ! Land nudging initializations
   tnd_tg1 = 0.  ! initialize tg1
   tnd_wg1 = 0.  ! initialize wg1

!
! * pre-calculation for relaxation.
!
   call truncfilt(truncf_p,  tfwrk, lm, la, latotal, lmtotal, lsrtotal, ntrunc_p)
   call truncfilt(truncf_c,  tfwrk, lm, la, latotal, lmtotal, lsrtotal, ntrunc_c)
   call truncfilt(truncf_t,  tfwrk, lm, la, latotal, lmtotal, lsrtotal, ntrunc_t)
   call truncfilt(truncf_es, tfwrk, lm, la, latotal, lmtotal, lsrtotal, ntrunc_es)
   call truncfilt(truncf_ps, tfwrk, lm, la, latotal, lmtotal, lsrtotal, ntrunc_ps)

   return
  end subroutine relax_init

  subroutine relax_input(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                         anc_c, anc_es, anc_p, anc_ps, anc_t, &
                         tnc_sbeg, tnc_sbei, tnc_sbes,        &
                         tnc_tbeg, tnc_tbei, tnc_tbes, rec_tg1, rec_wg1, &
                         ref_sic, ref_sicn, ref_sst, ref_tg1, ref_wg1,   &
                         mynode, gll)
   use times_mod, only : delt, kstart
   use psizes_19, only : ilev, levs, ip0j, la, ngll
   implicit none

   integer,                       intent(in)    :: mynode
   complex, dimension(la,ilev,2), intent(inout) :: anl_p !<
   complex, dimension(la,ilev,2), intent(inout) :: anl_c !<
   complex, dimension(la,ilev,2), intent(inout) :: anl_t !<
   complex, dimension(la,levs,2), intent(inout) :: anl_es !<
   complex, dimension(la,2),      intent(inout) :: anl_ps !<
  !     * climatological :: spectral tendencies (empirical corrections)
   complex, dimension(la,ilev,2), intent(inout) :: anc_p !<
   complex, dimension(la,ilev,2), intent(inout) :: anc_c !<
   complex, dimension(la,ilev,2), intent(inout) :: anc_t !<
   complex, dimension(la,levs,2), intent(inout) :: anc_es !<
   complex, dimension(la,2),      intent(inout) :: anc_ps !<
   real, dimension(ip0j, 2),      intent(inout) :: ref_sst  !<
   real, dimension(ip0j, 2),      intent(inout) :: ref_sicn !<
   real, dimension(ip0j, 2),      intent(inout) :: ref_sic  !<
   real, dimension(ip0j),         intent(inout) :: tnc_tbeg  !<
   real, dimension(ip0j),         intent(inout) :: tnc_tbei !<
   real, dimension(ip0j),         intent(inout) :: tnc_tbes  !<
   real, dimension(ip0j),         intent(inout) :: tnc_sbeg  !<
   real, dimension(ip0j),         intent(inout) :: tnc_sbei !<
   real, dimension(ip0j),         intent(inout) :: tnc_sbes  !<
   real, dimension(ip0j, 2),      intent(inout) :: ref_tg1  !<
   real, dimension(ip0j, 2),      intent(inout) :: ref_wg1 !<
   real, dimension(ip0j, 2),      intent(inout) :: rec_tg1  !<
   real, dimension(ip0j, 2),      intent(inout) :: rec_wg1 !<
   real, dimension(ngll),         intent(in)    :: gll !< Variable description\f$[units]\f$

   call relax_dyn_read(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                       anc_c, anc_es, anc_p, anc_ps, anc_t, &
                       irx1, kount_rs, iymdh0_spc, iymdh0_spc_clm, gll, mynode)

   call relax_dyn_read(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                       anc_c, anc_es, anc_p, anc_ps, anc_t, &
                       irx2, kount_re, iymdh0_spc, iymdh0_spc_clm, gll, mynode)

!  read first time step (ocean)
   call relax_ocn_read(ref_sic, ref_sicn, ref_sst,  &
                       irx1_ocn, kount_rs_ocn, gll, mynode, '1')

!  read second time step (ocean)
   call relax_ocn_read(ref_sic, ref_sicn, ref_sst,  &
                       irx2_ocn, kount_re_ocn, gll, mynode, '2')

!  read first time step (ocean b-c)
   call relax_ocn_clm_read(tnc_sbeg, tnc_sbei, tnc_sbes,  &
                           tnc_tbeg, tnc_tbei, tnc_tbes,  &
                           kount_rs_ocn_clm, gll, mynode)

!  read first time step (land)
   call relax_lnd_read(ref_tg1, ref_wg1, irx1_lnd, kount_rs_lnd, gll, mynode, '1')

!  read second time step (land)
   call relax_lnd_read(ref_tg1, ref_wg1, irx2_lnd, kount_re_lnd, gll, mynode, '2')

!  read first time step (land b-c)
   call relax_lnd_clm_read(rec_tg1, rec_wg1, irx1_lnd_clm, kount_rs_lnd_clm, &
                           gll, mynode, '1')

!  read second time step (land b-c)
   call relax_lnd_clm_read(rec_tg1, rec_wg1, irx2_lnd_clm, kount_re_lnd_clm, &
                           gll, mynode, '2')

   return
  end subroutine relax_input

  subroutine relax_dyn_read(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                            anc_c, anc_es, anc_p, anc_ps, anc_t, &
                            irx, kount_r, iymdh, iymdh_clm, gll, mynode)
!   use relax_parm_defs, only : relax_spc, relax_spc_bc, iyr0, imn0, idy0, ihr0
   use comopen,   only : iorelax_spc, iorelax_tspc
   use io_labels, only : lsrtotal
   use times_mod, only : delt
   use psizes_19, only : ilev, levs, la, latotal, lm, lmtotal, ngll
   implicit none

   integer, intent(in)    :: irx
   integer, intent(in)    :: kount_r
   integer, intent(inout) :: iymdh
   integer, intent(inout) :: iymdh_clm
   integer, intent(in)    :: mynode

  !     * reanalysis data.
   complex, dimension(la,ilev,2), intent(inout) :: anl_p !<
   complex, dimension(la,ilev,2), intent(inout) :: anl_c !<
   complex, dimension(la,ilev,2), intent(inout) :: anl_t !<
   complex, dimension(la,levs,2), intent(inout) :: anl_es !<
   complex, dimension(la,2),      intent(inout) :: anl_ps !<
  !     * climatological :: spectral tendencies (empirical corrections)
   complex, dimension(la,ilev,2), intent(inout) :: anc_p !<
   complex, dimension(la,ilev,2), intent(inout) :: anc_c !<
   complex, dimension(la,ilev,2), intent(inout) :: anc_t !<
   complex, dimension(la,levs,2), intent(inout) :: anc_es !<
   complex, dimension(la,2),      intent(inout) :: anc_ps !<
   real,    dimension(ngll),      intent(in)    :: gll !< Variable description\f$[units]\f$

   integer :: l
   integer, external :: nc4to8
   logical :: ok
!
   if (mynode == 0) print *, 'kount_rs=', kount_r
   call tstamp(kount_r, delt, iyr0, imn0, idy0, ihr0, iymdh)
   if (mynode == 0) print *, 'iymdh0_spc=', iymdh

   if (relax_spc == 1) then
!     get the reanalysis data at this time.
      call getspn(iorelax_spc, anl_ps(1,irx), gll, latotal, lmtotal, &
                  la, lm, lsrtotal, nc4to8("SPEC"), iymdh, &
                  nc4to8("LNSP"), -1, ok)
      if (.not. ok)  call xit('GETANAL',-1)
      do l=1,ilev
         call getspn(iorelax_spc, anl_t(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh, &
                     nc4to8("TEMP"), -1, ok)
         if (.not. ok)  call xit('GETANAL',-2)
      end do
      do l=1,ilev
         call getspn(iorelax_spc, anl_p(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh, &
                     nc4to8("VORT"), -1, ok)
         if (.not. ok)  call xit('GETANAL',-3)
         call getspn(iorelax_spc, anl_c(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh, &
                     nc4to8(" DIV"), -1, ok)
         if (.not. ok)  call xit('GETANAL',-4)
      end do
      do l=1,ilev
         call getspn(iorelax_spc, anl_es(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh, &
                     nc4to8("  ES"), -1, ok)
         if (.not. ok)  call xit('GETANAL',-5)
      end do
   end if ! relax_spc

   if (relax_spc_bc == 1) then
!     get tendency climatologies at this time
      iymdh_clm = mod(iymdh, 1000000)+1971000000
      if (mynode == 0) print *, 'iymdh0_spc_clm=', iymdh_clm
      call getspn(iorelax_tspc, anc_ps(1,irx), gll, latotal, lmtotal, &
                  la, lm, lsrtotal, nc4to8("SPEC"), iymdh_clm, &
                  nc4to8("LNSP"), -1, ok)
      if (.not. ok)  call xit('GETCLIM',-1)
      do l=1,ilev
         call getspn(iorelax_tspc, anc_t(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh_clm, &
                     nc4to8("TEMP"),-1,ok)
         if (.not. ok)  call xit('GETCLIM',-2)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc, anc_p(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh_clm, &
                     nc4to8("VORT"), -1, ok)
         if (.not. ok)  call xit('GETCLIM',-3)
         call getspn(iorelax_tspc, anc_c(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh_clm, &
                     nc4to8(" DIV"), -1, ok)
         if (.not. ok)  call xit('GETCLIM',-4)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc, anc_es(1,l,irx), gll, latotal, lmtotal, &
                     la, lm, lsrtotal, nc4to8("SPEC"), iymdh_clm, &
                     nc4to8("  ES"), -1, ok)
         if (.not. ok)  call xit('GETCLIM',-5)
      end do
   end if ! relax_spc_bc

   return
  end subroutine relax_dyn_read

  subroutine relax_ocn_read(ref_sic, ref_sicn, ref_sst, irx, kount_r, gll, mynode, str)
!   use relax_parm_defs, only : relax_ocn, iyr0, imn0, idy0, ihr0,  &
!                               iymdh0_ocn, iymdh0_ocn_sic, iymdh0_ocn_sicn
   use comopen,   only : iorelax_sst, iorelax_sicn, iorelax_sic
   use times_mod, only : delt
   use psizes_19, only : lonsl, nlat, ip0j, ngll
   implicit none

   integer, intent(in)  :: irx
   integer, intent(in)  :: kount_r
   integer, intent(in)  :: mynode
   character(len=1), intent(in) :: str
  ! sst/sea-ice  ocean ref data 24hr end points
   real, dimension(ip0j, 2), intent(inout) :: ref_sst  !<
   real, dimension(ip0j, 2), intent(inout) :: ref_sicn !<
   real, dimension(ip0j, 2), intent(inout) :: ref_sic  !<
   real, dimension(ngll),    intent(in)    :: gll !< Variable description\f$[units]\f$

   integer, external :: nc4to8

   call tstamp(kount_r, delt, iyr0, imn0, idy0, ihr0, iymdh0_ocn)

   if (relax_ocn == 1) then
!  get the reference data at this time.
      if (mynode == 0) print *, 'read SST' // str, iymdh0_ocn
      call getggbx(ref_sst(1, irx), nc4to8(" SST"), &
                   -iorelax_sst, lonsl+1, nlat, iymdh0_ocn, -1, gll)
!  use 1958-1962 climatology for years before 1958 (labeled as year 1957)
      if (iyr0 < 1958) then
         iymdh0_ocn_sicn = 1957*1000000+imn0*10000+idy0*100+ihr0
      else
        iymdh0_ocn_sicn = iymdh0_ocn
      end if

      if (mynode == 0) print *, 'read SICN' // str, iymdh0_ocn_sicn
      call getggbx(ref_sicn(1, irx), nc4to8("SICN"), &
                   -iorelax_sicn, lonsl+1, nlat, iymdh0_ocn_sicn, -1, gll)
!  re-use year 1948 for earlier years
      if (iyr0 < 1948) then
         iymdh0_ocn_sic = mod(iymdh0_ocn,1000000)/100+19480000
      else
         iymdh0_ocn_sic = iymdh0_ocn/100
      end if
      if (mynode == 0) print *, 'read SIC' // str, iymdh0_ocn_sic
      call getggbx(ref_sic(1, irx), nc4to8(" SIC"), &
                   -iorelax_sic, lonsl+1, nlat, iymdh0_ocn_sic, -1, gll)
   end if ! relax_ocn

   return
  end subroutine relax_ocn_read

  subroutine relax_ocn_clm_read(tnc_sbeg, tnc_sbei, tnc_sbes,  &
                                tnc_tbeg, tnc_tbei, tnc_tbes,  &
                                kount_r, gll, mynode)
!   use relax_parm_defs, only : relax_ocn_bc, iyr0, imn0, idy0, ihr0, iymdh0_ocn_clm
   use comopen,   only : iorelax_tgrd
   use times_mod, only : delt
   use psizes_19, only : ip0j, lonsl, nlat, ngll
   implicit none

   integer, intent(in)  :: kount_r
   integer, intent(in)  :: mynode
  !     tendencies due to delta sst:
  !     tbeg - model=water, obs=water
  !     tbei - model=water, obs=ice,
  !     tbes - model=ice,   obs=water,
  !     climatological :: tendencies due to delta sst
   real, dimension(ip0j), intent(inout) :: tnc_tbeg  !<
   real, dimension(ip0j), intent(inout) :: tnc_tbei !<
   real, dimension(ip0j), intent(inout) :: tnc_tbes  !<
  !     tendencies due to delta sic:
  !     sbeg - model=ice,   obs=ice.
  !     sbei - model=water, obs=ice,
  !     sbes - model=ice,   obs=water,
  !     climatological :: tendencies due to delta sic
   real, dimension(ip0j), intent(inout) :: tnc_sbeg  !<
   real, dimension(ip0j), intent(inout) :: tnc_sbei !<
   real, dimension(ip0j), intent(inout) :: tnc_sbes  !<
   real, dimension(ngll), intent(in)    :: gll !< Variable description\f$[units]\f$

   integer, external :: nc4to8

   call tstamp(kount_r, delt, iyr0, imn0, idy0, ihr0, iymdh0_ocn_clm)
   iymdh0_ocn_clm = mod(iymdh0_ocn_clm,1000000)+1971000000
   if (mynode == 0) print *, 'iymdh0_ocn_clm1=', iymdh0_ocn_clm

   if (relax_ocn_bc == 1) then
!  read climatological :: tendencies
      if (mynode == 0) print *, 'read TBEG1', iymdh0_ocn_clm
      call getggbx(tnc_tbeg, nc4to8("TBEG"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
      call getggbx(tnc_tbei, nc4to8("TBEI"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
      call getggbx(tnc_tbes, nc4to8("TBES"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
      call getggbx(tnc_sbeg, nc4to8("SBEG"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
      call getggbx(tnc_sbei, nc4to8("SBEI"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
      call getggbx(tnc_sbes, nc4to8("SBES"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_ocn_clm, -1, gll)
   end if ! relax_ocn_bc

   return
  end subroutine relax_ocn_clm_read

  subroutine relax_lnd_read(ref_tg1, ref_wg1, irx, kount_r, gll, mynode, str)
!   use relax_parm_defs, only : relax_tg1, relax_wg1, iyr0, imn0, idy0, ihr0, iymdh0_lnd
   use comopen,   only : iorelax_tg1, iorelax_wg1
   use times_mod, only : delt
   use psizes_19, only : lonsl, nlat, ip0j, ngll
   implicit none

   integer, intent(in)  :: irx
   integer, intent(in)  :: kount_r
   integer, intent(in)  :: mynode
   character(len=1), intent(in) :: str
  ! soil  land ref data 24hr end points
   real, dimension(ip0j, 2), intent(inout) :: ref_tg1  !<
   real, dimension(ip0j, 2), intent(inout) :: ref_wg1 !<
   real, dimension(ngll),    intent(in)    :: gll !< Variable description\f$[units]\f$

   integer :: i
   integer, external :: nc4to8

   call tstamp(kount_r, delt, iyr0, imn0, idy0, ihr0, iymdh0_lnd)
   iymdh0_lnd = iyr0*10000+imn0*100+idy0
   if (mynode == 0) print *, 'iymdh0_lnd' // str // '=', iymdh0_lnd

   if (relax_tg1 == 1) then
      if (iyr0 >= 1958) then
!  soit data are available only from 1958...
         if (mynode == 0) print *, 'read SOIT', iymdh0_lnd
         call getggbx(ref_tg1(1,irx), nc4to8("SOIT"), &
                      -iorelax_tg1, lonsl+1, nlat, iymdh0_lnd, 0, gll)
      else
         if (mynode == 0) print *, 'set SOIT=1e38'
         do i=1, ip0j
            ref_tg1(i, irx) = 1e38
         end do
      end if
   end if ! relax_tg1

   if (relax_wg1 == 1) then
      if (iyr0 >= 1958) then
!  soim data are available only from 1958...
         if (mynode == 0) print *, 'read SOIM', iymdh0_lnd
         call getggbx(ref_wg1(1, irx), nc4to8("SOIM"), &
                      -iorelax_wg1, lonsl+1, nlat, iymdh0_lnd, 0, gll)
      else
         if (mynode == 0) print *, 'set SOIM=1e38'
         do i=1,ip0j
            ref_wg1(i, irx) = 1e38
         end do
      end if
   end if ! relax_wg1

   return
  end subroutine relax_lnd_read

  subroutine relax_lnd_clm_read(rec_tg1, rec_wg1, irx, kount_r, gll, mynode, str)
!   use relax_parm_defs, only : relax_tg1_bc, relax_wg1_bc, iyr0, imn0, idy0, ihr0, &
!                               iymdh0_lnd_clm
   use comopen,   only : iorelax_tgrd
   use times_mod, only : delt
   use psizes_19, only : lonsl, nlat, ip0j, ngll
   implicit none

   integer, intent(in)  :: irx
   integer, intent(in)  :: kount_r
   integer, intent(in)  :: mynode
   character(len=1), intent(in) :: str
  ! climatological :: tendency due to delta tg1 and delta wg1
   real, dimension(ip0j, 2), intent(inout) :: rec_tg1  !<
   real, dimension(ip0j, 2), intent(inout) :: rec_wg1 !<
   real, dimension(ngll),    intent(in)    :: gll !< Variable description\f$[units]\f$

   integer, external :: nc4to8

   call tstamp(kount_r, delt, iyr0, imn0, idy0, ihr0, iymdh0_lnd_clm)
   iymdh0_lnd_clm = mod(iymdh0_lnd_clm,1000000)+1971000000
   if (mynode == 0) print *, 'iymdh0_lnd_clm=', iymdh0_lnd_clm

   if (relax_tg1_bc == 1) then
      if (mynode == 0) print *, 'iymdh0_lnd_clm TTG' // str // '=', iymdh0_lnd_clm
      call getggbx(rec_tg1(1, irx), nc4to8("TTG1"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_lnd_clm, -1, gll)
   end if ! relax_tg1_bc

   if (relax_wg1_bc == 1) then
      if (mynode == 0)print *, 'iymdh0_lnd_clm TWG' // str // '=', iymdh0_lnd_clm
      call getggbx(rec_wg1(1, irx), nc4to8("TWG1"), &
                   -iorelax_tgrd, lonsl+1, nlat, iymdh0_lnd_clm, -1, gll)
   end if ! relax_wg1_bc

   return
  end subroutine relax_lnd_clm_read

  subroutine relax_step(ps, p, c, t, es, tt, pt, ct, est, &
                        anl_c, anl_es, anl_p, anl_ps, anl_t, &
                        anc_c, anc_es, anc_p, anc_ps, anc_t, &
                        truncf_c, truncf_es, truncf_p, truncf_ps, truncf_t, &
                        tnc_sbeg, tnc_sbei, tnc_sbes, tnd_sbeg, tnd_sbei, tnd_sbes, &
                        tnc_tbeg, tnc_tbei, tnc_tbes, tnd_tbeg, tnd_tbei, tnd_tbes, &
                        rec_tg1, rec_wg1, ref_tg1, ref_wg1, ref_sic, ref_sicn, ref_sst, &
                        obs_sic, obs_sicn, obs_sst, &
                        fgprof_c, fgprof_p, fhprof_t, fhprof_e, &
                        tnd_tg1, tnd_wg1, rhoice, rhow, kount, lrlmt, levspec, mynode, khem, gll)
   use psizes_19, only : ngll, ilev, levs, rl, la, ip0j, latotal, lmtotal, ntld, lonsl, ilat, rs
   use intervals, only : lsgg, lssp
   use io_labels, only : lg, ls, lh, lsrtotal
   use comopen,   only : nupr
   use times_mod, only : delt
   use phys_consts,  only : hs, hv, gtfsw, rhoice
   use tileinfo_mod, only : iosic, iowat, iulak
   use compak,       only : dpthpak, dzgpak, wglpak, wgfpak, tgpak, tgpat, &
                            farepat, gtpat, sicnpak, sicpak
   implicit none

   integer, intent(in)  :: khem
   integer, intent(in)  :: kount
   integer, intent(in)  :: lrlmt
   integer, intent(in)  :: levspec
   integer, intent(in)  :: mynode
   real,    intent(in)  :: rhoice
   real,    intent(in)  :: rhow
   real, dimension(ngll),    intent(in)    :: gll !< Variable description\f$[units]\f$

   complex, intent(inout), dimension(la) :: ps !< Variable description\f$[units]\f$
   complex, intent(in),    dimension(rl) :: p !< Variable description\f$[units]\f$
   complex, intent(in),    dimension(rl) :: c !< Variable description\f$[units]\f$
   complex, intent(in),    dimension(rl) :: t !< Variable description\f$[units]\f$
   complex, intent(in),    dimension(rs) :: es !< Variable description\f$[units]\f$
   complex, intent(inout), dimension(rl) :: tt
   complex, intent(inout), dimension(rl) :: pt
   complex, intent(inout), dimension(rl) :: ct
   complex, intent(inout), dimension(rs) :: est


   complex, intent(in) :: truncf_p(la) !<
   complex, intent(in) :: truncf_c(la) !<
   complex, intent(in) :: truncf_t(la) !<
   complex, intent(in) :: truncf_es(la) !<
   complex, intent(in) :: truncf_ps(la) !<
   !
   !     * reanalysis data.
   !
   complex, intent(inout)    :: anl_p(la,ilev,2) !<
   complex, intent(inout)    :: anl_c(la,ilev,2) !<
   complex, intent(inout)    :: anl_t(la,ilev,2) !<
   complex, intent(inout)    :: anl_es(la,levs,2) !<
   complex, intent(inout)    :: anl_ps(la,2) !<
   !     * climatological :: spectral tendencies (empirical corrections)
   complex, intent(inout)    :: anc_p(la,ilev,2) !<
   complex, intent(inout)    :: anc_c(la,ilev,2) !<
   complex, intent(inout)    :: anc_t(la,ilev,2) !<
   complex, intent(inout)    :: anc_es(la,levs,2) !<
   complex, intent(inout)    :: anc_ps(la,2) !<
   !
   real, dimension(ilev), intent(in) :: fgprof_p !<
   real, dimension(ilev), intent(in) :: fgprof_c !<
   real, dimension(ilev), intent(in) :: fhprof_t !<
   real, dimension(levs), intent(in) :: fhprof_e !<
   ! sst/sea-ice
   !     ocean ref data 24hr end points
   real, intent(inout) :: ref_sst(ip0j,2) !<
   real, intent(inout) :: ref_sicn(ip0j,2) !<
   real, intent(inout) :: ref_sic(ip0j,2) !<
   !     interpolated to the time step values
   real, intent(inout) :: obs_sst(ip0j) !<
   real, intent(inout) :: obs_sicn(ip0j) !<
   real, intent(inout) :: obs_sic(ip0j) !<
   !     tendencies due to delta sst:
   !     tbeg - model=water, obs=water
   !     tbei - model=water, obs=ice,
   !     tbes - model=ice,   obs=water,
   !     tbef - model=ice,   obs=ice. tbef is effectively zero since temp under ice is the same
   real, intent(inout) :: tnd_tbeg(ip0j) !<
   real, intent(inout) :: tnd_tbei(ip0j) !<
   real, intent(inout) :: tnd_tbes(ip0j) !<
   !     climatological :: tendencies due to delta sst
   real, intent(inout) :: tnc_tbeg(ip0j) !<
   real, intent(inout) :: tnc_tbei(ip0j) !<
   real, intent(inout) :: tnc_tbes(ip0j) !<

   !     tendencies due to delta sic:
   !     sbeg - model=ice,   obs=ice.
   !     sbei - model=water, obs=ice,
   !     sbes - model=ice,   obs=water,
   !     sbef - model=water, obs=water. sbef is effectively zero since no ice
   real, intent(inout) :: tnd_sbeg(ip0j) !<
   real, intent(inout) :: tnd_sbei(ip0j) !<
   real, intent(inout) :: tnd_sbes(ip0j) !<
   !     climatological :: tendencies due to delta sic
   real, intent(inout) :: tnc_sbeg(ip0j) !<
   real, intent(inout) :: tnc_sbei(ip0j) !<
   real, intent(inout) :: tnc_sbes(ip0j) !<

   ! soil
   !     land ref data 24hr end points
   real, intent(inout) :: ref_tg1(ip0j,2) !<
   real, intent(inout) :: ref_wg1(ip0j,2) !<
   !     tendency first soil level
   real, intent(inout) :: tnd_tg1(ip0j) !<
   real, intent(inout) :: tnd_wg1(ip0j) !<
   !     climatological :: tendency due to delta tg1 and delta wg1
   real, intent(inout) :: rec_tg1(ip0j,2) !<
   real, intent(inout) :: rec_wg1(ip0j,2) !<

   complex :: tnd_p(rl) !<
   complex :: tnd_c(rl) !<
   complex :: tnd_t(rl) !<
   complex :: tnd_es(rs) !<
   complex :: tnd_ps(la) !<
   complex :: tnc_p(rl) !<
   complex :: tnc_c(rl) !<
   complex :: tnc_t(rl) !<
   complex :: tnc_es(rs) !<
   complex :: tnc_ps(la) !<

   real, dimension(ip0j) :: tnc_tg1 !<
   real, dimension(ip0j) :: tnc_wg1 !<

   !     interpolated to the time step values
   real, dimension(ip0j) :: obs_tg1 !<
   real, dimension(ip0j) :: obs_wg1 !<

   real, dimension(1) :: wrks !<

   real :: fct_t_p
   real :: fct_t_c
   real :: fct_t_t
   real :: fct_a_p
   real :: fct_a_c
   real :: fct_a_t
   real :: fct_t_es
   real :: fct_a_es
   real :: fct_t_ps
   real :: fct_a_ps
   real :: fct_sst
   real :: fct_sic
   real :: fct_edge
   real :: fct_tg1
   real :: fct_wg1
   real :: fmw
   real :: fmi
   real :: fmo
   real :: fow
   real :: foi
   real :: fww
   real :: fii
   real :: fwi

   real :: rho_ref
   real :: wglf
   real :: wglf2vfsm
   real :: vfsm

   real :: rlx1
   real :: rlx1_ocn
   real :: rlx1_lnd
   real :: rlx1_lnd_clm
   real :: rlx2
   real :: rlx2_ocn
   real :: rlx2_lnd
   real :: rlx2_lnd_clm
   real :: rwgl
   real :: rwgf
   real :: sic_015
   real :: sic_100
   real :: sic_min

   real :: cp_ocean
   real :: depth_ocean_top_layer
   real :: cp_ua
   real :: hf_fct

   integer :: i
   integer :: k
   integer :: l
   integer :: mnk
   integer, external :: nc4to8

   if (kount == kount_re) then
      if (mynode == 0) then
         write(6,*) "@@@ kount,kount_rs,kount_re,irx1,irx2 ", &
                    kount,kount_rs,kount_re,irx1,irx2
         call flush(6)
      end if
!  permute indices
      irx3=irx1
      irx1=irx2
      irx2=irx3
      kount_rs=kount_rs+kchunk
      kount_re=kount_re+kchunk
      call relax_dyn_read(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                          anc_c, anc_es, anc_p, anc_ps, anc_t, &
                          irx2, kount_re, iymdh0, iymdh0_clm, gll, mynode)
   end if
!
   rlx1=float(kount_re-kount)/rkchunk
   rlx2=float(kount-kount_rs)/rkchunk
   if (mynode == 0) print *,'rlx1,2=',rlx1,rlx2

   if (relax_spc == 1) then
    do l=1,la
       tnd_ps(l)=rlx1*anl_ps(l,irx1)+rlx2*anl_ps(l,irx2)
    end do
    do i=1,ilev
       do l=1,la
          li=(i-1)*la+l
          tnd_t(li) =rlx1*anl_t(l,i,irx1)+rlx2*anl_t(l,i,irx2)
          tnd_p(li) =rlx1*anl_p(l,i,irx1)+rlx2*anl_p(l,i,irx2)
          tnd_c(li) =rlx1*anl_c(l,i,irx1)+rlx2*anl_c(l,i,irx2)
       end do
    end do
    do i=1,levs
       do l=1,la
          li=(i-1)*la+l
          tnd_es(li)=rlx1*anl_es(l,i,irx1)+rlx2*anl_es(l,i,irx2)
       end do
    end do
   end if ! relax_spc

   if (relax_spc_bc == 1) then
    do l=1,la
       tnc_ps(l)=rlx1*anc_ps(l,irx1)+rlx2*anc_ps(l,irx2)
    end do
    do i=1,ilev
       do l=1,la
          li=(i-1)*la+l
          tnc_t(li) =rlx1*anc_t(l,i,irx1)+rlx2*anc_t(l,i,irx2)
          tnc_p(li) =rlx1*anc_p(l,i,irx1)+rlx2*anc_p(l,i,irx2)
          tnc_c(li) =rlx1*anc_c(l,i,irx1)+rlx2*anc_c(l,i,irx2)
       end do
    end do
    do i=1,levs
       do l=1,la
          li=(i-1)*la+l
          tnc_es(li)=rlx1*anc_es(l,i,irx1)+rlx2*anc_es(l,i,irx2)
       end do
    end do
   end if ! relax_spc_bc

!  work out nudging increments
   do i=1,ilev
      do l=1,la
         if (itrunc_tnd == 1) then
            fct_t_p=real(truncf_p(l))
            fct_t_c=real(truncf_c(l))
            fct_t_t=real(truncf_t(l))
         else
            fct_t_p=1.
            fct_t_c=1.
            fct_t_t=1.
         end if
         if (itrunc_anl == 1) then
            fct_a_p=real(truncf_p(l))
            fct_a_c=real(truncf_c(l))
            fct_a_t=real(truncf_t(l))
         else
            fct_a_p=1.
            fct_a_c=1.
            fct_a_t=1.
         end if
         li=(i-1)*la+l

         if (relax_spc == 1) then
! apply vertical profile here
           tnd_t(li)=taui_t*fct_t_t*fhprof_t(i)* &
                     (fct_a_t*tnd_t(li)-t(li))
           tnd_p(li)=taui_p*fct_t_p*fgprof_p(i)* &
                     (fct_a_p*tnd_p(li)-p(li))
           tnd_c(li)=taui_c*fct_t_c*fgprof_c(i)* &
                     (fct_a_c*tnd_c(li)-c(li))
         else
! set tenndencies to zero if no relaxation
           tnd_t(li) =0.
           tnd_p(li) =0.
           tnd_c(li) =0.
         end if ! relax_spc

         if (relax_spc_bc == 1) then
! add climatological :: tendencies t/p/c
           tnd_t(li)=tnd_t(li)+fct_t_t*(tnc_t(li))
           tnd_p(li)=tnd_p(li)+fct_t_p*(tnc_p(li))
           tnd_c(li)=tnd_c(li)+fct_t_c*(tnc_c(li))
         end if ! relax_spc_bc
      end do
   end do
   do i=1,levs
      do l=1,la
         if (itrunc_tnd == 1) then
            fct_t_es=real(truncf_es(l))
         else
            fct_t_es=1.
         end if
         if (itrunc_anl == 1) then
            fct_a_es=real(truncf_es(l))
         else
            fct_a_es=1.
         end if
         li=(i-1)*la+l

         if (relax_spc == 1) then
!     apply vertical profile here
           tnd_es(li)=taui_es*fct_t_es*fhprof_e(i)* &
                      (fct_a_es*tnd_es(li)-es(li))
         else
!     set tendencies to zero if no relaxation
           tnd_es(li)=0.
         end if ! relax_spc

         if (relax_spc_bc == 1) then
!     add climatological :: tendencies es
           tnd_es(li)=tnd_es(li)+fct_t_es*(tnc_es(li))
         end if ! relax_spc_bc
      end do
   end do
!
   do l=1,la
      if (itrunc_tnd == 1) then
         fct_t_ps=real(truncf_ps(l))
      else
         fct_t_ps=1.
      end if
      if (itrunc_anl == 1) then
         fct_a_ps=real(truncf_ps(l))
      else
         fct_a_ps=1.
      end if

      if (relax_spc == 1) then
        tnd_ps(l)=taui_ps*fct_t_ps* &
                  (fct_a_ps*tnd_ps(l)-ps(l))
      else
        tnd_ps(l)=0.
      end if ! relax_spc

      if (relax_spc_bc == 1) then
!     add climatological :: tendencies ps
        tnd_ps(l)=tnd_ps(l)+fct_t_ps*(tnc_ps(l))
      end if ! relax_spc_bc
   end do
!
   if (lssp) then
!     save the nudging increments every time they are calculated
      call putsptnd(nupr,tnd_ps,tnd_p,tnd_c,tnd_t,tnd_es, &
      anl_ps,anl_p,anl_c,anl_t,anl_es, &
      kount,la,lrlmt,ilev,levspec,ls,lh, &
      lsrtotal,latotal,lmtotal,gll)
   end if
!
!     adjust surface pressure here (no zero component) since not updated
!     after this point.
!
   if (mynode == 0) then
      do mnk=2,la
         ps(mnk)=ps(mnk)+relax_ps*tnd_ps(mnk)
      end do
   else
      do mnk=1,la
         ps(mnk)=ps(mnk)+relax_ps*tnd_ps(mnk)
      end do
   end if
!
!  add nudging tendencies to tt,pt,ct,est so that they come in
!  later with physics tendencies in swapt
!
   do i=1,ilev
      do l=1,la
         mnk=(i-1)*la+l
         tt(mnk)=tt(mnk)+relax_t*tnd_t(mnk)
         pt(mnk)=pt(mnk)+relax_p*tnd_p(mnk)
         ct(mnk)=ct(mnk)+relax_c*tnd_c(mnk)
      end do
   end do
!
   do i=1,levs
      do l=1,la
         mnk=(i-1)*la+l
         est(mnk)=est(mnk)+relax_es*tnd_es(mnk)
      end do
   end do

!  read next time step (ocean)
   if (kount == kount_re_ocn) then
     if (mynode==0) print *, &
                    "kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn ", &
                     kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn
!  permute indices
     irx3_ocn=irx1_ocn
     irx1_ocn=irx2_ocn
     irx2_ocn=irx3_ocn
     kount_rs_ocn=kount_rs_ocn+kchunk_ocn
     kount_re_ocn=kount_re_ocn+kchunk_ocn
     call relax_ocn_read(ref_sic, ref_sicn, ref_sst,  &
                         irx2_ocn, kount_re_ocn, gll, mynode, '3')
   end if
   rlx1_ocn=float(kount_re_ocn-kount)/rkchunk_ocn
   rlx2_ocn=float(kount-kount_rs_ocn)/rkchunk_ocn
   if (mynode==0)print *,'rlx1,2_ocn=',rlx1_ocn,rlx2_ocn

   fct_sst =taui_sst*rlx_sst
   fct_sic =taui_sic*rlx_sic
   fct_edge=taui_edge*rlx_sic

   rho_ref=1025.             !  reference density of salt water (kg/m^3)
   cp_ocean=3990.            !  heat capacity of water at constant pressure (j/kg/k)
   depth_ocean_top_layer=10. !  depth of the upper ocean layer (m)
   hf_fct= hs-hv             !  latent heat of fusion (=hs-hv) (j kg-1)

   cp_ua=depth_ocean_top_layer*cp_ocean*rho_ref    !  heat capacity per unit area of upper ocean layer

!  determine the temperature change of upper ocean layer required to create sea ice
!  dt_frz=45*hf_fct/cp_ua ! ~0.362 degree for 45 kg/m2
!  dt_frz=1.0 ! set overshoot directly

   if (relax_ocn == 1) then
!    interpolate to get obs_sst, obs_sicn, obs_sic
     do i=1,ip0j
!      obs_sst
       if (abs(ref_sst(i,irx1_ocn)-1e38) > 1e32 .and. &
           abs(ref_sst(i,irx2_ocn)-1e38) > 1e32) then
         obs_sst(i)=rlx1_ocn*ref_sst(i,irx1_ocn)+ &
               rlx2_ocn*ref_sst(i,irx2_ocn) ! obs sst
!        do not allow sst values below the model freezing point
!        (in case observations use a different sea water freezing point value)
         obs_sst(i)=max(gtfsw,obs_sst(i))
       else
         obs_sst(i)=gtpat(i,iowat) ! set obs=mod if undefined (tendencies will be zero)
       end if

!      obs_sicn
       if (abs(ref_sicn(i,irx1_ocn) - 1e38) > 1e32 .and. &
           abs(ref_sicn(i,irx2_ocn) - 1e38) > 1e32) then
         obs_sicn(i)=rlx1_ocn*ref_sicn(i,irx1_ocn)+ &
                rlx2_ocn*ref_sicn(i,irx2_ocn) ! obs sicn
       else
         obs_sicn(i)=sicnpak(i) ! set obs=mod if undefined (tendencies will be zero)
       end if

!      obs_sic
       if (abs(ref_sic(i,irx1_ocn) - 1e38) > 1e32 .and. &
           abs(ref_sic(i,irx2_ocn) - 1e38) > 1e32) then
         obs_sic(i)=rlx1_ocn*ref_sic(i,irx1_ocn)+ &
               rlx2_ocn*ref_sic(i,irx2_ocn) ! obs sic

!        consistency checks for observed sst and sic/sicn

         if (obs_sicn(i)>=0.15) then
!          obs_sicn>15% - grid cell is considered ice-covered
!          obs_sst(i)=gtfsw    ! set sst to freezing point

!          minimum sic
           sic_015=45.         ! minimum sea ice mass when sicn=0.15
           sic_100=90.         ! minimum sea ice mass when sicn=1.00 (interpolate linearly in 15%-100%)
           sic_min=sic_015+(sic_100-sic_015)/0.85*(obs_sicn(i)-0.15)

!          make sic consistent with sicn (since sicn is better observed than sic)
           obs_sic(i)=max(sic_min,obs_sic(i))
         else
!        obs_sicn<15% - grid cell is considered open-water. set obs_sic=0.
!        obs_sic(i)=0.
!        obs_sicn<15% - grid cell is considered open-water. reduce smoothly obs_sic from 45. at 15% to 0.
           sic_015=45.         ! minimum sea ice mass when sicn=0.15
           obs_sic(i)=sic_015/0.15*obs_sicn(i)
!           obs_sic(i)=max(sic_015,obs_sic(i))/0.15*obs_sicn(i)
         end if
       else
         obs_sic(i)=sicpak(i) ! set obs=mod if undefined (tendencies will be zero)
       end if
     end do

!    compute heat tendencies

     do i=1,ip0j
       fmw=farepat(i,iowat)    ! model water fraction
       fmi=farepat(i,iosic)    ! model ice fraction
       fmo=fmw+fmi             ! model ocean fraction
       fow=fmo*(1.-obs_sicn(i)) ! observed water fraction
       foi=fmo*obs_sicn(i)     ! observed ice fraction
       fww=min(fmw,fow)        ! water/water fraction
       fii=min(fmi,foi)        ! ice/ice fraction
       fwi=fmo-fww-fii         ! water/ice fraction

       if (fmo>0.5) then
!      compute heat tendencies in grid cells well in the ocean

!      tbe? = heat fluxes due to sst difference
         if (fww>1.e-3) then
!        model is open water, obs is open water
           tnd_tbeg(i)=tnd_tbeg(i) &
           -fct_sst*cp_ua*(gtpat(i,iowat)-obs_sst(i))*fww/fmw
         end if
         if (fmw-fow>1.e-3) then
!        model is open water, obs is ice covered
           tnd_tbei(i)=tnd_tbei(i) &
           -fct_sst*cp_ua*(gtpat(i,iowat)-gtfsw)*fwi/fmw
         end if
         if (fow-fmw>1.e-3) then
!        model is ice covered, obs is open water
!         tnd_tbes(i)=tnd_tbes(i)-fct_sst*cp_ua*(gtfsw-obs_sst(i))*fwi/fmi
           tnd_tbes(i)=tnd_tbes(i) &
                       -fct_sst*cp_ua*(gtfsw-obs_sst(i))*fwi/fmw
         end if

!      sbe? = heat fluxes due to sea ice difference
         if (fii > 1.e-3) then
!        model is ice covered, obs is ice covered (use fct_sic - weaker nudging)
!         tnd_sbeg(i)=tnd_sbeg(i)+fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmi
           tnd_sbeg(i)=tnd_sbeg(i) &
                       +fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmw
         end if
         if (fmi-foi > 1.e-3) then
!        model is ice covered, obs is open water (use fct_edge - stronger nudging)
!         tnd_sbes(i)=tnd_sbes(i) +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmi
           tnd_sbes(i)=tnd_sbes(i) &
                       +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
         end if
         if (foi-fmi > 1.e-3) then
!        model is open water, obs is ice covered (use fct_edge - stronger nudging)
           tnd_sbei(i)=tnd_sbei(i) &
                       +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
         end if
       end if
     end do
   end if ! relax_ocn

!  read next time step (ocean clim)
   if (kount == kount_re_ocn_clm) then
      if (mynode == 0) print *, &
                      "kount,kount_rs_ocn_c,kount_re_ocn_c,irx1_ocn_c,irx2_ocn_c ", &
                      kount,kount_rs_ocn_clm,kount_re_ocn_clm,irx1_ocn_clm,irx2_ocn_clm
!  permute indices
      irx3_ocn_clm=irx1_ocn_clm
      irx1_ocn_clm=irx2_ocn_clm
      irx2_ocn_clm=irx3_ocn_clm
      kount_rs_ocn_clm=kount_rs_ocn_clm+kchunk_ocn_clm
      kount_re_ocn_clm=kount_re_ocn_clm+kchunk_ocn_clm
      call relax_ocn_clm_read(tnc_sbeg, tnc_sbei, tnc_sbes,  &
                              tnc_tbeg, tnc_tbei, tnc_tbes,  &
                              kount_rs_ocn_clm, gll, mynode)
   end if

!  read next time step (land)
   if (kount == kount_re_lnd) then
      if (mynode == 0) print *, &
                       "kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd ", &
                       kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd
!  permute indices
      irx3_lnd=irx1_lnd
      irx1_lnd=irx2_lnd
      irx2_lnd=irx3_lnd
      kount_rs_lnd=kount_rs_lnd+kchunk_lnd
      kount_re_lnd=kount_re_lnd+kchunk_lnd
      call relax_lnd_read(ref_tg1, ref_wg1, irx2_lnd, kount_re_lnd, gll, mynode, '3')
   end if
   rlx1_lnd=float(kount_re_lnd-kount)/rkchunk_lnd
   rlx2_lnd=float(kount-kount_rs_lnd)/rkchunk_lnd
   if (mynode == 0) print *,'rlx1,2_lnd=',rlx1_lnd,rlx2_lnd

!  read next time step (land clim)
   if (kount == kount_re_lnd_clm) then
      if (mynode == 0) print *, &
                       "kount,kount_rs_lnd_c,kount_re_lnd_c,irx1_lnd_c,irx2_lnd_c ", &
                       kount,kount_rs_lnd_clm,kount_re_lnd_clm,irx1_lnd_clm,irx2_lnd_clm
!  permute indices
      irx3_lnd_clm=irx1_lnd_clm
      irx1_lnd_clm=irx2_lnd_clm
      irx2_lnd_clm=irx3_lnd_clm
      kount_rs_lnd_clm=kount_rs_lnd_clm+kchunk_lnd_clm
      kount_re_lnd_clm=kount_re_lnd_clm+kchunk_lnd_clm
      call relax_lnd_clm_read(rec_tg1, rec_wg1, irx2_lnd_clm, kount_re_lnd_clm, &
                              gll, mynode, '3')
   end if
   rlx1_lnd_clm=float(kount_re_lnd_clm-kount)/rkchunk_lnd_clm
   rlx2_lnd_clm=float(kount-kount_rs_lnd_clm)/rkchunk_lnd_clm
   if (mynode == 0) print *,'rlx1,2_lnd_clm=',rlx1_lnd_clm,rlx2_lnd_clm

!  soil temperature

   if (relax_tg1 == 1) then
!     interpolate to get obs_tg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(ref_tg1(i,irx1_lnd)-1e38) > 1e32 .and. &
              abs(ref_tg1(i,irx2_lnd)-1e38)>1e32) then
            obs_tg1(i)=rlx1_lnd*ref_tg1(i,irx1_lnd)+ &
                  rlx2_lnd*ref_tg1(i,irx2_lnd) ! obs tg1
          else
            obs_tg1(i)=1e38
          end if
        else
          obs_tg1(i)=1e38
        end if
      end do
   end if ! relax_tg1

   if (relax_tg1_bc == 1) then
!     interpolate to get climatological :: tnc_tg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(rec_tg1(i,irx1_lnd_clm)-1e38) > 1e32 .and. &
              abs(rec_tg1(i,irx2_lnd_clm)-1e38)>1e32) then
            tnc_tg1(i)=rlx1_lnd_clm*rec_tg1(i,irx1_lnd_clm)+ &
                  rlx2_lnd_clm*rec_tg1(i,irx2_lnd_clm) ! tnc tg1
          else
            tnc_tg1(i)=1e38
          end if
        else
          tnc_tg1(i)=1e38
        end if
      end do
   end if ! relax_tg1_bc

   if (relax_tg1 == 1 .or. relax_tg1_bc == 1) then
     fct_tg1=delt*taui_tg1
     do i=1,ip0j
!  upper soil level
       if (dpthpak(i) > 0.) then
         if (relax_tg1 == 1) then
!  tg1 = upper soil layer temperature tendency
           if (abs(obs_tg1(i)-1e38) > 1e32) then
             tnd_tg1(i)=-fct_tg1*(tgpak(i,1)-obs_tg1(i))
           else
             tnd_tg1(i)=0.
           end if
         else
           tnd_tg1(i)=0.
         end if ! relax_tg1

         if (relax_tg1_bc == 1) then
!  add climatological :: tendency
           if (abs(tnc_tg1(i)-1e38) > 1e32) then
             tnd_tg1(i)=tnd_tg1(i)+tnc_tg1(i)
           end if
         end if ! relax_tg1_bc

!  apply tg1 tendency
         do k=1,ntld
           tgpat(i,k,1)=tgpat(i,k,1)+tnd_tg1(i)
         end do
       end if
     end do

!  save ttg1 nudging tendencies (6-hourly instanteneous values)
     if (lsgg) then
       call putgg(obs_tg1,lonsl+1,ilat,khem,nupr, &
       kount,nupr,nc4to8("OTG1"),lg(1),gll,wrks)
       call putgg(tnd_tg1,lonsl+1,ilat,khem,nupr, &
       kount,nupr,nc4to8("TTG1"),lg(1),gll,wrks)
     end if
   end if ! relax_tg1 || relax_tg1_bc

!  soil moisture

   if (relax_wg1 == 1) then
!     interpolate to get obs_wg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(ref_wg1(i,irx1_lnd)-1e38) > 1e32 .and. &
              abs(ref_wg1(i,irx2_lnd)-1e38) > 1e32) then
            obs_wg1(i)=rlx1_lnd*ref_wg1(i,irx1_lnd)+ &
                  rlx2_lnd*ref_wg1(i,irx2_lnd) ! obs wg1 (volumetric fraction)
          else
            obs_wg1(i)=1e38
          end if
        else
          obs_wg1(i)=1e38
        end if
      end do
   end if ! relax_wg1

   if (relax_wg1_bc == 1) then
!     interpolate to get climatological :: tnc_wg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i) > 0.) then
          if (abs(rec_wg1(i,irx1_lnd_clm)-1e38) > 1e32 .and. &
              abs(rec_wg1(i,irx2_lnd_clm)-1e38) > 1e32) then
            tnc_wg1(i)=rlx1_lnd_clm*rec_wg1(i,irx1_lnd_clm)+ &
                  rlx2_lnd_clm*rec_wg1(i,irx2_lnd_clm) ! tnc wg1
          else
            tnc_wg1(i)=1e38
          end if
        else
          tnc_wg1(i)=1e38
        end if
      end do
   end if ! relax_wg1_bc

   if (relax_wg1 == 1 .or. relax_wg1_bc == 1) then
     fct_wg1=delt*taui_wg1
     do i=1,ip0j
!  upper soil level
       if (dpthpak(i) > 0.) then
!      total soil moisture (liquid + frozen)
         wglf=wglpak(i,1)+wgfpak(i,1)

!      liquid and frozen soil moisture fractions (preserved when applying volumetric fraction tendency)
         if (wglf > 0.) then
           rwgl=wglpak(i,1)/wglf
           rwgf=1.-rwgl
         else
           rwgl=1.           ! use all liquid if no moisture at all
           rwgf=0.
         end if
!      factor to convert total moisture to volumetric fraction
         wglf2vfsm=(rwgl/rhow+rwgf/rhoice)/dzgpak(i,1)
!      compute model volumetric fraction of soil moisture
         vfsm=wglf*wglf2vfsm

         if (relax_wg1 == 1) then
!  wg1 = upper soil layer volumetric fraction of soil moisture tendency
           if (abs(obs_wg1(i)-1e38) > 1e32) then
             tnd_wg1(i)=-fct_wg1*(vfsm-obs_wg1(i))
           else
             tnd_wg1(i)=0.
           end if
         else
           tnd_wg1(i)=0.
         end if ! relax_wg1

         if (relax_wg1_bc == 1) then
!      add climatological :: tendency
           if (abs(tnc_wg1(i)-1e38) > 1e32) then
             tnd_wg1(i)=tnd_wg1(i)+tnc_wg1(i)
           end if
         end if ! relax_wg1_bc

!  apply wg1 tendency
!       if (mynode==0)print *,'i,vfsm old=',i,vfsm
         vfsm=vfsm+tnd_wg1(i)
!       if (mynode==0)print *,'i,vfsm new=',i,vfsm

!      convert new vfsm to total wgl+wgf
!       if (mynode==0)print *,'i,wglf old=',i,wglf
         wglf=vfsm/wglf2vfsm
!       if (mynode==0)print *,'i,wglf new=',i,wglf

!      split wglf into wgl/wgf (keep the same ratio between wgl and wgf)
!       if (mynode==0)print *,'i,wgl,wgf old=', i,wglpak(i,1),wgfpak(i,1)
         wglpak(i,1)=wglf*rwgl
         wgfpak(i,1)=wglf*rwgf
!       if (mynode==0)print *,'i,wgl,wgf new=',i,wglpak(i,1),wgfpak(i,1)
       end if
     end do

!  save twg1 nudging tendencies (6-hourly instanteneous values)
     if (lsgg) then
       call putgg(obs_wg1,lonsl+1,ilat,khem,nupr, &
       kount,nupr,nc4to8("OWG1"),lg(1),gll,wrks)
       call putgg(tnd_wg1,lonsl+1,ilat,khem,nupr, &
       kount,nupr,nc4to8("TWG1"),lg(1),gll,wrks)
     end if
   end if ! relax_wg1 || relax_wg1_bc

   return
  end subroutine relax_step

!
!     * ocean nudging tendencies
!
  subroutine relax_tnd_write(tnd_sbeg, tnd_sbei, tnd_sbes, tnd_tbeg, tnd_tbei, tnd_tbes, &
                             tnc_sbeg, tnc_sbei, tnc_sbes, tnc_tbeg, tnc_tbei, tnc_tbes, &
                             obs_sic, obs_sicn, obs_sst, ijpak, kount, khem, gll)
!   use relax_parm_defs,  only : relax_ocn, relax_ocn_bc
   use psizes_19, only : ngll, ip0j, lonsl, ilat
   use intervals, only : isbeg
   use comopen,   only : nupr
   use compak,    only : farepat, begopal
   implicit none

   integer, intent(in)  :: khem
   integer, intent(in)  :: kount
   integer, intent(in)  :: ijpak
   real, dimension(ngll),    intent(in)    :: gll !< Variable description\f$[units]\f$

   ! sst/sea-ice
   !     interpolated to the time step values
   real, intent(inout) :: obs_sst(ip0j) !<
   real, intent(inout) :: obs_sicn(ip0j) !<
   real, intent(inout) :: obs_sic(ip0j) !<
   !     tendencies due to delta sst:
   !     tbeg - model=water, obs=water
   !     tbei - model=water, obs=ice,
   !     tbes - model=ice,   obs=water,
   !     tbef - model=ice,   obs=ice. tbef is effectively zero since temp under ice is the same
   real, intent(inout) :: tnd_tbeg(ip0j) !<
   real, intent(inout) :: tnd_tbei(ip0j) !<
   real, intent(inout) :: tnd_tbes(ip0j) !<
   !     climatological :: tendencies due to delta sst
   real, intent(inout) :: tnc_tbeg(ip0j) !<
   real, intent(inout) :: tnc_tbei(ip0j) !<
   real, intent(inout) :: tnc_tbes(ip0j) !<

   !     tendencies due to delta sic:
   !     sbeg - model=ice,   obs=ice.
   !     sbei - model=water, obs=ice,
   !     sbes - model=ice,   obs=water,
   !     sbef - model=water, obs=water. sbef is effectively zero since no ice
   real, intent(inout) :: tnd_sbeg(ip0j) !<
   real, intent(inout) :: tnd_sbei(ip0j) !<
   real, intent(inout) :: tnd_sbes(ip0j) !<
   !     climatological :: tendencies due to delta sic
   real, intent(inout) :: tnc_sbeg(ip0j) !<
   real, intent(inout) :: tnc_sbei(ip0j) !<
   real, intent(inout) :: tnc_sbes(ip0j) !<

   real, dimension(1) :: wrks !<

   integer :: i
   integer, external :: nc4to8

   if (relax_ocn == 1) then
!  average heat tendencies over isbeg
     tnd_tbeg=tnd_tbeg/float(isbeg)
     tnd_tbei=tnd_tbei/float(isbeg)
     tnd_tbes=tnd_tbes/float(isbeg)

     tnd_sbeg=tnd_sbeg/float(isbeg)
     tnd_sbei=tnd_sbei/float(isbeg)
     tnd_sbes=tnd_sbes/float(isbeg)
   end if ! relax_ocn

   if (relax_ocn_bc == 1) then
!  add climatological :: heat tendencies
     tnd_tbeg=rlx_tbeg*tnd_tbeg+rlc_tbeg*tnc_tbeg ! model water/obs water
     tnd_tbei=rlx_tbei*tnd_tbei+rlc_tbei*tnc_tbei ! model water/obs ice
     tnd_tbes=rlx_tbes*tnd_tbes+rlc_tbes*tnc_tbes ! model ice  /obs water

     tnd_sbeg=rlx_sbeg*tnd_sbeg+rlc_sbeg*tnc_sbeg ! model ice  /obs ice
     tnd_sbei=rlx_sbei*tnd_sbei+rlc_sbei*tnc_sbei ! model water/obs ice
     tnd_sbes=rlx_sbes*tnd_sbes+rlc_sbes*tnc_sbes ! model ice  /obs water
   end if ! relax_ocn_bc

   if (relax_ocn == 1 .or. relax_ocn_bc == 1) then
!  add all components to begpal just before pass to ocean
     do i=1,ip0j
       if (farepat(i,1) < 1.) then
         begopal(i) = begopal(i)+ &
                      tnd_tbeg(i)+tnd_tbei(i)+tnd_sbei(i)+ &
                      tnd_sbeg(i)+tnd_sbes(i)+tnd_tbes(i)
       end if
     end do

!  output every coupling
!  save the reference target
     call putgg(obs_sicn,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("RSCN"),1,gll,wrks)
     call putgg(obs_sic,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("RSIC"),1,gll,wrks)
     call putgg(obs_sst,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("RSST"),1,gll,wrks)
!  save the nudging increments every time they are calculated
     call putgg(tnd_tbeg,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("TBEG"),1,gll,wrks)
     call putgg(tnd_tbei,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("TBEI"),1,gll,wrks)
     call putgg(tnd_tbes,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("TBES"),1,gll,wrks)
     call putgg(tnd_sbeg,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("SBEG"),1,gll,wrks)
     call putgg(tnd_sbei,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("SBEI"),1,gll,wrks)
     call putgg(tnd_sbes,lonsl+1,ilat,khem,nupr, &
                kount,nupr,nc4to8("SBES"),1,gll,wrks)

!  reset tnd_tbeg to zero
     call pkzeros2(tnd_tbeg, ijpak,   1)
     call pkzeros2(tnd_tbei, ijpak,   1)
     call pkzeros2(tnd_tbes, ijpak,   1)
     call pkzeros2(tnd_sbeg, ijpak,   1)
     call pkzeros2(tnd_sbei, ijpak,   1)
     call pkzeros2(tnd_sbes, ijpak,   1)
   end if ! relax_ocn || relax_ocn_bc

   return
  end subroutine relax_tnd_write

 end module agcm_relax
!> \file
