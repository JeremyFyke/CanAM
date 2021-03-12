!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
#ifdef DOC
!---------------------------------- LICENCE BEGIN -------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it 
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A 
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END ---------------------------------
#endif

#include "cppdef_config.h"

      function phystep_init (F_stepcount, F_stepdriver) result(F_istat)
        use phy_options
        use solvar2	, only: SOLV
        use msizes

        implicit none

!@objective Apply the physical processes: CMC/RPN package
        integer, intent(in) :: F_stepcount     !< Step kount incrementing from 0
        integer, intent(in) :: F_stepdriver    !< Step number of the driving model
        integer :: F_istat                     !< Return status (RMN_OK or RMN_ERR)


#include <rmnlib_basics.hf>
#include <arch_specific.hf>
#include <WhiteBoard.hf>
#include <msg.h>
#include <gmm.hf>
!#include "options.cdk"
#include "physteps.cdk"
#include "setaexe.cdk"
!#include "cccma_options.cdk"

      real :: solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,          &
              f12_ppm, f113_ppm, f114_ppm                            
      common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,  &
                      f12_ppm, f113_ppm, f114_ppm
      real :: rad_params (8)
      type(gmm_metadata) :: meta_1d
      real, pointer, dimension (:) :: phy_param => null()

      integer:: timestamp_at_zero, timestamp_at_current
      logical:: lsday
      logical, save:: first_call_L = .true.
      logical, save:: ctem_done_L = .true.
      real   :: rday
      integer:: mynode,err
      real*8 :: one,sid,hid,hours,seconds,sec0,tmp_out,curr_time
      integer:: delta_t
      parameter(one=1d0, sid=86400d0, hid=24d0)
      integer:: year,day,hour,mins,secs
      integer::      xndate(14)
      integer:: nyears, i
      integer:: mmd(14),bmd(13),lmd(12),nmd(12)

      integer :: isst
      logical :: ls3hr,lsst

      equivalence (xndate(14), timestamp_at_current)

#if defined (agcm_ctem)
      integer start_days_of_months(12)
      data start_days_of_months /1,32,60,91,121,152,182,213,244,274, &
      305,335/

#include "ctem_time.h"
#else
      integer month
#endif      

      data mmd/ 0, 16, 46, 75,106,136,167,197,228,259,289,320,350,365/
      data bmd/ 0, 31, 59, 90,120,151,181,212,243,273,304,334,365/
      data lmd/32, 60, 91,121,152,182,213,244,274,305,335,1/  
      data nmd/31,28,31,30,31,30,31,31,30,31,30,31/

    !
    !---------------------------------------------------------------
    !

        F_istat = RMN_ERR

        isst=2

        mynode = 0
        sec0 = 0

        err= wb_get ('phyinput/phyinread_dt' , delta_t)
        delt = delta_t

        err= wb_get ('phyinput/phyinread_dateo' , timestamp_at_zero)

      seconds = dble(F_stepcount)*delt
      hours=seconds/3600.
      ndays   = hours/24.
      nyears = ndays/365

      gmt     = mod( sec0+seconds,sid )
      nsecs   = int( gmt )

      call incdatr( timestamp_at_current,timestamp_at_zero,0.d0 )
      call datmgp2( xndate )

      secs  = xndate(6)/100
      hour  = xndate(5)
      year  = xndate(4)
      day   = xndate(3)
      month = xndate(2)

      year = year + nyears
      iday = ndays - nyears*365 +1

	do i=1,13     
        if( iday.ge.mmd(i) .and. iday.lt.mmd(i+1) ) mday=mmd(i+1)
        enddo
        if (mday.eq.365) mday=16

        do i=1,12
        if( iday.ge.bmd(i) .and. iday.lt.bmd(i+1) ) month=i
        enddo

	lday = lmd(month)

      mdayt = mday

      rday = float( iday )+gmt/sid
      call sdet4( month,rday )

#if defined (agcm_ctem)
!     * get land cover for first step of each job (current and next month).

!      if(ctem_done_L) then
        lndcvryr2 = year + lndcvr_offset ! year for which we want to get the land cover
        call ctem_init_gem(c_clim_time,lndcvryr2,  &
                           month,year,iday,       &
                           lndcvrmod,lndcvr_offset)

!      ctem_done_L=.false.
!      endif  
!     * update ctem interpolation variables if have reach new
!     * mid-month on final coupling step of day.
      
!      if(gmt.eq.0. .and.                              &
!        iday.eq.start_days_of_months(month)+14 .and. &
!        lndcvrmod.eq.12345) then      
!       call getctemf_gem (c_clim_time,lndcvryr1,month,iday,lndcvryr2)
!      endif
#endif      

#if defined (with_solvar)
!
!     * interpolate solar constant variability to current time step.
!
      sv_curr_time=(year-sv_start_year)*3.1536e7  &
                   + (rday-1.0)*86400
      call tsint(solv,sv_curr_time,solvtimes,solvts,12,12,sv_nts)
#endif
!

      if (first_call_L) then
      icsw   =max(1,nint( icsw/delt))  ! 1 hour
      iclw   =max(1,nint( iclw/delt))  ! 1 hour
      isbeg  =max(1,nint( isbeg/delt)) ! 1 day
      isgg   =max(1,nint( isgg/delt))  ! 1/2 day
      israd  =max(1,nint( israd/delt)) ! 6 or 24 hrs output for gemlam cryj
      issp   =max(1,nint( issp/delt))  ! 1/2 day
      istr   =max(1,nint( istr/delt))  ! 1 day
      endif

      call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                    issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                    isst,lsday,ls3hr,lsst,delt,ndays,nsecs) 
!
!     * calculate monthly saving frequency for current timestep.
!
      ismon = nint( nmd(month)*sid/delt )

	if(first_call_L .and. F_stepcount.ne.0) then
        F_istat = gmm_get ('PHY_PARAM_1d',phy_param)
	rad_params = phy_param
        solar_c = rad_params(1)
        co2_ppm = rad_params(2)
        ch4_ppm = rad_params(3)
        n2o_ppm = rad_params(4)
        f11_ppm = rad_params(5)
        f12_ppm = rad_params(6)
        f113_ppm= rad_params(7)
        f114_ppm= rad_params(8)
	endif

      first_call_L = .false.

      if (interp_ghgts .and. lsday) then
        !--- Interpolate GHG scenario values to the current time
        curr_time = year+rday/365.     ! change this when have info!!!
        call interp_ghg_scenario2(curr_time, F_stepcount, mynode)
      endif

       if (F_stepcount.ne.0 .and. (.not.first_call_L) )  then
        rad_params(1)= solar_c
        rad_params(2)= co2_ppm
        rad_params(3)= ch4_ppm
        rad_params(4)= n2o_ppm
        rad_params(5)= f11_ppm
        rad_params(6)= f12_ppm
        rad_params(7)= f113_ppm
        rad_params(8)= f114_ppm
       F_istat = gmm_get ('PHY_PARAM_1d', phy_param)
       phy_param = rad_params
       endif


      if(lclw) lcsw=.true.

        F_istat = RMN_OK
    
    !
    !---------------------------------------------------------------
    !
        return
      end function phystep_init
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
