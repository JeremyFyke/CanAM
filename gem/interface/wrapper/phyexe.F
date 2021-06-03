!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
!-------------------------------------- LICENCE BEGIN ------------------------------------
!Environment Canada - Atmospheric Science and Technology License/Disclaimer,
!                     version 3; Last Modified: May 7, 2008.
!This is free but copyrighted software; you can use/redistribute/modify it under the terms
!of the Environment Canada - Atmospheric Science and Technology License/Disclaimer
!version 3 or (at your option) any later version that should be found at:
!http://collaboration.cmc.ec.gc.ca/science/rpn.comm/license.html
!
!This software is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
!without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!See the above mentioned License/Disclaimer for more details.
!You should have received a copy of the License/Disclaimer along with this software;
!if not, you can write to: EC-RPN COMM Group, 2121 TransCanada, suite 500, Dorval (Quebec),
!CANADA, H9P 1J3; or send e-mail to service.rpn@ec.gc.ca
!-------------------------------------- LICENCE END --------------------------------------
!** s/p phyexe

#include "cppdef_config.h"

      Subroutine phyexe ( e   ,   d,    f,    v, 
     +              esiz,dsiz, fsiz, vsiz, 
     +              trnch, kount, ni, nk )
!
        use debaexe
        use phy_options
 	use phybus
        use psizes_19
        use clip_boundary_values
!	use comrow12
        Implicit None
#include <arch_specific.hf>
!
        Integer esiz,dsiz,fsiz,vsiz,trnch,kount,ni,nk
        Real e(esiz), d(dsiz), f(fsiz), v(vsiz)
!
!
!author
!          M. QIAN (oct 2014) 
!
!
!object
!          this is the main interface subroutine for the
!          cccma physics
!
!arguments
!
!          - input -
! e        entry    input field
! d        dynamics input field
!
!          - input/output -
! f        historic variables for the physics
!
!          - output -
! v        physics tendencies and other output fields from the physics
!
!          - input -
! esiz     dimension of e
! dsiz     dimension of d
! fsiz     dimension of f
! vsiz     dimension of v
! dt       timestep  (sec.)
! trnch    slice number
! kount    timestep number
! icpu     cpu number executing slice "trnch"
! n        horizontal running length
! nk       vertical dimension
!
!
!implicites
!
!QMW#include "phy_macros_f.h"

!#include "psizes_18.cdk"
!#include "comrow12.cdk"
!#include "debaexe.cdk"
#include "setaexe.cdk"
#include "comrow12.cdk"
!
!modules
!
!     general variables:
!
      integer nik,real_i0,real_j0,nc4to8
      integer i,j,k,n,nadv,nnadv,itrick,msg,iexplvol,icutoff
      real tracp,rad2deg
      real dtadv,savemon,saverad

      integer, save :: kstart
      logical, save :: kstart_done = .false.

!
!     common blocks from spwcon10.
!
      real ww,tw,a,asq,grav,rgas,rgocp,rgoasq,cpres,rgasv,cpresv
      common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, 
     +                    rgoasq, cpres, rgasv, cpresv

      real pi,rvord,tfrez,hs,hv,daylnt
      common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt

!
!***********************************************************************
!     AUTOMATIC ARRAYS
!     wtracg and wtracgtg are internal work arrays which combine   
!     advected (from the dynamics bus) and non-advected (from the permanent
!     bus) tracers.
!***********************************************************************
!
!

        REAL :: TEMPG    (NI,NK-1)         
        REAL :: ESG      (NI,NK-1)         
        REAL :: ESTG     (NI,NK-1)         
        REAL :: UG       (NI,NK-1)         
        REAL :: VG       (NI,NK-1)         
        REAL :: WG       (NI,NK-1)         
        REAL :: OMEG     (NI,NK-1)         
!
        REAL :: SHTJ     (NI,NK)           
        REAL :: SHJ      (NI,NK-1)         
        REAL :: SGJ      (NI,NK-1)         
        REAL :: SGBJ     (NI,NK-1)         
        REAL :: DSGJ     (NI,NK-1)         
        REAL :: DSHJ     (NI,NK-1)         
!
        REAL :: QG       (NI,NK-1)         
        REAL :: QTG      (NI,NK-1)         
        REAL :: QOROW    (NI,NK-1)         
        REAL :: QADDROL  (NI,NK-1)         

        INTEGER :: JL    (NI)           
        INTEGER ::ILSL   (NI)           
        REAL :: RADJ     (NI)              
        REAL :: AREAROW  (NI)
        REAL :: DEGLON   (NI)              
        REAL :: COSJ     (NI)              
        REAL :: PRESSG   (NI)              
        REAL :: MW       (NTRAC)           
        REAL :: XG       (NI,NK-1,NTRAC  ) 
        REAL :: XTG      (NI,NK-1,NTRAC  ) 
        REAL :: XOROW    (NI,NK-1,NTRAC  ) 

        REAL :: XADDROL  (NI,NK-1,NTRAC  ) 
        REAL :: TRACNA   (NI,NK-1,NTRACNA) 
        REAL :: TRACG    (NI,NK-1,NTRACA ) 
        REAL :: WTRACG   (NI,NK-1,NTRAC  ) 
        REAL :: WTRACTG  (NI,NK-1,NTRAC  ) 

!QMW>>>
!for pla in the future
        INTEGER, PARAMETER :: NTRACP=1
        INTEGER, DIMENSION(NTRACP) :: IAIND
!QMW<<<

!QMW>>>
        INTEGER :: IVTAU
        REAL :: GTANO(NI)
!QMW<<<


!
!***********************************************************************
!
!      external bus2rowi
!
!----------------------------------------------------------------
!     Documentation of CCCma internal variables which have been added:
!
!         name       type    signification
!       ---------  -------   ------------- 
!       envelop  : logical  : orography switch.
!       gspong   : logical  : mam sponge switch.
!       gnogwdh  : logical  : orography switch.
!       gnogwdm  : logical  : orography switch.
!       lmam     : logical  : mam switch.
!       lcsw     : logical  : shortwave radiation calculation switch.
!       lclw     : logical  : longwave  radiation calculation switch.
!       lscosp   : logical  : COSP saving switch.
!
!       lev      : integer  : number of levels + 1 (uses nk + 1)
!       itrvar   : integer  : tracer variable type.
!       itraflx  : integer  : switch to indicate surface tracer flux input.
!       ntrspec  : integer  : number of spectrally-advected tracers.
!       igwd     : integer  | choice of orographic gwd scheme.
!       nazmth   : integer  | number of azimuths for non-oro (hines)scheme.
!       nhar     : integer  : number of harmonics for orographic gwd.
!       kount    : integer  : current timestep number.

!       gmt      : real     : greewich time of the day (sec)
!       dt       : real     : timestep length (= delt or delt/2)
!
!
!-------------------------------------------------------------
!
!
      real p
      integer ik
!     fonction-formule pour faciliter le calcul des indices
      ik(i,k) = (k-1)*ni + i -1

        integer indx,lght,soit

        v=0.
        call bus2rowi (f,v,d,ni,nk-1)

        call ent2per(e,esiz,f,fsiz,d,dsiz,ni,nk-1,kount,trnch)

        if(kount.ne.0) then
        do i=0, ni-1
        if(f(N_FAREROT + ik(i,IOWAT)+1).gt.0.0) then
        f(N_GTROT +ik(i,IOWAT)+1)=f(WRK_SST +i)
        endif
        enddo

        do i=0, ni-1
        f(N_SICROW +i) =f(WRK_SIC +i)
        f(N_SICNROW +i)=f(WRK_SICN +i)
        enddo
        endif

        GTANO=0.
        call apply_clipping_gt_sic_sicn(GTROT(:,IOWAT),GTANO,SICROW,
     +  SICNROW,FLNDROW,ni,1,ni,45.0,271.2)


!sic_min and t_freeze will be in the gem_setting in the future
!        call apply_clipping_gt_sic_sicn(GTROW,GTANO,SICROW,SICNROW,
!     +  FLNDROW,ni,1,ni,sic_min,t_freeze)

!***********************************************************************
!     obtain fields from dynamics bus
!     -------------------------------
        if(.not.kstart_done) then
                kstart=kount
                kstart_done = .true.
        endif

#if defined (agcm_ctem)
      if(kstart.eq.kount) then
!
! CTEM - INITIALIZE INTERCELLULAR CO2 CONCENTRATIONS TO ZERO
!
          TARTL = 0.
       FSNOWRTL = 0.
       TCANORTL = 0.
       TCANSRTL = 0.
        TBARRTL = 0.
       TBARCRTL = 0.
      TBARCSRTL = 0.
       TBARGRTL = 0.
      TBARGSRTL = 0.
      THLIQCRTL = 0.
      THLIQGRTL = 0.
        ANCSRTL = 0.
        ANCGRTL = 0.
       RMLCSRTL = 0.
       RMLCGRTL = 0.
      THICECRTL = 0.
      endif
#endif

      do k = 1,nk-1
      do i = 1,ni
         tempg(i,k) = d(tplus  +ik(i,k))
         esg  (i,k) = d(huplus +ik(i,k))
         ug   (i,k) = d(uplus  +ik(i,k))
         vg   (i,k) = d(vplus  +ik(i,k))
!         omeg (i,k) = d(omegap +ik(i,k))
         omeg (i,k) = 0.
      end do
      end do
	
      do i = 1,ni
         pressg(i) = d(p0_moins+i-1)
      end do

      do n = 1,ntraca
      call phybusindx ('TR/'//trim(adv_Tr3d_name_S(n+1))//':P','D',
     *  indx,lght,soit)
      do k = 1,nk-1
      do i = 1,ni
	tracg(i,k,n) = d(indx + ik(i,k))
      end do
      end do
      end do

      do n = 1,ntracna
      call phybusindx (trim(nadv_Tr3d_name_S(n)),'P',indx,lght,soit)
      do k = 1,nk-1
      do i = 1,ni
	tracna(i,k,n) = f(indx + ik(i,k))
      end do
      end do
      end do

!
!     fill physics tracer array from advected and non-advected
!     components in dynamic and permanent buses, respectively.  
!
      nadv=0
      nnadv=0
      do n=1,ntrac
        if(itradv(n).eq.1) then
          nadv=nadv+1
          do k=1,nk-1
          do i=1,ni
            wtracg(i,k,n)=tracg(i,k,nadv)
            mw(n)=adv_itrmw(nadv)
          end do
          end do
        else
          nnadv=nnadv+1
          do k=1,nk-1
          do i=1,ni
            wtracg(i,k,n)=tracna(i,k,nnadv)
            mw(n)=nadv_itrmw(nnadv)
          end do
          end do
        endif
      end do
!
!     * define molecular weights for physics (see mw above).
!

!
!     * define whether running with explosive volcanoes or not.
!
      iexplvol=0
      IVTAU=0
#if defined (explvol)
      IVTAU=1
      iexplvol=1
#endif

!
!     * setup for COSP.
!
#if defined (use_cosp)
!#include cosp_defs
#endif

!
!     * initial preparation.
!
      dtadv   = delt
      msg     = ilev-levs
      savemon = 1./real(ismon)
      saverad = 1./real(israd)
!
!     * initialize conservation arrays to 0..
!
      qaddrol(1:ni,1:ilev)   =0.0
      xaddrol(1:ni,1:ilev, :)=0.0

!
!     real (i,j) positions corresponding to tile(i=1)
!
!      real_i0 = left_corner(1) ; real_j0 = left_corner(2)+trnch-1
      real_i0 = leftbot_i0 ; real_j0 = leftbot_j0+trnch-1
!
!       calculate relevant arrays, to be passed to physics..
!
      rad2deg=180./pi
      do i=0,ni-1
         radj  (i+1)  = f(dlat+i)
         arearow(i+1) = f(dxdy+i)*f(N_FLNDROW+i)
         jl    (i+1)  = real_j0
         ilsl  (i+1)  = real_i0+i
         deglon(i+1)  = f(dlon+i)*rad2deg
         cosj  (i+1)  = cos(radj(i+1))
      end do

      estg    = 0.
      wtractg = 0.
!
!     level information
!
! "h" means thermodynamic and "g" means momentum.
! "shj" means mid-layer for thermo and "sgj" means mid-layer for momentum.
! "t" means top interface and "b" means bottom interface.
!
!The hyb from gem_setting is associated to dyn-mid, or thermo-top

!option 1
	do i=1,ni
	do k=nk-1,1,-1
	sgj(i,k)=d(sigm +ik(i,k))/d(p0_moins+i-1)
        shj(i,k)=d(sigt +ik(i,k))/d(p0_moins+i-1)
        sgbj(i,k)=shj(i,k)
        shtj(i,k)=sgj(i,k)
	enddo
	sgbj(i,nk-1)=1.
        shtj(i,nk)=1.
        shtj(i,1)=ptoit/d(p0_moins+i-1)
	enddo
!end of option 1

!option 2
!        do i=1,ni
!        do k=nk-1,1,-1
!        sgj(i,k)=d(sigm +ik(i,k))/d(p0_moins+i-1)
!        shj(i,k)=d(sigt +ik(i,k))/d(p0_moins+i-1)
!        enddo
!        enddo

!        do i=1,ni
!        do k=nk-1,2,-1
!	shtj(i,k)=sqrt(shj(i,k)*shj(i,k-1))
!	enddo
!        shtj(i,nk)=1.
!        shtj(i,1)=ptoit/d(p0_moins+i-1)
!	enddo

!        do i=1,ni
!        do k=nk-2,1,-1
!        sgbj(i,k)=sqrt(sgj(i,k)*sgj(i,k+1))
!        enddo
!        sgbj(i,nk-1)=1.
!        enddo
!end of option 2

      do i=1,ni
         dsgj(i,1) = sgbj(i,1) - shtj(i,1)
         dshj(i,1) = shtj(i,2) - shtj(i,1)
      end do
!
      do k=2,nk-1
      do i=1,ni
         dsgj(i,k) = sgbj(i,k)  - sgbj(i,k-1)
         dshj(i,k) = shtj(i,k+1)- shtj(i,k)
      end do
      end do
!
!     store RPN vertical velocity/P in CCCM diagnostic field.
!
      do k=1,nk-1
      do i=1,ni
         p            = pressg(i)*shj(i,k)
         wg     (i,k) = -1.*(rgas*tempg(i,k)/(p*grav)) * omeg(i,k)
         ometrow(i,k) = omeg(i,k)
      end do
      end do

	qg=esg
	xg=wtracg

	tmin=0.

      if(any(qg.lt.0.0)) then
              write(*,*) "STOP due to negative HU"
              stop
      endif

          do k=1,nk-1
          do i=1,ni
          qaddrol(i,k)=max(qmin-qg(i,k),0.)
          qg(i,k)=max(qg(i,k),qmin)
          enddo
          enddo
!
          do n=1,ntrac
          do k=1,nk-1
          do i=1,ni
          xaddrol(i,k,n)=max(tmin(n)-xg(i,k,n),0.)
          xg(i,k,n)=max(xg(i,k,n),tmin(n))
          enddo
          enddo
          enddo

!
!     perform physics calculations.
!

      call physici(trnch,                                              
     1      qg,  tempg,     xg,     ug,     vg, pressg, wg,             
     2   qorow,  xorow,                                                 
     3     qtg,  v(tphytd), xtg,  v(uphytd), v(vphytd),                 
     4     sgj,    shj,   sgbj,   shtj,   dsgj,   dshj,                 
     5    radj,   arearow, ilsl,     jl, deglon,                     
     6 envelop,   igwd, gspong,gnogwds,gnogwdh,gnogwdm,  ncdim,  nadim, 
     7  nazmth,   nhar,                                                 
     8    delt,  dtadv,   iday,   lday,   mday,  mdayt,   incd,        
     9    lmam,   lcsw,   lclw, lscosp,                                 
     A    icsw,   isgg,  isbeg,  israd,  ismon,   ishf,   iexplvol,     
     +    ivtau, 
     B    kstart,  kount,    gmt,  moist, 
     C      nk,      1, ni,    
     D   itrac,itraflx,                                                 
     E  itradv, itrphs, itrlvs, itrlvf, itrwet, itrcch, itrdry,         
     F  iaind,ntracp,itrsrf,contrac,mw,tmin)
!======================================================================
          do k=1,nk-1
          do i=1,ni
             qorow  (i,k) = qorow(i,k) - qaddrol(i,k)
             qaddrol(i,k) = 0.
          enddo
          enddo
! 
        do n=1,ntrac
            do k=1,nk-1
            do i=1,ni
              xorow  (i,k,n) = xorow(i,k,n) - xaddrol(i,k,n)
              xaddrol(i,k,n) = 0.
            enddo
            enddo
        enddo
!
!***********************************************************************
!     Definir les tendances totales passees a la dynamique
!     ----------------------------------------------------
!***********************************************************************
!
!     Store moisture tendency into volatile bus.
!
!
!QMW      do k = 1,nk-1
!QMW      do i = 1,ni
!QMW        v(huphytd +ik(i,k)) = estg(i,k)
!QMW      end do
!QMW      end do
!
!     Definir les tendances au niveau nk pour qu'on y retrouve
!     les valeurs diagnostiques de UU,VV,HU et TT
!
!QMW      do i=1,ni
!QMW         v(huphytd+ik(i,nk)) = (sfcqrow(i) - d(huplus+ik(i,nk)))/delt
!QMW         v(tphytd +ik(i,nk)) = (sfctrow(i) - d(tplus +ik(i,nk)))/delt
!QMW         v(uphytd +ik(i,nk)) = (sfcurow(i) - d(uplus +ik(i,nk)))/delt
!QMW         v(vphytd +ik(i,nk)) = (sfcvrow(i) - d(vplus +ik(i,nk)))/delt
!QMW      enddo

!
!QMW      do k = 1,nk-1
!QMW      do i = 1,ni
!QMW        wtractg(i,k,irhu)  = v(huphytd +ik(i,k))
!QMW      end do
!QMW      end do


	do k=1,nk-1
	do i=1,ni
	d(tplus+ik(i,k))=d(tplus+ik(i,k))+v(tphytd+ik(i,k))*delt
        d(uplus+ik(i,k))=d(uplus+ik(i,k))+v(uphytd+ik(i,k))*delt
        d(vplus+ik(i,k))=d(vplus+ik(i,k))+v(vphytd+ik(i,k))*delt
	enddo
	enddo

      call phybusindx ('TR/'//trim(adv_Tr3d_name_S(1))//':P','D',
     *  indx,lght,soit)
      do k = 1,nk-1
      do i = 1,ni
!       d(indx + ik(i,k))=d(indx + ik(i,k))+v(huphytd+ik(i,k))*delt
        d(indx + ik(i,k))= qorow(i,k)
      end do
      end do

      do n = 1,ntraca
      call phybusindx ('TR/'//trim(adv_Tr3d_name_S(n+1))//':P','D',
     *     indx,lght,soit)
      do k = 1,nk-1
      do i = 1,ni
!       d(indx + ik(i,k))=d(indx + ik(i,k))+wtractg(i,k,n)*delt
	d(indx + ik(i,k))= xorow(i,k,n)
      end do
      end do
      end do

      do n = 1,ntracna
      call phybusindx (trim(nadv_Tr3d_name_S(n)),'P',indx,lght,soit)
      do k = 1,nk-1
      do i = 1,ni
!         f(indx + ik(i,k))=f(indx + ik(i,k))+wtractg(i,k,n+ntraca)*delt
	f(indx + ik(i,k))= xorow(i,k,n+ntraca)
      end do
      end do
      end do


      return

!
!----------------------------------------------------------------
!
      End Subroutine phyexe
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
