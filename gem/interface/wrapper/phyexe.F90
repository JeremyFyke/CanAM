!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
!-------------------------------------- licence begin ------------------------------------
! environment canada - atmospheric science and technology license/disclaimer,
!                     version 3; last modified: may 7, 2008.
! this is free but copyrighted software; you can use/redistribute/modify it under the terms
! of the environment canada - atmospheric science and technology license/disclaimer
! version 3 or (at your option) any later version that should be found at:
! http://collaboration.cmc.ec.gc.ca/science/rpn.comm/license.html
!
! this software is distributed in the hope that it will be useful, but without any warranty
! without even the implied warranty of merchantability or fitness for a particular purpose.
! see the above mentioned license/disclaimer for more details.
! you should have received a copy of the license/disclaimer along with this software
! if not, you can write to: ec-rpn comm group, 2121 transcanada, suite 500, dorval (quebec),
! canada, h9p 1j3; or send e-mail to service.rpn@ec.gc.ca
!-------------------------------------- licence end --------------------------------------
!** s/p phyexe

#include "cppdef_config.h"

subroutine phyexe (e   ,   d,    f,    v, &
                 esiz,dsiz, fsiz, vsiz,   &
                 trnch, kount, ni, nk)
  !
  use debaexe
  use phy_options
  use phybus
  use psizes_19
  use clip_boundary_values
  !       use comrow12
  implicit none
#include <arch_specific.hf>
  !
  integer :: esiz !<
  integer :: dsiz !<
  integer :: fsiz !<
  integer :: vsiz !<
  integer :: trnch !<
  integer :: kount !<
  integer :: ni !<
  integer :: nk !<
  real :: e(esiz) !<
  real :: d(dsiz) !<
  real :: f(fsiz) !<
  real :: v(vsiz) !<
  !
  !
  ! author
  !          m. qian (oct 2014)
  !
  !
  ! object
  !          this is the main interface subroutine for the
  !          cccma physics
  !
  ! arguments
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
  ! implicites
  !
  ! qmw#include "phy_macros_f.h"

  !#include "psizes_18.cdk"
  !#include "comrow12.cdk"
  !#include "debaexe.cdk"
#include "setaexe.cdk"
#include "comrow12.cdk"
  !
  ! modules
  !
  !     general variables:
  !
  integer :: nik !<
  integer :: real_i0 !<
  integer :: real_j0 !<
  integer :: nc4to8 !<
  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer :: n !<
  integer :: nadv !<
  integer :: nnadv !<
  integer :: itrick !<
  integer :: msg !<
  integer :: iexplvol !<
  integer :: icutoff !<
  real :: tracp !<
  real :: rad2deg !<
  real :: dtadv !<
  real :: savemon !<
  real :: saverad !<

  integer, save :: kstart !<
  logical, save :: kstart_done = .false. !<

  !
  !     common blocks from spwcon10.
  !
  real :: ww !<
  real :: tw !<
  real :: a !<
  real :: asq !<
  real :: grav !<
  real :: rgas !<
  real :: rgocp !<
  real :: rgoasq !<
  real :: cpres !<
  real :: rgasv !<
  real :: cpresv !<
  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                       rgoasq, cpres, rgasv, cpresv

  real :: pi !<
  real :: rvord !<
  real :: tfrez !<
  real :: hs !<
  real :: hv !<
  real :: daylnt !<
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt

  !
  !***********************************************************************
  !     automatic arrays
  !     wtracg and wtracgtg are internal work arrays which combine
  !     advected (from the dynamics bus) and non-advected (from the permanent
  !     bus) tracers.
  !***********************************************************************
  !
  !

  real :: tempg    (ni,nk-1) !<
  real :: esg      (ni,nk-1) !<
  real :: estg     (ni,nk-1) !<
  real :: ug       (ni,nk-1) !<
  real :: vg       (ni,nk-1) !<
  real :: wg       (ni,nk-1) !<
  real :: omeg     (ni,nk-1) !<
  !
  real, dimension(ni,nk) :: shtj !<
  real :: shj      (ni,nk-1) !<
  real :: sgj      (ni,nk-1) !<
  real :: sgbj     (ni,nk-1) !<
  real :: dsgj     (ni,nk-1) !<
  real :: dshj     (ni,nk-1) !<
  !
  real :: qg       (ni,nk-1) !<
  real :: qtg      (ni,nk-1) !<
  real :: qorow    (ni,nk-1) !<
  real :: qaddrol  (ni,nk-1) !<

  integer, dimension(ni) :: jl !<
  integer, dimension(ni) :: ilsl !<
  real, dimension(ni) :: radj !<
  real, dimension(ni) :: arearow !<
  real, dimension(ni) :: deglon !<
  real, dimension(ni) :: cosj !<
  real, dimension(ni) :: pressg !<
  real, dimension(ntrac) :: mw !<
  real :: xg       (ni,nk-1,ntrac) !<
  real :: xtg      (ni,nk-1,ntrac) !<
  real :: xorow    (ni,nk-1,ntrac) !<

  real :: xaddrol  (ni,nk-1,ntrac) !<
  real :: tracna   (ni,nk-1,ntracna) !<
  real :: tracg    (ni,nk-1,ntraca) !<
  real :: wtracg   (ni,nk-1,ntrac) !<
  real :: wtractg  (ni,nk-1,ntrac) !<

  ! qmw>>>
  ! for pla in the future
  integer, parameter :: ntracp=1 !<
  integer, dimension(ntracp) :: iaind !<
  ! qmw<<<

  ! qmw>>>
  integer :: ivtau !<
  real, dimension(ni) :: gtano !<
  ! qmw<<<


  !
  !***********************************************************************
  !
  !      external bus2rowi
  !
  !----------------------------------------------------------------
  !     documentation of cccma internal variables which have been added:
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
  !       lscosp   : logical  : cosp saving switch.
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
  real :: p !<
  integer :: ik !<
  !     fonction-formule pour faciliter le calcul des indices
  ik(i,k) = (k-1)*ni + i -1

  integer :: indx !<
  integer :: lght !<
  integer :: soit !<

  v=0.
  call bus2rowi (f,v,d,ni,nk-1)

  call ent2per(e,esiz,f,fsiz,d,dsiz,ni,nk-1,kount,trnch)

  if (kount/=0) then
    do i=0, ni-1
      if (f(n_farerot + ik(i,iowat)+1)>0.0) then
        f(n_gtrot +ik(i,iowat)+1)=f(wrk_sst +i)
      end if
    end do

    do i=0, ni-1
      f(n_sicrow +i) =f(wrk_sic +i)
      f(n_sicnrow +i)=f(wrk_sicn +i)
    end do
  end if

  gtano=0.
  call apply_clipping_gt_sic_sicn(gtrot(:,iowat),gtano,sicrow, &
     sicnrow,flndrow,ni,1,ni,45.0,271.2)


  ! sic_min and t_freeze will be in the gem_setting in the future
  !        call apply_clipping_gt_sic_sicn(gtrow,gtano,sicrow,sicnrow,
  !     +  flndrow,ni,1,ni,sic_min,t_freeze)

  !***********************************************************************
  !     obtain fields from dynamics bus
  !     -------------------------------
  if (.not.kstart_done) then
    kstart=kount
    kstart_done = .true.
  end if

#if defined (agcm_ctem)
      if (kstart==kount) then
!
! ctem - initialize intercellular co2 concentrations to zero
!
          tartl = 0.
       fsnowrtl = 0.
       tcanortl = 0.
       tcansrtl = 0.
        tbarrtl = 0.
       tbarcrtl = 0.
      tbarcsrtl = 0.
       tbargrtl = 0.
      tbargsrtl = 0.
      thliqcrtl = 0.
      thliqgrtl = 0.
        ancsrtl = 0.
        ancgrtl = 0.
       rmlcsrtl = 0.
       rmlcgrtl = 0.
      thicecrtl = 0.
      end if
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
    call phybusindx ('TR/'//trim(adv_tr3d_name_s(n+1))//':P','D', &
       indx,lght,soit)
    do k = 1,nk-1
      do i = 1,ni
        tracg(i,k,n) = d(indx + ik(i,k))
      end do
    end do
  end do

  do n = 1,ntracna
    call phybusindx (trim(nadv_tr3d_name_s(n)),'P',indx,lght,soit)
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
    if (itradv(n)==1) then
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
    end if
  end do
  !
  !     * define molecular weights for physics (see mw above).
  !

  !
  !     * define whether running with explosive volcanoes or not.
  !
  iexplvol=0
  ivtau=0
#if defined (explvol)
      ivtau=1
      iexplvol=1
#endif

  !
  !     * setup for cosp.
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
    arearow(i+1) = f(dxdy+i)*f(n_flndrow+i)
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
  ! the hyb from gem_setting is associated to dyn-mid, or thermo-top

  ! option 1
  do i=1,ni
    do k=nk-1,1,-1
      sgj(i,k)=d(sigm +ik(i,k))/d(p0_moins+i-1)
      shj(i,k)=d(sigt +ik(i,k))/d(p0_moins+i-1)
      sgbj(i,k)=shj(i,k)
      shtj(i,k)=sgj(i,k)
    end do
    sgbj(i,nk-1)=1.
    shtj(i,nk)=1.
    shtj(i,1)=ptoit/d(p0_moins+i-1)
  end do
  ! end of option 1

  ! option 2
  !        do i=1,ni
  !        do k=nk-1,1,-1
  !        sgj(i,k)=d(sigm +ik(i,k))/d(p0_moins+i-1)
  !        shj(i,k)=d(sigt +ik(i,k))/d(p0_moins+i-1)
  !        end do
  !        end do

  !        do i=1,ni
  !        do k=nk-1,2,-1
  !       shtj(i,k)=sqrt(shj(i,k)*shj(i,k-1))
  !       end do
  !        shtj(i,nk)=1.
  !        shtj(i,1)=ptoit/d(p0_moins+i-1)
  !       end do

  !        do i=1,ni
  !        do k=nk-2,1,-1
  !        sgbj(i,k)=sqrt(sgj(i,k)*sgj(i,k+1))
  !        end do
  !        sgbj(i,nk-1)=1.
  !        end do
  ! end of option 2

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
  !     store rpn vertical velocity/p in cccm diagnostic field.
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

  if(any(qg < 0.0)) then
    write(*,*) "STOP due to negative HU"
    stop
  endif

  do k=1,nk-1
    do i=1,ni
      qaddrol(i,k)=max(qmin-qg(i,k),0.)
      qg(i,k)=max(qg(i,k),qmin)
    end do
  end do
  !
  do n=1,ntrac
    do k=1,nk-1
      do i=1,ni
        xaddrol(i,k,n)=max(tmin(n)-xg(i,k,n),0.)
        xg(i,k,n)=max(xg(i,k,n),tmin(n))
      end do
    end do
  end do

  !
  !     perform physics calculations.
  !

  call physici(trnch,                                                   &
         qg,  tempg,     xg,     ug,     vg, pressg, wg,                &
      qorow,  xorow,                                                    &
        qtg,  v(tphytd), xtg,  v(uphytd), v(vphytd),                    &
        sgj,    shj,   sgbj,   shtj,   dsgj,   dshj,                    &
       radj,   arearow, ilsl,     jl, deglon,                           &
    envelop,   igwd, gspong,gnogwds,gnogwdh,gnogwdm,  ncdim,  nadim,    &
     nazmth,   nhar,                                                    &
       delt,  dtadv,   iday,   lday,   mday,  mdayt,   incd,            &
       lmam,   lcsw,   lclw, lscosp,                                    &
       icsw,   isgg,  isbeg,  israd,  ismon,   ishf,   iexplvol,        &
       ivtau,                                                           &
       kstart,  kount,    gmt,  moist,                                  &
         nk,      1, ni,                                                &
      itrac,itraflx,                                                    &
     itradv, itrphs, itrlvs, itrlvf, itrwet, itrcch, itrdry,            &
     iaind,ntracp,itrsrf,contrac,mw,tmin)
  !======================================================================
  do k=1,nk-1
    do i=1,ni
      qorow  (i,k) = qorow(i,k) - qaddrol(i,k)
      qaddrol(i,k) = 0.
    end do
  end do
  !
  do n=1,ntrac
    do k=1,nk-1
      do i=1,ni
        xorow  (i,k,n) = xorow(i,k,n) - xaddrol(i,k,n)
        xaddrol(i,k,n) = 0.
      end do
    end do
  end do
  !
  !***********************************************************************
  !     definir les tendances totales passees a la dynamique
  !     ----------------------------------------------------
  !***********************************************************************
  !
  !     store moisture tendency into volatile bus.
  !
  !
  ! qmw      do k = 1,nk-1
  ! qmw      do i = 1,ni
  ! qmw        v(huphytd +ik(i,k)) = estg(i,k)
  ! qmw      end do
  ! qmw      end do
  !
  !     Definir les tendances au niveau nk pour qu'on y retrouve
  !     les valeurs diagnostiques de uu,vv,hu et tt
  !
  ! qmw      do i=1,ni
  ! qmw         v(huphytd+ik(i,nk)) = (sfcqrow(i) - d(huplus+ik(i,nk)))/delt
  ! qmw         v(tphytd +ik(i,nk)) = (sfctrow(i) - d(tplus +ik(i,nk)))/delt
  ! qmw         v(uphytd +ik(i,nk)) = (sfcurow(i) - d(uplus +ik(i,nk)))/delt
  ! qmw         v(vphytd +ik(i,nk)) = (sfcvrow(i) - d(vplus +ik(i,nk)))/delt
  ! qmw      end do

  !
  ! qmw      do k = 1,nk-1
  ! qmw      do i = 1,ni
  ! qmw        wtractg(i,k,irhu)  = v(huphytd +ik(i,k))
  ! qmw      end do
  ! qmw      end do


  do k=1,nk-1
    do i=1,ni
      d(tplus+ik(i,k))=d(tplus+ik(i,k))+v(tphytd+ik(i,k))*delt
      d(uplus+ik(i,k))=d(uplus+ik(i,k))+v(uphytd+ik(i,k))*delt
      d(vplus+ik(i,k))=d(vplus+ik(i,k))+v(vphytd+ik(i,k))*delt
    end do
  end do

  call phybusindx ('TR/'//trim(adv_tr3d_name_s(1))//':P','D', &
     indx,lght,soit)
  do k = 1,nk-1
    do i = 1,ni
      !       d(indx + ik(i,k))=d(indx + ik(i,k))+v(huphytd+ik(i,k))*delt
      d(indx + ik(i,k))= qorow(i,k)
    end do
  end do

  do n = 1,ntraca
    call phybusindx ('TR/'//trim(adv_tr3d_name_s(n+1))//':P','D', &
          indx,lght,soit)
    do k = 1,nk-1
      do i = 1,ni
        !       d(indx + ik(i,k))=d(indx + ik(i,k))+wtractg(i,k,n)*delt
        d(indx + ik(i,k))= xorow(i,k,n)
      end do
    end do
  end do

  do n = 1,ntracna
    call phybusindx (trim(nadv_tr3d_name_s(n)),'P',indx,lght,soit)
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
end subroutine phyexe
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
