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

subroutine phyexe (d, f, v, dsiz, fsiz, vsiz, trnch, kount, ni, nk)
  !
  use phy_options
  use phybus
  use em_scenarios_defs, only : ivtau
  use phys_arrays_mod, only : phys_arrays_type
  use agcm_types_mod, only : options => phys_options
  use physics_mod,  only : physici
  use tracers_info_mod, only: modl_tracers
  use gem_wrapper_mod, only : indxa, indxna, lcl_i0, lcl_j0, ptoit, kstart
! Dimensions that are defined in other modules
  use psizes_19, only : ignd
  use msizes,    only : ilev, levs, ntrac, ntraca, ntracn, ntld
  implicit none
  !
  integer :: dsiz !<
  integer :: fsiz !<
  integer :: vsiz !<
  integer :: trnch !<
  integer :: kount !<
  integer :: ni !<
  integer :: nk !<
  real :: d(dsiz) !<
  real, target :: f(fsiz) !<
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
  ! d        dynamics input field
  !
  !          - input/output -
  ! f        historic variables for the physics
  !
  !          - output -
  ! v        physics tendencies and other output fields from the physics
  !
  !          - input -
  ! dsiz     dimension of d
  ! fsiz     dimension of f
  ! vsiz     dimension of v
  ! trnch    slice number
  ! kount    timestep number
  ! n        horizontal running length
  ! nk       vertical dimension
  !
  !
  ! implicites
  !
#include "setaexe.cdk"
  !
  ! modules
  type(phys_arrays_type) :: phys_arrays
  !
  !     general variables:
  !
  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer :: n !<
  integer :: nn !<
  integer :: iexplvol !<
  real :: tracp !<
  real :: rad2deg !<
  real :: dtadv !<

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

  integer :: iosic
  integer :: iowat
  integer :: irlic
  integer :: irlwt
  integer :: iulak
  common /istind/ iulak, irlwt, irlic, iowat, iosic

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
  real :: xg       (ni,nk-1,ntrac) !<
  real :: xtg      (ni,nk-1,ntrac) !<
  real :: xorow    (ni,nk-1,ntrac) !<

  real :: xaddrol  (ni,nk-1,ntrac) !<

  real, pointer, dimension(:, :, :) :: isndrot_fp
  real, pointer, dimension(:, :)    :: igdrrot_fp
  real, pointer, dimension(:, :)    :: iseedrow_fp
  real, pointer, dimension(:)       :: kthrol_fp

  !
  !***********************************************************************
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

!  Workarounds for integer-values isndrot and igdrrot
  nullify(isndrot_fp) ; isndrot_fp(1:ni,1:ntld,1:ignd) => f(n_isndrot:)
  nullify(igdrrot_fp) ; igdrrot_fp(1:ni,1:ntld) => f(n_igdrrot:)
  nullify(iseedrow_fp) ; iseedrow_fp(1:ni,1:4) => f(n_iseedrow:)

  ! Point the Physics arrays to the appropriate locations on the permanent bus
  call phys_arrays%constructor(f, fsiz, igdrrot_fp, isndrot_fp, iseedrow_fp)

  if (kount == 0) then
     do n = 1, ntraca
        nn = indxa(n)
        indx = tr_bus_offset(nn)
        do k = 1, nk
           do i = 1, ni
              d(indx + ik(i,k)) = 1.e-20
           end do
        end do
     end do

     do n = 1, ntracn
        nn = indxna(n)
        indx = tr_bus_offset(nn)
        do k = 1, nk
           do i = 1, ni
              f(indx + ik(i,k)) = 1.e-20
           end do
        end do
     end do

  else

     do i = 1, ni
        if (phys_arrays%farerot(i, iowat) > 0.0) then
           phys_arrays%gtrot(i, iowat) = f(wrk_sst +i - 1)
        end if
     end do

  end if

  call phystepinit(phys_arrays, ni, nk, kount, trnch)

  !***********************************************************************
  !     obtain fields from dynamics bus
  !     -------------------------------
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
    pressg(i) = d(p0_plus+i-1)
  end do

  !
  !     fill physics tracer array from advected and non-advected
  !     components in dynamic and permanent buses, respectively.
  !
  do n = 1, ntraca
     nn = indxa(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
           xg(i, k, nn) = d(indx + ik(i,k))
        end do
     end do
  end do

  do n = 1, ntracn
     nn = indxna(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
           xg(i, k, nn) = f(indx + ik(i,k))
        end do
     end do
  end do

  !
  !     * define whether running with explosive volcanoes or not.
  !
  if (options%explvol) then
     iexplvol=1
  else
     iexplvol=0
  end if
  !
  !     * setup for cosp.
  !
!#if defined (use_cosp)
!#include cosp_defs
!#endif

  !
  !     * initial preparation.
  !
  dtadv   = delt
  !
  !     * initialize conservation arrays to 0..
  !
  qaddrol(1:ni,1:ilev)   =0.0
  xaddrol(1:ni,1:ilev, :)=0.0

  !
  !     real (i,j) positions corresponding to tile(i=1)
  !
  !       calculate relevant arrays, to be passed to physics..
  !
  rad2deg=180./pi
  do i=0,ni-1
    radj  (i+1)  = f(dlat+i)
    arearow(i+1) = f(dxdy+i)*f(n_flndrow+i)
    jl    (i+1)  = real(lcl_j0 + trnch - 1)
    ilsl  (i+1)  = real(lcl_i0 + i)
    deglon(i+1)  = f(dlon+i)*rad2deg
    cosj  (i+1)  = cos(radj(i+1))
  end do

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
      sgj(i,k)=d(sigm +ik(i,k))/pressg(i)
      shj(i,k)=d(sigt +ik(i,k))/pressg(i)
      sgbj(i,k)=shj(i,k)
      shtj(i,k)=sgj(i,k)
    end do
    sgbj(i,nk-1)=1.
    shtj(i,nk)=1.
    shtj(i,1)=ptoit/pressg(i)
  end do
  ! end of option 1

  ! option 2
  !        do i=1,ni
  !        do k=nk-1,1,-1
  !        sgj(i,k)=d(sigm +ik(i,k))/pressg(i)
  !        shj(i,k)=d(sigt +ik(i,k))/pressg(i)
  !        end do
  !        end do

  !        do i=1,ni
  !        do k=nk-1,2,-1
  !       shtj(i,k)=sqrt(shj(i,k)*shj(i,k-1))
  !       end do
  !        shtj(i,nk)=1.
  !        shtj(i,1)=ptoit/pressg(i)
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
      phys_arrays%ometrow(i,k) = omeg(i,k)
    end do
  end do

  qg = esg

  if(any(qg < 0.0)) then
    write(*,*) "STOP due to negative HU"
    stop
  endif

  do k = 1, nk-1
    do i = 1, ni
      qaddrol(i,k) = max(qmin - qg(i,k),0.)
      qg(i,k) = max(qg(i,k), qmin)
    end do
  end do
  !
  do n = 1, ntrac
    do k = 1, nk-1
      do i = 1, ni
        xaddrol(i,k,n) = max(modl_tracers(n)%tmin - xg(i,k,n), 0.)
        xg(i,k,n) = max(xg(i,k,n), modl_tracers(n)%tmin)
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
       kstart,  kount,    gmt,                                          &
         nk,      1, ni,  itrac, phys_arrays)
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

  do k=1,nk-1
    do i=1,ni
      d(tplus+ik(i,k)) = d(tplus+ik(i,k)) + v(tphytd+ik(i,k)) * delt
      d(uplus+ik(i,k)) = d(uplus+ik(i,k)) + v(uphytd+ik(i,k)) * delt
      d(vplus+ik(i,k)) = d(vplus+ik(i,k)) + v(vphytd+ik(i,k)) * delt
    end do
  end do

  do i=1,ni
     d(tplus+ik(i, nk))  = f(n_strow + i -1)
     d(huplus+ik(i, nk)) = f(n_sqrow + i -1)
     d(uplus+ik(i, nk))  = f(n_surow + i -1)
     d(vplus+ik(i, nk))  = f(n_svrow + i -1)
  end do

  do k = 1,nk-1
    do i = 1,ni
      ! d(huplus + ik(i,k))=d(indx + ik(i,k))+v(huphytd+ik(i,k))*delt
      d(huplus + ik(i,k))= qorow(i,k)
    end do
  end do

  do n = 1,ntraca
     nn = indxa(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
        !       d(indx + ik(i,k))=d(indx + ik(i,k))+xtg(i,k,nn)*delt
           d(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

  do n = 1, ntracn
     nn = indxna(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
        !         f(indx + ik(i,k))=f(indx + ik(i,k))+xtg(i,k,nn)*delt
           f(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

! Restore integer valued phys_mpi types back to FP bus locations
  isndrot_fp = real(phys_arrays%isndrot)
  igdrrot_fp = real(phys_arrays%igdrrot)
  deallocate(phys_arrays%isndrot)
  deallocate(phys_arrays%igdrrot)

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
