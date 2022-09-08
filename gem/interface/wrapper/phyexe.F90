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

module phyexe
   private
   public :: phyexe1

contains

!/@*
subroutine phyexe1(dbus, fbus, vbus, trnch, kount, ni, nk)
  !
  use phy_options
  use phybus
  use em_scenarios_defs, only : ivtau
  use agcm_types_mod,    only : phys_arrays_type
  use agcm_types_mod,    only : phys_options
  use physics_mod,       only : physici
  use tracers_info_mod,  only : modl_tracers
  use phys_consts,       only : pi, grav, rgas
  use gem_wrapper_mod,   only : indxa, indxna, lcl_i0, lcl_j0, ptoit, ismon, gmt, &
                                phys_step_kount
  use cosp_defs,         only : allocate_cosp_acc_arrays, allocate_cosp_swath_acc_arrays, &
                                deallocate_cosp_acc_arrays, deallocate_cosp_swath_acc_arrays, &
                                nceres, misr_n_cth, &
                                a_nummodistaubins, a_nummodispressurebins, &
                                a_nummodisreffliqbins, a_nummodisrefficebins
  use phys_arrays_constructor_mod, only : phys_arrays_constructor

! Dimensions that are defined in other modules
  use psizes_19, only : ignd, nxloc
  use msizes,    only : ilev, ntrac, ntraca, ntracn, ntld
  implicit none
  !
  integer :: trnch !<
  integer :: kount !<
  integer :: ni !<
  integer :: nk !<
  real, dimension(:), pointer, contiguous :: dbus !<
  real, dimension(:), pointer, contiguous :: fbus !<
  real, dimension(:), pointer, contiguous :: vbus !<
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
  ! dbus     dynamics input field
  !
  !          - input/output -
  ! fbus     historic variables for the physics
  !
  !          - output -
  ! vbus     physics tendencies and other output fields from the physics
  !
  !          - input -
  ! trnch    slice number
  ! kount    timestep number
  ! n        horizontal running length
  ! nk       vertical dimension
  !
  !
  ! implicites
  !
  ! modules
  type(phys_arrays_type) :: phys_arrays
  !
  !     general variables:
  !
  integer :: i !<
  integer :: k !<
  integer :: n !<
  integer :: nn !<
  real :: tracp !<
  real :: rad2deg !<
  real :: dtadv !<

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
  !
  real, dimension(ni,nk) :: shtj !<
  real :: shj      (ni,nk-1) !<
  real :: sgj      (ni,nk-1) !<
  real :: sgbj     (ni,nk-1) !<
  real :: dsgj     (ni,nk-1) !<
  real :: dshj     (ni,nk-1) !<
  !
  real :: ttg      (ni,nk-1) !<
  real :: utg      (ni,nk-1) !<
  real :: vtg      (ni,nk-1) !<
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
  !       lcsw     : logical  : shortwave radiation calculation switch.
  !       lclw     : logical  : longwave  radiation calculation switch.
  !       lscosp   : logical  : cosp saving switch.
  !
  !       lev      : integer  : number of levels + 1 (uses nk + 1)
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

!  Workarounds for integer-values isndrot and igdrrot
  nullify(isndrot_fp) ; isndrot_fp(1:ni,1:ntld,1:ignd) => fbus(n_isndrot:)
  nullify(igdrrot_fp) ; igdrrot_fp(1:ni,1:ntld) => fbus(n_igdrrot:)
  nullify(iseedrow_fp) ; iseedrow_fp(1:ni,1:4) => fbus(n_iseedrow:)

  ! Point the Physics arrays to the appropriate locations on the permanent bus
  call phys_arrays_constructor(phys_arrays, fbus, vbus, igdrrot_fp, isndrot_fp, iseedrow_fp)

  if (.not. debug_mem_l) vbus = 0.0

  call phystepinit(phys_arrays, ni, nk, phys_step_kount, trnch)

  ! Set the minimum concentration for the non-advected tracers
  if (kount == 0) then
     do n = 1, ntracn
        nn = indxna(n)
        indx = tr_bus_offset(nn)
        do k = 1, nk
           do i = 1, ni
              fbus(indx + ik(i,k)) = modl_tracers(nn) % tmin
           end do
        end do
     end do
  end if

  !***********************************************************************
  !     obtain fields from dynamics bus
  !     -------------------------------
  do k = 1,nk-1
    do i = 1,ni
      tempg(i,k) = dbus(tplus  +ik(i,k))
      esg  (i,k) = dbus(huplus +ik(i,k))
      ug   (i,k) = dbus(uplus  +ik(i,k))
      vg   (i,k) = dbus(vplus  +ik(i,k))
      wg   (i,k) = dbus(wplus  +ik(i,k))
    end do
  end do

  do i = 1,ni
    pressg(i) = dbus(p0_plus+i-1)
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
           xg(i, k, nn) = dbus(indx + ik(i,k))
        end do
     end do
  end do

  do n = 1, ntracn
     nn = indxna(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
           xg(i, k, nn) = fbus(indx + ik(i,k))
        end do
     end do
  end do
  !
  !     * setup for cosp.
  !
  if (phys_options%use_cosp) then
     call allocate_cosp_acc_arrays(ni, nk - 1, nxloc,  &
                                   nceres, misr_n_cth, &
                                   a_nummodistaubins, &
                                   a_nummodispressurebins, &
                                   a_nummodisreffliqbins, &
                                   a_nummodisrefficebins)
      call allocate_cosp_swath_acc_arrays(ni, nk - 1, nxloc, nceres)
  end if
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
    radj  (i+1)  = fbus(dlat+i)
    arearow(i+1) = fbus(dxdy+i)*fbus(n_flndrow+i)
    jl    (i+1)  = real(lcl_j0 + trnch - 1)
    ilsl  (i+1)  = real(lcl_i0 + i)
    deglon(i+1)  = fbus(dlon+i)*rad2deg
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
  do i = 1, ni
     do k = nk-1, 1, -1
        sgj(i, k) = dbus(sigm +ik(i, k)) / pressg(i)
        shj(i, k) = dbus(sigt +ik(i, k)) / pressg(i)
        sgbj(i, k) = shj(i, k)
     !   shtj(i, k) = sgj(i, k)
     end do
     sgbj(i, nk - 1) = 1.0
     ! shtj(i, nk) = 1.0
     ! shtj(i, 1)  = ptoit / pressg(i)
  end do

  ! calculte sigma(shtj) at flux levels
  do i = 1, ni
     shtj(i, 1) = shj(i, 1) * sqrt(shj(i, 1) / shj(i, 2))
     shtj(i, nk) = 1.0
  end do
  do k = 2, nk - 1
     do i = 1, ni
        shtj(i, k) = sqrt(shj(i, k-1) * shj(i, k))
     end do
  end do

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
      p                        = pressg(i)*shj(i,k)
      phys_arrays%ometrow(i,k) = -1. * wg(i,k) * p * grav / (rgas*tempg(i,k))
    end do
  end do

  qg = esg

! if(any(qg < 0.0)) then
!   write(*,*) "STOP due to negative HU"
!   stop
! endif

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
  ttg = 0.0
  utg = 0.0
  vtg = 0.0

  call physici(trnch, qg, tempg, xg, ug, vg, pressg, wg, qorow, xorow,        &
               qtg, ttg, xtg,  utg, vtg,                                      &
               sgj, shj, sgbj, shtj, dsgj, dshj,                              &
               radj, arearow, ilsl, jl, deglon, envelop,                      &
               gspong, gnogwds, gnogwdh, gnogwdm, ncdim, nadim, nazmth, nhar, &
               lcsw, lclw, lscosp, icsw, isbeg, israd, ismon, ishf, ivtau,    &
               dtadv, kount, gmt, nk, 1, ni, itrac, phys_arrays)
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
      dbus(tplus+ik(i,k)) = dbus(tplus+ik(i,k)) + ttg(i,k) * delt
      dbus(uplus+ik(i,k)) = dbus(uplus+ik(i,k)) + utg(i,k) * delt
      dbus(vplus+ik(i,k)) = dbus(vplus+ik(i,k)) + vtg(i,k) * delt
    end do
  end do

  do i=1,ni
     dbus(tplus+ik(i, nk))  = fbus(n_strol + i -1)
     dbus(huplus+ik(i, nk)) = fbus(n_sq3hrow + i -1)
     dbus(uplus+ik(i, nk))  = fbus(n_surol + i -1)
     dbus(vplus+ik(i, nk))  = fbus(n_svrol + i -1)
  end do

  do k = 1,nk-1
    do i = 1,ni
      ! d(huplus + ik(i,k))=d(indx + ik(i,k))+v(huphytd+ik(i,k))*delt
      dbus(huplus + ik(i,k))= qorow(i,k)
    end do
  end do

  do n = 1,ntraca
     nn = indxa(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
        !       d(indx + ik(i,k))=d(indx + ik(i,k))+xtg(i,k,nn)*delt
           dbus(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

  do n = 1, ntracn
     nn = indxna(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
        !         f(indx + ik(i,k))=f(indx + ik(i,k))+xtg(i,k,nn)*delt
           fbus(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

  if (phys_options%use_cosp) then
     call deallocate_cosp_acc_arrays()
     call deallocate_cosp_swath_acc_arrays()
  end if

! Restore integer valued phys_mpi types back to FP bus locations
  isndrot_fp = real(phys_arrays%isndrot)
  igdrrot_fp = real(phys_arrays%igdrrot)
  deallocate(phys_arrays%isndrot)
  deallocate(phys_arrays%igdrrot)

  return

  !
  !----------------------------------------------------------------
  !
end subroutine phyexe1

end module phyexe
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
