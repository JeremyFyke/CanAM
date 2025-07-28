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
  use phy_options,       only : debug_mem_l, delt, cplocn_l
  use phybus
  use agcm_types_mod,    only : phys_arrays_type
  use agcm_types_mod,    only : phys_diag, phys_options
  use physics_mod,       only : physici
  use tracers_info_mod,  only : modl_tracers, indxa, indxna, ico2
  use phys_consts,       only : pi, grav, rgas
  use tracers_defs_mod,  only : qmin, tr_monot
  use times_mod,         only : phys_kount => kount
  use tileinfo_mod,      only : iowat, iosic, iulak
  use cosp_defs,         only : allocate_cosp_acc_arrays, allocate_cosp_swath_acc_arrays, &
                                deallocate_cosp_acc_arrays, deallocate_cosp_swath_acc_arrays, &
                                nceres, misr_n_cth, &
                                a_nummodistaubins, a_nummodispressurebins, &
                                a_nummodisreffliqbins, a_nummodisrefficebins
  use phys_arrays_constructor_mod, only : phys_arrays_constructor
  use chem_params_mod,   only : ihyfrc, ihymrg
  use radcons_mod,       only : rmco2

! Dimensions that are defined in other modules
  use psizes_19, only : nxloc
  use msizes,    only : ilev, im, ntrac, ntraca, ntracn, ptoit
  implicit none
  !
  integer, intent(in) :: trnch !<
  integer, intent(in) :: kount !<
  integer, intent(in) :: ni !<
  integer, intent(in) :: nk !<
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
  integer :: i, k, l, n, nn !<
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

  real, dimension(ni) :: radj !<
  real, dimension(ni) :: arearow !<
  real, dimension(ni) :: deglon !<
  real, dimension(ni) :: cosj !<
  real, dimension(ni) :: pressg !<
  real :: xg       (ni,nk-1,ntrac) !<
  real :: xtg      (ni,nk-1,ntrac) !<
  real :: xorow    (ni,nk-1,ntrac) !<

  real :: xaddrol  (ni,nk-1,ntrac) !<

  !
  real :: p !<

  integer :: indx !<

  ! Point the Physics arrays to the appropriate locations on the permanent bus
  call phys_arrays_constructor(phys_arrays, fbus, vbus)

  ! Special treatments are needed for multi-level 3D Physics arrays like sfrcrol and xlmrot,
  ! because the Physics bus stores 3D array on contiguous (1:ni,1:nk) dimensions,
  ! whereas the CanAM Physics 3D array arrays are only defined on (1:ni,1:ilev) dimensions,
  ! where ilev==nk-1.
  ! Special treatment for the Ratio of in-cloud over clear-sky tracer mixing ratios
  indx = n_sfrcrol
  allocate(phys_arrays%sfrcrol(ni, nk-1, ntrac))
  do nn = 1, ntrac
     do k = 1, nk-1
        do i = 1, ni
           phys_arrays%sfrcrol(i, k, nn) = fbus(indx)
           indx = indx + 1
        end do
     end do
     indx = indx + ni ! Account for the bus indices on the extra level included in the bus
  end do

  ! Setup the TKE's tiled mixing length array
  if (phys_options%use_tke) then
     indx = n_xlmrot
     allocate(phys_arrays%xlmrot(ni, nk-1, im))
     do nn = 1, im
        do k = 1, nk-1
           do i = 1, ni
              phys_arrays%xlmrot(i, k, nn) = fbus(indx)
              indx = indx + 1
           end do
        end do
        indx = indx + ni ! Account for the bus indices on the extra level included in the bus
     end do
  end if

  if (.not. debug_mem_l) vbus = 0.0

  call phystepinit(phys_arrays, ni, trnch)

  if (phys_kount == 0 .and. phys_options%phys_init_mode) then
  ! Set the minimum concentration for the non-advected tracers
     do n = 1, ntracn
        nn = indxna(n)
        indx = tr_bus_offset(nn)
        do k = 1, nk - 1
           do i = 1, ni
              fbus(indx + ik(i,k)) = modl_tracers(nn) % tmin
           end do
        end do
     end do

   ! Initialize the SST and sea ice snow water on the bus in coupled mode
     if (cplocn_l) then
        do i = 1, ni
           fbus(cpl_sno + i - 1) = phys_arrays%snorot(i, iosic)
           fbus(cpl_sst + i - 1) = phys_arrays%gtrot(i, iowat)
        end do
        if (phys_options%cpl_gtio_l) then
           do i = 1, ni
              fbus(cpl_gti + i - 1) = phys_arrays%gtrot(i, iosic)
           end do
        end if
     end if

   ! Initialize atmospheric CO2 tracer concentration
     indx = tr_bus_offset(ico2)
     if (dbus(indx + ik(1, nk-1)) <= 1.0e-11) then
        do k = 1, nk - 1
           do i = 1, ni
              dbus(indx + ik(i,k)) = rmco2
           end do
        end do
     end if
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
  if (phys_diag%switch_cosp_diag) then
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
     end do
     sgbj(i, nk - 1) = 1.0
  end do

  ! calculte sigma(shtj) at flux levels
  do i = 1, ni
     shtj(i, 1) = ptoit / pressg(i)
     shtj(i, nk) = 1.0
  end do
  do k = 2, nk - 1
     do i = 1, ni
        shtj(i, k) = sgj(i, k)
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

  ! The following two are dummy variables since they refer to a calculation
  ! undertaken in physici when pas-phase chemistry is active. In discussions
  ! in April 2023 it was decided to move that calculation out of physici and
  ! into the spectral_canesm code body. Until that happens, these two dummies
  ! must stay here for consistency in the physici call signature. -Barbara
  ihymrg = 0
  ihyfrc = 0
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

  !!NOTE: The "tr_monot" setting doesn't really apply to the humidity tracer HU;
  !       therefore care must be taken to ensure that mono > 0 is set for HU in the
  !       tr3d_cfg section of the gem_settings.nml namelist if/when tr_monot /= 'NIL'.
  !       And conversely the conditional below needs to be adjusted if mono=0 is desired
  !       for HU, while tr_monot /= 'NIL'.
  if (trim(adjustl(tr_monot)) == 'NIL') then
     do k = 1, nk-1
       do i = 1, ni
!         phys_arrays%qwf0rol(i,k) = qg(i,k)
         qaddrol(i,k) = max(qmin - qg(i,k),0.)
         qg(i,k) = max(qg(i,k), qmin)
       end do
     end do
     !
     do n = 1, ntrac
       do k = 1, nk-1
         do i = 1, ni
!           phys_arrays%xwf0rol(i,k,n) = xg(i,k,n)
           xaddrol(i,k,n) = max(modl_tracers(n)%tmin - xg(i,k,n), 0.)
           xg(i,k,n) = max(xg(i,k,n), modl_tracers(n)%tmin)
         end do
       end do
     end do
  end if
  !
  !     perform physics calculations.
  !
  ttg = 0.0
  utg = 0.0
  vtg = 0.0

  call physici(trnch, qg, tempg, xg, ug, vg, pressg, wg, &
               qorow, xorow, qtg, ttg, xtg,  utg,  vtg,  &
               sgj, shj, sgbj, shtj, dsgj, dshj,         &
               radj, arearow, deglon, dtadv,             &
               nk, 1, ni, ni, phys_arrays,               &
               ! These are non-zero when gas-phase chemistry is active
               ihymrg, ihyfrc)
  !====================================================================

  if (trim(adjustl(tr_monot)) == 'NIL') then
     do k=1,nk-1
       do i=1,ni
!         phys_arrays%qwfmrol(i,k) = qorow(i,k)
         qorow  (i,k) = qorow(i,k) - qaddrol(i,k)
       end do
     end do
     !
     do n=1,ntrac
       do k=1,nk-1
         do i=1,ni
!           phys_arrays%xwfmrol(i,k,n) = xorow(i,k,n)
           xorow  (i,k,n) = xorow(i,k,n) - xaddrol(i,k,n)
         end do
       end do
     end do
  end if
  !

  do k=1,nk-1
    do i=1,ni
      dbus(tplus+ik(i,k)) = dbus(tplus+ik(i,k)) + ttg(i,k) * delt
      dbus(uplus+ik(i,k)) = dbus(uplus+ik(i,k)) + utg(i,k) * delt
      dbus(vplus+ik(i,k)) = dbus(vplus+ik(i,k)) + vtg(i,k) * delt
    end do
  end do

  do i=1,ni
     dbus(tplus+ik(i, nk))  = vbus(n_strol + i -1)
     dbus(huplus+ik(i, nk)) = vbus(n_sq3hrow + i -1)
     dbus(uplus+ik(i, nk))  = vbus(n_surol + i -1)
     dbus(vplus+ik(i, nk))  = vbus(n_svrol + i -1)

     fbus(tdiag + i - 1) = vbus(n_strol + i -1)
     fbus(qdiag + i - 1) = vbus(n_sq3hrow + i -1)
     fbus(udiag + i - 1) = vbus(n_surol + i -1)
     fbus(vdiag + i - 1) = vbus(n_svrol + i -1)
  end do

  do k = 1,nk-1
    do i = 1,ni
      dbus(huplus + ik(i,k))= qorow(i,k)
    end do
  end do

  do n = 1,ntraca
     nn = indxa(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
           dbus(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

  do n = 1, ntracn
     nn = indxna(n)
     indx = tr_bus_offset(nn)
     do k = 1, nk-1
        do i = 1, ni
           fbus(indx + ik(i,k)) = xorow(i, k, nn)
        end do
     end do
  end do

  indx = n_sfrcrol
  do nn = 1, ntrac
     do k = 1, nk-1
        do i = 1, ni
           fbus(indx) = phys_arrays%sfrcrol(i, k, nn)
           indx = indx + 1
        end do
     end do
     indx = indx + ni
  end do
  deallocate(phys_arrays%sfrcrol)

  if (phys_options%use_tke) then
     indx = n_xlmrot
     do nn = 1, im
        do k = 1, nk-1
           do i = 1, ni
              fbus(indx) = phys_arrays%xlmrot(i, k, nn)
              indx = indx + 1
           end do
        end do
        indx = indx + ni
     end do
     deallocate(phys_arrays%xlmrot)
  end if

  ! * Produce total bwg from the various components.
  if (.not. cplocn_l) then
     do i = 1, ni
        phys_arrays%bwgrol(i) = phys_arrays%bwglrol(i) * phys_arrays%flndrow(i) + &
                                phys_arrays%bwgkrol(i) * phys_arrays%farerot(i, iulak) + &
                                phys_arrays%bwgorol(i) * phys_arrays%farerot(i, iowat) + &
                                phys_arrays%bwgirol(i) * phys_arrays%farerot(i, iosic)
     end do
  end if

  if (phys_diag%switch_cosp_diag) then
     call deallocate_cosp_acc_arrays()
     call deallocate_cosp_swath_acc_arrays()
  end if

  return
  !
  !----------------------------------------------------------------
  !
end subroutine phyexe1

 integer function ik(ii, kk)
  use msizes, only: ilg
  implicit none
  integer :: ii
  integer :: kk

  !     fonction-formule pour faciliter le calcul des indices
   ik = (kk - 1) * ilg + ii - 1

  return
 end function ik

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
