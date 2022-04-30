!> \file gwd_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module gwd_mod

 implicit none

 public :: gwd

 contains
 subroutine gwd(phys_arrays, throw, urow, vrow, tfrow, tsgb, &
                pressg, shj, sgj, sgbj, shxkj, dsgj, &
                radj, utendcv, utendgw, vtendcv, vtendgw, &
                gspong, gnogwds, gnogwdh, gnogwdm, ncdim, nadim, nazmth, nhar, &
                envelop, lmam, kount, saverad, dtadv, il1, il2, ilg)
!
  use phys_arrays_mod,  only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilev
  use times_mod,        only: delt
  use phys_consts,      only: grav, cpres, rgas, rgocp
  use phys_parm_defs,   only: pp_mam_damp_gw_time
  implicit none

  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount !< Current model timestep \f$[unitless]\f$
  logical, intent(in) :: lmam  !< Switch to use MAM (.true. = use, .false. = don't use) \f$[unitless]\f$
  integer, intent(in) :: nadim
  integer, intent(in) :: nazmth
  integer, intent(in) :: ncdim
  integer, intent(in) :: nhar
  logical, intent(in) :: envelop !< Variable description\f$[units]\f$
  logical, intent(in) :: gspong !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwds !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdh !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdm !< Variable description\f$[units]\f$

  class(phys_arrays_type), intent(inout) :: phys_arrays

  real, intent(inout), dimension(ilg,ilev)   :: urow !< u-wind (real).
  real, intent(inout), dimension(ilg,ilev)   :: vrow !< v-wind (real).
  real, intent(in),    dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in),    dimension(ilg,ilev+1) :: tfrow  !< Temperature at interface. \f$[K]\f$
  real, intent(in),    dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in),    dimension(ilg,ilev)   :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$

  real, intent(in),    dimension(ilg)        :: radj   !< Latitude \f$[radians]\f$

  real, intent(out),   dimension(ilg,ilev)   :: tsgb    !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,ilev)   :: utendgw !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,ilev)   :: vtendgw !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,ilev)   :: utendcv !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,ilev)   :: vtendcv !< Variable description\f$[units]\f$

  integer :: il
  integer :: jk
  integer :: idamp
  integer :: ifizgwd
  integer :: ilaun
  integer :: imam
  real :: duodtg
  real :: duodtn
  real :: duodts
  real :: dvodtg
  real :: dvodtn
  real :: dvodts
  real :: eplaunch
  real :: rcdt
  !
  real, dimension(ilg,ilev)  :: rmsgw !<
  real, dimension(ilg,ilev)  :: diffgw !<
  real, dimension(ilg,ilev)  :: heatgw !<
  real, dimension(ilg,ilev)  :: tsg    !<
  real, dimension(ilg,ilev)  :: unotnd !<
  real, dimension(ilg,ilev)  :: vnotnd !<
  real, dimension(ilg,ilev)  :: utenddw !<
  real, dimension(ilg,ilev)  :: vtenddw !<
  real, dimension(ilg,ilev)  :: utendlb !<
  real, dimension(ilg,ilev)  :: vtendlb !<
  real, dimension(ilg,ilev)  :: uxrow !<
  real, dimension(ilg,ilev)  :: vxrow !<
  real, dimension(ilg,ilev)  :: usrow !<
  real, dimension(ilg,ilev)  :: ugrow !<
  real, dimension(ilg,ilev)  :: ufrow !<
  real, dimension(ilg,ilev)  :: vsrow !<
  real, dimension(ilg,ilev)  :: vgrow !<
  real, dimension(ilg,ilev)  :: vfrow !<

  common /non_oro/ ilaun
  !=======================================================================
  if (phys_options%mam) then
!
!     * set integer :: switch to be passed to correlated-k in
!     * conjunction with cpp switch.
!
!     * set flag to put strong overhead absorber on in first two weeks
!     * of mam run with initsp=on.
!
      if(kount*delt < pp_mam_damp_gw_time) then
         idamp=1
      else
         idamp=0
      end if
      imam=1
  else
      idamp=0
      imam=0
  end if
  !
  !     * and initialize momentum tendency fields.
  !
  utendgw(il1:il2, 1:ilev) = 0.
  vtendgw(il1:il2, 1:ilev) = 0.
  utendcv(il1:il2, 1:ilev) = 0.
  vtendcv(il1:il2, 1:ilev) = 0.

  !     * set switch to control whether calculting component tendencies
  !     * in gwd routine.
  !
  ifizgwd = 0
  !
  if (phys_options%uprhsc .or. phys_options%vprhsc) then
     ifizgwd = 1
     uxrow(il1:il2, 1:ilev) = urow(il1:il2, 1:ilev)
     vxrow(il1:il2, 1:ilev) = vrow(il1:il2, 1:ilev)
  end if

  call tgcal2 (tsg, tsgb, throw, sgj, sgbj, shj, ilev, ilg, il1, il2)
  !
  !     * gravity-wave drag.
  !
  !     * zero unotnd,vnotnd since these are used to aquire tendency in
  !     * non-orographic schemes

  unotnd(il1:il2, 1:ilev) = 0.0
  vnotnd(il1:il2, 1:ilev) = 0.0

  rcdt = 1.0 / dtadv
  !
  if (phys_options%mam) then
!
!     * non-oro gwd.
!
     if (gnogwds) then
!
!       * eplaunch - total e-p flux in (n,s,e,w) direction.
!
       eplaunch = 3.e-04*1.4142
       call gwdsat3(urow, vrow, tsg, tsgb, sgj, sgbj, pressg, radj, &
                    rgas, rgocp, ilev, il1, il2, ilg, ilaun, eplaunch, &
                    phys_arrays%ftnerow, phys_arrays%ftnwrow, phys_arrays%ftnyrow, &
                    phys_arrays%tdnxrow, phys_arrays%tdnyrow, phys_arrays%rhogrow, &
                    nadim, ncdim, unotnd, vnotnd, rcdt)

     end if
     if (gnogwdm) then
!
!       * use medvedev-klaassen scheme.
!
        call mkgwintr2(urow, vrow, tfrow, throw, shxkj, shj, tsg, rgocp, &
                       sgj, sgbj, unotnd, vnotnd, rmsgw, &
                       pressg, rgas, cpres, ilev, ilg, il1, il2, nhar)

     end if
!
     if (gnogwdh) then
!
!       * USE HINES' DOPPLER SPREAD SCHEME.
!
        call hinesgw3 (urow, vrow, throw, tsg, pressg, sgj, shj, shxkj, &
                       dsgj, radj, unotnd, vnotnd, heatgw, diffgw, rmsgw, &
                       rgas, rgocp, ilev, il1, il2, ilg, nazmth)

     end if
  end if
  !
  !     * orographic gravity-wave drag.
  !
  call gwdfl17(urow, vrow, tsg, tsgb, phys_arrays%envrow, phys_arrays%gamrow, phys_arrays%psirow, &
               phys_arrays%alphrow, phys_arrays%deltrow, phys_arrays%sigxrow, phys_arrays%phierow, &
               kount, idamp, sgj, sgbj, dsgj, pressg, &
               utendgw, vtendgw, utenddw, vtenddw, utendlb, vtendlb, &
               phys_arrays%ftoxrow, phys_arrays%ftoyrow, phys_arrays%tdoxrow, phys_arrays%tdoyrow, &
               rgas,  rgocp,  dtadv,   ilev,    il1,    il2,   ilg, &
               lmam,  gspong, envelop, ifizgwd, ugrow,  vgrow, &
               usrow, vsrow,  ufrow,   vfrow,   unotnd, vnotnd)
  !
  if (phys_options%uprhsc) then
     do jk = 1, ilev
        do il = il1, il2
          duodtg        = (ugrow(il,jk)-uxrow(il,jk))*rcdt
          duodtn        = (usrow(il,jk)-ugrow(il,jk))*rcdt
          duodts        = (ufrow(il, jk)-usrow(il,jk))*rcdt
          phys_arrays%utpgrow(il,jk) = phys_arrays%utpgrow(il,jk) + duodtg*saverad
          phys_arrays%utpnrow(il,jk) = phys_arrays%utpnrow(il,jk) + duodtn*saverad
          phys_arrays%utpsrow(il,jk) = phys_arrays%utpsrow(il,jk) + duodts*saverad
        end do
     end do
  end if
  if (phys_options%vprhsc) then
     do jk = 1, ilev
        do il = il1, il2
          dvodtg        = (vgrow(il,jk)-vxrow(il,jk))*rcdt
          dvodtn        = (vsrow(il,jk)-vgrow(il,jk))*rcdt
          dvodts        = (vfrow(il,jk)-vsrow(il,jk))*rcdt
          phys_arrays%vtpgrow(il,jk) = phys_arrays%vtpgrow(il,jk) + dvodtg*saverad
          phys_arrays%vtpnrow(il,jk) = phys_arrays%vtpnrow(il,jk) + dvodtn*saverad
          phys_arrays%vtpsrow(il,jk) = phys_arrays%vtpsrow(il,jk) + dvodts*saverad
        end do
     end do
  end if
  !=======================================================================

  return
  end subroutine gwd

 end module gwd_mod
