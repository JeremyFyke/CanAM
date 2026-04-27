!>\file xtchem.F90
!>\brief Interface for chemical tracers oxidation and wet deposition
!!
!! @author
!
 module xtchem_mod

 implicit none

 public :: xtchem

 contains

  subroutine xtchem(pa, throw, qrow, xrow, pressg, dlonrow, radj, dshj,          &
                    shj, shtj1, atau, cszchem, o3phs, hno3phs, nh3phs, nh4phs,   &
                    sgpp, depbrol, zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap, &
                    clrfr, clrfs, zfsubl, ozchm, gmt, dtadv, saverad,            &
                    kount, il1, il2)

  use agcm_types_mod,  only : phys_arrays_type
  use agcm_types_mod,  only : phys_options
  use agcm_types_mod,  only : phys_diag
  use psizes_19,       only : ilg, ilev, klev, ntrac, levozc, levox, ioxtyp
  use chem_params_mod, only : nwflx
  use sdet_mod,        only : cossd, sinsd
  use phys_consts,     only : pi, daylnt, rgas, rgasv
  use radcons_mod,     only : rmch4
  use tracers_info_mod,  only: modl_tracers, itpb, itrn, ich4

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: kount !< Current model timestep \f$[unitless]\f$
  real, intent(in) :: dtadv  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  type(phys_arrays_type), intent(inout)          :: pa

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow    !< Tracers concentration
  real, intent(inout), dimension(ilg,ilev) :: throw !< Temperature at mid-layer.
  real, intent(inout), dimension(ilg,ilev) :: qrow  !< Specific humidity
  real, intent(out),   dimension(ilg,ilev) :: o3phs
  real, intent(out),   dimension(ilg,ilev) :: hno3phs
  real, intent(out),   dimension(ilg,ilev) :: nh3phs
  real, intent(out),   dimension(ilg,ilev) :: nh4phs
  real, intent(out),   dimension(ilg,ilev) :: ozchm
  real, intent(out),   dimension(ilg,ilev) :: sgpp !< sulphuric acid (gas) chemical production or emission rate \f$[kg of sulphur/kg/sec]\f$
  real, intent(out),   dimension(ilg)      :: cszchem
  real, intent(out),   dimension(ilg)      :: atau !< Aging time scale of hydrophobic black carbon \f$[s]\f$
  real, intent(in),    dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg)      :: pressg  !< Surface pressure \f$[Pa]\f$
  real, intent(in),    dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg)      :: shtj1   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),    dimension(ilg)      :: dlonrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg)      :: depbrol !<
  real, intent(in),    dimension(ilg)      :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),    dimension(ilg,ilev) :: zclf !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zmratep !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: zfrain !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: clrfr !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: zfsnow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zmlwc !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: zfevap !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: clrfs !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: zfsubl !< Variable description\f$[units]\f$
  !
  ! Local variables
  real, dimension(ilg)        :: dummy !<
  real, dimension(ilg)        :: zdayl !<fraction of sunlit hours per dayf$[dimensionless]\f$
  real, dimension(ilg,ilev)   :: h2o2phs
  real, dimension(ilg,ilev)   :: no3phs
  real, dimension(ilg,ilev)   :: ohphs
  real, dimension(ilg, nwflx) :: wflxrox
  !
  real, dimension(ilg) :: dox4rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: doxdrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: noxdrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: slhprox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: slo3rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdl4rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdl6rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlbrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdldrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlarox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlcrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlorox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlsrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdpbrox !< Lead (210-Pb) wet removal f$[Kg/{m2-sec}]\f$
  real, dimension(ilg,ilev) :: phlrox !< Variable description\f$[units]\f$
  !
  integer :: il
  integer :: jk
  integer :: ioztyp4
  real :: cszrow
  real :: delc
  real :: fact
  real :: xmmr
  real :: zrho0
  !
  real, dimension(ilg,ilev) :: zzoh
  real, parameter :: zavo = 6.022045e23
  real, parameter :: zmolgair = 28.84
  real, parameter :: znamair = 1.e-03 * zavo / zmolgair
  !
  !     * switch to control whether mozart (iozchem=0) or randel (iozchem=1)
  !     * chemistry ozone is being used for the chemistry. until the randel
  !     * dataset is fully examined, we are sticking with the mozart ozone
  !     * for this model version.
  !
  integer, parameter :: iozchem = 0
  !
  !=======================================================================
  !     * Compute cosine of current local zenith angle.
  !     * The saved cszrol array is used by the solar radiation only for
  !     * positive values of cszrow, while the land-surface scheme
  !     * APPLIES ITS OWN LOWER BOUND OF 0.0001 FOR ALBEDO CALCULATIONS.
  !     * The cszchem array for use in the gas-phase chemistry does not limit
  !     * the value of cszrow.
  do il = il1, il2
    cszrow = sin(radj(il))*sinsd - cos(radj(il))*cossd* &
             cos(2.*pi*(gmt/daylnt + dlonrow(il)/360.))
    pa%cszrol(il) = max(cszrow, 0.0)
    cszchem(il) = cszrow
  end do

!     * interpolate oxidants to model levels every timestep.
!     * for ioxtyp=0, they are already on model levels and don't
!     * have to be interpolated.
!
  if (ioxtyp == 0) then
     ohphs  (il1:il2,1:ilev) = pa%ohrow  (il1:il2,1:ilev)
     h2o2phs(il1:il2,1:ilev) = pa%h2o2row(il1:il2,1:ilev)
     o3phs  (il1:il2,1:ilev) = pa%o3row  (il1:il2,1:ilev)
     no3phs (il1:il2,1:ilev) = pa%no3row (il1:il2,1:ilev)
     hno3phs(il1:il2,1:ilev) = pa%hno3row(il1:il2,1:ilev)
     nh3phs (il1:il2,1:ilev) = pa%nh3row (il1:il2,1:ilev)
     nh4phs (il1:il2,1:ilev) = pa%nh4row (il1:il2,1:ilev)
  else
!
!   * interpolate oxidants to model thermodynamic levels.
!
    call oxp2e(ohphs, h2o2phs, o3phs, no3phs, hno3phs, nh3phs, nh4phs, &
               pa%ohrow, pa%h2o2row, pa%o3row, pa%no3row, pa%hno3row,  &
               pa%nh3row, pa%nh4row,                                   &
               pressg, shj, levox, ilev, il1, il2, ilg, ioxtyp)
  endif
!
  if (iozchem == 0) then
    ozchm(il1:il2,1:ilev) = o3phs(il1:il2,1:ilev)
  else
    !
    !       * interpolate chemical ozone to model levels every step.
    !       * note !! Note that this is ioztyp=4 and has "LEVOZC" levels irrespective
    !       *         of choice for "IOZTYP" which applies to radiative ozone.
    !
    ioztyp4 = 4
    call ozon15(ozchm, dummy, pa%o3crow, pressg, shtj1, shj, &
                levozc, ilev, il1, il2, ilg, ioztyp4)
  end if
  !
  !=======================================================================
  !     * calculate fraction of sunlit hours per day (zdayl).
  !
  call sunlit_hours_per_day(radj, sinsd, cossd, pi, il1, il2, ilg, zdayl)
  !
  if (phys_options%pla) then
     if (phys_options%pam) then
        call xtchempam(xrow, throw, qrow, sgpp, dshj, shj,               &
                       pa%cszrol, zdayl, pressg, pa%sfrcrol,             &
                       ohphs, h2o2phs, ozchm, no3phs,                    &
                       phys_diag%xtrachem, dox4rox, doxdrox, noxdrox,    &
                       zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap,     &
                       clrfr, clrfs, zfsubl, atau, kount, dtadv,         &
                       ntrac, ilg, il1, il2, ilev, klev,                 &
                       phys_options%phys_init_mode)
     !
        if (phys_diag%xtrachem) then
           pa%dox4row(il1:il2) = pa%dox4row(il1:il2) + dox4rox(il1:il2) * saverad
           pa%doxdrow(il1:il2) = pa%doxdrow(il1:il2) + doxdrox(il1:il2) * saverad
           pa%noxdrow(il1:il2) = pa%noxdrow(il1:il2) + noxdrox(il1:il2) * saverad
        end if
     end if
  else
  !
     call xtchemie6(xrow, throw, qrow, dshj, shj,                           &
                    pa%cszrol, zdayl, pressg, pa%sfrcrol,                   &
                    ohphs, h2o2phs, ozchm, no3phs, hno3phs, nh3phs, nh4phs, &
                    wdldrox, wdlarox, wdlcrox, wdlbrox, wdlorox, wdlsrox,   &
                    slo3rox, slhprox, phlrox, wdl4rox, wdl6rox, wdpbrox,    &
                    dox4rox, doxdrox, noxdrox, depbrol, phys_diag%xtrachem, &
                    zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap,           &
                    clrfr, clrfs, zfsubl, kount, dtadv, ntrac,              &
                    ilg, il1, il2, ilev, klev, phys_options%phys_init_mode, &
     ! The following are used by gas-phase chemistry when it is active.
                    wflxrox, phys_options%gas_chem)
     !
     if (phys_diag%xtrachem) then
        pa%phlrow = phlrox
        pa%wdldrow(il1:il2) = pa%wdldrow(il1:il2) + wdldrox(il1:il2) * saverad
        pa%wdlarow(il1:il2) = pa%wdlarow(il1:il2) + wdlarox(il1:il2) * saverad
        pa%wdlcrow(il1:il2) = pa%wdlcrow(il1:il2) + wdlcrox(il1:il2) * saverad
        pa%wdlbrow(il1:il2) = pa%wdlbrow(il1:il2) + wdlbrox(il1:il2) * saverad
        pa%wdlorow(il1:il2) = pa%wdlorow(il1:il2) + wdlorox(il1:il2) * saverad
        pa%wdlsrow(il1:il2) = pa%wdlsrow(il1:il2) + wdlsrox(il1:il2) * saverad
        pa%slo3row(il1:il2) = pa%slo3row(il1:il2) + slo3rox(il1:il2) * saverad
        pa%slhprow(il1:il2) = pa%slhprow(il1:il2) + slhprox(il1:il2) * saverad
        pa%wdl4row(il1:il2) = pa%wdl4row(il1:il2) + wdl4rox(il1:il2) * saverad
        pa%wdl6row(il1:il2) = pa%wdl6row(il1:il2) + wdl6rox(il1:il2) * saverad
        pa%dox4row(il1:il2) = pa%dox4row(il1:il2) + dox4rox(il1:il2) * saverad
        pa%doxdrow(il1:il2) = pa%doxdrow(il1:il2) + doxdrox(il1:il2) * saverad
        pa%noxdrow(il1:il2) = pa%noxdrow(il1:il2) + noxdrox(il1:il2) * saverad
     end if

     if (phys_options%gas_chem) then
        pa%wflxrow(il1:il2, 1:2) = pa%wflxrow(il1:il2, 1:2) + wflxrox(il1:il2, 1:2)*saverad
     end if

     if (phys_options%enable_radon_lead) then
        pa%wdpbrow(il1:il2) = pa%wdpbrow(il1:il2) + wdpbrox(il1:il2) * saverad
     end if
  end if
  !
  !------ Perform Radon-222 decay to Pb-210
  if (phys_options%enable_radon_lead) then
     ! Rn-222 decay with a half-life of 3.8235 days giving an e-folding time
     ! of 5.5165 days
     fact = 1.0 - exp(-dtadv / (5.5165*86400.0))

     ! ----- conversion of rn-222 mass to pb-210 mass
     xmmr = modl_tracers(itpb)%mw / modl_tracers(itrn)%mw

     do jk = 1, ilev
        do il = il1, il2
           delc = merge(0.0, fact * xrow(il, jk, itrn), &
                             xrow(il, jk, itrn) < 1.0e-26)
           xrow(il, jk, itrn) = xrow(il, jk, itrn) - delc
           xrow(il, jk, itpb) = xrow(il, jk, itpb) + xmmr * delc
        end do
     end do
  end if
  !
  ! prognostic CH4 oxidation
  if (phys_options%prognostic_ch4 == 1) then
     !  OH concentrations in vmr
     do jk = 1,ilev
        do il = il1,il2
           zrho0 = shj(il,jk) * pressg(il)/(rgas * throw(il,jk) * &
                   (1. + (rgasv/rgas - 1.) * qrow(il,jk)))
           zzoh  (il,jk) = ohphs  (il,jk) * zrho0 * znamair
        end do
     end do
     call ch4oxidation(ntrac, ilg, ilev, il1, il2, pa, xrow, pressg, dshj, shj, throw, zzoh, dtadv)
  else if (phys_options%prognostic_ch4 == 2) then
     xrow(il1:il2,1:ilev,ich4) = rmch4
  end if

  return

  end subroutine xtchem
 end module xtchem_mod
