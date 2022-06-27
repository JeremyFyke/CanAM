!>\file xtchem_mod.F90
!>\brief Mass flux convergence penetrative deep scheme
!!
!! @author
!
 module xtchem_mod

 implicit none

 public :: xtchem

 contains

  subroutine xtchem(phys_arrays, throw, qrow, xrow, pressg, dlonrow, radj, dshj,   &
                    shj, shtj1, atau, cszchem, o3phs, hno3phs, nh3phs, nh4phs,     &
                    sgpp, depbrol, zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap,   &
                    clrfr, clrfs, zfsubl, ozchm, itrac, gmt, dtadv, saverad, &
                    kount, il1, il2, lev)

  use phys_arrays_mod,  only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use phys_parm_defs,   only : switch_gas_chem
  use psizes_19,        only : ilg, ilev, ntrac, levozc, levox, ioxtyp
  use chem_params_mod,  only : nwflx
  use sdet_mod,         only : cossd, sinsd
  use phys_consts,      only : pi, daylnt

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: kount !< Current model timestep \f$[unitless]\f$
  real, intent(in) :: dtadv  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  class(phys_arrays_type), intent(inout)         :: phys_arrays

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
  real, dimension(ilg) :: wdlorox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wdlsrox !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: phlrox !< Variable description\f$[units]\f$
  !
  integer :: il
  integer :: ioztyp4
  real :: cszrow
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
    phys_arrays%cszrol(il) = max(cszrow, 0.0)
    cszchem(il) = cszrow
  end do

!     * interpolate oxidants to model levels every timestep.
!     * for ioxtyp=0, they are already on model levels and don't
!     * have to be interpolated.
!
  if (ioxtyp == 0) then
     ohphs  (il1:il2,1:ilev) = phys_arrays%ohrow  (il1:il2,1:ilev)
     h2o2phs(il1:il2,1:ilev) = phys_arrays%h2o2row(il1:il2,1:ilev)
     o3phs  (il1:il2,1:ilev) = phys_arrays%o3row  (il1:il2,1:ilev)
     no3phs (il1:il2,1:ilev) = phys_arrays%no3row (il1:il2,1:ilev)
     hno3phs(il1:il2,1:ilev) = phys_arrays%hno3row(il1:il2,1:ilev)
     nh3phs (il1:il2,1:ilev) = phys_arrays%nh3row (il1:il2,1:ilev)
     nh4phs (il1:il2,1:ilev) = phys_arrays%nh4row (il1:il2,1:ilev)
  else
!
!   * interpolate oxidants to model thermodynamic levels.
!
    call oxp2e(ohphs, h2o2phs, o3phs, no3phs, hno3phs, nh3phs, nh4phs,    &
               phys_arrays%ohrow, phys_arrays%h2o2row, phys_arrays%o3row, &
               phys_arrays%no3row, phys_arrays%hno3row,                   &
               phys_arrays%nh3row, phys_arrays%nh4row,                    &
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
    call ozon15(ozchm, dummy, phys_arrays%o3crow, pressg, shtj1, shj, &
                levozc, ilev, il1, il2, ilg, ioztyp4)
  end if
  !
  !=======================================================================
  !     * calculate fraction of sunlit hours per day (zdayl).
  !
  call sunlit_hours_per_day(radj, sinsd, cossd, il1, il2, ilg, zdayl)
  !
  if (phys_options%pla) then
     if (phys_options%pam) then
        call xtchempam(xrow, throw, qrow, sgpp, dshj, shj, &
                       phys_arrays%cszrol, zdayl, pressg, phys_arrays%sfrcrol, &
                       ohphs, h2o2phs, ozchm, no3phs, hno3phs, nh3phs, nh4phs, &
                       phys_options%xtrachem, dox4rox, doxdrox, noxdrox,  &
                       zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap, &
                       clrfr, clrfs, zfsubl, atau, kount, dtadv,     &
                       ntrac, ilg, il1, il2, ilev, lev)
     !
        if (phys_options%xtrachem) then
           phys_arrays%dox4row = phys_arrays%dox4row + dox4rox * saverad
           phys_arrays%doxdrow = phys_arrays%doxdrow + doxdrox * saverad
           phys_arrays%noxdrow = phys_arrays%noxdrow + noxdrox * saverad
        end if
     end if
  else
  !
     call xtchemie6(xrow, throw, qrow, phys_arrays%zdetrow, dshj, shj, &
                    phys_arrays%cszrol, zdayl, pressg, phys_arrays%sfrcrol, &
                    ohphs, h2o2phs, ozchm, no3phs, hno3phs, nh3phs, nh4phs, &
                    wdldrox, wdlbrox, wdlorox, wdlsrox, slo3rox, slhprox,   &
                    phlrox, wdl4rox, wdl6rox, dox4rox, doxdrox, noxdrox,    &
                    depbrol, phys_options%xtrachem, &
                    zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap, &
                    clrfr, clrfs, zfsubl, itrac, kount, dtadv, &
                    ntrac, ilg, il1, il2, ilev, lev, &
  ! The following is used by gas-phase chemistry when it is active.
                    wflxrox)
     !
     if (phys_options%xtrachem) then
        phys_arrays%phlrow = phlrox
        phys_arrays%wdldrow = phys_arrays%wdldrow + wdldrox * saverad
        phys_arrays%wdlbrow = phys_arrays%wdlbrow + wdlbrox * saverad
        phys_arrays%wdlorow = phys_arrays%wdlorow + wdlorox * saverad
        phys_arrays%wdlsrow = phys_arrays%wdlsrow + wdlsrox * saverad
        phys_arrays%slo3row = phys_arrays%slo3row + slo3rox * saverad
        phys_arrays%slhprow = phys_arrays%slhprow + slhprox * saverad
        phys_arrays%wdl4row = phys_arrays%wdl4row + wdl4rox * saverad
        phys_arrays%wdl6row = phys_arrays%wdl6row + wdl6rox * saverad
        phys_arrays%dox4row = phys_arrays%dox4row + dox4rox * saverad
        phys_arrays%doxdrow = phys_arrays%doxdrow + doxdrox * saverad
        phys_arrays%noxdrow = phys_arrays%noxdrow + noxdrox * saverad
     end if

     if (switch_gas_chem) then
        phys_arrays%wflxrow(:, 1:2) = phys_arrays%wflxrow(:, 1:2) + wflxrox(:, 1:2)*saverad
     end if
  end if
  !

  return

  end subroutine xtchem
 end module xtchem_mod
