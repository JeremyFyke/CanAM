!> \file gas_chem.F90
!> \brief CanAM interface for the gas-phase chemistry.
!!
!! @author Routine author name(s)
!
 module gas_chem_mod

 implicit none

 public :: gas_chem

 contains
 subroutine gas_chem(pa, xrow, qrow, throw, tfrow, pressg, shj, shtj, &
                     cszchem, saverad, delt, dtadv, kount, msg, il1, il2, ilg)
!
  use agcm_types_mod,   only: phys_arrays_type
  use psizes_19,        only: ilev, nbs, ntrac
  use times_mod,        only: iday, kstart
  use phys_consts,      only: grav, rgas
  use tracers_info_mod, only: ito3
  use chem3_main_mod,   only: chem3
  use chem_params_mod,  only: nchdg, nchl, nwflx, rc
  use chem_input_interp_mod, only : acemlev, ssadlev, sfsalev
  implicit none

  real,    intent(in) :: dtadv  !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: delt   !< Physics timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: msg  !< msg=ilev-levs (total levels - moisture levels)

  type(phys_arrays_type), intent(inout)    :: pa

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in), dimension(ilg,ilev)    :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev+1)  :: tfrow  !< Temperature at interface. \f$[K]\f$
  real, intent(in), dimension(ilg)         :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev+1)  :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)    :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg)         :: cszchem !< Unbounded cosine solar zenith angle \f$[unitless]\f$

  real(kind=rc), dimension(ilg,nwflx)      :: wflxrox
  real(kind=rc), dimension(ilg,nchl)       :: chltrox, chlsrox
  real(kind=rc), dimension(ilg,ilev,nchdg) :: chdgrox

  real, dimension(ilg, ilev)    :: acemphs, ssadphs, sfsaphs
  real, dimension(ilg, ilev)    :: heatch
  real, dimension(ilg, ilev, 2) :: csadrox

  !
  ! Distribute the aircraft emissions across the model levels
  call acemlev (acemphs, pa%acemrow, pressg, shtj, throw, rgas, &
                grav, ilg, il1, il2, ilev)

  ! Interpolate specified stratospheric aerosols onto model levels
  call ssadlev (ssadphs, pa%ssadrow, pressg, shj, ilev, il1, il2, ilg)

  ! Interpolate sulphate field onto model levels
  call sfsalev (sfsaphs, pa%sfsarow, pressg, shj, ilev, il1, il2, ilg)

  ! Initialize the deposition rate fields at the start of every model launch
  if (kount == kstart) then
     pa%vddprow(il1:il2, :) = 0.0
     pa%vdsfrow(il1:il2)    = 0.0
  end if

  ! Call the gas-phase chemistry. Subroutine chem3 (wrapped in module
  ! chem3_main_mod.F90) is the main interface to the gas-phase chemistry code.
  ! The gas-phase chemistry includes emissions and dry deposition.
  call chem3 (xrow, qrow, chltrox, chlsrox, chdgrox, wflxrox,       &
              acemphs, csadrox, pa%sfemrow, pa%vddprow, pa%vdsfrow, &
              sfsaphs, heatch, pa%csalrol, ssadphs,                 &
              pressg, shj, shtj, throw, tfrow, cszchem,             &
              delt, dtadv, iday, kount, il1, il2, msg, nbs)

  ! Instantaneous output fields
  pa%csadrow(il1:il2, 1:ilev, 1:2) = csadrox(il1:il2, 1:ilev, 1:2)
  pa%cmhfrow(il1:il2, 1:ilev) = heatch(il1:il2, 1:ilev)

  ! Take copy of ozone in lowest model layer for high-frequency output
  pa%schmrow(il1:il2) = xrow(il1:il2,ilev,ito3)

  ! Accumulate the instantaneous diagnostic fields returned by the solver
  pa%chlsrow(il1:il2, 1:nchl) = pa%chlsrow(il1:il2, 1:nchl) &
                              + saverad * real(chlsrox(il1:il2, 1:nchl))
  pa%chltrow(il1:il2, 1:nchl) = pa%chltrow(il1:il2, 1:nchl) &
                              + saverad * real(chltrox(il1:il2, 1:nchl))
  pa%chdgrow(il1:il2, 1:ilev, 1:nchdg) = pa%chdgrow(il1:il2, 1:ilev, 1:nchdg) &
                             + saverad * real(chdgrox(il1:il2, 1:ilev, 1:nchdg))
  pa%wflxrow(il1:il2, 1:nwflx) = pa%wflxrow(il1:il2, 1:nwflx) &
                               + saverad * real(wflxrox(il1:il2, 1:nwflx))

  pa%avsprow(il1:il2) = pa%avsprow(il1:il2) + pressg(il1:il2) * saverad
  !=======================================================================

  return
  end subroutine gas_chem

 end module gas_chem_mod
