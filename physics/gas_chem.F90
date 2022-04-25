!> \file gas_chem.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module gas_chem_mod

 implicit none

 public :: gas_chem

 contains
 subroutine gas_chem(phys_arrays, xrow, qrow, throw, tfrow, pressg, shj, shtj, &
                     cszchem, savetr, dtadv, kount, msg, il1, il2, ilg)
!
  use phys_arrays_mod,  only: phys_arrays_type
  use psizes_19,        only: ilev, nbs, ntrac
  use times_mod,        only: iday
  use phys_consts,      only: grav, rgas
  use tracers_info_mod, only: ito3
  use chem3_main_mod,   only: chem3
  use chem_input_interp_mod, only : acemlev, ssadlev, sfsalev
  implicit none

  real,    intent(in) :: dtadv  !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: savetr !<
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: msg  !< 
  
  class(phys_arrays_type), intent(inout) :: phys_arrays

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in), dimension(ilg,ilev)    :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev+1)  :: tfrow  !< Temperature at interface. \f$[K]\f$
  real, intent(in), dimension(ilg)         :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev+1)  :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)    :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg)         :: cszchem !< Unbounded cosine solar zenith angle \f$[unitless]\f$

  real, dimension(ilg, ilev) :: acemphs, ssadphs, sfsaphs

  !
  ! Distribute the aircraft emissions across the model levels
  call acemlev (acemphs, phys_arrays%acemrow, pressg, shtj, throw, rgas, &
                grav, ilg, il1, il2, ilev)

  ! Interpolate specified stratospheric aerosols onto model levels
  call ssadlev (ssadphs, phys_arrays%ssadrow, pressg, shj, ilev, il1, il2, ilg)

  ! Interpolate sulphate field onto model levels
  call sfsalev (sfsaphs, phys_arrays%sfsarow, pressg, shj, ilev, il1, il2, ilg)

  ! Call the gas-phase chemistry. Subroutine chem3 (wrapped in module
  ! chem3_main_mod.F90) is the main interface to the gas-phase chemistry code.
  ! The gas-phase chemistry includes emissions and dry deposition.
  call chem3 (xrow, qrow, phys_arrays%chltrow, phys_arrays%chlsrow, &
              phys_arrays%chdgrow, phys_arrays%csadrow, phys_arrays%wflxrow, &
              acemphs, phys_arrays%sfemrow, phys_arrays%vddprow, &
              phys_arrays%vdsfrow, sfsaphs, phys_arrays%clifrow, &
              phys_arrays%csalrol, ssadphs, pressg, shj, shtj,  &
              throw, tfrow, cszchem, dtadv, savetr, &
              iday, kount, il1, il2, msg, nbs)

    ! Take copy of ozone in lowest model layer for high-frequency output
  phys_arrays%schmrow(il1:il2) = xrow(il1:il2,ilev,ito3)
  !=======================================================================
 
  return
  end subroutine gas_chem

 end module gas_chem_mod
