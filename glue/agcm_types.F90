!> Contains gcm18 types that hold configureable items
module agcm_types_mod

 implicit none; private

!> Holds prognostic and diagnostic arrays used in the CCCma physics
 type, public :: phys_arrays_type

#  define PHYARRDCL
#  include "array_operations.inc"
#  include "phys_arrays.inc"

 end type phys_arrays_type

 type, public :: phys_options_type

   real    :: co2_mult
   logical :: carbon
   logical :: mam
   logical :: cslm
   logical :: transient_aerosol_emissions
   logical :: emists
   logical :: explvol
   logical :: radforce
   logical :: tprhs
   logical :: qprhs
   logical :: uprhs
   logical :: vprhs
   logical :: qconsav
   logical :: tprhsc
   logical :: qprhsc
   logical :: uprhsc
   logical :: vprhsc
   logical :: xconsav
   logical :: xprhs
   logical :: xprhsc
   logical :: xtraconv
   logical :: xtrachem
   logical :: xtrapla1
   logical :: xtrapla2
   logical :: xtrals
   logical :: aodpth
   logical :: use_cosp
   logical :: xtradust
   logical :: x01
   logical :: x02
   logical :: x03
   logical :: x04
   logical :: x05
   logical :: x06
   logical :: x07
   logical :: x08
   logical :: x09
   logical :: pla
   logical :: pam
   logical :: pfrc
   logical :: cdncfrc
   logical :: amradfrc
   logical :: ssradfrc
   logical :: dsradfrc
   logical :: bcradfrc
   logical :: ocradfrc
   logical :: agcm_classic
   logical :: cfc11_effective
   logical :: co2_1ppy
   logical :: co2_rev1ppy
   logical :: isnoalb
   logical :: rad_flux_profs
   logical :: specified_co2
   logical :: with_solvar
   logical :: use_mcica
   logical :: transient_ozone_concentrations
   logical :: salbtable
   logical :: salbform1
   logical :: specified_anncycle_co2_lowlev
   logical :: decoupled_bgc_co2
   logical :: decoupled_rad_co2
   logical :: use_gem
   logical :: canam_mach

   contains

   procedure, public :: initialize => initialize_phys_options
 end type phys_options_type

!> Contains various dimensions associated with arrays in phys_arrays. Default values should NOT be set here
 type, public :: phys_dims_type

  ! Defined in cppdef_sizes.h
   integer :: nrfp
   integer :: ntld
   integer :: ilev
   integer :: ilg
   integer :: ntrac
   integer :: levoz
   integer :: levox
   integer :: ntlk
   integer :: ntwt

  ! Derived from other variables
   integer :: im

  ! Defined based on configuration
   integer :: levsa

   contains

   procedure, public :: initialize => initialize_phys_dims
 end type phys_dims_type

  !> Contains runtime options and various dimensions used throughout the physics
 type, public :: phys_config_type
   type(phys_options_type), pointer :: options !< Runtime configurable options
   type(phys_dims_type)   , pointer :: dims    !< Dimensions of arrays in the physics

   contains

   procedure, public :: initialize => initialize_config
 end type phys_config_type

! Module variables
 type(phys_dims_type),    public, target, save :: phys_dims
 type(phys_options_type), public, target, save :: phys_options

 contains

!> Read in dimensions associated with all arrays in phys_arrays. Currently these are still being set
!! from CPP macros, but will someday be replaced with namelists
subroutine initialize_phys_dims( self, nml_unit )
  class(phys_dims_type),   intent(inout) :: self     !< phys_arrays_dims type to be initialized
  integer, optional,       intent(in)    :: nml_unit !< File unit of an already opened namelist

  ! Defined in a namelist, set default values here
  integer :: nrfp  = 1
  integer :: ntld  = 1
  integer :: ilev  = 49
  integer :: ilg   = 131
  integer :: ntrac = 16
  integer :: levoz = 49
  integer :: levox = 19
  integer :: ntlk  = 3
  integer :: ntwt  = 2

  namelist /phys_dims/ nrfp, ntld, ilev, ilg, ntrac, levoz, levox, ntlk, ntwt

!  if (present(nml_unit)) then
!    rewind(nml_unit)
!    read(nml_unit, phys_dims)
!  endif

  ! All code within this block can be deleted once we move away from cppdef_sizes
# ifdef _PAR_NRFP
  nrfp = _PAR_NRFP
# endif
# ifdef _PAR_NTLD
  ntld = _PAR_NTLD
# endif
# ifdef _PAR_ILG
  ilg = _PAR_ILG
# endif
# ifdef _PAR_ILEV
  ilev = _PAR_ILEV
# endif
# ifdef _PAR_NTRAC
  ntrac = _PAR_NTRAC
# endif
# ifdef _PAR_LEVOZ
  levoz = _PAR_LEVOZ
# endif
# ifdef _PAR_LEVOX
  levox = _PAR_LEVOX
# endif
# ifdef _PAR_NTLK
  ntlk = _PAR_NTLK
# endif
# ifdef _PAR_NTWT
  ntwt = _PAR_NTWT
# endif
  ! All above code can be deleted once we move away from cppdef_sizes

  ! Set fields from namelist
  self%nrfp = nrfp
  self%ntld = ntld
  self%ilev = ilev
  self%ilg  = ilg
  self%ntrac = ntrac   ! Reset in the trinfo* routine to total model resolved tracers
  self%levoz = levoz
  self%levox = levox
  self%ntlk = ntlk
  self%ntwt = ntwt

  ! Derived fom other variables
  self%im = ntld + ntlk + ntwt

  ! Configuration dependent
  if (phys_options%explvol) then
    self%levsa = 70
  else
    self%levsa = 1
  endif

end subroutine initialize_phys_dims

!> Set runtime configurable parameters affecting phys_arrays. Currently these are being set via CPP keys, but
!! there is hope that they may actually be set from a namelist
subroutine initialize_phys_options( self, nml_unit, mynode )
!  use psizes_19, only : levsa, mcica, nxloc
  implicit none

  class(phys_options_type), intent(inout) :: self !< Contains all configurable parameters affecting phys_arrays
  integer, optional,        intent(in   ) :: nml_unit !< Handle to the namelist file
  integer, optional,        intent(in   ) :: mynode   !< MPI CPU tile

  real    :: co2_mult = 1.0
  logical :: carbon = .false.
  logical :: mam = .false.
  logical :: cslm = .false.
  logical :: transient_aerosol_emissions = .false.
  logical :: emists = .false.
  logical :: explvol = .false.
  logical :: radforce = .false.
  logical :: tprhs = .false.
  logical :: qprhs = .false.
  logical :: uprhs = .false.
  logical :: vprhs = .false.
  logical :: qconsav = .false.
  logical :: tprhsc = .false.
  logical :: qprhsc = .false.
  logical :: uprhsc = .false.
  logical :: vprhsc = .false.
  logical :: xconsav = .false.
  logical :: xprhs = .false.
  logical :: xprhsc = .false.
  logical :: xtraconv = .false.
  logical :: xtrachem = .false.
  logical :: xtrapla1 = .false.
  logical :: xtrapla2 = .false.
  logical :: xtrals = .false.
  logical :: aodpth = .false.
  logical :: use_cosp = .false.
  logical :: xtradust = .false.
  logical :: x01 = .false.
  logical :: x02 = .false.
  logical :: x03 = .false.
  logical :: x04 = .false.
  logical :: x05 = .false.
  logical :: x06 = .false.
  logical :: x07 = .false.
  logical :: x08 = .false.
  logical :: x09 = .false.
  logical :: pla = .false.
  logical :: pam = .false.
  logical :: pfrc = .false.
  logical :: cdncfrc = .false.
  logical :: amradfrc = .false.
  logical :: ssradfrc = .false.
  logical :: dsradfrc = .false.
  logical :: bcradfrc = .false.
  logical :: ocradfrc = .false.
  logical :: agcm_classic = .false.
  logical :: cfc11_effective = .false.
  logical :: co2_1ppy = .false.
  logical :: co2_rev1ppy = .false.
  logical :: isnoalb = .false.
  logical :: rad_flux_profs = .false.
  logical :: specified_co2 = .false.
  logical :: with_solvar = .false.
  logical :: use_mcica = .false.
  logical :: transient_ozone_concentrations = .false.
  logical :: salbtable = .false.
  logical :: salbform1 = .false.
  logical :: specified_anncycle_co2_lowlev = .false.
  logical :: decoupled_bgc_co2 = .false.
  logical :: decoupled_rad_co2 = .false.
  logical :: use_gem = .false.
  logical :: canam_mach = .false.

  namelist / phys_options / &
    carbon, mam, cslm, transient_aerosol_emissions, emists, explvol, agcm_classic, &
    radforce, tprhs, qprhs, uprhs, vprhs, qconsav, tprhsc, qprhsc, uprhsc, vprhsc, xconsav, &
    xprhs, xprhsc, xtraconv, xtrachem, xtrapla1, xtrapla2, xtrals, aodpth, use_cosp, &
    xtradust, x01, x02, x03, x04, x05, x06, x07, x08, x09, pla, pam, pfrc, rad_flux_profs, &
    cdncfrc, amradfrc, ssradfrc, dsradfrc, bcradfrc, ocradfrc, cfc11_effective, isnoalb, &
    co2_mult, co2_1ppy, co2_rev1ppy, &
    with_solvar, use_mcica, transient_ozone_concentrations, salbform1, salbtable, specified_co2, &
    specified_anncycle_co2_lowlev, decoupled_bgc_co2, decoupled_rad_co2, use_gem, canam_mach

  ! -- The following line can be removed once we start using namelists
# include "config_phys_from_macros.inc"

  if (present(nml_unit)) then
    rewind(nml_unit)
    read(nml_unit, nml=phys_options)

    if (mynode == 0) then
       write(6, *) "Final model's Physics options:"
       write(6, nml = phys_options)
    end if
  end if

  self%co2_mult = co2_mult
  self%carbon = carbon
  self%mam = mam
  self%cslm = cslm
  self%transient_aerosol_emissions = transient_aerosol_emissions
  self%emists = emists
  self%explvol = explvol
  self%radforce = radforce
  self%tprhs = tprhs
  self%qprhs = qprhs
  self%uprhs = uprhs
  self%vprhs = vprhs
  self%qconsav = qconsav
  self%tprhsc = tprhsc
  self%qprhsc = qprhsc
  self%uprhsc = uprhsc
  self%vprhsc = vprhsc
  self%xconsav = xconsav
  self%xprhs = xprhs
  self%xprhsc = xprhsc
  self%xtraconv = xtraconv
  self%xtrachem = xtrachem
  self%xtrapla1 = xtrapla1
  self%xtrapla2 = xtrapla2
  self%xtrals = xtrals
  self%aodpth = aodpth
  self%use_cosp = use_cosp
  self%xtradust = xtradust
  self%x01 = x01
  self%x02 = x02
  self%x03 = x03
  self%x04 = x04
  self%x05 = x05
  self%x06 = x06
  self%x07 = x07
  self%x08 = x08
  self%x09 = x09
  self%pla = pla
  self%pam = pam
  self%pfrc = pfrc
  self%cdncfrc = cdncfrc
  self%amradfrc = amradfrc
  self%ssradfrc = ssradfrc
  self%dsradfrc = dsradfrc
  self%bcradfrc = bcradfrc
  self%bcradfrc = ocradfrc
  self%agcm_classic = agcm_classic
  self%cfc11_effective = cfc11_effective
  self%co2_1ppy = co2_1ppy
  self%co2_rev1ppy = co2_rev1ppy
  self%isnoalb = isnoalb
  self%rad_flux_profs = rad_flux_profs
  self%specified_co2 = specified_co2
  self%with_solvar = with_solvar
  self%use_mcica = use_mcica
  self%transient_ozone_concentrations = transient_ozone_concentrations
  self%salbtable = salbtable
  self%salbform1 = salbform1
  self%specified_anncycle_co2_lowlev = specified_anncycle_co2_lowlev
  self%decoupled_bgc_co2 = decoupled_bgc_co2
  self%decoupled_rad_co2 = decoupled_rad_co2
  self%use_gem = use_gem
  self%canam_mach = canam_mach

  !
  ! * Consistency check for annual cycle CO2 in lowest level CPP directive.
  !
  if (self%specified_anncycle_co2_lowlev) then
     if (self%specified_co2) then
        if (mynode == 0) write(6, *)'AGCM_TYPES_MOD: INCOMPATIBLE DUELING SPECIFIED CO2 !! '
        call xit('AGCM_TYPES_MOD', -1)
     end if
     if (mynode == 0) write(6, *)'AGCM_TYPES_MOD: FREE-CO2 WITH SPECIFIED ANNUAL CYCLE LOWEST LEVEL'
  end if
  !
  ! * Consistency check for surface albedo options.
  !
  if (self%salbform1 .and. self%salbtable) then
     if (mynode == 0) write(6, *)'AGCM_TYPES_MOD: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
     call xit('AGCM_TYPES_MOD', -2)
  end if

  if (.not. self%transient_aerosol_emissions) call xit('AGCM_TYPES_MOD', -3)
  if (.not. self%transient_ozone_concentrations) call xit('AGCM_TYPES_MOD', -4)

  ! Configuration dependent model sizes and checks
!   if (self%explvol) then
!     levsa = 70
!   else
!     levsa = 1
!   endif
!
!   if (self%use_mcica) mcica = 1
!
!   if (self%use_mcica .or. self%use_cosp) nxloc = 150

  return
end subroutine initialize_phys_options


subroutine initialize_phys_diag( self, nml_unit, mynode )
  class(phys_diag_type), intent(inout) :: self      !< Contains all configurable parameters affecting phys_diag
  integer,               intent(in   ) :: nml_unit  !< Handle to the namelist file
  integer,               intent(in   ) :: mynode    !< MPI CPU tileg
 
  logical :: switch_pbl_diag           = .false.
  logical :: switch_pbl_diag_heights   = .false.
  logical :: switch_pbl_diag_gust      = .false.

  real, allocatable, dimension(:) :: z_pbl 
  integer  :: i_pbl  
 
  ! Namelist for diagnostic switches
  namelist / phys_diag_switches / &
           switch_pbl_diag

  ! Namelist for parameters for planetary boundary layer diagnostics
  namelist / pbl_diag_param / &
           z_pbl

  ! Namelist for diagnostic switches in planetary boundary layer 
  namelist / pbl_diag_switches / &
           switch_pbl_diag_heights, switch_pbl_diag_gust
  
  z_pbl = (/2,10,50,100,150,200,250,300/)
  

  rewind(nml_unit)
  read(nml_unit, nml=phys_diag_switches)

  if (mynode == 0) then
     write(6, *) "Diagnostics to be executed in physics"
     write(6, nml = phys_diag_switches)
  end if
  
  rewind(nml_unit)
  read(nml_unit, nml=pbl_diag_switches)

  if (mynode == 0) then
     write(6, *) "Planetary boundary layer diagnostics to be executed in physics"
     write(6, nml = pbl_diag_switches)
  end if

  rewind(nml_unit)
  read(nml_unit, nml=pbl_diag_param)

  if (mynode == 0) then
     write(6, *) "Parameters for PBL diagnostics to be executed in physics"
     write(6, nml = pbl_diag_param)
  end if

  !Derived parameters
  i_pbl = size(z_pbl)

  ! Diagnostic switches
  self%switch_pbl_diag             = switch_pbl_diag
  
  ! Planatary boundary layer switches
  self%switch_pbl_diag_heights     = switch_pbl_diag_heights
  self%switch_pbl_diag_gust        = switch_pbl_diag_gust

  ! Planatary boundary layer parameters
  self%z_pbl                    = z_pbl
  self%i_pbl                    = i_pbl

end subroutine initialize_phys_diag



subroutine initialize_config( self, nml_unit, mynode )
  class(phys_config_type), intent(inout) :: self
  integer, optional,       intent(in)    :: nml_unit !< Handle to the opened namelist
  integer, optional,       intent(in   ) :: mynode   !< MPI CPU tile

  self%options => phys_options
  call self%options%initialize(nml_unit, mynode)
  self%dims => phys_dims
  call self%dims%initialize(nml_unit)

end subroutine initialize_config

end module agcm_types_mod
