!> Handle the runtime configurations and dimension sizes for the AGCM
module agcm_config_mod

 implicit none; private

 type, public :: agcm_options_type


   logical :: agcm_river_routing
   logical :: biogeochem
   logical :: cf_sites
   logical :: dynrhs
   logical :: isavdts                ! isavdts defines using "YYYYMMDDHH" date-time stamp
   logical :: myrssti                ! MYRSSTI DEFINES RUNNING WITH MULTI-YEAR SST'S AND SEA-ICE.
   logical :: parallel_io
   logical :: relax
   logical :: timers
   logical :: use_canam_32bit

   contains

   procedure, public :: initialize => initialize_agcm_options
 end type agcm_options_type

!> Contains various dimensions associated with arrays in the AGCM. Default values should NOT be set here
 type, public :: agcm_dims_type

  ! Defined in psizes_19 and msizes modules
   integer :: initpool
   integer :: lndcvrmod
   integer :: lndcvr_offset
   integer :: ntld
   integer :: ntlk
   integer :: ntwt
   integer :: ilev
   integer :: ilg
   integer :: ilgd
   integer :: levs
   integer :: levoz
   integer :: levox
   integer :: lmtotal
   integer :: lonp
   integer :: lond
   integer :: lonsl
   integer :: lonsld
   integer :: nlat
   integer :: nlatd
   integer :: ioxtyp
   integer :: ioztyp
   integer :: nnodex

   contains

   procedure, public :: initialize => initialize_agcm_dims
 end type agcm_dims_type

  !> Contains runtime options and various dimensions used throughout the physics
 type, public :: agcm_config_type
   type(agcm_options_type), pointer :: options !< Runtime configurable options
   type(agcm_dims_type)   , pointer :: dims    !< Dimensions of arrays in the physics

   contains

   procedure, public :: initialize => initialize_config
 end type agcm_config_type

! Module variables
 type(agcm_dims_type),    public, target, save :: agcm_dims
 type(agcm_options_type), public, target, save :: agcm_options

 contains

 !> Read in dimensions associated with all arrays in phys_arrays. Currently these are still being set
 !! from CPP macros, but will someday be replaced with namelists
 subroutine initialize_agcm_dims(self, nml_unit)
   use psizes_19
   implicit none

   class(agcm_dims_type),   intent(inout) :: self     !< phys_arrays_dims type to be initialized
   integer, optional,       intent(in)    :: nml_unit !< File unit of an already opened namelist

   ! Defined in a namelist, set default values here
   initpool      = -1000
   lndcvrmod     = 1850
   lndcvr_offset = 0
   ntld          = 1
   ntlk          = 3
   ntwt          = 2
   ilev          = 49
   ilg           = 131
   ilgd          = 195
   levs          = 49
   levoz         = 49
   levox         = 19
   lmtotal       = 64
   lonp          = 128
   lond          = 192
   lonsl         = 128
   lonsld        = 192
   nlat          = 64
   nlatd         = 96
   ioxtyp        = 1
   ioztyp        = 6
   nnodex        = 32

   namelist /agcm_sizes/ ntld, ntlk, ntwt, ilev, ilg, ilgd, levs, levoz, levox, lmtotal, &
                         lonp, lond, lonsl, lonsld, nlat, nlatd, ioxtyp, ioztyp, nnodex

   namelist /ctem_params/ initpool, lndcvrmod, lndcvr_offset

!   if (present(nml_unit)) then
!     rewind(nml_unit)
!     read(nml_unit, agcm_sizes)
!     read(nml_unit, ctem_params)
!   endif

  ! All code within this block can be deleted once we move away from cppdef_sizes
# include "cppdef_sizes.h"
# ifdef _PAR_NTLD
   ntld = _PAR_NTLD
# endif
# ifdef _PAR_NTLK
   ntlk = _PAR_NTLK
# endif
# ifdef _PAR_NTWT
   ntwt = _PAR_NTWT
# endif
# ifdef _PAR_ILEV
   ilev = _PAR_ILEV
# endif
# ifdef _PAR_ILG
   ilg = _PAR_ILG
# endif
# ifdef _PAR_ILGD
   ilgd = _PAR_ILGD
# endif
# ifdef _PAR_LEVS
   levs = _PAR_LEVS
# endif
# ifdef _PAR_LEVOZ
   levoz = _PAR_LEVOZ
# endif
# ifdef _PAR_LEVOX
   levox = _PAR_LEVOX
# endif
# ifdef _PAR_LMTOTAL
   lmtotal = _PAR_LMTOTAL
# endif
# ifdef _PAR_LON
   lonp    = _PAR_LON
# endif
# ifdef _PAR_LOND
   lond    = _PAR_LOND
# endif
# ifdef _PAR_LONSL
   lonsl   = _PAR_LONSL
# endif
# ifdef _PAR_LONSLD
   lonsld  = _PAR_LONSLD
# endif
# ifdef _PAR_NLAT
   nlat    = _PAR_NLAT
# endif
# ifdef _PAR_NLATD
   nlatd   = _PAR_NLATD
# endif
# ifdef _PAR_IOXTYP
   ioxtyp  = _PAR_IOXTYP
# endif
# ifdef _PAR_IOZTYP
   ioztyp  = _PAR_IOZTYP
# endif
# ifdef _PAR_NNODE_A
   nnodex  = _PAR_NNODE_A
# endif
# ifdef _PAR_INITPOOL
   initpool  = _PAR_INITPOOL
# endif
# ifdef _PAR_LNDCVRMOD
   lndcvrmod  = _PAR_LNDCVRMOD
# endif
# ifdef _PAR_LNDCVR_OFFSET
   lndcvr_offset  = _PAR_LNDCVR_OFFSET
# endif

  ! All above code can be deleted once we move away from cppdef_sizes

   ! Derived fom other variables
   !     * total number of tiles.
   im = ntld + ntlk + ntwt
   ntlkd = max(ntlk,1)
   !
   !     * physics tile gathered array dimension
   !
   ilgl = ilg * ntld
   ilgk = ilg * ntlk
   ilgw = ilg * ntwt
   ilgm = max(ilgl,ilgk,ilgw)

   ilglc = ilgl*ican !<
   ilgim = ilg*im !<

   !     * number of model levels
   ilevp1 = ilev + 1

   !     * spectral model grid sizes.
   ilgsl = lonsl + 2
 !  lonsz = 1
   ilgsld = lonsld + 2
   ilat = nlat/nnodex
   ilatd = nlatd/nnodex
   nlatj = max(lonp/lonsl,1)
   nlatjd = max(lond/lonsld,1)
   nlatjm = max(nlatj,nlatjd)
   ilgz = lonsz + 1
   ilg_tp = ilgsl * nlatj + 1
   ilg_td = ilgsld * nlatjd + 1
   idlm = max(ilg * ilev,ilgd * ilev,ilg_tp * ilev)
   ip0j = lonsl * ilat + 1
   ip0jz = lonsz * ilat + 1
   dp0j = lonsld * ilatd + 1
   lon_tp = lonsl * nlatj
   lon_td = lonsld * nlatjd
   ntask_p = lonsl * ilat/lonp
   ntask_d = lonsld * ilatd/lond
   ntask_m = max(ntask_p,ntask_d)
   ntask_tp = ilat/nlatj
   ntask_td = ilatd/nlatjd
   ilh = ilgsl/2
   ilhd = ilgsld/2
   latotal = (lmtotal + 1) * lmtotal/2
   iram = latotal + lmtotal
   lm = lmtotal/nnodex
   lmp1 = lm + 1
   la = latotal/nnodex
   rl = la * ilev
   rs = la * levs
   ip0f = max(max(ilgsld * nlatd,2 * latotal),20000) + 8

   !     * size of gll work array
   ngll = max(ilgsld * nlatd,((ilev + 2) ** 2) * nlatd)

  ! Set fields from namelist
!   self%nrfp = nrfp
!   self%ntld = ntld
!   self%ilev = ilev
!   self%ilg  = ilg
!   self%levoz = levoz
!   self%levox = levox
!   self%ntlk = ntlk
!   self%ntwt = ntwt

 end subroutine initialize_agcm_dims

!> Set runtime configurable parameters affecting phys_arrays. Currently these are being set via CPP keys, but
!! there is hope that they may actually be set from a namelist
 subroutine initialize_agcm_options(self, nml_unit, mynode)
   implicit none

   class(agcm_options_type), intent(inout) :: self !< Contains all configurable parameters in the spectral AGCM
   integer, optional,        intent(in   ) :: nml_unit !< Handle to the namelist file
   integer, optional,        intent(in   ) :: mynode   !< MPI CPU tile

   logical :: agcm_river_routing = .false.
   logical :: biogeochem = .false.
   logical :: cf_sites = .false.
   logical :: dynrhs = .false.
   logical :: isavdts = .false.
   logical :: myrssti = .false.
   logical :: parallel_io = .false.
   logical :: relax = .false.
   logical :: timers = .false.
   logical :: use_canam_32bit = .false.


   namelist / agcm_options / &
     agcm_river_routing, biogeochem, cf_sites, dynrhs, isavdts, myrssti, &
     parallel_io, relax, timers, use_canam_32bit

   ! All code within this block can be deleted once we move away from cppdef_config

   if (present(nml_unit)) then
     rewind(nml_unit)
     read(nml_unit, nml=agcm_options)

     if (mynode == 0) then
        write(6, *) "Final model's AGCM options:"
        write(6, nml = agcm_options)
     end if
   end if

# include "cppdef_config.h"
# ifdef agcm_river_routing
   AGCM_RIVER_ROUTING = .true.
# endif
# ifdef biogeochem
   BIOGEOCHEM         = .true.
# endif
# ifdef cf_sites
   CF_SITES           = .true.
# endif
# ifdef dynrhs
   DYNRHS             = .true.
# endif
# ifdef isavdts
   ISAVDTS            = .true.
# endif
# ifdef myrssti
   MYRSSTI            = .true.
# endif
# ifdef parallel_io
   PARALLEL_IO        = .true.
# endif
# ifdef relax
   RELAX              = .true.
# endif
# ifdef timers
   TIMERS             = .true.
# endif
# ifdef use_canam_32bit
   USE_CANAM_32BIT    = .true.
# endif

#undef agcm_river_routing
#undef biogeochem
#undef cf_sites
#undef dynrhs
#undef isavdts
#undef myrssti
#undef parallel_io
#undef relax
#undef timers
#undef use_canam_32bit

   self%agcm_river_routing = agcm_river_routing
   self%biogeochem = biogeochem
   self%cf_sites = cf_sites
   self%dynrhs = dynrhs
   self%isavdts = isavdts
   self%myrssti = myrssti
   self%parallel_io = parallel_io
   self%relax = relax
   self%timers = timers
   self%use_canam_32bit = use_canam_32bit

 end subroutine initialize_agcm_options

 subroutine initialize_config(self, nml_unit, mynode)
   class(agcm_config_type), intent(inout) :: self
   integer, optional,       intent(in)    :: nml_unit !< Handle to the opened namelist
   integer, optional,       intent(in   ) :: mynode   !< MPI CPU tile

   self%options => agcm_options
   call self%options%initialize(nml_unit, mynode)
   self%dims => agcm_dims
   call self%dims%initialize(nml_unit)

 end subroutine initialize_config

end module agcm_config_mod
