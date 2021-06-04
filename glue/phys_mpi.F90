! #include "cppdef_config.h"
#include "memory_macros.h"
!> Contains 'common row' arrays and sizes
module phys_mpi_mod

! Dimensions that are defined in other modules
use compar,    only : nrmfld, isaintt, kextt, isdust, isdiag, isdnum, kintt, isaintt
use msizes,    only : lonsz
use psizes_19, only : ictem, ican, ignd, levozc, levwf, levair, nlklm, levsa
use rdmod,     only : nbs, nbl

implicit none; private
type, public :: phys_mpi_options_type
  logical :: flake
  logical :: cslm
  logical :: transient_aerosol_emissions
  logical :: emists
  logical :: agcm_ctem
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
  logical :: rad_flux_profs

  contains

  procedure, private :: initialize => initialize_phys_mpi_options
end type phys_mpi_options_type

!> Contains various dimensions associated with arrays in phys_mpi. Default values should NOT be set here
type, public :: phys_mpi_dims_type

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

  ! Defined in compar
  integer :: nrmfld
  integer :: kextt
  integer :: isdust
  integer :: isdiag
  integer :: isdnum
  integer :: kintt
  integer :: isaintt

  ! Defined in rdmod_mod
  integer :: nbs
  integer :: nbl

  ! Defined in psizes
  integer :: ictem
  integer :: ican
  integer :: ignd
  integer :: levozc
  integer :: levwf
  integer :: levair
  integer :: nlklm

  ! Derived from other variables
  integer :: im

  ! Defined based on configuration
  integer :: levsa

  contains

  procedure, private :: initialize => initialize_phys_mpi_dims
end type phys_mpi_dims_type

!> Holds prognostic and diagnostic arrays used in the CCCma physics
type, public :: phys_mpi_type
!     * GENERAL PHYSICS ARRAYS.

  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ALMCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ALMXROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CICROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CLCVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CLWROW
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  CSALROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  CSALROT
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CVARROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CVMCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CVSGROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  H2O2ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  H2O2ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  HNO3ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  HNO3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  HRLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  HRSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  HRLCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  HRSCROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NH3ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NH3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NH4ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NH4ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NO3ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  NO3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  O3ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  O3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOZC_DIM_) ::  O3CROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOZC_DIM_) ::  O3CROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  OHROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOX_DIM_) ::  OHROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OMETROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOZ_DIM_) ::  OZROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVOZ_DIM_) ::  OZROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QWF0ROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QWFMROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RHROW
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  SALBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  SALBROT
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SCDNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SCLFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SLWCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TACNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TBNDROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TBNDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  EA55ROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  EA55ROW
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  WRKAROL
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  WRKBROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ZDETROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  SFRCROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ALTIROW
!
!     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
!     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
!
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FTOXROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FTOYROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TDOXROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TDOYROW

  ! FTNEROW,FTNWROW - EAST & WEST COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! FTNYROW         - Y COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! TDNXROW,TDNYROW - X,Y COMPONENTS OF NON-ORO GW TENDENCIES
  ! RHOGROW         - DENSITY AS SEEN IN NON-ORO SCHEME

   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: FTNEROW
   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: FTNWROW
   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: FTNYROW
   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: TDNXROW
   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: TDNYROW
   real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: RHOGROW

!
!     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
!     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
!     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PHIEROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ALPHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BEGIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BEGKROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BEGLROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BEGOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BEGROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BWGIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BWGKROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BWGLROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BWGOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BWGROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CBMFROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CHFXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CICTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  CLBROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDAROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLWTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CQFXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  CSBROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSDROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  CSDROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  CSFROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSZROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DELTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DMSOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DMSOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EDMSROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EDMSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EMISROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  EMISROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ENVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDLCROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FDLCROT
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FDLROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLAMROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLAMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLANROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLANROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FLGROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLKRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLKUROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLNDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSAMROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSAMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSANROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSANROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSDCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSDROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FSDROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FSFROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGOROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FSGROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSIROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FSIROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSLOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSLOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSRCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSSCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSVROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSVROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FSVROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  FSDBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  FSDBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  FSFBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  FSFBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  CSDBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  CSDBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  CSFBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  CSFBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  FSSBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  FSSBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NBS_DIM_) ::  FSSCBROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NBS_DIM_) ::  FSSCBROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GAMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GICNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GTAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GTROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  GTROT
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  GTROX
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HSEAROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFSGROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLRCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PARROL
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  PARROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PBLHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PBLTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCHFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PHISROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PLHFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PMSLROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PSAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PSHFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PSIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PWATROM
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PWATROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFSLROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFSOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QTPFROM
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QTPHROM
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QTPTROM
  real ALLOCABLE_, dimension(ILG_DIM_) ::  RAINSROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SICNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SICROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SIGXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLIMROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLIMRlw
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLIMRsh
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLIMRlh
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SNOROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  SNOROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SNOWSROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SQROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SRHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SRHNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SRHXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  STMNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  STMXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  STROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SUROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWAROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWXUROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWXVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TCVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TFXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UFSROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UFSIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UFSOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFSROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFSIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFSOROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKMROW  ! Momentum eddy diffusivities
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKHROW  ! Temperature eddy diffusivities
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKQROW  ! Water vapour eddy diffusivities

  ! TKE ADDITIONAL FIELDS.

  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: TKEMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: XLMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: SVARROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,ILEV_DIM_) :: XLMROT

!     INSTANTANEOUS VARIABLES FOR SAMPLING

  real ALLOCABLE_, dimension(ILG_DIM_) ::  SWROL      ! Wind speed
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SRHROL     ! Near-surface Relative Humidity
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPROL     ! Total precip
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPNROL    ! Snow precip
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPCROL    ! Convective precip
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFSIROL    ! Evaporation including Sublimation and Transpiration
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFNROL     ! Surface Snow and Ice Sublimation Flux
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFVFROL    !
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UFSINSTROL ! Surface Downward Eastward Wind Stress
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFSINSTROL ! Surface Downward Northward Wind Stress
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLIROL    ! Surface Upward Latent Heat Flux
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSIROL    ! Surface Upward Sensible Heat Flux
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDLROL     ! Surface Downwelling Longwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGROL     ! Net Longwave Radiation (subtract from FDL to get upward flux)
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSSROL     ! Surface Downwelling Shortwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGROL     ! Net Shortwave Radiation (subtract from FSS to get upward flux)
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSSCROL    ! Surface Downwelling Clear-Sky Shortwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGCROL    ! Surface Upwelling Clear-Sky Shortwave Radiation
                                                      ! (subtract from FSSC to get upward flux)
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDLCROL    ! Surface Downwelling Clear-Sky Longwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSOROL     ! TOA Incident Shortwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSRROL     ! Top-of-Atmosphere Outgoing Shortwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLRROL     ! TOA Outgoing Longwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLRCROL    ! TOA Outgoing Clear-Sky Longwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSRCROL    ! TOA Outgoing Clear-Sky Shortwave Radiation
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PWATIROL   ! Water Vapor Path
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDTROL    ! Total Cloud Cover Percentage
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLWTROL    ! Condensed Water Path (liquid)
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CICTROL    ! Condensed Water Path (ice)
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BALTROL    ! Net Downward Radiative Flux at Top of Model
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PMSLIROL   ! Sea Level Pressure
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CDCBROL    ! Fraction of Time Convection Occurs in Cell
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSCBROL    ! Fraction of Time Shallow Convection Occurs
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GTROL      ! Surface Temperature

  real ALLOCABLE_, dimension(ILG_DIM_) ::  TCDROL     ! Pressure at top of convection
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BCDROL     ! Pressure at bottom of convection
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PSROL      ! Surface pressure

  real ALLOCABLE_, dimension(ILG_DIM_) ::  STROL      ! Near surface temperature
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SUROL      ! Near surface east wind
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SVROL      ! Near surface north wind

! INSTANTANEOUS 3D FIELDS
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DMCROL  ! Net convective mass flux
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TAROL   ! Temperature (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UAROL   ! Eastward wind (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VAROL   ! Northward wind (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QAROL   ! Specific humidity (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RHROL   ! Relative humidity (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ZGROL   ! Geopotential height (from physics)
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKHROL  ! Eddy coefficient for temperature
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKMROL  ! Eddy coefficient for momentum
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RKQROL  ! Water vapour eddy diffusivities
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTLCROL ! Clear-sky LW heating rate
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTSCROL ! Clear-sky SW heating rate

  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPROL  ! Temperature tendency from model physics
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPPROL  !
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPVROL  !
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPLROL  ! Temperature tendency from LW heating
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPSROL  ! Temperature tendency from SW heating
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPCROL  ! Temperature tendency from convection
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPMROL  ! Temperature tendency from convection

  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPCROL  ! Specific humidity tendency from convection
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPMROL  ! Specific humidity tendency from convection
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPPROL  !
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPVROL  !
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPROL  ! Specific humidity tendency from model physics

!
!     * 3-HOUR SAVE FIELDS.
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDT3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFL3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFS3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROF3HROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WGL3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WGF3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCP3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPC3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPL3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPS3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPN3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDL3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FDLC3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLG3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSS3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSSC3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSD3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSG3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGC3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SQ3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SU3HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SV3HROW

  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLR3HROW ! All-sky outgoing thermal TOA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSR3HROW ! All-sky outgoing solar TOA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OLRC3HROW ! Clear-sky outgoing thermal TOA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSRC3HROW ! Clear-sky outgoing solar TOA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSO3HROW ! Incident solar at TOA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PWAT3HROW ! Precipitable water
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLWT3HROW ! Vertically integrated non-precipitating liquid water
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CICT3HROW ! Vertically integrated non-precipitating ice water
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PMSL3HROW ! Sea-level pressure
  integer ALLOCABLE_, dimension(ILG_DIM_,FOUR_DIM_) ::  ISEEDROW
!     * LAKES.
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BLAKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HLAKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LDMXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LLAKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LRIMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LRINROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LUIMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LUINROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LZICROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DELUROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DTMPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXPWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GREDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  NLKLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  RHOMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  T0LKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TKELROW
  real ALLOCABLE_, dimension(ILG_DIM_,NLKLM_DIM_) ::  TLAKROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FNLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFCLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HMFLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PILROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LSHPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LTAVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LTICROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LTMXROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LTSNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LTWBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LZSNROW
!
!     * EMISSIONS.
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EOSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EOSTROL
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESCVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EHCVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESEVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EHEVROW
!
  real ALLOCABLE_, dimension(ILG_DIM_,LEVWF_DIM_) ::  FBBCROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVWF_DIM_) ::  FBBCROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVAIR_DIM_) ::  FAIRROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVAIR_DIM_) ::  FAIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SAIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSFCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SBIOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSHIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSTKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SFIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SAIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSFCROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SBIOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSHIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SSTKROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   SFIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OAIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSFCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OBIOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSHIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSTKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OFIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OAIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSFCROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OBIOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSHIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OSTKROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   OFIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BAIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSFCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BBIOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSHIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSTKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BFIRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BAIRROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSFCROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BBIOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSHIROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BSTKROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BFIRROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   AMLDFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   AMLDFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REAMFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REAMFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEAMFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEAMFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   FR1FROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   FR1FROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   FR2FROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   FR2FROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   SSLDFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   SSLDFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   RESSFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   RESSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VESSFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VESSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   DSLDFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   DSLDFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REDSFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REDSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEDSFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEDSFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   BCLDFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   BCLDFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REBCFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REBCFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEBCFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEBCFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   OCLDFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   OCLDFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REOCFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   REOCFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEOCFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   VEOCFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   ZCDNFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   ZCDNFROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   BCICFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::   BCICFROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BCDPFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::   BCDPFROL
!
!     * GENERAL TRACER ARRAYS.
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XFSROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XSFXROL
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XSFXROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XSRFROL
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XSRFROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTPFROM
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTPHROM
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTPTROM
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTVIROS
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTVIROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTRAC_DIM_) ::  XTVIROM
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XWF0ROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XWFMROL
!
!     * LAND SURFACE SCHEME ARRAYS.
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  ALICROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  ALVCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  CLAYROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  CMASROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  DZGROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  FCANROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  GFLXROW
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  HFCGROW
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  HMFGROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  LAMNROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  LAMXROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  LNZ0ROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  ORGMROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  PORGROW
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  FCAPROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  DLZWROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  PORGROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THFCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THLWROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THRROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THMROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  BIROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  PSISROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  GRKSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THRAROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  HCPSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TCSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  PSIWROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  ZBTWROT
  integer ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  ISNDROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  QFVGROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  ROOTROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  SANDROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  TGROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TGROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THICROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THLQROT
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  WGFROW
  real ALLOCABLE_, dimension(ILG_DIM_,IGND_DIM_) ::  WGLROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ANROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  ANROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  DPTHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  ALGDVROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  ALGDNROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  ALGWVROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  ALGWNROT
  integer ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  IGDRROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DPTHROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  DRNROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FLGVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FNLAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FNROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FNROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FSGVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FVGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FVNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GSNOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HBLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFCNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFCVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFLVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HFSVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HMFNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  HMFVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ILMOROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  MVROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  MVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PCPNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PETROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PIGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PINROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PIVFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PIVLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFVFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  QFVLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  RHONROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  RHONROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFBROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  REFROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  REFROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  BCSNROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BCSNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFOROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROFVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ROVGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SKYGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SKYNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SMLTROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  SOCIROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TBASROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TBASROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TNROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  TNROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TTROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TTROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TVROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TVROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  UEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WTABROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WTRGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WTRNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WTRVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WVFROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  WVFROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WVLROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  WVLROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ZNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DEPBROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TPNDROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ZPNDROW
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  ZPNDROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TAVROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  QAVROT
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WSNOROW
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  WSNOROT

  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_) ::  FAREROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,FOUR_DIM_) ::  TSFSROT
!
!     * CTEM RELATED VARIABLES
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  CFCANROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  CALVCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_PLUS_ONE) ::  CALICROT

  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  ZOLNCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  CMASCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_,  IGND_DIM_) ::  RMATCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_, IGND_DIM_) ::  RTCTMROT

  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  AILCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  PAICROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICAN_DIM_) ::  SLAICROT

  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  FCANCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  TODFCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  AILCGROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  SLAIROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  CO2CG1ROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  CO2CG2ROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  CO2CS1ROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  CO2CS2ROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  ANCGRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  ANCSRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  RMLCGRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  RMLCSRTL

  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  FSNOWRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TCANORTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TCANSRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  TARTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  CFLUXCSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  CFLUXCGROT

  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TBARRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TBARCRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TBARCSRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TBARGRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  TBARGSRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THLIQCRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THLIQGRTL
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,IGND_DIM_) ::  THICECRTL
!
!     * INVARIANT.
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WETFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WETSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  LGHTROW
!
!     * TIME VARYING.
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_PLUS_ONE) ::  SOILCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_PLUS_ONE) ::  LITRCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  ROOTCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  STEMCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  GLEAFCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  BLEAFCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  FALLHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  POSPHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  LEAFSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  GROWTROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  LASTRROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  LASTSROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  THISYLROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  STEMHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  ROOTHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,TWO_DIM_) ::  TEMPCROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  AILCBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  BMASVROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  VEGHROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  ROOTDROT
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  PREFROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_,ICTEM_DIM_) ::  NEWFROT
!
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  CVEGROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  CDEBROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  CHUMROT
  real ALLOCABLE_, dimension(ILG_DIM_,NTLD_DIM_) ::  FCOLROT
!
!     * CTEM DIAGNOSTIC OUTPUT FIELDS.
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CVEGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CDEBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CHUMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLAIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFGPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFFVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFFDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFLVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFLDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFLHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CBRNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFHTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFLFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRMROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CVGLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CVGSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CVGRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFNRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CH4HROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CH4NROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WFRAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CW1DROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CW2DROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FCOLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ICTEM_DIM_) ::  CURFROW

!     Additional CTEM related CMIP6 output

  real ALLOCABLE_, dimension(ILG_DIM_) ::  BRFRROW   ! baresoilFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C3CRROW   ! cropFracC3
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C4CRROW   ! cropFracC4
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CRPFROW   ! cropFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C3GRROW   ! grassFracC3
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C4GRROW   ! grassFracC4
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GRSFROW   ! grassFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BDTFROW   ! treeFracBdlDcd
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BETFROW   ! treeFracBdlEvg
  integer ALLOCABLE_, dimension(ILG_DIM_) ::  NDTFROW   ! treeFracNdlDcd
  integer ALLOCABLE_, dimension(ILG_DIM_) ::  NETFROW   ! treeFracNdlEvg
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TREEROW   ! treeFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VEGFROW   ! vegFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C3PFROW   ! c3PftFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  C4PFROW   ! c4PftFrac
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLNDROW   ! cLand

!
! Instantaneous output (used for subdaily output)
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFGPROL  ! GPP
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRVROL  ! RA
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRHROL  ! RH
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CFRDROL  ! RH

!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VTAUROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VTAUROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_EXT_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_EXT_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_SSA_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_SSA_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_G_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBS_DIM_) ::  SW_G_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_EXT_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_EXT_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_SSA_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_SSA_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_G_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_,NBL_DIM_) ::  LW_G_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  W055_EXT_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  W055_EXT_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  W055_VTAU_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  W055_VTAU_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W055_EXT_GCM_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W055_EXT_GCM_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  W110_EXT_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  W110_EXT_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  W110_VTAU_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  W110_VTAU_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W110_EXT_GCM_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W110_EXT_GCM_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  PRESSURE_SA_ROW
  real ALLOCABLE_, dimension(ILG_DIM_,LEVSA_DIM_) ::  PRESSURE_SA_ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TROPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TROPROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SPOTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST01ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST02ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST03ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST04ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST06ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST13ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST14ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST15ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST16ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ST17ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SUZ0ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SUZ0ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PDSFROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  PDSFROL

! Note that for vertical profiles
! Level 1 is the top of atmosphere
! Level 2 is the top of the model
! Level ILEV_DIM_PLUS_TWO is the surface
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsaurow  !< Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsadrow  !< Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flaurow  !< Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fladrow  !< Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscurow  !< Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscdrow  !< Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcurow  !< Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcdrow  !< Downward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsaurol  !< Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsadrol  !< Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flaurol  !< Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fladrol  !< Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscurol  !< Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscdrol  !< Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcurol  !< Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcdrol  !< Downward clear-sky longwave flux profile


  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fsaurow_r  ! Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fsadrow_r  ! Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flaurow_r  ! Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fladrow_r  ! Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fscurow_r  ! Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fscdrow_r  ! Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flcurow_r  ! Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flcdrow_r  ! Downward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fsaurol_r  ! Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fsadrol_r  ! Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flaurol_r  ! Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fladrol_r  ! Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fscurol_r  ! Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  fscdrol_r  ! Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flcurol_r  ! Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO,NRFP_DIM_) ::  flcdrol_r  ! Downward clear-sky longwave flux profile
!
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  RDTROW_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  RDTROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  RDTROM_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  HRSROW_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  HRLROW_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  HRSCROW_R
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRFP_DIM_) ::  HRLCROW_R

  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSGROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  CSBROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSSROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSSCROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  CLBROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FLGROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FDLROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FDLCROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSRROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSRCROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSOROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  OLRROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  OLRCROL_R
  real ALLOCABLE_, dimension(ILG_DIM_,NRFP_DIM_) ::  FSLOROL_R

  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NRFP_DIM_) ::  CSBROT_R
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NRFP_DIM_) ::  CLBROT_R
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NRFP_DIM_) ::  FSGROT_R
  real ALLOCABLE_, dimension(ILG_DIM_,IM_DIM_,NRFP_DIM_) ::  FLGROT_R
  integer ALLOCABLE_, dimension(ILG_DIM_) ::  KTHROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPROW
  real ALLOCABLE_, dimension(ILG_DIM_,TWO_DIM_) ::  QADDROW
  real ALLOCABLE_, dimension(ILG_DIM_,TWO_DIM_) ::  QTPHROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPKROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTPSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTSCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  TTLCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QTPVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPGROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  UTPVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPGROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VTPVROW
  real ALLOCABLE_, dimension(ILG_DIM_,TWO_DIM_,NTRAC_DIM_) ::  XADDROW
  real ALLOCABLE_, dimension(ILG_DIM_,TWO_DIM_,NTRAC_DIM_) ::  XTPHROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPFROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  XTPVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BCDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  BCSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CAPEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CDCBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CINHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CSCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DMCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DMCDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DMCUROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SMCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TCDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TCSROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DD4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DOX4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DOXDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESFSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EAISROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESTSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EFISROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESFBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EAIBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESTBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EFIBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESFOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EAIOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESTOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EFIOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EDSLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EDSOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESVCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ESVEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  NOXDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDD4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDL4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDS4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DDDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DDBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DDOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DDSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDLDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDLBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDLOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDLSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDDDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDDBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDDOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDDSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDSDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDSBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDSOROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDSSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DD6ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PHDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PHLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PHSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SDHPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SDO3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLHPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SLO3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SSHPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SSO3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDD6ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDL6ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  WDS6ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SSLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RESSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VESSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DSLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  REDSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VEDSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  BCLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  REBCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VEBCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OCLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  REOCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VEOCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  AMLDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  REAMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VEAMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FR1ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FR2ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ZCDNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  BCICROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  OEDNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  OERCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OIDNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OIRCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SVVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PSVVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  SVMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  SVCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_) ::  PNVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  PNMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  PNCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_) ::  PSVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  PSMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  PSCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_) ::  QNVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  QNMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  QNCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_) ::  QSVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  QSMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  QSCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QGVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  QGMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  QGCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  QDVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  QDMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  QDCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_) ::  ONVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  ONMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,NRMFLD_DIM_) ::  ONCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_) ::  OSVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  OSMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISAINTT_DIM_,KINTT_DIM_,NRMFLD_DIM_) ::  OSCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OGVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  OGMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  OGCBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  DEVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  PDEVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_,NRMFLD_DIM_) ::  DEMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_,NRMFLD_DIM_) ::  DECBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DIVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PDIVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  DIMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  DICBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  REVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_) ::  PREVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_,NRMFLD_DIM_) ::  REMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,KEXTT_DIM_,NRMFLD_DIM_) ::  RECBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RIVBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PRIVROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  RIMBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NRMFLD_DIM_) ::  RICBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SULIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSUIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VSUIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F1SUROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F2SUROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  BCLIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RBCIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VBCIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F1BCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F2BCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  OCLIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ROCIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  VOCIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F1OCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  F2OCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SNCNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SSUNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SCNDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SGSPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CCNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CC02ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CC04ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CC08ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CC16ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CCNEROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ACASROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ACOAROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ACBCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ACSSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  ACMDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  NTROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  N20ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  N50ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  N100ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  N200ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  WTROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W20ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W50ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W100ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  W200ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RCRIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SUPSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  HENRROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  O3FRROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  H2O2FRROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  WPARROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PM25ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  PM10ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DM25ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DM10ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VNCNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSCDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VGSPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VOAEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VBCEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMDEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSSEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VOAWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VBCWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMDWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSSWROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VOADROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VBCDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMDDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSSDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VOAGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VBCGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMDGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSSGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VOACROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VBCCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMDCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSSCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VASIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VAS1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VAS2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VAS3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VCCNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VCNEROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CORNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CORMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSN1ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSM1ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSN2ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSM2ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSN3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RSM3ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SDNUROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SDMAROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SDACROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SDCOROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SSSNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SMDNROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SIANROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SSSMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SMDMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SEWMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SSUMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SOCMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SBCMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,ISDNUM_DIM_) ::  SIWMROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDIAG_DIM_) ::  SDVLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRN1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRM1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRN2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRM2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRN3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRM3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DEFAROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DEFCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDUST_DIM_) ::  DMACROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDUST_DIM_) ::  DMCOROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDUST_DIM_) ::  DNACROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDUST_DIM_) ::  DNCOROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDIAG_DIM_) ::  DEFXROW
  real ALLOCABLE_, dimension(ILG_DIM_,ISDIAG_DIM_) ::  DEFNROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TNSSROW           ! total number for sea salt
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TNMDROW           ! total number for mineral dust
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TNIAROW           ! total number for internally mixed aerosol
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TMSSROW           ! total number for sea salt
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TMMDROW           ! total mass for mineral dust
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TMOCROW           ! total mass for organic carbon
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TMBCROW           ! total mass for black carbon
  real ALLOCABLE_, dimension(ILG_DIM_) ::  TMSPROW           ! total mass for annonia sulphate
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SNSSROW    ! number size distribution for sea salt
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SNMDROW    ! number size distribution for mineral
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SNIAROW    ! number size distribution for internally mixed aerosol
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SMSSROW    ! mass size distribution for sea salt
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SMMDROW    ! mass size distribution for mineral dust
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SMOCROW    ! mass size distribution for organic carbon
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SMBCROW    ! mass size distribution for black carbon
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SMSPROW    ! mass size distribution for annonia sulphate
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SIWHROW    ! water for internally mixed aerosols
  real ALLOCABLE_, dimension(ILG_DIM_,ISDNUM_DIM_) ::  SEWHROW    ! water for externally mixed aerosols
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  AGGROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  AUTROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CNDROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  DEPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  EVPROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FRHROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FRKROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  FRSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  MLTIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  MLTSROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RACLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RAINROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SACIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SACLROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SNOWROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SUBROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SEDIROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RLIQROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RICEROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RLNCROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CLIQROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CICEROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RLIQROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RICEROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RLNCROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CLIQROL
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  CICEROL
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VAGGROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VAUTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VCNDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VDEPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VEVPROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFRHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFRKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VFRSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMLIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VMLSROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VRCLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSCIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSCLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSUBROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VSEDIROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  RELIQROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  REICEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDLIQROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDICEROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CTLNCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLLNCROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  RELIQROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  REICEROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDLIQROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLDICEROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CTLNCROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  CLLNCROL

!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXBTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODBTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODBVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFBTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABBTROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXB5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXBTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODB5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODBTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODBVROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFB5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFBTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABB5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABBTROL
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODSVROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS3ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS4ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS5ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABSTROW
!
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXS5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  EXSTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODS5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODSTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ODSVROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFS5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  OFSTROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS1ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS2ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS3ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS4ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABS5ROL
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ABSTROL
!
! COSP INPUT
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RMIXROW ! RAIN MIXING RATIO
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SMIXROW ! SNOW MIXING RATIO
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  RREFROW ! RAIN EFFECTIVE PARTICLE RADIUS
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) ::  SREFROW ! SNOW EFFECTIVE PARTICLE RADIUS
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DUWDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DUSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  DUTHROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  USMKROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FALLROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FA10ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FA2ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  FA1ROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  GUSTROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  ZSPDROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  VGFRROW
  real ALLOCABLE_, dimension(ILG_DIM_) ::  SMFRROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X01ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X02ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X03ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X04ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X05ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X06ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X07ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X08ROW
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_,NTRAC_DIM_) ::  X09ROW

  type(phys_mpi_options_type) :: options
  type(phys_mpi_dims_type)    :: dims

  contains

  procedure, public :: initialize => initialize_phys_mpi
  procedure, public :: setup
  procedure, public :: finalize

end type phys_mpi_type

!> Contains various runtime configurable parameters associated with phys_mpi
contains

!> Read in dimensions associated with all arrays in phys_mpi. Currently these are still being set
!! from CPP macros, but will someday be replaced with namelists
subroutine initialize_phys_mpi_dims( self, options, nml_unit )
  class(phys_mpi_dims_type),   intent(inout) :: self     !< phys_mpi_dims type to be initialized
  type(phys_mpi_options_type), intent(in)   :: options !< Initialized configuration type
  integer, optional,           intent(in)    :: nml_unit !< File unit of an already opened namelist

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

  namelist /phys_mpi_dims/ nrfp, ntld, ilev, ilg, ntrac, levoz, levox, ntlk, ntwt

  if (present(nml_unit)) then
    rewind(nml_unit)
    read(nml_unit, phys_mpi_dims)
  endif

  ! All code within this block can be deleted once we move away from cppdef_sizes
# ifdef _PAR_NRFP
  nrfp = _PAR_NRFP
# endif
# ifdef _PAR_NTLD
  ntld = _PAR_NTLD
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
  self%ntrac = ntrac
  self%levoz = levoz
  self%levox = levox
  self%ntlk = ntlk
  self%ntwt = ntwt

  ! Set fields from compar
  self%nrmfld = nrmfld
  self%kextt  = kextt
  self%isdust = isdust
  self%isdiag = isdiag
  self%isdnum = isdnum
  self%kintt  = kintt

  ! Set fields from rdmod
  self%nbs = nbs
  self%nbl = nbl

  ! Set in psizes
  self%ictem = ictem
  self%ican  = ican
  self%ignd  = ignd
  self%levozc = levozc
  self%isaintt = isaintt
  self%levwf   = levwf
  self%levair  = levair
  self%nlklm   = nlklm
  self%levsa = levsa

  ! Derived fom other variables
  self%im = ntld + ntlk + ntwt

  ! Configuration dependent
  if (options%explvol) then
    self%levsa = 70
  else
    self%levsa = 1
  endif

end subroutine initialize_phys_mpi_dims

!> Set runtime configurable parameters affecting phys_mpi. Currently these are being set via CPP keys, but
!! there is hope that they may actually be set from a namelist
subroutine initialize_phys_mpi_options( self, nml_unit )
  class(phys_mpi_options_type), intent(inout) :: self !< Contains all configurable parameters affecting phys_mpi
  integer, optional,           intent(in   ) :: nml_unit !< Handle to the namelist file

  logical :: flake = .false.
  logical :: cslm = .false.
  logical :: transient_aerosol_emissions = .false.
  logical :: emists = .false.
  logical :: agcm_ctem = .false.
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
  logical :: rad_flux_profs = .false.

  namelist / phys_mpi_options /flake, cslm, cslm, flake, transient_aerosol_emissions, emists, agcm_ctem, explvol, &
                          radforce, tprhs, qprhs, uprhs, vprhs, qconsav, tprhsc, qprhsc, uprhsc, vprhsc, xconsav, &
                          xprhs, xprhsc, xtraconv, xtrachem, xtrapla1, xtrapla2, xtrals, aodpth, use_cosp, &
                          xtradust, x01, x02, x03, x04, x05, x06, x07, x08, x09, pla, pam, pfrc, rad_flux_profs

  if (present(nml_unit)) then
    rewind(nml_unit)
    read(nml_unit,nml=phys_mpi_options)
  endif

  ! -- All code within this block can be deleted once we start using namelists
# ifdef flake
  flake = .true.
# endif
# ifdef cslm
  cslm = .true.
# endif
# ifdef transient_aerosol_emissions
  transient_aerosol_emissions = .true.
# endif
# ifdef emists
  emists = .true.
# endif
# ifdef agcm_ctem
  agcm_ctem = .true.
# endif
# ifdef explvol
  explvol = .true.
# endif
# ifdef radforce
  radforce = .true.
# endif
# ifdef tprhs
  tprhs = .true.
# endif
# ifdef qprhs
  qprhs = .true.
# endif
# ifdef uprhs
  uprhs = .true.
# endif
# ifdef vprhs
  vprhs = .true.
# endif
# ifdef qconsave
  qconsav = .true.
# endif
# ifdef tprhsc
  tprhsc = .true.
# endif
# ifdef qprhsc
  qprhsc = .true.
# endif
# ifdef uprhsc
  uprhsc = .true.
# endif
# ifdef vprhsc
  vprhsc = .true.
# endif
# ifdef xconsav
  xconsav = .true.
# endif
# ifdef xprhs
  xprhs = .true.
# endif
# ifdef xprhsc
  xprhsc = .true.
# endif
# ifdef xtraconv
  xtraconv = .true.
# endif
# ifdef xtrachem
  xtrachem = .true.
# endif
# ifdef xtrapla1
  xtrapla1 = .true.
# endif
# ifdef xtrapla2
  xtrapla2 = .true.
# endif
# ifdef xtrals
  xtrals = .true.
# endif
# ifdef aodpth
  aodpth = .true.
# endif
# ifdef use_cosp
  use_cosp = .true.
# endif
# ifdef xtradust
  xtradust = .true.
# endif
# ifdef x01
  x01 = .true.
# endif
# ifdef x02
  x02 = .true.
# endif
# ifdef x03
  x03 = .true.
# endif
# ifdef x04
  x04 = .true.
# endif
# ifdef x05
  x05 = .true.
# endif
# ifdef x06
  x06 = .true.
# endif
# ifdef x07
  x07 = .true.
# endif
# ifdef x08
  x08 = .true.
# endif
# ifdef x09
  x09 = .true.
# endif
# ifdef pla
  pla = .true.
# endif
# ifdef pam
  pam = .true.
# endif
# ifdef pfrc
  pfrc = .true.
# endif
# ifdef rad_flux_profs
  rad_flux_profs = .true.
# endif
  ! -- All code abve this block can be deleted once we start using namelists
  self%flake = flake
  self%cslm = cslm
  self%transient_aerosol_emissions = transient_aerosol_emissions
  self%emists = emists
  self%agcm_ctem = agcm_ctem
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
  self%rad_flux_profs = rad_flux_profs
end subroutine initialize_phys_mpi_options

!> Main initializer for a new instance of phys_mpi
subroutine initialize_phys_mpi(self, nml_unit)
  class(phys_mpi_type),                intent(inout) :: self     !< The instance of phys_mpi to be initialized
  integer, optional,                   intent(in   ) :: nml_unit !< File containing phys_mpi related namelists

  call self%options%initialize(nml_unit)
  call self%dims%initialize(self%options,nml_unit)

end subroutine initialize_phys_mpi

!> In the case ofAllocates all of the arrays based on previously read in configurable parameters and dimensions
subroutine setup( self )
  class(phys_mpi_type), target, intent(inout) :: self !< The phys_mpi type to be all allocated

  type(phys_mpi_dims_type),    pointer :: dims
  type(phys_mpi_options_type), pointer :: options

  integer, pointer :: nrfp, ntld, ilev, ilg, ntrac, levoz, levox, nrmfld, kextt, isdust, isdiag, isdnum, &
                      kintt, nbs, nbl, ictem, ican, ignd, levozc, isaintt, levwf, levair, nlklm, im, levsa
  integer :: allocate_status


  dims => self%dims
  options => self%options

  nrfp => dims%nrfp;    ntld => dims%ntld;     ilev => dims%ilev;     ilg => dims%ilg
  ntrac => dims%ntrac;  levoz => dims%levoz;   levox => dims%levox;   nrmfld => dims%nrmfld
  kextt  => dims%kextt; isdust => dims%isdust; isdiag => dims%isdiag; isdnum => dims%isdnum
  kintt  => dims%kintt; nbs => dims%nbs;       nbl => dims%nbl;       ictem => dims%ictem;
  ican => dims%ican;    ignd => dims%ignd;     levozc => dims%levozc; isaintt => dims%isaintt;
  levwf => dims%levwf;  levair => dims%levair; nlklm => dims%nlklm;   im => dims%im;
  levsa => dims%levsa

#ifdef _DYNAMIC_ALLOCATION
  allocate(self%almcrow(ilg,ilev)); self%almcrow(:,:) = 0.
  allocate(self%almxrow(ilg,ilev)); self%almxrow(:,:) = 0.
  allocate(self%cicrow(ilg,ilev));  self%cicrow(:,:) = 0.
  allocate(self%clcvrow (ilg,ilev)); self%clcvrow(:,:) = 0.
  allocate(self%cldrow  (ilg,ilev)); self%cldrow(:,:) = 0.
  allocate(self%clwrow  (ilg,ilev))
  allocate(self%csalrol (ilg,nbs))
  allocate(self%csalrot (ilg,im,nbs))
  allocate(self%cvarrow (ilg,ilev))
  allocate(self%cvmcrow (ilg,ilev))
  allocate(self%cvsgrow (ilg,ilev))
  allocate(self%h2o2rol (ilg,levox))
  allocate(self%h2o2row (ilg,levox))
  allocate(self%hno3rol (ilg,levox))
  allocate(self%hno3row (ilg,levox))
  allocate(self%hrlrow  (ilg,ilev))
  allocate(self%hrsrow  (ilg,ilev))
  allocate(self%hrlcrow (ilg,ilev))
  allocate(self%hrscrow (ilg,ilev))
  allocate(self%nh3rol  (ilg,levox))
  allocate(self%nh3row  (ilg,levox))
  allocate(self%nh4rol  (ilg,levox))
  allocate(self%nh4row  (ilg,levox))
  allocate(self%no3rol  (ilg,levox))
  allocate(self%no3row  (ilg,levox))
  allocate(self%o3rol   (ilg,levox))
  allocate(self%o3row   (ilg,levox))
  allocate(self%o3crol  (ilg,levozc))
  allocate(self%o3crow  (ilg,levozc))
  allocate(self%ohrol   (ilg,levox))
  allocate(self%ohrow   (ilg,levox))
  allocate(self%ometrow (ilg,ilev))
  allocate(self%ozrol   (ilg,levoz))
  allocate(self%ozrow   (ilg,levoz))
  allocate(self%qwf0rol (ilg,ilev))
  allocate(self%qwfmrol (ilg,ilev))
  allocate(self%rhrow   (ilg,ilev))
  allocate(self%salbrol (ilg,nbs))
  allocate(self%salbrot (ilg,im,nbs))
  allocate(self%scdnrow (ilg,ilev))
  allocate(self%sclfrow (ilg,ilev))
  allocate(self%slwcrow (ilg,ilev))
  allocate(self%tacnrow (ilg,ilev))
  allocate(self%tbndrol (ilg,ilev))
  allocate(self%tbndrow (ilg,ilev))
  allocate(self%ea55rol (ilg,ilev))
  allocate(self%ea55row (ilg,ilev))
  allocate(self%wrkarol (ilg,nbs))
  allocate(self%wrkbrol (ilg,nbs))
  allocate(self%zdetrow (ilg,ilev))
  allocate(self%sfrcrol (ilg,ilev,ntrac))
  allocate(self%altirow (ilg,ilev))
  !
  !     * ftoxrow,ftoyrow - x,y components of oro gw momentum flux.
  !     * tdoxrow,tdoyrow - x,y components of oro gw tendencies.
  !
  allocate(self%ftoxrow (ilg,ilev),self%ftoyrow (ilg,ilev))
  allocate(self%tdoxrow (ilg,ilev),self%tdoyrow (ilg,ilev))
!
  ! FTNEROW,FTNWROW - EAST & WEST COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! FTNYROW         - Y COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! TDNXROW,TDNYROW - X,Y COMPONENTS OF NON-ORO GW TENDENCIES
  ! RHOGROW         - DENSITY AS SEEN IN NON-ORO SCHEME

  allocate(self%ftnerow(ilg,ilev))
  allocate(self%ftnwrow(ilg,ilev))
  allocate(self%ftnyrow(ilg,ilev))
  allocate(self%tdnxrow(ilg,ilev))
  allocate(self%tdnyrow(ilg,ilev))
  allocate(self%rhogrow(ilg,ilev))
  !
  !     * array for in angle from due east to local zonal direction
  !     * here in the spectral model this is always zero, and so no pack arrays are needed
  !     * this row array will be zeroed out in the core routine before physics is called.
  !
  allocate(self%phierow(ilg))
  !
  allocate(self%alphrow (ilg))
  allocate(self%begirol (ilg))
  allocate(self%begkrol (ilg))
  allocate(self%beglrol (ilg))
  allocate(self%begorol (ilg))
  allocate(self%begrol  (ilg))
  allocate(self%bwgirol (ilg))
  allocate(self%bwgkrol (ilg))
  allocate(self%bwglrol (ilg))
  allocate(self%bwgorol (ilg))
  allocate(self%bwgrol  (ilg))
  allocate(self%cbmfrol (ilg))
  allocate(self%chfxrow (ilg))
  allocate(self%cictrow (ilg))
  allocate(self%clbrol  (ilg))
  allocate(self%clbrot (ilg,im))
  allocate(self%cldtrow (ilg))
  allocate(self%cldorol (ilg))
  allocate(self%cldorow (ilg))
  allocate(self%cldarol (ilg))
  allocate(self%cldarow (ilg))
  allocate(self%clwtrow (ilg))
  allocate(self%cqfxrow (ilg))
  allocate(self%csbrol  (ilg))
  allocate(self%csbrot (ilg,im))
  allocate(self%csdrol  (ilg))
  allocate(self%csdrot (ilg,im))
  allocate(self%csfrol  (ilg))
  allocate(self%csfrot (ilg,im))
  allocate(self%cszrol  (ilg))
  allocate(self%deltrow (ilg))
  allocate(self%dmsorol (ilg))
  allocate(self%dmsorow (ilg))
  allocate(self%edmsrol (ilg))
  allocate(self%edmsrow (ilg))
  allocate(self%emisrow (ilg))
  allocate(self%emisrot (ilg,im))
  allocate(self%envrow  (ilg))
  allocate(self%fdlcrow (ilg))
  allocate(self%fdlcrot (ilg,im))
  allocate(self%fdlrot (ilg,im))
  allocate(self%fdlrow  (ilg))
  allocate(self%flamrol (ilg))
  allocate(self%flamrow (ilg))
  allocate(self%flanrow (ilg))
  allocate(self%flanrol (ilg))
  allocate(self%flgcrow (ilg))
  allocate(self%flgrow  (ilg))
  allocate(self%flgrot (ilg,im))
  allocate(self%flkrrow (ilg))
  allocate(self%flkurow (ilg))
  allocate(self%flndrow (ilg))
  allocate(self%fsamrol (ilg))
  allocate(self%fsamrow (ilg))
  allocate(self%fsanrow (ilg))
  allocate(self%fsanrol (ilg))
  allocate(self%fsdcrow (ilg))
  allocate(self%fsdrol  (ilg))
  allocate(self%fsdrot (ilg,im))
  allocate(self%fsdrow  (ilg))
  allocate(self%fsfrol  (ilg))
  allocate(self%fsfrot (ilg,im))
  allocate(self%fsgcrow (ilg))
  allocate(self%fsgirol(ilg))
  allocate(self%fsgorol(ilg))
  allocate(self%fsgrot (ilg,im))
  allocate(self%fsgrow  (ilg))
  allocate(self%fsirol  (ilg))
  allocate(self%fsirot (ilg,im))
  allocate(self%fslorol (ilg))
  allocate(self%fslorow (ilg))
  allocate(self%fsorow  (ilg))
  allocate(self%fsrrow  (ilg))
  allocate(self%fsrcrow (ilg))
  allocate(self%fsscrow (ilg))
  allocate(self%fssrow  (ilg))
  allocate(self%fsvrol  (ilg))
  allocate(self%fsvrow  (ilg))
  allocate(self%fsvrot (ilg,im))
  allocate(self%fsdbrol (ilg,nbs))
  allocate(self%fsdbrot (ilg,im,nbs))
  allocate(self%fsfbrol (ilg,nbs))
  allocate(self%fsfbrot (ilg,im,nbs))
  allocate(self%csdbrol (ilg,nbs))
  allocate(self%csdbrot (ilg,im,nbs))
  allocate(self%csfbrol (ilg,nbs))
  allocate(self%csfbrot (ilg,im,nbs))
  allocate(self%fssbrol (ilg,nbs))
  allocate(self%fssbrot (ilg,im,nbs))
  allocate(self%fsscbrol(ilg,nbs))
  allocate(self%fsscbrot(ilg,im,nbs))
  allocate(self%gamrow  (ilg))
  allocate(self%gicnrow (ilg))
  allocate(self%gtarow  (ilg))
  allocate(self%gtrow   (ilg))
  allocate(self%gtrot   (ilg,im))
  allocate(self%gtrox   (ilg,im))
  allocate(self%hflrow  (ilg))
  allocate(self%hfsrow  (ilg))
  allocate(self%hsearol (ilg))
  allocate(self%ofsgrol (ilg))
  allocate(self%olrrow  (ilg))
  allocate(self%olrcrow (ilg))
  allocate(self%parrol  (ilg))
  allocate(self%parrot (ilg,im))
  allocate(self%pblhrow (ilg))
  allocate(self%pbltrow (ilg))
  allocate(self%pchfrow (ilg))
  allocate(self%pcpcrow (ilg))
  allocate(self%pcprow  (ilg))
  allocate(self%pcpsrow (ilg))
  allocate(self%phisrow(ilg))
  allocate(self%plhfrow (ilg))
  allocate(self%pmslrol (ilg))
  allocate(self%psarow  (ilg))
  allocate(self%pshfrow (ilg))
  allocate(self%psirow  (ilg))
  allocate(self%pwatrom (ilg))
  allocate(self%pwatrow (ilg))
  allocate(self%qfsrow  (ilg))
  allocate(self%qfslrol (ilg))
  allocate(self%qfsorol (ilg))
  allocate(self%qfxrow  (ilg))
  allocate(self%qtpfrom (ilg))
  allocate(self%qtphrom (ilg))
  allocate(self%qtptrom (ilg))
  allocate(self%rainsrol(ilg))
  allocate(self%sicnrow (ilg))
  allocate(self%sicrow  (ilg))
  allocate(self%sigxrow (ilg))
  allocate(self%slimrol (ilg))
  allocate(self%slimrlw(ilg),self%slimrsh(ilg),self%slimrlh(ilg))
  allocate(self%snorow  (ilg))
  allocate(self%snorot  (ilg,im))
  allocate(self%snowsrol(ilg))
  allocate(self%sqrow   (ilg))
  allocate(self%srhrow  (ilg))
  allocate(self%srhnrow (ilg))
  allocate(self%srhxrow (ilg))
  allocate(self%stmnrow (ilg))
  allocate(self%stmxrow (ilg))
  allocate(self%strow   (ilg))
  allocate(self%surow   (ilg))
  allocate(self%svrow   (ilg))
  allocate(self%swarow  (ilg))
  allocate(self%swarol  (ilg))
  allocate(self%swxrow  (ilg))
  allocate(self%swxurow (ilg))
  allocate(self%swxvrow (ilg))
  allocate(self%tcvrow  (ilg))
  allocate(self%tfxrow  (ilg))
  allocate(self%ufsrow  (ilg))
  allocate(self%ufsrol  (ilg))
  allocate(self%ufsirol(ilg))
  allocate(self%ufsorol(ilg))
  allocate(self%vfsrow  (ilg))
  allocate(self%vfsrol  (ilg))
  allocate(self%vfsirol(ilg))
  allocate(self%vfsorol(ilg))
  allocate(self%rkmrow (ilg,ilev)) ! momentum eddy diffusivities
  allocate(self%rkhrow (ilg,ilev)) ! temperature eddy diffusivities
  allocate(self%rkqrow (ilg,ilev)) ! water vapour eddy diffusivities

  allocate(self%tkemrow(ilg,ilev))
  allocate(self%xlmrow (ilg,ilev))
  allocate(self%svarrow(ilg,ilev))
  allocate(self%xlmrot (ilg,im,ilev))

  !     instantaneous variables for sampling

  allocate(self%swrol(ilg))      ! wind speed
  allocate(self%srhrol(ilg))     ! near-surface relative humidity
  allocate(self%pcprol(ilg))     ! total precip
  allocate(self%pcpnrol(ilg))    ! snow precip
  allocate(self%pcpcrol(ilg))    ! convective precip
  allocate(self%qfsirol(ilg))    ! evaporation including sublimation and transpiration
  allocate(self%qfnrol(ilg))     ! surface snow and ice sublimation flux
  allocate(self%qfvfrol(ilg))    !
  allocate(self%ufsinstrol(ilg)) ! surface downward eastward wind stress
  allocate(self%vfsinstrol(ilg)) ! surface downward northward wind stress
  allocate(self%hflirol(ilg))    ! surface upward latent heat flux
  allocate(self%hfsirol(ilg))    ! surface upward sensible heat flux
  allocate(self%fdlrol(ilg))     ! surface downwelling longwave radiation
  allocate(self%flgrol(ilg))     ! net longwave radiation (subtract from fdl to get upward flux))
  allocate(self%fssrol(ilg))     ! surface downwelling shortwave radiation
  allocate(self%fsgrol(ilg))     ! net shortwave radiation (subtract from fss to get upward flux))
  allocate(self%fsscrol(ilg))    ! surface downwelling clear-sky shortwave radiation
  allocate(self%fsgcrol(ilg))    ! surface upwelling clear-sky shortwave radiation (subtract from fssc to get upward flux)
  allocate(self%fdlcrol (ilg))   ! surface downwelling clear-sky longwave radiation
  allocate(self%fsorol  (ilg))   ! toa incident shortwave radiation
  allocate(self%fsrrol  (ilg))   ! top-of-atmosphere outgoing shortwave radiation
  allocate(self%olrrol  (ilg))   ! toa outgoing longwave radiation
  allocate(self%olrcrol (ilg))   ! toa outgoing clear-sky longwave radiation
  allocate(self%fsrcrol (ilg))   ! toa outgoing clear-sky shortwave radiation
  allocate(self%pwatirol(ilg))   ! water vapor path
  allocate(self%cldtrol (ilg))   ! total cloud cover percentage
  allocate(self%clwtrol (ilg))   ! condensed water path (liquid))
  allocate(self%cictrol(ilg))    ! condensed water path (ice))
  allocate(self%baltrol(ilg))    ! net downward radiative flux at top of model
  allocate(self%pmslirol(ilg))   ! sea level pressure
  allocate(self%cdcbrol(ilg))    ! fraction of time convection occurs in cell
  allocate(self%cscbrol(ilg))    ! fraction of time shallow convection occurs
  allocate(self%gtrol(ilg))      ! surface temperature

  allocate(self%tcdrol(ilg))     ! pressure at top of convection
  allocate(self%bcdrol(ilg))     ! pressure at bottom of convection
  allocate(self%psrol(ilg))      ! surface pressure

  allocate(self%strol  (ilg))    ! near surface temperature
  allocate(self%surol  (ilg))    ! near surface east wind
  allocate(self%svrol  (ilg))    ! near surface north wind

  ! instantaneous 3d fields
  allocate(self%dmcrol(ilg,ilev)) ! net convective mass flux
  allocate(self%tarol(ilg,ilev))  ! temperature (from physics))
  allocate(self%uarol(ilg,ilev))  ! eastward wind (from physics))
  allocate(self%varol(ilg,ilev))  ! northward wind (from physics))
  allocate(self%qarol(ilg,ilev))  ! specific humidity (from physics))
  allocate(self%rhrol(ilg,ilev))  ! relative humidity (from physics))
  allocate(self%zgrol(ilg,ilev))  ! geopotential height (from physics))
  allocate(self%rkhrol(ilg,ilev))  ! eddy coefficient for temperature
  allocate(self%rkmrol(ilg,ilev))  ! eddy coefficient for momentum
  allocate(self%rkqrol(ilg,ilev))  ! water vapour eddy diffusivities
  allocate(self%ttlcrol(ilg,ilev)) ! clear-sky lw heating rate
  allocate(self%ttscrol(ilg,ilev)) ! clear-sky sw heating rate

  allocate(self%ttprol(ilg,ilev))  ! temperature tendency from model physics
  allocate(self%ttpprol(ilg,ilev))  !
  allocate(self%ttpvrol(ilg,ilev))  !
  allocate(self%ttplrol(ilg,ilev))  ! temperature tendency from lw heating
  allocate(self%ttpsrol(ilg,ilev))  ! temperature tendency from sw heating
  allocate(self%ttpcrol(ilg,ilev))  ! temperature tendency from convection
  allocate(self%ttpmrol(ilg,ilev))  ! temperature tendency from convection

  allocate(self%qtpcrol(ilg,ilev))  ! specific humidity tendency from convection
  allocate(self%qtpmrol(ilg,ilev))  ! specific humidity tendency from convection
  allocate(self%qtpprol(ilg,ilev))  !
  allocate(self%qtpvrol(ilg,ilev))  !
  allocate(self%qtprol(ilg,ilev))  ! specific humidity tendency from model physics

  !
  !     * 3-hour save fields.
  !
  allocate(self%cldt3hrow(ilg))
  allocate(self%hfl3hrow (ilg))
  allocate(self%hfs3hrow (ilg))
  allocate(self%rof3hrol (ilg))
  allocate(self%wgl3hrow (ilg))
  allocate(self%wgf3hrow (ilg))
  allocate(self%pcp3hrow (ilg))
  allocate(self%pcpc3hrow(ilg))
  allocate(self%pcpl3hrow  (ilg))
  allocate(self%pcps3hrow(ilg))
  allocate(self%pcpn3hrow(ilg))
  allocate(self%fdl3hrow (ilg))
  allocate(self%fdlc3hrow(ilg))
  allocate(self%flg3hrow (ilg))
  allocate(self%fss3hrow (ilg))
  allocate(self%fssc3hrow(ilg))
  allocate(self%fsd3hrow (ilg))
  allocate(self%fsg3hrow (ilg))
  allocate(self%fsgc3hrow(ilg))
  allocate(self%sq3hrow  (ilg))
  allocate(self%st3hrow  (ilg))
  allocate(self%su3hrow  (ilg))
  allocate(self%sv3hrow  (ilg))

  allocate(self%olr3hrow  (ilg)) ! all-sky outgoing thermal toa
  allocate(self%fsr3hrow  (ilg)) ! all-sky outgoing solar toa
  allocate(self%olrc3hrow (ilg)) ! clear-sky outgoing thermal toa
  allocate(self%fsrc3hrow (ilg)) ! clear-sky outgoing solar toa
  allocate(self%fso3hrow  (ilg)) ! incident solar at toa
  allocate(self%pwat3hrow (ilg)) ! precipitable water
  allocate(self%clwt3hrow (ilg)) ! vertically integrated non-precipitating liquid water
  allocate(self%cict3hrow (ilg)) ! vertically integrated non-precipitating ice water
  allocate(self%pmsl3hrow (ilg)) ! sea-level pressure

  !
  !     * others.
  !
  allocate(self%iseedrow(ilg,4))
  !
  !     * lakes.
  !
  allocate(self%blakrow(ilg))
  allocate(self%hlakrow(ilg))
  allocate(self%ldmxrow(ilg))
  allocate(self%llakrow(ilg))
  allocate(self%lrimrow(ilg))
  allocate(self%lrinrow(ilg))
  allocate(self%luimrow(ilg))
  allocate(self%luinrow(ilg))
  allocate(self%lzicrow(ilg))
  if (options%cslm) then
    allocate(self%delurow(ilg))
    allocate(self%dtmprow(ilg))
    allocate(self%expwrow(ilg))
    allocate(self%gredrow(ilg))
    allocate(self%nlklrow(ilg))
    allocate(self%rhomrow(ilg))
    allocate(self%t0lkrow(ilg))
    allocate(self%tkelrow(ilg))
    allocate(self%tlakrow(ilg,nlklm))
  !
    allocate(self%flglrow(ilg))
    allocate(self%fnlrow (ilg))
    allocate(self%fsglrow(ilg))
    allocate(self%hfclrow(ilg))
    allocate(self%hfllrow(ilg))
    allocate(self%hfslrow(ilg))
    allocate(self%hmflrow(ilg))
    allocate(self%pilrow (ilg))
    allocate(self%qflrow (ilg))
  endif
  if (options%flake) then
    allocate(self%lshprow (ilg))
    allocate(self%ltavrow (ilg))
    allocate(self%lticrow (ilg))
    allocate(self%ltmxrow (ilg))
    allocate(self%ltsnrow (ilg))
    allocate(self%ltwbrow (ilg))
    allocate(self%lzsnrow (ilg))
  endif
  !
  !     * emissions.
  !
  allocate(self%eostrow (ilg))
  allocate(self%eostrol (ilg))
  !
  allocate(self%escvrow (ilg))
  allocate(self%ehcvrow (ilg))
  allocate(self%esevrow (ilg))
  allocate(self%ehevrow (ilg))
  !
  if ( options%transient_aerosol_emissions ) then
    allocate(self%fbbcrow (ilg,levwf))
    allocate(self%fbbcrol (ilg,levwf))
    allocate(self%fairrow (ilg,levair))
    allocate(self%fairrol (ilg,levair))
    if ( options%emists ) then
      allocate(self% sairrow(ilg))
      allocate(self% ssfcrow(ilg))
      allocate(self% sbiorow(ilg))
      allocate(self% sshirow(ilg))
      allocate(self% sstkrow(ilg))
      allocate(self% sfirrow(ilg))
      allocate(self% sairrol(ilg))
      allocate(self% ssfcrol(ilg))
      allocate(self% sbiorol(ilg))
      allocate(self% sshirol(ilg))
      allocate(self% sstkrol(ilg))
      allocate(self% sfirrol(ilg))
      allocate(self% oairrow(ilg))
      allocate(self% osfcrow(ilg))
      allocate(self% obiorow(ilg))
      allocate(self% oshirow(ilg))
      allocate(self% ostkrow(ilg))
      allocate(self% ofirrow(ilg))
      allocate(self% oairrol(ilg))
      allocate(self% osfcrol(ilg))
      allocate(self% obiorol(ilg))
      allocate(self% oshirol(ilg))
      allocate(self% ostkrol(ilg))
      allocate(self% ofirrol(ilg))
      allocate(self% bairrow(ilg))
      allocate(self% bsfcrow(ilg))
      allocate(self% bbiorow(ilg))
      allocate(self% bshirow(ilg))
      allocate(self% bstkrow(ilg))
      allocate(self% bfirrow(ilg))
      allocate(self% bairrol(ilg))
      allocate(self% bsfcrol(ilg))
      allocate(self% bbiorol(ilg))
      allocate(self% bshirol(ilg))
      allocate(self% bstkrol(ilg))
      allocate(self% bfirrol(ilg))
    endif
  endif
  if (options%pla .and. options%pfrc) then
    allocate(self%amldfrow(ilg,ilev))
    allocate(self%amldfrol(ilg,ilev))
    allocate(self%reamfrow(ilg,ilev))
    allocate(self%reamfrol(ilg,ilev))
    allocate(self%veamfrow(ilg,ilev))
    allocate(self%veamfrol(ilg,ilev))
    allocate(self%fr1frow(ilg,ilev))
    allocate(self%fr1frol(ilg,ilev))
    allocate(self%fr2frow(ilg,ilev))
    allocate(self%fr2frol(ilg,ilev))
    allocate(self%ssldfrow(ilg,ilev))
    allocate(self%ssldfrol(ilg,ilev))
    allocate(self%ressfrow(ilg,ilev))
    allocate(self%ressfrol(ilg,ilev))
    allocate(self%vessfrow(ilg,ilev))
    allocate(self%vessfrol(ilg,ilev))
    allocate(self%dsldfrow(ilg,ilev))
    allocate(self%dsldfrol(ilg,ilev))
    allocate(self%redsfrow(ilg,ilev))
    allocate(self%redsfrol(ilg,ilev))
    allocate(self%vedsfrow(ilg,ilev))
    allocate(self%vedsfrol(ilg,ilev))
    allocate(self%bcldfrow(ilg,ilev))
    allocate(self%bcldfrol(ilg,ilev))
    allocate(self%rebcfrow(ilg,ilev))
    allocate(self%rebcfrol(ilg,ilev))
    allocate(self%vebcfrow(ilg,ilev))
    allocate(self%vebcfrol(ilg,ilev))
    allocate(self%ocldfrow(ilg,ilev))
    allocate(self%ocldfrol(ilg,ilev))
    allocate(self%reocfrow(ilg,ilev))
    allocate(self%reocfrol(ilg,ilev))
    allocate(self%veocfrow(ilg,ilev))
    allocate(self%veocfrol(ilg,ilev))
    allocate(self%zcdnfrow(ilg,ilev))
    allocate(self%zcdnfrol(ilg,ilev))
    allocate(self%bcicfrow(ilg,ilev))
    allocate(self%bcicfrol(ilg,ilev))
    allocate(self%bcdpfrow(ilg))
    allocate(self%bcdpfrol(ilg))
  endif
  !
  !     * general tracer arrays.
  !
  allocate(self%xfsrow  (ilg,ntrac))
  allocate(self%xsfxrol (ilg,ntrac))
  allocate(self%xsfxrow (ilg,ntrac))
  allocate(self%xsrfrol (ilg,ntrac))
  allocate(self%xsrfrow (ilg,ntrac))
  allocate(self%xtpfrom (ilg,ntrac))
  allocate(self%xtphrom (ilg,ntrac))
  allocate(self%xtptrom (ilg,ntrac))
  allocate(self%xtviros (ilg,ntrac))
  allocate(self%xtvirow (ilg,ntrac))
  allocate(self%xtvirom (ilg,ntrac))
  allocate(self%xwf0rol (ilg,ilev,ntrac))
  allocate(self%xwfmrol (ilg,ilev,ntrac))
  !
  !     * land surface scheme arrays.
  !
  allocate(self%alicrot(ilg,ntld,ican+1))
  allocate(self%alvcrot(ilg,ntld,ican+1))
  allocate(self%clayrot(ilg,ntld,ignd))
  allocate(self%cmasrot(ilg,ntld,ican))
  allocate(self%dzgrow (ilg,ignd))
  allocate(self%fcanrot(ilg,ntld,ican+1))
  allocate(self%gflxrow(ilg,ignd))
  allocate(self%hfcgrow(ilg,ignd))
  allocate(self%hmfgrow(ilg,ignd))
  allocate(self%lamnrot(ilg,ntld,ican))
  allocate(self%lamxrot(ilg,ntld,ican))
  allocate(self%lnz0rot(ilg,ntld,ican+1))
  allocate(self%orgmrot(ilg,ntld,ignd))
  allocate(self%porgrow(ilg,ignd))
  allocate(self%fcaprow(ilg,ignd))
  allocate(self%dlzwrot(ilg,ntld,ignd))
  allocate(self%porgrot(ilg,ntld,ignd))
  allocate(self%thfcrot(ilg,ntld,ignd))
  allocate(self%thlwrot(ilg,ntld,ignd))
  allocate(self%thrrot (ilg,ntld,ignd))
  allocate(self%thmrot (ilg,ntld,ignd))
  allocate(self%birot  (ilg,ntld,ignd))
  allocate(self%psisrot(ilg,ntld,ignd))
  allocate(self%grksrot(ilg,ntld,ignd))
  allocate(self%thrarot(ilg,ntld,ignd))
  allocate(self%hcpsrot(ilg,ntld,ignd))
  allocate(self%tcsrot (ilg,ntld,ignd))
  allocate(self%psiwrot(ilg,ntld,ignd))
  allocate(self%zbtwrot(ilg,ntld,ignd))
  allocate(self%isndrot(ilg,ntld,ignd))
  allocate(self%qfvgrow(ilg,ignd))
  allocate(self%rootrot(ilg,ntld,ican))
  allocate(self%sandrot(ilg,ntld,ignd))
  allocate(self%tgrow  (ilg,ignd))
  allocate(self%tgrot  (ilg,ntld,ignd))
  allocate(self%thicrot(ilg,ntld,ignd))
  allocate(self%thlqrot(ilg,ntld,ignd))
  allocate(self%wgfrow (ilg,ignd))
  allocate(self%wglrow (ilg,ignd))
  !
  allocate(self%anrow  (ilg))
  allocate(self%anrot  (ilg,im))
  allocate(self%dpthrot(ilg,ntld))
  allocate(self%algdvrot(ilg,ntld))
  allocate(self%algdnrot(ilg,ntld))
  allocate(self%algwvrot(ilg,ntld))
  allocate(self%algwnrot(ilg,ntld))
  allocate(self%igdrrot(ilg,ntld))
  allocate(self%dpthrow(ilg))
  allocate(self%drnrot (ilg,ntld))
  allocate(self%drrow  (ilg))
  allocate(self%flggrow(ilg))
  allocate(self%flgnrow(ilg))
  allocate(self%flgvrow(ilg))
  allocate(self%fnlarow(ilg))
  allocate(self%fnrow  (ilg))
  allocate(self%fnrot  (ilg,im))
  allocate(self%fsggrow(ilg))
  allocate(self%fsgnrow(ilg))
  allocate(self%fsgvrow(ilg))
  allocate(self%fvgrow (ilg))
  allocate(self%fvnrow (ilg))
  allocate(self%garow  (ilg))
  allocate(self%gsnorow(ilg))
  allocate(self%hblrow (ilg))
  allocate(self%hfcnrow(ilg))
  allocate(self%hfcvrow(ilg))
  allocate(self%hflgrow(ilg))
  allocate(self%hflnrow(ilg))
  allocate(self%hflvrow(ilg))
  allocate(self%hfsgrow(ilg))
  allocate(self%hfsnrow(ilg))
  allocate(self%hfsvrow(ilg))
  allocate(self%hmfnrow(ilg))
  allocate(self%hmfvrow(ilg))
  allocate(self%ilmorow(ilg))
  allocate(self%mvrot  (ilg,ntld))
  allocate(self%mvrow  (ilg))
  allocate(self%pcpnrow(ilg))
  allocate(self%petrow (ilg))
  allocate(self%pigrow (ilg))
  allocate(self%pinrow (ilg))
  allocate(self%pivfrow(ilg))
  allocate(self%pivlrow(ilg))
  allocate(self%qfgrow (ilg))
  allocate(self%qfnrow (ilg))
  allocate(self%qfvfrow(ilg))
  allocate(self%qfvlrow(ilg))
  allocate(self%rhonrow(ilg))
  allocate(self%rhonrot(ilg,im))
  allocate(self%rofbrow(ilg))
  allocate(self%refrot (ilg,im))
  allocate(self%refrow(ilg))
  allocate(self%bcsnrot(ilg,im))
  allocate(self%bcsnrow(ilg))
  allocate(self%rofnrow(ilg))
  allocate(self%roforol(ilg))
  allocate(self%roforow(ilg))
  allocate(self%rofrol (ilg))
  allocate(self%rofrow (ilg))
  allocate(self%rofsrow(ilg))
  allocate(self%rofvrow(ilg))
  allocate(self%rovgrow(ilg))
  allocate(self%skygrow(ilg))
  allocate(self%skynrow(ilg))
  allocate(self%smltrow(ilg))
  allocate(self%socirot (ilg,ntld))
  allocate(self%tbasrow(ilg))
  allocate(self%tbasrot(ilg,ntld))
  allocate(self%tnrow  (ilg))
  allocate(self%tnrot  (ilg,im))
  allocate(self%ttrow  (ilg))
  allocate(self%ttrot  (ilg,ntld))
  allocate(self%tvrow  (ilg))
  allocate(self%tvrot  (ilg,ntld))
  allocate(self%uerow  (ilg))
  allocate(self%wtabrow(ilg))
  allocate(self%wtrgrow(ilg))
  allocate(self%wtrnrow(ilg))
  allocate(self%wtrvrow(ilg))
  allocate(self%wvfrow (ilg))
  allocate(self%wvfrot (ilg,ntld))
  allocate(self%wvlrow (ilg))
  allocate(self%wvlrot (ilg,ntld))
  allocate(self%znrow  (ilg))
  allocate(self%depbrow(ilg))
  allocate(self%tpndrot(ilg,ntld))
  allocate(self%zpndrow(ilg))
  allocate(self%zpndrot(ilg,ntld))
  allocate(self%tavrot (ilg,ntld))
  allocate(self%qavrot (ilg,ntld))
  allocate(self%wsnorow(ilg))
  allocate(self%wsnorot(ilg,im))

  allocate(self%farerot(ilg,im))
  allocate(self%tsfsrot(ilg,ntld,4))
  if (options%agcm_ctem) then
  !
  !     * ctem related variables
  !
    allocate(self%cfcanrot  (ilg,ntld,ican+1))
    allocate(self%calvcrot  (ilg,ntld,ican+1))
    allocate(self%calicrot  (ilg,ntld,ican+1))

    allocate(self%zolncrot  (ilg,ntld,ican))
    allocate(self%cmascrot  (ilg,ntld,ican))
    allocate(self%rmatcrot  (ilg,ntld,ican,  ignd))
    allocate(self%rtctmrot  (ilg,ntld,ictem, ignd))

    allocate(self%ailcrot   (ilg,ntld,ican))
    allocate(self%paicrot   (ilg,ntld,ican))
    allocate(self%slaicrot  (ilg,ntld,ican))

    allocate(self%fcancrot  (ilg,ntld,ictem))
    allocate(self%todfcrot  (ilg,ntld,ictem))
    allocate(self%ailcgrot  (ilg,ntld,ictem))
    allocate(self%slairot   (ilg,ntld,ictem))
    allocate(self%co2cg1rot (ilg,ntld,ictem))
    allocate(self%co2cg2rot (ilg,ntld,ictem))
    allocate(self%co2cs1rot (ilg,ntld,ictem))
    allocate(self%co2cs2rot (ilg,ntld,ictem))
    allocate(self%ancgrtl   (ilg,ntld,ictem))
    allocate(self%ancsrtl   (ilg,ntld,ictem))
    allocate(self%rmlcgrtl  (ilg,ntld,ictem))
    allocate(self%rmlcsrtl  (ilg,ntld,ictem))

    allocate(self%fsnowrtl  (ilg,ntld))
    allocate(self%tcanortl  (ilg,ntld))
    allocate(self%tcansrtl  (ilg,ntld))
    allocate(self%tartl     (ilg,ntld))
    allocate(self%cfluxcsrot(ilg,ntld))
    allocate(self%cfluxcgrot(ilg,ntld))

    allocate(self%tbarrtl   (ilg,ntld,ignd))
    allocate(self%tbarcrtl  (ilg,ntld,ignd))
    allocate(self%tbarcsrtl (ilg,ntld,ignd))
    allocate(self%tbargrtl  (ilg,ntld,ignd))
    allocate(self%tbargsrtl (ilg,ntld,ignd))
    allocate(self%thliqcrtl (ilg,ntld,ignd))
    allocate(self%thliqgrtl (ilg,ntld,ignd))
    allocate(self%thicecrtl (ilg,ntld,ignd))
  !
  ! * invariant.
  !
    allocate(self%wetfrow  (ilg))
    allocate(self%wetsrow  (ilg))
    allocate(self%lghtrow  (ilg))
  !
  ! * time varying.
  !
    allocate(self%soilcrot (ilg,ntld,ictem+1))
    allocate(self%litrcrot (ilg,ntld,ictem+1))
    allocate(self%rootcrot (ilg,ntld,ictem))
    allocate(self%stemcrot (ilg,ntld,ictem))
    allocate(self%gleafcrot(ilg,ntld,ictem))
    allocate(self%bleafcrot(ilg,ntld,ictem))
    allocate(self%fallhrot (ilg,ntld,ictem))
    allocate(self%posphrot (ilg,ntld,ictem))
    allocate(self%leafsrot (ilg,ntld,ictem))
    allocate(self%growtrot (ilg,ntld,ictem))
    allocate(self%lastrrot (ilg,ntld,ictem))
    allocate(self%lastsrot (ilg,ntld,ictem))
    allocate(self%thisylrot(ilg,ntld,ictem))
    allocate(self%stemhrot (ilg,ntld,ictem))
    allocate(self%roothrot (ilg,ntld,ictem))
    allocate(self%tempcrot (ilg,ntld,2))
    allocate(self%ailcbrot (ilg,ntld,ictem))
    allocate(self%bmasvrot (ilg,ntld,ictem))
    allocate(self%veghrot  (ilg,ntld,ictem))
    allocate(self%rootdrot (ilg,ntld,ictem))
  !
    allocate(self%prefrot  (ilg,ntld,ictem))
    allocate(self%newfrot  (ilg,ntld,ictem))
  !
    allocate(self%cvegrot  (ilg,ntld))
    allocate(self%cdebrot  (ilg,ntld))
    allocate(self%chumrot  (ilg,ntld))
    allocate(self%fcolrot  (ilg,ntld))
  !
  ! * ctem diagnostic output fields.
  !
    allocate(self%cvegrow(ilg))
    allocate(self%cdebrow(ilg))
    allocate(self%chumrow(ilg))
    allocate(self%clairow(ilg))
    allocate(self%cfnprow(ilg))
    allocate(self%cfnerow(ilg))
    allocate(self%cfrvrow(ilg))
    allocate(self%cfgprow(ilg))
    allocate(self%cfnbrow(ilg))
    allocate(self%cffvrow(ilg))
    allocate(self%cffdrow(ilg))
    allocate(self%cflvrow(ilg))
    allocate(self%cfldrow(ilg))
    allocate(self%cflhrow(ilg))
    allocate(self%cbrnrow(ilg))
    allocate(self%cfrhrow(ilg))
    allocate(self%cfhtrow(ilg))
    allocate(self%cflfrow(ilg))
    allocate(self%cfrdrow(ilg))
    allocate(self%cfrgrow(ilg))
    allocate(self%cfrmrow(ilg))
    allocate(self%cvglrow(ilg))
    allocate(self%cvgsrow(ilg))
    allocate(self%cvgrrow(ilg))
    allocate(self%cfnlrow(ilg))
    allocate(self%cfnsrow(ilg))
    allocate(self%cfnrrow(ilg))
    allocate(self%ch4hrow(ilg))
    allocate(self%ch4nrow(ilg))
    allocate(self%wfrarow(ilg))
    allocate(self%cw1drow(ilg))
    allocate(self%cw2drow(ilg))
    allocate(self%fcolrow(ilg))
    allocate(self%curfrow(ilg,ictem))

  !     additional ctem related cmip6 output

    allocate(self%brfrrow(ilg))  ! baresoilfrac
    allocate(self%c3crrow(ilg))  ! cropfracc3
    allocate(self%c4crrow(ilg))  ! cropfracc4
    allocate(self%crpfrow(ilg))  ! cropfrac
    allocate(self%c3grrow(ilg))  ! grassfracc3
    allocate(self%c4grrow(ilg))  ! grassfracc4
    allocate(self%grsfrow(ilg))  ! grassfrac
    allocate(self%bdtfrow(ilg))  ! treefracbdldcd
    allocate(self%betfrow(ilg))  ! treefracbdlevg
    allocate(self%ndtfrow(ilg))  ! treefracndldcd
    allocate(self%netfrow(ilg))  ! treefracndlevg
    allocate(self%treerow(ilg))  ! treefrac
    allocate(self%vegfrow(ilg))  ! vegfrac
    allocate(self%c3pfrow(ilg))  ! c3pftfrac
    allocate(self%c4pfrow(ilg))  ! c4pftfrac
    allocate(self%clndrow(ilg))  ! cland

  !
  ! instantaneous output (used for subdaily output)
  !
        allocate(self%cfgprol (ilg))! gpp
        allocate(self%cfrvrol (ilg))! ra
        allocate(self%cfrhrol (ilg))! rh
        allocate(self%cfrdrol (ilg))! rh

  endif
  !
  if ( options%explvol ) then
    allocate(self%vtaurow(ilg))
    allocate(self%vtaurol(ilg))
    allocate(self%sw_ext_sa_row(ilg,levsa,nbs))
    allocate(self%sw_ext_sa_rol(ilg,levsa,nbs))
    allocate(self%sw_ssa_sa_row(ilg,levsa,nbs))
    allocate(self%sw_ssa_sa_rol(ilg,levsa,nbs))
    allocate(self%sw_g_sa_row(ilg,levsa,nbs))
    allocate(self%sw_g_sa_rol(ilg,levsa,nbs))
    allocate(self%lw_ext_sa_row(ilg,levsa,nbl))
    allocate(self%lw_ext_sa_rol(ilg,levsa,nbl))
    allocate(self%lw_ssa_sa_row(ilg,levsa,nbl))
    allocate(self%lw_ssa_sa_rol(ilg,levsa,nbl))
    allocate(self%lw_g_sa_row(ilg,levsa,nbl))
    allocate(self%lw_g_sa_rol(ilg,levsa,nbl))
    allocate(self%w055_ext_sa_row(ilg,levsa))
    allocate(self%w055_ext_sa_rol(ilg,levsa))
    allocate(self%w055_vtau_sa_row(ilg))
    allocate(self%w055_vtau_sa_rol(ilg))
    allocate(self%w055_ext_gcm_sa_row(ilg,ilev))
    allocate(self%w055_ext_gcm_sa_rol(ilg,ilev))
    allocate(self%w110_ext_sa_row(ilg,levsa))
    allocate(self%w110_ext_sa_rol(ilg,levsa))
    allocate(self%w110_vtau_sa_row(ilg))
    allocate(self%w110_vtau_sa_rol(ilg))
    allocate(self%w110_ext_gcm_sa_row(ilg,ilev))
    allocate(self%w110_ext_gcm_sa_rol(ilg,ilev))
    allocate(self%pressure_sa_row(ilg,levsa))
    allocate(self%pressure_sa_rol(ilg,levsa))
    allocate(self%troprow(ilg))
    allocate(self%troprol(ilg))
  endif
  allocate(self%spotrow(ilg))
  allocate(self%st01row(ilg))
  allocate(self%st02row(ilg))
  allocate(self%st03row(ilg))
  allocate(self%st04row(ilg))
  allocate(self%st06row(ilg))
  allocate(self%st13row(ilg))
  allocate(self%st14row(ilg))
  allocate(self%st15row(ilg))
  allocate(self%st16row(ilg))
  allocate(self%st17row(ilg))
  allocate(self%suz0row(ilg))
  allocate(self%suz0rol(ilg))
  allocate(self%pdsfrow(ilg))
  allocate(self%pdsfrol(ilg))

  if (options%rad_flux_profs) then
  ! note that for vertical profiles
  ! level 1 is the top of atmosphere
  ! level 2 is the top of the model
  ! level ilev+2 is the surface
    allocate(self%fsaurow (ilg,ilev+2))! upward all-sky shortwave flux profile
    allocate(self%fsadrow (ilg,ilev+2))! downward all-sky shortwave flux profile
    allocate(self%flaurow (ilg,ilev+2))! upward all-sky longwave flux profile
    allocate(self%fladrow (ilg,ilev+2))! downward all-sky longwave flux profile
    allocate(self%fscurow (ilg,ilev+2))! upward clear-sky shortwave flux profile
    allocate(self%fscdrow (ilg,ilev+2))! downward clear-sky shortwave flux profile
    allocate(self%flcurow (ilg,ilev+2))! upward clear-sky longwave flux profile
    allocate(self%flcdrow (ilg,ilev+2))! downward clear-sky longwave flux profile
  endif
  allocate(self%fsaurol (ilg,ilev+2))! upward all-sky shortwave flux profile
  allocate(self%fsadrol (ilg,ilev+2))! downward all-sky shortwave flux profile
  allocate(self%flaurol (ilg,ilev+2))! upward all-sky longwave flux profile
  allocate(self%fladrol (ilg,ilev+2))! downward all-sky longwave flux profile
  allocate(self%fscurol (ilg,ilev+2))! upward clear-sky shortwave flux profile
  allocate(self%fscdrol (ilg,ilev+2))! downward clear-sky shortwave flux profile
  allocate(self%flcurol (ilg,ilev+2))! upward clear-sky longwave flux profile
  allocate(self%flcdrol (ilg,ilev+2))! downward clear-sky longwave flux profile

  if ( options%radforce ) then
    allocate(self%fsaurow_r (ilg,ilev+2,nrfp))! upward all-sky shortwave flux profile
    allocate(self%fsadrow_r (ilg,ilev+2,nrfp))! downward all-sky shortwave flux profile
    allocate(self%flaurow_r (ilg,ilev+2,nrfp))! upward all-sky longwave flux profile
    allocate(self%fladrow_r (ilg,ilev+2,nrfp))! downward all-sky longwave flux profile
    allocate(self%fscurow_r (ilg,ilev+2,nrfp))! upward clear-sky shortwave flux profile
    allocate(self%fscdrow_r (ilg,ilev+2,nrfp))! downward clear-sky shortwave flux profile
    allocate(self%flcurow_r (ilg,ilev+2,nrfp))! upward clear-sky longwave flux profile
    allocate(self%flcdrow_r (ilg,ilev+2,nrfp))! downward clear-sky longwave flux profile
    allocate(self%fsaurol_r (ilg,ilev+2,nrfp))! upward all-sky shortwave flux profile
    allocate(self%fsadrol_r (ilg,ilev+2,nrfp))! downward all-sky shortwave flux profile
    allocate(self%flaurol_r (ilg,ilev+2,nrfp))! upward all-sky longwave flux profile
    allocate(self%fladrol_r (ilg,ilev+2,nrfp))! downward all-sky longwave flux profile
    allocate(self%fscurol_r (ilg,ilev+2,nrfp))! upward clear-sky shortwave flux profile
    allocate(self%fscdrol_r (ilg,ilev+2,nrfp))! downward clear-sky shortwave flux profile
    allocate(self%flcurol_r (ilg,ilev+2,nrfp))! upward clear-sky longwave flux profile
    allocate(self%flcdrol_r (ilg,ilev+2,nrfp))! downward clear-sky longwave flux profile
  !
    allocate(self%rdtrow_r  (ilg,ilev,nrfp))
    allocate(self%rdtrol_r  (ilg,ilev,nrfp))
    allocate(self%rdtrom_r  (ilg,ilev,nrfp))
    allocate(self%hrsrow_r  (ilg,ilev,nrfp))
    allocate(self%hrlrow_r  (ilg,ilev,nrfp))
    allocate(self%hrscrow_r (ilg,ilev,nrfp))
    allocate(self%hrlcrow_r (ilg,ilev,nrfp))

    allocate(self%fsgrol_r  (ilg,nrfp))
    allocate(self%csbrol_r  (ilg,nrfp))
    allocate(self%fssrol_r  (ilg,nrfp))
    allocate(self%fsscrol_r (ilg,nrfp))
    allocate(self%clbrol_r  (ilg,nrfp))
    allocate(self%flgrol_r  (ilg,nrfp))
    allocate(self%fdlrol_r  (ilg,nrfp))
    allocate(self%fdlcrol_r (ilg,nrfp))
    allocate(self%fsrrol_r  (ilg,nrfp))
    allocate(self%fsrcrol_r (ilg,nrfp))
    allocate(self%fsorol_r  (ilg,nrfp))
    allocate(self%olrrol_r  (ilg,nrfp))
    allocate(self%olrcrol_r (ilg,nrfp))
    allocate(self%fslorol_r (ilg,nrfp))

    allocate(self%csbrot_r  (ilg,im,nrfp))
    allocate(self%clbrot_r  (ilg,im,nrfp))
    allocate(self%fsgrot_r  (ilg,im,nrfp))
    allocate(self%flgrot_r  (ilg,im,nrfp))
    allocate(self%kthrol    (ilg))
  endif
  if ( options%tprhs ) allocate(self%ttprow (ilg,ilev))
  if ( options%qprhs ) allocate(self%qtprow (ilg,ilev))
  if ( options%uprhs ) allocate(self%utprow (ilg,ilev))
  if ( options%vprhs ) allocate(self%vtprow (ilg,ilev))
  if ( options%qconsav ) then
    allocate(self%qaddrow(ilg,2))
    allocate(self%qtphrow(ilg,2))
    allocate(self%qtpfrow(ilg,ilev))
  endif
  if ( options%tprhsc ) then
    allocate(self%ttpcrow(ilg,ilev))
    allocate(self%ttpkrow(ilg,ilev))
    allocate(self%ttpmrow(ilg,ilev))
    allocate(self%ttpnrow(ilg,ilev))
    allocate(self%ttpprow(ilg,ilev))
    allocate(self%ttpvrow(ilg,ilev))
  endif
  if ( options%tprhsc .or. options%radforce) then
    allocate(self%ttplrow(ilg,ilev))
    allocate(self%ttpsrow(ilg,ilev))
    allocate(self%ttscrow(ilg,ilev))
    allocate(self%ttlcrow(ilg,ilev))
  endif
  if ( options%qprhsc ) then
    allocate(self%qtpcrow(ilg,ilev))
    allocate(self%qtpmrow(ilg,ilev))
    allocate(self%qtpprow(ilg,ilev))
    allocate(self%qtpvrow(ilg,ilev))
  endif
  if ( options%uprhsc ) then
    allocate(self%utpcrow(ilg,ilev))
    allocate(self%utpgrow(ilg,ilev))
    allocate(self%utpnrow(ilg,ilev))
    allocate(self%utpsrow(ilg,ilev))
    allocate(self%utpvrow(ilg,ilev))
  endif
  if ( options%vprhsc ) then
    allocate(self%vtpcrow(ilg,ilev))
    allocate(self%vtpgrow(ilg,ilev))
    allocate(self%vtpnrow(ilg,ilev))
    allocate(self%vtpsrow(ilg,ilev))
    allocate(self%vtpvrow(ilg,ilev))
  endif
  if ( options%xconsav ) then
    allocate(self%xaddrow(ilg,2,ntrac))
    allocate(self%xtphrow(ilg,2,ntrac))
    allocate(self%xtpfrow(ilg,ilev,ntrac))
  endif
  if ( options%xprhs ) allocate(self%xtprow (ilg,ilev,ntrac))
  if ( options%xprhsc ) then
    allocate(self%xtpcrow(ilg,ilev,ntrac))
    allocate(self%xtpmrow(ilg,ilev,ntrac))
    allocate(self%xtpprow(ilg,ilev,ntrac))
    allocate(self%xtpvrow(ilg,ilev,ntrac))
  endif
  if ( options%xtraconv ) then
    allocate(self%bcdrow (ilg))
    allocate(self%bcsrow (ilg))
    allocate(self%caperow(ilg))
    allocate(self%cdcbrow(ilg))
    allocate(self%cinhrow(ilg))
    allocate(self%cscbrow(ilg))
    allocate(self%dmcrow (ilg,ilev))
    allocate(self%dmcdrow(ilg,ilev))
    allocate(self%dmcurow(ilg,ilev))
    allocate(self%smcrow (ilg,ilev))
    allocate(self%tcdrow (ilg))
    allocate(self%tcsrow (ilg))
  endif
  if ( options%xtrachem ) then
    allocate(self%dd4row (ilg))
    allocate(self%dox4row(ilg))
    allocate(self%doxdrow(ilg))
    allocate(self%esdrow (ilg))
    allocate(self%esfsrow(ilg))
    allocate(self%eaisrow(ilg))
    allocate(self%estsrow(ilg))
    allocate(self%efisrow(ilg))
    allocate(self%esfbrow(ilg))
    allocate(self%eaibrow(ilg))
    allocate(self%estbrow(ilg))
    allocate(self%efibrow(ilg))
    allocate(self%esforow(ilg))
    allocate(self%eaiorow(ilg))
    allocate(self%estorow(ilg))
    allocate(self%efiorow(ilg))
    allocate(self%edslrow(ilg))
    allocate(self%edsorow(ilg))
    allocate(self%esvcrow(ilg))
    allocate(self%esverow(ilg))
    allocate(self%noxdrow(ilg))
    allocate(self%wdd4row(ilg))
    allocate(self%wdl4row(ilg))
    allocate(self%wds4row(ilg))
    if (.not. options%pla) then
      allocate(self%dddrow (ilg))
      allocate(self%ddbrow (ilg))
      allocate(self%ddorow (ilg))
      allocate(self%ddsrow (ilg))
      allocate(self%wdldrow(ilg))
      allocate(self%wdlbrow(ilg))
      allocate(self%wdlorow(ilg))
      allocate(self%wdlsrow(ilg))
      allocate(self%wdddrow(ilg))
      allocate(self%wddbrow(ilg))
      allocate(self%wddorow(ilg))
      allocate(self%wddsrow(ilg))
      allocate(self%wdsdrow(ilg))
      allocate(self%wdsbrow(ilg))
      allocate(self%wdsorow(ilg))
      allocate(self%wdssrow(ilg))
      allocate(self%dd6row (ilg))
      allocate(self%phdrow (ilg,ilev))
      allocate(self%phlrow (ilg,ilev))
      allocate(self%phsrow (ilg,ilev))
      allocate(self%sdhprow(ilg))
      allocate(self%sdo3row(ilg))
      allocate(self%slhprow(ilg))
      allocate(self%slo3row(ilg))
      allocate(self%sshprow(ilg))
      allocate(self%sso3row(ilg))
      allocate(self%wdd6row(ilg))
      allocate(self%wdl6row(ilg))
      allocate(self%wds6row(ilg))
    endif
  endif
  if (options%pla .and. options%pam) then
    allocate(self%ssldrow (ilg,ilev))
    allocate(self%ressrow (ilg,ilev))
    allocate(self%vessrow (ilg,ilev))
    allocate(self%dsldrow (ilg,ilev))
    allocate(self%redsrow (ilg,ilev))
    allocate(self%vedsrow (ilg,ilev))
    allocate(self%bcldrow (ilg,ilev))
    allocate(self%rebcrow (ilg,ilev))
    allocate(self%vebcrow (ilg,ilev))
    allocate(self%ocldrow (ilg,ilev))
    allocate(self%reocrow (ilg,ilev))
    allocate(self%veocrow (ilg,ilev))
    allocate(self%amldrow (ilg,ilev))
    allocate(self%reamrow (ilg,ilev))
    allocate(self%veamrow (ilg,ilev))
    allocate(self%fr1row  (ilg,ilev))
    allocate(self%fr2row  (ilg,ilev))
    allocate(self%zcdnrow (ilg,ilev))
    allocate(self%bcicrow (ilg,ilev))
    allocate(self%oednrow (ilg,ilev,kextt))
    allocate(self%oercrow (ilg,ilev,kextt))
    allocate(self%oidnrow (ilg,ilev))
    allocate(self%oircrow (ilg,ilev))
    allocate(self%svvbrow (ilg,ilev))
    allocate(self%psvvrow (ilg,ilev))
    allocate(self%svmbrow (ilg,ilev,nrmfld))
    allocate(self%svcbrow (ilg,ilev,nrmfld))
    allocate(self%pnvbrow (ilg,ilev,isaintt))
    allocate(self%pnmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%pncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%psvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%psmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%pscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qnvbrow (ilg,ilev,isaintt))
    allocate(self%qnmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%qncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%qsvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%qsmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qgvbrow (ilg,ilev))
    allocate(self%qgmbrow (ilg,ilev,nrmfld))
    allocate(self%qgcbrow (ilg,ilev,nrmfld))
    allocate(self%qdvbrow (ilg,ilev))
    allocate(self%qdmbrow (ilg,ilev,nrmfld))
    allocate(self%qdcbrow (ilg,ilev,nrmfld))
    allocate(self%onvbrow (ilg,ilev,isaintt))
    allocate(self%onmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%oncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%osvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%osmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%oscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%ogvbrow (ilg,ilev))
    allocate(self%ogmbrow (ilg,ilev,nrmfld))
    allocate(self%ogcbrow (ilg,ilev,nrmfld))
    allocate(self%devbrow (ilg,ilev,kextt))
    allocate(self%pdevrow (ilg,ilev,kextt))
    allocate(self%dembrow (ilg,ilev,kextt,nrmfld))
    allocate(self%decbrow (ilg,ilev,kextt,nrmfld))
    allocate(self%divbrow (ilg,ilev))
    allocate(self%pdivrow (ilg,ilev))
    allocate(self%dimbrow (ilg,ilev,nrmfld))
    allocate(self%dicbrow (ilg,ilev,nrmfld))
    allocate(self%revbrow (ilg,ilev,kextt))
    allocate(self%prevrow (ilg,ilev,kextt))
    allocate(self%rembrow (ilg,ilev,kextt,nrmfld))
    allocate(self%recbrow (ilg,ilev,kextt,nrmfld))
    allocate(self%rivbrow (ilg,ilev))
    allocate(self%privrow (ilg,ilev))
    allocate(self%rimbrow (ilg,ilev,nrmfld))
    allocate(self%ricbrow (ilg,ilev,nrmfld))
    allocate(self%sulirow (ilg,ilev))
    allocate(self%rsuirow (ilg,ilev))
    allocate(self%vsuirow (ilg,ilev))
    allocate(self%f1surow (ilg,ilev))
    allocate(self%f2surow (ilg,ilev))
    allocate(self%bclirow (ilg,ilev))
    allocate(self%rbcirow (ilg,ilev))
    allocate(self%vbcirow (ilg,ilev))
    allocate(self%f1bcrow (ilg,ilev))
    allocate(self%f2bcrow (ilg,ilev))
    allocate(self%oclirow (ilg,ilev))
    allocate(self%rocirow (ilg,ilev))
    allocate(self%vocirow (ilg,ilev))
    allocate(self%f1ocrow (ilg,ilev))
    allocate(self%f2ocrow (ilg,ilev))
    if ( options%xtrapla1 ) then
      allocate(self%sncnrow (ilg,ilev))
      allocate(self%ssunrow (ilg,ilev))
      allocate(self%scndrow (ilg,ilev))
      allocate(self%sgsprow (ilg,ilev))
      allocate(self%ccnrow  (ilg,ilev))
      allocate(self%cc02row (ilg,ilev))
      allocate(self%cc04row (ilg,ilev))
      allocate(self%cc08row (ilg,ilev))
      allocate(self%cc16row (ilg,ilev))
      allocate(self%ccnerow (ilg,ilev))
      allocate(self%acasrow (ilg,ilev))
      allocate(self%acoarow (ilg,ilev))
      allocate(self%acbcrow (ilg,ilev))
      allocate(self%acssrow (ilg,ilev))
      allocate(self%acmdrow (ilg,ilev))
      allocate(self%ntrow   (ilg,ilev))
      allocate(self%n20row  (ilg,ilev))
      allocate(self%n50row  (ilg,ilev))
      allocate(self%n100row (ilg,ilev))
      allocate(self%n200row (ilg,ilev))
      allocate(self%wtrow   (ilg,ilev))
      allocate(self%w20row  (ilg,ilev))
      allocate(self%w50row  (ilg,ilev))
      allocate(self%w100row (ilg,ilev))
      allocate(self%w200row (ilg,ilev))
      allocate(self%rcrirow (ilg,ilev))
      allocate(self%supsrow (ilg,ilev))
      allocate(self%henrrow (ilg,ilev))
      allocate(self%o3frrow (ilg,ilev))
      allocate(self%h2o2frrow(ilg,ilev))
      allocate(self%wparrow (ilg,ilev))
      allocate(self%pm25row (ilg,ilev))
      allocate(self%pm10row (ilg,ilev))
      allocate(self%dm25row (ilg,ilev))
      allocate(self%dm10row (ilg,ilev))
      allocate(self%vncnrow (ilg))
      allocate(self%vasnrow (ilg))
      allocate(self%vscdrow (ilg))
      allocate(self%vgsprow (ilg))
      allocate(self%voaerow (ilg))
      allocate(self%vbcerow (ilg))
      allocate(self%vaserow (ilg))
      allocate(self%vmderow (ilg))
      allocate(self%vsserow (ilg))
      allocate(self%voawrow (ilg))
      allocate(self%vbcwrow (ilg))
      allocate(self%vaswrow (ilg))
      allocate(self%vmdwrow (ilg))
      allocate(self%vsswrow (ilg))
      allocate(self%voadrow (ilg))
      allocate(self%vbcdrow (ilg))
      allocate(self%vasdrow (ilg))
      allocate(self%vmddrow (ilg))
      allocate(self%vssdrow (ilg))
      allocate(self%voagrow (ilg))
      allocate(self%vbcgrow (ilg))
      allocate(self%vasgrow (ilg))
      allocate(self%vmdgrow (ilg))
      allocate(self%vssgrow (ilg))
      allocate(self%voacrow (ilg))
      allocate(self%vbccrow (ilg))
      allocate(self%vascrow (ilg))
      allocate(self%vmdcrow (ilg))
      allocate(self%vsscrow (ilg))
      allocate(self%vasirow (ilg))
      allocate(self%vas1row (ilg))
      allocate(self%vas2row (ilg))
      allocate(self%vas3row (ilg))
      allocate(self%vccnrow (ilg))
      allocate(self%vcnerow (ilg))
    endif
    if ( options%xtrapla2 ) then
      allocate(self%cornrow (ilg,ilev))
      allocate(self%cormrow (ilg,ilev))
      allocate(self%rsn1row (ilg,ilev))
      allocate(self%rsm1row (ilg,ilev))
      allocate(self%rsn2row (ilg,ilev))
      allocate(self%rsm2row (ilg,ilev))
      allocate(self%rsn3row (ilg,ilev))
      allocate(self%rsm3row (ilg,ilev))
      allocate(self%sdnurow (ilg,ilev,isdnum))
      allocate(self%sdmarow (ilg,ilev,isdnum))
      allocate(self%sdacrow (ilg,ilev,isdnum))
      allocate(self%sdcorow (ilg,ilev,isdnum))
      allocate(self%sssnrow (ilg,ilev,isdnum))
      allocate(self%smdnrow (ilg,ilev,isdnum))
      allocate(self%sianrow (ilg,ilev,isdnum))
      allocate(self%sssmrow (ilg,ilev,isdnum))
      allocate(self%smdmrow (ilg,ilev,isdnum))
      allocate(self%sewmrow (ilg,ilev,isdnum))
      allocate(self%ssumrow (ilg,ilev,isdnum))
      allocate(self%socmrow (ilg,ilev,isdnum))
      allocate(self%sbcmrow (ilg,ilev,isdnum))
      allocate(self%siwmrow (ilg,ilev,isdnum))
      allocate(self%sdvlrow (ilg,isdiag))
      allocate(self%vrn1row (ilg))
      allocate(self%vrm1row (ilg))
      allocate(self%vrn2row (ilg))
      allocate(self%vrm2row (ilg))
      allocate(self%vrn3row (ilg))
      allocate(self%vrm3row (ilg))
      allocate(self%defarow(ilg))
      allocate(self%defcrow(ilg))
      allocate(self%dmacrow(ilg,isdust))
      allocate(self%dmcorow(ilg,isdust))
      allocate(self%dnacrow(ilg,isdust))
      allocate(self%dncorow(ilg,isdust))
      allocate(self%defxrow(ilg,isdiag))
      allocate(self%defnrow(ilg,isdiag))
      allocate(self%tnssrow(ilg))          ! total number for sea salt
      allocate(self%tnmdrow(ilg))          ! total number for mineral dust
      allocate(self%tniarow(ilg))          ! total number for internally mixed aerosol
      allocate(self%tmssrow(ilg))          ! total number for sea salt
      allocate(self%tmmdrow(ilg))          ! total mass for mineral dust
      allocate(self%tmocrow(ilg))          ! total mass for organic carbon
      allocate(self%tmbcrow(ilg))          ! total mass for black carbon
      allocate(self%tmsprow(ilg))          ! total mass for annonia sulphate
      allocate(self%snssrow(ilg,isdnum))   ! number size distribution for sea salt
      allocate(self%snmdrow(ilg,isdnum))   ! number size distribution for mineral
      allocate(self%sniarow(ilg,isdnum))   ! number size distribution for internally mixed aerosol
      allocate(self%smssrow(ilg,isdnum))   ! mass size distribution for sea salt
      allocate(self%smmdrow(ilg,isdnum))   ! mass size distribution for mineral dust
      allocate(self%smocrow(ilg,isdnum))   ! mass size distribution for organic carbon
      allocate(self%smbcrow(ilg,isdnum))   ! mass size distribution for black carbon
      allocate(self%smsprow(ilg,isdnum))   ! mass size distribution for annonia sulphate
      allocate(self%siwhrow(ilg,isdnum))   ! water for internally mixed aerosols
      allocate(self%sewhrow(ilg,isdnum))   ! water for externally mixed aerosols
    endif
  endif
  if ( options%xtrals ) then
    allocate(self%aggrow (ilg,ilev))
    allocate(self%autrow (ilg,ilev))
    allocate(self%cndrow (ilg,ilev))
    allocate(self%deprow (ilg,ilev))
    allocate(self%evprow (ilg,ilev))
    allocate(self%frhrow (ilg,ilev))
    allocate(self%frkrow (ilg,ilev))
    allocate(self%frsrow (ilg,ilev))
    allocate(self%mltirow(ilg,ilev))
    allocate(self%mltsrow(ilg,ilev))
    allocate(self%raclrow(ilg,ilev))
    allocate(self%rainrow(ilg,ilev))
    allocate(self%sacirow(ilg,ilev))
    allocate(self%saclrow(ilg,ilev))
    allocate(self%snowrow(ilg,ilev))
    allocate(self%subrow (ilg,ilev))
    allocate(self%sedirow (ilg,ilev))
    allocate(self%rliqrow(ilg,ilev))
    allocate(self%ricerow(ilg,ilev))
    allocate(self%rlncrow(ilg,ilev))
    allocate(self%cliqrow(ilg,ilev))
    allocate(self%cicerow(ilg,ilev))
    allocate(self%rliqrol(ilg,ilev))
    allocate(self%ricerol(ilg,ilev))
    allocate(self%rlncrol(ilg,ilev))
    allocate(self%cliqrol(ilg,ilev))
    allocate(self%cicerol(ilg,ilev))
  !
    allocate(self%vaggrow(ilg))
    allocate(self%vautrow(ilg))
    allocate(self%vcndrow(ilg))
    allocate(self%vdeprow(ilg))
    allocate(self%vevprow(ilg))
    allocate(self%vfrhrow(ilg))
    allocate(self%vfrkrow(ilg))
    allocate(self%vfrsrow(ilg))
    allocate(self%vmlirow(ilg))
    allocate(self%vmlsrow(ilg))
    allocate(self%vrclrow(ilg))
    allocate(self%vscirow(ilg))
    allocate(self%vsclrow(ilg))
    allocate(self%vsubrow(ilg))
    allocate(self%vsedirow(ilg))
    allocate(self%reliqrow(ilg))
    allocate(self%reicerow(ilg))
    allocate(self%cldliqrow(ilg))
    allocate(self%cldicerow(ilg))
    allocate(self%ctlncrow(ilg))
    allocate(self%cllncrow(ilg))
    allocate(self%reliqrol(ilg))
    allocate(self%reicerol(ilg))
    allocate(self%cldliqrol(ilg))
    allocate(self%cldicerol(ilg))
    allocate(self%ctlncrol(ilg))
    allocate(self%cllncrol(ilg))

  endif
  if (options%aodpth) then
  !
    allocate(self%exb1row(ilg))
    allocate(self%exb2row(ilg))
    allocate(self%exb3row(ilg))
    allocate(self%exb4row(ilg))
    allocate(self%exb5row(ilg))
    allocate(self%exbtrow(ilg))
    allocate(self%odb1row(ilg))
    allocate(self%odb2row(ilg))
    allocate(self%odb3row(ilg))
    allocate(self%odb4row(ilg))
    allocate(self%odb5row(ilg))
    allocate(self%odbtrow(ilg))
    allocate(self%odbvrow(ilg))
    allocate(self%ofb1row(ilg))
    allocate(self%ofb2row(ilg))
    allocate(self%ofb3row(ilg))
    allocate(self%ofb4row(ilg))
    allocate(self%ofb5row(ilg))
    allocate(self%ofbtrow(ilg))
    allocate(self%abb1row(ilg))
    allocate(self%abb2row(ilg))
    allocate(self%abb3row(ilg))
    allocate(self%abb4row(ilg))
    allocate(self%abb5row(ilg))
    allocate(self%abbtrow(ilg))
  !
    allocate(self%exb1rol(ilg))
    allocate(self%exb2rol(ilg))
    allocate(self%exb3rol(ilg))
    allocate(self%exb4rol(ilg))
    allocate(self%exb5rol(ilg))
    allocate(self%exbtrol(ilg))
    allocate(self%odb1rol(ilg))
    allocate(self%odb2rol(ilg))
    allocate(self%odb3rol(ilg))
    allocate(self%odb4rol(ilg))
    allocate(self%odb5rol(ilg))
    allocate(self%odbtrol(ilg))
    allocate(self%odbvrol(ilg))
    allocate(self%ofb1rol(ilg))
    allocate(self%ofb2rol(ilg))
    allocate(self%ofb3rol(ilg))
    allocate(self%ofb4rol(ilg))
    allocate(self%ofb5rol(ilg))
    allocate(self%ofbtrol(ilg))
    allocate(self%abb1rol(ilg))
    allocate(self%abb2rol(ilg))
    allocate(self%abb3rol(ilg))
    allocate(self%abb4rol(ilg))
    allocate(self%abb5rol(ilg))
    allocate(self%abbtrol(ilg))
  !
    allocate(self%exs1row(ilg))
    allocate(self%exs2row(ilg))
    allocate(self%exs3row(ilg))
    allocate(self%exs4row(ilg))
    allocate(self%exs5row(ilg))
    allocate(self%exstrow(ilg))
    allocate(self%ods1row(ilg))
    allocate(self%ods2row(ilg))
    allocate(self%ods3row(ilg))
    allocate(self%ods4row(ilg))
    allocate(self%ods5row(ilg))
    allocate(self%odstrow(ilg))
    allocate(self%odsvrow(ilg))
    allocate(self%ofs1row(ilg))
    allocate(self%ofs2row(ilg))
    allocate(self%ofs3row(ilg))
    allocate(self%ofs4row(ilg))
    allocate(self%ofs5row(ilg))
    allocate(self%ofstrow(ilg))
    allocate(self%abs1row(ilg))
    allocate(self%abs2row(ilg))
    allocate(self%abs3row(ilg))
    allocate(self%abs4row(ilg))
    allocate(self%abs5row(ilg))
    allocate(self%abstrow(ilg))
  !
    allocate(self%exs1rol(ilg))
    allocate(self%exs2rol(ilg))
    allocate(self%exs3rol(ilg))
    allocate(self%exs4rol(ilg))
    allocate(self%exs5rol(ilg))
    allocate(self%exstrol(ilg))
    allocate(self%ods1rol(ilg))
    allocate(self%ods2rol(ilg))
    allocate(self%ods3rol(ilg))
    allocate(self%ods4rol(ilg))
    allocate(self%ods5rol(ilg))
    allocate(self%odstrol(ilg))
    allocate(self%odsvrol(ilg))
    allocate(self%ofs1rol(ilg))
    allocate(self%ofs2rol(ilg))
    allocate(self%ofs3rol(ilg))
    allocate(self%ofs4rol(ilg))
    allocate(self%ofs5rol(ilg))
    allocate(self%ofstrol(ilg))
    allocate(self%abs1rol(ilg))
    allocate(self%abs2rol(ilg))
    allocate(self%abs3rol(ilg))
    allocate(self%abs4rol(ilg))
    allocate(self%abs5rol(ilg))
    allocate(self%abstrol(ilg))
  !
  endif
  if ( options%use_cosp ) then
  ! cosp input
    allocate(self%rmixrow(ilg,ilev))! rain mixing ratio
    allocate(self%smixrow(ilg,ilev))! snow mixing ratio
    allocate(self%rrefrow(ilg,ilev))! rain effective particle radius
    allocate(self%srefrow(ilg,ilev))! snow effective particle radius
  endif
  if ( options%xtradust ) then
    allocate(self%duwdrow(ilg))
    allocate(self%dustrow(ilg))
    allocate(self%duthrow(ilg))
    allocate(self%usmkrow(ilg))
    allocate(self%fallrow(ilg))
    allocate(self%fa10row(ilg))
    allocate(self%fa2row(ilg))
    allocate(self%fa1row(ilg))
    allocate(self%gustrow(ilg))
    allocate(self%zspdrow(ilg))
    allocate(self%vgfrrow(ilg))
    allocate(self%smfrrow(ilg))
  endif
  if ( options%x01 ) allocate(self%x01row (ilg,ilev,ntrac))
  if ( options%x02 ) allocate(self%x02row (ilg,ilev,ntrac))
  if ( options%x03 ) allocate(self%x03row (ilg,ilev,ntrac))
  if ( options%x04 ) allocate(self%x04row (ilg,ilev,ntrac))
  if ( options%x05 ) allocate(self%x05row (ilg,ilev,ntrac))
  if ( options%x06 ) allocate(self%x06row (ilg,ilev,ntrac))
  if ( options%x07 ) allocate(self%x07row (ilg,ilev,ntrac))
  if ( options%x08 ) allocate(self%x08row (ilg,ilev,ntrac))
  if ( options%x09 ) allocate(self%x09row (ilg,ilev,ntrac))

#endif ! DYNAMIC_ALLOCATION

end subroutine setup

!> Deallocate all the arrays used in the phys_mpi type
subroutine finalize(self)
  class(phys_mpi_type), target, intent(inout) :: self

  type(phys_mpi_options_type), pointer :: options

  options => self%options

#ifdef _DYNAMIC_ALLOCATION
  deallocate(self%almcrow)
  deallocate(self%almxrow)
  deallocate(self%cicrow)
  deallocate(self%clcvrow)
  deallocate(self%cldrow )
  deallocate(self%clwrow )
  deallocate(self%csalrol)
  deallocate(self%csalrot)
  deallocate(self%cvarrow)
  deallocate(self%cvmcrow)
  deallocate(self%cvsgrow)
  deallocate(self%h2o2rol)
  deallocate(self%h2o2row)
  deallocate(self%hno3rol)
  deallocate(self%hno3row)
  deallocate(self%hrlrow )
  deallocate(self%hrsrow )
  deallocate(self%hrlcrow)
  deallocate(self%hrscrow)
  deallocate(self%nh3rol )
  deallocate(self%nh3row )
  deallocate(self%nh4rol )
  deallocate(self%nh4row )
  deallocate(self%no3rol )
  deallocate(self%no3row )
  deallocate(self%o3rol  )
  deallocate(self%o3row  )
  deallocate(self%o3crol )
  deallocate(self%o3crow )
  deallocate(self%ohrol  )
  deallocate(self%ohrow  )
  deallocate(self%ometrow)
  deallocate(self%ozrol  )
  deallocate(self%ozrow  )
  deallocate(self%qwf0rol)
  deallocate(self%qwfmrol)
  deallocate(self%rhrow  )
  deallocate(self%salbrol)
  deallocate(self%salbrot)
  deallocate(self%scdnrow)
  deallocate(self%sclfrow)
  deallocate(self%slwcrow)
  deallocate(self%tacnrow)
  deallocate(self%tbndrol)
  deallocate(self%tbndrow)
  deallocate(self%ea55rol)
  deallocate(self%ea55row)
  deallocate(self%wrkarol)
  deallocate(self%wrkbrol)
  deallocate(self%zdetrow)
  deallocate(self%sfrcrol)
  deallocate(self%altirow)
  !
  !     * ftoxrow,ftoyrow - x,y components of oro gw momentum flux.
  !     * tdoxrow,tdoyrow - x,y components of oro gw tendencies.
  !
  deallocate(self%ftoxrow )
  deallocate(self%tdoxrow )
!
  ! FTNEROW,FTNWROW - EAST & WEST COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! FTNYROW         - Y COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! TDNXROW,TDNYROW - X,Y COMPONENTS OF NON-ORO GW TENDENCIES
  ! RHOGROW         - DENSITY AS SEEN IN NON-ORO SCHEME

  deallocate(self%ftnerow)
  deallocate(self%ftnwrow)
  deallocate(self%ftnyrow)
  deallocate(self%tdnxrow)
  deallocate(self%tdnyrow)
  deallocate(self%rhogrow)
  !
  !     * array for in angle from due east to local zonal direction
  !     * here in the spectral model this is always zero, and so no pack arrays are needed
  !     * this row array will be zeroed out in the core routine before physics is called.
  !
  deallocate(self%phierow)
  !
  deallocate(self%alphrow )
  deallocate(self%begirol )
  deallocate(self%begkrol )
  deallocate(self%beglrol )
  deallocate(self%begorol )
  deallocate(self%begrol  )
  deallocate(self%bwgirol )
  deallocate(self%bwgkrol )
  deallocate(self%bwglrol )
  deallocate(self%bwgorol )
  deallocate(self%bwgrol  )
  deallocate(self%cbmfrol )
  deallocate(self%chfxrow )
  deallocate(self%cictrow )
  deallocate(self%clbrol  )
  deallocate(self%clbrot )
  deallocate(self%cldtrow )
  deallocate(self%cldorol )
  deallocate(self%cldorow )
  deallocate(self%cldarol )
  deallocate(self%cldarow )
  deallocate(self%clwtrow )
  deallocate(self%cqfxrow )
  deallocate(self%csbrol  )
  deallocate(self%csbrot )
  deallocate(self%csdrol  )
  deallocate(self%csdrot )
  deallocate(self%csfrol  )
  deallocate(self%csfrot )
  deallocate(self%cszrol  )
  deallocate(self%deltrow )
  deallocate(self%dmsorol )
  deallocate(self%dmsorow )
  deallocate(self%edmsrol )
  deallocate(self%edmsrow )
  deallocate(self%emisrow )
  deallocate(self%emisrot )
  deallocate(self%envrow  )
  deallocate(self%fdlcrow )
  deallocate(self%fdlcrot )
  deallocate(self%fdlrot )
  deallocate(self%fdlrow  )
  deallocate(self%flamrol )
  deallocate(self%flamrow )
  deallocate(self%flanrow )
  deallocate(self%flanrol )
  deallocate(self%flgcrow )
  deallocate(self%flgrow  )
  deallocate(self%flgrot )
  deallocate(self%flkrrow )
  deallocate(self%flkurow )
  deallocate(self%flndrow )
  deallocate(self%fsamrol )
  deallocate(self%fsamrow )
  deallocate(self%fsanrow )
  deallocate(self%fsanrol )
  deallocate(self%fsdcrow )
  deallocate(self%fsdrol  )
  deallocate(self%fsdrot )
  deallocate(self%fsdrow  )
  deallocate(self%fsfrol  )
  deallocate(self%fsfrot )
  deallocate(self%fsgcrow )
  deallocate(self%fsgirol)
  deallocate(self%fsgorol)
  deallocate(self%fsgrot )
  deallocate(self%fsgrow  )
  deallocate(self%fsirol  )
  deallocate(self%fsirot )
  deallocate(self%fslorol )
  deallocate(self%fslorow )
  deallocate(self%fsorow  )
  deallocate(self%fsrrow  )
  deallocate(self%fsrcrow )
  deallocate(self%fsscrow )
  deallocate(self%fssrow  )
  deallocate(self%fsvrol  )
  deallocate(self%fsvrow  )
  deallocate(self%fsvrot )
  deallocate(self%fsdbrol )
  deallocate(self%fsdbrot )
  deallocate(self%fsfbrol )
  deallocate(self%fsfbrot )
  deallocate(self%csdbrol )
  deallocate(self%csdbrot )
  deallocate(self%csfbrol )
  deallocate(self%csfbrot )
  deallocate(self%fssbrol )
  deallocate(self%fssbrot )
  deallocate(self%fsscbrol)
  deallocate(self%fsscbrot)
  deallocate(self%gamrow  )
  deallocate(self%gicnrow )
  deallocate(self%gtarow  )
  deallocate(self%gtrow   )
  deallocate(self%gtrot   )
  deallocate(self%gtrox   )
  deallocate(self%hflrow  )
  deallocate(self%hfsrow  )
  deallocate(self%hsearol )
  deallocate(self%ofsgrol )
  deallocate(self%olrrow  )
  deallocate(self%olrcrow )
  deallocate(self%parrol  )
  deallocate(self%parrot )
  deallocate(self%pblhrow )
  deallocate(self%pbltrow )
  deallocate(self%pchfrow )
  deallocate(self%pcpcrow )
  deallocate(self%pcprow  )
  deallocate(self%pcpsrow )
  deallocate(self%phisrow)
  deallocate(self%plhfrow )
  deallocate(self%pmslrol )
  deallocate(self%psarow  )
  deallocate(self%pshfrow )
  deallocate(self%psirow  )
  deallocate(self%pwatrom )
  deallocate(self%pwatrow )
  deallocate(self%qfsrow  )
  deallocate(self%qfslrol )
  deallocate(self%qfsorol )
  deallocate(self%qfxrow  )
  deallocate(self%qtpfrom )
  deallocate(self%qtphrom )
  deallocate(self%qtptrom )
  deallocate(self%rainsrol)
  deallocate(self%sicnrow )
  deallocate(self%sicrow  )
  deallocate(self%sigxrow )
  deallocate(self%slimrol )
  deallocate(self%slimrlw)
  deallocate(self%snorow  )
  deallocate(self%snorot  )
  deallocate(self%snowsrol)
  deallocate(self%sqrow   )
  deallocate(self%srhrow  )
  deallocate(self%srhnrow )
  deallocate(self%srhxrow )
  deallocate(self%stmnrow )
  deallocate(self%stmxrow )
  deallocate(self%strow   )
  deallocate(self%surow   )
  deallocate(self%svrow   )
  deallocate(self%swarow  )
  deallocate(self%swarol  )
  deallocate(self%swxrow  )
  deallocate(self%swxurow )
  deallocate(self%swxvrow )
  deallocate(self%tcvrow  )
  deallocate(self%tfxrow  )
  deallocate(self%ufsrow  )
  deallocate(self%ufsrol  )
  deallocate(self%ufsirol)
  deallocate(self%ufsorol)
  deallocate(self%vfsrow  )
  deallocate(self%vfsrol  )
  deallocate(self%vfsirol)
  deallocate(self%vfsorol)
  deallocate(self%rkmrow )
  deallocate(self%rkhrow )
  deallocate(self%rkqrow )

  deallocate(self%tkemrow)
  deallocate(self%xlmrow )
  deallocate(self%svarrow)
  deallocate(self%xlmrot )

  !     instantaneous variables for sampling

  deallocate(self%swrol)
  deallocate(self%srhrol)
  deallocate(self%pcprol)
  deallocate(self%pcpnrol)
  deallocate(self%pcpcrol)
  deallocate(self%qfsirol)
  deallocate(self%qfnrol)
  deallocate(self%qfvfrol)
  deallocate(self%ufsinstrol)
  deallocate(self%vfsinstrol)
  deallocate(self%hflirol)
  deallocate(self%hfsirol)
  deallocate(self%fdlrol)
  deallocate(self%flgrol)
  deallocate(self%fssrol)
  deallocate(self%fsgrol)
  deallocate(self%fsscrol)
  deallocate(self%fsgcrol)
  deallocate(self%fdlcrol )
  deallocate(self%fsorol  )
  deallocate(self%fsrrol  )
  deallocate(self%olrrol  )
  deallocate(self%olrcrol )
  deallocate(self%fsrcrol )
  deallocate(self%pwatirol)
  deallocate(self%cldtrol )
  deallocate(self%clwtrol )
  deallocate(self%cictrol)
  deallocate(self%baltrol)
  deallocate(self%pmslirol)
  deallocate(self%cdcbrol)
  deallocate(self%cscbrol)
  deallocate(self%gtrol)

  deallocate(self%tcdrol)
  deallocate(self%bcdrol)
  deallocate(self%psrol)

  deallocate(self%strol  )
  deallocate(self%surol  )
  deallocate(self%svrol  )

  ! instantaneous 3d fields
  deallocate(self%dmcrol)
  deallocate(self%tarol)
  deallocate(self%uarol)
  deallocate(self%varol)
  deallocate(self%qarol)
  deallocate(self%rhrol)
  deallocate(self%zgrol)
  deallocate(self%rkhrol)
  deallocate(self%rkmrol)
  deallocate(self%rkqrol)
  deallocate(self%ttlcrol)
  deallocate(self%ttscrol)

  deallocate(self%ttprol)
  deallocate(self%ttpprol)
  deallocate(self%ttpvrol)
  deallocate(self%ttplrol)
  deallocate(self%ttpsrol)
  deallocate(self%ttpcrol)
  deallocate(self%ttpmrol)

  deallocate(self%qtpcrol)
  deallocate(self%qtpmrol)
  deallocate(self%qtpprol)
  deallocate(self%qtpvrol)
  deallocate(self%qtprol)

  !
  !     * 3-hour save fields.
  !
  deallocate(self%cldt3hrow)
  deallocate(self%hfl3hrow )
  deallocate(self%hfs3hrow )
  deallocate(self%rof3hrol )
  deallocate(self%wgl3hrow )
  deallocate(self%wgf3hrow )
  deallocate(self%pcp3hrow )
  deallocate(self%pcpc3hrow)
  deallocate(self%pcpl3hrow  )
  deallocate(self%pcps3hrow)
  deallocate(self%pcpn3hrow)
  deallocate(self%fdl3hrow )
  deallocate(self%fdlc3hrow)
  deallocate(self%flg3hrow )
  deallocate(self%fss3hrow )
  deallocate(self%fssc3hrow)
  deallocate(self%fsd3hrow )
  deallocate(self%fsg3hrow )
  deallocate(self%fsgc3hrow)
  deallocate(self%sq3hrow  )
  deallocate(self%st3hrow  )
  deallocate(self%su3hrow  )
  deallocate(self%sv3hrow  )

  deallocate(self%olr3hrow  )
  deallocate(self%fsr3hrow  )
  deallocate(self%olrc3hrow )
  deallocate(self%fsrc3hrow )
  deallocate(self%fso3hrow  )
  deallocate(self%pwat3hrow )
  deallocate(self%clwt3hrow )
  deallocate(self%cict3hrow )
  deallocate(self%pmsl3hrow )

  !
  !     * others.
  !
  deallocate(self%iseedrow)
  !
  !     * lakes.
  !
  deallocate(self%blakrow)
  deallocate(self%hlakrow)
  deallocate(self%ldmxrow)
  deallocate(self%llakrow)
  deallocate(self%lrimrow)
  deallocate(self%lrinrow)
  deallocate(self%luimrow)
  deallocate(self%luinrow)
  deallocate(self%lzicrow)
  if (options%cslm) then
    deallocate(self%delurow)
    deallocate(self%dtmprow)
    deallocate(self%expwrow)
    deallocate(self%gredrow)
    deallocate(self%nlklrow)
    deallocate(self%rhomrow)
    deallocate(self%t0lkrow)
    deallocate(self%tkelrow)
    deallocate(self%tlakrow)
  !
    deallocate(self%flglrow)
    deallocate(self%fnlrow )
    deallocate(self%fsglrow)
    deallocate(self%hfclrow)
    deallocate(self%hfllrow)
    deallocate(self%hfslrow)
    deallocate(self%hmflrow)
    deallocate(self%pilrow )
    deallocate(self%qflrow )
  endif
  if (options%flake) then
    deallocate(self%lshprow )
    deallocate(self%ltavrow )
    deallocate(self%lticrow )
    deallocate(self%ltmxrow )
    deallocate(self%ltsnrow )
    deallocate(self%ltwbrow )
    deallocate(self%lzsnrow )
  endif
  !
  !     * emissions.
  !
  deallocate(self%eostrow )
  deallocate(self%eostrol )
  !
  deallocate(self%escvrow )
  deallocate(self%ehcvrow )
  deallocate(self%esevrow )
  deallocate(self%ehevrow )
  !
  if ( options%transient_aerosol_emissions ) then
    deallocate(self%fbbcrow )
    deallocate(self%fbbcrol )
    deallocate(self%fairrow )
    deallocate(self%fairrol )
    if ( options%emists ) then
      deallocate(self% sairrow)
      deallocate(self% ssfcrow)
      deallocate(self% sbiorow)
      deallocate(self% sshirow)
      deallocate(self% sstkrow)
      deallocate(self% sfirrow)
      deallocate(self% sairrol)
      deallocate(self% ssfcrol)
      deallocate(self% sbiorol)
      deallocate(self% sshirol)
      deallocate(self% sstkrol)
      deallocate(self% sfirrol)
      deallocate(self% oairrow)
      deallocate(self% osfcrow)
      deallocate(self% obiorow)
      deallocate(self% oshirow)
      deallocate(self% ostkrow)
      deallocate(self% ofirrow)
      deallocate(self% oairrol)
      deallocate(self% osfcrol)
      deallocate(self% obiorol)
      deallocate(self% oshirol)
      deallocate(self% ostkrol)
      deallocate(self% ofirrol)
      deallocate(self% bairrow)
      deallocate(self% bsfcrow)
      deallocate(self% bbiorow)
      deallocate(self% bshirow)
      deallocate(self% bstkrow)
      deallocate(self% bfirrow)
      deallocate(self% bairrol)
      deallocate(self% bsfcrol)
      deallocate(self% bbiorol)
      deallocate(self% bshirol)
      deallocate(self% bstkrol)
      deallocate(self% bfirrol)
    endif
  endif
  if (options%pla .and. options%pfrc) then
    deallocate(self%amldfrow)
    deallocate(self%amldfrol)
    deallocate(self%reamfrow)
    deallocate(self%reamfrol)
    deallocate(self%veamfrow)
    deallocate(self%veamfrol)
    deallocate(self%fr1frow)
    deallocate(self%fr1frol)
    deallocate(self%fr2frow)
    deallocate(self%fr2frol)
    deallocate(self%ssldfrow)
    deallocate(self%ssldfrol)
    deallocate(self%ressfrow)
    deallocate(self%ressfrol)
    deallocate(self%vessfrow)
    deallocate(self%vessfrol)
    deallocate(self%dsldfrow)
    deallocate(self%dsldfrol)
    deallocate(self%redsfrow)
    deallocate(self%redsfrol)
    deallocate(self%vedsfrow)
    deallocate(self%vedsfrol)
    deallocate(self%bcldfrow)
    deallocate(self%bcldfrol)
    deallocate(self%rebcfrow)
    deallocate(self%rebcfrol)
    deallocate(self%vebcfrow)
    deallocate(self%vebcfrol)
    deallocate(self%ocldfrow)
    deallocate(self%ocldfrol)
    deallocate(self%reocfrow)
    deallocate(self%reocfrol)
    deallocate(self%veocfrow)
    deallocate(self%veocfrol)
    deallocate(self%zcdnfrow)
    deallocate(self%zcdnfrol)
    deallocate(self%bcicfrow)
    deallocate(self%bcicfrol)
    deallocate(self%bcdpfrow)
    deallocate(self%bcdpfrol)
  endif
  !
  !     * general tracer arrays.
  !
  deallocate(self%xfsrow  )
  deallocate(self%xsfxrol )
  deallocate(self%xsfxrow )
  deallocate(self%xsrfrol )
  deallocate(self%xsrfrow )
  deallocate(self%xtpfrom )
  deallocate(self%xtphrom )
  deallocate(self%xtptrom )
  deallocate(self%xtviros )
  deallocate(self%xtvirow )
  deallocate(self%xtvirom )
  deallocate(self%xwf0rol )
  deallocate(self%xwfmrol )
  !
  !     * land surface scheme arrays.
  !
  deallocate(self%alicrot)
  deallocate(self%alvcrot)
  deallocate(self%clayrot)
  deallocate(self%cmasrot)
  deallocate(self%dzgrow )
  deallocate(self%fcanrot)
  deallocate(self%gflxrow)
  deallocate(self%hfcgrow)
  deallocate(self%hmfgrow)
  deallocate(self%lamnrot)
  deallocate(self%lamxrot)
  deallocate(self%lnz0rot)
  deallocate(self%orgmrot)
  deallocate(self%porgrow)
  deallocate(self%fcaprow)
  deallocate(self%dlzwrot)
  deallocate(self%porgrot)
  deallocate(self%thfcrot)
  deallocate(self%thlwrot)
  deallocate(self%thrrot )
  deallocate(self%thmrot )
  deallocate(self%birot  )
  deallocate(self%psisrot)
  deallocate(self%grksrot)
  deallocate(self%thrarot)
  deallocate(self%hcpsrot)
  deallocate(self%tcsrot )
  deallocate(self%psiwrot)
  deallocate(self%zbtwrot)
  deallocate(self%isndrot)
  deallocate(self%qfvgrow)
  deallocate(self%rootrot)
  deallocate(self%sandrot)
  deallocate(self%tgrow  )
  deallocate(self%tgrot  )
  deallocate(self%thicrot)
  deallocate(self%thlqrot)
  deallocate(self%wgfrow )
  deallocate(self%wglrow )
  !
  deallocate(self%anrow  )
  deallocate(self%anrot  )
  deallocate(self%dpthrot)
  deallocate(self%algdvrot)
  deallocate(self%algdnrot)
  deallocate(self%algwvrot)
  deallocate(self%algwnrot)
  deallocate(self%igdrrot)
  deallocate(self%dpthrow)
  deallocate(self%drnrot )
  deallocate(self%drrow  )
  deallocate(self%flggrow)
  deallocate(self%flgnrow)
  deallocate(self%flgvrow)
  deallocate(self%fnlarow)
  deallocate(self%fnrow  )
  deallocate(self%fnrot  )
  deallocate(self%fsggrow)
  deallocate(self%fsgnrow)
  deallocate(self%fsgvrow)
  deallocate(self%fvgrow )
  deallocate(self%fvnrow )
  deallocate(self%garow  )
  deallocate(self%gsnorow)
  deallocate(self%hblrow )
  deallocate(self%hfcnrow)
  deallocate(self%hfcvrow)
  deallocate(self%hflgrow)
  deallocate(self%hflnrow)
  deallocate(self%hflvrow)
  deallocate(self%hfsgrow)
  deallocate(self%hfsnrow)
  deallocate(self%hfsvrow)
  deallocate(self%hmfnrow)
  deallocate(self%hmfvrow)
  deallocate(self%ilmorow)
  deallocate(self%mvrot  )
  deallocate(self%mvrow  )
  deallocate(self%pcpnrow)
  deallocate(self%petrow )
  deallocate(self%pigrow )
  deallocate(self%pinrow )
  deallocate(self%pivfrow)
  deallocate(self%pivlrow)
  deallocate(self%qfgrow )
  deallocate(self%qfnrow )
  deallocate(self%qfvfrow)
  deallocate(self%qfvlrow)
  deallocate(self%rhonrow)
  deallocate(self%rhonrot)
  deallocate(self%rofbrow)
  deallocate(self%refrot )
  deallocate(self%refrow)
  deallocate(self%bcsnrot)
  deallocate(self%bcsnrow)
  deallocate(self%rofnrow)
  deallocate(self%roforol)
  deallocate(self%roforow)
  deallocate(self%rofrol )
  deallocate(self%rofrow )
  deallocate(self%rofsrow)
  deallocate(self%rofvrow)
  deallocate(self%rovgrow)
  deallocate(self%skygrow)
  deallocate(self%skynrow)
  deallocate(self%smltrow)
  deallocate(self%socirot )
  deallocate(self%tbasrow)
  deallocate(self%tbasrot)
  deallocate(self%tnrow  )
  deallocate(self%tnrot  )
  deallocate(self%ttrow  )
  deallocate(self%ttrot  )
  deallocate(self%tvrow  )
  deallocate(self%tvrot  )
  deallocate(self%uerow  )
  deallocate(self%wtabrow)
  deallocate(self%wtrgrow)
  deallocate(self%wtrnrow)
  deallocate(self%wtrvrow)
  deallocate(self%wvfrow )
  deallocate(self%wvfrot )
  deallocate(self%wvlrow )
  deallocate(self%wvlrot )
  deallocate(self%znrow  )
  deallocate(self%depbrow)
  deallocate(self%tpndrot)
  deallocate(self%zpndrow)
  deallocate(self%zpndrot)
  deallocate(self%tavrot )
  deallocate(self%qavrot )
  deallocate(self%wsnorow)
  deallocate(self%wsnorot)

  deallocate(self%farerot)
  deallocate(self%tsfsrot)
  if (options%agcm_ctem) then
  !
  !     * ctem related variables
  !
    deallocate(self%cfcanrot  )
    deallocate(self%calvcrot  )
    deallocate(self%calicrot  )

    deallocate(self%zolncrot  )
    deallocate(self%cmascrot  )
    deallocate(self%rmatcrot  )
    deallocate(self%rtctmrot  )

    deallocate(self%ailcrot   )
    deallocate(self%paicrot   )
    deallocate(self%slaicrot  )

    deallocate(self%fcancrot  )
    deallocate(self%todfcrot  )
    deallocate(self%ailcgrot  )
    deallocate(self%slairot   )
    deallocate(self%co2cg1rot )
    deallocate(self%co2cg2rot )
    deallocate(self%co2cs1rot )
    deallocate(self%co2cs2rot )
    deallocate(self%ancgrtl   )
    deallocate(self%ancsrtl   )
    deallocate(self%rmlcgrtl  )
    deallocate(self%rmlcsrtl  )

    deallocate(self%fsnowrtl  )
    deallocate(self%tcanortl  )
    deallocate(self%tcansrtl  )
    deallocate(self%tartl     )
    deallocate(self%cfluxcsrot)
    deallocate(self%cfluxcgrot)

    deallocate(self%tbarrtl   )
    deallocate(self%tbarcrtl  )
    deallocate(self%tbarcsrtl )
    deallocate(self%tbargrtl  )
    deallocate(self%tbargsrtl )
    deallocate(self%thliqcrtl )
    deallocate(self%thliqgrtl )
    deallocate(self%thicecrtl )
  !
  ! * invariant.
  !
    deallocate(self%wetfrow  )
    deallocate(self%wetsrow  )
    deallocate(self%lghtrow  )
  !
  ! * time varying.
  !
    deallocate(self%soilcrot )
    deallocate(self%litrcrot )
    deallocate(self%rootcrot )
    deallocate(self%stemcrot )
    deallocate(self%gleafcrot)
    deallocate(self%bleafcrot)
    deallocate(self%fallhrot )
    deallocate(self%posphrot )
    deallocate(self%leafsrot )
    deallocate(self%growtrot )
    deallocate(self%lastrrot )
    deallocate(self%lastsrot )
    deallocate(self%thisylrot)
    deallocate(self%stemhrot )
    deallocate(self%roothrot )
    deallocate(self%tempcrot )
    deallocate(self%ailcbrot )
    deallocate(self%bmasvrot )
    deallocate(self%veghrot  )
    deallocate(self%rootdrot )
  !
    deallocate(self%prefrot  )
    deallocate(self%newfrot  )
  !
    deallocate(self%cvegrot  )
    deallocate(self%cdebrot  )
    deallocate(self%chumrot  )
    deallocate(self%fcolrot  )
  !
  ! * ctem diagnostic output fields.
  !
    deallocate(self%cvegrow)
    deallocate(self%cdebrow)
    deallocate(self%chumrow)
    deallocate(self%clairow)
    deallocate(self%cfnprow)
    deallocate(self%cfnerow)
    deallocate(self%cfrvrow)
    deallocate(self%cfgprow)
    deallocate(self%cfnbrow)
    deallocate(self%cffvrow)
    deallocate(self%cffdrow)
    deallocate(self%cflvrow)
    deallocate(self%cfldrow)
    deallocate(self%cflhrow)
    deallocate(self%cbrnrow)
    deallocate(self%cfrhrow)
    deallocate(self%cfhtrow)
    deallocate(self%cflfrow)
    deallocate(self%cfrdrow)
    deallocate(self%cfrgrow)
    deallocate(self%cfrmrow)
    deallocate(self%cvglrow)
    deallocate(self%cvgsrow)
    deallocate(self%cvgrrow)
    deallocate(self%cfnlrow)
    deallocate(self%cfnsrow)
    deallocate(self%cfnrrow)
    deallocate(self%ch4hrow)
    deallocate(self%ch4nrow)
    deallocate(self%wfrarow)
    deallocate(self%cw1drow)
    deallocate(self%cw2drow)
    deallocate(self%fcolrow)
    deallocate(self%curfrow)

  !     additional ctem related cmip6 output

    deallocate(self%brfrrow)
    deallocate(self%c3crrow)
    deallocate(self%c4crrow)
    deallocate(self%crpfrow)
    deallocate(self%c3grrow)
    deallocate(self%c4grrow)
    deallocate(self%grsfrow)
    deallocate(self%bdtfrow)
    deallocate(self%betfrow)
    deallocate(self%ndtfrow)
    deallocate(self%netfrow)
    deallocate(self%treerow)
    deallocate(self%vegfrow)
    deallocate(self%c3pfrow)
    deallocate(self%c4pfrow)
    deallocate(self%clndrow)

  !
  ! instantaneous output (used for subdaily output)
  !
        deallocate(self%cfgprol )
        deallocate(self%cfrvrol )
        deallocate(self%cfrhrol )
        deallocate(self%cfrdrol )

  endif
  !
  if ( options%explvol ) then
    deallocate(self%vtaurow)
    deallocate(self%vtaurol)
    deallocate(self%sw_ext_sa_row)
    deallocate(self%sw_ext_sa_rol)
    deallocate(self%sw_ssa_sa_row)
    deallocate(self%sw_ssa_sa_rol)
    deallocate(self%sw_g_sa_row)
    deallocate(self%sw_g_sa_rol)
    deallocate(self%lw_ext_sa_row)
    deallocate(self%lw_ext_sa_rol)
    deallocate(self%lw_ssa_sa_row)
    deallocate(self%lw_ssa_sa_rol)
    deallocate(self%lw_g_sa_row)
    deallocate(self%lw_g_sa_rol)
    deallocate(self%w055_ext_sa_row)
    deallocate(self%w055_ext_sa_rol)
    deallocate(self%w055_vtau_sa_row)
    deallocate(self%w055_vtau_sa_rol)
    deallocate(self%w055_ext_gcm_sa_row)
    deallocate(self%w055_ext_gcm_sa_rol)
    deallocate(self%w110_ext_sa_row)
    deallocate(self%w110_ext_sa_rol)
    deallocate(self%w110_vtau_sa_row)
    deallocate(self%w110_vtau_sa_rol)
    deallocate(self%w110_ext_gcm_sa_row)
    deallocate(self%w110_ext_gcm_sa_rol)
    deallocate(self%pressure_sa_row)
    deallocate(self%pressure_sa_rol)
    deallocate(self%troprow)
    deallocate(self%troprol)
  endif
  deallocate(self%spotrow)
  deallocate(self%st01row)
  deallocate(self%st02row)
  deallocate(self%st03row)
  deallocate(self%st04row)
  deallocate(self%st06row)
  deallocate(self%st13row)
  deallocate(self%st14row)
  deallocate(self%st15row)
  deallocate(self%st16row)
  deallocate(self%st17row)
  deallocate(self%suz0row)
  deallocate(self%suz0rol)
  deallocate(self%pdsfrow)
  deallocate(self%pdsfrol)

  if (options%rad_flux_profs) then
  ! note that for vertical profiles
  ! level 1 is the top of atmosphere
  ! level 2 is the top of the model
  ! level ilev+2 is the surface
    deallocate(self%fsaurow )
    deallocate(self%fsadrow )
    deallocate(self%flaurow )
    deallocate(self%fladrow )
    deallocate(self%fscurow )
    deallocate(self%fscdrow )
    deallocate(self%flcurow )
    deallocate(self%flcdrow )
  endif
  deallocate(self%fsaurol )
  deallocate(self%fsadrol )
  deallocate(self%flaurol )
  deallocate(self%fladrol )
  deallocate(self%fscurol )
  deallocate(self%fscdrol )
  deallocate(self%flcurol )
  deallocate(self%flcdrol )

  if ( options%radforce ) then
    deallocate(self%fsaurow_r )
    deallocate(self%fsadrow_r )
    deallocate(self%flaurow_r )
    deallocate(self%fladrow_r )
    deallocate(self%fscurow_r )
    deallocate(self%fscdrow_r )
    deallocate(self%flcurow_r )
    deallocate(self%flcdrow_r )
    deallocate(self%fsaurol_r )
    deallocate(self%fsadrol_r )
    deallocate(self%flaurol_r )
    deallocate(self%fladrol_r )
    deallocate(self%fscurol_r )
    deallocate(self%fscdrol_r )
    deallocate(self%flcurol_r )
    deallocate(self%flcdrol_r )
  !
    deallocate(self%rdtrow_r  )
    deallocate(self%rdtrol_r  )
    deallocate(self%rdtrom_r  )
    deallocate(self%hrsrow_r  )
    deallocate(self%hrlrow_r  )
    deallocate(self%hrscrow_r )
    deallocate(self%hrlcrow_r )

    deallocate(self%fsgrol_r  )
    deallocate(self%csbrol_r  )
    deallocate(self%fssrol_r  )
    deallocate(self%fsscrol_r )
    deallocate(self%clbrol_r  )
    deallocate(self%flgrol_r  )
    deallocate(self%fdlrol_r  )
    deallocate(self%fdlcrol_r )
    deallocate(self%fsrrol_r  )
    deallocate(self%fsrcrol_r )
    deallocate(self%fsorol_r  )
    deallocate(self%olrrol_r  )
    deallocate(self%olrcrol_r )
    deallocate(self%fslorol_r )

    deallocate(self%csbrot_r  )
    deallocate(self%clbrot_r  )
    deallocate(self%fsgrot_r  )
    deallocate(self%flgrot_r  )
    deallocate(self%kthrol    )
  endif
  if ( options%tprhs ) deallocate(self%ttprow )
  if ( options%qprhs ) deallocate(self%qtprow )
  if ( options%uprhs ) deallocate(self%utprow )
  if ( options%vprhs ) deallocate(self%vtprow )
  if ( options%qconsav ) then
    deallocate(self%qaddrow)
    deallocate(self%qtphrow)
    deallocate(self%qtpfrow)
  endif
  if ( options%tprhsc ) then
    deallocate(self%ttpcrow)
    deallocate(self%ttpkrow)
    deallocate(self%ttpmrow)
    deallocate(self%ttpnrow)
    deallocate(self%ttpprow)
    deallocate(self%ttpvrow)
  endif
  if ( options%tprhsc .or. options%radforce) then
    deallocate(self%ttplrow)
    deallocate(self%ttpsrow)
    deallocate(self%ttscrow)
    deallocate(self%ttlcrow)
  endif
  if ( options%qprhsc ) then
    deallocate(self%qtpcrow)
    deallocate(self%qtpmrow)
    deallocate(self%qtpprow)
    deallocate(self%qtpvrow)
  endif
  if ( options%uprhsc ) then
    deallocate(self%utpcrow)
    deallocate(self%utpgrow)
    deallocate(self%utpnrow)
    deallocate(self%utpsrow)
    deallocate(self%utpvrow)
  endif
  if ( options%vprhsc ) then
    deallocate(self%vtpcrow)
    deallocate(self%vtpgrow)
    deallocate(self%vtpnrow)
    deallocate(self%vtpsrow)
    deallocate(self%vtpvrow)
  endif
  if ( options%xconsav ) then
    deallocate(self%xaddrow)
    deallocate(self%xtphrow)
    deallocate(self%xtpfrow)
  endif
  if ( options%xprhs ) deallocate(self%xtprow )
  if ( options%xprhsc ) then
    deallocate(self%xtpcrow)
    deallocate(self%xtpmrow)
    deallocate(self%xtpprow)
    deallocate(self%xtpvrow)
  endif
  if ( options%xtraconv ) then
    deallocate(self%bcdrow )
    deallocate(self%bcsrow )
    deallocate(self%caperow)
    deallocate(self%cdcbrow)
    deallocate(self%cinhrow)
    deallocate(self%cscbrow)
    deallocate(self%dmcrow )
    deallocate(self%dmcdrow)
    deallocate(self%dmcurow)
    deallocate(self%smcrow )
    deallocate(self%tcdrow )
    deallocate(self%tcsrow )
  endif
  if ( options%xtrachem ) then
    deallocate(self%dd4row )
    deallocate(self%dox4row)
    deallocate(self%doxdrow)
    deallocate(self%esdrow )
    deallocate(self%esfsrow)
    deallocate(self%eaisrow)
    deallocate(self%estsrow)
    deallocate(self%efisrow)
    deallocate(self%esfbrow)
    deallocate(self%eaibrow)
    deallocate(self%estbrow)
    deallocate(self%efibrow)
    deallocate(self%esforow)
    deallocate(self%eaiorow)
    deallocate(self%estorow)
    deallocate(self%efiorow)
    deallocate(self%edslrow)
    deallocate(self%edsorow)
    deallocate(self%esvcrow)
    deallocate(self%esverow)
    deallocate(self%noxdrow)
    deallocate(self%wdd4row)
    deallocate(self%wdl4row)
    deallocate(self%wds4row)
    if (.not. options%pla) then
      deallocate(self%dddrow )
      deallocate(self%ddbrow )
      deallocate(self%ddorow )
      deallocate(self%ddsrow )
      deallocate(self%wdldrow)
      deallocate(self%wdlbrow)
      deallocate(self%wdlorow)
      deallocate(self%wdlsrow)
      deallocate(self%wdddrow)
      deallocate(self%wddbrow)
      deallocate(self%wddorow)
      deallocate(self%wddsrow)
      deallocate(self%wdsdrow)
      deallocate(self%wdsbrow)
      deallocate(self%wdsorow)
      deallocate(self%wdssrow)
      deallocate(self%dd6row )
      deallocate(self%phdrow )
      deallocate(self%phlrow )
      deallocate(self%phsrow )
      deallocate(self%sdhprow)
      deallocate(self%sdo3row)
      deallocate(self%slhprow)
      deallocate(self%slo3row)
      deallocate(self%sshprow)
      deallocate(self%sso3row)
      deallocate(self%wdd6row)
      deallocate(self%wdl6row)
      deallocate(self%wds6row)
    endif
  endif
  if (options%pla .and. options%pam) then
    deallocate(self%ssldrow )
    deallocate(self%ressrow )
    deallocate(self%vessrow )
    deallocate(self%dsldrow )
    deallocate(self%redsrow )
    deallocate(self%vedsrow )
    deallocate(self%bcldrow )
    deallocate(self%rebcrow )
    deallocate(self%vebcrow )
    deallocate(self%ocldrow )
    deallocate(self%reocrow )
    deallocate(self%veocrow )
    deallocate(self%amldrow )
    deallocate(self%reamrow )
    deallocate(self%veamrow )
    deallocate(self%fr1row  )
    deallocate(self%fr2row  )
    deallocate(self%zcdnrow )
    deallocate(self%bcicrow )
    deallocate(self%oednrow )
    deallocate(self%oercrow )
    deallocate(self%oidnrow )
    deallocate(self%oircrow )
    deallocate(self%svvbrow )
    deallocate(self%psvvrow )
    deallocate(self%svmbrow )
    deallocate(self%svcbrow )
    deallocate(self%pnvbrow )
    deallocate(self%pnmbrow )
    deallocate(self%pncbrow )
    deallocate(self%psvbrow )
    deallocate(self%psmbrow )
    deallocate(self%pscbrow )
    deallocate(self%qnvbrow )
    deallocate(self%qnmbrow )
    deallocate(self%qncbrow )
    deallocate(self%qsvbrow )
    deallocate(self%qsmbrow )
    deallocate(self%qscbrow )
    deallocate(self%qgvbrow )
    deallocate(self%qgmbrow )
    deallocate(self%qgcbrow )
    deallocate(self%qdvbrow )
    deallocate(self%qdmbrow )
    deallocate(self%qdcbrow )
    deallocate(self%onvbrow )
    deallocate(self%onmbrow )
    deallocate(self%oncbrow )
    deallocate(self%osvbrow )
    deallocate(self%osmbrow )
    deallocate(self%oscbrow )
    deallocate(self%ogvbrow )
    deallocate(self%ogmbrow )
    deallocate(self%ogcbrow )
    deallocate(self%devbrow )
    deallocate(self%pdevrow )
    deallocate(self%dembrow )
    deallocate(self%decbrow )
    deallocate(self%divbrow )
    deallocate(self%pdivrow )
    deallocate(self%dimbrow )
    deallocate(self%dicbrow )
    deallocate(self%revbrow )
    deallocate(self%prevrow )
    deallocate(self%rembrow )
    deallocate(self%recbrow )
    deallocate(self%rivbrow )
    deallocate(self%privrow )
    deallocate(self%rimbrow )
    deallocate(self%ricbrow )
    deallocate(self%sulirow )
    deallocate(self%rsuirow )
    deallocate(self%vsuirow )
    deallocate(self%f1surow )
    deallocate(self%f2surow )
    deallocate(self%bclirow )
    deallocate(self%rbcirow )
    deallocate(self%vbcirow )
    deallocate(self%f1bcrow )
    deallocate(self%f2bcrow )
    deallocate(self%oclirow )
    deallocate(self%rocirow )
    deallocate(self%vocirow )
    deallocate(self%f1ocrow )
    deallocate(self%f2ocrow )
    if ( options%xtrapla1 ) then
      deallocate(self%sncnrow )
      deallocate(self%ssunrow )
      deallocate(self%scndrow )
      deallocate(self%sgsprow )
      deallocate(self%ccnrow  )
      deallocate(self%cc02row )
      deallocate(self%cc04row )
      deallocate(self%cc08row )
      deallocate(self%cc16row )
      deallocate(self%ccnerow )
      deallocate(self%acasrow )
      deallocate(self%acoarow )
      deallocate(self%acbcrow )
      deallocate(self%acssrow )
      deallocate(self%acmdrow )
      deallocate(self%ntrow   )
      deallocate(self%n20row  )
      deallocate(self%n50row  )
      deallocate(self%n100row )
      deallocate(self%n200row )
      deallocate(self%wtrow   )
      deallocate(self%w20row  )
      deallocate(self%w50row  )
      deallocate(self%w100row )
      deallocate(self%w200row )
      deallocate(self%rcrirow )
      deallocate(self%supsrow )
      deallocate(self%henrrow )
      deallocate(self%o3frrow )
      deallocate(self%h2o2frrow)
      deallocate(self%wparrow )
      deallocate(self%pm25row )
      deallocate(self%pm10row )
      deallocate(self%dm25row )
      deallocate(self%dm10row )
      deallocate(self%vncnrow )
      deallocate(self%vasnrow )
      deallocate(self%vscdrow )
      deallocate(self%vgsprow )
      deallocate(self%voaerow )
      deallocate(self%vbcerow )
      deallocate(self%vaserow )
      deallocate(self%vmderow )
      deallocate(self%vsserow )
      deallocate(self%voawrow )
      deallocate(self%vbcwrow )
      deallocate(self%vaswrow )
      deallocate(self%vmdwrow )
      deallocate(self%vsswrow )
      deallocate(self%voadrow )
      deallocate(self%vbcdrow )
      deallocate(self%vasdrow )
      deallocate(self%vmddrow )
      deallocate(self%vssdrow )
      deallocate(self%voagrow )
      deallocate(self%vbcgrow )
      deallocate(self%vasgrow )
      deallocate(self%vmdgrow )
      deallocate(self%vssgrow )
      deallocate(self%voacrow )
      deallocate(self%vbccrow )
      deallocate(self%vascrow )
      deallocate(self%vmdcrow )
      deallocate(self%vsscrow )
      deallocate(self%vasirow )
      deallocate(self%vas1row )
      deallocate(self%vas2row )
      deallocate(self%vas3row )
      deallocate(self%vccnrow )
      deallocate(self%vcnerow )
    endif
    if ( options%xtrapla2 ) then
      deallocate(self%cornrow )
      deallocate(self%cormrow )
      deallocate(self%rsn1row )
      deallocate(self%rsm1row )
      deallocate(self%rsn2row )
      deallocate(self%rsm2row )
      deallocate(self%rsn3row )
      deallocate(self%rsm3row )
      deallocate(self%sdnurow )
      deallocate(self%sdmarow )
      deallocate(self%sdacrow )
      deallocate(self%sdcorow )
      deallocate(self%sssnrow )
      deallocate(self%smdnrow )
      deallocate(self%sianrow )
      deallocate(self%sssmrow )
      deallocate(self%smdmrow )
      deallocate(self%sewmrow )
      deallocate(self%ssumrow )
      deallocate(self%socmrow )
      deallocate(self%sbcmrow )
      deallocate(self%siwmrow )
      deallocate(self%sdvlrow )
      deallocate(self%vrn1row )
      deallocate(self%vrm1row )
      deallocate(self%vrn2row )
      deallocate(self%vrm2row )
      deallocate(self%vrn3row )
      deallocate(self%vrm3row )
      deallocate(self%defarow)
      deallocate(self%defcrow)
      deallocate(self%dmacrow)
      deallocate(self%dmcorow)
      deallocate(self%dnacrow)
      deallocate(self%dncorow)
      deallocate(self%defxrow)
      deallocate(self%defnrow)
      deallocate(self%tnssrow)
      deallocate(self%tnmdrow)
      deallocate(self%tniarow)
      deallocate(self%tmssrow)
      deallocate(self%tmmdrow)
      deallocate(self%tmocrow)
      deallocate(self%tmbcrow)
      deallocate(self%tmsprow)
      deallocate(self%snssrow)
      deallocate(self%snmdrow)
      deallocate(self%sniarow)
      deallocate(self%smssrow)
      deallocate(self%smmdrow)
      deallocate(self%smocrow)
      deallocate(self%smbcrow)
      deallocate(self%smsprow)
      deallocate(self%siwhrow)
      deallocate(self%sewhrow)
    endif
  endif
  if ( options%xtrals ) then
    deallocate(self%aggrow )
    deallocate(self%autrow )
    deallocate(self%cndrow )
    deallocate(self%deprow )
    deallocate(self%evprow )
    deallocate(self%frhrow )
    deallocate(self%frkrow )
    deallocate(self%frsrow )
    deallocate(self%mltirow)
    deallocate(self%mltsrow)
    deallocate(self%raclrow)
    deallocate(self%rainrow)
    deallocate(self%sacirow)
    deallocate(self%saclrow)
    deallocate(self%snowrow)
    deallocate(self%subrow )
    deallocate(self%sedirow )
    deallocate(self%rliqrow)
    deallocate(self%ricerow)
    deallocate(self%rlncrow)
    deallocate(self%cliqrow)
    deallocate(self%cicerow)
    deallocate(self%rliqrol)
    deallocate(self%ricerol)
    deallocate(self%rlncrol)
    deallocate(self%cliqrol)
    deallocate(self%cicerol)
  !
    deallocate(self%vaggrow)
    deallocate(self%vautrow)
    deallocate(self%vcndrow)
    deallocate(self%vdeprow)
    deallocate(self%vevprow)
    deallocate(self%vfrhrow)
    deallocate(self%vfrkrow)
    deallocate(self%vfrsrow)
    deallocate(self%vmlirow)
    deallocate(self%vmlsrow)
    deallocate(self%vrclrow)
    deallocate(self%vscirow)
    deallocate(self%vsclrow)
    deallocate(self%vsubrow)
    deallocate(self%vsedirow)
    deallocate(self%reliqrow)
    deallocate(self%reicerow)
    deallocate(self%cldliqrow)
    deallocate(self%cldicerow)
    deallocate(self%ctlncrow)
    deallocate(self%cllncrow)
    deallocate(self%reliqrol)
    deallocate(self%reicerol)
    deallocate(self%cldliqrol)
    deallocate(self%cldicerol)
    deallocate(self%ctlncrol)
    deallocate(self%cllncrol)

  endif
  if (options%aodpth) then
  !
    deallocate(self%exb1row)
    deallocate(self%exb2row)
    deallocate(self%exb3row)
    deallocate(self%exb4row)
    deallocate(self%exb5row)
    deallocate(self%exbtrow)
    deallocate(self%odb1row)
    deallocate(self%odb2row)
    deallocate(self%odb3row)
    deallocate(self%odb4row)
    deallocate(self%odb5row)
    deallocate(self%odbtrow)
    deallocate(self%odbvrow)
    deallocate(self%ofb1row)
    deallocate(self%ofb2row)
    deallocate(self%ofb3row)
    deallocate(self%ofb4row)
    deallocate(self%ofb5row)
    deallocate(self%ofbtrow)
    deallocate(self%abb1row)
    deallocate(self%abb2row)
    deallocate(self%abb3row)
    deallocate(self%abb4row)
    deallocate(self%abb5row)
    deallocate(self%abbtrow)
  !
    deallocate(self%exb1rol)
    deallocate(self%exb2rol)
    deallocate(self%exb3rol)
    deallocate(self%exb4rol)
    deallocate(self%exb5rol)
    deallocate(self%exbtrol)
    deallocate(self%odb1rol)
    deallocate(self%odb2rol)
    deallocate(self%odb3rol)
    deallocate(self%odb4rol)
    deallocate(self%odb5rol)
    deallocate(self%odbtrol)
    deallocate(self%odbvrol)
    deallocate(self%ofb1rol)
    deallocate(self%ofb2rol)
    deallocate(self%ofb3rol)
    deallocate(self%ofb4rol)
    deallocate(self%ofb5rol)
    deallocate(self%ofbtrol)
    deallocate(self%abb1rol)
    deallocate(self%abb2rol)
    deallocate(self%abb3rol)
    deallocate(self%abb4rol)
    deallocate(self%abb5rol)
    deallocate(self%abbtrol)
  !
    deallocate(self%exs1row)
    deallocate(self%exs2row)
    deallocate(self%exs3row)
    deallocate(self%exs4row)
    deallocate(self%exs5row)
    deallocate(self%exstrow)
    deallocate(self%ods1row)
    deallocate(self%ods2row)
    deallocate(self%ods3row)
    deallocate(self%ods4row)
    deallocate(self%ods5row)
    deallocate(self%odstrow)
    deallocate(self%odsvrow)
    deallocate(self%ofs1row)
    deallocate(self%ofs2row)
    deallocate(self%ofs3row)
    deallocate(self%ofs4row)
    deallocate(self%ofs5row)
    deallocate(self%ofstrow)
    deallocate(self%abs1row)
    deallocate(self%abs2row)
    deallocate(self%abs3row)
    deallocate(self%abs4row)
    deallocate(self%abs5row)
    deallocate(self%abstrow)
  !
    deallocate(self%exs1rol)
    deallocate(self%exs2rol)
    deallocate(self%exs3rol)
    deallocate(self%exs4rol)
    deallocate(self%exs5rol)
    deallocate(self%exstrol)
    deallocate(self%ods1rol)
    deallocate(self%ods2rol)
    deallocate(self%ods3rol)
    deallocate(self%ods4rol)
    deallocate(self%ods5rol)
    deallocate(self%odstrol)
    deallocate(self%odsvrol)
    deallocate(self%ofs1rol)
    deallocate(self%ofs2rol)
    deallocate(self%ofs3rol)
    deallocate(self%ofs4rol)
    deallocate(self%ofs5rol)
    deallocate(self%ofstrol)
    deallocate(self%abs1rol)
    deallocate(self%abs2rol)
    deallocate(self%abs3rol)
    deallocate(self%abs4rol)
    deallocate(self%abs5rol)
    deallocate(self%abstrol)
  !
  endif
  if ( options%use_cosp ) then
  ! cosp input
    deallocate(self%rmixrow)
    deallocate(self%smixrow)
    deallocate(self%rrefrow)
    deallocate(self%srefrow)
  endif
  if ( options%xtradust ) then
    deallocate(self%duwdrow)
    deallocate(self%dustrow)
    deallocate(self%duthrow)
    deallocate(self%usmkrow)
    deallocate(self%fallrow)
    deallocate(self%fa10row)
    deallocate(self%fa2row)
    deallocate(self%fa1row)
    deallocate(self%gustrow)
    deallocate(self%zspdrow)
    deallocate(self%vgfrrow)
    deallocate(self%smfrrow)
  endif
  if ( options%x01 ) deallocate(self%x01row )
  if ( options%x02 ) deallocate(self%x02row )
  if ( options%x03 ) deallocate(self%x03row )
  if ( options%x04 ) deallocate(self%x04row )
  if ( options%x05 ) deallocate(self%x05row )
  if ( options%x06 ) deallocate(self%x06row )
  if ( options%x07 ) deallocate(self%x07row )
  if ( options%x08 ) deallocate(self%x08row )
  if ( options%x09 ) deallocate(self%x09row )

#endif ! DYNAMIC_ALLOCATION
end subroutine finalize

end module phys_mpi_mod
! FILE HISTORY
!     * Mar 16/2019 - J. Cole     - Add  3-hour 2D fields (CF3hr,E3hr)
!     * Nov 29/2018 - J. Cole     - Add/adjust tendencies
!     * Nov 02/2018 - J. Cole     - Add radiative flux profiles
!     * Nov 03/2018 - M.Lazare.   - Added GSNO and FNLA.
!     *                           - Added 3HR save fields.
!     * Oct 01/2018 - S.Kharin.   - Add XTVIROS for sampled burdens.
!     * Aug 23/2018 - Vivek Arora - Remove PFHC and PEXF
!     * Aug 21/2018 - M.Lazare.     Remove {ALSW,ALLW}.
!     * Aug 14/2018 - M.Lazare.     Remove MASKROW,GTROL.
!     * Aug 14/2018 - M.Lazare.     Remove {GTM,SICP,SICM,SICNP,SICM}.
!     * Aug 01/2018 - M.Lazare.     Remove {OBEG,OBWG,RES,GC}.
!     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
!     *                           - Removed non-transient aerosol emission cpp blocks.
!     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to
!     *                             PAL/ROL.
!     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
!     *                             PAL/ROL.
!     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
!     * Feb 06/2018 - M.Lazare.    - Add {FTOX,FTOY} and {TDOX,TDOY}. Also PHIEROW.
!     * Nov 01/2017 - J. Cole.     - Add arrays to support CMIP6 stratospheric
!     *                              aerosols.
!     * Aug 10/2017 - M.Lazare.    - Add FNROT.
!     *                            - FLAK->{FLKR,FLKU}.
!     *                            - LICN->GICN.
!     *                            - Add lakes arrays.
!     *                            - WSNOROT dimension changed from
!     *                              to IM to support use over
!     *                              sea/lake ice.
!     * Aug 07/2017 - M.Lazare.    - Initial Git verison.
!     * Mar 26/2015 - M.Lazare.    Final version for gcm18:
!     *                            - Unused {CSTROL,CLTROL} removed.
!     *                            - Add (for NEMO/CICE support):
!     *                              HSEAROL,RAINSROL,SNOWSROL
!     *                              OBEGROL,OBWGROL,BEGOROL,BWGOROL,
!     *                              BEGIROL,HFLIROL,
!     *                              HSEAROL,RAINSROL,SNOWSROL.
!     *                            - Remove: FTILROW.
!     *                            - Add (for harmonization of field
!     *                              capacity and wilting point between
!     *                              CTEM and CLASS): THLWROT.
!     *                            - Add (for soil colour index look-up
!     *                              for land surface albedo):
!     *                              ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
!     *                              SOCIROT.
!     *                            - Add (for fractional land/water/ice):
!     *                              SALBROT,CSALROT,EMISROW,EMISROT,
!     *                              WRKAROL,WRKBROL,SNOROWO.
!     *                            - Add (for PLA):
!     *                              PSVVROW,PDEVROW,PDIVROW,PREVROW,PRIVROW.
!     * Feb 04/2014 - M.Lazare.    Interim version for gcm18:
!     *                            - NTLD_DIM_ used instead of IM for land-only
!     *                              mosaic fields.
!     *                            - FLAKROW,FLNDROW,GTROT,LICNROW added.
!     * Nov 19/2013 - M.Lazare.    Cosmetic: Remove {GFLX,GA,HBL,ILMO,PET,UE,
!     *                                      WTAB,ROFS,ROFB) "ROT" arrays.
!     * Jul 10/2013 - M.Lazare/    Previous version compak11 for gcm17:
!     *               K.Vonsalzen/ - FSF added as prognostic field
!     *               J.Cole/        rather than residual.
!     *                            - Extra diagnostic microphysics
!     *                              fields added:
!     *                              {SEDI,RLIQ,RICE,RLNC,CLIQ,CICE,
!     *                               VSEDI,RELIQ,REICE,CLDLIQ,CLDICE,CTLNC,CLLNC}.
!     *                            - New emission fields:
!     *                              {SBIO,SSHI,OBIO,OSHI,BBIO,BSHI} and
!     *                              required altitude field ALTI.
!     *                            - Many new aerosol diagnostic fields
!     *                              for PAM, including those for cpp options:
!     *                              "pfrc", "xtrapla1" and "xtrapla2".
!     *                            - The following fields were removed
!     *                              from the "aodpth" cpp option:
!     *                              {SAB1,SAB2,SAB3,SAB4,SAB5,SABT} and
!     *                              {SAS1,SAS2,SAS3,SAS4,SAS5,SAST},
!     *                              (both PAK and PAL).
!     *                            - Due to the implementation of the mosaic
!     *                              for CLASS_v3.6, prognostic fields
!     *                              were changed from PAK/ROW to PAT/ROT,
!     *                              with an extra "IM" dimension (for
!     *                              the number of mosaic tiles).
!     *                            - The instantaneous band-mean values for
!     *                              solar fields are now prognostic
!     *                              as well:{FSDB,FSFB,CSDB,CSFB,FSSB,FSSCB}.
!     *                            - Removed "histemi" fields.
!     * NB: The following are intermediate revisions to frozen gcm16 code
!     *     (upwardly compatible) to support the new CLASS version in development:
!     * Oct 19/2011 - M.Lazare.    - Add THR,THM,BI,PSIS,GRKS,THRA,HCPS,TCS,THFC,
!     *                              PSIW,ALGD,ALGW,ZBTW,ISND,IGDR.
!     * Oct 07/2011 - M.Lazare.    - Add GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
!     * Jul 13/2011 - E.Chan.      - For selected variables, add new tile
!     *                              versions (ROT) or convert from ROW to ROT.
!     *                            - Add TPND, ZPND, TAV, QAV, WSNO, TSFS.
!     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION COMROW10 FOR GCM16:
!     *               K.VONSALZEN/ - MODIFY FIELDS TO SUPPORT A NEWER
!     *               J.COLE/        VERSION OF COSP WHICH INCLUDES
!     *               Y.PENG.        THE MODIS, MISR AND CERES AND
!     *                              SAVE THE APPROPRIATE OUTPUT.
!     *                            - REMOVE {FSA,FLA,FSTC,FLTC} AND
!     *                              REPLACE BY {FSR,OLR,FSRC,OLRC}.
!     *                            - NEW CONDITIONAL DIAGNOSTIC OUTPUT
!     *                              UNDER CONTROL OF "XTRADUST" AND
!     *                              "AODPTH".
!     *                            - ADDITIONAL MAM RADIATION OUTPUT
!     *                              FIELDS {FSAN,FLAN}.
!     *                            - ADDITIONAL CORRELATED-K OUTPUT
!     *                              FIELDS: "FLG", "FDLC" AND "FLAM".
!     *                            - "FLGROL_R" IS ACTUAL CALCULATED
!     *                              RADIATIVE FORCING TERM INSTEAD
!     *                              OF "FDLROL_R-SIGMA*T**4".
!     *                            - INCLUDE "ISEED" FOR RANDOM NUMBER
!     *                              GENERATOR SEED NOW CALCULATED
!     *                              IN MODEL DRIVER INSTEAD OF PHYSICS.
!     * MAY 02/2010 - M.LAZARE/    PREVIOUS VERSION COMROW9I FOR GCM15I:
!     *               K.VONSALZEN/ - ADD FSOPAL/FSOROL ("FSOL").
!     *               J.COLE.      - ADD FIELDS {RMIX,SMIX,RREF,SREF}
!     *                              FOR COSP INPUT, MANY FIELDS FOR
!     *                              COSP OUTPUT (WITH DIFFERENT OPTIONS)
!     *                              AND REMOVE PREVIOUS DIRECT ISCCP
!     *                              FIELDS.
!     *                            - ADD NEW DIAGNOSTIC FIELDS:
!     *                              SWA (PAK/ROW AND PAL/ROL),SWX,SWXU,
!     *                              SWXV,SRH,SRHN,SRHX,FSDC,FSSC,FDLC
!     *                              AND REMOVE: SWMX.
!     *                            - FOR CONVECTION, ADD: DMCD,DMCU AND
!     *                              REMOVE: ACMT,DCMT,SCMT,PCPS,CLDS,
!     *                              LHRD,LHRS,SHRD,SHRS.
!     *                            - ADD FIELDS FOR CTEM UNDER CONTROL
!     *                              OF NEW CPP DIRECTIVE: "COUPLER_CTEM".
!     *                            - ADD NEW FIELDS FOR COUPLER: OFSG,
!     *                              PHIS,PMSL,XSRF.
!     *                            - PREVIOUS UPDATE DIRECIVE "HISTEMI"
!     *                              CONVERTED TO CPP:
!     *                              "TRANSIENT_AEROSOL_EMISSIONS" WITH
!     *                              FURTHER CHOICE OF CPP DIRECTIVES
!     *                              "HISTEMI" FOR HISTORICAL OR
!     *                              "EMISTS" FOR FUTURE EMISSIONS.
!     *                              THE "HISTEMI" FIELDS ARE THE
!     *                              SAME AS PREVIOUSLY. FOR "EMISTS",
!     *                              THE FOLLOWING ARE ADDED (BOTH PAK/ROW
!     *                              AND PAL/ROL SINCE INTERPOLATED):
!     *                              SAIR,SSFC,SSTK,SFIR,OAIR,OSFC,OSTK,OFIR,
!     *                              BAIR,BSFC,BSTK,BFIR. THE FIRST LETTER
!     *                              INDICATES THE SPECIES ("B" FOR BLACK
!     *                              CARBON, "O" FOR ORGANIC CARBON AND
!     *                              "S" FOR SULFUR), WHILE FOR EACH OF
!     *                              THESE, THERE ARE "AIR" FOR AIRCRAFT,
!     *                              "SFC" FOR SURFACE, "STK" FOR STACK
!     *                              AND "FIR" FOR FIRE, EACH HAVING
!     *                              DIFFERENT EMISSION HEIGHTS.
!     *                            - FOR THE CHEMISTRY, THE FOLLOWING
!     *                              FIELDS HAVE BEEN ADDED:
!     *                              DDD,DDB,DDO,DDS,WDLD,WDLB,WDLO,WDLS,
!     *                              WDDD,WDDB,WDDO,WDDS,WDSD,WDSB,WDSO,
!     *                              WDSS,ESD,ESFS,EAIS,ESTS,EFIS,ESFB,
!     *                              EAIB,ESTB,EFIB,ESFO,EAIO,ESTO,EFIO
!     *                              AND THE FOLLOWING HAVE BEEN REMOVED:
!     *                              ASFS,ASHP,ASO3,AWDS,DAFX,DCFX,DDA,DDC,
!     *                              ESBT,ESFF,EOFF,EBFF,EOBB,EBBB,ESWF,
!     *                              SFD,SFS,WDDA,WDDC,WDLA,WDLC,WDSA,WDSC,
!     *                              CDPH,CLPH,CSPH.
!     *                            - FAIRPAK/FAIRROW AND FAIRPAL/FAIRROL
!     *                              ADDED FOR AIRCRAFT EMISSIONS
!     *                            - O3CPAK/O3CROW AND O3CPAL/O3CROL
!     *                              ADDED FOR CHEMICAL OZONE INTERPOLATION.
!     *                            - UPDATE DIRECTIVES TURNED INTO
!     *                              CPP DIRECTIVES.
!     * FEB 20/2009 - M.LAZARE.    PREVIOUS VERSION COMROW9H FOR GCM15H:
!     *                            - ADD NEW FIELDS FOR EMISSIONS: EOFF,
!     *                              EBFF,EOBB,EBBB.
!     *                            - ADD NEW FIELDS FOR DIAGNOSTICS OF
!     *                              CONSERVATION: QTPT,XTPT.
!     *                            - ADD NEW FIELD FOR CHEMISTRY: SFRC.
!     *                            - ADD NEW DIAGNOSTIC CLOUD FIELDS
!     *                              (USING OPTICAL DEPTH CUTOFF):
!     *                              CLDO (BOTH PAK AND PAL).
!     *                            - REORGANIZE EMISSION FORCING FIELDS
!     *                              DEPENDANT WHETHER ARE UNDER
!     *                              HISTORICAL EMISSIONS (%DF HISTEMI)
!     *                              OR NOT.
!     *                            - ADD FIELDS FOR EXPLOSIVE VOLCANOES:
!     *                              VTAU AND TROP UNDER CONTROL OF
!     *                              "%DF EXPLVOL". EACH HAVE BOTH PAK
!     *                              AND PAL.
!     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION COMROW9G FOR GCM15G:
!     *               M.LAZARE/    -  ADD NEW RADIATIVE FORCING ARRAYS
!     *               K.VONSALZEN/    (UNDER CONTROL OF "%DF RADFORCE").
!     *               X.MA.        - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
!     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
!     *                              TDEM->EDSO (UNDER CONTROL OF
!     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
!     *                              AND INSTANTANEOUS CLWT,CIDT.
!     *                            - New AEROCOM forcing fields:
!     *                              EBWA,EOWA,ESWA,EOST (each with accumulated
!     *                              and target),ESCV,EHCV,ESEV,EHEV,
!     *                              EBBT,EOBT,EBFT,EOFT,ESDT,ESIT,ESST,
!     *                              ESOT,ESPT,ESRT.
!     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,EBC,
!     *                              EOC,EOCF,ESO2,EVOL,HVOL.
!     * Jan 11/2007 - M.Lazare/    Previous version row9f for gcm15f:
!     *               J.Cole.      - Add isccp simulator fields from
!     *                              Jason.
!     *                            - Two extra new fields ("dmc" and "smc")
!     *                              under control of "%if def,xtraconv".
!     *                            - Remove "buoy" (now in physicff).
!===================================================================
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

