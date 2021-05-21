! #include "cppdef_config.h"
#include "memory_macros.h"
!> Contains 'common row' arrays and sizes
module phys_mpi_mod

implicit none; private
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
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsaurow  ! Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsadrow  ! Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flaurow  ! Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fladrow  ! Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscurow  ! Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscdrow  ! Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcurow  ! Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcdrow  ! Downward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsaurol  ! Upward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fsadrol  ! Downward all-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flaurol  ! Upward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fladrol  ! Downward all-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscurol  ! Upward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  fscdrol  ! Downward clear-sky shortwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcurol  ! Upward clear-sky longwave flux profile
  real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_PLUS_TWO) ::  flcdrol  ! Downward clear-sky longwave flux profile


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

  type(phys_mpi_config_type), pointer :: config => NULL()
  type(phys_mpi_dims_type), pointer   :: dims   => NULL()

  contains

  procedure :: initialize => initialize_phys_mpi
  procedure :: allocate

end type phys_mpi_type

!> Contains various runtime configurable parameters associated with phys_mpi
type, public :: phys_mpi_config_type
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

  procedure, private :: initialize => initialize_phys_mpi_config
end type phys_mpi_config_type

!> Contains various dimensions associated with arrays in phys_mpi. Default values should NOT be set here
type, public :: phys_mpi_dims_type
  integer :: nrfp
  integer :: ilev
  integer :: ilg
  integer :: ilgz
  integer :: im
  integer :: nrmfld
  integer :: levsa
  integer :: nbs
  integer :: ntrac
  integer :: ntld
  integer :: ictem
  integer :: ican
  integer :: ignd
  integer :: isaintt
  integer :: kextt
  integer :: isdust
  integer :: isdiag
  integer :: isdnum
  integer :: kintt
  integer :: levox
  integer :: levoz
  integer :: levozc
  integer :: levwf
  integer :: levair
  integer :: nlklm
  integer :: nbl

  contains

  procedure, private :: initialize => initialize_phys_mpi_dims
end type phys_mpi_dims_type

type(phys_mpi_type), public, target, save :: phys_mpi
!$OMP THREADPRIVATE(phys_mpi)

contains

!> Read in dimensions associated with all arrays in phys_mpi
subroutine initialize_phys_mpi_dims( self, nml_unit )
  class(phys_mpi_dims_type), intent(inout) :: self     !< phys_mpi_dims type to be initialized
  integer,                   intent(in)    :: nml_unit !< File unit of an already opened namelist

  ! Local variables that MAY be readin by a namelist otherwise these are the default values
  integer :: nrfp
  integer :: ilev
  integer :: ilg
  integer :: ilgz
  integer :: im
  integer :: nrmfld
  integer :: levsa
  integer :: nbs
  integer :: ntrac
  integer :: ntld
  integer :: ictem
  integer :: ican
  integer :: ignd
  integer :: isaintt
  integer :: kextt
  integer :: isdust
  integer :: isdiag
  integer :: isdnum
  integer :: kintt
  integer :: levoz
  integer :: levozc
  integer :: levwf
  integer :: levair
  integer :: nlklm
  integer :: nbl

  namelist /phys_mpi_dims/ nrfp, ilev, ilg, ilgz, im, nrmfld, levsa, nbs, ntrac, ntld, ictem, ican, ignd, isaintt, &
                        kextt, isdust, isdiag, isdnum, kintt, ilev, levoz, levozc, levwf, levair, nlklm, nbl

  rewind(nml_unit)
  read(nml_unit, phys_mpi_dims)

  self%nrfp    = nrfp
  self%ilev    = ilev
  self%ilg     = ilg
  self%ilgz    = ilgz
  self%im      = im
  self%nrmfld  = nrmfld
  self%levsa   = levsa
  self%nbs     = nbs
  self%ntrac   = ntrac
  self%ntld    = ntld
  self%ictem   = ictem
  self%ican    = ican
  self%ignd    = ignd
  self%isaintt = isaintt
  self%kextt   = kextt
  self%isdust  = isdust
  self%isdiag  = isdiag
  self%isdnum  = isdnum
  self%kintt   = kintt
  self%ilev   = ilev
  self%levoz   = levoz
  self%levozc  = levozc
  self%levwf   = levwf
  self%levair  = levair
  self%nlklm   = nlklm
  self%nbl     = nbl

end subroutine initialize_phys_mpi_dims

!> Set runtime configurable parameters affecting phys_mpi
subroutine initialize_phys_mpi_config( self, nml_unit )
  class(phys_mpi_config_type), intent(inout) :: self !< Contains all configurable parameters affecting phys_mpi
  integer,                     intent(in   ) :: nml_unit !< Handle to the namelist file

  !> Namelist parameters that may be read in here. These are the default values corresponding to piControl
  logical :: flake = .false.
  logical :: cslm = .true.
  logical :: transient_aerosol_emissions = .true.
  logical :: emists = .true.
  logical :: agcm_ctem = .true.
  logical :: explvol = .true.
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
  logical :: xtraconv = .true.
  logical :: xtrachem = .true.
  logical :: xtrapla1 = .false.
  logical :: xtrapla2 = .false.
  logical :: xtrals = .false.
  logical :: aodpth = .true.
  logical :: use_cosp = .false.
  logical :: xtradust = .true.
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

  namelist / phys_mpi_config /flake, cslm, cslm, flake, transient_aerosol_emissions, emists, agcm_ctem, explvol, &
                          radforce, tprhs, qprhs, uprhs, vprhs, qconsav, tprhsc, qprhsc, uprhsc, vprhsc, xconsav, &
                          xprhs, xprhsc, xtraconv, xtrachem, xtrapla1, xtrapla2, xtrals, aodpth, use_cosp, &
                          xtradust, x01, x02, x03, x04, x05, x06, x07, x08, x09, pla, pam, pfrc, rad_flux_profs


  rewind(nml_unit)
  read(nml_unit,nml=phys_mpi_config)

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
end subroutine initialize_phys_mpi_config

!> Main initializer for a new instance of phys_mpi
subroutine initialize_phys_mpi(self, nml_unit)
  class(phys_mpi_type), intent(inout) :: self !< The instance of phys_mpi to be initialized
  integer,              intent(in   ) :: nml_unit !< File containing phys_mpi related namelists

  ! Read in runtime configurable parameters
  allocate(self%config)
  call self%config%initialize(nml_unit)

  ! Read in dimensions of various arrays in phys_mpi
  allocate(self%dims)
  call self%dims%initialize(nml_unit)

  ! Allocate all arrays
  call self%allocate()

end subroutine initialize_phys_mpi

!> Allocates all of the arrays based on previously read in configurable parameters and dimensions
subroutine allocate( self )
  class(phys_mpi_type), intent(inout) :: self !< The phys_mpi type to be all allocated

  type(phys_mpi_dims_type), pointer :: dims
  integer :: nrfp, ilev, ilg, ilgz, im, nrmfld, levsa, nbs, ntrac, ntld, ictem, ican, ignd, isaintt, kextt, isdust, &
             isdiag, isdnum, kintt, levoz, levozc, levwf, levair, nlklm, nbl, levox
  dims => self%dims

  nrfp = dims%nrfp; ilev = dims%ilev; ilg  = dims%ilg; ilgz = dims%ilgz; im = dims%im;
  nrmfld = dims%nrmfld; levsa  = dims%levsa; nbs = dims%nbs; ntrac = dims%ntrac; ntld = dims%ntld; ictem = dims%ictem;
  ican = dims%ican; ignd = dims%ignd; isaintt = dims%isaintt; kextt = dims%kextt; isdust = dims%isdust;
  isdiag = dims%isdiag; isdnum = dims%isdnum; kintt = dims%kintt; ilev = dims%ilev; levoz = dims%levoz;
  levozc = dims%levozc; levwf = dims%levwf; levair = dims%levair; nlklm = dims%nlklm; nbl = dims%nbl; levox = dims%levox

#ifdef DYNAMIC_ALLOCATION
  ALLOC_( self%almcrow (ilg,ilev))
  ALLOC_( self%almxrow (ilg,ilev))
  ALLOC_( self%cicrow  (ilg,ilev))
  ALLOC_( self%clcvrow (ilg,ilev))
  ALLOC_( self%cldrow  (ilg,ilev))
  ALLOC_( self%clwrow  (ilg,ilev))
  ALLOC_( self%csalrol (ilg,nbs))
  ALLOC_( self%csalrot (ilg,im,nbs))
  ALLOC_( self%cvarrow (ilg,ilev))
  ALLOC_( self%cvmcrow (ilg,ilev))
  ALLOC_( self%cvsgrow (ilg,ilev))
  ALLOC_( self%h2o2rol (ilg,levox))
  ALLOC_( self%h2o2row (ilg,levox))
  ALLOC_( self%hno3rol (ilg,levox))
  ALLOC_( self%hno3row (ilg,levox))
  ALLOC_( self%hrlrow  (ilg,ilev))
  ALLOC_( self%hrsrow  (ilg,ilev))
  ALLOC_( self%hrlcrow (ilg,ilev))
  ALLOC_( self%hrscrow (ilg,ilev))
  ALLOC_( self%nh3rol  (ilg,levox))
  ALLOC_( self%nh3row  (ilg,levox))
  ALLOC_( self%nh4rol  (ilg,levox))
  ALLOC_( self%nh4row  (ilg,levox))
  ALLOC_( self%no3rol  (ilg,levox))
  ALLOC_( self%no3row  (ilg,levox))
  ALLOC_( self%o3rol   (ilg,levox))
  ALLOC_( self%o3row   (ilg,levox))
  ALLOC_( self%o3crol  (ilg,levozc))
  ALLOC_( self%o3crow  (ilg,levozc))
  ALLOC_( self%ohrol   (ilg,levox))
  ALLOC_( self%ohrow   (ilg,levox))
  ALLOC_( self%ometrow (ilg,ilev))
  ALLOC_( self%ozrol   (ilg,levoz))
  ALLOC_( self%ozrow   (ilg,levoz))
  ALLOC_( self%qwf0rol (ilg,ilev))
  ALLOC_( self%qwfmrol (ilg,ilev))
  ALLOC_( self%rhrow   (ilg,ilev))
  ALLOC_( self%salbrol (ilg,nbs))
  ALLOC_( self%salbrot (ilg,im,nbs))
  ALLOC_( self%scdnrow (ilg,ilev))
  ALLOC_( self%sclfrow (ilg,ilev))
  ALLOC_( self%slwcrow (ilg,ilev))
  ALLOC_( self%tacnrow (ilg,ilev))
  ALLOC_( self%tbndrol (ilg,ilev))
  ALLOC_( self%tbndrow (ilg,ilev))
  ALLOC_( self%ea55rol (ilg,ilev))
  ALLOC_( self%ea55row (ilg,ilev))
  ALLOC_( self%wrkarol (ilg,nbs))
  ALLOC_( self%wrkbrol (ilg,nbs))
  ALLOC_( self%zdetrow (ilg,ilev))
  ALLOC_( self%sfrcrol (ilg,ilev,ntrac))
  ALLOC_( self%altirow (ilg,ilev))
  ALLOC_( self%ftoxrow (ilg,ilev))
  ALLOC_( self%ftoyrow (ilg,ilev))
  ALLOC_( self%tdoxrow (ilg,ilev))
  ALLOC_( self%tdoyrow (ilg,ilev))

  ALLOC_(self%ftnerow(ilg,ilev))
  ALLOC_(self%ftnwrow(ilg,ilev))
  ALLOC_(self%ftnyrow(ilg,ilev))
  ALLOC_(self%tdnxrow(ilg,ilev))
  ALLOC_(self%tdnyrow(ilg,ilev))
  ALLOC_(self%rhogrow(ilg,ilev))

  ALLOC_( self%phierow(ilg))
  ALLOC_( self%alphrow (ilg))
  ALLOC_( self%begirol (ilg))
  ALLOC_( self%begkrol (ilg))
  ALLOC_( self%beglrol (ilg))
  ALLOC_( self%begorol (ilg))
  ALLOC_( self%begrol  (ilg))
  ALLOC_( self%bwgirol (ilg))
  ALLOC_( self%bwgkrol (ilg))
  ALLOC_( self%bwglrol (ilg))
  ALLOC_( self%bwgorol (ilg))
  ALLOC_( self%bwgrol  (ilg))
  ALLOC_( self%cbmfrol (ilg))
  ALLOC_( self%chfxrow (ilg))
  ALLOC_( self%cictrow (ilg))
  ALLOC_( self%clbrol  (ilg))
  ALLOC_( self%clbrot (ilg,im))
  ALLOC_( self%cldtrow (ilg))
  ALLOC_( self%cldorol (ilg))
  ALLOC_( self%cldorow (ilg))
  ALLOC_( self%cldarol (ilg))
  ALLOC_( self%cldarow (ilg))
  ALLOC_( self%clwtrow (ilg))
  ALLOC_( self%cqfxrow (ilg))
  ALLOC_( self%csbrol  (ilg))
  ALLOC_( self%csbrot (ilg,im))
  ALLOC_( self%csdrol  (ilg))
  ALLOC_( self%csdrot (ilg,im))
  ALLOC_( self%csfrol  (ilg))
  ALLOC_( self%csfrot (ilg,im))
  ALLOC_( self%cszrol  (ilg))
  ALLOC_( self%deltrow (ilg))
  ALLOC_( self%dmsorol (ilg))
  ALLOC_( self%dmsorow (ilg))
  ALLOC_( self%edmsrol (ilg))
  ALLOC_( self%edmsrow (ilg))
  ALLOC_( self%emisrow (ilg))
  ALLOC_( self%emisrot (ilg,im))
  ALLOC_( self%envrow  (ilg))
  ALLOC_( self%fdlcrow (ilg))
  ALLOC_( self%fdlcrot (ilg,im))
  ALLOC_( self%fdlrot (ilg,im))
  ALLOC_( self%fdlrow  (ilg))
  ALLOC_( self%flamrol (ilg))
  ALLOC_( self%flamrow (ilg))
  ALLOC_( self%flanrow (ilg))
  ALLOC_( self%flanrol (ilg))
  ALLOC_( self%flgcrow (ilg))
  ALLOC_( self%flgrow  (ilg))
  ALLOC_( self%flgrot (ilg,im))
  ALLOC_( self%flkrrow (ilg))
  ALLOC_( self%flkurow (ilg))
  ALLOC_( self%flndrow (ilg))
  ALLOC_( self%fsamrol (ilg))
  ALLOC_( self%fsamrow (ilg))
  ALLOC_( self%fsanrow (ilg))
  ALLOC_( self%fsanrol (ilg))
  ALLOC_( self%fsdcrow (ilg))
  ALLOC_( self%fsdrol  (ilg))
  ALLOC_( self%fsdrot (ilg,im))
  ALLOC_( self%fsdrow  (ilg))
  ALLOC_( self%fsfrol  (ilg))
  ALLOC_( self%fsfrot (ilg,im))
  ALLOC_( self%fsgcrow (ilg))
  ALLOC_( self%fsgirol(ilg))
  ALLOC_( self%fsgorol(ilg))
  ALLOC_( self%fsgrot (ilg,im))
  ALLOC_( self%fsgrow  (ilg))
  ALLOC_( self%fsirol  (ilg))
  ALLOC_( self%fsirot (ilg,im))
  ALLOC_( self%fslorol (ilg))
  ALLOC_( self%fslorow (ilg))
  ALLOC_( self%fsorow  (ilg))
  ALLOC_( self%fsrrow  (ilg))
  ALLOC_( self%fsrcrow (ilg))
  ALLOC_( self%fsscrow (ilg))
  ALLOC_( self%fssrow  (ilg))
  ALLOC_( self%fsvrol  (ilg))
  ALLOC_( self%fsvrow  (ilg))
  ALLOC_( self%fsvrot (ilg,im))
  ALLOC_( self%fsdbrol (ilg,nbs))
  ALLOC_( self%fsdbrot (ilg,im,nbs))
  ALLOC_( self%fsfbrol (ilg,nbs))
  ALLOC_( self%fsfbrot (ilg,im,nbs))
  ALLOC_( self%csdbrol (ilg,nbs))
  ALLOC_( self%csdbrot (ilg,im,nbs))
  ALLOC_( self%csfbrol (ilg,nbs))
  ALLOC_( self%csfbrot (ilg,im,nbs))
  ALLOC_( self%fssbrol (ilg,nbs))
  ALLOC_( self%fssbrot (ilg,im,nbs))
  ALLOC_( self%fsscbrol(ilg,nbs))
  ALLOC_( self%fsscbrot(ilg,im,nbs))
  ALLOC_( self%gamrow  (ilg))
  ALLOC_( self%gicnrow (ilg))
  ALLOC_( self%gtarow  (ilg))
  ALLOC_( self%gtrow   (ilg))
  ALLOC_( self%gtrot   (ilg,im))
  ALLOC_( self%gtrox   (ilg,im))
  ALLOC_( self%hflrow  (ilg))
  ALLOC_( self%hfsrow  (ilg))
  ALLOC_( self%hsearol (ilg))
  ALLOC_( self%ofsgrol (ilg))
  ALLOC_( self%olrrow  (ilg))
  ALLOC_( self%olrcrow (ilg))
  ALLOC_( self%parrol  (ilg))
  ALLOC_( self%parrot (ilg,im))
  ALLOC_( self%pblhrow (ilg))
  ALLOC_( self%pbltrow (ilg))
  ALLOC_( self%pchfrow (ilg))
  ALLOC_( self%pcpcrow (ilg))
  ALLOC_( self%pcprow  (ilg))
  ALLOC_( self%pcpsrow (ilg))
  ALLOC_( self%phisrow(ilg))
  ALLOC_( self%plhfrow (ilg))
  ALLOC_( self%pmslrol (ilg))
  ALLOC_( self%psarow  (ilg))
  ALLOC_( self%pshfrow (ilg))
  ALLOC_( self%psirow  (ilg))
  ALLOC_( self%pwatrom (ilg))
  ALLOC_( self%pwatrow (ilg))
  ALLOC_( self%qfsrow  (ilg))
  ALLOC_( self%qfslrol (ilg))
  ALLOC_( self%qfsorol (ilg))
  ALLOC_( self%qfxrow  (ilg))
  ALLOC_( self%qtpfrom (ilg))
  ALLOC_( self%qtphrom (ilg))
  ALLOC_( self%qtptrom (ilg))
  ALLOC_( self%rainsrol(ilg))
  ALLOC_( self%sicnrow (ilg))
  ALLOC_( self%sicrow  (ilg))
  ALLOC_( self%sigxrow (ilg))
  ALLOC_( self%slimrol (ilg))
  ALLOC_( self%slimrlw(ilg))
  ALLOC_( self%slimrsh(ilg))
  ALLOC_( self%slimrlh(ilg))
  ALLOC_( self%snorow  (ilg))
  ALLOC_( self%snorot  (ilg,im))
  ALLOC_( self%snowsrol(ilg))
  ALLOC_( self%sqrow   (ilg))
  ALLOC_( self%srhrow  (ilg))
  ALLOC_( self%srhnrow (ilg))
  ALLOC_( self%srhxrow (ilg))
  ALLOC_( self%stmnrow (ilg))
  ALLOC_( self%stmxrow (ilg))
  ALLOC_( self%strow   (ilg))
  ALLOC_( self%surow   (ilg))
  ALLOC_( self%svrow   (ilg))
  ALLOC_( self%swarow  (ilg))
  ALLOC_( self%swarol  (ilg))
  ALLOC_( self%swxrow  (ilg))
  ALLOC_( self%swxurow (ilg))
  ALLOC_( self%swxvrow (ilg))
  ALLOC_( self%tcvrow  (ilg))
  ALLOC_( self%tfxrow  (ilg))
  ALLOC_( self%ufsrow  (ilg))
  ALLOC_( self%ufsrol  (ilg))
  ALLOC_( self%ufsirol(ilg))
  ALLOC_( self%ufsorol(ilg))
  ALLOC_( self%vfsrow  (ilg))
  ALLOC_( self%vfsrol  (ilg))
  ALLOC_( self%vfsirol(ilg))
  ALLOC_( self%vfsorol(ilg))
  ALLOC_( self%rkmrow (ilg,ilev)) ! momentum eddy diffusivities
  ALLOC_( self%rkhrow (ilg,ilev)) ! temperature eddy diffusivities
  ALLOC_( self%rkqrow (ilg,ilev)) ! water vapour eddy diffusivities

  ALLOC_(tkemrow(ilg,ilev))
  ALLOC_(xlmrow (ilg,ilev))
  ALLOC_(svarrow(ilg,ilev))
  ALLOC_(xlmrot (ilg,im,ilev))

  ALLOC_( self%swrol(ilg))      ! wind speed
  ALLOC_( self%srhrol(ilg))     ! near-surface relative humidity
  ALLOC_( self%pcprol(ilg))     ! total precip
  ALLOC_( self%pcpnrol(ilg))    ! snow precip
  ALLOC_( self%pcpcrol(ilg))    ! convective precip
  ALLOC_( self%qfsirol(ilg))    ! evaporation including sublimation and transpiration
  ALLOC_( self%qfnrol(ilg))     ! surface snow and ice sublimation flux
  ALLOC_( self%qfvfrol(ilg))    !
  ALLOC_( self%ufsinstrol(ilg)) ! surface downward eastward wind stress
  ALLOC_( self%vfsinstrol(ilg)) ! surface downward northward wind stress
  ALLOC_( self%hflirol(ilg))    ! surface upward latent heat flux
  ALLOC_( self%hfsirol(ilg))    ! surface upward sensible heat flux
  ALLOC_( self%fdlrol(ilg))     ! surface downwelling longwave radiation
  ALLOC_( self%flgrol(ilg))     ! net longwave radiation (subtract from fdl to get upward flux))
  ALLOC_( self%fssrol(ilg))     ! surface downwelling shortwave radiation
  ALLOC_( self%fsgrol(ilg))     ! net shortwave radiation (subtract from fss to get upward flux))
  ALLOC_( self%fsscrol(ilg))    ! surface downwelling clear-sky shortwave radiation
  ALLOC_( self%fsgcrol(ilg))    ! surface upwelling clear-sky shortwave radiation
                                           ! (subtract from fssc to get upward flux))
  ALLOC_( self%fdlcrol (ilg))   ! surface downwelling clear-sky longwave radiation
  ALLOC_( self%fsorol  (ilg))   ! toa incident shortwave radiation
  ALLOC_( self%fsrrol  (ilg))   ! top-of-atmosphere outgoing shortwave radiation
  ALLOC_( self%olrrol  (ilg))   ! toa outgoing longwave radiation
  ALLOC_( self%olrcrol (ilg))   ! toa outgoing clear-sky longwave radiation
  ALLOC_( self%fsrcrol (ilg))   ! toa outgoing clear-sky shortwave radiation
  ALLOC_( self%pwatirol(ilg))   ! water vapor path
  ALLOC_( self%cldtrol (ilg))   ! total cloud cover percentage
  ALLOC_( self%clwtrol (ilg))   ! condensed water path (liquid))
  ALLOC_( self%cictrol(ilg))    ! condensed water path (ice))
  ALLOC_( self%baltrol(ilg))    ! net downward radiative flux at top of model
  ALLOC_( self%pmslirol(ilg))   ! sea level pressure
  ALLOC_( self%cdcbrol(ilg))    ! fraction of time convection occurs in cell
  ALLOC_( self%cscbrol(ilg))    ! fraction of time shallow convection occurs
  ALLOC_( self%gtrol(ilg))      ! surface temperature
  ALLOC_( self%tcdrol(ilg))     ! pressure at top of convection
  ALLOC_( self%bcdrol(ilg))     ! pressure at bottom of convection
  ALLOC_( self%psrol(ilg))      ! surface pressure
  ALLOC_( self%strol  (ilg))    ! near surface temperature
  ALLOC_( self%surol  (ilg))    ! near surface east wind
  ALLOC_( self%svrol  (ilg))    ! near surface north wind
  ALLOC_( self%dmcrol(ilg,ilev)) ! net convective mass flux
  ALLOC_( self%tarol(ilg,ilev))  ! temperature (from physics))
  ALLOC_( self%uarol(ilg,ilev))  ! eastward wind (from physics))
  ALLOC_( self%varol(ilg,ilev))  ! northward wind (from physics))
  ALLOC_( self%qarol(ilg,ilev))  ! specific humidity (from physics))
  ALLOC_( self%rhrol(ilg,ilev))  ! relative humidity (from physics))
  ALLOC_( self%zgrol(ilg,ilev))  ! geopotential height (from physics))
  ALLOC_( self%rkhrol(ilg,ilev))  ! eddy coefficient for temperature
  ALLOC_( self%rkmrol(ilg,ilev))  ! eddy coefficient for momentum
  ALLOC_( self%rkqrol(ilg,ilev))  ! water vapour eddy diffusivities
  ALLOC_( self%ttlcrol(ilg,ilev)) ! clear-sky lw heating rate
  ALLOC_( self%ttscrol(ilg,ilev)) ! clear-sky sw heating rate
  ALLOC_( self%ttprol(ilg,ilev))  ! temperature tendency from model physics
  ALLOC_( self%ttpprol(ilg,ilev))  !
  ALLOC_( self%ttpvrol(ilg,ilev))  !
  ALLOC_( self%ttplrol(ilg,ilev))  ! temperature tendency from lw heating
  ALLOC_( self%ttpsrol(ilg,ilev))  ! temperature tendency from sw heating
  ALLOC_( self%ttpcrol(ilg,ilev))  ! temperature tendency from convection
  ALLOC_( self%ttpmrol(ilg,ilev))  ! temperature tendency from convection
  ALLOC_( self%qtpcrol(ilg,ilev))  ! specific humidity tendency from convection
  ALLOC_( self%qtpmrol(ilg,ilev))  ! specific humidity tendency from convection
  ALLOC_( self%qtpprol(ilg,ilev))  !
  ALLOC_( self%qtpvrol(ilg,ilev))  !
  ALLOC_( self%qtprol(ilg,ilev))  ! specific humidity tendency from model physics
  ALLOC_( self%cldt3hrow(ilg))
  ALLOC_( self%hfl3hrow (ilg))
  ALLOC_( self%hfs3hrow (ilg))
  ALLOC_( self%rof3hrol (ilg))
  ALLOC_( self%wgl3hrow (ilg))
  ALLOC_( self%wgf3hrow (ilg))
  ALLOC_( self%pcp3hrow (ilg))
  ALLOC_( self%pcpc3hrow(ilg))
  ALLOC_( self%pcpl3hrow  (ilg))
  ALLOC_( self%pcps3hrow(ilg))
  ALLOC_( self%pcpn3hrow(ilg))
  ALLOC_( self%fdl3hrow (ilg))
  ALLOC_( self%fdlc3hrow(ilg))
  ALLOC_( self%flg3hrow (ilg))
  ALLOC_( self%fss3hrow (ilg))
  ALLOC_( self%fssc3hrow(ilg))
  ALLOC_( self%fsd3hrow (ilg))
  ALLOC_( self%fsg3hrow (ilg))
  ALLOC_( self%fsgc3hrow(ilg))
  ALLOC_( self%sq3hrow  (ilg))
  ALLOC_( self%st3hrow  (ilg))
  ALLOC_( self%su3hrow  (ilg))
  ALLOC_( self%sv3hrow  (ilg))
  ALLOC_( self%olr3hrow  (ilg)) ! all-sky outgoing thermal toa
  ALLOC_( self%fsr3hrow  (ilg)) ! all-sky outgoing solar toa
  ALLOC_( self%olrc3hrow (ilg)) ! clear-sky outgoing thermal toa
  ALLOC_( self%fsrc3hrow (ilg)) ! clear-sky outgoing solar toa
  ALLOC_( self%fso3hrow  (ilg)) ! incident solar at toa
  ALLOC_( self%pwat3hrow (ilg)) ! precipitable water
  ALLOC_( self%clwt3hrow (ilg)) ! vertically integrated non-precipitating liquid water
  ALLOC_( self%cict3hrow (ilg)) ! vertically integrated non-precipitating ice water
  ALLOC_( self%pmsl3hrow (ilg)) ! sea-level pressure
  ALLOC_( self%iseedrow(ilg,4))
  ALLOC_( self%blakrow(ilg))
  ALLOC_( self%hlakrow(ilg))
  ALLOC_( self%ldmxrow(ilg))
  ALLOC_( self%llakrow(ilg))
  ALLOC_( self%lrimrow(ilg))
  ALLOC_( self%lrinrow(ilg))
  ALLOC_( self%luimrow(ilg))
  ALLOC_( self%luinrow(ilg))
  ALLOC_( self%lzicrow(ilg))
  if (self%config%cslm) then
    ALLOC_( self%delurow(ilg))
    ALLOC_( self%dtmprow(ilg))
    ALLOC_( self%expwrow(ilg))
    ALLOC_( self%gredrow(ilg))
    ALLOC_( self%nlklrow(ilg))
    ALLOC_( self%rhomrow(ilg))
    ALLOC_( self%t0lkrow(ilg))
    ALLOC_( self%tkelrow(ilg))
    ALLOC_( self%tlakrow(ilg,nlklm))
    ALLOC_( self%flglrow(ilg))
    ALLOC_( self%fnlrow (ilg))
    ALLOC_( self%fsglrow(ilg))
    ALLOC_( self%hfclrow(ilg))
    ALLOC_( self%hfllrow(ilg))
    ALLOC_( self%hfslrow(ilg))
    ALLOC_( self%hmflrow(ilg))
    ALLOC_( self%pilrow (ilg))
    ALLOC_( self%qflrow (ilg))
  endif
  if (self%config%flake) then
    ALLOC_( self%lshprow (ilg))
    ALLOC_( self%ltavrow (ilg))
    ALLOC_( self%lticrow (ilg))
    ALLOC_( self%ltmxrow (ilg))
    ALLOC_( self%ltsnrow (ilg))
    ALLOC_( self%ltwbrow (ilg))
    ALLOC_( self%lzsnrow (ilg))
  endif
  ALLOC_( self%eostrow (ilg))
  ALLOC_( self%eostrol (ilg))
  ALLOC_( self%escvrow (ilg))
  ALLOC_( self%ehcvrow (ilg))
  ALLOC_( self%esevrow (ilg))
  ALLOC_( self%ehevrow (ilg))
  if (self%config%transient_aerosol_emissions) then
    ALLOC_( self%fbbcrow (ilg,levwf))
    ALLOC_( self%fbbcrol (ilg,levwf))
    ALLOC_( self%fairrow (ilg,levair))
    ALLOC_( self%fairrol (ilg,levair))

    if (self%config%emists) then
      ALLOC_( self%sairrow(ilg))
      ALLOC_( self%ssfcrow(ilg))
      ALLOC_( self%sbiorow(ilg))
      ALLOC_( self%sshirow(ilg))
      ALLOC_( self%sstkrow(ilg))
      ALLOC_( self%sfirrow(ilg))
      ALLOC_( self%sairrol(ilg))
      ALLOC_( self%ssfcrol(ilg))
      ALLOC_( self%sbiorol(ilg))
      ALLOC_( self%sshirol(ilg))
      ALLOC_( self%sstkrol(ilg))
      ALLOC_( self%sfirrol(ilg))
      ALLOC_( self%oairrow(ilg))
      ALLOC_( self%osfcrow(ilg))
      ALLOC_( self%obiorow(ilg))
      ALLOC_( self%oshirow(ilg))
      ALLOC_( self%ostkrow(ilg))
      ALLOC_( self%ofirrow(ilg))
      ALLOC_( self%oairrol(ilg))
      ALLOC_( self%osfcrol(ilg))
      ALLOC_( self%obiorol(ilg))
      ALLOC_( self%oshirol(ilg))
      ALLOC_( self%ostkrol(ilg))
      ALLOC_( self%ofirrol(ilg))
      ALLOC_( self%bairrow(ilg))
      ALLOC_( self%bsfcrow(ilg))
      ALLOC_( self%bbiorow(ilg))
      ALLOC_( self%bshirow(ilg))
      ALLOC_( self%bstkrow(ilg))
      ALLOC_( self%bfirrow(ilg))
      ALLOC_( self%bairrol(ilg))
      ALLOC_( self%bsfcrol(ilg))
      ALLOC_( self%bbiorol(ilg))
      ALLOC_( self%bshirol(ilg))
      ALLOC_( self%bstkrol(ilg))
      ALLOC_( self%bfirrol(ilg))
    endif
  endif

  if (self%config%pla .and. self%config%pfrc) then
    ALLOC_( self%amldfrow(ilg,ilev))
    ALLOC_( self%amldfrol(ilg,ilev))
    ALLOC_( self%reamfrow(ilg,ilev))
    ALLOC_( self%reamfrol(ilg,ilev))
    ALLOC_( self%veamfrow(ilg,ilev))
    ALLOC_( self%veamfrol(ilg,ilev))
    ALLOC_( self%fr1frow(ilg,ilev))
    ALLOC_( self%fr1frol(ilg,ilev))
    ALLOC_( self%fr2frow(ilg,ilev))
    ALLOC_( self%fr2frol(ilg,ilev))
    ALLOC_( self%ssldfrow(ilg,ilev))
    ALLOC_( self%ssldfrol(ilg,ilev))
    ALLOC_( self%ressfrow(ilg,ilev))
    ALLOC_( self%ressfrol(ilg,ilev))
    ALLOC_( self%vessfrow(ilg,ilev))
    ALLOC_( self%vessfrol(ilg,ilev))
    ALLOC_( self%dsldfrow(ilg,ilev))
    ALLOC_( self%dsldfrol(ilg,ilev))
    ALLOC_( self%redsfrow(ilg,ilev))
    ALLOC_( self%redsfrol(ilg,ilev))
    ALLOC_( self%vedsfrow(ilg,ilev))
    ALLOC_( self%vedsfrol(ilg,ilev))
    ALLOC_( self%bcldfrow(ilg,ilev))
    ALLOC_( self%bcldfrol(ilg,ilev))
    ALLOC_( self%rebcfrow(ilg,ilev))
    ALLOC_( self%rebcfrol(ilg,ilev))
    ALLOC_( self%vebcfrow(ilg,ilev))
    ALLOC_( self%vebcfrol(ilg,ilev))
    ALLOC_( self%ocldfrow(ilg,ilev))
    ALLOC_( self%ocldfrol(ilg,ilev))
    ALLOC_( self%reocfrow(ilg,ilev))
    ALLOC_( self%reocfrol(ilg,ilev))
    ALLOC_( self%veocfrow(ilg,ilev))
    ALLOC_( self%veocfrol(ilg,ilev))
    ALLOC_( self%zcdnfrow(ilg,ilev))
    ALLOC_( self%zcdnfrol(ilg,ilev))
    ALLOC_( self%bcicfrow(ilg,ilev))
    ALLOC_( self%bcicfrol(ilg,ilev))
    ALLOC_( self%bcdpfrow(ilg))
    ALLOC_( self%bcdpfrol(ilg))
  endif

  ALLOC_( self%xfsrow  (ilg,ntrac))
  ALLOC_( self%xsfxrol (ilg,ntrac))
  ALLOC_( self%xsfxrow (ilg,ntrac))
  ALLOC_( self%xsrfrol (ilg,ntrac))
  ALLOC_( self%xsrfrow (ilg,ntrac))
  ALLOC_( self%xtpfrom (ilg,ntrac))
  ALLOC_( self%xtphrom (ilg,ntrac))
  ALLOC_( self%xtptrom (ilg,ntrac))
  ALLOC_( self%xtviros (ilg,ntrac))
  ALLOC_( self%xtvirow (ilg,ntrac))
  ALLOC_( self%xtvirom (ilg,ntrac))
  ALLOC_( self%xwf0rol (ilg,ilev,ntrac))
  ALLOC_( self%xwfmrol (ilg,ilev,ntrac))
  ALLOC_( self%alicrot(ilg,ntld,ican+1))
  ALLOC_( self%alvcrot(ilg,ntld,ican+1))
  ALLOC_( self%clayrot(ilg,ntld,ignd))
  ALLOC_( self%cmasrot(ilg,ntld,ican))
  ALLOC_( self%dzgrow (ilg,ignd))
  ALLOC_( self%fcanrot(ilg,ntld,ican+1))
  ALLOC_( self%gflxrow(ilg,ignd))
  ALLOC_( self%hfcgrow(ilg,ignd))
  ALLOC_( self%hmfgrow(ilg,ignd))
  ALLOC_( self%lamnrot(ilg,ntld,ican))
  ALLOC_( self%lamxrot(ilg,ntld,ican))
  ALLOC_( self%lnz0rot(ilg,ntld,ican+1))
  ALLOC_( self%orgmrot(ilg,ntld,ignd))
  ALLOC_( self%porgrow(ilg,ignd))
  ALLOC_( self%fcaprow(ilg,ignd))
  ALLOC_( self%dlzwrot(ilg,ntld,ignd))
  ALLOC_( self%porgrot(ilg,ntld,ignd))
  ALLOC_( self%thfcrot(ilg,ntld,ignd))
  ALLOC_( self%thlwrot(ilg,ntld,ignd))
  ALLOC_( self%thrrot (ilg,ntld,ignd))
  ALLOC_( self%thmrot (ilg,ntld,ignd))
  ALLOC_( self%birot  (ilg,ntld,ignd))
  ALLOC_( self%psisrot(ilg,ntld,ignd))
  ALLOC_( self%grksrot(ilg,ntld,ignd))
  ALLOC_( self%thrarot(ilg,ntld,ignd))
  ALLOC_( self%hcpsrot(ilg,ntld,ignd))
  ALLOC_( self%tcsrot (ilg,ntld,ignd))
  ALLOC_( self%psiwrot(ilg,ntld,ignd))
  ALLOC_( self%zbtwrot(ilg,ntld,ignd))
  ALLOC_( self%isndrot(ilg,ntld,ignd))
  ALLOC_( self%qfvgrow(ilg,ignd))
  ALLOC_( self%rootrot(ilg,ntld,ican))
  ALLOC_( self%sandrot(ilg,ntld,ignd))
  ALLOC_( self%tgrow  (ilg,ignd))
  ALLOC_( self%tgrot  (ilg,ntld,ignd))
  ALLOC_( self%thicrot(ilg,ntld,ignd))
  ALLOC_( self%thlqrot(ilg,ntld,ignd))
  ALLOC_( self%wgfrow (ilg,ignd))
  ALLOC_( self%wglrow (ilg,ignd))

  ALLOC_( self%anrow  (ilg))
  ALLOC_( self%anrot  (ilg,im))
  ALLOC_( self%dpthrot(ilg,ntld))
  ALLOC_( self%algdvrot(ilg,ntld))
  ALLOC_( self%algdnrot(ilg,ntld))
  ALLOC_( self%algwvrot(ilg,ntld))
  ALLOC_( self%algwnrot(ilg,ntld))
  ALLOC_( self%igdrrot(ilg,ntld))
  ALLOC_( self%dpthrow(ilg))
  ALLOC_( self%drnrot (ilg,ntld))
  ALLOC_( self%drrow  (ilg))
  ALLOC_( self%flggrow(ilg))
  ALLOC_( self%flgnrow(ilg))
  ALLOC_( self%flgvrow(ilg))
  ALLOC_( self%fnlarow(ilg))
  ALLOC_( self%fnrow  (ilg))
  ALLOC_( self%fnrot  (ilg,im))
  ALLOC_( self%fsggrow(ilg))
  ALLOC_( self%fsgnrow(ilg))
  ALLOC_( self%fsgvrow(ilg))
  ALLOC_( self%fvgrow (ilg))
  ALLOC_( self%fvnrow (ilg))
  ALLOC_( self%garow  (ilg))
  ALLOC_( self%gsnorow(ilg))
  ALLOC_( self%hblrow (ilg))
  ALLOC_( self%hfcnrow(ilg))
  ALLOC_( self%hfcvrow(ilg))
  ALLOC_( self%hflgrow(ilg))
  ALLOC_( self%hflnrow(ilg))
  ALLOC_( self%hflvrow(ilg))
  ALLOC_( self%hfsgrow(ilg))
  ALLOC_( self%hfsnrow(ilg))
  ALLOC_( self%hfsvrow(ilg))
  ALLOC_( self%hmfnrow(ilg))
  ALLOC_( self%hmfvrow(ilg))
  ALLOC_( self%ilmorow(ilg))
  ALLOC_( self%mvrot  (ilg,ntld))
  ALLOC_( self%mvrow  (ilg))
  ALLOC_( self%pcpnrow(ilg))
  ALLOC_( self%petrow (ilg))
  ALLOC_( self%pigrow (ilg))
  ALLOC_( self%pinrow (ilg))
  ALLOC_( self%pivfrow(ilg))
  ALLOC_( self%pivlrow(ilg))
  ALLOC_( self%qfgrow (ilg))
  ALLOC_( self%qfnrow (ilg))
  ALLOC_( self%qfvfrow(ilg))
  ALLOC_( self%qfvlrow(ilg))
  ALLOC_( self%rhonrow(ilg))
  ALLOC_( self%rhonrot(ilg,im))
  ALLOC_( self%rofbrow(ilg))
  ALLOC_( self%refrot (ilg,im))
  ALLOC_( self%refrow(ilg))
  ALLOC_( self%bcsnrot(ilg,im))
  ALLOC_( self%bcsnrow(ilg))
  ALLOC_( self%rofnrow(ilg))
  ALLOC_( self%roforol(ilg))
  ALLOC_( self%roforow(ilg))
  ALLOC_( self%rofrol (ilg))
  ALLOC_( self%rofrow (ilg))
  ALLOC_( self%rofsrow(ilg))
  ALLOC_( self%rofvrow(ilg))
  ALLOC_( self%rovgrow(ilg))
  ALLOC_( self%skygrow(ilg))
  ALLOC_( self%skynrow(ilg))
  ALLOC_( self%smltrow(ilg))
  ALLOC_( self%socirot (ilg,ntld))
  ALLOC_( self%tbasrow(ilg))
  ALLOC_( self%tbasrot(ilg,ntld))
  ALLOC_( self%tnrow  (ilg))
  ALLOC_( self%tnrot  (ilg,im))
  ALLOC_( self%ttrow  (ilg))
  ALLOC_( self%ttrot  (ilg,ntld))
  ALLOC_( self%tvrow  (ilg))
  ALLOC_( self%tvrot  (ilg,ntld))
  ALLOC_( self%uerow  (ilg))
  ALLOC_( self%wtabrow(ilg))
  ALLOC_( self%wtrgrow(ilg))
  ALLOC_( self%wtrnrow(ilg))
  ALLOC_( self%wtrvrow(ilg))
  ALLOC_( self%wvfrow (ilg))
  ALLOC_( self%wvfrot (ilg,ntld))
  ALLOC_( self%wvlrow (ilg))
  ALLOC_( self%wvlrot (ilg,ntld))
  ALLOC_( self%znrow  (ilg))
  ALLOC_( self%depbrow(ilg))
  ALLOC_( self%tpndrot(ilg,ntld))
  ALLOC_( self%zpndrow(ilg))
  ALLOC_( self%zpndrot(ilg,ntld))
  ALLOC_( self%tavrot (ilg,ntld))
  ALLOC_( self%qavrot (ilg,ntld))
  ALLOC_( self%wsnorow(ilg))
  ALLOC_( self%wsnorot(ilg,im))

  ALLOC_( self%farerot(ilg,im))
  ALLOC_( self%tsfsrot(ilg,ntld,4))
  if (self%config%agcm_ctem)  then
    ALLOC_( self%cfcanrot  (ilg,ntld,ican+1))
    ALLOC_( self%calvcrot  (ilg,ntld,ican+1))
    ALLOC_( self%calicrot  (ilg,ntld,ican+1))

    ALLOC_( self%zolncrot  (ilg,ntld,ican))
    ALLOC_( self%cmascrot  (ilg,ntld,ican))
    ALLOC_( self%rmatcrot  (ilg,ntld,ican,  ignd))
    ALLOC_( self%rtctmrot  (ilg,ntld,ictem, ignd))

    ALLOC_( self%ailcrot   (ilg,ntld,ican))
    ALLOC_( self%paicrot   (ilg,ntld,ican))
    ALLOC_( self%slaicrot  (ilg,ntld,ican))

    ALLOC_( self%fcancrot  (ilg,ntld,ictem))
    ALLOC_( self%todfcrot  (ilg,ntld,ictem))
    ALLOC_( self%ailcgrot  (ilg,ntld,ictem))
    ALLOC_( self%slairot   (ilg,ntld,ictem))
    ALLOC_( self%co2cg1rot (ilg,ntld,ictem))
    ALLOC_( self%co2cg2rot (ilg,ntld,ictem))
    ALLOC_( self%co2cs1rot (ilg,ntld,ictem))
    ALLOC_( self%co2cs2rot (ilg,ntld,ictem))
    ALLOC_( self%ancgrtl   (ilg,ntld,ictem))
    ALLOC_( self%ancsrtl   (ilg,ntld,ictem))
    ALLOC_( self%rmlcgrtl  (ilg,ntld,ictem))
    ALLOC_( self%rmlcsrtl  (ilg,ntld,ictem))

    ALLOC_( self%fsnowrtl  (ilg,ntld))
    ALLOC_( self%tcanortl  (ilg,ntld))
    ALLOC_( self%tcansrtl  (ilg,ntld))
    ALLOC_( self%tartl     (ilg,ntld))
    ALLOC_( self%cfluxcsrot(ilg,ntld))
    ALLOC_( self%cfluxcgrot(ilg,ntld))

    ALLOC_( self%tbarrtl   (ilg,ntld,ignd))
    ALLOC_( self%tbarcrtl  (ilg,ntld,ignd))
    ALLOC_( self%tbarcsrtl (ilg,ntld,ignd))
    ALLOC_( self%tbargrtl  (ilg,ntld,ignd))
    ALLOC_( self%tbargsrtl (ilg,ntld,ignd))
    ALLOC_( self%thliqcrtl (ilg,ntld,ignd))
    ALLOC_( self%thliqgrtl (ilg,ntld,ignd))
    ALLOC_( self%thicecrtl (ilg,ntld,ignd))
    ALLOC_( self%wetfrow  (ilg))
    ALLOC_( self%wetsrow  (ilg))
    ALLOC_( self%lghtrow  (ilg))
    ALLOC_( self%soilcrot (ilg,ntld,ictem+1))
    ALLOC_( self%litrcrot (ilg,ntld,ictem+1))
    ALLOC_( self%rootcrot (ilg,ntld,ictem))
    ALLOC_( self%stemcrot (ilg,ntld,ictem))
    ALLOC_( self%gleafcrot(ilg,ntld,ictem))
    ALLOC_( self%bleafcrot(ilg,ntld,ictem))
    ALLOC_( self%fallhrot (ilg,ntld,ictem))
    ALLOC_( self%posphrot (ilg,ntld,ictem))
    ALLOC_( self%leafsrot (ilg,ntld,ictem))
    ALLOC_( self%growtrot (ilg,ntld,ictem))
    ALLOC_( self%lastrrot (ilg,ntld,ictem))
    ALLOC_( self%lastsrot (ilg,ntld,ictem))
    ALLOC_( self%thisylrot(ilg,ntld,ictem))
    ALLOC_( self%stemhrot (ilg,ntld,ictem))
    ALLOC_( self%roothrot (ilg,ntld,ictem))
    ALLOC_( self%tempcrot (ilg,ntld,2))
    ALLOC_( self%ailcbrot (ilg,ntld,ictem))
    ALLOC_( self%bmasvrot (ilg,ntld,ictem))
    ALLOC_( self%veghrot  (ilg,ntld,ictem))
    ALLOC_( self%rootdrot (ilg,ntld,ictem))
!
    ALLOC_( self%prefrot  (ilg,ntld,ictem))
    ALLOC_( self%newfrot  (ilg,ntld,ictem))
!
    ALLOC_( self%cvegrot  (ilg,ntld))
    ALLOC_( self%cdebrot  (ilg,ntld))
    ALLOC_( self%chumrot  (ilg,ntld))
    ALLOC_( self%fcolrot  (ilg,ntld))
!
!       * ctem diagnostic output fields.
!
    ALLOC_( self%cvegrow(ilg))
    ALLOC_( self%cdebrow(ilg))
    ALLOC_( self%chumrow(ilg))
    ALLOC_( self%clairow(ilg))
    ALLOC_( self%cfnprow(ilg))
    ALLOC_( self%cfnerow(ilg))
    ALLOC_( self%cfrvrow(ilg))
    ALLOC_( self%cfgprow(ilg))
    ALLOC_( self%cfnbrow(ilg))
    ALLOC_( self%cffvrow(ilg))
    ALLOC_( self%cffdrow(ilg))
    ALLOC_( self%cflvrow(ilg))
    ALLOC_( self%cfldrow(ilg))
    ALLOC_( self%cflhrow(ilg))
    ALLOC_( self%cbrnrow(ilg))
    ALLOC_( self%cfrhrow(ilg))
    ALLOC_( self%cfhtrow(ilg))
    ALLOC_( self%cflfrow(ilg))
    ALLOC_( self%cfrdrow(ilg))
    ALLOC_( self%cfrgrow(ilg))
    ALLOC_( self%cfrmrow(ilg))
    ALLOC_( self%cvglrow(ilg))
    ALLOC_( self%cvgsrow(ilg))
    ALLOC_( self%cvgrrow(ilg))
    ALLOC_( self%cfnlrow(ilg))
    ALLOC_( self%cfnsrow(ilg))
    ALLOC_( self%cfnrrow(ilg))
    ALLOC_( self%ch4hrow(ilg))
    ALLOC_( self%ch4nrow(ilg))
    ALLOC_( self%wfrarow(ilg))
    ALLOC_( self%cw1drow(ilg))
    ALLOC_( self%cw2drow(ilg))
    ALLOC_( self%fcolrow(ilg))
    ALLOC_( self%curfrow(ilg,ictem))

!       additional ctem related cmip6 output

    ALLOC_( self%brfrrow(ilg))   ! baresoilfrac
    ALLOC_( self%c3crrow(ilg))   ! cropfracc3
    ALLOC_( self%c4crrow(ilg))   ! cropfracc4
    ALLOC_( self%crpfrow(ilg))   ! cropfrac
    ALLOC_( self%c3grrow(ilg))   ! grassfracc3
    ALLOC_( self%c4grrow(ilg))   ! grassfracc4
    ALLOC_( self%grsfrow(ilg))   ! grassfrac
    ALLOC_( self%bdtfrow(ilg))   ! treefracbdldcd
    ALLOC_( self%betfrow(ilg))   ! treefracbdlevg
    ALLOC_( self%ndtfrow(ilg))   ! treefracndldcd
    ALLOC_( self%netfrow(ilg))   ! treefracndlevg
    ALLOC_( self%treerow(ilg))   ! treefrac
    ALLOC_( self%vegfrow(ilg))   ! vegfrac
    ALLOC_( self%c3pfrow(ilg))   ! c3pftfrac
    ALLOC_( self%c4pfrow(ilg))   ! c4pftfrac
    ALLOC_( self%clndrow(ilg))   ! cland

    ALLOC_( self%cfgprol (ilg)) ! gpp
    ALLOC_( self%cfrvrol (ilg)) ! ra
    ALLOC_( self%cfrhrol (ilg)) ! rh
    ALLOC_( self%cfrdrol (ilg)) ! rh
  endif

!
  if ( self%config%explvol )  then
    ALLOC_( self%vtaurow(ilg))
    ALLOC_( self%vtaurol(ilg))
    ALLOC_( self%sw_ext_sa_row(ilg,levsa,nbs))
    ALLOC_( self%sw_ext_sa_rol(ilg,levsa,nbs))
    ALLOC_( self%sw_ssa_sa_row(ilg,levsa,nbs))
    ALLOC_( self%sw_ssa_sa_rol(ilg,levsa,nbs))
    ALLOC_( self%sw_g_sa_row(ilg,levsa,nbs))
    ALLOC_( self%sw_g_sa_rol(ilg,levsa,nbs))
    ALLOC_( self%lw_ext_sa_row(ilg,levsa,nbl))
    ALLOC_( self%lw_ext_sa_rol(ilg,levsa,nbl))
    ALLOC_( self%lw_ssa_sa_row(ilg,levsa,nbl))
    ALLOC_( self%lw_ssa_sa_rol(ilg,levsa,nbl))
    ALLOC_( self%lw_g_sa_row(ilg,levsa,nbl))
    ALLOC_( self%lw_g_sa_rol(ilg,levsa,nbl))
    ALLOC_( self%w055_ext_sa_row(ilg,levsa))
    ALLOC_( self%w055_ext_sa_rol(ilg,levsa))
    ALLOC_( self%w055_vtau_sa_row(ilg))
    ALLOC_( self%w055_vtau_sa_rol(ilg))
    ALLOC_( self%w055_ext_gcm_sa_row(ilg,ilev))
    ALLOC_( self%w055_ext_gcm_sa_rol(ilg,ilev))
    ALLOC_( self%w110_ext_sa_row(ilg,levsa))
    ALLOC_( self%w110_ext_sa_rol(ilg,levsa))
    ALLOC_( self%w110_vtau_sa_row(ilg))
    ALLOC_( self%w110_vtau_sa_rol(ilg))
    ALLOC_( self%w110_ext_gcm_sa_row(ilg,ilev))
    ALLOC_( self%w110_ext_gcm_sa_rol(ilg,ilev))
    ALLOC_( self%pressure_sa_row(ilgz,levsa))
    ALLOC_( self%pressure_sa_rol(ilgz,levsa))
    ALLOC_( self%troprow(ilg))
    ALLOC_( self%troprol(ilg))
  endif
  ALLOC_( self%spotrow(ilg))
  ALLOC_( self%st01row(ilg))
  ALLOC_( self%st02row(ilg))
  ALLOC_( self%st03row(ilg))
  ALLOC_( self%st04row(ilg))
  ALLOC_( self%st06row(ilg))
  ALLOC_( self%st13row(ilg))
  ALLOC_( self%st14row(ilg))
  ALLOC_( self%st15row(ilg))
  ALLOC_( self%st16row(ilg))
  ALLOC_( self%st17row(ilg))
  ALLOC_( self%suz0row(ilg))
  ALLOC_( self%suz0rol(ilg))
  ALLOC_( self%pdsfrow(ilg))
  ALLOC_( self%pdsfrol(ilg))

  if (self%config%rad_flux_profs)  then
    ! note that for vertical profiles
    ! level 1 is the top of atmosphere
    ! level 2 is the top of the model
    ! level ilev+2 is the surface
    ALLOC_( self%fsaurow (ilg,ilev+2)) ! upward all-sky shortwave flux profile
    ALLOC_( self%fsadrow (ilg,ilev+2)) ! downward all-sky shortwave flux profile
    ALLOC_( self%flaurow (ilg,ilev+2)) ! upward all-sky longwave flux profile
    ALLOC_( self%fladrow (ilg,ilev+2)) ! downward all-sky longwave flux profile
    ALLOC_( self%fscurow (ilg,ilev+2)) ! upward clear-sky shortwave flux profile
    ALLOC_( self%fscdrow (ilg,ilev+2)) ! downward clear-sky shortwave flux profile
    ALLOC_( self%flcurow (ilg,ilev+2)) ! upward clear-sky longwave flux profile
    ALLOC_( self%flcdrow (ilg,ilev+2)) ! downward clear-sky longwave flux profile
  endif
  ALLOC_( self%fsaurol (ilg,ilev+2)) ! upward all-sky shortwave flux profile
  ALLOC_( self%fsadrol (ilg,ilev+2)) ! downward all-sky shortwave flux profile
  ALLOC_( self%flaurol (ilg,ilev+2)) ! upward all-sky longwave flux profile
  ALLOC_( self%fladrol (ilg,ilev+2)) ! downward all-sky longwave flux profile
  ALLOC_( self%fscurol (ilg,ilev+2)) ! upward clear-sky shortwave flux profile
  ALLOC_( self%fscdrol (ilg,ilev+2)) ! downward clear-sky shortwave flux profile
  ALLOC_( self%flcurol (ilg,ilev+2)) ! upward clear-sky longwave flux profile
  ALLOC_( self%flcdrol (ilg,ilev+2)) ! downward clear-sky longwave flux profile

  if (self%config%radforce)  then
    ALLOC_( self%fsaurow_r (ilg,ilev+2,nrfp)) ! upward all-sky shortwave flux profile
    ALLOC_( self%fsadrow_r (ilg,ilev+2,nrfp)) ! downward all-sky shortwave flux profile
    ALLOC_( self%flaurow_r (ilg,ilev+2,nrfp)) ! upward all-sky longwave flux profile
    ALLOC_( self%fladrow_r (ilg,ilev+2,nrfp)) ! downward all-sky longwave flux profile
    ALLOC_( self%fscurow_r (ilg,ilev+2,nrfp)) ! upward clear-sky shortwave flux profile
    ALLOC_( self%fscdrow_r (ilg,ilev+2,nrfp)) ! downward clear-sky shortwave flux profile
    ALLOC_( self%flcurow_r (ilg,ilev+2,nrfp)) ! upward clear-sky longwave flux profile
    ALLOC_( self%flcdrow_r (ilg,ilev+2,nrfp)) ! downward clear-sky longwave flux profile
    ALLOC_( self%fsaurol_r (ilg,ilev+2,nrfp)) ! upward all-sky shortwave flux profile
    ALLOC_( self%fsadrol_r (ilg,ilev+2,nrfp)) ! downward all-sky shortwave flux profile
    ALLOC_( self%flaurol_r (ilg,ilev+2,nrfp)) ! upward all-sky longwave flux profile
    ALLOC_( self%fladrol_r (ilg,ilev+2,nrfp)) ! downward all-sky longwave flux profile
    ALLOC_( self%fscurol_r (ilg,ilev+2,nrfp)) ! upward clear-sky shortwave flux profile
    ALLOC_( self%fscdrol_r (ilg,ilev+2,nrfp)) ! downward clear-sky shortwave flux profile
    ALLOC_( self%flcurol_r (ilg,ilev+2,nrfp)) ! upward clear-sky longwave flux profile
    ALLOC_( self%flcdrol_r (ilg,ilev+2,nrfp)) ! downward clear-sky longwave flux profile
!
    ALLOC_( self%rdtrow_r  (ilg,ilev,nrfp))
    ALLOC_( self%rdtrol_r  (ilg,ilev,nrfp))
    ALLOC_( self%rdtrom_r  (ilg,ilev,nrfp))
    ALLOC_( self%hrsrow_r  (ilg,ilev,nrfp))
    ALLOC_( self%hrlrow_r  (ilg,ilev,nrfp))
    ALLOC_( self%hrscrow_r (ilg,ilev,nrfp))
    ALLOC_( self%hrlcrow_r (ilg,ilev,nrfp))

    ALLOC_( self%fsgrol_r  (ilg,nrfp))
    ALLOC_( self%csbrol_r  (ilg,nrfp))
    ALLOC_( self%fssrol_r  (ilg,nrfp))
    ALLOC_( self%fsscrol_r (ilg,nrfp))
    ALLOC_( self%clbrol_r  (ilg,nrfp))
    ALLOC_( self%flgrol_r  (ilg,nrfp))
    ALLOC_( self%fdlrol_r  (ilg,nrfp))
    ALLOC_( self%fdlcrol_r (ilg,nrfp))
    ALLOC_( self%fsrrol_r  (ilg,nrfp))
    ALLOC_( self%fsrcrol_r (ilg,nrfp))
    ALLOC_( self%fsorol_r  (ilg,nrfp))
    ALLOC_( self%olrrol_r  (ilg,nrfp))
    ALLOC_( self%olrcrol_r (ilg,nrfp))
    ALLOC_( self%fslorol_r (ilg,nrfp))

    ALLOC_( self%csbrot_r  (ilg,im,nrfp))
    ALLOC_( self%clbrot_r  (ilg,im,nrfp))
    ALLOC_( self%fsgrot_r  (ilg,im,nrfp))
    ALLOC_( self%flgrot_r  (ilg,im,nrfp))
    ALLOC_( self%kthrol    (ilg))
  endif
  if (self%config%tprhs) then
    ALLOC_( self%ttprow (ilg,ilev))
  endif
  if (self%config%qprhs) then
    ALLOC_( self%qtprow (ilg,ilev))
  endif
  if (self%config%uprhs) then
    ALLOC_( self%utprow (ilg,ilev))
  endif
  if (self%config%vprhs) then
    ALLOC_( self%vtprow (ilg,ilev))
  endif
  if (self%config%qconsav)  then
    ALLOC_( self%qaddrow(ilg,2))
    ALLOC_( self%qtphrow(ilg,2))
    ALLOC_( self%qtpfrow(ilg,ilev))
  endif
  if (self%config%tprhsc)  then
    ALLOC_( self%ttpcrow(ilg,ilev))
    ALLOC_( self%ttpkrow(ilg,ilev))
    ALLOC_( self%ttpmrow(ilg,ilev))
    ALLOC_( self%ttpnrow(ilg,ilev))
    ALLOC_( self%ttpprow(ilg,ilev))
    ALLOC_( self%ttpvrow(ilg,ilev))
  endif
  if (self%config%tprhsc .or. self%config%radforce)  then
    ALLOC_( self%ttplrow(ilg,ilev))
    ALLOC_( self%ttpsrow(ilg,ilev))
    ALLOC_( self%ttscrow(ilg,ilev))
    ALLOC_( self%ttlcrow(ilg,ilev))
  endif
  if (self%config%qprhsc)  then
    ALLOC_( self%qtpcrow(ilg,ilev))
    ALLOC_( self%qtpmrow(ilg,ilev))
    ALLOC_( self%qtpprow(ilg,ilev))
    ALLOC_( self%qtpvrow(ilg,ilev))
  endif
  if (self%config%uprhsc)  then
    ALLOC_( self%utpcrow(ilg,ilev))
    ALLOC_( self%utpgrow(ilg,ilev))
    ALLOC_( self%utpnrow(ilg,ilev))
    ALLOC_( self%utpsrow(ilg,ilev))
    ALLOC_( self%utpvrow(ilg,ilev))
  endif
  if (self%config%vprhsc)  then
    ALLOC_( self%vtpcrow(ilg,ilev))
    ALLOC_( self%vtpgrow(ilg,ilev))
    ALLOC_( self%vtpnrow(ilg,ilev))
    ALLOC_( self%vtpsrow(ilg,ilev))
    ALLOC_( self%vtpvrow(ilg,ilev))
  endif
  if (self%config%xconsav)  then
    ALLOC_( self%xaddrow(ilg,2,ntrac))
    ALLOC_( self%xtphrow(ilg,2,ntrac))
    ALLOC_( self%xtpfrow(ilg,ilev,ntrac))
  endif
  if (self%config%xprhs) then
    ALLOC_( self%xtprow (ilg,ilev,ntrac))
  endif
  if (self%config%xprhsc)  then
    ALLOC_( self%xtpcrow(ilg,ilev,ntrac))
    ALLOC_( self%xtpmrow(ilg,ilev,ntrac))
    ALLOC_( self%xtpprow(ilg,ilev,ntrac))
    ALLOC_( self%xtpvrow(ilg,ilev,ntrac))
  endif
  if (self%config%xtraconv)  then
    ALLOC_( self%bcdrow (ilg))
    ALLOC_( self%bcsrow (ilg))
    ALLOC_( self%caperow(ilg))
    ALLOC_( self%cdcbrow(ilg))
    ALLOC_( self%cinhrow(ilg))
    ALLOC_( self%cscbrow(ilg))
    ALLOC_( self%dmcrow (ilg,ilev))
    ALLOC_( self%dmcdrow(ilg,ilev))
    ALLOC_( self%dmcurow(ilg,ilev))
    ALLOC_( self%smcrow (ilg,ilev))
    ALLOC_( self%tcdrow (ilg))
    ALLOC_( self%tcsrow (ilg))
  endif
  if (self%config%xtrachem) then
    ALLOC_( self%dd4row (ilg))
    ALLOC_( self%dox4row(ilg))
    ALLOC_( self%doxdrow(ilg))
    ALLOC_( self%esdrow (ilg))
    ALLOC_( self%esfsrow(ilg))
    ALLOC_( self%eaisrow(ilg))
    ALLOC_( self%estsrow(ilg))
    ALLOC_( self%efisrow(ilg))
    ALLOC_( self%esfbrow(ilg))
    ALLOC_( self%eaibrow(ilg))
    ALLOC_( self%estbrow(ilg))
    ALLOC_( self%efibrow(ilg))
    ALLOC_( self%esforow(ilg))
    ALLOC_( self%eaiorow(ilg))
    ALLOC_( self%estorow(ilg))
    ALLOC_( self%efiorow(ilg))
    ALLOC_( self%edslrow(ilg))
    ALLOC_( self%edsorow(ilg))
    ALLOC_( self%esvcrow(ilg))
    ALLOC_( self%esverow(ilg))
    ALLOC_( self%noxdrow(ilg))
    ALLOC_( self%wdd4row(ilg))
    ALLOC_( self%wdl4row(ilg))
    ALLOC_( self%wds4row(ilg))
    if (.not. self%config%pla)  then
      ALLOC_( self%dddrow (ilg))
      ALLOC_( self%ddbrow (ilg))
      ALLOC_( self%ddorow (ilg))
      ALLOC_( self%ddsrow (ilg))
      ALLOC_( self%wdldrow(ilg))
      ALLOC_( self%wdlbrow(ilg))
      ALLOC_( self%wdlorow(ilg))
      ALLOC_( self%wdlsrow(ilg))
      ALLOC_( self%wdddrow(ilg))
      ALLOC_( self%wddbrow(ilg))
      ALLOC_( self%wddorow(ilg))
      ALLOC_( self%wddsrow(ilg))
      ALLOC_( self%wdsdrow(ilg))
      ALLOC_( self%wdsbrow(ilg))
      ALLOC_( self%wdsorow(ilg))
      ALLOC_( self%wdssrow(ilg))
      ALLOC_( self%dd6row (ilg))
      ALLOC_( self%phdrow (ilg,ilev))
      ALLOC_( self%phlrow (ilg,ilev))
      ALLOC_( self%phsrow (ilg,ilev))
      ALLOC_( self%sdhprow(ilg))
      ALLOC_( self%sdo3row(ilg))
      ALLOC_( self%slhprow(ilg))
      ALLOC_( self%slo3row(ilg))
      ALLOC_( self%sshprow(ilg))
      ALLOC_( self%sso3row(ilg))
      ALLOC_( self%wdd6row(ilg))
      ALLOC_( self%wdl6row(ilg))
      ALLOC_( self%wds6row(ilg))
    endif
  endif
  if (self%config%pla .and. self%config%pam)  then
    ALLOC_( self%ssldrow (ilg,ilev))
    ALLOC_( self%ressrow (ilg,ilev))
    ALLOC_( self%vessrow (ilg,ilev))
    ALLOC_( self%dsldrow (ilg,ilev))
    ALLOC_( self%redsrow (ilg,ilev))
    ALLOC_( self%vedsrow (ilg,ilev))
    ALLOC_( self%bcldrow (ilg,ilev))
    ALLOC_( self%rebcrow (ilg,ilev))
    ALLOC_( self%vebcrow (ilg,ilev))
    ALLOC_( self%ocldrow (ilg,ilev))
    ALLOC_( self%reocrow (ilg,ilev))
    ALLOC_( self%veocrow (ilg,ilev))
    ALLOC_( self%amldrow (ilg,ilev))
    ALLOC_( self%reamrow (ilg,ilev))
    ALLOC_( self%veamrow (ilg,ilev))
    ALLOC_( self%fr1row  (ilg,ilev))
    ALLOC_( self%fr2row  (ilg,ilev))
    ALLOC_( self%zcdnrow (ilg,ilev))
    ALLOC_( self%bcicrow (ilg,ilev))
    ALLOC_( self%oednrow (ilg,ilev,kextt))
    ALLOC_( self%oercrow (ilg,ilev,kextt))
    ALLOC_( self%oidnrow (ilg,ilev))
    ALLOC_( self%oircrow (ilg,ilev))
    ALLOC_( self%svvbrow (ilg,ilev))
    ALLOC_( self%psvvrow (ilg,ilev))
    ALLOC_( self%svmbrow (ilg,ilev,nrmfld))
    ALLOC_( self%svcbrow (ilg,ilev,nrmfld))
    ALLOC_( self%pnvbrow (ilg,ilev,isaintt))
    ALLOC_( self%pnmbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%pncbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%psvbrow (ilg,ilev,isaintt,kintt))
    ALLOC_( self%psmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%pscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%qnvbrow (ilg,ilev,isaintt))
    ALLOC_( self%qnmbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%qncbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%qsvbrow (ilg,ilev,isaintt,kintt))
    ALLOC_( self%qsmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%qscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%qgvbrow (ilg,ilev))
    ALLOC_( self%qgmbrow (ilg,ilev,nrmfld))
    ALLOC_( self%qgcbrow (ilg,ilev,nrmfld))
    ALLOC_( self%qdvbrow (ilg,ilev))
    ALLOC_( self%qdmbrow (ilg,ilev,nrmfld))
    ALLOC_( self%qdcbrow (ilg,ilev,nrmfld))
    ALLOC_( self%onvbrow (ilg,ilev,isaintt))
    ALLOC_( self%onmbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%oncbrow (ilg,ilev,isaintt,nrmfld))
    ALLOC_( self%osvbrow (ilg,ilev,isaintt,kintt))
    ALLOC_( self%osmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%oscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    ALLOC_( self%ogvbrow (ilg,ilev))
    ALLOC_( self%ogmbrow (ilg,ilev,nrmfld))
    ALLOC_( self%ogcbrow (ilg,ilev,nrmfld))
    ALLOC_( self%devbrow (ilg,ilev,kextt))
    ALLOC_( self%pdevrow (ilg,ilev,kextt))
    ALLOC_( self%dembrow (ilg,ilev,kextt,nrmfld))
    ALLOC_( self%decbrow (ilg,ilev,kextt,nrmfld))
    ALLOC_( self%divbrow (ilg,ilev))
    ALLOC_( self%pdivrow (ilg,ilev))
    ALLOC_( self%dimbrow (ilg,ilev,nrmfld))
    ALLOC_( self%dicbrow (ilg,ilev,nrmfld))
    ALLOC_( self%revbrow (ilg,ilev,kextt))
    ALLOC_( self%prevrow (ilg,ilev,kextt))
    ALLOC_( self%rembrow (ilg,ilev,kextt,nrmfld))
    ALLOC_( self%recbrow (ilg,ilev,kextt,nrmfld))
    ALLOC_( self%rivbrow (ilg,ilev))
    ALLOC_( self%privrow (ilg,ilev))
    ALLOC_( self%rimbrow (ilg,ilev,nrmfld))
    ALLOC_( self%ricbrow (ilg,ilev,nrmfld))
    ALLOC_( self%sulirow (ilg,ilev))
    ALLOC_( self%rsuirow (ilg,ilev))
    ALLOC_( self%vsuirow (ilg,ilev))
    ALLOC_( self%f1surow (ilg,ilev))
    ALLOC_( self%f2surow (ilg,ilev))
    ALLOC_( self%bclirow (ilg,ilev))
    ALLOC_( self%rbcirow (ilg,ilev))
    ALLOC_( self%vbcirow (ilg,ilev))
    ALLOC_( self%f1bcrow (ilg,ilev))
    ALLOC_( self%f2bcrow (ilg,ilev))
    ALLOC_( self%oclirow (ilg,ilev))
    ALLOC_( self%rocirow (ilg,ilev))
    ALLOC_( self%vocirow (ilg,ilev))
    ALLOC_( self%f1ocrow (ilg,ilev))
    ALLOC_( self%f2ocrow (ilg,ilev))
    if (self%config%xtrapla1)  then
      ALLOC_( self%sncnrow (ilg,ilev))
      ALLOC_( self%ssunrow (ilg,ilev))
      ALLOC_( self%scndrow (ilg,ilev))
      ALLOC_( self%sgsprow (ilg,ilev))
      ALLOC_( self%ccnrow  (ilg,ilev))
      ALLOC_( self%cc02row (ilg,ilev))
      ALLOC_( self%cc04row (ilg,ilev))
      ALLOC_( self%cc08row (ilg,ilev))
      ALLOC_( self%cc16row (ilg,ilev))
      ALLOC_( self%ccnerow (ilg,ilev))
      ALLOC_( self%acasrow (ilg,ilev))
      ALLOC_( self%acoarow (ilg,ilev))
      ALLOC_( self%acbcrow (ilg,ilev))
      ALLOC_( self%acssrow (ilg,ilev))
      ALLOC_( self%acmdrow (ilg,ilev))
      ALLOC_( self%ntrow   (ilg,ilev))
      ALLOC_( self%n20row  (ilg,ilev))
      ALLOC_( self%n50row  (ilg,ilev))
      ALLOC_( self%n100row (ilg,ilev))
      ALLOC_( self%n200row (ilg,ilev))
      ALLOC_( self%wtrow   (ilg,ilev))
      ALLOC_( self%w20row  (ilg,ilev))
      ALLOC_( self%w50row  (ilg,ilev))
      ALLOC_( self%w100row (ilg,ilev))
      ALLOC_( self%w200row (ilg,ilev))
      ALLOC_( self%rcrirow (ilg,ilev))
      ALLOC_( self%supsrow (ilg,ilev))
      ALLOC_( self%henrrow (ilg,ilev))
      ALLOC_( self%o3frrow (ilg,ilev))
      ALLOC_( self%h2o2frrow(ilg,ilev))
      ALLOC_( self%wparrow (ilg,ilev))
      ALLOC_( self%pm25row (ilg,ilev))
      ALLOC_( self%pm10row (ilg,ilev))
      ALLOC_( self%dm25row (ilg,ilev))
      ALLOC_( self%dm10row (ilg,ilev))
      ALLOC_( self%vncnrow (ilg))
      ALLOC_( self%vasnrow (ilg))
      ALLOC_( self%vscdrow (ilg))
      ALLOC_( self%vgsprow (ilg))
      ALLOC_( self%voaerow (ilg))
      ALLOC_( self%vbcerow (ilg))
      ALLOC_( self%vaserow (ilg))
      ALLOC_( self%vmderow (ilg))
      ALLOC_( self%vsserow (ilg))
      ALLOC_( self%voawrow (ilg))
      ALLOC_( self%vbcwrow (ilg))
      ALLOC_( self%vaswrow (ilg))
      ALLOC_( self%vmdwrow (ilg))
      ALLOC_( self%vsswrow (ilg))
      ALLOC_( self%voadrow (ilg))
      ALLOC_( self%vbcdrow (ilg))
      ALLOC_( self%vasdrow (ilg))
      ALLOC_( self%vmddrow (ilg))
      ALLOC_( self%vssdrow (ilg))
      ALLOC_( self%voagrow (ilg))
      ALLOC_( self%vbcgrow (ilg))
      ALLOC_( self%vasgrow (ilg))
      ALLOC_( self%vmdgrow (ilg))
      ALLOC_( self%vssgrow (ilg))
      ALLOC_( self%voacrow (ilg))
      ALLOC_( self%vbccrow (ilg))
      ALLOC_( self%vascrow (ilg))
      ALLOC_( self%vmdcrow (ilg))
      ALLOC_( self%vsscrow (ilg))
      ALLOC_( self%vasirow (ilg))
      ALLOC_( self%vas1row (ilg))
      ALLOC_( self%vas2row (ilg))
      ALLOC_( self%vas3row (ilg))
      ALLOC_( self%vccnrow (ilg))
      ALLOC_( self%vcnerow (ilg))
    endif
    if (self%config%xtrapla2)  then
      ALLOC_( self%cornrow (ilg,ilev))
      ALLOC_( self%cormrow (ilg,ilev))
      ALLOC_( self%rsn1row (ilg,ilev))
      ALLOC_( self%rsm1row (ilg,ilev))
      ALLOC_( self%rsn2row (ilg,ilev))
      ALLOC_( self%rsm2row (ilg,ilev))
      ALLOC_( self%rsn3row (ilg,ilev))
      ALLOC_( self%rsm3row (ilg,ilev))
      ALLOC_( self%sdnurow (ilg,ilev,isdnum))
      ALLOC_( self%sdmarow (ilg,ilev,isdnum))
      ALLOC_( self%sdacrow (ilg,ilev,isdnum))
      ALLOC_( self%sdcorow (ilg,ilev,isdnum))
      ALLOC_( self%sssnrow (ilg,ilev,isdnum))
      ALLOC_( self%smdnrow (ilg,ilev,isdnum))
      ALLOC_( self%sianrow (ilg,ilev,isdnum))
      ALLOC_( self%sssmrow (ilg,ilev,isdnum))
      ALLOC_( self%smdmrow (ilg,ilev,isdnum))
      ALLOC_( self%sewmrow (ilg,ilev,isdnum))
      ALLOC_( self%ssumrow (ilg,ilev,isdnum))
      ALLOC_( self%socmrow (ilg,ilev,isdnum))
      ALLOC_( self%sbcmrow (ilg,ilev,isdnum))
      ALLOC_( self%siwmrow (ilg,ilev,isdnum))
      ALLOC_( self%sdvlrow (ilg,isdiag))
      ALLOC_( self%vrn1row (ilg))
      ALLOC_( self%vrm1row (ilg))
      ALLOC_( self%vrn2row (ilg))
      ALLOC_( self%vrm2row (ilg))
      ALLOC_( self%vrn3row (ilg))
      ALLOC_( self%vrm3row (ilg))
      ALLOC_( self%defarow(ilg))
      ALLOC_( self%defcrow(ilg))
      ALLOC_( self%dmacrow(ilg,isdust))
      ALLOC_( self%dmcorow(ilg,isdust))
      ALLOC_( self%dnacrow(ilg,isdust))
      ALLOC_( self%dncorow(ilg,isdust))
      ALLOC_( self%defxrow(ilg,isdiag))
      ALLOC_( self%defnrow(ilg,isdiag))
      ALLOC_( self%tnssrow(ilg))           ! total number for sea salt
      ALLOC_( self%tnmdrow(ilg))           ! total number for mineral dust
      ALLOC_( self%tniarow(ilg))           ! total number for internally mixed aerosol
      ALLOC_( self%tmssrow(ilg))           ! total number for sea salt
      ALLOC_( self%tmmdrow(ilg))           ! total mass for mineral dust
      ALLOC_( self%tmocrow(ilg))           ! total mass for organic carbon
      ALLOC_( self%tmbcrow(ilg))           ! total mass for black carbon
      ALLOC_( self%tmsprow(ilg))           ! total mass for annonia sulphate
      ALLOC_( self%snssrow(ilg,isdnum))    ! number size distribution for sea salt
      ALLOC_( self%snmdrow(ilg,isdnum))    ! number size distribution for mineral
      ALLOC_( self%sniarow(ilg,isdnum))    ! number size distribution for internally mixed aerosol
      ALLOC_( self%smssrow(ilg,isdnum))    ! mass size distribution for sea salt
      ALLOC_( self%smmdrow(ilg,isdnum))    ! mass size distribution for mineral dust
      ALLOC_( self%smocrow(ilg,isdnum))    ! mass size distribution for organic carbon
      ALLOC_( self%smbcrow(ilg,isdnum))    ! mass size distribution for black carbon
      ALLOC_( self%smsprow(ilg,isdnum))    ! mass size distribution for annonia sulphate
      ALLOC_( self%siwhrow(ilg,isdnum))    ! water for internally mixed aerosols
      ALLOC_( self%sewhrow(ilg,isdnum))    ! water for externally mixed aerosols
    endif
  endif
  if (self%config%xtrals)  then
    ALLOC_( self%aggrow (ilg,ilev))
    ALLOC_( self%autrow (ilg,ilev))
    ALLOC_( self%cndrow (ilg,ilev))
    ALLOC_( self%deprow (ilg,ilev))
    ALLOC_( self%evprow (ilg,ilev))
    ALLOC_( self%frhrow (ilg,ilev))
    ALLOC_( self%frkrow (ilg,ilev))
    ALLOC_( self%frsrow (ilg,ilev))
    ALLOC_( self%mltirow(ilg,ilev))
    ALLOC_( self%mltsrow(ilg,ilev))
    ALLOC_( self%raclrow(ilg,ilev))
    ALLOC_( self%rainrow(ilg,ilev))
    ALLOC_( self%sacirow(ilg,ilev))
    ALLOC_( self%saclrow(ilg,ilev))
    ALLOC_( self%snowrow(ilg,ilev))
    ALLOC_( self%subrow (ilg,ilev))
    ALLOC_( self%sedirow (ilg,ilev))
    ALLOC_( self%rliqrow(ilg,ilev))
    ALLOC_( self%ricerow(ilg,ilev))
    ALLOC_( self%rlncrow(ilg,ilev))
    ALLOC_( self%cliqrow(ilg,ilev))
    ALLOC_( self%cicerow(ilg,ilev))
    ALLOC_( self%rliqrol(ilg,ilev))
    ALLOC_( self%ricerol(ilg,ilev))
    ALLOC_( self%rlncrol(ilg,ilev))
    ALLOC_( self%cliqrol(ilg,ilev))
    ALLOC_( self%cicerol(ilg,ilev))
!
    ALLOC_( self%vaggrow(ilg))
    ALLOC_( self%vautrow(ilg))
    ALLOC_( self%vcndrow(ilg))
    ALLOC_( self%vdeprow(ilg))
    ALLOC_( self%vevprow(ilg))
    ALLOC_( self%vfrhrow(ilg))
    ALLOC_( self%vfrkrow(ilg))
    ALLOC_( self%vfrsrow(ilg))
    ALLOC_( self%vmlirow(ilg))
    ALLOC_( self%vmlsrow(ilg))
    ALLOC_( self%vrclrow(ilg))
    ALLOC_( self%vscirow(ilg))
    ALLOC_( self%vsclrow(ilg))
    ALLOC_( self%vsubrow(ilg))
    ALLOC_( self%vsedirow(ilg))
    ALLOC_( self%reliqrow(ilg))
    ALLOC_( self%reicerow(ilg))
    ALLOC_( self%cldliqrow(ilg))
    ALLOC_( self%cldicerow(ilg))
    ALLOC_( self%ctlncrow(ilg))
    ALLOC_( self%cllncrow(ilg))
    ALLOC_( self%reliqrol(ilg))
    ALLOC_( self%reicerol(ilg))
    ALLOC_( self%cldliqrol(ilg))
    ALLOC_( self%cldicerol(ilg))
    ALLOC_( self%ctlncrol(ilg))
    ALLOC_( self%cllncrol(ilg))
  endif
  if (self%config%aodpth)  then
    ALLOC_( self%exb1row(ilg))
    ALLOC_( self%exb2row(ilg))
    ALLOC_( self%exb3row(ilg))
    ALLOC_( self%exb4row(ilg))
    ALLOC_( self%exb5row(ilg))
    ALLOC_( self%exbtrow(ilg))
    ALLOC_( self%odb1row(ilg))
    ALLOC_( self%odb2row(ilg))
    ALLOC_( self%odb3row(ilg))
    ALLOC_( self%odb4row(ilg))
    ALLOC_( self%odb5row(ilg))
    ALLOC_( self%odbtrow(ilg))
    ALLOC_( self%odbvrow(ilg))
    ALLOC_( self%ofb1row(ilg))
    ALLOC_( self%ofb2row(ilg))
    ALLOC_( self%ofb3row(ilg))
    ALLOC_( self%ofb4row(ilg))
    ALLOC_( self%ofb5row(ilg))
    ALLOC_( self%ofbtrow(ilg))
    ALLOC_( self%abb1row(ilg))
    ALLOC_( self%abb2row(ilg))
    ALLOC_( self%abb3row(ilg))
    ALLOC_( self%abb4row(ilg))
    ALLOC_( self%abb5row(ilg))
    ALLOC_( self%abbtrow(ilg))
!
    ALLOC_( self%exb1rol(ilg))
    ALLOC_( self%exb2rol(ilg))
    ALLOC_( self%exb3rol(ilg))
    ALLOC_( self%exb4rol(ilg))
    ALLOC_( self%exb5rol(ilg))
    ALLOC_( self%exbtrol(ilg))
    ALLOC_( self%odb1rol(ilg))
    ALLOC_( self%odb2rol(ilg))
    ALLOC_( self%odb3rol(ilg))
    ALLOC_( self%odb4rol(ilg))
    ALLOC_( self%odb5rol(ilg))
    ALLOC_( self%odbtrol(ilg))
    ALLOC_( self%odbvrol(ilg))
    ALLOC_( self%ofb1rol(ilg))
    ALLOC_( self%ofb2rol(ilg))
    ALLOC_( self%ofb3rol(ilg))
    ALLOC_( self%ofb4rol(ilg))
    ALLOC_( self%ofb5rol(ilg))
    ALLOC_( self%ofbtrol(ilg))
    ALLOC_( self%abb1rol(ilg))
    ALLOC_( self%abb2rol(ilg))
    ALLOC_( self%abb3rol(ilg))
    ALLOC_( self%abb4rol(ilg))
    ALLOC_( self%abb5rol(ilg))
    ALLOC_( self%abbtrol(ilg))
!
    ALLOC_( self%exs1row(ilg))
    ALLOC_( self%exs2row(ilg))
    ALLOC_( self%exs3row(ilg))
    ALLOC_( self%exs4row(ilg))
    ALLOC_( self%exs5row(ilg))
    ALLOC_( self%exstrow(ilg))
    ALLOC_( self%ods1row(ilg))
    ALLOC_( self%ods2row(ilg))
    ALLOC_( self%ods3row(ilg))
    ALLOC_( self%ods4row(ilg))
    ALLOC_( self%ods5row(ilg))
    ALLOC_( self%odstrow(ilg))
    ALLOC_( self%odsvrow(ilg))
    ALLOC_( self%ofs1row(ilg))
    ALLOC_( self%ofs2row(ilg))
    ALLOC_( self%ofs3row(ilg))
    ALLOC_( self%ofs4row(ilg))
    ALLOC_( self%ofs5row(ilg))
    ALLOC_( self%ofstrow(ilg))
    ALLOC_( self%abs1row(ilg))
    ALLOC_( self%abs2row(ilg))
    ALLOC_( self%abs3row(ilg))
    ALLOC_( self%abs4row(ilg))
    ALLOC_( self%abs5row(ilg))
    ALLOC_( self%abstrow(ilg))
!
    ALLOC_( self%exs1rol(ilg))
    ALLOC_( self%exs2rol(ilg))
    ALLOC_( self%exs3rol(ilg))
    ALLOC_( self%exs4rol(ilg))
    ALLOC_( self%exs5rol(ilg))
    ALLOC_( self%exstrol(ilg))
    ALLOC_( self%ods1rol(ilg))
    ALLOC_( self%ods2rol(ilg))
    ALLOC_( self%ods3rol(ilg))
    ALLOC_( self%ods4rol(ilg))
    ALLOC_( self%ods5rol(ilg))
    ALLOC_( self%odstrol(ilg))
    ALLOC_( self%odsvrol(ilg))
    ALLOC_( self%ofs1rol(ilg))
    ALLOC_( self%ofs2rol(ilg))
    ALLOC_( self%ofs3rol(ilg))
    ALLOC_( self%ofs4rol(ilg))
    ALLOC_( self%ofs5rol(ilg))
    ALLOC_( self%ofstrol(ilg))
    ALLOC_( self%abs1rol(ilg))
    ALLOC_( self%abs2rol(ilg))
    ALLOC_( self%abs3rol(ilg))
    ALLOC_( self%abs4rol(ilg))
    ALLOC_( self%abs5rol(ilg))
    ALLOC_( self%abstrol(ilg))
    endif
  if (self%config%use_cosp)  then
! cosp input
    ALLOC_( self%rmixrow(ilg,ilev)) ! rain mixing ratio
    ALLOC_( self%smixrow(ilg,ilev)) ! snow mixing ratio
    ALLOC_( self%rrefrow(ilg,ilev)) ! rain effective particle radius
    ALLOC_( self%srefrow(ilg,ilev)) ! snow effective particle radius
  endif
  if (self%config%xtradust)  then
    ALLOC_( self%duwdrow(ilg))
    ALLOC_( self%dustrow(ilg))
    ALLOC_( self%duthrow(ilg))
    ALLOC_( self%usmkrow(ilg))
    ALLOC_( self%fallrow(ilg))
    ALLOC_( self%fa10row(ilg))
    ALLOC_( self%fa2row(ilg))
    ALLOC_( self%fa1row(ilg))
    ALLOC_( self%gustrow(ilg))
    ALLOC_( self%zspdrow(ilg))
    ALLOC_( self%vgfrrow(ilg))
    ALLOC_( self%smfrrow(ilg))
  endif
  if (self%config%x01) then
    ALLOC_( self%x01row (ilg,ilev,ntrac))
  endif
  if (self%config%x02) then
    ALLOC_( self%x02row (ilg,ilev,ntrac))
  endif
  if (self%config%x03) then
    ALLOC_( self%x03row (ilg,ilev,ntrac))
  endif
  if (self%config%x04) then
    ALLOC_( self%x04row (ilg,ilev,ntrac))
  endif
  if (self%config%x05) then
    ALLOC_( self%x05row (ilg,ilev,ntrac))
  endif
  if (self%config%x06) then
    ALLOC_( self%x06row (ilg,ilev,ntrac))
  endif
  if (self%config%x07) then
    ALLOC_( self%x07row (ilg,ilev,ntrac))
  endif
  if (self%config%x08) then
    ALLOC_( self%x08row (ilg,ilev,ntrac))
  endif
  if (self%config%x09) then
    ALLOC_( self%x09row (ilg,ilev,ntrac))
  endif
#endif ! DYNAMIC_ALLOCATION

end subroutine allocate

end module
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

