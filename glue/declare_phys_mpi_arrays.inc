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
