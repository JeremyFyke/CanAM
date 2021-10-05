#ifdef PHYVARSDCL

#define IF_BLOCK(OPTION)
#define IF_BLOCK_END
#define PHYVAR2D(NAME, DESC) integer :: NAME = 0
#define PHYVAR3D(NAME, DESC) integer :: NAME = 0

#else

#define IF_BLOCK(OPTION) if ( OPTION ) then
#define IF_BLOCK_END end if
#define PHYVAR2D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)
#define PHYVAR3D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)

#endif

!
  PHYVAR3D(n_almcrow,         'VN=             N_ALMCROW ;ON=ALMC ;VD=                    ALMCROW  Clear-sky  variance mixing length for statistical cloud scheme. [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_almxrow,         'VN=             N_ALMXROW ;ON=ALMX ;VD=                    ALMXROW  Cloudy-sky variance mixing length for statistical cloud scheme. [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cicrow,          'VN=              N_CICROW ;ON= CIC ;VD=                                                          CICROW  Cloud ice mixing ratio [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_clcvrow,         'VN=             N_CLCVROW ;ON=CLCV ;VD=                                         CLCVROW  Deep convection cloud fraction [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cldrow,          'VN=              N_CLDROW ;ON= CLD ;VD=                                                          CLDROW  Cloud fraction [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_clwrow,          'VN=              N_CLWROW ;ON= CLW ;VD=                                                 CLWROW  Cloud liquid water mixing ratio [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_csalrol,         'VN=             N_CSALROL ;ON=CSAL ;VD= CSALROL  Instantaneous clear-sky solar band-specific surface albedo aggregated over all tiles.  ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_csalrot,         'VN=             N_CSALROT ;ON=CSAT ;VD=                     CSALROT  Tiled clear-sky solar band-specific surface albedo [dimensionless] ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_cvarrow,         'VN=             N_CVARROW ;ON=CVAR ;VD=                                                                 CVARROW  Cloud variance [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cvmcrow,         'VN=             N_CVMCROW ;ON=CVMC ;VD=                         CVMCROW  Field contributing to variance from convection [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cvsgrow,         'VN=             N_CVSGROW ;ON=CFSG ;VD= CVSGROW  Contribution to the variance of the supersaturation variable die to convective process ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_h2o2rol,         'VN=             N_H2O2ROL ;ON=H2OL ;VD=                              H2O2ROL  Target interpolation field for H2O2 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN= H2OL ')
!
  PHYVAR3D(n_h2o2row,         'VN=             N_H2O2ROW ;ON=H2O2 ;VD=                                                H2O2ROW  H2O2 Oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_hno3rol,         'VN=             N_HNO3ROL ;ON=HNOL ;VD=                              HNO3ROL  Target interpolation field for HNO3 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN= HNOL ')
!
  PHYVAR3D(n_hno3row,         'VN=             N_HNO3ROW ;ON=HNO3 ;VD=                                                HNO3ROW  HNO3 Oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_hrlrow,          'VN=              N_HRLROW ;ON=HRL" ;VD=                                                      HRLROW  All-sky thermal heating rate [K/s] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_hrsrow,          'VN=              N_HRSROW ;ON=HRS" ;VD=                                                         HRSROW  All-sky solarheating rate [K/s] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_hrlcrow,         'VN=             N_HRLCROW ;ON=HLCR ;VD=                                                   HRLCROW  Clear-sky thermal heating rate [K/s] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_hrscrow,         'VN=             N_HRSCROW ;ON=HSCR ;VD=                                                     HRSCROW  Clear-sky solar heating rate [K/s] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_nh3rol,          'VN=              N_NH3ROL ;ON=NH3L ;VD=                                NH3ROL  Target interpolation field for NH3 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN= NH3L ')
!
  PHYVAR3D(n_nh3row,          'VN=              N_NH3ROW ;ON= NH3 ;VD=                                                  NH3ROW  NH3 oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_nh4rol,          'VN=              N_NH4ROL ;ON=NH4L ;VD=                                NH4ROL  Target interpolation field for NH4 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN= NH4L ')
!
  PHYVAR3D(n_nh4row,          'VN=              N_NH4ROW ;ON= NH4 ;VD=                                                  NH4ROW  NH4 oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_no3rol,          'VN=              N_NO3ROL ;ON=NO3L ;VD=                                NO3ROL  Target interpolation field for NO3 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN= NO3L ')
!
  PHYVAR3D(n_no3row,          'VN=              N_NO3ROW ;ON= NO3 ;VD=                                                  NO3ROW  NO3 oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_o3rol,           'VN=               N_O3ROL ;ON= O3L ;VD=                                  O3ROL  Target interpolation field for O3 oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN=  O3L ')
!
  PHYVAR3D(n_o3row,           'VN=               N_O3ROW ;ON=  O3 ;VD=                                                            O3ROW  O3 Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_o3crol,          'VN=              N_O3CROL ;ON=O3CL ;VD=                         O3CROL  Target interpolation field for O3C chemical ozone [m3/m3(VMR)]  ;VS=A*'//                C_LEVOZC//'  ;VB=p1 ;IN= O3CL ')
!
  PHYVAR3D(n_o3crow,          'VN=              N_O3CROW ;ON= O3C ;VD=              O3CROW  Chemical ozone concentration used in chemistry and convection [m3/m3(VMR)] ;VS=A*'//                C_LEVOZC//' ;VB=p0' )
!
  PHYVAR3D(n_ohrol,           'VN=               N_OHROL ;ON= OHL ;VD=                                  OHROL  Target interpolation field for OH oxidant [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOX//'  ;VB=p1 ;IN=  OHL ')
!
  PHYVAR3D(n_ohrow,           'VN=               N_OHROW ;ON=  OH ;VD=                                                    OHROW  OH oxidant Concentration [m3/m3(VMR)] ;VS=A*'//                 C_LEVOX//' ;VB=p0' )
!
  PHYVAR3D(n_ometrow,         'VN=             N_OMETROW ;ON=OMET ;VD=                                            OMETROW  Vertical velocity (positive downwards) [Pa] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ozrol,           'VN=               N_OZROL ;ON=  OZ ;VD=                             OZROL  Target interpolation field for radiative ozone [m3/m3(VMR)]  ;VS=A*'//                 C_LEVOZ//'  ;VB=p1 ;IN=   OZ ')
!
  PHYVAR3D(n_ozrow,           'VN=               N_OZROW ;ON= OZL ;VD=                             OZROW  Radiative ozone concentration used in radiation [m3/m3(VMR)] ;VS=A*'//                 C_LEVOZ//' ;VB=p0' )
!
  PHYVAR3D(n_rhrow,           'VN=               N_RHROW ;ON=  RH ;VD=                                                        RHROW  Relative humidity [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_salbrol,         'VN=             N_SALBROL ;ON=SALB ;VD= SALBROL  Instantaneous all-sky solar band-specific surface albedo aggregated over all tiles. [d ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_salbrot,         'VN=             N_SALBROT ;ON=SALT ;VD=                       SALBROT  Tiled all-sky solar band-specific surface albedo [dimensionless] ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_scdnrow,         'VN=             N_SCDNROW ;ON=SCDN ;VD=                              SCDNROW  Shallow cumulus cloud droplet number concentration [1/m3] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sclfrow,         'VN=             N_SCLFROW ;ON=SCLF ;VD=                                         SCLFROW  Shallow cumulus cloud fraction [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_slwcrow,         'VN=             N_SLWCROW ;ON=SLWC ;VD=                                      SLWCROW  Shallow cumulus cloud liquid mixing ratio [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tacnrow,         'VN=             N_TACNROW ;ON=TACN ;VD=                                                    TACNROW  Cloud optical depth [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tbndrol,         'VN=             N_TBNDROL ;ON=TBNL ;VD=       TBNDROL  Number of times temperatures are clipped on a radiative timestep [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tbndrow,         'VN=             N_TBNDROW ;ON=TBND ;VD=  TBNDROW  Average number of times temperatures are clipped over ISRAD timesteps [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ea55rol,         'VN=             N_EA55ROL ;ON=E55L ;VD=     EA55ROL  Instantaneous aerosol extinction optical thickness at 0.55 microns [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ea55row,         'VN=             N_EA55ROW ;ON=EA55 ;VD=          EA55ROW  Average aerosol extinction optical thickness at 0.55 microns  [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_wrkarol,         'VN=             N_WRKAROL ;ON=WRKA ;VD=                        WRKAROL  Vertically integrated aerosol optical thickness [dimensionless] ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_wrkbrol,         'VN=             N_WRKBROL ;ON=WRKB ;VD=                     WRKBROL  Vertically integrated aerosol absorption thickness [dimensionless] ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_zdetrow,         'VN=             N_ZDETROW ;ON=ZDET ;VD=                                      ZDETROW  Convective liquid cloud water detrainment [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sfrcrol,         'VN=             N_SFRCROL ;ON=SF   ;VD= SFRCROL  Ratio of in-cloud over clear-sky tracer mixing ratios from the previous time step.  [d ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_altirow,         'VN=             N_ALTIROW ;ON=ALTI ;VD=                                                     ALTIROW  Average height above sea level [m] ;VS=T                                ;VB=p0' )
!
!     * ftoxrow,ftoyrow - x,y components of oro gw momentum flux.
!     * tdoxrow,tdoyrow - x,y components of oro gw tendencies.
!
!
  PHYVAR3D(n_ftoxrow,         'VN=             N_FTOXROW ;ON=FTOX ;VD=                                          FTOXROW  Net eastward  gravity wave momentum flux [Nm] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ftoyrow,         'VN=             N_FTOYROW ;ON=FTOY ;VD=                                          FTOYROW  Net northward gravity wave momentum flux [Nm] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tdoxrow,         'VN=             N_TDOXROW ;ON=TDOX ;VD=                                           TDOXROW  Net eastward  gravity wave tendency [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tdoyrow,         'VN=             N_TDOYROW ;ON=TDOY ;VD=                                           TDOYROW  Net northward gravity wave tendency [m/sec2] ;VS=T                                ;VB=p0' )
!
IF_BLOCK(options%mam)
 ! ftnerow,ftnwrow - east & west components of non-oro gw momentum flux
 ! ftnyrow         - y components of non-oro gw momentum flux
 ! tdnxrow,tdnyrow - x,y components of non-oro gw tendencies
 ! rhogrow         - density as seen in non-oro scheme
!
  PHYVAR3D(n_ftnerow,         'VN=             N_FTNEROW ;ON=FTNE ;VD=                                 FTNEROW  east component non-oro gravity wave momentum flux [Nm] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ftnwrow,         'VN=             N_FTNWROW ;ON=FTNW ;VD=                                 FTNWROW  west component non-oro gravity wave momentum flux [Nm] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ftnyrow,         'VN=             N_FTNYROW ;ON=FTNY ;VD=                                 FTNYROW  y component of non-oro gravity wave momentum flux [Nm] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tdnxrow,         'VN=             N_TDNXROW ;ON=TDNX ;VD=                                  TDNXROW  x component of non-oro gravity wave tendency [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tdnyrow,         'VN=             N_TDNYROW ;ON=TDNY ;VD=                                  TDNYROW  y component of non-oro gravity wave tendency [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rhogrow,         'VN=             N_RHOGROW ;ON=RHOG ;VD=                                 RHOGROW  density as seen in non-oro gravity wave scheme [kg/m3] ;VS=T                                ;VB=p0' )
!
IF_BLOCK_END
!
!     * Array for in angle from due east to local zonal direction
!     * In the spectral model this is always zero, and so no pack arrays are needed
!     * this row array will be zeroed out in the core routine before physics is called.
!
  PHYVAR2D(n_phierow,         'VN=             N_PHIEROW ;ON=PHIE ;VD= PHIEROW  Orientation angle of due east relative to the local zonal direction for GWD [dimension ;VS=A                                 ;VB=p1 ;IN= PHIE ')
!
!
  PHYVAR2D(n_alphrow,         'VN=             N_ALPHROW ;ON=ALPH ;VD=                                  ALPHROW  Fraction of GWD variance which is 2D [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= ALPH ')
!
  PHYVAR2D(n_begirol,         'VN=             N_BEGIROL ;ON=BEGI ;VD=                    BEGIROL  Net surface energy flux (positive downward) over seaice tile [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_begkrol,         'VN=             N_BEGKROL ;ON=BEGK ;VD=           BEGKROL  Net surface energy flux (positive downward) over unresolved lake tile [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_beglrol,         'VN=             N_BEGLROL ;ON=BEGL ;VD=                     BEGLROL  Net surface energy flux (positive downward) over land tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_begorol,         'VN=             N_BEGOROL ;ON=BEGO ;VD=                BEGOROL  Net surface energy flux (positive downward) over open ocean tile [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_begrol,          'VN=              N_BEGROL ;ON= BEG ;VD=            BEGROL  Net surface energy flux (positive downward) aggregated over all tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bwgirol,         'VN=             N_BWGIROL ;ON=BWGI ;VD=                BWGIROL  Net fresh water flux (positive downward) over seaice tile [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bwgkrol,         'VN=             N_BWGKROL ;ON=BWGK ;VD=      BWGKROL  Net fresh water flux (positive downward) over unresolved lakes tile [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bwglrol,         'VN=             N_BWGLROL ;ON=BWGL ;VD=                 BWGLROL  Net fresh water flux (positive downward) over land tiles [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bwgorol,         'VN=             N_BWGOROL ;ON=BWGO ;VD=            BWGOROL  Net fresh water flux (positive downward) over open ocean tile [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bwgrol,          'VN=              N_BWGROL ;ON= BWG ;VD=        BWGROL  Net fresh water flux (positive downward) aggregated over all tiles [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cbmfrol,         'VN=             N_CBMFROL ;ON=CBML ;VD=                                                          CBMFROL  Cloud base mass flux [Mb/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_chfxrow,         'VN=             N_CHFXROW ;ON=CHFX ;VD=                                  CHFXROW  Liquid water static energy at cloud base [J/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cictrow,         'VN=             N_CICTROW ;ON=CICT ;VD=                                                                 CICTROW  Ice water path [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clbrol,          'VN=              N_CLBROL ;ON=CLBL ;VD= CLBROL  Instantaneous net clear-sky longwave flux at the surface aggregated over all tiles [W/m ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_clbrot,          'VN=              N_CLBROT ;ON=CLBT ;VD=                   CLBROT  Tiled instantaneous net clear-sky longwave flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_cldtrow,         'VN=             N_CLDTROW ;ON=CLDT ;VD=                                           CLDTROW  Average total cloud fraction [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldorol,         'VN=             N_CLDOROL ;ON=CLOL ;VD=       CLDOROL  Instantaneous total cloud fraction above a certain optical depth [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldorow,         'VN=             N_CLDOROW ;ON=CLDO ;VD=             CLDOROW  Average total cloud fraction above a certain optical depth [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldarol,         'VN=             N_CLDAROL ;ON=CLAL ;VD=        CLDAROL  Instantaneous total cloud fraction that is consistent with WRKB [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldarow,         'VN=             N_CLDAROW ;ON=CLDA ;VD=              CLDAROW  Average total cloud fraction that is consistent with WRKB [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clwtrow,         'VN=             N_CLWTROW ;ON=CLWT ;VD=                                                              CLWTROW  Liquid water path [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cqfxrow,         'VN=             N_CQFXROW ;ON=CQFX ;VD=                                   CQFXROW  Total water flux at cumulus cloud base [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_csbrol,          'VN=              N_CSBROL ;ON=CSBL ;VD=  CSBROL  Instantaneous net clear-sky solar flux at the surface aggregated over all tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_csbrot,          'VN=              N_CSBROT ;ON=CSBT ;VD=                      CSBROT  Tiled instantaneous net clear-sky solar flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_csdrol,          'VN=              N_CSDROL ;ON=CSDL ;VD= CSDROL  Instantaneous direct clear-sky solar flux at the surface aggregated over all tiles [W/m ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_csdrot,          'VN=              N_CSDROT ;ON=CSDT ;VD=                                 CSDROT  Tiled direct clear-sky solar flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_csfrol,          'VN=              N_CSFROL ;ON=CSFL ;VD= CSFROL  Instantaneous diffuse clear-sky solar flux at the surface aggregated over all tiles [W/ ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_csfrot,          'VN=              N_CSFROT ;ON=CSFT ;VD=                                CSFROT  Tiled diffuse clear-sky solar flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_cszrol,          'VN=              N_CSZROL ;ON=CSZL ;VD=                                    CSZROL  Instantaneous cosine of zenith angle [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_deltrow,         'VN=             N_DELTROW ;ON=DELT ;VD=          DELTROW  Normalized net slope of 2D ridge for GWD (-1 <= DELTA <= 1)  [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= DELT ')
!
  PHYVAR2D(n_dmsorol,         'VN=             N_DMSOROL ;ON=DMSL ;VD=                                    DMSOROL  Target oceanic DMS concentrations (Kettle) [Kg/Kg]  ;VS=A                                 ;VB=p1 ;IN= DMSL ')
!
  PHYVAR2D(n_dmsorow,         'VN=             N_DMSOROW ;ON=DMSO ;VD=                                    DMSOROW  Current oceanic DMS concentrations (Kettle) [Kg/Kg] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_edmsrol,         'VN=             N_EDMSROL ;ON=EDML ;VD=                                               EDMSROL  Target DMS land emissions [Kg/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= EDML ')
!
  PHYVAR2D(n_edmsrow,         'VN=             N_EDMSROW ;ON=EDMS ;VD=                                               EDMSROW  Current DMS land emissions [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_emisrow,         'VN=             N_EMISROW ;ON=EMIS ;VD=             EMISROW  Instantaneous surface emissivity aggregated over all tiles [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_emisrot,         'VN=             N_EMISROT ;ON=EMIT ;VD=                                               EMISROT  Tiled surface emissivity [dimensionless] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_envrow,          'VN=              N_ENVROW ;ON=  SD ;VD=                                          ENVROW  Sub-grid standard deviation field for GWD [m]  ;VS=A                                 ;VB=p1 ;IN=   SD ')
!
  PHYVAR2D(n_fdlcrow,         'VN=             N_FDLCROW ;ON=FDLC ;VD=  FDLCROW  Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fdlcrot,         'VN=             N_FDLCROT ;ON=FDCT ;VD=                  FDLCROT  Tiled incident clear-sky longwave downward flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR3D(n_fdlrot,          'VN=              N_FDLROT ;ON=FDLT ;VD=                     FDLROT  Tiled incident all-sky longwave downward flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fdlrow,          'VN=              N_FDLROW ;ON= FDL ;VD=     FDLROW  Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flamrol,         'VN=             N_FLAMROL ;ON=FLML ;VD=                       FLAMROL  Instantaneous absorbed all-sky thermal flux in moon layer [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flamrow,         'VN=             N_FLAMROW ;ON=FLAM ;VD=                             FLAMROW  Average absorbed all-sky thermal flux in moon layer [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flanrow,         'VN=             N_FLANROW ;ON=FLAN ;VD=               FLANROW  Average absorption of non-LTE thermal radiation in the atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flanrol,         'VN=             N_FLANROL ;ON=FLNL ;VD=         FLANROL  Instantaneous absorption of non-LTE thermal radiation in the atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flgcrow,         'VN=             N_FLGCROW ;ON=FLGC ;VD=                                      FLGCROW  Net clear-sky longwave flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flgrow,          'VN=              N_FLGROW ;ON= FLG ;VD=                                FLGROW  Average net longwave downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_flgrot,          'VN=              N_FLGROT ;ON=FLGT ;VD=                    FLGROT  Tiled instantaneous net longwave downward flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_flkrrow,         'VN=             N_FLKRROW ;ON=FLKR ;VD= FLKRROW  Fraction of resolved lake in grid cell (this is zero in this model version). [dimensio ;VS=A                                 ;VB=p1 ;IN= FLKR ')
!
  PHYVAR2D(n_flkurow,         'VN=             N_FLKUROW ;ON=FLKU ;VD=                             FLKUROW  Fraction of unresolved lake in grid cell. [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= FLKU ')
!
  PHYVAR2D(n_flndrow,         'VN=             N_FLNDROW ;ON=FLND ;VD=                                        FLNDROW  Fraction of land in grid cell. [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= FLND ')
!
  PHYVAR2D(n_fsamrol,         'VN=             N_FSAMROL ;ON=FSML ;VD=                         FSAMROL  Instantaneous absorbed all-sky solar flux in moon layer [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsamrow,         'VN=             N_FSAMROW ;ON=FSAM ;VD=                               FSAMROW  Average absorbed all-sky solar flux in moon layer [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsanrow,         'VN=             N_FSANROW ;ON=FSAN ;VD=                 FSANROW  Average absorption of non-LTE solar radiation in the atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsanrol,         'VN=             N_FSANROL ;ON=FSNL ;VD=           FSANROL  Instantaneous absorption of non-LTE solar radiation in the atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsdcrow,         'VN=             N_FSDCROW ;ON= CSD ;VD=    FSDCROW  Average direct clear-sky solar flux at the surface aggregated over all tiles [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsdrol,          'VN=              N_FSDROL ;ON=FSDL ;VD= FSDROL  Instantaneous direct solar flux received at the surface aggregated over all tiles [W/m2 ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fsdrot,          'VN=              N_FSDROT ;ON=FSDT ;VD=                    FSDROT  Tiled instantaneous direct solar flux received at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fsdrow,          'VN=              N_FSDROW ;ON= FSD ;VD=                                FSDROW  Average direct solar flux received at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsfrol,          'VN=              N_FSFROL ;ON=FSFL ;VD= FSFROL  Instantaneous diffuse solar flux received at the surface aggregated over all tiles [W/m ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fsfrot,          'VN=              N_FSFROT ;ON=FSFT ;VD=                   FSFROT  Tiled instantaneous diffuse solar flux received at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fsgcrow,         'VN=             N_FSGCROW ;ON=FSGC ;VD=                                         FSGCROW  Net clear-sky solar flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgirol,         'VN=             N_FSGIROL ;ON=FSGI ;VD=         FSGIROL  Average absorbed solar downward flux at the surface of the sea-ice tile [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgorol,         'VN=             N_FSGOROL ;ON=FSGO ;VD=           FSGOROL  Average absorbed solar downward flux at the surface of the ocean tile [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fsgrot,          'VN=              N_FSGROT ;ON=FSGT ;VD=                  FSGROT  Tiled instantaneous absorbed solar downward flux at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fsgrow,          'VN=              N_FSGROW ;ON= FSG ;VD=                              FSGROW  Average absorbed solar downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsirol,          'VN=              N_FSIROL ;ON=FSIL ;VD= FSIROL  Instantaneous near-IR solar flux received at the surface aggregated over all tiles [W/m ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fsirot,          'VN=              N_FSIROT ;ON=FSIT ;VD=                   FSIROT  Tiled instantaneous near-IR solar flux received at the surface [W/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fslorol,         'VN=             N_FSLOROL ;ON=FSLR ;VD= FSLOROL  Instantaneous solar flux at TOA in the overlap region between solar and thermal [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fslorow,         'VN=             N_FSLOROW ;ON=FSLO ;VD=       FSLOROW  Average solar flux at TOA in the overlap region between solar and thermal [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsorow,          'VN=              N_FSOROW ;ON= FSO ;VD=                                         FSOROW  Average TOA Incident Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsrrow,          'VN=              N_FSRROW ;ON= FSR ;VD=                                         FSRROW  Average TOA Outgoing Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsrcrow,         'VN=             N_FSRCROW ;ON=FSRC ;VD=                                       FSRCROW  Average TOA Outgoing Clear-Sky solar flux [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsscrow,         'VN=             N_FSSCROW ;ON=FSSC ;VD=                       FSSCROW  Average incident clear-sky solar incident flux at surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fssrow,          'VN=              N_FSSROW ;ON= FSS ;VD=                              FSSROW  Average incident solar downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsvrol,          'VN=              N_FSVROL ;ON=FSVL ;VD= FSVROL  Instantaneous visible solar flux received at the surface aggregated over all tiles [W/m ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsvrow,          'VN=              N_FSVROW ;ON= FSV ;VD=                               FSVROW  Average visible solar flux received at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fsvrot,          'VN=              N_FSVROT ;ON=FSVT ;VD=                  FSVROT  Tiled instantaneous visible solar flux received at the surface [W/m2s] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR3D(n_fsdbrol,         'VN=             N_FSDBROL ;ON=FSDB ;VD= FSDBROL  Instantaneous all-sky direct solar flux received at the surface aggregated over all ti ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fsdbrot,         'VN=             N_FSDBROT ;ON=FSDX ;VD= FSDBROT  Instantaneous tiled all-sky direct solar flux received at the surface for each tile an ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fsfbrol,         'VN=             N_FSFBROL ;ON=FSFB ;VD= FSFBROL  Instantaneous all-sky diffuse solar flux received at the surface aggregated over all t ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fsfbrot,         'VN=             N_FSFBROT ;ON=FSFX ;VD= FSFBROT  Instantaneous tiled all-sky diffuse solar flux received at the surface for each tile a ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_csdbrol,         'VN=             N_CSDBROL ;ON=CSDB ;VD= CSDBROL  Instantaneous clear-sky direct solar flux received at the surface aggregated over all  ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_csdbrot,         'VN=             N_CSDBROT ;ON=CSDX ;VD= CSDBROT  Instantaneous tiled clear-sky direct solar flux received at the surface for each tile  ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_csfbrol,         'VN=             N_CSFBROL ;ON=CSFB ;VD= CSFBROL  Instantaneous clear-sky diffuse solar flux received at the surface aggregated over all ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_csfbrot,         'VN=             N_CSFBROT ;ON=CSFX ;VD= CSFBROT  Instantaneous tiled clear-sky diffuse solar flux received at the surface for each tile ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fssbrol,         'VN=             N_FSSBROL ;ON=FSSB ;VD= FSSBROL  Instantaneous all-sky solar flux received at the surface aggregated over all tiles for ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fssbrot,         'VN=             N_FSSBROT ;ON=FSSX ;VD= FSSBROT  Instantaneous tiled all-sky solar flux received at the surface for each tile and for e ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fsscbrol,        'VN=            N_FSSCBROL ;ON=FSCB ;VD= FSSCBROL  Instantaneous clear-sky solar flux received at the surface aggregated over all tiles  ;VS=A*'//                   C_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_fsscbrot,        'VN=            N_FSSCBROT ;ON=FSCX ;VD= FSSCBROT  Instantaneous tiled clear-sky solar flux received at the surface for each tile and fo ;VS=A*'//                C_IM_NBS//' ;VB=p0' )
!
  PHYVAR2D(n_gamrow,          'VN=              N_GAMROW ;ON= GAM ;VD=           GAMROW  Aspect ratio of representative ellipse for GWD (0<= GAM <=1) [dimensionless]  ;VS=A                                 ;VB=p1 ;IN=  GAM ')
!
  PHYVAR2D(n_gicnrow,         'VN=             N_GICNROW ;ON=GICN ;VD=                          GICNROW  Fraction of land ice (glacier) in grid cell. [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= GICN ')
!
  PHYVAR2D(n_gtarow,          'VN=              N_GTAROW ;ON= GTA ;VD=                                               GTAROW  Diurnally-averaged ground temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_gtrow,           'VN=               N_GTROW ;ON= GTO ;VD=                          GTROW  Instantaneous ground temperature aggregated over all tiles [K]  ;VS=A                         ;VB=p1 ;IN= GT0 ')
!
  PHYVAR3D(n_gtrot,           'VN=               N_GTROT ;ON= GTT ;VD=                                                             GTROT  Tiled ground temperature [K] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR3D(n_gtrox,           'VN=               N_GTROX ;ON= GTX ;VD=                                   GTROX  Ground temperature averaged over coupling interval [K] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_hflrow,          'VN=              N_HFLROW ;ON= HFL ;VD=                          HFLROW  Latent heat flux from surface into bottom of atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfsrow,          'VN=              N_HFSROW ;ON= HFS ;VD=                        HFSROW  Sensible heat flux from surface into bottom of atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hsearol,         'VN=             N_HSEAROL ;ON=HSEA ;VD=     HSEAROL  Heat flux from air to ocean through overlying snow and ice (positive down)  [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofsgrol,         'VN=             N_OFSGROL ;ON=OFSG ;VD=      OFSGROL  Average solar heat flux absorbed at the surface over the coupling interval [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olrrow,          'VN=              N_OLRROW ;ON= OLR ;VD=                             OLRROW  Average all-sky outgoing terrestial radiation at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olrcrow,         'VN=             N_OLRCROW ;ON=OLRC ;VD=                          OLRCROW  Average clear-sky outgoing terrestial radiation at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_parrol,          'VN=              N_PARROL ;ON= PAR ;VD= PARROL  Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface aggregated ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_parrot,          'VN=              N_PARROT ;ON=PART ;VD= PARROT  Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface for each t ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_pblhrow,         'VN=             N_PBLHROW ;ON=PBLH ;VD=                                            PBLHROW  Height of planetary boundary layer [metres] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pbltrow,         'VN=             N_PBLTROW ;ON=PBLT ;VD=                            PBLTROW  Top of planetary boundary layer level index [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pchfrow,         'VN=             N_PCHFROW ;ON=PCHF ;VD=               PCHFROW  Higher saving frequency deep-convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpcrow,         'VN=             N_PCPCROW ;ON=PCPC ;VD=                                       PCPCROW  Deep convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcprow,          'VN=              N_PCPROW ;ON= PCP ;VD=                                                  PCPROW  Total precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpsrow,         'VN=             N_PCPSROW ;ON=PCPS ;VD=                                    PCPSROW  Shallow convection precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_phisrow,         'VN=             N_PHISROW ;ON=PHIS ;VD=                                                       PHISROW  Surface geopotential. [m2/sec2]  ;VS=A                                 ;VB=p1 ;IN= PHIS ')
!
  PHYVAR2D(n_plhfrow,         'VN=             N_PLHFROW ;ON=PLHF ;VD=                   PLHFROW  Higher saving frequency large-scale precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pmslrol,         'VN=             N_PMSLROL ;ON=PSLL ;VD=                             PMSLROL  Mean sea-level pressure averaged over coupling cycle [hPa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_psarow,          'VN=              N_PSAROW ;ON= PSA ;VD=                                                                  PSAROW  Surface pressure [hPa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pshfrow,         'VN=             N_PSHFROW ;ON=PSHF ;VD=            PSHFROW  Higher saving frequency shallow-convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_psirow,          'VN=              N_PSIROW ;ON= PSI ;VD= PSIROW  Angle that minor axis is rotated from x axis, ie due east) (-PI/2<= PSIM_EAST <= PI/2)  ;VS=A                                 ;VB=p1 ;IN=  PSI ')
!
  PHYVAR2D(n_pwatrom,         'VN=             N_PWATROM ;ON= PWM ;VD=                                                          PWATROM  Monthly-averaged PWAT [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pwatrow,         'VN=             N_PWATROW ;ON=PWAT ;VD=                                                  PWATROW  Atmosphere precipitable water [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfsrow,          'VN=              N_QFSROW ;ON= QFS ;VD=                                 QFSROW  Averaged moisture flux (positive upwards) [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfslrol,         'VN=             N_QFSLROL ;ON=QFSL ;VD= QFSLROL  Averaged moisture flux over land (positive upwards) over coupling interval [Kg/(m2-sec ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfsorol,         'VN=             N_QFSOROL ;ON=QFSO ;VD= QFSOROL  Averaged moisture flux over open ocean (positive upwards) over coupling interval [Kg/( ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfxrow,          'VN=              N_QFXROW ;ON= QFX ;VD=                       QFXROW  Instantaneous surface flux (positive downward) [(Kg/Kg)  (m/sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rainsrol,        'VN=            N_RAINSROL ;ON=RAIL ;VD=                               RAINSROL  Rainfall rate averaged over coupling cycle [Kg/m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sicnrow,         'VN=             N_SICNROW ;ON=SICN ;VD=                                 SICNROW  Sea-ice concentration (current month) [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= SICN ')
!
  PHYVAR2D(n_sicrow,          'VN=              N_SICROW ;ON= SIC ;VD=                                                   SICROW  Sea-ice mass (current month) [Kg/m2]  ;VS=A                                 ;VB=p1 ;IN=  SIC  ')
!
  PHYVAR2D(n_sigxrow,         'VN=             N_SIGXROW ;ON=SIGX ;VD=                                SIGXROW  RMS slope along principle axis for GWD [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= SIGX ')
!
  PHYVAR2D(n_slimrol,         'VN=             N_SLIMROL ;ON=SLIM ;VD= SLIMROL  Derivative of thermal+latent heat+sensible heat fluxes at the sea-ice surface with res ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_slimrlw,         'VN=             N_SLIMRlw ;ON=SPLW ;VD= SLIMRlw  Derivative of thermal (longwave) flux at the sea-ice surface with respect to temperatu ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_slimrsh,         'VN=             N_SLIMRsh ;ON=SPSH ;VD= SLIMRsh  Derivative of sensible heat flux at the sea-ice surface with respect to temperature [W ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_slimrlh,         'VN=             N_SLIMRlh ;ON=SPLH ;VD= SLIMRlh  Derivative of latent heat flux at the sea-ice surface with respect to temperature [W m ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_snorow,          'VN=              N_SNOROW ;ON= SNO ;VD=           SNOROW  Instantaneous snow mass (water equivalent) aggregated over all tiles [Kg/m2]  ;VS=A                                 ;VB=p1 ;IN=  SNO ')
!
  PHYVAR3D(n_snorot,          'VN=              N_SNOROT ;ON=SNOT ;VD=                                      SNOROT  Snow mass (water equivalent) for each tile [Kg/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_snowsrol,        'VN=            N_SNOWSROL ;ON=SNOL ;VD=        SNOWSROL  Snowfall rate (snow-water equivilent)averaged over coupling cycle [Kg/m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sqrow,           'VN=                 QDIAG ;ON=  SQ ;VD=                                      SQROW  Average screen-level (2m) specific humidity [Kg/Kg] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_srhrow,          'VN=              N_SRHROW ;ON= SRH ;VD=                                  SRHROW  Average screen-level relative humidity [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_srhnrow,         'VN=             N_SRHNROW ;ON=SRHN ;VD=                           SRHNROW  Daily minimum screen-level relative humidity [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_srhxrow,         'VN=             N_SRHXROW ;ON=SRHX ;VD=                           SRHXROW  Daily maximum screen-level relative humidity [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_stmnrow,         'VN=             N_STMNROW ;ON=STMN ;VD=                                         STMNROW  Daily minimum screen-level (2m) temperaure [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_stmxrow,         'VN=             N_STMXROW ;ON=STMX ;VD=                                        STMXROW  Daily maximum screen-level (2m) temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_strow,           'VN=                 TDIAG ;ON=  ST ;VD=                                                STROW  Average screen level (2m) temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_surow,           'VN=                 UDIAG ;ON=  SU ;VD=                                        SUROW  Average anemometer-level (10m) zonal wind [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_svrow,           'VN=                 VDIAG ;ON=  SV ;VD=                                   SVROW  Average anemometer-level (10m) meridional wind [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_swarow,          'VN=              N_SWAROW ;ON= SWA ;VD=                                   SWAROW  Average anemometer-level (10m) wind amplitude [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_swarol,          'VN=              N_SWAROL ;ON=SWAL ;VD=            SWAROL  Average anemometer-level (10m) wind amplitude over coupling interval [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_swxrow,          'VN=              N_SWXROW ;ON= SWX ;VD=                            SWXROW  Daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_swxurow,         'VN=             N_SWXUROW ;ON=SWXU ;VD=       SWXUROW  U-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_swxvrow,         'VN=             N_SWXVROW ;ON=SWXV ;VD=       SWXVROW  V-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tcvrow,          'VN=              N_TCVROW ;ON= TCV ;VD=                                           TCVROW  Top of convection level index [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tfxrow,          'VN=              N_TFXROW ;ON= TFX ;VD=                       TFXROW  Instantaneous temperature surface flux (positive down) [K(m/sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ufsrow,          'VN=              N_UFSROW ;ON= UFS ;VD=                                                        UFSROW  Zonal surface wind stress [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ufsrol,          'VN=              N_UFSROL ;ON=UFSL ;VD=                 UFSROL  Zonal surface wind stress (no GWD) averaged over coupling cycle  [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ufsirol,         'VN=             N_UFSIROL ;ON=UFSI ;VD= UFSIROL  Zonal surface wind stress (no GWD) over seaice tile averaged over coupling cycle[N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ufsorol,         'VN=             N_UFSOROL ;ON=UFSO ;VD= UFSOROL  Zonal surface wind stress (no GWD) over open ocean tile averaged over coupling cycle [ ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfsrow,          'VN=              N_VFSROW ;ON= VFS ;VD=                                                   VFSROW  Meridional surface wind stress [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfsrol,          'VN=              N_VFSROL ;ON=VFSL ;VD=             VFSROL  Meridional surface wind stress (no GWD) averaged over coupling cycle [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfsirol,         'VN=             N_VFSIROL ;ON=VFSI ;VD= VFSIROL  Meridional surface wind stress (no GWD) over sea-ice tile averaged over coupling cycle ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfsorol,         'VN=             N_VFSOROL ;ON=VFSO ;VD= VFSOROL  Meridional surface wind stress (no GWD) over open ocean tile averaged over coupling cy ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_rkmrow,          'VN=              N_RKMROW ;ON= RKM ;VD=                                                    RKMROW  Momentum eddy diffusivities [m2/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rkhrow,          'VN=              N_RKHROW ;ON= RKH ;VD=                                                 RKHROW  Temperature eddy diffusivities [m2/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rkqrow,          'VN=              N_RKQROW ;ON= RKQ ;VD=                                                RKQROW  Water vapour eddy diffusivities [m2/sec] ;VS=T                                ;VB=p0' )
!
!     * TKE ADDITIONAL FIELDS.
!
!
  PHYVAR3D(n_tkemrow,         'VN=             N_TKEMROW ;ON=TKEM ;VD=                                       TKEMROW  Turbulent kinetic energy per unit mass [m^2/s^2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_xlmrow,          'VN=              N_XLMROW ;ON= XLM ;VD=                                             XLMROW  Mixing length aggregated over all tiles [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_svarrow,         'VN=             N_SVARROW ;ON=SVAR ;VD=       SVARROW  Standard deviation  of the Mellors supersaturation (defined in statcld5) [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_xlmrot,          'VN=              N_XLMROT ;ON=XLMT ;VD=                                                         XLMROT  Mixing length for each tile [m] ;VS=A*'//               C_IM_ILEV//' ;VB=p0' )
!
!
!     Instantaneous variables for sampling
!
  PHYVAR2D(n_swrol,           'VN=               N_SWROL ;ON= SWI ;VD=                                                         SWROL  Instantaneous wind speed [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_srhrol,          'VN=              N_SRHROL ;ON=SRHI ;VD=                            SRHROL  Instantaneous near-surface Relative Humidity [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcprol,          'VN=              N_PCPROL ;ON=PCPI ;VD=                                    PCPROL  Instantaneous total precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpnrol,         'VN=             N_PCPNROL ;ON=PCNI ;VD=                           PCPNROL  Instantaneous snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpcrol,         'VN=             N_PCPCROL ;ON=PCCI ;VD=                              PCPCROL  Instantaneous convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfsirol,         'VN=             N_QFSIROL ;ON=QFSI ;VD=        QFSIROL  Instantaneous evaporation including Sublimation and Transpiration [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfnrol,          'VN=              N_QFNROL ;ON=QFNI ;VD=                       QFNROL  Instantaneous surface Snow and Ice Sublimation Flux [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfvfrol,         'VN=             N_QFVFROL ;ON=QFVI ;VD=           QFVFROL  Instantaneous sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ufsinstrol,      'VN=          N_UFSINSTROL ;ON=UFII ;VD=                          UFSINSTROL  Instantaneous surface Downward Eastward Wind Stress [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfsinstrol,      'VN=          N_VFSINSTROL ;ON=VFII ;VD=                         VFSINSTROL  Instantaneous surface Downward Northward Wind Stress [N/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hflirol,         'VN=             N_HFLIROL ;ON=HFLI ;VD=                                   HFLIROL  Instantaneous surface Upward Latent Heat Flux [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfsirol,         'VN=             N_HFSIROL ;ON=HFSI ;VD=                                 HFSIROL  Instantaneous surface Upward Sensible Heat Flux [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fdlrol,          'VN=              N_FDLROL ;ON=FDLL ;VD=                FDLROL  Instantaneous downward longwave radiation received at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flgrol,          'VN=              N_FLGROL ;ON=FLGI ;VD=      FLGROL  Instantaneous net Longwave Radiation (subtract from FDL to get upward flux) [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fssrol,          'VN=              N_FSSROL ;ON=FSSI ;VD=                            FSSROL  Instantaneous surface Downwelling Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgrol,          'VN=              N_FSGROL ;ON=FSIG ;VD=                                 FSGROL  Instantaneous solar flux absorbed at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsscrol,         'VN=             N_FSSCROL ;ON=FSCI ;VD=                 FSSCROL  Instantaneous surface Downwelling Clear-Sky Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgcrol,         'VN=             N_FSGCROL ;ON=FGCI ;VD= FSGCROL  Instantaneous surface Upwelling Clear-Sky Shortwave Radiation (subtract from FSSC to g ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fdlcrol,         'VN=             N_FDLCROL ;ON=FLCI ;VD=                  FDLCROL  Instantaneous surface Downwelling Clear-Sky Longwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsorol,          'VN=              N_FSOROL ;ON=FSOI ;VD=                                   FSOROL  Instantaneous TOA Incident Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsrrol,          'VN=              N_FSRROL ;ON=FSRI ;VD=                     FSRROL  Instantaneous Top-of-Atmosphere Outgoing Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olrrol,          'VN=              N_OLRROL ;ON=OLRI ;VD=                                    OLRROL  Instantaneous TOA Outgoing Longwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olrcrol,         'VN=             N_OLRCROL ;ON=OLCI ;VD=                         OLRCROL  Instantaneous TOA Outgoing Clear-Sky Longwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsrcrol,         'VN=             N_FSRCROL ;ON=FRCI ;VD=                        FSRCROL  Instantaneous TOA Outgoing Clear-Sky Shortwave Radiation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pwatirol,        'VN=            N_PWATIROL ;ON=PWTI ;VD=                                                PWATIROL  Instantaneous water Vapor Path [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldtrol,         'VN=             N_CLDTROL ;ON=CLDL ;VD=                                     CLDTROL  Instantaneous total cloud fraction [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clwtrol,         'VN=             N_CLWTROL ;ON=CLWI ;VD=                                    CLWTROL  Instantaneous condensed Water Path (liquid) [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cictrol,         'VN=             N_CICTROL ;ON=CICI ;VD=                                       CICTROL  Instantaneous condensed Water Path (ice) [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_baltrol,         'VN=             N_BALTROL ;ON=BLTI ;VD=                       BALTROL  Instantaneous net Downward Radiative Flux at Top of Model [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pmslirol,        'VN=            N_PMSLIROL ;ON=PSMI ;VD=                                                PMSLIROL  Instantaneous sea Level Pressure [hPa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cdcbrol,         'VN=             N_CDCBROL ;ON=CDCI ;VD=               CDCBROL  Instantaneous fraction of Time Convection Occurs in Cell [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cscbrol,         'VN=             N_CSCBROL ;ON=CSCI ;VD=               CSCBROL  Instantaneous fraction of Time Shallow Convection Occurs [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_gtrol,           'VN=               N_GTROL ;ON= GTL ;VD=                                            GTROL  Ground temperature (next mid-month value) [K] ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_tcdrol,          'VN=              N_TCDROL ;ON=TCDI ;VD=                                        TCDROL  Instantaneous pressure at top of convection [Pa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bcdrol,          'VN=              N_BCDROL ;ON=BCDI ;VD=                                     BCDROL  Instantaneous pressure at bottom of convection [Pa] ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_strol,           'VN=               N_STROL ;ON= STL ;VD=                                          STROL  Instantaneous screen level (2m) temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_surol,           'VN=               N_SUROL ;ON= SUL ;VD=                                  SUROL  Instantaneous anemometer-level (10m) zonal wind [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_svrol,           'VN=               N_SVROL ;ON= SVL ;VD=                             SVROL  Instantaneous anemometer-level (10m) meridional wind [m/sec] ;VS=A                                ;VB=p0' )
!
! Instantaneous 3d fields
!
  PHYVAR3D(n_dmcrol,          'VN=              N_DMCROL ;ON=DMCI ;VD=                           DMCROL  Instantaneous net convective mass flux (up-down) [Kg/(m2-sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_tarol,           'VN=               N_TAROL ;ON= TAI ;VD=                                             TAROL  Instantaneous temperature (from physics) [K] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_uarol,           'VN=               N_UAROL ;ON= UAI ;VD=                                       UAROL  Instantaneous eastward wind (from physics) [m/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_varol,           'VN=               N_VAROL ;ON= VAI ;VD=                                      VAROL  Instantaneous northward wind (from physics) [m/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qarol,           'VN=               N_QAROL ;ON= QAI ;VD=                                   QAROL  Instantaneous specific humidity (from physics) [Kg/Kg] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rhrol,           'VN=               N_RHROL ;ON= RHI ;VD=                           RHROL  Instantaneous relative humidity (from physics) [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_zgrol,           'VN=               N_ZGROL ;ON= ZGI ;VD=                                     ZGROL  Instantaneous geopotential height (from physics) [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rkhrol,          'VN=              N_RKHROL ;ON=RKHI ;VD=                     RKHROL  Instantaneous eddy diffusivity coefficient for temperature [m2/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rkmrol,          'VN=              N_RKMROL ;ON=RKMI ;VD=                        RKMROL  Instantaneous eddy diffusivity coefficient for momentum [m2/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rkqrol,          'VN=              N_RKQROL ;ON=RKQI ;VD=                    RKQROL  Instantaneous eddy diffusivity coefficient for water vapour [m2/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttlcrol,         'VN=             N_TTLCROL ;ON=TLCI ;VD=                                   TTLCROL  Instantaneous clear-sky thermal heating rate [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttscrol,         'VN=             N_TTSCROL ;ON=TSCI ;VD=                                     TTSCROL  Instantaneous clear-sky solar heating rate [K/sec] ;VS=T                                ;VB=p0' )
!
!
  PHYVAR3D(n_ttprol,          'VN=              N_TTPROL ;ON= TTI ;VD=                     TTPROL  Instantaneous total temperature tendency from model physics [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpprol,         'VN=             N_TTPPROL ;ON=TTPI ;VD=                     TTPPROL  Instantaneous temperature tendency from cloud microphysics [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpvrol,         'VN=             N_TTPVROL ;ON=TTVI ;VD=                     TTPVROL  Instantaneous temperature tendency from vertical diffusion [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttplrol,         'VN=             N_TTPLROL ;ON=TTLI ;VD=                        TTPLROL  Instantaneous temperature tendency from thermal heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpsrol,         'VN=             N_TTPSROL ;ON=TTSI ;VD=                          TTPSROL  Instantaneous temperature tendency from solar heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpcrol,         'VN=             N_TTPCROL ;ON=TTCI ;VD=                        TTPCROL  Instantaneous temperature tendency from deep convection [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpmrol,         'VN=             N_TTPMROL ;ON=TTMI ;VD=                     TTPMROL  Instantaneous temperature tendency from shallow convection [K/sec] ;VS=T                                ;VB=p0' )
!
!
  PHYVAR3D(n_qtpcrol,         'VN=             N_QTPCROL ;ON=QTCI ;VD=            QTPCROL  Instantaneous specific humidity tendency from deep convection [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpmrol,         'VN=             N_QTPMROL ;ON=QTMI ;VD=         QTPMROL  Instantaneous specific humidity tendency from shallow convection [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpprol,         'VN=             N_QTPPROL ;ON=QTPI ;VD=         QTPPROL  Instantaneous specific humidity tendency from cloud microphysics [{Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpvrol,         'VN=             N_QTPVROL ;ON=QTVI ;VD=         QTPVROL  Instantaneous specific humidity tendency from vertical diffusion [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtprol,          'VN=              N_QTPROL ;ON= QTI ;VD=         QTPROL  Instantaneous total specific humidity tendency from model physics [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
!
!     * 3-hour save fields.
!
!
  PHYVAR2D(n_cldt3hrow,       'VN=           N_CLDT3HROW ;ON=3H01 ;VD=                                         CLDT3HROW  Average total cloud fraction [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfl3hrow,        'VN=            N_HFL3HROW ;ON=3H02 ;VD=                        HFL3HROW  Latent heat flux from surface into bottom of atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfs3hrow,        'VN=            N_HFS3HROW ;ON=3H03 ;VD=                      HFS3HROW  Sensible heat flux from surface into bottom of atmosphere [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rof3hrol,        'VN=            N_ROF3HROL ;ON=3H04 ;VD=                      ROF3HROL  Total (surface outflow and bottom drainage) runoff [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wgl3hrow,        'VN=            N_WGL3HROW ;ON=3H05 ;VD=                                               WGL3HROW  Soil layer liquid water content [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wgf3hrow,        'VN=            N_WGF3HROW ;ON=3H06 ;VD=                                               WGF3HROW  Soil layer frozen water content [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcp3hrow,        'VN=            N_PCP3HROW ;ON=3H07 ;VD=                                                PCP3HROW  Total precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpc3hrow,       'VN=           N_PCPC3HROW ;ON=3H08 ;VD=                                     PCPC3HROW  Deep convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpl3hrow,       'VN=           N_PCPL3HROW ;ON=3H09 ;VD=                              PCPL3HROW  Large-scale convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcps3hrow,       'VN=           N_PCPS3HROW ;ON=3H10 ;VD=                                  PCPS3HROW  Shallow convective precipitation rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpn3hrow,       'VN=           N_PCPN3HROW ;ON=3H11 ;VD=                                       PCPN3HROW  Snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fdl3hrow,        'VN=            N_FDL3HROW ;ON=3H12 ;VD= FDL3HROW  Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] [ ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fdlc3hrow,       'VN=           N_FDLC3HROW ;ON=3H13 ;VD= FDLC3HROW  Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2 ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flg3hrow,        'VN=            N_FLG3HROW ;ON=3H14 ;VD=                              FLG3HROW  Average net longwave downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fss3hrow,        'VN=            N_FSS3HROW ;ON=3H15 ;VD=                            FSS3HROW  Average incident solar downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fssc3hrow,       'VN=           N_FSSC3HROW ;ON=3H16 ;VD=                     FSSC3HROW  Average incident clear-sky solar incident flux at surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsd3hrow,        'VN=            N_FSD3HROW ;ON=3H17 ;VD=                              FSD3HROW  Average direct solar flux received at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsg3hrow,        'VN=            N_FSG3HROW ;ON=3H18 ;VD=                            FSG3HROW  Average absorbed solar downward flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgc3hrow,       'VN=           N_FSGC3HROW ;ON=3H19 ;VD=                                       FSGC3HROW  Net clear-sky solar flux at the surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sq3hrow,         'VN=             N_SQ3HROW ;ON=3H20 ;VD=                                    SQ3HROW  Average screen-level (2m) specific humidity [Kg/Kg] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_st3hrow,         'VN=             N_ST3HROW ;ON=3H21 ;VD=                                              ST3HROW  Average screen level (2m) temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_su3hrow,         'VN=             N_SU3HROW ;ON=3H22 ;VD=                                      SU3HROW  Average anemometer-level (10m) zonal wind [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sv3hrow,         'VN=             N_SV3HROW ;ON=3H23 ;VD=                                 SV3HROW  Average anemometer-level (10m) meridional wind [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olr3hrow,        'VN=            N_OLR3HROW ;ON=3H24 ;VD=                                 OLR3HROW  All-sky outgoing thermal radiative flux at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsr3hrow,        'VN=            N_FSR3HROW ;ON=3H25 ;VD=                                   FSR3HROW  All-sky outgoing solar radiative flux at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_olrc3hrow,       'VN=           N_OLRC3HROW ;ON=3H26 ;VD=                              OLRC3HROW  Clear-sky outgoing thermal radiative flux at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsrc3hrow,       'VN=           N_FSRC3HROW ;ON=3H27 ;VD=                                FSRC3HROW  Clear-sky outgoing solar radiative flux at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fso3hrow,        'VN=            N_FSO3HROW ;ON=3H28 ;VD=                                           FSO3HROW  Incident solar radiative flux at TOA [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pwat3hrow,       'VN=           N_PWAT3HROW ;ON=3H29 ;VD=                                                           PWAT3HROW  Precipitable water [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clwt3hrow,       'VN=           N_CLWT3HROW ;ON=3H30 ;VD=                         CLWT3HROW  Vertically integrated non-precipitating liquid water [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cict3hrow,       'VN=           N_CICT3HROW ;ON=3H31 ;VD=                            CICT3HROW  Vertically integrated non-precipitating ice water [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pmsl3hrow,       'VN=           N_PMSL3HROW ;ON=3H32 ;VD=                                                              PMSL3HROW  Sea-level pressure [Pa] ;VS=A                                ;VB=p0' )
!
!
!     * Others.
!
  PHYVAR3D(n_iseedrow,        'VN=            N_ISEEDROW ;ON=ISED ;VD=         ISEEDROW  Random Number Generator Seed for McICA cloud parameterization [dimensionless] ;VS=A*'//                     C_4//' ;VB=p0' )
!
!
!     * Lakes.
!
  PHYVAR2D(n_blakrow,         'VN=             N_BLAKROW ;ON=BLAK ;VD=              BLAKROW  Mean light extinction coefficient of unresolved lakes in grid cell [m-1]  ;VS=A                                 ;VB=p1 ;IN= BLAK ')
!
  PHYVAR2D(n_hlakrow,         'VN=             N_HLAKROW ;ON=HLAK ;VD=                                    HLAKROW  Average depth of unresolved lakes in grid cell [m]  ;VS=A                                 ;VB=p1 ;IN= LDEP ')
!
  PHYVAR2D(n_ldmxrow,         'VN=             N_LDMXROW ;ON=LDMX ;VD=                             LDMXROW  Average unresolved lake mixed-layer depth in grid cell [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_llakrow,         'VN=             N_LLAKROW ;ON=LLAK ;VD=                  LLAKROW  Average horizontal length scale of unresolved lakes in grid cell [m]  ;VS=A                                 ;VB=p1 ;IN= LLAK ')
!
  PHYVAR2D(n_lrimrow,         'VN=             N_LRIMROW ;ON=LRIM ;VD=                                   LRIMROW  Average resolved lake-ice mass in grid cell [Kg/m2]  ;VS=A                                 ;VB=p1 ;IN= LRIM ')
!
  PHYVAR2D(n_lrinrow,         'VN=             N_LRINROW ;ON=LRIN ;VD=                       LRINROW  Average resolved lake-ice fraction in grid cell [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= LRIN ')
!
  PHYVAR2D(n_luimrow,         'VN=             N_LUIMROW ;ON=LUIM ;VD=                                 LUIMROW  Average unresolved lake-ice mass in grid cell [Kg/m2]  ;VS=A                                 ;VB=p1 ;IN= LUIM ')
!
  PHYVAR2D(n_luinrow,         'VN=             N_LUINROW ;ON=LUIN ;VD=                     LUINROW  Average unresolved lake-ice fraction in grid cell [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= LUIN ')
!
  PHYVAR2D(n_lzicrow,         'VN=             N_LZICROW ;ON=LZIC ;VD=                                     LZICROW  Average unresolved lake-ice depth in grid cell [m] ;VS=A                                ;VB=p0' )
IF_BLOCK(options%cslm)
!
  PHYVAR2D(n_delurow,         'VN=             N_DELUROW ;ON=DELU ;VD=      DELUROW  Current jump across bottom of mixed layer of unresolved lakes in grid cell[m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_dtmprow,         'VN=             N_DTMPROW ;ON=DTMP ;VD=     DTMPROW  Temperature jump across bottom of mixed layer of unresolved lakes in grid cell [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_expwrow,         'VN=             N_EXPWROW ;ON=EXPW ;VD=                      EXPWROW  Volume expansivity of water of unresolved lakes in grid cell[K-1] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_gredrow,         'VN=             N_GREDROW ;ON=GRED ;VD= GREDROW  Reduced gravity across bottom of mixed layer of unresolved lakes in grid cell [m/(sec2 ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_nlklrow,         'VN=             N_NLKLROW ;ON=NLAK ;VD=             NLKLROW  Number of vertical levels of unresolved lakes in grid cell [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rhomrow,         'VN=             N_RHOMROW ;ON=RHOM ;VD=                   RHOMROW  Mean density of mixed layer of unresolved lakes in grid cell [Kg/m3] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_t0lkrow,         'VN=             N_T0LKROW ;ON=T0LK ;VD=                           T0LKROW  Average unresolved lake surface temperature in grid cell [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tkelrow,         'VN=             N_TKELROW ;ON=TKEL ;VD=          TKELROW  Mean mixed layer TKE per unit mass of unresolved lakes in grid cell [m2/sec2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_tlakrow,         'VN=             N_TLAKROW ;ON=TLAK ;VD=                                        TLAKROW  Temperature profile of unresolved lake tile [K] ;VS=A*'//                 C_NLKLM//' ;VB=p0' )
!
!
  PHYVAR2D(n_flglrow,         'VN=             N_FLGLROW ;ON=FLGL ;VD=            FLGLROW  Average net downward thermal flux over unresolved lakes in grid cell [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fnlrow,          'VN=              N_FNLROW ;ON= FNL ;VD=                 FNLROW  Average snow fraction over unrsolved lakes in grid cell [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsglrow,         'VN=             N_FSGLROW ;ON=FSGL ;VD=              FSGLROW  Average net downward solar flux over unresolved lakes in grid cell [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfclrow,         'VN=             N_HFCLROW ;ON=HFCL ;VD=           HFCLROW  Average Heat transfer through surface of unrsolved lakes in grid cell [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfllrow,         'VN=             N_HFLLROW ;ON=HFLL ;VD=          HFLLROW  Average net upward latent heat flux over unresolved lakes in grid cell [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfslrow,         'VN=             N_HFSLROW ;ON=HFSL ;VD=        HFSLROW  Average net upward sensible heat flux over unresolved lakes in grid cell [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hmflrow,         'VN=             N_HMFLROW ;ON=HMFL ;VD=       HMFLROW  Average energy used in melting/ freezing of ice/water in unresolved lakes [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pilrow,          'VN=              N_PILROW ;ON= PIL ;VD= PILROW  Average total water input (regardless of source) reaching surface of unresolved lakes [ ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qflrow,          'VN=              N_QFLROW ;ON= QFL ;VD=    QFLROW  Average evaporation rate from surface of unresolved lakes in grid cell [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%flake)
!
  PHYVAR2D(n_lshprow,         'VN=             N_LSHPROW ;ON=LSHP ;VD=                                             LSHPROW  Shape factor (thermocline) [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ltavrow,         'VN=             N_LTAVROW ;ON=LTAV ;VD=                                               LTAVROW  Mean temperature of the water column [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_lticrow,         'VN=             N_LTICROW ;ON=LTIC ;VD=                                   LTICROW  Temperature at the snow-ice or air-ice interface [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ltmxrow,         'VN=             N_LTMXROW ;ON=LTMX ;VD=                                                            LTMXROW  Mixed-layer temperature [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ltsnrow,         'VN=             N_LTSNROW ;ON=LTSN ;VD=                                              LTSNROW  Temperature at the air-snow interface [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ltwbrow,         'VN=             N_LTWBROW ;ON=LTWB ;VD=                                 LTWBROW  Temperature at the water-bottom sediment interface [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_lzsnrow,         'VN=             N_LZSNROW ;ON=LZSN ;VD=                                                                     LZSNROW  Snow thickness [m] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
!
!
!     * Emissions.
!
  PHYVAR2D(n_eostrow,         'VN=             N_EOSTROW ;ON=EOST ;VD=                       EOSTROW  Climatological secondary organic aerosol emissions [kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_eostrol,         'VN=             N_EOSTROL ;ON=OSTL ;VD=                      EOSTROL  Climatological secondary organic aerosol emissions [kg/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OSTL ')
!
!
  PHYVAR2D(n_escvrow,         'VN=             N_ESCVROW ;ON=ESCV ;VD=                            ESCVROW  Sulfur dioxide continuous volcanic emissions [Kg/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= ESCV ')
!
  PHYVAR2D(n_ehcvrow,         'VN=             N_EHCVROW ;ON=EHCV ;VD=                         EHCVROW  Maximum emission height for continuous volcanic emissions [m]  ;VS=A                                 ;VB=p1 ;IN= EHCV ')
!
  PHYVAR2D(n_esevrow,         'VN=             N_ESEVROW ;ON=ESEV ;VD=                              ESEVROW  Sulfur dioxide eruptive volcanic emissions [Kg/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= ESEV ')
!
  PHYVAR2D(n_ehevrow,         'VN=             N_EHEVROW ;ON=EHEV ;VD=                                                          EHEVROW  Volcano summit elevation [m]  ;VS=A                                 ;VB=p1 ;IN= EHEV ')
!
IF_BLOCK(options%transient_aerosol_emissions)
!
  PHYVAR3D(n_fbbcrow,         'VN=             N_FBBCROW ;ON=EWAL ;VD=                                FBBCROW  Fraction of wildfire emissions by level [dimensionless] ;VS=A*'//                 C_LEVWF//' ;VB=p0' )
!
  PHYVAR3D(n_fbbcrol,         'VN=             N_FBBCROL ;ON=FWAL ;VD=                               FBBCROL  Fraction of wildfire emissions by level [dimensionless]  ;VS=A*'//                 C_LEVWF//'  ;VB=p1 ;IN= FBBC ')
!
  PHYVAR3D(n_fairrow,         'VN=             N_FAIRROW ;ON=EAIR ;VD=                                FAIRROW  Fraction of aviation emissions by level [dimensionless] ;VS=A*'//                C_LEVAIR//' ;VB=p0' )
!
  PHYVAR3D(n_fairrol,         'VN=             N_FAIRROL ;ON=FAIR ;VD=                               FAIRROL  Fraction of aviation emissions by level [dimensionless]  ;VS=A*'//                C_LEVAIR//'  ;VB=p1 ;IN= FAIR ')
IF_BLOCK(options%emists)
!
  PHYVAR2D(n_sairrow,         'VN=             N_SAIRROW ;ON=SAIR ;VD=                                              SAIRROW  Aviation sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ssfcrow,         'VN=             N_SSFCROW ;ON=SSFC ;VD=                                 SSFCROW  Anthropogenic surface sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sbiorow,         'VN=             N_SBIOROW ;ON=SBIO ;VD=                               SBIOROW  Biomass burning surface sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sshirow,         'VN=             N_SSHIROW ;ON=SSHI ;VD=                                      SSHIROW  Shipping surface sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sstkrow,         'VN=             N_SSTKROW ;ON=SSTK ;VD=                                                 SSTKROW  Stack sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sfirrow,         'VN=             N_SFIRROW ;ON=SFIR ;VD=                                        SFIRROW  Wildfire plume sulfur emissions [kg-S/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sairrol,         'VN=             N_SAIRROL ;ON=SAIP ;VD=                                             SAIRROL  Aviation sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SAIP ')
!
  PHYVAR2D(n_ssfcrol,         'VN=             N_SSFCROL ;ON=SSFP ;VD=                                SSFCROL  Anthropogenic surface sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SSFP ')
!
  PHYVAR2D(n_sbiorol,         'VN=             N_SBIOROL ;ON=SBIP ;VD=                              SBIOROL  Biomass burning surface sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SBIP ')
!
  PHYVAR2D(n_sshirol,         'VN=             N_SSHIROL ;ON=SSHL ;VD=                                     SSHIROL  Shipping surface sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SSHL ')
!
  PHYVAR2D(n_sstkrol,         'VN=             N_SSTKROL ;ON=SSTP ;VD=                                                SSTKROL  Stack sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SSTP ')
!
  PHYVAR2D(n_sfirrol,         'VN=             N_SFIRROL ;ON=SFIP ;VD=                                       SFIRROL  Wildfire plume sulfur emissions [kg-S/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= SFIP ')
!
  PHYVAR2D(n_oairrow,         'VN=             N_OAIRROW ;ON=OAIR ;VD=                                      OAIRROW  Aviation organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_osfcrow,         'VN=             N_OSFCROW ;ON=OSFC ;VD=                         OSFCROW  Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_obiorow,         'VN=             N_OBIOROW ;ON=OBIO ;VD=                       OBIOROW  Biomass burning surface organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_oshirow,         'VN=             N_OSHIROW ;ON=OSHI ;VD=                              OSHIROW  Shipping surface organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ostkrow,         'VN=             N_OSTKROW ;ON=OSTK ;VD=                                         OSTKROW  Stack organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofirrow,         'VN=             N_OFIRROW ;ON=OFIR ;VD=                                OFIRROW  Wildfire plume organic carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_oairrol,         'VN=             N_OAIRROL ;ON=OAIP ;VD=                                     OAIRROL  Aviation organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OAIP ')
!
  PHYVAR2D(n_osfcrol,         'VN=             N_OSFCROL ;ON=OSFP ;VD=                        OSFCROL  Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OSFP ')
!
  PHYVAR2D(n_obiorol,         'VN=             N_OBIOROL ;ON=OBIP ;VD=                      OBIOROL  Biomass burning surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OBIP ')
!
  PHYVAR2D(n_oshirol,         'VN=             N_OSHIROL ;ON=OSHP ;VD=                             OSHIROL  Shipping surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OSHP ')
!
  PHYVAR2D(n_ostkrol,         'VN=             N_OSTKROL ;ON=OSTP ;VD=                                        OSTKROL  Stack organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OSTP ')
!
  PHYVAR2D(n_ofirrol,         'VN=             N_OFIRROL ;ON=OFIP ;VD=                               OFIRROL  Wildfire plume organic carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= OFIP ')
!
  PHYVAR2D(n_bairrow,         'VN=             N_BAIRROW ;ON=BAIR ;VD=                                        BAIRROW  Aviation black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bsfcrow,         'VN=             N_BSFCROW ;ON=BSFC ;VD=                           BSFCROW  Anthropogenic surface black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bbiorow,         'VN=             N_BBIOROW ;ON=BBIO ;VD=                         BBIOROW  Biomass burning surface black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bshirow,         'VN=             N_BSHIROW ;ON=BSHI ;VD=                                BSHIROW  Shipping surface black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bstkrow,         'VN=             N_BSTKROW ;ON=BSTK ;VD=                                           BSTKROW  Stack black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bfirrow,         'VN=             N_BFIRROW ;ON=BFIR ;VD=                                  BFIRROW  Wildfire plume black carbon emissions [kg-C/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bairrol,         'VN=             N_BAIRROL ;ON=BAIP ;VD=                                       BAIRROL  Aviation black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BAIP ')
!
  PHYVAR2D(n_bsfcrol,         'VN=             N_BSFCROL ;ON=BSFP ;VD=                          BSFCROL  Anthropogenic surface black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BSFP ')
!
  PHYVAR2D(n_bbiorol,         'VN=             N_BBIOROL ;ON=BBIP ;VD=                        BBIOROL  Biomass burning surface black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BBIP ')
!
  PHYVAR2D(n_bshirol,         'VN=             N_BSHIROL ;ON=BSHP ;VD=                               BSHIROL  Shipping surface black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BSHP ')
!
  PHYVAR2D(n_bstkrol,         'VN=             N_BSTKROL ;ON=BSTP ;VD=                                          BSTKROL  Stack black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BSTP ')
!
  PHYVAR2D(n_bfirrol,         'VN=             N_BFIRROL ;ON=BFIP ;VD=                                 BFIRROL  Wildfire plume black carbon emissions [kg-C/(m2-sec)]  ;VS=A                                 ;VB=p1 ;IN= BFIP ')
IF_BLOCK_END
IF_BLOCK_END
IF_BLOCK(options%pla .and. options%pfrc)
!
  PHYVAR3D(n_amldfrow,        'VN=            N_AMLDFROW ;ON=AMLK ;VD=                                                                   AMLDFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_amldfrol,        'VN=            N_AMLDFROL ;ON=AMLL ;VD=                                                                   AMLDFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reamfrow,        'VN=            N_REAMFROW ;ON=RAMK ;VD=                                                                   REAMFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reamfrol,        'VN=            N_REAMFROL ;ON=RAML ;VD=                                                                   REAMFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veamfrow,        'VN=            N_VEAMFROW ;ON=VAMK ;VD=                                                                   VEAMFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veamfrol,        'VN=            N_VEAMFROL ;ON=VAML ;VD=                                                                   VEAMFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr1frow,         'VN=             N_FR1FROW ;ON=FR1K ;VD=                                                                    FR1FROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr1frol,         'VN=             N_FR1FROL ;ON=FR1L ;VD=                                                                    FR1FROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr2frow,         'VN=             N_FR2FROW ;ON=FR2K ;VD=                                                                    FR2FROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr2frol,         'VN=             N_FR2FROL ;ON=FR2L ;VD=                                                                    FR2FROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ssldfrow,        'VN=            N_SSLDFROW ;ON=SSLK ;VD=                                                                   SSLDFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ssldfrol,        'VN=            N_SSLDFROL ;ON=SSLL ;VD=                                                                   SSLDFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ressfrow,        'VN=            N_RESSFROW ;ON=RSSK ;VD=                                                                   RESSFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ressfrol,        'VN=            N_RESSFROL ;ON=RSSL ;VD=                                                                   RESSFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vessfrow,        'VN=            N_VESSFROW ;ON=VSSK ;VD=                                                                   VESSFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vessfrol,        'VN=            N_VESSFROL ;ON=VSSL ;VD=                                                                   VESSFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dsldfrow,        'VN=            N_DSLDFROW ;ON=DSLK ;VD=                                                                   DSLDFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dsldfrol,        'VN=            N_DSLDFROL ;ON=DSSL ;VD=                                                                   DSLDFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_redsfrow,        'VN=            N_REDSFROW ;ON=RDSK ;VD=                                                                   REDSFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_redsfrol,        'VN=            N_REDSFROL ;ON=RDSL ;VD=                                                                   REDSFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vedsfrow,        'VN=            N_VEDSFROW ;ON=VDSK ;VD=                                                                   VEDSFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vedsfrol,        'VN=            N_VEDSFROL ;ON=VDSL ;VD=                                                                   VEDSFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcldfrow,        'VN=            N_BCLDFROW ;ON=BCLK ;VD=                                                                   BCLDFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcldfrol,        'VN=            N_BCLDFROL ;ON=BCLL ;VD=                                                                   BCLDFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rebcfrow,        'VN=            N_REBCFROW ;ON=RBCK ;VD=                                                                   REBCFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rebcfrol,        'VN=            N_REBCFROL ;ON=RBCL ;VD=                                                                   REBCFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vebcfrow,        'VN=            N_VEBCFROW ;ON=VBCK ;VD=                                                                   VEBCFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vebcfrol,        'VN=            N_VEBCFROL ;ON=VBCL ;VD=                                                                   VEBCFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ocldfrow,        'VN=            N_OCLDFROW ;ON=OCLK ;VD=                                                                   OCLDFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ocldfrol,        'VN=            N_OCLDFROL ;ON=OCLL ;VD=                                                                   OCLDFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reocfrow,        'VN=            N_REOCFROW ;ON=ROCK ;VD=                                                                   REOCFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reocfrol,        'VN=            N_REOCFROL ;ON=ROCL ;VD=                                                                   REOCFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veocfrow,        'VN=            N_VEOCFROW ;ON=VOCK ;VD=                                                                   VEOCFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veocfrol,        'VN=            N_VEOCFROL ;ON=VOCL ;VD=                                                                   VEOCFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_zcdnfrow,        'VN=            N_ZCDNFROW ;ON=CDNK ;VD=                                                                   ZCDNFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_zcdnfrol,        'VN=            N_ZCDNFROL ;ON=CDNL ;VD=                                                                   ZCDNFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcicfrow,        'VN=            N_BCICFROW ;ON=BCIK ;VD=                                                                   BCICFROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcicfrol,        'VN=            N_BCICFROL ;ON=BCIL ;VD=                                                                   BCICFROL  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR2D(n_bcdpfrow,        'VN=            N_BCDPFROW ;ON=BCDK ;VD=                                                                   BCDPFROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bcdpfrol,        'VN=            N_BCDPFROL ;ON=BCDL ;VD=                                                                   BCDPFROL  Description [units] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
!
!
!     * General tracer arrays.
!
  PHYVAR3D(n_xfsrow,          'VN=              N_XFSROW ;ON=XFxx ;VD=                                 XFSROW  Average surface flux injection of tracer. [Kg/(m2-sec)] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xsfxrol,         'VN=             N_XSFXROL ;ON=XMxx ;VD=  XSFXROL  Specified mid-monthly surface flux injection of any generalized tracer [Kg/(m2-sec)]  ;VS=A*'//                 C_NTRAC//'  ;VB=p1 ;IN= XMxx ')
!
  PHYVAR3D(n_xsfxrow,         'VN=             N_XSFXROW ;ON=XSxx ;VD=                           XSFXROW  Instantaneous surface flux injection of tracer [Kg/(m2-sec)] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xsrfrol,         'VN=             N_XSRFROL ;ON=XLxx ;VD=                      XSRFROL  Average lowest layer tracer amount over coupling interval [Kg/Kg] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xsrfrow,         'VN=             N_XSRFROW ;ON=XKxx ;VD=                          XSRFROW  Average lowest layer tracer amount over save interval [Kg/m3] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtviros,         'VN=             N_XTVIROS ;ON=VSxx ;VD=                                    XTVIROS  Sampled vertically-integrated tracer amount [Kg/m2] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtvirow,         'VN=             N_XTVIROW ;ON=VIxx ;VD=                   XTVIROW  Average vertically-integrated tracer amount over save period [Kg/m2] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtvirom,         'VN=             N_XTVIROM ;ON=VMxx ;VD=                            XTVIROM  Monthly-average vertically-integrated tracer amount [Kg/m2] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
!  * (Diagnostic) Vertical integral of absolute value of hybrid tracer tendencies - only used in spectral core ATM
!
  PHYVAR2D(n_qtpfrom,         'VN=             N_QTPFROM ;ON= QFM ;VD=                                 QTPFROM  Monthly-saved vertically-integrated QTPF [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qtphrom,         'VN=             N_QTPHROM ;ON= QHM ;VD=                                 QTPHROM  Monthly-saved vertically-integrated QTPH [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qtptrom,         'VN=             N_QTPTROM ;ON= QTM ;VD=                              QTPTROM  Monthly-averaged vertically-integrated QTPT [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_xtpfrom,         'VN=             N_XTPFROM ;ON=VFxx ;VD=       XTPFROM  Monthly-average vertically-integrated tracer hole-filling tendency [Kg/(m2-sec)] ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtphrom,         'VN=             N_XTPHROM ;ON=VHxx ;VD= XTPHROM  Monthly-average vertically-integrated tracer conservation correction tendency [Kg/(m2- ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtptrom,         'VN=             N_XTPTROM ;ON=VTxx ;VD= XTPTROM  Monthly-average vertically-integrated absolute value of hybrid tracer tendency [Kg/(m2 ;VS=A*'//                 C_NTRAC//' ;VB=p0' )
!
!     * Land surface scheme arrays.
!
  PHYVAR3D(n_alicrot,         'VN=             N_ALICROT ;ON=ALIC ;VD=       ALICROT  Tiled (land only) weighted near-infrared albedo of CLASS canopy type [fraction]  ;VS=A*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= ALIC ')
!
  PHYVAR3D(n_alvcrot,         'VN=             N_ALVCROT ;ON=ALVC ;VD=            ALVCROT  Tiled (land only) weighted visible albedo of CLASS canopy type) [fraction]  ;VS=A*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= ALVC ')
!
  PHYVAR3D(n_clayrot,         'VN=             N_CLAYROT ;ON=CLAY ;VD=                          CLAYROT  Tiled (land only) amount of clay in soil layer for CLASS [%]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= CLAY ')
!
  PHYVAR3D(n_cmasrot,         'VN=             N_CMASROT ;ON=CMAS ;VD=                            CMASROT  Tiled (land only) canopy mass of CLASS canopy type [Kg/m2]  ;VS=A*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= CMAS ')
!
  PHYVAR3D(n_dzgrow,          'VN=              N_DZGROW ;ON= DZG ;VD=                        DZGROW  Invariant depth of soil layer aggregated over all land tiles [m] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_fcanrot,         'VN=             N_FCANROT ;ON=FCAN ;VD=                      FCANROT  Tiled (land only) areal fraction of CLASS canopy type [fraction]  ;VS=A*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= FCAN ')
!
  PHYVAR3D(n_gflxrow,         'VN=             N_GFLXROW ;ON=GFLX ;VD=                          GFLXROW  Heat flux at the interfaces between soil/bedrock layer [W/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_hfcgrow,         'VN=             N_HFCGROW ;ON=HFCG ;VD=                HFCGROW  Heat transfer through soil layers via percolation and conduction [W/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_hmfgrow,         'VN=             N_HMFGROW ;ON=HMFG ;VD=                    HMFGROW  Energy used in melting/ freezing of ice/water in soil layers [W/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_lamnrot,         'VN=             N_LAMNROT ;ON=LAMN ;VD=        LAMNROT  Tiled (land only) minimum leaf area index of CLASS canopy type [dimensionless]  ;VS=A*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= LAMN ')
!
  PHYVAR3D(n_lamxrot,         'VN=             N_LAMXROT ;ON=LAMX ;VD=        LAMXROT  Tiled (land only) maximum leaf area index of CLASS canopy type [dimensionless]  ;VS=A*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= LAMX ')
!
  PHYVAR3D(n_lnz0rot,         'VN=             N_LNZ0ROT ;ON=LNZ0 ;VD= LNZ0ROT  Tiled (land only) LN of surface roughness length of CLASS canopy type [dimensionless]  ;VS=A*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= LNZ0 ')
!
  PHYVAR3D(n_orgmrot,         'VN=             N_ORGMROT ;ON=ORGM ;VD=                ORGMROT  Tiled (land only) amount of organic matter in soil layer for CLASS [%]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= ORGM ')
!
  PHYVAR3D(n_porgrow,         'VN=             N_PORGROW ;ON=PORG ;VD=           PORGROW  Invariant soil layer porosity aggregated over all land tiles [dimensionless] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_fcaprow,         'VN=             N_FCAPROW ;ON=FCAP ;VD=                   FCAPROW  Invariant soil field capacity aggregated over all land tiles [Kg/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_dlzwrot,         'VN=             N_DLZWROT ;ON=DLZW ;VD=                                                          DLZWROT  Tiled depth of soil layer [m] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_porgrot,         'VN=             N_PORGROT ;ON=PORT ;VD=                                              PORGROT  Tiled soil layer porosity [dimensionless] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thfcrot,         'VN=             N_THFCROT ;ON=FCAT ;VD=                                        THFCROT  Tiled soil layer field capacity [dimensionless] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thlwrot,         'VN=             N_THLWROT ;ON=THLW ;VD=                                      THLWROT  Tiled wilting point soil moisture content [m3/m3] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thrrot,          'VN=              N_THRROT ;ON= THR ;VD=                          THRROT  Tiled liquid water retention capacity for organic soil [m3/m3] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thmrot,          'VN=              N_THMROT ;ON= THM ;VD= THMROT  Tiled residual soil liquid water content remaining after freezing or evaporation [m3/m3 ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_birot,           'VN=               N_BIROT ;ON=  BI ;VD=                       BIROT  Tiled Clapp and Hornberger empirical "b" parameter [dimensionless] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_psisrot,         'VN=             N_PSISROT ;ON=PSIS ;VD=                  PSISROT  Tiled soil moisture matric potential (i.e. suction) at saturation [m] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_grksrot,         'VN=             N_GRKSROT ;ON=GRKS ;VD=                               GRKSROT  Tiled hydraulic conductivity of soil at saturation [m/s] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thrarot,         'VN=             N_THRAROT ;ON=THRA ;VD=                THRAROT  Tiled fractional saturation of soil behind the wetting front [fraction] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_hcpsrot,         'VN=             N_HCPSROT ;ON=HCPS ;VD=                                                HCPSROT  Tiled heat capacity of soil [J/(m3-K)]] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_tcsrot,          'VN=              N_TCSROT ;ON=TCST ;VD=                                  TCSROT  Tiled thermal conductivity of soil particles [W/(m-K)] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_psiwrot,         'VN=             N_PSIWROT ;ON=PSIW ;VD=               PSIWROT  Tiled soil moisture matric potential (i.e. suction) at wilting point [m] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_zbtwrot,         'VN=             N_ZBTWROT ;ON=ZBTW ;VD=                                      ZBTWROT  Tiled depth to permeable bottom of soil layer [m] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_isndrot,         'VN=             N_ISNDROT ;ON=ISND ;VD=     ISNDROT  Integer values of SANDROT used for dealing with soil integer flags [dimensionless] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_qfvgrow,         'VN=             N_QFVGROW ;ON=QFVG ;VD=                   QFVGROW  Water extraction from soil layers due to transpiration [Kg/(m2-sec)] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_rootrot,         'VN=             N_ROOTROT ;ON=ROOT ;VD=                              ROOTROT  Tiled rooting depth (land only) of CLASS canopy type [m]  ;VS=A*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= ROOT ')
!
  PHYVAR3D(n_sandrot,         'VN=             N_SANDROT ;ON=SAND ;VD=                          SANDROT  Tiled amount of sand in soil layer (land only) for CLASS [%]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= SAND ')
!
  PHYVAR3D(n_tgrow,           'VN=               N_TGROW ;ON=  TG ;VD=                  TGROW  Instantaneous soil layer temperature aggregated over all land tiles [K] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_tgrot,           'VN=               N_TGROT ;ON= TGT ;VD=                                                    TGROT  Land tile soil later temperature [K]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= TBAR ')
!
  PHYVAR3D(n_thicrot,         'VN=             N_THICROT ;ON=THIC ;VD=                  THICROT  Land tile soil layer volumetric frozen water content [dimensionless]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= THIC ')
!
  PHYVAR3D(n_thlqrot,         'VN=             N_THLQROT ;ON=THLQ ;VD=                  THLQROT  Land tile soil layer volumetric liquid water content [dimensionless]  ;VS=A*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= THLQ ')
!
  PHYVAR3D(n_wgfrow,          'VN=              N_WGFROW ;ON= WGF ;VD=                                   WGFROW  Instantaneous soil layer frozen water content [Kg/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_wglrow,          'VN=              N_WGLROW ;ON= WGL ;VD=                                   WGLROW  Instantaneous soil layer liquid water content [Kg/m2] ;VS=A*'//                  C_IGND//' ;VB=p0' )
!
!
  PHYVAR2D(n_anrow,           'VN=               N_ANROW ;ON=  AN ;VD=                      ANROW  Instantaneous snow albedo aggregated over all tiles [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_anrot,           'VN=               N_ANROT ;ON= ANT ;VD=                                                        ANROT  Tiled snow albedo [dimensionless] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR3D(n_dpthrot,         'VN=             N_DPTHROT ;ON=DPTT ;VD=                              DPTHROT  Tiled soil depth (land only) in soil layer for CLASS [m]  ;VS=A*'//                  C_NTLD//'  ;VB=p1 ;IN= DPTT ')
!
  PHYVAR3D(n_algdvrot,        'VN=            N_ALGDVROT ;ON=ALDV ;VD=                                           ALGDVROT  Tiled visible albedo of dry soil [fraction] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_algdnrot,        'VN=            N_ALGDNROT ;ON=ALDN ;VD=                                           ALGDNROT  Tiled near-IR albedo of dry soil [fraction] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_algwvrot,        'VN=            N_ALGWVROT ;ON=ALWV ;VD=                                           ALGWVROT  Tiled visible albedo of wet soil [fraction] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_algwnrot,        'VN=            N_ALGWNROT ;ON=ALWN ;VD=                                           ALGWNROT  Tiled near-IR albedo of wet soil [fraction] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_igdrrot,         'VN=             N_IGDRROT ;ON=IGDR ;VD=              IGDRROT  Tiled index of soil layer in which bedrock is encountered [dimensionless] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_dpthrow,         'VN=             N_DPTHROW ;ON=DPTH ;VD=                                DPTHROW  Soil layer depth aggregated over (only) land tiles. [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_drnrot,          'VN=              N_DRNROT ;ON= DRN ;VD= DRNROT  Tiled (land only) drainage factor for CLASS. NOTE that this is currently overwritten by ;VS=A*'//                  C_NTLD//'  ;VB=p1 ;IN=  DRN ')
!
  PHYVAR2D(n_drrow,           'VN=               N_DRROW ;ON=  DR ;VD=                       DRROW  Neutral drag coefficient aggregated over all tiles [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flggrow,         'VN=             N_FLGGROW ;ON=FLGG ;VD=                                           FLGGROW  Net longwave flux across soil surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flgnrow,         'VN=             N_FLGNROW ;ON=FLGN ;VD=                                           FLGNROW  Net longwave flux across snow surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_flgvrow,         'VN=             N_FLGVROW ;ON=FLGV ;VD=                                               FLGVROW  Net longwave flux into vegetation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fnlarow,         'VN=             N_FNLAROW ;ON=FNLA ;VD=                          FNLAROW  Snow fraction over land portion of land tiles [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fnrow,           'VN=               N_FNROW ;ON=  FN ;VD=                                       FNROW  Snow fraction aggregated over all tiles [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_fnrot,           'VN=               N_FNROT ;ON= FNT ;VD=                                                      FNROT  Tiled snow fraction [dimensionless] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_fsggrow,         'VN=             N_FSGGROW ;ON=FSGG ;VD=                                          FSGGROW  Net shortwave flux across soil surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgnrow,         'VN=             N_FSGNROW ;ON=FSGN ;VD=                                          FSGNROW  Net shortwave flux across snow surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fsgvrow,         'VN=             N_FSGVROW ;ON=FSGV ;VD=                                              FSGVROW  Net shortwave flux into vegetation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fvgrow,          'VN=              N_FVGROW ;ON= FVG ;VD=                                     FVGROW  Fraction of canopy over bare ground [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fvnrow,          'VN=              N_FVNROW ;ON= FVN ;VD=                                            FVNROW  Fraction of canopy over snow [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_garow,           'VN=               N_GAROW ;ON=  GA ;VD=                               GAROW  Diagnosed product of drag coefficient and wind speed [m/s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_gsnorow,         'VN=             N_GSNOROW ;ON=GSNO ;VD=                                       GSNOROW  Heat conduction into surface of snow pack [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hblrow,          'VN=              N_HBLROW ;ON= HBL ;VD=                                                HBLROW  Height of atmospheric boundary layer [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfcnrow,         'VN=             N_HFCNROW ;ON=HFCN ;VD=                       HFCNROW  Heat transfer through snow via percolation and conduction [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfcvrow,         'VN=             N_HFCVROW ;ON=HFCV ;VD=                      HFCVROW  Heat transfer to vegetation via precipitation interception [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hflgrow,         'VN=             N_HFLGROW ;ON=HFLG ;VD=                                              HFLGROW  Latent heat flux from soil surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hflnrow,         'VN=             N_HFLNROW ;ON=HFLN ;VD=                                                      HFLNROW  Latent heat flux from snow [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hflvrow,         'VN=             N_HFLVROW ;ON=HFLV ;VD=                                                HFLVROW  Latent heat flux from vegetation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfsgrow,         'VN=             N_HFSGROW ;ON=HFSG ;VD=                                            HFSGROW  Sensible heat flux from soil surface [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfsnrow,         'VN=             N_HFSNROW ;ON=HFSN ;VD=                                                    HFSNROW  Sensible heat flux from snow [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hfsvrow,         'VN=             N_HFSVROW ;ON=HFSV ;VD=                                              HFSVROW  Sensible heat flux from vegetation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hmfnrow,         'VN=             N_HMFNROW ;ON=HMFN ;VD=                      HMFNROW  Energy used in melting/ freezing of ice/water in snow pack [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_hmfvrow,         'VN=             N_HMFVROW ;ON=HMFV ;VD=                     HMFVROW  Energy used in melting/ freezing of ice/water on vegetation [W/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ilmorow,         'VN=             N_ILMOROW ;ON=ILMO ;VD=                                        ILMOROW  Inverse of Monin-Obukhov roughness length [1/m] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_mvrot,           'VN=               N_MVROT ;ON= MVT ;VD=                                         MVROT  Tiled (land only) vegetation canopy mass [Kg/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_mvrow,           'VN=               N_MVROW ;ON=  MV ;VD=              MVROW  Instantaneous vegetation canopy mass aggregated over all land tiles [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pcpnrow,         'VN=             N_PCPNROW ;ON=PCPN ;VD=                                         PCPNROW  Snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_petrow,          'VN=              N_PETROW ;ON= PET ;VD=                                      PETROW  Diagnosed potential evapotranspiration [Kg/(m2-s)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pigrow,          'VN=              N_PIGROW ;ON= PIG ;VD=            PIGROW  Total water input (regardless of source) reaching soil surface [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pinrow,          'VN=              N_PINROW ;ON= PIN ;VD=                  PINROW  Total water input (regardless of source) falling on snow [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pivfrow,         'VN=             N_PIVFROW ;ON=PIVF ;VD=                                         PIVFROW  Frozen water input to vegetation [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pivlrow,         'VN=             N_PIVLROW ;ON=PIVL ;VD=                                         PIVLROW  Liquid water input to vegetation [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfgrow,          'VN=              N_QFGROW ;ON= QFG ;VD=                                        QFGROW  Evaporation rate from soil surface [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfnrow,          'VN=              N_QFNROW ;ON= QFN ;VD=                                        QFNROW  Sublimation rate from snow surface [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfvfrow,         'VN=             N_QFVFROW ;ON=QFVF ;VD=                         QFVFROW  Sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_qfvlrow,         'VN=             N_QFVLROW ;ON=QFVL ;VD=                         QFVLROW  Evaporation rate of liquid water from vegetation [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rhonrow,         'VN=             N_RHONROW ;ON=RHON ;VD=                           RHONROW  Instantaneous snow density aggregated over all tiles [Kg/m3] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_rhonrot,         'VN=             N_RHONROT ;ON=RHNT ;VD=                                                             RHONROT  Tiled snow density [Kg/m3] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_rofbrow,         'VN=             N_ROFBROW ;ON=ROFB ;VD=                                       ROFBROW  Base flow from bottom of soil column [kg/(m2-s)] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_refrot,          'VN=              N_REFROT ;ON=REFT ;VD=                                              REFROT  Tiled effective surface snow grain size[m] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_refrow,          'VN=              N_REFROW ;ON= REF ;VD=           REFROW  Instantaneous effective surface snow grain size aggregated over all tiles [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_bcsnrot,         'VN=             N_BCSNROT ;ON=BCNT ;VD=                            BCSNROT  Tiled concentration of black carbon in surface snow [Kg/m3] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_bcsnrow,         'VN=             N_BCSNROW ;ON=BCSN ;VD= BCSNROW  Instaneous concentration of black carbon in surface snow aggregated over all tiles [Kg ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rofnrow,         'VN=             N_ROFNROW ;ON=ROFN ;VD=                                      ROFNROW  Water flow from bottom of snow pack [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_roforol,         'VN=             N_ROFOROL ;ON=RFOL ;VD=                      ROFOROL  Total overland runoff averaged over coupling period [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_roforow,         'VN=             N_ROFOROW ;ON=ROFO ;VD=                          ROFOROW  Total overland runoff averaged over save period [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rofrol,          'VN=              N_ROFROL ;ON=ROFL ;VD= ROFROL  Total (surface outflow and bottom drainage) runoff averaged over coupling period [Kg/(m ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rofrow,          'VN=              N_ROFROW ;ON= ROF ;VD= ROFROW  Total (surface outflow and bottom drainage) runoff averaged over save period [Kg/(m2-se ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rofsrow,         'VN=             N_ROFSROW ;ON=ROFS ;VD=                                        ROFSROW  Interflow from sides of soil column [kg/(m2-s)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rofvrow,         'VN=             N_ROFVROW ;ON=ROFV ;VD=                        ROFVROW  Total water flow from bottom of vegetation canopy [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_rovgrow,         'VN=             N_ROVGROW ;ON=ROVG ;VD=              ROVGROW  Water flow from bottom of vegetation canopy onto bare soil. [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_skygrow,         'VN=             N_SKYGROW ;ON=SKYG ;VD=                             SKYGROW  Sky view factor for vegetation over ground [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_skynrow,         'VN=             N_SKYNROW ;ON=SKYN ;VD=                               SKYNROW  Sky view factor for vegetation over snow [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_smltrow,         'VN=             N_SMLTROW ;ON=SMLT ;VD=                                                        SMLTROW  Snow melting rate [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_socirot,         'VN=             N_SOCIROT ;ON=SOCI ;VD=                                   SOCIROT  Tiled (land only) soil colour index [dimensionless]  ;VS=A*'//                  C_NTLD//'  ;VB=p1 ;IN= SOCI ')
!
  PHYVAR2D(n_tbasrow,         'VN=             N_TBASROW ;ON=TBAS ;VD=            TBASROW  Instantaneous bedrock temperature aggregated over all land (only) tiles [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_tbasrot,         'VN=             N_TBASROT ;ON=TBST ;VD=                                                          TBASROT  Tiled bedrock temperature [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_tnrow,           'VN=               N_TNROW ;ON=  TN ;VD=                             TNROW  Instantaneous snow temperature aggregated over all tiles [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_tnrot,           'VN=               N_TNROT ;ON= TNT ;VD=                                                               TNROT  Tiled snow temperature [K] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR2D(n_ttrow,           'VN=               N_TTROW ;ON=  GR ;VD=      TTROW  Instantaneous growth index for trees aggregated over all land tiles [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_ttrot,           'VN=               N_TTROT ;ON= TTT ;VD=                                           TTROT  Tiled (land only) growth Index [dimensionless] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_tvrow,           'VN=               N_TVROW ;ON=  TV ;VD=                      TVROW  Instantaneous canopy temperature aggregated over all land tiles [K] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_tvrot,           'VN=               N_TVROT ;ON= TVT ;VD=                                                 TVROT  Tiled (land only) canopy temperature [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_uerow,           'VN=               N_UEROW ;ON=  UE ;VD=                                                           UEROW  Friction velocity of air [m/s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wtabrow,         'VN=             N_WTABROW ;ON=WTAB ;VD=                                                       WTABROW  Depth of water table in soil [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wtrgrow,         'VN=             N_WTRGROW ;ON=WTRG ;VD= WTRGROW  Gains or losses to surface soil water because of freezing of surface water or because  ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wtrnrow,         'VN=             N_WTRNROW ;ON=WTRN ;VD= WTRNROW  Gains or losses to snow pack because of freezing of surface water or because of disapp ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wtrvrow,         'VN=             N_WTRVROW ;ON=WTRV ;VD= WTRVROW  Intercepted water transferred from vegetation canopy to soil or snow because of canopy ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wvfrow,          'VN=              N_WVFROW ;ON= WVF ;VD=         WVFROW  Instantaneous frozen water on vegetation aggregated over all land tiles [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_wvfrot,          'VN=              N_WVFROT ;ON=WVFT ;VD=                                                    WVFROT  Tiled frozen water on canopy [Kg/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_wvlrow,          'VN=              N_WVLROW ;ON= WVL ;VD=             WVLROW  Instantaneous liquid water on canopy aggregated over all land tiles [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_wvlrot,          'VN=              N_WVLROT ;ON=WVLT ;VD=                                                    WVLROT  Tiled liquid water on canopy [Kg/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_znrow,           'VN=               N_ZNROW ;ON=  ZN ;VD=                                                                           ZNROW  Snow depth [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_depbrow,         'VN=             N_DEPBROW ;ON=DEPB ;VD=                        DEPBROW  Instantaneous flux of black carbon at the surface [KG/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_tpndrot,         'VN=             N_TPNDROT ;ON=TPNT ;VD=                                                         TPNDROT  Tiled temperature of ponds [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_zpndrow,         'VN=             N_ZPNDROW ;ON=ZPND ;VD=                                          ZPNDROW  Pond depth aggregated over all land tiles [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_zpndrot,         'VN=             N_ZPNDROT ;ON=ZPNT ;VD=                                                                   ZPNDROT  Tiled pond depth [m] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_tavrot,          'VN=              N_TAVROT ;ON=TAVT ;VD=                         TAVROT  Tiled temperature of air within vegetation canopy space [kg/kg] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_qavrot,          'VN=              N_QAVROT ;ON=QAVT ;VD=                   QAVROT  Tiled specific humidity of air within vegetation canopy space [kg/kg] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR2D(n_wsnorow,         'VN=             N_WSNOROW ;ON=WSNO ;VD=                     WSNOROW  Instantaneous water mass in snow aggregated over all tiles [Kg/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_wsnorot,         'VN=             N_WSNOROT ;ON=WSNT ;VD=                                                       WSNOROT  Tiled water mass in snow [Kg/m2] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
!
  PHYVAR3D(n_farerot,         'VN=             N_FAREROT ;ON=FARE ;VD=                                                  FAREROT  Areal fracton of each tile [fraction] ;VS=A*'//                    C_IM//' ;VB=p0' )
!
  PHYVAR3D(n_tsfsrot,         'VN=             N_TSFSROT ;ON=TSFS ;VD=                               TSFSROT  Ground surface temperature over each CLASSIC subarea [K] ;VS=A*'//                C_NTLD_4//' ;VB=p0' )
IF_BLOCK(options%agcm_ctem)
!
!     * CTEM RELATED VARIABLES
!
!
  PHYVAR3D(n_cfcanrot,        'VN=            N_CFCANROT ;ON=CFCN ;VD=                                          CFCANROT  Fractional coverage of CLASS PFTs [fraction] ;VS=A*'//           C_NTLD_ICANP1//' ;VB=p0' )
!
  PHYVAR3D(n_calvcrot,        'VN=            N_CALVCROT ;ON=CALV ;VD=                                              CALVCROT  Visible albedo for CLASS PFTs [fraction] ;VS=A*'//           C_NTLD_ICANP1//' ;VB=p0' )
!
  PHYVAR3D(n_calicrot,        'VN=            N_CALICROT ;ON=CALI ;VD=                                        CALICROT  Near-infrared albedo for CLASS PFTs [fraction] ;VS=A*'//           C_NTLD_ICANP1//' ;VB=p0' )
!
  PHYVAR3D(n_zolncrot,        'VN=            N_ZOLNCROT ;ON=CZLN ;VD=                                     ZOLNCROT  Log of roughness lenth for CLASS PFTs [fraction ] ;VS=A*'//             C_NTLD_ICAN//' ;VB=p0' )
!
  PHYVAR3D(n_cmascrot,        'VN=            N_CMASCROT ;ON=CMSC ;VD=                                     CMASCROT  Above-ground canopy mass for CLASS PFTs [Kg C/m2] ;VS=A*'//             C_NTLD_ICAN//' ;VB=p0' )
!
  PHYVAR3D(n_rmatcrot,        'VN=            N_RMATCROT ;ON=CRMT ;VD=                  RMATCROT  Fraction of roots in each soil layer for CLASS PFTs [dimensiionless] ;VS=A*'//        C_NTLD_ICAN_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_rtctmrot,        'VN=            N_RTCTMROT ;ON=RTMC ;VD=                    RTCTMROT  Fraction of roots in each soil layer for CTEM PFTs [dimensionless] ;VS=A*'//       C_NTLD_ICTEM_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_ailcrot,         'VN=             N_AILCROT ;ON=CAIL ;VD=                                           AILCROT  Leaf area index (LAI) for CLASS PFTs [m2/m2] ;VS=A*'//             C_NTLD_ICAN//' ;VB=p0' )
!
  PHYVAR3D(n_paicrot,         'VN=             N_PAICROT ;ON=CPAI ;VD=                                          PAICROT  Plant area index (PAI) for CLASS PFTs [m2/m2] ;VS=A*'//             C_NTLD_ICAN//' ;VB=p0' )
!
  PHYVAR3D(n_slaicrot,        'VN=            N_SLAICROT ;ON=CSLA ;VD=                                          SLAICROT  Storage (minimum) LAI for CLASS PFTs [m2/m2] ;VS=A*'//             C_NTLD_ICAN//' ;VB=p0' )
!
  PHYVAR3D(n_fcancrot,        'VN=            N_FCANCROT ;ON=FRAC ;VD=                                 FCANCROT  Fractional coverage of CTEM PFTs for today [fraction] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_todfcrot,        'VN=            N_TODFCROT ;ON=FRAN ;VD=                              TODFCROT  Fractional coverage of CTEM PFTs for next day [fraction] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_ailcgrot,        'VN=            N_AILCGROT ;ON=AILG ;VD=                                                       AILCGROT  Green LAI for CTEM PFTs [m2/m2] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_slairot,         'VN=             N_SLAIROT ;ON=SLAI ;VD=                                                      SLAIROT  Storage LAI for CTEM PFTs [m2/m2] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_co2cg1rot,       'VN=           N_CO2CG1ROT ;ON=ICG1 ;VD= CO2CG1ROT  Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_co2cg2rot,       'VN=           N_CO2CG2ROT ;ON=ICG2 ;VD= CO2CG2ROT  Inter-cellular CO2 concentration for shaded part of leaves for canopy over ground su ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_co2cs1rot,       'VN=           N_CO2CS1ROT ;ON=ICS1 ;VD= CO2CS1ROT  Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_co2cs2rot,       'VN=           N_CO2CS2ROT ;ON=ICS2 ;VD= CO2CS2ROT  Inter-cellular CO2 concentration for shaded part of leaves for canopy over snow sub- ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_ancgrtl,         'VN=             N_ANCGRTL ;ON=ANCG ;VD= ANCGRTL  Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over ground sub-ar ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_ancsrtl,         'VN=             N_ANCSRTL ;ON=ANCS ;VD= ANCSRTL  Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over snow sub-area ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_rmlcgrtl,        'VN=            N_RMLCGRTL ;ON=RMLG ;VD= RMLCGRTL  Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-are ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_rmlcsrtl,        'VN=            N_RMLCSRTL ;ON=RMLS ;VD= RMLCSRTL  Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-are ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
  PHYVAR3D(n_fsnowrtl,        'VN=            N_FSNOWRTL ;ON=FSNA ;VD=                               FSNOWRTL  Daily averaged snow fraction for use by CTEM [fraction] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_tcanortl,        'VN=            N_TCANORTL ;ON=TCNG ;VD=       TCANORTL  Daily averaged canopy temperature over canopy over ground sub-area of CLASS [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_tcansrtl,        'VN=            N_TCANSRTL ;ON=TCNS ;VD=         TCANSRTL  Daily averaged canopy temperature over canopy over snow sub-area of CLASS [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_tartl,           'VN=               N_TARTL ;ON=TAAV ;VD=                                       TARTL  Daily averaged air temperature for use by CTEM [K] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_cfluxcgrot,      'VN=          N_CFLUXCGROT ;ON=CFXS ;VD=              CFLUXCGROT  Aerodynamic resistance over canopy over ground sub-area in CLASS [m/s] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_cfluxcsrot,      'VN=          N_CFLUXCSROT ;ON=CFXG ;VD=                CFLUXCSROT  Aerodynamic resistance over canopy over snow sub-area in CLASS [m/s] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_tbarrtl,         'VN=             N_TBARRTL ;ON=TGAV ;VD=                                    TBARRTL  Daily averaged soil temperature for use by CTEM [K] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
!     Vivek                   's comments, 6 Nov 2020
!     The following four are redundant since they are all set to TBAR in sfcproc2.F
!
  PHYVAR3D(n_tbarcrtl,        'VN=            N_TBARCRTL ;ON=TGCG ;VD=  TBARCRTL  Daily averaged soil temperature over canopy over ground sub-area for use by CTEM [K] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_tbarcsrtl,       'VN=           N_TBARCSRTL ;ON=TGCS ;VD=   TBARCSRTL  Daily averaged soil temperature over canopy over snow sub-area for use by CTEM [K] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_tbargrtl,        'VN=            N_TBARGRTL ;ON=TGAG ;VD=              TBARGRTL  Daily averaged soil temperature over ground sub-area for use by CTEM [K] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_tbargsrtl,       'VN=           N_TBARGSRTL ;ON=TGAS ;VD=               TBARGSRTL  Daily averaged soil temperature over snow sub-area for use by CTEM [K] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
!
  PHYVAR3D(n_thliqcrtl,       'VN=           N_THLIQCRTL ;ON=TLQC ;VD=   THLIQCRTL  Daily averaged liquid soil moisture over canopy over ground/snow sub-areas [m3/m3] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thliqgrtl,       'VN=           N_THLIQGRTL ;ON=TLQG ;VD=               THLIQGRTL  Daily averaged liquid soil moisture over ground/snow sub-areas [m3/m3] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
  PHYVAR3D(n_thicecrtl,       'VN=           N_THICECRTL ;ON=TICC ;VD=   THICECRTL  Daily averaged frozen soil moisture over canopy over ground/snow sub-areas [m3/m3] ;VS=A*'//             C_NTLD_IGND//' ;VB=p0' )
!
!
!     * INVARIANT.
!
!
  PHYVAR2D(n_wetfrow,         'VN=             N_WETFROW ;ON=WETF ;VD=                                   WETFROW  Specified wetland fraction read from file [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wetsrow,         'VN=             N_WETSROW ;ON=WETS ;VD= WETSROW  Specified slope-based max. wetland fraction fromm which dynamic wetland fraction is ca ;VS=A                                 ;VB=p1 ;IN= WETS ')
!
  PHYVAR2D(n_lghtrow,         'VN=             N_LGHTROW ;ON=LGHT ;VD=                                                     LGHTROW  Total lightning [flashes/(m2-yr)]  ;VS=A                                 ;VB=p1 ;IN= LGT1 ')
!
!     * TIME VARYING. READ FROM CTEM RESTART FILE. THE 4-LETTER VARIABLES NAMES ARE THE SAME AS THOSE IN CTEM RESTART FILE
!
!
  PHYVAR3D(n_soilcrot,        'VN=            N_SOILCROT ;ON=CSOC ;VD=                                     SOILCROT  Soil carbon for CTEM PFTs + bare ground [KgC/m2]  ;VS=A*'//          C_NTLD_ICTEMP1//'  ;VB=p1 ;IN= CSOC ')
!
  PHYVAR3D(n_litrcrot,        'VN=            N_LITRCROT ;ON=CLTR ;VD=                                   LITRCROT  Litter carbon for CTEM PFTs + bare ground [KgC/m2]  ;VS=A*'//          C_NTLD_ICTEMP1//'  ;VB=p1 ;IN= CLTR ')
!
  PHYVAR3D(n_rootcrot,        'VN=            N_ROOTCROT ;ON=CRTM ;VD=                                                   ROOTCROT  Root carbon for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= CRTM ')
!
  PHYVAR3D(n_stemcrot,        'VN=            N_STEMCROT ;ON=CSTM ;VD=                                                   STEMCROT  Stem carbon for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= CSTM ')
!
  PHYVAR3D(n_gleafcrot,       'VN=           N_GLEAFCROT ;ON=CGLF ;VD=                                            GLEAFCROT  Green leaf carbon for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= CGLF ')
!
  PHYVAR3D(n_bleafcrot,       'VN=           N_BLEAFCROT ;ON=CBLF ;VD=                                            BLEAFCROT  Brown leaf carbon for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= CBLF ')
!
  PHYVAR3D(n_fallhrot,        'VN=            N_FALLHROT ;ON=HFHL ;VD=                  FALLHROT  Leaf fall or harvest loss for deciduous and crop CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HFHL ')
!
  PHYVAR3D(n_posphrot,        'VN=            N_POSPHROT ;ON=HPAD ;VD= POSPHROT  Days with positive net photosynthesis rate for use in CTEM phenology subroutine [days ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HPAD ')
!
  PHYVAR3D(n_leafsrot,        'VN=            N_LEAFSROT ;ON=HLST ;VD=                                  LEAFSROT  Leaf status of CTEM PFTs for phenology purposes [-]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HLST ')
!
  PHYVAR3D(n_growtrot,        'VN=            N_GROWTROT ;ON=HGEF ;VD=                        GROWTROT  Growth efficiency of CTEM PFTs for mortality [KgC/m2)/(m2/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HGEF ')
!
  PHYVAR3D(n_lastrrot,        'VN=            N_LASTRROT ;ON=HCRT ;VD=                         LASTRROT  Root mass at the end of the last year for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HCRT ')
!
  PHYVAR3D(n_lastsrot,        'VN=            N_LASTSROT ;ON=HCST ;VD=                         LASTSROT  Stem mass at the end of the last year for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HCST ')
!
  PHYVAR3D(n_thisylrot,       'VN=           N_THISYLROT ;ON=HLAI ;VD=                                                     THISYLROT  This year_s maximum LAI [m2/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HLAI ')
!
  PHYVAR3D(n_stemhrot,        'VN=            N_STEMHROT ;ON=HSHL ;VD=                                             STEMHROT  Stem harvest loss for crop PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HSHL ')
!
  PHYVAR3D(n_roothrot,        'VN=            N_ROOTHROT ;ON=HRHL ;VD=                                            ROOTHROT  Root harvest loss for crops PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= HRHL ')
!
  PHYVAR3D(n_tempcrot,        'VN=            N_TEMPCROT ;ON=HTMP ;VD= TEMPCROT  Cold days counter for tracking days below a certain temperature threshold for NDL DCD ;VS=A*'//                C_NTLD_2//'  ;VB=p1 ;IN= HTMP ')
!
  PHYVAR3D(n_ailcbrot,        'VN=            N_AILCBROT ;ON=AILB ;VD=                                                      AILCBROT  Brown LAI for CTEM PFTs [m2/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= AILB ')
!
  PHYVAR3D(n_bmasvrot,        'VN=            N_BMASVROT ;ON=BMSV ;VD=                                          BMASVROT  Above-ground biomass for CTEM PFTs [KgC/m2]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= BMSV ')
!
!     Vivek                   's comment
!     Vegetation height is an output variable but not currently outputted
!
  PHYVAR3D(n_veghrot,         'VN=             N_VEGHROT ;ON=VEGH ;VD=                                                    VEGHROT  Vegetation height for CTEM PFTs [m] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!     Rooting depth is an output variable but not currently outputted
!
  PHYVAR3D(n_rootdrot,        'VN=            N_ROOTDROT ;ON=ROTD ;VD=                                                                 ROOTDROT  95% rooting depth [m] ;VS=A*'//            C_NTLD_ICTEM//' ;VB=p0' )
!
!
  PHYVAR3D(n_prefrot,         'VN=             N_PREFROT ;ON=FCNP ;VD=                          PREFROT  Previous month_s fractional coverage of CTEM PFTs [fraction]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= FCNP ')
!
  PHYVAR3D(n_newfrot,         'VN=             N_NEWFROT ;ON=FCNN ;VD=                              NEWFROT  Next month_s fractional coverage of CTEM PFTs [fraction]  ;VS=A*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= FCNN ')
!
!
  PHYVAR3D(n_cvegrot,         'VN=             N_CVEGROT ;ON=VEGT ;VD=                                              CVEGROT  Grid-averaged vegetation biomass [KgC/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_cdebrot,         'VN=             N_CDEBROT ;ON=DEBT ;VD=                                              CDEBROT  Grid-averaged litter carbon mass [KgC/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_chumrot,         'VN=             N_CHUMROT ;ON=HUMT ;VD=                                                CHUMROT  Grid-averaged soil carbon mass [KgC/m2] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
  PHYVAR3D(n_fcolrot,         'VN=             N_FCOLROT ;ON=FCLT ;VD=                              FCOLROT  Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ;VS=A*'//                  C_NTLD//' ;VB=p0' )
!
!     * CTEM DIAGNOSTIC OUTPUT FIELDS. THE 4-LETTER NAMES USED HERE ARE THE SAME AS IN CTEM OUTPUT FILE _TM
!
!
  PHYVAR2D(n_cvegrow,         'VN=             N_CVEGROW ;ON=CVEG ;VD=                                              CVEGROW  Grid-averaged vegetation biomass [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cdebrow,         'VN=             N_CDEBROW ;ON=CDEB ;VD=                                              CDEBROW  Grid-averaged litter carbon mass [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_chumrow,         'VN=             N_CHUMROW ;ON=CHUM ;VD=                                                CHUMROW  Grid-averaged soil carbon mass [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clairow,         'VN=             N_CLAIROW ;ON=CLAI ;VD=                                                  CLAIROW  Grid-averaged leaf area index [m2/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnprow,         'VN=             N_CFNPROW ;ON=CFNP ;VD=                                CFNPROW  Grid-averaged net primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnerow,         'VN=             N_CFNEROW ;ON=CFNE ;VD=                              CFNEROW  Grid-averaged net ecosystem productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrvrow,         'VN=             N_CFRVROW ;ON=CFRV ;VD=                                 CFRVROW  Grid-averaged autotrophic respiration [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfgprow,         'VN=             N_CFGPROW ;ON=CFGP ;VD=                              CFGPROW  Grid-averaged gross primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnbrow,         'VN=             N_CFNBROW ;ON=CFNB ;VD=                                  CFNBROW  Grid-averaged net biome productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cffvrow,         'VN=             N_CFFVROW ;ON=CFFV ;VD=                             CFFVROW  Grid-averaged fire losses from vegetation [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cffdrow,         'VN=             N_CFFDROW ;ON=CFFD ;VD=                                 CFFDROW  Grid-averaged fire losses from litter [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cflvrow,         'VN=             N_CFLVROW ;ON=CFLV ;VD= CFLVROW  Grid-averaged land use change related combustion losses from vegetation [u-mol CO2/m2. ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfldrow,         'VN=             N_CFLDROW ;ON=CFLD ;VD=           CFLDROW  Grid-averaged land use change related inputs to litter pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cflhrow,         'VN=             N_CFLHROW ;ON=CFLH ;VD=      CFLHROW  Grid-averaged land use change related inputs to soil carbon pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cbrnrow,         'VN=             N_CBRNROW ;ON=CBRN ;VD=                                         CBRNROW  Grid total fractional area burned [percentage] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrhrow,         'VN=             N_CFRHROW ;ON=CFRH ;VD=     CFRHROW  Grid-averaged heterotrophic respiration from the soil carbon pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfhtrow,         'VN=             N_CFHTROW ;ON=CFHT ;VD=   CFHTROW  Grid-averaged humification transfer from litter to soil carbon pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cflfrow,         'VN=             N_CFLFROW ;ON=CFLF ;VD=                                        CFLFROW  Grid-averaged litter fall rate [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrdrow,         'VN=             N_CFRDROW ;ON=CFRD ;VD=          CFRDROW  Grid-averaged heterotrophic respiration from the litter pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrgrow,         'VN=             N_CFRGROW ;ON=CFRG ;VD=                                      CFRGROW  Grid-averaged growth respiration [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrmrow,         'VN=             N_CFRMROW ;ON=CFRM ;VD=                                 CFRMROW  Grid-averaged maintenance respiration [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cvglrow,         'VN=             N_CVGLROW ;ON=CVGL ;VD=                                    CVGLROW  Grid-averaged vegetation biomass in leaves [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cvgsrow,         'VN=             N_CVGSROW ;ON=CVGS ;VD=                                      CVGSROW  Grid-averaged vegetation biomass in stem [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cvgrrow,         'VN=             N_CVGRROW ;ON=CVGR ;VD=                                              CVGRROW  Grid-averaged vegetation in root [KgC/m2] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnlrow,         'VN=             N_CFNLROW ;ON=CFNL ;VD=                           CFNLROW  Grid-averaged leaf net primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnsrow,         'VN=             N_CFNSROW ;ON=CFNS ;VD=                           CFNSROW  Grid-averaged stem net primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfnrrow,         'VN=             N_CFNRROW ;ON=CFNR ;VD=                           CFNRROW  Grid-averaged root net primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!     Vivek                   's comments
!     The following two variables are now obsolete can can be removed
!
  PHYVAR2D(n_ch4hrow,         'VN=             N_CH4HROW ;ON=CH4H ;VD= CH4HROW  Grid-averaged wetland methane emissions based on heterotrophic respiration using speci ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ch4nrow,         'VN=             N_CH4NROW ;ON=CH4N ;VD= CH4NROW  Grid-averaged wetland methane emissions based on net primary productivity using specif ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_wfrarow,         'VN=             N_WFRAROW ;ON=WFRA ;VD=                                      WFRAROW  Dynamically simulated wetland fraction [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cw1drow,         'VN=             N_CW1DROW ;ON=CW1D ;VD= CW1DROW  Grid-averaged wetland methane emissions based on heterotrophic respiration [u-mol CH4- ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cw2drow,         'VN=             N_CW2DROW ;ON=CW2D ;VD= CW2DROW  Grid-averaged wetland methane emissions based on net primary productivity [u-mol CH4-C ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fcolrow,         'VN=             N_FCOLROW ;ON=FCOL ;VD=                              FCOLROW  Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_curfrow,         'VN=             N_CURFROW ;ON=CURF ;VD=                                    CURFROW  Current fractional coverage of CTEM PFts [fraction] ;VS=A*'//                 C_ICTEM//' ;VB=p0' )
!
!     Additional CTEM related CMIp6 output
!
!
  PHYVAR2D(n_brfrrow,         'VN=             N_BRFRROW ;ON=BRFR ;VD=                                                          BRFRROW  Bare soil fraction [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c3crrow,         'VN=             N_C3CRROW ;ON=C3CR ;VD=                                                 C3CRROW  C3 crop fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c4crrow,         'VN=             N_C4CRROW ;ON=C4CR ;VD=                                                   C4CRROW  C4 crop fraction coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_crpfrow,         'VN=             N_CRPFROW ;ON=CRPF ;VD=                                                    CRPFROW  Crop fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c3grrow,         'VN=             N_C3GRROW ;ON=C3GR ;VD=                                                C3GRROW  C3 grass fratcional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c4grrow,         'VN=             N_C4GRROW ;ON=C4GR ;VD=                                                C4GRROW  C4 grass fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_grsfrow,         'VN=             N_GRSFROW ;ON=GRSF ;VD=                                                   GRSFROW  Grass fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bdtfrow,         'VN=             N_BDTFROW ;ON=BDTF ;VD=                               BDTFROW  Broadleaf deciduous trees fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_betfrow,         'VN=             N_BETFROW ;ON=BETF ;VD=                               BETFROW  Broadleaf evergreen trees fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ndtfrow,         'VN=             N_NDTFROW ;ON=NDTF ;VD=                              NDTFROW  Needleleaf deciduous trees fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_netfrow,         'VN=             N_NETFROW ;ON=NETF ;VD=                              NETFROW  Needleleaf evergreen trees fractional coverage [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_treerow,         'VN=             N_TREEROW ;ON=TREE ;VD=                                                TREEROW  Fractional coverage of trees [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vegfrow,         'VN=             N_VEGFROW ;ON=VEGF ;VD=                                           VEGFROW  Fractional coverage of vegetation [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c3pfrow,         'VN=             N_C3PFROW ;ON=C3PF ;VD=                                          C3PFROW  Fractional coverage of all C3 PFTs [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_c4pfrow,         'VN=             N_C4PFROW ;ON=C4PF ;VD=                                          C4PFROW  Fractional coverage of all C4 PFTs [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_clndrow,         'VN=             N_CLNDROW ;ON=CLND ;VD=                CLNDROW  Total carbon over land (live vegetation + dead organic matter) [KgC/m2] ;VS=A                                ;VB=p0' )
!
! Instantaneous output (used for subdaily output)
!
!
  PHYVAR2D(n_cfgprol,         'VN=             N_CFGPROL ;ON=FGPL ;VD=                              CFGPROL  Grid-averaged gross primary productivity [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrvrol,         'VN=             N_CFRVROL ;ON=FRVL ;VD=                 CFRVROL  Grid-averaged autotrophic respiration from vegetation [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrhrol,         'VN=             N_CFRHROL ;ON=FRHL ;VD=         CFRHROL  Grid-averaged heterotrophic respiration from soil carbon pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cfrdrol,         'VN=             N_CFRDROL ;ON=FRDL ;VD=              CFRDROL  Grid-averaged heterotrophic respiration from litter pool [u-mol CO2/m2.s] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
!
  PHYVAR2D(n_vtaurow,         'VN=             N_VTAUROW ;ON=VTAU ;VD=                                    VTAUROW  Explosive volcano optical thickness [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_troprow,         'VN=             N_TROPROW ;ON=TROP ;VD=                                                                  TROPROW  Tropopause height [m] ;VS=A                                ;VB=p0' )
!
IF_BLOCK(options%explvol)
!
  PHYVAR2D(n_vtaurol,         'VN=             N_VTAUROL ;ON=VTAL ;VD=                                   VTAUROL  Target interpolation field for VTAU [dimensionless]  ;VS=A                                 ;VB=p1 ;IN= VTAL ')
!
  PHYVAR3D(n_sw_ext_sa_row,   'VN=       N_SW_EXT_SA_ROW ;ON=SWEx ;VD=         SW_EXT_SA_ROW  Stratospheric aerosol extinction at solar wavelengths from forcing [1/m] ;VS=A*'//             C_LEVSA_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_sw_ext_sa_rol,   'VN=       N_SW_EXT_SA_ROL ;ON=SLEx ;VD=        SW_EXT_SA_ROL  Stratospheric aerosol extinction at solar wavelengths from forcing [1/m]  ;VS=A*'//             C_LEVSA_NBS//'  ;VB=p0')
!
  PHYVAR3D(n_sw_ssa_sa_row,   'VN=       N_SW_SSA_SA_ROW ;ON=SWSx ;VD= SW_SSA_SA_ROW  Stratospheric aerosol single scattering albedo at solar wavelengths from forcing ;VS=A*'//             C_LEVSA_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_sw_ssa_sa_rol,   'VN=       N_SW_SSA_SA_ROL ;ON=SLSx ;VD= SW_SSA_SA_ROL  Stratospheric aerosol single scattering albedo at solar wavelengths from forcing ;VS=A*'//             C_LEVSA_NBS//'  ;VB=p0')
!
  PHYVAR3D(n_sw_g_sa_row,     'VN=         N_SW_G_SA_ROW ;ON=SWGx ;VD=  SW_G_SA_ROW  Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless] ;VS=A*'//             C_LEVSA_NBS//' ;VB=p0' )
!
  PHYVAR3D(n_sw_g_sa_rol,     'VN=         N_SW_G_SA_ROL ;ON=SLGx ;VD= SW_G_SA_ROL  Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless]  ;VS=A*'//             C_LEVSA_NBS//'  ;VB=p0')
!
  PHYVAR3D(n_lw_ext_sa_row,   'VN=       N_LW_EXT_SA_ROW ;ON=LWEx ;VD=       LW_EXT_SA_ROW  Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m] ;VS=A*'//             C_LEVSA_NBL//' ;VB=p0' )
!
  PHYVAR3D(n_lw_ext_sa_rol,   'VN=       N_LW_EXT_SA_ROL ;ON=LLEx ;VD=      LW_EXT_SA_ROL  Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m]  ;VS=A*'//             C_LEVSA_NBL//'  ;VB=p0')
!
  PHYVAR3D(n_lw_ssa_sa_row,   'VN=       N_LW_SSA_SA_ROW ;ON=LWSx ;VD= LW_SSA_SA_ROW  Stratospheric aerosol single scattering albedo at thermal wavelengths from forci ;VS=A*'//             C_LEVSA_NBL//' ;VB=p0' )
!
  PHYVAR3D(n_lw_ssa_sa_rol,   'VN=       N_LW_SSA_SA_ROL ;ON=LLSx ;VD= LW_SSA_SA_ROL  Stratospheric aerosol single scattering albedo at thermal wavelengths from forci ;VS=A*'//             C_LEVSA_NBL//'  ;VB=p0')
!
  PHYVAR3D(n_lw_g_sa_row,     'VN=         N_LW_G_SA_ROW ;ON=LWGx ;VD= LW_G_SA_ROW  Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless ;VS=A*'//             C_LEVSA_NBL//' ;VB=p0' )
!
  PHYVAR3D(n_lw_g_sa_rol,     'VN=         N_LW_G_SA_ROL ;ON=LLGx ;VD= LW_G_SA_ROL  Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless ;VS=A*'//             C_LEVSA_NBL//'  ;VB=p0')
!
  PHYVAR3D(n_w055ext_sa_row,  'VN=      N_W055EXT_SA_ROW ;ON=E055 ;VD= W055_EXT_SA_ROW  Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dim ;VS=A*'//                 C_LEVSA//' ;VB=p0' )
!
  PHYVAR3D(n_w055ext_sa_rol,  'VN=      N_W055EXT_SA_ROL ;ON=EL55 ;VD= W055_EXT_SA_ROL  Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dim ;VS=A*'//                 C_LEVSA//'  ;VB=p1 ;IN= EL55 ')
!
  PHYVAR2D(n_w055tau_sa_row,  'VN=      N_W055TAU_SA_ROW ;ON=W055 ;VD= W055_VTAU_SA_ROW  Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensio ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_w055tau_sa_rol,  'VN=      N_W055TAU_SA_ROL ;ON=WL55 ;VD= W055_VTAU_SA_ROL  Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensio ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_w055gcm_sa_row,  'VN=      N_W055GCM_SA_ROW ;ON=EV55 ;VD=         W055_EXT_GCM_SA_ROW  Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w055gcm_sa_rol,  'VN=      N_W055GCM_SA_ROL ;ON=EM55 ;VD=         W055_EXT_GCM_SA_ROL  Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w110ext_sa_row,  'VN=      N_W110EXT_SA_ROW ;ON=E110 ;VD= W110_EXT_SA_ROW  Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m ;VS=A*'//                 C_LEVSA//' ;VB=p0' )
!
  PHYVAR3D(n_w110ext_sa_rol,  'VN=      N_W110EXT_SA_ROL ;ON=EL11 ;VD= W110_EXT_SA_ROL  Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m ;VS=A*'//                 C_LEVSA//'  ;VB=p1 ;IN= EL11 ')
!
  PHYVAR2D(n_w110tau_sa_row,  'VN=      N_W110TAU_SA_ROW ;ON=W110 ;VD= W110_VTAU_SA_ROW  Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensio ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_w110tau_sa_rol,  'VN=      N_W110TAU_SA_ROL ;ON=WL11 ;VD= W110_VTAU_SA_ROL  Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensio ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_w110gcm_sa_row,  'VN=      N_W110GCM_SA_ROW ;ON=EV11 ;VD=         W110_EXT_GCM_SA_ROW  Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w110gcm_sa_rol,  'VN=      N_W110GCM_SA_ROL ;ON=EM11 ;VD=         W110_EXT_GCM_SA_ROL  Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_pressure_sa_row, 'VN=       PRESSURE_SA_ROW ;ON=PRSP ;VD=              PRESSURE_SA_ROW  Pressure levels for the stratospheric aerosol forcing data [hPa]  ;VS=A*'//                 C_LEVSA//' ;VB=p0' )
!
  PHYVAR3D(n_pressure_sa_rol, 'VN=       PRESSURE_SA_ROL ;ON=PRES ;VD=              PRESSURE_SA_ROL  Pressure levels for the stratospheric aerosol forcing data [hPa]  ;VS=A*'//                 C_LEVSA//' ;VB=p1 ;IN= PRES ')
!
  PHYVAR2D(n_troprol,         'VN=             N_TROPROL ;ON=TROL ;VD=                                               TROPROL  Target interpolation field for TROP [m]  ;VS=A                                ;VB=p1 ;IN= TROL ')
!
  PHYVAR3D(n_sws1_row, 'VN= SWS1_ROW ;ON=SWS1 ;VD=  SWS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWS1 ')
  PHYVAR3D(n_sws2_row, 'VN= SWS2_ROW ;ON=SWS2 ;VD=  SWS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWS2 ')
  PHYVAR3D(n_sws3_row, 'VN= SWS3_ROW ;ON=SWS3 ;VD=  SWS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWS3 ')
  PHYVAR3D(n_sws4_row, 'VN= SWS4_ROW ;ON=SWS4 ;VD=  SWS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWS4 ')

  PHYVAR3D(n_swe1_row, 'VN= SWE1_ROW ;ON=SWE1 ;VD=  SWE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWE1 ')
  PHYVAR3D(n_swe2_row, 'VN= SWE2_ROW ;ON=SWE2 ;VD=  SWE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWE2 ')
  PHYVAR3D(n_swe3_row, 'VN= SWE3_ROW ;ON=SWE3 ;VD=  SWE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWE3 ')
  PHYVAR3D(n_swe4_row, 'VN= SWE4_ROW ;ON=SWE4 ;VD=  SWE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWE4 ')

  PHYVAR3D(n_swg1_row, 'VN= SWG1_ROW ;ON=SWG1 ;VD=  SWG1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWG1 ')
  PHYVAR3D(n_swg2_row, 'VN= SWG2_ROW ;ON=SWG2 ;VD=  SWG2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWG2 ')
  PHYVAR3D(n_swg3_row, 'VN= SWG3_ROW ;ON=SWG3 ;VD=  SWG3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWG3 ')
  PHYVAR3D(n_swg4_row, 'VN= SWG4_ROW ;ON=SWG4 ;VD=  SWG4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= SWG4 ')

  PHYVAR3D(n_lws1_row, 'VN= LWS1_ROW ;ON=LWS1 ;VD=  LWS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS1 ')
  PHYVAR3D(n_lws2_row, 'VN= LWS2_ROW ;ON=LWS2 ;VD=  LWS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS2 ')
  PHYVAR3D(n_lws3_row, 'VN= LWS3_ROW ;ON=LWS3 ;VD=  LWS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS3 ')
  PHYVAR3D(n_lws4_row, 'VN= LWS4_ROW ;ON=LWS4 ;VD=  LWS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS4 ')
  PHYVAR3D(n_lws5_row, 'VN= LWS5_ROW ;ON=LWS5 ;VD=  LWS5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS5 ')
  PHYVAR3D(n_lws6_row, 'VN= LWS6_ROW ;ON=LWS6 ;VD=  LWS6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS6 ')
  PHYVAR3D(n_lws7_row, 'VN= LWS7_ROW ;ON=LWS7 ;VD=  LWS7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS7 ')
  PHYVAR3D(n_lws8_row, 'VN= LWS8_ROW ;ON=LWS8 ;VD=  LWS8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS8 ')
  PHYVAR3D(n_lws9_row, 'VN= LWS9_ROW ;ON=LWS9 ;VD=  LWS9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWS9 ')

  PHYVAR3D(n_lwe1_row, 'VN= LWE1_ROW ;ON=LWE1 ;VD=  LWE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE1 ')
  PHYVAR3D(n_lwe2_row, 'VN= LWE2_ROW ;ON=LWE2 ;VD=  LWE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE2 ')
  PHYVAR3D(n_lwe3_row, 'VN= LWE3_ROW ;ON=LWE3 ;VD=  LWE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE3 ')
  PHYVAR3D(n_lwe4_row, 'VN= LWE4_ROW ;ON=LWE4 ;VD=  LWE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE4 ')
  PHYVAR3D(n_lwe5_row, 'VN= LWE5_ROW ;ON=LWE5 ;VD=  LWE5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE5 ')
  PHYVAR3D(n_lwe6_row, 'VN= LWE6_ROW ;ON=LWE6 ;VD=  LWE6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE6 ')
  PHYVAR3D(n_lwe7_row, 'VN= LWE7_ROW ;ON=LWE7 ;VD=  LWE7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE7 ')
  PHYVAR3D(n_lwe8_row, 'VN= LWE8_ROW ;ON=LWE8 ;VD=  LWE8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE8 ')
  PHYVAR3D(n_lwe9_row, 'VN= LWE9_ROW ;ON=LWE9 ;VD=  LWE9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWE9 ')

  PHYVAR3D(n_lwg1_row, 'VN= LWG1_ROW ;ON=LWG1 ;VD=  LWG1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG1 ')
  PHYVAR3D(n_lwg2_row, 'VN= LWG2_ROW ;ON=LWG2 ;VD=  LWG2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG2 ')
  PHYVAR3D(n_lwg3_row, 'VN= LWG3_ROW ;ON=LWG3 ;VD=  LWG3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG3 ')
  PHYVAR3D(n_lwg4_row, 'VN= LWG4_ROW ;ON=LWG4 ;VD=  LWG4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG4 ')
  PHYVAR3D(n_lwg5_row, 'VN= LWG5_ROW ;ON=LWG5 ;VD=  LWG5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG5 ')
  PHYVAR3D(n_lwg6_row, 'VN= LWG6_ROW ;ON=LWG6 ;VD=  LWG6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG6 ')
  PHYVAR3D(n_lwg7_row, 'VN= LWG7_ROW ;ON=LWG7 ;VD=  LWG7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG7 ')
  PHYVAR3D(n_lwg8_row, 'VN= LWG8_ROW ;ON=LWG8 ;VD=  LWG8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG8 ')
  PHYVAR3D(n_lwg9_row, 'VN= LWG9_ROW ;ON=LWG9 ;VD=  LWG9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1 ;IN= LWG9 ')
IF_BLOCK_END
!
  PHYVAR2D(n_spotrow,         'VN=             N_SPOTROW ;ON=SPOT ;VD=                                      SPOTROW  Fraction of paleo lake bed soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= SPOT ')
!
  PHYVAR2D(n_st01row,         'VN=             N_ST01ROW ;ON=ST01 ;VD=                                               ST01ROW  Fraction of soil type 1 [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST01 ')
!
  PHYVAR2D(n_st02row,         'VN=             N_ST02ROW ;ON=ST02 ;VD=                                        ST02ROW  Fraction of medium grain soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST02 ')
!
  PHYVAR2D(n_st03row,         'VN=             N_ST03ROW ;ON=ST03 ;VD=                                          ST03ROW  Fraction of fine grain soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST03 ')
!
  PHYVAR2D(n_st04row,         'VN=             N_ST04ROW ;ON=ST04 ;VD=                                 ST04ROW  Fraction of coarse-medium grain soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST04 ')
!
  PHYVAR2D(n_st06row,         'VN=             N_ST06ROW ;ON=ST06 ;VD=                                   ST06ROW  Fraction of fine-medium grain soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST06 ')
!
  PHYVAR2D(n_st13row,         'VN=             N_ST13ROW ;ON=ST13 ;VD=                                     ST13ROW  Fraction of Asian taklimakan soil [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST13 ')
!
  PHYVAR2D(n_st14row,         'VN=             N_ST14ROW ;ON=ST14 ;VD=                                         ST14ROW  Fraction of Asian loess soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST14 ')
!
  PHYVAR2D(n_st15row,         'VN=             N_ST15ROW ;ON=ST15 ;VD=                                         ST15ROW  Fraction of Gobi desert soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST15 ')
!
  PHYVAR2D(n_st16row,         'VN=             N_ST16ROW ;ON=ST16 ;VD=                           ST16ROW  Fraction of Asian desert and sandland soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST16 ')
!
  PHYVAR2D(n_st17row,         'VN=             N_ST17ROW ;ON=ST17 ;VD=                                         ST17ROW  Fraction of Asian mixed soils [dimensionless]  ;VS=A                                ;VB=p1 ;IN= ST17 ')
!
  PHYVAR2D(n_suz0row,         'VN=             N_SUZ0ROW ;ON=SUZ0 ;VD=                                              SUZ0ROW  Aerodynamic surface roughness length [cm] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_suz0rol,         'VN=             N_SUZ0ROL ;ON=UZ0L ;VD=                            SUZ0ROL  Mid-month target aerodynamic surface roughness length [cm]  ;VS=A                                ;VB=p1 ;IN= UZ0L ')
!
  PHYVAR2D(n_pdsfrow,         'VN=             N_PDSFROW ;ON=PDSF ;VD=                           PDSFROW  Climatological potential dust areal fraction [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_pdsfrol,         'VN=             N_PDSFROL ;ON=PDSL ;VD=         PDSFROL  Climatological mid-month target potential dust areal fraction [dimensionless]  ;VS=A                                ;VB=p1 ;IN= PDSL ')
IF_BLOCK(options%rad_flux_profs)
!! Note that for vertical profiles
!! Level 1 is the top of atmosphere
!! Level 2 is the top of the model
!! Level ILEV+2 is the surface
!
  PHYVAR3D(n_fsaurow,         'VN=             N_FSAUROW ;ON=FSAU ;VD=                  FSAUROW  Average upward all-sky shortwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fsadrow,         'VN=             N_FSADROW ;ON=FSAD ;VD=                FSADROW  Average downward all-sky shortwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flaurow,         'VN=             N_FLAUROW ;ON=FLAU ;VD=                   FLAUROW  Average upward all-sky longwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fladrow,         'VN=             N_FLADROW ;ON=FLAD ;VD=                 FLADROW  Average downward all-sky longwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fscurow,         'VN=             N_FSCUROW ;ON=FSCU ;VD=                FSCUROW  Average upward clear-sky shortwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fscdrow,         'VN=             N_FSCDROW ;ON=FSCD ;VD=              FSCDROW  Average downward clear-sky shortwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flcurow,         'VN=             N_FLCUROW ;ON=FLCU ;VD=                 FLCUROW  Average upward clear-sky longwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flcdrow,         'VN=             N_FLCDROW ;ON=FLCD ;VD=               FLCDROW  Average downward clear-sky longwave flux profile over save period [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
IF_BLOCK_END
!
  PHYVAR3D(n_fsaurol,         'VN=             N_FSAUROL ;ON=SAUL ;VD=                             FSAUROL  Instantaneous upward all-sky shortwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fsadrol,         'VN=             N_FSADROL ;ON=SADL ;VD=                           FSADROL  Instantaneous downward all-sky shortwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flaurol,         'VN=             N_FLAUROL ;ON=LAUL ;VD=                              FLAUROL  Instantaneous upward all-sky longwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fladrol,         'VN=             N_FLADROL ;ON=LADL ;VD=                            FLADROL  Instantaneous downward all-sky longwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fscurol,         'VN=             N_FSCUROL ;ON=SCUL ;VD=                           FSCUROL  Instantaneous upward clear-sky shortwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_fscdrol,         'VN=             N_FSCDROL ;ON=SCDL ;VD=                         FSCDROL  Instantaneous downward clear-sky shortwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flcurol,         'VN=             N_FLCUROL ;ON=LCUL ;VD=                            FLCUROL  Instantaneous upward clear-sky longwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
  PHYVAR3D(n_flcdrol,         'VN=             N_FLCDROL ;ON=LCDL ;VD=                          FLCDROL  Instantaneous downward clear-sky longwave flux profile [W/m2] ;VS=A*'//                C_ILEVP2//' ;VB=p0' )
!
IF_BLOCK(options%radforce)
!
!
  PHYVAR3D(n_fsaurow_r,       'VN=           N_FSAUROW_R ;ON=SAUx ;VD=              FSAUROW_R  Average upward all-sky shortwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsadrow_r,       'VN=           N_FSADROW_R ;ON=SADx ;VD=            FSADROW_R  Average downward all-sky shortwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flaurow_r,       'VN=           N_FLAUROW_R ;ON=LAUx ;VD=               FLAUROW_R  Average upward all-sky longwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fladrow_r,       'VN=           N_FLADROW_R ;ON=LADx ;VD=             FLADROW_R  Average downward all-sky longwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fscurow_r,       'VN=           N_FSCUROW_R ;ON=SCUx ;VD=            FSCUROW_R  Average upward clear-sky shortwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fscdrow_r,       'VN=           N_FSCDROW_R ;ON=SCDx ;VD=          FSCDROW_R  Average downward clear-sky shortwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flcurow_r,       'VN=           N_FLCUROW_R ;ON=LCUx ;VD=             FLCUROW_R  Average upward clear-sky longwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flcdrow_r,       'VN=           N_FLCDROW_R ;ON=LCDx ;VD=           FLCDROW_R  Average downward clear-sky longwave flux profile over save interval [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsaurol_r,       'VN=           N_FSAUROL_R ;ON=RF1x ;VD=                           FSAUROL_R  Instantaneous upward all-sky shortwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsadrol_r,       'VN=           N_FSADROL_R ;ON=RF2x ;VD=                         FSADROL_R  Instantaneous downward all-sky shortwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flaurol_r,       'VN=           N_FLAUROL_R ;ON=RF3x ;VD=                            FLAUROL_R  Instantaneous upward all-sky longwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fladrol_r,       'VN=           N_FLADROL_R ;ON=RF4x ;VD=                          FLADROL_R  Instantaneous downward all-sky longwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fscurol_r,       'VN=           N_FSCUROL_R ;ON=RF5x ;VD=                         FSCUROL_R  Instantaneous upward clear-sky shortwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fscdrol_r,       'VN=           N_FSCDROL_R ;ON=RF6x ;VD=                       FSCDROL_R  Instantaneous downward clear-sky shortwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flcurol_r,       'VN=           N_FLCUROL_R ;ON=RF7x ;VD=                          FLCUROL_R  Instantaneous upward clear-sky longwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flcdrol_r,       'VN=           N_FLCDROL_R ;ON=RF8x ;VD=                        FLCDROL_R  Instantaneous downward clear-sky longwave flux profile [W/m2] ;VS=A*'//           C_ILEVP2_NRFP//' ;VB=p0' )
!
!
  PHYVAR3D(n_rdtrow_r,        'VN=            N_RDTROW_R ;ON= DTx ;VD= RDTROW_R  Adjustment of stratospheric temperature for radiative forcing calculations at current ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_rdtrol_r,        'VN=            N_RDTROL_R ;ON=DTLx ;VD= RDTROL_R  Adjustment of stratospheric temperature for radiative forcing calculations at next ti ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_rdtrom_r,        'VN=            N_RDTROM_R ;ON=DTMx ;VD= RDTROM_R  Adjustment of stratospheric temperature for radiative forcing calculations at previou ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_hrsrow_r,        'VN=            N_HRSROW_R ;ON=HRSx ;VD=                           HRSROW_R  HRS  from diagnostic radiative transfer calculation [K/sec] ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_hrlrow_r,        'VN=            N_HRLROW_R ;ON=HRLx ;VD=                           HRLROW_R  HRL  from diagnostic radiative transfer calculation [K/sec] ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_hrscrow_r,       'VN=           N_HRSCROW_R ;ON=HSCx ;VD=                          HRSCROW_R  HRSC from diagnostic radiative transfer calculation [K/sec] ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_hrlcrow_r,       'VN=           N_HRLCROW_R ;ON=HLCx ;VD=                          HRLCROW_R  HRLC from diagnostic radiative transfer calculation [K/sec] ;VS=T*'//                  C_NRFP//' ;VB=p0' )
!
!
  PHYVAR3D(n_fsgrol_r,        'VN=            N_FSGROL_R ;ON=FSGx ;VD=                            FSGROL_R  FSG  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_csbrol_r,        'VN=            N_CSBROL_R ;ON=FCSx ;VD=                            CSBROL_R  CSB  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fssrol_r,        'VN=            N_FSSROL_R ;ON=FSSx ;VD=                            FSSROL_R  FSS  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsscrol_r,       'VN=           N_FSSCROL_R ;ON=FSCx ;VD=                           FSSCROL_R  FSSC from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_clbrol_r,        'VN=            N_CLBROL_R ;ON=FCLx ;VD=                            CLBROL_R  CLB  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flgrol_r,        'VN=            N_FLGROL_R ;ON=FLGx ;VD=                            FLGROL_R  FLG  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fdlrol_r,        'VN=            N_FDLROL_R ;ON=FDLx ;VD=                            FDLROL_R  FDL  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fdlcrol_r,       'VN=           N_FDLCROL_R ;ON=FLCx ;VD=                           FDLCROL_R  FDLC from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsrrol_r,        'VN=            N_FSRROL_R ;ON=FSRx ;VD=                            FSRROL_R  FSR  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsrcrol_r,       'VN=           N_FSRCROL_R ;ON=FRCx ;VD=                           FSRCROL_R  FSRC from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsorol_r,        'VN=            N_FSOROL_R ;ON=FSOx ;VD=                            FSOROL_R  FSO  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_olrrol_r,        'VN=            N_OLRROL_R ;ON=OLRx ;VD=                            OLRROL_R  OLR  from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_olrcrol_r,       'VN=           N_OLRCROL_R ;ON=OLCx ;VD=                           OLRCROL_R  OLRC from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fslorol_r,       'VN=           N_FSLOROL_R ;ON=FSLx ;VD=                           FSLOROL_R  FSLO from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//                  C_NRFP//' ;VB=p0' )
!
!
  PHYVAR3D(n_csbrot_r,        'VN=            N_CSBROT_R ;ON=TCSx ;VD=                            CSBROT_R  CSBT from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//               C_IM_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_clbrot_r,        'VN=            N_CLBROT_R ;ON=TCLx ;VD=                            CLBROT_R  CLBT from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//               C_IM_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_fsgrot_r,        'VN=            N_FSGROT_R ;ON=TASx ;VD=                            FSGROT_R  FSGT from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//               C_IM_NRFP//' ;VB=p0' )
!
  PHYVAR3D(n_flgrot_r,        'VN=            N_FLGROT_R ;ON=TALx ;VD=                            FLGROT_R  FLGT from diagnostic radiative transfer calculation [W/m2] ;VS=A*'//               C_IM_NRFP//' ;VB=p0' )
!
  PHYVAR2D(n_kthrol,          'VN=              N_KTHROL ;ON=KTHL ;VD=                                   KTHROL  Model level closest to the tropopause [dimensionless] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%tprhs)
!
  PHYVAR3D(n_ttprow,          'VN=              N_TTPROW ;ON= TTP ;VD=                                              TTPROW  Total physics temperature tendency [K/sec] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%qprhs)
!
  PHYVAR3D(n_qtprow,          'VN=              N_QTPROW ;ON= QTP ;VD=                                           QTPROW  Total physics moisture tendency [Kg/(m2-sec)] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%uprhs)
!
  PHYVAR3D(n_utprow,          'VN=              N_UTPROW ;ON= UTP ;VD=                                                      UTPROW  Total zonal wind tendency [m/sec2] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%vprhs)
!
  PHYVAR3D(n_vtprow,          'VN=              N_VTPROW ;ON= VTP ;VD=                                                 VTPROW  Total meridional wind tendency [m/sec2] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%qconsav)
!
  PHYVAR3D(n_qaddrow,         'VN=             N_QADDROW ;ON=QADD ;VD= QADDROW  Mean and variance of vertical integral of physics moisture sources/sinks [Kg/(m2-sec)] ;VS=A*'//                     C_2//' ;VB=p0' )
!
  PHYVAR3D(n_qtphrow,         'VN=             N_QTPHROW ;ON=QTPH ;VD=          QTPHROW  Mean and variance of vertical integral of moisture conservation [Kg/(m2-sec)] ;VS=A*'//                     C_2//' ;VB=p0' )
!
  PHYVAR3D(n_qtpfrow,         'VN=             N_QTPFROW ;ON=QTPF ;VD=                                    QTPFROW  Specific humidity due to hole-filling [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%tprhsc)
!
  PHYVAR3D(n_ttpcrow,         'VN=             N_TTPCROW ;ON=TTPC ;VD=                            TTPCROW  Physics temperature tendency due to deep convection [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpkrow,         'VN=             N_TTPKROW ;ON=TTPK ;VD=                         TTPKROW  Physics temperature tendency due to frictional heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpmrow,         'VN=             N_TTPMROW ;ON=TTPM ;VD=                             TTPMROW  Physics temperature tendency due to shallow mixing [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpnrow,         'VN=             N_TTPNROW ;ON=TTPN ;VD=                  TTPNROW  Physics temperature tendency due to dry convective adjustment [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpprow,         'VN=             N_TTPPROW ;ON=TTPP ;VD=                   TTPPROW  Physics temperature tendency due to large-scale condensation [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpvrow,         'VN=             N_TTPVROW ;ON=TTPV ;VD=                         TTPVROW  Physics temperature tendency due to vertical diffusion [K/sec] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%tprhsc .or. options%radforce)
!
  PHYVAR3D(n_ttplrow,         'VN=             N_TTPLROW ;ON=TTPL ;VD=          TTPLROW  Physics temperature tendency due to all-sky thermal radiation heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttpsrow,         'VN=             N_TTPSROW ;ON=TTPS ;VD=            TTPSROW  Physics temperature tendency due to all-sky solar radiation heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttscrow,         'VN=             N_TTSCROW ;ON=TTSC ;VD=          TTSCROW  Physics temperature tendency due to clear-sky solar radiation heating [K/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ttlcrow,         'VN=             N_TTLCROW ;ON=TTLC ;VD=        TTLCROW  Physics temperature tendency due to clear-sky thermal radiation heating [K/sec] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%qprhsc)
!
  PHYVAR3D(n_qtpcrow,         'VN=             N_QTPCROW ;ON=QTPC ;VD=                QTPCROW  Physics specific humidity tendency due to deep convection [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpmrow,         'VN=             N_QTPMROW ;ON=QTPM ;VD=                 QTPMROW  Physics specific humidity tendency due to shallow mixing [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpprow,         'VN=             N_QTPPROW ;ON=QTPP ;VD=     QTPPROW  Physics specific humidity tendency due to large- scale precipitation [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qtpvrow,         'VN=             N_QTPVROW ;ON=QTPV ;VD=             QTPVROW  Physics specific humidity tendency due to vertical diffusion [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%uprhsc)
!
  PHYVAR3D(n_utpcrow,         'VN=             N_UTPCROW ;ON=UTPC ;VD=                                UTPCROW  Physics u-wind tendency due to deep convection [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_utpgrow,         'VN=             N_UTPGROW ;ON=UTPG ;VD=                   UTPGROW  Physics u-wind tendency due to orographic gravity wave drag [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_utpnrow,         'VN=             N_UTPNROW ;ON=UTPN ;VD=               UTPNROW  Physics u-wind tendency due to non-orographic gravity wave drag [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_utpsrow,         'VN=             N_UTPSROW ;ON=UTPS ;VD=                        UTPSROW  Physics u-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_utpvrow,         'VN=             N_UTPVROW ;ON=UTPV ;VD=                             UTPVROW  Physics u-wind tendency due to vertical diffusion [m/sec2] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%vprhsc)
!
  PHYVAR3D(n_vtpcrow,         'VN=             N_VTPCROW ;ON=VTPC ;VD=                                VTPCROW  Physics v-wind tendency due to deep convection [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vtpgrow,         'VN=             N_VTPGROW ;ON=VTPG ;VD=                   VTPGROW  Physics v-wind tendency due to orographic gravity wave drag [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vtpnrow,         'VN=             N_VTPNROW ;ON=VTPN ;VD=               VTPNROW  Physics v-wind tendency due to non-orographic gravity wave drag [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vtpsrow,         'VN=             N_VTPSROW ;ON=VTPS ;VD=                        VTPSROW  Physics v-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vtpvrow,         'VN=             N_VTPVROW ;ON=VTPV ;VD=                             VTPVROW  Physics v-wind tendency due to vertical diffusion [m/sec2] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xconsav)
!
  PHYVAR3D(n_xaddrow,         'VN=             N_XADDROW ;ON=PAxx ;VD=   XADDROW  Mean and variance of vertical integral of physics tracer sources/sinks [Kg/(m2-sec)] ;VS=A*'//               C_2_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtphrow,         'VN=             N_XTPHROW ;ON=PHxx ;VD=            XTPHROW  Mean and variance of vertical integral of tracer conservation [kg/(m2-sec)] ;VS=A*'//               C_2_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtpfrow,         'VN=             N_XTPFROW ;ON=PFxx ;VD=                                   XTPFROW  Physics tracer tendency due to hole fillling [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xprhs)
!
  PHYVAR3D(n_xtprow,          'VN=              N_XTPROW ;ON=PTxx ;VD=                                                   XTPROW  Total physics tracer tendency [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xprhsc)
!
  PHYVAR3D(n_xtpcrow,         'VN=             N_XTPCROW ;ON=PC   ;VD=                                 XTPCROW  Physics tracer tendency due to deep convection [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtpmrow,         'VN=             N_XTPMROW ;ON=PM   ;VD=                                  XTPMROW  Physics tracer tendency due to shallow mixing [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtpprow,         'VN=             N_XTPPROW ;ON=PP   ;VD=                        XTPPROW  Physics tracer tendency due to large-scale condensation [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
!
  PHYVAR3D(n_xtpvrow,         'VN=             N_XTPVROW ;ON=PV   ;VD=                              XTPVROW  Physics tracer tendency due to vertical diffusion [sec-1] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xtraconv)
!
  PHYVAR2D(n_bcdrow,          'VN=              N_BCDROW ;ON= BCD ;VD=                                                            BCDROW  LCL for deep convection [Pa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_bcsrow,          'VN=              N_BCSROW ;ON= BCS ;VD=                                                         BCSROW  LCL for shallow convection [Pa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_caperow,         'VN=             N_CAPEROW ;ON=CAPE ;VD=                                           CAPEROW  Convective Available Potential Energy [J/Kg] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cdcbrow,         'VN=             N_CDCBROW ;ON=CDCB ;VD= CDCBROW  Counter for calculation of BCD and TCD (ie number of times a cloud has occurred since  ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cinhrow,         'VN=             N_CINHROW ;ON=CINH ;VD=                                                    CINHROW  Convective Inhibition factor [J/Kg] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cscbrow,         'VN=             N_CSCBROW ;ON=CSCB ;VD= CSCBROW  Counter for calculation of BCS and TCS (ie number of times a cloud has occurred since  ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_dmcrow,          'VN=              N_DMCROW ;ON= DMC ;VD=                                    DMCROW  Net deep convective mass flux (up-down) [Kg/(m2-sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dmcdrow,         'VN=             N_DMCDROW ;ON=DMCD ;VD=                                        DMCDROW  Downward deep convective mass flux [Kg/(m2-sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dmcurow,         'VN=             N_DMCUROW ;ON=DMCU ;VD=                                          DMCUROW  Upward deep convective mass flux [Kg/(m2-sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_smcrow,          'VN=              N_SMCROW ;ON= SMC ;VD=                                 SMCROW  Net shallow convective mass flux (up-down) [Kg/(m2-sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR2D(n_tcdrow,          'VN=              N_TCDROW ;ON= TCD ;VD=                                                      TCDROW  Cloud top for deep convection [Pa] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tcsrow,          'VN=              N_TCSROW ;ON= TCS ;VD=                                                   TCSROW  Cloud top for shallow convection [Pa] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xtrachem)
!
!
  PHYVAR2D(n_dd4row,          'VN=              N_DD4ROW ;ON= DD4 ;VD=                                                       DD4ROW  SO2 dry deposition [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_dox4row,         'VN=             N_DOX4ROW ;ON=DOX4 ;VD=                                         DOX4ROW  Sulfate production in gas phase [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_doxdrow,         'VN=             N_DOXDROW ;ON=DOXD ;VD=                                 DOXDROW  Daytime oxidation of DMS via OH radical [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esdrow,          'VN=              N_ESDROW ;ON= ESD ;VD=                                                    ESDROW  Mineral dust emissions [kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esfsrow,         'VN=             N_ESFSROW ;ON=ESFS ;VD=                                                ESFSROW  Sulfur surface emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_eaisrow,         'VN=             N_EAISROW ;ON=EAIS ;VD=                                               EAISROW  Sulfur aviation emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_estsrow,         'VN=             N_ESTSROW ;ON=ESTS ;VD=                                                  ESTSROW  Sulfur stack emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_efisrow,         'VN=             N_EFISROW ;ON=EFIS ;VD=                                                   EFISROW  Sulfur fire emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esfbrow,         'VN=             N_ESFBROW ;ON=ESFB ;VD=                                          ESFBROW  Black carbon surface emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_eaibrow,         'VN=             N_EAIBROW ;ON=EAIB ;VD=                                         EAIBROW  Black carbon aviation emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_estbrow,         'VN=             N_ESTBROW ;ON=ESTB ;VD=                                            ESTBROW  Black carbon stack emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_efibrow,         'VN=             N_EFIBROW ;ON=EFIB ;VD=                                             EFIBROW  Black carbon fire emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esforow,         'VN=             N_ESFOROW ;ON=ESFO ;VD=                                        ESFOROW  Organic carbon surface emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_eaiorow,         'VN=             N_EAIOROW ;ON=EAIO ;VD=                                       EAIOROW  Organic carbon aviation emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_estorow,         'VN=             N_ESTOROW ;ON=ESTO ;VD=                                          ESTOROW  Organic carbon stack emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_efiorow,         'VN=             N_EFIOROW ;ON=EFIO ;VD=                                           EFIOROW  Organic carbon fire emissions [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_edslrow,         'VN=             N_EDSLROW ;ON=EDSL ;VD=                                         EDSLROW  DMS emissions from land sources [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_edsorow,         'VN=             N_EDSOROW ;ON=EDSO ;VD=                                       EDSOROW  DMS emissions from marine sources [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esvcrow,         'VN=             N_ESVCROW ;ON=ESVC ;VD=                                    ESVCROW  Sulfur continuous volcanic emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_esverow,         'VN=             N_ESVEROW ;ON=ESVE ;VD=                                      ESVEROW  Sulfur eruptive volcanic emissions [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_noxdrow,         'VN=             N_NOXDROW ;ON=NOXD ;VD=                               NOXDROW  Nightime oxidation of DMS via NO3 radical [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdd4row,         'VN=             N_WDD4ROW ;ON=WDD4 ;VD=                                  WDD4ROW  SO2 wet removal due to deep convection [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdl4row,         'VN=             N_WDL4ROW ;ON=WDL4 ;VD=                                WDL4ROW  SO2 wet removal due to stratiform clouds [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wds4row,         'VN=             N_WDS4ROW ;ON=WDS4 ;VD=                               WDS4ROW  SO2 wet removal due to shallow convection [KgS/(m2-sec)] ;VS=A                                ;VB=p0' )
IF_BLOCK(.not. options%pla)
!
  PHYVAR2D(n_dddrow,          'VN=              N_DDDROW ;ON= DDD ;VD=                                               DDDROW  Mineral dust dry deposition [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ddbrow,          'VN=              N_DDBROW ;ON= DDB ;VD=                                               DDBROW  Black carbon dry deposition [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ddorow,          'VN=              N_DDOROW ;ON= DDO ;VD=                                            DDOROW  Organic carbon dry deposition [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ddsrow,          'VN=              N_DDSROW ;ON= DDS ;VD=                                                   DDSROW  Sea salt dry deposition [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdldrow,         'VN=             N_WDLDROW ;ON=WDLD ;VD=                        WDLDROW  Mineral dust wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdlbrow,         'VN=             N_WDLBROW ;ON=WDLB ;VD=                        WDLBROW  Black carbon wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdlorow,         'VN=             N_WDLOROW ;ON=WDLO ;VD=                     WDLOROW  Organic carbon wet removal due to stratiform clouds [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdlsrow,         'VN=             N_WDLSROW ;ON=WDLS ;VD=                            WDLSROW  Sea salt wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdddrow,         'VN=             N_WDDDROW ;ON=WDDD ;VD=                          WDDDROW  Mineral dust wet removal due to deep convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wddbrow,         'VN=             N_WDDBROW ;ON=WDDB ;VD=                          WDDBROW  Black carbon wet removal due to deep convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wddorow,         'VN=             N_WDDOROW ;ON=WDDO ;VD=                       WDDOROW  Organic carbon wet removal due to deep convection [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wddsrow,         'VN=             N_WDDSROW ;ON=WDDS ;VD=                              WDDSROW  Sea salt wet removal due to deep convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdsdrow,         'VN=             N_WDSDROW ;ON=WDSD ;VD=                       WDSDROW  Mineral dust wet removal due to shallow convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdsbrow,         'VN=             N_WDSBROW ;ON=WDSB ;VD=                       WDSBROW  Black carbon wet removal due to shallow convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdsorow,         'VN=             N_WDSOROW ;ON=WDSO ;VD=                    WDSOROW  Organic carbon wet removal due to shallow convection [KgC/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdssrow,         'VN=             N_WDSSROW ;ON=WDSS ;VD=                            WDSSROW  Sea salt wet removal due to shallow convection [Kg/(m2-sec) ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_dd6row,          'VN=              N_DD6ROW ;ON= DD6 ;VD=                                                       DD6ROW  Sulfate dry removal [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_phdrow,          'VN=              N_PHDROW ;ON= PHD ;VD=                            PHDROW  PH of cloud water for deep convective clouds [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_phlrow,          'VN=              N_PHLROW ;ON= PHL ;VD=                                PHLROW  PH of cloud water for large-scale clouds [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_phsrow,          'VN=              N_PHSROW ;ON= PHS ;VD=                         PHSROW  PH of cloud water for shallow convective clouds [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR2D(n_sdhprow,         'VN=             N_SDHPROW ;ON=SDHP ;VD=           SDHPROW  Sulfate production in deep convection due to hydrogen peroxide [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sdo3row,         'VN=             N_SDO3ROW ;ON=SDO3 ;VD=                       SDO3ROW  Sulfate production in deep convection due to ozone [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_slhprow,         'VN=             N_SLHPROW ;ON=SLHP ;VD=         SLHPROW  Sulfate production in stratiform clouds due to hydrogen peroxide [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_slo3row,         'VN=             N_SLO3ROW ;ON=SLO3 ;VD=                     SLO3ROW  Sulfate production in stratiform clouds due to ozone [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sshprow,         'VN=             N_SSHPROW ;ON=SSHP ;VD=        SSHPROW  Sulfate production in shallow convection due to hydrogen peroxide [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_sso3row,         'VN=             N_SSO3ROW ;ON=SSO3 ;VD=                    SSO3ROW  Sulfate production in shallow convection due to ozone [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdd6row,         'VN=             N_WDD6ROW ;ON=WDD6 ;VD=                               WDD6ROW  Sulfate wet removal due to deep convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wdl6row,         'VN=             N_WDL6ROW ;ON=WDL6 ;VD=                             WDL6ROW  Sulfate wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_wds6row,         'VN=             N_WDS6ROW ;ON=WDS6 ;VD=                            WDS6ROW  Sulfate wet removal due to shallow convection [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK_END
IF_BLOCK(options%pla .and. options%pam)
!
  PHYVAR3D(n_ssldrow,         'VN=             N_SSLDROW ;ON=SSLD ;VD=                                                                    SSLDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ressrow,         'VN=             N_RESSROW ;ON=RESS ;VD=                                                                    RESSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vessrow,         'VN=             N_VESSROW ;ON=VESS ;VD=                                                                    VESSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dsldrow,         'VN=             N_DSLDROW ;ON=DSLD ;VD=                                                                    DSLDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_redsrow,         'VN=             N_REDSROW ;ON=REDS ;VD=                                                                    REDSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vedsrow,         'VN=             N_VEDSROW ;ON=VEDS ;VD=                                                                    VEDSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcldrow,         'VN=             N_BCLDROW ;ON=BCLD ;VD=                                                                    BCLDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rebcrow,         'VN=             N_REBCROW ;ON=REBC ;VD=                                                                    REBCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vebcrow,         'VN=             N_VEBCROW ;ON=VEBC ;VD=                                                                    VEBCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ocldrow,         'VN=             N_OCLDROW ;ON=OCLD ;VD=                                                                    OCLDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reocrow,         'VN=             N_REOCROW ;ON=REOC ;VD=                                                                    REOCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veocrow,         'VN=             N_VEOCROW ;ON=VEOC ;VD=                                                                    VEOCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_amldrow,         'VN=             N_AMLDROW ;ON=AMLD ;VD=                                                                    AMLDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_reamrow,         'VN=             N_REAMROW ;ON=REAM ;VD=                                                                    REAMROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_veamrow,         'VN=             N_VEAMROW ;ON=VEAM ;VD=                                                                    VEAMROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr1row,          'VN=              N_FR1ROW ;ON= FR1 ;VD=                                                                     FR1ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_fr2row,          'VN=              N_FR2ROW ;ON= FR2 ;VD=                                                                     FR2ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_zcdnrow,         'VN=             N_ZCDNROW ;ON=ZCDN ;VD=                                                                    ZCDNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bcicrow,         'VN=             N_BCICROW ;ON=BCIC ;VD=                                                                    BCICROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_oednrow,         'VN=             N_OEDNROW ;ON=OExx ;VD=                                                                    OEDNROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_oercrow,         'VN=             N_OERCROW ;ON=OExx ;VD=                                                                    OERCROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_oidnrow,         'VN=             N_OIDNROW ;ON=OI01 ;VD=                                                                    OIDNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_oircrow,         'VN=             N_OIRCROW ;ON=OI02 ;VD=                                                                    OIRCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_svvbrow,         'VN=             N_SVVBROW ;ON=S100 ;VD=                                                                    SVVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_psvvrow,         'VN=             N_PSVVROW ;ON=S101 ;VD=                                                                    PSVVROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_svmbrow,         'VN=             N_SVMBROW ;ON=S2xx ;VD=                                                                    SVMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_svcbrow,         'VN=             N_SVCBROW ;ON=S3xx ;VD=                                                                    SVCBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_pnvbrow,         'VN=             N_PNVBROW ;ON=P1xx ;VD=                                                                    PNVBROW  Description [units] ;VS=T*'//               C_ISAINTT//' ;VB=p0' )
!
  PHYVAR3D(n_pnmbrow,         'VN=             N_PNMBROW ;ON=P3xx ;VD=                                                                    PNMBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_pncbrow,         'VN=             N_PNCBROW ;ON=P4xx ;VD=                                                                    PNCBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_psvbrow,         'VN=             N_PSVBROW ;ON=P2xx ;VD=                                                                    PSVBROW  Description [units] ;VS=T*'//         C_ISAINTT_KINTT//' ;VB=p0' )
!
  PHYVAR3D(n_psmbrow,         'VN=             N_PSMBROW ;ON=P5xx ;VD=                                                                    PSMBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_pscbrow,         'VN=             N_PSCBROW ;ON=P6xx ;VD=                                                                    PSCBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qnvbrow,         'VN=             N_QNVBROW ;ON=Q1xx ;VD=                                                                    QNVBROW  Description [units] ;VS=T*'//               C_ISAINTT//' ;VB=p0' )
!
  PHYVAR3D(n_qnmbrow,         'VN=             N_QNMBROW ;ON=Q3xx ;VD=                                                                    QNMBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qncbrow,         'VN=             N_QNCBROW ;ON=Q4xx ;VD=                                                                    QNCBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qsvbrow,         'VN=             N_QSVBROW ;ON=Q2xx ;VD=                                                                    QSVBROW  Description [units] ;VS=T*'//         C_ISAINTT_KINTT//' ;VB=p0' )
!
  PHYVAR3D(n_qsmbrow,         'VN=             N_QSMBROW ;ON=Q5xx ;VD=                                                                    QSMBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qscbrow,         'VN=             N_QSCBROW ;ON=Q6xx ;VD=                                                                    QSCBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qgvbrow,         'VN=             N_QGVBROW ;ON=G100 ;VD=                                                                    QGVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qgmbrow,         'VN=             N_QGMBROW ;ON=G2xx ;VD=                                                                    QGMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qgcbrow,         'VN=             N_QGCBROW ;ON=G3xx ;VD=                                                                    QGCBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qdvbrow,         'VN=             N_QDVBROW ;ON=D100 ;VD=                                                                    QDVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_qdmbrow,         'VN=             N_QDMBROW ;ON=D2xx ;VD=                                                                    QDMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_qdcbrow,         'VN=             N_QDCBROW ;ON=D3xx ;VD=                                                                    QDCBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_onvbrow,         'VN=             N_ONVBROW ;ON=O1xx ;VD=                                                                    ONVBROW  Description [units] ;VS=T*'//               C_ISAINTT//' ;VB=p0' )
!
  PHYVAR3D(n_onmbrow,         'VN=             N_ONMBROW ;ON=O3xx ;VD=                                                                    ONMBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_oncbrow,         'VN=             N_ONCBROW ;ON=O4xx ;VD=                                                                    ONCBROW  Description [units] ;VS=T*'//        C_ISAINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_osvbrow,         'VN=             N_OSVBROW ;ON=O6xx ;VD=                                                                    OSVBROW  Description [units] ;VS=T*'//         C_ISAINTT_KINTT//' ;VB=p0' )
!
  PHYVAR3D(n_osmbrow,         'VN=             N_OSMBROW ;ON=O5xx ;VD=                                                                    OSMBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_oscbrow,         'VN=             N_OSCBROW ;ON=O6xx ;VD=                                                                    OSCBROW  Description [units] ;VS=T*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_ogvbrow,         'VN=             N_OGVBROW ;ON=H100 ;VD=                                                                    OGVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ogmbrow,         'VN=             N_OGMBROW ;ON=H2xx ;VD=                                                                    OGMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_ogcbrow,         'VN=             N_OGCBROW ;ON=H3xx ;VD=                                                                    OGCBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_devbrow,         'VN=             N_DEVBROW ;ON=DEVB ;VD=                                                                    DEVBROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_pdevrow,         'VN=             N_PDEVROW ;ON=PDEV ;VD=                                                                    PDEVROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_dembrow,         'VN=             N_DEMBROW ;ON=Dxxx ;VD=                                                                    DEMBROW  Description [units] ;VS=T*'//          C_KEXTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_decbrow,         'VN=             N_DECBROW ;ON=Dxxx ;VD=                                                                    DECBROW  Description [units] ;VS=T*'//          C_KEXTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_divbrow,         'VN=             N_DIVBROW ;ON=DIVB ;VD=                                                                    DIVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_pdivrow,         'VN=             N_PDIVROW ;ON=PDIV ;VD=                                                                    PDIVROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dimbrow,         'VN=             N_DIMBROW ;ON=Dxxx ;VD=                                                                    DIMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_dicbrow,         'VN=             N_DICBROW ;ON=Dxxx ;VD=                                                                    DICBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_revbrow,         'VN=             N_REVBROW ;ON=Rxxx ;VD=                                                                    REVBROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_prevrow,         'VN=             N_PREVROW ;ON=Rxxx ;VD=                                                                    PREVROW  Description [units] ;VS=T*'//                 C_KEXTT//' ;VB=p0' )
!
  PHYVAR3D(n_rembrow,         'VN=             N_REMBROW ;ON=Rxxx ;VD=                                                                    REMBROW  Description [units] ;VS=T*'//          C_KEXTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_recbrow,         'VN=             N_RECBROW ;ON=Rxxx ;VD=                                                                    RECBROW  Description [units] ;VS=T*'//          C_KEXTT_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_rivbrow,         'VN=             N_RIVBROW ;ON=RIVB ;VD=                                                                    RIVBROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_privrow,         'VN=             N_PRIVROW ;ON=PRIV ;VD=                                                                    PRIVROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rimbrow,         'VN=             N_RIMBROW ;ON=Rxxx ;VD=                                                                    RIMBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_ricbrow,         'VN=             N_RICBROW ;ON=Rxxx ;VD=                                                                    RICBROW  Description [units] ;VS=T*'//                C_NRMFLD//' ;VB=p0' )
!
  PHYVAR3D(n_sulirow,         'VN=             N_SULIROW ;ON=SULI ;VD=                                                                    SULIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsuirow,         'VN=             N_RSUIROW ;ON=RSUI ;VD=                                                                    RSUIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vsuirow,         'VN=             N_VSUIROW ;ON=VSUI ;VD=                                                                    VSUIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f1surow,         'VN=             N_F1SUROW ;ON=F1SU ;VD=                                                                    F1SUROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f2surow,         'VN=             N_F2SUROW ;ON=F2SU ;VD=                                                                    F2SUROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_bclirow,         'VN=             N_BCLIROW ;ON=BCLI ;VD=                                                                    BCLIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rbcirow,         'VN=             N_RBCIROW ;ON=RBCI ;VD=                                                                    RBCIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vbcirow,         'VN=             N_VBCIROW ;ON=VBCI ;VD=                                                                    VBCIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f1bcrow,         'VN=             N_F1BCROW ;ON=F1BC ;VD=                                                                    F1BCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f2bcrow,         'VN=             N_F2BCROW ;ON=F2BC ;VD=                                                                    F2BCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_oclirow,         'VN=             N_OCLIROW ;ON=OCLI ;VD=                                                                    OCLIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rocirow,         'VN=             N_ROCIROW ;ON=ROCI ;VD=                                                                    ROCIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_vocirow,         'VN=             N_VOCIROW ;ON=VOCI ;VD=                                                                    VOCIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f1ocrow,         'VN=             N_F1OCROW ;ON=F1OC ;VD=                                                                    F1OCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_f2ocrow,         'VN=             N_F2OCROW ;ON=F2OC ;VD=                                                                    F2OCROW  Description [units] ;VS=T                                ;VB=p0' )
IF_BLOCK(options%xtrapla1)
!
  PHYVAR3D(n_sncnrow,         'VN=             N_SNCNROW ;ON=SNCN ;VD=                                                                    SNCNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ssunrow,         'VN=             N_SSUNROW ;ON=SSUN ;VD=                                                                    SSUNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_scndrow,         'VN=             N_SCNDROW ;ON=SCND ;VD=                                                                    SCNDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sgsprow,         'VN=             N_SGSPROW ;ON=SGSP ;VD=                                                                    SGSPROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ccnrow,          'VN=              N_CCNROW ;ON= CCN ;VD=                                                                     CCNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cc02row,         'VN=             N_CC02ROW ;ON=CC02 ;VD=                                                                    CC02ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cc04row,         'VN=             N_CC04ROW ;ON=CC04 ;VD=                                                                    CC04ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cc08row,         'VN=             N_CC08ROW ;ON=CC08 ;VD=                                                                    CC08ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cc16row,         'VN=             N_CC16ROW ;ON=CC16 ;VD=                                                                    CC16ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ccnerow,         'VN=             N_CCNEROW ;ON=CCNE ;VD=                                                                    CCNEROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_acasrow,         'VN=             N_ACASROW ;ON=ACAS ;VD=                                                                    ACASROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_acoarow,         'VN=             N_ACOAROW ;ON=ACOA ;VD=                                                                    ACOAROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_acbcrow,         'VN=             N_ACBCROW ;ON=ACBC ;VD=                                                                    ACBCROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_acssrow,         'VN=             N_ACSSROW ;ON=ACSS ;VD=                                                                    ACSSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_acmdrow,         'VN=             N_ACMDROW ;ON=ACMD ;VD=                                                                    ACMDROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ntrow,           'VN=               N_NTROW ;ON= N00 ;VD=                                                                      NTROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_n20row,          'VN=              N_N20ROW ;ON= N20 ;VD=                                                                     N20ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_n50row,          'VN=              N_N50ROW ;ON= N50 ;VD=                                                                     N50ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_n100row,         'VN=             N_N100ROW ;ON=N100 ;VD=                                                                    N100ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_n200row,         'VN=             N_N200ROW ;ON=N200 ;VD=                                                                    N200ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_wtrow,           'VN=               N_WTROW ;ON= W00 ;VD=                                                                      WTROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w20row,          'VN=              N_W20ROW ;ON= W20 ;VD=                                                                     W20ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w50row,          'VN=              N_W50ROW ;ON= W50 ;VD=                                                                     W50ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w100row,         'VN=             N_W100ROW ;ON=W100 ;VD=                                                                    W100ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_w200row,         'VN=             N_W200ROW ;ON=W200 ;VD=                                                                    W200ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rcrirow,         'VN=             N_RCRIROW ;ON=RCRI ;VD=                                                                    RCRIROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_supsrow,         'VN=             N_SUPSROW ;ON=SUPS ;VD=                                                                    SUPSROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_henrrow,         'VN=             N_HENRROW ;ON=HENR ;VD=                                                                    HENRROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_o3frrow,         'VN=             N_O3FRROW ;ON=O3FR ;VD=                                                                    O3FRROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_h2o2frrow,       'VN=           N_H2O2FRROW ;ON=HPFR ;VD=                                                                  H2O2FRROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_wparrow,         'VN=             N_WPARROW ;ON=WPAR ;VD=                                                                    WPARROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_pm25row,         'VN=             N_PM25ROW ;ON=PM25 ;VD=                                                                    PM25ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_pm10row,         'VN=             N_PM10ROW ;ON=PM10 ;VD=                                                                    PM10ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dm25row,         'VN=             N_DM25ROW ;ON=DM25 ;VD=                                                                    DM25ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_dm10row,         'VN=             N_DM10ROW ;ON=DM10 ;VD=                                                                    DM10ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR2D(n_vncnrow,         'VN=             N_VNCNROW ;ON=VNCN ;VD=                                                                    VNCNROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vasnrow,         'VN=             N_VASNROW ;ON=VASN ;VD=                                                                    VASNROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vscdrow,         'VN=             N_VSCDROW ;ON=VSCD ;VD=                                                                    VSCDROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vgsprow,         'VN=             N_VGSPROW ;ON=VGSP ;VD=                                                                    VGSPROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_voaerow,         'VN=             N_VOAEROW ;ON=VOAE ;VD=                                                                    VOAEROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vbcerow,         'VN=             N_VBCEROW ;ON=VBCE ;VD=                                                                    VBCEROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vaserow,         'VN=             N_VASEROW ;ON=VASE ;VD=                                                                    VASEROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmderow,         'VN=             N_VMDEROW ;ON=VMDE ;VD=                                                                    VMDEROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsserow,         'VN=             N_VSSEROW ;ON=VSSE ;VD=                                                                    VSSEROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_voawrow,         'VN=             N_VOAWROW ;ON=VOAW ;VD=                                                                    VOAWROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vbcwrow,         'VN=             N_VBCWROW ;ON=VBCW ;VD=                                                                    VBCWROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vaswrow,         'VN=             N_VASWROW ;ON=VASW ;VD=                                                                    VASWROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmdwrow,         'VN=             N_VMDWROW ;ON=VMDW ;VD=                                                                    VMDWROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsswrow,         'VN=             N_VSSWROW ;ON=VSSW ;VD=                                                                    VSSWROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_voadrow,         'VN=             N_VOADROW ;ON=VOAD ;VD=                                                                    VOADROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vbcdrow,         'VN=             N_VBCDROW ;ON=VBCD ;VD=                                                                    VBCDROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vasdrow,         'VN=             N_VASDROW ;ON=VASD ;VD=                                                                    VASDROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmddrow,         'VN=             N_VMDDROW ;ON=VMDD ;VD=                                                                    VMDDROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vssdrow,         'VN=             N_VSSDROW ;ON=VSSD ;VD=                                                                    VSSDROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_voagrow,         'VN=             N_VOAGROW ;ON=VOAG ;VD=                                                                    VOAGROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vbcgrow,         'VN=             N_VBCGROW ;ON=VBCG ;VD=                                                                    VBCGROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vasgrow,         'VN=             N_VASGROW ;ON=VASG ;VD=                                                                    VASGROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmdgrow,         'VN=             N_VMDGROW ;ON=VMDG ;VD=                                                                    VMDGROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vssgrow,         'VN=             N_VSSGROW ;ON=VSSG ;VD=                                                                    VSSGROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_voacrow,         'VN=             N_VOACROW ;ON=VOAC ;VD=                                                                    VOACROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vbccrow,         'VN=             N_VBCCROW ;ON=VBCC ;VD=                                                                    VBCCROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vascrow,         'VN=             N_VASCROW ;ON=VASC ;VD=                                                                    VASCROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmdcrow,         'VN=             N_VMDCROW ;ON=VMDC ;VD=                                                                    VMDCROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsscrow,         'VN=             N_VSSCROW ;ON=VSSC ;VD=                                                                    VSSCROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vasirow,         'VN=             N_VASIROW ;ON=VASI ;VD=                                                                    VASIROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vas1row,         'VN=             N_VAS1ROW ;ON=VAS1 ;VD=                                                                    VAS1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vas2row,         'VN=             N_VAS2ROW ;ON=VAS2 ;VD=                                                                    VAS2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vas3row,         'VN=             N_VAS3ROW ;ON=VAS3 ;VD=                                                                    VAS3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vccnrow,         'VN=             N_VCCNROW ;ON=VCCN ;VD=                                                                    VCCNROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vcnerow,         'VN=             N_VCNEROW ;ON=VCNE ;VD=                                                                    VCNEROW  Description [units] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xtrapla2)
!
  PHYVAR3D(n_cornrow,         'VN=             N_CORNROW ;ON=CORN ;VD=                                                                    CORNROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cormrow,         'VN=             N_CORMROW ;ON=CORM ;VD=                                                                    CORMROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsn1row,         'VN=             N_RSN1ROW ;ON=RSN1 ;VD=                                                                    RSN1ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsm1row,         'VN=             N_RSM1ROW ;ON=RSM1 ;VD=                                                                    RSM1ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsn2row,         'VN=             N_RSN2ROW ;ON=RSN2 ;VD=                                                                    RSN2ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsm2row,         'VN=             N_RSM2ROW ;ON=RSM2 ;VD=                                                                    RSM2ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsn3row,         'VN=             N_RSN3ROW ;ON=RSN3 ;VD=                                                                    RSN3ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rsm3row,         'VN=             N_RSM3ROW ;ON=RSM3 ;VD=                                                                    RSM3ROW  Description [units] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sdnurow,         'VN=             N_SDNUROW ;ON=SNxx ;VD=                                                                    SDNUROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sdmarow,         'VN=             N_SDMAROW ;ON=SMxx ;VD=                                                                    SDMAROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sdacrow,         'VN=             N_SDACROW ;ON=SAxx ;VD=                                                                    SDACROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sdcorow,         'VN=             N_SDCOROW ;ON=SCxx ;VD=                                                                    SDCOROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sssnrow,         'VN=             N_SSSNROW ;ON=N1xx ;VD=                                                                    SSSNROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smdnrow,         'VN=             N_SMDNROW ;ON=N2xx ;VD=                                                                    SMDNROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sianrow,         'VN=             N_SIANROW ;ON=N3xx ;VD=                                                                    SIANROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sssmrow,         'VN=             N_SSSMROW ;ON=M1xx ;VD=                                                                    SSSMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smdmrow,         'VN=             N_SMDMROW ;ON=M2xx ;VD=                                                                    SMDMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sewmrow,         'VN=             N_SEWMROW ;ON=M3xx ;VD=                                                                    SEWMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_ssumrow,         'VN=             N_SSUMROW ;ON=M4xx ;VD=                                                                    SSUMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_socmrow,         'VN=             N_SOCMROW ;ON=M5xx ;VD=                                                                    SOCMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sbcmrow,         'VN=             N_SBCMROW ;ON=M6xx ;VD=                                                                    SBCMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_siwmrow,         'VN=             N_SIWMROW ;ON=M7xx ;VD=                                                                    SIWMROW  Description [units] ;VS=T*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sdvlrow,         'VN=             N_SDVLROW ;ON=SIxx ;VD=                                                                    SDVLROW  Description [units] ;VS=A*'//                C_ISDIAG//' ;VB=p0' )
!
  PHYVAR2D(n_vrn1row,         'VN=             N_VRN1ROW ;ON=VRN1 ;VD=                                                                    VRN1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrm1row,         'VN=             N_VRM1ROW ;ON=VRM1 ;VD=                                                                    VRM1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrn2row,         'VN=             N_VRN2ROW ;ON=VRN2 ;VD=                                                                    VRN2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrm2row,         'VN=             N_VRM2ROW ;ON=VRM2 ;VD=                                                                    VRM2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrn3row,         'VN=             N_VRN3ROW ;ON=VRN3 ;VD=                                                                    VRN3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrm3row,         'VN=             N_VRM3ROW ;ON=VRM3 ;VD=                                                                    VRM3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_defarow,         'VN=             N_DEFAROW ;ON=DEFA ;VD=                                                                    DEFAROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_defcrow,         'VN=             N_DEFCROW ;ON=DEFC ;VD=                                                                    DEFCROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_dmacrow,         'VN=             N_DMACROW ;ON=MAxx ;VD=                                                                    DMACROW  Description [units] ;VS=A*'//                C_ISDUST//' ;VB=p0' )
!
  PHYVAR3D(n_dmcorow,         'VN=             N_DMCOROW ;ON=MCxx ;VD=                                                                    DMCOROW  Description [units] ;VS=A*'//                C_ISDUST//' ;VB=p0' )
!
  PHYVAR3D(n_dnacrow,         'VN=             N_DNACROW ;ON=NAxx ;VD=                                                                    DNACROW  Description [units] ;VS=A*'//                C_ISDUST//' ;VB=p0' )
!
  PHYVAR3D(n_dncorow,         'VN=             N_DNCOROW ;ON=NCxx ;VD=                                                                    DNCOROW  Description [units] ;VS=A*'//                C_ISDUST//' ;VB=p0' )
!
  PHYVAR3D(n_defxrow,         'VN=             N_DEFXROW ;ON=EFxx ;VD=                                                                    DEFXROW  Description [units] ;VS=A*'//                C_ISDIAG//' ;VB=p0' )
!
  PHYVAR3D(n_defnrow,         'VN=             N_DEFNROW ;ON=ENxx ;VD=                                                                    DEFNROW  Description [units] ;VS=A*'//                C_ISDIAG//' ;VB=p0' )
!
! * NOT CURRENTLY USED FOR OUTPUT OR RESTART
!
!
  PHYVAR2D(n_tnssrow,         'VN=             N_TNSSROW ;ON=TNSS ;VD=                                                      TNSSROW  total number for sea salt [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tnmdrow,         'VN=             N_TNMDROW ;ON=TNMD ;VD=                                                  TNMDROW  total number for mineral dust [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tniarow,         'VN=             N_TNIAROW ;ON=TNIA ;VD=                                      TNIAROW  total number for internally mixed aerosol [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tmssrow,         'VN=             N_TMSSROW ;ON=TMSS ;VD=                                                      TMSSROW  total number for sea salt [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tmmdrow,         'VN=             N_TMMDROW ;ON=TMMD ;VD=                                                    TMMDROW  total mass for mineral dust [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tmocrow,         'VN=             N_TMOCROW ;ON=TMOC ;VD=                                                  TMOCROW  total mass for organic carbon [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tmbcrow,         'VN=             N_TMBCROW ;ON=TMBC ;VD=                                                    TMBCROW  total mass for black carbon [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_tmsprow,         'VN=             N_TMSPROW ;ON=TMSP ;VD=                                                TMSPROW  total mass for annonia sulphate [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR3D(n_snssrow,         'VN=             N_SNSSROW ;ON=SNSS ;VD=                                          SNSSROW  number size distribution for sea salt [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_snmdrow,         'VN=             N_SNMDROW ;ON=SNMD ;VD=                                           SNMDROW  number size distribution for mineral [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sniarow,         'VN=             N_SNIAROW ;ON=SNIA ;VD=                          SNIAROW  number size distribution for internally mixed aerosol [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smssrow,         'VN=             N_SMSSROW ;ON=SMSS ;VD=                                            SMSSROW  mass size distribution for sea salt [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smmdrow,         'VN=             N_SMMDROW ;ON=SMMD ;VD=                                        SMMDROW  mass size distribution for mineral dust [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smocrow,         'VN=             N_SMOCROW ;ON=SMOC ;VD=                                      SMOCROW  mass size distribution for organic carbon [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smbcrow,         'VN=             N_SMBCROW ;ON=SMOC ;VD=                                        SMBCROW  mass size distribution for black carbon [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_smsprow,         'VN=             N_SMSPROW ;ON=SMSP ;VD=                                    SMSPROW  mass size distribution for annonia sulphate [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_siwhrow,         'VN=             N_SIWHROW ;ON=SIWH ;VD=                                            SIWHROW  water for internally mixed aerosols [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
!
  PHYVAR3D(n_sewhrow,         'VN=             N_SEWHROW ;ON=SEWH ;VD=                                            SEWHROW  water for externally mixed aerosols [units] ;VS=A*'//                C_ISDNUM//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK_END
!
IF_BLOCK(options%xtrals)
!
  PHYVAR3D(n_aggrow,          'VN=              N_AGGROW ;ON= AGG ;VD=                                          AGGROW  Aggregation of cloud ice to snow [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_autrow,          'VN=              N_AUTROW ;ON= AUT ;VD=                              AUTROW  Autoconversion of cloud liquid water to rain [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cndrow,          'VN=              N_CNDROW ;ON= CND ;VD=                                              CNDROW  Condensation and evaporation [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_deprow,          'VN=              N_DEPROW ;ON= DEP ;VD=                                                   DEPROW  Removal and sublimation [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_evprow,          'VN=              N_EVPROW ;ON= EVP ;VD=                                     EVPROW  Evaporation of rain water (clear-sky) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_frhrow,          'VN=              N_FRHROW ;ON= FRH ;VD=                                          FRHROW  Homogeneous freezing(T ? 238.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_frkrow,          'VN=              N_FRKROW ;ON= FRK ;VD=                    FRKROW  Stochastic/heterogeneous freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_frsrow,          'VN=              N_FRSROW ;ON= FRS ;VD=                                     FRSROW  Contact freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_mltirow,         'VN=             N_MLTIROW ;ON=MLTI ;VD=                                         MLTIROW  Melting of cloud ice(T ? 273.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_mltsrow,         'VN=             N_MLTSROW ;ON=MLTS ;VD=                                              MLTSROW  Melting of snow(T ? 273.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_raclrow,         'VN=             N_RACLROW ;ON=RACL ;VD=                                         RACLROW  Accretion of cloud water by rain [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rainrow,         'VN=             N_RAINROW ;ON=RAIN ;VD=                       RAINROW  Rainfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sacirow,         'VN=             N_SACIROW ;ON=SACI ;VD=                                           SACIROW  Accretion of cloud ice by snow [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_saclrow,         'VN=             N_SACLROW ;ON=SACL ;VD=                                         SACLROW  Accretion of cloud water by snow [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_snowrow,         'VN=             N_SNOWROW ;ON=SNOW ;VD=                       SNOWROW  Snowfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_subrow,          'VN=              N_SUBROW ;ON= SUB ;VD=                                          SUBROW  Sublimation of snow (T ? 275.16) [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_sedirow,         'VN=             N_SEDIROW ;ON=SEDI ;VD=                                           SEDIROW  Ice crystal sedimentation rate [(Kg/Kg)/sec] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rliqrow,         'VN=             N_RLIQROW ;ON=RLIQ ;VD= RLIQROW  Average effective radius of non-precipitating liquid cloud particles over save period  ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ricerow,         'VN=             N_RICEROW ;ON=RICE ;VD= RICEROW  Average effective radius of non-precipitating ice cloud particles over save period [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rlncrow,         'VN=             N_RLNCROW ;ON= LNC ;VD=             RLNCROW  Average liquid cloud droplet number concentration over save period [1/m^3] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cliqrow,         'VN=             N_CLIQROW ;ON=CLIQ ;VD=                                CLIQROW  Average liquid cloud amount over save period [fraction] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cicerow,         'VN=             N_CICEROW ;ON=CICE ;VD=                                   CICEROW  Average ice cloud amount [fraction] over save period ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rliqrol,         'VN=             N_RLIQROL ;ON=RLQL ;VD=         RLIQROL  Instantaneous effective radius of non-precipitating liquid cloud particles [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_ricerol,         'VN=             N_RICEROL ;ON=RICL ;VD=            RICEROL  Instantaneous effective radius of non-precipitating ice cloud particles [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rlncrol,         'VN=             N_RLNCROL ;ON=LNCL ;VD=                        RLNCROL  Instantaneous liquid cloud droplet number concentration [1/m^3] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cliqrol,         'VN=             N_CLIQROL ;ON=CLQL ;VD=                                           CLIQROL  Instantaneous liquid cloud amount [fraction] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_cicerol,         'VN=             N_CICEROL ;ON=CICL ;VD=                                              CICEROL  Instantaneous ice cloud amount [fraction] ;VS=T                                ;VB=p0' )
!
!
  PHYVAR2D(n_vaggrow,         'VN=             N_VAGGROW ;ON=VAGG ;VD=                                                 VAGGROW  Vertical integral of AGG [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vautrow,         'VN=             N_VAUTROW ;ON=VAUT ;VD=                                                 VAUTROW  Vertical integral of AUT [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vcndrow,         'VN=             N_VCNDROW ;ON=VCND ;VD=                                                 VCNDROW  Vertical integral of CND [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vdeprow,         'VN=             N_VDEPROW ;ON=VDEP ;VD=                                                 VDEPROW  Vertical integral of DEP [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vevprow,         'VN=             N_VEVPROW ;ON=VEVP ;VD=                                                 VEVPROW  Vertical integral of EVP [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfrhrow,         'VN=             N_VFRHROW ;ON=VFRH ;VD=                                                 VFRHROW  Vertical integral of FRH [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfrkrow,         'VN=             N_VFRKROW ;ON=VFRK ;VD=                                                 VFRKROW  Vertical integral of FRK [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vfrsrow,         'VN=             N_VFRSROW ;ON=VFRS ;VD=                                                 VFRSROW  Vertical integral of FRS [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmlirow,         'VN=             N_VMLIROW ;ON=VMLI ;VD=                                                VMLIROW  Vertical integral of MLTI [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vmlsrow,         'VN=             N_VMLSROW ;ON=VMLS ;VD=                                                VMLSROW  Vertical integral of MLTS [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vrclrow,         'VN=             N_VRCLROW ;ON=VRCL ;VD=                                                VRCLROW  Vertical integral of RACL [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vscirow,         'VN=             N_VSCIROW ;ON=VSCI ;VD=                                                VSCIROW  Vertical integral of SACI [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsclrow,         'VN=             N_VSCLROW ;ON=VSCL ;VD=                                                VSCLROW  Vertical integral of SACL [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsubrow,         'VN=             N_VSUBROW ;ON=VSUB ;VD=                                                 VSUBROW  Vertical integral of SUB [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vsedirow,        'VN=            N_VSEDIROW ;ON=VSED ;VD=                                               VSEDIROW  Vertical integral of SEDI [Kg/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_reliqrow,        'VN=            N_RELIQROW ;ON=RELL ;VD= RELIQROW  Average cloud top effective radius of non-precipitating liquid cloud particle over sa ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_reicerow,        'VN=            N_REICEROW ;ON=RELI ;VD= REICEROW  Average cloud top effective radius of non-precipitating ice cloud particle over save  ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldliqrow,       'VN=           N_CLDLIQROW ;ON=CLDL ;VD=                            CLDLIQROW  Average liquid cloud fraction over save period [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldicerow,       'VN=           N_CLDICEROW ;ON=CLDI ;VD=                               CLDICEROW  Average ice cloud fraction over save period [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ctlncrow,        'VN=            N_CTLNCROW ;ON=CTLN ;VD= CTLNCROW  Average liquid cloud droplet number contentration at cloud top over save period [1/m^ ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cllncrow,        'VN=            N_CLLNCROW ;ON=CLLN ;VD= CLLNCROW  Average vertically integrated liquid cloud droplet number concentration over save per ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_reliqrol,        'VN=            N_RELIQROL ;ON=RLLL ;VD= RELIQROL  Instantaneous cloud top effective radius of non-precipitating liquid cloud particle [ ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_reicerol,        'VN=            N_REICEROL ;ON=RILL ;VD=  REICEROL  Instantaneous cloud top effective radius of non-precipitating ice cloud particle [m] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldliqrol,       'VN=           N_CLDLIQROL ;ON=CLLL ;VD=                                       CLDLIQROL  Instantaneous liquid cloud fraction [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cldicerol,       'VN=           N_CLDICEROL ;ON=CILL ;VD=                                          CLDICEROL  Instantaneous ice cloud fraction [fraction] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ctlncrol,        'VN=            N_CTLNCROL ;ON=CTNL ;VD=          CTLNCROL  Instantaneous liquid cloud droplet number contentration at cloud top [1/m^3] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_cllncrol,        'VN=            N_CLLNCROL ;ON=CVNL ;VD= CLLNCROL  Instantaneous vertically integrated liquid cloud droplet number concentration [1/m^2] ;VS=A                                ;VB=p0' )
!
IF_BLOCK_END
IF_BLOCK(options%aodpth)
!
!
  PHYVAR2D(n_exb1row,         'VN=             N_EXB1ROW ;ON=EXB1 ;VD=                                                                    EXB1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb2row,         'VN=             N_EXB2ROW ;ON=EXB2 ;VD=                                                                    EXB2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb3row,         'VN=             N_EXB3ROW ;ON=EXB3 ;VD=                                                                    EXB3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb4row,         'VN=             N_EXB4ROW ;ON=EXB4 ;VD=                                                                    EXB4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb5row,         'VN=             N_EXB5ROW ;ON=EXB5 ;VD=                                                                    EXB5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exbtrow,         'VN=             N_EXBTROW ;ON=EXBT ;VD=                                                                    EXBTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb1row,         'VN=             N_ODB1ROW ;ON=ODB1 ;VD=                                                                    ODB1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb2row,         'VN=             N_ODB2ROW ;ON=ODB2 ;VD=                                                                    ODB2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb3row,         'VN=             N_ODB3ROW ;ON=ODB3 ;VD=                                                                    ODB3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb4row,         'VN=             N_ODB4ROW ;ON=ODB4 ;VD=                                                                    ODB4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb5row,         'VN=             N_ODB5ROW ;ON=ODB5 ;VD=                                                                    ODB5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odbtrow,         'VN=             N_ODBTROW ;ON=ODBT ;VD=                                                                    ODBTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odbvrow,         'VN=             N_ODBVROW ;ON=ODBV ;VD=                                                                    ODBVROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb1row,         'VN=             N_OFB1ROW ;ON=OFB1 ;VD=                                                                    OFB1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb2row,         'VN=             N_OFB2ROW ;ON=OFB2 ;VD=                                                                    OFB2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb3row,         'VN=             N_OFB3ROW ;ON=OFB3 ;VD=                                                                    OFB3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb4row,         'VN=             N_OFB4ROW ;ON=OFB4 ;VD=                                                                    OFB4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb5row,         'VN=             N_OFB5ROW ;ON=OFB5 ;VD=                                                                    OFB5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofbtrow,         'VN=             N_OFBTROW ;ON=OFBT ;VD=                                                                    OFBTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb1row,         'VN=             N_ABB1ROW ;ON=ABB1 ;VD=                                                                    ABB1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb2row,         'VN=             N_ABB2ROW ;ON=ABB2 ;VD=                                                                    ABB2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb3row,         'VN=             N_ABB3ROW ;ON=ABB3 ;VD=                                                                    ABB3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb4row,         'VN=             N_ABB4ROW ;ON=ABB4 ;VD=                                                                    ABB4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb5row,         'VN=             N_ABB5ROW ;ON=ABB5 ;VD=                                                                    ABB5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abbtrow,         'VN=             N_ABBTROW ;ON=ABBT ;VD=                                                                    ABBTROW  Description [units] ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_exb1rol,         'VN=             N_EXB1ROL ;ON=EX1L ;VD=                                                                    EXB1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb2rol,         'VN=             N_EXB2ROL ;ON=EX2L ;VD=                                                                    EXB2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb3rol,         'VN=             N_EXB3ROL ;ON=EX3L ;VD=                                                                    EXB3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb4rol,         'VN=             N_EXB4ROL ;ON=EX4L ;VD=                                                                    EXB4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exb5rol,         'VN=             N_EXB5ROL ;ON=EX5L ;VD=                                                                    EXB5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exbtrol,         'VN=             N_EXBTROL ;ON=EXTL ;VD=                                                                    EXBTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb1rol,         'VN=             N_ODB1ROL ;ON=OD1L ;VD=                                                                    ODB1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb2rol,         'VN=             N_ODB2ROL ;ON=OD2L ;VD=                                                                    ODB2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb3rol,         'VN=             N_ODB3ROL ;ON=OD3L ;VD=                                                                    ODB3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb4rol,         'VN=             N_ODB4ROL ;ON=OD4L ;VD=                                                                    ODB4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odb5rol,         'VN=             N_ODB5ROL ;ON=OD5L ;VD=                                                                    ODB5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odbtrol,         'VN=             N_ODBTROL ;ON=ODTL ;VD=                                                                    ODBTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odbvrol,         'VN=             N_ODBVROL ;ON=ODVL ;VD=                                                                    ODBVROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb1rol,         'VN=             N_OFB1ROL ;ON=OF1L ;VD=                                                                    OFB1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb2rol,         'VN=             N_OFB2ROL ;ON=OF2L ;VD=                                                                    OFB2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb3rol,         'VN=             N_OFB3ROL ;ON=OF3L ;VD=                                                                    OFB3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb4rol,         'VN=             N_OFB4ROL ;ON=OF4L ;VD=                                                                    OFB4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofb5rol,         'VN=             N_OFB5ROL ;ON=OF5L ;VD=                                                                    OFB5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofbtrol,         'VN=             N_OFBTROL ;ON=OFTL ;VD=                                                                    OFBTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb1rol,         'VN=             N_ABB1ROL ;ON=AB1L ;VD=                                                                    ABB1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb2rol,         'VN=             N_ABB2ROL ;ON=AB2L ;VD=                                                                    ABB2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb3rol,         'VN=             N_ABB3ROL ;ON=AB3L ;VD=                                                                    ABB3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb4rol,         'VN=             N_ABB4ROL ;ON=AB4L ;VD=                                                                    ABB4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abb5rol,         'VN=             N_ABB5ROL ;ON=AB5L ;VD=                                                                    ABB5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abbtrol,         'VN=             N_ABBTROL ;ON=ABTL ;VD=                                                                    ABBTROL  Description [units] ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_exs1row,         'VN=             N_EXS1ROW ;ON=EXS1 ;VD=                                                                    EXS1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs2row,         'VN=             N_EXS2ROW ;ON=EXS2 ;VD=                                                                    EXS2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs3row,         'VN=             N_EXS3ROW ;ON=EXS3 ;VD=                                                                    EXS3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs4row,         'VN=             N_EXS4ROW ;ON=EXS4 ;VD=                                                                    EXS4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs5row,         'VN=             N_EXS5ROW ;ON=EXS5 ;VD=                                                                    EXS5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exstrow,         'VN=             N_EXSTROW ;ON=EXST ;VD=                                                                    EXSTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods1row,         'VN=             N_ODS1ROW ;ON=ODS1 ;VD=                                                                    ODS1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods2row,         'VN=             N_ODS2ROW ;ON=ODS2 ;VD=                                                                    ODS2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods3row,         'VN=             N_ODS3ROW ;ON=ODS3 ;VD=                                                                    ODS3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods4row,         'VN=             N_ODS4ROW ;ON=ODS4 ;VD=                                                                    ODS4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods5row,         'VN=             N_ODS5ROW ;ON=ODS5 ;VD=                                                                    ODS5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odstrow,         'VN=             N_ODSTROW ;ON=ODST ;VD=                                                                    ODSTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odsvrow,         'VN=             N_ODSVROW ;ON=ODSV ;VD=                                                                    ODSVROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs1row,         'VN=             N_OFS1ROW ;ON=OFS1 ;VD=                                                                    OFS1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs2row,         'VN=             N_OFS2ROW ;ON=OFS2 ;VD=                                                                    OFS2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs3row,         'VN=             N_OFS3ROW ;ON=OFS3 ;VD=                                                                    OFS3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs4row,         'VN=             N_OFS4ROW ;ON=OFS4 ;VD=                                                                    OFS4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs5row,         'VN=             N_OFS5ROW ;ON=OFS5 ;VD=                                                                    OFS5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofstrow,         'VN=             N_OFSTROW ;ON=OFST ;VD=                                                                    OFSTROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs1row,         'VN=             N_ABS1ROW ;ON=ABS1 ;VD=                                                                    ABS1ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs2row,         'VN=             N_ABS2ROW ;ON=ABS2 ;VD=                                                                    ABS2ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs3row,         'VN=             N_ABS3ROW ;ON=ABS3 ;VD=                                                                    ABS3ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs4row,         'VN=             N_ABS4ROW ;ON=ABS4 ;VD=                                                                    ABS4ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs5row,         'VN=             N_ABS5ROW ;ON=ABS5 ;VD=                                                                    ABS5ROW  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abstrow,         'VN=             N_ABSTROW ;ON=ABST ;VD=                                                                    ABSTROW  Description [units] ;VS=A                                ;VB=p0' )
!
!
  PHYVAR2D(n_exs1rol,         'VN=             N_EXS1ROL ;ON=E1XL ;VD=                                                                    EXS1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs2rol,         'VN=             N_EXS2ROL ;ON=E2XL ;VD=                                                                    EXS2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs3rol,         'VN=             N_EXS3ROL ;ON=E3XL ;VD=                                                                    EXS3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs4rol,         'VN=             N_EXS4ROL ;ON=E4XL ;VD=                                                                    EXS4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exs5rol,         'VN=             N_EXS5ROL ;ON=E5XL ;VD=                                                                    EXS5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_exstrol,         'VN=             N_EXSTROL ;ON=ETXL ;VD=                                                                    EXSTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods1rol,         'VN=             N_ODS1ROL ;ON=O1DL ;VD=                                                                    ODS1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods2rol,         'VN=             N_ODS2ROL ;ON=O2DL ;VD=                                                                    ODS2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods3rol,         'VN=             N_ODS3ROL ;ON=O3DL ;VD=                                                                    ODS3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods4rol,         'VN=             N_ODS4ROL ;ON=O4DL ;VD=                                                                    ODS4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ods5rol,         'VN=             N_ODS5ROL ;ON=O5DL ;VD=                                                                    ODS5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odstrol,         'VN=             N_ODSTROL ;ON=OTDL ;VD=                                                                    ODSTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_odsvrol,         'VN=             N_ODSVROL ;ON=OVDL ;VD=                                                                    ODSVROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs1rol,         'VN=             N_OFS1ROL ;ON=O1FL ;VD=                                                                    OFS1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs2rol,         'VN=             N_OFS2ROL ;ON=O2FL ;VD=                                                                    OFS2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs3rol,         'VN=             N_OFS3ROL ;ON=O3FL ;VD=                                                                    OFS3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs4rol,         'VN=             N_OFS4ROL ;ON=O4FL ;VD=                                                                    OFS4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofs5rol,         'VN=             N_OFS5ROL ;ON=O5FL ;VD=                                                                    OFS5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_ofstrol,         'VN=             N_OFSTROL ;ON=OTFL ;VD=                                                                    OFSTROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs1rol,         'VN=             N_ABS1ROL ;ON=A1BL ;VD=                                                                    ABS1ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs2rol,         'VN=             N_ABS2ROL ;ON=A2BL ;VD=                                                                    ABS2ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs3rol,         'VN=             N_ABS3ROL ;ON=A3BL ;VD=                                                                    ABS3ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs4rol,         'VN=             N_ABS4ROL ;ON=A4BL ;VD=                                                                    ABS4ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abs5rol,         'VN=             N_ABS5ROL ;ON=A5BL ;VD=                                                                    ABS5ROL  Description [units] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_abstrol,         'VN=             N_ABSTROL ;ON=ATBL ;VD=                                                                    ABSTROL  Description [units] ;VS=A                                ;VB=p0' )
!
IF_BLOCK_END
IF_BLOCK(options%use_cosp)
!! COSP INPUT
!
  PHYVAR3D(n_rmixrow,         'VN=             N_RMIXROW ;ON=RMIX ;VD=                                                      RMIXROW  RAIN MIXING RATIO [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_smixrow,         'VN=             N_SMIXROW ;ON=SMIX ;VD=                                                      SMIXROW  SNOW MIXING RATIO [dimensionless] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_rrefrow,         'VN=             N_RREFROW ;ON=RREF ;VD=                                                     RREFROW  RAIN EFFECTIVE PARTICLE RADIUS [m] ;VS=T                                ;VB=p0' )
!
  PHYVAR3D(n_srefrow,         'VN=             N_SREFROW ;ON=SREF ;VD=                                                     SREFROW  SNOW EFFECTIVE PARTICLE RADIUS [m] ;VS=T                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%xtradust)
!
  PHYVAR2D(n_duwdrow,         'VN=             N_DUWDROW ;ON=DUWD ;VD=                                    DUWDROW  Wind speed used to calculate dust emissions [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_dustrow,         'VN=             N_DUSTROW ;ON=DUST ;VD=                            DUSTROW  Friction velocity used to calculate dust emissions [cm/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_duthrow,         'VN=             N_DUTHROW ;ON=DUTH ;VD=                  DUTHROW  Threshold friction velocity in calculation of dust emissions [cm/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_usmkrow,         'VN=             N_USMKROW ;ON=USMK ;VD= USMKROW  Likelyhood of friction velocity exceeding threshold in dust emission scheme [dimension ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fallrow,         'VN=             N_FALLROW ;ON=FALL ;VD=                                                  FALLROW  Total dust emission flux [g/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fa10row,         'VN=             N_FA10ROW ;ON=FA10 ;VD=                   FA10ROW  Dust emission flux for particles smaller than 10 micron [g/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fa2row,          'VN=              N_FA2ROW ;ON= FA2 ;VD=                    FA2ROW   Dust emission flux for particles smaller than 2 micron [g/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_fa1row,          'VN=              N_FA1ROW ;ON= FA1 ;VD=                    FA1ROW   Dust emission flux for particles smaller than 1 micron [g/(m2-sec)] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_gustrow,         'VN=             N_GUSTROW ;ON=GUST ;VD=                            GUSTROW  Gustiness factor enhancement for surface wind speed [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_zspdrow,         'VN=             N_ZSPDROW ;ON=ZSPD ;VD=                      ZSPDROW  Surface wind speed including gustiness factor enhancement [m/sec] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_vgfrrow,         'VN=             N_VGFRROW ;ON=VGFR ;VD=                                     VGFRROW  Vegetation fraction in grid square [dimensionless] ;VS=A                                ;VB=p0' )
!
  PHYVAR2D(n_smfrrow,         'VN=             N_SMFRROW ;ON=SMFR ;VD=                                  SMFRROW  Soil moisture fraction in grid square [dimensionless] ;VS=A                                ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x01)
!
  PHYVAR3D(n_x01row,          'VN=              N_X01ROW ;ON=X1xx ;VD=                                       X01ROW  Physics tracer field #1 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x02)
!
  PHYVAR3D(n_x02row,          'VN=              N_X02ROW ;ON=X2xx ;VD=                                       X02ROW  Physics tracer field #2 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x03)
!
  PHYVAR3D(n_x03row,          'VN=              N_X03ROW ;ON=X3xx ;VD=                                       X03ROW  Physics tracer field #3 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x04)
!
  PHYVAR3D(n_x04row,          'VN=              N_X04ROW ;ON=X4xx ;VD=                                       X04ROW  Physics tracer field #4 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x05)
!
  PHYVAR3D(n_x05row,          'VN=              N_X05ROW ;ON=X5xx ;VD=                                       X05ROW  Physics tracer field #5 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x06)
!
  PHYVAR3D(n_x06row,          'VN=              N_X06ROW ;ON=X6xx ;VD=                                       X06ROW  Physics tracer field #6 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x07)
!
  PHYVAR3D(n_x07row,          'VN=              N_X07ROW ;ON=X7xx ;VD=                                       X07ROW  Physics tracer field #7 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x08)
!
  PHYVAR3D(n_x08row,          'VN=              N_X08ROW ;ON=X8xx ;VD=                                       X08ROW  Physics tracer field #8 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END
IF_BLOCK(options%x09)
!
  PHYVAR3D(n_x09row,          'VN=              N_X09ROW ;ON=X9xx ;VD=                                       X09ROW  Physics tracer field #9 specified by user [Kg/Kg] ;VS=T*'//                 C_NTRAC//' ;VB=p0' )
IF_BLOCK_END

! BUS ENT

! BUS DYN
  PHYVAR3D(gz_moins,          'VN=PW_GZ:M     ;ON=GZM  ;VD=geopotential at t-dt on momentum levels                      ;VS=M               ;VB=d1' )

  PHYVAR3D(humoins,           'VN=TR/hu:M     ;ON=H8   ;VD=specific humidity at t-dt                                    ;VS=T               ;VB=d1' )
  PHYVAR3D(huphytd,           'VN=phytd_hu    ;ON=QPHY ;VD=total Q tendency due to physics                              ;VS=T               ;VB=v1' )
  PHYVAR3D(huplus ,           'VN=TR/hu:P     ;ON=UH   ;VD=specific humidity at t+dt                                    ;VS=T               ;VB=d1;IN=HU')


  PHYVAR3D(sigm   ,           'VN=PW_PM:M     ;ON=SL   ;VD=sigma momentum values                                        ;VS=M               ;VB=d1' )
  PHYVAR3D(sigt   ,           'VN=PW_PT:M     ;ON=SIGT ;VD=sigma thermo values                                          ;VS=T               ;VB=d1' )

  PHYVAR3D(tmoins ,           'VN=PW_TT:M     ;ON=T8   ;VD=temperature at t-dt                                          ;VS=T               ;VB=d1' )
  PHYVAR3D(tphytd ,           'VN=phytd_tt    ;ON=TPHY ;VD=total T tendency due to physics                              ;VS=T               ;VB=v1' )
  PHYVAR3D(tplus  ,           'VN=PW_TT:P     ;ON=2T   ;VD=temperature at t+dt                                          ;VS=T               ;VB=d1;IN=TT')

  PHYVAR3D(umoins ,           'VN=PW_UU:M     ;ON=U8   ;VD=wind speed along-x at t-dt                                   ;VS=M               ;VB=d1' )
  PHYVAR3D(uphytd ,           'VN=phytd_uu    ;ON=UPHY ;VD=total U tendency due to physics                              ;VS=M               ;VB=v1' )
  PHYVAR3D(uplus  ,           'VN=PW_UU:P     ;ON=UP   ;VD=wind speed along-x at t+dt                                   ;VS=M               ;VB=d1;IN=UU')

  PHYVAR3D(vmoins ,           'VN=PW_VV:M     ;ON=V8   ;VD=wind speed along-y at t-dt                                   ;VS=M               ;VB=d1' )
  PHYVAR3D(vphytd ,           'VN=phytd_vv    ;ON=VPHY ;VD=total V tendency due to physics                              ;VS=M               ;VB=v1' )
  PHYVAR3D(vplus  ,           'VN=PW_VV:P     ;ON=VP   ;VD=wind speed along-y at t+dt                                   ;VS=M               ;VB=d1;IN=VV')
  PHYVAR3D(wplus  ,           'VN=PW_WZ:P     ;ON=WP  ;VD=wind speed along-z at t+dt                                    ;VS=T               ;VB=d1;IN=WW')

  PHYVAR2D(me_moins,          'VN=PW_ME:M      ;ON=MEM ;VD=driver topography at t-dt                      ;VS=A                    ;VB=d1')
  PHYVAR2D(p0_plus ,          'VN=PW_P0:P      ;ON=P0P ;VD=driver surface pressure at t+dt                ;VS=A                    ;VB=d1; MIN=0')

  PHYVAR2D(dlat   ,           'VN=dlat        ;ON=LA   ;VD=latitude                                                     ;VS=A               ;VB=p0' )
  PHYVAR2D(dlon   ,           'VN=dlon        ;ON=LO   ;VD=longitude                                                    ;VS=A               ;VB=p0' )
  PHYVAR2D(dxdy   ,           'VN=dxdy        ;ON=DX   ;VD=area of each model grid tile                                 ;VS=A               ;VB=p0' )
  PHYVAR2D(tdmask ,           'VN=tdmask      ;ON=MPTD ;VD=Horizontal weight for tendency application                   ;VS=A               ;VB=p0' )

  PHYVAR3D(ssamoins,          'VN=TR/ssa:M   ;ON=TRM1  ;VD=advective tracer number 1 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(ssaphytd,          'VN=phytd_ssa   ;ON=TRT1  ;VD=advective tracer tendency number 1                              ;VS=T               ;VB=v1' )
  PHYVAR3D(ssaplus,           'VN=TR/ssa:P    ;ON=TRP1  ;VD=advective tracer number 1 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(sscmoins,          'VN=TR/ssc:M   ;ON=TRM2  ;VD=advective tracer number 2 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(sscphytd,          'VN=phytd_ssc   ;ON=TRT2  ;VD=advective tracer tendency number 2                              ;VS=T               ;VB=v1' )
  PHYVAR3D(sscplus,           'VN=TR/ssc:P    ;ON=TRP2  ;VD=advective tracer number 2 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(duamoins,          'VN=TR/dua:M   ;ON=TRM3  ;VD=advective tracer number 3 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(duaphytd,          'VN=phytd_dua   ;ON=TRT3  ;VD=advective tracer tendency number 3                              ;VS=T               ;VB=v1' )
  PHYVAR3D(duaplus,           'VN=TR/dua:P    ;ON=TRP3  ;VD=advective tracer number 3 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(ducmoins,          'VN=TR/duc:M   ;ON=TRM4  ;VD=advective tracer number 4 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(ducphytd,          'VN=phytd_duc   ;ON=TRT4  ;VD=advective tracer tendency number 4                              ;VS=T               ;VB=v1' )
  PHYVAR3D(ducplus,           'VN=TR/duc:P    ;ON=TRP4  ;VD=advective tracer number 4 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(dmsmoins,          'VN=TR/dms:M   ;ON=TRM5  ;VD=advective tracer number 5 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(dmsphytd,          'VN=phytd_dms   ;ON=TRT5  ;VD=advective tracer tendency number 5                              ;VS=T               ;VB=v1' )
  PHYVAR3D(dmsplus,           'VN=TR/dms:P    ;ON=TRP5  ;VD=advective tracer number 5 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(so2moins,          'VN=TR/so2:M   ;ON=TRM6  ;VD=advective tracer number 6 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(so2phytd,          'VN=phytd_so2   ;ON=TRT6  ;VD=advective tracer tendency number 6                              ;VS=T               ;VB=v1' )
  PHYVAR3D(so2plus,           'VN=TR/so2:P    ;ON=TRP6  ;VD=advective tracer number 6 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(so4moins,          'VN=TR/so4:M   ;ON=TRM7  ;VD=advective tracer number 7 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(so4phytd,          'VN=phytd_so4   ;ON=TRT7  ;VD=advective tracer tendency number 7                              ;VS=T               ;VB=v1' )
  PHYVAR3D(so4plus,           'VN=TR/so4:P    ;ON=TRP7  ;VD=advective tracer number 7 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(bcomoins,          'VN=TR/bco:M   ;ON=TRM8  ;VD=advective tracer number 8 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(bcophytd,          'VN=phytd_bco   ;ON=TRT8  ;VD=advective tracer tendency number 8                              ;VS=T               ;VB=v1' )
  PHYVAR3D(bcoplus,           'VN=TR/bco:P    ;ON=TRP8  ;VD=advective tracer number 8 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(bcymoins,          'VN=TR/bcy:M   ;ON=TRM9  ;VD=advective tracer number 9 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(bcyphytd,          'VN=phytd_bcy   ;ON=TRT9  ;VD=advective tracer tendency number 9                              ;VS=T               ;VB=v1' )
  PHYVAR3D(bcyplus,           'VN=TR/bcy:P    ;ON=TRP9  ;VD=advective tracer number 9 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(ocomoins,          'VN=TR/oco:M   ;ON=TRMA  ;VD=advective tracer number 10 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(ocophytd,          'VN=phytd_oco   ;ON=TRTA  ;VD=advective tracer tendency number 10                              ;VS=T               ;VB=v1' )
  PHYVAR3D(ocoplus,           'VN=TR/oco:P    ;ON=TRPA  ;VD=advective tracer number 10 at t+dt                                    ;VS=T               ;VB=d1')

  PHYVAR3D(ocymoins,          'VN=TR/ocy:M   ;ON=TRMB  ;VD=advective tracer number 11 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(ocyphytd,          'VN=phytd_ocy   ;ON=TRTB  ;VD=advective tracer tendency number 11                              ;VS=T               ;VB=v1' )
  PHYVAR3D(ocyplus,           'VN=TR/ocy:P    ;ON=TRPB  ;VD=advective tracer number 11 at t+dt                                    ;VS=T               ;VB=d1')

IF_BLOCK(options%carbon)
  PHYVAR3D(co2moins,          'VN=TR/co2:M   ;ON=TRMC  ;VD=advective tracer number 12 at t-dt                                   ;VS=T               ;VB=d1' )
  PHYVAR3D(co2phytd,          'VN=phytd_co2   ;ON=TRTC  ;VD=advective tracer tendency number 12                              ;VS=T               ;VB=v1' )
  PHYVAR3D(co2plus,           'VN=TR/co2:P    ;ON=TRPC  ;VD=advective tracer number 12 at t+dt                                    ;VS=T               ;VB=d1')
IF_BLOCK_END

  PHYVAR3D(lwc    ,           'VN=LWC         ;ON=LWC  ;VD=non advective tracer number 1 ;VS=T               ;VB=p0' )
  PHYVAR3D(iwc    ,           'VN=IWC         ;ON=IWC  ;VD=non advective tracer number 2 ;VS=T               ;VB=p0' )
  PHYVAR3D(hpo    ,           'VN=HPO         ;ON=HPO  ;VD=non advective tracer number 3 ;VS=T               ;VB=p0' )
  PHYVAR3D(H2O    ,           'VN=H2O         ;ON=H2O  ;VD=non advective tracer number 4 ;VS=T               ;VB=p0' )

  PHYVAR2D(wrk_sst   ,        'VN=WRK_SST         ;ON=SSTW  ;VD=working bus for reading sst                                          ;VS=A               ;VB=p1 ;IN=  GT ' )

  PHYVAR2D(sic_ent   ,        'VN=SIC_ENT         ;ON=SICW  ;VD=entry bus for reading sic                                          ;VS=A               ;VB=e1 ;IN= SIC0 ' )

  PHYVAR2D(sicn_ent  ,        'VN=SICN_ENT        ;ON=SCNW  ;VD=entry bus for reading sicn                                         ;VS=A               ;VB=e1 ;IN= SCN0 ' )

!!> \file
!!> This is an example of adding text at the end of the routine.
!!! Your detailed description of the routine can be put here, including scientific
!!! numerics, and another other important information.
!!! Doxygen should be able to translate LaTeX and it is possible to include
!!! references using "\cite", for example, \cite vonSalzen2013.
!!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!!! or in the equation environment \n
!!! (NOTE that HTML will not number the equation but it will in LaTeX),
!!! \f{equation}{
!!!  F_1=ma_1
!!! \f}
