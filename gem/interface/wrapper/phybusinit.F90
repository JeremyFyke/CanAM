#include "cppdef_config.h"
!!>\file
!!>\brief Brief description of the routine purpose.
!!!
!!! @author Routine author name(s)
!!
!! For the units specification, the following conventions have been
!! adopted for dimensionless fields:
!! - Explict fields like albedo and cloud amount, etc., which could be either fractions or %, will be indicated as such.
!! - Where it is convention and sensible write ratios explicitly, e.g., mixing ratios would be written as [Kg/Kg].
!! - All other dimensionless fields would be [dimensionless],
!!
!! All tiled fields are instantaneous unless otherwise noted.
!C===================================================================
!C     * GENERAL PHYSICS ARRAYS.
!C
!      REAL LUINROW,LUIMROW,LRINROW,LRIMROW
!      REAL ILMOROW,LLAKROW,LDMXROW,LZICROW
#if defined (flake)
!      REAL LTAVROW,LTICROW,LTSNROW,LSHPROW
!      REAL LTMXROW,LTWBROW,LZSNROW
#endif
#if defined (cslm)
!      REAL NLKLROW
#endif
!      REAL LAMNROT,LAMXROT,LNZ0ROT,MVROT
!      REAL MVROW,NO3ROW,NH3ROW,NH4ROW,NO3ROL,NH3ROL,NH4ROL
!      REAL LW_EXT_SA_ROW, LW_EXT_SA_ROL,
!     &     LW_SSA_SA_ROW, LW_SSA_SA_ROL,
!     &     LW_G_SA_ROW,   LW_G_SA_ROL
!      REAL NTROW,N20ROW,N50ROW,N100ROW,N200ROW
!
!
      Subroutine phybusinit (n,nk)
        use phy_options
        use phybus
        use psizes_19
      implicit none
#include <arch_specific.hf>
      Integer n,nk

!#include "psizes_18.cdk"
!#include "isizes.cdk"
        character*4 :: C_IM_NBS,C_NBS,C_IM,C_IGND,C_LEVOZ,C_LEVOZC,C_NTRAC,C_LEVWF,  &
                       C_LEVAIR,C_NTLD,C_NTLD_ICAN,C_NTLD_ICANP1,C_NTLD_IGND,C_NTLD_4,C_2_NTRAC,  &
                       C_NTLD_ICAN_IGND,C_NTLD_ICTEM_IGND,C_NTLD_ICTEM,N_NK


        character*4 :: C_4, C_2, C_NLKLM, C_NTLD_2, C_NTLD_ICTEMP1,  &
                       C_ILEVP2, C_ILEVP2_NRFP, C_NRFP, C_KEXTT,     &
                       C_KEXTT_NRMFLD, C_NRMFLD, C_ISAINTT,          &
                       C_ISAINTT_NRMFLD, C_ISAINTT_KINTT,            &
                       C_ISAINTT_KINTT_NRMFLD, C_ISDNUM,            &
                       C_ISDIAG, C_ISDUST,C_ICTEM,C_LEVOX,C_IM_ILEV
#if defined explvol
        character*4 :: C_LEVSA_NBS, C_LEVSA_NBL, C_LEVSA
#endif

        write(C_IGND,'(i4)') ignd
        write(C_NBS,'(i4)') nbs
        write(C_NTLD,'(i4)') NTLD
        write(C_NTLD_4,'(i4)') NTLD*4
        write(C_NTLD_2,'(i4)') NTLD*2
        write(C_IM,'(i4)') IM
        write(C_IM_NBS,'(i4)') IM*nbs
        write(C_NTLD_ICAN,'(i4)') NTLD*ican
        write(C_NTLD_ICANP1,'(i4)') NTLD*(ican+1)
        write(C_NTLD_IGND,'(i4)') NTLD*ignd
        write(C_LEVOZ,'(i4)') levoz
        write(C_LEVOZC,'(i4)') levozc
        write(C_NTRAC,'(i4)') ntrac
        write(C_2_NTRAC,'(i4)') ntrac*2
        write(C_LEVWF,'(i4)') levwf
        write(C_LEVAIR,'(i4)') levair
        write(C_NTLD_ICAN_IGND,'(i4)') NTLD*ican*ignd
        write(C_NTLD_ICTEM_IGND,'(i4)') NTLD*ictem*ignd
        write(C_NTLD_ICTEM,'(i4)') NTLD*ictem
        write(C_NTLD_ICTEMP1,'(i4)') NTLD*ictemp1
        write(C_ICTEM,'(i4)') ictem
        write(N_NK,'(i4)') nk
        write(C_NLKLM,'(i4)') NLKLM
        write(C_ILEVP2,'(i4)') ilev+2
        C_4="   4"
        C_2="   2"
        write(C_LEVOX,'(i4)') levox
        write(C_IM_ILEV,'(i4)') im*ilev

#if defined explvol
        write(C_LEVSA_NBS,'(i4)') LEVSA*NBS
        write(C_LEVSA_NBL,'(i4)') LEVSA*NBL
        write(C_LEVSA,'(i4)') LEVSA
#endif

!
!
        call gesdict (n, nk,              N_ALMCROW , 'VN=             N_ALMCROW ;ON=ALMC ;VD=                    ALMCROW  Clear-sky  variance mixing length for statistical cloud scheme. [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ALMXROW , 'VN=             N_ALMXROW ;ON=ALMX ;VD=                    ALMXROW  Cloudy-sky variance mixing length for statistical cloud scheme. [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CICROW , 'VN=              N_CICROW ;ON= CIC ;VD=                                                          CICROW  Cloud ice mixing ratio [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLCVROW , 'VN=             N_CLCVROW ;ON=CLCV ;VD=                                         CLCVROW  Deep convection cloud fraction [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLDROW , 'VN=              N_CLDROW ;ON= CLD ;VD=                                                          CLDROW  Cloud fraction [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLWROW , 'VN=              N_CLWROW ;ON= CLW ;VD=                                                 CLWROW  Cloud liquid water mixing ratio [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSALROL , 'VN=             N_CSALROL ;ON=CSAL ;VD= CSALROL  Instantaneous clear-sky solar band-specific surface albedo aggregated over all tiles.  ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSALROT , 'VN=             N_CSALROT ;ON=CSAT ;VD=                     CSALROT  Tiled clear-sky solar band-specific surface albedo [dimensionless] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CVARROW , 'VN=             N_CVARROW ;ON=CVAR ;VD=                                                                 CVARROW  Cloud variance [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVMCROW , 'VN=             N_CVMCROW ;ON=CVMC ;VD=                         CVMCROW  Field contributing to variance from convection [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVSGROW , 'VN=             N_CVSGROW ;ON=CFSG ;VD= CVSGROW  Contribution to the variance of the supersaturation variable die to convective process ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_H2O2ROL , 'VN=             N_H2O2ROL ;ON=H2OL ;VD=                              H2O2ROL  Target interpolation field for H2O2 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN= H2OL ') 
!
        call gesdict (n, nk,              N_H2O2ROW , 'VN=             N_H2O2ROW ;ON=H2O2 ;VD=                                                H2O2ROW  H2O2 Oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HNO3ROL , 'VN=             N_HNO3ROL ;ON=HNOL ;VD=                              HNO3ROL  Target interpolation field for HNO3 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN= HNOL ') 
!
        call gesdict (n, nk,              N_HNO3ROW , 'VN=             N_HNO3ROW ;ON=HNO3 ;VD=                                                HNO3ROW  HNO3 Oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,               N_HRLROW , 'VN=              N_HRLROW ;ON=HRL" ;VD=                                                      HRLROW  All-sky thermal heating rate [K/s] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HRSROW , 'VN=              N_HRSROW ;ON=HRS" ;VD=                                                         HRSROW  All-sky solarheating rate [K/s] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HRLCROW , 'VN=             N_HRLCROW ;ON=HLCR ;VD=                                                   HRLCROW  Clear-sky thermal heating rate [K/s] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HRSCROW , 'VN=             N_HRSCROW ;ON=HSCR ;VD=                                                     HRSCROW  Clear-sky solar heating rate [K/s] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_NH3ROL , 'VN=              N_NH3ROL ;ON=NH3L ;VD=                                NH3ROL  Target interpolation field for NH3 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN= NH3L ') 
!
        call gesdict (n, nk,               N_NH3ROW , 'VN=              N_NH3ROW ;ON= NH3 ;VD=                                                  NH3ROW  NH3 oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,               N_NH4ROL , 'VN=              N_NH4ROL ;ON=NH4L ;VD=                                NH4ROL  Target interpolation field for NH4 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN= NH4L ') 
!
        call gesdict (n, nk,               N_NH4ROW , 'VN=              N_NH4ROW ;ON= NH4 ;VD=                                                  NH4ROW  NH4 oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,               N_NO3ROL , 'VN=              N_NO3ROL ;ON=NO3L ;VD=                                NO3ROL  Target interpolation field for NO3 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN= NO3L ') 
!
        call gesdict (n, nk,               N_NO3ROW , 'VN=              N_NO3ROW ;ON= NO3 ;VD=                                                  NO3ROW  NO3 oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,                N_O3ROL , 'VN=               N_O3ROL ;ON= O3L ;VD=                                  O3ROL  Target interpolation field for O3 oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN=  O3L ') 
!
        call gesdict (n, nk,                N_O3ROW , 'VN=               N_O3ROW ;ON=  O3 ;VD=                                                            O3ROW  O3 Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,               N_O3CROL , 'VN=              N_O3CROL ;ON=O3CL ;VD=                         O3CROL  Target interpolation field for O3C chemical ozone [m3/m3(VMR)]  ;VS=row*'//                C_LEVOZC//'  ;VB=p1 ;IN= O3CL ') 
!
        call gesdict (n, nk,               N_O3CROW , 'VN=              N_O3CROW ;ON= O3C ;VD=              O3CROW  Chemical ozone concentration used in chemistry and convection [m3/m3(VMR)] ;VS=row*'//                C_LEVOZC//' ;VB=p1' )
!
        call gesdict (n, nk,                N_OHROL , 'VN=               N_OHROL ;ON= OHL ;VD=                                  OHROL  Target interpolation field for OH oxidant [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOX//'  ;VB=p1 ;IN=  OHL ') 
!
        call gesdict (n, nk,                N_OHROW , 'VN=               N_OHROW ;ON=  OH ;VD=                                                    OHROW  OH oxidant Concentration [m3/m3(VMR)] ;VS=row*'//                 C_LEVOX//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OMETROW , 'VN=             N_OMETROW ;ON=OMET ;VD=                                            OMETROW  Vertical velocity (positive downwards) [Pa] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_OZROL , 'VN=               N_OZROL ;ON=  OZ ;VD=                             OZROL  Target interpolation field for radiative ozone [m3/m3(VMR)]  ;VS=row*'//                 C_LEVOZ//'  ;VB=p1 ;IN=   OZ ') 
!
        call gesdict (n, nk,                N_OZROW , 'VN=               N_OZROW ;ON= OZL ;VD=                             OZROW  Radiative ozone concentration used in radiation [m3/m3(VMR)] ;VS=row*'//                 C_LEVOZ//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QWF0ROL , 'VN=             N_QWF0ROL ;ON=QWF0 ;VD=                 QWF0ROL  Absolute value of moisture physics tendencies at time T0 [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QWFMROL , 'VN=             N_QWFMROL ;ON=QWFM ;VD=                QWFMROL  Absolute value of moisture physics tendencies at time T-1 [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_RHROW , 'VN=               N_RHROW ;ON=  RH ;VD=                                                        RHROW  Relative humidity [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SALBROL , 'VN=             N_SALBROL ;ON=SALB ;VD= SALBROL  Instantaneous all-sky solar band-specific surface albedo aggregated over all tiles. [d ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SALBROT , 'VN=             N_SALBROT ;ON=SALT ;VD=                       SALBROT  Tiled all-sky solar band-specific surface albedo [dimensionless] ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SCDNROW , 'VN=             N_SCDNROW ;ON=SCDN ;VD=                              SCDNROW  Shallow cumulus cloud droplet number concentration [1/m3] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SCLFROW , 'VN=             N_SCLFROW ;ON=SCLF ;VD=                                         SCLFROW  Shallow cumulus cloud fraction [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLWCROW , 'VN=             N_SLWCROW ;ON=SLWC ;VD=                                      SLWCROW  Shallow cumulus cloud liquid mixing ratio [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TACNROW , 'VN=             N_TACNROW ;ON=TACN ;VD=                                                    TACNROW  Cloud optical depth [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBNDROL , 'VN=             N_TBNDROL ;ON=TBNL ;VD=       TBNDROL  Number of times temperatures are clipped on a radiative timestep [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBNDROW , 'VN=             N_TBNDROW ;ON=TBND ;VD=  TBNDROW  Average number of times temperatures are clipped over ISRAD timesteps [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EA55ROL , 'VN=             N_EA55ROL ;ON=E55L ;VD=     EA55ROL  Instantaneous aerosol extinction optical thickness at 0.55 microns [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EA55ROW , 'VN=             N_EA55ROW ;ON=EA55 ;VD=          EA55ROW  Average aerosol extinction optical thickness at 0.55 microns  [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WRKAROL , 'VN=             N_WRKAROL ;ON=WRKA ;VD=                        WRKAROL  Vertically integrated aerosol optical thickness [dimensionless] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_WRKBROL , 'VN=             N_WRKBROL ;ON=WRKB ;VD=                     WRKBROL  Vertically integrated aerosol absorption thickness [dimensionless] ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZDETROW , 'VN=             N_ZDETROW ;ON=ZDET ;VD=                                      ZDETROW  Convective liquid cloud water detrainment [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SFRCROL , 'VN=             N_SFRCROL ;ON=SFxx ;VD= SFRCROL  Ratio of in-cloud over clear-sky tracer mixing ratios from the previous time step.  [d ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ALTIROW , 'VN=             N_ALTIROW ;ON=ALTI ;VD=                                                     ALTIROW  Average height above sea level [m] ;VS=sls                                ;VB=p1' )
!C
!C     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
!C     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
!C
!
        call gesdict (n, nk,              N_FTOXROW , 'VN=             N_FTOXROW ;ON=FTOX ;VD=                                          FTOXROW  Net eastward  gravity wave momentum flux [Nm] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FTOYROW , 'VN=             N_FTOYROW ;ON=FTOY ;VD=                                          FTOYROW  Net northward gravity wave momentum flux [Nm] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TDOXROW , 'VN=             N_TDOXROW ;ON=TDOX ;VD=                                           TDOXROW  Net eastward  gravity wave tendency [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TDOYROW , 'VN=             N_TDOYROW ;ON=TDOY ;VD=                                           TDOYROW  Net northward gravity wave tendency [m/sec2] ;VS=sls                                ;VB=p1' )
!C
!C     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
!C     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
!C     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
!C
!
        call gesdict (n, nk,              N_PHIEROW , 'VN=             N_PHIEROW ;ON=PHIE ;VD= PHIEROW  Orientation angle of due east relative to the local zonal direction for GWD [dimension ;VS=row                                 ;VB=p1 ;IN= PHIE ') 
!C
!
        call gesdict (n, nk,              N_ALPHROW , 'VN=             N_ALPHROW ;ON=ALPH ;VD=                                  ALPHROW  Fraction of GWD variance which is 2D [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ALPH ') 
!
        call gesdict (n, nk,              N_BEGIROL , 'VN=             N_BEGIROL ;ON=BEGI ;VD=                    BEGIROL  Net surface energy flux (positive downward) over seaice tile [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGKROL , 'VN=             N_BEGKROL ;ON=BEGK ;VD=           BEGKROL  Net surface energy flux (positive downward) over unresolved lake tile [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGLROL , 'VN=             N_BEGLROL ;ON=BEGL ;VD=                     BEGLROL  Net surface energy flux (positive downward) over land tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BEGOROL , 'VN=             N_BEGOROL ;ON=BEGO ;VD=                BEGOROL  Net surface energy flux (positive downward) over open ocean tile [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BEGROL , 'VN=              N_BEGROL ;ON= BEG ;VD=            BEGROL  Net surface energy flux (positive downward) aggregated over all tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGIROL , 'VN=             N_BWGIROL ;ON=BWGI ;VD=                BWGIROL  Net fresh water flux (positive downward) over seaice tile [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGKROL , 'VN=             N_BWGKROL ;ON=BWGK ;VD=      BWGKROL  Net fresh water flux (positive downward) over unresolved lakes tile [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGLROL , 'VN=             N_BWGLROL ;ON=BWGL ;VD=                 BWGLROL  Net fresh water flux (positive downward) over land tiles [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BWGOROL , 'VN=             N_BWGOROL ;ON=BWGO ;VD=            BWGOROL  Net fresh water flux (positive downward) over open ocean tile [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BWGROL , 'VN=              N_BWGROL ;ON= BWG ;VD=        BWGROL  Net fresh water flux (positive downward) aggregated over all tiles [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CBMFROL , 'VN=             N_CBMFROL ;ON=CBML ;VD=                                                          CBMFROL  Cloud base mass flux [Mb/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CHFXROW , 'VN=             N_CHFXROW ;ON=CHFX ;VD=                                  CHFXROW  Liquid water static energy at cloud base [J/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICTROW , 'VN=             N_CICTROW ;ON=CICT ;VD=                                                                 CICTROW  Ice water path [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLBROL , 'VN=              N_CLBROL ;ON=CLBL ;VD= CLBROL  Instantaneous net clear-sky longwave flux at the surface aggregated over all tiles [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CLBROT , 'VN=              N_CLBROT ;ON=CLBT ;VD=                   CLBROT  Tiled instantaneous net clear-sky longwave flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDTROW , 'VN=             N_CLDTROW ;ON=CLDT ;VD=                                           CLDTROW  Average total cloud fraction [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDOROL , 'VN=             N_CLDOROL ;ON=CLOL ;VD=       CLDOROL  Instantaneous total cloud fraction above a certain optical depth [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDOROW , 'VN=             N_CLDOROW ;ON=CLDO ;VD=             CLDOROW  Average total cloud fraction above a certain optical depth [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDAROL , 'VN=             N_CLDAROL ;ON=CLAL ;VD=        CLDAROL  Instantaneous total cloud fraction that is consistent with WRKB [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDAROW , 'VN=             N_CLDAROW ;ON=CLDA ;VD=              CLDAROW  Average total cloud fraction that is consistent with WRKB [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLWTROW , 'VN=             N_CLWTROW ;ON=CLWT ;VD=                                                              CLWTROW  Liquid water path [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CQFXROW , 'VN=             N_CQFXROW ;ON=CQFX ;VD=                                   CQFXROW  Total water flux at cumulus cloud base [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSBROL , 'VN=              N_CSBROL ;ON=CSBL ;VD=  CSBROL  Instantaneous net clear-sky solar flux at the surface aggregated over all tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSBROT , 'VN=              N_CSBROT ;ON=CSBT ;VD=                      CSBROT  Tiled instantaneous net clear-sky solar flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSDROL , 'VN=              N_CSDROL ;ON=CSDL ;VD= CSDROL  Instantaneous direct clear-sky solar flux at the surface aggregated over all tiles [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSDROT , 'VN=              N_CSDROT ;ON=CSDT ;VD=                                 CSDROT  Tiled direct clear-sky solar flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSFROL , 'VN=              N_CSFROL ;ON=CSFL ;VD= CSFROL  Instantaneous diffuse clear-sky solar flux at the surface aggregated over all tiles [W/ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CSFROT , 'VN=              N_CSFROT ;ON=CSFT ;VD=                                CSFROT  Tiled diffuse clear-sky solar flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_CSZROL , 'VN=              N_CSZROL ;ON=CSZL ;VD=                                    CSZROL  Instantaneous cosine of zenith angle [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DELTROW , 'VN=             N_DELTROW ;ON=DELT ;VD=          DELTROW  Normalized net slope of 2D ridge for GWD (-1 <= DELTA <= 1)  [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= DELT ') 
!
        call gesdict (n, nk,              N_DMSOROL , 'VN=             N_DMSOROL ;ON=DMSL ;VD=                                    DMSOROL  Target oceanic DMS concentrations (Kettle) [Kg/Kg]  ;VS=row                                 ;VB=p1 ;IN= DMSL ') 
!
        call gesdict (n, nk,              N_DMSOROW , 'VN=             N_DMSOROW ;ON=DMSO ;VD=                                    DMSOROW  Current oceanic DMS concentrations (Kettle) [Kg/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDMSROL , 'VN=             N_EDMSROL ;ON=EDML ;VD=                                               EDMSROL  Target DMS land emissions [Kg/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= EDML ') 
!
        call gesdict (n, nk,              N_EDMSROW , 'VN=             N_EDMSROW ;ON=EDMS ;VD=                                               EDMSROW  Current DMS land emissions [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EMISROW , 'VN=             N_EMISROW ;ON=EMIS ;VD=             EMISROW  Instantaneous surface emissivity aggregated over all tiles [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EMISROT , 'VN=             N_EMISROT ;ON=EMIT ;VD=                                               EMISROT  Tiled surface emissivity [dimensionless] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_ENVROW , 'VN=              N_ENVROW ;ON=  SD ;VD=                                          ENVROW  Sub-grid standard deviation field for GWD [m]  ;VS=row                                 ;VB=p1 ;IN=   SD ') 
!
        call gesdict (n, nk,              N_FDLCROW , 'VN=             N_FDLCROW ;ON=FDLC ;VD=  FDLCROW  Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FDLCROT , 'VN=             N_FDLCROT ;ON=FDCT ;VD=                  FDLCROT  Tiled incident clear-sky longwave downward flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROT , 'VN=              N_FDLROT ;ON=FDLT ;VD=                     FDLROT  Tiled incident all-sky longwave downward flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROW , 'VN=              N_FDLROW ;ON= FDL ;VD=     FDLROW  Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAMROL , 'VN=             N_FLAMROL ;ON=FLML ;VD=                       FLAMROL  Instantaneous absorbed all-sky thermal flux in moon layer [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAMROW , 'VN=             N_FLAMROW ;ON=FLAM ;VD=                             FLAMROW  Average absorbed all-sky thermal flux in moon layer [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLANROW , 'VN=             N_FLANROW ;ON=FLAN ;VD=               FLANROW  Average absorption of non-LTE thermal radiation in the atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLANROL , 'VN=             N_FLANROL ;ON=FLNL ;VD=         FLANROL  Instantaneous absorption of non-LTE thermal radiation in the atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGCROW , 'VN=             N_FLGCROW ;ON=FLGC ;VD=                                      FLGCROW  Net clear-sky longwave flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROW , 'VN=              N_FLGROW ;ON= FLG ;VD=                                FLGROW  Average net longwave downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROT , 'VN=              N_FLGROT ;ON=FLGT ;VD=                    FLGROT  Tiled instantaneous net longwave downward flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLKRROW , 'VN=             N_FLKRROW ;ON=FLKR ;VD= FLKRROW  Fraction of resolved lake in grid cell (this is zero in this model version). [dimensio ;VS=row                                 ;VB=p1 ;IN= FLKR ') 
!
        call gesdict (n, nk,              N_FLKUROW , 'VN=             N_FLKUROW ;ON=FLKU ;VD=                             FLKUROW  Fraction of unresolved lake in grid cell. [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= FLKU ') 
!
        call gesdict (n, nk,              N_FLNDROW , 'VN=             N_FLNDROW ;ON=FLND ;VD=                                        FLNDROW  Fraction of land in grid cell. [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= FLND ') 
!
        call gesdict (n, nk,              N_FSAMROL , 'VN=             N_FSAMROL ;ON=FSML ;VD=                         FSAMROL  Instantaneous absorbed all-sky solar flux in moon layer [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSAMROW , 'VN=             N_FSAMROW ;ON=FSAM ;VD=                               FSAMROW  Average absorbed all-sky solar flux in moon layer [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSANROW , 'VN=             N_FSANROW ;ON=FSAN ;VD=                 FSANROW  Average absorption of non-LTE solar radiation in the atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSANROL , 'VN=             N_FSANROL ;ON=FSNL ;VD=           FSANROL  Instantaneous absorption of non-LTE solar radiation in the atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDCROW , 'VN=             N_FSDCROW ;ON= CSD ;VD=    FSDCROW  Average direct clear-sky solar flux at the surface aggregated over all tiles [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROL , 'VN=              N_FSDROL ;ON=FSDL ;VD= FSDROL  Instantaneous direct solar flux received at the surface aggregated over all tiles [W/m2 ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROT , 'VN=              N_FSDROT ;ON=FSDT ;VD=                    FSDROT  Tiled instantaneous direct solar flux received at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FSDROW , 'VN=              N_FSDROW ;ON= FSD ;VD=                                FSDROW  Average direct solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSFROL , 'VN=              N_FSFROL ;ON=FSFL ;VD= FSFROL  Instantaneous diffuse solar flux received at the surface aggregated over all tiles [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSFROT , 'VN=              N_FSFROT ;ON=FSFT ;VD=                   FSFROT  Tiled instantaneous diffuse solar flux received at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGCROW , 'VN=             N_FSGCROW ;ON=FSGC ;VD=                                         FSGCROW  Net clear-sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGIROL , 'VN=             N_FSGIROL ;ON=FSGI ;VD=         FSGIROL  Average absorbed solar downward flux at the surface of the sea-ice tile [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGOROL , 'VN=             N_FSGOROL ;ON=FSGO ;VD=           FSGOROL  Average absorbed solar downward flux at the surface of the ocean tile [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROT , 'VN=              N_FSGROT ;ON=FSGT ;VD=                  FSGROT  Tiled instantaneous absorbed solar downward flux at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROW , 'VN=              N_FSGROW ;ON= FSG ;VD=                              FSGROW  Average absorbed solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSIROL , 'VN=              N_FSIROL ;ON=FSIL ;VD= FSIROL  Instantaneous near-IR solar flux received at the surface aggregated over all tiles [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSIROT , 'VN=              N_FSIROT ;ON=FSIT ;VD=                   FSIROT  Tiled instantaneous near-IR solar flux received at the surface [W/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSLOROL , 'VN=             N_FSLOROL ;ON=FSLR ;VD= FSLOROL  Instantaneous solar flux at TOA in the overlap region between solar and thermal [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSLOROW , 'VN=             N_FSLOROW ;ON=FSLO ;VD=       FSLOROW  Average solar flux at TOA in the overlap region between solar and thermal [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSOROW , 'VN=              N_FSOROW ;ON= FSO ;VD=                                         FSOROW  Average TOA Incident Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSRROW , 'VN=              N_FSRROW ;ON= FSR ;VD=                                         FSRROW  Average TOA Outgoing Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSRCROW , 'VN=             N_FSRCROW ;ON=FSRC ;VD=                                       FSRCROW  Average TOA Outgoing Clear-Sky solar flux [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSCROW , 'VN=             N_FSSCROW ;ON=FSSC ;VD=                       FSSCROW  Average incident clear-sky solar incident flux at surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSSROW , 'VN=              N_FSSROW ;ON= FSS ;VD=                              FSSROW  Average incident solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROL , 'VN=              N_FSVROL ;ON=FSVL ;VD= FSVROL  Instantaneous visible solar flux received at the surface aggregated over all tiles [W/m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROW , 'VN=              N_FSVROW ;ON= FSV ;VD=                               FSVROW  Average visible solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSVROT , 'VN=              N_FSVROT ;ON=FSVT ;VD=                  FSVROT  Tiled instantaneous visible solar flux received at the surface [W/m2s] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDBROL , 'VN=             N_FSDBROL ;ON=FSDB ;VD= FSDBROL  Instantaneous all-sky direct solar flux received at the surface aggregated over all ti ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSDBROT , 'VN=             N_FSDBROT ;ON=FSDX ;VD= FSDBROT  Instantaneous tiled all-sky direct solar flux received at the surface for each tile an ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSFBROL , 'VN=             N_FSFBROL ;ON=FSFB ;VD= FSFBROL  Instantaneous all-sky diffuse solar flux received at the surface aggregated over all t ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSFBROT , 'VN=             N_FSFBROT ;ON=FSFX ;VD= FSFBROT  Instantaneous tiled all-sky diffuse solar flux received at the surface for each tile a ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSDBROL , 'VN=             N_CSDBROL ;ON=CSDB ;VD= CSDBROL  Instantaneous clear-sky direct solar flux received at the surface aggregated over all  ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSDBROT , 'VN=             N_CSDBROT ;ON=CSDX ;VD= CSDBROT  Instantaneous tiled clear-sky direct solar flux received at the surface for each tile  ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSFBROL , 'VN=             N_CSFBROL ;ON=CSFB ;VD= CSFBROL  Instantaneous clear-sky diffuse solar flux received at the surface aggregated over all ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CSFBROT , 'VN=             N_CSFBROT ;ON=CSFX ;VD= CSFBROT  Instantaneous tiled clear-sky diffuse solar flux received at the surface for each tile ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSBROL , 'VN=             N_FSSBROL ;ON=FSSB ;VD= FSSBROL  Instantaneous all-sky solar flux received at the surface aggregated over all tiles for ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSBROT , 'VN=             N_FSSBROT ;ON=FSSX ;VD= FSSBROT  Instantaneous tiled all-sky solar flux received at the surface for each tile and for e ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSCBROL , 'VN=            N_FSSCBROL ;ON=FSCB ;VD= FSSCBROL  Instantaneous clear-sky solar flux received at the surface aggregated over all tiles  ;VS=row*'//                   C_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSCBROT , 'VN=            N_FSSCBROT ;ON=FSCX ;VD= FSSCBROT  Instantaneous tiled clear-sky solar flux received at the surface for each tile and fo ;VS=row*'//                C_IM_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,               N_GAMROW , 'VN=              N_GAMROW ;ON= GAM ;VD=           GAMROW  Aspect ratio of representative ellipse for GWD (0<= GAM <=1) [dimensionless]  ;VS=row                                 ;VB=p1 ;IN=  GAM ') 
!
        call gesdict (n, nk,              N_GICNROW , 'VN=             N_GICNROW ;ON=GICN ;VD=                          GICNROW  Fraction of land ice (glacier) in grid cell. [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= GICN ') 
!
        call gesdict (n, nk,               N_GTAROW , 'VN=              N_GTAROW ;ON= GTA ;VD=                                               GTAROW  Diurnally-averaged ground temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROW , 'VN=               N_GTROW ;ON=  GT ;VD=                          GTROW  Instantaneous ground temperature aggregated over all tiles [K]  ;VS=row                                 ;VB=p1 ;IN=   GT ') 
!
        call gesdict (n, nk,                N_GTROT , 'VN=               N_GTROT ;ON= GTT ;VD=                                                             GTROT  Tiled ground temperature [K] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROX , 'VN=               N_GTROX ;ON= GTX ;VD=                                   GTROX  Ground temperature averaged over coupling interval [K] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_HFLROW , 'VN=              N_HFLROW ;ON= HFL ;VD=                          HFLROW  Latent heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HFSROW , 'VN=              N_HFSROW ;ON= HFS ;VD=                        HFSROW  Sensible heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HSEAROL , 'VN=             N_HSEAROL ;ON=HSEA ;VD=     HSEAROL  Heat flux from air to ocean through overlying snow and ice (positive down)  [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSGROL , 'VN=             N_OFSGROL ;ON=OFSG ;VD=      OFSGROL  Average solar heat flux absorbed at the surface over the coupling interval [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_OLRROW , 'VN=              N_OLRROW ;ON= OLR ;VD=                             OLRROW  Average all-sky outgoing terrestial radiation at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OLRCROW , 'VN=             N_OLRCROW ;ON=OLRC ;VD=                          OLRCROW  Average clear-sky outgoing terrestial radiation at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PARROL , 'VN=              N_PARROL ;ON= PAR ;VD= PARROL  Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface aggregated ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PARROT , 'VN=              N_PARROT ;ON=PART ;VD= PARROT  Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface for each t ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PBLHROW , 'VN=             N_PBLHROW ;ON=PBLH ;VD=                                            PBLHROW  Height of planetary boundary layer [metres] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PBLTROW , 'VN=             N_PBLTROW ;ON=PBLT ;VD=                            PBLTROW  Top of planetary boundary layer level index [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCHFROW , 'VN=             N_PCHFROW ;ON=PCHF ;VD=               PCHFROW  Higher saving frequency deep-convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPCROW , 'VN=             N_PCPCROW ;ON=PCPC ;VD=                                       PCPCROW  Deep convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PCPROW , 'VN=              N_PCPROW ;ON= PCP ;VD=                                                  PCPROW  Total precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPSROW , 'VN=             N_PCPSROW ;ON=PCPS ;VD=                                    PCPSROW  Shallow convection precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PHISROW , 'VN=             N_PHISROW ;ON=PHIS ;VD=                                                       PHISROW  Surface geopotential. [m2/sec2]  ;VS=row                                 ;VB=p1 ;IN= PHIS ') 
!
        call gesdict (n, nk,              N_PLHFROW , 'VN=             N_PLHFROW ;ON=PLHF ;VD=                   PLHFROW  Higher saving frequency large-scale precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PMSLROL , 'VN=             N_PMSLROL ;ON=PSLL ;VD=                             PMSLROL  Mean sea-level pressure averaged over coupling cycle [hPa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PSAROW , 'VN=              N_PSAROW ;ON= PSA ;VD=                                                                  PSAROW  Surface pressure [hPa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PSHFROW , 'VN=             N_PSHFROW ;ON=PSHF ;VD=            PSHFROW  Higher saving frequency shallow-convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PSIROW , 'VN=              N_PSIROW ;ON= PSI ;VD= PSIROW  Angle that minor axis is rotated from x axis, ie due east) (-PI/2<= PSIM_EAST <= PI/2)  ;VS=row                                 ;VB=p1 ;IN=  PSI ') 
!
        call gesdict (n, nk,              N_PWATROM , 'VN=             N_PWATROM ;ON= PWM ;VD=                                                          PWATROM  Monthly-averaged PWAT [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PWATROW , 'VN=             N_PWATROW ;ON=PWAT ;VD=                                                  PWATROW  Atmosphere precipitable water [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFSROW , 'VN=              N_QFSROW ;ON= QFS ;VD=                                 QFSROW  Averaged moisture flux (positive upwards) [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSLROL , 'VN=             N_QFSLROL ;ON=QFSL ;VD= QFSLROL  Averaged moisture flux over land (positive upwards) over coupling interval [Kg/(m2-sec ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSOROL , 'VN=             N_QFSOROL ;ON=QFSO ;VD= QFSOROL  Averaged moisture flux over open ocean (positive upwards) over coupling interval [Kg/( ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFXROW , 'VN=              N_QFXROW ;ON= QFX ;VD=                       QFXROW  Instantaneous surface flux (positive downward) [(Kg/Kg)  (m/sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPFROM , 'VN=             N_QTPFROM ;ON= QFM ;VD=                                 QTPFROM  Monthly-saved vertically-integrated QTPF [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPHROM , 'VN=             N_QTPHROM ;ON= QHM ;VD=                                 QTPHROM  Monthly-saved vertically-integrated QTPH [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPTROM , 'VN=             N_QTPTROM ;ON= QTM ;VD=                              QTPTROM  Monthly-averaged vertically-integrated QTPT [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RAINSROL , 'VN=            N_RAINSROL ;ON=RAIL ;VD=                               RAINSROL  Rainfall rate averaged over coupling cycle [Kg/m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SICNROW , 'VN=             N_SICNROW ;ON=SICN ;VD=                                 SICNROW  Sea-ice concentration (current month) [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= SICN ') 
!
        call gesdict (n, nk,               N_SICROW , 'VN=              N_SICROW ;ON= SIC ;VD=                                                   SICROW  Sea-ice mass (current month) [Kg/m2]  ;VS=row                                 ;VB=p1 ;IN=  SIC ') 
!
        call gesdict (n, nk,              N_SIGXROW , 'VN=             N_SIGXROW ;ON=SIGX ;VD=                                SIGXROW  RMS slope along principle axis for GWD [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= SIGX ') 
!
        call gesdict (n, nk,              N_SLIMROL , 'VN=             N_SLIMROL ;ON=SLIM ;VD= SLIMROL  Derivative of thermal+latent heat+sensible heat fluxes at the sea-ice surface with res ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRlw , 'VN=             N_SLIMRlw ;ON=SPLW ;VD= SLIMRlw  Derivative of thermal (longwave) flux at the sea-ice surface with respect to temperatu ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRsh , 'VN=             N_SLIMRsh ;ON=SPSH ;VD= SLIMRsh  Derivative of sensible heat flux at the sea-ice surface with respect to temperature [W ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLIMRlh , 'VN=             N_SLIMRlh ;ON=SPLH ;VD= SLIMRlh  Derivative of latent heat flux at the sea-ice surface with respect to temperature [W m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SNOROW , 'VN=              N_SNOROW ;ON= SNO ;VD=           SNOROW  Instantaneous snow mass (water equivalent) aggregated over all tiles [Kg/m2]  ;VS=row                                 ;VB=p1 ;IN=  SNO ') 
!
        call gesdict (n, nk,               N_SNOROT , 'VN=              N_SNOROT ;ON=SNOT ;VD=                                      SNOROT  Snow mass (water equivalent) for each tile [Kg/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_SNOWSROL , 'VN=            N_SNOWSROL ;ON=SNOL ;VD=        SNOWSROL  Snowfall rate (snow-water equivilent)averaged over coupling cycle [Kg/m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SQROW , 'VN=               N_SQROW ;ON=  SQ ;VD=                                      SQROW  Average screen-level (2m) specific humidity [Kg/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SRHROW , 'VN=              N_SRHROW ;ON= SRH ;VD=                                  SRHROW  Average screen-level relative humidity [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SRHNROW , 'VN=             N_SRHNROW ;ON=SRHN ;VD=                           SRHNROW  Daily minimum screen-level relative humidity [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SRHXROW , 'VN=             N_SRHXROW ;ON=SRHX ;VD=                           SRHXROW  Daily maximum screen-level relative humidity [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_STMNROW , 'VN=             N_STMNROW ;ON=STMN ;VD=                                         STMNROW  Daily minimum screen-level (2m) temperaure [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_STMXROW , 'VN=             N_STMXROW ;ON=STMX ;VD=                                        STMXROW  Daily maximum screen-level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_STROW , 'VN=               N_STROW ;ON=  ST ;VD=                                                STROW  Average screen level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SUROW , 'VN=               N_SUROW ;ON=  SU ;VD=                                        SUROW  Average anemometer-level (10m) zonal wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SVROW , 'VN=               N_SVROW ;ON=  SV ;VD=                                   SVROW  Average anemometer-level (10m) meridional wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWAROW , 'VN=              N_SWAROW ;ON= SWA ;VD=                                   SWAROW  Average anemometer-level (10m) wind amplitude [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWAROL , 'VN=              N_SWAROL ;ON=SWAL ;VD=            SWAROL  Average anemometer-level (10m) wind amplitude over coupling interval [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SWXROW , 'VN=              N_SWXROW ;ON= SWX ;VD=                            SWXROW  Daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SWXUROW , 'VN=             N_SWXUROW ;ON=SWXU ;VD=       SWXUROW  U-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SWXVROW , 'VN=             N_SWXVROW ;ON=SWXV ;VD=       SWXVROW  V-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCVROW , 'VN=              N_TCVROW ;ON= TCV ;VD=                                           TCVROW  Top of convection level index [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TFXROW , 'VN=              N_TFXROW ;ON= TFX ;VD=                       TFXROW  Instantaneous temperature surface flux (positive down) [K(m/sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_UFSROW , 'VN=              N_UFSROW ;ON= UFS ;VD=                                                        UFSROW  Zonal surface wind stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_UFSROL , 'VN=              N_UFSROL ;ON=UFSL ;VD=                 UFSROL  Zonal surface wind stress (no GWD) averaged over coupling cycle  [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UFSIROL , 'VN=             N_UFSIROL ;ON=UFSI ;VD= UFSIROL  Zonal surface wind stress (no GWD) over seaice tile averaged over coupling cycle[N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UFSOROL , 'VN=             N_UFSOROL ;ON=UFSO ;VD= UFSOROL  Zonal surface wind stress (no GWD) over open ocean tile averaged over coupling cycle [ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_VFSROW , 'VN=              N_VFSROW ;ON= VFS ;VD=                                                   VFSROW  Meridional surface wind stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_VFSROL , 'VN=              N_VFSROL ;ON=VFSL ;VD=             VFSROL  Meridional surface wind stress (no GWD) averaged over coupling cycle [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFSIROL , 'VN=             N_VFSIROL ;ON=VFSI ;VD= VFSIROL  Meridional surface wind stress (no GWD) over sea-ice tile averaged over coupling cycle ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFSOROL , 'VN=             N_VFSOROL ;ON=VFSO ;VD= VFSOROL  Meridional surface wind stress (no GWD) over open ocean tile averaged over coupling cy ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKMROW , 'VN=              N_RKMROW ;ON= RKM ;VD=                                                    RKMROW  Momentum eddy diffusivities [m2/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKHROW , 'VN=              N_RKHROW ;ON= RKH ;VD=                                                 RKHROW  Temperature eddy diffusivities [m2/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKQROW , 'VN=              N_RKQROW ;ON= RKQ ;VD=                                                RKQROW  Water vapour eddy diffusivities [m2/sec] ;VS=sls                                ;VB=p1' )
!C
!C     * TKE ADDITIONAL FIELDS.
!C
!
        call gesdict (n, nk,              N_TKEMROW , 'VN=             N_TKEMROW ;ON=TKEM ;VD=                                       TKEMROW  Turbulent kinetic energy per unit mass [m^2/s^2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_XLMROW , 'VN=              N_XLMROW ;ON= XLM ;VD=                                             XLMROW  Mixing length aggregated over all tiles [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SVARROW , 'VN=             N_SVARROW ;ON=SVAR ;VD=       SVARROW  Standard deviation  of the Mellors supersaturation (defined in statcld5) [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_XLMROT , 'VN=              N_XLMROT ;ON=XLMT ;VD=                                                         XLMROT  Mixing length for each tile [m] ;VS=row*'//               C_IM_ILEV//' ;VB=p1' )
!
!C     INSTANTANEOUS VARIABLES FOR SAMPLING
!
!
        call gesdict (n, nk,                N_SWROL , 'VN=               N_SWROL ;ON= SWI ;VD=                                                         SWROL  Instantaneous wind speed [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SRHROL , 'VN=              N_SRHROL ;ON=SRHI ;VD=                            SRHROL  Instantaneous near-surface Relative Humidity [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PCPROL , 'VN=              N_PCPROL ;ON=PCPI ;VD=                                    PCPROL  Instantaneous total precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPNROL , 'VN=             N_PCPNROL ;ON=PCNI ;VD=                           PCPNROL  Instantaneous snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPCROL , 'VN=             N_PCPCROL ;ON=PCCI ;VD=                              PCPCROL  Instantaneous convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFSIROL , 'VN=             N_QFSIROL ;ON=QFSI ;VD=        QFSIROL  Instantaneous evaporation including Sublimation and Transpiration [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFNROL , 'VN=              N_QFNROL ;ON=QFNI ;VD=                       QFNROL  Instantaneous surface Snow and Ice Sublimation Flux [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVFROL , 'VN=             N_QFVFROL ;ON=QFVI ;VD=           QFVFROL  Instantaneous sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,           N_UFSINSTROL , 'VN=          N_UFSINSTROL ;ON=UFII ;VD=                          UFSINSTROL  Instantaneous surface Downward Eastward Wind Stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,           N_VFSINSTROL , 'VN=          N_VFSINSTROL ;ON=VFII ;VD=                         VFSINSTROL  Instantaneous surface Downward Northward Wind Stress [N/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLIROL , 'VN=             N_HFLIROL ;ON=HFLI ;VD=                                   HFLIROL  Instantaneous surface Upward Latent Heat Flux [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSIROL , 'VN=             N_HFSIROL ;ON=HFSI ;VD=                                 HFSIROL  Instantaneous surface Upward Sensible Heat Flux [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FDLROL , 'VN=              N_FDLROL ;ON=FDLL ;VD=                FDLROL  Instantaneous downward longwave radiation received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FLGROL , 'VN=              N_FLGROL ;ON=FLGI ;VD=      FLGROL  Instantaneous net Longwave Radiation (subtract from FDL to get upward flux) [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSSROL , 'VN=              N_FSSROL ;ON=FSSI ;VD=                            FSSROL  Instantaneous surface Downwelling Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSGROL , 'VN=              N_FSGROL ;ON=FSIG ;VD=                                 FSGROL  Instantaneous solar flux absorbed at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSSCROL , 'VN=             N_FSSCROL ;ON=FSCI ;VD=                 FSSCROL  Instantaneous surface Downwelling Clear-Sky Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGCROL , 'VN=             N_FSGCROL ;ON=FGCI ;VD= FSGCROL  Instantaneous surface Upwelling Clear-Sky Shortwave Radiation (subtract from FSSC to g ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FDLCROL , 'VN=             N_FDLCROL ;ON=FLCI ;VD=                  FDLCROL  Instantaneous surface Downwelling Clear-Sky Longwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSOROL , 'VN=              N_FSOROL ;ON=FSOI ;VD=                                   FSOROL  Instantaneous TOA Incident Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FSRROL , 'VN=              N_FSRROL ;ON=FSRI ;VD=                     FSRROL  Instantaneous Top-of-Atmosphere Outgoing Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_OLRROL , 'VN=              N_OLRROL ;ON=OLRI ;VD=                                    OLRROL  Instantaneous TOA Outgoing Longwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OLRCROL , 'VN=             N_OLRCROL ;ON=OLCI ;VD=                         OLRCROL  Instantaneous TOA Outgoing Clear-Sky Longwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSRCROL , 'VN=             N_FSRCROL ;ON=FRCI ;VD=                        FSRCROL  Instantaneous TOA Outgoing Clear-Sky Shortwave Radiation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PWATIROL , 'VN=            N_PWATIROL ;ON=PWTI ;VD=                                                PWATIROL  Instantaneous water Vapor Path [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLDTROL , 'VN=             N_CLDTROL ;ON=CLDL ;VD=                                     CLDTROL  Instantaneous total cloud fraction [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLWTROL , 'VN=             N_CLWTROL ;ON=CLWI ;VD=                                    CLWTROL  Instantaneous condensed Water Path (liquid) [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICTROL , 'VN=             N_CICTROL ;ON=CICI ;VD=                                       CICTROL  Instantaneous condensed Water Path (ice) [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BALTROL , 'VN=             N_BALTROL ;ON=BLTI ;VD=                       BALTROL  Instantaneous net Downward Radiative Flux at Top of Model [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PMSLIROL , 'VN=            N_PMSLIROL ;ON=PSMI ;VD=                                                PMSLIROL  Instantaneous sea Level Pressure [hPa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDCBROL , 'VN=             N_CDCBROL ;ON=CDCI ;VD=               CDCBROL  Instantaneous fraction of Time Convection Occurs in Cell [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSCBROL , 'VN=             N_CSCBROL ;ON=CSCI ;VD=               CSCBROL  Instantaneous fraction of Time Shallow Convection Occurs [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GTROL , 'VN=               N_GTROL ;ON= GTL ;VD=                                            GTROL  Ground temperature (next mid-month value) [K] ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,               N_TCDROL , 'VN=              N_TCDROL ;ON=TCDI ;VD=                                        TCDROL  Instantaneous pressure at top of convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BCDROL , 'VN=              N_BCDROL ;ON=BCDI ;VD=                                     BCDROL  Instantaneous pressure at bottom of convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_PSROL , 'VN=               N_PSROL ;ON= PSL ;VD=                                                     PSROL  Instantaneous surface pressure [hPa] ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,                N_STROL , 'VN=               N_STROL ;ON= STL ;VD=                                          STROL  Instantaneous screen level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SUROL , 'VN=               N_SUROL ;ON= SUL ;VD=                                  SUROL  Instantaneous anemometer-level (10m) zonal wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_SVROL , 'VN=               N_SVROL ;ON= SVL ;VD=                             SVROL  Instantaneous anemometer-level (10m) meridional wind [m/sec] ;VS=row                                ;VB=p1' )
!
!C INSTANTANEOUS 3D FIELDS
!
        call gesdict (n, nk,               N_DMCROL , 'VN=              N_DMCROL ;ON=DMCI ;VD=                           DMCROL  Instantaneous net convective mass flux (up-down) [Kg/(m2-sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TAROL , 'VN=               N_TAROL ;ON= TAI ;VD=                                             TAROL  Instantaneous temperature (from physics) [K] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_UAROL , 'VN=               N_UAROL ;ON= UAI ;VD=                                       UAROL  Instantaneous eastward wind (from physics) [m/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_VAROL , 'VN=               N_VAROL ;ON= VAI ;VD=                                      VAROL  Instantaneous northward wind (from physics) [m/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_QAROL , 'VN=               N_QAROL ;ON= QAI ;VD=                                   QAROL  Instantaneous specific humidity (from physics) [Kg/Kg] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_RHROL , 'VN=               N_RHROL ;ON= RHI ;VD=                           RHROL  Instantaneous relative humidity (from physics) [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_ZGROL , 'VN=               N_ZGROL ;ON= ZGI ;VD=                                     ZGROL  Instantaneous geopotential height (from physics) [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKHROL , 'VN=              N_RKHROL ;ON=RKHI ;VD=                     RKHROL  Instantaneous eddy diffusivity coefficient for temperature [m2/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKMROL , 'VN=              N_RKMROL ;ON=RKMI ;VD=                        RKMROL  Instantaneous eddy diffusivity coefficient for momentum [m2/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_RKQROL , 'VN=              N_RKQROL ;ON=RKQI ;VD=                    RKQROL  Instantaneous eddy diffusivity coefficient for water vapour [m2/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTLCROL , 'VN=             N_TTLCROL ;ON=TLCI ;VD=                                   TTLCROL  Instantaneous clear-sky thermal heating rate [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTSCROL , 'VN=             N_TTSCROL ;ON=TSCI ;VD=                                     TTSCROL  Instantaneous clear-sky solar heating rate [K/sec] ;VS=sls                                ;VB=p1' )
!
!
        call gesdict (n, nk,               N_TTPROL , 'VN=              N_TTPROL ;ON= TTI ;VD=                     TTPROL  Instantaneous total temperature tendency from model physics [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPPROL , 'VN=             N_TTPPROL ;ON=TTPI ;VD=                     TTPPROL  Instantaneous temperature tendency from cloud microphysics [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPVROL , 'VN=             N_TTPVROL ;ON=TTVI ;VD=                     TTPVROL  Instantaneous temperature tendency from vertical diffusion [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPLROL , 'VN=             N_TTPLROL ;ON=TTLI ;VD=                        TTPLROL  Instantaneous temperature tendency from thermal heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPSROL , 'VN=             N_TTPSROL ;ON=TTSI ;VD=                          TTPSROL  Instantaneous temperature tendency from solar heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPCROL , 'VN=             N_TTPCROL ;ON=TTCI ;VD=                        TTPCROL  Instantaneous temperature tendency from deep convection [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPMROL , 'VN=             N_TTPMROL ;ON=TTMI ;VD=                     TTPMROL  Instantaneous temperature tendency from shallow convection [K/sec] ;VS=sls                                ;VB=p1' )
!
!
        call gesdict (n, nk,              N_QTPCROL , 'VN=             N_QTPCROL ;ON=QTCI ;VD=            QTPCROL  Instantaneous specific humidity tendency from deep convection [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPMROL , 'VN=             N_QTPMROL ;ON=QTMI ;VD=         QTPMROL  Instantaneous specific humidity tendency from shallow convection [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPPROL , 'VN=             N_QTPPROL ;ON=QTPI ;VD=         QTPPROL  Instantaneous specific humidity tendency from cloud microphysics [{Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPVROL , 'VN=             N_QTPVROL ;ON=QTVI ;VD=         QTPVROL  Instantaneous specific humidity tendency from vertical diffusion [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QTPROL , 'VN=              N_QTPROL ;ON= QTI ;VD=         QTPROL  Instantaneous total specific humidity tendency from model physics [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
!C
!C     * 3-HOUR SAVE FIELDS.
!C
!
        call gesdict (n, nk,            N_CLDT3HROW , 'VN=           N_CLDT3HROW ;ON=3H01 ;VD=                                         CLDT3HROW  Average total cloud fraction [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_HFL3HROW , 'VN=            N_HFL3HROW ;ON=3H02 ;VD=                        HFL3HROW  Latent heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_HFS3HROW , 'VN=            N_HFS3HROW ;ON=3H03 ;VD=                      HFS3HROW  Sensible heat flux from surface into bottom of atmosphere [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ROF3HROL , 'VN=            N_ROF3HROL ;ON=3H04 ;VD=                      ROF3HROL  Total (surface outflow and bottom drainage) runoff [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_WGL3HROW , 'VN=            N_WGL3HROW ;ON=3H05 ;VD=                                               WGL3HROW  Soil layer liquid water content [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_WGF3HROW , 'VN=            N_WGF3HROW ;ON=3H06 ;VD=                                               WGF3HROW  Soil layer frozen water content [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_PCP3HROW , 'VN=            N_PCP3HROW ;ON=3H07 ;VD=                                                PCP3HROW  Total precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPC3HROW , 'VN=           N_PCPC3HROW ;ON=3H08 ;VD=                                     PCPC3HROW  Deep convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPL3HROW , 'VN=           N_PCPL3HROW ;ON=3H09 ;VD=                              PCPL3HROW  Large-scale convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPS3HROW , 'VN=           N_PCPS3HROW ;ON=3H10 ;VD=                                  PCPS3HROW  Shallow convective precipitation rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PCPN3HROW , 'VN=           N_PCPN3HROW ;ON=3H11 ;VD=                                       PCPN3HROW  Snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FDL3HROW , 'VN=            N_FDL3HROW ;ON=3H12 ;VD= FDL3HROW  Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] [ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FDLC3HROW , 'VN=           N_FDLC3HROW ;ON=3H13 ;VD= FDLC3HROW  Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2 ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FLG3HROW , 'VN=            N_FLG3HROW ;ON=3H14 ;VD=                              FLG3HROW  Average net longwave downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSS3HROW , 'VN=            N_FSS3HROW ;ON=3H15 ;VD=                            FSS3HROW  Average incident solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSSC3HROW , 'VN=           N_FSSC3HROW ;ON=3H16 ;VD=                     FSSC3HROW  Average incident clear-sky solar incident flux at surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSD3HROW , 'VN=            N_FSD3HROW ;ON=3H17 ;VD=                              FSD3HROW  Average direct solar flux received at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSG3HROW , 'VN=            N_FSG3HROW ;ON=3H18 ;VD=                            FSG3HROW  Average absorbed solar downward flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSGC3HROW , 'VN=           N_FSGC3HROW ;ON=3H19 ;VD=                                       FSGC3HROW  Net clear-sky solar flux at the surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SQ3HROW , 'VN=             N_SQ3HROW ;ON=3H20 ;VD=                                    SQ3HROW  Average screen-level (2m) specific humidity [Kg/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ST3HROW , 'VN=             N_ST3HROW ;ON=3H21 ;VD=                                              ST3HROW  Average screen level (2m) temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SU3HROW , 'VN=             N_SU3HROW ;ON=3H22 ;VD=                                      SU3HROW  Average anemometer-level (10m) zonal wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SV3HROW , 'VN=             N_SV3HROW ;ON=3H23 ;VD=                                 SV3HROW  Average anemometer-level (10m) meridional wind [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_OLR3HROW , 'VN=            N_OLR3HROW ;ON=3H24 ;VD=                                 OLR3HROW  All-sky outgoing thermal radiative flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSR3HROW , 'VN=            N_FSR3HROW ;ON=3H25 ;VD=                                   FSR3HROW  All-sky outgoing solar radiative flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_OLRC3HROW , 'VN=           N_OLRC3HROW ;ON=3H26 ;VD=                              OLRC3HROW  Clear-sky outgoing thermal radiative flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_FSRC3HROW , 'VN=           N_FSRC3HROW ;ON=3H27 ;VD=                                FSRC3HROW  Clear-sky outgoing solar radiative flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_FSO3HROW , 'VN=            N_FSO3HROW ;ON=3H28 ;VD=                                           FSO3HROW  Incident solar radiative flux at TOA [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PWAT3HROW , 'VN=           N_PWAT3HROW ;ON=3H29 ;VD=                                                           PWAT3HROW  Precipitable water [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLWT3HROW , 'VN=           N_CLWT3HROW ;ON=3H30 ;VD=                         CLWT3HROW  Vertically integrated non-precipitating liquid water [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CICT3HROW , 'VN=           N_CICT3HROW ;ON=3H31 ;VD=                            CICT3HROW  Vertically integrated non-precipitating ice water [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_PMSL3HROW , 'VN=           N_PMSL3HROW ;ON=3H32 ;VD=                                                              PMSL3HROW  Sea-level pressure [Pa] ;VS=row                                ;VB=p1' )
!C
!C     * OTHERS.
!C
!
        call gesdict (n, nk,             N_ISEEDROW , 'VN=            N_ISEEDROW ;ON=ISED ;VD=         ISEEDROW  Random Number Generator Seed for McICA cloud parameterization [dimensionless] ;VS=row*'//                     C_4//' ;VB=p1' )
!C
!C     * LAKES.
!C
!
        call gesdict (n, nk,              N_BLAKROW , 'VN=             N_BLAKROW ;ON=BLAK ;VD=              BLAKROW  Mean light extinction coefficient of unresolved lakes in grid cell [m-1]  ;VS=row                                 ;VB=p1 ;IN= BLAK ') 
!
        call gesdict (n, nk,              N_HLAKROW , 'VN=             N_HLAKROW ;ON=HLAK ;VD=                                    HLAKROW  Average depth of unresolved lakes in grid cell [m]  ;VS=row                                 ;VB=p1 ;IN= LDEP ') 
!
        call gesdict (n, nk,              N_LDMXROW , 'VN=             N_LDMXROW ;ON=LDMX ;VD=                             LDMXROW  Average unresolved lake mixed-layer depth in grid cell [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LLAKROW , 'VN=             N_LLAKROW ;ON=LLAK ;VD=                  LLAKROW  Average horizontal length scale of unresolved lakes in grid cell [m]  ;VS=row                                 ;VB=p1 ;IN= LLAK ') 
!
        call gesdict (n, nk,              N_LRIMROW , 'VN=             N_LRIMROW ;ON=LRIM ;VD=                                   LRIMROW  Average resolved lake-ice mass in grid cell [Kg/m2]  ;VS=row                                 ;VB=p1 ;IN= LRIM ') 
!
        call gesdict (n, nk,              N_LRINROW , 'VN=             N_LRINROW ;ON=LRIN ;VD=                       LRINROW  Average resolved lake-ice fraction in grid cell [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= LRIN ') 
!
        call gesdict (n, nk,              N_LUIMROW , 'VN=             N_LUIMROW ;ON=LUIM ;VD=                                 LUIMROW  Average unresolved lake-ice mass in grid cell [Kg/m2]  ;VS=row                                 ;VB=p1 ;IN= LUIM ') 
!
        call gesdict (n, nk,              N_LUINROW , 'VN=             N_LUINROW ;ON=LUIN ;VD=                     LUINROW  Average unresolved lake-ice fraction in grid cell [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= LUIN ') 
!
        call gesdict (n, nk,              N_LZICROW , 'VN=             N_LZICROW ;ON=LZIC ;VD=                                     LZICROW  Average unresolved lake-ice depth in grid cell [m] ;VS=row                                ;VB=p1' )
#if defined (cslm)
!
        call gesdict (n, nk,              N_DELUROW , 'VN=             N_DELUROW ;ON=DELU ;VD=      DELUROW  Current jump across bottom of mixed layer of unresolved lakes in grid cell[m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DTMPROW , 'VN=             N_DTMPROW ;ON=DTMP ;VD=     DTMPROW  Temperature jump across bottom of mixed layer of unresolved lakes in grid cell [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXPWROW , 'VN=             N_EXPWROW ;ON=EXPW ;VD=                      EXPWROW  Volume expansivity of water of unresolved lakes in grid cell[K-1] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GREDROW , 'VN=             N_GREDROW ;ON=GRED ;VD= GREDROW  Reduced gravity across bottom of mixed layer of unresolved lakes in grid cell [m/(sec2 ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NLKLROW , 'VN=             N_NLKLROW ;ON=NLAK ;VD=             NLKLROW  Number of vertical levels of unresolved lakes in grid cell [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHOMROW , 'VN=             N_RHOMROW ;ON=RHOM ;VD=                   RHOMROW  Mean density of mixed layer of unresolved lakes in grid cell [Kg/m3] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_T0LKROW , 'VN=             N_T0LKROW ;ON=T0LK ;VD=                           T0LKROW  Average unresolved lake surface temperature in grid cell [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TKELROW , 'VN=             N_TKELROW ;ON=TKEL ;VD=          TKELROW  Mean mixed layer TKE per unit mass of unresolved lakes in grid cell [m2/sec2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TLAKROW , 'VN=             N_TLAKROW ;ON=TLAK ;VD=                                        TLAKROW  Temperature profile of unresolved lake tile [K] ;VS=row*'//                 C_NLKLM//' ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_FLGLROW , 'VN=             N_FLGLROW ;ON=FLGL ;VD=            FLGLROW  Average net downward thermal flux over unresolved lakes in grid cell [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FNLROW , 'VN=              N_FNLROW ;ON= FNL ;VD=                 FNLROW  Average snow fraction over unrsolved lakes in grid cell [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGLROW , 'VN=             N_FSGLROW ;ON=FSGL ;VD=              FSGLROW  Average net downward solar flux over unresolved lakes in grid cell [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCLROW , 'VN=             N_HFCLROW ;ON=HFCL ;VD=           HFCLROW  Average Heat transfer through surface of unrsolved lakes in grid cell [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLLROW , 'VN=             N_HFLLROW ;ON=HFLL ;VD=          HFLLROW  Average net upward latent heat flux over unresolved lakes in grid cell [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSLROW , 'VN=             N_HFSLROW ;ON=HFSL ;VD=        HFSLROW  Average net upward sensible heat flux over unresolved lakes in grid cell [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFLROW , 'VN=             N_HMFLROW ;ON=HMFL ;VD=       HMFLROW  Average energy used in melting/ freezing of ice/water in unresolved lakes [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PILROW , 'VN=              N_PILROW ;ON= PIL ;VD= PILROW  Average total water input (regardless of source) reaching surface of unresolved lakes [ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFLROW , 'VN=              N_QFLROW ;ON= QFL ;VD=    QFLROW  Average evaporation rate from surface of unresolved lakes in grid cell [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
#endif
#if defined (flake)
!
        call gesdict (n, nk,              N_LSHPROW , 'VN=             N_LSHPROW ;ON=LSHP ;VD=                                             LSHPROW  Shape factor (thermocline) [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTAVROW , 'VN=             N_LTAVROW ;ON=LTAV ;VD=                                               LTAVROW  Mean temperature of the water column [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTICROW , 'VN=             N_LTICROW ;ON=LTIC ;VD=                                   LTICROW  Temperature at the snow-ice or air-ice interface [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTMXROW , 'VN=             N_LTMXROW ;ON=LTMX ;VD=                                                            LTMXROW  Mixed-layer temperature [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTSNROW , 'VN=             N_LTSNROW ;ON=LTSN ;VD=                                              LTSNROW  Temperature at the air-snow interface [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LTWBROW , 'VN=             N_LTWBROW ;ON=LTWB ;VD=                                 LTWBROW  Temperature at the water-bottom sediment interface [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_LZSNROW , 'VN=             N_LZSNROW ;ON=LZSN ;VD=                                                                     LZSNROW  Snow thickness [m] ;VS=row                                ;VB=p1' )
#endif
!C
!C     * EMISSIONS.
!C
!
        call gesdict (n, nk,              N_EOSTROW , 'VN=             N_EOSTROW ;ON=EOST ;VD=                       EOSTROW  Climatological secondary organic aerosol emissions [kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EOSTROL , 'VN=             N_EOSTROL ;ON=OSTL ;VD=                      EOSTROL  Climatological secondary organic aerosol emissions [kg/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OSTL ') 
!C
!
        call gesdict (n, nk,              N_ESCVROW , 'VN=             N_ESCVROW ;ON=ESCV ;VD=                            ESCVROW  Sulfur dioxide continuous volcanic emissions [Kg/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= ESCV ') 
!
        call gesdict (n, nk,              N_EHCVROW , 'VN=             N_EHCVROW ;ON=EHCV ;VD=                         EHCVROW  Maximum emission height for continuous volcanic emissions [m]  ;VS=row                                 ;VB=p1 ;IN= EHCV ') 
!
        call gesdict (n, nk,              N_ESEVROW , 'VN=             N_ESEVROW ;ON=ESEV ;VD=                              ESEVROW  Sulfur dioxide eruptive volcanic emissions [Kg/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= ESEV ') 
!
        call gesdict (n, nk,              N_EHEVROW , 'VN=             N_EHEVROW ;ON=EHEV ;VD=                                                          EHEVROW  Volcano summit elevation [m]  ;VS=row                                 ;VB=p1 ;IN= EHEV ') 
!C
#if defined transient_aerosol_emissions
!
        call gesdict (n, nk,              N_FBBCROW , 'VN=             N_FBBCROW ;ON=EWAL ;VD=                                FBBCROW  Fraction of wildfire emissions by level [dimensionless] ;VS=row*'//                 C_LEVWF//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FBBCROL , 'VN=             N_FBBCROL ;ON=FWAL ;VD=                               FBBCROL  Fraction of wildfire emissions by level [dimensionless]  ;VS=row*'//                 C_LEVWF//'  ;VB=p1 ;IN= FBBC ') 
!
        call gesdict (n, nk,              N_FAIRROW , 'VN=             N_FAIRROW ;ON=EAIR ;VD=                                FAIRROW  Fraction of aviation emissions by level [dimensionless] ;VS=row*'//                C_LEVAIR//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FAIRROL , 'VN=             N_FAIRROL ;ON=FAIR ;VD=                               FAIRROL  Fraction of aviation emissions by level [dimensionless]  ;VS=row*'//                C_LEVAIR//'  ;VB=p1 ;IN= FAIR ') 
#if defined emists
!
        call gesdict (n, nk,              N_SAIRROW , 'VN=             N_SAIRROW ;ON=SAIR ;VD=                                              SAIRROW  Aviation sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSFCROW , 'VN=             N_SSFCROW ;ON=SSFC ;VD=                                 SSFCROW  Anthropogenic surface sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SBIOROW , 'VN=             N_SBIOROW ;ON=SBIO ;VD=                               SBIOROW  Biomass burning surface sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSHIROW , 'VN=             N_SSHIROW ;ON=SSHI ;VD=                                      SSHIROW  Shipping surface sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSTKROW , 'VN=             N_SSTKROW ;ON=SSTK ;VD=                                                 SSTKROW  Stack sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SFIRROW , 'VN=             N_SFIRROW ;ON=SFIR ;VD=                                        SFIRROW  Wildfire plume sulfur emissions [kg-S/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SAIRROL , 'VN=             N_SAIRROL ;ON=SAIP ;VD=                                             SAIRROL  Aviation sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SAIP ') 
!
        call gesdict (n, nk,              N_SSFCROL , 'VN=             N_SSFCROL ;ON=SSFP ;VD=                                SSFCROL  Anthropogenic surface sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SSFP ') 
!
        call gesdict (n, nk,              N_SBIOROL , 'VN=             N_SBIOROL ;ON=SBIP ;VD=                              SBIOROL  Biomass burning surface sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SBIP ') 
!
        call gesdict (n, nk,              N_SSHIROL , 'VN=             N_SSHIROL ;ON=SSHL ;VD=                                     SSHIROL  Shipping surface sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SSHL ') 
!
        call gesdict (n, nk,              N_SSTKROL , 'VN=             N_SSTKROL ;ON=SSTP ;VD=                                                SSTKROL  Stack sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SSTP ') 
!
        call gesdict (n, nk,              N_SFIRROL , 'VN=             N_SFIRROL ;ON=SFIP ;VD=                                       SFIRROL  Wildfire plume sulfur emissions [kg-S/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= SFIP ') 
!
        call gesdict (n, nk,              N_OAIRROW , 'VN=             N_OAIRROW ;ON=OAIR ;VD=                                      OAIRROW  Aviation organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSFCROW , 'VN=             N_OSFCROW ;ON=OSFC ;VD=                         OSFCROW  Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OBIOROW , 'VN=             N_OBIOROW ;ON=OBIO ;VD=                       OBIOROW  Biomass burning surface organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSHIROW , 'VN=             N_OSHIROW ;ON=OSHI ;VD=                              OSHIROW  Shipping surface organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OSTKROW , 'VN=             N_OSTKROW ;ON=OSTK ;VD=                                         OSTKROW  Stack organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFIRROW , 'VN=             N_OFIRROW ;ON=OFIR ;VD=                                OFIRROW  Wildfire plume organic carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OAIRROL , 'VN=             N_OAIRROL ;ON=OAIP ;VD=                                     OAIRROL  Aviation organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OAIP ') 
!
        call gesdict (n, nk,              N_OSFCROL , 'VN=             N_OSFCROL ;ON=OSFP ;VD=                        OSFCROL  Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OSFP ') 
!
        call gesdict (n, nk,              N_OBIOROL , 'VN=             N_OBIOROL ;ON=OBIP ;VD=                      OBIOROL  Biomass burning surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OBIP ') 
!
        call gesdict (n, nk,              N_OSHIROL , 'VN=             N_OSHIROL ;ON=OSHP ;VD=                             OSHIROL  Shipping surface organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OSHP ') 
!
        call gesdict (n, nk,              N_OSTKROL , 'VN=             N_OSTKROL ;ON=OSTP ;VD=                                        OSTKROL  Stack organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OSTP ') 
!
        call gesdict (n, nk,              N_OFIRROL , 'VN=             N_OFIRROL ;ON=OFIP ;VD=                               OFIRROL  Wildfire plume organic carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= OFIP ') 
!
        call gesdict (n, nk,              N_BAIRROW , 'VN=             N_BAIRROW ;ON=BAIR ;VD=                                        BAIRROW  Aviation black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSFCROW , 'VN=             N_BSFCROW ;ON=BSFC ;VD=                           BSFCROW  Anthropogenic surface black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BBIOROW , 'VN=             N_BBIOROW ;ON=BBIO ;VD=                         BBIOROW  Biomass burning surface black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSHIROW , 'VN=             N_BSHIROW ;ON=BSHI ;VD=                                BSHIROW  Shipping surface black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BSTKROW , 'VN=             N_BSTKROW ;ON=BSTK ;VD=                                           BSTKROW  Stack black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BFIRROW , 'VN=             N_BFIRROW ;ON=BFIR ;VD=                                  BFIRROW  Wildfire plume black carbon emissions [kg-C/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BAIRROL , 'VN=             N_BAIRROL ;ON=BAIP ;VD=                                       BAIRROL  Aviation black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BAIP ') 
!
        call gesdict (n, nk,              N_BSFCROL , 'VN=             N_BSFCROL ;ON=BSFP ;VD=                          BSFCROL  Anthropogenic surface black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BSFP ') 
!
        call gesdict (n, nk,              N_BBIOROL , 'VN=             N_BBIOROL ;ON=BBIP ;VD=                        BBIOROL  Biomass burning surface black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BBIP ') 
!
        call gesdict (n, nk,              N_BSHIROL , 'VN=             N_BSHIROL ;ON=BSHP ;VD=                               BSHIROL  Shipping surface black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BSHP ') 
!
        call gesdict (n, nk,              N_BSTKROL , 'VN=             N_BSTKROL ;ON=BSTP ;VD=                                          BSTKROL  Stack black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BSTP ') 
!
        call gesdict (n, nk,              N_BFIRROL , 'VN=             N_BFIRROL ;ON=BFIP ;VD=                                 BFIRROL  Wildfire plume black carbon emissions [kg-C/(m2-sec)]  ;VS=row                                 ;VB=p1 ;IN= BFIP ') 
#endif
#endif
#if (defined(pla) && defined(pfrc))
!
        call gesdict (n, nk,             N_AMLDFROW , 'VN=            N_AMLDFROW ;ON=AMLK ;VD=                                                                   AMLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_AMLDFROL , 'VN=            N_AMLDFROL ;ON=AMLL ;VD=                                                                   AMLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REAMFROW , 'VN=            N_REAMFROW ;ON=RAMK ;VD=                                                                   REAMFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REAMFROL , 'VN=            N_REAMFROL ;ON=RAML ;VD=                                                                   REAMFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEAMFROW , 'VN=            N_VEAMFROW ;ON=VAMK ;VD=                                                                   VEAMFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEAMFROL , 'VN=            N_VEAMFROL ;ON=VAML ;VD=                                                                   VEAMFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR1FROW , 'VN=             N_FR1FROW ;ON=FR1K ;VD=                                                                    FR1FROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR1FROL , 'VN=             N_FR1FROL ;ON=FR1L ;VD=                                                                    FR1FROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR2FROW , 'VN=             N_FR2FROW ;ON=FR2K ;VD=                                                                    FR2FROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FR2FROL , 'VN=             N_FR2FROL ;ON=FR2L ;VD=                                                                    FR2FROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_SSLDFROW , 'VN=            N_SSLDFROW ;ON=SSLK ;VD=                                                                   SSLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_SSLDFROL , 'VN=            N_SSLDFROL ;ON=SSLL ;VD=                                                                   SSLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RESSFROW , 'VN=            N_RESSFROW ;ON=RSSK ;VD=                                                                   RESSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RESSFROL , 'VN=            N_RESSFROL ;ON=RSSL ;VD=                                                                   RESSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VESSFROW , 'VN=            N_VESSFROW ;ON=VSSK ;VD=                                                                   VESSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VESSFROL , 'VN=            N_VESSFROL ;ON=VSSL ;VD=                                                                   VESSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_DSLDFROW , 'VN=            N_DSLDFROW ;ON=DSLK ;VD=                                                                   DSLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_DSLDFROL , 'VN=            N_DSLDFROL ;ON=DSSL ;VD=                                                                   DSLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REDSFROW , 'VN=            N_REDSFROW ;ON=RDSK ;VD=                                                                   REDSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REDSFROL , 'VN=            N_REDSFROL ;ON=RDSL ;VD=                                                                   REDSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEDSFROW , 'VN=            N_VEDSFROW ;ON=VDSK ;VD=                                                                   VEDSFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEDSFROL , 'VN=            N_VEDSFROL ;ON=VDSL ;VD=                                                                   VEDSFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCLDFROW , 'VN=            N_BCLDFROW ;ON=BCLK ;VD=                                                                   BCLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCLDFROL , 'VN=            N_BCLDFROL ;ON=BCLL ;VD=                                                                   BCLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REBCFROW , 'VN=            N_REBCFROW ;ON=RBCK ;VD=                                                                   REBCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REBCFROL , 'VN=            N_REBCFROL ;ON=RBCL ;VD=                                                                   REBCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEBCFROW , 'VN=            N_VEBCFROW ;ON=VBCK ;VD=                                                                   VEBCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEBCFROL , 'VN=            N_VEBCFROL ;ON=VBCL ;VD=                                                                   VEBCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_OCLDFROW , 'VN=            N_OCLDFROW ;ON=OCLK ;VD=                                                                   OCLDFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_OCLDFROL , 'VN=            N_OCLDFROL ;ON=OCLL ;VD=                                                                   OCLDFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REOCFROW , 'VN=            N_REOCFROW ;ON=ROCK ;VD=                                                                   REOCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REOCFROL , 'VN=            N_REOCFROL ;ON=ROCL ;VD=                                                                   REOCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEOCFROW , 'VN=            N_VEOCFROW ;ON=VOCK ;VD=                                                                   VEOCFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VEOCFROL , 'VN=            N_VEOCFROL ;ON=VOCL ;VD=                                                                   VEOCFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ZCDNFROW , 'VN=            N_ZCDNFROW ;ON=CDNK ;VD=                                                                   ZCDNFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_ZCDNFROL , 'VN=            N_ZCDNFROL ;ON=CDNL ;VD=                                                                   ZCDNFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCICFROW , 'VN=            N_BCICFROW ;ON=BCIK ;VD=                                                                   BCICFROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCICFROL , 'VN=            N_BCICFROL ;ON=BCIL ;VD=                                                                   BCICFROL  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCDPFROW , 'VN=            N_BCDPFROW ;ON=BCDK ;VD=                                                                   BCDPFROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_BCDPFROL , 'VN=            N_BCDPFROL ;ON=BCDL ;VD=                                                                   BCDPFROL  Description [units] ;VS=row                                ;VB=p1' )
#endif
!C
!C     * GENERAL TRACER ARRAYS.
!C
!
        call gesdict (n, nk,               N_XFSROW , 'VN=              N_XFSROW ;ON=XFxx ;VD=                                 XFSROW  Average surface flux injection of tracer. [Kg/(m2-sec)] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSFXROL , 'VN=             N_XSFXROL ;ON=XMxx ;VD=  XSFXROL  Specified mid-monthly surface flux injection of any generalized tracer [Kg/(m2-sec)]  ;VS=row*'//                 C_NTRAC//'  ;VB=p1 ;IN= XMxx ') 
!
        call gesdict (n, nk,              N_XSFXROW , 'VN=             N_XSFXROW ;ON=XSxx ;VD=                           XSFXROW  Instantaneous surface flux injection of tracer [Kg/(m2-sec)] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSRFROL , 'VN=             N_XSRFROL ;ON=XLxx ;VD=                      XSRFROL  Average lowest layer tracer amount over coupling interval [Kg/Kg] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XSRFROW , 'VN=             N_XSRFROW ;ON=XKxx ;VD=                          XSRFROW  Average lowest layer tracer amount over save interval [Kg/m3] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPFROM , 'VN=             N_XTPFROM ;ON=VFxx ;VD=       XTPFROM  Monthly-average vertically-integrated tracer hole-filling tendency [Kg/(m2-sec)] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPHROM , 'VN=             N_XTPHROM ;ON=VHxx ;VD= XTPHROM  Monthly-average vertically-integrated tracer conservation correction tendency [Kg/(m2- ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPTROM , 'VN=             N_XTPTROM ;ON=VTxx ;VD= XTPTROM  Monthly-average vertically-integrated absolute value of hybrid tracer tendency [Kg/(m2 ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROS , 'VN=             N_XTVIROS ;ON=VSxx ;VD=                                    XTVIROS  Sampled vertically-integrated tracer amount [Kg/m2] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROW , 'VN=             N_XTVIROW ;ON=VIxx ;VD=                   XTVIROW  Average vertically-integrated tracer amount over save period [Kg/m2] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTVIROM , 'VN=             N_XTVIROM ;ON=VMxx ;VD=                            XTVIROM  Monthly-average vertically-integrated tracer amount [Kg/m2] ;VS=row*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XWF0ROL , 'VN=             N_XWF0ROL ;ON=W0xx ;VD=                   XWF0ROL  Absolute value of tracer physics tendencies at time T0 [(Kg/Kg)/sec] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XWFMROL , 'VN=             N_XWFMROL ;ON=WMxx ;VD=                  XWFMROL  Absolute value of tracer physics tendencies at time T-1 [(Kg/Kg)/sec] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!C
!C     * LAND SURFACE SCHEME ARRAYS.
!C
!
        call gesdict (n, nk,              N_ALICROT , 'VN=             N_ALICROT ;ON=ALIC ;VD=       ALICROT  Tiled (land only) weighted near-infrared albedo of CLASS canopy type [fraction]  ;VS=row*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= ALIC ') 
!
        call gesdict (n, nk,              N_ALVCROT , 'VN=             N_ALVCROT ;ON=ALVC ;VD=            ALVCROT  Tiled (land only) weighted visible albedo of CLASS canopy type) [fraction]  ;VS=row*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= ALVC ') 
!
        call gesdict (n, nk,              N_CLAYROT , 'VN=             N_CLAYROT ;ON=CLAY ;VD=                          CLAYROT  Tiled (land only) amount of clay in soil layer for CLASS [%]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= CLAY ') 
!
        call gesdict (n, nk,              N_CMASROT , 'VN=             N_CMASROT ;ON=CMAS ;VD=                            CMASROT  Tiled (land only) canopy mass of CLASS canopy type [Kg/m2]  ;VS=row*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= CMAS ') 
!
        call gesdict (n, nk,               N_DZGROW , 'VN=              N_DZGROW ;ON= DZG ;VD=                        DZGROW  Invariant depth of soil layer aggregated over all land tiles [m] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FCANROT , 'VN=             N_FCANROT ;ON=FCAN ;VD=                      FCANROT  Tiled (land only) areal fraction of CLASS canopy type [fraction]  ;VS=row*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= FCAN ') 
!
        call gesdict (n, nk,              N_GFLXROW , 'VN=             N_GFLXROW ;ON=GFLX ;VD=                          GFLXROW  Heat flux at the interfaces between soil/bedrock layer [W/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCGROW , 'VN=             N_HFCGROW ;ON=HFCG ;VD=                HFCGROW  Heat transfer through soil layers via percolation and conduction [W/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFGROW , 'VN=             N_HMFGROW ;ON=HMFG ;VD=                    HMFGROW  Energy used in melting/ freezing of ice/water in soil layers [W/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_LAMNROT , 'VN=             N_LAMNROT ;ON=LAMN ;VD=        LAMNROT  Tiled (land only) minimum leaf area index of CLASS canopy type [dimensionless]  ;VS=row*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= LAMN ') 
!
        call gesdict (n, nk,              N_LAMXROT , 'VN=             N_LAMXROT ;ON=LAMX ;VD=        LAMXROT  Tiled (land only) maximum leaf area index of CLASS canopy type [dimensionless]  ;VS=row*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= LAMX ') 
!
        call gesdict (n, nk,              N_LNZ0ROT , 'VN=             N_LNZ0ROT ;ON=LNZ0 ;VD= LNZ0ROT  Tiled (land only) LN of surface roughness length of CLASS canopy type [dimensionless]  ;VS=row*'//           C_NTLD_ICANP1//'  ;VB=p1 ;IN= LNZ0 ') 
!
        call gesdict (n, nk,              N_ORGMROT , 'VN=             N_ORGMROT ;ON=ORGM ;VD=                ORGMROT  Tiled (land only) amount of organic matter in soil layer for CLASS [%]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= ORGM ') 
!
        call gesdict (n, nk,              N_PORGROW , 'VN=             N_PORGROW ;ON=PORG ;VD=           PORGROW  Invariant soil layer porosity aggregated over all land tiles [dimensionless] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FCAPROW , 'VN=             N_FCAPROW ;ON=FCAP ;VD=                   FCAPROW  Invariant soil field capacity aggregated over all land tiles [Kg/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DLZWROT , 'VN=             N_DLZWROT ;ON=DLZW ;VD=                                                          DLZWROT  Tiled depth of soil layer [m] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PORGROT , 'VN=             N_PORGROT ;ON=PORT ;VD=                                              PORGROT  Tiled soil layer porosity [dimensionless] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THFCROT , 'VN=             N_THFCROT ;ON=FCAT ;VD=                                        THFCROT  Tiled soil layer field capacity [dimensionless] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THLWROT , 'VN=             N_THLWROT ;ON=THLW ;VD=                                      THLWROT  Tiled wilting point soil moisture content [m3/m3] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_THRROT , 'VN=              N_THRROT ;ON= THR ;VD=                          THRROT  Tiled liquid water retention capacity for organic soil [m3/m3] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_THMROT , 'VN=              N_THMROT ;ON= THM ;VD= THMROT  Tiled residual soil liquid water content remaining after freezing or evaporation [m3/m3 ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,                N_BIROT , 'VN=               N_BIROT ;ON=  BI ;VD=                       BIROT  Tiled Clapp and Hornberger empirical "b" parameter [dimensionless] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSISROT , 'VN=             N_PSISROT ;ON=PSIS ;VD=                  PSISROT  Tiled soil moisture matric potential (i.e. suction) at saturation [m] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_GRKSROT , 'VN=             N_GRKSROT ;ON=GRKS ;VD=                               GRKSROT  Tiled hydraulic conductivity of soil at saturation [m/s] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_THRAROT , 'VN=             N_THRAROT ;ON=THRA ;VD=                THRAROT  Tiled fractional saturation of soil behind the wetting front [fraction] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_HCPSROT , 'VN=             N_HCPSROT ;ON=HCPS ;VD=                                                HCPSROT  Tiled heat capacity of soil [J/(m3-K)]] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_TCSROT , 'VN=              N_TCSROT ;ON=TCST ;VD=                                  TCSROT  Tiled thermal conductivity of soil particles [W/(m-K)] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSIWROT , 'VN=             N_PSIWROT ;ON=PSIW ;VD=               PSIWROT  Tiled soil moisture matric potential (i.e. suction) at wilting point [m] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZBTWROT , 'VN=             N_ZBTWROT ;ON=ZBTW ;VD=                                      ZBTWROT  Tiled depth to permeable bottom of soil layer [m] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ISNDROT , 'VN=             N_ISNDROT ;ON=ISND ;VD=     ISNDROT  Integer values of SANDROT used for dealing with soil integer flags [dimensionless] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVGROW , 'VN=             N_QFVGROW ;ON=QFVG ;VD=                   QFVGROW  Water extraction from soil layers due to transpiration [Kg/(m2-sec)] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ROOTROT , 'VN=             N_ROOTROT ;ON=ROOT ;VD=                              ROOTROT  Tiled rooting depth (land only) of CLASS canopy type [m]  ;VS=row*'//             C_NTLD_ICAN//'  ;VB=p1 ;IN= ROOT ') 
!
        call gesdict (n, nk,              N_SANDROT , 'VN=             N_SANDROT ;ON=SAND ;VD=                          SANDROT  Tiled amount of sand in soil layer (land only) for CLASS [%]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= SAND ') 
!
        call gesdict (n, nk,                N_TGROW , 'VN=               N_TGROW ;ON=  TG ;VD=                  TGROW  Instantaneous soil layer temperature aggregated over all land tiles [K] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TGROT , 'VN=               N_TGROT ;ON= TGT ;VD=                                                    TGROT  Land tile soil later temperature [K]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= TBAR ') 
!
        call gesdict (n, nk,              N_THICROT , 'VN=             N_THICROT ;ON=THIC ;VD=                  THICROT  Land tile soil layer volumetric frozen water content [dimensionless]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= THIC ') 
!
        call gesdict (n, nk,              N_THLQROT , 'VN=             N_THLQROT ;ON=THLQ ;VD=                  THLQROT  Land tile soil layer volumetric liquid water content [dimensionless]  ;VS=row*'//             C_NTLD_IGND//'  ;VB=p1 ;IN= THLQ ') 
!
        call gesdict (n, nk,               N_WGFROW , 'VN=              N_WGFROW ;ON= WGF ;VD=                                   WGFROW  Instantaneous soil layer frozen water content [Kg/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,               N_WGLROW , 'VN=              N_WGLROW ;ON= WGL ;VD=                                   WGLROW  Instantaneous soil layer liquid water content [Kg/m2] ;VS=row*'//                  C_IGND//' ;VB=p1' )
!C
!
        call gesdict (n, nk,                N_ANROW , 'VN=               N_ANROW ;ON=  AN ;VD=                      ANROW  Instantaneous snow albedo aggregated over all tiles [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_ANROT , 'VN=               N_ANROT ;ON= ANT ;VD=                                                        ANROT  Tiled snow albedo [dimensionless] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DPTHROT , 'VN=             N_DPTHROT ;ON=DPTT ;VD=                              DPTHROT  Tiled soil depth (land only) in soil layer for CLASS [m]  ;VS=row*'//                  C_NTLD//'  ;VB=p1 ;IN= DPTT ') 
!
        call gesdict (n, nk,             N_ALGDVROT , 'VN=            N_ALGDVROT ;ON=ALDV ;VD=                                           ALGDVROT  Tiled visible albedo of dry soil [fraction] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGDNROT , 'VN=            N_ALGDNROT ;ON=ALDN ;VD=                                           ALGDNROT  Tiled near-IR albedo of dry soil [fraction] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGWVROT , 'VN=            N_ALGWVROT ;ON=ALWV ;VD=                                           ALGWVROT  Tiled visible albedo of wet soil [fraction] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ALGWNROT , 'VN=            N_ALGWNROT ;ON=ALWN ;VD=                                           ALGWNROT  Tiled near-IR albedo of wet soil [fraction] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_IGDRROT , 'VN=             N_IGDRROT ;ON=IGDR ;VD=              IGDRROT  Tiled index of soil layer in which bedrock is encountered [dimensionless] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DPTHROW , 'VN=             N_DPTHROW ;ON=DPTH ;VD=                                DPTHROW  Soil layer depth aggregated over (only) land tiles. [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DRNROT , 'VN=              N_DRNROT ;ON= DRN ;VD= DRNROT  Tiled (land only) drainage factor for CLASS. NOTE that this is currently overwritten by ;VS=row*'//                  C_NTLD//'  ;VB=p1 ;IN=  DRN ') 
!
        call gesdict (n, nk,                N_DRROW , 'VN=               N_DRROW ;ON=  DR ;VD=                       DRROW  Neutral drag coefficient aggregated over all tiles [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGGROW , 'VN=             N_FLGGROW ;ON=FLGG ;VD=                                           FLGGROW  Net longwave flux across soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGNROW , 'VN=             N_FLGNROW ;ON=FLGN ;VD=                                           FLGNROW  Net longwave flux across snow surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FLGVROW , 'VN=             N_FLGVROW ;ON=FLGV ;VD=                                               FLGVROW  Net longwave flux into vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FNLAROW , 'VN=             N_FNLAROW ;ON=FNLA ;VD=                          FNLAROW  Snow fraction over land portion of land tiles [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_FNROW , 'VN=               N_FNROW ;ON=  FN ;VD=                                       FNROW  Snow fraction aggregated over all tiles [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_FNROT , 'VN=               N_FNROT ;ON= FNT ;VD=                                                      FNROT  Tiled snow fraction [dimensionless] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGGROW , 'VN=             N_FSGGROW ;ON=FSGG ;VD=                                          FSGGROW  Net shortwave flux across soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGNROW , 'VN=             N_FSGNROW ;ON=FSGN ;VD=                                          FSGNROW  Net shortwave flux across snow surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FSGVROW , 'VN=             N_FSGVROW ;ON=FSGV ;VD=                                              FSGVROW  Net shortwave flux into vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FVGROW , 'VN=              N_FVGROW ;ON= FVG ;VD=                                     FVGROW  Fraction of canopy over bare ground [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FVNROW , 'VN=              N_FVNROW ;ON= FVN ;VD=                                            FVNROW  Fraction of canopy over snow [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_GAROW , 'VN=               N_GAROW ;ON=  GA ;VD=                               GAROW  Diagnosed product of drag coefficient and wind speed [m/s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GSNOROW , 'VN=             N_GSNOROW ;ON=GSNO ;VD=                                       GSNOROW  Heat conduction into surface of snow pack [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_HBLROW , 'VN=              N_HBLROW ;ON= HBL ;VD=                                                HBLROW  Height of atmospheric boundary layer [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCNROW , 'VN=             N_HFCNROW ;ON=HFCN ;VD=                       HFCNROW  Heat transfer through snow via percolation and conduction [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFCVROW , 'VN=             N_HFCVROW ;ON=HFCV ;VD=                      HFCVROW  Heat transfer to vegetation via precipitation interception [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLGROW , 'VN=             N_HFLGROW ;ON=HFLG ;VD=                                              HFLGROW  Latent heat flux from soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLNROW , 'VN=             N_HFLNROW ;ON=HFLN ;VD=                                                      HFLNROW  Latent heat flux from snow [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFLVROW , 'VN=             N_HFLVROW ;ON=HFLV ;VD=                                                HFLVROW  Latent heat flux from vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSGROW , 'VN=             N_HFSGROW ;ON=HFSG ;VD=                                            HFSGROW  Sensible heat flux from soil surface [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSNROW , 'VN=             N_HFSNROW ;ON=HFSN ;VD=                                                    HFSNROW  Sensible heat flux from snow [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HFSVROW , 'VN=             N_HFSVROW ;ON=HFSV ;VD=                                              HFSVROW  Sensible heat flux from vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFNROW , 'VN=             N_HMFNROW ;ON=HMFN ;VD=                      HMFNROW  Energy used in melting/ freezing of ice/water in snow pack [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HMFVROW , 'VN=             N_HMFVROW ;ON=HMFV ;VD=                     HMFVROW  Energy used in melting/ freezing of ice/water on vegetation [W/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ILMOROW , 'VN=             N_ILMOROW ;ON=ILMO ;VD=                                        ILMOROW  Inverse of Monin-Obukhov roughness length [1/m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_MVROT , 'VN=               N_MVROT ;ON= MVT ;VD=                                         MVROT  Tiled (land only) vegetation canopy mass [Kg/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_MVROW , 'VN=               N_MVROW ;ON=  MV ;VD=              MVROW  Instantaneous vegetation canopy mass aggregated over all land tiles [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PCPNROW , 'VN=             N_PCPNROW ;ON=PCPN ;VD=                                         PCPNROW  Snowfall rate (water equivalent) [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PETROW , 'VN=              N_PETROW ;ON= PET ;VD=                                      PETROW  Diagnosed potential evapotranspiration [Kg/(m2-s)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PIGROW , 'VN=              N_PIGROW ;ON= PIG ;VD=            PIGROW  Total water input (regardless of source) reaching soil surface [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PINROW , 'VN=              N_PINROW ;ON= PIN ;VD=                  PINROW  Total water input (regardless of source) falling on snow [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PIVFROW , 'VN=             N_PIVFROW ;ON=PIVF ;VD=                                         PIVFROW  Frozen water input to vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PIVLROW , 'VN=             N_PIVLROW ;ON=PIVL ;VD=                                         PIVLROW  Liquid water input to vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFGROW , 'VN=              N_QFGROW ;ON= QFG ;VD=                                        QFGROW  Evaporation rate from soil surface [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_QFNROW , 'VN=              N_QFNROW ;ON= QFN ;VD=                                        QFNROW  Sublimation rate from snow surface [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVFROW , 'VN=             N_QFVFROW ;ON=QFVF ;VD=                         QFVFROW  Sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QFVLROW , 'VN=             N_QFVLROW ;ON=QFVL ;VD=                         QFVLROW  Evaporation rate of liquid water from vegetation [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHONROW , 'VN=             N_RHONROW ;ON=RHON ;VD=                           RHONROW  Instantaneous snow density aggregated over all tiles [Kg/m3] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RHONROT , 'VN=             N_RHONROT ;ON=RHNT ;VD=                                                             RHONROT  Tiled snow density [Kg/m3] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFBROW , 'VN=             N_ROFBROW ;ON=ROFB ;VD=                                       ROFBROW  Base flow from bottom of soil column [kg/(m2-s)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_REFROT , 'VN=              N_REFROT ;ON=REFT ;VD=                                              REFROT  Tiled effective surface snow grain size[m] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,               N_REFROW , 'VN=              N_REFROW ;ON= REF ;VD=           REFROW  Instantaneous effective surface snow grain size aggregated over all tiles [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCSNROT , 'VN=             N_BCSNROT ;ON=BCNT ;VD=                            BCSNROT  Tiled concentration of black carbon in surface snow [Kg/m3] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_BCSNROW , 'VN=             N_BCSNROW ;ON=BCSN ;VD= BCSNROW  Instaneous concentration of black carbon in surface snow aggregated over all tiles [Kg ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFNROW , 'VN=             N_ROFNROW ;ON=ROFN ;VD=                                      ROFNROW  Water flow from bottom of snow pack [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFOROL , 'VN=             N_ROFOROL ;ON=RFOL ;VD=                      ROFOROL  Total overland runoff averaged over coupling period [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFOROW , 'VN=             N_ROFOROW ;ON=ROFO ;VD=                          ROFOROW  Total overland runoff averaged over save period [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ROFROL , 'VN=              N_ROFROL ;ON=ROFL ;VD= ROFROL  Total (surface outflow and bottom drainage) runoff averaged over coupling period [Kg/(m ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ROFROW , 'VN=              N_ROFROW ;ON= ROF ;VD= ROFROW  Total (surface outflow and bottom drainage) runoff averaged over save period [Kg/(m2-se ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFSROW , 'VN=             N_ROFSROW ;ON=ROFS ;VD=                                        ROFSROW  Interflow from sides of soil column [kg/(m2-s)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROFVROW , 'VN=             N_ROFVROW ;ON=ROFV ;VD=                        ROFVROW  Total water flow from bottom of vegetation canopy [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROVGROW , 'VN=             N_ROVGROW ;ON=ROVG ;VD=              ROVGROW  Water flow from bottom of vegetation canopy onto bare soil. [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SKYGROW , 'VN=             N_SKYGROW ;ON=SKYG ;VD=                             SKYGROW  Sky view factor for vegetation over ground [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SKYNROW , 'VN=             N_SKYNROW ;ON=SKYN ;VD=                               SKYNROW  Sky view factor for vegetation over snow [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMLTROW , 'VN=             N_SMLTROW ;ON=SMLT ;VD=                                                        SMLTROW  Snow melting rate [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SOCIROT , 'VN=             N_SOCIROT ;ON=SOCI ;VD=                                   SOCIROT  Tiled (land only) soil colour index [dimensionless]  ;VS=row*'//                  C_NTLD//'  ;VB=p1 ;IN= SOCI ') 
!
        call gesdict (n, nk,              N_TBASROW , 'VN=             N_TBASROW ;ON=TBAS ;VD=            TBASROW  Instantaneous bedrock temperature aggregated over all land (only) tiles [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TBASROT , 'VN=             N_TBASROT ;ON=TBST ;VD=                                                          TBASROT  Tiled bedrock temperature [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TNROW , 'VN=               N_TNROW ;ON=  TN ;VD=                             TNROW  Instantaneous snow temperature aggregated over all tiles [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TNROT , 'VN=               N_TNROT ;ON= TNT ;VD=                                                               TNROT  Tiled snow temperature [K] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TTROW , 'VN=               N_TTROW ;ON=  TT ;VD=      TTROW  Instantaneous growth index for trees aggregated over all land tiles [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TTROT , 'VN=               N_TTROT ;ON= TTT ;VD=                                           TTROT  Tiled (land only) growth Index [dimensionless] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TVROW , 'VN=               N_TVROW ;ON=  TV ;VD=                      TVROW  Instantaneous canopy temperature aggregated over all land tiles [K] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,                N_TVROT , 'VN=               N_TVROT ;ON= TVT ;VD=                                                 TVROT  Tiled (land only) canopy temperature [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_UEROW , 'VN=               N_UEROW ;ON=  UE ;VD=                                                           UEROW  Friction velocity of air [m/s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTABROW , 'VN=             N_WTABROW ;ON=WTAB ;VD=                                                       WTABROW  Depth of water table in soil [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRGROW , 'VN=             N_WTRGROW ;ON=WTRG ;VD= WTRGROW  Gains or losses to surface soil water because of freezing of surface water or because  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRNROW , 'VN=             N_WTRNROW ;ON=WTRN ;VD= WTRNROW  Gains or losses to snow pack because of freezing of surface water or because of disapp ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WTRVROW , 'VN=             N_WTRVROW ;ON=WTRV ;VD= WTRVROW  Intercepted water transferred from vegetation canopy to soil or snow because of canopy ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVFROW , 'VN=              N_WVFROW ;ON= WVF ;VD=         WVFROW  Instantaneous frozen water on vegetation aggregated over all land tiles [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVFROT , 'VN=              N_WVFROT ;ON=WVFT ;VD=                                                    WVFROT  Tiled frozen water on canopy [Kg/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_WVLROW , 'VN=              N_WVLROW ;ON= WVL ;VD=             WVLROW  Instantaneous liquid water on canopy aggregated over all land tiles [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_WVLROT , 'VN=              N_WVLROT ;ON=WVLT ;VD=                                                    WVLROT  Tiled liquid water on canopy [Kg/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_ZNROW , 'VN=               N_ZNROW ;ON=  ZN ;VD=                                                                           ZNROW  Snow depth [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEPBROW , 'VN=             N_DEPBROW ;ON=DEPB ;VD=                        DEPBROW  Instantaneous flux of black carbon at the surface [KG/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TPNDROT , 'VN=             N_TPNDROT ;ON=TPNT ;VD=                                                         TPNDROT  Tiled temperature of ponds [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ZPNDROW , 'VN=             N_ZPNDROW ;ON=ZPND ;VD=                                          ZPNDROW  Pond depth aggregated over all land tiles [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZPNDROT , 'VN=             N_ZPNDROT ;ON=ZPNT ;VD=                                                                   ZPNDROT  Tiled pond depth [m] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_TAVROT , 'VN=              N_TAVROT ;ON=TAVT ;VD=                         TAVROT  Tiled temperature of air within vegetation canopy space [kg/kg] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,               N_QAVROT , 'VN=              N_QAVROT ;ON=QAVT ;VD=                   QAVROT  Tiled specific humidity of air within vegetation canopy space [kg/kg] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_WSNOROW , 'VN=             N_WSNOROW ;ON=WSNO ;VD=                     WSNOROW  Instantaneous water mass in snow aggregated over all tiles [Kg/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WSNOROT , 'VN=             N_WSNOROT ;ON=WSNT ;VD=                                                       WSNOROT  Tiled water mass in snow [Kg/m2] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
!
        call gesdict (n, nk,              N_FAREROT , 'VN=             N_FAREROT ;ON=FARE ;VD=                                                  FAREROT  Areal fracton of each tile [fraction] ;VS=row*'//                    C_IM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_TSFSROT , 'VN=             N_TSFSROT ;ON=TSFS ;VD=                               TSFSROT  Ground surface temperature over each CLASSIC subarea [K] ;VS=row*'//                C_NTLD_4//' ;VB=p1' )
#if defined (agcm_ctem)
!C
!C     * CTEM RELATED VARIABLES
!C
!
        call gesdict (n, nk,             N_CFCANROT , 'VN=            N_CFCANROT ;ON=CFCN ;VD=                                          CFCANROT  Fractional coverage of CLASS PFTs [fraction] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CALVCROT , 'VN=            N_CALVCROT ;ON=CALV ;VD=                                              CALVCROT  Visible albedo for CLASS PFTs [fraction] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CALICROT , 'VN=            N_CALICROT ;ON=CALI ;VD=                                        CALICROT  Near-infrared albedo for CLASS PFTs [fraction] ;VS=row*'//           C_NTLD_ICANP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ZOLNCROT , 'VN=            N_ZOLNCROT ;ON=CZLN ;VD=                                     ZOLNCROT  Log of roughness lenth for CLASS PFTs [fraction ] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CMASCROT , 'VN=            N_CMASCROT ;ON=CMSC ;VD=                                     CMASCROT  Above-ground canopy mass for CLASS PFTs [Kg C/m2] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMATCROT , 'VN=            N_RMATCROT ;ON=CRMT ;VD=                  RMATCROT  Fraction of roots in each soil layer for CLASS PFTs [dimensiionless] ;VS=row*'//        C_NTLD_ICAN_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RTCTMROT , 'VN=            N_RTCTMROT ;ON=RTMC ;VD=                    RTCTMROT  Fraction of roots in each soil layer for CTEM PFTs [dimensionless] ;VS=row*'//       C_NTLD_ICTEM_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,              N_AILCROT , 'VN=             N_AILCROT ;ON=CAIL ;VD=                                           AILCROT  Leaf area index (LAI) for CLASS PFTs [m2/m2] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PAICROT , 'VN=             N_PAICROT ;ON=CPAI ;VD=                                          PAICROT  Plant area index (PAI) for CLASS PFTs [m2/m2] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_SLAICROT , 'VN=            N_SLAICROT ;ON=CSLA ;VD=                                          SLAICROT  Storage (minimum) LAI for CLASS PFTs [m2/m2] ;VS=row*'//             C_NTLD_ICAN//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FCANCROT , 'VN=            N_FCANCROT ;ON=FRAC ;VD=                                 FCANCROT  Fractional coverage of CTEM PFTs for today [fraction] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TODFCROT , 'VN=            N_TODFCROT ;ON=FRAN ;VD=                              TODFCROT  Fractional coverage of CTEM PFTs for next day [fraction] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_AILCGROT , 'VN=            N_AILCGROT ;ON=AILG ;VD=                                                       AILCGROT  Green LAI for CTEM PFTs [m2/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SLAIROT , 'VN=             N_SLAIROT ;ON=SLAI ;VD=                                                      SLAIROT  Storage LAI for CTEM PFTs [m2/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CG1ROT , 'VN=           N_CO2CG1ROT ;ON=ICG1 ;VD= CO2CG1ROT  Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CG2ROT , 'VN=           N_CO2CG2ROT ;ON=ICG2 ;VD= CO2CG2ROT  Inter-cellular CO2 concentration for shaded part of leaves for canopy over ground su ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CS1ROT , 'VN=           N_CO2CS1ROT ;ON=ICS1 ;VD= CO2CS1ROT  Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_CO2CS2ROT , 'VN=           N_CO2CS2ROT ;ON=ICS2 ;VD= CO2CS2ROT  Inter-cellular CO2 concentration for shaded part of leaves for canopy over snow sub- ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ANCGRTL , 'VN=             N_ANCGRTL ;ON=ANCG ;VD= ANCGRTL  Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over ground sub-ar ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ANCSRTL , 'VN=             N_ANCSRTL ;ON=ANCS ;VD= ANCSRTL  Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over snow sub-area ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMLCGRTL , 'VN=            N_RMLCGRTL ;ON=RMLG ;VD= RMLCGRTL  Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-are ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RMLCSRTL , 'VN=            N_RMLCSRTL ;ON=RMLS ;VD= RMLCSRTL  Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-are ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSNOWRTL , 'VN=            N_FSNOWRTL ;ON=FSNA ;VD=                               FSNOWRTL  Daily averaged snow fraction for use by CTEM [fraction] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TCANORTL , 'VN=            N_TCANORTL ;ON=TCNG ;VD=       TCANORTL  Daily averaged canopy temperature over canopy over ground sub-area of CLASS [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TCANSRTL , 'VN=            N_TCANSRTL ;ON=TCNS ;VD=         TCANSRTL  Daily averaged canopy temperature over canopy over snow sub-area of CLASS [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,                N_TARTL , 'VN=               N_TARTL ;ON=TAAV ;VD=                                       TARTL  Daily averaged air temperature for use by CTEM [K] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,           N_CFLUXCGROT , 'VN=          N_CFLUXCGROT ;ON=CFXS ;VD=              CFLUXCGROT  Aerodynamic resistance over canopy over ground sub-area in CLASS [m/s] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,           N_CFLUXCSROT , 'VN=          N_CFLUXCSROT ;ON=CFXG ;VD=                CFLUXCSROT  Aerodynamic resistance over canopy over snow sub-area in CLASS [m/s] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_TBARRTL , 'VN=             N_TBARRTL ;ON=TGAV ;VD=                                    TBARRTL  Daily averaged soil temperature for use by CTEM [K] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
!C     Vivek's comments, 6 Nov 2020
!C     The following four are redundant since they are all set to TBAR in sfcproc2.F
!
        call gesdict (n, nk,             N_TBARCRTL , 'VN=            N_TBARCRTL ;ON=TGCG ;VD=  TBARCRTL  Daily averaged soil temperature over canopy over ground sub-area for use by CTEM [K] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_TBARCSRTL , 'VN=           N_TBARCSRTL ;ON=TGCS ;VD=   TBARCSRTL  Daily averaged soil temperature over canopy over snow sub-area for use by CTEM [K] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TBARGRTL , 'VN=            N_TBARGRTL ;ON=TGAG ;VD=              TBARGRTL  Daily averaged soil temperature over ground sub-area for use by CTEM [K] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_TBARGSRTL , 'VN=           N_TBARGSRTL ;ON=TGAS ;VD=               TBARGSRTL  Daily averaged soil temperature over snow sub-area for use by CTEM [K] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
!
        call gesdict (n, nk,            N_THLIQCRTL , 'VN=           N_THLIQCRTL ;ON=TLQC ;VD=   THLIQCRTL  Daily averaged liquid soil moisture over canopy over ground/snow sub-areas [m3/m3] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THLIQGRTL , 'VN=           N_THLIQGRTL ;ON=TLQG ;VD=               THLIQGRTL  Daily averaged liquid soil moisture over ground/snow sub-areas [m3/m3] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THICECRTL , 'VN=           N_THICECRTL ;ON=TICC ;VD=   THICECRTL  Daily averaged frozen soil moisture over canopy over ground/snow sub-areas [m3/m3] ;VS=row*'//             C_NTLD_IGND//' ;VB=p1' )
!C
!      REAL LGHTROW,LITRCROT,LEAFSROT,LASTRROT,LASTSROT,NEWFROT
!C
!C     * INVARIANT.
!C
!
        call gesdict (n, nk,              N_WETFROW , 'VN=             N_WETFROW ;ON=WETF ;VD=                                   WETFROW  Specified wetland fraction read from file [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WETSROW , 'VN=             N_WETSROW ;ON=WETS ;VD= WETSROW  Specified slope-based max. wetland fraction fromm which dynamic wetland fraction is ca ;VS=row                                 ;VB=p1 ;IN= WETS ') 
!
        call gesdict (n, nk,              N_LGHTROW , 'VN=             N_LGHTROW ;ON=LGHT ;VD=                                                     LGHTROW  Total lightning [flashes/(m2-yr)]  ;VS=row                                 ;VB=p1 ;IN= LGT1 ') 
!C
!C     * TIME VARYING. READ FROM CTEM RESTART FILE. THE 4-LETTER VARIABLES NAMES ARE THE SAME AS THOSE IN CTEM RESTART FILE
!C
!
        call gesdict (n, nk,             N_SOILCROT , 'VN=            N_SOILCROT ;ON=CSOC ;VD=                                      SOILCROT  Soil carbon for CTEM PFTs + bare ground [KgC/m2] ;VS=row*'//          C_NTLD_ICTEMP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LITRCROT , 'VN=            N_LITRCROT ;ON=CLTR ;VD=                                    LITRCROT  Litter carbon for CTEM PFTs + bare ground [KgC/m2] ;VS=row*'//          C_NTLD_ICTEMP1//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ROOTCROT , 'VN=            N_ROOTCROT ;ON=CRTM ;VD=                                                    ROOTCROT  Root carbon for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_STEMCROT , 'VN=            N_STEMCROT ;ON=CSTM ;VD=                                                    STEMCROT  Stem carbon for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_GLEAFCROT , 'VN=           N_GLEAFCROT ;ON=CGLF ;VD=                                             GLEAFCROT  Green leaf carbon for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_BLEAFCROT , 'VN=           N_BLEAFCROT ;ON=CBLF ;VD=                                             BLEAFCROT  Brown leaf carbon for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FALLHROT , 'VN=            N_FALLHROT ;ON=HFHL ;VD=                   FALLHROT  Leaf fall or harvest loss for deciduous and crop CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_POSPHROT , 'VN=            N_POSPHROT ;ON=HPAD ;VD= POSPHROT  Days with positive net photosynthesis rate for use in CTEM phenology subroutine [days ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LEAFSROT , 'VN=            N_LEAFSROT ;ON=HLST ;VD=                                   LEAFSROT  Leaf status of CTEM PFTs for phenology purposes [-] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_GROWTROT , 'VN=            N_GROWTROT ;ON=HGEF ;VD=                         GROWTROT  Growth efficiency of CTEM PFTs for mortality [KgC/m2)/(m2/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LASTRROT , 'VN=            N_LASTRROT ;ON=HCRT ;VD=                          LASTRROT  Root mass at the end of the last year for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_LASTSROT , 'VN=            N_LASTSROT ;ON=HCST ;VD=                          LASTSROT  Stem mass at the end of the last year for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,            N_THISYLROT , 'VN=           N_THISYLROT ;ON=HLAI ;VD=                                                      THISYLROT  This year_s maximum LAI [m2/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_STEMHROT , 'VN=            N_STEMHROT ;ON=HSHL ;VD=                                              STEMHROT  Stem harvest loss for crop PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_ROOTHROT , 'VN=            N_ROOTHROT ;ON=HRHL ;VD=                                             ROOTHROT  Root harvest loss for crops PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_TEMPCROT , 'VN=            N_TEMPCROT ;ON=HTMP ;VD= TEMPCROT  Cold days counter for tracking days below a certain temperature threshold for NDL DCD ;VS=row*'//                C_NTLD_2//' ;VB=p1' )
!
        call gesdict (n, nk,             N_AILCBROT , 'VN=            N_AILCBROT ;ON=AILB ;VD=                                                       AILCBROT  Brown LAI for CTEM PFTs [m2/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
        call gesdict (n, nk,             N_BMASVROT , 'VN=            N_BMASVROT ;ON=BMSV ;VD=                                           BMASVROT  Above-ground biomass for CTEM PFTs [KgC/m2] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!
!C     Vivek's comment
!C     Vegetation height is an output variable but not currently outputted
!
        call gesdict (n, nk,              N_VEGHROT , 'VN=             N_VEGHROT ;ON=VEGH ;VD=                                                    VEGHROT  Vegetation height for CTEM PFTs [m] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!C     Rooting depth is an output variable but not currently outputted
!
        call gesdict (n, nk,             N_ROOTDROT , 'VN=            N_ROOTDROT ;ON=ROTD ;VD=                                                                 ROOTDROT  95% rooting depth [m] ;VS=row*'//            C_NTLD_ICTEM//' ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_PREFROT , 'VN=             N_PREFROT ;ON=FCNP ;VD=                          PREFROT  Previous month_s fractional coverage of CTEM PFTs [fraction]  ;VS=row*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= FCNP ') 
!
        call gesdict (n, nk,              N_NEWFROT , 'VN=             N_NEWFROT ;ON=FCNN ;VD=                              NEWFROT  Next month_s fractional coverage of CTEM PFTs [fraction]  ;VS=row*'//            C_NTLD_ICTEM//'  ;VB=p1 ;IN= FCNN ') 
!C
!
        call gesdict (n, nk,              N_CVEGROT , 'VN=             N_CVEGROT ;ON=VEGT ;VD=                                              CVEGROT  Grid-averaged vegetation biomass [KgC/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CDEBROT , 'VN=             N_CDEBROT ;ON=DEBT ;VD=                                              CDEBROT  Grid-averaged litter carbon mass [KgC/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_CHUMROT , 'VN=             N_CHUMROT ;ON=HUMT ;VD=                                                CHUMROT  Grid-averaged soil carbon mass [KgC/m2] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FCOLROT , 'VN=             N_FCOLROT ;ON=FCLT ;VD=                              FCOLROT  Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ;VS=row*'//                  C_NTLD//' ;VB=p1' )
!C
!C     * CTEM DIAGNOSTIC OUTPUT FIELDS. THE 4-LETTER NAMES USED HERE ARE THE SAME AS IN CTEM OUTPUT FILE _TM
!C
!
        call gesdict (n, nk,              N_CVEGROW , 'VN=             N_CVEGROW ;ON=CVEG ;VD=                                              CVEGROW  Grid-averaged vegetation biomass [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDEBROW , 'VN=             N_CDEBROW ;ON=CDEB ;VD=                                              CDEBROW  Grid-averaged litter carbon mass [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CHUMROW , 'VN=             N_CHUMROW ;ON=CHUM ;VD=                                                CHUMROW  Grid-averaged soil carbon mass [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLAIROW , 'VN=             N_CLAIROW ;ON=CLAI ;VD=                                                  CLAIROW  Grid-averaged leaf area index [m2/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNPROW , 'VN=             N_CFNPROW ;ON=CFNP ;VD=                                CFNPROW  Grid-averaged net primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNEROW , 'VN=             N_CFNEROW ;ON=CFNE ;VD=                              CFNEROW  Grid-averaged net ecosystem productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRVROW , 'VN=             N_CFRVROW ;ON=CFRV ;VD=                                 CFRVROW  Grid-averaged autotrophic respiration [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFGPROW , 'VN=             N_CFGPROW ;ON=CFGP ;VD=                              CFGPROW  Grid-averaged gross primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNBROW , 'VN=             N_CFNBROW ;ON=CFNB ;VD=                                  CFNBROW  Grid-averaged net biome productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFFVROW , 'VN=             N_CFFVROW ;ON=CFFV ;VD=                             CFFVROW  Grid-averaged fire losses from vegetation [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFFDROW , 'VN=             N_CFFDROW ;ON=CFFD ;VD=                                 CFFDROW  Grid-averaged fire losses from litter [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLVROW , 'VN=             N_CFLVROW ;ON=CFLV ;VD= CFLVROW  Grid-averaged land use change related combustion losses from vegetation [u-mol CO2/m2. ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLDROW , 'VN=             N_CFLDROW ;ON=CFLD ;VD=           CFLDROW  Grid-averaged land use change related inputs to litter pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLHROW , 'VN=             N_CFLHROW ;ON=CFLH ;VD=      CFLHROW  Grid-averaged land use change related inputs to soil carbon pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CBRNROW , 'VN=             N_CBRNROW ;ON=CBRN ;VD=                                         CBRNROW  Grid total fractional area burned [percentage] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRHROW , 'VN=             N_CFRHROW ;ON=CFRH ;VD=     CFRHROW  Grid-averaged heterotrophic respiration from the soil carbon pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFHTROW , 'VN=             N_CFHTROW ;ON=CFHT ;VD=   CFHTROW  Grid-averaged humification transfer from litter to soil carbon pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFLFROW , 'VN=             N_CFLFROW ;ON=CFLF ;VD=                                        CFLFROW  Grid-averaged litter fall rate [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRDROW , 'VN=             N_CFRDROW ;ON=CFRD ;VD=          CFRDROW  Grid-averaged heterotrophic respiration from the litter pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRGROW , 'VN=             N_CFRGROW ;ON=CFRG ;VD=                                      CFRGROW  Grid-averaged growth respiration [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRMROW , 'VN=             N_CFRMROW ;ON=CFRM ;VD=                                 CFRMROW  Grid-averaged maintenance respiration [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGLROW , 'VN=             N_CVGLROW ;ON=CVGL ;VD=                                    CVGLROW  Grid-averaged vegetation biomass in leaves [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGSROW , 'VN=             N_CVGSROW ;ON=CVGS ;VD=                                      CVGSROW  Grid-averaged vegetation biomass in stem [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CVGRROW , 'VN=             N_CVGRROW ;ON=CVGR ;VD=                                              CVGRROW  Grid-averaged vegetation in root [KgC/m2] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNLROW , 'VN=             N_CFNLROW ;ON=CFNL ;VD=                           CFNLROW  Grid-averaged leaf net primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNSROW , 'VN=             N_CFNSROW ;ON=CFNS ;VD=                           CFNSROW  Grid-averaged stem net primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFNRROW , 'VN=             N_CFNRROW ;ON=CFNR ;VD=                           CFNRROW  Grid-averaged root net primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!C     Vivek's comments
!C     The following two variables are now obsolete can can be removed
!
        call gesdict (n, nk,              N_CH4HROW , 'VN=             N_CH4HROW ;ON=CH4H ;VD= CH4HROW  Grid-averaged wetland methane emissions based on heterotrophic respiration using speci ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CH4NROW , 'VN=             N_CH4NROW ;ON=CH4N ;VD= CH4NROW  Grid-averaged wetland methane emissions based on net primary productivity using specif ;VS=row                                ;VB=p1' )
!
!
        call gesdict (n, nk,              N_WFRAROW , 'VN=             N_WFRAROW ;ON=WFRA ;VD=                                      WFRAROW  Dynamically simulated wetland fraction [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CW1DROW , 'VN=             N_CW1DROW ;ON=CW1D ;VD= CW1DROW  Grid-averaged wetland methane emissions based on heterotrophic respiration [u-mol CH4- ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CW2DROW , 'VN=             N_CW2DROW ;ON=CW2D ;VD= CW2DROW  Grid-averaged wetland methane emissions based on net primary productivity [u-mol CH4-C ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FCOLROW , 'VN=             N_FCOLROW ;ON=FCOL ;VD=                              FCOLROW  Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CURFROW , 'VN=             N_CURFROW ;ON=CURF ;VD=                                    CURFROW  Current fractional coverage of CTEM PFts [fraction] ;VS=row*'//                 C_ICTEM//' ;VB=p1' )
!
!C     Additional CTEM related CMIP6 output
!
!
        call gesdict (n, nk,              N_BRFRROW , 'VN=             N_BRFRROW ;ON=BRFR ;VD=                                                          BRFRROW  Bare soil fraction [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3CRROW , 'VN=             N_C3CRROW ;ON=C3CR ;VD=                                                 C3CRROW  C3 crop fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4CRROW , 'VN=             N_C4CRROW ;ON=C4CR ;VD=                                                   C4CRROW  C4 crop fraction coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CRPFROW , 'VN=             N_CRPFROW ;ON=CRPF ;VD=                                                    CRPFROW  Crop fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3GRROW , 'VN=             N_C3GRROW ;ON=C3GR ;VD=                                                C3GRROW  C3 grass fratcional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4GRROW , 'VN=             N_C4GRROW ;ON=C4GR ;VD=                                                C4GRROW  C4 grass fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GRSFROW , 'VN=             N_GRSFROW ;ON=GRSF ;VD=                                                   GRSFROW  Grass fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BDTFROW , 'VN=             N_BDTFROW ;ON=BDTF ;VD=                               BDTFROW  Broadleaf deciduous trees fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BETFROW , 'VN=             N_BETFROW ;ON=BETF ;VD=                               BETFROW  Broadleaf evergreen trees fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NDTFROW , 'VN=             N_NDTFROW ;ON=NDTF ;VD=                              NDTFROW  Needleleaf deciduous trees fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NETFROW , 'VN=             N_NETFROW ;ON=NETF ;VD=                              NETFROW  Needleleaf evergreen trees fractional coverage [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TREEROW , 'VN=             N_TREEROW ;ON=TREE ;VD=                                                TREEROW  Fractional coverage of trees [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEGFROW , 'VN=             N_VEGFROW ;ON=VEGF ;VD=                                           VEGFROW  Fractional coverage of vegetation [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C3PFROW , 'VN=             N_C3PFROW ;ON=C3PF ;VD=                                          C3PFROW  Fractional coverage of all C3 PFTs [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_C4PFROW , 'VN=             N_C4PFROW ;ON=C4PF ;VD=                                          C4PFROW  Fractional coverage of all C4 PFTs [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLNDROW , 'VN=             N_CLNDROW ;ON=CLND ;VD=                CLNDROW  Total carbon over land (live vegetation + dead organic matter) [KgC/m2] ;VS=row                                ;VB=p1' )
!C
!C Instantaneous output (used for subdaily output)
!C
!
        call gesdict (n, nk,              N_CFGPROL , 'VN=             N_CFGPROL ;ON=FGPL ;VD=                              CFGPROL  Grid-averaged gross primary productivity [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRVROL , 'VN=             N_CFRVROL ;ON=FRVL ;VD=                 CFRVROL  Grid-averaged autotrophic respiration from vegetation [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRHROL , 'VN=             N_CFRHROL ;ON=FRHL ;VD=         CFRHROL  Grid-averaged heterotrophic respiration from soil carbon pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CFRDROL , 'VN=             N_CFRDROL ;ON=FRDL ;VD=              CFRDROL  Grid-averaged heterotrophic respiration from litter pool [u-mol CO2/m2.s] ;VS=row                                ;VB=p1' )
#endif
!C
#if defined explvol
!
        call gesdict (n, nk,              N_VTAUROW , 'VN=             N_VTAUROW ;ON=VTAU ;VD=                                    VTAUROW  Explosive volcano optical thickness [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTAUROL , 'VN=             N_VTAUROL ;ON=VTAL ;VD=                                   VTAUROL  Target interpolation field for VTAU [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= VTAL ') 
!
        call gesdict (n, nk,        N_SW_EXT_SA_ROW , 'VN=       N_SW_EXT_SA_ROW ;ON=SWEx ;VD=         SW_EXT_SA_ROW  Stratospheric aerosol extinction at solar wavelengths from forcing [1/m] ;VS=row*'//             C_LEVSA_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,        N_SW_EXT_SA_ROL , 'VN=       N_SW_EXT_SA_ROL ;ON=SLEx ;VD=        SW_EXT_SA_ROL  Stratospheric aerosol extinction at solar wavelengths from forcing [1/m]  ;VS=row*'//             C_LEVSA_NBS//'  ;VB=p1 ;IN= SLEx ') 
!
        call gesdict (n, nk,        N_SW_SSA_SA_ROW , 'VN=       N_SW_SSA_SA_ROW ;ON=SWSx ;VD= SW_SSA_SA_ROW  Stratospheric aerosol single scattering albedo at solar wavelengths from forcing ;VS=row*'//             C_LEVSA_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,        N_SW_SSA_SA_ROL , 'VN=       N_SW_SSA_SA_ROL ;ON=SLSx ;VD= SW_SSA_SA_ROL  Stratospheric aerosol single scattering albedo at solar wavelengths from forcing ;VS=row*'//             C_LEVSA_NBS//'  ;VB=p1 ;IN= SLSx ') 
!
        call gesdict (n, nk,          N_SW_G_SA_ROW , 'VN=         N_SW_G_SA_ROW ;ON=SWGx ;VD=  SW_G_SA_ROW  Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless] ;VS=row*'//             C_LEVSA_NBS//' ;VB=p1' )
!
        call gesdict (n, nk,          N_SW_G_SA_ROL , 'VN=         N_SW_G_SA_ROL ;ON=SLGx ;VD= SW_G_SA_ROL  Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless]  ;VS=row*'//             C_LEVSA_NBS//'  ;VB=p1 ;IN= SLGx ') 
!
        call gesdict (n, nk,        N_LW_EXT_SA_ROW , 'VN=       N_LW_EXT_SA_ROW ;ON=LWEx ;VD=       LW_EXT_SA_ROW  Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m] ;VS=row*'//             C_LEVSA_NBL//' ;VB=p1' )
!
        call gesdict (n, nk,        N_LW_EXT_SA_ROL , 'VN=       N_LW_EXT_SA_ROL ;ON=LLEx ;VD=      LW_EXT_SA_ROL  Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m]  ;VS=row*'//             C_LEVSA_NBL//'  ;VB=p1 ;IN= LLEx ') 
!
        call gesdict (n, nk,        N_LW_SSA_SA_ROW , 'VN=       N_LW_SSA_SA_ROW ;ON=LWSx ;VD= LW_SSA_SA_ROW  Stratospheric aerosol single scattering albedo at thermal wavelengths from forci ;VS=row*'//             C_LEVSA_NBL//' ;VB=p1' )
!
        call gesdict (n, nk,        N_LW_SSA_SA_ROL , 'VN=       N_LW_SSA_SA_ROL ;ON=LLSx ;VD= LW_SSA_SA_ROL  Stratospheric aerosol single scattering albedo at thermal wavelengths from forci ;VS=row*'//             C_LEVSA_NBL//'  ;VB=p1 ;IN= LLSx ') 
!
        call gesdict (n, nk,          N_LW_G_SA_ROW , 'VN=         N_LW_G_SA_ROW ;ON=LWGx ;VD= LW_G_SA_ROW  Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless ;VS=row*'//             C_LEVSA_NBL//' ;VB=p1' )
!
        call gesdict (n, nk,          N_LW_G_SA_ROL , 'VN=         N_LW_G_SA_ROL ;ON=LLGx ;VD= LW_G_SA_ROL  Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless ;VS=row*'//             C_LEVSA_NBL//'  ;VB=p1 ;IN= LLGx ') 
!
        call gesdict (n, nk,       N_W055EXT_SA_ROW , 'VN=      N_W055EXT_SA_ROW ;ON=E055 ;VD= W055_EXT_SA_ROW  Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dim ;VS=row*'//                 C_LEVSA//' ;VB=p1' )
!
        call gesdict (n, nk,       N_W055EXT_SA_ROL , 'VN=      N_W055EXT_SA_ROL ;ON=EL55 ;VD= W055_EXT_SA_ROL  Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dim ;VS=row*'//                 C_LEVSA//'  ;VB=p1 ;IN= EL55 ') 
!
        call gesdict (n, nk,       N_W055TAU_SA_ROW , 'VN=      N_W055TAU_SA_ROW ;ON=W055 ;VD= W055_VTAU_SA_ROW  Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensio ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W055TAU_SA_ROL , 'VN=      N_W055TAU_SA_ROL ;ON=WL55 ;VD= W055_VTAU_SA_ROL  Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensio ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W055GCM_SA_ROW , 'VN=      N_W055GCM_SA_ROW ;ON=EV55 ;VD=         W055_EXT_GCM_SA_ROW  Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W055GCM_SA_ROL , 'VN=      N_W055GCM_SA_ROL ;ON=EM55 ;VD=         W055_EXT_GCM_SA_ROL  Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W110EXT_SA_ROW , 'VN=      N_W110EXT_SA_ROW ;ON=E110 ;VD= W110_EXT_SA_ROW  Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m ;VS=row*'//                 C_LEVSA//' ;VB=p1' )
!
        call gesdict (n, nk,       N_W110EXT_SA_ROL , 'VN=      N_W110EXT_SA_ROL ;ON=EL11 ;VD= W110_EXT_SA_ROL  Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m ;VS=row*'//                 C_LEVSA//'  ;VB=p1 ;IN= EL11 ') 
!
        call gesdict (n, nk,       N_W110TAU_SA_ROW , 'VN=      N_W110TAU_SA_ROW ;ON=W110 ;VD= W110_VTAU_SA_ROW  Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensio ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W110TAU_SA_ROL , 'VN=      N_W110TAU_SA_ROL ;ON=WL11 ;VD= W110_VTAU_SA_ROL  Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensio ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W110GCM_SA_ROW , 'VN=      N_W110GCM_SA_ROW ;ON=EV11 ;VD=         W110_EXT_GCM_SA_ROW  Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,       N_W110GCM_SA_ROL , 'VN=      N_W110GCM_SA_ROL ;ON=EM11 ;VD=         W110_EXT_GCM_SA_ROL  Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,       N_PRESURE_SA_ROW , 'VN=      N_PRESURE_SA_ROW ;ON=PRSP ;VD=               PRESSURE_SA_ROW  Pressure levels for the stratospheric aerosol forcing data [hPa] ;VS=row*'//                 C_LEVSA//' ;VB=p1' )
!
        call gesdict (n, nk,       N_PRESURE_SA_ROL , 'VN=      N_PRESURE_SA_ROL ;ON=PRSL ;VD=              PRESSURE_SA_ROL  Pressure levels for the stratospheric aerosol forcing data [hPa]  ;VS=row*'//                 C_LEVSA//'  ;VB=p1 ;IN= PRSL ') 
!
        call gesdict (n, nk,              N_TROPROW , 'VN=             N_TROPROW ;ON=TROP ;VD=                                                                  TROPROW  Tropopause height [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TROPROL , 'VN=             N_TROPROL ;ON=TROL ;VD=                                               TROPROL  Target interpolation field for TROP [m]  ;VS=row                                 ;VB=p1 ;IN= TROL ') 
#endif
!
        call gesdict (n, nk,              N_SPOTROW , 'VN=             N_SPOTROW ;ON=SPOT ;VD=                                      SPOTROW  Fraction of paleo lake bed soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= SPOT ') 
!
        call gesdict (n, nk,              N_ST01ROW , 'VN=             N_ST01ROW ;ON=ST01 ;VD=                                               ST01ROW  Fraction of soil type 1 [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST01 ') 
!
        call gesdict (n, nk,              N_ST02ROW , 'VN=             N_ST02ROW ;ON=ST02 ;VD=                                        ST02ROW  Fraction of medium grain soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST02 ') 
!
        call gesdict (n, nk,              N_ST03ROW , 'VN=             N_ST03ROW ;ON=ST03 ;VD=                                          ST03ROW  Fraction of fine grain soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST03 ') 
!
        call gesdict (n, nk,              N_ST04ROW , 'VN=             N_ST04ROW ;ON=ST04 ;VD=                                 ST04ROW  Fraction of coarse-medium grain soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST04 ') 
!
        call gesdict (n, nk,              N_ST06ROW , 'VN=             N_ST06ROW ;ON=ST06 ;VD=                                   ST06ROW  Fraction of fine-medium grain soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST06 ') 
!
        call gesdict (n, nk,              N_ST13ROW , 'VN=             N_ST13ROW ;ON=ST13 ;VD=                                     ST13ROW  Fraction of Asian taklimakan soil [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST13 ') 
!
        call gesdict (n, nk,              N_ST14ROW , 'VN=             N_ST14ROW ;ON=ST14 ;VD=                                         ST14ROW  Fraction of Asian loess soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST14 ') 
!
        call gesdict (n, nk,              N_ST15ROW , 'VN=             N_ST15ROW ;ON=ST15 ;VD=                                         ST15ROW  Fraction of Gobi desert soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST15 ') 
!
        call gesdict (n, nk,              N_ST16ROW , 'VN=             N_ST16ROW ;ON=ST16 ;VD=                           ST16ROW  Fraction of Asian desert and sandland soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST16 ') 
!
        call gesdict (n, nk,              N_ST17ROW , 'VN=             N_ST17ROW ;ON=ST17 ;VD=                                         ST17ROW  Fraction of Asian mixed soils [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= ST17 ') 
!
        call gesdict (n, nk,              N_SUZ0ROW , 'VN=             N_SUZ0ROW ;ON=SUZ0 ;VD=                                              SUZ0ROW  Aerodynamic surface roughness length [cm] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SUZ0ROL , 'VN=             N_SUZ0ROL ;ON=UZ0L ;VD=                            SUZ0ROL  Mid-month target aerodynamic surface roughness length [cm]  ;VS=row                                 ;VB=p1 ;IN= UZ0L ') 
!
        call gesdict (n, nk,              N_PDSFROW , 'VN=             N_PDSFROW ;ON=PDSF ;VD=                           PDSFROW  Climatological potential dust areal fraction [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PDSFROL , 'VN=             N_PDSFROL ;ON=PDSL ;VD=         PDSFROL  Climatological mid-month target potential dust areal fraction [dimensionless]  ;VS=row                                 ;VB=p1 ;IN= PDSL ') 
#ifdef rad_flux_profs
!! Note that for vertical profiles
!! Level 1 is the top of atmosphere
!! Level 2 is the top of the model
!! Level ILEV+2 is the surface
!
        call gesdict (n, nk,              N_FSAUROW , 'VN=             N_FSAUROW ;ON=FSAU ;VD=                  FSAUROW  Average upward all-sky shortwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSADROW , 'VN=             N_FSADROW ;ON=FSAD ;VD=                FSADROW  Average downward all-sky shortwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAUROW , 'VN=             N_FLAUROW ;ON=FLAU ;VD=                   FLAUROW  Average upward all-sky longwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLADROW , 'VN=             N_FLADROW ;ON=FLAD ;VD=                 FLADROW  Average downward all-sky longwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCUROW , 'VN=             N_FSCUROW ;ON=FSCU ;VD=                FSCUROW  Average upward clear-sky shortwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCDROW , 'VN=             N_FSCDROW ;ON=FSCD ;VD=              FSCDROW  Average downward clear-sky shortwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCUROW , 'VN=             N_FLCUROW ;ON=FLCU ;VD=                 FLCUROW  Average upward clear-sky longwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCDROW , 'VN=             N_FLCDROW ;ON=FLCD ;VD=               FLCDROW  Average downward clear-sky longwave flux profile over save period [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
#endif
!
        call gesdict (n, nk,              N_FSAUROL , 'VN=             N_FSAUROL ;ON=SAUL ;VD=                             FSAUROL  Instantaneous upward all-sky shortwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSADROL , 'VN=             N_FSADROL ;ON=SADL ;VD=                           FSADROL  Instantaneous downward all-sky shortwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLAUROL , 'VN=             N_FLAUROL ;ON=LAUL ;VD=                              FLAUROL  Instantaneous upward all-sky longwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLADROL , 'VN=             N_FLADROL ;ON=LADL ;VD=                            FLADROL  Instantaneous downward all-sky longwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCUROL , 'VN=             N_FSCUROL ;ON=SCUL ;VD=                           FSCUROL  Instantaneous upward clear-sky shortwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FSCDROL , 'VN=             N_FSCDROL ;ON=SCDL ;VD=                         FSCDROL  Instantaneous downward clear-sky shortwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCUROL , 'VN=             N_FLCUROL ;ON=LCUL ;VD=                            FLCUROL  Instantaneous upward clear-sky longwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_FLCDROL , 'VN=             N_FLCDROL ;ON=LCDL ;VD=                          FLCDROL  Instantaneous downward clear-sky longwave flux profile [W/m2] ;VS=row*'//                C_ILEVP2//' ;VB=p1' )
!
#if defined radforce
!
!
        call gesdict (n, nk,            N_FSAUROW_R , 'VN=           N_FSAUROW_R ;ON=SAUx ;VD=              FSAUROW_R  Average upward all-sky shortwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSADROW_R , 'VN=           N_FSADROW_R ;ON=SADx ;VD=            FSADROW_R  Average downward all-sky shortwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLAUROW_R , 'VN=           N_FLAUROW_R ;ON=LAUx ;VD=               FLAUROW_R  Average upward all-sky longwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLADROW_R , 'VN=           N_FLADROW_R ;ON=LADx ;VD=             FLADROW_R  Average downward all-sky longwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCUROW_R , 'VN=           N_FSCUROW_R ;ON=SCUx ;VD=            FSCUROW_R  Average upward clear-sky shortwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCDROW_R , 'VN=           N_FSCDROW_R ;ON=SCDx ;VD=          FSCDROW_R  Average downward clear-sky shortwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCUROW_R , 'VN=           N_FLCUROW_R ;ON=LCUx ;VD=             FLCUROW_R  Average upward clear-sky longwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCDROW_R , 'VN=           N_FLCDROW_R ;ON=LCDx ;VD=           FLCDROW_R  Average downward clear-sky longwave flux profile over save interval [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSAUROL_R , 'VN=           N_FSAUROL_R ;ON=RF1x ;VD=                           FSAUROL_R  Instantaneous upward all-sky shortwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSADROL_R , 'VN=           N_FSADROL_R ;ON=RF2x ;VD=                         FSADROL_R  Instantaneous downward all-sky shortwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLAUROL_R , 'VN=           N_FLAUROL_R ;ON=RF3x ;VD=                            FLAUROL_R  Instantaneous upward all-sky longwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLADROL_R , 'VN=           N_FLADROL_R ;ON=RF4x ;VD=                          FLADROL_R  Instantaneous downward all-sky longwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCUROL_R , 'VN=           N_FSCUROL_R ;ON=RF5x ;VD=                         FSCUROL_R  Instantaneous upward clear-sky shortwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSCDROL_R , 'VN=           N_FSCDROL_R ;ON=RF6x ;VD=                       FSCDROL_R  Instantaneous downward clear-sky shortwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCUROL_R , 'VN=           N_FLCUROL_R ;ON=RF7x ;VD=                          FLCUROL_R  Instantaneous upward clear-sky longwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FLCDROL_R , 'VN=           N_FLCDROL_R ;ON=RF8x ;VD=                        FLCDROL_R  Instantaneous downward clear-sky longwave flux profile [W/m2] ;VS=row*'//           C_ILEVP2_NRFP//' ;VB=p1' )
!C
!
        call gesdict (n, nk,             N_RDTROW_R , 'VN=            N_RDTROW_R ;ON= DTx ;VD= RDTROW_R  Adjustment of stratospheric temperature for radiative forcing calculations at current ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RDTROL_R , 'VN=            N_RDTROL_R ;ON=DTLx ;VD= RDTROL_R  Adjustment of stratospheric temperature for radiative forcing calculations at next ti ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_RDTROM_R , 'VN=            N_RDTROM_R ;ON=DTMx ;VD= RDTROM_R  Adjustment of stratospheric temperature for radiative forcing calculations at previou ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_HRSROW_R , 'VN=            N_HRSROW_R ;ON=HRSx ;VD=                           HRSROW_R  HRS  from diagnostic radiative transfer calculation [K/sec] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_HRLROW_R , 'VN=            N_HRLROW_R ;ON=HRLx ;VD=                           HRLROW_R  HRL  from diagnostic radiative transfer calculation [K/sec] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_HRSCROW_R , 'VN=           N_HRSCROW_R ;ON=HSCx ;VD=                          HRSCROW_R  HRSC from diagnostic radiative transfer calculation [K/sec] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_HRLCROW_R , 'VN=           N_HRLCROW_R ;ON=HLCx ;VD=                          HRLCROW_R  HRLC from diagnostic radiative transfer calculation [K/sec] ;VS=sls*'//                  C_NRFP//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_FSGROL_R , 'VN=            N_FSGROL_R ;ON=FSGx ;VD=                            FSGROL_R  FSG  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CSBROL_R , 'VN=            N_CSBROL_R ;ON=FCSx ;VD=                            CSBROL_R  CSB  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSSROL_R , 'VN=            N_FSSROL_R ;ON=FSSx ;VD=                            FSSROL_R  FSS  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSSCROL_R , 'VN=           N_FSSCROL_R ;ON=FSCx ;VD=                           FSSCROL_R  FSSC from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CLBROL_R , 'VN=            N_CLBROL_R ;ON=FCLx ;VD=                            CLBROL_R  CLB  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FLGROL_R , 'VN=            N_FLGROL_R ;ON=FLGx ;VD=                            FLGROL_R  FLG  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FDLROL_R , 'VN=            N_FDLROL_R ;ON=FDLx ;VD=                            FDLROL_R  FDL  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FDLCROL_R , 'VN=           N_FDLCROL_R ;ON=FLCx ;VD=                           FDLCROL_R  FDLC from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSRROL_R , 'VN=            N_FSRROL_R ;ON=FSRx ;VD=                            FSRROL_R  FSR  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSRCROL_R , 'VN=           N_FSRCROL_R ;ON=FRCx ;VD=                           FSRCROL_R  FSRC from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSOROL_R , 'VN=            N_FSOROL_R ;ON=FSOx ;VD=                            FSOROL_R  FSO  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_OLRROL_R , 'VN=            N_OLRROL_R ;ON=OLRx ;VD=                            OLRROL_R  OLR  from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_OLRCROL_R , 'VN=           N_OLRCROL_R ;ON=OLCx ;VD=                           OLRCROL_R  OLRC from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,            N_FSLOROL_R , 'VN=           N_FSLOROL_R ;ON=FSLx ;VD=                           FSLOROL_R  FSLO from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//                  C_NRFP//' ;VB=p1' )
!
!
        call gesdict (n, nk,             N_CSBROT_R , 'VN=            N_CSBROT_R ;ON=TCSx ;VD=                            CSBROT_R  CSBT from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_CLBROT_R , 'VN=            N_CLBROT_R ;ON=TCLx ;VD=                            CLBROT_R  CLBT from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FSGROT_R , 'VN=            N_FSGROT_R ;ON=TASx ;VD=                            FSGROT_R  FSGT from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,             N_FLGROT_R , 'VN=            N_FLGROT_R ;ON=TALx ;VD=                            FLGROT_R  FLGT from diagnostic radiative transfer calculation [W/m2] ;VS=row*'//               C_IM_NRFP//' ;VB=p1' )
!
        call gesdict (n, nk,               N_KTHROL , 'VN=              N_KTHROL ;ON=KTHL ;VD=                                   KTHROL  Model level closest to the tropopause [dimensionless] ;VS=row                                ;VB=p1' )
#endif
#if defined tprhs
!
        call gesdict (n, nk,               N_TTPROW , 'VN=              N_TTPROW ;ON= TTP ;VD=                                              TTPROW  Total physics temperature tendency [K/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined qprhs
!
        call gesdict (n, nk,               N_QTPROW , 'VN=              N_QTPROW ;ON= QTP ;VD=                                           QTPROW  Total physics moisture tendency [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
#endif
#if defined uprhs
!
        call gesdict (n, nk,               N_UTPROW , 'VN=              N_UTPROW ;ON= UTP ;VD=                                                      UTPROW  Total zonal wind tendency [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined vprhs
!
        call gesdict (n, nk,               N_VTPROW , 'VN=              N_VTPROW ;ON= VTP ;VD=                                                 VTPROW  Total meridional wind tendency [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined qconsav
!
        call gesdict (n, nk,              N_QADDROW , 'VN=             N_QADDROW ;ON=QADD ;VD= QADDROW  Mean and variance of vertical integral of physics moisture sources/sinks [Kg/(m2-sec)] ;VS=row*'//                     C_2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPHROW , 'VN=             N_QTPHROW ;ON=QTPH ;VD=          QTPHROW  Mean and variance of vertical integral of moisture conservation [Kg/(m2-sec)] ;VS=row*'//                     C_2//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPFROW , 'VN=             N_QTPFROW ;ON=QTPF ;VD=                                    QTPFROW  Specific humidity due to hole-filling [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined tprhsc
!
        call gesdict (n, nk,              N_TTPCROW , 'VN=             N_TTPCROW ;ON=TTPC ;VD=                            TTPCROW  Physics temperature tendency due to deep convection [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPKROW , 'VN=             N_TTPKROW ;ON=TTPK ;VD=                         TTPKROW  Physics temperature tendency due to frictional heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPMROW , 'VN=             N_TTPMROW ;ON=TTPM ;VD=                             TTPMROW  Physics temperature tendency due to shallow mixing [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPNROW , 'VN=             N_TTPNROW ;ON=TTPN ;VD=                  TTPNROW  Physics temperature tendency due to dry convective adjustment [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPPROW , 'VN=             N_TTPPROW ;ON=TTPP ;VD=                   TTPPROW  Physics temperature tendency due to large-scale condensation [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPVROW , 'VN=             N_TTPVROW ;ON=TTPV ;VD=                         TTPVROW  Physics temperature tendency due to vertical diffusion [K/sec] ;VS=sls                                ;VB=p1' )
#endif
#if (defined (tprhsc) || defined (radforce))
!
        call gesdict (n, nk,              N_TTPLROW , 'VN=             N_TTPLROW ;ON=TTPL ;VD=          TTPLROW  Physics temperature tendency due to all-sky thermal radiation heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTPSROW , 'VN=             N_TTPSROW ;ON=TTPS ;VD=            TTPSROW  Physics temperature tendency due to all-sky solar radiation heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTSCROW , 'VN=             N_TTSCROW ;ON=TTSC ;VD=          TTSCROW  Physics temperature tendency due to clear-sky solar radiation heating [K/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TTLCROW , 'VN=             N_TTLCROW ;ON=TTLC ;VD=        TTLCROW  Physics temperature tendency due to clear-sky thermal radiation heating [K/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined qprhsc
!
        call gesdict (n, nk,              N_QTPCROW , 'VN=             N_QTPCROW ;ON=QTPC ;VD=                QTPCROW  Physics specific humidity tendency due to deep convection [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPMROW , 'VN=             N_QTPMROW ;ON=QTPM ;VD=                 QTPMROW  Physics specific humidity tendency due to shallow mixing [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPPROW , 'VN=             N_QTPPROW ;ON=QTPP ;VD=     QTPPROW  Physics specific humidity tendency due to large- scale precipitation [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QTPVROW , 'VN=             N_QTPVROW ;ON=QTPV ;VD=             QTPVROW  Physics specific humidity tendency due to vertical diffusion [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
#endif
#if defined uprhsc
!
        call gesdict (n, nk,              N_UTPCROW , 'VN=             N_UTPCROW ;ON=UTPC ;VD=                                UTPCROW  Physics u-wind tendency due to deep convection [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPGROW , 'VN=             N_UTPGROW ;ON=UTPG ;VD=                   UTPGROW  Physics u-wind tendency due to orographic gravity wave drag [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPNROW , 'VN=             N_UTPNROW ;ON=UTPN ;VD=               UTPNROW  Physics u-wind tendency due to non-orographic gravity wave drag [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPSROW , 'VN=             N_UTPSROW ;ON=UTPS ;VD=                        UTPSROW  Physics u-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_UTPVROW , 'VN=             N_UTPVROW ;ON=UTPV ;VD=                             UTPVROW  Physics u-wind tendency due to vertical diffusion [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined vprhsc
!
        call gesdict (n, nk,              N_VTPCROW , 'VN=             N_VTPCROW ;ON=VTPC ;VD=                                VTPCROW  Physics v-wind tendency due to deep convection [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPGROW , 'VN=             N_VTPGROW ;ON=VTPG ;VD=                   VTPGROW  Physics v-wind tendency due to orographic gravity wave drag [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPNROW , 'VN=             N_VTPNROW ;ON=VTPN ;VD=               VTPNROW  Physics v-wind tendency due to non-orographic gravity wave drag [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPSROW , 'VN=             N_VTPSROW ;ON=VTPS ;VD=                        VTPSROW  Physics v-wind tendency due to roof-drag and/or sponge [m/sec2] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VTPVROW , 'VN=             N_VTPVROW ;ON=VTPV ;VD=                             VTPVROW  Physics v-wind tendency due to vertical diffusion [m/sec2] ;VS=sls                                ;VB=p1' )
#endif
#if defined xconsav
!
        call gesdict (n, nk,              N_XADDROW , 'VN=             N_XADDROW ;ON=PAxx ;VD=   XADDROW  Mean and variance of vertical integral of physics tracer sources/sinks [Kg/(m2-sec)] ;VS=row*'//               C_2_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPHROW , 'VN=             N_XTPHROW ;ON=PHxx ;VD=            XTPHROW  Mean and variance of vertical integral of tracer conservation [kg/(m2-sec)] ;VS=row*'//               C_2_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPFROW , 'VN=             N_XTPFROW ;ON=PFxx ;VD=                                   XTPFROW  Physics tracer tendency due to hole fillling [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xprhs
!
        call gesdict (n, nk,               N_XTPROW , 'VN=              N_XTPROW ;ON=PTxx ;VD=                                                   XTPROW  Total physics tracer tendency [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xprhsc
!
        call gesdict (n, nk,              N_XTPCROW , 'VN=             N_XTPCROW ;ON=PCxx ;VD=                                 XTPCROW  Physics tracer tendency due to deep convection [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPMROW , 'VN=             N_XTPMROW ;ON=PMxx ;VD=                                  XTPMROW  Physics tracer tendency due to shallow mixing [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPPROW , 'VN=             N_XTPPROW ;ON=PPxx ;VD=                        XTPPROW  Physics tracer tendency due to large-scale condensation [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
!
        call gesdict (n, nk,              N_XTPVROW , 'VN=             N_XTPVROW ;ON=PVxx ;VD=                              XTPVROW  Physics tracer tendency due to vertical diffusion [sec-1] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined xtraconv
!
        call gesdict (n, nk,               N_BCDROW , 'VN=              N_BCDROW ;ON= BCD ;VD=                                                            BCDROW  LCL for deep convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_BCSROW , 'VN=              N_BCSROW ;ON= BCS ;VD=                                                         BCSROW  LCL for shallow convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CAPEROW , 'VN=             N_CAPEROW ;ON=CAPE ;VD=                                           CAPEROW  Convective Available Potential Energy [J/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CDCBROW , 'VN=             N_CDCBROW ;ON=CDCB ;VD= CDCBROW  Counter for calculation of BCD and TCD (ie number of times a cloud has occurred since  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CINHROW , 'VN=             N_CINHROW ;ON=CINH ;VD=                                                    CINHROW  Convective Inhibition factor [J/Kg] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CSCBROW , 'VN=             N_CSCBROW ;ON=CSCB ;VD= CSCBROW  Counter for calculation of BCS and TCS (ie number of times a cloud has occurred since  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DMCROW , 'VN=              N_DMCROW ;ON= DMC ;VD=                                    DMCROW  Net deep convective mass flux (up-down) [Kg/(m2-sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCDROW , 'VN=             N_DMCDROW ;ON=DMCD ;VD=                                        DMCDROW  Downward deep convective mass flux [Kg/(m2-sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCUROW , 'VN=             N_DMCUROW ;ON=DMCU ;VD=                                          DMCUROW  Upward deep convective mass flux [Kg/(m2-sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SMCROW , 'VN=              N_SMCROW ;ON= SMC ;VD=                                 SMCROW  Net shallow convective mass flux (up-down) [Kg/(m2-sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCDROW , 'VN=              N_TCDROW ;ON= TCD ;VD=                                                      TCDROW  Cloud top for deep convection [Pa] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_TCSROW , 'VN=              N_TCSROW ;ON= TCS ;VD=                                                   TCSROW  Cloud top for shallow convection [Pa] ;VS=row                                ;VB=p1' )
#endif
#if defined xtrachem
!      REAL NOXDROW
!C
!
        call gesdict (n, nk,               N_DD4ROW , 'VN=              N_DD4ROW ;ON= DD4 ;VD=                                                       DD4ROW  SO2 dry deposition [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DOX4ROW , 'VN=             N_DOX4ROW ;ON=DOX4 ;VD=                                         DOX4ROW  Sulfate production in gas phase [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DOXDROW , 'VN=             N_DOXDROW ;ON=DOXD ;VD=                                 DOXDROW  Daytime oxidation of DMS via OH radical [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_ESDROW , 'VN=              N_ESDROW ;ON= ESD ;VD=                                                    ESDROW  Mineral dust emissions [kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFSROW , 'VN=             N_ESFSROW ;ON=ESFS ;VD=                                                ESFSROW  Sulfur surface emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAISROW , 'VN=             N_EAISROW ;ON=EAIS ;VD=                                               EAISROW  Sulfur aviation emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTSROW , 'VN=             N_ESTSROW ;ON=ESTS ;VD=                                                  ESTSROW  Sulfur stack emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFISROW , 'VN=             N_EFISROW ;ON=EFIS ;VD=                                                   EFISROW  Sulfur fire emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFBROW , 'VN=             N_ESFBROW ;ON=ESFB ;VD=                                          ESFBROW  Black carbon surface emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAIBROW , 'VN=             N_EAIBROW ;ON=EAIB ;VD=                                         EAIBROW  Black carbon aviation emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTBROW , 'VN=             N_ESTBROW ;ON=ESTB ;VD=                                            ESTBROW  Black carbon stack emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFIBROW , 'VN=             N_EFIBROW ;ON=EFIB ;VD=                                             EFIBROW  Black carbon fire emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESFOROW , 'VN=             N_ESFOROW ;ON=ESFO ;VD=                                        ESFOROW  Organic carbon surface emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EAIOROW , 'VN=             N_EAIOROW ;ON=EAIO ;VD=                                       EAIOROW  Organic carbon aviation emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESTOROW , 'VN=             N_ESTOROW ;ON=ESTO ;VD=                                          ESTOROW  Organic carbon stack emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EFIOROW , 'VN=             N_EFIOROW ;ON=EFIO ;VD=                                           EFIOROW  Organic carbon fire emissions [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDSLROW , 'VN=             N_EDSLROW ;ON=EDSL ;VD=                                         EDSLROW  DMS emissions from land sources [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EDSOROW , 'VN=             N_EDSOROW ;ON=EDSO ;VD=                                       EDSOROW  DMS emissions from marine sources [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESVCROW , 'VN=             N_ESVCROW ;ON=ESVC ;VD=                                    ESVCROW  Sulfur continuous volcanic emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ESVEROW , 'VN=             N_ESVEROW ;ON=ESVE ;VD=                                      ESVEROW  Sulfur eruptive volcanic emissions [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_NOXDROW , 'VN=             N_NOXDROW ;ON=NOXD ;VD=                               NOXDROW  Nightime oxidation of DMS via NO3 radical [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDD4ROW , 'VN=             N_WDD4ROW ;ON=WDD4 ;VD=                                  WDD4ROW  SO2 wet removal due to deep convection [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDL4ROW , 'VN=             N_WDL4ROW ;ON=WDL4 ;VD=                                WDL4ROW  SO2 wet removal due to stratiform clouds [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDS4ROW , 'VN=             N_WDS4ROW ;ON=WDS4 ;VD=                               WDS4ROW  SO2 wet removal due to shallow convection [KgS/(m2-sec)] ;VS=row                                ;VB=p1' )
#ifndef pla
!
        call gesdict (n, nk,               N_DDDROW , 'VN=              N_DDDROW ;ON= DDD ;VD=                                               DDDROW  Mineral dust dry deposition [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDBROW , 'VN=              N_DDBROW ;ON= DDB ;VD=                                               DDBROW  Black carbon dry deposition [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDOROW , 'VN=              N_DDOROW ;ON= DDO ;VD=                                            DDOROW  Organic carbon dry deposition [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DDSROW , 'VN=              N_DDSROW ;ON= DDS ;VD=                                                   DDSROW  Sea salt dry deposition [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLDROW , 'VN=             N_WDLDROW ;ON=WDLD ;VD=                        WDLDROW  Mineral dust wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLBROW , 'VN=             N_WDLBROW ;ON=WDLB ;VD=                        WDLBROW  Black carbon wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLOROW , 'VN=             N_WDLOROW ;ON=WDLO ;VD=                     WDLOROW  Organic carbon wet removal due to stratiform clouds [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDLSROW , 'VN=             N_WDLSROW ;ON=WDLS ;VD=                            WDLSROW  Sea salt wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDDROW , 'VN=             N_WDDDROW ;ON=WDDD ;VD=                          WDDDROW  Mineral dust wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDBROW , 'VN=             N_WDDBROW ;ON=WDDB ;VD=                          WDDBROW  Black carbon wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDOROW , 'VN=             N_WDDOROW ;ON=WDDO ;VD=                       WDDOROW  Organic carbon wet removal due to deep convection [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDDSROW , 'VN=             N_WDDSROW ;ON=WDDS ;VD=                              WDDSROW  Sea salt wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSDROW , 'VN=             N_WDSDROW ;ON=WDSD ;VD=                       WDSDROW  Mineral dust wet removal due to shallow convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSBROW , 'VN=             N_WDSBROW ;ON=WDSB ;VD=                       WDSBROW  Black carbon wet removal due to shallow convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSOROW , 'VN=             N_WDSOROW ;ON=WDSO ;VD=                    WDSOROW  Organic carbon wet removal due to shallow convection [KgC/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDSSROW , 'VN=             N_WDSSROW ;ON=WDSS ;VD=                            WDSSROW  Sea salt wet removal due to shallow convection [Kg/(m2-sec) ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DD6ROW , 'VN=              N_DD6ROW ;ON= DD6 ;VD=                                                       DD6ROW  Sulfate dry removal [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHDROW , 'VN=              N_PHDROW ;ON= PHD ;VD=                            PHDROW  PH of cloud water for deep convective clouds [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHLROW , 'VN=              N_PHLROW ;ON= PHL ;VD=                                PHLROW  PH of cloud water for large-scale clouds [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_PHSROW , 'VN=              N_PHSROW ;ON= PHS ;VD=                         PHSROW  PH of cloud water for shallow convective clouds [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDHPROW , 'VN=             N_SDHPROW ;ON=SDHP ;VD=           SDHPROW  Sulfate production in deep convection due to hydrogen peroxide [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDO3ROW , 'VN=             N_SDO3ROW ;ON=SDO3 ;VD=                       SDO3ROW  Sulfate production in deep convection due to ozone [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLHPROW , 'VN=             N_SLHPROW ;ON=SLHP ;VD=         SLHPROW  Sulfate production in stratiform clouds due to hydrogen peroxide [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SLO3ROW , 'VN=             N_SLO3ROW ;ON=SLO3 ;VD=                     SLO3ROW  Sulfate production in stratiform clouds due to ozone [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSHPROW , 'VN=             N_SSHPROW ;ON=SSHP ;VD=        SSHPROW  Sulfate production in shallow convection due to hydrogen peroxide [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSO3ROW , 'VN=             N_SSO3ROW ;ON=SSO3 ;VD=                    SSO3ROW  Sulfate production in shallow convection due to ozone [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDD6ROW , 'VN=             N_WDD6ROW ;ON=WDD6 ;VD=                               WDD6ROW  Sulfate wet removal due to deep convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDL6ROW , 'VN=             N_WDL6ROW ;ON=WDL6 ;VD=                             WDL6ROW  Sulfate wet removal due to stratiform clouds [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WDS6ROW , 'VN=             N_WDS6ROW ;ON=WDS6 ;VD=                            WDS6ROW  Sulfate wet removal due to shallow convection [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
#endif
#endif
#if (defined(pla) && defined(pam))
!
        call gesdict (n, nk,              N_SSLDROW , 'VN=             N_SSLDROW ;ON=SSLD ;VD=                                                                    SSLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RESSROW , 'VN=             N_RESSROW ;ON=RESS ;VD=                                                                    RESSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VESSROW , 'VN=             N_VESSROW ;ON=VESS ;VD=                                                                    VESSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DSLDROW , 'VN=             N_DSLDROW ;ON=DSLD ;VD=                                                                    DSLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REDSROW , 'VN=             N_REDSROW ;ON=REDS ;VD=                                                                    REDSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEDSROW , 'VN=             N_VEDSROW ;ON=VEDS ;VD=                                                                    VEDSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCLDROW , 'VN=             N_BCLDROW ;ON=BCLD ;VD=                                                                    BCLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REBCROW , 'VN=             N_REBCROW ;ON=REBC ;VD=                                                                    REBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEBCROW , 'VN=             N_VEBCROW ;ON=VEBC ;VD=                                                                    VEBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OCLDROW , 'VN=             N_OCLDROW ;ON=OCLD ;VD=                                                                    OCLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REOCROW , 'VN=             N_REOCROW ;ON=REOC ;VD=                                                                    REOCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEOCROW , 'VN=             N_VEOCROW ;ON=VEOC ;VD=                                                                    VEOCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_AMLDROW , 'VN=             N_AMLDROW ;ON=AMLD ;VD=                                                                    AMLDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_REAMROW , 'VN=             N_REAMROW ;ON=REAM ;VD=                                                                    REAMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEAMROW , 'VN=             N_VEAMROW ;ON=VEAM ;VD=                                                                    VEAMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FR1ROW , 'VN=              N_FR1ROW ;ON= FR1 ;VD=                                                                     FR1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FR2ROW , 'VN=              N_FR2ROW ;ON= FR2 ;VD=                                                                     FR2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZCDNROW , 'VN=             N_ZCDNROW ;ON=ZCDN ;VD=                                                                    ZCDNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCICROW , 'VN=             N_BCICROW ;ON=BCIC ;VD=                                                                    BCICROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OEDNROW , 'VN=             N_OEDNROW ;ON=OExx ;VD=                                                                    OEDNROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OERCROW , 'VN=             N_OERCROW ;ON=OExx ;VD=                                                                    OERCROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OIDNROW , 'VN=             N_OIDNROW ;ON=OI01 ;VD=                                                                    OIDNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OIRCROW , 'VN=             N_OIRCROW ;ON=OI02 ;VD=                                                                    OIRCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SVVBROW , 'VN=             N_SVVBROW ;ON=S100 ;VD=                                                                    SVVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PSVVROW , 'VN=             N_PSVVROW ;ON=S101 ;VD=                                                                    PSVVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SVMBROW , 'VN=             N_SVMBROW ;ON=S2xx ;VD=                                                                    SVMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SVCBROW , 'VN=             N_SVCBROW ;ON=S3xx ;VD=                                                                    SVCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNVBROW , 'VN=             N_PNVBROW ;ON=P1xx ;VD=                                                                    PNVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNMBROW , 'VN=             N_PNMBROW ;ON=P3xx ;VD=                                                                    PNMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PNCBROW , 'VN=             N_PNCBROW ;ON=P4xx ;VD=                                                                    PNCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSVBROW , 'VN=             N_PSVBROW ;ON=P2xx ;VD=                                                                    PSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSMBROW , 'VN=             N_PSMBROW ;ON=P5xx ;VD=                                                                    PSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PSCBROW , 'VN=             N_PSCBROW ;ON=P6xx ;VD=                                                                    PSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNVBROW , 'VN=             N_QNVBROW ;ON=Q1xx ;VD=                                                                    QNVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNMBROW , 'VN=             N_QNMBROW ;ON=Q3xx ;VD=                                                                    QNMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QNCBROW , 'VN=             N_QNCBROW ;ON=Q4xx ;VD=                                                                    QNCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSVBROW , 'VN=             N_QSVBROW ;ON=Q2xx ;VD=                                                                    QSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSMBROW , 'VN=             N_QSMBROW ;ON=Q5xx ;VD=                                                                    QSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QSCBROW , 'VN=             N_QSCBROW ;ON=Q6xx ;VD=                                                                    QSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QGVBROW , 'VN=             N_QGVBROW ;ON=G100 ;VD=                                                                    QGVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QGMBROW , 'VN=             N_QGMBROW ;ON=G2xx ;VD=                                                                    QGMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QGCBROW , 'VN=             N_QGCBROW ;ON=G3xx ;VD=                                                                    QGCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QDVBROW , 'VN=             N_QDVBROW ;ON=D100 ;VD=                                                                    QDVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_QDMBROW , 'VN=             N_QDMBROW ;ON=D2xx ;VD=                                                                    QDMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_QDCBROW , 'VN=             N_QDCBROW ;ON=D3xx ;VD=                                                                    QDCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONVBROW , 'VN=             N_ONVBROW ;ON=O1xx ;VD=                                                                    ONVBROW  Description [units] ;VS=sls*'//               C_ISAINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONMBROW , 'VN=             N_ONMBROW ;ON=O3xx ;VD=                                                                    ONMBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_ONCBROW , 'VN=             N_ONCBROW ;ON=O4xx ;VD=                                                                    ONCBROW  Description [units] ;VS=sls*'//        C_ISAINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSVBROW , 'VN=             N_OSVBROW ;ON=O6xx ;VD=                                                                    OSVBROW  Description [units] ;VS=sls*'//         C_ISAINTT_KINTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSMBROW , 'VN=             N_OSMBROW ;ON=O5xx ;VD=                                                                    OSMBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OSCBROW , 'VN=             N_OSCBROW ;ON=O6xx ;VD=                                                                    OSCBROW  Description [units] ;VS=sls*'//  C_ISAINTT_KINTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OGVBROW , 'VN=             N_OGVBROW ;ON=H100 ;VD=                                                                    OGVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OGMBROW , 'VN=             N_OGMBROW ;ON=H2xx ;VD=                                                                    OGMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_OGCBROW , 'VN=             N_OGCBROW ;ON=H3xx ;VD=                                                                    OGCBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEVBROW , 'VN=             N_DEVBROW ;ON=DEVB ;VD=                                                                    DEVBROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PDEVROW , 'VN=             N_PDEVROW ;ON=PDEV ;VD=                                                                    PDEVROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEMBROW , 'VN=             N_DEMBROW ;ON=Dxxx ;VD=                                                                    DEMBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DECBROW , 'VN=             N_DECBROW ;ON=Dxxx ;VD=                                                                    DECBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DIVBROW , 'VN=             N_DIVBROW ;ON=DIVB ;VD=                                                                    DIVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PDIVROW , 'VN=             N_PDIVROW ;ON=PDIV ;VD=                                                                    PDIVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DIMBROW , 'VN=             N_DIMBROW ;ON=Dxxx ;VD=                                                                    DIMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DICBROW , 'VN=             N_DICBROW ;ON=Dxxx ;VD=                                                                    DICBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_REVBROW , 'VN=             N_REVBROW ;ON=Rxxx ;VD=                                                                    REVBROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_PREVROW , 'VN=             N_PREVROW ;ON=Rxxx ;VD=                                                                    PREVROW  Description [units] ;VS=sls*'//                 C_KEXTT//' ;VB=p1' )
!
        call gesdict (n, nk,              N_REMBROW , 'VN=             N_REMBROW ;ON=Rxxx ;VD=                                                                    REMBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RECBROW , 'VN=             N_RECBROW ;ON=Rxxx ;VD=                                                                    RECBROW  Description [units] ;VS=sls*'//          C_KEXTT_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RIVBROW , 'VN=             N_RIVBROW ;ON=RIVB ;VD=                                                                    RIVBROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PRIVROW , 'VN=             N_PRIVROW ;ON=PRIV ;VD=                                                                    PRIVROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RIMBROW , 'VN=             N_RIMBROW ;ON=Rxxx ;VD=                                                                    RIMBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_RICBROW , 'VN=             N_RICBROW ;ON=Rxxx ;VD=                                                                    RICBROW  Description [units] ;VS=sls*'//                C_NRMFLD//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SULIROW , 'VN=             N_SULIROW ;ON=SULI ;VD=                                                                    SULIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSUIROW , 'VN=             N_RSUIROW ;ON=RSUI ;VD=                                                                    RSUIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSUIROW , 'VN=             N_VSUIROW ;ON=VSUI ;VD=                                                                    VSUIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1SUROW , 'VN=             N_F1SUROW ;ON=F1SU ;VD=                                                                    F1SUROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2SUROW , 'VN=             N_F2SUROW ;ON=F2SU ;VD=                                                                    F2SUROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_BCLIROW , 'VN=             N_BCLIROW ;ON=BCLI ;VD=                                                                    BCLIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RBCIROW , 'VN=             N_RBCIROW ;ON=RBCI ;VD=                                                                    RBCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCIROW , 'VN=             N_VBCIROW ;ON=VBCI ;VD=                                                                    VBCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1BCROW , 'VN=             N_F1BCROW ;ON=F1BC ;VD=                                                                    F1BCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2BCROW , 'VN=             N_F2BCROW ;ON=F2BC ;VD=                                                                    F2BCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OCLIROW , 'VN=             N_OCLIROW ;ON=OCLI ;VD=                                                                    OCLIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ROCIROW , 'VN=             N_ROCIROW ;ON=ROCI ;VD=                                                                    ROCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOCIROW , 'VN=             N_VOCIROW ;ON=VOCI ;VD=                                                                    VOCIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F1OCROW , 'VN=             N_F1OCROW ;ON=F1OC ;VD=                                                                    F1OCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_F2OCROW , 'VN=             N_F2OCROW ;ON=F2OC ;VD=                                                                    F2OCROW  Description [units] ;VS=sls                                ;VB=p1' )
#if defined (xtrapla1)
!
        call gesdict (n, nk,              N_SNCNROW , 'VN=             N_SNCNROW ;ON=SNCN ;VD=                                                                    SNCNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SSUNROW , 'VN=             N_SSUNROW ;ON=SSUN ;VD=                                                                    SSUNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SCNDROW , 'VN=             N_SCNDROW ;ON=SCND ;VD=                                                                    SCNDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SGSPROW , 'VN=             N_SGSPROW ;ON=SGSP ;VD=                                                                    SGSPROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CCNROW , 'VN=              N_CCNROW ;ON= CCN ;VD=                                                                     CCNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC02ROW , 'VN=             N_CC02ROW ;ON=CC02 ;VD=                                                                    CC02ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC04ROW , 'VN=             N_CC04ROW ;ON=CC04 ;VD=                                                                    CC04ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC08ROW , 'VN=             N_CC08ROW ;ON=CC08 ;VD=                                                                    CC08ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CC16ROW , 'VN=             N_CC16ROW ;ON=CC16 ;VD=                                                                    CC16ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CCNEROW , 'VN=             N_CCNEROW ;ON=CCNE ;VD=                                                                    CCNEROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACASROW , 'VN=             N_ACASROW ;ON=ACAS ;VD=                                                                    ACASROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACOAROW , 'VN=             N_ACOAROW ;ON=ACOA ;VD=                                                                    ACOAROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACBCROW , 'VN=             N_ACBCROW ;ON=ACBC ;VD=                                                                    ACBCROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACSSROW , 'VN=             N_ACSSROW ;ON=ACSS ;VD=                                                                    ACSSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ACMDROW , 'VN=             N_ACMDROW ;ON=ACMD ;VD=                                                                    ACMDROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_NTROW , 'VN=               N_NTROW ;ON= N00 ;VD=                                                                      NTROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_N20ROW , 'VN=              N_N20ROW ;ON= N20 ;VD=                                                                     N20ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_N50ROW , 'VN=              N_N50ROW ;ON= N50 ;VD=                                                                     N50ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_N100ROW , 'VN=             N_N100ROW ;ON=N100 ;VD=                                                                    N100ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_N200ROW , 'VN=             N_N200ROW ;ON=N200 ;VD=                                                                    N200ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,                N_WTROW , 'VN=               N_WTROW ;ON= W00 ;VD=                                                                      WTROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_W20ROW , 'VN=              N_W20ROW ;ON= W20 ;VD=                                                                     W20ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_W50ROW , 'VN=              N_W50ROW ;ON= W50 ;VD=                                                                     W50ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_W100ROW , 'VN=             N_W100ROW ;ON=W100 ;VD=                                                                    W100ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_W200ROW , 'VN=             N_W200ROW ;ON=W200 ;VD=                                                                    W200ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RCRIROW , 'VN=             N_RCRIROW ;ON=RCRI ;VD=                                                                    RCRIROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SUPSROW , 'VN=             N_SUPSROW ;ON=SUPS ;VD=                                                                    SUPSROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_HENRROW , 'VN=             N_HENRROW ;ON=HENR ;VD=                                                                    HENRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_O3FRROW , 'VN=             N_O3FRROW ;ON=O3FR ;VD=                                                                    O3FRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,            N_H2O2FRROW , 'VN=           N_H2O2FRROW ;ON=HPFR ;VD=                                                                  H2O2FRROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_WPARROW , 'VN=             N_WPARROW ;ON=WPAR ;VD=                                                                    WPARROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PM25ROW , 'VN=             N_PM25ROW ;ON=PM25 ;VD=                                                                    PM25ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_PM10ROW , 'VN=             N_PM10ROW ;ON=PM10 ;VD=                                                                    PM10ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DM25ROW , 'VN=             N_DM25ROW ;ON=DM25 ;VD=                                                                    DM25ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DM10ROW , 'VN=             N_DM10ROW ;ON=DM10 ;VD=                                                                    DM10ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VNCNROW , 'VN=             N_VNCNROW ;ON=VNCN ;VD=                                                                    VNCNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASNROW , 'VN=             N_VASNROW ;ON=VASN ;VD=                                                                    VASNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCDROW , 'VN=             N_VSCDROW ;ON=VSCD ;VD=                                                                    VSCDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VGSPROW , 'VN=             N_VGSPROW ;ON=VGSP ;VD=                                                                    VGSPROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAEROW , 'VN=             N_VOAEROW ;ON=VOAE ;VD=                                                                    VOAEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCEROW , 'VN=             N_VBCEROW ;ON=VBCE ;VD=                                                                    VBCEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASEROW , 'VN=             N_VASEROW ;ON=VASE ;VD=                                                                    VASEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDEROW , 'VN=             N_VMDEROW ;ON=VMDE ;VD=                                                                    VMDEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSEROW , 'VN=             N_VSSEROW ;ON=VSSE ;VD=                                                                    VSSEROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAWROW , 'VN=             N_VOAWROW ;ON=VOAW ;VD=                                                                    VOAWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCWROW , 'VN=             N_VBCWROW ;ON=VBCW ;VD=                                                                    VBCWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASWROW , 'VN=             N_VASWROW ;ON=VASW ;VD=                                                                    VASWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDWROW , 'VN=             N_VMDWROW ;ON=VMDW ;VD=                                                                    VMDWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSWROW , 'VN=             N_VSSWROW ;ON=VSSW ;VD=                                                                    VSSWROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOADROW , 'VN=             N_VOADROW ;ON=VOAD ;VD=                                                                    VOADROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCDROW , 'VN=             N_VBCDROW ;ON=VBCD ;VD=                                                                    VBCDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASDROW , 'VN=             N_VASDROW ;ON=VASD ;VD=                                                                    VASDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDDROW , 'VN=             N_VMDDROW ;ON=VMDD ;VD=                                                                    VMDDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSDROW , 'VN=             N_VSSDROW ;ON=VSSD ;VD=                                                                    VSSDROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOAGROW , 'VN=             N_VOAGROW ;ON=VOAG ;VD=                                                                    VOAGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCGROW , 'VN=             N_VBCGROW ;ON=VBCG ;VD=                                                                    VBCGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASGROW , 'VN=             N_VASGROW ;ON=VASG ;VD=                                                                    VASGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDGROW , 'VN=             N_VMDGROW ;ON=VMDG ;VD=                                                                    VMDGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSGROW , 'VN=             N_VSSGROW ;ON=VSSG ;VD=                                                                    VSSGROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VOACROW , 'VN=             N_VOACROW ;ON=VOAC ;VD=                                                                    VOACROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VBCCROW , 'VN=             N_VBCCROW ;ON=VBCC ;VD=                                                                    VBCCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASCROW , 'VN=             N_VASCROW ;ON=VASC ;VD=                                                                    VASCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMDCROW , 'VN=             N_VMDCROW ;ON=VMDC ;VD=                                                                    VMDCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSSCROW , 'VN=             N_VSSCROW ;ON=VSSC ;VD=                                                                    VSSCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VASIROW , 'VN=             N_VASIROW ;ON=VASI ;VD=                                                                    VASIROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS1ROW , 'VN=             N_VAS1ROW ;ON=VAS1 ;VD=                                                                    VAS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS2ROW , 'VN=             N_VAS2ROW ;ON=VAS2 ;VD=                                                                    VAS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAS3ROW , 'VN=             N_VAS3ROW ;ON=VAS3 ;VD=                                                                    VAS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCCNROW , 'VN=             N_VCCNROW ;ON=VCCN ;VD=                                                                    VCCNROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCNEROW , 'VN=             N_VCNEROW ;ON=VCNE ;VD=                                                                    VCNEROW  Description [units] ;VS=row                                ;VB=p1' )
#endif
#if defined (xtrapla2)
!
        call gesdict (n, nk,              N_CORNROW , 'VN=             N_CORNROW ;ON=CORN ;VD=                                                                    CORNROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CORMROW , 'VN=             N_CORMROW ;ON=CORM ;VD=                                                                    CORMROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN1ROW , 'VN=             N_RSN1ROW ;ON=RSN1 ;VD=                                                                    RSN1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM1ROW , 'VN=             N_RSM1ROW ;ON=RSM1 ;VD=                                                                    RSM1ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN2ROW , 'VN=             N_RSN2ROW ;ON=RSN2 ;VD=                                                                    RSN2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM2ROW , 'VN=             N_RSM2ROW ;ON=RSM2 ;VD=                                                                    RSM2ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSN3ROW , 'VN=             N_RSN3ROW ;ON=RSN3 ;VD=                                                                    RSN3ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RSM3ROW , 'VN=             N_RSM3ROW ;ON=RSM3 ;VD=                                                                    RSM3ROW  Description [units] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SDNUROW , 'VN=             N_SDNUROW ;ON=SNxx ;VD=                                                                    SDNUROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDMAROW , 'VN=             N_SDMAROW ;ON=SMxx ;VD=                                                                    SDMAROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDACROW , 'VN=             N_SDACROW ;ON=SAxx ;VD=                                                                    SDACROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDCOROW , 'VN=             N_SDCOROW ;ON=SCxx ;VD=                                                                    SDCOROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSSNROW , 'VN=             N_SSSNROW ;ON=N1xx ;VD=                                                                    SSSNROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMDNROW , 'VN=             N_SMDNROW ;ON=N2xx ;VD=                                                                    SMDNROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIANROW , 'VN=             N_SIANROW ;ON=N3xx ;VD=                                                                    SIANROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSSMROW , 'VN=             N_SSSMROW ;ON=M1xx ;VD=                                                                    SSSMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMDMROW , 'VN=             N_SMDMROW ;ON=M2xx ;VD=                                                                    SMDMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SEWMROW , 'VN=             N_SEWMROW ;ON=M3xx ;VD=                                                                    SEWMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SSUMROW , 'VN=             N_SSUMROW ;ON=M4xx ;VD=                                                                    SSUMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SOCMROW , 'VN=             N_SOCMROW ;ON=M5xx ;VD=                                                                    SOCMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SBCMROW , 'VN=             N_SBCMROW ;ON=M6xx ;VD=                                                                    SBCMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIWMROW , 'VN=             N_SIWMROW ;ON=M7xx ;VD=                                                                    SIWMROW  Description [units] ;VS=sls*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SDVLROW , 'VN=             N_SDVLROW ;ON=SIxx ;VD=                                                                    SDVLROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN1ROW , 'VN=             N_VRN1ROW ;ON=VRN1 ;VD=                                                                    VRN1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM1ROW , 'VN=             N_VRM1ROW ;ON=VRM1 ;VD=                                                                    VRM1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN2ROW , 'VN=             N_VRN2ROW ;ON=VRN2 ;VD=                                                                    VRN2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM2ROW , 'VN=             N_VRM2ROW ;ON=VRM2 ;VD=                                                                    VRM2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRN3ROW , 'VN=             N_VRN3ROW ;ON=VRN3 ;VD=                                                                    VRN3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRM3ROW , 'VN=             N_VRM3ROW ;ON=VRM3 ;VD=                                                                    VRM3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFAROW , 'VN=             N_DEFAROW ;ON=DEFA ;VD=                                                                    DEFAROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFCROW , 'VN=             N_DEFCROW ;ON=DEFC ;VD=                                                                    DEFCROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DMACROW , 'VN=             N_DMACROW ;ON=MAxx ;VD=                                                                    DMACROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DMCOROW , 'VN=             N_DMCOROW ;ON=MCxx ;VD=                                                                    DMCOROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DNACROW , 'VN=             N_DNACROW ;ON=NAxx ;VD=                                                                    DNACROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DNCOROW , 'VN=             N_DNCOROW ;ON=NCxx ;VD=                                                                    DNCOROW  Description [units] ;VS=row*'//                C_ISDUST//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFXROW , 'VN=             N_DEFXROW ;ON=EFxx ;VD=                                                                    DEFXROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
        call gesdict (n, nk,              N_DEFNROW , 'VN=             N_DEFNROW ;ON=ENxx ;VD=                                                                    DEFNROW  Description [units] ;VS=row*'//                C_ISDIAG//' ;VB=p1' )
!
!C * NOT CURRENTLY USED FOR OUTPUT OR RESTART
!
!
        call gesdict (n, nk,              N_TNSSROW , 'VN=             N_TNSSROW ;ON=TNSS ;VD=                                                      TNSSROW  total number for sea salt [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TNMDROW , 'VN=             N_TNMDROW ;ON=TNMD ;VD=                                                  TNMDROW  total number for mineral dust [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TNIAROW , 'VN=             N_TNIAROW ;ON=TNIA ;VD=                                      TNIAROW  total number for internally mixed aerosol [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMSSROW , 'VN=             N_TMSSROW ;ON=TMSS ;VD=                                                      TMSSROW  total number for sea salt [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMMDROW , 'VN=             N_TMMDROW ;ON=TMMD ;VD=                                                    TMMDROW  total mass for mineral dust [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMOCROW , 'VN=             N_TMOCROW ;ON=TMOC ;VD=                                                  TMOCROW  total mass for organic carbon [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMBCROW , 'VN=             N_TMBCROW ;ON=TMBC ;VD=                                                    TMBCROW  total mass for black carbon [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_TMSPROW , 'VN=             N_TMSPROW ;ON=TMSP ;VD=                                                TMSPROW  total mass for annonia sulphate [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SNSSROW , 'VN=             N_SNSSROW ;ON=SNSS ;VD=                                          SNSSROW  number size distribution for sea salt [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SNMDROW , 'VN=             N_SNMDROW ;ON=SNMD ;VD=                                           SNMDROW  number size distribution for mineral [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SNIAROW , 'VN=             N_SNIAROW ;ON=SNIA ;VD=                          SNIAROW  number size distribution for internally mixed aerosol [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMSSROW , 'VN=             N_SMSSROW ;ON=SMSS ;VD=                                            SMSSROW  mass size distribution for sea salt [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMMDROW , 'VN=             N_SMMDROW ;ON=SMMD ;VD=                                        SMMDROW  mass size distribution for mineral dust [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMOCROW , 'VN=             N_SMOCROW ;ON=SMOC ;VD=                                      SMOCROW  mass size distribution for organic carbon [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMBCROW , 'VN=             N_SMBCROW ;ON=SMOC ;VD=                                        SMBCROW  mass size distribution for black carbon [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SMSPROW , 'VN=             N_SMSPROW ;ON=SMSP ;VD=                                    SMSPROW  mass size distribution for annonia sulphate [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SIWHROW , 'VN=             N_SIWHROW ;ON=SIWH ;VD=                                            SIWHROW  water for internally mixed aerosols [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
!
        call gesdict (n, nk,              N_SEWHROW , 'VN=             N_SEWHROW ;ON=SEWH ;VD=                                            SEWHROW  water for externally mixed aerosols [units] ;VS=row*'//                C_ISDNUM//' ;VB=p1' )
#endif
#endif
#if defined xtrals
!      REAL MLTIROW,MLTSROW
!
        call gesdict (n, nk,               N_AGGROW , 'VN=              N_AGGROW ;ON= AGG ;VD=                                          AGGROW  Aggregation of cloud ice to snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_AUTROW , 'VN=              N_AUTROW ;ON= AUT ;VD=                              AUTROW  Autoconversion of cloud liquid water to rain [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_CNDROW , 'VN=              N_CNDROW ;ON= CND ;VD=                                              CNDROW  Condensation and evaporation [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_DEPROW , 'VN=              N_DEPROW ;ON= DEP ;VD=                                                   DEPROW  Removal and sublimation [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_EVPROW , 'VN=              N_EVPROW ;ON= EVP ;VD=                                     EVPROW  Evaporation of rain water (clear-sky) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRHROW , 'VN=              N_FRHROW ;ON= FRH ;VD=                                          FRHROW  Homogeneous freezing(T ? 238.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRKROW , 'VN=              N_FRKROW ;ON= FRK ;VD=                    FRKROW  Stochastic/heterogeneous freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FRSROW , 'VN=              N_FRSROW ;ON= FRS ;VD=                                     FRSROW  Contact freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_MLTIROW , 'VN=             N_MLTIROW ;ON=MLTI ;VD=                                         MLTIROW  Melting of cloud ice(T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_MLTSROW , 'VN=             N_MLTSROW ;ON=MLTS ;VD=                                              MLTSROW  Melting of snow(T ? 273.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RACLROW , 'VN=             N_RACLROW ;ON=RACL ;VD=                                         RACLROW  Accretion of cloud water by rain [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RAINROW , 'VN=             N_RAINROW ;ON=RAIN ;VD=                       RAINROW  Rainfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SACIROW , 'VN=             N_SACIROW ;ON=SACI ;VD=                                           SACIROW  Accretion of cloud ice by snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SACLROW , 'VN=             N_SACLROW ;ON=SACL ;VD=                                         SACLROW  Accretion of cloud water by snow [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SNOWROW , 'VN=             N_SNOWROW ;ON=SNOW ;VD=                       SNOWROW  Snowfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,               N_SUBROW , 'VN=              N_SUBROW ;ON= SUB ;VD=                                          SUBROW  Sublimation of snow (T ? 275.16) [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SEDIROW , 'VN=             N_SEDIROW ;ON=SEDI ;VD=                                           SEDIROW  Ice crystal sedimentation rate [(Kg/Kg)/sec] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLIQROW , 'VN=             N_RLIQROW ;ON=RLIQ ;VD= RLIQROW  Average effective radius of non-precipitating liquid cloud particles over save period  ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RICEROW , 'VN=             N_RICEROW ;ON=RICE ;VD= RICEROW  Average effective radius of non-precipitating ice cloud particles over save period [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLNCROW , 'VN=             N_RLNCROW ;ON= LNC ;VD=             RLNCROW  Average liquid cloud droplet number concentration over save period [1/m^3] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLIQROW , 'VN=             N_CLIQROW ;ON=CLIQ ;VD=                                CLIQROW  Average liquid cloud amount over save period [fraction] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICEROW , 'VN=             N_CICEROW ;ON=CICE ;VD=                                   CICEROW  Average ice cloud amount [fraction] over save period ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLIQROL , 'VN=             N_RLIQROL ;ON=RLQL ;VD=         RLIQROL  Instantaneous effective radius of non-precipitating liquid cloud particles [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RICEROL , 'VN=             N_RICEROL ;ON=RICL ;VD=            RICEROL  Instantaneous effective radius of non-precipitating ice cloud particles [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RLNCROL , 'VN=             N_RLNCROL ;ON=LNCL ;VD=                        RLNCROL  Instantaneous liquid cloud droplet number concentration [1/m^3] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CLIQROL , 'VN=             N_CLIQROL ;ON=CLQL ;VD=                                           CLIQROL  Instantaneous liquid cloud amount [fraction] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_CICEROL , 'VN=             N_CICEROL ;ON=CICL ;VD=                                              CICEROL  Instantaneous ice cloud amount [fraction] ;VS=sls                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_VAGGROW , 'VN=             N_VAGGROW ;ON=VAGG ;VD=                                                 VAGGROW  Vertical integral of AGG [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VAUTROW , 'VN=             N_VAUTROW ;ON=VAUT ;VD=                                                 VAUTROW  Vertical integral of AUT [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VCNDROW , 'VN=             N_VCNDROW ;ON=VCND ;VD=                                                 VCNDROW  Vertical integral of CND [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VDEPROW , 'VN=             N_VDEPROW ;ON=VDEP ;VD=                                                 VDEPROW  Vertical integral of DEP [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VEVPROW , 'VN=             N_VEVPROW ;ON=VEVP ;VD=                                                 VEVPROW  Vertical integral of EVP [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRHROW , 'VN=             N_VFRHROW ;ON=VFRH ;VD=                                                 VFRHROW  Vertical integral of FRH [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRKROW , 'VN=             N_VFRKROW ;ON=VFRK ;VD=                                                 VFRKROW  Vertical integral of FRK [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VFRSROW , 'VN=             N_VFRSROW ;ON=VFRS ;VD=                                                 VFRSROW  Vertical integral of FRS [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMLIROW , 'VN=             N_VMLIROW ;ON=VMLI ;VD=                                                VMLIROW  Vertical integral of MLTI [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VMLSROW , 'VN=             N_VMLSROW ;ON=VMLS ;VD=                                                VMLSROW  Vertical integral of MLTS [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VRCLROW , 'VN=             N_VRCLROW ;ON=VRCL ;VD=                                                VRCLROW  Vertical integral of RACL [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCIROW , 'VN=             N_VSCIROW ;ON=VSCI ;VD=                                                VSCIROW  Vertical integral of SACI [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSCLROW , 'VN=             N_VSCLROW ;ON=VSCL ;VD=                                                VSCLROW  Vertical integral of SACL [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VSUBROW , 'VN=             N_VSUBROW ;ON=VSUB ;VD=                                                 VSUBROW  Vertical integral of SUB [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_VSEDIROW , 'VN=            N_VSEDIROW ;ON=VSED ;VD=                                               VSEDIROW  Vertical integral of SEDI [Kg/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RELIQROW , 'VN=            N_RELIQROW ;ON=RELL ;VD= RELIQROW  Average cloud top effective radius of non-precipitating liquid cloud particle over sa ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REICEROW , 'VN=            N_REICEROW ;ON=RELI ;VD= REICEROW  Average cloud top effective radius of non-precipitating ice cloud particle over save  ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDLIQROW , 'VN=           N_CLDLIQROW ;ON=CLDL ;VD=                            CLDLIQROW  Average liquid cloud fraction over save period [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDICEROW , 'VN=           N_CLDICEROW ;ON=CLDI ;VD=                               CLDICEROW  Average ice cloud fraction over save period [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CTLNCROW , 'VN=            N_CTLNCROW ;ON=CTLN ;VD= CTLNCROW  Average liquid cloud droplet number contentration at cloud top over save period [1/m^ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CLLNCROW , 'VN=            N_CLLNCROW ;ON=CLLN ;VD= CLLNCROW  Average vertically integrated liquid cloud droplet number concentration over save per ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_RELIQROL , 'VN=            N_RELIQROL ;ON=RLLL ;VD= RELIQROL  Instantaneous cloud top effective radius of non-precipitating liquid cloud particle [ ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_REICEROL , 'VN=            N_REICEROL ;ON=RILL ;VD=  REICEROL  Instantaneous cloud top effective radius of non-precipitating ice cloud particle [m] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDLIQROL , 'VN=           N_CLDLIQROL ;ON=CLLL ;VD=                                       CLDLIQROL  Instantaneous liquid cloud fraction [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,            N_CLDICEROL , 'VN=           N_CLDICEROL ;ON=CILL ;VD=                                          CLDICEROL  Instantaneous ice cloud fraction [fraction] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CTLNCROL , 'VN=            N_CTLNCROL ;ON=CTNL ;VD=          CTLNCROL  Instantaneous liquid cloud droplet number contentration at cloud top [1/m^3] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,             N_CLLNCROL , 'VN=            N_CLLNCROL ;ON=CVNL ;VD= CLLNCROL  Instantaneous vertically integrated liquid cloud droplet number concentration [1/m^2] ;VS=row                                ;VB=p1' )
!
#endif
#if defined (aodpth)
!C
!
        call gesdict (n, nk,              N_EXB1ROW , 'VN=             N_EXB1ROW ;ON=EXB1 ;VD=                                                                    EXB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB2ROW , 'VN=             N_EXB2ROW ;ON=EXB2 ;VD=                                                                    EXB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB3ROW , 'VN=             N_EXB3ROW ;ON=EXB3 ;VD=                                                                    EXB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB4ROW , 'VN=             N_EXB4ROW ;ON=EXB4 ;VD=                                                                    EXB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB5ROW , 'VN=             N_EXB5ROW ;ON=EXB5 ;VD=                                                                    EXB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXBTROW , 'VN=             N_EXBTROW ;ON=EXBT ;VD=                                                                    EXBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB1ROW , 'VN=             N_ODB1ROW ;ON=ODB1 ;VD=                                                                    ODB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB2ROW , 'VN=             N_ODB2ROW ;ON=ODB2 ;VD=                                                                    ODB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB3ROW , 'VN=             N_ODB3ROW ;ON=ODB3 ;VD=                                                                    ODB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB4ROW , 'VN=             N_ODB4ROW ;ON=ODB4 ;VD=                                                                    ODB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB5ROW , 'VN=             N_ODB5ROW ;ON=ODB5 ;VD=                                                                    ODB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBTROW , 'VN=             N_ODBTROW ;ON=ODBT ;VD=                                                                    ODBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBVROW , 'VN=             N_ODBVROW ;ON=ODBV ;VD=                                                                    ODBVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB1ROW , 'VN=             N_OFB1ROW ;ON=OFB1 ;VD=                                                                    OFB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB2ROW , 'VN=             N_OFB2ROW ;ON=OFB2 ;VD=                                                                    OFB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB3ROW , 'VN=             N_OFB3ROW ;ON=OFB3 ;VD=                                                                    OFB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB4ROW , 'VN=             N_OFB4ROW ;ON=OFB4 ;VD=                                                                    OFB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB5ROW , 'VN=             N_OFB5ROW ;ON=OFB5 ;VD=                                                                    OFB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFBTROW , 'VN=             N_OFBTROW ;ON=OFBT ;VD=                                                                    OFBTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB1ROW , 'VN=             N_ABB1ROW ;ON=ABB1 ;VD=                                                                    ABB1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB2ROW , 'VN=             N_ABB2ROW ;ON=ABB2 ;VD=                                                                    ABB2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB3ROW , 'VN=             N_ABB3ROW ;ON=ABB3 ;VD=                                                                    ABB3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB4ROW , 'VN=             N_ABB4ROW ;ON=ABB4 ;VD=                                                                    ABB4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB5ROW , 'VN=             N_ABB5ROW ;ON=ABB5 ;VD=                                                                    ABB5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABBTROW , 'VN=             N_ABBTROW ;ON=ABBT ;VD=                                                                    ABBTROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXB1ROL , 'VN=             N_EXB1ROL ;ON=EX1L ;VD=                                                                    EXB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB2ROL , 'VN=             N_EXB2ROL ;ON=EX2L ;VD=                                                                    EXB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB3ROL , 'VN=             N_EXB3ROL ;ON=EX3L ;VD=                                                                    EXB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB4ROL , 'VN=             N_EXB4ROL ;ON=EX4L ;VD=                                                                    EXB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXB5ROL , 'VN=             N_EXB5ROL ;ON=EX5L ;VD=                                                                    EXB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXBTROL , 'VN=             N_EXBTROL ;ON=EXTL ;VD=                                                                    EXBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB1ROL , 'VN=             N_ODB1ROL ;ON=OD1L ;VD=                                                                    ODB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB2ROL , 'VN=             N_ODB2ROL ;ON=OD2L ;VD=                                                                    ODB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB3ROL , 'VN=             N_ODB3ROL ;ON=OD3L ;VD=                                                                    ODB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB4ROL , 'VN=             N_ODB4ROL ;ON=OD4L ;VD=                                                                    ODB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODB5ROL , 'VN=             N_ODB5ROL ;ON=OD5L ;VD=                                                                    ODB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBTROL , 'VN=             N_ODBTROL ;ON=ODTL ;VD=                                                                    ODBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODBVROL , 'VN=             N_ODBVROL ;ON=ODVL ;VD=                                                                    ODBVROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB1ROL , 'VN=             N_OFB1ROL ;ON=OF1L ;VD=                                                                    OFB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB2ROL , 'VN=             N_OFB2ROL ;ON=OF2L ;VD=                                                                    OFB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB3ROL , 'VN=             N_OFB3ROL ;ON=OF3L ;VD=                                                                    OFB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB4ROL , 'VN=             N_OFB4ROL ;ON=OF4L ;VD=                                                                    OFB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFB5ROL , 'VN=             N_OFB5ROL ;ON=OF5L ;VD=                                                                    OFB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFBTROL , 'VN=             N_OFBTROL ;ON=OFTL ;VD=                                                                    OFBTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB1ROL , 'VN=             N_ABB1ROL ;ON=AB1L ;VD=                                                                    ABB1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB2ROL , 'VN=             N_ABB2ROL ;ON=AB2L ;VD=                                                                    ABB2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB3ROL , 'VN=             N_ABB3ROL ;ON=AB3L ;VD=                                                                    ABB3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB4ROL , 'VN=             N_ABB4ROL ;ON=AB4L ;VD=                                                                    ABB4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABB5ROL , 'VN=             N_ABB5ROL ;ON=AB5L ;VD=                                                                    ABB5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABBTROL , 'VN=             N_ABBTROL ;ON=ABTL ;VD=                                                                    ABBTROL  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXS1ROW , 'VN=             N_EXS1ROW ;ON=EXS1 ;VD=                                                                    EXS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS2ROW , 'VN=             N_EXS2ROW ;ON=EXS2 ;VD=                                                                    EXS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS3ROW , 'VN=             N_EXS3ROW ;ON=EXS3 ;VD=                                                                    EXS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS4ROW , 'VN=             N_EXS4ROW ;ON=EXS4 ;VD=                                                                    EXS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS5ROW , 'VN=             N_EXS5ROW ;ON=EXS5 ;VD=                                                                    EXS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXSTROW , 'VN=             N_EXSTROW ;ON=EXST ;VD=                                                                    EXSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS1ROW , 'VN=             N_ODS1ROW ;ON=ODS1 ;VD=                                                                    ODS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS2ROW , 'VN=             N_ODS2ROW ;ON=ODS2 ;VD=                                                                    ODS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS3ROW , 'VN=             N_ODS3ROW ;ON=ODS3 ;VD=                                                                    ODS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS4ROW , 'VN=             N_ODS4ROW ;ON=ODS4 ;VD=                                                                    ODS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS5ROW , 'VN=             N_ODS5ROW ;ON=ODS5 ;VD=                                                                    ODS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSTROW , 'VN=             N_ODSTROW ;ON=ODST ;VD=                                                                    ODSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSVROW , 'VN=             N_ODSVROW ;ON=ODSV ;VD=                                                                    ODSVROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS1ROW , 'VN=             N_OFS1ROW ;ON=OFS1 ;VD=                                                                    OFS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS2ROW , 'VN=             N_OFS2ROW ;ON=OFS2 ;VD=                                                                    OFS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS3ROW , 'VN=             N_OFS3ROW ;ON=OFS3 ;VD=                                                                    OFS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS4ROW , 'VN=             N_OFS4ROW ;ON=OFS4 ;VD=                                                                    OFS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS5ROW , 'VN=             N_OFS5ROW ;ON=OFS5 ;VD=                                                                    OFS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSTROW , 'VN=             N_OFSTROW ;ON=OFST ;VD=                                                                    OFSTROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS1ROW , 'VN=             N_ABS1ROW ;ON=ABS1 ;VD=                                                                    ABS1ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS2ROW , 'VN=             N_ABS2ROW ;ON=ABS2 ;VD=                                                                    ABS2ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS3ROW , 'VN=             N_ABS3ROW ;ON=ABS3 ;VD=                                                                    ABS3ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS4ROW , 'VN=             N_ABS4ROW ;ON=ABS4 ;VD=                                                                    ABS4ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS5ROW , 'VN=             N_ABS5ROW ;ON=ABS5 ;VD=                                                                    ABS5ROW  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABSTROW , 'VN=             N_ABSTROW ;ON=ABST ;VD=                                                                    ABSTROW  Description [units] ;VS=row                                ;VB=p1' )
!C
!
        call gesdict (n, nk,              N_EXS1ROL , 'VN=             N_EXS1ROL ;ON=E1XL ;VD=                                                                    EXS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS2ROL , 'VN=             N_EXS2ROL ;ON=E2XL ;VD=                                                                    EXS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS3ROL , 'VN=             N_EXS3ROL ;ON=E3XL ;VD=                                                                    EXS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS4ROL , 'VN=             N_EXS4ROL ;ON=E4XL ;VD=                                                                    EXS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXS5ROL , 'VN=             N_EXS5ROL ;ON=E5XL ;VD=                                                                    EXS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_EXSTROL , 'VN=             N_EXSTROL ;ON=ETXL ;VD=                                                                    EXSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS1ROL , 'VN=             N_ODS1ROL ;ON=O1DL ;VD=                                                                    ODS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS2ROL , 'VN=             N_ODS2ROL ;ON=O2DL ;VD=                                                                    ODS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS3ROL , 'VN=             N_ODS3ROL ;ON=O3DL ;VD=                                                                    ODS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS4ROL , 'VN=             N_ODS4ROL ;ON=O4DL ;VD=                                                                    ODS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODS5ROL , 'VN=             N_ODS5ROL ;ON=O5DL ;VD=                                                                    ODS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSTROL , 'VN=             N_ODSTROL ;ON=OTDL ;VD=                                                                    ODSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ODSVROL , 'VN=             N_ODSVROL ;ON=OVDL ;VD=                                                                    ODSVROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS1ROL , 'VN=             N_OFS1ROL ;ON=O1FL ;VD=                                                                    OFS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS2ROL , 'VN=             N_OFS2ROL ;ON=O2FL ;VD=                                                                    OFS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS3ROL , 'VN=             N_OFS3ROL ;ON=O3FL ;VD=                                                                    OFS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS4ROL , 'VN=             N_OFS4ROL ;ON=O4FL ;VD=                                                                    OFS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFS5ROL , 'VN=             N_OFS5ROL ;ON=O5FL ;VD=                                                                    OFS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_OFSTROL , 'VN=             N_OFSTROL ;ON=OTFL ;VD=                                                                    OFSTROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS1ROL , 'VN=             N_ABS1ROL ;ON=A1BL ;VD=                                                                    ABS1ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS2ROL , 'VN=             N_ABS2ROL ;ON=A2BL ;VD=                                                                    ABS2ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS3ROL , 'VN=             N_ABS3ROL ;ON=A3BL ;VD=                                                                    ABS3ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS4ROL , 'VN=             N_ABS4ROL ;ON=A4BL ;VD=                                                                    ABS4ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABS5ROL , 'VN=             N_ABS5ROL ;ON=A5BL ;VD=                                                                    ABS5ROL  Description [units] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ABSTROL , 'VN=             N_ABSTROL ;ON=ATBL ;VD=                                                                    ABSTROL  Description [units] ;VS=row                                ;VB=p1' )
!C
#endif
#if defined use_cosp
!! COSP INPUT
!
        call gesdict (n, nk,              N_RMIXROW , 'VN=             N_RMIXROW ;ON=RMIX ;VD=                                                      RMIXROW  RAIN MIXING RATIO [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMIXROW , 'VN=             N_SMIXROW ;ON=SMIX ;VD=                                                      SMIXROW  SNOW MIXING RATIO [dimensionless] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_RREFROW , 'VN=             N_RREFROW ;ON=RREF ;VD=                                                     RREFROW  RAIN EFFECTIVE PARTICLE RADIUS [m] ;VS=sls                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SREFROW , 'VN=             N_SREFROW ;ON=SREF ;VD=                                                     SREFROW  SNOW EFFECTIVE PARTICLE RADIUS [m] ;VS=sls                                ;VB=p1' )
#endif
#if defined (xtradust)
!
        call gesdict (n, nk,              N_DUWDROW , 'VN=             N_DUWDROW ;ON=DUWD ;VD=                                    DUWDROW  Wind speed used to calculate dust emissions [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DUSTROW , 'VN=             N_DUSTROW ;ON=DUST ;VD=                            DUSTROW  Friction velocity used to calculate dust emissions [cm/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_DUTHROW , 'VN=             N_DUTHROW ;ON=DUTH ;VD=                  DUTHROW  Threshold friction velocity in calculation of dust emissions [cm/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_USMKROW , 'VN=             N_USMKROW ;ON=USMK ;VD= USMKROW  Likelyhood of friction velocity exceeding threshold in dust emission scheme [dimension ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FALLROW , 'VN=             N_FALLROW ;ON=FALL ;VD=                                                  FALLROW  Total dust emission flux [g/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_FA10ROW , 'VN=             N_FA10ROW ;ON=FA10 ;VD=                   FA10ROW  Dust emission flux for particles smaller than 10 micron [g/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FA2ROW , 'VN=              N_FA2ROW ;ON= FA2 ;VD=                    FA2ROW   Dust emission flux for particles smaller than 2 micron [g/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,               N_FA1ROW , 'VN=              N_FA1ROW ;ON= FA1 ;VD=                    FA1ROW   Dust emission flux for particles smaller than 1 micron [g/(m2-sec)] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_GUSTROW , 'VN=             N_GUSTROW ;ON=GUST ;VD=                            GUSTROW  Gustiness factor enhancement for surface wind speed [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_ZSPDROW , 'VN=             N_ZSPDROW ;ON=ZSPD ;VD=                      ZSPDROW  Surface wind speed including gustiness factor enhancement [m/sec] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_VGFRROW , 'VN=             N_VGFRROW ;ON=VGFR ;VD=                                     VGFRROW  Vegetation fraction in grid square [dimensionless] ;VS=row                                ;VB=p1' )
!
        call gesdict (n, nk,              N_SMFRROW , 'VN=             N_SMFRROW ;ON=SMFR ;VD=                                  SMFRROW  Soil moisture fraction in grid square [dimensionless] ;VS=row                                ;VB=p1' )
#endif
#if defined x01
!
        call gesdict (n, nk,               N_X01ROW , 'VN=              N_X01ROW ;ON=X1xx ;VD=                                       X01ROW  Physics tracer field #1 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x02
!
        call gesdict (n, nk,               N_X02ROW , 'VN=              N_X02ROW ;ON=X2xx ;VD=                                       X02ROW  Physics tracer field #2 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x03
!
        call gesdict (n, nk,               N_X03ROW , 'VN=              N_X03ROW ;ON=X3xx ;VD=                                       X03ROW  Physics tracer field #3 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x04
!
        call gesdict (n, nk,               N_X04ROW , 'VN=              N_X04ROW ;ON=X4xx ;VD=                                       X04ROW  Physics tracer field #4 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x05
!
        call gesdict (n, nk,               N_X05ROW , 'VN=              N_X05ROW ;ON=X5xx ;VD=                                       X05ROW  Physics tracer field #5 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x06
!
        call gesdict (n, nk,               N_X06ROW , 'VN=              N_X06ROW ;ON=X6xx ;VD=                                       X06ROW  Physics tracer field #6 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x07
!
        call gesdict (n, nk,               N_X07ROW , 'VN=              N_X07ROW ;ON=X7xx ;VD=                                       X07ROW  Physics tracer field #7 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x08
!
        call gesdict (n, nk,               N_X08ROW , 'VN=              N_X08ROW ;ON=X8xx ;VD=                                       X08ROW  Physics tracer field #8 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
#if defined x09
!
        call gesdict (n, nk,               N_X09ROW , 'VN=              N_X09ROW ;ON=X9xx ;VD=                                       X09ROW  Physics tracer field #9 specified by user [Kg/Kg] ;VS=sls*'//                 C_NTRAC//' ;VB=p1' )
#endif
!!$OMP THREADPRIVATE (/ROW/)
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

! BUS ENT
        call gesdict (n, nk, allwen  , 'VN=ALLWEN      ;ON=ALLW ;VD=NEAR-IR SURFACE ALBEDO, USED ONLY TO SET CSAL(2:4)           ;VS=row               ;VB=e1; IN=ALLW ' )
        call gesdict (n, nk, alswen  , 'VN=ALSWEN      ;ON=ALSW ;VD=VISIBLE SURFACE ALBEDO, USED ONLY TO SET CSAL(1)             ;VS=row               ;VB=e1; IN=ALSW ' )

        call gesdict (n, nk, hno3en  , 'VN=HNO3EN      ;ON=N3EN ;VD=ENT HNO3 CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=N3EN ' )
        call gesdict (n, nk, h2o2en  , 'VN=H2O2EN      ;ON=O2EN ;VD=ENT H2O2 CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=O2EN ' )
        call gesdict (n, nk, nh3en   , 'VN=NH3EN       ;ON=H3EN ;VD=ENT NH3  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=H3EN ' )
        call gesdict (n, nk, nh4en   , 'VN=NH4EN       ;ON=H4EN ;VD=ENT NH4  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=H4EN ' )
        call gesdict (n, nk, no3en   , 'VN=NO4EN       ;ON=NOEN ;VD=ENT NO3  CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=NOEN ' )
        call gesdict (n, nk, ohen    , 'VN=OHEN        ;ON=OHEN ;VD=ENT OH   CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=OHEN ' )
        call gesdict (n, nk, o3en    , 'VN=O3EN        ;ON=O3EN ;VD=ENT O3   CONCENTRATION (VMR)             ;VS=row*'//N_NK//'    ;VB=p1; IN=O3EN ' )

! BUS DYN
        call gesdict (n, nk, gz_plus , 'VN=PW_GZ:P     ;ON=GZT  ;VD=geopotential at t+dt on momentum levels                      ;VS=slb               ;VB=d1;IN=GZ')
        call gesdict (n, nk, gz_moins, 'VN=PW_GZ:M     ;ON=GZM  ;VD=geopotential at t-dt on momentum levels                      ;VS=slb               ;VB=d1' )

        call gesdict (n, nk, humoins , 'VN=TR/hu:M     ;ON=H8   ;VD=specific humidity at t-dt                                    ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, huphytd , 'VN=phytd_hu    ;ON=QPHY ;VD=total Q tendency due to physics                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, huplus  , 'VN=TR/hu:P     ;ON=UH   ;VD=specific humidity at t+dt                                    ;VS=sls               ;VB=d1;IN=HU')


        call gesdict (n, nk, sigm    , 'VN=PW_PM:M     ;ON=SL   ;VD=local sigma values                                           ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, sigt    , 'VN=PW_PT:M     ;ON=SIGT ;VD=sigma thermo values                                          ;VS=sls               ;VB=d1' )

        call gesdict (n, nk, tmoins  , 'VN=PW_TT:M     ;ON=T8   ;VD=temperature at t-dt                                          ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, tphytd  , 'VN=phytd_tt    ;ON=TPHY ;VD=total T tendency due to physics                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, tplus   , 'VN=PW_TT:P     ;ON=2T   ;VD=temperature at t+dt                                          ;VS=sls               ;VB=d1;IN=TT')

        call gesdict (n, nk, umoins  , 'VN=PW_UU:M     ;ON=U8   ;VD=wind speed along-x at t-dt                                   ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, uphytd  , 'VN=phytd_uu    ;ON=UPHY ;VD=total U tendency due to physics                              ;VS=slb               ;VB=v1' )
        call gesdict (n, nk, uplus   , 'VN=PW_UU:P     ;ON=UP   ;VD=wind speed along-x at t+dt                                   ;VS=slb               ;VB=d1;IN=UU')

        call gesdict (n, nk, vmoins  , 'VN=PW_VV:M     ;ON=V8   ;VD=wind speed along-y at t-dt                                   ;VS=slb               ;VB=d1' )
        call gesdict (n, nk, vphytd  , 'VN=phytd_vv    ;ON=VPHY ;VD=total V tendency due to physics                              ;VS=slb               ;VB=v1' )
        call gesdict (n, nk, vplus   , 'VN=PW_VV:P     ;ON=VP   ;VD=wind speed along-y at t+dt                                   ;VS=slb               ;VB=d1;IN=VV')
        call gesdict (n, nk, wplus   , 'VN=PW_WZ:P     ;ON=WP  ;VD=wind speed along-z at t+dt                                    ;VS=sls               ;VB=d1; IN=WW')

        call gesdict (n, nk, me_moins,     'VN=PW_ME:M      ;ON=MEM ;VD=driver topography at t-dt                      ;VS=row                    ;VB=d1')
        call gesdict (n, nk, p0_moins,     'VN=PW_P0:M      ;ON=P0M ;VD=driver surface pressure at t-dt                ;VS=row                    ;VB=d1')

        call gesdict (n, nk, dlat    , 'VN=dlat        ;ON=LA   ;VD=latitude                                                     ;VS=row               ;VB=p1' )
        call gesdict (n, nk, dlon    , 'VN=dlon        ;ON=LO   ;VD=longitude                                                    ;VS=row               ;VB=p1' )
        call gesdict (n, nk, dxdy    , 'VN=dxdy        ;ON=DX   ;VD=area of each model grid tile                                 ;VS=row               ;VB=p1' )
        call gesdict (n, nk, tdmask  , 'VN=tdmask      ;ON=BUMP ;VD=Horizontal weight for tendency application                   ;VS=row               ;VB=p1' )

        call gesdict (n, nk, ssamoins , 'VN=TR/ssa:M   ;ON=TRM1  ;VD=advective tracer number 1 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ssaphytd, 'VN=phytd_ssa   ;ON=TRT1  ;VD=advective tracer tendency number 1                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ssaplus , 'VN=TR/ssa:P    ;ON=TRP1  ;VD=advective tracer number 1 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, sscmoins , 'VN=TR/ssc:M   ;ON=TRM2  ;VD=advective tracer number 2 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, sscphytd, 'VN=phytd_ssc   ;ON=TRT2  ;VD=advective tracer tendency number 2                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, sscplus , 'VN=TR/ssc:P    ;ON=TRP2  ;VD=advective tracer number 2 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, duamoins , 'VN=TR/dua:M   ;ON=TRM3  ;VD=advective tracer number 3 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, duaphytd, 'VN=phytd_dua   ;ON=TRT3  ;VD=advective tracer tendency number 3                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, duaplus , 'VN=TR/dua:P    ;ON=TRP3  ;VD=advective tracer number 3 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, ducmoins , 'VN=TR/duc:M   ;ON=TRM4  ;VD=advective tracer number 4 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ducphytd, 'VN=phytd_duc   ;ON=TRT4  ;VD=advective tracer tendency number 4                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ducplus , 'VN=TR/duc:P    ;ON=TRP4  ;VD=advective tracer number 4 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, dmsmoins , 'VN=TR/dms:M   ;ON=TRM5  ;VD=advective tracer number 5 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, dmsphytd, 'VN=phytd_dms   ;ON=TRT5  ;VD=advective tracer tendency number 5                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, dmsplus , 'VN=TR/dms:P    ;ON=TRP5  ;VD=advective tracer number 5 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, so2moins , 'VN=TR/so2:M   ;ON=TRM6  ;VD=advective tracer number 6 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, so2phytd, 'VN=phytd_so2   ;ON=TRT6  ;VD=advective tracer tendency number 6                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, so2plus , 'VN=TR/so2:P    ;ON=TRP6  ;VD=advective tracer number 6 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, so4moins , 'VN=TR/so4:M   ;ON=TRM7  ;VD=advective tracer number 7 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, so4phytd, 'VN=phytd_so4   ;ON=TRT7  ;VD=advective tracer tendency number 7                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, so4plus , 'VN=TR/so4:P    ;ON=TRP7  ;VD=advective tracer number 7 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, bcomoins , 'VN=TR/bco:M   ;ON=TRM8  ;VD=advective tracer number 8 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, bcophytd, 'VN=phytd_bco   ;ON=TRT8  ;VD=advective tracer tendency number 8                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, bcoplus , 'VN=TR/bco:P    ;ON=TRP8  ;VD=advective tracer number 8 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, bcymoins , 'VN=TR/bcy:M   ;ON=TRM9  ;VD=advective tracer number 9 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, bcyphytd, 'VN=phytd_bcy   ;ON=TRT9  ;VD=advective tracer tendency number 9                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, bcyplus , 'VN=TR/bcy:P    ;ON=TRP9  ;VD=advective tracer number 9 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, ocomoins , 'VN=TR/oco:M   ;ON=TRMA  ;VD=advective tracer number 10 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ocophytd, 'VN=phytd_oco   ;ON=TRTA  ;VD=advective tracer tendency number 10                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ocoplus , 'VN=TR/oco:P    ;ON=TRPA  ;VD=advective tracer number 10 at t+dt                                    ;VS=sls               ;VB=d1')

        call gesdict (n, nk, ocymoins , 'VN=TR/ocy:M   ;ON=TRMB  ;VD=advective tracer number 11 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, ocyphytd, 'VN=phytd_ocy   ;ON=TRTB  ;VD=advective tracer tendency number 11                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, ocyplus , 'VN=TR/ocy:P    ;ON=TRPB  ;VD=advective tracer number 11 at t+dt                                    ;VS=sls               ;VB=d1')

#if defined (carbon)
        call gesdict (n, nk, co2moins , 'VN=TR/co2:M   ;ON=TRMC  ;VD=advective tracer number 12 at t-dt                                   ;VS=sls               ;VB=d1' )
        call gesdict (n, nk, co2phytd, 'VN=phytd_co2   ;ON=TRTC  ;VD=advective tracer tendency number 12                              ;VS=sls               ;VB=v1' )
        call gesdict (n, nk, co2plus , 'VN=TR/co2:P    ;ON=TRPC  ;VD=advective tracer number 12 at t+dt                                    ;VS=sls               ;VB=d1')
#endif

        call gesdict (n, nk, lwc     , 'VN=LWC         ;ON=LWC  ;VD=non advective tracer number 1 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, iwc     , 'VN=IWC         ;ON=IWC  ;VD=non advective tracer number 2 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, hpo     , 'VN=HPO         ;ON=HPO  ;VD=non advective tracer number 3 ;VS=sls               ;VB=p1' )
        call gesdict (n, nk, H2O     , 'VN=H2O         ;ON=H2O  ;VD=non advective tracer number 4 ;VS=sls               ;VB=p1' )

        call gesdict (n, nk, seed1      , 'VN=RSEED1          ;ON=SED1   ;VD=random seed number 1                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seed2      , 'VN=RSEED2          ;ON=SED2   ;VD=random seed number 2                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seed3      , 'VN=RSEED3          ;ON=SED3   ;VD=random seed number 3                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seed4      , 'VN=RSEED4          ;ON=SED4   ;VD=random seed number 4                                                ;VS=row               ;VB=d1')

        call gesdict (n, nk, seedt      , 'VN=RSEEDT          ;ON=SEDT   ;VD=random seed number total                                                ;VS=row*4               ;VB=p1' )
                              
        return

     End Subroutine phybusinit

!!$OMP THREADPRIVATE (/ROW/)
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
