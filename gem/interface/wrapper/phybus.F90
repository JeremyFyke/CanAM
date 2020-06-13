!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module phybus
   public
   save

   real, pointer :: entbus(:,:) => null()
   real, pointer :: dynbus(:,:) => null()
   real, pointer :: perbus(:,:) => null()
   real, pointer :: volbus(:,:) => null()

!                                                                               

        integer :: ALMCW               =0
        integer :: ALMXW               =0
        integer :: CICW                =0
        integer :: CLCVW               =0
        integer :: CLDW                =0
        integer :: CLWW                =0
        integer :: CSALL               =0
        integer :: CSALT               =0
        integer :: CVARW               =0
        integer :: CVMCW               =0
        integer :: CVSGW               =0
        integer :: H2O2L               =0
        integer :: H2O2W               =0
        integer :: HNO3L               =0
        integer :: HNO3W               =0
        integer :: HRLW                =0
        integer :: HRSW                =0
        integer :: NH3L                =0
        integer :: NH3W                =0
        integer :: NH4L                =0
        integer :: NH4W                =0
        integer :: NO3L                =0
        integer :: NO3W                =0
        integer :: O3L                 =0
        integer :: O3W                 =0
        integer :: O3CL                =0
        integer :: O3CW                =0
        integer :: OHL                 =0
        integer :: OHW                 =0
        integer :: OMETW               =0
        integer :: OZL                 =0
        integer :: OZW                 =0
        integer :: QWF0L               =0
        integer :: QWFML               =0
        integer :: RHW                 =0
        integer :: SALBL               =0
        integer :: SALBT               =0
        integer :: SCDNW               =0
        integer :: SCLFW               =0
        integer :: SLWCW               =0
        integer :: SO4CL               =0
        integer :: SO4CW               =0
        integer :: TACNW               =0
        integer :: WRKAL               =0
        integer :: WRKBL               =0
        integer :: ZDETW               =0
        integer :: SFRCL               =0
        integer :: ALTIW               =0
!                                                                               
        integer :: ALPHW               =0
        integer :: BEGIL               =0
        integer :: BEGOL               =0
        integer :: BEGW                =0
        integer :: BWGOL               =0
        integer :: BWGW                =0
        integer :: CBGOW               =0
        integer :: CBMFL               =0
        integer :: CHFXW               =0
        integer :: CICTL               =0
        integer :: CICTW               =0
        integer :: CLBL                =0
        integer :: CLDTL               =0
        integer :: CLDTW               =0
        integer :: CLDOL               =0
        integer :: CLDOW               =0
        integer :: CLWTL               =0
        integer :: CLWTW               =0
        integer :: CQFXW               =0
        integer :: CSBL                =0
        integer :: CSDL                =0
        integer :: CSFL                =0
        integer :: CSZL                =0
        integer :: DELTW               =0
        integer :: DMSOL               =0
        integer :: DMSOW               =0
        integer :: EDMSL               =0
        integer :: EDMSW               =0
        integer :: EMISW               =0
        integer :: EMIST               =0
        integer :: ENVW                =0
        integer :: FDLCW               =0
        integer :: FDLCL               =0
        integer :: FDLL                =0
        integer :: FDLW                =0
        integer :: FLAKW               =0
        integer :: FLAML               =0
        integer :: FLAMW               =0
        integer :: FLANW               =0
        integer :: FLANL               =0
        integer :: FLGCW               =0
        integer :: FLGW                =0
        integer :: FLGL                =0
        integer :: FLNDW               =0
        integer :: FMIW                =0
        integer :: FSAML               =0
        integer :: FSAMW               =0
        integer :: FSANW               =0
        integer :: FSANL               =0
        integer :: FSDCW               =0
        integer :: FSDL                =0
        integer :: FSDW                =0
        integer :: FSFL                =0
        integer :: FSGCW               =0
        integer :: FSGL                =0
        integer :: FSGW                =0
        integer :: FSIL                =0
        integer :: FSLOL               =0
        integer :: FSLOW               =0
        integer :: FSOW                =0
        integer :: FSOL                =0
        integer :: FSRW                =0
        integer :: FSRL                =0
        integer :: FSRCW               =0
        integer :: FSRCL               =0
        integer :: FSSCW               =0
        integer :: FSSW                =0
        integer :: FSVL                =0
        integer :: FSVW                =0
        integer :: FSDBL               =0
        integer :: FSFBL               =0
        integer :: CSDBL               =0
        integer :: CSFBL               =0
        integer :: FSSBL               =0
        integer :: FSSCBL              =0
        integer :: GAMW                =0
        integer :: GCW                 =0
        integer :: GTAW                =0
        integer :: GTL                 =0
        integer :: GTM                 =0
        integer :: GTW                 =0
        integer :: GTT                 =0
        integer :: HFLIL               =0
        integer :: HFLW                =0
        integer :: HFSW                =0
        integer :: HSEAL               =0
        integer :: LICNW               =0
        integer :: MASKW               =0
        integer :: OBEGL               =0
        integer :: OBWGL               =0
        integer :: OFSGL               =0
        integer :: OLRW                =0
        integer :: OLRL                =0
        integer :: OLRCL               =0
        integer :: OLRCW               =0
        integer :: PARL                =0
        integer :: PBLHW               =0
        integer :: PBLTW               =0
        integer :: PCHFW               =0
        integer :: PCPCW               =0
        integer :: PCPW                =0
        integer :: PHISW               =0
        integer :: PLHFW               =0
        integer :: PMSLL               =0
        integer :: PSAW                =0
        integer :: PSIW                =0
        integer :: PHIW                =0
        integer :: FTXW                =0
        integer :: FTYW                =0
        integer :: TDXW                =0
        integer :: TDYW                =0
        integer :: FTEW                =0
        integer :: FTWW                =0
        integer :: FNYW                =0
        integer :: TDNXW               =0
        integer :: TDNYW               =0
        integer :: RHGW                =0
        integer :: PWATM               =0
        integer :: PWATW               =0
        integer :: QFSW                =0
        integer :: QFXW                =0
        integer :: QTPFM               =0
        integer :: QTPHM               =0
        integer :: QTPTM               =0
        integer :: RAINSL              =0
        integer :: RESW                =0
        integer :: SICNL               =0
        integer :: SICNM               =0
        integer :: SICNW               =0
        integer :: SICL                =0
        integer :: SICM                =0
        integer :: SICW                =0
        integer :: SIGXW               =0
        integer :: SNORO               =0
        integer :: SNOW                =0
        integer :: SNOT                =0
        integer :: SNOWSL              =0
        integer :: SQW                 =0
        integer :: SRHW                =0
        integer :: SRHNW               =0
        integer :: SRHXW               =0
        integer :: STMNW               =0
        integer :: STMXW               =0
        integer :: STW                 =0
        integer :: SUW                 =0
        integer :: SVW                 =0
        integer :: SWAW                =0
        integer :: SWAL                =0
        integer :: SWXW                =0
        integer :: SWXUW               =0
        integer :: SWXVW               =0
        integer :: TCVW                =0
        integer :: TFXW                =0
        integer :: UFSL                =0
        integer :: UFSW                =0
        integer :: VFSL                =0
        integer :: VFSW                =0
                                                                                
!QMW        integer :: ISEEDW              =0
                                                                                
!                                                                               
!     * EMISSIONS.                                                              
!                                                                               
        integer :: EOSTW               =0
        integer :: EOSTL               =0
!                                                                               
        integer :: ESCVW               =0
        integer :: EHCVW               =0
        integer :: ESEVW               =0
        integer :: EHEVW               =0
!                                                                               
#ifndef transient_aerosol_emissions                                           
        integer :: EBWAW               =0
        integer :: EBWAL               =0
        integer :: EOWAW               =0
        integer :: EOWAL               =0
        integer :: ESWAW               =0
        integer :: ESWAL               =0
!                                                                               
        integer :: EBBTW               =0
        integer :: EOBTW               =0
        integer :: EBFTW               =0
        integer :: EOFTW               =0
!                                                                               
        integer :: ESDTW               =0
        integer :: ESITW               =0
        integer :: ESSTW               =0
        integer :: ESOTW               =0
        integer :: ESPTW               =0
        integer :: ESRTW               =0
#endif                                                                          
#if defined (transient_aerosol_emissions)                                       
        integer :: FBBCW               =0
        integer :: FBBCL               =0
        integer :: FAIRW               =0
        integer :: FAIRL               =0
#if defined (emists)                                                            
        integer :: SAIRW               =0
        integer :: SSFCW               =0
        integer :: SBIOW               =0
        integer :: SSHIW               =0
        integer :: SSTKW               =0
        integer :: SFIRW               =0
        integer :: SAIRL               =0
        integer :: SSFCL               =0
        integer :: SBIOL               =0
        integer :: SSHIL               =0
        integer :: SSTKL               =0
        integer :: SFIRL               =0
        integer :: OAIRW               =0
        integer :: OSFCW               =0
        integer :: OBIOW               =0
        integer :: OSHIW               =0
        integer :: OSTKW               =0
        integer :: OFIRW               =0
        integer :: OAIRL               =0
        integer :: OSFCL               =0
        integer :: OBIOL               =0
        integer :: OSHIL               =0
        integer :: OSTKL               =0
        integer :: OFIRL               =0
        integer :: BAIRW               =0
        integer :: BSFCW               =0
        integer :: BBIOW               =0
        integer :: BSHIW               =0
        integer :: BSTKW               =0
        integer :: BFIRW               =0
        integer :: BAIRL               =0
        integer :: BSFCL               =0
        integer :: BBIOL               =0
        integer :: BSHIL               =0
        integer :: BSTKL               =0
        integer :: BFIRL               =0
#endif                                                                          
#endif                                                                          
#if defined (pla)                                                               
#if defined (pfrc)                                                              
        integer :: AMLDFW              =0
        integer :: AMLDFL              =0
        integer :: REAMFW              =0
        integer :: REAMFL              =0
        integer :: VEAMFW              =0
        integer :: VEAMFL              =0
        integer :: FR1FW               =0
        integer :: FR1FL               =0
        integer :: FR2FW               =0
        integer :: FR2FL               =0
        integer :: SSLDFW              =0
        integer :: SSLDFL              =0
        integer :: RESSFW              =0
        integer :: RESSFL              =0
        integer :: VESSFW              =0
        integer :: VESSFL              =0
        integer :: DSLDFW              =0
        integer :: DSLDFL              =0
        integer :: REDSFW              =0
        integer :: REDSFL              =0
        integer :: VEDSFW              =0
        integer :: VEDSFL              =0
        integer :: BCLDFW              =0
        integer :: BCLDFL              =0
        integer :: REBCFW              =0
        integer :: REBCFL              =0
        integer :: VEBCFW              =0
        integer :: VEBCFL              =0
        integer :: OCLDFW              =0
        integer :: OCLDFL              =0
        integer :: REOCFW              =0
        integer :: REOCFL              =0
        integer :: VEOCFW              =0
        integer :: VEOCFL              =0
        integer :: ZCDNFW              =0
        integer :: ZCDNFL              =0
        integer :: BCICFW              =0
        integer :: BCICFL              =0
        integer :: BCDPFW              =0
        integer :: BCDPFL              =0
#endif                                                                          
#endif                                                                          
!                                                                               
!     * GENERAL TRACER ARRAYS.                                                  
!                                                                               
        integer :: XFSW                =0
        integer :: XSFXL               =0
        integer :: XSFXW               =0
        integer :: XSRFL               =0
        integer :: XSRFW               =0
        integer :: XTPFM               =0
        integer :: XTPHM               =0
        integer :: XTPTM               =0
        integer :: XTVIW               =0
        integer :: XTVIM               =0
        integer :: XWF0L               =0
        integer :: XWFML               =0
!                                                                               
!     * LAND SURFACE SCHEME ARRAYS.                                             
!                                                                               
        integer :: ALICT               =0
        integer :: ALVCT               =0
        integer :: CLAYT               =0
        integer :: CMAST               =0
        integer :: DZGW                =0
        integer :: FCANT               =0
        integer :: GFLXW               =0
        integer :: HFCGW               =0
        integer :: HMFGW               =0
        integer :: LAMNT               =0
        integer :: LAMXT               =0
        integer :: LNZ0T               =0
        integer :: ORGMT               =0
        integer :: PORGW               =0
        integer :: FCAPW               =0
        integer :: DLZWT               =0
        integer :: PORGT               =0
        integer :: THFCT               =0
        integer :: THLWT               =0
        integer :: THRT                =0
        integer :: THMT                =0
        integer :: BIT                 =0
        integer :: PSIST               =0
        integer :: GRKST               =0
        integer :: THRAT               =0
        integer :: HCPST               =0
        integer :: TCST                =0
        integer :: PSIWT               =0
        integer :: ZBTWT               =0
        integer :: ISNDT               =0
        integer :: QFVGW               =0
        integer :: ROOTT               =0
        integer :: SANDT               =0
        integer :: TGW                 =0
        integer :: TGT                 =0
        integer :: THICT               =0
        integer :: THLQT               =0
        integer :: WGFW                =0
        integer :: WGLW                =0
!                                                                               
        integer :: ANW                 =0
        integer :: ANT                 =0
        integer :: DPTHT               =0
        integer :: ALGDVT              =0
        integer :: ALGDNT              =0
        integer :: ALGWVT              =0
        integer :: ALGWNT              =0
        integer :: IGDRT               =0
        integer :: DPTHW               =0
        integer :: DRNT                =0
        integer :: DRW                 =0
        integer :: FLGGW               =0
        integer :: FLGNW               =0
        integer :: FLGVW               =0
        integer :: FNW                 =0
        integer :: FSGGW               =0
        integer :: FSGNW               =0
        integer :: FSGVW               =0
        integer :: FVGW                =0
        integer :: FVNW                =0
        integer :: GAW                 =0
        integer :: HBLW                =0
        integer :: HFCNW               =0
        integer :: HFCVW               =0
        integer :: HFLGW               =0
        integer :: HFLNW               =0
        integer :: HFLVW               =0
        integer :: HFSGW               =0
        integer :: HFSNW               =0
        integer :: HFSVW               =0
        integer :: HMFNW               =0
        integer :: HMFVW               =0
        integer :: ILMOW               =0
        integer :: MVT                 =0
        integer :: MVW                 =0
        integer :: PCPNW               =0
        integer :: PETW                =0
        integer :: PIGW                =0
        integer :: PINW                =0
        integer :: PIVFW               =0
        integer :: PIVLW               =0
        integer :: QFGW                =0
        integer :: QFNW                =0
        integer :: QFVFW               =0
        integer :: QFVLW               =0
        integer :: RHONW               =0
        integer :: RHONT               =0
        integer :: ROFBW               =0
        integer :: REFT                =0
        integer :: REFW                =0
        integer :: BCSNT               =0
        integer :: BCSNW               =0
        integer :: ROFNW               =0
        integer :: ROFOL               =0
        integer :: ROFOW               =0
        integer :: ROFW                =0
        integer :: ROFSW               =0
        integer :: ROFVW               =0
        integer :: ROVGW               =0
        integer :: SKYGW               =0
        integer :: SKYNW               =0
        integer :: SMLTW               =0
        integer :: SOCIT               =0
        integer :: TBASW               =0
        integer :: TBAST               =0
        integer :: TNW                 =0
        integer :: TNT                 =0
        integer :: TTW                 =0
        integer :: TTT                 =0
        integer :: TVW                 =0
        integer :: TVT                 =0
        integer :: UEW                 =0
        integer :: WTABW               =0
        integer :: WTRGW               =0
        integer :: WTRNW               =0
        integer :: WTRVW               =0
        integer :: WVFW                =0
        integer :: WVFT                =0
        integer :: WVLW                =0
        integer :: WVLT                =0
        integer :: ZNW                 =0
        integer :: DEPBW               =0
        integer :: TPNDT               =0
        integer :: ZPNDW               =0
        integer :: ZPNDT               =0
        integer :: TAVT                =0
        integer :: QAVT                =0
        integer :: WSNOW               =0
        integer :: WSNOT               =0
                                                                                
        integer :: FARET               =0
        integer :: TSFST               =0
#if defined (coupler_ctem) || defined (agcm_ctem)                               
!                                                                               
!     * CTEM RELATED VARIABLES                                                  
!                                                                               
        integer :: RMATCT              =0
        integer :: RTCTMT              =0
                                                                                
        integer :: AILCT               =0
        integer :: PAICT               =0
        integer :: SLAICT              =0
                                                                                
        integer :: FCANCT              =0
        integer :: AILCGT              =0
        integer :: SLAIT               =0
        integer :: CO2CG1T             =0
        integer :: CO2CG2T             =0
        integer :: CO2CS1T             =0
        integer :: CO2CS2T             =0
        integer :: ANCGL               =0
        integer :: ANCSL               =0
        integer :: RMLCGL              =0
        integer :: RMLCSL              =0
                                                                                
        integer :: FSNOWT              =0
        integer :: FSNOWL              =0
        integer :: TCANOT              =0
        integer :: TCANOL              =0
        integer :: TCANST              =0
        integer :: TCANSL              =0
        integer :: TAL                 =0
        integer :: CFLUXCST            =0
        integer :: CFLUXCGT            =0
                                                                                
        integer :: TBARL               =0
        integer :: TBARCT              =0
        integer :: TBARCL              =0
        integer :: TBARCST             =0
        integer :: TBARCSL             =0
        integer :: TBARGT              =0
        integer :: TBARGL              =0
        integer :: TBARGST             =0
        integer :: TBARGSL             =0
        integer :: THLIQCT             =0
        integer :: THLIQCL             =0
        integer :: THLIQGT             =0
        integer :: THLIQGL             =0
        integer :: THICECT             =0
        integer :: THICECL             =0
#endif                                                                          
!                                                                               
#if defined (explvol)                                                           
        integer :: VTAUW               =0
        integer :: VTAUL               =0
        integer :: TROPW               =0
        integer :: TROPL               =0
#endif                                                                          
        integer :: SPOTW               =0
        integer :: ST01W               =0
        integer :: ST02W               =0
        integer :: ST03W               =0
        integer :: ST04W               =0
        integer :: ST06W               =0
        integer :: ST13W               =0
        integer :: ST14W               =0
        integer :: ST15W               =0
        integer :: ST16W               =0
        integer :: ST17W               =0
        integer :: SUZ0W               =0
        integer :: SUZ0L               =0
        integer :: PDSFW               =0
        integer :: PDSFL               =0
#if defined (radforce)                                                          
        integer :: ASNFW               =0
        integer :: CSNFW               =0
        integer :: ALNFW               =0
        integer :: CLNFW               =0
        integer :: ASNFL               =0
        integer :: CSNFL               =0
        integer :: ALNFL               =0
        integer :: CLNFL               =0
!                                                                               
        integer :: ASNFWR              =0
        integer :: CSNFWR              =0
        integer :: ALNFWR              =0
        integer :: CLNFWR              =0
        integer :: ASNFLR              =0
        integer :: CSNFLR              =0
        integer :: ALNFLR              =0
        integer :: CLNFLR              =0
        integer :: RDTWR               =0
        integer :: RDTLR               =0
        integer :: RDTMR               =0
        integer :: HRSWR               =0
        integer :: HRLWR               =0
        integer :: CSBLR               =0
        integer :: CLBLR               =0
        integer :: FSGLR               =0
        integer :: FLGLR               =0
        integer :: KTHL                =0
#endif                                                                          
#if defined (tprhs)                                                             
        integer :: TTPW                =0
#endif                                                                          
#if defined (qprhs)                                                             
        integer :: QTPW                =0
#endif                                                                          
#if defined (uprhs)                                                             
        integer :: UTPW                =0
#endif                                                                          
#if defined (vprhs)                                                             
        integer :: VTPW                =0
#endif                                                                          
#if defined (qconsav)                                                           
        integer :: QADDW               =0
        integer :: QTPHW               =0
        integer :: QTPFW               =0
#endif                                                                          
#if defined (tprhsc)                                                            
        integer :: TTPCW               =0
        integer :: TTPKW               =0
        integer :: TTPLW               =0
        integer :: TTPMW               =0
        integer :: TTPNW               =0
        integer :: TTPPW               =0
        integer :: TTPSW               =0
        integer :: TTPVW               =0
#endif                                                                          
#if defined (qprhsc)                                                            
        integer :: QTPCW               =0
        integer :: QTPMW               =0
        integer :: QTPPW               =0
        integer :: QTPVW               =0
#endif                                                                          
#if defined (uprhsc)                                                            
        integer :: UTPCW               =0
        integer :: UTPGW               =0
        integer :: UTPNW               =0
        integer :: UTPSW               =0
        integer :: UTPVW               =0
#endif                                                                          
#if defined (vprhsc)                                                            
        integer :: VTPCW               =0
        integer :: VTPGW               =0
        integer :: VTPNW               =0
        integer :: VTPSW               =0
        integer :: VTPVW               =0
#endif                                                                          
#if defined (xconsav)                                                           
        integer :: XADDW               =0
        integer :: XTPHW               =0
        integer :: XTPFW               =0
#endif                                                                          
#if defined (xprhs)                                                             
        integer :: XTPW                =0
#endif                                                                          
#if defined (xprhsc)                                                            
        integer :: XTPCW               =0
        integer :: XTPMW               =0
        integer :: XTPPW               =0
        integer :: XTPVW               =0
#endif                                                                          
#if defined (xtraconv)                                                          
        integer :: BCDW                =0
        integer :: BCSW                =0
        integer :: CAPEW               =0
        integer :: CDCBW               =0
        integer :: CINHW               =0
        integer :: CSCBW               =0
        integer :: DMCW                =0
        integer :: DMCDW               =0
        integer :: DMCUW               =0
        integer :: SMCW                =0
        integer :: TCDW                =0
        integer :: TCSW                =0
#endif                                                                          
#if defined (xtrachem)                                                          
!                                                                               
        integer :: DD4W                =0
        integer :: DOX4W               =0
        integer :: DOXDW               =0
        integer :: ESDW                =0
        integer :: ESFSW               =0
        integer :: EAISW               =0
        integer :: ESTSW               =0
        integer :: EFISW               =0
        integer :: ESFBW               =0
        integer :: EAIBW               =0
        integer :: ESTBW               =0
        integer :: EFIBW               =0
        integer :: ESFOW               =0
        integer :: EAIOW               =0
        integer :: ESTOW               =0
        integer :: EFIOW               =0
        integer :: EDSLW               =0
        integer :: EDSOW               =0
        integer :: ESVCW               =0
        integer :: ESVEW               =0
        integer :: NOXDW               =0
        integer :: WDD4W               =0
        integer :: WDL4W               =0
        integer :: WDS4W               =0
#ifndef pla                                                                   
        integer :: DDDW                =0
        integer :: DDBW                =0
        integer :: DDOW                =0
        integer :: DDSW                =0
        integer :: WDLDW               =0
        integer :: WDLBW               =0
        integer :: WDLOW               =0
        integer :: WDLSW               =0
        integer :: WDDDW               =0
        integer :: WDDBW               =0
        integer :: WDDOW               =0
        integer :: WDDSW               =0
        integer :: WDSDW               =0
        integer :: WDSBW               =0
        integer :: WDSOW               =0
        integer :: WDSSW               =0
        integer :: DD6W                =0
        integer :: PHDW                =0
        integer :: PHLW                =0
        integer :: PHSW                =0
        integer :: SDHPW               =0
        integer :: SDO3W               =0
        integer :: SLHPW               =0
        integer :: SLO3W               =0
        integer :: SSHPW               =0
        integer :: SSO3W               =0
        integer :: WDD6W               =0
        integer :: WDL6W               =0
        integer :: WDS6W               =0
#endif                                                                          
#endif                                                                          
#if defined (pla)                                                               
        integer :: SSLDW               =0
        integer :: RESSW               =0
        integer :: VESSW               =0
        integer :: DSLDW               =0
        integer :: REDSW               =0
        integer :: VEDSW               =0
        integer :: BCLDW               =0
        integer :: REBCW               =0
        integer :: VEBCW               =0
        integer :: OCLDW               =0
        integer :: REOCW               =0
        integer :: VEOCW               =0
        integer :: AMLDW               =0
        integer :: REAMW               =0
        integer :: VEAMW               =0
        integer :: FR1W                =0
        integer :: FR2W                =0
        integer :: ZCDNW               =0
        integer :: BCICW               =0
        integer :: OEDNW               =0
        integer :: OERCW               =0
        integer :: OIDNW               =0
        integer :: OIRCW               =0
        integer :: SVVBW               =0
        integer :: PSVVW               =0
        integer :: SVMBW               =0
        integer :: SVCBW               =0
        integer :: PNVBW               =0
        integer :: PNMBW               =0
        integer :: PNCBW               =0
        integer :: PSVBW               =0
        integer :: PSMBW               =0
        integer :: PSCBW               =0
        integer :: QNVBW               =0
        integer :: QNMBW               =0
        integer :: QNCBW               =0
        integer :: QSVBW               =0
        integer :: QSMBW               =0
        integer :: QSCBW               =0
        integer :: QGVBW               =0
        integer :: QGMBW               =0
        integer :: QGCBW               =0
        integer :: QDVBW               =0
        integer :: QDMBW               =0
        integer :: QDCBW               =0
        integer :: ONVBW               =0
        integer :: ONMBW               =0
        integer :: ONCBW               =0
        integer :: OSVBW               =0
        integer :: OSMBW               =0
        integer :: OSCBW               =0
        integer :: OGVBW               =0
        integer :: OGMBW               =0
        integer :: OGCBW               =0
        integer :: DEVBW               =0
        integer :: PDEVW               =0
        integer :: DEMBW               =0
        integer :: DECBW               =0
        integer :: DIVBW               =0
        integer :: PDIVW               =0
        integer :: DIMBW               =0
        integer :: DICBW               =0
        integer :: REVBW               =0
        integer :: PREVW               =0
        integer :: REMBW               =0
        integer :: RECBW               =0
        integer :: RIVBW               =0
        integer :: PRIVW               =0
        integer :: RIMBW               =0
        integer :: RICBW               =0
#if defined (xtrapla1)                                                          
        integer :: SNCNW               =0
        integer :: SSUNW               =0
        integer :: SCNDW               =0
        integer :: SGSPW               =0
        integer :: CCNW                =0
        integer :: CC02W               =0
        integer :: CC04W               =0
        integer :: CC08W               =0
        integer :: CC16W               =0
        integer :: CCNEW               =0
        integer :: RCRIW               =0
        integer :: SUPSW               =0
        integer :: HENRW               =0
        integer :: O3FRW               =0
        integer :: WPARW               =0
        integer :: VNCNW               =0
        integer :: VASNW               =0
        integer :: VSCDW               =0
        integer :: VGSPW               =0
        integer :: VOAEW               =0
        integer :: VBCEW               =0
        integer :: VASEW               =0
        integer :: VMDEW               =0
        integer :: VSSEW               =0
        integer :: VOAWW               =0
        integer :: VBCWW               =0
        integer :: VASWW               =0
        integer :: VMDWW               =0
        integer :: VSSWW               =0
        integer :: VOADW               =0
        integer :: VBCDW               =0
        integer :: VASDW               =0
        integer :: VMDDW               =0
        integer :: VSSDW               =0
        integer :: VOAGW               =0
        integer :: VBCGW               =0
        integer :: VASGW               =0
        integer :: VMDGW               =0
        integer :: VSSGW               =0
        integer :: VOACW               =0
        integer :: VBCCW               =0
        integer :: VASCW               =0
        integer :: VMDCW               =0
        integer :: VSSCW               =0
        integer :: VASIW               =0
        integer :: VAS1W               =0
        integer :: VAS2W               =0
        integer :: VAS3W               =0
        integer :: VCCNW               =0
        integer :: VCNEW               =0
#endif                                                                          
#if defined (xtrapla2)                                                          
        integer :: CORNW               =0
        integer :: CORMW               =0
        integer :: RSN1W               =0
        integer :: RSM1W               =0
        integer :: RSN2W               =0
        integer :: RSM2W               =0
        integer :: RSN3W               =0
        integer :: RSM3W               =0
        integer :: SDNUW               =0
        integer :: SDMAW               =0
        integer :: SDACW               =0
        integer :: SDCOW               =0
        integer :: SSSNW               =0
        integer :: SMDNW               =0
        integer :: SIANW               =0
        integer :: SSSMW               =0
        integer :: SMDMW               =0
        integer :: SEWMW               =0
        integer :: SSUMW               =0
        integer :: SOCMW               =0
        integer :: SBCMW               =0
        integer :: SIWMW               =0
        integer :: SDVLW               =0
        integer :: VRN1W               =0
        integer :: VRM1W               =0
        integer :: VRN2W               =0
        integer :: VRM2W               =0
        integer :: VRN3W               =0
        integer :: VRM3W               =0
        integer :: DEFAW               =0
        integer :: DEFCW               =0
        integer :: DMACW               =0
        integer :: DMCOW               =0
        integer :: DNACW               =0
        integer :: DNCOW               =0
        integer :: DEFXW               =0
        integer :: DEFNW               =0
        integer :: TNSSW               =0
        integer :: TNMDW               =0
        integer :: TNIAW               =0
        integer :: TMSSW               =0
        integer :: TMMDW               =0
        integer :: TMOCW               =0
        integer :: TMBCW               =0
        integer :: TMSPW               =0
        integer :: SNSSW               =0
        integer :: SNMDW               =0
        integer :: SNIAW               =0
        integer :: SMSSW               =0
        integer :: SMMDW               =0
        integer :: SMOCW               =0
        integer :: SMBCW               =0
        integer :: SMSPW               =0
        integer :: SIWHW               =0
        integer :: SEWHW               =0
#endif                                                                          
#endif                                                                          
#if defined (xtrals)                                                            
      REAL MLTIROW,MLTSROW                                                      
        integer :: AGGW                =0
        integer :: AUTW                =0
        integer :: CNDW                =0
        integer :: DEPW                =0
        integer :: EVPW                =0
        integer :: FRHW                =0
        integer :: FRKW                =0
        integer :: FRSW                =0
        integer :: MLTIW               =0
        integer :: MLTSW               =0
        integer :: RACLW               =0
        integer :: RAINW               =0
        integer :: SACIW               =0
        integer :: SACLW               =0
        integer :: SNOWW               =0
        integer :: SUBW                =0
        integer :: SEDIW               =0
        integer :: RLIQW               =0
        integer :: RICEW               =0
        integer :: RLNCW               =0
        integer :: CLIQW               =0
        integer :: CICEW               =0
        integer :: RLIQL               =0
        integer :: RICEL               =0
        integer :: RLNCL               =0
        integer :: CLIQL               =0
        integer :: CICEL               =0
                                                                                
!                                                                               
        integer :: VAGGW               =0
        integer :: VAUTW               =0
        integer :: VCNDW               =0
        integer :: VDEPW               =0
        integer :: VEVPW               =0
        integer :: VFRHW               =0
        integer :: VFRKW               =0
        integer :: VFRSW               =0
        integer :: VMLIW               =0
        integer :: VMLSW               =0
        integer :: VRCLW               =0
        integer :: VSCIW               =0
        integer :: VSCLW               =0
        integer :: VSUBW               =0
        integer :: VSEDIW              =0
        integer :: RELIQW              =0
        integer :: REICEW              =0
        integer :: CLDLIQW             =0
        integer :: CLDICEW             =0
        integer :: CTLNCW              =0
        integer :: CLLNCW              =0
        integer :: RELIQL              =0
        integer :: REICEL              =0
        integer :: CLDLIQL             =0
        integer :: CLDICEL             =0
        integer :: CTLNCL              =0
        integer :: CLLNCL              =0
                                                                                
#endif                                                                          
#if defined (aodpth)                                                            
!                                                                               
        integer :: EXB1W               =0
        integer :: EXB2W               =0
        integer :: EXB3W               =0
        integer :: EXB4W               =0
        integer :: EXB5W               =0
        integer :: EXBTW               =0
        integer :: ODB1W               =0
        integer :: ODB2W               =0
        integer :: ODB3W               =0
        integer :: ODB4W               =0
        integer :: ODB5W               =0
        integer :: ODBTW               =0
        integer :: ODBVW               =0
        integer :: OFB1W               =0
        integer :: OFB2W               =0
        integer :: OFB3W               =0
        integer :: OFB4W               =0
        integer :: OFB5W               =0
        integer :: OFBTW               =0
        integer :: ABB1W               =0
        integer :: ABB2W               =0
        integer :: ABB3W               =0
        integer :: ABB4W               =0
        integer :: ABB5W               =0
        integer :: ABBTW               =0
!                                                                               
        integer :: EXB1L               =0
        integer :: EXB2L               =0
        integer :: EXB3L               =0
        integer :: EXB4L               =0
        integer :: EXB5L               =0
        integer :: EXBTL               =0
        integer :: ODB1L               =0
        integer :: ODB2L               =0
        integer :: ODB3L               =0
        integer :: ODB4L               =0
        integer :: ODB5L               =0
        integer :: ODBTL               =0
        integer :: ODBVL               =0
        integer :: OFB1L               =0
        integer :: OFB2L               =0
        integer :: OFB3L               =0
        integer :: OFB4L               =0
        integer :: OFB5L               =0
        integer :: OFBTL               =0
        integer :: ABB1L               =0
        integer :: ABB2L               =0
        integer :: ABB3L               =0
        integer :: ABB4L               =0
        integer :: ABB5L               =0
        integer :: ABBTL               =0
!                                                                               
        integer :: EXS1W               =0
        integer :: EXS2W               =0
        integer :: EXS3W               =0
        integer :: EXS4W               =0
        integer :: EXS5W               =0
        integer :: EXSTW               =0
        integer :: ODS1W               =0
        integer :: ODS2W               =0
        integer :: ODS3W               =0
        integer :: ODS4W               =0
        integer :: ODS5W               =0
        integer :: ODSTW               =0
        integer :: ODSVW               =0
        integer :: OFS1W               =0
        integer :: OFS2W               =0
        integer :: OFS3W               =0
        integer :: OFS4W               =0
        integer :: OFS5W               =0
        integer :: OFSTW               =0
        integer :: ABS1W               =0
        integer :: ABS2W               =0
        integer :: ABS3W               =0
        integer :: ABS4W               =0
        integer :: ABS5W               =0
        integer :: ABSTW               =0
!                                                                               
        integer :: EXS1L               =0
        integer :: EXS2L               =0
        integer :: EXS3L               =0
        integer :: EXS4L               =0
        integer :: EXS5L               =0
        integer :: EXSTL               =0
        integer :: ODS1L               =0
        integer :: ODS2L               =0
        integer :: ODS3L               =0
        integer :: ODS4L               =0
        integer :: ODS5L               =0
        integer :: ODSTL               =0
        integer :: ODSVL               =0
        integer :: OFS1L               =0
        integer :: OFS2L               =0
        integer :: OFS3L               =0
        integer :: OFS4L               =0
        integer :: OFS5L               =0
        integer :: OFSTL               =0
        integer :: ABS1L               =0
        integer :: ABS2L               =0
        integer :: ABS3L               =0
        integer :: ABS4L               =0
        integer :: ABS5L               =0
        integer :: ABSTL               =0
#endif                                                                          
#if defined (use_cosp)                                                          
! COSP INPUT                                                                    
        integer :: RMIXW               =0
        integer :: SMIXW               =0
        integer :: RREFW               =0
        integer :: SREFW               =0
#endif                                                                          
#if defined (xtradust)                                                          
        integer :: DUWDW               =0
        integer :: DUSTW               =0
        integer :: DUTHW               =0
        integer :: USMKW               =0
        integer :: FALLW               =0
        integer :: FA10W               =0
        integer :: FA2W                =0
        integer :: FA1W                =0
        integer :: GUSTW               =0
        integer :: ZSPDW               =0
        integer :: VGFRW               =0
        integer :: SMFRW               =0
#endif                                                                          
#if defined (x01)                                                               
        integer :: X01W                =0
#endif                                                                          
#if defined (x02)                                                               
        integer :: X02W                =0
#endif                                                                          
#if defined (x03)                                                               
        integer :: X03W                =0
#endif                                                                          
#if defined (x04)                                                               
        integer :: X04W                =0
#endif                                                                          
#if defined (x05)                                                               
        integer :: X05W                =0
#endif                                                                          
#if defined (x06)                                                               
        integer :: X06W                =0
#endif                                                                          
#if defined (x07)                                                               
        integer :: X07W                =0
#endif                                                                          
#if defined (x08)                                                               
        integer :: X08W                =0
#endif                                                                          
#if defined (x09)                                                               
        integer :: X09W                =0
#endif                                                                          

      integer :: seed1    =0
      integer :: seed2    =0
      integer :: seed3    =0
      integer :: seed4    =0
      integer :: seedt    =0
!
      integer :: allwen       =0
      integer :: alswen       =0

      integer :: hno3en       =0
      integer :: h2o2en       =0
      integer :: nh3en        =0
      integer :: nh4en        =0
      integer :: no3en        =0
      integer :: ohen         =0
      integer :: o3en         =0

      integer :: gz_plus      =0
      integer :: gz_moins     =0
      integer :: sigm         =0
      integer :: sigt         =0
      integer :: tmoins       =0
      integer :: tphytd       =0
      integer :: tplus        =0
      integer :: umoins       =0
      integer :: uphytd       =0
      integer :: uplus        =0
      integer :: vmoins       =0
      integer :: vphytd       =0
      integer :: vplus        =0
      integer :: wplus        =0
      integer :: dlat         =0
      integer :: dlon         =0
      integer :: dxdy         =0
      integer :: tdmask       =0
      integer :: humoins      =0
      integer :: huphytd      =0
      integer :: huplus       =0
      integer :: p0_moins     =0
      integer :: me_moins     =0

      integer :: ssamoins      =0
      integer :: ssaphytd      =0
      integer :: ssaplus       =0

      integer :: sscmoins      =0
      integer :: sscphytd      =0
      integer :: sscplus       =0

      integer :: duamoins      =0
      integer :: duaphytd      =0
      integer :: duaplus       =0

      integer :: ducmoins      =0
      integer :: ducphytd      =0
      integer :: ducplus       =0

      integer :: dmsmoins      =0
      integer :: dmsphytd      =0
      integer :: dmsplus       =0

      integer :: so2moins      =0
      integer :: so2phytd      =0
      integer :: so2plus       =0

      integer :: so4moins      =0
      integer :: so4phytd      =0
      integer :: so4plus       =0

      integer :: bcomoins      =0
      integer :: bcophytd      =0
      integer :: bcoplus       =0

      integer :: bcymoins      =0
      integer :: bcyphytd      =0
      integer :: bcyplus       =0

      integer :: ocomoins      =0
      integer :: ocophytd      =0
      integer :: ocoplus       =0

      integer :: ocymoins      =0
      integer :: ocyphytd      =0
      integer :: ocyplus       =0

      integer :: trnmoins      =0
      integer :: trnphytd      =0
      integer :: trnplus       =0

      integer :: tpbmoins      =0
      integer :: tpbphytd      =0
      integer :: tpbplus       =0

#if defined (carbon)
      integer :: co2moins      =0
      integer :: co2phytd      =0
      integer :: co2plus       =0
#endif

      integer :: lwc           =0
      integer :: iwc           =0
      integer :: hpo           =0
      integer :: h2o           =0

end module phybus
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
