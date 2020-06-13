!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
	MODULE COMROW12
	use psizes_19

        real :: ALMCROW             
        pointer (P_ALMCROW        ,ALMCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_ALMCROW        
!
        real :: ALMXROW             
        pointer (P_ALMXROW        ,ALMXROW        (ILG,ILEV                      ))
        COMMON /p_point/P_ALMXROW        
!
        real :: CICROW              
        pointer (P_CICROW         ,CICROW         (ILG,ILEV                      ))
        COMMON /p_point/P_CICROW         
!
        real :: CLCVROW             
        pointer (P_CLCVROW        ,CLCVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CLCVROW        
!
        real :: CLDROW              
        pointer (P_CLDROW         ,CLDROW         (ILG,ILEV                      ))
        COMMON /p_point/P_CLDROW         
!
        real :: CLWROW              
        pointer (P_CLWROW         ,CLWROW         (ILG,ILEV                      ))
        COMMON /p_point/P_CLWROW         
!
        real :: CSALROL             
        pointer (P_CSALROL        ,CSALROL        (ILG,NBS                       ))
        COMMON /p_point/P_CSALROL        
!
        real :: CSALROT             
        pointer (P_CSALROT        ,CSALROT        (ILG,IM,NBS                    ))
        COMMON /p_point/P_CSALROT        
!
        real :: CVARROW             
        pointer (P_CVARROW        ,CVARROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CVARROW        
!
        real :: CVMCROW             
        pointer (P_CVMCROW        ,CVMCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CVMCROW        
!
        real :: CVSGROW             
        pointer (P_CVSGROW        ,CVSGROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CVSGROW        
!
        real :: H2O2ROL             
        pointer (P_H2O2ROL        ,H2O2ROL        (ILG,ILEV                      ))
        COMMON /p_point/P_H2O2ROL        
!
        real :: H2O2ROW             
        pointer (P_H2O2ROW        ,H2O2ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_H2O2ROW        
!
        real :: HNO3ROL             
        pointer (P_HNO3ROL        ,HNO3ROL        (ILG,ILEV                      ))
        COMMON /p_point/P_HNO3ROL        
!
        real :: HNO3ROW             
        pointer (P_HNO3ROW        ,HNO3ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_HNO3ROW        
!
        real :: HRLROW              
        pointer (P_HRLROW         ,HRLROW         (ILG,ILEV                      ))
        COMMON /p_point/P_HRLROW         
!
        real :: HRSROW              
        pointer (P_HRSROW         ,HRSROW         (ILG,ILEV                      ))
        COMMON /p_point/P_HRSROW         
!
        real :: NH3ROL              
        pointer (P_NH3ROL         ,NH3ROL         (ILG,ILEV                      ))
        COMMON /p_point/P_NH3ROL         
!
        real :: NH3ROW              
        pointer (P_NH3ROW         ,NH3ROW         (ILG,ILEV                      ))
        COMMON /p_point/P_NH3ROW         
!
        real :: NH4ROL              
        pointer (P_NH4ROL         ,NH4ROL         (ILG,ILEV                      ))
        COMMON /p_point/P_NH4ROL         
!
        real :: NH4ROW              
        pointer (P_NH4ROW         ,NH4ROW         (ILG,ILEV                      ))
        COMMON /p_point/P_NH4ROW         
!
        real :: NO3ROL              
        pointer (P_NO3ROL         ,NO3ROL         (ILG,ILEV                      ))
        COMMON /p_point/P_NO3ROL         
!
        real :: NO3ROW              
        pointer (P_NO3ROW         ,NO3ROW         (ILG,ILEV                      ))
        COMMON /p_point/P_NO3ROW         
!
        real :: O3ROL               
        pointer (P_O3ROL          ,O3ROL          (ILG,ILEV                      ))
        COMMON /p_point/P_O3ROL          
!
        real :: O3ROW               
        pointer (P_O3ROW          ,O3ROW          (ILG,ILEV                      ))
        COMMON /p_point/P_O3ROW          
!
        real :: O3CROL              
        pointer (P_O3CROL         ,O3CROL         (ILG,LEVOZC                    ))
        COMMON /p_point/P_O3CROL         
!
        real :: O3CROW              
        pointer (P_O3CROW         ,O3CROW         (ILG,LEVOZC                    ))
        COMMON /p_point/P_O3CROW         
!
        real :: OHROL               
        pointer (P_OHROL          ,OHROL          (ILG,ILEV                      ))
        COMMON /p_point/P_OHROL          
!
        real :: OHROW               
        pointer (P_OHROW          ,OHROW          (ILG,ILEV                      ))
        COMMON /p_point/P_OHROW          
!
        real :: OMETROW             
        pointer (P_OMETROW        ,OMETROW        (ILG,ILEV                      ))
        COMMON /p_point/P_OMETROW        
!
        real :: OZROL               
        pointer (P_OZROL          ,OZROL          (ILG,LEVOZ                     ))
        COMMON /p_point/P_OZROL          
!
        real :: OZROW               
        pointer (P_OZROW          ,OZROW          (ILG,LEVOZ                     ))
        COMMON /p_point/P_OZROW          
!
        real :: QWF0ROL             
        pointer (P_QWF0ROL        ,QWF0ROL        (ILG,ILEV                      ))
        COMMON /p_point/P_QWF0ROL        
!
        real :: QWFMROL             
        pointer (P_QWFMROL        ,QWFMROL        (ILG,ILEV                      ))
        COMMON /p_point/P_QWFMROL        
!
        real :: RHROW               
        pointer (P_RHROW          ,RHROW          (ILG,ILEV                      ))
        COMMON /p_point/P_RHROW          
!
        real :: SALBROL             
        pointer (P_SALBROL        ,SALBROL        (ILG,NBS                       ))
        COMMON /p_point/P_SALBROL        
!
        real :: SALBROT             
        pointer (P_SALBROT        ,SALBROT        (ILG,IM,NBS                    ))
        COMMON /p_point/P_SALBROT        
!
        real :: SCDNROW             
        pointer (P_SCDNROW        ,SCDNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SCDNROW        
!
        real :: SCLFROW             
        pointer (P_SCLFROW        ,SCLFROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SCLFROW        
!
        real :: SLWCROW             
        pointer (P_SLWCROW        ,SLWCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SLWCROW        
!
        real :: SO4CROL             
        pointer (P_SO4CROL        ,SO4CROL        (ILG,ILEV                      ))
        COMMON /p_point/P_SO4CROL        
!
        real :: SO4CROW             
        pointer (P_SO4CROW        ,SO4CROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SO4CROW        
!
        real :: TACNROW             
        pointer (P_TACNROW        ,TACNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TACNROW        
!
        real :: WRKAROL             
        pointer (P_WRKAROL        ,WRKAROL        (ILG,NBS                       ))
        COMMON /p_point/P_WRKAROL        
!
        real :: WRKBROL             
        pointer (P_WRKBROL        ,WRKBROL        (ILG,NBS                       ))
        COMMON /p_point/P_WRKBROL        
!
        real :: ZDETROW             
        pointer (P_ZDETROW        ,ZDETROW        (ILG,ILEV                      ))
        COMMON /p_point/P_ZDETROW        
!
        real :: SFRCROL             
        pointer (P_SFRCROL        ,SFRCROL        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_SFRCROL        
!
        real :: ALTIROW             
        pointer (P_ALTIROW        ,ALTIROW        (ILG,ILEV                      ))
        COMMON /p_point/P_ALTIROW        
!
!                                                                               
        real :: ALPHROW             
        pointer (P_ALPHROW        ,ALPHROW        (ILG                           ))
        COMMON /p_point/P_ALPHROW        
!
        real :: BEGIROL             
        pointer (P_BEGIROL        ,BEGIROL        (ILG                           ))
        COMMON /p_point/P_BEGIROL        
!
        real :: BEGOROL             
        pointer (P_BEGOROL        ,BEGOROL        (ILG                           ))
        COMMON /p_point/P_BEGOROL        
!
        real :: BEGROW              
        pointer (P_BEGROW         ,BEGROW         (ILG                           ))
        COMMON /p_point/P_BEGROW         
!
        real :: BWGOROL             
        pointer (P_BWGOROL        ,BWGOROL        (ILG                           ))
        COMMON /p_point/P_BWGOROL        
!
        real :: BWGROW              
        pointer (P_BWGROW         ,BWGROW         (ILG                           ))
        COMMON /p_point/P_BWGROW         
!
        real :: CBGOROW             
        pointer (P_CBGOROW        ,CBGOROW        (ILG                           ))
        COMMON /p_point/P_CBGOROW        
!
        real :: CBMFROL             
        pointer (P_CBMFROL        ,CBMFROL        (ILG                           ))
        COMMON /p_point/P_CBMFROL        
!
        real :: CHFXROW             
        pointer (P_CHFXROW        ,CHFXROW        (ILG                           ))
        COMMON /p_point/P_CHFXROW        
!
        real :: CICTROL             
        pointer (P_CICTROL        ,CICTROL        (ILG                           ))
        COMMON /p_point/P_CICTROL        
!
        real :: CICTROW             
        pointer (P_CICTROW        ,CICTROW        (ILG                           ))
        COMMON /p_point/P_CICTROW        
!
        real :: CLBROL              
        pointer (P_CLBROL         ,CLBROL         (ILG                           ))
        COMMON /p_point/P_CLBROL         
!
        real :: CLDTROL             
        pointer (P_CLDTROL        ,CLDTROL        (ILG                           ))
        COMMON /p_point/P_CLDTROL        
!
        real :: CLDTROW             
        pointer (P_CLDTROW        ,CLDTROW        (ILG                           ))
        COMMON /p_point/P_CLDTROW        
!
        real :: CLDOROL             
        pointer (P_CLDOROL        ,CLDOROL        (ILG                           ))
        COMMON /p_point/P_CLDOROL        
!
        real :: CLDOROW             
        pointer (P_CLDOROW        ,CLDOROW        (ILG                           ))
        COMMON /p_point/P_CLDOROW        
!
        real :: CLWTROL             
        pointer (P_CLWTROL        ,CLWTROL        (ILG                           ))
        COMMON /p_point/P_CLWTROL        
!
        real :: CLWTROW             
        pointer (P_CLWTROW        ,CLWTROW        (ILG                           ))
        COMMON /p_point/P_CLWTROW        
!
        real :: CQFXROW             
        pointer (P_CQFXROW        ,CQFXROW        (ILG                           ))
        COMMON /p_point/P_CQFXROW        
!
        real :: CSBROL              
        pointer (P_CSBROL         ,CSBROL         (ILG                           ))
        COMMON /p_point/P_CSBROL         
!
        real :: CSDROL              
        pointer (P_CSDROL         ,CSDROL         (ILG                           ))
        COMMON /p_point/P_CSDROL         
!
        real :: CSFROL              
        pointer (P_CSFROL         ,CSFROL         (ILG                           ))
        COMMON /p_point/P_CSFROL         
!
        real :: CSZROL              
        pointer (P_CSZROL         ,CSZROL         (ILG                           ))
        COMMON /p_point/P_CSZROL         
!
        real :: DELTROW             
        pointer (P_DELTROW        ,DELTROW        (ILG                           ))
        COMMON /p_point/P_DELTROW        
!
        real :: DMSOROL             
        pointer (P_DMSOROL        ,DMSOROL        (ILG                           ))
        COMMON /p_point/P_DMSOROL        
!
        real :: DMSOROW             
        pointer (P_DMSOROW        ,DMSOROW        (ILG                           ))
        COMMON /p_point/P_DMSOROW        
!
        real :: EDMSROL             
        pointer (P_EDMSROL        ,EDMSROL        (ILG                           ))
        COMMON /p_point/P_EDMSROL        
!
        real :: EDMSROW             
        pointer (P_EDMSROW        ,EDMSROW        (ILG                           ))
        COMMON /p_point/P_EDMSROW        
!
        real :: EMISROW             
        pointer (P_EMISROW        ,EMISROW        (ILG                           ))
        COMMON /p_point/P_EMISROW        
!
        real :: EMISROT             
        pointer (P_EMISROT        ,EMISROT        (ILG,IM                        ))
        COMMON /p_point/P_EMISROT        
!
        real :: ENVROW              
        pointer (P_ENVROW         ,ENVROW         (ILG                           ))
        COMMON /p_point/P_ENVROW         
!
        real :: FDLCROW             
        pointer (P_FDLCROW        ,FDLCROW        (ILG                           ))
        COMMON /p_point/P_FDLCROW        
!
        real :: FDLCROL             
        pointer (P_FDLCROL        ,FDLCROL        (ILG                           ))
        COMMON /p_point/P_FDLCROL        
!
        real :: FDLROL              
        pointer (P_FDLROL         ,FDLROL         (ILG                           ))
        COMMON /p_point/P_FDLROL         
!
        real :: FDLROW              
        pointer (P_FDLROW         ,FDLROW         (ILG                           ))
        COMMON /p_point/P_FDLROW         
!
        real :: FLAKROW             
        pointer (P_FLAKROW        ,FLAKROW        (ILG                           ))
        COMMON /p_point/P_FLAKROW        
!
        real :: FLAMROL             
        pointer (P_FLAMROL        ,FLAMROL        (ILG                           ))
        COMMON /p_point/P_FLAMROL        
!
        real :: FLAMROW             
        pointer (P_FLAMROW        ,FLAMROW        (ILG                           ))
        COMMON /p_point/P_FLAMROW        
!
        real :: FLANROW             
        pointer (P_FLANROW        ,FLANROW        (ILG                           ))
        COMMON /p_point/P_FLANROW        
!
        real :: FLANROL             
        pointer (P_FLANROL        ,FLANROL        (ILG                           ))
        COMMON /p_point/P_FLANROL        
!
        real :: FLGCROW             
        pointer (P_FLGCROW        ,FLGCROW        (ILG                           ))
        COMMON /p_point/P_FLGCROW        
!
        real :: FLGROW              
        pointer (P_FLGROW         ,FLGROW         (ILG                           ))
        COMMON /p_point/P_FLGROW         
!
        real :: FLGROL              
        pointer (P_FLGROL         ,FLGROL         (ILG                           ))
        COMMON /p_point/P_FLGROL         
!
        real :: FLNDROW             
        pointer (P_FLNDROW        ,FLNDROW        (ILG                           ))
        COMMON /p_point/P_FLNDROW        
!
        real :: FMIROW              
        pointer (P_FMIROW         ,FMIROW         (ILG                           ))
        COMMON /p_point/P_FMIROW         
!
        real :: FSAMROL             
        pointer (P_FSAMROL        ,FSAMROL        (ILG                           ))
        COMMON /p_point/P_FSAMROL        
!
        real :: FSAMROW             
        pointer (P_FSAMROW        ,FSAMROW        (ILG                           ))
        COMMON /p_point/P_FSAMROW        
!
        real :: FSANROW             
        pointer (P_FSANROW        ,FSANROW        (ILG                           ))
        COMMON /p_point/P_FSANROW        
!
        real :: FSANROL             
        pointer (P_FSANROL        ,FSANROL        (ILG                           ))
        COMMON /p_point/P_FSANROL        
!
        real :: FSDCROW             
        pointer (P_FSDCROW        ,FSDCROW        (ILG                           ))
        COMMON /p_point/P_FSDCROW        
!
        real :: FSDROL              
        pointer (P_FSDROL         ,FSDROL         (ILG                           ))
        COMMON /p_point/P_FSDROL         
!
        real :: FSDROW              
        pointer (P_FSDROW         ,FSDROW         (ILG                           ))
        COMMON /p_point/P_FSDROW         
!
        real :: FSFROL              
        pointer (P_FSFROL         ,FSFROL         (ILG                           ))
        COMMON /p_point/P_FSFROL         
!
        real :: FSGCROW             
        pointer (P_FSGCROW        ,FSGCROW        (ILG                           ))
        COMMON /p_point/P_FSGCROW        
!
        real :: FSGROL              
        pointer (P_FSGROL         ,FSGROL         (ILG                           ))
        COMMON /p_point/P_FSGROL         
!
        real :: FSGROW              
        pointer (P_FSGROW         ,FSGROW         (ILG                           ))
        COMMON /p_point/P_FSGROW         
!
        real :: FSIROL              
        pointer (P_FSIROL         ,FSIROL         (ILG                           ))
        COMMON /p_point/P_FSIROL         
!
        real :: FSLOROL             
        pointer (P_FSLOROL        ,FSLOROL        (ILG                           ))
        COMMON /p_point/P_FSLOROL        
!
        real :: FSLOROW             
        pointer (P_FSLOROW        ,FSLOROW        (ILG                           ))
        COMMON /p_point/P_FSLOROW        
!
        real :: FSOROW              
        pointer (P_FSOROW         ,FSOROW         (ILG                           ))
        COMMON /p_point/P_FSOROW         
!
        real :: FSOROL              
        pointer (P_FSOROL         ,FSOROL         (ILG                           ))
        COMMON /p_point/P_FSOROL         
!
        real :: FSRROW              
        pointer (P_FSRROW         ,FSRROW         (ILG                           ))
        COMMON /p_point/P_FSRROW         
!
        real :: FSRROL              
        pointer (P_FSRROL         ,FSRROL         (ILG                           ))
        COMMON /p_point/P_FSRROL         
!
        real :: FSRCROW             
        pointer (P_FSRCROW        ,FSRCROW        (ILG                           ))
        COMMON /p_point/P_FSRCROW        
!
        real :: FSRCROL             
        pointer (P_FSRCROL        ,FSRCROL        (ILG                           ))
        COMMON /p_point/P_FSRCROL        
!
        real :: FSSCROW             
        pointer (P_FSSCROW        ,FSSCROW        (ILG                           ))
        COMMON /p_point/P_FSSCROW        
!
        real :: FSSROW              
        pointer (P_FSSROW         ,FSSROW         (ILG                           ))
        COMMON /p_point/P_FSSROW         
!
        real :: FSVROL              
        pointer (P_FSVROL         ,FSVROL         (ILG                           ))
        COMMON /p_point/P_FSVROL         
!
        real :: FSVROW              
        pointer (P_FSVROW         ,FSVROW         (ILG                           ))
        COMMON /p_point/P_FSVROW         
!
        real :: FSDBROL             
        pointer (P_FSDBROL        ,FSDBROL        (ILG,NBS                       ))
        COMMON /p_point/P_FSDBROL        
!
        real :: FSFBROL             
        pointer (P_FSFBROL        ,FSFBROL        (ILG,NBS                       ))
        COMMON /p_point/P_FSFBROL        
!
        real :: CSDBROL             
        pointer (P_CSDBROL        ,CSDBROL        (ILG,NBS                       ))
        COMMON /p_point/P_CSDBROL        
!
        real :: CSFBROL             
        pointer (P_CSFBROL        ,CSFBROL        (ILG,NBS                       ))
        COMMON /p_point/P_CSFBROL        
!
        real :: FSSBROL             
        pointer (P_FSSBROL        ,FSSBROL        (ILG,NBS                       ))
        COMMON /p_point/P_FSSBROL        
!
        real :: FSSCBROL            
        pointer (P_FSSCBROL       ,FSSCBROL       (ILG,NBS                       ))
        COMMON /p_point/P_FSSCBROL       
!
        real :: GAMROW              
        pointer (P_GAMROW         ,GAMROW         (ILG                           ))
        COMMON /p_point/P_GAMROW         
!
        real :: GCROW               
        pointer (P_GCROW          ,GCROW          (ILG                           ))
        COMMON /p_point/P_GCROW          
!
        real :: GTAROW              
        pointer (P_GTAROW         ,GTAROW         (ILG                           ))
        COMMON /p_point/P_GTAROW         
!
        real :: GTROL               
        pointer (P_GTROL          ,GTROL          (ILG                           ))
        COMMON /p_point/P_GTROL          
!
        real :: GTROM               
        pointer (P_GTROM          ,GTROM          (ILG                           ))
        COMMON /p_point/P_GTROM          
!
        real :: GTROW               
        pointer (P_GTROW          ,GTROW          (ILG                           ))
        COMMON /p_point/P_GTROW          
!
        real :: GTROT               
        pointer (P_GTROT          ,GTROT          (ILG,IM                        ))
        COMMON /p_point/P_GTROT          
!
        real :: HFLIROL             
        pointer (P_HFLIROL        ,HFLIROL        (ILG                           ))
        COMMON /p_point/P_HFLIROL        
!
        real :: HFLROW              
        pointer (P_HFLROW         ,HFLROW         (ILG                           ))
        COMMON /p_point/P_HFLROW         
!
        real :: HFSROW              
        pointer (P_HFSROW         ,HFSROW         (ILG                           ))
        COMMON /p_point/P_HFSROW         
!
        real :: HSEAROL             
        pointer (P_HSEAROL        ,HSEAROL        (ILG                           ))
        COMMON /p_point/P_HSEAROL        
!
        real :: LICNROW             
        pointer (P_LICNROW        ,LICNROW        (ILG                           ))
        COMMON /p_point/P_LICNROW        
!
        real :: MASKROW             
        pointer (P_MASKROW        ,MASKROW        (ILG                           ))
        COMMON /p_point/P_MASKROW        
!
        real :: OBEGROL             
        pointer (P_OBEGROL        ,OBEGROL        (ILG                           ))
        COMMON /p_point/P_OBEGROL        
!
        real :: OBWGROL             
        pointer (P_OBWGROL        ,OBWGROL        (ILG                           ))
        COMMON /p_point/P_OBWGROL        
!
        real :: OFSGROL             
        pointer (P_OFSGROL        ,OFSGROL        (ILG                           ))
        COMMON /p_point/P_OFSGROL        
!
        real :: OLRROW              
        pointer (P_OLRROW         ,OLRROW         (ILG                           ))
        COMMON /p_point/P_OLRROW         
!
        real :: OLRROL              
        pointer (P_OLRROL         ,OLRROL         (ILG                           ))
        COMMON /p_point/P_OLRROL         
!
        real :: OLRCROL             
        pointer (P_OLRCROL        ,OLRCROL        (ILG                           ))
        COMMON /p_point/P_OLRCROL        
!
        real :: OLRCROW             
        pointer (P_OLRCROW        ,OLRCROW        (ILG                           ))
        COMMON /p_point/P_OLRCROW        
!
        real :: PARROL              
        pointer (P_PARROL         ,PARROL         (ILG                           ))
        COMMON /p_point/P_PARROL         
!
        real :: PBLHROW             
        pointer (P_PBLHROW        ,PBLHROW        (ILG                           ))
        COMMON /p_point/P_PBLHROW        
!
        real :: PBLTROW             
        pointer (P_PBLTROW        ,PBLTROW        (ILG                           ))
        COMMON /p_point/P_PBLTROW        
!
        real :: PCHFROW             
        pointer (P_PCHFROW        ,PCHFROW        (ILG                           ))
        COMMON /p_point/P_PCHFROW        
!
        real :: PCPCROW             
        pointer (P_PCPCROW        ,PCPCROW        (ILG                           ))
        COMMON /p_point/P_PCPCROW        
!
        real :: PCPROW              
        pointer (P_PCPROW         ,PCPROW         (ILG                           ))
        COMMON /p_point/P_PCPROW         
!
        real :: PHISROW             
        pointer (P_PHISROW        ,PHISROW        (ILG                           ))
        COMMON /p_point/P_PHISROW        
!
        real :: PLHFROW             
        pointer (P_PLHFROW        ,PLHFROW        (ILG                           ))
        COMMON /p_point/P_PLHFROW        
!
        real :: PMSLROL             
        pointer (P_PMSLROL        ,PMSLROL        (ILG                           ))
        COMMON /p_point/P_PMSLROL        
!
        real :: PSAROW              
        pointer (P_PSAROW         ,PSAROW         (ILG                           ))
        COMMON /p_point/P_PSAROW         
!
        real :: PSIROW              
        pointer (P_PSIROW         ,PSIROW         (ILG                           ))
        COMMON /p_point/P_PSIROW         
!
        real :: PHIEROW
        pointer (P_PHIEROW         ,PHIEROW       (ILG                      ))
        COMMON /p_point/P_PHIEROW
!
        real :: FTOXROW
        pointer (P_FTOXROW         ,FTOXROW       (ILG, ILEV                ))
        COMMON /p_point/P_FTOXROW
!
        real :: FTOYROW
        pointer (P_FTOYROW         ,FTOYROW       (ILG, ILEV                ))
        COMMON /p_point/P_FTOYROW
!
        real :: TDOXROW
        pointer (P_TDOXROW         ,TDOXROW       (ILG, ILEV                ))
        COMMON /p_point/P_TDOXROW
!
        real :: TDOYROW
        pointer (P_TDOYROW         ,TDOYROW       (ILG, ILEV                ))
        COMMON /p_point/P_TDOYROW
!
        real :: FTNEROW
        pointer (P_FTNEROW         ,FTNEROW       (ILG, ILEV          ))
        COMMON /p_point/P_FTNEROW
!
        real :: FTNWROW
        pointer (P_FTNWROW         ,FTNWROW       (ILG, ILEV          ))
        COMMON /p_point/P_FTNWROW
!
        real :: FTNYROW
        pointer (P_FTNYROW         ,FTNYROW       (ILG, ILEV          ))
        COMMON /p_point/P_FTNYROW
!
        real :: TDNXROW
        pointer (P_TDNXROW         ,TDNXROW       (ILG, ILEV          ))
        COMMON /p_point/P_TDNXROW
!
        real :: TDNYROW
        pointer (P_TDNYROW         ,TDNYROW       (ILG, ILEV          ))
        COMMON /p_point/P_TDNYROW
!
        real :: RHOGROW
        pointer (P_RHOGROW         ,RHOGROW       (ILG, ILEV          ))
        COMMON /p_point/P_RHOGROW
!
        real :: PWATROM             
        pointer (P_PWATROM        ,PWATROM        (ILG                           ))
        COMMON /p_point/P_PWATROM        
!
        real :: PWATROW             
        pointer (P_PWATROW        ,PWATROW        (ILG                           ))
        COMMON /p_point/P_PWATROW        
!
        real :: QFSROW              
        pointer (P_QFSROW         ,QFSROW         (ILG                           ))
        COMMON /p_point/P_QFSROW         
!
        real :: QFXROW              
        pointer (P_QFXROW         ,QFXROW         (ILG                           ))
        COMMON /p_point/P_QFXROW         
!
        real :: QTPFROM             
        pointer (P_QTPFROM        ,QTPFROM        (ILG                           ))
        COMMON /p_point/P_QTPFROM        
!
        real :: QTPHROM             
        pointer (P_QTPHROM        ,QTPHROM        (ILG                           ))
        COMMON /p_point/P_QTPHROM        
!
        real :: QTPTROM             
        pointer (P_QTPTROM        ,QTPTROM        (ILG                           ))
        COMMON /p_point/P_QTPTROM        
!
        real :: RAINSROL            
        pointer (P_RAINSROL       ,RAINSROL       (ILG                           ))
        COMMON /p_point/P_RAINSROL       
!
        real :: RESROW              
        pointer (P_RESROW         ,RESROW         (ILG                           ))
        COMMON /p_point/P_RESROW         
!
        real :: SICNROL             
        pointer (P_SICNROL        ,SICNROL        (ILG                           ))
        COMMON /p_point/P_SICNROL        
!
        real :: SICNROM             
        pointer (P_SICNROM        ,SICNROM        (ILG                           ))
        COMMON /p_point/P_SICNROM        
!
        real :: SICNROW             
        pointer (P_SICNROW        ,SICNROW        (ILG                           ))
        COMMON /p_point/P_SICNROW        
!
        real :: SICROL              
        pointer (P_SICROL         ,SICROL         (ILG                           ))
        COMMON /p_point/P_SICROL         
!
        real :: SICROM              
        pointer (P_SICROM         ,SICROM         (ILG                           ))
        COMMON /p_point/P_SICROM         
!
        real :: SICROW              
        pointer (P_SICROW         ,SICROW         (ILG                           ))
        COMMON /p_point/P_SICROW         
!
        real :: SIGXROW             
        pointer (P_SIGXROW        ,SIGXROW        (ILG                           ))
        COMMON /p_point/P_SIGXROW        
!
        real :: SNOROWO             
        pointer (P_SNOROWO        ,SNOROWO        (ILG                           ))
        COMMON /p_point/P_SNOROWO        
!
        real :: SNOROW              
        pointer (P_SNOROW         ,SNOROW         (ILG                           ))
        COMMON /p_point/P_SNOROW         
!
        real :: SNOROT              
        pointer (P_SNOROT         ,SNOROT         (ILG,IM                        ))
        COMMON /p_point/P_SNOROT         
!
        real :: SNOWSROL            
        pointer (P_SNOWSROL       ,SNOWSROL       (ILG                           ))
        COMMON /p_point/P_SNOWSROL       
!
        real :: SQROW               
        pointer (P_SQROW          ,SQROW          (ILG                           ))
        COMMON /p_point/P_SQROW          
!
        real :: SRHROW              
        pointer (P_SRHROW         ,SRHROW         (ILG                           ))
        COMMON /p_point/P_SRHROW         
!
        real :: SRHNROW             
        pointer (P_SRHNROW        ,SRHNROW        (ILG                           ))
        COMMON /p_point/P_SRHNROW        
!
        real :: SRHXROW             
        pointer (P_SRHXROW        ,SRHXROW        (ILG                           ))
        COMMON /p_point/P_SRHXROW        
!
        real :: STMNROW             
        pointer (P_STMNROW        ,STMNROW        (ILG                           ))
        COMMON /p_point/P_STMNROW        
!
        real :: STMXROW             
        pointer (P_STMXROW        ,STMXROW        (ILG                           ))
        COMMON /p_point/P_STMXROW        
!
        real :: STROW               
        pointer (P_STROW          ,STROW          (ILG                           ))
        COMMON /p_point/P_STROW          
!
        real :: SUROW               
        pointer (P_SUROW          ,SUROW          (ILG                           ))
        COMMON /p_point/P_SUROW          
!
        real :: SVROW               
        pointer (P_SVROW          ,SVROW          (ILG                           ))
        COMMON /p_point/P_SVROW          
!
        real :: SWAROW              
        pointer (P_SWAROW         ,SWAROW         (ILG                           ))
        COMMON /p_point/P_SWAROW         
!
        real :: SWAROL              
        pointer (P_SWAROL         ,SWAROL         (ILG                           ))
        COMMON /p_point/P_SWAROL         
!
        real :: SWXROW              
        pointer (P_SWXROW         ,SWXROW         (ILG                           ))
        COMMON /p_point/P_SWXROW         
!
        real :: SWXUROW             
        pointer (P_SWXUROW        ,SWXUROW        (ILG                           ))
        COMMON /p_point/P_SWXUROW        
!
        real :: SWXVROW             
        pointer (P_SWXVROW        ,SWXVROW        (ILG                           ))
        COMMON /p_point/P_SWXVROW        
!
        real :: TCVROW              
        pointer (P_TCVROW         ,TCVROW         (ILG                           ))
        COMMON /p_point/P_TCVROW         
!
        real :: TFXROW              
        pointer (P_TFXROW         ,TFXROW         (ILG                           ))
        COMMON /p_point/P_TFXROW         
!
        real :: UFSROL              
        pointer (P_UFSROL         ,UFSROL         (ILG                           ))
        COMMON /p_point/P_UFSROL         
!
        real :: UFSROW              
        pointer (P_UFSROW         ,UFSROW         (ILG                           ))
        COMMON /p_point/P_UFSROW         
!
        real :: VFSROL              
        pointer (P_VFSROL         ,VFSROL         (ILG                           ))
        COMMON /p_point/P_VFSROL         
!
        real :: VFSROW              
        pointer (P_VFSROW         ,VFSROW         (ILG                           ))
        COMMON /p_point/P_VFSROW         
!
                                                                                
        real :: SEED1ROW
        pointer (P_SEED1       ,SEED1ROW       (ILG                           ))
        COMMON /p_point/P_SEED1

        real :: SEED2ROW
        pointer (P_SEED2       ,SEED2ROW       (ILG                           ))
        COMMON /p_point/P_SEED2

        real :: SEED3ROW
        pointer (P_SEED3       ,SEED3ROW       (ILG                           ))
        COMMON /p_point/P_SEED3

        real :: SEED4ROW
        pointer (P_SEED4       ,SEED4ROW       (ILG                           ))
        COMMON /p_point/P_SEED4


        real :: ISEEDROW            
        pointer (P_SEEDT       ,ISEEDROW       (ILG,4                         ))
        COMMON /p_point/P_SEEDT       
!
                                                                                
!                                                                               
!     * EMISSIONS.                                                              
!                                                                               
        real :: EOSTROW             
        pointer (P_EOSTROW        ,EOSTROW        (ILG                           ))
        COMMON /p_point/P_EOSTROW        
!
        real :: EOSTROL             
        pointer (P_EOSTROL        ,EOSTROL        (ILG                           ))
        COMMON /p_point/P_EOSTROL        
!
!                                                                               
        real :: ESCVROW             
        pointer (P_ESCVROW        ,ESCVROW        (ILG                           ))
        COMMON /p_point/P_ESCVROW        
!
        real :: EHCVROW             
        pointer (P_EHCVROW        ,EHCVROW        (ILG                           ))
        COMMON /p_point/P_EHCVROW        
!
        real :: ESEVROW             
        pointer (P_ESEVROW        ,ESEVROW        (ILG                           ))
        COMMON /p_point/P_ESEVROW        
!
        real :: EHEVROW             
        pointer (P_EHEVROW        ,EHEVROW        (ILG                           ))
        COMMON /p_point/P_EHEVROW        
!
!                                                                               
#ifndef transient_aerosol_emissions                                           
        real :: EBWAROW             
        pointer (P_EBWAROW        ,EBWAROW        (ILG,LEVWF                     ))
        COMMON /p_point/P_EBWAROW        
!
        real :: EBWAROL             
        pointer (P_EBWAROL        ,EBWAROL        (ILG,LEVWF                     ))
        COMMON /p_point/P_EBWAROL        
!
        real :: EOWAROW             
        pointer (P_EOWAROW        ,EOWAROW        (ILG,LEVWF                     ))
        COMMON /p_point/P_EOWAROW        
!
        real :: EOWAROL             
        pointer (P_EOWAROL        ,EOWAROL        (ILG,LEVWF                     ))
        COMMON /p_point/P_EOWAROL        
!
        real :: ESWAROW             
        pointer (P_ESWAROW        ,ESWAROW        (ILG,LEVWF                     ))
        COMMON /p_point/P_ESWAROW        
!
        real :: ESWAROL             
        pointer (P_ESWAROL        ,ESWAROL        (ILG,LEVWF                     ))
        COMMON /p_point/P_ESWAROL        
!
!                                                                               
        real :: EBBTROW             
        pointer (P_EBBTROW        ,EBBTROW        (ILG                           ))
        COMMON /p_point/P_EBBTROW        
!
        real :: EOBTROW             
        pointer (P_EOBTROW        ,EOBTROW        (ILG                           ))
        COMMON /p_point/P_EOBTROW        
!
        real :: EBFTROW             
        pointer (P_EBFTROW        ,EBFTROW        (ILG                           ))
        COMMON /p_point/P_EBFTROW        
!
        real :: EOFTROW             
        pointer (P_EOFTROW        ,EOFTROW        (ILG                           ))
        COMMON /p_point/P_EOFTROW        
!
!                                                                               
        real :: ESDTROW             
        pointer (P_ESDTROW        ,ESDTROW        (ILG                           ))
        COMMON /p_point/P_ESDTROW        
!
        real :: ESITROW             
        pointer (P_ESITROW        ,ESITROW        (ILG                           ))
        COMMON /p_point/P_ESITROW        
!
        real :: ESSTROW             
        pointer (P_ESSTROW        ,ESSTROW        (ILG                           ))
        COMMON /p_point/P_ESSTROW        
!
        real :: ESOTROW             
        pointer (P_ESOTROW        ,ESOTROW        (ILG                           ))
        COMMON /p_point/P_ESOTROW        
!
        real :: ESPTROW             
        pointer (P_ESPTROW        ,ESPTROW        (ILG                           ))
        COMMON /p_point/P_ESPTROW        
!
        real :: ESRTROW             
        pointer (P_ESRTROW        ,ESRTROW        (ILG                           ))
        COMMON /p_point/P_ESRTROW        
!
#endif                                                                          
#if defined (transient_aerosol_emissions)                                       
        real :: FBBCROW             
        pointer (P_FBBCROW        ,FBBCROW        (ILG,LEVWF                     ))
        COMMON /p_point/P_FBBCROW        
!
        real :: FBBCROL             
        pointer (P_FBBCROL        ,FBBCROL        (ILG,LEVWF                     ))
        COMMON /p_point/P_FBBCROL        
!
        real :: FAIRROW             
        pointer (P_FAIRROW        ,FAIRROW        (ILG,LEVAIR                    ))
        COMMON /p_point/P_FAIRROW        
!
        real :: FAIRROL             
        pointer (P_FAIRROL        ,FAIRROL        (ILG,LEVAIR                    ))
        COMMON /p_point/P_FAIRROL        
!
#if defined (emists)                                                            
        real :: SAIRROW             
        pointer (P_SAIRROW        ,SAIRROW        (ILG                           ))
        COMMON /p_point/P_SAIRROW        
!
        real :: SSFCROW             
        pointer (P_SSFCROW        ,SSFCROW        (ILG                           ))
        COMMON /p_point/P_SSFCROW        
!
        real :: SBIOROW             
        pointer (P_SBIOROW        ,SBIOROW        (ILG                           ))
        COMMON /p_point/P_SBIOROW        
!
        real :: SSHIROW             
        pointer (P_SSHIROW        ,SSHIROW        (ILG                           ))
        COMMON /p_point/P_SSHIROW        
!
        real :: SSTKROW             
        pointer (P_SSTKROW        ,SSTKROW        (ILG                           ))
        COMMON /p_point/P_SSTKROW        
!
        real :: SFIRROW             
        pointer (P_SFIRROW        ,SFIRROW        (ILG                           ))
        COMMON /p_point/P_SFIRROW        
!
        real :: SAIRROL             
        pointer (P_SAIRROL        ,SAIRROL        (ILG                           ))
        COMMON /p_point/P_SAIRROL        
!
        real :: SSFCROL             
        pointer (P_SSFCROL        ,SSFCROL        (ILG                           ))
        COMMON /p_point/P_SSFCROL        
!
        real :: SBIOROL             
        pointer (P_SBIOROL        ,SBIOROL        (ILG                           ))
        COMMON /p_point/P_SBIOROL        
!
        real :: SSHIROL             
        pointer (P_SSHIROL        ,SSHIROL        (ILG                           ))
        COMMON /p_point/P_SSHIROL        
!
        real :: SSTKROL             
        pointer (P_SSTKROL        ,SSTKROL        (ILG                           ))
        COMMON /p_point/P_SSTKROL        
!
        real :: SFIRROL             
        pointer (P_SFIRROL        ,SFIRROL        (ILG                           ))
        COMMON /p_point/P_SFIRROL        
!
        real :: OAIRROW             
        pointer (P_OAIRROW        ,OAIRROW        (ILG                           ))
        COMMON /p_point/P_OAIRROW        
!
        real :: OSFCROW             
        pointer (P_OSFCROW        ,OSFCROW        (ILG                           ))
        COMMON /p_point/P_OSFCROW        
!
        real :: OBIOROW             
        pointer (P_OBIOROW        ,OBIOROW        (ILG                           ))
        COMMON /p_point/P_OBIOROW        
!
        real :: OSHIROW             
        pointer (P_OSHIROW        ,OSHIROW        (ILG                           ))
        COMMON /p_point/P_OSHIROW        
!
        real :: OSTKROW             
        pointer (P_OSTKROW        ,OSTKROW        (ILG                           ))
        COMMON /p_point/P_OSTKROW        
!
        real :: OFIRROW             
        pointer (P_OFIRROW        ,OFIRROW        (ILG                           ))
        COMMON /p_point/P_OFIRROW        
!
        real :: OAIRROL             
        pointer (P_OAIRROL        ,OAIRROL        (ILG                           ))
        COMMON /p_point/P_OAIRROL        
!
        real :: OSFCROL             
        pointer (P_OSFCROL        ,OSFCROL        (ILG                           ))
        COMMON /p_point/P_OSFCROL        
!
        real :: OBIOROL             
        pointer (P_OBIOROL        ,OBIOROL        (ILG                           ))
        COMMON /p_point/P_OBIOROL        
!
        real :: OSHIROL             
        pointer (P_OSHIROL        ,OSHIROL        (ILG                           ))
        COMMON /p_point/P_OSHIROL        
!
        real :: OSTKROL             
        pointer (P_OSTKROL        ,OSTKROL        (ILG                           ))
        COMMON /p_point/P_OSTKROL        
!
        real :: OFIRROL             
        pointer (P_OFIRROL        ,OFIRROL        (ILG                           ))
        COMMON /p_point/P_OFIRROL        
!
        real :: BAIRROW             
        pointer (P_BAIRROW        ,BAIRROW        (ILG                           ))
        COMMON /p_point/P_BAIRROW        
!
        real :: BSFCROW             
        pointer (P_BSFCROW        ,BSFCROW        (ILG                           ))
        COMMON /p_point/P_BSFCROW        
!
        real :: BBIOROW             
        pointer (P_BBIOROW        ,BBIOROW        (ILG                           ))
        COMMON /p_point/P_BBIOROW        
!
        real :: BSHIROW             
        pointer (P_BSHIROW        ,BSHIROW        (ILG                           ))
        COMMON /p_point/P_BSHIROW        
!
        real :: BSTKROW             
        pointer (P_BSTKROW        ,BSTKROW        (ILG                           ))
        COMMON /p_point/P_BSTKROW        
!
        real :: BFIRROW             
        pointer (P_BFIRROW        ,BFIRROW        (ILG                           ))
        COMMON /p_point/P_BFIRROW        
!
        real :: BAIRROL             
        pointer (P_BAIRROL        ,BAIRROL        (ILG                           ))
        COMMON /p_point/P_BAIRROL        
!
        real :: BSFCROL             
        pointer (P_BSFCROL        ,BSFCROL        (ILG                           ))
        COMMON /p_point/P_BSFCROL        
!
        real :: BBIOROL             
        pointer (P_BBIOROL        ,BBIOROL        (ILG                           ))
        COMMON /p_point/P_BBIOROL        
!
        real :: BSHIROL             
        pointer (P_BSHIROL        ,BSHIROL        (ILG                           ))
        COMMON /p_point/P_BSHIROL        
!
        real :: BSTKROL             
        pointer (P_BSTKROL        ,BSTKROL        (ILG                           ))
        COMMON /p_point/P_BSTKROL        
!
        real :: BFIRROL             
        pointer (P_BFIRROL        ,BFIRROL        (ILG                           ))
        COMMON /p_point/P_BFIRROL        
!
#endif                                                                          
#endif                                                                          
#if defined (pla)                                                               
#if defined (pfrc)                                                              
        real :: AMLDFROW            
        pointer (P_AMLDFROW       ,AMLDFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_AMLDFROW       
!
        real :: AMLDFROL            
        pointer (P_AMLDFROL       ,AMLDFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_AMLDFROL       
!
        real :: REAMFROW            
        pointer (P_REAMFROW       ,REAMFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_REAMFROW       
!
        real :: REAMFROL            
        pointer (P_REAMFROL       ,REAMFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_REAMFROL       
!
        real :: VEAMFROW            
        pointer (P_VEAMFROW       ,VEAMFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_VEAMFROW       
!
        real :: VEAMFROL            
        pointer (P_VEAMFROL       ,VEAMFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_VEAMFROL       
!
        real :: FR1FROW             
        pointer (P_FR1FROW        ,FR1FROW        (ILG,ILEV                      ))
        COMMON /p_point/P_FR1FROW        
!
        real :: FR1FROL             
        pointer (P_FR1FROL        ,FR1FROL        (ILG,ILEV                      ))
        COMMON /p_point/P_FR1FROL        
!
        real :: FR2FROW             
        pointer (P_FR2FROW        ,FR2FROW        (ILG,ILEV                      ))
        COMMON /p_point/P_FR2FROW        
!
        real :: FR2FROL             
        pointer (P_FR2FROL        ,FR2FROL        (ILG,ILEV                      ))
        COMMON /p_point/P_FR2FROL        
!
        real :: SSLDFROW            
        pointer (P_SSLDFROW       ,SSLDFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_SSLDFROW       
!
        real :: SSLDFROL            
        pointer (P_SSLDFROL       ,SSLDFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_SSLDFROL       
!
        real :: RESSFROW            
        pointer (P_RESSFROW       ,RESSFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_RESSFROW       
!
        real :: RESSFROL            
        pointer (P_RESSFROL       ,RESSFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_RESSFROL       
!
        real :: VESSFROW            
        pointer (P_VESSFROW       ,VESSFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_VESSFROW       
!
        real :: VESSFROL            
        pointer (P_VESSFROL       ,VESSFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_VESSFROL       
!
        real :: DSLDFROW            
        pointer (P_DSLDFROW       ,DSLDFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_DSLDFROW       
!
        real :: DSLDFROL            
        pointer (P_DSLDFROL       ,DSLDFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_DSLDFROL       
!
        real :: REDSFROW            
        pointer (P_REDSFROW       ,REDSFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_REDSFROW       
!
        real :: REDSFROL            
        pointer (P_REDSFROL       ,REDSFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_REDSFROL       
!
        real :: VEDSFROW            
        pointer (P_VEDSFROW       ,VEDSFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_VEDSFROW       
!
        real :: VEDSFROL            
        pointer (P_VEDSFROL       ,VEDSFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_VEDSFROL       
!
        real :: BCLDFROW            
        pointer (P_BCLDFROW       ,BCLDFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_BCLDFROW       
!
        real :: BCLDFROL            
        pointer (P_BCLDFROL       ,BCLDFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_BCLDFROL       
!
        real :: REBCFROW            
        pointer (P_REBCFROW       ,REBCFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_REBCFROW       
!
        real :: REBCFROL            
        pointer (P_REBCFROL       ,REBCFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_REBCFROL       
!
        real :: VEBCFROW            
        pointer (P_VEBCFROW       ,VEBCFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_VEBCFROW       
!
        real :: VEBCFROL            
        pointer (P_VEBCFROL       ,VEBCFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_VEBCFROL       
!
        real :: OCLDFROW            
        pointer (P_OCLDFROW       ,OCLDFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_OCLDFROW       
!
        real :: OCLDFROL            
        pointer (P_OCLDFROL       ,OCLDFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_OCLDFROL       
!
        real :: REOCFROW            
        pointer (P_REOCFROW       ,REOCFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_REOCFROW       
!
        real :: REOCFROL            
        pointer (P_REOCFROL       ,REOCFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_REOCFROL       
!
        real :: VEOCFROW            
        pointer (P_VEOCFROW       ,VEOCFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_VEOCFROW       
!
        real :: VEOCFROL            
        pointer (P_VEOCFROL       ,VEOCFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_VEOCFROL       
!
        real :: ZCDNFROW            
        pointer (P_ZCDNFROW       ,ZCDNFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_ZCDNFROW       
!
        real :: ZCDNFROL            
        pointer (P_ZCDNFROL       ,ZCDNFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_ZCDNFROL       
!
        real :: BCICFROW            
        pointer (P_BCICFROW       ,BCICFROW       (ILG,ILEV                      ))
        COMMON /p_point/P_BCICFROW       
!
        real :: BCICFROL            
        pointer (P_BCICFROL       ,BCICFROL       (ILG,ILEV                      ))
        COMMON /p_point/P_BCICFROL       
!
        real :: BCDPFROW            
        pointer (P_BCDPFROW       ,BCDPFROW       (ILG                           ))
        COMMON /p_point/P_BCDPFROW       
!
        real :: BCDPFROL            
        pointer (P_BCDPFROL       ,BCDPFROL       (ILG                           ))
        COMMON /p_point/P_BCDPFROL       
!
#endif                                                                          
#endif                                                                          
!                                                                               
!     * GENERAL TRACER ARRAYS.                                                  
!                                                                               
        real :: XFSROW              
        pointer (P_XFSROW         ,XFSROW         (ILG,NTRAC                     ))
        COMMON /p_point/P_XFSROW         
!
        real :: XSFXROL             
        pointer (P_XSFXROL        ,XSFXROL        (ILG,NTRAC                     ))
        COMMON /p_point/P_XSFXROL        
!
        real :: XSFXROW             
        pointer (P_XSFXROW        ,XSFXROW        (ILG,NTRAC                     ))
        COMMON /p_point/P_XSFXROW        
!
        real :: XSRFROL             
        pointer (P_XSRFROL        ,XSRFROL        (ILG,NTRAC                     ))
        COMMON /p_point/P_XSRFROL        
!
        real :: XSRFROW             
        pointer (P_XSRFROW        ,XSRFROW        (ILG,NTRAC                     ))
        COMMON /p_point/P_XSRFROW        
!
        real :: XTPFROM             
        pointer (P_XTPFROM        ,XTPFROM        (ILG,NTRAC                     ))
        COMMON /p_point/P_XTPFROM        
!
        real :: XTPHROM             
        pointer (P_XTPHROM        ,XTPHROM        (ILG,NTRAC                     ))
        COMMON /p_point/P_XTPHROM        
!
        real :: XTPTROM             
        pointer (P_XTPTROM        ,XTPTROM        (ILG,NTRAC                     ))
        COMMON /p_point/P_XTPTROM        
!
        real :: XTVIROW             
        pointer (P_XTVIROW        ,XTVIROW        (ILG,NTRAC                     ))
        COMMON /p_point/P_XTVIROW        
!
        real :: XTVIROM             
        pointer (P_XTVIROM        ,XTVIROM        (ILG,NTRAC                     ))
        COMMON /p_point/P_XTVIROM        
!
        real :: XWF0ROL             
        pointer (P_XWF0ROL        ,XWF0ROL        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XWF0ROL        
!
        real :: XWFMROL             
        pointer (P_XWFMROL        ,XWFMROL        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XWFMROL        
!
!                                                                               
!     * LAND SURFACE SCHEME ARRAYS.                                             
!                                                                               
        real :: ALICROT             
        pointer (P_ALICROT        ,ALICROT        (ILG,NTLD,ICAN+1               ))
        COMMON /p_point/P_ALICROT        
!
        real :: ALVCROT             
        pointer (P_ALVCROT        ,ALVCROT        (ILG,NTLD,ICAN+1               ))
        COMMON /p_point/P_ALVCROT        
!
        real :: CLAYROT             
        pointer (P_CLAYROT        ,CLAYROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_CLAYROT        
!
        real :: CMASROT             
        pointer (P_CMASROT        ,CMASROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_CMASROT        
!
        real :: DZGROW              
        pointer (P_DZGROW         ,DZGROW         (ILG,IGND                      ))
        COMMON /p_point/P_DZGROW         
!
        real :: FCANROT             
        pointer (P_FCANROT        ,FCANROT        (ILG,NTLD,ICAN+1               ))
        COMMON /p_point/P_FCANROT        
!
        real :: GFLXROW             
        pointer (P_GFLXROW        ,GFLXROW        (ILG,IGND                      ))
        COMMON /p_point/P_GFLXROW        
!
        real :: HFCGROW             
        pointer (P_HFCGROW        ,HFCGROW        (ILG,IGND                      ))
        COMMON /p_point/P_HFCGROW        
!
        real :: HMFGROW             
        pointer (P_HMFGROW        ,HMFGROW        (ILG,IGND                      ))
        COMMON /p_point/P_HMFGROW        
!
        real :: LAMNROT             
        pointer (P_LAMNROT        ,LAMNROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_LAMNROT        
!
        real :: LAMXROT             
        pointer (P_LAMXROT        ,LAMXROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_LAMXROT        
!
        real :: LNZ0ROT             
        pointer (P_LNZ0ROT        ,LNZ0ROT        (ILG,NTLD,ICAN+1               ))
        COMMON /p_point/P_LNZ0ROT        
!
        real :: ORGMROT             
        pointer (P_ORGMROT        ,ORGMROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_ORGMROT        
!
        real :: PORGROW             
        pointer (P_PORGROW        ,PORGROW        (ILG,IGND                      ))
        COMMON /p_point/P_PORGROW        
!
        real :: FCAPROW             
        pointer (P_FCAPROW        ,FCAPROW        (ILG,IGND                      ))
        COMMON /p_point/P_FCAPROW        
!
        real :: DLZWROT             
        pointer (P_DLZWROT        ,DLZWROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_DLZWROT        
!
        real :: PORGROT             
        pointer (P_PORGROT        ,PORGROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_PORGROT        
!
        real :: THFCROT             
        pointer (P_THFCROT        ,THFCROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THFCROT        
!
        real :: THLWROT             
        pointer (P_THLWROT        ,THLWROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLWROT        
!
        real :: THRROT              
        pointer (P_THRROT         ,THRROT         (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THRROT         
!
        real :: THMROT              
        pointer (P_THMROT         ,THMROT         (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THMROT         
!
        real :: BIROT               
        pointer (P_BIROT          ,BIROT          (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_BIROT          
!
        real :: PSISROT             
        pointer (P_PSISROT        ,PSISROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_PSISROT        
!
        real :: GRKSROT             
        pointer (P_GRKSROT        ,GRKSROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_GRKSROT        
!
        real :: THRAROT             
        pointer (P_THRAROT        ,THRAROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THRAROT        
!
        real :: HCPSROT             
        pointer (P_HCPSROT        ,HCPSROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_HCPSROT        
!
        real :: TCSROT              
        pointer (P_TCSROT         ,TCSROT         (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TCSROT         
!
        real :: PSIWROT             
        pointer (P_PSIWROT        ,PSIWROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_PSIWROT        
!
        real :: ZBTWROT             
        pointer (P_ZBTWROT        ,ZBTWROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_ZBTWROT        
!
        real :: ISNDROT             
        pointer (P_ISNDROT        ,ISNDROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_ISNDROT        
!
        real :: QFVGROW             
        pointer (P_QFVGROW        ,QFVGROW        (ILG,IGND                      ))
        COMMON /p_point/P_QFVGROW        
!
        real :: ROOTROT             
        pointer (P_ROOTROT        ,ROOTROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_ROOTROT        
!
        real :: SANDROT             
        pointer (P_SANDROT        ,SANDROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_SANDROT        
!
        real :: TGROW               
        pointer (P_TGROW          ,TGROW          (ILG,IGND                      ))
        COMMON /p_point/P_TGROW          
!
        real :: TGROT               
        pointer (P_TGROT          ,TGROT          (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TGROT          
!
        real :: THICROT             
        pointer (P_THICROT        ,THICROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THICROT        
!
        real :: THLQROT             
        pointer (P_THLQROT        ,THLQROT        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLQROT        
!
        real :: WGFROW              
        pointer (P_WGFROW         ,WGFROW         (ILG,IGND                      ))
        COMMON /p_point/P_WGFROW         
!
        real :: WGLROW              
        pointer (P_WGLROW         ,WGLROW         (ILG,IGND                      ))
        COMMON /p_point/P_WGLROW         
!
!                                                                               
        real :: ANROW               
        pointer (P_ANROW          ,ANROW          (ILG                           ))
        COMMON /p_point/P_ANROW          
!
        real :: ANROT               
        pointer (P_ANROT          ,ANROT          (ILG,IM                        ))
        COMMON /p_point/P_ANROT          
!
        real :: DPTHROT             
        pointer (P_DPTHROT        ,DPTHROT        (ILG,NTLD                      ))
        COMMON /p_point/P_DPTHROT        
!
        real :: ALGDVROT            
        pointer (P_ALGDVROT       ,ALGDVROT       (ILG,NTLD                      ))
        COMMON /p_point/P_ALGDVROT       
!
        real :: ALGDNROT            
        pointer (P_ALGDNROT       ,ALGDNROT       (ILG,NTLD                      ))
        COMMON /p_point/P_ALGDNROT       
!
        real :: ALGWVROT            
        pointer (P_ALGWVROT       ,ALGWVROT       (ILG,NTLD                      ))
        COMMON /p_point/P_ALGWVROT       
!
        real :: ALGWNROT            
        pointer (P_ALGWNROT       ,ALGWNROT       (ILG,NTLD                      ))
        COMMON /p_point/P_ALGWNROT       
!
        real :: IGDRROT             
        pointer (P_IGDRROT        ,IGDRROT        (ILG,NTLD                      ))
        COMMON /p_point/P_IGDRROT        
!
        real :: DPTHROW             
        pointer (P_DPTHROW        ,DPTHROW        (ILG                           ))
        COMMON /p_point/P_DPTHROW        
!
        real :: DRNROT              
        pointer (P_DRNROT         ,DRNROT         (ILG,NTLD                      ))
        COMMON /p_point/P_DRNROT         
!
        real :: DRROW               
        pointer (P_DRROW          ,DRROW          (ILG                           ))
        COMMON /p_point/P_DRROW          
!
        real :: FLGGROW             
        pointer (P_FLGGROW        ,FLGGROW        (ILG                           ))
        COMMON /p_point/P_FLGGROW        
!
        real :: FLGNROW             
        pointer (P_FLGNROW        ,FLGNROW        (ILG                           ))
        COMMON /p_point/P_FLGNROW        
!
        real :: FLGVROW             
        pointer (P_FLGVROW        ,FLGVROW        (ILG                           ))
        COMMON /p_point/P_FLGVROW        
!
        real :: FNROW               
        pointer (P_FNROW          ,FNROW          (ILG                           ))
        COMMON /p_point/P_FNROW          
!
        real :: FSGGROW             
        pointer (P_FSGGROW        ,FSGGROW        (ILG                           ))
        COMMON /p_point/P_FSGGROW        
!
        real :: FSGNROW             
        pointer (P_FSGNROW        ,FSGNROW        (ILG                           ))
        COMMON /p_point/P_FSGNROW        
!
        real :: FSGVROW             
        pointer (P_FSGVROW        ,FSGVROW        (ILG                           ))
        COMMON /p_point/P_FSGVROW        
!
        real :: FVGROW              
        pointer (P_FVGROW         ,FVGROW         (ILG                           ))
        COMMON /p_point/P_FVGROW         
!
        real :: FVNROW              
        pointer (P_FVNROW         ,FVNROW         (ILG                           ))
        COMMON /p_point/P_FVNROW         
!
        real :: GAROW               
        pointer (P_GAROW          ,GAROW          (ILG                           ))
        COMMON /p_point/P_GAROW          
!
        real :: HBLROW              
        pointer (P_HBLROW         ,HBLROW         (ILG                           ))
        COMMON /p_point/P_HBLROW         
!
        real :: HFCNROW             
        pointer (P_HFCNROW        ,HFCNROW        (ILG                           ))
        COMMON /p_point/P_HFCNROW        
!
        real :: HFCVROW             
        pointer (P_HFCVROW        ,HFCVROW        (ILG                           ))
        COMMON /p_point/P_HFCVROW        
!
        real :: HFLGROW             
        pointer (P_HFLGROW        ,HFLGROW        (ILG                           ))
        COMMON /p_point/P_HFLGROW        
!
        real :: HFLNROW             
        pointer (P_HFLNROW        ,HFLNROW        (ILG                           ))
        COMMON /p_point/P_HFLNROW        
!
        real :: HFLVROW             
        pointer (P_HFLVROW        ,HFLVROW        (ILG                           ))
        COMMON /p_point/P_HFLVROW        
!
        real :: HFSGROW             
        pointer (P_HFSGROW        ,HFSGROW        (ILG                           ))
        COMMON /p_point/P_HFSGROW        
!
        real :: HFSNROW             
        pointer (P_HFSNROW        ,HFSNROW        (ILG                           ))
        COMMON /p_point/P_HFSNROW        
!
        real :: HFSVROW             
        pointer (P_HFSVROW        ,HFSVROW        (ILG                           ))
        COMMON /p_point/P_HFSVROW        
!
        real :: HMFNROW             
        pointer (P_HMFNROW        ,HMFNROW        (ILG                           ))
        COMMON /p_point/P_HMFNROW        
!
        real :: HMFVROW             
        pointer (P_HMFVROW        ,HMFVROW        (ILG                           ))
        COMMON /p_point/P_HMFVROW        
!
        real :: ILMOROW             
        pointer (P_ILMOROW        ,ILMOROW        (ILG                           ))
        COMMON /p_point/P_ILMOROW        
!
        real :: MVROT               
        pointer (P_MVROT          ,MVROT          (ILG,NTLD                      ))
        COMMON /p_point/P_MVROT          
!
        real :: MVROW               
        pointer (P_MVROW          ,MVROW          (ILG                           ))
        COMMON /p_point/P_MVROW          
!
        real :: PCPNROW             
        pointer (P_PCPNROW        ,PCPNROW        (ILG                           ))
        COMMON /p_point/P_PCPNROW        
!
        real :: PETROW              
        pointer (P_PETROW         ,PETROW         (ILG                           ))
        COMMON /p_point/P_PETROW         
!
        real :: PIGROW              
        pointer (P_PIGROW         ,PIGROW         (ILG                           ))
        COMMON /p_point/P_PIGROW         
!
        real :: PINROW              
        pointer (P_PINROW         ,PINROW         (ILG                           ))
        COMMON /p_point/P_PINROW         
!
        real :: PIVFROW             
        pointer (P_PIVFROW        ,PIVFROW        (ILG                           ))
        COMMON /p_point/P_PIVFROW        
!
        real :: PIVLROW             
        pointer (P_PIVLROW        ,PIVLROW        (ILG                           ))
        COMMON /p_point/P_PIVLROW        
!
        real :: QFGROW              
        pointer (P_QFGROW         ,QFGROW         (ILG                           ))
        COMMON /p_point/P_QFGROW         
!
        real :: QFNROW              
        pointer (P_QFNROW         ,QFNROW         (ILG                           ))
        COMMON /p_point/P_QFNROW         
!
        real :: QFVFROW             
        pointer (P_QFVFROW        ,QFVFROW        (ILG                           ))
        COMMON /p_point/P_QFVFROW        
!
        real :: QFVLROW             
        pointer (P_QFVLROW        ,QFVLROW        (ILG                           ))
        COMMON /p_point/P_QFVLROW        
!
        real :: RHONROW             
        pointer (P_RHONROW        ,RHONROW        (ILG                           ))
        COMMON /p_point/P_RHONROW        
!
        real :: RHONROT             
        pointer (P_RHONROT        ,RHONROT        (ILG,IM                        ))
        COMMON /p_point/P_RHONROT        
!
        real :: ROFBROW             
        pointer (P_ROFBROW        ,ROFBROW        (ILG                           ))
        COMMON /p_point/P_ROFBROW        
!
        real :: REFROT              
        pointer (P_REFROT         ,REFROT         (ILG,IM                        ))
        COMMON /p_point/P_REFROT         
!
        real :: REFROW              
        pointer (P_REFROW         ,REFROW         (ILG                           ))
        COMMON /p_point/P_REFROW         
!
        real :: BCSNROT             
        pointer (P_BCSNROT        ,BCSNROT        (ILG,IM                        ))
        COMMON /p_point/P_BCSNROT        
!
        real :: BCSNROW             
        pointer (P_BCSNROW        ,BCSNROW        (ILG                           ))
        COMMON /p_point/P_BCSNROW        
!
        real :: ROFNROW             
        pointer (P_ROFNROW        ,ROFNROW        (ILG                           ))
        COMMON /p_point/P_ROFNROW        
!
        real :: ROFOROL             
        pointer (P_ROFOROL        ,ROFOROL        (ILG                           ))
        COMMON /p_point/P_ROFOROL        
!
        real :: ROFOROW             
        pointer (P_ROFOROW        ,ROFOROW        (ILG                           ))
        COMMON /p_point/P_ROFOROW        
!
        real :: ROFROW              
        pointer (P_ROFROW         ,ROFROW         (ILG                           ))
        COMMON /p_point/P_ROFROW         
!
        real :: ROFSROW             
        pointer (P_ROFSROW        ,ROFSROW        (ILG                           ))
        COMMON /p_point/P_ROFSROW        
!
        real :: ROFVROW             
        pointer (P_ROFVROW        ,ROFVROW        (ILG                           ))
        COMMON /p_point/P_ROFVROW        
!
        real :: ROVGROW             
        pointer (P_ROVGROW        ,ROVGROW        (ILG                           ))
        COMMON /p_point/P_ROVGROW        
!
        real :: SKYGROW             
        pointer (P_SKYGROW        ,SKYGROW        (ILG                           ))
        COMMON /p_point/P_SKYGROW        
!
        real :: SKYNROW             
        pointer (P_SKYNROW        ,SKYNROW        (ILG                           ))
        COMMON /p_point/P_SKYNROW        
!
        real :: SMLTROW             
        pointer (P_SMLTROW        ,SMLTROW        (ILG                           ))
        COMMON /p_point/P_SMLTROW        
!
        real :: SOCIROT             
        pointer (P_SOCIROT        ,SOCIROT        (ILG,NTLD                      ))
        COMMON /p_point/P_SOCIROT        
!
        real :: TBASROW             
        pointer (P_TBASROW        ,TBASROW        (ILG                           ))
        COMMON /p_point/P_TBASROW        
!
        real :: TBASROT             
        pointer (P_TBASROT        ,TBASROT        (ILG,NTLD                      ))
        COMMON /p_point/P_TBASROT        
!
        real :: TNROW               
        pointer (P_TNROW          ,TNROW          (ILG                           ))
        COMMON /p_point/P_TNROW          
!
        real :: TNROT               
        pointer (P_TNROT          ,TNROT          (ILG,IM                        ))
        COMMON /p_point/P_TNROT          
!
        real :: TTROW               
        pointer (P_TTROW          ,TTROW          (ILG                           ))
        COMMON /p_point/P_TTROW          
!
        real :: TTROT               
        pointer (P_TTROT          ,TTROT          (ILG,NTLD                      ))
        COMMON /p_point/P_TTROT          
!
        real :: TVROW               
        pointer (P_TVROW          ,TVROW          (ILG                           ))
        COMMON /p_point/P_TVROW          
!
        real :: TVROT               
        pointer (P_TVROT          ,TVROT          (ILG,NTLD                      ))
        COMMON /p_point/P_TVROT          
!
        real :: UEROW               
        pointer (P_UEROW          ,UEROW          (ILG                           ))
        COMMON /p_point/P_UEROW          
!
        real :: WTABROW             
        pointer (P_WTABROW        ,WTABROW        (ILG                           ))
        COMMON /p_point/P_WTABROW        
!
        real :: WTRGROW             
        pointer (P_WTRGROW        ,WTRGROW        (ILG                           ))
        COMMON /p_point/P_WTRGROW        
!
        real :: WTRNROW             
        pointer (P_WTRNROW        ,WTRNROW        (ILG                           ))
        COMMON /p_point/P_WTRNROW        
!
        real :: WTRVROW             
        pointer (P_WTRVROW        ,WTRVROW        (ILG                           ))
        COMMON /p_point/P_WTRVROW        
!
        real :: WVFROW              
        pointer (P_WVFROW         ,WVFROW         (ILG                           ))
        COMMON /p_point/P_WVFROW         
!
        real :: WVFROT              
        pointer (P_WVFROT         ,WVFROT         (ILG,NTLD                      ))
        COMMON /p_point/P_WVFROT         
!
        real :: WVLROW              
        pointer (P_WVLROW         ,WVLROW         (ILG                           ))
        COMMON /p_point/P_WVLROW         
!
        real :: WVLROT              
        pointer (P_WVLROT         ,WVLROT         (ILG,NTLD                      ))
        COMMON /p_point/P_WVLROT         
!
        real :: ZNROW               
        pointer (P_ZNROW          ,ZNROW          (ILG                           ))
        COMMON /p_point/P_ZNROW          
!
        real :: DEPBROW             
        pointer (P_DEPBROW        ,DEPBROW        (ILG                           ))
        COMMON /p_point/P_DEPBROW        
!
        real :: TPNDROT             
        pointer (P_TPNDROT        ,TPNDROT        (ILG,NTLD                      ))
        COMMON /p_point/P_TPNDROT        
!
        real :: ZPNDROW             
        pointer (P_ZPNDROW        ,ZPNDROW        (ILG                           ))
        COMMON /p_point/P_ZPNDROW        
!
        real :: ZPNDROT             
        pointer (P_ZPNDROT        ,ZPNDROT        (ILG,NTLD                      ))
        COMMON /p_point/P_ZPNDROT        
!
        real :: TAVROT              
        pointer (P_TAVROT         ,TAVROT         (ILG,NTLD                      ))
        COMMON /p_point/P_TAVROT         
!
        real :: QAVROT              
        pointer (P_QAVROT         ,QAVROT         (ILG,NTLD                      ))
        COMMON /p_point/P_QAVROT         
!
        real :: WSNOROW             
        pointer (P_WSNOROW        ,WSNOROW        (ILG                           ))
        COMMON /p_point/P_WSNOROW        
!
        real :: WSNOROT             
        pointer (P_WSNOROT        ,WSNOROT        (ILG,NTLD                      ))
        COMMON /p_point/P_WSNOROT        
!
                                                                                
        real :: FAREROT             
        pointer (P_FAREROT        ,FAREROT        (ILG,IM                        ))
        COMMON /p_point/P_FAREROT        
!
        real :: TSFSROT             
        pointer (P_TSFSROT        ,TSFSROT        (ILG,NTLD,4                    ))
        COMMON /p_point/P_TSFSROT        
!
#if defined (coupler_ctem) || defined (agcm_ctem)                               
!                                                                               
!     * CTEM RELATED VARIABLES                                                  
!                                                                               
        real :: RMATCROT            
        pointer (P_RMATCROT       ,RMATCROT       (ILG,NTLD,ICAN,  IGND          ))
        COMMON /p_point/P_RMATCROT       
!
        real :: RTCTMROT            
        pointer (P_RTCTMROT       ,RTCTMROT       (ILG,NTLD,ICTEM, IGND          ))
        COMMON /p_point/P_RTCTMROT       
!
                                                                                
        real :: AILCROT             
        pointer (P_AILCROT        ,AILCROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_AILCROT        
!
        real :: PAICROT             
        pointer (P_PAICROT        ,PAICROT        (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_PAICROT        
!
        real :: SLAICROT            
        pointer (P_SLAICROT       ,SLAICROT       (ILG,NTLD,ICAN                 ))
        COMMON /p_point/P_SLAICROT       
!
                                                                                
        real :: FCANCROT            
        pointer (P_FCANCROT       ,FCANCROT       (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_FCANCROT       
!
        real :: AILCGROT            
        pointer (P_AILCGROT       ,AILCGROT       (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_AILCGROT       
!
        real :: SLAIROT             
        pointer (P_SLAIROT        ,SLAIROT        (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_SLAIROT        
!
        real :: CO2CG1ROT           
        pointer (P_CO2CG1ROT      ,CO2CG1ROT      (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_CO2CG1ROT      
!
        real :: CO2CG2ROT           
        pointer (P_CO2CG2ROT      ,CO2CG2ROT      (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_CO2CG2ROT      
!
        real :: CO2CS1ROT           
        pointer (P_CO2CS1ROT      ,CO2CS1ROT      (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_CO2CS1ROT      
!
        real :: CO2CS2ROT           
        pointer (P_CO2CS2ROT      ,CO2CS2ROT      (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_CO2CS2ROT      
!
        real :: ANCGRTL             
        pointer (P_ANCGRTL        ,ANCGRTL        (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_ANCGRTL        
!
        real :: ANCSRTL             
        pointer (P_ANCSRTL        ,ANCSRTL        (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_ANCSRTL        
!
        real :: RMLCGRTL            
        pointer (P_RMLCGRTL       ,RMLCGRTL       (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_RMLCGRTL       
!
        real :: RMLCSRTL            
        pointer (P_RMLCSRTL       ,RMLCSRTL       (ILG,NTLD,ICTEM                ))
        COMMON /p_point/P_RMLCSRTL       
!
                                                                                
        real :: FSNOWROT            
        pointer (P_FSNOWROT       ,FSNOWROT       (ILG,NTLD                      ))
        COMMON /p_point/P_FSNOWROT       
!
        real :: FSNOWRTL            
        pointer (P_FSNOWRTL       ,FSNOWRTL       (ILG,NTLD                      ))
        COMMON /p_point/P_FSNOWRTL       
!
        real :: TCANOROT            
        pointer (P_TCANOROT       ,TCANOROT       (ILG,NTLD                      ))
        COMMON /p_point/P_TCANOROT       
!
        real :: TCANORTL            
        pointer (P_TCANORTL       ,TCANORTL       (ILG,NTLD                      ))
        COMMON /p_point/P_TCANORTL       
!
        real :: TCANSROT            
        pointer (P_TCANSROT       ,TCANSROT       (ILG,NTLD                      ))
        COMMON /p_point/P_TCANSROT       
!
        real :: TCANSRTL            
        pointer (P_TCANSRTL       ,TCANSRTL       (ILG,NTLD                      ))
        COMMON /p_point/P_TCANSRTL       
!
        real :: TARTL               
        pointer (P_TARTL          ,TARTL          (ILG,NTLD                      ))
        COMMON /p_point/P_TARTL          
!
        real :: CFLUXCSROT          
        pointer (P_CFLUXCSROT     ,CFLUXCSROT     (ILG,NTLD                      ))
        COMMON /p_point/P_CFLUXCSROT     
!
        real :: CFLUXCGROT          
        pointer (P_CFLUXCGROT     ,CFLUXCGROT     (ILG,NTLD                      ))
        COMMON /p_point/P_CFLUXCGROT     
!
                                                                                
        real :: TBARRTL             
        pointer (P_TBARRTL        ,TBARRTL        (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARRTL        
!
        real :: TBARCROT            
        pointer (P_TBARCROT       ,TBARCROT       (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARCROT       
!
        real :: TBARCRTL            
        pointer (P_TBARCRTL       ,TBARCRTL       (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARCRTL       
!
        real :: TBARCSROT           
        pointer (P_TBARCSROT      ,TBARCSROT      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARCSROT      
!
        real :: TBARCSRTL           
        pointer (P_TBARCSRTL      ,TBARCSRTL      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARCSRTL      
!
        real :: TBARGROT            
        pointer (P_TBARGROT       ,TBARGROT       (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARGROT       
!
        real :: TBARGRTL            
        pointer (P_TBARGRTL       ,TBARGRTL       (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARGRTL       
!
        real :: TBARGSROT           
        pointer (P_TBARGSROT      ,TBARGSROT      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARGSROT      
!
        real :: TBARGSRTL           
        pointer (P_TBARGSRTL      ,TBARGSRTL      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_TBARGSRTL      
!
        real :: THLIQCROT           
        pointer (P_THLIQCROT      ,THLIQCROT      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLIQCROT      
!
        real :: THLIQCRTL           
        pointer (P_THLIQCRTL      ,THLIQCRTL      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLIQCRTL      
!
        real :: THLIQGROT           
        pointer (P_THLIQGROT      ,THLIQGROT      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLIQGROT      
!
        real :: THLIQGRTL           
        pointer (P_THLIQGRTL      ,THLIQGRTL      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THLIQGRTL      
!
        real :: THICECROT           
        pointer (P_THICECROT      ,THICECROT      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THICECROT      
!
        real :: THICECRTL           
        pointer (P_THICECRTL      ,THICECRTL      (ILG,NTLD,IGND                 ))
        COMMON /p_point/P_THICECRTL      
!
#endif                                                                          
!                                                                               
#if defined (explvol)                                                           
        real :: VTAUROW             
        pointer (P_VTAUROW        ,VTAUROW        (ILG                           ))
        COMMON /p_point/P_VTAUROW        
!
        real :: VTAUROL             
        pointer (P_VTAUROL        ,VTAUROL        (ILG                           ))
        COMMON /p_point/P_VTAUROL        
!
        real :: TROPROW             
        pointer (P_TROPROW        ,TROPROW        (ILG                           ))
        COMMON /p_point/P_TROPROW        
!
        real :: TROPROL             
        pointer (P_TROPROL        ,TROPROL        (ILG                           ))
        COMMON /p_point/P_TROPROL        
!
#endif                                                                          
        real :: SPOTROW             
        pointer (P_SPOTROW        ,SPOTROW        (ILG                           ))
        COMMON /p_point/P_SPOTROW        
!
        real :: ST01ROW             
        pointer (P_ST01ROW        ,ST01ROW        (ILG                           ))
        COMMON /p_point/P_ST01ROW        
!
        real :: ST02ROW             
        pointer (P_ST02ROW        ,ST02ROW        (ILG                           ))
        COMMON /p_point/P_ST02ROW        
!
        real :: ST03ROW             
        pointer (P_ST03ROW        ,ST03ROW        (ILG                           ))
        COMMON /p_point/P_ST03ROW        
!
        real :: ST04ROW             
        pointer (P_ST04ROW        ,ST04ROW        (ILG                           ))
        COMMON /p_point/P_ST04ROW        
!
        real :: ST06ROW             
        pointer (P_ST06ROW        ,ST06ROW        (ILG                           ))
        COMMON /p_point/P_ST06ROW        
!
        real :: ST13ROW             
        pointer (P_ST13ROW        ,ST13ROW        (ILG                           ))
        COMMON /p_point/P_ST13ROW        
!
        real :: ST14ROW             
        pointer (P_ST14ROW        ,ST14ROW        (ILG                           ))
        COMMON /p_point/P_ST14ROW        
!
        real :: ST15ROW             
        pointer (P_ST15ROW        ,ST15ROW        (ILG                           ))
        COMMON /p_point/P_ST15ROW        
!
        real :: ST16ROW             
        pointer (P_ST16ROW        ,ST16ROW        (ILG                           ))
        COMMON /p_point/P_ST16ROW        
!
        real :: ST17ROW             
        pointer (P_ST17ROW        ,ST17ROW        (ILG                           ))
        COMMON /p_point/P_ST17ROW        
!
        real :: SUZ0ROW             
        pointer (P_SUZ0ROW        ,SUZ0ROW        (ILG                           ))
        COMMON /p_point/P_SUZ0ROW        
!
        real :: SUZ0ROL             
        pointer (P_SUZ0ROL        ,SUZ0ROL        (ILG                           ))
        COMMON /p_point/P_SUZ0ROL        
!
        real :: PDSFROW             
        pointer (P_PDSFROW        ,PDSFROW        (ILG                           ))
        COMMON /p_point/P_PDSFROW        
!
        real :: PDSFROL             
        pointer (P_PDSFROL        ,PDSFROL        (ILG                           ))
        COMMON /p_point/P_PDSFROL        
!
#if defined (radforce)                                                          
        real :: ASNFROW             
        pointer (P_ASNFROW        ,ASNFROW        (ILG,ILEV+2                    ))
        COMMON /p_point/P_ASNFROW        
!
        real :: CSNFROW             
        pointer (P_CSNFROW        ,CSNFROW        (ILG,ILEV+2                    ))
        COMMON /p_point/P_CSNFROW        
!
        real :: ALNFROW             
        pointer (P_ALNFROW        ,ALNFROW        (ILG,ILEV+2                    ))
        COMMON /p_point/P_ALNFROW        
!
        real :: CLNFROW             
        pointer (P_CLNFROW        ,CLNFROW        (ILG,ILEV+2                    ))
        COMMON /p_point/P_CLNFROW        
!
        real :: ASNFROL             
        pointer (P_ASNFROL        ,ASNFROL        (ILG,ILEV+2                    ))
        COMMON /p_point/P_ASNFROL        
!
        real :: CSNFROL             
        pointer (P_CSNFROL        ,CSNFROL        (ILG,ILEV+2                    ))
        COMMON /p_point/P_CSNFROL        
!
        real :: ALNFROL             
        pointer (P_ALNFROL        ,ALNFROL        (ILG,ILEV+2                    ))
        COMMON /p_point/P_ALNFROL        
!
        real :: CLNFROL             
        pointer (P_CLNFROL        ,CLNFROL        (ILG,ILEV+2                    ))
        COMMON /p_point/P_CLNFROL        
!
!                                                                               
        real :: ASNFROW_R           
        pointer (P_ASNFROW_R      ,ASNFROW_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_ASNFROW_R      
!
        real :: CSNFROW_R           
        pointer (P_CSNFROW_R      ,CSNFROW_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_CSNFROW_R      
!
        real :: ALNFROW_R           
        pointer (P_ALNFROW_R      ,ALNFROW_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_ALNFROW_R      
!
        real :: CLNFROW_R           
        pointer (P_CLNFROW_R      ,CLNFROW_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_CLNFROW_R      
!
        real :: ASNFROL_R           
        pointer (P_ASNFROL_R      ,ASNFROL_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_ASNFROL_R      
!
        real :: CSNFROL_R           
        pointer (P_CSNFROL_R      ,CSNFROL_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_CSNFROL_R      
!
        real :: ALNFROL_R           
        pointer (P_ALNFROL_R      ,ALNFROL_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_ALNFROL_R      
!
        real :: CLNFROL_R           
        pointer (P_CLNFROL_R      ,CLNFROL_R      (ILG,ILEV+2,NRFP               ))
        COMMON /p_point/P_CLNFROL_R      
!
        real :: RDTROW_R            
        pointer (P_RDTROW_R       ,RDTROW_R       (ILG,ILEV,NRFP                 ))
        COMMON /p_point/P_RDTROW_R       
!
        real :: RDTROL_R            
        pointer (P_RDTROL_R       ,RDTROL_R       (ILG,ILEV,NRFP                 ))
        COMMON /p_point/P_RDTROL_R       
!
        real :: RDTROM_R            
        pointer (P_RDTROM_R       ,RDTROM_R       (ILG,ILEV,NRFP                 ))
        COMMON /p_point/P_RDTROM_R       
!
        real :: HRSROW_R            
        pointer (P_HRSROW_R       ,HRSROW_R       (ILG,ILEV,NRFP                 ))
        COMMON /p_point/P_HRSROW_R       
!
        real :: HRLROW_R            
        pointer (P_HRLROW_R       ,HRLROW_R       (ILG,ILEV,NRFP                 ))
        COMMON /p_point/P_HRLROW_R       
!
        real :: CSBROL_R            
        pointer (P_CSBROL_R       ,CSBROL_R       (ILG,NRFP                      ))
        COMMON /p_point/P_CSBROL_R       
!
        real :: CLBROL_R            
        pointer (P_CLBROL_R       ,CLBROL_R       (ILG,NRFP                      ))
        COMMON /p_point/P_CLBROL_R       
!
        real :: FSGROL_R            
        pointer (P_FSGROL_R       ,FSGROL_R       (ILG,NRFP                      ))
        COMMON /p_point/P_FSGROL_R       
!
        real :: FLGROL_R            
        pointer (P_FLGROL_R       ,FLGROL_R       (ILG,NRFP                      ))
        COMMON /p_point/P_FLGROL_R       
!
        real :: KTHROL              
        pointer (P_KTHROL         ,KTHROL         (ILG                           ))
        COMMON /p_point/P_KTHROL         
!
#endif                                                                          
#if defined (tprhs)                                                             
        real :: TTPROW              
        pointer (P_TTPROW         ,TTPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_TTPROW         
!
#endif                                                                          
#if defined (qprhs)                                                             
        real :: QTPROW              
        pointer (P_QTPROW         ,QTPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_QTPROW         
!
#endif                                                                          
#if defined (uprhs)                                                             
        real :: UTPROW              
        pointer (P_UTPROW         ,UTPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_UTPROW         
!
#endif                                                                          
#if defined (vprhs)                                                             
        real :: VTPROW              
        pointer (P_VTPROW         ,VTPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_VTPROW         
!
#endif                                                                          
#if defined (qconsav)                                                           
        real :: QADDROW             
        pointer (P_QADDROW        ,QADDROW        (ILG,2                         ))
        COMMON /p_point/P_QADDROW        
!
        real :: QTPHROW             
        pointer (P_QTPHROW        ,QTPHROW        (ILG,2                         ))
        COMMON /p_point/P_QTPHROW        
!
        real :: QTPFROW             
        pointer (P_QTPFROW        ,QTPFROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QTPFROW        
!
#endif                                                                          
#if defined (tprhsc)                                                            
        real :: TTPCROW             
        pointer (P_TTPCROW        ,TTPCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPCROW        
!
        real :: TTPKROW             
        pointer (P_TTPKROW        ,TTPKROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPKROW        
!
        real :: TTPLROW             
        pointer (P_TTPLROW        ,TTPLROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPLROW        
!
        real :: TTPMROW             
        pointer (P_TTPMROW        ,TTPMROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPMROW        
!
        real :: TTPNROW             
        pointer (P_TTPNROW        ,TTPNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPNROW        
!
        real :: TTPPROW             
        pointer (P_TTPPROW        ,TTPPROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPPROW        
!
        real :: TTPSROW             
        pointer (P_TTPSROW        ,TTPSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPSROW        
!
        real :: TTPVROW             
        pointer (P_TTPVROW        ,TTPVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_TTPVROW        
!
#endif                                                                          
#if defined (qprhsc)                                                            
        real :: QTPCROW             
        pointer (P_QTPCROW        ,QTPCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QTPCROW        
!
        real :: QTPMROW             
        pointer (P_QTPMROW        ,QTPMROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QTPMROW        
!
        real :: QTPPROW             
        pointer (P_QTPPROW        ,QTPPROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QTPPROW        
!
        real :: QTPVROW             
        pointer (P_QTPVROW        ,QTPVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QTPVROW        
!
#endif                                                                          
#if defined (uprhsc)                                                            
        real :: UTPCROW             
        pointer (P_UTPCROW        ,UTPCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_UTPCROW        
!
        real :: UTPGROW             
        pointer (P_UTPGROW        ,UTPGROW        (ILG,ILEV                      ))
        COMMON /p_point/P_UTPGROW        
!
        real :: UTPNROW             
        pointer (P_UTPNROW        ,UTPNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_UTPNROW        
!
        real :: UTPSROW             
        pointer (P_UTPSROW        ,UTPSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_UTPSROW        
!
        real :: UTPVROW             
        pointer (P_UTPVROW        ,UTPVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_UTPVROW        
!
#endif                                                                          
#if defined (vprhsc)                                                            
        real :: VTPCROW             
        pointer (P_VTPCROW        ,VTPCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VTPCROW        
!
        real :: VTPGROW             
        pointer (P_VTPGROW        ,VTPGROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VTPGROW        
!
        real :: VTPNROW             
        pointer (P_VTPNROW        ,VTPNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VTPNROW        
!
        real :: VTPSROW             
        pointer (P_VTPSROW        ,VTPSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VTPSROW        
!
        real :: VTPVROW             
        pointer (P_VTPVROW        ,VTPVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VTPVROW        
!
#endif                                                                          
#if defined (xconsav)                                                           
        real :: XADDROW             
        pointer (P_XADDROW        ,XADDROW        (ILG,2,NTRAC                   ))
        COMMON /p_point/P_XADDROW        
!
        real :: XTPHROW             
        pointer (P_XTPHROW        ,XTPHROW        (ILG,2,NTRAC                   ))
        COMMON /p_point/P_XTPHROW        
!
        real :: XTPFROW             
        pointer (P_XTPFROW        ,XTPFROW        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPFROW        
!
#endif                                                                          
#if defined (xprhs)                                                             
        real :: XTPROW              
        pointer (P_XTPROW         ,XTPROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPROW         
!
#endif                                                                          
#if defined (xprhsc)                                                            
        real :: XTPCROW             
        pointer (P_XTPCROW        ,XTPCROW        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPCROW        
!
        real :: XTPMROW             
        pointer (P_XTPMROW        ,XTPMROW        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPMROW        
!
        real :: XTPPROW             
        pointer (P_XTPPROW        ,XTPPROW        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPPROW        
!
        real :: XTPVROW             
        pointer (P_XTPVROW        ,XTPVROW        (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_XTPVROW        
!
#endif                                                                          
#if defined (xtraconv)                                                          
        real :: BCDROW              
        pointer (P_BCDROW         ,BCDROW         (ILG                           ))
        COMMON /p_point/P_BCDROW         
!
        real :: BCSROW              
        pointer (P_BCSROW         ,BCSROW         (ILG                           ))
        COMMON /p_point/P_BCSROW         
!
        real :: CAPEROW             
        pointer (P_CAPEROW        ,CAPEROW        (ILG                           ))
        COMMON /p_point/P_CAPEROW        
!
        real :: CDCBROW             
        pointer (P_CDCBROW        ,CDCBROW        (ILG                           ))
        COMMON /p_point/P_CDCBROW        
!
        real :: CINHROW             
        pointer (P_CINHROW        ,CINHROW        (ILG                           ))
        COMMON /p_point/P_CINHROW        
!
        real :: CSCBROW             
        pointer (P_CSCBROW        ,CSCBROW        (ILG                           ))
        COMMON /p_point/P_CSCBROW        
!
        real :: DMCROW              
        pointer (P_DMCROW         ,DMCROW         (ILG,ILEV                      ))
        COMMON /p_point/P_DMCROW         
!
        real :: DMCDROW             
        pointer (P_DMCDROW        ,DMCDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_DMCDROW        
!
        real :: DMCUROW             
        pointer (P_DMCUROW        ,DMCUROW        (ILG,ILEV                      ))
        COMMON /p_point/P_DMCUROW        
!
        real :: SMCROW              
        pointer (P_SMCROW         ,SMCROW         (ILG,ILEV                      ))
        COMMON /p_point/P_SMCROW         
!
        real :: TCDROW              
        pointer (P_TCDROW         ,TCDROW         (ILG                           ))
        COMMON /p_point/P_TCDROW         
!
        real :: TCSROW              
        pointer (P_TCSROW         ,TCSROW         (ILG                           ))
        COMMON /p_point/P_TCSROW         
!
#endif                                                                          
#if defined (xtrachem)                                                          
!                                                                               
        real :: DD4ROW              
        pointer (P_DD4ROW         ,DD4ROW         (ILG                           ))
        COMMON /p_point/P_DD4ROW         
!
        real :: DOX4ROW             
        pointer (P_DOX4ROW        ,DOX4ROW        (ILG                           ))
        COMMON /p_point/P_DOX4ROW        
!
        real :: DOXDROW             
        pointer (P_DOXDROW        ,DOXDROW        (ILG                           ))
        COMMON /p_point/P_DOXDROW        
!
        real :: ESDROW              
        pointer (P_ESDROW         ,ESDROW         (ILG                           ))
        COMMON /p_point/P_ESDROW         
!
        real :: ESFSROW             
        pointer (P_ESFSROW        ,ESFSROW        (ILG                           ))
        COMMON /p_point/P_ESFSROW        
!
        real :: EAISROW             
        pointer (P_EAISROW        ,EAISROW        (ILG                           ))
        COMMON /p_point/P_EAISROW        
!
        real :: ESTSROW             
        pointer (P_ESTSROW        ,ESTSROW        (ILG                           ))
        COMMON /p_point/P_ESTSROW        
!
        real :: EFISROW             
        pointer (P_EFISROW        ,EFISROW        (ILG                           ))
        COMMON /p_point/P_EFISROW        
!
        real :: ESFBROW             
        pointer (P_ESFBROW        ,ESFBROW        (ILG                           ))
        COMMON /p_point/P_ESFBROW        
!
        real :: EAIBROW             
        pointer (P_EAIBROW        ,EAIBROW        (ILG                           ))
        COMMON /p_point/P_EAIBROW        
!
        real :: ESTBROW             
        pointer (P_ESTBROW        ,ESTBROW        (ILG                           ))
        COMMON /p_point/P_ESTBROW        
!
        real :: EFIBROW             
        pointer (P_EFIBROW        ,EFIBROW        (ILG                           ))
        COMMON /p_point/P_EFIBROW        
!
        real :: ESFOROW             
        pointer (P_ESFOROW        ,ESFOROW        (ILG                           ))
        COMMON /p_point/P_ESFOROW        
!
        real :: EAIOROW             
        pointer (P_EAIOROW        ,EAIOROW        (ILG                           ))
        COMMON /p_point/P_EAIOROW        
!
        real :: ESTOROW             
        pointer (P_ESTOROW        ,ESTOROW        (ILG                           ))
        COMMON /p_point/P_ESTOROW        
!
        real :: EFIOROW             
        pointer (P_EFIOROW        ,EFIOROW        (ILG                           ))
        COMMON /p_point/P_EFIOROW        
!
        real :: EDSLROW             
        pointer (P_EDSLROW        ,EDSLROW        (ILG                           ))
        COMMON /p_point/P_EDSLROW        
!
        real :: EDSOROW             
        pointer (P_EDSOROW        ,EDSOROW        (ILG                           ))
        COMMON /p_point/P_EDSOROW        
!
        real :: ESVCROW             
        pointer (P_ESVCROW        ,ESVCROW        (ILG                           ))
        COMMON /p_point/P_ESVCROW        
!
        real :: ESVEROW             
        pointer (P_ESVEROW        ,ESVEROW        (ILG                           ))
        COMMON /p_point/P_ESVEROW        
!
        real :: NOXDROW             
        pointer (P_NOXDROW        ,NOXDROW        (ILG                           ))
        COMMON /p_point/P_NOXDROW        
!
        real :: WDD4ROW             
        pointer (P_WDD4ROW        ,WDD4ROW        (ILG                           ))
        COMMON /p_point/P_WDD4ROW        
!
        real :: WDL4ROW             
        pointer (P_WDL4ROW        ,WDL4ROW        (ILG                           ))
        COMMON /p_point/P_WDL4ROW        
!
        real :: WDS4ROW             
        pointer (P_WDS4ROW        ,WDS4ROW        (ILG                           ))
        COMMON /p_point/P_WDS4ROW        
!
#ifndef pla                                                                   
        real :: DDDROW              
        pointer (P_DDDROW         ,DDDROW         (ILG                           ))
        COMMON /p_point/P_DDDROW         
!
        real :: DDBROW              
        pointer (P_DDBROW         ,DDBROW         (ILG                           ))
        COMMON /p_point/P_DDBROW         
!
        real :: DDOROW              
        pointer (P_DDOROW         ,DDOROW         (ILG                           ))
        COMMON /p_point/P_DDOROW         
!
        real :: DDSROW              
        pointer (P_DDSROW         ,DDSROW         (ILG                           ))
        COMMON /p_point/P_DDSROW         
!
        real :: WDLDROW             
        pointer (P_WDLDROW        ,WDLDROW        (ILG                           ))
        COMMON /p_point/P_WDLDROW        
!
        real :: WDLBROW             
        pointer (P_WDLBROW        ,WDLBROW        (ILG                           ))
        COMMON /p_point/P_WDLBROW        
!
        real :: WDLOROW             
        pointer (P_WDLOROW        ,WDLOROW        (ILG                           ))
        COMMON /p_point/P_WDLOROW        
!
        real :: WDLSROW             
        pointer (P_WDLSROW        ,WDLSROW        (ILG                           ))
        COMMON /p_point/P_WDLSROW        
!
        real :: WDDDROW             
        pointer (P_WDDDROW        ,WDDDROW        (ILG                           ))
        COMMON /p_point/P_WDDDROW        
!
        real :: WDDBROW             
        pointer (P_WDDBROW        ,WDDBROW        (ILG                           ))
        COMMON /p_point/P_WDDBROW        
!
        real :: WDDOROW             
        pointer (P_WDDOROW        ,WDDOROW        (ILG                           ))
        COMMON /p_point/P_WDDOROW        
!
        real :: WDDSROW             
        pointer (P_WDDSROW        ,WDDSROW        (ILG                           ))
        COMMON /p_point/P_WDDSROW        
!
        real :: WDSDROW             
        pointer (P_WDSDROW        ,WDSDROW        (ILG                           ))
        COMMON /p_point/P_WDSDROW        
!
        real :: WDSBROW             
        pointer (P_WDSBROW        ,WDSBROW        (ILG                           ))
        COMMON /p_point/P_WDSBROW        
!
        real :: WDSOROW             
        pointer (P_WDSOROW        ,WDSOROW        (ILG                           ))
        COMMON /p_point/P_WDSOROW        
!
        real :: WDSSROW             
        pointer (P_WDSSROW        ,WDSSROW        (ILG                           ))
        COMMON /p_point/P_WDSSROW        
!
        real :: DD6ROW              
        pointer (P_DD6ROW         ,DD6ROW         (ILG                           ))
        COMMON /p_point/P_DD6ROW         
!
        real :: PHDROW              
        pointer (P_PHDROW         ,PHDROW         (ILG,ILEV                      ))
        COMMON /p_point/P_PHDROW         
!
        real :: PHLROW              
        pointer (P_PHLROW         ,PHLROW         (ILG,ILEV                      ))
        COMMON /p_point/P_PHLROW         
!
        real :: PHSROW              
        pointer (P_PHSROW         ,PHSROW         (ILG,ILEV                      ))
        COMMON /p_point/P_PHSROW         
!
        real :: SDHPROW             
        pointer (P_SDHPROW        ,SDHPROW        (ILG                           ))
        COMMON /p_point/P_SDHPROW        
!
        real :: SDO3ROW             
        pointer (P_SDO3ROW        ,SDO3ROW        (ILG                           ))
        COMMON /p_point/P_SDO3ROW        
!
        real :: SLHPROW             
        pointer (P_SLHPROW        ,SLHPROW        (ILG                           ))
        COMMON /p_point/P_SLHPROW        
!
        real :: SLO3ROW             
        pointer (P_SLO3ROW        ,SLO3ROW        (ILG                           ))
        COMMON /p_point/P_SLO3ROW        
!
        real :: SSHPROW             
        pointer (P_SSHPROW        ,SSHPROW        (ILG                           ))
        COMMON /p_point/P_SSHPROW        
!
        real :: SSO3ROW             
        pointer (P_SSO3ROW        ,SSO3ROW        (ILG                           ))
        COMMON /p_point/P_SSO3ROW        
!
        real :: WDD6ROW             
        pointer (P_WDD6ROW        ,WDD6ROW        (ILG                           ))
        COMMON /p_point/P_WDD6ROW        
!
        real :: WDL6ROW             
        pointer (P_WDL6ROW        ,WDL6ROW        (ILG                           ))
        COMMON /p_point/P_WDL6ROW        
!
        real :: WDS6ROW             
        pointer (P_WDS6ROW        ,WDS6ROW        (ILG                           ))
        COMMON /p_point/P_WDS6ROW        
!
#endif                                                                          
#endif                                                                          
#if defined (pla)                                                               
        real :: SSLDROW             
        pointer (P_SSLDROW        ,SSLDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SSLDROW        
!
        real :: RESSROW             
        pointer (P_RESSROW        ,RESSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RESSROW        
!
        real :: VESSROW             
        pointer (P_VESSROW        ,VESSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VESSROW        
!
        real :: DSLDROW             
        pointer (P_DSLDROW        ,DSLDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_DSLDROW        
!
        real :: REDSROW             
        pointer (P_REDSROW        ,REDSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_REDSROW        
!
        real :: VEDSROW             
        pointer (P_VEDSROW        ,VEDSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VEDSROW        
!
        real :: BCLDROW             
        pointer (P_BCLDROW        ,BCLDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_BCLDROW        
!
        real :: REBCROW             
        pointer (P_REBCROW        ,REBCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_REBCROW        
!
        real :: VEBCROW             
        pointer (P_VEBCROW        ,VEBCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VEBCROW        
!
        real :: OCLDROW             
        pointer (P_OCLDROW        ,OCLDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_OCLDROW        
!
        real :: REOCROW             
        pointer (P_REOCROW        ,REOCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_REOCROW        
!
        real :: VEOCROW             
        pointer (P_VEOCROW        ,VEOCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VEOCROW        
!
        real :: AMLDROW             
        pointer (P_AMLDROW        ,AMLDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_AMLDROW        
!
        real :: REAMROW             
        pointer (P_REAMROW        ,REAMROW        (ILG,ILEV                      ))
        COMMON /p_point/P_REAMROW        
!
        real :: VEAMROW             
        pointer (P_VEAMROW        ,VEAMROW        (ILG,ILEV                      ))
        COMMON /p_point/P_VEAMROW        
!
        real :: FR1ROW              
        pointer (P_FR1ROW         ,FR1ROW         (ILG,ILEV                      ))
        COMMON /p_point/P_FR1ROW         
!
        real :: FR2ROW              
        pointer (P_FR2ROW         ,FR2ROW         (ILG,ILEV                      ))
        COMMON /p_point/P_FR2ROW         
!
        real :: ZCDNROW             
        pointer (P_ZCDNROW        ,ZCDNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_ZCDNROW        
!
        real :: BCICROW             
        pointer (P_BCICROW        ,BCICROW        (ILG,ILEV                      ))
        COMMON /p_point/P_BCICROW        
!
        real :: OEDNROW             
        pointer (P_OEDNROW        ,OEDNROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_OEDNROW        
!
        real :: OERCROW             
        pointer (P_OERCROW        ,OERCROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_OERCROW        
!
        real :: OIDNROW             
        pointer (P_OIDNROW        ,OIDNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_OIDNROW        
!
        real :: OIRCROW             
        pointer (P_OIRCROW        ,OIRCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_OIRCROW        
!
        real :: SVVBROW             
        pointer (P_SVVBROW        ,SVVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SVVBROW        
!
        real :: PSVVROW             
        pointer (P_PSVVROW        ,PSVVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_PSVVROW        
!
        real :: SVMBROW             
        pointer (P_SVMBROW        ,SVMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_SVMBROW        
!
        real :: SVCBROW             
        pointer (P_SVCBROW        ,SVCBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_SVCBROW        
!
        real :: PNVBROW             
        pointer (P_PNVBROW        ,PNVBROW        (ILG,ILEV,ISAINTT              ))
        COMMON /p_point/P_PNVBROW        
!
        real :: PNMBROW             
        pointer (P_PNMBROW        ,PNMBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_PNMBROW        
!
        real :: PNCBROW             
        pointer (P_PNCBROW        ,PNCBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_PNCBROW        
!
        real :: PSVBROW             
        pointer (P_PSVBROW        ,PSVBROW        (ILG,ILEV,ISAINTT,KINTT        ))
        COMMON /p_point/P_PSVBROW        
!
        real :: PSMBROW             
        pointer (P_PSMBROW        ,PSMBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_PSMBROW        
!
        real :: PSCBROW             
        pointer (P_PSCBROW        ,PSCBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_PSCBROW        
!
        real :: QNVBROW             
        pointer (P_QNVBROW        ,QNVBROW        (ILG,ILEV,ISAINTT              ))
        COMMON /p_point/P_QNVBROW        
!
        real :: QNMBROW             
        pointer (P_QNMBROW        ,QNMBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_QNMBROW        
!
        real :: QNCBROW             
        pointer (P_QNCBROW        ,QNCBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_QNCBROW        
!
        real :: QSVBROW             
        pointer (P_QSVBROW        ,QSVBROW        (ILG,ILEV,ISAINTT,KINTT        ))
        COMMON /p_point/P_QSVBROW        
!
        real :: QSMBROW             
        pointer (P_QSMBROW        ,QSMBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_QSMBROW        
!
        real :: QSCBROW             
        pointer (P_QSCBROW        ,QSCBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_QSCBROW        
!
        real :: QGVBROW             
        pointer (P_QGVBROW        ,QGVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QGVBROW        
!
        real :: QGMBROW             
        pointer (P_QGMBROW        ,QGMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_QGMBROW        
!
        real :: QGCBROW             
        pointer (P_QGCBROW        ,QGCBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_QGCBROW        
!
        real :: QDVBROW             
        pointer (P_QDVBROW        ,QDVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_QDVBROW        
!
        real :: QDMBROW             
        pointer (P_QDMBROW        ,QDMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_QDMBROW        
!
        real :: QDCBROW             
        pointer (P_QDCBROW        ,QDCBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_QDCBROW        
!
        real :: ONVBROW             
        pointer (P_ONVBROW        ,ONVBROW        (ILG,ILEV,ISAINTT              ))
        COMMON /p_point/P_ONVBROW        
!
        real :: ONMBROW             
        pointer (P_ONMBROW        ,ONMBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_ONMBROW        
!
        real :: ONCBROW             
        pointer (P_ONCBROW        ,ONCBROW        (ILG,ILEV,ISAINTT,NRMFLD       ))
        COMMON /p_point/P_ONCBROW        
!
        real :: OSVBROW             
        pointer (P_OSVBROW        ,OSVBROW        (ILG,ILEV,ISAINTT,KINTT        ))
        COMMON /p_point/P_OSVBROW        
!
        real :: OSMBROW             
        pointer (P_OSMBROW        ,OSMBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_OSMBROW        
!
        real :: OSCBROW             
        pointer (P_OSCBROW        ,OSCBROW        (ILG,ILEV,ISAINTT,KINTT,NRMFLD ))
        COMMON /p_point/P_OSCBROW        
!
        real :: OGVBROW             
        pointer (P_OGVBROW        ,OGVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_OGVBROW        
!
        real :: OGMBROW             
        pointer (P_OGMBROW        ,OGMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_OGMBROW        
!
        real :: OGCBROW             
        pointer (P_OGCBROW        ,OGCBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_OGCBROW        
!
        real :: DEVBROW             
        pointer (P_DEVBROW        ,DEVBROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_DEVBROW        
!
        real :: PDEVROW             
        pointer (P_PDEVROW        ,PDEVROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_PDEVROW        
!
        real :: DEMBROW             
        pointer (P_DEMBROW        ,DEMBROW        (ILG,ILEV,KEXTT,NRMFLD         ))
        COMMON /p_point/P_DEMBROW        
!
        real :: DECBROW             
        pointer (P_DECBROW        ,DECBROW        (ILG,ILEV,KEXTT,NRMFLD         ))
        COMMON /p_point/P_DECBROW        
!
        real :: DIVBROW             
        pointer (P_DIVBROW        ,DIVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_DIVBROW        
!
        real :: PDIVROW             
        pointer (P_PDIVROW        ,PDIVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_PDIVROW        
!
        real :: DIMBROW             
        pointer (P_DIMBROW        ,DIMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_DIMBROW        
!
        real :: DICBROW             
        pointer (P_DICBROW        ,DICBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_DICBROW        
!
        real :: REVBROW             
        pointer (P_REVBROW        ,REVBROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_REVBROW        
!
        real :: PREVROW             
        pointer (P_PREVROW        ,PREVROW        (ILG,ILEV,KEXTT                ))
        COMMON /p_point/P_PREVROW        
!
        real :: REMBROW             
        pointer (P_REMBROW        ,REMBROW        (ILG,ILEV,KEXTT,NRMFLD         ))
        COMMON /p_point/P_REMBROW        
!
        real :: RECBROW             
        pointer (P_RECBROW        ,RECBROW        (ILG,ILEV,KEXTT,NRMFLD         ))
        COMMON /p_point/P_RECBROW        
!
        real :: RIVBROW             
        pointer (P_RIVBROW        ,RIVBROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RIVBROW        
!
        real :: PRIVROW             
        pointer (P_PRIVROW        ,PRIVROW        (ILG,ILEV                      ))
        COMMON /p_point/P_PRIVROW        
!
        real :: RIMBROW             
        pointer (P_RIMBROW        ,RIMBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_RIMBROW        
!
        real :: RICBROW             
        pointer (P_RICBROW        ,RICBROW        (ILG,ILEV,NRMFLD               ))
        COMMON /p_point/P_RICBROW        
!
#if defined (xtrapla1)                                                          
        real :: SNCNROW             
        pointer (P_SNCNROW        ,SNCNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SNCNROW        
!
        real :: SSUNROW             
        pointer (P_SSUNROW        ,SSUNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SSUNROW        
!
        real :: SCNDROW             
        pointer (P_SCNDROW        ,SCNDROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SCNDROW        
!
        real :: SGSPROW             
        pointer (P_SGSPROW        ,SGSPROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SGSPROW        
!
        real :: CCNROW              
        pointer (P_CCNROW         ,CCNROW         (ILG,ILEV                      ))
        COMMON /p_point/P_CCNROW         
!
        real :: CC02ROW             
        pointer (P_CC02ROW        ,CC02ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CC02ROW        
!
        real :: CC04ROW             
        pointer (P_CC04ROW        ,CC04ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CC04ROW        
!
        real :: CC08ROW             
        pointer (P_CC08ROW        ,CC08ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CC08ROW        
!
        real :: CC16ROW             
        pointer (P_CC16ROW        ,CC16ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CC16ROW        
!
        real :: CCNEROW             
        pointer (P_CCNEROW        ,CCNEROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CCNEROW        
!
        real :: RCRIROW             
        pointer (P_RCRIROW        ,RCRIROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RCRIROW        
!
        real :: SUPSROW             
        pointer (P_SUPSROW        ,SUPSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SUPSROW        
!
        real :: HENRROW             
        pointer (P_HENRROW        ,HENRROW        (ILG,ILEV                      ))
        COMMON /p_point/P_HENRROW        
!
        real :: O3FRROW             
        pointer (P_O3FRROW        ,O3FRROW        (ILG,ILEV                      ))
        COMMON /p_point/P_O3FRROW        
!
        real :: WPARROW             
        pointer (P_WPARROW        ,WPARROW        (ILG,ILEV                      ))
        COMMON /p_point/P_WPARROW        
!
        real :: VNCNROW             
        pointer (P_VNCNROW        ,VNCNROW        (ILG                           ))
        COMMON /p_point/P_VNCNROW        
!
        real :: VASNROW             
        pointer (P_VASNROW        ,VASNROW        (ILG                           ))
        COMMON /p_point/P_VASNROW        
!
        real :: VSCDROW             
        pointer (P_VSCDROW        ,VSCDROW        (ILG                           ))
        COMMON /p_point/P_VSCDROW        
!
        real :: VGSPROW             
        pointer (P_VGSPROW        ,VGSPROW        (ILG                           ))
        COMMON /p_point/P_VGSPROW        
!
        real :: VOAEROW             
        pointer (P_VOAEROW        ,VOAEROW        (ILG                           ))
        COMMON /p_point/P_VOAEROW        
!
        real :: VBCEROW             
        pointer (P_VBCEROW        ,VBCEROW        (ILG                           ))
        COMMON /p_point/P_VBCEROW        
!
        real :: VASEROW             
        pointer (P_VASEROW        ,VASEROW        (ILG                           ))
        COMMON /p_point/P_VASEROW        
!
        real :: VMDEROW             
        pointer (P_VMDEROW        ,VMDEROW        (ILG                           ))
        COMMON /p_point/P_VMDEROW        
!
        real :: VSSEROW             
        pointer (P_VSSEROW        ,VSSEROW        (ILG                           ))
        COMMON /p_point/P_VSSEROW        
!
        real :: VOAWROW             
        pointer (P_VOAWROW        ,VOAWROW        (ILG                           ))
        COMMON /p_point/P_VOAWROW        
!
        real :: VBCWROW             
        pointer (P_VBCWROW        ,VBCWROW        (ILG                           ))
        COMMON /p_point/P_VBCWROW        
!
        real :: VASWROW             
        pointer (P_VASWROW        ,VASWROW        (ILG                           ))
        COMMON /p_point/P_VASWROW        
!
        real :: VMDWROW             
        pointer (P_VMDWROW        ,VMDWROW        (ILG                           ))
        COMMON /p_point/P_VMDWROW        
!
        real :: VSSWROW             
        pointer (P_VSSWROW        ,VSSWROW        (ILG                           ))
        COMMON /p_point/P_VSSWROW        
!
        real :: VOADROW             
        pointer (P_VOADROW        ,VOADROW        (ILG                           ))
        COMMON /p_point/P_VOADROW        
!
        real :: VBCDROW             
        pointer (P_VBCDROW        ,VBCDROW        (ILG                           ))
        COMMON /p_point/P_VBCDROW        
!
        real :: VASDROW             
        pointer (P_VASDROW        ,VASDROW        (ILG                           ))
        COMMON /p_point/P_VASDROW        
!
        real :: VMDDROW             
        pointer (P_VMDDROW        ,VMDDROW        (ILG                           ))
        COMMON /p_point/P_VMDDROW        
!
        real :: VSSDROW             
        pointer (P_VSSDROW        ,VSSDROW        (ILG                           ))
        COMMON /p_point/P_VSSDROW        
!
        real :: VOAGROW             
        pointer (P_VOAGROW        ,VOAGROW        (ILG                           ))
        COMMON /p_point/P_VOAGROW        
!
        real :: VBCGROW             
        pointer (P_VBCGROW        ,VBCGROW        (ILG                           ))
        COMMON /p_point/P_VBCGROW        
!
        real :: VASGROW             
        pointer (P_VASGROW        ,VASGROW        (ILG                           ))
        COMMON /p_point/P_VASGROW        
!
        real :: VMDGROW             
        pointer (P_VMDGROW        ,VMDGROW        (ILG                           ))
        COMMON /p_point/P_VMDGROW        
!
        real :: VSSGROW             
        pointer (P_VSSGROW        ,VSSGROW        (ILG                           ))
        COMMON /p_point/P_VSSGROW        
!
        real :: VOACROW             
        pointer (P_VOACROW        ,VOACROW        (ILG                           ))
        COMMON /p_point/P_VOACROW        
!
        real :: VBCCROW             
        pointer (P_VBCCROW        ,VBCCROW        (ILG                           ))
        COMMON /p_point/P_VBCCROW        
!
        real :: VASCROW             
        pointer (P_VASCROW        ,VASCROW        (ILG                           ))
        COMMON /p_point/P_VASCROW        
!
        real :: VMDCROW             
        pointer (P_VMDCROW        ,VMDCROW        (ILG                           ))
        COMMON /p_point/P_VMDCROW        
!
        real :: VSSCROW             
        pointer (P_VSSCROW        ,VSSCROW        (ILG                           ))
        COMMON /p_point/P_VSSCROW        
!
        real :: VASIROW             
        pointer (P_VASIROW        ,VASIROW        (ILG                           ))
        COMMON /p_point/P_VASIROW        
!
        real :: VAS1ROW             
        pointer (P_VAS1ROW        ,VAS1ROW        (ILG                           ))
        COMMON /p_point/P_VAS1ROW        
!
        real :: VAS2ROW             
        pointer (P_VAS2ROW        ,VAS2ROW        (ILG                           ))
        COMMON /p_point/P_VAS2ROW        
!
        real :: VAS3ROW             
        pointer (P_VAS3ROW        ,VAS3ROW        (ILG                           ))
        COMMON /p_point/P_VAS3ROW        
!
        real :: VCCNROW             
        pointer (P_VCCNROW        ,VCCNROW        (ILG                           ))
        COMMON /p_point/P_VCCNROW        
!
        real :: VCNEROW             
        pointer (P_VCNEROW        ,VCNEROW        (ILG                           ))
        COMMON /p_point/P_VCNEROW        
!
#endif                                                                          
#if defined (xtrapla2)                                                          
        real :: CORNROW             
        pointer (P_CORNROW        ,CORNROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CORNROW        
!
        real :: CORMROW             
        pointer (P_CORMROW        ,CORMROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CORMROW        
!
        real :: RSN1ROW             
        pointer (P_RSN1ROW        ,RSN1ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSN1ROW        
!
        real :: RSM1ROW             
        pointer (P_RSM1ROW        ,RSM1ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSM1ROW        
!
        real :: RSN2ROW             
        pointer (P_RSN2ROW        ,RSN2ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSN2ROW        
!
        real :: RSM2ROW             
        pointer (P_RSM2ROW        ,RSM2ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSM2ROW        
!
        real :: RSN3ROW             
        pointer (P_RSN3ROW        ,RSN3ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSN3ROW        
!
        real :: RSM3ROW             
        pointer (P_RSM3ROW        ,RSM3ROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RSM3ROW        
!
        real :: SDNUROW             
        pointer (P_SDNUROW        ,SDNUROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SDNUROW        
!
        real :: SDMAROW             
        pointer (P_SDMAROW        ,SDMAROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SDMAROW        
!
        real :: SDACROW             
        pointer (P_SDACROW        ,SDACROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SDACROW        
!
        real :: SDCOROW             
        pointer (P_SDCOROW        ,SDCOROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SDCOROW        
!
        real :: SSSNROW             
        pointer (P_SSSNROW        ,SSSNROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SSSNROW        
!
        real :: SMDNROW             
        pointer (P_SMDNROW        ,SMDNROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SMDNROW        
!
        real :: SIANROW             
        pointer (P_SIANROW        ,SIANROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SIANROW        
!
        real :: SSSMROW             
        pointer (P_SSSMROW        ,SSSMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SSSMROW        
!
        real :: SMDMROW             
        pointer (P_SMDMROW        ,SMDMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SMDMROW        
!
        real :: SEWMROW             
        pointer (P_SEWMROW        ,SEWMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SEWMROW        
!
        real :: SSUMROW             
        pointer (P_SSUMROW        ,SSUMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SSUMROW        
!
        real :: SOCMROW             
        pointer (P_SOCMROW        ,SOCMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SOCMROW        
!
        real :: SBCMROW             
        pointer (P_SBCMROW        ,SBCMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SBCMROW        
!
        real :: SIWMROW             
        pointer (P_SIWMROW        ,SIWMROW        (ILG,ILEV,ISDNUM               ))
        COMMON /p_point/P_SIWMROW        
!
        real :: SDVLROW             
        pointer (P_SDVLROW        ,SDVLROW        (ILG,ISDIAG                    ))
        COMMON /p_point/P_SDVLROW        
!
        real :: VRN1ROW             
        pointer (P_VRN1ROW        ,VRN1ROW        (ILG                           ))
        COMMON /p_point/P_VRN1ROW        
!
        real :: VRM1ROW             
        pointer (P_VRM1ROW        ,VRM1ROW        (ILG                           ))
        COMMON /p_point/P_VRM1ROW        
!
        real :: VRN2ROW             
        pointer (P_VRN2ROW        ,VRN2ROW        (ILG                           ))
        COMMON /p_point/P_VRN2ROW        
!
        real :: VRM2ROW             
        pointer (P_VRM2ROW        ,VRM2ROW        (ILG                           ))
        COMMON /p_point/P_VRM2ROW        
!
        real :: VRN3ROW             
        pointer (P_VRN3ROW        ,VRN3ROW        (ILG                           ))
        COMMON /p_point/P_VRN3ROW        
!
        real :: VRM3ROW             
        pointer (P_VRM3ROW        ,VRM3ROW        (ILG                           ))
        COMMON /p_point/P_VRM3ROW        
!
        real :: DEFAROW             
        pointer (P_DEFAROW        ,DEFAROW        (ILG                           ))
        COMMON /p_point/P_DEFAROW        
!
        real :: DEFCROW             
        pointer (P_DEFCROW        ,DEFCROW        (ILG                           ))
        COMMON /p_point/P_DEFCROW        
!
        real :: DMACROW             
        pointer (P_DMACROW        ,DMACROW        (ILG,ISDUST                    ))
        COMMON /p_point/P_DMACROW        
!
        real :: DMCOROW             
        pointer (P_DMCOROW        ,DMCOROW        (ILG,ISDUST                    ))
        COMMON /p_point/P_DMCOROW        
!
        real :: DNACROW             
        pointer (P_DNACROW        ,DNACROW        (ILG,ISDUST                    ))
        COMMON /p_point/P_DNACROW        
!
        real :: DNCOROW             
        pointer (P_DNCOROW        ,DNCOROW        (ILG,ISDUST                    ))
        COMMON /p_point/P_DNCOROW        
!
        real :: DEFXROW             
        pointer (P_DEFXROW        ,DEFXROW        (ILG,ISDIAG                    ))
        COMMON /p_point/P_DEFXROW        
!
        real :: DEFNROW             
        pointer (P_DEFNROW        ,DEFNROW        (ILG,ISDIAG                    ))
        COMMON /p_point/P_DEFNROW        
!
        real :: TNSSROW             
        pointer (P_TNSSROW        ,TNSSROW        (ILG                           ))
        COMMON /p_point/P_TNSSROW        
!
        real :: TNMDROW             
        pointer (P_TNMDROW        ,TNMDROW        (ILG                           ))
        COMMON /p_point/P_TNMDROW        
!
        real :: TNIAROW             
        pointer (P_TNIAROW        ,TNIAROW        (ILG                           ))
        COMMON /p_point/P_TNIAROW        
!
        real :: TMSSROW             
        pointer (P_TMSSROW        ,TMSSROW        (ILG                           ))
        COMMON /p_point/P_TMSSROW        
!
        real :: TMMDROW             
        pointer (P_TMMDROW        ,TMMDROW        (ILG                           ))
        COMMON /p_point/P_TMMDROW        
!
        real :: TMOCROW             
        pointer (P_TMOCROW        ,TMOCROW        (ILG                           ))
        COMMON /p_point/P_TMOCROW        
!
        real :: TMBCROW             
        pointer (P_TMBCROW        ,TMBCROW        (ILG                           ))
        COMMON /p_point/P_TMBCROW        
!
        real :: TMSPROW             
        pointer (P_TMSPROW        ,TMSPROW        (ILG                           ))
        COMMON /p_point/P_TMSPROW        
!
        real :: SNSSROW             
        pointer (P_SNSSROW        ,SNSSROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SNSSROW        
!
        real :: SNMDROW             
        pointer (P_SNMDROW        ,SNMDROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SNMDROW        
!
        real :: SNIAROW             
        pointer (P_SNIAROW        ,SNIAROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SNIAROW        
!
        real :: SMSSROW             
        pointer (P_SMSSROW        ,SMSSROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SMSSROW        
!
        real :: SMMDROW             
        pointer (P_SMMDROW        ,SMMDROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SMMDROW        
!
        real :: SMOCROW             
        pointer (P_SMOCROW        ,SMOCROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SMOCROW        
!
        real :: SMBCROW             
        pointer (P_SMBCROW        ,SMBCROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SMBCROW        
!
        real :: SMSPROW             
        pointer (P_SMSPROW        ,SMSPROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SMSPROW        
!
        real :: SIWHROW             
        pointer (P_SIWHROW        ,SIWHROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SIWHROW        
!
        real :: SEWHROW             
        pointer (P_SEWHROW        ,SEWHROW        (ILG,ISDNUM                    ))
        COMMON /p_point/P_SEWHROW        
!
#endif                                                                          
#endif                                                                          
#if defined (xtrals)                                                            
      REAL MLTIROW,MLTSROW                                                      
        real :: AGGROW              
        pointer (P_AGGROW         ,AGGROW         (ILG,ILEV                      ))
        COMMON /p_point/P_AGGROW         
!
        real :: AUTROW              
        pointer (P_AUTROW         ,AUTROW         (ILG,ILEV                      ))
        COMMON /p_point/P_AUTROW         
!
        real :: CNDROW              
        pointer (P_CNDROW         ,CNDROW         (ILG,ILEV                      ))
        COMMON /p_point/P_CNDROW         
!
        real :: DEPROW              
        pointer (P_DEPROW         ,DEPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_DEPROW         
!
        real :: EVPROW              
        pointer (P_EVPROW         ,EVPROW         (ILG,ILEV                      ))
        COMMON /p_point/P_EVPROW         
!
        real :: FRHROW              
        pointer (P_FRHROW         ,FRHROW         (ILG,ILEV                      ))
        COMMON /p_point/P_FRHROW         
!
        real :: FRKROW              
        pointer (P_FRKROW         ,FRKROW         (ILG,ILEV                      ))
        COMMON /p_point/P_FRKROW         
!
        real :: FRSROW              
        pointer (P_FRSROW         ,FRSROW         (ILG,ILEV                      ))
        COMMON /p_point/P_FRSROW         
!
        real :: MLTIROW             
        pointer (P_MLTIROW        ,MLTIROW        (ILG,ILEV                      ))
        COMMON /p_point/P_MLTIROW        
!
        real :: MLTSROW             
        pointer (P_MLTSROW        ,MLTSROW        (ILG,ILEV                      ))
        COMMON /p_point/P_MLTSROW        
!
        real :: RACLROW             
        pointer (P_RACLROW        ,RACLROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RACLROW        
!
        real :: RAINROW             
        pointer (P_RAINROW        ,RAINROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RAINROW        
!
        real :: SACIROW             
        pointer (P_SACIROW        ,SACIROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SACIROW        
!
        real :: SACLROW             
        pointer (P_SACLROW        ,SACLROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SACLROW        
!
        real :: SNOWROW             
        pointer (P_SNOWROW        ,SNOWROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SNOWROW        
!
        real :: SUBROW              
        pointer (P_SUBROW         ,SUBROW         (ILG,ILEV                      ))
        COMMON /p_point/P_SUBROW         
!
        real :: SEDIROW             
        pointer (P_SEDIROW        ,SEDIROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SEDIROW        
!
        real :: RLIQROW             
        pointer (P_RLIQROW        ,RLIQROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RLIQROW        
!
        real :: RICEROW             
        pointer (P_RICEROW        ,RICEROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RICEROW        
!
        real :: RLNCROW             
        pointer (P_RLNCROW        ,RLNCROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RLNCROW        
!
        real :: CLIQROW             
        pointer (P_CLIQROW        ,CLIQROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CLIQROW        
!
        real :: CICEROW             
        pointer (P_CICEROW        ,CICEROW        (ILG,ILEV                      ))
        COMMON /p_point/P_CICEROW        
!
        real :: RLIQROL             
        pointer (P_RLIQROL        ,RLIQROL        (ILG,ILEV                      ))
        COMMON /p_point/P_RLIQROL        
!
        real :: RICEROL             
        pointer (P_RICEROL        ,RICEROL        (ILG,ILEV                      ))
        COMMON /p_point/P_RICEROL        
!
        real :: RLNCROL             
        pointer (P_RLNCROL        ,RLNCROL        (ILG,ILEV                      ))
        COMMON /p_point/P_RLNCROL        
!
        real :: CLIQROL             
        pointer (P_CLIQROL        ,CLIQROL        (ILG,ILEV                      ))
        COMMON /p_point/P_CLIQROL        
!
        real :: CICEROL             
        pointer (P_CICEROL        ,CICEROL        (ILG,ILEV                      ))
        COMMON /p_point/P_CICEROL        
!
                                                                                
!                                                                               
        real :: VAGGROW             
        pointer (P_VAGGROW        ,VAGGROW        (ILG                           ))
        COMMON /p_point/P_VAGGROW        
!
        real :: VAUTROW             
        pointer (P_VAUTROW        ,VAUTROW        (ILG                           ))
        COMMON /p_point/P_VAUTROW        
!
        real :: VCNDROW             
        pointer (P_VCNDROW        ,VCNDROW        (ILG                           ))
        COMMON /p_point/P_VCNDROW        
!
        real :: VDEPROW             
        pointer (P_VDEPROW        ,VDEPROW        (ILG                           ))
        COMMON /p_point/P_VDEPROW        
!
        real :: VEVPROW             
        pointer (P_VEVPROW        ,VEVPROW        (ILG                           ))
        COMMON /p_point/P_VEVPROW        
!
        real :: VFRHROW             
        pointer (P_VFRHROW        ,VFRHROW        (ILG                           ))
        COMMON /p_point/P_VFRHROW        
!
        real :: VFRKROW             
        pointer (P_VFRKROW        ,VFRKROW        (ILG                           ))
        COMMON /p_point/P_VFRKROW        
!
        real :: VFRSROW             
        pointer (P_VFRSROW        ,VFRSROW        (ILG                           ))
        COMMON /p_point/P_VFRSROW        
!
        real :: VMLIROW             
        pointer (P_VMLIROW        ,VMLIROW        (ILG                           ))
        COMMON /p_point/P_VMLIROW        
!
        real :: VMLSROW             
        pointer (P_VMLSROW        ,VMLSROW        (ILG                           ))
        COMMON /p_point/P_VMLSROW        
!
        real :: VRCLROW             
        pointer (P_VRCLROW        ,VRCLROW        (ILG                           ))
        COMMON /p_point/P_VRCLROW        
!
        real :: VSCIROW             
        pointer (P_VSCIROW        ,VSCIROW        (ILG                           ))
        COMMON /p_point/P_VSCIROW        
!
        real :: VSCLROW             
        pointer (P_VSCLROW        ,VSCLROW        (ILG                           ))
        COMMON /p_point/P_VSCLROW        
!
        real :: VSUBROW             
        pointer (P_VSUBROW        ,VSUBROW        (ILG                           ))
        COMMON /p_point/P_VSUBROW        
!
        real :: VSEDIROW            
        pointer (P_VSEDIROW       ,VSEDIROW       (ILG                           ))
        COMMON /p_point/P_VSEDIROW       
!
        real :: RELIQROW            
        pointer (P_RELIQROW       ,RELIQROW       (ILG                           ))
        COMMON /p_point/P_RELIQROW       
!
        real :: REICEROW            
        pointer (P_REICEROW       ,REICEROW       (ILG                           ))
        COMMON /p_point/P_REICEROW       
!
        real :: CLDLIQROW           
        pointer (P_CLDLIQROW      ,CLDLIQROW      (ILG                           ))
        COMMON /p_point/P_CLDLIQROW      
!
        real :: CLDICEROW           
        pointer (P_CLDICEROW      ,CLDICEROW      (ILG                           ))
        COMMON /p_point/P_CLDICEROW      
!
        real :: CTLNCROW            
        pointer (P_CTLNCROW       ,CTLNCROW       (ILG                           ))
        COMMON /p_point/P_CTLNCROW       
!
        real :: CLLNCROW            
        pointer (P_CLLNCROW       ,CLLNCROW       (ILG                           ))
        COMMON /p_point/P_CLLNCROW       
!
        real :: RELIQROL            
        pointer (P_RELIQROL       ,RELIQROL       (ILG                           ))
        COMMON /p_point/P_RELIQROL       
!
        real :: REICEROL            
        pointer (P_REICEROL       ,REICEROL       (ILG                           ))
        COMMON /p_point/P_REICEROL       
!
        real :: CLDLIQROL           
        pointer (P_CLDLIQROL      ,CLDLIQROL      (ILG                           ))
        COMMON /p_point/P_CLDLIQROL      
!
        real :: CLDICEROL           
        pointer (P_CLDICEROL      ,CLDICEROL      (ILG                           ))
        COMMON /p_point/P_CLDICEROL      
!
        real :: CTLNCROL            
        pointer (P_CTLNCROL       ,CTLNCROL       (ILG                           ))
        COMMON /p_point/P_CTLNCROL       
!
        real :: CLLNCROL            
        pointer (P_CLLNCROL       ,CLLNCROL       (ILG                           ))
        COMMON /p_point/P_CLLNCROL       
!
                                                                                
#endif                                                                          
#if defined (aodpth)                                                            
!                                                                               
        real :: EXB1ROW             
        pointer (P_EXB1ROW        ,EXB1ROW        (ILG                           ))
        COMMON /p_point/P_EXB1ROW        
!
        real :: EXB2ROW             
        pointer (P_EXB2ROW        ,EXB2ROW        (ILG                           ))
        COMMON /p_point/P_EXB2ROW        
!
        real :: EXB3ROW             
        pointer (P_EXB3ROW        ,EXB3ROW        (ILG                           ))
        COMMON /p_point/P_EXB3ROW        
!
        real :: EXB4ROW             
        pointer (P_EXB4ROW        ,EXB4ROW        (ILG                           ))
        COMMON /p_point/P_EXB4ROW        
!
        real :: EXB5ROW             
        pointer (P_EXB5ROW        ,EXB5ROW        (ILG                           ))
        COMMON /p_point/P_EXB5ROW        
!
        real :: EXBTROW             
        pointer (P_EXBTROW        ,EXBTROW        (ILG                           ))
        COMMON /p_point/P_EXBTROW        
!
        real :: ODB1ROW             
        pointer (P_ODB1ROW        ,ODB1ROW        (ILG                           ))
        COMMON /p_point/P_ODB1ROW        
!
        real :: ODB2ROW             
        pointer (P_ODB2ROW        ,ODB2ROW        (ILG                           ))
        COMMON /p_point/P_ODB2ROW        
!
        real :: ODB3ROW             
        pointer (P_ODB3ROW        ,ODB3ROW        (ILG                           ))
        COMMON /p_point/P_ODB3ROW        
!
        real :: ODB4ROW             
        pointer (P_ODB4ROW        ,ODB4ROW        (ILG                           ))
        COMMON /p_point/P_ODB4ROW        
!
        real :: ODB5ROW             
        pointer (P_ODB5ROW        ,ODB5ROW        (ILG                           ))
        COMMON /p_point/P_ODB5ROW        
!
        real :: ODBTROW             
        pointer (P_ODBTROW        ,ODBTROW        (ILG                           ))
        COMMON /p_point/P_ODBTROW        
!
        real :: ODBVROW             
        pointer (P_ODBVROW        ,ODBVROW        (ILG                           ))
        COMMON /p_point/P_ODBVROW        
!
        real :: OFB1ROW             
        pointer (P_OFB1ROW        ,OFB1ROW        (ILG                           ))
        COMMON /p_point/P_OFB1ROW        
!
        real :: OFB2ROW             
        pointer (P_OFB2ROW        ,OFB2ROW        (ILG                           ))
        COMMON /p_point/P_OFB2ROW        
!
        real :: OFB3ROW             
        pointer (P_OFB3ROW        ,OFB3ROW        (ILG                           ))
        COMMON /p_point/P_OFB3ROW        
!
        real :: OFB4ROW             
        pointer (P_OFB4ROW        ,OFB4ROW        (ILG                           ))
        COMMON /p_point/P_OFB4ROW        
!
        real :: OFB5ROW             
        pointer (P_OFB5ROW        ,OFB5ROW        (ILG                           ))
        COMMON /p_point/P_OFB5ROW        
!
        real :: OFBTROW             
        pointer (P_OFBTROW        ,OFBTROW        (ILG                           ))
        COMMON /p_point/P_OFBTROW        
!
        real :: ABB1ROW             
        pointer (P_ABB1ROW        ,ABB1ROW        (ILG                           ))
        COMMON /p_point/P_ABB1ROW        
!
        real :: ABB2ROW             
        pointer (P_ABB2ROW        ,ABB2ROW        (ILG                           ))
        COMMON /p_point/P_ABB2ROW        
!
        real :: ABB3ROW             
        pointer (P_ABB3ROW        ,ABB3ROW        (ILG                           ))
        COMMON /p_point/P_ABB3ROW        
!
        real :: ABB4ROW             
        pointer (P_ABB4ROW        ,ABB4ROW        (ILG                           ))
        COMMON /p_point/P_ABB4ROW        
!
        real :: ABB5ROW             
        pointer (P_ABB5ROW        ,ABB5ROW        (ILG                           ))
        COMMON /p_point/P_ABB5ROW        
!
        real :: ABBTROW             
        pointer (P_ABBTROW        ,ABBTROW        (ILG                           ))
        COMMON /p_point/P_ABBTROW        
!
!                                                                               
        real :: EXB1ROL             
        pointer (P_EXB1ROL        ,EXB1ROL        (ILG                           ))
        COMMON /p_point/P_EXB1ROL        
!
        real :: EXB2ROL             
        pointer (P_EXB2ROL        ,EXB2ROL        (ILG                           ))
        COMMON /p_point/P_EXB2ROL        
!
        real :: EXB3ROL             
        pointer (P_EXB3ROL        ,EXB3ROL        (ILG                           ))
        COMMON /p_point/P_EXB3ROL        
!
        real :: EXB4ROL             
        pointer (P_EXB4ROL        ,EXB4ROL        (ILG                           ))
        COMMON /p_point/P_EXB4ROL        
!
        real :: EXB5ROL             
        pointer (P_EXB5ROL        ,EXB5ROL        (ILG                           ))
        COMMON /p_point/P_EXB5ROL        
!
        real :: EXBTROL             
        pointer (P_EXBTROL        ,EXBTROL        (ILG                           ))
        COMMON /p_point/P_EXBTROL        
!
        real :: ODB1ROL             
        pointer (P_ODB1ROL        ,ODB1ROL        (ILG                           ))
        COMMON /p_point/P_ODB1ROL        
!
        real :: ODB2ROL             
        pointer (P_ODB2ROL        ,ODB2ROL        (ILG                           ))
        COMMON /p_point/P_ODB2ROL        
!
        real :: ODB3ROL             
        pointer (P_ODB3ROL        ,ODB3ROL        (ILG                           ))
        COMMON /p_point/P_ODB3ROL        
!
        real :: ODB4ROL             
        pointer (P_ODB4ROL        ,ODB4ROL        (ILG                           ))
        COMMON /p_point/P_ODB4ROL        
!
        real :: ODB5ROL             
        pointer (P_ODB5ROL        ,ODB5ROL        (ILG                           ))
        COMMON /p_point/P_ODB5ROL        
!
        real :: ODBTROL             
        pointer (P_ODBTROL        ,ODBTROL        (ILG                           ))
        COMMON /p_point/P_ODBTROL        
!
        real :: ODBVROL             
        pointer (P_ODBVROL        ,ODBVROL        (ILG                           ))
        COMMON /p_point/P_ODBVROL        
!
        real :: OFB1ROL             
        pointer (P_OFB1ROL        ,OFB1ROL        (ILG                           ))
        COMMON /p_point/P_OFB1ROL        
!
        real :: OFB2ROL             
        pointer (P_OFB2ROL        ,OFB2ROL        (ILG                           ))
        COMMON /p_point/P_OFB2ROL        
!
        real :: OFB3ROL             
        pointer (P_OFB3ROL        ,OFB3ROL        (ILG                           ))
        COMMON /p_point/P_OFB3ROL        
!
        real :: OFB4ROL             
        pointer (P_OFB4ROL        ,OFB4ROL        (ILG                           ))
        COMMON /p_point/P_OFB4ROL        
!
        real :: OFB5ROL             
        pointer (P_OFB5ROL        ,OFB5ROL        (ILG                           ))
        COMMON /p_point/P_OFB5ROL        
!
        real :: OFBTROL             
        pointer (P_OFBTROL        ,OFBTROL        (ILG                           ))
        COMMON /p_point/P_OFBTROL        
!
        real :: ABB1ROL             
        pointer (P_ABB1ROL        ,ABB1ROL        (ILG                           ))
        COMMON /p_point/P_ABB1ROL        
!
        real :: ABB2ROL             
        pointer (P_ABB2ROL        ,ABB2ROL        (ILG                           ))
        COMMON /p_point/P_ABB2ROL        
!
        real :: ABB3ROL             
        pointer (P_ABB3ROL        ,ABB3ROL        (ILG                           ))
        COMMON /p_point/P_ABB3ROL        
!
        real :: ABB4ROL             
        pointer (P_ABB4ROL        ,ABB4ROL        (ILG                           ))
        COMMON /p_point/P_ABB4ROL        
!
        real :: ABB5ROL             
        pointer (P_ABB5ROL        ,ABB5ROL        (ILG                           ))
        COMMON /p_point/P_ABB5ROL        
!
        real :: ABBTROL             
        pointer (P_ABBTROL        ,ABBTROL        (ILG                           ))
        COMMON /p_point/P_ABBTROL        
!
!                                                                               
        real :: EXS1ROW             
        pointer (P_EXS1ROW        ,EXS1ROW        (ILG                           ))
        COMMON /p_point/P_EXS1ROW        
!
        real :: EXS2ROW             
        pointer (P_EXS2ROW        ,EXS2ROW        (ILG                           ))
        COMMON /p_point/P_EXS2ROW        
!
        real :: EXS3ROW             
        pointer (P_EXS3ROW        ,EXS3ROW        (ILG                           ))
        COMMON /p_point/P_EXS3ROW        
!
        real :: EXS4ROW             
        pointer (P_EXS4ROW        ,EXS4ROW        (ILG                           ))
        COMMON /p_point/P_EXS4ROW        
!
        real :: EXS5ROW             
        pointer (P_EXS5ROW        ,EXS5ROW        (ILG                           ))
        COMMON /p_point/P_EXS5ROW        
!
        real :: EXSTROW             
        pointer (P_EXSTROW        ,EXSTROW        (ILG                           ))
        COMMON /p_point/P_EXSTROW        
!
        real :: ODS1ROW             
        pointer (P_ODS1ROW        ,ODS1ROW        (ILG                           ))
        COMMON /p_point/P_ODS1ROW        
!
        real :: ODS2ROW             
        pointer (P_ODS2ROW        ,ODS2ROW        (ILG                           ))
        COMMON /p_point/P_ODS2ROW        
!
        real :: ODS3ROW             
        pointer (P_ODS3ROW        ,ODS3ROW        (ILG                           ))
        COMMON /p_point/P_ODS3ROW        
!
        real :: ODS4ROW             
        pointer (P_ODS4ROW        ,ODS4ROW        (ILG                           ))
        COMMON /p_point/P_ODS4ROW        
!
        real :: ODS5ROW             
        pointer (P_ODS5ROW        ,ODS5ROW        (ILG                           ))
        COMMON /p_point/P_ODS5ROW        
!
        real :: ODSTROW             
        pointer (P_ODSTROW        ,ODSTROW        (ILG                           ))
        COMMON /p_point/P_ODSTROW        
!
        real :: ODSVROW             
        pointer (P_ODSVROW        ,ODSVROW        (ILG                           ))
        COMMON /p_point/P_ODSVROW        
!
        real :: OFS1ROW             
        pointer (P_OFS1ROW        ,OFS1ROW        (ILG                           ))
        COMMON /p_point/P_OFS1ROW        
!
        real :: OFS2ROW             
        pointer (P_OFS2ROW        ,OFS2ROW        (ILG                           ))
        COMMON /p_point/P_OFS2ROW        
!
        real :: OFS3ROW             
        pointer (P_OFS3ROW        ,OFS3ROW        (ILG                           ))
        COMMON /p_point/P_OFS3ROW        
!
        real :: OFS4ROW             
        pointer (P_OFS4ROW        ,OFS4ROW        (ILG                           ))
        COMMON /p_point/P_OFS4ROW        
!
        real :: OFS5ROW             
        pointer (P_OFS5ROW        ,OFS5ROW        (ILG                           ))
        COMMON /p_point/P_OFS5ROW        
!
        real :: OFSTROW             
        pointer (P_OFSTROW        ,OFSTROW        (ILG                           ))
        COMMON /p_point/P_OFSTROW        
!
        real :: ABS1ROW             
        pointer (P_ABS1ROW        ,ABS1ROW        (ILG                           ))
        COMMON /p_point/P_ABS1ROW        
!
        real :: ABS2ROW             
        pointer (P_ABS2ROW        ,ABS2ROW        (ILG                           ))
        COMMON /p_point/P_ABS2ROW        
!
        real :: ABS3ROW             
        pointer (P_ABS3ROW        ,ABS3ROW        (ILG                           ))
        COMMON /p_point/P_ABS3ROW        
!
        real :: ABS4ROW             
        pointer (P_ABS4ROW        ,ABS4ROW        (ILG                           ))
        COMMON /p_point/P_ABS4ROW        
!
        real :: ABS5ROW             
        pointer (P_ABS5ROW        ,ABS5ROW        (ILG                           ))
        COMMON /p_point/P_ABS5ROW        
!
        real :: ABSTROW             
        pointer (P_ABSTROW        ,ABSTROW        (ILG                           ))
        COMMON /p_point/P_ABSTROW        
!
!                                                                               
        real :: EXS1ROL             
        pointer (P_EXS1ROL        ,EXS1ROL        (ILG                           ))
        COMMON /p_point/P_EXS1ROL        
!
        real :: EXS2ROL             
        pointer (P_EXS2ROL        ,EXS2ROL        (ILG                           ))
        COMMON /p_point/P_EXS2ROL        
!
        real :: EXS3ROL             
        pointer (P_EXS3ROL        ,EXS3ROL        (ILG                           ))
        COMMON /p_point/P_EXS3ROL        
!
        real :: EXS4ROL             
        pointer (P_EXS4ROL        ,EXS4ROL        (ILG                           ))
        COMMON /p_point/P_EXS4ROL        
!
        real :: EXS5ROL             
        pointer (P_EXS5ROL        ,EXS5ROL        (ILG                           ))
        COMMON /p_point/P_EXS5ROL        
!
        real :: EXSTROL             
        pointer (P_EXSTROL        ,EXSTROL        (ILG                           ))
        COMMON /p_point/P_EXSTROL        
!
        real :: ODS1ROL             
        pointer (P_ODS1ROL        ,ODS1ROL        (ILG                           ))
        COMMON /p_point/P_ODS1ROL        
!
        real :: ODS2ROL             
        pointer (P_ODS2ROL        ,ODS2ROL        (ILG                           ))
        COMMON /p_point/P_ODS2ROL        
!
        real :: ODS3ROL             
        pointer (P_ODS3ROL        ,ODS3ROL        (ILG                           ))
        COMMON /p_point/P_ODS3ROL        
!
        real :: ODS4ROL             
        pointer (P_ODS4ROL        ,ODS4ROL        (ILG                           ))
        COMMON /p_point/P_ODS4ROL        
!
        real :: ODS5ROL             
        pointer (P_ODS5ROL        ,ODS5ROL        (ILG                           ))
        COMMON /p_point/P_ODS5ROL        
!
        real :: ODSTROL             
        pointer (P_ODSTROL        ,ODSTROL        (ILG                           ))
        COMMON /p_point/P_ODSTROL        
!
        real :: ODSVROL             
        pointer (P_ODSVROL        ,ODSVROL        (ILG                           ))
        COMMON /p_point/P_ODSVROL        
!
        real :: OFS1ROL             
        pointer (P_OFS1ROL        ,OFS1ROL        (ILG                           ))
        COMMON /p_point/P_OFS1ROL        
!
        real :: OFS2ROL             
        pointer (P_OFS2ROL        ,OFS2ROL        (ILG                           ))
        COMMON /p_point/P_OFS2ROL        
!
        real :: OFS3ROL             
        pointer (P_OFS3ROL        ,OFS3ROL        (ILG                           ))
        COMMON /p_point/P_OFS3ROL        
!
        real :: OFS4ROL             
        pointer (P_OFS4ROL        ,OFS4ROL        (ILG                           ))
        COMMON /p_point/P_OFS4ROL        
!
        real :: OFS5ROL             
        pointer (P_OFS5ROL        ,OFS5ROL        (ILG                           ))
        COMMON /p_point/P_OFS5ROL        
!
        real :: OFSTROL             
        pointer (P_OFSTROL        ,OFSTROL        (ILG                           ))
        COMMON /p_point/P_OFSTROL        
!
        real :: ABS1ROL             
        pointer (P_ABS1ROL        ,ABS1ROL        (ILG                           ))
        COMMON /p_point/P_ABS1ROL        
!
        real :: ABS2ROL             
        pointer (P_ABS2ROL        ,ABS2ROL        (ILG                           ))
        COMMON /p_point/P_ABS2ROL        
!
        real :: ABS3ROL             
        pointer (P_ABS3ROL        ,ABS3ROL        (ILG                           ))
        COMMON /p_point/P_ABS3ROL        
!
        real :: ABS4ROL             
        pointer (P_ABS4ROL        ,ABS4ROL        (ILG                           ))
        COMMON /p_point/P_ABS4ROL        
!
        real :: ABS5ROL             
        pointer (P_ABS5ROL        ,ABS5ROL        (ILG                           ))
        COMMON /p_point/P_ABS5ROL        
!
        real :: ABSTROL             
        pointer (P_ABSTROL        ,ABSTROL        (ILG                           ))
        COMMON /p_point/P_ABSTROL        
!
#endif                                                                          
#if defined (use_cosp)                                                          
! COSP INPUT                                                                    
        real :: RMIXROW             
        pointer (P_RMIXROW        ,RMIXROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RMIXROW        
!
        real :: SMIXROW             
        pointer (P_SMIXROW        ,SMIXROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SMIXROW        
!
        real :: RREFROW             
        pointer (P_RREFROW        ,RREFROW        (ILG,ILEV                      ))
        COMMON /p_point/P_RREFROW        
!
        real :: SREFROW             
        pointer (P_SREFROW        ,SREFROW        (ILG,ILEV                      ))
        COMMON /p_point/P_SREFROW        
!
#endif                                                                          
#if defined (xtradust)                                                          
        real :: DUWDROW             
        pointer (P_DUWDROW        ,DUWDROW        (ILG                           ))
        COMMON /p_point/P_DUWDROW        
!
        real :: DUSTROW             
        pointer (P_DUSTROW        ,DUSTROW        (ILG                           ))
        COMMON /p_point/P_DUSTROW        
!
        real :: DUTHROW             
        pointer (P_DUTHROW        ,DUTHROW        (ILG                           ))
        COMMON /p_point/P_DUTHROW        
!
        real :: USMKROW             
        pointer (P_USMKROW        ,USMKROW        (ILG                           ))
        COMMON /p_point/P_USMKROW        
!
        real :: FALLROW             
        pointer (P_FALLROW        ,FALLROW        (ILG                           ))
        COMMON /p_point/P_FALLROW        
!
        real :: FA10ROW             
        pointer (P_FA10ROW        ,FA10ROW        (ILG                           ))
        COMMON /p_point/P_FA10ROW        
!
        real :: FA2ROW              
        pointer (P_FA2ROW         ,FA2ROW         (ILG                           ))
        COMMON /p_point/P_FA2ROW         
!
        real :: FA1ROW              
        pointer (P_FA1ROW         ,FA1ROW         (ILG                           ))
        COMMON /p_point/P_FA1ROW         
!
        real :: GUSTROW             
        pointer (P_GUSTROW        ,GUSTROW        (ILG                           ))
        COMMON /p_point/P_GUSTROW        
!
        real :: ZSPDROW             
        pointer (P_ZSPDROW        ,ZSPDROW        (ILG                           ))
        COMMON /p_point/P_ZSPDROW        
!
        real :: VGFRROW             
        pointer (P_VGFRROW        ,VGFRROW        (ILG                           ))
        COMMON /p_point/P_VGFRROW        
!
        real :: SMFRROW             
        pointer (P_SMFRROW        ,SMFRROW        (ILG                           ))
        COMMON /p_point/P_SMFRROW        
!
#endif                                                                          
#if defined (x01)                                                               
        real :: X01ROW              
        pointer (P_X01ROW         ,X01ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X01ROW         
!
#endif                                                                          
#if defined (x02)                                                               
        real :: X02ROW              
        pointer (P_X02ROW         ,X02ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X02ROW         
!
#endif                                                                          
#if defined (x03)                                                               
        real :: X03ROW              
        pointer (P_X03ROW         ,X03ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X03ROW         
!
#endif                                                                          
#if defined (x04)                                                               
        real :: X04ROW              
        pointer (P_X04ROW         ,X04ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X04ROW         
!
#endif                                                                          
#if defined (x05)                                                               
        real :: X05ROW              
        pointer (P_X05ROW         ,X05ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X05ROW         
!
#endif                                                                          
#if defined (x06)                                                               
        real :: X06ROW              
        pointer (P_X06ROW         ,X06ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X06ROW         
!
#endif                                                                          
#if defined (x07)                                                               
        real :: X07ROW              
        pointer (P_X07ROW         ,X07ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X07ROW         
!
#endif                                                                          
#if defined (x08)                                                               
        real :: X08ROW              
        pointer (P_X08ROW         ,X08ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X08ROW         
!
#endif                                                                          
#if defined (x09)                                                               
        real :: X09ROW              
        pointer (P_X09ROW         ,X09ROW         (ILG,ILEV,NTRAC                ))
        COMMON /p_point/P_X09ROW         
!
#endif                                                                          

!$OMP THREADPRIVATE(/p_point/)

	END MODULE COMROW12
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
