!>\file
!>\brief Call routines to perform the radiative transfer calculations.  This can
!! be slightly different depending on the application.
!!
!! @author Jason Cole
!

MODULE rad_tran_calc_mod
  
  PRIVATE rt_rfmip
  
CONTAINS
  
  SUBROUTINE rad_tran_calc(cfg) ! INPUT
    
    USE parameters_mod, only : MAXLEN_CHAR
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg !< Configuration

    IF (cfg%input_type == 1) THEN ! RFMIP type input
      ! Read in the data from the netCDF file
      CALL rt_rfmip(cfg) ! INPUT
    ELSEIF(cfg%input_type == 2) THEN ! GCM input from right before raddriv
      CALL rt_full_gcm(cfg)
    ELSEIF(cfg%input_type == 3) THEN ! Global GCM input from right before raddriv
      CALL rt_full_gcm(cfg)
    ELSE
      WRITE(*,*) 'Unrecognized input_type.  Stopping.'
      STOP
    ENDIF ! input_type

    RETURN
  END SUBROUTINE rad_tran_calc
  
  SUBROUTINE rt_rfmip(cfg) ! INPUT
    
    ! Perform radiative transfer calculations for RFMIP.
    ! This is a bit different than how the radiative transfer is done in
    ! CanAM as we call raddriv 3 times.
    ! 1. First as normal to get the solar fluxes < 4 microns
    ! 2. Second time to get the solar fluxes > 4 microns (thermal calculations with temperature = 0 K)
    ! 3. Third time to get thermal fluxes without solar input (cosine of solar zenith angle = 0.0)
    ! 
    ! Also the way the CanAM code is currently set up it is necessary to call raddriv 1 column
    ! at a time (this will be adjusted in the future).
    ! Ugly but declare local "column" versions of the arrays, and copy information
    ! in and out of them as needed.  This is to avoid creation of dozens of temporary
    ! arrays when the subroutine is called.
    
    USE parameters_mod, only : MAXLEN_CHAR, &
                               nbs,         &
                               nbl,         &
                               CLDWATMIN,   &
                               R_ZERO,      &
                               R_ONE
    USE arrays_mod
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg !< Configuration

    ! LOCAL
    INTEGER, PARAMETER :: ilg_loc = 1 
    
    INTEGER :: il ! Counter for columns
    INTEGER :: il1 ! Start column
    INTEGER :: il2 ! Stop column 

    LOGICAL :: lcsw ! Switch to perform solar radiative transfer calculation
    LOGICAL :: lclw ! Switch to perform thermal radiative transfer calculation
    LOGICAL :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    LOGICAL :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  Used for offline calculations.
    
    REAL :: SOLAR_C ! "Solar constant", aka the total solar irradiance
    
    REAL, DIMENSION(ilg_loc) :: FSGROLL
    REAL, DIMENSION(ilg_loc) :: FSDROLL
    REAL, DIMENSION(ilg_loc) :: FSFROLL
    REAL, DIMENSION(ilg_loc) :: FSVROLL
    REAL, DIMENSION(ilg_loc) :: FSIROLL
    REAL, DIMENSION(ilg_loc) :: FDLROLL
    REAL, DIMENSION(ilg_loc) :: FLGROLL
    REAL, DIMENSION(ilg_loc) :: FDLCROLL
    REAL, DIMENSION(ilg_loc) :: CSBROLL
    REAL, DIMENSION(ilg_loc) :: CLBROLL
    REAL, DIMENSION(ilg_loc) :: FSRROLL
    REAL, DIMENSION(ilg_loc) :: FSRCROLL
    REAL, DIMENSION(ilg_loc) :: OLRROLL
    REAL, DIMENSION(ilg_loc) :: OLRCROLL
    REAL, DIMENSION(ilg_loc) :: PARROLL
    REAL, DIMENSION(ilg_loc) :: CSDROLL
    REAL, DIMENSION(ilg_loc) :: CSFROLL
    REAL, DIMENSION(ilg_loc) :: FSLOROLL
    REAL, DIMENSION(ilg_loc) :: FSAMROLL
    REAL, DIMENSION(ilg_loc) :: FLAMROLL
    REAL, DIMENSION(ilg_loc) :: FSOROLL
    
    REAL, DIMENSION(ilg_loc) :: EXB1ROLL
    REAL, DIMENSION(ilg_loc) :: EXB2ROLL
    REAL, DIMENSION(ilg_loc) :: EXB3ROLL
    REAL, DIMENSION(ilg_loc) :: EXB4ROLL
    REAL, DIMENSION(ilg_loc) :: EXB5ROLL
    REAL, DIMENSION(ilg_loc) :: EXBTROLL
    REAL, DIMENSION(ilg_loc) :: ODB1ROLL
    REAL, DIMENSION(ilg_loc) :: ODB2ROLL
    REAL, DIMENSION(ilg_loc) :: ODB3ROLL
    REAL, DIMENSION(ilg_loc) :: ODB4ROLL
    REAL, DIMENSION(ilg_loc) :: ODB5ROLL
    REAL, DIMENSION(ilg_loc) :: ODBTROLL
    REAL, DIMENSION(ilg_loc) :: ODBVROLL
    REAL, DIMENSION(ilg_loc) :: OFB1ROLL
    REAL, DIMENSION(ilg_loc) :: OFB2ROLL
    REAL, DIMENSION(ilg_loc) :: OFB3ROLL
    REAL, DIMENSION(ilg_loc) :: OFB4ROLL
    REAL, DIMENSION(ilg_loc) :: OFB5ROLL
    REAL, DIMENSION(ilg_loc) :: OFBTROLL
    REAL, DIMENSION(ilg_loc) :: ABB1ROLL
    REAL, DIMENSION(ilg_loc) :: ABB2ROLL
    REAL, DIMENSION(ilg_loc) :: ABB3ROLL
    REAL, DIMENSION(ilg_loc) :: ABB4ROLL
    REAL, DIMENSION(ilg_loc) :: ABB5ROLL
    REAL, DIMENSION(ilg_loc) :: ABBTROLL
    REAL, DIMENSION(ilg_loc) :: EXS1ROLL
    REAL, DIMENSION(ilg_loc) :: EXS2ROLL
    REAL, DIMENSION(ilg_loc) :: EXS3ROLL
    REAL, DIMENSION(ilg_loc) :: EXS4ROLL
    REAL, DIMENSION(ilg_loc) :: EXSTROLL
    REAL, DIMENSION(ilg_loc) :: EXS5ROLL
    REAL, DIMENSION(ilg_loc) :: ODS1ROLL
    REAL, DIMENSION(ilg_loc) :: ODS2ROLL
    REAL, DIMENSION(ilg_loc) :: ODS3ROLL
    REAL, DIMENSION(ilg_loc) :: ODS4ROLL
    REAL, DIMENSION(ilg_loc) :: ODS5ROLL
    REAL, DIMENSION(ilg_loc) :: ODSTROLL
    REAL, DIMENSION(ilg_loc) :: ODSVROLL
    REAL, DIMENSION(ilg_loc) :: OFS1ROLL
    REAL, DIMENSION(ilg_loc) :: OFS2ROLL
    REAL, DIMENSION(ilg_loc) :: OFS3ROLL
    REAL, DIMENSION(ilg_loc) :: OFS4ROLL
    REAL, DIMENSION(ilg_loc) :: OFSTROLL
    REAL, DIMENSION(ilg_loc) :: OFS5ROLL
    REAL, DIMENSION(ilg_loc) :: ABS1ROLL
    REAL, DIMENSION(ilg_loc) :: ABS2ROLL
    REAL, DIMENSION(ilg_loc) :: ABS3ROLL
    REAL, DIMENSION(ilg_loc) :: ABS4ROLL
    REAL, DIMENSION(ilg_loc) :: ABS5ROLL
    REAL, DIMENSION(ilg_loc) :: ABSTROLL
    
    REAL, DIMENSION(ilg_loc) :: PRESSGL
    REAL, DIMENSION(ilg_loc) :: GTROWL
    REAL, DIMENSION(ilg_loc) :: OZTOPL
    REAL, DIMENSION(ilg_loc) :: CSZROWL
    REAL, DIMENSION(ilg_loc) :: VTAUROWL
    REAL, DIMENSION(ilg_loc) :: TROPROWL
    REAL, DIMENSION(ilg_loc) :: EMISROWL
    REAL, DIMENSION(ilg_loc) :: CLDTROLL
    REAL, DIMENSION(ilg_loc) :: RADJL

    ! REAL arrays of rank 3 used for RADDRIV call
    ! These are dimensioned (ILG,ILEV,IDIMR)
    REAL, DIMENSION(ilg_loc,cfg%ilev,cfg%idimr) :: AERINL

    ! These are dimensioned (ILGZ,ILEV,NBS)
    REAL, DIMENSION(ilg_loc,cfg%ilev,nbs) :: SW_EXT_SAL
    REAL, DIMENSION(ilg_loc,cfg%ilev,nbs) :: SW_SSA_SAL
    REAL, DIMENSION(ilg_loc,cfg%ilev,nbs) :: SW_G_SAL
    
    ! These are dimensioned (ILGZ,ILEV,NBL)
    REAL, DIMENSION(ilg_loc,cfg%ilev,nbl) :: LW_ABS_SAL
    
    ! These are dimensioned (ILG, ILEV,NXLOC)
    REAL, DIMENSION(ilg_loc,cfg%ilev,cfg%nxloc) :: REL_SUBL
    REAL, DIMENSION(ilg_loc,cfg%ilev,cfg%nxloc) :: REI_SUBL
    REAL, DIMENSION(ilg_loc,cfg%ilev,cfg%nxloc) :: CLW_SUBL
    REAL, DIMENSION(ilg_loc,cfg%ilev,cfg%nxloc) :: CIC_SUBL
    
    ! These are dimensioned (ILG, IM, NBS)
    REAL, DIMENSION(ilg_loc,cfg%im,nbs) :: SALBROTL
    REAL, DIMENSION(ilg_loc,cfg%im,nbs) :: CSALROTL

    ! These are dimensioned (ILG, IM)
    REAL, DIMENSION(ilg_loc,cfg%im) :: EMISROTL

    ! REAL arrays of rank 2 used for RADDRIV call
    
    ! These are dimensioned (ILG,ILEV)
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRSROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRLROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRSCROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRLCROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev,3) :: HRSH2OROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev,9) :: HRSO3ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRSCO2ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRSCH4ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev,2) :: HRSO2ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev,9) :: HRLH2OROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRLO3ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev,2) :: HRLCO2ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRLCH4ROWL
    REAL, DIMENSION(ilg_loc,cfg%ilev)   :: HRLN2OROWL
    
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: TBNDROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: EA55ROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: SHJL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: DSHJL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: DZL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: UNOTNDL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: OZPHSL ! In physici, this is (ILG,ILEV+1) but only a section (ILG,ILEV) is sent to raddriv
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: QCL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: CO2ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: CH4ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: N2OROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: F11ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: F12ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: F113ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: F114ROXL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: CCLDL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: RHCL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: ANUL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: ETAL
    REAL, DIMENSION(ilg_loc,cfg%ilev) :: WCDWL

    ! These are dimensioned (ILG,LEV)
    REAL, DIMENSION(ilg_loc,cfg%lev) :: SHTJL
    
    ! These are dimensioned (ILG,ILEV+1)
    REAL, DIMENSION(ilg_loc,cfg%lev) :: TFROWL
    
    ! These are dimensioned (ILG,ILEV+2)
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FSAUROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FSADROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FSCDROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FLAUROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FLADROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FSCUROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FLCUROLL
    REAL, DIMENSION(ilg_loc,cfg%ilev+2) :: FLCDROLL
    
    ! These are dimensioned (ILG,NBS)
    REAL, DIMENSION(ilg_loc,nbs) :: FSDBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: FSFBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: CSDBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: CSFBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: FSSBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: FSSCBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: WRKAROLL
    REAL, DIMENSION(ilg_loc,nbs) :: WRKBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: SALBROLL
    REAL, DIMENSION(ilg_loc,nbs) :: CSALROLL
    
    ! These are dimensioned (ILG,IM)
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSGROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSDROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSFROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSVROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSIROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FDLROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FLGROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FDLCROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CLBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CSBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: PARROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CSDROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSDBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CSFROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSFBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CSDBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: CSFBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSSBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FSSCBROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: GTROTL
    REAL, DIMENSION(ilg_loc,cfg%im) :: FAREROTL
    
    ! These are dimensioned (ILG,MAX_SAM).  Very important note:  They should be integer!!
    REAL, DIMENSION(ilg_loc,cfg%max_sam) :: COLNUM_SWL
    REAL, DIMENSION(ilg_loc,cfg%max_sam) :: COLNUM_LWL

    ! These are sized (ILG,4)
    INTEGER, DIMENSION(ilg_loc,4) :: ISEEDROWL
    
    ! These are sized (ILG)
    INTEGER, DIMENSION(ilg_loc) :: NCLDYL
    
    REAL :: PTOIT ! Uppermost pressure in domain [Pa]
    
    INTEGER :: lev1  
    COMMON /ITOPLW/ lev1

    il1 = 1
    il2 = 1
    
    lcsw = .true.
    lclw = .true.
        
    DO il = cfg%il1, cfg%il2
      ! Sigh, first thing is to assign the input data for this column
      
      SOLAR_C  = TSI(il)
      
      PRESSGL(ilg_loc)  = PRESSG(il)
      GTROWL(ilg_loc)   = GTROW(il)
      OZTOPL(ilg_loc)   = OZTOP(il)
      CSZROWL(ilg_loc)  = CSZROW(il)
      VTAUROWL(ilg_loc) = VTAUROW(il)
      TROPROWL(ilg_loc) = TROPROW(il)
      EMISROWL(ilg_loc) = EMISROW(il)
      CLDTROLL(ilg_loc) = CLDTROL(il)
      RADJL(ilg_loc)    = RADJ(il)
      NCLDYL(ilg_loc)   = NCLDY(il)
      
      AERINL(ilg_loc,:,:)     = AERIN(il,:,:)
      SW_EXT_SAL(ilg_loc,:,:) = SW_EXT_SA(il,:,:)
      SW_SSA_SAL(ilg_loc,:,:) = SW_SSA_SA(il,:,:)
      SW_G_SAL(ilg_loc,:,:)   = SW_G_SA(il,:,:)
      LW_ABS_SAL(ilg_loc,:,:) = LW_ABS_SA(il,:,:)
      REL_SUBL(ilg_loc,:,:)   = REL_SUB(il,:,:)
      REI_SUBL(ilg_loc,:,:)   = REI_SUB(il,:,:)
      CLW_SUBL(ilg_loc,:,:)   = CLW_SUB(il,:,:)
      CIC_SUBL(ilg_loc,:,:)   = CIC_SUB(il,:,:)
      SALBROTL(ilg_loc,:,:)   = SALBROT(il,:,:)
      CSALROTL(ilg_loc,:,:)   = CSALROT(il,:,:)

      EMISROTL(ilg_loc,:)   = EMISROT(il,:)
      SHJL(ilg_loc,:)       = SHJ(il,:)
      SHTJL(ilg_loc,:)      = SHTJ(il,:)
      DSHJL(ilg_loc,:)      = DSHJ(il,:)
      DZL(ilg_loc,:)        = DZ(il,:)
      UNOTNDL(ilg_loc,:)    = UNOTND(il,:)
      OZPHSL(ilg_loc,:)     = OZPHS(il,:)
      QCL(ilg_loc,:)        = QC(il,:)
      CO2ROXL(ilg_loc,:)    = CO2ROX(il,:)
      CH4ROXL(ilg_loc,:)    = CH4ROX(il,:)
      N2OROXL(ilg_loc,:)    = N2OROX(il,:)
      F11ROXL(ilg_loc,:)    = F11ROX(il,:)
      F12ROXL(ilg_loc,:)    = F12ROX(il,:)
      F113ROXL(ilg_loc,:)   = 0.0 !F113ROX(il,:)
      F114ROXL(ilg_loc,:)   = 0.0 !F114ROX(il,:)
      CCLDL(ilg_loc,:)      = CCLD(il,:)
      RHCL(ilg_loc,:)       = RHC(il,:)
      ANUL(ilg_loc,:)       = ANU(il,:)
      ETAL(ilg_loc,:)       = ETA(il,:)
      WCDWL(ilg_loc,:)      = WCDW(il,:)
      TFROWL(ilg_loc,:)     = TFROW(il,:)
      GTROTL(ilg_loc,:)     = GTROT(il,:)
      FAREROTL(ilg_loc,:)   = FAREROT(il,:)
      COLNUM_SWL(ilg_loc,:) = COLNUM_SW(il,:)
      COLNUM_LWL(ilg_loc,:) = COLNUM_LW(il,:)
      ISEEDROWL(ilg_loc,:)  = ISEEDROW(il,:)
      WRKAROLL(ilg_loc,:)   = WRKAROL(il,:)
      WRKBROLL(ilg_loc,:)   = WRKBROL(il,:)
      SALBROLL(ilg_loc,:)   = SALBROL(il,:)
      CSALROLL(ilg_loc,:)   = CSALROL(il,:)
          
      ! Determine the lev1 for each columns
      ! Note this differs a bit from CanAM since there it is determined for 
      ! the global vertical grid once.
      
      PTOIT = PRESSGL(1)*SHTJ(1,1)
      CALL TOPLW(SHTJ(1,:),PTOIT,CFG%ilev)

      ! Compute the solar only
      lcsw         = .true.
      lclw         = .false.
      lrefract     = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .false. ! Don't zero out thermal sources
      
      CALL RADDRIV10(HRSROWL, HRLROWL, HRSCROWL, HRLCROWL,                                & ! OUTPUT
                     HRSH2OROWL, HRSO3ROWL, HRSCO2ROWL, HRSO2ROWL, HRSCH4ROWL,            &
                     HRLH2OROWL, HRLO3ROWL, HRLCO2ROWL, HRLCH4ROWL,HRLN2OROWL,            &
                     FSAUROLL,FSADROLL,FLAUROLL,FLADROLL,                                 &
                     FSCUROLL,FSCDROLL,FLCUROLL,FLCDROLL,                                 &
                     FSGROLL, FSDROLL, FSFROLL, FSVROLL, FSIROLL,                         &
                     FDLROLL, FLGROLL, FDLCROLL, CSBROLL, CLBROLL,                        &
                     FSRROLL, FSRCROLL, OLRROLL, OLRCROLL,                                &
                     PARROLL, CSDROLL, CSFROLL, FSLOROLL,                                 &
                     FSAMROLL, FLAMROLL, FSOROLL,                                         &
                     FSDBROLL, FSFBROLL, CSDBROLL, CSFBROLL, FSSBROLL,                    &
                     FSSCBROLL,WRKAROLL,WRKBROLL,                                         &
                     FSGROTL, FSDROTL, FSFROTL, FSVROTL, FSIROTL,                         &
                     FDLROTL, FLGROTL, FDLCROTL, CSBROTL, CLBROTL,                        &
                     PARROTL, CSDROTL, CSFROTL,                                           &
                     FSDBROTL, FSFBROTL, CSDBROTL, CSFBROTL, FSSBROTL,                    &
                     FSSCBROTL,TBNDROLL,EA55ROLL,                                         &
                     SHTJL, TFROWL, SHJL, DSHJL, DZL, UNOTNDL, OZPHSL,                    & ! INPUT
                     QCL, CO2ROXL, CH4ROXL, N2OROXL,                                      &
                     F11ROXL, F12ROXL, F113ROXL, F114ROXL,                                &
                     CCLDL, RHCL, ANUL, ETAL, AERINL, CFG%IDIMR, CFG%IPAM,                &
                     EXB1ROLL,EXB2ROLL,EXB3ROLL,EXB4ROLL,EXB5ROLL,EXBTROLL,               & ! DIAGNOSTIC OUTPUT
                     ODB1ROLL,ODB2ROLL,ODB3ROLL,ODB4ROLL,ODB5ROLL,ODBTROLL,ODBVROLL,      &
                     OFB1ROLL,OFB2ROLL,OFB3ROLL,OFB4ROLL,OFB5ROLL,OFBTROLL,               &
                     ABB1ROLL,ABB2ROLL,ABB3ROLL,ABB4ROLL,ABB5ROLL,ABBTROLL,               &
                     EXS1ROLL,EXS2ROLL,EXS3ROLL,EXS4ROLL,EXS5ROLL,EXSTROLL,               &
                     ODS1ROLL,ODS2ROLL,ODS3ROLL,ODS4ROLL,ODS5ROLL,ODSTROLL,ODSVROLL,      &
                     OFS1ROLL,OFS2ROLL,OFS3ROLL,OFS4ROLL,OFS5ROLL,OFSTROLL,               &
                     ABS1ROLL,ABS2ROLL,ABS3ROLL,ABS4ROLL,ABS5ROLL,ABSTROLL,               &
                     CFG%ISVAOD,CFG%IMAM,                                                 &  ! BACK TO INPUT
                     SALBROLL, CSALROLL, PRESSGL, GTROWL, OZTOPL, CSZROWL,                &
                     SOLV, CFG%IEXPLVOL, CFG%IVTAU, VTAUROWL, TROPROWL,                   &
                     SW_EXT_SAL, SW_SSA_SAL, SW_G_SAL, LW_ABS_SAL,                        &
                     EMISROWL, CLDTROLL, RADJL, WCDWL,                                    &
                     REL_SUBL, REI_SUBL, CLW_SUBL, CIC_SUBL, NCLDYL,                      &
                     SALBROTL, CSALROTL, EMISROTL, GTROTL, FAREROTL,                      &
                     COLNUM_SWL, COLNUM_LWL, CFG%MAX_SAM, ISEEDROWL,                      &
                     LCSW, LCLW, IL1, IL2, ILG_LOC, CFG%ILEV, CFG%LEV, CFG%NXLOC, CFG%IM, &
                     SOLAR_C, CLDWATMIN, CFG%IVERS, JLAT, KOUNT,                          &
                     CFG%MCICA, CFG%IRADFORCE, CFG%IRAD_FLUX_PROFS, CFG%IACTIVE_RT,       &
                     CFG%ITILERAD, LREFRACT, L_ZERO_LWSRC                                 )
           
      ! Now accumulate the appropriate output
      fsadrol(il,:) = fsadroll(1,:)
      fsaurol(il,:) = fsauroll(1,:)
            
      ! Compute the thermal but only with the solar source
      lcsw         = .true.
      lclw         = .true.
      lrefract     = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .true. ! Zero out thermal sources
      
      ! Adjust the surface emissivity to be 1-albedo.  This is not the way we run the 
      ! model CanAM but it is consistent with the solar calculation.
      
      EMISROWL = R_ONE-SALBROLL(1,1)
      EMISROTL = R_ONE-SALBROLL(1,1)
      
      CALL RADDRIV10(HRSROWL, HRLROWL, HRSCROWL, HRLCROWL,                                & ! OUTPUT
                     HRSH2OROWL, HRSO3ROWL, HRSCO2ROWL, HRSO2ROWL, HRSCH4ROWL,            &
                     HRLH2OROWL, HRLO3ROWL, HRLCO2ROWL, HRLCH4ROWL,HRLN2OROWL,            &
                     FSAUROLL,FSADROLL,FLAUROLL,FLADROLL,                                 &
                     FSCUROLL,FSCDROLL,FLCUROLL,FLCDROLL,                                 &
                     FSGROLL, FSDROLL, FSFROLL, FSVROLL, FSIROLL,                         &
                     FDLROLL, FLGROLL, FDLCROLL, CSBROLL, CLBROLL,                        &
                     FSRROLL, FSRCROLL, OLRROLL, OLRCROLL,                                &
                     PARROLL, CSDROLL, CSFROLL, FSLOROLL,                                 &
                     FSAMROLL, FLAMROLL, FSOROLL,                                         &
                     FSDBROLL, FSFBROLL, CSDBROLL, CSFBROLL, FSSBROLL,                    &
                     FSSCBROLL,WRKAROLL,WRKBROLL,                                         &
                     FSGROTL, FSDROTL, FSFROTL, FSVROTL, FSIROTL,                         &
                     FDLROTL, FLGROTL, FDLCROTL, CSBROTL, CLBROTL,                        &
                     PARROTL, CSDROTL, CSFROTL,                                           &
                     FSDBROTL, FSFBROTL, CSDBROTL, CSFBROTL, FSSBROTL,                    &
                     FSSCBROTL,TBNDROLL,EA55ROLL,                                         &
                     SHTJL, TFROWL, SHJL, DSHJL, DZL, UNOTNDL, OZPHSL,                    & ! INPUT
                     QCL, CO2ROXL, CH4ROXL, N2OROXL,                                      &
                     F11ROXL, F12ROXL, F113ROXL, F114ROXL,                                &
                     CCLDL, RHCL, ANUL, ETAL, AERINL, CFG%IDIMR, CFG%IPAM,                &
                     EXB1ROLL,EXB2ROLL,EXB3ROLL,EXB4ROLL,EXB5ROLL,EXBTROLL,               & ! DIAGNOSTIC OUTPUT
                     ODB1ROLL,ODB2ROLL,ODB3ROLL,ODB4ROLL,ODB5ROLL,ODBTROLL,ODBVROLL,      &
                     OFB1ROLL,OFB2ROLL,OFB3ROLL,OFB4ROLL,OFB5ROLL,OFBTROLL,               &
                     ABB1ROLL,ABB2ROLL,ABB3ROLL,ABB4ROLL,ABB5ROLL,ABBTROLL,               &
                     EXS1ROLL,EXS2ROLL,EXS3ROLL,EXS4ROLL,EXS5ROLL,EXSTROLL,               &
                     ODS1ROLL,ODS2ROLL,ODS3ROLL,ODS4ROLL,ODS5ROLL,ODSTROLL,ODSVROLL,      &
                     OFS1ROLL,OFS2ROLL,OFS3ROLL,OFS4ROLL,OFS5ROLL,OFSTROLL,               &
                     ABS1ROLL,ABS2ROLL,ABS3ROLL,ABS4ROLL,ABS5ROLL,ABSTROLL,               &
                     CFG%ISVAOD,CFG%IMAM,                                                 &  ! BACK TO INPUT
                     SALBROLL, CSALROLL, PRESSGL, GTROWL, OZTOPL, CSZROWL,                &
                     SOLV, CFG%IEXPLVOL, CFG%IVTAU, VTAUROWL, TROPROWL,                   &
                     SW_EXT_SAL, SW_SSA_SAL, SW_G_SAL, LW_ABS_SAL,                        &
                     EMISROWL, CLDTROLL, RADJL, WCDWL,                                    &
                     REL_SUBL, REI_SUBL, CLW_SUBL, CIC_SUBL, NCLDYL,                      &
                     SALBROTL, CSALROTL, EMISROTL, GTROTL, FAREROTL,                      &
                     COLNUM_SWL, COLNUM_LWL, CFG%MAX_SAM, ISEEDROWL,                      &
                     LCSW, LCLW, IL1, IL2, ILG_LOC, CFG%ILEV, CFG%LEV, CFG%NXLOC, CFG%IM, &
                     SOLAR_C, CLDWATMIN, CFG%IVERS, JLAT, KOUNT,                          &
                     CFG%MCICA, CFG%IRADFORCE, CFG%IRAD_FLUX_PROFS, CFG%IACTIVE_RT,       &
                     CFG%ITILERAD, LREFRACT, L_ZERO_LWSRC                                 )

      ! Now accumulate the appropriate output
      fsadrol(il,:) = fsadrol(il,:) + fladroll(1,:)
      fsaurol(il,:) = fsaurol(il,:) + flauroll(1,:)
      
      ! Compute the thermal without any solar (done by making CSZROWL = 0.0)
      lcsw        = .true.
      lclw        = .true.
      lrefract    = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .false. ! Don't zero out thermal sources

      CSZROWL(ilg_loc)    = R_ZERO
      EMISROWL(ilg_loc)   = EMISROW(il)
      EMISROTL(ilg_loc,:) = EMISROT(il,:)
      
      CALL RADDRIV10(HRSROWL, HRLROWL, HRSCROWL, HRLCROWL,                                & ! OUTPUT
                     HRSH2OROWL, HRSO3ROWL, HRSCO2ROWL, HRSO2ROWL, HRSCH4ROWL,            &
                     HRLH2OROWL, HRLO3ROWL, HRLCO2ROWL, HRLCH4ROWL,HRLN2OROWL,            &
                     FSAUROLL,FSADROLL,FLAUROLL,FLADROLL,                                 &
                     FSCUROLL,FSCDROLL,FLCUROLL,FLCDROLL,                                 &
                     FSGROLL, FSDROLL, FSFROLL, FSVROLL, FSIROLL,                         &
                     FDLROLL, FLGROLL, FDLCROLL, CSBROLL, CLBROLL,                        &
                     FSRROLL, FSRCROLL, OLRROLL, OLRCROLL,                                &
                     PARROLL, CSDROLL, CSFROLL, FSLOROLL,                                 &
                     FSAMROLL, FLAMROLL, FSOROLL,                                         &
                     FSDBROLL, FSFBROLL, CSDBROLL, CSFBROLL, FSSBROLL,                    &
                     FSSCBROLL,WRKAROLL,WRKBROLL,                                         &
                     FSGROTL, FSDROTL, FSFROTL, FSVROTL, FSIROTL,                         &
                     FDLROTL, FLGROTL, FDLCROTL, CSBROTL, CLBROTL,                        &
                     PARROTL, CSDROTL, CSFROTL,                                           &
                     FSDBROTL, FSFBROTL, CSDBROTL, CSFBROTL, FSSBROTL,                    &
                     FSSCBROTL,TBNDROLL,EA55ROLL,                                         &
                     SHTJL, TFROWL, SHJL, DSHJL, DZL, UNOTNDL, OZPHSL,                    & ! INPUT
                     QCL, CO2ROXL, CH4ROXL, N2OROXL,                                      &
                     F11ROXL, F12ROXL, F113ROXL, F114ROXL,                                &
                     CCLDL, RHCL, ANUL, ETAL, AERINL, CFG%IDIMR, CFG%IPAM,                &
                     EXB1ROLL,EXB2ROLL,EXB3ROLL,EXB4ROLL,EXB5ROLL,EXBTROLL,               & ! DIAGNOSTIC OUTPUT
                     ODB1ROLL,ODB2ROLL,ODB3ROLL,ODB4ROLL,ODB5ROLL,ODBTROLL,ODBVROLL,      &
                     OFB1ROLL,OFB2ROLL,OFB3ROLL,OFB4ROLL,OFB5ROLL,OFBTROLL,               &
                     ABB1ROLL,ABB2ROLL,ABB3ROLL,ABB4ROLL,ABB5ROLL,ABBTROLL,               &
                     EXS1ROLL,EXS2ROLL,EXS3ROLL,EXS4ROLL,EXS5ROLL,EXSTROLL,               &
                     ODS1ROLL,ODS2ROLL,ODS3ROLL,ODS4ROLL,ODS5ROLL,ODSTROLL,ODSVROLL,      &
                     OFS1ROLL,OFS2ROLL,OFS3ROLL,OFS4ROLL,OFS5ROLL,OFSTROLL,               &
                     ABS1ROLL,ABS2ROLL,ABS3ROLL,ABS4ROLL,ABS5ROLL,ABSTROLL,               &
                     CFG%ISVAOD,CFG%IMAM,                                                 &  ! BACK TO INPUT
                     SALBROLL, CSALROLL, PRESSGL, GTROWL, OZTOPL, CSZROWL,                &
                     SOLV, CFG%IEXPLVOL, CFG%IVTAU, VTAUROWL, TROPROWL,                   &
                     SW_EXT_SAL, SW_SSA_SAL, SW_G_SAL, LW_ABS_SAL,                        &
                     EMISROWL, CLDTROLL, RADJL, WCDWL,                                    &
                     REL_SUBL, REI_SUBL, CLW_SUBL, CIC_SUBL, NCLDYL,                      &
                     SALBROTL, CSALROTL, EMISROTL, GTROTL, FAREROTL,                      &
                     COLNUM_SWL, COLNUM_LWL, CFG%MAX_SAM, ISEEDROWL,                      &
                     LCSW, LCLW, IL1, IL2, ILG_LOC, CFG%ILEV, CFG%LEV, CFG%NXLOC, CFG%IM, &
                     SOLAR_C, CLDWATMIN, CFG%IVERS, JLAT, KOUNT,                          &
                     CFG%MCICA, CFG%IRADFORCE, CFG%IRAD_FLUX_PROFS, CFG%IACTIVE_RT,       &
                     CFG%ITILERAD, LREFRACT, L_ZERO_LWSRC                                 )
      
      ! Now accumulate the appropriate output
      fladrol(il,:) = fladroll(1,:)
      flaurol(il,:) = flauroll(1,:)
      hrlrow(il,:)  = hrlrowl(1,:)
    END DO ! il
    
    RETURN
  END SUBROUTINE rt_rfmip

  SUBROUTINE rt_full_gcm(cfg) ! INPUT

    ! Call radiative transfer calculations nearly identical to how it is done
    ! in  CanAM.  This is a more realistic way to testt the code.
    
    USE parameters_mod, only : MAXLEN_CHAR, &
                               nbs,         &
                               nbl,         &
                               CLDWATMIN,   &
                               R_ZERO,      &
                               R_ONE

    USE arrays_mod
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg !< Configuration
    
    ! LOCAL
    LOGICAL :: lcsw ! Switch to perform solar radiative transfer calculation
    LOGICAL :: lclw ! Switch to perform thermal radiative transfer calculation
    LOGICAL :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    LOGICAL :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  Used for offline calculations.

    REAL :: SOLAR_C ! "Solar constant", aka the total solar irradiance

    REAL :: PTOIT ! Uppermost pressure in domain [Pa]
    
    INTEGER :: lev1  
    COMMON /ITOPLW/ lev1

    ! Determine if solar and thermal radiative transfer should be done
    IF (any(CSZROW > R_ZERO)) THEN
      lcsw       = .true.
    ELSE
      lcsw       = .false.
    END IF
    lclw         = .true.
    lrefract     = .true.
    l_zero_lwsrc = .false.
    
    ! Determine lev1 (upper level for RT calculations)
    PTOIT = PRESSG(1)*SHTJ(1,1)
    CALL TOPLW(SHJ(1,:),PTOIT,CFG%ilev)
    
    ! Set the solar constant in W/m^2
    SOLAR_C = 1360.747
    
    CALL RADDRIV10(HRSROW, HRLROW, HRSCROW, HRLCROW,                                    & ! OUTPUT
                   HRSH2OROW, HRSO3ROW, HRSCO2ROW, HRSO2ROW, HRSCH4ROW,                 &
                   HRLH2OROW, HRLO3ROW, HRLCO2ROW, HRLCH4ROW,HRLN2OROW,                 &
                   FSAUROL,FSADROL,FLAUROL,FLADROL,                                     &
                   FSCUROL,FSCDROL,FLCUROL,FLCDROL,                                     &
                   FSGROL, FSDROL, FSFROL, FSVROL, FSIROL,                              &
                   FDLROL, FLGROL, FDLCROL, CSBROL, CLBROL,                             &
                   FSRROL, FSRCROL, OLRROL, OLRCROL,                                    &
                   PARROL, CSDROL, CSFROL, FSLOROL,                                     &
                   FSAMROL, FLAMROL, FSOROL,                                            &
                   FSDBROL, FSFBROL, CSDBROL, CSFBROL, FSSBROL,                         &
                   FSSCBROL,WRKAROL,WRKBROL,                                            &
                   FSGROT, FSDROT, FSFROT, FSVROT, FSIROT,                              &
                   FDLROT, FLGROT, FDLCROT, CSBROT, CLBROT,                             &
                   PARROT, CSDROT, CSFROT,                                              &
                   FSDBROT, FSFBROT, CSDBROT, CSFBROT, FSSBROT,                         &
                   FSSCBROT,TBNDROL,EA55ROL,                                            &
                   SHTJ, TFROW, SHJ, DSHJ, DZ, UNOTND, OZPHS,                           & ! INPUT
                   QC, CO2ROX, CH4ROX, N2OROX,                                          &
                   F11ROX, F12ROX, F113ROX, F114ROX,                                    &
                   CCLD, RHC, ANU, ETA, AERIN, CFG%IDIMR, CFG%IPAM,                     &
                   EXB1ROL,EXB2ROL,EXB3ROL,EXB4ROL,EXB5ROL,EXBTROL,                     & ! DIAGNOSTIC OUTPUT
                   ODB1ROL,ODB2ROL,ODB3ROL,ODB4ROL,ODB5ROL,ODBTROL,ODBVROL,             &
                   OFB1ROL,OFB2ROL,OFB3ROL,OFB4ROL,OFB5ROL,OFBTROL,                     &
                   ABB1ROL,ABB2ROL,ABB3ROL,ABB4ROL,ABB5ROL,ABBTROL,                     &
                   EXS1ROL,EXS2ROL,EXS3ROL,EXS4ROL,EXS5ROL,EXSTROL,                     &
                   ODS1ROL,ODS2ROL,ODS3ROL,ODS4ROL,ODS5ROL,ODSTROL,ODSVROL,             &
                   OFS1ROL,OFS2ROL,OFS3ROL,OFS4ROL,OFS5ROL,OFSTROL,                     &
                   ABS1ROL,ABS2ROL,ABS3ROL,ABS4ROL,ABS5ROL,ABSTROL,                     &
                   CFG%ISVAOD,CFG%IMAM,                                                 &  ! BACK TO INPUT
                   SALBROL, CSALROL, PRESSG, GTROW, OZTOP, CSZROW,                      &
                   SOLV, CFG%IEXPLVOL, CFG%IVTAU, VTAUROW, TROPROW,                     &
                   SW_EXT_SA, SW_SSA_SA, SW_G_SA, LW_ABS_SA,                            &
                   EMISROW, CLDTROL, RADJ, WCDW,                                        &
                   REL_SUB, REI_SUB, CLW_SUB, CIC_SUB, NCLDY,                           &
                   SALBROT, CSALROT, EMISROT, GTROT, FAREROT,                           &
                   COLNUM_SW, COLNUM_LW, CFG%MAX_SAM, ISEEDROW,                         &
           LCSW, LCLW, CFG%IL1, CFG%ILG, CFG%ILG, CFG%ILEV, CFG%LEV, CFG%NXLOC, CFG%IM, &
                   SOLAR_C, CLDWATMIN, CFG%IVERS, JLAT, KOUNT,                          &
                   CFG%MCICA, CFG%IRADFORCE, CFG%IRAD_FLUX_PROFS, CFG%IACTIVE_RT,       &
                   CFG%ITILERAD, LREFRACT, L_ZERO_LWSRC                                 )    

       RETURN
     END SUBROUTINE rt_full_gcm
     
END MODULE rad_tran_calc_mod
  
