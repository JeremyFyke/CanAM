!#define use_netcdf 
!>\file
!>\brief Routines to read in the inputs needed for the radiative transfer 
!! calculations.
!!
!! @author Jason Cole
!

MODULE read_input_mod

  PRIVATE :: read_rfmip_input
  PRIVATE :: read_rfmip_ghg
  PRIVATE :: prep_rfmip_data
  PRIVATE :: check
  PRIVATE :: read_full_gcm_input
  PRIVATE :: read_full_global_gcm_input
  PUBLIC  :: rfmip_number_expt
  PUBLIC  :: rfmip_number_site
  
CONTAINS
  
  
  SUBROUTINE read_input_data(infilename, & ! INPUT
                             cfg         )
    
    USE parameters_mod, only : MAXLEN_CHAR
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg !< Configuration
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: infilename !< Input filename
    
    IF (cfg%input_type == 1) THEN ! RFMIP type input
      ! Read in the data from the netCDF file
      CALL read_rfmip_input(infilename, & ! INPUT
                            cfg         )

      ! As needed adjust and derive fields from that read in.
      CALL prep_rfmip_data(cfg) ! INPUT
    ELSEIF(cfg%input_type == 2) THEN ! GCM input from right before raddriv
      ! Read in the data from the ASCII file
      CALL read_full_gcm_input(infilename, & ! INPUT
                               cfg         )
    ELSEIF(cfg%input_type == 3) THEN ! Global GCM input from right before raddriv
      ! Read in the data from the netCDF file
      CALL read_full_global_gcm_input(infilename, & ! INPUT
                                      cfg         )                               
    ENDIF ! input_type
    
    RETURN
    
  END SUBROUTINE read_input_data

  SUBROUTINE read_rfmip_input(infilename, &
                              cfg)
    
    ! Read in the data for the CMIP6/RFMIP profiles
    ! The data contains a number of sites and a number of experiments for each
    ! site.  The profiles for experiments and sites will be "unfolded" into the
    ! single column number dimension and manipulated as needed for the output.
    
    USE arrays_mod
    USE parameters_mod, only : MAXLEN_CHAR, &
                               EXIT_CODE_READ_INPUT, &
                               DEG2RAD, &
                               R_ZERO
                               
    USE read_config_file_mod, only : cfg_values
    USE netcdf
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: infilename
    
    ! LOCAL
    INTEGER :: ilg     ! Number of profiles
    INTEGER :: n_lay   ! Number of vertical layers
    INTEGER :: n_lev   ! Number of vertical layer interfaces
    INTEGER :: n_site  ! Number of sites
    INTEGER :: n_expt  ! Number of experiments
    
    INTEGER :: i_site  ! Counter over site
    INTEGER :: i_expt  ! Counter over experiments
    INTEGER :: il      ! Counter over profiles
    INTEGER :: i_lay   ! Counter over layers
    INTEGER :: i_lev   ! Counter over levels
    
    INTEGER :: ncid ! NetCDF file ID
    INTEGER :: varid ! NetCDF file ID
    
    REAL, ALLOCATABLE, DIMENSION(:)     :: data_1d
    REAL, ALLOCATABLE, DIMENSION(:,:)   :: data_2d
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: data_3d
    
    CHARACTER(LEN=MAXLEN_CHAR) :: varname
    
    ! Open the input file.
    
    CALL CHECK(nf90_open(TRIM(infilename), nf90_nowrite, ncid))
    
    ! First read in the dimensions, checking that they match those set in the 
    ! configuration file.  If not exit the program.
    
    CALL CHECK(nf90_inq_dimid(ncid,"expt",  varid))
    CALL CHECK(nf90_inquire_dimension(ncid, varid, len = n_expt))
    
    CALL CHECK(nf90_inq_dimid(ncid,"site",  varid))
    CALL CHECK(nf90_inquire_dimension(ncid, varid, len = n_site))
    
    CALL CHECK(nf90_inq_dimid(ncid,"level",  varid))
    CALL CHECK(nf90_inquire_dimension(ncid, varid, len = n_lev))
    
    CALL CHECK(nf90_inq_dimid(ncid,"layer",  varid))
    CALL CHECK(nf90_inquire_dimension(ncid, varid, len = n_lay))
    
    ilg = n_expt*n_site

    IF (n_site /= cfg%num_profile) THEN ! Inconsistent number of profiles between config and data
      WRITE(*,*) 'Number of profiles in data ',n_site
      WRITE(*,*) 'Number columns in configuration ', cfg%num_profile
      WRITE(*,*) 'Exiting the program.'
      STOP EXIT_CODE_READ_INPUT
    END IF

    IF (n_expt /= cfg%num_experiment) THEN ! Inconsistent number of experiments per profile between config and data
      WRITE(*,*) 'Number of experiments per profiles in data ',n_expt
      WRITE(*,*) 'Number of experiments per profiles in configuration ', cfg%num_experiment
      WRITE(*,*) 'Exiting the program.'
      STOP EXIT_CODE_READ_INPUT
    END IF
    
    IF (n_lay /= cfg%ilev) THEN ! Inconsistent number of layers between config and data
      WRITE(*,*) 'Number of layers in data ',n_lay
      WRITE(*,*) 'Number layers in configuration ', cfg%ilev
      WRITE(*,*) 'Exiting the program.'
      STOP EXIT_CODE_READ_INPUT
    END IF

    IF (n_lev /= cfg%lev) THEN ! Inconsistent number of levels (layer interfaces) between config and data
      WRITE(*,*) 'Number of levels in data ',n_lev
      WRITE(*,*) 'Number levels in configuration ', cfg%lev
      WRITE(*,*) 'Exiting the program.'
      STOP EXIT_CODE_READ_INPUT
    END IF
    
    ! Now read in the data.
    
    ! The input data will be read in by looping over each site and setting up the 
    ! experiments, then move onto the next one, and so on for all sites and experiments.
    
    ! When writing the results the columns will be "unraveled".
        
    ! Read in the single level data for sites.
    ALLOCATE(data_1d(n_site))
    
    ! Surface albedo.  It is spectrally constant for RFMIP.
    
    CALL CHECK(nf90_inq_varid(ncid, "surface_albedo",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_1d))
    
    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        SALBROL(il,:)   = data_1d(i_site)
        CSALROL(il,:)   = data_1d(i_site)
        SALBROT(il,:,:) = data_1d(i_site)
        CSALROT(il,:,:) = data_1d(i_site)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site
  
    ! Surface emissivity.  It is spectrally constant for RFMIP.
    
    CALL CHECK(nf90_inq_varid(ncid, "surface_emissivity",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_1d))
        
    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        EMISROW(il)   = data_1d(i_site)
        EMISROT(il,:) = data_1d(i_site)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site
        
    ! Cosine of solar zenith angle.
    
    CALL CHECK(nf90_inq_varid(ncid, "solar_zenith_angle",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_1d))
    ! Compute the cosine of the solar zenith angle
    data_1d = COS(DEG2RAD*data_1d)
    
    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        CSZROW(il)   = data_1d(i_site)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site

    ! Make sure CSZ >= 0.0
    WHERE (CSZROW(:) < R_ZERO)
      CSZROW(:) = R_ZERO
    END WHERE
    
    ! Total solar irradiance
    
    CALL CHECK(nf90_inq_varid(ncid, "total_solar_irradiance",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_1d))
    
    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        TSI(il)   = data_1d(i_site)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site
    
    ! Deallocate the 1D array used to read in the single level site data
    DEALLOCATE(data_1d)
    
    ! Now the 1D data that is defined at a single level for each experiment.
    ! This is mostly global mean GHGs.
    
    ! CO2
    varname="carbon_dioxide_GM"
    CALL read_rfmip_ghg(CO2ROX, varname, ncid, ilg, n_lay, n_site, n_expt)
    CO2ROX = CO2ROX*1.5188126
                            
    ! CH4
    varname="methane_GM"
    CALL read_rfmip_ghg(CH4ROX, varname, ncid, ilg, n_lay, n_site, n_expt)
    CH4ROX = CH4ROX*0.5522955
    
    ! N2O
    varname="nitrous_oxide_GM"
    CALL read_rfmip_ghg(N2OROX, varname, ncid, ilg, n_lay, n_site, n_expt)
    N2OROX = N2OROX*1.5188126
    
    ! CFC11 (This is "effective" CFC11 in the CanAM so it will also the that here.)
    varname="cfc11eq_GM"
    CALL read_rfmip_ghg(F11ROX, varname, ncid, ilg, n_lay, n_site, n_expt)
    F11ROX = F11ROX*4.7418019
    
    ! CFC12
    varname="cfc12_GM"
    CALL read_rfmip_ghg(F12ROX, varname, ncid, ilg, n_lay, n_site, n_expt)
    F12ROX = F12ROX*4.1736279
    
    ! CFC113
    varname="cfc113_GM"
    CALL read_rfmip_ghg(F113ROX, varname, ncid, ilg, n_lay, n_site,n_expt)

    ! CFC114
    varname="cfc114_GM"
    CALL read_rfmip_ghg(F114ROX, varname, ncid, ilg, n_lay, n_site,n_expt)
    
    ! Now read in the 2D data
    
    ! First data on levels
    ALLOCATE(data_2d(n_lev,n_site))
    
    ! Pressure at levels and surface (taken to be the bottom most level)
    CALL CHECK(nf90_inq_varid(ncid, "pres_level",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))

    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        PRESSG(il)   = data_2d(n_lev,i_site)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site
    
    ! The radiative transfer model takes in SHTJ as the pressure/surface pressure
    ! and uses it to compute the pressure at the levels in the code.  Do the
    ! scaling here.
    DO i_lev = 1, n_lev
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          SHTJ(il,i_lev)   = data_2d(i_lev,i_site)/PRESSG(il)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lev
        
    DEALLOCATE(data_2d)
    
    ! Now data on layers
    ALLOCATE(data_2d(n_lay,n_site))
    
    ! Pressure on model layers
    CALL CHECK(nf90_inq_varid(ncid, "pres_layer",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))

    ! The radiative transfer model takes in SHJ as the pressure/surface pressure
    ! and uses it to compute the pressure at the levels in the code.  Do the
    ! scaling here.
    DO i_lay = 1, n_lay
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          SHJ(il,i_lay)   = data_2d(i_lay,i_site)/PRESSG(il)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lay

    DEALLOCATE(data_2d)
    
    ! Surface skin temperature
    ALLOCATE(data_2d(n_site,n_expt))
    
    CALL CHECK(nf90_inq_varid(ncid, "surface_temperature",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))

    il = 1
    DO i_site = 1, n_site
      DO i_expt = 1, n_expt
        GTROW(il)   = data_2d(i_site,i_expt)
        GTROT(il,:) = data_2d(i_site,i_expt)
        il = il + 1
      END DO ! i_expt
    END DO ! i_site

    DEALLOCATE(data_2d)
    
    ! Now the 3D data 
    
    ! First the temperature on each level
    
    ALLOCATE(data_3d(n_lev,n_site,n_expt))
    
    CALL CHECK(nf90_inq_varid(ncid, "temp_level",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_3d))

    DO i_lev = 1, n_lev
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          TFROW(il,i_lev)   = data_3d(i_lev,i_site,i_expt)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lev
    
    DEALLOCATE(data_3d)
    
    ! Note some 3D fields on layers
    ALLOCATE(data_3d(n_lay,n_site,n_expt))
    
    CALL CHECK(nf90_inq_varid(ncid, "temp_layer",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_3d))

    ! Note that the temperature on levels is passed into raddriv using the variable
    ! UNOTND due to variable reuse.  This really needs to be fixed...
    DO i_lay = 1, n_lay
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          UNOTND(il,i_lay)   = data_3d(i_lay,i_site,i_expt)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lay

    ! Ozone
    CALL CHECK(nf90_inq_varid(ncid, "ozone",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_3d))

    DO i_lay = 1, n_lay
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          OZPHS(il,i_lay)   = data_3d(i_lay,i_site,i_expt)*(48. / 28.97)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lay

    ! Water vapour
    CALL CHECK(nf90_inq_varid(ncid, "water_vapor",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_3d))

    DO i_lay = 1, n_lay
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          QC(il,i_lay)   = data_3d(i_lay,i_site,i_expt)
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lay
    
    DEALLOCATE(data_3d)
    
    ! Close the input file
    CALL CHECK(nf90_close(ncid))
    
    RETURN
    
  END SUBROUTINE read_rfmip_input

  SUBROUTINE read_full_gcm_input(infilename, &
                                 cfg)
    
    ! Read in the ASCII data print out right before raddriv in CanAM.
    ! These were written with a formatted write which we will use here exactly.
    ! It should be possible to read most, if not all, of the data directly into
    ! the various arrays.
    
    USE arrays_mod
    USE parameters_mod, only : MAXLEN_CHAR, &
                               EXIT_CODE_READ_INPUT, &
                               DEG2RAD, &
                               R_ZERO, &
                               nbs,    &
                               nbl
                               
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: infilename

    ! LOCAL
    INTEGER :: ix
    INTEGER :: iz
    INTEGER :: icol
    INTEGER :: iband
    INTEGER :: itile
    INTEGER :: ijunk

    REAL :: rrsq, cosd, sind

    COMMON /ECCENT/ rrsq,cosd,sind   
    
    ! Open the ASCII file
    OPEN(UNIT=15,FILE=TRIM(infilename))
    
    ! Read the data on levels
    READ(15,*)
    DO iz = 1, cfg%lev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,*) ijunk, ijunk, shtj(ix,iz),tfrow(ix,iz)
      END DO
    END DO
    
    ! Read the data on layers
    READ(15,*)
    READ(15,*)    
    DO iz = 1, cfg%ilev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(2I4,2E14.7,2F10.3,11E14.7,2F10.3)') ijunk, ijunk, &
                shj(ix,iz), dshj(ix,iz), dz(ix,iz), unotnd(ix,iz),  &
                ozphs(ix,iz), qc(ix,iz),                            &
                co2rox(ix,iz), ch4rox(ix,iz), n2orox(ix,iz),        &
                f11rox(ix,iz), f12rox(ix,iz), f113rox(ix,iz), f114rox(ix,iz), &
                ccld(ix,iz), rhc(ix,iz), anu(ix,iz), eta(ix,iz)
      END DO 
    END DO
    
    ! Read in the random number seeds
    READ(15,*)
    DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
      READ(15,'(I4,4I14)') ijunk, (iseedrow(ix,iz),iz=1,4)
    END DO
        
    ! Read in the aerosol information
    READ(15,*)
    DO iz = 1, cfg%ilev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(2I4,9E14.7)') ijunk,ijunk,(aerin(ix,iz,icol),icol=1,9)
      END DO
    END DO
    
    ! Read in the stratospheric aerosols
    READ(15,*)
    DO iz = 1, cfg%ilev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(2I4,12E14.7)') ijunk,ijunk,                          &
                                 (sw_ext_sa(ix,iz,iband),iband=1,nbs), &
                                 (sw_ssa_sa(ix,iz,iband),iband=1,nbs), &
                                 (sw_g_sa(ix,iz,iband),iband=1,nbs)
       END DO
     END DO

    READ(15,*)     
    DO iz = 1, cfg%ilev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(2I4,9E14.7)') ijunk,ijunk,&
                                (lw_abs_sa(ix,iz,iband),iband=1, nbl)
      END DO
    END DO
    
    ! Read surface data that is not on tiles
    READ(15,*)
    DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
       READ(15,'(I4,2F10.2,E14.7,5E14.7,I4)') ijunk,           &
           pressg(ix), gtrow(ix), oztop(ix), cszrow(ix),       &
           vtaurow(ix), troprow(ix), emisrow(ix), cldtrol(ix), &
           ncldy(ix)
    END DO
    
    READ(15,*)    
    DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
       READ(15,'(I4,8E14.7)') ijunk,                           &
                             (salbrol(ix,iband),iband=1, nbs), &
                             (csalrol(ix,iband),iband=1, nbs)
    END DO
    
    ! Read surface data that is on tiles
    READ(15,*)
    DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(I4,18E14.7)') ijunk,                             &
                               (emisrot(ix,itile),itile=1,cfg%im), &
                               (gtrot(ix,itile),itile=1,cfg%im),   &
                               (farerot(ix,itile),itile=1,cfg%im)
    END DO
    
    READ(15,*)
    DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
      DO itile = 1, cfg%im
        READ(15,'(2I4,8E14.7)') ijunk, ijunk,                          &
                               (salbrot(ix,itile,iband),iband=1, nbs), &
                               (csalrot(ix,itile,iband),iband=1, nbs)
      END DO
    END DO

    ! Read in the subcolumn data
    READ(15,*)
    DO iz = 1, cfg%ilev
      DO ix = 1, cfg%ilg !cfg%il1, cfg%il2
        READ(15,'(2I4,300F10.3,300E14.7)') ijunk, ijunk,                  &
                                  (rel_sub(ix,iz,icol),icol=1,cfg%nxloc), &
                                  (rei_sub(ix,iz,icol),icol=1,cfg%nxloc), &
                                  (clw_sub(ix,iz,icol),icol=1,cfg%nxloc), &
                                  (cic_sub(ix,iz,icol),icol=1,cfg%nxloc)
      END DO
    END DO

    ! There are a few scalars needed for the radiative transfer but we should set
    ! them to appropriate default values here.

    KOUNT = 0
    JLAT  = 0
    SOLV  = 0.0
    RRSQ  = 1.0
        
    CLOSE(15)
    
    RETURN
  END SUBROUTINE read_full_gcm_input
  
  SUBROUTINE read_full_global_gcm_input(infilename, &
                                        cfg)
    
    ! Read in the data print out right before raddriv in CanAM.
    ! This information is all in a netCDF file with all of the
    ! data for the globe.
    ! The data is lat/lon but will be "unravelled" so it is just over
    ! GCM columns.
    
    USE arrays_mod
    USE parameters_mod, only : MAXLEN_CHAR, &
                               EXIT_CODE_READ_INPUT, &
                               DEG2RAD, &
                               R_ZERO, &
                               nbs,    &
                               nbl
                               
    USE read_config_file_mod, only : cfg_values
    USE netcdf
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg

    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: infilename

    ! LOCAL
    INTEGER :: ix
    INTEGER :: iz
    INTEGER :: ilat
    INTEGER :: ilon
    INTEGER :: icol
    INTEGER :: iband
    INTEGER :: itile
    INTEGER :: ijunk

    INTEGER :: ncid ! NetCDF file ID
    INTEGER :: varid ! NetCDF file ID

    REAL, ALLOCATABLE, DIMENSION(:,:)   :: data_2d
    INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: idata_3d
    
    CHARACTER(LEN=MAXLEN_CHAR) :: varname

    REAL :: rrsq, cosd, sind

    COMMON /ECCENT/ rrsq,cosd,sind
    
    ! Open the input file.
    
    CALL CHECK(nf90_open(TRIM(infilename), nf90_nowrite, ncid))
    
    ! Read in the 2D data
    ALLOCATE(data_2d(cfg%nlat,cfg%il2))
    
    CALL CHECK(nf90_inq_varid(ncid, "pressg",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    PRESSG = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "gtrow",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    GTROW = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))
        
    CALL CHECK(nf90_inq_varid(ncid, "oztop",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    OZTOP = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "cszrow",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    CSZROW = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "vtaurow",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    VTAUROW = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "troprow",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    TROPROW = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "emisrow",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    EMISROW = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "cldtrol",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    CLDTROL = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    CALL CHECK(nf90_inq_varid(ncid, "ncldy",  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_2d))
    NCLDY = RESHAPE(data_2d,(/cfg%nlat*cfg%il2/))

    DEALLOCATE(data_2d)
    
    ! Now the 3D data
    varname="shtj"
    CALL unravel_3d(SHTJ,ncid,varname,cfg%nlat,cfg%il2,cfg%lev)

    varname="tfrow"
    CALL unravel_3d(TFROW,ncid,varname,cfg%nlat,cfg%il2,cfg%lev)
    
    varname="shj"
    CALL unravel_3d(SHJ,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="dshj"
    CALL unravel_3d(DSHJ,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="dz"
    CALL unravel_3d(DZ,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="tlayer"
    CALL unravel_3d(UNOTND,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="ozphs"
    CALL unravel_3d(OZPHS,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="qc"
    CALL unravel_3d(QC,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="co2rox"
    CALL unravel_3d(CO2ROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)
    
    varname="ch4rox"
    CALL unravel_3d(CH4ROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="n2orox"
    CALL unravel_3d(N2OROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="f11rox"
    CALL unravel_3d(F11ROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="f113rox"
    CALL unravel_3d(F113ROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="f114rox"
    CALL unravel_3d(F114ROX,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="ccld"
    CALL unravel_3d(CCLD,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

    varname="rhc"
    CALL unravel_3d(RHC,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)
    
    varname="anu"
    CALL unravel_3d(ANU,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)

!    varname="eta"
!    CALL unravel_3d(ETA,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev)
    ETA = 0.0
    
    varname="salbrol"
    CALL unravel_3d(SALBROL,ncid,varname,cfg%nlat,cfg%il2,nbs)

    varname="csalrol"
    CALL unravel_3d(CSALROL,ncid,varname,cfg%nlat,cfg%il2,nbs)
    
    varname="emisrot"
    CALL unravel_3d(EMISROT,ncid,varname,cfg%nlat,cfg%il2,cfg%im)

    varname="gtrot"
    CALL unravel_3d(GTROT,ncid,varname,cfg%nlat,cfg%il2,cfg%im)

    varname="farerot"
    CALL unravel_3d(FAREROT,ncid,varname,cfg%nlat,cfg%il2,cfg%im)
        
    ! ISEED
    allocate(idata_3d(cfg%nlat,cfg%il2,4))
    
    varname="iseed"
    CALL CHECK(nf90_inq_varid(ncid, TRIM(varname), varid))
    CALL CHECK(nf90_get_var(ncid, varid, idata_3d))
  
    DO icol = 1, 4
      ix = 1
      DO ilon = 1, cfg%il2
        DO ilat = 1, cfg%nlat
          iseedrow(ix,icol) = idata_3d(ilat,ilon,icol)
          ix = ix + 1
        END DO
      END DO
    END DO
    
    ! Read in the 4D data
    varname="aerin"
    CALL unravel_4d(AERIN,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,cfg%idimr)

    varname="sw_ext_sa"
    CALL unravel_4d(SW_EXT_SA,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,nbs)

    varname="sw_ssa_sa"
    CALL unravel_4d(SW_SSA_SA,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,nbs)

    varname="sw_g_sa"
    CALL unravel_4d(SW_G_SA,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,nbs)

    varname="lw_abs_sa"
    CALL unravel_4d(LW_ABS_SA,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,nbl)

    varname="salbrot"
    CALL unravel_4d(SALBROT,ncid,varname,cfg%nlat,cfg%il2,cfg%im,nbs)

    varname="csalrot"
    CALL unravel_4d(CSALROT,ncid,varname,cfg%nlat,cfg%il2,cfg%im,nbs)

    varname="rel_sub"
    CALL unravel_4d(REL_SUB,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,cfg%nxloc)

    varname="rei_sub"
    CALL unravel_4d(REI_SUB,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,cfg%nxloc)

    varname="clw_sub"
    CALL unravel_4d(CLW_SUB,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,cfg%nxloc)

    varname="cic_sub"
    CALL unravel_4d(CIC_SUB,ncid,varname,cfg%nlat,cfg%il2,cfg%ilev,cfg%nxloc)

    ! There are a few scalars needed for the radiative transfer but we should set
    ! them to appropriate default values here.

    KOUNT = 0
    JLAT  = 0
    SOLV  = 0.0
    RRSQ  = 1.0
    
    ! Close the input file
    CALL CHECK(nf90_close(ncid))
    
    RETURN
  END SUBROUTINE read_full_global_gcm_input
  
  SUBROUTINE prep_rfmip_data(cfg) ! INPUT
    
    ! Prepare the various inputs needed for the radiative transfer.
    ! This will either manipulation of data read in or derivation of variables.
    ! If the variable is not set in the configuration, read in or set here then
    ! it has been zeroed in zero_arrays.
    
    USE arrays_mod, only : SHTJ,    &
                           UNOTND,  &
                           DSHJ,    &
                           DZ,      &
                           QC,      &
                           FAREROT, &
                           KOUNT,   &
                           SOLV,    &
                           JLAT
                           
    USE parameters_mod, only : R_ONE,    &
                               M_h2o,    &
                               M_dry_air
                               
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg
    
    ! LOCAL    
    INTEGER :: il      ! Counter over profiles
    INTEGER :: i_lay   ! Counter over layers
    INTEGER :: i_lev   ! Counter over levels
    
    REAL :: ROG ! Ratio of gas constant to gravity
    REAL :: SH ! Specific humidity [g/g]
    
    ! Ugh.  To get the constants consistent with that used in the CanAM physics
    ! I'll need to access the PARAMS common block here.  TO BE REPLACED!!!
    
    REAL :: WW, TW, A, ASQ, GRAV, RGAS, RGOCP, RGOASQ, CPRES, RGASV, CPRESV
    COMMON /PARAMS/ WW, TW, A, ASQ, GRAV, RGAS, RGOCP, RGOASQ, CPRES, RGASV, CPRESV

    REAL :: rrsq, cosd, sind

    COMMON /ECCENT/ rrsq,cosd,sind   

    ! Compute the layer thickness in sigma level and the geometric thickness
    ROG = RGAS/GRAV
    DO i_lay = 1, cfg%ilev
      DO il = 1, cfg%ilg
        DSHJ(il,i_lay) = SHTJ(il,i_lay+1)-SHTJ(il,i_lay)
        DZ(il,i_lay) = ROG * UNOTND(il,i_lay) * LOG(SHTJ(il,i_lay+1)/SHTJ(il,i_lay))
      END DO ! il
    END DO  ! i_lay
    
    ! Adjust the units of the water vapour
    ! It is provided as molar fraction but the radiative transfer expects it in 
    ! specific humidity.
    
    DO i_lay = 1, cfg%ilev
      DO il = 1, cfg%ilg
        QC(il,i_lay) = QC(il,i_lay)*0.6219
      END DO ! il
    END DO  ! i_lay
    
    ! Set the fractional area within the grid to 1.0
    ! Set the number of subgrid tiles to 1
    FAREROT(:,:) = R_ONE
    
    ! There are a few scalars needed for the radiative transfer but not provided
    ! for RFMIP so set them to appropriate values here.
    KOUNT = 0
    JLAT  = 0
    SOLV  = 0.0
    rrsq  = 1.0 
    
    RETURN
  END SUBROUTINE prep_rfmip_data

  SUBROUTINE read_rfmip_ghg(ghg_data, & ! OUTPUT
                            varname,  & ! INPUT
                            ncid,     &
                            ilg,      &
                            n_lay,    &
                            n_site,   &
                            n_expt    )
                            
    ! Read in the GHG data for the CMIP6/RFMIP profiles
    ! The data contains a number of sites and a number of experiments for each
    ! site.  The profiles for experiments and sites will be "unfolded" into the
    ! single column number dimension and manipulated as needed for the output.
    
    USE parameters_mod, only : MAXLEN_CHAR
    USE netcdf
    
    IMPLICIT NONE
    
    ! OUTPUT
    REAL, DIMENSION(ilg,n_lay), INTENT(OUT) :: ghg_data !< Array with all of the GHG profiles for all experiments and sites
    
    ! INPUT
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: varname !< Name of GHG variable to extract from input
    
    INTEGER, INTENT(IN) :: ncid   !< ID for the netcdf file with the GHGs
    INTEGER, INTENT(IN) :: n_lay  !< Number of layers in the GHG profile
    INTEGER, INTENT(IN) :: n_expt !< Number of experiments
    INTEGER, INTENT(IN) :: n_site !< Number of sites
    INTEGER, INTENT(IN) :: ilg    !< Number of columns (number of sites time number of experiments)
    
    ! LOCAL    
    INTEGER :: i_site  ! Counter over site
    INTEGER :: i_expt  ! Counter over experiments
    INTEGER :: il      ! Counter over profiles
    INTEGER :: i_lay   ! Counter over layers
    INTEGER :: varid ! NetCDF file ID

    REAL :: ghg_scale_factor !< Factor by which to scale the mole fraction
    
    REAL, ALLOCATABLE, DIMENSION(:) :: data_1d
    
    CHARACTER(LEN=MAXLEN_CHAR) :: att_units ! Hold the units attribute values
    CHARACTER(LEN=MAXLEN_CHAR) :: att_name  ! Units attribute name
    
    ALLOCATE(data_1d(n_expt))
    
    CALL CHECK(nf90_inq_varid(ncid, TRIM(varname),  varid))
    CALL CHECK(nf90_get_var(ncid, varid, data_1d))
    att_name="units"
    CALL CHECK(nf90_get_att(ncid, varid, att_name, att_units))
    READ(att_units,*) ghg_scale_factor

    DO i_lay = 1, n_lay
      il = 1
      DO i_site = 1, n_site
        DO i_expt = 1, n_expt
          ghg_data(il,i_lay)   = data_1d(i_expt)*ghg_scale_factor
          il = il + 1
        END DO ! i_expt
      END DO ! i_site
    END DO ! i_lay

    DEALLOCATE(data_1d)
    
    RETURN
  END SUBROUTINE read_rfmip_ghg

  SUBROUTINE check(status)

    USE netcdf

    IMPLICIT NONE

    INTEGER, INTENT (in) :: status

    IF(status /= nf90_noerr) THEN 
       WRITE(6,'(A,I5)') 'netCDF library error code ',status
       WRITE(6,*) TRIM(ADJUSTL(nf90_strerror(status)))
       STOP 
    END IF
    
    RETURN
    
  END SUBROUTINE check

  SUBROUTINE unravel_3d(data_out, &
                        ncid,     &
                        varname,  &
                        d1_in,    &
                        d2_in,    &
                        d3_in     )
                        
  ! Take 3Darrays that are lat,lon,dimension and unroll them to be
  ! 2D arrays that are lat*lon,dimension
  
  USE NETCDF
  IMPLICIT NONE
  
  ! INPUT
  INTEGER, INTENT(IN) :: ncid,  &
                         d1_in, &
                         d2_in, &
                         d3_in

  CHARACTER(LEN=*), INTENT(IN) :: varname

  ! OUTPUT
  REAL, DIMENSION(:,:), INTENT(OUT) :: data_out
  
  ! LOCAL
  INTEGER :: varid
  INTEGER :: ix
  INTEGER :: id1, id2, id3
  
  REAL, DIMENSION(d1_in,d2_in,d3_in) :: data_3d

  CALL CHECK(nf90_inq_varid(ncid, TRIM(varname), varid))
  CALL CHECK(nf90_get_var(ncid, varid, data_3d))
    
  DO id3 = 1, d3_in
    ix = 1
    DO id2 = 1, d2_in
      DO id1 = 1, d1_in
        data_out(ix,id3) = data_3d(id1,id2,id3)
        ix = ix + 1
      END DO
    END DO
  END DO
  
  RETURN
  
  END SUBROUTINE unravel_3d

  SUBROUTINE unravel_4d(data_out, &
                        ncid,     &
                        varname,  &
                        d1_in,    &
                        d2_in,    &
                        d3_in,    &
                        d4_in     )
                        
  ! Take 4D arrays that are lat,lon,dimension3,dimension4 and unroll them to be
  ! 3D arrays that are lat*lon,dimension3,dimension4
  
  USE NETCDF
  IMPLICIT NONE
  
  ! INPUT
  INTEGER, INTENT(IN) :: ncid,  &
                         d1_in, &
                         d2_in, &
                         d3_in, &
                         d4_in

  CHARACTER(LEN=*), INTENT(IN) :: varname

  ! OUTPUT
  REAL, DIMENSION(:,:,:), INTENT(OUT) :: data_out
  
  ! LOCAL
  INTEGER :: varid
  INTEGER :: ix
  INTEGER :: id1, id2, id3, id4
  
  REAL, DIMENSION(d1_in,d2_in,d3_in,d4_in) :: data_4d

  CALL CHECK(nf90_inq_varid(ncid, TRIM(varname), varid))
  CALL CHECK(nf90_get_var(ncid, varid, data_4d))
  
  DO id4 = 1, d4_in
    DO id3 = 1, d3_in
      ix = 1
      DO id2 = 1, d2_in
        DO id1 = 1, d1_in
          data_out(ix,id3,id4) = data_4d(id1,id2,id3,id4)
          ix = ix + 1
        END DO
      END DO
    END DO
  END DO
  
  RETURN
  
END SUBROUTINE unravel_4d
  
END MODULE read_input_mod

!> \file
!> Routines to read in the inputs needed for the radiative transfer 
!! calculations.
