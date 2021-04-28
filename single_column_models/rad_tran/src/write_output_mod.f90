!>\file
!>\brief Routines to write the outputs from the radiative transfer 
!! calculations.
!!
!! @author Jason Cole
!

MODULE write_output_mod

  PRIVATE :: write_rfmip_output
  PRIVATE :: write_canam_output
  PRIVATE :: check
  PRIVATE :: write_full_gcm_output
  
CONTAINS
  
  SUBROUTINE write_output(outdir,      & ! INPUT
                          outfilename, &
                          cfg          )
  
    USE parameters_mod, only : MAXLEN_CHAR
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    type(cfg_values), INTENT(IN) :: cfg !< Configuration

    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outdir !< Output directory
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outfilename !< Output filename

    ! LOCAL
    
    IF (cfg%output_type == 1) THEN ! RFMIP type output
      ! Write the flux data needed for RFMIP
      CALL write_rfmip_output(outdir,      &
                              outfilename, &
                              cfg          )
    ELSEIF (cfg%output_type == 2) THEN ! CanAM output using ASCII files
      ! Write all radiative data to file
      CALL write_full_gcm_output(outdir,      &
                                 outfilename, &
                                 cfg          )
    ELSEIF (cfg%output_type == 3) THEN ! CanAM type output
      ! Write all radiative data to file
      CALL write_canam_output(outdir,      &
                              outfilename, &
                              cfg          )
    ENDIF ! output_type
    
    RETURN
  END SUBROUTINE write_output

  SUBROUTINE write_rfmip_output(outdir,      & ! INPUT
                                outfilename, &
                                cfg          )
    !>\file
    !>\brief Create and write the output needed for the RFMIP calculations.
    
    USE parameters_mod, only : MAXLEN_CHAR
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod, only : fladrol, &
                           flaurol, &
                           fsadrol, &
                           fsaurol
    USE netcdf
    
    IMPLICIT NONE

    ! INPUT
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outdir !< Output directory
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outfilename !< Output filename
        
    type(cfg_values), INTENT(IN) :: cfg !< Configuration
    
    ! Local
    CHARACTER(LEN=MAXLEN_CHAR) :: ofilename ! Output filename

    INTEGER :: ncid ! NetCDF file ID
    INTEGER :: lev_dimid        ! ID for level dimension
    INTEGER :: profile_dimid    ! ID for profile dimension
    INTEGER :: expt_dimid       ! ID for experiment per profile dimension
    INTEGER :: rld_varid        ! ID for downward thermal flux profiles
    INTEGER :: rlu_varid        ! ID for upward thermal flux profiles
    INTEGER :: rsd_varid        ! ID for downward solar flux profiles
    INTEGER :: rsu_varid        ! ID for upward solar flux profiles
    
    INTEGER, DIMENSION(3) :: dimids
    
    INTEGER :: iexpt    ! Counter over experiments
    INTEGER :: isite    ! Counter over sites
    INTEGER :: ilev     ! Counter over vertical levels
    INTEGER :: il       ! Counter over columns
    INTEGER :: ilev_loc ! Counter over vertical levels
        
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_rld ! Reshaped variable with results to write to file
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_rlu ! Reshaped variable with results to write to file
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_rsd ! Reshaped variable with results to write to file
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_rsu ! Reshaped variable with results to write to file
    
    !==================================================================
    ! Create the NetCDF file for output with some basic information.
    WRITE(ofilename,'(A,A,A)') TRIM(outdir),'/',TRIM(outfilename)
    
    CALL CHECK(nf90_create(TRIM(ofilename), nf90_clobber, ncid))
    
    ! Add dimensions
    CALL CHECK(nf90_def_dim(ncid,'levels', cfg%lev, lev_dimid))
    CALL CHECK(nf90_def_dim(ncid,'profile', cfg%num_profile, profile_dimid))
    CALL CHECK(nf90_def_dim(ncid,'experiment', cfg%num_experiment, expt_dimid))
    
    dimids = (/ lev_dimid, profile_dimid, expt_dimid /)

    CALL CHECK(nf90_def_var(ncid, "rld", NF90_FLOAT, dimids, rld_varid))
    CALL CHECK(nf90_def_var(ncid, "rlu", NF90_FLOAT, dimids, rlu_varid))
    CALL CHECK(nf90_def_var(ncid, "rsd", NF90_FLOAT, dimids, rsd_varid))
    CALL CHECK(nf90_def_var(ncid, "rsu", NF90_FLOAT, dimids, rsu_varid))

    CALL CHECK(nf90_enddef(ncid))

    ! Reshape the results so they can be written to the file.
    ! Recall that the caluculations are a 2D array (column versus "height") where
    ! the columns are defined all experiments for site 1, all experiments for site 2,
    ! and so on for all sites.
    
    ALLOCATE(write_rld(cfg%lev,cfg%num_profile,cfg%num_experiment), &
             write_rlu(cfg%lev,cfg%num_profile,cfg%num_experiment), &
             write_rsd(cfg%lev,cfg%num_profile,cfg%num_experiment), &
             write_rsu(cfg%lev,cfg%num_profile,cfg%num_experiment)  )
             
    ilev_loc = 1
    DO ilev = 2, cfg%lev+1 ! The topmost level is TOA, the second topmost is top of model which is what we want
      il = 1
      DO isite = 1, cfg%num_profile
        DO iexpt = 1, cfg%num_experiment
          write_rld(ilev_loc,isite,iexpt) = fladrol(il,ilev)
          write_rlu(ilev_loc,isite,iexpt) = flaurol(il,ilev)
          write_rsd(ilev_loc,isite,iexpt) = fsadrol(il,ilev)
          write_rsu(ilev_loc,isite,iexpt) = fsaurol(il,ilev)
          il = il + 1
        END DO ! iexpt
      END DO ! isite
      ilev_loc = ilev_loc + 1
    END DO ! ilev
    
    CALL CHECK(nf90_put_var(ncid,rld_varid,write_rld))
    CALL CHECK(nf90_put_var(ncid,rlu_varid,write_rlu))
    CALL CHECK(nf90_put_var(ncid,rsd_varid,write_rsd))
    CALL CHECK(nf90_put_var(ncid,rsu_varid,write_rsu))
            
    ! Close the NetCDF file.
    CALL CHECK(nf90_close(ncid))
    
    DEALLOCATE(write_rld, &
               write_rlu, &
               write_rsd, &
               write_rsu  )

    RETURN
  END SUBROUTINE write_rfmip_output

  SUBROUTINE write_full_gcm_output(outdir,      & ! INPUT
                                   outfilename, &
                                   cfg          )
    !>\file
    !>\brief Create and write the output typically used in CanAM.  Use an ASCII
    !        file to avoid dealing with netCDF.
    
    USE parameters_mod, only : MAXLEN_CHAR
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod, only : fladrol, &
                           flaurol, &
                           fsadrol, &
                           fsaurol, &
                           hrlrow,  &
                           pressg,  &
                           shj,     &
                           shtj
    USE netcdf
    
    IMPLICIT NONE

    ! INPUT
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outdir !< Output directory
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outfilename !< Output filename
        
    type(cfg_values), INTENT(IN) :: cfg !< Configuration
    
    ! Local
    CHARACTER(LEN=MAXLEN_CHAR) :: ofilename ! Output filename
    
    INTEGER :: ix   
    INTEGER :: iz
    
    REAL, DIMENSION(cfg%ilg,cfg%ilev) :: p_layer
    REAL, DIMENSION(cfg%ilg,cfg%lev)  :: p_level
    
    ! Compute the pressure profiles for the output
    DO iz = 1, cfg%ilev
      DO ix = cfg%il1,cfg%il2
        p_layer(ix,iz) = pressg(ix)*shj(ix,iz)
      END DO
    END DO

    DO iz = 1, cfg%lev
      DO ix = cfg%il1,cfg%il2
        p_level(ix,iz) = pressg(ix)*shtj(ix,iz)
      END DO
    END DO
    
    ! Construct the output file name and open it up
    WRITE(ofilename,'(A,A,A)') TRIM(outdir),'/',TRIM(outfilename)
    OPEN(UNIT=15,FILE=TRIM(ofilename))
    
    ! Write out the size information
    WRITE(15,*) 'Number layers, Number levels, Number columns'
    WRITE(15,*) cfg%ilev, cfg%lev,cfg%il2-cfg%il1+1
    
    ! Write out the profiles.  Do it one variable at a time to the same file.
    WRITE(15,*) "Pressure on model levels (layer interfaces)"
    DO iz = 1, cfg%lev
      WRITE(15,'(I4,150E14.4)') iz,(p_level(ix,iz),ix=cfg%il1,cfg%il2)
    END DO
    
    WRITE(15,*)
    WRITE(15,*) "All-sky downward thermal fluxes on model levels"
    DO iz = 2, cfg%lev
      WRITE(15,'(I4,150E14.4)') iz,(fladrol(ix,iz),ix=cfg%il1,cfg%il2)
    END DO

    WRITE(15,*)
    WRITE(15,*) "All-sky upward thermal fluxes on model levels"
    DO iz = 2, cfg%lev
      WRITE(15,'(I4,150E14.4)') iz,(flaurol(ix,iz),ix=cfg%il1,cfg%il2)
    END DO

    WRITE(15,*)
    WRITE(15,*) "All-sky downward solar fluxes on model levels"
    DO iz = 2, cfg%lev
      WRITE(15,'(I4,150E14.4)') iz,(fsadrol(ix,iz),ix=cfg%il1,cfg%il2)
    END DO

    WRITE(15,*)
    WRITE(15,*) "All-sky upward solar fluxes on model levels"
    DO iz = 2, cfg%lev
      WRITE(15,'(I4,150E14.4)') iz,(fsaurol(ix,iz),ix=cfg%il1,cfg%il2)
    END DO

    WRITE(15,*) "Pressure on model layers (layer mid-points)"
    DO iz = 1, cfg%ilev
      WRITE(15,'(I4,150E14.4)') iz,(p_layer(ix,iz),ix=cfg%il1,cfg%il2)
    END DO

    WRITE(15,*)
    WRITE(15,*) "All-sky thermal heating rates for model layers"
    DO iz = 1, cfg%ilev
      WRITE(15,'(I4,150E14.4)') iz,(hrlrow(ix,iz),ix=cfg%il1,cfg%il2)
    END DO
            
    RETURN
  END SUBROUTINE write_full_gcm_output
  
  SUBROUTINE write_canam_output(outdir,      & ! INPUT
                                outfilename, &
                                cfg          )
    !>\file
    !>\brief Create and write the output typically used in CanAM.
    
    USE parameters_mod, only : MAXLEN_CHAR
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod, only : fladrol, flcdrol, &
                           flaurol, flcurol, &
                           fsadrol, fscdrol, &
                           fsaurol, fscurol, &
                           hrlrow,  hrlcrow, &
                           hrsrow, hrscrow
    USE netcdf
    
    IMPLICIT NONE

    ! INPUT
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outdir !< Output directory
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: outfilename !< Output filename
        
    type(cfg_values), INTENT(IN) :: cfg !< Configuration
    
    ! Local
    CHARACTER(LEN=MAXLEN_CHAR) :: ofilename ! Output filename

    INTEGER :: ncid ! NetCDF file ID
    INTEGER :: lev_dimid        ! ID for level dimension
    INTEGER :: lay_dimid        ! ID for layers dimension
    INTEGER :: lat_dimid        ! ID for latitude dimension
    INTEGER :: lon_dimid        ! ID for longitude dimension
    INTEGER :: rld_varid        ! ID for downward thermal flux profiles
    INTEGER :: rldc_varid       ! ID for downward clear-sky thermal flux profiles
    INTEGER :: rlu_varid        ! ID for upward thermal flux profiles
    INTEGER :: rluc_varid       ! ID for upward clear-sky thermal flux profiles
    INTEGER :: rsd_varid        ! ID for downward solar flux profiles
    INTEGER :: rsdc_varid       ! ID for downward clear-sky solar flux profiles
    INTEGER :: rsu_varid        ! ID for upward solar flux profiles
    INTEGER :: rsuc_varid       ! ID for upward clear-sky solar flux profiles
    INTEGER :: hrl_varid        ! ID for thermal heating profiles
    INTEGER :: hrlc_varid       ! ID for thermal clear-sky heating profiles
    INTEGER :: hrs_varid        ! ID for thermal heating profiles
    INTEGER :: hrsc_varid       ! ID for thermal clear-sky heating profiles
    
    INTEGER, DIMENSION(3) :: dimids
            
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_flux ! Reshaped variable with results to write to file
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: write_hr ! Reshaped variable with results to write to file
    
    !==================================================================
    ! Create the NetCDF file for output with some basic information.
    WRITE(ofilename,'(A,A,A)') TRIM(outdir),'/',TRIM(outfilename)
    
    CALL CHECK(nf90_create(TRIM(ofilename), nf90_clobber, ncid))
    
    ! Add dimensions
    CALL CHECK(nf90_def_dim(ncid,'levels', cfg%lev, lev_dimid))
    CALL CHECK(nf90_def_dim(ncid,'layers', cfg%ilev, lay_dimid))
    CALL CHECK(nf90_def_dim(ncid,'latitude', cfg%nlat, lat_dimid))
    CALL CHECK(nf90_def_dim(ncid,'longitude', cfg%il2, lon_dimid))
    
    dimids = (/ lat_dimid, lon_dimid, lev_dimid /)

    CALL CHECK(nf90_def_var(ncid, "rld", NF90_FLOAT, dimids, rld_varid))
    CALL CHECK(nf90_def_var(ncid, "rldc", NF90_FLOAT, dimids, rldc_varid))

    CALL CHECK(nf90_def_var(ncid, "rlu", NF90_FLOAT, dimids, rlu_varid))
    CALL CHECK(nf90_def_var(ncid, "rluc", NF90_FLOAT, dimids, rluc_varid))

    CALL CHECK(nf90_def_var(ncid, "rsd", NF90_FLOAT, dimids, rsd_varid))
    CALL CHECK(nf90_def_var(ncid, "rsdc", NF90_FLOAT, dimids, rsdc_varid))

    CALL CHECK(nf90_def_var(ncid, "rsu", NF90_FLOAT, dimids, rsu_varid))
    CALL CHECK(nf90_def_var(ncid, "rsuc", NF90_FLOAT, dimids, rsuc_varid))

    dimids = (/ lat_dimid, lon_dimid, lay_dimid /)
    CALL CHECK(nf90_def_var(ncid, "hrl", NF90_FLOAT, dimids, hrl_varid))
    CALL CHECK(nf90_def_var(ncid, "hrlc", NF90_FLOAT, dimids, hrlc_varid))

    CALL CHECK(nf90_def_var(ncid, "hrs", NF90_FLOAT, dimids, hrs_varid))
    CALL CHECK(nf90_def_var(ncid, "hrsc", NF90_FLOAT, dimids, hrsc_varid))

    CALL CHECK(nf90_enddef(ncid))

    ! Reshape the results so they can be written to the file.
    ! Recall that the calculations are a 2D array (column versus "height") where
    ! the columns are defined all experiments for site 1, all experiments for site 2,
    ! and so on for all sites.
    
    ALLOCATE(write_flux(cfg%nlat,cfg%il2,cfg%lev), &
             write_hr(cfg%nlat,cfg%il2,cfg%ilev))

    CALL write_flux_canam(write_flux,fladrol,rld_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,flcdrol,rldc_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,flaurol,rlu_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,flcurol,rluc_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,fsadrol,rsd_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,fscdrol,rsdc_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,fsaurol,rsu_varid,ncid,cfg)
    CALL write_flux_canam(write_flux,fscurol,rsuc_varid,ncid,cfg)

    CALL write_hr_canam(write_hr,hrlrow,hrl_varid,ncid,cfg)
    CALL write_hr_canam(write_hr,hrlcrow,hrlc_varid,ncid,cfg)    
    CALL write_hr_canam(write_hr,hrsrow,hrs_varid,ncid,cfg)
    CALL write_hr_canam(write_hr,hrscrow,hrsc_varid,ncid,cfg)    
                
    ! Close the NetCDF file.
    CALL CHECK(nf90_close(ncid))
    
    DEALLOCATE(write_flux, &
               write_hr)
    RETURN
  END SUBROUTINE write_canam_output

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

  SUBROUTINE write_flux_canam(data_write, &
                              data_in, &
                              varid, &
                              ncid, &
                              cfg )
                              
  ! Reshape the data from the radiative transfer calculations, then write to 
  ! netCDF file.
  
  USE read_config_file_mod, only : cfg_values
  USE netcdf
  
  IMPLICIT NONE
  
  ! INPUT
  REAL, DIMENSION(:,:,:), INTENT(INOUT) :: data_write
  REAL, DIMENSION(:,:), INTENT(IN) :: data_in
  
  INTEGER, INTENT(IN) :: varid
  INTEGER, INTENT(IN) :: ncid
  
  type(cfg_values), INTENT(IN) :: cfg !< Configuration  
  
  ! LOCAL
  INTEGER :: ilat     ! Counter over latitudes
  INTEGER :: ilon     ! Counter over longitudes
  INTEGER :: ilev     ! Counter over vertical levels
  INTEGER :: il       ! Counter over columns
  INTEGER :: ilev_loc ! Counter over vertical levels
    
  ilev_loc = 1
  DO ilev = 2, cfg%lev+1 ! The topmost level is TOA, the second topmost is top of model which is what we want
    il = 1
    DO ilon = 1, cfg%il2
      DO ilat = 1, cfg%nlat
        data_write(ilat,ilon,ilev_loc) = data_in(il,ilev)
        il = il + 1
      END DO ! ilat
    END DO ! ilon
    ilev_loc = ilev_loc + 1
  END DO ! ilev  

  CALL CHECK(nf90_put_var(ncid,varid,data_write))

  RETURN
END SUBROUTINE write_flux_canam

  SUBROUTINE write_hr_canam(data_write, &
                            data_in, &
                            varid, &
                            ncid, &
                            cfg )
                              
  ! Reshape the data from the radiative transfer calculations, then write to 
  ! netCDF file.
  
  USE read_config_file_mod, only : cfg_values
  USE netcdf
  
  IMPLICIT NONE
  
  ! INPUT
  REAL, DIMENSION(:,:,:), INTENT(INOUT) :: data_write
  REAL, DIMENSION(:,:), INTENT(IN) :: data_in
  
  INTEGER, INTENT(IN) :: varid
  INTEGER, INTENT(IN) :: ncid
  
  type(cfg_values), INTENT(IN) :: cfg !< Configuration  
  
  ! LOCAL
  INTEGER :: ilat     ! Counter over latitudes
  INTEGER :: ilon     ! Counter over longitudes
  INTEGER :: ilay     ! Counter over vertical layers
  INTEGER :: il       ! Counter over columns

  DO ilay = 1, cfg%ilev
    il = 1
    DO ilon = 1, cfg%il2
      DO ilat = 1, cfg%nlat
        data_write(ilat,ilon,ilay) = data_in(il,ilay)
        il = il + 1
      END DO ! ilat
    END DO ! ilon
  END DO ! ilay
    
  CALL CHECK(nf90_put_var(ncid,varid,data_write))

  RETURN
END SUBROUTINE write_hr_canam

END MODULE write_output_mod

!> \file
!> Routines to write the outputs from the radiative transfer 
!! calculations.
