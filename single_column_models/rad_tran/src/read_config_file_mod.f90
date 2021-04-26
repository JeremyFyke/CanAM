!>\file
!>\brief Read in the information from the configuration file.
!!
!! @author Jason Cole
!

MODULE read_config_file_mod

    type cfg_values    
      INTEGER :: isvaod          !< Output diagnostic aerosol optical thickness, no=0, yes=1 [1]
      INTEGER :: imam            !< Perform MAM radiation calculations, no=0, yes=1 [1]
      INTEGER :: iexplvol        !< Prescribed stratospheric aerosols in calculations, no=0, yes=1 [1]
      INTEGER :: ivtau           !< Type of stratospheric aerosols optics, Sato=1, CMIP6=2 [1]
      INTEGER :: max_sam         !< Maximum number of samples for the McICA calculations [1]
      INTEGER :: iseedrow        !< Seed for random number generator [1] ! Set single value her use for all columns
      INTEGER :: il1             !< Start column for calculations [1]
      INTEGER :: il2             !< End column for calculations [1]
      INTEGER :: ilg             !< Total number of columns [1]
      INTEGER :: nlat            !< Number of latitudes [1]
      INTEGER :: ilev            !< Number of vertical layers [1]
      INTEGER :: lev             !< Number of vertical levels (layer interfaces) [1]
      INTEGER :: nxloc           !< Number of subcolumns for McICA [1]
      INTEGER :: im              !< Number of tiles [1]
      INTEGER :: ivers           !< Sampling method for McICA, 1=basic, 2=cloudy, 3=spectral [1]
      INTEGER :: mcica           !< Indicate using McICA method (1) or deterministic method (0) [1]
      INTEGER :: iradforce       !< Is the calculation a radiative forcing calculation [1] ! Never is for offline
      INTEGER :: irad_flux_profs !< Output the radiative flux profiles (1) or not (0) [1]
      INTEGER :: iactive_rt      !< Is call to raddriv for active (1) or diagnostic (0) calculation [1] ! Always active in offline mode
      INTEGER :: itilerad        !< Is the surface tiled (1) or not (0) [1]
      INTEGER :: ipam            !< Using bulk aerosols (0) or PAM aerosols (1) [1]
      INTEGER :: idist           !< Distribution to use for PDF of horizontal variability of cloud condensate, beta=1, gamma=2
      INTEGER :: ioverlap        !< Vertical overlap for clouds in radiation, CCCma max-ran=0, Geleyn max-ran=1, decorrelation lengths=2
      INTEGER :: ipph            !< Switch for horizontal variability of cloud condensate, homogeneous=0, inhomogeneous=1
      INTEGER :: ipph_re         !< Switch for homogeneous effective cloud particle size (0) or inhomogeneous (1)
      INTEGER :: input_type      !< Type of input, RFMIP=1
      INTEGER :: output_type     !< Type of input, RFMIP=1
      INTEGER :: num_profile     !< Number of profiles
      INTEGER :: num_experiment  !< Number of experiments to perform for each profile. Default is 1 but RFMIP has 18 per profile.
      
      ! These are configuration parameters that are derived from those read in
      INTEGER :: idimr           !< Set the number of aerosols passed into radiation, depends on bulk (ipam=0) or PAM (ipam=1)

      ! Control if certain things are done in the simulation
      LOGICAL :: compute_subgrid_clouds !< If we should simulate subgrid-scale clouds (.true.) or use directly fields read in (.false.)
    end type cfg_values
    
CONTAINS
  
  SUBROUTINE read_config_file(cfg_filename,    & ! INPUT
                              cfg_settings     ) ! OUTPUT

    ! It seems that reading a namelist into a derived data type is not robust
    ! or even possible for older Fortran so I will read the namelist into a 
    ! locally defined variable and then copy it into the derived type.
    
    USE parameters_mod, only : MAXLEN_CHAR, &
                               EXIT_CODE_CONFIG

    IMPLICIT NONE
    
    ! INPUT 
    CHARACTER(LEN=MAXLEN_CHAR), INTENT(IN) :: cfg_filename !< Name of the configuration file
    
    ! OUTPUT
    TYPE(cfg_values), INTENT(OUT) :: cfg_settings !< Type holding all configuration settings
    
    ! LOCAL
    INTEGER :: isvaod          !< Output diagnostic aerosol optical thickness, no=0, yes=1 [1]
    INTEGER :: imam            !< Perform MAM radiation calculations, no=0, yes=1 [1]
    INTEGER :: iexplvol        !< Prescribed stratospheric aerosols in calculations, no=0, yes=1 [1]
    INTEGER :: ivtau           !< Type of stratospheric aerosols optics, Sato=1, CMIP6=2 [1]
    INTEGER :: max_sam         !< Maximum number of samples for the McICA calculations [1]
    INTEGER :: iseedrow        !< Seed for random number generator [1] ! Set single value her use for all columns
    INTEGER :: il1             !< Start column for calculations [1]
    INTEGER :: il2             !< End column for calculations [1]
    INTEGER :: ilg             !< Total number of columns [1]
    INTEGER :: nlat            !< Number of latitudes [1]    
    INTEGER :: ilev            !< Number of vertical layers [1]
    INTEGER :: lev             !< Number of vertical levels (layer interfaces) [1]
    INTEGER :: nxloc           !< Number of subcolumns for McICA [1]
    INTEGER :: im              !< Number of tiles [1]
    INTEGER :: ivers           !< Sampling method for McICA, 1=clds, 2=spec, 3=ref [1]
    INTEGER :: mcica           !< Indicate using McICA method (1) or deterministic method (0) [1]
    INTEGER :: iradforce       !< Is the calculation a radiative forcing calculation [1] ! Never is for offline
    INTEGER :: irad_flux_profs !< Output the radiative flux profiles (1) or not (0) [1]
    INTEGER :: iactive_rt      !< Is call to raddriv for active (1) or diagnostic (0) calculation [1] ! Always active in offline mode
    INTEGER :: itilerad        !< Is the surface tiled (1) or not (0) [1]
    INTEGER :: ipam            !< Using bulk aerosols (0) or PAM aerosols (1) [1]
    INTEGER :: idist           !< Distribution to use for PDF of horizontal variability of cloud condensate, beta=1, gamma=2
    INTEGER :: ioverlap        !< Vertical overlap for clouds in radiation, CCCma max-ran=0, Geleyn max-ran=1, decorrelation lengths=2
    INTEGER :: ipph            !< Switch for horizontal variability of cloud condensate, homogeneous=0, inhomogeneous=1
    INTEGER :: ipph_re         !< Switch for homogeneous effective cloud particle size (0) or inhomogeneous (1)
    INTEGER :: input_type      !< Type of input, RFMIP=1
    INTEGER :: output_type     !< Type of input, RFMIP=1
    INTEGER :: num_profile     !< Number of profiles
    INTEGER :: num_experiment  !< Number of experiments to perform for each profile. Default is 1 but RFMIP has 18 per profile.

    ! These are configuration parameters that are derived from those read in
    INTEGER :: idimr           !< Set the number of aerosols passed into radiation, depends on bulk (ipam=0) or PAM (ipam=1)

    ! Control if certain things are done in the simulation
    LOGICAL :: compute_subgrid_clouds !< If we should simulate subgrid-scale clouds (.true.) or use directly fields read in (.false.)

    INTEGER :: iu
    LOGICAL :: ok
    
    ! Define the configuration namelist
    namelist /configuration/ isvaod,          &
                             imam,            &
                             iexplvol,        &
                             ivtau,           &
                             max_sam,         &
                             iseedrow,        &
                             il1,             &
                             il2,             &
                             ilg,             &
                             nlat,            &
                             ilev,            &
                             lev,             &
                             nxloc,           &
                             im,              &
                             ivers,           &
                             mcica,           &
                             iradforce,       &
                             irad_flux_profs, &
                             iactive_rt,      &
                             itilerad,        &
                             ipam,            &
                             idist,           &
                             ioverlap,        &
                             ipph,            &
                             ipph_re,         &
                             input_type,      &
                             output_type,     &
                             num_profile,     &
                             num_experiment,  &
                             compute_subgrid_clouds

    ! Some defaults, just in case values are not defined in the namelist
    compute_subgrid_clouds = .true.
                             
    ! Read in the configuration file namelist.
    
    INQUIRE(file=TRIM(cfg_filename),exist=ok)
    
    IF (ok) THEN
      iu = 16
      OPEN(iu,file=TRIM(cfg_filename),form='formatted')
      READ(iu,nml=configuration)
      CLOSE(iu)
    ELSE
      WRITE(6,*) 'Error opening configuration file ',TRIM(cfg_filename)
      STOP EXIT_CODE_CONFIG
    ENDIF ! ok
        
    ! Copy the information into cfg_settings

    cfg_settings%isvaod          = isvaod
    cfg_settings%imam            = imam
    cfg_settings%iexplvol        = iexplvol
    cfg_settings%ivtau           = ivtau
    cfg_settings%max_sam         = max_sam
    cfg_settings%iseedrow        = iseedrow
    cfg_settings%il1             = il1
    cfg_settings%il2             = il2
    cfg_settings%ilg             = ilg
    cfg_settings%nlat            = nlat
    cfg_settings%ilev            = ilev
    cfg_settings%lev             = lev
    cfg_settings%nxloc           = nxloc
    cfg_settings%im              = im
    cfg_settings%ivers           = ivers
    cfg_settings%mcica           = mcica
    cfg_settings%iradforce       = iradforce
    cfg_settings%irad_flux_profs = irad_flux_profs
    cfg_settings%iactive_rt      = iactive_rt
    cfg_settings%itilerad        = itilerad
    cfg_settings%ipam            = ipam
    cfg_settings%idist           = idist
    cfg_settings%ioverlap        = ioverlap
    cfg_settings%ipph            = ipph
    cfg_settings%ipph_re         = ipph_re
    cfg_settings%input_type      = input_type
    cfg_settings%output_type     = output_type
    cfg_settings%num_profile     = num_profile
    cfg_settings%num_experiment  = num_experiment
    cfg_settings%compute_subgrid_clouds = compute_subgrid_clouds
    
    ! Based on the value of ipam set idimr (follow approach in p_sizes)
    IF (ipam == 0) THEN ! Bulk
      cfg_settings%idimr = 9
    ELSE ! PAM
      cfg_settings%idimr = 17
    END IF ! ipam
        
    ! Should call a routine here to check that the configuration parameters
    ! are consistent and make sense.
    
    RETURN
    
  END SUBROUTINE read_config_file
  
  
END MODULE read_config_file_mod

!> \file
!> Read in the information from the configuration file.  The information is 
!! provided in a namelist.
