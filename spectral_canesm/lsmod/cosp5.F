!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

! Modules and their dependencies (if any)
! MOD_COSP_CONSTANTS
! COSP_DEFS -> MOD_COSP_CONSTANTS
! INIT_COSP -> COSP_DEFS
! MOD_COSP_UTILS -> MOD_COSP_CONSTANTS
! M_MRGRNK
! ARRAY_LIB -> M_MRGRNK
! MATH_LIB
! OPTICS_LIB
! ZEFF -> MATH_LIB, OPTICS_LIB
! RADAR_SIMULATOR_TYPES
! RADAR_SIMULATOR_INIT -> RADAR_SIMULATOR_TYPES
! GASES
! CALC_RE
! DSD -> MATH_LIB, ARRAY_LIB
! RADAR_SIMULATOR -> M_MRGRNK, ARRAY_LIB, MATH_LIB, OPTICS_LIB, RADAR_SIMULATOR_TYPES
! PREC_SCOPS
! PF_to_MR
! FORMAT_INPUT -> ARRAY_LIB
! ATMOS_LIB
! MOD_COSP_TYPES -> MOD_COSP_CONSTANTS, MOD_COSP_UTILS
! MOD_COSP_RADAR -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES, RADAR_SIMULATOR_TYPES, ARRAY_LIB
!                   ATMOS_LIB, FORMAT_INPUT
! LIDAR_SIMULATOR
! PARASOL
! MOD_COSP_LIDAR -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES
! MOD_LLNL_STATS
! MOD_LMD_IPSL_STATS -> MOD_LLNL_STATS
! MOD_COSP_STATS -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES, MOD_LLNL_STATS, MOD_LMD_IPSL_STATS
! ICARUS
! MOD_COSP_ISCCP_SIMULATOR -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES
! MOD_COSP_MISR_SIMULATOR -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES
! MOD_COSP_CERES_STATS ->MOD_COSP_CONSTANTS, MOD_COSP_TYPES
! MOD_MODIS_SIM -> MOD_COSP_TYPES
! MOD_COSP_MODIS_SIMULATOR -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES, MOD_MODIS_SIM
! MOD_COSP_SIMULATOR -> MOD_COSP_TYPES, MOD_COSP_RADAR, MOD_COSP_LIDAR, MOD_COSP_ISCCP_SIMULATOR,
!                       MOD_COSP_MISR_SIMULATOR, MOD_COSP_STATS, MOD_COSP_CERES_STATS
! MOD_COSP -> MOD_COSP_TYPES, MOD_COSP_SIMULATOR
! MISR_simulator
! COSP_SIM_DRIVER -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES, MOD_COSP, COSP_DEFS
! CREATE_FIELDS_COSP -> MOD_COSP_CONSTANTS, MOD_COSP_TYPES
! SET_CONFIG_FLAGS -> MOD_COSP_TYPES, COSP_DEFS
! CLOUD_OPT_PROPS_ISCCP -> MOD_COSP_TYPES

      MODULE MOD_COSP_CONSTANTS
! Many constants used by simulators within COSP

      IMPLICIT NONE

    ! Indices to address arrays of LS and CONV hydrometeors
      integer,parameter :: I_LSCLIQ = 1
      integer,parameter :: I_LSCICE = 2
      integer,parameter :: I_LSRAIN = 3
      integer,parameter :: I_LSSNOW = 4
      integer,parameter :: I_CVCLIQ = 5
      integer,parameter :: I_CVCICE = 6
      integer,parameter :: I_CVRAIN = 7
      integer,parameter :: I_CVSNOW = 8
      integer,parameter :: I_LSGRPL = 9

    ! Missing value
! JNSC
! Change R_UNDEF since -1.0E30 too big to pack
!      real,parameter :: R_UNDEF = -1.0E30
      real,parameter :: R_UNDEF = -999.0
! Number of possible output variables
      integer,parameter :: N_OUT_LIST = 27
! Value for forward model result from a level that is under the ground
! Change R_GROUND since -1.0E20 too big to pack
!    real,parameter :: R_GROUND = -1.0E20
      real,parameter :: R_GROUND = -998.0

! Stratiform and convective clouds in frac_out
      integer, parameter :: I_LSC = 1,   ! Large-scale clouds
     1                      I_CVC = 2    ! Convective clouds

    !--- Radar constants
    ! CFAD constants
      integer,parameter :: DBZE_BINS     =   15 ! Number of dBZe bins in histogram (cfad)
      real,parameter    :: DBZE_MIN      = -100.0 ! Minimum value for radar reflectivity
      real,parameter    :: DBZE_MAX      =   80.0 ! Maximum value for radar reflectivity
      real,parameter    :: CFAD_ZE_MIN   =  -50.0 ! Lower value of the first CFAD Ze bin
      real,parameter    :: CFAD_ZE_WIDTH =    5.0 ! Bin width (dBZe)


    !--- Lidar constants
    ! CFAD constants
      integer,parameter :: SR_BINS       =   15
      integer,parameter :: DPOL_BINS     =   6
      real,parameter    :: LIDAR_UNDEF   =   999.999
    ! Other constants
      integer,parameter :: LIDAR_NCAT    =   4
      integer,parameter :: PARASOL_NREFL =   5 ! parasol
!     real,parameter,dimension(PARASOL_NREFL) :: PARASOL_SZA = (/0.0, 15.0, 30.0, 45.0, 60.0/)
      real,parameter,dimension(PARASOL_NREFL) ::
     1                         PARASOL_SZA = (/0.0,20.0,40.0,60.0,80.0/)
      real,parameter    :: DEFAULT_LIDAR_REFF = 30.0e-6 ! Default lidar effective radius

      integer,parameter :: LIDAR_NTEMP = 40
      real,parameter,dimension(LIDAR_NTEMP) :: LIDAR_PHASE_TEMP=
     1 (/-91.5,-88.5,-85.5,-82.5,-79.5,-76.5,-73.5,-70.5,-67.5,-64.5,
     2   -61.5,-58.5,-55.5,-52.5,-49.5,-46.5,-43.5,-40.5,-37.5,-34.5,
     3   -31.5,-28.5,-25.5,-22.5,-19.5,-16.5,-13.5,-10.5, -7.5, -4.5,
     4   -1.5,  1.5,  4.5,  7.5, 10.5, 13.5, 16.5, 19.5, 22.5, 25.5/)
      real,parameter,dimension(2,LIDAR_NTEMP) :: LIDAR_PHASE_TEMP_BNDS=
     1   reshape(source=(/
     2           -273.15,-90.,-90.,-87.,-87.,-84.,-84.,-81.,-81.,-78.,
     3           -78.,-75.,-75.,-72.,-72.,-69.,-69.,-66.,-66.,-63.,
     4           -63.,-60.,-60.,-57.,-57.,-54.,-54.,-51.,-51.,-48.,
     5           -48.,-45.,-45.,-42.,-42.,-39.,-39.,-36.,-36.,-33.,
     6           -33.,-30.,-30.,-27.,-27.,-24.,-24.,-21.,-21.,-18.,
     7           -18.,-15.,-15.,-12.,-12., -9., -9., -6., -6., -3.,
     8            -3.,  0.,  0.,  3.,  3.,  6.,  6.,  9.,  9., 12.,
     9            12., 15., 15., 18., 18., 21., 21., 24., 24.,100./),
     1            shape=(/2,40/))

    !--- MISR constants
      integer,parameter :: MISR_N_CTH = 16

    !--- MODIS constants
    ! The MODIS code is nicely compact but we need the pressure-tau bins numbers to allocate
    ! the arrays to save the fields.  Need to make sure they stay consistent
      integer,parameter :: a_numModisTauBins = 6 ! Look for numTauHistogramBins in MODIS code
      integer,parameter :: a_numModisPressureBins = 7 ! Look for numPressureHistogramBins in MODIS code
      integer,parameter :: a_numModisReffLiqBins = 6 ! Look for numMODISReffLiqBins in MODIS code
      integer,parameter :: a_numModisReffIceBins = 6 ! Look for numMODISReffIceBins in MODIS code

    !--- RTTOV constants
      integer,parameter :: RTTOV_MAX_CHANNELS = 8 !20

    ! ISCCP tau-Pc axes
      real,parameter,dimension(7) ::
     1 ISCCP_TAU = (/0.15, 0.80, 2.45, 6.5, 16.2, 41.5, 100.0/)
      real,parameter,dimension(2,7) ::
     1 ISCCP_TAU_BNDS =
     2 reshape(source=(/0.0,0.3,0.3,1.30,1.30,3.6,3.6,9.4,9.4,23.0,23.0,
     3                  60.0,60.0,100000.0/), shape=(/2,7/))

      real,parameter,dimension(7) ::
     1 ISCCP_PC = (/90000.,74000.,62000.,50000.,37500.,24500.,9000./)
      real,parameter,dimension(2,7) ::
     1 ISCCP_PC_BNDS =
     2 reshape(source=(/100000.0,80000.0,80000.0,68000.0,68000.0,56000.0
     3                 ,56000.0,44000.0,44000.0,31000.0,31000.0,18000.0,
     4                  18000.0,0.0/), shape=(/2,7/))

      real,parameter,dimension(MISR_N_CTH) ::
     1 MISR_CTH = (/ 0., 0.25, 0.75, 1.25, 1.75, 2.25, 2.75, 3.5,
     2               4.5, 6., 8., 10., 12., 14.5, 16., 18./)
      real,parameter,dimension(2,MISR_N_CTH) ::
     1 MISR_CTH_BNDS =
     2 reshape(source=(/ -99.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.5,
     3                  1.5, 2.0, 2.0, 2.5, 2.5, 3.0, 3.0, 4.0,
     4                  4.0, 5.0, 5.0, 7.0, 7.0, 9.0, 9.0, 11.0,
     5                 11.0, 13.0, 13.0, 15.0, 15.0, 17.0, 17.0, 99.0/),
     6                 shape=(/2,MISR_N_CTH/))

! CERES related
      integer, parameter :: Nceres=4
      real, parameter, dimension(4) ::
     1 CERES_PC_BNDS = (/2000.0,680.0,440.00,0.000/)
      real, parameter :: CERES_TAUMIN = 0.3

!  Table hclass for quickbeam
      logical :: RADAR_SIM_LOAD_scale_LUTs_flag   = .false.
      logical :: RADAR_SIM_UPDATE_scale_LUTs_flag = .false.

      integer,parameter :: N_HYDRO = 9
      integer :: HCLASS_TYPE(N_HYDRO),HCLASS_COL(N_HYDRO),
     1        HCLASS_PHASE(N_HYDRO),HCLASS_CP(N_HYDRO),
     2        HCLASS_DMIN(N_HYDRO),HCLASS_DMAX(N_HYDRO)
      real :: HCLASS_APM(N_HYDRO),HCLASS_BPM(N_HYDRO),
     1        HCLASS_RHO(N_HYDRO),HCLASS_P1(N_HYDRO),HCLASS_P2(N_HYDRO),
     2        HCLASS_P3(N_HYDRO)
      data HCLASS_TYPE/5,1,2,2,5,1,2,2,2/
      data HCLASS_COL/1,2,3,4,5,6,7,8,9/
      data HCLASS_PHASE/0,1,0,1,0,1,0,1,1/
      data HCLASS_CP/0,0,0,0,0,0,0,0,0/ ! This is not used in the version of Quickbeam included in COSP
      data HCLASS_DMIN/-1,-1,-1,-1,-1,-1,-1,-1,-1/
      data HCLASS_DMAX/-1,-1,-1,-1,-1,-1,-1,-1,-1/
      data HCLASS_APM/524,110.8,524,-1,524,110.8,524,-1,-1/
      data HCLASS_BPM/3,2.91,3,-1,3,2.91,3,-1,-1/
      data HCLASS_RHO/-1,-1,-1,100,-1,-1,-1,100,400/
      data HCLASS_P1/-1,-1,8000000.,3000000.,-1,-1,8000000.,3000000.,
     1               4000000./
      data HCLASS_P2/6,40,-1,-1,6,40,-1,-1,-1/
      data HCLASS_P3/0.3,2,-1,-1,0.3,2,-1,-1,-1/


    ! NOTES on HCLASS variables
    !
    ! TYPE - Set to
    ! 1 for modified gamma distribution,
    ! 2 for exponential distribution,
    ! 3 for power law distribution,
    ! 4 for monodisperse distribution,
    ! 5 for lognormal distribution.

    ! PHASE - Set to 0 for liquid, 1 for ice.

    ! DMIN - The minimum drop size for this class (micron), ignored for monodisperse.
    ! DMAX - The maximum drop size for this class (micron), ignored for monodisperse.
    ! Important note: The settings for DMIN and DMAX are
    ! ignored in the current version for all distributions except for power
    ! law. Except when the power law distribution is used, particle size
    ! is fixed to vary from zero to infinity, a restriction that is expected
    ! to be lifted in future versions. A placeholder must still be specified
    ! for each.

    ! Density of particles is given by apm*D^bpm or a fixed value rho. ONLY specify ONE of these two!!
    ! APM - The alpha_m coefficient in equation (1) (kg m**-beta_m )
    ! BPM - The beta_m coefficient in equation (1), see section 4.1.

    ! RHO - Hydrometeor density (kg m-3 ).

    ! P1, P2, P3 - are default distribution parameters that depend on the type
    ! of distribution (see quickmbeam documentation for more information)
    !
    ! Modified Gamma (must set P3 and one of P1 or P2)
    ! P1 - Set to the total particle number concentration Nt /rho_a (kg-1 ), where
    ! rho_a is the density of air in the radar volume.
    ! P2 - Set to the particle mean diameter D (micron).
    ! P3 - Set to the distribution width nu.
    !
    ! Exponetial (set one of)
    ! P1 - Set to a constant intercept parameter N0 (m-4).
    ! P2 - Set to a constant lambda (micron-1).
    !
    ! Power Law
    ! P1 - Set this to the value of a constant power law parameter br
    !
    ! Monodisperse
    ! P1 - Set to a constant diameter D0 (micron) = Re.
    !
    ! Log-normal (must set P3 and one of P1 or P2)
    ! P1 - Set to the total particle number concentration Nt /rho_a (kg-1 )
    ! P2 - Set to the geometric mean particle radius rg (micron).
    ! P3 - Set to the natural logarithm of the geometric standard deviation.
    !


      real,dimension(N_HYDRO) :: N_ax,N_bx,alpha_x,c_x,d_x,g_x,a_x,b_x,
     1                           gamma_1,gamma_2,gamma_3,gamma_4

    ! Microphysical settings for the precipitation flux to mixing ratio conversion
    !                LSL    LSI       LSR       LSS   CVL    CVI       CVR       CVS      LSG
      data N_ax/       -1.,   -1.,     8.e6,     3.e6,  -1.,   -1.,
     1             8.e6,     3.e6,     4.e6/
      data N_bx/       -1.,   -1.,      0.0,      0.0,  -1.,   -1.,
     1              0.0,      0.0,      0.0/
      data alpha_x/    -1.,   -1.,      0.0,      0.0,  -1.,   -1.,
     1              0.0,      0.0,      0.0/
      data c_x/        -1.,   -1.,    842.0,     4.84,  -1.,   -1.,
     1            842.0,     4.84,     94.5/
      data d_x/        -1.,   -1.,      0.8,     0.25,  -1.,   -1.,
     1              0.8,     0.25,      0.5/
      data g_x/        -1.,   -1.,      0.5,      0.5,  -1.,   -1.,
     1              0.5,      0.5,      0.5/
      data a_x/        -1.,   -1.,    524.0,    52.36,  -1.,   -1.,
     1            524.0,    52.36,   209.44/
      data b_x/        -1.,   -1.,      3.0,      3.0,  -1.,   -1.,
     1              3.0,      3.0,      3.0/
      data gamma_1/    -1.,   -1., 17.83725, 8.284701,  -1.,   -1.,
     1         17.83725, 8.284701, 11.63230/
      data gamma_2/    -1.,   -1.,      6.0,      6.0,  -1.,   -1.,
     1              6.0,      6.0,      6.0/
      data gamma_3/    -1.,   -1.,      2.0,      2.0,  -1.,   -1.,
     1              2.0,      2.0,      2.0/
      data gamma_4/    -1.,   -1.,      6.0,      6.0,  -1.,   -1.,
     1              6.0,      6.0,      6.0/

      END MODULE MOD_COSP_CONSTANTS

      module cosp_defs

! Module contains the namelist for COSP as well as several allocatable
! arrays that will be used to save COSP output as a function of
! parameters defined in namelist

      use mod_cosp_constants, only: DBZE_BINS,
     1                              SR_BINS,
     2                              PARASOL_NREFL,
     3                              Nceres,
     4                              MISR_N_CTH,
     5                              a_numModisTauBins,
     6                              a_numModisPressureBins,
     +                              a_numModisReffLiqBins,
     +                              a_numModisReffIceBins,
     7                              LIDAR_NTEMP

      implicit none

      !--- cosp_nl variables
      INTEGER :: ISCOSP = 4

      LOGICAL :: use_vgrid = .false.
      INTEGER :: nlr = 40
      LOGICAL :: csat_vgrid = .true.

      !--------------- Inputs related to radar simulations
      REAL    :: radar_freq = 94.0
      INTEGER :: surface_radar = 0
      INTEGER :: use_mie_tables = 0
      INTEGER :: use_gas_abs = 1
      INTEGER :: do_ray = 0
      INTEGER :: melt_lay = 0
      REAL    :: k2 = -1.0
      LOGICAL :: use_reff = .true.
      LOGICAL :: use_precipitation_fluxes = .false.

      !---------------- Inputs related to lidar simulations
      INTEGER :: Nprmts_max_hydro = 12
      INTEGER :: Naero = 1
      INTEGER :: Nprmts_max_aero = 1
      INTEGER :: lidar_ice_type = 0
      INTEGER :: OVERLAP = 3

      !---------------- Inputs related to ISCCP simulator
      INTEGER :: ISCCP_TOPHEIGHT = 1
      INTEGER :: ISCCP_TOPHEIGHT_DIRECTION = 1

      !---------------- Control which simulator to use and output
      !---------------- Turn simulator on or off
      LOGICAL :: Lradar_sim = .false.
      LOGICAL :: Llidar_sim = .false.
      LOGICAL :: Lisccp_sim = .true.
      LOGICAL :: Lmodis_sim = .false.
      LOGICAL :: Lmisr_sim = .false.
      LOGICAL :: Lrttov_sim = .false.
      LOGICAL :: Lceres_sim = .false.

      !--------------- CloudSat
      LOGICAL :: LcfadDbze94 = .false.
      LOGICAL :: Ldbze94 = .false.

      !-------------- CALIPSO
      LOGICAL :: Latb532 = .false.
      LOGICAL :: LcfadLidarsr532 = .false.
      LOGICAL :: Lclcalipso = .false.
      LOGICAL :: Lclhcalipso = .false.
      LOGICAL :: Lcllcalipso = .false.
      LOGICAL :: Lclmcalipso = .false.
      LOGICAL :: Lcltcalipso = .false.
      LOGICAL :: LparasolRefl = .false.

      !-------------- CALIPSO phase diagnostics (new)
      LOGICAL :: Lclcalipsoliq=.true.
      LOGICAL :: Lclcalipsoice=.true.
      LOGICAL :: Lclcalipsoun=.true.
      LOGICAL :: Lclcalipsotmp=.true.
      LOGICAL :: Lclcalipsotmpliq=.true.
      LOGICAL :: Lclcalipsotmpice=.true.
      LOGICAL :: Lclcalipsotmpun=.true.
      LOGICAL :: Lclhcalipsoliq=.true.
      LOGICAL :: Lcllcalipsoliq=.true.
      LOGICAL :: Lclmcalipsoliq=.true.
      LOGICAL :: Lcltcalipsoliq=.true.
      LOGICAL :: Lclhcalipsoice=.true.
      LOGICAL :: Lcllcalipsoice=.true.
      LOGICAL :: Lclmcalipsoice=.true.
      LOGICAL :: Lcltcalipsoice=.true.
      LOGICAL :: Lclhcalipsoun=.true.
      LOGICAL :: Lcllcalipsoun=.true.
      LOGICAL :: Lclmcalipsoun=.true.
      LOGICAL :: Lcltcalipsoun=.true.

      !-------------- ISCCP
      LOGICAL :: Lalbisccp = .true.
      LOGICAL :: Lboxptopisccp = .false.
      LOGICAL :: Lboxtauisccp = .false.
      LOGICAL :: Lpctisccp = .true.
      LOGICAL :: Lclisccp =  .true.
      LOGICAL :: Ltauisccp = .true.
      LOGICAL :: Lcltisccp = .true.
      LOGICAL :: Lmeantbisccp = .true.
      LOGICAL :: Lmeantbclrisccp = .true.

      !-------------- MISR
      LOGICAL :: LclMISR =.false.

      !-------------- lidar and radar
      LOGICAL :: Lclcalipso2 = .false.
      LOGICAL :: Lcltlidarradar = .false.

      !-------------- debugging
      LOGICAL :: Lfracout = .false.
      LOGICAL :: LlidarBetaMol532 = .false.

      !-------------- MODIS
      LOGICAL :: Lcltmodis = .false.
      LOGICAL :: Lclwmodis = .false.
      LOGICAL :: Lclimodis = .false.
      LOGICAL :: Lclhmodis = .false.
      LOGICAL :: Lclmmodis = .false.
      LOGICAL :: Lcllmodis = .false.
      LOGICAL :: Ltautmodis = .false.
      LOGICAL :: Ltauwmodis = .false.
      LOGICAL :: Ltauimodis = .false.
      LOGICAL :: Ltautlogmodis = .false.
      LOGICAL :: Ltauwlogmodis = .false.
      LOGICAL :: Ltauilogmodis = .false.
      LOGICAL :: Lreffclwmodis = .false.
      LOGICAL :: Lreffclimodis = .false.
      LOGICAL :: Lpctmodis = .false.
      LOGICAL :: Llwpmodis = .false.
      LOGICAL :: Liwpmodis = .false.
      LOGICAL :: Lclmodis = .false.
      LOGICAL :: Lcrimodis = .false.
      LOGICAL :: Lcrlmodis = .false.

      !-------------- MODIS input control (CCCma)
      LOGICAL :: Lsimplereffmodis = .false.
      LOGICAL :: Ltwotaumodis = .false.
      LOGICAL :: Llcdncmodis = .false.

      !-------------- RRTOV
      LOGICAL :: Ltbrttov = .false.

      !-------------- Related to sampling
      LOGICAL :: Linstant = .false.
      LOGICAL :: Lswath = .false.
      LOGICAL :: Llongitude = .false.
      LOGICAL :: Llatitude = .false.

! A few variables that could be variable but for almost all cases
! (especially in a GCM) should not need to be changed

      INTEGER, PARAMETER :: Npoints_it = 10000 ! Maximum number of gridboxes to process in
                                               ! one iteration
      INTEGER, PARAMETER :: LEV_COSP_MAX = 100 ! Maximum number of vertical levels
                                               ! for interpolation
      INTEGER, PARAMETER :: TEMP_COSP_MAX = 100 ! Maximum number of temperature bins
                                                ! for lidar phase calculations


! Define all of the possible allocatable arrays for COSP

! For use within GCM
      REAL, DIMENSION(:), ALLOCATABLE ::
     + albisccp,                              ! ISCCP cloud albedo
     + tauisccp,                              ! ISCCP cloud optical thickness
     + pctisccp,                              ! ISCCP cloud top pressure
     + cltisccp,                              ! ISCCP total cloud area
     + meantbisccp,                           ! ISCCP brightness temperature (effectively a debug variable)
     + meantbclrisccp,                        ! ISCCP brightness temperature for clear sky (effectively a debug variable)
     + clhcalipso,                            ! CALIPSO high cloud fraction
     + cllcalipso,                            ! CALIPSO low cloud fraction
     + clmcalipso,                            ! CALIPSO middle cloud fraction
     + cltcalipso,                            ! CALIPSO total cloud fraction
     + clhcalipsoliq,                         ! CALIPSO liquid high cloud fraction
     + cllcalipsoliq,                         ! CALIPSO liquid low cloud fraction
     + clmcalipsoliq,                         ! CALIPSO liquid middle cloud fraction
     + cltcalipsoliq,                         ! CALIPSO liquid total cloud fraction
     + clhcalipsoice,                         ! CALIPSO ice high cloud fraction
     + cllcalipsoice,                         ! CALIPSO ice low cloud fraction
     + clmcalipsoice,                         ! CALIPSO ice middle cloud fraction
     + cltcalipsoice,                         ! CALIPSO ice total cloud fraction
     + clhcalipsoun,                          ! CALIPSO phase undefined high cloud fraction
     + cllcalipsoun,                          ! CALIPSO phase undefined low cloud fraction
     + clmcalipsoun,                          ! CALIPSO phase undefined middle cloud fraction
     + cltcalipsoun,                          ! CALIPSO phase undefined total cloud fraction
     + cltlidarradar,                         ! Total cloud fraction using CALIPSO and CloudSat
     + MISR_cldarea,                          ! MISR total cloud area
     + MISR_mean_ztop,                        ! MISR cloud top height
     + MODIS_Cloud_Fraction_Total_Mean,       ! MODIS total cloud fraction
     + MODIS_Cloud_Fraction_Water_Mean,       ! MODIS water cloud fraction
     + MODIS_Cloud_Fraction_Ice_Mean,         ! MODIS ice cloud fraction
     + MODIS_Cloud_Fraction_High_Mean,        ! MODIS high cloud fraction
     + MODIS_Cloud_Fraction_Mid_Mean,         ! MODIS middle cloud fraction
     + MODIS_Cloud_Fraction_Low_Mean,         ! MODIS low cloud fraction
     + MODIS_Optical_Thickness_Total_Mean,    ! MODIS linear average total optical thickness
     + MODIS_Optical_Thickness_Water_Mean,    ! MODIS linear average water optical thickness
     + MODIS_Optical_Thickness_Ice_Mean,      ! MODIS linear average ice optical thickness
     + MODIS_Optical_Thickness_Total_LogMean, ! MODIS log average total optical thickness
     + MODIS_Optical_Thickness_Water_LogMean, ! MODIS log average water optical thickness
     + MODIS_Optical_Thickness_Ice_LogMean,   ! MODIS log average ice optical thickness
     + MODIS_Cloud_Particle_Size_Water_Mean,  ! MODIS water particle effective radius
     + MODIS_Cloud_Particle_Size_Ice_Mean,    ! MODIS ice particle effective radius
     + MODIS_Cloud_Top_Pressure_Total_Mean,   ! MODIS cloud top pressure
     + MODIS_Liquid_Water_Path_Mean,          ! MODIS in-cloud liquid water path
     + MODIS_Ice_Water_Path_Mean,             ! MODIS in-cloud ice water path
     + MODIS_Cloud_Fraction_Warm_Mean,        ! MODIS cloud fraction with cloud top temp > 273 K
     + MODIS_Liq_CDNC_Mean,                   ! MODIS liquid cloud droplet number concentration
     + MODIS_Liq_CDNC_GCM_Mean                ! MODIS liquid cloud droplet number concentration from GCM

      REAL, DIMENSION(:,:), ALLOCATABLE ::
     + parasol_refl,                                  ! PARASOL reflectances
     + clcalipso,                                     ! CALIPSO cloud fraction
     + clcalipsoliq,                                  ! CALIPSO liquid cloud fraction
     + clcalipsoice,                                  ! CALIPSO ice cloud fraction
     + clcalipsoun,                                   ! CALIPSO undefined phase cloud fraction
     + clcalipsotmp,                                  ! CALIPSO cloud temperature
     + clcalipsotmpliq,                               ! CALIPSO liquid cloud temperature
     + clcalipsotmpice,                               ! CALIPSO ice cloud temperature
     + clcalipsotmpun,                                ! CALIPSO undefined phase cloud temperature
     + clcalipso2,                                    ! Cloud fraction detected by CALIPSO but not CloudSat
     + beta_mol532,                                   ! Mean molecular backscatter from CALIPSO
     + cosp_height_mask,                              ! Mask of points above the surface (only important when
                                                      ! for vertically interpolated output)
     + dist_model_layertops,                          ! MISR cloud top height distribution
     + fq_MISR_TAU_v_CTH,                             ! MISR cloud top height-tau cloud occurrence histograms
     + MODIS_Optical_Thickness_vs_Cloud_Top_Pressure, ! MODIS cloud top pressure-tau occurrene histogram
     + MODIS_Optical_Thickness_vs_reffICE,            ! MODIS cloud tau versus ice particle size histogram
     + MODIS_Optical_Thickness_vs_reffLiq             ! MODIS cloud tau versus liquid particle size histogram

      REAL, DIMENSION(:,:,:), ALLOCATABLE ::
     + clisccp,         ! ISCCP pressure-tau cloud occurrence histograms
     + cfad_dbze94,      ! CloudSat radar reflectivity/height histograms
     + cfad_lidarsr532,  ! CALIPSO back scatter/height histograms
     + dbze94,           ! Radar reflectivity for each subcolumn (effectively a debug variable)
     + frac_out,         ! Cloud fraction from each subcolumn (effectively a debug variable)
     + atb532            ! Lidar reflectivity for each subcolumn (effectively a debug variable)

! Arrays to hold extra CERES diagnostic fields
      REAL, DIMENSION(:,:), ALLOCATABLE ::
     + ceres_cf,      ! CERES cloud fractions in pressure ranges
     + ceres_ctp,     ! CERES cloud top pressure in pressure ranges
     + ceres_tau,     ! CERES linear average of cloud tau in pressure ranges
     + ceres_lntau,   ! CERES linear average of ln(cloud tau) in pressure ranges
     + ceres_cnt,     ! CERES count of cloud occurence in layers
     + ceres_lwp,     ! Liquid water path for cloud exposed
     + ceres_iwp,     ! Ice water path for cloud exposed
     + ceres_cfl,     ! Fraction of cloud exposed with liquid in it
     + ceres_cfi,     ! Fraction of cloud exposed with ice in it
     + ceres_cntl,    ! CERES count of liquid cloud occurence in layers
     + ceres_cnti,    ! CERES count of ice cloud occurence in layers
     + ceres_rel,     ! CERES liquid cloud top effective radius
     + ceres_cdnc,    ! CERES liquid cloud droplet number concentration
     + ceres_clm,     ! Fraction of liquid for cloud microphysics
     + ceres_cntlm    ! Count for occurrence of diagnosed liquid cloud microphysics

! Arrays to hold extra CERES diagnostic fields sampled along a orbital "swath"
      REAL, DIMENSION(:,:), ALLOCATABLE ::
     + s_ceres_cf,      ! CERES cloud fractions in pressure ranges
     + s_ceres_ctp,     ! CERES cloud top pressure in pressure ranges
     + s_ceres_tau,     ! CERES linear average of cloud tau in pressure ranges
     + s_ceres_lntau,   ! CERES linear average of ln(cloud tau) in pressure ranges
     + s_ceres_cnt,     ! CERES count of cloud occurence in layers
     + s_ceres_lwp,     ! Liquid water path for cloud exposed
     + s_ceres_iwp,     ! Ice water path for cloud exposed
     + s_ceres_cfl,     ! Fraction of cloud exposed with liquid in it
     + s_ceres_cfi,     ! Fraction of cloud exposed with ice in it
     + s_ceres_cntl,    ! CERES count of liquid cloud occurence in layers
     + s_ceres_cnti,    ! CERES count of ice cloud occurence in layers
     + s_ceres_rel,     ! CERES liquid cloud top effective radius
     + s_ceres_cdnc,    ! CERES liquid cloud droplet number concentration
     + s_ceres_clm,     ! Fraction of liquid for cloud microphysics
     + s_ceres_cntlm    ! Count for occurrence of diagnosed liquid cloud microphysics

! For OpenMP

!$OMP THREADPRIVATE (albisccp)
!$OMP THREADPRIVATE (tauisccp)
!$OMP THREADPRIVATE (pctisccp)
!$OMP THREADPRIVATE (cltisccp)
!$OMP THREADPRIVATE (meantbisccp)
!$OMP THREADPRIVATE (meantbclrisccp)
!$OMP THREADPRIVATE (clhcalipso)
!$OMP THREADPRIVATE (cllcalipso)
!$OMP THREADPRIVATE (clmcalipso)
!$OMP THREADPRIVATE (cltcalipso)
!$OMP THREADPRIVATE (clhcalipsoliq)
!$OMP THREADPRIVATE (cllcalipsoliq)
!$OMP THREADPRIVATE (clmcalipsoliq)
!$OMP THREADPRIVATE (cltcalipsoliq)
!$OMP THREADPRIVATE (clhcalipsoice)
!$OMP THREADPRIVATE (cllcalipsoice)
!$OMP THREADPRIVATE (clmcalipsoice)
!$OMP THREADPRIVATE (cltcalipsoice)
!$OMP THREADPRIVATE (clhcalipsoun)
!$OMP THREADPRIVATE (cllcalipsoun)
!$OMP THREADPRIVATE (clmcalipsoun)
!$OMP THREADPRIVATE (cltcalipsoun)
!$OMP THREADPRIVATE (cltlidarradar)
!$OMP THREADPRIVATE (parasol_refl)
!$OMP THREADPRIVATE (clcalipso)
!$OMP THREADPRIVATE (clcalipsoliq)
!$OMP THREADPRIVATE (clcalipsoice)
!$OMP THREADPRIVATE (clcalipsoun)
!$OMP THREADPRIVATE (clcalipsotmp)
!$OMP THREADPRIVATE (clcalipsotmpliq)
!$OMP THREADPRIVATE (clcalipsotmpice)
!$OMP THREADPRIVATE (clcalipsotmpun)
!$OMP THREADPRIVATE (clcalipso2)
!$OMP THREADPRIVATE (beta_mol532)
!$OMP THREADPRIVATE (cosp_height_mask)
!$OMP THREADPRIVATE (clisccp)
!$OMP THREADPRIVATE (cfad_dbze94)
!$OMP THREADPRIVATE (cfad_lidarsr532)
!$OMP THREADPRIVATE (dbze94)
!$OMP THREADPRIVATE (frac_out)
!$OMP THREADPRIVATE (atb532)
!$OMP THREADPRIVATE (MISR_cldarea)
!$OMP THREADPRIVATE (MISR_mean_ztop)
!$OMP THREADPRIVATE (dist_model_layertops)
!$OMP THREADPRIVATE (fq_MISR_TAU_v_CTH)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Total_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Water_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Ice_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_High_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Mid_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Low_Mean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Total_Mean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Water_Mean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Ice_Mean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Total_LogMean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Water_LogMean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_Ice_LogMean)
!$OMP THREADPRIVATE (MODIS_Cloud_Particle_Size_Water_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Particle_Size_Ice_Mean)
!$OMP THREADPRIVATE (MODIS_Cloud_Top_Pressure_Total_Mean)
!$OMP THREADPRIVATE (MODIS_Liquid_Water_Path_Mean)
!$OMP THREADPRIVATE (MODIS_Ice_Water_Path_Mean)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_vs_Cloud_Top_Pressure)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_vs_reffICE)
!$OMP THREADPRIVATE (MODIS_Optical_Thickness_vs_reffLiq)
!$OMP THREADPRIVATE (MODIS_Cloud_Fraction_Warm_Mean)
!$OMP THREADPRIVATE (MODIS_Liq_CDNC_Mean)
!$OMP THREADPRIVATE (MODIS_Liq_CDNC_GCM_Mean)

!$OMP THREADPRIVATE (ceres_cf)
!$OMP THREADPRIVATE (ceres_ctp)
!$OMP THREADPRIVATE (ceres_tau)
!$OMP THREADPRIVATE (ceres_lntau)
!$OMP THREADPRIVATE (ceres_cnt)
!$OMP THREADPRIVATE (ceres_lwp)
!$OMP THREADPRIVATE (ceres_iwp)
!$OMP THREADPRIVATE (ceres_cfl)
!$OMP THREADPRIVATE (ceres_cfi)
!$OMP THREADPRIVATE (ceres_cntl)
!$OMP THREADPRIVATE (ceres_cnti)
!$OMP THREADPRIVATE (ceres_rel)
!$OMP THREADPRIVATE (ceres_cdnc)
!$OMP THREADPRIVATE (ceres_clm)
!$OMP THREADPRIVATE (ceres_cntlm)

!$OMP THREADPRIVATE (s_ceres_cf)
!$OMP THREADPRIVATE (s_ceres_ctp)
!$OMP THREADPRIVATE (s_ceres_tau)
!$OMP THREADPRIVATE (s_ceres_lntau)
!$OMP THREADPRIVATE (s_ceres_cnt)
!$OMP THREADPRIVATE (s_ceres_lwp)
!$OMP THREADPRIVATE (s_ceres_iwp)
!$OMP THREADPRIVATE (s_ceres_cfl)
!$OMP THREADPRIVATE (s_ceres_cfi)
!$OMP THREADPRIVATE (s_ceres_cntl)
!$OMP THREADPRIVATE (s_ceres_cnti)
!$OMP THREADPRIVATE (s_ceres_rel)
!$OMP THREADPRIVATE (s_ceres_cdnc)
!$OMP THREADPRIVATE (s_ceres_clm)
!$OMP THREADPRIVATE (s_ceres_cntlm)

! Some fields for output of instantaneous fields requested for CMIP5
      REAL, DIMENSION(:), ALLOCATABLE ::
     + i_clhcalipso,     ! CALIPSO high cloud fraction
     + i_cllcalipso,     ! CALIPSO low cloud fraction
     + i_clmcalipso,     ! CALIPSO middle cloud fraction
     + i_cltcalipso      ! CALIPSO total cloud fraction

      REAL, DIMENSION(:,:), ALLOCATABLE ::
     + i_parasol_refl,    ! PARASOL reflectances
     + i_clcalipso,       ! CALIPSO cloud fraction
     + i_clcalipso2       ! Cloud fraction detected by CALIPSO but not CloudSat

      REAL, DIMENSION(:,:,:), ALLOCATABLE ::
     + i_cfad_dbze94,     ! CloudSat radar reflectivity/height histograms
     + i_cfad_lidarsr532  ! CALIPSO back scatter/height histograms

!$OMP THREADPRIVATE (i_clhcalipso)
!$OMP THREADPRIVATE (i_cllcalipso)
!$OMP THREADPRIVATE (i_clmcalipso)
!$OMP THREADPRIVATE (i_cltcalipso)
!$OMP THREADPRIVATE (i_parasol_refl)
!$OMP THREADPRIVATE (i_clcalipso)
!$OMP THREADPRIVATE (i_clcalipso2)
!$OMP THREADPRIVATE (i_cfad_dbze94)
!$OMP THREADPRIVATE (i_cfad_lidarsr532)

! Some fields need to carry counts due to missing data
      REAL, DIMENSION(:), ALLOCATABLE ::
     + cnt_clhcalipso,     ! CALIPSO high cloud fraction
     + cnt_cllcalipso,     ! CALIPSO low cloud fraction
     + cnt_clmcalipso,     ! CALIPSO middle cloud fraction
     + cnt_cltcalipso,     ! CALIPSO total cloud fraction
     + cnt_clhcalipsoliq,  ! CALIPSO liquid high cloud fraction
     + cnt_cllcalipsoliq,  ! CALIPSO liquid low cloud fraction
     + cnt_clmcalipsoliq,  ! CALIPSO liquid middle cloud fraction
     + cnt_cltcalipsoliq,  ! CALIPSO liquid total cloud fraction
     + cnt_clhcalipsoice,  ! CALIPSO ice high cloud fraction
     + cnt_cllcalipsoice,  ! CALIPSO ice low cloud fraction
     + cnt_clmcalipsoice,  ! CALIPSO ice middle cloud fraction
     + cnt_cltcalipsoice,  ! CALIPSO ice total cloud fraction
     + cnt_clhcalipsoun,   ! CALIPSO phase undefined high cloud fraction
     + cnt_cllcalipsoun,   ! CALIPSO phase undefined low cloud fraction
     + cnt_clmcalipsoun,   ! CALIPSO phase undefined middle cloud fraction
     + cnt_cltcalipsoun,   ! CALIPSO phase undefined total cloud fraction
     + cnt_cltlidarradar,  ! Total cloud fraction using CALIPSO and CloudSat
     + sunl                ! Cloud number of points that are sunlit

      REAL, DIMENSION(:,:), ALLOCATABLE ::
     + cnt_parasol_refl,    ! PARASOL reflectances
     + cnt_clcalipso,       ! CALIPSO cloud fraction
     + cnt_clcalipsoliq,    ! CALIPSO liquid cloud fraction
     + cnt_clcalipsoice,    ! CALIPSO ice cloud fraction
     + cnt_clcalipsoun,     ! CALIPSO phase undefined cloud fraction
     + cnt_clcalipsotmp,    ! CALIPSO cloud temperature
     + cnt_clcalipsotmpliq, ! CALIPSO liquid cloud temperature
     + cnt_clcalipsotmpice, ! CALIPSO ice cloud temperature
     + cnt_clcalipsotmpun,  ! CALIPSO phase undefined cloud temperature
     + cnt_clcalipso2       ! Cloud fraction detected by CALIPSO but not CloudSat

!$OMP THREADPRIVATE (cnt_clhcalipso)
!$OMP THREADPRIVATE (cnt_cllcalipso)
!$OMP THREADPRIVATE (cnt_clmcalipso)
!$OMP THREADPRIVATE (cnt_cltcalipso)
!$OMP THREADPRIVATE (cnt_clhcalipsoliq)
!$OMP THREADPRIVATE (cnt_cllcalipsoliq)
!$OMP THREADPRIVATE (cnt_clmcalipsoliq)
!$OMP THREADPRIVATE (cnt_cltcalipsoliq)
!$OMP THREADPRIVATE (cnt_clhcalipsoice)
!$OMP THREADPRIVATE (cnt_cllcalipsoice)
!$OMP THREADPRIVATE (cnt_clmcalipsoice)
!$OMP THREADPRIVATE (cnt_cltcalipsoice)
!$OMP THREADPRIVATE (cnt_clhcalipsoun)
!$OMP THREADPRIVATE (cnt_cllcalipsoun)
!$OMP THREADPRIVATE (cnt_clmcalipsoun)
!$OMP THREADPRIVATE (cnt_cltcalipsoun)
!$OMP THREADPRIVATE (cnt_cltlidarradar)
!$OMP THREADPRIVATE (sunl)
!$OMP THREADPRIVATE (cnt_parasol_refl)
!$OMP THREADPRIVATE (cnt_clcalipso)
!$OMP THREADPRIVATE (cnt_clcalipsoliq)
!$OMP THREADPRIVATE (cnt_clcalipsoice)
!$OMP THREADPRIVATE (cnt_clcalipsoun)
!$OMP THREADPRIVATE (cnt_clcalipsotmp)
!$OMP THREADPRIVATE (cnt_clcalipsotmpliq)
!$OMP THREADPRIVATE (cnt_clcalipsotmpice)
!$OMP THREADPRIVATE (cnt_clcalipsotmpun)
!$OMP THREADPRIVATE (cnt_clcalipso2)

! For use with output
      REAL, DIMENSION(:), ALLOCATABLE, SAVE ::
     + o_albisccp,       ! ISCCP cloud albedo
     + o_tauisccp,       ! ISCCP cloud optical thickness
     + o_pctisccp,       ! ISCCP cloud top pressure
     + o_cltisccp,       ! ISCCP total cloud area
     + o_meantbisccp,    ! ISCCP brightness temperature (effectively a debug variable)
     + o_meantbclrisccp, ! ISCCP brightness temperature for clear sky (effectively a debug variable)
     + o_clhcalipso,     ! CALIPSO high cloud fraction
     + o_cllcalipso,     ! CALIPSO low cloud fraction
     + o_clmcalipso,     ! CALIPSO middle cloud fraction
     + o_cltcalipso,     ! CALIPSO total cloud fraction
     + o_clhcalipsoliq,  ! CALIPSO liquid high cloud fraction
     + o_cllcalipsoliq,  ! CALIPSO liquid low cloud fraction
     + o_clmcalipsoliq,  ! CALIPSO liquid middle cloud fraction
     + o_cltcalipsoliq,  ! CALIPSO liquid total cloud fraction
     + o_clhcalipsoice,  ! CALIPSO ice high cloud fraction
     + o_cllcalipsoice,  ! CALIPSO ice low cloud fraction
     + o_clmcalipsoice,  ! CALIPSO ice middle cloud fraction
     + o_cltcalipsoice,  ! CALIPSO ice total cloud fraction
     + o_clhcalipsoun,   ! CALIPSO phased undefined high cloud fraction
     + o_cllcalipsoun,   ! CALIPSO phased undefined low cloud fraction
     + o_clmcalipsoun,   ! CALIPSO phased undefined middle cloud fraction
     + o_cltcalipsoun,   ! CALIPSO phased undefined total cloud fraction
     + o_MISR_cldarea,   ! MISR total cloud area
     + o_MISR_mean_ztop, ! MISR cloud top height
     + o_cltlidarradar,   ! Total cloud fraction using CALIPSO and CloudSat
     + o_MODIS_Cloud_Fraction_Total_Mean,       ! MODIS total cloud fraction
     + o_MODIS_Cloud_Fraction_Water_Mean,       ! MODIS water cloud fraction
     + o_MODIS_Cloud_Fraction_Ice_Mean,         ! MODIS ice cloud fraction
     + o_MODIS_Cloud_Fraction_High_Mean,        ! MODIS high cloud fraction
     + o_MODIS_Cloud_Fraction_Mid_Mean,         ! MODIS middle cloud fraction
     + o_MODIS_Cloud_Fraction_Low_Mean,         ! MODIS low cloud fraction
     + o_MODIS_Optical_Thickness_Total_Mean,    ! MODIS linear average total optical thickness
     + o_MODIS_Optical_Thickness_Water_Mean,    ! MODIS linear average water optical thickness
     + o_MODIS_Optical_Thickness_Ice_Mean,      ! MODIS linear average ice optical thickness
     + o_MODIS_Optical_Thickness_Total_LogMean, ! MODIS log average total optical thickness
     + o_MODIS_Optical_Thickness_Water_LogMean, ! MODIS log average water optical thickness
     + o_MODIS_Optical_Thickness_Ice_LogMean,   ! MODIS log average ice optical thickness
     + o_MODIS_Cloud_Particle_Size_Water_Mean,  ! MODIS water particle effective radius
     + o_MODIS_Cloud_Particle_Size_Ice_Mean,    ! MODIS ice particle effective radius
     + o_MODIS_Cloud_Top_Pressure_Total_Mean,   ! MODIS cloud top pressure
     + o_MODIS_Liquid_Water_Path_Mean,          ! MODIS in-cloud liquid water path
     + o_MODIS_Ice_Water_Path_Mean,             ! MODIS in-cloud ice water path
     + o_MODIS_Cloud_Fraction_Warm_Mean,        ! MODIS cloud fraction with cloud top temp > 273 K
     + o_MODIS_Liq_CDNC_Mean,                   ! MODIS liquid cloud droplet number concentration
     + o_MODIS_Liq_CDNC_GCM_Mean                ! MODIS liquid cloud droplet number concentration from GCM

      REAL, DIMENSION(:,:), ALLOCATABLE, SAVE ::
     + o_parasol_refl,         ! PARASOL reflectances
     + o_clcalipso,            ! CALIPSO cloud fraction
     + o_clcalipsoliq,         ! CALIPSO liquid cloud fraction
     + o_clcalipsoice,         ! CALIPSO ice cloud fraction
     + o_clcalipsoun,          ! CALIPSO phase undefined cloud fraction
     + o_clcalipsotmp,         ! CALIPSO cloud temperature
     + o_clcalipsotmpliq,      ! CALIPSO liquid cloud temperature
     + o_clcalipsotmpice,      ! CALIPSO ice cloud temperature
     + o_clcalipsotmpun,       ! CALIPSO phase undefined cloud temperature
     + o_clcalipso2,           ! Cloud fraction detected by CALIPSO but not CloudSat
     + o_beta_mol532,          ! Mean molecular backscatter from CALIPSO
     + o_cosp_height_mask,     ! Mask of points above and below the surface
     + o_dist_model_layertops, ! MISR cloud top height distribution
     + o_fq_MISR_TAU_v_CTH,     ! MISR cloud top height-tau cloud occurrence histograms
     + o_MODIS_Optical_Thickness_vs_Cloud_Top_Pressure, ! MODIS cloud top pressure-tau occurrence histogram
     + o_MODIS_Optical_Thickness_vs_ReffICE, ! MODIS cloud tau-ice particle size histogram
     + o_MODIS_ Optical_Thickness_vs_ReffLIQ ! MODIS cloud tau-liquid particle size histogram

      REAL, DIMENSION(:,:,:), ALLOCATABLE, SAVE ::
     + o_clisccp,         ! ISCCP pressure-tau cloud occurrence histograms
     + o_cfad_dbze94,      ! CloudSat radar reflectivity/height histograms
     + o_cfad_lidarsr532,  ! CALIPSO back scatter/height histograms
     + o_dbze94,           ! Radar reflectivity for each subcolumn (effectively a debug variable)
     + o_frac_out,         ! Cloud fraction from each subcolumn (effectively a debug variable)
     + o_atb532            ! Lidar reflectivity for each subcolumn (effectively a debug variable)

! Some fields need to carry counts due to missing data
      REAL, DIMENSION(:), ALLOCATABLE, SAVE ::
     + ocnt_clhcalipso,     ! CALIPSO high cloud fraction
     + ocnt_cllcalipso,     ! CALIPSO low cloud fraction
     + ocnt_clmcalipso,     ! CALIPSO middle cloud fraction
     + ocnt_cltcalipso,     ! CALIPSO total cloud fraction
     + ocnt_clhcalipsoliq,  ! CALIPSO liquid high cloud fraction
     + ocnt_cllcalipsoliq,  ! CALIPSO liquid low cloud fraction
     + ocnt_clmcalipsoliq,  ! CALIPSO liquid middle cloud fraction
     + ocnt_cltcalipsoliq,  ! CALIPSO liquid total cloud fraction
     + ocnt_clhcalipsoice,  ! CALIPSO ice high cloud fraction
     + ocnt_cllcalipsoice,  ! CALIPSO ice low cloud fraction
     + ocnt_clmcalipsoice,  ! CALIPSO ice middle cloud fraction
     + ocnt_cltcalipsoice,  ! CALIPSO ice total cloud fraction
     + ocnt_clhcalipsoun,   ! CALIPSO phased undefined high cloud fraction
     + ocnt_cllcalipsoun,   ! CALIPSO phased undefined low cloud fraction
     + ocnt_clmcalipsoun,   ! CALIPSO phased undefined middle cloud fraction
     + ocnt_cltcalipsoun,   ! CALIPSO phased undefined total cloud fraction
     + ocnt_cltlidarradar,  ! Total cloud fraction using CALIPSO and CloudSat
     + o_sunl               ! Cloud number of points that are sunlit

      REAL, DIMENSION(:,:), ALLOCATABLE, SAVE ::
     + ocnt_parasol_refl,    ! PARASOL reflectances
     + ocnt_clcalipso,       ! CALIPSO cloud fraction
     + ocnt_clcalipsoliq,    ! CALIPSO liquid cloud fraction
     + ocnt_clcalipsoice,    ! CALIPSO ice cloud fraction
     + ocnt_clcalipsoun,     ! CALIPSO phase undefined cloud fraction
     + ocnt_clcalipsotmp,    ! CALIPSO cloud temperature
     + ocnt_clcalipsotmpliq, ! CALIPSO liquid cloud temperature
     + ocnt_clcalipsotmpice, ! CALIPSO ice cloud temperature
     + ocnt_clcalipsotmpun,  ! CALIPSO phase undefined cloud temperature
     + ocnt_clcalipso2       ! Cloud fraction detected by CALIPSO but not CloudSat

! Arrays to hold extra CERES diagnostic fields
      REAL, DIMENSION(:,:), ALLOCATABLE, SAVE ::
     + o_ceres_cf,    ! CERES cloud fractions in pressure ranges
     + o_ceres_ctp,   ! CERES cloud top pressure in pressure ranges
     + o_ceres_tau,   ! CERES linear average of cloud tau in pressure ranges
     + o_ceres_lntau, ! CERES linear average of ln(cloud tau) in pressure range
     + o_ceres_cnt,   ! CERES count of cloud occurence in layers
     + o_ceres_lwp,   ! Liquid water path for cloud exposed
     + o_ceres_iwp,   ! Ice water path for cloud exposed
     + o_ceres_cfl,   ! Fraction of cloud exposed with liquid in it
     + o_ceres_cfi,   ! Fraction of cloud exposed with ice in it
     + o_ceres_cntl,  ! CERES count of liquid cloud occurence in layers
     + o_ceres_cnti,  ! CERES count of ice cloud occurence in layers
     + o_ceres_rel,   ! CERES liquid cloud top effective radius
     + o_ceres_cdnc,  ! CERES liquid cloud droplet number concentration
     + o_ceres_clm,   ! Fraction of liquid for cloud microphysics
     + o_ceres_cntlm  ! Count for occurrence of diagnosed liquid cloud microphysics

! Some fields for output of instantaneous fields requested for CMIP5
      REAL, DIMENSION(:), ALLOCATABLE, SAVE ::
     + oi_clhcalipso,     ! CALIPSO high cloud fraction
     + oi_cllcalipso,     ! CALIPSO low cloud fraction
     + oi_clmcalipso,     ! CALIPSO middle cloud fraction
     + oi_cltcalipso      ! CALIPSO total cloud fraction

      REAL, DIMENSION(:,:), ALLOCATABLE, SAVE ::
     + oi_parasol_refl,    ! PARASOL reflectances
     + oi_clcalipso,       ! CALIPSO cloud fraction
     + oi_clcalipso2       ! Cloud fraction detected by CALIPSO but not CloudSat

      REAL, DIMENSION(:,:,:), ALLOCATABLE, SAVE ::
     + oi_cfad_dbze94,     ! CloudSat radar reflectivity/height histograms
     + oi_cfad_lidarsr532  ! CALIPSO back scatter/height histograms

! Some fields for output of fields sampled along a orbital "swath"
      REAL, DIMENSION(:,:), ALLOCATABLE, SAVE ::
     + os_ceres_cf,    ! CERES cloud fractions in pressure ranges
     + os_ceres_ctp,   ! CERES cloud top pressure in pressure ranges
     + os_ceres_tau,   ! CERES linear average of cloud tau in pressure ranges
     + os_ceres_lntau, ! CERES linear average of ln(cloud tau) in pressure range
     + os_ceres_cnt,   ! CERES count of cloud occurence in layers
     + os_ceres_lwp,   ! Liquid water path for cloud exposed
     + os_ceres_iwp,   ! Ice water path for cloud exposed
     + os_ceres_cfl,   ! Fraction of cloud exposed with liquid in it
     + os_ceres_cfi,   ! Fraction of cloud exposed with ice in it
     + os_ceres_cntl,  ! CERES count of liquid cloud occurence in layers
     + os_ceres_cnti,  ! CERES count of ice cloud occurence in layers
     + os_ceres_rel,   ! CERES liquid cloud top effective radius
     + os_ceres_cdnc,  ! CERES liquid cloud droplet number concentration
     + os_ceres_clm,   ! Fraction of liquid for cloud microphysics
     + os_ceres_cntlm  ! Count for occurrence of diagnosed liquid cloud microphysics

!--- namelist used to read in COSP_OUT parmsub parameters
      namelist /cosp_nl/
     + ISCOSP,
     + use_vgrid,
     + nlr,
     + csat_vgrid,
     + radar_freq,
     + surface_radar,
     + use_mie_tables,
     + use_gas_abs,
     + do_ray,
     + melt_lay,
     + k2,
     + use_reff,
     + use_precipitation_fluxes,
     + Nprmts_max_hydro,
     + Naero,
     + Nprmts_max_aero,
     + lidar_ice_type,
     + OVERLAP,
     + ISCCP_TOPHEIGHT,
     + ISCCP_TOPHEIGHT_DIRECTION,
     + Lradar_sim,
     + Llidar_sim,
     + Lisccp_sim,
     + Lmodis_sim,
     + Lmisr_sim,
     + Lrttov_sim,
     + Lceres_sim,
     + Lalbisccp,
     + Latb532,
     + Lboxptopisccp,
     + Lboxtauisccp,
     + LcfadDbze94,
     + LcfadLidarsr532,
     + Lclcalipso,
     + Lclhcalipso,
     + Lclisccp,
     + Lcllcalipso,
     + Lclmcalipso,
     + Lcltcalipso,
     + Lpctisccp,
     + Ldbze94,
     + Ltauisccp,
     + Lcltisccp,
     + Llongitude,
     + Llatitude,
     + LparasolRefl,
     + LclMISR,
     + Lmeantbisccp,
     + Lmeantbclrisccp,
     + Ltbrttov,
     + Lclcalipso2,
     + Lcltlidarradar,
     + Lfracout,
     + LlidarBetaMol532,
     + Lcltmodis,
     + Lclwmodis,
     + Lclimodis,
     + Lclhmodis,
     + Lclmmodis,
     + Lcllmodis,
     + Ltautmodis,
     + Ltauwmodis,
     + Ltauimodis,
     + Ltautlogmodis,
     + Ltauwlogmodis,
     + Ltauilogmodis,
     + Lreffclwmodis,
     + Lreffclimodis,
     + Lpctmodis,
     + Llwpmodis,
     + Liwpmodis,
     + Lclmodis,
     + Lcrimodis,
     + Lcrlmodis,
     + Lsimplereffmodis,
     + Ltwotaumodis,
     + Llcdncmodis,
     + Linstant,
     + Lswath,
     + Lclcalipsoliq,
     + Lclcalipsoice,
     + Lclcalipsoun,
     + Lclcalipsotmp,
     + Lclcalipsotmpliq,
     + Lclcalipsotmpice,
     + Lclcalipsotmpun,
     + Lclhcalipsoliq,
     + Lcllcalipsoliq,
     + Lclmcalipsoliq,
     + Lcltcalipsoliq,
     + Lclhcalipsoice,
     + Lcllcalipsoice,
     + Lclmcalipsoice,
     + Lcltcalipsoice,
     + Lclhcalipsoun,
     + Lcllcalipsoun,
     + Lclmcalipsoun,
     + Lcltcalipsoun

      CONTAINS

      SUBROUTINE CHECK_COSP_NAMELIST()

!-- Use the logic in the offline COSP simulator v1.1 to check and set
!-- namelist variables as needed, i.e., make sure not requesting
!-- output that will not be simulated in COSP

      if (.not.Lradar_sim) then
         LcfadDbze94    = .false.
         Lclcalipso2    = .false.
         Lcltlidarradar = .false. ! Needs radar & lidar
         Ldbze94        = .false.
         Lclcalipso2    = .false. ! Needs radar & lidar
      endif
      if (.not.Llidar_sim) then
         Latb532          = .false.
         LcfadLidarsr532  = .false.
         Lclcalipso2      = .false. ! Needs radar & lidar
         Lclcalipso       = .false.
         Lclhcalipso      = .false.
         Lcllcalipso      = .false.
         Lclmcalipso      = .false.
         Lcltcalipso      = .false.
         Lcltlidarradar   = .false.
         LparasolRefl     = .false.
         LlidarBetaMol532 = .false.
         Lcltlidarradar   = .false. ! Needs radar & lidar
         Lclcalipsoliq    = .false.
         Lclcalipsoice    = .false.
         Lclcalipsoun     = .false.
         Lclcalipsotmp    = .false.
         Lclcalipsotmpun  = .false.
         Lclcalipsotmpliq = .false.
         Lclcalipsotmpice = .false.
         Lclhcalipsoliq   = .false.
         Lcllcalipsoliq   = .false.
         Lclmcalipsoliq   = .false.
         Lcltcalipsoliq   = .false.
         Lclhcalipsoice   = .false.
         Lcllcalipsoice   = .false.
         Lclmcalipsoice   = .false.
         Lcltcalipsoice   = .false.
         Lclhcalipsoun    = .false.
         Lcllcalipsoun    = .false.
         Lclmcalipsoun    = .false.
         Lcltcalipsoun    = .false.
      endif
      if (.not.Lisccp_sim) then
         Lalbisccp       = .false.
         Lboxptopisccp   = .false.
         Lboxtauisccp    = .false.
         Lclisccp        = .false.
         Lpctisccp       = .false.
         Ltauisccp       = .false.
         Lcltisccp       = .false.
         Lmeantbisccp    = .false.
         Lmeantbclrisccp = .false.
      endif
      if (.not.Lmisr_sim) then
         LclMISR = .false.
      endif
      if (.not.Lrttov_sim) then
         Ltbrttov = .false.
      endif
      if ((.not.Lradar_sim).and.(.not.Llidar_sim).and.
     1    (.not.Lisccp_sim).and.(.not.Lmisr_sim)) then
      Lfracout = .false.
      endif

      if (.not.Lmodis_sim) then
         Lcltmodis=.false.
         Lclwmodis=.false.
         Lclimodis=.false.
         Lclhmodis=.false.
         Lclmmodis=.false.
         Lcllmodis=.false.
         Ltautmodis=.false.
         Ltauwmodis=.false.
         Ltauimodis=.false.
         Ltautlogmodis=.false.
         Ltauwlogmodis=.false.
         Ltauilogmodis=.false.
         Lreffclwmodis=.false.
         Lreffclimodis=.false.
         Lpctmodis=.false.
         Llwpmodis=.false.
         Liwpmodis=.false.
         Lclmodis=.false.
         Lcrimodis=.false.
         Lcrlmodis=.false.
         Lsimplereffmodis=.false.
         Ltwotaumodis=.false.
         Llcdncmodis=.false.
      endif
      if (Lmodis_sim .OR. Lceres_sim) Lisccp_sim = .true.

! Diagnostics that use both Radar and Lidar
      if (((Lclcalipso2).or.(Lcltlidarradar)).and.
     1    ((Lradar_sim).or.(Llidar_sim))) then
         Lclcalipso2    = .true.
         Lcltlidarradar = .true.
         Llidar_sim     = .true.
         Lradar_sim     = .true.
      endif
      RETURN
      END SUBROUTINE CHECK_COSP_NAMELIST

      SUBROUTINE ALLOCATE_COSP_INST_OUTPUT_ARRAYS(ONPTS,NLEV_GCM,NCOL)

! Subroutine to allocate instantaneous COSP related arrays based on namelist
! This subroutine just allocates the arrays used to output results
! to history files.  These fields are basically to just save some requested
! instantaneous fields for the CMIP5 data request.  Added to this
! deck since a template to do this might be of interest in the future.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 ONPTS,
     2 NLEV_GCM,
     3 NCOL

! PARAMETERS
      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF

! CALIPSO fields
      IF (Lclhcalipso) THEN
         ALLOCATE(oi_clhcalipso(ONPTS))
         oi_clhcalipso    = R_ZERO
      END IF

      IF (Lclmcalipso) THEN
         ALLOCATE(oi_clmcalipso(ONPTS))
         oi_clmcalipso    = R_ZERO
      END IF

      IF (Lcllcalipso) THEN
         ALLOCATE(oi_cllcalipso(ONPTS))
         oi_cllcalipso    = R_ZERO
      END IF

      IF (Lcltcalipso) THEN
         ALLOCATE(oi_cltcalipso(ONPTS))
         oi_cltcalipso    = R_ZERO
      END IF

      IF (Lclcalipso) THEN
         ALLOCATE(oi_clcalipso(ONPTS,NVERT_LEV))
         oi_clcalipso    = R_ZERO
      END IF

      IF (LcfadLidarsr532) THEN
         ALLOCATE(oi_cfad_lidarsr532(ONPTS,NVERT_LEV,SR_BINS))
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
            ALLOCATE(oi_cfad_dbze94(ONPTS,NVERT_LEV,DBZE_BINS))
            oi_cfad_dbze94 = R_ZERO
      END IF

! CloudSat+CALIPSO fields

      IF (Lclcalipso2) THEN
         ALLOCATE(oi_clcalipso2(ONPTS,NVERT_LEV))
         oi_clcalipso2    = R_ZERO
      END IF

! PARASOL
      IF (LparasolRefl) THEN
         ALLOCATE(oi_parasol_refl(ONPTS,PARASOL_NREFL))
         oi_parasol_refl    = R_ZERO
      END IF

      RETURN
      END SUBROUTINE ALLOCATE_COSP_INST_OUTPUT_ARRAYS


      SUBROUTINE ALLOCATE_COSP_OUTPUT_ARRAYS(ONPTS,NLEV_GCM,NCOL,
     1                                       NCERES,MISR_N_CTH,
     2                                       a_numModisTauBins,
     3                                       a_numModisPressureBins,
     4                                       a_numModisReffLiqBins,
     5                                       a_numModisReffIceBins)

! Subroutine to allocate COSP related arrays based on namelist
! This subroutine just allocates the arrays used to output results
! to history files.
! Note that need to make sure accumulating arrays are allocated in
! ALLOCATE_COSP_ACC_ARRAYS with proper sizes.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 ONPTS,
     2 NLEV_GCM,
     3 NCOL,
     4 NCERES,
     5 MISR_N_CTH,
     6 a_numModisTauBins,
     7 a_numModisPressureBins,
     8 a_numModisReffLiqBins,
     9 a_numModisReffIceBins

! PARAMETERS
      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV,
     + NBINS

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF

! ISCCP fields
      IF (Lalbisccp) THEN
         ALLOCATE(o_albisccp(ONPTS))
         o_albisccp = R_ZERO
      END IF

      IF (Ltauisccp) THEN
         ALLOCATE(o_tauisccp(ONPTS))
         o_tauisccp = R_ZERO
      END IF

      IF (Lpctisccp) THEN
         ALLOCATE(o_pctisccp(ONPTS))
         o_pctisccp = R_ZERO
      END IF

      IF (Lcltisccp) THEN
         ALLOCATE(o_cltisccp(ONPTS))
         o_cltisccp = R_ZERO
      END IF

      IF (Lmeantbisccp) THEN
         ALLOCATE(o_meantbisccp(ONPTS))
         o_meantbisccp = R_ZERO
      END IF

      IF (Lmeantbclrisccp) THEN
         ALLOCATE(o_meantbclrisccp(ONPTS))
         o_meantbclrisccp = R_ZERO
      END IF

      IF (Lclisccp) THEN
         ALLOCATE(o_clisccp(ONPTS,7,7))
         o_clisccp = R_ZERO
      END IF

      IF (Lfracout) THEN
         ALLOCATE(o_frac_out(ONPTS,NLEV_GCM,NCOL))
         o_frac_out = R_ZERO
      END IF

      IF (Lisccp_sim) THEN
         ALLOCATE(o_sunl(ONPTS))
         o_sunl = 0.0
      END IF

! CALIPSO fields
      IF (Lclhcalipso) THEN
         ALLOCATE(o_clhcalipso(ONPTS))
         ALLOCATE(ocnt_clhcalipso(ONPTS))
         o_clhcalipso    = R_ZERO
         ocnt_clhcalipso = R_ZERO
      END IF

      IF (Lclmcalipso) THEN
         ALLOCATE(o_clmcalipso(ONPTS))
         ALLOCATE(ocnt_clmcalipso(ONPTS))
         o_clmcalipso    = R_ZERO
         ocnt_clmcalipso = R_ZERO
      END IF

      IF (Lcllcalipso) THEN
         ALLOCATE(o_cllcalipso(ONPTS))
         ALLOCATE(ocnt_cllcalipso(ONPTS))
         o_cllcalipso    = R_ZERO
         ocnt_cllcalipso = R_ZERO
      END IF

      IF (Lcltcalipso) THEN
         ALLOCATE(o_cltcalipso(ONPTS))
         ALLOCATE(ocnt_cltcalipso(ONPTS))
         o_cltcalipso    = R_ZERO
         ocnt_cltcalipso = R_ZERO
      END IF

      IF (Lclhcalipsoliq) THEN
         ALLOCATE(o_clhcalipsoliq(ONPTS))
         ALLOCATE(ocnt_clhcalipsoliq(ONPTS))
         o_clhcalipsoliq    = R_ZERO
         ocnt_clhcalipsoliq = R_ZERO
      END IF

      IF (Lclmcalipsoliq) THEN
         ALLOCATE(o_clmcalipsoliq(ONPTS))
         ALLOCATE(ocnt_clmcalipsoliq(ONPTS))
         o_clmcalipsoliq    = R_ZERO
         ocnt_clmcalipsoliq = R_ZERO
      END IF

      IF (Lcllcalipsoliq) THEN
         ALLOCATE(o_cllcalipsoliq(ONPTS))
         ALLOCATE(ocnt_cllcalipsoliq(ONPTS))
         o_cllcalipsoliq    = R_ZERO
         ocnt_cllcalipsoliq = R_ZERO
      END IF

      IF (Lcltcalipsoliq) THEN
         ALLOCATE(o_cltcalipsoliq(ONPTS))
         ALLOCATE(ocnt_cltcalipsoliq(ONPTS))
         o_cltcalipsoliq    = R_ZERO
         ocnt_cltcalipsoliq = R_ZERO
      END IF

      IF (Lclhcalipsoice) THEN
         ALLOCATE(o_clhcalipsoice(ONPTS))
         ALLOCATE(ocnt_clhcalipsoice(ONPTS))
         o_clhcalipsoice    = R_ZERO
         ocnt_clhcalipsoice = R_ZERO
      END IF

      IF (Lclmcalipsoice) THEN
         ALLOCATE(o_clmcalipsoice(ONPTS))
         ALLOCATE(ocnt_clmcalipsoice(ONPTS))
         o_clmcalipsoice    = R_ZERO
         ocnt_clmcalipsoice = R_ZERO
      END IF

      IF (Lcllcalipsoice) THEN
         ALLOCATE(o_cllcalipsoice(ONPTS))
         ALLOCATE(ocnt_cllcalipsoice(ONPTS))
         o_cllcalipsoice    = R_ZERO
         ocnt_cllcalipsoice = R_ZERO
      END IF

      IF (Lcltcalipsoice) THEN
         ALLOCATE(o_cltcalipsoice(ONPTS))
         ALLOCATE(ocnt_cltcalipsoice(ONPTS))
         o_cltcalipsoice    = R_ZERO
         ocnt_cltcalipsoice = R_ZERO
      END IF

      IF (Lclhcalipsoun) THEN
         ALLOCATE(o_clhcalipsoun(ONPTS))
         ALLOCATE(ocnt_clhcalipsoun(ONPTS))
         o_clhcalipsoun    = R_ZERO
         ocnt_clhcalipsoun = R_ZERO
      END IF

      IF (Lclmcalipsoun) THEN
         ALLOCATE(o_clmcalipsoun(ONPTS))
         ALLOCATE(ocnt_clmcalipsoun(ONPTS))
         o_clmcalipsoun    = R_ZERO
         ocnt_clmcalipsoun = R_ZERO
      END IF

      IF (Lcllcalipsoun) THEN
         ALLOCATE(o_cllcalipsoun(ONPTS))
         ALLOCATE(ocnt_cllcalipsoun(ONPTS))
         o_cllcalipsoun    = R_ZERO
         ocnt_cllcalipsoun = R_ZERO
      END IF

      IF (Lcltcalipsoun) THEN
         ALLOCATE(o_cltcalipsoun(ONPTS))
         ALLOCATE(ocnt_cltcalipsoun(ONPTS))
         o_cltcalipsoun    = R_ZERO
         ocnt_cltcalipsoun = R_ZERO
      END IF

      IF (Lclcalipso) THEN
         ALLOCATE(o_clcalipso(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipso(ONPTS,NVERT_LEV))
         o_clcalipso    = R_ZERO
         ocnt_clcalipso = R_ZERO
      END IF

      IF (Lclcalipsoliq) THEN
         ALLOCATE(o_clcalipsoliq(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsoliq(ONPTS,NVERT_LEV))
         o_clcalipsoliq    = R_ZERO
         ocnt_clcalipsoliq = R_ZERO
      END IF

      IF (Lclcalipsoice) THEN
         ALLOCATE(o_clcalipsoice(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsoice(ONPTS,NVERT_LEV))
         o_clcalipsoice    = R_ZERO
         ocnt_clcalipsoice = R_ZERO
      END IF

      IF (Lclcalipsoun) THEN
         ALLOCATE(o_clcalipsoun(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsoun(ONPTS,NVERT_LEV))
         o_clcalipsoun    = R_ZERO
         ocnt_clcalipsoun = R_ZERO
      END IF

      IF (Lclcalipsotmp) THEN
         ALLOCATE(o_clcalipsotmp(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsotmp(ONPTS,NVERT_LEV))
         o_clcalipsotmp    = R_ZERO
         ocnt_clcalipsotmp = R_ZERO
      END IF

      IF (Lclcalipsotmpliq) THEN
         ALLOCATE(o_clcalipsotmpliq(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsotmpliq(ONPTS,NVERT_LEV))
         o_clcalipsotmpliq    = R_ZERO
         ocnt_clcalipsotmpliq = R_ZERO
      END IF

      IF (Lclcalipsotmpice) THEN
         ALLOCATE(o_clcalipsotmpice(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsotmpice(ONPTS,NVERT_LEV))
         o_clcalipsotmpice    = R_ZERO
         ocnt_clcalipsotmpice = R_ZERO
      END IF

      IF (Lclcalipsotmpun) THEN
         ALLOCATE(o_clcalipsotmpun(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipsotmpun(ONPTS,NVERT_LEV))
         o_clcalipsotmpun    = R_ZERO
         ocnt_clcalipsotmpun = R_ZERO
      END IF

      IF (LcfadLidarsr532) THEN
         ALLOCATE(o_cfad_lidarsr532(ONPTS,NVERT_LEV,SR_BINS))
         o_cfad_lidarsr532 = R_ZERO
      END IF

      IF (LlidarBetaMol532) THEN
         ALLOCATE(o_beta_mol532(ONPTS,NVERT_LEV))
         o_beta_mol532 = R_ZERO
      END IF

      IF (LcfadDbze94 .OR.LcfadLidarsr532) THEN
         ALLOCATE(o_cosp_height_mask(ONPTS,NVERT_LEV))
         o_cosp_height_mask = R_ZERO
      END IF

      IF (Latb532) THEN
         ALLOCATE(o_atb532(ONPTS,NLEV_GCM,NCOL))
         o_atb532 = R_ZERO
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
            ALLOCATE(o_cfad_dbze94(ONPTS,NVERT_LEV,DBZE_BINS))
            o_cfad_dbze94 = R_ZERO
      END IF

      IF (Ldbze94) THEN
         ALLOCATE(o_dbze94(ONPTS,NVERT_LEV,NCOL))
         o_dbze94 = R_ZERO
      END IF

! CloudSat+CALIPSO fields
      IF (Lcltlidarradar) THEN
         ALLOCATE(o_cltlidarradar(ONPTS))
         ALLOCATE(ocnt_cltlidarradar(ONPTS))
         o_cltlidarradar    = R_ZERO
         ocnt_cltlidarradar = R_ZERO
      END IF

      IF (Lclcalipso2) THEN
         ALLOCATE(o_clcalipso2(ONPTS,NVERT_LEV))
         ALLOCATE(ocnt_clcalipso2(ONPTS,NVERT_LEV))
         o_clcalipso2    = R_ZERO
         ocnt_clcalipso2 = R_ZERO
      END IF

! PARASOL
      IF (LparasolRefl) THEN
         ALLOCATE(o_parasol_refl(ONPTS,PARASOL_NREFL))
         ALLOCATE(ocnt_parasol_refl(ONPTS,PARASOL_NREFL))
         o_parasol_refl    = R_ZERO
         ocnt_parasol_refl = R_ZERO
      END IF

! CERES
      IF (Lceres_sim) THEN
         ALLOCATE(o_ceres_cf(ONPTS,NCERES))
         ALLOCATE(o_ceres_ctp(ONPTS,NCERES))
         ALLOCATE(o_ceres_tau(ONPTS,NCERES))
         ALLOCATE(o_ceres_lntau(ONPTS,NCERES))
         ALLOCATE(o_ceres_cnt(ONPTS,NCERES))
         ALLOCATE(o_ceres_lwp(ONPTS,NCERES))
         ALLOCATE(o_ceres_iwp(ONPTS,NCERES))
         ALLOCATE(o_ceres_cfl(ONPTS,NCERES))
         ALLOCATE(o_ceres_cfi(ONPTS,NCERES))
         ALLOCATE(o_ceres_cntl(ONPTS,NCERES))
         ALLOCATE(o_ceres_cnti(ONPTS,NCERES))
         ALLOCATE(o_ceres_rel(ONPTS,NCERES))
         ALLOCATE(o_ceres_cdnc(ONPTS,NCERES))
         ALLOCATE(o_ceres_clm(ONPTS,NCERES))
         ALLOCATE(o_ceres_cntlm(ONPTS,NCERES))

         o_ceres_cf    = R_ZERO
         o_ceres_ctp   = R_ZERO
         o_ceres_tau   = R_ZERO
         o_ceres_lntau = R_ZERO
         o_ceres_cnt   = R_ZERO
         o_ceres_lwp   = R_ZERO
         o_ceres_iwp   = R_ZERO
         o_ceres_cfl   = R_ZERO
         o_ceres_cfi   = R_ZERO
         o_ceres_cntl  = R_ZERO
         o_ceres_cnti  = R_ZERO
         o_ceres_rel   = R_ZERO
         o_ceres_cdnc  = R_ZERO
         o_ceres_clm   = R_ZERO
         o_ceres_cntlm = R_ZERO
      END IF

! MISR
      IF (LclMISR) THEN
         ALLOCATE(o_MISR_cldarea(ONPTS))
         ALLOCATE(o_MISR_mean_ztop(ONPTS))
         ALLOCATE(o_dist_model_layertops(ONPTS,MISR_N_CTH))
         ALLOCATE(o_fq_MISR_TAU_v_CTH(ONPTS,7*MISR_N_CTH))
         o_MISR_cldarea         = R_ZERO
         o_MISR_mean_ztop       = R_ZERO
         o_dist_model_layertops = R_ZERO
         o_fq_MISR_TAU_v_CTH    = R_ZERO
      END IF

! MODIS

      IF (Lcltmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Total_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_Total_Mean = R_ZERO
      END IF

      IF (Lclwmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Water_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_Water_Mean = R_ZERO
      END IF

      IF (Lclimodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Ice_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_Ice_Mean = R_ZERO
      END IF

      IF (Lclhmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_High_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_High_Mean = R_ZERO
      END IF

      IF (Lclmmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Mid_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_Mid_Mean = R_ZERO
      END IF

      IF (Lcllmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Low_Mean(ONPTS))
         o_MODIS_Cloud_Fraction_Low_Mean = R_ZERO
      ENDIF

      IF (Ltautmodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Total_Mean(ONPTS))
         o_MODIS_Optical_Thickness_Total_Mean = R_ZERO
      ENDIF

      IF (Ltauwmodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Water_Mean(ONPTS))
         o_MODIS_Optical_Thickness_Water_Mean = R_ZERO
      END IF

      IF (Ltauimodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Ice_Mean(ONPTS))
         o_MODIS_Optical_Thickness_Ice_Mean = R_ZERO
      END IF

      IF (Ltautlogmodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Total_LogMean(ONPTS))
         o_MODIS_Optical_Thickness_Total_LogMean = R_ZERO
      ENDIF

      IF (Ltauwlogmodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Water_LogMean(ONPTS))
         o_MODIS_Optical_Thickness_Water_LogMean = R_ZERO
      END IF

      IF (Ltauilogmodis) THEN
         ALLOCATE(o_MODIS_Optical_Thickness_Ice_LogMean(ONPTS))
         o_MODIS_Optical_Thickness_Ice_LogMean = R_ZERO
      END IF

      IF (Lreffclwmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Particle_Size_Water_Mean(ONPTS))
         o_MODIS_Cloud_Particle_Size_Water_Mean = R_ZERO
      END IF

      IF (Lreffclimodis) THEN
         ALLOCATE(o_MODIS_Cloud_Particle_Size_Ice_Mean(ONPTS))
         o_MODIS_Cloud_Particle_Size_Ice_Mean = R_ZERO
      END IF

      IF (Lpctmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Top_Pressure_Total_Mean(ONPTS))
         o_MODIS_Cloud_Top_Pressure_Total_Mean = R_ZERO
      END IF

      IF (Llwpmodis) THEN
         ALLOCATE(o_MODIS_Liquid_Water_Path_Mean(ONPTS))
         o_MODIS_Liquid_Water_Path_Mean = R_ZERO
      END IF

      IF (Liwpmodis) THEN
         ALLOCATE(o_MODIS_Ice_Water_Path_Mean(ONPTS))
         o_MODIS_Ice_Water_Path_Mean = R_ZERO
      END IF

      IF (Llcdncmodis) THEN
         ALLOCATE(o_MODIS_Cloud_Fraction_Warm_Mean(ONPTS))
         ALLOCATE(o_MODIS_Liq_CDNC_Mean(ONPTS))
         ALLOCATE(o_MODIS_Liq_CDNC_GCM_Mean(ONPTS))
	 o_MODIS_Cloud_Fraction_Warm_Mean = R_ZERO
         o_MODIS_Liq_CDNC_Mean            = R_ZERO
         o_MODIS_Liq_CDNC_GCM_Mean        = R_ZERO
      END IF

      IF (Lclmodis) THEN
         NBINS =  (a_numModisTauBins+1)*a_numModisPressureBins
         ALLOCATE(o_MODIS_Optical_Thickness_vs_Cloud_Top_Pressure(
     1                                                   ONPTS,NBINS))
         o_MODIS_Optical_Thickness_vs_Cloud_Top_Pressure = R_ZERO
      END IF

      IF (Lcrimodis) THEN
         NBINS = (a_numModisTauBins+1)*a_numModisReffIceBins
         ALLOCATE(o_MODIS_Optical_Thickness_vs_ReffICE(ONPTS,NBINS))
         o_MODIS_Optical_Thickness_vs_ReffICE = R_ZERO
      END IF

      IF (Lcrlmodis) THEN
         NBINS = (a_numModisTauBins+1)*a_numModisReffLiqBins
         ALLOCATE(o_MODIS_Optical_Thickness_vs_ReffLiq(ONPTS,NBINS))
         o_MODIS_Optical_Thickness_vs_ReffLiq = R_ZERO
      END IF

      RETURN
      END SUBROUTINE ALLOCATE_COSP_OUTPUT_ARRAYS


      SUBROUTINE ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS(ONPTS,NLEV_GCM,NCOL,
     1                                             NCERES)

! Subroutine to allocate COSP related arrays based on namelist
! This subroutine just allocates the arrays used to output results
! to history files that are sampled along a orbital "swath"
! Note that need to make sure accumulating arrays are allocated in
! ALLOCATE_COSP_SWATH_ACC_ARRAYS with proper sizes.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 ONPTS,
     2 NLEV_GCM,
     3 NCOL,
     4 NCERES

! PARAMETERS
      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV

!
! Print out some debugging information
!
!      WRITE(6,*) 'ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS'
!      WRITE(6,*) ONPTS,NLEV_GCM,NCOL,NCERES,Lisccp_sim,Lswath

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF
! CERES
      IF (Lceres_sim .AND. Lswath) THEN
         ALLOCATE(os_ceres_cf(ONPTS,NCERES))
         ALLOCATE(os_ceres_ctp(ONPTS,NCERES))
         ALLOCATE(os_ceres_tau(ONPTS,NCERES))
         ALLOCATE(os_ceres_lntau(ONPTS,NCERES))
         ALLOCATE(os_ceres_cnt(ONPTS,NCERES))
         ALLOCATE(os_ceres_lwp(ONPTS,NCERES))
         ALLOCATE(os_ceres_iwp(ONPTS,NCERES))
         ALLOCATE(os_ceres_cfl(ONPTS,NCERES))
         ALLOCATE(os_ceres_cfi(ONPTS,NCERES))
         ALLOCATE(os_ceres_cntl(ONPTS,NCERES))
         ALLOCATE(os_ceres_cnti(ONPTS,NCERES))
         ALLOCATE(os_ceres_rel(ONPTS,NCERES))
         ALLOCATE(os_ceres_cdnc(ONPTS,NCERES))
         ALLOCATE(os_ceres_clm(ONPTS,NCERES))
         ALLOCATE(os_ceres_cntlm(ONPTS,NCERES))

         os_ceres_cf    = R_ZERO
         os_ceres_ctp   = R_ZERO
         os_ceres_tau   = R_ZERO
         os_ceres_lntau = R_ZERO
         os_ceres_cnt   = R_ZERO
         os_ceres_lwp   = R_ZERO
         os_ceres_iwp   = R_ZERO
         os_ceres_cfl   = R_ZERO
         os_ceres_cfi   = R_ZERO
         os_ceres_cntl  = R_ZERO
         os_ceres_cnti  = R_ZERO
         os_ceres_rel   = R_ZERO
         os_ceres_cdnc  = R_ZERO
         os_ceres_clm   = R_ZERO
         os_ceres_cntlm = R_ZERO

!         WRITE(6,*) 'ALLOCATED ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS'
      END IF
!      WRITE(6,*) 'LEAVING ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS'

      RETURN
      END SUBROUTINE ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS

      SUBROUTINE ALLOCATE_COSP_SWATH_ACC_ARRAYS(NPTS,NLEV_GCM,NCOL,
     1                                          NCERES)

! Subroutine to allocate accumulating COSP arrays based on namelist.
! Note that the arrays defined here need to be consistent with those defined in
! ALLOCATE_COSP_OUTPUT_ARRAYS.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 NPTS,
     2 NLEV_GCM,
     3 NCOL,
     4 NCERES

! PARAMETERS

      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV

!
! Print out some debugging information
!
!      WRITE(6,*) 'ALLOCATE_COSP_SWATH_ACC_ARRAYS'
!      WRITE(6,*) NPTS,NLEV_GCM,NCOL,NCERES,Lisccp_sim,Lswath

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF


! CERES
      IF (Lceres_sim .AND. Lswath) THEN
         ALLOCATE(s_ceres_cf(NPTS,NCERES))
         ALLOCATE(s_ceres_ctp(NPTS,NCERES))
         ALLOCATE(s_ceres_tau(NPTS,NCERES))
         ALLOCATE(s_ceres_lntau(NPTS,NCERES))
         ALLOCATE(s_ceres_cnt(NPTS,NCERES))
         ALLOCATE(s_ceres_lwp(NPTS,NCERES))
         ALLOCATE(s_ceres_iwp(NPTS,NCERES))
         ALLOCATE(s_ceres_cfl(NPTS,NCERES))
         ALLOCATE(s_ceres_cfi(NPTS,NCERES))
         ALLOCATE(s_ceres_cntl(NPTS,NCERES))
         ALLOCATE(s_ceres_cnti(NPTS,NCERES))
         ALLOCATE(s_ceres_rel(NPTS,NCERES))
         ALLOCATE(s_ceres_cdnc(NPTS,NCERES))
         ALLOCATE(s_ceres_clm(NPTS,NCERES))
         ALLOCATE(s_ceres_cntlm(NPTS,NCERES))

         s_ceres_cf    = R_ZERO
         s_ceres_ctp   = R_ZERO
         s_ceres_tau   = R_ZERO
         s_ceres_lntau = R_ZERO
         s_ceres_cnt   = R_ZERO
         s_ceres_lwp   = R_ZERO
         s_ceres_iwp   = R_ZERO
         s_ceres_cfl   = R_ZERO
         s_ceres_cfi   = R_ZERO
         s_ceres_cntl  = R_ZERO
         s_ceres_cnti  = R_ZERO
         s_ceres_rel   = R_ZERO
         s_ceres_cdnc  = R_ZERO
         s_ceres_clm   = R_ZERO
         s_ceres_cntlm = R_ZERO

!         WRITE(6,*) 'ALLOCATED ALLOCATE_COSP_SWATH_ACC_ARRAYS'
      END IF
!      WRITE(6,*) 'LEAVING ALLOCATE_COSP_SWATH_ACC_ARRAYS'
      RETURN

      END SUBROUTINE ALLOCATE_COSP_SWATH_ACC_ARRAYS

      SUBROUTINE DEALLOCATE_COSP_SWATH_ACC_ARRAYS()

! Subroutine to deallocate accumulating COSP arrays based on namelist.
! Note that arrays being deallocated needs to be consistent with those in
! ALLOCATE_COSP_SWATH_ACC_ARRAYS

      IMPLICIT NONE


! CERES

      IF (Lceres_sim .AND. Lswath) THEN
         DEALLOCATE(s_ceres_cf)
         DEALLOCATE(s_ceres_ctp)
         DEALLOCATE(s_ceres_tau)
         DEALLOCATE(s_ceres_lntau)
         DEALLOCATE(s_ceres_cnt)
         DEALLOCATE(s_ceres_lwp)
         DEALLOCATE(s_ceres_iwp)
         DEALLOCATE(s_ceres_cfl)
         DEALLOCATE(s_ceres_cfi)
         DEALLOCATE(s_ceres_cntl)
         DEALLOCATE(s_ceres_cnti)
         DEALLOCATE(s_ceres_rel)
         DEALLOCATE(s_ceres_cdnc)
         DEALLOCATE(s_ceres_clm)
         DEALLOCATE(s_ceres_cntlm)
      END IF

      RETURN
      END SUBROUTINE DEALLOCATE_COSP_SWATH_ACC_ARRAYS

      SUBROUTINE ALLOCATE_COSP_ACC_ARRAYS(NPTS,NLEV_GCM,NCOL,
     1                                    NCERES,MISR_N_CTH,
     2                                    a_numModisTauBins,
     3                                    a_numModisPressureBins,
     4                                    a_numModisReffLiqBins,
     5                                    a_numModisReffIceBins)

! Subroutine to allocate accumulating COSP arrays based on namelist.
! Note that the arrays defined here need to be consistent with those defined in
! ALLOCATE_COSP_OUTPUT_ARRAYS.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 NPTS,
     2 NLEV_GCM,
     3 NCOL,
     4 NCERES,
     5 MISR_N_CTH,
     6 a_numModisTauBins,
     7 a_numModisPressureBins,
     8 a_numModisReffLiqBins,
     9 a_numModisReffIceBins

! PARAMETERS

      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV,
     + NBINS

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF

! ISCCP fields

      IF (Lalbisccp) THEN
         ALLOCATE(albisccp(NPTS))
         albisccp   = R_ZERO
      END IF

      IF (Ltauisccp) THEN
         ALLOCATE(tauisccp(NPTS))
         tauisccp   = R_ZERO
      END IF

      IF (Lpctisccp) THEN
         ALLOCATE(pctisccp(NPTS))
         pctisccp   = R_ZERO
      END IF

      IF (Lcltisccp) THEN
         ALLOCATE(cltisccp(NPTS))
         cltisccp   = R_ZERO
      END IF

      IF (Lmeantbisccp) THEN
         ALLOCATE(meantbisccp(NPTS))
         meantbisccp   = R_ZERO
      END IF

      IF (Lmeantbclrisccp) THEN
         ALLOCATE(meantbclrisccp(NPTS))
         meantbclrisccp   = R_ZERO
      END IF

      IF (Lclisccp) THEN
         ALLOCATE(clisccp(NPTS,7,7))
         clisccp   = R_ZERO
      END IF

      IF (Lfracout) THEN
         ALLOCATE(frac_out(NPTS,NLEV_GCM,NCOL))
         frac_out   = R_ZERO
      END IF

      IF (Lisccp_sim) THEN
         ALLOCATE(sunl(NPTS))
         sunl = R_ZERO
      END IF

! CALIPSO fields
      IF (Lclhcalipso) THEN
         ALLOCATE(clhcalipso(NPTS))
         ALLOCATE(cnt_clhcalipso(NPTS))
         clhcalipso      = R_ZERO
         cnt_clhcalipso  = R_ZERO
      END IF

      IF (Lclmcalipso) THEN
         ALLOCATE(clmcalipso(NPTS))
         ALLOCATE(cnt_clmcalipso(NPTS))
         clmcalipso      = R_ZERO
         cnt_clmcalipso  = R_ZERO
      END IF

      IF (Lcllcalipso) THEN
         ALLOCATE(cllcalipso(NPTS))
         ALLOCATE(cnt_cllcalipso(NPTS))
         cllcalipso      = R_ZERO
         cnt_cllcalipso  = R_ZERO
      END IF

      IF (Lcltcalipso) THEN
         ALLOCATE(cltcalipso(NPTS))
         ALLOCATE(cnt_cltcalipso(NPTS))
         cltcalipso      = R_ZERO
         cnt_cltcalipso  = R_ZERO
      END IF

      IF (Lclhcalipsoliq) THEN
         ALLOCATE(clhcalipsoliq(NPTS))
         ALLOCATE(cnt_clhcalipsoliq(NPTS))
         clhcalipsoliq      = R_ZERO
         cnt_clhcalipsoliq  = R_ZERO
      END IF

      IF (Lclmcalipsoliq) THEN
         ALLOCATE(clmcalipsoliq(NPTS))
         ALLOCATE(cnt_clmcalipsoliq(NPTS))
         clmcalipsoliq      = R_ZERO
         cnt_clmcalipsoliq  = R_ZERO
      END IF

      IF (Lcllcalipsoliq) THEN
         ALLOCATE(cllcalipsoliq(NPTS))
         ALLOCATE(cnt_cllcalipsoliq(NPTS))
         cllcalipsoliq      = R_ZERO
         cnt_cllcalipsoliq  = R_ZERO
      END IF

      IF (Lcltcalipsoliq) THEN
         ALLOCATE(cltcalipsoliq(NPTS))
         ALLOCATE(cnt_cltcalipsoliq(NPTS))
         cltcalipsoliq      = R_ZERO
         cnt_cltcalipsoliq  = R_ZERO
      END IF

      IF (Lclhcalipsoice) THEN
         ALLOCATE(clhcalipsoice(NPTS))
         ALLOCATE(cnt_clhcalipsoice(NPTS))
         clhcalipsoice      = R_ZERO
         cnt_clhcalipsoice  = R_ZERO
      END IF

      IF (Lclmcalipsoice) THEN
         ALLOCATE(clmcalipsoice(NPTS))
         ALLOCATE(cnt_clmcalipsoice(NPTS))
         clmcalipsoice      = R_ZERO
         cnt_clmcalipsoice  = R_ZERO
      END IF

      IF (Lcllcalipsoice) THEN
         ALLOCATE(cllcalipsoice(NPTS))
         ALLOCATE(cnt_cllcalipsoice(NPTS))
         cllcalipsoice      = R_ZERO
         cnt_cllcalipsoice  = R_ZERO
      END IF

      IF (Lcltcalipsoice) THEN
         ALLOCATE(cltcalipsoice(NPTS))
         ALLOCATE(cnt_cltcalipsoice(NPTS))
         cltcalipsoice      = R_ZERO
         cnt_cltcalipsoice  = R_ZERO
      END IF

      IF (Lclhcalipsoun) THEN
         ALLOCATE(clhcalipsoun(NPTS))
         ALLOCATE(cnt_clhcalipsoun(NPTS))
         clhcalipsoun      = R_ZERO
         cnt_clhcalipsoun  = R_ZERO
      END IF

      IF (Lclmcalipsoun) THEN
         ALLOCATE(clmcalipsoun(NPTS))
         ALLOCATE(cnt_clmcalipsoun(NPTS))
         clmcalipsoun      = R_ZERO
         cnt_clmcalipsoun  = R_ZERO
      END IF

      IF (Lcllcalipsoun) THEN
         ALLOCATE(cllcalipsoun(NPTS))
         ALLOCATE(cnt_cllcalipsoun(NPTS))
         cllcalipsoun      = R_ZERO
         cnt_cllcalipsoun  = R_ZERO
      END IF

      IF (Lcltcalipsoun) THEN
         ALLOCATE(cltcalipsoun(NPTS))
         ALLOCATE(cnt_cltcalipsoun(NPTS))
         cltcalipsoun      = R_ZERO
         cnt_cltcalipsoun  = R_ZERO
      END IF

      IF (Lclcalipso) THEN
         ALLOCATE(clcalipso(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipso(NPTS,NVERT_LEV))

         clcalipso      = R_ZERO
         cnt_clcalipso  = R_ZERO
      END IF

      IF (Lclcalipsoliq) THEN
         ALLOCATE(clcalipsoliq(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsoliq(NPTS,NVERT_LEV))

         clcalipsoliq      = R_ZERO
         cnt_clcalipsoliq  = R_ZERO
      END IF

      IF (Lclcalipsoice) THEN
         ALLOCATE(clcalipsoice(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsoice(NPTS,NVERT_LEV))

         clcalipsoice      = R_ZERO
         cnt_clcalipsoice  = R_ZERO
      END IF

      IF (Lclcalipsoun) THEN
         ALLOCATE(clcalipsoun(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsoun(NPTS,NVERT_LEV))

         clcalipsoun      = R_ZERO
         cnt_clcalipsoun  = R_ZERO
      END IF

      IF (Lclcalipsotmp) THEN
         ALLOCATE(clcalipsotmp(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsotmp(NPTS,NVERT_LEV))

         clcalipsotmp      = R_ZERO
         cnt_clcalipsotmp  = R_ZERO
      END IF

      IF (Lclcalipsotmpliq) THEN
         ALLOCATE(clcalipsotmpliq(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsotmpliq(NPTS,NVERT_LEV))

         clcalipsotmpliq      = R_ZERO
         cnt_clcalipsotmpliq  = R_ZERO
      END IF

      IF (Lclcalipsotmpice) THEN
         ALLOCATE(clcalipsotmpice(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsotmpice(NPTS,NVERT_LEV))

         clcalipsotmpice      = R_ZERO
         cnt_clcalipsotmpice  = R_ZERO
      END IF

      IF (Lclcalipsotmpun) THEN
         ALLOCATE(clcalipsotmpun(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipsotmpun(NPTS,NVERT_LEV))

         clcalipsotmpun      = R_ZERO
         cnt_clcalipsotmpun  = R_ZERO
      END IF

      IF (LcfadLidarsr532) THEN
         ALLOCATE(cfad_lidarsr532(NPTS,NVERT_LEV,SR_BINS))
         cfad_lidarsr532   = R_ZERO
      END IF

      IF (LlidarBetaMol532) THEN
         ALLOCATE(beta_mol532(NPTS,NVERT_LEV))
         beta_mol532   = R_ZERO
      END IF

      IF (LcfadDbze94 .OR.LcfadLidarsr532 ) THEN
         ALLOCATE(cosp_height_mask(NPTS,NVERT_LEV))
         cosp_height_mask = R_ZERO
      END IF

      IF (Latb532) THEN
         ALLOCATE(atb532(NPTS,NLEV_GCM,NCOL))
         atb532   = R_ZERO
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
         ALLOCATE(cfad_dbze94(NPTS,NVERT_LEV,DBZE_BINS))
         cfad_dbze94   = R_ZERO
      END IF

      IF (Ldbze94) THEN
         ALLOCATE(dbze94(NPTS,NVERT_LEV,NCOL))
         dbze94   = R_ZERO
      END IF

! CloudSat+CALIPSO fields
      IF (Lcltlidarradar) THEN
         ALLOCATE(cltlidarradar(NPTS))
         ALLOCATE(cnt_cltlidarradar(NPTS))
         cltlidarradar      = R_ZERO
         cnt_cltlidarradar  = R_ZERO
      END IF

      IF (Lclcalipso2) THEN
         ALLOCATE(clcalipso2(NPTS,NVERT_LEV))
         ALLOCATE(cnt_clcalipso2(NPTS,NVERT_LEV))
         clcalipso2      = R_ZERO
         cnt_clcalipso2  = R_ZERO
      END IF

! PARASOL
      IF (LparasolRefl) THEN
         ALLOCATE(parasol_refl(NPTS,PARASOL_NREFL))
         ALLOCATE(cnt_parasol_refl(NPTS,PARASOL_NREFL))
         parasol_refl      = R_ZERO
         cnt_parasol_refl  = R_ZERO
      END IF

! CERES
      IF (Lceres_sim) THEN
         ALLOCATE(ceres_cf(NPTS,NCERES))
         ALLOCATE(ceres_ctp(NPTS,NCERES))
         ALLOCATE(ceres_tau(NPTS,NCERES))
         ALLOCATE(ceres_lntau(NPTS,NCERES))
         ALLOCATE(ceres_cnt(NPTS,NCERES))
         ALLOCATE(ceres_lwp(NPTS,NCERES))
         ALLOCATE(ceres_iwp(NPTS,NCERES))
         ALLOCATE(ceres_cfl(NPTS,NCERES))
         ALLOCATE(ceres_cfi(NPTS,NCERES))
         ALLOCATE(ceres_cntl(NPTS,NCERES))
         ALLOCATE(ceres_cnti(NPTS,NCERES))
         ALLOCATE(ceres_rel(NPTS,NCERES))
         ALLOCATE(ceres_cdnc(NPTS,NCERES))
         ALLOCATE(ceres_clm(NPTS,NCERES))
         ALLOCATE(ceres_cntlm(NPTS,NCERES))

         ceres_cf    = R_ZERO
         ceres_ctp   = R_ZERO
         ceres_tau   = R_ZERO
         ceres_lntau = R_ZERO
         ceres_cnt   = R_ZERO
         ceres_lwp   = R_ZERO
         ceres_iwp   = R_ZERO
         ceres_cfl   = R_ZERO
         ceres_cfi   = R_ZERO
         ceres_cntl  = R_ZERO
         ceres_cnti  = R_ZERO
         ceres_rel   = R_ZERO
         ceres_cdnc  = R_ZERO
         ceres_clm   = R_ZERO
         ceres_cntlm = R_ZERO
      END IF

! MISR
      IF (LclMISR) THEN
         ALLOCATE(MISR_cldarea(NPTS))
         ALLOCATE(MISR_mean_ztop(NPTS))
         ALLOCATE(dist_model_layertops(NPTS,MISR_N_CTH))
         ALLOCATE(fq_MISR_TAU_v_CTH(NPTS,7*MISR_N_CTH))
         MISR_cldarea         = R_ZERO
         MISR_mean_ztop       = R_ZERO
         dist_model_layertops = R_ZERO
         fq_MISR_TAU_v_CTH    = R_ZERO
      END IF

! MODIS

      IF (Lcltmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Total_Mean(NPTS))
         MODIS_Cloud_Fraction_Total_Mean = R_ZERO
      END IF

      IF (Lclwmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Water_Mean(NPTS))
         MODIS_Cloud_Fraction_Water_Mean = R_ZERO
      END IF

      IF (Lclimodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Ice_Mean(NPTS))
         MODIS_Cloud_Fraction_Ice_Mean = R_ZERO
      END IF

      IF (Lclhmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_High_Mean(NPTS))
         MODIS_Cloud_Fraction_High_Mean = R_ZERO
      END IF

      IF (Lclmmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Mid_Mean(NPTS))
         MODIS_Cloud_Fraction_Mid_Mean = R_ZERO
      END IF

      IF (Lcllmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Low_Mean(NPTS))
         MODIS_Cloud_Fraction_Low_Mean = R_ZERO
      ENDIF

      IF (Ltautmodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Total_Mean(NPTS))
         MODIS_Optical_Thickness_Total_Mean = R_ZERO
      ENDIF

      IF (Ltauwmodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Water_Mean(NPTS))
         MODIS_Optical_Thickness_Water_Mean = R_ZERO
      END IF

      IF (Ltauimodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Ice_Mean(NPTS))
         MODIS_Optical_Thickness_Ice_Mean = R_ZERO
      END IF

      IF (Ltautlogmodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Total_LogMean(NPTS))
         MODIS_Optical_Thickness_Total_LogMean = R_ZERO
      ENDIF

      IF (Ltauwlogmodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Water_LogMean(NPTS))
         MODIS_Optical_Thickness_Water_LogMean = R_ZERO
      END IF

      IF (Ltauilogmodis) THEN
         ALLOCATE(MODIS_Optical_Thickness_Ice_LogMean(NPTS))
         MODIS_Optical_Thickness_Ice_LogMean = R_ZERO
      END IF

      IF (Lreffclwmodis) THEN
         ALLOCATE(MODIS_Cloud_Particle_Size_Water_Mean(NPTS))
         MODIS_Cloud_Particle_Size_Water_Mean = R_ZERO
      END IF

      IF (Lreffclimodis) THEN
         ALLOCATE(MODIS_Cloud_Particle_Size_Ice_Mean(NPTS))
         MODIS_Cloud_Particle_Size_Ice_Mean = R_ZERO
      END IF

      IF (Lpctmodis) THEN
         ALLOCATE(MODIS_Cloud_Top_Pressure_Total_Mean(NPTS))
         MODIS_Cloud_Top_Pressure_Total_Mean = R_ZERO
      END IF

      IF (Llwpmodis) THEN
         ALLOCATE(MODIS_Liquid_Water_Path_Mean(NPTS))
         MODIS_Liquid_Water_Path_Mean = R_ZERO
      END IF

      IF (Liwpmodis) THEN
         ALLOCATE(MODIS_Ice_Water_Path_Mean(NPTS))
         MODIS_Ice_Water_Path_Mean = R_ZERO
      END IF

      IF (Llcdncmodis) THEN
         ALLOCATE(MODIS_Cloud_Fraction_Warm_Mean(NPTS))
         ALLOCATE(MODIS_Liq_CDNC_Mean(NPTS))
         ALLOCATE(MODIS_Liq_CDNC_GCM_Mean(NPTS))
	 MODIS_Cloud_Fraction_Warm_Mean = R_ZERO
         MODIS_Liq_CDNC_Mean            = R_ZERO
         MODIS_Liq_CDNC_GCM_Mean        = R_ZERO
      END IF

      IF (Lclmodis) THEN
         NBINS =  (a_numModisTauBins+1)*a_numModisPressureBins
         ALLOCATE(MODIS_Optical_Thickness_vs_Cloud_Top_Pressure(
     1                                                   NPTS,NBINS))
         MODIS_Optical_Thickness_vs_Cloud_Top_Pressure = R_ZERO
      END IF

      IF (Lcrimodis) THEN
         NBINS = (a_numModisTauBins+1)*a_numModisReffIceBins
         ALLOCATE(MODIS_Optical_Thickness_vs_ReffICE(NPTS,NBINS))
         MODIS_Optical_Thickness_vs_ReffICE = R_ZERO
      END IF

      IF (Lcrlmodis) THEN
         NBINS = (a_numModisTauBins+1)*a_numModisReffLiqBins
         ALLOCATE(MODIS_Optical_Thickness_vs_ReffLiq(NPTS,NBINS))
         MODIS_Optical_Thickness_vs_ReffLiq = R_ZERO
      END IF

      RETURN
      END SUBROUTINE ALLOCATE_COSP_ACC_ARRAYS


      SUBROUTINE DEALLOCATE_COSP_ACC_ARRAYS()

! Subroutine to deallocate accumulating COSP arrays based on namelist.
! Note that arrays being deallocated needs to be consistent with those in
! ALLOCATE_COSP_ACC_ARRAYS

      IMPLICIT NONE

! ISCCP fields
      IF (Lalbisccp) THEN
         DEALLOCATE(albisccp)
      END IF

      IF (Ltauisccp) THEN
         DEALLOCATE(tauisccp)
      END IF

      IF (Lpctisccp) THEN
         DEALLOCATE(pctisccp)
      END IF

      IF (Lcltisccp) THEN
         DEALLOCATE(cltisccp)
      END IF

      IF (Lmeantbisccp) THEN
         DEALLOCATE(meantbisccp)
      END IF

      IF (Lmeantbclrisccp) THEN
         DEALLOCATE(meantbclrisccp)
      END IF

      IF (Lclisccp) THEN
         DEALLOCATE(clisccp)
      END IF

      IF (Lfracout) THEN
         DEALLOCATE(frac_out)
      END IF

      IF (Lisccp_sim) THEN
         DEALLOCATE(sunl)
      END IF

! CALIPSO fields
      IF (Lclhcalipso) THEN
         DEALLOCATE(clhcalipso)
         DEALLOCATE(cnt_clhcalipso)
      END IF

      IF (Lclmcalipso) THEN
         DEALLOCATE(clmcalipso)
         DEALLOCATE(cnt_clmcalipso)
      END IF

      IF (Lcllcalipso) THEN
         DEALLOCATE(cllcalipso)
         DEALLOCATE(cnt_cllcalipso)
      END IF

      IF (Lcltcalipso) THEN
         DEALLOCATE(cltcalipso)
         DEALLOCATE(cnt_cltcalipso)
      END IF

      IF (Lclhcalipsoliq) THEN
         DEALLOCATE(clhcalipsoliq)
         DEALLOCATE(cnt_clhcalipsoliq)
      END IF

      IF (Lclmcalipsoliq) THEN
         DEALLOCATE(clmcalipsoliq)
         DEALLOCATE(cnt_clmcalipsoliq)
      END IF

      IF (Lcllcalipsoliq) THEN
         DEALLOCATE(cllcalipsoliq)
         DEALLOCATE(cnt_cllcalipsoliq)
      END IF

      IF (Lcltcalipsoliq) THEN
         DEALLOCATE(cltcalipsoliq)
         DEALLOCATE(cnt_cltcalipsoliq)
      END IF

      IF (Lclhcalipsoice) THEN
         DEALLOCATE(clhcalipsoice)
         DEALLOCATE(cnt_clhcalipsoice)
      END IF

      IF (Lclmcalipsoice) THEN
         DEALLOCATE(clmcalipsoice)
         DEALLOCATE(cnt_clmcalipsoice)
      END IF

      IF (Lcllcalipsoice) THEN
         DEALLOCATE(cllcalipsoice)
         DEALLOCATE(cnt_cllcalipsoice)
      END IF

      IF (Lcltcalipsoice) THEN
         DEALLOCATE(cltcalipsoice)
         DEALLOCATE(cnt_cltcalipsoice)
      END IF

      IF (Lclhcalipsoun) THEN
         DEALLOCATE(clhcalipsoun)
         DEALLOCATE(cnt_clhcalipsoun)
      END IF

      IF (Lclmcalipsoun) THEN
         DEALLOCATE(clmcalipsoun)
         DEALLOCATE(cnt_clmcalipsoun)
      END IF

      IF (Lcllcalipsoun) THEN
         DEALLOCATE(cllcalipsoun)
         DEALLOCATE(cnt_cllcalipsoun)
      END IF

      IF (Lcltcalipsoun) THEN
         DEALLOCATE(cltcalipsoun)
         DEALLOCATE(cnt_cltcalipsoun)
      END IF

      IF (Lclcalipso) THEN
         DEALLOCATE(clcalipso)
         DEALLOCATE(cnt_clcalipso)
      END IF

      IF (Lclcalipsoliq) THEN
         DEALLOCATE(clcalipsoliq)
         DEALLOCATE(cnt_clcalipsoliq)
      END IF

      IF (Lclcalipsoice) THEN
         DEALLOCATE(clcalipsoice)
         DEALLOCATE(cnt_clcalipsoice)
      END IF

      IF (Lclcalipsoun) THEN
         DEALLOCATE(clcalipsoun)
         DEALLOCATE(cnt_clcalipsoun)
      END IF

      IF (Lclcalipsotmp) THEN
         DEALLOCATE(clcalipsotmp)
         DEALLOCATE(cnt_clcalipsotmp)
      END IF

      IF (Lclcalipsotmpliq) THEN
         DEALLOCATE(clcalipsotmpliq)
         DEALLOCATE(cnt_clcalipsotmpliq)
      END IF

      IF (Lclcalipsotmpice) THEN
         DEALLOCATE(clcalipsotmpice)
         DEALLOCATE(cnt_clcalipsotmpice)
      END IF

      IF (Lclcalipsotmpun) THEN
         DEALLOCATE(clcalipsotmpun)
         DEALLOCATE(cnt_clcalipsotmpun)
      END IF

      IF (LcfadLidarsr532) THEN
         DEALLOCATE(cfad_lidarsr532)
      END IF

      IF (LlidarBetaMol532) THEN
         DEALLOCATE(beta_mol532)
      END IF

      IF (LcfadDbze94 .OR.LcfadLidarsr532) THEN
         DEALLOCATE(cosp_height_mask)
      END IF

      IF (Latb532) THEN
         DEALLOCATE(atb532)
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
         DEALLOCATE(cfad_dbze94)
      END IF

      IF (Ldbze94) THEN
         DEALLOCATE(dbze94)
      END IF

! CloudSat+CALIPSO fields
      IF (Lcltlidarradar) THEN
         DEALLOCATE(cltlidarradar)
         DEALLOCATE(cnt_cltlidarradar)
      END IF

      IF (Lclcalipso2) THEN
         DEALLOCATE(clcalipso2)
         DEALLOCATE(cnt_clcalipso2)

      END IF

! PARASOL
      IF (LparasolRefl) THEN
         DEALLOCATE(parasol_refl)
         DEALLOCATE(cnt_parasol_refl)
      END IF

! CERES

      IF (Lceres_sim) THEN
         DEALLOCATE(ceres_cf)
         DEALLOCATE(ceres_ctp)
         DEALLOCATE(ceres_tau)
         DEALLOCATE(ceres_lntau)
         DEALLOCATE(ceres_cnt)
         DEALLOCATE(ceres_lwp)
         DEALLOCATE(ceres_iwp)
         DEALLOCATE(ceres_cfl)
         DEALLOCATE(ceres_cfi)
         DEALLOCATE(ceres_cntl)
         DEALLOCATE(ceres_cnti)
         DEALLOCATE(ceres_rel)
         DEALLOCATE(ceres_cdnc)
         DEALLOCATE(ceres_clm)
         DEALLOCATE(ceres_cntlm)
      END IF

! MISR
      IF (LclMISR) THEN
         DEALLOCATE(MISR_cldarea)
         DEALLOCATE(MISR_mean_ztop)
         DEALLOCATE(dist_model_layertops)
         DEALLOCATE(fq_MISR_TAU_v_CTH)
      END IF

! MODIS

      IF (Lcltmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Total_Mean)
      END IF

      IF (Lclwmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Water_Mean)
      END IF

      IF (Lclimodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Ice_Mean)
      END IF

      IF (Lclhmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_High_Mean)
      END IF

      IF (Lclmmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Mid_Mean)
      END IF

      IF (Lcllmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Low_Mean)
      ENDIF

      IF (Ltautmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Total_Mean)
      ENDIF

      IF (Ltauwmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Water_Mean)
      END IF

      IF (Ltauimodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Ice_Mean)
      END IF

      IF (Ltautlogmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Total_LogMean)
      ENDIF

      IF (Ltauwlogmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Water_LogMean)
      END IF

      IF (Ltauilogmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_Ice_LogMean)
      END IF

      IF (Lreffclwmodis) THEN
         DEALLOCATE(MODIS_Cloud_Particle_Size_Water_Mean)
      END IF

      IF (Lreffclimodis) THEN
         DEALLOCATE(MODIS_Cloud_Particle_Size_Ice_Mean)
      END IF

      IF (Lpctmodis) THEN
         DEALLOCATE(MODIS_Cloud_Top_Pressure_Total_Mean)
      END IF

      IF (Llwpmodis) THEN
         DEALLOCATE(MODIS_Liquid_Water_Path_Mean)
      END IF

      IF (Liwpmodis) THEN
         DEALLOCATE(MODIS_Ice_Water_Path_Mean)
      END IF

      IF (Llcdncmodis) THEN
         DEALLOCATE(MODIS_Cloud_Fraction_Warm_Mean)
         DEALLOCATE(MODIS_Liq_CDNC_Mean)
         DEALLOCATE(MODIS_Liq_CDNC_GCM_Mean)
      END IF

      IF (Lclmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_vs_Cloud_Top_Pressure)
      END IF

      IF (Lcrimodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_vs_reffICE)
      END IF

      IF (Lcrlmodis) THEN
         DEALLOCATE(MODIS_Optical_Thickness_vs_reffLiq)
      END IF

      RETURN
      END SUBROUTINE DEALLOCATE_COSP_ACC_ARRAYS

      SUBROUTINE ALLOCATE_COSP_INST_ARRAYS(NPTS,NLEV_GCM,NCOL)

! Subroutine to allocate instantaneous sampling COSP arrays based on namelist.
! Note that the arrays defined here need to be consistent with those defined in
! ALLOCATE_COSP_OUTPUT_ARRAYS.

      IMPLICIT NONE

! INPUT DATA
      INTEGER, INTENT(IN) ::
     1 NPTS,
     2 NLEV_GCM,
     3 NCOL

! PARAMETERS

      REAL, PARAMETER ::
     + R_ZERO = 0.0

! LOCAL DATA
      INTEGER ::
     + NVERT_LEV

! For some of the CALIPSO and CloudSat fields they are
! interpolated to a vertical grid different than the model
! grid so we need to handle that possiblity when allocating arrays.

      IF (use_vgrid) THEN ! Interpolate to specific heights
         NVERT_LEV = NLR
      ELSE ! Output on GCM layers
         NVERT_LEV = NLEV_GCM
      END IF

! CALIPSO fields
      IF (Lclhcalipso) THEN
         ALLOCATE(i_clhcalipso(NPTS))
         i_clhcalipso      = R_ZERO
      END IF

      IF (Lclmcalipso) THEN
         ALLOCATE(i_clmcalipso(NPTS))
         i_clmcalipso      = R_ZERO
      END IF

      IF (Lcllcalipso) THEN
         ALLOCATE(i_cllcalipso(NPTS))
         i_cllcalipso      = R_ZERO
      END IF

      IF (Lcltcalipso) THEN
         ALLOCATE(i_cltcalipso(NPTS))
         i_cltcalipso      = R_ZERO
      END IF

      IF (Lclcalipso) THEN
         ALLOCATE(i_clcalipso(NPTS,NVERT_LEV))
         i_clcalipso      = R_ZERO
      END IF

      IF (LcfadLidarsr532) THEN
         ALLOCATE(i_cfad_lidarsr532(NPTS,NVERT_LEV,SR_BINS))
         i_cfad_lidarsr532   = R_ZERO
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
         ALLOCATE(i_cfad_dbze94(NPTS,NVERT_LEV,DBZE_BINS))
         i_cfad_dbze94   = R_ZERO
      END IF

! CloudSat+CALIPSO fields
      IF (Lclcalipso2) THEN
         ALLOCATE(i_clcalipso2(NPTS,NVERT_LEV))
         i_clcalipso2    = R_ZERO
      END IF

! PARASOL
      IF (LparasolRefl) THEN
         ALLOCATE(i_parasol_refl(NPTS,PARASOL_NREFL))
         parasol_refl      = R_ZERO
      END IF

      RETURN
      END SUBROUTINE ALLOCATE_COSP_INST_ARRAYS


      SUBROUTINE DEALLOCATE_COSP_INST_ARRAYS()

! Subroutine to deallocate instantaneous COSP arrays based on namelist.
! Note that arrays being deallocated needs to be consistent with those in
! ALLOCATE_COSP_ACC_ARRAYS

      IMPLICIT NONE

! CALIPSO fields
      IF (Lclhcalipso) THEN
         DEALLOCATE(i_clhcalipso)
      END IF

      IF (Lclmcalipso) THEN
         DEALLOCATE(i_clmcalipso)
      END IF

      IF (Lcllcalipso) THEN
         DEALLOCATE(i_cllcalipso)
      END IF

      IF (Lcltcalipso) THEN
         DEALLOCATE(i_cltcalipso)
      END IF

      IF (Lclcalipso) THEN
         DEALLOCATE(i_clcalipso)
      END IF

      IF (LcfadLidarsr532) THEN
         DEALLOCATE(i_cfad_lidarsr532)
      END IF

! CloudSat fields
      IF (LcfadDbze94) THEN
         DEALLOCATE(i_cfad_dbze94)
      END IF

! CloudSat+CALIPSO fields
      IF (Lclcalipso2) THEN
         DEALLOCATE(i_clcalipso2)
      END IF

! PARASOL
      IF (LparasolRefl) THEN
         DEALLOCATE(i_parasol_refl)
      END IF

      RETURN
      END SUBROUTINE DEALLOCATE_COSP_INST_ARRAYS

      end module cosp_defs

      subroutine init_cosp(mynode,ONPTS,NLEV,NXLOC)

! Subroutine to check the values of the COSP namelist and
! initialize variables used by COSP

      use cosp_defs

      implicit none

! INPUT DATA
      integer*4, INTENT(IN) :: mynode
      INTEGER, INTENT(IN) ::
     1 ONPTS,
     2 NLEV,
     3 NXLOC

! LOCAL DATA

      logical :: ok
      integer :: iu
      integer :: newunit

!--- Read cosp_out parmsub parameters from a namelist
      inquire(file='INLINE_DIAG_NL',exist=ok)
      if (ok) then
         iu=newunit(0)
         open(iu,file='INLINE_DIAG_NL',form='formatted')
         read(iu,nml=cosp_nl)
         close(iu)
         if (mynode.eq.0) then
            write(6,*)' '
            write(6,cosp_nl)
            write(6,*)' '
            call flush(6)
         endif
      else
         write(6,*)'Namelist file INLINE_DIAG_NL is missing.'
         call xit("INIT_COSP_OUT",-1)
      endif

!-- Check that the choices made in the namelist are consistent
      CALL CHECK_COSP_NAMELIST()

!-- Allocate the arrays based on the namelist
      CALL ALLOCATE_COSP_OUTPUT_ARRAYS(ONPTS,NLEV,NXLOC,
     1                                 NCERES,MISR_N_CTH,
     2                                 a_numModisTauBins,
     3                                 a_numModisPressureBins,
     4                                 a_numModisReffLiqBins,
     5                                 a_numModisReffIceBins)

!-- Allocate arrays to save instantaneous values for some
!-- of the output fields
      IF (Linstant) THEN
         CALL ALLOCATE_COSP_INST_OUTPUT_ARRAYS(ONPTS,NLEV,NXLOC)
      END IF

!-- Allocate arrays to save instantaneous values for some
!-- of the output fields
      IF (Lswath) THEN
         CALL ALLOCATE_COSP_SWATH_OUTPUT_ARRAYS(ONPTS,NLEV,NXLOC,NCERES)
      END IF

      RETURN

      end subroutine init_cosp

      MODULE MOD_COSP_UTILS
      USE MOD_COSP_CONSTANTS
      IMPLICIT NONE

      INTERFACE Z_TO_DBZ
      MODULE PROCEDURE Z_TO_DBZ_2D,Z_TO_DBZ_3D,Z_TO_DBZ_4D
      END INTERFACE

      INTERFACE COSP_CHECK_INPUT
      MODULE PROCEDURE COSP_CHECK_INPUT_1D,COSP_CHECK_INPUT_2D,
     1                 COSP_CHECK_INPUT_3D
      END INTERFACE
      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE COSP_PRECIP_MXRATIO --------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_PRECIP_MXRATIO(Npoints,Nlevels,Ncolumns,p,T,
     1                               prec_frac,prec_type, n_ax,n_bx,
     2                               alpha_x,c_x,d_x,g_x,a_x,b_x,
     3                               gamma1,gamma2,gamma3,gamma4,
     4                               flux,mxratio,reff)

! Input arguments, (IN)
      integer,intent(in) :: Npoints,Nlevels,Ncolumns
      real,intent(in),dimension(Npoints,Nlevels) :: p,T,flux
      real,intent(in),dimension(Npoints,Ncolumns,Nlevels) :: prec_frac
      real,intent(in) :: n_ax,n_bx,alpha_x,c_x,d_x,g_x,a_x,b_x,gamma1,
     1                   gamma2,gamma3,gamma4,prec_type

! Input arguments, (OUT)
      real,intent(out),dimension(Npoints,Ncolumns,Nlevels) :: mxratio
      real,intent(inout),dimension(Npoints,Ncolumns,Nlevels) :: reff

! Local variables
      integer :: i,j,k
      real :: sigma,one_over_xip1,xi,rho0,rho,lambda_x,gamma_4_3_2,delta

      mxratio = 0.0

      if (n_ax >= 0.0) then     ! N_ax is used to control which hydrometeors need to be computed
         xi      = d_x/(alpha_x + b_x - n_bx + 1.0)
         rho0    = 1.29
         sigma   = (gamma2/(gamma1*c_x))*(n_ax*a_x*gamma2)**xi
         one_over_xip1 = 1.0/(xi + 1.0)
         gamma_4_3_2 = 0.5*gamma4/gamma3
         delta = (alpha_x + b_x + d_x - n_bx + 1.0)

         do k=1,Nlevels
            do j=1,Ncolumns
               do i=1,Npoints
                  if ((prec_frac(i,j,k)==prec_type).or.
     1                (prec_frac(i,j,k)==3.)) then
                     rho = p(i,k)/(287.05*T(i,k))
                     mxratio(i,j,k)=
     1                (flux(i,k)*((rho/rho0)**g_x)*sigma)**one_over_xip1
                     mxratio(i,j,k)=mxratio(i,j,k)/rho
! Compute effective radius
                     if ((reff(i,j,k) <= 0.0).and.
     1                   (flux(i,k) /= 0.0)) then
                        lambda_x =
     1     (a_x*c_x*((rho0/rho)**g_x)*n_ax*gamma1/flux(i,k))**(1./delta)
                        reff(i,j,k) = gamma_4_3_2/lambda_x
                     endif
                  endif
               enddo
            enddo
         enddo
      endif
      END SUBROUTINE COSP_PRECIP_MXRATIO

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE ZERO_INT -------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ELEMENTAL SUBROUTINE ZERO_INT(x,y01,y02,y03,y04,y05,y06,y07,y08,
     1 y09,y10, y11,y12,y13,y14,y15,y16,y17,y18,y19,y20,y21,y22,y23,y24,
     2 y25,y26,y27,y28,y29,y30)

      integer,intent(inout) :: x
      integer,intent(inout),optional ::
     1 y01,y02,y03,y04,y05,y06,y07,y08,y09,y10,
     2 y11,y12,y13,y14,y15,y16,y17,y18,y19,y20,
     3  y21,y22,y23,y24,y25,y26,y27,y28,y29,y30

      x = 0
      if (present(y01)) y01 = 0
      if (present(y02)) y02 = 0
      if (present(y03)) y03 = 0
      if (present(y04)) y04 = 0
      if (present(y05)) y05 = 0
      if (present(y06)) y06 = 0
      if (present(y07)) y07 = 0
      if (present(y08)) y08 = 0
      if (present(y09)) y09 = 0
      if (present(y10)) y10 = 0
      if (present(y11)) y11 = 0
      if (present(y12)) y12 = 0
      if (present(y13)) y13 = 0
      if (present(y14)) y14 = 0
      if (present(y15)) y15 = 0
      if (present(y16)) y16 = 0
      if (present(y17)) y17 = 0
      if (present(y18)) y18 = 0
      if (present(y19)) y19 = 0
      if (present(y20)) y20 = 0
      if (present(y21)) y21 = 0
      if (present(y22)) y22 = 0
      if (present(y23)) y23 = 0
      if (present(y24)) y24 = 0
      if (present(y25)) y25 = 0
      if (present(y26)) y26 = 0
      if (present(y27)) y27 = 0
      if (present(y28)) y28 = 0
      if (present(y29)) y29 = 0
      if (present(y30)) y30 = 0
      END SUBROUTINE  ZERO_INT

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE ZERO_REAL ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ELEMENTAL SUBROUTINE ZERO_REAL(x,y01,y02,y03,y04,y05,y06,y07,y08,
     1 y09,y10,y11,y12,y13,y14,y15,y16,y17,y18,y19,y20,y21,y22,y23,y24,
     2 y25,y26,y27,y28,y29,y30)

      real,intent(inout) :: x
      real,intent(inout),optional ::
     1 y01,y02,y03,y04,y05,y06,y07,y08,y09,y10,
     2 y11,y12,y13,y14,y15,y16,y17,y18,y19,y20,
     3 y21,y22,y23,y24,y25,y26,y27,y28,y29,y30

      x = 0.0
      if (present(y01)) y01 = 0.0
      if (present(y02)) y02 = 0.0
      if (present(y03)) y03 = 0.0
      if (present(y04)) y04 = 0.0
      if (present(y05)) y05 = 0.0
      if (present(y06)) y06 = 0.0
      if (present(y07)) y07 = 0.0
      if (present(y08)) y08 = 0.0
      if (present(y09)) y09 = 0.0
      if (present(y10)) y10 = 0.0
      if (present(y11)) y11 = 0.0
      if (present(y12)) y12 = 0.0
      if (present(y13)) y13 = 0.0
      if (present(y14)) y14 = 0.0
      if (present(y15)) y15 = 0.0
      if (present(y16)) y16 = 0.0
      if (present(y17)) y17 = 0.0
      if (present(y18)) y18 = 0.0
      if (present(y19)) y19 = 0.0
      if (present(y20)) y20 = 0.0
      if (present(y21)) y21 = 0.0
      if (present(y22)) y22 = 0.0
      if (present(y23)) y23 = 0.0
      if (present(y24)) y24 = 0.0
      if (present(y25)) y25 = 0.0
      if (present(y26)) y26 = 0.0
      if (present(y27)) y27 = 0.0
      if (present(y28)) y28 = 0.0
      if (present(y29)) y29 = 0.0
      if (present(y30)) y30 = 0.0
      END SUBROUTINE  ZERO_REAL

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE Z_TO_DBZ_2D --------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE Z_TO_DBZ_2D(mdi,z)
      real,intent(in) :: mdi
      real,dimension(:,:),intent(inout) :: z
    ! Reflectivity Z:
    ! Input in [m3]
    ! Output in dBZ, with Z in [mm6 m-3]

    ! 1.e18 to convert from [m3] to [mm6 m-3]
      z = 1.e18*z
      where (z > 1.0e-6)        ! Limit to -60 dBZ
      z = 10.0*log10(z)
      elsewhere
         z = mdi
      end where
      END SUBROUTINE Z_TO_DBZ_2D
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE Z_TO_DBZ_3D --------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE Z_TO_DBZ_3D(mdi,z)
      real,intent(in) :: mdi
      real,dimension(:,:,:),intent(inout) :: z
    ! Reflectivity Z:
    ! Input in [m3]
    ! Output in dBZ, with Z in [mm6 m-3]

    ! 1.e18 to convert from [m3] to [mm6 m-3]
      z = 1.e18*z
      where (z > 1.0e-6)        ! Limit to -60 dBZ
      z = 10.0*log10(z)
      elsewhere
         z = mdi
      end where
      END SUBROUTINE Z_TO_DBZ_3D
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE Z_TO_DBZ_4D --------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE Z_TO_DBZ_4D(mdi,z)
      real,intent(in) :: mdi
      real,dimension(:,:,:,:),intent(inout) :: z
    ! Reflectivity Z:
    ! Input in [m3]
    ! Output in dBZ, with Z in [mm6 m-3]

    ! 1.e18 to convert from [m3] to [mm6 m-3]
      z = 1.e18*z
      where (z > 1.0e-6)        ! Limit to -60 dBZ
      z = 10.0*log10(z)
      elsewhere
         z = mdi
      end where
      END SUBROUTINE Z_TO_DBZ_4D

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------------- SUBROUTINES COSP_CHECK_INPUT_1D ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CHECK_INPUT_1D(vname,x,min_val,max_val)
      character(len=*) :: vname
      real,intent(inout) :: x(:)
      real,intent(in),optional :: min_val,max_val
      logical :: l_min,l_max
      character(len=128) :: pro_name='COSP_CHECK_INPUT_1D'

      l_min=.false.
      l_max=.false.

      if (present(min_val)) then
!       if (x < min_val) x = min_val
         if (any(x < min_val)) then
            l_min = .true.
            where (x < min_val)
               x = min_val
            end where
         endif
      endif
      if (present(max_val)) then
!     if (x > max_val) x = max_val
         if (any(x > max_val)) then
            l_max = .true.
            where (x > max_val)
               x = max_val
            end where
         endif
      endif

      if (l_min) print *,'----- WARNING: '//trim(pro_name)
     1//': minimum value of '//trim(vname)//' set to: ',min_val
      if (l_max) print *,'----- WARNING: '//trim(pro_name)
     1//': maximum value of '//trim(vname)//' set to: ',max_val
      END SUBROUTINE COSP_CHECK_INPUT_1D
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------------- SUBROUTINES COSP_CHECK_INPUT_2D ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CHECK_INPUT_2D(vname,x,min_val,max_val)
      character(len=*) :: vname
      real,intent(inout) :: x(:,:)
      real,intent(in),optional :: min_val,max_val
      logical :: l_min,l_max
      character(len=128) :: pro_name='COSP_CHECK_INPUT_2D'

      l_min=.false.
      l_max=.false.

      if (present(min_val)) then
!       if (x < min_val) x = min_val
         if (any(x < min_val)) then
            l_min = .true.
            where (x < min_val)
               x = min_val
            end where
         endif
      endif
      if (present(max_val)) then
!     if (x > max_val) x = max_val
         if (any(x > max_val)) then
            l_max = .true.
            where (x > max_val)
               x = max_val
            end where
         endif
      endif

      if (l_min) print *,'----- WARNING: '//trim(pro_name)
     1//': minimum value of '//trim(vname)//' set to: ',min_val
      if (l_max) print *,'----- WARNING: '//trim(pro_name)
     1//': maximum value of '//trim(vname)//' set to: ',max_val
      END SUBROUTINE COSP_CHECK_INPUT_2D
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------------- SUBROUTINES COSP_CHECK_INPUT_3D ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CHECK_INPUT_3D(vname,x,min_val,max_val)
      character(len=*) :: vname
      real,intent(inout) :: x(:,:,:)
      real,intent(in),optional :: min_val,max_val
      logical :: l_min,l_max
      character(len=128) :: pro_name='COSP_CHECK_INPUT_3D'

      l_min=.false.
      l_max=.false.

      if (present(min_val)) then
!     if (x < min_val) x = min_val
         if (any(x < min_val)) then
            l_min = .true.
            where (x < min_val)
               x = min_val
            end where
         endif
      endif
      if (present(max_val)) then
!     if (x > max_val) x = max_val
         if (any(x > max_val)) then
            l_max = .true.
            where (x > max_val)
               x = max_val
            end where
         endif
      endif

      if (l_min) print *,'----- WARNING: '//trim(pro_name)
     1//': minimum value of '//trim(vname)//' set to: ',min_val
      if (l_max) print *,'----- WARNING: '//trim(pro_name)
     1//': maximum value of '//trim(vname)//' set to: ',max_val
      END SUBROUTINE COSP_CHECK_INPUT_3D


      END MODULE MOD_COSP_UTILS

      Module m_mrgrnk
! JSNC
! Note that this module originally used the data type to select the
! correct subroutine but this caused problems when promoting to double
! precision at compile time.  This should be fixed in future versions of
! COSP but for now I took out the generic stuff.  Note that in the calls from
! other points in COSP a direct call is made to the necessary subroutine.

!      Integer, Parameter :: kdp = selected_real_kind(15)
!      public :: mrgrnk
!      private :: kdp
!      private :: R_mrgrnk, I_mrgrnk, D_mrgrnk
!      private :: R_mrgrnk, I_mrgrnk
!      interface mrgrnk
!      module procedure D_mrgrnk, R_mrgrnk, I_mrgrnk
!      module procedure R_mrgrnk, I_mrgrnk
!      end interface mrgrnk

      contains

      Subroutine D_mrgrnk (XDONT, IRNGT)
! __________________________________________________________
!   MRGRNK = Merge-sort ranking of an array
!   For performance reasons, the first 2 passes are taken
!   out of the standard loop, and use dedicated coding.
! __________________________________________________________
! __________________________________________________________
      Real*8, Dimension (:), Intent (In) :: XDONT
      Integer*4, Dimension (:), Intent (Out) :: IRNGT
! __________________________________________________________
      Real*8 :: XVALA, XVALB
!
      Integer, Dimension (SIZE(IRNGT)) :: JWRKT
      Integer :: LMTNA, LMTNC, IRNG1, IRNG2
      Integer :: NVAL, IIND, IWRKD, IWRK, IWRKF, JINDA, IINDA, IINDB
!
      NVAL = Min (SIZE(XDONT), SIZE(IRNGT))
      Select Case (NVAL)
      Case (:0)
         Return
      Case (1)
         IRNGT (1) = 1
         Return
      Case Default
         Continue
      End Select
!
!  Fill-in the index array, creating ordered couples
!
      Do IIND = 2, NVAL, 2
         If (XDONT(IIND-1) <= XDONT(IIND)) Then
            IRNGT (IIND-1) = IIND - 1
            IRNGT (IIND) = IIND
         Else
            IRNGT (IIND-1) = IIND
            IRNGT (IIND) = IIND - 1
         End If
      End Do
      If (Modulo(NVAL, 2) /= 0) Then
         IRNGT (NVAL) = NVAL
      End If
!
!  We will now have ordered subsets A - B - A - B - ...
!  and merge A and B couples into     C   -   C   - ...
!
      LMTNA = 2
      LMTNC = 4
!
!  First iteration. The length of the ordered subsets goes from 2 to 4
!
      Do
         If (NVAL <= 2) Exit
!
!   Loop on merges of A and B into C
!
         Do IWRKD = 0, NVAL - 1, 4
            If ((IWRKD+4) > NVAL) Then
               If ((IWRKD+2) >= NVAL) Exit
!
!   1 2 3
!
               If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Exit
!
!   1 3 2
!
               If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
                  IRNG2 = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNG2
!
!   3 1 2
!
               Else
                  IRNG1 = IRNGT (IWRKD+1)
                  IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNG1
               End If
               Exit
            End If
!
!   1 2 3 4
!
            If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Cycle
!
!   1 3 x x
!
            If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
               If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   1 3 2 4
                  IRNGT (IWRKD+3) = IRNG2
               Else
!   1 3 4 2
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+4) = IRNG2
               End If
!
!   3 x x x
!
            Else
               IRNG1 = IRNGT (IWRKD+1)
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
               If (XDONT(IRNG1) <= XDONT(IRNGT(IWRKD+4))) Then
                  IRNGT (IWRKD+2) = IRNG1
                  If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   3 1 2 4
                     IRNGT (IWRKD+3) = IRNG2
                  Else
!   3 1 4 2
                     IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                     IRNGT (IWRKD+4) = IRNG2
                  End If
               Else
!   3 4 1 2
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+3) = IRNG1
                  IRNGT (IWRKD+4) = IRNG2
               End If
            End If
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 4
         Exit
      End Do
!
!  Iteration loop. Each time, the length of the ordered subsets
!  is doubled.
!
      Do
         If (LMTNA >= NVAL) Exit
         IWRKF = 0
         LMTNC = 2 * LMTNC

!   Loop on merges of A and B into C
!
         Do
            IWRK = IWRKF
            IWRKD = IWRKF + 1
            JINDA = IWRKF + LMTNA
            IWRKF = IWRKF + LMTNC
            If (IWRKF >= NVAL) Then
               If (JINDA >= NVAL) Exit
               IWRKF = NVAL
            End If
            IINDA = 1
            IINDB = JINDA + 1
!
!   Shortcut for the case when the max of A is smaller
!   than the min of B. This line may be activated when the
!   initial set is already close to sorted.
!
!          IF (XDONT(IRNGT(JINDA)) <= XDONT(IRNGT(IINDB))) CYCLE
!
!  One steps in the C subset, that we build in the final rank array
!
!  Make a copy of the rank array for the merge iteration
!
            JWRKT (1:LMTNA) = IRNGT (IWRKD:JINDA)
!
            XVALA = XDONT (JWRKT(IINDA))
            XVALB = XDONT (IRNGT(IINDB))
!
            Do
               IWRK = IWRK + 1
!
!  We still have unprocessed values in both A and B
!
               If (XVALA > XVALB) Then
                  IRNGT (IWRK) = IRNGT (IINDB)
                  IINDB = IINDB + 1
                  If (IINDB > IWRKF) Then
!  Only A still with unprocessed values
                     IRNGT (IWRK+1:IWRKF) = JWRKT (IINDA:LMTNA)
                     Exit
                  End If
                  XVALB = XDONT (IRNGT(IINDB))
               Else
                  IRNGT (IWRK) = JWRKT (IINDA)
                  IINDA = IINDA + 1
                  If (IINDA > LMTNA) Exit! Only B still with unprocessed values
                  XVALA = XDONT (JWRKT(IINDA))
               End If
!
            End Do
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 2 * LMTNA
      End Do
!
      Return
!
      End Subroutine D_mrgrnk

      Subroutine R_mrgrnk (XDONT, IRNGT)
! __________________________________________________________
!   MRGRNK = Merge-sort ranking of an array
!   For performance reasons, the first 2 passes are taken
!   out of the standard loop, and use dedicated coding.
! __________________________________________________________
! _________________________________________________________
      Real, Dimension (:), Intent (In) :: XDONT
      Integer*4, Dimension (:), Intent (Out) :: IRNGT
! __________________________________________________________
      Real :: XVALA, XVALB
!
      Integer, Dimension (SIZE(IRNGT)) :: JWRKT
      Integer :: LMTNA, LMTNC, IRNG1, IRNG2
      Integer :: NVAL, IIND, IWRKD, IWRK, IWRKF, JINDA, IINDA, IINDB
!
      NVAL = Min (SIZE(XDONT), SIZE(IRNGT))
      Select Case (NVAL)
      Case (:0)
         Return
      Case (1)
         IRNGT (1) = 1
         Return
      Case Default
         Continue
      End Select
!
!  Fill-in the index array, creating ordered couples
!
      Do IIND = 2, NVAL, 2
         If (XDONT(IIND-1) <= XDONT(IIND)) Then
            IRNGT (IIND-1) = IIND - 1
            IRNGT (IIND) = IIND
         Else
            IRNGT (IIND-1) = IIND
            IRNGT (IIND) = IIND - 1
         End If
      End Do
      If (Modulo(NVAL, 2) /= 0) Then
         IRNGT (NVAL) = NVAL
      End If
!
!  We will now have ordered subsets A - B - A - B - ...
!  and merge A and B couples into     C   -   C   - ...
!
      LMTNA = 2
      LMTNC = 4
!
!  First iteration. The length of the ordered subsets goes from 2 to 4
!
      Do
         If (NVAL <= 2) Exit
!
!   Loop on merges of A and B into C
!
         Do IWRKD = 0, NVAL - 1, 4
            If ((IWRKD+4) > NVAL) Then
               If ((IWRKD+2) >= NVAL) Exit
!
!   1 2 3
!
               If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Exit
!
!   1 3 2
!
               If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
                  IRNG2 = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNG2
!
!   3 1 2
!
               Else
                  IRNG1 = IRNGT (IWRKD+1)
                  IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNG1
               End If
               Exit
            End If
!
!   1 2 3 4
!
            If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Cycle
!
!   1 3 x x
!
            If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
               If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   1 3 2 4
                  IRNGT (IWRKD+3) = IRNG2
               Else
!   1 3 4 2
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+4) = IRNG2
               End If
!
!   3 x x x
!
            Else
               IRNG1 = IRNGT (IWRKD+1)
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
               If (XDONT(IRNG1) <= XDONT(IRNGT(IWRKD+4))) Then
                  IRNGT (IWRKD+2) = IRNG1
                  If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   3 1 2 4
                     IRNGT (IWRKD+3) = IRNG2
                  Else
!   3 1 4 2
                     IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                     IRNGT (IWRKD+4) = IRNG2
                  End If
               Else
!   3 4 1 2
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+3) = IRNG1
                  IRNGT (IWRKD+4) = IRNG2
               End If
            End If
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 4
         Exit
      End Do
!
!  Iteration loop. Each time, the length of the ordered subsets
!  is doubled.
!
      Do
         If (LMTNA >= NVAL) Exit
         IWRKF = 0
         LMTNC = 2 * LMTNC
!
!   Loop on merges of A and B into C
!
         Do
            IWRK = IWRKF
            IWRKD = IWRKF + 1
            JINDA = IWRKF + LMTNA
            IWRKF = IWRKF + LMTNC
            If (IWRKF >= NVAL) Then
               If (JINDA >= NVAL) Exit
               IWRKF = NVAL
            End If
            IINDA = 1
            IINDB = JINDA + 1
!
!   Shortcut for the case when the max of A is smaller
!   than the min of B. This line may be activated when the
!   initial set is already close to sorted.
!
!          IF (XDONT(IRNGT(JINDA)) <= XDONT(IRNGT(IINDB))) CYCLE
!
!  One steps in the C subset, that we build in the final rank array
!
!  Make a copy of the rank array for the merge iteration
!
            JWRKT (1:LMTNA) = IRNGT (IWRKD:JINDA)
!
            XVALA = XDONT (JWRKT(IINDA))
            XVALB = XDONT (IRNGT(IINDB))
!
            Do
               IWRK = IWRK + 1
!
!  We still have unprocessed values in both A and B
!
               If (XVALA > XVALB) Then
                  IRNGT (IWRK) = IRNGT (IINDB)
                  IINDB = IINDB + 1
                  If (IINDB > IWRKF) Then
!  Only A still with unprocessed values
                     IRNGT (IWRK+1:IWRKF) = JWRKT (IINDA:LMTNA)
                     Exit
                  End If
                  XVALB = XDONT (IRNGT(IINDB))
               Else
                  IRNGT (IWRK) = JWRKT (IINDA)
                  IINDA = IINDA + 1
                  If (IINDA > LMTNA) Exit! Only B still with unprocessed values
                  XVALA = XDONT (JWRKT(IINDA))
               End If
!
            End Do
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 2 * LMTNA
      End Do
!
      Return
!
      End Subroutine R_mrgrnk
      Subroutine I_mrgrnk (XDONT, IRNGT)
! __________________________________________________________
!   MRGRNK = Merge-sort ranking of an array
!   For performance reasons, the first 2 passes are taken
!   out of the standard loop, and use dedicated coding.
! __________________________________________________________
! __________________________________________________________
      Integer, Dimension (:), Intent (In)  :: XDONT
      Integer*4, Dimension (:), Intent (Out) :: IRNGT
! __________________________________________________________
      Integer :: XVALA, XVALB
!
      Integer, Dimension (SIZE(IRNGT)) :: JWRKT
      Integer :: LMTNA, LMTNC, IRNG1, IRNG2
      Integer :: NVAL, IIND, IWRKD, IWRK, IWRKF, JINDA, IINDA, IINDB
!
      NVAL = Min (SIZE(XDONT), SIZE(IRNGT))
      Select Case (NVAL)
      Case (:0)
         Return
      Case (1)
         IRNGT (1) = 1
         Return
      Case Default
         Continue
      End Select
!
!  Fill-in the index array, creating ordered couples
!
      Do IIND = 2, NVAL, 2
         If (XDONT(IIND-1) <= XDONT(IIND)) Then
            IRNGT (IIND-1) = IIND - 1
            IRNGT (IIND) = IIND
         Else
            IRNGT (IIND-1) = IIND
            IRNGT (IIND) = IIND - 1
         End If
      End Do
      If (Modulo(NVAL, 2) /= 0) Then
         IRNGT (NVAL) = NVAL
      End If
!
!  We will now have ordered subsets A - B - A - B - ...
!  and merge A and B couples into     C   -   C   - ...
!
      LMTNA = 2
      LMTNC = 4
!
!  First iteration. The length of the ordered subsets goes from 2 to 4
!
      Do
         If (NVAL <= 2) Exit
!
!   Loop on merges of A and B into C
!
         Do IWRKD = 0, NVAL - 1, 4
            If ((IWRKD+4) > NVAL) Then
               If ((IWRKD+2) >= NVAL) Exit
!
!   1 2 3
!
               If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Exit
!
!   1 3 2
!
               If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
                  IRNG2 = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNG2
!
!   3 1 2
!
               Else
                  IRNG1 = IRNGT (IWRKD+1)
                  IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+2)
                  IRNGT (IWRKD+2) = IRNG1
               End If
               Exit
            End If
!
!   1 2 3 4
!
            If (XDONT(IRNGT(IWRKD+2)) <= XDONT(IRNGT(IWRKD+3))) Cycle
!
!   1 3 x x
!
            If (XDONT(IRNGT(IWRKD+1)) <= XDONT(IRNGT(IWRKD+3))) Then
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+2) = IRNGT (IWRKD+3)
               If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   1 3 2 4
                  IRNGT (IWRKD+3) = IRNG2
               Else
!   1 3 4 2
                  IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+4) = IRNG2
               End If
!
!   3 x x x
!
            Else
               IRNG1 = IRNGT (IWRKD+1)
               IRNG2 = IRNGT (IWRKD+2)
               IRNGT (IWRKD+1) = IRNGT (IWRKD+3)
               If (XDONT(IRNG1) <= XDONT(IRNGT(IWRKD+4))) Then
                  IRNGT (IWRKD+2) = IRNG1
                  If (XDONT(IRNG2) <= XDONT(IRNGT(IWRKD+4))) Then
!   3 1 2 4
                     IRNGT (IWRKD+3) = IRNG2
                  Else
!   3 1 4 2
                     IRNGT (IWRKD+3) = IRNGT (IWRKD+4)
                     IRNGT (IWRKD+4) = IRNG2
                  End If
               Else
!   3 4 1 2
                  IRNGT (IWRKD+2) = IRNGT (IWRKD+4)
                  IRNGT (IWRKD+3) = IRNG1
                  IRNGT (IWRKD+4) = IRNG2
               End If
            End If
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 4
         Exit
      End Do
!
!  Iteration loop. Each time, the length of the ordered subsets
!  is doubled.
!
      Do
         If (LMTNA >= NVAL) Exit
         IWRKF = 0
         LMTNC = 2 * LMTNC
!
!   Loop on merges of A and B into C
!
         Do
            IWRK = IWRKF
            IWRKD = IWRKF + 1
            JINDA = IWRKF + LMTNA
            IWRKF = IWRKF + LMTNC
            If (IWRKF >= NVAL) Then
               If (JINDA >= NVAL) Exit
               IWRKF = NVAL
            End If
            IINDA = 1
            IINDB = JINDA + 1
!
!   Shortcut for the case when the max of A is smaller
!   than the min of B. This line may be activated when the
!   initial set is already close to sorted.
!
!          IF (XDONT(IRNGT(JINDA)) <= XDONT(IRNGT(IINDB))) CYCLE
!
!  One steps in the C subset, that we build in the final rank array
!
!  Make a copy of the rank array for the merge iteration
!
            JWRKT (1:LMTNA) = IRNGT (IWRKD:JINDA)
!
            XVALA = XDONT (JWRKT(IINDA))
            XVALB = XDONT (IRNGT(IINDB))
!
            Do
               IWRK = IWRK + 1
!
!  We still have unprocessed values in both A and B
!
               If (XVALA > XVALB) Then
                  IRNGT (IWRK) = IRNGT (IINDB)
                  IINDB = IINDB + 1
                  If (IINDB > IWRKF) Then
!  Only A still with unprocessed values
                     IRNGT (IWRK+1:IWRKF) = JWRKT (IINDA:LMTNA)
                     Exit
                  End If
                  XVALB = XDONT (IRNGT(IINDB))
               Else
                  IRNGT (IWRK) = JWRKT (IINDA)
                  IINDA = IINDA + 1
                  If (IINDA > LMTNA) Exit! Only B still with unprocessed values
                  XVALA = XDONT (JWRKT(IINDA))
               End If
!
            End Do
         End Do
!
!  The Cs become As and Bs
!
         LMTNA = 2 * LMTNA
      End Do
!
      Return
!
      End Subroutine I_mrgrnk
      end module m_mrgrnk



      module array_lib
      implicit none

      contains

! ----------------------------------------------------------------------------
! function INFIND
! ----------------------------------------------------------------------------
      function infind(list,val,sort,dist)
      use m_mrgrnk
      implicit none
!
! Purpose:
!   Finds the index of an array that is closest to a value, plus the
!   difference between the value found and the value specified
!
! Inputs:
!   [list]   an array of sequential values
!   [val]    a value to locate
! Optional input:
!   [sort]   set to 1 if [list] is in unknown/non-sequential order
!
! Returns:
!   index of [list] that is closest to [val]
!
! Optional output:
!   [dist]   set to variable containing [list([result])] - [val]
!
! Requires:
!   mrgrnk library
!
! Created:
!   10/16/03  John Haynes (haynes@atmos.colostate.edu)
! Modified:
!   01/31/06  IDL to Fortran 90

! ----- INPUTS -----
      real*8, dimension(:), intent(in) :: list
      real*8, intent(in) :: val
      integer, intent(in), optional :: sort

! ----- OUTPUTS -----
      integer*4 :: infind
      real*8, intent(out), optional :: dist

! ----- INTERNAL -----
      real*8, dimension(size(list)) :: lists
      integer*4 :: nlist, result, tmp(1), sort_list
      integer*4, dimension(size(list)) :: mask, idx

      if (present(sort)) then
         sort_list = sort
      else
         sort_list = 0
      endif

      nlist = size(list)
      if (sort_list == 1) then
! JNSC
!         call mrgrnk(list,idx)
         call D_mrgrnk(list,idx)
         lists = list(idx)
      else
         lists = list
      endif

      if (val >= lists(nlist)) then
         result = nlist
      else if (val <= lists(1)) then
         result = 1
      else
         mask(:) = 0
         where (lists < val) mask = 1
         tmp = minloc(mask,1)
         if (abs(lists(tmp(1)-1)-val) < abs(lists(tmp(1))-val)) then
            result = tmp(1) - 1
         else
            result = tmp(1)
         endif
      endif
      if (present(dist)) dist = lists(result)-val
      if (sort_list == 1) then
         infind = idx(result)
      else
         infind = result
      endif

      end function infind

! ----------------------------------------------------------------------------
! function LIN_INTERPOLATE
! ----------------------------------------------------------------------------
      subroutine lin_interpolate(yarr,xarr,yyarr,xxarr,tol)
      use m_mrgrnk
      implicit none
!
! Purpose:
!   linearly interpolate a set of y2 values given a set of y1,x1,x2
!
! Inputs:
!   [yarr]    an array of y1 values
!   [xarr]    an array of x1 values
!   [xxarr]   an array of x2 values
!   [tol]     maximum distance for a match
!
! Output:
!   [yyarr]   interpolated array of y2 values
!
! Requires:
!   mrgrnk library
!
! Created:
!   06/07/06  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      real*8, dimension(:), intent(in) :: yarr, xarr, xxarr
      real*8, intent(in) :: tol

! ----- OUTPUTS -----
      real*8, dimension(size(xxarr)), intent(out) :: yyarr

! ----- INTERNAL -----
      real*8, dimension(size(xarr)) :: ysort, xsort
      integer*4, dimension(size(xarr)) :: ist
      integer*4 :: nx, nxx, i, iloc
      real*8 :: d, m

      nx = size(xarr)
      nxx = size(xxarr)

! // xsort, ysort are sorted versions of xarr, yarr
! JSNC
!      call mrgrnk(xarr,ist)
      call D_mrgrnk(xarr,ist)
      ysort = yarr(ist)
      xsort = xarr(ist)

      do i=1,nxx
         iloc = infind(xsort,xxarr(i),dist=d)
         if (d > tol) then
            CALL XIT('COSP', -1)
!            WRITE(6,*) 'interpolation error'
!            stop
         endif
         if (iloc == nx) then
!     :: set to the last value
            yyarr(i) = ysort(nx)
         else
!     :: is there another closeby value?
            if (abs(xxarr(i)-xsort(iloc+1)) < 2*tol) then
!       :: yes, do a linear interpolation
               m = (ysort(iloc+1)-ysort(iloc))
     1           /(xsort(iloc+1)-xsort(iloc))
               yyarr(i) = ysort(iloc) + m*(xxarr(i)-xsort(iloc))
            else
!       :: no, set to the only nearby value
               yyarr(i) = ysort(iloc)
            endif
         endif
      enddo

      end subroutine lin_interpolate

      end module array_lib


      module math_lib
      implicit none

      contains

! ----------------------------------------------------------------------------
! function GAMMA
! ----------------------------------------------------------------------------
      function gamma(x)
      implicit none
!
! Purpose:
!   Returns the gamma function
!
! Input:
!   [x]   value to compute gamma function of
!
! Returns:
!   gamma(x)
!
! Coded:
!   02/02/06  John Haynes (haynes@atmos.colostate.edu)
!   (original code of unknown origin)

! ----- INPUTS -----
      real*8, intent(in) :: x

! ----- OUTPUTS -----
      real*8 :: gamma

! ----- INTERNAL -----
      real*8 :: pi,ga,z,r,gr
      real*8 :: g(26)
      integer :: k,m1,m
      data g/1.0,0.5772156649015329,
     1       -0.6558780715202538, -0.420026350340952d-1,
     2      0.1665386113822915,-.421977345555443d-1,
     3      -.96219715278770d-2, .72189432466630d-2,
     4      -.11651675918591d-2, -.2152416741149d-3,
     5      .1280502823882d-3, -.201348547807d-4,
     6      -.12504934821d-5, .11330272320d-5,
     7      -.2056338417d-6, .61160950d-8,
     8      .50020075d-8, -.11812746d-8,
     9      .1043427d-9, .77823d-11,
     1      -.36968d-11, .51d-12,
     2      -.206d-13, -.54d-14, .14d-14, .1d-15/

      pi = acos(-1.)
      if (x ==int(x)) then
         if (x > 0.0) then
            ga=1.0
            m1=x-1
            do k=2,m1
               ga=ga*k
            enddo
         else
            ga=1.0+300
         endif
      else
         if (abs(x) > 1.0) then
            z=abs(x)
            m=int(z)
            r=1.0
            do k=1,m
               r=r*(z-k)
            enddo
            z=z-m
         else
            z=x
         endif
         gr=g(26)
         do k=25,1,-1
            gr=gr*z+g(k)
         enddo
         ga=1.0/(gr*z)
         if (abs(x) > 1.0) then
            ga=ga*r
            if (x < 0.0) ga=-pi/(x*ga*sin(pi*x))
         endif
      endif
      gamma = ga
      return
      end function gamma

! ----------------------------------------------------------------------------
! function PATH_INTEGRAL
! ----------------------------------------------------------------------------
      function path_integral(f,s,i1,i2)
      use m_mrgrnk
      use array_lib
      implicit none
!
! Purpose:
!   evalues the integral (f ds) between f(index=i1) and f(index=i2)
!   using the AVINT procedure
!
! Inputs:
!   [f]    functional values
!   [s]    abscissa values
!   [i1]   index of lower limit
!   [i2]   index of upper limit
!
! Returns:
!   result of path integral
!
! Notes:
!   [s] may be in forward or reverse numerical order
!
! Requires:
!   mrgrnk package
!
! Created:
!   02/02/06  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      real*8, intent(in), dimension(:) :: f,s
      integer, intent(in) :: i1, i2

! ---- OUTPUTS -----
      real*8 :: path_integral

! ----- INTERNAL -----
      real*8 :: sumo, deltah, val
      integer*4 :: nelm, j
      integer*4, dimension(i2-i1+1) :: idx
      real*8, dimension(i2-i1+1) :: f_rev, s_rev

      nelm = i2-i1+1
      if (nelm > 3) then
! JNSC
!         call mrgrnk(s(i1:i2),idx)
         call D_mrgrnk(s(i1:i2),idx)
         s_rev = s(idx)
         f_rev = f(idx)
         call avint(f_rev(i1:i2),s_rev(i1:i2),(i2-i1+1),
     1              s_rev(i1),s_rev(i2), val)
         path_integral = val
      else
         sumo = 0.
         do j=i1,i2
            deltah = abs(s(i1+1)-s(i1))
            sumo = sumo + f(j)*deltah
         enddo
         path_integral = sumo
      endif
  ! print *, sumo

      return
      end function path_integral

! ----------------------------------------------------------------------------
! subroutine AVINT
! ----------------------------------------------------------------------------
      subroutine avint ( ftab, xtab, ntab, a_in, b_in, result )
      implicit none
!
! Purpose:
!   estimate the integral of unevenly spaced data
!
! Inputs:
!   [ftab]     functional values
!   [xtab]     abscissa values
!   [ntab]     number of elements of [ftab] and [xtab]
!   [a]        lower limit of integration
!   [b]        upper limit of integration
!
! Outputs:
!   [result]   approximate value of integral
!
! Reference:
!   From SLATEC libraries, in public domain
!
!***********************************************************************
!
!  AVINT estimates the integral of unevenly spaced data.
!
!  Discussion:
!
!    The method uses overlapping parabolas and smoothing.
!
!  Modified:
!
!    30 October 2000
!    4 January 2008, A. Bodas-Salcedo. Error control for XTAB taken out of
!                    loop to allow vectorization.
!
!  Reference:
!
!    Philip Davis and Philip Rabinowitz,
!    Methods of Numerical Integration,
!    Blaisdell Publishing, 1967.
!
!    P E Hennion,
!    Algorithm 77,
!    Interpolation, Differentiation and Integration,
!    Communications of the Association for Computing Machinery,
!    Volume 5, page 96, 1962.
!
!  Parameters:
!
!    Input, real ( kind = 8 ) FTAB(NTAB), the function values,
!    FTAB(I) = F(XTAB(I)).
!
!    Input, real ( kind = 8 ) XTAB(NTAB), the abscissas at which the
!    function values are given.  The XTAB's must be distinct
!    and in ascending order.
!
!    Input, integer NTAB, the number of entries in FTAB and
!    XTAB.  NTAB must be at least 3.
!
!    Input, real ( kind = 8 ) A, the lower limit of integration.  A should
!    be, but need not be, near one endpoint of the interval
!    (X(1), X(NTAB)).
!
!    Input, real ( kind = 8 ) B, the upper limit of integration.  B should
!    be, but need not be, near one endpoint of the interval
!    (X(1), X(NTAB)).
!
!    Output, real ( kind = 8 ) RESULT, the approximate value of the integral.

      integer, intent(in) :: ntab

      integer,parameter :: KR8 = selected_real_kind(15,300)
      real ( kind = KR8 ), intent(in) :: a_in
      real ( kind = KR8 ) a
      real ( kind = KR8 ) atemp
      real ( kind = KR8 ), intent(in) :: b_in
      real ( kind = KR8 ) b
      real ( kind = KR8 ) btemp
      real ( kind = KR8 ) ca
      real ( kind = KR8 ) cb
      real ( kind = KR8 ) cc
      real ( kind = KR8 ) ctemp
      real ( kind = KR8 ), intent(in) :: ftab(ntab)
      integer i
      integer ihi
      integer ilo
      integer ind
      real ( kind = KR8 ), intent(out) :: result
      real ( kind = KR8 ) sum1
      real ( kind = KR8 ) syl
      real ( kind = KR8 ) term1
      real ( kind = KR8 ) term2
      real ( kind = KR8 ) term3
      real ( kind = KR8 ) x1
      real ( kind = KR8 ) x2
      real ( kind = KR8 ) x3
      real ( kind = KR8 ), intent(in) :: xtab(ntab)
      logical lerror

      lerror = .false.
      a = a_in
      b = b_in

      if ( ntab < 3 ) then
!         write ( 6, '(a)' ) ' '
!         write ( 6, '(a)' ) 'AVINT - Fatal error!'
!         write ( 6, '(a,i6)' ) '  NTAB is less than 3.  NTAB = ', ntab
!         stop
         CALL XIT('COSP', -2)
      end if

      do i = 2, ntab
         if ( xtab(i) <= xtab(i-1) ) then
            lerror = .true.
            exit
         end if
      end do

      if (lerror) then
!         write ( 6, '(a)' ) ' '
!         write ( 6, '(a)' ) 'AVINT - Fatal error!'
!         write ( 6, '(a)' ) '  XTAB(I) is not greater than XTAB(I-1).'
!         write ( 6, '(a,i6)' ) '  Here, I = ', i
!         write ( 6, '(a,g14.6)' ) '  XTAB(I-1) = ', xtab(i-1)
!         write ( 6, '(a,g14.6)' ) '  XTAB(I) =   ', xtab(i)
!         stop
         CALL XIT('COSP', -3)
      end if

      result = 0.0D+00

      if ( a == b ) then
         write ( *, '(a)' ) ' '
         write ( *, '(a)' ) 'AVINT - Warning!'
         write ( *, '(a)' ) '  A = B, integral=0.'
         return
      end if
!
!  If B < A, temporarily switch A and B, and store sign.
!
      if ( b < a ) then
         syl = b
         b = a
         a = syl
         ind = -1
      else
         syl = a
         ind = 1
      end if
!
!  Bracket A and B between XTAB(ILO) and XTAB(IHI).
!
      ilo = 1
      ihi = ntab

      do i = 1, ntab
         if ( a <= xtab(i) ) then
            exit
         end if
         ilo = ilo + 1
      end do

      ilo = max ( 2, ilo )
      ilo = min ( ilo, ntab - 1 )

      do i = 1, ntab
         if ( xtab(i) <= b ) then
            exit
         end if
         ihi = ihi - 1
      end do

      ihi = min ( ihi, ntab - 1 )
      ihi = max ( ilo, ihi - 1 )
!
!  Carry out approximate integration from XTAB(ILO) to XTAB(IHI).
!
      sum1 = 0.0D+00

      do i = ilo, ihi

         x1 = xtab(i-1)
         x2 = xtab(i)
         x3 = xtab(i+1)

         term1 = ftab(i-1) / ( ( x1 - x2 ) * ( x1 - x3 ) )
         term2 = ftab(i)   / ( ( x2 - x1 ) * ( x2 - x3 ) )
         term3 = ftab(i+1) / ( ( x3 - x1 ) * ( x3 - x2 ) )

         atemp = term1 + term2 + term3

          btemp = - ( x2 + x3 ) * term1
     2            - ( x1 + x3 ) * term2
     3            - ( x1 + x2 ) * term3

          ctemp = x2 * x3 * term1 + x1 * x3 * term2 + x1 * x2 * term3

          if ( i <= ilo ) then
             ca = atemp
             cb = btemp
             cc = ctemp
          else
             ca = 0.5D+00 * ( atemp + ca )
             cb = 0.5D+00 * ( btemp + cb )
             cc = 0.5D+00 * ( ctemp + cc )
          end if

          sum1 = sum1
     1         + ca * ( x2**3 - syl**3 ) / 3.0D+00
     2         + cb * 0.5D+00 * ( x2**2 - syl**2 )
     3         + cc * ( x2 - syl )

          ca = atemp
          cb = btemp
          cc = ctemp

          syl = x2

       end do

       result = sum1
     1        + ca * ( b**3 - syl**3 ) / 3.0D+00
     2        + cb * 0.5D+00 * ( b**2 - syl**2 )
     3        + cc * ( b - syl )
!
!  Restore original values of A and B, reverse sign of integral
!  because of earlier switch.
!
       if ( ind /= 1 ) then
          ind = 1
          syl = b
          b = a
          a = syl
          result = -result
       end if

       return
       end subroutine avint

      end module math_lib


      module optics_lib
      implicit none

      contains

! ----------------------------------------------------------------------------
! subroutine M_WAT
! ----------------------------------------------------------------------------
      subroutine m_wat(freq, tk, n_r, n_i)
      implicit none
!
! Purpose:
!   compute complex index of refraction of liquid water
!
! Inputs:
!   [freq]    frequency (GHz)
!   [tk]       temperature (K)
!
! Outputs:
!   [n_r]     real part index of refraction
!   [n_i]     imaginary part index of refraction
!
! Reference:
!   Based on the work of Ray (1972)
!
! Coded:
!   03/22/05  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      real*8, intent(in) :: freq,tk

! ----- OUTPUTS -----
      real*8, intent(out) :: n_r, n_i

! ----- INTERNAL -----
      real*8 ld,es,ei,a,ls,sg,tm1,cos1,sin1
      real*8 e_r,e_i
      real*8 pi
      real*8 tc
      complex*16 e_comp, sq

      tc = tk - 273.15

      ld = 100.*2.99792458E8/(freq*1E9)
      es = 78.54*(1-(4.579E-3*(tc-25.)+1.19E-5*(tc-25.)**2
     1   - 2.8E-8*(tc-25.)**3))
      ei = 5.27137+0.021647*tc-0.00131198*tc**2
      a = -(16.8129/(tc+273.))+0.0609265
      ls = 0.00033836*exp(2513.98/(tc+273.))
      sg = 12.5664E8

      tm1 = (ls/ld)**(1-a)
      pi = acos(-1.D0)
      cos1 = cos(0.5*a*pi)
      sin1 = sin(0.5*a*pi)

      e_r = ei + (((es-ei)*(1.+tm1*sin1))/(1.+2*tm1*sin1+tm1**2))
      e_i = (((es-ei)*tm1*cos1)/(1.+2*tm1*sin1+tm1**2))
     1    +((sg*ld)/1.885E11)

      e_comp = dcmplx(e_r,e_i)
      sq = sqrt(e_comp)

      n_r = real(sq)
      n_i = aimag(sq)

      return
      end subroutine m_wat

! ----------------------------------------------------------------------------
! subroutine M_ICE
! ----------------------------------------------------------------------------
      subroutine m_ice(freq,t,n_r,n_i)
      implicit none
!
! Purpose:
!   compute complex index of refraction of ice
!
! Inputs:
!   [freq]    frequency (GHz)
!   [t]       temperature (K)
!
! Outputs:
!   [n_r]     real part index of refraction
!   [n_i]     imaginary part index of refraction
!
! Reference:
!    Fortran 90 port from IDL of REFICE by Stephen G. Warren
!
! Modified:
!   05/31/05  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      real*8, intent(in) :: freq, t

! ----- OUTPUTS -----
      real*8, intent(out) :: n_r,n_i

! Parameters:
      integer*2 :: i,lt1,lt2,nwl,nwlt
      parameter(nwl=468,nwlt=62)

      real*8 :: alam,cutice,pi,t1,t2,wlmax,wlmin,
     1          x,x1,x2,y,y1,y2,ylo,yhi,tk

      real*8 ::
     1 tabim(nwl),tabimt(nwlt,4),tabre(nwl),tabret(nwlt,4),temref(4),
     2 wl(nwl),wlt(nwlt)

! Defines wavelength dependent complex index of refraction for ice.
! Allowable wavelength range extends from 0.045 microns to 8.6 meter
! temperature dependence only considered beyond 167 microns.
!
! interpolation is done     n_r  vs. log(xlam)
!                           n_r  vs.        t
!                       log(n_i) vs. log(xlam)
!                       log(n_i) vs.        t
!
! Stephen G. Warren - 1983
! Dept. of Atmospheric Sciences
! University of Washington
! Seattle, Wa  98195
!
! Based on
!
!    Warren,S.G.,1984.
!    Optical constants of ice from the ultraviolet to the microwave.
!    Applied Optics,23,1206-1225
!
! Reference temperatures are -1.0,-5.0,-20.0, and -60.0 deg C

      data temref/272.16,268.16,253.16,213.16/

      data wlmin,wlmax/0.045,8.6e6/
      data cutice/167.0/

      data (wl(i),i=1,114)/
     +0.4430e-01,0.4510e-01,0.4590e-01,0.4680e-01,0.4770e-01,0.4860e-01,
     +0.4960e-01,0.5060e-01,0.5170e-01,0.5280e-01,0.5390e-01,0.5510e-01,
     +0.5640e-01,0.5770e-01,0.5900e-01,0.6050e-01,0.6200e-01,0.6360e-01,
     +0.6530e-01,0.6700e-01,0.6890e-01,0.7080e-01,0.7290e-01,0.7380e-01,
     +0.7510e-01,0.7750e-01,0.8000e-01,0.8270e-01,0.8550e-01,0.8860e-01,
     +0.9180e-01,0.9300e-01,0.9540e-01,0.9920e-01,0.1033e+00,0.1078e+00,
     +0.1100e+00,0.1127e+00,0.1140e+00,0.1181e+00,0.1210e+00,0.1240e+00,
     +0.1272e+00,0.1295e+00,0.1305e+00,0.1319e+00,0.1333e+00,0.1348e+00,
     +0.1362e+00,0.1370e+00,0.1378e+00,0.1387e+00,0.1393e+00,0.1409e+00,
     +0.1425e+00,0.1435e+00,0.1442e+00,0.1450e+00,0.1459e+00,0.1468e+00,
     +0.1476e+00,0.1480e+00,0.1485e+00,0.1494e+00,0.1512e+00,0.1531e+00,
     +0.1540e+00,0.1550e+00,0.1569e+00,0.1580e+00,0.1589e+00,0.1610e+00,
     +0.1625e+00,0.1648e+00,0.1669e+00,0.1692e+00,0.1713e+00,0.1737e+00,
     +0.1757e+00,0.1779e+00,0.1802e+00,0.1809e+00,0.1821e+00,0.1833e+00,
     +0.1843e+00,0.1850e+00,0.1860e+00,0.1870e+00,0.1880e+00,0.1890e+00,
     +0.1900e+00,0.1910e+00,0.1930e+00,0.1950e+00,0.2100e+00,0.2500e+00,
     +0.3000e+00,0.3500e+00,0.4000e+00,0.4100e+00,0.4200e+00,0.4300e+00,
     +0.4400e+00,0.4500e+00,0.4600e+00,0.4700e+00,0.4800e+00,0.4900e+00,
     +0.5000e+00,0.5100e+00,0.5200e+00,0.5300e+00,0.5400e+00,0.5500e+00/
      data (wl(i),i=115,228)/
     +0.5600e+00,0.5700e+00,0.5800e+00,0.5900e+00,0.6000e+00,0.6100e+00,
     +0.6200e+00,0.6300e+00,0.6400e+00,0.6500e+00,0.6600e+00,0.6700e+00,
     +0.6800e+00,0.6900e+00,0.7000e+00,0.7100e+00,0.7200e+00,0.7300e+00,
     +0.7400e+00,0.7500e+00,0.7600e+00,0.7700e+00,0.7800e+00,0.7900e+00,
     +0.8000e+00,0.8100e+00,0.8200e+00,0.8300e+00,0.8400e+00,0.8500e+00,
     +0.8600e+00,0.8700e+00,0.8800e+00,0.8900e+00,0.9000e+00,0.9100e+00,
     +0.9200e+00,0.9300e+00,0.9400e+00,0.9500e+00,0.9600e+00,0.9700e+00,
     +0.9800e+00,0.9900e+00,0.1000e+01,0.1010e+01,0.1020e+01,0.1030e+01,
     +0.1040e+01,0.1050e+01,0.1060e+01,0.1070e+01,0.1080e+01,0.1090e+01,
     +0.1100e+01,0.1110e+01,0.1120e+01,0.1130e+01,0.1140e+01,0.1150e+01,
     +0.1160e+01,0.1170e+01,0.1180e+01,0.1190e+01,0.1200e+01,0.1210e+01,
     +0.1220e+01,0.1230e+01,0.1240e+01,0.1250e+01,0.1260e+01,0.1270e+01,
     +0.1280e+01,0.1290e+01,0.1300e+01,0.1310e+01,0.1320e+01,0.1330e+01,
     +0.1340e+01,0.1350e+01,0.1360e+01,0.1370e+01,0.1380e+01,0.1390e+01,
     +0.1400e+01,0.1410e+01,0.1420e+01,0.1430e+01,0.1440e+01,0.1449e+01,
     +0.1460e+01,0.1471e+01,0.1481e+01,0.1493e+01,0.1504e+01,0.1515e+01,
     +0.1527e+01,0.1538e+01,0.1563e+01,0.1587e+01,0.1613e+01,0.1650e+01,
     +0.1680e+01,0.1700e+01,0.1730e+01,0.1760e+01,0.1800e+01,0.1830e+01,
     +0.1840e+01,0.1850e+01,0.1855e+01,0.1860e+01,0.1870e+01,0.1890e+01/
      data (wl(i),i=229,342)/
     +0.1905e+01,0.1923e+01,0.1942e+01,0.1961e+01,0.1980e+01,0.2000e+01,
     +0.2020e+01,0.2041e+01,0.2062e+01,0.2083e+01,0.2105e+01,0.2130e+01,
     +0.2150e+01,0.2170e+01,0.2190e+01,0.2220e+01,0.2240e+01,0.2245e+01,
     +0.2250e+01,0.2260e+01,0.2270e+01,0.2290e+01,0.2310e+01,0.2330e+01,
     +0.2350e+01,0.2370e+01,0.2390e+01,0.2410e+01,0.2430e+01,0.2460e+01,
     +0.2500e+01,0.2520e+01,0.2550e+01,0.2565e+01,0.2580e+01,0.2590e+01,
     +0.2600e+01,0.2620e+01,0.2675e+01,0.2725e+01,0.2778e+01,0.2817e+01,
     +0.2833e+01,0.2849e+01,0.2865e+01,0.2882e+01,0.2899e+01,0.2915e+01,
     +0.2933e+01,0.2950e+01,0.2967e+01,0.2985e+01,0.3003e+01,0.3021e+01,
     +0.3040e+01,0.3058e+01,0.3077e+01,0.3096e+01,0.3115e+01,0.3135e+01,
     +0.3155e+01,0.3175e+01,0.3195e+01,0.3215e+01,0.3236e+01,0.3257e+01,
     +0.3279e+01,0.3300e+01,0.3322e+01,0.3345e+01,0.3367e+01,0.3390e+01,
     +0.3413e+01,0.3436e+01,0.3460e+01,0.3484e+01,0.3509e+01,0.3534e+01,
     +0.3559e+01,0.3624e+01,0.3732e+01,0.3775e+01,0.3847e+01,0.3969e+01,
     +0.4099e+01,0.4239e+01,0.4348e+01,0.4387e+01,0.4444e+01,0.4505e+01,
     +0.4547e+01,0.4560e+01,0.4580e+01,0.4719e+01,0.4904e+01,0.5000e+01,
     +0.5100e+01,0.5200e+01,0.5263e+01,0.5400e+01,0.5556e+01,0.5714e+01,
     +0.5747e+01,0.5780e+01,0.5814e+01,0.5848e+01,0.5882e+01,0.6061e+01,
     +0.6135e+01,0.6250e+01,0.6289e+01,0.6329e+01,0.6369e+01,0.6410e+01/
      data (wl(i),i=343,456)/
     +0.6452e+01,0.6494e+01,0.6579e+01,0.6667e+01,0.6757e+01,0.6897e+01,
     +0.7042e+01,0.7143e+01,0.7246e+01,0.7353e+01,0.7463e+01,0.7576e+01,
     +0.7692e+01,0.7812e+01,0.7937e+01,0.8065e+01,0.8197e+01,0.8333e+01,
     +0.8475e+01,0.8696e+01,0.8929e+01,0.9091e+01,0.9259e+01,0.9524e+01,
     +0.9804e+01,0.1000e+02,0.1020e+02,0.1031e+02,0.1042e+02,0.1053e+02,
     +0.1064e+02,0.1075e+02,0.1087e+02,0.1100e+02,0.1111e+02,0.1136e+02,
     +0.1163e+02,0.1190e+02,0.1220e+02,0.1250e+02,0.1282e+02,0.1299e+02,
     +0.1316e+02,0.1333e+02,0.1351e+02,0.1370e+02,0.1389e+02,0.1408e+02,
     +0.1429e+02,0.1471e+02,0.1515e+02,0.1538e+02,0.1563e+02,0.1613e+02,
     +0.1639e+02,0.1667e+02,0.1695e+02,0.1724e+02,0.1818e+02,0.1887e+02,
     +0.1923e+02,0.1961e+02,0.2000e+02,0.2041e+02,0.2083e+02,0.2222e+02,
     +0.2260e+02,0.2305e+02,0.2360e+02,0.2460e+02,0.2500e+02,0.2600e+02,
     +0.2857e+02,0.3100e+02,0.3333e+02,0.3448e+02,0.3564e+02,0.3700e+02,
     +0.3824e+02,0.3960e+02,0.4114e+02,0.4276e+02,0.4358e+02,0.4458e+02,
     +0.4550e+02,0.4615e+02,0.4671e+02,0.4736e+02,0.4800e+02,0.4878e+02,
     +0.5003e+02,0.5128e+02,0.5275e+02,0.5350e+02,0.5424e+02,0.5500e+02,
     +0.5574e+02,0.5640e+02,0.5700e+02,0.5746e+02,0.5840e+02,0.5929e+02,
     +0.6000e+02,0.6100e+02,0.6125e+02,0.6250e+02,0.6378e+02,0.6467e+02,
     +0.6558e+02,0.6655e+02,0.6760e+02,0.6900e+02,0.7053e+02,0.7300e+02/
      data (wl(i),i=457,468)/
     +0.7500e+02,0.7629e+02,0.8000e+02,0.8297e+02,0.8500e+02,0.8680e+02,
     +0.9080e+02,0.9517e+02,0.1000e+03,0.1200e+03,0.1500e+03,0.1670e+03/
      data  wlt/
     +                                 0.1670e+03,0.1778e+03,0.1884e+03,
     +0.1995e+03,0.2113e+03,0.2239e+03,0.2371e+03,0.2512e+03,0.2661e+03,
     +0.2818e+03,0.2985e+03,0.3162e+03,0.3548e+03,0.3981e+03,0.4467e+03,
     +0.5012e+03,0.5623e+03,0.6310e+03,0.7943e+03,0.1000e+04,0.1259e+04,
     +0.2500e+04,0.5000e+04,0.1000e+05,0.2000e+05,0.3200e+05,0.3500e+05,
     +0.4000e+05,0.4500e+05,0.5000e+05,0.6000e+05,0.7000e+05,0.9000e+05,
     +0.1110e+06,0.1200e+06,0.1300e+06,0.1400e+06,0.1500e+06,0.1600e+06,
     +0.1700e+06,0.1800e+06,0.2000e+06,0.2500e+06,0.2900e+06,0.3200e+06,
     +0.3500e+06,0.3800e+06,0.4000e+06,0.4500e+06,0.5000e+06,0.6000e+06,
     +0.6400e+06,0.6800e+06,0.7200e+06,0.7600e+06,0.8000e+06,0.8400e+06,
     +0.9000e+06,0.1000e+07,0.2000e+07,0.5000e+07,0.8600e+07/
      data (tabre(i),i=1,114)/
     +   0.83441,   0.83676,   0.83729,   0.83771,   0.83827,   0.84038,
     +   0.84719,   0.85522,   0.86047,   0.86248,   0.86157,   0.86093,
     +   0.86419,   0.86916,   0.87764,   0.89296,   0.91041,   0.93089,
     +   0.95373,   0.98188,   1.02334,   1.06735,   1.11197,   1.13134,
     +   1.15747,   1.20045,   1.23840,   1.27325,   1.32157,   1.38958,
     +   1.41644,   1.40906,   1.40063,   1.40169,   1.40934,   1.40221,
     +   1.39240,   1.38424,   1.38075,   1.38186,   1.39634,   1.40918,
     +   1.40256,   1.38013,   1.36303,   1.34144,   1.32377,   1.30605,
     +   1.29054,   1.28890,   1.28931,   1.30190,   1.32025,   1.36302,
     +   1.41872,   1.45834,   1.49028,   1.52128,   1.55376,   1.57782,
     +   1.59636,   1.60652,   1.61172,   1.61919,   1.62522,   1.63404,
     +   1.63689,   1.63833,   1.63720,   1.63233,   1.62222,   1.58269,
     +   1.55635,   1.52453,   1.50320,   1.48498,   1.47226,   1.45991,
     +   1.45115,   1.44272,   1.43498,   1.43280,   1.42924,   1.42602,
     +   1.42323,   1.42143,   1.41897,   1.41660,   1.41434,   1.41216,
     +   1.41006,   1.40805,   1.40423,   1.40067,   1.38004,   1.35085,
     +   1.33394,   1.32492,   1.31940,   1.31854,   1.31775,   1.31702,
     +   1.31633,   1.31569,   1.31509,   1.31452,   1.31399,   1.31349,
     +   1.31302,   1.31257,   1.31215,   1.31175,   1.31136,   1.31099/
      data (tabre(i),i=115,228)/
     +   1.31064,   1.31031,   1.30999,   1.30968,   1.30938,   1.30909,
     +   1.30882,   1.30855,   1.30829,   1.30804,   1.30780,   1.30756,
     +   1.30733,   1.30710,   1.30688,   1.30667,   1.30646,   1.30625,
     +   1.30605,   1.30585,   1.30566,   1.30547,   1.30528,   1.30509,
     +   1.30491,   1.30473,   1.30455,   1.30437,   1.30419,   1.30402,
     +   1.30385,   1.30367,   1.30350,   1.30333,   1.30316,   1.30299,
     +   1.30283,   1.30266,   1.30249,   1.30232,   1.30216,   1.30199,
     +   1.30182,   1.30166,   1.30149,   1.30132,   1.30116,   1.30099,
     +   1.30082,   1.30065,   1.30048,   1.30031,   1.30014,   1.29997,
     +   1.29979,   1.29962,   1.29945,   1.29927,   1.29909,   1.29891,
     +   1.29873,   1.29855,   1.29837,   1.29818,   1.29800,   1.29781,
     +   1.29762,   1.29743,   1.29724,   1.29705,   1.29686,   1.29666,
     +   1.29646,   1.29626,   1.29605,   1.29584,   1.29563,   1.29542,
     +   1.29521,   1.29499,   1.29476,   1.29453,   1.29430,   1.29406,
     +   1.29381,   1.29355,   1.29327,   1.29299,   1.29272,   1.29252,
     +   1.29228,   1.29205,   1.29186,   1.29167,   1.29150,   1.29130,
     +   1.29106,   1.29083,   1.29025,   1.28962,   1.28891,   1.28784,
     +   1.28689,   1.28623,   1.28521,   1.28413,   1.28261,   1.28137,
     +   1.28093,   1.28047,   1.28022,   1.27998,   1.27948,   1.27849/
      data (tabre(i),i=229,342)/
     +   1.27774,   1.27691,   1.27610,   1.27535,   1.27471,   1.27404,
     +   1.27329,   1.27240,   1.27139,   1.27029,   1.26901,   1.26736,
     +   1.26591,   1.26441,   1.26284,   1.26036,   1.25860,   1.25815,
     +   1.25768,   1.25675,   1.25579,   1.25383,   1.25179,   1.24967,
     +   1.24745,   1.24512,   1.24266,   1.24004,   1.23725,   1.23270,
     +   1.22583,   1.22198,   1.21548,   1.21184,   1.20790,   1.20507,
     +   1.20209,   1.19566,   1.17411,   1.14734,   1.10766,   1.06739,
     +   1.04762,   1.02650,   1.00357,   0.98197,   0.96503,   0.95962,
     +   0.97269,   0.99172,   1.00668,   1.02186,   1.04270,   1.07597,
     +   1.12954,   1.21267,   1.32509,   1.42599,   1.49656,   1.55095,
     +   1.59988,   1.63631,   1.65024,   1.64278,   1.62691,   1.61284,
     +   1.59245,   1.57329,   1.55770,   1.54129,   1.52654,   1.51139,
     +   1.49725,   1.48453,   1.47209,   1.46125,   1.45132,   1.44215,
     +   1.43366,   1.41553,   1.39417,   1.38732,   1.37735,   1.36448,
     +   1.35414,   1.34456,   1.33882,   1.33807,   1.33847,   1.34053,
     +   1.34287,   1.34418,   1.34634,   1.34422,   1.33453,   1.32897,
     +   1.32333,   1.31800,   1.31432,   1.30623,   1.29722,   1.28898,
     +   1.28730,   1.28603,   1.28509,   1.28535,   1.28813,   1.30156,
     +   1.30901,   1.31720,   1.31893,   1.32039,   1.32201,   1.32239/
      data (tabre(i),i=343,456)/
     +   1.32149,   1.32036,   1.31814,   1.31705,   1.31807,   1.31953,
     +   1.31933,   1.31896,   1.31909,   1.31796,   1.31631,   1.31542,
     +   1.31540,   1.31552,   1.31455,   1.31193,   1.30677,   1.29934,
     +  1.29253,   1.28389,   1.27401,   1.26724,   1.25990,   1.24510,
     +   1.22241,   1.19913,   1.17150,   1.15528,   1.13700,   1.11808,
     +   1.10134,   1.09083,   1.08734,   1.09254,   1.10654,   1.14779,
     +   1.20202,   1.25825,   1.32305,   1.38574,   1.44478,   1.47170,
     +   1.49619,   1.51652,   1.53328,   1.54900,   1.56276,   1.57317,
     +   1.58028,   1.57918,   1.56672,   1.55869,   1.55081,   1.53807,
     +   1.53296,   1.53220,   1.53340,   1.53289,   1.51705,   1.50097,
     +   1.49681,   1.49928,   1.50153,   1.49856,   1.49053,   1.46070,
     +   1.45182,   1.44223,   1.43158,   1.41385,   1.40676,   1.38955,
     +   1.34894,   1.31039,   1.26420,   1.23656,   1.21663,   1.20233,
     +   1.19640,   1.19969,   1.20860,   1.22173,   1.24166,   1.28175,
     +   1.32784,   1.38657,   1.46486,   1.55323,   1.60379,   1.61877,
     +   1.62963,   1.65712,   1.69810,   1.72065,   1.74865,   1.76736,
     +   1.76476,   1.75011,   1.72327,   1.68490,   1.62398,   1.59596,
     +   1.58514,   1.59917,   1.61405,   1.66625,   1.70663,   1.73713,
     +   1.76860,   1.80343,   1.83296,   1.85682,   1.87411,   1.89110/
      data (tabre(i),i=457,468)/
     +   1.89918,   1.90432,   1.90329,   1.88744,   1.87499,   1.86702,
     +   1.85361,   1.84250,   1.83225,   1.81914,   1.82268,   1.82961/
      data (tabret(i,1),i=1,nwlt)/
     +                                    1.82961,   1.83258,   1.83149,
     +   1.82748,   1.82224,   1.81718,   1.81204,   1.80704,   1.80250,
     +   1.79834,   1.79482,   1.79214,   1.78843,   1.78601,   1.78434,
     +   1.78322,   1.78248,   1.78201,   1.78170,   1.78160,   1.78190,
     +   1.78300,   1.78430,   1.78520,   1.78620,   1.78660,   1.78680,
     +   1.78690,   1.78700,   1.78700,   1.78710,   1.78710,   1.78720,
     +   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,
     +   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,
     +   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,
     +   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,   1.78720,
     +   1.78720,   1.78720,   1.78720,   1.78720,   1.78800/
      data (tabret(i,2),i=1,nwlt)/
     +                         1.82961,   1.83258,   1.83149,   1.82748,
     +   1.82224,   1.81718,   1.81204,   1.80704,   1.80250,   1.79834,
     +   1.79482,   1.79214,   1.78843,   1.78601,   1.78434,   1.78322,
     +   1.78248,   1.78201,   1.78170,   1.78160,   1.78190,   1.78300,
     +   1.78430,   1.78520,   1.78610,   1.78630,   1.78640,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,   1.78650,
     +   1.78650,   1.78650,   1.78650,   1.78720/
      data(tabret(i,3),i=1,nwlt)/
     +              1.82961,   1.83258,   1.83149,   1.82748,   1.82224,
     +   1.81718,   1.81204,   1.80704,   1.80250,   1.79834,   1.79482,
     +   1.79214,   1.78843,   1.78601,   1.78434,   1.78322,   1.78248,
     +   1.78201,   1.78160,   1.78140,   1.78160,   1.78220,   1.78310,
     +   1.78380,   1.78390,   1.78400,   1.78400,   1.78400,   1.78400,
     +   1.78400,   1.78390,   1.78380,   1.78370,   1.78370,   1.78370,
     +   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,
     +   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,
     +   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,
     +   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,   1.78370,
     +   1.78370,   1.78400,   1.78450/
      data (tabret(i,4),i=1,nwlt)/
     +   1.82961,   1.83258,   1.83149,   1.82748,   1.82224,   1.81718,
     +   1.81204,   1.80704,   1.80250,   1.79834,   1.79482,   1.79214,
     +   1.78843,   1.78601,   1.78434,   1.78322,   1.78248,   1.78201,
     +   1.78150,   1.78070,   1.78010,   1.77890,   1.77790,   1.77730,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,   1.77720,
     +   1.77720,   1.77800/
      data(tabim(i),i=1,114)/
     +0.1640e+00,0.1730e+00,0.1830e+00,0.1950e+00,0.2080e+00,0.2230e+00,
     +0.2400e+00,0.2500e+00,0.2590e+00,0.2680e+00,0.2790e+00,0.2970e+00,
     +0.3190e+00,0.3400e+00,0.3660e+00,0.3920e+00,0.4160e+00,0.4400e+00,
     +0.4640e+00,0.4920e+00,0.5170e+00,0.5280e+00,0.5330e+00,0.5340e+00,
     +0.5310e+00,0.5240e+00,0.5100e+00,0.5000e+00,0.4990e+00,0.4680e+00,
     +0.3800e+00,0.3600e+00,0.3390e+00,0.3180e+00,0.2910e+00,0.2510e+00,
     +0.2440e+00,0.2390e+00,0.2390e+00,0.2440e+00,0.2470e+00,0.2240e+00,
     +0.1950e+00,0.1740e+00,0.1720e+00,0.1800e+00,0.1940e+00,0.2130e+00,
     +0.2430e+00,0.2710e+00,0.2890e+00,0.3340e+00,0.3440e+00,0.3820e+00,
     +0.4010e+00,0.4065e+00,0.4050e+00,0.3890e+00,0.3770e+00,0.3450e+00,
     +0.3320e+00,0.3150e+00,0.2980e+00,0.2740e+00,0.2280e+00,0.1980e+00,
     +0.1720e+00,0.1560e+00,0.1100e+00,0.8300e-01,0.5800e-01,0.2200e-01,
     +0.1000e-01,0.3000e-02,0.1000e-02,0.3000e-03,0.1000e-03,0.3000e-04,
     +0.1000e-04,0.3000e-05,0.1000e-05,0.7000e-06,0.4000e-06,0.2000e-06,
     +0.1000e-06,0.6377e-07,0.3750e-07,0.2800e-07,0.2400e-07,0.2200e-07,
     +0.1900e-07,0.1750e-07,0.1640e-07,0.1590e-07,0.1325e-07,0.8623e-08,
     +0.5504e-08,0.3765e-08,0.2710e-08,0.2510e-08,0.2260e-08,0.2080e-08,
     +0.1910e-08,0.1540e-08,0.1530e-08,0.1550e-08,0.1640e-08,0.1780e-08,
     +0.1910e-08,0.2140e-08,0.2260e-08,0.2540e-08,0.2930e-08,0.3110e-08/
      data(tabim(i),i=115,228)/
     +0.3290e-08,0.3520e-08,0.4040e-08,0.4880e-08,0.5730e-08,0.6890e-08,
     +0.8580e-08,0.1040e-07,0.1220e-07,0.1430e-07,0.1660e-07,0.1890e-07,
     +0.2090e-07,0.2400e-07,0.2900e-07,0.3440e-07,0.4030e-07,0.4300e-07,
     +0.4920e-07,0.5870e-07,0.7080e-07,0.8580e-07,0.1020e-06,0.1180e-06,
     +0.1340e-06,0.1400e-06,0.1430e-06,0.1450e-06,0.1510e-06,0.1830e-06,
     +0.2150e-06,0.2650e-06,0.3350e-06,0.3920e-06,0.4200e-06,0.4440e-06,
     +0.4740e-06,0.5110e-06,0.5530e-06,0.6020e-06,0.7550e-06,0.9260e-06,
     +0.1120e-05,0.1330e-05,0.1620e-05,0.2000e-05,0.2250e-05,0.2330e-05,
     +0.2330e-05,0.2170e-05,0.1960e-05,0.1810e-05,0.1740e-05,0.1730e-05,
     +0.1700e-05,0.1760e-05,0.1820e-05,0.2040e-05,0.2250e-05,0.2290e-05,
     +0.3040e-05,0.3840e-05,0.4770e-05,0.5760e-05,0.6710e-05,0.8660e-05,
     +0.1020e-04,0.1130e-04,0.1220e-04,0.1290e-04,0.1320e-04,0.1350e-04,
     +0.1330e-04,0.1320e-04,0.1320e-04,0.1310e-04,0.1320e-04,0.1320e-04,
     +0.1340e-04,0.1390e-04,0.1420e-04,0.1480e-04,0.1580e-04,0.1740e-04,
     +0.1980e-04,0.2500e-04,0.5400e-04,0.1040e-03,0.2030e-03,0.2708e-03,
     +0.3511e-03,0.4299e-03,0.5181e-03,0.5855e-03,0.5899e-03,0.5635e-03,
     +0.5480e-03,0.5266e-03,0.4394e-03,0.3701e-03,0.3372e-03,0.2410e-03,
     +0.1890e-03,0.1660e-03,0.1450e-03,0.1280e-03,0.1030e-03,0.8600e-04,
     +0.8220e-04,0.8030e-04,0.8500e-04,0.9900e-04,0.1500e-03,0.2950e-03/
      data(tabim(i),i=229,342)/
     +0.4687e-03,0.7615e-03,0.1010e-02,0.1313e-02,0.1539e-02,0.1588e-02,
     +0.1540e-02,0.1412e-02,0.1244e-02,0.1068e-02,0.8414e-03,0.5650e-03,
     +0.4320e-03,0.3500e-03,0.2870e-03,0.2210e-03,0.2030e-03,0.2010e-03,
     +0.2030e-03,0.2140e-03,0.2320e-03,0.2890e-03,0.3810e-03,0.4620e-03,
     +0.5480e-03,0.6180e-03,0.6800e-03,0.7300e-03,0.7820e-03,0.8480e-03,
     +0.9250e-03,0.9200e-03,0.8920e-03,0.8700e-03,0.8900e-03,0.9300e-03,
     +0.1010e-02,0.1350e-02,0.3420e-02,0.7920e-02,0.2000e-01,0.3800e-01,
     +0.5200e-01,0.6800e-01,0.9230e-01,0.1270e+00,0.1690e+00,0.2210e+00,
     +0.2760e+00,0.3120e+00,0.3470e+00,0.3880e+00,0.4380e+00,0.4930e+00,
     +0.5540e+00,0.6120e+00,0.6250e+00,0.5930e+00,0.5390e+00,0.4910e+00,
     +0.4380e+00,0.3720e+00,0.3000e+00,0.2380e+00,0.1930e+00,0.1580e+00,
     +0.1210e+00,0.1030e+00,0.8360e-01,0.6680e-01,0.5400e-01,0.4220e-01,
     +0.3420e-01,0.2740e-01,0.2200e-01,0.1860e-01,0.1520e-01,0.1260e-01,
     +0.1060e-01,0.8020e-02,0.6850e-02,0.6600e-02,0.6960e-02,0.9160e-02,
     +0.1110e-01,0.1450e-01,0.2000e-01,0.2300e-01,0.2600e-01,0.2900e-01,
     +0.2930e-01,0.3000e-01,0.2850e-01,0.1730e-01,0.1290e-01,0.1200e-01,
     +0.1250e-01,0.1340e-01,0.1400e-01,0.1750e-01,0.2400e-01,0.3500e-01,
     +0.3800e-01,0.4200e-01,0.4600e-01,0.5200e-01,0.5700e-01,0.6900e-01,
     +0.7000e-01,0.6700e-01,0.6500e-01,0.6400e-01,0.6200e-01,0.5900e-01/
      data(tabim(i),i=343,456)/
     +0.5700e-01,0.5600e-01,0.5500e-01,0.5700e-01,0.5800e-01,0.5700e-01,
     +0.5500e-01,0.5500e-01,0.5400e-01,0.5200e-01,0.5200e-01,0.5200e-01,
     +0.5200e-01,0.5000e-01,0.4700e-01,0.4300e-01,0.3900e-01,0.3700e-01,
     +0.3900e-01,0.4000e-01,0.4200e-01,0.4400e-01,0.4500e-01,0.4600e-01,
     +0.4700e-01,0.5100e-01,0.6500e-01,0.7500e-01,0.8800e-01,0.1080e+00,
     +0.1340e+00,0.1680e+00,0.2040e+00,0.2480e+00,0.2800e+00,0.3410e+00,
     +0.3790e+00,0.4090e+00,0.4220e+00,0.4220e+00,0.4030e+00,0.3890e+00,
     +0.3740e+00,0.3540e+00,0.3350e+00,0.3150e+00,0.2940e+00,0.2710e+00,
     +0.2460e+00,0.1980e+00,0.1640e+00,0.1520e+00,0.1420e+00,0.1280e+00,
     +0.1250e+00,0.1230e+00,0.1160e+00,0.1070e+00,0.7900e-01,0.7200e-01,
     +0.7600e-01,0.7500e-01,0.6700e-01,0.5500e-01,0.4500e-01,0.2900e-01,
     +0.2750e-01,0.2700e-01,0.2730e-01,0.2890e-01,0.3000e-01,0.3400e-01,
     +0.5300e-01,0.7550e-01,0.1060e+00,0.1350e+00,0.1761e+00,0.2229e+00,
     +0.2746e+00,0.3280e+00,0.3906e+00,0.4642e+00,0.5247e+00,0.5731e+00,
     +0.6362e+00,0.6839e+00,0.7091e+00,0.6790e+00,0.6250e+00,0.5654e+00,
     +0.5433e+00,0.5292e+00,0.5070e+00,0.4883e+00,0.4707e+00,0.4203e+00,
     +0.3771e+00,0.3376e+00,0.3056e+00,0.2835e+00,0.3170e+00,0.3517e+00,
     +0.3902e+00,0.4509e+00,0.4671e+00,0.4779e+00,0.4890e+00,0.4899e+00,
     +0.4873e+00,0.4766e+00,0.4508e+00,0.4193e+00,0.3880e+00,0.3433e+00/
      data(tabim(i),i=457,468)/
     +0.3118e+00,0.2935e+00,0.2350e+00,0.1981e+00,0.1865e+00,0.1771e+00,
     +0.1620e+00,0.1490e+00,0.1390e+00,0.1200e+00,0.9620e-01,0.8300e-01/
      data(tabimt(i,1),i=1,nwlt)/
     +                                 0.8300e-01,0.6900e-01,0.5700e-01,
     +0.4560e-01,0.3790e-01,0.3140e-01,0.2620e-01,0.2240e-01,0.1960e-01,
     +0.1760e-01,0.1665e-01,0.1620e-01,0.1550e-01,0.1470e-01,0.1390e-01,
     +0.1320e-01,0.1250e-01,0.1180e-01,0.1060e-01,0.9540e-02,0.8560e-02,
     +0.6210e-02,0.4490e-02,0.3240e-02,0.2340e-02,0.1880e-02,0.1740e-02,
     +0.1500e-02,0.1320e-02,0.1160e-02,0.8800e-03,0.6950e-03,0.4640e-03,
     +0.3400e-03,0.3110e-03,0.2940e-03,0.2790e-03,0.2700e-03,0.2640e-03,
     +0.2580e-03,0.2520e-03,0.2490e-03,0.2540e-03,0.2640e-03,0.2740e-03,
     +0.2890e-03,0.3050e-03,0.3150e-03,0.3460e-03,0.3820e-03,0.4620e-03,
     +0.5000e-03,0.5500e-03,0.5950e-03,0.6470e-03,0.6920e-03,0.7420e-03,
     +0.8200e-03,0.9700e-03,0.1950e-02,0.5780e-02,0.9700e-02/
      data(tabimt(i,2),i=1,nwlt)/
     +                      0.8300e-01,0.6900e-01,0.5700e-01,0.4560e-01,
     +0.3790e-01,0.3140e-01,0.2620e-01,0.2240e-01,0.1960e-01,0.1760e-01,
     +0.1665e-01,0.1600e-01,0.1500e-01,0.1400e-01,0.1310e-01,0.1230e-01,
     +0.1150e-01,0.1080e-01,0.9460e-02,0.8290e-02,0.7270e-02,0.4910e-02,
     +0.3300e-02,0.2220e-02,0.1490e-02,0.1140e-02,0.1060e-02,0.9480e-03,
     +0.8500e-03,0.7660e-03,0.6300e-03,0.5200e-03,0.3840e-03,0.2960e-03,
     +0.2700e-03,0.2520e-03,0.2440e-03,0.2360e-03,0.2300e-03,0.2280e-03,
     +0.2250e-03,0.2200e-03,0.2160e-03,0.2170e-03,0.2200e-03,0.2250e-03,
     +0.2320e-03,0.2390e-03,0.2600e-03,0.2860e-03,0.3560e-03,0.3830e-03,
     +0.4150e-03,0.4450e-03,0.4760e-03,0.5080e-03,0.5400e-03,0.5860e-03,
     +0.6780e-03,0.1280e-02,0.3550e-02,0.5600e-02/
      data(tabimt(i,3),i=1,nwlt)/
     +           0.8300e-01,0.6900e-01,0.5700e-01,0.4560e-01,0.3790e-01,
     +0.3140e-01,0.2620e-01,0.2190e-01,0.1880e-01,0.1660e-01,0.1540e-01,
     +0.1470e-01,0.1350e-01,0.1250e-01,0.1150e-01,0.1060e-01,0.9770e-02,
     +0.9010e-02,0.7660e-02,0.6520e-02,0.5540e-02,0.3420e-02,0.2100e-02,
     +0.1290e-02,0.7930e-03,0.5700e-03,0.5350e-03,0.4820e-03,0.4380e-03,
     +0.4080e-03,0.3500e-03,0.3200e-03,0.2550e-03,0.2120e-03,0.2000e-03,
     +0.1860e-03,0.1750e-03,0.1660e-03,0.1560e-03,0.1490e-03,0.1440e-03,
     +0.1350e-03,0.1210e-03,0.1160e-03,0.1160e-03,0.1170e-03,0.1200e-03,
     +0.1230e-03,0.1320e-03,0.1440e-03,0.1680e-03,0.1800e-03,0.1900e-03,
     +0.2090e-03,0.2160e-03,0.2290e-03,0.2400e-03,0.2600e-03,0.2920e-03,
     +0.6100e-03,0.1020e-02,0.1810e-02/
      data(tabimt(i,4),i=1,nwlt)/
     +0.8300e-01,0.6900e-01,0.5700e-01,0.4450e-01,0.3550e-01,0.2910e-01,
     +0.2440e-01,0.1970e-01,0.1670e-01,0.1400e-01,0.1235e-01,0.1080e-01,
     +0.8900e-02,0.7340e-02,0.6400e-02,0.5600e-02,0.5000e-02,0.4520e-02,
     +0.3680e-02,0.2990e-02,0.2490e-02,0.1550e-02,0.9610e-03,0.5950e-03,
     +0.3690e-03,0.2670e-03,0.2510e-03,0.2290e-03,0.2110e-03,0.1960e-03,
     +0.1730e-03,0.1550e-03,0.1310e-03,0.1130e-03,0.1060e-03,0.9900e-04,
     +0.9300e-04,0.8730e-04,0.8300e-04,0.7870e-04,0.7500e-04,0.6830e-04,
     +0.5600e-04,0.4960e-04,0.4550e-04,0.4210e-04,0.3910e-04,0.3760e-04,
     +0.3400e-04,0.3100e-04,0.2640e-04,0.2510e-04,0.2430e-04,0.2390e-04,
     +0.2370e-04,0.2380e-04,0.2400e-04,0.2460e-04,0.2660e-04,0.4450e-04,
     +0.8700e-04,0.1320e-03/

      pi = acos(-1.0)
      n_r=0.0
      n_i=0.0

      tk = t

! // convert frequency to wavelength (um)
      alam=3E5/freq
      if((alam < wlmin) .or. (alam > wlmax)) then
!         WRITE(6,*) 'm_ice: wavelength out of bounds'
!         stop
         CALL XIT('COSP', -4)
      endif

      if (alam < cutice) then

!   // region from 0.045 microns to 167.0 microns - no temperature depend
         do i=2,nwl
            if(alam < wl(i)) continue
         enddo
         x1=log(wl(i-1))
         x2=log(wl(i))
         y1=tabre(i-1)
         y2=tabre(i)
         x=log(alam)
         y=((x-x1)*(y2-y1)/(x2-x1))+y1
         n_r=y
         y1=log(abs(tabim(i-1)))
         y2=log(abs(tabim(i)))
         y=((x-x1)*(y2-y1)/(x2-x1))+y1
         n_i=exp(y)

      else

!   // region from 167.0 microns to 8.6 meters - temperature dependence
         if(tk > temref(1)) tk=temref(1)
         if(tk < temref(4)) tk=temref(4)
         do 11 i=2,4
            if(tk.ge.temref(i)) go to 12
 11      continue
 12      lt1=i
         lt2=i-1
         do 13 i=2,nwlt
            if(alam.le.wlt(i)) go to 14
 13      continue
 14      x1=log(wlt(i-1))
         x2=log(wlt(i))
         y1=tabret(i-1,lt1)
         y2=tabret(i,lt1)
         x=log(alam)
         ylo=((x-x1)*(y2-y1)/(x2-x1))+y1
         y1=tabret(i-1,lt2)
         y2=tabret(i,lt2)
         yhi=((x-x1)*(y2-y1)/(x2-x1))+y1
         t1=temref(lt1)
         t2=temref(lt2)
         y=((tk-t1)*(yhi-ylo)/(t2-t1))+ylo
         n_r=y
         y1=log(abs(tabimt(i-1,lt1)))
         y2=log(abs(tabimt(i,lt1)))
         ylo=((x-x1)*(y2-y1)/(x2-x1))+y1
         y1=log(abs(tabimt(i-1,lt2)))
         y2=log(abs(tabimt(i,lt2)))
         yhi=((x-x1)*(y2-y1)/(x2-x1))+y1
         y=((tk-t1)*(yhi-ylo)/(t2-t1))+ylo
         n_i=exp(y)

      endif

      end subroutine m_ice

! ----------------------------------------------------------------------------
! subroutine MIEINT
! ----------------------------------------------------------------------------
!
!     General purpose Mie scattering routine for single particles
!     Author: R Grainger 1990
!     History:
!     G Thomas, March 2005: Added calculation of Phase function and
!     code to ensure correct calculation of backscatter coeficient
!     Options/Extend_Source
!
      Subroutine MieInt(Dx, SCm, Inp, Dqv, Dqxt, Dqsc, Dbsc, Dg, Xs1,
     1                  Xs2, DPh, Error)

      Integer * 2  Imaxx
      Parameter (Imaxx = 12000)
      Real * 4     RIMax          ! largest real part of refractive index
      Parameter (RIMax = 2.5)
      Real * 4     IRIMax         ! largest imaginary part of refractive index
      Parameter (IRIMax = -2)
      Integer * 2  Itermax
      Parameter (Itermax = 12000 * 2.5)
                                ! must be large enough to cope with the
                                ! largest possible nmx = x * abs(scm) + 15
                                ! or nmx =  Dx + 4.05*Dx**(1./3.) + 2.0
      Integer * 2  Imaxnp
      Parameter (Imaxnp = 10000) ! Change this as required
!     INPUT
      Real * 8     Dx
      Complex * 16  SCm
      Integer * 4  Inp
      Real * 8     Dqv(Inp)
!     OUTPUT
      Complex * 16  Xs1(InP)
      Complex * 16  Xs2(InP)
      Real * 8     Dqxt
      Real * 8     Dqsc
      Real * 8     Dg
      Real * 8     Dbsc
      Real * 8     DPh(InP)
      Integer * 4  Error
!     LOCAL
      Integer * 2  I
      Integer * 2  NStop
      Integer * 2  NmX
      Integer * 4  N    ! N*N > 32767 ie N > 181
      Integer * 4  Inp2
      Real * 8     Chi,Chi0,Chi1
      Real * 8     APsi,APsi0,APsi1
      Real * 8     Pi0(Imaxnp)
      Real * 8     Pi1(Imaxnp)
      Real * 8     Taun(Imaxnp)
      Real * 8     Psi,Psi0,Psi1
      Complex * 8  Ir
      Complex * 16 Cm
      Complex * 16 A,ANM1,APB
      Complex * 16 B,BNM1,AMB
      Complex * 16 D(Itermax)
      Complex * 16 Sp(Imaxnp)
      Complex * 16 Sm(Imaxnp)
      Complex * 16 Xi,Xi0,Xi1
      Complex * 16 Y
!     ACCELERATOR VARIABLES
      Integer * 2  Tnp1
      Integer * 2  Tnm1
      Real * 8     Dn
      Real * 8     Rnx
      Real * 8     S(Imaxnp)
      Real * 8     T(Imaxnp)
      Real * 8     Turbo
      Real * 8     A2
      Complex * 16 A1

      If ((Dx.Gt.Imaxx) .Or. (InP.Gt.ImaxNP)) Then
        Error = 1
        Return
      EndIf
      Cm = SCm
      Ir = 1 / Cm
      Y =  Dx * Cm
      If (Dx.Lt.0.02) Then
         NStop = 2
      Else
         If (Dx.Le.8.0) Then
            NStop = Dx + 4.00*Dx**(1./3.) + 2.0
         Else
            If (Dx.Lt. 4200.0) Then
               NStop = Dx + 4.05*Dx**(1./3.) + 2.0
            Else
               NStop = Dx + 4.00*Dx**(1./3.) + 2.0
            End If
         End If
      End If
      NmX = Max(Real(NStop),Real(Abs(Y))) + 15.
      If (Nmx .gt. Itermax) then
          Error = 1
          Return
      End If
      Inp2 = Inp+1
      D(NmX) = Dcmplx(0,0)
      Do N = Nmx-1,1,-1
         A1 = (N+1) / Y
         D(N) = A1 - 1/(A1+D(N+1))
      End Do
      Do I =1,Inp2
         Sm(I) = Dcmplx(0,0)
         Sp(I) = Dcmplx(0,0)
         Pi0(I) = 0
         Pi1(I) = 1
      End Do
      Psi0 = Cos(Dx)
      Psi1 = Sin(Dx)
      Chi0 =-Sin(Dx)
      Chi1 = Cos(Dx)
      APsi0 = Psi0
      APsi1 = Psi1
      Xi0 = Dcmplx(APsi0,Chi0)
      Xi1 = Dcmplx(APsi1,Chi1)
      Dg = 0
      Dqsc = 0
      Dqxt = 0
      Tnp1 = 1
      Do N = 1,Nstop
         DN = N
         Tnp1 = Tnp1 + 2
         Tnm1 = Tnp1 - 2
         A2 = Tnp1 / (DN*(DN+1D0))
         Turbo = (DN+1D0) / DN
         Rnx = DN/Dx
         Psi = Dble(Tnm1)*Psi1/Dx - Psi0
         APsi = Psi
         Chi = Tnm1*Chi1/Dx       - Chi0
         Xi = Dcmplx(APsi,Chi)
         A = ((D(N)*Ir+Rnx)*APsi-APsi1) / ((D(N)*Ir+Rnx)*  Xi-  Xi1)
         B = ((D(N)*Cm+Rnx)*APsi-APsi1) / ((D(N)*Cm+Rnx)*  Xi-  Xi1)
         Dqxt = Tnp1 *      Dble(A + B)          + Dqxt
         Dqsc = Tnp1 * (A*Conjg(A) + B*Conjg(B)) + Dqsc
         If (N.Gt.1) then
	    Dg = Dg + (dN*dN - 1) * Dble(ANM1*Conjg(A) + BNM1 *
     1           Conjg(B)) / dN + TNM1 * Dble(ANM1*Conjg(BNM1))
     2         / (dN*dN - dN)
         End If
         Anm1 = A
         Bnm1 = B
         APB = A2 * (A + B)
         AMB = A2 * (A - B)
         Do I = 1,Inp2
            If (I.GT.Inp) Then
               S(I) = -Pi1(I)
            Else
               S(I) = Dqv(I) * Pi1(I)
            End If
            T(I) = S(I) - Pi0(I)
            Taun(I) = N*T(I) - Pi0(I)
            Sp(I) = APB * (Pi1(I) + Taun(I)) + Sp(I)
            Sm(I) = AMB * (Pi1(I) - Taun(I)) + Sm(I)
            Pi0(I) = Pi1(I)
            Pi1(I) = S(I) + T(I)*Turbo
         End Do
         Psi0 = Psi1
         Psi1 = Psi
         Apsi1 = Psi1
         Chi0 = Chi1
         Chi1 = Chi
         Xi1 = Dcmplx(APsi1,Chi1)
      End Do
      If (Dg .GT.0) Dg = 2 * Dg / Dqsc
      Dqsc =  2 * Dqsc / Dx**2
      Dqxt =  2 * Dqxt / Dx**2
      Do I = 1,Inp
         Xs1(I) = (Sp(I)+Sm(I)) / 2
         Xs2(I) = (Sp(I)-Sm(I)) / 2
         Dph(I) = 2 * Dble(Xs1(I)*Conjg(Xs1(I)) + Xs2(I)*Conjg(Xs2(I)))
     1          / (Dx**2 * Dqsc)
      End Do
      Dbsc = 4 * Abs(( (Sp(Inp2)+Sm(Inp2))/2 )**2) / Dx**2
      Error = 0
      Return
      End subroutine MieInt

      end module optics_lib


      subroutine zeff(freq,D,N,nsizes,k2,tt,ice,xr,z_eff,z_ray,kr,qe,qs,
     1                rho_e)
      use math_lib
      use optics_lib
      implicit none

! Purpose:
!   Simulates radar return of a volume given DSD of spheres
!   Part of QuickBeam v1.03 by John Haynes
!   http://reef.atmos.colostate.edu/haynes/radarsim
!
! Inputs:
!   [freq]      radar frequency (GHz)
!   [D]         discrete drop sizes (um)
!   [N]         discrete concentrations (cm^-3 um^-1)
!   [nsizes]    number of discrete drop sizes
!   [k2]        |K|^2, -1=use frequency dependent default
!   [tt]        hydrometeor temperature (K)
!   [ice]       indicates volume consists of ice
!   [xr]        perform Rayleigh calculations?
!   [qe]        if using a mie table, these contain ext/sca ...
!   [qs]        ... efficiencies; otherwise set to -1
!   [rho_e]     medium effective density (kg m^-3) (-1 = pure)
!
! Outputs:
!   [z_eff]     unattenuated effective reflectivity factor (mm^6/m^3)
!   [z_ray]     reflectivity factor, Rayleigh only (mm^6/m^3)
!   [kr]        attenuation coefficient (db km^-1)
!
! Created:
!   11/28/05  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      integer, intent(in) :: ice, xr
      integer, intent(in) :: nsizes
      real*8, intent(in) :: freq,D(nsizes),N(nsizes),tt,qe(nsizes),
     1                      qs(nsizes), rho_e(nsizes)
      real*8, intent(inout) :: k2

! ----- OUTPUTS -----
      real*8, intent(out) :: z_eff,z_ray,kr

! ----- INTERNAL -----
      integer ::
     1 correct_for_rho		! correct for density flag
      real*8, dimension(nsizes) ::
     1 D0,                      ! D in (m)
     2 N0,                      ! N in m^-3 m^-1
     3 sizep, 			! size parameter
     4 qext, 			! extinction efficiency
     5 qbsca, 			! backscatter efficiency
     6 rho_ice,                 ! bulk density ice (kg m^-3)
     7 f				! ice fraction

      real*8, dimension(nsizes) :: xtemp
      real*8 ::
     1 wl,                      ! wavelength (m)
     2 cr                        ! kr(dB/km) = cr * kr(1/km)
      complex*16 ::
     1 m				! complex index of refraction of bulk form
      complex*16, dimension(nsizes) ::
     1 m0                        ! complex index of refraction

      integer*4 :: i,one
      real*8 :: pi
      real*8 :: eta_sum, eta_mie, const, z0_eff, z0_ray, k_sum,
     1           n_r, n_i, dqv(1), dqxt, dqsc, dbsc, dg, dph(1)
      integer*4 :: err
      complex*16 :: Xs1(1), Xs2(1)

      one=1
      pi = acos(-1.0)
      rho_ice(:) = 917
      z0_ray = 0.0

! // conversions
      D0 = d*1E-6               ! m
      N0 = n*1E12               ! 1/(m^3 m)
      wl = 2.99792458/(freq*10)	! m

! // dielectric constant |k^2| defaults
      if (k2 < 0) then
         k2 = 0.933
         if (abs(94.-freq) < 3.) k2=0.75
         if (abs(35.-freq) < 3.) k2=0.88
         if (abs(13.8-freq) < 3.) k2=0.925
      endif

      if (qe(1) < -9) then

!   // get the refractive index of the bulk hydrometeors
         if (ice == 0) then
            call m_wat(freq,tt,n_r,n_i)
         else
            call m_ice(freq,tt,n_r,n_i)
         endif
         m = cmplx(n_r,-n_i)
         m0(:) = m

         correct_for_rho = 0
         if ((ice == 1) .and. (minval(rho_e) >= 0)) correct_for_rho = 1

!   :: correct refractive index for ice density if needed
         if (correct_for_rho == 1) then
            f = rho_e/rho_ice
            m0 = ((2+m0**2+2*f*(m0**2-1))/(2+m0**2+f*(1-m0**2)))**(0.5)
         endif

!   :: Mie calculations
         sizep = (pi*D0)/wl
         dqv(1) = 0.
         do i=1,nsizes
            call mieint(sizep(i), m0(i), one, dqv, qext(i), dqsc,
     1                  qbsca(i), dg, xs1, xs2, dph, err)
         end do

      else
!   // Mie table used

         qext = qe
         qbsca = qs

      endif

! // eta_mie = 0.25*sum[qbsca*pi*D^2*N(D)*deltaD]
!                   <--------- eta_sum --------->
! // z0_eff = (wl^4/!pi^5)*(1./k2)*eta_mie
      eta_sum = 0.
      if (size(D0) == 1) then
         eta_sum = qbsca(1)*(n(1)*1E6)*D0(1)**2
      else
         xtemp = qbsca*N0*D0**2
         call avint(xtemp,D0,nsizes,D0(1),D0(size(D0,1)),
     1              eta_sum)
      endif

      eta_mie = eta_sum*0.25*pi
      const = (wl**4/pi**5)*(1./k2)
      z0_eff = const*eta_mie

! // kr = 0.25*cr*sum[qext*pi*D^2*N(D)*deltaD]
!                 <---------- k_sum --------->
      k_sum = 0.
      if (size(D0) == 1) then
         k_sum = qext(1)*(n(1)*1E6)*D0(1)**2
      else
         xtemp = qext*N0*D0**2
         call avint(xtemp,D0,nsizes,D0(1),D0(size(D0,1)),k_sum)
      endif
      cr = 10./log(10.)
      kr = k_sum*0.25*pi*(1000.*cr)

! // z_ray = sum[D^6*N(D)*deltaD]
      if (xr == 1) then
         z0_ray = 0.
         if (size(D0) == 1) then
            z0_ray = (n(1)*1E6)*D0(1)**6
         else
            xtemp = N0*D0**6
            call avint(xtemp,D0,nsizes,D0(1),D0(size(D0)),z0_ray)
         endif
      endif

! // convert to mm^6/m^3
      z_eff = z0_eff*1E18       !  10.*alog10(z0_eff*1E18)
      z_ray = z0_ray*1E18       !  10.*alog10(z0_ray*1E18)

      end subroutine zeff

      module radar_simulator_types

! Collection of common variables and types
! Part of QuickBeam v1.03 by John Haynes
! http://reef.atmos.colostate.edu/haynes/radarsim

      integer, parameter ::
     1 maxhclass = 20,         ! max number of hydrometeor classes
     2 nRe_types = 550	       ! number or Re size bins allowed in N and Z_scaled look up table


! These variables define discrete diameters used to represent the DSDs.
      integer, parameter ::
     2 nd = 85                 ! number of discrete particles used in construction DSDs

      real*8, parameter ::
     1 dmin = 0.1,             ! min size of discrete particle
     2 dmax = 10000.           ! max size of discrete particle

      integer, parameter ::
     1 mt_nfreq = 5              ,
     2 mt_ntt = 39               ,  ! num temperatures in table
     3 mt_nf	= 14		    , 	! number of ice fractions in table
     4 mt_nd = 85                ! num discrete mode-p drop sizes in table

      integer, parameter ::    ! These parameters used to defines Re intervals in scale LUTs
     1 Re_BIN_LENGTH=10,
     2 Re_MAX_BIN=250

      integer, parameter :: ! These parameters used to define Temperature invervals in scale LUTs
     1 cnt_liq = 19,        ! liquid temperature count
     2 cnt_ice = 20         ! ice temperature count

! ---- hydrometeor class type -----

      type class_param
! variables used to store hydrometeor "default" properties
      real*8,  dimension(maxhclass) :: p1,p2,p3,dmin,dmax,apm,bpm,rho
      integer, dimension(maxhclass) :: dtype,col,cp,phase

! Radar properties
      real*8  :: freq,k2
      integer :: nhclass        ! number of hydrometeor classes in use
      integer :: use_gas_abs, do_ray

! defines location of radar relative to hgt_matrix.
      logical :: radar_at_layer_one ! if true radar is assume to be at the edge
                                    ! of the first layer, if the first layer is the
                                    ! surface than a ground-based radar.   If the
                                    ! first layer is the top-of-atmosphere, then
                                    ! a space borne radar.

! variables used to store Z scale factors
      character*240 :: scale_LUT_file_name
      logical :: load_scale_LUTs, update_scale_LUTs
      logical, dimension(maxhclass,nRe_types) :: N_scale_flag
      logical, dimension(maxhclass,mt_ntt,nRe_types) ::
     1                                  Z_scale_flag,Z_scale_added_flag
      real*8,  dimension(maxhclass,mt_ntt,nRe_types) ::
     1                                    Ze_scaled,Zr_scaled,kr_scaled
      real*8,  dimension(maxhclass,nd,nRe_types) :: fc, rho_eff

! used to determine Re index
      real*8  :: step_list(Re_MAX_BIN),base_list(Re_MAX_BIN)

! used to determine temperature index
      real*8 ::
     1 mt_ttl(cnt_liq),   ! liquid temperatures (K)
     2 mt_tti(cnt_ice)     ! ice temperatures (K)

      real*8 :: D(nd)           ! set of discrete diameters used to represent DSDs

      end type class_param
      end module radar_simulator_types

      subroutine radar_simulator_init(freq,k2,use_gas_abs,do_ray,undef,
     1                                nhclass,
     2                                hclass_type,hclass_phase,
     3                                hclass_dmin,hclass_dmax,
     4                                hclass_apm,hclass_bpm,hclass_rho,
     5                                hclass_p1,hclass_p2,hclass_p3,
     6                                load_scale_LUTs_flag,
     7                                update_scale_LUTs_flag,
     8                                LUT_file_name,
     9                                hp )      ! output

      use radar_simulator_types
      implicit none

! Purpose:
!
!   Initialize variables used by the radar simulator.
!   Part of QuickBeam v3.0 by John Haynes and Roj Marchand
!
!
! Inputs:
!   []   from data in hydrometeor class input
!
!   [freq]            radar frequency (GHz)
!
!   [k2]              |K|^2, the dielectric constant, set to -1 to use the
!                     frequency dependent default
!
!   [use_gas_abs]     1=do gaseous abs calcs, 0=no gasesous absorbtion calculated,
!                     2=calculate (and use) absorption for first profile on all profiles
!
!   [undef]           mising data value
!   [nhclass]         number of hydrometeor types
!
!   For each hydrometero type:
!       hclass_type     Type of distribution (see quickbeam documentation)
!       hclass_phase            1==ice, 0=liquid
!
!       hclass_dmin         minimum diameter allowed is drop size distribution N(D<Dmin)=0
!       hclass_dmax         maximum diameter allowed is drop size distribution N(D>Dmax)=0
!
!   hclass_apm,hclass_bpm   Density of partical apm*D^bpm or constant = rho
!   hclass_rho,
!
!       hclass_p1,hclass_p2,    Default values of DSD parameters (see quickbeam documentation)
!   hclass_p3,
!
!   load_scale_LUTs_flag    Flag, load scale factors Look Up Table from file at start of run
!   update_scale_LUTs_flag  Flag, save new scale factors calculated during this run to LUT
!   LUT_file_name       Name of file containing LUT
!
! Outputs:
!   [hp]            structure that define hydrometeor types
!
! Modified:
!   08/23/2006  placed into subroutine form (Roger Marchand)
!   June 2010   New interface to support "radar_simulator_params" structure

! ----- INPUT -----

      real, intent(in)    :: freq,k2
      integer, intent(in) :: nhclass ! number of hydrometeor classes in use
      integer, intent(in) :: use_gas_abs,do_ray
      real :: undef
      real,dimension(nhclass),intent(in)     ::    hclass_dmin,
     1                                             hclass_dmax,
     2                                             hclass_apm,
     3                                             hclass_bpm,
     4                                             hclass_rho,
     5                                             hclass_p1,
     6                                             hclass_p2,
     7                                             hclass_p3
      integer,dimension(nhclass),intent(in)  ::    hclass_type,
     1                                             hclass_phase

      logical, intent(in)       :: load_scale_LUTs_flag,
     1                             update_scale_LUTs_flag
      character*240, intent(in) :: LUT_file_name

! ----- OUTPUTS -----
      type(class_param), intent(out) :: hp

! ----- INTERNAL -----
      integer :: i,j
      real*8  :: delt, deltp

!
! set radar simulation properites
!
      hp%freq=freq
      hp%k2=k2
      hp%use_gas_abs=use_gas_abs
      hp%do_ray=do_ray
      hp%nhclass=nhclass

      hp%load_scale_LUTs=load_scale_LUTs_flag
      hp%update_scale_LUTs=update_scale_LUTs_flag
      hp%scale_LUT_file_name=LUT_file_name

! Store settings for hydrometeor types in hp (class_parameter) structure.

      do i = 1,nhclass
         hp%dtype(i) = hclass_type(i)
         hp%phase(i) = hclass_phase(i)
         hp%dmin(i)  = hclass_dmin(i)
         hp%dmax(i)  = hclass_dmax(i)
         hp%apm(i)   = hclass_apm(i)
         hp%bpm(i)   = hclass_bpm(i)
         hp%rho(i)   = hclass_rho(i)
         hp%p1(i)    = hclass_p1(i)
         hp%p2(i)    = hclass_p2(i)
         hp%p3(i)    = hclass_p3(i)
      enddo

!
! initialize scaling array
!

      hp%N_scale_flag = .false.
      hp%fc = undef
      hp%rho_eff = undef

      hp%Z_scale_flag = .false.
      hp%Ze_scaled = 0.0
      hp%Zr_scaled = 0.0
      hp%kr_scaled = 0.0

!
! set up Re bin "structure" for z_scaling
!
      hp%base_list(1)=0;
      do j=1,Re_MAX_BIN
         hp%step_list(j)=0.1+0.1*((j-1)**1.5);
         if(hp%step_list(j)>Re_BIN_LENGTH) then
            hp%step_list(j)=Re_BIN_LENGTH;
         endif
         if(j>1) then
            hp%base_list(j)=hp%base_list(j-1)+
     1                      floor(Re_BIN_LENGTH/hp%step_list(j-1));
         endif
      enddo

!
! set up Temperature bin structure used for z scaling
!
      do i=1,cnt_ice
         hp%mt_tti(i)=(i-1)*5-90 + 273.15
      enddo

      do i=1,cnt_liq
         hp%mt_ttl(i)=(i-1)*5-60 + 273.15
      enddo

!
! define array discrete diameters used in mie calculations
!
      delt = (log(dmax)-log(dmin))/(nd-1)
      deltp = exp(delt)

      hp%D(1) = dmin
      do i=2,nd
         hp%D(i) = hp%D(i-1)*deltp
      enddo

      end subroutine radar_simulator_init

      function gases(PRES_mb,T,RH,f)
      implicit none

! Purpose:
!   Compute 2-way gaseous attenuation through a volume in microwave
!
! Inputs:
!   [PRES_mb]   pressure (mb) (hPa)
!   [T]         temperature (K)
!   [RH]        relative humidity (%)
!   [f]         frequency (GHz), < 300 GHz
!
! Returns:
!   2-way gaseous attenuation (dB/km)
!
! Reference:
!   Uses method of Liebe (1985)
!
! Created:
!   12/09/05  John Haynes (haynes@atmos.colostate.edu)
! Modified:
!   01/31/06  Port from IDL to Fortran 90

      integer, parameter ::
     1 nbands_o2 = 48,
     2 nbands_h2o = 30
      real*8, intent(in) :: PRES_mb, T, RH, f
      real*8 :: gases, th, e, p, sumo, gm0, a0, ap, term1, term2, term3,
     1          bf, be, term4, npp
      real*8, dimension(nbands_o2) :: v0, a1, a2, a3, a4, a5, a6
      real*8, dimension(nbands_h2o) :: v1, b1, b2, b3
      real*8 :: e_th,one_th,pth3,eth35,aux1,aux2,aux3,aux4
      real*8 :: gm,delt,x,y,gm2
      real*8 :: fpp_o2,fpp_h2o,s_o2,s_h2o

      integer :: i

! // table1 parameters  v0, a1, a2, a3, a4, a5, a6
      data v0/49.4523790,49.9622570,50.4742380,50.9877480,51.5033500,
     &52.0214090,52.5423930,53.0669060,53.5957480,54.1299999,54.6711570,
     &55.2213650,55.7838000,56.2647770,56.3378700,56.9681000,57.6124810,
     &58.3238740,58.4465890,59.1642040,59.5909820,60.3060570,60.4347750,
     &61.1505580,61.8001520,62.4112120,62.4862530,62.9979740,63.5685150,
     &64.1277640,64.6789000,65.2240670,65.7647690,66.3020880,66.8368270,
     &67.3695950,67.9008620,68.4310010,68.9603060,69.4890210,70.0173420,
     &118.7503410,368.4983500,424.7631200,487.2493700,715.3931500,
     &773.8387300, 834.1453300/
      data a1/0.0000001,0.0000003,0.0000009,0.0000025,0.0000061,
     &        0.0000141,0.0000310,0.0000641,0.0001247,0.0002280,
     &        0.0003918,0.0006316,0.0009535,0.0005489,0.0013440,
     &        0.0017630,0.0000213,0.0000239,0.0000146,0.0000240,
     &        0.0000211,0.0000212,0.0000246,0.0000250,0.0000230,
     &        0.0000193,0.0000152,0.0000150,0.0000109,0.0007335,
     &        0.0004635,0.0002748,0.0001530,0.0000801,0.0000395,
     &        0.0000183,0.0000080,0.0000033,0.0000013,0.0000005,
     &        0.0000002,0.0000094,0.0000679,0.0006380,0.0002350,
     &        0.0000996,0.0006710,0.0001800/
      data a2/11.8300000,10.7200000,9.6900000,8.8900000,7.7400000,
     &         6.8400000, 6.0000000,5.2200000,4.4800000,3.8100000,
     &         3.1900000, 2.6200000,2.1150000,0.0100000,1.6550000,
     &         1.2550000, 0.9100000,0.6210000,0.0790000,0.3860000,
     &         0.2070000, 0.2070000,0.3860000,0.6210000,0.9100000,
     &         1.2550000, 0.0780000,1.6600000,2.1100000,2.6200000,
     &         3.1900000, 3.8100000,4.4800000,5.2200000,6.0000000,
     &         6.8400000, 7.7400000,8.6900000,9.6900000,10.7200000,
     &        11.8300000, 0.0000000,0.0200000,0.0110000, 0.0110000,
     &        0.0890000,0.0790000,0.0790000/
      data a3/0.0083000,0.0085000,0.0086000,0.0087000,0.0089000,
     &        0.0092000,0.0094000,0.0097000,0.0100000,0.0102000,
     &        0.0105000,0.0107900,0.0111000,0.0164600,0.0114400,
     &        0.0118100,0.0122100,0.0126600,0.0144900,0.0131900,
     &        0.0136000,0.0138200,0.0129700,0.0124800,0.0120700,
     &        0.0117100,0.0146800,0.0113900,0.0110800,0.0107800,
     &        0.0105000,0.0102000,0.0100000,0.0097000,0.0094000,
     &        0.0092000,0.0089000,0.0087000,0.0086000,0.0085000,
     &        0.0084000,0.0159200,0.0192000,0.0191600,0.0192000,
     &        0.0181000,0.0181000,0.0181000/
      data a4/0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.6000000,0.6000000,0.6000000,
     &        0.6000000,0.6000000,0.6000000/
      data a5/0.0056000,0.0056000,0.0056000,0.0055000,0.0056000,
     &        0.0055000,0.0057000,0.0053000,0.0054000,0.0048000,
     &        0.0048000,0.0041700,0.0037500,0.0077400,0.0029700,
     &        0.0021200,0.0009400,-0.0005500,0.0059700,-0.0024400,
     &        0.0034400,-0.0041300,0.0013200,-0.0003600,-0.0015900,
     &       -0.0026600,-0.0047700,-0.0033400,-0.0041700,-0.0044800,
     &       -0.0051000,-0.0051000,-0.0057000,-0.0055000,-0.0059000,
     &       -0.0056000,-0.0058000,-0.0057000,-0.0056000,-0.0056000,
     &       -0.0056000,-0.0004400,0.0000000,0.0000000,0.0000000,
     &        0.0000000,0.0000000,0.0000000/
      data a6/1.7000000,1.7000000,1.7000000,1.7000000,1.8000000,
     &        1.8000000,1.8000000,1.9000000,1.8000000,2.0000000,
     &        1.9000000,2.1000000,2.1000000,0.9000000,2.3000000,
     &        2.5000000,3.7000000,-3.1000000,0.8000000,0.1000000,
     &        0.5000000,0.7000000,-1.0000000,5.8000000,2.9000000,
     &        2.3000000,0.9000000,2.2000000,2.0000000,2.0000000,
     &        1.8000000,1.9000000,1.8000000,1.8000000,1.7000000,
     &        1.8000000,1.7000000,1.7000000,1.7000000,1.7000000,
     &        1.7000000,0.9000000,1.0000000,1.0000000,1.0000000,
     &        1.0000000,1.0000000,1.0000000/

! // table2 parameters  v1, b1, b2, b3
      data v1/ 22.2350800, 67.8139600,119.9959400,183.3101170,
     &        321.2256440,325.1529190,336.1870000,380.1973720,
     &        390.1345080,437.3466670,439.1508120,443.0182950,
     &        448.0010750,470.8889740,474.6891270,488.4911330,
     &        503.5685320,504.4826920,556.9360020,620.7008070,
     &        658.0065000,752.0332270,841.0735950,859.8650000,
     &        899.4070000,902.5550000,906.2055240,916.1715820,
     &        970.3150220,987.9267640/
      data b1/0.1090000,0.0011000,0.0007000,2.3000000,0.0464000,
     &        1.5400000,0.0010000,11.9000000,0.0044000,0.0637000,
     &        0.9210000,0.1940000,10.6000000,0.3300000,1.2800000,
     &        0.2530000,0.0374000,0.0125000,510.0000000,5.0900000,
     &        0.2740000,250.0000000,0.0130000,0.1330000,0.0550000,
     &        0.0380000,0.1830000,8.5600000,9.1600000,138.0000000/
      data b2/2.1430000,8.7300000,8.3470000,0.6530000,6.1560000,
     &        1.5150000,9.8020000,1.0180000,7.3180000,5.0150000,
     &        3.5610000,5.0150000,1.3700000,3.5610000,2.3420000,
     &        2.8140000,6.6930000,6.6930000,0.1140000,2.1500000,
     &        7.7670000,0.3360000,8.1130000,7.9890000,7.8450000,
     &        8.3600000,5.0390000,1.3690000,1.8420000,0.1780000/
      data b3/0.0278400,0.0276000,0.0270000,0.0283500,0.0214000,
     &        0.0270000,0.0265000,0.0276000,0.0190000,0.0137000,
     &        0.0164000,0.0144000,0.0238000,0.0182000,0.0198000,
     &        0.0249000,0.0115000,0.0119000,0.0300000,0.0223000,
     &        0.0300000,0.0286000,0.0141000,0.0286000,0.0286000,
     &        0.0264000,0.0234000,0.0253000,0.0240000,0.0286000/

! // conversions
      th = 300./T		! unitless
      e = (RH*th**5)/(41.45*10**(9.834*th-10)) ! kPa
      p = PRES_mb/10.-e         ! kPa
      e_th = e*th
      one_th = 1 - th
      pth3 = p*th**(3)
      eth35 = e*th**(3.5)

! // term1
      sumo = 0.
      aux1 = 1.1*e_th
      do i=1,nbands_o2
         aux2 = f/v0(i)
         aux3 = v0(i)-f
         aux4 = v0(i)+f
         gm = a3(i)*(p*th**(0.8-a4(i))+aux1)
         gm2 = gm**2
         delt = a5(i)*p*th**a6(i)
         x = aux3**2+gm2
         y = aux4**2+gm2
         fpp_o2 = (((1./x)+(1./y))*(gm*aux2) - (delt*aux2)*((aux3/(x))
     1          -(aux4/(x))))
         s_o2 = a1(i)*pth3*exp(a2(i)*one_th)
         sumo = sumo + fpp_o2 * s_o2
      enddo
      term1 = sumo

! // term2
      gm0 = 5.6E-3*(p+1.1*e)*th**(0.8)
      a0 = 3.07E-4
      ap = 1.4*(1-1.2*f**(1.5)*1E-5)*1E-10
      term2 = (2*a0*(gm0*(1+(f/gm0)**2)*(1+(f/60.)**2))**(-1)
     1      + ap*p*th**(2.5)) * f*p*th**2

! // term3
      sumo = 0.
      aux1 = 4.8*e_th
      do i=1,nbands_h2o
         aux2 = f/v1(i)
         aux3 = v1(i)-f
         aux4 = v1(i)+f
         gm = b3(i)*(p*th**(0.8)+aux1)
         gm2 = gm**2
         x = aux3**2+gm2
         y = aux4**2+gm2
                                !delt = 0.
         fpp_h2o = ((1./x)+(1./y))*(gm*aux2) ! - (delt*aux2)*((aux3/(x))-(aux4/(x)))
         s_h2o = b1(i)*eth35*exp(b2(i)*one_th)
         sumo = sumo + fpp_h2o * s_h2o
      enddo
      term3 = sumo

! // term4
      bf = 1.4E-6
      be = 5.41E-5
      term4 = (bf*p+be*e*th**3)*f*e*th**(2.5)

! // summation and result
      npp = term1 + term2 + term3 + term4
      gases = 0.182*f*npp

      end function gases

      subroutine calc_Re(Q,Np,rho_a,
     1                   dtype,dmin,dmax,apm,bpm,rho_c,p1,p2,p3,
     2                   Re)
      use math_lib
      implicit none

! Purpose:
!   Calculates Effective Radius (1/2 distribution 3rd moment / 2nd moment).
!
!   For some distribution types, the total number concentration (per kg), Np
!   may be optionally specified.   Should be set to zero, otherwise.
!
!   Roj Marchand July 2010


! Inputs:
!
!   [Q]        hydrometeor mixing ratio (g/kg)  ! not needed for some distribution types
!   [Np]       Optional Total number concentration (per kg).  0 = use defaults (p1, p2, p3)
!
!   [rho_a]    ambient air density (kg m^-3)
!
!   Distribution parameters as per quickbeam documentation.
!   [dtype]    distribution type
!   [dmin]     minimum size cutoff (um)
!   [dmax]     maximum size cutoff (um)
!   [apm]      a parameter for mass (kg m^[-bpm])
!   [bmp]      b params for mass
!   [p1],[p2],[p3]  distribution parameters
!
!
! Outputs:
!   [Re]       Effective radius, 1/2 the 3rd moment/2nd moment (um)
!
! Created:
!   July 2010  Roj Marchand
!


! ----- INPUTS -----

      real*8, intent(in) :: Q,Np,rho_a

      integer, intent(in):: dtype
      real*8, intent(in) :: dmin,dmax,rho_c,p1,p2,p3

      real*8, intent(inout) :: apm,bpm

! ----- OUTPUTS -----

      real*8, intent(out) :: Re

! ----- INTERNAL -----

      integer :: local_dtype
      real*8  :: local_p3,local_Np

      real*8 :: pi,
     1 N0,D0,vu,dm,ld,         ! gamma, exponential variables
     2 rg,log_sigma_g

      real*8 :: tmp1,tmp2

      pi = acos(-1.0)

! // if density is constant, set equivalent values for apm and bpm
      if ((rho_c > 0) .and. (apm < 0)) then
         apm = (pi/6)*rho_c
         bpm = 3.
      endif

! Exponential is same as modified gamma with vu =1
! if Np is specified then we will just treat as modified gamma
      if(dtype.eq.2 .and. Np>0) then
         local_dtype=1;
         local_p3=1;
      else
         local_dtype=dtype;
         local_p3=p3;
      endif

      select case(local_dtype)

! ---------------------------------------------------------!
! // modified gamma                                        !
! ---------------------------------------------------------!
! :: Np = total number concentration (1/kg) = Nt / rho_a
! :: D0 = characteristic diameter (um)
! :: dm = mean diameter (um) - first moment over zeroth moment
! :: vu = distribution width parameter

      case(1)

         if( abs(local_p3+2) < 1E-8) then

            if(Np>1E-30) then
        ! Morrison scheme with Martin 1994 shape parameter (NOTE: vu = pc +1)
        ! fixed Roj. Dec. 2010 -- after comment by S. Mcfarlane
               vu = (1/(0.2714 + 0.00057145*Np*rho_a*1E-6))**2 ! units of Nt = Np*rhoa = #/cm^3
            else
!               print *, 'Error: Must specify a value for Np in each',
!     1                   ' volume with Morrison/Martin Scheme.'
               CALL XIT('COSP',-15)
            endif

         elseif (abs(local_p3+1) > 1E-8) then

! vu is fixed in hp structure
            vu = local_p3

         else

! vu isn't specified

!            print *, 'Error: Must specify a value for vu for Modified ',
!     1               'Gamma distribution'
            CALL XIT('COSP',-16)

         endif


         if( Np.eq.0 .and. p2+1 > 1E-8) then ! use default value for MEAN diameter as first default

            dm = p2             ! by definition, should have units of microns
            D0 = gamma(vu)/gamma(vu+1)*dm

         else                   ! use value of Np

            if(Np.eq.0) then

               if( abs(p1+1) > 1E-8 ) then !   use default number concentration

                  local_Np = p1 ! total number concentration / pa --- units kg^-1
               else
!                  print *, 'Error: Must specify Np or default value ',
!     1                     '(p1=Dm [um] or p2=Np [1/kg]) for ',
!     2                     'Modified Gamma distribution'
                  CALL XIT('COSP',-17)
               endif
            else
               local_Np=Np;
            endif

            D0 = 1E6 *
     1           ( Q*1E-3*gamma(vu)/(apm*local_Np*gamma(vu+bpm)) )**
     2                                                          (1/bpm) ! units = microns

         endif

         Re = 0.5*D0*gamma(vu+3)/gamma(vu+2)


! ---------------------------------------------------------!
! // exponential                                           !
! ---------------------------------------------------------!
! :: N0 = intercept parameter (m^-4)
! :: ld = slope parameter (um)

      case(2)

! Np not specified (see if statement above)

         if((abs(p1+1) > 1E-8) ) then ! N0 has been specified, determine ld

            N0 = p1
            tmp1 = 1./(1.+bpm)
            ld = ((apm*gamma(1.+bpm)*N0)/(rho_a*Q*1E-3))**tmp1
            ld = ld/1E6         ! set units to microns^-1

         elseif (abs(p2+1) > 1E-8) then ! lambda=ld has been specified as default

            ld = p2             ! should have units of microns^-1

         else

!            print *, 'Error: Must specify Np or default value ',
!     1               '(p1=No or p2=lambda) for Exponential distribution'
            CALL XIT('COSP',-18)

         endif

         Re = 1.5/ld ;

! ---------------------------------------------------------!
! // power law                                             !
! ---------------------------------------------------------!
! :: ahp = Ar parameter (m^-4 mm^-bhp)
! :: bhp = br parameter
! :: dmin_mm = lower bound (mm)
! :: dmax_mm = upper bound (mm)

      case(3)

         Re=0;                  ! Not supporting LUT approach for power-law ...

         if(Np>0) then

!            print *, 'Variable Np not supported for ',
!     1               'Power Law distribution'
            CALL XIT('COSP',-19)
         endif
! ---------------------------------------------------------!
! // monodisperse                                          !
! ---------------------------------------------------------!
! :: D0 = particle diameter (um) == Re

      case(4)

         Re = p1

         if(Np>0) then
!            print *, 'Variable Np not supported for ',
!     1               'Monodispersed distribution'
            CALL XIT('COSP',-20)
         endif

! ---------------------------------------------------------!
! // lognormal                                             !
! ---------------------------------------------------------!
! :: N0 = total number concentration (m^-3)
! :: np = fixed number concentration (kg^-1)
! :: rg = mean radius (um)
! :: log_sigma_g = ln(geometric standard deviation)

      case(5)

         if( abs(local_p3+1) > 1E-8 ) then

!set natural log width
            log_sigma_g = local_p3
         else
!            print *, 'Error: Must specify a value for sigma_g ',
!     1                'when using a Log-Normal distribution'
            CALL XIT('COSP',-21)
         endif

    ! get rg ...
         if( Np.eq.0 .and. (abs(p2+1) > 1E-8) ) then ! use default value of rg

            rg = p2

         else
            if(Np>0) then

               local_Np=Np;

            elseif(abs(p2+1) < 1E-8) then

               local_Np=p1
            else
!               print *, 'Error: Must specify Np or default value ',
!     1                  '(p2=Rg or p1=Np) for Log-Normal distribution'
            endif

            log_sigma_g = p3
            tmp1 = (Q*1E-3)/(2.**bpm*apm*local_Np)
            tmp2 = exp(0.5*bpm**2.*(log_sigma_g))**2.
            rg = ((tmp1/tmp2)**(1/bpm))*1E6
         endif

         Re = rg*exp(+2.5*(log_sigma_g**2))

      end select

      end subroutine calc_Re

      subroutine dsd(Q,Re,Np,D,N,nsizes,dtype,rho_a,tk,
     1               dmin,dmax,apm,bpm,rho_c,p1,p2,p3)
      use array_lib
      use math_lib
      implicit none

! Purpose:
!   Create a discrete drop size distribution
!
!   Starting with Quickbeam V3, this routine now allows input of
!   both effective radius (Re) and total number concentration (Nt)
!   Roj Marchand July 2010
!
!   The version in Quickbeam v.104 was modified to allow Re but not Nt
!   This is a significantly modified form for the version
!
!   Originally Part of QuickBeam v1.03 by John Haynes
!   http://reef.atmos.colostate.edu/haynes/radarsim
!
! Inputs:
!
!   [Q]        hydrometeor mixing ratio (g/kg)
!   [Re]       Optional Effective Radius (microns).  0 = use defaults (p1, p2, p3)
!
!   [D]        array of discrete drop sizes (um) where we desire to know the number concentraiton n(D).
!   [nsizes]   number of elements of [D]
!
!   [dtype]    distribution type
!   [rho_a]    ambient air density (kg m^-3)
!   [tk]       temperature (K)
!   [dmin]     minimum size cutoff (um)
!   [dmax]     maximum size cutoff (um)
!   [rho_c]    alternate constant density (kg m^-3)
!   [p1],[p2],[p3]  distribution parameters
!
! Input/Output:
!   [apm]      a parameter for mass (kg m^[-bpm])
!   [bmp]      b params for mass
!
! Outputs:
!   [N]        discrete concentrations (cm^-3 um^-1)
!              or, for monodisperse, a constant (1/cm^3)
!
! Requires:
!   function infind
!
! Created:
!   11/28/05  John Haynes (haynes@atmos.colostate.edu)
! Modified:
!   01/31/06  Port from IDL to Fortran 90
!   07/07/06  Rewritten for variable DSD's
!   10/02/06  Rewritten using scaling factors (Roger Marchand and JMH)
!   July 2020 "N Scale factors" (variable fc) removed (Roj Marchand).

! ----- INPUTS -----

      integer, intent(in) :: nsizes
      integer, intent(in) :: dtype
      real*8, intent(in)  :: Q,Re, Np,D(nsizes)
      real*8, intent(in)  :: rho_a,tk,dmin,dmax,
     1                       rho_c,p1,p2,p3

      real*8, intent(inout) :: apm,bpm
! ----- OUTPUTS -----

      real*8, intent(out) :: N(nsizes)

! ----- INTERNAL -----

      real*8 :: fc(nsizes)

      real*8 ::
     1 N0,D0,vu,local_np,dm,ld, ! gamma, exponential variables
     2 dmin_mm,dmax_mm,ahp,bhp, ! power law variables
     3 rg,log_sigma_g,          ! lognormal variables
     4 rho_e                    ! particle density (kg m^-3)

      real*8 :: tmp1, tmp2
      real*8 :: pi,rc,tc

      integer k,lidx,uidx

      tc = tk - 273.15
      pi = acos(-1.0)

! // if density is constant, store equivalent values for apm and bpm
      if ((rho_c > 0) .and. (apm < 0)) then
         apm = (pi/6)*rho_c
         bpm = 3.
      endif

! will preferentially use Re input over Np.
! if only Np given then calculate Re
! if neigher than use other defaults (p1,p2,p3) following quickbeam documentation
      if(Re==0 .and. Np>0) then

         call calc_Re(Q,Np,rho_a,
     1        dtype,dmin,dmax,apm,bpm,rho_c,p1,p2,p3,
     2        Re)
      endif

      select case(dtype)

! ---------------------------------------------------------!
! // modified gamma                                        !
! ---------------------------------------------------------!
! :: np = total number concentration
! :: D0 = characteristic diameter (um)
! :: dm = mean diameter (um) - first moment over zeroth moment
! :: vu = distribution width parameter

      case(1)

         if( abs(p3+2) < 1E-8) then

            if( Np>1E-30) then

        ! Morrison scheme with Martin 1994 shape parameter (NOTE: vu = pc +1)
        ! fixed Roj. Dec. 2010 -- after comment by S. Mcfarlane
               vu = (1/(0.2714 + 0.00057145*Np*rho_a*1E-6))**2.0 ! units of Nt = Np*rhoa = #/cm^3
            else
!               print *, 'Error: Must specify a value for Np in',
!     1          ' each volume with Morrison/Martin Scheme.'
               CALL XIT('COSP',-22)
            endif

         elseif (abs(p3+1) > 1E-8) then

      ! vu is fixed in hp structure
            vu = p3

         else

      ! vu isn't specified

!!            print *, 'Error: Must specify a value for vu for Modified'
!!     1               ' Gamma distribution'
            CALL XIT('COSP',-23)

         endif

         if(Re>0) then

            D0 = 2.0*Re*gamma(vu+2)/gamma(vu+3)

            fc = (
     1           ((D*1E-6)**(vu-1)*exp(-1*D/D0)) /
     2            (apm*((D0*1E-6)**(vu+bpm))*gamma(vu+bpm))
     3            ) * 1E-12

            N = fc*rho_a*(Q*1E-3)

         elseif( p2+1 > 1E-8) then ! use default value for MEAN diameter

            dm = p2
            D0 = gamma(vu)/gamma(vu+1)*dm

            fc = (
     1           ((D*1E-6)**(vu-1)*exp(-1*D/D0)) /
     2           (apm*((D0*1E-6)**(vu+bpm))*gamma(vu+bpm))
     3           ) * 1E-12

            N = fc*rho_a*(Q*1E-3)

         elseif(abs(p3+1) > 1E-8)  then ! use default number concentration

            local_np = p1       ! total number concentration / pa check

            tmp1 = (Q*1E-3)**(1./bpm)

            fc = (D*1E-6 / (gamma(vu)/(apm*local_np*gamma(vu+bpm)))**
     1           (1./bpm))**vu

            N = (
     1           (rho_a*local_np*fc*(D*1E-6)**(-1.))
     2                                        /(gamma(vu)*tmp1**vu) *
     3           exp(-1.*fc**(1./vu)/tmp1)
     4           ) * 1E-12

         else

            print *, 'Error:  No default value for Dm or Np provided! '
            CALL XIT('COSP',-24)

         endif

! ---------------------------------------------------------!
! // exponential                                           !
! ---------------------------------------------------------!
! :: N0 = intercept parameter (m^-4)
! :: ld = slope parameter (um)

      case(2)

         if(Re>0) then

            ld = 1.5/Re         ! units 1/um

            fc = (ld*1E6)**(1.+bpm)/(apm*gamma(1+bpm))*
     1            exp(-1.*(ld*1E6)*(D*1E-6))*1E-12

            N = fc*rho_a*(Q*1E-3)

         elseif (abs(p1+1) > 1E-8) then

! use N0 default value

            N0 = p1

            tmp1 = 1./(1.+bpm)

            fc = ((apm*gamma(1.+bpm)*N0)**tmp1)*(D*1E-6)

            N = (
     1           N0*exp(-1.*fc*(1./(rho_a*Q*1E-3))**tmp1)
     2          ) * 1E-12

         elseif (abs(p2+1) > 1E-8) then

!     used default value for lambda
            ld = p2

            fc = (ld*1E6)**(1.+bpm)/(apm*gamma(1+bpm))*
     1            exp(-1.*(ld*1E6)*(D*1E-6))*1E-12

            N = fc*rho_a*(Q*1E-3)

         else

!  ld "parameterized" from temperature (carry over from original Quickbeam).
            ld = 1220*10.**(-0.0245*tc)*1E-6
            N0 = ((ld*1E6)**(1+bpm)*Q*1E-3*rho_a)/(apm*gamma(1+bpm))

            N = (
     1           N0*exp(-1*ld*D)
     2           ) * 1E-12

         endif

! ---------------------------------------------------------!
! // power law                                             !
! ---------------------------------------------------------!
! :: ahp = Ar parameter (m^-4 mm^-bhp)
! :: bhp = br parameter
! :: dmin_mm = lower bound (mm)
! :: dmax_mm = upper bound (mm)

      case(3)

         if(Re>0) then
!     1       print *, 'Variable Re not supported for ',
!     2                'Power-Law distribution'
            CALL XIT('COSP',-25)
         elseif(Np>0) then
!            print *, 'Variable Np not supported for ',
!     1               'Power-Law distribution'
            CALL XIT('COSP',-26)
         endif

!   :: br parameter
         if (abs(p1+2) < 1E-8) then
!     :: if p1=-2, bhp is parameterized according to Ryan (2000),
!     :: applicatable to cirrus clouds
            if (tc < -30) then
               bhp = -1.75+0.09*((tc+273)-243.16)
            elseif ((tc >= -30) .and. (tc < -9)) then
               bhp = -3.25-0.06*((tc+273)-265.66)
            else
               bhp = -2.15
            endif
         elseif (abs(p1+3) < 1E-8) then
!     :: if p1=-3, bhp is parameterized according to Ryan (2000),
!     :: applicable to frontal clouds
            if (tc < -35) then
               bhp = -1.75+0.09*((tc+273)-243.16)
            elseif ((tc >= -35) .and. (tc < -17.5)) then
               bhp = -2.65+0.09*((tc+273)-255.66)
            elseif ((tc >= -17.5) .and. (tc < -9)) then
               bhp = -3.25-0.06*((tc+273)-265.66)
            else
               bhp = -2.15
            endif
         else
!     :: otherwise the specified value is used
            bhp = p1
         endif

!   :: Ar parameter
         dmin_mm = dmin*1E-3
         dmax_mm = dmax*1E-3

!   :: commented lines are original method with constant density
      ! rc = 500.       ! (kg/m^3)
      ! tmp1 = 6*rho_a*(bhp+4)
      ! tmp2 = pi*rc*(dmax_mm**(bhp+4))*(1-(dmin_mm/dmax_mm)**(bhp+4))
      ! ahp = (Q*1E-3)*1E12*tmp1/tmp2

!   :: new method is more consistent with the rest of the distributions
!   :: and allows density to vary with particle size
         tmp1 = rho_a*(Q*1E-3)*(bhp+bpm+1)
         tmp2 = apm*(dmax_mm**bhp*dmax**(bpm+1)
     1                                -dmin_mm**bhp*dmin**(bpm+1))
         ahp = tmp1/tmp2 * 1E24
      ! ahp = tmp1/tmp2

         lidx = infind(D,dmin)
         uidx = infind(D,dmax)
         do k=lidx,uidx

            N(k) = (
     1              ahp*(D(k)*1E-3)**bhp
     2              ) * 1E-12

         enddo

! ---------------------------------------------------------!
! // monodisperse                                          !
! ---------------------------------------------------------!
! :: D0 = particle diameter (um)

      case(4)

         if (Re>0) then
            D0 = Re
         else
            D0 = p1
         endif

         rho_e = (6/pi)*apm*(D0*1E-6)**(bpm-3)
         fc(1) = (6./(pi*D0**3*rho_e))*1E12
         N(1) = fc(1)*rho_a*(Q*1E-3)

! ---------------------------------------------------------!
! // lognormal                                             !
! ---------------------------------------------------------!
! :: N0 = total number concentration (m^-3)
! :: np = fixed number concentration (kg^-1)
! :: rg = mean radius (um)
! :: log_sigma_g = ln(geometric standard deviation)

      case(5)
         if (abs(p1+1) < 1E-8 .or. Re>0 ) then

!     // rg, log_sigma_g are given
            log_sigma_g = p3
            tmp2 = (bpm*log_sigma_g)**2.
            if(Re.le.0) then
               rg = p2
            else
               rg =Re*exp(-2.5*(log_sigma_g**2))
            endif

            fc = 0.5 * (
     1                (1./((2.*rg*1E-6)**(bpm)*apm*(2.*pi)**(0.5) *
     2                 log_sigma_g*D*0.5*1E-6)) *
     3                 exp(-0.5*((log(0.5*D/rg)/log_sigma_g)**2.+tmp2))
     4                 ) * 1E-12

            N = fc*rho_a*(Q*1E-3)

         elseif (abs(p2+1) < 1E-8 .or. Np>0) then

!     // Np, log_sigma_g are given
            if(Np>0) then
               local_Np=Np
            else
               local_Np = p1
            endif

            log_sigma_g = p3
            N0 = local_np*rho_a
            tmp1 = (rho_a*(Q*1E-3))/(2.**bpm*apm*N0)
            tmp2 = exp(0.5*bpm**2.*(log_sigma_g))**2.
            rg = ((tmp1/tmp2)**(1/bpm))*1E6

            N = 0.5*(
     1               N0 / ((2.*pi)**(0.5)*log_sigma_g*D*0.5*1E-6) *
     2               exp((-0.5*(log(0.5*D/rg)/log_sigma_g)**2.))
     3               ) * 1E-12

         else

            print *, 'Error: Must specify a value for sigma_g'
            CALL XIT('COSP',-27)

         endif

      end select

      end subroutine dsd

      subroutine radar_simulator(
     1 hp,
     2 nprof,ngate,
     3 undef,
     4 hgt_matrix,hm_matrix,re_matrix,Np_matrix,
     5 p_matrix,t_matrix,rh_matrix,
     6 Ze_non,Ze_ray,a_to_vol,g_to_vol,dBZe,
     7 g_to_vol_in,g_to_vol_out)

      use m_mrgrnk
      use array_lib
      use math_lib
      use optics_lib
      use radar_simulator_types
!      use scale_LUTs_io
      implicit none

! Purpose:
!
!   Simulates a vertical profile of radar reflectivity
!   Originally Part of QuickBeam v1.04 by John Haynes & Roger Marchand.
!   but has been substantially modified since that time by
!   Laura Fowler and Roger Marchand (see modifications below).
!
! Inputs:
!
!   [hp]              structure that defines hydrometeor types and other radar properties
!
!   [nprof]           number of hydrometeor profiles
!   [ngate]           number of vertical layers
!
!   [undef]           missing data value
!   (The following 5 arrays must be in order from closest to the radar
!    to farthest...)
!
!   [hgt_matrix]      height of hydrometeors (km)
!   [p_matrix]        pressure profile (hPa)
!   [t_matrix]        temperature profile (K)
!   [rh_matrix]       relative humidity profile (%) -- only needed if gaseous aborption calculated.
!
!   [hm_matrix]       table of hydrometeor mixing rations (g/kg)
!   [re_matrix]       table of hydrometeor effective radii.  0 ==> use defaults. (units=microns)
!   [Np_matrix]	      table of hydrometeor number concentration.  0 ==> use defaults. (units = 1/kg)
!
! Outputs:
!
!   [Ze_non]          radar reflectivity without attenuation (dBZ)
!   [Ze_ray]          Rayleigh reflectivity (dBZ)
!   [h_atten_to_vol]  attenuation by hydromets, radar to vol (dB)
!   [g_atten_to_vol]  gaseous atteunation, radar to vol (dB)
!   [dBZe]            effective radar reflectivity factor (dBZ)
!
! Optional:
!   [g_to_vol_in]     integrated atten due to gases, r>v (dB).
!                     If present then is used as gaseous absorption, independently of the
!                     value in use_gas_abs
!   [g_to_vol_out]    integrated atten due to gases, r>v (dB).
!                     If present then gaseous absorption for each profile is returned here.
!
! Created:
!   11/28/2005  John Haynes (haynes@atmos.colostate.edu)
!
! Modified:
!   09/2006  placed into subroutine form (Roger Marchand,JMH)
!   08/2007  added equivalent volume spheres, Z and N scalling most distrubtion types (Roger Marchand)
!   01/2008  'Do while' to determine if hydrometeor(s) present in volume
!             changed for vectorization purposes (A. Bodas-Salcedo)
!
!   07/2010  V3.0 ... Modified to load or save scale factors to disk as a Look-Up Table (LUT)
!  ... All hydrometeor and radar simulator properties now included in hp structure
!  ... hp structure should be initialized by call to radar_simulator_init prior
!  ... to calling this subroutine.
!     Also ... Support of Morrison 2-moment style microphyscis (Np_matrix) added
!  ... Changes implement by Roj Marchand following work by Laura Fowler
!
!   10/2011  Modified ngate loop to go in either direction depending on flag
!     hp%radar_at_layer_one.  This affects the direction in which attenuation is summed.
!
!     Also removed called to AVINT for gas and hydrometeor attenuation and replaced with simple
!     summation. (Roger Marchand)
!
!
! ----- INPUTS -----

      logical, parameter  ::  DO_LUT_TEST = .false.
      logical, parameter  ::  DO_NP_TEST = .false.

      type(class_param), intent(inout) :: hp

      integer, intent(in) ::  nprof,ngate

      real undef
      real*8, dimension(nprof,ngate), intent(in) ::
     1 hgt_matrix, p_matrix,t_matrix,rh_matrix

      real*8, dimension(hp%nhclass,nprof,ngate), intent(in) ::
     1 hm_matrix
      real*8, dimension(hp%nhclass,nprof,ngate), intent(inout) ::
     1 re_matrix
      real*8, dimension(hp%nhclass,nprof,ngate), intent(in)    ::
     1 Np_matrix

! ----- OUTPUTS -----
      real*8, dimension(nprof,ngate), intent(out) :: Ze_non,Ze_ray,
     1 g_to_vol,dBZe,a_to_vol

! ----- OPTIONAL -----
      real*8, optional, dimension(nprof,ngate) ::
     1 g_to_vol_in,g_to_vol_out ! integrated atten due to gases, r>v (dB). This allows to output and then input
                                ! the same gaseous absorption in different calls. Optional to allow compatibility
                                ! with original version. A. Bodas April 2008.
!  real*8, dimension(nprof,ngate) :: kr_matrix

! ----- INTERNAL -----

      real, parameter :: one_third = 1.0/3.0
      real*8 :: t_kelvin
      integer ::
     1 phase,  ! 0=liquid, 1=ice
     2 ns      ! number of discrete drop sizes

      logical :: hydro          ! true=hydrometeor in vol, false=none
      real*8 ::
     1 rho_a,  ! air density (kg m^-3)
     2 gases   ! function: 2-way gas atten (dB/km)

      real*8, dimension(:), allocatable ::
     1 Di, Deq, ! discrete drop sizes (um)
     2 Ni,      ! discrete concentrations (cm^-3 um^-1)
     3 rhoi     ! discrete densities (kg m^-3)

      real*8, dimension(nprof, ngate) ::
     1 z_vol,  ! effective reflectivity factor (mm^6/m^3)
     2 z_ray,  ! reflectivity factor, Rayleigh only (mm^6/m^3)
     3 kr_vol, ! attenuation coefficient hydro (dB/km)
     4 g_vol   ! attenuation coefficient gases (dB/km)


      integer,parameter :: KR8 = selected_real_kind(15,300)
      real*8, parameter :: xx = -1.0_KR8
      real*8,  dimension(:), allocatable :: xxa
      real*8 :: kr, ze, zr, pi, scale_factor, tc, Re, ld, tmp1, ze2,
     1          kr2, apm, bpm
      real*8 :: half_a_atten_current,half_a_atten_above
      real*8 :: half_g_atten_current,half_g_atten_above
      integer*4 :: tp, i, j, k, pr, itt, iff

      real*8    step,base, Np
      integer*4 iRe_type,n,max_bin

      integer   start_gate,end_gate,d_gate

      logical :: g_to_vol_in_present, g_to_vol_out_present

! Logicals to avoid calling present within the loops
      g_to_vol_in_present  = present(g_to_vol_in)
      g_to_vol_out_present = present(g_to_vol_out)

!
! load scaling matricies from disk -- but only the first time this subroutine is called
!
      if(hp%load_scale_LUTs) then
!         call load_scale_LUTs(hp)
         hp%load_scale_LUTs=.false.
         hp%Z_scale_added_flag = .false. ! will be set true if scaling Look Up Tables are modified during run
      endif

      pi = acos(-1.0)

!   ----- Initialisation -----
      g_to_vol = 0.0
      a_to_vol = 0.0
      z_vol    = 0.0
      z_ray    = 0.0
      kr_vol   = 0.0

!   // loop over each range gate (ngate) ... starting with layer closest to the radar !
      if(hp%radar_at_layer_one) then
         start_gate=1
         end_gate=ngate
      d_gate=1
      else
         start_gate=ngate
         end_gate=1
      d_gate=-1
      endif
      do k=start_gate,end_gate,d_gate
! // loop over each profile (nprof)
         do pr=1,nprof
            t_kelvin = t_matrix(pr,k)
!     :: determine if hydrometeor(s) present in volume
            hydro = .false.
            do j=1,hp%nhclass
               if ((hm_matrix(j,pr,k) > 1E-12) .and.
     1             (hp%dtype(j) > 0)) then
                  hydro = .true.
                  exit
               endif
            enddo

!     :: if there is hydrometeor in the volume
            if (hydro) then

               rho_a = (p_matrix(pr,k)*100.)/(287.0*(t_kelvin))
!       :: loop over hydrometeor type
               do tp=1,hp%nhclass
                  if (hm_matrix(tp,pr,k) <= 1E-12) cycle
                  phase = hp%phase(tp)
                  if (phase==0) then
                     itt = infind(hp%mt_ttl,t_kelvin)
                  else
                     itt = infind(hp%mt_tti,t_kelvin)
                  endif
                  if (re_matrix(tp,pr,k).eq.0) then
                     call calc_Re(hm_matrix(tp,pr,k),Np_matrix(tp,pr,k),
     1                            rho_a, hp%dtype(tp),hp%dmin(tp),
     2                            hp%dmax(tp),hp%apm(tp),hp%bpm(tp),
     3                            hp%rho(tp),hp%p1(tp),hp%p2(tp),
     4                            hp%p3(tp),Re)
                     re_matrix(tp,pr,k)=Re
                  else
                     if (Np_matrix(tp,pr,k)>0) then
!                        print *, 'Warning: Re and Np set for the same ',
!     1               'volume & hydrometeor type.  Np is being ignored.'
                     endif
                     Re = re_matrix(tp,pr,k)
                  endif

                  iRe_type=1
                  if(Re.gt.0) then
! determine index in to scale LUT
!
! distance between Re points (defined by "base" and "step") for
! each interval of size Re_BIN_LENGTH
! Integer asignment, avoids calling floor intrinsic

                     n=Re/Re_BIN_LENGTH
                     if (n>=Re_MAX_BIN) n=Re_MAX_BIN-1
                     step=hp%step_list(n+1)
                     base=hp%base_list(n+1)
                     iRe_type=Re/step
                     if (iRe_type.lt.1) iRe_type=1

                     Re=step*(iRe_type+0.5) ! set value of Re to closest value allowed in LUT.
                     iRe_type=iRe_type+base-int(n*Re_BIN_LENGTH/step)

! make sure iRe_type is within bounds
                     if (iRe_type.ge.nRe_types) then
!               write(*,*) 'Warning: size of Re exceed value permitted ', &
!                    'in Look-Up Table (LUT).  Will calculate. '
               ! no scaling allowed
                        iRe_type=nRe_types
                        hp%Z_scale_flag(tp,itt,iRe_type)=.false.
                     else
               ! set value in re_matrix to closest values in LUT
                        if (.not. DO_LUT_TEST) re_matrix(tp,pr,k)=Re
                     endif
                  endif
! use Ze_scaled, Zr_scaled, and kr_scaled ... if know them
! if not we will calculate Ze, Zr, and Kr from the distribution parameters
                  if( (.not. hp%Z_scale_flag(tp,itt,iRe_type)) .or.
     1                DO_LUT_TEST)  then
! :: create a distribution of hydrometeors within volume
                     select case(hp%dtype(tp))
                  case(4)
                     ns = 1
                     allocate(Di(ns),Ni(ns),rhoi(ns),xxa(ns),Deq(ns))
                     Di = hp%p1(tp)
                     Ni = 0.
                  case default
                     ns = nd    ! constant defined in radar_simulator_types.f90
                     allocate(Di(ns),Ni(ns),rhoi(ns),xxa(ns),Deq(ns))
                     Di = hp%D
                     Ni = 0.
                  end select
                  call dsd(hm_matrix(tp,pr,k),re_matrix(tp,pr,k),
     1                     Np_matrix(tp,pr,k),
     2                     Di,Ni,ns,hp%dtype(tp),rho_a,t_kelvin,
     3                     hp%dmin(tp),hp%dmax(tp),hp%apm(tp),
     4                     hp%bpm(tp), hp%rho(tp),hp%p1(tp),hp%p2(tp),
     5                     hp%p3(tp))

! calculate particle density
                  if (phase == 1) then
                     if (hp%rho(tp) < 0) then
! Use equivalent volume spheres.
                        hp%rho_eff(tp,1:ns,iRe_type) = 917 ! solid ice == equivalent volume approach
                        Deq = ( ( 6/pi*hp%apm(tp)/917 ) ** (1.0/3.0) ) *
     1                        ( (Di*1E-6) ** (hp%bpm(tp)/3.0) )  * 1E6
! alternative is to comment out above two lines and use the following block
! MG Mie approach - adjust density of sphere with D = D_characteristic to match particle density
!
                      ! hp%rho_eff(tp,1:ns,iRe_type) = (6/pi)*hp%apm(tp)*(Di*1E-6)**(hp%bpm(tp)-3)   !MG Mie approach

! as the particle size gets small it is possible that the mass to size relationship of
! (given by power law in hclass.data) can produce impossible results
! where the mass is larger than a solid sphere of ice.
! This loop ensures that no ice particle can have more mass/density larger than an ice sphere.
                      ! do i=1,ns
                      ! if(hp%rho_eff(tp,i,iRe_type) > 917 ) then
                      ! hp%rho_eff(tp,i,iRe_type) = 917
                      ! endif
                      ! enddo
                     else
! Equivalent volume sphere (solid ice rho_ice=917 kg/m^3).
                        hp%rho_eff(tp,1:ns,iRe_type) = 917
                        Deq=Di * ((hp%rho(tp)/917)**(1.0/3.0))
! alternative ... coment out above two lines and use the following for MG-Mie
! hp%rho_eff(tp,1:ns,iRe_type) = hp%rho(tp)   !MG Mie approach
                     endif
                  else
! I assume here that water phase droplets are spheres.
! hp%rho should be ~ 1000  or hp%apm=524 .and. hp%bpm=3
                     Deq = Di
                  endif

! calculate effective reflectivity factor of volume
                  xxa = -9.9
                  rhoi = hp%rho_eff(tp,1:ns,iRe_type)
                  call zeff(hp%freq,Deq,Ni,ns,hp%k2,t_kelvin,phase,
     1                      hp%do_ray, ze,zr,kr,xxa,xxa,rhoi)

! test code ... compare Np value input to routine with sum of DSD
! NOTE: if .not. DO_LUT_TEST, then you are checking the LUT approximation
! not just the DSD representation given by Ni
                  if(Np_matrix(tp,pr,k)>0 .and. DO_NP_TEST ) then
                     Np = path_integral(Ni,Di,1,ns-1)/rho_a*1E6
! Note: Representation is not great or small Re < 2
                     if((Np_matrix(tp,pr,k)-Np)/Np_matrix(tp,pr,k)>0.1)
     1                                                              then
                      write(*,*) 'Error: Np input does not match sum(N)'
                      write(*,*) tp,pr,k,Re,Ni(1),Ni(ns),10*log10(ze)
                      write(*,*) Np_matrix(tp,pr,k),Np,
     1                           (Np_matrix(tp,pr,k)-Np)
     2                          /Np_matrix(tp,pr,k)
                      write(*,*)
                     endif
                  endif

                  deallocate(Di,Ni,rhoi,xxa,Deq)

! LUT test code
! This segment of code compares full calculation to scaling result
                  if ( hp%Z_scale_flag(tp,itt,iRe_type) .and.
     1                 DO_LUT_TEST )  then
                     scale_factor=rho_a*hm_matrix(tp,pr,k)
! if more than 2 dBZe difference print error message/parameters.
                     if ( abs(10*log10(ze) -
     1                    10*log10(hp%Ze_scaled(tp,itt,iRe_type) *
     2                    scale_factor)) > 2 ) then
                        write(*,*) 'Roj Error:'! ',tp,itt,iRe_type,hp%Z_scale_flag(tp,itt,iRe_type),n,step,base
!                        write(*,*) 10*log10(ze),10*log10(hp%Ze_scaled(tp,itt,iRe_type) * scale_factor)
!                        write(*,*) hp%Ze_scaled(tp,itt,iRe_type),scale_factor
!                        write(*,*) re_matrix(tp,pr,k),Re
!                        write(*,*)
                     endif
                  endif

               else ! can use z scaling
                  scale_factor=rho_a*hm_matrix(tp,pr,k)
                  zr = hp%Zr_scaled(tp,itt,iRe_type) * scale_factor
                  ze = hp%Ze_scaled(tp,itt,iRe_type) * scale_factor
                  kr = hp%kr_scaled(tp,itt,iRe_type) * scale_factor
               endif            ! end z_scaling

               kr_vol(pr,k) = kr_vol(pr,k) + kr
               z_vol(pr,k)  = z_vol(pr,k)  + ze
               z_ray(pr,k)  = z_ray(pr,k)  + zr

! construct Ze_scaled, Zr_scaled, and kr_scaled ... if we can
               if ( .not. hp%Z_scale_flag(tp,itt,iRe_type) ) then
                  if (iRe_type>1) then
                     scale_factor=rho_a*hm_matrix(tp,pr,k)
                     hp%Ze_scaled(tp,itt,iRe_type) = ze/ scale_factor
                     hp%Zr_scaled(tp,itt,iRe_type) = zr/ scale_factor
                     hp%kr_scaled(tp,itt,iRe_type) = kr/ scale_factor
                     hp%Z_scale_flag(tp,itt,iRe_type) = .true.
                     hp%Z_scale_added_flag(tp,itt,iRe_type)=.true.
                  endif
               endif

            enddo               ! end loop of tp (hydrometeor type)

         else
!     :: volume is hydrometeor-free
            kr_vol(pr,k) = 0
            z_vol(pr,k)  = undef
            z_ray(pr,k)  = undef
         endif

!     :: attenuation due to hydrometeors between radar and volume
!
! NOTE old scheme integrates attenuation only for the layers ABOVE
! the current layer ... i.e. 1 to k-1 rather than 1 to k ...
! which may be a problem.   ROJ
! in the new scheme I assign half the attenuation to the current layer
         if(d_gate==1) then
! dheight calcuations assumes hgt_matrix points are the cell mid-points.
            if (k>2) then
! add to previous value to half of above layer + half of current layer
               a_to_vol(pr,k)=  a_to_vol(pr,k-1) +
     1                         (kr_vol(pr,k-1)+kr_vol(pr,k))*
     2                         (hgt_matrix(pr,k-1)-hgt_matrix(pr,k))
            else
               a_to_vol(pr,k)=  kr_vol(pr,k)*
     1                          (hgt_matrix(pr,k)-hgt_matrix(pr,k+1))
            endif
         else                   ! d_gate==-1
            if(k<ngate) then
! add to previous value half of above layer + half of current layer
               a_to_vol(pr,k) = a_to_vol(pr,k+1) +
     1         (                kr_vol(pr,k+1)+kr_vol(pr,k))*
     2                          (hgt_matrix(pr,k+1)-hgt_matrix(pr,k))
            else
               a_to_vol(pr,k)= kr_vol(pr,k)*(hgt_matrix(pr,k)-
     1                                         hgt_matrix(pr,k-1))
            endif
         endif

!     :: attenuation due to gaseous absorption between radar and volume
         if (g_to_vol_in_present) then
            g_to_vol(pr,k) = g_to_vol_in(pr,k)
         else
            if ( (hp%use_gas_abs == 1) .or. ((hp%use_gas_abs == 2) .and.
     1           (pr == 1)) ) then
               g_vol(pr,k) =
     1           gases(p_matrix(pr,k),t_kelvin,rh_matrix(pr,k),hp%freq)
               if (d_gate==1) then
                  if (k>1) then
! add to previous value to half of above layer + half of current layer
                     g_to_vol(pr,k) =  g_to_vol(pr,k-1) +
     1                                 0.5*(g_vol(pr,k-1)+g_vol(pr,k))*
     2                            (hgt_matrix(pr,k-1)-hgt_matrix(pr,k))
                  else
                     g_to_vol(pr,k)=  0.5*g_vol(pr,k)*
     1                            (hgt_matrix(pr,k)-hgt_matrix(pr,k+1))
                  endif
               else             ! d_gate==-1
                  if (k<ngate) then
! add to previous value to half of above layer + half of current layer
                     g_to_vol(pr,k) = g_to_vol(pr,k+1) +
     1                                0.5*(g_vol(pr,k+1)+g_vol(pr,k))*
     2                            (hgt_matrix(pr,k+1)-hgt_matrix(pr,k))
                  else
                     g_to_vol(pr,k)= 0.5*g_vol(pr,k)*
     1                            (hgt_matrix(pr,k)-hgt_matrix(pr,k-1))
                  endif
               endif
            elseif(hp%use_gas_abs == 2) then
! using value calculated for the first column
               g_to_vol(pr,k) = g_to_vol(1,k)
            elseif (hp%use_gas_abs == 0) then
               g_to_vol(pr,k) = 0
            endif
         endif

! Compute Rayleigh reflectivity, and full, attenuated reflectivity
         if ((hp%do_ray == 1) .and. (z_ray(pr,k) > 0)) then
            Ze_ray(pr,k) = 10*log10(z_ray(pr,k))
         else
            Ze_ray(pr,k) = undef
         endif
         if (z_vol(pr,k) > 0) then
            Ze_non(pr,k) = 10*log10(z_vol(pr,k))
            dBZe(pr,k) = Ze_non(pr,k)-a_to_vol(pr,k)-g_to_vol(pr,k)
         else
            dBZe(pr,k) = undef
            Ze_non(pr,k) = undef
         endif

      enddo                     ! end loop over pr (profile)

      enddo                     ! end loop of k (range gate)

! Output array with gaseous absorption
      if (g_to_vol_out_present) g_to_vol_out = g_to_vol

  ! save any updates made
!      if (hp%update_scale_LUTs) call save_scale_LUTs(hp)

      end subroutine radar_simulator

      subroutine prec_scops(npoints,nlev,ncol,ls_p_rate,cv_p_rate,
     &                      frac_out,prec_frac)


      implicit none

      INTEGER npoints       !  number of model points in the horizontal
      INTEGER nlev          !  number of model levels in column
      INTEGER ncol          !  number of subcolumns

      INTEGER i,j,ilev,ibox,cv_col

      REAL ls_p_rate(npoints,nlev),cv_p_rate(npoints,nlev)

      REAL frac_out(npoints,ncol,nlev) ! boxes gridbox divided up into
                              ! Equivalent of BOX in original version, but
                              ! indexed by column then row, rather than
                              ! by row then column
                              !TOA to SURFACE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      REAL prec_frac(npoints,ncol,nlev) ! 0 -> clear sky
                                        ! 1 -> LS precipitation
                                        ! 2 -> CONV precipitation
					! 3 -> both
                                        !TOA to SURFACE!!!!!!!!!!!!!!!!!!

      INTEGER flag_ls, flag_cv
      INTEGER frac_out_ls(npoints,ncol),frac_out_cv(npoints,ncol) !flag variables for
                       ! stratiform cloud and convective cloud in the vertical column

      cv_col = 0.05*ncol
      if (cv_col .eq. 0) cv_col=1

      do ilev=1,nlev
      do ibox=1,ncol
        do j=1,npoints
        prec_frac(j,ibox,ilev) = 0
        enddo
      enddo
      enddo

      do j=1,npoints
       do ibox=1,ncol
       frac_out_ls(j,ibox)=0
       frac_out_cv(j,ibox)=0
       flag_ls=0
       flag_cv=0
        do ilev=1,nlev
	 if (frac_out(j,ibox,ilev) .eq. 1) then
	  flag_ls=1
	 endif
	 if (frac_out(j,ibox,ilev) .eq. 2) then
	  flag_cv=1
	 endif
	enddo !loop over nlev
	if (flag_ls .eq. 1) then
	 frac_out_ls(j,ibox)=1
	endif
	if (flag_cv .eq. 1) then
	 frac_out_cv(j,ibox)=1
	endif
       enddo  ! loop over ncol
      enddo ! loop over npoints

!      initialize the top layer
       do j=1,npoints
        flag_ls=0
	flag_cv=0

        if (ls_p_rate(j,1) .gt. 0.) then
         do ibox=1,ncol ! possibility ONE
          if (frac_out(j,ibox,1) .eq. 1) then
           prec_frac(j,ibox,1) = 1
	   flag_ls=1
	  endif
	 enddo ! loop over ncol
	 if (flag_ls .eq. 0) then ! possibility THREE
	  do ibox=1,ncol
	   if (frac_out(j,ibox,2) .eq. 1) then
	    prec_frac(j,ibox,1) = 1
	    flag_ls=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_ls .eq. 0) then ! possibility Four
	  do ibox=1,ncol
	   if (frac_out_ls(j,ibox) .eq. 1) then
	    prec_frac(j,ibox,1) = 1
	    flag_ls=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_ls .eq. 0) then ! possibility Five
	  do ibox=1,ncol
!	  prec_frac(j,1:ncol,1) = 1
	  prec_frac(j,ibox,1) = 1
	  enddo ! loop over ncol
       	 endif
	endif
       ! There is large scale precipitation

        if (cv_p_rate(j,1) .gt. 0.) then
         do ibox=1,ncol ! possibility ONE
          if (frac_out(j,ibox,1) .eq. 2) then
           if (prec_frac(j,ibox,1) .eq. 0) then
	    prec_frac(j,ibox,1) = 2
	   else
	    prec_frac(j,ibox,1) = 3
	   endif
	   flag_cv=1
	  endif
	 enddo ! loop over ncol
	 if (flag_cv .eq. 0) then ! possibility THREE
	  do ibox=1,ncol
	   if (frac_out(j,ibox,2) .eq. 2) then
            if (prec_frac(j,ibox,1) .eq. 0) then
	     prec_frac(j,ibox,1) = 2
	    else
	     prec_frac(j,ibox,1) = 3
	    endif
	    flag_cv=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_cv .eq. 0) then ! possibility Four
	  do ibox=1,ncol
	   if (frac_out_cv(j,ibox) .eq. 1) then
            if (prec_frac(j,ibox,1) .eq. 0) then
	     prec_frac(j,ibox,1) = 2
	    else
	     prec_frac(j,ibox,1) = 3
	    endif
	    flag_cv=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_cv .eq. 0) then  ! possibility Five
	  do ibox=1,cv_col
            if (prec_frac(j,ibox,1) .eq. 0) then
	     prec_frac(j,ibox,1) = 2
	    else
	     prec_frac(j,ibox,1) = 3
	    endif
	  enddo !loop over cv_col
       	 endif
	endif
       ! There is convective precipitation

       enddo ! loop over npoints
!      end of initializing the top layer

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     working on the levels from top to surface
      do ilev=2,nlev
       do j=1,npoints
        flag_ls=0
	flag_cv=0

        if (ls_p_rate(j,ilev) .gt. 0.) then
         do ibox=1,ncol ! possibility ONE&TWO
          if ((frac_out(j,ibox,ilev) .eq. 1) .or.
     &       ((prec_frac(j,ibox,ilev-1) .eq. 1)
     &       .or. (prec_frac(j,ibox,ilev-1) .eq. 3))) then
           prec_frac(j,ibox,ilev) = 1
	   flag_ls=1
          endif
	 enddo ! loop over ncol
	 if ((flag_ls .eq. 0) .and. (ilev .lt. nlev)) then ! possibility THREE
	  do ibox=1,ncol
	   if (frac_out(j,ibox,ilev+1) .eq. 1) then
	    prec_frac(j,ibox,ilev) = 1
	    flag_ls=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_ls .eq. 0) then ! possibility Four
	  do ibox=1,ncol
	   if (frac_out_ls(j,ibox) .eq. 1) then
	    prec_frac(j,ibox,ilev) = 1
	    flag_ls=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_ls .eq. 0) then ! possibility Five
	  do ibox=1,ncol
!	  prec_frac(j,1:ncol,ilev) = 1
	  prec_frac(j,ibox,ilev) = 1
	  enddo ! loop over ncol
       	 endif
	endif ! There is large scale precipitation

        if (cv_p_rate(j,ilev) .gt. 0.) then
         do ibox=1,ncol ! possibility ONE&TWO
          if ((frac_out(j,ibox,ilev) .eq. 2) .or.
     &       ((prec_frac(j,ibox,ilev-1) .eq. 2)
     &       .or. (prec_frac(j,ibox,ilev-1) .eq. 3))) then
            if (prec_frac(j,ibox,ilev) .eq. 0) then
	     prec_frac(j,ibox,ilev) = 2
	    else
	     prec_frac(j,ibox,ilev) = 3
	    endif
	   flag_cv=1
          endif
	 enddo ! loop over ncol
	 if ((flag_cv .eq. 0) .and. (ilev .lt. nlev)) then ! possibility THREE
	  do ibox=1,ncol
	   if (frac_out(j,ibox,ilev+1) .eq. 2) then
            if (prec_frac(j,ibox,ilev) .eq. 0) then
	     prec_frac(j,ibox,ilev) = 2
	    else
	     prec_frac(j,ibox,ilev) = 3
	    endif
	    flag_cv=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_cv .eq. 0) then ! possibility Four
	  do ibox=1,ncol
	   if (frac_out_cv(j,ibox) .eq. 1) then
            if (prec_frac(j,ibox,ilev) .eq. 0) then
	     prec_frac(j,ibox,ilev) = 2
	    else
	     prec_frac(j,ibox,ilev) = 3
	    endif
	    flag_cv=1
	   endif
	  enddo ! loop over ncol
	 endif
	 if (flag_cv .eq. 0) then  ! possibility Five
	  do ibox=1,cv_col
            if (prec_frac(j,ibox,ilev) .eq. 0) then
	     prec_frac(j,ibox,ilev) = 2
	    else
	     prec_frac(j,ibox,ilev) = 3
	    endif
	  enddo !loop over cv_col
       	 endif
	endif ! There is convective precipitation

       enddo ! loop over npoints
      enddo ! loop over nlev

      end

      subroutine pf_to_mr(npoints,nlev,ncol,rain_ls,snow_ls,grpl_ls,
     &                    rain_cv,snow_cv,prec_frac,
     &                    p,t,mx_rain_ls,mx_snow_ls,mx_grpl_ls,
     &                    mx_rain_cv,mx_snow_cv)


      implicit none

      INTEGER npoints       !  number of model points in the horizontal
      INTEGER nlev          !  number of model levels in column
      INTEGER ncol          !  number of subcolumns

      INTEGER i,j,ilev,ibox

      REAL rain_ls(npoints,nlev),snow_ls(npoints,nlev) ! large-scale precipitation flux
      REAL grpl_ls(npoints,nlev)
      REAL rain_cv(npoints,nlev),snow_cv(npoints,nlev) ! convective precipitation flux

      REAL prec_frac(npoints,ncol,nlev) ! 0 -> clear sky
                                        ! 1 -> LS precipitation
                                        ! 2 -> CONV precipitation
                                        ! 3 -> both
      REAL mx_rain_ls(npoints,ncol,nlev),mx_snow_ls(npoints,ncol,nlev)
      REAL mx_grpl_ls(npoints,ncol,nlev)
      REAL mx_rain_cv(npoints,ncol,nlev),mx_snow_cv(npoints,ncol,nlev)
      REAL p(npoints,nlev),t(npoints,nlev)
      REAL ar,as,ag,br,bs,bg,nr,ns,ng,rho0,rhor,rhos,rhog,rho
      REAL term1r,term1s,term1g,term2r,term2s,term2g,term3
      REAL term4r_ls,term4s_ls,term4g_ls,term4r_cv,term4s_cv
      REAL term1x2r,term1x2s,term1x2g,t123r,t123s,t123g

      ! method from Khairoutdinov and Randall (2003 JAS)

      ! --- List of constants from Appendix B
      ! Constant in fall speed formula
      ar=842.
      as=4.84
      ag=94.5
      ! Exponent in fall speed formula
      br=0.8
      bs=0.25
      bg=0.5
      ! Intercept parameter
      nr=8.*1000.*1000.
      ns=3.*1000.*1000.
      ng=4.*1000.*1000.
      ! Densities for air and hydrometeors
      rho0=1.29
      rhor=1000.
      rhos=100.
      rhog=400.
      ! Term 1 of Eq. (A19).
      term1r=ar*17.8379/6.
      term1s=as*8.28508/6.
      term1g=ag*11.6317/6.
      ! Term 2 of Eq. (A19).
      term2r=(3.14159265*rhor*nr)**(-br/4.)
      term2s=(3.14159265*rhos*ns)**(-bs/4.)
      term2g=(3.14159265*rhog*ng)**(-bg/4.)

      term1x2r=term1r*term2r
      term1x2s=term1s*term2s
      term1x2g=term1g*term2g
      do ilev=1,nlev
        do j=1,npoints
            rho=p(j,ilev)/(287.05*t(j,ilev))
            term3=(rho0/rho)**0.5
            ! Term 4 of Eq. (A19).
            t123r=term1x2r*term3
            t123s=term1x2s*term3
            t123g=term1x2g*term3
            term4r_ls=rain_ls(j,ilev)/(t123r)
            term4s_ls=snow_ls(j,ilev)/(t123s)
            term4g_ls=grpl_ls(j,ilev)/(t123g)
            term4r_cv=rain_cv(j,ilev)/(t123r)
            term4s_cv=snow_cv(j,ilev)/(t123s)
            do ibox=1,ncol
                mx_rain_ls(j,ibox,ilev)=0.
                mx_snow_ls(j,ibox,ilev)=0.
                mx_grpl_ls(j,ibox,ilev)=0.
                mx_rain_cv(j,ibox,ilev)=0.
                mx_snow_cv(j,ibox,ilev)=0.
                if ((prec_frac(j,ibox,ilev) .eq. 1.) .or.
     &              (prec_frac(j,ibox,ilev) .eq. 3.)) then
                    mx_rain_ls(j,ibox,ilev)=(term4r_ls**(1./(1.+br/4.)))
     &                                     /rho
                    mx_snow_ls(j,ibox,ilev)=(term4s_ls**(1./(1.+bs/4.)))
     &                                     /rho
                    mx_grpl_ls(j,ibox,ilev)=(term4g_ls**(1./(1.+bg/4.)))
     &                                     /rho
                endif
                if ((prec_frac(j,ibox,ilev) .eq. 2.) .or.
     &              (prec_frac(j,ibox,ilev) .eq. 3.)) then
                    mx_rain_cv(j,ibox,ilev)=(term4r_cv**(1./(1.+br/4.)))
     &                                     /rho
                    mx_snow_cv(j,ibox,ilev)=(term4s_cv**(1./(1.+bs/4.)))
     &                                     /rho
                endif
            enddo ! loop over ncol
        enddo ! loop over npoints
      enddo ! loop over nlev

      end


      module format_input

      contains

! ----------------------------------------------------------------------------
! SUBROUTINE IRREG_TO_GRID
! ----------------------------------------------------------------------------
      subroutine irreg_to_grid(hgt_matrix,t_matrix,p_matrix,rh_matrix,
     1 env_hgt_matrix,env_t_matrix,env_p_matrix,env_rh_matrix)
      use array_lib
      implicit none

! Purpose:
!   Linearly interpolate sounding-level data to the hydrometeor-level
!   resolution
!
! Inputs:
!   [hgt_matrix]       hydrometeor-level heights
!   [env_hgt_matrix]   sounding-level heights
!   [env_t_matrix]     sounding-level temperatures
!   [env_p_matrix]     sounding-level pressures
!   [env_rh_matrix]    sounding-level relative humidities
!
! Outputs:
!   [t_matrix]         hydrometeor-level temperatures
!   [p_matrix]         hydrometeor-level pressures
!   [rh_matrix]        hydrometeor-level relative humidities
!
! Created:
!   08/28/2006  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      real*8, dimension(:,:), intent(in) ::
     1 hgt_matrix,env_hgt_matrix,env_t_matrix,env_p_matrix,env_rh_matrix

! ----- OUTPUTS -----
      real*8, dimension(:,:), intent(out) ::
     1 t_matrix,p_matrix,rh_matrix

! ----- INTERNAL -----
      integer :: nprof, i
      integer,parameter :: KR8 = selected_real_kind(15,300)

      nprof = size(hgt_matrix,1)
      do i=1,nprof
         call lin_interpolate(env_t_matrix(i,:),env_hgt_matrix(i,:),
     1    t_matrix(i,:),hgt_matrix(i,:),1000._KR8)
         call lin_interpolate(env_p_matrix(i,:),env_hgt_matrix(i,:),
     1    p_matrix(i,:),hgt_matrix(i,:),1000._KR8)
         call lin_interpolate(env_rh_matrix(i,:),env_hgt_matrix(i,:),
     1    rh_matrix(i,:),hgt_matrix(i,:),1000._KR8)
      enddo

      end subroutine irreg_to_grid

! ----------------------------------------------------------------------------
! SUBROUTINE ORDER_DATA
! ----------------------------------------------------------------------------
      subroutine order_data(hgt_matrix,hm_matrix,p_matrix,t_matrix,
     1                      rh_matrix,sfc_radar,hgt_reversed)
      implicit none

! Purpose:
!   Ensure that input data is in top-down order/bottom-up order,
!   for space-based/surface based radars, respectively
!
! Inputs:
!   [hgt_matrix]   heights
!   [hm_matrix]    mixing ratios
!   [t_matrix]     temperatures
!   [p_matrix]     pressures
!   [rh_matrix]    relative humidities
!   [sfc_radar]    1=surface radar, 0=spaceborne
!
! Outputs:
!   [hgt_matrix],[hm_matrix],[p_matrix,[t_matrix],[rh_matrix] in proper
!   order for input to the radar simulator routine
!   [hgt_reversed]   T=heights were reordered,F=heights were not reordered
!
! Note:
!   The order for all profiles is assumed to the same as the first profile.
!
! Created:
!   08/28/2006  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      integer, intent(in) :: sfc_radar

! ----- OUTPUTS -----
      real*8, dimension(:,:), intent(inout) ::
     1 hgt_matrix,p_matrix,t_matrix,rh_matrix
      real*8, dimension(:,:,:), intent(inout) ::
     1 hm_matrix
      logical, intent(out) :: hgt_reversed

! ----- INTERNAL -----
      integer :: ngate
      logical :: hgt_descending

      ngate = size(hgt_matrix,2)
      hgt_descending = hgt_matrix(1,1) > hgt_matrix(1,ngate)

! :: surface: heights must be ascending
! :: space-based: heights must be descending
      if (
     1 (sfc_radar == 1 .and. hgt_descending) .or.
     2 (sfc_radar == 0 .and. (.not. hgt_descending))
     3 )
     4 then

         hgt_matrix(:,:) = hgt_matrix(:,ngate:1:-1)
         hm_matrix(:,:,:) = hm_matrix(:,:,ngate:1:-1)
         p_matrix(:,:) = p_matrix(:,ngate:1:-1)
         t_matrix(:,:) = t_matrix(:,ngate:1:-1)
         rh_matrix(:,:) = rh_matrix(:,ngate:1:-1)

         hgt_reversed = .true.
      else
         hgt_reversed = .false.
      endif

      end subroutine order_data

      end module format_input



      module atmos_lib
      implicit none

      contains

! ----------------------------------------------------------------------------
! subroutine MCCLATCHEY
! ----------------------------------------------------------------------------
      subroutine mcclatchey(stype,hgt,prs,tk,rh)
      implicit none
!
! Purpose:
!   returns a standard atmospheric profile
!
! Input:
!   [stype]   type of profile to return
!             1 = mid-latitude summer
!             2 = mid-latitude winter
!             3 = tropical
!
! Outputs:
!   [hgt]     height (m)
!   [prs]     pressure (hPa)
!   [tk]      temperature (K)
!   [rh]      relative humidity (%)
!
! Created:
!   06/01/2006  John Haynes (haynes@atmos.colostate.edu)

! ----- INPUTS -----
      integer, intent(in) ::
     1 stype

      integer, parameter :: ndat = 33

! ----- OUTPUTS -----
      real*8, intent(out), dimension(ndat) ::
     1 hgt,                     ! height (m)
     2 prs,                     ! pressure (hPa)
     3 tk,                      ! temperature (K)
     4 rh                        ! relative humidity (%)

      hgt = (/0.00000,1000.00,2000.00,3000.00,4000.00,5000.00,
     1        6000.00,7000.00,8000.00,9000.00,10000.0,11000.0,
     2        12000.0,13000.0,14000.0,15000.0,16000.0,17000.0,
     3        18000.0,19000.0,20000.0,21000.0,22000.0,23000.0,
     4        24000.0,25000.0,30000.0,35000.0,40000.0,45000.0,
     5        50000.0,70000.0,100000./)

      select case(stype)

      case(1)
!   // mid-latitide summer
         prs = (/1013.00, 902.000, 802.000, 710.000, 628.000, 554.000,
     1           487.000, 426.000, 372.000, 324.000, 281.000, 243.000,
     2           209.000, 179.000, 153.000, 130.000, 111.000, 95.0000,
     3           81.2000, 69.5000, 59.5000, 51.0000, 43.7000, 37.6000,
     4           32.2000, 27.7000, 13.2000, 6.52000, 3.33000, 1.76000,
     5           0.951000,0.0671000,0.000300000/)

         tk =  (/294.000, 290.000, 285.000, 279.000, 273.000, 267.000,
     1           261.000, 255.000, 248.000, 242.000, 235.000, 229.000,
     2           222.000, 216.000, 216.000, 216.000, 216.000, 216.000,
     3           216.000, 217.000, 218.000, 219.000, 220.000, 222.000,
     4           223.000, 224.000, 234.000, 245.000, 258.000, 270.000,
     5           276.000, 218.000, 210.000/)

         rh =  (/74.8384, 63.4602, 55.0485, 45.4953, 39.3805, 31.7965,
     1           30.3958, 29.5966, 30.1626, 29.3624, 30.3334, 19.0768,
     2           11.0450, 6.61278, 3.67379, 2.79209, 2.35123, 2.05732,
     3           1.83690, 1.59930, 1.30655, 1.31890, 1.17620,0.994076,
     4    0.988566,0.989143,0.188288,0.0205613,0.00271164,0.000488798,
     5           0.000107066,0.000406489,7.68645e-06/)

      case(2)
!   // mid-latitude winter
      prs = (/1018.00, 897.300, 789.700, 693.800, 608.100, 531.300,
     1        462.700, 401.600, 347.300, 299.200, 256.800, 219.900,
     2        188.200, 161.000, 137.800, 117.800, 100.700, 86.1000,
     3        73.5000, 62.8000, 53.7000, 45.8000, 39.1000, 33.4000,
     4        28.6000, 24.3000, 11.1000, 5.18000, 2.53000, 1.29000,
     5        0.682000,0.0467000,0.000300000/)

      tk =  (/272.200, 268.700, 265.200, 261.700, 255.700, 249.700,
     1        243.700, 237.700, 231.700, 225.700, 219.700, 219.200,
     2        218.700, 218.200, 217.700, 217.200, 216.700, 216.200,
     3        215.700, 215.200, 215.200, 215.200, 215.200, 215.200,
     4        215.200, 215.200, 217.400, 227.800, 243.200, 258.500,
     5        265.700, 230.700, 210.200/)

      rh =  (/76.6175, 70.1686, 65.2478, 56.6267, 49.8755, 47.1765,
     1        44.0477, 31.0565, 23.0244, 19.6510, 17.8987, 17.4376,
     2        16.0621, 5.10608, 3.00679, 2.42293, 2.16406, 2.00901,
     3        1.90374, 1.98072, 1.81902, 2.06155, 2.06154, 2.18280,
     4      2.42531,2.70824,1.12105,0.108119,0.00944200,0.00115201,
     5        0.000221094,0.000101946,7.49350e-06/)

      case(3)
!   // tropical
      prs = (/1013.00, 904.000, 805.000, 715.000, 633.000, 559.000,
     1        492.000, 432.000, 378.000, 329.000, 286.000, 247.000,
     2        213.000, 182.000, 156.000, 132.000, 111.000, 93.7000,
     3        78.9000, 66.6000, 56.5000, 48.0000, 40.9000, 35.0000,
     4        30.0000, 25.7000, 12.2000, 6.00000, 3.05000, 1.59000,
     5        0.854000,0.0579000,0.000300000/)

      tk =  (/300.000, 294.000, 288.000, 284.000, 277.000, 270.000,
     1        264.000, 257.000, 250.000, 244.000, 237.000, 230.000,
     2        224.000, 217.000, 210.000, 204.000, 197.000, 195.000,
     3        199.000, 203.000, 207.000, 211.000, 215.000, 217.000,
     4        219.000, 221.000, 232.000, 243.000, 254.000, 265.000,
     5        270.000, 219.000, 210.000/)

      rh =  (/71.4334, 69.4097, 71.4488, 46.7724, 34.7129, 38.3820,
     1        33.7214, 32.0122, 30.2607, 24.5059, 19.5321, 13.2966,
     2        8.85795, 5.87496, 7.68644, 12.8879, 29.4976, 34.9351,
     3        17.1606, 9.53422, 5.10154, 3.45407, 2.11168, 1.76247,
     4   1.55162,1.37966,0.229799,0.0245943,0.00373686,0.000702138,
     5        0.000162076,0.000362055,7.68645e-06/)

      case default
!         WRITE(6,*) 'Must enter a profile type'
!         stop
         CALL XIT('COSP', -7)
      end select

      end subroutine mcclatchey

      end module atmos_lib


      MODULE MOD_COSP_TYPES
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_UTILS

      use radar_simulator_types, only: class_param, nd, mt_nd,
     1                                 dmax, dmin

      IMPLICIT NONE

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------------------- DERIVED TYPES ----------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  ! Configuration choices (simulators, variables)
      TYPE COSP_CONFIG
      logical :: Lradar_sim,Llidar_sim,Lisccp_sim,Lmodis_sim,Lmisr_sim,
     +           Lrttov_sim,Lceres_sim,
     1           Lstats,Lwrite_output,Lalbisccp,Latb532,Lboxptopisccp,
     2           Lboxtauisccp,LcfadDbze94,LcfadLidarsr532,Lclcalipso2,
     3           Lclcalipso,Lclhcalipso,Lclisccp,Lcllcalipso,
     4           Lclmcalipso,Lcltcalipso,Lcltlidarradar,Lpctisccp,
     5           Ldbze94,Ltauisccp,Lcltisccp,Llongitude,Llatitude,
     6           LparasolRefl,LclMISR,Lmeantbisccp,Lmeantbclrisccp,
     +           Lclcalipsoliq,Lclcalipsoice,Lclcalipsoun,
     +           Lclcalipsotmp,Lclcalipsotmpliq,Lclcalipsotmpice,
     +           Lclcalipsotmpun,
     +           Lcltcalipsoliq,Lcltcalipsoice,Lcltcalipsoun,
     +           Lclhcalipsoliq,Lclhcalipsoice,Lclhcalipsoun,
     +           Lclmcalipsoliq,Lclmcalipsoice,Lclmcalipsoun,
     +           Lcllcalipsoliq,Lcllcalipsoice,Lcllcalipsoun,
     7           Lfracout,LlidarBetaMol532,Ltbrttov,Linstant, Lswath,
     8           Lcltmodis,Lclwmodis,Lclimodis,Lclhmodis,Lclmmodis,
     9           Lcllmodis,Ltautmodis,Ltauwmodis,Ltauimodis,
     1           Ltautlogmodis,Ltauwlogmodis,Ltauilogmodis,
     2           Lreffclwmodis,Lreffclimodis,Lpctmodis,Llwpmodis,
     3           Liwpmodis,Lclmodis,Lcrimodis,Lcrlmodis,
     4           Lsimplereffmodis,Ltwotaumodis,Llcdncmodis

      character(len=32) :: out_list(N_OUT_LIST)
      END TYPE COSP_CONFIG

  ! Outputs from RTTOV
      TYPE COSP_RTTOV
      ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Nchan          ! Number of channels

      ! Brightness temperatures (Npoints,Nchan)
      real,pointer :: tbs(:,:)

      END TYPE COSP_RTTOV

  ! Outputs from MISR simulator
      TYPE COSP_MISR
      ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ntau           ! Number of tau intervals
      integer :: Nlevels        ! Number of cth levels

      ! --- (npoints,ntau,nlevels)
      !  the fraction of the model grid box covered by each of the MISR cloud types
      real,pointer :: fq_MISR(:,:,:)

      ! --- (npoints)
      real,pointer :: MISR_meanztop(:), MISR_cldarea(:)
      ! --- (npoints,nlevels)
      real,pointer :: MISR_dist_model_layertops(:,:)
      END TYPE COSP_MISR

  ! Outputs from ISCCP simulator
      TYPE COSP_ISCCP
      ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of columns
      integer :: Nlevels        ! Number of levels


      ! --- (npoints,tau=7,pressure=7)
      !  the fraction of the model grid box covered by each of the 49 ISCCP D level cloud types
      real,pointer :: fq_isccp(:,:,:)

      ! --- (npoints) ---
      ! The fraction of model grid box columns with cloud somewhere in them.
      ! This should equal the sum over all entries of fq_isccp
      real,pointer :: totalcldarea(:)
      ! mean all-sky 10.5 micron brightness temperature
      real,pointer ::  meantb(:)
      ! mean clear-sky 10.5 micron brightness temperature
      real,pointer ::  meantbclr(:)

      ! The following three means are averages over the cloudy areas only.  If no
      ! clouds are in grid box all three quantities should equal zero.

      !  mean cloud top pressure (mb) - linear averaging in cloud top pressure.
      real,pointer :: meanptop(:)
      !  mean optical thickness linear averaging in albedo performed.
      real,pointer :: meantaucld(:)
      ! mean cloud albedo. linear averaging in albedo performed
      real,pointer :: meanalbedocld(:)

      !--- (npoints,ncol) ---
      !  optical thickness in each column
      real,pointer :: boxtau(:,:)
      !  cloud top pressure (mb) in each column
      real,pointer :: boxptop(:,:)
! JNSC
      ! cloud top temperature (K) in each column
      real, pointer :: boxttop(:,:)
      ! cloud top layer index for each column (-999) if no cloud
      integer, pointer :: boxitop(:,:)
      END TYPE COSP_ISCCP

  ! Summary statistics from radar
      TYPE COSP_VGRID
      logical :: use_vgrid      ! Logical flag that indicates change of grid
      logical :: csat_vgrid     ! Flag for Cloudsat grid
      integer :: Npoints        ! Number of sampled points
      integer :: Ncolumns       ! Number of subgrid columns
      integer :: Nlevels        ! Number of model levels
      integer :: Nlvgrid        ! Number of levels of new grid
    ! Array with dimensions (Nlvgrid)
      real, dimension(:), pointer :: z,zl,zu ! Height and lower and upper boundaries of new levels
    ! Array with dimensions (Nlevels)
      real, dimension(:), pointer :: mz,mzl,mzu ! Height and lower and upper boundaries of model levels
      END TYPE COSP_VGRID

  ! Output data from lidar code
      TYPE COSP_SGLIDAR
    ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of columns
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors
      integer :: Nrefl          ! Number of parasol reflectances
    ! Arrays with dimensions (Npoints,Nlevels)
      real,dimension(:,:),pointer :: beta_mol ! Molecular backscatter
      real,dimension(:,:),pointer :: temp_tot
    ! Arrays with dimensions (Npoints,Ncolumns,Nlevels)
      real,dimension(:,:,:),pointer :: betaperp_tot ! Total backscattered signal
      real,dimension(:,:,:),pointer :: beta_tot ! Total backscattered signal
      real,dimension(:,:,:),pointer :: tau_tot ! Optical thickness integrated from top to level z
    ! Arrays with dimensions (Npoints,Ncolumns,Nrefl)
      real,dimension(:,:,:),pointer :: refl ! parasol reflectances
      END TYPE COSP_SGLIDAR

  ! Output data from radar code
      TYPE COSP_SGRADAR
    ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of columns
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors
    ! output vertical levels: spaceborne radar -> from TOA to SURFACE
    ! Arrays with dimensions (Npoints,Nlevels)
      real,dimension(:,:),pointer :: att_gas ! 2-way attenuation by gases [dBZ]
    ! Arrays with dimensions (Npoints,Ncolumns,Nlevels)
      real,dimension(:,:,:),pointer :: Ze_tot ! Effective reflectivity factor [dBZ]

      END TYPE COSP_SGRADAR


  ! Summary statistics from radar
      TYPE COSP_RADARSTATS
      integer :: Npoints        ! Number of sampled points
      integer :: Ncolumns       ! Number of subgrid columns
      integer :: Nlevels        ! Number of model levels
      integer :: Nhydro         ! Number of hydrometeors
    ! Array with dimensions (Npoints,dBZe_bins,Nlevels)
      real, dimension(:,:,:), pointer :: cfad_ze ! Ze CFAD
    ! Array with dimensions (Npoints)
      real,dimension(:),pointer :: radar_lidar_tcc ! Radar&lidar total cloud amount, grid-box scale
    ! Arrays with dimensions (Npoints,Nlevels)
      real, dimension(:,:),pointer :: lidar_only_freq_cloud
      END TYPE COSP_RADARSTATS

  ! Summary statistics from lidar
      TYPE COSP_LIDARSTATS
      integer :: Npoints        ! Number of sampled points
      integer :: Ncolumns       ! Number of subgrid columns
      integer :: Nlevels        ! Number of model levels
      integer :: Nhydro         ! Number of hydrometeors
      integer :: Nrefl          ! Number of parasol reflectances

    ! Arrays with dimensions (SR_BINS)
      real, dimension(:),pointer :: srbval ! SR bins in cfad_sr
    ! Arrays with dimensions (Npoints,SR_BINS,Nlevels)
      real, dimension(:,:,:),pointer :: cfad_sr ! CFAD of scattering ratio
    ! Arrays with dimensions (Npoints,Nlevels)
      real, dimension(:,:),pointer :: lidarcld ! 3D "lidar" cloud fraction
    ! Arrays with dimensions (Npoints,LIDAR_NCAT)
      real, dimension(:,:),pointer :: cldlayer ! low, mid, high-level lidar cloud cover
    ! Arrays with dimensions (Npoints,Nlevels,Nphase)
      real, dimension(:,:,:),pointer :: lidarcldphase ! 3D "lidar" phase cloud fraction
    ! Arrays with dimensions (Npoints,LIDAR_NCAT,Nphase)
      real, dimension(:,:,:),pointer :: cldlayerphase ! low, mid, high-level lidar phase cloud cover
    ! Arrays with dimensions (Npoints,Ntemps,Nphase)
      real, dimension(:,:,:),pointer :: lidarcldtmp ! 3D "lidar" phase cloud temperature
    ! Arrays with dimensions (Npoints,PARASOL_NREFL)
      real, dimension(:,:),pointer :: parasolrefl ! mean parasol reflectance

      END TYPE COSP_LIDARSTATS


  ! Input data for simulator. Subgrid scale.
  ! Input data from SURFACE to TOA
      TYPE COSP_SUBGRID
    ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of columns
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors

      real,dimension(:,:,:),pointer :: prec_frac ! Subgrid precip array. Dimensions (Npoints,Ncolumns,Nlevels)
      real,dimension(:,:,:),pointer :: frac_out ! Subgrid cloud array. Dimensions (Npoints,Ncolumns,Nlevels)
! Waste of memory but put subcolumns into this structure to pass into
! COSP with minimal modifications to code
      real,dimension(:,:,:),pointer :: mr_liq ! Non-precipitating cloud liquid mixing ratio
      real,dimension(:,:,:),pointer :: mr_ice ! Non-precipitating cloud ice mixing ratio
      real,dimension(:,:,:),pointer :: reff_liq ! Non-precipitating cloud liquid effective radius
      real,dimension(:,:,:),pointer :: reff_ice ! Non-precipitating cloud ice effective radius
      real,dimension(:,:,:),pointer :: dtau_s_l ! Stratiform liquid cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dtau_c_l ! Convective liquid cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dems_s_l ! Stratiform liquid cloud emissivity at ~10.5 microns
      real,dimension(:,:,:),pointer :: dems_c_l ! Convective liquid cloud emissivity at ~10.5 microns
      real,dimension(:,:,:),pointer :: dtau_s_i ! Stratiform ice cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dtau_c_i ! Convective ice cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dems_s_i ! Stratiform ice cloud emissivity at ~10.5 microns
      real,dimension(:,:,:),pointer :: dems_c_i ! Convective ice cloud emissivity at ~10.5 microns
      real,dimension(:,:,:),pointer :: dtau_s   ! Stratiform liquid+ice cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dtau_c   ! Convective liquid+ice cloud optical thickness at ~0.65 microns
      real,dimension(:,:,:),pointer :: dems_s   ! Stratiform liquid+ice cloud emissivity at ~10.5 microns
      real,dimension(:,:,:),pointer :: dems_c   ! Convective liquid+ice cloud emissivity at ~10.5 microns

      END TYPE COSP_SUBGRID

  ! Input data for simulator at Subgrid scale.
  ! Used on a reduced number of points
      TYPE COSP_SGHYDRO
    ! Dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of columns
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors
      real,dimension(:,:,:,:),pointer :: mr_hydro ! Mixing ratio of each hydrometeor
                                                  ! (Npoints,Ncolumns,Nlevels,Nhydro) [kg/kg]
      real,dimension(:,:,:,:),pointer :: Reff     ! Effective Radius of each hydrometeor
                                                  ! (Reff==0 means use default size)
                                                  ! (Npoints,Ncolumns,Nlevels,Nhydro) [m]
      real,dimension(:,:,:,:),pointer :: Np       ! Total # concentration each hydrometeor
                                                  ! (Optional, ignored if Reff > 0).
                                                  ! (Npoints,Ncolumns,Nlevels,Nhydro) [#/kg]
                                                  ! Np = Ntot / rho_a  = [#/m^3] / [kg/m^3)
                                                  ! added by Roj with Quickbeam V3
      END TYPE COSP_SGHYDRO

  ! Input data for simulator. Gridbox scale.
      TYPE COSP_GRIDBOX
    ! Scalars and dimensions
      integer :: Npoints        ! Number of gridpoints
      integer :: Nlevels        ! Number of levels
      integer :: Ncolumns       ! Number of columns
      integer :: Nhydro         ! Number of hydrometeors
      integer :: Nprmts_max_hydro ! Max number of parameters for hydrometeor size distributions
      integer :: Naero          ! Number of aerosol species
      integer :: Nprmts_max_aero ! Max number of parameters for aerosol size distributions
      integer :: Npoints_it     ! Max number of gridpoints to be processed in one iteration

    ! Time [days]
      double precision :: time
      double precision :: time_bnds(2)

    ! Radar ancillary info
      real :: radar_freq,      ! Radar frequency [GHz]
     1         k2 ! |K|^2, -1=use frequency dependent default
      integer :: surface_radar, ! surface=1, spaceborne=0
     1	       use_mie_tables, ! use a precomputed loopup table? yes=1,no=0
     2	       use_gas_abs, ! include gaseous absorption? yes=1,no=0
     3	       do_ray, ! calculate/output Rayleigh refl=1, not=0
     4	       melt_lay ! melting layer model off=0, on=1

    ! structures used by radar simulator that need to be set only ONCE per radar configuration (e.g. freq, pointing direction) ... added by roj Feb 2008
      type(class_param) ::  hp	! structure used by radar simulator to store Ze and N scaling constants and other information
!      type(mie)::  mt		! structure used by radar simulator to store mie LUT information
      integer :: nsizes         ! number of discrete drop sizes (um) used to represent the distribution

    ! Lidar
      integer :: lidar_ice_type !ice particle shape hypothesis in lidar calculations
                                !(ice_type=0 for spheres, ice_type=1 for non spherical particles)

    ! Radar
      logical ::  use_precipitation_fluxes ! True if precipitation fluxes are input to the algorithm
      logical ::  use_reff      ! True if Reff is to be used by radar

    ! Geolocation (Npoints)
      real,dimension(:),pointer :: longitude ! longitude [degrees East]
      real,dimension(:),pointer :: latitude ! latitude [deg North]
    ! Gridbox information (Npoints,Nlevels)
      real,dimension(:,:),pointer :: zlev ! Height of model levels [m]
      real,dimension(:,:),pointer :: zlev_half ! Height at half model levels [m] (Bottom of model layer)
      real,dimension(:,:),pointer :: dlev ! Depth of model levels  [m]
      real,dimension(:,:),pointer :: p ! Pressure at full model levels [Pa]
      real,dimension(:,:),pointer :: ph ! Pressure at half model levels [Pa]
      real,dimension(:,:),pointer :: T ! Temperature at model levels [K]
      real,dimension(:,:),pointer :: q ! Relative humidity to water (%)
      real,dimension(:,:),pointer :: sh ! Specific humidity to water [kg/kg]
      real,dimension(:,:),pointer :: dtau_s ! mean 0.67 micron optical depth of stratiform
                                            !  clouds in each model level
                                            !  NOTE:  this the cloud optical depth of only the
                                            !  cloudy part of the grid box, it is not weighted
                                            !  with the 0 cloud optical depth of the clear
                                            !         part of the grid box
      real,dimension(:,:),pointer :: dtau_c !  mean 0.67 micron optical depth of convective
                                            !  clouds in each model level.  Same note applies as in dtau_s.
      real,dimension(:,:),pointer :: dem_s !  10.5 micron longwave emissivity of stratiform
                                           !  clouds in each model level.  Same note applies as in dtau_s.
      real,dimension(:,:),pointer :: dem_c !  10.5 micron longwave emissivity of convective
                                           !  clouds in each model level.  Same note applies as in dtau_s.
      real,dimension(:,:),pointer :: mr_ozone !  Ozone mass mixing ratio [kg/kg]
      real, dimension(:,:),pointer :: cdnc    ! Liquid cloud droplet number concentration

    ! Point information (Npoints)
      real,dimension(:),pointer :: land !Landmask [0 - Ocean, 1 - Land]
      real,dimension(:),pointer :: psfc !Surface pressure [Pa]
      real,dimension(:),pointer :: sunlit ! (npoints) 1 for day points, 0 for nightime
      real,dimension(:),pointer :: skt ! Skin temperature (K)
      real,dimension(:),pointer :: u_wind ! eastward wind [m s-1]
      real,dimension(:),pointer :: v_wind ! northward wind [m s-1]

    ! TOTAL and CONV cloud fraction for SCOPS
      real,dimension(:,:),pointer :: tca ! Total cloud fraction
      real,dimension(:,:),pointer :: cca ! Convective cloud fraction
    ! Precipitation fluxes on model levels
      real,dimension(:,:),pointer :: rain_ls ! large-scale precipitation flux of rain [kg/m2.s]
      real,dimension(:,:),pointer :: rain_cv ! convective precipitation flux of rain [kg/m2.s]
      real,dimension(:,:),pointer :: snow_ls ! large-scale precipitation flux of snow [kg/m2.s]
      real,dimension(:,:),pointer :: snow_cv ! convective precipitation flux of snow [kg/m2.s]
      real,dimension(:,:),pointer :: grpl_ls ! large-scale precipitation flux of graupel [kg/m2.s]

    ! Hydrometeors concentration and distribution parameters
!     real,dimension(:,:,:),pointer :: fr_hydro ! Fraction of the gridbox occupied by each hydrometeor (Npoints,Nlevels,Nhydro)
      real,dimension(:,:,:),pointer :: mr_hydro ! Mixing ratio of each hydrometeor (Npoints,Nlevels,Nhydro) [kg/kg]
      real,dimension(:,:),pointer   :: dist_prmts_hydro !Distributional parameters for hydrometeors (Nprmts_max_hydro,Nhydro)

    ! Effective radius [m]. (Npoints,Nlevels,Nhydro) -- OPTIONAL, value of 0 mean use fixed default
      real,dimension(:,:,:),pointer :: Reff

    ! Total Number Concentration [#/kg]. (Npoints,Nlevels,Nhydro) -- OPTIONAL, value of 0 mean use fixed default
      real,dimension(:,:,:),pointer :: Np ! added by Roj with Quickbeam V3

    ! Aerosols concentration and distribution parameters
      real,dimension(:,:,:),pointer :: conc_aero ! Aerosol concentration for each species (Npoints,Nlevels,Naero)
      integer,dimension(:),pointer :: dist_type_aero ! Particle size distribution type for each aerosol species (Naero)
      real,dimension(:,:,:,:),pointer :: dist_prmts_aero ! Distributional parameters for aerosols
                                                       ! (Npoints,Nlevels,Nprmts_max_aero,Naero)
    ! ISCCP simulator inputs
      integer :: isccp_top_height !  1 = adjust top height using both a computed
                                  !  infrared brightness temperature and the visible
                                  !  optical depth to adjust cloud top pressure. Note
                                  !  that this calculation is most appropriate to compare
                                  !  to ISCCP data during sunlit hours.
                                  !  2 = do not adjust top height, that is cloud top
                                  !  pressure is the actual cloud top pressure
                                  !  in the model
                                  !  3 = adjust top height using only the computed
                                  !  infrared brightness temperature. Note that this
                                  !  calculation is most appropriate to compare to ISCCP
                                  !  IR only algortihm (i.e. you can compare to nighttime
                                  !  ISCCP data with this option)
      integer :: isccp_top_height_direction ! direction for finding atmosphere pressure level
                                            ! with interpolated temperature equal to the radiance
                                            ! determined cloud-top temperature
                                            ! 1 = find the *lowest* altitude (highest pressure) level
                                            ! with interpolated temperature equal to the radiance
                                            ! determined cloud-top temperature
                                            ! 2 = find the *highest* altitude (lowest pressure) level
                                            ! with interpolated temperature equal to the radiance
                                            ! determined cloud-top temperature
                                            ! ONLY APPLICABLE IF top_height EQUALS 1 or 3
                                            ! 1 = default setting, and matches all versions of
                                            ! ISCCP simulator with versions numbers 3.5.1 and lower
                                            ! 2 = experimental setting
      integer :: isccp_overlap  !  overlap type (1=max, 2=rand, 3=max/rand)
! JNSC
!      real :: isccp_emsfc_lw    ! 10.5 micron emissivity of surface (fraction)
      real,dimension(:),pointer :: isccp_emsfc_lw    ! 10.5 micron emissivity of surface (fraction)

    ! RTTOV inputs/options
      integer :: plat           ! satellite platform
      integer :: sat            ! satellite
      integer :: inst           ! instrument
      integer :: Nchan     ! Number of channels to be computed
      integer, dimension(:), pointer :: Ichan ! Channel numbers
      real,    dimension(:), pointer :: Surfem ! Surface emissivity
      real    :: ZenAng         ! Satellite Zenith Angles
      real :: co2,ch4,n2o,co    ! Mixing ratios of trace gases

      END TYPE COSP_GRIDBOX

  ! Summary statistics from radar
      TYPE COSP_CERESSTATS

    ! Array with dimensions (Npoints,Nceres)
      real, dimension(:,:), pointer ::
     + c_ceres_cf,    ! CERES cloud fractions in pressure ranges
     + c_ceres_ctp,   ! CERES cloud top pressure in pressure ranges
     + c_ceres_tau,   ! CERES linear average of cloud tau in pressure ranges
     + c_ceres_lntau, ! CERES linear average of ln(cloud tau) in pressure ranges
     + c_ceres_cnt,   ! CERES count of cloud occurence in layers
     + c_ceres_lwp,   ! Liquid water path for cloud exposed
     + c_ceres_iwp,   ! Ice water path for cloud exposed
     + c_ceres_cfl,   ! Fraction of cloud exposed with liquid in it
     + c_ceres_cfi,   ! Fraction of cloud exposed with ice in it
     + c_ceres_cdnc,  ! Cloud droplet number concentration
     + c_ceres_rel,   ! Cloud top effective radius for liquid cloud droplets
     + c_ceres_clm    ! Fraction of liquid for cloud microphysics
      END TYPE COSP_CERESSTATS

      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_RTTOV -------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_RTTOV(cfg,Npoints,Nchan,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Nchan ! Number of channels
      type(cosp_rttov),intent(out) :: x
! Local variables
      integer :: i,j

! Allocate minumum storage if simulator not used
      if (cfg%Lrttov_sim) then
         i = Npoints
         j = Nchan
      else
         i = 1
         j = 1
      endif
      x%Npoints  = i
      x%Nchan    = j

    ! --- Allocate arrays ---
      allocate(x%tbs(Npoints, Nchan))
    ! --- Initialise to zero ---
      x%tbs     = 0.0
      END SUBROUTINE CONSTRUCT_COSP_RTTOV

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_RTTOV ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_RTTOV(x)
      type(cosp_rttov),intent(inout) :: x

    ! --- Deallocate arrays ---
      deallocate(x%tbs)
      END SUBROUTINE FREE_COSP_RTTOV

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_MISR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_MISR(cfg,Npoints,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of gridpoints
      type(cosp_misr),intent(out) :: x
    ! Local variables
      integer :: i,j,k


    ! Allocate minumum storage if simulator not used

      if (cfg%Lmisr_sim) then
         i = Npoints
         j = 7
         k = MISR_N_CTH
      else
         i = 1
         j = 1
         k = 1
      endif

    ! Dimensions
      x%Npoints = i
      x%Ntau    = j
      x%Nlevels = k

    ! allocate space for MISR simulator outputs ...
      allocate(x%fq_MISR(i,j,k), x%MISR_meanztop(i),x%MISR_cldarea(i),
     1         x%MISR_dist_model_layertops(i,k))
      x%fq_MISR = 0.0
      x%MISR_meanztop = 0.0
      x%MISR_cldarea = 0.0
      x%MISR_dist_model_layertops = 0.0

      END SUBROUTINE CONSTRUCT_COSP_MISR
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_MISR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_MISR(x)
      type(cosp_misr),intent(inout) :: x
      deallocate(x%fq_MISR, x%MISR_meanztop,x%MISR_cldarea,
     1           x%MISR_dist_model_layertops)

      END SUBROUTINE FREE_COSP_MISR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_ISCCP ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_ISCCP(cfg,Npoints,Ncolumns,Nlevels,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Ncolumns ! Number of subgrid columns
      integer,intent(in) :: Nlevels ! Number of model levels
      type(cosp_isccp),intent(out) :: x
    ! Local variables
      integer :: i,j,k

    ! Allocate minumum storage if simulator not used
      if (cfg%Lisccp_sim) then
         i = Npoints
         j = Ncolumns
         k = Nlevels
      else
         i = 1
         j = 1
         k = 1
      endif

    ! Dimensions
      x%Npoints  = i
      x%Ncolumns = j
      x%Nlevels  = k

    ! --- Allocate arrays ---
      allocate(x%fq_isccp(i,7,7), x%totalcldarea(i),
     1         x%meanptop(i), x%meantaucld(i),
     2         x%meantb(i), x%meantbclr(i),
     3         x%boxtau(i,j), x%boxptop(i,j),
     +         x%boxttop(i,j),  x%boxitop(i,j),
     4         x%meanalbedocld(i))
    ! --- Initialise to zero ---
      x%fq_isccp     = 0.0
      x%totalcldarea = 0.0
      x%meanptop     = 0.0
      x%meantaucld   = 0.0
      x%meantb       = 0.0
      x%meantbclr    = 0.0
      x%boxtau       = 0.0
      x%boxptop      = 0.0
      x%boxttop      = 0.0
      x%boxitop      = 0
      x%meanalbedocld= 0.0
      END SUBROUTINE CONSTRUCT_COSP_ISCCP

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_ISCCP -----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_ISCCP(x)
      type(cosp_isccp),intent(inout) :: x

      deallocate(x%fq_isccp, x%totalcldarea,
     1           x%meanptop, x%meantaucld, x%meantb, x%meantbclr,
     2           x%boxtau, x%boxptop, x%boxttop, x%boxitop,
     +           x%meanalbedocld)
      END SUBROUTINE FREE_COSP_ISCCP

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_VGRID ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_VGRID(gbx,Nlvgrid,use_vgrid,cloudsat,x)
      type(cosp_gridbox),intent(in) :: gbx ! Gridbox information
      integer,intent(in) :: Nlvgrid ! Number of new levels
      logical,intent(in) :: use_vgrid ! Logical flag that controls the output on a different grid
      logical,intent(in) :: cloudsat ! TRUE if a CloudSat like grid (480m) is requested
      type(cosp_vgrid),intent(out) :: x

    ! Local variables
      integer :: i
      real :: zstep

      x%use_vgrid  = use_vgrid
      x%csat_vgrid = cloudsat

    ! Dimensions
      x%Npoints  = gbx%Npoints
      x%Ncolumns = gbx%Ncolumns
      x%Nlevels  = gbx%Nlevels

    ! --- Allocate arrays ---
      if (use_vgrid) then
         x%Nlvgrid = Nlvgrid
      else
         x%Nlvgrid = gbx%Nlevels
      endif
      allocate(x%z(x%Nlvgrid),x%zl(x%Nlvgrid),x%zu(x%Nlvgrid))
      allocate(x%mz(x%Nlevels),x%mzl(x%Nlevels),x%mzu(x%Nlevels))

    ! --- Model vertical levels ---
    ! Use height levels of first model gridbox
      x%mz  = gbx%zlev(1,:)
      x%mzl = gbx%zlev_half(1,:)
      x%mzu(1:x%Nlevels-1) = gbx%zlev_half(1,2:x%Nlevels)
      x%mzu(x%Nlevels) = gbx%zlev(1,x%Nlevels)
     1                 + (gbx%zlev(1,x%Nlevels) - x%mzl(x%Nlevels))

      if (use_vgrid) then
      ! --- Initialise to zero ---
         x%z  = 0.0
         x%zl = 0.0
         x%zu = 0.0
         if (cloudsat) then     ! --- CloudSat grid requested ---
            zstep = 480.0
         else
         ! Other grid requested. Constant vertical spacing with top at 20 km
            zstep = 20000.0/x%Nlvgrid
         endif
         do i=1,x%Nlvgrid
            x%zl(i) = (i-1)*zstep
            x%zu(i) = i*zstep
         enddo
         x%z = (x%zl + x%zu)/2.0
      else
         x%z  = x%mz
         x%zl = x%mzl
         x%zu = x%mzu
      endif

      END SUBROUTINE CONSTRUCT_COSP_VGRID

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------ SUBROUTINE FREE_COSP_VGRID ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_VGRID(x)
      type(cosp_vgrid),intent(inout) :: x

      deallocate(x%z, x%zl, x%zu, x%mz, x%mzl, x%mzu)
      END SUBROUTINE FREE_COSP_VGRID

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_SGLIDAR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_SGLIDAR(cfg,Npoints,Ncolumns,Nlevels,
     1                                  Nhydro,Nrefl,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Ncolumns ! Number of subgrid columns
      integer,intent(in) :: Nlevels ! Number of model levels
      integer,intent(in) :: Nhydro ! Number of hydrometeors
      integer,intent(in) :: Nrefl ! Number of parasol reflectances ! parasol
      type(cosp_sglidar),intent(out) :: x
    ! Local variables
      integer :: i,j,k,l,m

    ! Allocate minumum storage if simulator not used
      if (cfg%Llidar_sim) then
         i = Npoints
         j = Ncolumns
         k = Nlevels
         l = Nhydro
         m = Nrefl
      else
         i = 1
         j = 1
         k = 1
         l = 1
         m = 1
      endif

    ! Dimensions
      x%Npoints  = i
      x%Ncolumns = j
      x%Nlevels  = k
      x%Nhydro   = l
      x%Nrefl    = m

    ! --- Allocate arrays ---
      allocate(x%beta_mol(i,k), x%beta_tot(i,j,k),
     1         x%tau_tot(i,j,k),x%refl(i,j,m),
     2         x%temp_tot(i,k),x%betaperp_tot(i,j,k))
    ! --- Initialise to zero ---
      x%beta_mol   = 0.0
      x%beta_tot   = 0.0
      x%tau_tot    = 0.0
      x%refl       = 0.0        ! parasol
      x%temp_tot   	= 0.0
      x%betaperp_tot 	= 0.0
      END SUBROUTINE CONSTRUCT_COSP_SGLIDAR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------ SUBROUTINE FREE_COSP_SGLIDAR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_SGLIDAR(x)
      type(cosp_sglidar),intent(inout) :: x

      deallocate(x%beta_mol, x%beta_tot, x%tau_tot, x%refl,
     1           x%temp_tot, x%betaperp_tot)

      END SUBROUTINE FREE_COSP_SGLIDAR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_SGRADAR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_SGRADAR(cfg,Npoints,Ncolumns,Nlevels,
     1                                  Nhydro,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Ncolumns ! Number of subgrid columns
      integer,intent(in) :: Nlevels ! Number of model levels
      integer,intent(in) :: Nhydro ! Number of hydrometeors
      type(cosp_sgradar),intent(out) :: x
    ! Local variables
      integer :: i,j,k,l

      if (cfg%Lradar_sim) then
         i = Npoints
         j = Ncolumns
         k = Nlevels
         l = Nhydro
      else                      ! Allocate minumum storage if simulator not used
         i = 1
         j = 1
         k = 1
         l = 1
      endif

    ! Dimensions
      x%Npoints  = i
      x%Ncolumns = j
      x%Nlevels  = k
      x%Nhydro   = l

    ! --- Allocate arrays ---
      allocate(x%att_gas(i,k), x%Ze_tot(i,j,k))
    ! --- Initialise to zero ---
      x%att_gas   = 0.0
      x%Ze_tot    = 0.0
    ! The following line give a compilation error on the Met Office NEC
!     call zero_real(x%Z_hydro, x%att_hydro)
!     f90: error(666): cosp_types.f90, line nnn:
!                                        Actual argument corresponding to dummy
!                                        argument of ELEMENTAL subroutine
!                                        "zero_real" with INTENET(OUT) attribute
!                                        is not array.
      END SUBROUTINE CONSTRUCT_COSP_SGRADAR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------ SUBROUTINE FREE_COSP_SGRADAR ----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_SGRADAR(x)
      type(cosp_sgradar),intent(inout) :: x

      deallocate(x%att_gas, x%Ze_tot)
      END SUBROUTINE FREE_COSP_SGRADAR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------- SUBROUTINE CONSTRUCT_COSP_RADARSTATS ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_RADARSTATS(cfg,Npoints,Ncolumns,Nlevels,
     1                                     Nhydro,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Ncolumns ! Number of subgrid columns
      integer,intent(in) :: Nlevels ! Number of model levels
      integer,intent(in) :: Nhydro ! Number of hydrometeors
      type(cosp_radarstats),intent(out) :: x
    ! Local variables
      integer :: i,j,k,l

    ! Allocate minumum storage if simulator not used

      if (cfg%Lradar_sim) then
         i = Npoints
         j = Ncolumns
         k = Nlevels
         l = Nhydro
      else
         i = 1
         j = 1
         k = 1
         l = 1
      endif

    ! Dimensions
      x%Npoints  = i
      x%Ncolumns = j
      x%Nlevels  = k
      x%Nhydro   = l

    ! --- Allocate arrays ---
      allocate(x%cfad_ze(i,DBZE_BINS,k),x%lidar_only_freq_cloud(i,k))
      allocate(x%radar_lidar_tcc(i))
    ! --- Initialise to zero ---
      x%cfad_ze = 0.0
      x%lidar_only_freq_cloud = 0.0
      x%radar_lidar_tcc = 0.0
      END SUBROUTINE CONSTRUCT_COSP_RADARSTATS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------ SUBROUTINE FREE_COSP_RADARSTATS -------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_RADARSTATS(x)
      type(cosp_radarstats),intent(inout) :: x

      deallocate(x%cfad_ze,x%lidar_only_freq_cloud,x%radar_lidar_tcc)
      END SUBROUTINE FREE_COSP_RADARSTATS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------- SUBROUTINE CONSTRUCT_COSP_LIDARSTATS ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_LIDARSTATS(cfg,Npoints,Ncolumns,Nlevels,
     1                                     Nhydro,Nrefl,x)
      type(cosp_config),intent(in) :: cfg ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Ncolumns ! Number of subgrid columns
      integer,intent(in) :: Nlevels ! Number of model levels
      integer,intent(in) :: Nhydro ! Number of hydrometeors
      integer,intent(in) :: Nrefl ! Number of parasol reflectance
      type(cosp_lidarstats),intent(out) :: x
    ! Local variables
      integer :: i,j,k,l,m

    ! Allocate minumum storage if simulator not used

      if (cfg%Llidar_sim) then
         i = Npoints
         j = Ncolumns
         k = Nlevels
         l = Nhydro
         m = Nrefl
      else
         i = 1
         j = 1
         k = 1
         l = 1
         m = 1
      endif

    ! Dimensions
      x%Npoints  = i
      x%Ncolumns = j
      x%Nlevels  = k
      x%Nhydro   = l
      x%Nrefl    = m

    ! --- Allocate arrays ---
      allocate(x%srbval(SR_BINS),x%cfad_sr(i,SR_BINS,k),
     1         x%lidarcld(i,k), x%cldlayer(i,LIDAR_NCAT),
     2         x%parasolrefl(i,m))
      allocate(x%lidarcldphase(i,k,6),x%lidarcldtmp(i,LIDAR_NTEMP,5),
     1         x%cldlayerphase(i,LIDAR_NCAT,6))

    ! --- Initialise to zero ---
      x%srbval    = 0.0
      x%cfad_sr   = 0.0
      x%lidarcld  = 0.0
      x%cldlayer  = 0.0
      x%parasolrefl  = 0.0
      x%lidarcldphase  = 0.0
      x%cldlayerphase  = 0.0
      x%lidarcldtmp  = 0.0

      END SUBROUTINE CONSTRUCT_COSP_LIDARSTATS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------ SUBROUTINE FREE_COSP_LIDARSTATS -------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_LIDARSTATS(x)
      type(cosp_lidarstats),intent(inout) :: x

      deallocate(x%srbval, x%cfad_sr, x%lidarcld, x%cldlayer,
     1           x%parasolrefl)
      deallocate(x%cldlayerphase, x%lidarcldtmp, x%lidarcldphase)
      END SUBROUTINE FREE_COSP_LIDARSTATS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_SUBGRID ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_SUBGRID(Npoints,Ncolumns,Nlevels,y)
      integer,intent(in) :: Npoints, ! Number of gridpoints
     1                      Ncolumns, ! Number of columns
     2                      Nlevels   ! Number of levels
      type(cosp_subgrid),intent(out) :: y

    ! Dimensions
      y%Npoints  = Npoints
      y%Ncolumns = Ncolumns
      y%Nlevels  = Nlevels

    ! --- Allocate arrays ---
      allocate(y%frac_out(Npoints,Ncolumns,Nlevels))
! JNSC
! Orientation of fields from our stochastic cloud generator
! different than from SCOPS
      allocate(y%mr_liq(Npoints,Ncolumns,Nlevels))
      allocate(y%mr_ice(Npoints,Ncolumns,Nlevels))
      allocate(y%reff_liq(Npoints,Ncolumns,Nlevels))
      allocate(y%reff_ice(Npoints,Ncolumns,Nlevels))

      allocate(y%dtau_s_l(Npoints,Ncolumns,Nlevels))
      allocate(y%dtau_c_l(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_s_l(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_c_l(Npoints,Ncolumns,Nlevels))

      allocate(y%dtau_s_i(Npoints,Ncolumns,Nlevels))
      allocate(y%dtau_c_i(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_s_i(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_c_i(Npoints,Ncolumns,Nlevels))

      allocate(y%dtau_s(Npoints,Ncolumns,Nlevels))
      allocate(y%dtau_c(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_s(Npoints,Ncolumns,Nlevels))
      allocate(y%dems_c(Npoints,Ncolumns,Nlevels))

      if (Ncolumns > 1) then
         allocate(y%prec_frac(Npoints,Ncolumns,Nlevels))
      else                      ! CRM mode, not needed
         allocate(y%prec_frac(1,1,1))
      endif
    ! --- Initialise to zero ---
      y%prec_frac = 0.0
      y%frac_out  = 0.0
      y%mr_liq    = 0.0
      y%mr_ice    = 0.0
      y%reff_liq  = 0.0
      y%reff_ice  = 0.0

      y%dtau_s_l  = 0.0
      y%dtau_c_l  = 0.0
      y%dems_s_l  = 0.0
      y%dems_c_l  = 0.0

      y%dtau_s_i  = 0.0
      y%dtau_c_i  = 0.0
      y%dems_s_i  = 0.0
      y%dems_c_i  = 0.0

      y%dtau_s    = 0.0
      y%dtau_c    = 0.0
      y%dems_s    = 0.0
      y%dems_c    = 0.0

    ! The following line gives a compilation error on the Met Office NEC
!     call zero_real(y%mr_hydro)
!     f90: error(666): cosp_types.f90, line nnn:
!                                        Actual argument corresponding to dummy
!                                        argument of ELEMENTAL subroutine
!                                        "zero_real" with INTENET(OUT) attribute
!                                        is not array.

      END SUBROUTINE CONSTRUCT_COSP_SUBGRID

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_SUBGRID -----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_SUBGRID(y)
      type(cosp_subgrid),intent(inout) :: y

    ! --- Deallocate arrays ---
! JNSC
      deallocate(y%prec_frac, y%frac_out, y%mr_liq, y%mr_ice,
     1           y%reff_liq, y%reff_ice,
     2           y%dtau_s_l, y%dtau_c_l, y%dems_s_l, y%dems_c_l,
     3           y%dtau_s_i, y%dtau_c_i, y%dems_s_i, y%dems_c_i,
     4           y%dtau_s,   y%dtau_c,   y%dems_s,   y%dems_c)

      END SUBROUTINE FREE_COSP_SUBGRID

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_SGHYDRO -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_SGHYDRO(Npoints,Ncolumns,Nlevels,
     1                                  Nhydro,y)
      integer,intent(in) :: Npoints,  ! Number of gridpoints
     1                      Ncolumns,  ! Number of columns
     2                      Nhydro,  ! Number of hydrometeors
     3                      Nlevels   ! Number of levels
      type(cosp_sghydro),intent(out) :: y

    ! Dimensions
      y%Npoints  = Npoints
      y%Ncolumns = Ncolumns
      y%Nlevels  = Nlevels
      y%Nhydro   = Nhydro

    ! --- Allocate arrays ---
      allocate(y%mr_hydro(Npoints,Ncolumns,Nlevels,Nhydro),
     1         y%Reff(Npoints,Ncolumns,Nlevels,Nhydro),
     2         y%Np(Npoints,Ncolumns,Nlevels,Nhydro)) ! added by roj with Quickbeam V3
    ! --- Initialise to zero ---
      y%mr_hydro = 0.0
      y%Reff     = 0.0
      y%Np       = 0.0                    ! added by roj with Quickbeam V3

      END SUBROUTINE CONSTRUCT_COSP_SGHYDRO

 !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_SGHYDRO -----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_SGHYDRO(y)
      type(cosp_sghydro),intent(inout) :: y

    ! --- Deallocate arrays ---
      deallocate(y%mr_hydro, y%Reff, y%Np)        ! added by Roj with Quickbeam V3

      END SUBROUTINE FREE_COSP_SGHYDRO

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE CONSTRUCT_COSP_GRIDBOX ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_GRIDBOX(time,time_bnds,radar_freq,
     +   surface_radar,
     1   use_mie_tables,use_gas_abs,do_ray,melt_lay,k2, Npoints,
     2   Nlevels,Ncolumns,Nhydro,Nprmts_max_hydro,Naero,Nprmts_max_aero,
     3   Npoints_it, lidar_ice_type,isccp_top_height,
     4   isccp_top_height_direction,isccp_overlap,isccp_emsfc_lw,
     5   use_precipitation_fluxes,use_reff,
! RTTOV inputs
     6   Plat,Sat,Inst,Nchan,ZenAng,Ichan,SurfEm,co2,ch4,n2o,co,y,
     7   load_LUT)

      double precision,intent(in) :: time ! Time since start of run [days]
      double precision,intent(in) :: time_bnds(2) ! Time boundaries
      real,intent(in)    :: radar_freq,  ! Radar frequency [GHz]
     1                      k2           ! |K|^2, -1=use frequency dependent default
      integer,intent(in) ::
     1   surface_radar,   ! surface=1,spaceborne=0
     2   use_mie_tables,  ! use a precomputed lookup table? yes=1,no=0,2=use first column everywhere
     3   use_gas_abs,     ! include gaseous absorption? yes=1,no=0
     4   do_ray,          ! calculate/output Rayleigh refl=1, not=0
     5   melt_lay          ! melting layer model off=0, on=1
      integer,intent(in) :: Npoints ! Number of gridpoints
      integer,intent(in) :: Nlevels ! Number of levels
      integer,intent(in) :: Ncolumns ! Number of columns
      integer,intent(in) :: Nhydro ! Number of hydrometeors
      integer,intent(in) :: Nprmts_max_hydro ! Max number of parameters for hydrometeor size distributions
      integer,intent(in) :: Naero ! Number of aerosol species
      integer,intent(in) :: Nprmts_max_aero ! Max number of parameters for aerosol size distributions
      integer,intent(in) :: Npoints_it ! Number of gridpoints processed in one iteration
      integer,intent(in) :: lidar_ice_type ! Ice particle shape in lidar calculations (0=ice-spheres ; 1=ice-non-spherical)
      integer,intent(in) :: isccp_top_height
      integer,intent(in) :: isccp_top_height_direction
      integer,intent(in) :: isccp_overlap
      real,intent(in)    :: isccp_emsfc_lw
      logical,intent(in) :: use_precipitation_fluxes,use_reff
      integer,intent(in) :: Plat
      integer,intent(in) :: Sat
      integer,intent(in) :: Inst
      integer,intent(in) :: Nchan
      integer,intent(in) :: Ichan(Nchan)
      real,intent(in)    :: SurfEm(Nchan)
      real,intent(in)    :: ZenAng
      real,intent(in)    :: co2,ch4,n2o,co
      type(cosp_gridbox),intent(out) :: y
      logical,intent(in),optional :: load_LUT

! local variables
      character*240 :: LUT_file_name
      logical :: local_load_LUT

      if (present(load_LUT)) then
         local_load_LUT = load_LUT
      else
         local_load_LUT = RADAR_SIM_LOAD_scale_LUTs_flag
      endif

    ! Dimensions and scalars
      y%radar_freq       = radar_freq
      y%surface_radar    = surface_radar
      y%use_mie_tables   = use_mie_tables
      y%use_gas_abs      = use_gas_abs
      y%do_ray           = do_ray
      y%melt_lay         = melt_lay
      y%k2               = k2
      y%Npoints          = Npoints
      y%Nlevels          = Nlevels
      y%Ncolumns         = Ncolumns
      y%Nhydro           = Nhydro
      y%Nprmts_max_hydro = Nprmts_max_hydro
      y%Naero            = Naero
      y%Nprmts_max_aero  = Nprmts_max_aero
      y%Npoints_it       = Npoints_it
      y%lidar_ice_type   = lidar_ice_type
      y%isccp_top_height = isccp_top_height
      y%isccp_top_height_direction = isccp_top_height_direction
      y%isccp_overlap    = isccp_overlap
!      y%isccp_emsfc_lw   = isccp_emsfc_lw
      y%use_precipitation_fluxes = use_precipitation_fluxes
      y%use_reff = use_reff

      y%time = time
      y%time_bnds = time_bnds

    ! RTTOV parameters
      y%Plat   = Plat
      y%Sat    = Sat
      y%Inst   = Inst
      y%Nchan  = Nchan
      y%ZenAng = ZenAng
      y%co2    = co2
      y%ch4    = ch4
      y%n2o    = n2o
      y%co     = co

    ! --- Allocate arrays ---
    ! Gridbox information (Npoints,Nlevels)
      allocate(y%zlev(Npoints,Nlevels), y%zlev_half(Npoints,Nlevels),
     1 y%dlev(Npoints,Nlevels), y%p(Npoints,Nlevels),
     2 y%ph(Npoints,Nlevels), y%T(Npoints,Nlevels),
     3 y%q(Npoints,Nlevels), y%sh(Npoints,Nlevels),
     4 y%dtau_s(Npoints,Nlevels), y%dtau_c(Npoints,Nlevels),
     5 y%dem_s(Npoints,Nlevels), y%dem_c(Npoints,Nlevels),
     6 y%tca(Npoints,Nlevels), y%cca(Npoints,Nlevels),
     7 y%rain_ls(Npoints,Nlevels), y%rain_cv(Npoints,Nlevels),
     8 y%grpl_ls(Npoints,Nlevels), y%snow_ls(Npoints,Nlevels),
     9 y%snow_cv(Npoints,Nlevels),y%mr_ozone(Npoints,Nlevels),
     1 y%cdnc(Npoints,Nlevels))


    ! Surface information and geolocation (Npoints)
      allocate(y%longitude(Npoints),y%latitude(Npoints),y%psfc(Npoints),
     1 y%land(Npoints), y%sunlit(Npoints),y%skt(Npoints),
     2 y%u_wind(Npoints),y%v_wind(Npoints),
     3 y%isccp_emsfc_lw(Npoints))

    ! Hydrometeors concentration and distribution parameters
      allocate(y%mr_hydro(Npoints,Nlevels,Nhydro),
     1        y%dist_prmts_hydro(Nprmts_max_hydro,Nhydro),
     2        y%Reff(Npoints,Nlevels,Nhydro),
     3        y%Np(Npoints,Nlevels,Nhydro))      ! added by Roj with Quickbeam V3

    ! Aerosols concentration and distribution parameters
      allocate(y%conc_aero(Npoints,Nlevels,Naero),
     1 y%dist_type_aero(Naero),
     2 y%dist_prmts_aero(Npoints,Nlevels,Nprmts_max_aero,Naero))

    ! RTTOV channels and sfc. emissivity
      allocate(y%ichan(Nchan),y%surfem(Nchan))

    ! RTTOV parameters
      y%ichan   =  ichan
      y%surfem  =  surfem

    ! --- Initialise to zero ---
      y%zlev      = 0.0
      y%zlev_half = 0.0
      y%dlev      = 0.0
      y%p         = 0.0
      y%ph        = 0.0
      y%T         = 0.0
      y%q         = 0.0
      y%sh        = 0.0
      y%dtau_s    = 0.0
      y%dtau_c    = 0.0
      y%dem_s     = 0.0
      y%dem_c     = 0.0
      y%tca       = 0.0
      y%cca       = 0.0
      y%rain_ls   = 0.0
      y%rain_cv   = 0.0
      y%grpl_ls   = 0.0
      y%snow_ls   = 0.0
      y%snow_cv   = 0.0
      y%Reff      = 0.0
      y%Np        = 0.0         ! added by Roj with Quickbeam V3
      y%mr_ozone  = 0.0
      y%u_wind    = 0.0
      y%v_wind    = 0.0
      y%cdnc      = 0.0

    ! (Npoints)
      y%longitude = 0.0
      y%latitude = 0.0
      y%psfc = 0.0
      y%land = 0.0
      y%sunlit = 0.0
      y%skt = 0.0
      y%isccp_emsfc_lw=0.0
    ! (Npoints,Nlevels,Nhydro)
!     y%fr_hydro = 0.0
      y%mr_hydro = 0.0
    ! Others
      y%dist_prmts_hydro = 0.0  ! (Nprmts_max_hydro,Nhydro)
      y%conc_aero        = 0.0  ! (Npoints,Nlevels,Naero)
      y%dist_type_aero   = 0    ! (Naero)
      y%dist_prmts_aero  = 0.0  ! (Npoints,Nlevels,Nprmts_max_aero,Naero)

    ! NOTE: This location use to contain initialization of some radar simulator variables
    ! this initialization (including use of the variable "dist_prmts_hydro" - now obselete)
    ! has been unified in the quickbeam v3 subroutine "radar_simulator_init".   Roj, June 2010

    ! --- Initialize the distributional parameters for hydrometeors in radar simulator

!      write(*,*) 'RADAR_SIM microphysics scheme is set to: ',
!     1            trim(RADAR_SIM_MICROPHYSICS_SCHEME_NAME)


      if(y%Nhydro.ne.N_HYDRO) then

         write(*,*) 'Number of hydrometeor input to subroutine',
     1              ' CONSTRUCT_COSP_GRIDBOX does not match value',
     2              ' specified in cosp_constants.f90!'
         write(*,*)
      endif

! NOTE: SAVE_scale_LUTs_flag is hard codded as .false. here
! so that radar simulator will NOT update LUT each time it
! is called, but rather will update when "Free_COSP_GRIDBOX" is called!
! Roj, June 2010

!     LUT_file_name = trim(RADAR_SIM_LUT_DIRECTORY) //
!    1                trim(RADAR_SIM_MICROPHYSICS_SCHEME_NAME)

      call radar_simulator_init(radar_freq,k2,
     1                          use_gas_abs,do_ray,R_UNDEF,
     2                          y%Nhydro,
     3                          HCLASS_TYPE,HCLASS_PHASE,
     4                          HCLASS_DMIN,HCLASS_DMAX,
     5                          HCLASS_APM,HCLASS_BPM,HCLASS_RHO,
     6                          HCLASS_P1,HCLASS_P2,HCLASS_P3,
     7                          local_load_LUT,
     8                          .false.,
     9                          LUT_file_name,
     1                          y%hp)


      END SUBROUTINE CONSTRUCT_COSP_GRIDBOX


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_GRIDBOX -----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_GRIDBOX(y,dglobal,save_LUT)

!      use scale_LUTs_io

      type(cosp_gridbox),intent(inout) :: y
      logical,intent(in),optional :: dglobal
      logical,intent(in),optional :: save_LUT

      logical :: local_save_LUT

      if (present(save_LUT)) then
         local_save_LUT = save_LUT
      else
         local_save_LUT = RADAR_SIM_UPDATE_scale_LUTs_flag
      endif

! save any updates to radar simulator LUT
!      if (local_save_LUT) call save_scale_LUTs(y%hp)

      deallocate(y%zlev, y%zlev_half, y%dlev, y%p, y%ph, y%T, y%q,
     1           y%sh, y%dtau_s, y%dtau_c, y%dem_s, y%dem_c,
     2           y%longitude,y%latitude,y%psfc, y%land, y%tca, y%cca,
     3           y%mr_hydro, y%dist_prmts_hydro,
     4           y%conc_aero, y%dist_type_aero, y%dist_prmts_aero,
     5           y%rain_ls, y%rain_cv, y%snow_ls, y%snow_cv, y%grpl_ls,
     6           y%sunlit, y%skt, y%Reff, y%Np,
     +           y%ichan,y%surfem,
     7           y%mr_ozone,y%u_wind,y%v_wind,y%isccp_emsfc_lw,
     8           y%cdnc)

      END SUBROUTINE FREE_COSP_GRIDBOX

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!----------- SUBROUTINE CONSTRUCT_COSP_CERESSTATS ---------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_CERESSTATS(Lceres_sim,
     1                                     Npoints,
     2                                     Nceres,
     3                                     x)

    ! Input variables
      logical,intent(in) :: Lceres_sim ! Configuration options
      integer,intent(in) :: Npoints ! Number of sampled points
      integer,intent(in) :: Nceres  ! Number of CERES pressure levels

    ! Output variables
      type(cosp_ceresstats), intent(out) :: x

    ! Local variables
      integer :: i,j,k

    ! Allocate minumum storage if simulator not used
      if (Lceres_sim) then
         i = Npoints
         k = Nceres
      else
         i = 1
         k = 1
      endif

    ! --- Allocate arrays ---
      allocate(x%c_ceres_cf(i,k),
     1         x%c_ceres_ctp(i,k),
     2         x%c_ceres_tau(i,k),
     3         x%c_ceres_lntau(i,k),
     4         x%c_ceres_cnt(i,k),
     5         x%c_ceres_lwp(i,k),
     6         x%c_ceres_iwp(i,k),
     7         x%c_ceres_cfl(i,k),
     8         x%c_ceres_cfi(i,k),
     9         x%c_ceres_cdnc(i,k),
     +         x%c_ceres_rel(i,k),
     +         x%c_ceres_clm(i,k))

    ! --- Initialise to zero ---
      x%c_ceres_cf    = 0.0
      x%c_ceres_ctp   = 0.0
      x%c_ceres_tau   = 0.0
      x%c_ceres_lntau = 0.0
      x%c_ceres_cnt   = 0.0
      x%c_ceres_lwp   = 0.0
      x%c_ceres_iwp   = 0.0
      x%c_ceres_cfl   = 0.0
      x%c_ceres_cfi   = 0.0
      x%c_ceres_cdnc  = 0.0
      x%c_ceres_rel   = 0.0
      x%c_ceres_clm   = 0.0

      END SUBROUTINE CONSTRUCT_COSP_CERESSTATS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE FREE_COSP_CERESSTATS -------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_CERESSTATS(x)

      type(cosp_ceresstats), intent(inout) :: x

      deallocate(x%c_ceres_cf,
     1           x%c_ceres_ctp,
     2           x%c_ceres_tau,
     3           x%c_ceres_lntau,
     4           x%c_ceres_cnt,
     5           x%c_ceres_lwp,
     6           x%c_ceres_iwp,
     7           x%c_ceres_cfl,
     8           x%c_ceres_cfi,
     9           x%c_ceres_cdnc,
     +           x%c_ceres_rel,
     +           x%c_ceres_clm)

      END SUBROUTINE FREE_COSP_CERESSTATS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_GRIDBOX_CPHP ----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_GRIDBOX_CPHP(x,y)
      type(cosp_gridbox),intent(in) :: x
      type(cosp_gridbox),intent(inout) :: y

      integer :: i,j,k,sz(3)
      double precision :: tny

      tny = tiny(tny)
      y%hp%p1      = x%hp%p1
      y%hp%p2      = x%hp%p2
      y%hp%p3      = x%hp%p3
      y%hp%dmin    = x%hp%dmin
      y%hp%dmax    = x%hp%dmax
      y%hp%apm     = x%hp%apm
      y%hp%bpm     = x%hp%bpm
      y%hp%rho     = x%hp%rho
      y%hp%dtype   = x%hp%dtype
      y%hp%col     = x%hp%col
      y%hp%cp      = x%hp%cp
      y%hp%phase   = x%hp%phase

      y%hp%fc      = x%hp%fc
      y%hp%rho_eff = x%hp%rho_eff
!      y%hp%ifc     = x%hp%ifc        obsolete, Roj, June 2010
!      y%hp%idd     = x%hp%idd
      sz = shape(x%hp%Z_scale_flag)
      do k=1,sz(3)
         do j=1,sz(2)
            do i=1,sz(1)
               if (x%hp%N_scale_flag(i,k))
     1                      y%hp%N_scale_flag(i,k)      = .true.
               if (x%hp%Z_scale_flag(i,j,k))
     1                      y%hp%Z_scale_flag(i,j,k)    = .true.

               if (abs(x%hp%Ze_scaled(i,j,k)) > tny)
     1              y%hp%Ze_scaled(i,j,k) = x%hp%Ze_scaled(i,j,k)
               if (abs(x%hp%Zr_scaled(i,j,k)) > tny)
     1              y%hp%Zr_scaled(i,j,k) = x%hp%Zr_scaled(i,j,k)
               if (abs(x%hp%kr_scaled(i,j,k)) > tny)
     1              y%hp%kr_scaled(i,j,k) = x%hp%kr_scaled(i,j,k)
            enddo
         enddo
      enddo

      END SUBROUTINE COSP_GRIDBOX_CPHP

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_GRIDBOX_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_GRIDBOX_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_gridbox),intent(in) :: x
      type(cosp_gridbox),intent(inout) :: y

      integer :: i,j,k,sz(3)

    ! --- Copy arrays without Npoints as dimension ---
      y%dist_prmts_hydro = x%dist_prmts_hydro
      y%dist_type_aero   = x%dist_type_aero


!     call cosp_gridbox_cphp(x,y)

    ! 1D
      y%longitude(iy(1):iy(2))  = x%longitude(ix(1):ix(2))
      y%latitude(iy(1):iy(2))   = x%latitude(ix(1):ix(2))
      y%psfc(iy(1):iy(2))       = x%psfc(ix(1):ix(2))
      y%land(iy(1):iy(2))       = x%land(ix(1):ix(2))
      y%sunlit(iy(1):iy(2))     = x%sunlit(ix(1):ix(2))
      y%skt(iy(1):iy(2))        = x%skt(ix(1):ix(2))
      y%u_wind(iy(1):iy(2))     = x%u_wind(ix(1):ix(2))
      y%v_wind(iy(1):iy(2))     = x%v_wind(ix(1):ix(2))
    ! 2D
      y%zlev(iy(1):iy(2),:)      = x%zlev(ix(1):ix(2),:)
      y%zlev_half(iy(1):iy(2),:) = x%zlev_half(ix(1):ix(2),:)
      y%dlev(iy(1):iy(2),:)      = x%dlev(ix(1):ix(2),:)
      y%p(iy(1):iy(2),:)         = x%p(ix(1):ix(2),:)
      y%ph(iy(1):iy(2),:)        = x%ph(ix(1):ix(2),:)
      y%T(iy(1):iy(2),:)         = x%T(ix(1):ix(2),:)
      y%q(iy(1):iy(2),:)         = x%q(ix(1):ix(2),:)
      y%sh(iy(1):iy(2),:)        = x%sh(ix(1):ix(2),:)
      y%dtau_s(iy(1):iy(2),:)    = x%dtau_s(ix(1):ix(2),:)
      y%dtau_c(iy(1):iy(2),:)    = x%dtau_c(ix(1):ix(2),:)
      y%dem_s(iy(1):iy(2),:)     = x%dem_s(ix(1):ix(2),:)
      y%dem_c(iy(1):iy(2),:)     = x%dem_c(ix(1):ix(2),:)
      y%tca(iy(1):iy(2),:)       = x%tca(ix(1):ix(2),:)
      y%cca(iy(1):iy(2),:)       = x%cca(ix(1):ix(2),:)
      y%rain_ls(iy(1):iy(2),:)   = x%rain_ls(ix(1):ix(2),:)
      y%rain_cv(iy(1):iy(2),:)   = x%rain_cv(ix(1):ix(2),:)
      y%grpl_ls(iy(1):iy(2),:)   = x%grpl_ls(ix(1):ix(2),:)
      y%snow_ls(iy(1):iy(2),:)   = x%snow_ls(ix(1):ix(2),:)
      y%snow_cv(iy(1):iy(2),:)   = x%snow_cv(ix(1):ix(2),:)
      y%mr_ozone(iy(1):iy(2),:)  = x%mr_ozone(ix(1):ix(2),:)
      y%cdnc(iy(1):iy(2),:)      = x%cdnc(ix(1):ix(2),:)
    ! 3D
      y%Reff(iy(1):iy(2),:,:)      = x%Reff(ix(1):ix(2),:,:)
      y%Np(iy(1):iy(2),:,:)        = x%Np(ix(1):ix(2),:,:) ! added by Roj with Quickbeam V3
      y%conc_aero(iy(1):iy(2),:,:) = x%conc_aero(ix(1):ix(2),:,:)
      y%mr_hydro(iy(1):iy(2),:,:)  = x%mr_hydro(ix(1):ix(2),:,:)
    ! 4D
      y%dist_prmts_aero(iy(1):iy(2),:,:,:) =
     1                       x%dist_prmts_aero(ix(1):ix(2),:,:,:)

      END SUBROUTINE COSP_GRIDBOX_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_SUBGRID_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_SUBGRID_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_subgrid),intent(in) :: x
      type(cosp_subgrid),intent(inout) :: y

      y%prec_frac(iy(1):iy(2),:,:)  = x%prec_frac(ix(1):ix(2),:,:)
      y%frac_out(iy(1):iy(2),:,:)   = x%frac_out(ix(1):ix(2),:,:)
      END SUBROUTINE COSP_SUBGRID_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_SGRADAR_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_SGRADAR_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_sgradar),intent(in) :: x
      type(cosp_sgradar),intent(inout) :: y

      y%att_gas(iy(1):iy(2),:)  = x%att_gas(ix(1):ix(2),:)
      y%Ze_tot(iy(1):iy(2),:,:) = x%Ze_tot(ix(1):ix(2),:,:)
      END SUBROUTINE COSP_SGRADAR_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_SGLIDAR_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_SGLIDAR_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_sglidar),intent(in) :: x
      type(cosp_sglidar),intent(inout) :: y

      y%temp_tot(iy(1):iy(2),:)       = x%temp_tot(ix(1):ix(2),:)
      y%betaperp_tot(iy(1):iy(2),:,:) = x%betaperp_tot(ix(1):ix(2),:,:)
      y%beta_mol(iy(1):iy(2),:)       = x%beta_mol(ix(1):ix(2),:)
      y%beta_tot(iy(1):iy(2),:,:)     = x%beta_tot(ix(1):ix(2),:,:)
      y%tau_tot(iy(1):iy(2),:,:)      = x%tau_tot(ix(1):ix(2),:,:)
      y%refl(iy(1):iy(2),:,:)         = x%refl(ix(1):ix(2),:,:)
      END SUBROUTINE COSP_SGLIDAR_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_ISCCP_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_ISCCP_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_isccp),intent(in) :: x
      type(cosp_isccp),intent(inout) :: y

      y%fq_isccp(iy(1):iy(2),:,:)  = x%fq_isccp(ix(1):ix(2),:,:)
      y%totalcldarea(iy(1):iy(2))  = x%totalcldarea(ix(1):ix(2))
      y%meantb(iy(1):iy(2))        = x%meantb(ix(1):ix(2))
      y%meantbclr(iy(1):iy(2))     = x%meantbclr(ix(1):ix(2))
      y%meanptop(iy(1):iy(2))      = x%meanptop(ix(1):ix(2))
      y%meantaucld(iy(1):iy(2))    = x%meantaucld(ix(1):ix(2))
      y%meanalbedocld(iy(1):iy(2)) = x%meanalbedocld(ix(1):ix(2))
      y%boxtau(iy(1):iy(2),:)      = x%boxtau(ix(1):ix(2),:)
      y%boxptop(iy(1):iy(2),:)     = x%boxptop(ix(1):ix(2),:)
      y%boxttop(iy(1):iy(2),:)     = x%boxttop(ix(1):ix(2),:)
      y%boxitop(iy(1):iy(2),:)     = x%boxitop(ix(1):ix(2),:)
      END SUBROUTINE COSP_ISCCP_CPSECTION


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_MISR_CPSECTION -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_MISR_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_misr),intent(in) :: x
      type(cosp_misr),intent(inout) :: y

      y%fq_MISR(iy(1):iy(2),:,:)                 =
     1                                        x%fq_MISR(ix(1):ix(2),:,:)
      y%MISR_meanztop(iy(1):iy(2))               =
     1                                      x%MISR_meanztop(ix(1):ix(2))
      y%MISR_cldarea(iy(1):iy(2))                =
     1                                       x%MISR_cldarea(ix(1):ix(2))
      y%MISR_dist_model_layertops(iy(1):iy(2),:) =
     1                        x%MISR_dist_model_layertops(ix(1):ix(2),:)
      END SUBROUTINE COSP_MISR_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_RTTOV_CPSECTION -------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_RTTOV_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_rttov),intent(in) :: x
      type(cosp_rttov),intent(inout) :: y

      y%tbs(iy(1):iy(2),:) = x%tbs(ix(1):ix(2),:)
      END SUBROUTINE COSP_RTTOV_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_RADARSTATS_CPSECTION --------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_RADARSTATS_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_radarstats),intent(in) :: x
      type(cosp_radarstats),intent(inout) :: y

      y%cfad_ze(iy(1):iy(2),:,:)             =
     1                                     x%cfad_ze(ix(1):ix(2),:,:)
      y%radar_lidar_tcc(iy(1):iy(2))         =
     1                                 x%radar_lidar_tcc(ix(1):ix(2))
      y%lidar_only_freq_cloud(iy(1):iy(2),:) =
     1                         x%lidar_only_freq_cloud(ix(1):ix(2),:)
      END SUBROUTINE COSP_RADARSTATS_CPSECTION

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_LIDARSTATS_CPSECTION --------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_LIDARSTATS_CPSECTION(ix,iy,x,y)
      integer,intent(in),dimension(2) :: ix,iy
      type(cosp_lidarstats),intent(in) :: x
      type(cosp_lidarstats),intent(inout) :: y

      y%srbval                     = x%srbval
      y%cfad_sr(iy(1):iy(2),:,:)   = x%cfad_sr(ix(1):ix(2),:,:)
      y%lidarcld(iy(1):iy(2),:)    = x%lidarcld(ix(1):ix(2),:)
      y%cldlayer(iy(1):iy(2),:)    = x%cldlayer(ix(1):ix(2),:)
      y%parasolrefl(iy(1):iy(2),:) = x%parasolrefl(ix(1):ix(2),:)

      y%lidarcldphase(iy(1):iy(2),:,:)  =
     1                                 x%lidarcldphase(ix(1):ix(2),:,:)
      y%cldlayerphase(iy(1):iy(2),:,:)  =
     1                                 x%cldlayerphase(ix(1):ix(2),:,:)
      y%lidarcldtmp(iy(1):iy(2),:,:)    =
     1                                   x%lidarcldtmp(ix(1):ix(2),:,:)

      END SUBROUTINE COSP_LIDARSTATS_CPSECTION

      END MODULE MOD_COSP_TYPES


      MODULE MOD_COSP_RADAR
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      USE MOD_COSP_UTILS
      use radar_simulator_types
      use array_lib
      use atmos_lib
      use format_input
      IMPLICIT NONE

      INTERFACE
         subroutine radar_simulator(hp,nprof,ngate,undef,
     1          hgt_matrix,hm_matrix,re_matrix,Np_matrix,
     2          p_matrix,t_matrix,rh_matrix,
     3          Ze_non,Ze_ray,g_to_vol,a_to_vol,dBZe,
     4          g_to_vol_in,g_to_vol_out)

         use m_mrgrnk
         use array_lib
         use math_lib
         use optics_lib
         use radar_simulator_types
         implicit none

        ! ----- INPUTS -----
         type(class_param), intent(inout) :: hp

         integer, intent(in) :: nprof,ngate

         real undef
         real*8, dimension(nprof,ngate), intent(in) ::
     1   hgt_matrix,
     2   p_matrix,
     3   t_matrix,
     4   rh_matrix
         real*8, dimension(hp%nhclass,nprof,ngate), intent(in) ::
     1   hm_matrix
         real*8, dimension(hp%nhclass,nprof,ngate), intent(inout) ::
     1   re_matrix
         real*8, dimension(hp%nhclass,nprof,ngate), intent(in) ::
     1   Np_matrix

        ! ----- OUTPUTS -----
         real*8, dimension(nprof,ngate), intent(out) ::
     1   Ze_non,Ze_ray,
     2   g_to_vol,
     3   dBZe,
     4   a_to_vol

        ! ----- OPTIONAL -----
         real*8, optional, dimension(nprof,ngate) ::
     1   g_to_vol_in,
     2   g_to_vol_out

         end subroutine radar_simulator

      END INTERFACE

      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE COSP_RADAR ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_RADAR(gbx,sgx,sghydro,z)
      IMPLICIT NONE

  ! Arguments
! JNSC
      type(cosp_gridbox),intent(inout) :: gbx ! Gridbox info
      type(cosp_subgrid),intent(in) :: sgx ! Subgrid info
      type(cosp_sghydro),intent(in) :: sghydro ! Subgrid info for hydrometeors
      type(cosp_sgradar),intent(inout) :: z ! Output from simulator, subgrid

  ! Local variables
      integer ::
     1 nsizes                    ! num of discrete drop sizes

      real*8, dimension(:,:), allocatable ::
     1 g_to_vol ! integrated atten due to gases, r>v (dB)

      real*8, dimension(:,:), allocatable ::
     1 Ze_non,          ! radar reflectivity withOUT attenuation (dBZ)
     2 Ze_ray,          ! Rayleigh reflectivity (dBZ)
     3 h_atten_to_vol,  ! attenuation by hydromets, radar to vol (dB)
     4 g_atten_to_vol,  ! gaseous atteunation, radar to vol (dB)
     5 dBZe,            ! effective radar reflectivity factor (dBZ)
     6 hgt_matrix,      ! height of hydrometeors (km)
     7 t_matrix,        ! temperature (k)
     8 p_matrix,        ! pressure (hPa)
     9 rh_matrix        ! relative humidity (%)

      real*8, dimension(:,:,:), allocatable ::
     1 hm_matrix, ! hydrometeor mixing ratio (g kg^-1)
     2 re_matrix, ! effective radius (microns).   Optional. 0 ==> use Np_matrix or defaults
     3 Np_matrix  ! total number concentration (kg^-1).   Optional 0==> use defaults

      integer, parameter :: one = 1
  ! logical :: hgt_reversed
      logical :: hgt_descending
      integer :: pr,i,j,k,unt,ngate

! ----- main program settings ------

  ! Inputs to Quickbeam
      allocate(hgt_matrix(gbx%Npoints,gbx%Nlevels),
     1         p_matrix(gbx%Npoints,gbx%Nlevels),
     2         t_matrix(gbx%Npoints,gbx%Nlevels),
     3         rh_matrix(gbx%Npoints,gbx%Nlevels))
      allocate(hm_matrix(gbx%Nhydro,gbx%Npoints,gbx%Nlevels))
      allocate(re_matrix(gbx%Nhydro,gbx%Npoints,gbx%Nlevels))
      allocate(Np_matrix(gbx%Nhydro,gbx%Npoints,gbx%Nlevels))

  ! Outputs from Quickbeam
      allocate(Ze_non(gbx%Npoints,gbx%Nlevels))
      allocate(Ze_ray(gbx%Npoints,gbx%Nlevels))
      allocate(h_atten_to_vol(gbx%Npoints,gbx%Nlevels))
      allocate(g_atten_to_vol(gbx%Npoints,gbx%Nlevels))
      allocate(dBZe(gbx%Npoints,gbx%Nlevels))

  ! Optional argument. It is computed and returned in the first call to
  ! radar_simulator, and passed as input in the rest
      allocate(g_to_vol(gbx%Npoints,gbx%Nlevels))

  ! Even if there is no unit conversion, they are needed for type conversion
      p_matrix   = gbx%p/100.0  ! From Pa to hPa
      hgt_matrix = gbx%zlev/1000.0 ! From m to km
      t_matrix   = gbx%T
      rh_matrix  = gbx%q
      re_matrix  = 0.0

  ! set flag denoting position of radar relative to hgt_matrix orientation
      ngate = size(hgt_matrix,2)

      hgt_descending = hgt_matrix(1,1) > hgt_matrix(1,ngate)

      if (
     1   (gbx%surface_radar == 1 .and. hgt_descending) .or.
     2   (gbx%surface_radar == 0 .and. (.not. hgt_descending))
     3   )
     4 then
         gbx%hp%radar_at_layer_one = .false.
      else
         gbx%hp%radar_at_layer_one = .true.
      endif

  ! ----- loop over subcolumns -----
      do pr=1,sgx%Ncolumns

      !  NOTE:
      !  atmospheric profiles are the same within the same gridbox
      !  only hydrometeor profiles will be different for each subgridbox

         do i=1,gbx%Nhydro
            hm_matrix(i,:,:) = sghydro%mr_hydro(:,pr,:,i)*1000.0 ! Units from kg/kg to g/kg
            if (gbx%use_reff) then
               re_matrix(i,:,:) = sghydro%Reff(:,pr,:,i)*1.e6 ! Units from m to micron
               Np_matrix(i,:,:) = sghydro%Np(:,pr,:,i) ! Units [#/kg]
            endif
         enddo

      !   ----- call radar simulator -----
         if (pr == 1) then      ! Compute gaseous attenuation for all profiles
            call radar_simulator(gbx%hp,gbx%Npoints,gbx%Nlevels,R_UNDEF,
     1                         hgt_matrix,hm_matrix,re_matrix,Np_matrix,
     2                                      p_matrix,t_matrix,rh_matrix,
     3                 Ze_non,Ze_ray,h_atten_to_vol,g_atten_to_vol,dBZe,
     4                                            g_to_vol_out=g_to_vol)
         else                   ! Use gaseous atteunuation for pr = 1
            call radar_simulator(gbx%hp,gbx%Npoints,gbx%Nlevels,R_UNDEF,
     1                         hgt_matrix,hm_matrix,re_matrix,Np_matrix,
     2                                      p_matrix,t_matrix,rh_matrix,
     3                 Ze_non,Ze_ray,h_atten_to_vol,g_atten_to_vol,dBZe,
     4                                             g_to_vol_in=g_to_vol)
         endif

      ! store caluculated dBZe values for later output/processing
         z%Ze_tot(:,pr,:)=dBZe(:,:)
      enddo                     !pr

      deallocate(hgt_matrix,p_matrix,t_matrix,rh_matrix)
      deallocate(hm_matrix,re_matrix,
     1 Ze_non,Ze_ray,h_atten_to_vol,g_atten_to_vol,dBZe)
      deallocate(g_to_vol)

      END SUBROUTINE COSP_RADAR
      END MODULE MOD_COSP_RADAR

      SUBROUTINE lidar_simulator(npoints,nlev,npart,nrefl,
     1            undef,
     2            pres, presf, temp,
     3            q_lsliq, q_lsice, q_cvliq, q_cvice,
     4            ls_radliq, ls_radice, cv_radliq, cv_radice,
     5            ice_type,
     6            pmol, pnorm, pnorm_perp_tot,tautot, refl )
!
!---------------------------------------------------------------------------------
! Purpose: To compute lidar signal from model-simulated profiles of cloud water
!          and cloud fraction in each sub-column of each model gridbox.
!
! References:
! Chepfer H., S. Bony, D. Winker, M. Chiriaco, J.-L. Dufresne, G. Seze (2008),
! Use of CALIPSO lidar observations to evaluate the cloudiness simulated by a
! climate model, Geophys. Res. Lett., 35, L15704, doi:10.1029/2008GL034207.
!
! Previous references:
! Chiriaco et al, MWR, 2006; Chepfer et al., MWR, 2007
!
! Contacts: Helene Chepfer (chepfer@lmd.polytechnique.fr), Sandrine Bony (bony@lmd.jussieu.fr)
!
! May 2007: ActSim code of M. Chiriaco and H. Chepfer rewritten by S. Bony
!
! May 2008, H. Chepfer:
! - Units of pressure inputs: Pa
! - Non Spherical particles : LS Ice NS coefficients, CONV Ice NS coefficients
! - New input: ice_type (0=ice-spheres ; 1=ice-non-spherical)
!
! June 2008, A. Bodas-Salcedo:
! - Ported to Fortran 90 and optimisation changes
!
! August 2008, J-L Dufresne:
! - Optimisation changes (sum instructions suppressed)
!
! October 2008, S. Bony,  H. Chepfer and J-L. Dufresne :
! - Interface with COSP v2.0:
!      cloud fraction removed from inputs
!      in-cloud condensed water now in input (instead of grid-averaged value)
!      depolarisation diagnostic removed
!      parasol (polder) reflectances (for 5 different solar zenith angles) added
!
! December 2008, S. Bony,  H. Chepfer and J-L. Dufresne :
! - Modification of the integration of the lidar equation.
! - change the cloud detection threshold
!
! April 2008, A. Bodas-Salcedo:
! - Bug fix in computation of pmol and pnorm of upper layer
!
! April 2008, J-L. Dufresne
! - Bug fix in computation of pmol and pnorm, thanks to Masaki Satoh: a factor 2
! was missing. This affects the ATB values but not the cloud fraction.
!
! January 2013, G. Cesana and H. Chepfer:
! - Add the perpendicular component of the backscattered signal (pnorm_perp_tot) in the arguments
! - Add the temperature for each levels (temp) in the arguments
! - Add the computation of the perpendicular component of the backscattered lidar signal
! Reference: Cesana G. and H. Chepfer (2013): Evaluation of the cloud water phase
! in a climate model using CALIPSO-GOCCP, J. Geophys. Res., doi: 10.1002/jgrd.50376
!
!---------------------------------------------------------------------------------
!
! Inputs:
!  npoints  : number of horizontal points
!  nlev : number of vertical levels
!  npart: numberb of cloud meteors (stratiform_liq, stratiform_ice, conv_liq, conv_ice).
!        Currently npart must be 4
!  nrefl: number of solar zenith angles for parasol reflectances
!  pres : pressure in the middle of atmospheric layers (full levels): Pa
!  presf: pressure in the interface of atmospheric layers (half levels): Pa
!     presf(..,1) : surface pressure ; presf(..,nlev+1)= TOA pressure
!  temp : temperature of atmospheric layers: K
!  q_lsliq: LS sub-column liquid water mixing ratio (kg/kg)
!  q_lsice: LS sub-column ice water mixing ratio (kg/kg)
!  q_cvliq: CONV sub-column liquid water mixing ratio (kg/kg)
!  q_cvice: CONV sub-column ice water mixing ratio (kg/kg)
!  ls_radliq: effective radius of LS liquid particles (meters)
!  ls_radice: effective radius of LS ice particles (meters)
!  cv_radliq: effective radius of CONV liquid particles (meters)
!  cv_radice: effective radius of CONV ice particles (meters)
!  ice_type : ice particle shape hypothesis (ice_type=0 for spheres, ice_type=1
!             for non spherical particles)
!
! Outputs:
!  pmol : molecular attenuated backscatter lidar signal power (m^-1.sr^-1)
!  pnorm: total attenuated backscatter lidar signal power (m^-1.sr^-1)
!  pnorm_perp_tot: perpendicular attenuated backscatter lidar signal power (m^-1.sr^-1)
!  tautot: optical thickess integrated from top to level z
!  refl : parasol(polder) reflectance
!
! Version 1.0 (June 2007)
! Version 1.1 (May 2008)
! Version 1.2 (June 2008)
! Version 2.0 (October 2008)
! Version 2.1 (December 2008)
!---------------------------------------------------------------------------------

      IMPLICIT NONE
      REAL :: SRsat
      PARAMETER (SRsat = 0.01)  ! threshold full attenuation
      REAL :: eps_loc=TINY(SRsat)

      LOGICAL ok_parasol
      PARAMETER (ok_parasol=.true.)  ! set to .true. if you want to activate parasol reflectances

      INTEGER i, k

      INTEGER INDX_LSLIQ,INDX_LSICE,INDX_CVLIQ,INDX_CVICE
      PARAMETER (INDX_LSLIQ=1,INDX_LSICE=2,INDX_CVLIQ=3,INDX_CVICE=4)
! inputs:
      INTEGER npoints,nlev,npart,ice_type
      INTEGER nrefl
      real undef                 ! undefined value
      REAL pres(npoints,nlev)    ! pressure full levels
      REAL presf(npoints,nlev+1) ! pressure half levels
      REAL q_lsliq(npoints,nlev), q_lsice(npoints,nlev)
      REAL q_cvliq(npoints,nlev), q_cvice(npoints,nlev)
      REAL ls_radliq(npoints,nlev), ls_radice(npoints,nlev)
      REAL cv_radliq(npoints,nlev), cv_radice(npoints,nlev)

! outputs (for each subcolumn):

      REAL pmol(npoints,nlev)  ! molecular backscatter signal power (m^-1.sr^-1)
      REAL pnorm(npoints,nlev) ! total lidar backscatter signal power (m^-1.sr^-1)
      REAL tautot(npoints,nlev)! optical thickess integrated from top
      REAL refl(npoints,nrefl)! parasol reflectance ! parasol

! actsim variables:

      REAL km, rdiffm, Qscat, Cmol
      PARAMETER (Cmol = 6.2446e-32) ! depends on wavelength
      PARAMETER (km = 1.38e-23)     ! Boltzmann constant (J/K)

      PARAMETER (rdiffm = 0.7)      ! multiple scattering correction parameter
      PARAMETER (Qscat = 2.0)       ! particle scattering efficiency at 532 nm

      REAL rholiq, rhoice
      PARAMETER (rholiq=1.0e+03)     ! liquid water (kg/m3)
      PARAMETER (rhoice=0.5e+03)     ! ice (kg/m3)

      REAL pi, rhopart(npart)
      REAL polpart(npart,5)  ! polynomial coefficients derived for spherical and non spherical
                             ! particules

!   grid-box variables:
      REAL rad_part(npoints,nlev,npart)
      REAL rhoair(npoints,nlev), zheight(npoints,nlev+1)
      REAL beta_mol(npoints,nlev), alpha_mol(npoints,nlev)
      REAL kp_part(npoints,nlev,npart)

!   sub-column variables:
      REAL qpart(npoints,nlev,npart) ! mixing ratio particles in each subcolumn
      REAL alpha_part(npoints,nlev,npart)
      REAL tau_mol_lay(npoints)  ! temporary variable, moL. opt. thickness of layer k
      REAL tau_mol(npoints,nlev) ! optical thickness between TOA and bottom of layer k
      REAL tau_part(npoints,nlev,npart)
      REAL betatot(npoints,nlev)
      REAL tautot_lay(npoints)   ! temporary variable, total opt. thickness of layer k
!     Optical thickness from TOA to surface for Parasol
      REAL tautot_S_liq(npoints),tautot_S_ice(npoints)     ! for liq and ice clouds

! Local variables
      REAL Alpha, Beta, Gamma           ! Polynomial coefficient for ATBperp computation
      REAL temp(npoints,nlev)           ! temperature of layer k
      REAL betatot_ice(npoints,nlev)    ! backscatter coefficient for ice particles
      REAL beta_perp_ice(npoints,nlev)  ! perpendicular backscatter coefficient for ice
      REAL betatot_liq(npoints,nlev)    ! backscatter coefficient for liquid particles
      REAL beta_perp_liq(npoints,nlev)  ! perpendicular backscatter coefficient for liq
      REAL tautot_ice(npoints,nlev)     ! total optical thickness of ice
      REAL tautot_liq(npoints,nlev)     ! total optical thickness of liq
      REAL tautot_lay_ice(npoints)      ! total optical thickness of ice in the layer k
      REAL tautot_lay_liq(npoints)      ! total optical thickness of liq in the layer k
      REAL pnorm_liq(npoints,nlev)      ! lidar backscattered signal power for liquid
      REAL pnorm_ice(npoints,nlev)      ! lidar backscattered signal power for ice
      REAL pnorm_perp_ice(npoints,nlev) ! perpendicular lidar backscattered signal power for ice
      REAL pnorm_perp_liq(npoints,nlev) ! perpendicular lidar backscattered signal power for liq
      REAL term1, term2, term3

! Output variable
      REAL pnorm_perp_tot (npoints,nlev) ! perpendicular lidar backscattered signal power

!------------------------------------------------------------
!---- 0. Initialisation :
!------------------------------------------------------------
      betatot_ice(:,:)=0.
      betatot_liq(:,:)=0.
      beta_perp_ice(:,:)=0.
      beta_perp_liq(:,:)=0.
      tautot_ice(:,:)=0.
      tautot_liq(:,:)=0.
      tautot_lay_ice(:)=0.
      tautot_lay_liq(:)=0.
      pnorm_liq(:,:)=0.
      pnorm_ice(:,:)=0.
      pnorm_perp_ice(:,:)=0.
      pnorm_perp_liq(:,:)=0.
      pnorm_perp_tot(:,:)=0.


! Polynomial coefficients (Alpha, Beta, Gamma) which allow to compute the ATBperpendicular
! as a function of the ATB for ice or liquid cloud particles derived from CALIPSO-GOCCP
! observations at 120m vertical grid (Cesana and Chepfer, JGR, 2013).
!
! Relationship between ATBice and ATBperp,ice for ice particles
!  ATBperp,ice = Alpha*ATBice
      Alpha = 0.2904

! Relationship between ATBice and ATBperp,ice for liquid particles
!  ATBperp,ice = Beta*ATBice^2 + Gamma*ATBice
      Beta = 0.4099
      Gamma = 0.009

!------------------------------------------------------------
!---- 1. Preliminary definitions and calculations :
!------------------------------------------------------------

      if ( npart .ne. 4 ) then
!        WRITE(6,*)
!     1          'Error in lidar_simulator, npart should be 4, not',npart
!        stop
        CALL XIT('COSP', -8)
      endif

      pi = dacos(-1.D0)

! Polynomial coefficients for spherical liq/ice particles derived from Mie theory.
! Polynomial coefficients for non spherical particles derived from a composite of
! Ray-tracing theory for large particles (e.g. Noel et al., Appl. Opt., 2001)
! and FDTD theory for very small particles (Yang et al., JQSRT, 2003).

! We repeat the same coefficients for LS and CONV cloud to make code more readable
!*     LS Liquid water coefficients:
         polpart(INDX_LSLIQ,1) =  2.6980e-8
         polpart(INDX_LSLIQ,2) = -3.7701e-6
         polpart(INDX_LSLIQ,3) =  1.6594e-4
         polpart(INDX_LSLIQ,4) = -0.0024
         polpart(INDX_LSLIQ,5) =  0.0626
!*     LS Ice coefficients:
      if (ice_type.eq.0) then
         polpart(INDX_LSICE,1) = -1.0176e-8
         polpart(INDX_LSICE,2) =  1.7615e-6
         polpart(INDX_LSICE,3) = -1.0480e-4
         polpart(INDX_LSICE,4) =  0.0019
         polpart(INDX_LSICE,5) =  0.0460
      endif
!*     LS Ice NS coefficients:
      if (ice_type.eq.1) then
         polpart(INDX_LSICE,1) = 1.3615e-8
         polpart(INDX_LSICE,2) = -2.04206e-6
         polpart(INDX_LSICE,3) = 7.51799e-5
         polpart(INDX_LSICE,4) = 0.00078213
         polpart(INDX_LSICE,5) = 0.0182131
      endif
!*     CONV Liquid water coefficients:
         polpart(INDX_CVLIQ,1) =  2.6980e-8
         polpart(INDX_CVLIQ,2) = -3.7701e-6
         polpart(INDX_CVLIQ,3) =  1.6594e-4
         polpart(INDX_CVLIQ,4) = -0.0024
         polpart(INDX_CVLIQ,5) =  0.0626
!*     CONV Ice coefficients:
      if (ice_type.eq.0) then
         polpart(INDX_CVICE,1) = -1.0176e-8
         polpart(INDX_CVICE,2) =  1.7615e-6
         polpart(INDX_CVICE,3) = -1.0480e-4
         polpart(INDX_CVICE,4) =  0.0019
         polpart(INDX_CVICE,5) =  0.0460
      endif
      if (ice_type.eq.1) then
         polpart(INDX_CVICE,1) = 1.3615e-8
         polpart(INDX_CVICE,2) = -2.04206e-6
         polpart(INDX_CVICE,3) = 7.51799e-5
         polpart(INDX_CVICE,4) = 0.00078213
         polpart(INDX_CVICE,5) = 0.0182131
      endif

! density:
!*    clear-sky air:
      rhoair = pres/(287.04*temp)

!*    liquid/ice particules:
      rhopart(INDX_LSLIQ) = rholiq
      rhopart(INDX_LSICE) = rhoice
      rhopart(INDX_CVLIQ) = rholiq
      rhopart(INDX_CVICE) = rhoice

! effective radius particles:
      rad_part(:,:,INDX_LSLIQ) = ls_radliq(:,:)
      rad_part(:,:,INDX_LSICE) = ls_radice(:,:)
      rad_part(:,:,INDX_CVLIQ) = cv_radliq(:,:)
      rad_part(:,:,INDX_CVICE) = cv_radice(:,:)
      rad_part(:,:,:)=MAX(rad_part(:,:,:),0.)
      rad_part(:,:,:)=MIN(rad_part(:,:,:),70.0e-6)

! altitude at half pressure levels:
      zheight(:,1) = 0.0
      do k = 2, nlev+1
        zheight(:,k) = zheight(:,k-1)
     1               -(presf(:,k)-presf(:,k-1))/(rhoair(:,k-1)*9.81)
      enddo

!------------------------------------------------------------
!---- 2. Molecular alpha and beta:
!------------------------------------------------------------

      beta_mol = pres/km/temp * Cmol
      alpha_mol = 8.0*pi/3.0 * beta_mol

!------------------------------------------------------------
!---- 3. Particles alpha and beta:
!------------------------------------------------------------

! polynomes kp_lidar derived from Mie theory:
      do i = 1, npart
       where ( rad_part(:,:,i).gt.0.0)
         kp_part(:,:,i) = polpart(i,1)*(rad_part(:,:,i)*1e6)**4
     1                  + polpart(i,2)*(rad_part(:,:,i)*1e6)**3
     2                  + polpart(i,3)*(rad_part(:,:,i)*1e6)**2
     3                  + polpart(i,4)*(rad_part(:,:,i)*1e6)
     4                  + polpart(i,5)
       elsewhere
          kp_part(:,:,i) = 0.
       endwhere
      enddo

! mixing ratio particules in each subcolumn:
      qpart(:,:,INDX_LSLIQ) = q_lsliq(:,:) ! oct08
      qpart(:,:,INDX_LSICE) = q_lsice(:,:) ! oct08
      qpart(:,:,INDX_CVLIQ) = q_cvliq(:,:) ! oct08
      qpart(:,:,INDX_CVICE) = q_cvice(:,:) ! oct08

! alpha of particles in each subcolumn:
      do i = 1, npart
        where ( rad_part(:,:,i).gt.0.0)
          alpha_part(:,:,i) = 3.0/4.0 * Qscat
     1                      * rhoair(:,:) * qpart(:,:,i)
     2                      / (rhopart(i) * rad_part(:,:,i) )
        elsewhere
          alpha_part(:,:,i) = 0.
        endwhere
      enddo

!------------------------------------------------------------
!---- 4.1 Total Backscatter signal:
!------------------------------------------------------------

! optical thickness (molecular):
!     opt. thick of each layer
      tau_mol(:,1:nlev) = alpha_mol(:,1:nlev)
     1                  * (zheight(:,2:nlev+1)-zheight(:,1:nlev))

!     opt. thick from TOA
      DO k = nlev-1, 1, -1
         tau_mol(:,k) = tau_mol(:,k) + tau_mol(:,k+1)
      ENDDO

! optical thickness (particles):

      tau_part = rdiffm * alpha_part
      DO i = 1, npart
!       opt. thick of each layer
         tau_part(:,:,i) = tau_part(:,:,i)
     1                   * (zheight(:,2:nlev+1)-zheight(:,1:nlev))

!       opt. thick from TOA
         DO k = nlev-1, 1, -1
            tau_part(:,k,i) = tau_part(:,k,i) + tau_part(:,k+1,i)
         ENDDO
      ENDDO

! molecular signal:
!      Upper layer
       pmol(:,nlev) = beta_mol(:,nlev) / (2.0*tau_mol(:,nlev))
     1              * (1.-exp(-2.0*tau_mol(:,nlev)))
!      Other layers
       DO k= nlev-1, 1, -1
          tau_mol_lay(:) = tau_mol(:,k)-tau_mol(:,k+1) ! opt. thick. of layer k
          WHERE (tau_mol_lay(:).GT.0.)
             pmol(:,k) = beta_mol(:,k) * EXP(-2.0*tau_mol(:,k+1))
     1                 / (2.0*tau_mol_lay(:))
     2                 * (1.-exp(-2.0*tau_mol_lay(:)))
          ELSEWHERE
!         This must never happend, but just in case, to avoid div. by 0
             pmol(:,k) = beta_mol(:,k) * EXP(-2.0*tau_mol(:,k+1))
          END WHERE

      END DO
!
! Total signal (molecular + particules):
!
! For performance reason on vector computers, the 2 following lines should not be used
! and should be replace by the later one.
!      betatot(:,:) = beta_mol(:,:) + sum(kp_part*alpha_part,dim=3)
!      tautot(:,:)  = tau_mol(:,:)  + sum(tau_part,dim=3)
      betatot(:,:) = beta_mol(:,:)
      tautot(:,:)  = tau_mol(:,:)
      DO i = 1, npart
         betatot(:,:) = betatot(:,:) + kp_part(:,:,i)*alpha_part(:,:,i)
         tautot(:,:) = tautot(:,:)  + tau_part(:,:,i)
      ENDDO                     ! i
!
!     Upper layer
      pnorm(:,nlev) = betatot(:,nlev) / (2.0*tautot(:,nlev))
     1              * (1.-exp(-2.0*tautot(:,nlev)))
!     Other layers
      DO k= nlev-1, 1, -1
         tautot_lay(:) = tautot(:,k)-tautot(:,k+1) ! optical thickness of layer k
         WHERE (tautot_lay(:).GT.0.)
            pnorm(:,k) = betatot(:,k) * EXP(-2.0*tautot(:,k+1))
     1                 / (2.0*tautot_lay(:))
     2                 * (1.-EXP(-2.0*tautot_lay(:)))
         ELSEWHERE
!         This must never happend, but just in case, to avoid div. by 0
            pnorm(:,k) = betatot(:,k) * EXP(-2.0*tautot(:,k+1))
         END WHERE
      END DO

!------------------------------------------------------------
!---- 4.2 Ice/Liq Backscatter signal:
!------------------------------------------------------------

! Contribution of the molecular to beta
      betatot_ice(:,:) = beta_mol(:,:)
      betatot_liq(:,:) = beta_mol(:,:)

      tautot_ice(:,:) = tau_mol(:,:)
      tautot_liq(:,:) = tau_mol(:,:)

      DO i = 2, npart,2
         betatot_ice(:,:) = betatot_ice(:,:)+
     1                      kp_part(:,:,i)*alpha_part(:,:,i)
         tautot_ice(:,:) = tautot_ice(:,:)  + tau_part(:,:,i)
      ENDDO ! i
      DO i = 1, npart,2
         betatot_liq(:,:) = betatot_liq(:,:)+
     1                      kp_part(:,:,i)*alpha_part(:,:,i)
         tautot_liq(:,:) = tautot_liq(:,:)  + tau_part(:,:,i)
      ENDDO ! i


! Computation of the ice and liquid lidar backscattered signal (ATBice and ATBliq)
!     Ice only
!     Upper layer
      pnorm_ice(:,nlev) = betatot_ice(:,nlev) /
     1                    (2.*tautot_ice(:,nlev))*
     2                    (1.-exp(-2.0*tautot_ice(:,nlev)))

      DO k= nlev-1, 1, -1
         tautot_lay_ice(:) = tautot_ice(:,k)-tautot_ice(:,k+1)
         WHERE (tautot_lay_ice(:).GT.0.)
            pnorm_ice(:,k)=betatot_ice(:,k)*EXP(-2.0*tautot_ice(:,k+1))/
     1                     (2.*tautot_lay_ice(:)) *
     2                     (1.-EXP(-2.0*tautot_lay_ice(:)))
         ELSEWHERE
            pnorm_ice(:,k)=betatot_ice(:,k)*EXP(-2.0*tautot_ice(:,k+1))
         END WHERE
      ENDDO

!     Liquid only
!     Upper layer
      pnorm_liq(:,nlev) = betatot_liq(:,nlev) / (2.*tautot_liq(:,nlev))
     1                  * (1.-exp(-2.0*tautot_liq(:,nlev)))

      DO k= nlev-1, 1, -1
         tautot_lay_liq(:) = tautot_liq(:,k)-tautot_liq(:,k+1)
         WHERE (tautot_lay_liq(:).GT.0.)
            pnorm_liq(:,k)=betatot_liq(:,k)*EXP(-2.0*tautot_liq(:,k+1))/
     1                     (2.*tautot_lay_liq(:))*
     2                     (1.-EXP(-2.0*tautot_lay_liq(:)))
         ELSEWHERE
            pnorm_liq(:,k)=betatot_liq(:,k)*EXP(-2.0*tautot_liq(:,k+1))
         END WHERE
      ENDDO


! Computation of ATBperp,ice/liq from ATBice/liq including the multiple scattering
! contribution (Cesana and Chepfer 2013, JGR)
!  ATBperp,ice = Alpha*ATBice
!  ATBperp,liq = Beta*ATBliq^2 + Gamma*ATBliq

      DO k= nlev, 1, -1
         pnorm_perp_ice(:,k) = Alpha * pnorm_ice(:,k) ! Ice particles
         pnorm_perp_liq(:,k) = 1000*Beta * pnorm_liq(:,k)**2
     1                       + Gamma * pnorm_liq(:,k) ! Liquid particles
      ENDDO

! Computation of beta_perp_ice/liq using the lidar equation
!     Ice only
!     Upper layer
      beta_perp_ice(:,nlev) = pnorm_perp_ice(:,nlev)
     1                      * (2.*tautot_ice(:,nlev))
     2                      / (1.-exp(-2.0*tautot_ice(:,nlev)))

      DO k= nlev-1, 1, -1
         tautot_lay_ice(:) = tautot_ice(:,k)-tautot_ice(:,k+1)
         DO i = 1, npoints
            IF (tautot_lay_ice(i).GT.0.) THEN
               beta_perp_ice(i,k) = pnorm_perp_ice(i,k)
     1                       / MAX(EXP(-2.0*tautot_ice(i,k+1)),eps_loc)
     2                       * (2.*tautot_lay_ice(i))
     3                       / (1.-exp(-2.0*tautot_lay_ice(i)))
            ELSE
               beta_perp_ice(i,k)=pnorm_perp_ice(i,k)
     1                        /MAX(EXP(-2.0*tautot_ice(i,k+1)),eps_loc)
            END IF
         END DO
!         WHERE (tautot_lay_ice(:).GT.0.)
!            beta_perp_ice(:,k) = pnorm_perp_ice(:,k)
!     1                         / EXP(-2.0*tautot_ice(:,k+1))
!     2                         * (2.*tautot_lay_ice(:))
!     3                         / (1.-exp(-2.0*tautot_lay_ice(:)))
!
!         ELSEWHERE
!            beta_perp_ice(:,k)=pnorm_perp_ice(:,k)
!     1                        /EXP(-2.0*tautot_ice(:,k+1))
!         END WHERE
      ENDDO

!     Liquid only
!     Upper layer
      beta_perp_liq(:,nlev) = pnorm_perp_liq(:,nlev)
     1                      * (2.*tautot_liq(:,nlev))
     2                      / (1.-exp(-2.0*tautot_liq(:,nlev)))

!      WRITE(*,*) "beta_prep_liq"
      DO k= nlev-1, 1, -1
         tautot_lay_liq(:) = tautot_liq(:,k)-tautot_liq(:,k+1)
! Expand to trouble shoot issue
         DO i = 1, npoints
            IF (tautot_lay_liq(i).GT.0.) THEN
!               WRITE(*,*) 'i,k',i,k
!               WRITE(*,*) i,k,pnorm_perp_liq(i,k),tautot_liq(i,k),
!     1                        tautot_liq(i,k+1),tautot_lay_liq(i)

!               term1 = EXP(-2.0*tautot_liq(i,k+1))
!               term2 = (2.*tautot_lay_liq(i))
!               term3 = (1.-exp(-2.0*tautot_lay_liq(i)))
!               WRITE(*,*) i,k,term1, term2, term3

               beta_perp_liq(i,k) = pnorm_perp_liq(i,k)
     1                       / MAX(EXP(-2.0*tautot_liq(i,k+1)),eps_loc)
     2                       * (2.*tautot_lay_liq(i))
     3                       / (1.-exp(-2.0*tautot_lay_liq(i)))
            ELSE
            beta_perp_liq(i,k)=pnorm_perp_liq(i,k)
     1                        /MAX(EXP(-2.0*tautot_liq(i,k+1)),eps_loc)
         ENDIF
      END DO
!         WHERE (tautot_lay_liq(:).GT.0.)
!            beta_perp_liq(:,k) = pnorm_perp_liq(:,k)
!     1                         / EXP(-2.0*tautot_liq(:,k+1))
!     2                         * (2.*tautot_lay_liq(:))
!     3                         / (1.-exp(-2.0*tautot_lay_liq(:)))
!
!         ELSEWHERE
!            beta_perp_liq(:,k)=pnorm_perp_liq(:,k)
!     1                        /EXP(-2.0*tautot_liq(:,k+1))
!         END WHERE
      ENDDO

!------------------------------------------------------------
!---- 4.3 Perpendicular Backscatter signal:
!------------------------------------------------------------

! Computation of the total perpendicular lidar signal (ATBperp for liq+ice)
!     Upper layer
      WHERE(tautot(:,nlev).GT.0)
         pnorm_perp_tot(:,nlev) =
     1         (beta_perp_ice(:,nlev)+beta_perp_liq(:,nlev)
     2        -(beta_mol(:,nlev)/(1+1/0.0284)))
     3        / (2.*tautot(:,nlev))
     4        * (1.-exp(-2.0*tautot(:,nlev)))
      ELSEWHERE
         pnorm_perp_tot(:,nlev) = 0.
      ENDWHERE

!     Other layers
      DO k= nlev-1, 1, -1
         tautot_lay(:) = tautot(:,k)-tautot(:,k+1) ! optical thickness of layer k

          ! The perpendicular component of the molecular backscattered signal (Betaperp) has been
          ! taken into account two times (once for liquid and once for ice).
          ! We remove one contribution using
          ! Betaperp=beta_mol(:,k)/(1+1/0.0284)) [bodhaine et al. 1999] in the following equations:
         WHERE (pnorm(:,k).eq.0)
            pnorm_perp_tot(:,k)=0.
         ELSEWHERE
            WHERE (tautot_lay(:).GT.0.)
               pnorm_perp_tot(:,k) =
     1            (beta_perp_ice(:,k)+beta_perp_liq(:,k)
     2           -(beta_mol(:,k)/(1+1/0.0284))) *
     3             EXP(-2.0*tautot(:,k+1)) / (2.*tautot_lay(:))
     4           * (1.-EXP(-2.0*tautot_lay(:)))
            ELSEWHERE
          !         This must never happen, but just in case, to avoid div. by 0
               pnorm_perp_tot(:,k) =
     1             (beta_perp_ice(:,k)+beta_perp_liq(:,k)
     2            -(beta_mol(:,k)/(1+1/0.0284))) *
     3              EXP(-2.0*tautot(:,k+1))
            END WHERE
         ENDWHERE

      END DO

!-------- End computation Lidar --------------------------

!---------------------------------------------------------
!  Parasol/Polder module
!
!  Purpose : Compute reflectance for one particular viewing direction
!  and 5 solar zenith angles (calculation valid only over ocean)
! ---------------------------------------------------------

! initialization:
      refl(:,:) = 0.0

! activate parasol calculations:
      if (ok_parasol) then

!     Optical thickness from TOA to surface
         tautot_S_liq = 0.
         tautot_S_ice = 0.
         tautot_S_liq(:) = tautot_S_liq(:)
     1                   + tau_part(:,1,1) + tau_part(:,1,3)
         tautot_S_ice(:) = tautot_S_ice(:)
     1                   + tau_part(:,1,2) + tau_part(:,1,4)

         call parasol(npoints,nrefl,undef,
     1                tautot_S_liq,tautot_S_ice,
     2                refl)

      endif                     ! ok_parasol

      END SUBROUTINE lidar_simulator

      SUBROUTINE parasol(npoints,nrefl,undef,
     1                   tautot_S_liq,tautot_S_ice ,
     2                   refl)
!---------------------------------------------------------------------------------
! Purpose: To compute Parasol reflectance signal from model-simulated profiles
!          of cloud water and cloud fraction in each sub-column of each model
!          gridbox.
!
!
! December 2008, S. Bony,  H. Chepfer and J-L. Dufresne :
! - optimization for vectorization
!
! Version 2.0 (October 2008)
! Version 2.1 (December 2008)
!---------------------------------------------------------------------------------

      IMPLICIT NONE

! inputs
      INTEGER npoints           ! Number of horizontal gridpoints
      INTEGER nrefl             ! Number of angles for which the reflectance
                                 ! is computed. Can not be greater then ntetas
      REAL undef                ! Undefined value. Currently not used
      REAL tautot_S_liq(npoints) ! liquid water cloud optical thickness,
                                   ! integrated from TOA to surface
      REAL tautot_S_ice(npoints) ! same for ice water clouds only
! outputs
      REAL refl(npoints,nrefl)  ! Parasol reflectances
!
! Local variables
      REAL tautot_S(npoints)    ! cloud optical thickness, from TOA to surface
      REAL frac_taucol_liq(npoints), frac_taucol_ice(npoints)

      REAL pi
!   look up table variables:
      INTEGER ny, it
      INTEGER ntetas, nbtau     ! number of angle and of optical thickness
                                ! of the look-up table
      PARAMETER (ntetas=5, nbtau=7)
      REAL aa(ntetas,nbtau-1), ab(ntetas,nbtau-1)
      REAL ba(ntetas,nbtau-1), bb(ntetas,nbtau-1)
      REAL tetas(ntetas),tau(nbtau)
      REAL r_norm(ntetas)
      REAL rlumA(ntetas,nbtau), rlumB(ntetas,nbtau)
      REAL rlumA_mod(npoints,5), rlumB_mod(npoints,5)

      DATA tau   /0., 1., 5., 10., 20., 50., 100./
      DATA tetas /0., 20., 40., 60., 80./

! Look-up table for spherical liquid particles:
      DATA (rlumA(1,ny),ny=1,nbtau) /0.03, 0.090886, 0.283965,
     1      0.480587, 0.695235, 0.908229, 1.0 /
      DATA (rlumA(2,ny),ny=1,nbtau) /0.03, 0.072185, 0.252596,
     1      0.436401,  0.631352, 0.823924, 0.909013 /
      DATA (rlumA(3,ny),ny=1,nbtau) /0.03, 0.058410, 0.224707,
     1      0.367451,  0.509180, 0.648152, 0.709554 /
       DATA (rlumA(4,ny),ny=1,nbtau) /0.03, 0.052498, 0.175844,
     1      0.252916,  0.326551, 0.398581, 0.430405 /
       DATA (rlumA(5,ny),ny=1,nbtau) /0.03, 0.034730, 0.064488,
     1      0.081667,  0.098215, 0.114411, 0.121567 /

! Look-up table for ice particles:
       DATA (rlumB(1,ny),ny=1,nbtau) /0.03, 0.092170, 0.311941,
     1       0.511298, 0.712079 , 0.898243 , 0.976646 /
        DATA (rlumB(2,ny),ny=1,nbtau) /0.03, 0.087082, 0.304293,
     1       0.490879,  0.673565, 0.842026, 0.912966 /
        DATA (rlumB(3,ny),ny=1,nbtau) /0.03, 0.083325, 0.285193,
     1       0.430266,  0.563747, 0.685773,  0.737154 /
       DATA (rlumB(4,ny),ny=1,nbtau) /0.03, 0.084935, 0.233450,
     1       0.312280, 0.382376, 0.446371, 0.473317 /
       DATA (rlumB(5,ny),ny=1,nbtau) /0.03, 0.054157, 0.089911,
     1       0.107854, 0.124127, 0.139004, 0.145269 /

!--------------------------------------------------------------------------------
! Lum_norm=f(tetaS,tau_cloud) derived from adding-doubling calculations
!        valid ONLY ABOVE OCEAN (albedo_sfce=5%)
!        valid only in one viewing direction (theta_v=30�, phi_s-phi_v=320�)
!        based on adding-doubling radiative transfer computation
!        for tau values (0 to 100) and for tetas values (0 to 80)
!        for 2 scattering phase functions: liquid spherical, ice non spherical

       IF ( nrefl.GT. ntetas ) THEN
!          WRITE(6,*)'Error in lidar_simulator,nrefl should be less then'
!     1           ,ntetas,' not',nrefl
!          STOP
          CALL XIT('COSP', -9)
       ENDIF

       rlumA_mod=0
       rlumB_mod=0
!
       pi = ACOS(-1.0)
       r_norm(:)=1./ COS(pi/180.*tetas(:))
!
       tautot_S_liq(:)=MAX(tautot_S_liq(:),tau(1))
       tautot_S_ice(:)=MAX(tautot_S_ice(:),tau(1))
       tautot_S(:) = tautot_S_ice(:) + tautot_S_liq(:)
!
! relative fraction of the opt. thick due to liquid or ice clouds
       WHERE (tautot_S(:) .GT. 0.)
          frac_taucol_liq(:) = tautot_S_liq(:) / tautot_S(:)
          frac_taucol_ice(:) = tautot_S_ice(:) / tautot_S(:)
       ELSEWHERE
          frac_taucol_liq(:) = 1.
          frac_taucol_ice(:) = 0.
       END WHERE
       tautot_S(:)=MIN(tautot_S(:),tau(nbtau))
!
! Linear interpolation :

       DO ny=1,nbtau-1
! microphysics A (liquid clouds)
          aA(:,ny) = (rlumA(:,ny+1)-rlumA(:,ny))/(tau(ny+1)-tau(ny))
          bA(:,ny) = rlumA(:,ny) - aA(:,ny)*tau(ny)
! microphysics B (ice clouds)
          aB(:,ny) = (rlumB(:,ny+1)-rlumB(:,ny))/(tau(ny+1)-tau(ny))
          bB(:,ny) = rlumB(:,ny) - aB(:,ny)*tau(ny)
       ENDDO
!
       DO it=1,ntetas
          DO ny=1,nbtau-1
            WHERE (tautot_S(:).GE.tau(ny).AND.tautot_S(:).LE.tau(ny+1))
               rlumA_mod(:,it) = aA(it,ny)*tautot_S(:) + bA(it,ny)
               rlumB_mod(:,it) = aB(it,ny)*tautot_S(:) + bB(it,ny)
            END WHERE
          END DO
       END DO
!
       DO it=1,ntetas
          refl(:,it) = frac_taucol_liq(:) * rlumA_mod(:,it)
     1               + frac_taucol_ice(:) * rlumB_mod(:,it)
! normalized radiance -> reflectance:
          refl(:,it) = refl(:,it) * r_norm(it)
       ENDDO

       RETURN
       END SUBROUTINE parasol


      MODULE MOD_COSP_LIDAR
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      IMPLICIT NONE

      CONTAINS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE COSP_LIDAR ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_LIDAR(gbx,sgx,sghydro,y)

  ! Arguments
      type(cosp_gridbox),intent(in) :: gbx ! Gridbox info
      type(cosp_subgrid),intent(in) :: sgx ! Subgrid info
      type(cosp_sghydro),intent(in) :: sghydro ! Subgrid info for hydrometeors
      type(cosp_sglidar),intent(inout) :: y ! Subgrid output

  ! Local variables
      integer :: i, iz, ipnt
      real :: presf(sgx%Npoints, sgx%Nlevels + 1)
      real :: frac_out(sgx%Npoints, sgx%Nlevels)
      real,dimension(sgx%Npoints, sgx%Nlevels) :: lsca,mr_ll,mr_li,
     1                                            mr_cl,mr_ci,
     2                                            re_ll,re_li,
     3                                            re_cl, re_ci
      real,dimension(sgx%Npoints, sgx%Nlevels) :: beta_tot,tau_tot
      real,dimension(sgx%Npoints, sgx%Nlevels) :: betaperp_tot
      real,dimension(sgx%Npoints, PARASOL_NREFL)  :: refle


      presf(:,1:sgx%Nlevels) = gbx%ph
      presf(:,sgx%Nlevels + 1) = 0.0
      lsca = gbx%tca-gbx%cca
      do i=1,sgx%Ncolumns
! Temporary arrays for simulator call
         mr_ll(:,:) = sghydro%mr_hydro(:,i,:,I_LSCLIQ)
         mr_li(:,:) = sghydro%mr_hydro(:,i,:,I_LSCICE)
         mr_cl(:,:) = sghydro%mr_hydro(:,i,:,I_CVCLIQ)
         mr_ci(:,:) = sghydro%mr_hydro(:,i,:,I_CVCICE)
         re_ll(:,:) = sghydro%Reff(:,i,:,I_LSCLIQ)
         re_li(:,:) = sghydro%Reff(:,i,:,I_LSCICE)
         re_cl(:,:) = sghydro%Reff(:,i,:,I_CVCLIQ)
         re_ci(:,:) = sghydro%Reff(:,i,:,I_CVCICE)

         call lidar_simulator(sgx%Npoints, sgx%Nlevels, 4,
     1                        PARASOL_NREFL, LIDAR_UNDEF, gbx%p, presf,
     2                               gbx%T, mr_ll, mr_li, mr_cl, mr_ci,
     3                               re_ll, re_li, re_cl, re_ci,
     5                        gbx%lidar_ice_type, y%beta_mol, beta_tot,
     6                                   betaperp_tot, tau_tot, refle )

         y%betaperp_tot(:,i,:) = betaperp_tot(:,:)
         y%beta_tot(:,i,:) = beta_tot(:,:)
         y%tau_tot(:,i,:)  = tau_tot(:,:)
         y%refl(:,i,:)     = refle(:,:)

      enddo
 1001 FORMAT(A,I4,500(X,E12.4))

      END SUBROUTINE COSP_LIDAR

      END MODULE MOD_COSP_LIDAR


      MODULE MOD_LLNL_STATS
      USE MOD_COSP_CONSTANTS
      IMPLICIT NONE

      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------------- FUNCTION COSP_CFAD ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      FUNCTION COSP_CFAD(Npoints,Ncolumns,Nlevels,Nbins,x,xmin,xmax,
     1                   bmin,bwidth)
   ! Input arguments
      integer,intent(in) :: Npoints,Ncolumns,Nlevels,Nbins
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) :: x
      real,intent(in) :: xmin,xmax
      real,intent(in) :: bmin,bwidth

      real,dimension(Npoints,Nbins,Nlevels) :: cosp_cfad
   ! Local variables
      integer :: i, j, k
      integer :: ibin

   !--- Input arguments
   ! Npoints: Number of horizontal points
   ! Ncolumns: Number of subcolumns
   ! Nlevels: Number of levels
   ! Nbins: Number of x axis bins
   ! x: variable to process (Npoints,Ncolumns,Nlevels)
   ! xmin: minimum value allowed for x
   ! xmax: minimum value allowed for x
   ! bmin: mimumum value of first bin
   ! bwidth: bin width
   !
   ! Output: 2D histogram on each horizontal point (Npoints,Nbins,Nlevels)

      cosp_cfad = 0.0
   ! bwidth intervals in the range [bmin,bmax=bmin+Nbins*hwidth]
   ! Valid x values smaller than bmin and larger than bmax are set
   ! into the smallest bin and largest bin, respectively.
      do j = 1, Nlevels, 1
         do k = 1, Ncolumns, 1
            do i = 1, Npoints, 1
               if (x(i,k,j) == R_GROUND) then
                  cosp_cfad(i,:,j) = R_UNDEF
               elseif ((x(i,k,j) >= xmin) .and. (x(i,k,j) <= xmax)) then
                  ibin = ceiling((x(i,k,j) - bmin)/bwidth)
                  if (ibin > Nbins) ibin = Nbins
                  if (ibin < 1)     ibin = 1
                  cosp_cfad(i,ibin,j) = cosp_cfad(i,ibin,j) + 1.0
               end if
            enddo               !i
         enddo                  !k
      enddo                     !j
      where ((cosp_cfad /= R_UNDEF).and.(cosp_cfad /= 0.0))
     1                                  cosp_cfad = cosp_cfad / Ncolumns
      END FUNCTION COSP_CFAD

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------- SUBROUTINE COSP_LIDAR_ONLY_CLOUD -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_LIDAR_ONLY_CLOUD(Npoints,Ncolumns,Nlevels,
     1           temp_tot,beta_tot,betaperp_tot,beta_mol,Ze_tot,
     2                                lidar_only_freq_cloud,tcc)
   ! Input arguments
      integer,intent(in) :: Npoints,Ncolumns,Nlevels
      real,dimension(Npoints,Nlevels),intent(in) :: beta_mol ! Molecular backscatter
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) :: beta_tot ! Total backscattered signal
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) :: temp_tot ! Total backscattered signal
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) ::
     1                                                   betaperp_tot ! perpendicular Total backscattered signal
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) :: Ze_tot ! Radar reflectivity
   ! Output arguments
      real,dimension(Npoints,Nlevels),intent(out) ::
     1                                         lidar_only_freq_cloud
      real,dimension(Npoints),intent(out) :: tcc

   ! local variables
      real :: sc_ratio
      real :: s_cld, s_att
      parameter (S_cld = 5.0)   ! New (dec 2008) thresold for cloud detection
      parameter (s_att = 0.01)
      integer :: flag_sat       !first saturated level encountered from top
      integer :: flag_cld       !cloudy column
      integer :: pr,i,j

      lidar_only_freq_cloud = 0.0
      tcc = 0.0

      do pr=1,Npoints
         do i=1,Ncolumns
            flag_sat = 0
            flag_cld = 0
            do j=Nlevels,1,-1   !top->surf
               sc_ratio = beta_tot(pr,i,j)/beta_mol(pr,j)
               if ((sc_ratio .le. s_att) .and. (flag_sat .eq. 0))
     1                                                    flag_sat = j
               if (Ze_tot(pr,i,j) .lt. -30.) then !radar can't detect cloud
                  if ( (sc_ratio .gt. s_cld) .or.
     1                                        (flag_sat .eq. j) ) then !lidar sense cloud
                     lidar_only_freq_cloud(pr,j)=
     1                                   lidar_only_freq_cloud(pr,j)+1. !top->surf
                     flag_cld=1
                  endif
               else             !radar sense cloud (z%Ze_tot(pr,i,j) .ge. -30.)
                  flag_cld=1
               endif
            enddo               !levels
            if (flag_cld .eq. 1) tcc(pr)=tcc(pr)+1.
         enddo                  !columns
      enddo                     !points
      lidar_only_freq_cloud=lidar_only_freq_cloud/Ncolumns
      tcc=tcc/Ncolumns

      END SUBROUTINE COSP_LIDAR_ONLY_CLOUD
      END MODULE MOD_LLNL_STATS

      MODULE MOD_LMD_IPSL_STATS
      USE MOD_LLNL_STATS
      IMPLICIT NONE

      CONTAINS
      SUBROUTINE diag_lidar(npoints,ncol,llm,max_bin,nrefl,
     1                      tmp,pnorm,pnorm_perp,pmol,refl,land,pplay,
     2                      undef,ok_lidar_cfad,cfad2,srbval,ncat,
     3                      lidarcld,lidarcldphase,cldlayer,
     4                      cldlayerphase,lidarcldtmp,parasolrefl)
!
! -----------------------------------------------------------------------------------
! Lidar outputs :
!
! Diagnose cloud fraction (3D cloud fraction + low/middle/high/total cloud fraction)
! and phase cloud fraction (3D, low/mid/high/total and 3D temperature)
! from the lidar signals (ATB, ATBperp and molecular ATB) computed from model outputs
!      +
! Compute CFADs of lidar scattering ratio SR and of depolarization index
!
! Authors: Sandrine Bony and Helene Chepfer (LMD/IPSL, CNRS, UPMC, France).
!
! December 2008, S. Bony,  H. Chepfer and J-L. Dufresne :
! - change of the cloud detection threshold S_cld from 3 to 5, for better
! with both day and night observations. The optical thinest clouds are missed.
! - remove of the detection of the first fully attenuated layer encountered from above.
! December 2008, A. Bodas-Salcedo:
! - Dimensions of pmol reduced to (npoints,llm)
! August 2009, A. Bodas-Salcedo:
! - Warning message regarding PARASOL being valid only over ocean deleted.
! February 2010, A. Bodas-Salcedo:
! - Undef passed into cosp_cfad_sr
! June 2010, T. Yokohata, T. Nishimura and K. Ogochi
! Optimisation of COSP_CFAD_SR
!
! January 2013, G. Cesana, H. Chepfer:
! - Add the perpendicular component of the backscattered signal (pnorm_perp) in the arguments
! - Add the temperature (tmp) in the arguments
! - Add the 3D Phase cloud fraction (lidarcldphase) in the arguments
! - Add the Phase low mid high cloud fraction (cldlayerphase) in the arguments
! - Add the 3D Phase cloud fraction as a function of temperature (lidarcldtmp) in the arguments
! - Modification of the phase diagnosis within the COSP_CLDFRAC routine to integrate the phase
!   diagnosis (3D, low/mid/high, 3D temperature)
! Reference: Cesana G. and H. Chepfer (2013): Evaluation of the cloud water phase
! in a climate model using CALIPSO-GOCCP, J. Geophys. Res., doi: 10.1002/jgrd.50376
!
! ------------------------------------------------------------------------------------

! c inputs :
      integer npoints
      integer ncol
      integer llm
      integer max_bin           ! nb of bins for SR CFADs
      integer ncat              ! nb of cloud layer types (low,mid,high,total)
      integer nrefl             ! nb of solar zenith angles for parasol reflectances

      real undef                    ! undefined value
      real pnorm(npoints,ncol,llm)  ! lidar ATB
      real pmol(npoints,llm)        ! molecular ATB
      real land(npoints)            ! Landmask [0 - Ocean, 1 - Land]
      real pplay(npoints,llm)       ! pressure on model levels (Pa)
      logical ok_lidar_cfad         ! true if lidar CFAD diagnostics need to be computed
      real refl(npoints,ncol,nrefl) ! subgrid parasol reflectance ! parasol
      real tmp(npoints,llm)         ! temp at each levels
      real pnorm_perp(npoints,ncol,llm)  ! lidar perpendicular ATB

! c outputs :
      real lidarcld(npoints,llm)     ! 3D "lidar" cloud fraction
      real sub(npoints,llm)     ! 3D "lidar" indice
      real cldlayer(npoints,ncat)    ! "lidar" cloud layer fraction (low, mid, high, total)

      real cfad2(npoints,max_bin,llm) ! CFADs of SR
      real srbval(max_bin)           ! SR bins in CFADs
      real parasolrefl(npoints,nrefl)! grid-averaged parasol reflectance

! c threshold for cloud detection :
      real S_clr
      parameter (S_clr = 1.2)
      real S_cld
      parameter (S_cld = 5.0)  ! Thresold for cloud detection
      real S_att
      parameter (S_att = 0.01)

! c local variables :
      integer ic,k,i,j
      real x3d(npoints,ncol,llm)
      real x3d_c(npoints,llm),pnorm_c(npoints,llm)
      real xmax

! Output variables
      integer,parameter :: nphase = 6          ! nb of cloud layer phase types (ice,liquid,undefined,false ice,false liquid,Percent of ice)
      real lidarcldphase(npoints,llm,nphase)   ! 3D "lidar" phase cloud fraction
      real lidarcldtmp(npoints,40,5)           ! 3D "lidar" phase cloud fraction as a function of temp
      real cldlayerphase(npoints,ncat,nphase)  ! "lidar" phase low mid high cloud fraction

! SR detection threshold
      real, parameter  ::  S_cld_att = 30.     ! New threshold for undefine cloud phase detection


!
! c -------------------------------------------------------
! c 0- Initializations
! c -------------------------------------------------------
!
!  Should be modified in future version
      xmax=undef-1.0

! c -------------------------------------------------------
! c 1- Lidar scattering ratio :
! c -------------------------------------------------------

      do ic = 1, ncol
         pnorm_c = pnorm(:,ic,:)
        where ((pnorm_c.lt.xmax) .and. (pmol.lt.xmax) .and.
     1         (pmol.gt. 0.0 ))
            x3d_c = pnorm_c/pmol
        elsewhere
            x3d_c = undef
        end where
         x3d(:,ic,:) = x3d_c
      enddo

! c -------------------------------------------------------
! c 2- Diagnose cloud fractions (3D, low, middle, high, total)
! c from subgrid-scale lidar scattering ratios :
! c -------------------------------------------------------
      CALL COSP_CLDFRAC(npoints,ncol,llm,ncat,nphase,
     1                  tmp,x3d,pnorm,pnorm_perp,pplay, S_att,S_cld,
     2                  S_cld_att,undef,lidarcld,cldlayer,
     3                  lidarcldphase,sub,cldlayerphase,lidarcldtmp)
! c -------------------------------------------------------
! c 3- CFADs
! c -------------------------------------------------------
      if (ok_lidar_cfad) then
!
! c CFADs of subgrid-scale lidar scattering ratios :
! c -------------------------------------------------------
         CALL COSP_CFAD_SR(npoints,ncol,llm,max_bin,undef,
     1                     x3d,
     2                     S_att,S_clr,xmax,cfad2,srbval)
      endif   ! ok_lidar_cfad
! c -------------------------------------------------------

! c -------------------------------------------------------
! c 4- Compute grid-box averaged Parasol reflectances
! c -------------------------------------------------------

      parasolrefl(:,:) = 0.0

      do k = 1, nrefl
         do ic = 1, ncol
            parasolrefl(:,k) = parasolrefl(:,k) + refl(:,ic,k)
         enddo
      enddo

      do k = 1, nrefl
         parasolrefl(:,k) = parasolrefl(:,k) / float(ncol)
! if land=1 -> parasolrefl=undef
! if land=0 -> parasolrefl=parasolrefl
         parasolrefl(:,k) = parasolrefl(:,k) * MAX(1.0-land(:),0.0)
     1                    + (1.0 - MAX(1.0-land(:),0.0))*undef
      enddo

      RETURN
      END SUBROUTINE diag_lidar


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------------- FUNCTION COSP_CFAD_SR ------------------------
! Author: Sandrine Bony (LMD/IPSL, CNRS, Paris)
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CFAD_SR(Npoints,Ncolumns,Nlevels,Nbins,undef,
     1                        x,S_att,S_clr,xmax,cfad,srbval)

      IMPLICIT NONE

!--- Input arguments
! Npoints: Number of horizontal points
! Ncolumns: Number of subcolumns
! Nlevels: Number of levels
! Nbins: Number of x axis bins
! xmax: maximum value allowed for x
! S_att: Threshold for full attenuation
! S_clr: Threshold for clear-sky layer
!
!--- Input-Outout arguments
! x: variable to process (Npoints,Ncolumns,Nlevels), mofified where saturation occurs
!
! -- Output arguments
! srbval : values of the histogram bins
! cfad: 2D histogram on each horizontal point

! Input arguments
      integer Npoints,Ncolumns,Nlevels,Nbins
      real xmax,S_att,S_clr,undef
! Input-output arguments
      real x(Npoints,Ncolumns,Nlevels)
! Output :
      real cfad(Npoints,Nbins,Nlevels)
      real srbval(Nbins)
! Local variables
      integer i, j, k, ib
      real srbval_ext(0:Nbins)

! c -------------------------------------------------------
! c 0- Initializations
! c -------------------------------------------------------
      if ( Nbins .lt. 6) return

      srbval(1) =  S_att
      srbval(2) =  S_clr
      srbval(3) =  3.0
      srbval(4) =  5.0
      srbval(5) =  7.0
      srbval(6) = 10.0
      do i = 7, MIN(10,Nbins)
         srbval(i) = srbval(i-1) + 5.0
      enddo
      DO i = 11, MIN(13,Nbins)
         srbval(i) = srbval(i-1) + 10.0
      enddo
      srbval(MIN(14,Nbins)) = 80.0
      srbval(Nbins) = xmax
      cfad(:,:,:) = 0.0

      srbval_ext(1:Nbins) = srbval
      srbval_ext(0) = -1.0

! c -------------------------------------------------------
! c c- Compute CFAD
! c -------------------------------------------------------

      do j = 1, Nlevels
         do ib = 1, Nbins
            do i = 1, Npoints
               do k = 1, Ncolumns
                  if (x(i,k,j) /= undef) then
                     if ((x(i,k,j).gt.srbval_ext(ib-1)) .and.
     1                   (x(i,k,j).le.srbval_ext(ib)))
     2                                 cfad(i,ib,j) = cfad(i,ib,j) + 1.0
                  else
                     cfad(i,:,j) = undef
                  endif
               enddo ! k
            enddo ! i
         enddo ! ib
      enddo ! j

      where (cfad .ne. undef)  cfad = cfad / float(Ncolumns)

! c -------------------------------------------------------
      RETURN
      END SUBROUTINE COSP_CFAD_SR

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------------- SUBROUTINE COSP_CLDFRAC -------------------
! c Purpose: Cloud fraction diagnosed from lidar measurements
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CLDFRAC(Npoints,Ncolumns,Nlevels,Ncat,Nphase,
     1                        tmp,x,ATB,ATBperp,pplay,S_att,S_cld,
     2                        S_cld_att,undef,lidarcld,cldlayer,
     3                        lidarcldphase,nsub,cldlayerphase,
     4                        lidarcldtemp)


      IMPLICIT NONE

! Input arguments
      integer Npoints,Ncolumns,Nlevels,Ncat
      real x(Npoints,Ncolumns,Nlevels)


! Local parameters
      integer nphase                  ! nb of cloud layer phase types
                                      ! (ice,liquid,undefined,false ice,false liquid,Percent of ice)
      integer,parameter  ::  Ntemp=40 ! indice of the temperature vector
      integer ip, k, iz, ic, ncol, nlev, i, itemp ! loop indice
      real  S_cld_att           ! New threshold for undefine cloud phase detection (SR=30)
      integer toplvlsat         ! level of the first cloud with SR>30
      real alpha50, beta50, gamma50, delta50, epsilon50, zeta50 ! Polynomial Coef of the phase
                                                                ! discrimination line

! Input variables
      real tmp(Npoints,Nlevels)              ! temperature
      real ATB(Npoints,Ncolumns,Nlevels)     ! 3D Attenuated backscatter
      real ATBperp(Npoints,Ncolumns,Nlevels) ! 3D perpendicular attenuated backscatter
      real pplay(Npoints,Nlevels)
      real S_att,S_cld
      real undef

! Output variables
      real lidarcldtemp(Npoints,Ntemp,5)         ! 3D Temperature 1=tot,2=ice,3=liq,4=undef,5=ice/ice+liq
      real tempmod(Ntemp+1)                      ! temperature bins
      real lidarcldphase(Npoints,Nlevels,Nphase) ! 3D cloud phase fraction
      real cldlayerphase(Npoints,Ncat,Nphase)    ! low, middle, high, total cloud fractions for ice liquid and undefine phase
      real lidarcld(Npoints,Nlevels) ! 3D cloud fraction
      real cldlayer(Npoints,Ncat)    ! low, middle, high, total cloud fractions

! Local variables
!      real tmpi(Npoints,Ncolumns,Nlevels)	! temperature of ice cld
!      real tmpl(Npoints,Ncolumns,Nlevels)	! temperature of liquid cld
!      real tmpu(Npoints,Ncolumns,Nlevels)	! temperature of undef cld
! Modified by JNSC to work with CCCma GCM, version of arrays above blow stack
      real tmpi(Nlevels)	! temperature of ice cld
      real tmpl(Nlevels)	! temperature of liquid cld
      real tmpu(Nlevels)	! temperature of undef cld

      real checktemp, ATBperp_tmp ! temporary variable
      real checkcldlayerphase, checkcldlayerphase2 ! temporary variable
      real sumlidarcldtemp(Npoints,Ntemp) ! temporary variable

      real cldlayphase(Npoints,Ncolumns,Ncat,Nphase) ! subgrided low mid high phase cloud fraction
      real cldlayerphasetmp(Npoints,Ncat) ! temporary variable
      real cldlayerphasesum(Npoints,Ncat) ! temporary variable
      real lidarcldtempind(Npoints,Ntemp) ! 3D Temperature indice
      real lidarcldphasetmp(Npoints,Nlevels)  ! 3D sum of ice and liquid cloud occurences

! Local variables
      real p1
      real cldy(Npoints,Ncolumns,Nlevels)
      real srok(Npoints,Ncolumns,Nlevels)
      real cldlay(Npoints,Ncolumns,Ncat)
      real nsublay(Npoints,Ncolumns,Ncat), nsublayer(Npoints,Ncat)
      real nsub(Npoints,Nlevels)
      real x_loc(Npoints,Ncolumns)

! ---------------------------------------------------------------
! 1- initialization
! ---------------------------------------------------------------
      if ( Ncat .ne. 4 ) then
!         print *,'Error in lmd_ipsl_stats.cosp_cldfrac, Ncat must be 4'
!     1           ', not',Ncat
         CALL XIT('COSP',-28)
      endif

      lidarcld = 0.0
      nsub = 0.0
      cldlay = 0.0
      nsublay = 0.0

      ATBperp_tmp = 0.
      lidarcldphase(:,:,:) = 0.
      cldlayphase(:,:,:,:) = 0.
      cldlayerphase(:,:,:) = 0.
!      tmpi(:,:,:) = 0.
!      tmpl(:,:,:) = 0.
!      tmpu(:,:,:) = 0.
      cldlayerphasesum(:,:) = 0.
      lidarcldtemp(:,:,:) = 0.
      lidarcldtempind(:,:) = 0.
      sumlidarcldtemp(:,:) = 0.
      toplvlsat=0
      lidarcldphasetmp(:,:) = 0.

! temperature bins
      tempmod=(/-273.15,-90.,-87.,-84.,-81.,-78.,-75.,-72.,-69.,-66.,
     1          -63.,-60.,-57.,-54.,-51.,-48.,-45.,-42.,-39.,-36.,-33.,
     2          -30.,-27.,-24.,-21.,-18.,-15.,-12.,-9.,-6.,-3.,0.,3.,
     3          6.,9.,12.,15.,18.,21.,24.,200. /)

! convert C to K
      tempmod=tempmod+273.15

! Polynomial coefficient of the phase discrimination line used to separate liquid from ice
! (Cesana and Chepfer, JGR, 2013)
! ATBperp = ATB^5*alpha50 + ATB^4*beta50 + ATB^3*gamma50 + ATB^2*delta50 + ATB*epsilon50 + zeta50
      alpha50   = 9.0322e+15
      beta50    = -2.1358e+12
      gamma50   = 173.3963e06
      delta50   = -3.9514e03
      epsilon50 = 0.2559
      zeta50    = -9.4776e-07

! ---------------------------------------------------------------
! 2- Cloud detection
! ---------------------------------------------------------------

      do k = 1, Nlevels
         x_loc(:,:) = x(:,:,k)
! cloud detection at subgrid-scale:
         where ( (x_loc.gt.S_cld) .and. (x_loc .ne. undef) )
           cldy(:,:,k)=1.0
         elsewhere
           cldy(:,:,k)=0.0
         endwhere

! number of usefull sub-columns:
         where ( (x_loc .gt.S_att) .and. (x_loc .ne. undef)  )
           srok(:,:,k)=1.0
         elsewhere
           srok(:,:,k)=0.0
         endwhere

      enddo ! k

! ---------------------------------------------------------------
! 3- grid-box 3D cloud fraction and layered cloud fractions (ISCCP pressure
! categories) :
! ---------------------------------------------------------------
      lidarcld = 0.0
      nsub = 0.0
      cldlay = 0.0
      nsublay = 0.0
      do k = Nlevels, 1, -1
         do ic = 1, Ncolumns
            do ip = 1, Npoints

          ! Computation of the cloud fraction as a function of the temperature
          ! instead of height, for ice,liquid and all clouds
               if(srok(ip,ic,k).gt.0.)then
                  do itemp=1,Ntemp
                     if( (tmp(ip,k).ge.tempmod(itemp)).and.
     1                   (tmp(ip,k).lt.tempmod(itemp+1)) )then
                        lidarcldtempind(ip,itemp)=
     1                                    lidarcldtempind(ip,itemp)+1.
                     endif
                  enddo
               endif

               if(cldy(ip,ic,k).eq.1.)then
                  do itemp=1,Ntemp
                     if( (tmp(ip,k).ge.tempmod(itemp)).and.
     1                   (tmp(ip,k).lt.tempmod(itemp+1)) )then
                        lidarcldtemp(ip,itemp,1)=
     1                                     lidarcldtemp(ip,itemp,1)+1.
                     endif
                  enddo
               endif
!

               iz=1
               p1 = pplay(ip,k)
               if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high clouds
                  iz=3
               else if(p1.ge.(440.*100.) .and. p1.lt.(680.*100.)) then ! mid clouds
                  iz=2
               endif

               cldlay(ip,ic,iz) = MAX(cldlay(ip,ic,iz),cldy(ip,ic,k))
               cldlay(ip,ic,4) = MAX(cldlay(ip,ic,4),cldy(ip,ic,k))
               lidarcld(ip,k)=lidarcld(ip,k) + cldy(ip,ic,k)

               nsublay(ip,ic,iz) = MAX(nsublay(ip,ic,iz),srok(ip,ic,k))
               nsublay(ip,ic,4) = MAX(nsublay(ip,ic,4),srok(ip,ic,k))
               nsub(ip,k)=nsub(ip,k) + srok(ip,ic,k)

            enddo
         enddo
      enddo
!#endif


! -- grid-box 3D cloud fraction

      where ( nsub(:,:).gt.0.0 )
         lidarcld(:,:) = lidarcld(:,:)/nsub(:,:)
      elsewhere
         lidarcld(:,:) = undef
      endwhere

! -- layered cloud fractions

      cldlayer = 0.0
      nsublayer = 0.0

      do iz = 1, Ncat
         do ic = 1, Ncolumns

            cldlayer(:,iz)=cldlayer(:,iz) + cldlay(:,ic,iz)
            nsublayer(:,iz)=nsublayer(:,iz) + nsublay(:,ic,iz)

         enddo
      enddo
      where ( nsublayer(:,:).gt.0.0 )
         cldlayer(:,:) = cldlayer(:,:)/nsublayer(:,:)
      elsewhere
         cldlayer(:,:) = undef
      endwhere

! ---------------------------------------------------------------
! 4- grid-box 3D cloud Phase :
! ---------------------------------------------------------------
! ---------------------------------------------------------------
! 4.1 - For Cloudy pixels with 8.16km < z < 19.2km
! ---------------------------------------------------------------
      do ncol=1,Ncolumns
         do i=1,Npoints
            tmpl(:) = 0.0
            tmpi(:) = 0.0
            tmpu(:) = 0.0

            do nlev=Nlevels,18,-1 ! from 19.2km until 8.16km
               p1 = pplay(i,nlev)


! Avoid zero values
               if( (cldy(i,ncol,nlev).eq.1.) .and.
     1             (ATBperp(i,ncol,nlev).gt.0.) )then
! Computation of the ATBperp along the phase discrimination line
                  ATBperp_tmp = (ATB(i,ncol,nlev)**5)*alpha50
     1                        + (ATB(i,ncol,nlev)**4)*beta50
     2                        + (ATB(i,ncol,nlev)**3)*gamma50
     3                        + (ATB(i,ncol,nlev)**2)*delta50
     4                        + ATB(i,ncol,nlev)*epsilon50 + zeta50

!____________________________________________________________________________________________________
!
!4.1.a Ice: ATBperp above the phase discrimination line
!____________________________________________________________________________________________________
!
                  if( (ATBperp(i,ncol,nlev)-ATBperp_tmp).ge.0. )then ! Ice clouds
! ICE with temperature above 273,15°K = Liquid (false ice)
                     if(tmp(i,nlev).gt.273.15)then ! Temperature above 273,15 K
! Liquid: False ice corrected by the temperature to Liquid
                        lidarcldphase(i,nlev,2)=
     1                                      lidarcldphase(i,nlev,2)+1. ! false ice detection ==> added to Liquid
                        tmpl(nlev)=tmp(i,nlev)
                        lidarcldphase(i,nlev,5)=
     1                                      lidarcldphase(i,nlev,5)+1. ! keep the information "temperature criterium used" to classify the phase cloud
                        cldlayphase(i,ncol,4,2) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,2) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,2) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,2) = 1.
                        endif
                        cldlayphase(i,ncol,4,5) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,5) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,5) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,5) = 1.
                        endif

                     else
             ! ICE with temperature below 273,15°K
                        lidarcldphase(i,nlev,1)=lidarcldphase(i,nlev,1)
     1                                         +1.
                        tmpi(nlev)=tmp(i,nlev)
                        cldlayphase(i,ncol,4,1) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,1) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,1) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,1) = 1.
                        endif

                     endif

!____________________________________________________________________________________________________
!
! 4.1.b Liquid: ATBperp below the phase discrimination line
!____________________________________________________________________________________________________
!
                  else          ! Liquid clouds
! Liquid with temperature above 231,15°K
                     if(tmp(i,nlev).gt.231.15)then
                        lidarcldphase(i,nlev,2)=
     1                                       lidarcldphase(i,nlev,2)+1.
                        tmpl(nlev)=tmp(i,nlev)
                        cldlayphase(i,ncol,4,2) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,2) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,2) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,2) = 1.
                        endif

                     else
! Liquid with temperature below 231,15°K = Ice (false liquid)
                        tmpi(nlev)=tmp(i,nlev)
                        lidarcldphase(i,nlev,1)=
     1                                  lidarcldphase(i,nlev,1)+1. ! false liquid detection ==> added to ice
                        lidarcldphase(i,nlev,4)=
     1                                  lidarcldphase(i,nlev,4)+1. ! keep the information "temperature criterium used" to classify the phase cloud
                        cldlayphase(i,ncol,4,4) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,4) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,4) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,4) = 1.
                        endif
                        cldlayphase(i,ncol,4,1) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,1) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,1) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,1) = 1.
                        endif

                     endif

                  endif         ! end of discrimination condition
               endif            ! end of cloud condition
            enddo               ! end of altitude loop

! ---------------------------------------------------------------
! 4.2 - For Cloudy pixels with 0km < z < 8.16km
! ---------------------------------------------------------------
            toplvlsat=0
            do nlev=17,1,-1     ! from 8.16km until 0km
               p1 = pplay(i,nlev)

               if( (cldy(i,ncol,nlev).eq.1.) .and.
     1                               (ATBperp(i,ncol,nlev).gt.0.) )then
! Phase discrimination line : ATBperp = ATB^5*alpha50 + ATB^4*beta50 + ATB^3*gamma50 + ATB^2*delta50
!                                  + ATB*epsilon50 + zeta50
! Computation of the ATBperp of the phase discrimination line
                  ATBperp_tmp = (ATB(i,ncol,nlev)**5)*alpha50
     1                        + (ATB(i,ncol,nlev)**4)*beta50
     2                        + (ATB(i,ncol,nlev)**3)*gamma50
     3                        + (ATB(i,ncol,nlev)**2)*delta50
     4                        + ATB(i,ncol,nlev)*epsilon50 + zeta50
!____________________________________________________________________________________________________
!
! 4.2.a Ice: ATBperp above the phase discrimination line
!____________________________________________________________________________________________________
!
            ! ICE with temperature above 273,15°K = Liquid (false ice)
                  if( (ATBperp(i,ncol,nlev)-ATBperp_tmp).ge.0. )then ! Ice clouds
                     if(tmp(i,nlev).gt.273.15)then
                        lidarcldphase(i,nlev,2)=
     1                                    lidarcldphase(i,nlev,2)+1. ! false ice ==> liq
                        tmpl(nlev)=tmp(i,nlev)
                        lidarcldphase(i,nlev,5)=
     1                                    lidarcldphase(i,nlev,5)+1.

                        cldlayphase(i,ncol,4,2) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,2) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,2) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,2) = 1.
                        endif

                        cldlayphase(i,ncol,4,5) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,5) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,5) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,5) = 1.
                        endif

                     else
              ! ICE with temperature below 273,15°K
                        lidarcldphase(i,nlev,1)=
     1                                   lidarcldphase(i,nlev,1)+1.
                        tmpi(nlev)=tmp(i,nlev)

                        cldlayphase(i,ncol,4,1) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,1) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,1) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,1) = 1.
                        endif

                     endif

!____________________________________________________________________________________________________
!
! 4.2.b Liquid: ATBperp below the phase discrimination line
!____________________________________________________________________________________________________
!
                  else
             ! Liquid with temperature above 231,15°K
                     if(tmp(i,nlev).gt.231.15)then
                        lidarcldphase(i,nlev,2)=
     1                                      lidarcldphase(i,nlev,2)+1.
                        tmpl(nlev)=tmp(i,nlev)

                        cldlayphase(i,ncol,4,2) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,2) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,2) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,2) = 1.
                        endif

                     else
             ! Liquid with temperature below 231,15°K = Ice (false liquid)
                        tmpi(nlev)=tmp(i,nlev)
                        lidarcldphase(i,nlev,1)=
     1                                    lidarcldphase(i,nlev,1)+1. ! false liq ==> ice
                        lidarcldphase(i,nlev,4)=
     1                                    lidarcldphase(i,nlev,4)+1. ! false liq ==> ice

                        cldlayphase(i,ncol,4,4) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,4) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,4) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,4) = 1.
                        endif

                        cldlayphase(i,ncol,4,1) = 1. ! tot cloud
                        if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                           cldlayphase(i,ncol,3,1) = 1.
                        else if(p1.ge.(440.*100.) .and.
     1                                      p1.lt.(680.*100.)) then ! mid cloud
                           cldlayphase(i,ncol,2,1) = 1.
                        else    ! low cloud
                           cldlayphase(i,ncol,1,1) = 1.
                        endif

                     endif
                  endif         ! end of discrimination condition

                  toplvlsat=0

           ! Find the level of the highest cloud with SR>30
                  if(x(i,ncol,nlev).gt.S_cld_att)then ! SR > 30.
                     toplvlsat=nlev-1
                     goto 99
                  endif

               endif            ! end of cloud condition
            enddo               ! end of altitude loop

 99         continue

!____________________________________________________________________________________________________
!
! Undefined phase: For a cloud located below another cloud with SR>30
! see Cesana and Chepfer 2013 Sect.III.2
!____________________________________________________________________________________________________
!
            if(toplvlsat.ne.0)then
               do nlev=toplvlsat,1,-1
                  p1 = pplay(i,nlev)
                  if(cldy(i,ncol,nlev).eq.1.)then
                     lidarcldphase(i,nlev,3)=lidarcldphase(i,nlev,3)+1.
                     tmpu(nlev)=tmp(i,nlev)

                     cldlayphase(i,ncol,4,3) = 1. ! tot cloud
                     if ( p1.gt.0. .and. p1.lt.(440.*100.)) then ! high cloud
                        cldlayphase(i,ncol,3,3) = 1.
                     else if(p1.ge.(440.*100.) .and.
     1                                   p1.lt.(680.*100.)) then ! mid cloud
                        cldlayphase(i,ncol,2,3) = 1.
                     else       ! low cloud
                        cldlayphase(i,ncol,1,3) = 1.
                     endif

                  endif
               enddo
            endif

            toplvlsat=0

! Compute Phase 3D as a function of temperature
            do nlev=1,Nlevels
               do itemp=1,Ntemp
                  if(tmpi(nlev).gt.0.)then
                     if( (tmpi(nlev).ge.tempmod(itemp)).and.
     1                    (tmpi(nlev).lt.tempmod(itemp+1)) )then
                        lidarcldtemp(i,itemp,2)=
     1                                       lidarcldtemp(i,itemp,2)+1.
                     endif
                  elseif(tmpl(nlev).gt.0.)then
                     if( (tmpl(nlev).ge.tempmod(itemp)).and.
     1                    (tmpl(nlev).lt.tempmod(itemp+1)) )then
                        lidarcldtemp(i,itemp,3)=
     1                                        lidarcldtemp(i,itemp,3)+1.
                     endif
                  elseif(tmpu(nlev).gt.0.)then
                     if( (tmpu(nlev).ge.tempmod(itemp)).and.
     1                    (tmpu(nlev).lt.tempmod(itemp+1)) )then
                        lidarcldtemp(i,itemp,4)=
     1                                       lidarcldtemp(i,itemp,4)+1.
                     endif
                  endif
               enddo
            enddo


         enddo ! Npoints
      enddo ! Ncolumns


!____________________________________________________________________________________________________
!
! Computation of final cloud phase diagnosis
!____________________________________________________________________________________________________
!
! Compute the Ice percentage in cloud = ice/(ice+liq) as a function
! of the occurrences
      lidarcldphasetmp(:,:)=lidarcldphase(:,:,1)+lidarcldphase(:,:,2);
      WHERE (lidarcldphasetmp(:,:).gt. 0.)
         lidarcldphase(:,:,6)=lidarcldphase(:,:,1)/lidarcldphasetmp(:,:)
      ELSEWHERE
         lidarcldphase(:,:,6) = undef
      ENDWHERE

! Compute Phase 3D Cloud Fraction
      WHERE ( nsub(:,:).gt.0.0 )
         lidarcldphase(:,:,1)=lidarcldphase(:,:,1)/nsub(:,:)
         lidarcldphase(:,:,2)=lidarcldphase(:,:,2)/nsub(:,:)
         lidarcldphase(:,:,3)=lidarcldphase(:,:,3)/nsub(:,:)
         lidarcldphase(:,:,4)=lidarcldphase(:,:,4)/nsub(:,:)
         lidarcldphase(:,:,5)=lidarcldphase(:,:,5)/nsub(:,:)
      ELSEWHERE
         lidarcldphase(:,:,1) = undef
         lidarcldphase(:,:,2) = undef
         lidarcldphase(:,:,3) = undef
         lidarcldphase(:,:,4) = undef
         lidarcldphase(:,:,5) = undef
      ENDWHERE


! Compute Phase low mid high cloud fractions
      do iz = 1, Ncat
         do i=1,Nphase-3
            do ic = 1, Ncolumns
               cldlayerphase(:,iz,i)=cldlayerphase(:,iz,i)
     1                              +cldlayphase(:,ic,iz,i)
               cldlayerphasesum(:,iz)=cldlayerphasesum(:,iz)
     1                               +cldlayphase(:,ic,iz,i)
            enddo
         enddo
      enddo

      do iz = 1, Ncat
         do i=4,5
            do ic = 1, Ncolumns
               cldlayerphase(:,iz,i)=cldlayerphase(:,iz,i)
     1                              +cldlayphase(:,ic,iz,i)
            enddo
         enddo
      enddo

! Compute the Ice percentage in cloud = ice/(ice+liq)
      cldlayerphasetmp(:,:)=cldlayerphase(:,:,1)+cldlayerphase(:,:,2)
      WHERE (cldlayerphasetmp(:,:).gt. 0.)
         cldlayerphase(:,:,6)=cldlayerphase(:,:,1)/cldlayerphasetmp(:,:)
      ELSEWHERE
         cldlayerphase(:,:,6) = undef
      ENDWHERE

      do i=1,Nphase-1
         WHERE ( cldlayerphasesum(:,:).gt.0.0 )
            cldlayerphase(:,:,i) = (cldlayerphase(:,:,i)
     1                           /cldlayerphasesum(:,:)) * cldlayer(:,:)
         ENDWHERE
      enddo


      do i=1,Npoints
         do iz=1,Ncat
            checkcldlayerphase=0.
            checkcldlayerphase2=0.

            if (cldlayerphasesum(i,iz).gt.0.0 )then
               do ic=1,Nphase-3
                  checkcldlayerphase=checkcldlayerphase
     1                              +cldlayerphase(i,iz,ic)
               enddo
               checkcldlayerphase2=cldlayer(i,iz)-checkcldlayerphase
               if( (checkcldlayerphase2.gt.0.01).or.
     1             (checkcldlayerphase2.lt.-0.01) )
     2                     print *, checkcldlayerphase,cldlayer(i,iz)

            endif

         enddo
      enddo

      do i=1,Nphase-1
         WHERE ( nsublayer(:,:).eq.0.0 )
            cldlayerphase(:,:,i) = undef
         ENDWHERE
      enddo


! Moved into loops above to significantly reduce memory use
!! Compute Phase 3D as a function of temperature
!      do nlev=1,Nlevels
!         do ncol=1,Ncolumns
!            do i=1,Npoints
!               do itemp=1,Ntemp
!                  if(tmpi(i,ncol,nlev).gt.0.)then
!                     if( (tmpi(i,ncol,nlev).ge.tempmod(itemp)).and.
!     1                    (tmpi(i,ncol,nlev).lt.tempmod(itemp+1)) )then
!                        lidarcldtemp(i,itemp,2)=
!     1                                       lidarcldtemp(i,itemp,2)+1.
!                     endif
!                  elseif(tmpl(i,ncol,nlev).gt.0.)then
!                     if( (tmpl(i,ncol,nlev).ge.tempmod(itemp)).and.
!     1                    (tmpl(i,ncol,nlev).lt.tempmod(itemp+1)) )then
!                        lidarcldtemp(i,itemp,3)=
!     1                                        lidarcldtemp(i,itemp,3)+1.
!                     endif
!                  elseif(tmpu(i,ncol,nlev).gt.0.)then
!                     if( (tmpu(i,ncol,nlev).ge.tempmod(itemp)).and.
!     1                    (tmpu(i,ncol,nlev).lt.tempmod(itemp+1)) )then
!                        lidarcldtemp(i,itemp,4)=
!     1                                       lidarcldtemp(i,itemp,4)+1.
!                     endif
!                  endif
!               enddo
!            enddo
!         enddo
!      enddo

! Check temperature cloud fraction
      do i=1,Npoints
         do itemp=1,Ntemp
            checktemp=lidarcldtemp(i,itemp,2)+lidarcldtemp(i,itemp,3)
     1               +lidarcldtemp(i,itemp,4)

            if(checktemp.NE.lidarcldtemp(i,itemp,1))then
               print *, i,itemp
               print *, lidarcldtemp(i,itemp,1:4)
            endif

         enddo
      enddo

! Compute the Ice percentage in cloud = ice/(ice+liq)
!   sumlidarcldtemp=sum(lidarcldtemp(:,:,2:3),3)
      sumlidarcldtemp(:,:)=lidarcldtemp(:,:,2)+lidarcldtemp(:,:,3)

      WHERE(sumlidarcldtemp(:,:)>0.)
         lidarcldtemp(:,:,5)=lidarcldtemp(:,:,2)/sumlidarcldtemp(:,:)
      ELSEWHERE
         lidarcldtemp(:,:,5)=undef
      ENDWHERE

      do i=1,4
         WHERE(lidarcldtempind(:,:).gt.0.)
            lidarcldtemp(:,:,i) = lidarcldtemp(:,:,i)
     1                          /lidarcldtempind(:,:)
         ELSEWHERE
            lidarcldtemp(:,:,i) = undef
         ENDWHERE
      enddo

      RETURN
      END SUBROUTINE COSP_CLDFRAC
! ---------------------------------------------------------------

      END MODULE MOD_LMD_IPSL_STATS


      MODULE MOD_COSP_STATS
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      USE MOD_LLNL_STATS
      USE MOD_LMD_IPSL_STATS
      IMPLICIT NONE

      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!------------------- SUBROUTINE COSP_STATS ------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_STATS(gbx,sgx,cfg,sgradar,sglidar,vgrid,stradar,
     1                      stlidar)

   ! Input arguments
      type(cosp_gridbox),intent(in) :: gbx
      type(cosp_subgrid),intent(in) :: sgx
      type(cosp_config),intent(in)  :: cfg
      type(cosp_sgradar),intent(in) :: sgradar
      type(cosp_sglidar),intent(in) :: sglidar
      type(cosp_vgrid),intent(in)   :: vgrid
   ! Output arguments
      type(cosp_radarstats),intent(inout) :: stradar ! Summary statistics for radar
      type(cosp_lidarstats),intent(inout) :: stlidar ! Summary statistics for lidar

   ! Local variables
      integer :: Npoints        !# of grid points
      integer :: Nlevels        !# of levels
      integer :: Nhydro         !# of hydrometeors
      integer :: Ncolumns       !# of columns
      integer :: Nlr
      logical :: ok_lidar_cfad = .false.
      real,dimension(:,:,:),allocatable :: Ze_out,betatot_out,
     1                                     betamol_in,betamol_out,ph_in,
     2                                     ph_out
      real,dimension(:,:),allocatable :: ph_c,betamol_c
      real,dimension(:,:,:),allocatable ::  betaperptot_out, temp_in,
     1                                      temp_out
      real,dimension(:,:),allocatable :: temp_c


      Npoints  = gbx%Npoints
      Nlevels  = gbx%Nlevels
      Nhydro   = gbx%Nhydro
      Ncolumns = gbx%Ncolumns
      Nlr      = vgrid%Nlvgrid

      if (cfg%LcfadLidarsr532) ok_lidar_cfad=.true.

      if (vgrid%use_vgrid) then ! Statistics in a different vertical grid
         allocate(Ze_out(Npoints,Ncolumns,Nlr),
     1            betatot_out(Npoints,Ncolumns,Nlr),
     2            betamol_in(Npoints,1,Nlevels),
     3            betamol_out(Npoints,1,Nlr),
     4            betamol_c(Npoints,Nlr),
     5            ph_in(Npoints,1,Nlevels),
     6            ph_out(Npoints,1,Nlr),
     7            ph_c(Npoints,Nlr))
         Ze_out = 0.0
         betatot_out  = 0.0
!         betamol_in(:,1,:) = sglidar%beta_mol(:,:)
         betamol_out= 0.0
         betamol_c  = 0.0
         ph_in(:,1,:)  = gbx%ph(:,:)
         ph_out  = 0.0
         ph_c    = 0.0
         allocate(betaperptot_out(Npoints,Ncolumns,Nlr),
     1            temp_in(Npoints,1,Nlevels),temp_out(Npoints,1,Nlr),
     2            temp_c(Npoints,Nlr))
         betaperptot_out = 0.0
         temp_in = 0.0
         temp_out = 0.0
         temp_c = 0.0

        !++++++++++++ Radar CFAD ++++++++++++++++
         if (cfg%Lradar_sim) then
            call cosp_change_vertical_grid(Npoints,Ncolumns,Nlevels,
     1           gbx%zlev,gbx%zlev_half,sgradar%Ze_tot,Nlr,vgrid%zl,
     2           vgrid%zu,Ze_out,log_units=.true.)
            stradar%cfad_ze = cosp_cfad(Npoints,Ncolumns,Nlr,DBZE_BINS,
     1                                  Ze_out,DBZE_MIN,DBZE_MAX,
     2                                  CFAD_ZE_MIN,CFAD_ZE_WIDTH)
         endif
        !++++++++++++ Lidar CFAD ++++++++++++++++
         if (cfg%Llidar_sim) then
            betamol_in(:,1,:) = sglidar%beta_mol(:,:)
            call cosp_change_vertical_grid(Npoints,1,Nlevels,gbx%zlev,
     1       gbx%zlev_half,betamol_in,Nlr,vgrid%zl,vgrid%zu,betamol_out)

            call cosp_change_vertical_grid(Npoints,Ncolumns,Nlevels,
     1       gbx%zlev,gbx%zlev_half,sglidar%beta_tot,Nlr,vgrid%zl,
     2       vgrid%zu,betatot_out)

            temp_in(:,1,:) = gbx%T(:,:)
            call cosp_change_vertical_grid(Npoints,Ncolumns,Nlevels,
     1                  gbx%zlev,gbx%zlev_half,sglidar%betaperp_tot,
     2                        Nlr,vgrid%zl,vgrid%zu,betaperptot_out)
            call cosp_change_vertical_grid(Npoints,1,Nlevels,
     1                               gbx%zlev,gbx%zlev_half,temp_in,
     2                               Nlr,vgrid%zl,vgrid%zu,temp_out)
            temp_c(:,:) = temp_out(:,1,:)

            call cosp_change_vertical_grid(Npoints,1,Nlevels,gbx%zlev,
     1       gbx%zlev_half,ph_in,Nlr,vgrid%zl,vgrid%zu,ph_out)

            ph_c(:,:) = ph_out(:,1,:)
            betamol_c(:,:) = betamol_out(:,1,:)
            ! Stats from lidar_stat_summary
            call diag_lidar(Npoints,Ncolumns,Nlr,SR_BINS,PARASOL_NREFL,
     1                      temp_c,betatot_out,betaperptot_out,
     2                      betamol_c,sglidar%refl,gbx%land,ph_c,
     3                      LIDAR_UNDEF,ok_lidar_cfad,
     4                      stlidar%cfad_sr,stlidar%srbval,
     5                      LIDAR_NCAT,stlidar%lidarcld,
     6                      stlidar%lidarcldphase,
     7                      stlidar%cldlayer,stlidar%cldlayerphase,
     8                      stlidar%lidarcldtmp,stlidar%parasolrefl)
         endif
        !++++++++++++ Lidar-only cloud amount and lidar&radar total cloud mount ++++++++++++++++
         if (cfg%Lradar_sim.and.cfg%Llidar_sim)
     1        call cosp_lidar_only_cloud(Npoints,Ncolumns,Nlr,
     2             temp_c,betatot_out,betaperptot_out,betamol_c,Ze_out,
     3           stradar%lidar_only_freq_cloud,stradar%radar_lidar_tcc)
         deallocate(temp_out,temp_c,betaperptot_out)

        ! Deallocate arrays at coarse resolution
         deallocate(Ze_out,betatot_out,betamol_in,betamol_out,
     1                            betamol_c,ph_in,ph_out,ph_c)
      else                      ! Statistics in model levels
        !++++++++++++ Radar CFAD ++++++++++++++++
         if (cfg%Lradar_sim)
     1        stradar%cfad_ze = cosp_cfad(Npoints,Ncolumns,Nlr,
     2                                    DBZE_BINS,sgradar%Ze_tot,
     3                                    DBZE_MIN,DBZE_MAX,CFAD_ZE_MIN,
     4                                    CFAD_ZE_WIDTH)
        !++++++++++++ Lidar CFAD ++++++++++++++++
        ! Stats from lidar_stat_summary
         if (cfg%Llidar_sim)
     1        call diag_lidar(Npoints,Ncolumns,Nlr,SR_BINS,
     +                        PARASOL_NREFL,
     2                        sglidar%temp_tot,sglidar%beta_tot,
     3                        sglidar%betaperp_tot,sglidar%beta_mol,
     4                        sglidar%refl,gbx%land,gbx%ph,
     5                        LIDAR_UNDEF,ok_lidar_cfad,
     6                        stlidar%cfad_sr,stlidar%srbval,
     7                        LIDAR_NCAT,stlidar%lidarcld,
     8                        stlidar%lidarcldphase,stlidar%cldlayer,
     9                        stlidar%cldlayerphase,
     1                        stlidar%lidarcldtmp,stlidar%parasolrefl)
        !++++++++++++ Lidar-only cloud amount and lidar&radar total cloud mount ++++++++++++++++
         if (cfg%Lradar_sim.and.cfg%Llidar_sim)
     1        call cosp_lidar_only_cloud(Npoints,Ncolumns,Nlr,
     2                                   sglidar%temp_tot,
     3                                   sglidar%beta_tot,
     4                                   sglidar%betaperp_tot,
     5                                   sglidar%beta_mol,
     6                                   sgradar%Ze_tot,
     7                                   stradar%lidar_only_freq_cloud,
     8                                   stradar%radar_lidar_tcc)
      endif
   ! Replace undef
      where (stlidar%cfad_sr   == LIDAR_UNDEF)
     1                                     stlidar%cfad_sr   = R_UNDEF
      where (stlidar%lidarcld  == LIDAR_UNDEF)
     1                                     stlidar%lidarcld  = R_UNDEF
      where (stlidar%cldlayer  == LIDAR_UNDEF)
     1                                     stlidar%cldlayer  = R_UNDEF
      where (stlidar%parasolrefl == LIDAR_UNDEF)
     1                                   stlidar%parasolrefl = R_UNDEF
      where (stlidar%cldlayerphase  == LIDAR_UNDEF)
     1                                stlidar%cldlayerphase  = R_UNDEF
      where (stlidar%lidarcldphase  == LIDAR_UNDEF)
     1                                stlidar%lidarcldphase  = R_UNDEF
      where (stlidar%lidarcldtmp  == LIDAR_UNDEF)
     1                                  stlidar%lidarcldtmp  = R_UNDEF

      END SUBROUTINE COSP_STATS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!---------- SUBROUTINE COSP_CHANGE_VERTICAL_GRID ----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CHANGE_VERTICAL_GRID(Npoints,Ncolumns,Nlevels,
     1   zfull,zhalf,y,Nglevels,newgrid_bot,newgrid_top,r,log_units)
      implicit none
! Input arguments
      integer,intent(in) :: Npoints !# of grid points
      integer,intent(in) :: Nlevels !# of levels
      integer,intent(in) :: Ncolumns !# of columns
      real,dimension(Npoints,Nlevels),intent(in) :: zfull ! Height at model levels [m] (Bottom of model layer)
      real,dimension(Npoints,Nlevels),intent(in) :: zhalf ! Height at half model levels [m] (Bottom of model layer)
      real,dimension(Npoints,Ncolumns,Nlevels),intent(in) :: y ! Variable to be changed to a different grid
      integer,intent(in) :: Nglevels !# levels in the new grid
      real,dimension(Nglevels),intent(in) :: newgrid_bot ! Lower boundary of new levels  [m]
      real,dimension(Nglevels),intent(in) :: newgrid_top ! Upper boundary of new levels  [m]
      logical,optional,intent(in) :: log_units ! log units, need to convert to linear units
   ! Output
      real,dimension(Npoints,Ncolumns,Nglevels),intent(out) :: r ! Variable on new grid

   ! Local variables
      integer :: i,j,k
      logical :: lunits
      integer :: l
      real :: w                 ! Weight
      real :: dbb, dtb, dbt, dtt ! Distances between edges of both grids
      integer :: Nw             ! Number of weights
      real :: wt                ! Sum of weights
      real,dimension(Nlevels) :: oldgrid_bot,oldgrid_top ! Lower and upper boundaries of model grid
      real :: yp                ! Local copy of y at a particular point.
                                ! This allows for change of units.

      lunits=.false.
      if (present(log_units)) lunits=log_units

      r = 0.0

      do i=1,Npoints
   ! Calculate tops and bottoms of new and old grids
         oldgrid_bot = zhalf(i,:)
         oldgrid_top(1:Nlevels-1) = oldgrid_bot(2:Nlevels)
         oldgrid_top(Nlevels) = zfull(i,Nlevels) +  zfull(i,Nlevels)
     1                        - zhalf(i,Nlevels) ! Top level symmetric
         l = 0                  ! Index of level in the old grid
   ! Loop over levels in the new grid
         do k = 1,Nglevels
            Nw = 0              ! Number of weigths
            wt = 0.0            ! Sum of weights
       ! Loop over levels in the old grid and accumulate total for weighted average
            do
               l = l + 1
               w = 0.0          ! Initialise weight to 0
         ! Distances between edges of both grids
               dbb = oldgrid_bot(l) - newgrid_bot(k)
               dtb = oldgrid_top(l) - newgrid_bot(k)
               dbt = oldgrid_bot(l) - newgrid_top(k)
               dtt = oldgrid_top(l) - newgrid_top(k)
               if (dbt >= 0.0) exit ! Do next level in the new grid
               if (dtb > 0.0) then
                  if (dbb <= 0.0) then
                     if (dtt <= 0) then
                        w = dtb
                     else
                        w = newgrid_top(k) - newgrid_bot(k)
                     endif
                  else
                     if (dtt <= 0) then
                        w = oldgrid_top(l) - oldgrid_bot(l)
                     else
                        w = -dbt
                     endif
                  endif
           ! If layers overlap (w/=0), then accumulate
                  if (w /= 0.0) then
                     Nw = Nw + 1
                     wt = wt + w
                     do j=1,Ncolumns
                        if (lunits) then
                           if (y(i,j,l) /= R_UNDEF) then
                              yp = 10.0**(y(i,j,l)/10.0)
                           else
                              yp = 0.0
                           endif
                        else
                           yp = y(i,j,l)
                        endif
                        r(i,j,k) = r(i,j,k) + w*yp
                     enddo
                  endif
               endif
            enddo
            l = l - 2
            if (l < 1) l = 0
       ! Calculate average in new grid
            if (Nw > 0) then
               do j=1,Ncolumns
                  r(i,j,k) = r(i,j,k)/wt
               enddo
            endif
         enddo
      enddo

   ! Set points under surface to R_UNDEF, and change to dBZ if necessary
      do k=1,Nglevels
         do j=1,Ncolumns
            do i=1,Npoints
               if (newgrid_top(k) > zhalf(i,1)) then ! Level above model bottom level
                  if (lunits) then
                     if (r(i,j,k) <= 0.0) then
                        r(i,j,k) = R_UNDEF
                     else
                        r(i,j,k) = 10.0*log10(r(i,j,k))
                     endif
                  endif
               else             ! Level below surface
                  r(i,j,k) = R_GROUND
               endif
            enddo
         enddo
      enddo

      END SUBROUTINE COSP_CHANGE_VERTICAL_GRID

      END MODULE MOD_COSP_STATS


      SUBROUTINE ICARUS(
     &     debug,
     &     debugcol,
     &     npoints,
     &     sunlit,
     &     nlev,
     &     ncol,
     &     pfull,
     &     phalf,
     &     qv,
     &     cc,
     &     conv,
     &     dtau_s_in,
     &     dtau_c_in,
     &     top_height,
     &     top_height_direction,
     &     overlap,
     &     frac_out,
     &     skt,
     &     emsfc_lw,
     &     at,
     &     dem_s_in,
     &     dem_c_in,
     &     fq_isccp,
     &     totalcldarea,
     &     meanptop,
     &     meantaucld,
     &     meanalbedocld,
     &     meantb,
     &     meantbclr,
     &     boxtau,
     &     boxptop,
     &     boxttop,
     &     boxitop
     &)

!$Id: icarus.f,v 4.0 2009/02/12 13:59:20 hadmw Exp $

! *****************************COPYRIGHT****************************
! (c) 2009, Lawrence Livermore National Security Limited Liability
! Corporation.
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the
! following conditions are met:
!
!     * Redistributions of source code must retain the above
!       copyright  notice, this list of conditions and the following
!       disclaimer.
!     * Redistributions in binary form must reproduce the above
!       copyright notice, this list of conditions and the following
!       disclaimer in the documentation and/or other materials
!       provided with the distribution.
!     * Neither the name of the Lawrence Livermore National Security
!       Limited Liability Corporation nor the names of its
!       contributors may be used to endorse or promote products
!       derived from this software without specific prior written
!       permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
! A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
! OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
! SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
! LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
! DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
! THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!
! *****************************COPYRIGHT*******************************
! *****************************COPYRIGHT*******************************
! *****************************COPYRIGHT*******************************

      implicit none

!     NOTE:   the maximum number of levels and columns is set by
!             the following parameter statement

      INTEGER ncolprint

!     -----
!     Input
!     -----

      INTEGER npoints       !  number of model points in the horizontal
      INTEGER nlev          !  number of model levels in column
      INTEGER ncol          !  number of subcolumns

      INTEGER sunlit(npoints) !  1 for day points, 0 for night time

      REAL pfull(npoints,nlev)
                       !  pressure of full model levels (Pascals)
                  !  pfull(npoints,1) is top level of model
                  !  pfull(npoints,nlev) is bot of model

      REAL phalf(npoints,nlev+1)
                  !  pressure of half model levels (Pascals)
                  !  phalf(npoints,1) is top of model
                  !  phalf(npoints,nlev+1) is the surface pressure

      REAL qv(npoints,nlev)
                  !  water vapor specific humidity (kg vapor/ kg air)
                  !         on full model levels

      REAL cc(npoints,nlev)
                  !  input cloud cover in each model level (fraction)
                  !  NOTE:  This is the HORIZONTAL area of each
                  !         grid box covered by clouds

      REAL conv(npoints,nlev)
                  !  input convective cloud cover in each model
                  !   level (fraction)
                  !  NOTE:  This is the HORIZONTAL area of each
                  !         grid box covered by convective clouds

      REAL dtau_s(npoints,nlev)
                  !  mean 0.67 micron optical depth of stratiform
                !  clouds in each model level and subcolumn
                  !  NOTE:  this the cloud optical depth of only the
                  !  cloudy part of the grid box, it is not weighted
                  !  with the 0 cloud optical depth of the clear
                  !         part of the grid box

      REAL dtau_c(npoints,nlev)
                  !  mean 0.67 micron optical depth of convective
                !  clouds in each
                  !  model level.  Same note applies as in dtau_s.

      INTEGER overlap                   !  overlap type
                              !  1=max
                              !  2=rand
                              !  3=max/rand

      INTEGER top_height                !  1 = adjust top height using both a computed
                                        !  infrared brightness temperature and the visible
                              !  optical depth to adjust cloud top pressure. Note
                              !  that this calculation is most appropriate to compare
                              !  to ISCCP data during sunlit hours.
                                        !  2 = do not adjust top height, that is cloud top
                                        !  pressure is the actual cloud top pressure
                                        !  in the model
                              !  3 = adjust top height using only the computed
                              !  infrared brightness temperature. Note that this
                              !  calculation is most appropriate to compare to ISCCP
                              !  IR only algortihm (i.e. you can compare to nighttime
                              !  ISCCP data with this option)

      INTEGER top_height_direction ! direction for finding atmosphere pressure level
                                 ! with interpolated temperature equal to the radiance
				 ! determined cloud-top temperature
				 !
				 ! 1 = find the *lowest* altitude (highest pressure) level
				 ! with interpolated temperature equal to the radiance
				 ! determined cloud-top temperature
				 !
				 ! 2 = find the *highest* altitude (lowest pressure) level
				 ! with interpolated temperature equal to the radiance
				 ! determined cloud-top temperature
				 !
				 ! ONLY APPLICABLE IF top_height EQUALS 1 or 3
				 !				 !
				 ! 1 = old setting: matches all versions of
				 ! ISCCP simulator with versions numbers 3.5.1 and lower
				 !
				 ! 2 = default setting: for version numbers 4.0 and higher
!
!     The following input variables are used only if top_height = 1 or top_height = 3
!
      REAL skt(npoints)                 !  skin Temperature (K)
! JNSC
      REAL emsfc_lw(npoints)                  !  10.5 micron emissivity of surface (fraction)
      REAL at(npoints,nlev)                   !  temperature in each model level (K)
      REAL dem_s(npoints,nlev)                !  10.5 micron longwave emissivity of stratiform
                              !  clouds in each
                                        !  model level.  Same note applies as in dtau_s.
      REAL dem_c(npoints,nlev)                  !  10.5 micron longwave emissivity of convective
                              !  clouds in each
                                        !  model level.  Same note applies as in dtau_s.

      REAL frac_out(npoints,ncol,nlev) ! boxes gridbox divided up into
                              ! Equivalent of BOX in original version, but
                              ! indexed by column then row, rather than
                              ! by row then column


! JNSC
      REAL dem_s_in(npoints,ncol,nlev)
      REAL dem_c_in(npoints,ncol,nlev)
      REAL dtau_s_in(npoints,ncol,nlev)
      REAL dtau_c_in(npoints,ncol,nlev)

!     ------
!     Output
!     ------

      REAL fq_isccp(npoints,7,7)        !  the fraction of the model grid box covered by
                                        !  each of the 49 ISCCP D level cloud types

      REAL totalcldarea(npoints)        !  the fraction of model grid box columns
                                        !  with cloud somewhere in them.  NOTE: This diagnostic
					! does not count model clouds with tau < isccp_taumin
                              ! Thus this diagnostic does not equal the sum over all entries of fq_isccp.
			      ! However, this diagnostic does equal the sum over entries of fq_isccp with
			      ! itau = 2:7 (omitting itau = 1)


      ! The following three means are averages only over the cloudy areas with tau > isccp_taumin.
      ! If no clouds with tau > isccp_taumin are in grid box all three quantities should equal zero.

      REAL meanptop(npoints)            !  mean cloud top pressure (mb) - linear averaging
                                        !  in cloud top pressure.

      REAL meantaucld(npoints)          !  mean optical thickness
                                        !  linear averaging in albedo performed.

      real meanalbedocld(npoints)        ! mean cloud albedo
                                        ! linear averaging in albedo performed

      real meantb(npoints)              ! mean all-sky 10.5 micron brightness temperature

      real meantbclr(npoints)           ! mean clear-sky 10.5 micron brightness temperature

      REAL boxtau(npoints,ncol)         !  optical thickness in each column

      REAL boxptop(npoints,ncol)        !  cloud top pressure (mb) in each column

! JNSC
      REAL boxttop(npoints,ncol)        !  cloud top temperature (K) in each column
      INTEGER boxitop(npoints,ncol)     !  cloud top layer number in each column

!
!     ------
!     Working variables added when program updated to mimic Mark Webb's PV-Wave code
!     ------

      REAL dem(npoints,ncol),bb(npoints)     !  working variables for 10.5 micron longwave
                              !  emissivity in part of
                              !  gridbox under consideration

      REAL ptrop(npoints)
      REAL attrop(npoints)
      REAL attropmin (npoints)
      REAL atmax(npoints)
      REAL atmin(npoints)
      REAL btcmin(npoints)
      REAL transmax(npoints)

      INTEGER i,j,ilev,ibox,itrop(npoints)
      INTEGER ipres(npoints)
      INTEGER itau(npoints),ilev2
      INTEGER acc(nlev,ncol)
      INTEGER match(npoints,nlev-1)
      INTEGER nmatch(npoints)
      INTEGER levmatch(npoints,ncol)

      !variables needed for water vapor continuum absorption
      real fluxtop_clrsky(npoints),trans_layers_above_clrsky(npoints)
      real taumin(npoints)
      real dem_wv(npoints,nlev), wtmair, wtmh20, Navo, grav, pstd, t0
      real press(npoints), dpress(npoints), atmden(npoints)
      real rvh20(npoints), wk(npoints), rhoave(npoints)
      real rh20s(npoints), rfrgn(npoints)
      real tmpexp(npoints),tauwv(npoints)

      character*1 cchar(6),cchar_realtops(6)
      integer icycle
      REAL tau(npoints,ncol)
      LOGICAL box_cloudy(npoints,ncol)
      REAL tb(npoints,ncol)
      REAL ptop(npoints,ncol)
      REAL emcld(npoints,ncol)
      REAL fluxtop(npoints,ncol)
      REAL trans_layers_above(npoints,ncol)
      real isccp_taumin,fluxtopinit(npoints),tauir(npoints)
      REAL albedocld(npoints,ncol)
      real boxarea
      integer debug       ! set to non-zero value to print out inputs
                    ! with step debug
      integer debugcol    ! set to non-zero value to print out column
                    ! decomposition with step debugcol
      integer rangevec(npoints),rangeerror

      integer index1(npoints),num1,jj,k1,k2
      real rec2p13,tauchk,logp,logp1,logp2,atd
      real output_missing_value

      character*10 ftn09

      DATA isccp_taumin / 0.3 /
!      DATA output_missing_value / -1.E+30 /
      DATA output_missing_value / -999.0 /
      DATA cchar / ' ','-','1','+','I','+'/
      DATA cchar_realtops / ' ',' ','1','1','I','I'/

!     ------ End duplicate definitions common to wrapper routine

      tauchk = -1.*log(0.9999999)
      rec2p13=1./2.13

      ncolprint=0


      if ( debug.ne.0 ) then
          j=1
          write(6,'(a10)') 'j='
          write(6,'(8I10)') j
          write(6,'(a10)') 'debug='
          write(6,'(8I10)') debug
          write(6,'(a10)') 'debugcol='
          write(6,'(8I10)') debugcol
          write(6,'(a10)') 'npoints='
          write(6,'(8I10)') npoints
          write(6,'(a10)') 'nlev='
          write(6,'(8I10)') nlev
          write(6,'(a10)') 'ncol='
          write(6,'(8I10)') ncol
          write(6,'(a11)') 'top_height='
          write(6,'(8I10)') top_height
	  write(6,'(a21)') 'top_height_direction='
          write(6,'(8I10)') top_height_direction
          write(6,'(a10)') 'overlap='
          write(6,'(8I10)') overlap
          write(6,'(a10)') 'emsfc_lw='
          write(6,'(8f10.2)') emsfc_lw(j)
        do j=1,npoints,debug
          write(6,'(a10)') 'j='
          write(6,'(8I10)') j
          write(6,'(a10)') 'sunlit='
          write(6,'(8I10)') sunlit(j)
          write(6,'(a10)') 'pfull='
          write(6,'(8f10.2)') (pfull(j,i),i=1,nlev)
          write(6,'(a10)') 'phalf='
          write(6,'(8f10.2)') (phalf(j,i),i=1,nlev+1)
          write(6,'(a10)') 'qv='
          write(6,'(8f10.3)') (qv(j,i),i=1,nlev)
          write(6,'(a10)') 'cc='
          write(6,'(8f10.3)') (cc(j,i),i=1,nlev)
          write(6,'(a10)') 'conv='
          write(6,'(8f10.2)') (conv(j,i),i=1,nlev)
          write(6,'(a10)') 'dtau_s='
          write(6,'(8g12.5)') (dtau_s(j,i),i=1,nlev)
          write(6,'(a10)') 'dtau_c='
          write(6,'(8f10.2)') (dtau_c(j,i),i=1,nlev)
          write(6,'(a10)') 'skt='
          write(6,'(8f10.2)') skt(j)
          write(6,'(a10)') 'at='
          write(6,'(8f10.2)') (at(j,i),i=1,nlev)
          write(6,'(a10)') 'dem_s='
          write(6,'(8f10.3)') (dem_s(j,i),i=1,nlev)
          write(6,'(a10)') 'dem_c='
          write(6,'(8f10.3)') (dem_c(j,i),i=1,nlev)
        enddo
      endif

!     ---------------------------------------------------!

      if (ncolprint.ne.0) then
      do j=1,npoints,1000
        write(6,'(a10)') 'j='
        write(6,'(8I10)') j
      enddo
      endif

      if (top_height .eq. 1 .or. top_height .eq. 3) then

      do j=1,npoints
          ptrop(j)=5000.
          atmin(j) = 400.
          attropmin(j) = 400.
          atmax(j) = 0.
          attrop(j) = 120.
          itrop(j) = 1
      enddo

      do 12 ilev=1,nlev
        do j=1,npoints
         if (pfull(j,ilev) .lt. 40000. .and.
     &          pfull(j,ilev) .gt.  5000. .and.
     &          at(j,ilev) .lt. attropmin(j)) then
                ptrop(j) = pfull(j,ilev)
                attropmin(j) = at(j,ilev)
                attrop(j) = attropmin(j)
                itrop(j)=ilev
           end if
! JNSC Moved to loop below
!           if (at(j,ilev) .gt. atmax(j)) atmax(j)=at(j,ilev)
!           if (at(j,ilev) .lt. atmin(j)) atmin(j)=at(j,ilev)
        enddo
12    continue

! JNSC Found a special case for which the cloud top pressure will be
! JNSC undefined since the brightness temperature does not fit any
! JNSC of the conditionals
! JNSC Confine the computation of atmax and atmin between the tropopause
! JNSC and the surface
      do ilev=1,nlev
         do j=1,npoints
            if ((at(j,ilev) .gt. atmax(j)) .and. (ilev .ge. itrop(j)))
     1                                               atmax(j)=at(j,ilev)
            if ((at(j,ilev) .lt. atmin(j)) .and. (ilev .ge. itrop(j)))
     1                                               atmin(j)=at(j,ilev)
         end do ! j
      end do ! ilev

      end if


      if (top_height .eq. 1 .or. top_height .eq. 3) then
          do j=1,npoints
              meantb(j) = 0.
	      meantbclr(j) = 0.
          end do
      else
          do j=1,npoints
              meantb(j) = output_missing_value
       	      meantbclr(j) = output_missing_value
          end do
      end if

!     -----------------------------------------------------!

!     ---------------------------------------------------!

      do ilev=1,nlev
        do j=1,npoints

          rangevec(j)=0

          if (cc(j,ilev) .lt. 0. .or. cc(j,ilev) .gt. 1.) then
!           error = cloud fraction less than zero
!           error = cloud fraction greater than 1
            rangevec(j)=rangevec(j)+1
          endif

          if (conv(j,ilev) .lt. 0. .or. conv(j,ilev) .gt. 1.) then
!           ' error = convective cloud fraction less than zero'
!           ' error = convective cloud fraction greater than 1'
            rangevec(j)=rangevec(j)+2
          endif

!          if (dtau_s(j,ilev) .lt. 0.) then
!           ' error = stratiform cloud opt. depth less than zero'
!            rangevec(j)=rangevec(j)+4
!          endif

!          if (dtau_c(j,ilev) .lt. 0.) then
!           ' error = convective cloud opt. depth less than zero'
!            rangevec(j)=rangevec(j)+8
!          endif

!          if (dem_s(j,ilev) .lt. 0. .or. dem_s(j,ilev) .gt. 1.) then
!             ' error = stratiform cloud emissivity less than zero'
!             ' error = stratiform cloud emissivity greater than 1'
!            rangevec(j)=rangevec(j)+16
!          endif

!          if (dem_c(j,ilev) .lt. 0. .or. dem_c(j,ilev) .gt. 1.) then
!             ' error = convective cloud emissivity less than zero'
!             ' error = convective cloud emissivity greater than 1'
!              rangevec(j)=rangevec(j)+32
!          endif
        enddo

        rangeerror=0
        do j=1,npoints
            rangeerror=rangeerror+rangevec(j)
        enddo

        if (rangeerror.ne.0) then
!              write (6,*) 'Input variable out of range'
!              write (6,*) 'rangevec:'
!              write (6,*) rangevec
!              call flush(6)
!              STOP
              CALL XIT('COSP', -11)
        endif
      enddo

!
!     ---------------------------------------------------!


!
!     ---------------------------------------------------!
!     COMPUTE CLOUD OPTICAL DEPTH FOR EACH COLUMN and
!     put into vector tau

      !initialize tau and albedocld to zero
      do 15 ibox=1,ncol
        do j=1,npoints
            tau(j,ibox)=0.
          albedocld(j,ibox)=0.
          boxtau(j,ibox)=output_missing_value
          boxptop(j,ibox)=output_missing_value
          boxttop(j,ibox)=output_missing_value
          boxitop(j,ibox)=output_missing_value
          box_cloudy(j,ibox)=.false.
        enddo
15    continue

! JNSC
      !compute total cloud optical depth for each column
      do ilev=1,nlev
            !increment tau for each of the boxes
            do ibox=1,ncol
              do j=1,npoints
                 if (frac_out(j,ibox,ilev).eq.1) then
                        tau(j,ibox)=tau(j,ibox)
     &                     + dtau_s_in(j,ibox,ilev)
                 endif
                 if (frac_out(j,ibox,ilev).eq.2) then
                        tau(j,ibox)=tau(j,ibox)
     &                     + dtau_c_in(j,ibox,ilev)
                 end if
              enddo
            enddo ! ibox
      enddo ! ilev
          if (ncolprint.ne.0) then

              do j=1,npoints ,1000
                write(6,'(a10)') 'j='
                write(6,'(8I10)') j
                write(6,'(i2,1X,8(f7.2,1X))')
     &          ilev,
     &          (tau(j,ibox),ibox=1,ncolprint)
              enddo
          endif
!
!     ---------------------------------------------------!



!
!     ---------------------------------------------------!
!     COMPUTE INFRARED BRIGHTNESS TEMPERUATRES
!     AND CLOUD TOP TEMPERATURE SATELLITE SHOULD SEE
!
!     again this is only done if top_height = 1 or 3
!
!     fluxtop is the 10.5 micron radiance at the top of the
!              atmosphere
!     trans_layers_above is the total transmissivity in the layers
!             above the current layer
!     fluxtop_clrsky(j) and trans_layers_above_clrsky(j) are the clear
!             sky versions of these quantities.

      if (top_height .eq. 1 .or. top_height .eq. 3) then


        !----------------------------------------------------------------------
        !
        !             DO CLEAR SKY RADIANCE CALCULATION FIRST
        !
        !compute water vapor continuum emissivity
        !this treatment follows Schwarkzopf and Ramasamy
        !JGR 1999,vol 104, pages 9467-9499.
        !the emissivity is calculated at a wavenumber of 955 cm-1,
        !or 10.47 microns
        wtmair = 28.9644
        wtmh20 = 18.01534
        Navo = 6.023E+23
        grav = 9.806650E+02
        pstd = 1.013250E+06
        t0 = 296.
        if (ncolprint .ne. 0)
     &         write(6,*)  'ilev   pw (kg/m2)   tauwv(j)      dem_wv'
        do 125 ilev=1,nlev
          do j=1,npoints
               !press and dpress are dyne/cm2 = Pascals *10
               press(j) = pfull(j,ilev)*10.
               dpress(j) = (phalf(j,ilev+1)-phalf(j,ilev))*10
               !atmden = g/cm2 = kg/m2 / 10
               atmden(j) = dpress(j)/grav
               rvh20(j) = qv(j,ilev)*wtmair/wtmh20
               wk(j) = rvh20(j)*Navo*atmden(j)/wtmair
               rhoave(j) = (press(j)/pstd)*(t0/at(j,ilev))
               rh20s(j) = rvh20(j)*rhoave(j)
               rfrgn(j) = rhoave(j)-rh20s(j)
               tmpexp(j) = exp(-0.02*(at(j,ilev)-t0))
               tauwv(j) = wk(j)*1.e-20*(
     &           (0.0224697*rh20s(j)*tmpexp(j)) +
     &                (3.41817e-7*rfrgn(j)) )*0.98
               dem_wv(j,ilev) = 1. - exp( -1. * tauwv(j))
          enddo
               if (ncolprint .ne. 0) then
               do j=1,npoints ,1000
               write(6,'(a10)') 'j='
               write(6,'(8I10)') j
               write(6,'(i2,1X,3(f8.3,3X))') ilev,
     &           qv(j,ilev)*(phalf(j,ilev+1)-phalf(j,ilev))/(grav/100.),
     &           tauwv(j),dem_wv(j,ilev)
               enddo
             endif
125     continue

        !initialize variables
        do j=1,npoints
          fluxtop_clrsky(j) = 0.
          trans_layers_above_clrsky(j)=1.
        enddo

        do ilev=1,nlev
          do j=1,npoints

            ! Black body emission at temperature of the layer

              bb(j)=1 / ( exp(1307.27/at(j,ilev)) - 1. )
              !bb(j)= 5.67e-8*at(j,ilev)**4

              ! increase TOA flux by flux emitted from layer
              ! times total transmittance in layers above

                fluxtop_clrsky(j) = fluxtop_clrsky(j)
     &            + dem_wv(j,ilev)*bb(j)*trans_layers_above_clrsky(j)

                ! update trans_layers_above with transmissivity
              ! from this layer for next time around loop

                trans_layers_above_clrsky(j)=
     &            trans_layers_above_clrsky(j)*(1.-dem_wv(j,ilev))


          enddo
            if (ncolprint.ne.0) then
             do j=1,npoints ,1000
              write(6,'(a10)') 'j='
              write(6,'(8I10)') j
              write (6,'(a)') 'ilev:'
              write (6,'(I2)') ilev

              write (6,'(a)')
     &        'emiss_layer,100.*bb(j),100.*f,total_trans:'
              write (6,'(4(f7.2,1X))') dem_wv(j,ilev),100.*bb(j),
     &             100.*fluxtop_clrsky(j),trans_layers_above_clrsky(j)
             enddo
            endif

        enddo   !loop over level

        do j=1,npoints
          !add in surface emission
          bb(j)=1/( exp(1307.27/skt(j)) - 1. )
          !bb(j)=5.67e-8*skt(j)**4

          fluxtop_clrsky(j) = fluxtop_clrsky(j) + emsfc_lw(j) * bb(j)
     &     * trans_layers_above_clrsky(j)

          !clear sky brightness temperature
          meantbclr(j) = 1307.27/(log(1.+(1./fluxtop_clrsky(j))))

        enddo

        if (ncolprint.ne.0) then
        do j=1,npoints ,1000
          write(6,'(a10)') 'j='
          write(6,'(8I10)') j
          write (6,'(a)') 'id:'
          write (6,'(a)') 'surface'

          write (6,'(a)') 'emsfc,100.*bb(j),100.*f,total_trans:'
          write (6,'(5(f7.2,1X))') emsfc_lw(j),100.*bb(j),
     &      100.*fluxtop_clrsky(j),
     &       trans_layers_above_clrsky(j), meantbclr(j)
        enddo
      endif


        !
        !           END OF CLEAR SKY CALCULATION
        !
        !----------------------------------------------------------------



        if (ncolprint.ne.0) then

        do j=1,npoints ,1000
            write(6,'(a10)') 'j='
            write(6,'(8I10)') j
            write (6,'(a)') 'ts:'
            write (6,'(8f7.2)') (skt(j),ibox=1,ncolprint)

            write (6,'(a)') 'ta_rev:'
            write (6,'(8f7.2)')
     &       ((at(j,ilev2),ibox=1,ncolprint),ilev2=1,nlev)

        enddo
        endif
        !loop over columns
        do ibox=1,ncol
          do j=1,npoints
            fluxtop(j,ibox)=0.
            trans_layers_above(j,ibox)=1.
          enddo
        enddo

! JNSC
        do ilev=1,nlev
              do j=1,npoints
                ! Black body emission at temperature of the layer

              bb(j)=1 / ( exp(1307.27/at(j,ilev)) - 1. )
              !bb(j)= 5.67e-8*at(j,ilev)**4
              enddo

            do ibox=1,ncol
              do j=1,npoints

              ! emissivity for point in this layer
                if (frac_out(j,ibox,ilev).eq.1) then
                dem(j,ibox)= 1. -
     &          ( (1. - dem_wv(j,ilev)) * (1. -  dem_s_in(j,ibox,ilev)))
                else if (frac_out(j,ibox,ilev).eq.2) then
                dem(j,ibox)= 1. -
     &          ( (1. - dem_wv(j,ilev)) * (1. -  dem_c_in(j,ibox,ilev)))
                else
                dem(j,ibox)=  dem_wv(j,ilev)
                end if


                ! increase TOA flux by flux emitted from layer
              ! times total transmittance in layers above

                fluxtop(j,ibox) = fluxtop(j,ibox)
     &            + dem(j,ibox) * bb(j)
     &            * trans_layers_above(j,ibox)

                ! update trans_layers_above with transmissivity
              ! from this layer for next time around loop

                trans_layers_above(j,ibox)=
     &            trans_layers_above(j,ibox)*(1.-dem(j,ibox))

              enddo ! j
            enddo ! ibox

            if (ncolprint.ne.0) then
              do j=1,npoints,1000
              write (6,'(a)') 'ilev:'
              write (6,'(I2)') ilev

              write(6,'(a10)') 'j='
              write(6,'(8I10)') j
              write (6,'(a)') 'emiss_layer:'
              write (6,'(8f7.2)') (dem(j,ibox),ibox=1,ncolprint)

              write (6,'(a)') '100.*bb(j):'
              write (6,'(8f7.2)') (100.*bb(j),ibox=1,ncolprint)

              write (6,'(a)') '100.*f:'
              write (6,'(8f7.2)')
     &         (100.*fluxtop(j,ibox),ibox=1,ncolprint)

              write (6,'(a)') 'total_trans:'
              write (6,'(8f7.2)')
     &          (trans_layers_above(j,ibox),ibox=1,ncolprint)
            enddo
          endif

        enddo ! ilev


          do j=1,npoints
            !add in surface emission
            bb(j)=1/( exp(1307.27/skt(j)) - 1. )
            !bb(j)=5.67e-8*skt(j)**4
          end do

        do ibox=1,ncol
          do j=1,npoints

            !add in surface emission

            fluxtop(j,ibox) = fluxtop(j,ibox)
     &         + emsfc_lw(j) * bb(j)
     &         * trans_layers_above(j,ibox)

          end do
        end do

        !calculate mean infrared brightness temperature
        do ibox=1,ncol
          do j=1,npoints
            meantb(j) = meantb(j)+1307.27/(log(1.+(1./fluxtop(j,ibox))))
	  end do
        end do
	  do j=1, npoints
	    meantb(j) = meantb(j) / real(ncol)
	  end do

        if (ncolprint.ne.0) then

          do j=1,npoints ,1000
          write(6,'(a10)') 'j='
          write(6,'(8I10)') j
          write (6,'(a)') 'id:'
          write (6,'(a)') 'surface'

          write (6,'(a)') 'emiss_layer:'
          write (6,'(8f7.2)') (dem(1,ibox),ibox=1,ncolprint)

          write (6,'(a)') '100.*bb(j):'
          write (6,'(8f7.2)') (100.*bb(j),ibox=1,ncolprint)

          write (6,'(a)') '100.*f:'
          write (6,'(8f7.2)') (100.*fluxtop(j,ibox),ibox=1,ncolprint)

	  write (6,'(a)') 'meantb(j):'
          write (6,'(8f7.2)') (meantb(j),ibox=1,ncolprint)

          end do
      endif

        !now that you have the top of atmosphere radiance account
        !for ISCCP procedures to determine cloud top temperature

        !account for partially transmitting cloud recompute flux
        !ISCCP would see assuming a single layer cloud
        !note choice here of 2.13, as it is primarily ice
        !clouds which have partial emissivity and need the
        !adjustment performed in this section
        !
      !If it turns out that the cloud brightness temperature
      !is greater than 260K, then the liquid cloud conversion
        !factor of 2.56 is used.
      !
        !Note that this is discussed on pages 85-87 of
        !the ISCCP D level documentation (Rossow et al. 1996)

          do j=1,npoints
! JNSC
! It is possible, although very rarely, to have fluxtop_clrsky(j)=btcmin(j)
! Add check to handle this case by taking a 4K cooler than attrop temperature
! to compute btcmin

            !compute minimum brightness temperature and optical depth
            btcmin(j) = 1. /  ( exp(1307.27/(attrop(j)-5.)) - 1. )

            IF (fluxtop_clrsky(j) .EQ. btcmin(j)) THEN
               btcmin(j) = 1. /  ( exp(1307.27/(attrop(j)-4.)) - 1. )
            END IF

          enddo

        do ibox=1,ncol
          do j=1,npoints

             transmax(j) = (fluxtop(j,ibox)-btcmin(j))
     &                  / (fluxtop_clrsky(j)-btcmin(j))

          !note that the initial setting of tauir(j) is needed so that
          !tauir(j) has a realistic value should the next if block be
          !bypassed
            tauir(j) = tau(j,ibox) * rec2p13
            taumin(j) = -1. * log(max(min(transmax(j),0.9999999),0.001))

          enddo

          if (top_height .eq. 1) then
            do j=1,npoints
              if (transmax(j) .gt. 0.001 .and.
     &          transmax(j) .le. 0.9999999) then
                fluxtopinit(j) = fluxtop(j,ibox)
              tauir(j) = tau(j,ibox) *rec2p13
              endif
            enddo
            do icycle=1,2
              do j=1,npoints
                if (tau(j,ibox) .gt. (tauchk            )) then
                if (transmax(j) .gt. 0.001 .and.
     &            transmax(j) .le. 0.9999999) then
                  emcld(j,ibox) = 1. - exp(-1. * tauir(j)  )
                  fluxtop(j,ibox) = fluxtopinit(j) -
     &              ((1.-emcld(j,ibox))*fluxtop_clrsky(j))
                  fluxtop(j,ibox)=max(1.E-06,
     &              (fluxtop(j,ibox)/emcld(j,ibox)))
                  tb(j,ibox)= 1307.27
     &              / (log(1. + (1./fluxtop(j,ibox))))
                  if (tb(j,ibox) .gt. 260.) then
                  tauir(j) = tau(j,ibox) / 2.56
                  end if
                end if
                end if
              enddo
            enddo

          endif

          do j=1,npoints
            if (tau(j,ibox) .gt. (tauchk            )) then
                !cloudy box
		!NOTE: tb is the cloud-top temperature not infrared brightness temperature
		!at this point in the code
                tb(j,ibox)= 1307.27/ (log(1. + (1./fluxtop(j,ibox))))
                if (top_height.eq.1.and.tauir(j).lt.taumin(j)) then
                         tb(j,ibox) = attrop(j) - 5.
                   tau(j,ibox) = 2.13*taumin(j)
                end if
            else
                !clear sky brightness temperature
                tb(j,ibox) = meantbclr(j)
            end if
          enddo ! j
        enddo ! ibox

        if (ncolprint.ne.0) then

          do j=1,npoints,1000
          write(6,'(a10)') 'j='
          write(6,'(8I10)') j

          write (6,'(a)') 'attrop:'
          write (6,'(8f7.2)') (attrop(j))

          write (6,'(a)') 'btcmin:'
          write (6,'(8f7.2)') (btcmin(j))

          write (6,'(a)') 'fluxtop_clrsky*100:'
          write (6,'(8f7.2)')
     &      (100.*fluxtop_clrsky(j))

          write (6,'(a)') '100.*f_adj:'
          write (6,'(8f7.2)') (100.*fluxtop(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'transmax:'
          write (6,'(8f7.2)') (transmax(ibox),ibox=1,ncolprint)

          write (6,'(a)') 'tau:'
          write (6,'(8f7.2)') (tau(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'emcld:'
          write (6,'(8f7.2)') (emcld(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'total_trans:'
          write (6,'(8f7.2)')
     &        (trans_layers_above(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'total_emiss:'
          write (6,'(8f7.2)')
     &        (1.0-trans_layers_above(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'total_trans:'
          write (6,'(8f7.2)')
     &        (trans_layers_above(j,ibox),ibox=1,ncolprint)

          write (6,'(a)') 'ppout:'
          write (6,'(8f7.2)') (tb(j,ibox),ibox=1,ncolprint)
          enddo ! j
      endif

      end if

!     ---------------------------------------------------!

!
!     ---------------------------------------------------!
!     DETERMINE CLOUD TOP PRESSURE
!
!     again the 2 methods differ according to whether
!     or not you use the physical cloud top pressure (top_height = 2)
!     or the radiatively determined cloud top pressure (top_height = 1 or 3)
!

      !compute cloud top pressure
      do 30 ibox=1,ncol
        !segregate according to optical thickness
        if (top_height .eq. 1 .or. top_height .eq. 3) then
          !find level whose temperature
          !most closely matches brightness temperature
          do j=1,npoints
            nmatch(j)=0
          enddo
          do 29 k1=1,nlev-1
	    if (top_height_direction .eq. 2) then
	      ilev = nlev - k1
	    else
	      ilev = k1
	    end if
            !cdir nodep
            do j=1,npoints
	     if (ilev .ge. itrop(j)) then
              if ((at(j,ilev)   .ge. tb(j,ibox) .and.
     &          at(j,ilev+1) .le. tb(j,ibox)) .or.
     &          (at(j,ilev) .le. tb(j,ibox) .and.
     &          at(j,ilev+1) .ge. tb(j,ibox))) then
                nmatch(j)=nmatch(j)+1
		match(j,nmatch(j))=ilev
              end if
	     end if
            enddo
29        continue

          do j=1,npoints
            if (nmatch(j) .ge. 1) then
              k1 = match(j,nmatch(j))
	      k2 = k1 + 1
              logp1 = log(pfull(j,k1))
              logp2 = log(pfull(j,k2))
	      atd = max(tauchk,abs(at(j,k2) - at(j,k1)))
              logp=logp1+(logp2-logp1)*abs(tb(j,ibox)-at(j,k1))/atd
              ptop(j,ibox) = exp(logp)
	      if(abs(pfull(j,k1)-ptop(j,ibox)) .lt.
     &            abs(pfull(j,k2)-ptop(j,ibox))) then
                 levmatch(j,ibox)=k1
                 boxttop(j,ibox)=at(j,k1)
                 boxitop(j,ibox)=k1
              else
                 levmatch(j,ibox)=k2
                 boxttop(j,ibox)=at(j,k2)
                 boxitop(j,ibox)=k2
              end if
            else
              if (tb(j,ibox) .le. attrop(j)) then
                ptop(j,ibox)=ptrop(j)
                levmatch(j,ibox)=itrop(j)
                boxttop(j,ibox)=attrop(j)
                boxitop(j,ibox)=itrop(j)
              end if
              if (tb(j,ibox) .ge. atmax(j)) then
                ptop(j,ibox)=pfull(j,nlev)
                levmatch(j,ibox)=nlev
                boxttop(j,ibox)=at(j,nlev)
                boxitop(j,ibox)=nlev
              end if
            end if
          enddo ! j

        else ! if (top_height .eq. 1 .or. top_height .eq. 3)

          do j=1,npoints
            ptop(j,ibox)=0.
          enddo
          do ilev=1,nlev
            do j=1,npoints
              if ((ptop(j,ibox) .eq. 0. )
     &           .and.(frac_out(j,ibox,ilev) .ne. 0)) then
                ptop(j,ibox)=phalf(j,ilev)
              levmatch(j,ibox)=ilev
              boxttop(j,ibox)=at(j,ilev)
              boxitop(j,ibox)=ilev
              end if
            end do
          end do
        end if

        do j=1,npoints
          if (tau(j,ibox) .le. (tauchk            )) then
            ptop(j,ibox)=0.
            levmatch(j,ibox)=0
            boxttop(j,ibox)=output_missing_value
            boxitop(j,ibox)=output_missing_value
          endif
        enddo

30    continue

!
!
!     ---------------------------------------------------!


!
!     ---------------------------------------------------!
!     DETERMINE ISCCP CLOUD TYPE FREQUENCIES
!
!     Now that ptop and tau have been determined,
!     determine amount of each of the 49 ISCCP cloud
!     types
!
!     Also compute grid box mean cloud top pressure and
!     optical thickness.  The mean cloud top pressure and
!     optical thickness are averages over the cloudy
!     area only. The mean cloud top pressure is a linear
!     average of the cloud top pressures.  The mean cloud
!     optical thickness is computed by converting optical
!     thickness to an albedo, averaging in albedo units,
!     then converting the average albedo back to a mean
!     optical thickness.
!

      !compute isccp frequencies

      !reset frequencies
      do 38 ilev=1,7
      do 38 ilev2=1,7
        do j=1,npoints !
             if (sunlit(j).eq.1 .or. top_height .eq. 3) then
                fq_isccp(j,ilev,ilev2)= 0.
	     else
	        fq_isccp(j,ilev,ilev2)= output_missing_value
	     end if
        enddo
38    continue

      !reset variables need for averaging cloud properties
      do j=1,npoints
        if (sunlit(j).eq.1 .or. top_height .eq. 3) then
             totalcldarea(j) = 0.
             meanalbedocld(j) = 0.
             meanptop(j) = 0.
             meantaucld(j) = 0.
	else
             totalcldarea(j) = output_missing_value
             meanalbedocld(j) = output_missing_value
             meanptop(j) = output_missing_value
             meantaucld(j) = output_missing_value
	end if
      enddo ! j

      boxarea = 1./real(ncol)

      do 39 ibox=1,ncol
        do j=1,npoints

          if (tau(j,ibox) .gt. (tauchk            )
     &      .and. ptop(j,ibox) .gt. 0.) then
              box_cloudy(j,ibox)=.true.
          endif

          if (box_cloudy(j,ibox)) then

              if (sunlit(j).eq.1 .or. top_height .eq. 3) then

                boxtau(j,ibox) = tau(j,ibox)

		if (tau(j,ibox) .ge. isccp_taumin) then
		   totalcldarea(j) = totalcldarea(j) + boxarea

                   !convert optical thickness to albedo
                   albedocld(j,ibox)
     &		   = (tau(j,ibox)**0.895)/((tau(j,ibox)**0.895)+6.82)

                   !contribute to averaging
                   meanalbedocld(j) = meanalbedocld(j)
     &                                +albedocld(j,ibox)*boxarea

                end if

            endif

          endif

          if (sunlit(j).eq.1 .or. top_height .eq. 3) then

           if (box_cloudy(j,ibox)) then

              !convert ptop to millibars
              ptop(j,ibox)=ptop(j,ibox) / 100.

              !save for output cloud top pressure and optical thickness
              boxptop(j,ibox) = ptop(j,ibox)

              if (tau(j,ibox) .ge. isccp_taumin) then
	      	meanptop(j) = meanptop(j) + ptop(j,ibox)*boxarea
              end if

              !reset itau(j), ipres(j)
              itau(j) = 0
              ipres(j) = 0

              !determine optical depth category
              if (tau(j,ibox) .lt. isccp_taumin) then
                  itau(j)=1
              else if (tau(j,ibox) .ge. isccp_taumin
     &
     &          .and. tau(j,ibox) .lt. 1.3) then
                itau(j)=2
              else if (tau(j,ibox) .ge. 1.3
     &          .and. tau(j,ibox) .lt. 3.6) then
                itau(j)=3
              else if (tau(j,ibox) .ge. 3.6
     &          .and. tau(j,ibox) .lt. 9.4) then
                  itau(j)=4
              else if (tau(j,ibox) .ge. 9.4
     &          .and. tau(j,ibox) .lt. 23.) then
                  itau(j)=5
              else if (tau(j,ibox) .ge. 23.
     &          .and. tau(j,ibox) .lt. 60.) then
                  itau(j)=6
              else if (tau(j,ibox) .ge. 60.) then
                  itau(j)=7
              end if

              !determine cloud top pressure category
              if (    ptop(j,ibox) .gt. 0.
     &          .and.ptop(j,ibox) .lt. 180.) then
                  ipres(j)=1
              else if(ptop(j,ibox) .ge. 180.
     &          .and.ptop(j,ibox) .lt. 310.) then
                  ipres(j)=2
              else if(ptop(j,ibox) .ge. 310.
     &          .and.ptop(j,ibox) .lt. 440.) then
                  ipres(j)=3
              else if(ptop(j,ibox) .ge. 440.
     &          .and.ptop(j,ibox) .lt. 560.) then
                  ipres(j)=4
              else if(ptop(j,ibox) .ge. 560.
     &          .and.ptop(j,ibox) .lt. 680.) then
                  ipres(j)=5
              else if(ptop(j,ibox) .ge. 680.
     &          .and.ptop(j,ibox) .lt. 800.) then
                  ipres(j)=6
              else if(ptop(j,ibox) .ge. 800.) then
                  ipres(j)=7
              end if

              !update frequencies
              if(ipres(j) .gt. 0.and.itau(j) .gt. 0) then
              fq_isccp(j,itau(j),ipres(j))=
     &          fq_isccp(j,itau(j),ipres(j))+ boxarea
              end if

            end if

          end if

        enddo ! j
39    continue

      !compute mean cloud properties
      do j=1,npoints
        if (totalcldarea(j) .gt. 0.) then
	  ! code above guarantees that totalcldarea > 0
	  ! only if sunlit .eq. 1 .or. top_height = 3
	  ! and applies only to clouds with tau > isccp_taumin
          meanptop(j) = meanptop(j) / totalcldarea(j)
          meanalbedocld(j) = meanalbedocld(j) / totalcldarea(j)
          meantaucld(j) = (6.82/((1./meanalbedocld(j))-1.))**(1./0.895)
	else
	  ! this code is necessary so that in the case that totalcldarea = 0.,
	  ! that these variables, which are in-cloud averages, are set to missing
	  ! note that totalcldarea will be 0. if all the clouds in the grid box have
	  ! tau < isccp_taumin
	  meanptop(j) = output_missing_value
          meanalbedocld(j) = output_missing_value
          meantaucld(j) = output_missing_value
        end if
      enddo ! j
!
!     ---------------------------------------------------!

!     ---------------------------------------------------!
!     OPTIONAL PRINTOUT OF DATA TO CHECK PROGRAM
!
      if (debugcol.ne.0) then
!
         do j=1,npoints,debugcol

            !produce character output
            do ilev=1,nlev
              do ibox=1,ncol
                   acc(ilev,ibox)=0
              enddo
            enddo

            do ilev=1,nlev
              do ibox=1,ncol
                   acc(ilev,ibox)=frac_out(j,ibox,ilev)*2
                   if (levmatch(j,ibox) .eq. ilev)
     &                 acc(ilev,ibox)=acc(ilev,ibox)+1
              enddo
            enddo

             !print test

          write(ftn09,11) j
11        format('ftn09.',i4.4)
          open(9, FILE=ftn09, FORM='FORMATTED')

             write(9,'(a1)') ' '
             write(9,'(10i5)')
     &                  (ilev,ilev=5,nlev,5)
             write(9,'(a1)') ' '

             do ibox=1,ncol
               write(9,'(40(a1),1x,40(a1))')
     &           (cchar_realtops(acc(ilev,ibox)+1),ilev=1,nlev)
     &           ,(cchar(acc(ilev,ibox)+1),ilev=1,nlev)
             end do
             close(9)

             if (ncolprint.ne.0) then
               write(6,'(a1)') ' '
                    write(6,'(a2,1X,5(a7,1X),a50)')
     &                  'ilev',
     &                  'pfull','at',
     &                  'cc*100','dem_s','dtau_s',
     &                  'cchar'

!               do 4012 ilev=1,nlev
!                    write(6,'(60i2)') (box(i,ilev),i=1,ncolprint)
!                   write(6,'(i2,1X,5(f7.2,1X),50(a1))')
!     &                  ilev,
!     &                  pfull(j,ilev)/100.,at(j,ilev),
!     &                  cc(j,ilev)*100.0,dem_s(j,ilev),dtau_s(j,ilev)
!     &                  ,(cchar(acc(ilev,ibox)+1),ibox=1,ncolprint)
!4012           continue
               write (6,'(a)') 'skt(j):'
               write (6,'(8f7.2)') skt(j)

               write (6,'(8I7)') (ibox,ibox=1,ncolprint)

               write (6,'(a)') 'tau:'
               write (6,'(8f7.2)') (tau(j,ibox),ibox=1,ncolprint)

               write (6,'(a)') 'tb:'
               write (6,'(8f7.2)') (tb(j,ibox),ibox=1,ncolprint)

               write (6,'(a)') 'ptop:'
               write (6,'(8f7.2)') (ptop(j,ibox),ibox=1,ncolprint)
             endif

        enddo

      end if

      return
      end

      MODULE MOD_COSP_ISCCP_SIMULATOR
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      IMPLICIT NONE

      CONTAINS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------- SUBROUTINE COSP_ISCCP_SIMULATOR -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_ISCCP_SIMULATOR(gbx,sgx,y)

  ! Arguments
      type(cosp_gridbox),intent(in) :: gbx ! Gridbox info
      type(cosp_subgrid),intent(in) :: sgx ! Subgridbox info
      type(cosp_isccp),intent(inout) :: y ! ISCCP simulator output

  ! Local variables
      integer :: i,Nlevels,Npoints,Ncolumns
      real :: pfull(gbx%Npoints, gbx%Nlevels)
      real :: phalf(gbx%Npoints, gbx%Nlevels + 1)
      real :: qv(gbx%Npoints, gbx%Nlevels)
      real :: cc(gbx%Npoints, gbx%Nlevels)
      real :: conv(gbx%Npoints, gbx%Nlevels)
      real :: at(gbx%Npoints, gbx%Nlevels)
! JSNC
      integer :: ipnt, l
! JNSC
! Can not use icarus as given since inhomogeneous clouds
! Pass in subcolumns of cloud optical thickness and emissivity
!      real :: dtau_s(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
!      real :: dtau_c(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
!      real :: dem_s(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
!      real :: dem_c(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
      real :: frac_out(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
      integer :: sunlit(gbx%Npoints)

      Nlevels  = gbx%Nlevels
      Npoints  = gbx%Npoints
      Ncolumns = gbx%Ncolumns
  ! Flip inputs. Levels from TOA to surface
      pfull  = gbx%p(:,Nlevels:1:-1)
      phalf(:,1)         = 0.0  ! Top level
      phalf(:,2:Nlevels+1) = gbx%ph(:,Nlevels:1:-1)
      qv                   = gbx%sh(:,Nlevels:1:-1)
      cc                   = 0.999999*gbx%tca(:,Nlevels:1:-1)
      conv                 = 0.999999*gbx%cca(:,Nlevels:1:-1)
      at                   = gbx%T(:,Nlevels:1:-1)

!      dtau_c(1:Npoints,:,1:Nlevels)   = 0.0
!      dem_c (1:Npoints,:,1:Nlevels)   = 0.0

      frac_out(1:Npoints,:,1:Nlevels) =
     1                            sgx%frac_out(1:Npoints,:,Nlevels:1:-1)

      sunlit = int(gbx%sunlit)

      call icarus(0,0,gbx%npoints,sunlit,gbx%nlevels,gbx%ncolumns,
     1 pfull,phalf,qv,cc,conv,sgx%dtau_s,sgx%dtau_c,
     2 gbx%isccp_top_height,gbx%isccp_top_height_direction,
     3 gbx%isccp_overlap,frac_out,
     4 gbx%skt,gbx%isccp_emsfc_lw,at,sgx%dems_s,sgx%dems_c,y%fq_isccp,
     5 y%totalcldarea, y%meanptop,y%meantaucld,y%meanalbedocld,
     6 y%meantb,y%meantbclr,y%boxtau,y%boxptop,y%boxttop,y%boxitop)

!      WRITE(88,*) gbx%npoints,gbx%nlevels,gbx%ncolumns,
!     1            gbx%isccp_top_height,gbx%isccp_top_height_direction
!      DO ipnt = 1, gbx%npoints
!         WRITE(88,*) y%totalcldarea(ipnt), y%meanptop(ipnt),
!     1               y%meantaucld(ipnt),y%meanalbedocld(ipnt)
!      END DO
  ! Flip outputs. Levels from surface to TOA
  ! --- (npoints,tau=7,pressure=7)
      y%fq_isccp(:,:,:) = y%fq_isccp(:,:,7:1:-1)

  ! Change boxptop from hPa to Pa. This avoids using UDUNITS in CMOR
! JNSC
!      y%boxptop = y%boxptop*100.0

  ! Check if there is any value slightly greater than 1
      where ((y%totalcldarea > 1.0-1.e-5)
     1        .and. (y%totalcldarea < 1.0+1.e-5))
         y%totalcldarea = 1.0
      endwhere

      END SUBROUTINE COSP_ISCCP_SIMULATOR

      END MODULE MOD_COSP_ISCCP_SIMULATOR

      MODULE MOD_COSP_MISR_SIMULATOR
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      IMPLICIT NONE

      CONTAINS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------- SUBROUTINE COSP_MISR_SIMULATOR -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_MISR_SIMULATOR(gbx,sgx,y)

  ! Arguments
      type(cosp_gridbox),intent(in) :: gbx ! Gridbox info
      type(cosp_subgrid),intent(in) :: sgx ! Subgridbox info
      type(cosp_misr),intent(inout) :: y ! MISR simulator output

  ! Local variables
      integer :: i,Nlevels,Npoints
!      real :: dtau_s(gbx%Npoints, gbx%Nlevels)
!      real :: dtau_c(gbx%Npoints, gbx%Nlevels)
      real :: at(gbx%Npoints, gbx%Nlevels)
      real :: frac_out(gbx%Npoints, gbx%Ncolumns, gbx%Nlevels)
      integer :: sunlit(gbx%Npoints)

      real :: zfull(gbx%Npoints, gbx%Nlevels) !  height (in meters) of full model levels (i.e. midpoints)
                                          !  zfull(npoints,1)    is    top level of model
                                          !  zfull(npoints,nlev) is bottom level of model
      real :: phy_t0p1_mean_ztop ! mean cloud top height(m) of 0.1 tau treshold
      real :: fq_phy_t0p1_TAU_v_CTH(7,16)


      Nlevels = gbx%Nlevels
      Npoints = gbx%Npoints
  ! Levels from TOA to surface
      zfull  = gbx%zlev(:,Nlevels:1:-1)
      at     = gbx%T(:,Nlevels:1:-1)
!      dtau_s = gbx%dtau_s(:,Nlevels:1:-1)
!      dtau_c = gbx%dtau_c(:,Nlevels:1:-1)
      frac_out(1:Npoints,:,1:Nlevels) =
     1                            sgx%frac_out(1:Npoints,:,Nlevels:1:-1)
      sunlit = int(gbx%sunlit)

      call MISR_simulator(gbx%npoints,gbx%nlevels,gbx%ncolumns,
     1                  sunlit,zfull,at,sgx%dtau_s,sgx%dtau_c,frac_out,
     2                    y%fq_MISR,y%MISR_dist_model_layertops,
     3                    y%MISR_meanztop,y%MISR_cldarea)

      END SUBROUTINE COSP_MISR_SIMULATOR

      END MODULE MOD_COSP_MISR_SIMULATOR


      MODULE MOD_COSP_CERES_STATS
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      IMPLICIT NONE

      CONTAINS

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!-------------- SUBROUTINE COSP_CERES_STATS -----------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_CERES_STATS(y,            ! Input
     1                            clw_sub,
     2                            cic_sub,
     3                            rel_sub,
     +                            dtau_s,
     +                            atemp,
     +                            cdnc_grid,
     +                            dz,
     4                            Npoints,
     5                            Ncolumns,
     6                            nceres,
     7                            il1,
     8                            il2,
     9                            nlay,
     1                            ilg,
     2                            x)            ! Output

! Arguments
      type(cosp_isccp), intent(in) :: y ! ISCCP output
      integer, intent(in) :: Npoints, Ncolumns, nceres,il1,il2,ilg,nlay

      real, intent(in), dimension(ilg,nlay,Ncolumns) :: clw_sub,cic_sub,
     1                                                  rel_sub

      real, intent(in), dimension(Npoints,Ncolumns,nlay) :: dtau_s

      real, intent(in), dimension(ilg,nlay) :: dz, atemp, cdnc_grid

      type(cosp_ceresstats), intent(inout) :: x ! CERES diagnostics

! Local variables

      integer :: ipnt, ilev, icol, il, iflip
      real, dimension(ilg,Ncolumns) :: lwp_sub, iwp_sub, reltop_sub,
     1                                 accum_tau_sub, numer, denom,
     2                                 cdnc_sub

! Local parameters
      REAL, PARAMETER :: LIQ_TEMP    = 255.0
      REAL, PARAMETER :: TAU_MAX     = 3.0

! Zero out the accumulation arrays
! Note that 1=low, 2=middle, 3=high and 4=total
      x%c_ceres_cf    = 0.0
      x%c_ceres_ctp   = 0.0
      x%c_ceres_tau   = 0.0
      x%c_ceres_lntau = 0.0
      x%c_ceres_cnt   = 0.0

      x%c_ceres_lwp = 0.0
      x%c_ceres_iwp = 0.0
      x%c_ceres_cfl = 0.0
      x%c_ceres_cfi = 0.0

      x%c_ceres_cdnc  = 0.0
      x%c_ceres_rel   = 0.0
      x%c_ceres_clm   = 0.0

! Compute the ice and liquid water path for each subcolumn

      lwp_sub = 0.0
      iwp_sub = 0.0

      DO icol = 1, Ncolumns
         DO ilev = 1, nlay
            DO il = il1, il2
               lwp_sub(il,icol) = lwp_sub(il,icol)
     1                          + (clw_sub(il,ilev,icol)
     2                            +cic_sub(il,ilev,icol))*dz(il,ilev)
               iwp_sub(il,icol) = iwp_sub(il,icol)
     1                          + (clw_sub(il,ilev,icol)
     2                            +cic_sub(il,ilev,icol))*dz(il,ilev)
            END DO ! il
         END DO ! ilev
      END DO ! icol

      DO icol = 1, Ncolumns
         ipnt = 1
         DO il = il1, il2
            IF (y%boxttop(ipnt,icol) .LT. LIQ_TEMP) THEN
               lwp_sub(il,icol) = -999.0
            END IF
            IF (y%boxttop(ipnt,icol) .GE. LIQ_TEMP) THEN
               iwp_sub(il,icol) = -999.0
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END DO ! icol

! Compute the cloud top effective radius for each subcolumn (-999 if can not be computed)
      reltop_sub    = 0.0
      accum_tau_sub = 0.0
      numer         = 0.0
      denom         = 0.0

      DO icol = 1, Ncolumns
         DO ilev = 1, nlay
            ipnt = 1
            DO il = il1, il2
               IF (ilev .GE. y%boxitop(ipnt,icol)-1       .AND.
     1             y%boxitop(ipnt,icol) .GT. -998         .AND.
     2             accum_tau_sub(il,icol) .LT. TAU_MAX    .AND.
     3             y%boxttop(ipnt,icol) .GT. LIQ_TEMP     .AND.
     4             clw_sub(il,ilev,icol) .GT. 0.0)        THEN

                  numer(il,icol) = numer(il,icol)
     1                           + clw_sub(il,ilev,icol)*dz(il,ilev)
                  denom(il,icol) = denom(il,icol)
     1                           + (clw_sub(il,ilev,icol)*dz(il,ilev)
     2                           /  rel_sub(il,ilev,icol))
                  accum_tau_sub(il,icol) = accum_tau_sub(il,icol)
     1                                   + dtau_s(ipnt,icol,ilev)
               END IF
               ipnt = ipnt + 1
            END DO ! il
         END DO ! ilev
      END DO ! icol

      DO icol = 1, Ncolumns
         DO il = il1, il2
            IF (denom(il,icol) .GT. 0.0       .AND.
     1          lwp_sub(il,icol) .GT. -998.0) THEN
               reltop_sub(il,icol) = numer(il,icol)/denom(il,icol)
            ELSE
               reltop_sub(il,icol) = -999.0
            END IF
         END DO ! il

      END DO ! icol

! Compute the integrated liquid cloud droplet number concentration

      cdnc_sub    = 0.0
      denom       = 0.0
      numer       = 0.0

      DO icol = 1, Ncolumns
         DO ilev = 1, nlay
            ipnt = 1
            DO il = il1, il2
               IF (ilev .GE. y%boxitop(ipnt,icol)-1       .AND.
     1             y%boxitop(ipnt,icol) .GT. -998         .AND.
     2             y%boxttop(ipnt,icol) .GT. LIQ_TEMP     .AND.
     3             clw_sub(il,ilev,icol) .GT. 0.0)        THEN

                  numer(il,icol) = numer(il,icol)
     1                           + cdnc_grid(il,ilev)*dz(il,ilev)
                  denom(il,icol) = denom(il,icol) + dz(il,ilev)
               END IF
               ipnt = ipnt + 1
            END DO ! il
         END DO ! ilev
      END DO ! icol

      DO icol = 1, Ncolumns
         DO il = il1, il2
            IF (denom(il,icol) .GT. 0.0       .AND.
     1          lwp_sub(il,icol) .GT. -998.0) THEN
                cdnc_sub(il,icol) = numer(il,icol)/denom(il,icol)
            ELSE
               cdnc_sub(il,icol) = -999.0
            END IF
         END DO ! il
      END DO ! icol

! Loop through the subcolumns for each grid and accumulate the
! cloud mean properties needed

      DO icol = 1, Ncolumns
         ipnt = 1
         DO il = il1, il2
            IF (y%boxtau(ipnt,icol) .GE. CERES_TAUMIN) THEN

               x%c_ceres_cf(ipnt,nceres) = x%c_ceres_cf(ipnt,nceres)
     1                                   + 1.0

               x%c_ceres_ctp(ipnt,nceres) = x%c_ceres_ctp(ipnt,nceres)
     1                                    + y%boxptop(ipnt,icol)

               x%c_ceres_tau(ipnt,nceres) = x%c_ceres_tau(ipnt,nceres)
     1                                    + y%boxtau(ipnt,icol)

               x%c_ceres_lntau(ipnt,nceres) =
     1                                      x%c_ceres_lntau(ipnt,nceres)
     2                                      + log(y%boxtau(ipnt,icol))

               x%c_ceres_cnt(ipnt,nceres) = x%c_ceres_cnt(ipnt,nceres)
     1                                    + 1.0

              IF (lwp_sub(il,icol) .GT. -998.0) THEN
                 x%c_ceres_lwp(ipnt,nceres) = x%c_ceres_lwp(ipnt,nceres)
     1                                      + lwp_sub(il,icol)
                 x%c_ceres_cfl(ipnt,nceres) = x%c_ceres_cfl(ipnt,nceres)
     1                                      + 1.0
              END IF

              IF (iwp_sub(il,icol) .GT. -998.0) THEN
                 x%c_ceres_iwp(ipnt,nceres) = x%c_ceres_iwp(ipnt,nceres)
     1                                      + iwp_sub(il,icol)
                 x%c_ceres_cfi(ipnt,nceres) = x%c_ceres_cfi(ipnt,nceres)
     1                                      + 1.0
              END IF

              IF (reltop_sub(il,icol) .GT. -998.0 .AND.
     1            cdnc_sub(il,icol) .GT. -998.0) THEN

               x%c_ceres_rel(ipnt,nceres)  = x%c_ceres_rel(ipnt,nceres)
     1                                     + reltop_sub(il,icol)
               x%c_ceres_cdnc(ipnt,nceres) = x%c_ceres_cdnc(ipnt,nceres)
     1                                     + cdnc_sub(il,icol)
               x%c_ceres_clm(ipnt,nceres)  = x%c_ceres_clm(ipnt,nceres)
     1                                     + 1.0
              END IF

! Cloud in different height ranges
               DO ilev = 1, nceres-1
                  IF (y%boxptop(ipnt,icol).LE.CERES_PC_BNDS(ilev) .AND.
     1                y%boxptop(ipnt,icol).GT.CERES_PC_BNDS(ilev+1))THEN
                     x%c_ceres_cf(ipnt,ilev) = x%c_ceres_cf(ipnt,ilev)
     1                                       + 1.0

                     x%c_ceres_ctp(ipnt,ilev) = x%c_ceres_ctp(ipnt,ilev)
     1                                        + y%boxptop(ipnt,icol)

                     x%c_ceres_tau(ipnt,ilev) = x%c_ceres_tau(ipnt,ilev)
     1                                        + y%boxtau(ipnt,icol)

                     x%c_ceres_lntau(ipnt,ilev) =
     1                                       x%c_ceres_lntau(ipnt,ilev)
     1                                       + log(y%boxtau(ipnt,icol))

                     x%c_ceres_cnt(ipnt,ilev) = x%c_ceres_cnt(ipnt,ilev)
     1                                        + 1.0

                    IF (lwp_sub(il,icol) .GT. -998.0) THEN
                     x%c_ceres_lwp(ipnt,ilev) = x%c_ceres_lwp(ipnt,ilev)
     1                                        + lwp_sub(il,icol)
                     x%c_ceres_cfl(ipnt,ilev) = x%c_ceres_cfl(ipnt,ilev)
     1                                          + 1.0
                    END IF

                    IF (iwp_sub(il,icol) .GT. -998.0) THEN
                     x%c_ceres_iwp(ipnt,ilev) = x%c_ceres_iwp(ipnt,ilev)
     1                                        + iwp_sub(il,icol)
                     x%c_ceres_cfi(ipnt,ilev) = x%c_ceres_cfi(ipnt,ilev)
     1                                        + 1.0
                    END IF

                    IF (reltop_sub(il,icol) .GT. -998.0  .AND.
     1                  cdnc_sub(il,icol) .GT. -998.0) THEN

                     x%c_ceres_rel(ipnt,ilev) =
     1                    x%c_ceres_rel(ipnt,ilev) + reltop_sub(il,icol)
                     x%c_ceres_cdnc(ipnt,ilev) =
     1                    x%c_ceres_cdnc(ipnt,ilev) + cdnc_sub(il,icol)
                     x%c_ceres_clm(ipnt,ilev) =
     1                    x%c_ceres_clm(ipnt,ilev) + 1.0
                    END IF

                  END IF
               END DO ! ILEV
            END IF
            ipnt = ipnt + 1
         END DO ! IPNT
      END DO ! ICOL

! Compute the means for each layer and set points with no
! information to -999
      DO ilev = 1, nceres
         DO ipnt = 1, Npoints
            IF (x%c_ceres_cnt(ipnt,ilev) .GT. 0.0) THEN
               x%c_ceres_ctp(ipnt,ilev) = x%c_ceres_ctp(ipnt,ilev)
     1                                  / REAL(x%c_ceres_cf(ipnt,ilev))
               x%c_ceres_tau(ipnt,ilev) = x%c_ceres_tau(ipnt,ilev)
     1                                  / REAL(x%c_ceres_cf(ipnt,ilev))
               x%c_ceres_lntau(ipnt,ilev) = x%c_ceres_lntau(ipnt,ilev)
     1                                  / REAL(x%c_ceres_cf(ipnt,ilev))
               x%c_ceres_cf(ipnt,ilev) = x%c_ceres_cf(ipnt,ilev)
     1                                 / REAL(Ncolumns)
            ELSE
               x%c_ceres_cf(ipnt,ilev)    = -999.0
               x%c_ceres_ctp(ipnt,ilev)   = -999.0
               x%c_ceres_tau(ipnt,ilev)   = -999.0
               x%c_ceres_lntau(ipnt,ilev) = -999.0
            END IF

            IF (x%c_ceres_cfl(ipnt,ilev) .GT. 0.0) THEN
              x%c_ceres_lwp(ipnt,ilev) = x%c_ceres_lwp(ipnt,ilev)
     1                                 / REAL(x%c_ceres_cfl(ipnt,ilev))
              x%c_ceres_cfl(ipnt,ilev) = x%c_ceres_cfl(ipnt,ilev)
     1                                 / REAL(Ncolumns)
            ELSE
               x%c_ceres_lwp(ipnt,ilev)   = -999.0
               x%c_ceres_cfl(ipnt,ilev)   = -999.0
            END IF

            IF (x%c_ceres_clm(ipnt,ilev) .GT. 0.0) THEN
              x%c_ceres_rel(ipnt,ilev) = x%c_ceres_rel(ipnt,ilev)
     1                                 / REAL(x%c_ceres_clm(ipnt,ilev))
              x%c_ceres_cdnc(ipnt,ilev) = x%c_ceres_cdnc(ipnt,ilev)
     1                                  / REAL(x%c_ceres_clm(ipnt,ilev))
              x%c_ceres_clm(ipnt,ilev) = x%c_ceres_clm(ipnt,ilev)
     1                                 / REAL(Ncolumns)
            ELSE
               x%c_ceres_rel(ipnt,ilev)   = -999.0
               x%c_ceres_cdnc(ipnt,ilev)  = -999.0
               x%c_ceres_clm(ipnt,ilev)   = -999.0
            END IF

            IF (x%c_ceres_cfi(ipnt,ilev) .GT. 0.0) THEN
                x%c_ceres_iwp(ipnt,ilev) = x%c_ceres_iwp(ipnt,ilev)
     1                                 / REAL(x%c_ceres_cfi(ipnt,ilev))
                x%c_ceres_cfi(ipnt,ilev) = x%c_ceres_cfi(ipnt,ilev)
     1                                 / REAL(Ncolumns)
            ELSE
               x%c_ceres_iwp(ipnt,ilev)   = -999.0
               x%c_ceres_cfi(ipnt,ilev)   = -999.0
            END IF
         END DO ! ipnt
      END DO ! ilev

      RETURN
      END SUBROUTINE COSP_CERES_STATS

      END MODULE MOD_COSP_CERES_STATS

      module mod_modis_sim
      USE MOD_COSP_TYPES, only: R_UNDEF
      implicit none
  ! ------------------------------
  ! Algorithmic parameters
  !

      real, parameter :: ice_density          = 0.93 ! liquid density is 1.
  !
  ! Retrieval parameters
  !
      real, parameter :: min_OpticalThickness = 0.3,              ! Minimum detectable optical thickness
     1                   CO2Slicing_PressureLimit = 700. * 100.,  ! Cloud with higher pressures use thermal methods, units Pa
     2                CO2Slicing_TauLimit = 1.,                   ! How deep into the cloud does CO2 slicing see?
     3                phase_TauLimit      = 1.,                   ! How deep into the cloud does the phase detection see?
     4                size_TauLimit       = 2.,                   ! Depth of the re retreivals
     5                phaseDiscrimination_Threshold = 0.7,        ! What fraction of total extincton needs to be
                                                                  ! in a single category to make phase discrim. work?
     6                cdnc_liq_const = 1.4067E-6,                  ! Combined constant for liquid cloud droplet num. conc.
                                                                   ! from Painemal and Zuidema, JGR, 2011 in cm^-1/2.
     7                warmCloudTopTemperature= 273.16              ! Temperature to discrim. warm cloud top (K)

      real,    parameter :: re_fill= -999.
      integer, parameter :: phaseIsNone = 0, phaseIsLiquid = 1,
     1                      phaseIsIce = 2, phaseIsUndetermined = 3

      logical :: useSimpleReScheme = .false. ! Can be reset based on state of Lsimpleremodis
  !
  ! These are the limits of the libraries for the MODIS collection 5 algorithms
  !   They are also the limits used in the fits for g and w0
  !
      real,    parameter :: re_water_min= 4., re_water_max= 30.,
     1                      re_ice_min= 5., re_ice_max= 90.
      integer, parameter :: num_trial_res = 15 ! increase to make the linear pseudo-retrieval of size more accurate

  !
  ! Precompute near-IR optical params vs size for retrieval scheme
  !
      integer, private :: i
      real, dimension(num_trial_res), parameter ::
     1   trial_re_w = re_water_min
     2              + (re_water_max - re_water_min)/(num_trial_res-1)
     3               *(/ (i - 1, i = 1, num_trial_res) /),
     4   trial_re_i = re_ice_min
     5              + (re_ice_max -   re_ice_min)  /(num_trial_res-1)
     6               *(/ (i - 1, i = 1, num_trial_res) /)

  ! Can't initialze these during compilation, but do in before looping columns in retrievals
      real, dimension(num_trial_res) ::  g_w, g_i, w0_w, w0_i
  ! ------------------------------
  ! Bin boundaries for the joint optical thickness/cloud top pressure histogram
  !
      integer, parameter :: numTauHistogramBins = 6,
     1                      numPressureHistogramBins = 7

      real, private :: dummy_real
      real, dimension(numTauHistogramBins + 1), parameter ::
     1    tauHistogramBoundaries = (/ min_OpticalThickness, 1.3, 3.6,
     2                                        9.4, 23., 60., 10000. /)
      real, dimension(numPressureHistogramBins + 1), parameter ::  ! Units Pa
     1    pressureHistogramBoundaries =
     2      (/ 0., 18000., 31000., 44000., 56000., 68000., 80000.,
     3                                                   1000000. /)
      real, parameter :: highCloudPressureLimit = 440. * 100.,
     1                   lowCloudPressureLimit = 680. * 100.

  !
  ! For output - nominal bin centers and  bin boundaries. On output pressure bins are highest to lowest.
  !
      integer, private :: k, l
      real, parameter, dimension(2, numTauHistogramBins) ::
     1    nominalTauHistogramBoundaries =
     2        reshape(source = (/ tauHistogramBoundaries(1),
     3                        ((tauHistogramBoundaries(k), l = 1, 2),
     4                          k = 2, numTauHistogramBins), 100000. /),
     5                          shape = (/2,  numTauHistogramBins /) )

      real, parameter, dimension(numTauHistogramBins) ::
     1 nominalTauHistogramCenters = (nominalTauHistogramBoundaries(1, :)
     2                         + nominalTauHistogramBoundaries(2, :))/2.

      real, parameter, dimension(2, numPressureHistogramBins) ::
     1 nominalPressureHistogramBoundaries =
     2  reshape(source = (/ 100000.,
     3    ((pressureHistogramBoundaries(k), l = 1, 2),
     4           k = numPressureHistogramBins, 2, -1), 0.  /),
     5           shape = (/2,  numPressureHistogramBins /) )

      real, parameter, dimension(numPressureHistogramBins) ::
     1 nominalPressureHistogramCenters =
     2 (nominalPressureHistogramBoundaries(1, :) +
     3                   nominalPressureHistogramBoundaries(2, :) ) / 2.

  ! Add bin descriptions for joint-histograms of partice-sizes and optical depth. This is
  ! identical to what is done in COSPv.2.0.0 for histogram bin initialization.
      integer :: j
      integer,parameter ::
     1  numMODISReffLiqBins = 6,  ! Number of bins for tau/ReffLiq joint-histogram
     2  numMODISReffIceBins = 6   ! Number of bins for tau/ReffICE joint-histogram

      real,parameter,dimension(numMODISReffLiqBins+1) ::
     1  reffLIQ_binBounds =
     2              (/0., 8e-6, 1.0e-5, 1.3e-5, 1.5e-5, 2.0e-5, 3.0e-5/)

      real,parameter,dimension(numMODISReffIceBins+1) ::
     1     reffICE_binBounds =
     2            (/0., 1.0e-5, 2.0e-5, 3.0e-5, 4.0e-5, 6.0e-5, 9.0e-5/)

      real,parameter,dimension(2,numMODISReffIceBins) ::
     1     reffICE_binEdges =
     2     reshape(source=(/reffICE_binBounds(1),((reffICE_binBounds(k),
     3                      l=1,2),k=2,numMODISReffIceBins),
     4                      reffICE_binBounds(numMODISReffIceBins+1)/),
     5                      shape = (/2,numMODISReffIceBins/))

      real,parameter,dimension(2,numMODISReffLiqBins) ::
     1     reffLIQ_binEdges =
     2     reshape(source=(/reffLIQ_binBounds(1),((reffLIQ_binBounds(k),
     3                      l=1,2),k=2,numMODISReffLiqBins),
     4                      reffLIQ_binBounds(numMODISReffIceBins+1)/),
     5                      shape = (/2,numMODISReffLiqBins/))

      real,parameter,dimension(numMODISReffIceBins) ::
     1     reffICE_binCenters =
     2                 (reffICE_binEdges(1,:)+reffICE_binEdges(2,:))/2.0

      real,parameter,dimension(numMODISReffLiqBins) ::
     1     reffLIQ_binCenters =
     2                 (reffLIQ_binEdges(1,:)+reffLIQ_binEdges(2,:))/2.0

  ! ------------------------------
  ! There are two ways to call the MODIS simulator:
  !  1) Provide total optical thickness and liquid/ice water content and we'll partition tau in
  !     subroutine modis_L2_simulator_oneTau, or
  !  2) Provide ice and liquid optical depths in each layer
  !

      interface modis_L2_simulator
      module procedure modis_L2_simulator_oneTau,
     1                 modis_L2_simulator_twoTaus
      end interface
      contains

  !------------------------------------------------------------------------------------------------
  ! MODIS simulator using specified liquid and ice optical thickness in each layer
  !
  !   Note: this simulator operates on all points; to match MODIS itself night-time
  !     points should be excluded
  !
  !   Note: the simulator requires as input the optical thickness and cloud top pressure
  !     derived from the ISCCP simulator run with parameter top_height = 1.
  !     If cloud top pressure is higher than about 700 mb, MODIS can't use CO2 slicing
  !     and reverts to a thermal algorithm much like ISCCP's. Rather than replicate that
  !     alogrithm in this simulator we simply report the values from the ISCCP simulator.
  !
      subroutine modis_L2_simulator_twoTaus(
     1                   temp, pressureLayers, pressureLevels,
     2                   liquid_opticalThickness, ice_opticalThickness,
     3                   waterSize, iceSize,
     4                   isccpTau, isccpCloudTopPressure,
     +                   cdnc_gcm_in,
     5                   retrievedPhase, retrievedCloudTopPressure,
     6                   retrievedTau, retrievedCDNCFlag, retrievedSize,
     7                   retrievedCloudTopTemp,retrievedLiqCDNC,
     +                   retrievedLiqCDNC_GCM)

    ! Grid-mean quantities at layer centers, starting at the model top
    !   dimension nLayers
      real, dimension(:),    intent(in ) :: temp,            ! Temperature, K
     1                                      pressureLayers,  ! Pressure, Pa
     2                                      pressureLevels,  ! Pressure at layer edges, Pa (dimension nLayers + 1)
     3                                      cdnc_gcm_in      ! cm^-3

    ! Sub-column quantities
    !   dimension  nSubcols, nLayers

      real, dimension(:, :), intent(in ) :: liquid_opticalThickness,  ! Layer optical thickness @ 0.67 microns due to liquid
     1                                      ice_opticalThickness      ! ditto, due to ice
      real, dimension(:, :), intent(in ) :: waterSize,         ! Cloud drop effective radius, microns
     1                                      iceSize            ! Cloud ice effective radius, microns

    ! Cloud properties retrieved from ISCCP using top_height = 1
    !    dimension nSubcols
      real, dimension(:),    intent(in ) :: isccpTau,             ! Column-integrated optical thickness
     1                                      isccpCloudTopPressure ! ISCCP-retrieved cloud top pressure (Pa)

    ! Properties retrieved by MODIS
    !   dimension nSubcols
      integer, dimension(:), intent(out) :: retrievedPhase ! liquid/ice/other - integer, defined in module header
      real,    dimension(:), intent(out) :: retrievedCloudTopPressure,  ! units of pressureLayers
     1                                     retrievedTau,                ! unitless
     2                                     retrievedSize,               ! microns
     +                                     retrievedCDNCFlag,           ! unitless
     3                                     retrievedCloudTopTemp,       ! K
     4                                     retrievedLiqCDNC,            ! cm^-3
     5                                     retrievedLiqCDNC_GCM         ! cm^-3

    ! ---------------------------------------------------
    ! Local variables
      logical, dimension(size(retrievedTau)) :: cloudMask
      real, dimension(size(retrievedTau)) :: tauLiquid
      real,    dimension(size(waterSize, 1), size(waterSize, 2)) ::
     1                                    tauLiquidFraction, tauTotal
      real    :: integratedLiquidFraction
      integer :: i, nSubcols, nLevels

    ! ---------------------------------------------------
      nSubcols = size(liquid_opticalThickness, 1)
      nLevels  = size(liquid_opticalThickness, 2)

    !
    ! Initial error checks
    !
      if(any((/ size(ice_opticalThickness, 1), size(waterSize, 1),
     1          size(iceSize, 1),size(isccpTau),
     2          size(isccpCloudTopPressure),
     3          size(retrievedPhase), size(retrievedCloudTopPressure),
     4          size(retrievedTau), size(retrievedCDNCFlag),
     +          size(retrievedSize),
     5          size(retrievedCloudTopTemp), size(retrievedLiqCDNC),
     +          size(retrievedLiqCDNC_GCM)/)
     6                                                   /= nSubcols))
     5 call complain_and_die("Differing number of subcolumns")

      if(any((/ size(ice_opticalThickness, 2), size(waterSize, 2),
     +          size(cdnc_gcm_in),
     1          size(iceSize, 2), size(temp), size(pressureLayers),
     2          size(pressureLevels)-1 /) /= nLevels ))
     3  call complain_and_die("Differing number of levels")


      if(any( (/ any(temp <= 0.), any(pressureLayers <= 0.),
     1            any(liquid_opticalThickness < 0.),
     2            any(ice_opticalThickness < 0.),
     3            any(waterSize < 0.), any(iceSize < 0.) /) ))
     4  call complain_and_die("Input values out of bounds")


    ! ---------------------------------------------------
    !
    ! Compute the total optical thickness and the proportion due to liquid in each cell
    !
      where((liquid_opticalThickness(:,:)
     1                              + ice_opticalThickness(:,:)) > 0.)
         tauLiquidFraction(:, :) = liquid_opticalThickness(:, :)
     1      /(liquid_opticalThickness(:,:) + ice_opticalThickness(:,:))
      elsewhere
         tauLiquidFraction(:, :) = 0.
      end  where
      tauTotal(:, :) = liquid_opticalThickness(:, :)
     1               + ice_opticalThickness(:, :)

    !
    ! Optical depth retrieval
    !   This is simply a sum over the optical thickness in each layer
    !   It should agree with the ISCCP values after min values have been excluded
    !
      retrievedTau(:) = sum(tauTotal(:, :), dim = 2)

    !
    ! Cloud detection - does optical thickness exceed detection threshold?
    !
      cloudMask = retrievedTau(:) >= min_OpticalThickness

    !
    ! Initialize initial estimates for size retrievals
    !
      if(any(cloudMask) .and. .not. useSimpleReScheme) then
         g_w(:)  = get_g_nir(  phaseIsLiquid, trial_re_w(:))
         w0_w(:) = get_ssa_nir(phaseIsLiquid, trial_re_w(:))
         g_i(:)  = get_g_nir(  phaseIsIce,    trial_re_i(:))
         w0_i(:) = get_ssa_nir(phaseIsIce,    trial_re_i(:))
      end if

      do i = 1, nSubCols
         if(cloudMask(i)) then
        !
        ! Cloud top pressure determination
        !   MODIS uses CO2 slicing for clouds with tops above about 700 mb and thermal methods for clouds
        !   lower than that.
        !  For CO2 slicing we report the optical-depth weighted pressure, integrating to a specified
        !    optical depth
        ! This assumes linear variation in p between levels. Linear in ln(p) is probably better,
        !   though we'd need to deal with the lowest pressure gracefully.
        !
            retrievedCloudTopPressure(i) =
     1                     cloud_top_pressure((/ 0., tauTotal(i, :) /),
     2                                             pressureLevels,
     3                                             CO2Slicing_TauLimit)


        !
        ! Phase determination - determine fraction of total tau that's liquid
        ! When ice and water contribute about equally to the extinction we can't tell
        !   what the phase is
        !
            integratedLiquidFraction =
     1         weight_by_extinction(tauTotal(i, :),
     2                     tauLiquidFraction(i, :),
     3                     phase_TauLimit)

            if(integratedLiquidFraction
     1                            >= phaseDiscrimination_Threshold) then
               retrievedPhase(i) = phaseIsLiquid
            else if (integratedLiquidFraction
     1                        <= 1.- phaseDiscrimination_Threshold) then
               retrievedPhase(i) = phaseIsIce
            else
               retrievedPhase(i) = phaseIsUndetermined
            end if

        !
        ! Size determination
        !
            if(useSimpleReScheme) then
          !   This is the extinction-weighted size considering only the phase we've chosen
          !
               if(retrievedPhase(i) == phaseIsIce) then
                  retrievedSize(i) =
     1                  weight_by_extinction(ice_opticalThickness(i, :),
     2                                                    iceSize(i, :),
     3                  (1. - integratedLiquidFraction) * size_TauLimit)

               else if(retrievedPhase(i) == phaseIsLiquid) then
                  retrievedSize(i) =
     1               weight_by_extinction(liquid_opticalThickness(i, :),
     2                                                  waterSize(i, :),
     3                         integratedLiquidFraction * size_TauLimit)
               else
                  retrievedSize(i) = 0.
               end if
            else
               retrievedSize(i) =
     1          1.0e-06*retrieve_re(retrievedPhase(i), retrievedTau(i),
     2           obs_Refl_nir =
     3            compute_nir_reflectance(liquid_opticalThickness(i, :),
     4                                            waterSize(i, :)*1.0e6,
     5                                       ice_opticalThickness(i, :),
     6                                             iceSize(i, :)*1.0e6))
            end if
! Determine the cloud top temperature.
            retrievedCloudTopTemp(i) = compute_cloud_top_temp(
     1                                 retrievedCloudTopPressure(i),
     2                                 pressureLevels,
     3                                 temp)


! Compute the liquid cloud droplet number concentration
            if(retrievedCloudTopTemp(i) >= warmCloudTopTemperature .and.
     1              retrievedPhase(i) == phaseIsLiquid .and.
     2              retrievedSize(i) > 0.0) then

               retrievedLiqCDNC(i) = cdnc_liq_const
     1                             * sqrt(retrievedTau(i))
     2                             / sqrt(100.0*retrievedSize(i))**5 ! Need particle size in cm, should be provided as meters

               call cdnc_gcm(retrievedLiqCDNC_GCM(i), ! Output
     +                       retrievedCDNCFlag(i),
     +                       retrievedCloudTopPressure(i), ! Input
     1                       pressureLevels,
     2                       liquid_opticalThickness(i,:),
     3                       cdnc_gcm_in)

!        retrievedLiqCDNC_GCM(i) = cdnc_gcm(retrievedCloudTopPressure(i),
!     1                                     pressureLevels,
!     2                                     liquid_opticalThickness(i,:),
!     3                                     cdnc_gcm_in)

! Second check that retrievedCDNCFlag indicates that cdnc_gcm was successful
               if (retrievedCDNCFlag(i) <= 0.5) then ! Not successful
                  retrievedLiqCDNC(i) = R_UNDEF
                  retrievedLiqCDNC_GCM(i) = R_UNDEF
               end if
            else
               retrievedLiqCDNC(i) = R_UNDEF
               retrievedLiqCDNC_GCM(i) = R_UNDEF
               retrievedCDNCFlag(i)    = 0.0
            end if
         else
        !
        ! Values when we don't think there's a cloud.
        !
            retrievedCloudTopPressure(i) = R_UNDEF
            retrievedPhase(i) = phaseIsNone
            retrievedSize(i) = R_UNDEF
            retrievedTau(i) = R_UNDEF
            retrievedLiqCDNC(i)      = R_UNDEF
            retrievedLiqCDNC_GCM(i)  = R_UNDEF
            retrievedCloudTopTemp(i) = R_UNDEF
            retrievedCDNCFlag(i)     = 0.0
         end if
      end do
      where((retrievedSize(:) < 0.).and.(retrievedSize(:) /= R_UNDEF))
     1                              retrievedSize(:) = 1.0e-06*re_fill

    ! We use the ISCCP-derived CTP for low clouds, since the ISCCP simulator ICARUS
    !   mimics what MODIS does to first order.
    !   Of course, ISCCP cloud top pressures are in mb.
    !
         where(cloudMask(:) .and. retrievedCloudTopPressure(:) >
     1                                        CO2Slicing_PressureLimit)
     2    retrievedCloudTopPressure(:) = isccpCloudTopPressure * 100.

      end subroutine modis_L2_simulator_twoTaus
  !------------------------------------------------------------------------------------------------
  !
  ! MODIS simulator: provide a single optical thickness and the cloud ice and liquid contents;
  !   we'll partition this into ice and liquid optical thickness and call the full MODIS simulator
  !
      subroutine modis_L2_simulator_oneTau(
     1                           temp, pressureLayers, pressureLevels,
     2                           opticalThickness, cloudWater, cloudIce,
     3                           waterSize, iceSize,
     4                           isccpTau, isccpCloudTopPressure,
     +                           cdnc_gcm_in,
     5                           retrievedPhase,
     6                           retrievedCloudTopPressure,
     7                          retrievedTau, retrievedCDNCFlag,
     +                          retrievedSize,
     8                          retrievedCloudTopTemp, retrievedLiqCDNC,
     9                          retrievedLiqCDNC_GCM)

    ! Grid-mean quantities at layer centers,
    !   dimension nLayers
      real, dimension(:),    intent(in ) :: temp,            ! Temperature, K
     1                                      pressureLayers,  ! Pressure, Pa
     2                                      pressureLevels,  ! Pressure at layer edges, Pa (dimension nLayers + 1)
     3                                      cdnc_gcm_in      ! cm^-3

    ! Sub-column quantities
    !   dimension nLayers, nSubcols
      real, dimension(:, :), intent(in ) :: opticalThickness,  ! Layer optical thickness @ 0.67 microns
     1                                      cloudWater,        ! Cloud water content, arbitrary units
     2                                      cloudIce           ! Cloud water content, same units as cloudWater
      real, dimension(:, :), intent(in ) :: waterSize,         ! Cloud drop effective radius, microns
     1                                      iceSize            ! Cloud ice effective radius, microns

    ! Cloud properties retrieved from ISCCP using top_height = 1
    !    dimension nSubcols

      real, dimension(:),    intent(in ) :: isccpTau,             ! Column-integrated optical thickness
     1                                      isccpCloudTopPressure ! ISCCP-retrieved cloud top pressure (Pa)

    ! Properties retrieved by MODIS
    !   dimension nSubcols
      integer, dimension(:), intent(out) :: retrievedPhase             ! liquid/ice/other - integer
      real,    dimension(:), intent(out) :: retrievedCloudTopPressure, ! units of pressureLayers
     1                                      retrievedTau,              ! unitless
     2                                      retrievedSize,             ! microns (or whatever units
                                                                       !   waterSize and iceSize are supplied in)
     +                                     retrievedCDNCFlag,          ! unitless
     3                                     retrievedCloudTopTemp,      ! K
     4                                     retrievedLiqCDNC,           ! cm^-3
     5                                     retrievedLiqCDNC_GCM        ! cm^-3

    ! ---------------------------------------------------
    ! Local variables
      real,
     1 dimension(size(opticalThickness,1), size(opticalThickness,2)) ::
     2                                          liquid_opticalThickness,
     3                                             ice_opticalThickness,
     4                                                tauLiquidFraction

    ! ---------------------------------------------------

      where(cloudIce(:, :) <= 0.)
         tauLiquidFraction(:, :) = 1.
      elsewhere
         where (cloudWater(:, :) <= 0.)
            tauLiquidFraction(:, :) = 0.
         elsewhere
        !
        ! Geometic optics limit - tau as LWP/re  (proportional to LWC/re)
        !
            tauLiquidFraction(:, :) = (cloudWater(:, :)/waterSize(:, :))
     1                              / (cloudWater(:, :)/waterSize(:, :)
     2                               + cloudIce(:, :)
     3                               /(ice_density * iceSize(:, :)) )
         end where
      end where

      liquid_opticalThickness(:, :) = tauLiquidFraction(:, :)
     1                              * opticalThickness(:, :)
      ice_opticalThickness   (:, :) = opticalThickness(:, :)
     1                              - liquid_opticalThickness(:, :)

      call modis_L2_simulator_twoTaus(temp, pressureLayers,
     1                                pressureLevels,
     2                                liquid_opticalThickness,
     3                                ice_opticalThickness,
     4                                waterSize, iceSize,
     5                                isccpTau, isccpCloudTopPressure,
     +                                cdnc_gcm_in,
     6                                retrievedPhase,
     7                                retrievedCloudTopPressure,
     8                                retrievedTau, retrievedCDNCFlag,
     +                                retrievedSize,
     9                          retrievedCloudTopTemp, retrievedLiqCDNC,
     +                          retrievedLiqCDNC_GCM)


      end subroutine modis_L2_simulator_oneTau

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      subroutine modis_column(
     &     nPoints,
     &     nSubCols,
     &     phase,
     &     cloud_top_pressure,
     &     optical_thickness,
     &     cdnc_flag,
     &     particle_size,
     &     cloud_top_temp,
     &     cdnc_liq,
     &     cdnc_liq_gcm,
     &     Cloud_Fraction_Total_Mean,
     &     Cloud_Fraction_Water_Mean,
     &     Cloud_Fraction_Ice_Mean,
     &     Cloud_Fraction_High_Mean,
     &     Cloud_Fraction_Mid_Mean,
     &     Cloud_Fraction_Low_Mean,
     &     Optical_Thickness_Total_Mean,
     &     Optical_Thickness_Water_Mean,
     &     Optical_Thickness_Ice_Mean,
     &     Optical_Thickness_Total_MeanLog10,
     &     Optical_Thickness_Water_MeanLog10,
     &     Optical_Thickness_Ice_MeanLog10,
     &     Cloud_Particle_Size_Water_Mean,
     &     Cloud_Particle_Size_Ice_Mean,
     &     Cloud_Top_Pressure_Total_Mean,
     &     Liquid_Water_Path_Mean,
     &     Ice_Water_Path_Mean,
     &     Cloud_Fraction_Warm_Mean,
     &     Liq_CDNC_Mean,
     &     Liq_CDNC_GCM_Mean,
     &     Optical_Thickness_vs_Cloud_Top_Pressure,
     &     Optical_Thickness_vs_ReffIce,
     &     Optical_Thickness_vs_ReffLiq)

    ! INPUTS
      integer,intent(in) ::
     &     nPoints,             ! Number of horizontal gridpoints
     &     nSubCols             ! Number of subcolumns

      integer,intent(in), dimension(:,:) ::
     &     phase

      real,intent(in),dimension(:,:) ::
     &     cloud_top_pressure,
     &     optical_thickness,
     &     particle_size,
     &     cdnc_flag,
     &     cdnc_liq,
     &     cdnc_liq_gcm,
     &     cloud_top_temp


    ! OUTPUTS
      real,intent(inout),dimension(:)  ::
     &    Cloud_Fraction_Total_Mean,
     &    Cloud_Fraction_Water_Mean,
     &    Cloud_Fraction_Ice_Mean,
     &    Cloud_Fraction_High_Mean,
     &    Cloud_Fraction_Mid_Mean,
     &    Cloud_Fraction_Low_Mean,
     &    Optical_Thickness_Total_Mean,
     &    Optical_Thickness_Water_Mean,
     &    Optical_Thickness_Ice_Mean,
     &    Optical_Thickness_Total_MeanLog10,
     &    Optical_Thickness_Water_MeanLog10,
     &    Optical_Thickness_Ice_MeanLog10,
     &    Cloud_Particle_Size_Water_Mean,
     &    Cloud_Particle_Size_Ice_Mean,
     &    Cloud_Top_Pressure_Total_Mean,
     &    Liquid_Water_Path_Mean,
     &    Ice_Water_Path_Mean,
     &    Liq_CDNC_Mean,
     &    Liq_CDNC_GCM_Mean,
     &    Cloud_Fraction_Warm_Mean

      real,intent(inout),dimension(:,:,:) ::
     &    Optical_Thickness_vs_Cloud_Top_Pressure

      real,intent(inout),dimension(:,:,:) ::
     &    Optical_Thickness_vs_ReffIce

      real,intent(inout),dimension(:,:,:) ::
     &    Optical_Thickness_vs_ReffLiq

    ! LOCAL VARIABLES
      real, parameter ::
     &    LWP_conversion = 2./3. * 1000. ! MKS units

      integer :: i, j, NTH, NPH, NRI, NRL
      logical, dimension(nPoints,nSubCols) ::
     &     cloudMask,
     &     waterCloudMask,
     &     iceCloudMask,
     &     validRetrievalMask,
     &     warmCloudMask

      real,dimension(nPoints,nSubCols) ::
     &    tauWRK,ctpWRK,reffIceWRK,reffLiqWRK

! ########################################################################################
! Include only those pixels with successful retrievals in the statistics
! ########################################################################################
      validRetrievalMask(1:nPoints,1:nSubCols) =
     &                          particle_size(1:nPoints,1:nSubCols) > 0.

      cloudMask(1:nPoints,1:nSubCols) =
     &  phase(1:nPoints,1:nSubCols) /= phaseIsNone .and.
     &                          validRetrievalMask(1:nPoints,1:nSubCols)

      waterCloudMask(1:nPoints,1:nSubCols) =
     & phase(1:nPoints,1:nSubCols) == phaseIsLiquid .and.
     &                          validRetrievalMask(1:nPoints,1:nSubCols)

      iceCloudMask(1:nPoints,1:nSubCols)   =
     & phase(1:nPoints,1:nSubCols) == phaseIsIce .and.
     &                          validRetrievalMask(1:nPoints,1:nSubCols)

      warmCloudMask(1:nPoints,1:nSubCols) =
     &                            cdnc_flag(1:nPoints,1:nSubCols) >= 0.5

! ########################################################################################
! Use these as pixel counts at first
! ########################################################################################
      Cloud_Fraction_Total_Mean(1:nPoints) =
     &                              real(count(cloudMask,      dim = 2))
      Cloud_Fraction_Water_Mean(1:nPoints) =
     &                              real(count(waterCloudMask, dim = 2))
      Cloud_Fraction_Ice_Mean(1:nPoints)   =
     &                              real(count(iceCloudMask,   dim = 2))
      Cloud_Fraction_High_Mean(1:nPoints)  =
     &     real(count(cloudMask .and.
     &           cloud_top_pressure <= highCloudPressureLimit, dim = 2))
      Cloud_Fraction_Low_Mean(1:nPoints)   =
     &     real(count(cloudMask .and.
     &           cloud_top_pressure > lowCloudPressureLimit,  dim = 2))
!      Cloud_Fraction_Mid_Mean(1:nPoints)   =
!     &     Cloud_Fraction_Total_Mean(1:nPoints) -
!     &     Cloud_Fraction_High_Mean(1:nPoints) -
!     &     Cloud_Fraction_Low_Mean(1:nPoints)
! JSNC
! Do the checking for middle clouds explicitly
      Cloud_Fraction_Mid_Mean(:)  =
     1 real(count(cloudMask .and.
     2            cloud_top_pressure  > highCloudPressureLimit .and.
     3            cloud_top_pressure <= lowCloudPressureLimit, dim = 2))

      Cloud_Fraction_Warm_Mean(1:nPoints) =
     &                                 real(count(warmCloudMask, dim=2))

! ########################################################################################
! Compute mean optical thickness.
! ########################################################################################
      Optical_Thickness_Total_Mean(1:nPoints) =
     & sum(optical_thickness, mask = cloudMask,      dim = 2) /
     &                              Cloud_Fraction_Total_Mean(1:nPoints)
      Optical_Thickness_Water_Mean(1:nPoints) =
     & sum(optical_thickness, mask = waterCloudMask, dim = 2) /
     &                              Cloud_Fraction_Water_Mean(1:nPoints)
      Optical_Thickness_Ice_Mean(1:nPoints)   =
     & sum(optical_thickness, mask = iceCloudMask,   dim = 2) /
     &                                Cloud_Fraction_Ice_Mean(1:nPoints)

! ########################################################################################
! We take the absolute value of optical thickness here to satisfy compilers that complains
! when we evaluate the logarithm of a negative number, even though it's not included in
! the sum.
! ########################################################################################

      Optical_Thickness_Total_MeanLog10(1:nPoints) =
     & sum(log10(abs(optical_thickness)), mask = cloudMask, dim = 2)
     & / Cloud_Fraction_Total_Mean(1:nPoints)

      Optical_Thickness_Water_MeanLog10(1:nPoints) =
     & sum(log10(abs(optical_thickness)),mask = waterCloudMask,dim = 2)
     & / Cloud_Fraction_Water_Mean(1:nPoints)

      Optical_Thickness_Ice_MeanLog10(1:nPoints) =
     & sum(log10(abs(optical_thickness)), mask = iceCloudMask,dim = 2)
     & / Cloud_Fraction_Ice_Mean(1:nPoints)

      Cloud_Particle_Size_Water_Mean(1:nPoints) =
     & sum(particle_size, mask = waterCloudMask, dim = 2) /
     & Cloud_Fraction_Water_Mean(1:nPoints)

      Cloud_Particle_Size_Ice_Mean(1:nPoints) =
     & sum(particle_size, mask = iceCloudMask,   dim = 2) /
     & Cloud_Fraction_Ice_Mean(1:nPoints)

      Cloud_Top_Pressure_Total_Mean(1:nPoints) =
     & sum(cloud_top_pressure, mask = cloudMask, dim = 2) /
     & max(1, count(cloudMask, dim = 2))

      Liquid_Water_Path_Mean(1:nPoints) =
     & LWP_conversion*sum(particle_size*optical_thickness,
     &  mask=waterCloudMask,dim=2)/Cloud_Fraction_Water_Mean(1:nPoints)

      Ice_Water_Path_Mean(1:nPoints) =
     & LWP_conversion * ice_density*sum(particle_size*optical_thickness,
     & mask=iceCloudMask,dim = 2) /Cloud_Fraction_Ice_Mean(1:nPoints)

      Liq_CDNC_Mean(1:nPoints) =
     &                        sum(cdnc_liq, mask=warmCloudMask, dim = 2)
     &                      / Cloud_Fraction_Warm_Mean(1:nPoints)

      Liq_CDNC_GCM_Mean(1:nPoints) =
     &                    sum(cdnc_liq_gcm, mask=warmCloudMask, dim = 2)
     &                  / Cloud_Fraction_Warm_Mean(1:nPoints)

! ########################################################################################
! Normalize pixel counts to fraction.
! ########################################################################################
      Cloud_Fraction_High_Mean(1:nPoints)  =
     &    Cloud_Fraction_High_Mean(1:nPoints)  /nSubcols

      Cloud_Fraction_Mid_Mean(1:nPoints)   =
     &    Cloud_Fraction_Mid_Mean(1:nPoints)   /nSubcols

      Cloud_Fraction_Low_Mean(1:nPoints)   =
     &    Cloud_Fraction_Low_Mean(1:nPoints)   /nSubcols

      Cloud_Fraction_Total_Mean(1:nPoints) =
     &    Cloud_Fraction_Total_Mean(1:nPoints) /nSubcols

      Cloud_Fraction_Ice_Mean(1:nPoints)   =
     &    Cloud_Fraction_Ice_Mean(1:nPoints)   /nSubcols

      Cloud_Fraction_Water_Mean(1:nPoints) =
     &    Cloud_Fraction_Water_Mean(1:nPoints) /nSubcols

      Cloud_Fraction_Warm_Mean(1:nPoints)   =
     &    Cloud_Fraction_Warm_Mean(1:nPoints) / nSubcols

! ########################################################################################
! Set clear-scenes to undefined
! ########################################################################################
      where (Cloud_Fraction_Total_Mean == 0)
         Optical_Thickness_Total_Mean      = R_UNDEF
         Optical_Thickness_Total_MeanLog10 = R_UNDEF
         Cloud_Top_Pressure_Total_Mean     = R_UNDEF
      endwhere
      where (Cloud_Fraction_Water_Mean == 0)
         Optical_Thickness_Water_Mean      = R_UNDEF
         Optical_Thickness_Water_MeanLog10 = R_UNDEF
         Cloud_Particle_Size_Water_Mean    = R_UNDEF
         Liquid_Water_Path_Mean            = R_UNDEF
      endwhere
      where (Cloud_Fraction_Ice_Mean == 0)
         Optical_Thickness_Ice_Mean        = R_UNDEF
         Optical_Thickness_Ice_MeanLog10   = R_UNDEF
         Cloud_Particle_Size_Ice_Mean      = R_UNDEF
         Ice_Water_Path_Mean               = R_UNDEF
      endwhere
      where (Cloud_Fraction_Warm_Mean == 0)
         Liq_CDNC_Mean                     = R_UNDEF
         Liq_CDNC_GCM_Mean                 = R_UNDEF
      endwhere

      where (Cloud_Fraction_High_Mean == 0)
     &            Cloud_Fraction_High_Mean = R_UNDEF
      where (Cloud_Fraction_Mid_Mean == 0)
     &             Cloud_Fraction_Mid_Mean = R_UNDEF
      where (Cloud_Fraction_Low_Mean == 0)
     &             Cloud_Fraction_Low_Mean = R_UNDEF

! ########################################################################################
! Joint histogram
! ########################################################################################

! Loop over all points
       tauWRK(1:nPoints,1:nSubCols)  =
     &                           optical_thickness(1:nPoints,1:nSubCols)
       ctpWRK(1:nPoints,1:nSubCols)  =
     &                          cloud_top_pressure(1:nPoints,1:nSubCols)
       reffIceWRK(1:nPoints,1:nSubCols) =
     &                         merge(particle_size,R_UNDEF,iceCloudMask)
       reffLiqWRK(1:nPoints,1:nSubCols) =
     &                       merge(particle_size,R_UNDEF,waterCloudMask)

       NTH = numTauHistogramBins
       NPH = numPressureHistogramBins
       NRI = numMODISReffIceBins
       NRL = numMODISReffLiqBins

       do j=1,nPoints

        ! Fill clear and optically thin subcolumns with fill
          where(.not. cloudMask(j,1:nSubCols))
             tauWRK(j,1:nSubCols) = -999.
             ctpWRK(j,1:nSubCols) = -999.
          endwhere
        ! Joint histogram of tau/CTP
         call hist2D(tauWRK(j,1:nSubCols),ctpWRK(j,1:nSubCols),nSubCols,
     &               tauHistogramBoundaries,numTauHistogramBins,
     &               pressureHistogramBoundaries,
     &               numPressureHistogramBins,
     &           Optical_Thickness_vs_Cloud_Top_Pressure(j,1:NTH,1:NPH))

        ! Joint histogram of tau/ReffICE
         call hist2D(tauWRK(j,1:nSubCols),reffIceWrk(j,1:nSubCols),
     &               nSubCols,
     &               tauHistogramBoundaries,numTauHistogramBins,
     &               reffICE_binBounds,
     &               numMODISReffIceBins,
     &               Optical_Thickness_vs_ReffIce(j,1:NTH,1:NRI))

       ! Joint histogram of tau/ReffLIQ
         call hist2D(tauWRK(j,1:nSubCols),reffLiqWrk(j,1:nSubCols),
     &               nSubCols,
     &               tauHistogramBoundaries,numTauHistogramBins,
     &               reffLIQ_binBounds,
     &               numMODISReffLiqBins,
     &               Optical_Thickness_vs_ReffLiq(j,1:NTH,1:NRL))

      enddo

      Optical_Thickness_vs_Cloud_Top_Pressure(1:nPoints,1:NTH,1:NPH) =
     &    Optical_Thickness_vs_Cloud_Top_Pressure(1:nPoints,1:NTH,1:NPH)
     &   / nSubCols

      Optical_Thickness_vs_ReffIce(1:nPoints,1:NTH,1:NRI) =
     &  Optical_Thickness_vs_ReffIce(1:nPoints,1:NTH,1:NRI)/nSubCols

      Optical_Thickness_vs_ReffLiq(1:nPoints,1:NTH,1:NRL) =
     &  Optical_Thickness_vs_ReffLiq(1:nPoints,1:NTH,1:NRL)/nSubCols

      end subroutine modis_column

! ######################################################################################
      subroutine hist2D(var1,var2,npts,bin1,nbin1,bin2,nbin2,jointHist)
      implicit none

! INPUTS
      integer, intent(in) ::
     & npts, ! Number of data points to be sorted
     & nbin1, ! Number of bins in histogram direction 1
     & nbin2    ! Number of bins in histogram direction 2

      real,intent(in),dimension(npts) ::
     &  var1,  ! Variable 1 to be sorted into bins
     &  var2   ! variable 2 to be sorted into bins

      real,intent(in),dimension(nbin1+1) ::
     &  bin1     ! Histogram bin 1 boundaries

      real,intent(in),dimension(nbin2+1) ::
     &  bin2     ! Histogram bin 2 boundaries

! OUTPUTS
      real,intent(out),dimension(nbin1,nbin2) ::
     & jointHist

! LOCAL VARIABLES
      integer :: ij,ik

      do ij=2,nbin1+1
         do ik=2,nbin2+1
            jointHist(ij-1,ik-1)=count(var1 .ge. bin1(ij-1) .and.
     &                                  var1 .lt. bin1(ij) .and.
     &                                  var2 .ge. bin2(ik-1) .and.
     &                                  var2 .lt. bin2(ik))
        enddo
      enddo

      end subroutine hist2D

!------------------------------------------------------------------------------------------------
      subroutine modis_L3_simulator(phase, cloud_top_pressure,
     +                             optical_thickness, cdnc_flag,
     +                              particle_size,
     +                              cloud_top_temp, cdnc_liq,
     +                              cdnc_liq_gcm,
     2                              Cloud_Fraction_Total_Mean,
     3                              Cloud_Fraction_Water_Mean,
     4                              Cloud_Fraction_Ice_Mean,
     5                              Cloud_Fraction_High_Mean,
     6                              Cloud_Fraction_Mid_Mean,
     7                              Cloud_Fraction_Low_Mean,
     8                              Optical_Thickness_Total_Mean,
     9                              Optical_Thickness_Water_Mean,
     1                              Optical_Thickness_Ice_Mean,
     2                              Optical_Thickness_Total_MeanLog10,
     3                              Optical_Thickness_Water_MeanLog10,
     4                              Optical_Thickness_Ice_MeanLog10,
     5                              Cloud_Particle_Size_Water_Mean,
     6                              Cloud_Particle_Size_Ice_Mean,
     7                              Cloud_Top_Pressure_Total_Mean,
     8                              Liquid_Water_Path_Mean,
     9                              Ice_Water_Path_Mean,
     +                              Cloud_Fraction_Warm_Mean,
     +                              Liq_CDNC_Mean,
     +                              Liq_CDNC_GCM_Mean,
     1                          Optical_Thickness_vs_Cloud_Top_Pressure)

    !
    ! Inputs; dimension nPoints, nSubcols
    !

      integer, dimension(:, :),   intent(in)  :: phase
      real,    dimension(:, :),   intent(in)  :: cloud_top_pressure,
     1                                           optical_thickness,
     +                                           cdnc_flag,
     2                                           particle_size,
     3                                           cloud_top_temp,
     4                                           cdnc_liq,
     5                                           cdnc_liq_gcm

    !
    ! Outputs; dimension nPoints
    !

      real,    dimension(:),      intent(out) ::
     1  Cloud_Fraction_Total_Mean, Cloud_Fraction_Water_Mean,
     2  Cloud_Fraction_Ice_Mean,   Cloud_Fraction_High_Mean,
     3  Cloud_Fraction_Mid_Mean,   Cloud_Fraction_Low_Mean,
     4  Optical_Thickness_Total_Mean,    Optical_Thickness_Water_Mean,
     5  Optical_Thickness_Ice_Mean, Optical_Thickness_Total_MeanLog10,
     6  Optical_Thickness_Water_MeanLog10,
     7  Optical_Thickness_Ice_MeanLog10,
     8  Cloud_Particle_Size_Water_Mean,  Cloud_Particle_Size_Ice_Mean,
     9  Cloud_Top_Pressure_Total_Mean,
     1  Liquid_Water_Path_Mean,          Ice_Water_Path_Mean,
     2  Liq_CDNC_Mean,Liq_CDNC_GCM_Mean,
     3  Cloud_Fraction_Warm_Mean

    ! tau/ctp histogram; dimensions nPoints, numTauHistogramBins , numPressureHistogramBins
      real,    dimension(:, :, :), intent(out) ::
     1                    Optical_Thickness_vs_Cloud_Top_Pressure

    ! ---------------------------
    ! Local variables
    !
      real, parameter :: LWP_conversion = 2./3. * 1000. ! MKS units
      integer :: i, j
      integer :: nPoints, nSubcols
      logical, dimension(size(phase, 1), size(phase, 2)) ::
     1      cloudMask, waterCloudMask, iceCloudMask, validRetrievalMask,
     2      warmCloudMask
      logical,
     1 dimension(size(phase,1), size(phase,2), numTauHistogramBins) ::
     2                                                          tauMask
      logical,
     1 dimension(size(phase,1),size(phase,2),
     2                                    numPressureHistogramBins) ::
     3                                                     pressureMask
    ! ---------------------------

      nPoints  = size(phase, 1)
      nSubcols = size(phase, 2)
    !
    ! Array conformance checks
    !

      if(any( (/ size(cloud_top_pressure, 1),
     +           size(cdnc_flag, 1),
     1           size(optical_thickness, 1),
     2           size(particle_size, 1),
     3           size(Cloud_Fraction_Total_Mean),
     4           size(Cloud_Fraction_Water_Mean),
     5           size(Cloud_Fraction_Ice_Mean),
     6           size(Cloud_Fraction_High_Mean),
     7           size(Cloud_Fraction_Mid_Mean),
     8           size(Cloud_Fraction_Low_Mean),
     9           size(Optical_Thickness_Total_Mean),
     1           size(Optical_Thickness_Water_Mean),
     2           size(Optical_Thickness_Ice_Mean),
     3           size(Optical_Thickness_Total_MeanLog10),
     4           size(Optical_Thickness_Water_MeanLog10),
     5           size(Optical_Thickness_Ice_MeanLog10),
     6           size(Cloud_Particle_Size_Water_Mean),
     7           size(Cloud_Particle_Size_Ice_Mean),
     8           size(Cloud_Top_Pressure_Total_Mean),
     9           size(Liquid_Water_Path_Mean),
     +           size(Liq_CDNC_Mean),
     +           size(Liq_CDNC_GCM_Mean),
     +           size(Cloud_Fraction_Warm_Mean),
     1           size(Ice_Water_Path_Mean) /) /= nPoints))
     2  call complain_and_die("L3 arrays have wrong number of grids")
      if(any( (/ size(cloud_top_pressure, 2),
     1           size(optical_thickness, 2),
     2           size(particle_size, 2) /)  /= nSubcols))
     3 call complain_and_die("L3 arrays have wrong number of subcols")


    !
    ! Include only those pixels with successful retrievals in the statistics
    !
      validRetrievalMask(:, :) = particle_size(:, :) > 0.
      cloudMask      = phase(:, :)
     1               /= phaseIsNone   .and. validRetrievalMask(:, :)
      waterCloudMask = phase(:, :)
     1               == phaseIsLiquid .and. validRetrievalMask(:, :)
      iceCloudMask   = phase(:, :)
     1               == phaseIsIce    .and. validRetrievalMask(:, :)

      warmCloudMask = cdnc_flag(:,:) >= 0.5

    !
    ! Use these as pixel counts at first
    !

      Cloud_Fraction_Total_Mean(:) =
     1                              real(count(cloudMask,      dim = 2))
      Cloud_Fraction_Water_Mean(:) =
     1                              real(count(waterCloudMask, dim = 2))
      Cloud_Fraction_Ice_Mean(:)   =
     1                              real(count(iceCloudMask,   dim = 2))

      Cloud_Fraction_High_Mean(:) =
     1  real(count(cloudMask .and. cloud_top_pressure
     2                              <= highCloudPressureLimit, dim = 2))
      Cloud_Fraction_Low_Mean(:)  =
     1  real(count(cloudMask .and. cloud_top_pressure
     2                              >  lowCloudPressureLimit,  dim = 2))
! JSNC
! Do the checking for middle clouds explicitly
      Cloud_Fraction_Mid_Mean(:)  =
     1 real(count(cloudMask .and.
     2            cloud_top_pressure  > highCloudPressureLimit .and.
     3            cloud_top_pressure <= lowCloudPressureLimit, dim = 2))
!      Cloud_Fraction_Mid_Mean(:)  = Cloud_Fraction_Total_Mean(:)
!     1                            - Cloud_Fraction_High_Mean(:)
!     2                            - Cloud_Fraction_Low_Mean(:)
      Cloud_Fraction_Warm_Mean(:) = real(count(warmCloudMask, dim=2))
      where (Cloud_Fraction_Warm_Mean   == 0)
     1                                  Cloud_Fraction_Warm_Mean   = -1.

    !
    ! Don't want to divide by 0, even though the sums will be 0 where the pixel counts are 0.
    !
      where (Cloud_Fraction_Total_Mean == 0)
     1                                   Cloud_Fraction_Total_Mean = -1.
      where (Cloud_Fraction_Water_Mean == 0)
     1                                   Cloud_Fraction_Water_Mean = -1.
      where (Cloud_Fraction_Ice_Mean   == 0)
     1                                   Cloud_Fraction_Ice_Mean   = -1.

      Optical_Thickness_Total_Mean =
     1    sum(optical_thickness, mask = cloudMask,      dim = 2)
     2                                    / Cloud_Fraction_Total_Mean(:)
      Optical_Thickness_Water_Mean =
     1    sum(optical_thickness, mask = waterCloudMask, dim = 2)
     2                                    / Cloud_Fraction_Water_Mean(:)
      Optical_Thickness_Ice_Mean   =
     1    sum(optical_thickness, mask = iceCloudMask,   dim = 2)
     2                                      / Cloud_Fraction_Ice_Mean(:)

    ! We take the absolute value of optical thickness here to satisfy compilers that complains when we
    !   evaluate the logarithm of a negative number, even though it's not included in the sum.
      Optical_Thickness_Total_MeanLog10 =
     1   sum(log10(abs(optical_thickness)), mask = cloudMask, dim = 2)
     2                                   / Cloud_Fraction_Total_Mean(:)
      Optical_Thickness_Water_MeanLog10 =
     1 sum(log10(abs(optical_thickness)),mask = waterCloudMask, dim = 2)
     2                                    / Cloud_Fraction_Water_Mean(:)

      Optical_Thickness_Ice_MeanLog10   =
     1  sum(log10(abs(optical_thickness)), mask = iceCloudMask, dim = 2)
     2                                      / Cloud_Fraction_Ice_Mean(:)

      Cloud_Particle_Size_Water_Mean =
     1                sum(particle_size, mask = waterCloudMask, dim = 2)
     2                                    / Cloud_Fraction_Water_Mean(:)
      Cloud_Particle_Size_Ice_Mean   =
     1                sum(particle_size, mask = iceCloudMask,   dim = 2)
     2                                      / Cloud_Fraction_Ice_Mean(:)

      Cloud_Top_Pressure_Total_Mean =
     1                sum(cloud_top_pressure, mask = cloudMask, dim = 2)
     2                               / max(1, count(cloudMask, dim = 2))

      Liquid_Water_Path_Mean = LWP_conversion
     1 *sum(
     2   particle_size*optical_thickness,mask = waterCloudMask, dim = 2)
     3                                    / Cloud_Fraction_Water_Mean(:)
      Ice_Water_Path_Mean    = LWP_conversion * ice_density
     1 * sum(
     2    particle_size*optical_thickness, mask = iceCloudMask, dim = 2)
     3                                      / Cloud_Fraction_Ice_Mean(:)

      Liq_CDNC_Mean(:) = sum(cdnc_liq, mask=warmCloudMask, dim = 2)
     2                                    / Cloud_Fraction_Warm_Mean(:)

      Liq_CDNC_GCM_Mean(:) =
     1                   sum(cdnc_liq_gcm, mask=warmCloudMask, dim = 2)
     2                                    / Cloud_Fraction_Warm_Mean(:)

    !
    ! Normalize pixel counts to fraction
    !   The first three cloud fractions have been set to -1 in cloud-free areas, so set those places to 0.
    !
      Cloud_Fraction_Total_Mean(:) = max(0.,Cloud_Fraction_Total_Mean(:)
     1                             / nSubcols)
      Cloud_Fraction_Water_Mean(:) = max(0.,Cloud_Fraction_Water_Mean(:)
     1                             / nSubcols)
      Cloud_Fraction_Ice_Mean(:)   = max(0.,Cloud_Fraction_Ice_Mean(:)
     1                             / nSubcols)
      Cloud_Fraction_Warm_Mean(:)   = max(0.,Cloud_Fraction_Warm_Mean(:)
     1                             / nSubcols)

      Cloud_Fraction_High_Mean(:)  = Cloud_Fraction_High_Mean(:)
     1                             / nSubcols
      Cloud_Fraction_Mid_Mean(:)   = Cloud_Fraction_Mid_Mean(:)
     1                             / nSubcols
      Cloud_Fraction_Low_Mean(:)   = Cloud_Fraction_Low_Mean(:)
     1                             / nSubcols

    ! ----
    ! Joint histogram
    !
      do i = 1, numTauHistogramBins
         where(cloudMask(:, :))
            tauMask(:, :, i) =
     1        optical_thickness(:, :) >= tauHistogramBoundaries(i) .and.
     2            optical_thickness(:, :) <  tauHistogramBoundaries(i+1)
         elsewhere
            tauMask(:, :, i) = .false.
         end where
      end do

      do i = 1, numPressureHistogramBins
         where(cloudMask(:, :))
            pressureMask(:, :, i) =
     1  cloud_top_pressure(:, :) >= pressureHistogramBoundaries(i) .and.
     2      cloud_top_pressure(:, :) <  pressureHistogramBoundaries(i+1)
         elsewhere
            pressureMask(:, :, i) = .false.
         end where
      end do

      do i = 1, numPressureHistogramBins
         do j = 1, numTauHistogramBins
            Optical_Thickness_vs_Cloud_Top_Pressure(:, j, i) =
     1       real(count(tauMask(:, :, j) .and. pressureMask(:, :, i),
     2                                                      dim = 2))
     3     / real(nSubcols)
         end do
      end do

      end subroutine modis_L3_simulator
  !------------------------------------------------------------------------------------------------
      function cloud_top_pressure(tauIncrement, pressure, tauLimit)
      real, dimension(:), intent(in) :: tauIncrement, pressure
      real,               intent(in) :: tauLimit
      real                           :: cloud_top_pressure
    !
    ! Find the extinction-weighted pressure. Assume that pressure varies linearly between
    !   layers and use the trapezoidal rule.
    !

      real :: deltaX, totalTau, totalProduct
      integer :: i

      totalTau = 0.; totalProduct = 0.
      do i = 2, size(tauIncrement)
         if(totalTau + tauIncrement(i) > tauLimit) then
            deltaX = tauLimit - totalTau
            totalTau = totalTau + deltaX
        !
        ! Result for trapezoidal rule when you take less than a full step
        !   tauIncrement is a layer-integrated value
        !
            totalProduct = totalProduct
     1                   + pressure(i-1) * deltaX
     2                   + (pressure(i) - pressure(i-1))
     3                    * deltaX**2/(2. * tauIncrement(i))
         else
            totalTau =     totalTau     + tauIncrement(i)
            totalProduct = totalProduct
     1                   + tauIncrement(i)
     2                    * (pressure(i) + pressure(i-1)) / 2.
         end if
         if(totalTau >= tauLimit) exit
      end do
      cloud_top_pressure = totalProduct/totalTau
      end function cloud_top_pressure
  !------------------------------------------------------------------------------------------------
      function compute_cloud_top_temp(cldTopPressure, pressure, temp)
      real, dimension(:), intent(in) :: pressure
      real, dimension(:), intent(in) :: temp
      real,               intent(in) :: cldTopPressure
      real                           :: compute_cloud_top_temp
    !
    ! Find the atmospheric temperature that matches the cloud top temperature.
    !

          integer :: i

      compute_cloud_top_temp = -999.9
      do i = 1, size(temp)
         if ((cldTopPressure >= pressure(i)) .AND.
     1       (cldTopPressure < pressure(i+1))) then
            compute_cloud_top_temp = temp(i)
         end if
      end do ! i
      if (compute_cloud_top_temp == -999.9) then
	 call XIT("compute_cloud_top_temp",-1)
      end if

      end function compute_cloud_top_temp

  !------------------------------------------------------------------------------------------------
      subroutine cdnc_gcm(cdnc_out,
     +                    cdnc_flag,
     +                    cldTopPressure,
     +                    pressure,
     +                    liq_tau,
     +                    cdnc_in)

      real,               intent(out) :: cdnc_out
      real,               intent(out) :: cdnc_flag
      real, dimension(:), intent(in) :: pressure
      real, dimension(:), intent(in) :: cdnc_in, liq_tau
      real,               intent(in) :: cldTopPressure

    !
    ! Find the liquid cloud CDNC by computing the weighted mean from cloud top to surface
    !

      integer :: i, i_cldtop, nz
      real    :: sum_cdnc, sum_dp, dp

      cdnc_out = -999.9
      nz       = size(cdnc_in)

    ! Find the level which contains the cloud top
      i_cldtop = -999

      do i = 1, nz
         if ((cldTopPressure >= pressure(i)) .AND.
     1       (cldTopPressure < pressure(i+1))) then
            i_cldtop = i
         end if
      end do ! i
      if (i_cldtop == -999) then
	 call XIT("cdnc_gcm",-1)
      end if

    ! Now compute the weighted mean CDNC between the cloud top and surface
      sum_cdnc = 0.0
      sum_dp   = 0.0

      do i = i_cldtop, nz
         dp = pressure(i+1)-pressure(i)
         if (liq_tau(i) > 0.0) then
            sum_cdnc = sum_cdnc + cdnc_in(i)*dp
            sum_dp   = sum_dp   + dp
         end if
      end do
      if (sum_dp > 0.0) then
         cdnc_out = sum_cdnc/sum_dp
         cdnc_flag = 1.0
      else
         cdnc_flag = 0.0
!	 call XIT("cdnc_gcm",-2)
      end if

      return
      end subroutine cdnc_gcm
  !------------------------------------------------------------------------------------------------
      function weight_by_extinction(tauIncrement, f, tauLimit)
      real, dimension(:), intent(in) :: tauIncrement, f
      real,               intent(in) :: tauLimit
      real                           :: weight_by_extinction
    !
    ! Find the extinction-weighted value of f(tau), assuming constant f within each layer
    !

      real    :: deltaX, totalTau, totalProduct
      integer :: i

      totalTau = 0.; totalProduct = 0.
      do i = 1, size(tauIncrement)
         if(totalTau + tauIncrement(i) > tauLimit) then
            deltaX       = tauLimit - totalTau
            totalTau     = totalTau     + deltaX
            totalProduct = totalProduct + deltaX * f(i)
         else
            totalTau     = totalTau     + tauIncrement(i)
            totalProduct = totalProduct + tauIncrement(i) * f(i)
         end if
         if(totalTau >= tauLimit) exit
      end do
      weight_by_extinction = totalProduct/totalTau
      end function weight_by_extinction
  !------------------------------------------------------------------------------------------------
      pure function compute_nir_reflectance(water_tau, water_size,
     1                                                ice_tau, ice_size)
      real, dimension(:), intent(in) :: water_tau, water_size, ice_tau,
     1                                  ice_size
      real                           :: compute_nir_reflectance

      real, dimension(size(water_tau)) :: water_g, water_w0, ice_g,
     1                                    ice_w0, tau, g, w0
    !----------------------------------------
      water_g(:)  = get_g_nir(  phaseIsLiquid, water_size)
      water_w0(:) = get_ssa_nir(phaseIsLiquid, water_size)
      ice_g(:)    = get_g_nir(  phaseIsIce,    ice_size)
      ice_w0(:)   = get_ssa_nir(phaseIsIce,    ice_size)
    !
    ! Combine ice and water optical properties
    !
      g(:) = 0; w0(:) = 0.
      tau(:) = ice_tau(:) + water_tau(:)
      where (tau(:) > 0)
         g(:)  = (water_tau(:) * water_g(:) + ice_tau(:) * ice_g(:))
     1         / tau(:)
         w0(:) = (water_tau(:) * water_g(:) * water_w0(:)
     1            + ice_tau(:) * ice_g(:) * ice_w0(:))
     2         / (g(:) * tau(:))
      end where

      compute_nir_reflectance = compute_toa_reflectace(tau, g, w0)
      end function compute_nir_reflectance
  !------------------------------------------------------------------------------------------------
  ! Retreivals
  !------------------------------------------------------------------------------------------------
      elemental function retrieve_re (phase, tau, obs_Refl_nir)
      integer, intent(in) :: phase
      real,    intent(in) :: tau, obs_Refl_nir
      real                :: retrieve_re
      !
      ! Finds the re that produces the minimum mis-match between predicted and observed reflectance in
      !   MODIS band 7 (near IR)
      ! Uses
      !  fits for asymmetry parameter g(re) and single scattering albedo w0(re) based on MODIS tables
      !  two-stream for layer reflectance and transmittance as a function of optical thickness tau, g, and w0
      !  adding-doubling for total reflectance
      !
      !
      !
      ! Local variables
      !
      real, parameter :: min_distance_to_boundary = 0.01
      real    :: re_min, re_max, delta_re
      integer :: i

      real, dimension(num_trial_res) :: trial_re, g, w0,
     1                                  predicted_Refl_nir
      ! --------------------------

      if(any(phase == (/ phaseIsLiquid, phaseIsUndetermined,
     1                                              phaseIsIce /))) then
         if (phase == phaseIsLiquid .OR.
     1                                phase == phaseIsUndetermined) then
            re_min = re_water_min
            re_max = re_water_max
            trial_re(:) = trial_re_w
            g(:)   = g_w(:)
            w0(:)  = w0_w(:)
         else
            re_min = re_ice_min
            re_max = re_ice_max
            trial_re(:) = trial_re_i
            g(:)   = g_i(:)
            w0(:)  = w0_i(:)
         end if
      !
      ! 1st attempt at index: w/coarse re resolution
      !
         predicted_Refl_nir(:) =
     1                          two_stream_reflectance(tau, g(:), w0(:))

         retrieve_re =
     1                interpolate_to_min(trial_re(:),
     2                              predicted_Refl_nir(:), obs_Refl_nir)

      else
         retrieve_re = re_fill
      end if

      end function retrieve_re
  ! --------------------------------------------
      pure function interpolate_to_min(x, y, yobs)
      real, dimension(:), intent(in) :: x, y
      real,               intent(in) :: yobs
      real                           :: interpolate_to_min
    !
    ! Given a set of values of y as y(x), find the value of x that minimizes abs(y - yobs)
    !   y must be monotonic in x
    !
      real, dimension(size(x)) :: diff
      integer                  :: nPoints, minDiffLoc, lowerBound,
     1                            upperBound
      real                     :: epsloc
    ! ---------------------------------'
      epsloc = 1.0E-10
      nPoints = size(y)
      diff(:) = y(:) - yobs
      minDiffLoc = minloc(abs(diff), dim = 1)

      if(minDiffLoc == 1) then
         lowerBound = minDiffLoc
         upperBound = minDiffLoc + 1
      else if(minDiffLoc == nPoints) then
         lowerBound = minDiffLoc - 1
         upperBound = minDiffLoc
      else
         if(diff(minDiffLoc-1) * diff(minDiffLoc) < 0) then
            lowerBound = minDiffLoc-1
            upperBound = minDiffLoc
         else
            lowerBound = minDiffLoc
            upperBound = minDiffLoc + 1
         end if
      end if

! JNSC
      if(diff(lowerBound) * diff(upperBound) < 0.0) then
      !
      ! Interpolate the root position linearly if we bracket the root
      !
         interpolate_to_min = x(upperBound)
     1                      - diff(upperBound)
     2                      * (x(upperBound) - x(lowerBound))
     3                       / (diff(upperBound) - diff(lowerBound))
      elseif (diff(lowerBound) < epsloc) then
         interpolate_to_min = x(lowerBound)
      elseif (diff(upperBound) < epsloc) then
         interpolate_to_min = x(upperBound)
      else
         interpolate_to_min = re_fill
      end if

      end function interpolate_to_min
  ! --------------------------------------------
  ! Optical properties
  ! --------------------------------------------
      elemental function get_g_nir (phase, re)
    !
    ! Polynomial fit for asummetry parameter g in MODIS band 7 (near IR) as a function
    !   of size for ice and water
    ! Fits from Steve Platnick
    !

      integer, intent(in) :: phase
      real,    intent(in) :: re
      real :: get_g_nir

      real, dimension(3), parameter ::
     & ice_coefficients         = (/ 0.7490, 6.5153e-3, -5.4136e-5 /),
     & small_water_coefficients = (/ 1.0364, -8.8800e-2, 7.0000e-3 /)

      real, dimension(4), parameter ::
     & big_water_coefficients   = (/ 0.6035, 2.8993e-2,
     &                              -1.1051e-3, 1.5134e-5 /)

    ! approx. fits from MODIS Collection 6 LUT scattering calculations for 3.7 µm channel size retrievals
      if(phase == phaseIsLiquid) then
         if(re < 7.) then
            get_g_nir = fit_to_quadratic(re, small_water_coefficients)
            if(re < re_water_min) get_g_nir =
     &          fit_to_quadratic(re_water_min, small_water_coefficients)
         else
            get_g_nir = fit_to_cubic(re, big_water_coefficients)
            if(re > re_water_max) get_g_nir =
     &                fit_to_cubic(re_water_max, big_water_coefficients)
         end if
      else
         get_g_nir = fit_to_quadratic(re, ice_coefficients)
         if(re < re_ice_min)
     1        get_g_nir = fit_to_quadratic(re_ice_min, ice_coefficients)
         if(re > re_ice_max)
     2        get_g_nir = fit_to_quadratic(re_ice_max, ice_coefficients)
      end if

      end function get_g_nir

  ! --------------------------------------------
      elemental function get_ssa_nir (phase, re)
      integer, intent(in) :: phase
      real,    intent(in) :: re
      real                :: get_ssa_nir
        !
        ! Polynomial fit for single scattering albedo in MODIS band 7 (near IR) as a function
        !   of size for ice and water
        ! Fits from Steve Platnick
        !

      real, dimension(4), parameter ::
     & ice_coefficients   = (/0.9625, -1.8069e-2, 3.3281e-4,-2.2865e-6/)
      real, dimension(3), parameter ::
     & water_coefficients = (/1.0044, -1.1397e-2, 1.3300e-4/)

        ! approx. fits from MODIS Collection 6 LUT scattering calculations
      if(phase == phaseIsLiquid) then
         get_ssa_nir = fit_to_quadratic(re, water_coefficients)
         if(re < re_water_min) get_ssa_nir =
     1               fit_to_quadratic(re_water_min, water_coefficients)
         if(re > re_water_max) get_ssa_nir =
     1               fit_to_quadratic(re_water_max, water_coefficients)
      else
         get_ssa_nir = fit_to_cubic(re, ice_coefficients)
         if(re < re_ice_min) get_ssa_nir =
     1                       fit_to_cubic(re_ice_min, ice_coefficients)
         if(re > re_ice_max) get_ssa_nir =
     1                       fit_to_cubic(re_ice_max, ice_coefficients)
      end if

      end function get_ssa_nir
   ! --------------------------------------------
      pure function fit_to_cubic(x, coefficients)
      real,               intent(in) :: x
      real, dimension(:), intent(in) :: coefficients
      real                           :: fit_to_cubic


      fit_to_cubic = coefficients(1)
     1             + x * (coefficients(2)
     2              + x * (coefficients(3) + x * coefficients(4)))
      end function fit_to_cubic
   ! --------------------------------------------
      pure function fit_to_quadratic(x, coefficients)
      real,               intent(in) :: x
      real, dimension(:), intent(in) :: coefficients
      real                           :: fit_to_quadratic


      fit_to_quadratic = coefficients(1)
     1                 + x * (coefficients(2)
     2                  + x * (coefficients(3)))
      end function fit_to_quadratic
  ! --------------------------------------------
  ! Radiative transfer
  ! --------------------------------------------
      pure function compute_toa_reflectace(tau, g, w0)
      real, dimension(:), intent(in) :: tau, g, w0
      real                           :: compute_toa_reflectace

      logical, dimension(size(tau))         :: cloudMask
      integer, dimension(count(tau(:) > 0)) :: cloudIndicies
      real,    dimension(count(tau(:) > 0)) :: Refl,     Trans
      real                                  :: Refl_tot, Trans_tot
      integer                               :: i
    ! ---------------------------------------
    !
    ! This wrapper reports reflectance only and strips out non-cloudy elements from the calculation
    !
      cloudMask = tau(:) > 0.
      cloudIndicies =
     1        pack((/ (i, i = 1, size(tau)) /), mask = cloudMask)
      do i = 1, size(cloudIndicies)
         call two_stream(tau(cloudIndicies(i)), g(cloudIndicies(i)),
     1                   w0(cloudIndicies(i)), Refl(i), Trans(i))
      end do

      call adding_doubling(Refl(:), Trans(:), Refl_tot, Trans_tot)

      compute_toa_reflectace = Refl_tot

      end function compute_toa_reflectace
  ! --------------------------------------------
      pure subroutine two_stream(tauint, gint, w0int, ref, tra)
      real, intent(in)  :: tauint, gint, w0int
      real, intent(out) :: ref, tra
    !
    ! Compute reflectance in a single layer using the two stream approximation
    !   The code itself is from Lazaros Oreopoulos via Steve Platnick
    !
    ! ------------------------
    ! Local variables
    !   for delta Eddington code
    !   xmu, gamma3, and gamma4 only used for collimated beam approximation (i.e., beam=1)
      integer, parameter :: beam = 2
      real,    parameter :: xmu = 0.866, minConservativeW0 = 0.9999999
      real :: tau, w0, g, f, gamma1, gamma2, gamma3, gamma4,
     1        rh, a1, a2, rk, r1, r2, r3, r4, r5, t1, t2, t3,
     2        t4, t5, beta, e1, e2, ef1, ef2, den, th

    !
    ! Compute reflectance and transmittance in a single layer using the two stream approximation
    !   The code itself is from Lazaros Oreopoulos via Steve Platnick
    !

      f   = gint**2
      tau = (1 - w0int * f) * tauint
      w0  = (1 - f) * w0int / (1 - w0int * f)
      g   = (gint - f) / (1 - f)

    ! delta-Eddington (Joseph et al. 1976)
      gamma1 =  (7 - w0* (4 + 3 * g)) / 4.0
      gamma2 = -(1 - w0* (4 - 3 * g)) / 4.0
      gamma3 =  (2 - 3*g*xmu) / 4.0
      gamma4 =   1 - gamma3

      if (w0int > minConservativeW0) then
      ! Conservative scattering
         if (beam == 1) then
            rh = (gamma1*tau+(gamma3-gamma1*xmu)*(1-exp(-tau/xmu)))
            ref = rh / (1 + gamma1 * tau)
            tra = 1 - ref
         else if(beam == 2) then
            ref = gamma1*tau/(1 + gamma1*tau)
            tra = 1 - ref
         endif
      else
      ! Non-conservative scattering
         a1 = gamma1 * gamma4 + gamma2 * gamma3
         a2 = gamma1 * gamma3 + gamma2 * gamma4

         rk = sqrt(gamma1**2 - gamma2**2)

         r1 = (1 - rk * xmu) * (a2 + rk * gamma3)
         r2 = (1 + rk * xmu) * (a2 - rk * gamma3)
         r3 = 2 * rk *(gamma3 - a2 * xmu)
         r4 = (1 - (rk * xmu)**2) * (rk + gamma1)
         r5 = (1 - (rk * xmu)**2) * (rk - gamma1)

         t1 = (1 + rk * xmu) * (a1 + rk * gamma4)
         t2 = (1 - rk * xmu) * (a1 - rk * gamma4)
         t3 = 2 * rk * (gamma4 + a1 * xmu)
         t4 = r4
         t5 = r5

         beta = -r5 / r4

         e1 = min(rk * tau, 500.)
         e2 = min(tau / xmu, 500.)

         if (beam == 1) then
            den = r4 * exp(e1) + r5 * exp(-e1)
            ref  = w0*(r1*exp(e1)-r2*exp(-e1)-r3*exp(-e2))/den
            den = t4 * exp(e1) + t5 * exp(-e1)
            th  = exp(-e2)
            tra = th-th*w0*(t1*exp(e1)-t2*exp(-e1)-t3*exp(e2))/den
         elseif (beam == 2) then
            ef1 = exp(-e1)
            ef2 = exp(-2*e1)
            ref = (gamma2*(1-ef2))/((rk+gamma1)*(1-beta*ef2))
            tra = (2*rk*ef1)/((rk+gamma1)*(1-beta*ef2))
         endif
      end if
      end subroutine two_stream
  ! --------------------------------------------------
      elemental function two_stream_reflectance(tauint, gint, w0int)
      real, intent(in) :: tauint, gint, w0int
      real             :: two_stream_reflectance
    !
    ! Compute reflectance in a single layer using the two stream approximation
    !   The code itself is from Lazaros Oreopoulos via Steve Platnick
    !
    ! ------------------------
    ! Local variables
    !   for delta Eddington code
    !   xmu, gamma3, and gamma4 only used for collimated beam approximation (i.e., beam=1)
      integer, parameter :: beam = 2
      real,    parameter :: xmu = 0.866, minConservativeW0 = 0.9999999
      real :: tau, w0, g, f, gamma1, gamma2, gamma3, gamma4,
     1        rh, a1, a2, rk, r1, r2, r3, r4, r5, t1, t2, t3, t4, t5,
     2        beta, e1, e2, ef1, ef2, den

    ! ------------------------

      f   = gint**2
      tau = (1 - w0int * f) * tauint
      w0  = (1 - f) * w0int / (1 - w0int * f)
      g   = (gint - f) / (1 - f)

    ! delta-Eddington (Joseph et al. 1976)
      gamma1 =  (7 - w0* (4 + 3 * g)) / 4.0
      gamma2 = -(1 - w0* (4 - 3 * g)) / 4.0
      gamma3 =  (2 - 3*g*xmu) / 4.0
      gamma4 =   1 - gamma3

      if (w0int > minConservativeW0) then
      ! Conservative scattering
         if (beam == 1) then
            rh = (gamma1*tau+(gamma3-gamma1*xmu)*(1-exp(-tau/xmu)))
            two_stream_reflectance = rh / (1 + gamma1 * tau)
         elseif (beam == 2) then
            two_stream_reflectance = gamma1*tau/(1 + gamma1*tau)
         endif

      else                      !

        ! Non-conservative scattering
         a1 = gamma1 * gamma4 + gamma2 * gamma3
         a2 = gamma1 * gamma3 + gamma2 * gamma4

         rk = sqrt(gamma1**2 - gamma2**2)

         r1 = (1 - rk * xmu) * (a2 + rk * gamma3)
         r2 = (1 + rk * xmu) * (a2 - rk * gamma3)
         r3 = 2 * rk *(gamma3 - a2 * xmu)
         r4 = (1 - (rk * xmu)**2) * (rk + gamma1)
         r5 = (1 - (rk * xmu)**2) * (rk - gamma1)

         t1 = (1 + rk * xmu) * (a1 + rk * gamma4)
         t2 = (1 - rk * xmu) * (a1 - rk * gamma4)
         t3 = 2 * rk * (gamma4 + a1 * xmu)
         t4 = r4
         t5 = r5

         beta = -r5 / r4

         e1 = min(rk * tau, 500.)
         e2 = min(tau / xmu, 500.)

         if (beam == 1) then
            den = r4 * exp(e1) + r5 * exp(-e1)
            two_stream_reflectance  =
     1                   w0*(r1*exp(e1)-r2*exp(-e1)-r3*exp(-e2))/den
         elseif (beam == 2) then
            ef1 = exp(-e1)
            ef2 = exp(-2*e1)
            two_stream_reflectance =
     1                   (gamma2*(1-ef2))/((rk+gamma1)*(1-beta*ef2))
         endif

      end if
      end function two_stream_reflectance
  ! --------------------------------------------
      pure subroutine adding_doubling (Refl, Tran, Refl_tot, Tran_tot)
      real,    dimension(:), intent(in)  :: Refl,     Tran
      real,                  intent(out) :: Refl_tot, Tran_tot
      !
      ! Use adding/doubling formulas to compute total reflectance and transmittance from layer values
      !

      integer :: i
      real, dimension(size(Refl)) :: Refl_cumulative, Tran_cumulative

      Refl_cumulative(1) = Refl(1); Tran_cumulative(1) = Tran(1)

      do i=2, size(Refl)
          ! place (add) previous combined layer(s) reflectance on top of layer i, w/black surface (or ignoring surface):
         Refl_cumulative(i) = Refl_cumulative(i-1)
     1                      + Refl(i)*(Tran_cumulative(i-1)**2)
     2                                 /(1 - Refl_cumulative(i-1)
     3                                 * Refl(i))
         Tran_cumulative(i) = (Tran_cumulative(i-1)*Tran(i))
     1                      / (1 - Refl_cumulative(i-1) * Refl(i))
      end do

      Refl_tot = Refl_cumulative(size(Refl))
      Tran_tot = Tran_cumulative(size(Refl))

      end subroutine adding_doubling
  ! --------------------------------------------------
      subroutine complain_and_die(message)
      character(len = *), intent(in) :: message

!      write(6, *) "Failure in MODIS simulator"
!      write(6, *)  trim(message)
!      stop
      CALL XIT('COSP', -12)
      end subroutine complain_and_die
  !------------------------------------------------------------------------------------------------
      end module mod_modis_sim

      MODULE MOD_COSP_Modis_Simulator
      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      use mod_modis_sim, numModisTauBins      => numTauHistogramBins,
     1              numModisPressureBins => numPressureHistogramBins,
     2              MODIS_TAU      => nominalTauHistogramCenters,
     3              MODIS_TAU_BNDS => nominalTauHistogramBoundaries,
     4              MODIS_PC       => nominalPressureHistogramCenters,
     5              MODIS_PC_BNDS  => nominalPressureHistogramBoundaries
      implicit none
  !------------------------------------------------------------------------------------------------
  ! Public type
  !
  ! Summary statistics from MODIS retrievals
      type COSP_MODIS
      ! Dimensions
      integer :: Npoints        ! Number of gridpoints

      !
      ! Grid means; dimension nPoints
      !

      real, dimension(:),       pointer ::
     1 Cloud_Fraction_Total_Mean, Cloud_Fraction_Water_Mean,
     2 Cloud_Fraction_Ice_Mean,   Cloud_Fraction_High_Mean,
     3 Cloud_Fraction_Mid_Mean,   Cloud_Fraction_Low_Mean,
     4 Optical_Thickness_Total_Mean,    Optical_Thickness_Water_Mean,
     5 Optical_Thickness_Ice_Mean,      Optical_Thickness_Total_LogMean,
     6 Optical_Thickness_Water_LogMean, Optical_Thickness_Ice_LogMean,
     7 Cloud_Particle_Size_Water_Mean,  Cloud_Particle_Size_Ice_Mean,
     8 Cloud_Top_Pressure_Total_Mean,   Liquid_Water_Path_Mean,
     9 Ice_Water_Path_Mean, Cloud_Fraction_Warm_Mean, Liq_CDNC_Mean,
     + Liq_CDNC_GCM_Mean

      !
      ! Also need the ISCCP-type optical thickness/cloud top pressure histogram
      !

      real, dimension(:, :, :), pointer ::
     1     Optical_Thickness_vs_Cloud_Top_Pressure
      real, dimension(:, :, :), pointer :: Optical_Thickness_vs_ReffICE
      real, dimension(:, :, :), pointer :: Optical_Thickness_vs_ReffLIQ

      end type COSP_MODIS

      contains
  !------------------------------------------------------------------------------------------------
      subroutine COSP_Modis_Simulator(gridBox, subCols, subcolHydro,
     1                                isccpSim, cfg, modisSim)
    ! Arguments
      type(cosp_gridbox), intent(in   ) :: gridBox     ! Gridbox info
      type(cosp_subgrid), intent(in   ) :: subCols     ! subCol indicators of convective/stratiform
      type(cosp_sghydro), intent(in   ) :: subcolHydro ! subcol hydrometeor contens
      type(cosp_isccp),   intent(in   ) :: isccpSim    ! ISCCP simulator output
      type(cosp_config),  intent(in   ) :: cfg         ! Option flags
      type(cosp_modis),   intent(  out) :: modisSim    ! MODIS simulator subcol output

    ! ------------------------------------------------------------
    ! Local variables
    !   Leave space only for sunlit points

      integer :: nPoints, nSubCols, nLevels, nSunlit, nNotSunlit,
     1           i, j, k

    ! Grid-mean quanties;  dimensions nPoints, nLevels
!      real,
!     1 dimension(count(gridBox%sunlit(:) > 0), gridBox%nLevels) ::
!     2                                     temperature, pressureLayers
       real,
     1  allocatable, dimension(:,:) ::
     2                                     temperature, pressureLayers,
     3                                     cdnc_gcm_in

!      real,
!     1 dimension(count(gridBox%sunlit(:) > 0), gridBox%nLevels + 1) ::
!     2                                                   pressureLevels

       real,
     1 allocatable, dimension(:,:) :: pressureLevels

    ! Subcol quantities, dimension nPoints, nSubCols, nLevels
!      real,
!     1 dimension(count(gridBox%sunlit(:) > 0), subCols%nColumns,
!     2                                             gridBox%nLevels) ::
!     3                        cloudWater, cloudIce, waterSize, iceSize,
!     4                             opticalThickness1, opticalThickness2

      real,
     1 allocatable, dimension(:,:,:)::
     3                        cloudWater, cloudIce, waterSize, iceSize,
     4                             opticalThickness1, opticalThickness2

! Added opticalThickness_1, opticalThickness_2 to flip the subgrid
! optical thickness
      real,dimension(gridBox%Npoints,subCols%nColumns,gridBox%nLevels)::
     1                           opticalThickness_1, opticalThickness_2

    ! Vertically-integrated subcol quantities; dimensions nPoints, nSubcols
!      integer,
!     1 dimension(count(gridBox%sunlit(:) > 0), subCols%nColumns) ::
!     2                                                  retrievedPhase
      integer,
     1 allocatable, dimension(:,:) :: retrievedPhase

!      real,
!     1 dimension(count(gridBox%sunlit(:) > 0), subCols%nColumns) ::
!     2   isccpTau, isccpCloudTopPressure, retrievedCloudTopPressure,
!     3   retrievedTau, retrievedSize

      real,
     1 allocatable, dimension(:,:) ::
     2   isccpTau, isccpCloudTopPressure, retrievedCloudTopPressure,
     3   retrievedTau, retrievedCDNCFlag, retrievedSize,
     +   retrievedCloudTopTemp,
     4   retrievedLiqCDNC,retrievedLiqCDNC_GCM

    ! Vertically-integrated results
!      real, dimension(count(gridBox%sunlit(:) > 0)) ::
!     1   cfTotal, cfLiquid, cfIce,
!     2   cfHigh,  cfMid,    cfLow,
!     3   meanTauTotal, meanTauLiquid, meanTauIce,
!     4   meanLogTauTotal, meanLogTauLiquid, meanLogTauIce ,
!     5   meanSizeLiquid, meanSizeIce,
!     6   meanCloudTopPressure,
!     7   meanLiquidWaterPath, meanIceWaterPath

      real, allocatable, dimension(:) ::
     1   cfTotal, cfLiquid, cfIce, cfWarm,
     2   cfHigh,  cfMid,    cfLow,
     3   meanTauTotal, meanTauLiquid, meanTauIce,
     4   meanLogTauTotal, meanLogTauLiquid, meanLogTauIce ,
     5   meanSizeLiquid, meanSizeIce,
     6   meanCloudTopPressure,
     7   meanLiquidWaterPath, meanIceWaterPath,
     8   meanCloudTopTemp,meanLiqCDNC,meanLiqCDNC_GCM


!      real,
!     1 dimension(count(gridBox%sunlit(:) > 0), numModisTauBins,
!     2                                       numModisPressureBins) ::
!     3                                                  jointHistogram

      real, allocatable, dimension(:,:,:) :: jointHistogram
      real, allocatable, dimension(:,:,:) :: jointHistogram2
      real, allocatable, dimension(:,:,:) :: jointHistogram3

!      integer, dimension(count(gridBox%sunlit(:) >  0)) :: sunlit
!      integer, dimension(count(gridBox%sunlit(:) <= 0)) :: notSunlit

      integer, allocatable, dimension(:) :: sunlit
      integer, allocatable, dimension(:) :: notSunlit

    ! ------------------------------------------------------------

    !
    ! Are there any sunlit points?
    !
      nSunlit = count(gridBox%sunlit(:) > 0)
      nNotSunlit = count(gridBox%sunlit(:) <= 0)

      if(nSunlit > 0) then
         nLevels  = gridBox%Nlevels
         nPoints  = gridBox%Npoints
         nSubCols = subCols%Ncolumns

! Explicitly allocate the "packed" arrays
         allocate(temperature(nSunlit,nLevels))
         allocate(pressureLayers(nSunlit,nLevels))
         allocate(cdnc_gcm_in(nSunlit,nLevels))

         allocate(pressureLevels(nSunlit,nLevels+1))

         allocate(cloudWater(nSunlit,nSubCols,nLevels))
         allocate(cloudIce(nSunlit,nSubCols,nLevels))
         allocate(waterSize(nSunlit,nSubCols,nLevels))
         allocate(iceSize(nSunlit,nSubCols,nLevels))
         allocate(opticalThickness1(nSunlit,nSubCols,nLevels))
         allocate(opticalThickness2(nSunlit,nSubCols,nLevels))

         allocate(retrievedPhase(nSunlit,nSubCols))

         allocate(isccpTau(nSunlit,nSubCols))
         allocate(isccpCloudTopPressure(nSunlit,nSubCols))
         allocate(retrievedCloudTopPressure(nSunlit,nSubCols))
         allocate(retrievedTau(nSunlit,nSubCols))
         allocate(retrievedSize(nSunlit,nSubCols))
         allocate(retrievedCDNCFlag(nSunlit,nSubCols))
         allocate(retrievedCloudTopTemp(nSunlit,nSubCols))
         allocate(retrievedLiqCDNC(nSunlit,nSubCols))
         allocate(retrievedLiqCDNC_GCM(nSunlit,nSubCols))

         allocate(cfTotal(nSunlit))
         allocate(cfLiquid(nSunlit))
         allocate(cfIce(nSunlit))
         allocate(cfHigh(nSunlit))
         allocate(cfMid(nSunlit))
         allocate(cfLow(nSunlit))
         allocate(meanTauTotal(nSunlit))
         allocate(meanTauLiquid(nSunlit))
         allocate(meanTauIce(nSunlit))
         allocate(meanLogTauTotal(nSunlit))
         allocate(meanLogTauLiquid(nSunlit))
         allocate(meanLogTauIce(nSunlit))
         allocate(meanSizeLiquid(nSunlit))
         allocate(meanSizeIce(nSunlit))
         allocate(meanCloudTopPressure(nSunlit))
         allocate(meanLiquidWaterPath(nSunlit))
         allocate(meanIceWaterPath(nSunlit))
         allocate(meanCloudTopTemp(nSunlit))
         allocate(meanLiqCDNC(nSunlit))
         allocate(meanLiqCDNC_GCM(nSunlit))
         allocate(cfWarm(nSunlit))

         allocate(jointHistogram(nSunlit,numModisTauBins,
     1                                  numModisPressureBins))
         allocate(jointHistogram2(nSunlit,numModisTauBins,
     1                                    numMODISReffIceBins))
         allocate(jointHistogram3(nSunlit,numModisTauBins,
     1                                    numMODISReffLiqBins))

         allocate(sunlit(nSunlit))

      !
      ! This is a vector index indicating which points are sunlit
      !
         sunlit(:)    =
     1        pack((/ (i, i = 1, nPoints ) /),
     2                               mask =       gridBox%sunlit(:) > 0)
!         notSunlit(:) =
!     1        pack((/ (i, i = 1, nPoints ) /),
!     2                               mask = .not. gridBox%sunlit(:) > 0)

      !
      ! Copy needed quantities, reversing vertical order and removing points with no sunlight
      !
         pressureLevels(:, 1) = 0.0 ! Top of model, following ISCCP sim
         temperature(:, :)     = gridBox%T (sunlit(:), nLevels:1:-1)
         pressureLayers(:, :)  = gridBox%p (sunlit(:), nLevels:1:-1)
         pressureLevels(:, 2:) = gridBox%ph(sunlit(:), nLevels:1:-1)
         cdnc_gcm_in(:, :)     = gridBox%cdnc (sunlit(:), nLevels:1:-1)

      !
      ! Subcolumn properties - first stratiform cloud...
      !
      ! Copy and flip the subgrid-scale optical thicknesses so they work in the
      ! "where" statement
         IF (cfg%Ltwotaumodis .EQV. .false.) THEN ! Only have the total optical thickness
            opticalThickness_1(:,:,:) =
     1                         subCols%dtau_s(:, :, nLevels:1:-1)
            opticalThickness_2(:,:,:) = 0.0
         ELSE ! Have the liquid and ice optical thickness
            opticalThickness_1(:,:,:) =
     1                         subCols%dtau_s_l(:, :, nLevels:1:-1)
            opticalThickness_2(:,:,:) =
     1                         subCols%dtau_s_i(:, :, nLevels:1:-1)
         END IF
         where(subCols%frac_out(sunlit(:), :, :) == I_LSC)

! JNSC
! We provide the cloud optical thickness for each subcolumn directly as in the
! ISCCP simulator.  However cloud occurence mask is bottom to top so flip optical
! thickness.
            opticalThickness1(:, :, :) =
     1                      opticalThickness_1(sunlit(:),:,:)
            opticalThickness2(:, :, :) =
     1                      opticalThickness_2(sunlit(:),:,:)
            cloudWater(:, :, :) =
     1        subcolHydro%mr_hydro(sunlit(:), :, :, I_LSCLIQ)
            waterSize (:, :, :) =
     1        subcolHydro%reff    (sunlit(:), :, :, I_LSCLIQ)
            cloudIce  (:, :, :) =
     1        subcolHydro%mr_hydro(sunlit(:), :, :, I_LSCICE)
            iceSize   (:, :, :) =
     1        subcolHydro%reff    (sunlit(:), :, :, I_LSCICE)
         elsewhere
            opticalThickness1(:, :, :) = 0.
            opticalThickness2(:, :, :) = 0.
            cloudWater       (:, :, :) = 0.
            cloudIce         (:, :, :) = 0.
            waterSize        (:, :, :) = 0.
            iceSize          (:, :, :) = 0.
         end where

      !
      ! .. then add convective cloud
      !
      ! Copy and flip the subgrid-scale optical thicknesses so they work in the
      ! "where" statement
         IF (cfg%Ltwotaumodis .EQV. .false.) THEN ! Only have the total optical thickness
            opticalThickness_1(:,:,:) =
     1                         subCols%dtau_c(:, :, nLevels:1:-1)
            opticalThickness_2(:,:,:) = 0.0
         ELSE ! Have the liquid and ice optical thickness
            opticalThickness_1(:,:,:) =
     1                         subCols%dtau_c_l(:, :, nLevels:1:-1)
            opticalThickness_2(:,:,:) =
     1                         subCols%dtau_c_i(:, :, nLevels:1:-1)
         END IF
         where(subCols%frac_out(sunlit(:), :, :) == I_CVC)
! JNSC
! We provide the cloud optical thickness for each subcolumn directly as in the
! ISCCP simulator
            opticalThickness1(:, :, :) =
     1                      opticalThickness_1(sunlit(:),:,:)
            opticalThickness2(:, :, :) =
     1                      opticalThickness_2(sunlit(:),:,:)
            cloudWater(:, :, :) =
     1        subcolHydro%mr_hydro(sunlit(:), :, :, I_CVCLIQ)
            waterSize (:, :, :) =
     1        subcolHydro%reff    (sunlit(:), :, :, I_CVCLIQ)
            cloudIce  (:, :, :) =
     1        subcolHydro%mr_hydro(sunlit(:), :, :, I_CVCICE)
            iceSize   (:, :, :) =
     1        subcolHydro%reff    (sunlit(:), :, :, I_CVCICE)
         end where

      !
      ! Reverse vertical order
      !

! JNSC
!
         IF (cfg%Ltwotaumodis .EQV. .false.) THEN ! Only have the total optical thickness
           opticalThickness1(:,:,:) = opticalThickness1(:,:,:)
     1                              + opticalThickness2(:,:,:)
           opticalThickness1(:,:,:)  =
     1                             opticalThickness1(:, :, nLevels:1:-1)
         ELSE
            opticalThickness1(:,:,:)  =
     1                             opticalThickness1(:, :, nLevels:1:-1)
            opticalThickness2(:,:,:)  =
     1                             opticalThickness2(:, :, nLevels:1:-1)
         END IF

         cloudWater      (:,:,:)  = cloudWater      (:, :, nLevels:1:-1)
         waterSize       (:,:,:)  = waterSize       (:, :, nLevels:1:-1)
         cloudIce        (:,:,:)  = cloudIce        (:, :, nLevels:1:-1)
         iceSize         (:,:,:)  = iceSize         (:, :, nLevels:1:-1)

         isccpTau(:, :)              = isccpSim%boxtau (sunlit(:), :)
         isccpCloudTopPressure(:, :) = isccpSim%boxptop(sunlit(:), :)

      ! Change how the effective radius is computed based on flag Lsimplereffmodis
         IF (cfg%Lsimplereffmodis .EQV. .false.) THEN
            useSimpleReScheme = .false.
         ELSE
            useSimpleReScheme = .true.
         END IF

         IF (cfg%Ltwotaumodis .EQV. .false.) THEN ! Only have the total optical thickness
            do i = 1, nSunlit
               call modis_L2_simulator(temperature(i, :),
     1                                 pressureLayers(i, :),
     2                                 pressureLevels(i, :),
     3                                 opticalThickness1(i, :, :),
     4                                 cloudWater(i, :, :),
     5                                 cloudIce(i, :, :),
     6                                 waterSize(i, :, :),
     7                                 iceSize(i, :, :),
     8                                 isccpTau(i, :),
     9                                 isccpCloudTopPressure(i, :),
     +                                 cdnc_gcm_in(i,:),
     1                                 retrievedPhase(i, :),
     2                                 retrievedCloudTopPressure(i, :),
     3                                 retrievedTau(i, :),
     +                                 retrievedCDNCFlag(i,:),
     4                                 retrievedSize(i, :),
     5                                 retrievedCloudTopTemp(i,:),
     6                                 retrievedLiqCDNC(i,:),
     7                                 retrievedLiqCDNC_GCM(i,:))
            end do
         ELSE
            do i = 1, nSunlit
               call modis_L2_simulator(temperature(i, :),
     1                                 pressureLayers(i, :),
     2                                 pressureLevels(i, :),
     3                                 opticalThickness1(i, :, :),
     +                                 opticalThickness2(i, :, :),
     6                                 waterSize(i, :, :),
     7                                 iceSize(i, :, :),
     8                                 isccpTau(i, :),
     9                                 isccpCloudTopPressure(i, :),
     +                                 cdnc_gcm_in(i,:),
     1                                 retrievedPhase(i, :),
     2                                 retrievedCloudTopPressure(i, :),
     3                                 retrievedTau(i, :),
     +                                 retrievedCDNCFlag(i,:),
     4                                 retrievedSize(i, :),
     5                                 retrievedCloudTopTemp(i,:),
     6                                 retrievedLiqCDNC(i,:),
     7                                 retrievedLiqCDNC_GCM(i,:))
            end do
         END IF

! Use MODIS L3 simulator from cospv2.0
!         call modis_L3_simulator(retrievedPhase,
!     1                           retrievedCloudTopPressure,
!     2                           retrievedTau,
!     +                           retrievedCDNCFlag,
!     3                           retrievedSize,
!     +                           retrievedCloudTopTemp,
!     +                           retrievedLiqCDNC,
!     +                           retrievedLiqCDNC_GCM,
!     4                           cfTotal,
!     5                           cfLiquid,
!     6                           cfIce,
!     7                           cfHigh,
!     8                           cfMid,
!     9                           cfLow,
!     1                           meanTauTotal,
!     2                           meanTauLiquid,
!     3                           meanTauIce,
!     4                           meanLogTauTotal,
!     5                           meanLogTauLiquid,
!     6                           meanLogTauIce,
!     7                           meanSizeLiquid,
!     8                           meanSizeIce,
!     9                           meanCloudTopPressure,
!     1                           meanLiquidWaterPath,
!     2                           meanIceWaterPath,
!     +                           cfWarm,
!     +                           meanLiqCDNC,
!     +                           meanLiqCDNC_GCM,
!     3                           jointHistogram)

         call modis_column(nSunlit,
     &                     nSubcols,
     &                     retrievedPhase,
     &                     retrievedCloudTopPressure,
     &                     retrievedTau,
     &                   retrievedCDNCFlag,
     &                     retrievedSize,
     &                   retrievedCloudTopTemp,
     &                   retrievedLiqCDNC,
     &                   retrievedLiqCDNC_GCM,
     &                     cfTotal,
     &                     cfLiquid,
     &                     cfIce,
     &                     cfHigh,
     &                     cfMid,
     &                     cfLow,
     &                     meanTauTotal,
     &                     meanTauLiquid,
     &                     meanTauIce,
     &                     meanLogTauTotal,
     &                     meanLogTauLiquid,
     &                     meanLogTauIce,
     &                     meanSizeLiquid,
     &                     meanSizeIce,
     &                     meanCloudTopPressure,
     &                     meanLiquidWaterPath,
     &                     meanIceWaterPath,
     +                   cfWarm,
     +                   meanLiqCDNC,
     +                   meanLiqCDNC_GCM,
     &                     jointHistogram,
     &                     jointHistogram2,
     &                     jointHistogram3)

      !
      ! Copy results into COSP structure
      !
         modisSim%Cloud_Fraction_Total_Mean(sunlit(:)) = cfTotal(:)
         modisSim%Cloud_Fraction_Water_Mean(sunlit(:)) = cfLiquid
         modisSim%Cloud_Fraction_Ice_Mean  (sunlit(:)) = cfIce

         modisSim%Cloud_Fraction_High_Mean(sunlit(:)) = cfHigh
         modisSim%Cloud_Fraction_Mid_Mean (sunlit(:)) = cfMid
         modisSim%Cloud_Fraction_Low_Mean (sunlit(:)) = cfLow

         modisSim%Optical_Thickness_Total_Mean(sunlit(:)) = meanTauTotal
         modisSim%Optical_Thickness_Water_Mean(sunlit(:)) =
     1                                                     meanTauLiquid
         modisSim%Optical_Thickness_Ice_Mean  (sunlit(:)) = meanTauIce


         modisSim%Optical_Thickness_Total_LogMean(sunlit(:)) =
     1                                                   meanLogTauTotal
         modisSim%Optical_Thickness_Water_LogMean(sunlit(:)) =
     1                                                  meanLogTauLiquid
         modisSim%Optical_Thickness_Ice_LogMean  (sunlit(:)) =
     1                                                     meanLogTauIce


         modisSim%Cloud_Particle_Size_Water_Mean(sunlit(:)) =
     1                                                    meanSizeLiquid
         modisSim%Cloud_Particle_Size_Ice_Mean  (sunlit(:)) =
     1                                                       meanSizeIce


         modisSim%Cloud_Top_Pressure_Total_Mean(sunlit(:)) =
     1                                              meanCloudTopPressure

         modisSim%Liquid_Water_Path_Mean(sunlit(:)) =
     1                                               meanLiquidWaterPath
         modisSim%Ice_Water_Path_Mean   (sunlit(:)) = meanIceWaterPath


         modisSim%Liq_CDNC_Mean(sunlit(:)) = meanLiqCDNC
         modisSim%Liq_CDNC_GCM_Mean(sunlit(:)) = meanLiqCDNC_GCM
	 modisSim%Cloud_Fraction_Warm_Mean(sunlit(:)) = cfWarm

         modisSim%Optical_Thickness_vs_Cloud_Top_Pressure(sunlit(:),
     1                                         2:numModisTauBins+1, :) =
     2                                           jointHistogram(:, :, :)

         modisSim%Optical_Thickness_vs_ReffICE(sunlit(:),
     1                                         2:numModisTauBins+1,:) =
     2                                          jointHistogram2(:, :, :)

         modisSim%Optical_Thickness_vs_ReffLIQ(sunlit(:),
     1                                         2:numModisTauBins+1,:) =
     2                                          jointHistogram3(:, :, :)

      !
      ! Reorder pressure bins in joint histogram to go from surface to TOA
      !
         modisSim%Optical_Thickness_vs_Cloud_Top_Pressure(:,:,:) =
     1    modisSim%Optical_Thickness_vs_Cloud_Top_Pressure(:, :,
     2                                        numModisPressureBins:1:-1)
         if(nSunlit < nPoints) then
        !
        ! Where it's night and we haven't done the retrievals the values are undefined
        !
            allocate(notSunlit(nNotSunlit))

            notSunlit(:) =
     1        pack((/ (i, i = 1, nPoints ) /),
     2                               mask = .not. gridBox%sunlit(:) > 0)

            modisSim%Cloud_Fraction_Total_Mean(notSunlit(:)) = R_UNDEF
            modisSim%Cloud_Fraction_Water_Mean(notSunlit(:)) = R_UNDEF
            modisSim%Cloud_Fraction_Ice_Mean  (notSunlit(:)) = R_UNDEF

            modisSim%Cloud_Fraction_High_Mean(notSunlit(:)) = R_UNDEF
            modisSim%Cloud_Fraction_Mid_Mean (notSunlit(:)) = R_UNDEF
            modisSim%Cloud_Fraction_Low_Mean (notSunlit(:)) = R_UNDEF

            modisSim%Optical_Thickness_Total_Mean(notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Optical_Thickness_Water_Mean(notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Optical_Thickness_Ice_Mean  (notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Optical_Thickness_Total_LogMean(notSunlit(:)) =
     1                                                           R_UNDEF
           modisSim%Optical_Thickness_Water_LogMean(notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Optical_Thickness_Ice_LogMean  (notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Cloud_Particle_Size_Water_Mean(notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Cloud_Particle_Size_Ice_Mean  (notSunlit(:)) =
     1                                                           R_UNDEF
            modisSim%Cloud_Top_Pressure_Total_Mean(notSunlit(:)) =
     1                                                           R_UNDEF

            modisSim%Liquid_Water_Path_Mean(notSunlit(:)) = R_UNDEF
            modisSim%Ice_Water_Path_Mean   (notSunlit(:)) = R_UNDEF
            modisSim%Liq_CDNC_Mean   (notSunlit(:)) = R_UNDEF
            modisSim%Liq_CDNC_GCM_Mean   (notSunlit(:)) = R_UNDEF
	    modisSim%Cloud_Fraction_Warm_Mean(notsunlit(:)) = R_UNDEF
            modisSim%Optical_Thickness_vs_Cloud_Top_Pressure(
     1                                     notSunlit(:), :, :) = R_UNDEF
            modisSim%Optical_Thickness_vs_ReffICE(notSunlit(:), :, :)
     1                                                         = R_UNDEF
            modisSim%Optical_Thickness_vs_ReffLIQ(notSunlit(:), :, :)
     1                                                         = R_UNDEF
            deallocate(notSunlit)
         end if
      else
      !
      ! It's nightime everywhere - everything is undefined
      !
         modisSim%Cloud_Fraction_Total_Mean(:) = R_UNDEF
         modisSim%Cloud_Fraction_Water_Mean(:) = R_UNDEF
         modisSim%Cloud_Fraction_Ice_Mean  (:) = R_UNDEF

         modisSim%Cloud_Fraction_High_Mean(:) = R_UNDEF
         modisSim%Cloud_Fraction_Mid_Mean (:) = R_UNDEF
         modisSim%Cloud_Fraction_Low_Mean (:) = R_UNDEF

         modisSim%Optical_Thickness_Total_Mean(:) = R_UNDEF
         modisSim%Optical_Thickness_Water_Mean(:) = R_UNDEF
         modisSim%Optical_Thickness_Ice_Mean  (:) = R_UNDEF

         modisSim%Optical_Thickness_Total_LogMean(:) = R_UNDEF
         modisSim%Optical_Thickness_Water_LogMean(:) = R_UNDEF
         modisSim%Optical_Thickness_Ice_LogMean  (:) = R_UNDEF

         modisSim%Cloud_Particle_Size_Water_Mean(:) = R_UNDEF
         modisSim%Cloud_Particle_Size_Ice_Mean  (:) = R_UNDEF

         modisSim%Cloud_Top_Pressure_Total_Mean(:) = R_UNDEF

         modisSim%Liquid_Water_Path_Mean(:) = R_UNDEF
         modisSim%Ice_Water_Path_Mean   (:) = R_UNDEF
         modisSim%Liq_CDNC_Mean   (:) = R_UNDEF
         modisSim%Liq_CDNC_GCM_Mean   (:) = R_UNDEF
	 modisSim%Cloud_Fraction_Warm_Mean(:) = R_UNDEF
         modisSim%Optical_Thickness_vs_Cloud_Top_Pressure(:, :, :)
     1                                                        = R_UNDEF
         modisSim%Optical_Thickness_vs_ReffICE(:, :, :) = R_UNDEF
         modisSim%Optical_Thickness_vs_ReffLIQ(:, :, :) = R_UNDEF
      end if

      if(nSunlit > 0) then

! Explicitly deallocate the "packed" arrays
         deallocate(temperature)
         deallocate(pressureLayers)

         deallocate(pressureLevels)

         deallocate(cloudWater)
         deallocate(cloudIce)
         deallocate(waterSize)
         deallocate(iceSize)
         deallocate(opticalThickness1)
         deallocate(opticalThickness2)

         deallocate(retrievedPhase)

         deallocate(isccpTau)
         deallocate(isccpCloudTopPressure)
         deallocate(retrievedCloudTopPressure)
         deallocate(retrievedTau)
         deallocate(retrievedSize)
         deallocate(retrievedCDNCFlag)
         deallocate(retrievedCloudTopTemp)
         deallocate(retrievedLiqCDNC)
         deallocate(retrievedLiqCDNC_GCM)
         deallocate(cfWarm)

         deallocate(cfTotal)
         deallocate(cfLiquid)
         deallocate(cfIce)
         deallocate(cfHigh)
         deallocate(cfMid)
         deallocate(cfLow)
         deallocate(meanTauTotal)
         deallocate(meanTauLiquid)
         deallocate(meanTauIce)
         deallocate(meanLogTauTotal)
         deallocate(meanLogTauLiquid)
         deallocate(meanLogTauIce)
         deallocate(meanSizeLiquid)
         deallocate(meanSizeIce)
         deallocate(meanCloudTopPressure)
         deallocate(meanLiquidWaterPath)
         deallocate(meanIceWaterPath)

         deallocate(jointHistogram)
         deallocate(jointHistogram2)
         deallocate(jointHistogram3)

         deallocate(meanLiqCDNC)
         deallocate(meanLiqCDNC_GCM)

         deallocate(sunlit)
      end if

      end subroutine COSP_Modis_Simulator
  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  !------------- SUBROUTINE CONSTRUCT_COSP_MODIS ------------------
  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE CONSTRUCT_COSP_MODIS(cfg, nPoints, x)
      type(cosp_config), intent(in)  :: cfg ! Configuration options
      integer,           intent(in)  :: Npoints ! Number of sampled points
      type(cosp_MODIS),  intent(out) :: x
                                !
    ! Allocate minumum storage if simulator not used
    !
      if (cfg%LMODIS_sim) then
         x%nPoints  = nPoints
      else
         x%Npoints  = 1
      endif

    ! --- Allocate arrays ---
      allocate(x%Cloud_Fraction_Total_Mean(x%nPoints))
      allocate(x%Cloud_Fraction_Water_Mean(x%nPoints))
      allocate(x%Cloud_Fraction_Ice_Mean(x%nPoints))

      allocate(x%Cloud_Fraction_High_Mean(x%nPoints))
      allocate(x%Cloud_Fraction_Mid_Mean(x%nPoints))
      allocate(x%Cloud_Fraction_Low_Mean(x%nPoints))

      allocate(x%Optical_Thickness_Total_Mean(x%nPoints))
      allocate(x%Optical_Thickness_Water_Mean(x%nPoints))
      allocate(x%Optical_Thickness_Ice_Mean(x%nPoints))

      allocate(x%Optical_Thickness_Total_LogMean(x%nPoints))
      allocate(x%Optical_Thickness_Water_LogMean(x%nPoints))
      allocate(x%Optical_Thickness_Ice_LogMean(x%nPoints))

      allocate(x%Cloud_Particle_Size_Water_Mean(x%nPoints))
      allocate(x%Cloud_Particle_Size_Ice_Mean(x%nPoints))

      allocate(x%Cloud_Top_Pressure_Total_Mean(x%nPoints))

      allocate(x%Liquid_Water_Path_Mean(x%nPoints))
      allocate(x%Ice_Water_Path_Mean(x%nPoints))

      allocate(x%Liq_CDNC_Mean(x%nPoints))
      allocate(x%Liq_CDNC_GCM_Mean(x%nPoints))
      allocate(x%Cloud_Fraction_Warm_Mean(x%nPoints))

      allocate(x%Optical_Thickness_vs_Cloud_Top_Pressure(nPoints,
     1                        numModisTauBins+1, numModisPressureBins))
      allocate(x%Optical_Thickness_vs_ReffICE(nPoints,
     1                         numModisTauBins+1, numModisReffIceBins))
      allocate(x%Optical_Thickness_vs_ReffLIQ(nPoints,
     1                         numModisTauBins+1, numModisReffLiqBins))
      x%Optical_Thickness_vs_Cloud_Top_Pressure(:, :, :) = R_UNDEF
      x%Optical_Thickness_vs_ReffICE(:, :, :)            = R_UNDEF
      x%Optical_Thickness_vs_ReffLIQ(:, :, :)            = R_UNDEF

      END SUBROUTINE CONSTRUCT_COSP_MODIS

  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  !------------- SUBROUTINE FREE_COSP_MODIS -----------------------
  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE FREE_COSP_MODIS(x)
      type(cosp_MODIS),intent(inout) :: x
    !
    ! Free space used by cosp_modis variable.
    !

      if(associated(x%Cloud_Fraction_Total_Mean))
     1                           deallocate(x%Cloud_Fraction_Total_Mean)
      if(associated(x%Cloud_Fraction_Water_Mean))
     1                           deallocate(x%Cloud_Fraction_Water_Mean)
      if(associated(x%Cloud_Fraction_Ice_Mean  ))
     1                             deallocate(x%Cloud_Fraction_Ice_Mean)

      if(associated(x%Cloud_Fraction_High_Mean))
     1                            deallocate(x%Cloud_Fraction_High_Mean)
      if(associated(x%Cloud_Fraction_Mid_Mean ))
     1                             deallocate(x%Cloud_Fraction_Mid_Mean)
      if(associated(x%Cloud_Fraction_Low_Mean ))
     1                             deallocate(x%Cloud_Fraction_Low_Mean)

      if(associated(x%Optical_Thickness_Total_Mean))
     1                        deallocate(x%Optical_Thickness_Total_Mean)
      if(associated(x%Optical_Thickness_Water_Mean))
     1                        deallocate(x%Optical_Thickness_Water_Mean)
      if(associated(x%Optical_Thickness_Ice_Mean  ))
     1                          deallocate(x%Optical_Thickness_Ice_Mean)

      if(associated(x%Optical_Thickness_Total_LogMean))
     1                     deallocate(x%Optical_Thickness_Total_LogMean)
      if(associated(x%Optical_Thickness_Water_LogMean))
     1                     deallocate(x%Optical_Thickness_Water_LogMean)
      if(associated(x%Optical_Thickness_Ice_LogMean  ))
     1                       deallocate(x%Optical_Thickness_Ice_LogMean)

      if(associated(x%Cloud_Particle_Size_Water_Mean))
     1                      deallocate(x%Cloud_Particle_Size_Water_Mean)
      if(associated(x%Cloud_Particle_Size_Ice_Mean  ))
     1                        deallocate(x%Cloud_Particle_Size_Ice_Mean)

      if(associated(x%Cloud_Top_Pressure_Total_Mean ))
     1                       deallocate(x%Cloud_Top_Pressure_Total_Mean)

      if(associated(x%Liquid_Water_Path_Mean))
     1                           deallocate(x%Liquid_Water_Path_Mean   )
      if(associated(x%Ice_Water_Path_Mean   ))
     1                              deallocate(x%Ice_Water_Path_Mean   )

      if(associated(x%Liq_CDNC_Mean   ))
     1                              deallocate(x%Liq_CDNC_Mean   )
      if(associated(x%Liq_CDNC_GCM_Mean   ))
     1                              deallocate(x%Liq_CDNC_GCM_Mean   )
      if(associated(x%Cloud_Fraction_Warm_Mean   ))
     1                   deallocate(x%Cloud_Fraction_Warm_Mean   )

      if(associated(x%Optical_Thickness_vs_Cloud_Top_Pressure))
     1          deallocate(x%Optical_Thickness_vs_Cloud_Top_Pressure   )
      if(associated(x%Optical_Thickness_vs_ReffIce))
     1 deallocate(x%Optical_Thickness_vs_ReffIce)
      if(associated(x%Optical_Thickness_vs_ReffLiq))
     1 deallocate(x%Optical_Thickness_vs_ReffLiq)

      END SUBROUTINE FREE_COSP_MODIS
  ! -----------------------------------------------------

  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  !------------- SUBROUTINE COSP_MODIS_CPSECTION -----------------
  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_MODIS_CPSECTION(ix, iy, orig, copy)
      integer, dimension(2), intent(in) :: ix, iy
      type(cosp_modis),      intent(in   ) :: orig
      type(cosp_modis),      intent(  out) :: copy
    !
    ! Copy a set of grid points from one cosp_modis variable to another.
    !   Should test to be sure ix and iy refer to the same number of grid points
    !
      integer :: orig_start, orig_end, copy_start, copy_end

      orig_start = ix(1); orig_end = ix(2)
      copy_start = iy(1); copy_end = iy(2)

      copy%Cloud_Fraction_Total_Mean(copy_start:copy_end) =
     1               orig%Cloud_Fraction_Total_Mean(orig_start:orig_end)
      copy%Cloud_Fraction_Water_Mean(copy_start:copy_end) =
     1               orig%Cloud_Fraction_Water_Mean(orig_start:orig_end)
      copy%Cloud_Fraction_Ice_Mean  (copy_start:copy_end) =
     1               orig%Cloud_Fraction_Ice_Mean  (orig_start:orig_end)

      copy%Cloud_Fraction_High_Mean(copy_start:copy_end) =
     1                orig%Cloud_Fraction_High_Mean(orig_start:orig_end)
      copy%Cloud_Fraction_Mid_Mean (copy_start:copy_end) =
     1                orig%Cloud_Fraction_Mid_Mean (orig_start:orig_end)
      copy%Cloud_Fraction_Low_Mean (copy_start:copy_end) =
     1                orig%Cloud_Fraction_Low_Mean (orig_start:orig_end)

      copy%Optical_Thickness_Total_Mean(copy_start:copy_end) =
     1            orig%Optical_Thickness_Total_Mean(orig_start:orig_end)
      copy%Optical_Thickness_Water_Mean(copy_start:copy_end) =
     1            orig%Optical_Thickness_Water_Mean(orig_start:orig_end)
      copy%Optical_Thickness_Ice_Mean  (copy_start:copy_end) =
     1            orig%Optical_Thickness_Ice_Mean  (orig_start:orig_end)

      copy%Optical_Thickness_Total_LogMean(copy_start:copy_end) =
     1         orig%Optical_Thickness_Total_LogMean(orig_start:orig_end)
      copy%Optical_Thickness_Water_LogMean(copy_start:copy_end) =
     1         orig%Optical_Thickness_Water_LogMean(orig_start:orig_end)
      copy%Optical_Thickness_Ice_LogMean  (copy_start:copy_end) =
     1         orig%Optical_Thickness_Ice_LogMean  (orig_start:orig_end)

      copy%Cloud_Particle_Size_Water_Mean(copy_start:copy_end) =
     1          orig%Cloud_Particle_Size_Water_Mean(orig_start:orig_end)
      copy%Cloud_Particle_Size_Ice_Mean  (copy_start:copy_end) =
     1          orig%Cloud_Particle_Size_Ice_Mean  (orig_start:orig_end)

      copy%Cloud_Top_Pressure_Total_Mean(copy_start:copy_end) =
     1           orig%Cloud_Top_Pressure_Total_Mean(orig_start:orig_end)

      copy%Liquid_Water_Path_Mean(copy_start:copy_end) =
     1                  orig%Liquid_Water_Path_Mean(orig_start:orig_end)
      copy%Ice_Water_Path_Mean   (copy_start:copy_end) =
     1                   orig%Ice_Water_Path_Mean  (orig_start:orig_end)

      copy%Liq_CDNC_Mean   (copy_start:copy_end) =
     1                   orig%Liq_CDNC_Mean  (orig_start:orig_end)

      copy%Liq_CDNC_GCM_Mean   (copy_start:copy_end) =
     1                   orig%Liq_CDNC_GCM_Mean  (orig_start:orig_end)

      copy%Cloud_Fraction_Warm_Mean   (copy_start:copy_end) =
     1        orig%Cloud_Fraction_Warm_Mean  (orig_start:orig_end)

      copy%Optical_Thickness_vs_Cloud_Top_Pressure(copy_start:copy_end,
     1                                                           :, :) =
     2 orig%Optical_Thickness_vs_Cloud_Top_Pressure(orig_start:orig_end,
     3                                                             :, :)

      copy%Optical_Thickness_vs_ReffIce(copy_start:copy_end, :, :) =
     1      orig%Optical_Thickness_vs_ReffIce(orig_start:orig_end, :, :)

      copy%Optical_Thickness_vs_ReffLiq(copy_start:copy_end, :, :) =
     1      orig%Optical_Thickness_vs_ReffLiq(orig_start:orig_end, :, :)

      END SUBROUTINE COSP_MODIS_CPSECTION
  ! -----------------------------------------------------

      END MODULE MOD_COSP_Modis_Simulator

      MODULE MOD_COSP_SIMULATOR
      USE MOD_COSP_TYPES
      USE MOD_COSP_RADAR
      USE MOD_COSP_LIDAR
      USE MOD_COSP_ISCCP_SIMULATOR
      USE MOD_COSP_MODIS_SIMULATOR
      USE MOD_COSP_MISR_SIMULATOR
      USE MOD_COSP_STATS
      IMPLICIT NONE

      CONTAINS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE COSP_SIMULATOR ------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_SIMULATOR(gbx,sgx,sghydro,cfg,vgrid,sgradar,
     1                          sglidar,isccp,misr,modis,stradar,
     2                          stlidar)

  ! Arguments
! JNSC
      type(cosp_gridbox),intent(inout) :: gbx ! Grid-box inputs
      type(cosp_subgrid),intent(in) :: sgx ! Subgrid inputs
      type(cosp_sghydro),intent(in) :: sghydro ! Subgrid info for hydrometeors
      type(cosp_config),intent(in) :: cfg ! Configuration options
      type(cosp_vgrid),intent(in)   :: vgrid ! Information on vertical grid of stats
      type(cosp_sgradar),intent(inout) :: sgradar ! Output from radar simulator
      type(cosp_sglidar),intent(inout) :: sglidar ! Output from lidar simulator
      type(cosp_isccp),intent(inout)   :: isccp ! Output from ISCCP simulator
      type(cosp_misr),intent(inout)    :: misr ! Output from MISR simulator
      type(cosp_modis),intent(inout)   :: modis ! Output from MODIS simulator
      type(cosp_radarstats),intent(inout) :: stradar ! Summary statistics from radar simulator
      type(cosp_lidarstats),intent(inout) :: stlidar ! Summary statistics from lidar simulator
  ! Local variables
  ! ***Timing variables (to be deleted in final version)
      integer :: t0,t1,count_rate,count_max
      logical :: inconsistent

      t0 = 0
      t1 = 0
      inconsistent = .false.

  !+++++++++ Radar model ++++++++++
      if (cfg%Lradar_sim) then
         call cosp_radar(gbx,sgx,sghydro,sgradar)
      endif

  !+++++++++ Lidar model ++++++++++
      if (cfg%Llidar_sim) then
         call cosp_lidar(gbx,sgx,sghydro,sglidar)
      endif

  !+++++++++ ISCCP simulator ++++++++++
      if (cfg%Lisccp_sim) then
         call cosp_isccp_simulator(gbx,sgx,isccp)
      endif

  !+++++++++ MISR simulator ++++++++++
      if (cfg%Lmisr_sim) then
         call cosp_misr_simulator(gbx,sgx,misr)
      endif

  !+++++++++ MODIS simulator ++++++++++
      if (cfg%Lmodis_sim) then
         call cosp_modis_simulator(gbx,sgx,sghydro,isccp, cfg, modis)
      endif

  !+++++++++++ Summary statistics +++++++++++
      if (cfg%Lstats) then
         call cosp_stats(gbx,sgx,cfg,sgradar,sglidar,vgrid,stradar,
     1                   stlidar)
      endif

  !+++++++++++ change of units after computation of statistics +++++++++++
  ! This avoids using UDUNITS in CMOR

  ! Cloud fractions from 1 to %
      if (cfg%Lclcalipso) then
         where(stlidar%lidarcld /= R_UNDEF)
            stlidar%lidarcld = stlidar%lidarcld*100.0
         elsewhere
            stlidar%lidarcld = R_UNDEF
         end where
      endif

      if (cfg%Lcltcalipso.OR.cfg%Lcllcalipso.OR.
     1    cfg%Lclmcalipso.OR.cfg%Lclhcalipso) then
         where(stlidar%cldlayer /= R_UNDEF)
            stlidar%cldlayer = stlidar%cldlayer*100.0
         elsewhere
            stlidar%cldlayer = R_UNDEF
         end where
      endif

      if (cfg%Lclcalipso2) then
         where(stradar%lidar_only_freq_cloud /= R_UNDEF)
            stradar%lidar_only_freq_cloud =
     1                 stradar%lidar_only_freq_cloud*100.0
         elsewhere
            stradar%lidar_only_freq_cloud = R_UNDEF
         end where
      endif

      if (cfg%Lcltcalipsoliq.OR.cfg%Lcllcalipsoliq.OR.
     1    cfg%Lclmcalipsoliq.OR.cfg%Lclhcalipsoliq.OR.
     2    cfg%Lcltcalipsoice.OR.cfg%Lcllcalipsoice.OR.
     3    cfg%Lclmcalipsoice.OR.cfg%Lclhcalipsoice.OR.
     4    cfg%Lcltcalipsoun.OR.cfg%Lcllcalipsoun.OR.
     5    cfg%Lclmcalipsoun.OR.cfg%Lclhcalipsoun ) then
         where(stlidar%cldlayerphase /= R_UNDEF)
     1        stlidar%cldlayerphase = stlidar%cldlayerphase*100.0
      endif
      if (cfg%Lclcalipsoliq.OR.cfg%Lclcalipsoice.OR.
     1    cfg%Lclcalipsoun) then
         where(stlidar%lidarcldphase /= R_UNDEF)
     1        stlidar%lidarcldphase = stlidar%lidarcldphase*100.0
      endif
      if (cfg%Lclcalipsotmp.OR.cfg%Lclcalipsotmpliq.OR.
     1    cfg%Lclcalipsotmpice.OR.cfg%Lclcalipsotmpun) then
         where(stlidar%lidarcldtmp /= R_UNDEF)
     1            stlidar%lidarcldtmp = stlidar%lidarcldtmp*100.0
      endif

      if (cfg%Lcltisccp) then
         where(isccp%totalcldarea /= R_UNDEF)
     1                     isccp%totalcldarea = isccp%totalcldarea*100.0
      endif
      if (cfg%Lclisccp) then
         where(isccp%fq_isccp /= R_UNDEF)
     1                     isccp%fq_isccp = isccp%fq_isccp*100.0
      endif

      if (cfg%LclMISR) then
         where(misr%fq_MISR /= R_UNDEF)
     1                     misr%fq_MISR = misr%fq_MISR*100.0
      endif

      if (cfg%Lcltlidarradar) then
         where(stradar%radar_lidar_tcc /= R_UNDEF)
     1           stradar%radar_lidar_tcc = stradar%radar_lidar_tcc*100.0
      endif

      if (cfg%Lclmodis) then
         where(modis%Optical_Thickness_vs_Cloud_Top_Pressure /= R_UNDEF)
     1      modis%Optical_Thickness_vs_Cloud_Top_Pressure =
     2               modis%Optical_Thickness_vs_Cloud_Top_Pressure*100.0
      endif

      if (cfg%Lcrimodis) then
         where(modis%Optical_Thickness_vs_reffICE /= R_UNDEF)
     1      modis%Optical_Thickness_vs_reffICE =
     2               modis%Optical_Thickness_vs_reffICE*100.0
      endif

      if (cfg%Lcrlmodis) then
         where(modis%Optical_Thickness_vs_reffLiq /= R_UNDEF)
     1      modis%Optical_Thickness_vs_reffLiq =
     2               modis%Optical_Thickness_vs_reffLiq*100.0
      endif

      if (cfg%Lcltmodis) then
         where(modis%Cloud_Fraction_Total_Mean /= R_UNDEF)
     1       modis%Cloud_Fraction_Total_Mean =
     2                             modis%Cloud_Fraction_Total_Mean*100.0
      endif

      if (cfg%Lclwmodis) then
         where(modis%Cloud_Fraction_Water_Mean /= R_UNDEF)
     1       modis%Cloud_Fraction_Water_Mean =
     2                             modis%Cloud_Fraction_Water_Mean*100.0
      endif
      if (cfg%Lclimodis) then
         where(modis%Cloud_Fraction_Ice_Mean /= R_UNDEF)
     1      modis%Cloud_Fraction_Ice_Mean =
     2                               modis%Cloud_Fraction_Ice_Mean*100.0
      endif

      if (cfg%Lclhmodis) then
         where(modis%Cloud_Fraction_High_Mean /= R_UNDEF)
     1      modis%Cloud_Fraction_High_Mean =
     2                              modis%Cloud_Fraction_High_Mean*100.0
      endif
      if (cfg%Lclmmodis) then
         where(modis%Cloud_Fraction_Mid_Mean /= R_UNDEF)
     1      modis%Cloud_Fraction_Mid_Mean =
     2                               modis%Cloud_Fraction_Mid_Mean*100.0
      endif
      if (cfg%Lcllmodis) then
         where(modis%Cloud_Fraction_Low_Mean /= R_UNDEF)
     1      modis%Cloud_Fraction_Low_Mean =
     2                               modis%Cloud_Fraction_Low_Mean*100.0
      endif

! Change pressure from hPa to Pa.
      if (cfg%Lboxptopisccp) then
         where(isccp%boxptop /= R_UNDEF)
     1                    isccp%boxptop = isccp%boxptop*100.0
      endif
      if (cfg%Lpctisccp) then
         where(isccp%meanptop /= R_UNDEF)
     1                    isccp%meanptop = isccp%meanptop*100.0
      endif

      END SUBROUTINE COSP_SIMULATOR

      END MODULE MOD_COSP_SIMULATOR


      MODULE MOD_COSP
      USE MOD_COSP_TYPES
      USE MOD_COSP_SIMULATOR
      IMPLICIT NONE

      CONTAINS


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE COSP ---------------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP(overlap,Ncolumns,cfg,vgrid,gbx,sgx,sgradar,
     1                sglidar,isccp,misr,modis,stradar,stlidar)

! Arguments
      integer,intent(in) :: overlap !  overlap type in SCOPS: 1=max, 2=rand, 3=max/rand
      integer,intent(in) :: Ncolumns
      type(cosp_config),intent(in) :: cfg ! Configuration options
      type(cosp_vgrid),intent(in) :: vgrid ! Information on vertical grid of stats
      type(cosp_gridbox),intent(inout) :: gbx
      type(cosp_subgrid),intent(inout) :: sgx ! Subgrid info
      type(cosp_sgradar),intent(inout) :: sgradar ! Output from radar simulator
      type(cosp_sglidar),intent(inout) :: sglidar ! Output from lidar simulator
      type(cosp_isccp),intent(inout)   :: isccp ! Output from ISCCP simulator
      type(cosp_misr),intent(inout)    :: misr ! Output from MISR simulator
      type(cosp_modis),intent(inout)   :: modis ! Output from MODIS simulator
      type(cosp_radarstats),intent(inout) :: stradar ! Summary statistics from radar simulator
      type(cosp_lidarstats),intent(inout) :: stlidar ! Summary statistics from lidar simulator

! Local variables
      integer :: Npoints        ! Number of gridpoints
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors
      integer :: Niter          ! Number of calls to cosp_simulator
      integer :: i_first,i_last ! First and last gridbox to be processed in each iteration
      integer :: i,j,k,Ni
      integer,dimension(2) :: ix,iy
      logical :: reff_zero
      real :: minv,maxv
      real :: maxp,minp
      integer,dimension(:),allocatable ::  ! Dimensions nPoints
     1                                   seed                 !  It is recommended that the seed is set to a different value for each model
                                                              !  gridbox it is called on, as it is possible that the choice of the same
                                                              !  seed value every time may introduce some statistical bias in the results,
                                                              !  particularly for low values of NCOL.
! Types used in one iteration
      type(cosp_gridbox) :: gbx_it
      type(cosp_subgrid) :: sgx_it
      type(cosp_vgrid)   :: vgrid_it
      type(cosp_sgradar) :: sgradar_it
      type(cosp_sglidar) :: sglidar_it
      type(cosp_isccp)   :: isccp_it
      type(cosp_modis)   :: modis_it
      type(cosp_misr)    :: misr_it
      type(cosp_radarstats) :: stradar_it
      type(cosp_lidarstats) :: stlidar_it

!++++++++++ Dimensions ++++++++++++
      Npoints  = gbx%Npoints
      Nlevels  = gbx%Nlevels
      Nhydro   = gbx%Nhydro

!++++++++++ Depth of model layers ++++++++++++
      do i=1,Nlevels-1
         gbx%dlev(:,i) = gbx%zlev_half(:,i+1) - gbx%zlev_half(:,i)
      enddo
      gbx%dlev(:,Nlevels) = 2.0*(gbx%zlev(:,Nlevels)
     1                         - gbx%zlev_half(:,Nlevels))

!++++++++++ Apply sanity checks to inputs ++++++++++
      call cosp_check_input('longitude',gbx%longitude,min_val=0.0,
     1                                                 max_val=360.0)
      call cosp_check_input('latitude',gbx%latitude,min_val=-90.0,
     1                                                  max_val=90.0)
      call cosp_check_input('dlev',gbx%dlev,min_val=0.0)
      call cosp_check_input('p',gbx%p,min_val=0.0)
      call cosp_check_input('ph',gbx%ph,min_val=0.0)
      call cosp_check_input('T',gbx%T,min_val=0.0)
      call cosp_check_input('q',gbx%q,min_val=0.0)
      call cosp_check_input('sh',gbx%sh,min_val=0.0)
      call cosp_check_input('dtau_s',gbx%dtau_s,min_val=0.0)
      call cosp_check_input('dtau_c',gbx%dtau_c,min_val=0.0)
      call cosp_check_input('dem_s',gbx%dem_s,min_val=0.0,max_val=1.0)
      call cosp_check_input('dem_c',gbx%dem_c,min_val=0.0,max_val=1.0)
  ! Point information (Npoints)
      call cosp_check_input('land',gbx%land,min_val=0.0,max_val=1.0)
      call cosp_check_input('psfc',gbx%psfc,min_val=0.0)
      call cosp_check_input('sunlit',gbx%sunlit,min_val=0.0,max_val=1.0)
      call cosp_check_input('skt',gbx%skt,min_val=0.0)
  ! TOTAL and CONV cloud fraction for SCOPS
      call cosp_check_input('tca',gbx%tca,min_val=0.0,max_val=1.0)
      call cosp_check_input('cca',gbx%cca,min_val=0.0,max_val=1.0)
  ! Precipitation fluxes on model levels
      call cosp_check_input('rain_ls',gbx%rain_ls,min_val=0.0)
      call cosp_check_input('rain_cv',gbx%rain_cv,min_val=0.0)
      call cosp_check_input('snow_ls',gbx%snow_ls,min_val=0.0)
      call cosp_check_input('snow_cv',gbx%snow_cv,min_val=0.0)
      call cosp_check_input('grpl_ls',gbx%grpl_ls,min_val=0.0)
  ! Hydrometeors concentration and distribution parameters
      call cosp_check_input('mr_hydro',gbx%mr_hydro,min_val=0.0)
  ! Effective radius [m]. (Npoints,Nlevels,Nhydro)
      call cosp_check_input('Reff',gbx%Reff,min_val=0.0)

!JNSC Doesn't make sense to me to check if reff_zero > 0 since might have case
!     with clear sky
      reff_zero=.true.
!      if (any(gbx%Reff > 1.e-8)) then
!         reff_zero=.false.
!      ! reff_zero == .false.
!      !     and gbx%use_reff == .true.   Reff use in radar and lidar
!      !     and reff_zero    == .false.  Reff use in lidar and set to 0 for radar
!      endif
!      if ((gbx%use_reff) .and. (reff_zero)) then ! Inconsistent choice. Want to use Reff but not inputs passed
!         print *, '---------- COSP ERROR ------------'
!         print *, ''
!         print *, 'use_reff==.true. but Reff is always zero'
!         print *, ''
!         print *, '----------------------------------'
!         stop
!      endif
!      if ((.not. gbx%use_reff) .and. (reff_zero)) then ! No Reff in radar. Default in lidar
!         gbx%Reff = DEFAULT_LIDAR_REFF
!         print *, '---------- COSP WARNING ------------'
!         print *, ''
!         print *, 'Using default Reff in lidar simulations'
!         print *, ''
!         print *, '----------------------------------'
!      endif

  ! Aerosols concentration and distribution parameters
      call cosp_check_input('conc_aero',gbx%conc_aero,min_val=0.0)
  ! Checks for CRM mode
      if (Ncolumns == 1) then
         if (gbx%use_precipitation_fluxes) then
!            WRITE(6,*) '---------- COSP ERROR ------------'
!            print *, ''
!            print *, 'Use of precipitation fluxes not supported in CRM mode (Ncolumns=1)'
!            print *, ''
!            print *, '----------------------------------'
!            stop
            CALL XIT('COSP', -13)
         endif
         if ((maxval(gbx%dtau_c) > 0.0).or.(maxval(gbx%dem_c)>0.0)) then
!            WRITE(6,*) '---------- COSP ERROR ------------'
!            print *, ''
!            print *, ' dtau_c > 0.0 or dem_c > 0.0. In CRM mode (Ncolumns=1), '
!            print *, ' the optical depth (emmisivity) of all clouds must be '
!            print *, ' passed through dtau_s (dem_s)'
!            print *, ''
!            print *, '----------------------------------'
!            stop
            CALL XIT('COSP', -14)
         endif
      endif


! We base the seed in the decimal part of the surface pressure.
      allocate(seed(Npoints))
      seed = int(gbx%psfc)      ! This is to avoid division by zero when Npoints = 1
      ! Roj Oct/2008 ... Note: seed value of 0 caused me some problems + I want to
      ! randomize for each call to COSP even when Npoints ==1
      minp = minval(gbx%psfc)
      maxp = maxval(gbx%psfc)
      if (Npoints .gt. 1) seed=int((gbx%psfc-minp)/(maxp-minp)*100000)+1


      if (gbx%Npoints_it >= gbx%Npoints) then ! One iteration gbx%Npoints
         call cosp_iter(overlap,seed,cfg,vgrid,gbx,sgx,sgradar,sglidar,
     1                  isccp,misr,modis,stradar,stlidar)
      end if
! JNSC
! The multiple iteration code below should not be called within the GCM
!      else                      ! Several iterations to save memory
!         Niter = gbx%Npoints/gbx%Npoints_it ! Integer division
!         if (Niter*gbx%Npoints_it < gbx%Npoints) Niter = Niter + 1
!         do i=1,Niter
!            i_first = (i-1)*gbx%Npoints_it + 1
!            i_last  = i_first + gbx%Npoints_it - 1
!            i_last  = min(i_last,gbx%Npoints)
!            Ni = i_last - i_first + 1
!            if (i == 1) then
!! Allocate types for all but last iteration
!               call construct_cosp_gridbox(gbx%time,gbx%radar_freq,
!     1          gbx%surface_radar,gbx%use_mie_tables,gbx%use_gas_abs,
!     2          gbx%do_ray,gbx%melt_lay,gbx%k2,Ni,Nlevels,Ncolumns,
!     3          N_HYDRO,gbx%Nprmts_max_hydro,gbx%Naero,
!     4          gbx%Nprmts_max_aero,Ni,gbx%lidar_ice_type,
!     5          gbx%isccp_top_height,gbx%isccp_top_height_direction,
!     6          gbx%isccp_overlap,gbx%isccp_emsfc_lw,
!     7          gbx%use_precipitation_fluxes,gbx%use_reff,gbx%plat,
!     8          gbx%sat,gbx%inst,gbx%nchan,gbx%ZenAng,
!     9          gbx%Ichan(1:gbx%nchan),gbx%surfem(1:gbx%nchan),gbx%co2,
!     1          gbx%ch4,gbx%n2o,gbx%co,gbx_it)
!               call construct_cosp_vgrid(gbx_it,vgrid%Nlvgrid,
!     1                        vgrid%use_vgrid,vgrid%csat_vgrid,vgrid_it)
!               call construct_cosp_subgrid(Ni, Ncolumns, Nlevels,sgx_it)
!               call construct_cosp_sgradar(cfg,Ni,Ncolumns,Nlevels,
!     1                                     N_HYDRO,sgradar_it)
!               call construct_cosp_sglidar(cfg,Ni,Ncolumns,Nlevels,
!     1                                 N_HYDRO,PARASOL_NREFL,sglidar_it)
!               call construct_cosp_isccp(cfg,Ni,Ncolumns,Nlevels,
!     1                                   isccp_it)
!               call construct_cosp_modis(cfg, Ni, modis_it)
!               call construct_cosp_misr(cfg,Ni,misr_it)
!               call construct_cosp_radarstats(cfg,Ni,Ncolumns,
!     1                                 vgrid%Nlvgrid,N_HYDRO,stradar_it)
!               call construct_cosp_lidarstats(cfg,Ni,Ncolumns,
!     1                   vgrid%Nlvgrid,N_HYDRO,PARASOL_NREFL,stlidar_it)
!            elseif (i == Niter) then ! last iteration
!               call free_cosp_gridbox(gbx_it,.true.)
!               call free_cosp_subgrid(sgx_it)
!               call free_cosp_vgrid(vgrid_it)
!               call free_cosp_sgradar(sgradar_it)
!               call free_cosp_sglidar(sglidar_it)
!               call free_cosp_isccp(isccp_it)
!               call free_cosp_modis(modis_it)
!               call free_cosp_misr(misr_it)
!               call free_cosp_radarstats(stradar_it)
!               call free_cosp_lidarstats(stlidar_it)
!! Allocate types for iterations
!               call construct_cosp_gridbox(gbx%time,gbx%radar_freq,
!     1          gbx%surface_radar,gbx%use_mie_tables,gbx%use_gas_abs,
!     2          gbx%do_ray,gbx%melt_lay,gbx%k2,Ni,Nlevels,Ncolumns,
!     3          N_HYDRO,gbx%Nprmts_max_hydro,gbx%Naero,
!     4          gbx%Nprmts_max_aero,Ni,gbx%lidar_ice_type,
!     5          gbx%isccp_top_height,gbx%isccp_top_height_direction,
!     6          gbx%isccp_overlap,gbx%isccp_emsfc_lw,
!     7          gbx%use_precipitation_fluxes,gbx%use_reff,gbx%plat,
!     8          gbx%sat,gbx%inst,gbx%nchan,gbx%ZenAng,
!     9          gbx%Ichan(1:gbx%nchan),gbx%surfem(1:gbx%nchan),
!     1          gbx%co2,gbx%ch4,gbx%n2o,gbx%co,gbx_it)
!! --- Copy arrays without Npoints as dimension ---
!               gbx_it%dist_prmts_hydro = gbx%dist_prmts_hydro
!               gbx_it%dist_type_aero   = gbx_it%dist_type_aero
!               call construct_cosp_vgrid(gbx_it,vgrid%Nlvgrid,
!     1                        vgrid%use_vgrid,vgrid%csat_vgrid,vgrid_it)
!               call construct_cosp_subgrid(Ni, Ncolumns, Nlevels,sgx_it)
!               call construct_cosp_sgradar(cfg,Ni,Ncolumns,Nlevels,
!     1                                     N_HYDRO,sgradar_it)
!               call construct_cosp_sglidar(cfg,Ni,Ncolumns,Nlevels,
!     1                                 N_HYDRO,PARASOL_NREFL,sglidar_it)
!               call construct_cosp_isccp(cfg,Ni,Ncolumns,Nlevels,
!     1                                   isccp_it)
!               call construct_cosp_modis(cfg,Ni, modis_it)
!               call construct_cosp_misr(cfg,Ni,misr_it)
!               call construct_cosp_radarstats(cfg,Ni,Ncolumns,
!     1                                 vgrid%Nlvgrid,N_HYDRO,stradar_it)
!               call construct_cosp_lidarstats(cfg,Ni,Ncolumns,
!     1                   vgrid%Nlvgrid,N_HYDRO,PARASOL_NREFL,stlidar_it)
!            endif
!            ! --- Copy sections of arrays with Npoints as dimension ---
!            ix=(/i_first,i_last/)
!            iy=(/1,Ni/)
!            call cosp_gridbox_cpsection(ix,iy,gbx,gbx_it)
!! These serve as initialisation of *_it types
!            call cosp_subgrid_cpsection(ix,iy,sgx,sgx_it)
!            if (cfg%Lradar_sim)
!     1             call cosp_sgradar_cpsection(ix,iy,sgradar,sgradar_it)
!            if (cfg%Llidar_sim)
!     1             call cosp_sglidar_cpsection(ix,iy,sglidar,sglidar_it)
!            if (cfg%Lisccp_sim)
!     1             call cosp_isccp_cpsection(ix,iy,isccp,isccp_it)
!            if (cfg%Lmodis_sim)
!     1             call cosp_modis_cpsection(ix,iy,modis,modis_it)
!            if (cfg%Lmisr_sim)
!     1             call cosp_misr_cpsection(ix,iy,misr,misr_it)
!            if (cfg%Lradar_sim)
!     1         call cosp_radarstats_cpsection(ix,iy,stradar,stradar_it)
!            if (cfg%Llidar_sim)
!     1         call cosp_lidarstats_cpsection(ix,iy,stlidar,stlidar_it)
!            print *,'---------ix: ',ix
!            call cosp_iter(overlap,seed(ix(1):ix(2)),cfg,vgrid_it,
!     1       gbx_it,sgx_it,sgradar_it,sglidar_it,isccp_it,misr_it,
!     2       modis_it,stradar_it,stlidar_it)
!
!! --- Copy results to output structures ---
!!     call cosp_gridbox_cphp(gbx_it,gbx)
!            ix=(/1,Ni/)
!            iy=(/i_first,i_last/)
!            call cosp_subgrid_cpsection(ix,iy,sgx_it,sgx)
!            if (cfg%Lradar_sim)
!     1            call cosp_sgradar_cpsection(ix,iy,sgradar_it,sgradar)
!            if (cfg%Llidar_sim)
!     1            call cosp_sglidar_cpsection(ix,iy,sglidar_it,sglidar)
!            if (cfg%Lisccp_sim)
!     1            call cosp_isccp_cpsection(ix,iy,isccp_it,isccp)
!            if (cfg%Lmodis_sim)
!     1             call cosp_modis_cpsection(ix,iy,modis_it,modis)
!            if (cfg%Lmisr_sim)
!     1            call cosp_misr_cpsection(ix,iy,misr_it,misr)
!            if (cfg%Lradar_sim)
!     1         call cosp_radarstats_cpsection(ix,iy,stradar_it,stradar)
!            if (cfg%Llidar_sim)
!     1         call cosp_lidarstats_cpsection(ix,iy,stlidar_it,stlidar)
!         enddo
!        ! Deallocate types
!         call free_cosp_gridbox(gbx_it,.true.)
!         call free_cosp_subgrid(sgx_it)
!         call free_cosp_vgrid(vgrid_it)
!         call free_cosp_sgradar(sgradar_it)
!         call free_cosp_sglidar(sglidar_it)
!         call free_cosp_isccp(isccp_it)
!         call free_cosp_modis(modis_it)
!         call free_cosp_misr(misr_it)
!         call free_cosp_radarstats(stradar_it)
!         call free_cosp_lidarstats(stlidar_it)
!      endif

      deallocate(seed)

      END SUBROUTINE COSP

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!--------------------- SUBROUTINE COSP_ITER ----------------------
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      SUBROUTINE COSP_ITER(overlap,seed,cfg,vgrid,gbx,sgx,sgradar,
     1                     sglidar,isccp,misr,modis,stradar,stlidar)

  ! Arguments
      integer,intent(in) :: overlap !  overlap type in SCOPS: 1=max, 2=rand, 3=max/rand
      integer,dimension(:),intent(in) :: seed
      type(cosp_config),intent(in) :: cfg ! Configuration options
      type(cosp_vgrid),intent(in) :: vgrid ! Information on vertical grid of stats
      type(cosp_gridbox),intent(inout) :: gbx
      type(cosp_subgrid),intent(inout) :: sgx ! Subgrid info
      type(cosp_sgradar),intent(inout) :: sgradar ! Output from radar simulator
      type(cosp_sglidar),intent(inout) :: sglidar ! Output from lidar simulator
      type(cosp_isccp),intent(inout)   :: isccp ! Output from ISCCP simulator
      type(cosp_misr),intent(inout)    :: misr ! Output from MISR simulator
      type(cosp_modis),intent(inout)   :: modis ! Output from MODIS simulator
      type(cosp_radarstats),intent(inout) :: stradar ! Summary statistics from radar simulator
      type(cosp_lidarstats),intent(inout) :: stlidar ! Summary statistics from lidar simulator

  ! Local variables
      integer :: Npoints        ! Number of gridpoints
      integer :: Ncolumns       ! Number of subcolumns
      integer :: Nlevels        ! Number of levels
      integer :: Nhydro         ! Number of hydrometeors
      integer :: Niter          ! Number of calls to cosp_simulator
      integer :: i,j,k,kf
      integer :: I_HYDRO
      real,dimension(:,:),pointer :: column_frac_out ! Array with one column of frac_out
      real,dimension(:,:),pointer :: column_prec_out ! Array with one column of prec_frac
      integer :: scops_debug=0  !  set to non-zero value to print out inputs for debugging in SCOPS
      real,dimension(:, :),allocatable :: cca_scops,ls_p_rate,cv_p_rate,
     1                                    tca_scops ! Cloud cover in each model level (HORIZONTAL gridbox fraction) of total cloud.
                                                    ! Levels are from TOA to SURFACE. (nPoints, nLev)
      real,dimension(:,:),allocatable :: frac_ls,prec_ls,frac_cv,prec_cv ! Cloud/Precipitation fraction in each model level
                                                                         ! Levels are from SURFACE to TOA
      type(cosp_sghydro) :: sghydro ! Subgrid info for hydrometeors en each iteration

!++++++++++ Dimensions ++++++++++++
      Npoints  = gbx%Npoints
      Ncolumns = gbx%Ncolumns
      Nlevels  = gbx%Nlevels
      Nhydro   = gbx%Nhydro


!++++++++++ Climate/NWP mode ++++++++++
      if (Ncolumns > 1) then
        !++++++++++ Subgrid sampling ++++++++++
! Allocate arrays before calling SCOPS
         allocate(frac_ls(Npoints,Nlevels),frac_cv(Npoints,Nlevels),
     1            prec_ls(Npoints,Nlevels),prec_cv(Npoints,Nlevels))
         allocate(tca_scops(Npoints,Nlevels),cca_scops(Npoints,Nlevels),
     1            ls_p_rate(Npoints,Nlevels),cv_p_rate(Npoints,Nlevels))
! Initialize to zero
         frac_ls=0.0
         prec_ls=0.0
         frac_cv=0.0
         prec_cv=0.0
! Cloud fractions for SCOPS from TOA to SFC
         tca_scops = gbx%tca(:,Nlevels:1:-1)
         cca_scops = gbx%cca(:,Nlevels:1:-1)

! Call to SCOPS
! strat and conv arrays are passed with levels from TOA to SURFACE.
!     call scops(Npoints,Nlevels,Ncolumns,seed,tca_scops,cca_scops,overlap,sgx%frac_out,scops_debug)

! JNSC
! Data from our cloud generator will be passed in, need to generate values for frac_out from it
! Will force all to be large-scale since that is all we can provide at this point

         DO k = 1, Nlevels
            kf = Nlevels+1-k
            DO j = 1,Ncolumns
               DO i = 1, Npoints
                  IF ((sgx%mr_liq(i,j,kf) .GT. 0.0) .OR.
     1                 sgx%mr_ice(i,j,kf) .GT. 0.0) THEN
                     sgx%frac_out(i,j,k) = 1.0
                  ELSE
                     sgx%frac_out(i,j,k) = 0.0
                  END IF
               END DO ! i
            END DO ! j
         END DO ! k

! temporarily use prec_ls/cv to transfer information about precipitation flux into prec_scops
         if(gbx%use_precipitation_fluxes) then
            ls_p_rate(:,Nlevels:1:-1)=gbx%rain_ls(:,1:Nlevels)
     1                               +gbx%snow_ls(:,1:Nlevels)
     2                               +gbx%grpl_ls(:,1:Nlevels)
            cv_p_rate(:,Nlevels:1:-1)=gbx%rain_cv(:,1:Nlevels)
     1                               +gbx%snow_cv(:,1:Nlevels)
         else
            ls_p_rate(:,Nlevels:1:-1)=gbx%mr_hydro(:,1:Nlevels,I_LSRAIN)
     1                               +gbx%mr_hydro(:,1:Nlevels,I_LSSNOW)
     2                               +gbx%mr_hydro(:,1:Nlevels,I_LSGRPL)
            cv_p_rate(:,Nlevels:1:-1)=gbx%mr_hydro(:,1:Nlevels,I_CVRAIN)
     1                               +gbx%mr_hydro(:,1:Nlevels,I_CVSNOW)
         endif

         call prec_scops(Npoints,Nlevels,Ncolumns,ls_p_rate,cv_p_rate,
     1                   sgx%frac_out,sgx%prec_frac)

! Precipitation fraction
         do j=1,Npoints,1
            do k=1,Nlevels,1
               do i=1,Ncolumns,1
                  if (sgx%frac_out (j,i,Nlevels+1-k) .eq. 1)
     1                                     frac_ls(j,k)=frac_ls(j,k)+1.0
                  if (sgx%frac_out (j,i,Nlevels+1-k) .eq. 2)
     1                                     frac_cv(j,k)=frac_cv(j,k)+1.0
                  if (sgx%prec_frac(j,i,Nlevels+1-k) .eq. 1)
     1                                     prec_ls(j,k)=prec_ls(j,k)+1.0
                  if (sgx%prec_frac(j,i,Nlevels+1-k) .eq. 2)
     1                                     prec_cv(j,k)=prec_cv(j,k)+1.0
                  if (sgx%prec_frac(j,i,Nlevels+1-k) .eq. 3) then
                     prec_cv(j,k)=prec_cv(j,k)+1.0
                     prec_ls(j,k)=prec_ls(j,k)+1.0
                  endif
               enddo            !i
               frac_ls(j,k)=frac_ls(j,k)/Ncolumns
               frac_cv(j,k)=frac_cv(j,k)/Ncolumns
               prec_ls(j,k)=prec_ls(j,k)/Ncolumns
               prec_cv(j,k)=prec_cv(j,k)/Ncolumns
            enddo               !k
         enddo                  !j

         ! Levels from SURFACE to TOA.
         if (Npoints*Ncolumns*Nlevels < 10000) then
            sgx%frac_out(1:Npoints,:,1:Nlevels)  =
     1                            sgx%frac_out(1:Npoints,:,Nlevels:1:-1)
            sgx%prec_frac(1:Npoints,:,1:Nlevels) =
     1                           sgx%prec_frac(1:Npoints,:,Nlevels:1:-1)
         else
            ! This is done within a loop (unvectorized) over nPoints to save memory
            do j=1,Npoints
               sgx%frac_out(j,:,1:Nlevels)  =
     1                                    sgx%frac_out(j,:,Nlevels:1:-1)
                sgx%prec_frac(j,:,1:Nlevels) =
     1                                   sgx%prec_frac(j,:,Nlevels:1:-1)
             enddo
          endif

       ! Deallocate arrays that will no longer be used
          deallocate(tca_scops,cca_scops,ls_p_rate,cv_p_rate)

        ! Populate the subgrid arrays
          call construct_cosp_sghydro(Npoints,Ncolumns,Nlevels,Nhydro,
     1                                sghydro)

! JNSC
! Changed loop below so that mr_hydro and Reff contain the subcolumn information
! from our generator

          do k=1,Ncolumns
            !--------- Mixing ratios for clouds and Reff for Clouds and precip -------
             column_frac_out => sgx%frac_out(:,k,:)
             where (column_frac_out == I_LSC) !+++++++++++ LS clouds ++++++++
              sghydro%mr_hydro(:,k,:,I_LSCLIQ) = sgx%mr_liq(:,k,:) !gbx%mr_hydro(:,:,I_LSCLIQ)
              sghydro%mr_hydro(:,k,:,I_LSCICE) = sgx%mr_ice(:,k,:) !gbx%mr_hydro(:,:,I_LSCICE)

              sghydro%Reff(:,k,:,I_LSCLIQ)     = sgx%reff_liq(:,k,:) !gbx%Reff(:,:,I_LSCLIQ)
              sghydro%Reff(:,k,:,I_LSCICE)     = sgx%reff_ice(:,k,:) !gbx%Reff(:,:,I_LSCICE)

             elsewhere (column_frac_out == I_CVC) !+++++++++++ CONV clouds ++++++++
              sghydro%mr_hydro(:,k,:,I_CVCLIQ) =
     1                                        gbx%mr_hydro(:,:,I_CVCLIQ)
              sghydro%mr_hydro(:,k,:,I_CVCICE) =
     1                                        gbx%mr_hydro(:,:,I_CVCICE)

              sghydro%Reff(:,k,:,I_CVCLIQ)     = gbx%Reff(:,:,I_CVCLIQ)
              sghydro%Reff(:,k,:,I_CVCICE)     = gbx%Reff(:,:,I_CVCICE)

             end where
             column_prec_out => sgx%prec_frac(:,k,:)
             where ((column_prec_out == 1) .or. (column_prec_out == 3) ) !++++ LS precip ++++
                sghydro%Reff(:,k,:,I_LSRAIN) = gbx%Reff(:,:,I_LSRAIN)
                sghydro%Reff(:,k,:,I_LSSNOW) = gbx%Reff(:,:,I_LSSNOW)
                sghydro%Reff(:,k,:,I_LSGRPL) = gbx%Reff(:,:,I_LSGRPL)

                sghydro%Np(:,k,:,I_LSRAIN)     = gbx%Np(:,:,I_LSRAIN)
                sghydro%Np(:,k,:,I_LSSNOW)     = gbx%Np(:,:,I_LSSNOW)
                sghydro%Np(:,k,:,I_LSGRPL)     = gbx%Np(:,:,I_LSGRPL)
            elsewhere ((column_prec_out == 2) .or.
     1                                          (column_prec_out == 3)) !++++ CONV precip ++++
                sghydro%Reff(:,k,:,I_CVRAIN) = gbx%Reff(:,:,I_CVRAIN)
                sghydro%Reff(:,k,:,I_CVSNOW) = gbx%Reff(:,:,I_CVSNOW)

                sghydro%Np(:,k,:,I_CVRAIN)     = gbx%Np(:,:,I_CVRAIN)
                sghydro%Np(:,k,:,I_CVSNOW)     = gbx%Np(:,:,I_CVSNOW)
            end where

            !--------- Precip -------
            if (.not. gbx%use_precipitation_fluxes) then
               where (column_frac_out == I_LSC) !+++++++++++ LS Precipitation ++++++++
                  sghydro%mr_hydro(:,k,:,I_LSRAIN) =
     1                                        gbx%mr_hydro(:,:,I_LSRAIN)
                  sghydro%mr_hydro(:,k,:,I_LSSNOW) =
     1                                        gbx%mr_hydro(:,:,I_LSSNOW)
                  sghydro%mr_hydro(:,k,:,I_LSGRPL) =
     1                                        gbx%mr_hydro(:,:,I_LSGRPL)
               elsewhere (column_frac_out == I_CVC) !+++++++++++ CONV Precipitation ++++++++
                  sghydro%mr_hydro(:,k,:,I_CVRAIN) =
     1                                        gbx%mr_hydro(:,:,I_CVRAIN)
                  sghydro%mr_hydro(:,k,:,I_CVSNOW) =
     1                                        gbx%mr_hydro(:,:,I_CVSNOW)
               end where
            endif
         enddo

        ! convert the mixing ratio and precipitation flux from gridbox mean to the fraction-based values
         do k=1,Nlevels
            do j=1,Npoints
                !--------- Clouds -------
! JNSC
! Data passed in as in-cloud mixing ratios, so not needed
!                if (frac_ls(j,k) .ne. 0.) then
!                    sghydro%mr_hydro(j,:,k,I_LSCLIQ) = sghydro%mr_hydro(j,:,k,I_LSCLIQ)/frac_ls(j,k)
!                    sghydro%mr_hydro(j,:,k,I_LSCICE) = sghydro%mr_hydro(j,:,k,I_LSCICE)/frac_ls(j,k)
!                endif
!                if (frac_cv(j,k) .ne. 0.) then
!                    sghydro%mr_hydro(j,:,k,I_CVCLIQ) = sghydro%mr_hydro(j,:,k,I_CVCLIQ)/frac_cv(j,k)
!                    sghydro%mr_hydro(j,:,k,I_CVCICE) = sghydro%mr_hydro(j,:,k,I_CVCICE)/frac_cv(j,k)
!                endif
                !--------- Precip -------
               if (gbx%use_precipitation_fluxes) then
                  if (prec_ls(j,k) .ne. 0.) then
                     gbx%rain_ls(j,k) = gbx%rain_ls(j,k)/prec_ls(j,k)
                     gbx%snow_ls(j,k) = gbx%snow_ls(j,k)/prec_ls(j,k)
                     gbx%grpl_ls(j,k) = gbx%grpl_ls(j,k)/prec_ls(j,k)
                  endif
                  if (prec_cv(j,k) .ne. 0.) then
                     gbx%rain_cv(j,k) = gbx%rain_cv(j,k)/prec_cv(j,k)
                     gbx%snow_cv(j,k) = gbx%snow_cv(j,k)/prec_cv(j,k)
                  endif
               else
                  if (prec_ls(j,k) .ne. 0.) then
                     sghydro%mr_hydro(j,:,k,I_LSRAIN) =
     1                     sghydro%mr_hydro(j,:,k,I_LSRAIN)/prec_ls(j,k)
                     sghydro%mr_hydro(j,:,k,I_LSSNOW) =
     1                     sghydro%mr_hydro(j,:,k,I_LSSNOW)/prec_ls(j,k)
                     sghydro%mr_hydro(j,:,k,I_LSGRPL) =
     1                     sghydro%mr_hydro(j,:,k,I_LSGRPL)/prec_ls(j,k)
                  endif
                  if (prec_cv(j,k) .ne. 0.) then
                     sghydro%mr_hydro(j,:,k,I_CVRAIN) =
     1                     sghydro%mr_hydro(j,:,k,I_CVRAIN)/prec_cv(j,k)
                     sghydro%mr_hydro(j,:,k,I_CVSNOW) =
     1                     sghydro%mr_hydro(j,:,k,I_CVSNOW)/prec_cv(j,k)
                  endif
               endif
            enddo               !k
         enddo                  !j
         deallocate(frac_ls,prec_ls,frac_cv,prec_cv)

         if (gbx%use_precipitation_fluxes) then
            I_HYDRO = I_LSRAIN
            call cosp_precip_mxratio(Npoints,Nlevels,Ncolumns,gbx%p,
     1                               gbx%T,sgx%prec_frac,1.,
     2                               n_ax(I_HYDRO),n_bx(I_HYDRO),
     3                               alpha_x(I_HYDRO),c_x(I_HYDRO),
     4                               d_x(I_HYDRO),g_x(I_HYDRO),
     5                               a_x(I_HYDRO),b_x(I_HYDRO),
     6                               gamma_1(I_HYDRO),gamma_2(I_HYDRO),
     7                               gamma_3(I_HYDRO),gamma_4(I_HYDRO),
     8                               gbx%rain_ls,
     9                               sghydro%mr_hydro(:,:,:,I_HYDRO),
     1                               sghydro%Reff(:,:,:,I_HYDRO))
            I_HYDRO = I_LSSNOW
            call cosp_precip_mxratio(Npoints,Nlevels,Ncolumns,gbx%p,
     1                               gbx%T,sgx%prec_frac,1.,
     2                               n_ax(I_HYDRO),n_bx(I_HYDRO),
     3                               alpha_x(I_HYDRO),c_x(I_HYDRO),
     4                               d_x(I_HYDRO), g_x(I_HYDRO),
     5                               a_x(I_HYDRO),b_x(I_HYDRO),
     6                               gamma_1(I_HYDRO),gamma_2(I_HYDRO),
     7                               gamma_3(I_HYDRO),gamma_4(I_HYDRO),
     8                               gbx%snow_ls,
     9                               sghydro%mr_hydro(:,:,:,I_HYDRO),
     1                               sghydro%Reff(:,:,:,I_HYDRO))
            I_HYDRO = I_CVRAIN
            call cosp_precip_mxratio(Npoints,Nlevels,Ncolumns,gbx%p,
     1                               gbx%T,sgx%prec_frac,2.,
     2                               n_ax(I_HYDRO),n_bx(I_HYDRO),
     3                               alpha_x(I_HYDRO),c_x(I_HYDRO),
     4                               d_x(I_HYDRO), g_x(I_HYDRO),
     5                               a_x(I_HYDRO),b_x(I_HYDRO),
     6                               gamma_1(I_HYDRO),gamma_2(I_HYDRO),
     7                               gamma_3(I_HYDRO),gamma_4(I_HYDRO),
     8                               gbx%rain_cv,
     9                               sghydro%mr_hydro(:,:,:,I_HYDRO),
     1                               sghydro%Reff(:,:,:,I_HYDRO))
            I_HYDRO = I_CVSNOW
            call cosp_precip_mxratio(Npoints,Nlevels,Ncolumns,gbx%p,
     1                               gbx%T,sgx%prec_frac,2.,
     2                               n_ax(I_HYDRO),n_bx(I_HYDRO),
     3                               alpha_x(I_HYDRO),c_x(I_HYDRO),
     4                               d_x(I_HYDRO), g_x(I_HYDRO),
     5                               a_x(I_HYDRO),b_x(I_HYDRO),
     6                               gamma_1(I_HYDRO),gamma_2(I_HYDRO),
     7                               gamma_3(I_HYDRO),gamma_4(I_HYDRO),
     8                               gbx%snow_cv,
     9                               sghydro%mr_hydro(:,:,:,I_HYDRO),
     1                               sghydro%Reff(:,:,:,I_HYDRO))
            I_HYDRO = I_LSGRPL
            call cosp_precip_mxratio(Npoints,Nlevels,Ncolumns,gbx%p,
     1                               gbx%T,sgx%prec_frac,1.,
     2                               n_ax(I_HYDRO),n_bx(I_HYDRO),
     3                               alpha_x(I_HYDRO),c_x(I_HYDRO),
     4                               d_x(I_HYDRO), g_x(I_HYDRO),
     5                               a_x(I_HYDRO),b_x(I_HYDRO),
     6                               gamma_1(I_HYDRO),gamma_2(I_HYDRO),
     7                               gamma_3(I_HYDRO),gamma_4(I_HYDRO),
     8                               gbx%grpl_ls,
     9                               sghydro%mr_hydro(:,:,:,I_HYDRO),
     1                               sghydro%Reff(:,:,:,I_HYDRO))

      endif
   !++++++++++ CRM mode ++++++++++
      else
         call construct_cosp_sghydro(Npoints,Ncolumns,Nlevels,Nhydro,
     1                               sghydro)
         sghydro%mr_hydro(:,1,:,:) = gbx%mr_hydro
         sghydro%Reff(:,1,:,:) = gbx%Reff
         sghydro%Np(:,1,:,:) = gbx%Np ! added by Roj with Quickbeam V3.0

!--------- Clouds -------
         where ((gbx%dtau_s > 0.0))
            sgx%frac_out(:,1,:) = 1 ! Subgrid cloud array. Dimensions (Npoints,Ncolumns,Nlevels)
         endwhere
      endif                     ! Ncolumns > 1


   !++++++++++ Simulator ++++++++++
      call cosp_simulator(gbx,sgx,sghydro,cfg,vgrid,sgradar,sglidar,
     1 isccp,misr,modis,stradar,stlidar)
! Deallocate subgrid arrays
      call free_cosp_sghydro(sghydro)
      END SUBROUTINE COSP_ITER

      END MODULE MOD_COSP

      SUBROUTINE MISR_simulator(
     &     npoints,
     &     nlev,
     &     ncol,
     &     sunlit,
     & 	   zfull,
     &	   at,
     &     dtau_s_in,
     &	   dtau_c_in,
     &	   frac_out,
     & 	   fq_MISR_TAU_v_CTH,
     &	   dist_model_layertops,
     & 	   MISR_mean_ztop,
     &     MISR_cldarea
     & )


      implicit none
      integer n_MISR_CTH
      parameter(n_MISR_CTH=16)

!     -----
!     Input
!     -----

      INTEGER npoints                   !  if ncol ==1, the number of model points in the horizontal grid
      				        !   else 	the number of GCM grid points

      INTEGER nlev                      !  number of model vertical levels

      INTEGER ncol                      !  number of model sub columns
      					!  (must already be generated in via scops and passed to this
      					!   routine via the variable frac_out )

      INTEGER sunlit(npoints)           !  1 for day points, 0 for night time

      REAL zfull(npoints,nlev)	      	!  height (in meters) of full model levels (i.e. midpoints)
                                        !  zfull(npoints,1)    is    top level of model
                                        !  zfull(npoints,nlev) is bottom level of model (closest point to surface)

      REAL at(npoints,nlev)             !  temperature in each model level (K)

      REAL dtau_s(npoints,nlev)         !  visible wavelength cloud optical depth ... for "stratiform" condensate
                                        !  NOTE:  this the cloud optical depth of only the
					!	  the model cell (i,j)

      REAL dtau_c(npoints,nlev)         !  visible wavelength cloud optical depth ... for "convective" condensate
                                        !  NOTE:  this the cloud optical depth of only the
					!	  the model cell (i,j)

      REAL frac_out(npoints,ncol,nlev)  !  NOTE: only need if columns>1 ... subgrid scheme in use.

! JNSC
      REAL dtau_s_in(npoints,ncol,nlev)
      REAL dtau_c_in(npoints,ncol,nlev)

!     ------
!     Outputs
!     ------

      REAL fq_MISR_TAU_v_CTH(npoints,7,n_MISR_CTH)
      REAL dist_model_layertops(npoints,n_MISR_CTH)
      REAL MISR_cldarea(npoints)		       ! fractional area coverged by clouds
      REAL MISR_mean_ztop(npoints)		       ! mean cloud top hieght(m) MISR would observe
      						       ! NOTE: == 0 if area ==0


!     ------
!     Working variables
!     ------

      REAL tau(npoints,ncol) 		! total column optical depth ...

      INTEGER j,ilev,ilev2,ibox
      INTEGER itau

      LOGICAL box_cloudy(npoints,ncol)

      real isccp_taumin
      real boxarea
      real tauchk
      REAL box_MISR_ztop(npoints,ncol)	! cloud top hieght(m) MISR would observe

      integer thres_crossed_MISR
      integer loop,iMISR_ztop

      real dtau, cloud_dtau, MISR_penetration_height,ztest

      real MISR_CTH_boundaries(n_MISR_CTH+1)

      DATA MISR_CTH_boundaries / -99, 0, 0.5, 1, 1.5, 2, 2.5, 3,
     c				      4, 5, 7, 9, 11, 13, 15, 17, 99 /

      DATA isccp_taumin / 0.3 /

      tauchk = -1.*log(0.9999999)

!
!	For each GCM cell or horizontal model grid point ...
!
      do j=1,npoints

!
!	estimate distribution of Model layer tops
!
         dist_model_layertops(j,:)=0

	 do ilev=1,nlev

!     define location of "layer top"
            if(ilev.eq.1 .or. ilev.eq.nlev) then
               ztest=zfull(j,ilev)
            else
               ztest=0.5*(zfull(j,ilev)+zfull(j,ilev-1))
            endif

! find MISR layer that contains this level
! note, the first MISR level is "no height" level
            iMISR_ztop=2
            do loop=2,n_MISR_CTH

               if ( ztest .gt.
     &              1000*MISR_CTH_boundaries(loop+1) ) then
                  iMISR_ztop=loop+1
               endif
            enddo

            dist_model_layertops(j,iMISR_ztop)=
     &           dist_model_layertops(j,iMISR_ztop)+1
	 enddo


!
! compute total cloud optical depth for each column
!
         do ibox=1,ncol

! Initialize tau to zero in each subcolum
      	    tau(j,ibox)=0.
	    box_cloudy(j,ibox)=.false.
	    box_MISR_ztop(j,ibox)=0

! initialize threshold detection for each sub column
	    thres_crossed_MISR=0;

	    do ilev=1,nlev

     		 dtau=0

               if (frac_out(j,ibox,ilev).eq.1) then
                  dtau = dtau_s_in(j,ibox,ilev)
               endif

               if (frac_out(j,ibox,ilev).eq.2) then
                  dtau = dtau_c_in(j,ibox,ilev)
               end if

               tau(j,ibox)=tau(j,ibox)+ dtau


!     NOW for MISR ..
! if there a cloud ... start the counter ... store this height
               if(thres_crossed_MISR .eq. 0 .and. dtau .gt. 0.) then

! first encountered a "cloud"
                  thres_crossed_MISR=1
                  cloud_dtau=0
               endif

               if( thres_crossed_MISR .lt. 99 .and.
     &              thres_crossed_MISR .gt. 0 ) then

                  if( dtau .eq. 0.) then

! we have come to the end of the current cloud
! layer without yet selecting a CTH boundary.
! ... restart cloud tau counter
                     cloud_dtau=0
                  else
! add current optical depth to count for
! the current cloud layer
                     cloud_dtau=cloud_dtau+dtau
                  endif

! if the cloud is continuous but optically thin (< 1)
! from above the current layer cloud top to the current level
! then MISR will like see a top below the top of the current
! layer
                  if( dtau.gt.0 .and. (cloud_dtau-dtau) .lt. 1) then

                     if(dtau .lt. 1 .or. ilev.eq.1 .or.
     &                    ilev.eq.nlev) then

!     MISR will likely penetrate to some point
! within this layer ... the middle
                        MISR_penetration_height=zfull(j,ilev)

                     else
! take the OD = 1.0 level into this layer
                        MISR_penetration_height=
     &                       0.5*(zfull(j,ilev)+zfull(j,ilev-1)) -
     &                       0.5*(zfull(j,ilev-1)-zfull(j,ilev+1))
     &                       /dtau
                     endif

                     box_MISR_ztop(j,ibox)=MISR_penetration_height

                  endif

! check for a distinctive water layer
                  if(dtau .gt. 1 .and. at(j,ilev).gt.273 ) then

! must be a water cloud ...
! take this as CTH level
                     thres_crossed_MISR=99
                  endif

! if the total column optical depth is "large" than
! MISR can't seen anything else ... set current point as CTH level
                  if(tau(j,ibox) .gt. 5) then

                     thres_crossed_MISR=99
                  endif

               endif            ! MISR CTH booundary not set

            enddo               !ilev - loop over vertical levesl

!     written by roj 5/2006
! check to see if there was a cloud for which we didn't
! set a MISR cloud top boundary
            if( thres_crossed_MISR .eq. 1) then

! if the cloud has a total optical depth of greater
! than ~ 0.5 MISR will still likely pick up this cloud
! with a height near the true cloud top
! otherwise there should be no CTH
               if( tau(j,ibox) .gt. 0.5) then

! keep MISR detected CTH

               elseif(tau(j,ibox) .gt. 0.2) then

! MISR may detect but wont likley have a good height
                  box_MISR_ztop(j,ibox)=-1

               else
! MISR not likely to even detect.
! so set as not cloudy
                  box_MISR_ztop(j,ibox)=0

               endif

            endif

         enddo                  ! loop of subcolumns
      enddo                     ! loop of gridpoints


!
!	Modify MISR CTH for satellite spatial / pattern matcher effects
!
!	Code in this region added by roj 5/2006 to account
!	for spatial effect of the MISR pattern matcher.
!	Basically, if a column is found between two neighbors
! 	at the same CTH, and that column has no hieght or
!	a lower CTH, THEN misr will tend to but place the
!	odd column at the same height as it neighbors.
!
!	This setup assumes the columns represent a about a 1 to 4 km scale
!	it will need to be modified significantly, otherwise
      if(ncol.eq.1) then

! adjust based on neightboring points ... i.e. only 2D grid was input
         do j=2,npoints-1

            if(box_MISR_ztop(j-1,1).gt.0 .and.
     &           box_MISR_ztop(j+1,1).gt.0 	   ) then

               if( abs( box_MISR_ztop(j-1,1) -
     &              box_MISR_ztop(j+1,1) ) .lt. 500
     &              .and.
     &              box_MISR_ztop(j,1) .lt.
     &              box_MISR_ztop(j+1,1)     ) then

                  box_MISR_ztop(j,1) =
     &                 box_MISR_ztop(j+1,1)
               endif

            endif
         enddo
      else

! adjust based on neighboring subcolumns ....
         do ibox=2,ncol-1

            if(box_MISR_ztop(1,ibox-1).gt.0 .and.
     &           box_MISR_ztop(1,ibox+1).gt.0 	   ) then

               if( abs( box_MISR_ztop(1,ibox-1) -
     &              box_MISR_ztop(1,ibox+1) ) .lt. 500
     &              .and.
     &              box_MISR_ztop(1,ibox) .lt.
     &              box_MISR_ztop(1,ibox+1)     ) then

                  box_MISR_ztop(1,ibox) =
     &                 box_MISR_ztop(1,ibox+1)
               endif

            endif
         enddo

      endif

!
!     DETERMINE CLOUD TYPE FREQUENCIES
!
!     Now that ztop and tau have been determined,
!     determine amount of each cloud type
      boxarea=1./real(ncol)
      do j=1,npoints

! reset frequencies -- modified loop structure, roj 5/2006
         do ilev=1,7            ! "tau loop"
            do  ilev2=1,n_MISR_CTH
               fq_MISR_TAU_v_CTH(j,ilev,ilev2)=0.
            enddo
         enddo

         MISR_cldarea(j)=0.
         MISR_mean_ztop(j)=0.

         do ibox=1,ncol

            if (tau(j,ibox) .gt. (tauchk)) then
               box_cloudy(j,ibox)=.true.
            endif

            itau = 0

            if (box_cloudy(j,ibox)) then

!     determine optical depth category
               if (tau(j,ibox) .lt. isccp_taumin) then
                  itau=1
               else if (tau(j,ibox) .ge. isccp_taumin
     &                 .and. tau(j,ibox) .lt. 1.3) then
                  itau=2
               else if (tau(j,ibox) .ge. 1.3
     &                 .and. tau(j,ibox) .lt. 3.6) then
                  itau=3
               else if (tau(j,ibox) .ge. 3.6
     &                 .and. tau(j,ibox) .lt. 9.4) then
                  itau=4
               else if (tau(j,ibox) .ge. 9.4
     &                 .and. tau(j,ibox) .lt. 23.) then
                  itau=5
               else if (tau(j,ibox) .ge. 23.
     &                 .and. tau(j,ibox) .lt. 60.) then
                  itau=6
               else if (tau(j,ibox) .ge. 60.) then
                  itau=7
               endif

            endif

! update MISR histograms and summary metrics - roj 5/2005
            if (sunlit(j).eq.1) then

!     if cloudy added by roj 5/2005
               if( box_MISR_ztop(j,ibox).eq.0) then

!     no cloud detected
                  iMISR_ztop=0

               elseif( box_MISR_ztop(j,ibox).eq.-1) then

!     cloud can be detected but too thin to get CTH
                  iMISR_ztop=1

                  fq_MISR_TAU_v_CTH(j,itau,iMISR_ztop)=
     &                 fq_MISR_TAU_v_CTH(j,itau,iMISR_ztop) + boxarea

               else

!
!     determine index for MISR bin set
!

                  iMISR_ztop=2

                  do loop=2,n_MISR_CTH

                     if ( box_MISR_ztop(j,ibox) .gt.
     &                    1000*MISR_CTH_boundaries(loop+1) ) then

                        iMISR_ztop=loop+1

                     endif
                  enddo

                  if(box_cloudy(j,ibox)) then

!     there is an isccp clouds so itau(j) is defined
                     fq_MISR_TAU_v_CTH(j,itau,iMISR_ztop)=
     &                    fq_MISR_TAU_v_CTH(j,itau,iMISR_ztop)
     &                    + boxarea

                  else
!     MISR CTH resolution is trying to fill in a
!     broken cloud scene where there is no condensate.
!     The MISR CTH-1D-OD product will only put in a cloud
!     if the MISR cloud mask indicates cloud.
!     therefore we will not include this column in the histogram
!     in reality aerosoal and 3D effects or bright surfaces
!     could fool the MISR cloud mask

!     the alternative is to count as very thin cloud ??
!     fq_MISR_TAU_v_CTH(1,iMISR_ztop)=
!     &          			fq_MISR_TAU_v_CTH(1,iMISR_ztop) + boxarea
                  endif


                  MISR_mean_ztop(j)=MISR_mean_ztop(j)+
     &                 box_MISR_ztop(j,ibox)*boxarea

                  MISR_cldarea(j)=MISR_cldarea(j) + boxarea

               endif

            endif               ! is sunlight ?

         enddo                  ! ibox - loop over subcolumns

         if( MISR_cldarea(j) .gt. 0.) then
            MISR_mean_ztop(j)= MISR_mean_ztop(j)/MISR_cldarea(j) ! roj 5/2006
         endif

      enddo                     ! loop over grid points

      return
      end


      SUBROUTINE COSP_SIM_DRIVER(CLW_SUB,    ! CLOUD LIQUID WATER   ! SUBCOLUMN INPUT
     +                           CIC_SUB,    ! CLOUD ICE WATER
     +                           REL_SUB,    ! LIQUID PARTICLE SIZES
     +                           REI_SUB,    ! ICE PARTICLE SIZES
     +                           TINT_IN,    ! INTERFACE TEMPERATURE
     +                           RMIX_IN,    ! RAIN MIXING RATIOS   ! 3D INPUT
     +                           SMIX_IN,    ! SNOW MIXING RATIOS
     +                           RREF_IN,    ! MEAN RAIN PARTICLE SIZE
     +                           SREF_IN,    ! MEAN SNOW PARTICLE SIZE
     +                           QV_IN,      ! SPECIFIC HUMIDITY
     +                           RH_IN,      ! RELATIVE HUMIDITY
     +                           TEMP_IN,    ! TEMPERATURE CONSISTENT WITH RADIATION
     +                           O3_IN,      ! OZONE
     +                           SHJ,
     +                           SHTJ,
     +                           CDNC_IN,    ! LIQUID CLOUD DROPLET NUMBER CONCENTRATION
     +                           Z_SFC,      ! GEOPOTENTIAL HEIGHT OF SURFACE ABOVE MSL
     +                           PSFC_IN,    ! SURFACE PRESSURE ! 2D INPUT
     +                           CSZ_IN,     ! COSINE OF SOLAR ZENITH ANGLE
     +                           SKT_IN,     ! SURFACE TEMPERATURE
     +                           LANDMASK_IN,! LAND,SEA ICE, OCEAN MASK
     +                           EMIS_IN,    ! SURFACE EMISSIVITY
     +                           LAT_IN,     ! LATITUDE IN RADIANS
     +                           LON_IN,     ! LONGITIDE IN DEGREES
     +                           ICERES,     ! FLAG THAT GRIDBOX UNDER SWATH
     +                           LLIDAR,     ! LIDAR VERTICAL GRID
     +                           LRADAR,     ! RADAR VERTICAL GRID
     +                           LLIDARTEMP, ! LIDAR CLOUD PHASE TEMPERATURE BINS
     +                           IL1,        ! SIZES, CUTOFFS AND FLAGS
     +                           IL2,
     +                           ILG,
     +                           LAY,
     +                           LEV,
     +                           NXLOC,
     +                           JLAT,
     +                           NSUBCOL,
     +                           CLDWATMIN,
     +                           SAVECOSP,
     +                           Iswath)

! Driver for COSP program as I would put it into the GCM

! Since have interest in testing off line will need to add extra stuff to
! read in test data and output simulator results

      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      USE MOD_COSP
      USE COSP_DEFS
      USE MOD_COSP_CERES_STATS
!     USE MOD_COSP_IO
      USE MOD_COSP_MODIS_SIMULATOR
      IMPLICIT NONE

! Input variables
      REAL, DIMENSION(ILG,LAY,NXLOC), INTENT(IN) ::
     + CLW_SUB,
     + CIC_SUB,
     + REL_SUB,
     + REI_SUB

      REAL, DIMENSION(ILG,LEV), INTENT(IN) ::
     + TINT_IN

      REAL, DIMENSION(ILG,LAY), INTENT(IN) ::
     + RMIX_IN,
     + SMIX_IN,
     + RREF_IN,
     + SREF_IN,
     + QV_IN,
     + RH_IN,
     + TEMP_IN,
     + O3_IN,
     + SHJ,
     + CDNC_IN

      REAL, DIMENSION(ILG,LEV), INTENT(IN) ::
     + SHTJ

      REAL, DIMENSION(ILG), INTENT(IN) ::
     + PSFC_IN,
     + CSZ_IN,
     + SKT_IN,
     + LANDMASK_IN,
     + EMIS_IN,
     + LAT_IN,
     + LON_IN,
     + Z_SFC

      INTEGER, DIMENSION(ILG), INTENT(IN) ::
     + ICERES

      INTEGER, INTENT(IN) ::
     + IL1,
     + IL2,
     + ILG,
     + LAY,
     + LEV,
     + NXLOC,
     + JLAT,
     + NSUBCOL,
     + Iswath

      REAL, INTENT(IN) ::
     + CLDWATMIN,
     + SAVECOSP

! Output variables

      INTEGER, DIMENSION(LEV_COSP_MAX), INTENT(OUT) ::
     + LLIDAR,
     + LRADAR

      INTEGER, DIMENSION(TEMP_COSP_MAX), INTENT(OUT) ::
     + LLIDARTEMP

! Local variables
      integer :: Ncolumns       ! Number of subcolumns in SCOPS
      integer :: Npoints        ! Number of gridpoints
      integer :: Nlevels        ! Number of levels

      integer,parameter :: ntsteps=1
      integer :: i,k,ip,it,n,il,ipnt,ir,isr,ize,icol,ibox

      type(cosp_config) :: cfg  ! Configuration options
      type(cosp_gridbox) :: gbx ! Gridbox information. Input for COSP
      type(cosp_subgrid) :: sgx ! Subgrid outputs
      type(cosp_sgradar) :: sgradar ! Output from radar simulator
      type(cosp_sglidar) :: sglidar ! Output from lidar simulator
      type(cosp_isccp)   :: isccp ! Output from ISCCP simulator
      type(cosp_misr)    :: misr ! Output from MISR simulator
      type(cosp_modis)   :: modis ! Output from MODIS simulator
      type(cosp_vgrid)   :: vgrid ! Information on vertical grid of stats
      type(cosp_radarstats) :: stradar ! Summary statistics from radar simulator
      type(cosp_lidarstats) :: stlidar ! Summary statistics from lidar simulator
      type(cosp_ceresstats) :: ceres   ! Statistics for CERES diagnostics

      real,dimension(:),allocatable :: lon,lat
      real,dimension(:,:),allocatable,target :: p,ph,zlev,zlev_half,T,
     1                     sh,rh,tca,cca,mr_lsliq,mr_lsice,mr_ccliq,
     2                     mr_ccice,fl_lsrain,fl_lssnow,fl_lsgrpl,
     3                     fl_ccrain,fl_ccsnow,dtau_s,dtau_c,dem_s,
     4                     dem_c,mr_ozone
      real,dimension(:,:,:),allocatable :: Reff
      real,dimension(:),allocatable :: skt,landmask,u_wind,
     1                                 v_wind
      integer :: t0,t1,count_rate,count_max
      integer :: Nlon,Nlat,geomode
      real :: ZenAng,co2,ch4,n2o,co,emsfc_lw
      integer,dimension(RTTOV_MAX_CHANNELS) :: Channels
      real,dimension(RTTOV_MAX_CHANNELS) :: Surfem
      integer :: platform,satellite,Instrument,Nchannels
      double precision :: time(ntsteps)=(/1.D0/)
      double precision :: time_bnds(ntsteps+1)=(/1.D0,2.D0/)
! New local variables
      real, dimension(ILG,LAY) :: DZ ! Layer thickness in meters
      REAL :: ROG

  !---------------- End of declaration of variables --------------

! PARAMETERS
      REAL, PARAMETER :: COSZ_MIN = 0.2             ! CUTOFF FOR DAYLIGHT PER ISCCP
      REAL, PARAMETER :: TAUCHK   = 0.000001 !-1.*log(0.9999999)
      REAL, PARAMETER :: THIRD    = 0.3333333333333
      REAL, PARAMETER :: CICMIN   = 0.00001         ! DEFINED ELSEWHERE IN MODEL.
      REAL, PARAMETER :: ZCDNMIN  = 1.0             ! DEFINED ELSEWHERE IN MODEL.
      REAL, PARAMETER :: ZCDNMAX  = 500.0           ! DEFINED ELSEWHERE IN MODEL.
      REAL, PARAMETER :: RU       = 1.6487213       ! DEFINED ELSEWHERE IN MODEL.
      REAL, PARAMETER :: CUT      = 0.001           ! DEFINED ELSEWHERE IN MODEL.

!
! COMMON BLOCKS
!
      REAL :: WW, TWW, RAYON, ASQ, GRAV, RGAS, RGOCP, RGOASQ, CPRES,
     1        RGASV, CPRESV

      COMMON /PARAMS / WW, TWW, RAYON, ASQ, GRAV, RGAS, RGOCP,
     1                 RGOASQ, CPRES, RGASV, CPRESV

! Set some of the the configuration flags passed in from GCM

      NPOINTS=IL2-IL1+1         ! Number of gridpoints
      NCOLUMNS=NXLOC            ! Number of subcolumns
      NLEVELS=LAY               ! Number of model levels


! When working with swaths there is the possibility that no points will be available, so
! we should just exit if this is the case.

      IF (IL2 .EQ. 0) RETURN

  !----------------------------------------------------------------------------------
  !-------------- RTTOV inputs
  !----------------------------------------------------------------------------------
      Platform=1                               ! satellite platform
      Satellite=15                             ! satellite
      Instrument=0                             ! instrument
      Nchannels=8                              ! Number of channels to be computed
!      Channels=(1,3,5,6,8,10,11,13)            ! Channel numbers (please be sure that
                                               ! you supply Nchannels)
!      Surfem=(0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0) ! Surface emissivity (please be sure
                                               ! that you supply Nchannels)
      ZenAng=50.0                              ! Satellite Zenith Angle
      CO2=5.241e-04                            ! Mixing ratios of trace gases
      CH4=9.139e-07
      N2O=4.665e-07
      CO=2.098e-07

! JNSC
  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Define the simulators that will be used and COSP output
  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      call set_config_flags(cfg)

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Allocate local arrays
  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      allocate(lon(Npoints),lat(Npoints),p(Npoints,Nlevels),
     1  ph(Npoints,Nlevels),zlev(Npoints,Nlevels),
     2  zlev_half(Npoints,Nlevels),T(Npoints,Nlevels),
     3  sh(Npoints,Nlevels),rh(Npoints,Nlevels),
     4  tca(Npoints,Nlevels),cca(Npoints,Nlevels),
     5  mr_lsliq(Npoints,Nlevels),mr_lsice(Npoints,Nlevels),
     6  mr_ccliq(Npoints,Nlevels),mr_ccice(Npoints,Nlevels),
     7  fl_lsrain(Npoints,Nlevels),fl_lssnow(Npoints,Nlevels),
     8  fl_lsgrpl(Npoints,Nlevels),fl_ccrain(Npoints,Nlevels),
     9  fl_ccsnow(Npoints,Nlevels),Reff(Npoints,Nlevels,N_HYDRO),
     1  dtau_s(Npoints,Nlevels),dtau_c(Npoints,Nlevels),
     2  dem_s(Npoints,Nlevels),dem_c(Npoints,Nlevels),skt(Npoints),
     3  landmask(Npoints),mr_ozone(Npoints,Nlevels),
     4  u_wind(Npoints),v_wind(Npoints))

!    Example that processes ntsteps. It always uses the same input data
!      wmode = 'replace'         ! Only for first iteration
      do i=1,1
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Read input geophysical variables from NetCDF file
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! input : surface to top
        ! geomode = 2 for (lon,lat) mode.
        ! geomode = 3 for (lat,lon) mode.
        ! In those modes it returns Nlon and Nlat with the correct values
!         call system_clock(t0,count_rate,count_max) !#! Only for testing purposes


        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Allocate memory for gridbox type
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
         call construct_cosp_gridbox(time(1),time_bnds,radar_freq,
     +    surface_radar,
     1    use_mie_tables,use_gas_abs,do_ray,melt_lay,k2,Npoints,Nlevels,
     2    Ncolumns,N_HYDRO,Nprmts_max_hydro,Naero,Nprmts_max_aero,
     3    Npoints_it,lidar_ice_type,isccp_topheight,
     4    isccp_topheight_direction,overlap,emsfc_lw,
     5    use_precipitation_fluxes,use_reff,Platform,Satellite,
     6    Instrument,Nchannels,ZenAng,channels(1:Nchannels),
     7    surfem(1:Nchannels),co2,ch4,n2o,co,gbx)

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Define new vertical grid
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
         call construct_cosp_vgrid(gbx,Nlr,use_vgrid,csat_vgrid,vgrid)

         IF (use_vgrid) THEN
            DO k = 1, Nlr
               LLIDAR(k) = vgrid%z(k)
               LRADAR(k) = vgrid%z(k)
            END DO ! k
         END IF

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Need grid for CALIPSO cloud temperature bins.
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
         DO k = 1, LIDAR_NTEMP
            LLIDARTEMP(k) = FLOOR(LIDAR_PHASE_TEMP(k)+273.15) ! In K instead of C
         END DO ! k

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Allocate memory for other types
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

         call construct_cosp_subgrid(Npoints, Ncolumns, Nlevels, sgx)

         call construct_cosp_sgradar(cfg,Npoints,Ncolumns,Nlevels,
     1                                                  N_HYDRO,sgradar)
         call construct_cosp_radarstats(cfg,Npoints,Ncolumns,
     1                                    vgrid%Nlvgrid,N_HYDRO,stradar)
         call construct_cosp_sglidar(cfg,Npoints,Ncolumns,Nlevels,
     1                                    N_HYDRO,PARASOL_NREFL,sglidar)
         call construct_cosp_lidarstats(cfg,Npoints,Ncolumns,
     1                      vgrid%Nlvgrid,N_HYDRO,PARASOL_NREFL,stlidar)
         call construct_cosp_isccp(cfg,Npoints,Ncolumns,Nlevels,isccp)

         call construct_cosp_modis(cfg,Npoints,modis)

         call construct_cosp_misr(cfg,Npoints,misr)

         call construct_cosp_ceresstats(Lceres_sim, ! Input
     1                                  Npoints,
     2                                  nceres,
     3                                  ceres)      ! Ouptut

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Compute various fields from GCM input
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
         call create_fields_cosp(gbx,      ! OUTPUT
     +                           sgx,
     +                           CLW_SUB,  ! INPUT
     +                           CIC_SUB,
     +                           REL_SUB,
     +                           REI_SUB,
     +                           TINT_IN,
     +                           RMIX_IN,
     +                           SMIX_IN,
     +                           RREF_IN,
     +                           SREF_IN,
     +                           QV_IN,
     +                           RH_IN,
     +                           TEMP_IN,
     +                           O3_IN,
     +                           CDNC_IN,
     +                           SHJ,
     +                           SHTJ,
     +                           Z_SFC,
     +                           PSFC_IN,
     +                           CSZ_IN,
     +                           SKT_IN,
     +                           LANDMASK_IN,
     +                           EMIS_IN,
     +                           LAT_IN,
     +                           LON_IN,
     +                           IL1,
     +                           IL2,
     +                           ILG,
     +                           LAY,
     +                           LEV,
     +                           NXLOC,
     +                           NSUBCOL,
     +                           CLDWATMIN,
     +                           COSZ_MIN,
     +                           RU,
     +                           RGAS,
     +                           GRAV)

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Call simulator
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
         call cosp(overlap,Ncolumns,cfg,vgrid,gbx,sgx,sgradar,sglidar,
     1             isccp,misr,modis,stradar,stlidar)

! Call subroutine to compute diagnotic fields needed for CERES
      IF (Lceres_sim) THEN
         ROG = RGAS/GRAV
! Compute the layer thickness in meters
         DO K = 1,LAY
            DO IL = IL1,IL2
               DZ(IL,K) = ROG*TEMP_IN(IL,K)
     1                     * LOG(SHTJ(IL,K+1)/SHTJ(IL,K))
            END DO ! IL
         END DO ! K
         CALL cosp_ceres_stats(isccp,        ! Input
     1                         CLW_SUB,
     2                         CIC_SUB,
     3                         REL_SUB,
     +                         sgx%dtau_s,
     +                         TEMP_IN,
     +                         CDNC_IN,
     +                         DZ,
     4                         Npoints,
     5                         Ncolumns,
     6                         nceres,
     7                         IL1,
     8                         IL2,
     9                         LAY,
     1                         ILG,
     2                         ceres)        ! Output


      END IF

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Accumulate fields into appropriate arrays
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! Assign output into arrays to be saved by GCM
! Use flags to decide what is to be assigned

! 1D fields

         ipnt = 1
         DO il = IL1, IL2

! ISCCP fields
! Cloud top pressure, albedo and optical thickness are weighted
! by the total cloud fraction
            IF (Lalbisccp) THEN
               IF (isccp%meanalbedocld(ipnt) .GT. -998.0 .AND.
     1             isccp%totalcldarea(ipnt) .GT. -998.0) THEN
                  albisccp(il) = albisccp(il)
     1                         + isccp%meanalbedocld(ipnt)
     2                         * isccp%totalcldarea(ipnt)*SAVECOSP
               END IF
            END IF

            IF (Ltauisccp) THEN
               IF (isccp%meantaucld(ipnt) .GT. -998.0 .AND.
     1             isccp%totalcldarea(ipnt) .GT. -998.0) THEN
                  tauisccp(il) = tauisccp(il)
     1                         + isccp%meantaucld(ipnt)
     2                         * isccp%totalcldarea(ipnt)*SAVECOSP
               END IF
            END IF


            IF (Lpctisccp) THEN
               IF (isccp%meanptop(ipnt) .GT. -998.0 .AND.
     1             isccp%totalcldarea(ipnt) .GT. -998.0) THEN
                  pctisccp(il) = pctisccp(il)
     1                         + isccp%meanptop(ipnt)
     2                         * isccp%totalcldarea(ipnt)*SAVECOSP
               END IF
            END IF

            IF (Lcltisccp) THEN
               IF (isccp%totalcldarea(ipnt) .GT. -998.0) THEN
                  cltisccp(il) = cltisccp(il)
     1                         + isccp%totalcldarea(ipnt)*SAVECOSP
               END IF
            END IF

            IF (Lmeantbisccp) THEN
               IF (isccp%meantb(ipnt) .GT. -998.0) THEN
                  meantbisccp(il) = meantbisccp(il)
     1                            + isccp%meantb(ipnt)*SAVECOSP
               END IF
            END IF

            IF (Lmeantbclrisccp) THEN
               IF (isccp%meantbclr(ipnt) .GT. -998.0) THEN
                  meantbclrisccp(il) = meantbclrisccp(il)
     1                               + isccp%meantbclr(ipnt)*SAVECOSP
               END IF
            END IF

            IF (Lisccp_sim) THEN
               sunl(il) = sunl(il)+ gbx%sunlit(ipnt)*SAVECOSP
            END IF

! CALIPSO fields

            IF (Lclhcalipso) THEN
               IF (stlidar%cldlayer(ipnt,3) .GT. -998.0) THEN
                  clhcalipso(il) = clhcalipso(il)
     1                           + stlidar%cldlayer(ipnt,3)*SAVECOSP
                  cnt_clhcalipso(il) = cnt_clhcalipso(il) + 1.0*SAVECOSP
               END IF
               IF (cfg%Linstant) THEN
                  i_clhcalipso(il) = stlidar%cldlayer(ipnt,3)
               END IF
            END IF

            IF (Lclmcalipso) THEN
               IF (stlidar%cldlayer(ipnt,2) .GT. -998.0) THEN
                  clmcalipso(il) = clmcalipso(il)
     1                           + stlidar%cldlayer(ipnt,2)*SAVECOSP
                  cnt_clmcalipso(il) = cnt_clmcalipso(il) + 1.0*SAVECOSP
               END IF
               IF (cfg%Linstant) THEN
                  i_clmcalipso(il) = stlidar%cldlayer(ipnt,2)
               END IF
            END IF

            IF (Lcllcalipso) THEN
               IF (stlidar%cldlayer(ipnt,1) .GT. -998.0) THEN
                  cllcalipso(il) = cllcalipso(il)
     1                           + stlidar%cldlayer(ipnt,1)*SAVECOSP
                  cnt_cllcalipso(il) = cnt_cllcalipso(il) + 1.0*SAVECOSP
               END IF
               IF (cfg%Linstant) THEN
                  i_cllcalipso(il) = stlidar%cldlayer(ipnt,1)
               END IF
            END IF

            IF (Lcltcalipso) THEN
               IF (stlidar%cldlayer(ipnt,4) .GT. -998.0) THEN
                  cltcalipso(il) = cltcalipso(il)
     1                           + stlidar%cldlayer(ipnt,4)*SAVECOSP
                  cnt_cltcalipso(il) = cnt_cltcalipso(il) + 1.0*SAVECOSP
               END IF
               IF (cfg%Linstant) THEN
                  i_cltcalipso(il) = stlidar%cldlayer(ipnt,4)
               END IF
            END IF

            IF (Lclhcalipsoliq) THEN
               IF (stlidar%cldlayer(ipnt,3) .GT. -998.0) THEN
                  clhcalipsoliq(il) = clhcalipsoliq(il)
     1                       + stlidar%cldlayerphase(ipnt,3,2)*SAVECOSP
                  cnt_clhcalipsoliq(il) = cnt_clhcalipsoliq(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lclmcalipsoliq) THEN
               IF (stlidar%cldlayer(ipnt,2) .GT. -998.0) THEN
                  clmcalipsoliq(il) = clmcalipsoliq(il)
     1                      + stlidar%cldlayerphase(ipnt,2,2)*SAVECOSP
                  cnt_clmcalipsoliq(il) = cnt_clmcalipsoliq(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcllcalipsoliq) THEN
               IF (stlidar%cldlayer(ipnt,1) .GT. -998.0) THEN
                  cllcalipsoliq(il) = cllcalipsoliq(il)
     1                     + stlidar%cldlayerphase(ipnt,1,2)*SAVECOSP
                  cnt_cllcalipsoliq(il) = cnt_cllcalipsoliq(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcltcalipsoliq) THEN
               IF (stlidar%cldlayer(ipnt,4) .GT. -998.0) THEN
                  cltcalipsoliq(il) = cltcalipsoliq(il)
     1                     + stlidar%cldlayerphase(ipnt,4,2)*SAVECOSP
                  cnt_cltcalipsoliq(il) = cnt_cltcalipsoliq(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lclhcalipsoice) THEN
               IF (stlidar%cldlayer(ipnt,3) .GT. -998.0) THEN
                  clhcalipsoice(il) = clhcalipsoice(il)
     1                    + stlidar%cldlayerphase(ipnt,3,1)*SAVECOSP
                  cnt_clhcalipsoice(il) = cnt_clhcalipsoice(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lclmcalipsoice) THEN
               IF (stlidar%cldlayer(ipnt,2) .GT. -998.0) THEN
                  clmcalipsoice(il) = clmcalipsoice(il)
     1                    + stlidar%cldlayerphase(ipnt,2,1)*SAVECOSP
                  cnt_clmcalipsoice(il) = cnt_clmcalipsoice(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcllcalipsoice) THEN
               IF (stlidar%cldlayer(ipnt,1) .GT. -998.0) THEN
                  cllcalipsoice(il) = cllcalipsoice(il)
     1                    + stlidar%cldlayerphase(ipnt,1,1)*SAVECOSP
                  cnt_cllcalipsoice(il) = cnt_cllcalipsoice(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcltcalipsoice) THEN
               IF (stlidar%cldlayer(ipnt,4) .GT. -998.0) THEN
                  cltcalipsoice(il) = cltcalipsoice(il)
     1                    + stlidar%cldlayerphase(ipnt,4,1)*SAVECOSP
                  cnt_cltcalipsoice(il) = cnt_cltcalipsoice(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lclhcalipsoun) THEN
               IF (stlidar%cldlayer(ipnt,3) .GT. -998.0) THEN
                  clhcalipsoun(il) = clhcalipsoun(il)
     1                    + stlidar%cldlayerphase(ipnt,3,3)*SAVECOSP
                  cnt_clhcalipsoun(il) = cnt_clhcalipsoun(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lclmcalipsoun) THEN
               IF (stlidar%cldlayer(ipnt,2) .GT. -998.0) THEN
                  clmcalipsoun(il) = clmcalipsoun(il)
     1                    + stlidar%cldlayerphase(ipnt,2,3)*SAVECOSP
                  cnt_clmcalipsoun(il) = cnt_clmcalipsoun(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcllcalipsoun) THEN
               IF (stlidar%cldlayer(ipnt,1) .GT. -998.0) THEN
                  cllcalipsoun(il) = cllcalipsoun(il)
     1                    + stlidar%cldlayerphase(ipnt,1,3)*SAVECOSP
                  cnt_cllcalipsoun(il) = cnt_cllcalipsoun(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF

            IF (Lcltcalipsoun) THEN
               IF (stlidar%cldlayer(ipnt,4) .GT. -998.0) THEN
                  cltcalipsoun(il) = cltcalipsoun(il)
     1                    + stlidar%cldlayerphase(ipnt,4,3)*SAVECOSP
                  cnt_cltcalipsoun(il) = cnt_cltcalipsoun(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF


! CloudSat+CALIPSO fields
            IF (Lcltlidarradar) THEN
               IF (stradar%radar_lidar_tcc(ipnt) .GT. -998.0) THEN
                  cltlidarradar(il) = cltlidarradar(il)
     1                              + stradar%radar_lidar_tcc(ipnt)
     2                              * SAVECOSP
                  cnt_cltlidarradar(il) = cnt_cltlidarradar(il)
     1                                  + 1.0*SAVECOSP
               END IF
            END IF
            ipnt = ipnt + 1
         END DO

! Several special fields > 1D

! ISCCP
         IF (Lclisccp) THEN
            DO IP = 1, 7 !NPTOP
               DO IT = 1, 7 !NTAUCLD
                  ipnt = 1
                  DO il = IL1, IL2
                     IF(isccp%fq_isccp(ipnt,IT,IP) .GT. -998.0) THEN
                        clisccp(IL,IT,IP) = clisccp(IL,IT,IP)
     1                                     + isccp%fq_isccp(ipnt,IT,IP)
     2                                     * SAVECOSP
                     END IF
                     ipnt = ipnt + 1
                  END DO
               END DO
            END DO
         END IF

! PARASOL
         IF (LparasolRefl) THEN
            DO IP = 1, PARASOL_NREFL
               ipnt = 1
               DO il = IL1, IL2
                  IF (stlidar%parasolrefl(ipnt,ip) .GT. -998.0) THEN
                     parasol_refl(IL,IP) = parasol_refl(IL,IP)
     1                                   + stlidar%parasolrefl(ipnt,ip)
     2                                   * SAVECOSP
                     cnt_parasol_refl(IL,IP) = cnt_parasol_refl(IL,IP)
     1                                       + 1.0*SAVECOSP
                  END IF
                  IF (cfg%Linstant) THEN
                    i_parasol_refl(il,ip) =
     1                                      stlidar%parasolrefl(ipnt,ip)
                  END IF
                  ipnt = ipnt + 1
               END DO
            END DO
         END IF


! 3D fields that might be interpolated to special levels or not
         IF (use_vgrid) THEN    ! Interpolate to specific heights
            DO N = 1, Nlr
               ipnt = 1
               DO il = IL1, IL2
                  IF (Lclcalipso) THEN
                     IF (stlidar%lidarcld(ipnt,N) .GT. -998.0) THEN
                        clcalipso(il,N) = clcalipso(il,N)
     1                                  + stlidar%lidarcld(ipnt,N)
     2                                  * SAVECOSP

                        cnt_clcalipso(il,N) = cnt_clcalipso(il,N)
     1                                      + 1.0*SAVECOSP
                     END IF
                     IF (cfg%Linstant) THEN
                        i_clcalipso(il,N) = stlidar%lidarcld(ipnt,N)
                     END IF
                  END IF

                  IF (Lclcalipsoliq) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,2)
     1                                               .GT. -998.0) THEN
                        clcalipsoliq(il,N) = clcalipsoliq(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,2)* SAVECOSP

                        cnt_clcalipsoliq(il,N) = cnt_clcalipsoliq(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsoice) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,1)
     1                                               .GT. -998.0) THEN
                        clcalipsoice(il,N) = clcalipsoice(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,1)* SAVECOSP

                        cnt_clcalipsoice(il,N) = cnt_clcalipsoice(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsoun) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,3)
     1                                               .GT. -998.0) THEN
                        clcalipsoun(il,N) = clcalipsoun(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,3)* SAVECOSP

                        cnt_clcalipsoun(il,N) = cnt_clcalipsoun(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF


                  IF (Lclcalipsotmp) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,1) .GT. -998.0) THEN
                        clcalipsotmp(il,N) = clcalipsotmp(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,1)* SAVECOSP

                        cnt_clcalipsotmp(il,N) = cnt_clcalipsotmp(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpliq) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,3) .GT. -998.0) THEN
                        clcalipsotmpliq(il,N) = clcalipsotmpliq(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,3)* SAVECOSP

                        cnt_clcalipsotmpliq(il,N) =
     1                          cnt_clcalipsotmpliq(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpice) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,2) .GT. -998.0) THEN
                        clcalipsotmpice(il,N) = clcalipsotmpice(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,2)* SAVECOSP

                        cnt_clcalipsotmpice(il,N) =
     1                          cnt_clcalipsotmpice(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpun) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,4) .GT. -998.0) THEN
                        clcalipsotmpun(il,N) = clcalipsotmpun(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,4)* SAVECOSP

                        cnt_clcalipsotmpun(il,N) =
     1                          cnt_clcalipsotmpun(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipso2) THEN
                     IF (stradar%lidar_only_freq_cloud(ipnt,N)
     1                   .GT. -998.0) THEN
                        clcalipso2(il,N) = clcalipso2(il,N) +
     1                             stradar%lidar_only_freq_cloud(ipnt,N)
     2                            *SAVECOSP
                        cnt_clcalipso2(il,N) = cnt_clcalipso2(il,N)
     1                                       + 1.0*SAVECOSP
                     END IF
                     IF (cfg%Linstant) THEN
                        i_clcalipso2(il,N) =
     1                             stradar%lidar_only_freq_cloud(ipnt,N)
                     END IF
                  END IF
                  ipnt = ipnt + 1
               END DO
            END DO
         ELSE
            DO N = 1, LAY
               ipnt = 1
               DO il = IL1, IL2
                  IF (Lclcalipso) THEN
                     IF (stlidar%lidarcld(ipnt,N) .GT. -998.0) THEN
                        clcalipso(il,N) = clcalipso(il,N)
     1                                  + stlidar%lidarcld(ipnt,N)
     2                                  * SAVECOSP
                        cnt_clcalipso(il,N) = cnt_clcalipso(il,N)
     1                                      + 1.0*SAVECOSP
                     END IF
                     IF (cfg%Linstant) THEN
                        i_clcalipso(il,N) = stlidar%lidarcld(ipnt,N)
                     END IF
                  END IF


                  IF (Lclcalipsoliq) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,2)
     1                                               .GT. -998.0) THEN
                        clcalipsoliq(il,N) = clcalipsoliq(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,2)* SAVECOSP

                        cnt_clcalipsoliq(il,N) = cnt_clcalipsoliq(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsoice) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,1)
     1                                               .GT. -998.0) THEN
                        clcalipsoice(il,N) = clcalipsoice(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,1)* SAVECOSP

                        cnt_clcalipsoice(il,N) = cnt_clcalipsoice(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsoun) THEN
                     IF (stlidar%lidarcldphase(ipnt,N,3)
     1                                               .GT. -998.0) THEN
                        clcalipsoun(il,N) = clcalipsoun(il,N)
     1                      + stlidar%lidarcldphase(ipnt,N,3)* SAVECOSP

                        cnt_clcalipsoun(il,N) = cnt_clcalipsoun(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF


                  IF (Lclcalipsotmp) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,1) .GT. -998.0) THEN
                        clcalipsotmp(il,N) = clcalipsotmp(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,1)* SAVECOSP

                        cnt_clcalipsotmp(il,N) = cnt_clcalipsotmp(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpliq) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,3) .GT. -998.0) THEN
                        clcalipsotmpliq(il,N) = clcalipsotmpliq(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,3)* SAVECOSP

                        cnt_clcalipsotmpliq(il,N) =
     1                          cnt_clcalipsotmpliq(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpice) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,2) .GT. -998.0) THEN
                        clcalipsotmpice(il,N) = clcalipsotmpice(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,2)* SAVECOSP

                        cnt_clcalipsotmpice(il,N) =
     1                          cnt_clcalipsotmpice(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipsotmpun) THEN
                     IF (stlidar%lidarcldtmp(ipnt,N,4) .GT. -998.0) THEN
                        clcalipsotmpun(il,N) = clcalipsotmpun(il,N)
     1                         + stlidar%lidarcldtmp(ipnt,N,4)* SAVECOSP

                        cnt_clcalipsotmpun(il,N) =
     1                          cnt_clcalipsotmpun(il,N) + 1.0*SAVECOSP
                     END IF
                  END IF

                  IF (Lclcalipso2) THEN
                     IF (stradar%lidar_only_freq_cloud(ipnt,N)
     1                   .GT. -998.0) THEN
                        clcalipso2(il,N) = clcalipso2(il,N) +
     1                             stradar%lidar_only_freq_cloud(ipnt,N)
     2                            *SAVECOSP
                        cnt_clcalipso2(il,N) = cnt_clcalipso2(il,N)
     1                                       + 1.0*SAVECOSP
                     END IF
                     IF (cfg%Linstant) THEN
                        i_clcalipso2(il,N) =
     1                             stradar%lidar_only_freq_cloud(ipnt,N)
                     END IF
                  END IF
                  ipnt = ipnt + 1
               END DO
            END DO
         END IF

! CFADS (2D histograms)

! CALIPSO

         IF (use_vgrid) THEN    ! Interpolate to specific heights
            IF (LcfadLidarsr532) THEN
               DO isr = 1, SR_BINS
                  DO N = 1, Nlr
                     ipnt = 1
                     DO il = IL1, IL2
                        IF (stlidar%cfad_sr(ipnt,isr,N) .GT. -998.0)THEN
                           cfad_lidarsr532(il,N,isr) =
     1                          cfad_lidarsr532(il,N,isr) +
     2                             stlidar%cfad_sr(ipnt,isr,N)*SAVECOSP
                        END IF
                        IF (cfg%Linstant) THEN
                           i_cfad_lidarsr532(il,N,isr) =
     1                                       stlidar%cfad_sr(ipnt,isr,N)
                        END IF
                        ipnt = ipnt + 1
                     END DO
                  END DO
               END DO
            ENDIF
         ELSE
            IF (LcfadLidarsr532) THEN
               DO isr = 1, SR_BINS
                  DO N = 1, LAY
                     ipnt = 1
                     DO il = IL1, IL2
                        IF (stlidar%cfad_sr(ipnt,isr,N) .GT. -998.0)THEN
                           cfad_lidarsr532(il,N,isr) =
     1                        cfad_lidarsr532(il,N,isr) +
     2                        stlidar%cfad_sr(ipnt,isr,N)*SAVECOSP
                        END IF
                        IF (cfg%Linstant) THEN
                           i_cfad_lidarsr532(il,N,isr) =
     1                                       stlidar%cfad_sr(ipnt,isr,N)
                        END IF
                        ipnt = ipnt + 1
                     END DO
                  END DO
               END DO
            ENDIF
         END IF

! CloudSat

         IF (use_vgrid) THEN    ! Interpolate to specific heights
            IF (LcfadDbze94) THEN
               DO ize = 1, DBZE_BINS
                  DO N = 1, Nlr
                     ipnt = 1
                     DO il = IL1, IL2
                        IF (stradar%cfad_ze(ipnt,ize,N) .GT. -998.0)THEN
                           cfad_dbze94(il,N,ize) =
     1                          cfad_dbze94(il,N,ize) +
     2                          stradar%cfad_ze(ipnt,ize,N)*SAVECOSP
                        END IF
                        IF (cfg%Linstant) THEN
                           i_cfad_dbze94(il,N,ize) =
     1                                       stradar%cfad_ze(ipnt,ize,N)
                        END IF
                        ipnt = ipnt + 1
                     END DO
                  END DO
               END DO
            ENDIF
         ELSE
            IF (LcfadDbze94) THEN
               DO ize = 1, DBZE_BINS
                  DO N = 1, LAY
                     ipnt = 1
                     DO il = IL1, IL2
                        IF (stradar%cfad_ze(ipnt,ize,N) .GT. -998.0)THEN
                           cfad_dbze94(il,N,ize) =
     1                          cfad_dbze94(il,N,ize) +
     2                          stradar%cfad_ze(ipnt,ize,N)*SAVECOSP
                        END IF
                        IF (cfg%Linstant) THEN
                           i_cfad_dbze94(il,N,ize) =
     1                                       stradar%cfad_ze(ipnt,ize,N)
                        END IF
                        ipnt = ipnt + 1
                     END DO
                  END DO
               END DO
            ENDIF
         END IF

! Tropography mask
! 3D array that bassically accumulates counts at each timestep when the vertical
! levels are above the surface.  If the diagnostics are output on the model layers
! then this is all ones.  If they are interpolated onto specific heights then the
! points below the surface will accumulate zeros and the ones above will accumulate ones.

         IF (use_vgrid) THEN    ! Interpolate to specific heights
            IF (LcfadDbze94 .OR. LcfadLidarsr532) THEN
               DO N = 1, Nlr
                  ipnt = 1
                  DO il = IL1, IL2
                     IF (vgrid%zu(N) .LE. gbx%zlev_half(ipnt,1)) THEN ! Below the surface
                        cosp_height_mask(il,N) = cosp_height_mask(il,N)
     1                                         + 0.0*SAVECOSP
                     ELSE       ! Below the surface
                        cosp_height_mask(il,N) = cosp_height_mask(il,N)
     1                                         + 1.0*SAVECOSP
                     END IF
                     ipnt = ipnt + 1
                  END DO ! il
               END DO ! N
            END IF
         ELSE ! On model levels (always above the surface)
            IF (LcfadDbze94 .OR. LcfadLidarsr532) THEN
               DO N = 1, LAY
                  ipnt = 1
                  DO il = IL1, IL2
                     cosp_height_mask(il,N) = cosp_height_mask(il,N)
     1                                      + 1.0*SAVECOSP
                     ipnt = ipnt + 1
                  END DO ! il
               END DO ! N
            ENDIF
         ENDIF

! Add extra fields here when needed in the future

! Accumulate the ISCCP output into pressure levels that can
! be used for CERES analysis as sampled along an orbital swath

      IF (Lceres_sim .AND. (Iswath .EQ. 1)) THEN
         DO ip = 1, nceres
            ipnt = 1
            DO il = IL1, IL2
               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0) THEN
                 s_ceres_cf(iceres(il),ip) = s_ceres_cf(iceres(il),ip)
     1                            + ceres%c_ceres_cf(ipnt,ip)*SAVECOSP

                 s_ceres_cnt(iceres(il),ip) = s_ceres_cnt(iceres(il),ip)
     1                                      + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_ctp(ipnt,ip) .GT. -998.0) THEN
                 s_ceres_ctp(iceres(il),ip) =
     1                s_ceres_ctp(iceres(il),ip)
     2                  + ceres%c_ceres_ctp(ipnt,ip)
     3                   *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP
               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_tau(ipnt,ip) .GT. -998.0) THEN
                 s_ceres_tau(iceres(il),ip) =
     1                s_ceres_tau(iceres(il),ip)
     2                  + ceres%c_ceres_tau(ipnt,ip)
     3                   *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP
               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_lntau(ipnt,ip) .GT. -998.0) THEN

                s_ceres_lntau(iceres(il),ip) =
     1               s_ceres_lntau(iceres(il),ip)
     2                + ceres%c_ceres_lntau(ipnt,ip)
     3                 *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP
               END IF

               IF (ceres%c_ceres_cfl(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_lwp(ipnt,ip) .GT. -998.0) THEN

                 s_ceres_lwp(iceres(il),ip) =
     1                s_ceres_lwp(iceres(il),ip)
     2                 + ceres%c_ceres_lwp(ipnt,ip)
     3                  *ceres%c_ceres_cfl(ipnt,ip)*SAVECOSP

                 s_ceres_cfl(iceres(il),ip) =
     1                s_ceres_cfl(iceres(il),ip)
     1                 + ceres%c_ceres_cfl(ipnt,ip)*SAVECOSP

                 s_ceres_cntl(iceres(il),ip) =
     1               s_ceres_cntl(iceres(il),ip) + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_cfi(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_iwp(ipnt,ip) .GT. -998.0) THEN

                 s_ceres_iwp(iceres(il),ip) =
     1                s_ceres_iwp(iceres(il),ip)
     2                 + ceres%c_ceres_iwp(ipnt,ip)
     3                  *ceres%c_ceres_cfi(ipnt,ip)*SAVECOSP

                 s_ceres_cfi(iceres(il),ip) = s_ceres_cfi(iceres(il),ip)
     1                             + ceres%c_ceres_cfi(ipnt,ip)*SAVECOSP

                 s_ceres_cnti(iceres(il),ip) =
     1                     s_ceres_cnti(iceres(il),ip) + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_rel(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_cdnc(ipnt,ip) .GT. -998.0 .AND.
     2             ceres%c_ceres_clm(ipnt,ip) .GT. -998.0) THEN

               s_ceres_rel(iceres(il),ip) =
     1              s_ceres_rel(iceres(il),ip)
     2               + ceres%c_ceres_rel(ipnt,ip)
     3                *ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

               s_ceres_cdnc(iceres(il),ip) =
     1              s_ceres_cdnc(iceres(il),ip)
     2               + ceres%c_ceres_cdnc(ipnt,ip)
     3                *ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

               s_ceres_clm(iceres(il),ip) = s_ceres_clm(iceres(il),ip)
     1                             + ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

               s_ceres_cntlm(iceres(il),ip) =
     1                       s_ceres_cntlm(iceres(il),ip) + 1.0*SAVECOSP
               END IF


               ipnt = ipnt + 1
            END DO
         END DO
      END IF

! Accumulate the ISCCP output into pressure levels that can
! be used for CERES analysis

      IF (Lceres_sim .AND. (Iswath .EQ. 0)) THEN
         DO ip = 1, nceres
            ipnt = 1
            DO il = IL1, IL2
               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0) THEN
                  ceres_cf(il,ip) = ceres_cf(il,ip)
     1                            + ceres%c_ceres_cf(ipnt,ip)*SAVECOSP

                  ceres_cnt(il,ip) = ceres_cnt(il,ip)
     1                             + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_ctp(ipnt,ip) .GT. -998.0) THEN

                  ceres_ctp(il,ip) = ceres_ctp(il,ip)
     1                             + ceres%c_ceres_ctp(ipnt,ip)
     2                              *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP

               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_tau(ipnt,ip) .GT. -998.0) THEN

                  ceres_tau(il,ip) = ceres_tau(il,ip)
     1                             + ceres%c_ceres_tau(ipnt,ip)
     2                              *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP

               END IF

               IF (ceres%c_ceres_cf(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_lntau(ipnt,ip) .GT. -998.0) THEN

                 ceres_lntau(il,ip) = ceres_lntau(il,ip)
     1                           + ceres%c_ceres_lntau(ipnt,ip)
     2                            *ceres%c_ceres_cf(ipnt,ip)*SAVECOSP

               END IF

               IF (ceres%c_ceres_cfl(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_lwp(ipnt,ip) .GT. -998.0) THEN

                  ceres_lwp(il,ip) = ceres_lwp(il,ip)
     1                             + ceres%c_ceres_lwp(ipnt,ip)
     2                              *ceres%c_ceres_cfl(ipnt,ip)*SAVECOSP

                  ceres_cfl(il,ip) = ceres_cfl(il,ip)
     1                             + ceres%c_ceres_cfl(ipnt,ip)*SAVECOSP

                  ceres_cntl(il,ip) = ceres_cntl(il,ip)
     1                              + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_cfi(ipnt,ip) .GT. -998.0 .AND.
     1             ceres%c_ceres_iwp(ipnt,ip) .GT. -998.0) THEN

                  ceres_iwp(il,ip) = ceres_iwp(il,ip)
     1                             + ceres%c_ceres_iwp(ipnt,ip)
     2                              *ceres%c_ceres_cfi(ipnt,ip)*SAVECOSP

                  ceres_cfi(il,ip) = ceres_cfi(il,ip)
     1                             + ceres%c_ceres_cfi(ipnt,ip)*SAVECOSP

                  ceres_cnti(il,ip) = ceres_cnti(il,ip)
     1                              + 1.0*SAVECOSP
               END IF

               IF (ceres%c_ceres_rel(ipnt,ip) .GT. -998.0   .AND.
     1             ceres%c_ceres_cdnc(ipnt,ip) .GT. -998.0 .AND.
     2             ceres%c_ceres_clm(ipnt,ip) .GT. -998.0) THEN

                  ceres_rel(il,ip) = ceres_rel(il,ip)
     1                             + ceres%c_ceres_rel(ipnt,ip)
     2                              *ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

                  ceres_cdnc(il,ip) = ceres_cdnc(il,ip)
     1                            + ceres%c_ceres_cdnc(ipnt,ip)
     2                             *ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

                  ceres_clm(il,ip) = ceres_clm(il,ip)
     1                            + ceres%c_ceres_clm(ipnt,ip)*SAVECOSP

                  ceres_cntlm(il,ip) = ceres_cntlm(il,ip) + 1.0*SAVECOSP
               END IF

               ipnt = ipnt + 1
            END DO
         END DO
      END IF
! MISR
      IF (Lclmisr) THEN
         ipnt = 1
         DO il = IL1, IL2
            MISR_cldarea(il) = MISR_cldarea(il)
     1                       + misr%MISR_cldarea(ipnt)*SAVECOSP

            MISR_mean_ztop(il) = MISR_mean_ztop(il)
     1                         + misr%MISR_meanztop(ipnt)
     2                          *misr%MISR_cldarea(ipnt)*SAVECOSP
            ipnt = ipnt + 1
         END DO !il

         DO ip = 1, MISR_N_CTH
            ipnt = 1
            DO il = IL1, IL2
               dist_model_layertops(il,ip) = dist_model_layertops(il,ip)
     1                + misr%misr_dist_model_layertops(ipnt,ip)*SAVECOSP
               ipnt = ipnt + 1
            END DO ! il
         END DO ! ip

         ibox = 1
         DO ip = 1, MISR_N_CTH
            DO it = 1, 7
               ipnt = 1
               DO il = IL1, IL2
                  fq_MISR_TAU_v_CTH(il,ibox) =
     1               fq_MISR_TAU_v_CTH(il,ibox)
     1                              + misr%fq_MISR(ipnt,it,ip)*SAVECOSP
                  ipnt = ipnt + 1
               END DO ! il
               ibox = ibox + 1
            END DO ! it
         END DO ! ip
      END IF

! MODIS
      IF (Lcltmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Total_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Total_Mean(il) =
     1           MODIS_Cloud_Fraction_Total_Mean(il)
     2          + modis%Cloud_Fraction_Total_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Lclwmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Water_Mean(il) =
     1           MODIS_Cloud_Fraction_Water_Mean(il)
     2          + modis%Cloud_Fraction_Water_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Lclimodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Ice_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Ice_Mean(il) =
     1           MODIS_Cloud_Fraction_Ice_Mean(il)
     2          + modis%Cloud_Fraction_Ice_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Lclhmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_High_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_High_Mean(il) =
     1           MODIS_Cloud_Fraction_High_Mean(il)
     2          + modis%Cloud_Fraction_High_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Lclmmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Mid_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Mid_Mean(il) =
     1           MODIS_Cloud_Fraction_Mid_Mean(il)
     2          + modis%Cloud_Fraction_Mid_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Lcllmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Low_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Low_Mean(il) =
     1           MODIS_Cloud_Fraction_Low_Mean(il)
     2          + modis%Cloud_Fraction_Low_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO !il
      END IF

      IF (Ltautmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Total_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Total_Mean(il) =
     1           MODIS_Optical_Thickness_Total_Mean(il)
     2          + modis%Optical_Thickness_Total_Mean(ipnt)
     3           *modis%Cloud_Fraction_Total_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Ltauwmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Water_Mean(il) =
     1           MODIS_Optical_Thickness_Water_Mean(il)
     2          + modis%Optical_Thickness_Water_Mean(ipnt)
     3           *modis%Cloud_Fraction_Water_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Ltauimodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Ice_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Ice_Mean(il) =
     1           MODIS_Optical_Thickness_Ice_Mean(il)
     2          + modis%Optical_Thickness_Ice_Mean(ipnt)
     3           *modis%Cloud_Fraction_Ice_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Ltautlogmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Total_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Total_LogMean(il) =
     1           MODIS_Optical_Thickness_Total_LogMean(il)
     2          + modis%Optical_Thickness_Total_LogMean(ipnt)
     3           *modis%Cloud_Fraction_Total_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Ltauwlogmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Water_LogMean(il) =
     1           MODIS_Optical_Thickness_Water_LogMean(il)
     2          + modis%Optical_Thickness_Water_LogMean(ipnt)
     3           *modis%Cloud_Fraction_Water_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Ltauilogmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Ice_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Optical_Thickness_Ice_LogMean(il) =
     1           MODIS_Optical_Thickness_Ice_LogMean(il)
     2          + modis%Optical_Thickness_Ice_LogMean(ipnt)
     3           *modis%Cloud_Fraction_Ice_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Lreffclwmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Particle_Size_Water_Mean(il) =
     1           MODIS_Cloud_Particle_Size_Water_Mean(il)
     2          + modis%Cloud_Particle_Size_Water_Mean(ipnt)
     3           *modis%Cloud_Fraction_Water_Mean(ipnt)*SAVECOSP
               END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Lreffclimodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Ice_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Particle_Size_Ice_Mean(il) =
     1           MODIS_Cloud_Particle_Size_Ice_Mean(il)
     2          + modis%Cloud_Particle_Size_Ice_Mean(ipnt)
     3           *modis%Cloud_Fraction_Ice_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Lpctmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Total_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Top_Pressure_Total_Mean(il) =
     1           MODIS_Cloud_Top_Pressure_Total_Mean(il)
     2          + modis%Cloud_Top_Pressure_Total_Mean(ipnt)
     3           *modis%Cloud_Fraction_Total_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Llwpmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Liquid_Water_Path_Mean(il) =
     1           MODIS_Liquid_Water_Path_Mean(il)
     2          + modis%Liquid_Water_Path_Mean(ipnt)
     3           *modis%Cloud_Fraction_Water_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Liwpmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Ice_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Ice_Water_Path_Mean(il) =
     1           MODIS_Ice_Water_Path_Mean(il)
     2          + modis%Ice_Water_Path_Mean(ipnt)
     3           *modis%Cloud_Fraction_Ice_Mean(ipnt)*SAVECOSP
            END IF
            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Llcdncmodis) THEN
         ipnt = 1
         DO il = IL1, IL2
            IF (modis%Cloud_Fraction_Water_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Liq_CDNC_Mean(il) =
     1           MODIS_Liq_CDNC_Mean(il)
     2          + modis%Liq_CDNC_Mean(ipnt)
     3           *modis%Cloud_Fraction_Warm_Mean(ipnt)*SAVECOSP

               MODIS_Liq_CDNC_GCM_Mean(il) =
     1           MODIS_Liq_CDNC_GCM_Mean(il)
     2          + modis%Liq_CDNC_GCM_Mean(ipnt)
     3           *modis%Cloud_Fraction_Warm_Mean(ipnt)*SAVECOSP
            END IF
	    IF (modis%Cloud_Fraction_Warm_Mean(ipnt) .GT. -998.0) THEN
               MODIS_Cloud_Fraction_Warm_Mean(il) =
     1            MODIS_Cloud_Fraction_Warm_Mean(il)
     2          + modis%Cloud_Fraction_Warm_Mean(ipnt)*SAVECOSP
            END IF

            ipnt = ipnt + 1
         END DO ! il
      END IF

      IF (Lclmodis) THEN
       ibox = 1
       DO ip = 1, a_numModisPressureBins
        DO it = 1, a_numModisTauBins+1
         ipnt = 1
         DO il = IL1, IL2
          IF (modis%Optical_Thickness_vs_Cloud_Top_Pressure(ipnt,it,ip)
     1                                                 .GT. -998.0) THEN
           MODIS_Optical_Thickness_vs_Cloud_Top_Pressure(il,ibox)=
     1       MODIS_Optical_Thickness_vs_Cloud_Top_Pressure(il,ibox)
     2      + modis%Optical_Thickness_vs_Cloud_Top_Pressure(ipnt,it,ip)
     3       *SAVECOSP
          END IF
          ipnt = ipnt + 1
         END DO ! il
         ibox = ibox + 1
        END DO ! it
       END DO ! ip
      END IF

      IF (Lcrimodis) THEN
       ibox = 1
       DO ip = 1, a_numModisReffIceBins
        DO it = 1, a_numModisTauBins+1
         ipnt = 1
         DO il = IL1, IL2
          IF (modis%Optical_Thickness_vs_reffICE(ipnt,it,ip)
     1                                                 .GT. -998.0) THEN
           MODIS_Optical_Thickness_vs_reffICE(il,ibox)=
     1        MODIS_Optical_Thickness_vs_reffICE(il,ibox)
     2      + modis%Optical_Thickness_vs_reffICE(ipnt,it,ip)*SAVECOSP
          END IF
          ipnt = ipnt + 1
         END DO ! il
         ibox = ibox + 1
        END DO ! it
       END DO ! ip
      END IF

      IF (Lcrlmodis) THEN
       ibox = 1
       DO ip = 1, a_numModisReffLiqBins
        DO it = 1, a_numModisTauBins+1
         ipnt = 1
         DO il = IL1, IL2
          IF (modis%Optical_Thickness_vs_reffLiq(ipnt,it,ip)
     1                                                 .GT. -998.0) THEN
           MODIS_Optical_Thickness_vs_reffLiq(il,ibox)=
     1        MODIS_Optical_Thickness_vs_reffLiq(il,ibox)
     2      + modis%Optical_Thickness_vs_reffLiq(ipnt,it,ip)*SAVECOSP
          END IF
          ipnt = ipnt + 1
         END DO ! il
         ibox = ibox + 1
        END DO ! it
       END DO ! ip
      END IF

        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ! Deallocate memory in derived types
        !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      call free_cosp_gridbox(gbx)
      call free_cosp_subgrid(sgx)
      call free_cosp_sgradar(sgradar)
      call free_cosp_radarstats(stradar)
      call free_cosp_sglidar(sglidar)
      call free_cosp_lidarstats(stlidar)
      call free_cosp_isccp(isccp)
      call free_cosp_modis(modis)
      call free_cosp_misr(misr)
      call free_cosp_vgrid(vgrid)
      call free_cosp_ceresstats(ceres)
      enddo

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Deallocate memory in local arrays
  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      deallocate(lon,lat,p,ph,zlev,zlev_half,T,sh,rh,tca,cca, mr_lsliq,
     1           mr_lsice,mr_ccliq,mr_ccice,fl_lsrain,fl_lssnow,
     2           fl_lsgrpl,fl_ccrain,fl_ccsnow,Reff,dtau_s,dtau_c,dem_s,
     3           dem_c,skt,landmask,mr_ozone,u_wind,v_wind)

  ! Time in s. Only for testing purposes
!      call system_clock(t1,count_rate,count_max)
!      print *,(t1-t0)*1.0/count_rate


      END SUBROUTINE COSP_SIM_DRIVER

      SUBROUTINE CREATE_FIELDS_COSP(gbx,
     +                              sgx,
     +                           CLW_SUB,  ! INPUT
     +                           CIC_SUB,
     +                           REL_SUB,
     +                           REI_SUB,
     +                           TINT_IN,
     +                           RMIX_IN,
     +                           SMIX_IN,
     +                           RREF_IN,
     +                           SREF_IN,
     +                           QV_IN,
     +                           RH_IN,
     +                           TEMP_IN,
     +                           O3_IN,
     +                           CDNC_IN,
     +                           SHJ,
     +                           SHTJ,
     +                           Z_SFC,
     +                           PSFC_IN,
     +                           CSZ_IN,
     +                           SKT_IN,
     +                           LANDMASK_IN,
     +                           EMIS_IN,
     +                           LAT_IN,
     +                           LON_IN,
     +                           IL1,
     +                           IL2,
     +                           ILG,
     +                           LAY,
     +                           LEV,
     +                           NXLOC,
     +                           NSUBCOL,
     +                           CLDWATMIN,
     +                           COSZ_MIN,
     +                           RU,
     +                           RGAS,
     +                           GRAV)

!
! Fill in the gbx and some of the sgx data using fields from GCM.
! Care must be taken with units and the real pain that COSP
! expects the input data to be orientated surface to TOA
! but the GCM provides everything TOA to surface
!
! We should change this at some point and clean up the code as well
! but we want to touch COSP as little as possible for CMIP5
!

      USE MOD_COSP_CONSTANTS
      USE MOD_COSP_TYPES
      IMPLICIT NONE

! Output variables
      type(cosp_gridbox),intent(inout) :: gbx ! Gridbox information.
      type(cosp_subgrid),intent(inout) :: sgx ! Subgrid outputs

! Input variables
      REAL, DIMENSION(ILG,LAY,NXLOC), INTENT(IN) ::
     + CLW_SUB,
     + CIC_SUB,
     + REL_SUB,
     + REI_SUB

      REAL, DIMENSION(ILG,LEV), INTENT(IN) ::
     + TINT_IN

      REAL, DIMENSION(ILG,LAY), INTENT(IN) ::
     + RMIX_IN,
     + SMIX_IN,
     + RREF_IN,
     + SREF_IN,
     + QV_IN,
     + RH_IN,
     + TEMP_IN,
     + O3_IN,
     + SHJ,
     + CDNC_IN

      REAL, DIMENSION(ILG,LEV), INTENT(IN) ::
     + SHTJ

      REAL, DIMENSION(ILG), INTENT(IN) ::
     + PSFC_IN,
     + CSZ_IN,
     + SKT_IN,
     + LANDMASK_IN,
     + EMIS_IN,
     + LAT_IN,
     + LON_IN,
     + Z_SFC

      INTEGER, INTENT(IN) ::
     + IL1,
     + IL2,
     + ILG,
     + LAY,
     + LEV,
     + NXLOC,
     + NSUBCOL

      REAL, INTENT(IN) ::
     + CLDWATMIN,
     + COSZ_MIN,
     + RU,
     + RGAS,
     + GRAV

! LOCAL VARIABLES
      REAL, DIMENSION(ILG,LAY) ::
     + RHO_AIR

      REAL ::
     + ROG,
     + RAD2DEG

      INTEGER ::
     + IL,
     + L,
     + LP1,
     + LM1,
     + LFLIP,
     + LFLIPP1,
     + LFLIPM1,
     + IPNT,
     + ICOL


! Set some variables
      ROG     = RGAS/GRAV
      RAD2DEG = 180.0/3.141592654

! Need the density of air (kg/m^3)

      DO L = 1,LAY
         DO IL = IL1, IL2
            RHO_AIR(IL,L) = SHJ(IL,L)*PSFC_IN(IL)/(RGAS*TEMP_IN(IL,L))
         END DO ! IL
      END DO ! L

! Work over surface variables

      ipnt = 1
      DO IL = IL1, IL2

! Is a gridpoint sunlit (1) or not (0)
         IF (CSZ_IN(IL) .GE. COSZ_MIN) THEN
            gbx%sunlit(ipnt) = 1.0
         ELSE
            gbx%sunlit(ipnt) = 0.0
         END IF

! Is it over land (1) or not (0)

         IF (LANDMASK_IN(IL) .LT. 0.5) THEN ! Land or sea-ice
            gbx%land(ipnt) = 1
         ELSE
            gbx%land(ipnt) = 0
         END IF

! Transfer skin temperature

         gbx%skt(ipnt) = SKT_IN(IL)

! Transfer surface emissivity
         gbx%isccp_emsfc_lw(ipnt) = EMIS_IN(IL)

! Transfer longitude
         gbx%longitude(ipnt) = LON_IN(IL)

! Transfer latitude
         gbx%latitude(ipnt) = LAT_IN(IL)*RAD2DEG

! Transfer surface pressure
         gbx%psfc(ipnt) = PSFC_IN(IL)

         ipnt = ipnt + 1
      END DO

! Fill in the gridbox fields that just need to be transferred
      LFLIP = 1
      DO L = LAY,1,-1
         ipnt = 1
         DO IL = IL1, IL2
            gbx%T(ipnt,LFLIP)                 = TEMP_IN(IL,L)
            gbx%q(ipnt,LFLIP)                 = RH_IN(IL,L)*100.0
            gbx%sh(ipnt,LFLIP)                = QV_IN(IL,L)
            gbx%mr_ozone(ipnt,LFLIP)          = O3_IN(IL,L)
            gbx%cdnc(ipnt,LFLIP)              = CDNC_IN(IL,L)

            gbx%mr_hydro(ipnt,LFLIP,I_LSRAIN) = RMIX_IN(IL,L)
            gbx%mr_hydro(ipnt,LFLIP,I_LSSNOW) = SMIX_IN(IL,L)
            gbx%mr_hydro(ipnt,LFLIP,I_LSGRPL) = 0.0
            gbx%mr_hydro(ipnt,LFLIP,I_CVRAIN) = 0.0
            gbx%mr_hydro(ipnt,LFLIP,I_CVSNOW) = 0.0

            gbx%Reff(ipnt,LFLIP,I_LSRAIN)     = RREF_IN(IL,L)
            gbx%Reff(ipnt,LFLIP,I_LSSNOW)     = SREF_IN(IL,L)
            gbx%Reff(ipnt,LFLIP,I_LSGRPL)     = 0.0
            gbx%Reff(ipnt,LFLIP,I_CVRAIN)     = 0.0
            gbx%Reff(ipnt,LFLIP,I_CVSNOW)     = 0.0

            ipnt = ipnt + 1
         END DO ! IL
         LFLIP = LFLIP + 1
      END DO ! L

! Fill in the pressure fields
! COSP seems to only need the lower pressure interface
!      ipnt = 1
!      DO IL = IL1, IL2
!         gbx%ph(ipnt,1) = SHTJ(IL,LEV)*PSFC_IN(IL)
!         ipnt = ipnt + 1
!      END DO                    ! IL

      LFLIP = 1
      DO L = LAY,1,-1
         ipnt = 1
         DO IL = IL1, IL2
            gbx%ph(ipnt,LFLIP) = SHTJ(IL,L+1)*PSFC_IN(IL)
            gbx%p(ipnt,LFLIP)  = SHJ(IL,L)*PSFC_IN(IL)
            ipnt = ipnt + 1
         END DO ! IL
         LFLIP = LFLIP + 1
      END DO ! L

! Fill in the mid-layer height fields
      ipnt = 1
      DO IL = IL1, IL2
         gbx%zlev(ipnt,1) = ROG*gbx%T(ipnt,1)
     1                    * LOG(gbx%psfc(ipnt)/gbx%p(ipnt,1))
         ipnt = ipnt + 1
      END DO ! IPNT

      LFLIP = LAY
      DO L = 2,LAY
         LM1 = L-1
         ipnt = 1
         DO IL = IL1, IL2
            gbx%zlev(ipnt,L) = gbx%zlev(ipnt,LM1)
     1       + ROG*TINT_IN(IL,LFLIP)* LOG(gbx%p(ipnt,LM1)/gbx%p(ipnt,L))
            ipnt = ipnt + 1
         END DO ! IL
         LFLIP = LFLIP-1
      END DO ! L

! Add the height of the topography to the height above surface to get the
! height above mean sea level
      DO L = 1,LAY
         ipnt = 1
         DO IL = IL1, IL2
            gbx%zlev(ipnt,L) = gbx%zlev(ipnt,L)+Z_SFC(IL)/GRAV
            ipnt = ipnt + 1
         END DO ! IL
      END DO ! L

! Fill in the interface height fields
! COSP seems to need the lower interface only
      ipnt = 1
      DO IL = IL1, IL2
         gbx%zlev_half(ipnt,1) = 0.0
         ipnt = ipnt + 1
      END DO ! ipnt

      DO L = 2,LAY
         LM1 = L-1
         ipnt = 1
         DO IL = IL1, IL2
            gbx%zlev_half(ipnt,L) = gbx%zlev_half(ipnt,LM1)
     1        + ROG*gbx%T(ipnt,LM1)*LOG(gbx%ph(ipnt,LM1)/gbx%ph(ipnt,L))
            ipnt = ipnt + 1
         END DO ! ipnt
      END DO ! L

! Add the height of the topography to the height above surface to get the
! height above mean sea level
      DO L = 1,LAY
         ipnt = 1
         DO IL = IL1, IL2
            gbx%zlev_half(ipnt,L) = gbx%zlev_half(ipnt,L)+Z_SFC(IL)/GRAV
            ipnt = ipnt + 1
         END DO ! IL
      END DO ! L

! Transfer the subcolumn information
! Wants cloud water contents in kg/kg, provided as g/m^3
! Expecting fields from surface to TOA, GCM provides from TOA to surface
      DO ICOL = 1, NXLOC
         LFLIP = 1
         DO L = LAY,1,-1
            ipnt = 1
            DO IL = IL1, IL2
               sgx%mr_liq(ipnt,ICOL,LFLIP)   = CLW_SUB(IL,L,ICOL)
     1                                       / (1000.0*RHO_AIR(IL,L))
               sgx%mr_ice(ipnt,ICOL,LFLIP)   = CIC_SUB(IL,L,ICOL)
     1                                       / (1000.0*RHO_AIR(IL,L))
               sgx%reff_liq(ipnt,ICOL,LFLIP) = REL_SUB(IL,L,ICOL)*1.0E-6 ! Microns to m
               sgx%reff_ice(ipnt,ICOL,LFLIP) = REI_SUB(IL,L,ICOL)*1.0E-6 ! Microns to m
               ipnt = ipnt + 1
            END DO              ! IL
            LFLIP = LFLIP + 1
         END DO                 ! L
      END DO ! ICOL

! Compute the cloud optical thickness and cloud emissivity for ISCCP simulator
      CALL CLOUD_OPT_PROPS_ISCCP(CLW_SUB, ! INPUT
     +                           CIC_SUB,
     +                           REL_SUB,
     +                           REI_SUB,
     +                           TEMP_IN,
     +                           SHTJ,
     1                           IL1,
     +                           IL2,
     +                           ILG,
     +                           NXLOC,
     +                           LAY,
     4                           RGAS,
     5                           GRAV,
     +                           CLDWATMIN,
     +                           RU,
     1                           SGX ) ! OUTPUT

      RETURN
      END SUBROUTINE

      SUBROUTINE SET_CONFIG_FLAGS(CFG)

! Set the numerous (logical) configuration flags
! Adopted from READ_COSP_OUTPUT_NL in the offline code
! Consistency checks are done in subroutine init_cosp

      USE MOD_COSP_TYPES
      USE COSP_DEFS

      IMPLICIT NONE

      type(cosp_config),intent(inout) :: cfg  ! Configuration options
! Set values using information from namelist

! Copy instrument flags to cfg structure
      cfg%Lradar_sim = Lradar_sim
      cfg%Llidar_sim = Llidar_sim
      cfg%Lisccp_sim = Lisccp_sim
      cfg%Lmodis_sim = Lmodis_sim
      cfg%Lmisr_sim  = Lmisr_sim
      cfg%Lrttov_sim = Lrttov_sim
      cfg%Lceres_sim = Lceres_sim

! Copy diagnostic flags to cfg structure
      cfg%Lalbisccp        = Lalbisccp
      cfg%Latb532          = Latb532
      cfg%Lboxptopisccp    = Lboxptopisccp
      cfg%Lboxtauisccp     = Lboxtauisccp
      cfg%LcfadDbze94      = LcfadDbze94
      cfg%LcfadLidarsr532  = LcfadLidarsr532
      cfg%Lclcalipso2      = Lclcalipso2
      cfg%Lclcalipso       = Lclcalipso
      cfg%Lclcalipsoliq    = Lclcalipsoliq
      cfg%Lclcalipsoice    = Lclcalipsoice
      cfg%Lclcalipsoun     = Lclcalipsoun
      cfg%Lclcalipsotmp    = Lclcalipsotmp
      cfg%Lclcalipsotmpliq = Lclcalipsotmpliq
      cfg%Lclcalipsotmpice = Lclcalipsotmpice
      cfg%Lclcalipsotmpun  = Lclcalipsotmpun
      cfg%Lclhcalipso      = Lclhcalipso
      cfg%Lclisccp         = Lclisccp
      cfg%Lcllcalipso      = Lcllcalipso
      cfg%Lclmcalipso      = Lclmcalipso
      cfg%Lcltcalipso      = Lcltcalipso
      cfg%Lclhcalipsoliq   = Lclhcalipsoliq
      cfg%Lcllcalipsoliq   = Lcllcalipsoliq
      cfg%Lclmcalipsoliq   = Lclmcalipsoliq
      cfg%Lcltcalipsoliq   = Lcltcalipsoliq
      cfg%Lclhcalipsoice   = Lclhcalipsoice
      cfg%Lcllcalipsoice   = Lcllcalipsoice
      cfg%Lclmcalipsoice   = Lclmcalipsoice
      cfg%Lcltcalipsoice   = Lcltcalipsoice
      cfg%Lclhcalipsoun    = Lclhcalipsoun
      cfg%Lcllcalipsoun    = Lcllcalipsoun
      cfg%Lclmcalipsoun    = Lclmcalipsoun
      cfg%Lcltcalipsoun    = Lcltcalipsoun


      cfg%Lcltlidarradar   = Lcltlidarradar
      cfg%Lpctisccp        = Lpctisccp
      cfg%Ldbze94          = Ldbze94
      cfg%Ltauisccp        = Ltauisccp
      cfg%Lcltisccp        = Lcltisccp
      cfg%Llongitude       = Llongitude
      cfg%Llatitude        = Llatitude
      cfg%LparasolRefl     = LparasolRefl
      cfg%LclMISR          = LclMISR
      cfg%Lmeantbisccp     = Lmeantbisccp
      cfg%Lmeantbclrisccp  = Lmeantbclrisccp
      cfg%Lfracout         = Lfracout
      cfg%LlidarBetaMol532 = LlidarBetaMol532
      cfg%Ltbrttov         = Ltbrttov

      cfg%Lcltmodis     = Lcltmodis
      cfg%Lclwmodis     = Lclwmodis
      cfg%Lclimodis     = Lclimodis
      cfg%Lclhmodis     = Lclhmodis
      cfg%Lclmmodis     = Lclmmodis
      cfg%Lcllmodis     = Lcllmodis
      cfg%Ltautmodis    = Ltautmodis
      cfg%Ltauwmodis    = Ltauwmodis
      cfg%Ltauimodis    = Ltauimodis
      cfg%Ltautlogmodis = Ltautlogmodis
      cfg%Ltauwlogmodis = Ltauwlogmodis
      cfg%Ltauilogmodis = Ltauilogmodis
      cfg%Lreffclwmodis = Lreffclwmodis
      cfg%Lreffclimodis = Lreffclimodis
      cfg%Lpctmodis     = Lpctmodis
      cfg%Llwpmodis     = Llwpmodis
      cfg%Liwpmodis     = Liwpmodis
      cfg%Lclmodis      = Lclmodis
      cfg%Lcrimodis     = Lcrimodis
      cfg%Lcrlmodis     = Lcrlmodis

      cfg%Lsimplereffmodis = Lsimplereffmodis
      cfg%Ltwotaumodis     = Ltwotaumodis
      cfg%Llcdncmodis      = Llcdncmodis

      cfg%Lswath           = Lswath
      cfg%Linstant         = Linstant

! Flag to perform the statistics
      cfg%Lstats = .false.
      if ((cfg%Lradar_sim).or.(cfg%Llidar_sim).or.(cfg%Lisccp_sim))
     1                                             cfg%Lstats = .true.

! Flag to control output to file
! Currently does nothing in GCM
      cfg%Lwrite_output = .false.
      if (cfg%Lstats.or.cfg%Lmisr_sim.or.cfg%Lrttov_sim) then
         cfg%Lwrite_output = .true.
      endif

      RETURN
      END SUBROUTINE SET_CONFIG_FLAGS

      SUBROUTINE CLOUD_OPT_PROPS_ISCCP(CLW_SUB, ! INPUT
     +                                 CIC_SUB,
     +                                 REL_SUB,
     +                                 REI_SUB,
     +                                 TEMP_IN,
     +                                 SHTJ,
     1                                 IL1,
     +                                 IL2,
     +                                 ILG,
     +                                 NXLOC,
     +                                 LAY,
     4                                 RGAS,
     5                                 GRAV,
     +                                 CLDWATMIN,
     +                                 RU,
     1                                 SGX)     ! OUTPUT


!
! Computes the optical properties at ~0.65 microns and
! 10.5 microns as needed for the ISCCP simulator
!
! Note that the fields saved the the variables in the sgx structure are
! orientated TOA to surface which is needed for ISCCP simulator
! Most of the other routines require surface to TOA

      USE MOD_COSP_TYPES
      IMPLICIT NONE

!
! INPUT VARIABLES
!
      INTEGER, INTENT(IN) ::
     1 IL1,
     2 IL2,
     3 ILG,
     4 NXLOC,
     5 LAY

      REAL,DIMENSION(ILG,LAY,NXLOC), INTENT(IN) ::
     1 CLW_SUB, ! g/m^3
     2 CIC_SUB, ! g/m^3
     3 REL_SUB, ! microns
     4 REI_SUB  ! microns

      REAL, DIMENSION(ILG,LAY), INTENT(IN) ::
     1 TEMP_IN

      REAL, DIMENSION(ILG,LAY+1), INTENT(IN) ::
     1 SHTJ

      REAL, INTENT(IN) ::
     1 RGAS,
     2 GRAV,
     3 CLDWATMIN,
     4 RU

!
! OUTPUT VARIABLES
!

      type(cosp_subgrid),intent(inout) :: sgx ! Subgridbox info

!
! LOCAL VARIABLES
!

      INTEGER ::
     1 IL,
     2 ICOL,
     3 ILAY,
     4 ILAY_FLIP,
     5 IPNT

      REAL ::
     1 REL,
     2 REI,
     3 INVREL,
     4 INVREI,
     5 CLW,
     6 CIC,
     7 TAULIQVIS,
     8 TAULIQIR,
     + TAUICEVIS,
     + TAUICEIR,
     9 DZ,
     2 ROG,
     3 TAU_VIS,
     4 TAU_IR,
     5 EMS_CLD

      ROG     = RGAS/GRAV

! COMPUTE THE CLOUD OPTICAL THICKNESS AT ~0.6 AND ~10.5 MICRONS
! THESE VALUES ARE FROM J. LI (JAN. 22, 2006)

      DO ICOL = 1,NXLOC
         ILAY_FLIP = 1
         DO ILAY = 1,LAY
            IPNT = 1
            DO IL = IL1,IL2

               DZ = ROG*TEMP_IN(IL,ILAY)
     1            * LOG(SHTJ(IL,ILAY+1)/SHTJ(IL,ILAY))

! Change units of cloud water contents from kg/kg back into g/m^3
               CLW = CLW_SUB(IL,ILAY,ICOL)
               CIC = CIC_SUB(IL,ILAY,ICOL)

               IF (CLW*DZ .GT. CLDWATMIN) THEN

                  REL    = REL_SUB(IL,ILAY,ICOL)
                  INVREL = 1.0/REL

! COMPUTE OPTICAL THICKNESS WATER CLOUDS
                  TAULIQVIS = CLW*(4.483e-04+INVREL*(1.501
     1                      + INVREL*(7.441e-01-INVREL*9.620e-01)))
                  TAULIQIR  = CLW*(0.14532e-01-0.47449e-03
     1                      * REL + INVREL*(0.22898e+01-INVREL
     2                      * (0.92402e+01-INVREL*0.100999e+02)))
               ELSE
                  TAULIQVIS = 0.0
                  TAULIQIR  = 0.0
               END IF

               IF (CIC*DZ .GT. CLDWATMIN) THEN

                  REI  = 1.5396*REI_SUB(IL,ILAY,ICOL) ! CONVERT TO GENERALIZED DIMENSION
                  INVREI = 1.0/REI

! COMPUTE OPTICAL THICKNESS ICE CLOUDS
                  TAUICEVIS = CIC
     1                      * (-0.303108e-04+0.251805e+01*INVREI)

                  TAUICEIR = CIC*(-7.627102e-03+3.406420
     1                     * INVREI-1.732583e+01*(INVREI**2))
               ELSE
                  TAUICEVIS = 0.0
                  TAUICEIR  = 0.0
               END IF

               TAU_VIS = (TAULIQVIS + TAUICEVIS)*DZ
               TAU_IR  = (TAULIQIR  + TAUICEIR)*DZ

               EMS_CLD = 1.0-EXP(-RU*TAU_IR)

               sgx%dtau_s(ipnt,icol,ilay_flip) = TAU_VIS
               sgx%dtau_c(ipnt,icol,ilay_flip) = 0.0
               sgx%dems_s(ipnt,icol,ilay_flip) = EMS_CLD
               sgx%dems_c(ipnt,icol,ilay_flip) = 0.0

               sgx%dtau_s_l(ipnt,icol,ilay_flip) = TAULIQVIS*DZ
               sgx%dtau_c_l(ipnt,icol,ilay_flip) = 0.0
               sgx%dems_s_l(ipnt,icol,ilay_flip) =
     1                                          1.0-EXP(-RU*TAULIQIR*DZ)
               sgx%dems_c_l(ipnt,icol,ilay_flip) = 0.0

               sgx%dtau_s_i(ipnt,icol,ilay_flip) = TAUICEVIS*DZ
               sgx%dtau_c_i(ipnt,icol,ilay_flip) = 0.0
               sgx%dems_s_i(ipnt,icol,ilay_flip) =
     1                                          1.0-EXP(-RU*TAUICEIR*DZ)
               sgx%dems_c_i(ipnt,icol,ilay_flip) = 0.0

               IPNT = IPNT + 1
            END DO              ! IPNT
            ILAY_FLIP = ILAY_FLIP+1
         END DO                 ! ILAY
      END DO                    ! ICOL

      RETURN
      END SUBROUTINE CLOUD_OPT_PROPS_ISCCP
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
