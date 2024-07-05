subroutine phtsyn3(ailcg,  fcanc, tcan, co2conc,  pressg,   fc, &
                         cflux,     qa, qswv,      ic,   thliq,isand, &
                         ta,   rmat,   coszs, xdiffus,  ilg, &
                         il1,    il2,   ig,     icc,   isnow, slai, &
                         fieldsm, wiltsm, fcancmx,  l2max, nol2pfts, &
  !    ---------------------- inputs above, outputs below ---------------
                         rc,  co2i1, co2i2, an_veg, rml_veg)
  !
  !               canadian terrestrial ecosystem model (ctem) v1.1
  !                       photosynthesis subroutine

  !     history:
  !
  !     * jul 31/13 - v. aurora.     final version for gcm17:
  !     *                            - sn data array tuned for new drngat=0.1.
  !     * aug 16/12 - j. melton      fixed gb constraint, removed incorrect
  !     *                            scaling of rml, made reals being treated
  !     *                            as ints more explicit, changed declaration
  !     *                            of usebb to real. also changed use of ta to
  !     *                            tcan for rh and gb calculations to ensure
  !     *                            consistency with rest of subroutine.
  !     * nov 15, 2011 - m.lazare.   new version for gcm15j+ to support
  !     *                            class_v3.5:
  !     *                            - sand and clay no longer passed in.
  !     *                            - isand passed in so automatic array
  !     *                              removed.
  !     *                            - fieldsm and wiltsm now passed in
  !     *                              (calculated else where in model)
  !     *                              so no need for other soil propery
  !     *                              automatic arrays.
  !     * nov 12, 2010 - m.lazare.   revised (cosmetic) to put if condition
  !     *                            on execution of loop 460 based on "fc"
  !     *                            (known in tsolvc6 as "fct") since
  !     *                            "qswv" (known in tsolvc6 as "qswnvc")
  !     *                            is only defined for fct>0. this modification
  !     *                            has been tested to give bit-for-bit the same
  !     *                            answer. the model runs ok without this for
  !     *                            the usual "noxlfqinitauto=on" but otherwise
  !     *                            crashes without the change.
  !     * apr 23, 2010 - v.arora/    previous version phtsyn2 for gcm15i:
  !     *                m.lazare.   - gamma_w now 0.25 instead of 0.425.
  !     *                            - qa is now input with rh as an
  !     *                              allocatable array, instead of rh
  !     *                              as input and ea,easat as allocatable
  !     *                              ARRAYS. THE LATTER TWO DON'T HAVE
  !     *                              to be arrays to calculate vpd and
  !     *                              doing it this way is more consistent
  !     *                              with the rest of the model.
  !     * 7 sep.  2001 - program to calculate stomatal conductance, to be
  !     * v. arora       used by class, by estimating photosynthesis and then
  !     *                relating photosynthesis to stomatal conductance
  !     *                previous version phtsyn).
  !
  !     1.  single-leaf & two-leaf combined version, can use either approach
  !     2.  can use either bwb or leuning type stomatal conductance formulation
  !     3.  also, can use smoothed average of the 3 limiting rates, min. of
  !         the 3 limiting rates, or min. of light and rubsico rates.
  !
  !     CLASS' 4 MAJOR VEGETATION TYPES ARE
  !
  !     1. needle leaf or tall coniferous (c3, deciduous and evergreen)
  !     2. broad leaf (c3, decd. and evrg.)
  !     3. arable & crops - (both c3 and c4)
  !     4. grasses, tundra, etc. (both c3 and c4)
  !
  !     but for photosynthesis we need to make distinction between c3 and
  !     c4, and deciduous and evergreen. so these 4 vegetation types get
  !     converted into the following 9
  !
  !     1. needle leaf evergreen, c3
  !     2. needle leaf deciduous, c3
  !     3. broad leaf evergreen, c3
  !     4. broad leaf cold deciduous, c3
  !     5. broad leaf dry deciduous, c3
  !     6. c3 crop
  !     7. c4 crop
  !     8. c3 green grass
  !     9. c4 green grass
  !
  !     inputs
  !
  !     ailcg     - green leaf area index for use by photosynthesis, m^2/m^2
  !     FCANC     - FRACTIONAL COVERAGE OF CTEM's 9 PFTs
  !     tcan      - canopy temperature, kelvin
  !     co2conc   - atmos. co2 in ppm, and then convert it to
  !                 partial pressure, pascals, co2a, for use in this subroutine
  !     pressg    - atmos. pressure, pascals
  !     fc        - sum of all fcanc over a given sub-area
  !     cflux     - aerodynamic conductance, m/s
  !     qa        - screen level humidity in kg/kg
  !     thliq     - liquid mois. content of 3 soil layers
  !     isand     - sand index.
  !     ta        - air temperature in kelvins
  !     rmat      - fraction of roots in each layer (grid cell, vegetation, layer)
  !     coszs     - cos of zenith angle
  !     xdiffus   - fraction of diffused par
  !     qswv      - absorbed visible part of shortwave radiation, w/m^2
  !     ic        - no. of class vegetation types, 4
  !     ICC       - NO. OF CTEM's PFTs, CURRENTLY 9
  !     ig        - no. of soil layers, 3
  !     ilg       - no. of grid cells in latitude circle
  !     il1, il2  - il1=1, il2=ilg
  !     isnow     - integer (0 or 1) telling if phtsyn is to be run over
  !                 canopy over snow or canopy over ground subarea
  !     slai      - storage lai. this lai is used for phtsyn even if actual
  !                 lai is zero. estimate of net photosynthesis based on
  !                 slai is used for initiating leaf onset. see phenolgy
  !                 subroutine for more details.
  !     fieldsm   - soil field capacity.
  !     wiltsm    - soil wilt capacity.
  !     FCANCMX   - MAX. FRACTIONAL COVERAGES OF CTEM's 8 PFTs. THIS IS
  !                 different from fcanc and fcancs (which may vary with
  !                 SNOW DEPTH). FCANCMX DOESN'T CHANGE, UNLESS OF
  !                 course its changed by land use change or dynamic vegetation.
  !     l2max     - max. number of level 2 pfts
  !     nol2max   - number of level 2 ctem pfts
  !
  !     outputs
  !
  !     rc        - grid-averaged stomatal resistance, s/m
  !     co2i1     - intercellular co2 concentration from the previous time
  !                 step which gets updated for the single leaf or the sunlit
  !                 part of the two leaf model
  !     co2i2     - intercellular co2 concentration for the shaded part of
  !                 the two leaf model from the previous time step
  !     an_veg    - net photosynthesis rate, u mol co2/m2.s for each pft
  !     rml_veg   - leaf respiration rate, u mol co2/m2.s for each pft
  !
  !     ------------------------------------------------------------------
  !
  implicit none
  !
  integer, intent(in)       :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in)       :: ic !<
  integer, intent(in)       :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)       :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)       :: ig !<
  integer, intent(in)       :: icc !<
  integer, intent(in)       :: isnow !<
  integer, intent(in)       :: nol2pfts(ic) !<
  integer, intent(in)       :: l2max !<
  real, intent(in) :: fcanc(ilg,icc) !<
  real, intent(in) :: ailcg(ilg,icc) !<
  real, intent(inout) :: tcan(ilg) !<
  real, intent(in) :: fc(ilg) !<
  real, intent(in) :: cflux(ilg) !<
  real, intent(in) :: slai(ilg,icc) !<
  real, intent(in) :: qa(ilg) !<
  real, intent(in)   :: co2conc(ilg) !<
  real, intent(in)       :: pressg(ilg)   !< Surface pressure \f$[Pa]\f$
  real, intent(inout)       :: rml_veg(ilg,icc) !<
  real, intent(inout)       :: an_veg(ilg,icc) !<
  real, intent(in)       :: qswv(ilg) !<
  real, intent(in)       :: ta(ilg) !<
  real, intent(in)       :: rmat(ilg,icc,ig) !<
  real, intent(inout)       :: co2i1(ilg,icc) !<
  real, intent(inout)       :: co2i2(ilg,icc) !<
  real, intent(in)       :: thliq(ilg,ig) !<
  real, intent(in)       :: fieldsm(ilg,ig) !<
  real, intent(in)       :: wiltsm(ilg,ig) !<
  real, intent(in)       :: fcancmx(ilg,icc) !<
  real, intent(inout)         :: rc(ilg) !<
  real, intent(in)         :: coszs(ilg) !<
  real, intent(in)         :: xdiffus(ilg) !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<

  integer :: kk !<
  parameter (kk=12)  ! product of class pfts and l2max (4 x 3 = 12)
  !

  integer, dimension(:,:), allocatable  :: useslai !<
  integer, dimension(:), allocatable    :: sort !<

  real, dimension(:), allocatable       :: fc_test !<
  real, dimension(:), allocatable       :: sigma !<
  real, dimension(:), allocatable       :: tgamma !<
  real, dimension(:), allocatable       :: kc !<
  real, dimension(:), allocatable       :: ko !<
  real, dimension(:), allocatable       :: ipar !<
  real, dimension(:), allocatable       :: gb !<
  real, dimension(:), allocatable       :: rh !<
  real, dimension(:), allocatable       :: vpd !<
  real, dimension(:), allocatable       :: o2_conc !<
  real, dimension(:), allocatable       :: co2a !<
  real, dimension(:), allocatable       :: usebb !<

  real, dimension(:,:), allocatable     :: useailcg !<
  real, dimension(:,:), allocatable     :: sm_func !<
  real, dimension(:,:), allocatable     :: ave_sm_func !<
  real, dimension(:,:), allocatable     :: vmaxc !<
  real, dimension(:,:), allocatable     :: je3 !<
  real, dimension(:,:), allocatable     :: vmuns1 !<
  real, dimension(:,:), allocatable     :: vmuns2 !<
  real, dimension(:,:), allocatable     :: vmuns3 !<
  real, dimension(:,:), allocatable     :: vmuns !<
  real, dimension(:,:), allocatable     :: vm !<
  real, dimension(:,:), allocatable     :: co2i !<
  real, dimension(:,:), allocatable     :: prev_co2i !<
  real, dimension(:,:), allocatable     :: fpar !<
  real, dimension(:,:), allocatable     :: jc !<
  real, dimension(:,:), allocatable     :: jc1 !<
  real, dimension(:,:), allocatable     :: jc2 !<
  real, dimension(:,:), allocatable     :: jc3 !<
  real, dimension(:,:), allocatable     :: je !<
  real, dimension(:,:), allocatable     :: je1 !<
  real, dimension(:,:), allocatable     :: je2 !<
  real, dimension(:,:), allocatable     :: js !<
  real, dimension(:,:), allocatable     :: a_veg !<
  real, dimension(:,:), allocatable     :: rc_veg !<
  real, dimension(:,:), allocatable     :: gctu !<
  real, dimension(:,:), allocatable     :: gcmin !<
  real, dimension(:,:), allocatable     :: gcmax !<
  real, dimension(:,:), allocatable     :: vpd_term !<
  real, dimension(:,:), allocatable     :: co2ls !<
  real, dimension(:,:), allocatable     :: gc !<
  !    -----------------------------------------------------------------
  !                 variables used only for the two leaf model
  !
  real, dimension(:), allocatable :: ipar_sun !<
  real, dimension(:), allocatable :: ipar_sha !<

  real, dimension(:,:), allocatable     :: gdir !<
  real, dimension(:,:), allocatable     :: kb !<
  real, dimension(:,:), allocatable     :: fpar_sun !<
  real, dimension(:,:), allocatable     :: fpar_sha !<
  real, dimension(:,:), allocatable     :: vmaxc_sun !<
  real, dimension(:,:), allocatable     :: vmaxc_sha !<
  real, dimension(:,:), allocatable     :: vmuns1_sun !<
  real, dimension(:,:), allocatable     :: vmuns1_sha !<
  real, dimension(:,:), allocatable     :: vmuns_sun !<
  real, dimension(:,:), allocatable     :: vmuns_sha !<
  real, dimension(:,:), allocatable     :: vm_sun !<
  real, dimension(:,:), allocatable     :: vm_sha !<
  real, dimension(:,:), allocatable     :: co2i_sun !<
  real, dimension(:,:), allocatable     :: prev_co2i_sun !<
  real, dimension(:,:), allocatable     :: co2i_sha !<
  real, dimension(:,:), allocatable     :: prev_co2i_sha !<
  real, dimension(:,:), allocatable     :: jc1_sun !<
  real, dimension(:,:), allocatable     :: jc1_sha !<
  real, dimension(:,:), allocatable     :: jc3_sun !<
  real, dimension(:,:), allocatable     :: jc3_sha !<
  real, dimension(:,:), allocatable     :: jc_sun !<
  real, dimension(:,:), allocatable     :: jc_sha !<
  real, dimension(:,:), allocatable     :: je1_sun !<
  real, dimension(:,:), allocatable     :: je1_sha !<
  real, dimension(:,:), allocatable     :: je2_sun !<
  real, dimension(:,:), allocatable     :: je2_sha !<
  real, dimension(:,:), allocatable     :: je_sun !<
  real, dimension(:,:), allocatable     :: je_sha !<
  real, dimension(:,:), allocatable     :: js_sun !<
  real, dimension(:,:), allocatable     :: js_sha !<
  real, dimension(:,:), allocatable     :: a_veg_sun !<
  real, dimension(:,:), allocatable     :: a_veg_sha !<
  real, dimension(:,:), allocatable     :: rml_sun !<
  real, dimension(:,:), allocatable     :: rml_sha !<
  real, dimension(:,:), allocatable     :: an_sun !<
  real, dimension(:,:), allocatable     :: an_sha !<
  real, dimension(:,:), allocatable     :: co2ls_sun !<
  real, dimension(:,:), allocatable     :: co2ls_sha !<
  real, dimension(:,:), allocatable     :: ailcg_sun !<
  real, dimension(:,:), allocatable     :: ailcg_sha !<
  real, dimension(:,:), allocatable     :: gc_sun !<
  real, dimension(:,:), allocatable     :: gc_sha !<
  real, dimension(:,:), allocatable     :: gctu_sun !<
  real, dimension(:,:), allocatable     :: gctu_sha !<

  integer       :: i !<
  integer       :: j !<
  integer       :: it_count !<
  integer       :: reqiter !<
  integer       :: leafopt !<
  integer       :: ps_coup !<
  integer       :: isc4(kk) !<
  integer       :: k1 !<
  integer       :: k2 !<
  integer       :: icount !<
  integer       :: m !<
  integer       :: n !<
  !
  real :: inico2i(kk) !<
  !
  real   :: alpha(kk) !<
  real   :: omega(kk) !<
  real   :: smscale(kk) !<
  real   :: tfrez !<
  real   :: std_press !<
  !
  real       :: vmax(kk) !<
  real       :: kn(kk) !<
  real       :: tup(kk) !<
  real       :: q10_funcn !<
  real       :: tlow(kk) !<
  real       :: q10_func !<
  real       :: ca !<
  real       :: cb !<
  real       :: q10_funcd !<
  !
  real         :: mm(kk) !<
  real         :: bb(kk) !<
  real         :: vpd0(kk) !<
  real         :: q10 !<
  real         :: sn(kk) !<
  real         :: co2imax !<
  real         :: zero !<
  real         :: rmlcoeff(kk) !<
  !
  real         :: temp_b !<
  real         :: temp_c !<
  real         :: temp_r !<
  real         :: temp_q1 !<
  real         :: temp_q2 !<
  real         :: temp_jp !<
  real         :: beta1 !<
  real         :: beta2 !<
  real         :: temp_an !<
  !
  !     n_effect(ilg), gamma_w, gamma_m for limiting co2 uptake
  !
  real :: chi(kk) !<
  real :: delta_co2(ilg) !<
  real :: n_effect(ilg) !<
  real :: gamma_w !<
  real :: gamma_m !<
  logical :: smooth !<
  logical :: min2 !<
  logical :: min3 !<
  !
  !
  real :: temp_phi1 !<
  real :: temp_phi2 !<
  real :: ea !<
  real :: easat !<
  real :: t_temp(ilg) !<
  !     -----------------------------------------------------------------
  !
  !     constants and parameters used in the photosynthesis model. also
  !     note the structure of vectors which clearly shows the class
  !     pfts (along rows) and ctem sub-pfts (along columns)
  !
  !     needle leaf |  evg       dcd       ---
  !     broad leaf  |  evg   dcd-cld   dcd-dry
  !     crops       |   c3        c4       ---
  !     grasses     |   c3        c4       ---
  !
  !     canopy light/nitrogen extinction coefficient - this basically
  !     assumes that mean profile of nitrogen is same as that for
  !     time mean profile of radiation - the assumption made by single
  !     big-leaf models
  data   kn/0.50, 0.50, 0.00, &
           0.50, 0.50, 0.50, &
           0.40, 0.48, 0.00, &
           0.46, 0.44, 0.00/
  !
  !     lower and upper temperature limits for photosynthesis, kelvin
  !     lower limit in celcius /-5, -5, --,
  !                              0,  0,  0,
  !                             -3,  5, --,
  !                             -1, 10, --/
  data tlow/268.1, 268.1, 0.000, &
           273.1, 273.1, 273.1, &
           270.1, 278.1, 0.000, &
           272.1, 283.1, 0.000/
  !
  !     upper limit in celcius /34, 34, --,
  !                             45, 37, 37,
  !                             42, 42, --,
  !                             40, 50, --/
  !    jm changed pft 3 to 45 deg following
  !    ito and oikawa 2000.
  data  tup/307.1, 307.1, 0.000, &
           318.1, 310.1, 310.1, &
           315.1, 315.1, 0.000, &
           313.1, 323.1, 0.000/
  !
  !     array telling which vegetation type is c4
  data  isc4/0, 0, 0, &
            0, 0, 0, &
            0, 1, 0, &
            0, 1, 0/
  !
  !     quantum efficiencies, values of 0.08 & 0.04 are used for c3 and
  !     c4 plants, respectively
  data  alpha/0.08, 0.08, 0.00, &
             0.08, 0.08, 0.08, &
             0.08, 0.04, 0.00, &
             0.08, 0.04, 0.00/
  !
  !     leaf scaterring coefficients, values of 0.15 & 0.17 are used
  !     for c3 and c4 plants, respectively
  data  omega/0.15, 0.15, 0.00, &
             0.15, 0.15, 0.15, &
             0.15, 0.17, 0.00, &
             0.15, 0.17, 0.00/
  !
  !     parameter m used in bwb photosynthesis-stomatal conductance
  !     coupling.
  !
  data  mm/9.0, 9.0, 0.0, &
         12.0,12.0,12.0, &
         12.0, 6.0, 0.0, &
         12.0, 6.0, 0.0/
  !
  !     parameter b used in bwb photosynthesis-stomatal conductance
  !     coupling.
  data  bb/0.01, 0.01, 0.00, &
          0.01, 0.01, 0.01, &
          0.01, 0.04, 0.00, &
          0.01, 0.04, 0.00/
  !
  !     parameter vpd0 used in leuning type photosynthesis - stomatal
  !     conductance coupling, in pascals
  data vpd0/2000., 2000., 0.000, &
           2000., 2000., 2000., &
           1500., 1500., 0.000, &
           1500., 1500., 0.000/
  !
  !     exponent for soil moisture stress. for sn equal to 1, photosynthesis
  !     decreases linearly with soil moisture, and of course non-linearly
  !     for values higher than 1. when sn is about 10, photosynthesis does
  !     not start decreasing until about soil moisture is half way between
  !     wilting point and field capacity.
  !
  !     pft 3 has a higher value to emulate deep roots giving access to
  !     ground water. jm 26.06.2012
  data sn/4.0, 4.0, 0.0, &
         7.0, 4.0, 4.0, &
         4.0, 4.0, 0.0, &
         4.0, 4.0, 0.0/
  !
  !     additional constrain of soil moisture stress on photosynthesis.
  !     this can be used to simulate the effect of irrigation for crops.
  !
  data smscale/0.0, 0.0, 0.0, &
              0.0, 0.0, 0.0, &
              0.1, 0.1, 0.0, &
              0.0, 0.0, 0.0/
  !
  !     max. photosynthetic rate, mol co2 m^-2 s^-1
  !     values are mainly derived from katthe et al. 2009 which
  !     DOESN'T INCLUDE C4
  data vmax/35.0e-06,  40.0e-06, 0.00e-06, &
           51.0e-06,  67.0e-06, 40.0e-06, &
           100.0e-06, 40.0e-06, 0.00e-06, &
           75.0e-06, 15.0e-06, 0.00e-06/

  !     needle leaf |  evg       dcd       ---
  !     broad leaf  |  evg   dcd-cld   dcd-dry
  !     crops       |   c3        c4       ---
  !     grasses     |   c3        c4       ---

  !
  !     no. of iterations for calculating intercellular co2 concentration
  data  reqiter/4/
  !
  !     max. intercellular co2 concentration, pascals
  data co2imax/2000.00/
  !
  !     photosynthesis coupling or curvature coefficients
  data beta1/0.950/
  data beta2/0.990/
  !
  !     parameter to initialize intercellular co2 conc.
  data  inico2i/0.65, 0.65, 0.00, &
               0.65, 0.65, 0.65, &
               0.65, 0.37, 0.00, &
               0.65, 0.37, 0.00/
  !
  !     leaf maintenance respiration coefficients
  data  rmlcoeff/0.015, 0.017, 0.000, &
                0.020, 0.015, 0.015, &
                0.015, 0.025, 0.000, &
                0.013, 0.025, 0.000/
  !
  !     freezing temperature
  data tfrez/273.16/
  !
  !     standard atmos. pressure
  data std_press/101325.0/
  !
  !     zero
  data zero/1.e-20/
  !
  !     additional parameters for two-leaf model
  !     leaf angle distribution
  data  chi/0.01,  0.01, 0.00, &
           0.17,  0.17, 0.17, &
          -0.30, -0.30, 0.00, &
          -0.30, -0.30, 0.00/
  !
  !     photosynthesis down regulation parameters
  !     equivalent co2 fertilization effect that we want model to yield
  data gamma_w/0.40/
  !
  !     equivalent co2 fertilization effect that model actually gives
  !     without any photosynthesis down-regulation
  data gamma_m/0.95/

  !     --------------------------------------------------------------
  !     decide here if we want to use single leaf or two-leaf model
  !     choose 1 for single-leaf model, and 2 for two-leaf model
  !
  leafopt=1
  !
  !     decide if we want to use bwb (1) or leuning type (2) photosynthesis
  !     stomatal conductance coupling
  !
  ps_coup=2
  !
  !     decide if we want to estimate photosynthetic rate as a smoothed
  !     average of the 3 limiting rates, or as a minimum of the 3 limiting
  !     rates, or as a minimum of the rubsico and light limiting rates
  !
  smooth=.true.
  min2=.false.
  min3=.false.
  !
  !     --------------------------------------------------------------
  !
  !
  allocate(useslai(ilg,icc))
  allocate(sort(icc))
  allocate(usebb(icc))

  allocate(fc_test(ilg))
  allocate(useailcg(ilg,icc))
  allocate(sm_func(ilg,ig))
  allocate(ave_sm_func(ilg,icc))

  allocate(vmaxc(ilg,icc))
  allocate(je3(ilg,icc))
  allocate(vmuns1(ilg,icc), vmuns2(ilg,icc), vmuns3(ilg,icc))
  allocate(vmuns(ilg,icc))
  allocate(vm(ilg,icc))
  allocate(sigma(ilg))
  allocate(tgamma(ilg))
  allocate(kc(ilg))
  allocate(ko(ilg))
  allocate(co2i(ilg,icc), prev_co2i(ilg,icc))
  allocate(fpar(ilg,icc))
  allocate(jc(ilg,icc))
  allocate(jc1(ilg,icc), jc2(ilg,icc), jc3(ilg,icc))
  allocate(je(ilg,icc), je1(ilg,icc), je2(ilg,icc))
  allocate(ipar(ilg))
  allocate(js(ilg,icc))
  allocate(a_veg(ilg,icc))
  allocate(gb(ilg))
  allocate(rc_veg(ilg,icc))
  allocate(gctu(ilg,icc))
  allocate(gcmin(ilg,icc))
  allocate(gcmax(ilg,icc))
  allocate(rh(ilg))
  allocate(vpd(ilg), vpd_term(ilg,icc))

  allocate(co2ls(ilg,icc))
  allocate(gc(ilg,icc))
  allocate(o2_conc(ilg))
  allocate(co2a(ilg))

  allocate(gdir(ilg,icc),   kb(ilg,icc))
  allocate(fpar_sun(ilg,icc),   fpar_sha(ilg,icc))
  allocate(vmaxc_sun(ilg,icc), vmaxc_sha(ilg,icc))
  allocate(vmuns1_sun(ilg,icc),  vmuns1_sha(ilg,icc))
  allocate(vmuns_sun(ilg,icc),  vmuns_sha(ilg,icc))
  allocate(vm_sun(ilg,icc), vm_sha(ilg,icc))
  allocate(co2i_sun(ilg,icc), prev_co2i_sun(ilg,icc))
  allocate(co2i_sha(ilg,icc), prev_co2i_sha(ilg,icc))
  allocate(jc1_sun(ilg,icc),    jc1_sha(ilg,icc))
  allocate(jc3_sun(ilg,icc),    jc3_sha(ilg,icc))
  allocate(jc_sun(ilg,icc),      jc_sha(ilg,icc))
  allocate(ipar_sun(ilg),       ipar_sha(ilg))
  allocate(je1_sun(ilg,icc), je1_sha(ilg,icc))
  allocate(je2_sun(ilg,icc), je2_sha(ilg,icc))
  allocate(je_sun(ilg,icc),  je_sha(ilg,icc))
  allocate(js_sun(ilg,icc), js_sha(ilg,icc))
  allocate(a_veg_sun(ilg,icc),   a_veg_sha(ilg,icc))
  allocate(rml_sun(ilg,icc),    rml_sha(ilg,icc))
  allocate(an_sun(ilg,icc), an_sha(ilg,icc))
  allocate(co2ls_sun(ilg,icc),   co2ls_sha(ilg,icc))
  allocate(ailcg_sun(ilg,icc),  ailcg_sha(ilg,icc))
  allocate(gc_sun(ilg,icc), gc_sha(ilg,icc))
  allocate(gctu_sun(ilg,icc),    gctu_sha(ilg,icc))

  !
  !     --------------------------------------------------------------
  !
  !     initialization
  !
  if (leafopt==1) then
    !       initialize required arrays to zero for single leaf model
    do i = il1, il2
      co2a(i) = 0.0
      ipar(i) = 0.0
      sigma(i) = 0.0
      tgamma(i) = 0.0
      kc(i) = 0.0
      ko(i) = 0.0
      gb(i)=0.0
      rc(i)=0.0
      fc_test(i)=0.0
    end do ! loop 100
    !
    do j = 1, icc
      usebb(j)=0.0
      do i = il1, il2
        fpar(i,j) = 0.0
        vmaxc(i,j) = 0.0
        vmuns1(i,j) = 0.0
        vmuns2(i,j) = 0.0
        vmuns3(i,j) = 0.0
        vmuns(i,j) = 0.0
        ave_sm_func(i,j) = 0.0
        vm(i,j) = 0.0
        jc1(i,j) = 0.0
        jc2(i,j) = 0.0
        jc3(i,j) = 0.0
        jc(i,j) = 0.0
        je(i,j) = 0.0
        je1(i,j) = 0.0
        je2(i,j) = 0.0
        js(i,j) = 0.0
        a_veg(i,j) = 0.0
        rml_veg(i,j)=0.0
        an_veg(i,j)=0.0
        co2ls(i,j)=0.0
        gc(i,j)=0.0
        gctu(i,j)=0.0
        rc_veg(i,j)=5000.0
        useslai(i,j)=0
        useailcg(i,j)=0.0
      end do ! loop 201
    end do ! loop 200
    !
  else if (leafopt==2) then
    !       initialize arrays for the two leaf model
    do i = il1, il2
      co2a(i) = 0.0
      ipar(i) = 0.0
      sigma(i) = 0.0
      tgamma(i) = 0.0
      kc(i) = 0.0
      ko(i) = 0.0
      gb(i)=0.0
      rc(i)=0.0
      ipar_sun(i) = 0.0
      ipar_sha(i) = 0.0
      fc_test(i)=0.0
    end do ! loop 210
    !
    do j = 1, icc
      usebb(j)=0.0
      do i = il1, il2
        gdir(i,j) = 0.0
        kb(i,j) = 0.0
        ailcg_sun(i,j) = 0.0
        ailcg_sha(i,j) = 0.0
        fpar_sun(i,j) = 0.0
        fpar_sha(i,j) = 0.0
        vmaxc_sun(i,j) = 0.0
        vmaxc_sha(i,j) = 0.0
        vmuns1_sun(i,j) = 0.0
        vmuns1_sha(i,j) = 0.0
        vmuns_sun(i,j) = 0.0
        vmuns_sha(i,j) = 0.0
        ave_sm_func(i,j) = 0.0
        vm_sun(i,j) = 0.0
        vm_sha(i,j) = 0.0
        jc1_sun(i,j) = 0.0
        jc1_sha(i,j) = 0.0
        jc3_sun(i,j) = 0.0
        jc3_sha(i,j) = 0.0
        jc_sun(i,j) = 0.0
        jc_sha(i,j) = 0.0
        je_sun(i,j) = 0.0
        je_sha(i,j) = 0.0
        je1_sun(i,j) = 0.0
        je1_sha(i,j) = 0.0
        je2_sun(i,j) = 0.0
        je2_sha(i,j) = 0.0
        js_sun(i,j) = 0.0
        js_sha(i,j) = 0.0
        a_veg_sun(i,j) = 0.0
        a_veg_sha(i,j) = 0.0
        rml_sun(i,j) = 0.0
        rml_sha(i,j) = 0.0
        an_sun(i,j) = 0.0
        an_sha(i,j) = 0.0
        co2ls_sun(i,j) = 0.0
        co2ls_sha(i,j) = 0.0
        gc_sun(i,j) = 0.0
        gc_sha(i,j) = 0.0
        gctu_sun(i,j) = 0.0
        gctu_sha(i,j) = 0.0
        rc_veg(i,j)=5000.0
        an_veg(i,j)=0.0
        rml_veg(i,j)=0.0
        useslai(i,j)=0
        useailcg(i,j)=0.0
      end do ! loop 220
    end do ! loop 230
  end if
  !
  !     following variables and constants are common to both single and two-leaf model
  do j = 1, ig
    do i = il1, il2
      sm_func(i,j) = 0.0
    end do ! loop 250
  end do ! loop 240
  !
  do j = 1, icc
    do i = il1, il2
      gcmin(i,j) = 0.0
      gcmax(i,j) = 0.0
    end do ! loop 270
  end do ! loop 260
  !
  !     generate the sort index for correspondence between 9 pfts and the
  !     12 values in the parameter vectors
  !
  icount=0
  do j = 1, ic
    do m = 1, nol2pfts(j)
      n = (j-1)*l2max + m
      icount = icount + 1
      sort(icount)=n
    end do ! loop 281
  end do ! loop 280
  !
  !     initialization ends
  !
  !     -------------------------------------------------------------------
  !
  !     SINCE WE DON'T YET USE TCAN, STORE THE TCAN VALUE IN A TEMP VAR AND
  !     set tcan to ta
  !
  t_temp = tcan
  tcan   = ta
  !
  !     if lai is less than slai than we use storage lai to photosynthesize.
  !     however, we do not use the stomatal resistance estimated in this case,
  !     because storage lai is an imaginary lai, and we set stomatal resistance
  !     to its max. note that the concept of
  !     storage/imaginary lai is used for phenology purposes and this
  !     imaginary lai acts as model seeds.
  !
  do j = 1, icc
    do i = il1, il2
      if (ailcg(i,j)<slai(i,j)) then
        useslai(i,j)=1
        useailcg(i,j)=slai(i,j)
      else
        useailcg(i,j)=ailcg(i,j)
      end if
    end do ! loop 350
  end do ! loop 340
  !
  !     set min. and max. values for stomatal conductance. we make sure
  !     that max. stomatal resistance is around 5000 s/m and min. stomatal
  !     resistance is 51 s/m.
  !
  do j = 1, icc
    do i = il1, il2
      gcmin(i,j)=0.0002 * (tfrez/tcan(i)) * (1./0.0224) * &
       (pressg(i)/std_press)
      !
      if (leafopt==1) then
        !           gcmax(i,j)=0.0196 * (tfrez/tcan(i)) * (1./0.0224) *
        gcmax(i,j)=0.1    * (tfrez/tcan(i)) * (1./0.0224) * &
         (pressg(i)/std_press)
      else if (leafopt==2) then
        !           gcmax(i,j)=0.0196 * (tfrez/tcan(i)) * (1./0.0224) *
        gcmax(i,j)=0.1    * (tfrez/tcan(i)) * (1./0.0224) * &
         (pressg(i)/std_press) * 0.5
      end if
      !
    end do ! loop 370
  end do ! loop 360
  !
  !     if we are using leuning type photosynthesis-stomatal conductance
  !     coupling we need vapor pressure deficit as well. calculate this
  !     from the rh and air temperature we have. we find e_sat, e, and vpd
  !     in pascals.
  !
  if (ps_coup==2) then
    do j = 1, icc
      do i = il1, il2
        vpd_term(i,j)=0.0
      end do ! loop 400
    end do ! loop 390
    !
    do i = il1, il2
      vpd(i)=0.0
      if (tcan(i)>=tfrez) then
        ca=17.269
        cb=35.86
      else
        ca=21.874
        cb=7.66
      end if
      ea     = qa(i)*pressg(i)/(0.622+0.378*qa(i))
      easat  = 611.0*exp(ca*(tcan(i)-tfrez)/(tcan(i)-cb))
      rh(i)  = ea/easat
      vpd(i) = easat-ea
      vpd(i)=max(0.0,vpd(i))

    end do ! loop 420
    !
    k1 = 0
    do j = 1, ic
      if (j==1) then
        k1 = k1 + 1
      else
        k1 = k1 + nol2pfts(j-1)
      end if
      k2 = k1 + nol2pfts(j) - 1
      do m = k1, k2
        do i = il1, il2
          vpd_term(i,m)=1.0/( 1.0 +( vpd(i)/vpd0(sort(m)) ) )
        end do ! loop 450
      end do ! loop 445
    end do ! loop 440
  end if
  !
  !     estimate partial pressure of co2 and ipar
  !
  do i = il1, il2
    if (fc(i)>0.) then
      !       convert co2conc from ppm to pascals
      co2a(i)=co2conc(i)*pressg(i)/1e+06
      !       change par from w/m^2 to mol/m^2.s
      ipar(i) = qswv(i)*4.6*1e-06
      !
      !       sunlit part gets both direct and diffused, while
      !       the shaded part gets only diffused
      !
      ipar_sun(i) = qswv(i)*4.6*1e-06
      ipar_sha(i) = qswv(i)*4.6*1e-06* xdiffus(i)
    end if
  end do ! loop 460
  !
  k1 = 0
  do j = 1,ic
    if (j==1) then
      k1 = k1 + 1
    else
      k1 = k1 + nol2pfts(j-1)
    end if
    k2 = k1 + nol2pfts(j) - 1
    do m = k1, k2
      do i = il1, il2
        if (fcanc(i,m)>zero) then
          !
          !         for two-leaf model find kb as a function of coszs and
          !         leaf angle distribution (vegetation dependent)
          !
          if (leafopt==2) then
            if (coszs(i)>0.0) then
              !
              !           make sure -0.4 < chi < 0.6
              chi(sort(m))=min (max (chi(sort(m)), -0.4), 0.6)
              !           make values close to zero equal to 0.01
              if (abs(chi(sort(m)))<=0.01) chi(sort(m))=0.01
              !
              temp_phi1 = &
                        0.5-0.633*chi(sort(m))-0.33*chi(sort(m))*chi(sort(m))
              temp_phi2 = 0.877*(1.-2.*temp_phi1)
              gdir(i,m) = temp_phi1 + temp_phi2*coszs(i)
              kb(i,m) = (gdir(i,m)/coszs(i))
              kb(i,m) = kb(i,m) * (sqrt(1.-omega(sort(m)) ))
              !
              !           also find sunlit and shaded lai
              ailcg_sun(i,m)=(1.0/kb(i,m)) * &
         (1.0-exp( -1.0*kb(i,m)*useailcg(i,m) ) )
              ailcg_sha(i,m)=useailcg(i,m) - ailcg_sun(i,m)
              !
              !           following few lines to make sure that all leaves are
              !           shaded when xdiffus equals 1. not doing so gives erratic
              !           results when two leaf option is used
              !
              if (xdiffus(i)>0.99) then
                ailcg_sun(i,m)=0.0
                ailcg_sha(i,m)=useailcg(i,m)
              end if
              !
            end if
          end if
          !
          !         find fpar - factor for scaling photosynthesis to canopy
          !         based on assumption that nitrogen is optimally distributed.
          !         the two-leaf model is not that different from the single-leaf
          !         model. all we do is use two scaling factors (i.e. scaling from
          !         leaf to canopy) instead of one, and thus perform calculations
          !         twice, and in the end add conductance and net photosynthesis
          !         from the two leaves to get the total.
          !
          fpar(i,m)=(1.0/kn(sort(m)))*(1.0-exp(-kn(sort(m)) &
                *useailcg(i,m)))
          if (leafopt==2) then
            fpar_sun(i,m) = ( 1.0/(kn(sort(m))+kb(i,m)) )* &
                            (1.0-exp( -1.*(kn(sort(m))+kb(i,m))*useailcg(i,m) ) )
            fpar_sha(i,m) = fpar(i,m) - fpar_sun(i,m)
            !
            !           if all radiation is diffused, then all leaves are shaded,
            !           and we adjust fpars accordingly. without this the two leaf
            !           models may behave erratically
            !
            if (xdiffus(i)>0.99) then
              fpar_sha(i,m) = fpar(i,m)
              fpar_sun(i,m) = 0.0
            end if
          end if
          !
          !         find vmax,canopy, that is vmax scaled by lai for the single
          !         leaf model
          !
          vmaxc(i,m)=vmax(sort(m)) * fpar(i,m)
          if (leafopt==2) then
            vmaxc_sun(i,m) = vmax(sort(m)) * fpar_sun(i,m)
            vmaxc_sha(i,m) = vmax(sort(m)) * fpar_sha(i,m)
          end if
          !
          !         find vm,unstressed (due to water) but stressed due to temperature
          !
          q10 = 2.00
          q10_func = q10**(0.1*(tcan(i)-298.16))
          !
          if (coszs(i)>0.0) then
            if (leafopt==1) then
              vmuns1(i,m) = vmaxc(i,m) * q10_func
            else if (leafopt==2) then
              vmuns1_sun(i,m) = vmaxc_sun(i,m) * q10_func
              vmuns1_sha(i,m) = vmaxc_sha(i,m) * q10_func
            end if
          end if
          !
          !         assuming that sunlit and shaded temeperatures are same
          !
          vmuns2(i,m) = (1. + exp(0.3*(tcan(i)-tup(sort(m)))))
          vmuns3(i,m) = (1. + exp(0.3*(tlow(sort(m))-tcan(i))))
          !
          if (leafopt==1) then
            vmuns(i,m)=vmuns1(i,m)/ &
         (vmuns2(i,m)*vmuns3(i,m))
          else if (leafopt==2) then
            vmuns_sun(i,m)=vmuns1_sun(i,m)/ &
         (vmuns2(i,m)*vmuns3(i,m))
            vmuns_sha(i,m)=vmuns1_sha(i,m)/ &
         (vmuns2(i,m)*vmuns3(i,m))
          end if
          !
        end if
      end do ! loop 490
    end do ! loop 485
  end do ! loop 480
  !
  !     calculate soil mois stress to account for reduction in photosyn
  !     due to low soil moisture, three steps here -> 1. find wilting
  !     point and field capacity soil mois. content for all three layers.
  !     2. using these find the soil moisture stress term for all
  !     three layers, and 3. average this soil moisture stress term
  !     over the 3 layers using fraction of roots present in each layer
  !     for each pft. note that while soil moisture is uniform over
  !     an entire gcm grid cell, the soil moisture stress for each
  !     pft is not because of differences in root distribution.
  !
  !     wilting point corresponds to matric potential of 150 m
  !     field capacity corresponds to hydarulic conductivity of
  !     0.10 mm/day -> 1.157x1e-09 m/s
  !
  do j = 1, ig
    do i = il1, il2
      !
      if (isand(i,j) == -3 .or. isand(i,j) == -4) then
        sm_func(i,j)=0.01
      else ! i.e., isand/=-3 or -4
        if (thliq(i,j)<=wiltsm(i,j)) then
          sm_func(i,j)=0.01
        else if (thliq(i,j)>wiltsm(i,j) .and. &
       thliq(i,j)<fieldsm(i,j)) then
          sm_func(i,j)=(thliq(i,j)-wiltsm(i,j))/ &
           (fieldsm(i,j)-wiltsm(i,j))
        else if (thliq(i,j)>=fieldsm(i,j)) then
          sm_func(i,j)=1.0
        end if
        !
      end if ! isand==-3 or -4
    end do ! loop 510
  end do ! loop 500
  !
  k1=0
  do j = 1, ic
    if (j==1) then
      k1 = k1 + 1
    else
      k1 = k1 + nol2pfts(j-1)
    end if
    k2 = k1 + nol2pfts(j) - 1
    do m = k1, k2
      do i = il1, il2
        !
        !        added in constraint here for numerical stability
        !        it was doing 0 to exp math before-jm aug 172012
        !
        if (1.0 - abs(sm_func(i,1)) > 1e-6) then
          sm_func(i,1)=( 1.0 - (1.0-sm_func(i,1))**int(sn(sort(m))) )
        else
          sm_func(i,1)= 1.0
        end if
        !
        if (1.0 - abs(sm_func(i,2)) > 1e-6) then
          sm_func(i,2)=( 1.0 - (1.0-sm_func(i,2))**int(sn(sort(m))) )
        else
          sm_func(i,2)= 1.0
        end if
        !
        if (1.0 - abs(sm_func(i,3)) > 1e-6) then
          sm_func(i,3)=( 1.0 - (1.0-sm_func(i,3))**int(sn(sort(m))) )
        else
          sm_func(i,3)= 1.0
        end if
        !
        sm_func(i,1)=sm_func(i,1)+(1.0-sm_func(i,1))*smscale(sort(m))
        sm_func(i,2)=sm_func(i,2)+(1.0-sm_func(i,2))*smscale(sort(m))
        sm_func(i,3)=sm_func(i,3)+(1.0-sm_func(i,3))*smscale(sort(m))

        ave_sm_func(i,m)=sm_func(i,1)*rmat(i,m,1) + &
                     sm_func(i,2)*rmat(i,m,2) + &
                     sm_func(i,3)*rmat(i,m,3)
        ave_sm_func(i,m)= ave_sm_func(i,m) / &
                           (rmat(i,m,1)+rmat(i,m,2)+rmat(i,m,3))
        !
        !        make sure that i do not use sm_func from 2nd and 3rd layers
        !        if they are bed rock
        !
        if (isand(i,3) == -3) then ! third layer bed rock
          ave_sm_func(i,m)=sm_func(i,1)*rmat(i,m,1) + &
                       sm_func(i,2)*rmat(i,m,2)
          !
          ave_sm_func(i,m)= ave_sm_func(i,m) / &
                             (rmat(i,m,1)+rmat(i,m,2))
        end if
        !
        if (isand(i,2) == -3) then ! second layer bed rock
          ave_sm_func(i,m)=sm_func(i,1)
        end if
        !
        if ( (rmat(i,m,1)+rmat(i,m,2)+rmat(i,m,3))<0.9) then
          write(6,*)'PFT = ',m,' I =',i
          write(6,*)'RMAT ADD =',(rmat(i,m,1)+rmat(i,m,2)+rmat(i,m,3))
          call xit('PHTSYN3', -99)
        end if
        !
      end do ! loop 530
    end do ! loop 525
  end do ! loop 520
  !
  !     use soil moisture function to make vm,unstressed -> vm stressed
  !
  do j = 1, icc
    do i = il1, il2
      if (fcanc(i,j)>zero) then
        !
        if (coszs(i)>0.0) then
          if (leafopt==1) then
            vm(i,j) = vmuns(i,j) * ave_sm_func(i,j)
          else if (leafopt==2) then
            vm_sun(i,j) = vmuns_sun(i,j) * ave_sm_func(i,j)
            vm_sha(i,j) = vmuns_sha(i,j) * ave_sm_func(i,j)
          end if
        end if
        !
      end if
    end do ! loop 550
  end do ! loop 540
  !
  !     find temperature dependent parameter values
  !
  do i = il1, il2
    !
    !       find rubisco specificity for co2 relative to o2 - sigma
    !
    q10 = 0.57
    q10_func = q10**(0.1*(tcan(i)-298.16))
    sigma(i) = 2600.0 * q10_func
    !
    !       find co2 compensation point using rubisco specificity - tgamma.
    !       keep in mind that co2 compensation point for c4 plants is zero,
    !       so the following value is relevant for c3 plants only
    !
    o2_conc(i) = .2095 * pressg(i)
    tgamma(i) = o2_conc(i) / (2.0*sigma(i))
    !
    !       estimate michelis-menton constants for co2 (kc) and o2 (ko) to
    !       be used later for estimating rubisco limited photosynthetic rate
    !
    q10 = 2.10
    q10_func = q10**(0.1*(tcan(i)-298.16))
    kc(i) = 30.0 * q10_func
    !
    q10 = 1.20
    q10_func = q10**(0.1*(tcan(i)-298.16))
    ko(i) = 30000.0 * q10_func
    !
  end do ! loop 570
  !
  !     choose a value of intercellular co2 concentration (co2i) if starting
  !     for the first time, or use value from the previous time step
  !
  it_count = 0
  do while(it_count < reqiter)
     !
     do j = 1,icc
       do i = il1, il2
         !
         if (leafopt==1) then
           co2i(i,j) = co2i1(i,j)
           if (co2i(i,j)<=zero) then
             co2i(i,j) = inico2i(sort(j)) * co2a(i)
           end if
         else if (leafopt==2) then
           co2i_sun(i,j) = co2i1(i,j)
           if (co2i_sun(i,j)<=zero) then
             co2i_sun(i,j) = inico2i(sort(j)) * co2a(i)
           end if
           co2i_sha(i,j) = co2i2(i,j)
           if (co2i_sha(i,j)<=zero) then
             co2i_sha(i,j) = inico2i(sort(j)) * co2a(i)
           end if
         end if
         !
       end do ! loop 590
     end do ! loop 580
     !
     !     estimate rubisco limited photosynthetic rate
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           if (coszs(i)>0.0) then
             if (leafopt==1) then
               jc1(i,j) = co2i(i,j) - tgamma(i)
               jc2(i,j) = kc(i) * (1.0 + (o2_conc(i)/ko(i)) )
               jc3(i,j) = co2i(i,j) + jc2(i,j)
               !
               if (isc4(sort(j))==1) then
                 jc(i,j)  = vm(i,j)
               else if (isc4(sort(j))==0) then
                 jc(i,j)  = vm(i,j) * (jc1(i,j)/jc3(i,j))
               end if
             else if (leafopt==2) then
               jc1_sun(i,j) = co2i_sun(i,j) - tgamma(i)
               jc1_sha(i,j) = co2i_sha(i,j) - tgamma(i)
               jc2(i,j) = kc(i) * (1.0 + (o2_conc(i)/ko(i)) )
               jc3_sun(i,j) = co2i_sun(i,j) + jc2(i,j)
               jc3_sha(i,j) = co2i_sha(i,j) + jc2(i,j)
               !
               if (isc4(sort(j))==1) then
                 jc_sun(i,j)=vm_sun(i,j)
                 jc_sha(i,j)=vm_sha(i,j)
               else if (isc4(sort(j))==0) then
                 jc_sun(i,j)=vm_sun(i,j)*(jc1_sun(i,j)/jc3_sun(i,j))
                 jc_sha(i,j)=vm_sha(i,j)*(jc1_sha(i,j)/jc3_sha(i,j))
               end if
             end if
           end if
           !
         end if
       end do ! loop 610
     end do ! loop 600
     !
     !     estimate photosynthetic rate limited by available light
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           if (coszs(i)>0.0) then
             if (leafopt==1) then
               je1(i,j)= fpar(i,j)*alpha(sort(j))*(1.0-omega(sort(j)))
               je2(i,j)=( co2i(i,j)-tgamma(i) ) / &
            (co2i(i,j)+ (2.0*tgamma(i)) )
               !
               if (isc4(sort(j))==1) then
                 je(i,j) = ipar(i) * je1(i,j)
               else if (isc4(sort(j))==0) then
                 je(i,j) = ipar(i) * je1(i,j) * je2(i,j)
               end if
             else if (leafopt==2) then
               je1_sun(i,j)= fpar_sun(i,j)*alpha(sort(j))
               je1_sha(i,j)= fpar_sha(i,j)*alpha(sort(j))
               je2_sun(i,j)=( co2i_sun(i,j)-tgamma(i) ) / &
            (co2i_sun(i,j)+ (2.0*tgamma(i)) )
               je2_sha(i,j)=( co2i_sha(i,j)-tgamma(i) ) / &
            (co2i_sha(i,j)+ (2.0*tgamma(i)) )

               if (isc4(sort(j))==1) then
                 je_sun(i,j)=(ipar_sun(i)+ipar_sha(i))*je1_sun(i,j)
                 je_sha(i,j)=ipar_sha(i)*je1_sha(i,j)
               else if (isc4(sort(j))==0) then
                 je_sun(i,j)=(ipar_sun(i)+ipar_sha(i))*je1_sun(i,j)* &
                        je2_sun(i,j)
                 je_sha(i,j)=ipar_sha(i)*je1_sha(i,j)*je2_sha(i,j)
               end if
             end if
           end if
           !
         end if
       end do ! loop 630
     end do ! loop 620
     !
     !     estimate photosynthetic rate limited by transport capacity
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           if (coszs(i)>0.0) then
             if (leafopt==1) then
               if (isc4(sort(j))==1) then
                 js(i,j) = 20000.0 * vm(i,j)*(co2i(i,j)/pressg(i))
               else if (isc4(sort(j))==0) then
                 js(i,j) = 0.5 * vm(i,j)
               end if
             else if (leafopt==2) then
               if (isc4(sort(j))==1) then
                 js_sun(i,j)=20000.0*vm_sun(i,j)*(co2i_sun(i,j)/pressg(i))
                 js_sha(i,j)=20000.0*vm_sha(i,j)*(co2i_sha(i,j)/pressg(i))
               else if (isc4(sort(j))==0) then
                 js_sun(i,j) = 0.5 * vm_sun(i,j)
                 js_sha(i,j) = 0.5 * vm_sha(i,j)
               end if
             end if
           end if
           !
         end if
       end do ! loop 650
     end do ! loop 640
     !
     !     include nutrient limitation effect by down-regulating photosynthesis
     !     n_effect decreases from 1.0 as co2 increases above 288 ppm.
     !
     do i = il1, il2
       delta_co2(i) = co2conc(i) - 288.0
       temp_r = log(1.0 + (delta_co2(i)/288.0))
       temp_b = 1.0 + temp_r * (gamma_w)
       temp_c = 1.0 + temp_r * (gamma_m)
       n_effect(i) = temp_b / temp_c
       !       limit n_effect to max of 1.0 so that no up-regulation occurs
       n_effect(i) = min(1.0, n_effect(i))
     end do ! loop 641
     !
     !     find the smoothed average of three photosynthetic rates jc, je,
     !     AND JS USING COLLATZ'S TWO QUADRATIC EQUATIONS, OR FIND THE MIN.
     !     of this two rates or find min. of jc and je.
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           if (coszs(i)>0.0) then
             if (leafopt==1) then
               if (smooth) then
                 temp_b  = 0.0
                 temp_c  = 0.0
                 temp_r  = 0.0
                 temp_q1 = 0.0
                 temp_q2 = 0.0
                 temp_jp = 0.0
                 !
                 temp_b  = jc(i,j) + je(i,j)
                 temp_c  = jc(i,j) * je(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta1 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta1)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta1)
                 temp_jp = min(temp_q1, temp_q2)
                 !
                 temp_b  = temp_jp + js(i,j)
                 temp_c  = temp_jp * js(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta2 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta2)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta2)
                 a_veg(i,j) = min(temp_q1, temp_q2)
               else if (min2) then
                 a_veg(i,j)=min(jc(i,j), je(i,j))
               else if (min3) then
                 a_veg(i,j)=min(jc(i,j), je(i,j), js(i,j))
               else
                 call xit('PHTSYN3',-1)
               end if
               !           down-regulate photosynthesis for c3 plants
               if (isc4(sort(j))==0) then
                 a_veg(i,j) = a_veg(i,j) * n_effect(i)
               end if
               a_veg(i,j) = max(0.0, a_veg(i,j))
             else if (leafopt==2) then
               if (smooth) then
                 temp_b  = 0.0
                 temp_c  = 0.0
                 temp_r  = 0.0
                 temp_q1 = 0.0
                 temp_q2 = 0.0
                 temp_jp = 0.0
                 !
                 temp_b  = jc_sun(i,j) + je_sun(i,j)
                 temp_c  = jc_sun(i,j) * je_sun(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta1 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta1)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta1)
                 temp_jp = min(temp_q1, temp_q2)

                 temp_b  = temp_jp + js_sun(i,j)
                 temp_c  = temp_jp * js_sun(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta2 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta2)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta2)
                 a_veg_sun(i,j) = min(temp_q1, temp_q2)
               else if (min2) then
                 a_veg_sun(i,j)=min(jc_sun(i,j), je_sun(i,j))
               else if (min3) then
                 a_veg_sun(i,j)=min(jc_sun(i,j),je_sun(i,j),js_sun(i,j))
               else
                 call xit('PHTSYN3',-2)
               end if
               if (isc4(sort(j))==0) then
                 a_veg_sun(i,j) = a_veg_sun(i,j) * n_effect(i)
               end if
               a_veg_sun(i,j) = max(0.0, a_veg_sun(i,j))
               !
               if (smooth) then
                 temp_b  = 0.0
                 temp_c  = 0.0
                 temp_r  = 0.0
                 temp_q1 = 0.0
                 temp_q2 = 0.0
                 temp_jp = 0.0
                 !
                 temp_b  = jc_sha(i,j) + je_sha(i,j)
                 temp_c  = jc_sha(i,j) * je_sha(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta1 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta1)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta1)
                 temp_jp = min(temp_q1, temp_q2)
                 !
                 temp_b  = temp_jp + js_sha(i,j)
                 temp_c  = temp_jp * js_sha(i,j)
                 temp_r  = max( (temp_b**2 - 4. * beta2 * temp_c), 0.0)
                 temp_q1 = (temp_b + sqrt(temp_r)) / (2. * beta2)
                 temp_q2 = (temp_b - sqrt(temp_r)) / (2. * beta2)
                 a_veg_sha(i,j) = min(temp_q1, temp_q2)
               else if (min2) then
                 a_veg_sha(i,j)=min(jc_sha(i,j), je_sha(i,j))
               else if (min3) then
                 a_veg_sha(i,j)=min(jc_sha(i,j),je_sha(i,j),js_sha(i,j))
               end if
               if (isc4(sort(j))==0) then
                 a_veg_sha(i,j) = a_veg_sha(i,j) * n_effect(i)
               end if
               a_veg_sha(i,j) = max(0.0, a_veg_sha(i,j))
             end if
           end if
           !
         end if
       end do ! loop 670
     end do ! loop 660
     !
     !     estimate leaf maintenance respiration rates and net photosynthetic
     !     rate. this net phosynthetic rate is /m^2 of vegetated land.
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           !         recent studies show rml is less temperature sensitive than
           !         PHOTOSYNTHESIS DURING DAY, THAT'S WHY A SMALL Q10 VALUE IS
           !         used during day.
           !
           q10_funcn = 2.00**(0.1*(tcan(i)-298.16))
           q10_funcd = 1.30**(0.1*(tcan(i)-298.16))
           !
           if (leafopt==1) then
             if (coszs(i)>0.0) then
               rml_veg(i,j) = rmlcoeff(sort(j))*vmaxc(i,j)*q10_funcd
             else
               rml_veg(i,j) = rmlcoeff(sort(j))*vmaxc(i,j)*q10_funcn !* 0.5 ! flag
             end if
             an_veg(i,j) = a_veg(i,j) - rml_veg(i,j)
           else if (leafopt==2) then
             if (coszs(i)>0.0) then
               rml_sun(i,j) = rmlcoeff(sort(j))*vmaxc_sun(i,j)*q10_funcd
               rml_sha(i,j) = rmlcoeff(sort(j))*vmaxc_sha(i,j)*q10_funcd
             else
               rml_sun(i,j)=rmlcoeff(sort(j))*vmaxc_sun(i,j)*q10_funcn !*0.5 ! flag
               rml_sha(i,j)=rmlcoeff(sort(j))*vmaxc_sha(i,j)*q10_funcn !*0.5 ! flag
             end if
             an_sun(i,j) = a_veg_sun(i,j) - rml_sun(i,j)
             an_sha(i,j) = a_veg_sha(i,j) - rml_sha(i,j)
           end if
           !
         end if
       end do ! loop 690
     end do ! loop 680
     !
     !     find co2 concentration at leaf surface for all vegetation types.
     !     although we are finding co2 conc at the leaf surface separately
     !     for all vegetation types, the big assumption here is that the
     !     aerodynamic conductance is same over all vegetation types. class
     !     finds aerodynamic resistance over all the 4 sub-areas, but not
     !     for different vegetation types within a sub-area.
     !     also change aerodynamic conductance, cflux, from m/s to mol/m^2/s
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           gb(i)=cflux(i)*(tfrez/tcan(i))*(pressg(i)/std_press) &
              *(1./0.0224)
           !
           gb(i)= min(10.0, max(0.1, gb(i)) )
           !
           if (leafopt==1) then
             temp_an=an_veg(i,j)
             co2ls(i,j) = 0.5*(co2ls(i,j)+ &
                            (co2a(i)-( (temp_an*1.37*pressg(i)) / gb(i)))  )
             co2ls(i,j) = max (1.05*tgamma(i) , co2ls(i,j))
           else if (leafopt==2) then
             temp_an=an_sun(i,j)
             co2ls_sun(i,j)= 0.5*(co2ls_sun(i,j)+ &
                               (co2a(i)-( (temp_an*1.37*pressg(i))/gb(i))) )
             co2ls_sun(i,j) = max (1.05*tgamma(i), co2ls_sun(i,j))
             !
             temp_an=an_sha(i,j)
             co2ls_sha(i,j)= 0.5*(co2ls_sha(i,j)+ &
                               (co2a(i)-( (temp_an*1.37*pressg(i))/gb(i))) )
             co2ls_sha(i,j) = max (1.05*tgamma(i), co2ls_sha(i,j))
           end if
           !
         end if
       end do ! loop 710
     end do ! loop 700
     !
     !     find stomatal conductance as per ball-woodrow-berry formulation
     !     used by collatz et al. or use the leuning type formulation which
     !     uses vpd instead of rh
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           !         if light is too less make parameter bb very small
           if (qswv(i)<2.0) then
             usebb(j)=0.001
           else
             usebb(j)=bb(sort(j))
           end if
           rh(i)=max(0.3, rh(i))          ! following ibis
           !
           if (leafopt==1) then
             temp_an=an_veg(i,j)
             if (ps_coup==1) then
               gc(i,j)=( (mm(sort(j))*rh(i)*pressg(i)*temp_an)/ &
              co2ls(i,j) ) + usebb(j)*useailcg(i,j)*ave_sm_func(i,j)
             else if (ps_coup==2) then
               gc(i,j)=( (mm(sort(j))*vpd_term(i,j)*pressg(i)*temp_an)/ &
              (co2ls(i,j)-tgamma(i)) ) + &
              usebb(j)*useailcg(i,j)*ave_sm_func(i,j)
             end if
             !
             gc(i,j)=max(gcmin(i,j), &
              usebb(j)*useailcg(i,j)*ave_sm_func(i,j), gc(i,j))
             gc(i,j)=min(gcmax(i,j), gc(i,j))
           else if (leafopt==2) then
             temp_an=an_sun(i,j)
             if (ps_coup==1) then
               gc_sun(i,j) = ( (mm(sort(j))*rh(i)*pressg(i)*temp_an)/ &
                              co2ls_sun(i,j) ) + &
                              usebb(j)*ailcg_sun(i,j)*ave_sm_func(i,j)
             else if (ps_coup==2) then
               gc_sun(i,j)=((mm(sort(j))*vpd_term(i,j)*pressg(i)*temp_an)/ &
              (co2ls_sun(i,j)-tgamma(i) ) ) + &
              usebb(j)*ailcg_sun(i,j)*ave_sm_func(i,j)
             end if
             !
             gc_sun(i,j)=max(gcmin(i,j), &
            usebb(j)*ailcg_sun(i,j)*ave_sm_func(i,j), gc_sun(i,j))
             gc_sun(i,j)=min(gcmax(i,j), gc_sun(i,j))
             !
             temp_an=an_sha(i,j)
             if (ps_coup==1) then
               gc_sha(i,j) = ( (mm(sort(j))*rh(i)*pressg(i)*temp_an)/ &
                              co2ls_sha(i,j) ) + &
                              usebb(j)*ailcg_sha(i,j)*ave_sm_func(i,j)
             else if (ps_coup==2) then
               gc_sha(i,j)=((mm(sort(j))*vpd_term(i,j)*pressg(i)*temp_an)/ &
              (co2ls_sha(i,j)-tgamma(i)) ) + &
              usebb(j)*ailcg_sha(i,j)*ave_sm_func(i,j)
             end if
             !
             gc_sha(i,j)=max(gcmin(i,j), &
            usebb(j)*ailcg_sha(i,j)*ave_sm_func(i,j), gc_sha(i,j))
             gc_sha(i,j)=min(gcmax(i,j), gc_sha(i,j))
           end if
           !
         end if
       end do ! loop 730
     end do ! loop 720
     !
     !     find the intercellular co2 concentration based on estimated
     !     value of gc
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then
           !
           if (leafopt==1) then
             temp_an=an_veg(i,j)
             co2i(i,j)= 0.5*(co2i(i,j) + (co2ls(i,j) - &
                          ( (temp_an*1.65*pressg(i))/gc(i,j) ) ) )
             co2i(i,j)=max(1.05*tgamma(i), min(co2imax, co2i(i,j)))
             prev_co2i(i,j)=co2i(i,j)
           else if (leafopt==2) then
             temp_an=an_sun(i,j)
             co2i_sun(i,j)=0.5*(co2i_sun(i,j)+(co2ls_sun(i,j)- &
            ( (temp_an*1.65*pressg(i))/gc_sun(i,j))) )
             co2i_sun(i,j)=max(1.05*tgamma(i), min(co2imax, &
             co2i_sun(i,j)))
             prev_co2i_sun(i,j)=co2i_sun(i,j)
             !
             temp_an=an_sha(i,j)
             co2i_sha(i,j)=0.5*(co2i_sha(i,j)+(co2ls_sha(i,j)- &
            ( (temp_an*1.65*pressg(i))/gc_sha(i,j))) )
             co2i_sha(i,j)=max(1.05*tgamma(i), min(co2imax, &
             co2i_sha(i,j)))
             prev_co2i_sha(i,j)=co2i_sha(i,j)
           end if
           !
         end if
       end do ! loop 750
     end do ! loop 740
     !
     do j = 1,icc
       do i = il1, il2
         if (fcanc(i,j)>zero) then

           if (leafopt==1) then
             co2i1(i,j) = prev_co2i(i,j)
             co2i2(i,j) = 0.0
           else if (leafopt==2) then
             co2i1(i,j) = prev_co2i_sun(i,j)
             co2i2(i,j) = prev_co2i_sha(i,j)
           end if

         end if
       end do ! loop 770
     end do ! loop 760
     !
     it_count = it_count + 1
     !
     !     see if we have performed the required no. of iterations, if not
     !     then we go back and do another iteration
     !
  end do
  !
  !     when required no. of iterations have been performed then find
  !     stomatal conductances for all vegetation types in m/s and then
  !     use conductances to find resistances. gctu implies gc in traditional
  !     units of m/s
  !
  do j = 1,icc
    do i = il1, il2
      if (fcanc(i,j)>zero) then
        !
        if (leafopt==1) then
          gctu(i,j)=gc(i,j)*(tcan(i)/tfrez)* &
         (std_press/pressg(i))*0.0224
          rc_veg(i,j) = 1./gctu(i,j)
        else if (leafopt==2) then
          gctu_sun(i,j)=gc_sun(i,j)*(tcan(i)/tfrez)* &
         (std_press/pressg(i))*0.0224
          gctu_sha(i,j)=gc_sha(i,j)*(tcan(i)/tfrez)* &
         (std_press/pressg(i))*0.0224
          !
          if (coszs(i)<0.0.or.qswv(i)<2.0) then
            !             DON'T WANT TO REDUCE RESISTANCE AT NIGHT TO LESS THAN
            !             our max. value of around 5000 s/m
            gctu(i,j)=0.5*(gctu_sun(i,j)+gctu_sha(i,j))
          else
            gctu(i,j)=gctu_sun(i,j)+gctu_sha(i,j)
          end if
          !
          rc_veg(i,j) = 1./gctu(i,j)
          an_veg(i,j)=an_sun(i,j)+an_sha(i,j)
          rml_veg(i,j)=rml_sun(i,j)+rml_sha(i,j)
        end if
        !
      end if
    end do ! loop 790
  end do ! loop 780
  !
  !     if using storage lai then we set stomatal resistance to its
  !     maximum value.
  !
  do j = 1, icc
    do i = il1, il2
      if (useslai(i,j)==1.and.ailcg(i,j)<0.2) then
        rc_veg(i,j)=5000.0
      end if
    end do ! loop 810
  end do ! loop 800
  !
  !     and finally take weighted average of rc_veg based on fractional
  !     coverage of our 4 vegetation types
  !
  do j = 1,icc
    do i = il1, il2
      rc(i)=rc(i)+fcanc(i,j)*rc_veg(i,j)
    end do ! loop 830
  end do ! loop 820
  !
  do i = il1, il2
    fc_test(i)=fcanc(i,1)+fcanc(i,2)+fcanc(i,3)+fcanc(i,4)+ &
              fcanc(i,5)+fcanc(i,6)+fcanc(i,7)+fcanc(i,8)+ &
              fcanc(i,9)
    if (fc_test(i)>zero) then
      rc(i)=rc(i)/fc_test(i)
    else
      rc(i) = 5000.0
    end if
  end do ! loop 840
  !
  !     for crops and grass, whenever lai drops below 1.0, class 2.7 fixes
  !     lai to 1.0 and reduces their fractional coverage. to take this
  !     into account we reduce the per m2 of an and rml well. if this is
  !     not done then photosynthetic uptake is overestimated. note that
  !     this has been switched off in aprep for now so the following is
  !     basically a precaution.
  !
  !     k1 = nol2pfts(1) + nol2pfts(2)
  !     do 850 j = 3, 4   ! for crops and grasses
  !      if (j==3) then
  !        k1 = k1 + 1
  !      else
  !        k1 = k1 + nol2pfts(j-1)
  !      end if
  !      k2 = k1 + nol2pfts(j) - 1
  !      do 855 m = k1, k2
  !       do 860 i = il1, il2
  !         if (fcancmx(i,m)>zero) then
  !           an_veg(i,m)=an_veg(i,m)*(fcanc(i,m)/fcancmx(i,m))
  !           rml_veg(i,m)=rml_veg(i,m)*(fcanc(i,m)/fcancmx(i,m))
  !         else
  !           an_veg(i,m)=0.0
  !           rml_veg(i,m)=0.0
  !         end if
  ! 860     continue
  ! 855    continue
  ! 850   continue
  !
  !     convert an_veg and rml_veg to u-mol co2/m2.sec
  !
  do j = 1, icc
    do i = il1, il2
      an_veg(i,j)=an_veg(i,j)*1.0e+06
      rml_veg(i,j)=rml_veg(i,j)*1.0e+06
    end do ! loop 880
  end do ! loop 870
  !
  !     put tcan back to its original value from the temp var
  tcan = t_temp


  deallocate(useslai)
  deallocate(sort)
  deallocate(usebb)

  deallocate(fc_test)
  deallocate(useailcg)
  deallocate(sm_func)
  deallocate(ave_sm_func)

  deallocate(vmaxc)
  deallocate(je3)
  deallocate(vmuns1, vmuns2, vmuns3)
  deallocate(vmuns)
  deallocate(vm)
  deallocate(sigma)
  deallocate(tgamma)
  deallocate(kc)
  deallocate(ko)
  deallocate(co2i, prev_co2i)
  deallocate(fpar)
  deallocate(jc)
  deallocate(jc1, jc2, jc3)
  deallocate(je, je1, je2)
  deallocate(ipar)
  deallocate(js)
  deallocate(a_veg)
  deallocate(gb)
  deallocate(rc_veg)
  deallocate(gctu)
  deallocate(gcmin)
  deallocate(gcmax)
  deallocate(rh)

  deallocate(vpd, vpd_term)

  deallocate(co2ls)
  deallocate(gc)
  deallocate(o2_conc)
  deallocate(co2a)

  deallocate(gdir,   kb)
  deallocate(fpar_sun,   fpar_sha)
  deallocate(vmaxc_sun, vmaxc_sha)
  deallocate(vmuns1_sun,  vmuns1_sha)
  deallocate(vmuns_sun,  vmuns_sha)
  deallocate(vm_sun, vm_sha)
  deallocate(co2i_sun, prev_co2i_sun)
  deallocate(co2i_sha, prev_co2i_sha)
  deallocate(jc1_sun,    jc1_sha)
  deallocate(jc3_sun,    jc3_sha)
  deallocate(jc_sun,      jc_sha)
  deallocate(ipar_sun,       ipar_sha)
  deallocate(je1_sun, je1_sha)
  deallocate(je2_sun, je2_sha)
  deallocate(je_sun,  je_sha)
  deallocate(js_sun, js_sha)
  deallocate(a_veg_sun,   a_veg_sha)
  deallocate(rml_sun,    rml_sha)
  deallocate(an_sun, an_sha)
  deallocate(co2ls_sun,   co2ls_sha)
  deallocate(ailcg_sun,  ailcg_sha)
  deallocate(gc_sun, gc_sha)
  deallocate(gctu_sun, gctu_sha)


  return
end
