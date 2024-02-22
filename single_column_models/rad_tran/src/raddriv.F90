  subroutine raddriv(hrs, hrl, hrsc, hrlc,                                 &
                     hrsh2o, hrso3, hrsco2, hrso2, hrsch4,                 &
                     hrlh2o, hrlo3, hrlco2, hrlch4, hrln2o,                &
                     fsau, fsad, flau, flad, fscu, fscd, flcu, flcd,       &
                     fsg,  fsd,  fsf,  fsv,  fsi,  fdl,  flg,  fdlc,       &
                     csb,  clb,  fsr,  fsrc, olr,  olrc, par,  csd,        &
                     csf,  fslo, fsamoon, flamoon, fso, fsdb, fsfb, csdb,  &
                     csfb, fssb, fsscb, wrka, wrkb, fsgt, fsdt, fsft,      &
                     fsvt, fsit, fdlt, flgt, fdlct, csbt, clbt, csdt,      &
                     csft, fsdbt, fsfbt, csdbt, csfbt, fssbt, fsscbt,      &
                     tbnd, shtj, tfull, shj, dp, dz, t, o3, q,             &
                     co2, ch4, an2o, f11, f12, f113, f114,                 &
                     cld, anu, eta, switch_mam,                            &
                     salb, csal, pressg, gt, o3top, rmu, solv,             &
                     vstau, vsssa, vsg, vsabs,                             &
                     exta, exoma, exomga, fa, absa,                        &
                     em0, cldt, rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                     salbt, csalt, em0t, gtt, faret,                       &
                     colnum_sw, colnum_lw, colnum, max_sam, iseedrow, lcsw, lclw,  &
                     il1, il2, ilg, lay, lev, lev1, nxloc, ntile,          &
                     cldwatmin, ivers, jlat, kount, nbl, nbs, rrsq,        &
                     solar_c, pi, use_mcica, lradforce, lrad_flux_profs,   &
                     iactive_rt, itilerad, lrefract, l_zero_lwsrc,         &
                     rt_scheme_s, nstrm, rt_column_sample                  )

    implicit none

    integer, parameter :: maxng = 10

    real, intent(in) :: cldwatmin  !< Minimum threshold for cloud water content \f$[kg/kg]\f$
    real, intent(in) :: pi         !< Physical constant \f$[unitless]\f$
    real, intent(in) :: rrsq      !< ratio of square mean annual value orbital radius
                                  !< (due eccentricc orbit) to the current value \f$[unitless]\f$
    real, intent(in) :: solar_c   !< Solar constant \f$[unitless]\f$
    integer, intent(in) :: iactive_rt
    integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
    integer, intent(in) :: itilerad
    integer, intent(in) :: ivers
    integer, intent(in) :: jlat
    integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
    integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
    integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
    integer, intent(in) :: lev1 !< Index of topmost layer for full l/w radiation \f$[unitless]\f$
    integer, intent(in) :: max_sam
    integer, intent(in) :: ntile  !< Number of surface tiles in an atmospheric column \f$[unitless]\f$
    integer, intent(in) :: nstrm  !< Switch for 2- or 4-stream radiative transfer formulation (0=pre 4-stream) \f$[unitless]\f$
    integer, intent(in) :: nbl    !< Number of longwave bands \f$[unitless]\f$
    integer, intent(in) :: nbs    !< Number of shortwave bands \f$[unitless]\f$
    integer, intent(in) :: nxloc  !< Number of cloud subcolumns in an atmospheric column \f$[unitless]\f$
    logical, intent(in) :: switch_mam  !< True for running in high-top mode
    logical, intent(in) :: lradforce
    logical, intent(in) :: lrad_flux_profs
    logical, intent(in) :: use_mcica  !< Switch to use McICA or determinstic radiative transfer \f$[unitless]\f$
    logical, intent(in) :: rt_column_sample !< Switch between how subcolumns are sampled (true = common, false = separate for solar and thermal) \f$[unitless]\f$

    !
    !     * output arrays.
    !
    real, intent(inout), dimension(ilg,lay) :: hrs !< All sky solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay) :: hrl !< All sky longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay) :: hrsc !< Clear sky solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay) :: hrlc !< Clear sky longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay,3) :: hrsh2o !< H2O solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay,9) :: hrso3 !< O3 solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay,9) :: hrlh2o !< H2O longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay,2) :: hrso2 !< O2 solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay,2) :: hrlco2 !< CO2 longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay)   :: hrsco2 !< CO2 solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay)   :: hrsch4 !< CH4 solar heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay)   :: hrlo3 !< O3 longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay)   :: hrlch4 !< CH4 longwave heating rate \f$[K/sec]\f$
    real, intent(inout), dimension(ilg,lay)   :: hrln2o !< N2O longwave heating rate \f$[K/sec]\f$

    real, intent(inout), dimension(ilg)     :: fsg !< Net downward solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsd !< Direct downward all sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsf !< Diffuse downward all sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsv !< Visible downward all sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsi !< Near infrared downward all sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fdl !< Downward all sky longwave flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: flg !< Net downward all sky longwave flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fdlc !< Clear sky downward longwave flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: csb !< Net downward clear sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: clb !< Net downward clear sky longwave flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: par !< Photosynthetically active radiation at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsr !< Upward all-sky solar flux at the top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsrc !< Upward clear-sky solar flux at the top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: olr !< Upward all-sky longwave flux at the top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: olrc !< Upward clear-sky longwave flux at the top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: csd !< Direct downward clear sky solar flux at the surface \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: csf !< Diffuse downward clear sky flux at the surface\f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fslo !< Incident solar flux at top of atmosphere for wavelengths > 4 \f$\mu\f$ \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fsamoon !< All-sky solar flux absorbed in layer between model top and top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: flamoon !< All-sky longwave flux absorbed in layer between model top and top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg)     :: fso !< Total solar radiation incident at top of atmosphere \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: fsdb !< Direct downward solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: fsfb !< Diffuse downward all sky solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: csdb !< Direct downward clear sky solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: csfb !< Diffuse downward clear sky solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: fssb !< Downward all sky solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: fsscb !< Downward clear sky solar flux at surface for each wavelength band \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,nbs) :: wrka !< Vertical integral of aerosol optical depth for each wavelength band \f$[1]\f$
    real, intent(inout), dimension(ilg,nbs) :: wrkb !< Vertical integral of aerosol absorption depth for each wavelength band \f$[1]\f$
    !
    !     * tiled radiation arrays.
    !
    !     * input:
    !
    real, intent(in), dimension(ilg,ntile,nbs) :: salbt !< Tiled all sky surface albedo \f$[1]\f$
    real, intent(in), dimension(ilg,ntile,nbs) :: csalt !< Tiled clear sky surface albedo \f$[1]\f$
    real, intent(in), dimension(ilg,ntile) :: faret !< Fraction area of each tile \f$[1]\f$
    real, intent(in), dimension(ilg,ntile) :: em0t !< Tiled surface emisivity \f$[1]\f$
    real, intent(in), dimension(ilg,ntile) :: gtt !< Tiled surface temperature \f$[K]\f$
    !
    !     * output:
    !
    real, intent(inout), dimension(ilg,ntile) :: fsgt !< Net downward solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fsdt !< Direct downward all sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fsft !< Diffuse downward all sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fsvt !< Visible downward all sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fsit !< Near infrared downward all sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fdlt !< Downward all sky longwave flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: flgt !< Net downward all sky longwave flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: fdlct !< Clear sky downward longwave flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: csbt !< Net downward clear sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: clbt !< Net downward clear sky longwave flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: csdt !< Direct downward clear sky solar flux at the surface (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile) :: csft !< Diffuse downward clear sky flux at the surface\f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: fsdbt !< Direct downward solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: fsfbt !< Diffuse downward all sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: csdbt !< Direct downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: csfbt !< Diffuse downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: fssbt !< Downward all sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,ntile,nbs) :: fsscbt !< Downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
    !
    !     * input arrays.
    !
    real, intent(in), dimension(ilg,lev)       :: shtj   !< Eta-level for top of thermodynamic layer,
                                                         !! plus eta-level for surface (base of lowest layer) \f$[1]\f$
    real, intent(in), dimension(ilg,lev)       :: tfull !< Temperature at a layer upper level \f$[K]\f$
    real, intent(in), dimension(ilg,lay)       :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[1]\f$
    real, intent(in), dimension(ilg,lay)       :: dp   !< Air mass path for a model layer (Pressure thickness/grav) \f$[m]\f$
    real, intent(in), dimension(ilg,lay)       :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
    real, intent(in), dimension(ilg,lay)       :: t !< Temperature at the middle of a model layer \f$[K]\f$
    real, intent(in), dimension(ilg,lay)       :: o3 !< O3 for layer between model top and top of atmosphere \f$[1]\f$
    real, intent(in), dimension(ilg,lay)       :: q !< H2O mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: co2 !< CO2 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: ch4 !< CH4 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: an2o !< N2O mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: f11 !< CFC114 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: f12 !< CFC12 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: f113 !< CFC113 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: f114 !< CFC114 mixing ratio \f$[gram/gram]\f$
    real, intent(in), dimension(ilg,lay)       :: cld !< Total vertically projected cloud fraction \f$[1]\f$
    real, intent(in), dimension(ilg,lay)       :: anu !< \f$\nu\f$ factor for \f$\Gamma\f$-distribution used in
                                                      !! cloud horizontal variability \f$[1]\f$
    real, intent(in), dimension(ilg,lay)       :: eta !< Volume fraction of black carbon in cloud droplet
                                                      !! (for semi-direct effect) \f$[m^3/m^3]\f$
    real, intent(inout), dimension(ilg,lay)    :: tbnd !< Occurrences of temperature beyond the specified max/min \f$[K]\f$
    real, intent(in), dimension(ilg,nbs)       :: salb !< All sky surface albedo \f$[1]\f$
    real, intent(in), dimension(ilg,nbs)       :: csal !< Clear sky surface albedo \f$[1]\f$
    real, intent(in), dimension(ilg)           :: pressg   !< Surface presure \f$[Pa]\f$
    real, intent(in), dimension(ilg)           :: gt !< Surface temperature \f$[K]\f$
    real, intent(in), dimension(ilg)           :: o3top !< O3 for layer between model top and top of atmosphere \f$[1]\f$
    real, intent(in), dimension(ilg)           :: rmu !< Cosine of solar zenith angle \f$[1]\f$
    real, intent(in), dimension(ilg)           :: em0 !< Surface emisivity \f$[1]\f$
    real, intent(in), dimension(ilg)           :: cldt !< Total vertically projected cloud fraction \f$[1]\f$
    real, intent(in), dimension(12)            :: solv !< Variability of incident solar radiation at top of atmosphere for each band \f$[1]\f$
    real, intent(in), dimension(ilg,lay,nbs)   :: exta   !< Aerosol shortwave extinction optical depth
    real, intent(in), dimension(ilg,lay,nbs)   :: exoma  !< Aerosol optical depth times SSA
    real, intent(in), dimension(ilg,lay,nbs)   :: exomga !< Aerosol optical depth times asymmetry factor
    real, intent(in), dimension(ilg,lay,nbs)   :: fa     !<
    real, intent(in), dimension(ilg,lay,nbl)   :: absa   !< Aerosol longwave absorption coefficient
    real, intent(in), dimension(ilg,lay,nbs)   :: vstau !< stratospheric aerosol optical depth
    real, intent(in), dimension(ilg,lay,nbs)   :: vsssa !< stratospheric aerosol single scattering albedo
    real, intent(in), dimension(ilg,lay,nbs)   :: vsg   !< stratospheric aerosol assymetric factor
    real, intent(in), dimension(ilg,lay,nbl)   :: vsabs !< stratospheric aerosol absorption coefficient
    !
    !     * input arrays for mcica.
    !
    real, intent(in), dimension(ilg,lay,nxloc) :: rel_sub !< Subgrid-scale effective radius for water cloud \f$[\mu m]\f$
    real, intent(in), dimension(ilg,lay,nxloc) :: rei_sub !< Subgrid-scale effective radius for ice cloud \f$[\mu m]\f$
    real, intent(in), dimension(ilg,lay,nxloc) :: clw_sub !< Subgrid-scale liquid water content \f$[gram/m^2]\f$
    real, intent(in), dimension(ilg,lay,nxloc) :: cic_sub !< Subgrid-scale ice water content \f$[gram/m^2]\f$
    integer, intent(in), dimension(ilg)        :: ncldy !< Number of subgrid-scale cloudy columns \f$[1]\f$
    !
    !     * radiative flux profiles under control of "irad_flux_profs"
    !
    !--- solar (fs*) and thermal (fl*) all-sky and clear-sky
    !--- upward and downward
    real, intent(inout), dimension(ilg,lay + 2) :: fsau !< All sky solar upward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: fsad !< All sky solar downward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: flau !< All sky thermal upward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: flad !< All sky thermal downward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: fscu !< Clear sky solar upward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: fscd !< Clear sky solar downward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: flcu !< Clear sky thermal upward flux profile \f$[W/m^2]\f$
    real, intent(inout), dimension(ilg,lay + 2) :: flcd !< Clear sky thermal downward flux profile \f$[W/m^2]\f$

    ! inout arrays used for random number generator
    integer, intent(inout), dimension(ilg,4)    :: iseedrow !< Components of the the "seeds" for
                                                            !! the random number generator \f$[1]\f$

    ! arrays containing the indices of the subcolumns used for the
    ! sw and lw radiative transfer calculations

    real, intent(inout), dimension(ilg,max_sam) :: colnum_sw !< Sequence of subgrid columns used for solar radiative
                                                             !! transfer calculations \f$[1]\f$
    real, intent(inout), dimension(ilg,max_sam) :: colnum_lw !< Sequence of subgrid columns used for solar radiative
                                                             !! transfer calculations \f$[1]\f$
    real, intent(inout), dimension(ilg,max_sam) :: colnum    !< Sequence of subgrid columns used for radiative
                                                             !! transfer calculations \f$[1]\f$

    !
    logical, intent(in) :: lcsw  !< Switch to do solar radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
    logical, intent(in) :: lclw  !< Switch to do thermal radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
    !
    !Logical used mostly for offline calculations
    logical, intent(in) :: lrefract     !< Account for refraction in solar rt (.true.) or not (.false.)
    logical, intent(in) :: l_zero_lwsrc !< Zero thermal sources (.true.) or not (.false.)

    character(len=16), intent(in) :: rt_scheme_s

    ! Local arrays
    integer, dimension(nbs,maxng,2) :: nsample_sw !< Number of samples to use for each quadrature point in solar
    integer, dimension(nbl,maxng,2) :: nsample_lw !< Number of samples to use for each quadrature point in thermal
  
    ! Local scalar
    integer :: total_samples_sw ! Total number of solar samples to use for McICA
    integer :: total_samples_lw ! Total number of thermal samples to use for McICA
    integer :: total_samples    ! Maximum total number of samples to use for McICA
    integer :: icolumn_sw       ! Starting subcolumn for solar calculations when using a common "pool" of subcolumns

    if (rt_scheme_s(1:9) == 'RADDRIV11') then

    !
    !     define the spectral sampling for the shortwave and longwave.
    !
       call initspecsampl2(nsample_sw, nsample_lw, total_samples_sw, total_samples_lw, &
                           nbs, nbl, maxng, ivers, lradforce, max_sam)

       total_samples = max(total_samples_sw,total_samples_lw)

    ! Check if number of samples is larger than nxloc.  If that is the case the arrays will be too large
    ! and we will do a controlled exit.
       if (total_samples > nxloc) call xit('raddriv',-1)

       call raddriv11(hrs, hrl, hrsc, hrlc, hrsh2o, hrso3, hrsco2, hrso2,   &
                      hrsch4, hrlh2o, hrlo3, hrlco2, hrlch4, hrln2o,        &
                      fsau, fsad, flau, flad, fscu, fscd, flcu, flcd,       &
                      fsg,  fsd,  fsf,  fsv,  fsi,  fdl,  flg,  fdlc,       &
                      csb,  clb,  fsr,  fsrc, olr,  olrc, par,  csd,        &
                      csf,  fslo, fsamoon, flamoon, fso, fsdb, fsfb, csdb,  &
                      csfb, fssb, fsscb, wrka, wrkb, fsgt, fsdt, fsft,      &
                      fsvt, fsit, fdlt, flgt, fdlct, csbt, clbt, csdt,      &
                      csft, fsdbt, fsfbt, csdbt, csfbt, fssbt, fsscbt,      &
                      tbnd, shtj, tfull, shj, dp, dz, t, o3, q,             &
                      co2, ch4, an2o, f11, f12, anu, eta, switch_mam,       &
                      salb, csal, pressg, gt, o3top, rmu, solv,             &
                      vstau, vsssa, vsg, vsabs,                             &
                      exta, exoma, exomga, fa, absa,                        &
                      em0, cldt, rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                      salbt, csalt, em0t, gtt, faret,                       &
                      colnum_sw, colnum_lw, colnum, nsample_sw, nsample_lw, &
                      icolumn_sw,                                           &
                      max_sam, iseedrow, lcsw, lclw, total_samples_lw,      &
                      total_samples_sw, total_samples, maxng,               &
                      il1, il2, ilg, lay, lev, nxloc, ntile, cldwatmin,     &
                      ivers, jlat, kount, nbl, nbs, rrsq, solar_c, pi,      &
                      use_mcica, lradforce, lrad_flux_profs, iactive_rt,    &
                      itilerad, lrefract, l_zero_lwsrc, nstrm, rt_column_sample)

    else

       call raddriv10(hrs, hrl, hrsc, hrlc, hrsh2o, hrso3, hrsco2, hrso2,    &
                      hrsch4, hrlh2o, hrlo3, hrlco2, hrlch4, hrln2o,         &
                      fsau, fsad, flau, flad, fscu, fscd, flcu, flcd,        &
                      fsg,  fsd,  fsf,  fsv,  fsi,  fdl,  flg,  fdlc,        &
                      csb,  clb,  fsr,  fsrc, olr,  olrc, par,  csd,         &
                      csf, fslo, fsamoon, flamoon, fso, fsdb, fsfb, csdb,    &
                      csfb, fssb, fsscb, wrka, wrkb, fsgt, fsdt, fsft,       &
                      fsvt, fsit, fdlt, flgt, fdlct, csbt, clbt, csdt,       &
                      csft, fsdbt, fsfbt, csdbt, csfbt, fssbt, fsscbt,       &
                      tbnd, shtj, tfull, shj, dp, dz, t, o3, q, co2, ch4,    &
                      an2o, f11, f12, f113, f114, cld, anu, eta, switch_mam, &
                      salb, csal, pressg, gt, o3top, rmu, solv,              &
                      vstau, vsssa, vsg, vsabs,                              &
                      exta, exoma, exomga, fa, absa,                         &
                      em0, cldt, rel_sub, rei_sub, clw_sub, cic_sub, ncldy,  &
                      salbt, csalt, em0t, gtt, faret,                        &
                      colnum_sw, colnum_lw, max_sam, iseedrow, lcsw, lclw,   &
                      il1, il2, ilg, lay, lev, lev1, nxloc, ntile, cldwatmin,&
                      ivers, jlat, kount, nbl, nbs, rrsq, solar_c,           &
                      use_mcica, lradforce, lrad_flux_profs, iactive_rt,     &
                      itilerad, lrefract, l_zero_lwsrc, nstrm)
    end if

    return
  end subroutine raddriv
