!> \file
!>\brief Driver to call radiative transfer routines (solar, thermal, LTE and non-LTE)
!!
!! @author Jiangnan Li
!
subroutine raddriv10(hrs, hrl, hrsc, hrlc, hrsh2o, hrso3, hrsco2, hrso2,    &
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
  !
  !     * nov 02/2018 - j. cole     - add radiative flux profiles
  !     * nov 01/2017 - j. cole     - added cmip6 stratospheric aerosols.
  !     * feb 10/2015 - m.lazare/   new version for gcm18:
  !     *               j.cole/     - ksalb and zspd not needed, and
  !     *               j.li.         also remove pblt since never used.
  !     *                           - wrka,wrkb now dimensioned over ib
  !     *                             and passed out to physics, etc,
  !     *                             ie no longer a work field.
  !     *                           - calls to new subroutines
  !     *                             sw_cld_props4 and lw_cld_props3.
  !     *                           - compute the direct beam using the
  !     *                             unscaled cloud optical properties.
  !     * jun 25,2013 - m.lazare/   new version for gcm17:
  !     *               j.cole/     - compute and save the band-mean
  !     *               j.li/         values for fsd,fsf,fssb,csd,csf.
  !     *               k.vonsalzen.- support for pam.
  !     *                           - calculate heating rates in usual
  !     *                             manner (aggregate into hrs or hrl
  !     *                             rather than separate gas band
  !     *                             interactions) if not running mam.
  !     *                           - include semi-direct effect.
  !     *                           - calls to revised new routines:
  !     *                             {bcaero4,ocaero4,sw_cld_props3,
  !     *                             sattenu6,lattenu6}.
  !     * may 01,2012 - j.li/       previous version raddriv8 for gcm16:
  !     *               j.cole/     - revised calls for changes to
  !     *               m.lazare.     isccp simulator.
  !     *                           - remove background aerosols.
  !     *                           - add diagnostic capability for
  !     *                             aerosol optical depth.
  !     *                           - modifications to radiative forcing.
  !     *                           - add solar continuum, which also
  !     *                             requires changes to new versions
  !     *                             gasopts5 and ckdsw4 calls.
  !     *                           - revised solar variablity taken
  !     *                             from lean's recommendation.
  !     *                           - integration of correlated-k with
  !     *                             mam radiation.
  !     *                           - bugfix to include second sub-band
  !     *                             of ib=1 in par.
  !     *                           - isothermal, not extrapolate, for
  !     *                             moon layer (in this routine and
  !     *                             also new planck3).
  !     *                           - improvements to radiative fluxes,
  !     *                             which involve saving
  !     *                             {fsr,fsrc,olr,olrc} and not
  !     *                             calculating {fsa,fla} from vertically
  !     *                             integrating heating rates. as well,
  !     *                             absorption in moon layer of l/w
  !     *                             radiation is also added.
  !     * apr 21,2010 - j.li/       previous version raddriv7 for gcm15i:
  !     *               j.cole/     - add calculation of "true" diagnostic
  !     *               m.lazare.     fso including solar variability.
  !     *                             this requires an additional data
  !     *                             statement in new called ckdsw3 for
  !     *                             incident solar in each band (new
  !     *                             common block "swband").
  !     *                           - changes to the s/w optical properties
  !     *                             of explosive volcanoes by changing
  !     *                             particle sizes from 0.166 microns to
  !     *                             0.35 microns.
  !     *                           - add l/w effect of volcanoes.
  !     *                           - improvements for accuracy to l/w
  !     *                             (changes in calls to new routines:
  !     *                             ckdlw4,gasoptl7,gasoptlgh6).
  !     * feb 18,2009 - l.solheim/  previous version raddriv6 for gcm15h:
  !     * feb 18,2009 - m.lazare /  - implementation of 3d ghg (new calls).
  !     *               j.li.       - include effect of explosive
  !     *                             volcanoes under control of "iexplvol".
  !     *                           - include possibility of solar
  !     *                             variability.
  !     *                           - new calls to revised rad routines.
  !     *                           - radcon_t common block removed and
  !     *                             solar constant passed instead.
  !     * apr 21,2008 - l.solheim/  - cosmetic change to add threadprivate
  !     *               m.lazare.     for common block "trace", in support
  !     *                             of "radforce" model option.
  !     *                           - add calculation of new optional
  !     *                             diagnostic radiative forcing fields
  !     *                             under control of new passed-in
  !     *                             switch "iradforce" (cosmetic).
  !     *                           - use {il1g,il2g} instead of {1,lengath}
  !     *                             in s/w section, to avoid passing
  !     *                             "1" to subroutine(s) call (bad form).
  !     *                             also cosmetic.
  !     *                           - combined mcica/non-mcica version:
  !     *                             water content and equivilent
  !     *                             radius passed in and all
  !     *                             optical properties calculated
  !     *                             inside in new routines.
  !     *                           - surface emissivity field (em0) now
  !     *                             passed in and used (non-unity only
  !     *                             over water) and work field removed.
  !     *                           - gustiness field (gust) passed in
  !     *                             and used for surface albedo
  !     *                             formulation (iff ksalb=1).
  !     *                           - internal work fields removed in
  !     *                             calls to routines.
  !     *                           - methane effect added to solar.
  !     *                           - more accurate solar calculations
  !     *                             (constants, strandn2, stranup2).
  !     *                           - effect of black carbon and organic
  !     *                             carbon added.
  !     *                           - gustiness field no longer passed
  !     *                             in since effect is now already
  !     *                             contained in zspd from physics.
  !     *                           - calls to new routines.
  !     * jan 13/2007 - k.vonsalzen/  previous version raddriv4 for gcm15f.
  !     *               m.lazare/
  !     *               j.li/
  !     *               p.vaillancourt.
  !
  use ckdsw4, only : gws1, gws1gh, gws2, gws2gh, gws3, gws3gh, gws4, gws4gh

  implicit none

  real, intent(in) :: cldwatmin  !< Minimum threshold for cloud water content \f$[kg/kg]\f$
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
  logical, intent(in) :: switch_mam  !< True when running in high-top mode
  logical, intent(in) :: lradforce
  logical, intent(in) :: lrad_flux_profs
  logical, intent(in) :: use_mcica  !< Switch to use McICA or determinstic radiative transfer \f$[unitless]\f$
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
  !     * radiative flux profiles under control of "lrad_flux_profs"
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
  !
  logical, intent(in) :: lcsw  !< Switch to do solar radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw  !< Switch to do thermal radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  !
  !Logical used mostly for offline calculations
  logical, intent(in) :: lrefract     !< Account for refraction in solar rt (.true.) or not (.false.)
  logical, intent(in) :: l_zero_lwsrc !< Zero thermal sources (.true.) or not (.false.)
  !
  real :: absc
  real :: dfnet
  real :: dfnetc
  real :: dtr1
  real :: epsd0
  real :: fracs
  logical :: gh
  real :: gw
  real :: gwgh
  integer :: i
  integer :: ib
  integer :: icolumn
  integer :: idum1
  integer :: idum2
  integer :: ig
  integer :: igh
  integer :: igtmp
  integer :: il
  integer :: il1g
  integer :: il2g
  integer :: ind1
  integer :: isample
  integer :: j
  integer :: jyes
  integer :: k
  integer :: kp1
  integer :: l
  integer :: lengath
  integer :: m
  integer :: mcont
  real :: pgw
  real :: qmr
  real :: rgw
  real :: scale_x
  real :: tau
  real :: tran0
  real :: ubeta0
  real :: www
  real :: x
  real :: x1
  real :: x2
  real :: x3
  real :: zero
  !
  real, parameter :: min_temp = 120.0 ! minimum temperature in kelvins
  real, parameter :: max_temp = 400.0 ! maximum temperature in kelvins
  !
  !     * work arrays.
  !
  real  ,  dimension(ilg,ntile,lev)     :: flxut
  real  ,  dimension(ilg,ntile,lev)     :: flxdt
  real  ,  dimension(ilg,ntile,2,lev)   :: reflt
  real  ,  dimension(ilg,ntile,2,lev)   :: trant
  real  ,  dimension(ilg,ntile)         :: albsurt
  real  ,  dimension(ilg,ntile)         :: csalgt
  real  ,  dimension(ilg,ntile)         :: bst
  real  ,  dimension(ilg,ntile)         :: em0tl
  real  ,  dimension(ilg,ntile)         :: gttl
  real  ,  dimension(ilg,ntile)         :: farel
  real  ,  dimension(ilg,ntile)         :: farelg
  real  ,  dimension(ilg,ntile,nbs)     :: salbtl
  real  ,  dimension(ilg,ntile,nbs)     :: csaltl
  integer, dimension(ilg,ntile)         :: itile
  integer, dimension(ilg,ntile)         :: itileg
  !
  !****************************
  !     * internal work arrays:
  !****************************
  !
  !     * general work arrays.
  !
  integer, parameter :: maxng = 10
  integer, dimension(nbs,maxng,2) :: nsample_sw !< Variable description\f$[units]\f$
  integer, dimension(nbl,maxng,2) :: nsample_lw !< Variable description\f$[units]\f$
  !==================================================================
  !     radiation driver, we used CKD method for gaseous transimision.
  !     For solar radiation, there are two parts: swtran calculates the
  !     ckd sectors with lower values of extinction coefficients but
  !     contains main radiation energy, swtragh calculates the the sectors
  !     with higher values of extinction coefficients, in this part
  !     because the optical depth is very large the scattering becaomes
  !     very weak, the radiative transfer can be much simlified. The same
  !     is longwave. This method saves a lot of computing time.
  !
  !     The McICA is used to deal with cloud overlap and and internal
  !     inhomogenity
  !     There are two schemes for aerosol radiative treatment, bulk and
  !     PLA, in bulk scheme the aerosol size is considered for only two
  !     modes, in PLA the spectral size distribution is considered. Five
  !     types of aerosols of so4, bc, oc, sea salt and dust are included,
  !     for PLA the internal mixing of so4, bc and oc is used.
  !     For solar and longwave radiation there is a moon layer to deal
  !     with the space from toa to teh top level of the cloud.
  !
  !     following working arraies are defined in each subrotines
  !==================================================================
  real  ,  dimension(ilg,lay)     :: pg
  real  ,  dimension(ilg,lay)     :: qg
  real  ,  dimension(ilg,lay)     :: p
  real  ,  dimension(ilg,lay)     :: dpg
  real  ,  dimension(ilg,lay)     :: taur
  real  ,  dimension(ilg,lay)     :: taug
  real  ,  dimension(ilg,lay)     :: taua
  real  ,  dimension(ilg,lay)     :: f1
  real  ,  dimension(ilg,lay)     :: f2
  real  ,  dimension(ilg,lay)     :: tauomc
  real  ,  dimension(ilg,lay)     :: o3g
  real  ,  dimension(ilg,lay)     :: co2g
  real  ,  dimension(ilg,lay)     :: ch4g
  real  ,  dimension(ilg,lay)     :: o2
  real  ,  dimension(ilg,lay)     :: dip
  real  ,  dimension(ilg,lay)     :: dt
  real  ,  dimension(ilg,lay)     :: cldg
  real  ,  dimension(ilg,lay)     :: o2g
  real  ,  dimension(ilg,lay)     :: t_clip
  real  ,  dimension(ilg,lev)     :: flxu
  real  ,  dimension(ilg,lev)     :: flxd
  real  ,  dimension(ilg,lev)     :: pfull
  real  ,  dimension(ilg,lev)     :: tf_clip
  real  ,  dimension(ilg,2,lev)   :: refl
  real  ,  dimension(ilg,2,lev)   :: tran
  real  ,  dimension(ilg,12)      :: a1
  real  ,  dimension(ilg)         :: bs
  real  ,  dimension(ilg)         :: c1
  real  ,  dimension(ilg)         :: c2
  integer, dimension(ilg)         :: mtop
  real  ,  dimension(12)          :: svar
  !
  !     * gathered and other work arrays used generally by solar.
  !
  real  ,  dimension(ilg,lay)     :: taucsg
  real  ,  dimension(ilg,lay)     :: tauomgc
  real  ,  dimension(ilg,lay,2)   :: tauomgc_4str
  real  ,  dimension(ilg,lay)     :: tg
  real  ,  dimension(ilg,lay)     :: tauoma
  real  ,  dimension(ilg,lay)     :: tauomga
  real  ,  dimension(ilg,lay,2)   :: tauomga_4str
  real  ,  dimension(ilg,lay)     :: f2_4str
  real  ,  dimension(ilg,2,lev)   :: cumdtr
  real  ,  dimension(ilg,12)      :: a1g
  real  ,  dimension(ilg)         :: dp0g
  real  ,  dimension(ilg)         :: o3topg
  real  ,  dimension(ilg)         :: rmug
  real  ,  dimension(ilg)         :: wrkag
  real  ,  dimension(ilg)         :: wrkbg
  real  ,  dimension(ilg)         :: cldtg
  integer, dimension(ilg,lay)     :: inptg
  integer, dimension(ilg,lay)     :: inptmg
  integer, dimension(ilg,lay)     :: nblk
  integer, dimension(ilg,lay)     :: nblkg
  integer, dimension(ilg)         :: isun
  !
  !     * work arrays used generally by longwave.
  !
  real  ,  dimension(ilg,lay)     :: tauci
  real  ,  dimension(ilg,lay)     :: omci
  real  ,  dimension(ilg,lay)     :: gci
  real  ,  dimension(ilg,lay,6)   :: psi
  real  ,  dimension(ilg,lay)     :: cldm   ! Un-used
  real  ,  dimension(ilg,lay)     :: urbf
  real  ,  dimension(ilg,lay,2)   :: urbf4
  real  ,  dimension(ilg,lay)     :: dbf
  real  ,  dimension(ilg,lev)     :: bf
  real  ,  dimension(ilg)         :: urbf0
  real  ,  dimension(ilg)         :: bf0
  integer, dimension(ilg,lay)     :: inpt
  integer, dimension(ilg,lay)     :: inptm
  integer, dimension(ilg,lay)     :: inpr
  integer, dimension(ilg)         :: nct
  real, dimension(ilg,2)          :: toa_olr
  !
  !     * work arrays used by mcica
  !
  real(8), dimension(ilg)         :: ran_num
  real, dimension(ilg,lay)        :: cf_mcica
  real, dimension(ilg,lay)        :: wclw
  real, dimension(ilg,lay)        :: wcli
  real, dimension(ilg,lay)        :: rel
  real, dimension(ilg,lay)        :: rei
  integer, dimension(ilg)         :: ran_index
  integer, dimension(ilg)         :: tmp_count
  !
  !     * band information.
  !
  real, dimension(nbl) :: sfinptl
  integer, parameter, dimension(4) :: kgs = [6, 4, 6, 4]
  integer, parameter, dimension(9) :: kgl = [1, 1, 2, 5, 2, 3, 3, 6, 4]
  !     * for maximum height about 0.005 mb (100 km).
  integer, parameter, dimension(4) :: kgsgh = [3, 4, 4, 9]
  integer, parameter, dimension(9) :: kglgh = [5, 1, 3, 5, 4, 0, 7, 3, 6]
  !
  !----------------------------------------------------------------------
  !     this code can be extended to about 100 km, if the model top level
  !     is lower than the maximum height, the calculation can be
  !     simplified with less numbers of kgsgh and kglgh accounted
  !     if model top level is close to 1 mb:
  !
  !     data kgsgh / 3, 3, 3, 6 /
  !     data kglgh / 2, 1, 2, 4, 3, 0, 6, 2, 3 /
  !----------------------------------------------------------------------
  !
  !----------------------------------------------------------------------
  !     for hrcoef, 9.80665 / 1004.64 / 100 = 9.761357e-05, in (k / sec),
  !     since we use dp (diff in pressure) instead of diff in meter,
  !     there is a factor 1.02. thus 9.761357e-05 * 1.02 = 9.9565841e-05
  !     WETUV is the weight of each solar beam to UV index
  !----------------------------------------------------------------------
  !
  real, parameter :: hrcoef = 9.9565841e-05
  real, parameter :: cut = 0.001
  !     the value for scale_solar was taken from lean's recommendation
  !     in the cmip5 documentation.
  real, parameter :: specirr = 1367.9396
  real, parameter :: scale_solar = 0.9965
  real, parameter :: qmin = 2.e-6

  real, dimension(4) :: band_gw
  !
  !=======================================================================
  real, parameter :: pi =  3.1415926
  !
  !----------------------------------------------------------------------
  !     scale mean (annual) value of solar constant by rrsq accounting
  !     for eccentricity (passed through common block "eccent" - see
  !     routine sdet4). the spectral irradiance for model is 1367.9396
  !     w/m2  which is the solar energy contained in the spectral
  !     region 0.2 - 10 um (50000 - 1000 cm).
  !     for longwave, from band1 to band4, the solar and infrared
  !     interaction is considered. the total solar energy considered in
  !     the infrared region is 11.9096 w / m2. sfinptl is the input
  !     solar flux in each longwave band
  !     the solar input in shortwave region is 1367.9396 - 11.9096 =
  !     1356.0300, the solar fractions for each band are set in gasopts2
  !----------------------------------------------------------------------
  !
  fracs                     =  rrsq * solar_c / specirr
  x                         =  fracs / pi
  !
  sfinptl(1)                =  3.67839 * x
  sfinptl(2)                =  2.79694 * x
  sfinptl(3)                =  3.20284 * x
  sfinptl(4)                =  1.13984 * x
  sfinptl(5)                =  0.31893 * x
  sfinptl(6)                =  0.35404 * x
  sfinptl(7)                =  0.29578 * x
  sfinptl(8)                =  0.99624e-01 * x
  sfinptl(9)                =  0.23220e-01 * x
  !
  !----------------------------------------------------------------------
  !     initialization
  !----------------------------------------------------------------------
  do i = 1, 12
    svar(i)                 = solv(i) * rrsq * scale_solar
  end do ! loop 10
  !
  do i = il1, il2
    pfull(i,lev)            =  0.01 * pressg(i) * shtj(i,lev)
    mtop(i)                 =  0
    isun(i)                 =  1
  end do ! loop 20
  !------------------------------------------------------------------------
  ! create mask indicating if calculation should be performed for current
  ! tile (1) or not (0).  if itilerad=0 (no tiles) it defaults to only one
  ! tile, if itilerad=1 it uses faret to decide if calculation should
  ! be performed and if itilerad=2 then tiles will be randomly sampled,
  ! as in mcica.
  !------------------------------------------------------------------------

  if (itilerad == 0) then
    ! jnsc add computation of the mean surface emissivity, albedo and skin temperature
    itile(il1:il2,1) = 1
    do k = 1, ntile
      do i = il1, il2
        if (k == 1) then
          itile(i,k) = 1
          farel(i,k) = 1.0
        else
          itile(i,k) = 0
          farel(i,k) = 0.0
        end if
        em0tl(i,k) = em0(i)
        gttl(i,k)  = gt(i)
        do ib = 1, nbs
          salbtl(i,k,ib) = salb(i,ib)
          csaltl(i,k,ib) = csal(i,ib)
        end do ! ib
      end do ! i
    end do ! k
  else if (itilerad == 1) then
    do k = 1, ntile
      do i = il1, il2
        if (faret(i,k) > 0.0) then
          itile(i,k) = 1
        else
          itile(i,k) = 0
        end if
        em0tl(i,k) = em0t(i,k)
        gttl(i,k)  = gtt(i,k)
        farel(i,k) = faret(i,k)
        do ib = 1, nbs
          salbtl(i,k,ib) = salbt(i,k,ib)
          csaltl(i,k,ib) = csalt(i,k,ib)
        end do ! ib
      end do ! i
    end do ! k
  end if
  !
  do k = 1, lay
    do i = il1, il2
      x                       =  0.01 * pressg(i)
      p(i,k)                  =  shj (i,k) * x
      pfull(i,k)              =  shtj(i,k) * x
      !
      !----------------------------------------------------------------------
      !     o2 mass mixing ratio, not treated as ghg but make it 3d
      !     consistent with other gases
      !----------------------------------------------------------------------
      !
      o2(i,k)                 =  0.2315
    end do
  end do ! loop 30
  !
  !----------------------------------------------------------------------
  !     determination of the highest pressure level for continuum
  !     calculations (> 200 mb). reusing spaces of mtop and isun.
  !----------------------------------------------------------------------
  !
  do k = 1, lev
    do i = il1, il2
      if (pfull(i,k) >= 200.) then
        mtop(i)               =  mtop(i) + 1
        if (mtop(i) == 1) isun(i) =  k
      end if
    end do
  end do ! loop 35
  !
  mcont = lev
  !
  do i = il1, il2
    mcont                   =  min (isun(i), mcont)
  end do ! loop 36
  mcont = mcont - 1
  !
  !----------------------------------------------------------------------
  ! clip the temperature profiles as needed so they are limited to be
  ! within the allowed range.
  !----------------------------------------------------------------------
  !
  do k = 1, lay
    do i = il1, il2
      tbnd(i,k) =  0.0
    end do ! i
  end do ! k

  do k = 1, lev
    do  i = il1, il2

      tf_clip(i,k) = tfull(i,k)

      if (tf_clip(i,k) <= min_temp) then
        tf_clip(i,k) = min_temp
      end if

      if (tf_clip(i,k) >= max_temp) then
        tf_clip(i,k) = max_temp
      end if

    end do ! i
  end do ! k

  do k = 1, lay
    do  i = il1, il2

      t_clip(i,k) = t(i,k)

      if (t_clip(i,k) <= min_temp) then
        t_clip(i,k) = min_temp
        tbnd(i,k) = tbnd(i,k) + 1.0
      end if

      if (t_clip(i,k) >= max_temp) then
        t_clip(i,k) = max_temp
        tbnd(i,k) = tbnd(i,k) + 1.0
      end if

    end do ! i
  end do ! k
  !
  !----------------------------------------------------------------------
  ! define the spectral sampling for the shortwave and longwave.
  !----------------------------------------------------------------------
  !
  call initspecsampl2(nsample_sw, nsample_lw, idum1, idum2, &
                      nbs, nbl, maxng, ivers, lradforce, max_sam)
  !
  !----------------------------------------------------------------------
  !     calculate the cloud parameters for swtran and lwtran
  !     reusing inptg, inptmg, tauomgc space
  !----------------------------------------------------------------------
  !
  call cldifm5(cldm, tauomgc, cld, a1, nblk, inptmg, cut, il1, il2, ilg, lay, lev)
  !
  !----------------------------------------------------------------------
  !     determination of the interpretation points in pressure. inpt for
  !     28 reference levels and inptm for 18 levels
  !----------------------------------------------------------------------
  !
  call preintp2(inpt, inptm, dip, a1(1,12), p, il1, il2, ilg, lay)
  !
  if (lcsw) then
    csd(il1:il2) = 0.0
    csf(il1:il2) = 0.0
    fsr (il1:il2) = 0.0
    fsrc(il1:il2) = 0.0
    csb(il1:il2) = 0.0
    fsg(il1:il2) = 0.0
    fsd(il1:il2) = 0.0
    fsf(il1:il2) = 0.0
    fsi(il1:il2) = 0.0
    fsv(il1:il2) = 0.0
    par(il1:il2) = 0.0
    fsamoon(il1:il2) = 0.0
    csdb(il1:il2,1:nbs)  = 0.0
    csfb(il1:il2,1:nbs)  = 0.0
    fsdb(il1:il2,1:nbs)  = 0.0
    fsfb(il1:il2,1:nbs)  = 0.0
    fssb(il1:il2,1:nbs)  = 0.0
    fsscb(il1:il2,1:nbs) = 0.0
    wrka(il1:il2,1:nbs) = 0.0
    wrkb(il1:il2,1:nbs) = 0.0
    csdt(il1:il2,1:ntile) = 0.0
    csft(il1:il2,1:ntile) = 0.0
    csbt(il1:il2,1:ntile) = 0.0
    fsgt(il1:il2,1:ntile) = 0.0
    fsdt(il1:il2,1:ntile) = 0.0
    fsft(il1:il2,1:ntile) = 0.0
    fsit(il1:il2,1:ntile) = 0.0
    fsvt(il1:il2,1:ntile) = 0.0
    !
    csdbt (il1:il2,1:ntile,1:nbs) = 0.0
    csfbt (il1:il2,1:ntile,1:nbs) = 0.0
    fsdbt (il1:il2,1:ntile,1:nbs) = 0.0
    fsfbt (il1:il2,1:ntile,1:nbs) = 0.0
    fssbt (il1:il2,1:ntile,1:nbs) = 0.0
    fsscbt(il1:il2,1:ntile,1:nbs) = 0.0
    !
    reflt (il1:il2,1:ntile,1:2,1:lev) = 0.0
    trant (il1:il2,1:ntile,1:2,1:lev) = 0.0
    !
    ! NOTE: Using 'band_gw' directly from the ckdsw4 module changes the bit-pattern;
    !       add direct computation until next development cycle.
    !--------------------------------------------------------------------
    ! compute the total energy incident at toa in each of the solar bands
    !--------------------------------------------------------------------
    band_gw(1) = sum(gws1(:)) + sum(gws1gh(:))
    band_gw(2) = sum(gws2(:)) + sum(gws2gh(:))
    band_gw(3) = sum(gws3(:)) + sum(gws3gh(:))
    band_gw(4) = sum(gws4(:)) + sum(gws4gh(:))
    !
    do i = il1, il2
      fslo(i)                 =  11.9096 * rmu(i) * fracs
      !
      !       * note: no perturbation in the "overlap" region beyond 4 microns
      !       *       and initialize fso to fslo.
      !
      fso(i)                  = fslo(i)
    end do
    !
    do k = 1, lay
      do i = il1, il2
        hrs(i,k)                =  0.0
        hrl(i,k)                =  0.0
        hrsc(i,k)               =  0.0
        hrlc(i,k)               =  0.0
        hrsh2o(i,k,1)           =  0.0
        hrsh2o(i,k,2)           =  0.0
        hrsh2o(i,k,3)           =  0.0
        hrso3 (i,k,1)           =  0.0
        hrso3 (i,k,2)           =  0.0
        hrso3 (i,k,3)           =  0.0
        hrso3 (i,k,4)           =  0.0
        hrso3 (i,k,5)           =  0.0
        hrso3 (i,k,6)           =  0.0
        hrso3 (i,k,7)           =  0.0
        hrso3 (i,k,8)           =  0.0
        hrso3 (i,k,9)           =  0.0
        hrsco2(i,k)             =  0.0
        hrsch4(i,k)             =  0.0
        hrso2(i,k,1)            =  0.0
        hrso2(i,k,2)            =  0.0
      end do
    end do

    if (lrad_flux_profs) then
      ! initialize radiative flux profiles to zero
      do l = 1, lay + 2
        do il = il1, il2
          fsau(il,l) = 0.0
          fsad(il,l) = 0.0
          flau(il,l) = 0.0
          flad(il,l) = 0.0
          fscu(il,l) = 0.0
          fscd(il,l) = 0.0
          flcu(il,l) = 0.0
          flcd(il,l) = 0.0
        end do ! il
      end do ! l
    end if
    !
    !----------------------------------------------------------------------
    !     determine whether grid points are in daylight. gather the
    !     required field for daylight region
    !----------------------------------------------------------------------
    !
    jyes = 0
    do i = il1, il2
      if (rmu(i) > 0.001) then
        jyes                  =  jyes + 1
        isun(jyes)            =  i
      end if
    end do ! loop 200
    lengath = jyes
    il1g = 1
    il2g = lengath
    if (lengath /= 0) then ! skip unnecessary solar !
      !
      do i = il1g, il2g
        j = isun(i)
        o3topg(i)               =  o3top(j)
        cldtg(i)                =  cldt(j)
        dp0g(i)                 =  1.02 * pfull(j,1)
        !
        !----------------------------------------------------------------------
        !     c1 and c2 are coefficients for swtran
        !----------------------------------------------------------------------
        !
        if (lrefract) then ! Account for refraction
          rmug(i) = (2.0 * rmu(j) + sqrt(498.5225 * &
                     rmu(j) * rmu(j) + 1.0)) / 24.35
        else ! Don't account for refraction
          rmug(i) = rmu(j)
        end if ! lrefract

        c1(i)                   =  0.75 * rmug(i)
        c2(i)                   =  2.0 * c1(i) * rmug(i)
        !
        a1g(i,1)                =  a1(j,1)
        a1g(i,2)                =  a1(j,2)
        a1g(i,3)                =  a1(j,3)
        a1g(i,4)                =  a1(j,4)
        a1g(i,5)                =  a1(j,5)
        a1g(i,6)                =  a1(j,6)
        a1g(i,7)                =  1.0 - a1g(i,1) - a1g(i,2) - a1g(i,3)
        if (a1g(i,2) >= cut) then
          a1g(i,8)              =  a1g(i,4) / a1g(i,2)
        else
          a1g(i,8)              =  0.0
        end if
        !
        a1g(i,9)                =  0.0
        a1g(i,10)               =  0.0
        a1g(i,11)               =  0.0
        x                       =  a1g(i,3) + a1g(i,5) + a1g(i,6)
        if (x >= cut) then
          if (a1g(i,1) >= cut) then
            a1g(i,9)            =  a1g(i,6) / (x * a1g(i,1))
          end if
          if (a1g(i,2) >= cut) then
            a1g(i,10)           =  a1g(i,5) / (x * a1g(i,2))
          end if
          a1g(i,11)             =  a1g(i,3) / x
        end if
        !
        a1g(i,12)               =  a1(j,12)
        flxu(i,lev)             =  0.0
        flxd(i,lev)             =  0.0
        !
        !----------------------------------------------------------------------
        !     using a1(i,3) for rmu3
        !----------------------------------------------------------------------
        !
        x                       =  1.0 - rmug(i)
        a1(i,3)                 =  x * x * x
        !
        a1(i,4)                 =  0.0
        a1(i,5)                 =  t_clip(j,1) - 250.0
      end do ! loop 230
      !
      do k = 1, lay
        kp1 = k + 1
        do i = il1g, il2g
          j = isun(i)
          flxu(i,k)             =  0.0
          flxd(i,k)             =  0.0
          !
          !------------------------------------------------------------
          ! convert from specific humidity to mixing ratio (bounded).
          ! reusing omci for dipg
          !------------------------------------------------------------
          !
          qmr                   =  q(j,k) / (1.0 - q(j,k))
          qg(i,k)               =  max (qmr, qmin)
          !
          nblkg(i,k)            =  nblk (j,k)
          !
          o2g(i,k)              =  o2(j,k)
          o3g(i,k)              =  o3(j,k)
          co2g(i,k)             =  co2(j,k)
          ch4g(i,k)             =  ch4(j,k)
          tg(i,k)               =  t_clip(j,k)
          dt(i,k)               =  tg(i,k) - 250.0
          pg(i,k)               =  p(j,k)
          omci(i,k)             =  dip(j,k)
          !
          inptg(i,k)            =  inpt(j,k)
          inptmg(i,k)           =  inptm(j,k)
          !
          dpg(i,k)              =  dp(j,k)
        end do ! loop 250
      end do ! loop 255
      do m = 1, ntile
        do i = il1g, il2g
          j = isun(i)
          itileg(i,m) = itile(j,m)
          farelg(i,m) = farel(j,m)
        end do ! i
      end do ! m
      !
      !----------------------------------------------------------------------
      !     solar: 4 band for cloud, aerosol, and rayleigh,
      !     20 + 15 (20) monochromatic calculations for gas and radiative
      !     transfer
      !
      !     flxu:   all sky sw upward flux.
      !     flxd:   all sky sw downward flux.
      !     fsg:    downward flux absorbed by ground.
      !     fsd:    direct downward flux at the surface.
      !     fsf:    diffuse downward flux at the surface.
      !     fsv:    visible downward flux at the surface.
      !     fsi:    near infrared downward flux at the surface.
      !     par:    photosynthetic active radiation.
      !     albpla: planetary albedo.
      !     fsr:    reflected all-sky solar flux at top.
      !     fsrc:   reflected clear-sky solar flux at top.
      !     fsamoon:absorbed all-sky solar flux in moon layer.
      !     csb:    net clear sky flux at surface.
      !     csd:    direct clear sky flux at surface.
      !     csf:    diffuse clear sky flux at surface.
      !     csdb:   clear sky direct downward at the surface for each band.
      !     csfb:   clear sky diffuse downward at the surface for each band.
      !     fsdb:   all sky direct downward at the surface for each band.
      !     fsfb:   all sky diffuse downward at the surface for each band.
      !     fssb:   all sky downward at the surface for each band.
      !     fsscb:  clear sky downward at the surface for each band.

      !     flxut:  tiled all sky sw upward flux.
      !     flxdt:  tiled all sky sw downward flux.
      !     fsgt:   tiled downward flux absorbed by ground.
      !     fsdt:   tiled direct downward flux at the surface.
      !     fsft:   tiled diffuse downward flux at the surface.
      !     fsvt:   tiled visible downward flux at the surface.
      !     fsit:   tiled near infrared downward flux at the surface.
      !     csbt:   tiled net clear sky flux at surface.
      !     csdt:   tiled direct clear sky flux at surface.
      !     csft:   tiled diffuse clear sky flux at surface.
      !     csdbt:  tiled clear sky direct downward at the surface
      !             for each band.
      !     csfbt:  tiled clear sky diffuse downward at the surface
      !             for each band.
      !     fsdbt:  tiled all sky direct downward at the surface
      !             for each band.
      !     fsfbt:  tiled all sky diffuse downward at the surface
      !             for each band.
      !     fssbt:  tiled all sky downward at the surface for each band.
      !     fsscbt: tiled clear sky downward at the surface for each band.
      !----------------------------------------------------------------------
      !
      icolumn = 1
      !
      !     * initialize tiled work fields.
      !
      do k = 1, lev
        do m = 1,ntile
          do i = il1g, il2g
            flxut(i,m,k) = 0.
            flxdt(i,m,k) = 0.
          end do
        end do
      end do ! loop 275

      do ib = 1, nbs
        !
        do k = 1, ntile
           do i = il1g, il2g
              j = isun(i)
              albsurt(i,k) = salbtl(j,k,ib)
              csalgt (i,k) = csaltl(j,k,ib)
           end do
        end do
        !
        !----------------------------------------------------------------------
        ! scaling aerosol optical properties. taua is aerosol optical depth
        !----------------------------------------------------------------------
        !
        do k = 1, lay
          do i = il1g, il2g
            j = isun(i)
            x1            =  vstau(j,k,ib)
            taua(i,k)     =  exta(j,k,ib) * dpg(i,k) + x1

            x2            =  x1 * vsssa(j,k,ib)
            tauoma(i,k)   =  exoma(j,k,ib) * dpg(i,k) + x2

            x3            =  x2 * vsg(j,k,ib)
            tauomga(i,k)  =  exomga(j,k,ib) * dpg(i,k) + x3

            f1(i,k)       =  fa(j,k,ib) * dpg(i,k) + x3 * vsg(j,k,ib)
            !
          end do
        end do

        if (nstrm == 4) then
          do k = 1, lay
            do i = il1g, il2g
              if (taua(i,k) > 1.0e-12) then
                j = isun(i)
                x1                  =  exomga(j,k,ib) / exoma(j,k,ib)
                x3                  =  vstau(j,k,ib) *  vsssa(j,k,ib) * vsg(j,k,ib)
                tauomga_4str(i,k,1) =  exomga(j,k,ib) * x1 * dpg(i,k) + x3 * vsg(j,k,ib)
                tauomga_4str(i,k,2) =  exomga(j,k,ib) * x1**2 * dpg(i,k) + x3 * vsg(j,k,ib)**2
                f1(i,k)             =  exomga(j,k,ib) * x1**3 * dpg(i,k) + x3 * vsg(j,k,ib)**3
              else
                tauomga(i,k)        =  0.0
                tauomga_4str(i,k,:) =  0.0
                f1(i,k)             =  0.0
              end if
            end do
          end do
        else
          tauomga_4str(:,:,:) = 0.0
          if (nstrm == 2) then
             do k = 1, lay
               do i = il1g, il2g
                 if (taua(i,k) <= 1.0e-12) then
                   f1(i,k) =  0.0              
                 end if
               end do
             end do
          end if
        end if
        !
        !----------------------------------------------------------------------
        !     raylei, near-ir rayleigh scattering, it is independent of ig.
        !     reusing a1(i,1) for moon layer attenuation
        !----------------------------------------------------------------------
        !
        if (ib /= 1) then
          call raylei (taur, ib, dpg, il1g, il2g, ilg, lay)
        end if
        !
        !
        do igtmp = 1, kgs(ib) + kgsgh(ib)

          if (igtmp <= kgs(ib)) then
            gh  = .false.
            ig  = igtmp
            igh = 1
          else
            gh  = .true.
            ig  = igtmp - kgs(ib)
            igh = 2
          end if
          !
          !        * multiple samples for this ig to reduce mcica noise.
          !
          www = 1.0/real(nsample_sw(ib,ig,igh))

          do isample = 1, nsample_sw(ib,ig,igh)

            !
            ! * randomly select a subcolumn upon which to perform
            ! * radiative transfer for this timestep and integration point.
            !
            call kissvec(iseedrow, ran_num, il1, il2, ilg)

            do i = il1, il2
              ind1 = floor(ran_num(i) * real(ncldy(i))) + 1
              if (ind1 > ncldy(i)) ind1 = ncldy(i)
              if (ind1 < 1)        ind1 = 1
              ran_index(i) = ind1
              if (lradforce) then ! radiative forcing on
                if (iactive_rt == 1) then ! interactive computation
                  colnum_sw(i,icolumn) = ind1
                else           ! diagnostic computation
                  ran_index(i) = colnum_sw(i,icolumn)
                end if
              end if

            end do             ! i

            icolumn = icolumn + 1

            do i = il1, il2
              ind1 = ran_index(i)
              do k = 1, lay
                wclw(i,k)    = clw_sub(i,k,ind1) * dz(i,k)
                wcli(i,k)    = cic_sub(i,k,ind1) * dz(i,k)
                rel(i,k)     = rel_sub(i,k,ind1)
                rei(i,k)     = rei_sub(i,k,ind1)
                if (wclw(i,k) > cldwatmin .or. wcli(i,k) > cldwatmin) then
                  cf_mcica(i,k) = 1.0
                else
                  cf_mcica(i,k) = 0.0
                end if
              end do          ! k
            end do             ! i

            if (nstrm > 0) rel = min(max(rel, 1.0), 20.0)

            !-----------------------------------------------------------------
            ! compute nct for the selected subcolumns.
            !-----------------------------------------------------------------
            do i = il1g, il2g
              j = isun(i)
              nct(i)       = lev
              tmp_count(i) = 0
              cldg(i,:)    = cf_mcica(j,:)
            end do             ! i

            do k = 1, lay
              do i = il1g, il2g
                if (cldg(i,k) > cut) then
                  tmp_count(i) = tmp_count(i) + 1
                end if
                if (tmp_count(i) == 1) then
                  nct(i) = k
                  tmp_count(i) = tmp_count(i) + 1
                end if
              end do          ! i
            end do             ! k
            !
            !------------------------------------------------------------------
            ! compute the shortwave cloud properties for this wavelength band
            ! and cloudy sub-column
            !------------------------------------------------------------------
            !
            call sw_cld_props4(taucsg, tauomc, tauomgc, tauomgc_4str, f2, f2_4str, & ! output
                               wrkag, wrkbg,                                       & ! output
                               cf_mcica, wclw, wcli, rel, rei, taua, tauoma,       & ! input
                               tauomga, tauomga_4str, f1, anu, cldtg, rmug, eta,   & ! input
                               isun, use_mcica, cut, lengath, il1, il2, ilg, lay, ib, nstrm) ! control
            !
            if (.not. gh) then ! perform integration over these ig values

              if (ib == 1) then
                !
                !-------------------------------------------------------------
                ! raylev, visible rayleigh scattering, it is dependant on ig.
                !-------------------------------------------------------------
                !
                call raylev2(taur, ig, dpg, a1(1,3), il1g, il2g, ilg, lay)
                !
                !-------------------------------------------------------------
                ! solar attenuation above the model top lay. only apply to band
                ! one for o3 and o2. this is true only for model top level above
                ! about 1 mb, water vapor contribution is small.
                !-------------------------------------------------------------
                !
                call sattenu6(a1, ib, ig, rmug, o3topg, co2g, ch4g, o2g, &
                              dp0g, a1g(1,12), dt, a1(1,5), inptg, gh,   &
                              il1g, il2g, ilg, lay)
              else
                do i = il1g, il2g
                  a1(i,1)           =  1.0
                end do ! loop 320
              end if
              !
              !---------------------------------------------------------------
              ! downward flux above 1 mb, further flux attenuation factor for
              ! the lower region
              !---------------------------------------------------------------
              !
              if (lev1 > 1) then
                call strandn3(trant, bs, a1, rmug, dpg, dt, o3g, o2g, &
                              a1(1,3),itileg, &
                              ib, ig, lev1, il1g, il2g, ilg, lay, lev, &
                              ntile)
              else
                do i = il1g, il2g
                  bs(i)             =  a1(i,1)
                end do ! loop 330
              end if
              !
              call gasopts5(taug, gw, dpg, ib, ig, o3g, qg, co2g, ch4g, o2g, &
                            inptmg, mcont, omci, dt, a1(1,3), lev1, gh, &
                            il1g, il2g, ilg, lay)
              !
              if (nstrm == 2 .or. nstrm == 0) then
                 if (nstrm == 2) then
                    f1(:, :) =  tauomga_4str(:, :, 1)
                    f2(:, :) =  tauomgc_4str(:, :, 1)
                 end if
                 call swtran_mcica(reflt, trant, itileg, cumdtr, bs, taua, taur, taug, &
                                   tauoma, tauomga, f1, f2, taucsg, tauomc, tauomgc, &
                                   cldg, rmug, c1, c2, albsurt, csalgt, nct, &
                                   cut, lev1, il1g, il2g, ilg, lay, lev, ntile)
              else
                 call swtran4st(reflt, trant, itileg, cumdtr, bs, taua, taur, taug, &
                                tauoma, tauomga, tauomga_4str, f1, f2_4str, &
                                taucsg, tauomc, tauomgc, tauomgc_4str,      &
                                cldg, rmug, albsurt, csalgt, nct, cut,      &
                                il1g, il2g, ilg, lay, lev, ntile)
              end if
              !
              if (lev1 > 1) then
                call stranup3(reflt, itileg, dpg, dt, o3g, o2g, ib, ig, &
                              lev1, il1g, il2g, ilg, lay, lev, ntile)
              end if
              !
              !----------------------------------------------------------------
              ! compute the gridbox mean refl and tran using reflt, trant and
              ! the fraction covered by each tile.
              !----------------------------------------------------------------
              !
              refl(il1:il2,1:2,1:lev) = 0.0
              tran(il1:il2,1:2,1:lev) = 0.0

              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    if (itileg(i,m) > 0) then
                      refl(i,1,k) = refl(i,1,k) + reflt(i,m,1,k) * farelg(i,m)
                      refl(i,2,k) = refl(i,2,k) + reflt(i,m,2,k) * farelg(i,m)
                      tran(i,1,k) = tran(i,1,k) + trant(i,m,1,k) * farelg(i,m)
                      tran(i,2,k) = tran(i,2,k) + trant(i,m,2,k) * farelg(i,m)
                    end if
                  end do ! i
                end do ! m
              end do ! k

              ! * for the total sky fluxes weight the clear and cloudy sky
              ! * fluxes by the total vertically projected cloud fraction.
              !
              do k = 1, lev
                do i = il1g, il2g
                  if (cldtg(i) < 1.0) then
                    refl(i,2,k) = (1.0 - cldtg(i)) * refl(i,1,k) + &
                                  cldtg(i)  * refl(i,2,k)
                    tran(i,2,k) = (1.0 - cldtg(i)) * tran(i,1,k) + &
                                  cldtg(i)  * tran(i,2,k)
                  end if
                end do ! i
              end do ! k
              !
              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    if (itileg(i,m) > 0) then
                      if (cldtg(i) < 1.0) then
                        reflt(i,m,2,k) = (1.0 - cldtg(i)) * reflt(i,m,1,k) &
                                         + cldtg(i) * reflt(i,m,2,k)
                        trant(i,m,2,k) = (1.0 - cldtg(i)) * trant(i,m,1,k) &
                                         + cldtg(i) * trant(i,m,2,k)
                      end if
                    end if
                  end do ! i
                end do ! m
              end do ! k
              !
              !-------------------------------------
              ! gather back the required fields
              !-------------------------------------
              !
              if (ib == 1) then
                x       = svar(10 - ig)
                scale_x = 1.0 ! not needed for band 1
              else
                x       = svar(8 + ib)
                scale_x = gw/band_gw(ib)
              end if
              rgw = (gw * fracs + scale_x * x) * www
              do i = il1, il2
                fso(i) = fso(i) + rgw * rmu(i)
              end do ! i
              do i = il1g, il2g
                j = isun(i)
                x               =  (1.0 - cldt(j)) * cumdtr(i,1,lev) + &
                                    cldt(j) * cumdtr(i,2,lev)
                a1(i,2)         =  rgw * rmu(j)
                wrka(j,ib)      =  wrka(j,ib) + wrkag(i) * www/real(kgs(ib))
                wrkb(j,ib)      =  wrkb(j,ib) + wrkbg(i) * www/real(kgs(ib))
                fsd(j)          =  fsd(j) + x * bs(i) * a1(i,2)
                fsr(j)          =  fsr (j) + refl(i,2,1) * a1(i,1) * a1(i,2)
                fsrc(j)         =  fsrc(j) + refl(i,1,1) * a1(i,1) * a1(i,2)
                csb(j)          =  csb(j) + (tran(i,1,lev) - &
                                   refl(i,1,lev)) * a1(i,2)
                !
                csd(j)          =  csd(j) + cumdtr(i,1,lev) * bs(i) * a1(i,2)
                csf(j)          =  csf(j) + tran(i,1,lev) * a1(i,2)
                flxu(i,1)       =  flxu(i,1) + refl(i,2,1) * a1(i,2)
                flxd(i,1)       =  flxd(i,1) + tran(i,2,1) * a1(i,2)
                !
                fsdb(j,ib)      =  fsdb(j,ib) + x * bs(i) * a1(i,2)
                fssb(j,ib)      =  fssb(j,ib) + tran(i,2,lev) * a1(i,2)
                csdb(j,ib)      =  csdb(j,ib) + cumdtr(i,1,lev) * bs(i) * a1(i,2)
                fsscb(j,ib)     =  fsscb(j,ib) + tran(i,1,lev) * a1(i,2)
              end do ! loop 350

              if (lrad_flux_profs) then
                do i = il1g, il2g
                  j = isun(i)
                  ! top of atmosphere
                  fscu(j,1) = fscu(j,1) + refl(i,1,1) * a1(i,1) * a1(i,2)
                  fscd(j,1) = fscd(j,1) + a1(i,2)
                  fsau(j,1) = fsau(j,1) + refl(i,2,1) * a1(i,1) * a1(i,2)
                  fsad(j,1) = fsad(j,1) + a1(i,2)
                  ! top of model
                  fscu(j,2) = fscu(j,2) + refl(i,1,1) * a1(i,2)
                  fscd(j,2) = fscd(j,2) + tran(i,1,1) * a1(i,2)
                end do ! i
              end if ! lrad_flux_profs
              !
              !----------------------------------------------------------------
              ! Heating rate calculation. For stability in calculation, each
              ! ig is done separately. heating rate in (k / sec)
              !----------------------------------------------------------------
              !
              do k = 1, lay
                kp1 = k + 1
                do i = il1g, il2g
                  j = isun(i)
                  flxu(i,kp1)       =  flxu(i,kp1) + refl(i,2,kp1) * a1(i,2)
                  flxd(i,kp1)       =  flxd(i,kp1) + tran(i,2,kp1) * a1(i,2)
                  !
                  ! * for non-mam applications, calculate heating rate in
                  ! * the usual manner.
                  !
                  if (.not. switch_mam) then
                    dfnet          = (tran(i,2,k) - tran(i,2,kp1) - &
                                     refl(i,2,k) + refl(i,2,kp1)) * &
                                     a1(i,2)
                    hrs(j,k)       = hrs(j,k) + hrcoef * max(dfnet,0.) / dpg(i,k)
                    dfnetc         = (tran(i,1,k) - tran(i,1,kp1) - &
                                     refl(i,1,k) + refl(i,1,kp1)) * &
                                     a1(i,2)
                    hrsc(j,k)      =  hrsc(j,k) + hrcoef * max(dfnetc,0.) / &
                                     dp(i,k)
                  end if
                  !
                end do ! loop 370
              end do ! loop 375

              if (lrad_flux_profs) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1g, il2g
                    j = isun(i)
                    fscu(j,kp1 + 1) = fscu(j,kp1 + 1) + refl(i,1,kp1) * a1(i,2)
                    fscd(j,kp1 + 1) = fscd(j,kp1 + 1) + tran(i,1,kp1) * a1(i,2)
                  end do ! i 
                end do ! k
              end if

              !
              do m = 1, ntile
                do i = il1g, il2g
                  j = isun(i)
                  if (itileg(i,m) > 0) then
                    x              = (1.0 - cldt(j)) * cumdtr(i,1,lev) + &
                                     cldt(j) * cumdtr(i,2,lev)
                    flxut(i,m,lev) = flxut(i,m,lev) + reflt(i,m,2,lev) &
                                     * a1(i,2)
                    flxdt(i,m,lev) = flxdt(i,m,lev) + trant(i,m,2,lev) * &
                                     a1(i,2)
                    fsdt(j,m)      = fsdt(j,m) + x * bs(i) * a1(i,2)
                    csbt(j,m)      = csbt(j,m) + (trant(i,m,1,lev) - &
                                     reflt(i,m,1,lev)) * a1(i,2)
                    csdt(j,m)      = csdt(j,m) + &
                                     cumdtr(i,1,lev) * bs(i) * a1(i,2)
                    csft(j,m)      = csft(j,m) + trant(i,m,1,lev) * a1(i,2)

                    fsdbt (j,m,ib) = fsdbt (j,m,ib) + x * bs(i) * a1(i,2)
                    fssbt (j,m,ib) = fssbt (j,m,ib) + trant(i,m,2,lev) * &
                                     a1(i,2)
                    csdbt (j,m,ib) = csdbt (j,m,ib) + &
                                     cumdtr(i,1,lev) * bs(i) * a1(i,2)
                    fsscbt(j,m,ib) = fsscbt(j,m,ib) + trant(i,m,1,lev) * &
                                     a1(i,2)
                  end if
                end do
              end do
              !
              !----------------------------------------------------------------
              ! FSAMOON is the energy absorbed between TOA and model top level.
              ! a1(i,4) is the adjustment for upward flux from model top level
              ! to TOA used for planetary albedo
              !----------------------------------------------------------------
              !
              if (ib == 1) then
                do i = il1g, il2g
                  j = isun(i)
                  x                 = (1.0 - a1(i,1)) * a1(i,2)
                  fsamoon(j)        =  fsamoon(j) + x * (1.0 + refl(i,2,1))
                  a1(i,4)           =  a1(i,4) - x * refl(i,2,1)
                end do ! loop 380
              end if
              !
              if (switch_mam) then
                !
                !--------------------------------------------------------------
                ! Separate the heating rate for each gas for mam project
                ! Because of the interaction between gases, the heating rate
                ! cannot be exactly separated. For the main k intervals, hrso3
                ! are obtained for each k of the visible band
                !
                ! o3(1), o2(1),  50000 - 42000 (cm-1)
                ! o3(2),         42000 - 37400
                ! o3(3),         37400 - 35700
                ! o3(4),         35700 - 34000
                ! o3(5),         34000 - 32185
                ! o3(6),         32185 - 30300
                ! o3(7),         30300 - 25000
                ! o3(8),         25000 - 20000
                ! o3(9),  o2(2), 20000 - 14500 -> H2O is set to 0 above 100 mb;
                ! h2o(1), o2(2),  8400 - 14500 -> below it, H2O and O3 are
                !                                 combined
                ! h2o(2), co2,    4200 - 8400
                ! h2o(3), co2,    8400 - 2500
                ! hrsco2 + hrlco2(1) (in longwave) are 4.3 um co2 band
                ! hrsch4         8400 - 2500  only consider that in gh
                !--------------------------------------------------------------
                !
                if (ib == 1) then
                  l = 10 - ig
                  do k = 1, lay
                    kp1 = k + 1
                    do i = il1g, il2g
                      j = isun(i)
                      dfnet           = (tran(i,2,k) - tran(i,2,kp1) - &
                                        refl(i,2,k) + refl(i,2,kp1)) * &
                                        a1(i,2)
                      hrso3(j,k,l)    =  hrcoef * max(dfnet,0.) / dpg(i,k)
                    end do
                  end do
                  !
                  if (ig == 1) then
                    !
                    !----------------------------------------------------------------------
                    !     separate the o2 heating out above 1 mb
                    !----------------------------------------------------------------------
                    !
                    do i = il1g, il2g
                      tau             = (0.511e-04 - 0.881e-05 * a1(i,3)) * &
                                        o2g(i,1) * a1g(1,12)
                      tran(i,2,1)     =  exp( - tau / rmug(i))
                    end do
                    !
                    do k = 1, lev1 + 1
                      kp1 = k + 1
                      do i = il1g, il2g
                        tau           = (0.511e-04 - 0.881e-05 * a1(i,3)) * &
                                        o2g(i,k) * dpg(i,k)
                        tran(i,2,kp1) =  tran(i,2,k) * exp( - tau / rmug(i))
                      end do
                    end do
                    !
                    do k = 1, lev1 + 1
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         = (tran(i,2,k) - tran(i,2,kp1)) * &
                                        a1(i,2)
                        x             =  hrcoef * max(dfnet,0.) / dpg(i,k)
                        hrso3(j,k,l)  =  hrso3(j,k,l) - x
                        hrso2(j,k,2)  =  x
                      end do
                    end do
                  end if
                  !
                else if (ib == 2) then
                  if (ig <= 2) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         = (tran(i,2,k) - tran(i,2,kp1) - &
                                        refl(i,2,k) + refl(i,2,kp1)) * &
                                        a1(i,2)
                        hrso2(j,k,2)  =  hrso2(j,k,2) + &
                                        hrcoef * max(dfnet,0.) / dpg(i,k)
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         = (tran(i,2,k) - tran(i,2,kp1) - &
                                        refl(i,2,k) + refl(i,2,kp1)) * &
                                        a1(i,2)
                        !
                        !-------------------------------------------------------------------
                        !     zero the h2o above 100 mb for non-lte consideration
                        !-------------------------------------------------------------------
                        !
                        if (pfull(j,k) > 100.0) then
                          hrsh2o(j,k,1) = hrsh2o(j,k,1) + &
                                          hrcoef * max(dfnet,0.) / dpg(i,k)
                        end if
                      end do
                    end do
                  end if
                  !
                else if (ib == 3) then
                  do k = 1, lay
                    kp1 = k + 1
                    do i = il1g, il2g
                      j = isun(i)
                      dfnet           = (tran(i,2,k) - tran(i,2,kp1) - &
                                        refl(i,2,k) + refl(i,2,kp1)) * &
                                        a1(i,2)
                      hrsh2o(j,k,2)   =  hrsh2o(j,k,2) + &
                                        hrcoef * max(dfnet,0.) / dpg(i,k)
                    end do
                  end do
                  !
                else if (ib == 4) then
                  do k = 1, lay
                    kp1 = k + 1
                    do i = il1g, il2g
                      j = isun(i)
                      dfnet           = (tran(i,2,k) - tran(i,2,kp1) - &
                                        refl(i,2,k) + refl(i,2,kp1)) * &
                                        a1(i,2)
                      hrsh2o(j,k,3)   =  hrsh2o(j,k,3) + &
                                        hrcoef * max(dfnet,0.) / dpg(i,k)
                    end do
                  end do
                end if
              end if
              !
            else if (gh) then ! perform integration over these ig points
              !
              !----------------------------------------------------------------------
              !     in accumulated space with interval close to 1, the extinction
              !     coefficients is extremely large, the calculation process can be
              !     simplified by ignoring scattering, reflection, cloud and aerosol.
              !----------------------------------------------------------------------
              !
              call sattenu6(a1, ib, ig, rmug, o3topg, co2g, ch4g, o2g, &
                            dp0g, a1g(1,12), dt, a1(1,5), inptg, gh,   &
                            il1g, il2g, ilg, lay)
              !
              call strandngh4(trant, itileg, &
                              gwgh, a1, taua, tauoma, taucsg, tauomc, &
                              cldg, rmug, dpg, o3g, qg, co2g, ch4g, o2g, ib, &
                              ig, inptg, omci, dt, lev1, gh, cut, &
                              il1g, il2g, ilg, lay, lev, ntile)
              !
              !----------------------------------------------------------------------
              ! compute the gridbox mean refl and tran using reflt, trant and the
              ! fraction covered by each tile.
              !----------------------------------------------------------------------
              !
              refl(il1:il2,1:2,1:lev) = 0.0
              tran(il1:il2,1:2,1:lev) = 0.0

              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    if (itileg(i,m) > 0) then
                      tran(i,1,k) = tran(i,1,k) + trant(i,m,1,k) * farelg(i,m)
                      tran(i,2,k) = tran(i,2,k) + trant(i,m,2,k) * farelg(i,m)
                    end if
                  end do ! i
                end do ! m
              end do ! k

              !
              !         * for the total sky fluxes weight the clear and cloudy sky
              !         * fluxes by the total vertically projected cloud fraction.
              !
              do k = 1, lev
                do i = il1g, il2g
                  if (cldtg(i) < 1.0) then
                    tran(i,2,k) = (1.0 - cldtg(i)) * tran(i,1,k) + &
                                  cldtg(i)  * tran(i,2,k)
                  end if
                end do ! i
              end do ! k
              !
              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    if (itileg(i,m) > 0) then
                      if (cldtg(i) < 1.0) then
                        trant(i,m,2,k) = (1.0 - cldtg(i)) * trant(i,m,1,k) &
                                         + cldtg(i) * trant(i,m,2,k)
                      end if
                    end if
                  end do ! i
                end do ! m
              end do ! k

              if (ib == 1) then
                x       =  svar(4 - ig)
                scale_x = 1.0 ! not needed for band 1
              else
                x       =  svar(8 + ib)
                scale_x = gwgh/band_gw(ib)
              end if
              rgw = (gwgh * fracs + scale_x * x) * www
              do i = il1, il2
                fso(i) = fso(i) + rgw * rmu(i)
              end do ! i
              !
              do i = il1g, il2g
                j = isun(i)
                a1(i,2)     =  rgw * rmu(j)
                csb(j)      =  csb(j) + tran(i,1,lev) * a1(i,2)
                !
                fsamoon(j)  =  fsamoon(j) + a1(i,2) * (1.0 - tran(i,2,1))
                flxd(i,1)   =  flxd(i,1) + a1(i,2) * tran(i,2,1)
                !
              end do ! loop 430

              if (lrad_flux_profs) then
                do i = il1g, il2g
                  j = isun(i)
                  ! top of atmosphere
                  fscd(j,1) = fscd(j,1) + a1(i,2)
                  fsad(j,1) = fsad(j,1) + a1(i,2)
                  ! top of model
                  fscd(j,2) = fscd(j,2) + tran(i,1,1) * a1(i,2)
                end do ! i
              end if

              do k = 1, lay
                kp1 = k + 1
                do i = il1g, il2g
                  j = isun(i)
                  flxd(i,kp1)       =  flxd(i,kp1) + a1(i,2) * tran(i,2,kp1)
                  !
                  ! * for non-mam applications, calculate heating rate in
                  ! * the usual manner.
                  !
                  if (.not. switch_mam) then
                    dfnet           =  tran(i,2,k) - tran(i,2,kp1)
                    hrs(j,k)        =  hrs(j,k) + hrcoef * a1(i,2) * &
                                        max(dfnet,0.) / dpg(i,k)
                    dfnetc          =  tran(i,1,k) - tran(i,1,kp1)
                    hrsc(j,k)       =  hrsc(j,k) + hrcoef * a1(i,2) * &
                                        max(dfnetc,0.) / dpg(i,k)
                  end if
                  !

                end do ! loop 440
              end do ! loop 445

              if (lrad_flux_profs) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1g, il2g
                    j = isun(i)
                    fscd(j,kp1 + 1) = fscd(j,kp1 + 1) + tran(i,1,kp1) * a1(i,2)
                  end do
                end do
              end if

              !
              do m = 1, ntile
                do i = il1g, il2g
                  j = isun(i)
                  if (itileg(i,m) > 0) then
                    flxdt(i,m,lev) =  flxdt(i,m,lev) + a1(i,2) * &
                                     trant(i,m,2,lev)
                    csbt(j,m)      =  csbt(j,m) + trant(i,m,1,lev) * a1(i,2)
                  end if
                end do ! i
              end do ! m
              if (switch_mam) then
                !
                !--------------------------------------------------------------
                ! calculations of heating rates for each separate gas
                !--------------------------------------------------------------
                !
                if (ib == 1) then
                  l = 4 - ig
                  do k = 1, lay
                    kp1 = k + 1
                    do i = il1g, il2g
                      j = isun(i)
                      dfnet           =  tran(i,2,k) - tran(i,2,kp1)
                      hrso3(j,k,l)    =  hrcoef * a1(i,2) * dfnet / dpg(i,k)
                    end do
                  end do
                  !
                  if (ig == 3) then
                    !
                    !----------------------------------------------------------
                    ! At ib = 1, ig = 3, O2 and O3 heating rate are combined,
                    ! following the calculation for O3 heating rate only.
                    ! Using (o3 + o2) - o3  to get the O2 heating can lead to
                    ! inaccuracies below 1 mb, because of the strong overlap of
                    ! the two gases
                    !----------------------------------------------------------
                    !
                    do i = il1g, il2g
                      tau             =  1.02 * (47069.96875 * o3topg(i) + &
                                        0.792006e-01 * o2g(i,1)) * a1g(i,12)
                      tran(i,2,1)     =  exp( - tau / rmug(i))
                    end do
                    !
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        tau           =  47069.96875 * o3g(i,k) * dpg(i,k) + &
                                        taua(i,k)
                        dtr1          =  exp( - (tau - tauoma(i,k)) / rmug(i))
                        !
                        if (cldg(i,k) < cut) then
                          tran(i,2,kp1) &
                            =  tran(i,2,k) * dtr1
                        else
                          absc        = (1.0 - cldg(i,k)) * dtr1 + cldg(i,k) * &
                                        exp( - (tau + taucsg(i,k) - &
                                        tauomc(i,k)) / rmug(i))
                          tran(i,2,kp1) &
                            =  tran(i,2,k) * absc
                        end if
                      end do
                    end do
                    !
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        x             =  hrcoef * a1(i,2) * dfnet / dpg(i,k)
                        hrso2(j,k,1)  =  hrso3(j,k,l) - x
                        hrso3(j,k,l)  =  x
                      end do
                    end do
                  end if
                  !
                else if (ib == 2) then
                  if (ig == 1) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        !
                        !----------------------------------------------------------------
                        !     zero the h2o above 100 mb for non-lte consideration
                        !----------------------------------------------------------------
                        !
                        if (pfull(j,k) > 100.) then
                          dfnet       =  tran(i,2,k) - tran(i,2,kp1)
                          hrsh2o(j,k,1) = hrsh2o(j,k,1) + hrcoef * a1(i,2) * &
                                          dfnet / dpg(i,k)
                        end if
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrso2(j,k,2)  =  hrso2(j,k,2) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  end if
                  !
                else if (ib == 3) then
                  if (ig <= 2) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsh2o(j,k,2) =  hrsh2o(j,k,2) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsco2(j,k)   =  hrsco2(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  end if
                  !
                else if (ib == 4) then
                  if (ig == 6 .or. ig == 8) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsh2o(j,k,3) =  hrsh2o(j,k,3) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  else if (ig == 4) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsch4(j,k)   =  hrsch4(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsco2(j,k)   =  hrsco2(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dpg(i,k)
                      end do
                    end do
                  end if
                end if
              end if

              !
            end if ! gh
            !
          end do ! loop 450
          !
          if (ib == 1 .and. igtmp <= 2) then
            do i = il1g, il2g
              par(isun(i))      =  par(isun(i)) + flxd(i,lev)
            end do ! loop 455
          end if
        end do ! loop 460
        !
        if (ib == 1) then
          do i = il1g, il2g
            fsv(isun(i))        =  flxd(i,lev)
          end do ! loop 470
        end if
        !
        if (ib == 1) then
          do m = 1, ntile
            do i = il1g, il2g
              j = isun(i)
              if (itileg(i,m) > 0) then
                fsvt(j,m) =  flxdt(i,m,lev)
              end if
            end do
          end do
        end if
      end do ! loop 480
      zero = 0.0
      do ib = 1, nbs
        do i = il1g, il2g
          j = isun(i)
          fsfb(j,ib) = max(fssb (j,ib) - fsdb(j,ib),zero)
          csfb(j,ib) = max(fsscb(j,ib) - csdb(j,ib),zero)
          if (fsfb(j,ib) < 0.0 .or. csfb(j,ib) < 0.0) then
            write(6, * ) j,ib,fsfb(j,ib),fssb(j,ib),fsdb(j,ib), &
                            csfb(j,ib),fsscb(j,ib),csdb(j,ib)
            call xit('raddriv10', - 10)
          end if
        end do ! i
        !
        do m = 1, ntile
          do i = il1g, il2g
            j = isun(i)
            if (itileg(i,m) > 0) then
              fsfbt(j,m,ib) = max(fssbt (j,m,ib) - fsdbt(j,m,ib),zero)
              csfbt(j,m,ib) = max(fsscbt(j,m,ib) - csdbt(j,m,ib),zero)
            end if
          end do ! i
        end do ! m
      end do ! ib
      !
      !----------------------------------------------------------------------
      !     gather back required field. for planetary albedo the incoming
      !     energy of 11.9096 * fracs is totally absorbed in longwave part
      !----------------------------------------------------------------------
      !
      do i = il1g, il2g
        j = isun(i)
        fsg(j)                  =  flxd(i,lev) - flxu(i,lev)
        fsi(j)                  =  flxd(i,lev) - fsv(j)
        fsf(j)                  =  flxd(i,lev) - fsd(j)
        !
        csf(j)                  =  csf(j) - csd(j)
      end do ! loop 490
      do m = 1, ntile
        do i = il1g, il2g
          j = isun(i)
          if (itileg(i,m) > 0) then
            fsgt(j,m)               =  flxdt(i,m,lev) - flxut(i,m,lev)
            fsit(j,m)               =  flxdt(i,m,lev) - fsvt(j,m)
            fsft(j,m)               =  flxdt(i,m,lev) - fsdt(j,m)
            csft(j,m)               =  csft(j,m) - csdt(j,m)
          end if
        end do
      end do ! loop 495
      !
      if (lrad_flux_profs) then
        do k = 1, lev
          do i = il1g, il2g
            j = isun(i)
            fsau(j,k + 1) = flxu(i,k)
            fsad(j,k + 1) = flxd(i,k)
          end do ! i
        end do ! k
      end if

      if (switch_mam) then
        !
        !----------------------------------------------------------------------
        !  add the heating rate for all gases together
        !----------------------------------------------------------------------
        !
        do k = 1, lay
          do i = il1g, il2g
            j = isun(i)
            hrs(j,k) =  hrsh2o(j,k,1) + hrsh2o(j,k,2) &
                       +  hrsh2o(j,k,3) &
                       +  hrso3 (j,k,1) + hrso3 (j,k,2) &
                       +  hrso3 (j,k,3) + hrso3 (j,k,4) &
                       +  hrso3 (j,k,5) + hrso3 (j,k,6) &
                       +  hrso3 (j,k,7) + hrso3 (j,k,8) &
                       +  hrso3 (j,k,9) &
                       +  hrsco2(j,k)   + hrsch4(j,k) &
                       +  hrso2(j,k,1)  + hrso2(j,k,2)

            hrsc(j,k) = hrs(j,k)
          end do
        end do
      end if ! switch_mam
    end if
  end if
  !     (lcsw)
  !
  !----------------------------------------------------------------------
  !     longwave: 9 band for cloud, aerosol, continuum, and planck.
  !     24+22 monochromatic calculations for gas and radiative transfer
  !
  !     flxu: all sky lw upward flux.
  !     flxd: all sky lw downward flux.
  !     fdl:  down lw flux received at the ground.
  !     fdlc: down clear-sky lw flux received at the ground.
  !     flg:  net  lw flux received at the ground.
  !     olr:    all-sky upward l/w flux at the top.
  !     olrc:   clear-sky upward l/w flux at the top.
  !     flamoon:absorbed all-sky lw flux in moon layer.
  !     clb:  net clear sky downward flux at the surface.
  !
  !     flxut: tiled all sky lw upward flux.
  !     flxtd: tiled all sky lw downward flux.
  !     fdlt:  tiled down lw flux received at the ground.
  !     fdlct: tiled down clear-sky lw flux received at the ground.
  !     flgt:  tiled net  lw flux received at the ground.
  !     clbt:  tiled net clear sky downward flux at the surface.
  !----------------------------------------------------------------------
  !
  if (lclw) then
    !
    !----------------------------------------------------------------------
    !     convert from specific humidity to mixing ratio (bounded) and
    !     bound temperature for planck calculation.
    !----------------------------------------------------------------------
    !
    do k = 1, lay
      kp1 = k + 1
      do i = il1, il2
        !
        !----------------------------------------------------------------------
        !     convert from specific humidity to mixing ratio.
        !----------------------------------------------------------------------
        !
        qmr                   =  q(i,k) / (1.0 - q(i,k))
        qg(i,k)               =  max (qmr, qmin)
        !
        hrl(i,k)              =  0.0
        hrlc(i,k)             =  0.0
        hrlh2o(i,k,1)         =  0.0
        hrlh2o(i,k,2)         =  0.0
        hrlh2o(i,k,3)         =  0.0
        hrlh2o(i,k,4)         =  0.0
        hrlh2o(i,k,5)         =  0.0
        hrlh2o(i,k,6)         =  0.0
        hrlh2o(i,k,7)         =  0.0
        hrlh2o(i,k,8)         =  0.0
        hrlh2o(i,k,9)         =  0.0
        hrlo3(i,k)            =  0.0
        hrlco2(i,k,1)         =  0.0
        hrlco2(i,k,2)         =  0.0
        hrlch4(i,k)           =  0.0
        hrln2o(i,k)           =  0.0

        dt(i,k)               =  t_clip(i,k) - 250.0
      end do ! loop 500
    end do ! loop 505
    !
    do i = il1, il2
      olr(i)                  =  0.0
      olrc(i)                 =  0.0
      toa_olr(i,:)            =  0.0
      flamoon(i)              =  0.0
      clb(i)                  =  0.0
      flg(i)                  =  0.0
      fdlc(i)                 =  0.0
      mtop(i)                 =  0
      isun(i)                 =  1
      a1(i,5)                 =  t_clip(i,1) - 250.0
    end do ! loop 510
    do k = 1, lev
      do i = il1, il2
        flxu(i,k)               =  0.0
        flxd(i,k)               =  0.0
      end do
    end do ! loop 520
    !
    do m = 1, ntile
      do i = il1, il2
        clbt (i,m)              =  0.0
        fdlct(i,m)              =  0.0
        flgt (i,m)              =  0.0
      end do
    end do ! loop 530
    !
    !     * re-initialize tiled work fields.
    !
    do k = 1, lev
      do m = 1, ntile
        do i = il1, il2
          flxut(i,m,k) = 0.
          flxdt(i,m,k) = 0.
        end do
      end do
    end do ! loop 550
    !
    !----------------------------------------------------------------------
    !     determination of the interpretation points in the ratio of co2
    !     to water vapor for tlinehc. reuse the space of pg for dir
    !     and reuse tauomc as a work array
    !----------------------------------------------------------------------
    !
    call preintr3 (inpr, pg, qg, co2, tauomc, il1, il2, ilg, lay)
    !
    icolumn = 1

    do ib = 1, nbl
      !
      !----------------------------------------------------------------------
      !     using c1 space for slwf which is the input solar energy in the
      !     infrared region. total 11.9096 w / m2 from standard
      !     calculation
      !     scaling cloud optical properties for ir scattering calculation
      !----------------------------------------------------------------------
      !
      do i = il1, il2
        if (rmu(i) > 0.0) then
          c1(i)               =  rmu(i) * sfinptl(ib)
        else
          c1(i)               =  0.0
        end if
      end do ! loop 605
      !
      !       * calculate aerosol optical depth including explosive volcanoes.
      !
      do k = 1, lay
        do i = il1, il2
          taua(i,k)           =  absa(i,k,ib) * dp(i,k) + vsabs(i,k,ib)
        end do
      end do
      !
      if (nstrm == 0) then
         call planck3(bf, bst, urbf, bf0, urbf0, dbf, tf_clip, gttl, &
                      ib, itile, il1, il2, ilg, lay, lev, ntile)
      else if (nstrm == 4 .or. nstrm == 2) then
         call planck4st(bf, bf0, bst, urbf4, urbf, urbf0, dbf, tf_clip, gttl, &
                        ib, itile, il1, il2, ilg, lay, lev, ntile)
      end if

      if (l_zero_lwsrc) then ! zero the thermal source
          bf      = 0.0
          bst     = 0.0
          urbf    = 0.0
          urbf4   = 0.0
          bf0     = 0.0
          urbf0   = 0.0
      end if ! llwsrc

      do igtmp = 1, kgl(ib) + kglgh(ib)

        if (igtmp <= kgl(ib)) then
          gh  = .false.
          ig  = igtmp
          igh = 1
        else
          gh  = .true.
          ig  = igtmp - kgl(ib)
          igh = 2
        end if

        www = 1.0/real(nsample_lw(ib,ig,igh))

        do isample = 1, nsample_lw(ib,ig,igh)

          !
          !          * randomly select a subcolumn upon which to perform
          !          * radiative transfer for this timestep and integration point.
          !
          call kissvec(iseedrow, ran_num, il1, il2, ilg)

          do i = il1, il2
            ind1 = floor(ran_num(i) * real(ncldy(i))) + 1
            if (ind1 > ncldy(i)) ind1 = ncldy(i)
            if (ind1 < 1)        ind1 = 1
            ran_index(i) = ind1
            if (lradforce) then ! radiative forcing on
              if (iactive_rt == 1) then ! interactive computation
                colnum_lw(i,icolumn) = ind1
              else           ! diagnostic computation
                ran_index(i) = colnum_lw(i,icolumn)
              end if
            end if

          end do            ! i
          icolumn = icolumn + 1


          do i = il1, il2
            ind1 = ran_index(i)
            do k = 1, lay
              wclw(i,k) = clw_sub(i,k,ind1) * dz(i,k)
              wcli(i,k) = cic_sub(i,k,ind1) * dz(i,k)
              rel(i,k) = rel_sub(i,k,ind1)
              rei(i,k) = rei_sub(i,k,ind1)
              if (wclw(i,k) > cldwatmin .or. wcli(i,k) > cldwatmin) then
                cf_mcica(i,k) = 1.0
              else
                cf_mcica(i,k) = 0.0
              end if
            end do        ! k
          end do           ! i
          if (nstrm > 0) rel = min(max(rel, 1.0), 20.0)

          !----------------------------------------------------------------------
          ! compute nct for the selected subcolumns.
          !----------------------------------------------------------------------
          do i = il1, il2
            nct(i)       = lev
            tmp_count(i) = 0
          end do

          do k = 1, lay
            do i = il1, il2
              if (cf_mcica(i,k) > cut) then
                tmp_count(i) = tmp_count(i) + 1
              end if
              if (tmp_count(i) == 1) then
                nct(i) = k
                tmp_count(i) = tmp_count(i) + 1
              end if
            end do
          end do
          !
          !          * compute the longwave cloud properties for this
          !          * wavelength band.
          !
          if (nstrm == 0) then
             call lw_cld_props3(tauci, omci, gci, f2,             & ! output
                                cf_mcica, wclw, wcli, rel, rei,   & ! input
                                cut, il1, il2, ilg, lay, ib) ! control
          else
             call lw_cld_props_4str(tauci, omci, gci, psi, f2,  & ! output
                                cf_mcica, wclw, wcli, rel, rei, & ! input
                                cut, il1, il2, ilg, lay, ib, nstrm) ! control
          end if
          !
          if (.not. gh) then      ! perform integration over these ig values
            !
            call gasoptl7(taug, gw, dp, ib, ig, o3, qg, co2, ch4, an2o, &
                          f11, f12, f113, f114, inpr, inptm, mcont, pg, &
                          dip, dt, lev1, gh, il1, il2, ilg, lay)
            !
            if (nstrm == 2 .or. nstrm == 0) then
               call lwtran_mcica2(reflt, trant, &
                               c1, tauci, omci, gci, f2, taua, &
                               taug, bf, bst, urbf, dbf, em0tl, &
                               cf_mcica, nct, lev1, cut, itile, &
                               il1, il2, ilg, lay, lev, ntile)
            else if (nstrm == 4) then
               call lwtran4st(reflt, trant, c1, tauci, omci, psi, f2, taua, taug, &
                              bf, bst, urbf4, dbf, em0tl, cf_mcica, &
                              nct, cut, itile, il1, il2, ilg, lay, lev, ntile)
            end if

            !
            !----------------------------------------------------------------------
            ! compute the gridbox mean refl and tran using reflt, trant and the
            ! fraction covered by each tile.
            !----------------------------------------------------------------------
            !
            refl(il1:il2,1:2,1:lev) = 0.0
            tran(il1:il2,1:2,1:lev) = 0.0
            do k = 1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    tran(i,1,k) = tran(i,1,k) + trant(i,m,1,k) * farel(i,m)
                    tran(i,2,k) = tran(i,2,k) + trant(i,m,2,k) * farel(i,m)
                    refl(i,1,k) = refl(i,1,k) + reflt(i,m,1,k) * farel(i,m)
                    refl(i,2,k) = refl(i,2,k) + reflt(i,m,2,k) * farel(i,m)
                  end if
                end do ! i
              end do ! m
            end do ! k

            !
            !          * for the total sky fluxes weight the clear and cloudy sky
            !          * fluxes by the total vertically projected cloud fraction.
            !
            do k = lev1,lev
              do i = il1,il2
                if (cldt(i) < 1.0) then
                  refl(i,2,k) = (1.0 - cldt(i)) * refl(i,1,k) + &
                                cldt(i)  * refl(i,2,k)
                  tran(i,2,k) = (1.0 - cldt(i)) * tran(i,1,k) + &
                                cldt(i)  * tran(i,2,k)
                end if
              end do ! i
            end do ! k
            !
            do k = lev1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    if (cldt(i) < 1.0) then
                      reflt(i,m,2,k) = (1.0 - cldt(i)) * reflt(i,m,1,k) + &
                                       cldt(i)  * reflt(i,m,2,k)
                      trant(i,m,2,k) = (1.0 - cldt(i)) * trant(i,m,1,k) + &
                                       cldt(i)  * trant(i,m,2,k)
                    end if
                  end if
                end do ! i
              end do ! m
            end do ! k

            pgw = pi * gw * www

            do k = lev1, lay
              kp1 = k + 1
              do i = il1, il2
                flxu(i,k)         =  flxu(i,k) + refl(i,2,k) * pgw
                flxd(i,k)         =  flxd(i,k) + tran(i,2,k) * pgw
                !
                ! * for non-mam applications, calculate heating rate in
                ! * the usual manner.
                !
                if (.not. switch_mam) then
                  dfnet             =  tran(i,2,k) - tran(i,2,kp1) - &
                                      refl(i,2,k) + refl(i,2,kp1)
                  hrl(i,k)          =  hrl(i,k) + &
                                      hrcoef * dfnet / dp(i,k) * pgw

                  dfnetc            =  tran(i,1,k) - tran(i,1,kp1) - &
                                      refl(i,1,k) + refl(i,1,kp1)
                  hrlc(i,k)         =  hrlc(i,k) + &
                                      hrcoef * dfnetc / dp(i,k) * pgw

                end if
                !
              end do ! loop 600
            end do ! loop 650

            if (lrad_flux_profs) then
              do k = lev1, lay
                kp1 = k + 1
                do i = il1, il2
                  flcu(i,kp1) = flcu(i,kp1) + refl(i,1,k) * pgw
                  flcd(i,kp1) = flcd(i,kp1) + tran(i,1,k) * pgw
                end do
              end do
            end if

            !
            do i = il1, il2
              flxu(i,lev)         =  flxu(i,lev) + refl(i,2,lev) * pgw
              flxd(i,lev)         =  flxd(i,lev) + tran(i,2,lev) * pgw
              !
              olrc(i)             =  olrc(i) + (refl(i,1,lev1)) * pgw
              olr(i)              =  olr(i)  + (refl(i,2,lev1)) * pgw
              flg(i)              =  flg(i) - &
                                    (refl(i,2,lev) - tran(i,2,lev)) * pgw
              fdlc(i)             =  fdlc(i) + tran(i,1,lev) * pgw
              clb(i)              =  clb(i) - &
                                    (refl(i,1,lev) - tran(i,1,lev)) * pgw
              !
            end do ! loop 660
            
            if (lrad_flux_profs) then
              do i = il1, il2
                flcu(i,lev + 1) = flcu(i,lev + 1) + refl(i,1,lev) * pgw
                flcd(i,lev + 1) = flcd(i,lev + 1) + tran(i,1,lev) * pgw
              end do
            end if

            do m = 1, ntile
              do i = il1, il2
                if (itile(i,m) > 0) then
                  flxut(i,m,lev)      = flxut(i,m,lev) &
                                        + reflt(i,m,2,lev) * pgw
                  flxdt(i,m,lev)      = flxdt(i,m,lev) &
                                        + trant(i,m,2,lev) * pgw
                  flgt (i,m)          = flgt(i,m) - &
                                        (reflt(i,m,2,lev) - trant(i,m,2,lev)) &
                                        * pgw
                  fdlct(i,m)          = fdlct(i,m) + trant(i,m,1,lev) &
                                        * pgw
                  clbt (i,m)          =  clbt(i,m) - &
                                        (reflt(i,m,1,lev) - trant(i,m,1,lev)) &
                                        * pgw
                end if
              end do
            end do ! loop 665
            !
            if (lev1 > 1) then

              do k = lev1 - 1, 1, - 1
                kp1 =  k + 1
                do i = il1, il2
                  flxu(i,k)       =  flxu(i,k) + refl(i,2,lev1) * pgw
                  flxd(i,k)       =  flxd(i,k) + c1(i) * pgw
                end do ! loop 670
              end do ! loop 680

              if (lrad_flux_profs) then
                do k = lev1 - 1, 1, - 1
                  kp1 =  k + 1
                  do i = il1, il2
                    flcu(i,kp1) = flcu(i,kp1) + refl(i,1,lev1) * pgw
                    flcd(i,kp1) = flcd(i,kp1) + c1(i) * pgw
                  end do
                end do
              end if ! lrad_flux_profs

            end if ! lev1 > 1

            if (lrad_flux_profs) then
              do i = il1, il2
                ! top of atmosphere
                flcu(i,1) = flcu(i,1) + refl(i,1,lev1) * pgw
                flcd(i,1) = flcd(i,1) + c1(i) * pgw
                flau(i,1) = flau(i,1) + refl(i,2,lev1) * pgw
                flad(i,1) = flad(i,1) + c1(i) * pgw
              end do ! i
            end if

            if (switch_mam) then
              !
              !----------------------------------------------------------------
              ! Separate the cooling rate for each gas when runnign in MAM mode.
              ! Because of the interaction between gases, the heating rate
              ! cannot be exactly separated. For the main k intervals, hrso3
              ! are obtained for each k of the visible band
              !
              ! h2o(1), co2(1),    2500 - 2200 (cm-1) n2o is combined with co2
              ! h2o(2),            2200 - 1900      n2o is combined with h2o(2)
              ! h2o(3),            1900 - 1400
              ! h2o(4), ch4, n2o,  1100 - 1400
              ! h2o(5), o3         980  - 1100
              ! h2o(6), co2(2),    800  - 980
              ! h2o(7), co2(2),    540  - 800
              ! h2o(8),            340  - 540
              ! h2o(9),            0    - 340
              !----------------------------------------------------------------
              !
              if (ib /= 5 .and. ib /= 6) then
                do k = lev1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet           =  tran(i,2,k) - tran(i,2,kp1) - &
                                      refl(i,2,k) + refl(i,2,kp1)
                    hrlh2o(i,k,ib)  =  hrlh2o(i,k,ib) + &
                                      hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
                !
              else if (ib == 5) then
                do k = lev1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet           =  tran(i,2,k) - tran(i,2,kp1) - &
                                      refl(i,2,k) + refl(i,2,kp1)
                    hrlo3(i,k)      =  hrlo3(i,k) + &
                                      hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
                !
              else if (ib == 6) then
                if (ig == 1) then
                  do k = lev1, lay
                    kp1 = k + 1
                    do i = il1, il2
                      dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                      refl(i,2,k) + refl(i,2,kp1)
                      hrlco2(i,k,2) =  hrcoef * dfnet / dp(i,k) * pgw
                    end do
                  end do
                else
                  do k = lev1, lay
                    kp1 = k + 1
                    do i = il1, il2
                      dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                      refl(i,2,k) + refl(i,2,kp1)
                      hrlh2o(i,k,6) =  hrlh2o(i,k,6) + &
                                      hrcoef * dfnet / dp(i,k) * pgw
                    end do
                  end do
                end if
              end if
            end if

            !
          else if (gh .and. ib /= 6) then ! perform integration over these ig points
            !
            call gasoptlgh6(taug, gwgh, dp, ib, ig, o3, qg, co2, ch4, &
                            an2o, inpt, mcont, pg, dip, dt, lev1, gh, &
                            il1, il2, ilg, lay)
            !
            !----------------------------------------------------------------------
            !     consider the attenuation for the downward flux above the model
            !     top level. this is important to get the correct cooling rate. if
            !     the model top level pressure is lower than 0.01. this is not
            !     necessary
            !----------------------------------------------------------------------
            !
            call lattenu6(a1, ib, ig, o3top, qg, co2, dp, a1(1,12), &
                          dt, a1(1,5), inpt, il1, il2, ilg, lay)
            !
            do i = il1, il2
              tran0             =  exp( - a1(i,1))
              !
              if (pfull(i,1) > 0.001) then
                x               =  max(a1(i,1), 1.e-10)
                ubeta0          =  1.6487213 * urbf0(i) / x
                epsd0           =  ubeta0 + 1.0
                if (abs(epsd0) > 0.001) then
                  c2(i)         =  c1(i) * tran0 + (bf(i,1) - bf0(i) * &
                                  tran0) / epsd0
                else
                  c2(i)         =  c1(i) * tran0 + x * bf0(i) * tran0
                end if
              else
                c2(i)           =  c1(i) * tran0
              end if
            end do ! loop 710
            !
            if (nstrm == 2 .or. nstrm == 0) then
               call lwtragh4(reflt, trant, c2, tauci, omci, taua, taug, &
                          bf, urbf, cf_mcica, em0tl, bst, itile, cut, &
                          il1, il2, ilg, lay, lev, ntile)
            else if (nstrm == 4) then
               call lwtragh4st(reflt, trant, c2, tauci, omci, taua, taug, &
                               bf, urbf4, cf_mcica, em0tl, bst, itile, cut, &
                               il1, il2, ilg, lay, lev, ntile)
            endif
            !
            !----------------------------------------------------------------------
            ! compute the gridbox mean refl and tran using reflt, trant and the
            ! fraction covered by each tile.
            !----------------------------------------------------------------------
            !
            refl(il1:il2,1:2,1:lev) = 0.0
            tran(il1:il2,1:2,1:lev) = 0.0

            do k = 1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    tran(i,1,k) = tran(i,1,k) + trant(i,m,1,k) * farel(i,m)
                    tran(i,2,k) = tran(i,2,k) + trant(i,m,2,k) * farel(i,m)
                    refl(i,1,k) = refl(i,1,k) + reflt(i,m,1,k) * farel(i,m)
                    refl(i,2,k) = refl(i,2,k) + reflt(i,m,2,k) * farel(i,m)
                  end if
                end do ! i
              end do ! m
            end do ! k

            !
            !          * for the total sky fluxes weight the clear and cloudy sky
            !          * fluxes by the total vertically projected cloud fraction.
            !
            do k = 1, lev
              do i = il1,il2
                if (cldt(i) < 1.0) then
                  refl(i,2,k) = (1.0 - cldt(i)) * refl(i,1,k) &
                                + cldt(i)  * refl(i,2,k)
                  tran(i,2,k) = (1.0 - cldt(i)) * tran(i,1,k) &
                                + cldt(i)  * tran(i,2,k)
                end if
              end do ! i
            end do ! k
            !
            do k = 1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    if (cldt(i) < 1.0) then
                      reflt(i,m,2,k) = (1.0 - cldt(i)) * reflt(i,m,1,k) + &
                                       cldt(i)  * reflt(i,m,2,k)
                      trant(i,m,2,k) = (1.0 - cldt(i)) * trant(i,m,1,k) + &
                                       cldt(i)  * trant(i,m,2,k)
                    end if
                  end if
                end do ! i
              end do ! m
            end do ! k

            pgw = pi * gwgh * www
            !
            do k = 1, lay
              kp1 = k + 1
              do i = il1, il2
                flxu(i,k)     =  flxu(i,k) + refl(i,2,k) * pgw
                flxd(i,k)     =  flxd(i,k) + tran(i,2,k) * pgw                
                !
                ! * for non-mam applications, calculate heating rate in
                ! * the usual manner.
                !
                if (.not. switch_mam) then
                  dfnet       =  tran(i,2,k) - tran(i,2,kp1) - &
                                 refl(i,2,k) + refl(i,2,kp1)
                  hrl(i,k)    =  hrl(i,k) + hrcoef * dfnet / dp(i,k) * pgw

                  dfnetc      =  tran(i,1,k) - tran(i,1,kp1) - &
                                 refl(i,1,k) + refl(i,1,kp1)
                  hrlc(i,k)   =  hrlc(i,k) + hrcoef * dfnetc / dp(i,k) * pgw
                end if
                !

              end do ! loop 730
            end do ! loop 740

            if (lrad_flux_profs) then
              do k = 1, lay
                kp1 = k + 1
                do i = il1, il2
                  flcu(i,kp1) = flcu(i,kp1) + refl(i,1,k) * pgw
                  flcd(i,kp1) = flcd(i,kp1) + tran(i,1,k) * pgw
                end do
              end do
            end if

            !
            !----------------------------------------------------------------------
            ! compute the toa olr accounting for the presence of a "moon layer"
            ! with some assumed properties.  this must be consistent with what was
            ! used for the downward flux between the toa and top of model.
            !----------------------------------------------------------------------
            !

            do i = il1, il2
              tran0             =  exp( - a1(i,1))
              !
              if (pfull(i,1) > 0.001) then
                x               =  max(a1(i,1), 1.e-10)
                ubeta0          =  1.6487213 * urbf0(i) / x
                epsd0           =  ubeta0 - 1.0
                if (abs(epsd0) > 0.001) then
                  toa_olr(i,1)  =  refl(i,1,1) * tran0 &
                                  + (bf(i,1) * tran0 - bf0(i))/epsd0
                  toa_olr(i,2)  =  refl(i,2,1) * tran0 &
                                  + (bf(i,1) * tran0 - bf0(i))/epsd0
                else
                  toa_olr(i,1)  =  refl(i,1,1) * tran0 &
                                  +  x * bf(i,1) * tran0
                  toa_olr(i,2)  =  refl(i,2,1) * tran0 &
                                  +  x * bf(i,1) * tran0
                end if
              else
                toa_olr(i,1)    =  refl(i,1,1) * tran0
                toa_olr(i,2)    =  refl(i,2,1) * tran0
              end if

              if (cldt(i) < 1.0) then
                toa_olr(i,2) = (1.0 - cldt(i)) * toa_olr(i,1) &
                               + cldt(i) * toa_olr(i,2)
              end if
            end do ! loop 720

            do i = il1, il2
              flxu(i,lev)       =  flxu(i,lev) + refl(i,2,lev) * pgw
              flxd(i,lev)       =  flxd(i,lev) + tran(i,2,lev) * pgw

              olrc(i)           =  olrc(i) + toa_olr(i,1) * pgw
              olr(i)            =  olr(i)  + toa_olr(i,2) * pgw
              flg(i)            =  flg(i) - &
                                  (refl(i,2,lev) - tran(i,2,lev)) * pgw
              fdlc(i)           =  fdlc(i) + tran(i,1,lev) * pgw
              flamoon(i)        =  flamoon(i) + ( (c1(i) - toa_olr(i,2)) - &
                                  (c2(i) - refl(i,2,1))) * pgw

              clb(i)            =  clb(i) - &
                                  (refl(i,1,lev) - tran(i,1,lev)) * pgw
              !
            end do ! loop 750

            if (lrad_flux_profs) then
              do i = il1, il2
                flcu(i,lev + 1) = flcu(i,lev + 1) + refl(i,1,lev) * pgw
                flcd(i,lev + 1) = flcd(i,lev + 1) + tran(i,1,lev) * pgw
                flcu(i,1) = flcu(i,1) + toa_olr(i,1) * pgw
                flau(i,1) = flau(i,1) + toa_olr(i,2) * pgw
              end do
            end if

            do m = 1, ntile
              do i = il1, il2
                if (itile(i,m) > 0) then
                  flxut(i,m,lev) = flxut(i,m,lev) + reflt(i,m,2,lev) * pgw
                  flxdt(i,m,lev) = flxdt(i,m,lev) + trant(i,m,2,lev) * pgw
                  flgt(i,m)      = flgt(i,m) &
                                   - (reflt(i,m,2,lev) - trant(i,m,2,lev)) &
                                   * pgw
                  fdlct(i,m)     = fdlct(i,m) + trant(i,m,1,lev) * pgw
                  clbt(i,m)      = clbt(i,m) &
                                   - (reflt(i,m,1,lev) - trant(i,m,1,lev)) &
                                   * pgw
                end if
              end do
            end do ! loop 760
            if (switch_mam) then
              !
              !----------------------------------------------------------------
              ! Calculation of cooling rates for separate gases
              !----------------------------------------------------------------
              !
              if (ib == 2 .or. ib == 3 .or. &
                  (ib == 4 .and. ig == 1) .or. &
                  (ib == 5 .and. ig == 2) .or. ib >= 8) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrlh2o(i,k,ib) =  hrlh2o(i,k,ib) + &
                                     hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
              !
              if (ib == 5 .and. ig /= 2) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrlo3(i,k)    =  hrlo3(i,k) + &
                                    hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
              !
              if (ib == 1) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrlco2(i,k,1) =  hrlco2(i,k,1) + &
                                    hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
              !
              if (ib == 7) then
                !
                !----------------------------------------------------------------------
                !     15 um band co2 and h2o are strongly overlapped. it is difficult
                !     to separate the cooling of them in the lower atmosphere, we put
                !     most cooling rate in h2o(7) below 100 mb (for all main k values),
                !     and assume all cooling in the upper part are from co2 (for all
                !     minor k values).
                !----------------------------------------------------------------------
                !
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrlco2(i,k,2) =  hrlco2(i,k,2) + &
                                    hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
              !
              if (ib == 4 .and. ig >= 3) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrlch4(i,k)   =  hrlch4(i,k) + &
                                    hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
              if (ib == 4 .and. ig == 2) then
                do k = 1, lay
                  kp1 = k + 1
                  do i = il1, il2
                    dfnet         =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                    hrln2o(i,k)   =  hrcoef * dfnet / dp(i,k) * pgw
                  end do
                end do
              end if
            end if

          end if
        end do ! loop 850
      end do ! loop 875
    end do ! loop 900
    !
    do i = il1, il2
      fdl(i)                  =  flxd(i,lev)
    end do ! loop 950
    !
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          fdlt(i,m) = flxdt(i,m,lev)
        end if
      end do
    end do ! loop 975

    if (switch_mam) then
      !
      !------------------------------------------------------------------
      ! add the cooling rate for each gas together
      !------------------------------------------------------------------
      !
      do k = 1, lay
        do i = il1, il2
          hrl(i,k) =  hrlh2o(i,k,1) + hrlh2o(i,k,2) &
                     + hrlh2o(i,k,3) + hrlh2o(i,k,4) &
                     + hrlh2o(i,k,5) + hrlh2o(i,k,6) &
                     + hrlh2o(i,k,7) + hrlh2o(i,k,8) &
                     + hrlh2o(i,k,9) &
                     + hrlo3(i,k) &
                     + hrlco2(i,k,1) + hrlco2(i,k,2) &
                     + hrlch4(i,k) + hrln2o(i,k)
        end do
      end do
    end if ! switch_mam
    !
    if (lrad_flux_profs) then
      do k = 1, lev
        kp1 = k + 1
        do i = il1, il2
          flau(i,kp1) = flxu(i,k)
          flad(i,kp1) = flxd(i,k)
        end do ! i
      end do ! k
    end if
    !
  end if
  !     (lclw)
  !
  return
end subroutine raddriv10
!> \file
!> radiation driver, we used CKD method for gaseous transimision.
!! For solar radiation, there are two parts: swtran calculates the
!! ckd sectors with lower values of extinction coefficients but
!! contains main radiation energy, swtragh calculates the the sectors
!! with higher values of extinction coefficients, in this part
!! because the optical depth is very large the scattering becaomes
!! very weak, the radiative transfer can be much simlified. The same
!! is longwave. This method saves a lot of computing time.
!!\n
!!\n
!! The McICA is used to deal with cloud overlap and and internal
!! inhomogenity
!! There are two schemes for aerosol radiative treatment, bulk and
!! PLA, in bulk scheme the aerosol size is considered for only two
!! modes, in PLA the spectral size distribution is considered. Five
!! types of aerosols of so4, bc, oc, sea salt and dust are included,
!! for PLA the internal mixing of so4, bc and oc is used.
!! For solar and longwave radiation there is a moon layer to deal
!! with the space from toa to teh top level of the cloud.
