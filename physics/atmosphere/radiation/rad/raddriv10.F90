!> \file
!>\brief Driver to call radiative transfer routines (solar, thermal, LTE and non-LTE)
!!
!! @author Jiangnan Li
!
subroutine raddriv10(hrs, hrl, hrsc, hrlc, &
                     hrsh2o, hrso3, hrsco2, hrso2, hrsch4, &
                     hrlh2o, hrlo3, hrlco2, hrlch4, hrln2o, &
                     fsau,fsad,flau,flad, &
                     fscu,fscd,flcu,flcd, &
                     fsg, fsd, fsf, fsv, fsi, fdl, &
                     flg, fdlc, csb, clb, fsr, fsrc, olr, olrc, &
                     par, csd, csf, fslo, fsamoon, flamoon, fso, &
                     fsdb, fsfb, csdb, csfb, fssb, fsscb, &
                     wrka, wrkb, &
                     fsgt, fsdt, fsft, fsvt, fsit, &
                     fdlt, flgt, fdlct, csbt, clbt, &
                     part, csdt, csft, &
                     fsdbt, fsfbt, csdbt, csfbt, fssbt, fsscbt, &
                     tbnd, exta055, &
                     shtj, tfull, shj, dshj, dz, t, o3, q, &
                     co2, ch4, an2o, f11, f12, f113, f114, &
                     cld, rh, anu, eta, aerin, idimr, ipam, &
                     exb1,exb2,exb3,exb4,exb5,exbt, &
                     odb1,odb2,odb3,odb4,odb5,odbt,odbv, &
                     ofb1,ofb2,ofb3,ofb4,ofb5,ofbt, &
                     abb1,abb2,abb3,abb4,abb5,abbt, &
                     exs1,exs2,exs3,exs4,exs5,exst, &
                     ods1,ods2,ods3,ods4,ods5,odst,odsv, &
                     ofs1,ofs2,ofs3,ofs4,ofs5,ofst, &
                     abs1,abs2,abs3,abs4,abs5,abst, &
                     isvaod,imam, &
                     salb, csal, pressg, gt, o3top, rmu, solv, &
                     iexplvol, ivtau, vtau, trop, &
                     sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa, &
                     em0, cldt, radj, wcdw, &
                     rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                     salbt, csalt, em0t, gtt, faret, &
                     colnum_sw, colnum_lw, max_sam, iseedrow, &
                     lcsw, lclw, il1, il2, ilg, lay, lev, nxloc, &
                     ntile, solar_c, cldwatmin, ivers, jlat, kount, &
                     mcica, iradforce, irad_flux_profs, iactive_rt, &
                     itilerad, lrefract, l_zero_lwsrc )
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
  implicit none
  real :: absc
  real :: am3loads
  real :: aodrmn
  real :: aodrmx
  real, dimension(4) :: band_gw
  real, intent(in) :: cldwatmin  !< Minimum threshold for cloud water content \f$[kg/kg]\f$
  real :: cosd
  real :: cut
  real :: dfnet
  real :: dfnetc
  real :: dsloads
  real :: dtr1
  real :: epsd0
  real :: fr3
  real :: fracs
  real :: gw
  real :: gwgh
  real :: hrcoef
  integer :: i
  integer, intent(in) :: iactive_rt
  integer :: ib
  integer, intent(in) :: idimr
  integer, intent(in) :: iexplvol  !< Switch for stratospheric aerosols (0 = don't use, 1 = use) \f$[unitless]\f$
  integer :: ig
  integer :: igh
  integer :: igtmp
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer :: il1g
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: il2g
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: imam
  integer :: ind1
  integer, intent(in) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  integer, intent(in) :: iradforce
  integer, intent(in) :: irad_flux_profs
  integer :: isample
  integer, intent(in) :: isvaod  !< Switch to save extra aerosol diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$
  integer, intent(in) :: itilerad
  integer, intent(in) :: ivers
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer :: j
  integer, intent(in) :: jlat
  integer :: jyes
  integer :: k
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer :: kp1
  integer :: l
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer :: lengath
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer :: lev1
  integer :: m
  integer :: maxc
  integer :: maxng
  integer, intent(in) :: max_sam
  integer, intent(in) :: mcica  !< Switch to use McICA or determinstic radiative transfer (0=deterministic, 1=McICA) \f$[unitless]\f$
  integer :: mcont
  integer :: nbl
  integer :: nbs
  integer, intent(in) :: ntile  !< Number of surface tiles in an atmospheric column \f$[unitless]\f$
  integer, intent(in) :: nxloc  !< Number of cloud subcolumns in an atmospheric column \f$[unitless]\f$
  real :: pfullp
  real :: pgw
  real :: pi
  real :: qmin
  real :: qmr
  real :: rgw
  real :: rrsq
  real :: rsolarc
  real :: scale_solar
  real :: scale_x
  real :: sind
  real :: solarc
  real, intent(in) :: solar_c
  real :: specirr
  real :: ssloads
  real :: tau
  real :: tran0
  real :: tropcrit
  real :: ubeta0
  real :: uu3
  real :: www
  real :: x
  real :: x1
  real :: x2
  real :: x3
  real :: x55
  real :: x86
  real :: zero
  !
  parameter (nbs = 4, nbl = 9, maxng = 10)
  real, parameter :: m2km = 0.001
  real, parameter :: min_temp = 120.0 ! minimum temperature in kelvins
  real, parameter :: max_temp = 400.0 ! maximum temperature in kelvins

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
  real, intent(inout), dimension(ilg,lay)   :: exta055!< Aerosol extinction optical thickness \f$[1]\f$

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
  real, intent(inout), dimension(ilg,ntile) :: part !< Photosynthetically active radiation at the surface (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: fsdbt !< Direct downward solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: fsfbt !< Diffuse downward all sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: csdbt !< Direct downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: csfbt !< Diffuse downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: fssbt !< Downward all sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,nbs) :: fsscbt !< Downward clear sky solar flux at surface for each wavelength band (tiled) \f$[W/m^2]\f$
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
  real  ,  dimension(ilg,ntile,nbs)     :: salbtl
  real  ,  dimension(ilg,ntile,nbs)     :: csaltl
  integer, dimension(ilg,ntile)         :: itile
  integer, dimension(ilg,ntile)         :: itileg
  !
  !     * input arrays.
  !
  real, intent(in), dimension(ilg,lev)       :: shtj   !< Eta-level for top of thermodynamic layer, 
                                                       !! plus eta-level for surface (base of lowest layer) \f$[1]\f$
  real, intent(in), dimension(ilg,lev)       :: tfull !< Temperature at a layer upper level \f$[K]\f$
  real, intent(in), dimension(ilg,lay)       :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[1]\f$
  real, intent(in), dimension(ilg,lay)       :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[1]\f$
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
  real, intent(in), dimension(ilg,lay)       :: rh !< Relative humidity \f$[\%]\f$
  real, intent(in), dimension(ilg,lay)       :: anu !< \f$\nu\f$ factor for \f$\Gamma\f$-distribution used in
                                                    !! cloud horizontal variability \f$[1]\f$
  real, intent(in), dimension(ilg,lay)       :: eta !< Volume fraction of black carbon in cloud droplet
                                                    !! (for semi-direct effect) \f$[m^3/m^3]\f$
  real, intent(inout), dimension(ilg,lay)       :: tbnd !< Occurrences of temperature beyond the specified max/min \f$[K]\f$
  real, intent(in), dimension(ilg,lay,idimr) :: aerin !< Aerosol mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,nbs)       :: salb !< All sky surface albedo \f$[1]\f$
  real, intent(in), dimension(ilg,nbs)       :: csal !< Clear sky surface albedo \f$[1]\f$
  real, intent(in), dimension(ilg)           :: pressg   !< Surface presure \f$[Pa]\f$
  real, intent(in), dimension(ilg)           :: gt !< Surface temperature \f$[K]\f$
  real, intent(in), dimension(ilg)           :: o3top !< O3 for layer between model top and top of atmosphere \f$[1]\f$
  real, intent(in), dimension(ilg)           :: rmu !< Cosine of solar zenith angle \f$[1]\f$
  real, intent(in), dimension(ilg)           :: em0 !< Surface emisivity \f$[1]\f$
  real, intent(in), dimension(ilg)           :: cldt !< Total vertically projected cloud fraction \f$[1]\f$
  real, intent(in), dimension(ilg)           :: radj   !< Not used
  real, intent(in), dimension(ilg)           :: vtau !< Stratospheric aerosol optical depth at 0.55\f$\mu\f$m \f$[1]\f$
  real, intent(in), dimension(ilg)           :: trop !< Height of tropopause \f$[m]\f$
  real, intent(in), dimension(ilg,lay,nbs)   :: sw_ext_sa !< Input solar stratospheric aerosol extinction coefficient \f$[m^2/gram]\f$
  real, intent(in), dimension(ilg,lay,nbs)   :: sw_ssa_sa !< Input solar stratospheric aerosol single scattering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay,nbs)   :: sw_g_sa !< Input solar stratospheric aerosol asymmetry factor \f$[1]\f$
  real, intent(in), dimension(ilg,lay,nbl)   :: lw_abs_sa !< Input thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$
  real, intent(in), dimension(12)            :: solv !< Variability of incident solar radiation at top of atmosphere for each band \f$[1]\f$
  real, intent(inout), dimension(ilg)     :: exb1 !<
  real, intent(inout), dimension(ilg)     :: exb2 !<
  real, intent(inout), dimension(ilg)     :: exb3 !<
  real, intent(inout), dimension(ilg)     :: exb4 !<
  real, intent(inout), dimension(ilg)     :: exb5 !<
  real, intent(inout), dimension(ilg)     :: exbt !<
  real, intent(inout), dimension(ilg)     :: odb1 !<
  real, intent(inout), dimension(ilg)     :: odb2 !<
  real, intent(inout), dimension(ilg)     :: odb3 !<
  real, intent(inout), dimension(ilg)     :: odb4 !<
  real, intent(inout), dimension(ilg)     :: odb5 !<
  real, intent(inout), dimension(ilg)     :: odbt !<
  real, intent(inout), dimension(ilg)     :: odbv !<
  real, intent(inout), dimension(ilg)     :: ofb1 !<
  real, intent(inout), dimension(ilg)     :: ofb2 !<
  real, intent(inout), dimension(ilg)     :: ofb3 !<
  real, intent(inout), dimension(ilg)     :: ofb4 !<
  real, intent(inout), dimension(ilg)     :: ofb5 !<
  real, intent(inout), dimension(ilg)     :: ofbt !<
  real, intent(inout), dimension(ilg)     :: abb1 !<
  real, intent(inout), dimension(ilg)     :: abb2 !<
  real, intent(inout), dimension(ilg)     :: abb3 !<
  real, intent(inout), dimension(ilg)     :: abb4 !<
  real, intent(inout), dimension(ilg)     :: abb5 !<
  real, intent(inout), dimension(ilg)     :: abbt !<
  !
  real, intent(inout), dimension(ilg)     :: exs1 !<
  real, intent(inout), dimension(ilg)     :: exs2 !<
  real, intent(inout), dimension(ilg)     :: exs3 !<
  real, intent(inout), dimension(ilg)     :: exs4 !<
  real, intent(inout), dimension(ilg)     :: exs5 !<
  real, intent(inout), dimension(ilg)     :: exst !<
  real, intent(inout), dimension(ilg)     :: ods1 !<
  real, intent(inout), dimension(ilg)     :: ods2 !<
  real, intent(inout), dimension(ilg)     :: ods3 !<
  real, intent(inout), dimension(ilg)     :: ods4 !<
  real, intent(inout), dimension(ilg)     :: ods5 !<
  real, intent(inout), dimension(ilg)     :: odst !<
  real, intent(inout), dimension(ilg)     :: odsv !<
  real, intent(inout), dimension(ilg)     :: ofs1 !<
  real, intent(inout), dimension(ilg)     :: ofs2 !<
  real, intent(inout), dimension(ilg)     :: ofs3 !<
  real, intent(inout), dimension(ilg)     :: ofs4 !<
  real, intent(inout), dimension(ilg)     :: ofs5 !<
  real, intent(inout), dimension(ilg)     :: ofst !<
  real, intent(inout), dimension(ilg)     :: abs1 !<
  real, intent(inout), dimension(ilg)     :: abs2 !<
  real, intent(inout), dimension(ilg)     :: abs3 !<
  real, intent(inout), dimension(ilg)     :: abs4 !<
  real, intent(inout), dimension(ilg)     :: abs5 !<
  real, intent(inout), dimension(ilg)     :: abst !<
  !
  !     * input arrays for mcica.
  !
  real, intent(in), dimension(ilg,lay,nxloc) :: rel_sub !< Subgrid-scale effective radius for water cloud \f$[\mu m]\f$
  real, intent(in), dimension(ilg,lay,nxloc) :: rei_sub !< Subgrid-scale effective radius for ice cloud \f$[\mu m]\f$
  real, intent(in), dimension(ilg,lay,nxloc) :: clw_sub !< Subgrid-scale liquid water content \f$[gram/m^2]\f$
  real, intent(in), dimension(ilg,lay,nxloc) :: cic_sub !< Subgrid-scale ice water content \f$[gram/m^2]\f$
  integer, intent(in), dimension(ilg) :: ncldy !< Number of subgrid-scale cloudy columns \f$[1]\f$
  !
  !     * input array for bc calculations.
  !
  real, intent(in), dimension(ilg,lay)       :: wcdw !<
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
  integer, intent(in), dimension(ilg,4) :: iseedrow !< Components of the the "seeds" for the random number
                                                    !! generator \f$[1]\f$

  ! arrays containing the indices of the subcolumns used for the
  ! sw and lw radiative transfer calculations

  real, intent(inout), dimension(ilg,max_sam) :: colnum_sw !< Sequence of subgrid columns used for solar radiative
                                                           !! transfer calculations \f$[1]\f$
  real, intent(inout), dimension(ilg,max_sam) :: colnum_lw !< Sequence of subgrid columns used for solar radiative
                                                           !! transfer calculations \f$[1]\f$
  integer :: icolumn

  !Logical used mostly for offline calculations
  logical, intent(in) :: lrefract     !< Account for refraction in solar rt (.true.) or not (.false.)
  logical, intent(in) :: l_zero_lwsrc !< Zero thermal sources (.true.) or not (.false.)  
  !
  !****************************
  !     * internal work arrays:
  !****************************
  !
  !     * general work arrays.
  !
  integer, dimension(nbs,maxng,2) :: nsample_sw !< Variable description\f$[units]\f$
  integer, dimension(nbl,maxng,2) :: nsample_lw !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  real  ,  dimension(ilg,lay)     :: pg
  real  ,  dimension(ilg,lay)     :: qg
  real  ,  dimension(ilg,lay)     :: p
  real  ,  dimension(ilg,lay)     :: dp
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
  real  ,  dimension(ilg,lay)     :: exta086
  real  ,  dimension(ilg,lay)     :: fr1bc
  real  ,  dimension(ilg,lay)     :: fr2bc
  real  ,  dimension(ilg,lay)     :: fr1oc
  real  ,  dimension(ilg,lay)     :: fr2oc
  real  ,  dimension(ilg,lay)     :: rhoc
  real  ,  dimension(ilg,lay)     :: t_clip
  real  ,  dimension(ilg,lev)     :: flxu
  real  ,  dimension(ilg,lev)     :: flxd
  real  ,  dimension(ilg,lev)     :: pfull
  real  ,  dimension(ilg,lev)     :: tf_clip
  real  ,  dimension(ilg,2,lev)   :: refl
  real  ,  dimension(ilg,2,lev)   :: tran
  real  ,  dimension(ilg,12)      :: a1
  real  ,  dimension(ilg)         :: c1
  real  ,  dimension(ilg)         :: c2
  real  ,  dimension(ilg)         :: bs
  real  ,  dimension(ilg,lay,nbs) :: vstau
  real  ,  dimension(ilg,lay,nbs) :: vsssa
  real  ,  dimension(ilg,lay,nbs) :: vsg
  real  ,  dimension(ilg,lay,nbl) :: vsabs
  real  ,  dimension(ilg)         :: sumsig
  real  ,  dimension(4)           :: sweight
  real  ,  dimension(4)           :: vsssca
  real  ,  dimension(4)           :: vscga
  real  ,  dimension(9)           :: volabs
  integer, dimension(ilg)         :: mtop
  real  ,  dimension(12)          :: svar
  real  , dimension(ilg,lay) :: am3load
  real  , dimension(ilg,lay) :: ream3
  real  , dimension(ilg,lay) :: veam3
  real  , dimension(ilg,lay) :: fr1
  real  , dimension(ilg,lay) :: fr2
  real  , dimension(ilg,lay) :: ssload
  real  , dimension(ilg,lay) :: ress
  real  , dimension(ilg,lay) :: vess
  real  , dimension(ilg,lay) :: dsload
  real  , dimension(ilg,lay) :: reds
  real  , dimension(ilg,lay) :: veds
  real  , dimension(ilg,lay) :: bcload
  real  , dimension(ilg,lay) :: rebc
  real  , dimension(ilg,lay) :: vebc
  real  , dimension(ilg,lay) :: ocload
  real  , dimension(ilg,lay) :: reoc
  real  , dimension(ilg,lay) :: veoc
  real  , dimension(ilg,lay) :: so4load
  real  , dimension(ilg,lay) :: mso4load
  real  , dimension(ilg,lay) :: ssload1
  real  , dimension(ilg,lay) :: ssload2
  real  , dimension(ilg,lay) :: dsload1
  real  , dimension(ilg,lay) :: dsload2
  real  , dimension(ilg,lay) :: bcoload
  real  , dimension(ilg,lay) :: bcyload
  real  , dimension(ilg,lay) :: ocoload
  real  , dimension(ilg,lay) :: ocyload
  real  , dimension(ilg,lay) :: mocoload
  real  , dimension(ilg,lay) :: mocyload
  real  , dimension(ilg,lay) :: reso4
  real  , dimension(ilg,lay) :: veso4
  real  , dimension(ilg,lay) :: rebcy
  real  , dimension(ilg,lay) :: vebcy
  real  , dimension(ilg,lay) :: reocy
  real  , dimension(ilg,lay) :: veocy
  real  , dimension(ilg,lay) :: rebco
  real  , dimension(ilg,lay) :: vebco
  real  , dimension(ilg,lay) :: reoco
  real  , dimension(ilg,lay) :: veoco
  !
  real  ,  dimension(ilg,lay,4) :: taua055
  real  ,  dimension(ilg,lay,4) :: taua086
  real  ,  dimension(ilg,lay,4) :: absa055
  !
  !     * gathered and other work arrays used generally by solar.
  !
  real  ,  dimension(ilg,lay,nbs) :: exta
  real  ,  dimension(ilg,lay,nbs) :: exoma
  real  ,  dimension(ilg,lay,nbs) :: exomga
  real  ,  dimension(ilg,lay,nbs) :: fa
  real  ,  dimension(ilg,lay,nbs) :: extb
  real  ,  dimension(ilg,lay,nbs) :: odfb
  real  ,  dimension(ilg,lay,nbs) :: ssab
  real  ,  dimension(ilg,lay,nbs) :: absb
  real  ,  dimension(ilg,lay)     :: oma055
  real  ,  dimension(ilg,lay)     :: ga055
  real  ,  dimension(ilg,lay)     :: extb055
  real  ,  dimension(ilg,lay)     :: odf055
  real  ,  dimension(ilg,lay)     :: ssa055
  real  ,  dimension(ilg,lay)     :: abs055
  real  ,  dimension(ilg,lay)     :: taucsg
  real  ,  dimension(ilg,lay)     :: tauomgc
  real  ,  dimension(ilg,lay)     :: cldmg
  real  ,  dimension(ilg,lay)     :: tg
  real  ,  dimension(ilg,lay)     :: tauoma
  real  ,  dimension(ilg,lay)     :: tauomga
  real  ,  dimension(ilg,lev)     :: pfullg
  real  ,  dimension(ilg,2,lev)   :: cumdtr
  real  ,  dimension(ilg,12)      :: a1g
  real  ,  dimension(ilg)         :: o3topg
  real  ,  dimension(ilg)         :: albsur
  real  ,  dimension(ilg)         :: rmug
  real  ,  dimension(ilg)         :: csalg
  real  ,  dimension(ilg)         :: wrkag
  real  ,  dimension(ilg)         :: wrkbg
  integer, dimension(ilg,lay)     :: inptg
  integer, dimension(ilg,lay)     :: inptmg
  integer, dimension(ilg,lay)     :: nblk
  integer, dimension(ilg,lay)     :: nblkg
  integer, dimension(ilg)         :: isun
  integer, dimension(ilg)         :: nctg
  !
  real, dimension(ilg,lay)        :: bxt1rol
  real, dimension(ilg,lay)        :: bxt2rol
  real, dimension(ilg,lay)        :: bxt3rol
  real, dimension(ilg,lay)        :: bxt4rol
  real, dimension(ilg,lay)        :: bxt5rol
  real, dimension(ilg,lay)        :: bxttrol
  real, dimension(ilg,lay)        :: bod1rol
  real, dimension(ilg,lay)        :: bod2rol
  real, dimension(ilg,lay)        :: bod3rol
  real, dimension(ilg,lay)        :: bod4rol
  real, dimension(ilg,lay)        :: bod5rol
  real, dimension(ilg,lay)        :: bodtrol
  real, dimension(ilg,lay)        :: bof1rol
  real, dimension(ilg,lay)        :: bof2rol
  real, dimension(ilg,lay)        :: bof3rol
  real, dimension(ilg,lay)        :: bof4rol
  real, dimension(ilg,lay)        :: bof5rol
  real, dimension(ilg,lay)        :: boftrol
  real, dimension(ilg,lay)        :: bab1rol
  real, dimension(ilg,lay)        :: bab2rol
  real, dimension(ilg,lay)        :: bab3rol
  real, dimension(ilg,lay)        :: bab4rol
  real, dimension(ilg,lay)        :: bab5rol
  real, dimension(ilg,lay)        :: babtrol
  !
  real, dimension(ilg,lay)        :: sxt1rol
  real, dimension(ilg,lay)        :: sxt2rol
  real, dimension(ilg,lay)        :: sxt3rol
  real, dimension(ilg,lay)        :: sxt4rol
  real, dimension(ilg,lay)        :: sxt5rol
  real, dimension(ilg,lay)        :: sxttrol
  real, dimension(ilg,lay)        :: sod1rol
  real, dimension(ilg,lay)        :: sod2rol
  real, dimension(ilg,lay)        :: sod3rol
  real, dimension(ilg,lay)        :: sod4rol
  real, dimension(ilg,lay)        :: sod5rol
  real, dimension(ilg,lay)        :: sodtrol
  real, dimension(ilg,lay)        :: sof1rol
  real, dimension(ilg,lay)        :: sof2rol
  real, dimension(ilg,lay)        :: sof3rol
  real, dimension(ilg,lay)        :: sof4rol
  real, dimension(ilg,lay)        :: sof5rol
  real, dimension(ilg,lay)        :: softrol
  real, dimension(ilg,lay)        :: sab1rol
  real, dimension(ilg,lay)        :: sab2rol
  real, dimension(ilg,lay)        :: sab3rol
  real, dimension(ilg,lay)        :: sab4rol
  real, dimension(ilg,lay)        :: sab5rol
  real, dimension(ilg,lay)        :: sabtrol
  !
  !     * work arrays used generally by longwave.
  !
  real  ,  dimension(ilg,lay,nbl) :: absa
  real  ,  dimension(ilg,lay)     :: tauci
  real  ,  dimension(ilg,lay)     :: omci
  real  ,  dimension(ilg,lay)     :: gci
  real  ,  dimension(ilg,lay)     :: cldm
  real  ,  dimension(ilg,lay)     :: urbf
  real  ,  dimension(ilg,lev)     :: bf
  integer, dimension(ilg,lay)     :: inpt
  integer, dimension(ilg,lay)     :: inptm
  integer, dimension(ilg,lay)     :: inpr
  integer, dimension(ilg,lay)     :: ncd
  integer, dimension(ilg,lay)     :: ncu
  real, dimension(ilg,2)          :: toa_olr
  integer, dimension(ilg)         :: nct
  integer, dimension(lay)         :: ncum
  integer, dimension(lay)         :: ncdm
  !
  !     * work arrays used by mcica
  !
  real(8), dimension(ilg)         :: ran_num
  real, dimension(ilg,lay)        :: cf_mcica
  real, dimension(ilg,lay)        :: lwc
  real, dimension(ilg,lay)        :: iwc
  real, dimension(ilg,lay)        :: rel
  real, dimension(ilg,lay)        :: rei
  integer, dimension(ilg)         :: ran_index
  integer, dimension(ilg)         :: tmp_count
  !
  !     * work arrays used for diagnosis of aerosol optical properties.
  !
  real, dimension (ilg,6) :: aods
  real, dimension (ilg,6) :: exts
  real, dimension (ilg,6) :: abss
  real, dimension (ilg,6) :: mass
  real, dimension (ilg,6) :: angstr
  real, dimension (ilg,6) :: aod86
  !
  !     * band information.
  !
  real, dimension(nbl) :: sfinptl
  integer, dimension(nbs) :: kgs
  integer, dimension(nbs) :: kgsgh
  integer, dimension(nbl) :: kgl
  integer, dimension(nbl) :: kglgh
  !
  logical, intent(in) :: lcsw  !< Switch to do solar radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw  !< Switch to do thermal radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical :: gh
  logical :: radust
  !
  common /eccent/ rrsq,cosd,sind
  common /itoplw/ lev1
  !
  data kgs   / 6, 4, 6, 4 /
  data kgl   / 1, 1, 2, 5, 2, 3, 3, 6, 4 /
  !
  !     * for maximum height about 0.005 mb (100 km).
  !
  data kgsgh / 3, 4, 4, 9 /
  data kglgh / 5, 1, 3, 5, 4, 0, 7, 3, 6 /
  !
  !----------------------------------------------------------------------c
  !     this code can be extended to about 100 km, if the model top levelc
  !     is lower than the maximum height, the calculation can be         c
  !     simplified with less numbers of kgsgh and kglgh accounted        c
  !     if model top level is close to 1 mb:                             c
  !                                                                      c
  !     data kgsgh / 3, 3, 3, 6 /                                        c
  !     data kglgh / 2, 1, 2, 4, 3, 0, 6, 2, 3 /                         c
  !----------------------------------------------------------------------c
  !
  !     * fraction of incident solar radiation in visible and near-ir
  !     * spectral intervals (consistent with those used in new radiation)
  !
  real, dimension(nbs) :: sun
  data sun /0.46288996, 0.32269499, 0.18182821, 0.032586781/

  common /swband/ band_gw
  !
  !...  weight = specific extinction for each band / that at 0.55 um
  data (sweight(i), i = 1, 4) /  1.0704744, 0.6936452, &
                        0.2615633, 0.0870727  /
  !
  !...  single scattering albedo / asymmetry factor for vocano
  !     styratospheric aerosol, assuming the main component is h2so4 and
  !     the dry size 0.35 um (data from li et al 2002 jas)
  !
  data (vsssca(i), i = 1, 4) / &
                       0.9999998,0.9999966,0.9976643,0.4911379  /
  data (vscga(i), i = 1, 4) / &
                      0.7328027,0.7189081,0.6573516,0.5193004  /
  !...  l/w data for explosive volcanoes
  data (volabs(i), i = 1, 9) /0.0573556, 0.0552949, 0.0532003, &
                       0.1229232, 0.0880285, 0.0417163, &
                       0.0282683, 0.0169088, 0.0/
  !
  data radust /.true./
  !
  !----------------------------------------------------------------------c
  !     for hrcoef, 9.80665 / 1004.64 / 100 = 9.761357e-05, in (k / sec),c
  !     since we use dp (diff in pressure) instead of diff in meter,     c
  !     there is a factor 1.02. thus 9.761357e-05 * 1.02 = 9.9565841e-05 c
  !     uu3 = 3 * u * u, u = 1 / e0.5                                   c
  !----------------------------------------------------------------------c
  !
  data hrcoef, uu3, cut / 9.9565841e-05, 1.1036383, 0.001 /
  !     the value for scale_solar was taken from lean's recommendation  c
  !     in the cmip5 documentation.                                     c
  data specirr,scale_solar /1367.9396,0.9965/
  data qmin     /2.e-6 /
  !=======================================================================
  pi                        =  3.1415926
  !
  !----------------------------------------------------------------------c
  !     scale mean (annual) value of solar constant by rrsq accounting   c
  !     for eccentricity (passed through common block "eccent" - see     c
  !     routine sdet4). the spectral irradiance for model is 1367.9396   c
  !     w/m2  which is the solar energy contained in the spectral       c
  !     region 0.2 - 10 um (50000 - 1000 cm).                         c
  !     for longwave, from band1 to band4, the solar and infrared        c
  !     interaction is considered. the total solar energy considered in  c
  !     the infrared region is 11.9096 w / m2. sfinptl is the input     c
  !     solar flux in each longwave band                                 c
  !     the solar input in shortwave region is 1367.9396 - 11.9096 =     c
  !     1356.0300, the solar fractions for each band are set in gasopts2 c
  !----------------------------------------------------------------------c
  !
  solarc                    =  solar_c
  fracs                     =  rrsq * solarc / specirr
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
  !----------------------------------------------------------------------c
  !     initialization                                                   c
  !----------------------------------------------------------------------c
  do i = 1, 12
    svar(i)                 = solv(i) * rrsq * scale_solar
  end do ! loop 10
  !
  do i = il1, il2
    pfull(i,lev)            =  0.01 * pressg(i) * shtj(i,lev)
    mtop(i)                 =  0
    isun(i)                 =  1
  end do ! loop 20
  !------------------------------------------------------------------------c
  ! create mask indicating if calculation should be performed for current  c
  ! tile (1) or not (0).  if itilerad=0 (no tiles) it defaults to only one c
  ! tile, if itilerad=1 it uses faret to decide if calculation should      c
  ! be performed and if itilerad=2 then tiles will be randomly sampled,    c
  ! as in mcica.                                                           c
  !------------------------------------------------------------------------c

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
      !----------------------------------------------------------------------c
      !     o2 mass mixing ratio, not treated as ghg but make it 3d          c
      !     consistent with other gases                                      c
      !----------------------------------------------------------------------c
      !
      o2(i,k)                 =  0.2315
    end do
  end do ! loop 30

  do ib = 1, nbs
    do k = 1, lay
      do i = il1, il2
        vstau(i,k,ib) = 0.0
        vsssa(i,k,ib) = 0.0
        vsg(i,k,ib)   = 0.0
      end do ! i
    end do ! k
  end do ! ib

  do ib = 1, nbl
    do k = 1, lay
      do i = il1, il2
        vsabs(i,k,ib) = 0.0
      end do ! i
    end do ! k
  end do ! ib

  !
  !----------------------------------------------------------------------c
  !     determination of the highest pressure level for continuum        c
  !     calculations (> 200 mb). reusing spaces of mtop and isun.        c
  !----------------------------------------------------------------------c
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
  !----------------------------------------------------------------------c
  ! clip the temperature profiles as needed so they are limited to be    c
  ! within the allowed range.                                            c
  !----------------------------------------------------------------------c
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
  !     * aerosol input information.
  !
  if (ipam == 0) then
    so4load = aerin(:,:,1)
    ssload1 = aerin(:,:,2)
    ssload2 = aerin(:,:,3)
    dsload1 = aerin(:,:,4)
    dsload2 = aerin(:,:,5)
    bcoload = aerin(:,:,6)
    bcyload = aerin(:,:,7)
    ocoload = aerin(:,:,8)
    ocyload = aerin(:,:,9)
  else
    am3load = aerin(:,:,1)
    ream3  = aerin(:,:,2)
    veam3  = aerin(:,:,3)
    fr1    = aerin(:,:,4)
    fr2    = aerin(:,:,5)
    ssload = aerin(:,:,6)
    ress   = aerin(:,:,7)
    vess   = aerin(:,:,8)
    dsload = aerin(:,:,9)
    reds   = aerin(:,:,10)
    veds   = aerin(:,:,11)
    bcload = aerin(:,:,12)
    rebc   = aerin(:,:,13)
    vebc   = aerin(:,:,14)
    ocload = aerin(:,:,15)
    reoc   = aerin(:,:,16)
    veoc   = aerin(:,:,17)
  end if
  !
  !     * calculations relativing to explosive volcanoes.
  !     * note that if this switch is not set (ie iexplvol=0), then
  !     * the initialized zero value of vstau is used in the optical
  !     * depth calculations. we do this so that the code does not
  !     * get too confusing with too many references to the
  !     * "iexplvol" switch.
  !
  if (iexplvol /= 0) then
    if (ivtau == 1) then
      ! sato-like dataset providing vertically integrated optical thickness
      ! at visible wavelength.  total optical thickness is spread across
      ! each layer and optical properties at other wavelengths are
      ! determined.

      sumsig(il1:il2) = 0.
      do k = 1, lay
        do i = il1, il2
          tropcrit = 0.01 * trop(i)
          pfullp = 0.01 * pressg(i) * shtj(i,k + 1)
          if (pfull(i,k) >= 10. .and. &
              pfullp <= tropcrit) then
            sumsig(i) =  sumsig(i) + pfullp - pfull(i,k)
          end if
        end do ! i
      end do ! k

      do ib = 1, nbs
        do  k = 1, lay
          do  i = il1, il2
            tropcrit = 0.01 * trop(i)
            if (pfull(i,k) >= 10. .and. &
                pfull(i,k + 1) <= tropcrit) then
              vstau(i,k,ib) = vtau(i) &
                              * (pfull(i,k + 1) - pfull(i,k)) &
                              /max(sumsig(i), 0.01) &
                              * sweight(ib)
              vsssa(i,k,ib) = vsssca(ib)
              vsg(i,k,ib)   = vscga(ib)
            end if ! pfull
          end do ! i
        end do ! k
      end do ! ib

      do ib = 1, nbl
        do  k = 1, lay
          do  i = il1, il2
            tropcrit = 0.01 * trop(i)
            if (pfull(i,k) >= 10. .and. &
                pfull(i,k + 1) <= tropcrit) then
              vsabs(i,k,ib) = vtau(i) &
                              * (pfull(i,k + 1) - pfull(i,k)) &
                              /max(sumsig(i), 0.01) &
                              * volabs(ib)
            end if ! pfull
          end do ! i
        end do ! k
      end do ! ib

    else if (ivtau == 2) then

      ! ethz dataset that provides vertically and wavelength resolved data.
      do ib = 1, nbs
        do  k = 1, lay
          do  i = il1, il2
            vstau(i,k,ib) = sw_ext_sa(i,k,ib) * dz(i,k) * m2km
            vsssa(i,k,ib) = sw_ssa_sa(i,k,ib)
            vsg(i,k,ib)   = sw_g_sa(i,k,ib)
          end do ! i
        end do ! k
      end do ! ib

      do ib = 1, nbl
        do  k = 1, lay
          do  i = il1, il2
            vsabs(i,k,ib) = lw_abs_sa(i,k,ib) * dz(i,k) * m2km
          end do ! i
        end do ! k
      end do ! ib

    end if ! ivtau
  end if ! iexplvol

  !
  !----------------------------------------------------------------------c
  ! define the spectral sampling for the shortwave and longwave.         c
  !----------------------------------------------------------------------c
  !
  call initspecsampl2(nsample_sw, nsample_lw, nbs, nbl, &
                      maxng, ivers, iradforce, max_sam)
  !
  !----------------------------------------------------------------------c
  !     initialize the band-dependant optical property arrays            c
  !----------------------------------------------------------------------c
  !
  if (isvaod /= 0) then
    do i = il1, il2
      !
      exb1(i) = 0.0
      exb2(i) = 0.0
      exb3(i) = 0.0
      exb4(i) = 0.0
      exb5(i) = 0.0
      exbt(i) = 0.0
      odb1(i) = 0.0
      odb2(i) = 0.0
      odb3(i) = 0.0
      odb4(i) = 0.0
      odb5(i) = 0.0
      odbt(i) = 0.0
      odbv(i) = 0.0
      ofb1(i) = 0.0
      ofb2(i) = 0.0
      ofb3(i) = 0.0
      ofb4(i) = 0.0
      ofb5(i) = 0.0
      ofbt(i) = 0.0
      abb1(i) = 0.0
      abb2(i) = 0.0
      abb3(i) = 0.0
      abb4(i) = 0.0
      abb5(i) = 0.0
      abbt(i) = 0.0
      !
      exs1(i) = 0.0
      exs2(i) = 0.0
      exs3(i) = 0.0
      exs4(i) = 0.0
      exs5(i) = 0.0
      exst(i) = 0.0
      ods1(i) = 0.0
      ods2(i) = 0.0
      ods3(i) = 0.0
      ods4(i) = 0.0
      ods5(i) = 0.0
      odst(i) = 0.0
      odsv(i) = 0.0
      ofs1(i) = 0.0
      ofs2(i) = 0.0
      ofs3(i) = 0.0
      ofs4(i) = 0.0
      ofs5(i) = 0.0
      ofst(i) = 0.0
      abs1(i) = 0.0
      abs2(i) = 0.0
      abs3(i) = 0.0
      abs4(i) = 0.0
      abs5(i) = 0.0
      abst(i) = 0.0
    end do ! loop 38
  end if
  !
  do ib = 1, nbs
    do k  = 1, lay
      do i  = il1, il2
        exta  (i,k,ib)          =  1.0e-20
        exoma (i,k,ib)          =  1.0e-20
        exomga(i,k,ib)          =  1.0e-20
        fa    (i,k,ib)          =  0.0
        !
        extb  (i,k,ib)          =  0.0
        odfb  (i,k,ib)          =  0.0
        ssab  (i,k,ib)          =  0.0
        absb  (i,k,ib)          =  0.0
      end do
    end do
  end do ! loop 40
  !
  do k  = 1, lay
    do i  = il1, il2
      exta055(i,k) = 1.0e-20
      oma055(i,k)  = 1.0e-20
      ga055(i,k)   = 0.0
      extb055(i,k)          =  0.0
      odf055(i,k)           =  0.0
      ssa055(i,k)           =  0.0
      abs055(i,k)           =  0.0
    end do
  end do ! loop 45

  do ib = 1, nbl
    do k  = 1, lay
      do i  = il1, il2
        absa  (i,k,ib)          =  1.0e-20
      end do
    end do
  end do ! loop 60
  !
  !----------------------------------------------------------------------c
  !     calculate the cloud parameters for swtran and lwtran             c
  !     reusing inptg, inptmg, tauomgc space                             c
  !----------------------------------------------------------------------c
  !
  call cldifm5(cldm, tauomgc, cld, a1, ncd, ncu, nblk, nct, &
               ncum, ncdm, inptmg, cut, maxc, &
               il1, il2, ilg, lay, lev)
  !
  !----------------------------------------------------------------------c
  !     calculate the sulfate aerosol optical properties, the aerosol is c
  !     hygroscopic growth dependent                                     c
  !----------------------------------------------------------------------c
  !
  do k = 1, lay
    kp1 = k + 1
    do i = il1,il2
      dp(i,k)               =  0.0102 * pressg(i) * &
                              (shtj(i,kp1) - shtj(i,k))
    end do ! loop 62
  end do ! loop 65
  !
  if (isvaod /= 0) then
    !
    !----------------------------------------------------------------------c
    !     diagonostic result of 0.55 and angstrom parameter: 1, 2, 3, 4, 5 c
    !     are for sulfate, ssalt, dust, bc and oc, 6 is for the total      c
    !     aods is vertical integrated aod at 0.55 um                       c
    !     exts is vertical mass weighted mean extinction coefficient       c
    !     abss is absorptance = aod (1 - ssa)                              c
    !----------------------------------------------------------------------c
    !
    if (ipam == 1) then
      do i = il1, il2
        do j = 1, 6
          mass(i,j)  =  0.0
          aods(i,j)  =  0.0
          exts(i,j)  =  0.0
          abss(i,j)  =  0.0
          aod86(i,j) =  0.0
        end do
      end do ! loop 67
    else
      do k = 1, lay
        do i = il1,il2
          bod1rol(i,k) = 0.0
          bod2rol(i,k) = 0.0
          bod3rol(i,k) = 0.0
          bod4rol(i,k) = 0.0
          bod5rol(i,k) = 0.0
          bodtrol(i,k) = 0.0
          !
          bxt1rol(i,k) = 0.0
          bxt2rol(i,k) = 0.0
          bxt3rol(i,k) = 0.0
          bxt4rol(i,k) = 0.0
          bxt5rol(i,k) = 0.0
          bxttrol(i,k) = 0.0
          !
          bof1rol(i,k) = 0.0
          bof2rol(i,k) = 0.0
          bof3rol(i,k) = 0.0
          bof4rol(i,k) = 0.0
          bof5rol(i,k) = 0.0
          boftrol(i,k) = 0.0
          !
          bab1rol(i,k) = 0.0
          bab2rol(i,k) = 0.0
          bab3rol(i,k) = 0.0
          bab4rol(i,k) = 0.0
          bab5rol(i,k) = 0.0
          babtrol(i,k) = 0.0
          !
          sod1rol(i,k) = 0.0
          sod2rol(i,k) = 0.0
          sod3rol(i,k) = 0.0
          sod4rol(i,k) = 0.0
          sod5rol(i,k) = 0.0
          sodtrol(i,k) = 0.0
          !
          sxt1rol(i,k) = 0.0
          sxt2rol(i,k) = 0.0
          sxt3rol(i,k) = 0.0
          sxt4rol(i,k) = 0.0
          sxt5rol(i,k) = 0.0
          sxttrol(i,k) = 0.0
          !
          sof1rol(i,k) = 0.0
          sof2rol(i,k) = 0.0
          sof3rol(i,k) = 0.0
          sof4rol(i,k) = 0.0
          sof5rol(i,k) = 0.0
          softrol(i,k) = 0.0
          !
          sab1rol(i,k) = 0.0
          sab2rol(i,k) = 0.0
          sab3rol(i,k) = 0.0
          sab4rol(i,k) = 0.0
          sab5rol(i,k) = 0.0
          sabtrol(i,k) = 0.0
        end do
      end do ! loop 70
    end if
  end if
  !
  if (ipam == 0) then
    do k = 1, lay
      do i = il1, il2
        ream3(i,k)   =  0.166
        veam3(i,k)   =  0.617
        rebcy(i,k)   =  0.166
        vebcy(i,k)   =  0.617
        reocy(i,k)   =  0.166
        veocy(i,k)   =  0.617
        !
        reso4(i,k)   =  0.166
        veso4(i,k)   =  0.617
        rebco(i,k)   =  0.05
        vebco(i,k)   =  0.617
        reoco(i,k)   =  0.1
        veoco(i,k)   =  0.617
        !
        !----------------------------------------------------------------------c
        !  scale so4 to (nh)4so4, organic aerosol mass = 1.4 * ocyload, for blkc
        !----------------------------------------------------------------------c
        !
        mso4load(i,k) =  4.12 * so4load(i,k)
        mocoload(i,k) =  1.40 * ocoload(i,k)
        mocyload(i,k) =  1.40 * ocyload(i,k)
      end do
    end do
    !
    call aeromx3op (exta, exoma, exomga, fa, absa, taua055, &
                    absa055, taua086, rh, mso4load, bcoload, &
                    bcyload, mocoload, mocyload, ream3, veam3, &
                    reso4, veso4, rebcy, vebcy, reocy, veocy, &
                    rebco, vebco, reoco, veoco, il1, il2, ilg, &
                    lay)
    !
    !       *  sulfate/bc/oc aod
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1,il2
          sod1rol(i,k) = taua055(i,k,1)
          sod4rol(i,k) = taua055(i,k,2)
          sod5rol(i,k) = taua055(i,k,3)
          sodtrol(i,k) = sodtrol(i,k) + taua055(i,k,4)
          sab1rol(i,k) = absa055(i,k,1)
          sab4rol(i,k) = absa055(i,k,2)
          sab5rol(i,k) = absa055(i,k,3)
          sabtrol(i,k) = sabtrol(i,k) + absa055(i,k,4)
        end do
      end do ! loop 75
    end if
    !
    !----------------------------------------------------------------------c
    !     calculate the sea salt (ss) aerosol optical properties,          c
    !     the aerosol is hygroscopic growth dependent.                     c
    !     2 mode: 1 (fine) and 2 (coarse)                                  c
    !----------------------------------------------------------------------c
    !
    call ssaltaero5 (exta, exoma, exomga, fa, absa, &
                     exta055, oma055, ga055, &
                     extb, odfb, ssab, absb, extb055,odf055, &
                     ssa055, abs055, rh, ssload1, ssload2, &
                     il1, il2, ilg, lay)
    !
    !       *  sea salt aod
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1,il2
          bod2rol(i,k) = extb(i,k,1) * 10000.0 * &
                         (ssload1(i,k) + ssload2(i,k))
          bodtrol(i,k) = bodtrol(i,k) + bod2rol(i,k)
          bxt2rol(i,k) = extb(i,k,1)
          bof2rol(i,k) = odfb(i,k,1) * 10000.0 * ssload1(i,k)
          boftrol(i,k) = boftrol(i,k) + bof2rol(i,k)
          bab2rol(i,k) = absb(i,k,1)
          babtrol(i,k) = babtrol(i,k) + absb(i,k,1)
          sod2rol(i,k) = extb055(i,k) * 10000.0 * &
                         (ssload1(i,k) + ssload2(i,k))
          sodtrol(i,k) = sodtrol(i,k) + sod2rol(i,k)
          sxt2rol(i,k) = extb055(i,k)
          sof2rol(i,k) = odf055(i,k) * 10000.0 * ssload1(i,k)
          softrol(i,k) = softrol(i,k) + sof2rol(i,k)
          sab2rol(i,k) = abs055(i,k)
          sabtrol(i,k) = sabtrol(i,k) + abs055(i,k)
        end do
      end do ! loop 80
    end if
    !
    !----------------------------------------------------------------------c
    !     calculate the dust (ds) aerosol optical properties,              c
    !     2 mode: 1 (fine) and 2 (coarse)                                  c
    !----------------------------------------------------------------------c
    !
    call dustaero3(exta, exoma, exomga, fa, absa, &
                   exta055, oma055, ga055, &
                   extb, odfb, ssab, absb, extb055,odf055, &
                   ssa055, abs055, dsload1, dsload2, &
                   il1, il2, ilg, lay)
    !
    !       *  dust aod
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1,il2
          bod3rol(i,k) = extb(i,k,1) * 10000.0 * &
                         (dsload1(i,k) + dsload2(i,k))
          bodtrol(i,k) = bodtrol(i,k) + bod3rol(i,k)
          bxt3rol(i,k) = extb(i,k,1)
          bof3rol(i,k) = odfb(i,k,1) * 10000.0 * dsload1(i,k)
          boftrol(i,k) = boftrol(i,k) + bof3rol(i,k)
          bab3rol(i,k) = absb(i,k,1)
          babtrol(i,k) = babtrol(i,k) + absb(i,k,1)
          sod3rol(i,k) = extb055(i,k) * 10000.0 * &
                         (dsload1(i,k) + dsload2(i,k))
          sodtrol(i,k) = sodtrol(i,k) + sod3rol(i,k)
          sxt3rol(i,k) = extb055(i,k)
          sof3rol(i,k) = odf055(i,k) * 10000.0 * dsload1(i,k)
          softrol(i,k) = softrol(i,k) + sof3rol(i,k)
          sab3rol(i,k) = abs055(i,k)
          sabtrol(i,k) = sabtrol(i,k) + abs055(i,k)
        end do
      end do ! loop 85
    end if
    !
    !          * gather results for aerosol optical properties.
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1,il2
          exb1(i) = exb1(i) + bxt1rol(i,k)
          exb2(i) = exb2(i) + bxt2rol(i,k)
          exb3(i) = exb3(i) + bxt3rol(i,k)
          exb4(i) = exb4(i) + bxt4rol(i,k)
          exb5(i) = exb5(i) + bxt5rol(i,k)
          exbt(i) = exbt(i) + bxttrol(i,k)
          !
          odb1(i) = odb1(i) + bod1rol(i,k) * dp(i,k)
          odb2(i) = odb2(i) + bod2rol(i,k) * dp(i,k)
          odb3(i) = odb3(i) + bod3rol(i,k) * dp(i,k)
          odb4(i) = odb4(i) + bod4rol(i,k) * dp(i,k)
          odb5(i) = odb5(i) + bod5rol(i,k) * dp(i,k)
          odbt(i) = odbt(i) + bodtrol(i,k) * dp(i,k)
          odbv(i) = odbv(i) + vstau(i,k,1)
          !
          ofb1(i) = ofb1(i) + bof1rol(i,k) * dp(i,k)
          ofb2(i) = ofb2(i) + bof2rol(i,k) * dp(i,k)
          ofb3(i) = ofb3(i) + bof3rol(i,k) * dp(i,k)
          ofb4(i) = ofb4(i) + bof4rol(i,k) * dp(i,k)
          ofb5(i) = ofb5(i) + bof5rol(i,k) * dp(i,k)
          ofbt(i) = ofbt(i) + boftrol(i,k) * dp(i,k)
          !
          abb1(i) = abb1(i) + bab1rol(i,k) * dp(i,k)
          abb2(i) = abb2(i) + bab2rol(i,k) * dp(i,k)
          abb3(i) = abb3(i) + bab3rol(i,k) * dp(i,k)
          abb4(i) = abb4(i) + bab4rol(i,k) * dp(i,k)
          abb5(i) = abb5(i) + bab5rol(i,k) * dp(i,k)
          abbt(i) = abbt(i) + babtrol(i,k) * dp(i,k)
          !
          exs1(i) = exs1(i) + sxt1rol(i,k)
          exs2(i) = exs2(i) + sxt2rol(i,k)
          exs3(i) = exs3(i) + sxt3rol(i,k)
          exs4(i) = exs4(i) + sxt4rol(i,k)
          exs5(i) = exs5(i) + sxt5rol(i,k)
          exst(i) = exst(i) + sxttrol(i,k)
          !
          ods1(i) = ods1(i) + sod1rol(i,k) * dp(i,k)
          ods2(i) = ods2(i) + sod2rol(i,k) * dp(i,k)
          ods3(i) = ods3(i) + sod3rol(i,k) * dp(i,k)
          ods4(i) = ods4(i) + sod4rol(i,k) * dp(i,k)
          ods5(i) = ods5(i) + sod5rol(i,k) * dp(i,k)
          odst(i) = odst(i) + sodtrol(i,k) * dp(i,k)
          !
          ofs1(i) = ofs1(i) + sof1rol(i,k) * dp(i,k)
          ofs2(i) = ofs2(i) + sof2rol(i,k) * dp(i,k)
          ofs3(i) = ofs3(i) + sof3rol(i,k) * dp(i,k)
          ofs4(i) = ofs4(i) + sof4rol(i,k) * dp(i,k)
          ofs5(i) = ofs5(i) + sof5rol(i,k) * dp(i,k)
          ofst(i) = ofst(i) + softrol(i,k) * dp(i,k)
          !
          abs1(i) = abs1(i) + sab1rol(i,k) * dp(i,k)
          abs2(i) = abs2(i) + sab2rol(i,k) * dp(i,k)
          abs3(i) = abs3(i) + sab3rol(i,k) * dp(i,k)
          abs4(i) = abs4(i) + sab4rol(i,k) * dp(i,k)
          abs5(i) = abs5(i) + sab5rol(i,k) * dp(i,k)
          abst(i) = abst(i) + sabtrol(i,k) * dp(i,k)
        end do
      end do ! loop 100
      !
      do i = il1,il2
        exb1(i) = exb1(i)/lay
        exb2(i) = exb2(i)/lay
        exb3(i) = exb3(i)/lay
        exb4(i) = exb4(i)/lay
        exb5(i) = exb5(i)/lay
        exbt(i) = exbt(i)/lay
        !
        exs1(i) = exs1(i)/lay
        exs2(i) = exs2(i)/lay
        exs3(i) = exs3(i)/lay
        exs4(i) = exs4(i)/lay
        exs5(i) = exs5(i)/lay
        exst(i) = exst(i)/lay
        !
        if (iexplvol /= 0) then
          odsv(i) = vtau(i)
        else
          odsv(i) = 0.
        end if
      end do ! loop 110
    end if
  else
    !
    !----------------------------------------------------------------------c
    !     calculate the aerosol optical properties for internal mixing of  c
    !     sulfate, bc and oc. aerosol is hygroscopic growth dependent.     c
    !     continous size distribution                                      c
    !----------------------------------------------------------------------c
    !
    !
    !     * mass mixing ratios of internally mixed aerosol species.
    !
    do k = 1, lay
      do i = il1, il2
        fr3          = min(max((1. - fr1(i,k) - fr2(i,k)), 0.),1.)
        so4load(i,k) = fr1(i,k) * am3load(i,k)
        bcyload(i,k) = fr2(i,k) * am3load(i,k)
        ocyload(i,k) = fr3 * am3load(i,k)
        !
        !     * mass mixing ratios of externally mixed aerosol species.
        !
        bcoload(i,k) = bcload(i,k)
        ocoload(i,k) = ocload(i,k)
        !
        !     * effective radius and variance of hydrophilic species that
        !     * are treated as externally mixed (unused).
        !
        reso4(i,k) = ream3(i,k)
        rebcy(i,k) = ream3(i,k)
        reocy(i,k) = ream3(i,k)
        veso4(i,k) = veam3(i,k)
        vebcy(i,k) = veam3(i,k)
        veocy(i,k) = veam3(i,k)
      end do
    end do
    !
    call aeromx3op (exta, exoma, exomga, fa, absa, taua055, absa055, &
                    taua086, rh, so4load, bcoload, bcyload, ocoload, &
                    ocyload, ream3, veam3, reso4, veso4, rebcy, &
                    vebcy, reocy, veocy, rebc, vebc, reoc, veoc, &
                    il1, il2, ilg, lay)
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1, il2
          fr3           =  min(max((1. - fr1(i,k) - fr2(i,k)),0.), 1.)
          am3loads      =  10000. * am3load(i,k) * dp(i,k)
          !
          aods(i,1)     =  aods(i,1) +  taua055(i,k,1) * dp(i,k)
          aods(i,4)     =  aods(i,4) +  taua055(i,k,2) * dp(i,k)
          aods(i,5)     =  aods(i,5) +  taua055(i,k,3) * dp(i,k)
          aods(i,6)     =  aods(i,6) +  taua055(i,k,4) * dp(i,k)
          aod86(i,1)    =  aod86(i,1) + taua086(i,k,1) * dp(i,k)
          aod86(i,4)    =  aod86(i,4) + taua086(i,k,2) * dp(i,k)
          aod86(i,5)    =  aod86(i,5) + taua086(i,k,3) * dp(i,k)
          aod86(i,6)    =  aod86(i,6) + taua086(i,k,4) * dp(i,k)
          !
          mass(i,1)     =  mass(i,1) + am3loads * fr1(i,k)
          mass(i,4)     =  mass(i,4) + am3loads * fr2(i,k)
          mass(i,5)     =  mass(i,5) + am3loads * fr3
          mass(i,6)     =  mass(i,6) + am3loads
          !
          abss(i,1)     =  abss(i,1) + absa055(i,k,1) * dp(i,k)
          abss(i,4)     =  abss(i,4) + absa055(i,k,2) * dp(i,k)
          abss(i,5)     =  abss(i,5) + absa055(i,k,3) * dp(i,k)
          abss(i,6)     =  abss(i,6) + absa055(i,k,4) * dp(i,k)
        end do
      end do
    end if
    !
    !----------------------------------------------------------------------c
    !     calculate the sea salt (ss) aerosol optical properties, the      c
    !     aerosol is hygroscopic growth dependent, continous size          c
    !     distribution                                                     c
    !----------------------------------------------------------------------c
    !
    call ssaltaerop(exta, exoma, exomga, fa, absa, exta055, exta086, &
                    ssa055, rh, ssload, ress, vess, &
                    il1, il2, ilg, lay)
    !
    if (isvaod /= 0) then
      do k = 1, lay
        do i = il1, il2
          ssloads       =  10000.0 * ssload(i,k) * dp(i,k)
          x55           =  exta055(i,k) * ssloads
          x86           =  exta086(i,k) * ssloads
          !
          aod86(i,2)    =  aod86(i,2) + x86
          aods(i,2)     =  aods(i,2) + x55
          mass(i,2)     =  mass(i,2) + ssloads
          abss(i,2)     =  abss(i,2) + x55 * (1.0 - ssa055(i,k))
        end do
      end do
    end if
    !
    !----------------------------------------------------------------------c
    !     calculate the dust (ds) aerosol optical properties, no           c
    !     hygroscopic effect, continous size distribution                  c
    !----------------------------------------------------------------------c
    !
    call dustaerop(exta, exoma, exomga, fa, absa, exta055, exta086, &
                   ssa055, dsload, reds, veds, il1, il2, ilg, lay)
    !
    if (isvaod /= 0) then
      aodrmn = exp( - 10.)
      aodrmx = exp(10.)
      do k = 1, lay
        do i = il1, il2
          dsloads       =  10000.0 * dsload(i,k) * dp(i,k)
          x55           =  exta055(i,k) * dsloads
          x86           =  exta086(i,k) * dsloads
          !
          aod86(i,3)    =  aod86(i,3) + x86
          aods(i,3)     =  aods(i,3) + x55
          mass(i,3)     =  mass(i,3) + dsloads
          abss(i,3)     =  abss(i,3) + x55 * (1.0 - ssa055(i,k))
        end do
      end do
      !
      do i = il1, il2
        aods(i,6)     =  aods(i,6) + aods(i,2) + aods(i,3)
        abss(i,6)     =  abss(i,6) + abss(i,2) + abss(i,3)
        mass(i,6)     =  mass(i,6) + mass(i,2) + mass(i,3)
        aod86(i,6)    =  aod86(i,6) + aod86(i,2) + aod86(i,3)
        do j = 1, 6
          if (mass(i,j) > 0.0) then
            exts(i,j) =  aods(i,j) / mass(i,j)
          else
            exts(i,j) =  0.0
          end if
        end do
        !----------------------------------------------------------------------c
        !     angstrom parameter, based on 0.55 and 0.865 um,                  c
        !     2.20843 = - 1 / log (0.55 / 0.865)                               c
        !----------------------------------------------------------------------c
        !
        do j = 1, 6
          if (      (aods(i,j)/aod86(i,j) > aodrmn) &
              .and. (aods(i,j)/aod86(i,j) < aodrmx) ) then
            angstr(i,j)   =  2.20843 * log (aods(i,j) / aod86(i,j))
          else
            angstr(i,j)   =  0.0
          end if
        end do
      end do
      !
      !        * save results in output arrays.
      !
      do i = il1, il2
        ods1(i) = aods(i,1)
        ods2(i) = aods(i,2)
        ods3(i) = aods(i,3)
        ods4(i) = aods(i,4)
        ods5(i) = aods(i,5)
        odst(i) = aods(i,6)
        !
        !           * save total aerosol optical depth for daytime/clear conditions.
        !
        !            odst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              odst(i)=aods(i,6)
        !            end if
        !
        exs1(i) = exts(i,1)
        exs2(i) = exts(i,2)
        exs3(i) = exts(i,3)
        exs4(i) = exts(i,4)
        exs5(i) = exts(i,5)
        exst(i) = exts(i,6)
        !
        abs1(i) = abss(i,1)
        abs2(i) = abss(i,2)
        abs3(i) = abss(i,3)
        abs4(i) = abss(i,4)
        abs5(i) = abss(i,5)
        abst(i) = abss(i,6)
        !
        !           * save total absorption aerosol optical depth for
        !           * daytime/clear conditions.
        !
        !            abst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              abst(i)=abss(i,6)
        !            end if
        !
        ofs1(i) = angstr(i,1)
        ofs2(i) = angstr(i,2)
        ofs3(i) = angstr(i,3)
        ofs4(i) = angstr(i,4)
        ofs5(i) = angstr(i,5)
        ofst(i) = angstr(i,6)
        !
        !           * save angstrom exponent for daytime/clear conditions.
        !
        !            ofst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              ofst(i)=angstr(i,6)
        !            end if
      end do
      do i = il1, il2
        odb1(i) = 0.
        odb2(i) = 0.
        odb3(i) = 0.
        odb4(i) = 0.
        odb5(i) = 0.
        odbt(i) = 0.
        !
        exb1(i) = 0.
        exb2(i) = 0.
        exb3(i) = 0.
        exb4(i) = 0.
        exb5(i) = 0.
        exbt(i) = 0.
        !
        abb1(i) = 0.
        abb2(i) = 0.
        abb3(i) = 0.
        abb4(i) = 0.
        abb5(i) = 0.
        abbt(i) = 0.
        !
        ofb1(i) = 0.
        ofb2(i) = 0.
        ofb3(i) = 0.
        ofb4(i) = 0.
        ofb5(i) = 0.
        ofbt(i) = 0.
      end do
    end if
  end if
  !
  !----------------------------------------------------------------------c
  !     determination of the interpretation points in pressure. inpt for c
  !     28 reference levels and inptm for 18 levels                      c
  !----------------------------------------------------------------------c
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

    if (irad_flux_profs /= 0) then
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
    !----------------------------------------------------------------------c
    !     determine whether grid points are in daylight. gather the        c
    !     required field for daylight region                               c
    !----------------------------------------------------------------------c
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
        !
        !----------------------------------------------------------------------c
        !     c1 and c2 are coefficients for swtran                            c
        !----------------------------------------------------------------------c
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
        nctg(i)                 =  nct(j)
        flxu(i,lev)             =  0.0
        flxd(i,lev)             =  0.0
        pfullg(i,lev)           =  pfull(j,lev)
        !
        !----------------------------------------------------------------------c
        !     using a1(i,3) for rmu3                                           c
        !----------------------------------------------------------------------c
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
          pfullg(i,k)           =  pfull(j,k)
          !
          !----------------------------------------------------------------------c
          !     convert from specific humidity to mixing ratio (bounded).        c
          !     reusing omci for dipg                                            c
          !----------------------------------------------------------------------c
          !
          qmr                   =  q(j,k) / (1.0 - q(j,k))
          qg(i,k)               =  max (qmr, qmin)
          !
          cldmg(i,k)            =  tauomgc(j,k)
          cldg(i,k)             =  cld(j,k)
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
          !----------------------------------------------------------------------c
          !     here dp = difp / g = rho * dz, where difp is the layer pressure  c
          !     difference (in mb), g is the gravity constant, rho is air        c
          !     density, and dz is layer thickness (in cm). therefore gas mixing c
          !     ratio * dp = gas mass * dz. or we can call dp as the air mass    c
          !     path for a model layer.                                          c
          !     0.0102 = 1.02 * 0.01                                             c
          !     1mb = 100 pascal = 1000 dynes / cm2,                            c
          !     1.02 = (1000 dynes / cm2) / (980 cm / (second2)).              c
          !     pressg, surface pressure in unit pascal, so with 0.01 factor     c
          !----------------------------------------------------------------------c
          !
          dp(i,k)               =  0.0102 * pressg(j) * &
                                  (shtj(j,kp1) - shtj(j,k))
        end do ! loop 250
      end do ! loop 255
      do m = 1, ntile
        do i = il1g, il2g
          j = isun(i)
          itileg(i,m) = itile(j,m)
        end do ! i
      end do ! m
      !
      !----------------------------------------------------------------------c
      !     solar: 4 band for cloud, aerosol, and rayleigh,                  c
      !     20 + 15 (20) monochromatic calculations for gas and radiative    c
      !     transfer                                                         c
      !                                                                      c
      !     flxu:   all sky sw upward flux.                                  c
      !     flxd:   all sky sw downward flux.                                c
      !     fsg:    downward flux absorbed by ground.                        c
      !     fsd:    direct downward flux at the surface.                     c
      !     fsf:    diffuse downward flux at the surface.                    c
      !     fsv:    visible downward flux at the surface.                    c
      !     fsi:    near infrared downward flux at the surface.              c
      !     par:    photosynthetic active radiation.                         c
      !     albpla: planetary albedo.                                        c
      !     fsr:    reflected all-sky solar flux at top.                     c
      !     fsrc:   reflected clear-sky solar flux at top.                   c
      !     fsamoon:absorbed all-sky solar flux in moon layer.               c
      !     csb:    net clear sky flux at surface.                           c
      !     csd:    direct clear sky flux at surface.                        c
      !     csf:    diffuse clear sky flux at surface.                       c
      !     csdb:   clear sky direct downward at the surface for each band.  c
      !     csfb:   clear sky diffuse downward at the surface for each band. c
      !     fsdb:   all sky direct downward at the surface for each band.    c
      !     fsfb:   all sky diffuse downward at the surface for each band.   c
      !     fssb:   all sky downward at the surface for each band.           c
      !     fsscb:  clear sky downward at the surface for each band.         c

      !     flxut:  tiled all sky sw upward flux.                            c
      !     flxdt:  tiled all sky sw downward flux.                          c
      !     fsgt:   tiled downward flux absorbed by ground.                  c
      !     fsdt:   tiled direct downward flux at the surface.               c
      !     fsft:   tiled diffuse downward flux at the surface.              c
      !     fsvt:   tiled visible downward flux at the surface.              c
      !     fsit:   tiled near infrared downward flux at the surface.        c
      !     csbt:   tiled net clear sky flux at surface.                     c
      !     csdt:   tiled direct clear sky flux at surface.                  c
      !     csft:   tiled diffuse clear sky flux at surface.                 c
      !     csdbt:  tiled clear sky direct downward at the surface           c
      !             for each band.                                           c
      !     csfbt:  tiled clear sky diffuse downward at the surface          c
      !             for each band.                                           c
      !     fsdbt:  tiled all sky direct downward at the surface             c
      !             for each band.                                           c
      !     fsfbt:  tiled all sky diffuse downward at the surface            c
      !             for each band.                                           c
      !     fssbt:  tiled all sky downward at the surface for each band.     c
      !     fsscbt: tiled clear sky downward at the surface for each band.   c
      !----------------------------------------------------------------------c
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
        !----------------------------------------------------------------------c
        !     scaling aerosol optical properties. taua is aerosol optical depthc
        !----------------------------------------------------------------------c
        !
        do k = 1, lay
          do i = il1g, il2g
            j = isun(i)
            x1            =  vstau(j,k,ib)
            taua(i,k)     =  exta(j,k,ib) * dp(i,k) + x1

            x2            =  x1 * vsssa(j,k,ib)
            tauoma(i,k)   =  exoma(j,k,ib) * dp(i,k) + x2

            x3            =  x2 * vsg(j,k,ib)
            tauomga(i,k)  =  exomga(j,k,ib) * dp(i,k) + x3

            f1(i,k)       =  fa(j,k,ib) * dp(i,k) + x3 * vsg(j,k,ib)
            !
          end do
        end do
        !
        !----------------------------------------------------------------------c
        !     raylei, near-ir rayleigh scattering, it is independent of ig.    c
        !     reusing a1(i,1) for moon layer attenuation                       c
        !----------------------------------------------------------------------c
        !
        if (ib /= 1) then
          call raylei (taur, ib, dp, il1g, il2g, ilg, lay)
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
            !          * randomly select a subcolumn upon which to perform
            !          * radiative transfer for this timestep and integration point.
            !
            call kissvec(iseedrow(1,1),iseedrow(1,2), &
                         iseedrow(1,3),iseedrow(1,4), &
                         ran_num,il1,il2,ilg)

            do i = il1, il2
              ind1 = floor(ran_num(i) * real(ncldy(i))) + 1
              if (ind1 > ncldy(i)) ind1 = ncldy(i)
              if (ind1 < 1)        ind1 = 1
              ran_index(i) = ind1
              if (iradforce /= 0) then ! radiative forcing on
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
                lwc(i,k)     = clw_sub(i,k,ind1)
                iwc(i,k)     = cic_sub(i,k,ind1)
                rel(i,k)     = rel_sub(i,k,ind1)
                rei(i,k)     = rei_sub(i,k,ind1)
                if (lwc(i,k) * dz(i,k) > cldwatmin .or. &
                    iwc(i,k) * dz(i,k) > cldwatmin) then
                  cf_mcica(i,k) = 1.0
                else
                  cf_mcica(i,k) = 0.0
                end if
              end do          ! k
            end do             ! i
            !----------------------------------------------------------------------c
            ! compute nct and maxc for the selected subcolumns.                    c
            !----------------------------------------------------------------------c
            do i = il1,il2
              nct(i)       = lev
              tmp_count(i) = 0
            end do             ! i

            maxc = lev

            do k = 1, lay
              do i = il1, il2
                if (cf_mcica(i,k) > cut) then
                  tmp_count(i) = tmp_count(i) + 1
                end if
                if (tmp_count(i) == 1) then
                  nct(i) = k
                  tmp_count(i) = tmp_count(i) + 1
                end if
              end do          ! i
            end do             ! k

            do i = il1, il2
              maxc =  min (nct(i), maxc)
            end do
            !
            !----------------------------------------------------------------------c
            ! compute the shortwave cloud properties for this wavelength band
            ! and cloudy sub-column
            !----------------------------------------------------------------------c
            !
            call sw_cld_props4(cldg, taucsg, tauomc, tauomgc, f2, & ! output
                               wrkag,wrkbg, & ! output
                               dz, cf_mcica, lwc, iwc, rel, rei, & ! input
                               taua, tauoma, tauomga, f1, anu, & ! input
                               cldt, rmug, eta, isun, & ! input
                               mcica, cut, lengath, il1, il2, ilg, lay, ib) ! control
            !
            do k = 1, ntile
              do i = il1g, il2g
                j = isun(i)
                albsurt(i,k) = salbtl(j,k,ib)
                csalgt (i,k) = csaltl(j,k,ib)
              end do
            end do
            !
            do i = il1g, il2g
              nctg(i)   =  nct(isun(i))
            end do
            !
            if (.not. gh) then ! perform integration over these ig values

              if (ib == 1) then
                !
                !----------------------------------------------------------------------c
                !     raylev, visible rayleigh scattering, it is dependant on ig.      c
                !----------------------------------------------------------------------c
                !
                call raylev2(taur, ig, dp, a1(1,3), il1g, il2g, ilg, lay)
                !
                !----------------------------------------------------------------------c
                !     solar attenuation above the model top lay. only apply to band    c
                !     one for o3 and o2. this is true only for model top level above   c
                !     about 1 mb, water vapor contribution is small.                   c
                !----------------------------------------------------------------------c
                !
                call sattenu6(a1, ib, ig, rmug, o3topg, co2g, ch4g, o2g, &
                              pfullg, a1g(1,12), dt, a1(1,5), inptg, gh, &
                              il1g, il2g, ilg)
              else
                do i = il1g, il2g
                  a1(i,1)           =  1.0
                end do ! loop 320
              end if
              !
              !----------------------------------------------------------------------c
              !     downward flux above 1 mb, further flux attenuation factor for    c
              !     the lower region                                                 c
              !----------------------------------------------------------------------c
              !
              if (lev1 > 1) then
                call strandn3(trant, bs, a1, rmug, dp, dt, o3g, o2g, &
                              a1(1,3),itileg, &
                              ib, ig, lev1, il1g, il2g, ilg, lay, lev, &
                              ntile)
              else
                do i = il1g, il2g
                  bs(i)             =  a1(i,1)
                end do ! loop 330
              end if
              !
              call gasopts5(taug, gw, dp, ib, ig, o3g, qg, co2g, ch4g, o2g, &
                            inptmg, mcont, omci, dt, a1(1,3), lev1, gh, &
                            il1g, il2g, ilg, lay)
              !
              call swtran_mcica(reflt, trant, itileg, &
                                cumdtr, bs, taua, taur, taug, &
                                tauoma, tauomga, f1, f2, taucsg, &
                                tauomc, tauomgc, cldg, &
                                rmug, c1, c2, albsurt, csalgt, nctg, &
                                cut, lev1, il1g, il2g, ilg, lay, lev, &
                                ntile)
              !
              if (lev1 > 1) then
                call stranup3(reflt, itileg, dp, dt, o3g, o2g, ib, ig, &
                              lev1, il1g, il2g, ilg, lay, lev, ntile)
              end if
              !
              !----------------------------------------------------------------------c
              ! compute the gridbox mean refl and tran using reflt, trant and the    c
              ! fraction covered by each tile.                                       c
              !----------------------------------------------------------------------c
              !
              refl(il1:il2,1:2,1:lev) = 0.0
              tran(il1:il2,1:2,1:lev) = 0.0

              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    j = isun(i)
                    if (itileg(i,m) > 0) then
                      refl(i,1,k) = refl(i,1,k) &
                                    + reflt(i,m,1,k) * farel(j,m)
                      refl(i,2,k) = refl(i,2,k) &
                                    + reflt(i,m,2,k) * farel(j,m)
                      tran(i,1,k) = tran(i,1,k) &
                                    + trant(i,m,1,k) * farel(j,m)
                      tran(i,2,k) = tran(i,2,k) &
                                    + trant(i,m,2,k) * farel(j,m)
                    end if
                  end do ! i
                end do ! m
              end do ! k

              !         * for the total sky fluxes weight the clear and cloudy sky
              !         * fluxes by the total vertically projected cloud fraction.
              !
              do k = 1, lev
                do i = il1g, il2g
                  j = isun(i)
                  if (cldt(j) < 1.0) then
                    refl(i,2,k) = (1.0 - cldt(j)) * refl(i,1,k) + &
                                  cldt(j)  * refl(i,2,k)
                    tran(i,2,k) = (1.0 - cldt(j)) * tran(i,1,k) + &
                                  cldt(j)  * tran(i,2,k)
                  end if
                end do ! i
              end do ! k
              !
              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    j = isun(i)
                    if (itileg(i,m) > 0) then
                      if (cldt(j) < 1.0) then
                        reflt(i,m,2,k) = (1.0 - cldt(j)) * reflt(i,m,1,k) &
                                         + cldt(j) * reflt(i,m,2,k)
                        trant(i,m,2,k) = (1.0 - cldt(j)) * trant(i,m,1,k) &
                                         + cldt(j) * trant(i,m,2,k)
                      end if
                    end if
                  end do ! i
                end do ! m
              end do ! k
              !
              !----------------------------------------------------------------------c
              !     gather back the required fields                                  c
              !----------------------------------------------------------------------c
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
                x                 =  (1.0 - cldt(j)) * cumdtr(i,1,lev) + &
                                    cldt(j) * cumdtr(i,2,lev)
                a1(i,2)             =  rgw * rmu(j)
                wrka(j,ib)          =  wrka(j,ib) + wrkag(i) * www/real(kgs(ib))
                wrkb(j,ib)          =  wrkb(j,ib) + wrkbg(i) * www/real(kgs(ib))
                fsd(j)              =  fsd(j) + x * bs(i) * a1(i,2)
                fsr(j)          =  fsr (j) + refl(i,2,1) * a1(i,1) * a1(i,2)
                fsrc(j)         =  fsrc(j) + refl(i,1,1) * a1(i,1) * a1(i,2)
                csb(j)              =  csb(j) + (tran(i,1,lev) - &
                                      refl(i,1,lev)) * a1(i,2)
                !
                csd(j)              =  csd(j) + &
                                      cumdtr(i,1,lev) * bs(i) * a1(i,2)
                csf(j)              =  csf(j) + tran(i,1,lev) * a1(i,2)
                flxu(i,1)           =  flxu(i,1) + refl(i,2,1) * a1(i,2)
                flxd(i,1)           =  flxd(i,1) + tran(i,2,1) * a1(i,2)
                !
                fsdb(j,ib)          =  fsdb(j,ib) + x * bs(i) * a1(i,2)
                fssb(j,ib)          =  fssb(j,ib) + tran(i,2,lev) * a1(i,2)
                csdb(j,ib)          =  csdb(j,ib) + &
                                      cumdtr(i,1,lev) * bs(i) * a1(i,2)
                fsscb(j,ib)         =  fsscb(j,ib) + tran(i,1,lev) * a1(i,2)
              end do ! loop 350

              if (irad_flux_profs /= 0) then
                do i = il1g, il2g
                  j = isun(i)
                  a1(i,2) =  rgw * rmu(j)
                  ! top of atmosphere
                  fscu(j,1) = fscu(j,1) + refl(i,1,1) * a1(i,1) * a1(i,2)
                  fscd(j,1) = fscd(j,1) + a1(i,2)
                  fsau(j,1) = fsau(j,1) + refl(i,2,1) * a1(i,1) * a1(i,2)
                  fsad(j,1) = fsad(j,1) + a1(i,2)
                  ! top of model
                  fscu(j,2) = fscu(j,2) + refl(i,1,1) * a1(i,2)
                  fscd(j,2) = fscd(j,2) + tran(i,1,1) * a1(i,2)
                end do ! i
              end if ! irad_flux_profs

              !
              !----------------------------------------------------------------------c
              !     heating rate calculation, for stability in calculation, each ig  c
              !     is done separately. heating rate in (k / sec),                   c
              !----------------------------------------------------------------------c
              !
              do k = 1, lay
                kp1 = k + 1
                do i = il1g, il2g
                  j = isun(i)
                  flxu(i,kp1)       =  flxu(i,kp1) + refl(i,2,kp1) * a1(i,2)
                  flxd(i,kp1)       =  flxd(i,kp1) + tran(i,2,kp1) * a1(i,2)
                  !
                  !             * for non-mam applications, calculate heating rate in
                  !             * usual manner.
                  !
                  if (imam == 0) then
                    dfnet          = (tran(i,2,k) - tran(i,2,kp1) - &
                                     refl(i,2,k) + refl(i,2,kp1)) * &
                                     a1(i,2)
                    hrs(j,k)       =  hrs(j,k) + hrcoef * max(dfnet,0.) / &
                                     dp(i,k)
                    dfnetc         = (tran(i,1,k) - tran(i,1,kp1) - &
                                     refl(i,1,k) + refl(i,1,kp1)) * &
                                     a1(i,2)
                    hrsc(j,k)      =  hrsc(j,k) + hrcoef * max(dfnetc,0.) / &
                                     dp(i,k)
                  end if
                  !
                  if (irad_flux_profs /= 0) then
                    fscu(j,kp1 + 1) = fscu(j,kp1 + 1) + refl(i,1,kp1) * a1(i,2)
                    fscd(j,kp1 + 1) = fscd(j,kp1 + 1) + tran(i,1,kp1) * a1(i,2)
                  end if

                end do ! loop 370
              end do ! loop 375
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
              !----------------------------------------------------------------------c
              !     fsamoon is the energy absorbed between toa and model top level.  c
              !     a1(i,4) is the adjustment for upward flux from model top level   c
              !     to toa used for planetary albedo                                 c
              !----------------------------------------------------------------------c
              !
              if (ib == 1) then
                do i = il1g, il2g
                  j = isun(i)
                  x                 = (1.0 - a1(i,1)) * a1(i,2)
                  fsamoon(j)        =  fsamoon(j) + x * (1.0 + refl(i,2,1))
                  a1(i,4)           =  a1(i,4) - x * refl(i,2,1)
                end do ! loop 380
              end if
              if (imam /= 0) then
                !
                !----------------------------------------------------------------------c
                !     separate the heating rate for each gas for mam project           c
                !     since the interaction between each gases, the heating rate could c
                !     not be exactly separated. for main k intervals, hrso3 are        c
                !     obtained for each k of visible band                              c
                !                                                                      c
                !     o3(1), o2(1),  50000 - 42000 (cm-1)                              c
                !     o3(2),         42000 - 37400                                     c
                !     o3(3),         37400 - 35700                                     c
                !     o3(4),         35700 - 34000                                     c
                !     o3(5),         34000 - 32185                                     c
                !     o3(6),         32185 - 30300                                     c
                !     o3(7),         30300 - 25000                                     c
                !     o3(8),         25000 - 20000                                     c
                !     o3(9),  o2(2), 20000 - 14500 -> h2o is set to 0 above 100 mb     c
                !     h2o(1), o2(2), 8400 - 14500  -> below it h2o and o3 are combined c
                !     h2o(2), co2,   4200 - 8400                                       c
                !     h2o(3), co2,   8400 - 2500                                       c
                !     hrsco2 + hrlco2(1) (in longwave) are 4.3 um co2 band             c
                !     hrsch4         8400 - 2500  only consider that in gh             c
                !----------------------------------------------------------------------c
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
                      hrso3(j,k,l)    =  hrcoef * max(dfnet,0.) / dp(i,k)
                    end do
                  end do
                  !
                  if (ig == 1) then
                    !
                    !----------------------------------------------------------------------c
                    !     separate the o2 heating out above 1 mb                           c
                    !----------------------------------------------------------------------c
                    !
                    do i = il1g, il2g
                      tau             = (0.511e-04 - 0.881e-05 * a1(i,3)) * &
                                        o2(i,1) * a1g(1,12)
                      tran(i,2,1)     =  exp( - tau / rmug(i))
                    end do
                    !
                    do k = 1, lev1 + 1
                      kp1 = k + 1
                      do i = il1g, il2g
                        tau           = (0.511e-04 - 0.881e-05 * a1(i,3)) * &
                                        o2(i,k) * dp(i,k)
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
                        x             =  hrcoef * max(dfnet,0.) / dp(i,k)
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
                                        hrcoef * max(dfnet,0.) / dp(i,k)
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
                        !----------------------------------------------------------------------c
                        !     zero the h2o above 100 mb for non-lte consideration              c
                        !----------------------------------------------------------------------c
                        !
                        if (pfull(i,k) > 100.0) then
                          hrsh2o(j,k,1) &
                            =  hrsh2o(j,k,1) + &
                                hrcoef * max(dfnet,0.) / dp(i,k)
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
                                        hrcoef * max(dfnet,0.) / dp(i,k)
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
                                        hrcoef * max(dfnet,0.) / dp(i,k)
                    end do
                  end do
                end if
              end if
              !
            else if (gh) then ! perform integration over these ig points
              !
              !----------------------------------------------------------------------c
              !     in accumulated space with interval close to 1, the extinction    c
              !     coefficients is extremely large, the calculation process can be  c
              !     simplified by ignoring scattering, reflection, cloud and aerosol.c
              !----------------------------------------------------------------------c
              !
              call sattenu6(a1, ib, ig, rmug, o3topg, co2g, ch4g, o2g, &
                            pfullg, a1g(1,12), dt, a1(1,5), inptg, gh, &
                            il1g, il2g, ilg)
              !
              call strandngh4(trant, itileg, &
                              gwgh, a1, taua, tauoma, taucsg, tauomc, &
                              cldg, rmug, dp, o3g, qg, co2g, ch4g, o2g, ib, &
                              ig, inptg, omci, dt, lev1, gh, cut, &
                              il1g, il2g, ilg, lay, lev, ntile)
              !
              !----------------------------------------------------------------------c
              ! compute the gridbox mean refl and tran using reflt, trant and the    c
              ! fraction covered by each tile.                                       c
              !----------------------------------------------------------------------c
              !
              refl(il1:il2,1:2,1:lev) = 0.0
              tran(il1:il2,1:2,1:lev) = 0.0

              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    j = isun(i)
                    if (itileg(i,m) > 0) then
                      tran(i,1,k) = tran(i,1,k) &
                                    + trant(i,m,1,k) * farel(j,m)
                      tran(i,2,k) = tran(i,2,k) &
                                    + trant(i,m,2,k) * farel(j,m)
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
                  j = isun(i)
                  if (cldt(j) < 1.0) then
                    tran(i,2,k) = (1.0 - cldt(j)) * tran(i,1,k) + &
                                  cldt(j)  * tran(i,2,k)
                  end if
                end do ! i
              end do ! k
              !
              do k = 1, lev
                do m = 1, ntile
                  do i = il1g, il2g
                    j = isun(i)
                    if (itileg(i,m) > 0) then
                      if (cldt(j) < 1.0) then
                        trant(i,m,2,k) = (1.0 - cldt(j)) * trant(i,m,1,k) &
                                         + cldt(j) * trant(i,m,2,k)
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
                a1(i,2)             =  rgw * rmu(j)
                csb(j)              =  csb(j) + tran(i,1,lev) * a1(i,2)
                !
                fsamoon(j)          =  fsamoon(j) + &
                                      a1(i,2) * (1.0 - tran(i,2,1))
                flxd(i,1)           =  flxd(i,1) + a1(i,2) * tran(i,2,1)
                !
              end do ! loop 430

              if (irad_flux_profs /= 0) then
                do i = il1g, il2g
                  j = isun(i)
                  a1(i,2) =  rgw * rmu(j)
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
                  !         * for non-mam applications, calculate heating rate in
                  !         * usual manner.
                  !
                  if (imam == 0) then
                    dfnet             =  tran(i,2,k) - tran(i,2,kp1)
                    hrs(j,k)          =  hrs(j,k) + hrcoef * a1(i,2) * &
                                        max(dfnet,0.) / dp(i,k)
                    dfnetc            =  tran(i,1,k) - tran(i,1,kp1)
                    hrsc(j,k)         =  hrsc(j,k) + hrcoef * a1(i,2) * &
                                        max(dfnetc,0.) / dp(i,k)
                  end if
                  !
                  if (irad_flux_profs /= 0) then
                    fscd(j,kp1 + 1) = fscd(j,kp1 + 1) + tran(i,1,kp1) * a1(i,2)
                  end if

                end do ! loop 440
              end do ! loop 445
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
              if (imam /= 0) then
                !
                !----------------------------------------------------------------------c
                !     calculations of heating rates for each separate gases            c
                !----------------------------------------------------------------------c
                !
                if (ib == 1) then
                  l = 4 - ig
                  do k = 1, lay
                    kp1 = k + 1
                    do i = il1g, il2g
                      j = isun(i)
                      dfnet           =  tran(i,2,k) - tran(i,2,kp1)
                      hrso3(j,k,l)    =  hrcoef * a1(i,2) * dfnet / dp(i,k)
                    end do
                  end do
                  !
                  if (ig == 3) then
                    !
                    !----------------------------------------------------------------------c
                    !     at ib = 1, ig = 3, o2 and o3 heating rate are combined, followingc
                    !     calculation for o3 heating rate only, then using (o3 + o2) - o3  c
                    !     to get o2 heating, the results for each gas could not be aacuate c
                    !     below 1 mb since the strong overlpap of two gases                c
                    !----------------------------------------------------------------------c
                    !
                    do i = il1g, il2g
                      tau             =  1.02 * (47069.96875 * o3topg(i) + &
                                        0.792006e-01 * o2(i,1)) * a1g(i,12)
                      tran(i,2,1)     =  exp( - tau / rmug(i))
                    end do
                    !
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        tau           =  47069.96875 * o3g(i,k) * dp(i,k) + &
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
                        x             =  hrcoef * a1(i,2) * dfnet / dp(i,k)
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
                        !----------------------------------------------------------------------c
                        !     zero the h2o above 100 mb for non-lte consideration              c
                        !----------------------------------------------------------------------c
                        !
                        if (pfull(i,k) > 100.) then
                          dfnet       =  tran(i,2,k) - tran(i,2,kp1)
                          hrsh2o(j,k,1) &
                            =  hrsh2o(j,k,1) + hrcoef * a1(i,2) * &
                                dfnet / dp(i,k)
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
                                        dfnet / dp(i,k)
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
                                        dfnet / dp(i,k)
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsco2(j,k)   =  hrsco2(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dp(i,k)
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
                                        dfnet / dp(i,k)
                      end do
                    end do
                  else if (ig == 4) then
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsch4(j,k)   =  hrsch4(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dp(i,k)
                      end do
                    end do
                  else
                    do k = 1, lay
                      kp1 = k + 1
                      do i = il1g, il2g
                        j = isun(i)
                        dfnet         =  tran(i,2,k) - tran(i,2,kp1)
                        hrsco2(j,k)   =  hrsco2(j,k) + hrcoef * a1(i,2) * &
                                        dfnet / dp(i,k)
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
      !----------------------------------------------------------------------c
      !     gather back required field. for planetary albedo the incoming    c
      !     energy of 11.9096 * fracs is totally absorbed in longwave part   c
      !----------------------------------------------------------------------c
      !
      rsolarc = rrsq * solarc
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
      if (irad_flux_profs /= 0) then
        do k = 1, lev
          do i = il1g, il2g
            j = isun(i)
            fsau(j,k + 1) = flxu(i,k)
            fsad(j,k + 1) = flxd(i,k)
          end do ! i
        end do ! k
      end if

      if (imam /= 0) then
        !
        !----------------------------------------------------------------------c
        !     add the heating rate for each gas together                       c
        !----------------------------------------------------------------------c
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
      end if ! imam
    end if
  end if
  !     (lcsw)
  !
  !----------------------------------------------------------------------c
  !     longwave: 9 band for cloud, aerosol, continuum, and planck.      c
  !     24+22 monochromatic calculations for gas and radiative transfer  c
  !                                                                      c
  !     flxu: all sky lw upward flux.                                    c
  !     flxd: all sky lw downward flux.                                  c
  !     fdl:  down lw flux received at the ground.                       c
  !     fdlc: down clear-sky lw flux received at the ground.             c
  !     flg:  net  lw flux received at the ground.                       c
  !     olr:    all-sky upward l/w flux at the top.                      c
  !     olrc:   clear-sky upward l/w flux at the top.                    c
  !     flamoon:absorbed all-sky lw flux in moon layer.                  c
  !     clb:  net clear sky downward flux at the surface.                c
  !
  !     flxut: tiled all sky lw upward flux.                             c
  !     flxtd: tiled all sky lw downward flux.                           c
  !     fdlt:  tiled down lw flux received at the ground.                c
  !     fdlct: tiled down clear-sky lw flux received at the ground.      c
  !     flgt:  tiled net  lw flux received at the ground.                c
  !     clbt:  tiled net clear sky downward flux at the surface.         c
  !----------------------------------------------------------------------c
  !
  if (lclw) then
    !
    !----------------------------------------------------------------------c
    !     convert from specific humidity to mixing ratio (bounded) and     c
    !     bound temperature for planck calculation.                        c
    !----------------------------------------------------------------------c
    !
    do k = 1, lay
      kp1 = k + 1
      do i = il1, il2
        !
        !----------------------------------------------------------------------c
        !     convert from specific humidity to mixing ratio.                  c
        !----------------------------------------------------------------------c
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

        dp(i,k)               =  0.0102 * pressg(i) * &
                                (shtj(i,kp1) - shtj(i,k))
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
    !----------------------------------------------------------------------c
    !     determination of the interpretation points in the ratio of co2   c
    !     to water vapor for tlinehc. reuse the space of pg for dir        c
    !     and reuse tauomc as a work array                                 c
    !----------------------------------------------------------------------c
    !
    call preintr3 (inpr, pg, qg, co2, tauomc, il1, il2, ilg, lay)
    !
    icolumn = 1

    do ib = 1, nbl
      !
      !----------------------------------------------------------------------c
      !     using c1 space for slwf which is the input solar energy in the   c
      !     infrared region. total 11.9096 w / m2 from standard             c
      !     calculation                                                      c
      !     scaling cloud optical properties for ir scattering calculation   c
      !----------------------------------------------------------------------c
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
          taua(i,k)             =  absa(i,k,ib) * dp(i,k) + &
                                  vsabs(i,k,ib)
        end do
      end do
      !
      !----------------------------------------------------------------------c
      !    reusing space o3g for dbf                                         c
      !----------------------------------------------------------------------c
      !
      call planck3(bf, bst, urbf, a1(1,2), a1(1,3), o3g, tf_clip,gttl, &
                   ib, itile, &
                   il1, il2, ilg, lay, lev, ntile)
      
      if(l_zero_lwsrc) then ! zero the thermal source
          bf      = 0.0
          bst     = 0.0
          urbf    = 0.0
          a1(:,2) = 0.0
          a1(:,3) = 0.0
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
          call kissvec(iseedrow(1,1),iseedrow(1,2), &
                       iseedrow(1,3),iseedrow(1,4), &
                       ran_num,il1,il2,ilg)

          do i = il1, il2
            ind1 = floor(ran_num(i) * real(ncldy(i))) + 1
            if (ind1 > ncldy(i)) ind1 = ncldy(i)
            if (ind1 < 1)        ind1 = 1
            ran_index(i) = ind1
            if (iradforce /= 0) then ! radiative forcing on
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
              lwc(i,k) = clw_sub(i,k,ind1)
              iwc(i,k) = cic_sub(i,k,ind1)
              rel(i,k) = rel_sub(i,k,ind1)
              rei(i,k) = rei_sub(i,k,ind1)
              if (lwc(i,k) * dz(i,k) > cldwatmin .or. &
                  iwc(i,k) * dz(i,k) > cldwatmin) then
                cf_mcica(i,k) = 1.0
              else
                cf_mcica(i,k) = 0.0
              end if
            end do        ! k
          end do           ! i
          !----------------------------------------------------------------------c
          ! compute nct and maxc for the selected subcolumns.                    c
          !----------------------------------------------------------------------c
          do i = il1,il2
            nct(i)       = lev
            tmp_count(i) = 0
          end do            ! i

          maxc = lev

          do k = 1, lay
            do i = il1, il2
              if (cf_mcica(i,k) > cut) then
                tmp_count(i) = tmp_count(i) + 1
              end if
              if (tmp_count(i) == 1) then
                nct(i) = k
                tmp_count(i) = tmp_count(i) + 1
              end if
            end do         ! i
          end do            ! k

          do i = il1, il2
            maxc =  min (nct(i), maxc)
          end do
          !
          !          * compute the longwave cloud properties for this
          !          * wavelength band.
          !
          call lw_cld_props3(cldg, tauci, omci, gci, f2, & ! output
                             dz, cf_mcica, lwc, iwc, rel, rei, & ! input
                             cut, uu3, il1, il2, ilg, lay, ib) ! control
          !
          if (.not. gh) then      ! perform integration over these ig values
            !
            call gasoptl7(taug, gw, dp, ib, ig, o3, qg, co2, ch4, an2o, &
                          f11, f12, f113, f114, inpr, inptm, mcont, pg, &
                          dip, dt, lev1, gh, il1, il2, ilg, lay)
            !
            call lwtran_mcica2(reflt, trant, &
                               c1, tauci, omci, gci, f2, taua, &
                               taug, bf, bst, urbf, o3g, em0tl, &
                               cldg, nct, lev1, cut, maxc, &
                               itile, &
                               il1, il2, ilg, lay, lev, &
                               ntile)

            !
            !----------------------------------------------------------------------c
            ! compute the gridbox mean refl and tran using reflt, trant and the    c
            ! fraction covered by each tile.                                       c
            !----------------------------------------------------------------------c
            !
            refl(il1:il2,1:2,1:lev) = 0.0
            tran(il1:il2,1:2,1:lev) = 0.0
            do k = 1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    tran(i,1,k) = tran(i,1,k) &
                                  + trant(i,m,1,k) * farel(i,m)
                    tran(i,2,k) = tran(i,2,k) &
                                  + trant(i,m,2,k) * farel(i,m)
                    refl(i,1,k) = refl(i,1,k) &
                                  + reflt(i,m,1,k) * farel(i,m)
                    refl(i,2,k) = refl(i,2,k) &
                                  + reflt(i,m,2,k) * farel(i,m)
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
                !         * for non-mam applications, calculate heating rate in
                !         * usual manner.
                !
                if (imam == 0) then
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

                if (irad_flux_profs /= 0) then
                  flcu(i,kp1) = flcu(i,kp1) + refl(i,1,k) * pgw
                  flcd(i,kp1) = flcd(i,kp1) + tran(i,1,k) * pgw
                end if

              end do ! loop 600
            end do ! loop 650
            !
            do i = il1, il2
              flxu(i,lev)         =  flxu(i,lev) + refl(i,2,lev) * pgw
              flxd(i,lev)         =  flxd(i,lev) + tran(i,2,lev) * pgw

              if (irad_flux_profs /= 0) then
                flcu(i,lev + 1) = flcu(i,lev + 1) + refl(i,1,lev) * pgw
                flcd(i,lev + 1) = flcd(i,lev + 1) + tran(i,1,lev) * pgw
              end if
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
            !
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
                  !
                  if (irad_flux_profs /= 0) then
                    flcu(i,kp1) = flcu(i,kp1) + refl(i,1,lev1) * pgw
                    flcd(i,kp1) = flcd(i,kp1) + c1(i) * pgw
                  end if

                end do ! loop 670
              end do ! loop 680
            end if
            if (irad_flux_profs /= 0) then
              do i = il1, il2
                ! top of atmosphere
                flcu(i,1) = flcu(i,1) + refl(i,1,lev1) * pgw
                flcd(i,1) = flcd(i,1) + c1(i) * pgw
                flau(i,1) = flau(i,1) + refl(i,2,lev1) * pgw
                flad(i,1) = flad(i,1) + c1(i) * pgw
              end do ! i
            end if

            if (imam /= 0) then
              !
              !----------------------------------------------------------------------c
              !     separate the cooling rate for each gas for mam project           c
              !     since the interaction between each gases, the heating rate could c
              !     not be exactly separated. for main k intervals, hrso3 are        c
              !     obtained for each k of visible band                              c
              !                                                                      c
              !     h2o(1), co2(1),    2500 - 2200 (cm-1) n2o is combined with co2   c
              !     h2o(2),            2200 - 1900        n2o is combined with h2o(2)c
              !     h2o(3),            1900 - 1400                                   c
              !     h2o(4), ch4, n2o,  1100 - 1400                                   c
              !     h2o(5), o3         980  - 1100                                   c
              !     h2o(6), co2(2),    800  - 980                                    c
              !     h2o(7), co2(2),    540  - 800                                    c
              !     h2o(8),            340  - 540                                    c
              !     h2o(9),            0    - 340                                    c
              !----------------------------------------------------------------------c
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
            !----------------------------------------------------------------------c
            !     consider the attenuation for the downward flux above the model   c
            !     top level. this is important to get the correct cooling rate. if c
            !     the model top level pressure is lower than 0.01. this is not     c
            !     necessary                                                        c
            !----------------------------------------------------------------------c
            !
            call lattenu6(a1, ib, ig, o3top, qg, co2, pfull, a1(1,12), &
                          dt, a1(1,5), inpt, il1, il2, ilg)
            !
            do i = il1, il2
              tran0             =  exp( - a1(i,1))
              !
              if (pfull(i,1) > 0.001) then
                x               =  max(a1(i,1), 1.e-10)
                ubeta0          =  1.6487213 * a1(i,3) / x
                epsd0           =  ubeta0 + 1.0
                if (abs(epsd0) > 0.001) then
                  c2(i)         =  c1(i) * tran0 + (bf(i,1) - a1(i,2) * &
                                  tran0) / epsd0
                else
                  c2(i)         =  c1(i) * tran0 + x * a1(i,2) * tran0
                end if
              else
                c2(i)           =  c1(i) * tran0
              end if
            end do ! loop 710
            !
            call lwtragh4(reflt, trant, &
                          c2, tauci, omci, taua, taug, &
                          bf, urbf, cldg, em0tl, bst, itile, cut, &
                          il1, il2, ilg, lay, lev, &
                          ntile)
            !
            !----------------------------------------------------------------------c
            ! compute the gridbox mean refl and tran using reflt, trant and the    c
            ! fraction covered by each tile.                                       c
            !----------------------------------------------------------------------c
            !
            refl(il1:il2,1:2,1:lev) = 0.0
            tran(il1:il2,1:2,1:lev) = 0.0

            do k = 1, lev
              do m = 1, ntile
                do i = il1, il2
                  if (itile(i,m) > 0) then
                    tran(i,1,k) = tran(i,1,k) &
                                  + trant(i,m,1,k) * farel(i,m)
                    tran(i,2,k) = tran(i,2,k) &
                                  + trant(i,m,2,k) * farel(i,m)
                    refl(i,1,k) = refl(i,1,k) &
                                  + reflt(i,m,1,k) * farel(i,m)
                    refl(i,2,k) = refl(i,2,k) &
                                  + reflt(i,m,2,k) * farel(i,m)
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
                flxu(i,k)       =  flxu(i,k) + refl(i,2,k) * pgw
                flxd(i,k)       =  flxd(i,k) + tran(i,2,k) * pgw
                if (irad_flux_profs /= 0) then
                  flcu(i,kp1) = flcu(i,kp1) + refl(i,1,k) * pgw
                  flcd(i,kp1) = flcd(i,kp1) + tran(i,1,k) * pgw
                end if
                !
                !         * for non-mam applications, calculate heating rate in
                !         * usual manner.
                !
                if (imam == 0) then
                  dfnet           =  tran(i,2,k) - tran(i,2,kp1) - &
                                    refl(i,2,k) + refl(i,2,kp1)
                  hrl(i,k)        =  hrl(i,k) + &
                                    hrcoef * dfnet / dp(i,k) * pgw

                  dfnetc          =  tran(i,1,k) - tran(i,1,kp1) - &
                                    refl(i,1,k) + refl(i,1,kp1)
                  hrlc(i,k)       =  hrlc(i,k) + &
                                    hrcoef * dfnetc / dp(i,k) * pgw
                end if
                !

              end do ! loop 730
            end do ! loop 740
            !
            !----------------------------------------------------------------------c
            ! compute the toa olr accounting for the presence of a "moon layer"    c
            ! with some assumed properties.  this must be consistent with what was c
            ! used for the downward flux between the toa and top of model.         c
            !----------------------------------------------------------------------c
            !

            do i = il1, il2
              tran0             =  exp( - a1(i,1))
              !
              if (pfull(i,1) > 0.001) then
                x               =  max(a1(i,1), 1.e-10)
                ubeta0          =  1.6487213 * a1(i,3) / x
                epsd0           =  ubeta0 - 1.0
                if (abs(epsd0) > 0.001) then
                  toa_olr(i,1)  =  refl(i,1,1) * tran0 &
                                  + (bf(i,1) * tran0 - a1(i,2))/epsd0
                  toa_olr(i,2)  =  refl(i,2,1) * tran0 &
                                  + (bf(i,1) * tran0 - a1(i,2))/epsd0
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
              if (irad_flux_profs /= 0) then
                flcu(i,lev + 1) = flcu(i,lev + 1) + refl(i,1,lev) * pgw
                flcd(i,lev + 1) = flcd(i,lev + 1) + tran(i,1,lev) * pgw
                flcu(i,1) = flcu(i,1) + toa_olr(i,1) * pgw
                flau(i,1) = flau(i,1) + toa_olr(i,2) * pgw
              end if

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
            do m = 1, ntile
              do i = il1, il2
                if (itile(i,m) > 0) then
                  flxut(i,m,lev) = flxut(i,m,lev) &
                                   + reflt(i,m,2,lev) * pgw
                  flxdt(i,m,lev) = flxdt(i,m,lev) &
                                   + trant(i,m,2,lev) * pgw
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
            if (imam /= 0) then
              !
              !----------------------------------------------------------------------c
              !     calculation of cooling rates for separate gases,                 c
              !----------------------------------------------------------------------c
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
                !----------------------------------------------------------------------c
                !     15 um band co2 and h2o are strongly overlapped. it is difficult  c
                !     to separate the cooling of them in the lower atmosphere, we put  c
                !     most cooling rate in h2o(7) below 100 mb (for all main k values),c
                !     and assume all cooling in the upper part are from co2 (for all   c
                !     minor k values).                                                 c
                !----------------------------------------------------------------------c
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

    if (imam /= 0) then
      !
      !----------------------------------------------------------------------c
      !     add the cooling rate for each gas together                       c
      !----------------------------------------------------------------------c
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
    end if ! imam
    !
    if (irad_flux_profs /= 0) then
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
end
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
