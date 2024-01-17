subroutine classt (tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
              thicec, thiceg, hcpc,   hcpg,   tctopc, tcbotc, tctopg, tcbotg, &
              gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g,   g12cs,  g12gs, &
              g23c,   g23g,   g23cs,  g23gs,  qfrezc, qfrezg, qmeltc, qmeltg, &
              evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, tcano,  tcans, &
              raican, snocan, raicns, snocns, chcap,  chcaps, tpondc, tpondg, &
              tpndcs, tpndgs, tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
              iterct, cdh,    cdm,    z0_momentum,    z0_heat, &
              qsens,  tflux,  qevap,  evap, &
              evppot, acond,  evapb,  gt,     qg, &
              st,     stda,    su,     sv,     sq,     srh, &
              gtbs, sfcubs, sfcvbs, ustarbs, &
              fsgv,   fsgs,   fsgg,   flgv,   flgs,   flgg, &
              hfsc,   hfss,   hfsg,   hevc,   hevs,   hevg,   hmfc,   hmfn, &
              htcc,   htcs,   htc,    qfcf,   qfcl,   drag,   wtable, ilmo, &
              ue,     hbl,    tac,    qac,    zrefm,  zrefh,  zdiagm, zdiagh, &
              vpd,    tadp,   rhoair, qswinv, qswini, qlwin,  uwind,  vwind, &
              ta,     qa,     padry,  fc,     fg,     fcs,    fgs,    rbcoef, &
              fsvf,   fsvfs,  pressg, vmod,   alvscn, alircn, alvsg,  alirg, &
              alvscs, alircs, alvssn, alirsn, alvsgc, alirgc, alvssc, alirsc, &
              trvscn, trircn, trvscs, trircs, rc,     rcs,    wtrg,   qlwavg, &
              frainc, fsnowc, fraics, fsnocs, cmassc, cmascs, disp,   disps, &
              zomlnc, zoelnc, zomlng, zoelng, zomlcs, zoelcs, zomlns, zoelns, &
              tbar,   thliq,  thice,  tpond,  zpond,  tbase,  tcan,   tsnow, &
              zsnow,  rhosno, wsnow,  thpor,  thlret, thlmin, thfc,   thlw, &
              trsnowc, trsnowg, alsno, fssb,  froot,  froots, &
              radj,   pcpr,   hcps,   tcs,    tsfsav, delz,   delzw,  zbotw, &
              ftemp,  fvap,   rib, &
              isand, &
              ailcg,          ailcgs,         fcanc,          fcancs, &
              co2conc,        co2i1cg,        co2i1cs,        co2i2cg, &
              co2i2cs,        coszs,          xdiffus,        slai, &
              ictem,          ictemmod,       rmatctem,       fcancmx, &
              l2max,          nol2pfts,       cfluxcg,        cfluxcs, &
              ancsveg,        ancgveg,        rmlcsveg,       rmlcgveg, &
              tcsnow, gsnow, &
              itc,    itcg,   itg,    ilg,    il1,il2,jl,n,   ic, &
              ig,     izref,  islfd,  nlandcs,nlandgs,nlandc, nlandg, nlandi, &
              nbs, isnoalb, vdragat, vdrbgat, vdrcgat, switch_gas_chem)
  !
  !     * aug 04/15 - m.lazare.   split froot into two arrays, for canopy
  !     *                         areas with and without snow.
  !     * jul 22/15 - d.verseghy. changes to tsolvc and tsolve calls.
  !     * feb 09/15 - d.verseghy. new version for gcm18 and class 3.6:
  !     *                         - revised calls to revised tprep for
  !     *                           initialization of srh and sldiag.
  !     *                         - input {thfc,thlw} (from classb) replace
  !     *                           work arrays {fieldsm,wiltsm}.
  !     *                         - calculation of new bare-soil fields
  !     *                           {gtbs,sfcubs,sfcvbs,ustarbs}.
  !     * sep 09/14 - d.verseghy/m.lazare. corrections to screen level
  !     *                         diagnostic calculations.
  !     * aug 19/13 - m.lazare.   remove calculation and references to
  !     *                         "QFLUX" (now done in classw).
  !     * jun 21/13 - m.lazare.   revised call to tprep to support adding
  !     *                         initialization of "GSNOW".
  !     * jun 10/13 - m.lazare/   add support for "ISNOALB" formulation.
  !     *             m.namazi.
  !     * nov 11/11 - m.lazare.   implement ctem (initialization of fields
  !     *                         near beginning and two revised calls to
  !     *                         tsolvc).
  !     * oct 12/11 - m.lazare.   removed "TSURF" (required change
  !     *                         to tprep initialization as well).
  !     * oct 07/11 - m.lazare.   - change qlwavg from an internal work
  !     *                           array to one passed out to the class
  !     *                           driver, to accomodate rpn.
  !     *                         - wind speed now passed in (possibly
  !     *                           containing gustiness factor) as "VMOD",
  !     *                           instead of calculating it locally.
  !     * oct 05/11 - m.lazare.   add calculation of srh (requires passing
  !     *                         in of pressg plus additional internal
  !     *                         work arrays).
  !     * apr 28/10 - d.verseghy. revise calculation of qg.
  !     * apr 28/10 - m.macdonald/d.verseghy. correct calculations of
  !     *                         crib, drag and vac for islfd=1.
  !     * apr 28/10 - e.chan/d/verseghy. correct calculations of st and
  !     *                         sq for islfd=0.
  !     * dec 21/09 - d.verseghy. correct bug in call to tsolvc in cs
  !     *                         subarea (call with fsnocs and raicns).
  !     * dec 07/09 - d.verseghy. add evap to tsolvc call.
  !     * jan 06/09 - d.verseghy. insert updates to htc and wtrg
  !     *                         bracketting loop 60; correct tpota,
  !     *                         zrsldm and zrsldh calculations; use
  !     *                         tpota in sldiag call; assume that ta is
  !     *                         adiabatic extrapolate to surface for
  !     *                         atmospheric models.
  !     * nov 03/08 - l.duarte    corrected call to tsolvc.
  !     * aug    08 - jp paquin   output ftemp, fvap and rib for gem
  !                               (implemented by l.duarte on oct 28/08)
  !     * feb 25/08 - d.verseghy. modifications reflecting changes
  !     *                         else where in code.
  !     * nov 24/06 - d.verseghy. remove call to tzthrm; make radj real.
  !     * aug 16/06 - d.verseghy. new calls to tsprep and tspost.
  !     * apr 13/06 - d.verseghy. separate ground and snow albedos for
  !     *                         open and canopy-covered areas.
  !     * mar 23/06 - d.verseghy. changes to add modelling of wsnow.
  !     * mar 21/06 - p.bartlett. pass additional variables to tprep.
  !     * oct 04/05 - d.verseghy. modifications to allow option of sub-
  !     *                         dividing third soil layer.
  !     * apr 12/05 - d.verseghy. various new fields; add call to new
  !     *                         subroutine tzthrm; move calculation
  !     *                         of cphchc into tsolvc.
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * aug 05/04 - y.delage/d.verseghy. new diagnostic variables
  !     *                         ilmo, ue and hbl.
  !     * nov 07/02 - y.delage/d.verseghy. calls to new diagnostic
  !     *                         subroutines "SLDIAG" and "DIASURF"
  !     *                         modifications to accommodate different
  !     *                         surface reference height conventions.
  !     * jul 31/02 - d.verseghy. move calculation of vegetation stomatal
  !     *                         resistance from tprep into aprep and
  !     *                         canalb; shortened class3 common block.
  !     * jul 23/02 - d.verseghy. move addition of air to canopy mass
  !     *                         into classa; shortened class4
  !     *                         common block.
  !     * mar 28/02 - d.verseghy. streamlined subroutine calls.
  !     * mar 22/02 - d.verseghy. move calculation of background soil
  !     *                         properties into "CLASSB"; add new
  !     *                         diagnostic variables "EVPPOT", "ACOND"
  !     *                         and "TSURF"; modify calculations of vac,
  !     *                         evapb and qg.
  !     * jan 18/02 - d.verseghy. changes to incorporate new bare soil
  !     *                         evaporation formulation.
  !     * apr 11/01 - m.lazare.   shortened "CLASS2" common block.
  !     * sep 19/00 - d.verseghy. pass vegetation-varying coefficients
  !     *                         to tprep for calculation of stomatal
  !     *                         resistance.
  !     * dec 16/99 - a.wu/d.verseghy. changes made to incorporate new soil
  !     *                              evaporation algorithms and new canopy
  !     *                              turbulent flux formulation.  modify
  !     *                              calculation of bulk richardson number
  !     *                              and canopy mass.
  !     * apr 15/99 - m.lazare.   correct screen-level calculation for winds
  !     *                         to hold at anemometer level (10m) instead
  !     *                         of screen level (2m).
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         changes related to variable soil depth
  !     *                         (moisture holding capacity) and depth-
  !     *                         varying soil properties.
  !     *                         also, apply upper bound on "RATFC1").
  !     * oct 11/96 - d.verseghy. class - version 2.6.
  !     *                         revise calculation of slthkef and
  !     *                         definition of zref for internal
  !     *                         consistency.
  !     * sep 27/96 - d.verseghy. fix bug in calculation of fluxes
  !     *                         between soil layers (present since
  !     *                         release of class version 2.5).
  !     * may 21/96 - k.abdella.  correct expression for zosclh (4 places).
  !     * jan 02/96 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics; also, pass in zref and
  !     *                         ilw through subroutine call.
  !     * aug 18/95 - d.verseghy. class - version 2.4.
  !     *                         revisions to allow for inhomogeneity
  !     *                         between soil layers and fractional
  !     *                         organic matter content.
  !     * dec 16/94 - d.verseghy. class - version 2.3.
  !     *                         add three new diagnostic fields
  !     *                         revise calculation of htcs, htc.
  !     * dec 06/94 - m.lazare. - pass "CFLUX" to tsolve instead of
  !     *                         "CLIMIT" in conjunction with changes
  !     *                         to that routine.
  !     *                       - revise calculation of "ZREF" to include
  !     *                         virtual temperature effects.
  !     *                       - revise calculation of "SLTHKEF".
  !     * nov 28/94 - m.lazare.   form drag "CDOM" modification removed.
  !     * nov 18/93 - d.verseghy. class - version 2.2.
  !     *                         local version with internal work arrays
  !     *                         hard-coded for use on pcs.
  !     * nov 05/93 - m.lazare.   add new diagnostic output field: drag.
  !     * jul 27/93 - d.verseghy/m.lazare. previous version classto.
  !
  use times_mod, only : delt
  use hydcon, only : tfrez, grav, cpres, sbc, vkc, vmin, &
                     hcpw, hcpice, rhow, rhoice, sphair
  use tsolve_mod, only : tsolve

  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(inout) :: nlandcs !<
  integer, intent(inout) :: nlandgs !<
  integer, intent(inout) :: nlandc !<
  integer, intent(inout) :: nlandg !<
  integer, intent(inout) :: nlandi !<
  integer, intent(in) :: n !<
  integer, intent(in) :: nbs   !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  integer, intent(in) :: isnoalb !<
  !
  integer, intent(in) :: itc !<
  integer, intent(in) :: itcg !<
  integer, intent(in) :: itg !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer, intent(in) :: ic !<
  integer, intent(in) :: ig !<
  integer, intent(in) :: izref !<
  integer, intent(in) :: islfd !<
  logical, intent(in) :: switch_gas_chem !<
  !
  !     * output fields.
  !
  real, intent(inout) :: tbarc (ilg,ig) !<
  real, intent(inout) :: tbarg (ilg,ig) !<
  real, intent(inout) :: tbarcs(ilg,ig) !<
  real, intent(inout) :: tbargs(ilg,ig) !<
  real, intent(inout) :: thliqc(ilg,ig) !<
  real, intent(inout) :: thliqg(ilg,ig) !<
  real, intent(inout) :: thicec(ilg,ig) !<
  real, intent(inout) :: thiceg(ilg,ig) !<
  real, intent(inout) :: hcpc  (ilg,ig) !<
  real, intent(inout) :: hcpg  (ilg,ig) !<
  real, intent(inout) :: tctopc(ilg,ig) !<
  real, intent(inout) :: tcbotc(ilg,ig) !<
  real, intent(inout) :: tctopg(ilg,ig) !<
  real, intent(inout) :: tcbotg(ilg,ig) !<
  real, intent(inout) :: htc   (ilg,ig) !<
  real, intent(inout) :: tsfsav(ilg,4) !<
  !
  real, intent(inout) :: gzeroc(ilg) !<
  real, intent(inout) :: gzerog(ilg) !<
  real, intent(inout) :: gzrocs(ilg) !<
  real, intent(inout) :: gzrogs(ilg) !<
  real, intent(inout) :: g12c  (ilg) !<
  real, intent(inout) :: g12g  (ilg) !<
  real, intent(inout) :: g12cs (ilg) !<
  real, intent(inout) :: g12gs (ilg) !<
  real, intent(inout) :: g23c  (ilg) !<
  real, intent(inout) :: g23g  (ilg) !<
  real, intent(inout) :: g23cs (ilg) !<
  real, intent(inout) :: g23gs (ilg) !<
  real, intent(inout) :: qfrezc(ilg) !<
  real, intent(inout) :: qfrezg(ilg) !<
  real, intent(inout) :: qmeltc(ilg) !<
  real, intent(inout) :: qmeltg(ilg) !<
  real, intent(inout) :: evapc (ilg) !<
  real, intent(inout) :: evapcg(ilg) !<
  real, intent(inout) :: evapg (ilg) !<
  real, intent(inout) :: evapcs(ilg) !<
  real, intent(inout) :: evpcsg(ilg) !<
  real, intent(inout) :: evapgs(ilg) !<
  real, intent(inout) :: tcano (ilg) !<
  real, intent(inout) :: tcans (ilg) !<
  real, intent(inout) :: raican(ilg) !<
  real, intent(inout) :: snocan(ilg) !<
  real, intent(inout) :: raicns(ilg) !<
  real, intent(inout) :: snocns(ilg) !<
  real, intent(inout) :: chcap (ilg) !<
  real, intent(inout) :: chcaps(ilg) !<
  real, intent(inout) :: tpondc(ilg) !<
  real, intent(inout) :: tpondg(ilg) !<
  real, intent(inout) :: tpndcs(ilg) !<
  real, intent(inout) :: tpndgs(ilg) !<
  real, intent(inout) :: tsnocs(ilg) !<
  real, intent(inout) :: tsnogs(ilg) !<
  real, intent(inout) :: wsnocs(ilg) !<
  real, intent(inout) :: wsnogs(ilg) !<
  real, intent(inout) :: rhoscs(ilg) !<
  real, intent(inout) :: rhosgs(ilg) !<
  !
  real, intent(inout) :: cdh   (ilg) !<
  real, intent(inout) :: cdm   (ilg) !<
  real, intent(inout) :: z0_momentum   (ilg) !<
  real, intent(inout) :: z0_heat   (ilg) !<
  real, intent(inout) :: qsens (ilg) !<
  real, intent(inout) :: tflux (ilg) !<
  real, intent(inout) :: qevap (ilg) !<
  real, intent(inout) :: evap  (ilg) !<
  real, intent(inout) :: evppot(ilg) !<
  real, intent(inout) :: acond (ilg) !<
  real, intent(inout) :: evapb (ilg) !<
  real, intent(inout) :: wtrg  (ilg) !<
  real, intent(inout) :: qlwavg(ilg) !<
  real, intent(inout) :: gt    (ilg) !<
  real, intent(inout) :: qg    (ilg) !<
  real, intent(inout) :: wtable(ilg) !<
  real, intent(inout) :: st    (ilg) !<
  real, intent(inout) :: stda    (ilg) !< surface dew point temperarture 
  real, intent(inout) :: su    (ilg) !<
  real, intent(inout) :: sv    (ilg) !<
  real, intent(inout) :: sq    (ilg) !<
  real, intent(inout) :: srh   (ilg) !<
  real, intent(inout) :: gtbs  (ilg) !<
  real, intent(inout) :: sfcubs(ilg) !<
  real, intent(inout) :: sfcvbs(ilg) !<
  real, intent(inout) :: ustarbs(ilg) !<
  real, intent(inout) :: fsgv  (ilg) !<
  real, intent(inout) :: fsgs  (ilg) !<
  real, intent(inout) :: fsgg  (ilg) !<
  real, intent(inout) :: flgv  (ilg) !<
  real, intent(inout) :: flgs  (ilg) !<
  real, intent(inout) :: flgg  (ilg) !<
  real, intent(inout) :: hfsc  (ilg) !<
  real, intent(inout) :: hfss  (ilg) !<
  real, intent(inout) :: hfsg  (ilg) !<
  real, intent(inout) :: hevc  (ilg) !<
  real, intent(inout) :: hevs  (ilg) !<
  real, intent(inout) :: hevg  (ilg) !<
  real, intent(inout) :: hmfc  (ilg) !<
  real, intent(inout) :: hmfn  (ilg) !<
  real, intent(inout) :: htcc  (ilg) !<
  real, intent(inout) :: htcs  (ilg) !<
  real, intent(inout) :: drag  (ilg) !<
  real, intent(inout) :: ilmo  (ilg) !<
  real, intent(inout) :: ue    (ilg) !<
  real, intent(inout) :: hbl   (ilg) !<
  real, intent(inout) :: tac   (ilg) !<
  real, intent(inout) :: qac   (ilg) !<
  real, intent(inout) :: qfcf  (ilg) !<
  real, intent(inout) :: qfcl  (ilg) !<
  real, intent(inout) :: ftemp (ilg) !<
  real, intent(inout) :: fvap  (ilg) !<
  real, intent(inout) :: rib   (ilg) !<
  !
  integer, intent(inout), dimension(ilg,6,50) :: iterct !<
  !
  !     * input fields.
  !
  real, intent(in) :: zrefm (ilg) !<
  real, intent(in) :: zrefh (ilg) !<
  real, intent(in) :: zdiagm(ilg) !<
  real, intent(in) :: zdiagh(ilg) !<
  real, intent(in) :: vpd   (ilg) !<
  real, intent(in) :: tadp  (ilg) !<
  real, intent(in) :: rhoair(ilg) !<
  real, intent(in) :: qswinv(ilg) !<
  real, intent(in) :: qswini(ilg) !<
  real, intent(in) :: qlwin (ilg) !<
  real, intent(in) :: uwind (ilg) !<
  real, intent(in) :: vwind (ilg) !<
  real, intent(in) :: ta    (ilg) !<
  real, intent(in) :: qa    (ilg) !<
  real, intent(in) :: padry (ilg) !<
  real, intent(in) :: fc    (ilg) !<
  real, intent(in) :: fg    (ilg) !<
  real, intent(in) :: fcs   (ilg) !<
  real, intent(in) :: fgs   (ilg) !<
  real, intent(inout) :: rbcoef(ilg) !<
  real, intent(in) :: fsvf  (ilg) !<
  real, intent(in) :: fsvfs (ilg) !<
  real, intent(in) :: pressg(ilg)   !< Surface pressure \f$[Pa]\f$
  real, intent(in) :: vmod  (ilg) !<
  real, intent(inout) :: alvscn(ilg) !<
  real, intent(inout) :: alircn(ilg) !<
  real, intent(inout) :: alvsg (ilg) !<
  real, intent(inout) :: alirg (ilg) !<
  real, intent(inout) :: alvscs(ilg) !<
  real, intent(inout) :: alircs(ilg) !<
  real, intent(inout) :: alvssn(ilg) !<
  real, intent(inout) :: alirsn(ilg) !<
  real, intent(inout) :: alvsgc(ilg) !<
  real, intent(inout) :: alirgc(ilg) !<
  real, intent(inout) :: alvssc(ilg) !<
  real, intent(inout) :: alirsc(ilg) !<
  real, intent(in) :: trvscn(ilg) !<
  real, intent(in) :: trircn(ilg) !<
  real, intent(in) :: trvscs(ilg) !<
  real, intent(in) :: trircs(ilg) !<
  real, intent(inout) :: rc    (ilg) !<
  real, intent(inout) :: rcs   (ilg) !<
  real, intent(inout) :: frainc(ilg) !<
  real, intent(inout) :: fsnowc(ilg) !<
  real, intent(inout) :: fraics(ilg) !<
  real, intent(inout) :: fsnocs(ilg) !<
  real, intent(in) :: cmassc(ilg) !<
  real, intent(in) :: cmascs(ilg) !<
  real, intent(in) :: disp  (ilg) !<
  real, intent(in) :: disps (ilg) !<
  real, intent(in) :: zomlnc(ilg) !<
  real, intent(in) :: zoelnc(ilg) !<
  real, intent(in) :: zomlng(ilg) !<
  real, intent(in) :: zoelng(ilg) !<
  real, intent(in) :: zomlcs(ilg) !<
  real, intent(in) :: zoelcs(ilg) !<
  real, intent(in) :: zomlns(ilg) !<
  real, intent(in) :: zoelns(ilg) !<
  real, intent(in) :: tpond (ilg) !<
  real, intent(inout) :: zpond (ilg) !<
  real, intent(in) :: tbase (ilg) !<
  real, intent(inout) :: tcan  (ilg) !<
  real, intent(in) :: tsnow (ilg) !<
  real, intent(in) :: zsnow (ilg) !<
  real, intent(in) :: trsnowc(ilg) !<
  real, intent(in) :: rhosno(ilg) !<
  real, intent(in) :: wsnow (ilg) !<
  real, intent(in) :: radj  (ilg)   !< Latitude \f$[radians]\f$
  real, intent(in) :: pcpr  (ilg) !<
  !
  real, intent(in) :: trsnowg(ilg,nbs) !<
  real, intent(inout) :: alsno(ilg,nbs) !<
  real, intent(in) :: fssb(ilg,nbs) !<
  !
  real, intent(in) :: tbar  (ilg,ig) !<
  real, intent(inout) :: thliq (ilg,ig) !<
  real, intent(inout) :: thice (ilg,ig) !<
  !
  !     * soil property arrays.
  !
  real, intent(in) :: thpor (ilg,ig) !<
  real, intent(in) :: thlret(ilg,ig) !<
  real, intent(in) :: thlmin(ilg,ig) !<
  real, intent(in) :: thfc  (ilg,ig) !<
  real, intent(in) :: thlw  (ilg,ig) !<
  real, intent(in) :: hcps  (ilg,ig) !<
  real, intent(in) :: tcs   (ilg,ig) !<
  real, intent(in) :: delz  (ig) !<
  real, intent(in) :: delzw (ilg,ig) !<
  real, intent(in) :: zbotw (ilg,ig) !<
  real, intent(inout) :: froot (ilg,ig) !<
  real, intent(inout) :: froots(ilg,ig) !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<
  !
  !     * ctem-related i/o fields.
  !
  real, intent(inout) :: ailcg(ilg,ictem) !<
  real, intent(inout) :: ailcgs(ilg,ictem) !<
  real, intent(in) :: fcanc(ilg,ictem) !<
  real, intent(in) :: fcancs(ilg,ictem) !<
  real, intent(in) :: co2conc(ilg) !<
  real, intent(inout) :: co2i1cg(ilg,ictem) !<
  real, intent(inout) :: co2i1cs(ilg,ictem) !<
  real, intent(inout) :: co2i2cg(ilg,ictem) !<
  real, intent(inout) :: co2i2cs(ilg,ictem) !<
  real, intent(in) :: coszs(ilg) !<
  real, intent(in) :: xdiffus(ilg) !<
  real, intent(in) :: slai(ilg,ictem) !<
  real, intent(in) :: rmatctem(ilg,ictem,ig) !<
  real, intent(in) :: fcancmx(ilg,ictem) !<
  real, intent(inout) :: ancsveg(ilg,ictem) !<
  real, intent(inout) :: ancgveg(ilg,ictem) !<
  real, intent(inout) :: rmlcsveg(ilg,ictem) !<
  real, intent(inout) :: rmlcgveg(ilg,ictem) !<
  real, intent(inout) :: cfluxcg(ilg) !<
  real, intent(inout) :: cfluxcs(ilg) !<
  !
  integer, intent(in) :: ictem !<
  integer, intent(in) :: ictemmod !<
  integer, intent(in) :: l2max !<
  integer, intent(in) :: nol2pfts(ic) !<

! For gas-phase chemistry: collect the different resistances for transfer
! between the surface and the overlying atmosphere, as calculated in CLASS.
  real, intent(out), dimension(ilg,4) :: vdragat, vdrbgat, vdrcgat

  !
  real, intent(inout) :: tcsnow(ilg) !<
  real, intent(inout) :: gsnow(ilg) !<
  !
  !     * internal work arrays for this routine.
  !
  real :: va    (ilg) !<
  real :: zrsldm(ilg) !<
  real :: zrsldh(ilg) !<
  real :: zrslfm(ilg) !<
  real :: zrslfh(ilg) !<
  real :: zdslm (ilg) !<
  real :: zdslh (ilg) !<
  real :: tpota (ilg) !<
  real :: tvirta(ilg) !<
  real :: crib  (ilg) !<
  real :: cphchc(ilg) !<
  real :: cphchg(ilg) !<
  real :: hcpscs(ilg) !<
  real :: hcpsgs(ilg) !<
  real :: cevap (ilg) !<
  real :: tbar1p(ilg) !<
  real :: gsnowc(ilg) !<
  real :: gsnowg(ilg) !<
  real :: gdenom(ilg) !<
  real :: gcoeff(ilg) !<
  real :: gconst(ilg) !<
  real :: tsnbot(ilg) !<
  real :: gcoeffs(ilg) !<
  real :: gconsts(ilg) !<
  real :: a1    (ilg) !<
  real :: a2    (ilg) !<
  real :: b1    (ilg) !<
  real :: b2    (ilg) !<
  real :: c2    (ilg) !<
  real :: zom   (ilg) !<
  real :: zoh   (ilg) !<
  real :: zosclm(ilg) !<
  real :: zosclh(ilg) !<
  real :: vac   (ilg) !<
  real :: fcor  (ilg) !<
  real :: cflux (ilg) !<
  real :: cdhx  (ilg) !<
  real :: cdmx  (ilg) !<
  real :: z0_momentumx  (ilg) !<
  real :: z0_heatx  (ilg) !<
  real :: qswx  (ilg) !<
  real :: qswnc (ilg) !<
  real :: qswng (ilg) !<
  real :: qlwx  (ilg) !<
  real :: qlwoc (ilg) !<
  real :: qlwog (ilg) !<
  real :: qtrans(ilg) !<
  real :: qsensx(ilg) !<
  real :: qsensc(ilg) !<
  real :: qsensg(ilg) !<
  real :: qevapx(ilg) !<
  real :: qevapc(ilg) !<
  real :: qevapg(ilg) !<
  real :: qphchc(ilg) !<
  real :: qcanx (ilg) !<
  real :: tsurx (ilg) !<
  real :: qsurx (ilg) !<
  real :: taccs (ilg) !<
  real :: qaccs (ilg) !<
  real :: tacco (ilg) !<
  real :: qacco (ilg) !<
  real :: ilmox (ilg) !<
  real :: uex   (ilg) !<
  real :: hblx  (ilg) !<
  real :: zero  (ilg) !<
  real :: stt   (ilg) !<
  real :: stdat   (ilg) !< temporary dew point temperature array 
  real :: sqt   (ilg) !<
  real :: sut   (ilg) !<
  real :: svt   (ilg) !<
  real :: sht   (ilg) !<
  !
  integer             :: ievap (ilg) !<
  integer             :: iwater(ilg) !<
  !
  !     * internal work arrays for tprep.
  !
  real :: fveg  (ilg) !<
  real :: tcsatu(ilg) !<
  real :: tcsatf(ilg) !<
  !
  !     * internal work arrays for tsolvc/tsolve.
  !
  real :: tstep (ilg) !<
  real :: tvirtc(ilg) !<
  real :: tvirtg(ilg) !<
  real :: tvirts(ilg) !<
  real :: evbeta(ilg) !<
  real :: xevap (ilg) !<
  real :: evpwet(ilg) !<
  real :: q0sat (ilg) !<
  real :: ra    (ilg) !<
  real :: rb    (ilg) !<
  real :: raginv(ilg) !<
  real :: rbinv (ilg) !<
  real :: rbtinv(ilg) !<
  real :: rbcinv(ilg) !<
  real :: tvrtac(ilg) !<
  real :: tpotg (ilg) !<
  real :: resid (ilg) !<
  real :: tcanp (ilg) !<
  real :: trtop (ilg) !<
  real :: trtopg(ilg,nbs) !<
  real :: qstor (ilg) !<
  real :: ac    (ilg) !<
  real :: bc    (ilg) !<
  real :: lzz0  (ilg) !<
  real :: lzz0t (ilg) !<
  real :: fm    (ilg) !<
  real :: fh    (ilg) !<
  real :: dcflxm(ilg) !<
  real :: cfluxm(ilg) !<
  real :: wzero (ilg) !<
  real :: xevapm(ilg) !<
  real :: wc    (ilg) !<
  real :: dragin(ilg) !<
  real :: cfsens(ilg) !<
  real :: cfevap(ilg) !<
  real :: qsgadd(ilg) !<
  real :: cflx  (ilg) !<
  real :: ftempx(ilg) !<
  real :: fvapx (ilg) !<
  real :: ribx  (ilg) !<
  !
  integer              :: iter  (ilg) !<
  integer              :: niter (ilg) !<
  integer              :: jevap (ilg) !<
  integer              :: kf    (ilg) !<
  integer              :: kf1   (ilg) !<
  integer              :: kf2   (ilg) !<
  integer              :: ievapc(ilg) !<
  !
  !     * temporary variables.
  !
  integer :: isnow !<
  integer :: i !<
  integer :: j !<
  real :: thtot !<
  real :: ca !<
  real :: cb !<
  real :: wacsat !<
  real :: qacsat !<
  real :: ratiom !<
  real :: ratioh !<
  real :: factm !<
  real :: facth !<
  !
  !----------------------------------------------------------------------
  !
  !     * calculation of atmospheric input fields required by class from
  !     * variables supplied by gcm.
  !
  do i=il1,il2
    va(i)=max(vmin,vmod(i))
    fcor(i)=2.0*7.29e-5*sin(radj(i))
    !
    !     * check depth of ponded water for unphysical values.
    !
    if (zpond(i)<1.0e-8) zpond(i)=0.0
    qg(i)=0.0
  end do ! loop 50
  !
  !     * check liquid and frozen soil moisture contents for small
  !     * aberrations caused by packing/unpacking.
  !
  do j=1,ig
    do i=il1,il2
      if (isand(i,1)>-4) then
        htc(i,j)=htc(i,j)-tbar(i,j)*(hcpw*thliq(i,j)+ &
                  hcpice*thice(i,j))*delzw(i,j)/delt
        wtrg(i)=wtrg(i)-(rhow*thliq(i,j)+rhoice*thice(i,j))* &
                 delzw(i,j)/delt
        if (thliq(i,j)<thlmin(i,j)) &
            thliq(i,j)=thlmin(i,j)
        if (thice(i,j)<0.0) thice(i,j)=0.0
        thtot=thliq(i,j)+thice(i,j)*rhoice/rhow
        if (thtot>thpor(i,j)) then
          thliq(i,j)=max(thliq(i,j)*thpor(i,j)/ &
                        thtot,thlmin(i,j))
          thice(i,j)=(thpor(i,j)-thliq(i,j))* &
                            rhow/rhoice
          if (thice(i,j)<0.0) thice(i,j)=0.0
        end if
        htc(i,j)=htc(i,j)+tbar(i,j)*(hcpw*thliq(i,j)+ &
                  hcpice*thice(i,j))*delzw(i,j)/delt
        wtrg(i)=wtrg(i)+(rhow*thliq(i,j)+rhoice*thice(i,j))* &
                 delzw(i,j)/delt
      end if
    end do
  end do ! loop 60
  !
  if (ictemmod==1) then
    !
    !       * initialize variables estimated by the photosynthesis subroutine
    !       * called from within tsolvc.
    !
    do j=1,ictem
      do i=il1,il2
        ancsveg(i,j)=0.0
        ancgveg(i,j)=0.0
        rmlcsveg(i,j)=0.0
        rmlcgveg(i,j)=0.0
      end do
    end do ! loop 65
  end if
  !
  !     * preparation.
  !
  call  tprep     (thliqc, thliqg, thicec, thiceg, tbarc,  tbarg, &
                       tbarcs, tbargs, hcpc,   hcpg,   tctopc, tcbotc, &
                       tctopg, tcbotg, hcpscs, hcpsgs, tcsnow, tsnocs, &
                       tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, tcano, &
                       tcans,  cevap,  ievap,  tbar1p, wtable, zero, &
                       evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, &
                       gsnowc, gsnowg, gzeroc, gzerog, gzrocs, gzrogs, &
                       qmeltc, qmeltg, evap,   gsnow, &
                       tpondc, tpondg, tpndcs, tpndgs, qsensc, qsensg, &
                       qevapc, qevapg, tacco,  qacco,  taccs,  qaccs, &
                       ilmox,  uex,    hblx, &
                       ilmo,   ue,     hbl, &
                       st,     su,     sv,     sq,     srh, &
                       cdh,    cdm,    z0_momentum, z0_heat,  & 
                       qsens,  qevap,  qlwavg, &
                       fsgv,   fsgs,   fsgg,   flgv,   flgs,   flgg, &
                       hfsc,   hfss,   hfsg,   hevc,   hevs,   hevg, &
                       hmfc,   hmfn,   qfcf,   qfcl,   evppot, acond, &
                       drag,   thliq,  thice,  tbar,   zpond,  tpond, &
                       thpor,  thlmin, thlret, thfc,   hcps,   tcs, &
                       ta,     rhosno, tsnow,  zsnow,  wsnow,  tcan, &
                       fc,     fcs,    delz,   delzw,  zbotw, &
                       isand,  ilg,    il1,    il2,    jl,     ig, &
                       fveg,   tcsatu, tcsatf, ftemp,  ftempx, fvap, &
                       fvapx,  rib,    ribx)
  !
  !     * define number of pixels of each land surface subarea
  !     * (canopy-covered, canopy-and-snow-covered, bare soil, and
  !     * snow over bare soil) and number of land ice pixels for
  !     * calculations in classt/classw.

  nlandc =0
  nlandcs=0
  nlandg =0
  nlandgs=0
  nlandi =0

  do i=il1,il2
    if (fc (i)>0.)            nlandc =nlandc +1
    if (fcs(i)>0.)            nlandcs=nlandcs+1
    if (fg (i)>0.)            nlandg =nlandg +1
    if (fgs(i)>0.)            nlandgs=nlandgs+1
    if (isand(i,1)==-4)        nlandi =nlandi +1
  end do ! loop 70
  !
  !     * calculations for canopy over snow.
  !
  if (nlandcs>0) then
    do i=il1,il2
      if (fcs(i)>0.) then
        zom(i)=exp(zomlcs(i))
        zoh(i)=exp(zoelcs(i))
        if (izref==1) then
          zrsldm(i)=zrefm(i)-disps(i)
          zrsldh(i)=zrefh(i)-disps(i)
          zrslfm(i)=zrefm(i)-zom(i)-disps(i)
          zrslfh(i)=zrefh(i)-zom(i)-disps(i)
          zdslm(i)=zdiagm(i)-zom(i)
          zdslh(i)=zdiagh(i)-zom(i)
          tpota(i)=ta(i)+zrslfh(i)*grav/cpres
        else
          zrsldm(i)=zrefm(i)+zom(i)
          zrsldh(i)=zrefh(i)+zom(i)
          zrslfm(i)=zrefm(i)-disps(i)
          zrslfh(i)=zrefh(i)-disps(i)
          zdslm(i)=zdiagm(i)
          zdslh(i)=zdiagh(i)
          tpota(i)=ta(i)
        end if
        zosclm(i)=zom(i)/zrsldm(i)
        zosclh(i)=zoh(i)/zrsldh(i)
        tvirta(i)=tpota(i)*(1.0+0.61*qa(i))
        crib(i)=-grav*zrsldm(i)/(tvirta(i)* &
                     va(i)**2)
        drag(i)=drag(i)+fcs(i)*(vkc/(log(zrsldm(i))- &
                     zomlcs(i)))**2
        vac(i)=va(i)*(log(10.0*zom(i)-disps(i))-zomlcs(i))/ &
                    (log(zrsldm(i))-zomlcs(i))
        taccs(i)=tac(i)
        qaccs(i)=qac(i)
      end if
    end do ! loop 100
    !
    call cwcalc(tcans,raicns,snocns,fraics,fsnocs,chcaps, &
                      hmfc,htcc,fcs,cmascs,ilg,il1,il2,jl)
    call tnprep(a1,a2,b1,b2,c2,gdenom,gcoeff, &
                      gconst,cphchg,iwater, &
                      tbar,tctopc,tcbotc, &
                      fcs,zpond,tbar1p,delz,tcsnow,zsnow, &
                      isand,ilg,il1,il2,jl,ig)
    call tsprep(gcoeffs,gconsts,cphchg,iwater, &
                      fcs,zsnow,tsnow,tcsnow, &
                      ilg,il1,il2,jl)
    isnow=1
    call tsolvc(isnow,fcs, &
                      qswx,qswnc,qswng,qlwx,qlwoc,qlwog,qtrans, &
                      qsensx,qsensc,qsensg,qevapx,qevapc,qevapg,evapcs, &
                      evpcsg,evap,tcans,qcanx,tsurx,qsurx,gsnowc,qphchc, &
                      qmeltc,raicns,snocns,cdhx,cdmx,z0_momentumx,z0_heatx, &
                      ribx,taccs,qaccs, &
                      cflux,ftempx,fvapx,ilmox,uex,hblx,qfcf,qfcl,htcc, &
                      qswinv,qswini,qlwin,tpota,ta,qa,va,vac,padry, &
                      rhoair,alvscs,alircs,alvssc,alirsc,trvscs,trircs, &
                      fsvfs,crib,cphchc,cphchg,cevap,tadp,tvirta,rcs, &
                      rbcoef,zosclh,zosclm,zrslfh,zrslfm,zoh,zom, &
                      fcor,gconsts,gcoeffs,tsfsav(1,1),trsnowc,fsnocs, &
                      fraics,chcaps,cmascs,pcpr,froots,thlmin,delzw, &
                      rhoscs,zsnow,iwater,ievap,iterct, &
                      islfd,itc,itcg,ilg,il1,il2,jl,n, &
                      tstep,tvirtc,tvirtg,evbeta,xevap,evpwet,q0sat, &
                      ra,rb,raginv,rbinv,rbtinv,rbcinv,tvrtac,tpotg, &
                      resid,tcanp, &
                      wzero,xevapm,dcflxm,wc,dragin,cfluxm,cflx,ievapc, &
                      trtop,qstor,cfsens,cfevap,qsgadd,ac,bc, &
                      lzz0,lzz0t,fm,fh,iter,niter,kf1,kf2, &
                      ailcgs,fcancs,co2conc,rmatctem, &
                      thliqc,thfc,thlw,isand,ig,coszs,pressg, &
                      xdiffus,ictem,ic,co2i1cs,co2i2cs, &
                      ictemmod,slai,fcancmx,l2max, &
                      nol2pfts,cfluxcs,ancsveg,rmlcsveg)
    call tspost(gsnowc,tsnocs,wsnocs,rhoscs,qmeltc, &
                      gzrocs,tsnbot,htcs,hmfn, &
                      gconsts,gcoeffs,gconst,gcoeff,tbar, &
                      tsurx,zsnow,tcsnow,hcpscs,qtrans, &
                      fcs,delz,ilg,il1,il2,jl,ig)
    call tnpost(tbarcs,g12cs,g23cs,tpndcs,gzrocs,zero,gconst, &
                      gcoeff,tbar,tctopc,tcbotc,hcpc,zpond,tsnbot, &
                      tbase,tbar1p,a1,a2,b1,b2,c2,fcs,iwater, &
                      isand,delz,delzw,ilg,il1,il2,jl,ig)
    !
    !     * diagnostics.
    !
    if (islfd==0) then
      do i=il1,il2
        if (fcs(i)>0.) then
          factm=zdslm(i)+zom(i)
          facth=zdslh(i)+zom(i)
          ratiom=sqrt(cdmx(i))*log(factm/zom(i))/vkc
          ratiom=min(ratiom,1.)
          ratioh=sqrt(cdmx(i))*log(facth/zoh(i))/vkc
          ratioh=min(ratioh,1.)
          if (ribx(i)<0.) then
            ratioh=ratioh*cdhx(i)/cdmx(i)
            ratioh=min(ratioh,(facth/zrsldh(i))**(1./3.))
          end if
          stt(i)=taccs(i)-(min(ratioh,1.))*(taccs(i)-ta(i))
          sqt(i)=qaccs(i)-(min(ratioh,1.))*(qaccs(i)-qa(i))
          sut(i)=ratiom*uwind(i)
          svt(i)=ratiom*vwind(i)
        end if
      end do ! loop 150
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fcs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fcs(i)>0.) then
          st (i)=st (i)+fcs(i)*stt(i)
          stda (i)=stda (i)+fcs(i)*stdat(i)
          sq (i)=sq (i)+fcs(i)*sqt(i)
          su (i)=su (i)+fcs(i)*sut(i)
          sv (i)=sv (i)+fcs(i)*svt(i)
          srh(i)=srh(i)+fcs(i)*sht(i)
        end if
      end do
      !
    else if (islfd==1) then
      call sldiag(sut,svt,stt,sqt, &
                        cdmx,cdhx,uwind,vwind,tpota,qa, &
                        taccs,qaccs,zom,zoh,fcs,zrsldm, &
                        zdslm,zdslh,ilg,il1,il2,jl)
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fcs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fcs(i)>0.) then
          st (i)=st (i)+fcs(i)*stt(i)
          stda (i)=stda (i)+fcs(i)*stdat(i)
          sq (i)=sq (i)+fcs(i)*sqt(i)
          su (i)=su (i)+fcs(i)*sut(i)
          sv (i)=sv (i)+fcs(i)*svt(i)
          srh(i)=srh(i)+fcs(i)*sht(i)
        end if
      end do
    else if (islfd==2) then
      call diasurfz(su,sv,st,sq,ilg,uwind,vwind,taccs,qaccs, &
                          zom,zoh,ilmox,zrslfm,hblx,uex,ftempx,fvapx, &
                          zdslm,zdslh,radj,fcs,il1,il2,jl)
    end if
    !
    do i=il1,il2
      if (fcs(i)>0.) then
        if (taccs(i)>=tfrez) then
          ca=17.269
          cb=35.86
        else
          ca=21.874
          cb=7.66
        end if
        wacsat=0.622*611.0*exp(ca*(taccs(i)-tfrez)/ &
                    (taccs(i)-cb))/padry(i)
        qacsat=wacsat/(1.0+wacsat)
        evppot(i)=evppot(i)+fcs(i)*rhoair(i)*cflux(i)* &
                      (qacsat-qa(i))
        acond(i)=acond(i)+fcs(i)*cflux(i)
        ilmo(i) =ilmo(i)+fcs(i)*ilmox(i)
        ue(i)   =ue(i)+fcs(i)*uex(i)
        hbl(i)  =hbl(i)+fcs(i)*hblx(i)
        cdh (i) =cdh(i)+fcs(i)*cdhx(i)
        cdm (i) =cdm(i)+fcs(i)*cdmx(i)
        z0_momentum (i) =z0_momentum(i)+fcs(i)*z0_momentumx(i)
        z0_heat (i) =z0_heat(i)+fcs(i)*z0_heatx(i)
        tsfsav(i,1)=tsurx(i)

        if (switch_gas_chem) then
          vdragat(i,1) = 1.0 / cflux(i)
          vdrbgat(i,1) = 1.0/ ( rbcoef(i)*sqrt(vac(i)) )
          vdrcgat(i,1) = rcs(i)
        endif

        qg(i)=qg(i)+fcs(i)*qaccs(i)
        qsens(i)=qsens(i)+fcs(i)*qsensx(i)
        qevap(i)=qevap(i)+fcs(i)*qevapx(i)
        qlwavg(i)=qlwavg(i)+fcs(i)*qlwx(i)
        fsgv(i) =fsgv(i)+fcs(i)*qswnc(i)
        fsgs(i) =fsgs(i)+fcs(i)*qswng(i)
        fsgg(i) =fsgg(i)+fcs(i)*qtrans(i)
        flgv(i) =flgv(i)+fcs(i)*(qlwin(i)+qlwog(i)-2.0* &
                      qlwoc(i))*(1.0-fsvfs(i))
        flgs(i) =flgs(i)+fcs(i)*(qlwoc(i)*(1.0-fsvfs(i))+ &
                      qlwin(i)*fsvfs(i)-qlwog(i))
        if (itc==1) then
          hfsc(i) =hfsc(i)+fcs(i)*qsensc(i)
        else
          hfsc(i) =hfsc(i)+fcs(i)*(qsensc(i)-qsensg(i))
        end if
        hfss(i) =hfss(i)+fcs(i)*qsensg(i)
        hevc(i) =hevc(i)+fcs(i)*qevapc(i)
        hevs(i) =hevs(i)+fcs(i)*qevapg(i)
        hmfc(i) =hmfc(i)+fcs(i)*qphchc(i)
        htcs(i) =htcs(i)+fcs(i)*(-gzrocs(i)+ &
                      qtrans(i))
        htc(i,1)=htc(i,1)+fcs(i)*(gzrocs(i)-qtrans(i)- &
                      g12cs(i))
        htc(i,2)=htc(i,2)+fcs(i)*(g12cs(i)-g23cs(i))
        htc(i,3)=htc(i,3)+fcs(i)*g23cs(i)
        ftemp(i)= ftemp(i) + fcs(i) * ftempx(i)
        fvap (i)= fvap (i) + fcs(i) * fvapx (i)
        rib  (i)= rib  (i) + fcs(i) * ribx  (i)
        gsnow(i) =gsnow(i)+fcs(i)/(fcs(i)+fgs(i))*gsnowc(i)
      end if
    end do ! loop 175
  end if
  !
  !     * calculations for snow-covered ground.
  !
  if (nlandgs>0) then
    do i=il1,il2
      if (fgs(i)>0.) then
        zom(i)=exp(zomlns(i))
        zoh(i)=exp(zoelns(i))
        if (izref==1) then
          zrsldm(i)=zrefm(i)
          zrsldh(i)=zrefh(i)
          zrslfm(i)=zrefm(i)-zom(i)
          zrslfh(i)=zrefh(i)-zom(i)
          zdslm(i)=zdiagm(i)-zom(i)
          zdslh(i)=zdiagh(i)-zom(i)
          tpota(i)=ta(i)+zrslfh(i)*grav/cpres
        else
          zrsldm(i)=zrefm(i)+zom(i)
          zrsldh(i)=zrefh(i)+zom(i)
          zrslfm(i)=zrefm(i)
          zrslfh(i)=zrefh(i)
          zdslm(i)=zdiagm(i)
          zdslh(i)=zdiagh(i)
          tpota(i)=ta(i)
        end if
        zosclm(i)=zom(i)/zrsldm(i)
        zosclh(i)=zoh(i)/zrsldh(i)
        tvirta(i)=tpota(i)*(1.0+0.61*qa(i))
        crib(i)=-grav*zrsldm(i)/(tvirta(i)*va(i)**2)
        drag(i)=drag(i)+fgs(i)*(vkc/(log(zrsldm(i))- &
                     zomlns(i)))**2
      end if
    end do ! loop 200
    !
    call tnprep(a1,a2,b1,b2,c2,gdenom,gcoeff, &
                      gconst,cphchg,iwater, &
                      tbar,tctopg,tcbotg, &
                      fgs,zpond,tbar1p,delz,tcsnow,zsnow, &
                      isand,ilg,il1,il2,jl,ig)
    call tsprep(gcoeffs,gconsts,cphchg,iwater, &
                      fgs,zsnow,tsnow,tcsnow, &
                      ilg,il1,il2,jl)
    isnow=1
    call tsolve(isnow,fgs, &
                      qswx,qlwx,qtrans,qsensx,qevapx,evapgs, &
                      tsurx,qsurx,gsnowg,qmeltg,cdhx,cdmx,z0_momentumx, z0_heatx, &
                      ribx,cflux, &
                      ftempx,fvapx,ilmox,uex,hblx, &
                      qlwin,tpota,qa,va,padry,rhoair, &
                      alvssn,alirsn,crib,cphchg,cevap,tvirta, &
                      zosclh,zosclm,zrslfh,zrslfm,zoh,zom,fcor, &
                      gconsts,gcoeffs,tsfsav(1,2),pcpr, &
                      trsnowg,fssb,alsno, &
                      thliqg,thlmin,delzw,rhosgs,zsnow,zpond, &
                      iwater,ievap,iterct,isand, &
                      islfd,itg,ilg,ig,il1,il2,jl,nbs,isnoalb, &
                      tstep,tvirts,evbeta,q0sat,resid, &
                      dcflxm,cfluxm,wzero,trtopg,ac,bc, &
                      lzz0,lzz0t,fm,fh,iter,niter,jevap,kf)

    call tspost(gsnowg,tsnogs,wsnogs,rhosgs,qmeltg, &
                      gzrogs,tsnbot,htcs,hmfn, &
                      gconsts,gcoeffs,gconst,gcoeff,tbar, &
                      tsurx,zsnow,tcsnow,hcpsgs,qtrans, &
                      fgs,delz,ilg,il1,il2,jl,ig)
    call tnpost(tbargs,g12gs,g23gs,tpndgs,gzrogs,zero,gconst, &
                      gcoeff,tbar,tctopg,tcbotg,hcpg,zpond,tsnbot, &
                      tbase,tbar1p,a1,a2,b1,b2,c2,fgs,iwater, &
                      isand,delz,delzw,ilg,il1,il2,jl,ig)
    !
    !     * diagnostics.
    !
    if (islfd==0) then
      do i=il1,il2
        if (fgs(i)>0.) then
          factm=zdslm(i)+zom(i)
          facth=zdslh(i)+zom(i)
          ratiom=sqrt(cdmx(i))*log(factm/zom(i))/vkc
          ratiom=min(ratiom,1.)
          ratioh=sqrt(cdmx(i))*log(facth/zoh(i))/vkc
          ratioh=min(ratioh,1.)
          if (ribx(i)<0.) then
            ratioh=ratioh*cdhx(i)/cdmx(i)
            ratioh=min(ratioh,(facth/zrsldh(i))**(1./3.))
          end if
          stt(i)=tsurx(i)-(min(ratioh,1.))*(tsurx(i)-ta(i))
          sqt(i)=qsurx(i)-(min(ratioh,1.))*(qsurx(i)-qa(i))
          sut(i)=ratiom*uwind(i)
          svt(i)=ratiom*vwind(i)
        end if
      end do ! loop 250
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fgs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fgs(i)>0.) then
          st (i)=st (i)+fgs(i)*stt(i)
          stda (i)=stda (i)+fgs(i)*stdat(i)
          sq (i)=sq (i)+fgs(i)*sqt(i)
          su (i)=su (i)+fgs(i)*sut(i)
          sv (i)=sv (i)+fgs(i)*svt(i)
          srh(i)=srh(i)+fgs(i)*sht(i)
        end if
      end do
      !
    else if (islfd==1) then
      call sldiag(sut,svt,stt,sqt, &
                        cdmx,cdhx,uwind,vwind,tpota,qa, &
                        tsurx,qsurx,zom,zoh,fgs,zrsldm, &
                        zdslm,zdslh,ilg,il1,il2,jl)
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fgs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fgs(i)>0.) then
          st (i)=st (i)+fgs(i)*stt(i)
          stda (i)=stda (i)+fgs(i)*stdat(i)
          sq (i)=sq (i)+fgs(i)*sqt(i)
          su (i)=su (i)+fgs(i)*sut(i)
          sv (i)=sv (i)+fgs(i)*svt(i)
          srh(i)=srh(i)+fgs(i)*sht(i)
        end if
      end do
    else if (islfd==2) then
      call diasurfz(su,sv,st,sq,ilg,uwind,vwind,tsurx,qsurx, &
                          zom,zoh,ilmox,zrslfm,hblx,uex,ftempx,fvapx, &
                          zdslm,zdslh,radj,fgs,il1,il2,jl)
    end if

    !
    do i=il1,il2
      if (fgs(i)>0.) then
        evppot(i)=evppot(i)+fgs(i)*rhoair(i)*cflux(i)* &
                      (q0sat(i)-qa(i))
        acond(i)=acond(i)+fgs(i)*cflux(i)
        ilmo(i) =ilmo(i)+fgs(i)*ilmox(i)
        ue(i)   =ue(i)+fgs(i)*uex(i)
        hbl(i)  =hbl(i)+fgs(i)*hblx(i)
        cdh (i) =cdh(i)+fgs(i)*cdhx(i)
        cdm (i) =cdm(i)+fgs(i)*cdmx(i)
        z0_momentum (i) =z0_momentum(i)+fgs(i)*z0_momentumx(i)
        z0_heat (i) =z0_heat(i)+fgs(i)*z0_heatx(i)
        tsfsav(i,2)=tsurx(i)

        if (switch_gas_chem) then
          vdragat(i,2) = 1.0 / cflux(i)
          vdrbgat(i,2) = 0.0
          vdrcgat(i,2) = 0.0
        endif

        qg(i)=qg(i)+fgs(i)*qsurx(i)
        qsens(i)=qsens(i)+fgs(i)*qsensx(i)
        qevap(i)=qevap(i)+fgs(i)*qevapx(i)
        qlwavg(i)=qlwavg(i)+fgs(i)*qlwx(i)
        fsgs(i) =fsgs(i)+fgs(i)*(qswx(i)-qtrans(i))
        fsgg(i) =fsgg(i)+fgs(i)*qtrans(i)
        flgs(i) =flgs(i)+fgs(i)*(qlwin(i)-qlwx(i))
        hfss(i) =hfss(i)+fgs(i)*qsensx(i)
        hevs(i) =hevs(i)+fgs(i)*qevapx(i)
        htcs(i) =htcs(i)+fgs(i)*(-gzrogs(i)+ &
                      qtrans(i))
        htc(i,1)=htc(i,1)+fgs(i)*(gzrogs(i)-qtrans(i)- &
                      g12gs(i))
        htc(i,2)=htc(i,2)+fgs(i)*(g12gs(i)-g23gs(i))
        htc(i,3)=htc(i,3)+fgs(i)*g23gs(i)
        ftemp(i)= ftemp(i) + fgs(i) * ftempx(i)
        fvap (i)= fvap (i) + fgs(i) * fvapx (i)
        rib  (i)= rib  (i) + fgs(i) * ribx  (i)
        gsnow(i) =gsnow(i)+fgs(i)/(fcs(i)+fgs(i))*gsnowg(i)
      end if
    end do ! loop 275
  end if
  !
  !     * calculations for canopy over bare ground.
  !
  if (nlandc>0) then
    do i=il1,il2
      if (fc(i)>0.) then
        zom(i)=exp(zomlnc(i))
        zoh(i)=exp(zoelnc(i))
        if (izref==1) then
          zrsldm(i)=zrefm(i)-disp(i)
          zrsldh(i)=zrefh(i)-disp(i)
          zrslfm(i)=zrefm(i)-zom(i)-disp(i)
          zrslfh(i)=zrefh(i)-zom(i)-disp(i)
          zdslm(i)=zdiagm(i)-zom(i)
          zdslh(i)=zdiagh(i)-zom(i)
          tpota(i)=ta(i)+zrslfh(i)*grav/cpres
        else
          zrsldm(i)=zrefm(i)+zom(i)
          zrsldh(i)=zrefh(i)+zom(i)
          zrslfm(i)=zrefm(i)-disp(i)
          zrslfh(i)=zrefh(i)-disp(i)
          zdslm(i)=zdiagm(i)
          zdslh(i)=zdiagh(i)
          tpota(i)=ta(i)
        end if
        zosclm(i)=zom(i)/zrsldm(i)
        zosclh(i)=zoh(i)/zrsldh(i)
        tvirta(i)=tpota(i)*(1.0+0.61*qa(i))
        crib(i)=-grav*zrsldm(i)/(tvirta(i)*va(i)**2)
        drag(i)=drag(i)+fc(i)*(vkc/(log(zrsldm(i))- &
                     zomlnc(i)))**2
        vac(i)=va(i)*(log(10.0*zom(i)-disp(i))-zomlnc(i))/ &
                 (log(zrsldm(i))-zomlnc(i))
        tacco(i)=tac(i)
        qacco(i)=qac(i)
      end if
    end do ! loop 300
    !
    call cwcalc(tcano,raican,snocan,frainc,fsnowc,chcap, &
                      hmfc,htcc,fc,cmassc,ilg,il1,il2,jl)
    call tnprep(a1,a2,b1,b2,c2,gdenom,gcoeff, &
                      gconst,cphchg,iwater, &
                      tbar,tctopc,tcbotc, &
                      fc,zpond,tbar1p,delz,tcsnow,zsnow, &
                      isand,ilg,il1,il2,jl,ig)
    isnow=0
    call tsolvc(isnow,fc, &
                      qswx,qswnc,qswng,qlwx,qlwoc,qlwog,qtrans, &
                      qsensx,qsensc,qsensg,qevapx,qevapc,qevapg,evapc, &
                      evapcg,evap,tcano,qcanx,tsurx,qsurx,gzeroc,qphchc, &
                      qfrezc,raican,snocan,cdhx,cdmx,z0_momentumx,z0_heatx, &
                      ribx,tacco,qacco, &
                      cflux,ftempx,fvapx,ilmox,uex,hblx,qfcf,qfcl,htcc, &
                      qswinv,qswini,qlwin,tpota,ta,qa,va,vac,padry, &
                      rhoair,alvscn,alircn,alvsgc,alirgc,trvscn,trircn, &
                      fsvf,crib,cphchc,cphchg,cevap,tadp,tvirta,rc, &
                      rbcoef,zosclh,zosclm,zrslfh,zrslfm,zoh,zom, &
                      fcor,gconst,gcoeff,tsfsav(1,3),trsnowc,fsnowc, &
                      frainc,chcap,cmassc,pcpr,froot,thlmin,delzw, &
                      zero,zero,iwater,ievap,iterct, &
                      islfd,itc,itcg,ilg,il1,il2,jl,n, &
                      tstep,tvirtc,tvirtg,evbeta,xevap,evpwet,q0sat, &
                      ra,rb,raginv,rbinv,rbtinv,rbcinv,tvrtac,tpotg, &
                      resid,tcanp, &
                      wzero,xevapm,dcflxm,wc,dragin,cfluxm,cflx,ievapc, &
                      trtop,qstor,cfsens,cfevap,qsgadd,ac,bc, &
                      lzz0,lzz0t,fm,fh,iter,niter,kf1,kf2, &
                      ailcg,fcanc,co2conc,rmatctem, &
                      thliqc,thfc,thlw,isand,ig,coszs,pressg, &
                      xdiffus,ictem,ic,co2i1cg,co2i2cg, &
                      ictemmod,slai,fcancmx,l2max, &
                      nol2pfts,cfluxcg,ancgveg,rmlcgveg)
    call tnpost(tbarc,g12c,g23c,tpondc,gzeroc,qfrezc,gconst, &
                      gcoeff,tbar,tctopc,tcbotc,hcpc,zpond,tsurx, &
                      tbase,tbar1p,a1,a2,b1,b2,c2,fc,iwater, &
                      isand,delz,delzw,ilg,il1,il2,jl,ig)
    !
    !     * diagnostics.
    !
    if (islfd==0) then
      do i=il1,il2
        if (fc(i)>0.) then
          factm=zdslm(i)+zom(i)
          facth=zdslh(i)+zom(i)
          ratiom=sqrt(cdmx(i))*log(factm/zom(i))/vkc
          ratiom=min(ratiom,1.)
          ratioh=sqrt(cdmx(i))*log(facth/zoh(i))/vkc
          ratioh=min(ratioh,1.)
          if (ribx(i)<0.) then
            ratioh=ratioh*cdhx(i)/cdmx(i)
            ratioh=min(ratioh,(facth/zrsldh(i))**(1./3.))
          end if
          stt(i)=tacco(i)-(min(ratioh,1.))*(tacco(i)-ta(i))
          sqt(i)=qacco(i)-(min(ratioh,1.))*(qacco(i)-qa(i))
          sut(i)=ratiom*uwind(i)
          svt(i)=ratiom*vwind(i)
        end if
      end do ! loop 350
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fc,ilg,il1,il2)
      !
      do i=il1,il2
        if (fc(i)>0.) then
          st (i)=st (i)+fc(i)*stt(i)
          stda (i)=stda (i)+fc(i)*stdat(i)
          sq (i)=sq (i)+fc(i)*sqt(i)
          su (i)=su (i)+fc(i)*sut(i)
          sv (i)=sv (i)+fc(i)*svt(i)
          srh(i)=srh(i)+fc(i)*sht(i)
        end if
      end do
    else if (islfd==1) then
      call sldiag(sut,svt,stt,sqt, &
                        cdmx,cdhx,uwind,vwind,tpota,qa, &
                        tacco,qacco,zom,zoh,fc,zrsldm, &
                        zdslm,zdslh,ilg,il1,il2,jl)
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fc,ilg,il1,il2)
      !
      do i=il1,il2
        if (fc(i)>0.) then
          st (i)=st (i)+fc(i)*stt(i)
          stda (i)=stda (i)+fc(i)*stdat(i)
          sq (i)=sq (i)+fc(i)*sqt(i)
          su (i)=su (i)+fc(i)*sut(i)
          sv (i)=sv (i)+fc(i)*svt(i)
          srh(i)=srh(i)+fc(i)*sht(i)
        end if
      end do
    else if (islfd==2) then
      call diasurfz(su,sv,st,sq,ilg,uwind,vwind,tacco,qacco, &
                          zom,zoh,ilmox,zrslfm,hblx,uex,ftempx,fvapx, &
                          zdslm,zdslh,radj,fc,il1,il2,jl)
    end if
    !
    do i=il1,il2
      if (fc(i)>0.) then
        if (tacco(i)>=tfrez) then
          ca=17.269
          cb=35.86
        else
          ca=21.874
          cb=7.66
        end if
        wacsat=0.622*611.0*exp(ca*(tacco(i)-tfrez)/ &
                    (tacco(i)-cb))/padry(i)
        qacsat=wacsat/(1.0+wacsat)
        evppot(i)=evppot(i)+fc(i)*rhoair(i)*cflux(i)* &
                      (qacsat-qa(i))
        acond(i)=acond(i)+fc(i)*cflux(i)
        ilmo(i) =ilmo(i)+fc(i)*ilmox(i)
        ue(i)   =ue(i)+fc(i)*uex(i)
        hbl(i)  =hbl(i)+fc(i)*hblx(i)
        cdh (i) =cdh(i)+fc(i)*cdhx(i)
        cdm (i) =cdm(i)+fc(i)*cdmx(i)
        z0_momentum (i) =z0_momentum(i)+fc(i)*z0_momentumx(i)
        z0_heat (i) =z0_heat(i)+fc(i)*z0_heatx(i)
        tsfsav(i,3)=tsurx(i)

        if (switch_gas_chem) then
          vdragat(i,3) = 1.0 / cflux(i)
          vdrbgat(i,3) = 1.0 / ( rbcoef(i)*sqrt(vac(i)) )
          vdrcgat(i,3) = rc(i)
        endif

        qg(i)=qg(i)+fc(i)*qacco(i)
        qsens(i)=qsens(i)+fc(i)*qsensx(i)
        qevap(i)=qevap(i)+fc(i)*qevapx(i)
        qlwavg(i)=qlwavg(i)+fc(i)*qlwx(i)
        fsgv(i) =fsgv(i)+fc(i)*qswnc(i)
        fsgg(i) =fsgg(i)+fc(i)*qswng(i)
        flgv(i) =flgv(i)+fc(i)*(qlwin(i)+qlwog(i)-2.0* &
                      qlwoc(i))*(1.0-fsvf(i))
        flgg(i) =flgg(i)+fc(i)*(fsvf(i)*qlwin(i)+ &
                      (1.0-fsvf(i))*qlwoc(i)-qlwog(i))
        if (itc==1) then
          hfsc(i) =hfsc(i)+fc(i)*qsensc(i)
        else
          hfsc(i) =hfsc(i)+fc(i)*(qsensc(i)-qsensg(i))
        end if
        hfsg(i) =hfsg(i)+fc(i)*qsensg(i)
        hevc(i) =hevc(i)+fc(i)*qevapc(i)
        hevg(i) =hevg(i)+fc(i)*qevapg(i)
        hmfc(i) =hmfc(i)+fc(i)*qphchc(i)
        htc(i,1)=htc(i,1)+fc(i)*(-g12c(i))
        htc(i,2)=htc(i,2)+fc(i)*(g12c(i)-g23c(i))
        htc(i,3)=htc(i,3)+fc(i)*g23c(i)
        ftemp(i)= ftemp(i) + fc(i) * ftempx(i)
        fvap (i)= fvap (i) + fc(i) * fvapx (i)
        rib  (i)= rib  (i) + fc(i) * ribx   (i)
      end if
    end do ! loop 375
  end if
  !
  !     * calculations for bare ground.
  !
  if (nlandg>0) then
    do i=il1,il2
      if (fg(i)>0.) then
        zom(i)=exp(zomlng(i))
        zoh(i)=exp(zoelng(i))
        if (izref==1) then
          zrsldm(i)=zrefm(i)
          zrsldh(i)=zrefh(i)
          zrslfm(i)=zrefm(i)-zom(i)
          zrslfh(i)=zrefh(i)-zom(i)
          zdslm(i)=zdiagm(i)-zom(i)
          zdslh(i)=zdiagh(i)-zom(i)
          tpota(i)=ta(i)+zrslfh(i)*grav/cpres
        else
          zrsldm(i)=zrefm(i)+zom(i)
          zrsldh(i)=zrefh(i)+zom(i)
          zrslfm(i)=zrefm(i)
          zrslfh(i)=zrefh(i)
          zdslm(i)=zdiagm(i)
          zdslh(i)=zdiagh(i)
          tpota(i)=ta(i)
        end if
        zosclm(i)=zom(i)/zrsldm(i)
        zosclh(i)=zoh(i)/zrsldh(i)
        tvirta(i)=tpota(i)*(1.0+0.61*qa(i))
        crib(i)=-grav*zrsldm(i)/(tvirta(i)*va(i)**2)
        drag(i)=drag(i)+fg(i)*(vkc/(log(zrsldm(i))- &
                     zomlng(i)))**2
      end if
    end do ! loop 400
    !
    call tnprep(a1,a2,b1,b2,c2,gdenom,gcoeff, &
                      gconst,cphchg,iwater, &
                      tbar,tctopg,tcbotg, &
                      fg,zpond,tbar1p,delz,tcsnow,zsnow, &
                      isand,ilg,il1,il2,jl,ig)
    isnow=0
    call tsolve(isnow,fg, &
                      qswx,qlwx,qtrans,qsensx,qevapx,evapg, &
                      tsurx,qsurx,gzerog,qfrezg,cdhx,cdmx,z0_momentumx, &
                      z0_heatx, ribx,cflux, &
                      ftempx,fvapx,ilmox,uex,hblx, &
                      qlwin,tpota,qa,va,padry,rhoair, &
                      alvsg,alirg,crib,cphchg,cevap,tvirta, &
                      zosclh,zosclm,zrslfh,zrslfm,zoh,zom,fcor, &
                      gconst,gcoeff,tsfsav(1,4),pcpr, &
                      trsnowg,fssb,alsno, &
                      thliqg,thlmin,delzw,zero,zero,zpond, &
                      iwater,ievap,iterct,isand, &
                      islfd,itg,ilg,ig,il1,il2,jl, nbs,isnoalb, &
                      tstep,tvirts,evbeta,q0sat,resid, &
                      dcflxm,cfluxm,wzero,trtopg,ac,bc, &
                      lzz0,lzz0t,fm,fh,iter,niter,jevap,kf)
    call tnpost(tbarg,g12g,g23g,tpondg,gzerog,qfrezg,gconst, &
                      gcoeff,tbar,tctopg,tcbotg,hcpg,zpond,tsurx, &
                      tbase,tbar1p,a1,a2,b1,b2,c2,fg,iwater, &
                      isand,delz,delzw,ilg,il1,il2,jl,ig)
    !
    !     * diagnostics.
    !
    if (islfd==0) then
      do i=il1,il2
        if (fg(i)>0.) then
          factm=zdslm(i)+zom(i)
          facth=zdslh(i)+zom(i)
          ratiom=sqrt(cdmx(i))*log(factm/zom(i))/vkc
          ratiom=min(ratiom,1.)
          ratioh=sqrt(cdmx(i))*log(facth/zoh(i))/vkc
          ratioh=min(ratioh,1.)
          if (ribx(i)<0.) then
            ratioh=ratioh*cdhx(i)/cdmx(i)
            ratioh=min(ratioh,(facth/zrsldh(i))**(1./3.))
          end if
          stt(i)=tsurx(i)-(min(ratioh,1.))*(tsurx(i)-ta(i))
          sqt(i)=qsurx(i)-(min(ratioh,1.))*(qsurx(i)-qa(i))
          sut(i)=ratiom*uwind(i)
          svt(i)=ratiom*vwind(i)
        end if
      end do ! loop 450
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fg,ilg,il1,il2)
      !
      do i=il1,il2
        if (fg(i)>0.) then
          st (i)=st (i)+fg(i)*stt(i)
          stda (i)=stda (i)+fg(i)*stdat(i)
          sq (i)=sq (i)+fg(i)*sqt(i)
          su (i)=su (i)+fg(i)*sut(i)
          sv (i)=sv (i)+fg(i)*svt(i)
          srh(i)=srh(i)+fg(i)*sht(i)
          sfcubs (i)=sut(i)
          sfcvbs (i)=svt(i)
          ustarbs(i)=va(i)*sqrt(cdmx(i))
        end if
      end do
    else if (islfd==1) then
      call sldiag(sut,svt,stt,sqt, &
                        cdmx,cdhx,uwind,vwind,tpota,qa, &
                        tsurx,qsurx,zom,zoh,fg,zrsldm, &
                        zdslm,zdslh,ilg,il1,il2,jl)
      !
      call screenrh(sht,stdat,stt,sqt,pressg,fg,ilg,il1,il2)
      !
      do i=il1,il2
        if (fg(i)>0.) then
          st (i)=st (i)+fg(i)*stt(i)
          stda (i)=stda (i)+fg(i)*stdat(i)
          sq (i)=sq (i)+fg(i)*sqt(i)
          su (i)=su (i)+fg(i)*sut(i)
          sv (i)=sv (i)+fg(i)*svt(i)
          srh(i)=srh(i)+fg(i)*sht(i)
          sfcubs (i)=sut(i)
          sfcvbs (i)=svt(i)
          ustarbs(i)=va(i)*sqrt(cdmx(i))
        end if
      end do
    else if (islfd==2) then
      call diasurfz(su,sv,st,sq,ilg,uwind,vwind,tsurx,qsurx, &
                          zom,zoh,ilmox,zrslfm,hblx,uex,ftempx,fvapx, &
                          zdslm,zdslh,radj,fg,il1,il2,jl)
    end if
    !
    do i=il1,il2
      if (fg(i)>0.) then
        evppot(i)=evppot(i)+fg(i)*rhoair(i)*cflux(i)* &
                      (q0sat(i)-qa(i))
        acond(i)=acond(i)+fg(i)*cflux(i)
        ilmo(i) =ilmo(i)+fg(i)*ilmox(i)
        ue(i)   =ue(i)+fg(i)*uex(i)
        hbl(i)  =hbl(i)+fg(i)*hblx(i)
        cdh (i) =cdh(i)+fg(i)*cdhx(i)
        cdm (i) =cdm(i)+fg(i)*cdmx(i)
        z0_momentum (i) =z0_momentum(i)+fg(i)*z0_momentumx(i)
        z0_heat (i) =z0_heat(i)+fg(i)*z0_heatx(i)
        tsfsav(i,4)=tsurx(i)

        if (switch_gas_chem) then
          vdragat(i,4) = 1.0 / cflux(i)
          vdrbgat(i,4) = 0.0
          vdrcgat(i,4) = 0.0
        endif

        gtbs(i)=tsurx(i)
        qg(i)=qg(i)+fg(i)*qsurx(i)
        qsens(i)=qsens(i)+fg(i)*qsensx(i)
        qevap(i)=qevap(i)+fg(i)*qevapx(i)
        qlwavg(i)=qlwavg(i)+fg(i)*qlwx(i)
        fsgg(i) =fsgg(i)+fg(i)*qswx(i)
        flgg(i) =flgg(i)+fg(i)*(qlwin(i)-qlwx(i))
        hfsg(i) =hfsg(i)+fg(i)*qsensx(i)
        hevg(i) =hevg(i)+fg(i)*qevapx(i)
        htc(i,1)=htc(i,1)+fg(i)*(-g12g(i))
        htc(i,2)=htc(i,2)+fg(i)*(g12g(i)-g23g(i))
        htc(i,3)=htc(i,3)+fg(i)*g23g(i)
        ftemp(i)= ftemp(i) + fg(i) * ftempx(i)
        fvap (i)= fvap (i) + fg(i) * fvapx (i)
        rib  (i)= rib  (i) + fg(i) * ribx  (i)
      end if
    end do ! loop 475
  end if
  !
  !     * additional diagnostic variables.
  !
  do i=il1,il2
    gt(i)=(qlwavg(i)/sbc)**0.25
    tflux(i)=-qsens(i)/(rhoair(i)*sphair)
    evap(i)=evap(i)+rhow* &
            (fcs(i)*(evapcs(i)+evpcsg(i)) + fgs(i)*evapgs(i) + &
             fc (i)*(evapc (i)+evapcg(i)) + fg (i)*evapg(i))
    if (evppot(i)/=0.0) then
      evapb(i)=evap(i)/evppot(i)
    else
      evapb(i)=0.0
    end if
    if ((fcs(i)+fc(i))>1.0e-5) then
      tac(i)=(fcs(i)*taccs(i)+fc(i)*tacco(i))/(fcs(i)+fc(i))
      qac(i)=(fcs(i)*qaccs(i)+fc(i)*qacco(i))/(fcs(i)+fc(i))
    else
      tac(i)=ta(i)
      qac(i)=qa(i)
    end if
  end do ! loop 500
  !
  return
end subroutine classt
