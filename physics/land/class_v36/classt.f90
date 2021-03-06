subroutine classt (tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
                         thicec, thiceg, hcpc,   hcpg,   tctopc, tcbotc, tctopg, tcbotg, &
                         gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g,   g12cs,  g12gs, &
                         g23c,   g23g,   g23cs,  g23gs,  qfrezc, qfrezg, qmeltc, qmeltg, &
                         evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, tcano,  tcans, &
                         raican, snocan, raicns, snocns, chcap,  chcaps, tpondc, tpondg, &
                         tpndcs, tpndgs, tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
                         iterct, cdh,    cdm,    qsens,  tflux,  qevap,  evap, &
                         evppot, acond,  evapb,  gt,     qg, &
                         st,     su,     sv,     sq,     srh, &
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
                         nbs, isnoalb)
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
  implicit none
  !
  !     * integer :: constants.
  !
  integer :: nlandcs !<
  integer :: nlandgs !<
  integer :: nlandc !<
  integer :: nlandg !<
  integer :: nlandi !<
  integer :: isnow !<
  integer :: n !<
  integer :: nbs !<
  integer :: isnoalb !<
  !
  integer :: itc !<
  integer :: itcg !<
  integer :: itg !<
  integer :: ilg !<
  integer :: il1 !<
  integer :: il2 !<
  integer :: jl !<
  integer :: ic !<
  integer :: ig !<
  integer :: izref !<
  integer :: islfd !<
  integer :: i !<
  integer :: j !<
  !
  !     * output fields.
  !
  real :: tbarc (ilg,ig) !<
  real :: tbarg (ilg,ig) !<
  real :: tbarcs(ilg,ig) !<
  real :: tbargs(ilg,ig) !<
  real :: thliqc(ilg,ig) !<
  real :: thliqg(ilg,ig) !<
  real :: thicec(ilg,ig) !<
  real :: thiceg(ilg,ig) !<
  real :: hcpc  (ilg,ig) !<
  real :: hcpg  (ilg,ig) !<
  real :: tctopc(ilg,ig) !<
  real :: tcbotc(ilg,ig) !<
  real :: tctopg(ilg,ig) !<
  real :: tcbotg(ilg,ig) !<
  real :: htc   (ilg,ig) !<
  real :: tsfsav(ilg,4) !<
  !
  real :: gzeroc(ilg) !<
  real :: gzerog(ilg) !<
  real :: gzrocs(ilg) !<
  real :: gzrogs(ilg) !<
  real :: g12c  (ilg) !<
  real :: g12g  (ilg) !<
  real :: g12cs (ilg) !<
  real :: g12gs (ilg) !<
  real :: g23c  (ilg) !<
  real :: g23g  (ilg) !<
  real :: g23cs (ilg) !<
  real :: g23gs (ilg) !<
  real :: qfrezc(ilg) !<
  real :: qfrezg(ilg) !<
  real :: qmeltc(ilg) !<
  real :: qmeltg(ilg) !<
  real :: evapc (ilg) !<
  real :: evapcg(ilg) !<
  real :: evapg (ilg) !<
  real :: evapcs(ilg) !<
  real :: evpcsg(ilg) !<
  real :: evapgs(ilg) !<
  real :: tcano (ilg) !<
  real :: tcans (ilg) !<
  real :: raican(ilg) !<
  real :: snocan(ilg) !<
  real :: raicns(ilg) !<
  real :: snocns(ilg) !<
  real :: chcap (ilg) !<
  real :: chcaps(ilg) !<
  real :: tpondc(ilg) !<
  real :: tpondg(ilg) !<
  real :: tpndcs(ilg) !<
  real :: tpndgs(ilg) !<
  real :: tsnocs(ilg) !<
  real :: tsnogs(ilg) !<
  real :: wsnocs(ilg) !<
  real :: wsnogs(ilg) !<
  real :: rhoscs(ilg) !<
  real :: rhosgs(ilg) !<
  !
  real :: cdh   (ilg) !<
  real :: cdm   (ilg) !<
  real :: qsens (ilg) !<
  real :: tflux (ilg) !<
  real :: qevap (ilg) !<
  real :: evap  (ilg) !<
  real :: evppot(ilg) !<
  real :: acond (ilg) !<
  real :: evapb (ilg) !<
  real :: wtrg  (ilg) !<
  real :: qlwavg(ilg) !<
  real :: gt    (ilg) !<
  real :: qg    (ilg) !<
  real :: wtable(ilg) !<
  real :: st    (ilg) !<
  real :: su    (ilg) !<
  real :: sv    (ilg) !<
  real :: sq    (ilg) !<
  real :: srh   (ilg) !<
  real :: gtbs  (ilg) !<
  real :: sfcubs(ilg) !<
  real :: sfcvbs(ilg) !<
  real :: ustarbs(ilg) !<
  real :: fsgv  (ilg) !<
  real :: fsgs  (ilg) !<
  real :: fsgg  (ilg) !<
  real :: flgv  (ilg) !<
  real :: flgs  (ilg) !<
  real :: flgg  (ilg) !<
  real :: hfsc  (ilg) !<
  real :: hfss  (ilg) !<
  real :: hfsg  (ilg) !<
  real :: hevc  (ilg) !<
  real :: hevs  (ilg) !<
  real :: hevg  (ilg) !<
  real :: hmfc  (ilg) !<
  real :: hmfn  (ilg) !<
  real :: htcc  (ilg) !<
  real :: htcs  (ilg) !<
  real :: drag  (ilg) !<
  real :: ilmo  (ilg) !<
  real :: ue    (ilg) !<
  real :: hbl   (ilg) !<
  real :: tac   (ilg) !<
  real :: qac   (ilg) !<
  real :: qfcf  (ilg) !<
  real :: qfcl  (ilg) !<
  real :: ftemp (ilg) !<
  real :: fvap  (ilg) !<
  real :: rib   (ilg) !<
  !
  integer, dimension(ilg,6,50) :: iterct !<
  !
  !     * input fields.
  !
  real :: zrefm (ilg) !<
  real :: zrefh (ilg) !<
  real :: zdiagm(ilg) !<
  real :: zdiagh(ilg) !<
  real :: vpd   (ilg) !<
  real :: tadp  (ilg) !<
  real :: rhoair(ilg) !<
  real :: qswinv(ilg) !<
  real :: qswini(ilg) !<
  real :: qlwin (ilg) !<
  real :: uwind (ilg) !<
  real :: vwind (ilg) !<
  real :: ta    (ilg) !<
  real :: qa    (ilg) !<
  real :: padry (ilg) !<
  real :: fc    (ilg) !<
  real :: fg    (ilg) !<
  real :: fcs   (ilg) !<
  real :: fgs   (ilg) !<
  real :: rbcoef(ilg) !<
  real :: fsvf  (ilg) !<
  real :: fsvfs (ilg) !<
  real :: pressg(ilg) !<
  real :: vmod  (ilg) !<
  real :: alvscn(ilg) !<
  real :: alircn(ilg) !<
  real :: alvsg (ilg) !<
  real :: alirg (ilg) !<
  real :: alvscs(ilg) !<
  real :: alircs(ilg) !<
  real :: alvssn(ilg) !<
  real :: alirsn(ilg) !<
  real :: alvsgc(ilg) !<
  real :: alirgc(ilg) !<
  real :: alvssc(ilg) !<
  real :: alirsc(ilg) !<
  real :: trvscn(ilg) !<
  real :: trircn(ilg) !<
  real :: trvscs(ilg) !<
  real :: trircs(ilg) !<
  real :: rc    (ilg) !<
  real :: rcs   (ilg) !<
  real :: frainc(ilg) !<
  real :: fsnowc(ilg) !<
  real :: fraics(ilg) !<
  real :: fsnocs(ilg) !<
  real :: cmassc(ilg) !<
  real :: cmascs(ilg) !<
  real :: disp  (ilg) !<
  real :: disps (ilg) !<
  real :: zomlnc(ilg) !<
  real :: zoelnc(ilg) !<
  real :: zomlng(ilg) !<
  real :: zoelng(ilg) !<
  real :: zomlcs(ilg) !<
  real :: zoelcs(ilg) !<
  real :: zomlns(ilg) !<
  real :: zoelns(ilg) !<
  real :: tpond (ilg) !<
  real :: zpond (ilg) !<
  real :: tbase (ilg) !<
  real :: tcan  (ilg) !<
  real :: tsnow (ilg) !<
  real :: zsnow (ilg) !<
  real :: trsnowc(ilg) !<
  real :: rhosno(ilg) !<
  real :: wsnow (ilg) !<
  real :: radj  (ilg) !<
  real :: pcpr  (ilg) !<
  !
  real :: trsnowg(ilg,nbs) !<
  real :: alsno(ilg,nbs) !<
  real :: fssb(ilg,nbs) !<
  !
  real :: tbar  (ilg,ig) !<
  real :: thliq (ilg,ig) !<
  real :: thice (ilg,ig) !<
  !
  !     * soil property arrays.
  !
  real :: thpor (ilg,ig) !<
  real :: thlret(ilg,ig) !<
  real :: thlmin(ilg,ig) !<
  real :: thfc  (ilg,ig) !<
  real :: thlw  (ilg,ig) !<
  real :: hcps  (ilg,ig) !<
  real :: tcs   (ilg,ig) !<
  real :: delz  (ig) !<
  real :: delzw (ilg,ig) !<
  real :: zbotw (ilg,ig) !<
  real :: froot (ilg,ig) !<
  real :: froots(ilg,ig) !<
  !
  integer, dimension(ilg,ig) :: isand !<
  !
  !     * ctem-related i/o fields.
  !
  real :: ailcg(ilg,ictem) !<
  real :: ailcgs(ilg,ictem) !<
  real :: fcanc(ilg,ictem) !<
  real :: fcancs(ilg,ictem) !<
  real :: co2conc(ilg) !<
  real :: co2i1cg(ilg,ictem) !<
  real :: co2i1cs(ilg,ictem) !<
  real :: co2i2cg(ilg,ictem) !<
  real :: co2i2cs(ilg,ictem) !<
  real :: coszs(ilg) !<
  real :: xdiffus(ilg) !<
  real :: slai(ilg,ictem) !<
  real :: rmatctem(ilg,ictem,ig) !<
  real :: fcancmx(ilg,ictem) !<
  real :: ancsveg(ilg,ictem) !<
  real :: ancgveg(ilg,ictem) !<
  real :: rmlcsveg(ilg,ictem) !<
  real :: rmlcgveg(ilg,ictem) !<
  real :: cfluxcg(ilg) !<
  real :: cfluxcs(ilg) !<
  !
  integer :: ictem !<
  integer :: ictemmod !<
  integer :: l2max !<
  integer :: nol2pfts(ic) !<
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
  real :: tcsnow(ilg) !<
  real :: cevap (ilg) !<
  real :: tbar1p(ilg) !<
  real :: gsnowc(ilg) !<
  real :: gsnowg(ilg) !<
  real :: gsnow(ilg) !<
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
  !     * common block parameters.
  !
  real :: delt !<
  real :: tfrez !<
  real :: rgas !<
  real :: rgasv !<
  real :: grav !<
  real :: sbc !<
  real :: vkc !<
  real :: ct !<
  real :: vmin !<
  real :: tcw !<
  real :: tcice !<
  real :: tcsand !<
  real :: tcclay !<
  real :: tcom !<
  real :: tcdrys !<
  real :: rhosol !<
  real :: rhoom !<
  real :: hcpw !<
  real :: hcpice !<
  real :: hcpsol !<
  real :: hcpom !<
  real :: hcpsnd !<
  real :: hcpcly !<
  real :: sphw !<
  real :: sphice !<
  real :: sphveg !<
  real :: sphair !<
  real :: rhow !<
  real :: rhoice !<
  real :: tcglac !<
  real :: clhmlt !<
  real :: clhvap !<
  real :: delta !<
  real :: cgrav !<
  real :: ckarm !<
  real :: cpd !<
  real :: as !<
  real :: asx !<
  real :: ci !<
  real :: bs !<
  real :: beta !<
  real :: factn !<
  real :: hmin !<
  real :: angmax !<
  !
  common /class1/ delt,tfrez
  common /class2/ rgas,rgasv,grav,sbc,vkc,ct,vmin
  common /class3/ tcw,tcice,tcsand,tcclay,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /phycon/ delta,cgrav,ckarm,cpd
  common /classd2/ as,asx,ci,bs,beta,factn,hmin,angmax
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
                       cdh,    cdm,    qsens,  qevap,  qlwavg, &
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
          tpota(i)=ta(i)+zrslfh(i)*grav/cpd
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
                      qmeltc,raicns,snocns,cdhx,cdmx,ribx,taccs,qaccs, &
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
      call screenrh(sht,stt,sqt,pressg,fcs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fcs(i)>0.) then
          st (i)=st (i)+fcs(i)*stt(i)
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
      call screenrh(sht,stt,sqt,pressg,fcs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fcs(i)>0.) then
          st (i)=st (i)+fcs(i)*stt(i)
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
        tsfsav(i,1)=tsurx(i)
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
          tpota(i)=ta(i)+zrslfh(i)*grav/cpd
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
                      tsurx,qsurx,gsnowg,qmeltg,cdhx,cdmx,ribx,cflux, &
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
      call screenrh(sht,stt,sqt,pressg,fgs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fgs(i)>0.) then
          st (i)=st (i)+fgs(i)*stt(i)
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
      call screenrh(sht,stt,sqt,pressg,fgs,ilg,il1,il2)
      !
      do i=il1,il2
        if (fgs(i)>0.) then
          st (i)=st (i)+fgs(i)*stt(i)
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
        tsfsav(i,2)=tsurx(i)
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
          tpota(i)=ta(i)+zrslfh(i)*grav/cpd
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
                      qfrezc,raican,snocan,cdhx,cdmx,ribx,tacco,qacco, &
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
      call screenrh(sht,stt,sqt,pressg,fc,ilg,il1,il2)
      !
      do i=il1,il2
        if (fc(i)>0.) then
          st (i)=st (i)+fc(i)*stt(i)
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
      call screenrh(sht,stt,sqt,pressg,fc,ilg,il1,il2)
      !
      do i=il1,il2
        if (fc(i)>0.) then
          st (i)=st (i)+fc(i)*stt(i)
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
        tsfsav(i,3)=tsurx(i)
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
          tpota(i)=ta(i)+zrslfh(i)*grav/cpd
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
                      tsurx,qsurx,gzerog,qfrezg,cdhx,cdmx,ribx,cflux, &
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
      call screenrh(sht,stt,sqt,pressg,fg,ilg,il1,il2)
      !
      do i=il1,il2
        if (fg(i)>0.) then
          st (i)=st (i)+fg(i)*stt(i)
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
      call screenrh(sht,stt,sqt,pressg,fg,ilg,il1,il2)
      !
      do i=il1,il2
        if (fg(i)>0.) then
          st (i)=st (i)+fg(i)*stt(i)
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
        tsfsav(i,4)=tsurx(i)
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
end
