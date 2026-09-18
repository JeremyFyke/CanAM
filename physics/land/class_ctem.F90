!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine class_ctem( hfsrol, hflrol, qfsrol, tfxrow, qfxrow, &
                       hfsrot, cdmrot, cdhrot, z0_momentum_rot, z0_heat_rot, &
                       qgrot,  qfsrot, &
                       qgrow,  cdhrow, cdmrow, &
                       efrow, gsnorow, &
                       rof3hrol, rofo3hrol, &
                       fcrol,   fgrol,   fcsrol,       fgsrol, &
                       sfctrow, sfctdrow, sfcqrow,sfcurow,sfcvrow,sfchrow, &
                       csalrol,salbrol,emisrow,csalrot,salbrot,emisrot, &
                       gtrot, snorot,  anrot,rhonrot, fnrot, &
                       tnrot,  ttrot,  tvrot, wvlrot, wvfrot,  mvrot, &
                       znrol, gtrow, &
                       flndrow, &
                       algdvrot,algdnrot,algwvrot,algwnrot, &
                       hmfnrol, dzgrow,porgrow,fcaprow, &
                       beglrol,begrol, &
                       bwglrol, &
                       qfslrol, &
                       rofrol, rofrow, roforol,roforow, &
                       qfnrol, qfvfrol, &
                       fsgvrow,fsggrow,flgvrow,flggrow,hfsvrow,hfsgrow, &
                       hmfvrow,hmfnrow,hfcnrow,        pivfrow,pivlrow, &
                       pinrow, pigrow, qfgrow, qfnrow,qfvlrow,qfvfrow, &
                       fsgnrow,flgnrow,hfsnrow,rofvrow,rofnrow,rovgrow, &
                       wtrvrow,wtrnrow,wtrgrow,hflvrow,hflnrow, &
                       hflgrow,  tgrot,thlqrot,thicrot, wgfrow, wglrow, &
                       hfcgrow,qfvgrow,hmfgrow,gflxrow, petrow,  garow, &
                       rofsrow,rofbrow,wtabrow,ilmorow,  uerow, hblrow, &
                       fcanrot,alvcrot,alicrot,lnz0rot,pamxrot,pamnrot, &
                       cmasrot,rootrot,sandrot,clayrot,orgmrot, &
                       dlzwrot,porgrot, thrrot, thmrot,  birot,psisrot, &
                       grksrot,thrarot,hcpsrot, tcsrot,thfcrot,psiwrot, &
                       thlwrot, socirot,zbtwrot,isndrot,igdrrot, &
                       ulrow,   vlrow, &
                       vmodl,   gustrol,  co2row, dlonrow, &
                       bsfrac, smfrac, gtrowl,snorowl,fnrol, &
                       vmodsbs,gtrowbs,ustarbs,cdml, &
                       fcanrow, lnz0row, &
                       tarow,  qarow,   zrfmrow,zrfhrow, &
                       prerow, sdeprot, drnrot, &
                       tbasrot, fnrow,smltrol, &
                       fsfrot, fdlrot, fsvrot, fsirot, fsgrot, flgrot, &
                       fvgrow, fvnrow,skygrow,skynrow, &
                       cszrow,presrow,  drrow,cldtrol, &
                       tpndrot,zpndrot, tacrot, qacrot,wsnorot,tsfsrot, &
                       tgrow,zpndrow,tbasrow,  anrow,  tnrow,rhonrow, &
                       snorow,  tvrow, wvlrow, wvfrow,  ttrow, &
                       mvrow,wsnorow,farerot, &
                       radj,arearow, &
                       rmatcrot,  rtctmrot,  ailcrot,   paicrot, &
                       slaicrot,  fcancrot,  todfcrot, &
                       ailcgrot,  slairot, &
                       cfcanrot,  calvcrot,  calicrot, &
                       zolncrot,  cmascrot, &
                       co2cg1rot, co2cg2rot, co2cs1rot, co2cs2rot, &
                       cfluxcsrot,cfluxcgrot, &
                       tartl,    fsnowrtl, tcanortl,  tcansrtl, &
                       tbarrtl,  tbarcrtl, tbarcsrtl, tbargrtl, &
                       tbargsrtl,thliqcrtl,thliqgrtl, thicecrtl, &
                       ancsrtl,  ancgrtl,  rmlcsrtl,  rmlcgrtl, &
                       soilcrot, litrcrot, rootcrot,  stemcrot, &
                       gleafcrot,bleafcrot,fallhrot,  posphrot, &
                       leafsrot, growtrot, lastrrot,  lastsrot, &
                       thisylrot,stemhrot, roothrot,  tempcrot, &
                       ailcbrot, bmasvrot, veghrot,   rootdrot, &
                       cvegrot,  cdebrot,  chumrot, &
                       prefrot,  newfrot,  fcolrot, &
                       cvegrow,  cdebrow,  chumrow, &
                       clairow,  cfnprow,  cfnerow, &
                       cfrvrow,  cfgprow,  cfnbrow, &
                       cffvrow,  cffdrow,  cflvrow, &
                       cfldrow,  cflhrow,  cbrnrow, &
                       cfrhrow,  cfhtrow,  cflfrow, &
                       cfrdrow,  cfrgrow,  cfrmrow, &
                       cvglrow,  cvgsrow,  cvgrrow, &
                       cfnlrow,  cfnsrow,  cfnrrow, &
                       ch4hrow,  ch4nrow,  wfrarow, &
                       cw1drow,  cw2drow,  fcolrow,   curfrow, &
                       wetfrow,  wetsrow,  lghtrow, &
                       cfgprol, cfrvrol, cfrhrol, cfrdrol, &
                       refrow, refrot, bcsnrow, bcsnrot, depbrow, &
  !
                       zdmrow,  zdhrow, zbldrow, &
                       vpdrow, tadprow, padrrow, rhoarow, rhsirow, &
                       rpcprow, trpcrow, spcprow, tspcrow, &
                       lfsdbrot,lfsfbrot,lfssbrot, &
  !
  !    following are cmip6 ctem related land cover output variables
  !
                       brfrrow, c3crrow, c4crrow, crpfrow, &
                       c3grrow, c4grrow, grsfrow, bdtfrow, &
                       betfrow, ndtfrow, netfrow, treerow, &
                       vegfrow, c3pfrow, c4pfrow, clndrow, &
  !
                       islfd, itc, itg, itcg, izref, ials, ictemmod, isnoalb, &
                       kstart, kount, gmt, delt, iday, il1, il2, jlat, &
                       savebeg,saverad,save3hr, &
                       asvdrot, asidrot, zsnmin, zsnmax1, zsnmax2, reff0_land, &
                       pregat, & ! used in lakes/oceans components ...
  !
  ! For gas-phase chemistry, if needed:
                       vddprow, vdsfrow, switch_gas_chem, &
  ! New CMIP7 output
                       cvegtreerow, cveggrassrow, vghtreerow, veghrow, thfccmiprow)
  ! ===========================================================================
  !
  !     * Feb 09/2022 - E. Chan.    - Merge updates from CanESM5 v5.1.0.
  !     * Jun 23/2021 - E. Chan.    - Apply syntax update/linter, remove redundant
  !     *                             declarations and modified intent(in)
  !     *                             to intent(inout) as appropriate.
  !     * Mar 17/2020 - E. Chan.    - Land component split out from sfcproc2.
  !
  use psizes_19
  use phys_parm_defs,  only : ap_drngat
  use classw_mod,      only : classw
  use phys_consts,     only : daylnt
  use hydcon,          only : rhow, rhoice, clhmlt, tcsand
  use chem_params_mod, only : nvdep
  use vdep_mod,        only : vdep2
  !
  implicit none
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$

  integer, intent(in) :: kstart  !< Timestep at start of model job \f$[unitless]\f$
  integer, intent(in) :: ials
  integer, intent(in) :: islfd
  integer, intent(in) :: isnoalb
  integer, intent(in) :: itc
  integer, intent(in) :: itcg
  integer, intent(in) :: itg
  integer, intent(in) :: izref
  logical, intent(in) :: switch_gas_chem !< Switch for gas-phase chemistry \f$[unitless]\f$
  real, intent(in) :: save3hr  !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real, intent(in) :: savebeg  !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  real, intent(in) :: reff0_land
  real, intent(in) :: zsnmax1
  real, intent(in) :: zsnmax2
  real, intent(in) :: zsnmin

  !*****************************************************************************
  !     * class (canadian land surface scheme)
  !     * ctem (canadian terrestrial ecosystem model)
  !*****************************************************************************
  !
  !     * surface type information arrays (fractions).
  !
  real, intent(in), dimension(ilg)  :: flndrow !< Variable description\f$[units]\f$
  !
  !     * arrays to calculate soil albedo.
  !
  real, intent(inout), dimension(ilg) :: algwvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: algwnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: algdvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: algdnrot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld,ignd) :: tgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thlqrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thicrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld) :: tpndrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: zpndrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: tbasrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: tvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: wvlrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: wvfrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: ttrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: mvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: tacrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: qacrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,im) :: anrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: tnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: rhonrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: fnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: snorot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: gtrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: farerot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: wsnorot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: refrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: bcsnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: emisrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: cdhrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: z0_momentum_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(inout), dimension(ilg,im) :: z0_heat_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(inout), dimension(ilg,im) :: qgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: hfsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: qfsrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,im,nbs) :: csalrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im,nbs) :: salbrot !< Variable description\f$[units]\f$
  !
  !     * tile aggregates of the above rot fields:
  !
  real, intent(inout), dimension(ilg,nbs) :: csalrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,nbs) :: salbrol !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld,4) :: tsfsrot !< Variable description\f$[units]\f$
  !
  !     * grid-averaged versions of land surface prognostic variables (output).
  !
  real, intent(inout), dimension(ilg,ignd) :: tgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd) :: gflxrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: zpndrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tbasrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: anrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rhonrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wvlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wvfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ttrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: mvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wsnorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: refrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bcsnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: emisrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: depbrow !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: beglrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: begrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bwglrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfslrol !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: qfnrol !<
  real, intent(inout), dimension(ilg) :: qfvfrol !<
  !
  !     * canopy and soil information arrays.
  !     * (the last dimension of most of these arrays is given by
  !     * the number of soil layers (ignd), the number of broad
  !     * vegetation categories (ican), or ican+1.
  !
  real, intent(in), dimension(ilg,ntld,icanp1) :: fcanrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,icanp1) :: alvcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,icanp1) :: alicrot !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld,icanp1) :: lnz0rot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: pamxrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: pamnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: cmasrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: rootrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld,ignd) :: porgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: dlzwrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thrrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thmrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: birot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: psisrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: grksrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thrarot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: hcpsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: tcsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thfcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thlwrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: psiwrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: zbtwrot !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld)      :: drnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld)      :: socirot !< Variable description\f$[units]\f$

  integer, intent(inout), dimension(ilg,ntld,ignd) :: isndrot !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(ilg,ntld) :: igdrrot !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ntld,ignd) :: sandrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: clayrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: orgmrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld)      :: sdeprot !< Variable description\f$[units]\f$
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in), dimension(ilg) :: radj   !< Latitude \f$[radians]\f$
  real, intent(in), dimension(ilg) :: arearow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zrfhrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cszrow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: ulrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vlrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: qarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: presrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: prerow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dlonrow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: cldtrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vmodl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gustrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2row !< Variable description\f$[units]\f$
  !

  !
  !     * land surface diagnostic variables.
  !     * also: for now, the 4 runoff temperature arrays
  !     *       (trof,troo,tros,trob) do **not** have a
  !     *       "ROW" equivilent averaged over the mosaic
  !     *       tiles (only to be eventually used for
  !     *       river routing).
  !
  real, intent(inout), dimension(ilg) :: cdhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tfxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: petrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: garow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: efrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gsnorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctdrow !< 2m dew point temperature \f$[K]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: fcrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: fgrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: fgsrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: fcsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsgvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsgnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsggrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flgvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flgnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flggrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrow !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: hfcnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pivfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pivlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pinrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pigrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfvlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfvfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: roforol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: roforow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofbrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rovgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: drrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtabrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ilmorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: uerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hblrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fsgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: flgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fsfrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fsvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fsirot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fdlrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ignd)    :: hmfgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: hfcgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: qfvgrow !< Variable description\f$[units]\f$
  !
  !     * arrays used for output and display purposes.
  !
  real, intent(inout), dimension(ilg,ignd)    :: wgfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: wglrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: dzgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: porgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: fcaprow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: rof3hrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofo3hrol !< Variable description\f$[units]\f$
  !
  !     * arrays used for other purposes in physics.
  !
  real, intent(inout), dimension(ilg,icanp1)  :: fcanrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,icanp1)  :: lnz0row !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: fvgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fvnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: skygrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: skynrow !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: bsfrac !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: smfrac !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vmodsbs !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: gtrowbs !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: ustarbs !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: cdml !< Variable description\f$[units]\f$
  !real, intent(out),   dimension(ilg) :: cdhl !< Variable description\f$[units]\f$
  !real, intent(out),   dimension(ilg) :: z0_momentum_land !< Variable description\f$[units]\f$
  !real, intent(out),   dimension(ilg) :: z0_heat_land !< Variable description\f$[units]\f$
  !=============================================================================
  !     * ctem variables (dimensioned even if not used).
  !
  real, intent(inout), dimension(ilg,ntld,ican,ignd) :: rmatcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem,ignd) :: rtctmrot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld,icanp1) :: cfcanrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,icanp1) :: calvcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,icanp1) :: calicrot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld,ican) :: ailcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ican) :: paicrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ican) :: slaicrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ican) :: zolncrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ican) :: cmascrot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld,ictem) :: fcancrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: todfcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: ailcgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: slairot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: co2cg1rot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: co2cg2rot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: co2cs1rot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: co2cs2rot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld) :: cfluxcsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: cfluxcgrot !< Variable description\f$[units]\f$
  !
  !     * input fields to main ctem routine from average over
  !     * coupling period of previous coupling cycle.
  !
  real, intent(inout), dimension(ilg,ntld,ignd) :: tbarrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: tbarcrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: tbarcsrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: tbargrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: tbargsrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thliqcrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thliqgrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ignd) :: thicecrtl !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld,ictem) :: ancsrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: ancgrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: rmlcsrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: rmlcgrtl !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld) :: tartl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: fsnowrtl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: tcanortl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: tcansrtl !< Variable description\f$[units]\f$
  !
  !     * input/output fields from main ctem routine.
  !
  real, intent(inout), dimension(ilg,ntld,ictemp1) :: soilcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictemp1) :: litrcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: rootcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: stemcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: gleafcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: bleafcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: fallhrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: posphrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: leafsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: growtrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: lastrrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: lastsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: thisylrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: stemhrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: roothrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,2) :: tempcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: rootdrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: ailcbrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: bmasvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: veghrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,ntld) :: cvegrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: cdebrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: chumrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld) :: fcolrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: cvegrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdebrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: chumrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: clairow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnprow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfgprow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnbrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cffvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cffdrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfldrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cbrnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfhtrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrdrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvglrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvgsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvgrrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnrrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ch4hrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ch4nrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wfrarow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cw1drow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cw2drow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcolrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: cfgprol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrvrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrhrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrdrol !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ictem) :: curfrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: brfrrow !< baresoilFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3crrow !< cropFracC3\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4crrow !< cropFracC4\f$[units]\f$
  real, intent(inout), dimension(ilg) :: crpfrow !< cropFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3grrow !< grassFracC3\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4grrow !< grassFracC4\f$[units]\f$
  real, intent(inout), dimension(ilg) :: grsfrow !< grassFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bdtfrow !< treeFracBdlDcd\f$[units]\f$
  real, intent(inout), dimension(ilg) :: betfrow !< treeFracBdlEvg\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ndtfrow !< treeFracNdlDcd\f$[units]\f$
  real, intent(inout), dimension(ilg) :: netfrow !< treeFracNdlEvg\f$[units]\f$
  real, intent(inout), dimension(ilg) :: treerow !< treeFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vegfrow !< vegFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3pfrow !< c3PftFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4pfrow !< c4PftFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: clndrow !< cLand\f$[units]\f$
  !
  real, intent(in), dimension(ilg) :: wetfrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: wetsrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: lghtrow !< Variable description\f$[units]\f$
  !
  !     * ctem pft fractions.
  !
  real, intent(inout), dimension(ilg,ntld,ictem) :: prefrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,ictem) :: newfrot !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,im) :: asvdrot !<
  real, intent(in), dimension(ilg,im) :: asidrot !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in), dimension(ilg) :: zdmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zdhrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zbldrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: padrrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vpdrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tadprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhoarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rpcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: trpcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: spcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tspcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhsirow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilgm) :: pregat !<

  ! new cmpi7 output
  real, intent(inout), dimension(ilg) :: cvegtreerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cveggrassrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vghtreerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: veghrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd) :: thfccmiprow !< Variable description\f$[units]\f$
 
  integer, intent(in)    :: ictemmod !< Variable description\f$[units]\f$

! Gas-phase chemistry
! Dry deposition for gas-phase chemistry species:
  real, dimension(ilg,nvdep), intent(inout) :: vddprow
  real, dimension(ilg)      , intent(out) :: vdsfrow
  !
  !=============================================================================
  !
  real :: barefrac
  real :: bsf
  real :: facg
  real :: factadd
  real :: farea
  integer :: i
  integer :: ib
  integer :: j
  integer :: k
  integer :: l
  integer :: m
  integer :: nlandc
  integer :: nlandcs
  integer :: nlandg
  integer :: nlandgs
  integer :: nlandi
  integer :: nml
  integer :: ntend
  integer :: ntstart
  real :: reff0
  real :: savectm
  real :: smf
  real :: vmodsbsk
  !
  !     * arrays to calculate soil albedo.
  !
  real, dimension(ilg)     :: algwvgat !<
  real, dimension(ilg)     :: algwngat !<
  real, dimension(ilg)     :: algdvgat !<
  real, dimension(ilg)     :: algdngat !<

  real, dimension(ilgm,ignd) :: tggat !<
  real, dimension(ilgm,ignd) :: thlqgat !<
  real, dimension(ilgm,ignd) :: thicgat !<

  real, dimension(ilgm) :: tpndgat !<
  real, dimension(ilgm) :: zpndgat !<
  real, dimension(ilgm) :: tbasgat !<
  real, dimension(ilgm) :: tvgat !<
  real, dimension(ilgm) :: wvlgat !<
  real, dimension(ilgm) :: wvfgat !<
  real, dimension(ilgm) :: ttgat !<
  real, dimension(ilgm) :: mvgat !<
  real, dimension(ilgm) :: tacgat !<
  real, dimension(ilgm) :: qacgat !<

  real, dimension(ilgm) :: angat !<
  real, dimension(ilgm) :: tngat !<
  real, dimension(ilgm) :: rhongat !<
  real, dimension(ilgm) :: fngat !<
  real, dimension(ilgm) :: snogat !<
  real, dimension(ilgm) :: gtgat !<
  real, dimension(ilgm) :: wsnogat !<
  real, dimension(ilgm) :: refgat !<
  real, dimension(ilgm) :: bcsngat !<
  real, dimension(ilgm) :: emisgat !<

  real, dimension(ilgm,nbs) :: csalgat !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: salbgat !< Variable description\f$[units]\f$
  real, dimension(ilgm,4) :: tsfsgat !<
  !
  real, dimension(ilgm,ignd) :: gflxgat !<
  real, dimension(ilgm) :: depbgat !<
  real, dimension(ilgm) :: tzsgat !<
  real, dimension(ilgm) :: tcsngat !<
  real, dimension(ilgm) :: gsnogat !<
  !
  !     * local gathered arrays.
  !
  real, dimension(ilgm) :: pcsngat !<
  real, dimension(ilgm) :: gcgat !<
  real, dimension(ilgm) :: gtrowbsgat !<
  real, dimension(ilgm) :: sfcubsgat !<
  real, dimension(ilgm) :: sfcvbsgat !<
  real, dimension(ilgm) :: ustarbsgat !<
  !
  !     * gather-scatter index arrays.
  !
  integer, dimension(ilgm) :: ilmos !<
  integer, dimension(ilgm) :: jlmos !<
  !
  !     * canopy and soil information arrays.
  !     * (the last dimension of most of these arrays is given by
  !     * the number of soil layers (ignd), the number of broad
  !     * vegetation categories (ican), or ican+1.
  !
  real, dimension(ilgm,icanp1)   :: fcangat !<
  real, dimension(ilgm,icanp1)   :: lnz0gat !<
  real, dimension(ilgm,icanp1)   :: alvcgat !<
  real, dimension(ilgm,icanp1)   :: alicgat !<
  !
  real, dimension(ilgm,ican)     :: pamxgat !<
  real, dimension(ilgm,ican)     :: pamngat !<
  real, dimension(ilgm,ican)     :: cmasgat !<
  real, dimension(ilgm,ican)     :: rootgat !<
  !
  real, dimension(ilgm,ignd)     :: porggat !<
  real, dimension(ilgm,ignd)     :: dlzwgat !<
  real, dimension(ilgm,ignd)     :: thrgat !<
  real, dimension(ilgm,ignd)     :: thmgat !<
  real, dimension(ilgm,ignd)     :: bigat !<
  real, dimension(ilgm,ignd)     :: psisgat !<
  real, dimension(ilgm,ignd)     :: grksgat !<
  real, dimension(ilgm,ignd)     :: thragat !<
  real, dimension(ilgm,ignd)     :: hcpsgat !<
  real, dimension(ilgm,ignd)     :: tcsgat !<
  real, dimension(ilgm,ignd)     :: thfcgat !<
  real, dimension(ilgm,ignd)     :: THFC_CMIPgat !<
  real, dimension(ilg,ntld,ignd) :: THFC_CMIProt !<
  real, dimension(ilgm,ignd)     :: thlwgat !<
  real, dimension(ilgm,ignd)     :: psiwgat !<
  real, dimension(ilgm,ignd)     :: zbtwgat !<
  !
  real, dimension(ilgm)          :: drngat !<

  integer, dimension(ilgm,ignd) :: isndgat !<
  integer, dimension(ilgm) :: igdrgat !<

  real, dimension(ilgm,ignd)     :: sandgat !<
  real, dimension(ilgm,ignd)     :: claygat !<

  real, dimension(ilgm)          :: sdepgat !<
  !
  real, dimension(ilg,ntld,ican) :: rsmnrot !<
  real, dimension(ilg,ntld,ican) :: qa50rot !<
  real, dimension(ilg,ntld,ican) :: vpdarot !<
  real, dimension(ilg,ntld,ican) :: vpdbrot !<
  real, dimension(ilg,ntld,ican) :: psgarot !<
  real, dimension(ilg,ntld,ican) :: psgbrot !<
  real, dimension(ilg,ntld,ican) :: paidrot !<
  real, dimension(ilg,ntld,ican) :: hgtdrot !<
  real, dimension(ilg,ntld,ican) :: acvdrot !<
  real, dimension(ilg,ntld,ican) :: acidrot !<
  real, dimension(ilgm,ican) :: rsmngat !<
  real, dimension(ilgm,ican) :: qa50gat !<
  real, dimension(ilgm,ican) :: vpdagat !<
  real, dimension(ilgm,ican) :: vpdbgat !<
  real, dimension(ilgm,ican) :: psgagat !<
  real, dimension(ilgm,ican) :: psgbgat !<
  real, dimension(ilgm,ican) :: paidgat !<
  real, dimension(ilgm,ican) :: hgtdgat !<
  real, dimension(ilgm,ican) :: acvdgat !<
  real, dimension(ilgm,ican) :: acidgat !<
  !
  real, dimension(ilg,ntld) :: xslprot !<
  real, dimension(ilg,ntld) :: grkfrot !<
  real, dimension(ilg,ntld) :: wfsfrot !<
  real, dimension(ilg,ntld) :: wfcirot !<
  real, dimension(ilg,ntld) :: agvdrot !<
  real, dimension(ilg,ntld) :: agidrot !<
  real, dimension(ilg,ntld) :: zsnlrot !<
  real, dimension(ilg,ntld) :: zplgrot !<
  real, dimension(ilg,ntld) :: zplsrot !<
  real, dimension(ilgm) :: xslpgat !<
  real, dimension(ilgm) :: grkfgat !<
  real, dimension(ilgm) :: wfsfgat !<
  real, dimension(ilgm) :: wfcigat !<
  real, dimension(ilgm) :: agvdgat !<
  real, dimension(ilgm) :: agidgat !<
  real, dimension(ilgm) :: zsnlgat !<
  real, dimension(ilgm) :: zplggat !<
  real, dimension(ilgm) :: zplsgat !<
  !
  real, dimension(ilgm) :: asvdgat !<
  real, dimension(ilgm) :: asidgat !<
  !
  real, dimension(ilg) :: z0orrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ggeorow !< Variable description\f$[units]\f$

  real, dimension(ilgm) :: zrfmgat !<
  real, dimension(ilgm) :: zrfhgat !<
  real, dimension(ilgm) :: zdmgat !<
  real, dimension(ilgm) :: zdhgat !<
  real, dimension(ilgm) :: zbldgat !<
  real, dimension(ilgm) :: cszgat !<
  real, dimension(ilgm) :: ulgat !<
  real, dimension(ilgm) :: vlgat !<
  real, dimension(ilgm) :: tagat !<
  real, dimension(ilgm) :: qagat !<
  real, dimension(ilgm) :: presgat !<
  real, dimension(ilgm) :: padrgat !<
  real, dimension(ilgm) :: vpdgat !<
  real, dimension(ilgm) :: tadpgat !<
  real, dimension(ilgm) :: rhoagat !<
  real, dimension(ilgm) :: rpcpgat !<
  real, dimension(ilgm) :: trpcgat !<
  real, dimension(ilgm) :: spcpgat !<
  real, dimension(ilgm) :: tspcgat !<
  real, dimension(ilgm) :: rhsigat !<
  real, dimension(ilgm) :: dlongat !<
  real, dimension(ilgm) :: radjgat !<
  real, dimension(ilgm) :: z0orgat !<
  real, dimension(ilgm) :: ggeogat !<
  real, dimension(ilgm) :: cldtgat !<
  real, dimension(ilgm) :: vmodgat !<
  real, dimension(ilgm) :: gustgat !<
  real, dimension(ilgm) :: co2gat !<
  !
  real, dimension(ilgm,nbs) :: fsfbgat !<
  real, dimension(ilgm,nbs) :: fssbgat !<
  real, dimension(ilgm,nbs) :: fsdbgat !<
  !
  integer, dimension(ilgm,6,50) :: itctgat !<

  real, dimension(ilgm) :: cdhgat !<
  real, dimension(ilgm) :: cdmgat !<
  real, dimension(ilgm) :: z0_momentum_gat !<
  real, dimension(ilgm) :: z0_heat_gat !<
  real, dimension(ilgm) :: hfsgat !<
  real, dimension(ilgm) :: tfxgat !<
  real, dimension(ilgm) :: hflgat !<
  real, dimension(ilgm) :: qfsgat !<
  real, dimension(ilgm) :: qfxgat !<
  real, dimension(ilgm) :: petgat !<
  real, dimension(ilgm) :: gagat !<
  real, dimension(ilgm) :: efgat !<
  real, dimension(ilgm) :: qggat !<
  real, dimension(ilgm) :: alswgat !<
  real, dimension(ilgm) :: allwgat !<
  real, dimension(ilgm) :: sfctgat !<
  real, dimension(ilgm) :: sfctdgat !<
  real, dimension(ilgm) :: sfcugat !<
  real, dimension(ilgm) :: sfcvgat !<
  real, dimension(ilgm) :: sfcqgat !<
  real, dimension(ilgm) :: sfchgat !<
  real, dimension(ilgm) :: fsgvgat !<
  real, dimension(ilgm) :: fsgngat !<
  real, dimension(ilgm) :: fsgggat !<
  real, dimension(ilgm) :: flgvgat !<
  real, dimension(ilgm) :: flgngat !<
  real, dimension(ilgm) :: flgggat !<
  real, dimension(ilgm) :: hfsvgat !<
  real, dimension(ilgm) :: hfsngat !<
  real, dimension(ilgm) :: hfsggat !<
  real, dimension(ilgm) :: hflvgat !<
  real, dimension(ilgm) :: hflngat !<
  real, dimension(ilgm) :: hflggat !<
  real, dimension(ilgm) :: hmfvgat !<
  real, dimension(ilgm) :: hmfngat !<
  real, dimension(ilgm) :: hfcvgat !<
  real, dimension(ilgm) :: hfcngat !<
  real, dimension(ilgm) :: pivfgat !<
  real, dimension(ilgm) :: pivlgat !<
  real, dimension(ilgm) :: pingat !<
  real, dimension(ilgm) :: piggat !<
  real, dimension(ilgm) :: qfggat !<
  real, dimension(ilgm) :: qfngat !<
  real, dimension(ilgm) :: qfvlgat !<
  real, dimension(ilgm) :: qfvfgat !<
  real, dimension(ilgm) :: rofgat !<
  real, dimension(ilgm) :: rofogat !<
  real, dimension(ilgm) :: rofsgat !<
  real, dimension(ilgm) :: rofbgat !<
  real, dimension(ilgm) :: trofgat !<
  real, dimension(ilgm) :: troogat !<
  real, dimension(ilgm) :: trosgat !<
  real, dimension(ilgm) :: trobgat !<
  real, dimension(ilgm) :: rofvgat !<
  real, dimension(ilgm) :: rofngat !<
  real, dimension(ilgm) :: rovggat !<
  real, dimension(ilgm) :: wtrvgat !<
  real, dimension(ilgm) :: wtrngat !<
  real, dimension(ilgm) :: wtrggat !<
  real, dimension(ilgm) :: drgat !<
  real, dimension(ilgm) :: wtabgat !<
  real, dimension(ilgm) :: ilmogat !<
  real, dimension(ilgm) :: uegat !<
  real, dimension(ilgm) :: hblgat !<
  real, dimension(ilgm) :: zngat !<
  real, dimension(ilgm) :: smltgat !<
  real, dimension(ilgm) :: ftemp !<
  real, dimension(ilgm) :: fvap !<
  real, dimension(ilgm) :: rib !<
  real, dimension(ilgm) :: fsggat !<
  real, dimension(ilgm) :: flggat !<
  real, dimension(ilgm) :: fsfgat !<
  real, dimension(ilgm) :: fsvgat !<
  real, dimension(ilgm) :: fsigat !<
  real, dimension(ilgm) :: fdlgat !<
  !
  real, dimension(ilgm,ignd)   :: hmfggat !<
  real, dimension(ilgm,ignd)   :: hfcggat !<
  real, dimension(ilgm,ignd)   :: qfvggat !<
!
! Gas-phase chemistry
! Work arrays for CLASS variables when calculating dry deposition. Values are
! returned by calls to classa.F90 and classt.F90.
  real, dimension(ilgm,4) :: vdragat, vdrbgat, vdrcgat  !<
  real, dimension(ilgm) :: vdlagat, vdlsgat  !<
! Local work arrays for calculation of dry deposition
  real, dimension(ilgm,nvdep) :: vdepgat  !< velocity for gas-phase chemistry
  real, dimension(ilgm)       :: vdsfgat  !< velocity for gas-phase chemistry
  !
  !     * arrays defined to pass information between the three major
  !     * subsections of class ("CLASSA", "CLASST" and "CLASSW").
  !
  real, dimension(ilgm,ignd) :: tbarc !<
  real, dimension(ilgm,ignd) :: tbarg !<
  real, dimension(ilgm,ignd) :: tbarcs !<
  real, dimension(ilgm,ignd) :: tbargs !<
  real, dimension(ilgm,ignd) :: thliqc !<
  real, dimension(ilgm,ignd) :: thliqg !<
  real, dimension(ilgm,ignd) :: thicec !<
  real, dimension(ilgm,ignd) :: thiceg !<
  real, dimension(ilgm,ignd) :: froot !<
  real, dimension(ilgm,ignd) :: froots !<
  real, dimension(ilgm,ignd) :: hcpc !<
  real, dimension(ilgm,ignd) :: hcpg !<
  real, dimension(ilgm,ignd) :: tctopc !<
  real, dimension(ilgm,ignd) :: tcbotc !<
  real, dimension(ilgm,ignd) :: tctopg !<
  real, dimension(ilgm,ignd) :: tcbotg !<

  real, dimension(ilgm) :: fc !<
  real, dimension(ilgm) :: fg !<
  real, dimension(ilgm) :: fcs !<
  real, dimension(ilgm) :: fgs !<
  real, dimension(ilgm) :: rbcoef !<
  real, dimension(ilgm) :: fsvf !<
  real, dimension(ilgm) :: fsvfs !<
  real, dimension(ilgm) :: alvscn !<
  real, dimension(ilgm) :: alircn !<
  real, dimension(ilgm) :: alvsg !<
  real, dimension(ilgm) :: alirg !<
  real, dimension(ilgm) :: alvscs !<
  real, dimension(ilgm) :: alircs !<
  real, dimension(ilgm) :: alvssn !<
  real, dimension(ilgm) :: alirsn !<
  real, dimension(ilgm) :: alvsgc !<
  real, dimension(ilgm) :: alirgc !<
  real, dimension(ilgm) :: alvssc !<
  real, dimension(ilgm) :: alirsc !<
  real, dimension(ilgm) :: trvscn !<
  real, dimension(ilgm) :: trircn !<
  real, dimension(ilgm) :: trvscs !<
  real, dimension(ilgm) :: trircs !<
  real, dimension(ilgm) :: rc !<
  real, dimension(ilgm) :: rcs !<
  real, dimension(ilgm) :: frainc !<
  real, dimension(ilgm) :: fsnowc !<
  real, dimension(ilgm) :: fraics !<
  real, dimension(ilgm) :: fsnocs !<
  real, dimension(ilgm) :: qlwavg !<
  real, dimension(ilgm) :: cmassc !<
  real, dimension(ilgm) :: cmascs !<
  real, dimension(ilgm) :: disp !<
  real, dimension(ilgm) :: disps !<
  real, dimension(ilgm) :: zomlnc !<
  real, dimension(ilgm) :: zoelnc !<
  real, dimension(ilgm) :: zomlng !<
  real, dimension(ilgm) :: zoelng !<
  real, dimension(ilgm) :: zomlcs !<
  real, dimension(ilgm) :: zoelcs !<
  real, dimension(ilgm) :: zomlns !<
  real, dimension(ilgm) :: zoelns !<
  real, dimension(ilgm) :: trsnowc !<
  real, dimension(ilgm) :: chcap !<
  real, dimension(ilgm) :: chcaps !<
  real, dimension(ilgm) :: gzeroc !<
  real, dimension(ilgm) :: gzerog !<
  real, dimension(ilgm) :: gzrocs !<
  real, dimension(ilgm) :: gzrogs !<
  real, dimension(ilgm) :: g12c !<
  real, dimension(ilgm) :: g12g !<
  real, dimension(ilgm) :: g12cs !<
  real, dimension(ilgm) :: g12gs !<
  real, dimension(ilgm) :: g23c !<
  real, dimension(ilgm) :: g23g !<
  real, dimension(ilgm) :: g23cs !<
  real, dimension(ilgm) :: g23gs !<
  real, dimension(ilgm) :: qfrezc !<
  real, dimension(ilgm) :: qfrezg !<
  real, dimension(ilgm) :: qmeltc !<
  real, dimension(ilgm) :: qmeltg !<
  real, dimension(ilgm) :: evapc !<
  real, dimension(ilgm) :: evapcg !<
  real, dimension(ilgm) :: evapg !<
  real, dimension(ilgm) :: evapcs !<
  real, dimension(ilgm) :: evpcsg !<
  real, dimension(ilgm) :: evapgs !<
  real, dimension(ilgm) :: tcano !<
  real, dimension(ilgm) :: tcans !<
  real, dimension(ilgm) :: raican !<
  real, dimension(ilgm) :: snocan !<
  real, dimension(ilgm) :: raicns !<
  real, dimension(ilgm) :: snocns !<
  real, dimension(ilgm) :: cwlcap !<
  real, dimension(ilgm) :: cwfcap !<
  real, dimension(ilgm) :: cwlcps !<
  real, dimension(ilgm) :: cwfcps !<
  real, dimension(ilgm) :: tsnocs !<
  real, dimension(ilgm) :: tsnogs !<
  real, dimension(ilgm) :: rhoscs !<
  real, dimension(ilgm) :: rhosgs !<
  real, dimension(ilgm) :: wsnocs !<
  real, dimension(ilgm) :: wsnogs !<
  real, dimension(ilgm) :: tpondc !<
  real, dimension(ilgm) :: tpondg !<
  real, dimension(ilgm) :: tpndcs !<
  real, dimension(ilgm) :: tpndgs !<
  real, dimension(ilgm) :: zplmcs !<
  real, dimension(ilgm) :: zplmgs !<
  real, dimension(ilgm) :: zplimc !<
  real, dimension(ilgm) :: zplimg !<
  !
  real, dimension(ilgm,nbs) :: altg !<
  real, dimension(ilgm,nbs) :: alsno !<
  real, dimension(ilgm,nbs) :: trsnowg !<
  !
  !     * diagnostic arrays used for checking energy and water
  !     * balances.
  !
  real, dimension(ilgm) :: ctvstp !<
  real, dimension(ilgm) :: ctsstp !<
  real, dimension(ilgm) :: ct1stp !<
  real, dimension(ilgm) :: ct2stp !<
  real, dimension(ilgm) :: ct3stp !<
  real, dimension(ilgm) :: wtvstp !<
  real, dimension(ilgm) :: wtsstp !<
  real, dimension(ilgm) :: wtgstp !<
  !
  !===========================================================================
  !     * internal arrays to support 4-band solar for land surface.
  !
  real, intent(in), dimension(ilg,im,nbs) :: lfsdbrot !<
  real, intent(in), dimension(ilg,im,nbs) :: lfsfbrot !<
  real, intent(in), dimension(ilg,im,nbs) :: lfssbrot !<
  !
  integer :: spinfast !<
  integer :: phtsynon !<
  integer :: dynvegon !<
  integer :: lnduseon !<
  real :: ctmdeltat !<
  logical :: dofire !<
  logical :: balcheck !<
  real :: gcmin !<
  real :: gcmax !<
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
  !
  !     * ctem gathered fields (exist only if running ctem).
  !
  real, dimension(ilgm,ican,ignd) :: rmatcgat !<
  real, dimension(ilgm,ictem,ignd) :: rtctmgat !<

  real :: cfcangat(ilgm,ican) !<
  real :: calvcgat(ilgm,ican) !<
  real :: calicgat(ilgm,ican) !<

  real :: ailcgat (ilgm,ican) !<
  real :: paicgat (ilgm,ican) !<
  real :: slaicgat(ilgm,ican) !<
  real :: zolncgat(ilgm,ican) !<
  real :: cmascgat(ilgm,ican) !<

  real :: fcancgat (ilgm,ictem) !<
  real :: sum_fcancgat (ilgm)
  real :: todfcgat (ilgm,ictem) !<
  real :: ailcggat (ilgm,ictem) !<
  real :: slaigat  (ilgm,ictem) !<
  real :: co2cg1gat(ilgm,ictem) !<
  real :: co2cg2gat(ilgm,ictem) !<
  real :: co2cs1gat(ilgm,ictem) !<
  real :: co2cs2gat(ilgm,ictem) !<

  real :: cfluxcsgat(ilgm) !<
  real :: cfluxcggat(ilgm) !<
  !
  !     * input fields to main ctem routine from average over
  !     * coupling period of previous coupling cycle.
  !
  real :: tbargtl  (ilgm,ignd) !<
  real :: tbarcgtl (ilgm,ignd) !<
  real :: tbarcsgtl(ilgm,ignd) !<
  real :: tbarggtl (ilgm,ignd) !<
  real :: tbargsgtl(ilgm,ignd) !<
  real :: thliqcgtl(ilgm,ignd) !<
  real :: thliqggtl(ilgm,ignd) !<
  real :: thicecgtl(ilgm,ignd) !<
  !
  real :: ancsgtl  (ilgm,ictem) !<
  real :: ancggtl  (ilgm,ictem) !<
  real :: rmlcsgtl (ilgm,ictem) !<
  real :: rmlcggtl (ilgm,ictem) !<
  !
  real :: tagtl    (ilgm) !<
  real :: fsnowgtl (ilgm) !<
  real :: tcanogtl (ilgm) !<
  real :: tcansgtl (ilgm) !<
  !
  !     * input/output fields from main ctem routine.
  !
  real    :: soilcgat (ilgm,ictemp1) !<
  real    :: litrcgat (ilgm,ictemp1) !<
  real    :: rootcgat (ilgm,ictem) !<
  real    :: stemcgat (ilgm,ictem) !<
  real    :: gleafcgat(ilgm,ictem) !<
  real    :: bleafcgat(ilgm,ictem) !<
  real    :: fallhgat (ilgm,ictem) !<
  real    :: growtgat (ilgm,ictem) !<
  real    :: lastrgat (ilgm,ictem) !<
  real    :: lastsgat (ilgm,ictem) !<
  real    :: thisylgat(ilgm,ictem) !<
  real    :: stemhgat (ilgm,ictem) !<
  real    :: roothgat (ilgm,ictem) !<
  real    :: rootdgat (ilgm,ictem) !<
  real    :: ailcbgat (ilgm,ictem) !<
  real    :: bmasvgat (ilgm,ictem) !<
  real    :: veghgat  (ilgm,ictem) !<

  integer :: posphgat (ilgm,ictem) !<
  integer :: leafsgat (ilgm,ictem) !<
  integer :: tempcgat (ilgm,2) !<
  !
  real :: cveggat(ilgm) !<
  real :: cdebgat(ilgm) !<
  real :: chumgat(ilgm) !<
  real :: claigat(ilgm) !<
  real :: cfnpgat(ilgm) !<
  real :: cfnegat(ilgm) !<
  real :: cfrvgat(ilgm) !<
  real :: cfgpgat(ilgm) !<
  real :: cfnbgat(ilgm) !<
  real :: cffvgat(ilgm) !<
  real :: cffdgat(ilgm) !<
  real :: cflvgat(ilgm) !<
  real :: cfldgat(ilgm) !<
  real :: cflhgat(ilgm) !<
  real :: cbrngat(ilgm) !<
  real :: cfrhgat(ilgm) !<
  real :: cfhtgat(ilgm) !<
  real :: cflfgat(ilgm) !<
  real :: cfrdgat(ilgm) !<
  real :: cfrggat(ilgm) !<
  real :: cfrmgat(ilgm) !<
  real :: cvglgat(ilgm) !<
  real :: cvgsgat(ilgm) !<
  real :: cvgrgat(ilgm) !<
  real :: cfnlgat(ilgm) !<
  real :: cfnsgat(ilgm) !<
  real :: cfnrgat(ilgm) !<
  real :: ch4hgat(ilgm) !<
  real :: ch4ngat(ilgm) !<
  real :: wfragat(ilgm) !<
  real :: cw1dgat(ilgm) !<
  real :: cw2dgat(ilgm) !<
  real :: fcolgat(ilgm) !<
  real :: areagat(ilgm) !<
  !
  real :: wetfgat(ilgm) !<
  real :: wetsgat(ilgm) !<
  real :: lghtgat(ilgm) !<
  !
  !     * ctem pft fractions.
  !
  real :: prefgat (ilgm,ictem) !<
  real :: newfgat (ilgm,ictem) !<
  !
  !     * internal work fields for main ctem subroutine.
  !
  real :: pfcancmx(ilgm,ictem) !<
  real :: nfcancmx(ilgm,ictem) !<
  real :: tltrleaf(ilgm,ictem) !<
  real :: tltrroot(ilgm,ictem) !<
  real :: tltrstem(ilgm,ictem) !<
  real :: leaflitr(ilgm,ictem) !<
  real :: roottemp(ilgm,ictem) !<

  real :: rml     (ilgm) !<
  real :: rmr     (ilgm) !<
  real :: rms     (ilgm) !<
  real :: probfire(ilgm) !<
  real :: hetrores(ilgm) !<
  real :: soilresp(ilgm) !<
  !
  !     * internal work fields for accumulating diurnal-average
  !     * fields to be used at next timestep for class.
  !
  real :: ancggat (ilgm,ictem) !<
  real :: ancsgat (ilgm,ictem) !<
  real :: rmlcggat(ilgm,ictem) !<
  real :: rmlcsgat(ilgm,ictem) !<
  !
  !     * other internal work fields for ctem.
  !
  real :: xdiffus(ilgm) !<
  real :: fracsum(ilgm) !<
  real :: popdin(ilgm) !<
  !
  !     * internal work arrays for ctem passed between classa and classt.
  !
  real :: ailcgsgat(ilgm,ictem) !<
  real :: fcancggat(ilgm,ictem) !<
  real :: fcancsgat(ilgm,ictem) !<
#include "ctem_time.h"
  !
  !     * additional control switches. "IDISP" controls whether a canopy
  !     * displacement height is used in determining surface roughness
  !     * (idisp=1) or not (idisp=0), while "ILW" controls whether
  !     * "FDLROL" contains just the downward l/w radiation (ilw=1), as
  !     * is case for the gcm, or the net l/w radiation (ilw=2), as might
  !     * be the case for some datasets which drive stand-alone versions
  !     * of the class subroutines.
  !
  integer, parameter :: idisp = 0
  integer, parameter :: ilw = 1
  !
  !     * the following switches select different run options.
  !
  !     * itc, itcg and itg are switches to choose the iteration scheme to
  !     * be used in calculating the canopy or ground surface temperature
  !     * respectively.  if the switch is set to 1, a bisection method is
  !     * used; if to 2, the newton-raphson method is used.
  !     * these are made consistent with the choice of isfld, since
  !     * for now (subject to change by diana later) each of the two
  !     * surface flux layer schemes only support one of the iteration
  !     * methods.
  !
  !     * if iwf=0, only overland flow and baseflow are modelled, and
  !     * the ground surface slope is not modelled.
  !     * if iwf=n (0<n<4), the watflood calculations of overland flow
  !     * and interflow are performed; interflow is drawn from the top
  !     * n soil layers.
  !
  !     * if ipai, ihgt, ialc, ials and ialg are zero, the values of
  !     * plant area index, vegetation height, canopy albedo, snow albedo
  !     * and soil albedo respectively calculated by class are used.
  !     * if any of these switches is set to 1, the value of the
  !     * corresponding parameter calculated by class is overridden by
  !     * a user-supplied input value.
  !     * these are useful mainly for specialized stand-alone class runs.
  !     * normally, they should be set to 0.
  !
  integer, parameter :: iwf   = 0
  !
  !     * ials is passed in via the call.
  integer, parameter :: ipai = 0
  integer, parameter :: ihgt = 0
  integer, parameter :: ialc = 0
  integer, parameter :: ialg = 0

  rsmnrot(:, :, 1) = 200.0
  rsmnrot(:, :, 2) = 125.0
  rsmnrot(:, :, 3) = 85.0
  rsmnrot(:, :, 4) = 100.0
!
  qa50rot(:, :, 1) = 30.0
  qa50rot(:, :, 2) = 40.0
  qa50rot(:, :, 3:4) = 30.0
!
  vpdarot(:, :, 1) = 0.65
  vpdarot(:, :, 2:4) = 0.50
!
  vpdbrot(:, :, 1) = 1.05
  vpdbrot(:, :, 2) = 0.60
  vpdbrot(:, :, 3:4) = 1.00
!
  psgarot = 100.0
  psgbrot =   5.0
  paidrot =   1.0
  hgtdrot =   1.0
  acvdrot =   1.0
  acidrot =   1.0
!
  xslprot = 1.0
  grkfrot = 1.0
  wfsfrot = 1.0
  wfcirot = 1.0
  agvdrot = 1.0
  agidrot = 1.0
  zplgrot = 1.0
  zplsrot = 1.0
!
  balcheck=.false.
  !
  !***********************************************************************
  !     * land component.
  !***********************************************************************
  !     * initialize sampled variables prior to averaging.
  !     * note !: this is only to be done for fields not accumulated
  !     *        over saverad or other saving intervals, since
  !     *        these are zeroed out after saving !
  !
  wtabrow=0. ; ilmorow=0. ; hblrow=0.  ; uerow=0.
  tgrow=0.   ; zpndrow=0. ; tbasrow=0.
  tvrow=0.   ; wvlrow=0.  ; wvfrow=0.
  ttrow=0.   ; mvrow=0.   ; wsnorow=0.
  wgfrow=0.  ; wglrow=0.  ; dzgrow=0.  ; porgrow=0.  ; fcaprow=0. ;  thfccmiprow=0.
  bsfrac=0.  ; smfrac=0.  ; gtrowbs=0. ; vmodsbs=0.
  ustarbs=0. ; cdml=0.    ; fcanrow=0. ; lnz0row=0.
  fcrol=0.   ; fgrol=0.   ; fcsrol=0.  ; fgsrol=0.
  !
  vdsfrow = 0.0
  !
  !-----------------------------------------------------------------------
  !     * calculate indices for land gather/scatter in mosaic framework.
  !
  ntstart = 1
  ntend   = ntld
  call gatprep (ilmos,jlmos,farerot, &
                    nml,ntstart,ntend,im,ilg,ilgm,il1,il2)
  !-----------------------------------------------------------------------
  if (nml > 0) then
    !-----------------------------------------------------------------------
    ! * set choice of itteration paramater based on chosen surface
    ! * layer flux scheme. (moved out of land component).
    !
    !        if (islfd<2) then
    !          itc=1
    !          itg=1
    !          itcg=1
    !        else
    !          CALL XIT('SFCPROC2',-6)
    !        end if
    !-----------------------------------------------------------------
    !        * set the (rpn) orographic roughness height.
    !
    z0orrow = 0.
    !
    !        * set the limit for snow depth (used in classa).
    !
    zsnlrot = 0.10
    !
    !        * set the geothermal heat flux.
    !
    ggeorow=0.
    !
    if (kount==kstart) then
      !
      !          * set various thermal and hydrological :: properties.
      !          * note that this is done over land tiles only.
      !
      call classb(porgrot,thrrot,thmrot,birot,psisrot,grksrot, &
                  thrarot,hcpsrot,tcsrot,thfcrot,thlwrot,psiwrot, &
                  dlzwrot,zbtwrot, &
                  algwvrot,algwnrot,algdvrot,algdnrot, &
                  sandrot,clayrot,orgmrot,socirot,delz,zbot, &
                  sdeprot,isndrot,igdrrot,tcsand, &
                  ilg,ntld,il1,il2,ntld,ignd,THFC_CMIProt)
    end if
    !-----------------------------------------------------------------------
    ! * Zero out gathered variables.
    ! * These are fields that exist for the water tile also.
    !
    cdhgat=0.  ; cdmgat=0.  ; hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    z0_momentum_gat=0.; z0_heat_gat=0.
    qfxgat=0.  ; hflgat=0.  ; efgat=0.   ; qggat=0.
    sfctgat=0. ; sfctdgat = 0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    zngat=0.   ; smltgat=0. ; fngat=0.   ; drgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0.
    rofngat=0. ; wtrngat=0. ; wtrggat=0.
    !
    ! * These are the rest.
    !
    gflxgat=0.

    alswgat=0. ; allwgat=0.
    fsgvgat=0. ; fsgngat=0. ; fsgggat=0. ; flgvgat=0. ; flgngat=0.
    flgggat=0. ; hfsvgat=0. ; hfsngat=0. ; hfsggat=0. ; hflvgat=0.
    hflngat=0. ; hflggat=0. ; hmfvgat=0. ; hmfngat=0. ; hfcvgat=0.
    hfcngat=0. ; pivfgat=0. ; pivlgat=0. ; pingat=0.  ; piggat=0.
    qfggat=0.  ; qfngat=0.  ; qfvlgat=0. ; qfvfgat=0.
    rofgat=0.  ; rofogat=0. ; rofsgat=0. ; rofbgat=0. ; trofgat=0.
    troogat=0. ; trosgat=0. ; trobgat=0. ; rofvgat=0. ; rovggat=0.
    wtrvgat=0. ; wtabgat=0. ; depbgat=0.
    ilmogat=0. ; uegat=0.   ; hblgat=0.  ; petgat=0.  ; gagat=0.
    gtrowbsgat=0.  ; sfcubsgat=0.  ; sfcvbsgat=0. ;  ustarbsgat=0.

    hmfggat=0. ; hfcggat=0. ; qfvggat=0.

    itctgat=0.

    qfnrol=0.0 ; qfvfrol=0.0
!
!    * zero out internal work fields for main ctem subroutine.
!
    pfcancmx =0. ;   nfcancmx=0.
    tltrleaf =0  ;   tltrroot=0. ;  tltrstem=0.
    leaflitr =0. ;   roottemp=0.
!
    rml      =0. ;   rmr     =0. ;  rms     =0.
    probfire =0. ;   hetrores=0. ;  soilresp=0.
    ancsgat=0. ; ancggat=0. ; rmlcsgat=0. ; rmlcggat=0.
    !--------------------------------------------------------------------
    !        * gather required fields.
    !
    call classg (tggat,  thlqgat,thicgat,tpndgat,zpndgat, &
                 tbasgat,angat,  tngat,  rhongat,snogat, &
                 tvgat,  wvlgat, wvfgat, ttgat,  mvgat, &
                 fcangat,lnz0gat,alvcgat,alicgat,pamxgat, &
                 pamngat,cmasgat,rootgat,rsmngat,qa50gat, &
                 vpdagat,vpdbgat,psgagat,psgbgat,paidgat, &
                 hgtdgat,acvdgat,acidgat,tsfsgat,wsnogat, &
                 porggat,thrgat, thmgat, bigat,  psisgat, &
                 grksgat,thragat,hcpsgat,tcsgat, igdrgat, &
                 thfcgat,THFC_CMIPgat,thlwgat,psiwgat,dlzwgat,zbtwgat, &
                 vmodgat,zsnlgat,zplggat,zplsgat,tacgat, &
                 qacgat, drngat, xslpgat,grkfgat,wfsfgat, &
                 wfcigat,algwvgat,algwngat,algdvgat, &
                 algdngat,asvdgat,asidgat,agvdgat, &
                 agidgat,isndgat,radjgat,zbldgat,z0orgat, &
                 zrfmgat,zrfhgat,zdmgat, zdhgat, fsvgat, &
                 fsigat, fsdbgat,fsfbgat,fssbgat,cszgat, &
                 fsggat, flggat, fdlgat, ulgat,  vlgat, &
                 tagat,  qagat,  presgat,pregat, padrgat, &
                 vpdgat, tadpgat,rhoagat,rpcpgat,trpcgat, &
                 spcpgat,tspcgat,rhsigat,cldtgat,dlongat, &
                 ggeogat, gustgat,refgat,bcsngat,depbgat, &
                 ilmos,jlmos, &
                 nml,ilg,ntld,im,ilgm,ignd,ican,ican+1,nbs, &
                 tgrot,  thlqrot,thicrot,tpndrot,zpndrot, &
                 tbasrot,anrot,  tnrot,  rhonrot,snorot, &
                 tvrot,  wvlrot, wvfrot, ttrot,  mvrot, &
                 fcanrot,lnz0rot,alvcrot,alicrot,pamxrot, &
                 pamnrot,cmasrot,rootrot,rsmnrot,qa50rot, &
                 vpdarot,vpdbrot,psgarot,psgbrot,paidrot, &
                 hgtdrot,acvdrot,acidrot,tsfsrot,wsnorot, &
                 porgrot,thrrot, thmrot, birot,  psisrot, &
                 grksrot,thrarot,hcpsrot,tcsrot, igdrrot, &
                 thfcrot,THFC_CMIProt,thlwrot,psiwrot,dlzwrot,zbtwrot, &
                 vmodl,  zsnlrot,zplgrot,zplsrot,tacrot, &
                 qacrot, drnrot, xslprot,grkfrot,wfsfrot, &
                 wfcirot,algwvrot,algwnrot,algdvrot, &
                 algdnrot,asvdrot,asidrot,agvdrot, &
                 agidrot,isndrot,radj,   zbldrow,z0orrow, &
                 zrfmrow,zrfhrow,zdmrow, zdhrow, fsvrot, &
                 fsirot, lfsdbrot, lfsfbrot, lfssbrot, cszrow, &
                 fsgrot, flgrot, fdlrot, ulrow,  vlrow, &
                 tarow,  qarow,  presrow,prerow, padrrow, &
                 vpdrow, tadprow,rhoarow,rpcprow,trpcrow, &
                 spcprow,tspcrow,rhsirow,cldtrol,dlonrow, &
                 ggeorow, gustrol,refrot,bcsnrot,depbrow)

    do k=1,nml
      pcsngat(k)=spcpgat(k)*rhsigat(k)
    end do
    !
    drngat = ap_drngat
!
!   * put ctem quantities into proper form (all land cells in the
!   * beginning) just like class quantities.
!
    call ctemg (co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                cfluxcsgat,cfluxcggat,co2gat,fsfgat, &
                lghtgat,wetfgat,wetsgat, &
                soilcgat,litrcgat,rootcgat,stemcgat, &
                gleafcgat,bleafcgat,fallhgat,posphgat, &
                leafsgat,growtgat,lastrgat,lastsgat, &
                thisylgat,stemhgat,roothgat,tempcgat, &
                prefgat,newfgat,fcolgat,areagat, &
                sandgat,claygat,sdepgat, &
                tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                ilmos,jlmos, &
                nml,ilg,ntld,im,ilgm,ignd,ican,icanp1, &
                ictem,ictemp1,kount,gmt, &
                co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                cfluxcsrot,cfluxcgrot,co2row,fsfrot, &
                lghtrow,wetfrow,wetsrow, &
                soilcrot,litrcrot,rootcrot,stemcrot, &
                gleafcrot,bleafcrot,fallhrot,posphrot, &
                leafsrot,growtrot,lastrrot,lastsrot, &
                thisylrot,stemhrot,roothrot,tempcrot, &
                prefrot,newfrot,fcolrot,arearow, &
                sandrot,clayrot,sdeprot, &
                tartl,fsnowrtl,tcanortl,tcansrtl, &
                tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl)
!-----------------------------------------------------------------------
!   * set population density to zero but eventually this needs to be read in.
!
    popdin=0.
!-----------------------------------------------------------------------
!   * ctem vegetation class fraction interpolation (once per coupling cycle).
!
    if (gmt==0. .or. kount==kstart) then
      call intctemf (fcancgat,todfcgat,cfcangat, &
                     newfgat,prefgat,sandgat,sdepgat,nol2pfts, &
                     c_clim_time,month,iday,gmt,lndcvryr2, &
                     ican,ignd,ictem,ilgm,1,nml)
!
      do l=1,ican
        do k=1,nml
          if (sandgat(k,1)==-4.) cfcangat(k,l)=0.
        end do
      end do
    else
      do l=1,ictem
        do k=1,nml
          fcancgat (k,l)=fcancrot (ilmos(k),jlmos(k),l)
          todfcgat (k,l)=todfcrot (ilmos(k),jlmos(k),l)
        end do
      end do
!
      do l=1,ican
        do k=1,nml
          cfcangat (k,l)=cfcanrot(ilmos(k),jlmos(k),l)
        end do
      end do
    end if
!-----------------------------------------------------------------------
    if (kount==kstart) then
!
!     * Determine starting vegetation characteristics for
!     * month simulation, similar to what was done in ctem_init.
!
!     * First, calculate storage terms over all ctem classes.
!
      cveggat=0. ! vegetation biomass
      cdebgat=0. ! litter mass
      chumgat=0. ! soil c mass
!
      fracsum=0.
      do l=1,ictem
        do k=1,nml
          fracsum(k) = fracsum(k) + fcancgat(k,l)
          cveggat(k) = cveggat(k) + &
                       (fcancgat(k,l)*(gleafcgat(k,l)+ &
                        stemcgat(k,l)+rootcgat(k,l)+ &
                        bleafcgat(k,l)))
          cdebgat(k) = cdebgat(k) + &
                       (fcancgat(k,l)*litrcgat(k,l))
          chumgat(k) = chumgat(k) + &
                       (fcancgat(k,l)*soilcgat(k,l))
        end do
      end do
!
      l=ictemp1
      do k=1,nml
        barefrac   = 1.0 - fracsum(k)
        cdebgat(k) = cdebgat(k) + (barefrac*litrcgat(k,l))
        chumgat(k) = chumgat(k) + (barefrac*soilcgat(k,l))
      end do
!
!     * next, convert biomass to structural attributes.
!
      call bio2str(gleafcgat,bleafcgat, stemcgat, rootcgat, &
                   ictem,     ilgm,        1,      nml, &
                   ignd,     ican, fcancgat,  zbtwgat, &
                   dlzwgat, nol2pfts,    l2max,  sdepgat, &
!    4-------- inputs above this line, outputs below --------
                   ailcggat, ailcbgat,  ailcgat, zolncgat, &
                   rmatcgat, rtctmgat,  slaigat, bmasvgat, &
                   cmascgat,  veghgat, rootdgat, calvcgat, &
                   calicgat,  paicgat, slaicgat)

    else  ! kount/=kstart
!
!     * do gather of bio2str output fields at succeeding steps.
!
      do k=1,nml
        cveggat   (k)=cvegrot   (ilmos(k),jlmos(k))
        cdebgat   (k)=cdebrot   (ilmos(k),jlmos(k))
        chumgat   (k)=chumrot   (ilmos(k),jlmos(k))
      end do
!
      do j=1,ignd
        do l=1,ican
          do k=1,nml
            rmatcgat(k,l,j)=rmatcrot(ilmos(k),jlmos(k),l,j)
          end do
        end do
      end do
!
      do j=1,ignd
        do l=1,ictem
          do k=1,nml
            rtctmgat(k,l,j)=rtctmrot(ilmos(k),jlmos(k),l,j)
          end do
        end do
      end do
!
      do l=1,ican
        do k=1,nml
          calvcgat (k,l)=calvcrot(ilmos(k),jlmos(k),l)
          calicgat (k,l)=calicrot(ilmos(k),jlmos(k),l)
        end do
      end do
!
      do l=1,ican
        do k=1,nml
          zolncgat (k,l)=zolncrot(ilmos(k),jlmos(k),l)
          cmascgat (k,l)=cmascrot(ilmos(k),jlmos(k),l)
          ailcgat  (k,l)=ailcrot (ilmos(k),jlmos(k),l)
          paicgat  (k,l)=paicrot (ilmos(k),jlmos(k),l)
          slaicgat (k,l)=slaicrot(ilmos(k),jlmos(k),l)
        end do
      end do
!
      do l=1,ictem
        do k=1,nml
          ailcggat (k,l)=ailcgrot (ilmos(k),jlmos(k),l)
          slaigat  (k,l)=slairot  (ilmos(k),jlmos(k),l)
          ailcbgat (k,l)=ailcbrot (ilmos(k),jlmos(k),l)
          bmasvgat (k,l)=bmasvrot (ilmos(k),jlmos(k),l)
          veghgat  (k,l)=veghrot  (ilmos(k),jlmos(k),l)
          rootdgat (k,l)=rootdrot (ilmos(k),jlmos(k),l)
        end do
      end do
    end if ! (kount==kstart)
!-----------------------------------------------------------------------
    if (ictemmod==1) then
!
!     * override gathered vegetation characteristics
!     * (unpacked/gathered from class invariant fields)
!     * by those of ctem.
!     * zero out {pamn,pamx,root} only used in classa/aprep for non-ctem.
!     * note: we zero out urban **for now**, as has been done historically
!     *       up to this point,  until vivek has this working.
!
      do l=1,ican
        do k=1,nml
          alicgat(k,l)=calicgat(k,l)
          alvcgat(k,l)=calvcgat(k,l)
          cmasgat(k,l)=cmascgat(k,l)
          fcangat(k,l)=cfcangat(k,l)
          if (sandgat(k,1)==-4.) fcangat(k,l)=0.
          pamngat(k,l)=0.
          pamxgat(k,l)=0.
          lnz0gat(k,l)=zolncgat(k,l)
          rootgat(k,l)=0.
        end do
      end do
!
      l=ican+1
      do k=1,nml
        alicgat(k,l)=0.
        alvcgat(k,l)=0.
        fcangat(k,l)=0.
      end do
    end if
!
!   * find xdiffus that is used in the two-leaf photosynthesis
!   * model based on diffused and total radiation.
!
    do k=1,nml
      if ( (fsvgat(k)+fsigat(k) )>0.0) then
        xdiffus(k)=fsfgat(k) / ( fsvgat(k)+fsigat(k) )
      else
        xdiffus(k)=0.0
      end if
    end do
    !-----------------------------------------------------------------------
    if (balcheck) then
      !
      !        * set balance check variables for start of current time step.
      !
      call classz (0,   ctvstp, ctsstp, ct1stp, ct2stp, ct3stp, &
                        wtvstp, wtsstp, wtgstp, &
                        fsgvgat,flgvgat,hfsvgat,hflvgat,hmfvgat,hfcvgat, &
                        fsgngat,flgngat,hfsngat,hflngat,hmfngat,hfcngat, &
                        fsgggat,flgggat,hfsggat,hflggat,hmfggat,hfcggat, &
                        pivfgat,pivlgat,qfvfgat,qfvlgat,rofvgat,wtrvgat, &
                        pingat, qfngat, rofngat,wtrngat,piggat, qfggat, &
                        qfvggat,rofgat, wtrggat,mvgat,  wvlgat, wvfgat, &
                        tvgat,  snogat, wsnogat,tngat,  thlqgat,thicgat, &
                        hcpsgat,porggat,dlzwgat,tggat,  zpndgat,tpndgat, &
                        delz,   fcs,    fgs,    fc,     fg, &
                        1,      nml,    ilgm,   ignd,   kount)

    end if
    !-----------------------------------------------------------------------
    !        * albedo and transmissivity calculations; general vegetation
    !        * characteristics.
    !
    cszgat(1:nml)=sign(max(abs(cszgat(1:nml)),1.0e-3),cszgat(1:nml))

    call classa (fc,     fg,     fcs,    fgs,    alvscn, alircn, &
                 alvsg,  alirg,  alvscs, alircs, alvssn, alirsn, &
                 alvsgc, alirgc, alvssc, alirsc, trvscn, trircn, &
                 trvscs, trircs, fsvf,   fsvfs, &
                 raican, raicns, snocan, snocns, frainc, fsnowc, &
                 fraics, fsnocs, disp,   disps,  zomlnc, zomlcs, &
                 zoelnc, zoelcs, zomlng, zomlns, zoelng, zoelns, &
                 chcap,  chcaps, cmassc, cmascs, cwlcap, cwfcap, &
                 cwlcps, cwfcps, rc,     rcs,    rbcoef, froot, &
                 froots, zplimc, zplimg, zplmcs, zplmgs, zngat, &
                 wsnogat,alswgat,allwgat,hfcvgat,hfcngat,hfcggat, &
                 altg, alsno, trsnowc, trsnowg, &
                 wtrvgat,wtrngat,wtrggat,mvgat,  fngat, &
                 fcangat,lnz0gat,alvcgat,alicgat,pamxgat,pamngat, &
                 cmasgat,rootgat,rsmngat,qa50gat,vpdagat,vpdbgat, &
                 psgagat,psgbgat,paidgat,hgtdgat,acvdgat,acidgat, &
                 asvdgat,asidgat,agvdgat,agidgat, &
                 algwvgat,algwngat,algdvgat,algdngat, &
                 thlqgat,thicgat,tggat,  wvlgat, wvfgat, tvgat, &
                 ttgat,  snogat, tngat,  rhongat,angat,  zbldgat, &
                 z0orgat,zsnlgat,zplggat,zplsgat, &
                 cldtgat,tagat,  vpdgat, rhoagat,cszgat, &
                 fsdbgat, fsfbgat, refgat, bcsngat, &
                 fsvgat,radjgat,dlongat,rhsigat,delz,   dlzwgat, &
                 zbtwgat,porggat,thmgat, psisgat,bigat,  psiwgat, &
                 hcpsgat, isndgat, &
                 fcancgat,ictem,  ictemmod, rmatcgat, &
                 ailcgat,     paicgat,  l2max,  nol2pfts, slaicgat, &
                 ailcggat,       ailcgsgat, fcancggat, fcancsgat, &
                 iday,   ilgm,   1,      nml, nbs, &
                 jlat,kount,ican,ican+1, ignd,   idisp,  izref, &
                 iwf,    ipai,   ihgt,   ialc,   ials,   ialg, &
                 isnoalb, vdlagat, vdlsgat, switch_gas_chem)
    !-----------------------------------------------------------------------
    !        * surface temperature and flux calculations.
    !
    call classt (tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
                 thicec, thiceg, hcpc,   hcpg,   tctopc, tcbotc, tctopg, tcbotg, &
                 gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g,   g12cs,  g12gs, &
                 g23c,   g23g,   g23cs,  g23gs,  qfrezc, qfrezg, qmeltc, qmeltg, &
                 evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, tcano,  tcans, &
                 raican, snocan, raicns, snocns, chcap,  chcaps, tpondc, tpondg, &
                 tpndcs, tpndgs, tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
                 itctgat,cdhgat, cdmgat, z0_momentum_gat, z0_heat_gat, &
                 hfsgat, tfxgat, hflgat, qfsgat, &
                 petgat, gagat,  efgat,  gtgat,  qggat, &
                 sfctgat, sfctdgat, sfcugat,sfcvgat,sfcqgat,sfchgat, &
                 gtrowbsgat,sfcubsgat,sfcvbsgat,ustarbsgat, &
                 fsgvgat,fsgngat,fsgggat,flgvgat,flgngat,flgggat, &
                 hfsvgat,hfsngat,hfsggat,hflvgat,hflngat,hflggat,hmfvgat,hmfngat, &
                 hfcvgat,hfcngat,hfcggat,qfvfgat,qfvlgat,drgat,  wtabgat,ilmogat, &
                 uegat,  hblgat, tacgat, qacgat, zrfmgat,zrfhgat,zdmgat, zdhgat, &
                 vpdgat, tadpgat,rhoagat,fsvgat, fsigat, fdlgat, ulgat,  vlgat, &
                 tagat,  qagat,  padrgat,fc,     fg,     fcs,    fgs,    rbcoef, &
                 fsvf,   fsvfs,  presgat,vmodgat,alvscn, alircn, alvsg,  alirg, &
                 alvscs, alircs, alvssn, alirsn, alvsgc, alirgc, alvssc, alirsc, &
                 trvscn, trircn, trvscs, trircs, rc,     rcs,    wtrggat,qlwavg, &
                 frainc, fsnowc, fraics, fsnocs, cmassc, cmascs, disp,   disps, &
                 zomlnc, zoelnc, zomlng, zoelng, zomlcs, zoelcs, zomlns, zoelns, &
                 tggat,  thlqgat,thicgat,tpndgat,zpndgat,tbasgat,tvgat,  tngat, &
                 zngat, rhongat,wsnogat,porggat,thrgat, thmgat, thfcgat,thlwgat, &
                 trsnowc, trsnowg, alsno, fssbgat, froot, froots, &
                 radjgat,pregat, hcpsgat,tcsgat, tsfsgat,delz,   dlzwgat,zbtwgat, &
                 ftemp,  fvap,   rib, &
                 isndgat, &
                 ailcggat, ailcgsgat, fcancggat,   fcancsgat, &
                 co2gat,   co2cg1gat, co2cs1gat,   co2cg2gat, &
                 co2cs2gat,    cszgat,   xdiffus,     slaigat, &
                 ictem,  ictemmod, rtctmgat, &
                 fcancgat,     l2max,  nol2pfts,  cfluxcggat, &
                 cfluxcsgat, &
                 ancsgat,   ancggat,  rmlcsgat,    rmlcggat, &
                 tcsngat, gsnogat, &
                 itc,    itcg,   itg,    ilgm,   1,nml,  jlat,kount,ican, &
                 ignd,   izref,  islfd,  nlandcs,nlandgs,nlandc, nlandg, nlandi, &
                 nbs, isnoalb, vdragat, vdrbgat, vdrcgat, switch_gas_chem)

    if (switch_gas_chem) then
    ! Calculate dry deposition velocities for the gas-phase chemistry species
    ! over land points.

      call vdep2(vdepgat, vdragat, tagat, vmodgat, gcgat, ilgm, 1, nml, nvdep, &
                 vdsfgat, vdrcgat, vdlagat, vdlsgat, fc, fg, fcs, fgs, frainc,  &
                 fsnowc)
    endif
    !-----------------------------------------------------------------------
    !        * water budget calculations.
    !
    call classw (thlqgat,thicgat,tggat,  tvgat,  wvlgat, wvfgat, &
                 rofgat, trofgat,snogat, tngat,  rhongat,angat, &
                 wsnogat,zpndgat,tpndgat,ttgat,  tbasgat,gflxgat, &
                 pivfgat,pivlgat,pingat, piggat, qfvfgat,qfvlgat, &
                 qfngat, qfggat, qfvggat,hmfvgat,hmfggat,hmfngat, &
                 hfcvgat,hfcngat,hfcggat,rofvgat,rofngat,rovggat, &
                 wtrngat,wtrggat,rofogat,rofsgat,rofbgat, &
                 troogat,trosgat,trobgat,qfsgat, qfxgat, rhoagat, &
                 tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
                 thicec, thiceg, hcpc,   hcpg,   rpcpgat,trpcgat, &
                 spcpgat,tspcgat,pregat, tagat,  rhsigat,ggeogat, &
                 fc,     fg,     fcs,    fgs,    tpondc, tpondg, &
                 tpndcs, tpndgs, evapc,  evapcg, evapg,  evapcs, &
                 evpcsg, evapgs, qfrezc, qfrezg, qmeltc, qmeltg, &
                 raican, snocan, raicns, snocns, fsvf,   fsvfs, &
                 cwlcap, cwfcap, cwlcps, cwfcps, tcano, &
                 tcans,  chcap,  chcaps, cmassc, cmascs, zngat, &
                 gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g, &
                 g12cs,  g12gs,  g23c,   g23g,   g23cs,  g23gs, &
                 tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
                 zplimc, zplimg, zplmcs, zplmgs, tsfsgat, &
                 tctopc, tcbotc, tctopg, tcbotg, froot, froots, &
                 porggat,thrgat, thmgat, bigat,  psisgat,grksgat, &
                 thragat,thfcgat,drngat, hcpsgat,delz, &
                 dlzwgat,zbtwgat,xslpgat,grkfgat,wfsfgat,wfcigat, &
                 isndgat,igdrgat, &
                 iwf,    ilgm,   1,      nml,    kount, &
                 jlat,   ican,   ignd,   ignd+1, ignd+2, &
                 nlandcs,nlandgs,nlandc, nlandg, nlandi)
    !
    ! * calculate snow-melting rate over land. the corresponding
    ! * contribution for water/ice will be done in coiss routines.
    !
    do k=1,nml
      smltgat(k)=(max(hmfngat(k),0.))/clhmlt
    end do ! loop 325
    !
    !        * define surface emissivity over land.
    !        * this will be upgraded later !! !

    do k=1,nml
      emisgat(k)=1.
    end do
    !
    !        * set clear-sky and all-sky albedoes to "ALTG".
    !        * this may also get upgraded later !! !
    !
    do ib=1,nbs
      do k=1,nml
        salbgat(k,ib)=altg(k,ib)
        csalgat(k,ib)=altg(k,ib)
      end do
    end do
    !---------------------------------------------------------------
!
!   * accumulate ctem variables over a day.
!
    do k = 1, nml
      if (gmt==0. .or. kount==0) then
        tagtl   (k)=tagat(k)*delt/daylnt
        fsnowgtl(k)=fngat(k)*delt/daylnt
        tcanogtl(k)=tcano(k)*delt/daylnt
        tcansgtl(k)=tcans(k)*delt/daylnt
      else
        tagtl   (k)=tagtl   (k)+tagat(k)*delt/daylnt
        fsnowgtl(k)=fsnowgtl(k)+fngat(k)*delt/daylnt
        tcanogtl(k)=tcanogtl(k)+tcano(k)*delt/daylnt
        tcansgtl(k)=tcansgtl(k)+tcans(k)*delt/daylnt
      end if
    end do
!
    do l = 1, ignd
      do k = 1, nml
        if (gmt==0. .or. kount==0) then
          tbargtl  (k,l)=tggat (k,l)*delt/daylnt

!         tbarcgtl (k,l)=(tbarc (k,l)+tfrez)*delt/daylnt
!         tbarcsgtl(k,l)=(tbarcs(k,l)+tfrez)*delt/daylnt
!         tbarggtl (k,l)=(tbarg (k,l)+tfrez)*delt/daylnt
!         tbargsgtl(k,l)=(tbargs(k,l)+tfrez)*delt/daylnt
          tbarcgtl (k,l)=tggat (k,l)*delt/daylnt
          tbarcsgtl(k,l)=tggat (k,l)*delt/daylnt
          tbarggtl (k,l)=tggat (k,l)*delt/daylnt
          tbargsgtl(k,l)=tggat (k,l)*delt/daylnt

          thliqcgtl(k,l)=thliqc(k,l)*delt/daylnt
          thliqggtl(k,l)=thliqg(k,l)*delt/daylnt
          thicecgtl(k,l)=thicec(k,l)*delt/daylnt
        else
          tbargtl  (k,l)=tbargtl(k,l) + tggat(k,l)*delt/daylnt

!         tbarcgtl (k,l)=tbarcgtl (k,l) +
!   1                    (tbarc (k,l)+tfrez)*delt/daylnt
!         tbarcsgtl(k,l)=tbarcsgtl(k,l) +
!   1                    (tbarcs(k,l)+tfrez)*delt/daylnt
!         tbarggtl (k,l)=tbarggtl (k,l) +
!   1                    (tbarg (k,l)+tfrez)*delt/daylnt
!         tbargsgtl(k,l)=tbargsgtl(k,l) +
!   1                    (tbargs(k,l)+tfrez)*delt/daylnt
          tbarcgtl (k,l)=tbarcgtl (k,l) + tggat (k,l)*delt/daylnt
          tbarcsgtl(k,l)=tbarcsgtl(k,l) + tggat (k,l)*delt/daylnt
          tbarggtl (k,l)=tbarggtl (k,l) + tggat (k,l)*delt/daylnt
          tbargsgtl(k,l)=tbargsgtl(k,l) + tggat (k,l)*delt/daylnt

          thliqcgtl(k,l)=thliqcgtl(k,l) + thliqc(k,l)*delt/daylnt
          thliqggtl(k,l)=thliqggtl(k,l) + thliqg(k,l)*delt/daylnt
          thicecgtl(k,l)=thicecgtl(k,l) + thicec(k,l)*delt/daylnt
        end if
      end do
    end do
!
    do l = 1, ictem
      do k = 1, nml
        if (gmt==0. .or. kount==0) then
          ancsgtl (k,l)=ancsgat (k,l)*delt/daylnt
          ancggtl (k,l)=ancggat (k,l)*delt/daylnt
          rmlcsgtl(k,l)=rmlcsgat(k,l)*delt/daylnt
          rmlcggtl(k,l)=rmlcggat(k,l)*delt/daylnt
        else
          ancsgtl (k,l)=ancsgtl (k,l) + ancsgat (k,l)*delt/daylnt
          ancggtl (k,l)=ancggtl (k,l) + ancggat (k,l)*delt/daylnt
          rmlcsgtl(k,l)=rmlcsgtl(k,l) + rmlcsgat(k,l)*delt/daylnt
          rmlcggtl(k,l)=rmlcggtl(k,l) + rmlcggat(k,l)*delt/daylnt
        end if
      end do
    end do
!-----------------------------------------------------------------------
    if (gmt==daylnt-delt) then         ! end of coupling period only !! !
!
!     * main ctem calculations.
!
      cfnpgat=0.  ; cfnegat=0.
      cfrvgat=0.  ; cfgpgat=0.  ; cfnbgat=0.
      cffvgat=0.  ; cffdgat=0.  ; cflvgat=0.
      cfldgat=0.  ; cflhgat=0.  ; cbrngat=0.
      cfrhgat=0.  ; cfhtgat=0.  ; cflfgat=0.
      cfrdgat=0.  ; cfrggat=0.  ; cfrmgat=0.
      cfnlgat=0.  ; cfnsgat=0.  ; cfnrgat=0.
      ch4hgat=0.  ; ch4ngat=0.  ; wfragat=0.
      cw1dgat=0.  ; cw2dgat=0.  ; fcolgat=0.
!
      dofire   = .false.
      ctmdeltat= 1. ! ctem timestep
      phtsynon = 1
      dynvegon = 1
      lnduseon = 1
      spinfast = 1  ! default value = 1. use higher values for faster
!                   ! spin up of soil c pool
!
! following agcm_ctem block moved from the beginning of this subroutine
! to this place in order to output ctem variables inside GEM dynamics.
!
      cvegrow=0.  ; cdebrow=0.  ; chumrow=0.
      clairow=0.
      cvglrow=0.  ; cvgsrow=0.  ; cvgrrow=0.
      curfrow=0.
!
!     additional cmip6 ctem output variables
!     name in code        cmip6 name
!
      brfrrow=0.          ! baresoilfrac
      c3crrow=0.          ! cropfracc3
      c4crrow=0.          ! cropfracc4
      crpfrow=0.          ! cropfrac
      c3grrow=0.          ! grassfracc3
      c4grrow=0.          ! grassfracc4
      grsfrow=0.          ! grassfrac
      bdtfrow=0.          ! treefracbdldcd
      betfrow=0.          ! treefracbdlevg
      ndtfrow=0.          ! treefracndldcd
      netfrow=0.          ! treefracndlevg
      treerow=0.          ! treefrac
      vegfrow=0.          ! vegfrac
      c3pfrow=0.          ! c3pftfrac
      c4pfrow=0.          ! c4pftfrac

      clndrow=0.          ! cland

      cfgprol=0.0
      cfrvrol=0.0
      cfrhrol=0.0
      cfrdrol=0.0

      ! new cmip7 output
      cvegtreerow = 0.0 ; cveggrassrow = 0.0 ; vghtreerow = 0.0 ; veghrow = 0.0

    call ctem (fcancgat,  fsnowgtl,   sandgat,   claygat, &
                   ican,      ilgm,         1,       nml, &
                   ignd,     ictem,      iday,   radjgat, &
               tcanogtl,  tcansgtl,  tbarcgtl, tbarcsgtl, &
               tbarggtl, tbargsgtl,     tagtl,   dlzwgat, &
                ancsgtl,   ancggtl,  rmlcsgtl,  rmlcggtl, &
                zbtwgat, thliqcgtl, thliqggtl, ctmdeltat, &
                vmodgat,   lghtgat, &
                tbargtl,     l2max, &
               nol2pfts,  pfcancmx,  nfcancmx,  lnduseon, &
              thicecgtl,   sdepgat,  spinfast,  todfcgat, &
                wetfgat,   wetsgat,    popdin,    dofire, &
                isndgat,   areagat, &
!    -------------- inputs used by ctem are above this line ---------
               stemcgat,  rootcgat,  litrcgat, gleafcgat, &
              bleafcgat,  soilcgat,  ailcggat,   ailcgat, &
               zolncgat,  rtctmgat,  rmatcgat,  ailcbgat, &
               fallhgat,  posphgat,  leafsgat,  growtgat, &
               lastsgat,  lastrgat, thisylgat,   cveggat, &
                cdebgat,   chumgat,  stemhgat,   slaigat, &
               bmasvgat,  cmascgat,  tempcgat,  roothgat, &
               cfcangat,  calvcgat,  calicgat,   claigat, &
                cvglgat,   cvgrgat,   cvgsgat, &
!    -------------- inputs updated by ctem are above this line ------
                cfnpgat,   cfnegat,  hetrores,   cfrvgat, &
               soilresp,   cfrmgat,   cfrggat,   cfnbgat, &
                cfrdgat,   cfrhgat,   cfgpgat,   cffvgat, &
                cflfgat,   cfhtgat,   veghgat,  rootdgat, &
                    rml,       rms,       rmr,  tltrleaf, &
               tltrstem,  tltrroot,  leaflitr,  roottemp, &
                cbrngat,  probfire,   cflvgat,   cfldgat, &
                cflhgat,   cffdgat,   cfnlgat,   cfnsgat, &
                cfnrgat,   ch4hgat,   ch4ngat,   wfragat, &
                cw1dgat,   cw2dgat,   paicgat,  slaicgat)

!    ---------------- outputs are listed above this line ------------
!
    do k=1,nml
      fcolgat(k) = -1.0*cfnbgat(k)*1.e-6
    end do
!
!   * calculate the diagnostic output results.
!   * first, determine the number of timesteps to normalize with.
!   * for now, the ctem fields are only calculated once per
!   * day, so savectm=1. if we change this later to calculate and
!   * save every timestep, we need to change to savectm=savebeg.
!
!   savectm=savebeg
    savectm=1.
!
    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if
!
      cvegrow(ilmos(k))=cvegrow(ilmos(k))+cveggat(k)*farea
      cdebrow(ilmos(k))=cdebrow(ilmos(k))+cdebgat(k)*farea
      chumrow(ilmos(k))=chumrow(ilmos(k))+chumgat(k)*farea
      clairow(ilmos(k))=clairow(ilmos(k))+claigat(k)*farea
      cfnprow(ilmos(k))=cfnprow(ilmos(k))+cfnpgat(k)*farea*savectm
      cfnerow(ilmos(k))=cfnerow(ilmos(k))+cfnegat(k)*farea*savectm
      cfrvrow(ilmos(k))=cfrvrow(ilmos(k))+cfrvgat(k)*farea*savectm
      cfgprow(ilmos(k))=cfgprow(ilmos(k))+cfgpgat(k)*farea*savectm
      cfnbrow(ilmos(k))=cfnbrow(ilmos(k))+cfnbgat(k)*farea*savectm
      cffvrow(ilmos(k))=cffvrow(ilmos(k))+cffvgat(k)*farea*savectm
      cffdrow(ilmos(k))=cffdrow(ilmos(k))+cffdgat(k)*farea*savectm
      cflvrow(ilmos(k))=cflvrow(ilmos(k))+cflvgat(k)*farea*savectm
      cfldrow(ilmos(k))=cfldrow(ilmos(k))+cfldgat(k)*farea*savectm
      cflhrow(ilmos(k))=cflhrow(ilmos(k))+cflhgat(k)*farea*savectm
      cbrnrow(ilmos(k))=cbrnrow(ilmos(k))+cbrngat(k)*farea*savectm
      cfrhrow(ilmos(k))=cfrhrow(ilmos(k))+cfrhgat(k)*farea*savectm
      cfhtrow(ilmos(k))=cfhtrow(ilmos(k))+cfhtgat(k)*farea*savectm
      cflfrow(ilmos(k))=cflfrow(ilmos(k))+cflfgat(k)*farea*savectm
      cfrdrow(ilmos(k))=cfrdrow(ilmos(k))+cfrdgat(k)*farea*savectm
      cfrgrow(ilmos(k))=cfrgrow(ilmos(k))+cfrggat(k)*farea*savectm
      cfrmrow(ilmos(k))=cfrmrow(ilmos(k))+cfrmgat(k)*farea*savectm
      cvglrow(ilmos(k))=cvglrow(ilmos(k))+cvglgat(k)*farea
      cvgsrow(ilmos(k))=cvgsrow(ilmos(k))+cvgsgat(k)*farea
      cvgrrow(ilmos(k))=cvgrrow(ilmos(k))+cvgrgat(k)*farea
      cfnlrow(ilmos(k))=cfnlrow(ilmos(k))+cfnlgat(k)*farea*savectm
      cfnsrow(ilmos(k))=cfnsrow(ilmos(k))+cfnsgat(k)*farea*savectm
      cfnrrow(ilmos(k))=cfnrrow(ilmos(k))+cfnrgat(k)*farea*savectm
      ch4hrow(ilmos(k))=ch4hrow(ilmos(k))+ch4hgat(k)*farea*savectm
      ch4nrow(ilmos(k))=ch4nrow(ilmos(k))+ch4ngat(k)*farea*savectm
      wfrarow(ilmos(k))=wfrarow(ilmos(k))+wfragat(k)*farea*savectm
      cw1drow(ilmos(k))=cw1drow(ilmos(k))+cw1dgat(k)*farea*savectm
      cw2drow(ilmos(k))=cw2drow(ilmos(k))+cw2dgat(k)*farea*savectm
      fcolrow(ilmos(k))=fcolrow(ilmos(k))+fcolgat(k)*farea*savectm
!
!     additional ctem related cmip6 output
!
      clndrow(ilmos(k))=clndrow(ilmos(k)) & ! cland
                       +(cveggat(k)+cdebgat(k)+chumgat(k))*farea

!
! sampled fields.  this is to fulfill a request for cmip6 of 3-hourly data.
! Tricky since CTEM is performed once per day I'll just sample the fields.
!
      cfgprol(ilmos(k))=cfgprol(ilmos(k))+cfgpgat(k)*farea
      cfrvrol(ilmos(k))=cfrvrol(ilmos(k))+cfrvgat(k)*farea
      cfrhrol(ilmos(k))=cfrhrol(ilmos(k))+cfrhgat(k)*farea
      cfrdrol(ilmos(k))=cfrdrol(ilmos(k))+cfrdgat(k)*farea

    end do
!
    do l=1,ictem
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
!
        curfrow(ilmos(k),l)=curfrow(ilmos(k),l) + &
                            fcancgat(k,l)*farea

!       vegfrac - add over all pft fractions and all tiles
        vegfrow(ilmos(k))=vegfrow(ilmos(k))+ fcancgat(k,l)*farea
      end do
    end do
!
!   additional cmip6 output variables all different forms of land cover
!
!   THE FOLLOWING IS BASED ON CTEM'S 9 PFTS. IF # OF CTEM PFTS CHANGES
!   the following will have to be changed too.
!
    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if
!
      brfrrow(ilmos(k))=1.-vegfrow(ilmos(k))                       ! baresoilfrac
      c3crrow(ilmos(k))=c3crrow(ilmos(k)) + fcancgat(k,6)*farea    ! cropfracc3
      c4crrow(ilmos(k))=c4crrow(ilmos(k)) + fcancgat(k,7)*farea    ! cropfracc4
      crpfrow(ilmos(k))=crpfrow(ilmos(k)) &
                   + (fcancgat(k,6) + fcancgat(k,7))*farea         ! cropfrac
      c3grrow(ilmos(k))=c3grrow(ilmos(k)) + fcancgat(k,8)*farea    ! grassfracc3
      c4grrow(ilmos(k))=c4grrow(ilmos(k)) + fcancgat(k,9)*farea    ! grassfracc4
      grsfrow(ilmos(k))=grsfrow(ilmos(k)) &
                   + (fcancgat(k,8) + fcancgat(k,9))*farea         ! grassfrac

      bdtfrow(ilmos(k))=bdtfrow(ilmos(k)) &
                   + (fcancgat(k,4) + fcancgat(k,5))*farea         ! treefracbdldcd
      betfrow(ilmos(k))=betfrow(ilmos(k)) + fcancgat(k,3)*farea    ! treefracbdlevg
      netfrow(ilmos(k))=netfrow(ilmos(k)) + fcancgat(k,1)*farea    ! treefracndlevg
      ndtfrow(ilmos(k))=ndtfrow(ilmos(k)) + fcancgat(k,2)*farea    ! treefracndldcd
      treerow(ilmos(k))=treerow(ilmos(k)) + &
                        (fcancgat(k,1) &
                         +fcancgat(k,2) &
                         +fcancgat(k,3) &
                         +fcancgat(k,4) &
                         +fcancgat(k,5) &
                        )*farea                ! treefrac

      c3pfrow(ilmos(k))=c3pfrow(ilmos(k)) + &
                        (fcancgat(k,1) &
                         +fcancgat(k,2) &
                         +fcancgat(k,3) &
                         +fcancgat(k,4) &
                         +fcancgat(k,5) &
                         +fcancgat(k,6) &
                         +fcancgat(k,8) &
                        )*farea                ! c3pftfrac
      c4pfrow(ilmos(k))=c4pfrow(ilmos(k)) + &
                        (fcancgat(k,7) &
                         +fcancgat(k,9) &
                        )*farea                ! c4pftfrac
    end do


!   new output for CMIP7
!   this assumed the standard CTEM PFTs
      do k=1,nml

          if (flndrow(ilmos(k))>0.) then
            farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
          else
            farea=0.
          end if

          if ((fcancgat(k,1)+fcancgat(k,2)+fcancgat(k,3)+fcancgat(k,4)+fcancgat(k,5)) /= 0.0) then
            cvegtreerow(ilmos(k)) = cvegtreerow(ilmos(k)) + &
                              (((gleafcgat(k,1)+stemcgat(k,1)+rootcgat(k,1)+bleafcgat(k,1))* fcancgat(k,1) + &
                              (gleafcgat(k,2)+stemcgat(k,2)+rootcgat(k,2)+bleafcgat(k,2))* fcancgat(k,2) + &
                              (gleafcgat(k,3)+stemcgat(k,3)+rootcgat(k,3)+bleafcgat(k,3))* fcancgat(k,3) + &
                              (gleafcgat(k,4)+stemcgat(k,4)+rootcgat(k,4)+bleafcgat(k,4))* fcancgat(k,4) + &
                              (gleafcgat(k,5)+stemcgat(k,5)+rootcgat(k,5)+bleafcgat(k,5))* fcancgat(k,5)) / &
                              (fcancgat(k,1)+fcancgat(k,2)+fcancgat(k,3)+fcancgat(k,4)+fcancgat(k,5)))* farea                ! cveg tree
          else
            cvegtreerow(ilmos(k)) = 0.0
          end if

          if ((fcancgat(k,8)+fcancgat(k,9)) /= 0.0) then
            cveggrassrow(ilmos(k)) = cveggrassrow(ilmos(k)) +  &
                              (((gleafcgat(k,8)+stemcgat(k,8)+rootcgat(k,8)+bleafcgat(k,8))*fcancgat(k,8) + &
                              (gleafcgat(k,9)+stemcgat(k,9)+rootcgat(k,9)+bleafcgat(k,9))*fcancgat(k,9)) / &
                              (fcancgat(k,8)+fcancgat(k,9)))* farea                                                          ! cveg grass
          else
             cveggrassrow(ilmos(k)) = 0.0
          end if

          if ((fcancgat(k,1)+fcancgat(k,2)+fcancgat(k,3)+fcancgat(k,4)+fcancgat(k,5)) /= 0.0) then
            vghtreerow(ilmos(k))= vghtreerow(ilmos(k)) +  &
                              (((veghgat(k,1) * fcancgat(k,1)) + &
                              (veghgat(k,2) * fcancgat(k,2)) + &
                              (veghgat(k,3) * fcancgat(k,3)) + &
                              (veghgat(k,4) * fcancgat(k,4)) + &
                              (veghgat(k,5) * fcancgat(k,5))) / &
                              (fcancgat(k,1)+fcancgat(k,2)+fcancgat(k,3)+fcancgat(k,4)+fcancgat(k,5))) * farea                ! veg height tree
          else
             vghtreerow(ilmos(k)) = 0.0
          end if

          sum_fcancgat(k) = 0.0
          do l=1,ictem
            veghrow(ilmos(k))= veghrow(ilmos(k)) + (veghgat(k,l) * fcancgat(k,l) ) * farea ! veg height
            sum_fcancgat(k) = sum_fcancgat(k) + fcancgat(k,l)
          end do
          if (sum_fcancgat(k) /= 0.0) then
            veghrow(ilmos(k)) = veghrow(ilmos(k))/sum_fcancgat(k)
          else
            veghrow(ilmos(k)) = 0.0
          end if
      end do
!   end new output for CMIP7

  end if  ! end conditional nml>0
  !-----------------------------------------------------------------------
  !
  if (balcheck) then
    !
    !        * check energy and water balances over the current time step.
    !
    call classz (1, ctvstp, ctsstp, ct1stp, ct2stp, ct3stp, &
                    wtvstp, wtsstp, wtgstp, &
                    fsgvgat,flgvgat,hfsvgat,hflvgat,hmfvgat,hfcvgat, &
                    fsgngat,flgngat,hfsngat,hflngat,hmfngat,hfcngat, &
                    fsgggat,flgggat,hfsggat,hflggat,hmfggat,hfcggat, &
                    pivfgat,pivlgat,qfvfgat,qfvlgat,rofvgat,wtrvgat, &
                    pingat, qfngat, rofngat,wtrngat,piggat, qfggat, &
                    qfvggat,rofgat, wtrggat,mvgat,  wvlgat, wvfgat, &
                    tvgat,  snogat, wsnogat,tngat,  thlqgat,thicgat, &
                    hcpsgat,porggat,dlzwgat,tggat,  zpndgat,tpndgat, &
                    delz,   fcs,    fgs,    fc,     fg, &
                    1,      nml,    ilgm,   ignd,   kount)
  end if
    !=======================================================================
    !        * ensure consistency between sno and {an,rhon}. restrict mask to
    !        * those points which have valid values (rest may be undefined).
    !
    where (snogat(1:nml)<=0.)
      angat  (1:nml)=0.
      rhongat(1:nml)=0.
    end where

    gcgat(1:nml)=-1.

    where (zngat(1:nml)>zsnmin)
      tzsgat(1:nml)=abs(-1./tcsngat(1:nml)*gsnogat(1:nml))
    else where
      tzsgat(1:nml)=0.0
    end where

    gcmin=-1.5
    gcmax=-0.5

    reff0 = reff0_land
    call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
                     gcgat,reff0,delt,ilgm,1,nml,gcmin,gcmax)
    call rdswet(snogat,wsnogat,refgat,gcgat,reff0,delt,ilgm,1,nml)
    call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
                     reff0,delt,zsnmin,zsnmax2,ilgm,1,nml,gcmin,gcmax)
    call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
                     rhongat,delt,zsnmin,zsnmax1,ilgm,1,nml,gcmin,gcmax)
    !
    !        * scatter out desired fields.
    !
    call classs (tgrot,  thlqrot,thicrot,tsfsrot,tpndrot, &
                 zpndrot,tbasrot,anrot,  tnrot,  rhonrot, &
                 snorot, gtrot,  tvrot,  wvlrot, wvfrot, &
                 ttrot,  mvrot,  tacrot, qacrot, wsnorot, &
                 refrot, bcsnrot,emisrot,salbrot,csalrot, &
                 cdmrot, cdhrot, z0_momentum_rot, z0_heat_rot,    &
                 qgrot,  hfsrot, qfsrot, fnrot, ilmos,jlmos, &
                 nml,ilg,ntld,im,ilgm,ignd,ican,ican+1,nbs, &
                 tggat,  thlqgat,thicgat,tsfsgat,tpndgat, &
                 zpndgat,tbasgat,angat,  tngat,  rhongat, &
                 snogat, gtgat,  tvgat,  wvlgat, wvfgat, &
                 ttgat,  mvgat,  tacgat, qacgat, wsnogat, &
                 refgat, bcsngat,emisgat,salbgat,csalgat, &
                 cdmgat, cdhgat, z0_momentum_gat, z0_heat_gat,   &
                 qggat,  hfsgat, qfsgat, fngat)
    !
    call ctems (rmatcrot,rtctmrot, &
                ailcrot,paicrot,slaicrot, &
                fcancrot,todfcrot,ailcgrot,slairot, &
                cfcanrot,calvcrot,calicrot, &
                zolncrot,cmascrot, &
                cfluxcgrot,cfluxcsrot, &
                co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                tartl,fsnowrtl,tcanortl,tcansrtl, &
                tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl, &
                soilcrot,litrcrot,rootcrot,stemcrot, &
                gleafcrot,bleafcrot,fallhrot,posphrot, &
                leafsrot,growtrot,lastrrot,lastsrot, &
                thisylrot,stemhrot,roothrot,tempcrot, &
                ailcbrot,bmasvrot,veghrot,rootdrot, &
                cvegrot,cdebrot,chumrot,fcolrot, &
                prefrot,newfrot, &
                ilmos,jlmos, &
                nml,ilg,ntld,ilgm,ignd,ican,icanp1,ictem,ictemp1, &
                rmatcgat,rtctmgat, &
                ailcgat,paicgat,slaicgat, &
                fcancgat,todfcgat,ailcggat,slaigat, &
                cfcangat,calvcgat,calicgat, &
                zolncgat,cmascgat, &
                cfluxcggat,cfluxcsgat, &
                co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                soilcgat,litrcgat,rootcgat,stemcgat, &
                gleafcgat,bleafcgat,fallhgat,posphgat, &
                leafsgat,growtgat,lastrgat,lastsgat, &
                thisylgat,stemhgat,roothgat,tempcgat, &
                ailcbgat,bmasvgat,veghgat,rootdgat, &
                cveggat,cdebgat,chumgat,fcolgat, &
                prefgat,newfgat)
!
!   * zero out urban fields for {cfcan,calvc,calic}.
!   * these are always zero **for now**.
!   * note: remove this restriction and gather/scatter over
!   *       icanp1 when vivek has urban in ctem !! !! !
!
    do m=1,ntld
      do i=1,ilg
        cfcanrot(i,m,icanp1)=0.
        calvcrot(i,m,icanp1)=0.
        calicrot(i,m,icanp1)=0.
      end do
    end do
    !=================================================================
    !        * final post-processing section common to all land tiles.
    !
    !        * average over mosaic tiles.
    !
    !        * first, the fields that have contributions
    !        * coming from lakes and water/ice.
    !
    do ib=1,nbs
      do m=1,ntld
        do i=il1,il2
          salbrol(i,ib) = salbrol(i,ib) + salbrot(i,m,ib)*farerot(i,m)
          csalrol(i,ib) = csalrol(i,ib) + csalrot(i,m,ib)*farerot(i,m)
        end do
      end do
    end do
    !
    do m=1,ntld
      do i=il1,il2
        anrow  (i) = anrow  (i) + anrot  (i,m)*farerot(i,m)
        tnrow  (i) = tnrow  (i) + tnrot  (i,m)*farerot(i,m)
        rhonrow(i) = rhonrow(i) + rhonrot(i,m)*farerot(i,m)
        snorow (i) = snorow (i) + snorot (i,m)*farerot(i,m)
        gtrow  (i) = gtrow  (i) + gtrot  (i,m)*farerot(i,m)
        refrow (i) = refrow (i) + refrot (i,m)*farerot(i,m)
        bcsnrow(i) = bcsnrow(i) + bcsnrot(i,m)*farerot(i,m)
        emisrow(i) = emisrow(i) + emisrot(i,m)*farerot(i,m)
      end do
    end do
    !
    !        * these first two loops are done in "ROT" space because
    !        * the actual rot values are saved to the restart.
    !
    do l=1,ignd
      do m=1,ntld
        do i=il1,il2
          if (flndrow(i)>0.) then
            facg=farerot(i,m)/flndrow(i)
          else
            facg=0.
          end if
          tgrow  (i,l) = tgrow  (i,l) + tgrot  (i,m,l)*facg
        end do
      end do
    end do

    do m=1,ntld
      do i=il1,il2
        if (flndrow(i)>0.) then
          facg=farerot(i,m)/flndrow(i)
        else
          facg=0.
        end if
        !
        zpndrow(i) = zpndrow(i) + zpndrot(i,m)*facg
        tbasrow(i) = tbasrow(i) + tbasrot(i,m)*facg
        tvrow  (i) = tvrow  (i) + tvrot  (i,m)*facg
        wvlrow (i) = wvlrow (i) + wvlrot (i,m)*facg
        wvfrow (i) = wvfrow (i) + wvfrot (i,m)*facg
        ttrow  (i) = ttrow  (i) + ttrot  (i,m)*facg
        mvrow  (i) = mvrow  (i) + mvrot  (i,m)*facg
        wsnorow(i) = wsnorow(i) + wsnorot(i,m)*facg
      end do
    end do
    !
    !        * the remaining loops are done in "GAT" space because
    !        * they are output diagnostic fields and need no
    !        * associated rot arrays.
    !
    !        * first, the fields that will also have contributions
    !        * coming from lakes and water/ice:
    !
    do k=1,nml
      farea=farerot(ilmos(k),jlmos(k))
      znrol  (ilmos(k)) = znrol  (ilmos(k)) + zngat  (k)*farea
      smltrol(ilmos(k)) = smltrol(ilmos(k)) + smltgat(k)*farea
      cdhrow (ilmos(k)) = cdhrow (ilmos(k)) + cdhgat (k)*farea
      cdmrow (ilmos(k)) = cdmrow (ilmos(k)) + cdmgat (k)*farea
      hfsrol (ilmos(k)) = hfsrol (ilmos(k)) + hfsgat (k)*farea
      tfxrow (ilmos(k)) = tfxrow (ilmos(k)) + tfxgat (k)*farea
      hflrol (ilmos(k)) = hflrol (ilmos(k)) + hflgat (k)*farea
      qfsrol (ilmos(k)) = qfsrol (ilmos(k)) + qfsgat (k)*farea
      qfxrow (ilmos(k)) = qfxrow (ilmos(k)) + qfxgat (k)*farea
      efrow  (ilmos(k)) = efrow  (ilmos(k)) + efgat  (k)*farea
      qgrow  (ilmos(k)) = qgrow  (ilmos(k)) + qggat  (k)*farea
      sfctrow(ilmos(k)) = sfctrow(ilmos(k)) + sfctgat(k)*farea
      sfctdrow(ilmos(k)) = sfctdrow(ilmos(k)) + sfctdgat(k)*farea
      sfcurow(ilmos(k)) = sfcurow(ilmos(k)) + sfcugat(k)*farea
      sfcvrow(ilmos(k)) = sfcvrow(ilmos(k)) + sfcvgat(k)*farea
      sfcqrow(ilmos(k)) = sfcqrow(ilmos(k)) + sfcqgat(k)*farea
      sfchrow(ilmos(k)) = sfchrow(ilmos(k)) + sfchgat(k)*farea
      fnrow  (ilmos(k)) = fnrow  (ilmos(k)) + fngat  (k)*farea* &
                               saverad
      drrow  (ilmos(k)) = drrow  (ilmos(k)) + drgat  (k)*farea* &
                               saverad
      !
      !          * energy and water balances and residual.
      !
      ! no longer needed?
      ! ea       = qagat(k)*presgat(k)/(0.622+0.378*qagat(k))
      ! padry    = presgat(k)-ea
      ! const    = padry/(rgas*tagat(k))+ea/(rgasv*tagat(k))
      ! pme      = const*qfxgat(k)+pregat(k)
      !
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      begrol (ilmos(k)) = begrol (ilmos(k))+factadd  *farea*saverad
      !          bwgrol (ilmos(k)) = bwgrol (ilmos(k))+rofgat(k)*farea*saverad
    end do
    !
    if (switch_gas_chem) then
    ! Scatter out and average the dry deposition velocities.

      do k = 1, nml
        farea = farerot(ilmos(k),jlmos(k))
        do l = 1, nvdep
          vddprow(ilmos(k),l)= vddprow(ilmos(k),l)+ farea*vdepgat(k,l)
        enddo
      enddo

      do k = 1, nml
        farea = farerot(ilmos(k),jlmos(k))
        vdsfrow(ilmos(k)) = vdsfrow(ilmos(k)) + farea*vdsfgat(k)
      enddo
    endif
    !
    ! * Now the land-specific balances and residual.
    !
    do l=1,ignd
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        hmfgrow(ilmos(k),l) = hmfgrow(ilmos(k),l) + &
                              hmfggat(k,l)*farea*saverad
        hfcgrow(ilmos(k),l) = hfcgrow(ilmos(k),l) + &
                              hfcggat(k,l)*farea*saverad
        qfvgrow(ilmos(k),l) = qfvgrow(ilmos(k),l) + &
                              qfvggat(k,l)*farea*saverad
        gflxrow(ilmos(k),l) = gflxrow(ilmos(k),l) + &
                              gflxgat(k,l)*farea*saverad
      end do
    end do

    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      !
      fvgrow (ilmos(k))=fvgrow (ilmos(k))+fc     (k)*farea*saverad
      fvnrow (ilmos(k))=fvnrow (ilmos(k))+fcs    (k)*farea*saverad
      skygrow(ilmos(k))=skygrow(ilmos(k))+fsvf   (k)*farea*saverad
      skynrow(ilmos(k))=skynrow(ilmos(k))+fsvfs  (k)*farea*saverad
      petrow (ilmos(k))=petrow (ilmos(k))+petgat (k)*farea*saverad
      garow  (ilmos(k))=garow  (ilmos(k))+gagat  (k)*farea*saverad
      gsnorow(ilmos(k))=gsnorow(ilmos(k))+gsnogat(k)*farea*saverad
      fsgvrow(ilmos(k))=fsgvrow(ilmos(k))+fsgvgat(k)*farea*saverad
      fsgnrow(ilmos(k))=fsgnrow(ilmos(k))+fsgngat(k)*farea*saverad
      fsggrow(ilmos(k))=fsggrow(ilmos(k))+fsgggat(k)*farea*saverad
      flgvrow(ilmos(k))=flgvrow(ilmos(k))+flgvgat(k)*farea*saverad
      flgnrow(ilmos(k))=flgnrow(ilmos(k))+flgngat(k)*farea*saverad
      flggrow(ilmos(k))=flggrow(ilmos(k))+flgggat(k)*farea*saverad
      hfsvrow(ilmos(k))=hfsvrow(ilmos(k))+hfsvgat(k)*farea*saverad
      hfsnrow(ilmos(k))=hfsnrow(ilmos(k))+hfsngat(k)*farea*saverad
      hfsgrow(ilmos(k))=hfsgrow(ilmos(k))+hfsggat(k)*farea*saverad
      hflvrow(ilmos(k))=hflvrow(ilmos(k))+hflvgat(k)*farea*saverad
      hflnrow(ilmos(k))=hflnrow(ilmos(k))+hflngat(k)*farea*saverad
      hflgrow(ilmos(k))=hflgrow(ilmos(k))+hflggat(k)*farea*saverad
      hmfvrow(ilmos(k))=hmfvrow(ilmos(k))+hmfvgat(k)*farea*saverad
      hmfnrow(ilmos(k))=hmfnrow(ilmos(k))+hmfngat(k)*farea*saverad
      hmfnrol(ilmos(k))=hmfnrol(ilmos(k))+hmfngat(k)*farea
      hfcnrow(ilmos(k))=hfcnrow(ilmos(k))+hfcngat(k)*farea*saverad
      pivfrow(ilmos(k))=pivfrow(ilmos(k))+pivfgat(k)*farea*saverad
      pivlrow(ilmos(k))=pivlrow(ilmos(k))+pivlgat(k)*farea*saverad
      pinrow (ilmos(k))=pinrow (ilmos(k))+pingat (k)*farea*saverad
      pigrow (ilmos(k))=pigrow (ilmos(k))+piggat (k)*farea*saverad
      qfgrow (ilmos(k))=qfgrow (ilmos(k))+qfggat (k)*farea*saverad
      qfnrow (ilmos(k))=qfnrow (ilmos(k))+qfngat (k)*farea*saverad
      qfvlrow(ilmos(k))=qfvlrow(ilmos(k))+qfvlgat(k)*farea*saverad
      qfvfrow(ilmos(k))=qfvfrow(ilmos(k))+qfvfgat(k)*farea*saverad
      rofrow (ilmos(k))=rofrow (ilmos(k))+rofgat (k)*farea*saverad
      rofrol (ilmos(k))=rofrol (ilmos(k))+rofgat (k)*farea*savebeg
      roforow(ilmos(k))=roforow(ilmos(k))+rofogat(k)*farea*saverad
      roforol(ilmos(k))=roforol(ilmos(k))+rofogat(k)*farea*savebeg
      rofsrow(ilmos(k))=rofsrow(ilmos(k))+rofsgat(k)*farea*saverad
      rofbrow(ilmos(k))=rofbrow(ilmos(k))+rofbgat(k)*farea*saverad
      rofvrow(ilmos(k))=rofvrow(ilmos(k))+rofvgat(k)*farea*saverad
      rofnrow(ilmos(k))=rofnrow(ilmos(k))+rofngat(k)*farea*saverad
      rovgrow(ilmos(k))=rovgrow(ilmos(k))+rovggat(k)*farea*saverad
      wtrvrow(ilmos(k))=wtrvrow(ilmos(k))+wtrvgat(k)*farea*saverad
      wtrnrow(ilmos(k))=wtrnrow(ilmos(k))+wtrngat(k)*farea*saverad
      wtrgrow(ilmos(k))=wtrgrow(ilmos(k))+wtrggat(k)*farea*saverad
      wtabrow(ilmos(k))=wtabrow(ilmos(k))+wtabgat(k)*farea
      ilmorow(ilmos(k))=ilmorow(ilmos(k))+ilmogat(k)*farea
      uerow  (ilmos(k))=uerow  (ilmos(k))+uegat  (k)*farea*saverad
      hblrow (ilmos(k))=hblrow (ilmos(k))+hblgat (k)*farea
      qfslrol(ilmos(k))=qfslrol(ilmos(k))+qfsgat (k)*farea*savebeg
      beglrol(ilmos(k))=beglrol(ilmos(k))+factadd   *farea*savebeg
      bwglrol(ilmos(k))=bwglrol(ilmos(k))+rofgat(k) *farea*savebeg
      !
      rof3hrol(ilmos(k))=rof3hrol(ilmos(k))+ &
                         rofgat (k)*farea*save3hr
      rofo3hrol(ilmos(k))=rofo3hrol(ilmos(k))+ &
                         rofogat (k)*farea*save3hr

      qfnrol (ilmos(k))=qfnrol (ilmos(k))+qfngat (k)*farea
      qfvfrol(ilmos(k))=qfvfrol(ilmos(k))+qfvfgat(k)*farea
    end do
    !
    !        * calculate wgl/wgf and invariant ignd fields.
    !
    do l=1,ignd
      do k=1,nml
        thfccmiprow(ilmos(k),l) = thfccmiprow(ilmos(k),l) + THFC_CMIPgat(k,l)*farea !field capacity
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        dzgrow (ilmos(k),l) = dzgrow (ilmos(k),l)+dlzwgat(k,l)*farea
        porgrow(ilmos(k),l) = porgrow(ilmos(k),l)+porggat(k,l)*farea
        fcaprow(ilmos(k),l) = fcaprow(ilmos(k),l)+thfcgat(k,l)*farea
        wgfrow (ilmos(k),l) = wgfrow (ilmos(k),l)+ &
                              thicgat(k,l)*dlzwgat(k,l)*rhoice*farea
        wglrow (ilmos(k),l) = wglrow (ilmos(k),l)+ &
                              thlqgat(k,l)*dlzwgat(k,l)*rhow*farea
      end do
    end do ! loop 410
    !
    !        * calculate diagnostic ican+1 fields to be used else where in physics.
    !
    do l=1,icanp1
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        fcanrow(ilmos(k),l) = fcanrow(ilmos(k),l)+fcangat(k,l)*farea
        lnz0row(ilmos(k),l) = lnz0row(ilmos(k),l)+lnz0gat(k,l)*farea
      end do
    end do ! loop 412
    !
    !        * calculation of soil moisture and bare soil fraction for dust source.
    !        * for purposes of dust generation, snow-covered bare ground treated
    !        * as "VEGETATION", ie no generation.
    !        * bound soil moisture fraction to take into account additional
    !        * ponded water stored in thlq(1).
    !
    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if

      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if

      if (porggat(k,1)>0.) then
        smf=max(0.,min((thlqgat(k,1)+thicgat(k,1))/porggat(k,1),1.))
      else
        smf=0.
      end if
      bsfrac (ilmos(k))=bsfrac (ilmos(k)) + bsf       *farea
      smfrac (ilmos(k))=smfrac (ilmos(k)) + smf       *farea
      gtrowl (ilmos(k))=gtrowl (ilmos(k)) + gtgat  (k)*farea
      snorowl(ilmos(k))=snorowl(ilmos(k)) + snogat (k)*farea
      cdml   (ilmos(k))=cdml   (ilmos(k)) + cdmgat (k)*farea
      fnrol  (ilmos(k))=fnrol  (ilmos(k)) + fngat  (k)*farea
      fcrol  (ilmos(k))=fcrol  (ilmos(k)) + fc     (k)*farea
      fgrol  (ilmos(k))=fgrol  (ilmos(k)) + fg     (k)*farea
      fcsrol (ilmos(k))=fcsrol (ilmos(k)) + fcs    (k)*farea
      fgsrol (ilmos(k))=fgsrol (ilmos(k)) + fgs    (k)*farea
    end do ! loop 415
    !
    do k=1,nml
      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if
      !
      if (bsfrac(ilmos(k))>0.) then
        farea=bsf/bsfrac(ilmos(k))
      else
        farea=0.
      end if
      !
      gtrowbs(ilmos(k)) = gtrowbs(ilmos(k)) + gtrowbsgat(k)*farea
      vmodsbsk          = sqrt( sfcubsgat(k)**2 + sfcvbsgat(k)**2 &
                               + gustgat(k)**2)
      vmodsbs(ilmos(k)) = vmodsbs(ilmos(k)) + vmodsbsk     *farea
      ustarbs(ilmos(k)) = ustarbs(ilmos(k)) + ustarbsgat(k)*farea
    end do
  end if
  !***********************************************************************
  !     * end land component.
  !***********************************************************************
end
