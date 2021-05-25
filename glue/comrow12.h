#include "cppdef_config.h"
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
! For the units specification, the following conventions have been
! adopted for dimensionless fields:
! - Explict fields like albedo and cloud amount, etc., which could be either fractions or %, will be indicated as such.
! - Where it is convention and sensible write ratios explicitly, e.g., mixing ratios would be written as [Kg/Kg].
! - All other dimensionless fields would be [dimensionless],
!
! All tiled fields are instantaneous unless otherwise noted.    
!===================================================================
!     * general physics arrays.
!
  real :: luinrow !<
  real :: luimrow !<
  real :: lrinrow !<
  real :: lrimrow !<
  real :: ilmorow !<
  real :: llakrow !<
  real :: ldmxrow !<
  real :: lzicrow !<
#if defined (flake)
  real :: ltavrow !<
  real :: lticrow !<
  real :: ltsnrow !<
  real :: lshprow !<
  real :: ltmxrow !<
  real :: ltwbrow !<
  real :: lzsnrow !<
#endif
#if defined (cslm)
  real :: nlklrow !<
#endif
  real :: lamnrot !<
  real :: lamxrot !<
  real :: lnz0rot !<
  real :: mvrot !<
  real :: mvrow !<
  real :: no3row !<
  real :: nh3row !<
  real :: nh4row !<
  real :: no3rol !<
  real :: nh3rol !<
  real :: nh4rol !<
  real :: lw_ext_sa_row !<
  real :: lw_ext_sa_rol !<
  real :: lw_ssa_sa_row !<
  real :: lw_ssa_sa_rol !<
  real :: lw_g_sa_row !<
  real :: lw_g_sa_rol !<
  real :: ntrow !<
  real :: n20row !<
  real :: n50row !<
  real :: n100row !<
  real :: n200row !<
  real :: abb1rol
  real :: abb1row
  real :: abb2rol
  real :: abb2row
  real :: abb3rol
  real :: abb3row
  real :: abb4rol
  real :: abb4row
  real :: abb5rol
  real :: abb5row
  real :: abbtrol
  real :: abbtrow
  real :: abs1rol
  real :: abs1row
  real :: abs2rol
  real :: abs2row
  real :: abs3rol
  real :: abs3row
  real :: abs4rol
  real :: abs4row
  real :: abs5rol
  real :: abs5row
  real :: abstrol
  real :: abstrow
  real :: ailcbrot
  real :: ailcgrot
  real :: ailcrot
  real :: algdnrot
  real :: algdvrot
  real :: algwnrot
  real :: algwvrot
  real :: alicrot
  real :: almcrow
  real :: almxrow
  real :: alphrow
  real :: altirow
  real :: alvcrot
  real :: ancgrtl
  real :: ancsrtl
  real :: anrot
  real :: anrow
  real :: bairrol
  real :: bairrow
  real :: baltrol
  real :: bbiorol
  real :: bbiorow
  real :: bcdrol
  real :: bcdrow
  real :: bcsnrot
  real :: bcsnrow
  real :: bcsrow
  real :: bdtfrow
  real :: begirol
  real :: begkrol
  real :: beglrol
  real :: begorol
  real :: begrol
  real :: betfrow
  real :: bfirrol
  real :: bfirrow
  real :: birot
  real :: blakrow
  real :: bleafcrot
  real :: bmasvrot
  real :: brfrrow
  real :: bsfcrol
  real :: bsfcrow
  real :: bshirol
  real :: bshirow
  real :: bstkrol
  real :: bstkrow
  real :: bwgirol
  real :: bwgkrol
  real :: bwglrol
  real :: bwgorol
  real :: bwgrol
  real :: c3crrow
  real :: c3grrow
  real :: c3pfrow
  real :: c4crrow
  real :: c4grrow
  real :: c4pfrow
  real :: calicrot
  real :: calvcrot
  real :: caperow
  real :: cbmfrol
  real :: cbrnrow
  real :: cdcbrol
  real :: cdcbrow
  real :: cdebrot
  real :: cdebrow
  real :: cfcanrot
  real :: cffdrow
  real :: cffvrow
  real :: cfgprol
  real :: cfgprow
  real :: cfhtrow
  real :: cfldrow
  real :: cflfrow
  real :: cflhrow
  real :: cfluxcgrot
  real :: cfluxcsrot
  real :: cflvrow
  real :: cfnbrow
  real :: cfnerow
  real :: cfnlrow
  real :: cfnprow
  real :: cfnrrow
  real :: cfnsrow
  real :: cfrdrol
  real :: cfrdrow
  real :: cfrgrow
  real :: cfrhrol
  real :: cfrhrow
  real :: cfrmrow
  real :: cfrvrol
  real :: cfrvrow
  real :: ch4hrow
  real :: ch4nrow
  real :: chfxrow
  real :: chumrot
  real :: chumrow
  real :: cicrow
  real :: cict3hrow
  real :: cictrol
  real :: cictrow
  real :: cinhrow
  real :: clairow
  real :: clayrot
  real :: clbrol
  real :: clbrot
  real :: clcvrow
  real :: cldarol
  real :: cldarow
  real :: cldorol
  real :: cldorow
  real :: cldrow
  real :: cldt3hrow
  real :: cldtrol
  real :: cldtrow
  real :: clndrow
  real :: clwrow
  real :: clwt3hrow
  real :: clwtrol
  real :: clwtrow
  real :: cmascrot
  real :: cmasrot
  real :: co2cg1rot
  real :: co2cg2rot
  real :: co2cs1rot
  real :: co2cs2rot
  real :: cqfxrow
  real :: crpfrow
  real :: csalrol
  real :: csalrot
  real :: csbrol
  real :: csbrot
  real :: cscbrol
  real :: cscbrow
  real :: csdbrol
  real :: csdbrot
  real :: csdrol
  real :: csdrot
  real :: csfbrol
  real :: csfbrot
  real :: csfrol
  real :: csfrot
  real :: cszrol
  real :: curfrow
  real :: cvarrow
  real :: cvegrot
  real :: cvegrow
  real :: cvglrow
  real :: cvgrrow
  real :: cvgsrow
  real :: cvmcrow
  real :: cvsgrow
  real :: cw1drow
  real :: cw2drow
  real :: dd4row
  real :: dd6row
  real :: ddbrow
  real :: dddrow
  real :: ddorow
  real :: ddsrow
  real :: deltrow
  real :: delurow
  real :: depbrow
  real :: dlzwrot
  real :: dmcdrow
  real :: dmcrol
  real :: dmcrow
  real :: dmcurow
  real :: dmsorol
  real :: dmsorow
  real :: dox4row
  real :: doxdrow
  real :: dpthrot
  real :: dpthrow
  real :: drnrot
  real :: drrow
  real :: dtmprow
  real :: dustrow
  real :: duthrow
  real :: duwdrow
  real :: dzgrow
  real :: ea55rol
  real :: ea55row
  real :: eaibrow
  real :: eaiorow
  real :: eaisrow
  real :: edmsrol
  real :: edmsrow
  real :: edslrow
  real :: edsorow
  real :: efibrow
  real :: efiorow
  real :: efisrow
  real :: ehcvrow
  real :: ehevrow
  real :: emisrot
  real :: emisrow
  real :: envrow
  real :: eostrol
  real :: eostrow
  real :: escvrow
  real :: esdrow
  real :: esevrow
  real :: esfbrow
  real :: esforow
  real :: esfsrow
  real :: estbrow
  real :: estorow
  real :: estsrow
  real :: esvcrow
  real :: esverow
  real :: exb1rol
  real :: exb1row
  real :: exb2rol
  real :: exb2row
  real :: exb3rol
  real :: exb3row
  real :: exb4rol
  real :: exb4row
  real :: exb5rol
  real :: exb5row
  real :: exbtrol
  real :: exbtrow
  real :: expwrow
  real :: exs1rol
  real :: exs1row
  real :: exs2rol
  real :: exs2row
  real :: exs3rol
  real :: exs3row
  real :: exs4rol
  real :: exs4row
  real :: exs5rol
  real :: exs5row
  real :: exstrol
  real :: exstrow
  real :: fa10row
  real :: fa1row
  real :: fa2row
  real :: fairrol
  real :: fairrow
  real :: fallhrot
  real :: fallrow
  real :: farerot
  real :: fbbcrol
  real :: fbbcrow
  real :: fcancrot
  real :: fcanrot
  real :: fcaprow
  real :: fcolrot
  real :: fcolrow
  real :: fdl3hrow
  real :: fdlc3hrow
  real :: fdlcrol
  real :: fdlcrot
  real :: fdlcrow
  real :: fdlrol
  real :: fdlrot
  real :: fdlrow
  real :: fladrol
  real :: flamrol
  real :: flamrow
  real :: flanrol
  real :: flanrow
  real :: flaurol
  real :: flcdrol
  real :: flcurol
  real :: flg3hrow
  real :: flgcrow
  real :: flggrow
  real :: flglrow
  real :: flgnrow
  real :: flgrol
  real :: flgrot
  real :: flgrow
  real :: flgvrow
  real :: flkrrow
  real :: flkurow
  real :: flndrow
  real :: fnlarow
  real :: fnlrow
  real :: fnrot
  real :: fnrow
  real :: fsadrol
  real :: fsamrol
  real :: fsamrow
  real :: fsanrol
  real :: fsanrow
  real :: fsaurol
  real :: fscdrol
  real :: fscurol
  real :: fsd3hrow
  real :: fsdbrol
  real :: fsdbrot
  real :: fsdcrow
  real :: fsdrol
  real :: fsdrot
  real :: fsdrow
  real :: fsfbrol
  real :: fsfbrot
  real :: fsfrol
  real :: fsfrot
  real :: fsg3hrow
  real :: fsgc3hrow
  real :: fsgcrol
  real :: fsgcrow
  real :: fsggrow
  real :: fsgirol
  real :: fsglrow
  real :: fsgnrow
  real :: fsgorol
  real :: fsgrol
  real :: fsgrot
  real :: fsgrow
  real :: fsgvrow
  real :: fsirol
  real :: fsirot
  real :: fslorol
  real :: fslorow
  real :: fsnowrtl
  real :: fso3hrow
  real :: fsorol
  real :: fsorow
  real :: fsr3hrow
  real :: fsrc3hrow
  real :: fsrcrol
  real :: fsrcrow
  real :: fsrrol
  real :: fsrrow
  real :: fss3hrow
  real :: fssbrol
  real :: fssbrot
  real :: fssc3hrow
  real :: fsscbrol
  real :: fsscbrot
  real :: fsscrol
  real :: fsscrow
  real :: fssrol
  real :: fssrow
  real :: fsvrol
  real :: fsvrot
  real :: fsvrow
  real :: ftoxrow
  real :: ftoyrow
  real :: fvgrow
  real :: fvnrow
  real :: gamrow
  real :: garow
  real :: gflxrow
  real :: gicnrow
  real :: gleafcrot
  real :: gredrow
  real :: grksrot
  real :: growtrot
  real :: grsfrow
  real :: gsnorow
  real :: gtarow
  real :: gtrol
  real :: gtrot
  real :: gtrow
  real :: gtrox
  real :: gustrow
  real :: h2o2rol
  real :: h2o2row
  real :: hblrow
  real :: hcpsrot
  real :: hfcgrow
  real :: hfclrow
  real :: hfcnrow
  real :: hfcvrow
  real :: hfl3hrow
  real :: hflgrow
  real :: hflirol
  real :: hfllrow
  real :: hflnrow
  real :: hflrow
  real :: hflvrow
  real :: hfs3hrow
  real :: hfsgrow
  real :: hfsirol
  real :: hfslrow
  real :: hfsnrow
  real :: hfsrow
  real :: hfsvrow
  real :: hlakrow
  real :: hmfgrow
  real :: hmflrow
  real :: hmfnrow
  real :: hmfvrow
  real :: hno3rol
  real :: hno3row
  real :: hrlcrow
  real :: hrlrow
  real :: hrscrow
  real :: hrsrow
  real :: hsearol
  integer :: igdrrot
  integer :: iseedrow
  integer :: isndrot
  integer :: ndtfrow
  integer :: netfrow
  real :: o3crol
  real :: o3crow
  real :: o3rol
  real :: o3row
  real :: oairrol
  real :: oairrow
  real :: obiorol
  real :: obiorow
  real :: odb1rol
  real :: odb1row
  real :: odb2rol
  real :: odb2row
  real :: odb3rol
  real :: odb3row
  real :: odb4rol
  real :: odb4row
  real :: odb5rol
  real :: odb5row
  real :: odbtrol
  real :: odbtrow
  real :: odbvrol
  real :: odbvrow
  real :: ods1rol
  real :: ods1row
  real :: ods2rol
  real :: ods2row
  real :: ods3rol
  real :: ods3row
  real :: ods4rol
  real :: ods4row
  real :: ods5rol
  real :: ods5row
  real :: odstrol
  real :: odstrow
  real :: odsvrol
  real :: odsvrow
  real :: ofb1rol
  real :: ofb1row
  real :: ofb2rol
  real :: ofb2row
  real :: ofb3rol
  real :: ofb3row
  real :: ofb4rol
  real :: ofb4row
  real :: ofb5rol
  real :: ofb5row
  real :: ofbtrol
  real :: ofbtrow
  real :: ofirrol
  real :: ofirrow
  real :: ofs1rol
  real :: ofs1row
  real :: ofs2rol
  real :: ofs2row
  real :: ofs3rol
  real :: ofs3row
  real :: ofs4rol
  real :: ofs4row
  real :: ofs5rol
  real :: ofs5row
  real :: ofsgrol
  real :: ofstrol
  real :: ofstrow
  real :: ohrol
  real :: ohrow
  real :: olr3hrow
  real :: olrc3hrow
  real :: olrcrol
  real :: olrcrow
  real :: olrrol
  real :: olrrow
  real :: ometrow
  real :: orgmrot
  real :: osfcrol
  real :: osfcrow
  real :: oshirol
  real :: oshirow
  real :: ostkrol
  real :: ostkrow
  real :: ozrol
  real :: ozrow
  real :: paicrot
  real :: parrol
  real :: parrot
  real :: pblhrow
  real :: pbltrow
  real :: pchfrow
  real :: pcp3hrow
  real :: pcpc3hrow
  real :: pcpcrol
  real :: pcpcrow
  real :: pcpl3hrow
  real :: pcpn3hrow
  real :: pcpnrol
  real :: pcpnrow
  real :: pcprol
  real :: pcprow
  real :: pcps3hrow
  real :: pcpsrow
  real :: pdsfrol
  real :: pdsfrow
  real :: petrow
  real :: phdrow
  real :: phierow
  real :: phisrow
  real :: phlrow
  real :: phsrow
  real :: pigrow
  real :: pilrow
  real :: pinrow
  real :: pivfrow
  real :: pivlrow
  real :: plhfrow
  real :: pmsl3hrow
  real :: pmslirol
  real :: pmslrol
  real :: porgrot
  real :: porgrow
  real :: posphrot
  real :: prefrot
  real :: pressure_sa_rol
  real :: pressure_sa_row
  real :: psarow
  real :: pshfrow
  real :: psirow
  real :: psisrot
  real :: psiwrot
  real :: psrol
  real :: pwat3hrow
  real :: pwatirol
  real :: pwatrom
  real :: pwatrow
  real :: qarol
  real :: qavrot
  real :: qfgrow
  real :: qflrow
  real :: qfnrol
  real :: qfnrow
  real :: qfsirol
  real :: qfslrol
  real :: qfsorol
  real :: qfsrow
  real :: qfvfrol
  real :: qfvfrow
  real :: qfvgrow
  real :: qfvlrow
  real :: qfxrow
  real :: qtpcrol
  real :: qtpfrom
  real :: qtphrom
  real :: qtpmrol
  real :: qtpprol
  real :: qtprol
  real :: qtptrom
  real :: qtpvrol
  real :: qwf0rol
  real :: qwfmrol
  real :: rainsrol
  real :: refrot
  real :: refrow
  real :: rhomrow
  real :: rhonrot
  real :: rhonrow
  real :: rhrol
  real :: rhrow
  real :: rkhrol
  real :: rkhrow
  real :: rkmrol
  real :: rkmrow
  real :: rkqrol
  real :: rkqrow
  real :: rmatcrot
  real :: rmlcgrtl
  real :: rmlcsrtl
  real :: rof3hrol
  real :: rofbrow
  real :: rofnrow
  real :: roforol
  real :: roforow
  real :: rofrol
  real :: rofrow
  real :: rofsrow
  real :: rofvrow
  real :: rootcrot
  real :: rootdrot
  real :: roothrot
  real :: rootrot
  real :: rovgrow
  real :: rtctmrot
  real :: sairrol
  real :: sairrow
  real :: salbrol
  real :: salbrot
  real :: sandrot
  real :: sbiorol
  real :: sbiorow
  real :: scdnrow
  real :: sclfrow
  real :: sdhprow
  real :: sdo3row
  real :: sfirrol
  real :: sfirrow
  real :: sfrcrol
  real :: sicnrow
  real :: sicrow
  real :: sigxrow
  real :: skygrow
  real :: skynrow
  real :: slaicrot
  real :: slairot
  real :: slhprow
  real :: slimrlh
  real :: slimrlw
  real :: slimrol
  real :: slimrsh
  real :: slo3row
  real :: slwcrow
  real :: smcrow
  real :: smfrrow
  real :: smltrow
  real :: snorot
  real :: snorow
  real :: snowsrol
  real :: so4crol
  real :: so4crow
  real :: socirot
  real :: soilcrot
  real :: spotrow
  real :: sq3hrow
  real :: sqrow
  real :: srhnrow
  real :: srhrol
  real :: srhrow
  real :: srhxrow
  real :: ssfcrol
  real :: ssfcrow
  real :: sshirol
  real :: sshirow
  real :: sshprow
  real :: sso3row
  real :: sstkrol
  real :: sstkrow
  real :: st01row
  real :: st02row
  real :: st03row
  real :: st04row
  real :: st06row
  real :: st13row
  real :: st14row
  real :: st15row
  real :: st16row
  real :: st17row
  real :: st3hrow
  real :: stemcrot
  real :: stemhrot
  real :: stmnrow
  real :: stmxrow
  real :: strol
  real :: strow
  real :: su3hrow
  real :: surol
  real :: surow
  real :: suz0rol
  real :: suz0row
  real :: sv3hrow
  real :: svrol
  real :: svrow
  real :: sw_ext_sa_rol
  real :: sw_ext_sa_row
  real :: sw_g_sa_rol
  real :: sw_g_sa_row
  real :: sw_ssa_sa_rol
  real :: sw_ssa_sa_row
  real :: swarol
  real :: swarow
  real :: swrol
  real :: swxrow
  real :: swxurow
  real :: swxvrow
  real :: t0lkrow
  real :: tacnrow
  real :: tarol
  real :: tartl
  real :: tavrot
  real :: tbarcrtl
  real :: tbarcsrtl
  real :: tbargrtl
  real :: tbargsrtl
  real :: tbarrtl
  real :: tbasrot
  real :: tbasrow
  real :: tbndrol
  real :: tbndrow
  real :: tcanortl
  real :: tcansrtl
  real :: tcdrol
  real :: tcdrow
  real :: tcsrot
  real :: tcsrow
  real :: tcvrow
  real :: tdoxrow
  real :: tdoyrow
  real :: tempcrot
  real :: tfxrow
  real :: tgrot
  real :: tgrow
  real :: thfcrot
  real :: thicecrtl
  real :: thicrot
  real :: thisylrot
  real :: thliqcrtl
  real :: thliqgrtl
  real :: thlqrot
  real :: thlwrot
  real :: thmrot
  real :: thrarot
  real :: thrrot
  real :: tkelrow
  real :: tlakrow
  real :: tnrot
  real :: tnrow
  real :: todfcrot
  real :: tpndrot
  real :: treerow
  real :: troprol
  real :: troprow
  real :: tsfsrot
  real :: ttlcrol
  real :: ttpcrol
  real :: ttplrol
  real :: ttpmrol
  real :: ttpprol
  real :: ttprol
  real :: ttpsrol
  real :: ttpvrol
  real :: ttrot
  real :: ttrow
  real :: ttscrol
  real :: tvrot
  real :: tvrow
  real :: uarol
  real :: uerow
  real :: ufsinstrol
  real :: ufsirol
  real :: ufsorol
  real :: ufsrol
  real :: ufsrow
  real :: usmkrow
  real :: varol
  real :: vegfrow
  real :: veghrot
  real :: vfsinstrol
  real :: vfsirol
  real :: vfsorol
  real :: vfsrol
  real :: vfsrow
  real :: vgfrrow
  real :: vtaurol
  real :: vtaurow
  real :: w055_ext_gcm_sa_rol
  real :: w055_ext_gcm_sa_row
  real :: w055_ext_sa_rol
  real :: w055_ext_sa_row
  real :: w055_vtau_sa_rol
  real :: w055_vtau_sa_row
  real :: w110_ext_gcm_sa_rol
  real :: w110_ext_gcm_sa_row
  real :: w110_ext_sa_rol
  real :: w110_ext_sa_row
  real :: w110_vtau_sa_rol
  real :: w110_vtau_sa_row
  real :: wdd4row
  real :: wdd6row
  real :: wddbrow
  real :: wdddrow
  real :: wddorow
  real :: wddsrow
  real :: wdl4row
  real :: wdl6row
  real :: wdlbrow
  real :: wdldrow
  real :: wdlorow
  real :: wdlsrow
  real :: wds4row
  real :: wds6row
  real :: wdsbrow
  real :: wdsdrow
  real :: wdsorow
  real :: wdssrow
  real :: wetfrow
  real :: wetsrow
  real :: wfrarow
  real :: wgf3hrow
  real :: wgfrow
  real :: wgl3hrow
  real :: wglrow
  real :: wrkarol
  real :: wrkbrol
  real :: wsnorot
  real :: wsnorow
  real :: wtabrow
  real :: wtrgrow
  real :: wtrnrow
  real :: wtrvrow
  real :: wvfrot
  real :: wvfrow
  real :: wvlrot
  real :: wvlrow
  real :: xfsrow
  real :: xsfxrol
  real :: xsfxrow
  real :: xsrfrol
  real :: xsrfrow
  real :: xtpfrom
  real :: xtphrom
  real :: xtptrom
  real :: xtvirom
  real :: xtviros
  real :: xtvirow
  real :: xwf0rol
  real :: xwfmrol
  real :: zbtwrot
  real :: zdetrow
  real :: zgrol
  real :: znrow
  real :: zolncrot
  real :: zpndrot
  real :: zpndrow
  real :: zspdrow

  common /row/ almcrow (ilg,ilev) !< Clear-sky  variance mixing length for statistical cloud scheme. [m] ON="ALMC"
  common /row/ almxrow (ilg,ilev) !< Cloudy-sky variance mixing length for statistical cloud scheme. [m] ON="ALMX"
  common /row/ cicrow  (ilg,ilev) !< Cloud ice mixing ratio [Kg/Kg] ON=" CIC"
  common /row/ clcvrow (ilg,ilev) !< Deep convection cloud fraction [dimensionless] ON="CLCV"
  common /row/ cldrow  (ilg,ilev) !< Cloud fraction [dimensionless] ON=" CLD"
  common /row/ clwrow  (ilg,ilev) !< Cloud liquid water mixing ratio [Kg/Kg] ON=" CLW"
  common /row/ csalrol (ilg,nbs) !< Instantaneous clear-sky solar band-specific surface albedo aggregated over all tiles. [dimensionless] ON="CSAL"
  common /row/ csalrot (ilg,im,nbs) !< Tiled clear-sky solar band-specific surface albedo [dimensionless] ON="CSAT"
  common /row/ cvarrow (ilg,ilev) !< Cloud variance [Kg/Kg] ON="CVAR"
  common /row/ cvmcrow (ilg,ilev) !< Field contributing to variance from convection [dimensionless] ON="CVMC"
  common /row/ cvsgrow (ilg,ilev) !< Contribution to the variance of the supersaturation variable die to convective processes [Kg/Kg] ON="CFSG"
  common /row/ h2o2rol (ilg,levox) !< Target interpolation field for H2O2 oxidant [m3/m3(VMR)] IN="H2OL" ON="H2OL"
  common /row/ h2o2row (ilg,levox) !< H2O2 Oxidant Concentration [m3/m3(VMR)] ON="H2O2"
  common /row/ hno3rol (ilg,levox) !< Target interpolation field for HNO3 oxidant [m3/m3(VMR)] IN="HNOL" ON="HNOL"
  common /row/ hno3row (ilg,levox) !< HNO3 Oxidant Concentration [m3/m3(VMR)] ON="HNO3"
  common /row/ hrlrow  (ilg,ilev) !< All-sky thermal heating rate [K/s] ON="HRL"
  common /row/ hrsrow  (ilg,ilev) !< All-sky solarheating rate [K/s] ON="HRS"
  common /row/ hrlcrow (ilg,ilev) !< Clear-sky thermal heating rate [K/s] ON="HLCR"
  common /row/ hrscrow (ilg,ilev) !< Clear-sky solar heating rate [K/s] ON="HSCR"
  common /row/ nh3rol  (ilg,levox) !< Target interpolation field for NH3 oxidant [m3/m3(VMR)] IN="NH3L" ON="NH3L"
  common /row/ nh3row  (ilg,levox) !< NH3 oxidant Concentration [m3/m3(VMR)] ON=" NH3"
  common /row/ nh4rol  (ilg,levox) !< Target interpolation field for NH4 oxidant [m3/m3(VMR)] IN="NH4L" ON="NH4L"
  common /row/ nh4row  (ilg,levox) !< NH4 oxidant Concentration [m3/m3(VMR)] ON=" NH4"
  common /row/ no3rol  (ilg,levox) !< Target interpolation field for NO3 oxidant [m3/m3(VMR)] IN="NO3L" ON="NO3L"
  common /row/ no3row  (ilg,levox) !< NO3 oxidant Concentration [m3/m3(VMR)] ON=" NO3"
  common /row/ o3rol   (ilg,levox) !< Target interpolation field for O3 oxidant [m3/m3(VMR)] IN=" O3L"  ON=" O3L"
  common /row/ o3row   (ilg,levox) !< O3 Concentration [m3/m3(VMR)] ON="  O3"
  common /row/ o3crol  (ilg,levozc) !< Target interpolation field for O3C chemical ozone [m3/m3(VMR)] IN="O3CL" ON="O3CL"
  common /row/ o3crow  (ilg,levozc) !< Chemical ozone concentration used in chemistry and convection [m3/m3(VMR)] ON=" O3C"
  common /row/ ohrol   (ilg,levox) !< Target interpolation field for OH oxidant [m3/m3(VMR)] IN=" OHL" ON=" OHL"
  common /row/ ohrow   (ilg,levox) !< OH oxidant Concentration [m3/m3(VMR)] ON="  OH"
  common /row/ ometrow (ilg,ilev) !< Vertical velocity (positive downwards) [Pa] ON="OMET"
  common /row/ ozrol   (ilg,levoz) !< Target interpolation field for radiative ozone [m3/m3(VMR)] IN="  OZ" ON="  OZ"
  common /row/ ozrow   (ilg,levoz) !< Radiative ozone concentration used in radiation [m3/m3(VMR)] ON=" OZL"
  common /row/ qwf0rol (ilg,ilev) !< Absolute value of moisture physics tendencies at time T0 [(Kg/Kg)/sec] ON="QWF0"
  common /row/ qwfmrol (ilg,ilev) !< Absolute value of moisture physics tendencies at time T-1 [(Kg/Kg)/sec] ON="QWFM"
  common /row/ rhrow   (ilg,ilev) !< Relative humidity [dimensionless] ON="  RH"
  common /row/ salbrol (ilg,nbs) !< Instantaneous all-sky solar band-specific surface albedo aggregated over all tiles. [dimensionless] ON="SALB"
  common /row/ salbrot (ilg,im,nbs) !< Tiled all-sky solar band-specific surface albedo [dimensionless] ON="SALT"
  common /row/ scdnrow (ilg,ilev) !< Shallow cumulus cloud droplet number concentration [1/m3] ON="SCDN"
  common /row/ sclfrow (ilg,ilev) !< Shallow cumulus cloud fraction [dimensionless] ON="SCLF"
  common /row/ slwcrow (ilg,ilev) !< Shallow cumulus cloud liquid mixing ratio [Kg/Kg] ON="SLWC"
  common /row/ tacnrow (ilg,ilev) !< Cloud optical depth [dimensionless] ON="TACN"
  common /row/ tbndrol (ilg,ilev) !< Number of times temperatures are clipped on a radiative timestep [dimensionless] ON="TBNL"
  common /row/ tbndrow (ilg,ilev) !< Average number of times temperatures are clipped over ISRAD timesteps [dimensionless] ON="TBND"
  common /row/ ea55rol (ilg,ilev) !< Instantaneous aerosol extinction optical thickness at 0.55 microns [dimensionless] ON="E55L"
  common /row/ ea55row (ilg,ilev) !< Average aerosol extinction optical thickness at 0.55 microns  [dimensionless] ON="EA55"
  common /row/ wrkarol (ilg,nbs) !< Vertically integrated aerosol optical thickness [dimensionless] ON="WRKA"
  common /row/ wrkbrol (ilg,nbs) !< Vertically integrated aerosol absorption thickness [dimensionless] ON="WRKB"
  common /row/ zdetrow (ilg,ilev) !< Convective liquid cloud water detrainment [Kg/Kg] ON="ZDET"
  common /row/ sfrcrol (ilg,ilev,ntrac) !< Ratio of in-cloud over clear-sky tracer mixing ratios from the previous time step.  [dimensionless] ON="SFxx"
  common /row/ altirow (ilg,ilev) !< Average height above sea level [m] ON="ALTI"
  !
  !     * FTOXROW,FTOYROW - X,Y COMPONENTS OF ORO GW MOMENTUM FLUX.
  !     * TDOXROW,TDOYROW - X,Y COMPONENTS OF ORO GW TENDENCIES.
  !
  common /row/ ftoxrow (ilg,ilev) !< Net eastward  gravity wave momentum flux [Nm] ON="FTOX"
  common /row/ ftoyrow (ilg,ilev) !< Net northward gravity wave momentum flux [Nm] ON="FTOY"
  common /row/ tdoxrow (ilg,ilev) !< Net eastward  gravity wave tendency [m/sec2]  ON="TDOX"
  common /row/ tdoyrow (ilg,ilev) !< Net northward gravity wave tendency [m/sec2]  ON="TDOY"
  !
  !     * ARRAY FOR IN ANGLE FROM DUE EAST TO LOCAL ZONAL DIRECTION
  !     * HERE IN THE SPECTRAL MODEL THIS IS ALWAYS ZERO, AND SO NO PACK ARRAYS ARE NEEDED
  !     * THIS ROW ARRAY WILL BE ZEROED OUT IN THE CORE ROUTINE BEFORE PHYSICS IS CALLED.
  !
  common /row/ phierow(ilg) !< Orientation angle of due east relative to the local zonal direction for GWD [dimensionless] IN="PHIE"ON="PHIE"

  common /row/ alphrow (ilg) !< Fraction of GWD variance which is 2D [dimensionless] IN="ALPH" ON="ALPH"
  common /row/ begirol (ilg) !< Net surface energy flux (positive downward) over seaice tile [W/m2] ON="BEGI"
  common /row/ begkrol (ilg) !< Net surface energy flux (positive downward) over unresolved lake tile [W/m2] ON="BEGK"
  common /row/ beglrol (ilg) !< Net surface energy flux (positive downward) over land tiles [W/m2] ON="BEGL"
  common /row/ begorol (ilg) !< Net surface energy flux (positive downward) over open ocean tile [W/m2] ON="BEGO"
  common /row/ begrol  (ilg) !< Net surface energy flux (positive downward) aggregated over all tiles [W/m2] ON=" BEG"
  common /row/ bwgirol (ilg) !< Net fresh water flux (positive downward) over seaice tile [Kg/(m2-sec)] ON="BWGI"
  common /row/ bwgkrol (ilg) !< Net fresh water flux (positive downward) over unresolved lakes tile [Kg/(m2-sec)] ON="BWGK"
  common /row/ bwglrol (ilg) !< Net fresh water flux (positive downward) over land tiles [Kg/(m2-sec)] ON="BWGL"
  common /row/ bwgorol (ilg) !< Net fresh water flux (positive downward) over open ocean tile [Kg/(m2-sec)] ON="BWGO"
  common /row/ bwgrol  (ilg) !< Net fresh water flux (positive downward) aggregated over all tiles [Kg/(m2-sec)] ON=" BWG"
  common /row/ cbmfrol (ilg) !< Cloud base mass flux [Mb/sec] ON="CBML"
  common /row/ chfxrow (ilg) !< Liquid water static energy at cloud base [J/(m2-sec)] ON="CHFX"
  common /row/ cictrow (ilg) !< Ice water path [Kg/m2] ON="CICT"
  common /row/ clbrol  (ilg) !< Instantaneous net clear-sky longwave flux at the surface aggregated over all tiles [W/m2] ON="CLBL"
  common /row/ clbrot (ilg,im) !< Tiled instantaneous net clear-sky longwave flux at the surface [W/m2] ON="CLBT"
  common /row/ cldtrow (ilg) !< Average total cloud fraction [dimensionless] ON="CLDT"
  common /row/ cldorol (ilg) !< Instantaneous total cloud fraction above a certain optical depth [dimensionless] ON="CLOL"
  common /row/ cldorow (ilg) !< Average total cloud fraction above a certain optical depth [dimensionless] ON="CLDO"
  common /row/ cldarol (ilg) !< Instantaneous total cloud fraction that is consistent with WRKB [dimensionless] ON="CLAL"
  common /row/ cldarow (ilg) !< Average total cloud fraction that is consistent with WRKB [dimensionless] ON="CLDA"
  common /row/ clwtrow (ilg) !< Liquid water path [Kg/m2] ON="CLWT"
  common /row/ cqfxrow (ilg) !< Total water flux at cumulus cloud base [Kg/(m2-sec)] ON="CQFX"
  common /row/ csbrol  (ilg) !< Instantaneous net clear-sky solar flux at the surface aggregated over all tiles [W/m2] ON="CSBL"
  common /row/ csbrot (ilg,im) !< Tiled instantaneous net clear-sky solar flux at the surface [W/m2] ON="CSBT"
  common /row/ csdrol  (ilg) !< Instantaneous direct clear-sky solar flux at the surface aggregated over all tiles [W/m2] ON="CSDL"
  common /row/ csdrot (ilg,im) !< Tiled direct clear-sky solar flux at the surface [W/m2] ON="CSDT"
  common /row/ csfrol  (ilg) !< Instantaneous diffuse clear-sky solar flux at the surface aggregated over all tiles [W/m2] ON="CSFL"
  common /row/ csfrot (ilg,im) !< Tiled diffuse clear-sky solar flux at the surface [W/m2] ON="CSFT"
  common /row/ cszrol  (ilg) !< Instantaneous cosine of zenith angle [dimensionless] ON="CSZL"
  common /row/ deltrow (ilg) !< Normalized net slope of 2D ridge for GWD (-1 <= DELTA <= 1)  [dimensionless] IN="DELT" ON="DELT"
  common /row/ dmsorol (ilg) !< Target oceanic DMS concentrations (Kettle) [Kg/Kg] IN="DMSL" ON="DMSL"
  common /row/ dmsorow (ilg) !< Current oceanic DMS concentrations (Kettle) [Kg/Kg] ON="DMSO"
  common /row/ edmsrol (ilg) !< Target DMS land emissions [Kg/(m2-sec)] IN="EDML" ON="EDML"
  common /row/ edmsrow (ilg) !< Current DMS land emissions [Kg/(m2-sec)] ON="EDMS"
  common /row/ emisrow (ilg) !< Instantaneous surface emissivity aggregated over all tiles [dimensionless] ON="EMIS"
  common /row/ emisrot (ilg,im) !< Tiled surface emissivity [dimensionless] ON="EMIT"
  common /row/ envrow  (ilg) !< Sub-grid standard deviation field for GWD [m] IN="  SD" ON="  SD"
  common /row/ fdlcrow (ilg) !< Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2] ON="FDLC"
  common /row/ fdlcrot (ilg,im) !< Tiled incident clear-sky longwave downward flux at the surface [W/m2] ON="FDCT"
  common /row/ fdlrot (ilg,im) !< Tiled incident all-sky longwave downward flux at the surface [W/m2] ON="FDLT"
  common /row/ fdlrow  (ilg) !< Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] ON=" FDL"
  common /row/ flamrol (ilg) !< Instantaneous absorbed all-sky thermal flux in moon layer [W/m2] ON="FLML"
  common /row/ flamrow (ilg) !< Average absorbed all-sky thermal flux in moon layer [W/m2] ON="FLAM"
  common /row/ flanrow (ilg) !< Average absorption of non-LTE thermal radiation in the atmosphere [W/m2] ON="FLAN"
  common /row/ flanrol (ilg) !< Instantaneous absorption of non-LTE thermal radiation in the atmosphere [W/m2] ON="FLNL"
  common /row/ flgcrow (ilg) !< Net clear-sky longwave flux at the surface [W/m2] ON="FLGC"
  common /row/ flgrow  (ilg) !< Average net longwave downward flux at the surface [W/m2] ON=" FLG"
  common /row/ flgrot (ilg,im) !< Tiled instantaneous net longwave downward flux at the surface [W/m2] ON="FLGT"
  common /row/ flkrrow (ilg) !< Fraction of resolved lake in grid cell (this is zero in this model version). [dimensionless] IN="FLKR" ON="FLKR"
  common /row/ flkurow (ilg) !< Fraction of unresolved lake in grid cell. [dimensionless] IN="FLKU" ON="FLKU"
  common /row/ flndrow (ilg) !< Fraction of land in grid cell. [dimensionless] IN="FLND" ON="FLND"
  common /row/ fsamrol (ilg) !< Instantaneous absorbed all-sky solar flux in moon layer [W/m2] ON="FSML"
  common /row/ fsamrow (ilg) !< Average absorbed all-sky solar flux in moon layer [W/m2] ON="FSAM"
  common /row/ fsanrow (ilg) !< Average absorption of non-LTE solar radiation in the atmosphere [W/m2] ON="FSAN"
  common /row/ fsanrol (ilg) !< Instantaneous absorption of non-LTE solar radiation in the atmosphere [W/m2] ON="FSNL"
  common /row/ fsdcrow (ilg) !< Average direct clear-sky solar flux at the surface aggregated over all tiles [W/m2] ON=" CSD"
  common /row/ fsdrol  (ilg) !< Instantaneous direct solar flux received at the surface aggregated over all tiles [W/m2] ON="FSDL"
  common /row/ fsdrot (ilg,im) !< Tiled instantaneous direct solar flux received at the surface [W/m2] ON="FSDT"
  common /row/ fsdrow  (ilg) !< Average direct solar flux received at the surface [W/m2] ON=" FSD"
  common /row/ fsfrol  (ilg) !< Instantaneous diffuse solar flux received at the surface aggregated over all tiles [W/m2] ON="FSFL"
  common /row/ fsfrot (ilg,im) !< Tiled instantaneous diffuse solar flux received at the surface [W/m2] ON="FSFT"
  common /row/ fsgcrow (ilg) !< Net clear-sky solar flux at the surface [W/m2] ON="FSGC"
  common /row/ fsgirol(ilg) !< Average absorbed solar downward flux at the surface of the sea-ice tile [W/m2] ON="FSGI"
  common /row/ fsgorol(ilg) !< Average absorbed solar downward flux at the surface of the ocean tile [W/m2] ON="FSGO"
  common /row/ fsgrot (ilg,im) !< Tiled instantaneous absorbed solar downward flux at the surface [W/m2] ON="FSGT"
  common /row/ fsgrow  (ilg) !< Average absorbed solar downward flux at the surface [W/m2] ON=" FSG"
  common /row/ fsirol  (ilg) !< Instantaneous near-IR solar flux received at the surface aggregated over all tiles [W/m2] ON="FSIL"
  common /row/ fsirot (ilg,im) !< Tiled instantaneous near-IR solar flux received at the surface [W/m2] ON="FSIT"
  common /row/ fslorol (ilg) !< Instantaneous solar flux at TOA in the overlap region between solar and thermal [W/m2] ON="FSLR"
  common /row/ fslorow (ilg) !< Average solar flux at TOA in the overlap region between solar and thermal [W/m2] ON="FSLO"
  common /row/ fsorow  (ilg) !< Average TOA Incident Shortwave Radiation [W/m2] ON=" FSO"
  common /row/ fsrrow  (ilg) !< Average TOA Outgoing Shortwave Radiation [W/m2] ON=" FSR"
  common /row/ fsrcrow (ilg) !< Average TOA Outgoing Clear-Sky solar flux [W/m2] ON="FSRC"
  common /row/ fsscrow (ilg) !< Average incident clear-sky solar incident flux at surface [W/m2] ON="FSSC"
  common /row/ fssrow  (ilg) !< Average incident solar downward flux at the surface [W/m2] ON=" FSS"
  common /row/ fsvrol  (ilg) !< Instantaneous visible solar flux received at the surface aggregated over all tiles [W/m2] ON="FSVL"
  common /row/ fsvrow  (ilg) !< Average visible solar flux received at the surface [W/m2] ON=" FSV"
  common /row/ fsvrot (ilg,im) !< Tiled instantaneous visible solar flux received at the surface [W/m2s] ON="FSVT"
  common /row/ fsdbrol (ilg,nbs) !< Instantaneous all-sky direct solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="FSDB"
  common /row/ fsdbrot (ilg,im,nbs) !< Instantaneous tiled all-sky direct solar flux received at the surface for each tile and for each solar band [W/m2] ON="FSDX"
  common /row/ fsfbrol (ilg,nbs) !< Instantaneous all-sky diffuse solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="FSFB"
  common /row/ fsfbrot (ilg,im,nbs) !< Instantaneous tiled all-sky diffuse solar flux received at the surface for each tile and for each solar band [W/m2] ON="FSFX"
  common /row/ csdbrol (ilg,nbs) !< Instantaneous clear-sky direct solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="CSDB"
  common /row/ csdbrot (ilg,im,nbs) !< Instantaneous tiled clear-sky direct solar flux received at the surface for each tile and for each solar band [W/m2] ON="CSDX"
  common /row/ csfbrol (ilg,nbs) !< Instantaneous clear-sky diffuse solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="CSFB"
  common /row/ csfbrot (ilg,im,nbs) !< Instantaneous tiled clear-sky diffuse solar flux received at the surface for each tile and for each solar band [W/m2] ON="CSFX"
  common /row/ fssbrol (ilg,nbs) !< Instantaneous all-sky solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="FSSB"
  common /row/ fssbrot (ilg,im,nbs) !< Instantaneous tiled all-sky solar flux received at the surface for each tile and for each solar band [W/m2] ON="FSSX"
  common /row/ fsscbrol(ilg,nbs) !< Instantaneous clear-sky solar flux received at the surface aggregated over all tiles for each solar band [W/m2] ON="FSCB" 
  common /row/ fsscbrot(ilg,im,nbs) !< Instantaneous tiled clear-sky solar flux received at the surface for each tile and for each solar band [W/m2] ON="FSCX"
  common /row/ gamrow  (ilg) !< Aspect ratio of representative ellipse for GWD (0<= GAM <=1) [dimensionless] IN=" GAM" ON=" GAM"
  common /row/ gicnrow (ilg) !< Fraction of land ice (glacier) in grid cell. [dimensionless] IN="GICN" ON="GICN"
  common /row/ gtarow  (ilg) !< Diurnally-averaged ground temperature [K] ON=" GTA"
  common /row/ gtrow   (ilg) !< Instantaneous ground temperature aggregated over all tiles [K] ON=" GTO"
  common /row/ gtrot   (ilg,im) !< Tiled ground temperature [K] ON=" GTT"
  common /row/ gtrox   (ilg,im) !< Ground temperature averaged over coupling interval [K] ON=" GTX"
  common /row/ hflrow  (ilg) !< Latent heat flux from surface into bottom of atmosphere [W/m2] ON=" HFL"
  common /row/ hfsrow  (ilg) !< Sensible heat flux from surface into bottom of atmosphere [W/m2] ON=" HFS"
  common /row/ hsearol (ilg) !< Heat flux from air to ocean through overlying snow and ice (positive down)  [W/m2] ON="HSEA"
  common /row/ ofsgrol (ilg) !< Average solar heat flux absorbed at the surface over the coupling interval [W/m2] ON="OFSG"
  common /row/ olrrow  (ilg) !< Average all-sky outgoing terrestial radiation at TOA [W/m2] ON=" OLR"
  common /row/ olrcrow (ilg) !< Average clear-sky outgoing terrestial radiation at TOA [W/m2] ON="OLRC"
  common /row/ parrol  (ilg) !< Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface aggregated over all tiles [W/m2] ON=" PAR"
  common /row/ parrot (ilg,im) !< Instantaneous clear-sky solar flux in photosynthetic sub-band at the surface for each tile [W/m2] ON="PART"
  common /row/ pblhrow (ilg) !< Height of planetary boundary layer [metres] ON="PBLH"
  common /row/ pbltrow (ilg) !< Top of planetary boundary layer level index [dimensionless] ON="PBLT"
  common /row/ pchfrow (ilg) !< Higher saving frequency deep-convective precipitation rate [Kg/(m2-sec)] ON="PCHF"
  common /row/ pcpcrow (ilg) !< Deep convective precipitation rate [Kg/(m2-sec)] ON="PCPC"
  common /row/ pcprow  (ilg) !< Total precipitation rate [Kg/(m2-sec)] ON=" PCP"
  common /row/ pcpsrow (ilg) !< Shallow convection precipitation rate [Kg/(m2-sec)] ON="PCPS"
  common /row/ phisrow(ilg) !< Surface geopotential. [m2/sec2] IN="PHIS" ON="PHIS"
  common /row/ plhfrow (ilg) !< Higher saving frequency large-scale precipitation rate [Kg/(m2-sec)] ON="PLHF"
  common /row/ pmslrol (ilg) !< Mean sea-level pressure averaged over coupling cycle [hPa] ON="PSLL"
  common /row/ psarow  (ilg) !< Surface pressure [hPa] ON=" PSA"
  common /row/ pshfrow (ilg) !< Higher saving frequency shallow-convective precipitation rate [Kg/(m2-sec)] ON="PSHF"
  common /row/ psirow  (ilg) !< Angle that minor axis is rotated from x axis, ie due east) (-PI/2<= PSIM_EAST <= PI/2) [dimensionless] IN=" PSI" ON=" PSI"
  common /row/ pwatrom (ilg) !< Monthly-averaged PWAT [Kg/m2] ON=" PWM"
  common /row/ pwatrow (ilg) !< Atmosphere precipitable water [Kg/m2] ON="PWAT"
  common /row/ qfsrow  (ilg) !< Averaged moisture flux (positive upwards) [Kg/(m2-sec)] ON=" QFS"
  common /row/ qfslrol (ilg) !< Averaged moisture flux over land (positive upwards) over coupling interval [Kg/(m2-sec)] ON="QFSL"
  common /row/ qfsorol (ilg) !< Averaged moisture flux over open ocean (positive upwards) over coupling interval [Kg/(m2-sec)] ON="QFSO"
  common /row/ qfxrow  (ilg) !< Instantaneous surface flux (positive downward) [(Kg/Kg)  (m/sec)] ON=" QFX"
  common /row/ qtpfrom (ilg) !< Monthly-saved vertically-integrated QTPF [Kg/(m2-sec)] ON=" QFM"
  common /row/ qtphrom (ilg) !< Monthly-saved vertically-integrated QTPH [Kg/(m2-sec)] ON=" QHM"
  common /row/ qtptrom (ilg) !< Monthly-averaged vertically-integrated QTPT [Kg/(m2-sec)] ON=" QTM"
  common /row/ rainsrol(ilg) !< Rainfall rate averaged over coupling cycle [Kg/m2-sec)] ON="RAIL"
  common /row/ sicnrow (ilg) !< Sea-ice concentration (current month) [dimensionless] IN="SICN" ON="SICN"
  common /row/ sicrow  (ilg) !< Sea-ice mass (current month) [Kg/m2] IN=" SIC" ON=" SIC"
  common /row/ sigxrow (ilg) !< RMS slope along principle axis for GWD [dimensionless] IN="SIGX" ON="SIGX"
  common /row/ slimrol (ilg) !< Derivative of thermal+latent heat+sensible heat fluxes at the sea-ice surface with respect to temperature [W m-2 K-1] ON="SLIM"     
  common /row/ slimrlw (ilg) !< Derivative of thermal (longwave) flux at the sea-ice surface with respect to temperature [W m-2 K-1] ON="SPLW"     
  common /row/ slimrsh (ilg) !< Derivative of sensible heat flux at the sea-ice surface with respect to temperature [W m-2 K-1] ON="SPSH"     
  common /row/ slimrlh (ilg) !< Derivative of latent heat flux at the sea-ice surface with respect to temperature [W m-2 K-1] ON="SPLH"  											     
  common /row/ snorow  (ilg) !< Instantaneous snow mass (water equivalent) aggregated over all tiles [Kg/m2] IN=" SNO" ON=" SNO"
  common /row/ snorot  (ilg,im) !< Snow mass (water equivalent) for each tile [Kg/m2] ON="SNOT"
  common /row/ snowsrol (ilg) !< Snowfall rate (snow-water equivilent)averaged over coupling cycle [Kg/m2-sec)] ON="SNOL"
  common /row/ sqrow   (ilg) !< Average screen-level (2m) specific humidity [Kg/Kg] ON="  SQ"
  common /row/ srhrow  (ilg) !< Average screen-level relative humidity [dimensionless] ON=" SRH"
  common /row/ srhnrow (ilg) !< Daily minimum screen-level relative humidity [dimensionless] ON="SRHN"
  common /row/ srhxrow (ilg) !< Daily maximum screen-level relative humidity [dimensionless] ON="SRHX"
  common /row/ stmnrow (ilg) !< Daily minimum screen-level (2m) temperaure [K] ON="STMN"
  common /row/ stmxrow (ilg) !< Daily maximum screen-level (2m) temperature [K] ON="STMX"
  common /row/ strow   (ilg) !< Average screen level (2m) temperature [K] ON="  ST"
  common /row/ surow   (ilg) !< Average anemometer-level (10m) zonal wind [m/sec] ON="  SU"
  common /row/ svrow   (ilg) !< Average anemometer-level (10m) meridional wind [m/sec] ON="  SV"
  common /row/ swarow  (ilg) !< Average anemometer-level (10m) wind amplitude [m/sec] ON=" SWA"
  common /row/ swarol  (ilg) !< Average anemometer-level (10m) wind amplitude over coupling interval [m/sec] ON="SWAL"
  common /row/ swxrow  (ilg) !< Daily maximum anemometer-level (10m) wind amplitude. [m/sec] ON=" SWX"
  common /row/ swxurow (ilg) !< U-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ON="SWXU"
  common /row/ swxvrow (ilg) !< V-wind component of daily maximum anemometer-level (10m) wind amplitude. [m/sec] ON="SWXV"
  common /row/ tcvrow  (ilg) !< Top of convection level index [dimensionless] ON=" TCV"
  common /row/ tfxrow  (ilg) !< Instantaneous temperature surface flux (positive down) [K(m/sec)] ON=" TFX"
  common /row/ ufsrow  (ilg) !< Zonal surface wind stress [N/m2] ON=" UFS"
  common /row/ ufsrol  (ilg) !< Zonal surface wind stress (no GWD) averaged over coupling cycle  [N/m2] ON="UFSL"
  common /row/ ufsirol(ilg) !< Zonal surface wind stress (no GWD) over seaice tile averaged over coupling cycle[N/m2] ON="UFSI"
  common /row/ ufsorol(ilg) !< Zonal surface wind stress (no GWD) over open ocean tile averaged over coupling cycle [N/m2] ON="UFSO"
  common /row/ vfsrow  (ilg) !< Meridional surface wind stress [N/m2] ON=" VFS"
  common /row/ vfsrol  (ilg) !< Meridional surface wind stress (no GWD) averaged over coupling cycle [N/m2] ON="VFSL"
  common /row/ vfsirol(ilg) !< Meridional surface wind stress (no GWD) over sea-ice tile averaged over coupling cycle [N/m2] ON="VFSI"
  common /row/ vfsorol(ilg) !< Meridional surface wind stress (no GWD) over open ocean tile averaged over coupling cycle [N/m2] ON="VFSO"
  common /row/ rkmrow (ilg,ilev) !< Momentum eddy diffusivities [m2/sec] ON=" RKM"
  common /row/ rkhrow (ilg,ilev) !< Temperature eddy diffusivities [m2/sec] ON=" RKH"
  common /row/ rkqrow (ilg,ilev) !< Water vapour eddy diffusivities [m2/sec] ON=" RKQ"
  !
  ! * TKE ADDITIONAL FIELDS.
  !
  real :: tkemrow, xlmrow, svarrow, xlmrot
  common /row/ tkemrow(ilg,ilev) !< Turbulent kinetic energy per unit mass [m^2/s^2] ON="TKEM"
  common /row/ xlmrow (ilg,ilev) !< Mixing length aggregated over all tiles [m] ON=" XLM"
  common /row/ svarrow(ilg,ilev) !< Standard deviation  of the Mellors supersaturation (defined in statcld5) [Kg/Kg] ON="SVAR"
  common /row/ xlmrot (ilg,im,ileV) !< Mixing length for each tile [m] ON="XLMT"

  common /row/ swrol(ilg) !< Instantaneous wind speed [m/sec] ON=" SWI"
  common /row/ srhrol(ilg) !< Instantaneous near-surface Relative Humidity [dimensionless] ON="SRHI"
  common /row/ pcprol(ilg) !< Instantaneous total precipitation rate [Kg/(m2-sec)] ON="PCPI"
  common /row/ pcpnrol(ilg) !< Instantaneous snowfall rate (water equivalent) [Kg/(m2-sec)] ON="PCNI"
  common /row/ pcpcrol(ilg) !< Instantaneous convective precipitation rate [Kg/(m2-sec)] ON="PCCI"
  common /row/ qfsirol(ilg) !< Instantaneous evaporation including Sublimation and Transpiration [Kg/(m2-sec)] ON="QFSI"
  common /row/ qfnrol(ilg) !< Instantaneous surface Snow and Ice Sublimation Flux [Kg/(m2-sec)] ON="QFNI"
  common /row/ qfvfrol(ilg) !< Instantaneous sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ON="QFVI"
  common /row/ ufsinstrol(ilg) !< Instantaneous surface Downward Eastward Wind Stress [N/m2] ON="UFII"
  common /row/ vfsinstrol(ilg) !< Instantaneous surface Downward Northward Wind Stress [N/m2] ON="VFII"
  common /row/ hflirol(ilg) !< Instantaneous surface Upward Latent Heat Flux [W/m2] ON="HFLI"
  common /row/ hfsirol(ilg) !< Instantaneous surface Upward Sensible Heat Flux [W/m2] ON="HFSI"
  common /row/ fdlrol(ilg) !< Instantaneous downward longwave radiation received at the surface [W/m2] ON="FDLL"
  common /row/ flgrol(ilg) !< Instantaneous net Longwave Radiation (subtract from FDL to get upward flux) [W/m2] ON="FLGI"
  common /row/ fssrol(ilg) !< Instantaneous surface Downwelling Shortwave Radiation [W/m2] ON="FSSI"
  common /row/ fsgrol(ilg) !< Instantaneous solar flux absorbed at the surface [W/m2] ON="FSIG"
  common /row/ fsscrol(ilg) !< Instantaneous surface Downwelling Clear-Sky Shortwave Radiation [W/m2] ON="FSCI"
  common /row/ fsgcrol(ilg) !< Instantaneous surface Upwelling Clear-Sky Shortwave Radiation (subtract from FSSC to get upward flux) [W/m2] ON="FGCI"
  common /row/ fdlcrol (ilg) !< Instantaneous surface Downwelling Clear-Sky Longwave Radiation [W/m2] ON="FLCI"
  common /row/ fsorol  (ilg) !< Instantaneous TOA Incident Shortwave Radiation [W/m2] ON="FSOI"
  common /row/ fsrrol  (ilg) !< Instantaneous Top-of-Atmosphere Outgoing Shortwave Radiation [W/m2] ON="FSRI"
  common /row/ olrrol  (ilg) !< Instantaneous TOA Outgoing Longwave Radiation [W/m2] ON="OLRI"
  common /row/ olrcrol (ilg) !< Instantaneous TOA Outgoing Clear-Sky Longwave Radiation [W/m2] ON="OLCI"
  common /row/ fsrcrol (ilg) !< Instantaneous TOA Outgoing Clear-Sky Shortwave Radiation [W/m2] ON="FRCI"
  common /row/ pwatirol(ilg) !< Instantaneous water Vapor Path [Kg/m2] ON="PWTI"
  common /row/ cldtrol (ilg) !< Instantaneous total cloud fraction [dimensionless] ON="CLDL"
  common /row/ clwtrol (ilg) !< Instantaneous condensed Water Path (liquid) [Kg/m2] ON="CLWI"
  common /row/ cictrol(ilg) !< Instantaneous condensed Water Path (ice) [Kg/m2] ON="CICI"
  common /row/ baltrol(ilg) !< Instantaneous net Downward Radiative Flux at Top of Model [W/m2] ON="BLTI"
  common /row/ pmslirol(ilg) !< Instantaneous sea Level Pressure [hPa] ON="PSMI"
  common /row/ cdcbrol(ilg) !< Instantaneous fraction of Time Convection Occurs in Cell [dimensionless] ON="CDCI"
  common /row/ cscbrol(ilg) !< Instantaneous fraction of Time Shallow Convection Occurs [dimensionless] ON="CSCI"
  common /row/ gtrol(ilg) !< Ground temperature (next mid-month value) [K] ON=" GTL"

  common /row/ tcdrol(ilg) !< Instantaneous pressure at top of convection [Pa] ON="TCDI"
  common /row/ bcdrol(ilg) !< Instantaneous pressure at bottom of convection [Pa] ON="BCDI"
  common /row/ psrol(ilg) !< Instantaneous surface pressure [hPa] ON=" PSL"

  common /row/ strol  (ilg) !< Instantaneous screen level (2m) temperature [K] ON=" STL"
  common /row/ surol  (ilg) !< Instantaneous anemometer-level (10m) zonal wind [m/sec] ON=" SUL"
  common /row/ svrol  (ilg) !< Instantaneous anemometer-level (10m) meridional wind [m/sec] ON=" SVL"

  ! INSTANTANEOUS 3D FIELDS
  common /row/ dmcrol(ilg,ilev) !< Instantaneous net convective mass flux (up-down) [Kg/(m2-sec] ON="DMCI"
  common /row/ tarol(ilg,ilev) !< Instantaneous temperature (from physics) [K] ON=" TAI"
  common /row/ uarol(ilg,ilev) !< Instantaneous eastward wind (from physics) [m/sec] ON=" UAI"
  common /row/ varol(ilg,ilev) !< Instantaneous northward wind (from physics) [m/sec] ON=" VAI"
  common /row/ qarol(ilg,ilev) !< Instantaneous specific humidity (from physics) [Kg/Kg] ON=" QAI"
  common /row/ rhrol(ilg,ilev) !< Instantaneous relative humidity (from physics) [dimensionless] ON=" RHI"
  common /row/ zgrol(ilg,ilev) !< Instantaneous geopotential height (from physics) [m] ON=" ZGI"
  common /row/ rkhrol(ilg,ilev) !< Instantaneous eddy diffusivity coefficient for temperature [m2/sec] ON="RKHI"
  common /row/ rkmrol(ilg,ilev) !< Instantaneous eddy diffusivity coefficient for momentum [m2/sec] ON="RKMI"
  common /row/ rkqrol(ilg,ilev) !< Instantaneous eddy diffusivity coefficient for water vapour [m2/sec] ON="RKQI"
  common /row/ ttlcrol(ilg,ilev) !< Instantaneous clear-sky thermal heating rate [K/sec] ON="TLCI"
  common /row/ ttscrol(ilg,ilev) !< Instantaneous clear-sky solar heating rate [K/sec] ON="TSCI"

  common /row/ ttprol(ilg,ilev)  !< Instantaneous total temperature tendency from model physics [K/sec] ON=" TTI"
  common /row/ ttpprol(ilg,ilev) !< Instantaneous temperature tendency from cloud microphysics [K/sec] ON="TTPI"
  common /row/ ttpvrol(ilg,ilev) !< Instantaneous temperature tendency from vertical diffusion [K/sec] ON="TTVI"
  common /row/ ttplrol(ilg,ilev) !< Instantaneous temperature tendency from thermal heating [K/sec] ON="TTLI"
  common /row/ ttpsrol(ilg,ilev) !< Instantaneous temperature tendency from solar heating [K/sec] ON="TTSI"
  common /row/ ttpcrol(ilg,ilev) !< Instantaneous temperature tendency from deep convection [K/sec] ON="TTCI"
  common /row/ ttpmrol(ilg,ilev) !< Instantaneous temperature tendency from shallow convection [K/sec] ON="TTMI"

  common /row/ qtpcrol(ilg,ilev) !< Instantaneous specific humidity tendency from deep convection [(Kg/Kg)/sec] ON="QTCI"
  common /row/ qtpmrol(ilg,ilev) !< Instantaneous specific humidity tendency from shallow convection [(Kg/Kg)/sec] ON="QTMI"
  common /row/ qtpprol(ilg,ilev) !< Instantaneous specific humidity tendency from cloud microphysics [{Kg/Kg)/sec] ON="QTPI"
  common /row/ qtpvrol(ilg,ilev) !< Instantaneous specific humidity tendency from vertical diffusion [(Kg/Kg)/sec] ON="QTVI"
  common /row/ qtprol(ilg,ilev)  !< Instantaneous total specific humidity tendency from model physics [(Kg/Kg)/sec] ON=" QTI"

  !
  !     * 3-HOUR SAVE FIELDS.
  !
  common /row/ cldt3hrow(ilg) !< Average total cloud fraction [dimensionless] ON="3H01"
  common /row/ hfl3hrow (ilg) !< Latent heat flux from surface into bottom of atmosphere [W/m2] ON="3H02"
  common /row/ hfs3hrow (ilg) !< Sensible heat flux from surface into bottom of atmosphere [W/m2] ON="3H03"
  common /row/ rof3hrol (ilg) !< Total (surface outflow and bottom drainage) runoff [Kg/(m2-sec)] ON="3H04"
  common /row/ wgl3hrow (ilg) !< Soil layer liquid water content [Kg/m2] ON="3H05"
  common /row/ wgf3hrow (ilg) !< Soil layer frozen water content [Kg/m2] ON="3H06"
  common /row/ pcp3hrow (ilg) !< Total precipitation rate [Kg/(m2-sec)] ON="3H07"
  common /row/ pcpc3hrow(ilg) !< Deep convective precipitation rate [Kg/(m2-sec)] ON="3H08"
  common /row/ pcpl3hrow(ilg) !< Large-scale convective precipitation rate [Kg/(m2-sec)] ON="3H09"
  common /row/ pcps3hrow(ilg) !< Shallow convective precipitation rate [Kg/(m2-sec)] ON="3H10"
  common /row/ pcpn3hrow(ilg) !< Snowfall rate (water equivalent) [Kg/(m2-sec)] ON="3H11"
  common /row/ fdl3hrow (ilg) !< Incident all-sky longwave downward flux at the surface aggregated over tiles [W/m2] [W/m2] ON="3H12"
  common /row/ fdlc3hrow(ilg) !< Incident clear-sky longwave downward flux at the surface aggregated over tiles [W/m2] ON="3H13"
  common /row/ flg3hrow (ilg) !< Average net longwave downward flux at the surface [W/m2] ON="3H14"
  common /row/ fss3hrow (ilg) !< Average incident solar downward flux at the surface [W/m2] ON="3H15"
  common /row/ fssc3hrow(ilg) !< Average incident clear-sky solar incident flux at surface [W/m2] ON="3H16"
  common /row/ fsd3hrow (ilg) !< Average direct solar flux received at the surface [W/m2] ON="3H17"
  common /row/ fsg3hrow (ilg) !< Average absorbed solar downward flux at the surface [W/m2] ON="3H18"
  common /row/ fsgc3hrow(ilg) !< Net clear-sky solar flux at the surface [W/m2] ON="3H19"
  common /row/ sq3hrow  (ilg) !< Average screen-level (2m) specific humidity [Kg/Kg] ON="3H20"
  common /row/ st3hrow  (ilg) !< Average screen level (2m) temperature [K] ON="3H21"
  common /row/ su3hrow  (ilg) !< Average anemometer-level (10m) zonal wind [m/sec] ON="3H22"
  common /row/ sv3hrow  (ilg) !< Average anemometer-level (10m) meridional wind [m/sec] ON="3H23"
  common /row/ olr3hrow (ilg) !< All-sky outgoing thermal radiative flux at TOA [W/m2] ON="3H24"
  common /row/ fsr3hrow (ilg) !< All-sky outgoing solar radiative flux at TOA [W/m2] ON="3H25"
  common /row/ olrc3hrow(ilg) !< Clear-sky outgoing thermal radiative flux at TOA [W/m2] ON="3H26"
  common /row/ fsrc3hrow(ilg) !< Clear-sky outgoing solar radiative flux at TOA [W/m2] ON="3H27"
  common /row/ fso3hrow (ilg) !< Incident solar radiative flux at TOA [W/m2] ON="3H28"
  common /row/ pwat3hrow(ilg) !< Precipitable water [Kg/m2] ON="3H29"
  common /row/ clwt3hrow(ilg) !< Vertically integrated non-precipitating liquid water [Kg/m2] ON="3H30"
  common /row/ cict3hrow(ilg) !< Vertically integrated non-precipitating ice water [Kg/m2] ON="3H31"
  common /row/ pmsl3hrow(ilg) !< Sea-level pressure [Pa] ON="3H32"
  !
  !     * OTHERS.
  !
  common /row/ iseedrow(ilg,4) !< Random Number Generator Seed for McICA cloud parameterization [dimensionless] ON="ISED"
  !
  !     * LAKES.
  !
  common /row/ blakrow(ilg) !< Mean light extinction coefficient of unresolved lakes in grid cell [m-1] IN="BLAK" ON="BLAK"
  common /row/ hlakrow(ilg) !< Average depth of unresolved lakes in grid cell [m] IN="LDEP" ON="HLAK"
  common /row/ ldmxrow(ilg) !< Average unresolved lake mixed-layer depth in grid cell [m] ON="LDMX"
  common /row/ llakrow(ilg) !< Average horizontal length scale of unresolved lakes in grid cell [m] IN="LLAK" ON="LLAK"
  common /row/ lrimrow(ilg) !< Average resolved lake-ice mass in grid cell [Kg/m2] IN="LRIM" ON="LRIM"
  common /row/ lrinrow(ilg) !< Average resolved lake-ice fraction in grid cell [dimensionless] IN="LRIN" ON="LRIN"
  common /row/ luimrow(ilg) !< Average unresolved lake-ice mass in grid cell [Kg/m2] IN="LUIM" ON="LUIM"
  common /row/ luinrow(ilg) !< Average unresolved lake-ice fraction in grid cell [dimensionless] IN="LUIN" ON="LUIN"
  common /row/ lzicrow(ilg) !< Average unresolved lake-ice depth in grid cell [m] ON="LZIC"
#if defined (cslm)
  common /row/ delurow(ilg) !< Current jump across bottom of mixed layer of unresolved lakes in grid cell[m/sec] ON="DELU"
  common /row/ dtmprow(ilg) !< Temperature jump across bottom of mixed layer of unresolved lakes in grid cell [K] ON="DTMP"
  common /row/ expwrow(ilg) !< Volume expansivity of water of unresolved lakes in grid cell[K-1] ON="EXPW"
  common /row/ gredrow(ilg) !< Reduced gravity across bottom of mixed layer of unresolved lakes in grid cell [m/(sec2)] ON="GRED"
  common /row/ nlklrow(ilg) !< Number of vertical levels of unresolved lakes in grid cell [dimensionless] ON="NLAK"
  common /row/ rhomrow(ilg) !< Mean density of mixed layer of unresolved lakes in grid cell [Kg/m3] ON="RHOM"
  common /row/ t0lkrow(ilg) !< Average unresolved lake surface temperature in grid cell [K] ON="T0LK"
  common /row/ tkelrow(ilg) !< Mean mixed layer TKE per unit mass of unresolved lakes in grid cell [m2/sec2] ON="TKEL"
  common /row/ tlakrow(ilg,nlklm) !< Temperature profile of unresolved lake tile [K] ON="TLAK"

  common /row/ flglrow(ilg) !< Average net downward thermal flux over unresolved lakes in grid cell [W/m2] ON="FLGL"
  common /row/ fnlrow (ilg) !< Average snow fraction over unrsolved lakes in grid cell [dimensionless] ON=" FNL"
  common /row/ fsglrow(ilg) !< Average net downward solar flux over unresolved lakes in grid cell [W/m2] ON="FSGL"
  common /row/ hfclrow(ilg) !< Average Heat transfer through surface of unrsolved lakes in grid cell [W/m2] ON="HFCL"
  common /row/ hfllrow(ilg) !< Average net upward latent heat flux over unresolved lakes in grid cell [W/m2] ON="HFLL"
  common /row/ hfslrow(ilg) !< Average net upward sensible heat flux over unresolved lakes in grid cell [W/m2] ON="HFSL"
  common /row/ hmflrow(ilg) !< Average energy used in melting/ freezing of ice/water in unresolved lakes [W/m2] ON="HMFL"
  common /row/ pilrow (ilg) !< Average total water input (regardless of source) reaching surface of unresolved lakes [Kg/(m2-sec)] ON=" PIL"
  common /row/ qflrow (ilg) !< Average evaporation rate from surface of unresolved lakes in grid cell [Kg/(m2-sec)] ON=" QFL"
#endif
#if defined (flake)
  common /row/ lshprow (ilg) !< Shape factor (thermocline) [dimensionless] ON="LSHP"
  common /row/ ltavrow (ilg) !< Mean temperature of the water column [K] ON="LTAV"
  common /row/ lticrow (ilg) !< Temperature at the snow-ice or air-ice interface [K] ON="LTIC"
  common /row/ ltmxrow (ilg) !< Mixed-layer temperature [K] ON="LTMX"
  common /row/ ltsnrow (ilg) !< Temperature at the air-snow interface [K] ON="LTSN"
  common /row/ ltwbrow (ilg) !< Temperature at the water-bottom sediment interface [K] ON="LTWB"
  common /row/ lzsnrow (ilg) !< Snow thickness [m] ON="LZSN"
#endif
  !
  !     * EMISSIONS.
  !
  common /row/ eostrow (ilg) !< Climatological secondary organic aerosol emissions [kg/(m2-sec)] ON="EOST"
  common /row/ eostrol (ilg) !< Climatological secondary organic aerosol emissions [kg/(m2-sec)] IN="OSTL" ON="OSTL"

  common /row/ escvrow (ilg) !< Sulfur dioxide continuous volcanic emissions [Kg/(m2-sec)] IN="ESCV" ON="ESCV"
  common /row/ ehcvrow (ilg) !< Maximum emission height for continuous volcanic emissions [m] IN="EHCV" ON="EHCV"
  common /row/ esevrow (ilg) !< Sulfur dioxide eruptive volcanic emissions [Kg/(m2-sec)] IN="ESEV" ON="ESEV"
  common /row/ ehevrow (ilg) !< Volcano summit elevation [m] IN="EHEV" ON="EHEV"

#if defined transient_aerosol_emissions
  common /row/ fbbcrow (ilg,levwf) !< Fraction of wildfire emissions by level [dimensionless] ON="EWAL"
  common /row/ fbbcrol (ilg,levwf) !< Fraction of wildfire emissions by level [dimensionless] IN="FBBC" ON="FWAL"
  common /row/ fairrow (ilg,levair) !< Fraction of aviation emissions by level [dimensionless] ON="EAIR"
  common /row/ fairrol (ilg,levair) !< Fraction of aviation emissions by level [dimensionless] IN="FAIR" ON="FAIR"
#if defined emists
  common /row/ sairrow(ilg) !< Aviation sulfur emissions [kg-S/(m2-sec)] ON="SAIR"
  common /row/ ssfcrow(ilg) !< Anthropogenic surface sulfur emissions [kg-S/(m2-sec)] ON="SSFC"
  common /row/ sbiorow(ilg) !< Biomass burning surface sulfur emissions [kg-S/(m2-sec)] ON="SBIO"
  common /row/ sshirow(ilg) !< Shipping surface sulfur emissions [kg-S/(m2-sec)] ON="SSHI"
  common /row/ sstkrow(ilg) !< Stack sulfur emissions [kg-S/(m2-sec)] ON="SSTK"
  common /row/ sfirrow(ilg) !< Wildfire plume sulfur emissions [kg-S/(m2-sec)] ON="SFIR"
  common /row/ sairrol(ilg) !< Aviation sulfur emissions [kg-S/(m2-sec)] IN="SAIP" ON="SAIP"
  common /row/ ssfcrol(ilg) !< Anthropogenic surface sulfur emissions [kg-S/(m2-sec)] IN="SSFP" ON="SSFP"
  common /row/ sbiorol(ilg) !< Biomass burning surface sulfur emissions [kg-S/(m2-sec)] IN="SBIP" ON="SBIP"
  common /row/ sshirol(ilg) !< Shipping surface sulfur emissions [kg-S/(m2-sec)] IN="SSHL" ON="SSHL"
  common /row/ sstkrol(ilg) !< Stack sulfur emissions [kg-S/(m2-sec)] IN="SSTP" ON="SSTP"
  common /row/ sfirrol(ilg) !< Wildfire plume sulfur emissions [kg-S/(m2-sec)] IN="SFIP" ON="SFIP"
  common /row/ oairrow(ilg) !< Aviation organic carbon emissions [kg-C/(m2-sec)] ON="OAIR"
  common /row/ osfcrow(ilg) !< Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)] ON="OSFC"
  common /row/ obiorow(ilg) !< Biomass burning surface organic carbon emissions [kg-C/(m2-sec)] ON="OBIO"
  common /row/ oshirow(ilg) !< Shipping surface organic carbon emissions [kg-C/(m2-sec)] ON="OSHI"
  common /row/ ostkrow(ilg) !< Stack organic carbon emissions [kg-C/(m2-sec)] ON="OSTK"
  common /row/ ofirrow(ilg) !< Wildfire plume organic carbon emissions [kg-C/(m2-sec)] ON="OFIR"
  common /row/ oairrol(ilg) !< Aviation organic carbon emissions [kg-C/(m2-sec)] IN="OAIP" ON="OAIP"
  common /row/ osfcrol(ilg) !< Anthropogenic surface organic carbon emissions [kg-C/(m2-sec)] IN="OSFP" ON="OSFP"
  common /row/ obiorol(ilg) !< Biomass burning surface organic carbon emissions [kg-C/(m2-sec)] IN="OBIP" ON="OBIP"
  common /row/ oshirol(ilg) !< Shipping surface organic carbon emissions [kg-C/(m2-sec)] IN="OSHP" ON="OSHP"
  common /row/ ostkrol(ilg) !< Stack organic carbon emissions [kg-C/(m2-sec)] IN="OSTP" ON="OSTP"
  common /row/ ofirrol(ilg) !< Wildfire plume organic carbon emissions [kg-C/(m2-sec)] IN="OFIP" ON="OFIP"
  common /row/ bairrow(ilg) !< Aviation black carbon emissions [kg-C/(m2-sec)] ON="BAIR"
  common /row/ bsfcrow(ilg) !< Anthropogenic surface black carbon emissions [kg-C/(m2-sec)] ON="BSFC"
  common /row/ bbiorow(ilg) !< Biomass burning surface black carbon emissions [kg-C/(m2-sec)] ON="BBIO"
  common /row/ bshirow(ilg) !< Shipping surface black carbon emissions [kg-C/(m2-sec)] ON="BSHI"
  common /row/ bstkrow(ilg) !< Stack black carbon emissions [kg-C/(m2-sec)] ON="BSTK"
  common /row/ bfirrow(ilg) !< Wildfire plume black carbon emissions [kg-C/(m2-sec)] ON="BFIR"
  common /row/ bairrol(ilg) !< Aviation black carbon emissions [kg-C/(m2-sec)] IN="BAIP" ON="BAIP"
  common /row/ bsfcrol(ilg) !< Anthropogenic surface black carbon emissions [kg-C/(m2-sec)] IN="BSFP" ON="BSFP"
  common /row/ bbiorol(ilg) !< Biomass burning surface black carbon emissions [kg-C/(m2-sec)] IN="BBIP" ON="BBIP"
  common /row/ bshirol(ilg) !< Shipping surface black carbon emissions [kg-C/(m2-sec)] IN="BSHP" ON="BSHP"
  common /row/ bstkrol(ilg) !< Stack black carbon emissions [kg-C/(m2-sec)] IN="BSTP" ON="BSTP"
  common /row/ bfirrol(ilg) !< Wildfire plume black carbon emissions [kg-C/(m2-sec)] IN="BFIP" ON="BFIP"
#endif
#endif
#if (defined(pla) && defined(pfrc))
  common /row/ amldfrow(ilg,ilev) !< Description [units] ON="AMLK"
  common /row/ amldfrol(ilg,ilev) !< Description [units] ON="AMLL"
  common /row/ reamfrow(ilg,ilev) !< Description [units] ON="RAMK"
  common /row/ reamfrol(ilg,ilev) !< Description [units] ON="RAML"
  common /row/ veamfrow(ilg,ilev) !< Description [units] ON="VAMK"
  common /row/ veamfrol(ilg,ilev) !< Description [units] ON="VAML"
  common /row/ fr1frow(ilg,ilev) !< Description [units] ON="FR1K"
  common /row/ fr1frol(ilg,ilev) !< Description [units] ON="FR1L"
  common /row/ fr2frow(ilg,ilev) !< Description [units] ON="FR2K"
  common /row/ fr2frol(ilg,ilev) !< Description [units] ON="FR2L"
  common /row/ ssldfrow(ilg,ilev) !< Description [units] ON="SSLK"
  common /row/ ssldfrol(ilg,ilev) !< Description [units] ON="SSLL"
  common /row/ ressfrow(ilg,ilev) !< Description [units] ON="RSSK"
  common /row/ ressfrol(ilg,ilev) !< Description [units] ON="RSSL"
  common /row/ vessfrow(ilg,ilev) !< Description [units] ON="VSSK"
  common /row/ vessfrol(ilg,ilev) !< Description [units] ON="VSSL"
  common /row/ dsldfrow(ilg,ilev) !< Description [units] ON="DSLK"
  common /row/ dsldfrol(ilg,ilev) !< Description [units] ON="DSSL"
  common /row/ redsfrow(ilg,ilev) !< Description [units] ON="RDSK"
  common /row/ redsfrol(ilg,ilev) !< Description [units] ON="RDSL"
  common /row/ vedsfrow(ilg,ilev) !< Description [units] ON="VDSK"
  common /row/ vedsfrol(ilg,ilev) !< Description [units] ON="VDSL"
  common /row/ bcldfrow(ilg,ilev) !< Description [units] ON="BCLK"
  common /row/ bcldfrol(ilg,ilev) !< Description [units] ON="BCLL"
  common /row/ rebcfrow(ilg,ilev) !< Description [units] ON="RBCK"
  common /row/ rebcfrol(ilg,ilev) !< Description [units] ON="RBCL"
  common /row/ vebcfrow(ilg,ilev) !< Description [units] ON="VBCK"
  common /row/ vebcfrol(ilg,ilev) !< Description [units] ON="VBCL"
  common /row/ ocldfrow(ilg,ilev) !< Description [units] ON="OCLK"
  common /row/ ocldfrol(ilg,ilev) !< Description [units] ON="OCLL"
  common /row/ reocfrow(ilg,ilev) !< Description [units] ON="ROCK"
  common /row/ reocfrol(ilg,ilev) !< Description [units] ON="ROCL"
  common /row/ veocfrow(ilg,ilev) !< Description [units] ON="VOCK"
  common /row/ veocfrol(ilg,ilev) !< Description [units] ON="VOCL"
  common /row/ zcdnfrow(ilg,ilev) !< Description [units] ON="CDNK"
  common /row/ zcdnfrol(ilg,ilev) !< Description [units] ON="CDNL"
  common /row/ bcicfrow(ilg,ilev) !< Description [units] ON="BCIK"
  common /row/ bcicfrol(ilg,ilev) !< Description [units] ON="BCIL"
  common /row/ bcdpfrow(ilg) !< Description [units] ON="BCDK"
  common /row/ bcdpfrol(ilg) !< Description [units] ON="BCDL"
#endif
  !
  !     * GENERAL TRACER ARRAYS.
  !
  common /row/ xfsrow  (ilg,ntrac) !< Average surface flux injection of tracer. [Kg/(m2-sec)] ON="XFxx"
  common /row/ xsfxrol (ilg,ntrac) !< Specified mid-monthly surface flux injection of any generalized tracer [Kg/(m2-sec)] IN="XMxx" ON="XMxx"
  common /row/ xsfxrow (ilg,ntrac) !< Instantaneous surface flux injection of tracer [Kg/(m2-sec)] ON="XSxx"
  common /row/ xsrfrol (ilg,ntrac) !< Average lowest layer tracer amount over coupling interval [Kg/Kg] ON="XLxx"
  common /row/ xsrfrow (ilg,ntrac) !< Average lowest layer tracer amount over save interval [Kg/m3] ON="XKxx"
  common /row/ xtpfrom (ilg,ntrac) !< Monthly-average vertically-integrated tracer hole-filling tendency [Kg/(m2-sec)] ON="VFxx"
  common /row/ xtphrom (ilg,ntrac) !< Monthly-average vertically-integrated tracer conservation correction tendency [Kg/(m2-sec)] ON="VHxx"
  common /row/ xtptrom (ilg,ntrac) !< Monthly-average vertically-integrated absolute value of hybrid tracer tendency [Kg/(m2-sec) ON="VTxx"
  common /row/ xtviros (ilg,ntrac) !< Sampled vertically-integrated tracer amount [Kg/m2] ON="VSxx"
  common /row/ xtvirow (ilg,ntrac) !< Average vertically-integrated tracer amount over save period [Kg/m2] ON="VIxx"
  common /row/ xtvirom (ilg,ntrac) !< Monthly-average vertically-integrated tracer amount [Kg/m2] ON="VMxx"
  common /row/ xwf0rol (ilg,ilev,ntrac) !< Absolute value of tracer physics tendencies at time T0 [(Kg/Kg)/sec] ON="W0xx"
  common /row/ xwfmrol (ilg,ilev,ntrac) !< Absolute value of tracer physics tendencies at time T-1 [(Kg/Kg)/sec] ON="WMxx"
  !
  !     * LAND SURFACE SCHEME ARRAYS.
  !
  common /row/ alicrot(ilg,ntld,ican+1) !< Tiled (land only) weighted near-infrared albedo of CLASS canopy type [fraction] IN="ALIC"ON="ALIC"
  common /row/ alvcrot(ilg,ntld,ican+1) !< Tiled (land only) weighted visible albedo of CLASS canopy type) [fraction] IN="ALVC" ON="ALVC"
  common /row/ clayrot(ilg,ntld,ignd) !< Tiled (land only) amount of clay in soil layer for CLASS [%] IN="CLAY" ON="CLAY"
  common /row/ cmasrot(ilg,ntld,ican) !< Tiled (land only) canopy mass of CLASS canopy type [Kg/m2] IN="CMAS" ON="CMAS"
  common /row/ dzgrow (ilg,ignd) !< Invariant depth of soil layer aggregated over all land tiles [m] ON=" DZG"
  common /row/ fcanrot(ilg,ntld,ican+1) !< Tiled (land only) areal fraction of CLASS canopy type [fraction] IN="FCAN" ON="FCAN"
  common /row/ gflxrow(ilg,ignd) !< Heat flux at the interfaces between soil/bedrock layer [W/m2] ON="GFLX"
  common /row/ hfcgrow(ilg,ignd) !< Heat transfer through soil layers via percolation and conduction [W/m2] ON="HFCG"
  common /row/ hmfgrow(ilg,ignd) !< Energy used in melting/ freezing of ice/water in soil layers [W/m2] ON="HMFG"
  common /row/ lamnrot(ilg,ntld,ican) !< Tiled (land only) minimum leaf area index of CLASS canopy type [dimensionless] IN="LAMN" ON="LAMN"
  common /row/ lamxrot(ilg,ntld,ican) !< Tiled (land only) maximum leaf area index of CLASS canopy type [dimensionless] IN="LAMX" ON="LAMX"
  common /row/ lnz0rot(ilg,ntld,ican+1) !< Tiled (land only) LN of surface roughness length of CLASS canopy type [dimensionless] IN="LNZ0" ON="LNZ0"
  common /row/ orgmrot(ilg,ntld,ignd) !< Tiled (land only) amount of organic matter in soil layer for CLASS [%] IN="ORGM" ON="ORGM"
  common /row/ porgrow(ilg,ignd) !< Invariant soil layer porosity aggregated over all land tiles [dimensionless] ON="PORG"
  common /row/ fcaprow(ilg,ignd) !< Invariant soil field capacity aggregated over all land tiles [Kg/m2] ON="FCAP"
  common /row/ dlzwrot(ilg,ntld,ignd) !< Tiled depth of soil layer [m] ON="DLZW"
  common /row/ porgrot(ilg,ntld,ignd) !< Tiled soil layer porosity [dimensionless] ON="PORT"
  common /row/ thfcrot(ilg,ntld,ignd) !< Tiled soil layer field capacity [dimensionless] ON="FCAT"
  common /row/ thlwrot(ilg,ntld,ignd) !< Tiled wilting point soil moisture content [m3/m3] ON="THLW"
  common /row/ thrrot (ilg,ntld,ignd) !< Tiled liquid water retention capacity for organic soil [m3/m3] ON=" THR"
  common /row/ thmrot (ilg,ntld,ignd) !< Tiled residual soil liquid water content remaining after freezing or evaporation [m3/m3] ON=" THM"
  common /row/ birot  (ilg,ntld,ignd) !< Tiled Clapp and Hornberger empirical "b" parameter [dimensionless] ON="  BI"
  common /row/ psisrot(ilg,ntld,ignd) !< Tiled soil moisture matric potential (i.e. suction) at saturation [m] ON="PSIS"
  common /row/ grksrot(ilg,ntld,ignd) !< Tiled hydraulic conductivity of soil at saturation [m/s] ON="GRKS"
  common /row/ thrarot(ilg,ntld,ignd) !< Tiled fractional saturation of soil behind the wetting front [fraction] ON="THRA"
  common /row/ hcpsrot(ilg,ntld,ignd) !< Tiled heat capacity of soil [J/(m3-K)]] ON="HCPS"
  common /row/ tcsrot (ilg,ntld,ignd) !< Tiled thermal conductivity of soil particles [W/(m-K)] ON="TCST"
  common /row/ psiwrot(ilg,ntld,ignd) !< Tiled soil moisture matric potential (i.e. suction) at wilting point [m] ON="PSIW"
  common /row/ zbtwrot(ilg,ntld,ignd) !< Tiled depth to permeable bottom of soil layer [m] ON="ZBTW"
  common /row/ isndrot(ilg,ntld,ignd) !< Integer values of SANDROT used for dealing with soil integer flags [dimensionless] ON="ISND"
  common /row/ qfvgrow(ilg,ignd) !< Water extraction from soil layers due to transpiration [Kg/(m2-sec)] ON="QFVG"
  common /row/ rootrot(ilg,ntld,ican) !< Tiled rooting depth (land only) of CLASS canopy type [m] IN="ROOT" ON="ROOT"
  common /row/ sandrot(ilg,ntld,ignd) !< Tiled amount of sand in soil layer (land only) for CLASS [%] IN="SAND" ON="SAND"
  common /row/ tgrow  (ilg,ignd) !< Instantaneous soil layer temperature aggregated over all land tiles [K] ON="  TG"
  common /row/ tgrot  (ilg,ntld,ignd) !< Land tile soil later temperature [K] IN="TBAR" ON=" TGT"
  common /row/ thicrot(ilg,ntld,ignd) !< Land tile soil layer volumetric frozen water content [dimensionless] IN="THIC" ON="THIC"
  common /row/ thlqrot(ilg,ntld,ignd) !< Land tile soil layer volumetric liquid water content [dimensionless] IN="THLQ" ON="THLQ"
  common /row/ wgfrow (ilg,ignd) !< Instantaneous soil layer frozen water content [Kg/m2] ON=" WGF"
  common /row/ wglrow (ilg,ignd) !< Instantaneous soil layer liquid water content [Kg/m2] ON=" WGL"

  common /row/ anrow  (ilg) !< Instantaneous snow albedo aggregated over all tiles [dimensionless] ON="  AN"
  common /row/ anrot  (ilg,im) !< Tiled snow albedo [dimensionless] ON=" ANT"
  common /row/ dpthrot(ilg,ntld) !< Tiled soil depth (land only) in soil layer for CLASS [m] IN="DPTT" ON="DPTT"
  common /row/ algdvrot(ilg,ntld) !< Tiled visible albedo of dry soil [fraction] ON="ALDV"
  common /row/ algdnrot(ilg,ntld) !< Tiled near-IR albedo of dry soil [fraction] ON="ALDN"
  common /row/ algwvrot(ilg,ntld) !< Tiled visible albedo of wet soil [fraction] ON="ALWV"
  common /row/ algwnrot(ilg,ntld) !< Tiled near-IR albedo of wet soil [fraction] ON="ALWN"
  common /row/ igdrrot(ilg,ntld) !< Tiled index of soil layer in which bedrock is encountered [dimensionless] ON="IGDR"
  common /row/ dpthrow(ilg) !< Soil layer depth aggregated over (only) land tiles. [m] ON="DPTH"
  common /row/ drnrot (ilg,ntld) !< Tiled (land only) drainage factor for CLASS. NOTE that this is currently overwritten by hardcoded value in sfcproc2.F [dimensionless] IN=" DRN" ON=" DRN"
  common /row/ drrow  (ilg) !< Neutral drag coefficient aggregated over all tiles [dimensionless] ON="  DR"
  common /row/ flggrow(ilg) !< Net longwave flux across soil surface [W/m2] ON="FLGG"
  common /row/ flgnrow(ilg) !< Net longwave flux across snow surface [W/m2] ON="FLGN"
  common /row/ flgvrow(ilg) !< Net longwave flux into vegetation [W/m2] ON="FLGV"
  common /row/ fnlarow(ilg) !< Snow fraction over land portion of land tiles [dimensionless] ON="FNLA"
  common /row/ fnrow  (ilg) !< Snow fraction aggregated over all tiles [fraction] ON="  FN"
  common /row/ fnrot  (ilg,im) !< Tiled snow fraction [dimensionless] ON=" FNT"
  common /row/ fsggrow(ilg) !< Net shortwave flux across soil surface [W/m2] ON="FSGG"
  common /row/ fsgnrow(ilg) !< Net shortwave flux across snow surface [W/m2] ON="FSGN"
  common /row/ fsgvrow(ilg) !< Net shortwave flux into vegetation [W/m2] ON="FSGV"
  common /row/ fvgrow (ilg) !< Fraction of canopy over bare ground [dimensionless] ON=" FVG"
  common /row/ fvnrow (ilg) !< Fraction of canopy over snow [dimensionless] ON=" FVN"
  common /row/ garow  (ilg) !< Diagnosed product of drag coefficient and wind speed [m/s] ON="  GA"
  common /row/ gsnorow(ilg) !< Heat conduction into surface of snow pack [W/m2] ON="GSNO"
  common /row/ hblrow (ilg) !< Height of atmospheric boundary layer [m] ON=" HBL"
  common /row/ hfcnrow(ilg) !< Heat transfer through snow via percolation and conduction [W/m2] ON="HFCN"
  common /row/ hfcvrow(ilg) !< Heat transfer to vegetation via precipitation interception [W/m2] ON="HFCV"
  common /row/ hflgrow(ilg) !< Latent heat flux from soil surface [W/m2] ON="HFLG"
  common /row/ hflnrow(ilg) !< Latent heat flux from snow [W/m2] ON="HFLN"
  common /row/ hflvrow(ilg) !< Latent heat flux from vegetation [W/m2] ON="HFLV"
  common /row/ hfsgrow(ilg) !< Sensible heat flux from soil surface [W/m2] ON="HFSG"
  common /row/ hfsnrow(ilg) !< Sensible heat flux from snow [W/m2] ON="HFSN"
  common /row/ hfsvrow(ilg) !< Sensible heat flux from vegetation [W/m2] ON="HFSV"
  common /row/ hmfnrow(ilg) !< Energy used in melting/ freezing of ice/water in snow pack [W/m2] ON="HMFN"
  common /row/ hmfvrow(ilg) !< Energy used in melting/ freezing of ice/water on vegetation [W/m2] ON="HMFV"
  common /row/ ilmorow(ilg) !< Inverse of Monin-Obukhov roughness length [1/m] ON="ILMO"
  common /row/ mvrot  (ilg,ntld) !< Tiled (land only) vegetation canopy mass [Kg/m2] ON=" MVT"
  common /row/ mvrow  (ilg) !< Instantaneous vegetation canopy mass aggregated over all land tiles [Kg/m2] ON="  MV"
  common /row/ pcpnrow(ilg) !< Snowfall rate (water equivalent) [Kg/(m2-sec)] ON="PCPN"
  common /row/ petrow (ilg) !< Diagnosed potential evapotranspiration [Kg/(m2-s)] ON=" PET"
  common /row/ pigrow (ilg) !< Total water input (regardless of source) reaching soil surface [Kg/(m2-sec)] ON=" PIG"
  common /row/ pinrow (ilg) !< Total water input (regardless of source) falling on snow [Kg/(m2-sec)] ON=" PIN"
  common /row/ pivfrow(ilg) !< Frozen water input to vegetation [Kg/(m2-sec)] ON="PIVF"
  common /row/ pivlrow(ilg) !< Liquid water input to vegetation [Kg/(m2-sec)] ON="PIVL"
  common /row/ qfgrow (ilg) !< Evaporation rate from soil surface [Kg/(m2-sec)] ON=" QFG"
  common /row/ qfnrow (ilg) !< Sublimation rate from snow surface [Kg/(m2-sec)] ON=" QFN"
  common /row/ qfvfrow(ilg) !< Sublimation rate of frozen water from vegetation [Kg/(m2-sec)] ON="QFVF"
  common /row/ qfvlrow(ilg) !< Evaporation rate of liquid water from vegetation [Kg/(m2-sec)] ON="QFVL"
  common /row/ rhonrow(ilg) !< Instantaneous snow density aggregated over all tiles [Kg/m3] ON="RHON"
  common /row/ rhonrot(ilg,im) !< Tiled snow density [Kg/m3] ON="RHNT"
  common /row/ rofbrow(ilg) !< Base flow from bottom of soil column [kg/(m2-s)] ON="ROFB"
  common /row/ refrot (ilg,im) !< Tiled effective surface snow grain size[m] ON="REFT"
  common /row/ refrow(ilg) !< Instantaneous effective surface snow grain size aggregated over all tiles [m] ON=" REF"
  common /row/ bcsnrot(ilg,im) !< Tiled concentration of black carbon in surface snow [Kg/m3] ON="BCNT"
  common /row/ bcsnrow(ilg) !< Instaneous concentration of black carbon in surface snow aggregated over all tiles [Kg/m3] ON="BCSN"
  common /row/ rofnrow(ilg) !< Water flow from bottom of snow pack [Kg/(m2-sec)] ON="ROFN"
  common /row/ roforol(ilg) !< Total overland runoff averaged over coupling period [Kg/(m2-sec)] ON="RFOL"
  common /row/ roforow(ilg) !< Total overland runoff averaged over save period [Kg/(m2-sec)] ON="ROFO"
  common /row/ rofrol (ilg) !< Total (surface outflow and bottom drainage) runoff averaged over coupling period [Kg/(m2-sec)] ON="ROFL"
  common /row/ rofrow (ilg) !< Total (surface outflow and bottom drainage) runoff averaged over save period [Kg/(m2-sec)] ON=" ROF"
  common /row/ rofsrow(ilg) !< Interflow from sides of soil column [kg/(m2-s)] ON="ROFS"
  common /row/ rofvrow(ilg) !< Total water flow from bottom of vegetation canopy [Kg/(m2-sec)] ON="ROFV"
  common /row/ rovgrow(ilg) !< Water flow from bottom of vegetation canopy onto bare soil. [Kg/(m2-sec)] ON="ROVG"
  common /row/ skygrow(ilg) !< Sky view factor for vegetation over ground [dimensionless] ON="SKYG"
  common /row/ skynrow(ilg) !< Sky view factor for vegetation over snow [dimensionless] ON="SKYN"
  common /row/ smltrow(ilg) !< Snow melting rate [Kg/(m2-sec)] ON="SMLT"
  common /row/ socirot (ilg,ntld) !< Tiled (land only) soil colour index [dimensionless] IN="SOCI" ON="SOCI"
  common /row/ tbasrow(ilg) !< Instantaneous bedrock temperature aggregated over all land (only) tiles [K] ON="TBAS"
  common /row/ tbasrot(ilg,ntld) !< Tiled bedrock temperature [K] ON="TBST"
  common /row/ tnrow  (ilg) !< Instantaneous snow temperature aggregated over all tiles [K] ON="  TN"
  common /row/ tnrot  (ilg,im) !< Tiled snow temperature [K] ON=" TNT"
  common /row/ ttrow  (ilg) !< Instantaneous growth index for trees aggregated over all land tiles [dimensionless] ON="  GR"
  common /row/ ttrot  (ilg,ntld) !< Tiled (land only) growth Index [dimensionless] ON=" TTT"
  common /row/ tvrow  (ilg) !< Instantaneous canopy temperature aggregated over all land tiles [K] ON="  TV"
  common /row/ tvrot  (ilg,ntld) !< Tiled (land only) canopy temperature [K] ON=" TVT"
  common /row/ uerow  (ilg) !< Friction velocity of air [m/s] ON="  UE"
  common /row/ wtabrow(ilg) !< Depth of water table in soil [m] ON="WTAB"
  common /row/ wtrgrow(ilg) !< Gains or losses to surface soil water because of freezing of surface water or because of disappearance of vegetation canopy [Kg/(m2-sec)] ON="WTRG"
  common /row/ wtrnrow(ilg) !< Gains or losses to snow pack because of freezing of surface water or because of disappearance of vegetation canopy. [Kg/(m2-sec)] ON="WTRN"
  common /row/ wtrvrow(ilg) !< Intercepted water transferred from vegetation canopy to soil or snow because of canopy disappearance (harvesting, senescence or burying) [Kg/(m2-sec)] ON="WTRV"
  common /row/ wvfrow (ilg) !< Instantaneous frozen water on vegetation aggregated over all land tiles [Kg/m2] ON=" WVF"
  common /row/ wvfrot (ilg,ntld) !< Tiled frozen water on canopy [Kg/m2] ON="WVFT"
  common /row/ wvlrow (ilg) !< Instantaneous liquid water on canopy aggregated over all land tiles [Kg/m2] ON=" WVL"
  common /row/ wvlrot (ilg,ntld) !< Tiled liquid water on canopy [Kg/m2] ON="WVLT"
  common /row/ znrow  (ilg) !< Snow depth [m] ON="  ZN"
  common /row/ depbrow(ilg) !< Instantaneous flux of black carbon at the surface [KG/(m2-sec)] ON="DEPB"
  common /row/ tpndrot(ilg,ntld) !< Tiled temperature of ponds [K] ON="TPNT"
  common /row/ zpndrow(ilg) !< Pond depth aggregated over all land tiles [m] ON="ZPND"
  common /row/ zpndrot(ilg,ntld) !< Tiled pond depth [m] ON="ZPNT"
  common /row/ tavrot (ilg,ntld) !< Tiled temperature of air within vegetation canopy space [kg/kg] ON="TAVT"
  common /row/ qavrot (ilg,ntld) !< Tiled specific humidity of air within vegetation canopy space [kg/kg] ON="QAVT"
  common /row/ wsnorow(ilg) !< Instantaneous water mass in snow aggregated over all tiles [Kg/m2] ON="WSNO"
  common /row/ wsnorot(ilg,im) !< Tiled water mass in snow [Kg/m2] ON="WSNT"

  common /row/ farerot(ilg,im) !< Areal fracton of each tile [fraction] ON="FARE"
  common /row/ tsfsrot(ilg,ntld,4) !< Ground surface temperature over each CLASSIC subarea [K] ON="TSFS"
#if defined (agcm_ctem)
  !
  !     * CTEM RELATED VARIABLES
  !
  common /row/ cfcanrot  (ilg,ntld,icanp1) !< Fractional coverage of CLASS PFTs [fraction] ON="CFCN"
  common /row/ calvcrot  (ilg,ntld,icanp1) !< Visible albedo for CLASS PFTs [fraction] ON="CALV"
  common /row/ calicrot  (ilg,ntld,icanp1) !< Near-infrared albedo for CLASS PFTs [fraction] ON="CALI"
  common /row/ zolncrot  (ilg,ntld,ican) !< Log of roughness lenth for CLASS PFTs [fraction ] ON="CZLN"
  common /row/ cmascrot  (ilg,ntld,ican) !< Above-ground canopy mass for CLASS PFTs [Kg C/m2] ON="CMSC"
  common /row/ rmatcrot  (ilg,ntld,ican,  ignd) !< Fraction of roots in each soil layer for CLASS PFTs [dimensiionless] ON="CRMT"
  common /row/ rtctmrot  (ilg,ntld,ictem, ignd) !< Fraction of roots in each soil layer for CTEM PFTs [dimensionless] ON="RTMC"
  common /row/ ailcrot   (ilg,ntld,ican) !< Leaf area index (LAI) for CLASS PFTs [m2/m2] ON="CAIL"
  common /row/ paicrot   (ilg,ntld,ican) !< Plant area index (PAI) for CLASS PFTs [m2/m2] ON="CPAI"
  common /row/ slaicrot  (ilg,ntld,ican) !< Storage (minimum) LAI for CLASS PFTs [m2/m2] ON="CSLA"
  common /row/ fcancrot  (ilg,ntld,ictem) !< Fractional coverage of CTEM PFTs for today [fraction] ON="FRAC"
  common /row/ todfcrot  (ilg,ntld,ictem) !< Fractional coverage of CTEM PFTs for next day [fraction] ON="FRAN"
  common /row/ ailcgrot  (ilg,ntld,ictem) !< Green LAI for CTEM PFTs [m2/m2] ON="AILG"
  common /row/ slairot   (ilg,ntld,ictem) !< Storage LAI for CTEM PFTs [m2/m2] ON="SLAI"
  common /row/ co2cg1rot (ilg,ntld,ictem) !< Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over ground sub-area in CLASS [Pascals] ON="ICG1"
  common /row/ co2cg2rot (ilg,ntld,ictem) !< Inter-cellular CO2 concentration for shaded part of leaves for canopy over ground sub-area in CLASS [Pascals] ON="ICG2"
  common /row/ co2cs1rot (ilg,ntld,ictem) !< Inter-cellular CO2 concentration for single or sunlit part of leaves for canopy over snow sub-area in CLASS [Pascals] ON="ICS1"
  common /row/ co2cs2rot (ilg,ntld,ictem) !< Inter-cellular CO2 concentration for shaded part of leaves for canopy over snow sub-area in CLASS [Pascals] ON="ICS2"
  common /row/ ancgrtl   (ilg,ntld,ictem) !< Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over ground sub-area of CLASS [u-mol CO2/m2.s] ON="ANCG"
  common /row/ ancsrtl   (ilg,ntld,ictem) !< Daily accumulated net photosynthesis rate for CTEM PFTs over canopy over snow sub-area of CLASS [u-mol CO2/m2.s] ON="ANCS"
  common /row/ rmlcgrtl  (ilg,ntld,ictem) !< Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-area of CLASS [u-mol CO2/m2.s] ON="RMLG"
  common /row/ rmlcsrtl  (ilg,ntld,ictem) !< Daily accumulated leaf respiration rate for CTEM PFTs over canopy over ground sub-area of CLASS [u-mol CO2/m2.s] ON="RMLS"
  common /row/ fsnowrtl  (ilg,ntld) !< Daily averaged snow fraction for use by CTEM [fraction] ON="FSNA"
  common /row/ tcanortl  (ilg,ntld) !< Daily averaged canopy temperature over canopy over ground sub-area of CLASS [K] ON="TCNG"
  common /row/ tcansrtl  (ilg,ntld) !< Daily averaged canopy temperature over canopy over snow sub-area of CLASS [K] ON="TCNS"
  common /row/ tartl     (ilg,ntld) !< Daily averaged air temperature for use by CTEM [K] ON="TAAV"
  common /row/ cfluxcgrot(ilg,ntld) !< Aerodynamic resistance over canopy over ground sub-area in CLASS [m/s] ON="CFXS"
  common /row/ cfluxcsrot(ilg,ntld) !< Aerodynamic resistance over canopy over snow sub-area in CLASS [m/s] ON="CFXG"
  common /row/ tbarrtl   (ilg,ntld,ignd) !< Daily averaged soil temperature for use by CTEM [K] ON="TGAV"

  !     Vivek's comments, 6 Nov 2020
  !     The following four are redundant since they are all set to TBAR in sfcproc2.F
  common /row/ tbarcrtl  (ilg,ntld,ignd) !< Daily averaged soil temperature over canopy over ground sub-area for use by CTEM [K] ON="TGCG"
  common /row/ tbarcsrtl (ilg,ntld,ignd) !< Daily averaged soil temperature over canopy over snow sub-area for use by CTEM [K] ON="TGCS"
  common /row/ tbargrtl  (ilg,ntld,ignd) !< Daily averaged soil temperature over ground sub-area for use by CTEM [K] ON="TGAG"
  common /row/ tbargsrtl (ilg,ntld,ignd) !< Daily averaged soil temperature over snow sub-area for use by CTEM [K] ON="TGAS"

  common /row/ thliqcrtl (ilg,ntld,ignd) !< Daily averaged liquid soil moisture over canopy over ground/snow sub-areas [m3/m3] ON="TLQC"
  common /row/ thliqgrtl (ilg,ntld,ignd) !< Daily averaged liquid soil moisture over ground/snow sub-areas [m3/m3] ON="TLQG"
  common /row/ thicecrtl (ilg,ntld,ignd) !< Daily averaged frozen soil moisture over canopy over ground/snow sub-areas [m3/m3] ON="TICC"

  real :: lghtrow,litrcrot,leafsrot,lastrrot,lastsrot,newfrot

  !
  !     * INVARIANT.
  !
  common /row/ wetfrow  (ilg) !< Specified wetland fraction read from file [fraction] ON="WETF"
  common /row/ wetsrow  (ilg) !< Specified slope-based max. wetland fraction fromm which dynamic wetland fraction is calculated [fraction] IN="WETS" ON="WETS"
  common /row/ lghtrow  (ilg) !< Total lightning [flashes/(m2-yr)] IN="LGT1" ON="LGHT"
  
  ! * TIME VARYING. READ FROM CTEM RESTART FILE. THE 4-LETTER VARIABLES NAMES ARE THE SAME AS THOSE IN CTEM RESTART FILE
  !
  common /row/ soilcrot (ilg,ntld,ictemp1) !< Soil carbon for CTEM PFTs + bare ground [KgC/m2] IN="CSOC" ON="CSOC"
  common /row/ litrcrot (ilg,ntld,ictemp1) !< Litter carbon for CTEM PFTs + bare ground [KgC/m2] IN="CLTR" ON="CLTR"
  common /row/ rootcrot (ilg,ntld,ictem) !< Root carbon for CTEM PFTs [KgC/m2] IN="CRTM" ON="CRTM"
  common /row/ stemcrot (ilg,ntld,ictem) !< Stem carbon for CTEM PFTs [KgC/m2] IN="CSTM" ON="CSTM"
  common /row/ gleafcrot(ilg,ntld,ictem) !< Green leaf carbon for CTEM PFTs [KgC/m2] IN="CGLF" ON="CGLF"
  common /row/ bleafcrot(ilg,ntld,ictem) !< Brown leaf carbon for CTEM PFTs [KgC/m2] IN="CBLF" ON="CBLF"
  common /row/ fallhrot (ilg,ntld,ictem) !< Leaf fall or harvest loss for deciduous and crop CTEM PFTs [KgC/m2] IN="HFHL" ON="HFHL"
  common /row/ posphrot (ilg,ntld,ictem) !< Days with positive net photosynthesis rate for use in CTEM phenology subroutine [days] IN="HPAD" ON="HPAD"
  common /row/ leafsrot (ilg,ntld,ictem) !< Leaf status of CTEM PFTs for phenology purposes [-] IN="HLST" ON="HLST"
  common /row/ growtrot (ilg,ntld,ictem) !< Growth efficiency of CTEM PFTs for mortality [KgC/m2)/(m2/m2] IN="HGEF" ON="HGEF"
  common /row/ lastrrot (ilg,ntld,ictem) !< Root mass at the end of the last year for CTEM PFTs [KgC/m2] IN="HCRT" ON="HCRT"
  common /row/ lastsrot (ilg,ntld,ictem) !< Stem mass at the end of the last year for CTEM PFTs [KgC/m2] IN="HCST" ON="HCST"
  common /row/ thisylrot(ilg,ntld,ictem) !< This year_s maximum LAI [m2/m2] IN="HLAI" ON="HLAI"
  common /row/ stemhrot (ilg,ntld,ictem) !< Stem harvest loss for crop PFTs [KgC/m2] IN="HSHL" ON="HSHL"
  common /row/ roothrot (ilg,ntld,ictem) !< Root harvest loss for crops PFTs [KgC/m2] IN="HRHL" ON="HRHL"
  common /row/ tempcrot (ilg,ntld,2) !< Cold days counter for tracking days below a certain temperature threshold for NDL DCD and CROP PFTs [days] IN="HTMP" ON="HTMP"
  common /row/ ailcbrot (ilg,ntld,ictem) !< Brown LAI for CTEM PFTs [m2/m2] IN="AILB" ON="AILB"
  common /row/ bmasvrot (ilg,ntld,ictem) !< Above-ground biomass for CTEM PFTs [KgC/m2] IN="BMSV" ON="BMSV"

  !     Vivek's comment
  !     Vegetation height is an output variable but not currently outputted
  common /row/ veghrot  (ilg,ntld,ictem) !< Vegetation height for CTEM PFTs [m] ON="VEGH"

  common /row/ rootdrot (ilg,ntld,ictem) !< 95% rooting depth [m] ON="ROTD"

  common /row/ prefrot  (ilg,ntld,ictem) !< Previous month_s fractional coverage of CTEM PFTs [fraction] IN="FCNP" ON="FCNP"
  common /row/ newfrot  (ilg,ntld,ictem) !< Next month_s fractional coverage of CTEM PFTs [fraction] IN="FCNN" ON="FCNN"

  common /row/ cvegrot  (ilg,ntld) !< Grid-averaged vegetation biomass [KgC/m2] ON="VEGT"
  common /row/ cdebrot  (ilg,ntld) !< Grid-averaged litter carbon mass [KgC/m2] ON="DEBT"
  common /row/ chumrot  (ilg,ntld) !< Grid-averaged soil carbon mass [KgC/m2] ON="HUMT"
  common /row/ fcolrot  (ilg,ntld) !< Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ON="FCLT"
  !
  !     * CTEM DIAGNOSTIC OUTPUT FIELDS. THE 4-LETTER NAMES USED HERE ARE THE SAME AS IN CTEM OUTPUT FILE _TM
  !
  common /row/ cvegrow(ilg) !< Grid-averaged vegetation biomass [KgC/m2] ON="CVEG"
  common /row/ cdebrow(ilg) !< Grid-averaged litter carbon mass [KgC/m2] ON="CDEB"
  common /row/ chumrow(ilg) !< Grid-averaged soil carbon mass [KgC/m2] ON="CHUM"
  common /row/ clairow(ilg) !< Grid-averaged leaf area index [m2/m2] ON="CLAI"
  common /row/ cfnprow(ilg) !< Grid-averaged net primary productivity [u-mol CO2/m2.s] ON="CFNP"
  common /row/ cfnerow(ilg) !< Grid-averaged net ecosystem productivity [u-mol CO2/m2.s] ON="CFNE"
  common /row/ cfrvrow(ilg) !< Grid-averaged autotrophic respiration [u-mol CO2/m2.s] ON="CFRV"
  common /row/ cfgprow(ilg) !< Grid-averaged gross primary productivity [u-mol CO2/m2.s] ON="CFGP"
  common /row/ cfnbrow(ilg) !< Grid-averaged net biome productivity [u-mol CO2/m2.s] ON="CFNB"
  common /row/ cffvrow(ilg) !< Grid-averaged fire losses from vegetation [u-mol CO2/m2.s] ON="CFFV"
  common /row/ cffdrow(ilg) !< Grid-averaged fire losses from litter [u-mol CO2/m2.s] ON="CFFD"
  common /row/ cflvrow(ilg) !< Grid-averaged land use change related combustion losses from vegetation [u-mol CO2/m2.s] ON="CFLV"
  common /row/ cfldrow(ilg) !< Grid-averaged land use change related inputs to litter pool [u-mol CO2/m2.s] ON="CFLD"
  common /row/ cflhrow(ilg) !< Grid-averaged land use change related inputs to soil carbon pool [u-mol CO2/m2.s] ON="CFLH"
  common /row/ cbrnrow(ilg) !< Grid total fractional area burned [percentage] ON="CBRN"
  common /row/ cfrhrow(ilg) !< Grid-averaged heterotrophic respiration from the soil carbon pool [u-mol CO2/m2.s] ON="CFRH"
  common /row/ cfhtrow(ilg) !< Grid-averaged humification transfer from litter to soil carbon pool [u-mol CO2/m2.s] ON="CFHT"
  common /row/ cflfrow(ilg) !< Grid-averaged litter fall rate [u-mol CO2/m2.s] ON="CFLF"
  common /row/ cfrdrow(ilg) !< Grid-averaged heterotrophic respiration from the litter pool [u-mol CO2/m2.s] ON="CFRD"
  common /row/ cfrgrow(ilg) !< Grid-averaged growth respiration [u-mol CO2/m2.s] ON="CFRG"
  common /row/ cfrmrow(ilg) !< Grid-averaged maintenance respiration [u-mol CO2/m2.s] ON="CFRM"
  common /row/ cvglrow(ilg) !< Grid-averaged vegetation biomass in leaves [KgC/m2] ON="CVGL"
  common /row/ cvgsrow(ilg) !< Grid-averaged vegetation biomass in stem [KgC/m2] ON="CVGS"
  common /row/ cvgrrow(ilg) !< Grid-averaged vegetation in root [KgC/m2] ON="CVGR"
  common /row/ cfnlrow(ilg) !< Grid-averaged leaf net primary productivity [u-mol CO2/m2.s] ON="CFNL"
  common /row/ cfnsrow(ilg) !< Grid-averaged stem net primary productivity [u-mol CO2/m2.s] ON="CFNS"
  common /row/ cfnrrow(ilg) !< Grid-averaged root net primary productivity [u-mol CO2/m2.s] ON="CFNR"

  !     Vivek's comments
  !     The following two variables are now obsolete can can be removed
  common /row/ ch4hrow(ilg) !< Grid-averaged wetland methane emissions based on heterotrophic respiration using specified wetlands [u-mol CH4-C/m2.s] ON="CH4H"
  common /row/ ch4nrow(ilg) !< Grid-averaged wetland methane emissions based on net primary productivity using specified wetlands [u-mol CH4-C/m2.s] ON="CH4N"

  common /row/ wfrarow(ilg) !< Dynamically simulated wetland fraction [fraction] ON="WFRA"
  common /row/ cw1drow(ilg) !< Grid-averaged wetland methane emissions based on heterotrophic respiration [u-mol CH4-C/m2.s] ON="CW1D"
  common /row/ cw2drow(ilg) !< Grid-averaged wetland methane emissions based on net primary productivity [u-mol CH4-C/m2.s] ON="CW2D"
  common /row/ fcolrow(ilg) !< Grid-averaged net land to atmos CO2 flux [mol CO2-C/m2.s] ON="FCOL"
  common /row/ curfrow(ilg,iCTEM) !< Current fractional coverage of CTEM PFts [fraction] ON="CURF"

  !     Additional CTEM related CMIP6 output

  common /row/ brfrrow(ilg) !< Bare soil fraction [fraction] ON="BRFR"
  common /row/ c3crrow(ilg) !< C3 crop fractional coverage [fraction] ON="C3CR"
  common /row/ c4crrow(ilg) !< C4 crop fraction coverage [fraction] ON="C4CR"
  common /row/ crpfrow(ilg) !< Crop fractional coverage [fraction] ON="CRPF"
  common /row/ c3grrow(ilg) !< C3 grass fratcional coverage [fraction] ON="C3GR"
  common /row/ c4grrow(ilg) !< C4 grass fractional coverage [fraction] ON="C4GR"
  common /row/ grsfrow(ilg) !< Grass fractional coverage [fraction] ON="GRSF"
  common /row/ bdtfrow(ilg) !< Broadleaf deciduous trees fractional coverage [fraction] ON="BDTF"
  common /row/ betfrow(ilg) !< Broadleaf evergreen trees fractional coverage [fraction] ON="BETF"
  common /row/ ndtfrow(ilg) !< Needleleaf deciduous trees fractional coverage [fraction] ON="NDTF"
  common /row/ netfrow(ilg) !< Needleleaf evergreen trees fractional coverage [fraction] ON="NETF"
  common /row/ treerow(ilg) !< Fractional coverage of trees [fraction] ON="TREE"
  common /row/ vegfrow(ilg) !< Fractional coverage of vegetation [fraction] ON="VEGF"
  common /row/ c3pfrow(ilg) !< Fractional coverage of all C3 PFTs [fraction] ON="C3PF"
  common /row/ c4pfrow(ilg) !< Fractional coverage of all C4 PFTs [fraction] ON="C4PF"
  common /row/ clndrow(ilg) !< Total carbon over land (live vegetation + dead organic matter) [KgC/m2] ON="CLND"
  !
  ! Instantaneous output (used for subdaily output)
  !
  common /row/ cfgprol (ilg) !< Grid-averaged gross primary productivity [u-mol CO2/m2.s] ON="FGPL"
  common /row/ cfrvrol (ilg) !< Grid-averaged autotrophic respiration from vegetation [u-mol CO2/m2.s] ON="FRVL"
  common /row/ cfrhrol (ilg) !< Grid-averaged heterotrophic respiration from soil carbon pool [u-mol CO2/m2.s] ON="FRHL"
  common /row/ cfrdrol (ilg) !< Grid-averaged heterotrophic respiration from litter pool [u-mol CO2/m2.s] ON="FRDL"

#endif
!
#if defined explvol
  common /row/ vtaurow(ilg) !< Explosive volcano optical thickness [dimensionless] ON="VTAU"
  common /row/ vtaurol(ilg) !< Target interpolation field for VTAU [dimensionless] IN="VTAL" ON="VTAL"
  common /row/ sw_ext_sa_row(ilg,levsa,nbs) !< Stratospheric aerosol extinction at solar wavelengths from forcing [1/m] ON="SWEx"
  common /row/ sw_ext_sa_rol(ilg,levsa,nbs) !< Stratospheric aerosol extinction at solar wavelengths from forcing [1/m] IN="SLEx" ON="SLEx"
  common /row/ sw_ssa_sa_row(ilg,levsa,nbs) !< Stratospheric aerosol single scattering albedo at solar wavelengths from forcing [dimensionless] ON="SWSx"
  common /row/ sw_ssa_sa_rol(ilg,levsa,nbs) !< Stratospheric aerosol single scattering albedo at solar wavelengths from forcing [dimensionless] IN="SLSx" ON="SLSx"
  common /row/ sw_g_sa_row(ilg,levsa,nbs) !< Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless] ON="SWGx"
  common /row/ sw_g_sa_rol(ilg,levsa,nbs) !< Stratospheric aerosol asymmetry at solar wavelengths from forcing [dimensionless] IN="SLGx" ON="SLGx"
  common /row/ lw_ext_sa_row(ilg,levsa,nbl) !< Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m] ON="LWEx"
  common /row/ lw_ext_sa_rol(ilg,levsa,nbl) !< Stratospheric aerosol extinction at thermal wavelengths from forcing [1/m] IN="LLEx" ON="LLEx"
  common /row/ lw_ssa_sa_row(ilg,levsa,nbl) !< Stratospheric aerosol single scattering albedo at thermal wavelengths from forcing [dimensionless] ON="LWSx"
  common /row/ lw_ssa_sa_rol(ilg,levsa,nbl) !< Stratospheric aerosol single scattering albedo at thermal wavelengths from forcing [dimensionless] IN="LLSx" ON="LLSx"
  common /row/ lw_g_sa_row(ilg,levsa,nbl) !< Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless] ON="LWGx"
  common /row/ lw_g_sa_rol(ilg,levsa,nbl) !< Stratospheric aerosol asymmetry at thermal wavelengths from forcing [dimensionless] IN="LLGx" ON="LLGx"
  common /row/ w055_ext_sa_row(ilg,levsa) !< Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dimensionless] ON="E055"
  common /row/ w055_ext_sa_rol(ilg,levsa) !< Stratospheric aerosol extinction at 550 nanometer wavelength from forcing [dimensionless] IN="EL55" ON="EL55"
  common /row/ w055_vtau_sa_row(ilg) !< Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensionless] ON="W055"
  common /row/ w055_vtau_sa_rol(ilg) !< Stratospheric aerosol optical thickness at 550 nanometer wavelength [dimensionless] ON="WL55"
  common /row/ w055_ext_gcm_sa_row(ilg,ilev) !< Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ON="EV55"
  common /row/ w055_ext_gcm_sa_rol(ilg,ilev) !< Stratospheric aerosol extinction at 550 nanometer wavelength [1/m] ON="EM55"
  common /row/ w110_ext_sa_row(ilg,levsa) !< Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m] ON="E110"
  common /row/ w110_ext_sa_rol(ilg,levsa) !< Stratospheric aerosol extinction at 11 micrometer wavelength from forcing [1/m] IN="EL11" ON="EL11"
  common /row/ w110_vtau_sa_row(ilg) !< Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensionless] ON="W110"
  common /row/ w110_vtau_sa_rol(ilg) !< Stratospheric aerosol optical thickness at 11 micrometer wavelength [dimensionless] ON="WL11"
  common /row/ w110_ext_gcm_sa_row(ilg,ilev) !< Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ON="EV11"
  common /row/ w110_ext_gcm_sa_rol(ilg,ilev) !< Stratospheric aerosol extinction at 11 micrometer wavelength [1/m] ON="EM11"
  common /row/ pressure_sa_row(ilg,levsa) !< Pressure levels for the stratospheric aerosol forcing data [hPa] ON="PRSP"
  common /row/ pressure_sa_rol(ilg,levsa) !< Pressure levels for the stratospheric aerosol forcing data [hPa] IN="PRSL" ON="PRSL"
  common /row/ troprow(ilg) !< Tropopause height [m] ON="TROP"
  common /row/ troprol(ilg) !< Target interpolation field for TROP [m] IN="TROL" ON="TROL" 
#endif
  common /row/ spotrow(ilg) !< Fraction of paleo lake bed soils [dimensionless] IN="SPOT" ON="SPOT"
  common /row/ st01row(ilg) !< Fraction of soil type 1 [dimensionless] IN="ST01" ON="ST01"
  common /row/ st02row(ilg) !< Fraction of medium grain soils [dimensionless] IN="ST02" ON="ST02"
  common /row/ st03row(ilg) !< Fraction of fine grain soils [dimensionless] IN="ST03" ON="ST03"
  common /row/ st04row(ilg) !< Fraction of coarse-medium grain soils [dimensionless] IN="ST04" ON="ST04"
  common /row/ st06row(ilg) !< Fraction of fine-medium grain soils [dimensionless] IN="ST06" ON="ST06"
  common /row/ st13row(ilg) !< Fraction of Asian taklimakan soil [dimensionless] IN="ST13" ON="ST13"
  common /row/ st14row(ilg) !< Fraction of Asian loess soils [dimensionless] IN="ST14" ON="ST14"
  common /row/ st15row(ilg) !< Fraction of Gobi desert soils [dimensionless] IN="ST15" ON="ST15"
  common /row/ st16row(ilg) !< Fraction of Asian desert and sandland soils [dimensionless] IN="ST16" ON="ST16"
  common /row/ st17row(ilg) !< Fraction of Asian mixed soils [dimensionless] IN="ST17" ON="ST17"
  common /row/ suz0row(ilg) !< Aerodynamic surface roughness length [cm] ON="SUZ0"
  common /row/ suz0rol(ilg) !< Mid-month target aerodynamic surface roughness length [cm] IN="UZ0L" ON="UZ0L"
  common /row/ pdsfrow(ilg) !< Climatological potential dust areal fraction [dimensionless] ON="PDSF"
  common /row/ pdsfrol(ilg) !< Climatological mid-month target potential dust areal fraction [dimensionless] IN="PDSL" ON="PDSL"
#ifdef rad_flux_profs
  ! Note that for vertical profiles
  ! Level 1 is the top of atmosphere
  ! Level 2 is the top of the model
  ! Level ILEV+2 is the surface
  common /row/ fsaurow (ilg,ilev+2) !< Average upward all-sky shortwave flux profile over save period [W/m2] ON="FSAU"
  common /row/ fsadrow (ilg,ilev+2) !< Average downward all-sky shortwave flux profile over save period [W/m2] ON="FSAD"
  common /row/ flaurow (ilg,ilev+2) !< Average upward all-sky longwave flux profile over save period [W/m2] ON="FLAU"
  common /row/ fladrow (ilg,ilev+2) !< Average downward all-sky longwave flux profile over save period [W/m2] ON="FLAD"
  common /row/ fscurow (ilg,ilev+2) !< Average upward clear-sky shortwave flux profile over save period [W/m2] ON="FSCU"
  common /row/ fscdrow (ilg,ilev+2) !< Average downward clear-sky shortwave flux profile over save period [W/m2] ON="FSCD"
  common /row/ flcurow (ilg,ilev+2) !< Average upward clear-sky longwave flux profile over save period [W/m2] ON="FLCU"
  common /row/ flcdrow (ilg,ilev+2) !< Average downward clear-sky longwave flux profile over save period [W/m2] ON="FLCD"
#endif
  common /row/ fsaurol (ilg,ilev+2) !< Instantaneous upward all-sky shortwave flux profile [W/m2] ON="SAUL"
  common /row/ fsadrol (ilg,ilev+2) !< Instantaneous downward all-sky shortwave flux profile [W/m2] ON="SADL"
  common /row/ flaurol (ilg,ilev+2) !< Instantaneous upward all-sky longwave flux profile [W/m2] ON="LAUL"
  common /row/ fladrol (ilg,ilev+2) !< Instantaneous downward all-sky longwave flux profile [W/m2] ON="LADL"
  common /row/ fscurol (ilg,ilev+2) !< Instantaneous upward clear-sky shortwave flux profile [W/m2] ON="SCUL"
  common /row/ fscdrol (ilg,ilev+2) !< Instantaneous downward clear-sky shortwave flux profile [W/m2] ON="SCDL"
  common /row/ flcurol (ilg,ilev+2) !< Instantaneous upward clear-sky longwave flux profile [W/m2] ON="LCUL"
  common /row/ flcdrol (ilg,ilev+2) !< Instantaneous downward clear-sky longwave flux profile [W/m2] ON="LCDL"

#if defined radforce

  common /row/ fsaurow_r (ilg,ilev+2,nrfp) !< Average upward all-sky shortwave flux profile over save interval [W/m2] ON="SAUx"
  common /row/ fsadrow_r (ilg,ilev+2,nrfp) !< Average downward all-sky shortwave flux profile over save interval [W/m2] ON="SADx"
  common /row/ flaurow_r (ilg,ilev+2,nrfp) !< Average upward all-sky longwave flux profile over save interval [W/m2] ON="LAUx"
  common /row/ fladrow_r (ilg,ilev+2,nrfp) !< Average downward all-sky longwave flux profile over save interval [W/m2] ON="LADx"
  common /row/ fscurow_r (ilg,ilev+2,nrfp) !< Average upward clear-sky shortwave flux profile over save interval [W/m2] ON="SCUx"
  common /row/ fscdrow_r (ilg,ilev+2,nrfp) !< Average downward clear-sky shortwave flux profile over save interval [W/m2] ON="SCDx"
  common /row/ flcurow_r (ilg,ilev+2,nrfp) !< Average upward clear-sky longwave flux profile over save interval [W/m2] ON="LCUx"
  common /row/ flcdrow_r (ilg,ilev+2,nrfp) !< Average downward clear-sky longwave flux profile over save interval [W/m2] ON="LCDx"
  common /row/ fsaurol_r (ilg,ilev+2,nrfp) !< Instantaneous upward all-sky shortwave flux profile [W/m2] ON="RF1x"
  common /row/ fsadrol_r (ilg,ilev+2,nrfp) !< Instantaneous downward all-sky shortwave flux profile [W/m2] ON="RF2x"
  common /row/ flaurol_r (ilg,ilev+2,nrfp) !< Instantaneous upward all-sky longwave flux profile [W/m2] ON="RF3x"
  common /row/ fladrol_r (ilg,ilev+2,nrfp) !< Instantaneous downward all-sky longwave flux profile [W/m2] ON="RF4x"
  common /row/ fscurol_r (ilg,ilev+2,nrfp) !< Instantaneous upward clear-sky shortwave flux profile [W/m2] ON="RF5x"
  common /row/ fscdrol_r (ilg,ilev+2,nrfp) !< Instantaneous downward clear-sky shortwave flux profile [W/m2] ON="RF6x"
  common /row/ flcurol_r (ilg,ilev+2,nrfp) !< Instantaneous upward clear-sky longwave flux profile [W/m2] ON="RF7x"
  common /row/ flcdrol_r (ilg,ilev+2,nrfp) !< Instantaneous downward clear-sky longwave flux profile [W/m2] ON="RF8x"

  common /row/ rdtrow_r  (ilg,ilev,nrfp) !< Adjustment of stratospheric temperature for radiative forcing calculations at current timestep [K] ON=" DTx"
  common /row/ rdtrol_r  (ilg,ilev,nrfp) !< Adjustment of stratospheric temperature for radiative forcing calculations at next timestep [K] ON="DTLx"
  common /row/ rdtrom_r  (ilg,ilev,nrfp) !< Adjustment of stratospheric temperature for radiative forcing calculations at previous timestep [K] ON="DTMx"
  common /row/ hrsrow_r  (ilg,ilev,nrfp) !< HRS  from diagnostic radiative transfer calculation [K/sec] ON="HRSx"
  common /row/ hrlrow_r  (ilg,ilev,nrfp) !< HRL  from diagnostic radiative transfer calculation [K/sec] ON="HRLx"
  common /row/ hrscrow_r (ilg,ilev,nrfp) !< HRSC from diagnostic radiative transfer calculation [K/sec] ON="HSCx"
  common /row/ hrlcrow_r (ilg,ilev,nrfp) !< HRLC from diagnostic radiative transfer calculation [K/sec] ON="HLCx"

  common /row/ fsgrol_r  (ilg,nrfp) !< FSG  from diagnostic radiative transfer calculation [W/m2] ON="FSGx"
  common /row/ csbrol_r  (ilg,nrfp) !< CSB  from diagnostic radiative transfer calculation [W/m2] ON="FCSx"
  common /row/ fssrol_r  (ilg,nrfp) !< FSS  from diagnostic radiative transfer calculation [W/m2] ON="FSSx"
  common /row/ fsscrol_r (ilg,nrfp) !< FSSC from diagnostic radiative transfer calculation [W/m2] ON="FSCx"
  common /row/ clbrol_r  (ilg,nrfp) !< CLB  from diagnostic radiative transfer calculation [W/m2] ON="FCLx"
  common /row/ flgrol_r  (ilg,nrfp) !< FLG  from diagnostic radiative transfer calculation [W/m2] ON="FLGx"
  common /row/ fdlrol_r  (ilg,nrfp) !< FDL  from diagnostic radiative transfer calculation [W/m2] ON="FDLx"
  common /row/ fdlcrol_r (ilg,nrfp) !< FDLC from diagnostic radiative transfer calculation [W/m2] ON="FLCx"
  common /row/ fsrrol_r  (ilg,nrfp) !< FSR  from diagnostic radiative transfer calculation [W/m2] ON="FSRx"
  common /row/ fsrcrol_r (ilg,nrfp) !< FSRC from diagnostic radiative transfer calculation [W/m2] ON="FRCx"
  common /row/ fsorol_r  (ilg,nrfp) !< FSO  from diagnostic radiative transfer calculation [W/m2] ON="FSOx"
  common /row/ olrrol_r  (ilg,nrfp) !< OLR  from diagnostic radiative transfer calculation [W/m2] ON="OLRx"
  common /row/ olrcrol_r (ilg,nrfp) !< OLRC from diagnostic radiative transfer calculation [W/m2] ON="OLCx"
  common /row/ fslorol_r (ilg,nrfp) !< FSLO from diagnostic radiative transfer calculation [W/m2] ON="FSLx"

  common /row/ csbrot_r  (ilg,im,nrfp) !< CSBT from diagnostic radiative transfer calculation [W/m2] ON="TCSx"
  common /row/ clbrot_r  (ilg,im,nrfp) !< CLBT from diagnostic radiative transfer calculation [W/m2] ON="TCLx"
  common /row/ fsgrot_r  (ilg,im,nrfp) !< FSGT from diagnostic radiative transfer calculation [W/m2] ON="TASx"
  common /row/ flgrot_r  (ilg,im,nrfp) !< FLGT from diagnostic radiative transfer calculation [W/m2] ON="TALx"
  common /row/ kthrol    (ilg) !< Model level closest to the tropopause [dimensionless] ON="KTHL"
#endif
#if defined tprhs
  common /row/ ttprow (ilg,ilev) !< Total physics temperature tendency [K/sec] ON=" TTP"
#endif
#if defined qprhs
  common /row/ qtprow (ilg,ilev) !< Total physics moisture tendency [Kg/(m2-sec)] ON=" QTP"
#endif
#if defined uprhs
  common /row/ utprow (ilg,ilev) !< Total zonal wind tendency [m/sec2] ON=" UTP"
#endif
#if defined vprhs
  common /row/ vtprow (ilg,ilev) !< Total meridional wind tendency [m/sec2] ON=" VTP"
#endif
#if defined qconsav
  common /row/ qaddrow(ilg,2) !< Mean and variance of vertical integral of physics moisture sources/sinks [Kg/(m2-sec)] ON="QADD"
  common /row/ qtphrow(ilg,2) !< Mean and variance of vertical integral of moisture conservation [Kg/(m2-sec)] ON="QTPH"
  common /row/ qtpfrow(ilg,ilev) !< Specific humidity due to hole-filling [(Kg/Kg)/sec] ON="QTPF"
#endif
#if defined tprhsc
  common /row/ ttpcrow(ilg,ilev) !< Physics temperature tendency due to deep convection [K/sec] ON="TTPC"
  common /row/ ttpkrow(ilg,ilev) !< Physics temperature tendency due to frictional heating [K/sec] ON="TTPK"
  common /row/ ttpmrow(ilg,ilev) !< Physics temperature tendency due to shallow mixing [K/sec] ON="TTPM"
  common /row/ ttpnrow(ilg,ilev) !< Physics temperature tendency due to dry convective adjustment [K/sec] ON="TTPN"
  common /row/ ttpprow(ilg,ilev) !< Physics temperature tendency due to large-scale condensation [K/sec] ON="TTPP"
  common /row/ ttpvrow(ilg,ilev) !< Physics temperature tendency due to vertical diffusion [K/sec] ON="TTPV"
#endif
#if (defined (tprhsc) || defined (radforce))
  common /row/ ttplrow(ilg,ilev) !< Physics temperature tendency due to all-sky thermal radiation heating [K/sec] ON="TTPL"
  common /row/ ttpsrow(ilg,ilev) !< Physics temperature tendency due to all-sky solar radiation heating [K/sec] ON="TTPS"
  common /row/ ttscrow(ilg,ilev) !< Physics temperature tendency due to clear-sky solar radiation heating [K/sec] ON="TTSC"
  common /row/ ttlcrow(ilg,ilev) !< Physics temperature tendency due to clear-sky thermal radiation heating [K/sec] ON="TTLC"
#endif
#if defined qprhsc
  common /row/ qtpcrow(ilg,ilev) !< Physics specific humidity tendency due to deep convection [(Kg/Kg)/sec] ON="QTPC"
  common /row/ qtpmrow(ilg,ilev) !< Physics specific humidity tendency due to shallow mixing [(Kg/Kg)/sec] ON="QTPM"
  common /row/ qtpprow(ilg,ilev) !< Physics specific humidity tendency due to large- scale precipitation [(Kg/Kg)/sec] ON="QTPP"
  common /row/ qtpvrow(ilg,ilev) !< Physics specific humidity tendency due to vertical diffusion [(Kg/Kg)/sec] ON="QTPV"
#endif
#if defined uprhsc
  common /row/ utpcrow(ilg,ilev) !< Physics u-wind tendency due to deep convection [m/sec2] ON="UTPC"
  common /row/ utpgrow(ilg,ilev) !< Physics u-wind tendency due to orographic gravity wave drag [m/sec2] ON="UTPG"
  common /row/ utpnrow(ilg,ilev) !< Physics u-wind tendency due to non-orographic gravity wave drag [m/sec2] ON="UTPN"
  common /row/ utpsrow(ilg,ilev) !< Physics u-wind tendency due to roof-drag and/or sponge [m/sec2] ON="UTPS"
  common /row/ utpvrow(ilg,ilev) !< Physics u-wind tendency due to vertical diffusion [m/sec2] ON="UTPV"
#endif
#if defined vprhsc
  common /row/ vtpcrow(ilg,ilev) !< Physics v-wind tendency due to deep convection [m/sec2] ON="VTPC"
  common /row/ vtpgrow(ilg,ilev) !< Physics v-wind tendency due to orographic gravity wave drag [m/sec2] ON="VTPG"
  common /row/ vtpnrow(ilg,ilev) !< Physics v-wind tendency due to non-orographic gravity wave drag [m/sec2] ON="VTPN"
  common /row/ vtpsrow(ilg,ilev) !< Physics v-wind tendency due to roof-drag and/or sponge [m/sec2] ON="VTPS"
  common /row/ vtpvrow(ilg,ilev) !< Physics v-wind tendency due to vertical diffusion [m/sec2] ON="VTPV"
#endif
#if defined xconsav
  common /row/ xaddrow(ilg,2,ntrac) !< Mean and variance of vertical integral of physics tracer sources/sinks [Kg/(m2-sec)] ON="PAxx"
  common /row/ xtphrow(ilg,2,ntrac) !< Mean and variance of vertical integral of tracer conservation [kg/(m2-sec)] ON="PHxx"
  common /row/ xtpfrow(ilg,ilev,ntrac) !< Physics tracer tendency due to hole fillling [sec-1] ON="PFxx"
#endif
#if defined xprhs
  common /row/ xtprow (ilg,ilev,ntrac) !< Total physics tracer tendency [sec-1] ON="PTxx"
#endif
#if defined xprhsc
  common /row/ xtpcrow(ilg,ilev,ntrac) !< Physics tracer tendency due to deep convection [sec-1] ON="PCxx"
  common /row/ xtpmrow(ilg,ilev,ntrac) !< Physics tracer tendency due to shallow mixing [sec-1] ON="PMxx"
  common /row/ xtpprow(ilg,ilev,ntrac) !< Physics tracer tendency due to large-scale condensation [sec-1] ON="PPxx"
  common /row/ xtpvrow(ilg,ilev,ntrac) !< Physics tracer tendency due to vertical diffusion [sec-1] ON="PVxx"
#endif
#if defined xtraconv
  common /row/ bcdrow (ilg) !< LCL for deep convection [Pa] ON=" BCD"
  common /row/ bcsrow (ilg) !< LCL for shallow convection [Pa] ON=" BCS"
  common /row/ caperow(ilg) !< Convective Available Potential Energy [J/Kg] ON="CAPE"
  common /row/ cdcbrow(ilg) !< Counter for calculation of BCD and TCD (ie number of times a cloud has occurred since the last saving of results) [dimensionless] ON="CDCB"
  common /row/ cinhrow(ilg) !< Convective Inhibition factor [J/Kg] ON="CINH"
  common /row/ cscbrow(ilg) !< Counter for calculation of BCS and TCS (ie number of times a cloud has occurred since the last saving of results) [dimensionless] ON="CSCB"
  common /row/ dmcrow (ilg,ilev) !< Net deep convective mass flux (up-down) [Kg/(m2-sec] ON=" DMC"
  common /row/ dmcdrow(ilg,ilev) !< Downward deep convective mass flux [Kg/(m2-sec] ON="DMCD"
  common /row/ dmcurow(ilg,ilev) !< Upward deep convective mass flux [Kg/(m2-sec] ON="DMCU"
  common /row/ smcrow (ilg,ilev) !< Net shallow convective mass flux (up-down) [Kg/(m2-sec] ON=" SMC"
  common /row/ tcdrow (ilg) !< Cloud top for deep convection [Pa] ON=" TCD"
  common /row/ tcsrow (ilg) !< Cloud top for shallow convection [Pa] ON=" TCS"
#endif
#if defined xtrachem
  real :: noxdrow

  common /row/ dd4row (ilg) !< SO2 dry deposition [KgS/(m2-sec)] ON=" DD4"
  common /row/ dox4row(ilg) !< Sulfate production in gas phase [KgS/(m2-sec)] ON="DOX4"
  common /row/ doxdrow(ilg) !< Daytime oxidation of DMS via OH radical [KgS/(m2-sec)] ON="DOXD"
  common /row/ esdrow (ilg) !< Mineral dust emissions [kg/(m2-sec)] ON=" ESD"
  common /row/ esfsrow(ilg) !< Sulfur surface emissions [KgS/(m2-sec)] ON="ESFS"
  common /row/ eaisrow(ilg) !< Sulfur aviation emissions [KgS/(m2-sec)] ON="EAIS"
  common /row/ estsrow(ilg) !< Sulfur stack emissions [KgS/(m2-sec)] ON="ESTS"
  common /row/ efisrow(ilg) !< Sulfur fire emissions [KgS/(m2-sec)] ON="EFIS"
  common /row/ esfbrow(ilg) !< Black carbon surface emissions [KgC/(m2-sec)] ON="ESFB"
  common /row/ eaibrow(ilg) !< Black carbon aviation emissions [KgC/(m2-sec)] ON="EAIB"
  common /row/ estbrow(ilg) !< Black carbon stack emissions [KgC/(m2-sec)] ON="ESTB"
  common /row/ efibrow(ilg) !< Black carbon fire emissions [KgC/(m2-sec)] ON="EFIB"
  common /row/ esforow(ilg) !< Organic carbon surface emissions [KgC/(m2-sec)] ON="ESFO"
  common /row/ eaiorow(ilg) !< Organic carbon aviation emissions [KgC/(m2-sec)] ON="EAIO"
  common /row/ estorow(ilg) !< Organic carbon stack emissions [KgC/(m2-sec)] ON="ESTO"
  common /row/ efiorow(ilg) !< Organic carbon fire emissions [KgC/(m2-sec)] ON="EFIO"
  common /row/ edslrow(ilg) !< DMS emissions from land sources [KgS/(m2-sec)] ON="EDSL"
  common /row/ edsorow(ilg) !< DMS emissions from marine sources [KgS/(m2-sec)] ON="EDSO"
  common /row/ esvcrow(ilg) !< Sulfur continuous volcanic emissions [KgS/(m2-sec)] ON="ESVC"
  common /row/ esverow(ilg) !< Sulfur eruptive volcanic emissions [KgS/(m2-sec)] ON="ESVE"
  common /row/ noxdrow(ilg) !< Nightime oxidation of DMS via NO3 radical [KgS/(m2-sec)] ON="NOXD"
  common /row/ wdd4row(ilg) !< SO2 wet removal due to deep convection [KgS/(m2-sec)] ON="WDD4"
  common /row/ wdl4row(ilg) !< SO2 wet removal due to stratiform clouds [KgS/(m2-sec)] ON="WDL4"
  common /row/ wds4row(ilg) !< SO2 wet removal due to shallow convection [KgS/(m2-sec)] ON="WDS4"
#ifndef pla
  common /row/ dddrow (ilg) !< Mineral dust dry deposition [Kg/(m2-sec)] ON=" DDD"
  common /row/ ddbrow (ilg) !< Black carbon dry deposition [Kg/(m2-sec)] ON=" DDB"
  common /row/ ddorow (ilg) !< Organic carbon dry deposition [KgC/(m2-sec)] ON=" DDO"
  common /row/ ddsrow (ilg) !< Sea salt dry deposition [Kg/(m2-sec)] ON=" DDS"
  common /row/ wdldrow(ilg) !< Mineral dust wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDLD"
  common /row/ wdlbrow(ilg) !< Black carbon wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDLB"
  common /row/ wdlorow(ilg) !< Organic carbon wet removal due to stratiform clouds [KgC/(m2-sec)] ON="WDLO"
  common /row/ wdlsrow(ilg) !< Sea salt wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDLS"
  common /row/ wdddrow(ilg) !< Mineral dust wet removal due to deep convection [Kg/(m2-sec)] ON="WDDD"
  common /row/ wddbrow(ilg) !< Black carbon wet removal due to deep convection [Kg/(m2-sec)] ON="WDDB"
  common /row/ wddorow(ilg) !< Organic carbon wet removal due to deep convection [KgC/(m2-sec)] ON="WDDO"
  common /row/ wddsrow(ilg) !< Sea salt wet removal due to deep convection [Kg/(m2-sec)] ON="WDDS"
  common /row/ wdsdrow(ilg) !< Mineral dust wet removal due to shallow convection [Kg/(m2-sec)] ON="WDSD"
  common /row/ wdsbrow(ilg) !< Black carbon wet removal due to shallow convection [Kg/(m2-sec)] ON="WDSB"
  common /row/ wdsorow(ilg) !< Organic carbon wet removal due to shallow convection [KgC/(m2-sec)] ON="WDSO"
  common /row/ wdssrow(ilg) !< Sea salt wet removal due to shallow convection [Kg/(m2-sec) ON="WDSS"
  common /row/ dd6row (ilg) !< Sulfate dry removal [Kg/(m2-sec)] ON=" DD6"
  common /row/ phdrow (ilg,ilev) !< PH of cloud water for deep convective clouds [dimensionless] ON=" PHD"
  common /row/ phlrow (ilg,ilev) !< PH of cloud water for large-scale clouds [dimensionless] ON=" PHL"
  common /row/ phsrow (ilg,ilev) !< PH of cloud water for shallow convective clouds [dimensionless] ON=" PHS"
  common /row/ sdhprow(ilg) !< Sulfate production in deep convection due to hydrogen peroxide [Kg/(m2-sec)] ON="SDHP"
  common /row/ sdo3row(ilg) !< Sulfate production in deep convection due to ozone [Kg/(m2-sec)] ON="SDO3"
  common /row/ slhprow(ilg) !< Sulfate production in stratiform clouds due to hydrogen peroxide [Kg/(m2-sec)] ON="SLHP"
  common /row/ slo3row(ilg) !< Sulfate production in stratiform clouds due to ozone [Kg/(m2-sec)] ON="SLO3"
  common /row/ sshprow(ilg) !< Sulfate production in shallow convection due to hydrogen peroxide [Kg/(m2-sec)] ON="SSHP"
  common /row/ sso3row(ilg) !< Sulfate production in shallow convection due to ozone [Kg/(m2-sec)] ON="SSO3"
  common /row/ wdd6row(ilg) !< Sulfate wet removal due to deep convection [Kg/(m2-sec)] ON="WDD6"
  common /row/ wdl6row(ilg) !< Sulfate wet removal due to stratiform clouds [Kg/(m2-sec)] ON="WDL6"
  common /row/ wds6row(ilg) !< Sulfate wet removal due to shallow convection [Kg/(m2-sec)] ON="WDS6"
#endif
#endif
#if (defined(pla) && defined(pam))
  common /row/ ssldrow (ilg,ilev) !< Description [units] ON="SSLD"
  common /row/ ressrow (ilg,ilev) !< Description [units] ON="RESS"
  common /row/ vessrow (ilg,ilev) !< Description [units] ON="VESS"
  common /row/ dsldrow (ilg,ilev) !< Description [units] ON="DSLD"
  common /row/ redsrow (ilg,ilev) !< Description [units] ON="REDS"
  common /row/ vedsrow (ilg,ilev) !< Description [units] ON="VEDS"
  common /row/ bcldrow (ilg,ilev) !< Description [units] ON="BCLD"
  common /row/ rebcrow (ilg,ilev) !< Description [units] ON="REBC"
  common /row/ vebcrow (ilg,ilev) !< Description [units] ON="VEBC"
  common /row/ ocldrow (ilg,ilev) !< Description [units] ON="OCLD"
  common /row/ reocrow (ilg,ilev) !< Description [units] ON="REOC"
  common /row/ veocrow (ilg,ilev) !< Description [units] ON="VEOC"
  common /row/ amldrow (ilg,ilev) !< Description [units] ON="AMLD"
  common /row/ reamrow (ilg,ilev) !< Description [units] ON="REAM"
  common /row/ veamrow (ilg,ilev) !< Description [units] ON="VEAM"
  common /row/ fr1row  (ilg,ilev) !< Description [units] ON=" FR1"
  common /row/ fr2row  (ilg,ilev) !< Description [units] ON=" FR2"
  common /row/ zcdnrow (ilg,ilev) !< Description [units] ON="ZCDN"
  common /row/ bcicrow (ilg,ilev) !< Description [units] ON="BCIC"
  common /row/ oednrow (ilg,ilev,kextt) !< Description [units] ON="OExx"
  common /row/ oercrow (ilg,ilev,kextt) !< Description [units] ON="OExx"
  common /row/ oidnrow (ilg,ilev) !< Description [units] ON="OI01"
  common /row/ oircrow (ilg,ilev) !< Description [units] ON="OI02"
  common /row/ svvbrow (ilg,ilev) !< Description [units] ON="S100"
  common /row/ psvvrow (ilg,ilev) !< Description [units] ON="S101"
  common /row/ svmbrow (ilg,ilev,nrmfld) !< Description [units] ON="S2xx"
  common /row/ svcbrow (ilg,ilev,nrmfld) !< Description [units] ON="S3xx"
  common /row/ pnvbrow (ilg,ilev,isaintt) !< Description [units] ON="P1xx"
  common /row/ pnmbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="P3xx"
  common /row/ pncbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="P4xx"
  common /row/ psvbrow (ilg,ilev,isaintt,kintt) !< Description [units] ON="P2xx"
  common /row/ psmbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="P5xx"
  common /row/ pscbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="P6xx"
  common /row/ qnvbrow (ilg,ilev,isaintt) !< Description [units] ON="Q1xx"
  common /row/ qnmbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="Q3xx"
  common /row/ qncbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="Q4xx"
  common /row/ qsvbrow (ilg,ilev,isaintt,kintt) !< Description [units] ON="Q2xx"
  common /row/ qsmbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="Q5xx"
  common /row/ qscbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="Q6xx"
  common /row/ qgvbrow (ilg,ilev) !< Description [units] ON="G100"
  common /row/ qgmbrow (ilg,ilev,nrmfld) !< Description [units] ON="G2xx"
  common /row/ qgcbrow (ilg,ilev,nrmfld) !< Description [units] ON="G3xx"
  common /row/ qdvbrow (ilg,ilev) !< Description [units] ON="D100"
  common /row/ qdmbrow (ilg,ilev,nrmfld) !< Description [units] ON="D2xx"
  common /row/ qdcbrow (ilg,ilev,nrmfld) !< Description [units] ON="D3xx"
  common /row/ onvbrow (ilg,ilev,isaintt) !< Description [units] ON="O1xx"
  common /row/ onmbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="O3xx"
  common /row/ oncbrow (ilg,ilev,isaintt,nrmfld) !< Description [units] ON="O4xx"
  common /row/ osvbrow (ilg,ilev,isaintt,kintt) !< Description [units] ON="O6xx"
  common /row/ osmbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="O5xx"
  common /row/ oscbrow (ilg,ilev,isaintt,kintt,nrmfld) !< Description [units] ON="O6xx"
  common /row/ ogvbrow (ilg,ilev) !< Description [units] ON="H100"
  common /row/ ogmbrow (ilg,ilev,nrmfld) !< Description [units] ON="H2xx"
  common /row/ ogcbrow (ilg,ilev,nrmfld) !< Description [units] ON="H3xx"
  common /row/ devbrow (ilg,ilev,kextt) !< Description [units] ON="DEVB"
  common /row/ pdevrow (ilg,ilev,kextt) !< Description [units] ON="PDEV"
  common /row/ dembrow (ilg,ilev,kextt,nrmfld) !< Description [units] ON="Dxxx"
  common /row/ decbrow (ilg,ilev,kextt,nrmfld) !< Description [units] ON="Dxxx"
  common /row/ divbrow (ilg,ilev) !< Description [units] ON="DIVB"
  common /row/ pdivrow (ilg,ilev) !< Description [units] ON="PDIV"
  common /row/ dimbrow (ilg,ilev,nrmfld) !< Description [units] ON="Dxxx"
  common /row/ dicbrow (ilg,ilev,nrmfld) !< Description [units] ON="Dxxx"
  common /row/ revbrow (ilg,ilev,kextt) !< Description [units] ON="Rxxx"
  common /row/ prevrow (ilg,ilev,kextt) !< Description [units] ON="Rxxx"
  common /row/ rembrow (ilg,ilev,kextt,nrmfld) !< Description [units] ON="Rxxx"
  common /row/ recbrow (ilg,ilev,kextt,nrmfld) !< Description [units] ON="Rxxx"
  common /row/ rivbrow (ilg,ilev) !< Description [units] ON="RIVB"
  common /row/ privrow (ilg,ilev) !< Description [units] ON="PRIV"
  common /row/ rimbrow (ilg,ilev,nrmfld) !< Description [units] ON="Rxxx"
  common /row/ ricbrow (ilg,ilev,nrmfld) !< Description [units] ON="Rxxx"
  common /row/ sulirow (ilg,ilev) !< Description [units] ON="SULI"
  common /row/ rsuirow (ilg,ilev) !< Description [units] ON="RSUI"
  common /row/ vsuirow (ilg,ilev) !< Description [units] ON="VSUI"
  common /row/ f1surow (ilg,ilev) !< Description [units] ON="F1SU"
  common /row/ f2surow (ilg,ilev) !< Description [units] ON="F2SU"
  common /row/ bclirow (ilg,ilev) !< Description [units] ON="BCLI"
  common /row/ rbcirow (ilg,ilev) !< Description [units] ON="RBCI"
  common /row/ vbcirow (ilg,ilev) !< Description [units] ON="VBCI"
  common /row/ f1bcrow (ilg,ilev) !< Description [units] ON="F1BC"
  common /row/ f2bcrow (ilg,ilev) !< Description [units] ON="F2BC"
  common /row/ oclirow (ilg,ilev) !< Description [units] ON="OCLI"
  common /row/ rocirow (ilg,ilev) !< Description [units] ON="ROCI"
  common /row/ vocirow (ilg,ilev) !< Description [units] ON="VOCI"
  common /row/ f1ocrow (ilg,ilev) !< Description [units] ON="F1OC"
  common /row/ f2ocrow (ilg,ilev) !< Description [units] ON="F2OC"
#if defined (xtrapla1)
  common /row/ sncnrow (ilg,ilev) !< Description [units] ON="SNCN"
  common /row/ ssunrow (ilg,ilev) !< Description [units] ON="SSUN"
  common /row/ scndrow (ilg,ilev) !< Description [units] ON="SCND"
  common /row/ sgsprow (ilg,ilev) !< Description [units] ON="SGSP"
  common /row/ ccnrow  (ilg,ilev) !< Description [units] ON=" CCN"
  common /row/ cc02row (ilg,ilev) !< Description [units] ON="CC02"
  common /row/ cc04row (ilg,ilev) !< Description [units] ON="CC04"
  common /row/ cc08row (ilg,ilev) !< Description [units] ON="CC08"
  common /row/ cc16row (ilg,ilev) !< Description [units] ON="CC16"
  common /row/ ccnerow (ilg,ilev) !< Description [units] ON="CCNE"
  common /row/ acasrow (ilg,ilev) !< Description [units] ON="ACAS"
  common /row/ acoarow (ilg,ilev) !< Description [units] ON="ACOA"
  common /row/ acbcrow (ilg,ilev) !< Description [units] ON="ACBC"
  common /row/ acssrow (ilg,ilev) !< Description [units] ON="ACSS"
  common /row/ acmdrow (ilg,ilev) !< Description [units] ON="ACMD"
  common /row/ ntrow   (ilg,ilev) !< Description [units] ON=" N00"
  common /row/ n20row  (ilg,ilev) !< Description [units] ON=" N20"
  common /row/ n50row  (ilg,ilev) !< Description [units] ON=" N50"
  common /row/ n100row (ilg,ilev) !< Description [units] ON="N100"
  common /row/ n200row (ilg,ilev) !< Description [units] ON="N200"
  common /row/ wtrow   (ilg,ilev) !< Description [units] ON=" W00"
  common /row/ w20row  (ilg,ilev) !< Description [units] ON=" W20"
  common /row/ w50row  (ilg,ilev) !< Description [units] ON=" W50"
  common /row/ w100row (ilg,ilev) !< Description [units] ON="W100"
  common /row/ w200row (ilg,ilev) !< Description [units] ON="W200"
  common /row/ rcrirow (ilg,ilev) !< Description [units] ON="RCRI"
  common /row/ supsrow (ilg,ilev) !< Description [units] ON="SUPS"
  common /row/ henrrow (ilg,ilev) !< Description [units] ON="HENR"
  common /row/ o3frrow (ilg,ilev) !< Description [units] ON="O3FR"
  common /row/ h2o2frrow(ilg,ilev) !< Description [units] ON="HPFR"
  common /row/ wparrow (ilg,ilev) !< Description [units] ON="WPAR"
  common /row/ pm25row (ilg,ilev) !< Description [units] ON="PM25"
  common /row/ pm10row (ilg,ilev) !< Description [units] ON="PM10"
  common /row/ dm25row (ilg,ilev) !< Description [units] ON="DM25"
  common /row/ dm10row (ilg,ilev) !< Description [units] ON="DM10"
  common /row/ vncnrow (ilg) !< Description [units] ON="VNCN"
  common /row/ vasnrow (ilg) !< Description [units] ON="VASN"
  common /row/ vscdrow (ilg) !< Description [units] ON="VSCD"
  common /row/ vgsprow (ilg) !< Description [units] ON="VGSP"
  common /row/ voaerow (ilg) !< Description [units] ON="VOAE"
  common /row/ vbcerow (ilg) !< Description [units] ON="VBCE"
  common /row/ vaserow (ilg) !< Description [units] ON="VASE"
  common /row/ vmderow (ilg) !< Description [units] ON="VMDE"
  common /row/ vsserow (ilg) !< Description [units] ON="VSSE"
  common /row/ voawrow (ilg) !< Description [units] ON="VOAW"
  common /row/ vbcwrow (ilg) !< Description [units] ON="VBCW"
  common /row/ vaswrow (ilg) !< Description [units] ON="VASW"
  common /row/ vmdwrow (ilg) !< Description [units] ON="VMDW"
  common /row/ vsswrow (ilg) !< Description [units] ON="VSSW"
  common /row/ voadrow (ilg) !< Description [units] ON="VOAD"
  common /row/ vbcdrow (ilg) !< Description [units] ON="VBCD"
  common /row/ vasdrow (ilg) !< Description [units] ON="VASD"
  common /row/ vmddrow (ilg) !< Description [units] ON="VMDD"
  common /row/ vssdrow (ilg) !< Description [units] ON="VSSD"
  common /row/ voagrow (ilg) !< Description [units] ON="VOAG"
  common /row/ vbcgrow (ilg) !< Description [units] ON="VBCG"
  common /row/ vasgrow (ilg) !< Description [units] ON="VASG"
  common /row/ vmdgrow (ilg) !< Description [units] ON="VMDG"
  common /row/ vssgrow (ilg) !< Description [units] ON="VSSG"
  common /row/ voacrow (ilg) !< Description [units] ON="VOAC"
  common /row/ vbccrow (ilg) !< Description [units] ON="VBCC"
  common /row/ vascrow (ilg) !< Description [units] ON="VASC"
  common /row/ vmdcrow (ilg) !< Description [units] ON="VMDC"
  common /row/ vsscrow (ilg) !< Description [units] ON="VSSC"
  common /row/ vasirow (ilg) !< Description [units] ON="VASI"
  common /row/ vas1row (ilg) !< Description [units] ON="VAS1"
  common /row/ vas2row (ilg) !< Description [units] ON="VAS2"
  common /row/ vas3row (ilg) !< Description [units] ON="VAS3"
  common /row/ vccnrow (ilg) !< Description [units] ON="VCCN"
  common /row/ vcnerow (ilg) !< Description [units] ON="VCNE"
#endif
#if defined (xtrapla2)
  common /row/ cornrow (ilg,ilev) !< Description [units] ON="CORN"
  common /row/ cormrow (ilg,ilev) !< Description [units] ON="CORM"
  common /row/ rsn1row (ilg,ilev) !< Description [units] ON="RSN1"
  common /row/ rsm1row (ilg,ilev) !< Description [units] ON="RSM1"
  common /row/ rsn2row (ilg,ilev) !< Description [units] ON="RSN2"
  common /row/ rsm2row (ilg,ilev) !< Description [units] ON="RSM2"
  common /row/ rsn3row (ilg,ilev) !< Description [units] ON="RSN3"
  common /row/ rsm3row (ilg,ilev) !< Description [units] ON="RSM3"
  common /row/ sdnurow (ilg,ilev,isdnum) !< Description [units] ON="SNxx"
  common /row/ sdmarow (ilg,ilev,isdnum) !< Description [units] ON="SMxx"
  common /row/ sdacrow (ilg,ilev,isdnum) !< Description [units] ON="SAxx"
  common /row/ sdcorow (ilg,ilev,isdnum) !< Description [units] ON="SCxx"
  common /row/ sssnrow (ilg,ilev,isdnum) !< Description [units] ON="N1xx"
  common /row/ smdnrow (ilg,ilev,isdnum) !< Description [units] ON="N2xx"
  common /row/ sianrow (ilg,ilev,isdnum) !< Description [units] ON="N3xx"
  common /row/ sssmrow (ilg,ilev,isdnum) !< Description [units] ON="M1xx"
  common /row/ smdmrow (ilg,ilev,isdnum) !< Description [units] ON="M2xx"
  common /row/ sewmrow (ilg,ilev,isdnum) !< Description [units] ON="M3xx"
  common /row/ ssumrow (ilg,ilev,isdnum) !< Description [units] ON="M4xx"
  common /row/ socmrow (ilg,ilev,isdnum) !< Description [units] ON="M5xx"
  common /row/ sbcmrow (ilg,ilev,isdnum) !< Description [units] ON="M6xx"
  common /row/ siwmrow (ilg,ilev,isdnum) !< Description [units] ON="M7xx"
  common /row/ sdvlrow (ilg,isdiag) !< Description [units] ON="SIxx"
  common /row/ vrn1row (ilg) !< Description [units] ON="VRN1"
  common /row/ vrm1row (ilg) !< Description [units] ON="VRM1"
  common /row/ vrn2row (ilg) !< Description [units] ON="VRN2"
  common /row/ vrm2row (ilg) !< Description [units] ON="VRM2"
  common /row/ vrn3row (ilg) !< Description [units] ON="VRN3"
  common /row/ vrm3row (ilg) !< Description [units] ON="VRM3"
  common /row/ defarow(ilg) !< Description [units] ON="DEFA"
  common /row/ defcrow(ilg) !< Description [units] ON="DEFC"
  common /row/ dmacrow(ilg,isdust) !< Description [units] ON="MAxx"
  common /row/ dmcorow(ilg,isdust) !< Description [units] ON="MCxx"
  common /row/ dnacrow(ilg,isdust) !< Description [units] ON="NAxx"
  common /row/ dncorow(ilg,isdust) !< Description [units] ON="NCxx"
  common /row/ defxrow(ilg,isdiag) !< Description [units] ON="EFxx"
  common /row/ defnrow(ilg,isdiag) !< Description [units] ON="ENxx"

  ! * NOT CURRENTLY USED FOR OUTPUT OR RESTART
  common /row/ tnssrow(ilg) !< total number for sea salt [units] ON="TNSS"
  common /row/ tnmdrow(ilg) !< total number for mineral dust [units] ON="TNMD"
  common /row/ tniarow(ilg) !< total number for internally mixed aerosol [units] ON="TNIA"
  common /row/ tmssrow(ilg) !< total number for sea salt [units] ON="TMSS"
  common /row/ tmmdrow(ilg) !< total mass for mineral dust [units] ON="TMMD"
  common /row/ tmocrow(ilg) !< total mass for organic carbon [units] ON="TMOC"
  common /row/ tmbcrow(ilg) !< total mass for black carbon [units] ON="TMBC"
  common /row/ tmsprow(ilg) !< total mass for annonia sulphate [units] ON="TMSP"
  common /row/ snssrow(ilg,isdnum) !< number size distribution for sea salt [units] ON="SNSS"
  common /row/ snmdrow(ilg,isdnum) !< number size distribution for mineral [units] ON="SNMD"
  common /row/ sniarow(ilg,isdnum) !< number size distribution for internally mixed aerosol [units] ON="SNIA"
  common /row/ smssrow(ilg,isdnum) !< mass size distribution for sea salt [units] ON="SMSS"
  common /row/ smmdrow(ilg,isdnum) !< mass size distribution for mineral dust [units] ON="SMMD"
  common /row/ smocrow(ilg,isdnum) !< mass size distribution for organic carbon [units] ON="SMOC"
  common /row/ smbcrow(ilg,isdnum) !< mass size distribution for black carbon [units] ON="SMOC"
  common /row/ smsprow(ilg,isdnum) !< mass size distribution for annonia sulphate [units] ON="SMSP"
  common /row/ siwhrow(ilg,isdnum) !< water for internally mixed aerosols [units] ON="SIWH"
  common /row/ sewhrow(ilg,isdnum) !< water for externally mixed aerosols [units] ON="SEWH"
#endif
#endif
#if defined xtrals
  real :: mltirow,mltsrow
  common /row/ aggrow (ilg,ilev) !< Aggregation of cloud ice to snow [(Kg/Kg)/sec] ON=" AGG"
  common /row/ autrow (ilg,ilev) !< Autoconversion of cloud liquid water to rain [(Kg/Kg)/sec] ON=" AUT"
  common /row/ cndrow (ilg,ilev) !< Condensation and evaporation [(Kg/Kg)/sec] ON=" CND"
  common /row/ deprow (ilg,ilev) !< Removal and sublimation [(Kg/Kg)/sec] ON=" DEP"
  common /row/ evprow (ilg,ilev) !< Evaporation of rain water (clear-sky) [(Kg/Kg)/sec] ON=" EVP"
  common /row/ frhrow (ilg,ilev) !< Homogeneous freezing(T ? 238.16) [(Kg/Kg)/sec] ON=" FRH"
  common /row/ frkrow (ilg,ilev) !< Stochastic/heterogeneous freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ON=" FRK"
  common /row/ frsrow (ilg,ilev) !< Contact freezing(238.16 ? T ? 273.16) [(Kg/Kg)/sec] ON=" FRS"
  common /row/ mltirow(ilg,ilev) !< Melting of cloud ice(T ? 273.16) [(Kg/Kg)/sec] ON="MLTI"
  common /row/ mltsrow(ilg,ilev) !< Melting of snow(T ? 273.16) [(Kg/Kg)/sec] ON="MLTS"
  common /row/ raclrow(ilg,ilev) !< Accretion of cloud water by rain [(Kg/Kg)/sec] ON="RACL"
  common /row/ rainrow(ilg,ilev) !< Rainfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ON="RAIN"
  common /row/ sacirow(ilg,ilev) !< Accretion of cloud ice by snow [(Kg/Kg)/sec] ON="SACI"
  common /row/ saclrow(ilg,ilev) !< Accretion of cloud water by snow [(Kg/Kg)/sec] ON="SACL"
  common /row/ snowrow(ilg,ilev) !< Snowfall rate from cloud microphysics (diagnostic) [Kg/(m2-sec)] ON="SNOW"
  common /row/ subrow (ilg,ilev) !< Sublimation of snow (T ? 275.16) [(Kg/Kg)/sec] ON=" SUB"
  common /row/ sedirow(ilg,ilev) !< Ice crystal sedimentation rate [(Kg/Kg)/sec] ON="SEDI"
  common /row/ rliqrow(ilg,ilev) !< Average effective radius of non-precipitating liquid cloud particles over save period [m] ON="RLIQ"
  common /row/ ricerow(ilg,ilev) !< Average effective radius of non-precipitating ice cloud particles over save period [m] ON="RICE"
  common /row/ rlncrow(ilg,ilev) !< Average liquid cloud droplet number concentration over save period [1/m^3] ON=" LNC"
  common /row/ cliqrow(ilg,ilev) !< Average liquid cloud amount over save period [fraction] ON="CLIQ"
  common /row/ cicerow(ilg,ilev) !< Average ice cloud amount [fraction] over save period ON="CICE"
  common /row/ rliqrol(ilg,ilev) !< Instantaneous effective radius of non-precipitating liquid cloud particles [m] ON="RLQL"
  common /row/ ricerol(ilg,ilev) !< Instantaneous effective radius of non-precipitating ice cloud particles [m] ON="RICL"
  common /row/ rlncrol(ilg,ilev) !< Instantaneous liquid cloud droplet number concentration [1/m^3] ON="LNCL"
  common /row/ cliqrol(ilg,ilev) !< Instantaneous liquid cloud amount [fraction] ON="CLQL"
  common /row/ cicerol(ilg,ilev) !< Instantaneous ice cloud amount [fraction] ON="CICL"

  common /row/ vaggrow(ilg) !< Vertical integral of AGG [Kg/(m2-sec)] ON="VAGG"
  common /row/ vautrow(ilg) !< Vertical integral of AUT [Kg/(m2-sec)] ON="VAUT"
  common /row/ vcndrow(ilg) !< Vertical integral of CND [Kg/(m2-sec)] ON="VCND"
  common /row/ vdeprow(ilg) !< Vertical integral of DEP [Kg/(m2-sec)] ON="VDEP"
  common /row/ vevprow(ilg) !< Vertical integral of EVP [Kg/(m2-sec)] ON="VEVP"
  common /row/ vfrhrow(ilg) !< Vertical integral of FRH [Kg/(m2-sec)] ON="VFRH"
  common /row/ vfrkrow(ilg) !< Vertical integral of FRK [Kg/(m2-sec)] ON="VFRK"
  common /row/ vfrsrow(ilg) !< Vertical integral of FRS [Kg/(m2-sec)] ON="VFRS"
  common /row/ vmlirow(ilg) !< Vertical integral of MLTI [Kg/(m2-sec)] ON="VMLI"
  common /row/ vmlsrow(ilg) !< Vertical integral of MLTS [Kg/(m2-sec)] ON="VMLS"
  common /row/ vrclrow(ilg) !< Vertical integral of RACL [Kg/(m2-sec)] ON="VRCL"
  common /row/ vscirow(ilg) !< Vertical integral of SACI [Kg/(m2-sec)] ON="VSCI"
  common /row/ vsclrow(ilg) !< Vertical integral of SACL [Kg/(m2-sec)] ON="VSCL"
  common /row/ vsubrow(ilg) !< Vertical integral of SUB [Kg/(m2-sec)] ON="VSUB"
  common /row/ vsedirow(ilg) !< Vertical integral of SEDI [Kg/(m2-sec)] ON="VSED"
  common /row/ reliqrow(ilg) !< Average cloud top effective radius of non-precipitating liquid cloud particle over save period [m] ON="RELL"
  common /row/ reicerow(ilg) !< Average cloud top effective radius of non-precipitating ice cloud particle over save period [m] ON="RELI"
  common /row/ cldliqrow(ilg) !< Average liquid cloud fraction over save period [fraction] ON="CLDL"
  common /row/ cldicerow(ilg) !< Average ice cloud fraction over save period [fraction] ON="CLDI"
  common /row/ ctlncrow(ilg) !< Average liquid cloud droplet number contentration at cloud top over save period [1/m^3] ON="CTLN"
  common /row/ cllncrow(ilg) !< Average vertically integrated liquid cloud droplet number concentration over save period [1/m^2] ON="CLLN"
  common /row/ reliqrol(ilg) !< Instantaneous cloud top effective radius of non-precipitating liquid cloud particle [m] ON="RLLL"
  common /row/ reicerol(ilg) !< Instantaneous cloud top effective radius of non-precipitating ice cloud particle [m] ON="RILL"
  common /row/ cldliqrol(ilg) !< Instantaneous liquid cloud fraction [fraction] ON="CLLL"
  common /row/ cldicerol(ilg) !< Instantaneous ice cloud fraction [fraction] ON="CILL"
  common /row/ ctlncrol(ilg) !< Instantaneous liquid cloud droplet number contentration at cloud top [1/m^3] ON="CTNL"
  common /row/ cllncrol(ilg) !< Instantaneous vertically integrated liquid cloud droplet number concentration [1/m^2] ON="CVNL"

#endif
#if defined (aodpth)

  common /row/ exb1row(ilg) !< Description [units] ON="EXB1"
  common /row/ exb2row(ilg) !< Description [units] ON="EXB2"
  common /row/ exb3row(ilg) !< Description [units] ON="EXB3"
  common /row/ exb4row(ilg) !< Description [units] ON="EXB4"
  common /row/ exb5row(ilg) !< Description [units] ON="EXB5"
  common /row/ exbtrow(ilg) !< Description [units] ON="EXBT"
  common /row/ odb1row(ilg) !< Description [units] ON="ODB1"
  common /row/ odb2row(ilg) !< Description [units] ON="ODB2"
  common /row/ odb3row(ilg) !< Description [units] ON="ODB3"
  common /row/ odb4row(ilg) !< Description [units] ON="ODB4"
  common /row/ odb5row(ilg) !< Description [units] ON="ODB5"
  common /row/ odbtrow(ilg) !< Description [units] ON="ODBT"
  common /row/ odbvrow(ilg) !< Description [units] ON="ODBV"
  common /row/ ofb1row(ilg) !< Description [units] ON="OFB1"
  common /row/ ofb2row(ilg) !< Description [units] ON="OFB2"
  common /row/ ofb3row(ilg) !< Description [units] ON="OFB3"
  common /row/ ofb4row(ilg) !< Description [units] ON="OFB4"
  common /row/ ofb5row(ilg) !< Description [units] ON="OFB5"
  common /row/ ofbtrow(ilg) !< Description [units] ON="OFBT"
  common /row/ abb1row(ilg) !< Description [units] ON="ABB1"
  common /row/ abb2row(ilg) !< Description [units] ON="ABB2"
  common /row/ abb3row(ilg) !< Description [units] ON="ABB3"
  common /row/ abb4row(ilg) !< Description [units] ON="ABB4"
  common /row/ abb5row(ilg) !< Description [units] ON="ABB5"
  common /row/ abbtrow(ilg) !< Description [units] ON="ABBT"

  common /row/ exb1rol(ilg) !< Description [units] ON="EX1L"
  common /row/ exb2rol(ilg) !< Description [units] ON="EX2L"
  common /row/ exb3rol(ilg) !< Description [units] ON="EX3L"
  common /row/ exb4rol(ilg) !< Description [units] ON="EX4L"
  common /row/ exb5rol(ilg) !< Description [units] ON="EX5L"
  common /row/ exbtrol(ilg) !< Description [units] ON="EXTL"
  common /row/ odb1rol(ilg) !< Description [units] ON="OD1L"
  common /row/ odb2rol(ilg) !< Description [units] ON="OD2L"
  common /row/ odb3rol(ilg) !< Description [units] ON="OD3L"
  common /row/ odb4rol(ilg) !< Description [units] ON="OD4L"
  common /row/ odb5rol(ilg) !< Description [units] ON="OD5L"
  common /row/ odbtrol(ilg) !< Description [units] ON="ODTL"
  common /row/ odbvrol(ilg) !< Description [units] ON="ODVL"
  common /row/ ofb1rol(ilg) !< Description [units] ON="OF1L"
  common /row/ ofb2rol(ilg) !< Description [units] ON="OF2L"
  common /row/ ofb3rol(ilg) !< Description [units] ON="OF3L"
  common /row/ ofb4rol(ilg) !< Description [units] ON="OF4L"
  common /row/ ofb5rol(ilg) !< Description [units] ON="OF5L"
  common /row/ ofbtrol(ilg) !< Description [units] ON="OFTL"
  common /row/ abb1rol(ilg) !< Description [units] ON="AB1L"
  common /row/ abb2rol(ilg) !< Description [units] ON="AB2L"
  common /row/ abb3rol(ilg) !< Description [units] ON="AB3L"
  common /row/ abb4rol(ilg) !< Description [units] ON="AB4L"
  common /row/ abb5rol(ilg) !< Description [units] ON="AB5L"
  common /row/ abbtrol(ilg) !< Description [units] ON="ABTL"

  common /row/ exs1row(ilg) !< Description [units] ON="EXS1"
  common /row/ exs2row(ilg) !< Description [units] ON="EXS2"
  common /row/ exs3row(ilg) !< Description [units] ON="EXS3"
  common /row/ exs4row(ilg) !< Description [units] ON="EXS4"
  common /row/ exs5row(ilg) !< Description [units] ON="EXS5"
  common /row/ exstrow(ilg) !< Description [units] ON="EXST"
  common /row/ ods1row(ilg) !< Description [units] ON="ODS1"
  common /row/ ods2row(ilg) !< Description [units] ON="ODS2"
  common /row/ ods3row(ilg) !< Description [units] ON="ODS3"
  common /row/ ods4row(ilg) !< Description [units] ON="ODS4"
  common /row/ ods5row(ilg) !< Description [units] ON="ODS5"
  common /row/ odstrow(ilg) !< Description [units] ON="ODST"
  common /row/ odsvrow(ilg) !< Description [units] ON="ODSV"
  common /row/ ofs1row(ilg) !< Description [units] ON="OFS1"
  common /row/ ofs2row(ilg) !< Description [units] ON="OFS2"
  common /row/ ofs3row(ilg) !< Description [units] ON="OFS3"
  common /row/ ofs4row(ilg) !< Description [units] ON="OFS4"
  common /row/ ofs5row(ilg) !< Description [units] ON="OFS5"
  common /row/ ofstrow(ilg) !< Description [units] ON="OFST"
  common /row/ abs1row(ilg) !< Description [units] ON="ABS1"
  common /row/ abs2row(ilg) !< Description [units] ON="ABS2"
  common /row/ abs3row(ilg) !< Description [units] ON="ABS3"
  common /row/ abs4row(ilg) !< Description [units] ON="ABS4"
  common /row/ abs5row(ilg) !< Description [units] ON="ABS5"
  common /row/ abstrow(ilg) !< Description [units] ON="ABST"

  common /row/ exs1rol(ilg) !< Description [units] ON="E1XL"
  common /row/ exs2rol(ilg) !< Description [units] ON="E2XL"
  common /row/ exs3rol(ilg) !< Description [units] ON="E3XL"
  common /row/ exs4rol(ilg) !< Description [units] ON="E4XL"
  common /row/ exs5rol(ilg) !< Description [units] ON="E5XL"
  common /row/ exstrol(ilg) !< Description [units] ON="ETXL"
  common /row/ ods1rol(ilg) !< Description [units] ON="O1DL"
  common /row/ ods2rol(ilg) !< Description [units] ON="O2DL"
  common /row/ ods3rol(ilg) !< Description [units] ON="O3DL"
  common /row/ ods4rol(ilg) !< Description [units] ON="O4DL"
  common /row/ ods5rol(ilg) !< Description [units] ON="O5DL"
  common /row/ odstrol(ilg) !< Description [units] ON="OTDL"
  common /row/ odsvrol(ilg) !< Description [units] ON="OVDL"
  common /row/ ofs1rol(ilg) !< Description [units] ON="O1FL"
  common /row/ ofs2rol(ilg) !< Description [units] ON="O2FL"
  common /row/ ofs3rol(ilg) !< Description [units] ON="O3FL"
  common /row/ ofs4rol(ilg) !< Description [units] ON="O4FL"
  common /row/ ofs5rol(ilg) !< Description [units] ON="O5FL"
  common /row/ ofstrol(ilg) !< Description [units] ON="OTFL"
  common /row/ abs1rol(ilg) !< Description [units] ON="A1BL"
  common /row/ abs2rol(ilg) !< Description [units] ON="A2BL"
  common /row/ abs3rol(ilg) !< Description [units] ON="A3BL"
  common /row/ abs4rol(ilg) !< Description [units] ON="A4BL"
  common /row/ abs5rol(ilg) !< Description [units] ON="A5BL"
  common /row/ abstrol(ilg) !< Description [units] ON="ATBL"

#endif
#if defined use_cosp
  ! COSP INPUT
  common /row/ rmixrow(ilg,ilev) !< RAIN MIXING RATIO [dimensionless] ON="RMIX"
  common /row/ smixrow(ilg,ilev) !< SNOW MIXING RATIO [dimensionless] ON="SMIX"
  common /row/ rrefrow(ilg,ilev) !< RAIN EFFECTIVE PARTICLE RADIUS [m] ON="RREF"
  common /row/ srefrow(ilg,ilev) !< SNOW EFFECTIVE PARTICLE RADIUS [m] ON="SREF"
#endif
#if defined (xtradust)
  common /row/ duwdrow(ilg) !< Wind speed used to calculate dust emissions [m/sec] ON="DUWD"
  common /row/ dustrow(ilg) !< Friction velocity used to calculate dust emissions [cm/sec] ON="DUST"
  common /row/ duthrow(ilg) !< Threshold friction velocity in calculation of dust emissions [cm/sec] ON="DUTH"
  common /row/ usmkrow(ilg) !< Likelyhood of friction velocity exceeding threshold in dust emission scheme [dimensionless] ON="USMK"
  common /row/ fallrow(ilg) !< Total dust emission flux [g/(m2-sec)] ON="FALL"
  common /row/ fa10row(ilg) !< Dust emission flux for particles smaller than 10 micron [g/(m2-sec)] ON="FA10"
  common /row/ fa2row(ilg) !<  Dust emission flux for particles smaller than 2 micron [g/(m2-sec)] ON=" FA2"
  common /row/ fa1row(ilg) !<  Dust emission flux for particles smaller than 1 micron [g/(m2-sec)] ON=" FA1"
  common /row/ gustrow(ilg) !< Gustiness factor enhancement for surface wind speed [m/sec] ON="GUST"
  common /row/ zspdrow(ilg) !< Surface wind speed including gustiness factor enhancement [m/sec] ON="ZSPD"
  common /row/ vgfrrow(ilg) !< Vegetation fraction in grid square [dimensionless] ON="VGFR"
  common /row/ smfrrow(ilg) !< Soil moisture fraction in grid square [dimensionless] ON="SMFR"
#endif
#if defined x01
  common /row/ x01row (ilg,ilev,ntrac) !< Physics tracer field #1 specified by user [Kg/Kg] ON="X1xx"
#endif
#if defined x02
  common /row/ x02row (ilg,ilev,ntrac) !< Physics tracer field #2 specified by user [Kg/Kg] ON="X2xx"
#endif
#if defined x03
  common /row/ x03row (ilg,ilev,ntrac) !< Physics tracer field #3 specified by user [Kg/Kg] ON="X3xx"
#endif
#if defined x04
  common /row/ x04row (ilg,ilev,ntrac) !< Physics tracer field #4 specified by user [Kg/Kg] ON="X4xx"
#endif
#if defined x05
  common /row/ x05row (ilg,ilev,ntrac) !< Physics tracer field #5 specified by user [Kg/Kg] ON="X5xx"
#endif
#if defined x06
  common /row/ x06row (ilg,ilev,ntrac) !< Physics tracer field #6 specified by user [Kg/Kg] ON="X6xx"
#endif
#if defined x07
  common /row/ x07row (ilg,ilev,ntrac) !< Physics tracer field #7 specified by user [Kg/Kg] ON="X7xx"
#endif
#if defined x08
  common /row/ x08row (ilg,ilev,ntrac) !< Physics tracer field #8 specified by user [Kg/Kg] ON="X8xx"
#endif
#if defined x09
  common /row/ x09row (ilg,ilev,ntrac) !< Physics tracer field #9 specified by user [Kg/Kg] ON="X9xx"
#endif
!$omp threadprivate (/row/)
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
