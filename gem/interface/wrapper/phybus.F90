#include "cppdef_config.h"
!!>\file
!!>\brief Brief description of the routine purpose.
!!!
!!! @author Routine author name(s)
!!
!! For the units specification, the following conventions have been
!! adopted for dimensionless fields:
!! - Explict fields like albedo and cloud amount, etc., which could be either fractions or %, will be indicated as such.
!! - Where it is convention and sensible write ratios explicitly, e.g., mixing ratios would be written as [Kg/Kg].
!! - All other dimensionless fields would be [dimensionless],
!!
!! All tiled fields are instantaneous unless otherwise noted.
!C===================================================================
!C     * GENERAL PHYSICS BUS AND BUS INDICES DECLARATION .
!C
!
module phybus
   public
   save

   real, pointer :: entbus(:,:) => null()
   real, pointer :: dynbus(:,:) => null()
   real, pointer :: perbus(:,:) => null()
   real, pointer :: volbus(:,:) => null()
!
   integer ::        n_almcrow  =0
   integer ::        n_almxrow  =0
   integer ::         n_cicrow  =0
   integer ::        n_clcvrow  =0
   integer ::         n_cldrow  =0
   integer ::         n_clwrow  =0
   integer ::        n_csalrol  =0
   integer ::        n_csalrot  =0
   integer ::        n_cvarrow  =0
   integer ::        n_cvmcrow  =0
   integer ::        n_cvsgrow  =0
   integer ::        n_h2o2rol  =0
   integer ::        n_h2o2row  =0
   integer ::        n_hno3rol  =0
   integer ::        n_hno3row  =0
   integer ::         n_hrlrow  =0
   integer ::         n_hrsrow  =0
   integer ::        n_hrlcrow  =0
   integer ::        n_hrscrow  =0
   integer ::         n_nh3rol  =0
   integer ::         n_nh3row  =0
   integer ::         n_nh4rol  =0
   integer ::         n_nh4row  =0
   integer ::         n_no3rol  =0
   integer ::         n_no3row  =0
   integer ::          n_o3rol  =0
   integer ::          n_o3row  =0
   integer ::         n_o3crol  =0
   integer ::         n_o3crow  =0
   integer ::          n_ohrol  =0
   integer ::          n_ohrow  =0
   integer ::        n_ometrow  =0
   integer ::          n_ozrol  =0
   integer ::          n_ozrow  =0
   integer ::        n_qwf0rol  =0
   integer ::        n_qwfmrol  =0
   integer ::          n_rhrow  =0
   integer ::        n_salbrol  =0
   integer ::        n_salbrot  =0
   integer ::        n_scdnrow  =0
   integer ::        n_sclfrow  =0
   integer ::        n_slwcrow  =0
   integer ::        n_tacnrow  =0
   integer ::        n_tbndrol  =0
   integer ::        n_tbndrow  =0
   integer ::        n_ea55rol  =0
   integer ::        n_ea55row  =0
   integer ::        n_wrkarol  =0
   integer ::        n_wrkbrol  =0
   integer ::        n_zdetrow  =0
   integer ::        n_sfrcrol  =0
   integer ::        n_altirow  =0
!c
!c     * ftoxrow,ftoyrow - x,y components of oro gw momentum flux.
!c     * tdoxrow,tdoyrow - x,y components of oro gw tendencies.
!c
   integer ::        n_ftoxrow  =0
   integer ::        n_ftoyrow  =0
   integer ::        n_tdoxrow  =0
   integer ::        n_tdoyrow  =0
!
  ! ftnerow,ftnwrow - east & west components of non-oro gw momentum flux
  ! ftnyrow         - y components of non-oro gw momentum flux
  ! tdnxrow,tdnyrow - x,y components of non-oro gw tendencies
  ! rhogrow         - density as seen in non-oro scheme
!#if defined (mam)
   integer ::        n_ftnerow = 0
   integer ::        n_ftnwrow = 0
   integer ::        n_ftnyrow = 0
   integer ::        n_tdnxrow = 0
   integer ::        n_tdnyrow = 0
   integer ::        n_rhogrow = 0
!endif
!c
!c     * array for in angle from due east to local zonal direction
!c     * here in the spectral model this is always zero, and so no pack arrays are needed
!c     * this row array will be zeroed out in the core routine before physics is called.
!c
   integer ::        n_phierow  =0
!c
   integer ::        n_alphrow  =0
   integer ::        n_begirol  =0
   integer ::        n_begkrol  =0
   integer ::        n_beglrol  =0
   integer ::        n_begorol  =0
   integer ::         n_begrol  =0
   integer ::        n_bwgirol  =0
   integer ::        n_bwgkrol  =0
   integer ::        n_bwglrol  =0
   integer ::        n_bwgorol  =0
   integer ::         n_bwgrol  =0
   integer ::        n_cbmfrol  =0
   integer ::        n_chfxrow  =0
   integer ::        n_cictrow  =0
   integer ::         n_clbrol  =0
   integer ::         n_clbrot  =0
   integer ::        n_cldtrow  =0
   integer ::        n_cldorol  =0
   integer ::        n_cldorow  =0
   integer ::        n_cldarol  =0
   integer ::        n_cldarow  =0
   integer ::        n_clwtrow  =0
   integer ::        n_cqfxrow  =0
   integer ::         n_csbrol  =0
   integer ::         n_csbrot  =0
   integer ::         n_csdrol  =0
   integer ::         n_csdrot  =0
   integer ::         n_csfrol  =0
   integer ::         n_csfrot  =0
   integer ::         n_cszrol  =0
   integer ::        n_deltrow  =0
   integer ::        n_dmsorol  =0
   integer ::        n_dmsorow  =0
   integer ::        n_edmsrol  =0
   integer ::        n_edmsrow  =0
   integer ::        n_emisrow  =0
   integer ::        n_emisrot  =0
   integer ::         n_envrow  =0
   integer ::        n_fdlcrow  =0
   integer ::        n_fdlcrot  =0
   integer ::         n_fdlrot  =0
   integer ::         n_fdlrow  =0
   integer ::        n_flamrol  =0
   integer ::        n_flamrow  =0
   integer ::        n_flanrow  =0
   integer ::        n_flanrol  =0
   integer ::        n_flgcrow  =0
   integer ::         n_flgrow  =0
   integer ::         n_flgrot  =0
   integer ::        n_flkrrow  =0
   integer ::        n_flkurow  =0
   integer ::        n_flndrow  =0
   integer ::        n_fsamrol  =0
   integer ::        n_fsamrow  =0
   integer ::        n_fsanrow  =0
   integer ::        n_fsanrol  =0
   integer ::        n_fsdcrow  =0
   integer ::         n_fsdrol  =0
   integer ::         n_fsdrot  =0
   integer ::         n_fsdrow  =0
   integer ::         n_fsfrol  =0
   integer ::         n_fsfrot  =0
   integer ::        n_fsgcrow  =0
   integer ::        n_fsgirol  =0
   integer ::        n_fsgorol  =0
   integer ::         n_fsgrot  =0
   integer ::         n_fsgrow  =0
   integer ::         n_fsirol  =0
   integer ::         n_fsirot  =0
   integer ::        n_fslorol  =0
   integer ::        n_fslorow  =0
   integer ::         n_fsorow  =0
   integer ::         n_fsrrow  =0
   integer ::        n_fsrcrow  =0
   integer ::        n_fsscrow  =0
   integer ::         n_fssrow  =0
   integer ::         n_fsvrol  =0
   integer ::         n_fsvrow  =0
   integer ::         n_fsvrot  =0
   integer ::        n_fsdbrol  =0
   integer ::        n_fsdbrot  =0
   integer ::        n_fsfbrol  =0
   integer ::        n_fsfbrot  =0
   integer ::        n_csdbrol  =0
   integer ::        n_csdbrot  =0
   integer ::        n_csfbrol  =0
   integer ::        n_csfbrot  =0
   integer ::        n_fssbrol  =0
   integer ::        n_fssbrot  =0
   integer ::       n_fsscbrol  =0
   integer ::       n_fsscbrot  =0
   integer ::         n_gamrow  =0
   integer ::        n_gicnrow  =0
   integer ::         n_gtarow  =0
   integer ::          n_gtrow  =0
   integer ::          n_gtrot  =0
   integer ::          n_gtrox  =0
   integer ::         n_hflrow  =0
   integer ::         n_hfsrow  =0
   integer ::        n_hsearol  =0
   integer ::        n_ofsgrol  =0
   integer ::         n_olrrow  =0
   integer ::        n_olrcrow  =0
   integer ::         n_parrol  =0
   integer ::         n_parrot  =0
   integer ::        n_pblhrow  =0
   integer ::        n_pbltrow  =0
   integer ::        n_pchfrow  =0
   integer ::        n_pcpcrow  =0
   integer ::         n_pcprow  =0
   integer ::        n_pcpsrow  =0
   integer ::        n_phisrow  =0
   integer ::        n_plhfrow  =0
   integer ::        n_pmslrol  =0
   integer ::         n_psarow  =0
   integer ::        n_pshfrow  =0
   integer ::         n_psirow  =0
   integer ::        n_pwatrom  =0
   integer ::        n_pwatrow  =0
   integer ::         n_qfsrow  =0
   integer ::        n_qfslrol  =0
   integer ::        n_qfsorol  =0
   integer ::         n_qfxrow  =0
   integer ::        n_qtpfrom  =0
   integer ::        n_qtphrom  =0
   integer ::        n_qtptrom  =0
   integer ::       n_rainsrol  =0
   integer ::        n_sicnrow  =0
   integer ::         n_sicrow  =0
   integer ::        n_sigxrow  =0
   integer ::        n_slimrol  =0
   integer ::        n_slimrlw  =0
   integer ::        n_slimrsh  =0
   integer ::        n_slimrlh  =0
   integer ::         n_snorow  =0
   integer ::         n_snorot  =0
   integer ::       n_snowsrol  =0
   integer ::          n_sqrow  =0
   integer ::         n_srhrow  =0
   integer ::        n_srhnrow  =0
   integer ::        n_srhxrow  =0
   integer ::        n_stmnrow  =0
   integer ::        n_stmxrow  =0
   integer ::          n_strow  =0
   integer ::          n_surow  =0
   integer ::          n_svrow  =0
   integer ::         n_swarow  =0
   integer ::         n_swarol  =0
   integer ::         n_swxrow  =0
   integer ::        n_swxurow  =0
   integer ::        n_swxvrow  =0
   integer ::         n_tcvrow  =0
   integer ::         n_tfxrow  =0
   integer ::         n_ufsrow  =0
   integer ::         n_ufsrol  =0
   integer ::        n_ufsirol  =0
   integer ::        n_ufsorol  =0
   integer ::         n_vfsrow  =0
   integer ::         n_vfsrol  =0
   integer ::        n_vfsirol  =0
   integer ::        n_vfsorol  =0
   integer ::         n_rkmrow  =0
   integer ::         n_rkhrow  =0
   integer ::         n_rkqrow  =0
!c
!c     * tke additional fields.
!c
   integer ::        n_tkemrow  =0
   integer ::         n_xlmrow  =0
   integer ::        n_svarrow  =0
   integer ::         n_xlmrot  =0
!
!c     instantaneous variables for sampling
!
   integer ::          n_swrol  =0
   integer ::         n_srhrol  =0
   integer ::         n_pcprol  =0
   integer ::        n_pcpnrol  =0
   integer ::        n_pcpcrol  =0
   integer ::        n_qfsirol  =0
   integer ::         n_qfnrol  =0
   integer ::        n_qfvfrol  =0
   integer ::     n_ufsinstrol  =0
   integer ::     n_vfsinstrol  =0
   integer ::        n_hflirol  =0
   integer ::        n_hfsirol  =0
   integer ::         n_fdlrol  =0
   integer ::         n_flgrol  =0
   integer ::         n_fssrol  =0
   integer ::         n_fsgrol  =0
   integer ::        n_fsscrol  =0
   integer ::        n_fsgcrol  =0
   integer ::        n_fdlcrol  =0
   integer ::         n_fsorol  =0
   integer ::         n_fsrrol  =0
   integer ::         n_olrrol  =0
   integer ::        n_olrcrol  =0
   integer ::        n_fsrcrol  =0
   integer ::       n_pwatirol  =0
   integer ::        n_cldtrol  =0
   integer ::        n_clwtrol  =0
   integer ::        n_cictrol  =0
   integer ::        n_baltrol  =0
   integer ::       n_pmslirol  =0
   integer ::        n_cdcbrol  =0
   integer ::        n_cscbrol  =0
   integer ::          n_gtrol  =0
!
   integer ::         n_tcdrol  =0
   integer ::         n_bcdrol  =0
   integer ::          n_psrol  =0
!
   integer ::          n_strol  =0
   integer ::          n_surol  =0
   integer ::          n_svrol  =0
!
!c instantaneous 3d fields
   integer ::         n_dmcrol  =0
   integer ::          n_tarol  =0
   integer ::          n_uarol  =0
   integer ::          n_varol  =0
   integer ::          n_qarol  =0
   integer ::          n_rhrol  =0
   integer ::          n_zgrol  =0
   integer ::         n_rkhrol  =0
   integer ::         n_rkmrol  =0
   integer ::         n_rkqrol  =0
   integer ::        n_ttlcrol  =0
   integer ::        n_ttscrol  =0
!
   integer ::         n_ttprol  =0
   integer ::        n_ttpprol  =0
   integer ::        n_ttpvrol  =0
   integer ::        n_ttplrol  =0
   integer ::        n_ttpsrol  =0
   integer ::        n_ttpcrol  =0
   integer ::        n_ttpmrol  =0
!
   integer ::        n_qtpcrol  =0
   integer ::        n_qtpmrol  =0
   integer ::        n_qtpprol  =0
   integer ::        n_qtpvrol  =0
   integer ::         n_qtprol  =0
!
!c
!c     * 3-hour save fields.
!c
   integer ::      n_cldt3hrow  =0
   integer ::       n_hfl3hrow  =0
   integer ::       n_hfs3hrow  =0
   integer ::       n_rof3hrol  =0
   integer ::       n_wgl3hrow  =0
   integer ::       n_wgf3hrow  =0
   integer ::       n_pcp3hrow  =0
   integer ::      n_pcpc3hrow  =0
   integer ::      n_pcpl3hrow  =0
   integer ::      n_pcps3hrow  =0
   integer ::      n_pcpn3hrow  =0
   integer ::       n_fdl3hrow  =0
   integer ::      n_fdlc3hrow  =0
   integer ::       n_flg3hrow  =0
   integer ::       n_fss3hrow  =0
   integer ::      n_fssc3hrow  =0
   integer ::       n_fsd3hrow  =0
   integer ::       n_fsg3hrow  =0
   integer ::      n_fsgc3hrow  =0
   integer ::        n_sq3hrow  =0
   integer ::        n_st3hrow  =0
   integer ::        n_su3hrow  =0
   integer ::        n_sv3hrow  =0
   integer ::       n_olr3hrow  =0
   integer ::       n_fsr3hrow  =0
   integer ::      n_olrc3hrow  =0
   integer ::      n_fsrc3hrow  =0
   integer ::       n_fso3hrow  =0
   integer ::      n_pwat3hrow  =0
   integer ::      n_clwt3hrow  =0
   integer ::      n_cict3hrow  =0
   integer ::      n_pmsl3hrow  =0
!c
!c     * others.
!c
   integer ::       n_iseedrow  =0
!c
!c     * lakes.
!c
   integer ::        n_blakrow  =0
   integer ::        n_hlakrow  =0
   integer ::        n_ldmxrow  =0
   integer ::        n_llakrow  =0
   integer ::        n_lrimrow  =0
   integer ::        n_lrinrow  =0
   integer ::        n_luimrow  =0
   integer ::        n_luinrow  =0
   integer ::        n_lzicrow  =0
!#if defined (cslm)
   integer ::        n_delurow  =0
   integer ::        n_dtmprow  =0
   integer ::        n_expwrow  =0
   integer ::        n_gredrow  =0
   integer ::        n_nlklrow  =0
   integer ::        n_rhomrow  =0
   integer ::        n_t0lkrow  =0
   integer ::        n_tkelrow  =0
   integer ::        n_tlakrow  =0
!c
   integer ::        n_flglrow  =0
   integer ::         n_fnlrow  =0
   integer ::        n_fsglrow  =0
   integer ::        n_hfclrow  =0
   integer ::        n_hfllrow  =0
   integer ::        n_hfslrow  =0
   integer ::        n_hmflrow  =0
   integer ::         n_pilrow  =0
   integer ::         n_qflrow  =0
!#endif
!#if defined (flake)
   integer ::        n_lshprow  =0
   integer ::        n_ltavrow  =0
   integer ::        n_lticrow  =0
   integer ::        n_ltmxrow  =0
   integer ::        n_ltsnrow  =0
   integer ::        n_ltwbrow  =0
   integer ::        n_lzsnrow  =0
!#endif
!c
!c     * emissions.
!c
   integer ::        n_eostrow  =0
   integer ::        n_eostrol  =0
!c
   integer ::        n_escvrow  =0
   integer ::        n_ehcvrow  =0
   integer ::        n_esevrow  =0
   integer ::        n_ehevrow  =0
!c
!#if defined transient_aerosol_emissions
   integer ::        n_fbbcrow  =0
   integer ::        n_fbbcrol  =0
   integer ::        n_fairrow  =0
   integer ::        n_fairrol  =0
!#if defined emists
   integer ::        n_sairrow  =0
   integer ::        n_ssfcrow  =0
   integer ::        n_sbiorow  =0
   integer ::        n_sshirow  =0
   integer ::        n_sstkrow  =0
   integer ::        n_sfirrow  =0
   integer ::        n_sairrol  =0
   integer ::        n_ssfcrol  =0
   integer ::        n_sbiorol  =0
   integer ::        n_sshirol  =0
   integer ::        n_sstkrol  =0
   integer ::        n_sfirrol  =0
   integer ::        n_oairrow  =0
   integer ::        n_osfcrow  =0
   integer ::        n_obiorow  =0
   integer ::        n_oshirow  =0
   integer ::        n_ostkrow  =0
   integer ::        n_ofirrow  =0
   integer ::        n_oairrol  =0
   integer ::        n_osfcrol  =0
   integer ::        n_obiorol  =0
   integer ::        n_oshirol  =0
   integer ::        n_ostkrol  =0
   integer ::        n_ofirrol  =0
   integer ::        n_bairrow  =0
   integer ::        n_bsfcrow  =0
   integer ::        n_bbiorow  =0
   integer ::        n_bshirow  =0
   integer ::        n_bstkrow  =0
   integer ::        n_bfirrow  =0
   integer ::        n_bairrol  =0
   integer ::        n_bsfcrol  =0
   integer ::        n_bbiorol  =0
   integer ::        n_bshirol  =0
   integer ::        n_bstkrol  =0
   integer ::        n_bfirrol  =0
!#endif
!#endif
!#if (defined(pla) && defined(pfrc))
   integer ::       n_amldfrow  =0
   integer ::       n_amldfrol  =0
   integer ::       n_reamfrow  =0
   integer ::       n_reamfrol  =0
   integer ::       n_veamfrow  =0
   integer ::       n_veamfrol  =0
   integer ::        n_fr1frow  =0
   integer ::        n_fr1frol  =0
   integer ::        n_fr2frow  =0
   integer ::        n_fr2frol  =0
   integer ::       n_ssldfrow  =0
   integer ::       n_ssldfrol  =0
   integer ::       n_ressfrow  =0
   integer ::       n_ressfrol  =0
   integer ::       n_vessfrow  =0
   integer ::       n_vessfrol  =0
   integer ::       n_dsldfrow  =0
   integer ::       n_dsldfrol  =0
   integer ::       n_redsfrow  =0
   integer ::       n_redsfrol  =0
   integer ::       n_vedsfrow  =0
   integer ::       n_vedsfrol  =0
   integer ::       n_bcldfrow  =0
   integer ::       n_bcldfrol  =0
   integer ::       n_rebcfrow  =0
   integer ::       n_rebcfrol  =0
   integer ::       n_vebcfrow  =0
   integer ::       n_vebcfrol  =0
   integer ::       n_ocldfrow  =0
   integer ::       n_ocldfrol  =0
   integer ::       n_reocfrow  =0
   integer ::       n_reocfrol  =0
   integer ::       n_veocfrow  =0
   integer ::       n_veocfrol  =0
   integer ::       n_zcdnfrow  =0
   integer ::       n_zcdnfrol  =0
   integer ::       n_bcicfrow  =0
   integer ::       n_bcicfrol  =0
   integer ::       n_bcdpfrow  =0
   integer ::       n_bcdpfrol  =0
!#endif
!c
!c     * general tracer arrays.
!c
   integer ::         n_xfsrow  =0
   integer ::        n_xsfxrol  =0
   integer ::        n_xsfxrow  =0
   integer ::        n_xsrfrol  =0
   integer ::        n_xsrfrow  =0
   integer ::        n_xtpfrom  =0
   integer ::        n_xtphrom  =0
   integer ::        n_xtptrom  =0
   integer ::        n_xtviros  =0
   integer ::        n_xtvirow  =0
   integer ::        n_xtvirom  =0
   integer ::        n_xwf0rol  =0
   integer ::        n_xwfmrol  =0
!c
!c     * land surface scheme arrays.
!c
   integer ::        n_alicrot  =0
   integer ::        n_alvcrot  =0
   integer ::        n_clayrot  =0
   integer ::        n_cmasrot  =0
   integer ::         n_dzgrow  =0
   integer ::        n_fcanrot  =0
   integer ::        n_gflxrow  =0
   integer ::        n_hfcgrow  =0
   integer ::        n_hmfgrow  =0
   integer ::        n_lamnrot  =0
   integer ::        n_lamxrot  =0
   integer ::        n_lnz0rot  =0
   integer ::        n_orgmrot  =0
   integer ::        n_porgrow  =0
   integer ::        n_fcaprow  =0
   integer ::        n_dlzwrot  =0
   integer ::        n_porgrot  =0
   integer ::        n_thfcrot  =0
   integer ::        n_thlwrot  =0
   integer ::         n_thrrot  =0
   integer ::         n_thmrot  =0
   integer ::          n_birot  =0
   integer ::        n_psisrot  =0
   integer ::        n_grksrot  =0
   integer ::        n_thrarot  =0
   integer ::        n_hcpsrot  =0
   integer ::         n_tcsrot  =0
   integer ::        n_psiwrot  =0
   integer ::        n_zbtwrot  =0
   integer ::        n_isndrot  =0
   integer ::        n_qfvgrow  =0
   integer ::        n_rootrot  =0
   integer ::        n_sandrot  =0
   integer ::          n_tgrow  =0
   integer ::          n_tgrot  =0
   integer ::        n_thicrot  =0
   integer ::        n_thlqrot  =0
   integer ::         n_wgfrow  =0
   integer ::         n_wglrow  =0
!c
   integer ::          n_anrow  =0
   integer ::          n_anrot  =0
   integer ::        n_dpthrot  =0
   integer ::       n_algdvrot  =0
   integer ::       n_algdnrot  =0
   integer ::       n_algwvrot  =0
   integer ::       n_algwnrot  =0
   integer ::        n_igdrrot  =0
   integer ::        n_dpthrow  =0
   integer ::         n_drnrot  =0
   integer ::          n_drrow  =0
   integer ::        n_flggrow  =0
   integer ::        n_flgnrow  =0
   integer ::        n_flgvrow  =0
   integer ::        n_fnlarow  =0
   integer ::          n_fnrow  =0
   integer ::          n_fnrot  =0
   integer ::        n_fsggrow  =0
   integer ::        n_fsgnrow  =0
   integer ::        n_fsgvrow  =0
   integer ::         n_fvgrow  =0
   integer ::         n_fvnrow  =0
   integer ::          n_garow  =0
   integer ::        n_gsnorow  =0
   integer ::         n_hblrow  =0
   integer ::        n_hfcnrow  =0
   integer ::        n_hfcvrow  =0
   integer ::        n_hflgrow  =0
   integer ::        n_hflnrow  =0
   integer ::        n_hflvrow  =0
   integer ::        n_hfsgrow  =0
   integer ::        n_hfsnrow  =0
   integer ::        n_hfsvrow  =0
   integer ::        n_hmfnrow  =0
   integer ::        n_hmfvrow  =0
   integer ::        n_ilmorow  =0
   integer ::          n_mvrot  =0
   integer ::          n_mvrow  =0
   integer ::        n_pcpnrow  =0
   integer ::         n_petrow  =0
   integer ::         n_pigrow  =0
   integer ::         n_pinrow  =0
   integer ::        n_pivfrow  =0
   integer ::        n_pivlrow  =0
   integer ::         n_qfgrow  =0
   integer ::         n_qfnrow  =0
   integer ::        n_qfvfrow  =0
   integer ::        n_qfvlrow  =0
   integer ::        n_rhonrow  =0
   integer ::        n_rhonrot  =0
   integer ::        n_rofbrow  =0
   integer ::         n_refrot  =0
   integer ::         n_refrow  =0
   integer ::        n_bcsnrot  =0
   integer ::        n_bcsnrow  =0
   integer ::        n_rofnrow  =0
   integer ::        n_roforol  =0
   integer ::        n_roforow  =0
   integer ::         n_rofrol  =0
   integer ::         n_rofrow  =0
   integer ::        n_rofsrow  =0
   integer ::        n_rofvrow  =0
   integer ::        n_rovgrow  =0
   integer ::        n_skygrow  =0
   integer ::        n_skynrow  =0
   integer ::        n_smltrow  =0
   integer ::        n_socirot  =0
   integer ::        n_tbasrow  =0
   integer ::        n_tbasrot  =0
   integer ::          n_tnrow  =0
   integer ::          n_tnrot  =0
   integer ::          n_ttrow  =0
   integer ::          n_ttrot  =0
   integer ::          n_tvrow  =0
   integer ::          n_tvrot  =0
   integer ::          n_uerow  =0
   integer ::        n_wtabrow  =0
   integer ::        n_wtrgrow  =0
   integer ::        n_wtrnrow  =0
   integer ::        n_wtrvrow  =0
   integer ::         n_wvfrow  =0
   integer ::         n_wvfrot  =0
   integer ::         n_wvlrow  =0
   integer ::         n_wvlrot  =0
   integer ::          n_znrow  =0
   integer ::        n_depbrow  =0
   integer ::        n_tpndrot  =0
   integer ::        n_zpndrow  =0
   integer ::        n_zpndrot  =0
   integer ::         n_tavrot  =0
   integer ::         n_qavrot  =0
   integer ::        n_wsnorow  =0
   integer ::        n_wsnorot  =0
!
   integer ::        n_farerot  =0
   integer ::        n_tsfsrot  =0
!#if defined (agcm_ctem)
!c
!c     * ctem related variables
!c
   integer ::       n_cfcanrot  =0
   integer ::       n_calvcrot  =0
   integer ::       n_calicrot  =0
   integer ::       n_zolncrot  =0
   integer ::       n_cmascrot  =0
   integer ::       n_rmatcrot  =0
   integer ::       n_rtctmrot  =0
   integer ::        n_ailcrot  =0
   integer ::        n_paicrot  =0
   integer ::       n_slaicrot  =0
   integer ::       n_fcancrot  =0
   integer ::       n_todfcrot  =0
   integer ::       n_ailcgrot  =0
   integer ::        n_slairot  =0
   integer ::      n_co2cg1rot  =0
   integer ::      n_co2cg2rot  =0
   integer ::      n_co2cs1rot  =0
   integer ::      n_co2cs2rot  =0
   integer ::        n_ancgrtl  =0
   integer ::        n_ancsrtl  =0
   integer ::       n_rmlcgrtl  =0
   integer ::       n_rmlcsrtl  =0
   integer ::       n_fsnowrtl  =0
   integer ::       n_tcanortl  =0
   integer ::       n_tcansrtl  =0
   integer ::          n_tartl  =0
   integer ::     n_cfluxcgrot  =0
   integer ::     n_cfluxcsrot  =0
   integer ::        n_tbarrtl  =0
!
!c     vivek's comments, 6 nov 2020
!c     the following four are redundant since they are all set to tbar in sfcproc2.f
   integer ::       n_tbarcrtl  =0
   integer ::      n_tbarcsrtl  =0
   integer ::       n_tbargrtl  =0
   integer ::      n_tbargsrtl  =0
!
   integer ::      n_thliqcrtl  =0
   integer ::      n_thliqgrtl  =0
   integer ::      n_thicecrtl  =0
!c
!      real lghtrow,litrcrot,leafsrot,lastrrot,lastsrot,newfrot
!c
!c     * invariant.
!c
   integer ::        n_wetfrow  =0
   integer ::        n_wetsrow  =0
   integer ::        n_lghtrow  =0
!c
!c     * time varying. read from ctem restart file. the 4-letter variables names are the same as those in ctem restart file
!c
   integer ::       n_soilcrot  =0
   integer ::       n_litrcrot  =0
   integer ::       n_rootcrot  =0
   integer ::       n_stemcrot  =0
   integer ::      n_gleafcrot  =0
   integer ::      n_bleafcrot  =0
   integer ::       n_fallhrot  =0
   integer ::       n_posphrot  =0
   integer ::       n_leafsrot  =0
   integer ::       n_growtrot  =0
   integer ::       n_lastrrot  =0
   integer ::       n_lastsrot  =0
   integer ::      n_thisylrot  =0
   integer ::       n_stemhrot  =0
   integer ::       n_roothrot  =0
   integer ::       n_tempcrot  =0
   integer ::       n_ailcbrot  =0
   integer ::       n_bmasvrot  =0
!
!c     vivek's comment
!c     vegetation height is an output variable but not currently outputted
   integer ::        n_veghrot  =0
!c     rooting depth is an output variable but not currently outputted
   integer ::       n_rootdrot  =0
!c
   integer ::        n_prefrot  =0
   integer ::        n_newfrot  =0
!c
   integer ::        n_cvegrot  =0
   integer ::        n_cdebrot  =0
   integer ::        n_chumrot  =0
   integer ::        n_fcolrot  =0
!c
!c     * ctem diagnostic output fields. the 4-letter names used here are the same as in ctem output file _tm
!c
   integer ::        n_cvegrow  =0
   integer ::        n_cdebrow  =0
   integer ::        n_chumrow  =0
   integer ::        n_clairow  =0
   integer ::        n_cfnprow  =0
   integer ::        n_cfnerow  =0
   integer ::        n_cfrvrow  =0
   integer ::        n_cfgprow  =0
   integer ::        n_cfnbrow  =0
   integer ::        n_cffvrow  =0
   integer ::        n_cffdrow  =0
   integer ::        n_cflvrow  =0
   integer ::        n_cfldrow  =0
   integer ::        n_cflhrow  =0
   integer ::        n_cbrnrow  =0
   integer ::        n_cfrhrow  =0
   integer ::        n_cfhtrow  =0
   integer ::        n_cflfrow  =0
   integer ::        n_cfrdrow  =0
   integer ::        n_cfrgrow  =0
   integer ::        n_cfrmrow  =0
   integer ::        n_cvglrow  =0
   integer ::        n_cvgsrow  =0
   integer ::        n_cvgrrow  =0
   integer ::        n_cfnlrow  =0
   integer ::        n_cfnsrow  =0
   integer ::        n_cfnrrow  =0
!c     vivek's comments
!c     the following two variables are now obsolete can can be removed
   integer ::        n_ch4hrow  =0
   integer ::        n_ch4nrow  =0
!
   integer ::        n_wfrarow  =0
   integer ::        n_cw1drow  =0
   integer ::        n_cw2drow  =0
   integer ::        n_fcolrow  =0
   integer ::        n_curfrow  =0
!
!c     additional ctem related cmip6 output
!
   integer ::        n_brfrrow  =0
   integer ::        n_c3crrow  =0
   integer ::        n_c4crrow  =0
   integer ::        n_crpfrow  =0
   integer ::        n_c3grrow  =0
   integer ::        n_c4grrow  =0
   integer ::        n_grsfrow  =0
   integer ::        n_bdtfrow  =0
   integer ::        n_betfrow  =0
   integer ::        n_ndtfrow  =0
   integer ::        n_netfrow  =0
   integer ::        n_treerow  =0
   integer ::        n_vegfrow  =0
   integer ::        n_c3pfrow  =0
   integer ::        n_c4pfrow  =0
   integer ::        n_clndrow  =0
!c
!c instantaneous output (used for subdaily output)
!c
   integer ::        n_cfgprol  =0
   integer ::        n_cfrvrol  =0
   integer ::        n_cfrhrol  =0
   integer ::        n_cfrdrol  =0
!#endif
!c
   integer ::        n_vtaurow  =0
   integer ::        n_troprow  =0
!#if defined explvol
   integer ::        n_vtaurol  =0
   integer ::  n_sw_ext_sa_row  =0
   integer ::  n_sw_ext_sa_rol  =0
   integer ::  n_sw_ssa_sa_row  =0
   integer ::  n_sw_ssa_sa_rol  =0
   integer ::    n_sw_g_sa_row  =0
   integer ::    n_sw_g_sa_rol  =0
   integer ::  n_lw_ext_sa_row  =0
   integer ::  n_lw_ext_sa_rol  =0
   integer ::  n_lw_ssa_sa_row  =0
   integer ::  n_lw_ssa_sa_rol  =0
   integer ::    n_lw_g_sa_row  =0
   integer ::    n_lw_g_sa_rol  =0
   integer :: n_w055ext_sa_row  =0
   integer :: n_w055ext_sa_rol  =0
   integer :: n_w055tau_sa_row  =0
   integer :: n_w055tau_sa_rol  =0
   integer :: n_w055gcm_sa_row  =0
   integer :: n_w055gcm_sa_rol  =0
   integer :: n_w110ext_sa_row  =0
   integer :: n_w110ext_sa_rol  =0
   integer :: n_w110tau_sa_row  =0
   integer :: n_w110tau_sa_rol  =0
   integer :: n_w110gcm_sa_row  =0
   integer :: n_w110gcm_sa_rol  =0
   integer :: n_pressure_sa_row  =0
   integer :: n_pressure_sa_rol  =0
   integer ::        n_troprol  =0
!#endif
   integer ::        n_spotrow  =0
   integer ::        n_st01row  =0
   integer ::        n_st02row  =0
   integer ::        n_st03row  =0
   integer ::        n_st04row  =0
   integer ::        n_st06row  =0
   integer ::        n_st13row  =0
   integer ::        n_st14row  =0
   integer ::        n_st15row  =0
   integer ::        n_st16row  =0
   integer ::        n_st17row  =0
   integer ::        n_suz0row  =0
   integer ::        n_suz0rol  =0
   integer ::        n_pdsfrow  =0
   integer ::        n_pdsfrol  =0
!#ifdef rad_flux_profs
!! note that for vertical profiles
!! level 1 is the top of atmosphere
!! level 2 is the top of the model
!! level ilev+2 is the surface
   integer ::        n_fsaurow  =0
   integer ::        n_fsadrow  =0
   integer ::        n_flaurow  =0
   integer ::        n_fladrow  =0
   integer ::        n_fscurow  =0
   integer ::        n_fscdrow  =0
   integer ::        n_flcurow  =0
   integer ::        n_flcdrow  =0
!#endif
   integer ::        n_fsaurol  =0
   integer ::        n_fsadrol  =0
   integer ::        n_flaurol  =0
   integer ::        n_fladrol  =0
   integer ::        n_fscurol  =0
   integer ::        n_fscdrol  =0
   integer ::        n_flcurol  =0
   integer ::        n_flcdrol  =0
!
!#if defined radforce
!
   integer ::      n_fsaurow_r  =0
   integer ::      n_fsadrow_r  =0
   integer ::      n_flaurow_r  =0
   integer ::      n_fladrow_r  =0
   integer ::      n_fscurow_r  =0
   integer ::      n_fscdrow_r  =0
   integer ::      n_flcurow_r  =0
   integer ::      n_flcdrow_r  =0
   integer ::      n_fsaurol_r  =0
   integer ::      n_fsadrol_r  =0
   integer ::      n_flaurol_r  =0
   integer ::      n_fladrol_r  =0
   integer ::      n_fscurol_r  =0
   integer ::      n_fscdrol_r  =0
   integer ::      n_flcurol_r  =0
   integer ::      n_flcdrol_r  =0
!c
   integer ::       n_rdtrow_r  =0
   integer ::       n_rdtrol_r  =0
   integer ::       n_rdtrom_r  =0
   integer ::       n_hrsrow_r  =0
   integer ::       n_hrlrow_r  =0
   integer ::      n_hrscrow_r  =0
   integer ::      n_hrlcrow_r  =0
!
   integer ::       n_fsgrol_r  =0
   integer ::       n_csbrol_r  =0
   integer ::       n_fssrol_r  =0
   integer ::      n_fsscrol_r  =0
   integer ::       n_clbrol_r  =0
   integer ::       n_flgrol_r  =0
   integer ::       n_fdlrol_r  =0
   integer ::      n_fdlcrol_r  =0
   integer ::       n_fsrrol_r  =0
   integer ::      n_fsrcrol_r  =0
   integer ::       n_fsorol_r  =0
   integer ::       n_olrrol_r  =0
   integer ::      n_olrcrol_r  =0
   integer ::      n_fslorol_r  =0
!
   integer ::       n_csbrot_r  =0
   integer ::       n_clbrot_r  =0
   integer ::       n_fsgrot_r  =0
   integer ::       n_flgrot_r  =0
   integer ::         n_kthrol  =0
!#endif
!#if defined tprhs
   integer ::         n_ttprow  =0
!#endif
!#if defined qprhs
   integer ::         n_qtprow  =0
!#endif
!#if defined uprhs
   integer ::         n_utprow  =0
!#endif
!#if defined vprhs
   integer ::         n_vtprow  =0
!#endif
!#if defined qconsav
   integer ::        n_qaddrow  =0
   integer ::        n_qtphrow  =0
   integer ::        n_qtpfrow  =0
!#endif
!#if defined tprhsc
   integer ::        n_ttpcrow  =0
   integer ::        n_ttpkrow  =0
   integer ::        n_ttpmrow  =0
   integer ::        n_ttpnrow  =0
   integer ::        n_ttpprow  =0
   integer ::        n_ttpvrow  =0
!#endif
!#if (defined (tprhsc) || defined (radforce))
   integer ::        n_ttplrow  =0
   integer ::        n_ttpsrow  =0
   integer ::        n_ttscrow  =0
   integer ::        n_ttlcrow  =0
!#endif
!#if defined qprhsc
   integer ::        n_qtpcrow  =0
   integer ::        n_qtpmrow  =0
   integer ::        n_qtpprow  =0
   integer ::        n_qtpvrow  =0
!#endif
!#if defined uprhsc
   integer ::        n_utpcrow  =0
   integer ::        n_utpgrow  =0
   integer ::        n_utpnrow  =0
   integer ::        n_utpsrow  =0
   integer ::        n_utpvrow  =0
!#endif
!#if defined vprhsc
   integer ::        n_vtpcrow  =0
   integer ::        n_vtpgrow  =0
   integer ::        n_vtpnrow  =0
   integer ::        n_vtpsrow  =0
   integer ::        n_vtpvrow  =0
!#endif
!#if defined xconsav
   integer ::        n_xaddrow  =0
   integer ::        n_xtphrow  =0
   integer ::        n_xtpfrow  =0
!#endif
!#if defined xprhs
   integer ::         n_xtprow  =0
!#endif
!#if defined xprhsc
   integer ::        n_xtpcrow  =0
   integer ::        n_xtpmrow  =0
   integer ::        n_xtpprow  =0
   integer ::        n_xtpvrow  =0
!#endif
!#if defined xtraconv
   integer ::         n_bcdrow  =0
   integer ::         n_bcsrow  =0
   integer ::        n_caperow  =0
   integer ::        n_cdcbrow  =0
   integer ::        n_cinhrow  =0
   integer ::        n_cscbrow  =0
   integer ::         n_dmcrow  =0
   integer ::        n_dmcdrow  =0
   integer ::        n_dmcurow  =0
   integer ::         n_smcrow  =0
   integer ::         n_tcdrow  =0
   integer ::         n_tcsrow  =0
!#endif
!#if defined xtrachem
!      real noxdrow
!c
   integer ::         n_dd4row  =0
   integer ::        n_dox4row  =0
   integer ::        n_doxdrow  =0
   integer ::         n_esdrow  =0
   integer ::        n_esfsrow  =0
   integer ::        n_eaisrow  =0
   integer ::        n_estsrow  =0
   integer ::        n_efisrow  =0
   integer ::        n_esfbrow  =0
   integer ::        n_eaibrow  =0
   integer ::        n_estbrow  =0
   integer ::        n_efibrow  =0
   integer ::        n_esforow  =0
   integer ::        n_eaiorow  =0
   integer ::        n_estorow  =0
   integer ::        n_efiorow  =0
   integer ::        n_edslrow  =0
   integer ::        n_edsorow  =0
   integer ::        n_esvcrow  =0
   integer ::        n_esverow  =0
   integer ::        n_noxdrow  =0
   integer ::        n_wdd4row  =0
   integer ::        n_wdl4row  =0
   integer ::        n_wds4row  =0
!#ifndef pla
   integer ::         n_dddrow  =0
   integer ::         n_ddbrow  =0
   integer ::         n_ddorow  =0
   integer ::         n_ddsrow  =0
   integer ::        n_wdldrow  =0
   integer ::        n_wdlbrow  =0
   integer ::        n_wdlorow  =0
   integer ::        n_wdlsrow  =0
   integer ::        n_wdddrow  =0
   integer ::        n_wddbrow  =0
   integer ::        n_wddorow  =0
   integer ::        n_wddsrow  =0
   integer ::        n_wdsdrow  =0
   integer ::        n_wdsbrow  =0
   integer ::        n_wdsorow  =0
   integer ::        n_wdssrow  =0
   integer ::         n_dd6row  =0
   integer ::         n_phdrow  =0
   integer ::         n_phlrow  =0
   integer ::         n_phsrow  =0
   integer ::        n_sdhprow  =0
   integer ::        n_sdo3row  =0
   integer ::        n_slhprow  =0
   integer ::        n_slo3row  =0
   integer ::        n_sshprow  =0
   integer ::        n_sso3row  =0
   integer ::        n_wdd6row  =0
   integer ::        n_wdl6row  =0
   integer ::        n_wds6row  =0
!#endif
!#endif
!#if (defined(pla) && defined(pam))
   integer ::        n_ssldrow  =0
   integer ::        n_ressrow  =0
   integer ::        n_vessrow  =0
   integer ::        n_dsldrow  =0
   integer ::        n_redsrow  =0
   integer ::        n_vedsrow  =0
   integer ::        n_bcldrow  =0
   integer ::        n_rebcrow  =0
   integer ::        n_vebcrow  =0
   integer ::        n_ocldrow  =0
   integer ::        n_reocrow  =0
   integer ::        n_veocrow  =0
   integer ::        n_amldrow  =0
   integer ::        n_reamrow  =0
   integer ::        n_veamrow  =0
   integer ::         n_fr1row  =0
   integer ::         n_fr2row  =0
   integer ::        n_zcdnrow  =0
   integer ::        n_bcicrow  =0
   integer ::        n_oednrow  =0
   integer ::        n_oercrow  =0
   integer ::        n_oidnrow  =0
   integer ::        n_oircrow  =0
   integer ::        n_svvbrow  =0
   integer ::        n_psvvrow  =0
   integer ::        n_svmbrow  =0
   integer ::        n_svcbrow  =0
   integer ::        n_pnvbrow  =0
   integer ::        n_pnmbrow  =0
   integer ::        n_pncbrow  =0
   integer ::        n_psvbrow  =0
   integer ::        n_psmbrow  =0
   integer ::        n_pscbrow  =0
   integer ::        n_qnvbrow  =0
   integer ::        n_qnmbrow  =0
   integer ::        n_qncbrow  =0
   integer ::        n_qsvbrow  =0
   integer ::        n_qsmbrow  =0
   integer ::        n_qscbrow  =0
   integer ::        n_qgvbrow  =0
   integer ::        n_qgmbrow  =0
   integer ::        n_qgcbrow  =0
   integer ::        n_qdvbrow  =0
   integer ::        n_qdmbrow  =0
   integer ::        n_qdcbrow  =0
   integer ::        n_onvbrow  =0
   integer ::        n_onmbrow  =0
   integer ::        n_oncbrow  =0
   integer ::        n_osvbrow  =0
   integer ::        n_osmbrow  =0
   integer ::        n_oscbrow  =0
   integer ::        n_ogvbrow  =0
   integer ::        n_ogmbrow  =0
   integer ::        n_ogcbrow  =0
   integer ::        n_devbrow  =0
   integer ::        n_pdevrow  =0
   integer ::        n_dembrow  =0
   integer ::        n_decbrow  =0
   integer ::        n_divbrow  =0
   integer ::        n_pdivrow  =0
   integer ::        n_dimbrow  =0
   integer ::        n_dicbrow  =0
   integer ::        n_revbrow  =0
   integer ::        n_prevrow  =0
   integer ::        n_rembrow  =0
   integer ::        n_recbrow  =0
   integer ::        n_rivbrow  =0
   integer ::        n_privrow  =0
   integer ::        n_rimbrow  =0
   integer ::        n_ricbrow  =0
   integer ::        n_sulirow  =0
   integer ::        n_rsuirow  =0
   integer ::        n_vsuirow  =0
   integer ::        n_f1surow  =0
   integer ::        n_f2surow  =0
   integer ::        n_bclirow  =0
   integer ::        n_rbcirow  =0
   integer ::        n_vbcirow  =0
   integer ::        n_f1bcrow  =0
   integer ::        n_f2bcrow  =0
   integer ::        n_oclirow  =0
   integer ::        n_rocirow  =0
   integer ::        n_vocirow  =0
   integer ::        n_f1ocrow  =0
   integer ::        n_f2ocrow  =0
!#if defined (xtrapla1)
   integer ::        n_sncnrow  =0
   integer ::        n_ssunrow  =0
   integer ::        n_scndrow  =0
   integer ::        n_sgsprow  =0
   integer ::         n_ccnrow  =0
   integer ::        n_cc02row  =0
   integer ::        n_cc04row  =0
   integer ::        n_cc08row  =0
   integer ::        n_cc16row  =0
   integer ::        n_ccnerow  =0
   integer ::        n_acasrow  =0
   integer ::        n_acoarow  =0
   integer ::        n_acbcrow  =0
   integer ::        n_acssrow  =0
   integer ::        n_acmdrow  =0
   integer ::          n_ntrow  =0
   integer ::         n_n20row  =0
   integer ::         n_n50row  =0
   integer ::        n_n100row  =0
   integer ::        n_n200row  =0
   integer ::          n_wtrow  =0
   integer ::         n_w20row  =0
   integer ::         n_w50row  =0
   integer ::        n_w100row  =0
   integer ::        n_w200row  =0
   integer ::        n_rcrirow  =0
   integer ::        n_supsrow  =0
   integer ::        n_henrrow  =0
   integer ::        n_o3frrow  =0
   integer ::      n_h2o2frrow  =0
   integer ::        n_wparrow  =0
   integer ::        n_pm25row  =0
   integer ::        n_pm10row  =0
   integer ::        n_dm25row  =0
   integer ::        n_dm10row  =0
   integer ::        n_vncnrow  =0
   integer ::        n_vasnrow  =0
   integer ::        n_vscdrow  =0
   integer ::        n_vgsprow  =0
   integer ::        n_voaerow  =0
   integer ::        n_vbcerow  =0
   integer ::        n_vaserow  =0
   integer ::        n_vmderow  =0
   integer ::        n_vsserow  =0
   integer ::        n_voawrow  =0
   integer ::        n_vbcwrow  =0
   integer ::        n_vaswrow  =0
   integer ::        n_vmdwrow  =0
   integer ::        n_vsswrow  =0
   integer ::        n_voadrow  =0
   integer ::        n_vbcdrow  =0
   integer ::        n_vasdrow  =0
   integer ::        n_vmddrow  =0
   integer ::        n_vssdrow  =0
   integer ::        n_voagrow  =0
   integer ::        n_vbcgrow  =0
   integer ::        n_vasgrow  =0
   integer ::        n_vmdgrow  =0
   integer ::        n_vssgrow  =0
   integer ::        n_voacrow  =0
   integer ::        n_vbccrow  =0
   integer ::        n_vascrow  =0
   integer ::        n_vmdcrow  =0
   integer ::        n_vsscrow  =0
   integer ::        n_vasirow  =0
   integer ::        n_vas1row  =0
   integer ::        n_vas2row  =0
   integer ::        n_vas3row  =0
   integer ::        n_vccnrow  =0
   integer ::        n_vcnerow  =0
!#endif
!#if defined (xtrapla2)
   integer ::        n_cornrow  =0
   integer ::        n_cormrow  =0
   integer ::        n_rsn1row  =0
   integer ::        n_rsm1row  =0
   integer ::        n_rsn2row  =0
   integer ::        n_rsm2row  =0
   integer ::        n_rsn3row  =0
   integer ::        n_rsm3row  =0
   integer ::        n_sdnurow  =0
   integer ::        n_sdmarow  =0
   integer ::        n_sdacrow  =0
   integer ::        n_sdcorow  =0
   integer ::        n_sssnrow  =0
   integer ::        n_smdnrow  =0
   integer ::        n_sianrow  =0
   integer ::        n_sssmrow  =0
   integer ::        n_smdmrow  =0
   integer ::        n_sewmrow  =0
   integer ::        n_ssumrow  =0
   integer ::        n_socmrow  =0
   integer ::        n_sbcmrow  =0
   integer ::        n_siwmrow  =0
   integer ::        n_sdvlrow  =0
   integer ::        n_vrn1row  =0
   integer ::        n_vrm1row  =0
   integer ::        n_vrn2row  =0
   integer ::        n_vrm2row  =0
   integer ::        n_vrn3row  =0
   integer ::        n_vrm3row  =0
   integer ::        n_defarow  =0
   integer ::        n_defcrow  =0
   integer ::        n_dmacrow  =0
   integer ::        n_dmcorow  =0
   integer ::        n_dnacrow  =0
   integer ::        n_dncorow  =0
   integer ::        n_defxrow  =0
   integer ::        n_defnrow  =0
!
!c * not currently used for output or restart
!
   integer ::        n_tnssrow  =0
   integer ::        n_tnmdrow  =0
   integer ::        n_tniarow  =0
   integer ::        n_tmssrow  =0
   integer ::        n_tmmdrow  =0
   integer ::        n_tmocrow  =0
   integer ::        n_tmbcrow  =0
   integer ::        n_tmsprow  =0
   integer ::        n_snssrow  =0
   integer ::        n_snmdrow  =0
   integer ::        n_sniarow  =0
   integer ::        n_smssrow  =0
   integer ::        n_smmdrow  =0
   integer ::        n_smocrow  =0
   integer ::        n_smbcrow  =0
   integer ::        n_smsprow  =0
   integer ::        n_siwhrow  =0
   integer ::        n_sewhrow  =0
!#endif
!#endif
!#if defined xtrals
!      real mltirow,mltsrow
   integer ::         n_aggrow  =0
   integer ::         n_autrow  =0
   integer ::         n_cndrow  =0
   integer ::         n_deprow  =0
   integer ::         n_evprow  =0
   integer ::         n_frhrow  =0
   integer ::         n_frkrow  =0
   integer ::         n_frsrow  =0
   integer ::        n_mltirow  =0
   integer ::        n_mltsrow  =0
   integer ::        n_raclrow  =0
   integer ::        n_rainrow  =0
   integer ::        n_sacirow  =0
   integer ::        n_saclrow  =0
   integer ::        n_snowrow  =0
   integer ::         n_subrow  =0
   integer ::        n_sedirow  =0
   integer ::        n_rliqrow  =0
   integer ::        n_ricerow  =0
   integer ::        n_rlncrow  =0
   integer ::        n_cliqrow  =0
   integer ::        n_cicerow  =0
   integer ::        n_rliqrol  =0
   integer ::        n_ricerol  =0
   integer ::        n_rlncrol  =0
   integer ::        n_cliqrol  =0
   integer ::        n_cicerol  =0
!c
   integer ::        n_vaggrow  =0
   integer ::        n_vautrow  =0
   integer ::        n_vcndrow  =0
   integer ::        n_vdeprow  =0
   integer ::        n_vevprow  =0
   integer ::        n_vfrhrow  =0
   integer ::        n_vfrkrow  =0
   integer ::        n_vfrsrow  =0
   integer ::        n_vmlirow  =0
   integer ::        n_vmlsrow  =0
   integer ::        n_vrclrow  =0
   integer ::        n_vscirow  =0
   integer ::        n_vsclrow  =0
   integer ::        n_vsubrow  =0
   integer ::       n_vsedirow  =0
   integer ::       n_reliqrow  =0
   integer ::       n_reicerow  =0
   integer ::      n_cldliqrow  =0
   integer ::      n_cldicerow  =0
   integer ::       n_ctlncrow  =0
   integer ::       n_cllncrow  =0
   integer ::       n_reliqrol  =0
   integer ::       n_reicerol  =0
   integer ::      n_cldliqrol  =0
   integer ::      n_cldicerol  =0
   integer ::       n_ctlncrol  =0
   integer ::       n_cllncrol  =0
!
!#endif
!#if defined (aodpth)
!c
   integer ::        n_exb1row  =0
   integer ::        n_exb2row  =0
   integer ::        n_exb3row  =0
   integer ::        n_exb4row  =0
   integer ::        n_exb5row  =0
   integer ::        n_exbtrow  =0
   integer ::        n_odb1row  =0
   integer ::        n_odb2row  =0
   integer ::        n_odb3row  =0
   integer ::        n_odb4row  =0
   integer ::        n_odb5row  =0
   integer ::        n_odbtrow  =0
   integer ::        n_odbvrow  =0
   integer ::        n_ofb1row  =0
   integer ::        n_ofb2row  =0
   integer ::        n_ofb3row  =0
   integer ::        n_ofb4row  =0
   integer ::        n_ofb5row  =0
   integer ::        n_ofbtrow  =0
   integer ::        n_abb1row  =0
   integer ::        n_abb2row  =0
   integer ::        n_abb3row  =0
   integer ::        n_abb4row  =0
   integer ::        n_abb5row  =0
   integer ::        n_abbtrow  =0
!c
   integer ::        n_exb1rol  =0
   integer ::        n_exb2rol  =0
   integer ::        n_exb3rol  =0
   integer ::        n_exb4rol  =0
   integer ::        n_exb5rol  =0
   integer ::        n_exbtrol  =0
   integer ::        n_odb1rol  =0
   integer ::        n_odb2rol  =0
   integer ::        n_odb3rol  =0
   integer ::        n_odb4rol  =0
   integer ::        n_odb5rol  =0
   integer ::        n_odbtrol  =0
   integer ::        n_odbvrol  =0
   integer ::        n_ofb1rol  =0
   integer ::        n_ofb2rol  =0
   integer ::        n_ofb3rol  =0
   integer ::        n_ofb4rol  =0
   integer ::        n_ofb5rol  =0
   integer ::        n_ofbtrol  =0
   integer ::        n_abb1rol  =0
   integer ::        n_abb2rol  =0
   integer ::        n_abb3rol  =0
   integer ::        n_abb4rol  =0
   integer ::        n_abb5rol  =0
   integer ::        n_abbtrol  =0
!c
   integer ::        n_exs1row  =0
   integer ::        n_exs2row  =0
   integer ::        n_exs3row  =0
   integer ::        n_exs4row  =0
   integer ::        n_exs5row  =0
   integer ::        n_exstrow  =0
   integer ::        n_ods1row  =0
   integer ::        n_ods2row  =0
   integer ::        n_ods3row  =0
   integer ::        n_ods4row  =0
   integer ::        n_ods5row  =0
   integer ::        n_odstrow  =0
   integer ::        n_odsvrow  =0
   integer ::        n_ofs1row  =0
   integer ::        n_ofs2row  =0
   integer ::        n_ofs3row  =0
   integer ::        n_ofs4row  =0
   integer ::        n_ofs5row  =0
   integer ::        n_ofstrow  =0
   integer ::        n_abs1row  =0
   integer ::        n_abs2row  =0
   integer ::        n_abs3row  =0
   integer ::        n_abs4row  =0
   integer ::        n_abs5row  =0
   integer ::        n_abstrow  =0
!c
   integer ::        n_exs1rol  =0
   integer ::        n_exs2rol  =0
   integer ::        n_exs3rol  =0
   integer ::        n_exs4rol  =0
   integer ::        n_exs5rol  =0
   integer ::        n_exstrol  =0
   integer ::        n_ods1rol  =0
   integer ::        n_ods2rol  =0
   integer ::        n_ods3rol  =0
   integer ::        n_ods4rol  =0
   integer ::        n_ods5rol  =0
   integer ::        n_odstrol  =0
   integer ::        n_odsvrol  =0
   integer ::        n_ofs1rol  =0
   integer ::        n_ofs2rol  =0
   integer ::        n_ofs3rol  =0
   integer ::        n_ofs4rol  =0
   integer ::        n_ofs5rol  =0
   integer ::        n_ofstrol  =0
   integer ::        n_abs1rol  =0
   integer ::        n_abs2rol  =0
   integer ::        n_abs3rol  =0
   integer ::        n_abs4rol  =0
   integer ::        n_abs5rol  =0
   integer ::        n_abstrol  =0
!c
!#endif
!#if defined use_cosp
!! cosp input
   integer ::        n_rmixrow  =0
   integer ::        n_smixrow  =0
   integer ::        n_rrefrow  =0
   integer ::        n_srefrow  =0
!#endif
!#if defined (xtradust)
   integer ::        n_duwdrow  =0
   integer ::        n_dustrow  =0
   integer ::        n_duthrow  =0
   integer ::        n_usmkrow  =0
   integer ::        n_fallrow  =0
   integer ::        n_fa10row  =0
   integer ::         n_fa2row  =0
   integer ::         n_fa1row  =0
   integer ::        n_gustrow  =0
   integer ::        n_zspdrow  =0
   integer ::        n_vgfrrow  =0
   integer ::        n_smfrrow  =0
!#endif
!#if defined x01
   integer ::         n_x01row  =0
!#endif
!#if defined x02
   integer ::         n_x02row  =0
!#endif
!#if defined x03
   integer ::         n_x03row  =0
!#endif
!#if defined x04
   integer ::         n_x04row  =0
!#endif
!#if defined x05
   integer ::         n_x05row  =0
!#endif
!#if defined x06
   integer ::         n_x06row  =0
!#endif
!#if defined x07
   integer ::         n_x07row  =0
!#endif
!#if defined x08
   integer ::         n_x08row  =0
!#endif
!#if defined x09
   integer ::         n_x09row  =0
!#endif

      integer :: wrk_sst =0
      integer :: wrk_sic =0
      integer :: wrk_sicn=0
!
      integer :: gz_plus      =0
      integer :: gz_moins     =0
      integer :: sigm         =0
      integer :: sigt         =0
      integer :: tmoins       =0
      integer :: tphytd       =0
      integer :: tplus        =0
      integer :: umoins       =0
      integer :: uphytd       =0
      integer :: uplus        =0
      integer :: vmoins       =0
      integer :: vphytd       =0
      integer :: vplus        =0
      integer :: wplus        =0
      integer :: dlat         =0
      integer :: dlon         =0
      integer :: dxdy         =0
      integer :: tdmask       =0
      integer :: humoins      =0
      integer :: huphytd      =0
      integer :: huplus       =0
      integer :: p0_moins     =0
      integer :: me_moins     =0

      integer :: ssamoins      =0
      integer :: ssaphytd      =0
      integer :: ssaplus       =0

      integer :: sscmoins      =0
      integer :: sscphytd      =0
      integer :: sscplus       =0

      integer :: duamoins      =0
      integer :: duaphytd      =0
      integer :: duaplus       =0

      integer :: ducmoins      =0
      integer :: ducphytd      =0
      integer :: ducplus       =0

      integer :: dmsmoins      =0
      integer :: dmsphytd      =0
      integer :: dmsplus       =0

      integer :: so2moins      =0
      integer :: so2phytd      =0
      integer :: so2plus       =0

      integer :: so4moins      =0
      integer :: so4phytd      =0
      integer :: so4plus       =0

      integer :: bcomoins      =0
      integer :: bcophytd      =0
      integer :: bcoplus       =0

      integer :: bcymoins      =0
      integer :: bcyphytd      =0
      integer :: bcyplus       =0

      integer :: ocomoins      =0
      integer :: ocophytd      =0
      integer :: ocoplus       =0

      integer :: ocymoins      =0
      integer :: ocyphytd      =0
      integer :: ocyplus       =0

!#if defined (carbon)
      integer :: co2moins      =0
      integer :: co2phytd      =0
      integer :: co2plus       =0
!#endif

      integer :: lwc           =0
      integer :: iwc           =0
      integer :: hpo           =0
      integer :: h2o           =0

end module phybus

!!> \file
!!> This is an example of adding text at the end of the routine.
!!! Your detailed description of the routine can be put here, including scientific
!!! numerics, and another other important information.
!!! Doxygen should be able to translate LaTeX and it is possible to include
!!! references using "\cite", for example, \cite vonSalzen2013.
!!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!!! or in the equation environment \n
!!! (NOTE that HTML will not number the equation but it will in LaTeX),
!!! \f{equation}{
!!!  F_1=ma_1
!!! \f}
