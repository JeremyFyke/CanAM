!>\file radiation.F90
!>\brief The radiative transfer driver module
!!
!! @author
!
 module radiation_mod

 implicit none

 public :: radiation

 contains
 subroutine radiation(pa, xrow, unotnd, rhc, pressg, shtj, shj, shxkj, dshj, dz, tfrow, &
                      hrow, qlwc, qiwc, qcwvar, rmixrol, smixrol, rrefrol, srefrol,     &
                      zclf, zcdn, sclfrow, scdnrow, slwcrow, bcyload, dlonrow, qc,      &
                      lclw, lcsw, lscosp, radj, kount, jlat, ipam, idimr, ivtau, israd, &
                      saverad, savebeg, save3hr, il1, il2, lev)

  use times_mod,        only : delt
  use psizes_19,        only : im, nbs, nbl, ilg, ilev, ntrac, mcica, levoz, levsa, ioztyp, &
                               nxloc, ipph, ipph_re, ioverlap, ivers, max_sam, nrfp
  use phys_consts,      only : grav, cpres
  use solvar,           only : solv
  use radcons_mod,      only : solar_c, co2_ppm, &
                               rmco2, rmch4, rmn2o, rmf11, rmf12, rmf113, rmf114
  use phys_arrays_mod,  only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use mamrad_sizes
  use rad_force2,       only : rf_scenario, rf_adj
  use cosp_defs,        only : iscosp, lev_cosp_max, temp_cosp_max
  use phys_cosp_itf,    only : llidar, lradar, llidartemp
  use phys_parm_defs,   only : switch_solar_refraction, switch_zero_thermal_source, &
                               switch_gas_chem
  use tracers_info_mod, only : ico2, iso4, ibco, ibcy, &
                               ioco, iocy, issa, issc, idua, iduc

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  integer, intent(in) :: idimr  !< Number of aerosol tracers \f$[unitless]\f$
  integer, intent(in) :: israd  !< Timestep interval to save radiative transfer output \f$[unitless]\f$
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical layers \f$[unitless]\f$
  logical, intent(in) :: lcsw   !< Switch to do solar radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw   !< Switch to do thermal radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lscosp   !< Switch to use COSP (.true.= use, .false. = don't use) \f$[unitless]\f$
  real,    intent(in) :: save3hr !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real,    intent(in) :: savebeg !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  class(phys_arrays_type), intent(inout)           :: pa

  real,    intent(in), dimension(ilg,ilev,ntrac)   :: xrow    !< Tracers concentration
  real,    intent(in), dimension(ilg)              :: pressg  !< Surface pressure \f$[Pa]\f$
  real,    intent(in), dimension(ilg,ilev)         :: unotnd  !< Air temperature \f$[K]\f$
  real,    intent(in), dimension(ilg,ilev)         :: rhc     !< Relative Humudity
  real,    intent(in), dimension(ilg,ilev)         :: qc      !<
  real,    intent(in), dimension(ilg,ilev+1)       :: tfrow   !<

  real,    intent(in), dimension(ilg,ilev)         :: hrow    !<
  real,    intent(in), dimension(ilg,ilev)         :: qlwc    !<
  real,    intent(in), dimension(ilg,ilev)         :: qiwc    !<
  real,    intent(in), dimension(ilg,ilev)         :: zclf    !<
  real,    intent(in), dimension(ilg,ilev)         :: zcdn    !<
  !
  !     * vertical levelling information.
  !
  real,    intent(in), dimension(ilg,ilev+1)       :: shtj !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev)         :: shj  !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev)         :: dshj !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev)         :: dz    !<

  real,    intent(in), dimension(ilg)              :: dlonrow !< Longitide \f$[degrees]\f$
  real,    intent(in), dimension(ilg,ilev)         :: bcyload !< Hydrophilic Black carbon load
  real,    intent(in), dimension(ilg,ilev)         :: sclfrow !< cloud fraction (0..1.)
  real,    intent(in), dimension(ilg,ilev)         :: scdnrow !< cloud droplet number concentration in 1/m3.
  real,    intent(in), dimension(ilg,ilev)         :: slwcrow !< grid-cell mean cloud water content in kg/kg

  real,    intent(in), dimension(ilg,ilev)         :: rmixrol !< rain mixing ratios   (3d input)
  real,    intent(in), dimension(ilg,ilev)         :: smixrol !< snow mixing ratios
  real,    intent(in), dimension(ilg,ilev)         :: rrefrol !< mean rain particle size
  real,    intent(in), dimension(ilg,ilev)         :: srefrol !< mean snow particle size

  real,    intent(in), dimension(ilg,ilev)         :: qcwvar !<

  real,    intent(in),   dimension(ilg)            :: radj   !< Latitude \f$[radians]\f$

  real,   dimension(ilg,ilev,idimr)   :: aerin !< Aerosol mixing ratio \f$[gram/gram]\f$

  real,    dimension(ilg,ilev)       :: ozphs !<
  real,    dimension(ilg)            :: oztop !<
  real,    dimension(ilg,ilev)       :: ccld !<
  real,    dimension(ilg,ilev)       :: eta !<
  real,    dimension(ilg,ilev)       :: anu !<
  real,    dimension(ilg,ilev)       :: cldcdd !<
  real,    dimension(ilg,ilev)       :: wcdw !<
  real,    dimension(ilg,ilev)       :: wcdi !<
  real,    dimension(ilg,ilev)       :: radeqvw !<
  real,    dimension(ilg,ilev)       :: radeqvi !<
  real,    dimension(ilg,ilev)       :: delp !<
  !
  !     * arrays needed to handle stratospheric aerosols.
  !
  real, dimension(ilg,ilev,nbs) :: sw_ext_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_ssa_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_g_sa !<
  real, dimension(ilg,ilev,nbl) :: lw_abs_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_ext_sa_r !<
  real, dimension(ilg,ilev,nbs) :: sw_ssa_sa_r !<
  real, dimension(ilg,ilev,nbs) :: sw_g_sa_r !<
  real, dimension(ilg,ilev,nbl) :: lw_abs_sa_r !<
  real, dimension(ilg) :: vtaurow_r !<
  !
  real,    dimension(ilg,ilev,nxloc) :: clw_sub !<
  real,    dimension(ilg,ilev,nxloc) :: cic_sub !<
  real,    dimension(ilg,ilev,nxloc) :: rel_sub !<
  real,    dimension(ilg,ilev,nxloc) :: rei_sub !<
  integer, dimension(ilg)            :: ncldy !<
  real,    dimension(ilg,max_sam)    :: colnum_sw !<
  real,    dimension(ilg,max_sam)    :: colnum_lw !<
  real,    dimension(ilg,ilev)       :: sigma_qcw !<
  real,    dimension(ilg,ilev)       :: rlc_cf !<
  real,    dimension(ilg,ilev)       :: rlc_cw !<
  real(8), dimension(ilg)            :: randumb !<
  !
  !     * temporary space for ghg row variables used in the radiation
  !     * these arrays will contain mass mixing ratio.
  !
  real,    dimension(ilg,ilev)       :: co2rox !<
  real,    dimension(ilg,ilev)       :: ch4rox !<
  real,    dimension(ilg,ilev)       :: n2orox !<
  real,    dimension(ilg,ilev)       :: f11rox !<
  real,    dimension(ilg,ilev)       :: f12rox !<
  real,    dimension(ilg,ilev)       :: f113rox !<
  real,    dimension(ilg,ilev)       :: f114rox !<
  !
  !     * output aerosol values based on scenario requested:
  !
  real :: rmso4 !<
  real :: rmssa !<
  real :: rmssc !<
  real :: rmdua !<
  real :: rmduc !<
  real :: rmbco !<
  real :: rmbcy !<
  real :: rmoco !<
  real :: rmocy !<
  !
  real :: rmai !<
  real :: rmso4i !<
  real :: rmoci !<
  real :: rmbci !<
  real :: rmoc !<
  real :: rmbc !<
  real :: rmdu !<
  real :: rmss !<
  !
  !     * GHG gas concentration for radiative forcing calculations.
  !
  real :: solar_c_t !<
  real :: rmco2_t !<
  real :: rmch4_t !<
  real :: rmn2o_t !<
  real :: rmf11_t !<
  real :: rmf12_t !<
  real :: rmf113_t !<
  real :: rmf114_t !<
  !
  real,    dimension(ilg,ilev)       :: hrslte !<
  real,    dimension(ilg,ilev)       :: hrllte !<
  real,    dimension(ilg,ilev,3)     :: hrsh2orow !<
  real,    dimension(ilg,ilev,9)     :: hrso3row !<
  real,    dimension(ilg,ilev,9)     :: hrlh2orow !<
  real,    dimension(ilg,ilev,2)     :: hrso2row !<
  real,    dimension(ilg,ilev,2)     :: hrlco2row !<
  real,    dimension(ilg,ilev)       :: hrsco2row !<
  real,    dimension(ilg,ilev)       :: hrsch4row !<
  real,    dimension(ilg,ilev)       :: hrlo3row !<
  real,    dimension(ilg,ilev)       :: hrlch4row !<
  real,    dimension(ilg,ilev)       :: hrln2orow !<

  real,    dimension(ilg,ilev,3)     :: hrsh2orow_r !<
  real,    dimension(ilg,ilev,9)     :: hrso3row_r !<
  real,    dimension(ilg,ilev,9)     :: hrlh2orow_r !<
  real,    dimension(ilg,ilev,2)     :: hrso2row_r !<
  real,    dimension(ilg,ilev,2)     :: hrlco2row_r !<
  real,    dimension(ilg,ilev)       :: hrsco2row_r !<
  real,    dimension(ilg,ilev)       :: hrsch4row_r !<
  real,    dimension(ilg,ilev)       :: hrlo3row_r !<
  real,    dimension(ilg,ilev)       :: hrlch4row_r !<
  real,    dimension(ilg,ilev)       :: hrln2orow_r !<
  real,    dimension(ilg,ilev)       :: ea55rol_r !<
  real,    dimension(ilg,ilev)       :: tbndrol_r !<
  !
  !     * temporary space for fields passed out of the additional
  !     * radiative forcing radiation calls.
  !
  real,    dimension(ilg)            :: fsdrol_r !<
  real,    dimension(ilg)            :: fsfrol_r !<
  real,    dimension(ilg)            :: fsvrol_r !<
  real,    dimension(ilg)            :: fsirol_r !<
  real,    dimension(ilg)            :: parrol_r !<
  real,    dimension(ilg)            :: csdrol_r !<
  real,    dimension(ilg)            :: csfrol_r !<
  real,    dimension(ilg)            :: fsamrol_r !<
  real,    dimension(ilg)            :: flamrol_r !<

  real,    dimension(ilg,ilev)       :: throw_r !<
  real,    dimension(ilg,ilev+1)     :: tfrow_r !<
  real,    dimension(ilg,ilev+1)     :: wrk_r !<
  real,    dimension(ilg,nbs)        :: fsdbrol_r !<
  real,    dimension(ilg,nbs)        :: fsfbrol_r !<
  real,    dimension(ilg,nbs)        :: csdbrol_r !<
  real,    dimension(ilg,nbs)        :: csfbrol_r !<
  real,    dimension(ilg,nbs)        :: fssbrol_r !<
  real,    dimension(ilg,nbs)        :: fsscbrol_r !<
  real,    dimension(ilg,nbs)        :: wrkarol_r !<
  real,    dimension(ilg,nbs)        :: wrkbrol_r !<
  real,    dimension(ilg,im)         :: fsdrot_r !<
  real,    dimension(ilg,im)         :: fsfrot_r !<
  real,    dimension(ilg,im)         :: fsvrot_r !<
  real,    dimension(ilg,im)         :: fsirot_r !<
  real,    dimension(ilg,im)         :: fdlrot_r !<
  real,    dimension(ilg,im)         :: fdlcrot_r !<
  real,    dimension(ilg,im)         :: parrot_r !<
  real,    dimension(ilg,im)         :: csdrot_r !<
  real,    dimension(ilg,im)         :: csfrot_r !<
  real,    dimension(ilg,im,nbs)     :: fsdbrot_r !<
  real,    dimension(ilg,im,nbs)     :: fsfbrot_r !<
  real,    dimension(ilg,im,nbs)     :: csdbrot_r !<
  real,    dimension(ilg,im,nbs)     :: csfbrot_r !<
  real,    dimension(ilg,im,nbs)     :: fssbrot_r !<
  real,    dimension(ilg,im,nbs)     :: fsscbrot_r !<

  real,   dimension(ilg,ilev)         :: xrso4_r !<
  real,   dimension(ilg,ilev)         :: xrssa_r !<
  real,   dimension(ilg,ilev)         :: xrssc_r !<
  real,   dimension(ilg,ilev)         :: xrdua_r !<
  real,   dimension(ilg,ilev)         :: xrduc_r !<
  real,   dimension(ilg,ilev)         :: xrbco_r !<
  real,   dimension(ilg,ilev)         :: xrbcy_r !<
  real,   dimension(ilg,ilev)         :: xroco_r !<
  real,   dimension(ilg,ilev)         :: xrocy_r !<

  real,   dimension(ilg,ilev)         :: pa_hrsrow_r
  real,   dimension(ilg,ilev)         :: pa_hrlrow_r
  real,   dimension(ilg,ilev)         :: pa_hrscrow_r
  real,   dimension(ilg,ilev)         :: pa_hrlcrow_r
  real,   dimension(ilg,ilev+2)       :: pa_fsaurol_r
  real,   dimension(ilg,ilev+2)       :: pa_fsadrol_r
  real,   dimension(ilg,ilev+2)       :: pa_flaurol_r
  real,   dimension(ilg,ilev+2)       :: pa_fladrol_r
  real,   dimension(ilg,ilev+2)       :: pa_fscurol_r
  real,   dimension(ilg,ilev+2)       :: pa_fscdrol_r
  real,   dimension(ilg,ilev+2)       :: pa_flcurol_r
  real,   dimension(ilg,ilev+2)       :: pa_flcdrol_r
  real,   dimension(ilg)              :: pa_fsgrol_r
  real,   dimension(ilg)              :: pa_fdlrol_r
  real,   dimension(ilg)              :: pa_flgrol_r
  real,   dimension(ilg)              :: pa_fdlcrol_r
  real,   dimension(ilg)              :: pa_csbrol_r
  real,   dimension(ilg)              :: pa_clbrol_r
  real,   dimension(ilg)              :: pa_fsrrol_r
  real,   dimension(ilg)              :: pa_fsrcrol_r
  real,   dimension(ilg)              :: pa_olrrol_r
  real,   dimension(ilg)              :: pa_olrcrol_r
  real,   dimension(ilg)              :: pa_fslorol_r
  real,   dimension(ilg)              :: pa_fsorol_r
  real,   dimension(ilg,im)           :: pa_fsgrot_r
  real,   dimension(ilg,im)           :: pa_flgrot_r
  real,   dimension(ilg,im)           :: pa_csbrot_r
  real,   dimension(ilg,im)           :: pa_clbrot_r
  !
  !    * spare arrays for rf_scenario defined as "AERORF".
  !
  real,dimension(ilg) :: exb1rol_r !<
  real,dimension(ilg) :: exb2rol_r !<
  real,dimension(ilg) :: exb3rol_r !<
  real,dimension(ilg) :: exb4rol_r !<
  real,dimension(ilg) :: exb5rol_r !<
  real,dimension(ilg) :: exbtrol_r !<
  real,dimension(ilg) :: odb1rol_r !<
  real,dimension(ilg) :: odb2rol_r !<
  real,dimension(ilg) :: odb3rol_r !<
  real,dimension(ilg) :: odb4rol_r !<
  real,dimension(ilg) :: odb5rol_r !<
  real,dimension(ilg) :: odbtrol_r !<
  real,dimension(ilg) :: odbvrol_r !<
  real,dimension(ilg) :: ofb1rol_r !<
  real,dimension(ilg) :: ofb2rol_r !<
  real,dimension(ilg) :: ofb3rol_r !<
  real,dimension(ilg) :: ofb4rol_r !<
  real,dimension(ilg) :: ofb5rol_r !<
  real,dimension(ilg) :: ofbtrol_r !<
  real,dimension(ilg) :: abb1rol_r !<
  real,dimension(ilg) :: abb2rol_r !<
  real,dimension(ilg) :: abb3rol_r !<
  real,dimension(ilg) :: abb4rol_r !<
  real,dimension(ilg) :: abb5rol_r !<
  real,dimension(ilg) :: abbtrol_r !<
  real,dimension(ilg) :: exs1rol_r !<
  real,dimension(ilg) :: exs2rol_r !<
  real,dimension(ilg) :: exs3rol_r !<
  real,dimension(ilg) :: exs4rol_r !<
  real,dimension(ilg) :: exs5rol_r !<
  real,dimension(ilg) :: exstrol_r !<
  real,dimension(ilg) :: ods1rol_r !<
  real,dimension(ilg) :: ods2rol_r !<
  real,dimension(ilg) :: ods3rol_r !<
  real,dimension(ilg) :: ods4rol_r !<
  real,dimension(ilg) :: ods5rol_r !<
  real,dimension(ilg) :: odstrol_r !<
  real,dimension(ilg) :: odsvrol_r !<
  real,dimension(ilg) :: ofs1rol_r !<
  real,dimension(ilg) :: ofs2rol_r !<
  real,dimension(ilg) :: ofs3rol_r !<
  real,dimension(ilg) :: ofs4rol_r !<
  real,dimension(ilg) :: ofs5rol_r !<
  real,dimension(ilg) :: ofstrol_r !<
  real,dimension(ilg) :: abs1rol_r !<
  real,dimension(ilg) :: abs2rol_r !<
  real,dimension(ilg) :: abs3rol_r !<
  real,dimension(ilg) :: abs4rol_r !<
  real,dimension(ilg) :: abs5rol_r !<
  real,dimension(ilg) :: abstrol_r !<
  !
  real :: const
  real :: csdf
  real :: fsgfact
  real :: fsgcfact
  real :: fssfact
  integer :: iactive_rt
  integer :: iexplvol  !< Switch for stratospheric aerosols (0 = don't use, 1 = use) \f$[unitless]\f$
  integer :: imam
  integer :: ii
  integer :: il
  integer :: irad_flux_profs
  integer :: iradforce
  integer :: isvaod  !< Switch to save extra aerosol diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$
  integer :: itilerad
  integer :: jk
  integer :: ll
  integer :: mtop
  integer :: nrf
  real :: cpograv
  !
  real, parameter :: cldwatmin = 0. !<
  real, parameter :: zero = 0.0
  !
  !     * fraction of incident solar radiation in visible and near-ir
  !     * spectral intervals (consistent with those used in new radiation)
  !
  real, dimension(nbs), parameter :: sun = [0.46288996, 0.32269499, 0.18182821, 0.032586781]
  !
  integer :: iosic
  integer :: iowat
  integer :: irlic
  integer :: irlwt
  integer :: iulak
  !
  !     * common blocks to hold index of water/ice tiles.
  !
  common /istind/ iulak, irlwt, irlic, iowat, iosic

  integer :: iswath !<
  integer :: nsubcol
  integer, dimension(ilg)            :: iceres !<
  real    :: savecosp
  !
  if (phys_options%aodpth) then
     isvaod = 1
  else
     isvaod = 0
  end if
!
!     * set integer :: switch to be passed to correlated-k in
!
  if (phys_options%mam) then
     imam = 1
  else
     imam = 0
  end if
  !
  !=======================================================================
  !     * set clouds (done every icsw steps).
  !
  !      if (lcsw .or. lclw) then
  call clouds18(ccld, pa%cldrow, pa%rhrow, pa%clwrow, &
                pa%cicrow, wcdw, wcdi, radeqvw, radeqvi, cldcdd, eta, &
                shj, dz, qlwc, qiwc, unotnd, hrow, zclf, zcdn, &
                sclfrow, scdnrow, slwcrow, pressg, bcyload, &
                il1, il2, ilg, ilev, lev,ipam)
  !
  call calcanu2 (anu, & ! output
                 ccld, qcwvar, il1, il2, ilg, ilev, mcica)  ! input
  !
  if (switch_gas_chem) then
  ! * Save cloud fractions for chemistry in case radiation is not called
  ! * at every timestep.
    pa%clifrow(il1:il2,1:ilev) = ccld(il1:il2,1:ilev)
  end if
  !
  !=======================================================================
  !     * compute the cloud subcolumns and properties every timestep.
  !       only used to compute the vertically integrated optical thickness
  !       at 550 nm as needed by the ocean albedo scheme.
  !       other cloud field diagnostics computed at radiation timestep.

  if (phys_options%use_mcica .or. phys_options%use_cosp) then
!   * have the random number generator produce a few numbers before we
!   * start to use it.  just to avoid potential issues in the first
!   * few numbers.

     do ii = 1, 30
        call kissvec(pa%iseedrow, randumb, il1, il2, ilg)
     end do

!      * define the information needed to describe the subgrid-scale
!      * clouds, i.e., decorrelation lengths and horizontal
!      * inhomogeneity.
!
     mtop = 1
     call prep_cld_gen2(sigma_qcw, rlc_cf, rlc_cw, & ! output
                        anu, & ! input
                        il1, il2, ilg, ilev)
!
!      * call the stochastic cloud generator.
!
     call cld_gen_driver3(ncldy, clw_sub, cic_sub, & ! output
                          rlc_cf, rlc_cw, sigma_qcw, & ! input
                          ipph, ioverlap, & ! input
                          pa%cldrow, shj, shtj, &
                          pa%clwrow, pa%cicrow, &
                          unotnd, pressg, pa%iseedrow, &
                          il1, il2, ilg, ilev, lev, nxloc, mtop)

!        * although it will increase the memory usage a bit,
!        * compute the cloud particle sizes for the cloud in each
!        * subcolumn generated by the cloud generator. this instead
!        *  of recomputing the particle size within the isccp
!        * simulator and the mcica radiation code.  will make it easier
!        * to keep track of what we are doing.

     call cld_particle_size_cld_gen2(rel_sub, rei_sub, & ! output
                                     cldcdd, radeqvw, radeqvi, & ! input
                                     clw_sub, cic_sub, &
                                     il1, il2, ilg, ilev, lev, nxloc, ipph_re)

  end if


  !=======================================================================
  !     * interpolate radiative ozone to model levels every radiation step.
  !
  if (lcsw .or. lclw) then
    call ozon15(ozphs,oztop,pa%ozrow,pressg,shtj,shj, &
                levoz,ilev,il1,il2,ilg,ioztyp)
    !
    iexplvol = 0
    if (phys_options%explvol) then
      iexplvol = 1

      if (ivtau == 2) then
!=======================================================================
!     * interpolate ethz stratospheric aerosols to model levels every
!     * radiation step.
!
         call int_vert_strat_aerosol_eth(sw_ext_sa, & ! output
                                    sw_ssa_sa, &
                                    sw_g_sa, &
                                    lw_abs_sa, &
                                    pa%w055_vtau_sa_rol, &
                                    pa%w110_vtau_sa_rol, &
                                    pa%w055_ext_gcm_sa_rol, &
                                    pa%w110_ext_gcm_sa_rol, &
                                    pa%sw_ext_sa_row, & ! input
                                    pa%sw_ssa_sa_row, &
                                    pa%sw_g_sa_row, &
                                    pa%lw_ext_sa_row, &
                                    pa%lw_ssa_sa_row, &
                                    pa%w055_ext_sa_row, &
                                    pa%w110_ext_sa_row, &
                                    pa%pressure_sa_row, &
                                    shtj, &
                                    shj, &
                                    dz, &
                                    pa%troprow, &
                                    pressg, &
                                    ilg, &
                                    il1, &
                                    il2, &
                                    lev, &
                                    ilev, &
                                    levsa, &
                                    nbs, &
                                    nbl)
      end if

    end if

    if (phys_options%use_mcica .or. phys_options%use_cosp) then

       if (phys_options%xtrals) then
! compute the 3d cloud microphysical properties
          call cloud_props_3d(pa%rliqrol, pa%ricerol, &
                              pa%cliqrol, & ! output
                              pa%cicerol,pa%rlncrol, &
                              clw_sub, cic_sub, rel_sub, & ! input
                              rei_sub, cldcdd, cldwatmin, ilg, il1, il2, ilev, nxloc)

! compute the cloud top effective radius for liquid and ice clouds

          call cloud_top_props(pa%reliqrol, pa%reicerol, &
                               pa%cldliqrol, & ! output
                               pa%cldicerol, pa%ctlncrol, &
                               pa%cllncrol, clw_sub, cic_sub, rel_sub, & ! input
                               rei_sub, cldcdd, dz, cldwatmin, ilg, il1, il2, ilev, nxloc)
       end if
       if (phys_options%use_mcica) then
          call total_cld_frac2(pa%cldtrol, pa%cldorol, &
                               pa%clwtrol, pa%cictrol, & ! output
                               clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
                               cldwatmin, ilg, il1, il2, ilev, nxloc)
       end if
    end if
!
    if (.not. phys_options%use_mcica) then
!     * copy cldtrol into cldorol since equivilent calculations
!     * cannot be easily reproduced in a non-mcica world.
!
       do il = il1, il2
         pa%cldorol(il) = pa%cldtrol(il)
       end do ! il
    end if
    !====================================================================
    !       * radiation calculations (only done every icsw steps).
    !
    !     * fill the ghg rox variables with mass mixing ratios from the
    !     * /tracer/ common block. this is a temporary kludge to get 3d
    !     * values of ghg variables into the radiation. once the radiation
    !     * has been tested and the need for advected co2 etc arises, some
    !     * or all of these arrays need to be converted to tracers.
    !
    co2rox (1:ilg,1:ilev) = rmco2
    ch4rox (1:ilg,1:ilev) = rmch4
    n2orox (1:ilg,1:ilev) = rmn2o
    f11rox (1:ilg,1:ilev) = rmf11
    f12rox (1:ilg,1:ilev) = rmf12
    f113rox(1:ilg,1:ilev) = rmf113
    f114rox(1:ilg,1:ilev) = rmf114

    if (phys_options%carbon) then
       if (phys_options%decoupled_rad_co2) then
!     for c4mip biogeochemically coupled simulation radiation sees pi co2 of 284.317 ppm
!     i.e. radiation is decoupled
           co2rox(il1:il2,1:ilev) = 284.317*1.5188126*1.e-6
       else
           co2rox(il1:il2,1:ilev) = xrow(il1:il2,1:ilev,ico2)
       end if
    end if
    !
    if (phys_options%radforce) then
      iradforce = 1
    else
      iradforce = 0
    end if
    if (phys_options%rad_flux_profs) then
      irad_flux_profs = 1 ! save radiative flux profiles
    else
      irad_flux_profs = 0 ! Don't save radiative flux profiles
    end if

    iactive_rt = 1
    !
    if (phys_options%pla) then
       if (phys_options%pfrc) then
          if (phys_options%amradfrc) then
             aerin(:,:,1) = pa%amldfrow
             aerin(:,:,2) = pa%reamfrow
             aerin(:,:,3) = pa%veamfrow
             aerin(:,:,4) = pa%fr1frow
             aerin(:,:,5) = pa%fr2frow
          else
             aerin(:,:,1) = pa%amldrow
             aerin(:,:,2) = pa%reamrow
             aerin(:,:,3) = pa%veamrow
             aerin(:,:,4) = pa%fr1row
             aerin(:,:,5) = pa%fr2row
          end if
          if (phys_options%ssradfrc) then
             aerin(:,:,6) = pa%ssldfrow
             aerin(:,:,7) = pa%ressfrow
             aerin(:,:,8) = pa%vessfrow
          else
             aerin(:,:,6) = pa%ssldrow
             aerin(:,:,7) = pa%ressrow
             aerin(:,:,8) = pa%vessrow
          end if
          if (phys_options%dsradfrc) then
              aerin(:,:,9)  = pa%dsldfrow
              aerin(:,:,10) = pa%redsfrow
              aerin(:,:,11) = pa%vedsfrow
          else
              aerin(:,:,9)  = pa%dsldrow
              aerin(:,:,10) = pa%redsrow
              aerin(:,:,11) = pa%vedsrow
          end if
          if (phys_options%bcradfrc) then
              aerin(:,:,12) = pa%bcldfrow
              aerin(:,:,13) = pa%rebcfrow
              aerin(:,:,14) = pa%vebcfrow
          else
              aerin(:,:,12) = pa%bcldrow
              aerin(:,:,13) = pa%rebcrow
              aerin(:,:,14) = pa%vebcrow
          end if
          if (phys_options%ocradfrc) then
              aerin(:,:,15) = pa%ocldfrow
              aerin(:,:,16) = pa%reocfrow
              aerin(:,:,17) = pa%veocfrow
          else
              aerin(:,:,15) = pa%ocldrow
              aerin(:,:,16) = pa%reocrow
              aerin(:,:,17) = pa%veocrow
          end if
       else
          aerin(:,:,1)  = pa%amldrow
          aerin(:,:,2)  = pa%reamrow
          aerin(:,:,3)  = pa%veamrow
          aerin(:,:,4)  = pa%fr1row
          aerin(:,:,5)  = pa%fr2row
          aerin(:,:,6)  = pa%ssldrow
          aerin(:,:,7)  = pa%ressrow
          aerin(:,:,8)  = pa%vessrow
          aerin(:,:,9)  = pa%dsldrow
          aerin(:,:,10) = pa%redsrow
          aerin(:,:,11) = pa%vedsrow
          aerin(:,:,12) = pa%bcldrow
          aerin(:,:,13) = pa%rebcrow
          aerin(:,:,14) = pa%vebcrow
          aerin(:,:,15) = pa%ocldrow
          aerin(:,:,16) = pa%reocrow
          aerin(:,:,17) = pa%veocrow
       end if
    else
       aerin(:,:,1) = xrow(:,:,iso4)
       aerin(:,:,2) = xrow(:,:,issa)
       aerin(:,:,3) = xrow(:,:,issc)
       aerin(:,:,4) = xrow(:,:,idua)
       aerin(:,:,5) = xrow(:,:,iduc)
       aerin(:,:,6) = xrow(:,:,ibco)
       aerin(:,:,7) = xrow(:,:,ibcy)
       aerin(:,:,8) = xrow(:,:,ioco)
       aerin(:,:,9) = xrow(:,:,iocy)
    end if

    itilerad=1
    if (itilerad == 0)    call xit('RADIATION_DRIVER', -1)
    call raddriv10(pa%hrsrow, pa%hrlrow, pa%hrscrow, pa%hrlcrow, &
                   hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row, &
                   hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow, &
                   pa%fsaurol,pa%fsadrol,pa%flaurol,pa%fladrol,   &
                   pa%fscurol,pa%fscdrol,pa%flcurol,pa%flcdrol,   &
                   pa%fsgrol, pa%fsdrol, pa%fsfrol, pa%fsvrol,    &
                   pa%fsirol, pa%fdlrol, pa%flgrol, pa%fdlcrol,   &
                   pa%csbrol, pa%clbrol, pa%fsrrol, pa%fsrcrol,   &
                   pa%olrrol, pa%olrcrol, pa%parrol, pa%csdrol,   &
                   pa%csfrol, pa%fslorol, pa%fsamrol, pa%flamrol, &
                   pa%fsorol, pa%fsdbrol, pa%fsfbrol, pa%csdbrol, &
                   pa%csfbrol, pa%fssbrol,pa%fsscbrol,pa%wrkarol, &
                   pa%wrkbrol, pa%fsgrot, pa%fsdrot, pa%fsfrot,   &
                   pa%fsvrot, pa%fsirot, pa%fdlrot, pa%flgrot,    &
                   pa%fdlcrot, pa%csbrot, pa%clbrot,              &
                   pa%parrot, pa%csdrot, pa%csfrot,               &
                   pa%fsdbrot, pa%fsfbrot, pa%csdbrot, pa%csfbrot,&
                   pa%fssbrot, pa%fsscbrot,pa%tbndrol,pa%ea55rol, &
                   shtj, tfrow, shj, dshj, dz, unotnd, ozphs, &
                   qc, co2rox, ch4rox, n2orox, &
                   f11rox, f12rox, f113rox, f114rox, &
                   ccld, rhc, anu, eta, aerin, idimr, ipam, &
                   pa%exb1rol,pa%exb2rol,pa%exb3rol, &
                   pa%exb4rol,pa%exb5rol,pa%exbtrol, &
                   pa%odb1rol,pa%odb2rol,pa%odb3rol, &
                   pa%odb4rol,pa%odb5rol,pa%odbtrol,pa%odbvrol, &
                   pa%ofb1rol,pa%ofb2rol,pa%ofb3rol, &
                   pa%ofb4rol,pa%ofb5rol,pa%ofbtrol, &
                   pa%abb1rol,pa%abb2rol,pa%abb3rol, &
                   pa%abb4rol,pa%abb5rol,pa%abbtrol, &
                   pa%exs1rol,pa%exs2rol,pa%exs3rol, &
                   pa%exs4rol,pa%exs5rol,pa%exstrol, &
                   pa%ods1rol,pa%ods2rol,pa%ods3rol, &
                   pa%ods4rol,pa%ods5rol,pa%odstrol,pa%odsvrol, &
                   pa%ofs1rol,pa%ofs2rol,pa%ofs3rol, &
                   pa%ofs4rol,pa%ofs5rol,pa%ofstrol, &
                   pa%abs1rol,pa%abs2rol,pa%abs3rol, &
                   pa%abs4rol,pa%abs5rol,pa%abstrol, &
                   isvaod,imam, &
                   pa%salbrol, pa%csalrol, pressg, pa%gtrow, oztop, pa%cszrol, &
                   solv, iexplvol, ivtau, pa%vtaurow, pa%troprow, &
                   sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa, &
                   pa%emisrow, pa%cldtrol, radj, wcdw, &
                   rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                   pa%salbrot, pa%csalrot, pa%emisrot, pa%gtrot, pa%farerot, &
                   colnum_sw, colnum_lw, max_sam, pa%iseedrow, &
                   lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
                   solar_c, cldwatmin, ivers, jlat, kount, &
                   mcica, iradforce, irad_flux_profs, iactive_rt, &
                   itilerad, switch_solar_refraction, switch_zero_thermal_source)
    !
    if (phys_options%use_cosp) then
      savecosp = 1./real(israd/iscosp)
      iceres(il1:il2) = 1
      iswath          = 0
      if (lscosp) then
         call cosp_sim_driver(clw_sub, & ! cloud liquid water   (subcolumn input)
                              cic_sub, & ! cloud ice water
                              rel_sub, & ! liquid particle sizes
                              rei_sub, & ! ice particle sizes
                              tfrow, & ! interface temperatures
                              rmixrol, & ! rain mixing ratios   (3d input)
                              smixrol, & ! snow mixing ratios
                              rrefrol, & ! mean rain particle size
                              srefrol, & ! mean snow particle size
                              qc, & ! specific humidity
                              hrow, & ! relative humidity
                              unotnd, & ! temperature consistent with radiation
                              ozphs, & ! ozone
                              shj, &
                              shtj, &
                              cldcdd, & ! liquid cloud droplet number concentration
                              pa%phisrow, & ! geopotential height of surface
                              pressg, & ! surface pressure ! 2d input
                              pa%cszrol, & ! cosine of solar zenith angle
                              pa%gtrow, & ! surface temperature
                              pa%farerot(:,iowat), & ! open ocean fraction
                              pa%emisrow, & ! surface emissivity
                              radj, & ! latitude in radians
                              dlonrow, & ! longitide in degrees
                              iceres, & ! flag that gridbox under swath
                              llidar, & ! lidar vertical grid
                              lradar, & ! radar vertical grid
                              llidartemp, & ! lidar temperature grid
                              il1, & ! sizes, cutoffs and flags
                              il2, &
                              ilg, &
                              ilev, &
                              lev, &
                              nxloc, &
                              jlat, &
                              nsubcol, &
                              cldwatmin, &
                              savecosp, &
                              iswath)

! accumulate non-standard fields used by cosp

         do jk = 1, ilev
            do il = il1, il2
               pa%rmixrow(il,jk) = pa%rmixrow(il,jk)+rmixrol(il,jk)*savecosp
               pa%smixrow(il,jk) = pa%smixrow(il,jk)+smixrol(il,jk)*savecosp
               pa%rrefrow(il,jk) = pa%rrefrow(il,jk)+rrefrol(il,jk)*savecosp
               pa%srefrow(il,jk) = pa%srefrow(il,jk)+srefrol(il,jk)*savecosp
            end do
         end do
      end if
    end if
!
    if (phys_options%mam) then
!
!     * since victor has not treat ch4, put it into hrsh2o(j,k,3) for now.
!     * when/if he does, remove this loop and pass in hrsch4 (not passed
!     * currently !).
!
       do jk = 1, ilev
          do il = il1, il2
             hrsh2orow(il,jk,3) = hrsh2orow(il,jk,3) + hrsch4row(il,jk)
          end do
       end do
!
!     * store correlated-k ("LTE") heating rates into work arrays to
!     * be subsequently used to calculated non-lte vertically-integrated
!     * heating.
!
       do jk = 1, ilev
          do il = il1, il2
             hrslte(il,jk) = pa%hrsrow(il,jk)
             hrllte(il,jk) = pa%hrlrow(il,jk)
          end do
      end do
!
      call mamrad4(pa%hrsrow, pa%hrlrow, &
                   hrsh2orow, hrso3row, hrsco2row, hrso2row, &
                   hrlh2orow, hrlo3row, hrlco2row, hrlch4row, hrln2orow, &
                   unotnd, pa%cszrol, &
                   xvf, pvf, o2vf, cn2vf, ovf, amuvf, &
                   cpvf, gvf, co2vf, &
                   effh, effsrc, to2, effo2nir, &
                   x1chem, x2chem, dxchem, wchem, k1chem, &
                   wwvs2, wwvs3, wco2s, wco2st, &
                   wwvl3, wch4l, wo3l, k1co2s, k2co2s, &
                   pdr, pcd, idr, icd, &
                   co2_ppm, ilev, ilg, il1, il2)
!
!     * integrate in vertical the difference between resulting {hrs,hrl}
!     * and values stored before mam radiation, to get atmospheric
!     * absorption due to non-lte for budget purposes.
!
      do il = il1, il2
         pa%fsanrol(il) = dshj(il,1) * (pa%hrsrow(il,1)-hrslte(il,1))
         pa%flanrol(il) = dshj(il,1) * (pa%hrlrow(il,1)-hrllte(il,1))
      end do
!
!     * process remaining levels and accumulate sigma vertical integrals.
!
      do jk = 2, ilev
         do il = il1, il2
            pa%fsanrol(il) = pa%fsanrol(il) + dshj(il,jk) * &
                                       (pa%hrsrow(il,jk) - hrslte(il,jk))
            pa%flanrol(il) = pa%flanrol(il) + dshj(il,jk) * &
                                       (pa%hrlrow(il,jk) - hrllte(il,jk))
         end do
      end do
    else
!
!     * zero out field representing non-lte radiation absorbed flux, so
!     * that subsequent vertical integral of these fields work transparently
!     * with/without non-lte radiation.
!
      do jk = 1, ilev
         do il = il1, il2
            pa%fsanrol(il) = 0.
            pa%flanrol(il) = 0.
         end do
      end do
    end if
    !
    if (phys_options%radforce) then
!
!       * do extra radiation calculations to determine the lw/sw
!       * clear/all sky radiative fluxes associated with a specified
!       * perturbation, holding all other variables as they were in
!       * the first radiation calculation
!
       do nrf = 1, nrfp
          !--- use temporary space for the following variables so that values
          !--- determined from the first radiation call are not overwitten
          fsdrol_r(:) = 0.0
          fsfrol_r(:) = 0.0
          fsvrol_r(:) = 0.0
          fsirol_r(:) = 0.0
          parrol_r(:) = 0.0
          csdrol_r(:) = 0.0
          csfrol_r(:) = 0.0
          hrsco2row_r(:,:)   = 0.0
          hrsch4row_r(:,:)   = 0.0
          hrlo3row_r (:,:)   = 0.0
          hrlch4row_r(:,:)   = 0.0
          hrln2orow_r(:,:)   = 0.0
          hrso3row_r (:,:,:) = 0.0
          hrsh2orow_r(:,:,:) = 0.0
          hrlh2orow_r(:,:,:) = 0.0
          hrso2row_r (:,:,:) = 0.0
          hrlco2row_r(:,:,:) = 0.0
          fsamrol_r(:) = 0.0
          flamrol_r(:) = 0.0

          !--- assign thermodynamic mid layer (throw_r) and layer interface
          !--- (tfrow_r) temperatures for the current rf perturbation
          if (rf_adj) then
            !--- adjusted radiative forcing
            !--- add t_* - t_o to the current control temp
            !--- using wrk_r as temporary space
            wrk_r(il1:il2,1:ilev) = unotnd(il1:il2,1:ilev) &
                             + pa%rdtrom_r(il1:il2,1:ilev,nrf)
            call thcal4 (tfrow_r, wrk_r, pa%gtrow, &
                         shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
            throw_r(il1:il2,1:ilev) = wrk_r(il1:il2,1:ilev)
          else
            call thcal4 (tfrow_r, unotnd, pa%gtrow, &
                         shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
            throw_r(il1:il2,1:ilev) = unotnd(il1:il2,1:ilev)
          end if

        !--- get ghg concentrations in mass mixing ratios for this scenario type
          call ghg_scenario3(nrf, solar_c_t, rmco2_t, rmch4_t, rmn2o_t, rmf11_t, rmf12_t, &
                             rmf113_t, rmf114_t, &
                             rmso4, rmssa, rmssc, rmdua, rmduc, rmbco, rmbcy, rmoco, rmocy, &
                             rmai, rmso4i, rmoci, rmbci, rmoc, rmbc, rmdu, rmss)
!
          do jk=1,ilev
             do il=il1,il2
                xrso4_r(il,jk)=xrow(il,jk,iso4)*rmso4
                xrbco_r(il,jk)=xrow(il,jk,ibco)*rmbco
                xrbcy_r(il,jk)=xrow(il,jk,ibcy)*rmbcy
                xroco_r(il,jk)=xrow(il,jk,ioco)*rmoco
                xrocy_r(il,jk)=xrow(il,jk,iocy)*rmocy
                xrssa_r(il,jk)=xrow(il,jk,issa)*rmssa
                xrssc_r(il,jk)=xrow(il,jk,issc)*rmssc
                xrdua_r(il,jk)=xrow(il,jk,idua)*rmdua
                xrduc_r(il,jk)=xrow(il,jk,iduc)*rmduc
             end do
          end do
!
!       * fill the ghg rox variables with mass mixing ratios RF's ghg_scenario3
!       * This is a temporary kludge to get 3d values of ghg variables into the
!       * radiation. Once the radiation has been tested and the need for advected
!       * co2 etc arises, some or all of these arrays need to be converted to tracers.
!
          co2rox (1:ilg,1:ilev) = rmco2_t
          ch4rox (1:ilg,1:ilev) = rmch4_t
          n2orox (1:ilg,1:ilev) = rmn2o_t
          f11rox (1:ilg,1:ilev) = rmf11_t
          f12rox (1:ilg,1:ilev) = rmf12_t
          f113rox(1:ilg,1:ilev) = rmf113_t
          f114rox(1:ilg,1:ilev) = rmf114_t

        !--- parrol (photosynthetic active radiation) is assigned in raddriv6
        !--- and gets carried between calls to physics via pack/unpack but is
        !--- zeroed each time it goes into raddriv5 and it does not appear
        !--- to be used else where in the code. use a temp variable parrol_r
        !--- for this call just to be safe.

          iactive_rt = 0
          if (.not. phys_options%pla) then
             aerin(:,:,1) = xrso4_r(:,:)
             aerin(:,:,2) = xrssa_r(:,:)
             aerin(:,:,3) = xrssc_r(:,:)
             aerin(:,:,4) = xrdua_r(:,:)
             aerin(:,:,5) = xrduc_r(:,:)
             aerin(:,:,6) = xrbco_r(:,:)
             aerin(:,:,7) = xrbcy_r(:,:)
             aerin(:,:,8) = xroco_r(:,:)
             aerin(:,:,9) = xrocy_r(:,:)
          else
             if (phys_options%pam) then
                if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
                   aerin(:,:,1) = pa%amldrow
                   aerin(:,:,2) = pa%reamrow
                   aerin(:,:,3) = pa%veamrow
                   aerin(:,:,4) = pa%fr1row
                   aerin(:,:,5) = pa%fr2row
                else if (nint(rmso4i)==0 .and. nint(rmbci)==0 .and. nint(rmoci)==0) then
                   aerin(:,:,1) = 0.
                   aerin(:,:,2) = pa%reamrow
                   aerin(:,:,3) = pa%veamrow
                   aerin(:,:,4) = pa%fr1row
                   aerin(:,:,5) = pa%fr2row
                else if (nint(rmso4i)==0 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
                   aerin(:,:,1) = pa%sulirow
                   aerin(:,:,2) = pa%rsuirow
                   aerin(:,:,3) = pa%vsuirow
                   aerin(:,:,4) = pa%f1surow
                   aerin(:,:,5) = pa%f2surow
                else if (nint(rmso4i)==1 .and. nint(rmbci)==0 .and. nint(rmoci)==1) then
                   aerin(:,:,1) = pa%bclirow
                   aerin(:,:,2) = pa%rbcirow
                   aerin(:,:,3) = pa%vbcirow
                   aerin(:,:,4) = pa%f1bcrow
                   aerin(:,:,5) = pa%f2bcrow
                else if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==0) then
                   aerin(:,:,1) = pa%oclirow
                   aerin(:,:,2) = pa%rocirow
                   aerin(:,:,3) = pa%vocirow
                   aerin(:,:,4) = pa%f1ocrow
                   aerin(:,:,5) = pa%f2ocrow
                else
                   call xit('RADIATION_DRIVER',-2)
                end if
                aerin(:,:,6) = pa%ssldrow*rmss
                aerin(:,:,7) = pa%ressrow*rmss
                aerin(:,:,8) = pa%vessrow*rmss
                aerin(:,:,9) = pa%dsldrow*rmdu
                aerin(:,:,10) = pa%redsrow*rmdu
                aerin(:,:,11) = pa%vedsrow*rmdu
                aerin(:,:,12) = pa%bcldrow*rmbc
                aerin(:,:,13) = pa%rebcrow*rmbc
                aerin(:,:,14) = pa%vebcrow*rmbc
                aerin(:,:,15) = pa%ocldrow*rmoc
                aerin(:,:,16) = pa%reocrow*rmoc
                aerin(:,:,17) = pa%veocrow*rmoc
             else
                if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
                  aerin(:,:,1) = pa%amldfrow
                  aerin(:,:,2) = pa%reamfrow
                  aerin(:,:,3) = pa%veamfrow
                  aerin(:,:,4) = pa%fr1frow
                  aerin(:,:,5) = pa%fr2frow
                else if (nint(rmso4i)==0 .and. nint(rmbci)==0 .and. nint(rmoci)==0) then
                  aerin(:,:,1) = 0.
                  aerin(:,:,2) = pa%reamfrow
                  aerin(:,:,3) = pa%veamfrow
                  aerin(:,:,4) = pa%fr1frow
                  aerin(:,:,5) = pa%fr2frow
                else
                  call xit('RADIATION_DRIVER',-3)
                end if
                aerin(:,:,6) = pa%ssldfrow*rmss
                aerin(:,:,7) = pa%ressfrow*rmss
                aerin(:,:,8) = pa%vessfrow*rmss
                aerin(:,:,9) = pa%dsldfrow*rmdu
                aerin(:,:,10) = pa%redsfrow*rmdu
                aerin(:,:,11) = pa%vedsfrow*rmdu
                aerin(:,:,12) = pa%bcldfrow*rmbc
                aerin(:,:,13) = pa%rebcfrow*rmbc
                aerin(:,:,14) = pa%vebcfrow*rmbc
                aerin(:,:,15) = pa%ocldfrow*rmoc
                aerin(:,:,16) = pa%reocfrow*rmoc
                aerin(:,:,17) = pa%veocfrow*rmoc
             end if
          end if


! for "VOL" radiative forcing zero out the optical properties

          if (trim(adjustl(rf_scenario))=='VOL') then
             sw_ext_sa_r(:,:,:)  = 0.0
             sw_ssa_sa_r(:,:,:)  = 0.0
             sw_g_sa_r(:,:,:)    = 0.0
             lw_abs_sa_r(:,:,:)  = 0.0

             vtaurow_r(:)        = 0.0
          else
             sw_ext_sa_r(:,:,:)  = sw_ext_sa(:,:,:)
             sw_ssa_sa_r(:,:,:)  = sw_ssa_sa(:,:,:)
             sw_g_sa_r(:,:,:)    = sw_g_sa(:,:,:)
             lw_abs_sa_r(:,:,:)  = lw_abs_sa(:,:,:)

             vtaurow_r(:)        = pa%vtaurow(:)
          end if

! for the "GHAN" radiative forcing zero out aerin (no aerosols, "clean-clear" forcing).
! if "4XCO2_GHAN" and nrf=2 the zero out aerin

          if (trim(adjustl(rf_scenario))=='GHAN') then
             aerin(:,:,:) = 0.0

! stratospheric (volcanic) aerosols
             sw_ext_sa_r(:,:,:)  = 0.0
             sw_ssa_sa_r(:,:,:)  = 0.0
             sw_g_sa_r(:,:,:)    = 0.0
             lw_abs_sa_r(:,:,:)  = 0.0

             vtaurow_r(:)        = 0.0
          end if

          if (trim(adjustl(rf_scenario)) == '4XCO2_GHAN' .and. nrf == 2) then
             aerin(:,:,:) = 0.0

! stratospheric (volcanic) aerosols
             sw_ext_sa_r(:,:,:)  = 0.0
             sw_ssa_sa_r(:,:,:)  = 0.0
             sw_g_sa_r(:,:,:)    = 0.0
             lw_abs_sa_r(:,:,:)  = 0.0

             vtaurow_r(:)        = 0.0
          end if

          itilerad = 1

          call raddriv10(pa_hrsrow_r, pa_hrlrow_r, pa_hrscrow_r, pa_hrlcrow_r, &
                         hrsh2orow_r, hrso3row_r, hrsco2row_r, hrso2row_r,  hrsch4row_r, &
                         hrlh2orow_r, hrlo3row_r, hrlco2row_r, hrlch4row_r, hrln2orow_r, &
                         pa_fsaurol_r, pa_fsadrol_r, pa_flaurol_r, pa_fladrol_r, &
                         pa_fscurol_r, pa_fscdrol_r, pa_flcurol_r, pa_flcdrol_r, &
                         pa_fsgrol_r, fsdrol_r, fsfrol_r, fsvrol_r, fsirol_r, &
                         pa_fdlrol_r, pa_flgrol_r, pa_fdlcrol_r, pa_csbrol_r, &
                         pa_clbrol_r, pa_fsrrol_r, pa_fsrcrol_r, pa_olrrol_r, pa_olrcrol_r, &
                         parrol_r, csdrol_r, csfrol_r, pa_fslorol_r, fsamrol_r, &
                         flamrol_r, pa_fsorol_r, fsdbrol_r, fsfbrol_r, csdbrol_r, csfbrol_r, &
                         fssbrol_r, fsscbrol_r, wrkarol_r, wrkbrol_r, &
                         pa_fsgrot_r, fsdrot_r, fsfrot_r, fsvrot_r, &
                         fsirot_r, fdlrot_r, pa_flgrot_r, fdlcrot_r, &
                         pa_csbrot_r, pa_clbrot_r, parrot_r, csdrot_r, csfrot_r, &
                         fsdbrot_r, fsfbrot_r, csdbrot_r, csfbrot_r, &
                         fssbrot_r, fsscbrot_r, tbndrol_r, ea55rol_r, &
                         shtj, tfrow_r, shj, dshj, dz, throw_r, ozphs, &
                         qc, co2rox, ch4rox, n2orox, &
                         f11rox, f12rox, f113rox, f114rox, &
                         ccld, rhc, anu, eta, aerin, idimr, ipam, &
                         exb1rol_r, exb2rol_r, exb3rol_r, exb4rol_r, exb5rol_r, exbtrol_r, &
                         odb1rol_r, odb2rol_r, odb3rol_r, odb4rol_r, odb5rol_r, odbtrol_r, &
                         odbvrol_r, &
                         ofb1rol_r, ofb2rol_r, ofb3rol_r, ofb4rol_r, ofb5rol_r, ofbtrol_r, &
                         abb1rol_r, abb2rol_r, abb3rol_r, abb4rol_r, abb5rol_r, abbtrol_r, &
                         exs1rol_r, exs2rol_r, exs3rol_r, exs4rol_r, exs5rol_r, exstrol_r, &
                         ods1rol_r, ods2rol_r, ods3rol_r, ods4rol_r, ods5rol_r, odstrol_r, &
                         odsvrol_r, &
                         ofs1rol_r, ofs2rol_r, ofs3rol_r, ofs4rol_r, ofs5rol_r, ofstrol_r, &
                         abs1rol_r, abs2rol_r, abs3rol_r, abs4rol_r, abs5rol_r, abstrol_r, &
                         isvaod, imam, &
                         pa%salbrol, pa%csalrol, pressg, pa%gtrow, oztop, pa%cszrol, &
                         solv, iexplvol, ivtau, vtaurow_r, pa%troprow, &
                         sw_ext_sa_r, sw_ssa_sa_r, sw_g_sa_r, lw_abs_sa_r, &
                         pa%emisrow, pa%cldtrol, radj, wcdw, &
                         rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                         pa%salbrot, pa%csalrot, pa%emisrot, &
                         pa%gtrot, pa%farerot, &
                         colnum_sw, colnum_lw, max_sam, pa%iseedrow, &
                         lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
                         solar_c_t, cldwatmin, ivers, jlat, kount, &
                         mcica, iradforce, irad_flux_profs, iactive_rt, &
                         itilerad, switch_solar_refraction, switch_zero_thermal_source)

          do il = il1, il2
            !--- assign "ROL_R" variables as needed.
             fssfact           = max((fsvrol_r(il)+fsirol_r(il)), zero)
             pa%fssrol_r(il,nrf)  = fssfact
             csdf              = csdrol_r(il) + csfrol_r(il)
             pa%fsscrol_r(il,nrf) = max(csdf, zero)
          end do  ! il

          pa%hrsrow_r(:,:,nrf)  = pa_hrsrow_r
          pa%hrlrow_r(:,:,nrf)  = pa_hrlrow_r
          pa%hrscrow_r(:,:,nrf) = pa_hrscrow_r
          pa%hrlcrow_r(:,:,nrf) = pa_hrlcrow_r
          pa%fsaurol_r(:,:,nrf) = pa_fsaurol_r
          pa%fsadrol_r(:,:,nrf) = pa_fsadrol_r
          pa%flaurol_r(:,:,nrf) = pa_flaurol_r
          pa%fladrol_r(:,:,nrf) = pa_fladrol_r
          pa%fscurol_r(:,:,nrf) = pa_fscurol_r
          pa%fscdrol_r(:,:,nrf) = pa_fscdrol_r
          pa%flcurol_r(:,:,nrf) = pa_flcurol_r
          pa%flcdrol_r(:,:,nrf) = pa_flcdrol_r
          pa%fsgrol_r(:,nrf)  = pa_fsgrol_r
          pa%fdlrol_r(:,nrf)  = pa_fdlrol_r
          pa%flgrol_r(:,nrf)  = pa_flgrol_r
          pa%fdlcrol_r(:,nrf) = pa_fdlcrol_r
          pa%csbrol_r(:,nrf)  = pa_csbrol_r
          pa%clbrol_r(:,nrf)  = pa_clbrol_r
          pa%fsrrol_r(:,nrf)  = pa_fsrrol_r
          pa%fsrcrol_r(:,nrf) = pa_fsrcrol_r
          pa%olrrol_r(:,nrf)  = pa_olrrol_r
          pa%olrcrol_r(:,nrf) = pa_olrcrol_r
          pa%fslorol_r(:,nrf) = pa_fslorol_r
          pa%fsorol_r(:,nrf)  = pa_fsorol_r
          pa%fsgrot_r(:,:,nrf) = pa_fsgrot_r
          pa%flgrot_r(:,:,nrf) = pa_flgrot_r
          pa%csbrot_r(:,:,nrf) = pa_csbrot_r
          pa%clbrot_r(:,:,nrf) = pa_clbrot_r

       end do ! nrf

    end if
  end if

  !
  !     * compute the cloud optical thickness at 550 nm.  to be used to compute the
  !       ocean albedo, aka the wrkb field.
  !

  if (phys_options%use_mcica) then
     call compute_cld_tau(pa%wrkbrol, pa%cldarol, & ! output
                          clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
                          pa%wrkarol,cldwatmin, ilg, il1, il2, ilev, &
                          nxloc, nbs)

     pa%cldarow(il1:il2) = pa%cldarow(il1:il2) + pa%cldarol(il1:il2) * saverad
  end if

  !
  !     * accumulate other radiation diagnostic fields.
  !
  cpograv = cpres / grav
  do il = il1, il2
    const      = cpograv*pressg(il)
    pa%fsorow(il)= pa%fsorow(il) + (max(pa%fsorol(il), zero)) * saverad
    pa%flamrow(il)= pa%flamrow(il) + pa%flamrol(il)*saverad
    pa%fsamrow(il)= pa%fsamrow(il) + pa%fsamrol(il)*saverad
    pa%flanrow(il)= pa%flanrow(il) + const*pa%flanrol(il)*saverad
    pa%fsanrow(il)= pa%fsanrow(il) + const*pa%fsanrol(il)*saverad
    pa%fslorow(il)= pa%fslorow(il) + pa%fslorol(il)*saverad
    fsgfact    = max(pa%fsgrol(il), zero)
    pa%fsgrow(il) = pa%fsgrow(il) + fsgfact*saverad
    !
    !       * the input solar radiation is stored in "OFSG" for the
    !       * purposes of the coupled ocean model.
    !
    pa%ofsgrol(il)= pa%ofsgrol(il)+ fsgfact*savebeg
    pa%fsgirol(il)= pa%fsgirol(il)+ pa%fsgrot(il,iosic)*savebeg
    pa%fsgorol(il)= pa%fsgorol(il)+ pa%fsgrot(il,iowat)*savebeg
    pa%fsdrow(il) = pa%fsdrow(il) + (max(pa%fsdrol(il), zero)) * saverad
    pa%fsvrow(il) = pa%fsvrow(il) + (max(pa%fsvrol(il), zero)) * saverad
    fssfact    = max((pa%fsvrol(il)+pa%fsirol(il)), zero)
    pa%fssrow(il) = pa%fssrow(il) + fssfact * saverad
    pa%fdlrow(il) = pa%fdlrow(il) + pa%fdlrol(il) * saverad
    pa%flgrow(il) = pa%flgrow(il)  + pa%flgrol(il)  * saverad
    pa%cldtrow(il)= pa%cldtrow(il) + pa%cldtrol(il) * saverad
    pa%cldorow(il)= pa%cldorow(il) + pa%cldorol(il) * saverad
    pa%clwtrow(il)= pa%clwtrow(il) + pa%clwtrol(il) * saverad
    pa%cictrow(il)= pa%cictrow(il) + pa%cictrol(il) * saverad
    pa%fsrrow(il) = pa%fsrrow (il) + (max(pa%fsrrol (il), zero)) * saverad
    pa%fsrcrow(il)= pa%fsrcrow(il) + (max(pa%fsrcrol(il), zero)) * saverad
    pa%olrrow(il) = pa%olrrow (il) + pa%olrrol(il)  * saverad
    pa%olrcrow(il)= pa%olrcrow(il) + pa%olrcrol(il) * saverad
    fsgcfact   = max(pa%csbrol(il), zero)
    csdf       = pa%csdrol (il) + pa%csfrol(il)
    pa%fsgcrow(il)= pa%fsgcrow(il) + fsgcfact * saverad
    pa%flgcrow(il)= pa%flgcrow(il) + pa%clbrol(il) * saverad
    pa%fsscrow(il)= pa%fsscrow(il) + (max(csdf, zero))       * saverad
    pa%fsdcrow(il)= pa%fsdcrow(il) + (max(pa%csdrol(il), zero)) * saverad
    pa%fdlcrow(il)= pa%fdlcrow(il) + pa%fdlcrol(il) * saverad
    !
    pa%cldt3hrow(il)=pa%cldt3hrow(il) + pa%cldtrol(il)*save3hr
    pa%fdl3hrow (il)=pa%fdl3hrow (il) + pa%fdlrol (il)*save3hr
    pa%fdlc3hrow(il)=pa%fdlc3hrow(il) + pa%fdlcrol(il)*save3hr
    pa%flg3hrow (il)=pa%flg3hrow (il) + pa%flgrol (il)*save3hr
    pa%fss3hrow (il)=pa%fss3hrow (il) + fssfact    *save3hr
    pa%fssc3hrow(il)=pa%fssc3hrow(il) + (max(csdf, zero))      * save3hr
    pa%fsd3hrow (il)=pa%fsd3hrow (il) + (max(pa%fsdrol(il), zero))* save3hr
    pa%fsg3hrow (il)=pa%fsg3hrow (il) + fsgfact    *save3hr
    pa%fsgc3hrow(il)=pa%fsgc3hrow(il) + fsgcfact   *save3hr

    pa%olr3hrow(il)  = pa%olr3hrow (il)  + pa%olrrol(il)*save3hr
    pa%fsr3hrow(il)  = pa%fsr3hrow (il) &
                        + (max(pa%fsrrol (il), zero))*save3hr
    pa%olrc3hrow(il) = pa%olrc3hrow (il) + pa%olrcrol(il) * save3hr
    pa%fsrc3hrow(il) = pa%fsrc3hrow(il) &
                        + (max(pa%fsrcrol(il), zero))*save3hr
    pa%fso3hrow(il)  = pa%fso3hrow(il) + (max(pa%fsorol(il), zero)) * save3hr
    pa%clwt3hrow(il) = pa%clwt3hrow(il) + pa%clwtrol(il) * save3hr
    pa%cict3hrow(il) = pa%cict3hrow(il) + pa%cictrol(il) * save3hr

    pa%fssrol (il)    = fssfact
    pa%fsscrol(il)    = max(csdf, zero)
    pa%fsgcrol(il)    = fsgcfact

    pa%baltrol(il)    = max(pa%fsorol(il)-pa%fsrrol(il)-pa%olrrol(il), zero)

  end do

  if (phys_options%rad_flux_profs) then
! accumulate radiative flux profiles
      do jk = 1, ilev+2
         do il = il1, il2
            pa%fsaurow(il,jk) = pa%fsaurow(il,jk) + pa%fsaurol(il,jk)*saverad
            pa%fsadrow(il,jk) = pa%fsadrow(il,jk) + pa%fsadrol(il,jk)*saverad
            pa%flaurow(il,jk) = pa%flaurow(il,jk) + pa%flaurol(il,jk)*saverad
            pa%fladrow(il,jk) = pa%fladrow(il,jk) + pa%fladrol(il,jk)*saverad
            pa%fscurow(il,jk) = pa%fscurow(il,jk) + pa%fscurol(il,jk)*saverad
            pa%fscdrow(il,jk) = pa%fscdrow(il,jk) + pa%fscdrol(il,jk)*saverad
            pa%flcurow(il,jk) = pa%flcurow(il,jk) + pa%flcurol(il,jk)*saverad
            pa%flcdrow(il,jk) = pa%flcdrow(il,jk) + pa%flcdrol(il,jk)*saverad
         end do ! il
      end do ! jk
  end if

  if (phys_options%explvol) then
      if (ivtau == 2) then
         do il = il1, il2
            pa%w055_vtau_sa_row(il) = pa%w055_vtau_sa_row(il) &
                            + pa%w055_vtau_sa_rol(il)*saverad
            pa%w110_vtau_sa_row(il) = pa%w110_vtau_sa_row(il) &
                            + pa%w110_vtau_sa_rol(il)*saverad
         end do ! il

         do jk = 1, ilev
          do il = il1, il2
            pa%w055_ext_gcm_sa_row(il,jk) = pa%w055_ext_gcm_sa_row(il,jk) &
                                + pa%w055_ext_gcm_sa_rol(il,jk)*saverad
            pa%w110_ext_gcm_sa_row(il,jk) = pa%w110_ext_gcm_sa_row(il,jk) &
                                + pa%w110_ext_gcm_sa_rol(il,jk)*saverad
          end do ! il
         end do ! jk
       end if
  end if

  if (phys_options%aodpth) then
     do il=il1,il2
        pa%exb1row(il) = pa%exb1row(il) + pa%exb1rol(il)*saverad
        pa%exb2row(il) = pa%exb2row(il) + pa%exb2rol(il)*saverad
        pa%exb3row(il) = pa%exb3row(il) + pa%exb3rol(il)*saverad
        pa%exb4row(il) = pa%exb4row(il) + pa%exb4rol(il)*saverad
        pa%exb5row(il) = pa%exb5row(il) + pa%exb5rol(il)*saverad
        pa%exbtrow(il) = pa%exbtrow(il) + pa%exbtrol(il)*saverad
        pa%odb1row(il) = pa%odb1row(il) + pa%odb1rol(il)*saverad
        pa%odb2row(il) = pa%odb2row(il) + pa%odb2rol(il)*saverad
        pa%odb3row(il) = pa%odb3row(il) + pa%odb3rol(il)*saverad
        pa%odb4row(il) = pa%odb4row(il) + pa%odb4rol(il)*saverad
        pa%odb5row(il) = pa%odb5row(il) + pa%odb5rol(il)*saverad
        pa%odbtrow(il) = pa%odbtrow(il) + pa%odbtrol(il)*saverad
        pa%odbvrow(il) = pa%odbvrow(il) + pa%odbvrol(il)*saverad
        pa%ofb1row(il) = pa%ofb1row(il) + pa%ofb1rol(il)*saverad
        pa%ofb2row(il) = pa%ofb2row(il) + pa%ofb2rol(il)*saverad
        pa%ofb3row(il) = pa%ofb3row(il) + pa%ofb3rol(il)*saverad
        pa%ofb4row(il) = pa%ofb4row(il) + pa%ofb4rol(il)*saverad
        pa%ofb5row(il) = pa%ofb5row(il) + pa%ofb5rol(il)*saverad
        pa%ofbtrow(il) = pa%ofbtrow(il) + pa%ofbtrol(il)*saverad
        pa%abb1row(il) = pa%abb1row(il) + pa%abb1rol(il)*saverad
        pa%abb2row(il) = pa%abb2row(il) + pa%abb2rol(il)*saverad
        pa%abb3row(il) = pa%abb3row(il) + pa%abb3rol(il)*saverad
        pa%abb4row(il) = pa%abb4row(il) + pa%abb4rol(il)*saverad
        pa%abb5row(il) = pa%abb5row(il) + pa%abb5rol(il)*saverad
        pa%abbtrow(il) = pa%abbtrow(il) + pa%abbtrol(il)*saverad
!
        pa%exs1row(il) = pa%exs1row(il) + pa%exs1rol(il)*saverad
        pa%exs2row(il) = pa%exs2row(il) + pa%exs2rol(il)*saverad
        pa%exs3row(il) = pa%exs3row(il) + pa%exs3rol(il)*saverad
        pa%exs4row(il) = pa%exs4row(il) + pa%exs4rol(il)*saverad
        pa%exs5row(il) = pa%exs5row(il) + pa%exs5rol(il)*saverad
        pa%exstrow(il) = pa%exstrow(il) + pa%exstrol(il)*saverad
        pa%ods1row(il) = pa%ods1row(il) + pa%ods1rol(il)*saverad
        pa%ods2row(il) = pa%ods2row(il) + pa%ods2rol(il)*saverad
        pa%ods3row(il) = pa%ods3row(il) + pa%ods3rol(il)*saverad
        pa%ods4row(il) = pa%ods4row(il) + pa%ods4rol(il)*saverad
        pa%ods5row(il) = pa%ods5row(il) + pa%ods5rol(il)*saverad
        pa%odstrow(il) = pa%odstrow(il) + pa%odstrol(il)*saverad
        pa%odsvrow(il) = pa%odsvrow(il) + pa%odsvrol(il)*saverad
        pa%ofs1row(il) = pa%ofs1row(il) + pa%ofs1rol(il)*saverad
        pa%ofs2row(il) = pa%ofs2row(il) + pa%ofs2rol(il)*saverad
        pa%ofs3row(il) = pa%ofs3row(il) + pa%ofs3rol(il)*saverad
        pa%ofs4row(il) = pa%ofs4row(il) + pa%ofs4rol(il)*saverad
        pa%ofs5row(il) = pa%ofs5row(il) + pa%ofs5rol(il)*saverad
        pa%ofstrow(il) = pa%ofstrow(il) + pa%ofstrol(il)*saverad
        pa%abs1row(il) = pa%abs1row(il) + pa%abs1rol(il)*saverad
        pa%abs2row(il) = pa%abs2row(il) + pa%abs2rol(il)*saverad
        pa%abs3row(il) = pa%abs3row(il) + pa%abs3rol(il)*saverad
        pa%abs4row(il) = pa%abs4row(il) + pa%abs4rol(il)*saverad
        pa%abs5row(il) = pa%abs5row(il) + pa%abs5rol(il)*saverad
        pa%abstrow(il) = pa%abstrow(il) + pa%abstrol(il)*saverad
     end do
  end if
  !=======================================================================
  !     * accumulate the physical effects contributions.
  !     * evaluate shortwave heating rate and net downward solar flux at
  !     * the surface in terms of current local zenith angle.
  !     * also accumulate the number of times the temperature passed to the
  !     * radiative transfer was out of bounds.

  do jk = 1,ilev
    do il = il1,il2
      pa%tbndrow(il,jk) = pa%tbndrow(il,jk) + pa%tbndrol(il,jk) * saverad
      pa%ea55row(il,jk) = pa%ea55row(il,jk) + pa%ea55rol(il,jk) * saverad
      pa%ttpsrol(il,jk) = pa%hrsrow(il,jk)
      pa%ttplrol(il,jk) = pa%hrlrow(il,jk)
      pa%ttscrol(il,jk) = pa%hrscrow(il,jk)
      pa%ttlcrol(il,jk) = pa%hrlcrow(il,jk)
    end do
  end do ! loop 350

  if (phys_options%tprhsc .or. phys_options%radforce) then
     do jk = 1,ilev
        do il = il1,il2
           pa%ttpsrow(il,jk) = pa%ttpsrow(il,jk) + &
                                       pa%hrsrow(il,jk) * saverad
           pa%ttplrow(il,jk) = pa%ttplrow(il,jk) + &
                                       pa%hrlrow(il,jk) * saverad
           pa%ttscrow(il,jk) = pa%ttscrow(il,jk) + &
                                       pa%hrscrow(il,jk) * saverad
           pa%ttlcrow(il,jk) = pa%ttlcrow(il,jk) + &
                                       pa%hrlcrow(il,jk) * saverad
        end do
     end do ! loop 350
  end if

  if (phys_options%radforce) then
!
     if (rf_adj) then
        !--- adjusted radiative forcing
        do nrf=1,nrfp
          do il=il1,il2
             ll = max(pa%kthrol(il),1.0)
            !--- update t_*-t_o above the tropopause
            !--- note: stratosphere in levels 1:kthrol(il)
             pa%rdtrol_r(il,1:ll,nrf) = &
                     (pa%hrsrow_r(il,1:ll,nrf) + pa%hrlrow_r(il,1:ll,nrf) - &
                      pa%hrsrow  (il,1:ll) - pa%hrlrow  (il,1:ll) ) * 2.0*delt
            !--- zero out t_* - t_o below the tropopause
            !--- troposphere in levels kthrol(il)+1:ilev
             ll = min(pa%kthrol(il) + 1.0, real(ilev))
             pa%rdtrol_r(il,ll:ilev,nrf) = 0.0
          end do
        end do
     else
        !--- instantaneous radiative forcing
        !--- zero out array holding t_* - t_o
        pa%rdtrol_r(:,:,:)=0.0
     end if

     do nrf = 1, nrfp
! accumulate radiative flux profiles from secondary radiation calls
        do jk = 1, ilev+2
           do il = il1, il2
              pa%fsaurow_r(il,jk,nrf) = pa%fsaurow_r(il,jk,nrf) &
                              + pa%fsaurol_r(il,jk,nrf)*saverad
              pa%fsadrow_r(il,jk,nrf) = pa%fsadrow_r(il,jk,nrf) &
                              + pa%fsadrol_r(il,jk,nrf)*saverad
              pa%flaurow_r(il,jk,nrf) = pa%flaurow_r(il,jk,nrf) &
                              + pa%flaurol_r(il,jk,nrf)*saverad
              pa%fladrow_r(il,jk,nrf) = pa%fladrow_r(il,jk,nrf) &
                              + pa%fladrol_r(il,jk,nrf)*saverad
              pa%fscurow_r(il,jk,nrf) = pa%fscurow_r(il,jk,nrf) &
                              + pa%fscurol_r(il,jk,nrf)*saverad
              pa%fscdrow_r(il,jk,nrf) = pa%fscdrow_r(il,jk,nrf) &
                              + pa%fscdrol_r(il,jk,nrf)*saverad
              pa%flcurow_r(il,jk,nrf) = pa%flcurow_r(il,jk,nrf) &
                              + pa%flcurol_r(il,jk,nrf)*saverad
              pa%flcdrow_r(il,jk,nrf) = pa%flcdrow_r(il,jk,nrf) &
                              + pa%flcdrol_r(il,jk,nrf)*saverad
           end do ! il
        end do ! jk

        !--- accumulate delta t from secondary radiation calls
        do jk = 1,ilev
           do il = il1,il2
            !--- temperature anomaly
               pa%rdtrow_r(il,jk,nrf) = pa%rdtrow_r(il,jk,nrf) + &
                            pa%rdtrol_r(il,jk,nrf) * saverad
           end do
        end do
     end do
  end if
  !
  if (phys_options%xtrals .and. (phys_options%use_mcica .or. phys_options%use_cosp)) then
     do il = il1, il2
        pa%reliqrow(il)  = pa%reliqrow(il) &
                  + (pa%reliqrol(il)*pa%cldliqrol(il))*saverad

        pa%reicerow(il)  = pa%reicerow(il) &
                  + (pa%reicerol(il)*pa%cldicerol(il))*saverad

        pa%ctlncrow(il)  = pa%ctlncrow(il) &
                  + (pa%ctlncrol(il)*pa%cldliqrol(il))*saverad

        pa%cllncrow(il)  = pa%cllncrow(il) &
                  + (pa%cllncrol(il)*pa%cldliqrol(il))*saverad

        pa%cldliqrow(il) = pa%cldliqrow(il) + pa%cldliqrol(il)*saverad
        pa%cldicerow(il) = pa%cldicerow(il) + pa%cldicerol(il)*saverad
     end do ! il

     do jk = 1, ilev
        do il = il1, il2
           pa%rliqrow(il,jk) = pa%rliqrow(il,jk) &
                     + (pa%rliqrol(il,jk)*pa%cliqrol(il,jk))*saverad
           pa%ricerow(il,jk) = pa%ricerow(il,jk) &
                     + (pa%ricerol(il,jk)*pa%cicerol(il,jk))*saverad

           pa%rlncrow(il,jk) = pa%rlncrow(il,jk) &
                     + (pa%rlncrol(il,jk)*pa%cliqrol(il,jk))*saverad

           pa%cliqrow(il,jk) = pa%cliqrow(il,jk) + &
                                       pa%cliqrol(il,jk) * saverad
           pa%cicerow(il,jk) = pa%cicerow(il,jk) + &
                                       pa%cicerol(il,jk) * saverad
         end do ! il
      end do ! jk
   end if

   return
  end subroutine radiation

 end module radiation_mod
