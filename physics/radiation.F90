#include "cppdef_config.h"
!>\file radiation_mod.F90
!>\brief The radiative transfer driver module
!!
!! @author
!
 module radiation_mod

 implicit none

 public :: radiation

 contains
 subroutine radiation(phys_arrays, xrow, unotnd, rhc, pressg, shtj, shj, dshj, dz, qc, &
                      tfrow, hrow, qlwc, qiwc, rmixrol, smixrol, rrefrol, srefrol,     &
                      zclf, zcdn, qcwvar, sclfrow, scdnrow, slwcrow, tcvrow, bcyload,  &
                      lclw, lcsw, radj, kount, jlat, ipam, ivtau, israd,       &
                      saverad, savebeg, save3hr, il1, il2, lev)

  use psizes_19,        only : im, nbs, nbl, ilg, ilev, ntrac, mcica, levoz, levsa, ioztyp, &
                               nxloc, ipph, ipph_re, ioverlap, ivers, max_sam
  use phys_consts,      only : grav, cpres
  use solvar,           only : solv
  use radcons_mod,      only : solar_c, co2_ppm, &
                               rmco2, rmch4, rmn2o, rmf11, rmf12, rmf113, rmf114
  use phys_arrays_mod,  only : phys_arrays_type
#if defined (mam)
  use mamrad_sizes
#endif
#if defined (radforce)
  use rad_force2,       only : rf_scenario, rf_adj
#endif
#if defined (use_cosp)
  use cosp_defs,        only : iscosp, lev_cosp_max, temp_cosp_max
#endif
  use phys_parm_defs,   only : switch_solar_refraction, switch_zero_thermal_source, &
                               switch_gas_chem
  use tracers_info_mod, only: ico2, iso4, ibco, ibcy, &
                              ioco, iocy, issa, issc, idua, iduc

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  integer, intent(in) :: israd  !< Timestep interval to save radiative transfer output \f$[unitless]\f$
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical layers \f$[unitless]\f$
  logical, intent(in) :: lcsw   !< Switch to do solar radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw   !< Switch to do thermal radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  real,    intent(in) :: save3hr !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real,    intent(in) :: savebeg !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  class(phys_arrays_type), intent(inout)           :: phys_arrays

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
  real,    intent(in), dimension(ilg,ilev+1)       :: shtj    !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev)         :: shj     !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)          :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev)         :: dz    !<

  real,    intent(in), dimension(ilg,ilev)         :: bcyload !< Hydrophilic Black carbon load
  real,    intent(in), dimension(ilg,ilev)         :: sclfrow !< cloud fraction (0..1.)
  real,    intent(in), dimension(ilg,ilev)         :: scdnrow !< cloud droplet number concentration in 1/m3.
  real,    intent(in), dimension(ilg,ilev)         :: slwcrow !< grid-cell mean cloud water content in kg/kg
  real,    intent(in), dimension(ilg)              :: tcvrow  !< row of top-of-deep-convection indices

  real,    intent(in), dimension(ilg,ilev)         :: rmixrol !< rain mixing ratios   (3d input)
  real,    intent(in), dimension(ilg,ilev)         :: smixrol !< snow mixing ratios
  real,    intent(in), dimension(ilg,ilev)         :: rrefrol !< mean rain particle size
  real,    intent(in), dimension(ilg,ilev)         :: srefrol !< mean snow particle size

  real,    intent(in), dimension(ilg,ilev)         :: qcwvar !<

  real,    intent(in),   dimension(ilg)            :: radj   !< Latitude \f$[radians]\f$

#if defined (pla)
  integer, parameter :: idimr=17 !<
#else
  integer, parameter :: idimr=9 !<
#endif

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
#if defined(explvol)
  real, dimension(ilg,ilev,nbs) :: sw_ext_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_ssa_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_g_sa !<
  real, dimension(ilg,ilev,nbl) :: lw_abs_sa !<
  real, dimension(ilg,ilev,nbs) :: sw_ext_sa_r !<
  real, dimension(ilg,ilev,nbs) :: sw_ssa_sa_r !<
  real, dimension(ilg,ilev,nbs) :: sw_g_sa_r !<
  real, dimension(ilg,ilev,nbl) :: lw_abs_sa_r !<

  real, dimension(ilg) :: vtaurow_r !<
#else
  real, dimension(1,1,1) :: sw_ext_sa !<
  real, dimension(1,1,1) :: sw_ssa_sa !<
  real, dimension(1,1,1) :: sw_g_sa !<
  real, dimension(1,1,1) :: lw_abs_sa !<
  real, dimension(1,1,1) :: sw_ext_sa_r !<
  real, dimension(1,1,1) :: sw_ssa_sa_r !<
  real, dimension(1,1,1) :: sw_g_sa_r !<
  real, dimension(1,1,1) :: lw_abs_sa_r !<

  real, dimension(1) :: vtaurow_r !<
#endif
  !
  real,    dimension(ilg,ilev,nxloc) :: clw_sub !<
  real,    dimension(ilg,ilev,nxloc) :: cic_sub !<
  real,    dimension(ilg,ilev,nxloc) :: rel_sub !<
  real,    dimension(ilg,ilev,nxloc) :: rei_sub !<
  integer, dimension(ilg)            :: ncldy !<
  real,    dimension(ilg,max_sam)    :: colnum_sw !<
  real,    dimension(ilg,max_sam)    :: colnum_lw !<
#if (defined(use_mcica) || defined(use_cosp))
  real,    dimension(ilg,ilev)       :: sigma_qcw !<
  real,    dimension(ilg,ilev)       :: rlc_cf !<
  real,    dimension(ilg,ilev)       :: rlc_cw !<
  real(8), dimension(ilg)            :: randumb !<
#endif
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

#if defined (radforce)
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
#endif

#if defined (aodpth)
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
#endif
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
  integer :: l
  integer :: mtop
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
#if defined (use_cosp)
  integer :: iswath !<
  integer :: llidar !<
  integer :: lradar !<
  integer :: llidartemp !<
  integer :: nsubcol
  integer, dimension(ilg)            :: iceres !<
  common /lvcosp/ llidar(lev_cosp_max), lradar(lev_cosp_max), &
                  llidartemp(temp_cosp_max)
  real    :: savecosp
#endif
  !
  isvaod = 0
#if defined (aodpth)
      isvaod = 1
#endif

#if defined (mam)
!
!     * set integer :: switch to be passed to correlated-k in
!     * conjunction with cpp switch.
!
      imam=1
#else
      imam=0
#endif
  !
  !=======================================================================
  !     * set clouds (done every icsw steps).
  !
  !      if (lcsw .or. lclw)                                            then
  call clouds18(ccld, phys_arrays%cldrow, phys_arrays%rhrow, phys_arrays%clwrow, phys_arrays%cicrow, &
                wcdw, wcdi, radeqvw, radeqvi, cldcdd, eta, &
                shj, dz, qlwc, qiwc, unotnd, hrow, zclf, zcdn, &
                sclfrow, scdnrow, slwcrow, pressg, tcvrow, bcyload, &
                il1, il2, ilg, ilev, lev,ipam)
  !
  call calcanu2 (anu, & ! output
                 ccld, qcwvar, il1, il2, ilg, ilev, mcica)  ! input
  !
  if (switch_gas_chem) then
  ! * Save cloud fractions for chemistry in case radiation is not called
  ! * at every timestep.
    phys_arrays%clifrow(il1:il2,1:ilev) = ccld(il1:il2,1:ilev)
  endif
  !
  !=======================================================================
  !     * compute the cloud subcolumns and properties every timestep.
  !       only used to compute the vertically integrated optical thickness
  !       at 550 nm as needed by the ocean albedo scheme.
  !       other cloud field diagnostics computed at radiation timestep.

#if (defined(use_mcica) || defined(use_cosp))
!   * have the random number generator produce a few numbers before we
!   * start to use it.  just to avoid potential issues in the first
!   * few numbers.

       do ii = 1, 30
          call kissvec(phys_arrays%iseedrow, randumb, il1, il2, ilg)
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
                            phys_arrays%cldrow, shj, shtj, phys_arrays%clwrow, phys_arrays%cicrow, &
                            unotnd, pressg, phys_arrays%iseedrow, &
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

#endif


  !=======================================================================
  !     * interpolate radiative ozone to model levels every radiation step.
  !
  if (lcsw .or. lclw) then
    call ozon15(ozphs,oztop,phys_arrays%ozrow,pressg,shtj,shj, &
                levoz,ilev,il1,il2,ilg,ioztyp)
    !
  iexplvol = 0
#if defined (explvol)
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
                                    phys_arrays%w055_vtau_sa_rol, &
                                    phys_arrays%w110_vtau_sa_rol, &
                                    phys_arrays%w055_ext_gcm_sa_rol, &
                                    phys_arrays%w110_ext_gcm_sa_rol, &
                                    phys_arrays%sw_ext_sa_row, & ! input
                                    phys_arrays%sw_ssa_sa_row, &
                                    phys_arrays%sw_g_sa_row, &
                                    phys_arrays%lw_ext_sa_row, &
                                    phys_arrays%lw_ssa_sa_row, &
                                    phys_arrays%w055_ext_sa_row, &
                                    phys_arrays%w110_ext_sa_row, &
                                    phys_arrays%pressure_sa_row, &
                                    shtj, &
                                    shj, &
                                    dz, &
                                    phys_arrays%troprow, &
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

#endif

#if (defined(use_mcica) || defined(use_cosp))

#if (defined(xtrals))
! compute the 3d cloud microphysical properties
      call cloud_props_3d(phys_arrays%rliqrol,phys_arrays%ricerol,phys_arrays%cliqrol, & ! output
                          phys_arrays%cicerol,phys_arrays%rlncrol, &
                          clw_sub, cic_sub, rel_sub, & ! input
                          rei_sub, cldcdd, cldwatmin, ilg, il1, il2, ilev, nxloc)

! compute the cloud top effective radius for liquid and ice clouds

      call cloud_top_props(phys_arrays%reliqrol,phys_arrays%reicerol,phys_arrays%cldliqrol, & ! output
                           phys_arrays%cldicerol,phys_arrays%ctlncrol, phys_arrays%cllncrol, &
                           clw_sub, cic_sub, rel_sub, & ! input
                           rei_sub, cldcdd, dz, cldwatmin, ilg, il1, il2, ilev, nxloc)
#endif
#if defined (use_mcica)
      call total_cld_frac2(phys_arrays%cldtrol,phys_arrays%cldorol,phys_arrays%clwtrol,phys_arrays%cictrol, & ! output
                           clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
                           cldwatmin, ilg, il1, il2, ilev, nxloc)
#endif
#endif
#ifndef use_mcica
!
!     * copy cldtrol into cldorol since equivilent calculations
!     * cannot be easily reproduced in a non-mcica world.
!
      do il = il1, il2
         phys_arrays%cldorol(il)=phys_arrays%cldtrol(il)
      end do ! il
#endif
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
#if defined (carbon)
#if defined decoupled_rad_co2
!     for c4mip biogeochemically coupled simulation radiation sees pi co2 of 284.317 ppm
!     i.e. radiation is decoupled
      co2rox(il1:il2,1:ilev) = 284.317*1.5188126*1.e-6
#else
      co2rox(il1:il2,1:ilev) = xrow(il1:il2,1:ilev,ico2)
#endif
#endif
    !
#if defined (radforce)
      iradforce=1
#else
      iradforce=0
#endif
#if defined(rad_flux_profs)
      irad_flux_profs = 1 ! save radiative flux profiles
#else
      irad_flux_profs = 0 ! Don't save radiative flux profiles
#endif

    iactive_rt = 1
    !
#if defined (pla)
#if defined (pfrc)
#if defined (amradfrc)
      aerin(:,:,1)=phys_arrays%amldfrow
      aerin(:,:,2)=phys_arrays%reamfrow
      aerin(:,:,3)=phys_arrays%veamfrow
      aerin(:,:,4)=phys_arrays%fr1frow
      aerin(:,:,5)=phys_arrays%fr2frow
#else
      aerin(:,:,1)=phys_arrays%amldrow
      aerin(:,:,2)=phys_arrays%reamrow
      aerin(:,:,3)=phys_arrays%veamrow
      aerin(:,:,4)=phys_arrays%fr1row
      aerin(:,:,5)=phys_arrays%fr2row
#endif
#if defined (ssradfrc)
      aerin(:,:,6)=phys_arrays%ssldfrow
      aerin(:,:,7)=phys_arrays%ressfrow
      aerin(:,:,8)=phys_arrays%vessfrow
#else
      aerin(:,:,6)=phys_arrays%ssldrow
      aerin(:,:,7)=phys_arrays%ressrow
      aerin(:,:,8)=phys_arrays%vessrow
#endif
#if defined (dsradfrc)
      aerin(:,:,9)=phys_arrays%dsldfrow
      aerin(:,:,10)=phys_arrays%redsfrow
      aerin(:,:,11)=phys_arrays%vedsfrow
#else
      aerin(:,:,9)=phys_arrays%dsldrow
      aerin(:,:,10)=phys_arrays%redsrow
      aerin(:,:,11)=phys_arrays%vedsrow
#endif
#if defined (bcradfrc)
      aerin(:,:,12)=phys_arrays%bcldfrow
      aerin(:,:,13)=phys_arrays%rebcfrow
      aerin(:,:,14)=phys_arrays%vebcfrow
#else
      aerin(:,:,12)=phys_arrays%bcldrow
      aerin(:,:,13)=phys_arrays%rebcrow
      aerin(:,:,14)=phys_arrays%vebcrow
#endif
#if defined (ocradfrc)
      aerin(:,:,15)=phys_arrays%ocldfrow
      aerin(:,:,16)=phys_arrays%reocfrow
      aerin(:,:,17)=phys_arrays%veocfrow
#else
      aerin(:,:,15)=phys_arrays%ocldrow
      aerin(:,:,16)=phys_arrays%reocrow
      aerin(:,:,17)=phys_arrays%veocrow
#endif
#else
      aerin(:,:,1)=phys_arrays%amldrow
      aerin(:,:,2)=phys_arrays%reamrow
      aerin(:,:,3)=phys_arrays%veamrow
      aerin(:,:,4)=phys_arrays%fr1row
      aerin(:,:,5)=phys_arrays%fr2row
      aerin(:,:,6)=phys_arrays%ssldrow
      aerin(:,:,7)=phys_arrays%ressrow
      aerin(:,:,8)=phys_arrays%vessrow
      aerin(:,:,9)=phys_arrays%dsldrow
      aerin(:,:,10)=phys_arrays%redsrow
      aerin(:,:,11)=phys_arrays%vedsrow
      aerin(:,:,12)=phys_arrays%bcldrow
      aerin(:,:,13)=phys_arrays%rebcrow
      aerin(:,:,14)=phys_arrays%vebcrow
      aerin(:,:,15)=phys_arrays%ocldrow
      aerin(:,:,16)=phys_arrays%reocrow
      aerin(:,:,17)=phys_arrays%veocrow
#endif
#else
      aerin(:,:,1)=xrow(:,:,iso4)
      aerin(:,:,2)=xrow(:,:,issa)
      aerin(:,:,3)=xrow(:,:,issc)
      aerin(:,:,4)=xrow(:,:,idua)
      aerin(:,:,5)=xrow(:,:,iduc)
      aerin(:,:,6)=xrow(:,:,ibco)
      aerin(:,:,7)=xrow(:,:,ibcy)
      aerin(:,:,8)=xrow(:,:,ioco)
      aerin(:,:,9)=xrow(:,:,iocy)
#endif
    itilerad=1
    if (itilerad==0)    call xit('PHYSICI',-15)
    call raddriv10(phys_arrays%hrsrow, phys_arrays%hrlrow, phys_arrays%hrscrow, phys_arrays%hrlcrow, &
                     hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row, &
                     hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow, &
                     phys_arrays%fsaurol,phys_arrays%fsadrol,phys_arrays%flaurol,phys_arrays%fladrol,   &
                     phys_arrays%fscurol,phys_arrays%fscdrol,phys_arrays%flcurol,phys_arrays%flcdrol,   &
                     phys_arrays%fsgrol, phys_arrays%fsdrol, phys_arrays%fsfrol, phys_arrays%fsvrol,    &
                     phys_arrays%fsirol, phys_arrays%fdlrol, phys_arrays%flgrol, phys_arrays%fdlcrol,   &
                     phys_arrays%csbrol, phys_arrays%clbrol, phys_arrays%fsrrol, phys_arrays%fsrcrol,   &
                     phys_arrays%olrrol, phys_arrays%olrcrol, phys_arrays%parrol, phys_arrays%csdrol,   &
                     phys_arrays%csfrol, phys_arrays%fslorol, phys_arrays%fsamrol, phys_arrays%flamrol, &
                     phys_arrays%fsorol, phys_arrays%fsdbrol, phys_arrays%fsfbrol, phys_arrays%csdbrol, &
                     phys_arrays%csfbrol, phys_arrays%fssbrol,phys_arrays%fsscbrol,phys_arrays%wrkarol, &
                     phys_arrays%wrkbrol, phys_arrays%fsgrot, phys_arrays%fsdrot, phys_arrays%fsfrot,   &
                     phys_arrays%fsvrot, phys_arrays%fsirot, phys_arrays%fdlrot, phys_arrays%flgrot,    &
                     phys_arrays%fdlcrot, phys_arrays%csbrot, phys_arrays%clbrot,                       &
                     phys_arrays%parrot, phys_arrays%csdrot, phys_arrays%csfrot,                        &
                     phys_arrays%fsdbrot, phys_arrays%fsfbrot, phys_arrays%csdbrot, phys_arrays%csfbrot,&
                     phys_arrays%fssbrot, phys_arrays%fsscbrot,phys_arrays%tbndrol,phys_arrays%ea55rol, &
                     shtj, tfrow, shj, dshj, dz, unotnd, ozphs, &
                     qc, co2rox, ch4rox, n2orox, &
                     f11rox, f12rox, f113rox, f114rox, &
                     ccld, rhc, anu, eta, aerin, idimr, ipam, &
                     phys_arrays%exb1rol,phys_arrays%exb2rol,phys_arrays%exb3rol, &
                     phys_arrays%exb4rol,phys_arrays%exb5rol,phys_arrays%exbtrol, &
                     phys_arrays%odb1rol,phys_arrays%odb2rol,phys_arrays%odb3rol, &
                     phys_arrays%odb4rol,phys_arrays%odb5rol,phys_arrays%odbtrol,phys_arrays%odbvrol, &
                     phys_arrays%ofb1rol,phys_arrays%ofb2rol,phys_arrays%ofb3rol, &
                     phys_arrays%ofb4rol,phys_arrays%ofb5rol,phys_arrays%ofbtrol, &
                     phys_arrays%abb1rol,phys_arrays%abb2rol,phys_arrays%abb3rol, &
                     phys_arrays%abb4rol,phys_arrays%abb5rol,phys_arrays%abbtrol, &
                     phys_arrays%exs1rol,phys_arrays%exs2rol,phys_arrays%exs3rol, &
                     phys_arrays%exs4rol,phys_arrays%exs5rol,phys_arrays%exstrol, &
                     phys_arrays%ods1rol,phys_arrays%ods2rol,phys_arrays%ods3rol, &
                     phys_arrays%ods4rol,phys_arrays%ods5rol,phys_arrays%odstrol,phys_arrays%odsvrol, &
                     phys_arrays%ofs1rol,phys_arrays%ofs2rol,phys_arrays%ofs3rol, &
                     phys_arrays%ofs4rol,phys_arrays%ofs5rol,phys_arrays%ofstrol, &
                     phys_arrays%abs1rol,phys_arrays%abs2rol,phys_arrays%abs3rol, &
                     phys_arrays%abs4rol,phys_arrays%abs5rol,phys_arrays%abstrol, &
                     isvaod,imam, &
                     phys_arrays%salbrol, phys_arrays%csalrol, pressg, phys_arrays%gtrow, oztop, &
                     phys_arrays%cszrol, &
                     solv, iexplvol, ivtau, phys_arrays%vtaurow, phys_arrays%troprow, &
                     sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa, &
                     phys_arrays%emisrow, phys_arrays%cldtrol, radj, wcdw, &
                     rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                     phys_arrays%salbrot, phys_arrays%csalrot, phys_arrays%emisrot, phys_arrays%gtrot, phys_arrays%farerot, &
                     colnum_sw, colnum_lw, max_sam, phys_arrays%iseedrow, &
                     lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
                     solar_c, cldwatmin, ivers, jlat, kount, &
                     mcica, iradforce, irad_flux_profs, iactive_rt, &
                     itilerad, switch_solar_refraction, switch_zero_thermal_source)
    !
#if defined (use_cosp)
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
                              phys_arrays%phisrow, & ! geopotential height of surface
                              pressg, & ! surface pressure ! 2d input
                              phys_arrays%cszrol, & ! cosine of solar zenith angle
                              phys_arrays%gtrow, & ! surface temperature
                              phys_arrays%farerot(:,iowat), & ! open ocean fraction
                              phys_arrays%emisrow, & ! surface emissivity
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

         do k = 1, ilev
            do il = il1, il2
               phys_arrays%rmixrow(il,k) = phys_arrays%rmixrow(il,k)+rmixrol(il,k)*savecosp
               phys_arrays%smixrow(il,k) = phys_arrays%smixrow(il,k)+smixrol(il,k)*savecosp
               phys_arrays%rrefrow(il,k) = phys_arrays%rrefrow(il,k)+rrefrol(il,k)*savecosp
               phys_arrays%srefrow(il,k) = phys_arrays%srefrow(il,k)+srefrol(il,k)*savecosp
            end do
         end do
      end if
#endif
#if defined (mam)
!
!     * since victor has not treat ch4, put it into hrsh2o(j,k,3) for now.
!     * when/if he does, remove this loop and pass in hrsch4 (not passed
!     * currently !).
!
      do l=1,ilev
      do i=il1,il2
        hrsh2orow(i,l,3) = hrsh2orow(i,l,3) + hrsch4row(i,l)
      end do
      end do
!
!     * store correlated-k ("LTE") heating rates into work arrays to
!     * be subsequently used to calculated non-lte vertically-integrated
!     * heating.
!
      do l=1,ilev
      do il=il1,il2
        hrslte(il,l)=phys_arrays%hrsrow(il,l)
        hrllte(il,l)=phys_arrays%hrlrow(il,l)
      end do
      end do
!
      call mamrad4(phys_arrays%hrsrow, phys_arrays%hrlrow, &
              hrsh2orow, hrso3row, hrsco2row, hrso2row, &
              hrlh2orow, hrlo3row, hrlco2row, hrlch4row, hrln2orow, &
              unotnd, phys_arrays%cszrol, &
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
      do il=il1,il2
        phys_arrays%fsanrol(il) = dshj(il,1) * (phys_arrays%hrsrow(il,1)-hrslte(il,1))
        phys_arrays%flanrol(il) = dshj(il,1) * (phys_arrays%hrlrow(il,1)-hrllte(il,1))
      end do
!
!     * process remaining levels and accumulate sigma vertical integrals.
!
      do l=2,ilev
      do il=il1,il2
        phys_arrays%fsanrol(il) = phys_arrays%fsanrol(il)+dshj(il,l)*(phys_arrays%hrsrow(il,l)-hrslte(il,l))
        phys_arrays%flanrol(il) = phys_arrays%flanrol(il)+dshj(il,l)*(phys_arrays%hrlrow(il,l)-hrllte(il,l))
      end do
      end do
#else
!
!     * zero out field representing non-lte radiation absorbed flux, so
!     * that subsequent vertical integral of these fields work transparently
!     * with/without non-lte radiation.
!
      do l=1,ilev
      do il=il1,il2
        phys_arrays%fsanrol(il) = 0.
        phys_arrays%flanrol(il) = 0.
      end do
      end do
#endif
#if defined (radforce)
!
!       * do extra radiation calculations to determine the lw/sw
!       * clear/all sky radiative fluxes associated with a specified
!       * perturbation, holding all other variables as they were in
!       * the first radiation calculation
!
        do nrf=1,nrfp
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
                             + phys_arrays%rdtrom_r(il1:il2,1:ilev,nrf)
            call thcal4 (tfrow_r, wrk_r, phys_arrays%gtrow, &
                         shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
            throw_r(il1:il2,1:ilev) = wrk_r(il1:il2,1:ilev)
          else
            call thcal4 (tfrow_r, unotnd, phys_arrays%gtrow, &
                         shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
            throw_r(il1:il2,1:ilev) = unotnd(il1:il2,1:ilev)
          end if

        !--- get ghg concentrations in mass mixing ratios for this scenario type
          call ghg_scenario3(nrf, solar_c_t, rmco2_t, rmch4_t, rmn2o_t, rmf11_t, rmf12_t, &
                           rmf113_t, rmf114_t, &
                           rmso4, rmssa, rmssc, rmdua, rmduc, rmbco, rmbcy, rmoco, rmocy, &
                           rmai, rmso4i, rmoci, rmbci, rmoc, rmbc, rmdu, rmss)
!
          do l=1,ilev
          do il=il1,il2
            xrso4_r(il,l)=xrow(il,l,iso4)*rmso4
            xrbco_r(il,l)=xrow(il,l,ibco)*rmbco
            xrbcy_r(il,l)=xrow(il,l,ibcy)*rmbcy
            xroco_r(il,l)=xrow(il,l,ioco)*rmoco
            xrocy_r(il,l)=xrow(il,l,iocy)*rmocy
            xrssa_r(il,l)=xrow(il,l,issa)*rmssa
            xrssc_r(il,l)=xrow(il,l,issc)*rmssc
            xrdua_r(il,l)=xrow(il,l,idua)*rmdua
            xrduc_r(il,l)=xrow(il,l,iduc)*rmduc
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
#ifndef pla
          aerin(:,:,1)=xrso4_r(:,:)
          aerin(:,:,2)=xrssa_r(:,:)
          aerin(:,:,3)=xrssc_r(:,:)
          aerin(:,:,4)=xrdua_r(:,:)
          aerin(:,:,5)=xrduc_r(:,:)
          aerin(:,:,6)=xrbco_r(:,:)
          aerin(:,:,7)=xrbcy_r(:,:)
          aerin(:,:,8)=xroco_r(:,:)
          aerin(:,:,9)=xrocy_r(:,:)
#else
#ifdef pam
      if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
        aerin(:,:,1)=phys_arrays%amldrow
        aerin(:,:,2)=phys_arrays%reamrow
        aerin(:,:,3)=phys_arrays%veamrow
        aerin(:,:,4)=phys_arrays%fr1row
        aerin(:,:,5)=phys_arrays%fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=phys_arrays%reamrow
        aerin(:,:,3)=phys_arrays%veamrow
        aerin(:,:,4)=phys_arrays%fr1row
        aerin(:,:,5)=phys_arrays%fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
        aerin(:,:,1)=phys_arrays%sulirow
        aerin(:,:,2)=phys_arrays%rsuirow
        aerin(:,:,3)=phys_arrays%vsuirow
        aerin(:,:,4)=phys_arrays%f1surow
        aerin(:,:,5)=phys_arrays%f2surow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==0 .and. nint(rmoci)==1) then
        aerin(:,:,1)=phys_arrays%bclirow
        aerin(:,:,2)=phys_arrays%rbcirow
        aerin(:,:,3)=phys_arrays%vbcirow
        aerin(:,:,4)=phys_arrays%f1bcrow
        aerin(:,:,5)=phys_arrays%f2bcrow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==0) then
        aerin(:,:,1)=phys_arrays%oclirow
        aerin(:,:,2)=phys_arrays%rocirow
        aerin(:,:,3)=phys_arrays%vocirow
        aerin(:,:,4)=phys_arrays%f1ocrow
        aerin(:,:,5)=phys_arrays%f2ocrow
      else
        call xit('PHYSICI',-41)
      end if
      aerin(:,:,6)=phys_arrays%ssldrow*rmss
      aerin(:,:,7)=phys_arrays%ressrow*rmss
      aerin(:,:,8)=phys_arrays%vessrow*rmss
      aerin(:,:,9)=phys_arrays%dsldrow*rmdu
      aerin(:,:,10)=phys_arrays%redsrow*rmdu
      aerin(:,:,11)=phys_arrays%vedsrow*rmdu
      aerin(:,:,12)=phys_arrays%bcldrow*rmbc
      aerin(:,:,13)=phys_arrays%rebcrow*rmbc
      aerin(:,:,14)=phys_arrays%vebcrow*rmbc
      aerin(:,:,15)=phys_arrays%ocldrow*rmoc
      aerin(:,:,16)=phys_arrays%reocrow*rmoc
      aerin(:,:,17)=phys_arrays%veocrow*rmoc
#else
      if (nint(rmso4i)==1 .and. nint(rmbci)==1 .and. nint(rmoci)==1) then
        aerin(:,:,1)=phys_arrays%amldfrow
        aerin(:,:,2)=phys_arrays%reamfrow
        aerin(:,:,3)=phys_arrays%veamfrow
        aerin(:,:,4)=phys_arrays%fr1frow
        aerin(:,:,5)=phys_arrays%fr2frow
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=phys_arrays%reamfrow
        aerin(:,:,3)=phys_arrays%veamfrow
        aerin(:,:,4)=phys_arrays%fr1frow
        aerin(:,:,5)=phys_arrays%fr2frow
      else
        call xit('PHYSICI',-42)
      end if
      aerin(:,:,6)=phys_arrays%ssldfrow*rmss
      aerin(:,:,7)=phys_arrays%ressfrow*rmss
      aerin(:,:,8)=phys_arrays%vessfrow*rmss
      aerin(:,:,9)=phys_arrays%dsldfrow*rmdu
      aerin(:,:,10)=phys_arrays%redsfrow*rmdu
      aerin(:,:,11)=phys_arrays%vedsfrow*rmdu
      aerin(:,:,12)=phys_arrays%bcldfrow*rmbc
      aerin(:,:,13)=phys_arrays%rebcfrow*rmbc
      aerin(:,:,14)=phys_arrays%vebcfrow*rmbc
      aerin(:,:,15)=phys_arrays%ocldfrow*rmoc
      aerin(:,:,16)=phys_arrays%reocfrow*rmoc
      aerin(:,:,17)=phys_arrays%veocfrow*rmoc
#endif
#endif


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

             vtaurow_r(:)        = phys_arrays%vtaurow(:)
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

          if (trim(adjustl(rf_scenario)) == '4XCO2_GHAN' .and. &
         nrf == 2) then
             aerin(:,:,:) = 0.0

! stratospheric (volcanic) aerosols
             sw_ext_sa_r(:,:,:)  = 0.0
             sw_ssa_sa_r(:,:,:)  = 0.0
             sw_g_sa_r(:,:,:)    = 0.0
             lw_abs_sa_r(:,:,:)  = 0.0

             vtaurow_r(:)        = 0.0
          end if

      itilerad=1

          call raddriv10(phys_arrays%hrsrow_r(1,1,nrf), phys_arrays%hrlrow_r(1,1,nrf), &
                    phys_arrays%hrscrow_r(1,1,nrf), phys_arrays%hrlcrow_r(1,1,nrf), &
               hrsh2orow_r, hrso3row_r, hrsco2row_r, &
               hrso2row_r,  hrsch4row_r, &
               hrlh2orow_r, hrlo3row_r, hrlco2row_r, &
               hrlch4row_r, hrln2orow_r, &
  phys_arrays%fsaurol_r(1,1,nrf),phys_arrays%fsadrol_r(1,1,nrf),phys_arrays%flaurol_r(1,1,nrf), &
  phys_arrays%fladrol_r(1,1,nrf),phys_arrays%fscurol_r(1,1,nrf),phys_arrays%fscdrol_r(1,1,nrf), &
  phys_arrays%flcurol_r(1,1,nrf),phys_arrays%flcdrol_r(1,1,nrf), &
               phys_arrays%fsgrol_r(1,nrf),fsdrol_r,fsfrol_r,fsvrol_r, &
               fsirol_r, &
               phys_arrays%fdlrol_r(1,nrf), phys_arrays%flgrol_r(1,nrf), phys_arrays%fdlcrol_r(1,nrf), &
               phys_arrays%csbrol_r(1,nrf), phys_arrays%clbrol_r(1,nrf), &
               phys_arrays%fsrrol_r(1,nrf), phys_arrays%fsrcrol_r(1,nrf), phys_arrays%olrrol_r(1,nrf), &
               phys_arrays%olrcrol_r(1,nrf), &
               parrol_r, csdrol_r, csfrol_r, phys_arrays%fslorol_r(1,nrf), &
               fsamrol_r, &
               flamrol_r, phys_arrays%fsorol_r(1,nrf), &
               fsdbrol_r, fsfbrol_r, csdbrol_r, csfbrol_r, &
               fssbrol_r, fsscbrol_r, wrkarol_r, wrkbrol_r, &
               phys_arrays%fsgrot_r(1,1,nrf), fsdrot_r, fsfrot_r, fsvrot_r, &
               fsirot_r, fdlrot_r, phys_arrays%flgrot_r(1,1,nrf), fdlcrot_r, &
               phys_arrays%csbrot_r(1,1,nrf), phys_arrays%clbrot_r(1,1,nrf), &
               parrot_r, csdrot_r, csfrot_r, &
               fsdbrot_r, fsfbrot_r, csdbrot_r, csfbrot_r, &
               fssbrot_r, fsscbrot_r, tbndrol_r, ea55rol_r, &
               shtj,tfrow_r, shj,dshj,dz,throw_r, ozphs, &
               qc, co2rox, ch4rox, n2orox, &
               f11rox, f12rox, f113rox, f114rox, &
               ccld, rhc, anu, eta, aerin, idimr, ipam, &
       exb1rol_r,exb2rol_r,exb3rol_r,exb4rol_r,exb5rol_r,exbtrol_r, &
       odb1rol_r,odb2rol_r,odb3rol_r,odb4rol_r,odb5rol_r,odbtrol_r, &
       odbvrol_r, &
       ofb1rol_r,ofb2rol_r,ofb3rol_r,ofb4rol_r,ofb5rol_r,ofbtrol_r, &
       abb1rol_r,abb2rol_r,abb3rol_r,abb4rol_r,abb5rol_r,abbtrol_r, &
       exs1rol_r,exs2rol_r,exs3rol_r,exs4rol_r,exs5rol_r,exstrol_r, &
       ods1rol_r,ods2rol_r,ods3rol_r,ods4rol_r,ods5rol_r,odstrol_r, &
       odsvrol_r, &
       ofs1rol_r,ofs2rol_r,ofs3rol_r,ofs4rol_r,ofs5rol_r,ofstrol_r, &
       abs1rol_r,abs2rol_r,abs3rol_r,abs4rol_r,abs5rol_r,abstrol_r, &
            isvaod,imam, &
            phys_arrays%salbrol, phys_arrays%csalrol, pressg, phys_arrays%gtrow, oztop, &
            phys_arrays%cszrol, &
               solv, iexplvol, ivtau, vtaurow_r, phys_arrays%troprow, &
               sw_ext_sa_r, sw_ssa_sa_r, sw_g_sa_r, lw_abs_sa_r, &
               phys_arrays%emisrow, phys_arrays%cldtrol, radj, wcdw, &
               rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
               phys_arrays%salbrot, phys_arrays%csalrot, phys_arrays%emisrot, phys_arrays%gtrot, phys_arrays%farerot, &
            colnum_sw, colnum_lw, max_sam, phys_arrays%iseedrow, &
               lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
            solar_c_t, cldwatmin, ivers, jlat, kount, &
            mcica, iradforce, irad_flux_profs, iactive_rt, &
            itilerad, switch_solar_refraction, switch_zero_thermal_source)

          do il=il1,il2
            !--- assign "ROL_R" variables as needed.
           fssfact           = max((fsvrol_r(il)+fsirol_r(il)), zero)
           phys_arrays%fssrol_r(il,nrf)  = fssfact
           csdf              = csdrol_r(il) + csfrol_r(il)
           phys_arrays%fsscrol_r(il,nrf) = max(csdf, zero)
        end do  ! il

      end do ! nrf

#endif
  end if

  !
  !     * compute the cloud optical thickness at 550 nm.  to be used to compute the
  !       ocean albedo, aka the wrkb field.
  !

#if defined (use_mcica)
      call compute_cld_tau(phys_arrays%wrkbrol, phys_arrays%cldarol, & ! output
                           clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
                           phys_arrays%wrkarol,cldwatmin, ilg, il1, il2, ilev, &
                           nxloc, nbs)

       phys_arrays%cldarow(il1:il2)= phys_arrays%cldarow(il1:il2) + phys_arrays%cldarol(il1:il2) * saverad
#endif

  !
  !     * accumulate other radiation diagnostic fields.
  !
  cpograv=cpres/grav
  do il=il1,il2
    const      = cpograv*pressg(il)
    phys_arrays%fsorow(il)= phys_arrays%fsorow(il) + (max(phys_arrays%fsorol(il), zero)) * saverad
    phys_arrays%flamrow(il)= phys_arrays%flamrow(il) + phys_arrays%flamrol(il)*saverad
    phys_arrays%fsamrow(il)= phys_arrays%fsamrow(il) + phys_arrays%fsamrol(il)*saverad
    phys_arrays%flanrow(il)= phys_arrays%flanrow(il) + const*phys_arrays%flanrol(il)*saverad
    phys_arrays%fsanrow(il)= phys_arrays%fsanrow(il) + const*phys_arrays%fsanrol(il)*saverad
    phys_arrays%fslorow(il)= phys_arrays%fslorow(il) + phys_arrays%fslorol(il)*saverad
    fsgfact    = max(phys_arrays%fsgrol(il), zero)
    phys_arrays%fsgrow(il) = phys_arrays%fsgrow(il) + fsgfact*saverad
    !
    !       * the input solar radiation is stored in "OFSG" for the
    !       * purposes of the coupled ocean model.
    !
    phys_arrays%ofsgrol(il)= phys_arrays%ofsgrol(il)+ fsgfact*savebeg
    phys_arrays%fsgirol(il)= phys_arrays%fsgirol(il)+ phys_arrays%fsgrot(il,iosic)*savebeg
    phys_arrays%fsgorol(il)= phys_arrays%fsgorol(il)+ phys_arrays%fsgrot(il,iowat)*savebeg
    phys_arrays%fsdrow(il) = phys_arrays%fsdrow(il) + (max(phys_arrays%fsdrol(il), zero)) * saverad
    phys_arrays%fsvrow(il) = phys_arrays%fsvrow(il) + (max(phys_arrays%fsvrol(il), zero)) * saverad
    fssfact    = max((phys_arrays%fsvrol(il)+phys_arrays%fsirol(il)), zero)
    phys_arrays%fssrow(il) = phys_arrays%fssrow(il) + fssfact * saverad
    phys_arrays%fdlrow(il) = phys_arrays%fdlrow(il) + phys_arrays%fdlrol(il) * saverad
    phys_arrays%flgrow(il) = phys_arrays%flgrow(il)  + phys_arrays%flgrol(il)  * saverad
    phys_arrays%cldtrow(il)= phys_arrays%cldtrow(il) + phys_arrays%cldtrol(il) * saverad
    phys_arrays%cldorow(il)= phys_arrays%cldorow(il) + phys_arrays%cldorol(il) * saverad
    phys_arrays%clwtrow(il)= phys_arrays%clwtrow(il) + phys_arrays%clwtrol(il) * saverad
    phys_arrays%cictrow(il)= phys_arrays%cictrow(il) + phys_arrays%cictrol(il) * saverad
    phys_arrays%fsrrow(il) = phys_arrays%fsrrow (il) + (max(phys_arrays%fsrrol (il), zero)) * saverad
    phys_arrays%fsrcrow(il)= phys_arrays%fsrcrow(il) + (max(phys_arrays%fsrcrol(il), zero)) * saverad
    phys_arrays%olrrow(il) = phys_arrays%olrrow (il) + phys_arrays%olrrol(il)  * saverad
    phys_arrays%olrcrow(il)= phys_arrays%olrcrow(il) + phys_arrays%olrcrol(il) * saverad
    fsgcfact   = max(phys_arrays%csbrol(il), zero)
    csdf       = phys_arrays%csdrol (il) + phys_arrays%csfrol(il)
    phys_arrays%fsgcrow(il)= phys_arrays%fsgcrow(il) + fsgcfact * saverad
    phys_arrays%flgcrow(il)= phys_arrays%flgcrow(il) + phys_arrays%clbrol(il) * saverad
    phys_arrays%fsscrow(il)= phys_arrays%fsscrow(il) + (max(csdf, zero))       * saverad
    phys_arrays%fsdcrow(il)= phys_arrays%fsdcrow(il) + (max(phys_arrays%csdrol(il), zero)) * saverad
    phys_arrays%fdlcrow(il)= phys_arrays%fdlcrow(il) + phys_arrays%fdlcrol(il) * saverad
    !
    phys_arrays%cldt3hrow(il)=phys_arrays%cldt3hrow(il) + phys_arrays%cldtrol(il)*save3hr
    phys_arrays%fdl3hrow (il)=phys_arrays%fdl3hrow (il) + phys_arrays%fdlrol (il)*save3hr
    phys_arrays%fdlc3hrow(il)=phys_arrays%fdlc3hrow(il) + phys_arrays%fdlcrol(il)*save3hr
    phys_arrays%flg3hrow (il)=phys_arrays%flg3hrow (il) + phys_arrays%flgrol (il)*save3hr
    phys_arrays%fss3hrow (il)=phys_arrays%fss3hrow (il) + fssfact    *save3hr
    phys_arrays%fssc3hrow(il)=phys_arrays%fssc3hrow(il) + (max(csdf, zero))      * save3hr
    phys_arrays%fsd3hrow (il)=phys_arrays%fsd3hrow (il) + (max(phys_arrays%fsdrol(il), zero))* save3hr
    phys_arrays%fsg3hrow (il)=phys_arrays%fsg3hrow (il) + fsgfact    *save3hr
    phys_arrays%fsgc3hrow(il)=phys_arrays%fsgc3hrow(il) + fsgcfact   *save3hr

    phys_arrays%olr3hrow(il)  = phys_arrays%olr3hrow (il)  + phys_arrays%olrrol(il)*save3hr
    phys_arrays%fsr3hrow(il)  = phys_arrays%fsr3hrow (il) &
                        + (max(phys_arrays%fsrrol (il), zero))*save3hr
    phys_arrays%olrc3hrow(il) = phys_arrays%olrc3hrow (il) + phys_arrays%olrcrol(il) * save3hr
    phys_arrays%fsrc3hrow(il) = phys_arrays%fsrc3hrow(il) &
                        + (max(phys_arrays%fsrcrol(il), zero))*save3hr
    phys_arrays%fso3hrow(il)  = phys_arrays%fso3hrow(il) + (max(phys_arrays%fsorol(il), zero)) * save3hr
    phys_arrays%clwt3hrow(il) = phys_arrays%clwt3hrow(il) + phys_arrays%clwtrol(il) * save3hr
    phys_arrays%cict3hrow(il) = phys_arrays%cict3hrow(il) + phys_arrays%cictrol(il) * save3hr

    phys_arrays%fssrol (il)    = fssfact
    phys_arrays%fsscrol(il)    = max(csdf, zero)
    phys_arrays%fsgcrol(il)    = fsgcfact

    phys_arrays%baltrol(il)    = max(phys_arrays%fsorol(il)-phys_arrays%fsrrol(il)-phys_arrays%olrrol(il), zero)

  end do

#if defined(rad_flux_profs)
! accumulate radiative flux profiles
      do l = 1, ilev+2
         do il = il1, il2
            phys_arrays%fsaurow(il,l) = phys_arrays%fsaurow(il,l) + phys_arrays%fsaurol(il,l)*saverad
            phys_arrays%fsadrow(il,l) = phys_arrays%fsadrow(il,l) + phys_arrays%fsadrol(il,l)*saverad
            phys_arrays%flaurow(il,l) = phys_arrays%flaurow(il,l) + phys_arrays%flaurol(il,l)*saverad
            phys_arrays%fladrow(il,l) = phys_arrays%fladrow(il,l) + phys_arrays%fladrol(il,l)*saverad
            phys_arrays%fscurow(il,l) = phys_arrays%fscurow(il,l) + phys_arrays%fscurol(il,l)*saverad
            phys_arrays%fscdrow(il,l) = phys_arrays%fscdrow(il,l) + phys_arrays%fscdrol(il,l)*saverad
            phys_arrays%flcurow(il,l) = phys_arrays%flcurow(il,l) + phys_arrays%flcurol(il,l)*saverad
            phys_arrays%flcdrow(il,l) = phys_arrays%flcdrow(il,l) + phys_arrays%flcdrol(il,l)*saverad
         end do ! il
      end do ! l
#endif

#if defined (explvol)
      if (ivtau == 2) then
         do il = il1, il2
            phys_arrays%w055_vtau_sa_row(il) = phys_arrays%w055_vtau_sa_row(il) &
                            + phys_arrays%w055_vtau_sa_rol(il)*saverad
            phys_arrays%w110_vtau_sa_row(il) = phys_arrays%w110_vtau_sa_row(il) &
                            + phys_arrays%w110_vtau_sa_rol(il)*saverad
         end do ! il

         do l = 1, ilev
          do il = il1, il2
            phys_arrays%w055_ext_gcm_sa_row(il,l) = phys_arrays%w055_ext_gcm_sa_row(il,l) &
                                + phys_arrays%w055_ext_gcm_sa_rol(il,l)*saverad
            phys_arrays%w110_ext_gcm_sa_row(il,l) = phys_arrays%w110_ext_gcm_sa_row(il,l) &
                                + phys_arrays%w110_ext_gcm_sa_rol(il,l)*saverad
          end do ! il
         end do ! l
       end if
#endif

#if defined (aodpth)
        do il=il1,il2
            phys_arrays%exb1row(il) = phys_arrays%exb1row(il) + phys_arrays%exb1rol(il)*saverad
            phys_arrays%exb2row(il) = phys_arrays%exb2row(il) + phys_arrays%exb2rol(il)*saverad
            phys_arrays%exb3row(il) = phys_arrays%exb3row(il) + phys_arrays%exb3rol(il)*saverad
            phys_arrays%exb4row(il) = phys_arrays%exb4row(il) + phys_arrays%exb4rol(il)*saverad
            phys_arrays%exb5row(il) = phys_arrays%exb5row(il) + phys_arrays%exb5rol(il)*saverad
            phys_arrays%exbtrow(il) = phys_arrays%exbtrow(il) + phys_arrays%exbtrol(il)*saverad
            phys_arrays%odb1row(il) = phys_arrays%odb1row(il) + phys_arrays%odb1rol(il)*saverad
            phys_arrays%odb2row(il) = phys_arrays%odb2row(il) + phys_arrays%odb2rol(il)*saverad
            phys_arrays%odb3row(il) = phys_arrays%odb3row(il) + phys_arrays%odb3rol(il)*saverad
            phys_arrays%odb4row(il) = phys_arrays%odb4row(il) + phys_arrays%odb4rol(il)*saverad
            phys_arrays%odb5row(il) = phys_arrays%odb5row(il) + phys_arrays%odb5rol(il)*saverad
            phys_arrays%odbtrow(il) = phys_arrays%odbtrow(il) + phys_arrays%odbtrol(il)*saverad
            phys_arrays%odbvrow(il) = phys_arrays%odbvrow(il) + phys_arrays%odbvrol(il)*saverad
            phys_arrays%ofb1row(il) = phys_arrays%ofb1row(il) + phys_arrays%ofb1rol(il)*saverad
            phys_arrays%ofb2row(il) = phys_arrays%ofb2row(il) + phys_arrays%ofb2rol(il)*saverad
            phys_arrays%ofb3row(il) = phys_arrays%ofb3row(il) + phys_arrays%ofb3rol(il)*saverad
            phys_arrays%ofb4row(il) = phys_arrays%ofb4row(il) + phys_arrays%ofb4rol(il)*saverad
            phys_arrays%ofb5row(il) = phys_arrays%ofb5row(il) + phys_arrays%ofb5rol(il)*saverad
            phys_arrays%ofbtrow(il) = phys_arrays%ofbtrow(il) + phys_arrays%ofbtrol(il)*saverad
            phys_arrays%abb1row(il) = phys_arrays%abb1row(il) + phys_arrays%abb1rol(il)*saverad
            phys_arrays%abb2row(il) = phys_arrays%abb2row(il) + phys_arrays%abb2rol(il)*saverad
            phys_arrays%abb3row(il) = phys_arrays%abb3row(il) + phys_arrays%abb3rol(il)*saverad
            phys_arrays%abb4row(il) = phys_arrays%abb4row(il) + phys_arrays%abb4rol(il)*saverad
            phys_arrays%abb5row(il) = phys_arrays%abb5row(il) + phys_arrays%abb5rol(il)*saverad
            phys_arrays%abbtrow(il) = phys_arrays%abbtrow(il) + phys_arrays%abbtrol(il)*saverad
!
            phys_arrays%exs1row(il) = phys_arrays%exs1row(il) + phys_arrays%exs1rol(il)*saverad
            phys_arrays%exs2row(il) = phys_arrays%exs2row(il) + phys_arrays%exs2rol(il)*saverad
            phys_arrays%exs3row(il) = phys_arrays%exs3row(il) + phys_arrays%exs3rol(il)*saverad
            phys_arrays%exs4row(il) = phys_arrays%exs4row(il) + phys_arrays%exs4rol(il)*saverad
            phys_arrays%exs5row(il) = phys_arrays%exs5row(il) + phys_arrays%exs5rol(il)*saverad
            phys_arrays%exstrow(il) = phys_arrays%exstrow(il) + phys_arrays%exstrol(il)*saverad
            phys_arrays%ods1row(il) = phys_arrays%ods1row(il) + phys_arrays%ods1rol(il)*saverad
            phys_arrays%ods2row(il) = phys_arrays%ods2row(il) + phys_arrays%ods2rol(il)*saverad
            phys_arrays%ods3row(il) = phys_arrays%ods3row(il) + phys_arrays%ods3rol(il)*saverad
            phys_arrays%ods4row(il) = phys_arrays%ods4row(il) + phys_arrays%ods4rol(il)*saverad
            phys_arrays%ods5row(il) = phys_arrays%ods5row(il) + phys_arrays%ods5rol(il)*saverad
            phys_arrays%odstrow(il) = phys_arrays%odstrow(il) + phys_arrays%odstrol(il)*saverad
            phys_arrays%odsvrow(il) = phys_arrays%odsvrow(il) + phys_arrays%odsvrol(il)*saverad
            phys_arrays%ofs1row(il) = phys_arrays%ofs1row(il) + phys_arrays%ofs1rol(il)*saverad
            phys_arrays%ofs2row(il) = phys_arrays%ofs2row(il) + phys_arrays%ofs2rol(il)*saverad
            phys_arrays%ofs3row(il) = phys_arrays%ofs3row(il) + phys_arrays%ofs3rol(il)*saverad
            phys_arrays%ofs4row(il) = phys_arrays%ofs4row(il) + phys_arrays%ofs4rol(il)*saverad
            phys_arrays%ofs5row(il) = phys_arrays%ofs5row(il) + phys_arrays%ofs5rol(il)*saverad
            phys_arrays%ofstrow(il) = phys_arrays%ofstrow(il) + phys_arrays%ofstrol(il)*saverad
            phys_arrays%abs1row(il) = phys_arrays%abs1row(il) + phys_arrays%abs1rol(il)*saverad
            phys_arrays%abs2row(il) = phys_arrays%abs2row(il) + phys_arrays%abs2rol(il)*saverad
            phys_arrays%abs3row(il) = phys_arrays%abs3row(il) + phys_arrays%abs3rol(il)*saverad
            phys_arrays%abs4row(il) = phys_arrays%abs4row(il) + phys_arrays%abs4rol(il)*saverad
            phys_arrays%abs5row(il) = phys_arrays%abs5row(il) + phys_arrays%abs5rol(il)*saverad
            phys_arrays%abstrow(il) = phys_arrays%abstrow(il) + phys_arrays%abstrol(il)*saverad
        end do
#endif
  !=======================================================================
  !     * accumulate the physical effects contributions.
  !     * evaluate shortwave heating rate and net downward solar flux at
  !     * the surface in terms of current local zenith angle.
  !     * also accumulate the number of times the temperature passed to the
  !     * radiative transfer was out of bounds.

  do l=1,ilev
    do il=il1,il2
      phys_arrays%tbndrow(il,l) = phys_arrays%tbndrow(il,l) + phys_arrays%tbndrol(il,l)*saverad
      phys_arrays%ea55row(il,l) = phys_arrays%ea55row(il,l) + phys_arrays%ea55rol(il,l)*saverad
#if (defined (tprhsc) || defined (radforce))
            phys_arrays%ttpsrow(il,l) = phys_arrays%ttpsrow(il,l)+phys_arrays%hrsrow(il,l)*saverad
            phys_arrays%ttplrow(il,l) = phys_arrays%ttplrow(il,l)+phys_arrays%hrlrow(il,l)*saverad
            phys_arrays%ttscrow(il,l) = phys_arrays%ttscrow(il,l)+phys_arrays%hrscrow(il,l)*saverad
            phys_arrays%ttlcrow(il,l) = phys_arrays%ttlcrow(il,l)+phys_arrays%hrlcrow(il,l)*saverad
#endif
      phys_arrays%ttpsrol(il,l) = phys_arrays%hrsrow(il,l)
      phys_arrays%ttplrol(il,l) = phys_arrays%hrlrow(il,l)
      phys_arrays%ttscrol(il,l) = phys_arrays%hrscrow(il,l)
      phys_arrays%ttlcrol(il,l) = phys_arrays%hrlcrow(il,l)
    end do
  end do ! loop 350
#if defined (radforce)
!
      if (rf_adj) then
        !--- adjusted radiative forcing
        do nrf=1,nrfp
          do il=il1,il2
            ll=max(phys_arrays%kthrol(il),1.0)
            !--- update t_*-t_o above the tropopause
            !--- note: stratosphere in levels 1:kthrol(il)
            phys_arrays%rdtrol_r(il,1:ll,nrf) = &
          (phys_arrays%hrsrow_r(il,1:ll,nrf) + phys_arrays%hrlrow_r(il,1:ll,nrf) &
         - phys_arrays%hrsrow  (il,1:ll)     - phys_arrays%hrlrow  (il,1:ll) ) * 2.0*delt
            !--- zero out t_* - t_o below the tropopause
            !--- troposphere in levels kthrol(il)+1:ilev
            ll=min(phys_arrays%kthrol(il)+1.0,real(ilev))
            phys_arrays%rdtrol_r(il,ll:ilev,nrf) = 0.0
          end do
        end do
      else
        !--- instantaneous radiative forcing
        !--- zero out array holding t_* - t_o
        phys_arrays%rdtrol_r(:,:,:)=0.0
      end if

      do nrf=1,nrfp
! accumulate radiative flux profiles from secondary radiation calls
         do l=1,ilev+2
          do il=il1,il2
            phys_arrays%fsaurow_r(il,l,nrf) = phys_arrays%fsaurow_r(il,l,nrf) &
                           + phys_arrays%fsaurol_r(il,l,nrf)*saverad
            phys_arrays%fsadrow_r(il,l,nrf) = phys_arrays%fsadrow_r(il,l,nrf) &
                           + phys_arrays%fsadrol_r(il,l,nrf)*saverad
            phys_arrays%flaurow_r(il,l,nrf) = phys_arrays%flaurow_r(il,l,nrf) &
                           + phys_arrays%flaurol_r(il,l,nrf)*saverad
            phys_arrays%fladrow_r(il,l,nrf) = phys_arrays%fladrow_r(il,l,nrf) &
                           + phys_arrays%fladrol_r(il,l,nrf)*saverad
            phys_arrays%fscurow_r(il,l,nrf) = phys_arrays%fscurow_r(il,l,nrf) &
                           + phys_arrays%fscurol_r(il,l,nrf)*saverad
            phys_arrays%fscdrow_r(il,l,nrf) = phys_arrays%fscdrow_r(il,l,nrf) &
                           + phys_arrays%fscdrol_r(il,l,nrf)*saverad
            phys_arrays%flcurow_r(il,l,nrf) = phys_arrays%flcurow_r(il,l,nrf) &
                           + phys_arrays%flcurol_r(il,l,nrf)*saverad
            phys_arrays%flcdrow_r(il,l,nrf) = phys_arrays%flcdrow_r(il,l,nrf) &
                           + phys_arrays%flcdrol_r(il,l,nrf)*saverad
          end do ! il
         end do ! l

        !--- accumulate delta t from secondary radiation calls
        do l=1,ilev
        do il=il1,il2
            !--- temperature anomaly
            phys_arrays%rdtrow_r(il,l,nrf) = phys_arrays%rdtrow_r(il,l,nrf) + &
                            phys_arrays%rdtrol_r(il,l,nrf) * saverad
        end do
        end do
      end do
#endif
#if (defined(xtrals) && (defined(use_cosp) || defined(use_mcica)))
      do il = il1, il2
         phys_arrays%reliqrow(il)  = phys_arrays%reliqrow(il) &
                  + (phys_arrays%reliqrol(il)*phys_arrays%cldliqrol(il))*saverad

         phys_arrays%reicerow(il)  = phys_arrays%reicerow(il) &
                  + (phys_arrays%reicerol(il)*phys_arrays%cldicerol(il))*saverad

         phys_arrays%ctlncrow(il)  = phys_arrays%ctlncrow(il) &
                  + (phys_arrays%ctlncrol(il)*phys_arrays%cldliqrol(il))*saverad

         phys_arrays%cllncrow(il)  = phys_arrays%cllncrow(il) &
                  + (phys_arrays%cllncrol(il)*phys_arrays%cldliqrol(il))*saverad

         phys_arrays%cldliqrow(il) = phys_arrays%cldliqrow(il) + phys_arrays%cldliqrol(il)*saverad
         phys_arrays%cldicerow(il) = phys_arrays%cldicerow(il) + phys_arrays%cldicerol(il)*saverad
      end do ! il

      do l = 1, ilev
         do il = il1, il2
            phys_arrays%rliqrow(il,l) = phys_arrays%rliqrow(il,l) &
                     + (phys_arrays%rliqrol(il,l)*phys_arrays%cliqrol(il,l))*saverad
            phys_arrays%ricerow(il,l) = phys_arrays%ricerow(il,l) &
                     + (phys_arrays%ricerol(il,l)*phys_arrays%cicerol(il,l))*saverad

            phys_arrays%rlncrow(il,l) = phys_arrays%rlncrow(il,l) &
                     + (phys_arrays%rlncrol(il,l)*phys_arrays%cliqrol(il,l))*saverad

            phys_arrays%cliqrow(il,l) = phys_arrays%cliqrow(il,l) + phys_arrays%cliqrol(il,l)*saverad
            phys_arrays%cicerow(il,l) = phys_arrays%cicerow(il,l) + phys_arrays%cicerol(il,l)*saverad
         end do ! il
      end do ! l
#endif

   return
  end subroutine radiation

 end module radiation_mod
