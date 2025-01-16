!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine conv17 (t, qh, u, v, pcp, pcps, pressg, tcv, pblt, del, shj,  &
                   sgj, shtj, sgbj, tf, wst, utg, vtg, xh,               &
                   dqldt, hno3row, nh3row, nh4row, co2row, o3row,        &
                   sso3row, sshprow, sdo3row, sdhprow, phsrow, phdrow,   &
                   depbrol, bcdrol, tcdrol, clcvrow, qfxrow, tfxrow,     &
                   wdd4row, wdd6row, wds4row, wds6row,                   &
                   wdddrow, wddarow, wddcrow, wddbrow, wddorow, wddsrow, &
                   wdsdrow, wdsarow, wdscrow, wdsbrow, wdsorow, wdssrow, &
                   cbmf, cqfxrow, chfxrow, sclf, scdn, slwc, cvmcrow,    &
                   smcrow, dmcurow, dmcdrow, cinhrol, caperol, bcsrol,   &
                   tcsrol, cscbrol, cdcbrol, dmcrol,                     &
                   ttpm, ttpc, qtpm, qtpc, xtpm, xtpc,                   &
                   ilev, ilevm, ilg, il1, il2,                           &
                   delt, ztmst, jlat, kount, lsvchem, lsvconv,           &
                   ifizcon, ntrac, lstag, switch_pla,                    &
                   scheme_deep_conv, rscal, switch_shallow_convection,   &
  ! Additional variables used by gas-phase chemistry:
                   switch_gas_chem, wflxrow,                             &
		   emlnrol, elnirol, elcgrol, elccrol, elitrol, olitrol, &
                   plclrol, rrol, rsrol, radj,                           &
		   switch_lightning, capex, phis, emisln)
  !
  !     * performs deep convective adjustment based on mass-flux closure
  !     * algorithm.

  !     ************************ index of variables **********************
  !     *  i     => input arrays.
  !     * i/o    => input/output arrays.
  !     *  w     => work arrays.
  !     *  wg    => work arrays operating only on gathered points.
  !     * ic     => input data constants.
  !     *  c     => data constants pertaining to subroutine itself.

  !  wg * acor     correction factor for cloud base mass flux.
  !  wg * acorx    correction factor for cloud base mass flux for tracers.
  !  wg * alpha    array of vertical differencing used (=1. for upstream).
  !  wg * betad    downward mass flux at cloud base.
  !  wg * betau    upward   mass flux at cloud base.
  !  w  * cape     convective available potential energy.
  !  wg * capeg    gathered convective available potential energy.
  !  c  * capelmt  threshold value for cape for deep convection.
  ! ic  * cpres    specific heat at constant pressure in j/kg-degk.
  !  o  * chfxrow  flux of liquid water static energy (positive upward)
  !     *          at cloud base.
  !  o  * cqfxrow  flux of total water mixing ratio (positive upward)
  !     *          at cloud base.
  !  o  * cvmc     mass-flux (saved as output field for cloud variance).
  !  i  * del      local sigma half-level thickness (i.e. dshj).
  ! ic  * delt     length of model time-step in seconds.
  ! ic  * ztmst    length of model advection time-step in seconds.
  ! i/o * dmcrow   grid slice of deep mass flux in kg/m2-s (isvconv).
  ! i   * co2row   grid slice of co2 (ppv)
  ! o   * dmcurow  grid slice of upward deep mass flux in kg/m2-s (isvconv).
  ! o   * dmcdrow  grid slice of downwd deep mass flux in kg/m2-s (isvconv).
  !  wg * dp       layer thickness in mbs (between upper/lower interface).
  !  wg * dqdt     mixing ratio tendency at gathered points.
  !  wg * dsdt     dry static energy ("TEMP") tendency at gathered points.
  !  wg * dsr      density ratio rho(air)/rho(dry_air). units: kg/m**3.
  !  wg * dudt     u-wind tendency at gathered points.
  !  wg * dvdt     v-wind tendency at gathered points.
  !  wg * dxdt     tracer tendency at gathered points.
  !  wg * dsubcld  layer thickness in mbs between lcl and maxi.
  ! ic  * grav     acceleration due to gravity in m/sec2.
  !  wg * du       detrainment in updraft.
  !  wg * ed       entrainment in downdraft.
  !  wg * edo      entrainment in downdraft (passed from cldprpb to contra3).
  !  wg * eu       entrainment in updraft.
  !  wg * hmn      moist static energy.
  !  wg * hsat     saturated moist static energy.
  !  w  * ideep    holds position of gathered points vs longitude index.
  ! ic  * ilev     number of model levels.
  ! ic  * ilevm    ilev-1.
  ! ic  * ilg      lon+2 = size of grid slice.
  ! ic  * il1,il2  start and end longitude indices for latitude circle.
  ! ic  * lsvchem  logical switch to save extra chemistry  fields.
  ! ic  * lsvconv  logical switch to save extra convection fields.
  !  wg * j0       detrainment initiation level index.
  !  wg * jd       downdraft   initiation level index.
  ! ic  * jlat     gaussian latitude index.
  !  wg * jt       top  level index of deep cumulus convection.
  ! ic  * kount    current model timestep number.
  !  w  * lcl      base level index of deep cumulus convection.
  !  wg * lclg     gathered values of lcl.
  !  w  * lel      index of highest theoretical convective plume.
  !  wg * lelg     gathered values of lel.
  !  w  * lon      index of onset level for deep convection.
  !  wg * long     gathered values of lon.
  !  w  * maxi     index of level with largest moist static energy.
  !  wg * maxg     gathered values of maxi.
  !  wg * mb       cloud base mass flux.
  !  wg * mc       net upward (scaled by mb) cloud mass flux.
  !  wg * md       downward cloud mass flux (positive up).
  !  wg * mu       upward   cloud mass flux (positive up).
  !  w  * p        grid slice of ambient mid-layer pressure in mbs.
  !  W  * PSTA     GRID SLICE OF STAGGERED MID-LAYER PRESSURE IN MBS.
  !  i  * pblt     row of pbl top indices.
  ! i/o * pcp      row of precipitable water in metres.
  !  w  * pcpdh    scaled surface pressure.
  !  w  * pf       grid slice of ambient interface pressure in mbs.
  !  w  * pfsta    grid slice of staggered interface pressure in mbs.
  !  wg * pg       grid slice of gathered values of p.
  !  wg * pstag    grid slice of gathered values of psta.
  !  wg * pfstag   grid slice of gathered values of pfsta.
  !  i  * pressg   row of surface pressure in pa.
  !  w  * q        grid slice of mixing ratio.
  !  wg * qd       grid slice of mixing ratio in downdraft.
  !  wg * qdb      row of qd at cloud base.
  !  wg * qg       grid slice of gathered values of q.
  ! i/o * qh       grid slice of specific humidity.
  !  wg * qhg      grid slice of gathered values of qh
  !  w  * qh0      grid slice of initial specific humidity.
  !  wg * qhat     grid slice of upper interface mixing ratio.
  !  wg * ql       grid slice of cloud liquid water.
  !  wg * qs       grid slice of saturation mixing ratio (gathered)
  !  w  * qstp     grid slice of parcel temp. saturation mixing ratio.
  !  wg * qstpg    grid slice of gathered values of qstp.
  !  wg * qu       grid slice of mixing ratio in updraft.
  !  ic * rgas     total (wet) air gas constant.
  !  wg * rl       row of latent heat of vaporization.
  !  w  * s        grid slice of scaled dry static energy (t+gz/cp).
  !  o  * scdn     cloud droplet number concentration in 1/m3.
  !  o  * sclf     cloud fraction (0..1.)
  !  wg * sd       grid slice of dry static energy in downdraft.
  !  wg * sdb      row of sd at cloud base.
  !  wg * sg       grid slice of gathered values of s.
  !  wg * shat     grid slice of upper interface dry static energy.
  !  i  * shtj     grid slice of local top interface sigma values.
  !  i  * shj      grid slice of local half-level sigma values.
  !  i  * sgj      grid slice of staggered half-level sigma values
  !  i  * sgbj     grid slice of staggered bottom interface sigma values
  !  o  * slwc     grid-cell mean cloud water content in kg/kg.
  !  o  * smcrow   grid slice of shallow mass flux in kg/m2-s (isvconv).
  !  wg * su       grid slice of dry static energy in updraft.
  !  wg * sumdq    row of vertically-integrated scaled mixing ratio change.
  !  wg * sumdt    row of vertically-integrated dry static energy change.
  !  wg * sumdx    row of vertically-integrated tracer values.
  !  wg * sumdx2   chained-latitude sum of vertically-integrated tracer
  !                values (for conservation check).
  !  wg * sumq     row of vertically-integrated mixing ratio change.
  ! i/o * t        grid slice of temperature at mid-layer.
  !  o  * tcv      row of top-of-deep-convection indices passed out.
  !  i  * tf       grid slice of temperature at interface.
  !  wg * tg       grid slice of gathered values of t.
  !  w  * tl       row of parcel temperature at lcl.
  !  wg * tlg      grid slice of gathered values of tl.
  !  w  * tp       grid slice of parcel temperatures.
  !  wg * tpg      grid slice of gathered values of tp.
  ! i/o * u        grid slice of u-wind (real).
  !  wg * ug       grid slice of gathered values of u.
  ! i/o * utg      grid slice of u-wind tendency (real).
  ! i/o * v        grid slice of v-wind (real).
  !  wg * vg       grid slice of gathered values of v.
  ! i/o * vtg      grid slice of v-wind tendency (real).
  !  i  * w        grid slice of diagnosed large-scale vertical velocity.
  !  o  * wst      row of wstar from shallow convection.
  !  w  * x        grid slice of tracer mixing ratios.
  !  w  * xd       grid slice of cloud downdraft tracer values.
  !  w  * xg       grid slice of gathered tracer values.
  ! i/o * xh       grid slice of tracers (possibly not mixing ratio).
  !  w  * xhat     grid slice of upper interface tracer values.
  !  w  * xu       grid slice of cloud updraft tracer values.
  !  w  * z        grid slice of ambient mid-layer height in metres.
  !  w  * zf       grid slice of ambient interface height in metres.
  !  wg * zfg      grid slice of gathered values of zf.
  !  wg * zg       grid slice of gathered values of z.
  !     ******************************************************************
  !
  use phys_consts,      only: grav, rgas, rgasv, cpres, hv, depth, mma_kg, rgocp, tvfa, pi, eps1, eps2, rw1, rw2, rw3
  use lightning_mod,    only: lflash
  use phys_parm_defs,   only: ap_c0fac,              &
                              ap_deep_conv_yp_pwr,   &
                              ap_deep_conv_scale_cvmc 
   
  use chem_params_mod,  only: nwflx, irnpos, chnrya, chnryb
  use tracers_info_mod, only: modl_tracers, iso2, iso4, ihpo, issa, issc, &
                              idua, iduc, ibco, ibcy, ioco, iocy
  implicit none
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  integer, intent(in) :: ifizcon  !< Switch to save convective tracer tendency terms (0 = don't save, 1 = save) \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilevm  !< Number of vertical levels minus 1\f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: lsvconv  !< Switch to save extra convection diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_pla !< Switch to use PAM or bulk aerosol scheme  \f$[unitless]\f$
  real, intent(in) :: ztmst

  logical, intent(in) :: lstag
  logical, intent(in) :: switch_gas_chem
  logical, intent(in) :: switch_lightning
  logical, intent(in) :: switch_shallow_convection !< Switch tu turn on or off the shallow convection scheme (default is true)
  !
  character(len=*), intent(in) :: scheme_deep_conv  !< String to switch the deep-convection scheme
  !
  !     * general i/o fields:
  !
  real, intent(inout)  , dimension(ilg,ilev,ntrac)  :: xh !< Variable description\f$[units]\f$

  real, intent(inout)  , dimension(ilg,ilev)        :: t !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: qh !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: u !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: v !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: utg !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: vtg !< Variable description\f$[units]\f$

  real, intent(out)    , dimension(ilg,ilev)        :: sclf !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)        :: scdn !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)        :: slwc !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg,ilev)        :: dqldt !< Variable description\f$[units]\f$

  real, intent(in)     , dimension(ilg,ilev)        :: del !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg,ilev)        :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in)     , dimension(ilg,ilev+1)      :: shtj !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg,ilev+1)      :: tf !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg,ilev)        :: sgj  !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in)     , dimension(ilg,ilev)        :: sgbj  !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in)     , dimension(ilg)             :: radj  !< latitude \f$[radians]\f$
  real, intent(inout)  , dimension(ilg)             :: pcp !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg)             :: pcps !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg)             :: tcv !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg)             :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in)     , dimension(ilg)             :: pblt !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg)             :: wst !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg)             :: qfxrow !< Variable description\f$[units]\f$
  real, intent(in)     , dimension(ilg)             :: tfxrow !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg)             :: cbmf !< Variable description\f$[units]\f$
  real, intent(inout)  , dimension(ilg)             :: rscal 
  !
  ! Fields for lightning
  real, intent(out) , dimension(ilg,ilev)           :: emlnrol !< 3D lightning NOx emissions \f$[molec/cm^2/sec]\f$
  real, intent(out) , dimension(ilg)                :: elnirol !< vertically integrated lightning NOx emissions \f$[molec/cm^2/sec]\f$
  real, intent(out) , dimension(ilg)                :: elcgrol !< cloud-to-ground lightning flash rate \f$[flashes/cm^2/sec]\f$
  real, intent(out) , dimension(ilg)                :: elccrol !< cloud-to-cloud lightning flash rate \f$[flashes/cm^2/sec]\f$
  real, intent(out) , dimension(ilg)                :: elitrol !< total lightning flash rate \f$[flashes/cm^2/sec]\f$
  real, intent(out) , dimension(ilg)                :: olitrol !< lightning occurence \f$[unitless]\f$
  real, intent(out) , dimension(ilg)                :: rrol  !< column saturation ratio, r
  real, intent(out) , dimension(ilg)                :: rsrol !< standardized r
  real, intent(out) , dimension(ilg)                :: plclrol !< pressure at LCL level
  real, intent(in)  , dimension(ilg)                :: phis    !< surface geopotential \f$[m2/sec2]\f$
  real, intent(out) , dimension(ilg)                :: capex   !< convective available potential energy \f$[J/kg]\f$

  ! Fields required for wet deposition of gas-phase chemical species:
  real, intent(out)    , dimension(ilg,nwflx)       :: wflxrow
  !
  ! 3D distribution of NOx emissions from lightning. For now this is not
  ! calculated, and instead is set explicitly to zero in this routine as well
  ! as in chem3_main_mod.F90 so it doesn't mess anything up.
  ! TO DO: Cyndi uses the name EMISLN as well and it might be good to call the
  ! inactive gas-phase one something else, to avoid confusion.
  real, intent(out)    , dimension(ilg,ilev)        :: emisln
  !
  !     * physics tendencies (only if ifizcon/=0):
  !
  real, intent(out)    , dimension(ilg,ilev,ntrac)  :: xtpm !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev,ntrac)  :: xtpc !< Variable description\f$[units]\f$

  real, intent(out)    , dimension(ilg,ilev)        :: ttpm !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)        :: ttpc !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)        :: qtpm !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)        :: qtpc !< Variable description\f$[units]\f$
  !
  !     * chemistry constituent input fields:
  !

  real, intent(in)    , dimension(ilg,ilev)        :: hno3row !< Variable description\f$[units]\f$
  real, intent(in)    , dimension(ilg,ilev)        :: nh3row !< Variable description\f$[units]\f$
  real, intent(in)    , dimension(ilg,ilev)        :: nh4row !< Variable description\f$[units]\f$
  real, intent(in)    , dimension(ilg,ilev)        :: co2row !< Variable description\f$[units]\f$
  real, intent(in)    , dimension(ilg,ilev)        :: o3row !< Variable description\f$[units]\f$

  !
  !     * other optionally-saved fields:
  !

  real, intent(out)   , dimension(ilg,ilev)        :: phsrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: phdrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: clcvrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: cvmcrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: smcrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: dmcurow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: dmcdrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg,ilev)        :: dmcrol !< Variable description\f$[units]\f$

  real, intent(out)   , dimension(ilg)             :: bcsrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: caperol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: tcsrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: cinhrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: cqfxrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: chfxrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: sshprow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: sso3row !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdsdrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdsarow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdscrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdsbrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdsorow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdssrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wds4row !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wds6row !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: sdhprow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: sdo3row !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdd6row !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdddrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wddarow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wddcrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wddbrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wddorow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wddsrow !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: wdd4row !< Variable description\f$[units]\f$
  real, intent(inout) , dimension(ilg)             :: depbrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: cscbrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: cdcbrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: bcdrol !< Variable description\f$[units]\f$
  real, intent(out)   , dimension(ilg)             :: tcdrol !< Variable description\f$[units]\f$

  !==================================================================
  ! physical (adjustable) parameters
  !

  logical, parameter :: momentm = .false.
  logical, parameter :: balcheck = .false.
  !
  real, parameter :: capelmt = 0.
  real, parameter :: cldcvm = 0.35

  !==================================================================

  real, parameter :: zero = 0.
  !
  !***************************************************
  !     * internal work fields:
  !***************************************************
  !
  real :: aconv
  real :: acort
  real :: afs
  real :: atempo
  real :: c0fac
  real :: dqdtmin
  real :: dsdtmin
  real :: dxdtmin
  integer :: ico2
  integer :: ihno3
  integer :: il
  integer :: ilgg
  integer :: inh3
  integer :: io3
  integer :: iu
  integer :: iv
  integer :: jno
  integer :: jyes
  integer :: k
  integer :: l
  integer :: lengath
  integer :: msg
  integer :: msgg
  integer :: n
  integer :: ntrac_phs
  logical :: no_shallow_conv
  real :: qdifr
  real :: rog
  real :: sdifr
  real :: epslim
  real :: estref
  real :: etmp
  real :: ttt
  real :: pwr      ! power of the relationship K ~ m_b ** (1+pwr) -> Ca: Now set to
                   ! at 1./2. to be consistent with the adaptive damping time scale (tauref).


  real :: anum
  real :: zrho
  real :: drdqv  
  real :: rfx 
  real :: tpot
  real :: tvpot
  real :: vptflx 
  real :: wftmp 
  real :: sdtheta
  real :: sdqtot 

  real :: dlambw 
  real :: lambef   
  real :: rtest
  real :: wftmp_scale
  real :: std_theta_q_scale


  integer, parameter :: ntra_cnv = 6
  integer, parameter :: neqp = 13
  !
  !     * general work fields:
  !
  real  , dimension(ilg,ilev,ntrac)  :: x
  real  , dimension(ilg,ilev,ntra_cnv) :: xga
  real  , dimension(ilg,ntrac)       :: acorx
  real  , dimension(ilg,ntrac)       :: xsrc
  real  , dimension(ilg,ntrac)       :: xsnk
  real  , dimension(ilg,ntrac)       :: xsrc1
  real  , dimension(ilg,ntrac)       :: xsrc2
  real  , dimension(ilg,ilev)        :: q
  real  , dimension(ilg,ilev)        :: p
  real  , dimension(ilg,ilev)        :: z
  real  , dimension(ilg,ilev)        :: s
  real  , dimension(ilg,ilev)        :: qh0
  real  , dimension(ilg,ilev)        :: tp
  real  , dimension(ilg,ilev)        :: zf
  real  , dimension(ilg,ilev)        :: pf
  real  , dimension(ilg,ilev)        :: pfg
  real  , dimension(ilg,ilev)        :: qstp
  real  , dimension(ilg,ilev)        :: dsr
  real  , dimension(ilg,ilev)        :: psta
  real  , dimension(ilg,ilev)        :: pfsta
  real  , dimension(ilg)             :: cape
  real  , dimension(ilg)             :: tl
  real  , dimension(ilg)             :: sumq
  real  , dimension(ilg,ilev)        :: zxql !< Variable description\f$[units]\f$
  real  , dimension(ilg)             :: pcpdh
  real  , dimension(ilg)             :: rl
  real  , dimension(ilg)             :: sumdt
  real  , dimension(ilg)             :: sumdq
  real  , dimension(ilg)             :: wrk
  real  , dimension(ilg)             :: acor
  integer,dimension(ilg)             :: lcl
  integer,dimension(ilg)             :: lel !< level of neutral bouyancy for an undiluted parcel ascending from the base level\f$[1]\f$
  integer,dimension(ilg)             :: lon
  integer,dimension(ilg)             :: maxi
  integer,dimension(ilg)             :: ideep
  !
  !     * selected gathered work fields of above:
  !
  real  , dimension(ilg,ilev,ntrac)  :: xg
  real  , dimension(ilg,ilev)        :: qg
  real  , dimension(ilg,ilev)        :: pg
  real  , dimension(ilg,ilev)        :: zg
  real  , dimension(ilg,ilev)        :: sg
  real  , dimension(ilg,ilev)        :: tg
  real  , dimension(ilg,ilev)        :: qstpg
  real  , dimension(ilg,ilev)        :: tpg
  real  , dimension(ilg,ilev)        :: zfg
  real  , dimension(ilg,ilev)        :: ug
  real  , dimension(ilg,ilev)        :: vg
  real  , dimension(ilg,ilev)        :: dsrg
  real  , dimension(ilg,ilev)        :: pstag
  real  , dimension(ilg,ilev)        :: pfstag
  real  , dimension(ilg)             :: pressgg
  real  , dimension(ilg)             :: capeg
  real  , dimension(ilg)             :: tlg
  integer,dimension(ilg)             :: lclg
  integer,dimension(ilg)             :: lelg
  integer,dimension(ilg)             :: long
  integer,dimension(ilg)             :: maxg
  real  , dimension(ilg,ilev)        :: qhg
  !
  !     * work fields arising from deep convection calculations.
  !
  real  , dimension(ilg,ilev,ntrac)  :: xu
  real  , dimension(ilg,ilev,ntrac)  :: xd
  real  , dimension(ilg,ilev,ntrac)  :: xhat
  real  , dimension(ilg,ilev,ntrac)  :: dxdt
  real  , dimension(ilg,ntrac)       :: sumdx
  real  , dimension(ilg,ilev)        :: mu
  real  , dimension(ilg,ilev)        :: eu
  real  , dimension(ilg,ilev)        :: dqdt
  real  , dimension(ilg,ilev)        :: dsdt
  real  , dimension(ilg,ilev)        :: du
  real  , dimension(ilg,ilev)        :: md
  real  , dimension(ilg,ilev)        :: ed
  real  , dimension(ilg,ilev)        :: alpha
  real  , dimension(ilg,ilev)        :: sd
  real  , dimension(ilg,ilev)        :: qd
  real  , dimension(ilg,ilev)        :: mc
  real  , dimension(ilg,ilev)        :: qhat
  real  , dimension(ilg,ilev)        :: qu
  real  , dimension(ilg,ilev)        :: su
  real  , dimension(ilg,ilev)        :: qs
  real  , dimension(ilg,ilev)        :: shat
  real  , dimension(ilg,ilev)        :: dp  ! layer thickness in mb for gathered 
  real  , dimension(ilg,ilev)        :: dpa ! layer thickness in mb for all
  real  , dimension(ilg,ilev)        :: hmn
  real  , dimension(ilg,ilev)        :: hsat
  real  , dimension(ilg,ilev)        :: ql
  real  , dimension(ilg,ilev)        :: dqldtg
  real  , dimension(ilg,ilev)        :: duo
  real  , dimension(ilg,ilev)        :: mdo
  real  , dimension(ilg,ilev)        :: euo
  real  , dimension(ilg,ilev)        :: edo
  real  , dimension(ilg,ilev)        :: dzo
  real  , dimension(ilg,ilev)        :: cldcv
  real  , dimension(ilg,ilev)        :: dudt
  real  , dimension(ilg,ilev)        :: dvdt
  real  , dimension(ilg)             :: betau
  real  , dimension(ilg)             :: betad
  real  , dimension(ilg)             :: qdb
  real  , dimension(ilg)             :: sdb
  real  , dimension(ilg)             :: dsubcld
  real  , dimension(ilg)             :: mb

  real  , dimension(ilg)             :: mbmax

  real  , dimension(ilg)             :: eps0
  integer,dimension(ilg)             :: jt
  integer,dimension(ilg)             :: j0
  integer,dimension(ilg)             :: jd
  real  , dimension(ntrac)           :: sumdx2

  real  , dimension(ilg,ilev)        :: sdet
  real  , dimension(ilg,ilev)        :: sdhat
  real  , dimension(ilg,ilev)        :: qdet
  real  , dimension(ilg,ilev)        :: qdhat
  real  , dimension(ilg,ilev)        :: qld
  real  , dimension(ilg,ilev)        :: qicd
  real  , dimension(ilg,ilev)        :: sent
  real  , dimension(ilg,ilev)        :: qent
  real  , dimension(ilg)             :: wtail
  real  , dimension(ilg)             :: tincrll
  real  , dimension(ilg)             :: qincrll

  real  , dimension(ilg)             :: mscb
  real  , dimension(ilg,ilev)        :: theta
  real  , dimension(ilg)             :: dtlts  
  real  , dimension(ilg)             :: wfconv  
  real  , dimension(ilg)             :: wthr  
  real  , dimension(ilg)             :: rs  
  real  , dimension(ilg)             :: mscbg  
  real  , dimension(ilg)             :: wtailg    
  real  , dimension(ilg)             :: tincrllg
  real  , dimension(ilg)             :: qincrllg

  real, parameter :: lambw = 3.84
  real, parameter :: wmin = 0.25  
  real, parameter :: rsmin = 0.01  

  !
  ! * work arrays for lightning
  real, dimension(ilg)               :: r
  real, dimension(ilg)               :: rsl
  real, dimension(ilg)               :: patlcl
  real, dimension(ilg)               :: pl ! probability for lightning occurrence
  real, dimension(ilg)               :: est
  real, dimension(ilg,ilev)          :: qse ! saturation mixing ratio everywhere [kg/kg]
  ! Arrays for the lightning parametrization included in gas-phase chemistry
  real, dimension(ilg)      :: cgfgat  !< gathered fraction of total flashes that are cloud-to-ground
  real, dimension(ilg)      :: flshgat !< gathered total flash rate (flashs/cm^2/sec)
  real, dimension(ilg)      :: elnigat !< vertically integrated NOx emission
  real, dimension(ilg,ilev) :: emlngat !< 3-D lightning NOx emission in each model level (molec/cm^2/sec)
  !
  !     * work arrays for shallow convection adjustment.
  !
  real  , dimension(ilg,ilev,ntrac)  :: dxfdt
  real  , dimension(ilg,ilev)        :: dz
  real  , dimension(ilg,ilev)        :: dsfdt
  real  , dimension(ilg,ilev)        :: dqfdt
  real  , dimension(ilg,ilev)        :: mct
  real  , dimension(ilg,ilev)        :: smct
  real  , dimension(ilg)             :: capep
  integer,dimension(ilg)             :: lptmp
  integer,dimension(ilg)             :: ishall
  integer,dimension(ilg)             :: lpbl
  !     * statement function to calculate saturation vapour pressure
  !     * over water.
  real :: esw
  esw(ttt)    = exp(rw1 + rw2/ttt) * ttt ** rw3
  
  c0fac = ap_c0fac

  !-----------------------------------------------------------------------
  c0fac = ap_c0fac
  pwr   = ap_deep_conv_yp_pwr
  !
  !     * initialize necessary arrays.
  !
  iu = 1
  iv = iu + 1
  inh3  = iv + 1
  ihno3 = inh3 + 1
  io3   = ihno3 + 1
  ico2  = io3 + 1
  do l = 1,ilev
    do il = il1,il2
      dsr(il,l) = 1./(1. - qh(il,l))
    end do
  end do ! loop 10
  !
  do l = 1,ilev
    do il = il1,il2
      mct  (il,l) = 0.
      dsfdt(il,l) = 0.
      dqfdt(il,l) = 0.
    end do
  end do ! loop 20
  !
  do n = 1,ntrac
    do l = 1,ilev
      do il = il1,il2
        dxfdt(il,l,n) = 0.
        dxdt (il,l,n) = 0.
      end do
    end do
  end do ! loop 40
  !
  do l = 1,ilev
    do il = il1,il2
      ttpm(il,l) = 0.
      qtpm(il,l) = 0.
      ttpc(il,l) = 0.
      qtpc(il,l) = 0.
    end do
  end do ! loop 45
  !
  if (ifizcon /= 0) then
    do n = 1,ntrac
      do l = 1,ilev
        do il = il1,il2
          xtpc(il,l,n) = 0.
          xtpm(il,l,n) = 0.
        end do
      end do
    end do ! loop 47
  end if
  !
  do il = il1,il2
    pcp    (il) = 0.
    dsubcld(il) = 0.
    sumq   (il) = 0.
    sumdt  (il) = 0.
    sumdq  (il) = 0.
    pcpdh  (il) = pressg(il) * depth
    tcv    (il) = float(ilev)
    cqfxrow(il) = 0.
    chfxrow(il) = 0.
    cdcbrol(il) = 0.0
    bcdrol (il) = 0.0
    tcdrol (il) = 0.0
    wst(il)   = 0.0
    wtail(il) = 0.0
    dtlts(il) =0.0
    mscb(il) = 0.0
    
  end do ! loop 50

  if (lsvchem) then
     wds4row = 0.0
     wdd4row = 0.0
     if (.not. switch_pla) then
        sshprow = 0.0
        sso3row = 0.0
        wdsdrow = 0.0
        wdsarow = 0.0
        wdscrow = 0.0
        wdsbrow = 0.0
        wdsorow = 0.0
        wdssrow = 0.0
        wds6row = 0.0
        sdhprow = 0.0
        sdo3row = 0.0
        wdd6row = 0.0
        wdddrow = 0.0
        wddarow = 0.0
        wddcrow = 0.0
        wddbrow = 0.0
        wddorow = 0.0
        wddsrow = 0.0
     end if
  end if

  if (lsvconv) then
     bcsrol  = 0.0
     cscbrol = 0.0
     dmcurow = 0.0
     dmcdrow = 0.0
     dmcrol  = 0.0
     tcsrol  = 0.0

     smct    = 0.0
     smcrow  = 0.0
  end if

! initialize lightning arrays
  if (switch_lightning) then
     elnirol = 0.
     elcgrol = 0.
     elccrol = 0.
     elitrol = 0.
     olitrol = 0.
     plclrol = pressg * 0.01 
     rrol = 0.
     rsrol = 0.
     emlnrol = 0.
  end if

  ! Initialize gas-phase chemistry arrays
  if (switch_gas_chem) then
    wflxrow(:, 1:2) = 0.0
  endif
  !
  ! * Copy xh into the work array. It is assumed that xh is in units
  ! * of kg-tracer per kg of total (wet) air. In the following, the
  ! * tracer mixing ratios are in units of kg-tracer per kg of dry air.
  !
  do n = 1,ntrac
    do l = 1,ilev
      do il = il1,il2
        x(il,l,n) = xh(il,l,n) * dsr(il,l)
      end do
    end do
  end do ! loop 54
  !
  !     * calculate local pressure (mbs) and height (m) for both interface
  !     * and mid-layer locations.
  !
  do il = il1,il2
    p (il,1) = shj (il,1) * pressg(il) * 0.01
    pf(il,1) = shtj(il,1) * pressg(il) * 0.01
    psta(il,1) = sgj(il,1) * pressg(il) * 0.01
    pfsta(il,1) = shtj(il,1) * pressg(il) * 0.01
  end do ! loop 55
  !
  do l = 2,ilev
    do il = il1,il2
      p (il,l)   = shj (il,l)   * pressg(il) * 0.01
      pf(il,l)   = shtj(il,l) * pressg(il) * 0.01
      psta(il,l) = sgj(il,l) * pressg(il) * 0.01
      pfsta(il,l) = sgbj(il,l-1) * pressg(il) * 0.01
    end do
  end do ! loop 60

  rog = rgas/grav
  do il = il1,il2
    z (il,ilev) = rog * tf(il,ilev+1) * log(0.01 * pressg(il)/p (il,ilev))
    zf(il,ilev) = rog * t (il,ilev) * log(0.01 * pressg(il)/pf(il,ilev))
    dz(il,ilev) = zf(il,ilev)
  end do ! loop 70

  do l = ilevm,1, - 1
    do il = il1,il2
      z (il,l) = z (il,l + 1) + rog * tf(il,l+1) * log(p (il,l + 1)/p (il,l))
      zf(il,l) = zf(il,l + 1) + rog * t (il,l) * log(pf(il,l + 1)/pf(il,l))
      dz(il,l) = zf(il,l) - zf(il,l + 1)
    end do
  end do ! loop 80
  !
  msg = 0
  !
  ! * Store incoming specific humidity field for subsequent calculation
  ! * of precipitation (through change in storage).
  ! * Convert from specific humidity to mixing ratio.
  ! * Define dry static energy (normalized by cp).
  !
  do l = 1,ilev
    do il = il1,il2
      qh0(il,l)    = qh(il,l)
      q(il,l)      = qh(il,l) * dsr(il,l)
      s(il,l)      = t(il,l) + (grav/cpres) * z(il,l)
      dqldt(il,l)  = 0.
      zxql (il,l)  = 0.
      clcvrow(il,l) = 0.
      cvmcrow(il,l) = 0.
      tp(il,l)     = t(il,l)
      qstp(il,l)   = q(il,l)
      theta(il,l) =t(il,l)*(1000./p(il,l))**rgocp 
      
    end do
  end do ! loop 100
  !
  !     * evaluate convective available potential energy (cape).
  !
  call buoyana(z,p,pf,t,q,pressg,ilev,ilevm,ilg,il1,il2, &
               msg,maxi,lcl,lel,lpbl,tl,cape,capep,capex, &
               tp,qstp,hmn,pblt)

!!
!! Evaluate launch level variables
!!
if (trim(scheme_deep_conv) == "AED" ) then
   wftmp_scale=2.0
   std_theta_q_scale=-1.43
else if (trim(scheme_deep_conv) == "ZM" ) then
   wftmp_scale=1.24
   std_theta_q_scale=-0.887
end if 
!!
   do il = il1,il2
    zrho = 100. * p(il,ilev)/(rgas * t(il,ilev))
    drdqv = (1. + q(il,ilev)) ** 2
    rfx = qfxrow(il) * drdqv
    tpot = theta(il,ilev)
    tvpot = tpot*(1.+tvfa*q(il,ilev))
    vptflx = - tfxrow(il) * (1. + tvfa * q(il,ilev)) - tvfa * rfx * tpot
    wftmp = wftmp_scale*max(grav * vptflx * z(il,ilev)/tvpot,zero) ** (1./3.)
    wfconv(il) = max(wftmp, 1.e-01)
    sdtheta =max(std_theta_q_scale*tfxrow(il)/wfconv(il),0.1)
    sdqtot =max( std_theta_q_scale*rfx/wfconv(il),1.e-04) 
    dlambw = 0.
    lambef = min(lambw+dlambw,10.23)
    wtail(il) = sqrt(wmin**2+lambef*wfconv(il)**2) 
    wthr(il) = wtail(il)- (2./pi)*(wfconv(il)**2)/wtail(il) 
    anum = exp(-0.5*(max(wthr(il)/wfconv(il),0.))**2) 
    mscb(il) = zrho*wfconv(il)*anum/sqrt(2.*pi)
    anum=0.76*(wtail(il)/wfconv(il))**2
    tincrll(il)=anum*sdtheta
    qincrll(il)=anum*sdqtot       
   end do ! loop 102
  !
  !     *****************************************************************
  !     * perform deep convective adjustment.
  !     *****************************************************************
  !
  !     * determine whether grid points will undergo some deep convection
  !     * (ideep=1) or not (ideep=0), based on values of cape,lcl,lel
  !     * (require cape>capelmt and T< Tfrez at the LEL as minimum conditions).
  !
  jyes = 0
  jno  = il2 - il1 + 2
  do il = il1,il2
    if (cape(il) > capelmt) then
!!CA: possible change to make deep convection deeper 
!!   if (cape(il) > capelmt .and. t(il,lel(il)) < 258.0) then
      jyes        = jyes + 1
      ideep(jyes) = il
    else
      jno         = jno  - 1
      ideep(jno)  = il
      rscal(il)=0.0
    end if
    !
    if (lsvconv) then
      caperol(il) = cape(il)
      cinhrol(il) = (cape(il) - capep(il))
    end if
  end do ! loop 150
  lengath = jyes



   
  if (switch_lightning) then
    !! ** Lightning calculated with full arrays **
    ! first need pressure thickness (dp) for all model columns (not just gathered, dp)
    do l = 1,ilev
      do k = il1,il2
         dpa(k,l) = 0.01 * pressg(k) * del(k,l)
      end do 
    end do
    
    ! Now I need saturation mixing ratio everywhere (qse), not just gathered (which is qs). 
    ! Set up calculation as in cldprpc.F90, but using non-gathered arrays:
    epslim = 0.001
    do l = 1,ilev
      do k = il1,il2
        etmp = esw(t(k,l))
        estref = p(k,l) * (1. - epslim)/(1. - epslim * eps2)
        if (etmp < estref) then
          est(k) = etmp
        else
          est(k) = estref
        end if
        if (l >= lel(k)) then
          qse(k,l) = eps1 * est(k)/(p(k,l) - est(k))
        else
	  qse(k,l) = q(k,l)
        end if
     end do
    end do
 
    call lightning(capex,lcl,emlngat,elnigat,flshgat,cgfgat,p, &
                    qh,qse,ilev,ilg,il1,il2,dpa,jt,maxg,msg,du,radj, &
                    r,rsl,patlcl,pl,switch_gas_chem,phis,pressg)
    !
    ! instantaneous lightning fields:
     do k=il1,il2
       olitrol(k) = pl(k)       ! lightning occurrence
       elnirol(k) = elnigat(k)  ! 2-D lightning NOx emissions
       elcgrol(k) = cgfgat(k)*flshgat(k)           ! cloud-to-ground flash rate
       elccrol(k) = (1.0 - cgfgat(k))*flshgat(k)   ! cloud-to-cloud flash rate
       elitrol(k) = flshgat(k)  ! total flash rate
       plclrol(k) = patlcl(k)   ! pressure at lifting condensation level
       rrol(k) = r(k)           ! column saturation fraction, r
       rsrol(k) = rsl(k)        ! standardized r
     end do
       !
     do l = msg + 1,ilev
       do k=il1,il2
         emlnrol(k,l) = emlngat(k,l) ! 3D lightning NOx emissions
       end do
     end do
  end if  ! end (switch_lightning) logic


  if (lengath /= 0) then ! * skip to shallow convection if lengath /= 0
    !
    !     * obtain gathered arrays necessary for ensuing calculations.
    !
    do l = 1,ilev
      do k = 1,lengath
        dp   (k,l) = 0.01 * pressg(ideep(k)) * del(ideep(k),l)
        qg   (k,l) = q   (ideep(k),l)
        tg   (k,l) = t   (ideep(k),l)
        pg   (k,l) = p   (ideep(k),l)
        pfg  (k,l) = pf  (ideep(k),l)
        pstag(k,l) = psta(ideep(k),l)
        pfstag(k,l)= pfsta(ideep(k),l)
        zg   (k,l) = z   (ideep(k),l)
        sg   (k,l) = s   (ideep(k),l)
        tpg  (k,l) = tp  (ideep(k),l)
        zfg  (k,l) = zf  (ideep(k),l)
        qstpg(k,l) = qstp(ideep(k),l)
        ug   (k,l) = u   (ideep(k),l)
        vg   (k,l) = v   (ideep(k),l)
        dsrg (k,l) = dsr (ideep(k),l)
        qhg  (k,l) = qh  (ideep(k),l)
      end do
    end do ! loop 155
    !
    do  n = 1,ntrac
      do  l = 1,ilev
        do  k = 1,lengath
          xg(k,l,n) = x(ideep(k),l,n)
        end do
      end do
    end do ! loop 158
    !
    do k = 1,lengath
      pressgg(k) = pressg(ideep(k))
      capeg  (k) = cape  (ideep(k))
      lclg   (k) = lcl   (ideep(k))
      lelg   (k) = lel   (ideep(k))
      long   (k) = lon   (ideep(k))
      maxg   (k) = maxi  (ideep(k))
      tlg    (k) = tl    (ideep(k))
      mb     (k) = cbmf  (ideep(k))
      rs     (k) = rscal  (ideep(k))
      mscbg  (k) = mscb  (ideep(k))
      wtailg (k) = wtail (ideep(k)) 
      tincrllg (k) = tincrll (ideep(k))
      qincrllg (k) = qincrll (ideep(k)) 
     
    end do ! loop 160
    !
    !     * calculate sub-cloud layer pressure "THICKNESS" for use in
    !     * closure and tendency routines.
    !
    do l = msg + 1,ilev
      do k = 1,lengath
        if (l == maxg(k)) then
          dsubcld(k) = dsubcld(k) + dp(k,l)/dsrg(k,l)
        end if
      end do
    end do ! loop 170
    !
    !     * define array of factors (alpha) which defines interfacial
    !     * values, as well as interfacial values for (q,s) used in
    !     * subsequent routines.
    !
    do l = msg + 2,ilev
      do k = 1,lengath
        alpha(k,l) = 1.0
        sdifr = 0.
        qdifr = 0.
        if (sg(k,l) > 0. .or. sg(k,l - 1) > 0. ) &
            sdifr = abs((sg(k,l) - sg(k,l - 1))/max(sg(k,l - 1),sg(k,l)))
        if (qg(k,l) > 0. .or. qg(k,l - 1) > 0. ) &
            qdifr = abs((qg(k,l) - qg(k,l - 1))/max(qg(k,l - 1),qg(k,l)))
        if (sdifr > 1.e-3) then
          shat(k,l) = log(sg(k,l - 1)/sg(k,l)) * sg(k,l - 1) * sg(k,l) &
                      /(sg(k,l - 1) - sg(k,l))
        else
          shat(k,l) = 0.5 * (sg(k,l) + sg(k,l - 1))
        end if
        if (qdifr > 1.e-3) then
          qhat(k,l) = log(qg(k,l - 1)/qg(k,l)) * qg(k,l - 1) * qg(k,l) &
                      /(qg(k,l - 1) - qg(k,l))
        else
          qhat(k,l) = 0.5 * (qg(k,l) + qg(k,l - 1))
        end if
      end do
    end do ! loop 175
    !
    do n = 1,ntrac
      do l = msg + 2,ilev
        do k = 1,lengath
          xhat(k,l,n) = 0.5 * (xg(k,l,n) + xg(k,l - 1,n))
        end do
      end do
    end do ! loop 177
    !
    !     * obtain cloud properties.
    !
    if (trim(scheme_deep_conv) == "AED" ) then
        call cldprpcaed(qg,tg,pg,zg,sg,mu,eu,du,md,ed,sd,qd,mc,qu,su,zfg,qs, &
                       hmn,hsat,alpha,shat,ql, &
                       euo,edo,dzo,duo,mdo,eps0, &
                       maxg,lelg,jt,maxg,j0,jd,wrk, &
                       ilev,ilg,1,lengath,c0fac,msg, &
                       sdet,sdhat,qdet,qdhat,qld,qicd, &
                       sent,qent,wtailg,tincrllg,qincrllg,lclg)
    else if (trim(scheme_deep_conv) == "ZM") then 
        call cldprpc(qg,tg,pg,zg,sg,mu,eu,du,md,ed,sd,qd,mc,qu,su,zfg,qs, &
                 hmn,hsat,alpha,shat,ql, &
                 euo,edo,dzo,duo,mdo,eps0, &
                 maxg,lelg,jt,maxg,j0,jd,wrk, &
                 ilev,ilg,1,lengath,c0fac,msg)
    end if
    !
    !     * determine cloud base mass flux.
    !
    do k = 1,lengath
      qdb(k) = qd(k,maxg(k))
      sdb(k) = sd(k,maxg(k))
      betad(k) = md(k,maxg(k))
      betau(k) = mu(k,maxg(k))
    end do ! loop 180
    !
    !     * convert detrainment from units of "1/M" to "1/MB".
    !
    do l = msg + 1,ilev - 1
      do k = 1,lengath
         du(k,l) = du(k,l) * (zfg(k,l) - zfg(k,l + 1)) * dsrg(k,l)/dp(k,l)
      end do
    end do ! loop 185
    !
    do k = 1,lengath
       du(k,ilev) = du(k,ilev) * zfg(k,ilev) * dsrg(k,ilev)/dp(k,ilev)
    end do ! loop 188
    !
    if (trim(scheme_deep_conv) == "AED" ) then
        call closur10aed(qg,tg,pg,zg,sg,tpg,qs,qu,su,mc,du,mu,md,qd,sd,alpha, &
                  qhat,shat,dp,qstpg,zfg,ql,dsubcld,mb,qdb,sdb,dsrg, &
                  ug,vg,betau,betad,capeg,tlg,lclg,lelg,jt,maxg,j0, &
                  delt,ilev,ilg,1,lengath,msg,capelmt,              &
                  mscbg,rs,sdet,sdhat,qdet,qdhat,qld,qicd)
    else if (trim(scheme_deep_conv) == "ZM") then 
        call closur10(qg,tg,pg,zg,sg,tpg,qs,qu,su,mc,du,mu,md,qd,sd,alpha, &
                  qhat,shat,dp,qstpg,zfg,ql,dsubcld,mb,qdb,sdb,dsrg, &
                  ug,vg,betau,betad,capeg,tlg,lclg,lelg,jt,maxg,j0, &
                  delt,ilev,ilg,1,lengath,msg,capelmt)
    end if 
    !
    !
    !     * limit cloud base mass flux to theoretical upper bound.
    !     * no deep is done for pathological :: case where the lifting
    !     * condensation level is at or above the minimum of hsat.
    !
    do l = msg + 2,ilev
      do k = 1,lengath
        if (mu(k,l) > 0. .and. mb(k) > 0.) then
          mbmax(k) = min( mb(k) , dp(k,l)/(ztmst * mu(k,l) * dsrg(k,l)) )
          mb(k) = mbmax(k)
          if ( trim(scheme_deep_conv) == "AED" ) then
          	rs(k) = rs(k)*(mbmax(k)/mb(k))**pwr
          end if 
        end if
      end do
    end do ! loop 190
    !
    !     * further restrictions on mb.
    !
    do k = 1,lengath
      mb(k) = max( mb(k) , zero)
      if (switch_shallow_convection) then 
        if ((trim(scheme_deep_conv) == "ZM") &
                .and. tg(k,jt(k)) >= 273. .or. lclg(k) <= j0(k)) mb(k) = 0. 
      else
! CA: Possibility to make deep convection deeper
!        if (lclg(k) <= j0(k))  mb(k)=0.
!        if (tg(il,jt(il)) >=258. .or. lclg(k) <= j0(k)) then
        if (lclg(k) <= j0(k))  then
           mb(k)=0.
           rs(k)=0.
        end if
      end if 
      ! eliminate pathological cases where convection is impossible
      if(jt(k) == ilev .or.  maxg(k) == 1) then 
        mb(k)=0.
        rs(k)=0.
      end if 
    end do ! loop 192
    !
      !
      ! Block for now; not passing lightning emissions to chemistry yet
      emisln = 0.0
!      do l = msg + 1, ilev
!        do k = 1, lengath
!          emisln(ideep(k),l) = emlngat(k,l)
!        enddo
!      enddo
    endif   ! end conditional on switch_gas_chem
    !
    do l = msg + 1,ilev
      do k = 1,lengath
        mu(k,l) = mu(k,l) * mb(k)
        md(k,l) = md(k,l) * mb(k)
        mc(k,l) = mc(k,l) * mb(k)
        du(k,l) = du(k,l) * mb(k)
        eu(k,l) = eu(k,l) * mb(k)
        ed(k,l) = ed(k,l) * mb(k)
        dudt(k,l) = 0.
        dvdt(k,l) = 0.
      end do
    end do ! loop 200

    do k = 1,lengath
      betau(k) = betau(k) * mb(k)
      betad(k) = betad(k) * mb(k)
    end do ! loop 300
    !
    !     * fluxes of total water mixing ratio and liquid water static energy
    !     * at cloud base. positive sign for upward fluxes.
    !
    if (trim(scheme_deep_conv) == "ZM") then 
        do k = 1,lengath
          l = maxg(k)
          cqfxrow(ideep(k)) = mb(k) * 100./grav &
                              * (mu(k,l) * (ql(k,l) + qu(k,l)) + md(k,l) * qd(k,l) &
                              - mc(k,l) * qg(k,l - 1))
          chfxrow(ideep(k)) = mb(k) * 100. * cpres/grav &
                              * (mu(k,l) * (su(k,l) - hv * ql(k,l)/cpres) + md(k,l) * sd(k,l) &
                              - mc(k,l) * sg(k,l - 1))
        end do ! loop 305
    end if 
    !
    !     * compute temperature and moisture changes due to convection.
    !
    if (trim(scheme_deep_conv) == "AED" ) then
        call tqtend2aed(dqdt,dsdt,qg,sg,qs,qu,su,mc,du,qhat,shat,dp, &
                 mu,md,sd,qd,ql,dqldtg,dsrg, &
                 dsubcld,mb,jt,maxg, &
                 ztmst,ilev,ilg,1,lengath,msg, & 
                 eu,sdet,qdet,qld,qicd,sdhat,qdhat,sent,qent)
    else if (trim(scheme_deep_conv) == "ZM") then 
        call tqtend2(dqdt,dsdt,qg,sg,qs,qu,su,mc,du,qhat,shat,dp, &
                 mu,md,sd,qd,ql,dqldtg,dsrg, &
                 dsubcld,mb,jt,maxg, &
                 ztmst,ilev,ilg,1,lengath,msg)
    end if 
    !
    !     * determine change in column storage due to deep convection.
    !
    do l = msg + 1,ilev
      do il = 1,lengath
        sumq(il)  = sumq(il) - del(ideep(il),l) * dqdt(il,l) * ztmst &
                    /dsrg(il,l)
      end do
    end do ! loop 310
    !
    !     * obtain final precipitation rate.
    !
    do il = 1,lengath
      pcp(ideep(il))  = pcp(ideep(il)) + pcpdh(ideep(il)) &
                        * max(sumq(il),zero)
    end do ! loop 320
    !
    do l = msg + 1,ilev
      do k = 1,lengath
        atempo = pcp(ideep(k)) * 1000. * 86400./ztmst
        cldcv(k,l) = 0.
        if (atempo > 0. ) then
          cldcv(k,l) = 1.5 * min(max(0.246 + 0.125 * log(atempo),zero),cldcvm)
        end if
      end do
    end do ! loop 330
    !
    do k = 1,lengath
      if (mb(k) > 0. ) then
        cdcbrol(ideep(k)) = 1.0
        bcdrol(ideep(k)) = 100. * pfg(k,lclg(k))
        tcdrol(ideep(k)) = 100. * pfg(k,jt(k))
      end if
    end do ! k
    !
    !     * tracer initializations.
    !
    !       * all chemical species which are not subject to
    !       * other processes than cloud-chemical processes.
    !       * conversion from vmr to kg-s/kg-air.
    !
    aconv = 32.06/28.84
    do l = 1,ilev
      do k = 1,lengath
        xga(k,l,iu) = ug(k,l)
        xga(k,l,iv) = vg(k,l)
        xga(k,l,inh3) = aconv * (nh3row(ideep(k),l) + nh4row(ideep(k),l))
        xga(k,l,ihno3) = aconv * hno3row(ideep(k),l)
        xga(k,l,io3) = aconv * o3row(ideep(k),l)
        xga(k,l,ico2) = aconv * co2row(ideep(k),l)
      end do
    end do ! loop 350
    !
    !       * determine updraft and downdraft properties for components
    !       * of sulphur cycle.
    !
    do n = 1,ntrac
      do k = 1,lengath
        sumdx(k,n) = 0.
      end do
    end do ! loop 360
    call contra9 (xg,xu,xd,dxdt,dudt,dvdt,xga,sumdx,cldcv,wrk, &
                  ideep,duo,euo,edo,mu,md,mdo,ql,qg,tg,pg,pfg,dzo, &
                  dp,pressgg,mb,eps0,maxg,jt,maxg,jd, &
                  xsrc,xsnk,phdrow,dsrg,ntrac, &
                  ntra_cnv,iu,iv,inh3,ihno3,io3,ico2, &
                  c0fac,rog,ilg,ilev,1,lengath, &
                  msg,ztmst,neqp,lsvchem,switch_pla,lstag,pstag,pfstag, &
                  switch_gas_chem)
    !
    !     * compute momentum changes due to convection, if desired (i.e
    !     * if logical :: switch set).
    !
    if (momentm) then
      call moment2(dudt,dvdt,du,alpha,dp,ed,eu,mc,md,mu, &
                   pg,qd,qu,qhat,sd,su,shat,tg,ug,vg,zg,zfg, &
                   dsrg,dsubcld,maxg,jd,jt, &
                   msg,ztmst,ilev,1,lengath,ilg,jlat)
    end if
    do l = msg + 1,ilev
      do k = 1,lengath
        u(ideep(k),l) = u(ideep(k),l) + ztmst * dudt(k,l)
        v(ideep(k),l) = v(ideep(k),l) + ztmst * dvdt(k,l)
        utg(ideep(k),l) = utg(ideep(k),l) + dudt(k,l)
        vtg(ideep(k),l) = vtg(ideep(k),l) + dvdt(k,l)
        clcvrow(ideep(k),l) = cldcv (k,l)
        cvmcrow(ideep(k),l) = ap_deep_conv_scale_cvmc * mc    (k,l) * 100./grav
        zxql   (ideep(k),l) = ql    (k,l)
        dqldt  (ideep(k),l) = dqldtg(k,l)
      end do
    end do ! loop 450
    !
    do k = 1,lengath
      tcv (ideep(k)) = float(jt(k))
      cbmf(ideep(k)) = mb(k)
      rscal(ideep(k)) = rs(k)
      mscb(ideep(k)) = mscbg(k)      

    end do ! loop 470
    !
    !     * set specific humidity and temperature tendencies.
    !
    do l = msg + 1,ilev
      do k = 1,lengath
        mct  (ideep(k),l) = 100. * mu(k,l)
        dsfdt(ideep(k),l) = dsfdt(ideep(k),l) + dsdt(k,l)
        dqfdt(ideep(k),l) = dqfdt(ideep(k),l) + dqdt(k,l)
        qtpc(ideep(k),l) = dqdt(k,l)
        ttpc(ideep(k),l) = dsdt(k,l)
      end do
    end do ! loop 480
    !
    if (lsvconv) then
      !
      !       *** diagnostics.
      !
      do l = msg + 1,ilev
        do k = 1,lengath
          dmcurow(ideep(k),l) = mu(k,l) * 100./grav
          dmcdrow(ideep(k),l) = md(k,l) * 100./grav
        end do
      end do ! loop 481
    end if

    ! instant sample of dmc
    do l = msg + 1,ilev
      do k = 1,lengath
        dmcrol (ideep(k),l) = mc(k,l) * 100./grav
      end do ! k
    end do ! l
    !
    !     * set tracers tendencies.
    !
    do n = 1,ntrac
      if (modl_tracers(n)%phs > 0) then
        do l = msg + 1,ilev
          do k = 1,lengath
            dxfdt(ideep(k),l,n) = dxfdt(ideep(k),l,n) + dxdt(k,l,n)
            if (ifizcon /= 0) then
              xtpc(ideep(k),l,n) = dxdt(k,l,n)
            end if
          end do
        end do ! loop 483
      end if
    end do ! loop 485
    !
    !     * diagnose residual source/sink terms.
    !
    do n = 1,ntrac
      if (modl_tracers(n)%phs > 0) then
        do k = 1,lengath
          sumdx(k,n) = 0.
        end do ! loop 486
        !
        do l = msg + 1,ilev
          do k = 1,lengath
            sumdx(k,n) = sumdx(k,n) + dxdt(k,l,n) * del(ideep(k),l) &
                         * pressg(ideep(k))/grav/dsrg(k,l)
          end do
        end do ! loop 487
      end if
    end do ! loop 488
    !
    xsrc1(1:lengath,:) = 0.
    xsrc2(1:lengath,:) = 0.
    if (.not. switch_pla) then
      xsrc1(1:lengath,iso4) = xsrc(1:lengath,iso4) &
                              + xsrc(1:lengath,ihpo)
      xsrc2(1:lengath,iso4) = - xsrc(1:lengath,ihpo)
      xsrc1(1:lengath,iso2) = - xsrc1(1:lengath,iso4)
      xsrc2(1:lengath,iso2) = - xsrc2(1:lengath,iso4)
    end if
    call budcor(xsrc1,xsrc2,xsnk,sumdx,1,lengath,ilg,ntrac)
    xsrc1(1:lengath,:) = max(xsrc1(1:lengath,:),0.)
    xsrc2(1:lengath,:) = max(xsrc2(1:lengath,:),0.)
    xsnk (1:lengath,:) = max(xsnk (1:lengath,:),0.)
    !
    if (lsvchem) then
      do k = 1,lengath
        il = ideep(k)
        wdd4row(il) = xsnk (k,iso2)
        if (.not. switch_pla) then
          sdo3row(il) = xsrc1(k,iso4)
          sdhprow(il) = xsrc2(k,iso4)
          wdd6row(il) = xsnk (k,iso4)
          wddarow(il) = xsnk (k,idua) 
          wddcrow(il) = xsnk (k,iduc)
          wdddrow(il) = wddarow(il) + wddcrow(il)
          wddbrow(il) = xsnk (k,ibco) + xsnk (k,ibcy)
          wddorow(il) = xsnk (k,ioco) + xsnk (k,iocy)
          wddsrow(il) = xsnk (k,issa) + xsnk (k,issc)
        end if
      end do
    end if
    !
    if (.not. switch_pla) then
      do k = 1,lengath
        il = ideep(k)
        depbrol(il) = depbrol(il) + xsnk(k,ibco) + xsnk(k,ibcy)
      end do
    end if
  !
  
  if (switch_gas_chem) then
    ! Wet deposition of nitrogen compounds by deep convection in units of
    ! moles/m^2/sec. Assuming gas-phase species in volume mixing ratio.
    do k = 1, lengath
      il = ideep(k)
      wflxrow(il,1) = wflxrow(il,1) + xsnk(k,irnpos(5)) / mma_kg
      wflxrow(il,2) = wflxrow(il,2) + xsnk(k,irnpos(2)) / mma_kg
    enddo
  endif
  !
  !     * set cloud-base mass flux to zero when not gathered.
  !
  do k = lengath + 1,il2
    cbmf(ideep(k)) = 0.
  end do ! loop 501
  !
  !     * obtain initial parcel and cloud base mass flux.
  !     * define gathered points upon which shallow will act.
  !
  call evalsc3(t, q, z, p, dz, mb, qfxrow, tfxrow, maxi, lpbl,    &
               ishall, ilg, ilgg, il1, il2, ilev, msg, wst, mscb, & 
               scheme_deep_conv, switch_shallow_convection)
  !
  !     * initialize fields in case no shallow points around chained
  !     * latitude circle.
  !
  do il = il1,il2
    pcps(il) = 0.
  end do ! loop 505
  !
  if (ilgg > 0) then
    !
    !       *****************************************************************
    !       * perform shallow convective adjustment.
    !       *****************************************************************
    !
    !       *** additional tracers.
    !
    do l = 1,ilev
      do il = il1,il2
        xga(il,l,iu) = 0.
        xga(il,l,iv) = 0.
        !
        !           *** conversion from vmr to kg-s/kg-air.
        !
        aconv = 32.06/28.84
        xga(il,l,inh3) = aconv * (nh3row(il,l) + nh4row(il,l))
        xga(il,l,ihno3) = aconv * hno3row(il,l)
        xga(il,l,io3) = aconv * o3row(il,l)
        xga(il,l,ico2) = aconv * co2row(il,l)
      end do
    end do ! loop 510
    !
    !
    ntrac_phs = count(modl_tracers%phs > 0)
    call transc10 (t, q, x, xga, p, pf, z, zf, dsdt, dqdt, dxdt, mct,         &
                   ishall, maxi, mb, pressg, pcps, ztmst, ilev, ilevm, ilg,   &
                   ilgg, il1, il2, msg, msgg, ntrac, neqp, ntra_cnv,          &
                   inh3, ihno3, io3, ico2, switch_pla, phsrow, cscbrol,       &
                   bcsrol, tcsrol, cvmcrow, smct, cqfxrow, chfxrow, sclf,     &
                   tincrll,qincrll,wtail,                                     &
                   xsrc, xsnk, scdn, slwc, lsvconv, lsvchem, switch_gas_chem, &
                   ntrac_phs, no_shallow_conv, scheme_deep_conv)
                   !
    if (.not. no_shallow_conv) then
      !
      ! * Calculate correction factor for shallow tendencies in order to avoid
      ! * negative values, in the event that the total tendencies (deep+shallow)
      ! * are excessive.
      !
      afs = 1. - 1.e-7
      do il = 1,ilg
        acor (il) = 1.
      end do ! loop 520
      do n = 1,ntrac
        do il = 1,ilg
          acorx(il,n) = 1.
        end do
      end do ! loop 522
      do l = msg + 1,ilev
        do il = 1,ilgg
          dsdtmin = - (afs * (t(ishall(il),l) &
                    + dsfdt(ishall(il),l) * ztmst))/ztmst
          if (dsdt(il,l) < dsdtmin) then
            acort = - (afs * (t(ishall(il),l) &
                    + dsfdt(ishall(il),l) * ztmst))/(dsdt(il,l) * ztmst)
            acor(il) = max(min(acor(il),acort),zero)
          end if
          dqdtmin = - (afs * (q(ishall(il),l) &
                    + dqfdt(ishall(il),l) * ztmst))/ztmst
          if (dqdt(il,l) < dqdtmin) then
            acort = - (afs * (q(ishall(il),l) &
                    + dqfdt(ishall(il),l) * ztmst))/(dqdt(il,l) * ztmst)
            acor(il) = max(min(acor(il),acort),zero)
          end if
        end do
      end do ! loop 525
      do n = 1,ntrac
        if (modl_tracers(n)%phs > 0) then
          do l = msg + 1,ilev
            do il = 1,ilgg
              dxdtmin = - (afs * (x(ishall(il),l,n) &
                        + dxfdt(ishall(il),l,n) * ztmst))/ztmst
              if (dxdt(il,l,n) < dxdtmin .and. dxdt(il,l,n) /= 0.0) then
                acort = - (afs * (x(ishall(il),l,n) &
                        + dxfdt(ishall(il),l,n) * ztmst)) &
                        /(dxdt(il,l,n) * ztmst)
                acorx(il,n) = max(min(acorx(il,n),acort),zero)
              end if
            end do
          end do ! loop 526
        end if
      end do ! loop 527
      !
      !       * update specific humidity and temperature tendencies.
      !
      do l = msg + 1,ilev
        do il = 1,ilgg
          dsfdt(ishall(il),l) = dsfdt(ishall(il),l) + dsdt(il,l) * acor(il)
          dqfdt(ishall(il),l) = dqfdt(ishall(il),l) + dqdt(il,l) * acor(il)
        end do
      end do ! loop 530
      !
      do il = 1,ilgg
        pcps(ishall(il)) = pcps(ishall(il)) * acor(il)
      end do ! loop 533
      !
      if (lsvconv) then
        !
        !         *** diagnostics.
        !
        do l = msg + 1,ilev
          do il = 1,ilgg
            smcrow (ishall(il),l) = smct(ishall(il),l) * acor(il)
          end do
        end do ! loop 535
        !
      end if
      !
      !       * update tracers tendencies.
      !
      do n = 1,ntrac
        if (modl_tracers(n)%phs > 0) then
          do l = msg + 1,ilev
            do il = 1,ilgg
              dxfdt(ishall(il),l,n) = dxfdt(ishall(il),l,n) &
                                      + dxdt(il,l,n) * acorx(il,n)
            end do
          end do ! loop 538
        end if
      end do ! loop 540
      !
      sumdx(1:ilgg,:) = 0.
      do n = 1,ntrac
        do l = msg + 1,ilev
          do k = 1,ilgg
            sumdx(k,n) = sumdx(k,n) + dxdt(k,l,n) * acorx(k,n) &
                         * del(ishall(k),l) * pressg(ishall(k))/grav &
                         /dsr(ishall(k),l)
          end do
        end do
      end do ! loop 546
      !
      xsrc1(1:ilgg,:) = 0.
      xsrc2(1:ilgg,:) = 0.
      if (.not. switch_pla) then
        xsrc1(1:ilgg,iso4) = (xsrc(1:ilgg,iso4) &
                             + xsrc(1:ilgg,ihpo)) * acorx(1:ilgg,iso4)
        xsrc2(1:ilgg,iso4) = - xsrc(1:ilgg,ihpo) * acorx(1:ilgg,iso4)
        xsrc1(1:ilgg,iso2) = - xsrc1(1:ilgg,iso4) * acorx(1:ilgg,iso2)
        xsrc2(1:ilgg,iso2) = - xsrc2(1:ilgg,iso4) * acorx(1:ilgg,iso2)
      end if
      call budcor(xsrc1,xsrc2,xsnk,sumdx,1,ilgg,ilg,ntrac)
      xsrc1(1:ilgg,:) = max(xsrc1(1:ilgg,:),0.)
      xsrc2(1:ilgg,:) = max(xsrc2(1:ilgg,:),0.)
      xsnk (1:ilgg,:) = max(xsnk (1:ilgg,:),0.)
      !
      if (lsvchem) then
        do k = 1,ilgg
          il = ishall(k)
          wds4row(il) = xsnk (k,iso2)
          if (.not. switch_pla) then
            sso3row(il) = xsrc1(k,iso4)
            sshprow(il) = xsrc2(k,iso4)
            wds6row(il) = xsnk (k,iso4)
            wdsarow(il) = xsnk (k,idua)
            wdscrow(il) = xsnk (k,iduc)
            wdsdrow(il) = wdsarow(il) + wdscrow(il)
            wdsbrow(il) = xsnk (k,ibco) + xsnk (k,ibcy)
            wdsorow(il) = xsnk (k,ioco) + xsnk (k,iocy)
            wdssrow(il) = xsnk (k,issa) + xsnk (k,issc)
          end if
        end do
      end if
      !
      if (.not. switch_pla) then
        do k = 1,ilgg
          il = ishall(k)
          depbrol(il) = depbrol(il) + xsnk(k,ibco) + xsnk(k,ibcy)
        end do
      end if
      !
      if (switch_gas_chem) then
        ! Wet deposition of nitrogen compounds by shallow convection.
        do k = 1, ilgg
          il = ishall(k)
          wflxrow(il,1) = wflxrow(il,1) + xsnk(k,irnpos(5)) / mma_kg
          wflxrow(il,2) = wflxrow(il,2) + xsnk(k,irnpos(2)) / mma_kg
        end do
      end if
      !
      !       * update tendencies if in "FIZ" mode.
      !
      do l = msg + 1,ilev
        do il = 1,ilgg
          ttpm(ishall(il),l) = dsdt(il,l) * acor(il)
          qtpm(ishall(il),l) = dqdt(il,l) * acor(il)
        end do
      end do ! loop 547
      !
      if (ifizcon /= 0) then
        do n = 1,ntrac
          if (modl_tracers(n)%phs > 0) then
            do l = msg + 1,ilev
              do il = 1,ilgg
                xtpm(ishall(il),l,n) = dxdt(il,l,n) * acorx(il,n)
              end do
            end do ! loop 548
          end if
        end do ! loop 549
      end if
    end if
  
  end if  ! [CW] end of (lengath /= 0) logic?
  !
  !    * convert back to specific humidity from mixing ratio.
  !    * take into account any moisture added to ensure positiveness
  !    * of specific humidity at start of routine.
  !
  do l = msg + 1,ilev
    do il = il1,il2
      t (il,l) = t(il,l) + ztmst * dsfdt(il,l)
      if (dqfdt(il,l) /= 0.) then
        q (il,l) = q(il,l) + ztmst * dqfdt(il,l)
        qh(il,l) = q(il,l)/dsr(il,l)
      end if
    end do
  end do ! loop 550
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do l = msg + 1,ilev
        do il = il1,il2
          x (il,l,n)   = x(il,l,n) + ztmst * dxfdt(il,l,n)
          xh(il,l,n) = x(il,l,n)/dsr(il,l)
        end do
      end do ! loop 560
    end if
  end do ! loop 565
  !
  !     * calculate conservation of quantities.
  !
  if (balcheck) then
    do l = msg + 1,ilev
      do il = il1,il2
        rl (il)   = 2.501e6
        sumdq(il) = sumdq(il) + ztmst * (rl(il)/cpres) * del(il,l) * &
                    dqfdt(il,l)/dsr(il,l)
        sumdt(il) = sumdt(il) + ztmst * del(il,l) * dsfdt(il,l) &
                    /dsr(il,l)
      end do
    end do ! loop 800
    !
    do il = il1,il2
      wrk(il) = sumdt(il) + sumdq(il)
    end do ! loop 900

    call prntrow(wrk,'  WRK','INSIDE CONV9',1,1, &
                 ilg,il1,il2,jlat)
    call prntrow(sumdt,'SUMDT','INSIDE CONV9',1,1, &
                 ilg,il1,il2,jlat)
    call prntrow(sumdq,'SUMDQ','INSIDE CONV9',1,1, &
                 ilg,il1,il2,jlat)
    !
    !         * initialize tracer conservation fields.
    !
    do n = 1,ntrac
      sumdx2(n) = 0.
      do il = il1,il2
        sumdx(il,n) = 0.
      end do ! loop 920
    end do ! loop 922
    !
    !         * determine accuracy of conservation.
    !
    do n = 1,ntrac
      do l = 1,ilev
        do il = il1,il2
          sumdx(il,n) = sumdx(il,n) + ztmst * del(il,l) * dxfdt(il,l,n) &
                        /dsr(il,l)
        end do
      end do
    end do ! loop 925
    !
    do n = 1,ntrac
      do il = il1,il2
        sumdx2(n) = sumdx2(n) + sumdx(il,n) ** 2
      end do ! loop 950
      print * , '0N,SUMDX2 = ',n,sumdx2(n)
    end do ! loop 960

  end if
  return
end subroutine conv17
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
!! Changes made before git 2018 and git version control can be found \ref conv17_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="conv17_change_log">Changelog for conv17</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                  <th>User</th>                      	       <th><b>Comments</b></th>		 					   </tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 27/2017 </td>          <td>M. Lazare</td>                 	       <td> Nups removed.							   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 24/2013</td>          <td>K.von Salzen <br> M. Lazare</td>              	<td>New routine for gcm18:			  				   </br>
!!                    		   							    - gcrow removed (only was in call to transc9).				   </br>
!!                    		   							    - Calls to new routines transc10 and contra9.				   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 24/2013</td>          <td>K.von Salzen <br> M. Lazare <br> M. Namazi</td><td><ul><li>pla option added, resulting in new called subroutines transc9,contra8,scprp7.	   </li>
!!                    		   							        <li>budcor/sources/sinks now calculated for all tracers for both bulk and pla aerosols,	   </br>
!!											            regardless of "ISVCHEM" setting. 							   </br>
!!									 	       	      	    This results in new called subroutine transc9, tdcal6 and	contra8.   		   </li>
!!                    		   							 	<li> bc deposition calculated and passed out as depbrol.	   		           </ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 30/2012</td>          <td>M. Lazare</td>              		<td> Previous version conv15 for gcm16:						   </br>
!!                                 				    			- Calls new contra7 and closur10.					   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2010</td>          <td>M. Lazare <br> K.von Salzen</td>              <td>Previous version conv14 for gcm15i:			  			   </br>
!!                    		   						   <ul><li>Calls new contra6, xtend8.				   		   	   </li><br>
!!                    		   						       <li>Revised diagnostic fields.				   		   	   </li>
!!										       <li>Physics work array "CO2ROW" in						   </br>
!!                                   							    ppv now passed in instead of						   </br>
!!                                   							    constant co2_ppm (more general						   </br>
!!                                   							    for carbon cycle applications).						   </li><br>
!!										       <li>Explict source/sink calculation for each tracer (xsrc/xsnk).  		   </ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2009</td>          <td>M. Lazare</td>              		       <td>Previous version conv13 for gcm15h:			  			   </br>
!!                    		   					 	   <ul><li>Bugfix to use gathered pressg for shallow convection.	   		   </li><br>
!!										       <li>Set cloud base mass flux (cbmf) to						   </br>
!!                                   							   zero outside deep in case there						   </br>
!!                                   							   are latitudes without positive cape.					   	   </br>
!!                                   							   for carbon cycle applications).						   </li>
!!										       <li>Initialize chfx and cqfx at start before deep in case there are 		   </br>
!!											   latitudes without positive cape.						   </li>
!!                								       <li>Tuning of c0fac.								   </li>
!!							  			       <li>Calls to revised new routines:						   </br>
!!											   cldprpc, contra5 and transc7/scprp5.   					   </li></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2009</td>          <td>M. Lazare <br> K.von Salzen</td>	       <td>Previous version conv12 for gcm15g:			  			   </br>
!!                    		   					 	   <ul><li>Add calculations for diagnostic	   		   			   </br>
!!										       	   fields: wds4,wds6,wdd4.						   	   </li>
!!										       <li>Pass in "ADELT" from physics as ztmst and use directly, rather than 		   </br>
!!											   passing in delt and forming ztmst=2.*delt inside.				   </li>
!!                								       <li>Calls new tdcal4,closur9,contra4.						   </li></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 26/2006</td>          <td>M. Lazare <br> K.von Salzen</td>	       <td>Previous version conv11 for gcm15f:			  			   <br>
!!                    		   					 	   <ul><li>Calculate new diagnostic fields dmcrow and smcrow under control		   </br>
!!										       	   of "ISVCONV". 								   <br>
!!											   This includes adding an internal work array "SMCT" for		   	   </br>
!!											   an internal work array "SMCT" for interfacing with transc5 to calculate	   </br>
!!											   the shallow part.							   	   </li></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>July 30/2006</td>          <td>M. Lazare</td>	   			   <td><ul><li>c0fac now defined in data statement and passed to cldprpb and contra3, 	   </br>
!!							                                       to ensure consistent useage.</li></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 27/2006</td>           <td>M. Lazare</td>              	       <td><ul><li>"ZERO","CLDCVM" data constants added and used in calls to intrinsics.	   </li><br>
!!										       <li>Now uses internal work arrays instead of passed workspace.			   </br>
!!										       <li>Calls to other subroutines no longer use the internal workspace		   </br>
!!											   va(iva); rather the called routines also use internal workspace. 		   <br>
!!											   This results in new routines: transc5, moment2, evalsc3, tqtend2, contra3,
!! 											   closur8, cldprpb, buoyana. 							   </li>
!!                								       <li>Unused common block epsice removed.						   </li></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 04/2006</td>           <td>M. Lazare <br> K.von Salzen</td>     	       <td>Previous version conv10 for gcm15e:			  			   <br>
!!										   <ul><li>Calls new buoyan9,transc4,cldprpa.						   <br>
!! 										       	   This requires passing in eps2.	   				   	   </li><br>
!!										       <li>Calculation of saturation vapour pressure modified to work over		   </br>
!!										           complete vertical domain, by specifying limit as es->p.			   </br>
!!											   This eliminates the need for "MSGPHYS" and "MTOP",	 			   <br>
!!											   which are removed in the call, and we SET MSG=0 SO THAT WE DON'T HAVE TO	   </br>
!!											   modify all the subsequent routines.						   </li><br>
!!										       <li>Store mass flux in new prognostic array "CVMC", to be used		   	   </br>
!!											   subsequently in providing convective contribution to cloud variance.		   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 04/2006</td>          <td>M. Lazare <br> K.von Salzen</td>       	     <td> Previous version conv9 for gcm15d.						   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>

