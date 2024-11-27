!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Norman McFarlane, John Scinocca, Carsten Abraham
!

subroutine transc10 (t, q, x, xa, p, pf, z, zf, dtdt, dqdt, dxdt, mct,        &
                     ishall, lalma, mb, pressg, pcp, dt, ilev, ilevm, ilg,    &
                     ilgg, il1, il2, msg, msgg, ntrac, itrac, neqp, ntra_cnv, &
                     inh3, ihno3, io3, ico2, switch_pla, phsrow, cscbrol,     &
                     bcsrow, tcsrow, cvmc, smct, cqfxrow, chfxrow, sclf,      &
                     tincr,qincr,vvcb,                                        &
                     xsrc, xsnk, scdn, slwc, lsvconv, lsvchem, switch_gas_chem, & 
                     scheme_deep_conv)
  !
  !     * performs transient shallow convection adjustment based on
  !     * mass-flux algorithm (von salzen and mcfarlane, jas, 2001).
  !
  !     ************************ index of variables **********************
  !     *  i     => input arrays.
  !     *  o     => output arrays.
  !     *  w     => work arrays.
  !     * ic     => input data constants.
  !     *  c     => data constants pertaining to subroutine itself.
  !
  ! ic  * a        for calculation of saturation vapour pressure
  !                (=21.656).
  !  w  * acor     correction factor for cloud base mass flux, used in
  !                emergency feature in tdcal.
  !  w  * acorx    correction factor for cloud base mass flux, used in
  !                emergency feature in tdcal (for tracers).
  !  w  * alpha    gathered parameter for cloud-top entrainment
  !                (dimensionless,for cloud vertical coordinates).
  !  w  * amhval   work array to store row of "AMH" required for  phs
  !                diagnostic field calculation.
  !  w  * auto     gathered autoconversion rate in kg/kg/s.
  ! ic  * b        for calculation of saturation vapour pressure
  !                (=5418.).
  !  w  * buoy     gathered buoyancy in m/sec^2.
  !  w  * cond     gathered condensation rate in kg/kg/s.
  ! ic  * cpres    heat capacity at constant pressure for dry air
  !                (=rgas/rgocp).
  !  o  * chfxrow  flux of liquid water static energy (positive upward)
  !     *          at cloud base.
  !  o  * cqfxrow  flux of total water mixing ratio (positive upward)
  !     *          at cloud base.
  !  w  * dadzf    gathered vertical derivative of alpha at grid cell
  !                interfaces in 1/m.
  !  w  * dc       gathered, averaged, and normalized detrainment rate
  !                in 1/sec.
  !  w  * dg       gathered vertical grid size from ddg/dz=pe
  !                (dimensionless).
  !  w  * dp       gathered vertical grid size in pascal.
  !  o  * dqdt     gathered tendency for total water mixing ratio
  !                in kg/kg/sec at mid-layer.
  !  w  * dsr      ratio of wet and dry air densities.
  ! ic  * dt       total model time step in sec (dt=2*delt).
  !  o  * dtdt     gathered tendency for temperature in k/sec at
  !                mid-layer.
  !  o  * dxdt     gathered tendency for tracer mixing ratios in
  !                kg/kg/sec at mid-layer.
  !  w  * dz       gathered vertical grid size in metres
  !                (for cloud vertical coordinates).
  !  w  * dzo      gathered vertical grid size in metres.
  !  w  * ec       gathered, averaged, and normalized entrainment rate
  !                in 1/sec.
  ! ic  * eps1     eps1=rgas/rgasv (=0.622).
  !  w  * fcb      gathered weight factor used to estimate base of
  !                cloud layer (dimensionless).
  !  w  * fct      gathered weight factor used to estimate top of
  !                cloud layer (dimensionless).
  ! ic  * grav     acceleration due to gravity (=9.80616).
  !  w  * hct      gathered, moist static energy in cloud core in m^2/sec^2
  !                (for both cloud and environment vertical coordinates).
  !  w  * hmn      moist static energy in cloud environment at mid-layer
  !                in m^2/sec^2.
  !  w  * hmnc     gathered horizontally averaged moist static energy
  !                in cloud in m^2/sec^2 (for cloud vertical coordinates).
  !  w  * hmnf     gathered moist static energy at grid cell-interfaces
  !                in m^2/sec^2 (for cloud vertical coordinates).
  !  w  * hmng     gathered moist static energy at mid-layers in m^2/sec^2
  !                at initial time.
  !  w  * hmnmg    gathered moist static energy in parcel launching layer
  !                in m^2/sec^2.
  ! ic  * lsvchem  switch to save diagnostic chemistry fields.
  ! ic  * lsvconv  switch to save diagnostics shallow convection fields.
  ! ic  * ilev     number of model levels, excluding moon layer.
  ! ic  * ilevm    ilevm=ilev-1.
  ! ic  * ilg      ilg=lon+2 => size of horizontal grid slice.
  ! ic  * ilgg     size of gathered grid slice.
  ! ic  * il1      start longitude index for latitude circle.
  ! ic  * il2      end longitude index for latitude circle.
  !  i  * ishall   index for gathered grid cells which are subject to
  !                convection.
  !  w  * iskip    iskip=1 for cases in which convection is not allowed
  !                to occur.
  ! ic  * itrac    tracer switch.
  !  i  * lalma    maximum vertical index of parcel launching layer
  !                (at mid-layer).
  !  w  * lcl      gathered index of lifting condensation level.
  ! ic  * lev      total number of model levels.
  !  w  * lmag     gathered value of lalma.
  !  w  * lnb      gathered index of level of neutral buoyancy.
  !  w  * ltm      work array used in index calculations.
  !  i  * mb       cloud base mass flux in kg/m^2/s.
  !  w  * mbg      gathered cloud base mass flux in kg/m^2/s.
  !  w  * mc       gathered normalized vertical mass flux (dimensionless,
  !                for both cloud and environment vertical coordinates).
  !  i  * mct      normalized vertical mass flux for deep(dimensionless),
  !                used to limit cloud-base mass flux for shallow to
  !                theoretical maximum.
  ! ic  * msg      number of omitted levels at the top of model.
  !  o  * msgg     defines the upper boundary of the domain.
  ! ic  * ntrac    number of tracers.
  !  i  * p        ambient mid-layer pressure in hectopascal.
  !  o  * pcp      precipitation in g/m**2.
  !  w  * pe       gathered entrainment parameter for lateral entrainment
  !                in 1/m (for cloud vertical coordinates).
  !  i  * pf       ambient grid cell-interface pressure in hectopascal.
  !  w  * pfo      gathered grid cell-interface pressure in hectopascal.
  !  w  * pfg      gathered grid cell-interface pressure in hectopascal
  !                (for cloud vertical coordinates).
  !  w  * pg       gathered ambient pressure at mid-layers in hectopascal.
  !  i  * pressg   surface pressure in pascal.
  !  i  * q        total water mixing ratio in cloud environment
  !                at mid-layer.
  !  w  * qc       gathered horizontally averaged total water mixing
  !                ratio in cloud in kg/kg (for cloud vertical
  !                coordinates).
  !  w  * qct      gathered, total water mixing ratio in cloud core
  !                in kg/kg (for both cloud and environment vertical coordinates).
  !  w  * qf       gathered total water mixing ratio at grid-cell
  !                interfaces in kg/kg (for cloud vertical coordinates).
  !  w  * qfo      gathered total water mixing ratio at grid-cell
  !                interface in kg/kg at initial time.
  !  w  * qg       gathered total water mixing ratio at mid-layers
  !                in kg/kg at initial time.
  !  w  * qlct     gathered cloud water mixing ratio in cloud core
  !                in kg/kg (for both cloud and environment vertical coordinates).
  !  w  * qlwc     in-cloud cloud water mixing ratio in kg/kg.
  !  w  * qmg      gathered total water mixing ratio in parcel launching
  !                layer in kg/kg.
  !  w  * qstc     gathered horizontall averaged water vapour mixing ratio
  !                in cloud in kg/kg.
  !  ic * rgas     total (wet) air gas constant.
  !  ic * rgasv    gas constant of water vapour (=461.50).
  !  ic * rgocp    rgocp=rgas/cpres (=2./7.).
  !  w  * rhoa     atmospheric air density in kg/m3.
  !  ic * hv      latent heat of vapourization (=2.501e+06).
  !  w  * ru       gathered scavenging rate for tracers in kg/kg/s.
  !  w  * rua      gathered scavenging rate for additional tracers in kg/kg/s.
  !  w  * sc       gathered in-cloud sources/sinks of tracers in kg/kg/s.
  !  o  * scdn     cloud droplet number concentration in 1/m3.
  !  o  * sclf     cloud fraction (0..1.)
  !  o  * slwc     grid-cell mean cloud water content in kg/kg.
  !  i  * t        temperature at mid-layer in k.
  !  w  * tauc     gathered cloud lifetime.
  !  w  * tc       gathered horizontally averaged temperature in cloud
  !                in k.
  !  w  * tdry     gathered theoretical temperature in cloud below
  !                saturation in k.
  !  w  * tfe      gathered temperature at grid cell-interfaces in k
  !                (for cloud vertical coordinates).
  !  w  * tg       gathered ambient temperature at mid-layers in k.
  !  w  * tstar    gathered time at which the cloud top reaches the
  !                actual level in sec.
  !  c  * tvfa     constant used in approximation of virtual
  !                temperature (=0.608).
  !  w  * wc       gathered horizontally averaged vertical velocity in
  !                cloud in m/sec (for cloud vertical coordinates).
  !  w  * wrkx     work array for tracers.
  !  w  * wrk1     work array.
  !  w  * wrk2     work array.
  !  w  * wrk3     work array.
  !  w  * wrk4     work array.
  !  i  * x        tracer mixing ratios at mid-layer.
  !  i  * xa       mixing ratios of additional tracers at mid-layer.
  !  w  * xc       gathered horizontally averaged tracer mixing ratios
  !                in cloud in kg/kg (for cloud vertical coordinates).
  !  w  * xct      gathered, tracer mixing ratio in cloud core in kg/kg
  !                (for both cloud and environment vertical coordinates).
  !  w  * xcta     gathered, mixing ratio of additional tracers in cloud
  !                core in kg/kg (for both cloud and environment
  !                vertical coordinates).
  !  w  * xf       gathered ambient tracer mixing ratios at grid
  !                cell-interfaces in kg/kg (for cloud vertical
  !                coordinates).
  !  w  * xfo      gathered ambient tracer mixing ratios at grid
  !                cell-interfaces in kg/kg.
  !  w  * xg       gathered ambient tracer mixing ratios at mid-layers
  !                in kg/kg.
  !  w  * xga      gathered ambient mixing ratios of additional tracers
  !                at mid-layers in kg/kg.
  !  i  * z        ambient mid-layer height in metres.
  !  i  * zf       ambient grid cell-interface height in metres.
  !  w  * zfg      gathered grid cell-interface height in metres
  !                (for cloud vertical coordinates).
  !  w  * zfo      gathered grid cell-interface height in metres.
  !  w  * zg       gathered ambient mid-layer height in metres.
  !
  !     ******************************************************************
  !
  use phys_consts, only : grav, rgas, rgasv, cpres, hv, eps1, eps2, a, b, tvfa
  use tracers_info_mod, only: modl_tracers
  use chem_params_mod,  only: chnrya, chnryb, irnpos, jpwetr

  use phys_parm_defs, only:  ap_gamma,      &
                             ap_deep_conv_vmasfc
  implicit none

  real, intent(in) :: dt
  integer, intent(in) :: ico2  !< Tracer index for carbon dioxide \f$[unitless]\f$
  integer, intent(in) :: ihno3
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilevm  !< Number of vertical levels minus 1 \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(inout) :: ilgg    !< Total number of gathered atmospheric columns with shallow convection \f$[unitless]\f$
  integer, intent(in) :: inh3
  integer, intent(in) :: io3
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: msg
  integer, intent(inout), dimension(ilg) :: msgg
  integer, intent(in) :: neqp
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntra_cnv    !< Total number of tracers in convection (sulfur cycle, convective momentum drag plus prognostic tracers) \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: lsvconv  !< Switch to save extra convection diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_pla !< Switch to use PAM or bulk aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: switch_gas_chem  !< Switch for gas-phase chemistry \f$[unitless]\f$
  ! Setting the deep convection scheme
  character(len=*),intent(in) :: scheme_deep_conv  !< String to switch the deep-convection scheme

  !
  !     * multi-level i/o fields.
  !
  real, intent(in), dimension(ilg,ilev) :: t !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: z !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dtdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: q !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dqdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: p !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: mct !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: cvmc !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: phsrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: sclf !< cloud fraction (0..1.)\f$[unitless]\f$
  real, intent(out), dimension(ilg,ilev) :: scdn !<  cloud droplet number concentration \f$[1/m3]\f$
  real, intent(out), dimension(ilg,ilev) :: slwc !< grid-cell mean cloud water content \f$[kg/kg]\f$
  real, intent(inout), dimension(ilg,ilev) :: smct !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ilev,ntrac) :: x !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: dxdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntra_cnv) :: xa !< Variable description\f$[units]\f$
  !
  !     * single-level i/o fields.
  !
  real, intent(in),    dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(inout), dimension(ilg) :: pcp !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: bcsrow !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: tcsrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg) :: mb !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cqfxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: chfxrow !< Variable description\f$[units]\f$
  real, intent(out)  , dimension(ilg) :: cscbrol !< Variable description\f$[units]\f$

  integer, intent(in), dimension(ilg) :: ishall !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: lalma !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntrac)       :: xsrc
  real, intent(inout), dimension(ilg,ntrac)       :: xsnk
  real, intent(in), dimension(ilg) :: vvcb
  real, intent(in), dimension(ilg) :: tincr
  real, intent(in), dimension(ilg) :: qincr
  !
  integer :: jk, ndx

  real :: aptmp
  real :: arg1
  real :: arg2
  real :: arg3
  real :: atempo
  real :: epslim
  real :: est
  real :: estref
  real :: etmp
  integer :: il
  integer :: l
  integer :: msggt
  integer :: n
  real :: qst
  real :: rgasd

  real :: ap_vmasfc



  real, dimension(ilg) :: tincrg
  real, dimension(ilg) :: qincrg
  real, dimension(ilg) :: vvcbg

  real :: mfrat
  real, parameter :: scalfac = 1.0 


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
  !     * local constants.
  !
  real, parameter :: adef  = - 9.
  real, parameter :: asec  = 0.99
  real, parameter :: idef  = - 9
  real, parameter :: zero  =  0.
  !
  !*******************************************************************
  !     * internal work fields (first set are promoted for consistency
  !     * with rest of shallow).
  !*******************************************************************
  real*8, dimension(ilg,ilev)      :: buoy
  real*8, dimension(ilg,ilev)      :: qf
  real*8, dimension(ilg,ilev)      :: pfg
  real*8, dimension(ilg,ilev)      :: qc
  real*8, dimension(ilg,ilev)      :: qstc
  real*8, dimension(ilg,ilev)      :: tc
  real*8, dimension(ilg,ilev)      :: hmnf
  real*8, dimension(ilg,ilev)      :: dz
  real*8, dimension(ilg,ilev)      :: zg
  real*8, dimension(ilg,ilev)      :: zfg
  real*8, dimension(ilg,ilev)      :: tdry
  real*8, dimension(ilg,ilev)      :: hmnc
  real*8, dimension(ilg,ilev)      :: qct
  real*8, dimension(ilg,ilev)      :: hct
  real*8, dimension(ilg,ilev)      :: dg
  real*8, dimension(ilg,ilev)      :: pe
  real*8, dimension(ilg,ilev)      :: pd
  real*8, dimension(ilg,ilev)      :: alpha
  real*8, dimension(ilg,ilev)      :: wc
  real*8, dimension(ilg,ilev)      :: tstar
  real*8, dimension(ilg)           :: fcb
  real*8, dimension(ilg)           :: fct
  real*8, dimension(ilg)           :: tauc
  !
  real, dimension(ilg,ilev,ntrac)  :: xfo
  real, dimension(ilg,ilev,ntrac)  :: xc
  real, dimension(ilg,ilev,ntrac)  :: wrkx
  real, dimension(ilg,ilev,ntrac)  :: xf
  real, dimension(ilg,ilev,ntrac)  :: xct
  real, dimension(ilg,ilev,ntrac)  :: xg
  real, dimension(ilg,ilev,ntrac)  :: ru
  real, dimension(ilg,ilev,ntrac)  :: sc
  real, dimension(ilg,ilev,ntra_cnv) :: xga
  real, dimension(ilg,ilev,ntra_cnv) :: xcta
  real, dimension(ilg,ilev,ntra_cnv) :: rua
  real, dimension(ilg,ntrac)       :: acorx
  real, dimension(ilg,ilev)        :: hmng
  real, dimension(ilg,ilev)        :: pg
  real, dimension(ilg,ilev)        :: dsnfo
  real, dimension(ilg,ilev)        :: hmn
  real, dimension(ilg,ilev)        :: tg
  real, dimension(ilg,ilev)        :: rhoa
  real, dimension(ilg,ilev)        :: wrk4
  real, dimension(ilg,ilev)        :: dp
  real, dimension(ilg,ilev)        :: wrk1
  real, dimension(ilg,ilev)        :: dsng
  real, dimension(ilg,ilev)        :: dc
  real, dimension(ilg,ilev)        :: qfo
  real, dimension(ilg,ilev)        :: dadzf
  real, dimension(ilg,ilev)        :: wrk2
  real, dimension(ilg,ilev)        :: dzo
  real, dimension(ilg,ilev)        :: ec
  real, dimension(ilg,ilev)        :: auto
  real, dimension(ilg,ilev)        :: dsrc
  real, dimension(ilg,ilev)        :: zfo
  real, dimension(ilg,ilev)        :: tfe
  real, dimension(ilg,ilev)        :: wrk3
  real, dimension(ilg,ilev)        :: qlct
  real, dimension(ilg,ilev)        :: cond
  real, dimension(ilg,ilev)        :: pfo
  real, dimension(ilg,ilev)        :: qg
  real, dimension(ilg,ilev)        :: dct
  real, dimension(ilg,ilev)        :: dsn
  real, dimension(ilg,ilev)        :: mc
  real, dimension(ilg,ilev)        :: dsr
  real, dimension(ilg,ilev)        :: qlwc
  real, dimension(ilg)             :: hmnmg
  real, dimension(ilg)             :: qmg
  real, dimension(ilg)             :: mbg
  real, dimension(ilg)             :: acor
  real, dimension(ilg)             :: amhval
  integer,dimension(ilg)           :: lcl
  integer,dimension(ilg)           :: lnb
  integer,dimension(ilg)           :: lmag
  integer,dimension(ilg)           :: ltm
  integer,dimension(ilg)           :: iskip
  real                             :: freezing_thres
  ! Local variables needed for gas-phase chemistry
  real, dimension(ilg,ilev,jpwetr) :: aqfrac
  real :: zintp
  !
  !     * internal functions.
  !
  zintp(arg1,arg2,arg3) = arg3 * arg1 + (1. - arg3) * arg2
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  if (trim(scheme_deep_conv) == "ZM") then 
    ap_vmasfc = ap_gamma
  else if (trim(scheme_deep_conv) == "AED") then 
    ap_vmasfc = ap_deep_conv_vmasfc
  end if 

  do l = 1,ilev
    do il = il1,il2
      qct (il,l) = 0.
      hct (il,l) = 0.
      dct (il,l) = 0.
      mc  (il,l) = 0.
      wrk3(il,l) = 0.
    end do
  end do ! loop 50
  if (itrac /= 0) then
    do n = 1,ntrac
      do l = 1,ilev
        do il = il1,il2
          xct(il,l,n) = 0.
        end do
      end do
    end do ! loop 100
  end if
  !
  if (lsvconv) then
     do il = il1,il2
        cscbrol(il) = 0.0
        bcsrow(il)  = 0.0
        tcsrow(il)  = 0.0
     end do
  end if
  !
  !     * define moist static energy.
  !
  epslim = 0.001
  do l = msg + 1,ilev
    do il = il1,il2
      etmp = exp( a - b/t(il,l) )
      estref = p(il,l) * (1. - epslim)/(1. - epslim * eps2)
      if (etmp < estref) then
        est = etmp
      else
        est = estref
      end if
      qst = eps1 * est/( p(il,l) - est)
      dsn(il,l) = cpres * t(il,l) + grav * z(il,l)
      hmn(il,l) = dsn(il,l) + hv * min( q(il,l), qst)
    end do
  end do ! loop 200
  !
  !     * gather properties.
  !
  do il = 1,ilgg
    mbg  (il) = mb    (ishall(il))
    lmag (il) = lalma (ishall(il))
    vvcbg (il) = vvcb (ishall(il))
    tincrg (il) = tincr(ishall(il))
    qincrg (il) = qincr(ishall(il))

  end do ! loop 220
  do l = msg + 1,ilev
    do il = 1,ilgg
      pg  (il,l) = p  (ishall(il),l)
      zg  (il,l) = z  (ishall(il),l)
      pfg (il,l) = pf (ishall(il),l)
      zfg (il,l) = zf (ishall(il),l)
      tg  (il,l) = t  (ishall(il),l)
      qg  (il,l) = q  (ishall(il),l)
      hmng(il,l) = hmn(ishall(il),l)
      dsng(il,l) = dsn(ishall(il),l)
      zfo (il,l) = zfg(il,l)
      pfo (il,l) = 100. * pfg(il,l)
    end do
  end do ! loop 240
  if (itrac /= 0) then
    do n = 1,ntrac
      do l = msg + 1,ilev
        do il = 1,ilgg
          xg(il,l,n) = x(ishall(il),l,n)
        end do
      end do
    end do ! loop 280
    do n = 1,ntra_cnv
      do l = msg+1,ilev
        do il = 1,ilgg
          xga(il,l,n)=xa(ishall(il),l,n)
        end do
      end do
    end do ! loop 290
  end if
  !
  !     * dimensions of vertical grid.
  !
  do il = 1,ilgg
    dp(il,ilev) = pressg(ishall(il)) - 100. * pfg(il,ilev)
  end do ! loop 300
  do l = msg + 1,ilevm
    do il = 1,ilgg
      dp(il,l) = 100. * ( pfg(il,l + 1) - pfg(il,l) )
    end do
  end do ! loop 320
  do l = msg + 1,ilevm
    do il = 1,ilgg
      dzo(il,l) = zfg(il,l) - zfg(il,l + 1)
      dz (il,l) = dzo(il,l)
    end do
  end do ! loop 380
  do il = 1,ilgg
    dzo(il,ilev) = zfg(il,ilev)
    dz (il,ilev) = dzo(il,ilev)
  end do ! loop 400
  do l = msg + 2,ilev
    do il = 1,ilgg
      wrk4(il,l) = ( zfg(il,l) - zg(il,l - 1) )/( zg(il,l) - zg(il,l - 1) )
    end do
  end do ! loop 420
  do l = msg + 1,ilev
    do il = 1,ilgg
      dsr(il,l) = (1. + qg(il,l))
    end do
  end do ! loop 430
  !
  !     * get properties at grid box interfaces.
  !
  do l = msg + 2,ilev
    do il = 1,ilgg
      qf  (il,l) = zintp( qg  (il,l),qg  (il,l - 1),wrk4(il,l) )
      hmnf(il,l) = zintp( hmng(il,l),hmng(il,l - 1),wrk4(il,l) )
      tfe (il,l) = zintp( tg  (il,l),tg  (il,l - 1),wrk4(il,l) )
      qfo  (il,l) = qf(il,l)
      dsnfo(il,l) = zintp( dsng(il,l),dsng(il,l - 1),wrk4(il,l) )
    end do
  end do ! loop 440
  !
  l = msg + 1
  do il = 1,ilgg
    qfo  (il,l) = qg  (il,l)
    dsnfo(il,l) = dsng(il,l)
  end do ! loop 450
  !
  if (itrac /= 0) then
    do n = 1,ntrac
      do l = msg + 2,ilev
        do il = 1,ilgg
          xf(il,l,n) = zintp( xg(il,l,n),xg(il,l - 1,n),wrk4(il,l) )
          xfo(il,l,n) = xf(il,l,n)
        end do
      end do
    end do ! loop 460
    !
    l = msg + 1
    do n = 1,ntrac
      do il = 1,ilgg
        xfo(il,l,n) = xg(il,l,n)
      end do
    end do ! loop 470
  end if
  !
  !     * restrict vertical domain to levels below freezing level.
  !     * a minimum of 4 levels is required in total.
  !
  msgg = ilev

  if (trim(scheme_deep_conv) == "ZM") then 
     freezing_thres = 273.
  else if (trim(scheme_deep_conv) == "AED") then 
     freezing_thres = 240.
  end if 

  do il = 1,ilgg
    lnb(il) = idef
  end do ! loop 480
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (lnb(il) == idef .and. tfe(il,l) <= freezing_thres ) then
        msgg(il) = min(msgg(il),l - 2)
        lnb(il) = l
      end if
    end do
  end do ! loop 500
  do il = 1,ilgg
    if (lnb(il) == idef) then
      msgg(il) = msg
    end if
  end do ! loop 520
  ! Carsten : not sure why the following line was here in the first place
  !!!if (msgg > (ilev - 4) ) ilgg = 0
  !
  !     * initiating updraft properties below maximum parcel launching
  !     * level.
  !
  do il = 1,ilgg
    l = lmag(il)
    if (trim(scheme_deep_conv) == "ZM" ) then
      qmg  (il) = qg  (il,l)
      hmnmg(il) = hmng(il,l)
    else if (trim(scheme_deep_conv) == "AED") then 
      hmnmg(il) = hmng(il,l) + scalfac*(cpres*tincrg(il)+hv*qincrg(il))
      qmg(il) = qg(il,l) + scalfac*qincrg(il)
    end if 
  end do ! loop 540
  !
  !do l = msgg + 1,ilev
  do il = 1,ilgg
    do l = msgg(il) + 1,ilev
      if (l >= lmag(il) ) then
        qct(il,l) = qmg  (il)
        hct(il,l) = hmnmg(il)
        if (trim(scheme_deep_conv) == "ZM" ) then
          dct(il,l) = dsng(il,lmag(il)) 
        else if (trim(scheme_deep_conv) == "AED") then 
          dct(il,l) = dsng(il,lmag(il)) + cpres*scalfac*tincrg(il)       
        end if 
      end if
    end do
  end do ! loop 550
  !
  if (itrac /= 0) then
    do n = 1,ntrac
      if (modl_tracers(n)%phs > 0) then
        do il = 1,ilgg
          do l = msgg(il) + 1,ilev
   
            if (l >= lmag(il) ) then
              xct(il,l,n) = xg(il,lmag(il),n)
            end if
          end do
        end do ! loop 560
      end if
    end do ! loop 562
    do n = 1,ntra_cnv
      do il = 1,ilgg
        do l = msgg(il)+1,ilev
        !do il = 1,ilgg
          if ( l >= lmag(il) ) then
            xcta(il,l,n)=xga(il,lmag(il),n)
          end if
        end do
      end do
    end do ! loop 565
  end if
  !
  !     * properties of air parcel for undilute ascent from cloud base.
  !
  call parprp4(buoy,tc,qstc,hmnc,hmnmg,qc,qmg,qf,ilev,ilevm, &
               ilg,ilgg,msgg,lmag,lcl,fcb,tdry,zfg,tstar,wc,dz, &
               pfg,tfe,iskip,hv,grav,cpres,eps1,eps2,a,b,rgas, &
               rgasv,tvfa,adef,ltm,mbg,pg,wrk3,vvcbg, &
               hmng,qg,ap_vmasfc,scheme_deep_conv)
  !
  !     * restrict vertical domain to levels with can be reached by
  !     * the undiluted parcel (i.e. wc > 0).
  !
  msggt = ilev
  do il = 1,ilgg
    lnb(il) = idef
  end do ! loop 570
  do il = 1,ilgg
    do l = ilevm,msgg(il) + 2, - 1
 
      if (lnb(il) == idef .and. l <= lcl(il) .and. wc(il,l) <= 0. &
          .and. iskip(il) == 0) then
        msggt = min(msggt,l - 2)
        lnb(il) = l
      end if
    end do
  end do ! loop 580
  do il = 1,ilgg
    if (lnb(il) == idef .and. iskip(il) == 0) then
      msggt = msgg
    end if
  end do ! loop 590
  msgg = max(msggt,msgg)
  if (msgg > (ilev - 4) ) ilgg = 0
  !
  !     * properties at lcl from interpolation.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lcl(il)
      pfg (il,l + 1) = fcb(il) * pfg (il,l + 1) + (1. - fcb(il)) * pfg (il,l)
      tfe (il,l + 1) = fcb(il) * tfe (il,l + 1) + (1. - fcb(il)) * tfe (il,l)
      tc  (il,l + 1) = fcb(il) * tc  (il,l + 1) + (1. - fcb(il)) * tc  (il,l)
      qf  (il,l + 1) = fcb(il) * qf  (il,l + 1) + (1. - fcb(il)) * qf  (il,l)
      qstc(il,l + 1) = fcb(il) * qstc(il,l + 1) + (1. - fcb(il)) * qstc(il,l)
      hmnf(il,l + 1) = fcb(il) * hmnf(il,l + 1) + (1. - fcb(il)) * hmnf(il,l)
    end if
  end do ! loop 600
  if (itrac /= 0) then
    do n = 1,ntrac
      do il = 1,ilgg
        if (iskip(il) == 0) then
          l = lcl(il)
          xf(il,l + 1,n) = fcb(il) * xf(il,l + 1,n) &
                           + (1. - fcb(il)) * xf(il,l,n)
        end if
      end do
    end do ! loop 620
  end if
  !
  !     * initiating updraft properties below lcl set to be
  !     * equal to properties at maximum parcel launching level.
  !
  do il = 1,ilgg 
    do l = ilevm,msgg(il) + 2, - 1

      if (trim(scheme_deep_conv) == "ZM") then 
        if (l < lmag(il) .and. l >= (lcl(il) + 1) .and. iskip(il) == 0) then
          qct(il,l) = qct(il,l + 1)
          dct(il,l) = dct(il,l + 1)
          hct(il,l) = hct(il,l + 1)
        end if 
      else
        if (l < lmag(il) .and. iskip(il) == 0) then
          qct(il,l) = qc(il,l)
          hct(il,l) = hmnc(il,l)
          dct(il,l) = hmnc(il,l)-hv*qc(il,l)       
        end if
      end if 
    end do
  end do ! loop 640
  if (itrac /= 0) then
    do n = 1,ntrac
      if (modl_tracers(n)%phs > 0) then
        do il = 1,ilgg
          do l = ilevm,msgg(il) + 2, - 1

            if (l < lmag(il) .and. l >= (lcl(il) + 1) .and. iskip(il) == 0) then
              if (trim(scheme_deep_conv) == "ZM") then
                xct(il,l,n) = xct(il,l + 1,n)
              else 
                mfrat=(zf(il,l+1)/zf(il,l))**(1./3.)
                xct(il,l,n) = xct(il,l + 1,n)*mfrat+xg(il,l,n)*(1.-mfrat)
              end if 

            end if
          end do
        end do ! loop 660
      end if
    end do ! loop 665
    do n = 1,ntra_cnv
      do il = 1,ilgg
        do l = ilevm,msgg(il) + 2, - 1

          if (l < lmag(il) .and. l >= (lcl(il) + 1) .and. iskip(il) == 0) then
            if (trim(scheme_deep_conv) == "ZM") then 
              xcta(il,l,n) = xcta(il,l + 1,n)
            else if (trim(scheme_deep_conv) == "AED") then 
              mfrat=(zf(il,l+1)/zf(il,l))**(1./3.)
              xcta(il,l,n) = xcta(il,l + 1,n)*mfrat+xga(il,l,n)*(1.-mfrat)
            end if 

          end if
        end do
      end do
    end do ! loop 680
  end if
  !
  !     * density of dry air.
  !
  do il = 1,ilgg
    do l = ilev,msgg(il) + 2, - 1

      if (l <= (lcl(il) + 1) .and. iskip(il) == 0) then
        rgasd = rgas/(1. + qf(il,l))
        rhoa(il,l) = 100. * pfg(il,l)/(rgasd * tfe(il,l))
      end if
    end do
  end do ! loop 690
  !
  do l = 1,ilev
    do il = il1,il2
      scdn(il,l) = 0.
    end do
  end do
  !
  !     * cloud budgets for mass and all other conserved properties.
  !
  call scprp8(mc,hmnc,qc,xc,hmnf,qf,xf,zfg,tg,hmng,qg,xg, &
              zg,pg,dg,ilev,ilevm,ilg,ilgg,msgg,ntrac,adef, &
              ntra_cnv,inh3,ihno3,io3,ico2,itrac,lcl,lmag,ltm, &
              lnb,fct,qstc,pfg,cond,auto,ru,rua, &
              hv,grav,cpres,eps1,eps2,a,b,buoy,tdry,tfe,wc,tstar, &
              tauc,dz,tc,dc,ec,pe,pd,alpha,wrk1,hct,qct,qlct, &
              xct,neqp,xcta,xga,sc,rhoa,amhval, &
              rgas,tvfa,ap_vmasfc,dadzf,wrk2,wrk3, &
              iskip,phsrow,ishall,lsvchem, &
              dct,dzo,dt,qlwc,scdn,switch_pla, &
              aqfrac, chnrya, chnryb, switch_gas_chem )
  !
  !     * limit cloud base mass flux to its theoretical maximum value.
  !
  do il = 1,ilgg
    do l = msgg(il) + 2,ilev

      if (l <= lmag(il) .and. l >= lnb(il) &
          .and. iskip(il) == 0) then
        aptmp = min( dp(il,l)/dsr(il,l),dp(il,l - 1)/dsr(il,l - 1) )
        mbg(il) = min( mbg(il),asec/(mc(il,l) * grav) &
                  * (aptmp/dt - mct(ishall(il),l)) )
        mbg(il) = max(mbg(il),zero)
      end if
    end do
  end do ! loop 700
  !
  !     * initialize ensuing output arrays.
  !
  do l = 1,ilev
    do il = il1,il2
      sclf(il,l) = 0.
      slwc(il,l) = 0.
    end do
  end do
  !
  call tdcal6(dqdt,dtdt,dxdt,qg,xg,qfo,xfo,zg,dct,dsrc,dsng, &
              dsnfo,zfo,pg,pfo,dp,dz,dzo,qct,xct,mc,wrk1, &
              wrk2,wrk3,tfe,wrkx,mbg,lmag,lcl,lnb,iskip, &
              ilev,ilevm,ilg,ilgg,msgg,msg,ntrac, &
              itrac,cpres,hv,grav,acor,acorx,dsr,wc,sc,ru, &
              auto,qlct,rhoa,pcp,dt,sclf,xsrc,xsnk,ishall)

  !
  !     * fluxes of total water mixing ratio and liquid water static energy
  !     * at cloud base. positive sign for upward fluxes.
  !

  if (trim(scheme_deep_conv) == "ZM") then 
    do il = 1,ilgg
      if (iskip(il) == 0) then
        l = lcl(il) + 1
        cqfxrow(ishall(il)) = cqfxrow(ishall(il)) &
                              + mbg(il) * mc(il,l) * (qlct(il,l) + qct(il,l) - qfo(il,l - 1))
        chfxrow(ishall(il)) = chfxrow(ishall(il)) &
                              + mbg(il) * mc(il,l) * ((dct(il,l) - hv * qlct(il,l)) &
                              - dsnfo(il,l - 1))
      end if
    end do ! loop 710
  end if 

  !
  !     * calculate shallow cloud liquid water content.
  !
  do il = 1,ilgg
    do l = msgg(il) + 2,ilevm

      if (iskip(il) == 0. .and. l <= lcl(il) .and. l >= (lnb(il) - 1)) then
        slwc(ishall(il),l) = wrk3(il,l) * .5 * (qlwc(il,l) + qlwc(il,l + 1))
      end if
    end do
  end do
  !
  !     * store mass flux in prognostic array to be used subsequently in
  !     * providing convective contribution to cloud variance.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      do l = msg + 2,ilev
        if (l <= lcl(il) .and. l >= lnb(il) ) then
          cvmc(ishall(il),l) = cvmc(ishall(il),l) + mbg(il) * mc(il,l)
        end if
      end do
    end if
  end do
  !
  if (lsvconv) then
    !
    !      * get maximum cloud cover and precipitation.
    !
    do il = 1,ilgg
      if (iskip(il) == 0) then
        atempo = 0.
        do l = msg + 2,ilev
          if (l <= (lcl(il) + 1) .and. l >= lnb(il) ) then
            if (l <= lcl(il)) then
              smct(ishall(il),l) = mbg(il) * mc(il,l)
            end if
          end if
        end do ! loop 730
        !
      end if
    end do ! loop 720
    !
    !      * cloud base and cloud top.
    !
    do il = 1,ilgg
      if (iskip(il) == 0) then
        bcsrow(ishall(il)) = 100. * pfg(il,lcl(il) + 1)
        tcsrow(ishall(il)) = 100. * pfg(il,lnb(il) - 1)
      end if
    end do ! loop 740
  end if

  do il = 1,ilgg
    if (iskip(il) == 0) then
      cscbrol(ishall(il)) = 1.0
    end if
  end do ! il
  !
  return
end subroutine transc10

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
!!
!! Changes made before git 2018 and git version control can be found \ref transc10_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="transc10_change_log">Changelog for transc10</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 02/2017</td>		<td>M. Lazare</td>			<td>Remove references to (unused) capen.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 01/2015</td>		<td>M. Lazare</td>			<td>New version for gcm18:											<br>
!!									    <ul><li>Calls new parprp4 instead of parprp3.									</li>
!!										<li>Unused gcrow removed; this was only in call to scprp7 so new scprp8 called.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 16/2013</td>		<td>K. von Salzen</td>			<td>Previous routine transc9 for gcm17:										<br>
!!									    <ul><li>Passes "ipam" through to new scprp7 to support pla option.							</li>
!!										<li>Calls new tdcal6.												</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2010</td>		<td>M. Lazare <br> K. von Salzen</td>	<td>Previous version transc8 for gcm15i+:									<br>
!!									    <ul><li>Calls new scprp6,tdcal5.											</li>
!!										<li>Modified diagnostic fields.											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2009</td>		<td>M. Lazare</td>			<td>Previous version transc7 for gcm15h:									<br>
!!									    <ul><li>Calls new scprp5.												</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 18/2007</td>		<td>M. Lazare <br> K. von Salzen</td>	<td>Previous version transc6 for gcm15g:									<br>
!!										    Add calculations for diagnostic fields wds4rol,wds6rol. 							<br>
!!										    This includes call to new tdcal4 accordingly.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 26/2006</td>		<td>M. Lazare <br> K. von Salzen</td>	<td>Previous version transc5 for gcm15f.									<br>
!!									    <ul><li>Pass in and calculate new diagnostic field "smct" under 							<br>
!!										    control of "isvconv".											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 24/2006</td>		<td>M. Lazare</td>		<td><ul><li>Selected variables promoted to real(8) to work in 32-bit mode.						</li>
!!										<li>Optimize expression for atempo.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 15/2006</td>		<td>M. Lazare</td>		<td><ul><li>Now uses internal work arrays instead of passed workspace.							</li>
!!										<li>Calls new versions of parprp3, scprp4 and tdcal3.								</li>
!!										<li>"zero" data constant added and used in call to intrinsics.							</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 04/2006</td>		<td>M. Lazare <br> K. von Salzen</td>	<td>Previous version transc4 for gcm15e:									<br>
!!									    <ul><li>Calls new parprp2,scprp3. this requires passing in eps2.							</li>
!!										<li>Calculation of saturation vapour 										<br>
!!										    pressure modified to work over complete vertical domain, by specifying limit as es->p.			</li>
!!										<li>Store mass flux in new prognostic array "cvmc", to be used subsequently in providing convective 		<br>
!!										    contribution to cloud variance.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 15/2005</td>		<td>K. von Salzen <br> M. Lazare</td>	<td>Previous version transc3 for gcm15d.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>


