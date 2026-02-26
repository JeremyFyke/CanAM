!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Norman McFarlane, John Scinocca, Carsten Abraham
!

subroutine transc10 (t, q, x, xa, p, pf, z, zf, dtdt, dqdt, dxdt, mct,          &
                     ishall, lalma, mb, pressg, pcp, dt, ilev, klev, ilg,       &
                     ilgg, il1, il2, msg, msgg, ntrac, neqp, ntra_cnv,          &
                     inh3, ihno3, io3, ico2, switch_pla, phsrow, cscbrol,       &
                     bcsrow, tcsrow, cvmc, smct, cqfxrow, chfxrow, sclf,        &
                     tincr, qincr, vvcb, wfconv,                                &
                     xsrc, xsnk, scdn, slwc, lsvconv, lsvchem, switch_gas_chem, &
                     ntra_phs, no_shallow_conv, scheme_shallow_conv)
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
  !  w  * auto     gathered autoconversion rate in kg/kg/s.
  ! ic  * b        for calculation of saturation vapour pressure
  !                (=5418.).
  !  w  * buoy     gathered buoyancy in m/sec^2.
  ! ic  * cpres    heat capacity at constant pressure for dry air
  !                (=rgas/rgocp).
  !  o  * chfxrow  flux of liquid water static energy (positive upward)
  !     *          at cloud base.
  !  o  * cqfxrow  flux of total water mixing ratio (positive upward)
  !     *          at cloud base.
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
  ! ic  * eps1     eps1=rgas/rgasv (=0.622).
  !  w  * fcb      gathered weight factor used to estimate base of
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
  ! ic  * klev     number of model levels in the Physics driver.
  ! ic  * ilg      ilg=lon+2 => size of horizontal grid slice.
  ! ic  * ilgg     size of gathered grid slice.
  ! ic  * il1      start longitude index for latitude circle.
  ! ic  * il2      end longitude index for latitude circle.
  !  i  * ishall   index for gathered grid cells which are subject to
  !                convection.
  !  w  * iskip    iskip=1 for cases in which convection is not allowed
  !                to occur.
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
  !  w  * wrk4     work array.
  !  i  * x        tracer mixing ratios at mid-layer.
  !  i  * xa       mixing ratios of additional tracers at mid-layer.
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
  use tracers_info_mod, only: modl_tracers, iso2, iso4, ihpo, issa, issc
  use chem_params_mod,  only: irnpos, jpwetr

  use phys_parm_defs, only:  ap_gamma,                   &   
                             ap_shallow_conv_vmasfc
  implicit none

  real, intent(in) :: dt
  integer, intent(in) :: ico2  !< Tracer index for carbon dioxide \f$[unitless]\f$
  integer, intent(in) :: ihno3
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: klev  !< Number of vertical levels in the Physics driver \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ilgg    !< Total number of gathered atmospheric columns with shallow convection \f$[unitless]\f$
  integer, intent(in) :: inh3
  integer, intent(in) :: io3
  integer, intent(in) :: msg
  integer, intent(inout) :: msgg
  integer, intent(in) :: neqp
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntra_phs  !< Total number of advected tracers in convection \f$[unitless]\f$
  integer, intent(in) :: ntra_cnv    !< Total number of tracers in convection (sulfur cycle, convective momentum drag plus prognostic tracers) \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: lsvconv  !< Switch to save extra convection diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_pla !< Switch to use PAM or bulk aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: switch_gas_chem  !< Switch for gas-phase chemistry \f$[unitless]\f$
  ! Setting the shallow convection scheme
  character(len=*),intent(in) :: scheme_shallow_conv  !< String to switch the shallow-convection scheme
  !
  logical, intent(out) :: no_shallow_conv
  !     * multi-level i/o fields.
  !
  real, intent(in), dimension(ilg,ilev) :: t !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: z !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: dtdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: q !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: dqdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: p !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: mct !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,klev) :: cvmc !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: phsrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,klev) :: sclf !< cloud fraction (0..1.)\f$[unitless]\f$
  real, intent(out), dimension(ilg,klev) :: scdn !<  cloud droplet number concentration \f$[1/m3]\f$
  real, intent(out), dimension(ilg,klev) :: slwc !< grid-cell mean cloud water content \f$[kg/kg]\f$
  real, intent(inout), dimension(ilg,ilev) :: smct !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ilev,ntrac) :: x !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev,ntrac) :: dxdt !< Variable description\f$[units]\f$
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

  real, intent(out), dimension(ilg,ntrac)       :: xsrc
  real, intent(out), dimension(ilg,ntrac)       :: xsnk
  real, intent(in), dimension(ilg) :: vvcb
  real, intent(in), dimension(ilg) :: tincr
  real, intent(in), dimension(ilg) :: qincr
  real, intent(in), dimension(ilg) :: wfconv
  !
  integer :: jk, ndx

  real :: aptmp
  real :: epslim
  real :: est
  real :: estref
  real :: etmp
  integer :: il
  integer :: ilevm
  integer :: ih
  integer :: l
  integer :: msggt
  integer :: n
  integer :: nn
  integer :: np
  integer :: cn
  integer :: iso2_phs, iso4_phs, ihpo_phs, issa_phs, issc_phs
  logical :: krit
  real :: qst
  real :: rgasd

  real :: ap_vmasfc

  real, dimension(ilgg) :: tincrg
  real, dimension(ilgg) :: qincrg
  real, dimension(ilgg) :: vvcbg
  real, dimension(ilgg) :: wfconvg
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
  real, parameter :: asrso4 = 0.90
  real, parameter :: asrphob = 0.
  !
  !*******************************************************************
  !     * internal work fields (first set are promoted for consistency
  !     * with rest of shallow).
  !*******************************************************************
  real(kind=8), dimension(ilgg,ilev)      :: buoy
  real(kind=8), dimension(ilgg,ilev)      :: qf
  real(kind=8), dimension(ilgg,ilev)      :: pfg
  real(kind=8), dimension(ilgg,ilev)      :: qc
  real(kind=8), dimension(ilgg,ilev)      :: qstc
  real(kind=8), dimension(ilgg,ilev)      :: tc
  real(kind=8), dimension(ilgg,ilev)      :: hmnf
  real(kind=8), dimension(ilgg,ilev)      :: dz
  real(kind=8), dimension(ilgg,ilev)      :: zg
  real(kind=8), dimension(ilgg,ilev)      :: zfg
  real(kind=8), dimension(ilgg,ilev)      :: tdry
  real(kind=8), dimension(ilgg,ilev)      :: hmnc
  real(kind=8), dimension(ilgg,ilev)      :: qct
  real(kind=8), dimension(ilgg,ilev)      :: hct
  real(kind=8), dimension(ilgg,ilev)      :: dg
  real(kind=8), dimension(ilgg,ilev)      :: wc
  real(kind=8), dimension(ilgg,ilev)      :: tstar
  real(kind=8), dimension(ilgg)           :: fcb
  !
  real, dimension(ilgg,ilev,ntra_phs) :: xfo
  real, dimension(ilgg,ilev,ntra_phs) :: xf
  real, dimension(ilgg,ilev,ntra_phs) :: xct
  real, dimension(ilgg,ilev,ntra_phs) :: xg
  real, dimension(ilgg,ilev,ntra_phs) :: ru
  real, dimension(ilgg,ilev,ntra_phs) :: sc
  real, dimension(ilgg,ilev,ntra_cnv) :: xga
  real, dimension(ilgg,ilev,ntra_cnv) :: xcta
  real, dimension(ilgg,ilev,ntra_cnv) :: rua
  real, dimension(ilgg,ilev)        :: hmng
  real, dimension(ilgg,ilev)        :: pg
  real, dimension(ilgg,ilev)        :: dsnfo
  real, dimension(ilgg,ilev)        :: tg
  real, dimension(ilgg,ilev)        :: rhoa
  real, dimension(ilgg,ilev)        :: wrk4
  real, dimension(ilgg,ilev)        :: dp
  real, dimension(ilgg,ilev)        :: dsng
  real, dimension(ilgg,ilev)        :: qfo
  real, dimension(ilgg,ilev)        :: dzo
  real, dimension(ilgg,ilev)        :: auto
  real, dimension(ilgg,ilev)        :: zfo
  real, dimension(ilgg,ilev)        :: tfe
  real, dimension(ilgg,ilev)        :: qlct
  real, dimension(ilgg,ilev)        :: pfo
  real, dimension(ilgg,ilev)        :: qg
  real, dimension(ilgg,ilev)        :: dct
  real, dimension(ilgg,ilev)        :: mc
  real, dimension(ilgg,ilev)        :: dsr
  real, dimension(ilgg,ilev)        :: qlwc
  real, dimension(ilgg,ilev)        :: phsrox
  real, dimension(ilgg,ilev)        :: dqdtg
  real, dimension(ilgg,ilev)        :: dtdtg
  real, dimension(ilgg,ilev)        :: scdng
  real, dimension(ilgg,ilev)        :: sclfg
  real, dimension(ilgg,ilev,ntra_phs) :: dxdtg
  real, dimension(ilgg,ntra_phs)    :: xsrcg
  real, dimension(ilgg,ntra_phs)    :: xsnkg
  real, dimension(ilgg)             :: hmnmg
  real, dimension(ilgg)             :: qmg
  real, dimension(ilgg)             :: mbg
  real, dimension(ilgg)             :: pcpg
  real, dimension(ntra_phs)         :: rufac
  integer, dimension(ilgg)          :: lcl
  integer, dimension(ilgg)          :: lnb
  integer, dimension(ilgg)          :: lmag
  integer, dimension(ilgg)          :: ltm
  integer, dimension(ilgg)          :: iskip
  integer, dimension(ntra_phs)      :: itx_phs
  ! Local variables needed for gas-phase chemistry
  integer, dimension(jpwetr)        :: irnpos_phs
  real :: freezing_thres
  !-----------------------------------------------------------------------
  !     * initializations.
!!
  if (trim(scheme_shallow_conv) == "VSM") then 
    ap_vmasfc = ap_gamma
  else if (trim(scheme_shallow_conv) == "AM") then 
    ap_vmasfc = ap_shallow_conv_vmasfc
  end if 

  ilevm = ilev - 1
  !
  do l = 1,ilev
    do il = il1,il2
      scdn(il,l) = 0.
      sclf(il,l) = 0.
      slwc(il,l) = 0.
    end do
  end do
  if (lsvconv) then
     do il = il1,il2
        cscbrol(il) = 0.0
        bcsrow(il)  = 0.0
        tcsrow(il)  = 0.0
     end do
  end if
  !
  if (lsvchem) phsrow = 0.0
  !
  ! Peliminary gather
  !
  do il = 1,ilgg
    ih = ishall(il)
    zg  (il,:) = z  (ih,:)
    zfg (il,:) = zf (ih,:)
    tg  (il,:) = t  (ih,:)
  end do
  ! * get air temperature at grid box interfaces.
  do l = msg + 2,ilev
    do il = 1,ilgg
      wrk4(il,l) = ( zfg(il,l) - zg(il,l - 1) )/( zg(il,l) - zg(il,l - 1) )
      tfe (il,l) = zintp( tg  (il,l),tg  (il,l - 1),wrk4(il,l) )
    end do
  end do
  !
  !     * restrict vertical domain to levels below freezing level.
  !     * a minimum of 4 levels is required in total.
  !
  msgg = ilev

  if (trim(scheme_shallow_conv) == "VSM") then 
     freezing_thres = 273.
  else if (trim(scheme_shallow_conv) == "AM") then 
!feb22_2025     freezing_thres = 258.
     freezing_thres = 233.
  end if 

  lnb(:) = idef
  do il = 1,ilgg
    lnb_lev: do l = ilev,msg + 2, - 1
      if (lnb(il) == idef .and. tfe(il,l) <= freezing_thres ) then
        msgg = min(msgg,l - 2)
        lnb(il) = l
        exit lnb_lev
      end if
    end do lnb_lev
  end do
  if (any(lnb == idef)) msgg = msg
  if (msgg > (ilev - 4)) then
     no_shallow_conv = .true.
     return
  end if
  !
  !     * gather properties.
  !
  do il = 1,ilgg
    mbg  (il) = mb    (ishall(il))
    lmag (il) = lalma (ishall(il))
    vvcbg (il) = vvcb (ishall(il))
    wfconvg(il) = wfconv(ishall(il))
  end do ! loop 220
  if (trim(scheme_shallow_conv) == "AM") then 
    do il = 1,ilgg
     tincrg (il) = scalfac * cpres * tincr(ishall(il))
     qincrg (il) = scalfac * qincr(ishall(il))       
   end do ! loop 220
!
  else
      tincrg(:) = 0.0
      qincrg(:) = 0.0
  end if
!  
  do l = msg + 1,ilev
    do il = 1,ilgg
      ih = ishall(il)
      pg  (il,l) = p  (ih,l)
      qg  (il,l) = q  (ih,l)
      pfg (il,l) = pf (ih,l)
      zfo (il,l) = zfg(il,l)
      pfo (il,l) = 100. * pfg(il,l)
    end do
  end do ! loop 240
  !
  !     * define moist static energy.
  !
  epslim = 0.001
  do l = msg + 1,ilev
    do il = 1,ilgg
      etmp = exp( a - b/tg(il,l) )
      estref = pg(il,l) * (1. - epslim)/(1. - epslim * eps2)
      if (etmp < estref) then
        est = etmp
      else
        est = estref
      end if
      qst = eps1 * est/( pg(il,l) - est)
      dsng(il,l) = cpres * tg(il,l) + grav * zg(il,l)
      hmng(il,l) = dsng(il,l) + hv * min( qg(il,l), qst)
    end do
  end do ! loop 200
  !
  ! Gather tracers with the physics flag (modl_tracers(n)%phs) with indirect address array itx_phs
  np = 0
  iso2_phs = 0; iso4_phs = 0; ihpo_phs = 0; issa_phs = 0; issc_phs = 0
  do nn = 1, ntrac
    if (modl_tracers(nn)%phs > 0) then
       np = np + 1
       itx_phs(np) = nn
       
       if (nn == iso2) iso2_phs = np
       if (nn == iso4) iso4_phs = np
       if (nn == ihpo) ihpo_phs = np
       if (nn == issa) issa_phs = np
       if (nn == issc) issc_phs = np
       
       wetr_phs: do cn = 1, jpwetr
         if (irnpos(cn) == nn) then
            irnpos_phs(cn) = np
            exit wetr_phs
         end if
       end do wetr_phs
       
       if (.not. switch_pla) then
          krit = modl_tracers(nn)%cch == - 1
       else
          krit = modl_tracers(nn)%cch == - 1 .or. nn == ihpo
       end if
       if (krit) then
          rufac(np) = asrphob
       else if (modl_tracers(nn)%cch == 1) then
          rufac(np) = asrso4
       else
          rufac(np) = 0.
       end if
    end if
  end do
  !
  do n = 1,ntra_phs
    do l = msg + 1,ilev
      do il = 1,ilgg
        nn = itx_phs(n) 
        xg(il,l,n) = x(ishall(il),l,nn)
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
  do n = 1,ntra_phs
    do l = msg + 2,ilev
      do il = 1,ilgg
        xf(il,l,n) = zintp( xg(il,l,n),xg(il,l - 1,n),wrk4(il,l) )
        xfo(il,l,n) = xf(il,l,n)
      end do
    end do
    
    l = msg + 1
    do il = 1,ilgg
      xfo(il,l,n) = xg(il,l,n)
    end do
  end do ! loop 460
  !
  do l = 1,ilev
    do il = 1,ilgg
      qct (il,l) = 0.
      hct (il,l) = 0.
      dct (il,l) = 0.
      mc  (il,l) = 0.
    end do
  end do ! loop 50
  !
  xct(:, :, :) = 0.0
  !
  !     * initiating updraft properties below maximum parcel launching
  !     * level.
  !
  do il = 1,ilgg
    l = lmag(il)
    lnb(il) = max(msgg + 1, lmag(il))
    hmnmg(il) = hmng(il,l) + tincrg(il) + hv * qincrg(il)
    qmg(il) = qg(il,l) + qincrg(il)
  end do ! loop 540
  !
  do il = 1,ilgg
    do l = lnb(il), ilev 
      qct(il,l) = qmg  (il)
      hct(il,l) = hmnmg(il)
      dct(il,l) = dsng(il,lmag(il)) + tincrg(il)       
    end do
  end do ! loop 550
  !
  do n = 1,ntra_phs
    do il = 1,ilgg
      do l = lnb(il), ilev
         xct(il,l,n) = xg(il,lmag(il),n)
      end do
    end do ! loop 560
  end do ! loop 562
  do n = 1,ntra_cnv
    do il = 1,ilgg
       do l = lnb(il), ilev
          xcta(il,l,n)=xga(il,lmag(il),n)
       end do
    end do
  end do ! loop 565
  !
  !     * properties of air parcel for undilute ascent from cloud base.
  !
  call parprp4(buoy,tc,qstc,hmnc,hmnmg,qc,qmg,qf,ilev,ilevm, &
               ilgg,msgg,lmag,lcl,fcb,tdry,zfg,tstar,wc,dz, &
               pfg,tfe,iskip,hv,grav,cpres,eps1,eps2,a,b,rgas, &
               Rgasv,tvfa,adef,ltm,mbg,pg,vvcbg,wfconvg, &
               hmng,qg,ap_vmasfc,scheme_shallow_conv)
  !
  !     * restrict vertical domain to levels with can be reached by
  !     * the undiluted parcel (i.e. wc > 0).
  !
  msggt = ilev
  lnb(1:ilgg) = idef
  do il = 1,ilgg
    lnb_lev2: do l = ilevm,msgg + 2, - 1
      if (lnb(il) == idef .and. l <= lcl(il) .and. wc(il,l) <= 0.0d0 &
          .and. iskip(il) == 0) then
        msggt = min(msggt,l - 2)
        lnb(il) = l
        exit lnb_lev2
      end if
    end do lnb_lev2
  end do ! loop 580
  do il = 1,ilgg
    if (lnb(il) == idef .and. iskip(il) == 0) then
      msggt = msgg
    end if
  end do ! loop 590
  msgg = max(msggt,msgg)
  if (msgg > (ilev - 4)) then
     no_shallow_conv = .true.
     return
  end if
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
  do n = 1,ntra_phs
    do il = 1,ilgg
      if (iskip(il) == 0) then
        l = lcl(il)
        xf(il,l + 1,n) = fcb(il) * xf(il,l + 1,n) &
                         + (1. - fcb(il)) * xf(il,l,n)
      end if
    end do
  end do ! loop 620
  !
  !     * initiating updraft properties below lcl set to be
  !     * equal to properties at maximum parcel launching level.
  !
  if (trim(scheme_shallow_conv) == "VSM") then
     do l = ilevm,msgg + 2, - 1
        do il = 1,ilgg
          if (l < lmag(il) .and. l >= (lcl(il) + 1) .and. iskip(il) == 0) then
             qct(il,l) = qct(il,l + 1)
             dct(il,l) = dct(il,l + 1)
             hct(il,l) = hct(il,l + 1)
             do n = 1,ntra_phs
                xct(il,l,n) = xct(il,l + 1,n)
             end do ! loop 660
             do n = 1,ntra_cnv
                xcta(il,l,n) = xcta(il,l + 1,n)
             end do
          end if
        end do
     end do
  else
     do l = ilevm,msgg + 2, - 1
        do il = 1,ilgg
          if (l < lmag(il) .and. iskip(il) == 0) then
             qct(il,l) = qc(il,l)
             hct(il,l) = hmnc(il,l)
             dct(il,l) = hmnc(il,l)-hv*qc(il,l)       
          end if
          if (l < lmag(il) .and. l >= (lcl(il) + 1) .and. iskip(il) == 0) then
             mfrat = (zf(il,l+1) / zf(il,l))**(1./3.)
             do n = 1,ntra_phs
                xct(il,l,n) = xct(il,l + 1,n)*mfrat+xg(il,l,n)*(1.-mfrat)
             end do ! loop 660
             do n = 1,ntra_cnv
                xcta(il,l,n) = xcta(il,l + 1,n)*mfrat+xga(il,l,n)*(1.-mfrat)
             end do
          end if
        end do
     end do
  end if
  !
  !     * density of dry air.
  !
  do l = ilev,msgg + 2, - 1
    do il = 1,ilgg
      if (l <= (lcl(il) + 1) .and. iskip(il) == 0) then
        rgasd = rgas/(1. + qf(il,l))
        rhoa(il,l) = 100. * pfg(il,l)/(rgasd * tfe(il,l))
      end if
    end do
  end do ! loop 690
  !
  !     * cloud budgets for mass and all other conserved properties.
  !
  call scprp8(mc,hmnc,qc,hmnf,qf,xf,zfg,tg,hmng,qg,xg, &
              zg,pg,dg,ilev,ilevm,ilgg,msgg,ntra_phs,adef, &
              ntra_cnv,inh3,ihno3,io3,ico2,lcl,lmag,ltm, &
              lnb,qstc,pfg,auto,ru,rua, &
              hv,grav,cpres,eps1,eps2,a,b,&
              buoy,tdry,tfe,wc,tstar,dz,tc,hct,qct,qlct, &
              xct,neqp,xcta,xga,sc,rhoa,rgas,tvfa,ap_vmasfc, &
              iso2_phs,iso4_phs,ihpo_phs,issa_phs,issc_phs,rufac, &
              irnpos_phs, &
              iskip,dct,dzo,dt,qlwc,scdng,phsrox,switch_pla,switch_gas_chem, &
              scheme_shallow_conv)
  !
  !     * define shallow cloud fraction.
  !
  do l = 1, ilev
     do il = 1,ilgg
        scdn(ishall(il),l) = scdng(il, l)
     end do   
  end do
  !
  if (lsvchem) then
     do l = 1, ilev
        do il = 1,ilgg
           phsrow(ishall(il),l) = phsrox(il, l)
        end do   
     end do
  end if
  !
  !     * limit cloud base mass flux to its theoretical maximum value.
  !
  do l = msgg + 2,ilev
    do il = 1,ilgg
      if (l <= lmag(il) .and. l >= lnb(il) .and. iskip(il) == 0) then
        aptmp = min( dp(il,l)/dsr(il,l),dp(il,l - 1)/dsr(il,l - 1) )
        mbg(il) = min( mbg(il),asec/(mc(il,l) * grav) &
                  * (aptmp/dt - mct(ishall(il),l)) )
        mbg(il) = max(mbg(il),zero)
      end if
    end do
  end do ! loop 700
  !
  xsrc = 0.0
  xsnk = 0.0
  call tdcal6(dqdtg,dtdtg,dxdtg,qg,xg,qfo,xfo,zg,dct,dsng, &
              dsnfo,zfo,pg,pfo,dp,dz,dzo,qct,xct,mc, &
              sclfg,tfe,mbg,lmag,lcl,lnb,iskip, &
              ilev,ilevm,ilgg,msgg,msg,ntra_phs, &
              cpres,hv,grav,dsr,wc,sc,ru, &
              auto,qlct,rhoa,pcpg,dt,xsrcg,xsnkg)
  
  dqdt(1:ilgg, 1:ilev)        = dqdtg(1:ilgg, 1:ilev)
  dtdt(1:ilgg, 1:ilev)        = dtdtg(1:ilgg, 1:ilev)
  xsnk(:, :) = 0.0
  do n = 1, ntra_phs
     nn = itx_phs(n) 
     dxdt(1:ilgg, 1:ilev, nn) = dxdtg(1:ilgg, 1:ilev, n)
     xsrc(1:ilgg, nn)         = xsrcg(1:ilgg, n)
     xsnk(1:ilgg, nn)         = xsnkg(1:ilgg, n)
  end do
  !
  !     * Precipitation.
  !
  do il = 1,ilgg
     pcp(ishall(il)) = pcp(ishall(il)) + pcpg(il)
  end do
  !
  !     * fluxes of total water mixing ratio and liquid water static energy
  !     * at cloud base. positive sign for upward fluxes.
  !

  if (trim(scheme_shallow_conv) == "VSM") then 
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
  do l = msgg + 2,ilevm
    do il = 1,ilgg
      if (iskip(il) == 0. .and. l <= lcl(il) .and. l >= (lnb(il) - 1) ) then
        sclf(ishall(il),l) = sclfg(il, l)
        slwc(ishall(il),l) = sclfg(il,l) * .5 * (qlwc(il,l) + qlwc(il,l + 1))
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
    do il = 1,ilgg
      if (iskip(il) == 0) then
        !
        ! * get maximum cloud cover and precipitation.
        !
        do l = msg + 2,ilev
          if (l <= (lcl(il) + 1) .and. l >= lnb(il) ) then
            if (l <= lcl(il)) then
              smct(ishall(il),l) = mbg(il) * mc(il,l)
            end if
          end if
        end do ! loop 730
        !
        ! * cloud base and cloud top.
        !
        bcsrow(ishall(il)) = 100. * pfg(il,lcl(il) + 1)
        tcsrow(ishall(il)) = 100. * pfg(il,lnb(il) - 1)
        !
        cscbrol(ishall(il)) = 1.0
      end if
    end do ! loop 740
  end if

  no_shallow_conv = .false.
  !
  return

  contains
  !
  !     * internal functions.
  !
  real function zintp(arg1, arg2, arg3)
    implicit none

    real, intent(in) :: arg1
    real, intent(in) :: arg2
    real, intent(in) :: arg3

    zintp = arg3 * arg1 + (1. - arg3) * arg2

    return
  end function zintp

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


