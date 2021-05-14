!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      subroutine cond11(xrow,th,qv,rh,zclf,zcdn,dshj,shj,shtj,                &
                        zrfl,zsfl,pressg,qlwc,                                &
                        qiwc,tf,dqldt,zfevap,zmratep,zfsnow,zmlwc,            &
                        clrfr,zfrain,cvar,cvdu,cvsg,pblt,qc,rhc,              &
                        clrfs,zfsubl,qcwvar,xlmtke,svartke,                   &
                        almc,almx,ztmst,ntrac,ilg,il1,il2,ilev,lev,levs,      &
                        ipam,isavls,ilwc,iiwc,iso4,issa,issc,icosp,itke,      &
                        rmixrol,smixrol,rrefrol,srefrol,                      &
                        aggrol,autrol,cndrol,deprol,                          &
                        evprol,frhrol,frkrol,frsrol,                          &
                        mltirol,mltsrol,raclrol,rainrol,                      &
                        sacirol,saclrol,snowrol,subrol,sedirol,               &
                        qtnc,hmnnc)
  !
  !     * aug 27/2020 - m.lazare/      new version supporting tke (xlmtke and
  !     *               n.mcfarlane.   svartke added, along with itke switch).
  !     *                              note: for this initial version, svartke is
  !     *                                    not defined!       !
  !     * feb 25/2015 - m.lazare/      new version for gcm18:
  !     *               k.vonsalzen:   - comment-out lower bound on total
  !     *                                water (don't think we need it
  !     *                                any more due to implemented
  !     *                                improvements and bugfixes else where).
  !     *                              - modifications to autoconversion
  !     *                                and ice crystal fall velocity for
  !     *                                both bulk and pla aerosols.
  !     *                              - removed unused zcr.
  !     *                              - removed unused gcrow.
  !     *                              - zrfl and zsfl now output in
  !     *                                proper mks units, so no conversion
  !     *                                done at end (loop 721 removed).
  !     * nov 14/2013 - m.lazare.      previous version cond10 for gcm17:
  !     *                              - uice lowered from 5000. to 4000.
  !     *                              - autoconversion efficiency for
  !     *                                pla lowered from 1.00 to 0.65.
  !     * jul 31/2013 - m.lazare.      cosmetic changes (since qtn>=0. in
  !     *                              our tests) to:
  !     *                              - print out warning if qtn<0 before
  !     *                                calling statcld5, then limit
  !     *                                it to be non-negative.
  !     *                              - pass in lvl and icall to statcld5
  !     *                                to aid in future debugging.
  !     *                              - correct calculation of qtnc,hmnnc
  !     *                                for diagnostic "ISAVLS" calculations.
  !     * jun 26/2013 - k.vonsalzen/   new version for gcm17:
  !     *               m.lazare/      - implement support for new pam
  !     *               j.cole.          option (ipam passed in).
  !     *                              - no statcld above 10 mbs in order
  !     *                                to prevent spurious crashes.
  !     *                              - tuning of uice from 4000. to 5000.
  !     *                              - revised call to new statcld5.
  !     *                              - calculate and save extra cloud
  !     *                                microphysics field, sedirol
  !     *                                (ice crystal sedimentation).
  !     *                              - revised second indirect effect
  !     *                                implemented for pam.
  !     *                              - pass {rain,snow} to physics
  !     *                                separately, instead of total.
  !     *                              - mcica integer :: switch removed
  !     *                                (since always is true).
  !     * apr 29/2012 - k.vonsalzen/   previous version cond9 for gcm16:
  !     *                m.lazare/     - zrnft,zclrr,zclfr,zsnft,zclrs,
  !     *                j.cole.         zclfs initialized in loop 202
  !     *                                instead of 2d loop 201.
  !     *                              - tuning changes for fcaut
  !     *                                (2.5 instead of 1.3) and uice
  !     *                                (4000 instead of 6000).
  !     *                              - calls new statcld4 instead of
  !     *                                statcld3.
  !     *                              - revised calculation of rh
  !     *                                using saturation vapour pressure
  !     *                                instead of saturation specific
  !     *                                humidity.
  !     *                              - provide the gridbox mean snow
  !     *                                and rain mixing ratio to cosp.
  !     *                              - statistical cloud scheme only
  !     *                                called for l>lev1 (defined in rad
  !     *                                and passed in itoplw common block)
  !     *                                and est<1.01*p.
  !     * apr 21/2010 - k.vonsalzen/   previous version cond8 for gcm15i:
  !     *               m.lazare/      - add diagnostic arrays {rmixrol,
  !     *               j.cole.          smixrol,rrefrol,srefrol} for
  !     *                                extra diagnostic output arrays
  !     *                                under control of "ICOSP".
  !     *                              - slight tweak to indirect effect
  !     *                                for better aerosol forcing (pcdnc).
  !     * feb 17/2009 - k.vonsalzen/   previous version cond7 for gcm15h:
  !     *               m.lazare.      - bugfix to define zmratep,zmlwc
  !     *                                in proper portion of code.
  !     *                              - "REMOVAL" of second indirect
  !     *                                effect by setting constant
  !     *                                cloud droplet density in
  !     *                                autoconversion.
  !     *                              - set accretion factor to unity
  !     *                                and tuning of autoconversion
  !     *                                factor to give good budgets (for
  !     *                                mcica).
  !     *                              - revised cloud droplet density
  !     *                                (pcdnc) calculation, consistent
  !     *                                with shallow convection.
  !     * dec 20/2007 - k.vonsalzen/   previous version cond6 for gcm15g:
  !     *               m.lazare.      - switch "MCICA" passed in and used
  !     *                                to define factor in front of
  !     *                                autoconversion and autocorrelation
  !     *                                (larger for mcica).
  !     *                              - many bugfixes, such as in evaporation
  !     *                                of rain and sublimation of snow, to
  !     *                                properly conserve.
  !     *                              - use the roeckel water vapour
  !     *                                probability curve.
  !     *                              - calls new statcld3.
  !     *                              - uses clear-sky and all-sky mixing
  !     *                                lengths (almc and almx, respectively)
  !     *                                to define a consistent total
  !     *                                mixing length (almix) passed to
  !     *                                statcld3.
  !     *                              - passes in adelt=2.*delt from physics
  !     *                                as ztmst which is used throughout
  !     *                                routine in place of hard-coded 2.*delt.
  !     *                              - now defines {qlwc,qiwc} at the end
  !     *                                of the routine instead of at the
  !     *                                beginning, for subsequent use in the
  !     *                                physics.
  !     * mar 27/2007 - m.lazare/      previous final version cond5 for gcm15f.
  !     * jan 15/2007 - k.vonsalzen.   - uice increased from 2000 to 4000.
  !     *                              - modified call to statcld2, in
  !     *                                conjunction with changes to add
  !     *                                "QCWVAR".
  !     *                              - initialize zsaut,zsaci,frstemp
  !     *                                for "XTRALS" option.
  !     * nov 28/2006 - m.lazare.      new enhancements based on gcm15e.2:
  !     *                              - correct calculation of clear-sky
  !     *                                relative humidity.
  !     *                              - correct large-scale budgets
  !     *                                (%df xtrals").
  !     * jun 19/2006 - m.lazare.      new version for gcm15f:
  !     *                              - use variable instead of
  !     *                                constant in intrinsics such as "MAX",
  !     *                                so that can compile in 32-bit mode
  !     *                                with real(8).
  !     *                              - unused "EPSICE" common block
  !     *                                removed.
  !     *                              - work arrays now local.
  !     *                              - calls new version statcld2.
  !     *                              - define almix,dhldz,drwdz,rrl,cpm
  !     *                                outside of conditional test on
  !     *                                ES<P, TO AVOID NAN'S ENTERING
  !     *                                statcld.
  !     * may 06/2006 - k.vonsalzen/   previous version cond4 for gcm15e:
  !     *               m.lazare.    - use subroutine statcld to perform
  !     *                              unravelling and statistical cloud
  !     *                              calculations.
  !     *                            - define esat over complete vertical
  !     *                              domain (special handling for es>p)
  !     *                              so that can remove if conditions
  !     *                              on chtop passed from physics (no
  !     *                              LONGER NEEDED) AND DON'T REQUIRE
  !     *                              "MTOP".
  !     *                            - cleanup to remove all old unnecessary
  !     *                              arrays.
  !     *                            - include calculation of clear-sky
  !     *                              relative humidity (rhc) and specific
  !     *                              humidity (qc) which evolve from
  !     *                              clear-sky saturation specific
  !     *                              humidity passed out from statistical
  !     *                              cloud scheme (ssh).
  !
  !**** *cond4* - computes large-scale water phase changes and cloud cover.
  !
  !     subject.
  !     --------
  !
  !          this routine computes the physical tendencies of the four
  !     prognostic variables t, q, and xl, xi  due to water phase
  !     changes (condensation, evaporation of falling precipitation in
  !     unsaturated layers and melting or freezing of the falling water)
  !     and precipitaion formation (autoconversion and accretion in the
  !     warm phase and aggregation and accretion in the cold phase).
  !
  !     rain, snowfall, surface fluxes, cloud water and cloud cover
  !     later to be used for soil processes and radiation are stored.
  !
  !**   interface.
  !     ----------
  !
  !     *call* *cond*
  !
  !     input arguments.
  !     ----- ----------
  !  - 2d
  !  qv     : specific humidity
  !  th     : temperature
  !  xrow(x,x,ilwc)    : cloud water (kg/kg)
  !  xrow(x,x,iiwc)    : cloud ice   (kg/kg)
  !  shj    : sigma levels
  !
  !  pressg  : surface pressure
  !  pcp   : stratiform precipitaion
  !
  !
  !     references.
  !     ----------
  !
  !     lohmann and roeckner, 1995: mpi-report no. 179
  !     levkov et al., 1992: beitr. phys. atmos. 35-58. (ice phase)
  !     beheng, 1994: atmos. res. 193-206.              (warm phase)
  !     echam3/4-description, 1992: mpi-report no. 93   (cloud cover,
  !                   condensation,evaporation)
  !
  !     author.
  !     -------
  !     u.lohmann     mpi-hamburg  1995
  !
  !     modifications.
  !
  use phys_parm_defs, only : ap_uicefac, &
                             ap_facaut, &
                             ap_facacc, &
                             ap_cdnc_fac, &
                             ap_cdnc_exp, &
                             ap_cdnc_scale
  implicit none
  real :: a
  real :: a19
  real :: aaaa
  real :: acor
  real :: adfun
  real :: aexpf
  real :: afun
  real :: ai
  real :: akr
  real :: alambr
  real :: alpha
  real :: api
  real :: apk
  real :: aqhat
  real :: aqhat1
  real :: aqhat2
  real :: ascl
  real :: asq
  real :: asum
  real :: aterm1
  real :: aterm2
  real :: aterm3
  real :: aterm4
  real :: aw
  real :: b
  real :: bbbb
  real :: beta6
  real :: bi
  real :: bw
  real :: cccc
  real :: cddfix
  real :: cfac4c
  real :: clambs
  real :: coacc
  real :: coaut
  real :: coeff
  real :: cotmp1
  real :: cotmp2
  real :: cp
  real :: cpres
  real :: cpresv
  real :: csigma
  real :: cso4
  real :: daylnt
  real :: dqhdq
  real :: dsr
  real :: dst
  real :: dz
  real :: ep
  real :: eps1
  real :: eps2
  real :: epslim
  real :: esat
  real :: est
  real :: estref
  real :: etmp
  real :: ev
  real :: expm1
  real :: fa
  real :: faacc
  real :: faaut
  real :: facacc
  real :: facaut
  real :: facautn
  real :: fact
  real :: facte
  real :: fb
  real :: fracw
  real :: frktemp
  real :: frstemp
  real :: grav
  real :: hs
  real :: hv
  integer :: i2ndie
  integer :: icall
  integer, intent(inout) :: icosp
  integer, intent(inout) :: itke
  integer :: icvsg
  integer, intent(inout) :: iiwc  !< Tracer index for cloud ice water \f$[unitless]\f$
  integer :: il
  integer, intent(inout) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer :: ilevm
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(inout) :: ilwc  !< Tracer index for cloud liquid water \f$[unitless]\f$
  integer, intent(inout) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  integer, intent(inout) :: isavls  !< Switch to save extra cloud microphysic diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$
  integer, intent(inout) :: iso4
  integer, intent(inout) :: issa  !< Tracer index for sea salt (accumulation mode) \f$[unitless]\f$
  integer, intent(inout) :: issc  !< Tracer index for sea salt (coarse mode) \f$[unitless]\f$
  integer :: isubg
  integer :: itotevp
  integer :: itotsub
  integer :: jk
  integer :: jkp
  integer :: l
  integer, intent(inout) :: lev  !< Number of vertical layer interfaces plus 1 \f$[unitless]\f$
  integer :: lev1
  integer, intent(inout) :: levs  !< Number of moisture levels in the vertical \f$[unitless]\f$
  integer :: msg
  integer :: nex
  integer, intent(inout) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  real :: one
  real :: pcdnc
  real :: pi
  real :: pref
  real :: psi
  real :: qcwi
  real :: qcwl
  real :: qcwx
  real :: qr
  real :: qsi
  real :: qsw
  real :: r6
  real :: r6c
  real :: rayon
  real :: rgas
  real :: rgasv
  real :: rgoasq
  real :: rgocp
  real :: rhci
  real :: rhcw
  real :: rhodz
  real :: rhoh2o
  real :: rhosno
  real :: ri1
  real :: ri2
  real :: ri3
  real :: rnzeros
  real :: rog
  real :: rrlx
  real :: rvol
  real :: rvord
  real :: rw1
  real :: rw2
  real :: rw3
  real :: sce
  real :: slp
  real :: so4mass
  real :: ssamass
  real :: sscmass
  real :: susati
  real :: susatw
  real :: t1s
  real :: t2s
  real :: tfrez
  real :: therco
  real :: ttt
  real :: tww
  real :: tx
  real :: uice
  real :: uicefac
  real :: uuu
  real :: wcfac
  real :: wcmin
  real :: ww
  real :: xsum
  real :: yfr
  real :: zast
  real :: zbst
  real :: zc1
  real :: zcdnmin
  real :: zcgamma
  real :: zcloia
  real :: zcnd
  real :: zcoleff
  real :: zcons
  real :: zcons2
  real :: zcp
  real :: zcsaut
  real :: zcxu
  real :: zdep
  real :: zdt
  real :: zdt2
  real :: zdv
  real :: zdxicor
  real :: zdxlcor
  real :: zeac
  real :: zepclc
  real :: zero
  real :: zf1
  real :: zka
  real :: zlams
  real :: zlfdcp
  real :: zlsdcp
  real :: zlv
  real :: zlvdcp
  real :: zmeltp2
  real :: zn0f
  real :: zn0s
  real :: znu
  real :: znzeros
  real :: zplim
  real :: zqest
  real :: zqest1
  real :: zqest2
  real :: zqrho0
  real :: zqte
  real :: zqtmst
  real :: zradl
  real :: zrflnl
  real :: zrflnl_max
  real :: zrho0
  real :: zrhoi
  real :: zrhsc
  real :: zri
  real :: zrieff0
  real :: zrih0
  real :: zrimin
  real :: zrs
  real :: zrt
  real :: zsatsc
  real :: zsec
  real :: zsec2
  real :: zsecfrl
  real :: zsflnl
  real :: zsnmlt
  real :: zsr
  real :: zss
  real :: zthomi
  real, intent(inout) :: ztmst
  real :: ztte
  real :: zxibic
  real :: zxima
  real :: zxiold
  real :: zxite
  real :: zxlma
  real :: zxlold
  real :: zxlte
  real :: zxrp1
  real :: zxsec
  real :: zxsp1
  real :: zzdrr
  real :: zzdrs
  real :: zzepr
  real :: zzepr1
  real :: zzeps
  !
  !     * arrays shared with physics.
  !
  real, intent(inout), dimension(ilg,lev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qv !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: rh !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zclf !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zcdn !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: tf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,lev) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(inout), dimension(ilg) :: zrfl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: zsfl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(inout), dimension(ilg,ilev) :: qlwc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qiwc !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ilev) :: dqldt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zfevap !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zmratep !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zfsnow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zmlwc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: rhc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: cvar !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: almx !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: almc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: cvdu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: cvsg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qcwvar !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: xlmtke  !<variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: svartke !<variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: clrfr !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zfrain !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: clrfs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zfsubl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pblt !< Variable description\f$[units]\f$

  !
  !     * diagnostic output arrays, under control of "ISAVLS".
  !
  real, intent(inout), dimension(ilg,ilev) :: aggrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: autrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: cndrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: deprol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: evprol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: frhrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: frkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: frsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: mltirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: mltsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: raclrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: rainrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: sacirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: saclrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: snowrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: subrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: sedirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: hmnnc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qtnc !< Variable description\f$[units]\f$

  !
  !     * diagnostic output arrays, under control of "ICOSP".
  !
  real, dimension(ilg,ilev), intent(out) :: rmixrol !< Rain mixing ratio (kg/kg)\f$[units]\f$
  real, dimension(ilg,ilev), intent(out) :: smixrol !< Snow mixing ratio (kg/kg)\f$[units]\f$
  real, dimension(ilg,ilev), intent(out) :: rrefrol !< Effective raindrop size (meters)\f$[units]\f$
  real, dimension(ilg,ilev), intent(out) :: srefrol !< Effective snow particle size (meters)\f$[units]\f$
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
  !     * internal work arrays.
  !
  real  ,  dimension(ilg,ilev)  :: zcraut
  real  ,  dimension(ilg,ilev)  :: zfrac
  real  ,  dimension(ilg,ilev)  :: zxib
  real  ,  dimension(ilg,ilev)  :: z
  real  ,  dimension(ilg,ilev)  :: p
  real  ,  dimension(ilg,ilev)  :: hmnn
  real  ,  dimension(ilg,ilev)  :: qtn
  real  ,  dimension(ilg) :: zdp
  real  ,  dimension(ilg) :: zevp
  real  ,  dimension(ilg) :: zfrl
  real  ,  dimension(ilg) :: zimlt
  real  ,  dimension(ilg) :: zsmlt
  real  ,  dimension(ilg) :: zsacl
  real  ,  dimension(ilg) :: zrpr
  real  ,  dimension(ilg) :: zspr
  real  ,  dimension(ilg) :: zsub
  real  ,  dimension(ilg) :: zxlb
  real  ,  dimension(ilg) :: zrfln
  real  ,  dimension(ilg) :: zsfln
  real  ,  dimension(ilg) :: zqnl
  real  ,  dimension(ilg) :: ztfall
  real  ,  dimension(ilg) :: zfallo
  real  ,  dimension(ilg) :: zfalli
  real  ,  dimension(ilg) :: zsaci
  real  ,  dimension(ilg) :: zsaut
  real  ,  dimension(ilg) :: qcw
  real  ,  dimension(ilg) :: ssh
  real  ,  dimension(ilg) :: rrl
  real  ,  dimension(ilg) :: cpm
  real  ,  dimension(ilg) :: almix
  real  ,  dimension(ilg) :: dhldz
  real  ,  dimension(ilg) :: drwdz
  real  ,  dimension(ilg) :: pmbs
  real  ,  dimension(ilg) :: flagest
  real  ,  dimension(ilg) :: rat
  real  ,  dimension(ilg) :: vtr
  real  ,  dimension(ilg) :: zrnft
  real  ,  dimension(ilg) :: zsnft
  real  ,  dimension(ilg) :: zclrr
  real  ,  dimension(ilg) :: zclrs
  real  ,  dimension(ilg) :: zclfr
  real  ,  dimension(ilg) :: zclfs
  real  ,  dimension(ilg) :: zclfrm
  real  ,  dimension(ilg) :: zclfsm
  real  ,  dimension(ilg) :: zrclr
  real  ,  dimension(ilg) :: zsclr
  !
  logical :: lo
  logical :: lo1
  logical :: lo2
  common /htcp/   t1s,t2s,ai,bi,aw,bw,slp
  common /params/ ww,tww,rayon,asq,grav,rgas,rgocp,rgoasq,cpres
  common /params/ rgasv,cpresv
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt
  common /eps   / a,b,eps1,eps2
  !
  !     * there must be no cloud within first "LEV1" layers for radiation
  !     * to work properly. this is defined in the "TOPLW" subroutine
  !     * called at the beginning of the model.
  !
  common /itoplw/ lev1
  !
  !     * parameters used in new saturation vapour pressure formulation.
  !
  common /estwi/ rw1,rw2,rw3,ri1,ri2,ri3

  !     * b) computes the ratio of latent heat of vaporization of
  !     *    water or ice to the specific heat of air at constant
  !     *    pressure cp.
  real :: esi
  real :: esw
  real :: htvocp
  real :: ti
  real :: tw
  tw(ttt)     = aw - bw * ttt
  ti(ttt)     = ai - bi * ttt
  htvocp(ttt,uuu) = uuu * tw(ttt) + (1. - uuu) * ti(ttt)

  !     * c) computes the saturation vapour pressure over water or ice.
  !
  esw(ttt)    = exp(rw1 + rw2/ttt) * ttt ** rw3
  esi(ttt)    = exp(ri1 + ri2/ttt) * ttt ** ri3
  !     esteff(ttt,uuu) = (1.-uuu)*esw(ttt) + uuu*esi(ttt)
  !
  data zero,one /0., 1./
  data zrimin,zrflnl_max/1.e-5, 0.028/
  !=======================================================================
  !
  !*    security parameters.
  !     --------------------
  !
  zsec = 1.e-9
  zsecfrl = 1.e-7
  zepclc = 1.e-2
  !
  !*    computational constants.
  !     ------------- ----------
  !
  !         1. input
  !
  !     * xu and randall constants (commented-out ones are their
  !     * original values !).
  !
  zcgamma = - 0.49
  zcxu = 100.
  zcp = 0.25
  !
  api = 3.1415926535897
  rhoh2o = 1000.
  !          rhosno ---> bulk density of snow
  rhosno = 100.
  cp = 1004.5
  zmeltp2 = t1s + 2.
  pref = 101325.
  zrt = 0.9
  nex = 4
  zrs = 0.975
  zcloia = 1.0e+02
  zrhsc = 0.4
  zsatsc = 0.8
  zthomi = 238.16
  zn0s = 3.e6
  zrhoi = 500.
  !
  !
  !     * define factors for autoconversion, ice crystal fall velocity,
  !     * accretion and second indirect effect, based on whether pam
  !     * approach is being used or not.
  !
  if (ipam /= 1) then
    i2ndie = 1
    coaut = 3.
    facaut=ap_facaut
    facacc=ap_facacc
    uicefac=ap_uicefac
  else
    i2ndie = 1
    coaut = 3.
    facaut = 2.e+09/1.08e+10
    facacc = 10.
    uicefac = 4200.
  end if

  coacc = 1.15
  cotmp1 = coaut - 2.
  cotmp2 = coacc - 1.
  zcsaut = 50.
  zcdnmin = 1.e6
  zqtmst = 1./ztmst
  zcons2 = 1./(ztmst * grav)
  zeac = 0.7
  wcmin = 0.00001
  epslim = 0.001
  !
  !
  !          sce    ---> schmidt number
  sce = 0.64
  !          znu     ---> kinematic viscosity of air
  znu = 0.1346e-4
  !          therco ---> thermal conductivity of air (at 0 celsius)
  therco = 2.43e-2
  !          psi    ---> water vapor diffusivity
  psi = 0.211e-4
  !          nzeros ---> intercept parameter for snow distribution
  znzeros = 3.0e6
  !          a19    ---> c-parameter in snow fall velocity
  a19 = 4.8361
  fact = 0.4495 * (sce ** 0.33) * ((a19/znu) ** 0.5)
  yfr = 0.50
  expm1 = exp( - 1.)
  facte = 1./eps1 - 1.
  !          rnzeros ---> intercept parameter for rain distribution
  rnzeros = 8.0e6 ! m-4
  !
  !*         2.  quantities needed for
  !*             ---------- ------ ---
  !*                condensation and precipitation calculations.
  !*                ------------ --- ------------- ------------
  !
  !*         2.0     initialize fields.
  !
  do jk = 1,ilev
    do il = il1,il2
      rh     (il,jk) = 0.
      zclf   (il,jk) = 0.
      zfevap (il,jk) = 0.
      zmratep(il,jk) = 0.
      zfsnow (il,jk) = 0.
      zmlwc  (il,jk) = 0.
      zcraut (il,jk) = 1.
      qc     (il,jk) = 0.
      rhc    (il,jk) = 0.
      zfsubl (il,jk) = 0.
      zfrain (il,jk) = 0.
      clrfr  (il,jk) = 0.
      clrfs  (il,jk) = 0.
      if (isavls /= 0) then
        rainrol(il,jk) = 0.
        snowrol(il,jk) = 0.
      end if
    end do
  end do ! loop 201
  !
  do il = il1,il2
    zrfl(il) = 0.
    zsfl(il) = 0.
    zsmlt(il) = 0.
    zrfln(il) = 0.
    zsfln(il) = 0.
    zfalli(il) = 0.
    zfallo(il) = 0.
    zrnft(il) = 0.
    zclrr(il) = 1.
    zclfr(il) = 0.
    zsnft(il) = 0.
    zclrs(il) = 1.
    zclfs(il) = 0.
  end do ! loop 202
  !
  !*         2.1    calculate water/ice fraction.
  !
  msg = ilev - levs
  do jk = ilev,1, - 1
    do il = il1,il2
      p(il,jk)   = shj(il,jk) * pressg(il)
      if (xrow(il,jk + 1,iiwc) > zsecfrl) then
        zfrac(il,jk) = 1./(1. + xrow(il,jk + 1,ilwc)/xrow(il,jk + 1,iiwc))
      else
        if (xrow(il,jk + 1,ilwc) > zsecfrl) then
          zfrac(il,jk) = 0.
        else
          !
          !           * compute the fractional probability of water phase
          !           * existing as a function of temperature (from rockel,
          !           * raschke and weyres, beitr. phys. atmosph., 1991.)
          !
          fracw = merge( 1., &
                  0.0059 + 0.9941 * exp( - 0.003102 * (t1s - th(il,jk)) ** 2), &
                  th(il,jk) >= t1s)
          zfrac(il,jk) = 1. - fracw
        end if
      end if
    end do
  end do ! loop 210
  !
  !     * calculate local height (m) and variance.
  !
  rog = rgas/grav
  do il = il1,il2
    z(il,ilev)     = rog * tf(il,ilev) * log(pressg(il)/p(il,ilev))
  end do ! loop 30
  ilevm = ilev - 1
  !
  do jk = ilevm,1, - 1
    do il = il1,il2
      z(il,jk) = z (il,jk + 1) + rog * tf(il,jk) * log(p(il,jk + 1)/p(il,jk))
    end do
  end do ! loop 40
  !
  dsr = 1.
  csigma = 0.2
  do jk = 1,ilev
    jkp = jk + 1
    do il = il1,il2
      !
      !         * total water mixing ratio and liquid water static energy,
      !         * and dry static energy.
      !
      qcwx = (xrow(il,jkp,ilwc) + xrow(il,jkp,iiwc)) * dsr
      qr = qv(il,jk) * dsr
      qtn(il,jk) = qr + qcwx
      if (qtn(il,jk) <= 0. ) call wrn('COND10', - 1)
      !         qtn(il,jk)=max(qtn(il,jk),0.)
      dst = cpres * th(il,jk) + grav * z(il,jk)
      rrlx = (1. - zfrac(il,jk)) * hv + zfrac(il,jk) * hs
      hmnn(il,jk) = dst - rrlx * qcwx
    end do ! loop 45
  end do ! loop 50
  !
  !     * cloud fraction, evaporation, and condensation from statistical
  !     * cloud scheme.
  !
  icvsg = 1
  isubg = 1
  do jk = 1,ilev
    jkp = jk + 1
    do il = il1,il2
      pmbs(il) = 0.01 * p(il,jk)
      rrl(il) = (1. - zfrac(il,jk)) * hv + zfrac(il,jk) * hs
   cpm(il) = cpres
   !* definition of mixing length for statistical
   !* cloud scheme depends on whether tke is being used or not.
   !
   if(itke == 1) then
      almix(il)=xlmtke(il,jk)
   else if(itke == 0) then
      almix(il)=max(almc(il,jk),almx(il,jk),10.)
   else
      call xit('cond11',-1)
   endif

      if (jk > 1) then
        dz       = z   (il,jk - 1) - z  (il,jk)
        dhldz(il) = (hmnn(il,jk - 1) - hmnn(il,jk))/dz
        drwdz(il) = (qtn (il,jk - 1) - qtn (il,jk))/dz
      else
        dhldz(il) = 0.
        drwdz(il) = 0.
      end if
      !
      tx = th(il,jk)
      est = (1. - zfrac(il,jk)) * esw(tx) + zfrac(il,jk) * esi(tx)
      if (jk > lev1 .and. &
          est < pmbs(il) .and. pmbs(il) >= 10.) then
        flagest(il) = 1.
      else
        flagest(il) = 0.
      end if
    end do ! loop 200
    !
    icall = 1
    call statcld5(qcw,zclf(1,jk),cvar(1,jk),zcraut(1,jk), &
                  qcwvar(1,jk),ssh,cvsg(1,jk),qtn(1,jk), &
                  hmnn(1,jk),zfrac(1,jk),cpm, &
                  pmbs,z(1,jk),rrl,cvdu(1,jk),flagest, &
                  almix,dhldz,drwdz,i2ndie, &
                  grav,ztmst,ilev,ilg,il1,il2,icvsg,isubg, &
                  jk,icall)
    !
    do il = il1,il2
      qcwi = zfrac(il,jk) * qcw(il)/dsr
      qcwl = (1. - zfrac(il,jk)) * qcw(il)/dsr
      !
      !       * condensation and evaporation.
      !
      zcnd = qcwl - xrow(il,jkp,ilwc)
      zdep = qcwi - xrow(il,jkp,iiwc)
      zcnd = max(zcnd, - xrow(il,jkp,ilwc))
      zdep = max(zdep, - xrow(il,jkp,iiwc))
      asum = zcnd + zdep
      ascl = 1.
      if (asum > 0. ) then
        ascl = min(max((qv(il,jk) - zsec)/asum,0.),1.)
      end if
      zlvdcp = htvocp(th(il,jk),1.)
      zlsdcp = htvocp(th(il,jk),0.)
      zcnd = ascl * zcnd
      zdep = ascl * zdep
      !
      !       * update temperature, vapour, and condensate.
      !
      th(il,jk) = th(il,jk) + zcnd * zlvdcp + zdep * zlsdcp
      qv(il,jk) = qv(il,jk) - zcnd - zdep
      xrow(il,jkp,ilwc) = xrow(il,jkp,ilwc) + zcnd
      xrow(il,jkp,iiwc) = xrow(il,jkp,iiwc) + zdep
      if (isavls /= 0) then
        cndrol (il,jk) = zcnd * zqtmst
        deprol (il,jk) = zdep * zqtmst
      end if
      !
      !       * relative humidity for all- and clear-sky. the relative
      !       * humidity is calculated based on the vapour pressure if the
      !       * saturation vapour pressure exceeds the total air pressure,
      !       * i.e. for conditions that do not permit formation of clouds.
      !       * otherwise, the relative humidity is calculated based on
      !       * SPECIFIC HUMIDITY (SEE CHAPTER 4 IN EMANUEL'S TEXTBOOK ON
      !       * convection) in order to permit calculations for clear-sky.
      !
      if (flagest(il) <= 0.) then
        qc(il,jk) = qv(il,jk)
        tx = th(il,jk)
        est = (1. - zfrac(il,jk)) * esw(tx) + zfrac(il,jk) * esi(tx)
        ev = pmbs(il) * qv(il,jk)/((1. - qv(il,jk)) * eps1 + qv(il,jk))
        rhc(il,jk) = min(max(ev/est,0.),1.)
        rh (il,jk) = rhc(il,jk)
      else
        if (zclf(il,jk) < .99) then
          qc (il,jk) = (qv(il,jk) - zclf(il,jk) * ssh(il))/(1. - zclf(il,jk))
          rhc(il,jk) = min(max((qc(il,jk) * (1. + ssh(il) * facte)) &
                       /(ssh(il) * (1. + qc(il,jk) * facte)),0.),1.)
          rh (il,jk) = zclf(il,jk) + (1. - zclf(il,jk)) * rhc(il,jk)
        else
          qc (il,jk) = qv(il,jk)
          rh (il,jk) = 1.
          rhc(il,jk) = rh(il,jk)
        end if
      end if
      !
      !       * diagnose liquid water static energy and total water
      !       * in the clear-sky environment of the cloud.
      !
      qtnc(il,jk) = qc(il,jk) * dsr
      dst = cpres * th(il,jk) + grav * z(il,jk)
      hmnnc(il,jk) = dst
    end do ! loop 220
  end do ! loop 240
  !
  if (ipam /= 1) then
    !
    !       * mass scaling factor. assume that all sulphate aerosol
    !       * is in the form of so4.
    !
    so4mass = 96.058/32.064
    ssamass = 22.990/58.443
    sscmass = 22.990/58.443
    !
    !       * calculate cloud droplet number concentration (in droplets/m**3)
    !       * using semi-empirical parameterization.
    !
    do l = 1,ilev
      do il = il1,il2
        zrho0 = p(il,l)/(rgas * th(il,l))
        cso4 = xrow(il,l + 1,iso4) * so4mass * zrho0 * 1.e+09
        pcdnc=ap_cdnc_fac*cso4**ap_cdnc_exp
        pcdnc=pcdnc*ap_cdnc_scale
        zcdn(il,l) = max(1.e+06 * pcdnc,zcdnmin)
      end do
    end do ! loop 300
  end if
  !
  !     * sedimentation of ice crystals.
  !
  do jk = lev1,ilev
    jkp = jk + 1
    do il = il1,il2
      !
      !         * density of wet air and layer depth.
      !
      zrho0 = p(il,jk)/(rgas * th(il,jk))
      dz = log(shtj(il,jk + 1)/shtj(il,jk)) * rgas * th(il,jk)/grav
      !
      !         * in-cloud ice content for equivilent radius
      !         * calculation (kept as scalar to avoid unnecessary
      !         * memory movement !)
      !
      zxibic = xrow(il,jkp,iiwc)
      if (zclf(il,jk) > zepclc .and. xrow(il,jkp,iiwc) > zsec) &
          zxibic = xrow(il,jkp,iiwc)/zclf(il,jk)
      !
      !         * ice particle size.
      !
      wcfac = max(zxibic * zrho0 * 1000.,wcmin)
      zrieff0 = 83.8 * wcfac ** 0.216
      zrih0 = - 2261.236 + sqrt(5113188.044 + 2809. * zrieff0 ** 3)
      zri = max(zrimin,1.e-6 * zrih0 ** (1./3.))
      !
      !         * terminal fall velocity.
      !
      uice = uicefac * 2. * zri * (1.3/zrho0) ** 0.35 * zrho0
      !
      !         * ice tendency from falling of ice.
      !
      zfallo(il) = zfalli(il)
      zfalli(il) = min(uice,.99 * dz/ztmst) * xrow(il,jkp,iiwc) * zrho0
      if (jk == ilev) zfalli(il) = 0.  ! ensure zero flux at surface
      ztfall(il) = grav * (zfallo(il) - zfalli(il)) &
                   /(dshj(il,jk) * pressg(il))
      !
      !         * update ice mixing ratio.
      !
      xrow(il,jkp,iiwc) = xrow(il,jkp,iiwc) + ztfall(il) * ztmst
      if (isavls /= 0) then
        sedirol(il,jk) = ztfall(il)
      end if
    end do
  end do
  !
  do jk = lev1,ilev
    jkp = jk + 1
    zsr = 0.
    zss = 0.
    do il = il1,il2
      zlvdcp = htvocp(th(il,jk),one)
      zlsdcp = htvocp(th(il,jk),zero)
      zlfdcp = zlsdcp - zlvdcp
      zfrl(il) = 0.
      zrpr(il) = 0.
      zspr(il) = 0.
      zimlt(il) = 0.
      zsacl(il) = 0.
      zsaut(il) = 0.
      zsaci(il) = 0.
      rat(il) = 1.
      !
      !     * rain area fraction from maximum/random cloud overlap assumption.
      !     * only clouds that are subject to warm rain processes are
      !     * considered.
      !
      zclfrm(il) = zclfr(il)
      if (zrfln(il) > 1.e-20) then
        zclfr(il) = zclf(il,jk)
      else
        zclfr(il) = 0.
      end if
      if (zclfrm(il) < 1. ) then
        zclrr(il) = zclrr(il) * (1. - max(zclfr(il),zclfrm(il))) &
                    /(1. - zclfrm(il))
      end if
      zrnft(il) = 1. - zclrr(il)
      !
      !      * fraction of grid cell for which clear-sky is affected by rain.
      !
      zrclr(il) = min(max(zrnft(il) - zclfr(il),0.),1.)
      !
      !     * snow area fraction from maximum/random cloud overlap assumption.
      !     * only clouds that are affected by snow are considered.
      !
      zclfsm(il) = zclfs(il)
      if (zsfln(il) > 1.e-20) then
        zclfs(il) = zclf(il,jk)
      else
        zclfs(il) = 0.
      end if
      if (zclfsm(il) < 1. ) then
        zclrs(il) = zclrs(il) * (1. - max(zclfs(il),zclfsm(il))) &
                    /(1. - zclfsm(il))
      end if
      zsnft(il) = 1. - zclrs(il)
      !
      !      * fraction of grid cell for which clear-sky is affected by snow.
      !
      zsclr(il) = min(max(zsnft(il) - zclfs(il),0.),1.)
      !
      !*       3.0    calculation of cloud water and cloud ice in the
      !*              cloudy and cloud free part of the grid box for t-1
      !
      zxlb(il) = xrow(il,jk + 1,ilwc)
      zxib(il,jk) = xrow(il,jk + 1,iiwc)

      zxlma = zxlb(il)
      zxima = zxib(il,jk)
      zqnl(il) = zcdn(il,jk)

      if (zclf(il,jk) > zepclc .and. xrow(il,jk + 1,ilwc) > zsec) then
        zxlb(il) = xrow(il,jk + 1,ilwc)/zclf(il,jk)
        zxlma = 0.
      end if
      if (zclf(il,jk) > zepclc .and. xrow(il,jk + 1,iiwc) > zsec) then
        zxib(il,jk) = xrow(il,jk + 1,iiwc)/zclf(il,jk)
        zxima = 0.
      end if
      !
      !*       3.1    melting of incoming snow and
      !
      zdp(il) = dshj(il,jk) * pressg(il)
      zcons = zcons2 * zdp(il)/zlfdcp
      zsnmlt = min(zsfl(il),zcons * max(zero,(th(il,jk) - zmeltp2)))
      zsmlt(il) = zsmlt(il) + zsnmlt
      zrfln(il) = zrfl(il) + zsnmlt
      zsfln(il) = max(zsfl(il) - zsnmlt,zero)
      zdt = - zsnmlt/zcons
      th(il,jk) = th(il,jk) + zdt
      if (isavls /= 0) then
        mltsrol(il,jk) = zsnmlt * grav/zdp(il)
      end if
      !
      !*       3.2    instantenous melting of cloud ice and
      !
      if (th(il,jk) >= t1s) then
        zimlt(il) = zxib(il,jk) * zclf(il,jk)
        th(il,jk) = th(il,jk) - zlfdcp * zimlt(il)
        zxlb(il) = zxlb(il) + zxib(il,jk)
        zxib(il,jk) = 0.
        if (isavls /= 0) then
          mltirol(il,jk) = zimlt(il) * zqtmst
        end if
      end if
      !
      !*       3.3    instantenous freezing of cloud water
      !
      if (th(il,jk) <= zthomi) then
        zimlt(il) = - zxlb(il) * zclf(il,jk)
        th(il,jk) = th(il,jk) - zlfdcp * zimlt(il)
        zxib(il,jk) = zxib(il,jk) + zxlb(il)
        zxlb(il) = 0.
        if (isavls /= 0) then
          frhrol (il,jk) = - zimlt(il) * zqtmst
        end if
      end if
      zxlb(il) = zxlb(il) + (1. - zfrac(il,jk)) * dqldt(il,jk)
      zxib(il,jk) = zxib(il,jk) + zfrac(il,jk) * dqldt(il,jk)
      !
      !*       3.6    freezing of cloud water between 238 and 273 k
      !
      zrho0 = p(il,jk)/(rgas * th(il,jk))
      lo = zxlb(il) * zclf(il,jk) >= zsec &
           .and. th(il,jk) < t1s .and. th(il,jk) > zthomi
      if (lo) then
        zfrl(il) = 100. * (exp(0.66 * (t1s - th(il,jk))) - 1.) * &
                   zrho0 * 0.001/zqnl(il) * ztmst
        !******************************************************************
        !      * note that the following expression is essentially
        !      * bounding zfrl so that it approaches zxlb as it gets
        !      * BIG ENOUGH (IE DOESN'T REMOVE MORE THAN ZXLB).
        !      * we probably should replace this by the exponential
        !      * expression used else where (to test?)
        !
        !*******************************************************************
        zfrl(il) = zfrl(il) * zxlb(il) * zxlb(il)/(1. + zfrl(il) * zxlb(il))
        if (isavls /= 0) then
          frktemp = zfrl(il) * zqtmst
        end if
        zradl = (0.75 * zxlb(il) * zrho0/(api * rhoh2o * zqnl(il))) ** (1./3.)
        zf1 = 4. * api * zradl * zqnl(il) * 2.e5 * (270.16 - th(il,jk))/zrho0
        zf1 = max(zero,zf1)
        zfrl(il) = zfrl(il) + ztmst * 1.4e-20 * zf1
        zfrl(il) = max(zero,min(zfrl(il),zxlb(il)))
        zxlb(il) = zxlb(il) - zfrl(il)
        zxib(il,jk) = zxib(il,jk) + zfrl(il)
        zfrl(il) = zclf(il,jk) * zfrl(il)
        zxlb(il) = max(zxlb(il),zero)
        if (isavls /= 0) then
          frstemp = 1.4e-20 * zf1
          xsum = zclf(il,jk) * (frktemp + frstemp) * ztmst
          if (xsum > 0. ) then
            frkrol(il,jk) = frktemp * (zfrl(il)/xsum) * zclf(il,jk)
            frsrol(il,jk) = frstemp * (zfrl(il)/xsum) * zclf(il,jk)
          end if
        end if
      end if
      !
      !     * new temperature and moisture.
      !
      zlvdcp = htvocp(th(il,jk),one)
      zlsdcp = htvocp(th(il,jk),zero)
      zlfdcp = zlsdcp - zlvdcp
      th(il,jk) = th(il,jk) + zlfdcp * zfrl(il)
    end do ! loop 410
    !
    !*       4.  cloud physics and precipitation fluxes.
    !            ----- ------- --- ------------- ------
    !
    do il = il1,il2
      !
      !      * 4.1 warm cloud physics (after khairoutdinov and kogan, 2000).
      !
      zrho0 = p(il,jk)/(rgas * th(il,jk))
      zqrho0 = 1.3/zrho0
      !
      !      * rain water mixing ratio from rainfall rate (rotstayn, 1997)
      !
      zxrp1 = 0.
      vtr(il) = 0.
      akr = 141.4
      if (zrnft(il) > zepclc) then
        zrflnl = zrfln(il)/zrnft(il)
        zrflnl = min(zrflnl,zrflnl_max)
        if (zrflnl > 1.e-20) then
          alambr = 714. * (1.2/zrho0) ** (1./9.) * zrflnl ** ( - 0.22)
          vtr(il) = 1.94 * akr * sqrt(1.2/(zrho0 * alambr))
          zxrp1 = zrflnl/(zrho0 * vtr(il))
        end if
      end if

      if (zxlb(il) * zclf(il,jk) >= zsec) then
        zsec2 = zsec
        cddfix = 50.
        if (i2ndie == 1) then
          rvol = 1.e+06 * (3. * zxlb(il)/(4. * api * rhoh2o * zqnl(il))) ** (1./3.)
          beta6 = ((rvol + 3.)/rvol) ** (1./3.)
          r6 = beta6 * rvol
          r6c = 7.5/(zxlb(il) ** (1./6.) * sqrt(r6))
          facautn = 1.08 * facaut
          ep = facautn * 1.e+10 * (beta6 ** 6)
          if (r6 >= r6c) then
            faaut = zcraut(il,jk) * ep/zqnl(il)
          else
            faaut = 0.
          end if
        else
          faaut = facaut * zcraut(il,jk) * 1350.
          faaut = faaut * (cddfix) ** ( - 1.79)
        end if
        !
        !        *** initial guess.
        !
        zqest1 = (zxlb(il) ** (1. - coaut) &
                 - ztmst * faaut * (1. - coaut)) ** (1./(1. - coaut))
        zqest = min(max(zqest1,zsec2),zxlb(il))
        faacc = 0.
        if (zxrp1 > zsec2) then
          faacc = facacc * 67. * zxrp1 ** coacc
          zqest2 = (zxlb(il) ** (1. - coacc) &
                   - ztmst * faacc * (1. - coacc)) ** (1./(1. - coacc))
          zqest = max(min(zqest,zqest2),zsec2)
          apk = - log(zqest/zxlb(il))/ztmst
          if (zqest < zxlb(il) .and. apk > 0. ) then
            alpha = ((1. - zqest/zxlb(il)) * zxlb(il)/(apk * ztmst) - zqest) &
                    /(zxlb(il) - zqest)
            alpha = min(max(alpha,zero),one)
            !
            !            *** first iteration.
            !
            aqhat = alpha * zxlb(il) + (1. - alpha) * zqest
            aqhat1 = aqhat ** cotmp1
            aqhat2 = aqhat ** cotmp2
            aterm1 = faaut * aqhat1 * zxlb(il) + faacc * aqhat2
            aterm2 = faaut * aqhat1 * zqest   + faacc * aqhat2
            aexpf = exp( - faacc * aqhat2 * ztmst)
            afun = aterm1 * zqest - aexpf * aterm2 * zxlb(il)
            dqhdq = 1. - alpha
            aterm3 = faaut * cotmp1 * aqhat1 * dqhdq/aqhat
            aterm4 = faacc * cotmp2 * aqhat2 * dqhdq/aqhat
            adfun = aterm1 + zqest * (aterm3 * zxlb(il) + aterm4) &
                    + aexpf * zxlb(il) * (ztmst * aterm4 * aterm2 &
                    - aterm3 * zqest + faaut * aqhat1 + aterm4)
            zqest = max(zqest - afun/adfun,zsec2)
            !
            !            *** second iteration.
            !
            aqhat = alpha * zxlb(il) + (1. - alpha) * zqest
            aqhat1 = aqhat ** cotmp1
            aqhat2 = aqhat ** cotmp2
            aterm1 = faaut * aqhat1 * zxlb(il) + faacc * aqhat2
            aterm2 = faaut * aqhat1 * zqest   + faacc * aqhat2
            aexpf = exp( - faacc * aqhat2 * ztmst)
            afun = aterm1 * zqest - aexpf * aterm2 * zxlb(il)
            dqhdq = 1. - alpha
            aterm3 = faaut * cotmp1 * aqhat1 * dqhdq/aqhat
            aterm4 = faacc * cotmp2 * aqhat2 * dqhdq/aqhat
            adfun = aterm1 + zqest * (aterm3 * zxlb(il) + aterm4) &
                    + aexpf * zxlb(il) * (ztmst * aterm4 * aterm2 &
                    - aterm3 * zqest + faaut * aqhat1 + aterm4)
            zqest = max(zqest - afun/adfun,zsec2)
            !
            !            *** third iteration.
            !
            aqhat = alpha * zxlb(il) + (1. - alpha) * zqest
            aqhat1 = aqhat ** cotmp1
            aqhat2 = aqhat ** cotmp2
            aterm1 = faaut * aqhat1 * zxlb(il) + faacc * aqhat2
            aterm2 = faaut * aqhat1 * zqest   + faacc * aqhat2
            aexpf = exp( - faacc * aqhat2 * ztmst)
            afun = aterm1 * zqest - aexpf * aterm2 * zxlb(il)
            dqhdq = 1. - alpha
            aterm3 = faaut * cotmp1 * aqhat1 * dqhdq/aqhat
            aterm4 = faacc * cotmp2 * aqhat2 * dqhdq/aqhat
            adfun = aterm1 + zqest * (aterm3 * zxlb(il) + aterm4) &
                    + aexpf * zxlb(il) * (ztmst * aterm4 * aterm2 &
                    - aterm3 * zqest + faaut * aqhat1 + aterm4)
            zqest = max(zqest - afun/adfun,zsec2)
          end if
        end if
        zrpr(il) = min(zclf(il,jk) * zxlb(il), &
                   max( - zclf(il,jk) * (zqest - zxlb(il)),zero))
        if (isavls /= 0) then
          apk = - log(zqest/zxlb(il))/ztmst
          if (apk > 0. ) then
            fa = faaut * (zxlb(il) ** coaut) * (1. - exp( - apk * coaut * ztmst)) &
                 /(apk * coaut * ztmst)
            fb = faacc * (zxlb(il) ** coacc) * (1. - exp( - apk * coacc * ztmst)) &
                 /(apk * coacc * ztmst)
            if ( (fa + fb) /= 0. ) rat(il) = fa/(fa + fb)
          end if
        end if
      else
        zrpr(il) = zclf(il,jk) * zxlb(il)
      end if
      if (zclf(il,jk) > zepclc) then
        zmratep(il,jk) = zrpr(il)/zclf(il,jk)
        zmlwc(il,jk) = zxlb(il)
      end if
      !
      !      * correct, if sum of processes so far results in negative cloud
      !      * liquid water content.
      !
      zxlte = - zrpr(il) + zimlt(il) - zfrl(il)
      if (xrow(il,jk + 1,ilwc) + zxlte < 0. .and. zrpr(il) > 0. &
          ) then
        acor = (zimlt(il) - zfrl(il) + xrow(il,jk + 1,ilwc))/zrpr(il)
        zrpr(il) = min(max(acor,zero),one) * zrpr(il)
      end if
      if (isavls /= 0) then
        raclrol(il,jk) = zrpr(il) * zqtmst * (1. - rat(il))
        autrol (il,jk) = zrpr(il) * zqtmst * rat(il)
      end if
      !
      !        * 4.2  cold cloud physics
      !
      !        aggregation of cloud ice to snow.
      !
      if (zxib(il,jk) * zclf(il,jk) > zsec) then
        wcfac = max(zxib(il,jk) * zrho0 * 1000.,wcmin)
        zrieff0 = 83.8 * wcfac ** 0.216
        zrih0 = - 2261.236 + sqrt(5113188.044 + 2809. * zrieff0 ** 3)
        zri = max(zrimin,1.e-6 * zrih0 ** (1./3.))
        if (zri <= 0.9999e-4) then
          zc1 = 17.5 * zxib(il,jk) * zrho0/zrhoi * zqrho0 ** 0.33
          zdt2 = - 6./zc1 * log10(zri * 1.e4)
          zsaut(il) = zcsaut * ztmst/zdt2
        else
          !
          !          * for suitably large ice crystals, the process
          !          * is effective enough to convert everything.
          !          * so, we essentially set zsaut to a large
          !          * enough number so that the bounded expression
          !          * below removes all of the ice.
          !
          zsaut(il) = ztmst
        end if
        zsaut(il) = zxib(il,jk) * (1. - exp( - zsaut(il)))
        !
        !        * accretion of snow by ice crystals (based on rotstayn, 1997)
        !
        if (zsfln(il) >= zsec) then
          zcoleff = exp(0.025 * (th(il,jk) - t1s))
          zlams = 1.6e+03 * 10. ** (0.023 * (t1s - th(il,jk)))
          zsaci(il) = - zcoleff * zlams * zsfln(il) * ztmst &
                      /(2. * rhosno * zclf(il,jk))
          zsaci(il) = zxib(il,jk) * (1. - exp(zsaci(il)))
        else
          zsaci(il) = 0.
        end if
        !
        zspr(il) = zclf(il,jk) * max(zero,min(zsaci(il) + zsaut(il), &
                   zxib(il,jk)))
      else
        zspr(il) = zclf(il,jk) * zxib(il,jk)
      end if
      !
      !      * correct, if sum of processes so far results in negative cloud
      !      * ice water content.
      !
      zxite = - zspr(il) - zimlt(il) + zfrl(il)
      if (xrow(il,jk + 1,iiwc) + zxite < 0. .and. zspr(il) > 0. &
          ) then
        acor = ( - zimlt(il) + zfrl(il) + xrow(il,jk + 1,iiwc))/zspr(il)
        zspr(il) = min(max(acor,zero),one) * zspr(il)
      end if
      !
      if (isavls /= 0) then
        !
        !        * weight terms to get true picture.
        !
        xsum = zclf(il,jk) * (zsaci(il) + zsaut(il))
        if (xsum  > 0.) then
          aggrol (il,jk) = zclf(il,jk) * zsaut(il) * (zspr(il)/xsum) * zqtmst
          sacirol(il,jk) = zclf(il,jk) * zsaci(il) * (zspr(il)/xsum) * zqtmst
        end if
      end if
      !
      !      * accretion on of snow by cloud droplets (rotstayn, 1997)
      !
      if (zxlb(il) * zclf(il,jk) > zsec .and. zsfln(il) >= zsec) then
        zlams = 1.6e+03 * 10. ** (0.023 * (t1s - th(il,jk)))
        zsacl(il) = - zeac * zlams * zsfln(il) * ztmst &
                    /(2. * rhosno * zclf(il,jk))
        zsacl(il) = zxlb(il) * (1. - exp(zsacl(il)))
        zsacl(il) = max(zero,min(zclf(il,jk) * zsacl(il), &
                    (zclf(il,jk) * zxlb(il) - zrpr(il))))
        !
        !        * correct, if sum of processes so far results in negative cloud
        !        * liquid water content.
        !
        zxlte = - zrpr(il) + zimlt(il) - zfrl(il) - zsacl (il)
        if (xrow(il,jk + 1,ilwc) + zxlte < 0. .and. zsacl(il) > 0. &
            ) then
          acor = ( - zrpr(il) + zimlt(il) - zfrl(il) + xrow(il,jk + 1,ilwc)) &
                 /zsacl(il)
          zsacl(il) = min(max(acor,zero),one) * zsacl(il)
        end if
        if (isavls /= 0) then
          saclrol(il,jk) = zsacl(il) * zqtmst
        end if
      end if
    end do ! loop 425
    !
    do il = il1,il2
      zevp(il) = 0.
      zsub(il) = 0.
      !
      !*      5.1   new precipitation fluxes after consideration of
      !*            coalescence and sedimentation processes.
      !
      zzdrr = max(zero,zcons2 * zdp(il) * zrpr(il))
      zzdrs = max(zero,zcons2 * zdp(il) * (zspr(il) + zsacl(il)))
      zrfln(il) = zrfln(il) + zzdrr
      zsfln(il) = zsfln(il) + zzdrs
    end do ! loop 500
    !
    !*    5.2     if there is no precipitation avoid evaporation.
    !
    do il = il1,il2
      zsr = zsr + zrfln(il)
    end do ! loop 510
    if (zsr > 0.) then
      !
      !*     5.3     evaporation of rain
      !*             ----------- -- ----
      !
      do il = il1,il2
        if (zrfln(il) > 0. .and. zrclr(il) > 0. ) then
          zrflnl = zrfln(il)/zrnft(il)
          zrflnl = min(zrflnl,zrflnl_max)
          zrho0 = p(il,jk)/(rgas * th(il,jk))
          rhodz = zdp(il)/grav
          !
          etmp = esw(th(il,jk))
          estref = 0.01 * p(il,jk) * (1. - epslim)/(1. - epslim * eps2)
          if (etmp < estref) then
            esat = etmp
          else
            esat = estref
          end if
          !
          qsw = eps1 * esat/(0.01 * p(il,jk) - eps2 * esat)
          rhcw = min(max((qc(il,jk) * (1. + qsw * facte)) &
                 /(qsw * (1. + qc(il,jk) * facte)),0.),1.)
          susatw = rhcw - 1.
          zxsec = 1. - 1.e-12
          zka = 0.024
          zdv = 2.21/p(il,jk)
          zlv = zlvdcp * cp
          zast = zlv * (zlv/(rgasv * th(il,jk)) - 1.)/(zka * th(il,jk))
          zbst = rgasv * th(il,jk)/(zdv * esat)
          zzepr1 = 870. * susatw * zrflnl ** 0.61/(sqrt(zrho0) * (zast + zbst))
          zzepr = zzepr1 * rhodz
          zplim = - zxsec * zrfln(il)/zrnft(il)
          itotevp = 0
          if (zzepr < zplim) then
            zzepr = zplim
            itotevp = 1
          end if
          zevp(il) = - zzepr * ztmst * zrclr(il)/rhodz
          zevp(il) = min(zevp(il), &
                     max(zxsec * ((1. - rhcw) * qc(il,jk)) * zrclr(il),zero))
          zevp(il) = max(zevp(il),zero)
          zzepr = - zevp(il) * rhodz/ztmst
          zfrain(il,jk) = zfrain(il,jk) + zrfln(il)
          clrfr(il,jk) = zrclr(il)
          if (itotevp == 1) then
            zfevap(il,jk) = min(max(0., - zzepr/zrfln(il)),1.)
          end if
          zrfln(il) = zrfln(il) + zzepr
          if (isavls /= 0) then
            evprol (il,jk) = zevp(il) * zqtmst
            rainrol(il,jk) = zrfln(il) - rainrol(il,jk - 1)
          end if
        end if
      end do ! loop 530
    end if
    !
    do il = il1,il2
      zss = zss + zsfln(il)
    end do ! loop 535
    if (zss > 0.) then
      !
      !*        5.4     sublimation of snow
      !*                ----------- -- ----
      !
      do il = il1,il2
        if (th(il,jk) <= zmeltp2 .and. zsfln(il) > zsec &
            .and. zsclr(il) > 0.) then
          zrho0 = p(il,jk)/(rgas * th(il,jk))
          rhodz = zdp(il)/grav
          if (zsnft(il) > zepclc) then
            zsflnl = zsfln(il)/zsnft(il)
            zxsp1 = (1./zrho0) * (zsflnl/3.23) ** (1./1.17)
          else
            zxsp1 = 0.
          end if
          etmp = esi(th(il,jk))
          estref = 0.01 * p(il,jk) * (1. - epslim)/(1. - epslim * eps2)
          if (etmp < estref) then
            esat = etmp
          else
            esat = estref
          end if
          qsi = eps1 * esat/(0.01 * p(il,jk) - eps2 * esat)

          rhci = min(max((qc(il,jk) * (1. + qsi * facte)) &
                 /(qsi * (1. + qc(il,jk) * facte)),0.),1.)
          susati = rhci - 1.
          clambs = (zrho0 * zxsp1/(api * rhosno * zn0s)) ** 0.25
          zlsdcp = htvocp(th(il,jk),zero)
          cfac4c     = 0.78 * clambs ** 2. &
                       + fact * (1.3/zrho0) ** .25 * clambs ** 2.625
          aaaa       = 2. * api * susati
          bbbb       = zlsdcp ** 2. / (therco * rgasv * (th(il,jk) ** 2.))
          cccc       = 1. / (zrho0 * qsi * psi)
          coeff      = znzeros * aaaa/ (zrho0 * (bbbb + cccc))
          zxsec = 1. - 1.e-12
          zzeps = coeff * cfac4c * rhodz
          zplim = - zxsec * zsfln(il)/zsnft(il)
          itotsub = 0
          if (zzeps < zplim) then
            zzeps = zplim
            itotsub = 1
          end if
          zsub(il) = - zzeps * ztmst * zsclr(il)/rhodz
          zsub(il) = min(zsub(il), &
                     max(zxsec * ((1. - rhci) * qc(il,jk)) * zsclr(il),zero))
          zsub(il) = max(zsub(il),zero)
          zzeps = - zsub(il) * rhodz/ztmst
          zfsnow(il,jk) = zfsnow(il,jk) + zsfln(il)
          clrfs(il,jk) = zsclr(il)
          if (itotsub == 1) then
            zfsubl(il,jk) = min(max(0., - zzeps/zsfln(il)),1.)
          end if
          zsfln(il) = zsfln(il) + zzeps
          if (isavls /= 0) then
            subrol (il,jk) = zsub(il) * zqtmst
            snowrol(il,jk) = zsfln(il) - snowrol(il,jk - 1)
          end if
        end if
      end do ! loop 540
    end if
    !
    !*      6.    incrementation of t,q and x tendencies and surface fluxes
    !             -------------- -- - - --- - ---------- --- ------- ------
    !
    do il = il1,il2
      !
      !*      6.1     modification of the t,q and x tendencies,
      !*                 cloud cover for diagnostics and radiation.
      !
      zlvdcp = htvocp(th(il,jk),one)
      zlsdcp = htvocp(th(il,jk),zero)
      zqte = zevp(il) + zsub(il)
      ztte = - zlvdcp * zevp(il) - zlsdcp * zsub(il) &
             + (zlsdcp - zlvdcp) * zsacl(il)
      !
      zxlte = - zrpr(il) + zimlt(il) - zfrl(il) - zsacl (il)
      zxite = - zspr(il) - zimlt(il) + zfrl(il)
      !
      zxite = zxite + zfrac(il,jk)     * dqldt(il,jk)
      zxlte = zxlte + (1. - zfrac(il,jk)) * dqldt(il,jk)
      !
      th(il,jk) = th(il,jk) + ztte
      qv(il,jk) = qv(il,jk) + zqte
      xrow(il,jk + 1,ilwc) = xrow(il,jk + 1,ilwc) + zxlte
      xrow(il,jk + 1,iiwc) = xrow(il,jk + 1,iiwc) + zxite
      !
      !       * correction: avoid small or negative cloud water and ice.
      !
      zxlold = xrow(il,jk + 1,ilwc)
      lo = (xrow(il,jk + 1,ilwc) < zsec)
      if (lo) xrow(il,jk + 1,ilwc) = 0.
      zdxlcor = (xrow(il,jk + 1,ilwc) - zxlold)
      !
      zxiold = xrow(il,jk + 1,iiwc)
      lo = (xrow(il,jk + 1,iiwc) < zsec)
      if (lo) xrow(il,jk + 1,iiwc) = 0.
      zdxicor = (xrow(il,jk + 1,iiwc) - zxiold)
      !
      qv(il,jk) = qv(il,jk) - zdxlcor - zdxicor
      th(il,jk) = th(il,jk) + zdxlcor * zlvdcp + zdxicor * zlsdcp
      if (zclf(il,jk) < zsec) almc(il,jk) = 0.
    end do ! loop 600
    !
    !*         6.4     swap of the fluxes and end of the vertical loop.
    !
    do il = il1,il2
      zrfl(il) = zrfln(il)
      zsfl(il) = zsfln(il)
    end do ! loop 641
    !
    !     * define cloud water and ice contents to be subsequently used
    !     * in clouds.
    !
    do il = il1,il2
      if (zclf(il,jk) > 0.) then
        qlwc(il,jk) = xrow(il,jk + 1,ilwc)
        qiwc(il,jk) = xrow(il,jk + 1,iiwc)
      else
        qlwc(il,jk) = 0.
        qiwc(il,jk) = 0.
      end if
    end do ! loop 650
    !
    !     * extra cosp fields.
    !
    if (icosp == 1) then
      do il = il1,il2
        !
        !         * rain parameters.
        !
        zrho0 = p(il,jk)/(rgas * th(il,jk))
        zxrp1 = 0.
        vtr(il) = 0.
        akr = 141.4
        rmixrol(il,jk) = 0.0
        rrefrol(il,jk) = 0.0
        if (zrnft(il) > zepclc) then
          zrflnl = zrfln(il)/zrnft(il)
          zrflnl = min(zrflnl,zrflnl_max)
          if (zrflnl > 1.e-20) then
            alambr  = 714. * (1.2/zrho0) ** (1./9.) * zrflnl ** ( - 0.22)
            vtr(il) = 1.94 * akr * sqrt(1.2/(zrho0 * alambr))
            zxrp1   = zrflnl/(zrho0 * vtr(il))
            if (zxrp1 >= zsec) then ! do i need this check?
              rmixrol(il,jk) = zxrp1 * zrnft(il)
              rrefrol(il,jk) = (3.0/2.0)/alambr
            end if
          end if
        end if
        !
        !         * snow parameters.
        !
        smixrol(il,jk) = 0.0
        srefrol(il,jk) = 0.0
        if (zsnft(il) > zepclc) then
          zsflnl = zsfln(il)/zsnft(il)
          zxsp1 = (1./zrho0) * (zsflnl/3.23) ** (1./1.17)
          if (zxsp1 >= zsec) then ! do i need this check?
            smixrol(il,jk) = zxsp1 * zsnft(il)
            !
            !             * use rotstayn, 1997 approach to set slope and
            !             * intercept parameter (eq. 27 and 28).
            !
            zlams = 1.6e+03 * 10. ** (0.023 * (t1s - th(il,jk)))
            zn0f  = (zrho0 * zxsp1/api * rhosno) * zlams ** 4
            !
            !             * compute snow particle size, noting there is
            !             * quite abit of uncertainity what a mean diameter
            !             * means for a snow particle.
            !
            srefrol(il,jk) = (3.0/2.0)/zlams
          end if
        else
          zxsp1 = 0.
        end if
      end do ! il
    end if

  end do ! loop 700
  !
  return
end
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
