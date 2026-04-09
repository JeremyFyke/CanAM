module core18p_mod

implicit none; private

public :: core18p

contains

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine core18p (j, ioff, joff, ioffz, joffz, nlevi, nlevo, &
                    four1p, fourp1, &
                    alfmod, il1,   il2,  il1z, il2z, lev, dt,  &
                    tracna, ntrspec, inp, ptoit, ifax, trigs, &
                    ag, ah, bg, bh, acg, ach, bcg, bch, db, &
                    tficqj, tficxj, tmomj, totenerj, tphsxj, tracolj, tscalj, &
                    qmomj, scalj, bwgk, qfso, xsfx, xtvi, &
                    physici_entry_checkpoint, physici_exit_checkpoint)
  !
  !     * oct 01/2018 - s.kharin.    add quadrature for xsfx and xtvi.
  !     * aug 13/2018 - m.lazare.    remove iocean and icemod in call to physici.
  !     * jul 27/2018 - m.lazare.    remove {com,csp,csn} parmsub variables.
  !     * mar 04/2018 - m.lazare.    revise quadrature for tile fractions. this
  !     *                            requires adding istind common block.
  !     * feb 27/2018 - m.lazare.    add quadrature for {bwgk,qfso} for water
  !     *                            conservation with lakes.
  !     * jan 29/2018 - m.lazare.    initialize angle to due e-w for gsd
  !     *                            launching (phierow) to zero for agcm.
  !     * nov 01/2017 - j. cole.    add support for cmip6 stratospheric aerosols
  !     * jan 27/2014 - m.lazare.    new version for gcm18:
  !     *                            - calls new compak12,comrow12,
  !     *                              unpack10,pack10,physici,psizes_18.
  !     * jul 14/2013 - m.lazare/    previous version core17p for gcm17:
  !     *               k.vonsalzen. - revised calls to new
  !     *                              psizes_17,compak11,comrow11,
  !     *                              unpack9,pack9,physich.
  !     *                            - nsups removed (not used).
  !     *                            - support for pam added (new
  !     *                              iaind,ntracp).
  !     * may 08/2012 - m.lazare. previous version core16p for gcm16:
  !     *                         - revised calls to new subroutines.
  !     * apr 30/2010 - m.lazare. previous version core15pi for gcm15i:
  !     *                         - new call to new physicfi (also to
  !     *                           pass molecular weight array) and
  !     *                           to new ener9 for conservation
  !     *                           changes.
  !     *                         - lscosp passed in and cosp environment
  !     *                           obtained through call to cosp defs
  !     *                           module if cosp turned on.
  !     *                         - added calculation of new diagnostic
  !     *                           vertical velocity field ("OMET")
  !     *                           through an added call to the new
  !     *                           subroutine "CALCW".
  !     *                         - optimization of "QHYB" moisture
  !     *                           and tracer correction sections.
  !     *                         - modify tracer conservation calculation
  !     *                           section to combine "ITRVAR=Q" and
  !     *                           "ITRVAR=QHYB BUT XREF=0" into one.
  !     *                           also, a general conservation
  !     *                           calculation is now done regardless of
  !     *                           the choice of "ITRVAR", and
  !     *                           conservation is skipped for specified-co2.
  !     *                         - modificationo to tracer tendency used
  !     *                           for conservation ("TENDFAC") to be
  !     *                           tracer density for co2.
  !     *                         - new call to new com15i.
  !     * feb 23/2009 - m.lazare. previous version core15ph for gcm15h:
  !     *                         - pass the explosive volcanoes switch
  !     *                           "IEXPLVOL" through from gcm main to
  !     *                           physics.
  !     *                         - add definitions for new fields
  !     *                           representing vertical integral of
  !     *                           absolute value of hybrid moisture/
  !     *                           tracer tendency (qtpt/xtpt).
  !     *                         - remove definition of qctoff and only
  !     *                           use tctoff during spin-up period
  !     *                           (defined when tracer value is less
  !     *                           than a very small fraction). these
  !     *                           were lower bounds applied to absolute
  !     *                           values of the physics tendencies for
  !     *                           moisture and tracer, respectively.
  !     *                         - modify hole-filling tendency
  !     *                           diagnostics to properly do for
  !     *                           hybrid variables and not mixing
  !     *                           ratios. this simplifies the tracer
  !     *                           code as it can be done once before
  !     *                           the x->t conversion, rather than
  !     *                           separately in two different sections
  !     *                           depending on whether tracer was
  !     *                           hybrid or not.
  !     *                         - revised calls for new versions of
  !     *                           various comdecks and physics driver.
  !     * dec 21/2007 - m.lazare. previous version core15pg for gcm15g:
  !     *                         - calls to revised subroutines and common
  !     *                           decks.
  !     *                         - hybrid variable and conservation code
  !     *                           relocated here from physics.
  !     *                         - advective timestep (dtadv) defined here
  !     *                           used for saving conservation-related
  !     *                           fields and passed to physics as well.
  !     *                         - remove code related to s/l (including
  !     *                           itz,itp.
  !     *                         - calls to new com15g and com15pg..
  !     * nov 26/2006 - m.lazare. previous version core15pf for gcm15f:
  !     *                         - calls new {compak9f,pack7f,unpack7f}
  !     *                           with two extra fields ("DMC" and "SMC"),
  !     *                           under control of "%IF DEF,XTRACONV".
  !     * sep 12/2006 - m.lazare. - remove sinj, wocsj from gaussj common
  !     *                           block.
  !     *                         - calculate and pass 32-bit versions of
  !     *                           radj and wj to physics.
  !     * jun 27/2006 - m.lazare. - calls com15pf instead of com13pc.
  !     *                         - cosj and sinj no longer passed to physics.
  !     *                         - qmin passed in as well.
  !     *                         - ah,bh removed from the call to physics.
  !     *                         - calls com15f instead of com13c.
  !     *                         - cosd,sinsd no longer passed through
  !     *                           this subroutine to physics, in
  !     *                           conjunction with other changes to
  !     *                           gcm15f.
  !     *                         - unused common block "EPSICE" removed.
  !     *                         - unused qrefl,qrefu,xscl0,xsrc0 not
  !     *                           passed.
  !     *                         - calling sequence reorganized for
  !     *                           clarity.
  !     *                         - iocean,icemod,itrac passed in call
  !     *                           to physicff so that "IOPTION" common
  !     *                           block can be removed.
  !     *                         - icsw,isgg,isbeg,israd,ismon,ishf,jlatpr
  !     *                           passed in call to physicff so that
  !     *                           "INTVLS","HFSAVE" common blocks can
  !     *                           be removed.
  !     *                         - moist passed through call to physicff
  !     *                           so that "SIZES" common block can be
  !     *                           removed.
  !     *                         - delt,iday,lday,mday,mdayt,incd passed
  !     *                           through call to physicff so that
  !     *                           "TIMES" common block can be removed.
  !     *                         - local work arrays in f90 format.
  !     *                         - "USES" psizes_15f instead of psizes_15d.
  !     *                         - calls new comrow9f.
  !     *                         - calls new physicff, without passing
  !     *                           obselete iva,iwrkph (also in call).
  !     * may 07/2006 - m.lazare. previous version core15pe for gcm15e:
  !     *                         - based on core15pd except calls
  !     *                           physicfe,unpack7e,pack7e,compak9e,comrow9e
  !     *                           instead of "D" counterparts.
  !     * dec 15/2005 - m.lazare.   previous version core15pd for gcm15d:
  !
  !     * dictionary for the arguments of this routine
  !     * --------------------------------------------
  !
  !            ***  input arguments ***
  !                 ---------------
  !
  !         name       type    signification
  !     * ---------  -------   -------------
  !     * j        : integer  : current latitude set index.
  !     * ioff     : integer  : offset into grid arrays.
  !     * joff     : integer  : offset into node latitude space for a
  !     *                       given task.
  !     * four1p   : real     : fourier components of prognostic variables
  !     *                       for this node latitude set (size
  !     *                       (2,nlevi,ilat,ilh)
  !     *
  !     * alfmod   : real     : weight use in vertical discretization.
  !     * il1      : integer  : starting longitude index for this pass.
  !     * il2      : integer  : ending   longitude index for this pass.
  !     * il1z     : integer  : starting zonal longitude index for this pass.
  !     * il2z     : integer  : ending   zonal longitude index for this pass.
  !     * lev      : integer  : number of levels + 1
  !     * itrvar   : integer  : tracer variable type.
  !     * itradv   : integer  : switch to indicate if tracer is advected or not.
  !     * ntrspec  : integer  : number of spectrally-advected tracers.
  !     * inp      : integer  : t+1 time-index of non-advected tracers.
  !
  !     * dt       : real     : timestep length (= delt or delt/2)
  !
  !     * sref     : real     : reference moisture value for qhyb.
  !     * spow     : real     : power              value for qhyb.
  !     * smin     : real     : minimum moisture   value for qhyb.
  !
  !            ***  output  arguments ***
  !                 -----------------
  !     * xfer     : real     : array used to hold partial contribution of
  !     *                       the current latitude set (j) to global mean
  !     *                       energetics, moisture/tracer conservation.
  !     *
  !     * fourp1   : real     : fourier components of variable set #1
  !     *                       for this node latitude set (size
  !     *                       (2,nlevo,ilat,ilh)
  !     -------------------------------------------------------------------
  !
  use psizes_19
  use core_arrays_mod
  use compak,            only : dlonpak, radjpak, wjpak
  use times_mod,         only : kstart, kount
  use phys_consts,       only : grav, rgas, pi, rayon
  use intervals,         only : israd, ismon, isbeg
  use agcm_types_mod,    only : phys_arrays_type
  use agcm_types_mod,    only : phys_options
  use agcm_types_mod,    only : phys_diag
  use physics_checksums, only : physici_signature_type

  use phys_cosp_itf,     only : canam_cosp_output
  use tracers_info_mod,  only : modl_tracers, spc_tracers, ico2, &
                                qsclm, qsrcrm1, qsrcm, xsclm, xsrcm, xsrcrm1
  use tracers_defs_mod,  only : sref, spow, smin, qmin, moist, itrvar
  use tileinfo_mod,      only : iowat, iulak
  use cosp_defs
  use physics_mod,       only : physici
  use trregrp_mod
  !
  implicit none
  real, intent(in) :: alfmod
  real, intent(in) :: dt
  real, intent(in) :: ptoit
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il1z  !<
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2z  !<
  integer, intent(in) :: inp
  integer, intent(in) :: ioff
  integer, intent(in) :: ioffz
  integer, intent(in) :: j
  integer, intent(in) :: joff
  integer, intent(in) :: joffz
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: nlevi
  integer, intent(in) :: nlevo
  integer, intent(in) :: ntrspec
  !
  !     * output fourier arrays (passed and used as real).
  !
  real, intent(out), dimension(2,nlevo,ilat,ilh) :: fourp1 !< Variable description\f$[units]\f$
  !
  !     * input fourier array (passed and used as real).
  !
  real, intent(in),  dimension(2,nlevi,ilat,ilh) :: four1p !< Variable description\f$[units]\f$
  !
  !     * tracna - two time-level storage of non-advected tracers on the grid.
  !
  real, intent(inout), dimension(ip0j * ilev * ntracn,2) :: tracna
  !
  !     * various fields associated to the vertical dicretization.
  !
  real, intent(in), dimension(ilev) :: ag
  real, intent(in), dimension(ilev) :: ah
  real, intent(in), dimension(ilev) :: bg
  real, intent(in), dimension(ilev) :: bh
  real, intent(in), dimension(ilev) :: acg
  real, intent(in), dimension(ilev) :: bcg
  real, intent(in), dimension(ilev) :: ach  !< coefficient for sigma level calculation
  real, intent(in), dimension(ilev) :: bch  !< coefficient for sigma level calculation
  real, intent(in), dimension(ilev) :: db
  !
  integer, intent(in), dimension(10)    :: ifax
  real,    intent(in), dimension(ilgsl) :: trigs
  !
  !     * i/o accumulation arrays.
  !
  real, intent(inout), dimension(ilev,ntask_p) :: tficqj !<
  real, intent(inout), dimension(ilev,7,ntask_p) :: totenerj !<
  real, intent(inout), dimension(ilev,ntrac,ntask_p) :: tracolj !<
  real, intent(inout), dimension(ilev,ntrac,ntask_p) :: tficxj !<
  real, intent(inout), dimension(ilev,ntrac,ntask_p) :: tphsxj !<
  real, intent(inout), dimension(ilev,ntask_p) :: qmomj !<
  real, intent(inout), dimension(ilev,ntask_p) :: scalj !<
  real, intent(inout), dimension(ilev,ntrac,ntask_p) :: tmomj !<
  real, intent(inout), dimension(ilev,ntrac,ntask_p) :: tscalj !<
  real, intent(inout), dimension(ntask_p) :: bwgk !<
  real, intent(inout), dimension(ntask_p) :: qfso !<
  real, intent(inout), dimension(ntrac,ntask_p) :: xsfx !<
  real, intent(inout), dimension(ntrac,ntask_p) :: xtvi !<
  !
  real :: afact
  real :: const
  real :: dq
  real :: dq2
  real :: ds
  real :: dsodq
  real :: dtadv
  real :: dx
  real :: dx2
  real :: dxodq
  real :: fac
  integer :: i
  integer :: ib
  integer :: icutoff
  integer :: il
  integer :: iqen
  integer :: isf !< loop index for PAM options in unpack10.h and pack10.h
  integer :: iten
  integer :: itrick
  integer :: l
  integer :: m
  integer :: msg
  integer :: n
  integer :: nc4to8
  type(phys_arrays_type) :: phys_arrays
  real :: qold
  real :: rcdt
  real :: savemon
  real :: saverad
  real :: tctoff
  real :: tendfac
  real :: wx
  real :: xold
  !
  !     * grid slice work fields.
  !
  !     * FOR I/O PURPOSES, (U,V,T,ES,(TRAC))'TG MUST BE CONSECUTIVE.
  !     * the following fields are mapped into the "FOUR1" work array
  !
  real, pointer, dimension(:,:)   :: ttg
  real, pointer, dimension(:,:)   :: estg
  real, pointer, dimension(:,:,:) :: tractg
  real, pointer, dimension(:,:)   :: vtg
  real, pointer, dimension(:,:)   :: utg

  real, pointer, dimension(:)     :: lnsp
  real, pointer, dimension(:,:)   :: pg
  real, pointer, dimension(:,:)   :: cg
  real, pointer, dimension(:,:)   :: tg
  real, pointer, dimension(:,:)   :: esg
  real, pointer, dimension(:,:,:) :: tracg
  real, pointer, dimension(:)     :: psdpg
  real, pointer, dimension(:,:)   :: ug
  real, pointer, dimension(:,:)   :: vg
  real, pointer, dimension(:)     :: psdlg

  real, pointer, dimension(:)     :: corep_arr
  !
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
  !     * local internal work arrays:
  !
  !     * wtracg and wtracg are added some grid point work arrays
  !     * to combine advected and non-advected tracers.
  !
  real, dimension(ilg,ilev)         :: a1sgj
  real, dimension(ilg,ilev)         :: a2sgj
  real, dimension(ilg,ilev)         :: b1sgj
  real, dimension(ilg,ilev)         :: b2sgj
  real, dimension(ilg,ilev)         :: d1sgj
  real, dimension(ilg,ilev)         :: d2sgj
  real, dimension(ilg,ilev)         :: dlnsgj
  real, dimension(ilg,ilev)         :: dshj
  real, dimension(ilg,ilev)         :: dsgj
  real, dimension(ilg,ilev)         :: sgj
  real, dimension(ilg,ilev)         :: shj
  real, dimension(ilg,ilev)         :: sgbj
  real, dimension(ilg,ilevp1)       :: shtj
  real, dimension(ilg,ilev)         :: qaddrol !<
  real, dimension(ilg,ilev)         :: qg !<
  real, dimension(ilg,ilev)         :: qtg !<
  real, dimension(ilg,ilev)         :: qorow !<
  real, dimension(ilg,ilev)         :: wg !<
  real, dimension(ilg,ilev,ntrac)   :: xaddrol !<
  real, dimension(ilg,ilev,ntrac)   :: wtracg !<
  real, dimension(ilg,ilev,ntrac)   :: wtractg !<
  real, dimension(ilg,ilev,ntrac)   :: xg !<
  real, dimension(ilg,ilev,ntrac)   :: xtg !<
  real, dimension(ilg,ilev,ntrac)   :: xorow !<
  real, dimension(ntrac)            :: tr_xref !< Variable description\f$[units]\f$
  real, dimension(ilg)              :: radjn !<
  real, dimension(ilg)              :: arearow !<
  real, dimension(ilg)              :: dlon !<
  real, dimension(ilg)              :: pressg !<
  real(kind=8), dimension(lonp)     :: cosj !<
  real(kind=8), dimension(ilg)      :: wj !<
  real(kind=8), dimension(ilg)      :: radj !<
  integer, dimension(ntrac)         :: itradv

  ! For gas-phase chemistry, two indices are required to set the vertical levels
  ! associated with partitioning between tropospheric and stratospheric tracers.
  ! They are needed only in the spectral model, and are treated as local.
  integer :: ihyfrc, ihymrg
  !
  !     * there are two options for running with "Q" for moisture and/or tracers.
  !     * the default is to borrow around a latitude circle first if possible
  !     * and then fill holes if necessary. the resultant hole-fill for
  !     * level is stored in qaddrol/xaddrol and subsequently corrected for
  !     * in spectral space.
  !     * if not running with spectral correction for hole-filling, we
  !     * subtract off the hole-fill quantity before calculating the physics
  !     * tendency and then set qaddrol/xaddrol=0 so that there will be no
  !     * correction in spectral space.
  !     * this option is ignored for "QHYB".
  !
  logical :: speccor !<
  data speccor/.true./
  !
  type(physici_signature_type) :: physici_entry_checkpoint
  type(physici_signature_type) :: physici_exit_checkpoint

  !===========================================================================
  !     * define advected timestep based on dt passed into core15pf, since dt
  !     * can be either be delt or delt/2(latter for time=0 only).
  !
  dtadv = 2. * dt
  rcdt    = 1./dtadv
  fac     = 1./(grav * dtadv)
  msg     = ilev - levs
  savemon = 1./real(ismon)
  saverad = 1./real(israd)
  !
  !     * initialize conservation arrays to 0..
  !
  qaddrol(il1:il2,1:ilev)   = 0.0
  xaddrol(il1:il2,1:ilev, :) = 0.0
  !
  call phys_arrays_constructor(phys_arrays)

  if (phys_diag%switch_cosp_diag) then
     call allocate_cosp_acc_arrays(ilg,ilev,nxloc, &
                                   nceres,misr_n_cth, &
                                   a_nummodistaubins, &
                              a_nummodispressurebins, &
                                a_nummodisreffliqbins, &
                                 a_nummodisrefficebins)
     call allocate_cosp_swath_acc_arrays(ilg,ilev,nxloc,nceres)
  end if

  call phys_arrays_setup(phys_arrays, ioff, il1, il2, ioffz, il1z, kount, kstart)
  !
  !     * calculate relevant arrays, to be passed to physics..
  !
  do i = il1,il2
    radj(i)    = radjpak(ioff + i)
    cosj(i)    = cos(radj(i))
    wj(i)      = wjpak(ioff + i)
    dlon(i)    = dlonpak(ioff + i)
    radjn(i)   = radj(i)
    arearow(i) = 4.0 * pi * (rayon ** 2) * wj(i) * phys_arrays%flndrow(i)/(2.0 * real(lonsl))  ! m^2
  end do
  !
  !     * zero out physics tendencies for resulting accumulation
  !     * within physics.
  !
  allocate(corep_arr(psdlg_ind + ilg_tp))
  corep_arr = 0
  wtractg(1:ilg, 1:ilev, 1:ntrac)  = 0.0
  ttg   (1:ilg_tp,1:ilev)          => corep_arr(ttg_ind   :)
  estg  (1:ilg_tp,1:levs)          => corep_arr(estg_ind  :)
  tractg(1:ilg_tp,1:ilev,1:ntraca) => corep_arr(tractg_ind:)
  vtg   (1:ilg_tp,1:ilev)          => corep_arr(vtg_ind   :)
  utg   (1:ilg_tp,1:ilev)          => corep_arr(utg_ind   :)
  lnsp  (1:ilg_tp)                 => corep_arr(pressg_ind:)
  pg    (1:ilg_tp,1:ilev)          => corep_arr(pg_ind    :)
  cg    (1:ilg_tp,1:ilev)          => corep_arr(cg_ind    :)
  tg    (1:ilg_tp,1:ilev)          => corep_arr(tg_ind    :)
  esg   (1:ilg_tp,1:levs)          => corep_arr(esg_ind   :)
  tracg (1:ilg_tp,1:ilev,1:ntraca) => corep_arr(tracg_ind :)
  psdpg (1:ilg_tp)                 => corep_arr(psdpg_ind :)
  ug    (1:ilg_tp,1:ilev)          => corep_arr(ug_ind    :)
  vg    (1:ilg_tp,1:ilev)          => corep_arr(vg_ind    :)
  psdlg (1:ilg_tp)                 => corep_arr(psdlg_ind :)
  !
  !     * compute grid point values from spectral coeff.
  !     * convert wind images to real :: winds for physics and dynamics.
  !
  !     * even if doing semi-lagrangian transport, the transforms will convert
  !     * spectral moisture to the grid. however, this will not be used,
  !     * rather the routine cbatra2x will overwrite it with the correct
  !     * latitude slices extracted from the 3d moisture field, i.e. "ES3D",
  !     * for proper input into the physics routine. here we decided to let
  !     * fourf do its normal job in order not to interfere with the
  !     * fields being aligned in memory (for transform purposes), since
  !     * doing so would unduly increase computational time.
  !     * for tracers, the variable "NTRSPEC" is used to define sizes for
  !     * transforms, so only those actually being advected spectrally
  !     * are transformed.
  !
  call fourf(lnsp, four1p, nlevi, &
             ilh, lonsl, lmtotal, ifax, trigs, nlatj, ilat, joff)

  call imvrai2(ug, vg, psdlg, psdpg, &
               cosj, ilg_tp, lonp, ilev, rayon)
  !
  do i = 1,lonp
    pressg(i) = exp(lnsp(i))
  end do ! loop 120

  call sigcalh (dsgj, dshj, dlnsgj, d1sgj, a1sgj, b1sgj, &
                d2sgj, a2sgj, b2sgj, ilg, lonp, ilev,    &
                ptoit, pressg, ag, bg, ah, bh, alfmod)

  !
  !     * overwrite of above moisture/tracer fields if using s/l option.
  !     * call this even if there are no non-advected tracers for spectral
  !     * option since tracg must be copied into wtracg
  !
  itradv(:) = spc_tracers(:)%adv
  tr_xref(:) = spc_tracers(:)%xref
  call fillnaf(tracg, wtracg, tracna(1,inp), ioff, &
               ntrac, ntracn, ntrspec, itradv, ilev, ip0j, ilg_tp, ilg, il1, il2)
  !
  !     * define grid slice of layer definition for physics.
  !
  call levcal3 (sgbj, shtj, sgj,shj, dsgj, dshj, &
                ag, bg, ah, bh, acg, bcg, ach, bch, pressg, &
                ilev, ilev + 1, ilg, il1, il2, j, ptoit)

  ihymrg = 0
  ihyfrc = 0
  if (phys_options%gas_chem) then
    ! Set IHYMRG, the level index where the tropospheric hybrid tracers merge
    ! with the stratospheric mixing ratio tracers,
    ! and IHYFRC, the level index where the hybrid tracer is forced to zero.
    ! Exit the loop when pressure levels are too far into the troposphere.
    do l = 1, ilev
      if (ach(l)/1.0e5 + bch(l) < 0.3)  ihymrg = l
      if (ach(l)/1.0e5 + bch(l) < 0.02) ihyfrc = l
      if (ach(l)/1.0e5 + bch(l) > 0.3)  exit
    enddo
  endif
  !
  call calcw (wg, phys_arrays%ometrow, &
              cg, ug, vg, tg, psdlg, psdpg, pressg, &
              sgj, dsgj, dshj, dlnsgj, a1sgj, b1sgj, a2sgj, b2sgj, &
              db, ilev, ilg, ilg_tp, il1, il2)
  !==================================================================
  !     * calculate diagnostic hole-filling tendencies accumulated
  !     * over month, for both moisture and advected tracers.
  !     * note that this will be true for q or qhyb, due to use of
  !     * moisture/tracer variable (esg,wtracg) instead of q,x.
  !
  do l = msg + 1,ilev
    do i = il1,il2
      phys_arrays%qtpfrom(i) = phys_arrays%qtpfrom(i) + &
                      pressg(i) * dshj(i,l)/grav * &
                      max(smin - esg(i,l),0.) * savemon * rcdt
    end do
  end do
  !
  do n = 1,ntrac
    if (spc_tracers(n)%adv /= 0) then
      do l = 1,ilev
        do i = il1,il2
          phys_arrays%xtpfrom(i,n) = phys_arrays%xtpfrom(i,n) + &
                              pressg(i) * dshj(i,l)/grav * &
                              max(spc_tracers(n)%xmin - wtracg(i,l,n),0.) * savemon * rcdt
        end do
      end do
    end if
  end do
  !==================================================================
  if (phys_diag%qconsav) then

!     * for hybrid moisture variable, keep track of amount of
!     * specific humidity used in filling holes of hybrid
!     * moisture variable (incoming esg < smin, where smin is
!     * value of hybrid moisture variable at q=qmin) in array "QTPF".
!     * note that since one cannot determine a corresponding value
!     * of specific humidity for a negative value of es, the derivative
!     * (ds/dq) at q=qmin is used as an approximation.
!
      if (moist == nc4to8("QHYB") .or. moist == nc4to8("SLQB")) then
          dsodq = (smin/qmin) * ((smin/sref) ** spow)
          do l = msg + 1,ilev
          do il = il1,il2
              ds  = max( smin - esg(il,l - msg) , 0. )
              dq = ds/dsodq
              phys_arrays%qtpfrow(il,l) = phys_arrays%qtpfrow(il,l) + dq * rcdt * saverad
          end do
          end do
      end if
  end if
  if (phys_diag%xconsav) then
!     * for hybrid tracer variable, keep track of amount of
!     * mixing ratio used in filling holes of hybrid
!     * tracer variable (incoming wtracg < xmin, where xmin is
!     * value of hybrid moisture variable at tmin) in array "XTPF".
!     * note that since one cannot determine a corresponding value
!     * of tracer for a negative value of wtracg, the derivative
!     * (dx/dq) at tmin is used as an approximation.
!
      if (itrvar == nc4to8("QHYB") .or. itrvar == nc4to8("SLQB")) then
        do n = 1,ntrac
          if (spc_tracers(n)%adv /= 0) then
            if (spc_tracers(n)%xref == 0.) then
              dxodq = 1.
            else
              dxodq = (spc_tracers(n)%xmin / modl_tracers(n)%tmin) * &
                      ((spc_tracers(n)%xmin / spc_tracers(n)%xref) ** spc_tracers(n)%xpow)
            end if
            do l = 1,ilev
            do il = il1,il2
              dx  = max(spc_tracers(n)%xmin - wtracg(il,l,n) , 0. )
              dq = dx/dxodq
              phys_arrays%xtpfrow(il,l,n) = phys_arrays%xtpfrow(il,l,n) + dq * rcdt * saverad
            end do
            end do
          end if
        end do
      end if
  end if
  !=================================================================
  !     * get specific humidity on grid from moisture variable.
  !
  call hscala5 (qg, esg, il1, il2, ilg, ilg_tp, ilev, levs, &
                moist, .false., sref, spow, qmin, smin)
  !
  !     * conversion of tracer variable (wtracg) to mixing ratio.
  !
  do n = 1,ntrac
    !
    !       * if species is not being advected, then value represents
    !       * mixing ratio and therefore no conversion should be
    !       * done. we trick this by calling routine with "   Q".
    !
    if (spc_tracers(n)%adv == 0 .or. spc_tracers(n)%xref == 0.) then
      itrick = nc4to8("   Q")
    else
      itrick = itrvar
    end if
    call hscala5(xg(1,1,n), wtracg(1,1,n), il1, il2, ilg, ilg, ilev, ilev, &
                 itrick, .false., spc_tracers(n)%xref, spc_tracers(n)%xpow, &
                 modl_tracers(n)%tmin, spc_tracers(n)%xmin)
  end do
  !==================================================================
  !     * moisture correction section.
  !
  if (moist == nc4to8("   Q")) then
    !
    !         * fill in "HOLES" in moisture field (i.e. values in carried
    !         * moisture levels having qg<qmin).
    !
    do l = msg + 1,ilev
      if (speccor) then
        call holefil3(qg(1,l), qaddrol(1,l), qmin, ilg, lonsl, il1, il2)
      else
        do i = il1,il2
          qaddrol(i,l) = max(qmin - qg(i,l),0.)
          qg(i,l)      = max(qg(i,l),qmin)
        end do
      end if
     if (phys_diag%qconsav) then
        do i = il1,il2
           phys_arrays%qtpfrow(i,l) = phys_arrays%qtpfrow(i,l) + qaddrol(i,l) * rcdt * saverad
        end do
     end if
    end do

  else if (moist == nc4to8("QHYB")) then
    !
    !         * conserve moisture based on ratio of time-stepped
    !         * global precipitable water (taking into account global e-p)
    !         * to actual global precipitable water derived from specific
    !         * humidity gaussian quadrature on grid (lagged by 2 timesteps
    !         * avoid de-coupling).
    !
    !         * moisture conservation for s/l will be done else where
    !         * (i.e., just before the actual s/l time step, in the
    !         * main gcm driver).

    do l = msg + 1,ilev
      do il = il1,il2
        qold  = qg(il,l)
        afact = (1. - qsclm) * qsrcm * phys_arrays%qwfmrol(il,l) + qsclm
        qg(il,l) = qg(il,l) * (1. + (qsrcrm1 - 1.) * afact)
        dq    = qg(il,l) - qold
        const = dshj(il,l) * pressg(il) * fac
        phys_arrays%qtphrom(il) = phys_arrays%qtphrom(il) + const * dq * savemon
        if (phys_diag%qconsav) then
           dq2           = dq * dq
           phys_arrays%qtphrow(il,1) = phys_arrays%qtphrow(il,1) + const * dq * saverad
           phys_arrays%qtphrow(il,2) = phys_arrays%qtphrow(il,2) + const * dq2 * saverad
        end if
      end do
    end do
  end if

  !
  !     * set lower bound on qg at kount=0 in case initialization inadequate.
  !     * add offset at kount=0.
  !
  if (kount == 0) then
    do l = 1,ilev
      do il = il1,il2
        qg(il,l) = max(qg(il,l),2.e-6)
        qg(il,l) = qg(il,l) + qmin
      end do
    end do
  end if
  !======================================================================
  !     * tracer correction section.
  !
  do n = 1,ntrac
    if (spc_tracers(n)%adv /= 0) then
      if (phys_options%specified_co2) then
        if (n == ico2) then
          cycle
        end if
      end if
      if (itrvar == nc4to8("   Q") .or. spc_tracers(n)%xref == 0.) then
        !
        ! * Fill in "HOLES" in tracer field if tracer variable is specific
        ! * concentration. The array XADDROL represents the tracer quantity
        ! * added to the system.
        ! * When gas-phase chemistry is active, skip the call to holefil3. In
        ! * this case, XADDROL carries the mass added to fill holes regardless
        ! * of whether SPECCOR is true or false.
        !
        do l = 1,ilev
          if (speccor .and. .not. phys_options%gas_chem) then
            call holefil3( xg(1,l,n), xaddrol(1,l,n), modl_tracers(n)%tmin, &
                           ilg, lonsl, il1, il2)
          else
            do i = il1,il2
              xaddrol(i,l,n) = max(modl_tracers(n)%tmin - xg(i,l,n),0.)
              xg     (i,l,n) = max(xg(i,l,n), modl_tracers(n)%tmin)
            end do
          end if

          if (phys_diag%xconsav) then
             do i = il1,il2
               phys_arrays%xtpfrow(i,l,n)   = phys_arrays%xtpfrow(i,l,n) + &
                              xaddrol(i,l,n) * rcdt * saverad
             end do
          end if
        end do
      end if
      !
      ! * Conserve tracer based on the ratio of time-stepped global tracer
      ! * to actual tracer amount, derived from Gaussian quadrature on grid
      ! * (lagged by two timesteps to avoid de-coupling).
      ! * In general, treat non-hybrid tracers "Q" in the same way as "QHYB"
      ! * tracers with respect to conservation.
      ! * NB: When gas-phase chemistry is active, consider only hybrid tracers
      ! *     and CO2!
      !
      if (.not. phys_options%gas_chem   &
          .or. (phys_options%gas_chem .and. &
                 (itrvar/=nc4to8("   Q") .and. spc_tracers(n)%xref>0.0 &
                  .or. modl_tracers(n)%name == " CO2")) ) then
        do l = 1,ilev
          do il = il1,il2

            xold  = xg(il,l,n)
            afact = (1. - xsclm(n)) * xsrcm(n) * phys_arrays%xwfmrol(il,l,n) &
                  + xsclm(n)
            xg(il,l,n) = xg(il,l,n) * (1. + (xsrcrm1(n) - 1.) * afact)
            dx    = xg(il,l,n) - xold
            const = dshj(il,l) * pressg(il) * fac
            phys_arrays%xtphrom(il,n) = phys_arrays%xtphrom(il,n) &
                                      + const * dx * savemon
            if (phys_diag%xconsav) then
              dx2 = dx * dx
              phys_arrays%xtphrow(il,1,n) = phys_arrays%xtphrow(il,1,n) &
                                          + const * dx * saverad
              phys_arrays%xtphrow(il,2,n) = phys_arrays%xtphrow(il,2,n) &
                                          + const * dx2 * saverad
            end if
          end do
        enddo   ! end loop over ILEV
      endif  ! end conditional on gas-phase chemistry consideration
    end if
  enddo   ! end loop over NTRAC
  !
  if (phys_options%gas_chem) then
    ! Force the sum of certain tracers to be equal to that of the larger
    ! family, and turn off any mass correction for those tracers
    ! constrained by the larger family.
      call trregrpa (xg, xaddrol, il1, il2)
  endif
  !
  ! * Add offset at kount=0.
  !
  if (kount == 0) then
    do n = 1,ntrac
      do l = 1,ilev
        do il = il1,il2
            xg(il,l,n) = xg(il,l,n) + modl_tracers(n)%tmin
        end do
      end do
    end do
  end if
  !
  !     * initialize angle to due e-w for gwd launching to zero for agcm.
  !     * this will **not** be true for rcm wrapper !
  !
  phys_arrays%phierow = 0.
  !
  !     * set debug "HOOKS".
  !
  call physici_entry_checkpoint%capture(              &
    xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg,        &
    wg, qg, qtg, qorow, pressg, shtj, sgj, shj, sgbj, &
    radjn, arearow, dlon, il1, il2 )
  !
  !     * perform physics calculations.
  !
  call physici (j, qg, tg, xg, ug, vg, pressg, wg,     &
                qorow, xorow, qtg, ttg, xtg, utg, vtg, &
                sgj, shj, sgbj, shtj, dsgj, dshj,      &
                radjn, arearow, dlon, dtadv,           &
                lev, il1, il2, ilg_tp, phys_arrays,    &
                ! These are non-zero when gas-phase chemistry is active
                ihymrg, ihyfrc)

  call physici_exit_checkpoint%capture(               &
    xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg,        &
    wg, qg, qtg, qorow, pressg, shtj, sgj, shj, sgbj, &
    radjn, arearow, dlon, il1, il2 )

  !======================================================================
  !
  ! save instantaneous surface pressure for output

  do il=il1,il2
    phys_arrays%psrol(il)     = pressg(il)
  end do ! il
  !

  do n = 1,ntrac
    if (n == ico2 .and. phys_options%decoupled_bgc_co2) then
!      for c4mip radiatively coupled simulation make ocean see pi co2
!      i.e. biogeochemistry is decoupled
       do il = il1, il2
          phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+284.317*1.5188126*1.e-6/real(isbeg)
       end do
    else
       do il = il1, il2
          phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+xorow(il,ilev,n)/real(isbeg)
       end do
    end if
  end do

  if (.not.speccor) then
    !
    ! * If not running with spectral correction for hole-filling, we subtract
    ! * the hole-fill quantity before calculating the new model variable for
    ! * moisture and tracers. Then we set {qaddrol,xaddrol}=0 so that there
    ! * will be no correction in spectral space.
    ! * This option is ignored for "QHYB".
    !
    if (moist == nc4to8("   Q")) then
      do l = msg + 1,ilev
        do il = il1,il2
          qorow  (il,l) = qorow(il,l) - qaddrol(il,l)
          qaddrol(il,l) = 0.
        end do
      end do
    end if
    !
    do n = 1,ntrac
      if (itrvar == nc4to8("   Q") .or. &
          (itrvar == nc4to8("QHYB") .and. spc_tracers(n)%xref == 0.) ) then
        do l = 1,ilev
          do il = il1,il2
            xorow  (il,l,n) = xorow(il,l,n) - xaddrol(il,l,n)
            xaddrol(il,l,n) = 0.
          end do
        end do
      end if
    end do
  end if
  !
  if (phys_options%gas_chem) then
    ! Reflect changes in the concentration of individual advected species
    ! in the concentration of the larger family.
    call trregrpb (xorow, il1, il2)
  endif
  !
  ! * Model variable tendencies.
  ! * ** note ! ** If not running with hybrid variable, typically ESTG will be
  ! *              identical to QTG and WTRACTG will be identical to XTG
  ! *              (assuming ilev=levs for moisture).
  !
  call tendcl8(estg, esg, qorow, ilg_tp, ilg, il1, il2, ilev, levs, &
               dtadv, moist, sref, spow)
  !
  ! * Calculate vertical integral of absolute value of hybrid moisture tendency.
  !
  do l = msg + 1,ilev
    do i = il1,il2
      phys_arrays%qtptrom(i) = phys_arrays%qtptrom(i) + &
                      pressg(i) * dshj(i,l)/grav * max(estg(i,l),0.) * savemon
    end do
  end do
  !
  do n = 1,ntrac
    !
    ! * If species is not being advected, then the value represents the mixing
    ! * ratio and therefore no conversion should be done.
    ! * We "trick" this by calling the routine with "   Q".
    !
    if (spc_tracers(n)%adv == 0 .or. spc_tracers(n)%xref == 0.) then
      itrick = nc4to8("   Q")
    else
      itrick = itrvar
    end if
    call tendcl8(wtractg(1,1,n), wtracg(1,1,n), xorow(1,1,n), &
                 ilg, ilg, il1, il2, ilev, ilev, &
                 dtadv, itrick, spc_tracers(n)%xref, spc_tracers(n)%xpow)
    !
    ! * Calculate vertical integral of absolute value of hybrid tracer tendency.
    !
    do l = 1,ilev
      do il = il1,il2
        phys_arrays%xtptrom(il,n) = phys_arrays%xtptrom(il,n) + &
                          pressg(il) * dshj(il,l)/grav * &
                          max(wtractg(il,l,n),0.) * savemon
      end do
    end do
  end do
  !=======================================================================
  ! * Moisture conservation section.
  !
  if (moist /= nc4to8("   Q")) then
    !
    ! Calculate integrated sources/sinks for moisture conservation at next step.
    !
    do l = 1,ilev
      do il = il1,il2
        qaddrol(il,l) = qtg(il,l)
      end do
    end do
  end if
!
! * calculate accumulated mean and variance of physics moisture source/sinks.
!
  if (phys_diag%qconsav) then
    do l = 1,ilev
      do il = il1,il2
        const         = dshj(il,l) * pressg(il) * fac
        dq            = qtg(il,l) * dtadv
        dq2           = dq * dq
        phys_arrays%qaddrow(il,1) = phys_arrays%qaddrow(il,1) + const * dq * saverad
        phys_arrays%qaddrow(il,2) = phys_arrays%qaddrow(il,2) + const * dq2 * saverad
      end do
    end do
  end if
!
!     * calculate accumulated variance of physics tracer source/sinks.
!
  if (phys_diag%xconsav) then
    do n = 1,ntrac
      do l = 1,ilev
        do il = il1,il2
          const           = dshj(il,l) * pressg(il) * fac
          dx              = xtg(il,l,n) * dtadv
          dx2             = dx * dx
          phys_arrays%xaddrow(il,1,n) = phys_arrays%xaddrow(il,1,n) + const * dx * saverad
          phys_arrays%xaddrow(il,2,n) = phys_arrays%xaddrow(il,2,n) + const * dx2 * saverad
        end do
      end do
    end do
  end if
  !
  !     * calculate global integrals of moisture/tracer to be used
  !     * in conservation. note that this is done else where (core15si)
  !     * for s/l variables.
  !
  iqen = 0
  iten = 0
  if (moist /= nc4to8("SL3D") .and. moist /= nc4to8("SLQB"))   iqen = 1
  if (itrvar /= nc4to8("SL3D") .and. itrvar /= nc4to8("SLQB")) iten = 1
  !
  !     * magnitudes of local mass correction. the goal is
  !     * to calculate the correction proportional to the time rate of
  !     * change in mixing ratios owing to transport and horizontal diffusion.
  !     * in this case, the time rate of change due to physical processes
  !     * is used as a proxy for the change in mixing ratios.
  !
  do l = 1,ilev
    do il = il1,il2
      phys_arrays%qwfmrol(il,l) = phys_arrays%qwf0rol(il,l)
      phys_arrays%qwf0rol(il,l) = abs(qtg(il,l))
    end do
  end do
  !
  icutoff = 1
  do n = 1,ntrac
    do l = 1,ilev
      do il = il1,il2
        if (abs(phys_arrays%xwf0rol(il,l,n)) > 1.e-20) icutoff = 0
      end do
    end do
  end do
  if (icutoff == 1) then
    tctoff = 1.e-20
  else
    tctoff = 0.
  end if
  do n = 1,ntrac
    do l = 1,ilev
      do il = il1,il2
        phys_arrays%xwfmrol(il,l,n) = phys_arrays%xwf0rol(il,l,n)
        !
        !         * for general tracers, the tendency used for conservation is
        !         * based on mmr, but for co2 in the context of the carbon
        !         * cycle, it is based on tracer density (kg/m3).
        !
        tendfac = xtg(il,l,n)
        if (n == ico2) then
          tendfac = xtg(il,l,n) * pressg(il) * shj(il,l)/(rgas * tg(il,l))
        end if
        phys_arrays%xwf0rol(il,l,n) = max(abs(tendfac),tctoff)
      end do
    end do
  end do
  !
  !     * save physics grid results into pak arrays.
  !
  call phys_arrays_pack(phys_arrays, ioff, il1, il2, ioffz, il1z, kount)
  !
! cosp output
! put the accumulating arrays from cosp into the output arrays
  if (phys_diag%switch_cosp_diag) then
     call canam_cosp_output(ioff, il1, il2, ilev)

     call deallocate_cosp_acc_arrays()
     call deallocate_cosp_swath_acc_arrays()
  end if
  !
  !     * call fillnab even if there are no non-advected tracers for spectral
  !     * option since the advected tracers in wtractg must be copied into
  !     * tractg.
  !
  call fillnab(tracna(1,inp), wtractg, tractg, dtadv, ioff, &
               ntrac, ntracn, ntrspec, itradv, ilev, ip0j, ilg, ilg_tp, il1, il2)
  !
  ! * finally, compute contributions to global integrals for this pass.
  !
  call enerqx4(totenerj(1,4,j), qmomj(1,j), phys_arrays%qwf0rol, &
               scalj(1,j), tracolj (1,1,j), tmomj(1,1,j),        &
               phys_arrays%xwf0rol, tscalj(1,1,j),               &
               xorow, ntrac, iten, qorow, pressg, iqen,          &
               dshj, il1, il2, ilg, ilev, lonsl, wj)

  call ener9  (totenerj(1,1,j), totenerj(1,2,j), totenerj(1,3,j), &
               totenerj(1,5,j), totenerj(1,6,j),                  &
               tficxj(1,1,j), tphsxj(1,1,j), xaddrol, xtg,        &
               tr_xref, ntrac, itrvar, tficqj(1,j), qaddrol,      &
               pg, cg, tg, ug, vg, pressg,                        &
               moist, dsgj, dshj, ilg, ilg_tp, il1, il2, ilev, lonsl, wj)
  !
  ! * Do quadrature for bwgk and qfso. fractions in
  ! * quadrature for lakes fresh water conservation.
  !
  do il = 1,lonp
    wx      = 0.5 * wj(il)/real(lonsl)
    bwgk(j) = bwgk(j) + wx * phys_arrays%bwgkrol(il) * phys_arrays%farerot(il,iulak)
    qfso(j) = qfso(j) + wx * phys_arrays%qfsorol(il) * phys_arrays%farerot(il,iowat)
  end do
  !
  ! * Do quadrature for xsfx and sampled xtvi
  !
  do n = 1,ntrac
    do il = 1,lonp
      wx      = 0.5 * wj(il)/real(lonsl)
      xsfx(n,j) = xsfx(n,j) + wx * phys_arrays%xsfxrow(il,n)
      xtvi(n,j) = xtvi(n,j) + wx * phys_arrays%xtviros(il,n)
    end do
  end do
  !
  ! * Rescale tendency terms in old tradition.
  !
  call vraimap(vtg, utg, ilg, lonp, ilev, cosj, rayon)
  !
  ! * Fourier transform of physics grid tendencies.
  !
  call fourb (fourp1, ttg, nlevo, ilh, nlatj, ilat, joff, lmtotal, &
              lonsl, ifax, trigs)

  deallocate(corep_arr)
  call phys_arrays_destructor(phys_arrays)

  return
end subroutine core18p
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
end module core18p_mod
