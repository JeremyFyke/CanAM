#include "cppdef_config.h"
!! --- NEW: #define gaschem

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine rstarth( in,  lu, lc, lg, lo, lf, lair, ls, lh, lx,             &
                    lsw, llw, lct, lgt, lctem, lswt, llwt, ltket, lsa,     &
                    lev, ibuf, idat, ijpak, kount, lrlmt, khem, sg, sh,    &
                    delt,iday, lday, mday,  mdayt, ndays,  nsecs,  avgps,  &
                    lay, icoord,  ptoit,  moist, itrvar, indxa,            &
                    indxna,   tnap,   tnam, itrlvs, itrlvf, ivtau,         &
                    p, c, t, es, pm, cm, tm, esm,                          &
                    ps, psm, phis, trac, tracm, gll,lsrtotal,              &
                    xsrcrat, xsrcrm1, xpp, xp0, xpm, tficxm,               &
                    xsrc0,  xsrcm, xscl0,  xsclm,  tmin, xref, xpow, xmin, &
  ! Required for gas-phase chemistry but optional, ie can be undefined
                    lsad, lace )
  !
  !     * Mar 05/2021 - B.Winter     Add support for chemistry tracers.
  !     * feb 04/2019 - s.kharin.    - use xc* records only in free-co2 runs.
  !     * Dec 04/2018 - M.Lazare.    - Pass in and declare XMIN (bug that it wasn't done before,
  !     *                              but not used currently since co2 is not a hybrid tracer).
  !     * nov 03/2018 - j.cole       - remove radiative forcing flux variables since diagnostic
  !     * nov 20/2018 - m.lazare.    - ensure eco2pak and eco2pal are defined for all cases.
  !     * nov 11/2018 - s.kharin     - add read/write of xsfxcorr.
  !     * aug 19/2018 - m.lazare.    - store co2_ppm equivilent values in {trac,tracm} and
  !     *                              {xpp,xp0,xpm} for "specified_co2" case (cosmetic).
  !     *                              need to pass in xref and xpow.
  !     * aug 14/2018 - m.lazare.      remove maskpak,gtpal.
  !     * aug 14/2018 - m.lazare.      remove {gtm,sicp,sicm,sicnp,sicm}.
  !     * aug 01/2018 - m.lazare.      remove unused {res,gc}.
  !     * jul 30/2018 - m.lazare.      removed non-transient aerosol emission cpp blocks.
  !     * jul 27/2018 - m.lazare.      remove {com,csp,csn} parmsub variables.
  !     * may 04/2018 - s.kharin.    - replace putspn with putspnr (re-ordered spectral fields)
  !     * apr 19/2018 - m.lazare.    - add eco2 arrays (current and target).
  !     * nov 08/2017 - m.lazare.    - remove fnpat (only output and not accumulated).
  !     * aug 12/2017 - m.lazare.    - add fnpat.
  !     *                            - add lakes fields.
  !     *                            - wsnopat dimension changed from
  !     *                              to im to support use over
  !     *                              sea/lake ice.
  !     * aug 07/2017 - m.lazare.    - initial git.
  !     * mar 26/2015 - m.lazare.    final version for gcm18:
  !     *                            - unused {lsi,lhi} removed.
  !     *                            - unused {cstpal,cltpal} removed.
  !     *                            - add (for nemo/cice support):
  !     *                              obegpal,obwgpal,begopal,bwgopal,
  !     *                              begipal,hflipal,
  !     *                              hseapal,rainspal,snowspal.
  !     *                            - accumulated diagnostic fields (not
  !     *                              for coupler) are removed (many !).
  !     *                            - correct bug in labelling of llwt
  !     *                              index array (should be nbl, not nbs).
  !     *                            - call to new psizes_18.
  !     *                            - remove: ftilpak.
  !     *                            - add (for harmonization of field
  !     *                              capacity and wilting point between
  !     *                              ctem and class): thlwpat.
  !     *                            - add (for soil colour index look-up
  !     *                              for land surface albedo):
  !     *                              algdvpat,algdnpat,
  !     *                              algwvpat,algwnpat,socipat.
  !     *                            - add (for fractional land/water/ice):
  !     *                              salbpat,csalpat,emispak,emispat,
  !     *                              wrkapal,wrkbpal,snopako.
  !     *                            - add (for pla):
  !     *                              psvvpak,pdevpak,pdivpak,prevpak,
  !     *                              privpak.
  !     *                            - accumulated diagnostic fields not
  !     *                              used for coupler removed.
  !     * feb 04/2014 - m.lazare.    interim version for gcm18:
  !     *                            - use ntld instead of im
  !     *                              for class land tiles (im still
  !     *                              used for fields having components
  !     *                              from both land and water).
  !     *                            - flakpak,flndpak,gtpat,licnpak added.
  !     *                            - calls new compak12.
  !     *                            - pass in lctem and use to dimension
  !     *                              {co2cg1pat,co2cg2pat,co2cs1pat,co2cs2pat}
  !     *                              instead of lct.
  !     *                            - bugfix for {bbiopal,bshipal}
  !     *                              instead of {sbiopal,sshipal} in
  !     *                              wpkphs4 calls in bc section.
  !     *                            - new ibuf(4) labels, which were created
  !     *                              for the radiation restart fields and
  !     *                              are now passed in, are used instead of
  !     *                              lc for these fields (this includes
  !     *                              tiled ones as well).
  !     * nov 17/2013 - m.lazare.    remove erroneous second reference
  !     *                            to znpak (both read and write).
  !     * jul 13/2013 - m.lazare/    new version for gcm17:
  !     *               k.vonsalzen/ - fsf added as prognostic field
  !     *               j.cole/        rather than residual.
  !     *               m.namazi.    - many new aerosol diagnostic fields
  !     *                              for pam, including those for cpp options:
  !     *                              "pfrc", "xtrapla1" and "xtrapla2".
  !     *                            - due to the implementation of the mosaic
  !     *                              for class_v3.6, prognostic fields
  !     *                              were changed from pak/row to pat/rot,
  !     *                              with an extra "IM" dimension (for
  !     *                              the number of mosaic tiles).
  !     *                            - additional pak fields, and some
  !     *                              with corresponding pat arrays, are also read
  !     *                              are also read/written for the new
  !     *                              isnoalb=1 formulation:
  !     *                              (sno,an,tn,ref,rhon,zn,bcsn,depb}.
  !     *                            - the instantaneous band-mean values for
  !     *                              solar fields are now prognostic
  !     *                              as well: {fsdb,fsfb,csdb,csfb,fssb,fsscb}.
  !     *                            - the two constants for the
  !     *                              "specified_anncycle_co2_lowlev" cpp
  !     *                              option are now written out.
  !     *                            - revised calls to new psizes_17
  !     *                              and rstartg.
  !     *                            - removed "histemi" fields.
  !     * nb: the following are intermediate revisions to frozen gcm16 code
  !     *     (upwardly compatible) to support the new class version in development:
  !     * nov 08/2011 - m.lazare.    include im "level" dimension for tiles,
  !     *                            passing in and using ict and igt.
  !     * oct 07/2011 - m.lazare.    add: ga,gflx,hbl,ilmo,pet,rofb,rofs,
  !     *                                 ue,wtab.
  !     * jul 13/2011 - e.chan.      - add fare, thlq, thic. remove wgl, wgf.
  !     *                            - save packed tile (pat) versions of
  !     *                              selected class variables.
  !     *                            - add tpnd, zpnd, tav, qav, wsno, tsfs.
  !     *                            - remove dzg,porg.
  !     * may 07/2012 - m.lazare/    previous version rstartf for gcm16:
  !     *               k.vonsalzen/ - flgpal_r replaces fdlpal_r
  !     *               j.cole/        for radiative forcing.
  !     *               y.peng.      - "LC" replaces "LH" in calls
  !     *                              to rpkphs4/wpkphs4 for csalpal.
  !     *                            - remove {fsa,fla,fstc,fltc} and
  !     *                              replace by {fsr,olr,fsrc,olrc}.
  !     *                            - additional mam radiation output
  !     *                              fields {fsan,flan}.
  !     *                            - additional correlated-k output
  !     *                              fields: "FLG", "FDLC" and "FLAM".
  !     * may 05/2010 - m.lazare/    previous version rstartei for gcm15i:
  !     *               j.cole/      - lh becomes lc for vertical index
  !     *               l.solheim/     array for salbpal(ie 1,2,3,4).
  !     *               k.vonsalzen/ - "XL"->"XK" for xsrfpak name and
  !     *               v.arora.       add new xsrfpal array with name "XL".
  !     *                            - if vtau is missing from the restart
  !     *                              then all 4 fields associated with
  !     *                              "%df explvol" are missing and the
  !     *                              fields created in section 0
  !     *                              of the model are used. in this way,
  !     *                              the model can be started from a
  !     *                              restart which has, or doesn't have,
  !     *                              the explosive volcanoes.
  !     *                            - update directives replaced by
  !     *                              cpp directives.
  !     * feb 21/2009 - m.lazare.    previous version rstarteh for gcm15h:
  !     *                            - removes calculation of qctoff from
  !     *                              model and calculates tctoff for
  !     *                              tracers which **only** has a lower
  !     *                              bound applied during spin-up.
  !     *                              previous value was much too high
  !     *                              and only needed during spin-up.
  !     *                            - add new fields for emissions: eoff,
  !     *                              ebff,eobb,ebbb.
  !     *                            - add new fields for diagnostics of
  !     *                              conservation: qtpt,xtpt.
  !     *                            - add new field for chemistry: sfrc.
  !     *                            - add new diagnostic cloud fields
  !     *                              (using optical depth cutoff):
  !     *                              cldo (both pak and pal).
  !     *                            - reorganize emission forcing fields
  !     *                              dependant whether are under
  !     *                              historical emissions (%df histemi)
  !     *                              or not.
  !     *                            - add fields for explosive volcanoes:
  !     *                              vtau and trop under control of
  !     *                              "%DF EXPLVOL". each have both pak
  !     *                              and pal.
  !     *                            - a module "SOLVAR2" is "USED" to
  !     *                              obtain new values of "SOLVTS" for
  !     *                              solar variability.
  !     *                            - now uses psizes_15h.
  !     * apr 21/2008 - l.solheim/   previous version rstarteg for gcm15g:
  !     *               m.lazare/    -  add new radiative forcing arrays
  !     *               k.vonsalzen/    (under control of "%DF RADFORCE").
  !     *               x.ma.        - new diagnostic fields: wdd4,wds4,edsl,
  !     *                              esbf,esff,esvc,esve,eswf along with
  !     *                              tdem->edso (under control of
  !     *                              "XTRACHEM"), as well as almx,almc
  !     *                              and instantaneous clwt,cidt.
  !     *                            - new aerocom forcing fields:
  !     *                              ebwa,eowa,eswa,eost (each with accumulated
  !     *                              and target),escv,ehcv,esev,ehev,
  !     *                              ebbt,eobt,ebft,eoft,esdt,esit,esst,
  !     *                              esot,espt,esrt.
  !     *                            - pass in and use "LF" integer :: label array
  !     *                              for aerocom.
  !     *                            - jbuf removed (not used).
  !     *                            - s/l code removed.
  !     *                            - remove unused: qtpn,utpm,vtpm,tsem,ebc,
  !     *                              eoc,eocf,eso2,evol,hvol.
  !     * jan 11/2006 - j.cole/      previous version pack7f for gcm15f:
  !     *               m.lazare.    - add isccp simulator fields from jason.
  !     * dec 22/2006 - f.majaess.  correct xit processing on sizes
  !     *                           (comparison to "MX").
  !     * nov 26/2006 - m.lazare.   calls new compak9f with two extra
  !     *                           fields ("DMC" and "SMC"), under
  !     *                           control of "%IF DEF,XTRALCONV".
  !     * sep 28/2006 - f.majaess   - replaces direct binary "DATA" record
  !     *                             writes by "PUTFLD2" calls.
  !     * sep 11/2006 - m.lazare.   calls "NAME2" instead of "NAME".
  !     * jun 01/2006 - m.lazare.   new version for gcm15f:
  !     *                           - "USES" psizes_15f instead of
  !     *                             psizes_15d.
  !     * may 07/2006 - m.lazare.   previous version rstartee for gcm15e.
  !     * dec 15/2005 - m.lazare/   previous version rstartef for gcm15d:
  !     *               k.vonsalzen.
  !
  !     * read or write re-start file for the ccrn gcm.
  !     * in = +1, read-in
  !     * in = -1, write-out
  !
  use psizes_19
  use phys_parm_defs, only: switch_gas_chem
  ! The following are needed for chemistry arrays on compak12.h
  use chem_params_mod, only : levssad,nlvarc,nchdg, nlso4,nsfcem,nvdep,nwflx

#if (defined(pla) && defined(pam))
  use compar
  use sdparm
#endif
  !
  implicit none

  real, intent(in) :: avgps
  real :: ch4_ppm
  real :: co2_ppm
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real :: f113_ppm
  real :: f114_ppm
  real :: f11_ppm
  real :: f12_ppm

  ! Variable names for default tracer index numbers
  integer :: ilwc
  integer :: iiwc
  integer :: ibco
  integer :: ibcy
  integer :: ioco
  integer :: iocy
  integer :: issa
  integer :: issc
  integer :: idua
  integer :: iduc
  integer :: idms
  integer :: iso2
  integer :: iso4
  integer :: ihpo
  integer :: ih2o
  integer :: ico2
  ! Additional tracer index values for gas-phase chemistry tracers
  integer :: itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb
  integer :: itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2
  integer :: itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy
  integer :: itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo
  integer :: ito3,itn1,itn2,itn3,itn4,itc1,itc6,itc3
  integer :: itc5,itbr,itbo,itob,itbn,itt6,ith0,ithh
  integer :: ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
! The following two tracers are used by both gas-phase chemistry and PAM, and
! need to be kept apart until there is a common module for all tracers.
#if defined gaschem
  integer :: itbc, itoc
#endif 
  integer, dimension(levssad), intent(in), optional :: lsad !< When using gas-phase chemistry, level information for stratospheric aerosol surface area
  integer, dimension(nlvarc), intent(in), optional  :: lace !< When using gas-phase chemistry, level information for aircraft emissions

  integer :: i
  integer :: ib
  integer :: ibufbad
  integer, intent(in) :: icoord
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: ijpak
  integer :: imdh
  integer :: imx
  integer, intent(in) :: in
  integer :: intsize
  integer :: ipios
  integer :: isavdts
  integer, intent(in) :: itrvar
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer :: iyear
  integer, intent(in) :: khem
  integer :: kk
  integer :: klen
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer :: l
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lday  !< Julian calendar day of next first-day-of-month \f$[day]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: lrlmt
  integer, intent(in) :: lu
  integer :: m
  integer :: machine
  integer, intent(in) :: mday  !< Julian calendar day of next mid-month \f$[day]\f$
  integer, intent(in) :: mdayt  !< Julian calendar day of next mid-month for forcing fields \f$[day]\f$
  integer, intent(in) :: moist
  integer :: msg
  integer :: mx
  integer :: myrssti
  integer :: n
  integer :: na
  integer :: nalev
  integer :: nam
  integer :: nc4to8
  integer, intent(in) :: ndays
  integer :: nn
  integer, intent(in) :: nsecs
  integer :: ntbs
  integer :: ntl4
  integer :: ntlc
  integer :: ntlcp1
  integer :: ntlg
  integer :: nwds
  real :: pinv
  real, intent(in) :: ptoit
  real :: qscl0
  real :: qsclm
  real :: qsrc0
  real :: qsrcm
  real :: qsrcrat
  real :: qsrcrm1
  real :: real_rest
  real :: real_zero
  real :: rmco2
  real :: solar_c
  real :: tficqm
  real :: wp0
  real :: wpm
  real :: wpp
  real :: xppcon
  real :: xxref
  real :: ygswgrd
  real :: offset_co2_mmr_lowlev
  real :: offset_co2_mmr_lowlevp
  parameter (imx=2000)

  real, dimension(imx) :: f !<
  !
  ! * Arrays in common with gcm program (see ensuing comments for array sizes).
  !
#include "compak12.h"

  complex, intent(inout), dimension(la,ilev) :: p !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev) :: c !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev) :: t !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,levs) :: es !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev) :: pm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev) :: cm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev) :: tm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,levs) :: esm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev,ntraca) :: trac !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la,ilev,ntraca) :: tracm !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ntrac) :: xsrcrat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xsrcrm1 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xpp !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xp0 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xpm !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: tficxm !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xsrc0 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xsrcm !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xscl0 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ntrac) :: xsclm !< Variable description\f$[units]\f$
  real, intent(in), dimension(ntrac) :: tmin   !< Lower bounds for each tracer in atmospheric model \f$[Kg/Kg]\f$
  real, intent(in), dimension(ntrac) :: xref !< Variable description\f$[units]\f$
  real, intent(in), dimension(ntrac) :: xpow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ntrac) :: xmin !< Variable description\f$[units]\f$

  complex, intent(in), dimension(la) :: ps !< Variable description\f$[units]\f$
  complex, intent(in), dimension(la) :: psm !< Variable description\f$[units]\f$
  complex, intent(in), dimension(la) :: phis !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilev) :: sg !<
  real, intent(in), dimension(ilev) :: sh !<
  !
  !     * work field for spectral i/o.
  !
  real, intent(in) :: gll(*) !< Variable description\f$[units]\f$

  integer, intent(in), dimension(ntraca) :: indxa !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ip0j,ilev,ntracn) :: tnap !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ip0j,ilev,ntracn) :: tnam !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntracn) :: indxna !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvs !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvf !< Variable description\f$[units]\f$

  !     * common block to hold information pertinent to mpi.
  !     * in particular, this is shared with the i/o routines (for input).
  !     * these variables are defined in section 0.
  !
  integer*4 :: mynode !<
  common /mpinfo/ mynode

  integer, dimension(8) :: jbuf !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilev) :: ls !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilev) :: lh !< Variable description\f$[units]\f$
  integer, intent(in), dimension(icanp1) :: lc !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ignd) :: lg !< Variable description\f$[units]\f$
  integer, intent(in), dimension(levoz) :: lo !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(levox) :: lx !<Variable description\f$[units]\f$
  integer, intent(in), dimension(levwf) :: lf !< Variable description\f$[units]\f$
  integer, intent(in), dimension(levair) :: lair !< Variable description\f$[units]\f$
  integer, intent(in), dimension(nbs) :: lsw !< Variable description\f$[units]\f$
  integer, intent(in), dimension(nbl) :: llw !< Variable description\f$[units]\f$
  integer, intent(in), dimension(levsa) :: lsa !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntld*icanp1) :: lct !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntld*ignd) :: lgt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntld*ictemp1) :: lctem !< Variable description\f$[units]\f$
  integer, intent(in), dimension(im*nbs) :: lswt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(im*nbl) :: llwt !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(im*ilev) :: ltket !<Variable description\f$[units]\f$

#if defined (cslm)
!
!     * internal work array for cslm lake levels for tlakpak i/o.
!
integer, dimension(nlklm) :: llake !<
#endif

  character(len=4) :: vnam !<

  integer, dimension(8) :: lwrk !<
  !
  !     * input/output work arrays (must be contiguous).
  !
  integer, intent(inout), dimension(8) :: ibuf !< Variable description\f$[units]\f$
  integer, intent(in), dimension(1) :: idat !< Variable description\f$[units]\f$
  !
  !     * spectral triangle information.
  !
  integer, intent(in) :: lsrtotal(2,lmtotal+1) !< Variable description\f$[units]\f$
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
  logical :: ok !<

  ! * common block for moisture conservation (shared with
  ! * gcm,physic,ingcm and enersv).
  !
  common /consq/ qsrcrat,qsrcrm1,wpp,wp0,wpm,tficqm,qsrc0,qsrcm, &
                qscl0,qsclm

  ! * common block for keeping track of "REAL" time, to be used
  ! * in amip-like runs.

  common /keeptim/ iyear,imdh,myrssti,isavdts
  !
  ! * radiation constants
  !
  real   :: n2o_ppm !<
  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
  !
  ! * common block to hold tracer indices.
  !
#if defined (pla)
  common /itrind/ ilwc,iiwc,idms,iso2,ihpo,ih2o
  common /itrind/ iso4,ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
  common /itrind/ ia01,ia02,ia03,ia04,ia05
  common /itrind/ ia06,ia07,ia08,ia09,ia10
  common /itrind/ ia11,ia12,ia13,ia14,ia15
  common /itrind/ ia16,ia17,ia18,ia19,ia20
  common /itrind/ ia21,ia22,ia23,ia24,ia25
  common /itrind/ ia26,ia27,ia28,ia29,ia30
  common /itrind/ ia31,ia32,ia33,ia34,ia35
  common /itrind/ ia36,ia37,ia38,ia39,ia40
  common /itrind/ ia41,ia42,ia43,ia44,ia45
  common /itrind/ ia46,ia47,ia48,ia49,ia50
  common /itrind/ igs6,igsp,ico2
#elif defined (gaschem)
  common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
  common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
  common /itrind/ itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb,  &
                  itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2,  &
                  itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy,  &
                  itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo,  &
                  ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3,  &
                  itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh,  &
                  ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#else
  common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
  common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
#endif
  !
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
  ! * common block to hold interpolated lowlevel co2 mmr
  ! * value under this option, passed from model driver.
  common /lowlco2/ offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
#endif
#endif
!
  integer :: itke
  integer :: ntket
  common /ivrt / itke

  data mx/imx/
  !
  ! * Machine constants for packing routines.
  ! * "MACHINE" has a value of 1 for 64-bit machines (integer :: size)
  ! * and a value of 2 for 32-bit machines (integer :: size).
  ! * "INTSIZE" is the ratio of the floating-point word size to
  ! * integer :: size (i.e. is unity unless running real*8 :: on a 32-bit
  ! * machine).
  !
  common /machtyp/ machine,intsize
  !
  ! * tracer correction computed as difference between tracer burdens
  ! * and cumulative surface flux.
  !
  real*8 :: xsfxt(ntrac) !<
  real*8 :: xsfxtc(ntrac) !<
  real*8 :: xtvit(ntrac) !<
  real*8 :: xtvit0(ntrac) !<
  real*8 :: xsfxcorr(ntrac) !<
  common /xsfxcorr/ xsfxt,xsfxtc,xtvit0,xtvit,xsfxcorr
  real*8 , dimension(5) :: xsfxw8 !<
  real, dimension(10) :: xsfxw !<
  equivalence (xsfxw8,xsfxw)

  !-----------------------------------------------------------------------

  msg = ilev - levs
  if (in == +1) then

    !                         ========================
    !                         ========================
    !                         * beginning of the job *
    !                         ========================
    !                         ========================

    !         *************************************************************
    !         * read in the spectral fields *******************************
    !         *************************************************************

    call setlab (ibuf,nc4to8("SPEC"),kount,-1,-1,la,1,lrlmt,0)

    do l=1,ilev
      call getspn (lu,p(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8("   P"),ls(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-1)
    end do ! loop 10
    !
    do l=1,ilev
      call getspn (lu,c(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8("   C"),ls(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-2)
    end do ! loop 20
    !
    do l=1,ilev
      call getspn (lu,t(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8("   T"),lh(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-3)
    end do ! loop 30
    !
    do l=1,levs
      call getspn (lu,es(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8("  ES"),lh(l+msg), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-4)
    end do ! loop 40
    !
    do l=1,ilev
      call getspn (lu,pm(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8(" PMA"),ls(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-5)
    end do ! loop 50
    !
    do l=1,ilev
      call getspn (lu,cm(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8(" CMA"),ls(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-6)
    end do ! loop 60
    !
    do l=1,ilev
      call getspn (lu,tm(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                          nc4to8("SPEC"),kount,nc4to8(" TMA"),lh(l), &
                          ok)
      if (.not.ok)  call xit('RSTARTH',-7)
    end do ! loop 70
    !
    do l=1,levs
      call getspn(lu,esm(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                         nc4to8("SPEC"),kount,nc4to8("ESMA"),lh(l+msg), &
                         ok)
      if (.not.ok)  call xit('RSTARTH',-8)
    end do ! loop 80

    call getspn (lu,ps  ,gll,latotal,lmtotal,la,lm,lsrtotal, &
                       nc4to8("SPEC"), kount, nc4to8("  PS"),-1, &
                       ok)
    if (.not.ok)  call xit('RSTARTH',-9)

    call getspn (lu,psm ,gll,latotal,lmtotal,la,lm,lsrtotal, &
                       nc4to8("SPEC"), kount, nc4to8(" PSM"),-1, &
                       ok)
    if (.not.ok)  call xit('RSTARTH',-10)

    call getspn (lu,phis,gll,latotal,lmtotal,la,lm,lsrtotal, &
                       nc4to8("SPEC"), kount, nc4to8("PHIS"),-1, &
                       ok)
    if (.not.ok)  call xit('RSTARTH',-11)

#if defined(pla)
    ! * Attempt to read tracers. If an insufficient number of tracers
    ! * is available in the restart file, omit all tracers and initialize
    ! * to zero. This will permit the use of a restart file from a simulation 
    ! * with bulk aerosols.
    !
    if (ntraca>0) then
      do na=1,ntraca
        n=indxa(na)
        call name2(nam,'X0',n)
        call fbuffin (-lu,lwrk,-8,kk,klen)
        if (kk>=0) then
               ibufbad=lwrk(3)
               go to 500
        end if
        backspace (lu)
        if (lwrk(3)/=nam) then
          write(6,*) 'RSTARTEH: X0',n,' not in restart file.'
          write(6,*) 'Setting all tracers to zero.'
          do nax=1,ntraca
            nx=indxa(nax)
            trac(:,:,nax)=tmin(nx)
            tracm(:,:,nax)=tmin(nx)
          end do
          tnap(:,:,:)=0.
          tnam(:,:,:)=0.
          goto 801
        end if
!
        do l=1,ilev
              call getspn(lu,trac(1,l,na),gll,latotal,lmtotal,la,lm, &
                     lsrtotal,nc4to8("SPEC"),kount,nam,lh(l), &
                     ok)
              if (.not.ok)  call xit('RSTARTH',-12)
        end do ! loop 82
      end do ! loop 81

      do na=1,ntraca
        n=indxa(na)
        call name2(nam,'XM',n)
        do l=1,ilev
          call getspn(lu,tracm(1,l,na),gll,latotal,lmtotal,la,lm, &
                     lsrtotal,nc4to8("SPEC"),kount,nam,lh(l), ok)
          if (.not.ok)  call xit('RSTARTH',-13)
       end do ! loop 84
      end do ! loop 83
    end if
!
    if (ntracn>0) then
      call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,0,0)
!
      do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'X0',n)
            ibuf(3) = nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call rpkphs4(lu,tnap(1,itrlvs(n),nn),nalev, &
                    ibuf,lonsl,nlat,ilat,nalev+1, &
                    lh(itrlvs(n)),gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
      end do
!
      do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'XM',n)
            ibuf(3) = nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call rpkphs4(lu,tnam(1,itrlvs(n),nn),nalev, &
                    ibuf,lonsl,nlat,ilat,nalev+1, &
                    lh(itrlvs(n)),gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
      end do
    end if
801 continue
#else
    if (ntraca>0) then
      do na=1,ntraca
      n=indxa(na)
      call name2(nam,'X0',n)
        do l=1,ilev
          call getspn(lu,trac(1,l,na),gll,latotal,lmtotal,la,lm, &
                     lsrtotal,nc4to8("SPEC"),kount,nam,lh(l), ok)
          if (.not.ok)  call xit('RSTARTH',-12)
        end do ! loop 86
      end do ! loop 85

      do na=1,ntraca
        n=indxa(na)
        call name2(nam,'XM',n)
        do l=1,ilev
          call getspn(lu,tracm(1,l,na),gll,latotal,lmtotal,la,lm, &
                     lsrtotal,nc4to8("SPEC"),kount,nam,lh(l), ok)
          if (.not.ok)  call xit('RSTARTH',-13)
        end do ! loop 88
      end do ! loop 87
    end if

    if (ntracn>0) then
      call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,0,0)
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'X0',n)
            ibuf(3) = nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call rpkphs4(lu,tnap(1,itrlvs(n),nn),nalev, &
                    ibuf,lonsl,nlat,ilat,nalev+1, &
                    lh(itrlvs(n)),gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
           end do
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'XM',n)
            ibuf(3) = nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call rpkphs4(lu,tnam(1,itrlvs(n),nn),nalev, &
                    ibuf,lonsl,nlat,ilat,nalev+1, &
                    lh(itrlvs(n)),gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
           end do
    end if
#endif

    !         *************************************************************
    !         * read the packed physics ***********************************
    !         *************************************************************

    call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,khem,0)

#if defined(pla)
    do i=1,100000
            call fbuffin (-lu,lwrk,-8,kk,klen)
            if (kk>=0) then
              ibufbad=lwrk(3)
              go to 500
            end if
            if (lwrk(3)==nc4to8("CSAL")) then
              backspace (lu)
              goto 802
            end if
    end do
802 continue
#endif
    ntbs=im*nbs
    ibuf(3) = nc4to8("CSAL")
    call rpkphs4(lu,csalpat,ntbs,ibuf,lonsl,nlat,ilat,lev,lswt, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SALB")
    call rpkphs4(lu,salbpat,ntbs,ibuf,lonsl,nlat,ilat,lev,lswt, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ntlc=ntld*ican
    ntlcp1=ntld*icanp1
    ibuf(3) = nc4to8("FCAN")
    call rpkphs4(lu,fcanpat,ntlcp1,ibuf,lonsl,nlat,ilat,lev,lct, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ALVC")
    call rpkphs4(lu,alvcpat,ntlcp1,ibuf,lonsl,nlat,ilat,lev,lct, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ALIC")
    call rpkphs4(lu,alicpat,ntlcp1,ibuf,lonsl,nlat,ilat,lev,lct, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LNZ0")
    call rpkphs4(lu,lnz0pat,ntlcp1,ibuf,lonsl,nlat,ilat,lev,lct, &
                       gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LAMX")
    call rpkphs4(lu,lamxpat,ntlc,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LAMN")
    call rpkphs4(lu,lamnpat,ntlc,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CMAS")
    call rpkphs4(lu,cmaspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ROOT")
    call rpkphs4(lu,rootpat,ntlc,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  AN")
    call rpkphs4(lu,  anpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" SNO")
    call rpkphs4(lu, snopat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  GT")
    call rpkphs4(lu,  gtpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EMIS")
    call rpkphs4(lu,emispat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("RHON")
    call rpkphs4(lu,rhonpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  TV")
    call rpkphs4(lu,  tvpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  TN")
    call rpkphs4(lu,  tnpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  TT")
    call rpkphs4(lu,  ttpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" WVL")
    call rpkphs4(lu, wvlpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" WVF")
    call rpkphs4(lu, wvfpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  MV")
    call rpkphs4(lu,  mvpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ntlg=ntld*ignd
    ibuf(3) = nc4to8("  TG")
    call rpkphs4(lu,  tgpat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("THLQ")
    call rpkphs4(lu,thlqpat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("THIC")
    call rpkphs4(lu,thicpat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("DPTH")
    call rpkphs4(lu,dpthpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" DRN")
    call rpkphs4(lu, drnpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SOCI")
    call rpkphs4(lu,socipat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("TBAS")
    call rpkphs4(lu,tbaspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SAND")
    call rpkphs4(lu,sandpat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CLAY")
    call rpkphs4(lu,claypat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ORGM")
    call rpkphs4(lu,orgmpat,ntlg,ibuf,lonsl,nlat,ilat,lev,lgt,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("TPND")
    call rpkphs4(lu,tpndpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ZPND")
    call rpkphs4(lu,zpndpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" TAV")
    call rpkphs4(lu, tavpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" QAV")
    call rpkphs4(lu, qavpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("WSNO")
    call rpkphs4(lu,wsnopat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" REF")
    call rpkphs4(lu, refpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("BCSN")
    call rpkphs4(lu,bcsnpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FARE")
    call rpkphs4(lu,farepat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ntl4=ntld*4
    ibuf(3) = nc4to8("TSFS")
    call rpkphs4(lu,tsfspat,ntl4,ibuf,lonsl,nlat,ilat,lev,lct,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    if (itke == 1) then
      ibuf(3) = nc4to8("TKEM")
      call rpkphs4(lu,tkempak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8(" XLM")
      call rpkphs4(lu, xlmpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
         if (.not.ok )  then
           ibufbad=ibuf(3)
           go to 500
         endif

         ibuf(3) = nc4to8("SVAR")
         call rpkphs4(lu,svarpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                      ok)
         if (.not.ok )  then
           ibufbad=ibuf(3)
           go to 500
         endif

         ntket=im*ilev
         ibuf(3) = nc4to8("XLMT")
         call rpkphs4(lu, xlmpat,ntket,ibuf,lonsl,nlat,ilat,lev,ltket, &
                      gll,ok)
         if (.not.ok )  then
           ibufbad=ibuf(3)
           go to 500
         endif
    endif

    ibuf(3) = nc4to8("FLND")
    call rpkphs4(lu,flndpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FLKR")
    call rpkphs4(lu,flkrpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FLKU")
    call rpkphs4(lu,flkupak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LRIM")
    call rpkphs4(lu,lrimpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LRIN")
    call rpkphs4(lu,lrinpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LUIM")
    call rpkphs4(lu,luimpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LUIN")
    call rpkphs4(lu,luinpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("BLAK")
    call rpkphs4(lu,blakpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("HLAK")
    call rpkphs4(lu,hlakpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LLAK")
    call rpkphs4(lu,llakpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LDMX")
    call rpkphs4(lu,ldmxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LZIC")
    call rpkphs4(lu,lzicpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
!
#if defined (cslm)

    ibuf(3) = nc4to8("DELU")
    call rpkphs4(lu,delupak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

          ibuf(3) = nc4to8("DTMP")
          call rpkphs4(lu,dtmppak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("EXPW")
          call rpkphs4(lu,expwpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("GRED")
          call rpkphs4(lu,gredpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("NLKL")
          call rpkphs4(lu,nlklpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RHOM")
          call rpkphs4(lu,rhompak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("T0LK")
          call rpkphs4(lu,t0lkpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("TKEL")
          call rpkphs4(lu,tkelpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          do l=1,nlklm
            llake(l)=l
          end do
          ibuf(3) = nc4to8("TLAK")
          call rpkphs4(lu,tlakpak,nlklm,ibuf,lonsl,nlat,ilat,lev,llake, &
                  gll,ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if
#endif
!
#if defined (flake)
    ibuf(3) = nc4to8("LSHP")
    call rpkphs4(lu,lshppak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

          ibuf(3) = nc4to8("LTAV")
          call rpkphs4(lu,ltavpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("LTIC")
          call rpkphs4(lu,lticpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("LTMX")
          call rpkphs4(lu,ltmxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("LTSN")
          call rpkphs4(lu,ltsnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("LTWB")
          call rpkphs4(lu,ltwbpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

    ibuf(3) = nc4to8("LZSN")
    call rpkphs4(lu,lzsnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
#endif

    ibuf(3) = nc4to8(" SNO")
    call rpkphs4(lu, snopak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EMIS")
    call rpkphs4(lu,emispak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  AN")
    call rpkphs4(lu,  anpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  TN")
    call rpkphs4(lu,  tnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" REF")
    call rpkphs4(lu, refpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("RHON")
    call rpkphs4(lu,rhonpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("BCSN")
    call rpkphs4(lu,bcsnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("DEPB")
    call rpkphs4(lu,depbpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CSAL")
    call rpkphs4(lu,csalpal, nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SALB")
    call rpkphs4(lu,salbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CSD")
    call rpkphs4(lu, csdpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CSF")
    call rpkphs4(lu, csfpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSDB")
    call rpkphs4(lu, fsdbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSFB")
    call rpkphs4(lu, fsfbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSSB")
    call rpkphs4(lu, fssbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CSDB")
    call rpkphs4(lu, csdbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CSFB")
    call rpkphs4(lu, csfbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSCB")
    call rpkphs4(lu,fsscbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("WRKA")
    call rpkphs4(lu, wrkapal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("WRKB")
    call rpkphs4(lu, wrkbpal,nbs,ibuf,lonsl,nlat,ilat,lev,lsw,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  OZ")
    call rpkphs4(lu,  ozpak,levoz,ibuf,lonsl,nlat,ilat,lev,lo,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" OZL")
    call rpkphs4(lu,  ozpal,levoz,ibuf,lonsl,nlat,ilat,lev,lo,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" O3C")
    call rpkphs4(lu,o3cpak,levozc,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("O3CL")
    call rpkphs4(lu,o3cpal,levozc,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CLDT")
    call rpkphs4(lu,cldtpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CLDO")
    call rpkphs4(lu,cldopal,1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    !--- read the label at the current file pointer then reposition
    !--- the pointer at the start of this label
    call fbuffin (-lu,jbuf,-8,kk,klen)
    if (kk>=0) then
      ibufbad=jbuf(3)
      go to 500
    end if
    backspace (lu)

    if (jbuf(3)/=nc4to8("CLDA")) then
      !--- if clda missing, set to cldt
      cldapal(:) = cldtpal(:)
    else

      ibuf(3) = nc4to8("CLDA")
      call rpkphs4(lu,cldapal,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                           gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
    end if

    ibuf(3) = nc4to8(" TFX")
    call rpkphs4(lu, tfxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" QFX")
    call rpkphs4(lu, qfxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CHFX")
    call rpkphs4(lu,chfxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CQFX")
    call rpkphs4(lu,cqfxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CBMF")
    call rpkphs4(lu,cbmfpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" HRL")
    call rpkphs4(lu, hrlpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" HRS")
    call rpkphs4(lu, hrspak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CLD")
    call rpkphs4(lu, cldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("TACN")
    call rpkphs4(lu,tacnpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  RH")
    call rpkphs4(lu,  rhpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CLW")
    call rpkphs4(lu, clwpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CIC")
    call rpkphs4(lu, cicpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CVAR")
    call rpkphs4(lu,cvarpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CVMC")
    call rpkphs4(lu,cvmcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CVSG")
    call rpkphs4(lu,cvsgpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ALMX")
    call rpkphs4(lu,almxpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ALMC")
    call rpkphs4(lu,almcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EOST")
    call rpkphs4(lu,eostpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("OSTL")
    call rpkphs4(lu,eostpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
    !
    ibuf(3) = nc4to8("ESCV")
    call rpkphs4(lu,escvpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EHCV")
    call rpkphs4(lu,ehcvpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ESEV")
    call rpkphs4(lu,esevpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
    ibuf(3) = nc4to8("EHEV")
    call rpkphs4(lu,ehevpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
!
#if defined transient_aerosol_emissions

    ibuf(3) = nc4to8("EWAL")
    call rpkphs4(lu,fbbcpak,levwf,ibuf,lonsl,nlat,ilat,lev,lf,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

          ibuf(3) = nc4to8("FWAL")
          call rpkphs4(lu,fbbcpal,levwf,ibuf,lonsl,nlat,ilat,lev,lf,gll, &
                ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("EAIR")
          call rpkphs4(lu,fairpak,levair,ibuf,lonsl,nlat,ilat,lev,lair, &
                gll,ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

    ibuf(3) = nc4to8("FAIR")
    call rpkphs4(lu,fairpal,levair,ibuf,lonsl,nlat,ilat,lev,lair, gll,ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

#if defined emists
      ibuf(3) = nc4to8("SAIR")
      call rpkphs4(lu,sairpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

          ibuf(3) = nc4to8("SSFC")
          call rpkphs4(lu,ssfcpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SBIO")
          call rpkphs4(lu,sbiopak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSHI")
          call rpkphs4(lu,sshipak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSTK")
          call rpkphs4(lu,sstkpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SFIR")
          call rpkphs4(lu,sfirpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SAIP")
          call rpkphs4(lu,sairpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSFP")
          call rpkphs4(lu,ssfcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SBIP")
          call rpkphs4(lu,sbiopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSHP")
          call rpkphs4(lu,sshipal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSTP")
          call rpkphs4(lu,sstkpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SFIP")
          call rpkphs4(lu,sfirpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OAIR")
          call rpkphs4(lu,oairpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSFC")
          call rpkphs4(lu,osfcpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OBIO")
          call rpkphs4(lu,obiopak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSHI")
          call rpkphs4(lu,oshipak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSTK")
          call rpkphs4(lu,ostkpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OFIR")
          call rpkphs4(lu,ofirpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OAIP")
          call rpkphs4(lu,oairpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSFP")
          call rpkphs4(lu,osfcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OBIP")
          call rpkphs4(lu,obiopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSPP")
          call rpkphs4(lu,oshipal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OSTP")
          call rpkphs4(lu,ostkpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OFIP")
          call rpkphs4(lu,ofirpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BAIR")
          call rpkphs4(lu,bairpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSFC")
          call rpkphs4(lu,bsfcpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BBIO")
          call rpkphs4(lu,bbiopak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSHI")
          call rpkphs4(lu,bshipak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSTK")
          call rpkphs4(lu,bstkpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BFIR")
          call rpkphs4(lu,bfirpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BAIP")
          call rpkphs4(lu,bairpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSFP")
          call rpkphs4(lu,bsfcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BBIP")
          call rpkphs4(lu,bbiopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSPP")
          call rpkphs4(lu,bshipal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BSTP")
          call rpkphs4(lu,bstkpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

      ibuf(3) = nc4to8("BFIP")
      call rpkphs4(lu,bfirpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
#endif
#endif
!
#if (defined (pla) && defined (pfrc))
      call fbuffin (-lu,lwrk,-8,kk,klen)
      if (kk>=0) then
        ibufbad=lwrk(3)
        go to 500
      end if
      backspace (lu)
      if (lwrk(3)/=nc4to8("BCDK")) then
        write(6,*) 'RSTARTH: PLA VARIABLES not in restart file.'
        write(6,*) 'Setting to zero.'
        bcdpfpak=0.
        bcdpfpal=0.
        amldfpak=0.
        amldfpal=0.
        reamfpak=0.
        reamfpal=0.
        veamfpak=0.
        veamfpal=0.
        fr1fpak =0.
        fr1fpal =0.
        fr2fpak =0.
        fr2fpal =0.
        ssldfpak=0.
        ssldfpal=0.
        ressfpak=0.
        ressfpal=0.
        vessfpak=0.
        vessfpal=0.
        dsldfpak=0.
        dsldfpal=0.
        redsfpak=0.
        redsfpal=0.
        vedsfpak=0.
        vedsfpal=0.
        bcldfpak=0.
        bcldfpal=0.
        rebcfpak=0.
        rebcfpal=0.
        vebcfpak=0.
        vebcfpal=0.
        ocldfpak=0.
        ocldfpal=0.
        reocfpak=0.
        reocfpal=0.
        veocfpak=0.
        veocfpal=0.
        zcdnfpak=0.
        zcdnfpal=0.
        bcicfpak=0.
        bcicfpal=0.
        goto 601
      end if

      ibuf(3) = nc4to8("BCDK")
      call rpkphs4(lu,bcdpfpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

          ibuf(3) = nc4to8("BCDL")
          call rpkphs4(lu,bcdpfpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("AMLK")
          call rpkphs4(lu,amldfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("AMLL")
          call rpkphs4(lu,amldfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RAMK")
          call rpkphs4(lu,reamfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RAML")
          call rpkphs4(lu,reamfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VAMK")
          call rpkphs4(lu,veamfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VAML")
          call rpkphs4(lu,veamfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("FR1K")
          call rpkphs4(lu,fr1fpak ,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("FR1L")
          call rpkphs4(lu,fr1fpal ,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("FR2K")
          call rpkphs4(lu,fr2fpak ,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("FR2L")
          call rpkphs4(lu,fr2fpal ,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSLK")
          call rpkphs4(lu,ssldfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("SSLL")
          call rpkphs4(lu,ssldfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RSSK")
          call rpkphs4(lu,ressfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RSSL")
          call rpkphs4(lu,ressfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VSSK")
          call rpkphs4(lu,vessfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VSSL")
          call rpkphs4(lu,vessfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("DSLK")
          call rpkphs4(lu,dsldfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("DSLL")
          call rpkphs4(lu,dsldfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RDSK")
          call rpkphs4(lu,redsfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RDSL")
          call rpkphs4(lu,redsfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VDSK")
          call rpkphs4(lu,vedsfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VDSL")
          call rpkphs4(lu,vedsfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCLK")
          call rpkphs4(lu,bcldfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCLL")
          call rpkphs4(lu,bcldfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RBCK")
          call rpkphs4(lu,rebcfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RBCL")
          call rpkphs4(lu,rebcfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VBCK")
          call rpkphs4(lu,vebcfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VBCL")
          call rpkphs4(lu,vebcfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OCLK")
          call rpkphs4(lu,ocldfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OCLL")
          call rpkphs4(lu,ocldfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("ROCK")
          call rpkphs4(lu,reocfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("ROCL")
          call rpkphs4(lu,reocfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VOCK")
          call rpkphs4(lu,veocfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VOCL")
          call rpkphs4(lu,veocfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("CDNK")
          call rpkphs4(lu,zcdnfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("CDNL")
          call rpkphs4(lu,zcdnfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCIK")
          call rpkphs4(lu,bcicfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

      ibuf(3) = nc4to8("BCIL")
      call rpkphs4(lu,bcicfpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
601   continue
#endif
! end conditional on cpp keys PLA and PFRC
!
    if (switch_gas_chem) then
    ! Read gas-phase tracers

      do n=1,nsfcem
        call name2(nam,'SE',n)
        ibuf(3) = nam
        call rpkphs4(lu,sfempak(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          goto 500
        endif
      enddo

      do n=1,nsfcem
        call name2(nam,'SL',n)
        ibuf(3) = nam
        call rpkphs4(lu,sfempal(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo

      ibuf(3) = nc4to8("ACEK")
      call rpkphs4(lu,acempak,nlvarc,ibuf,lonsl,nlat,ilat, nlvarc+1,lace,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("ACEL")
      call rpkphs4(lu,acempal,nlvarc,ibuf,lonsl,nlat,ilat, nlvarc+1,lace,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("SADI")
      call rpkphs4(lu,ssadpak,levssad,ibuf,lonsl,nlat,ilat,levssad+1,lsad, &
                   gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("SADM")
      call rpkphs4(lu,ssadpal,levssad,ibuf,lonsl,nlat,ilat, levssad+1,lsad, &
                   gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      do n=1,nwflx
        call name2(nam,'WF',n)
        ibuf(3) = nam
        call rpkphs4(lu,wflxpak(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo

      do n=1,nvdep
        call name2(nam,'VD',n)
        ibuf(3) = nam
        call rpkphs4(lu,vddppak(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo

      ibuf(3) = nc4to8("SCHM")
      call rpkphs4(lu,schmpak,   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("VDSF")
      call rpkphs4(lu,vdsfpak,   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      do n=1,nchdg
        call name2(nam,'CH',n)
        ibuf(3) = nam
        call rpkphs4(lu,chdgpak(1,1,n),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo

      ibuf(3) = nc4to8("CSD1")
      call rpkphs4(lu,csadpak(1,1,1),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("CSD2")
      call rpkphs4(lu,csadpak(1,1,2),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("AVSP")
      call rpkphs4(lu,avsppak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("SFSP")
      call rpkphs4(lu,sfsapak,ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("SFSL")
      call rpkphs4(lu,sfsapal,ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      ibuf(3) = nc4to8("CLIF")
      call rpkphs4(lu,clifpak,ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok )  then
        ibufbad=ibuf(3)
        go to 500
      endif

      do n=1,ntrac
        call name2(nam,'LT',n)
        ibuf(3) = nam
        call rpkphs4(lu,chltpak(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo

      do n=1,ntrac
        call name2(nam,'LS',n)
        ibuf(3) = nam
        call rpkphs4(lu,chlspak(1,n),  1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
        if (.not.ok )  then
          ibufbad=ibuf(3)
          go to 500
        endif
      enddo
    endif     ! end conditional on switch_gas_chem
!
    ibuf(3) = nc4to8("  SD")
    call rpkphs4(lu, envpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" GAM")
    call rpkphs4(lu, gampak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" PSI")
    call rpkphs4(lu, psipak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ALPH")
    call rpkphs4(lu,alphpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("DELT")
    call rpkphs4(lu,deltpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SIGX")
    call rpkphs4(lu,sigxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EDMS")
    call rpkphs4(lu,edmspak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("DMSO")
    call rpkphs4(lu,dmsopak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("EDML")
    call rpkphs4(lu,edmspal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("DMSL")
    call rpkphs4(lu,dmsopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  OH")
    call rpkphs4(lu,  ohpak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("H2O2")
    call rpkphs4(lu,h2o2pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  O3")
    call rpkphs4(lu,  o3pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" NO3")
    call rpkphs4(lu, no3pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("HNO3")
    call rpkphs4(lu,hno3pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" NH3")
    call rpkphs4(lu, nh3pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" NH4")
    call rpkphs4(lu,nh4pak,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" OHL")
    call rpkphs4(lu,  ohpal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("H2OL")
    call rpkphs4(lu,h2o2pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" O3L")
    call rpkphs4(lu,  o3pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("NO3L")
    call rpkphs4(lu, no3pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("HNOL")
    call rpkphs4(lu,hno3pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("NH3L")
    call rpkphs4(lu, nh3pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("NH4L")
    call rpkphs4(lu, nh4pal,levox,ibuf,lonsl,nlat,ilat,lev,lx,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SCLF")
    call rpkphs4(lu,sclfpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SCDN")
    call rpkphs4(lu,scdnpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SLWC")
    call rpkphs4(lu,slwcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("  GT")
    call rpkphs4(lu,  gtpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" GTA")
    call rpkphs4(lu, gtapak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" SIC")
    call rpkphs4(lu, sicpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSO")
    call rpkphs4(lu, fsopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CSZ")
    call rpkphs4(lu, cszpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("PBLH")
    call rpkphs4(lu,pblhpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSG")
    call rpkphs4(lu, fsgpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSD")
    call rpkphs4(lu, fsdpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSF")
    call rpkphs4(lu, fsfpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSV")
    call rpkphs4(lu, fsvpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSI")
    call rpkphs4(lu, fsipal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FSR")
    call rpkphs4(lu, fsrpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSRC")
    call rpkphs4(lu,fsrcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FDL")
    call rpkphs4(lu, fdlpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FDLC")
    call rpkphs4(lu,fdlcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" FLG")
    call rpkphs4(lu, flgpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSLO")
    call rpkphs4(lu,fslopal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FLAM")
    call rpkphs4(lu,flampal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSAM")
    call rpkphs4(lu,fsampal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FLAN")
    call rpkphs4(lu,flanpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("FSAN")
    call rpkphs4(lu,fsanpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" PAR")
    call rpkphs4(lu, parpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" OLR")
    call rpkphs4(lu, olrpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("OLRC")
    call rpkphs4(lu,olrcpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CSB")
    call rpkphs4(lu, csbpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" CLB")
    call rpkphs4(lu, clbpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("GICN")
    call rpkphs4(lu,gicnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SICN")
    call rpkphs4(lu,sicnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CLWT")
    call rpkphs4(lu,clwtpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("CICT")
    call rpkphs4(lu,cictpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("STMX")
    call rpkphs4(lu,stmxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("STMN")
    call rpkphs4(lu,stmnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SRHN")
    call rpkphs4(lu,srhnpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SRHX")
    call rpkphs4(lu,srhxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" SWX")
    call rpkphs4(lu, swxpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SWXU")
    call rpkphs4(lu,swxupak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SWXV")
    call rpkphs4(lu,swxvpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("PHIS")
    call rpkphs4(lu,phispak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("PBLT")
    call rpkphs4(lu,pbltpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" TCV")
    call rpkphs4(lu, tcvpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" VER")
    call rpkphs4(lu,ometpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" DET")
    call rpkphs4(lu,zdetpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("WTAB")
    call rpkphs4(lu,wtabpak,   1,ibuf,lonsl,nlat,ilat,lev,lg,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
    !
    ! * Read the label at the current file pointer, then reposition the
    ! * pointer at the start of this label.
    !
    call fbuffin (-lu,jbuf,-8,kk,klen)
    if (kk>=0) go to 500
    backspace (lu)
    if (jbuf(3)/=nc4to8(" CLB")) then
      do m=1,im
        clbpat (:,m) = clbpal(:)
        csbpat (:,m) = csbpal(:)
        csdpat (:,m) = csdpal(:)
        csfpat (:,m) = csfpal (:)
        fdlpat (:,m) = fdlpal (:)
        fdlcpat(:,m) = fdlcpal(:)
        flgpat (:,m) = flgpal (:)
        fsdpat (:,m) = fsdpal (:)
        fsfpat (:,m) = fsfpal (:)
        fsgpat (:,m) = fsgpal (:)
        fsipat (:,m) = fsipal (:)
        fsvpat (:,m) = fsvpal (:)
        parpat (:,m) = parpal (:)
        !
        do l=1,nbs
          fsdbpat (:,m,l) = fsdbpal (:,l)
          fsfbpat (:,m,l) = fsfbpal (:,l)
          fssbpat (:,m,l) = fssbpal (:,l)
          csdbpat (:,m,l) = csdbpal (:,l)
          csfbpat (:,m,l) = csfbpal (:,l)
          fsscbpat(:,m,l) = fsscbpal(:,l)
        end do
      end do
      go to 430
    else

      ibuf(3) = nc4to8(" CLB")
      call rpkphs4(lu, clbpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       llwt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" CSB")
      call rpkphs4(lu, csbpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" CSD")
      call rpkphs4(lu, csdpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" CSF")
      call rpkphs4(lu, csfpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FDL")
      call rpkphs4(lu, fdlpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       llwt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("FDLC")
      call rpkphs4(lu,fdlcpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       llwt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FLG")
      call rpkphs4(lu, flgpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       llwt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FSD")
      call rpkphs4(lu, fsdpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FSF")
      call rpkphs4(lu, fsfpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FSG")
      call rpkphs4(lu, fsgpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FSI")
      call rpkphs4(lu, fsipat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" FSV")
      call rpkphs4(lu, fsvpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8(" PAR")
      call rpkphs4(lu, parpat,  im,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ntbs=im*nbs
      ibuf(3) = nc4to8("FSDB")
      call rpkphs4(lu,fsdbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("FSFB")
      call rpkphs4(lu,fsfbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("FSSB")
      call rpkphs4(lu,fssbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("CSDB")
      call rpkphs4(lu,csdbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("CSFB")
      call rpkphs4(lu,csfbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("FSCB")
      call rpkphs4(lu,fsscbpat,ntbs,ibuf,lonsl,nlat,ilat,lev, &
                       lswt,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
    end if
430 continue

    do n=1,ntrac
      call name2(nam,'SF',n)

#if defined(pla)
      call fbuffin (-lu,lwrk,-8,kk,klen)
      if (kk>=0) then
              ibufbad=lwrk(3)
              go to 500
      end if
      backspace (lu)
      if (lwrk(3)/=nam) then
              write(6,*) 'RSTARTH: SF',n,' not in restart file.'
              write(6,*) 'Setting to zero.'
              sfrcpal(:,:,:)=0.
              goto 803
      end if
#endif

      ibuf(3)=nam
      call rpkphs4(lu,sfrcpal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
    end do
803 continue

    ibuf(3) = nc4to8(" CCV")
    call rpkphs4(lu,clcvpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    !* Read the label at the current file pointer then reposition
    !  the pointer at the start of this label
    call fbuffin (-lu,jbuf,-8,kk,klen)
    if (kk>=0) then
      ibufbad=jbuf(3)
      go to 500
    end if
    backspace (lu)

    if (jbuf(3)/=nc4to8("ECO2")) then
      !--- if eco2 is missing from the restart then
      !--- all 2 fields associated with co2 emissions
      !--- are missing. copy the pal array into the pak
      !--- array (ie the pal arrays only is read in section 0
      ! since kount/=0).
      eco2pak(:)=eco2pal(:)
    else
      !--- otherwise read the 2 fields from the restart as usual.

      ibuf(3) = nc4to8("ECO2")
      call rpkphs4(lu,eco2pak,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                        gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      ibuf(3) = nc4to8("ECOL")
      call rpkphs4(lu,eco2pal,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                        gll, ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

    end if ! jbuf

    ibuf(3) = nc4to8("QWF0")
    call rpkphs4(lu,qwf0pal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("QWFM")
    call rpkphs4(lu,qwfmpal,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" PWM")
    call rpkphs4(lu,pwatpam,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" QHM")
    call rpkphs4(lu,qtphpam,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" QFM")
    call rpkphs4(lu,qtpfpam,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8(" QTM")
    call rpkphs4(lu,qtptpam,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SPOT")
    call rpkphs4(lu,spotpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST01")
    call rpkphs4(lu,st01pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST02")
    call rpkphs4(lu,st02pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST03")
    call rpkphs4(lu,st03pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST04")
    call rpkphs4(lu,st04pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST06")
    call rpkphs4(lu,st06pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST13")
    call rpkphs4(lu,st13pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST14")
    call rpkphs4(lu,st14pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST15")
    call rpkphs4(lu,st15pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("ST16")
    call rpkphs4(lu,st16pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
    ibuf(3) = nc4to8("ST17")
    call rpkphs4(lu,st17pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SUZ0")
    call rpkphs4(lu,suz0pak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("UZ0L")
    call rpkphs4(lu,suz0pal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("SLAI")
    call rpkphs4(lu,pdsfpak,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

    ibuf(3) = nc4to8("LAIL")
    call rpkphs4(lu,pdsfpal,   1,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                       ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if
    !
    ! * Tracer fields.
    !
    do n = 1, ntrac
      call name2(nam,'XS',n)

#if defined(pla)
      call fbuffin (-lu,lwrk,-8,kk,klen)
      if (kk>=0) then
        ibufbad=lwrk(3)
        go to 500
      end if
      backspace (lu)
      if (lwrk(3)/=nam) then
        write(6,*) 'RSTARTH: XS',n,' not in restart file.'
        write(6,*) 'Setting to zero.'
        xsfxpak(:,:)=0.
        xsfxpal(:,:)=0.
        xtvipam(:,:)=0.
        xtphpam(:,:)=0.
        xtpfpam(:,:)=0.
        xtptpam(:,:)=0.
        xwf0pal(:,:,:)=0.
        xwfmpal(:,:,:)=0.
        write(6,*) 'Resetting tracer mass conservation.'
        xsrcrat(:)=1.
        xsrcrm1(:)=1.
        xpp    (:)=0.
        xp0    (:)=0.
        xpm    (:)=0.
        tficxm (:)=0.
        xsrc0  (:)=1.
        xsrcm  (:)=1.
        xscl0  (:)=1.
        xsclm  (:)=1.
        goto 805
      end if
#endif

      ibuf(3)=nam
      call rpkphs4(lu,xsfxpak(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'XT',n)
      ibuf(3)=nam
      call rpkphs4(lu,xsfxpal(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'VM',n)
      ibuf(3)=nam
      call rpkphs4(lu,xtvipam(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'VH',n)
      ibuf(3)=nam
      call rpkphs4(lu,xtphpam(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'VF',n)
      ibuf(3)=nam
      call rpkphs4(lu,xtpfpam(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'VT',n)
      ibuf(3)=nam
      call rpkphs4(lu,xtptpam(1,n),   1,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'W0',n)
      ibuf(3)=nam
      call rpkphs4(lu,xwf0pal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

      call name2(nam,'WM',n)
      ibuf(3)=nam
      call rpkphs4(lu,xwfmpal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, lev,lh,gll,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if

    end do   ! end loop over number of tracers NTRAC
805 continue
    !
    ! * Tracer flux corrections
    !
#if defined carbon
    n=1
    call name2(nam,'XC',n)
    call fbuffin (-lu,lwrk,-8,kk,klen)
    if (kk>=0) then
      ibufbad=lwrk(3)
      go to 500
    end if
    call prtlab(ibuf)
    backspace (lu)
    if (lwrk(3)/=nam) then
      write(6,*) 'RSTARTH: XC',n,' not in restart file.'
      write(6,*) 'Setting to zero.'
      xsfxt(:)=0.
      xsfxtc(:)=0.
      xtvit0(:)=0.
      xtvit(:)=0.
      xsfxcorr(:)=0.
      goto 806
    end if
    do n=1,ntrac
      call name2(nam,'XC',n)
      ibuf(3)=nam
      call getfld2(lu,xsfxw,-1,-1,nam,1,ibuf,mx,ok)
      if (.not.ok) then
        ibufbad=ibuf(3)
        go to 500
      end if
#if ! defined(specified_co2) && ! defined(specified_anncycle_co2_lowlev)
      !--- use these records from restart files only in free-co2 runs
      xsfxt(n)=xsfxw8(1)    ! current flux
      xsfxtc(n)=xsfxw8(2)   ! cumulative flux
      xtvit0(n)=xsfxw8(3)   ! initial burden
      xtvit(n)=xsfxw8(4)    ! current burden
      xsfxcorr(n)=xsfxw8(5) ! flux correction
#else
      xsfxt(n)=0.
      xsfxtc(n)=0.
      xtvit0(n)=0.
      xtvit(n)=0.
      xsfxcorr(n)=0.
#endif
      if (mynode==0) then
        write(6,'(A,I2,5(A,E22.15))')'N=',n, &
        ' XSFXT=',xsfxt(n), &
        ' XSFXTC=',xsfxtc(n), &
        ' XTVIT0=',xtvit0(n), &
        ' XTVIT=',xtvit(n), &
        ' XSFXCORR=',xsfxcorr(n)
      end if
    end do
806 continue
#endif

#if defined explvol
!
    !--- read the label at the current file pointer then reposition
    !--- the pointer at the start of this label
    call fbuffin (-lu,jbuf,-8,kk,klen)
    if (kk>=0) then
      ibufbad=jbuf(3)
      go to 500
    end if
    backspace (lu)

          if (ivtau == 1) then ! sato-like data

           if (jbuf(3)/=nc4to8("VTAU")) then
             !--- if vtau is missing from the restart then
             !--- all 4 fields associated with "%df explvol"
             !--- are missing and the fields created in section 0
             !--- of the model are used !
           else
             !--- otherwise read the 4 fields from the restart as usual.

            ibuf(3) = nc4to8("VTAU")
            call rpkphs4(lu,vtaupak,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                    gll, ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("VTAL")
            call rpkphs4(lu,vtaupal,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                    gll, ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("TROP")
            call rpkphs4(lu,troppak,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                    gll, ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("TROL")
            call rpkphs4(lu,troppal,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                    gll, ok)
            if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
            end if
           end if ! jbuf
          else if (ivtau == 2) then ! ethz data
           if (jbuf(3)/=nc4to8("SWE1")) then
             !--- if swe1 is missing from the restart then
             !--- all fields associated with "%df explvol"
             !--- and ivtau=2 are missing and the fields
             !--- created in section 0 of the model are used !

             ! to avoid problems set the "pak" arrays to the "pal" arrays.

                sw_ext_sa_pak(:,:,:) = sw_ext_sa_pal(:,:,:)
                sw_ssa_sa_pak(:,:,:) = sw_ssa_sa_pal(:,:,:)
                sw_g_sa_pak(:,:,:)   = sw_g_sa_pal(:,:,:)

                lw_ext_sa_pak(:,:,:) = lw_ext_sa_pal(:,:,:)
                lw_ssa_sa_pak(:,:,:) = lw_ssa_sa_pal(:,:,:)
                lw_g_sa_pak(:,:,:)   = lw_g_sa_pal(:,:,:)

                w055_ext_sa_pak(:,:) = w055_ext_sa_pal(:,:)
                w110_ext_sa_pak(:,:) = w110_ext_sa_pal(:,:)
                pressure_sa_pak(:,:) = pressure_sa_pal(:,:)

                troppak(:)           = troppal(:)
           else

! read zonal fields
            call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsz+1,nlat, &
                   khem,0)

            do ib = 1, nbs

             WRITE(VNAM,'(A3,I1)') "SWE",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_ext_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "SLE",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_ext_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "SWS",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_ssa_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "SLS",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_ssa_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "SWG",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_g_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "SLG",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,sw_g_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

            end do ! ib

            do ib = 1, nbl

             WRITE(VNAM,'(A3,I1)') "LWE",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_ext_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "LLE",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_ext_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "LWS",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_ssa_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "LLS",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_ssa_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "LWG",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_g_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

             WRITE(VNAM,'(A3,I1)') "LLG",IB
             ibuf(3) =  nc4to8(vnam)
             call rpkphs4(lu,lw_g_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                     nlat,ilat,lev,lsa,gll,ok)
             if (.not.ok) then
               ibufbad=ibuf(3)
               go to 500
             end if

            end do ! ib

            ibuf(3) = nc4to8("W055")
            call rpkphs4(lu,w055_ext_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                    lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("WL55")
            call rpkphs4(lu,w055_ext_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                    lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("W110")
            call rpkphs4(lu,w110_ext_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                    lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("WL11")
            call rpkphs4(lu,w110_ext_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                    lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("PRSP")
            call rpkphs4(lu,pressure_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                     lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            ibuf(3) = nc4to8("PRSL")
            call rpkphs4(lu,pressure_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                     lev,lsa,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

! read grid fields
            call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat, &
                   khem,0)

            ibuf(3) = nc4to8("TROP")
            call rpkphs4(lu,troppak,   1,ibuf,lonsl,nlat,ilat,lev,lh, &
                    gll, ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

        ibuf(3) = nc4to8("TROL")
        call rpkphs4(lu,troppal,   1,ibuf,lonsl,nlat,ilat,lev,lh, gll, ok)
        if (.not.ok) then
          ibufbad=ibuf(3)
          go to 500
        end if

      end if ! jbuf
    end if ! ivtau
#endif

#if (defined(pla) && defined(pam))
    call fbuffin (-lu,lwrk,-8,kk,klen)
    if (kk>=0) then
      ibufbad=lwrk(3)
      go to 500
    end if
    backspace (lu)
    if (lwrk(3)/=nc4to8("SSLD")) then
      write(6,*) 'RSTARTH: PLA VARIABLES not in restart file.'
      write(6,*) 'Setting to zero.'
      ssldpak=0.
      resspak=0.
      vesspak=0.
      dsldpak=0.
      redspak=0.
      vedspak=0.
      bcldpak=0.
      rebcpak=0.
      vebcpak=0.
      ocldpak=0.
      reocpak=0.
      veocpak=0.
      amldpak=0.
      reampak=0.
      veampak=0.
      fr1pak =0.
      fr2pak =0.
      zcdnpak=0.
      bcicpak=0.
      oednpak=yna
      oercpak=yna
      oidnpak=yna
      oircpak=yna
      svvbpak=0.
      psvvpak=yna
      qgvbpak=0.
      qdvbpak=0.
      ogvbpak=0.
      pnvbpak=0.
      qnvbpak=0.
      onvbpak=0.
      psvbpak=0.
      qsvbpak=0.
      osvbpak=0.
      svmbpak=0.
      qgmbpak=0.
      qdmbpak=0.
      ogmbpak=0.
      svcbpak=0.
      qgcbpak=0.
      qdcbpak=0.
      ogcbpak=0.
      pnmbpak=0.
      qnmbpak=0.
      onmbpak=0.
      pncbpak=0.
      qncbpak=0.
      oncbpak=0.
      psmbpak=0.
      qsmbpak=0.
      osmbpak=0.
      pscbpak=0.
      qscbpak=0.
      oscbpak=0.
      devbpak=0.
      pdevpak=yna
      dembpak=0.
      decbpak=0.
      divbpak=0.
      pdivpak=yna
      dimbpak=0.
      dicbpak=0.
      revbpak=yna
      prevpak=yna
      rembpak=0.
      recbpak=0.
      rivbpak=yna
      privpak=yna
      rimbpak=0.
      ricbpak=0.
#if defined radforce
              sulipak=0.
              rsuipak=0.
              vsuipak=0.
              f1supak=0.
              f2supak=0.
              bclipak=0.
              rbcipak=0.
              vbcipak=0.
              f1bcpak=0.
      f2bcpak=0.
      oclipak=0.
      rocipak=0.
      vocipak=0.
      f1ocpak=0.
      f2ocpak=0.
#endif
      goto 701
    end if

    ibuf(3) = nc4to8("SSLD")
    call rpkphs4(lu,ssldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, ok)
    if (.not.ok) then
      ibufbad=ibuf(3)
      go to 500
    end if

          ibuf(3) = nc4to8("RESS")
          call rpkphs4(lu,resspak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VESS")
          call rpkphs4(lu,vesspak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("DSLD")
          call rpkphs4(lu,dsldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("REDS")
          call rpkphs4(lu,redspak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VEDS")
          call rpkphs4(lu,vedspak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCLD")
          call rpkphs4(lu,bcldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("REBC")
          call rpkphs4(lu,rebcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VEBC")
          call rpkphs4(lu,vebcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OCLD")
          call rpkphs4(lu,ocldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("REOC")
          call rpkphs4(lu,reocpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VEOC")
          call rpkphs4(lu,veocpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("AMLD")
          call rpkphs4(lu,amldpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("REAM")
          call rpkphs4(lu,reampak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VEAM")
          call rpkphs4(lu,veampak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8(" FR1")
          call rpkphs4(lu, fr1pak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8(" FR2")
          call rpkphs4(lu, fr2pak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("ZCDN")
          call rpkphs4(lu,zcdnpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCIC")
          call rpkphs4(lu,bcicpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          indt=0
          do ind=1,kextt
            indt=indt+1
            call name2(nam,'OE',indt)
            ibuf(3) = nam
            call rpkphs4(lu,oednpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            indt=indt+1
            call name2(nam,'OE',indt)
            ibuf(3) = nam
            call rpkphs4(lu,oercpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do

          ibuf(3) = nc4to8("OI01")
          call rpkphs4(lu,oidnpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OI02")
          call rpkphs4(lu,oircpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("S100")
          call rpkphs4(lu,svvbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("S101")
          call rpkphs4(lu,psvvpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("G100")
          call rpkphs4(lu,qgvbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("D100")
          call rpkphs4(lu,qdvbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("H100")
          call rpkphs4(lu,ogvbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          do isi=1,isaintt
            call name2(nam,'P1',isi)
            ibuf(3) = nam
            call rpkphs4(lu,pnvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q1',isi)
            ibuf(3) = nam
            call rpkphs4(lu,qnvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O1',isi)
            ibuf(3) = nam
            call rpkphs4(lu,onvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do

          indt=0
          do k=1,kintt
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P2',indt)
            ibuf(3) = nam
            call rpkphs4(lu,psvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q2',indt)
            ibuf(3) = nam
            call rpkphs4(lu,qsvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O2',indt)
            ibuf(3) = nam
            call rpkphs4(lu,osvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do
          end do

          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            call name2(nam,'S2',ind)
            ibuf(3) = nam
            call rpkphs4(lu,svmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'G2',ind)
            ibuf(3) = nam
            call rpkphs4(lu,qgmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'D2',ind)
            ibuf(3) = nam
            call rpkphs4(lu,qdmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'H2',ind)
            ibuf(3) = nam
            call rpkphs4(lu,ogmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'S3',ind)
            ibuf(3) = nam
            call rpkphs4(lu,svcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'G3',ind)
            ibuf(3) = nam
            call rpkphs4(lu,qgcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'D3',ind)
            ibuf(3) = nam
            call rpkphs4(lu,qdcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'H3',ind)
            ibuf(3) = nam
            call rpkphs4(lu,ogcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do

          indt=0
          do i=1,nrmfldl
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P3',indt)
            ibuf(3) = nam
            call rpkphs4(lu,pnmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q3',indt)
            ibuf(3) = nam
            call rpkphs4(lu,qnmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O3',indt)
            ibuf(3) = nam
            call rpkphs4(lu,onmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'P4',indt)
            ibuf(3) = nam
            call rpkphs4(lu,pncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q4',indt)
            ibuf(3) = nam
            call rpkphs4(lu,qncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O4',indt)
            ibuf(3) = nam
            call rpkphs4(lu,oncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do
          end do

          indt=0
          do i=1,nrmfldl
          do k=1,kintt
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P5',indt)
            ibuf(3) = nam
            call rpkphs4(lu,psmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q5',indt)
            ibuf(3) = nam
            call rpkphs4(lu,qsmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O5',indt)
            ibuf(3) = nam
            call rpkphs4(lu,osmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'P6',indt)
            ibuf(3) = nam
            call rpkphs4(lu,pscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'Q6',indt)
            ibuf(3) = nam
            call rpkphs4(lu,qscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            call name2(nam,'O6',indt)
            ibuf(3) = nam
            call rpkphs4(lu,oscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                               ilat,lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do
          end do
          end do

          indt=0
          do kx=1,kextt
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call rpkphs4(lu,devbpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                   lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call rpkphs4(lu,pdevpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                   lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
            do ind=1,nrmfldl
              indt=indt+1
              call name3(nam,'D',indt)
              ibuf(3) = nam
              call rpkphs4(lu,dembpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                              ilat,lev,lh,gll,ok)
              if (.not.ok) then
                ibufbad=ibuf(3)
                go to 500
              end if

              indt=indt+1
              call name3(nam,'D',indt)
              ibuf(3) = nam
              call rpkphs4(lu,decbpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                              ilat,lev,lh,gll,ok)
              if (.not.ok) then
                ibufbad=ibuf(3)
                go to 500
              end if
            end do
          end do

          indt=indt+1
          call name3(nam,'D',indt)
          ibuf(3) = nam
          call rpkphs4(lu,divbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          indt=indt+1
          call name3(nam,'D',indt)
          ibuf(3) = nam
          call rpkphs4(lu,pdivpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call rpkphs4(lu,dimbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call rpkphs4(lu,dicbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do

          indt=0
          do kx=1,kextt
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call rpkphs4(lu,revbpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                   lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call rpkphs4(lu,prevpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                   lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
            do ind=1,nrmfldl
              indt=indt+1
              call name3(nam,'R',indt)
              ibuf(3) = nam
              call rpkphs4(lu,rembpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                              ilat,lev,lh,gll,ok)
              if (.not.ok) then
                ibufbad=ibuf(3)
                go to 500
              end if

              indt=indt+1
              call name3(nam,'R',indt)
              ibuf(3) = nam
              call rpkphs4(lu,recbpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                              ilat,lev,lh,gll,ok)
              if (.not.ok) then
                ibufbad=ibuf(3)
                go to 500
              end if
            end do
          end do

          indt=indt+1
          call name3(nam,'R',indt)
          ibuf(3) = nam
          call rpkphs4(lu,rivbpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          indt=indt+1
          call name3(nam,'R',indt)
          ibuf(3) = nam
          call rpkphs4(lu,privpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call rpkphs4(lu,rimbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if

            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call rpkphs4(lu,ricbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                    lev,lh,gll,ok)
            if (.not.ok) then
              ibufbad=ibuf(3)
              go to 500
            end if
          end do
#if defined radforce
          ibuf(3) = nc4to8("SULI")
          call rpkphs4(lu,sulipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RSUI")
          call rpkphs4(lu,rsuipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VSUI")
          call rpkphs4(lu,vsuipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F1SU")
          call rpkphs4(lu,f1supak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F2SU")
          call rpkphs4(lu,f2supak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("BCLI")
          call rpkphs4(lu,bclipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("RBCI")
          call rpkphs4(lu,rbcipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VBCI")
          call rpkphs4(lu,vbcipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F1BC")
          call rpkphs4(lu,f1bcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F2BC")
          call rpkphs4(lu,f2bcpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("OCLI")
          call rpkphs4(lu,oclipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("ROCI")
          call rpkphs4(lu,rocipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("VOCI")
          call rpkphs4(lu,vocipak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F1OC")
          call rpkphs4(lu,f1ocpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if

          ibuf(3) = nc4to8("F2OC")
          call rpkphs4(lu,f2ocpak,ilev,ibuf,lonsl,nlat,ilat,lev,lh,gll, &
                  ok)
          if (.not.ok) then
            ibufbad=ibuf(3)
            go to 500
          end if
#endif

701     continue
#endif
#if defined agcm_river_routing

          call getfld2(lu,ygwogrd,nc4to8("GRID"),kount,nc4to8("YGWO"), &
                  1,ibuf,ngll,ok)
          if (.not.ok) then
          print *, '0no river routing fields in restart, so zeroed out !'
          ygwogrd=0.
          ygswgrd=0.
          yswogrd=0.
          yswsgrd=0.
          yswigrd=0.
          ydepgrd=0.
          else

          call getfld2(lu,ygwsgrd,nc4to8("GRID"),kount,nc4to8("YGWS"), &
                  1,ibuf,ngll,ok)
          call getfld2(lu,yswogrd,nc4to8("GRID"),kount,nc4to8("YSWO"), &
                  1,ibuf,ngll,ok)
          call getfld2(lu,yswsgrd,nc4to8("GRID"),kount,nc4to8("YSWS"), &
                  1,ibuf,ngll,ok)
          call getfld2(lu,yswigrd,nc4to8("GRID"),kount,nc4to8("YSWI"), &
                  1,ibuf,ngll,ok)
          call getfld2(lu,ydepgrd,nc4to8("GRID"),kount,nc4to8("YDEP"), &
                  1,ibuf,ngll,ok)
          end if
          ok=.true.
#endif
    500     if (.not.ok) then
      print *, '0BAD RESTART ORDER FOR FIELD: ',ibufbad
      call xit('RSTARTH',-50)
    end if

    close(lu)
    !----------------------------------------------------------------------
  else if (in==-1) then

    open(lu,file='NEWRS',form='UNFORMATTED')
    rewind lu

    !                         ========================
    !                         ========================
    !                         **** end of the job ****
    !                         ========================
    !                         ========================
    !
    !         * for specified_co2 runs, store equivilent of co2_ppm into
    !         * trac/tracm of co2 tracer, and consistently store vertically-integrated
    !         * value into xpp/xp0/xpm. this will permit smooth initiation of relaxed
    !         * or free-co2 simulations from specified-co2 runs without having to
    !         * resort to any "DEKES".
    !
#if defined specified_co2
          rmco2  =  co2_ppm * 1.5188126
          xppcon =  co2_ppm * 1.5188126 * 1.e+4  ! 1.e4 = (dp/g) = 1000hpa/g = 1.e5/10
          print *, '0IN RSTARTH, XPPCON = ',xppcon

          do na=1,ntraca
            n=indxa(na)
            if (n==ico2) then
              xpp(n)     = xppcon
              xp0(n)     = xppcon
              xpm(n)     = xppcon
              xsrcrat(n) = 1.
              xsrcrm1(n) = 1.
              if (itrvar==nc4to8("   Q") .or. &
            (itrvar==nc4to8("QHYB") .and. xref(n)==0.) ) then
                if (mynode==0) then
                  real_zero = sqrt(2.) * rmco2
                  real_rest = 0.
                else
                  real_zero = 0.
                  real_rest = 0.
                end if
              else
                pinv  = 1./xpow(n)
                xxref = xref(n)/((1.+xpow(n)*log(xref(n)/rmco2))**pinv)
                if (mynode==0) then
                  real_zero = sqrt(2.) * xxref
                  real_rest = xmin(n)
                else
                  real_zero = xmin(n)
                  real_rest = xmin(n)
                end if
              end if
!
              do l=1,ilev
                do i=1,la
                  trac (i,l,na) = cmplx(real_rest,0.)
                  tracm(i,l,na) = cmplx(real_rest,0.)
                end do
                if (mynode==0) then
                  trac (1,l,na) = cmplx(real_zero,0.)
                  tracm(1,l,na) = cmplx(real_zero,0.)
                end if
              end do
            end if
          end do
#endif
    !
    if (mynode==0) then
      !         *************************************************************
      !         * write-out constants (read by ingcm_) **********************
      !         *************************************************************

      if (2*ilev+6>mx) then
        print *,'RSTARTH-ILEV,MX,NTRAC=',ilev,mx,ntrac
        call               xit('RSTARTH',-61)
      end if
      if (10*ntrac+22>mx) then
        print *,'RSTARTH-NTRAC,MX=',ntrac,mx
        call              xit('RSTARTH',-62)
      end if

      call setlab (ibuf,nc4to8("DATA"),kount,nc4to8("DATA"),1, &
                       6+2*ilev,1,0,0)
      f(1)=float(kount)
      f(2)=float(lrlmt)
      f(3)=float( khem)
      f(4)=float( ilev)
      do l=1,ilev
        f(4+l)     =sg(l)
        f(4+ilev+l)=sh(l)
      end do
      f(4+2*ilev+1)=float(lay)
      f(4+2*ilev+2)=ptoit
      call putfld2(lu,f,ibuf,mx)
      !
      ibuf(4) = 2
      ibuf(5) = 22 + 10*ntrac

      f(1)=real(  lonsl)
      f(2)=real( nlat)
      f(3)=real( levs)
      f(4)=delt
      f(5)=real( iday)
      f(6)=real( lday)
      f(7)=real( mday)
      f(8)=real(mdayt)
      f(9)=real(ndays)
      f(10)=real(nsecs)
      f(11)=avgps
      f(12)=real(levoz)
      f(13)=qsrcrat
      f(14)=qsrcrm1
      f(15)=qsrc0
      f(16)=qsrcm
      f(17)=qscl0
      f(18)=qsclm
      f(19)=wpp
      f(20)=wp0
      f(21)=wpm
      f(22)=tficqm
      do n=1,ntrac
        f(22+        n)=xsrcrat(n)
        f(22+  ntrac+n)=xsrcrm1(n)
        f(22+2*ntrac+n)=xpp(n)
        f(22+3*ntrac+n)=xp0(n)
        f(22+4*ntrac+n)=xpm(n)
        f(22+5*ntrac+n)=tficxm(n)
        f(22+6*ntrac+n)=xsrc0(n)
        f(22+7*ntrac+n)=xsrcm(n)
        f(22+8*ntrac+n)=xscl0(n)
        f(22+9*ntrac+n)=xsclm(n)
      end do
      call putfld2(lu,f,ibuf,mx)


      ibuf(4) = 3
      ibuf(5) = 2
      f(1)= real(iyear)
      f(2)= real(imdh)
      call putfld2(lu,f,ibuf,mx)
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)

          ibuf(4) = 4
          ibuf(5) = 2
          f(1)= offset_co2_mmr_lowlev
          f(2)= offset_co2_mmr_lowlevp
          call putfld2(lu,f,ibuf,mx)
#endif
#endif

    end if

    !         *************************************************************
    !         * write-out the spectral fields *****************************
    !         *************************************************************

    call setlab(ibuf,nc4to8("SPEC"),kount,-1,-1,latotal,1,lrlmt,0)
    !
    !         * set switch so that no parallel i/o is done for rstart fields
    !         * (passed to "PUTSPN").
    !
    ipios=0
    !
    do l=1,ilev
      ibuf(3)=nc4to8("   P")
      ibuf(4)=ls(l)
      call putspnr(lu,p(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,ilev
      ibuf(3)=nc4to8("   C")
      ibuf(4)=ls(l)
      call putspnr(lu,c(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,ilev
      ibuf(3)=nc4to8("   T")
      ibuf(4)=lh(l)
      call putspnr(lu,t(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,levs
      ibuf(3)=nc4to8("  ES")
      ibuf(4)=lh(l+msg)
      call putspnr(lu,es(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,ilev
      ibuf(3)=nc4to8(" PMA")
      ibuf(4)=ls(l)
      call putspnr(lu,pm(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,ilev
      ibuf(3)=nc4to8(" CMA")
      ibuf(4)=ls(l)
      call putspnr(lu,cm(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,ilev
      ibuf(3)=nc4to8(" TMA")
      ibuf(4)=lh(l)
      call putspnr(lu,tm(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    do l=1,levs
      ibuf(3)=nc4to8("ESMA")
      ibuf(4)=lh(l+msg)
      call putspnr(lu,esm(1,l),la, &
                          lsrtotal,latotal,lmtotal,gll, &
                          ibuf,ip0f,ipios,ok)
    end do
    !
    ibuf(3)=nc4to8("  PS")
    ibuf(4)=1
    call putspnr(lu,ps,la, &
                       lsrtotal,latotal,lmtotal,gll, &
                       ibuf,ip0f,ipios,ok)

    ibuf(3)=nc4to8(" PSM")
    ibuf(4)=1
    call putspnr(lu,psm,la, &
                       lsrtotal,latotal,lmtotal,gll, &
                       ibuf,ip0f,ipios,ok)

    ibuf(3)=nc4to8("PHIS")
    ibuf(4)=1
    call putspnr(lu,phis,la, &
                       lsrtotal,latotal,lmtotal,gll, &
                       ibuf,ip0f,ipios,ok)

#if defined(pla)
          if (ntraca>0) then
           do na=1,ntraca
             n=indxa(na)
             call name2(nam,'X0',n)
             ibuf(3)=nam
             do l=1,ilev
               ibuf(4)=lh(l)
               call putspnr(lu,trac(1,l,na),la, &
                      lsrtotal,latotal,lmtotal,gll, &
                      ibuf,ip0f,ipios,ok)
             end do
           end do

           do na=1,ntraca
             n=indxa(na)
             call name2(nam,'XM',n)
             ibuf(3)=nam
             do l=1,ilev
               ibuf(4)=lh(l)
               call putspnr(lu,tracm(1,l,na),la, &
                      lsrtotal,latotal,lmtotal,gll, &
                      ibuf,ip0f,ipios,ok)
             end do
           end do
          end if
!
          if (ntracn>0) then
           call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,0,0)
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'X0',n)
            ibuf(3)=nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call wpkphs4(lu,tnap(1,itrlvs(n),nn),nalev,ibuf,lonsl, &
                    nlat,ilat,ilev,nalev+1,lh(itrlvs(n)))
           end do
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'XM',n)
            ibuf(3)=nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call wpkphs4(lu,tnam(1,itrlvs(n),nn),nalev,ibuf,lonsl, &
                    nlat,ilat,ilev,nalev+1,lh(itrlvs(n)))
           end do
          end if
#else
          if (ntraca>0) then
           do na=1,ntraca
             n=indxa(na)
             call name2(nam,'X0',n)
             ibuf(3)=nam
             do l=1,ilev
               ibuf(4)=lh(l)
               call putspnr(lu,trac(1,l,na),la, &
                      lsrtotal,latotal,lmtotal,gll, &
                      ibuf,ip0f,ipios,ok)
             end do
           end do

           do na=1,ntraca
             n=indxa(na)
             call name2(nam,'XM',n)
             ibuf(3)=nam
             do l=1,ilev
               ibuf(4)=lh(l)
               call putspnr(lu,tracm(1,l,na),la, &
                      lsrtotal,latotal,lmtotal,gll, &
                      ibuf,ip0f,ipios,ok)
             end do
           end do
          end if
!
          if (ntracn>0) then
           call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,0,0)
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'X0',n)
            ibuf(3)=nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call wpkphs4(lu,tnap(1,itrlvs(n),nn),nalev,ibuf,lonsl, &
                    nlat,ilat,ilev,nalev+1,lh(itrlvs(n)))
           end do
!
           do nn=1,ntracn
            n=indxna(nn)
            call name2(nam,'XM',n)
            ibuf(3)=nam
            nalev=itrlvf(n)-itrlvs(n)+1
            call wpkphs4(lu,tnam(1,itrlvs(n),nn),nalev,ibuf,lonsl, &
                    nlat,ilat,ilev,nalev+1,lh(itrlvs(n)))
           end do
          end if
#endif

    !         *************************************************************
    !         * write the packed physics **********************************
    !         *************************************************************

    call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,khem,0)

    ntbs=im*nbs
    ibuf(3) = nc4to8("CSAL")
    call wpkphs4(lu,csalpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("SALB")
    call wpkphs4(lu,salbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ntlc=ntld*ican
    ntlcp1=ntld*icanp1
    ibuf(3) = nc4to8("FCAN")
    call wpkphs4(lu,fcanpat,ntlcp1,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("ALVC")
    call wpkphs4(lu,alvcpat,ntlcp1,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("ALIC")
    call wpkphs4(lu,alicpat,ntlcp1,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("LNZ0")
    call wpkphs4(lu,lnz0pat,ntlcp1,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("LAMX")
    call wpkphs4(lu,lamxpat,ntlc,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("LAMN")
    call wpkphs4(lu,lamnpat,ntlc,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("CMAS")
    call wpkphs4(lu,cmaspat,ntlc,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("ROOT")
    call wpkphs4(lu,rootpat,ntlc,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("  AN")
    call wpkphs4(lu,  anpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8(" SNO")
    call wpkphs4(lu, snopat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("  GT")
    call wpkphs4(lu,  gtpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("EMIS")
    call wpkphs4(lu,emispat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("RHON")
    call wpkphs4(lu,rhonpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("  TV")
    call wpkphs4(lu,  tvpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("  TN")
    call wpkphs4(lu,  tnpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("  TT")
    call wpkphs4(lu,  ttpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8(" WVL")
    call wpkphs4(lu, wvlpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8(" WVF")
    call wpkphs4(lu, wvfpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("  MV")
    call wpkphs4(lu,  mvpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ntlg=ntld*ignd
    ibuf(3) = nc4to8("  TG")
    call wpkphs4(lu,  tgpat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("THLQ")
    call wpkphs4(lu,thlqpat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("THIC")
    call wpkphs4(lu,thicpat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("DPTH")
    call wpkphs4(lu,dpthpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8(" DRN")
    call wpkphs4(lu, drnpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("SOCI")
    call wpkphs4(lu,socipat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("TBAS")
    call wpkphs4(lu,tbaspat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("SAND")
    call wpkphs4(lu,sandpat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("CLAY")
    call wpkphs4(lu,claypat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("ORGM")
    call wpkphs4(lu,orgmpat,ntlg,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lgt)

    ibuf(3) = nc4to8("TPND")
    call wpkphs4(lu,tpndpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("ZPND")
    call wpkphs4(lu,zpndpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8(" TAV")
    call wpkphs4(lu, tavpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8(" QAV")
    call wpkphs4(lu, qavpat,ntld,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)

    ibuf(3) = nc4to8("WSNO")
    call wpkphs4(lu,wsnopat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8(" REF")
    call wpkphs4(lu,refpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("BCSN")
    call wpkphs4(lu,bcsnpat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ibuf(3) = nc4to8("FARE")
    call wpkphs4(lu,farepat,  im,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lswt)

    ntl4=ntld*4
    ibuf(3) = nc4to8("TSFS")
    call wpkphs4(lu,tsfspat,ntl4,ibuf,lonsl,nlat,ilat,ilev, &
                       lev,lct)
    if(itke == 1) then
        ibuf(3) = nc4to8("TKEM")
        call wpkphs4(lu,tkempak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

        ibuf(3) = nc4to8(" XLM")
        call wpkphs4(lu, xlmpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

        ibuf(3) = nc4to8("SVAR")
        call wpkphs4(lu,svarpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

        ntket=im*ilev
        ibuf(3) = nc4to8("XLMT")
        call wpkphs4(lu, xlmpat,ntket,ibuf,lonsl,nlat,ilat,ilev, &
                           lev,ltket)
    endif

    ibuf(3) = nc4to8("FLND")
    call wpkphs4(lu,flndpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FLKR")
    call wpkphs4(lu,flkrpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FLKU")
    call wpkphs4(lu,flkupak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LRIM")
    call wpkphs4(lu,lrimpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LRIN")
    call wpkphs4(lu,lrinpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LUIM")
    call wpkphs4(lu,luimpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LUIN")
    call wpkphs4(lu,luinpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("BLAK")
    call wpkphs4(lu,blakpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("HLAK")
    call wpkphs4(lu,hlakpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LLAK")
    call wpkphs4(lu,llakpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LDMX")
    call wpkphs4(lu,ldmxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LZIC")
    call wpkphs4(lu,lzicpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
#if defined (cslm)

          ibuf(3) = nc4to8("DELU")
          call wpkphs4(lu,delupak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("DTMP")
          call wpkphs4(lu,dtmppak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("EXPW")
          call wpkphs4(lu,expwpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("GRED")
          call wpkphs4(lu,gredpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("NLKL")
          call wpkphs4(lu,nlklpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("RHOM")
          call wpkphs4(lu,rhompak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("T0LK")
          call wpkphs4(lu,t0lkpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("TKEL")
          call wpkphs4(lu,tkelpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          do l=1,nlklm
            llake(l)=l
          end do
          ibuf(3) = nc4to8("TLAK")
          call wpkphs4(lu,tlakpak,nlklm,ibuf,lonsl,nlat,ilat,ilev, &
                  lev,llake)
#endif
#if defined (flake)
          ibuf(3) = nc4to8("LSHP")
          call wpkphs4(lu,lshppak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LTAV")
          call wpkphs4(lu,ltavpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LTIC")
          call wpkphs4(lu,lticpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LTMX")
          call wpkphs4(lu,ltmxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LTSN")
          call wpkphs4(lu,ltsnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LTWB")
          call wpkphs4(lu,ltwbpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("LZSN")
          call wpkphs4(lu,lzsnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
#endif

    ibuf(3) = nc4to8(" SNO")
    call wpkphs4(lu, snopak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EMIS")
    call wpkphs4(lu,emispak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("  AN")
    call wpkphs4(lu,  anpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("  TN")
    call wpkphs4(lu,  tnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" REF")
    call wpkphs4(lu, refpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("RHON")
    call wpkphs4(lu,rhonpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("BCSN")
    call wpkphs4(lu,bcsnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("DEPB")
    call wpkphs4(lu,depbpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CSAL")
    call wpkphs4(lu,csalpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("SALB")
    call wpkphs4(lu,salbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8(" CSD")
    call wpkphs4(lu, csdpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CSF")
    call wpkphs4(lu, csfpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FSDB")
    call wpkphs4(lu,fsdbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("FSFB")
    call wpkphs4(lu,fsfbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("FSSB")
    call wpkphs4(lu,fssbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("CSDB")
    call wpkphs4(lu,csdbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("CSFB")
    call wpkphs4(lu,csfbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("FSCB")
    call wpkphs4(lu,fsscbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("WRKA")
    call wpkphs4(lu,wrkapal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("WRKB")
    call wpkphs4(lu,wrkbpal,nbs,ibuf,lonsl,nlat,ilat,ilev,lev,lsw)

    ibuf(3) = nc4to8("  OZ")
    call wpkphs4(lu, ozpak,levoz,ibuf,lonsl,nlat,ilat,ilev,lev,lo)

    ibuf(3) = nc4to8(" OZL")
    call wpkphs4(lu, ozpal,levoz,ibuf,lonsl,nlat,ilat,ilev,lev,lo)

    ibuf(3) = nc4to8(" O3C")
    call wpkphs4(lu,o3cpak,levozc,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("O3CL")
    call wpkphs4(lu,o3cpal,levozc,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CLDT")
    call wpkphs4(lu,cldtpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CLDO")
    call wpkphs4(lu,cldopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CLDA")
    call wpkphs4(lu,cldapal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" TFX")
    call wpkphs4(lu, tfxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" QFX")
    call wpkphs4(lu, qfxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CHFX")
    call wpkphs4(lu,chfxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CQFX")
    call wpkphs4(lu,cqfxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CBMF")
    call wpkphs4(lu,cbmfpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" HRL")
    call wpkphs4(lu, hrlpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" HRS")
    call wpkphs4(lu, hrspak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CLD")
    call wpkphs4(lu, cldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("TACN")
    call wpkphs4(lu,tacnpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("  RH")
    call wpkphs4(lu,  rhpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CLW")
    call wpkphs4(lu, clwpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CIC")
    call wpkphs4(lu, cicpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CVAR")
    call wpkphs4(lu,cvarpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CVMC")
    call wpkphs4(lu,cvmcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CVSG")
    call wpkphs4(lu,cvsgpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ALMX")
    call wpkphs4(lu,almxpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ALMC")
    call wpkphs4(lu,almcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EOST")
    call wpkphs4(lu,eostpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("OSTL")
    call wpkphs4(lu,eostpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ESCV")
    call wpkphs4(lu,escvpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EHCV")
    call wpkphs4(lu,ehcvpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ESEV")
    call wpkphs4(lu,esevpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EHEV")
    call wpkphs4(lu,ehevpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

#if defined transient_aerosol_emissions
          ibuf(3) = nc4to8("EWAL")
          call wpkphs4(lu,fbbcpak,levwf,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lf)

          ibuf(3) = nc4to8("FWAL")
          call wpkphs4(lu,fbbcpal,levwf,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lf)
          ibuf(3) = nc4to8("EAIR")
          call wpkphs4(lu,fairpak,levair,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lair)

          ibuf(3) = nc4to8("FAIR")
          call wpkphs4(lu,fairpal,levair,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lair)
#if defined emists

          ibuf(3) = nc4to8("SAIR")
          call wpkphs4(lu,sairpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSFC")
          call wpkphs4(lu,ssfcpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SBIO")
          call wpkphs4(lu,sbiopak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSHI")
          call wpkphs4(lu,sshipak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSTK")
          call wpkphs4(lu,sstkpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SFIR")
          call wpkphs4(lu,sfirpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SAIP")
          call wpkphs4(lu,sairpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSFP")
          call wpkphs4(lu,ssfcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SBIP")
          call wpkphs4(lu,sbiopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSHP")
          call wpkphs4(lu,sshipal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSTP")
          call wpkphs4(lu,sstkpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SFIP")
          call wpkphs4(lu,sfirpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OAIR")
          call wpkphs4(lu,oairpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSFC")
          call wpkphs4(lu,osfcpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OBIO")
          call wpkphs4(lu,obiopak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSHI")
          call wpkphs4(lu,oshipak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSTK")
          call wpkphs4(lu,ostkpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OFIR")
          call wpkphs4(lu,ofirpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OAIP")
          call wpkphs4(lu,oairpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSFP")
          call wpkphs4(lu,osfcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OBIP")
          call wpkphs4(lu,obiopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSPP")
          call wpkphs4(lu,oshipal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OSTP")
          call wpkphs4(lu,ostkpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OFIP")
          call wpkphs4(lu,ofirpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BAIR")
          call wpkphs4(lu,bairpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSFC")
          call wpkphs4(lu,bsfcpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BBIO")
          call wpkphs4(lu,bbiopak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSHI")
          call wpkphs4(lu,bshipak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSTK")
          call wpkphs4(lu,bstkpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BFIR")
          call wpkphs4(lu,bfirpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BAIP")
          call wpkphs4(lu,bairpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSFP")
          call wpkphs4(lu,bsfcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BBIP")
          call wpkphs4(lu,bbiopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSPP")
          call wpkphs4(lu,bshipal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BSTP")
          call wpkphs4(lu,bstkpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BFIP")
          call wpkphs4(lu,bfirpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)
#endif
#endif
!
#if (defined(pla) && defined(pfrc))
    ibuf(3) = nc4to8("BCDK")
    call wpkphs4(lu,bcdpfpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev, lh)

    ibuf(3) = nc4to8("BCDL")
    call wpkphs4(lu,bcdpfpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev, lh)

          ibuf(3) = nc4to8("AMLK")
          call wpkphs4(lu,amldfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("AMLL")
          call wpkphs4(lu,amldfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RAMK")
          call wpkphs4(lu,reamfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RAML")
          call wpkphs4(lu,reamfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VAMK")
          call wpkphs4(lu,veamfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VAML")
          call wpkphs4(lu,veamfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("FR1K")
          call wpkphs4(lu,fr1fpak ,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("FR1L")
          call wpkphs4(lu,fr1fpal ,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("FR2K")
          call wpkphs4(lu,fr2fpak ,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("FR2L")
          call wpkphs4(lu,fr2fpal ,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSLK")
          call wpkphs4(lu,ssldfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("SSLL")
          call wpkphs4(lu,ssldfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RSSK")
          call wpkphs4(lu,ressfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RSSL")
          call wpkphs4(lu,ressfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VSSK")
          call wpkphs4(lu,vessfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VSSL")
          call wpkphs4(lu,vessfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("DSLK")
          call wpkphs4(lu,dsldfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("DSLL")
          call wpkphs4(lu,dsldfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RDSK")
          call wpkphs4(lu,redsfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RDSL")
          call wpkphs4(lu,redsfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VDSK")
          call wpkphs4(lu,vedsfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VDSL")
          call wpkphs4(lu,vedsfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BCLK")
          call wpkphs4(lu,bcldfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("BCLL")
          call wpkphs4(lu,bcldfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RBCK")
          call wpkphs4(lu,rebcfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("RBCL")
          call wpkphs4(lu,rebcfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VBCK")
          call wpkphs4(lu,vebcfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VBCL")
          call wpkphs4(lu,vebcfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OCLK")
          call wpkphs4(lu,ocldfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("OCLL")
          call wpkphs4(lu,ocldfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("ROCK")
          call wpkphs4(lu,reocfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("ROCL")
          call wpkphs4(lu,reocfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VOCK")
          call wpkphs4(lu,veocfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("VOCL")
          call wpkphs4(lu,veocfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("CDNK")
          call wpkphs4(lu,zcdnfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, &
                  lh)

          ibuf(3) = nc4to8("CDNL")
          call wpkphs4(lu,zcdnfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, lh)

          ibuf(3) = nc4to8("BCIK")
          call wpkphs4(lu,bcicfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, lh)

    ibuf(3) = nc4to8("BCIL")
    call wpkphs4(lu,bcicfpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev, lh)
#endif

    if (switch_gas_chem) then
      do n=1,nsfcem
        call name2(nam,'SE',n)
        ibuf(3) = nam
        call wpkphs4(lu,sfempak,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      do n=1,nsfcem
        call name2(nam,'SL',n)
        ibuf(3) = nam
        call wpkphs4(lu,sfempal,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      ibuf(3) = nc4to8("ACEK")
      call wpkphs4(lu,acempak,nlvarc,ibuf,lonsl,nlat,ilat,nlvarc,nlvarc+1,lace)

      ibuf(3) = nc4to8("ACEL")
      call wpkphs4(lu,acempal,nlvarc,ibuf,lonsl,nlat,ilat,nlvarc,nlvarc+1,lace)

      ibuf(3) = nc4to8("SADI")
      call wpkphs4(lu,ssadpak,levssad,ibuf,lonsl,nlat,ilat, levssad, &
                   levssad+1,lsad)

      ibuf(3) = nc4to8("SADM")
      call wpkphs4(lu,ssadpal,levssad,ibuf,lonsl,nlat,ilat, levssad, &
                   levssad+1,lsad)

      do n=1,nwflx
        call name2(nam,'WF',n)
        ibuf(3) = nam
        call wpkphs4(lu,wflxpak,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      do n=1,nvdep
        call name2(nam,'VD',n)
        ibuf(3) = nam
        call wpkphs4(lu,vddppak,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      ibuf(3) = nc4to8("SCHM")
      call wpkphs4(lu,schmpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

      ibuf(3) = nc4to8("VDSF")
      call wpkphs4(lu,vdsfpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

      do n=1,nchdg
        call name2(nam,'CH',n)
        ibuf(3) = nam
        call wpkphs4(lu,chdgpak,ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      ibuf(3) = nc4to8("CSD1")
      call wpkphs4(lu,csadpak(1,1,1),ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      ibuf(3) = nc4to8("CSD2")
      call wpkphs4(lu,csadpak(1,1,2),ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      ibuf(3) = nc4to8("AVSP")
      call wpkphs4(lu,avsppak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

      ibuf(3) = nc4to8("SFSP")
      call wpkphs4(lu,sfsapak,ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      ibuf(3) = nc4to8("SFSL")
      call wpkphs4(lu,sfsapal,ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      ibuf(3) = nc4to8("CLIF")
      call wpkphs4(lu,clifpak,ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      do n=1,ntrac
        call name2(nam,'LT',n)
        ibuf(3) = nam
        call wpkphs4(lu,chltpak,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo

      do n=1,ntrac
        call name2(nam,'LS',n)
        ibuf(3) = NAM
        call wpkphs4(lu,chlspak,   1,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
      enddo
    endif   ! end conditional on switch_gas_chem

    ibuf(3) = nc4to8("  SD")
    call wpkphs4(lu, envpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" GAM")
    call wpkphs4(lu, gampak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" PSI")
    call wpkphs4(lu, psipak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ALPH")
    call wpkphs4(lu,alphpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("DELT")
    call wpkphs4(lu,deltpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SIGX")
    call wpkphs4(lu,sigxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EDMS")
    call wpkphs4(lu,edmspak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("DMSO")
    call wpkphs4(lu,dmsopak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("EDML")
    call wpkphs4(lu,edmspal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("DMSL")
    call wpkphs4(lu,dmsopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("  OH")
    call wpkphs4(lu,  ohpak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("H2O2")
    call wpkphs4(lu,h2o2pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("  O3")
    call wpkphs4(lu,  o3pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8(" NO3")
    call wpkphs4(lu, no3pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("HNO3")
    call wpkphs4(lu,hno3pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8(" NH3")
    call wpkphs4(lu, nh3pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8(" NH4")
    call wpkphs4(lu, nh4pak,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8(" OHL")
    call wpkphs4(lu,  ohpal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("H2OL")
    call wpkphs4(lu,h2o2pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8(" O3L")
    call wpkphs4(lu,  o3pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("NO3L")
    call wpkphs4(lu, no3pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("HNOL")
    call wpkphs4(lu,hno3pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("NH3L")
    call wpkphs4(lu, nh3pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("NH4L")
    call wpkphs4(lu, nh4pal,levox,ibuf,lonsl,nlat,ilat,ilev,lev,lx)

    ibuf(3) = nc4to8("SCLF")
    call wpkphs4(lu,sclfpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SCDN")
    call wpkphs4(lu,scdnpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SLWC")
    call wpkphs4(lu,slwcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("  GT")
    call wpkphs4(lu,  gtpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" GTA")
    call wpkphs4(lu, gtapak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" SIC")
    call wpkphs4(lu, sicpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSO")
    call wpkphs4(lu, fsopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CSZ")
    call wpkphs4(lu, cszpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("PBLH")
    call wpkphs4(lu,pblhpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSG")
    call wpkphs4(lu, fsgpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSD")
    call wpkphs4(lu, fsdpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSF")
    call wpkphs4(lu, fsfpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSV")
    call wpkphs4(lu, fsvpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSI")
    call wpkphs4(lu, fsipal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FSR")
    call wpkphs4(lu, fsrpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FSRC")
    call wpkphs4(lu,fsrcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FDL")
    call wpkphs4(lu, fdlpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FDLC")
    call wpkphs4(lu,fdlcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" FLG")
    call wpkphs4(lu, flgpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FSLO")
    call wpkphs4(lu,fslopal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FLAM")
    call wpkphs4(lu,flampal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FSAM")
    call wpkphs4(lu,fsampal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FLAN")
    call wpkphs4(lu,flanpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("FSAN")
    call wpkphs4(lu,fsanpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" PAR")
    call wpkphs4(lu, parpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" OLR")
    call wpkphs4(lu, olrpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("OLRC")
    call wpkphs4(lu,olrcpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CSB")
    call wpkphs4(lu, csbpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" CLB")
    call wpkphs4(lu, clbpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("GICN")
    call wpkphs4(lu,gicnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SICN")
    call wpkphs4(lu,sicnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CLWT")
    call wpkphs4(lu,clwtpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("CICT")
    call wpkphs4(lu,cictpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("STMX")
    call wpkphs4(lu,stmxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("STMN")
    call wpkphs4(lu,stmnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SRHN")
    call wpkphs4(lu,srhnpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SRHX")
    call wpkphs4(lu,srhxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" SWX")
    call wpkphs4(lu, swxpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SWXU")
    call wpkphs4(lu,swxupak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SWXV")
    call wpkphs4(lu,swxvpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("PHIS")
    call wpkphs4(lu,phispak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("PBLT")
    call wpkphs4(lu,pbltpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" TCV")
    call wpkphs4(lu, tcvpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" VER")
    call wpkphs4(lu,ometpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" DET")
    call wpkphs4(lu,zdetpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("WTAB")
    call wpkphs4(lu,wtabpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
    ibuf(3) = nc4to8(" CLB")
    call wpkphs4(lu, clbpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,llwt)

    ibuf(3) = nc4to8(" CSB")
    call wpkphs4(lu, csbpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" CSD")
    call wpkphs4(lu, csdpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" CSF")
    call wpkphs4(lu, csfpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" FDL")
    call wpkphs4(lu, fdlpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,llwt)

    ibuf(3) = nc4to8("FDLC")
    call wpkphs4(lu,fdlcpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,llwt)

    ibuf(3) = nc4to8(" FLG")
    call wpkphs4(lu, flgpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,llwt)

    ibuf(3) = nc4to8(" FSD")
    call wpkphs4(lu, fsdpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" FSF")
    call wpkphs4(lu, fsfpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" FSG")
    call wpkphs4(lu, fsgpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" FSI")
    call wpkphs4(lu, fsipat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" FSV")
    call wpkphs4(lu, fsvpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8(" PAR")
    call wpkphs4(lu, parpat,  im,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ntbs=im*nbs
    ibuf(3) = nc4to8("FSDB")
    call wpkphs4(lu, fsdbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8("FSFB")
    call wpkphs4(lu, fsfbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8("FSSB")
    call wpkphs4(lu, fssbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8("CSDB")
    call wpkphs4(lu, csdbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8("CSFB")
    call wpkphs4(lu, csfbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    ibuf(3) = nc4to8("FSCB")
    call wpkphs4(lu,fsscbpat,ntbs,ibuf,lonsl,nlat,ilat,ilev, lev,lswt)

    do n=1,ntrac
      call name2(nam,'SF',n)
      ibuf(3) =nam
      call wpkphs4(lu,sfrcpal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)
    end do

    ibuf(3) = nc4to8(" CCV")
    call wpkphs4(lu,clcvpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ECO2")
    call wpkphs4(lu,eco2pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ECOL")
    call wpkphs4(lu,eco2pal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("QWF0")
    call wpkphs4(lu,qwf0pal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("QWFM")
    call wpkphs4(lu,qwfmpal,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" PWM")
    call wpkphs4(lu,pwatpam,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" QHM")
    call wpkphs4(lu,qtphpam,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" QFM")
    call wpkphs4(lu,qtpfpam,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8(" QTM")
    call wpkphs4(lu,qtptpam,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SPOT")
    call wpkphs4(lu,spotpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST01")
    call wpkphs4(lu,st01pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST02")
    call wpkphs4(lu,st02pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST03")
    call wpkphs4(lu,st03pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST04")
    call wpkphs4(lu,st04pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST06")
    call wpkphs4(lu,st06pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST13")
    call wpkphs4(lu,st13pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST14")
    call wpkphs4(lu,st14pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST15")
    call wpkphs4(lu,st15pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST16")
    call wpkphs4(lu,st16pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("ST17")
    call wpkphs4(lu,st17pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SUZ0")
    call wpkphs4(lu,suz0pak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("UZ0L")
    call wpkphs4(lu,suz0pal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("SLAI")
    call wpkphs4(lu,pdsfpak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("LAIL")
    call wpkphs4(lu,pdsfpal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
    !
    !         * tracer fields.
    !
    do n=1,ntrac

      call name2(nam,'XS',n)
      ibuf(3) =nam
      call wpkphs4(lu,xsfxpak(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, &
                         lev,lh)

      call name2(nam,'XT',n)
      ibuf(3) =nam
      call wpkphs4(lu,xsfxpal(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, lev,lh)

      call name2(nam,'VM',n)
      ibuf(3) =nam
      call wpkphs4(lu,xtvipam(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, lev,lh)

      call name2(nam,'VH',n)
      ibuf(3) =nam
      call wpkphs4(lu,xtphpam(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, lev,lh)

      call name2(nam,'VF',n)
      ibuf(3) =nam
      call wpkphs4(lu,xtpfpam(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, lev,lh)

      call name2(nam,'VT',n)
      ibuf(3) =nam
      call wpkphs4(lu,xtptpam(1,n),   1,ibuf,lonsl,nlat,ilat,ilev, lev,lh)

      call name2(nam,'W0',n)
      ibuf(3) =nam
      call wpkphs4(lu,xwf0pal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

      call name2(nam,'WM',n)
      ibuf(3) =nam
      call wpkphs4(lu,xwfmpal(1,1,n),ilev,ibuf,lonsl,nlat,ilat, ilev,lev,lh)

    end do
    !
    !         * tracer flux corrections
    !
#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
    if (mynode==0) then
      do n=1,ntrac
        call name2(nam,'XC',n)
        ibuf(3) =nam
        xsfxw8(1)=xsfxt(n)    ! current flux
        xsfxw8(2)=xsfxtc(n)   ! cumulative flux
        xsfxw8(3)=xtvit0(n)   ! initial burden
        xsfxw8(4)=xtvit(n)    ! current burden
        xsfxw8(5)=xsfxcorr(n) ! flux correction
        nwds=5*machine
        call setlab(ibuf,nc4to8("DATA"),kount,nam,1,nwds,1,0,0)
        call putfld2(lu,xsfxw,ibuf,mx)
        write(6,'(A,I2,5(A,E22.15))')'N=',n, &
        ' XSFXT=',xsfxt(n), &
        ' XSFXTC=',xsfxtc(n), &
        ' XTVIT0=',xtvit0(n), &
        ' XTVIT=',xtvit(n), &
        ' XSFXCORR=',xsfxcorr(n)
      end do
    end if
#endif
#endif
#endif

#if defined explvol
    if (ivtau == 1) then ! sato-like data
          ibuf(3) = nc4to8("VTAU")
          call wpkphs4(lu,vtaupak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VTAL")
          call wpkphs4(lu,vtaupal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("TROP")
          call wpkphs4(lu,troppak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("TROL")
          call wpkphs4(lu,troppal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    else if (ivtau == 2) then ! ethz data

! write zonal fields
          call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsz+1,nlat, &
                 khem,0)

         do ib = 1, nbs

            WRITE(VNAM,'(A3,I1)') "SWE",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_ext_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "SLE",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_ext_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "SWS",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_ssa_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "SLS",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_ssa_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "SWG",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_g_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "SLG",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,sw_g_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

       end do

       do ib = 1, nbl

            WRITE(VNAM,'(A3,I1)') "LWE",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_ext_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "LLE",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_ext_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "LWS",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_ssa_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "LLS",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_ssa_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "LWG",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_g_sa_pak(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

            WRITE(VNAM,'(A3,I1)') "LLG",IB
            ibuf(3) =  nc4to8(vnam)
            call wpkphs4(lu,lw_g_sa_pal(1,1,ib),levsa,ibuf,lonsz, &
                    nlat,ilat,ilev,lev,lsa)

         end do ! ib

          ibuf(3) = nc4to8("W055")
          call wpkphs4(lu,w055_ext_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

          ibuf(3) = nc4to8("WL55")
          call wpkphs4(lu,w055_ext_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

          ibuf(3) = nc4to8("W110")
          call wpkphs4(lu,w110_ext_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

          ibuf(3) = nc4to8("WL11")
          call wpkphs4(lu,w110_ext_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

          ibuf(3) = nc4to8("PRSP")
          call wpkphs4(lu,pressure_sa_pak,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

          ibuf(3) = nc4to8("PRSL")
          call wpkphs4(lu,pressure_sa_pal,levsa,ibuf,lonsz,nlat,ilat, &
                  ilev,lev,lsa)

! write grid fields
          call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat, &
                 khem,0)

          ibuf(3) = nc4to8("TROP")
          call wpkphs4(lu,troppak,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("TROL")
          call wpkphs4(lu,troppal,   1,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    end if ! ivtau

#endif

#if (defined(pla) && defined(pam))
    ibuf(3) = nc4to8("SSLD")
    call wpkphs4(lu,ssldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("RESS")
    call wpkphs4(lu,resspak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("VESS")
    call wpkphs4(lu,vesspak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("DSLD")
          call wpkphs4(lu,dsldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("REDS")
          call wpkphs4(lu,redspak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VEDS")
          call wpkphs4(lu,vedspak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("BCLD")
          call wpkphs4(lu,bcldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("REBC")
          call wpkphs4(lu,rebcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VEBC")
          call wpkphs4(lu,vebcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("OCLD")
          call wpkphs4(lu,ocldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("REOC")
          call wpkphs4(lu,reocpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VEOC")
          call wpkphs4(lu,veocpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("AMLD")
          call wpkphs4(lu,amldpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("REAM")
          call wpkphs4(lu,reampak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VEAM")
          call wpkphs4(lu,veampak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8(" FR1")
          call wpkphs4(lu, fr1pak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8(" FR2")
          call wpkphs4(lu, fr2pak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("ZCDN")
          call wpkphs4(lu,zcdnpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("BCIC")
          call wpkphs4(lu,bcicpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          indt=0
          do ind=1,kextt
            indt=indt+1
            call name2(nam,'OE',indt)
            ibuf(3) = nam
            call wpkphs4(lu,oednpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)

            indt=indt+1
            call name2(nam,'OE',indt)
            ibuf(3) = nam
            call wpkphs4(lu,oercpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
          end do

          ibuf(3) = nc4to8("OI01")
          call wpkphs4(lu,oidnpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("OI02")
          call wpkphs4(lu,oircpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("S100")
          call wpkphs4(lu,svvbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("S101")
          call wpkphs4(lu,psvvpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("G100")
          call wpkphs4(lu,qgvbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("D100")
          call wpkphs4(lu,qdvbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("H100")
          call wpkphs4(lu,ogvbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          do isi=1,isaintt
            call name2(nam,'P1',isi)
            ibuf(3) = nam
            call wpkphs4(lu,pnvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)

            call name2(nam,'Q1',isi)
            ibuf(3) = nam
            call wpkphs4(lu,qnvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'O1',isi)
            ibuf(3) = nam
            call wpkphs4(lu,onvbpak(1,1,isi),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
          end do

          indt=0
          do k=1,kintt
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P2',indt)
            ibuf(3) = nam
            call wpkphs4(lu,psvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'Q2',indt)
            ibuf(3) = nam
            call wpkphs4(lu,qsvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'O2',indt)
            ibuf(3) = nam
            call wpkphs4(lu,osvbpak(1,1,isi,k),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
          end do
          end do

          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            call name2(nam,'S2',ind)
            ibuf(3) = nam
            call wpkphs4(lu,svmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'G2',ind)
            ibuf(3) = nam
            call wpkphs4(lu,qgmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'D2',ind)
            ibuf(3) = nam
            call wpkphs4(lu,qdmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'H2',ind)
            ibuf(3) = nam
            call wpkphs4(lu,ogmbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'S3',ind)
            ibuf(3) = nam
            call wpkphs4(lu,svcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'G3',ind)
            ibuf(3) = nam
            call wpkphs4(lu,qgcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'D3',ind)
            ibuf(3) = nam
            call wpkphs4(lu,qdcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            call name2(nam,'H3',ind)
            ibuf(3) = nam
            call wpkphs4(lu,ogcbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
          end do

          indt=0
          do i=1,nrmfldl
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P3',indt)
            ibuf(3) = nam
            call wpkphs4(lu,pnmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'Q3',indt)
            ibuf(3) = nam
            call wpkphs4(lu,qnmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'O3',indt)
            ibuf(3) = nam
            call wpkphs4(lu,onmbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'P4',indt)
            ibuf(3) = nam
            call wpkphs4(lu,pncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'Q4',indt)
            ibuf(3) = nam
            call wpkphs4(lu,qncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'O4',indt)
            ibuf(3) = nam
            call wpkphs4(lu,oncbpak(1,1,isi,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
          end do
          end do

          indt=0
          do i=1,nrmfldl
          do k=1,kintt
          do isi=1,isaintt
            indt=indt+1
            call name2(nam,'P5',indt)
            ibuf(3) = nam
            call wpkphs4(lu,psmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'Q5',indt)
            ibuf(3) = nam
            call wpkphs4(lu,qsmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'O5',indt)
            ibuf(3) = nam
            call wpkphs4(lu,osmbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'P6',indt)
            ibuf(3) = nam
            call wpkphs4(lu,pscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'Q6',indt)
            ibuf(3) = nam
            call wpkphs4(lu,qscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
            call name2(nam,'O6',indt)
            ibuf(3) = nam
            call wpkphs4(lu,oscbpak(1,1,isi,k,i),ilev,ibuf,lonsl,nlat, &
                                                 ilat,ilev,lev,lh)
          end do
          end do
          end do

          indt=0
          do kx=1,kextt
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call wpkphs4(lu,devbpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                     ilev,lev,lh)
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call wpkphs4(lu,pdevpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                     ilev,lev,lh)

            nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
            do ind=1,nrmfldl
              indt=indt+1
              call name3(nam,'D',indt)
              ibuf(3) = nam
              call wpkphs4(lu,dembpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                                ilat,ilev,lev,lh)
              indt=indt+1
              call name3(nam,'D',indt)
              ibuf(3) = nam
              call wpkphs4(lu,decbpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                                ilat,ilev,lev,lh)
            end do
          end do

          indt=indt+1
          call name3(nam,'D',indt)
          ibuf(3) = nam
          call wpkphs4(lu,divbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          indt=indt+1
          call name3(nam,'D',indt)
          ibuf(3) = nam
          call wpkphs4(lu,pdivpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call wpkphs4(lu,dimbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            indt=indt+1
            call name3(nam,'D',indt)
            ibuf(3) = nam
            call wpkphs4(lu,dicbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
          end do

          indt=0
          do kx=1,kextt
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call wpkphs4(lu,revbpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                     ilev,lev,lh)
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call wpkphs4(lu,prevpak(1,1,kx),ilev,ibuf,lonsl,nlat,ilat, &
                                                     ilev,lev,lh)

            nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
            do ind=1,nrmfldl
              indt=indt+1
              call name3(nam,'R',indt)
              ibuf(3) = nam
              call wpkphs4(lu,rembpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                                ilat,ilev,lev,lh)
              indt=indt+1
              call name3(nam,'R',indt)
              ibuf(3) = nam
              call wpkphs4(lu,recbpak(1,1,kx,ind),ilev,ibuf,lonsl,nlat, &
                                                ilat,ilev,lev,lh)
            end do
          end do

          indt=indt+1
          call name3(nam,'R',indt)
          ibuf(3) = nam
          call wpkphs4(lu,rivbpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          indt=indt+1
          call name3(nam,'R',indt)
          ibuf(3) = nam
          call wpkphs4(lu,privpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
          nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
          do ind=1,nrmfldl
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call wpkphs4(lu,rimbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
            indt=indt+1
            call name3(nam,'R',indt)
            ibuf(3) = nam
            call wpkphs4(lu,ricbpak(1,1,ind),ilev,ibuf,lonsl,nlat,ilat, &
                                                      ilev,lev,lh)
          end do
#if defined radforce
          ibuf(3) = nc4to8("SULI")
          call wpkphs4(lu,sulipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("RSUI")
          call wpkphs4(lu,rsuipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VSUI")
          call wpkphs4(lu,vsuipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("F1SU")
          call wpkphs4(lu,f1supak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("F2SU")
          call wpkphs4(lu,f2supak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("BCLI")
          call wpkphs4(lu,bclipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("RBCI")
          call wpkphs4(lu,rbcipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("VBCI")
          call wpkphs4(lu,vbcipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("F1BC")
          call wpkphs4(lu,f1bcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("F2BC")
          call wpkphs4(lu,f2bcpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("OCLI")
          call wpkphs4(lu,oclipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

          ibuf(3) = nc4to8("ROCI")
          call wpkphs4(lu,rocipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("VOCI")
    call wpkphs4(lu,vocipak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("F1OC")
    call wpkphs4(lu,f1ocpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)

    ibuf(3) = nc4to8("F2OC")
    call wpkphs4(lu,f2ocpak,ilev,ibuf,lonsl,nlat,ilat,ilev,lev,lh)
#endif
#endif
#if defined agcm_river_routing
!
    if (mynode==0) then
      call setlab(ibuf,nc4to8("GRID"),kount,-1,1,lonsl+1,nlat,10,0)

      ibuf(3) = nc4to8("YGWO")
      call putfld2(lu,ygwogrd,ibuf,ip0f)

      ibuf(3) = nc4to8("YGWS")
      call putfld2(lu,ygwsgrd,ibuf,ip0f)

      ibuf(3) = nc4to8("YSWO")
      call putfld2(lu,yswogrd,ibuf,ip0f)

      ibuf(3) = nc4to8("YSWS")
      call putfld2(lu,yswsgrd,ibuf,ip0f)

      ibuf(3) = nc4to8("YSWI")
      call putfld2(lu,yswigrd,ibuf,ip0f)

      ibuf(3) = nc4to8("YDEP")
      call putfld2(lu,ydepgrd,ibuf,ip0f)
    end if
#endif

    close(lu)
  end if
  !---------------------------------------------------------------------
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
