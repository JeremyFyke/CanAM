#include "cppdef_config.h"
!! --- NEW: #define gaschem

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module physici_mod

implicit none; private

public :: physici

contains

subroutine physici(jlat, &
                         qg,     tg,     xg,     ug,     vg, pressg, wg, &
                         qorow,  xorow, &
                         qtg,    ttg,    xtg,    utg,    vtg, &
                         sgj,    shj,   sgbj,   shtj,   dsgj,   dshj, &
                         radj,   arearow,  ilsl,     jl,dlonrow, &
                         envelop,   igwd, gspong,gnogwds,gnogwdh,gnogwdm,  ncdim,  nadim, &
                         nazmth,   nhar, &
                         delt,  dtadv,   iday,   lday,   mday,  mdayt,   incd, &
                         lmam,   lcsw,   lclw, lscosp, &
                         icsw,   isgg,  isbeg,  israd,  ismon,   ishf,   iexplvol, &
                         ivtau, &
                         kstart,  kount,    gmt,  moist, &
                         lev,    il1,    il2, &
                         itrac,itraflx, &
                         itradv, itrphs, itrlvs, itrlvf, itrwet, itrcch, itrdry, &
                         iaind,ntracp,itrsrf,contrac,mw,tmin, physici_entry_checkpoint, &
                         physici_exit_checkpoint, pm)

  !   * Apr 19/2021 - M. Lazare/
  !   *             - C. Seinen.  - For RC5.1: TKE is now a namelist switch and "ibfb" removed.
  !   * Nov 13/2020 - C. McL.     - Add nonoro GWD fields (FTNE, FTNW, FTNY, TDNX, TDNY, RHOG)
  !
  !     * Mar 23/2021 - B. Winter   - Add gas tracers to common block ITRIND
  !     * jan 24/2020 - s. kharin   - fix array bounds in urow and vrow as (il1:il2,1:ilev)
  !     * mar 14/2019 - j. cole     - add ghan radiative forcing
  !     * feb 01/2019 - v. arora    - treat radiatively and biogechemically coupled
  !                                   simulations properly through decoupled_rad_co2
  !                                   and decoupled_bgc_co2 cpp switches
  !     * nov 28/2018 - m.lazare.   - only inject xsfxrow for co2 if not specified_co2.
  !     * nov 05/2018 - m.lazare.   - comment out abort for physici, -40 crash.
  !     * nov 03/2018 - m.lazare.   - pass in new gsnorow to sfcproc2 and accumulate new fnlarow.
  !     *                           - define save3hr and calculate new 3hr save fields.
  !     *                           - pass in save3hr to sfcproc2 and pass out new rof3hrol,pcpn3hrow.
  !     * nov 01/2018 - m.lazare.   - add lower bound of zero to rainls like other pcp-like fields.
  !     * oct 22/2018 - m.lazare.   - work arrays {ufrow,vfrow} added and passed into gwd
  !     *                             routine so that evd/sponge tendencies are calculated
  !     *                             properly (bugfix which is bit-for-bit otherwise).
  !     * oct 01/2018 - s.kharin    - add xtviros for sampled burdens. add co2 correction.
  !     * aug 23/2018 - vivek arora - remove passing of of pfhc and pexf to sfcproc2
  !     * aug 14/2018 - m.lazare.   - remove gtrol.
  !     * aug 13/2018 - m.lazare.   - remove iocean and icemod.
  !     *                           - removes {gt,sic,sicn}rom and {sic,sicn}rol.
  !     * aug 11/2018 - m.lazare.     maskrow -> flndrow in calls to cosp and pamdriv.
  !     * aug 01/2018 - m.lazare.     remove unused resrow.
  !     * jul 30/2018 - m.lazare.   - unused fmirow removed.
  !     * jul 29/2018 - m.lazare.     remove " #if ndef transient_ozone_concentrations"
  !     *                             sections.
  !     * jul 27/2018 - m.lazare.   - "qprsc" -> "qprhsc" in one place (bugfix) for fiz.
  !     *                           - modify printout for physici,-40 crash to provide more
  !     *                             debugging information.
  !     * apr 26/2018 - j. cole     - remove calculation of clwt,cict, cldt by clouds18
  !     * mar 09/2018 - m.lazare.   - beg  and bwg  changed from pak/row to
  !     *                             pal/rol.
  !     * feb 27/2018 - m.lazare.   - nups removed.
  !     * feb 27/2018 - m.lazare.   - qfsl and begl changed from pak/row to
  !     *                             pal/rol.
  !     *                           - added {begk,bwgk,bwgl,qfso}.
  !     * feb 24/2018 - m.lazare.    - add {utendcv,vtendcv} work fields, initialize
  !     *                              to zero at start of routine next to
  !     *                              {utendgw,vtendgw}, pass to convection instead
  !     *                              of {utendgw,vtendgw} and additionally pass into
  !     *                              vertical diffusion.
  !     * feb 18/2018 - m.lazare.    - revised (two) calls to ozone routine ozon15.
  !     * feb 06/2018 - m.lazare.    - revised call to revised gwd routine.
  !     * nov 01/2017 - j. cole.     - add code to support cmip6 stratospheric
  !     *                              aerosols.
  !     * aug 12/2017 - m.lazare.    - pass new fnrot to sfcproc2.
  !     *                            - add lakes stuff.
  !     *                            - modification to ice fraction
  !     *                              passed to drydep6.
  !     *                            - calculation of fwatrow modified
  !     *                              to account for lakes.
  !     * aug 07/2017 - m.lazare.    new git verison.
  !     * feb 14/2015 - m.lazare/    new version for gcm18:
  !     *               k.vonsalzen/ - uses new psizes_18 and calls revised
  !     *               j.cole.        sfcproc2 and new insemi3,cond11,
  !     *                              conv17,raddriv10,gwdfl17,drydep6,
  !     *                              vrtdf21,comrow12.
  !     *                            - ico2 always part of itrind.
  !     *                            - dry convective adjustment (convec14)
  !     *                              is removed.
  !     *                            - ideb is now made threadprivate.
  !     *                            - gcrow is removed (for fractional
  !     *                              tiles); it is replaced by maskrow
  !     *                              if necessary, otherwise flndrow.
  !     *                              part of this involves replacing calls
  !     *                              to the interpolation routine intgtio2
  !     *                              by a new INTFLD  which doesn't use
  !     *                              gcrow, as well as no prntrow of gcrow.
  !     *                            - some code is added for possible
  !     *                              use with a staggered version (not
  !     *                              currently active), including a call
  !     *                              to a new routine tqgcal.
  !     *                            - abort at start of routine if any
  !     *                              of incoming {sicn,sic,sno} are
  !     *                              negative.
  !     *                            - "1:ILG" is replaced by "IL1:IL2"
  !     *                              in 2 places to avoid possible
  !     *                              memory fault where indices
  !     *                              outside physical range of longitude
  !     *                              may not have defined values.
  !     *                            - add code to support fractional
  !     *                              land/water/ice.
  !     *                            - remove unnecesary call to old gwd
  !     *                              routine gwdfl10d.
  !     *                            - calculation of new diagnostic fields
  !     *                              {rainsrol,snowsrol}.
  !     *                            - cuscpla is changed to 0.90 for
  !     *                              non-ctem and is now the same value
  !     *                              for both ctem and class.
  !     *                            - significant changes to call to
  !     *                              pamdriv and add call to new pamdiag,
  !     *                              for pla.
  !     *                            - add llidartemp to lvcosp common block.
  !     *                            - pass new {begirol,begorol,obegrol,
  !     *                              hflirol,bwgorol,obwgrol} to sfcproc2.
  !     *                            - rainls and snow coming out of cond11
  !     *                              are now in proper mks units, so
  !     *                              no conversion required.
  !     * nov 16/2013 - k.vonsalzen/ previous version physich for gcm17:
  !     *               j.cole.      - fix missing arguments to diagnostic
  !     *                              call to raddriv for radiative
  !     *                              forcing and declare them.
  !     *                              the big ones are the band-by-band
  !     *                              solar results.
  !     *                            - remove the update of aerin for
  !     *                              diagnostic radiative forcing
  !     *                              calculations for pla.
  !     *                            - "Use" the cuscpla paramater from
  !     *                              duparm1 to declare it and add
  !     *                              code to set the value depending
  !     *                              on the ctem switch.
  !     * jul 31/2013 - k.vonsalzen. changes for pla (cosmetic otherwise):
  !     *                            - define, initialize and pass in
  !     *                              internal work array zfsh to pamdriv,
  !     *                              along with pressg, in conjunction
  !     *                              with changes made to that routine.
  !     *                            - add debug "hooks" (jlatt,kountt).
  !     * jul 15/2013 - m.lazare/    new version for gcm17:
  !     *               k.vonsalzen/ - revised calls to new subroutines and
  !     *               j.cole/        common decks and modules.
  !     *               m.namazi/    - implementation of
  !     *               j.li.          "specified_anncycle_co2_lowlev"
  !     *                              cpp option.
  !     *                            - set integer :: switch to be passed
  !     *                              to correlated-k in conjunction
  !     *                              with mam cpp switch, so that
  !     *                              single {hrs,hrl} arrays are
  !     *                              calculated as usual for non-mam,
  !     *                              rather than summing individual
  !     *                              gas contributions.
  !     *                            - use a broader temperature range
  !     *                              {120,360} for radiation without aborting.
  !     *                            - additional microsphysics diagnostic
  !     *                              output.
  !     *                            - implement pam capability via cpp switch.
  !     *                            - calls class_v3.6 (sfcproc) instead
  !     *                              of class_v2.7 (class16). rain and snow
  !     *                              falls are passed in separately rather
  !     *                              than total precipitation.
  !     *                            - implement extensive code
  !     *                              changes to support new
  !     *                              "isnoalb" cpp option.
  !     * oct 02/2012 - m.lazare.    - cosmetic correction to call ghg_scenario2.
  !     * may 09/2012 - m.lazare/    previous version physicg for gcm16:
  !     *               k.vonsalzen/ - calls to new subroutines.
  !     *               L.SOLHEIM/   - Yiran/Knut's new dust code
  !     *               j.cole/        including extra diagnostic fields
  !     *               j.li/          controlled by "aodpth" and
  !     *               d.plummer/     "xtradust" cpp directives, as
  !     *               v.formichev/   well as associated radiative
  !     *               y.peng.        cloud forcing specified by "AERORF".
  !     *                            - update tfrow whenever throw is
  !     *                              modified, for consistency.
  !     *                            - bugfix in calculation of ctem
  !     *                              accumulation over coupling
  !     *                              frequency for thliqcrol,thicecrol
  !     *                              (ignd->k).
  !     *                            - change permitted temperature range
  !     *                              in abort condition just before
  !     *                              call to radiation, in order to
  !     *                              allow mam typical temperatures
  !     *                              as well.
  !     *                            - modify calls to new raddriv8 for
  !     *                              radiative forcing and mcica.
  !     *                            - revised methane proxy from ecmwf,
  !     *                              including parameterization for
  !     *                              middle atmosphere.
  !     *                            - support ioztyp=5 (hybrid mix of
  !     *                              randel and cmam, from dave p).
  !     *                            - integration of mam radiation
  !     *                              (from victor/jiangnan) with
  !     *                              correlated-k, including new
  !     *                              output fields {fsan,flan} for
  !     *                              non-lte absorbed radiative fluxes.
  !     *                            - {fsr,fsrc,olr,olrc} replaces
  !     *                              {fsa,fla,fstc,fltc} and add flam,
  !     *                              the l/w counterpart of fsam.
  !     *                            - revised random number generator
  !     *                              where the seeding is done in the
  !     *                              gcm driver and passed in
  !     *                              (iseedpak/iseedrow).
  !     * jun 03/2010 - m.lazare/    previous version physicfi for gcm15i:
  !     *               k.vonsalzen/ - new calls to changed subroutines.
  !     *               l.solheim/   - modifications for proper
  !     *               j.cole/        calculation of diagnostic "FSO",
  !     *               j.li.          including changes to radiation.
  !     *                            - implement cosp simulator and
  !     *                              integrate with mcica (using cpp
  !     *                              directives).
  !     *                            - calculations for new diagnostic
  !     *                              fields: swx,swxu,swxv,swa,pmsl,
  !     *                              srh,srhn,srhx,fssc,fsdc,omet
  !     *                              and remove swmx.
  !     *                            - bugfix for time interpolation
  !     *                              of explosive volcanic optical
  !     *                              depth (vtau) and tropopause height
  !     *                              (trop) in calls to intgtio2, to
  !     *                              use "MDAYT" instead of "MDAY".
  !     *                            - add code for carbon cycle, including
  !     *                              ico2 for carbon tracer, support for
  !     *                              "SPECIFIED_CO2" and "DECOUPLED_RAD_CO2"
  !     *                              options.
  !     *                            - add code for ctem under control of
  !     *                              cpp directive, which translates into
  !     *                              integer :: control variable "ICTEMMOD"
  !     *                              (=0/1 for off/on).
  !     *                            - add calculation of additional other
  !     *                              fields passed to coupler: ofsg,pmsl.
  !     *                            - major overhaul of aerosol emissions
  !     *                              by knut, including new input arrays,
  !     *                              the use of a general "XEMIS" physics
  !     *                              work array for accumulating emissions,
  !     *                              compartementalizing the {read, time
  !     *                              interpolation, and the insertion in
  !     *                              the vertical} into 3 separate called
  !     *                              comdecks ({getemi,intemi,insemi},
  !     *                              respectively).
  !     *                            - define an internal physics 3d work
  !     *                              array (co2chm) which is passed to
  !     *                              convection instead of co2_ppm which
  !     *                              was promoted to a 3d array inside
  !     *                              the convection. this handles all
  !     *                              cases including the one which
  !     *                              was inconsistent before, ie the
  !     *                              "FREE-CO2" option.
  !     *                            - new code to handle transient ozone
  !     *                              for both radiation ("OZPHS") and
  !     *                              chemistry ("OZCHM"), through calls
  !     *                              to new subroutine "INTRANOZ". also,
  !     *                              modifications were done to support
  !     *                              the randel ozone option (ioztyp=4).
  !     *                            - uses new psizes_15i module.
  !     *                            - update directives turned into
  !     *                              cpp directives.
  !     *                            - ilevp1 -> ilev+1 in 2 array dimensions.
  !     *                            - remove "SAVE" attributes and
  !     *                              "THREADPRIVATE" associations for
  !     *                              several work arrays in "RADFORCE"
  !     *                              cpp section, as well as for "CO2CHM"
  !     *                              and the ghg row/rox work arrays,
  !     *                              so that will compile in rpn
  !     *                              environment as well (where "ILG"
  !     *                              and "ILEV" are not parameters.
  !     * feb 24/2009 - m.lazare/    previous version physicfh for gcm15h:
  !     *               k.vonsalzen/ - new diagnostic calculation of
  !     *               l.solheim/     cloud amount with optical depth
  !     *               j.cole/        cutoff added (cldo).
  !     *               j.li.        - support for surface emissivity
  !     *                              <1 added over oceans.
  !     *                            - set minimum cloud water content
  !     *                              (cldwatmin) to zero.
  !     *                            - initalize in-cloud and clear-sky
  !     *                              tracer mixing ratios using the
  !     *                              ratio of in-cloud over clear-sky
  !     *                              from the previous time step.
  !     *                              this new field is sfrcrol.
  !     *                            - remove imposition of cloud block
  !     *                              minimum of "ANU", ie the
  !     *                              inhomogeneity, for mcica.
  !     *                            - support for 3-d ghg added, stored
  !     *                              in internal work arrays ending
  !     *                              in "ROX".
  !     *                            - solar variability information
  !     *                              (in "SOLV") passed to radiation
  !     *                              coming out of "SOLVAR2" module.
  !     *                              this is ok even when running
  !     *                              without solar variability.
  !     *                            - explosive volcanoes option,
  !     *                              including integer :: switch "IEXPLVOL"
  !     *                              and new fields "VTAU" and "TROP"
  !     *                              which are passed to radiation.
  !     *                            - transient and natural emissions
  !     *                              are separated in their own
  !     *                              new emission production and
  !     *                              interpolation routines. the
  !     *                              transient emissions are controlled by
  !     *                              the update directive "%DF HISTEMI".
  !     *                            - calls new subroutines, modules and
  !     *                              comdecks.
  !     * apr 22/2008 - m.lazare/    previous version physicfg for gcm15g:
  !     *               k.vonsalzen/ - move work arrays for tphrsc, etc.
  !     *               l.solheim/     options here from comrow9f.
  !     *               j.cole/      - cosmetic modifications to include
  !     *               j.li.          radiative forcing calculations:
  !     *                              do extra radiation calculations to
  !     *                              determine the lw/sw clear/all sky
  !     *                              radiative fluxes associated with a
  !     *                              specified perturbation, holding all
  !     *                              other variables as they were in
  !     *                              the first radiation calculation.
  !     *                              under control of "%DF RADFORCE",
  !     *                              a new module "RAD_FORCE" is "USED"
  !     *                              and a threadcopy of radcon (radcon_t)
  !     *                              is used to hold the "NRF" different
  !     *                              concentrations while keeping the
  !     *                              basic values in radcon are unchanged.
  !     *                            - implement changes for mcica and
  !     *                              isccp simulator.
  !     *                            - an advective timestep ("DTADV") is
  !     *                              now passed into physics in addition
  !     *                              to the actual timestep ("DELT").
  !     *                              for the spectral agcm, dtadv=2.*delt,
  !     *                              but dtadv=delt for gemclim. in this
  !     *                              way, the physics works under both
  !     *                              cases and all code involving "DELT"
  !     *                              has been modified accordingly
  !     *                              including the called subroutines.
  !     *                            - all code involving hybrid moisture/
  !     *                              tracers and associated conservation
  !     *                              has been moved to core15pg for
  !     *                              physics plug-compatability with
  !     *                              gemclim.
  !     *                            - clwt and cict are now accumulated
  !     *                              instead of sampled, using new
  !     *                              instantaneous arrays clwtrol and
  !     *                              cictrol.
  !     *                            - use of new aerocomm emissions.
  !     *                            - "LON" is now removed, to enable
  !     *                              general domain decomposition.
  !     *                            - cloud inhomogeneity factor (anu)
  !     *                              now calculated here in a new
  !     *                              routine calcanu and passed into the
  !     *                              radiation, consistent with cloud
  !     *                              properties and isccp simulator.
  !     *                            - work array zspd is now only
  !     *                              calculated once at the beginning
  !     *                              of the physics and this is used
  !     *                              to calculate surface emissivity
  !     *                              (only non-unity over open water)
  !     *                              passed into class and the radiation.
  !     *                            - new layer thickness array dz
  !     *                              calculated once and used repeatedly,
  !     *                              for instance simplifying the pbl
  !     *                              height calculation.
  !     *                            - consistent mixing length using new
  !     *                              fields almcrow and almxrow.
  !     *                            - ozone is interpolated between mid-
  !     *                              month values (with "OZINT3") based
  !     *                              on mday instead of beginning-of-month
  !     *                              based on lday.
  !     *                            - gustiness now included in "ZSPD"
  !     *                              which is used directly (instead of
  !     *                              passing gustrol and zspd separately)
  !     *                              in the surface emissivity calculation
  !     *                              and in modified routines: class15g,
  !     *                              xtemiss5, vrtdf16. thus the internal
  !     *                              work array gustrol is no longer
  !     *                              needed and has been removed.
  !     *                            - many changes to many called routines.
  !     *                            - remove unused: qtpn,utpm,vtpm,tsem,
  !     *                              ebc,eoc,eocf,eso2,evol,hvol.
  !     * jan 11/2007 - k.vonsalzen/previous version physicff for gcm15f:
  !     *               j.cole/     - isccp simulator code added from
  !     *               m.lazare.     jason. this includes promoting
  !     *                             anu, radeqvw and radeqvi to physics
  !     *                             work arrays.
  !     *                           - new sub-grid scale cloud formulation
  !     *                             for cloud inhomogeneity implemented.
  !     *                             the call to ctpmix4 is removed (as
  !     *                             is the resulting array buoy)
  !     *                             instead the new physics work array
  !     *                             qcwvar is passed out of the
  !     *                             radiation and used in all routines
  !     *                             that call "STATCLD3".
  !     * dec 22/2006 - k.vonsalzen.- xsrf definition now kg/m3 instead
  !     *                             of mmr, for better comparison with
  !     *                             obs.
  !     * nov 26/2006 - m.lazare.   - {hrsm,hrlm} removed and replaced
  !     *                             by {hrsrow,hrlrow}, since the
  !     *                             bounding for positive-definitness
  !     *                             is now done at each sub-band level.
  !     *                           - fix-up budgets for "XTRALS" by
  !     *                             adding calculations in vrtdf15,
  !     *                             which requires additional work
  !     *                             arrays "XLWROL" and "XICROL".
  !     *                           - calculate additional diagnostic
  !     *                             fields "SMC" and "DMC" which
  !     *                             represent the accumulated shallow
  !     *                             and deep mass flux in kg/m2-s,
  !     *                             respectively.
  !     * nov 25/2006 - m.lazare.   - rkmin,rkqmin,xfsrow no longer
  !     *                             passed out of vrtdf15.
  !     *                           - zdep now an internal work array
  !     *                             for xtchemie2.
  !     * sep 18/2006 - m.lazare.   - declaration of workspace for buoy
  !     *                             moved here from comrow9f (this is
  !     *                             where it should be !).
  !     *                           - new internal work array, ttgtrac,
  !     *                             added and passed to tracer call to
  !     *                             tendcl6 instead of unotnd, because
  !     *                             must be native real :: and not real*8.
  !     *                           - the strategy for momentum has been
  !     *                             changed to become more user-friendly
  !     *                             and support the 32-bit physics
  !     *                             interface for passed variables.
  !     *                             {ug,vg} are immediately stored into
  !     *                             {urow,vrow} in the physics driver upon
  !     *                             entry and thereafter only used in the
  !     *                             heat dissipation term at the end
  !     *                             it is {urow,vrow} which gets passed to
  !     *                             various subroutines. also, we
  !     *                             explicitly initialize {utendgw,vtendgw}
  !     *                             to zero at the beginning of physics,
  !     *                             rather than in the gwd routines. towards
  !     *                             the end of the physics, {utg,vtg} are
  !     *                             no longer defined in the vertical
  !     *                             diffusion; instead {utendgw,vtendgw}
  !     *                             are updated in the routine and then
  !     *                             passed out to the physics driver,
  !     *                             where they are stored back into the
  !     *                             native 32-bit tendencies (utg,vtg}
  !     *                             which are then passed out of the
  !     *                             physics.
  !     *                           - cosj and sinj no longer passed in
  !     *                             and used. instead, they are replaced
  !     *                             by cos(radj) and sin(radj).
  !     *                             radj passed to gwdsat2 instead of
  !     *                             sinj and unused cosj in gwwdfl14
  !     *                             removed.
  !     *                           - use variables instead of constants
  !     *                             in intrinsics such as "max" or
  !     *                             "min".
  !     *                           - calls revised drydep2.
  !     *                           - ah,bh removed throughout due to
  !     *                             not being used in hscal6/tendcl6.
  !     *                           - cosd,sinsd no longer passed in
  !     *                             subroutine call, now in eccent common
  !     *                             block.
  !     *                           - unused common block "EPSICE" removed.
  !     *                           - unused qrefl,qrefu,xscl0,xsrc0 not
  !     *                             passed.
  !     *                           - calling sequence reorganized for
  !     *                             clarity.
  !     *                           - iocean,icemod,itrac passed in call
  !     *                             and "IOPTION" common block removed.
  !     *                           - icsw,isgg,isbeg,israd,ismon,ishf,jlatpr
  !     *                             passed through call and "INTVLS",
  !     *                             "HFSAVE" common blocks removed.
  !     *                           - "MOIST" passed through call and
  !     *                             "SIZES" common block removed.
  !     *                           - delt,iday,lday,mday,mdayt,incd passed
  !     *                             through call and "TIMES" common block
  !     *                             removed.
  !     *                           - cleanup of mam radiation: everything
  !     *                             hidden in new subroutine "MAMRAD_INIT"
  !     *                             and all referenced common blocks
  !     *                             (radcons,radsize,mesh,therdat,thersh,
  !     *                             regmesh) removed.
  !     *                             the call to mamrad3 is also simplified
  !     *                             as a result.
  !     *                            - removal of all internal workspace
  !     *                              involving pointers wrk and va, in
  !     *                              conjunction with preparing version
  !     *                              for rpn integration. most called
  !     *                              subroutines revised accordingly.
  !     *                            - calls new comrow9f with hardcoded
  !     *                              real*8.
  !     *                            - "Uses" psizes_15f instead of
  !     *                              psizes_15d.
  !     *                            - calls new holefil3 instead of
  !     *                              holefil2.
  !     * may 08/2006 - m.lazare/    prevous version physicfe for gcm15e:
  !     *               k.vonsalzen. - clear-sky relative humidity
  !     *                              and specific humidity now
  !     *                              calculated in cond4 and passed
  !     *                              to radiation (instead of all-sky).
  !     *                            - chtop and mtop are no longer
  !     *                              calculated at the beginning of
  !     *                              the physics for each latitude
  !     *                              slice and subsequently used.
  !     *                              instead, each subroutine which
  !     *                              does moist processes handles the
  !     *                              case of es>p in a self-limiting
  !     *                              fashion so that calculations are
  !     *                              done over the whole vertical
  !     *                              domain. chtop is left as a general
  !     *                              work array (ie used in vrtdf14).
  !     *                            - a revised convec13 now only does
  !     *                              dry convective adjustment (with
  !     *                              resulting simplification in
  !     *                              pointers).
  !     *                            - many cosmentic modifications to
  !     *                              radiation, including lwtop now
  !     *                              defined in section 0 and passed
  !     *                              passed in through a common block
  !     *                              (based on model hybrid levels etah)
  !     *                              instead of being defined for each
  !     *                              latitude slice at the beginning
  !     *                              of the physics based on local
  !     *                              pressure.
  !     *                            - no "offset" for es <-> q at
  !     *                              beginning and end of physics, to
  !     *                              ensure q does not come in as zero
  !     *                              on the grid (hence new hscal5 and
  !     *                              tendcl5).
  !     *                            - a more precise and consistent (with
  !     *                              the l/w radiation) approach for
  !     *                              total overlapped cloud is used in
  !     *                              the new clouds subroutine, which
  !     *                              also was cleaned up to remove
  !     *                              unused old code and to permit
  !     *                              calculations over whole vertical
  !     *                              domain (ie old mtop no longer used).
  !     *                            - chaboureau and bechthold statistical
  !     *                              cloud scheme and unravelling of
  !     *                              total water and moist static
  !     *                              energy into q,t,lwc,iwc is now
  !     *                              self-contained in a new statcld
  !     *                              subroutine which is called
  !     *                              consistently in new cond5, vrtdf14,
  !     *                              nlclmx3, ctpmix3. this requires
  !     *                              new pointers for some of these.
  !     *                            - calls new ozone interpolation
  !     *                              scheme, ozint3, which does the
  !     *                              interpolation in seconds instead
  !     *                              of timesteps, for less roundoff
  !     *                              error.
  !
  !     purpose
  !     -------
  !     1) adjust thermodynamic variables (t,es) by
  !        shallow/deep convection, large-scale condensation and
  !        vertical diffusion.
  !     2) accumulate tendencies (ttg,estg,utg,vtg) due to
  !        vertical diffusion and surface fluxes (t,es,u,v),
  !        shallow/deep convection (t,es,u,v),
  !        large-scale condensation/evaporation (t,es),
  !        solar and terrestrial radiation (t).
  !     3) solve ground energy balance and hydrology equations
  !        over land and pack ice (tg,thic,thlq,sno,sic).

  !     content
  !     -------
  !     a) latitude circle slices preparation.
  !     b) gravity-wave drag.
  !     c) shallow mixing.
  !     d) large-scale condensation.
  !     e) clouds.
  !     f) deep penetrative convection.
  !     g) radiation (solar and terrestial).
  !     h) class.
  !     i) vertical diffusion and surface fluxes.
  !     j) moisture conservation/correction on the grid.
  !     k) surface energy balance and other diagnostic flux calculations.
  !     l) add the physics contributions to model tendencies.
  ! .. . .. . .. . .. . .. . .. . .. . .. . .. . .. . .. . . .
  !
  use psizes_19
  use solvar, only : solv
  use sfcproc2_mod, only : sfcproc2
  use physics_checksums, only : physici_signature_type
  use phys_mpi_mod, only : phys_mpi_type
#if defined (mam)
      use mamrad_sizes
#endif
#if (defined(pla) && defined(pam))
      use duparm1, only : cuscpla
      use compar
      use sdemi
#endif
#if defined (radforce)
      use rad_force2, only: rf_scenario, curr_ghg, rf_adj, rf_inst, nghg
#endif
#if defined (use_cosp)
      use cosp_defs, only: iscosp, lev_cosp_max, temp_cosp_max
#endif
  use phys_parm_defs, only : pp_mam_damp_gw_time,        &
                             switch_use_tke,             &
                             pp_vtau_background,         &
                             pp_ext_sa_background,       &
                             pp_e_folding_strat_aerosol, &
                             switch_decay_strat_aerosol, &
                             switch_solar_refraction,    &
                             switch_zero_thermal_source, &
                             switch_gas_chem
  !
  implicit none
  real :: air_mwg
  real :: beta
  real :: co2_mwg
  real :: const
  real :: cpograv
  real :: csdf
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real :: dqodt
  real, intent(in) :: dtadv  !< Advective timestep for atmospheric model \f$[seconds]\f$
  real :: dtodt
  real :: duodt
  real :: duodtg
  real :: duodtn
  real :: duodts
  real :: dvodt
  real :: dvodtg
  real :: dvodtn
  real :: dvodts
  real :: dxodt

  real :: fac
  real :: facsf
  real :: fact1
  real :: fact2
  real :: fsgcfact
  real :: fsgfact
  real :: fssfact
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real :: gust1
  real :: gust2
  real :: gustfac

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
  integer :: ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3
  integer :: itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh
  integer :: ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o

  integer :: i
  integer :: iactive_rt
  integer :: ib
  integer :: icosp
  integer, intent(in) :: icsw
  integer :: ictemmod
  integer :: idamp
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: iexplvol  !< Switch for stratospheric aerosols (0 = don't use, 1 = use) \f$[unitless]\f$
  integer :: ifizcon
  integer :: ifizgwd
  integer, intent(in) :: igwd
  integer :: ii
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: ilaun
  integer :: ilbad
  integer :: imam
  integer, intent(in) :: incd
  integer :: iosic
  integer :: iowat
  integer :: iozchem
  integer :: ioztyp4
  integer :: ipam
  integer :: iptbad
  integer :: irad_flux_profs
  integer :: iradforce
  integer :: irlic
  integer :: irlwt
  integer :: isavls
  integer, intent(in) :: isbeg  !< Timestep interval for coupling to ocean/sea-ice and to save fields related to that coupling \f$[unitless]\f$
  integer, intent(in) :: isgg  !< Timestep interval to save general physics fields \f$[unitless]\f$
  integer, intent(in) :: ishf  !< Timestep interval to save high frequency output \f$[unitless]\f$
  integer, intent(in) :: ismon  !< Timestep interval to save monthly output \f$[unitless]\f$
  integer, intent(in) :: israd  !< Timestep interval to save radiative transfer output \f$[unitless]\f$
  integer :: istagg
  integer :: isvaod
  integer :: isvchem
  integer :: isvconv
  integer :: isvdust
  integer :: itilerad
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: itraflx
  integer :: itune
  integer :: iulak
  integer :: iunstagg
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer :: jk
  integer, intent(in) :: jlat
  integer :: jlatt
  integer :: jptbad
  integer :: k
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer :: kountt
  integer :: ksalb
  integer, intent(in) :: kstart  !< Timestep at start of model job \f$[unitless]\f$
  integer :: l
  integer, intent(in) :: lday  !< Julian calendar day of next first-day-of-month \f$[day]\f$
  integer :: len
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer :: lev1
  integer :: lptbad
  integer :: m
  integer, intent(in) :: mday  !< Julian calendar day of next mid-month \f$[day]\f$
  integer, intent(in) :: mdayt  !< Julian calendar day of next mid-month for forcing fields \f$[day]\f$
  integer, intent(in) :: moist
  integer :: msg
  integer :: mtop
  integer :: n
  integer, intent(in) :: nadim
  integer, intent(in) :: nazmth
  integer, intent(in) :: ncdim
  integer, intent(in) :: nhar
  integer, intent(in) :: ntracp  !< Variable description\f$[units]\f$
  real :: p
  real :: pbot1
  real :: pbot2
  real :: pcptmp
  real :: psuef1
  real :: psuef2
  real :: psuef3
  real :: psuef4
  real :: ptop1
  real :: ptop2
  real :: qmr
  real :: qmra
  real :: qreff
  real :: rcdt
  real :: rden
  real :: rhoair
  real :: rnum
  real :: rog
  real :: save3hr
  real :: savebeg
  real :: savegg
  real :: savehf
  real :: savemon
  real :: saverad
  real :: sicn_crt
  real :: sigdiff1
  real :: sigdiff2
  real :: sigdiff3
  real :: swmod
  real :: tauscal
  real :: tbad
  real :: ufac
  real :: x
  real :: xmmr
  real :: xsfxinj
  real :: zero
  !
  !
  !     * i/o arrays transformed from spectral domain.
  !
  real, intent(in),   dimension(ilg,ilev,ntrac)   :: xg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev,ntrac)   :: xtg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev,ntrac)   :: xorow !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: ug !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: utg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: vg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: vtg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: tg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: ttg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: wg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)         :: qg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: qtg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: qorow !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg)              :: pressg   !< Surface pressure \f$[Pa]\f$
  !
  !     * vertical levelling information.
  !
  real, intent(in),   dimension(ilg,lev)          :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)         :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)         :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)         :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)         :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)         :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  !
  !     * other i/o arrays/variables passed through call.
  !
  real, intent(in),   dimension(ilg)              :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),   dimension(ilg)              :: arearow !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg)              :: dlonrow !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)              :: ilsl !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)              :: jl !<
  integer, intent(in), dimension(ntracp)          :: iaind   !< Tracer indices for PAM aerosol scheme \f$[unitless]\f$
  real, intent(in),   dimension(ntrac)            :: tmin   !< Lower bounds for each tracer in atmospheric model \f$[Kg/Kg]\f$
  !
  !     * general internal work space.
  !
  real, dimension(ilg,ilevp1)         :: xrso4_r !<
  real, dimension(ilg,ilevp1)         :: xrssa_r !<
  real, dimension(ilg,ilevp1)         :: xrssc_r !<
  real, dimension(ilg,ilevp1)         :: xrdua_r !<
  real, dimension(ilg,ilevp1)         :: xrduc_r !<
  real, dimension(ilg,ilevp1)         :: xrbco_r !<
  real, dimension(ilg,ilevp1)         :: xrbcy_r !<
  real, dimension(ilg,ilevp1)         :: xroco_r !<
  real, dimension(ilg,ilevp1)         :: xrocy_r !<
  real,   dimension(ilg,ilev+1,ntrac) :: xrow !<
  real,   dimension(ilg,ilev,ntrac)   :: rkx !<
  real,   dimension(ilg,ilev+1)       :: throw !<
  real,   dimension(ilg,ilev+1)       :: tfrow !<
  real,   dimension(ilg,ilev+1)       :: qrow !<
  real,   dimension(ilg,ilev+1)       :: ozphs !<
  real,   dimension(ilg,ilev+1)       :: hrow !<
  real,   dimension(ilg,ilev+1)       :: dummy1 !<
  real,   dimension(ilg,ilev+1)       :: zfs !<
  real,   dimension(ilg,ilev+1)       :: throwx !<
  real,   dimension(ilg,ilev)         :: utendgw !<
  real,   dimension(ilg,ilev)         :: vtendgw !<
  real,   dimension(ilg,ilev)         :: utendcv !<
  real,   dimension(ilg,ilev)         :: vtendcv !<
  real,   dimension(ilg,ilev)         :: utenddw !<
  real,   dimension(ilg,ilev)         :: vtenddw !<
  real,   dimension(ilg,ilev)         :: utendlb !<
  real,   dimension(ilg,ilev)         :: vtendlb !<
  real,   dimension(ilg,ilev)         :: zfevap !<
  real,   dimension(ilg,ilev)         :: zclf !<
  real,   dimension(ilg,ilev)         :: zmratep !<
  real,   dimension(ilg,ilev)         :: zfsnow !<
  real,   dimension(ilg,ilev)         :: zmlwc !<
  real,   dimension(ilg,ilev)         :: zcdn !<
  real,   dimension(ilg,ilev)         :: dqldt !<
  real,   dimension(ilg,ilev)         :: ccld !<
  real,   dimension(ilg,ilev)         :: zxql !<
  real,   dimension(ilg,ilev)         :: shtxkj !<
  real,   dimension(ilg,ilev)         :: eta !<
  real,   dimension(ilg,ilev)         :: wsub !<
  real,   dimension(ilg,ilev)         :: shxkj !<
  real,   dimension(ilg,ilev)         :: tsg !<
  real,   dimension(ilg,ilev)         :: tsgb !<
  real,   dimension(ilg,ilev)         :: urow !<
  real,   dimension(ilg,ilev)         :: vrow !<
  real,   dimension(ilg,ilev)         :: unotnd !<
  real,   dimension(ilg,ilev)         :: vnotnd !<
  real,   dimension(ilg,ilev)         :: rmsgw !<
  real,   dimension(ilg,ilev)         :: diffgw !<
  real,   dimension(ilg,ilev)         :: heatgw !<
  real,   dimension(ilg,ilev)         :: qlwc !<
  real,   dimension(ilg,ilev)         :: qiwc !<
  real,   dimension(ilg,ilev)         :: qc !<
  real,   dimension(ilg,ilev)         :: rhc !<
  real,   dimension(ilg,ilev)         :: qcwvar !<
  real,   dimension(ilg,ilev)         :: anu !<
  real,   dimension(ilg,ilev)         :: cldcdd !<
  real,   dimension(ilg,ilev)         :: dz !<
  real,   dimension(ilg,ilev)         :: ozchm !<
  real,   dimension(ilg,ilev)         :: wcdw !<
  real,   dimension(ilg,ilev)         :: wcdi !<
  real,   dimension(ilg,ilev)         :: radeqvw !<
  real,   dimension(ilg,ilev)         :: radeqvi !<
  real,   dimension(ilg,ilev)         :: clrfr !<
  real,   dimension(ilg,ilev)         :: clrfs !<
  real,   dimension(ilg,ilev)         :: zfrain !<
  real,   dimension(ilg,ilev)         :: zfsubl !<
  real,   dimension(ilg,ilev)         :: pf !<
  real,   dimension(ilg,ilev)         :: zf !<
  real,   dimension(ilg,ilev)         :: rmixrol !<
  real,   dimension(ilg,ilev)         :: smixrol !<
  real,   dimension(ilg,ilev)         :: rrefrol !<
  real,   dimension(ilg,ilev)         :: srefrol !<
  real,   dimension(ilg,ilev)         :: hrslte !<
  real,   dimension(ilg,ilev)         :: hrllte !<
  real,   dimension(ilg,ilev)         :: ohphs,h2o2phs,o3phs,no3phs, &
                                         hno3phs,nh3phs,nh4phs
  !
  !     * internal work arrays to determine reference level information
  !     * to be passed to class.
  !
  real, dimension(ilg) :: zref !<
  real, dimension(ilg) :: zrfmrow !<
  real, dimension(ilg) :: zrfhrow !<
  real, dimension(ilg,ilev) :: tref !<
  real, dimension(ilg,ilev) :: qref !<
  real, dimension(ilg,ilev) :: uref !<
  real, dimension(ilg,ilev) :: vref !<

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
real :: sa_decay_rate ! exponential decay rate for stratospheric aerosols

! weights to related the stratospheric aerosol extinction at 550 nm
! to that at each band in the radiation.  this is used for the "decay"
! option controlled by the switch "switch_decay_strat_aerosol".

real, parameter :: sw_sa_weight(nbs) = (/1.0704744, 0.6936452, 0.2615633, 0.0870727/)
real, parameter :: lw_sa_weight(nbl) = (/0.0573556, 0.0552949, 0.0532003, 0.1229232,&
                                         0.0880285, 0.0417163, 0.0282683, 0.0169088,&
                                         0.00001/)

  !
  !     * the following used to be "ROW" arrays, but now are physics work
  !     * arrays representing area accumulation over all the tiles of
  !     * the corresponding "ROT" array replacements for the new
  !     * version of class. they are used else where in the physics.
  !
  real,   dimension(ilg,ican+1)       :: fcanrow !<
  real,   dimension(ilg,ican+1)       :: lnz0row !<
  real,   dimension(ilg,ignd)         :: sandrow !<
  real,   dimension(ilg,ignd)         :: clayrow !<
  real,   dimension(ilg,ignd)         :: orgmrow !<
  !
  real,   dimension(ilg,ilev)         :: ogpp !<
  real,   dimension(ilg,ilev)         :: qtn !<
  real,   dimension(ilg,ilev)         :: hmn !<
  real,   dimension(ilg,ilev)         :: dsuem2 !<
#if (defined(pla) && defined(pam))
  integer :: igs6
  integer :: igsp
  integer :: ia01
  integer :: ia02
  integer :: ia03
  integer :: ia04
  integer :: ia05
  integer :: ia06
  integer :: ia07
  integer :: ia08
  integer :: ia09
  integer :: ia10
  integer :: ia11
  integer :: ia12
  integer :: ia13
  integer :: ia14
  integer :: ia15
  integer :: ia16
  integer :: ia17
  integer :: ia18
  integer :: ia19
  integer :: ia20
  integer :: ia21
  integer :: ia22
  integer :: ia23
  integer :: ia24
  integer :: ia25
  integer :: ia26
  integer :: ia27
  integer :: ia28
  integer :: ia29
  integer :: ia30
  integer :: ia31
  integer :: ia32
  integer :: ia33
  integer :: ia34
  integer :: ia35
  integer :: ia36
  integer :: ia37
  integer :: ia38
  integer :: ia39
  integer :: ia40
  integer :: ia41
  integer :: ia42
  integer :: ia43
  integer :: ia44
  integer :: ia45
  integer :: ia46
  integer :: ia47
  integer :: ia48
  integer :: ia49
  integer :: ia50
  integer :: leva
real,   dimension(ilg)              :: atau
real,   dimension(ilg,ilev)         :: sgpp !<
real,   dimension(ilg,ilev)         :: docem1 !<
real,   dimension(ilg,ilev)         :: docem2 !<
real,   dimension(ilg,ilev)         :: docem3 !<
real,   dimension(ilg,ilev)         :: docem4 !<
real,   dimension(ilg,ilev)         :: dbcem1 !<
real,   dimension(ilg,ilev)         :: dbcem2 !<
real,   dimension(ilg,ilev)         :: dbcem3 !<
real,   dimension(ilg,ilev)         :: dbcem4 !<
real,   dimension(ilg,ilev)         :: dsuem1 !<
real,   dimension(ilg,ilev)         :: dsuem3 !<
real,   dimension(ilg,ilev)         :: dsuem4 !<
real,   dimension(ilg)              :: zfsh !<
real,   dimension(ilg)              :: voabrd1 !<
real,   dimension(ilg)              :: vbcbrd1 !<
real,   dimension(ilg)              :: vasbrd1 !<
real,   dimension(ilg)              :: vmdbrd1 !<
real,   dimension(ilg)              :: vssbrd1 !<
real,   dimension(ilg)              :: voabrd2 !<
real,   dimension(ilg)              :: vbcbrd2 !<
real,   dimension(ilg)              :: vasbrd2 !<
real,   dimension(ilg)              :: vmdbrd2 !<
real,   dimension(ilg)              :: vssbrd2 !<
#endif
#if defined (pla)
integer, parameter :: idimr=17 !<
#else
integer, parameter :: idimr=9 !<
#endif
  real,   dimension(ilg,ilev,idimr)   :: aerin !<
  real,   dimension(ilg,ilev)         :: ph !<
  real,   dimension(ilg,ilev)         :: zh !<
  real,   dimension(ilg,ilev)         :: dp !<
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
  real,   dimension(ilg)              :: efrow !<
  real,   dimension(ilg)              :: qgrow !<
  real,   dimension(ilg)              :: tsrow !<
  real,   dimension(ilg)              :: oztop !<
  real,   dimension(ilg)              :: bsfrac !<
  real,   dimension(ilg)              :: gtrowl !<
  real,   dimension(ilg)              :: snorowl !<
  real,   dimension(ilg)              :: fnrol !<
  real,   dimension(ilg)              :: prerow !<
  real,   dimension(ilg)              :: gtrowbs !<
  real,   dimension(ilg)              :: ustarbs !<
  real,   dimension(ilg)              :: cdml !<
  real,   dimension(ilg)              :: cdmnl !<
  real,   dimension(ilg)              :: cszrow !<
  real,   dimension(ilg)              :: sfctrow !<
  real,   dimension(ilg)              :: sfcqrow !<
  real,   dimension(ilg)              :: sfchrow !<
  real,   dimension(ilg)              :: sfcurow !<
  real,   dimension(ilg)              :: sfcvrow !<
  real,   dimension(ilg)              :: zspd !<
  real,   dimension(ilg)              :: zspdso !<
  real,   dimension(ilg)              :: zspdsbs !<
  real,   dimension(ilg)              :: zdep !<
  real,   dimension(ilg)              :: zsoi !<
  real,   dimension(ilg)              :: zfor !<
  real,   dimension(ilg)              :: zsnm !<
  real,   dimension(ilg)              :: smfrac !<
  real,   dimension(ilg)              :: pblhrol !<
  real,   dimension(ilg)              :: cdh !<
  real,   dimension(ilg)              :: cdm !<
  real,   dimension(ilg)              :: qsrow !<
  real,   dimension(ilg)              :: pwatrol !<
  real,   dimension(ilg)              :: hfsrol !<
  real,   dimension(ilg)              :: hflrol !<
  real,   dimension(ilg)              :: qfsrol !<
  real,   dimension(ilg)              :: wstrol !<
  real,   dimension(ilg)              :: gustrol !<
  real,   dimension(ilg)              :: chtop !<
  real,   dimension(ilg)              :: pmsl !<
  real,   dimension(ilg)              :: dummy2 !<
  real,   dimension(ilg)              :: rainls !<
  real,   dimension(ilg)              :: raindc !<
  real,   dimension(ilg)              :: rainsc !<
  real,   dimension(ilg)              :: rain !<
  real,   dimension(ilg)              :: snow !<
  real,   dimension(ilg)              :: depbrol !<
  real,   dimension(ilg)              :: znrol !<
  real,   dimension(ilg)              :: smlt !<
  real,   dimension(ilg)              :: ticn !<
  real,   dimension(ilg)              :: gtrowi !<
  real,   dimension(ilg)              :: fc !<
  real,   dimension(ilg)              :: fg !<
  real,   dimension(ilg)              :: fcs !<
  real,   dimension(ilg)              :: fgs !<
  real,   dimension(ilg)              :: fwatrow !<
  real,   dimension(ilg,im)           :: cdmrot !<
  real,   dimension(ilg,im)           :: qgrot !<
  real,   dimension(ilg,im)           :: hfsrot !<
  real,   dimension(ilg,im)           :: qfsrot !<
  !
  !     * common blocks to hold index of water/ice tiles.
  !
  common /istind  / iulak, irlwt, irlic, iowat, iosic
  type(physici_signature_type) :: physici_entry_checkpoint
  type(physici_signature_type) :: physici_exit_checkpoint
  class(phys_mpi_type), intent(inout) :: pm
!
! * Monin-Obukov stability theory parameters.
! * These are used in routines vrtdftke.f and drcoef.f.

  real :: rmos1
  real :: rmos2
  common /rmos/ rmos1, rmos2
  data rmos1/ 16.0/
  data rmos2/ 16.0/
!
  real, dimension(ilg,ilev,3) :: hrsh2orow !<
  real, dimension(ilg,ilev,9) :: hrso3row !<
  real, dimension(ilg,ilev,9) :: hrlh2orow !<
  real, dimension(ilg,ilev,2) :: hrso2row !<
  real, dimension(ilg,ilev,2) :: hrlco2row !<
  real, dimension(ilg,ilev)   :: hrsco2row !<
  real, dimension(ilg,ilev)   :: hrsch4row !<
  real, dimension(ilg,ilev)   :: hrlo3row !<
  real, dimension(ilg,ilev)   :: hrlch4row !<
  real, dimension(ilg,ilev)   :: hrln2orow !<
#if defined (radforce)
real, dimension(ilg,ilev,3) :: hrsh2orow_r !<
real, dimension(ilg,ilev,9) :: hrso3row_r !<
real, dimension(ilg,ilev,9) :: hrlh2orow_r !<
real, dimension(ilg,ilev,2) :: hrso2row_r !<
real, dimension(ilg,ilev,2) :: hrlco2row_r !<
real, dimension(ilg,ilev)   :: hrsco2row_r !<
real, dimension(ilg,ilev)   :: hrsch4row_r !<
real, dimension(ilg,ilev)   :: hrlo3row_r !<
real, dimension(ilg,ilev)   :: hrlch4row_r !<
real, dimension(ilg,ilev)   :: hrln2orow_r !<
real, dimension(ilg,ilev)   :: tbndrol_r !<
real, dimension(ilg,ilev)   :: ea55rol_r !<
#endif
#if defined (emists)
#ifndef pla
real, dimension(ilg,ntrac) :: x2demisa !<
real, dimension(ilg,ntrac) :: x2demiss !<
real, dimension(ilg,ntrac) :: x2demisk !<
real, dimension(ilg,ntrac) :: x2demisf !<
#endif
#endif
  !
  real,   dimension(ilg,ilev)         :: txrow !<
  real,   dimension(ilg,ilev)         :: tprow !<
  real,   dimension(ilg,ilev)         :: tcrow !<
  real,   dimension(ilg,ilev)         :: qxrow !<
  real,   dimension(ilg,ilev)         :: qprow !<
  real,   dimension(ilg,ilev)         :: qcrow !<

  real,   dimension(ilg,ilev)         :: usrow !<
  real,   dimension(ilg,ilev)         :: ugrow !<
  real,   dimension(ilg,ilev)         :: ufrow !<
  real,   dimension(ilg,ilev)         :: vsrow !<
  real,   dimension(ilg,ilev)         :: vgrow !<
  real,   dimension(ilg,ilev)         :: vfrow !<
  real,   dimension(ilg,ilev,ntrac)   :: xcrow !<
  real,   dimension(ilg,ilev,ntrac)   :: xprow !<
#if defined (uprhsc)
real,   dimension(ilg,ilev)         :: uxrow !<
real,   dimension(ilg,ilev)         :: ucrow !<
#endif
#if defined (vprhsc)
real,   dimension(ilg,ilev)         :: vxrow !<
real,   dimension(ilg,ilev)         :: vcrow !<
#endif
#if defined (xprhsc)
real,   dimension(ilg,ilev,ntrac)   :: xxrow !<
#endif
!
!     * internal workspace for optional cloud microphysics output:
!       (xtrals CPP definition)
!
real,   dimension(ilg,ilev)         :: aggrol !<
real,   dimension(ilg,ilev)         :: autrol !<
real,   dimension(ilg,ilev)         :: cndrol !<
real,   dimension(ilg,ilev)         :: deprol !<
real,   dimension(ilg,ilev)         :: evprol !<
real,   dimension(ilg,ilev)         :: frhrol !<
real,   dimension(ilg,ilev)         :: frkrol !<
real,   dimension(ilg,ilev)         :: frsrol !<
real,   dimension(ilg,ilev)         :: mltirol !<
real,   dimension(ilg,ilev)         :: mltsrol !<
real,   dimension(ilg,ilev)         :: raclrol !<
real,   dimension(ilg,ilev)         :: rainrol !<
real,   dimension(ilg,ilev)         :: sacirol !<
real,   dimension(ilg,ilev)         :: saclrol !<
real,   dimension(ilg,ilev)         :: snowrol !<
real,   dimension(ilg,ilev)         :: subrol !<
real,   dimension(ilg,ilev)         :: sedirol !<
#if defined (xtrals)
  real :: viterm
#endif
  real,   dimension(ilg,ilev,nxloc) :: clw_sub !<
  real,   dimension(ilg,ilev,nxloc) :: cic_sub !<
  real,   dimension(ilg,ilev,nxloc) :: rel_sub !<
  real,   dimension(ilg,ilev,nxloc) :: rei_sub !<
  integer, dimension(ilg)           :: ncldy !<
  real, dimension(ilg,max_sam) :: colnum_sw !<
  real, dimension(ilg,max_sam) :: colnum_lw !<
#if (defined(use_mcica) || defined(use_cosp))
real,   dimension(ilg,ilev)       :: sigma_qcw !<
real,   dimension(ilg,ilev)       :: rlc_cf !<
real,   dimension(ilg,ilev)       :: rlc_cw !<
real(8),   dimension(ilg)         :: randumb !<
#endif
#if defined (radforce)
!
!     * temporary space for fields passed out of the additional
!     * radiative forcing radiation calls.
!
real, dimension(ilg)     :: fsdrol_r !<
real, dimension(ilg)     :: fsfrol_r !<
real, dimension(ilg)     :: fsvrol_r !<
real, dimension(ilg)     :: fsirol_r !<
real, dimension(ilg)     :: parrol_r !<
real, dimension(ilg)     :: csdrol_r !<
real, dimension(ilg)     :: csfrol_r !<
real, dimension(ilg)     :: fsamrol_r !<
real, dimension(ilg)     :: flamrol_r !<

real, dimension(ilg,ilev+1) :: throw_r !<
real, dimension(ilg,ilev+1) :: tfrow_r !<
real, dimension(ilg,ilev+1) :: wrk_r !<
real, dimension(ilg,nbs) :: fsdbrol_r !<
real, dimension(ilg,nbs) :: fsfbrol_r !<
real, dimension(ilg,nbs) :: csdbrol_r !<
real, dimension(ilg,nbs) :: csfbrol_r !<
real, dimension(ilg,nbs) :: fssbrol_r !<
real, dimension(ilg,nbs) :: fsscbrol_r !<
real, dimension(ilg,nbs) :: wrkarol_r !<
real, dimension(ilg,nbs) :: wrkbrol_r !<
real, dimension(ilg,im) :: fsdrot_r !<
real, dimension(ilg,im) :: fsfrot_r !<
real, dimension(ilg,im) :: fsvrot_r !<
real, dimension(ilg,im) :: fsirot_r !<
real, dimension(ilg,im) :: fdlrot_r !<
real, dimension(ilg,im) :: fdlcrot_r !<
real, dimension(ilg,im) :: parrot_r !<
real, dimension(ilg,im) :: csdrot_r !<
real, dimension(ilg,im) :: csfrot_r !<
real, dimension(ilg,im,nbs) :: fsdbrot_r !<
real, dimension(ilg,im,nbs) :: fsfbrot_r !<
real, dimension(ilg,im,nbs) :: csdbrot_r !<
real, dimension(ilg,im,nbs) :: csfbrot_r !<
real, dimension(ilg,im,nbs) :: fssbrot_r !<
real, dimension(ilg,im,nbs) :: fsscbrot_r !<
#endif
  !
  !     * temporary space for ghg row variables used in the radiation
  !     * these arrays will contain mass mixing ratio.
  !
  real, dimension(ilg,ilev) :: co2rox !<
  real, dimension(ilg,ilev) :: ch4rox !<
  real, dimension(ilg,ilev) :: n2orox !<
  real, dimension(ilg,ilev) :: f11rox !<
  real, dimension(ilg,ilev) :: f12rox !<
  real, dimension(ilg,ilev) :: f113rox !<
  real, dimension(ilg,ilev) :: f114rox !<
  !
  !     * these arrays will contain concentration.
  !     * the first one is for chemistry in convection, in ppv.
  !     * the others are lowest-level values for ctem, in ppmv.
  !
  real, dimension(ilg,ilev) :: co2chm !<
  !
  real, dimension(ilg) :: co2row !<
  real, dimension(ilg) :: ch4row !<
  real, dimension(ilg) :: n2orow !<
  real, dimension(ilg) :: f11row !<
  real, dimension(ilg) :: f12row !<
  real, dimension(ilg) :: f113row !<
  real, dimension(ilg) :: f114row !<
  !
  !     * common block for absorber mixing ratios
  !     * this is used to fill the ghg rox variables prior to the call
  !     * to raddriv_
  !
  real :: rmco2 !<
  real :: rmch4 !<
  real :: rmn2o !<
  real :: rmo2 !<
  real :: rmf11 !<
  real :: rmf12 !<
  real :: rmf113 !<
  real :: rmf114 !<
  common /trace / rmco2, rmch4, rmn2o, rmo2, rmf11, rmf12, rmf113, &
                 rmf114
  !$omp threadprivate (/trace/)
#if defined (use_cosp)
integer :: llidar !<
integer :: lradar !<
integer :: llidartemp !<
      common /lvcosp/ llidar(lev_cosp_max), lradar(lev_cosp_max), &
                 llidartemp(temp_cosp_max)
#endif
#if defined(use_cosp)
integer, dimension(ilg) :: iceres !<

integer :: iswath !<
integer :: nsubcol
real    :: savecosp
#endif
#if defined (mam)
real :: eplaunch
#endif
  !----------------------------------------------------------------------
  !     * physical constants (set in spwcon10).
  !
  real            :: aa !<
  real            :: bb !<
  real            :: eps1 !<
  real            :: eps2 !<
  real            :: ww !<
  real            :: tw !<
  real            :: a !<
  real            :: asq !<
  real            :: grav !<
  real            :: rgas !<
  real            :: rgocp !<
  real            :: rgoasq !<
  real            :: cpres !<
  real            :: rgasv !<
  real            :: cpresv !<
  real            :: pi !<
  real            :: rvord !<
  real            :: tfrez !<
  real            :: hs !<
  real            :: hv !<
  real            :: daylnt !<
  real            :: csno !<
  real            :: cpack !<
  real            :: gtfsw !<
  real            :: rkhi !<
  real            :: sbc !<
  real            :: snomax !<
  real            :: coni !<
  real            :: deni !<
  real            :: sicmin !<
  real            :: dfsic !<
  real            :: conf !<
  common / eps  / aa,     bb,    eps1,  eps2
  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                 rgoasq, cpres, rgasv, cpresv
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt
  common /param3/ csno,   cpack, gtfsw, rkhi, sbc,  snomax
  common /param5/ coni,   deni,  sicmin,dfsic,conf
  !
  !     * common block to hold index of tracers.
  !
#if (defined(pla) && defined(pam))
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

#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
!     * common block to hold interpolated lowlevel co2 mmr
!     * value under this option, passed from model driver.
!
      real :: offset_co2_mmr_lowlev
      real :: offset_co2_mmr_lowlevp
      common /lowlco2/ offset_co2_mmr_lowlev, &
                  offset_co2_mmr_lowlevp
#endif
#endif

  integer, intent(in), dimension(ntrac) :: itradv !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrphs !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvs !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvf !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrwet !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrcch   !< Switches to indicate application of convective chemistry to tracer \f$[unitless]\f$
  integer, intent(in), dimension(ntrac) :: itrdry !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrsrf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ntrac) :: contrac !< Variable description\f$[units]\f$
  real, intent(in), dimension(ntrac) :: mw !< Variable description\f$[units]\f$
  !
  real, dimension(ilg,ilev,ntrac) :: xemis !<
  !
  !     * COMMON BLOCK TO HOLD INFORMATION OF EARTH'S ECCENTRIC ORBIT.
  !     * (shared with sdet4 and raddriv4).
  !
  real           :: rrsq !<
  real           :: cosd !<
  real           :: sind !<
  common /eccent/rrsq,cosd,sind
  !
  !     * common block for radiation constants.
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
  common /tracea / rmso4,rmssa,rmssc,rmdua,rmduc, &
                  rmbco,rmbcy,rmoco,rmocy
  !$omp threadprivate (/tracea/)
  !
  real :: rmai !<
  real :: rmso4i !<
  real :: rmoci !<
  real :: rmbci !<
  real :: rmoc !<
  real :: rmbc !<
  real :: rmdu !<
  real :: rmss !<
  common /pamscl/ rmai, rmso4i, rmoci, rmbci, rmoc, rmbc, rmdu, rmss
  !$omp threadprivate (/pamscl/)
  real            :: solar_c !<
  real            :: co2_ppm !<
  real            :: ch4_ppm !<
  real            :: n2o_ppm !<
  real            :: f11_ppm !<
  real            :: f12_ppm !<
  real            :: f113_ppm !<
  real            :: f114_ppm !<
  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
  !
  !     * threadprivate copy of radcon inside the parallel region for
  !     * radiative forcing calculations.
  !
  real :: solar_c_t !<
  real :: co2_ppm_t !<
  real :: ch4_ppm_t !<
  real :: n2o_ppm_t !<
  real :: f11_ppm_t !<
  real :: f12_ppm_t !<
  real :: f113_ppm_t !<
  real :: f114_ppm_t !<
  common /radcon_t/ solar_c_t, co2_ppm_t, ch4_ppm_t, n2o_ppm_t, &
                   f11_ppm_t, f12_ppm_t, f113_ppm_t, f114_ppm_t
  !$omp threadprivate (/radcon_t/)
  !
  !     * shared with init_surface_albedo, ksalb flags the type of
  !     * surface albedo calculation to be employed
  !
  common /salbcom/ ksalb
  !
  logical, intent(in) :: lcsw   !< Switch to do solar radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw   !< Switch to do thermal radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: envelop !< Variable description\f$[units]\f$
  logical, intent(in) :: lscosp   !< Switch to use COSP (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical :: lstag !< Variable description\f$[units]\f$
  logical, intent(in) :: gspong !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwds !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdh !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdm !< Variable description\f$[units]\f$
  logical, intent(in) :: lmam   !< Switch to use MAM (.true. = use, .false. = don't use) \f$[unitless]\f$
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
  common /non_oro/ilaun
  !
  real, parameter :: cldwatmin = 0. !<
  !
  !     * there must be no cloud within first "LEV1" layers for radiation
  !     * to work properly. this is defined in the "TOPLW" subroutine
  !     * called at the beginning of the model.
  !
  common /itoplw/ lev1
  !
  !     * debug "HOOKS" (set to kount and jlat, respectively).
  !
  common /ideb/ kountt,jlatt
  !$omp threadprivate (/ideb/)
  !
  !     * fraction of incident solar radiation in visible and near-ir
  !     * spectral intervals (consistent with those used in new radiation)
  !
  real, dimension(nbs) :: sun !<
  data sun /0.46288996, 0.32269499, 0.18182821, 0.032586781/
  !
  !     * molecular weight of dry air for conversion between vmr and mmr.
  !
  data air_mwg /28.970/
  !
  data zero /0./
  !
  !     * switch to control whether mozart (iozchem=0) or randel (iozchem=1)
  !     * chemistry ozone is being used for the chemistry. until the randel
  !     * dataset is fully examined, we are sticking with the mozart ozone
  !     * for this model version.
  !
  data iozchem /0/
  !
  !     * tracer correction computed as difference between tracer burdens
  !     * and cumulative surface flux.
  !
  real*8 :: xsfxt(ntrac) !<
  real*8 :: xsfxtc(ntrac) !<
  real*8 :: xtvit(ntrac) !<
  real*8 :: xtvit0(ntrac) !<
  real*8 :: xsfxcorr(ntrac) !<
  common /xsfxcorr/ xsfxt,xsfxtc,xtvit0,xtvit,xsfxcorr
  !=====================================================================
  !     * set debug "HOOKS".
  !
  call physici_entry_checkpoint%capture( &
    xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg, wg, qg, qtg, qorow, &
    pressg, shtj, sgj, shj, sgbj, dsgj, dshj, radj, arearow, &
    dlonrow, tmin, il1, il2 )
  kountt=kount
  jlatt=jlat
  !
  !     * abort after initial timestep if any of incoming {sicn,sic,sno}
  !     * are negative.
  !
  if (kount>0) then
    do i=il1,il2
      if (pm%sicnrow(i)<0. .or. pm%snorow(i)<0. .or. &
          pm%sicrow(i)<0.) then
        print *, '0I,SICN,SNO,SIC = ',i,pm%sicnrow(i),pm%snorow(i),pm%sicrow(i)
        call xit('PHYSICI',-1)
      end if
    end do
  end if
  !
  !     * assign threadprivate common block radcon_t with incomming
  !     * values from the radcon common block
  !
  solar_c_t=solar_c
  co2_ppm_t=co2_ppm
  ch4_ppm_t=ch4_ppm
  n2o_ppm_t=n2o_ppm
  f11_ppm_t=f11_ppm
  f12_ppm_t=f12_ppm
  f113_ppm_t=f113_ppm
  f114_ppm_t=f114_ppm
  !
  !     * convert ghg concentrations to mixing ratios.
  !
  call set_mmr(co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                   f113_ppm, f114_ppm)
  !=============================================================
  !     * define logical :: control variable defining whether run
  !     * is staggered or unstaggered.
  !
  iunstagg=0
  istagg=0
  ilbad=0
  l=ilev
  len=il2-il1+1
  do il=il1,il2
    sigdiff1=shj(il,l)  -sgj(il,l)
    sigdiff2=shj(il,l-1)-sgj(il,l)
    sigdiff3=shj(il,l-1)-sgj(il,l-1)
    if (abs(sigdiff1)<1.0e-6.and. abs(sigdiff3)<1.0e-6) then
      iunstagg=iunstagg+1
    else if (sigdiff1>1.0e-6.and. sigdiff2<-1.0e-6) then
      istagg=istagg+1
    else
      ilbad=il
    end if
  end do
  !
  if (iunstagg==len) then
    lstag=.false.
    !       print *, '0lstag = ',lstag
  else if (istagg==len) then
    lstag=.true.
    !       print *, '0lstag = ',lstag
  else
    !
    !       * something is wrong. abort with information printout.
    !
    write(6,*) &
   '0IL1,IL2,IUNSTAGG,ISTAGG,IL,SGJ,SHJ,SHJL,PRESSG,FLNDROW = ', &
              il1,il2,iunstagg,istagg,ilbad,sgj(ilbad,ilev), &
              shj(ilbad,ilev),shj(ilbad,ilev-1), &
              pressg(ilbad),pm%flndrow(ilbad)
    call flush(6)
    call xit('PHYSICI',-2)
  end if
  !
  ! save instantaneous surface pressure for output

  do il=il1,il2
    pm%psrol(il)     = pressg(il)
  end do ! il
!
! Initilize to zero "right-hand side" terms that are sampled instantaneously.
! It is possible that they will not be computed unless the correct cpp keys
! are used which will cause problems for accumulation of these variables.
  do l = 1, ilev
    do il=il1,il2
      txrow(il,l) = 0.0
      tprow(il,l) = 0.0
      tcrow(il,l) = 0.0
      qxrow(il,l) = 0.0
      qprow(il,l) = 0.0
      qcrow(il,l) = 0.0
    end do ! il
  end do ! l


  !=======================================================================
#if defined (mam)
!
!     * set integer :: switch to be passed to correlated-k in
!     * conjunction with cpp switch.
!
!     * set flag to put strong overhead absorber on in first two weeks
!     * of mam run with initsp=on.
!
      if(kount*delt < pp_mam_damp_gw_time) then
         idamp=1
      else
         idamp=0
      end if
      imam=1
#else
      idamp=0
      imam=0
#endif
  !==================================================================
  !     * calculate fraction of water as residual.
  !
  do il=il1,il2
    fwatrow(il)=1.-pm%flndrow(il)-pm%flkrrow(il)-pm%flkurow(il)
    fwatrow(il)=min(1.,max(0.,fwatrow(il)))
    !
    !       * account for round-off
    !
    if (fwatrow(il)<    1.0e-6) fwatrow(il)=0.
    if (fwatrow(il)>1.0-1.0e-6) fwatrow(il)=1.
  end do
  !=======================================================================
  !     * average over mosaic to get work arrays needed for physics.
  !
  sandrow=0.
  clayrow=0.
  orgmrow=0.
  !
  do l=1,ignd
    do i=il1,il2
      do m=1,ntld
        sandrow(i,l)=sandrow(i,l)+pm%sandrot(i,m,l)*pm%farerot(i,m)
        clayrow(i,l)=clayrow(i,l)+pm%clayrot(i,m,l)*pm%farerot(i,m)
        orgmrow(i,l)=orgmrow(i,l)+pm%orgmrot(i,m,l)*pm%farerot(i,m)
      end do
    end do
  end do
  !=======================================================================
  !     * interpolate ozone to current timestep.
  !
#if defined (transient_ozone_concentrations)
      call intranoz(pm%ozrow,pm%ozrol,ilg,il1,il2,levoz,delt,gmt,iday,mdayt)
      call intranoz(pm%o3crow,pm%o3crol,ilg,il1,il2,levozc, &
               delt,gmt,iday,mdayt)
#endif
  !=======================================================================
#if defined (explvol)
!
!     * interpolate tropopause pressure to current time step
!
      call intfld(pm%troprow,pm%troprol,il1,il2,ilg,delt,gmt,iday,mdayt)

      if (ivtau == 1) then
        if (switch_decay_strat_aerosol) then
          sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
          ! Exponential decay of initial optical depth to a user specified background
          do il=il1, il2
            if (pm%vtaurow(il) > 0.0) then
             pm%vtaurow(il) = max(sa_decay_rate*pm%vtaurow(il), &
                              pp_vtau_background)
             pm%vtaurol(il) = pp_vtau_background
           endif
          end do ! il
        else
!
!     * interpolate sato volcanic optical depth to current time step
!
         call intfld(pm%vtaurow,pm%vtaurol,il1,il2,ilg,delt,gmt,iday,mdayt)
        endif

     else if (ivtau == 2) then

        if (switch_decay_strat_aerosol) then
          ! Exponential decay of initial extinction to a user specified background.
          ! This will be done uniformly for each level, grid-point and band for the
          ! extinction only.  The single-scattering albedo and asymmetry parameter
          ! will be kept constant.
          sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
          do ib = 1, nbs
            do l = 1, levsa
              do il = il1, il2
                if (pm%sw_ext_sa_row(il,l,ib) > 0.0) then
                 pm%sw_ext_sa_row(il,l,ib) = &
                max(sa_decay_rate*pm%sw_ext_sa_row(il,l,ib), &
                    pp_ext_sa_background*sw_sa_weight(ib))
                 pm%sw_ext_sa_rol(il,l,ib) = pp_ext_sa_background &
                                        * sw_sa_weight(ib)
                end if ! pm%sw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          do ib = 1, nbl
            do l = 1, levsa
              do il = il1, il2
                if (pm%lw_ext_sa_row(il,l,ib) > 0.0) then
                 pm%lw_ext_sa_row(il,l,ib) = max(sa_decay_rate*pm%lw_ext_sa_row(il,l,ib), &
                                          pp_ext_sa_background * lw_sa_weight(ib))
                 pm%lw_ext_sa_rol(il,l,ib) = pp_ext_sa_background * lw_sa_weight(ib)
                end if ! pm%lw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          ! Scale the extinction at 11 microns using value for band 6
          ib = 6

          do l = 1, levsa
            do il = il1, il2
              pm%w055_ext_sa_row(il,l) = &
               max(sa_decay_rate*pm%w055_ext_sa_row(il,l), &
                   pp_ext_sa_background)

              pm%w110_ext_sa_row(il,l) = &
               max(sa_decay_rate*pm%w110_ext_sa_row(il,l), &
                   pp_ext_sa_background*lw_sa_weight(ib))

              pm%w055_ext_sa_rol(il,l) = pp_ext_sa_background
              pm%w110_ext_sa_rol(il,l) = pp_ext_sa_background &
                                    * lw_sa_weight(ib)

            end do ! il
          end do ! l

        else
!
!     * interpolate eth volcanic optical depth to current time step
!

          call int_time_strat_aerosol_eth(pm%sw_ext_sa_row, & ! output
                                    pm%sw_ssa_sa_row, &
                                    pm%sw_g_sa_row, &
                                    pm%lw_ext_sa_row, &
                                    pm%lw_ssa_sa_row, &
                                    pm%w055_ext_sa_row, &
                                    pm%w110_ext_sa_row, &
                                    pm%pressure_sa_row, &
                                    pm%sw_ext_sa_rol, & ! input
                                    pm%sw_ssa_sa_rol, &
                                    pm%sw_g_sa_rol, &
                                    pm%lw_ext_sa_rol, &
                                    pm%lw_ssa_sa_rol, &
                                    pm%w055_ext_sa_rol, &
                                    pm%w110_ext_sa_rol, &
                                    pm%pressure_sa_rol, &
                                    ilg, &
                                    il1, &
                                    il2, &
                                    levsa, &
                                    nbs, &
                                    nbl, &
                                    delt, &
                                    gmt, &
                                    iday, &
                                    mdayt)
        endif

      end if

#endif
  !
  if (itraflx/=0) then
    !
    !       * connect the monthly tracer surface flux values by a straight
    !       * line to interpolate to current timestep.
    !
    do n=1,ntrac
      if (itrsrf(n)==1) then
        call intfld(pm%xsfxrow(1,n),pm%xsfxrol(1,n), &
                        il1,il2,ilg,delt,gmt,iday,mdayt)
      end if
    end do
  end if
  !
  !     * connect the monthly chemistry forcing values by a straight line
  !     * to interpolate to current timestep.
  !
  call intchem4(pm%dmsorow,pm%dmsorol,pm%edmsrow,pm%edmsrol, &
                    pm%suz0row,pm%suz0rol,pm%pdsfrow,pm%pdsfrol, &
                    pm%ohrow,  pm%ohrol,pm%h2o2row,pm%h2o2rol, &
                    pm%o3row,  pm%o3rol, pm%no3row, pm%no3rol, &
                    pm%hno3row,pm%hno3rol, pm%nh3row, pm%nh3rol, &
                    pm%nh4row, pm%nh4rol, &
                    il1,il2,ilg,levox,delt,gmt,iday,mdayt)
#if defined (pla)
#if defined (pfrc)
!
!     * interpolate forcing data sets.
!
      call intfrc(pm%amldfrow,pm%reamfrow,pm%veamfrow,pm%fr1frow,pm%fr2frow, &
             pm%ssldfrow,pm%ressfrow,pm%vessfrow,pm%dsldfrow,pm%redsfrow, &
             pm%vedsfrow,pm%bcldfrow,pm%rebcfrow,pm%vebcfrow,pm%ocldfrow, &
             pm%reocfrow,pm%veocfrow,pm%zcdnfrow,pm%bcicfrow,pm%bcdpfrow, &
             pm%amldfrol,pm%reamfrol,pm%veamfrol,pm%fr1frol,pm%fr2frol, &
             pm%ssldfrol,pm%ressfrol,pm%vessfrol,pm%dsldfrol,pm%redsfrol, &
             pm%vedsfrol,pm%bcldfrol,pm%rebcfrol,pm%vebcfrol,pm%ocldfrol, &
             pm%reocfrol,pm%veocfrol,pm%zcdnfrol,pm%bcicfrol,pm%bcdpfrol, &
             il1,il2,ilg,ilev,delt,gmt,iday,mdayt)
#endif
#endif
  !
  !     * interpolate emission fields.
  !
#include "intemip2.h"
  !=======================================================================
  !     * scaling factors for saving accumulated fields.
  !
  savegg  = 1./real(isgg)
  savebeg = 1./real(isbeg)
  saverad = 1./real(israd)
  savemon = 1./real(ismon)
  save3hr = 1./real(3*nint(3600./delt))
#if defined (use_cosp)
      savecosp = 1./real(israd/iscosp)
#endif
  rcdt    = 1./dtadv
  fac     = 1./(grav*dtadv)
  msg     = ilev-levs
  !
  !     * define gwd tuning switch "ITUNE" based on physics transform
  !     * grid size.
  !
#if defined (rcm)
      itune=2
#else
      if (lonsl<=96) then
        itune=1
      else
        itune=2
      end if
#endif
  !
  depbrol(il1:il2)=0.

  !     * define slice of dry-adiabatic layer definition for physics.

  call sigxk2x (shtxkj,shxkj, shj,shtj, &
                    ilev,ilev+1, ilg, il1,il2, rgocp)
  !
  !     * initialize momentum work fields (urow,vrow) to incoming (ug,vg)
  !     * and initialize momentum tendency fields.
  !
  urow   (il1:il2, 1:ilev) = ug(il1:il2, 1:ilev)
  vrow   (il1:il2, 1:ilev) = vg(il1:il2, 1:ilev)
  utendgw(il1:il2, 1:ilev) = 0.
  vtendgw(il1:il2, 1:ilev) = 0.
  utendcv(il1:il2, 1:ilev) = 0.
  vtendcv(il1:il2, 1:ilev) = 0.

  !     * prepare slice of temperature.

  call thcal4 (throw,tfrow, tg,pm%gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)

  !     * prepare slice of specific humidity on physics grid.

  qrow(il1:il2, 1)     = 0.
  qrow(il1:il2, 2:lev) = qg(il1:il2, 1:ilev)

  xrow(il1:il2, 1, :)     = 0.
  xrow(il1:il2, 2:lev, :) = xg(il1:il2, 1:ilev, :)

  !
  ! save an instantaneous sample of fields for diagnostics
  pm%tarol(il1:il2,1:ilev) = throw(il1:il2,2:lev)
  pm%qarol(il1:il2,1:ilev) = qrow(il1:il2,2:lev)
  pm%uarol(il1:il2,1:ilev) = urow(il1:il2,1:ilev)
  pm%varol(il1:il2,1:ilev) = vrow(il1:il2,1:ilev)

  ! geopotential

  call calc_gph(pm%zgrol,throw,shtj,pressg,pm%phisrow,rgas,ilg, &
                    ilev,lev,il1,il2,ilevp1)

  ! relative humidity (computed as in diagnostics)
  call layer_rh_diag(pm%rhrol,pm%tarol,pm%qarol,pressg,throw(1,2), &
                         ilg,ilev,il1,il2)

  !==================================================================
  !     * modify specific humidity to proxy methane oxidation.
  !     * note that below pref=50 mbs, there is no change.
  !     * relaxation time corresponds to (1/100) day.
  !
  !     * this parametrization comes from obs that the sum of twice
  !     * the methane mixing ratio plus the water vapour mixing ratio
  !     * is a constant, approximately 6.8 ppmv.
  !
  qreff=6.8e-6*eps1
  tauscal=100.   ! days
  pbot1=5000.
  ptop1=150.
  pbot2=20.
  ptop2=0.1
  do l=2,lev
    do il=il1,il2
      p=shj(il,l-1)*pressg(il)
      if (p<=pbot1) then
        qmr=qrow(il,l)/(1.-qrow(il,l))
        x=((max(p,ptop1))/ptop1)**1.50
        fact1=1./(tauscal*daylnt*x)
        !
        fact2=0.0
        if (p<pbot2) then
          x = 6000.0*(p/pbot2)**4 + &
                  0.4*(max(p,ptop2)/ptop2)**1.5 + 2.6
          fact2 = 1./(x*daylnt)
        end if
        !
        qmra=(qmr+fact1*dtadv*qreff)/(1.+(fact1+fact2)*dtadv)
        qrow(il,l)=qmra/(1.+qmra)
      end if
    end do
  end do
  !=======================================================================
  !     * envelope gravity-wave drag and roof drag.
  !
  !     * set switch to control whether calculting component tendencies
  !     * in gwd routine.
  !
  ifizgwd = 0
  !
#if (defined(uprhsc) || defined(vprhsc))
      ifizgwd = 1
      uxrow(il1:il2, 1:ilev) = urow(il1:il2, 1:ilev)
      vxrow(il1:il2, 1:ilev) = vrow(il1:il2, 1:ilev)
#endif

  call tgcal2 (tsg,tsgb,throw,sgj,sgbj,shj, &
                   ilev,ilev+1,ilg,il1,il2)
  !
  !     * gravity-wave drag.
  !
  !     * zero unotnd,vnotnd since these are used to aquire tendency in
  !     * non-orographic schemes

  unotnd(il1:il2, 1:ilev) = 0.0
  vnotnd(il1:il2, 1:ilev) = 0.0

#if defined (mam)
!
!     * non-oro gwd.
!
      if ( (gnogwdh .and. gnogwdm) .or. &
      (gnogwdh .and. gnogwds) .or. &
      (gnogwds .and. gnogwdm)  ) then
         write(6,*)' TWO OR MORE NON-OROG. GWD SCHEMES TURNED ON !'
         write(6,*)' MODEL WILL NOT FUNCTION'
         call xit('PHYSICI',-999)
      end if
!
      if (gnogwds) then
!
!       * eplaunch - total e-p flux in (n,s,e,w) direction.
!
       eplaunch = 3.e-04*1.4142
       call gwdsat3(urow,vrow,tsg,tsgb,sgj,sgbj,pressg,radj, &
               rgas,rgocp,ilev,il1,il2,ilg,ilaun,eplaunch, &
               pm%ftnerow,pm%ftnwrow,pm%ftnyrow, &
               pm%tdnxrow,pm%tdnyrow,pm%rhogrow, &
               nadim,ncdim,unotnd,vnotnd,rcdt)

      end if
      if (gnogwdm) then
!
!       * use medvedev-klaassen scheme.
!
        call mkgwintr2(urow,vrow,tfrow,throw(1,2),shxkj,shj,tsg,rgocp, &
                  sgj,sgbj,unotnd,vnotnd,rmsgw, &
                  pressg,rgas,cpres,ilev,ilg,il1,il2,nhar)

      end if
!
      if (gnogwdh) then
!
!       * USE HINES' DOPPLER SPREAD SCHEME.
!
        call hinesgw3 (urow,vrow,throw(1,2),tsg,pressg,sgj,shj,shxkj, &
                  dsgj,radj,unotnd,vnotnd,heatgw,diffgw,rmsgw, &
                  rgas,rgocp,ilev,il1,il2,ilg,nazmth)

      end if
#endif
  !
  !     * orographic gravity-wave drag.
  !
  call gwdfl17(urow,vrow,tsg,tsgb,pm%envrow,pm%gamrow,pm%psirow, &
                   pm%alphrow,pm%deltrow,pm%sigxrow,pm%phierow,kount,idamp, &
                   itune,sgj,sgbj,dsgj,pressg, &
                   utendgw,vtendgw,utenddw,vtenddw,utendlb,vtendlb, &
                   pm%ftoxrow,pm%ftoyrow,pm%tdoxrow,pm%tdoyrow, &
                   rgas,rgocp,dtadv,ilev,il1,il2,ilg,lonsl, &
                   lmam,gspong,envelop,ifizgwd,ugrow,vgrow, &
                   usrow,vsrow,ufrow,vfrow,unotnd,vnotnd)
  !
  do l=1,ilev
    do il=il1,il2
#if defined (uprhsc)
          duodtg        = (ugrow(il,l)-uxrow(il,l))*rcdt
          duodtn        = (usrow(il,l)-ugrow(il,l))*rcdt
          duodts        = (ufrow(il,l)-usrow(il,l))*rcdt
          pm%utpgrow(il,l) = pm%utpgrow(il,l) + duodtg*saverad
          pm%utpnrow(il,l) = pm%utpnrow(il,l) + duodtn*saverad
          pm%utpsrow(il,l) = pm%utpsrow(il,l) + duodts*saverad
#endif
#if defined (vprhsc)
          dvodtg        = (vgrow(il,l)-vxrow(il,l))*rcdt
          dvodtn        = (vsrow(il,l)-vgrow(il,l))*rcdt
          dvodts        = (vfrow(il,l)-vsrow(il,l))*rcdt
          pm%vtpgrow(il,l) = pm%vtpgrow(il,l) + dvodtg*saverad
          pm%vtpnrow(il,l) = pm%vtpnrow(il,l) + dvodtn*saverad
          pm%vtpsrow(il,l) = pm%vtpsrow(il,l) + dvodts*saverad
#endif
    end do
  end do
  !
#if defined (tprhsc)
      tprow(il1:il2, 1:ilev) = throw(il1:il2, 2:ilev+1)
#endif

#if defined (qprhsc)
      qprow(il1:il2, 1:ilev) =  qrow(il1:il2, 2:ilev+1)
#endif

#if defined (xprhsc)
      xprow(il1:il2, 1:ilev, 1:ntrac) = xrow(il1:il2, 2:ilev+1, 1:ntrac)
#endif
  !=======================================================================
  !     * compute cosine of current local zenith angle.
  !     * unlike earlier model versions, the lower bound of zero
  !     * is applied unconditionally at this point.
  !     * this array is used by the solar radiation only for
  !     * positive values of cszrow, while the land-surface scheme
  !     * APPLIES IT'S OWN LOWER BOUND OF 0.0001 FOR ALBEDO CALCULATIONS.
  !
  do il=il1,il2
    !          if (lcsw)                                           then
    cszrow(il) = sin(radj(il))*sind - cos(radj(il))*cosd* &
                         cos(2.*pi*(gmt/daylnt + &
                         dlonrow(il)/360.))
    cszrow(il) = max(cszrow(il),zero)
    pm%cszrol(il) = cszrow(il)
    !          else
    !            cszrow(il) = cszrol(il)
    !          end if
  end do
  !=======================================================================
  !     * restore dqldt from zdetrow prior to use in cond.
  !
  dqldt(il1:il2, 1:ilev) = pm%zdetrow(il1:il2, 1:ilev)/dtadv
  !
  !     * set switch to select type of aerosol scheme.
  !
  ipam=0
  !
#if defined(pla)
      ipam=1
#if (! defined(pam) && ! defined(pfrc))
      call xit('PHYSICI',-3)
#endif
#endif
#if (defined(pla) && defined(pam))
      kxtra1=.false.
      kxtra2=.false.
#if defined (xtrapla1)
      kxtra1=.true.
#endif
#if defined (xtrapla2)
      kxtra2=.true.
#endif
#endif
  !
  !     * set switches to control whether saving extra convection
  !     * and/or diagnostic fields.
  !
  isvaod = 0
  isvchem = 0
  isvconv = 0
  isvdust = 0
  !
#if defined (aodpth)
      isvaod = 1
#endif
#if defined (xtrachem)
      isvchem = 1
#endif
#if defined (xtraconv)
      isvconv = 1
#endif
#if defined (xtradust)
      isvdust = 1
#endif
  !======================================================================
  !     * primary particle emission efficiencies.
  !
#if (defined(pla) && defined(pam))
      psuef1=sue1%cnveff
      psuef2=sue2%cnveff
      psuef3=sue3%cnveff
      psuef4=sue4%cnveff
#else
      psuef1=0.
      psuef2=0.
      psuef3=0.
      psuef4=0.
#endif
  !======================================================================
  !     * dry convective adjustment.
  !
  !
  do l=1,ilev
    do il=il1,il2
#if defined (tprhsc)
          dtodt         = (throw(il,l+1)-tprow(il,l))*rcdt
          pm%ttpnrow(il,l) = pm%ttpnrow(il,l) + dtodt*saverad
          tprow(il,l)   = throw(il,l+1)
#endif
#if defined (qprhsc)
          qprow(il,l)   =  qrow(il,l+1)
#endif
    end do
  end do

  !====================================================================
  !     * cloud microphysics.
  !
#if defined (xtrals)
!
!     * initialize instantaneous work fields to zero.
!
      isavls=1
      do l=1,ilev
      do il=il1,il2
        aggrol (il,l) = 0.
        autrol (il,l) = 0.
        cndrol (il,l) = 0.
        deprol (il,l) = 0.
        evprol (il,l) = 0.
        frhrol (il,l) = 0.
        frkrol (il,l) = 0.
        frsrol (il,l) = 0.
        mltirol(il,l) = 0.
        mltsrol(il,l) = 0.
        raclrol(il,l) = 0.
        rainrol(il,l) = 0.
        sacirol(il,l) = 0.
        saclrol(il,l) = 0.
        snowrol(il,l) = 0.
        subrol (il,l) = 0.
        sedirol(il,l) = 0.
      end do
      end do
#else
      isavls=0
#endif
  ! sampling for diagnostics
  pm%rkmrol (il1:il2,1:ilev) = 0.
  pm%rkhrol (il1:il2,1:ilev) = 0.
  pm%rkqrol (il1:il2,1:ilev) = 0.

#if defined (use_cosp)
      icosp = 1
! zero work arrays
      do l=1,ilev
         do il=il1,il2
            rmixrol(il,l) = 0.0
            smixrol(il,l) = 0.0
            rrefrol(il,l) = 0.0
            srefrol(il,l) = 0.0
         end do ! il
      end do  ! l
#else
      icosp = 0
#endif
#if defined (pla)
!
!     * overwrite emiprically-based cdnc by results from pla calculations.
!
#if (defined (pfrc) && defined(cdncfrc))
      zcdn=max(pm%zcdnfrow,1.e+06)
#else
      zcdn=max(pm%zcdnrow,1.e+06)
#endif
#endif
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (throwx,tfrow,throw(1,2),pm%gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
  call cond11(xrow,throw(1,2),qrow(1,2),hrow(1,2),zclf,zcdn, &
              dshj,shj,shtj,rainls,snow,pressg,qlwc, &
              qiwc,tfrow(1,2),dqldt,zfevap,zmratep,zfsnow,zmlwc, &
              clrfr,zfrain,pm%cvarrow,pm%cvmcrow,pm%cvsgrow,pm%pbltrow,qc,rhc, &
              clrfs,zfsubl,qcwvar,pm%xlmrow,pm%svarrow, &
              pm%almcrow,pm%almxrow,dtadv,ntrac,ilg,il1,il2,ilev,lev,levs, &
              ipam,isavls,ilwc,iiwc,iso4,issa,issc,icosp, &
              rmixrol,smixrol,rrefrol,srefrol, &
              aggrol,autrol,cndrol,deprol, &
              evprol,frhrol,frkrol,frsrol, &
              mltirol,mltsrol,raclrol,rainrol, &
              sacirol,saclrol,snowrol,subrol,sedirol,qtn,hmn)

#if defined (xtrals)
!
!     * accumulate into diagnostic output arrays.
!     * note that rain and snow are reservoirs and as such are sampled.
!
      do l=1,ilev
      do il=il1,il2
        pm%aggrow (il,l) = pm%aggrow (il,l) + aggrol (il,l)*saverad
        pm%autrow (il,l) = pm%autrow (il,l) + autrol (il,l)*saverad
        pm%cndrow (il,l) = pm%cndrow (il,l) + cndrol (il,l)*saverad
        pm%deprow (il,l) = pm%deprow (il,l) + deprol (il,l)*saverad
        pm%evprow (il,l) = pm%evprow (il,l) + evprol (il,l)*saverad
        pm%frhrow (il,l) = pm%frhrow (il,l) + frhrol (il,l)*saverad
        pm%frkrow (il,l) = pm%frkrow (il,l) + frkrol (il,l)*saverad
        pm%frsrow (il,l) = pm%frsrow (il,l) + frsrol (il,l)*saverad
        pm%mltirow(il,l) = pm%mltirow(il,l) + mltirol(il,l)*saverad
        pm%mltsrow(il,l) = pm%mltsrow(il,l) + mltsrol(il,l)*saverad
        pm%raclrow(il,l) = pm%raclrow(il,l) + raclrol(il,l)*saverad
        pm%rainrow(il,l) = rainrol(il,l)
        pm%sacirow(il,l) = pm%sacirow(il,l) + sacirol(il,l)*saverad
        pm%saclrow(il,l) = pm%saclrow(il,l) + saclrol(il,l)*saverad
        pm%snowrow(il,l) = snowrol(il,l)
        pm%subrow (il,l) = pm%subrow (il,l) + subrol (il,l)*saverad
        pm%sedirow(il,l) = pm%sedirow(il,l) + sedirol(il,l)*saverad
!
        viterm      = pressg(il)*dshj(il,l)/grav
        pm%vaggrow(il) = pm%vaggrow(il) + viterm*aggrol (il,l)*saverad
        pm%vautrow(il) = pm%vautrow(il) + viterm*autrol (il,l)*saverad
        pm%vcndrow(il) = pm%vcndrow(il) + viterm*cndrol (il,l)*saverad
        pm%vdeprow(il) = pm%vdeprow(il) + viterm*deprol (il,l)*saverad
        pm%vevprow(il) = pm%vevprow(il) + viterm*evprol (il,l)*saverad
        pm%vfrhrow(il) = pm%vfrhrow(il) + viterm*frhrol (il,l)*saverad
        pm%vfrkrow(il) = pm%vfrkrow(il) + viterm*frkrol (il,l)*saverad
        pm%vfrsrow(il) = pm%vfrsrow(il) + viterm*frsrol (il,l)*saverad
        pm%vmlirow(il) = pm%vmlirow(il) + viterm*mltirol(il,l)*saverad
        pm%vmlsrow(il) = pm%vmlsrow(il) + viterm*mltsrol(il,l)*saverad
        pm%vrclrow(il) = pm%vrclrow(il) + viterm*raclrol(il,l)*saverad
        pm%vscirow(il) = pm%vscirow(il) + viterm*sacirol(il,l)*saverad
        pm%vsclrow(il) = pm%vsclrow(il) + viterm*saclrol(il,l)*saverad
        pm%vsubrow(il) = pm%vsubrow(il) + viterm*subrol (il,l)*saverad
         pm%vsedirow(il) = pm%vsedirow(il) + viterm*sedirol (il,l)*saverad
      end do
      end do
#endif
!
!     * interpolate oxidants to model levels every timestep.
!     * for ioxtyp=0, they are already on model levels and don't
!     * have to be interpolated.
!
      if(ioxtyp.eq.0) then
        ohphs  (il1:il2,1:ilev) = pm%ohrow  (il1:il2,1:ilev)
        h2o2phs(il1:il2,1:ilev) = pm%h2o2row(il1:il2,1:ilev)
        o3phs  (il1:il2,1:ilev) = pm%o3row  (il1:il2,1:ilev)
        no3phs (il1:il2,1:ilev) = pm%no3row (il1:il2,1:ilev)
        hno3phs(il1:il2,1:ilev) = pm%hno3row(il1:il2,1:ilev)
        nh3phs (il1:il2,1:ilev) = pm%nh3row (il1:il2,1:ilev)
        nh4phs (il1:il2,1:ilev) = pm%nh4row (il1:il2,1:ilev)
      else
!
!       * interpolate oxidants to model thermodynamic levels.
!
        call oxp2e(ohphs,h2o2phs,o3phs,no3phs,hno3phs,nh3phs,nh4phs, &
                   pm%ohrow,pm%h2o2row,pm%o3row,pm%no3row,pm%hno3row,pm%nh3row,pm%nh4row, &
                   pressg,shj,levox,ilev,il1,il2,ilg,ioxtyp)
      endif
!
  if (iozchem==0) then
    ozchm(il1:il2,1:ilev) = o3phs(il1:il2,1:ilev)
  else
    !
    !       * interpolate chemical ozone to model levels every step.
    !       * note !! ! USE DUMMY ARRAYS SINCE USING SAME OZON13
    !       *         ROUTINE AS FOR RADIATION, AND DON'T WANT TO OVERWRITE
    !       *         equivilent ones used there ! also, the first field
    !       *         in the call to ozon13 is "LEV" levels but we want
    !       *         ozchm to have "ILEV" levels, hence must use extra
    !       *         step on dummy output array. finally, note that
    !       *         this is ioztyp=4 and has "LEVOZC" levels irrespective
    !       *         of choice for "IOZTYP" which applies to radiative ozone.
    !
    ioztyp4=4
    call ozon15(dummy1,dummy2,pm%o3crow,pressg,shtj,shj, &
                    levozc,lev,il1,il2,ilg,ioztyp4)
    ozchm(il1:il2,1:ilev) = dummy1(il1:il2,2:ilev+1)
  end if
  !
#if defined (pla)
#if defined (pam)
  call xtchempam(xrow,throw(1,2),qrow(1,2),                   &
                 sgpp,dshj,shj,cszrow,pressg,iaind,ntracp,    &
                 pm%sfrcrol,ohphs,h2o2phs,ozchm,no3phs,          &
                 hno3phs,nh3phs,nh4phs,isvchem,               &
                 pm%dox4row,pm%doxdrow,pm%noxdrow,zclf,zmratep,zfsnow, &
                 zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                 itrwet,iso2,idms,ihpo,kount,dtadv,nlatj,     &
                 saverad,ntrac,ilg,il1,il2,ilev,lev        )
#endif
#else
   call xtchemie6(xrow, &
                    throw(1,2),qrow(1,2),pm%zdetrow, &
                    dshj,shj,cszrow,pressg, &
                    pm%sfrcrol,ohphs,h2o2phs,ozchm,no3phs, &
                    hno3phs,nh3phs,nh4phs,pm%wdldrow,pm%wdlbrow,pm%wdlorow, &
                    pm%wdlsrow,pm%slo3row,pm%slhprow,pm%phlrow,isvchem, &
                    pm%wdl4row,pm%wdl6row,depbrol,pm%dox4row,pm%doxdrow,pm%noxdrow, &
                    zclf,zmratep,zfsnow,zfrain,zmlwc,zfevap, &
                    clrfr,clrfs,zfsubl,itrac,itrphs,itrwet, &
                    iso2,idms,iso4,ihpo,issa,issc,idua,iduc, &
                    ibco,ibcy,ioco,iocy,kount,dtadv,nlatj,&
                    saverad,ntrac,ilg,il1,il2,ilev,lev        )
#endif

  !     * zero out liquid/ice and cloud amount in upper stratosphere.

  xrow(il1:il2, 1:msg+1, ilwc) = 0.0
  xrow(il1:il2, 1:msg+1, iiwc) = 0.0
  qlwc(il1:il2, 1:lev1) = 0.0
  qiwc(il1:il2, 1:lev1) = 0.0
  hrow(il1:il2, 1:msg+1) = 0.0
  !=======================================================================
  !     * store temperature in unotnd prior to convection, to
  !     * be passed as input to radiation which is consistent with
  !     * cloud optical properties.
  !     * also calculate layer thickness to be used in several places.
  !
  rog=rgas/grav
  do l = 1, ilev
    do i = il1, il2
      unotnd(i,l) = throw(i,l+1)
      dz    (i,l) = rog * unotnd(i,l) * log(shtj(i,l+1)/shtj(i,l))
    end do
  end do
  !=======================================================================
  !     * set clouds (done every icsw steps).
  !
  !      if (lcsw .or. lclw)                                            then
  call clouds18(ccld, pm%cldrow, pm%rhrow, pm%clwrow, pm%cicrow, &
                      wcdw, wcdi, radeqvw, radeqvi, cldcdd, eta, &
                      shj, dz, qlwc, qiwc, throw(1,2), hrow(1,2), &
                      zclf, zcdn, pm%sclfrow, pm%scdnrow, pm%slwcrow, &
#if defined (pla)
#if defined (pfrc)
                 pressg, pm%tcvrow, pm%bcicfrow, &
#else
                 pressg, pm%tcvrow, pm%bcicrow, &
#endif
#else
                 pressg, pm%tcvrow, xrow(1,2,ibcy), &
#endif
                      il1,il2,ilg,ilev,lev,ipam)
  !
  call calcanu2(anu, & ! output
                      ccld, qcwvar, il1, il2, ilg, ilev, lev, & ! input
                      mcica)                                  ! input

  !
  do l=1,ilev
    do il=il1,il2
      dtodt         = (throw(il,l+1)-tprow(il,l))*rcdt
      dqodt         = ( qrow(il,l+1)-qprow(il,l))*rcdt
#if defined (tprhsc)
          pm%ttpprow(il,l) = pm%ttpprow(il,l) + dtodt*saverad
#endif
#if defined (qprhsc)
          pm%qtpprow(il,l) = pm%qtpprow(il,l) + dqodt*saverad
#endif
      pm%ttpprol(il,l) = dtodt
      pm%qtpprol(il,l) = dqodt
    end do
  end do
  !
#if defined (xprhsc)
      do n=1,ntrac
        do l=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,l+1,n)-xprow(il,l,n))*rcdt
            pm%xtpprow(il,l,n) = pm%xtpprow(il,l,n) + dxodt*saverad
          end do
        end do
      end do
#endif
  !=======================================================================
#if defined (uprhsc)
      ucrow(il1:il2, 1:ilev) = urow(il1:il2, 1:ilev)
#endif
#if defined (vprhsc)
      vcrow(il1:il2, 1:ilev) = vrow(il1:il2, 1:ilev)
#endif
  !
  !     * set switch to control whether calculting component tendencies
  !     * in conv routine.
  !
  ifizcon = 0
  !
#if (defined(tprhsc) || defined(qprhsc) || defined(xprhsc))
      ifizcon = 1
#endif
  !
  !     * mass flux convergence penetrative deep scheme.
  !       ----------------------------------------------
  !
  !     * first set appropriate co2 value in ppv for chemistry in
  !     * convection.
  !
  co2_mwg = 44.011
  do l  = 1,ilev
    do il = il1, il2
#if defined (carbon)
#if defined (specified_co2)
         co2chm(il,l)=co2_ppm
#else
         co2chm(il,l)=(air_mwg/co2_mwg)*xrow(il,l+1,ico2)
#endif
#else
         co2chm(il,l)=co2_ppm
#endif
    end do
  end do
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (throwx,tfrow,throw(1,2),pm%gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
#if (defined(pla) && defined(pam))
!
!     * save aerosol burdens before convection.
!
      call trburd (voabrd1,vbcbrd1,vasbrd1,vmdbrd1,vssbrd1,xrow,iaind, &
              dshj,pressg,grav,ntrac,ntracp,il1,il2,ilg,ilev, &
                    ilevp1,msg)
#endif
  !
  !     * deep and shallow convection driver.
  !
      call conv17(throw(1,2),qrow(1,2),urow,vrow,raindc,           &
                  rainsc,pressg,pm%tcvrow,pm%pbltrow,dshj,shj,           &
                  sgj,shtj(1,2),sgbj,tfrow(1,2),wstrol,            &
                  utendcv,vtendcv,shtj,xrow,                       &
                  dqldt,zxql,rgasv,hno3phs,nh3phs,nh4phs,          &
                  co2chm,ozchm,pm%sso3row,pm%sshprow,                    &
                  pm%sdo3row,pm%sdhprow, pm%phsrow, pm%phdrow,                 &
                  pm%caperow, pm%bcdrow, pm%bcsrow, pm%tcdrow, pm%tcsrow,pm%cdcbrow, &
                  pm%cscbrow,depbrol, pm%bcdrol, pm%tcdrol,                 &
                  pm%wdd4row,pm%wdd6row,pm%wds4row,pm%wds6row,                 &
                  pm%clcvrow,pm%qfxrow,pm%tfxrow,pm%wdddrow,                   &
                  pm%wddbrow,pm%wddorow,pm%wddsrow,pm%wdsdrow,pm%wdsbrow,pm%wdsorow, &
                  pm%wdssrow,                                         &
                  pm%cbmfrol,pm%cqfxrow,pm%chfxrow,pm%sclfrow,pm%scdnrow,pm%slwcrow, &
                  pm%cvmcrow,pm%dmcrow,pm%smcrow,pm%dmcurow,pm%dmcdrow,pm%cinhrow,   &
                  tprow,tcrow,qprow,qcrow,xprow,xcrow,             &
                  pm%cscbrol, pm%cdcbrol, pm%dmcrol,                        &
                  ilev,ilev-1,lev,ilg,il1,il2,                     &
                  rgas,grav,cpres,delt,dtadv,jlat,kount,           &
                  isvchem,isvconv,saverad,ifizcon,                 &
                  ntrac,itrac,itrphs,itrcch,                       &
                  iso2,iso4,ihpo,issa,issc,idua,iduc,ibco,ibcy,    &
                  ioco,iocy,ipam,lstag)
#if (defined(pla) && defined(pam))
!
!     * save aerosol burdens after convection.
!
      call trburd (voabrd2,vbcbrd2,vasbrd2,vmdbrd2,vssbrd2,xrow,iaind, &
              dshj,pressg,grav,ntrac,ntracp,il1,il2,ilg,ilev, &
                    ilevp1,msg)
!
!     * diagnose vertical integral of convective aerosol sources/sinks.
!
      voabrd2(il1:il2)=(voabrd2(il1:il2)-voabrd1(il1:il2))/(2.*delt)
      vbcbrd2(il1:il2)=(vbcbrd2(il1:il2)-vbcbrd1(il1:il2))/(2.*delt)
      vasbrd2(il1:il2)=(vasbrd2(il1:il2)-vasbrd1(il1:il2))/(2.*delt)
      vmdbrd2(il1:il2)=(vmdbrd2(il1:il2)-vmdbrd1(il1:il2))/(2.*delt)
      vssbrd2(il1:il2)=(vssbrd2(il1:il2)-vssbrd1(il1:il2))/(2.*delt)
!
!     * deposition of black carbon.
!
      depbrol(il1:il2)=max(-vbcbrd2(il1:il2),0.)
#if defined (xtrapla1)
      do il=il1,il2
        pm%voacrow(il)=pm%voacrow(il)+min(voabrd2(il),0.)*saverad
        pm%vbccrow(il)=pm%vbccrow(il)+min(vbcbrd2(il),0.)*saverad
        pm%vascrow(il)=pm%vascrow(il)+min(vasbrd2(il),0.)*saverad
        pm%vmdcrow(il)=pm%vmdcrow(il)+min(vmdbrd2(il),0.)*saverad
        pm%vsscrow(il)=pm%vsscrow(il)+min(vssbrd2(il),0.)*saverad
      end do
#endif
#endif
  !
  !     * store detrained water in this timestep.
  !
  pm%zdetrow(il1:il2, 1:ilev) = dtadv * dqldt(il1:il2, 1:ilev)

  do l=1,ilev
    do il=il1,il2
#if defined (tprhsc)
          pm%ttpmrow(il,l) = pm%ttpmrow(il,l) + tprow(il,l)*saverad
          pm%ttpcrow(il,l) = pm%ttpcrow(il,l) + tcrow(il,l)*saverad
#endif
      txrow  (il,l) = throw(il,l+1)
#if defined (qprhsc)
          pm%qtpmrow(il,l) = pm%qtpmrow(il,l) + qprow(il,l)*saverad
          pm%qtpcrow(il,l) = pm%qtpcrow(il,l) + qcrow(il,l)*saverad
#endif
      qxrow  (il,l) = qrow(il,l+1)
#if defined (uprhsc)
          duodt         = ( urow(il,l)-ucrow(il,l))*rcdt
          pm%utpcrow(il,l) = pm%utpcrow(il,l) + duodt*saverad
          uxrow  (il,l) = urow(il,l)
#endif
#if defined (vprhsc)
          dvodt         = ( vrow(il,l)-vcrow(il,l))*rcdt
          pm%vtpcrow(il,l) = pm%vtpcrow(il,l) + dvodt*saverad
          vxrow  (il,l) = vrow(il,l)
#endif
      pm%ttpmrol(il,l) = tprow(il,l)
      pm%ttpcrol(il,l) = tcrow(il,l)
      pm%qtpmrol(il,l) = qprow(il,l)
      pm%qtpcrol(il,l) = qcrow(il,l)
    end do
  end do
  !
#if defined (xprhsc)
      do n=1,ntrac
        do l=1,ilev
          do il=il1,il2
            pm%xtpmrow(il,l,n) = pm%xtpmrow(il,l,n) + xprow(il,l,n)*saverad
            pm%xtpcrow(il,l,n) = pm%xtpcrow(il,l,n) + xcrow(il,l,n)*saverad
            xxrow  (il,l,n) = xrow (il,l+1,n)
          end do
        end do
      end do
#endif
  !=======================================================================
  !     * accumulate the latest precipitation rates (mm s-1 = kg m-2 s-1).
  !
  beta=0.55
  ufac=0.1*86400.   ! to convert from mm/sec to cm/day
  do i=il1,il2
    raindc (i) = max (zero, raindc(i)*1000./dtadv)
    rainsc (i) = max (zero, rainsc(i)*1000./dtadv)
    rainls (i) = max (zero, rainls(i))
    rain   (i) = rainls(i) + raindc(i) + rainsc(i)
    snow   (i) = max (zero, snow(i))
    prerow (i) = rain(i) + snow(i)
    pm%pcprow (i) = pm%pcprow (i) + prerow(i)*saverad
    pm%pcpcrow(i) = pm%pcpcrow(i) + raindc(i)*saverad
    pm%pcpsrow(i) = pm%pcpsrow(i) + rainsc(i)*saverad
    !
    pm%pcp3hrow (i) = pm%pcp3hrow (i) + prerow(i)*save3hr
    pm%pcpc3hrow(i) = pm%pcpc3hrow(i) + raindc(i)*save3hr
    pm%pcpl3hrow(i) = pm%pcpl3hrow(i) + rainls(i)*save3hr
    pm%pcps3hrow(i) = pm%pcps3hrow(i) + rainsc(i)*save3hr

    !         * sample the precipitation

    pm%pcprol(i)  = prerow(i)
    pm%pcpcrol(i) = raindc(i)
    !
    !         * surface wind speed with gustiness factor (now only
    !         * done once and used else where consistently).
    !
    gust1=beta*wstrol(i)
    pcptmp=min( (raindc(i)+rainsc(i))*ufac , 6.)
    gust2=log(1.+6.69*pcptmp-0.476*pcptmp**2)
    gustfac=gust1**2+gust2**2
    gustrol(i)=sqrt(gustfac)
  end do
  !
  if (ishf/=0) then
    savehf         = 1./real(ishf)
    do i=il1,il2
      pm%pchfrow(i)    = pm%pchfrow(i) + raindc(i)*savehf
      pm%plhfrow(i)    = pm%plhfrow(i) + rainls(i)*savehf
      pm%pshfrow(i)    = pm%pshfrow(i) + rainsc(i)*savehf
    end do
  end if
#if defined (carbon)
#if defined (specified_co2)
        xrow(1:ilg,2:ilev+1,ico2) = rmco2
#endif
#endif


  !=======================================================================
  !     * compute the cloud subcolumns and properties every timestep.
  !       only used to compute the vertically integrated optical thickness
  !       at 550 nm as needed by the ocean albedo scheme.
  !       other cloud field diagnostics computed at radiation timestep.

#if (defined(use_mcica) || defined(use_cosp))
!     * have the random number generator produce a few numbers before we
!     * start to use it.  just to avoid potential issues in the first
!     * few numbers.

         do ii = 1, 30
            call kissvec(pm%iseedrow(1,1),pm%iseedrow(1,2), &
                    pm%iseedrow(1,3),pm%iseedrow(1,4), &
                    randumb,il1,il2,ilg)
         end do

!        * define the information needed to describe the subgrid-scale
!        * clouds, i.e., decorrelation lengths and horizontal
!        * inhomogeneity.
!
         mtop = 1
         call prep_cld_gen2(sigma_qcw, rlc_cf, rlc_cw, & ! output
 anu, & ! input
 il1, il2, ilg, ilev)
!
!        * call the stochastic cloud generator.
!
         call cld_gen_driver3(ncldy, clw_sub, cic_sub, & ! output
 rlc_cf, rlc_cw, sigma_qcw, & ! input
 ipph, ioverlap, & ! input
 pm%cldrow, shj, shtj, pm%clwrow, pm%cicrow, &
                         unotnd, pressg, pm%iseedrow, &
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
                                    il1, il2, ilg, ilev, lev, &
                                    nxloc, ipph_re)

#endif


  !=======================================================================
  !     * interpolate radiative ozone to model levels every radiation step.
  !
  if (lcsw .or. lclw) then
    call ozon15(ozphs,oztop,pm%ozrow,pressg,shtj,shj, &
                    levoz,lev,il1,il2,ilg,ioztyp)
    !
#if defined (explvol)
      if (ivtau == 2) then
!=======================================================================
!     * interpolate ethz stratospheric aerosols to model levels every
!     * radiation step.
!
         call int_vert_strat_aerosol_eth(sw_ext_sa, & ! output
                                    sw_ssa_sa, &
                                    sw_g_sa, &
                                    lw_abs_sa, &
                                    pm%w055_vtau_sa_rol, &
                                    pm%w110_vtau_sa_rol, &
                                    pm%w055_ext_gcm_sa_rol, &
                                    pm%w110_ext_gcm_sa_rol, &
                                    pm%sw_ext_sa_row, & ! input
                                    pm%sw_ssa_sa_row, &
                                    pm%sw_g_sa_row, &
                                    pm%lw_ext_sa_row, &
                                    pm%lw_ssa_sa_row, &
                                    pm%w055_ext_sa_row, &
                                    pm%w110_ext_sa_row, &
                                    pm%pressure_sa_row, &
                                    shtj, &
                                    shj, &
                                    dz, &
                                    pm%troprow, &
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

#if defined (mamchem)
#ifndef mam
!
!       * abort because of inconsistent mam update directives !! !
!
        call xit('PHYSICI',-30)
#endif
#endif
#if (defined(use_mcica) || defined(use_cosp))

#if (defined(xtrals))
! compute the 3d cloud microphysical properties
      call cloud_props_3d(pm%rliqrol,pm%ricerol,pm%cliqrol, & ! output
 pm%cicerol,pm%rlncrol, &
                     clw_sub, cic_sub, rel_sub, & ! input
 rei_sub, cldcdd, &
                     cldwatmin, ilg, il1, il2, ilev, &
                     nxloc)

! compute the cloud top effective radius for liquid and ice clouds

      call cloud_top_props(pm%reliqrol,pm%reicerol,pm%cldliqrol, & ! output
 pm%cldicerol,pm%ctlncrol, &
                      pm%cllncrol, &
                      clw_sub, cic_sub, rel_sub, & ! input
 rei_sub, cldcdd, dz, &
                      cldwatmin, ilg, il1, il2, ilev, &
                      nxloc)
#endif
#if defined (use_mcica)
      call total_cld_frac2(pm%cldtrol,pm%cldorol,pm%clwtrol,pm%cictrol, & ! output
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
         pm%cldorol(il)=pm%cldtrol(il)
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
      co2rox(il1:il2,1:ilev) = xrow(il1:il2,2:ilev+1,ico2)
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
    !
    !     * updating tfrow to be consistent with modified throw.
    !
    call thcal4 (throwx,tfrow,unotnd,pm%gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
#if defined (pla)
#if defined (pfrc)
#if defined (amradfrc)
      aerin(:,:,1)=pm%amldfrow
      aerin(:,:,2)=pm%reamfrow
      aerin(:,:,3)=pm%veamfrow
      aerin(:,:,4)=pm%fr1frow
      aerin(:,:,5)=pm%fr2frow
#else
      aerin(:,:,1)=pm%amldrow
      aerin(:,:,2)=pm%reamrow
      aerin(:,:,3)=pm%veamrow
      aerin(:,:,4)=pm%fr1row
      aerin(:,:,5)=pm%fr2row
#endif
#if defined (ssradfrc)
      aerin(:,:,6)=pm%ssldfrow
      aerin(:,:,7)=pm%ressfrow
      aerin(:,:,8)=pm%vessfrow
#else
      aerin(:,:,6)=pm%ssldrow
      aerin(:,:,7)=pm%ressrow
      aerin(:,:,8)=pm%vessrow
#endif
#if defined (dsradfrc)
      aerin(:,:,9)=pm%dsldfrow
      aerin(:,:,10)=pm%redsfrow
      aerin(:,:,11)=pm%vedsfrow
#else
      aerin(:,:,9)=pm%dsldrow
      aerin(:,:,10)=pm%redsrow
      aerin(:,:,11)=pm%vedsrow
#endif
#if defined (bcradfrc)
      aerin(:,:,12)=pm%bcldfrow
      aerin(:,:,13)=pm%rebcfrow
      aerin(:,:,14)=pm%vebcfrow
#else
      aerin(:,:,12)=pm%bcldrow
      aerin(:,:,13)=pm%rebcrow
      aerin(:,:,14)=pm%vebcrow
#endif
#if defined (ocradfrc)
      aerin(:,:,15)=pm%ocldfrow
      aerin(:,:,16)=pm%reocfrow
      aerin(:,:,17)=pm%veocfrow
#else
      aerin(:,:,15)=pm%ocldrow
      aerin(:,:,16)=pm%reocrow
      aerin(:,:,17)=pm%veocrow
#endif
#else
      aerin(:,:,1)=pm%amldrow
      aerin(:,:,2)=pm%reamrow
      aerin(:,:,3)=pm%veamrow
      aerin(:,:,4)=pm%fr1row
      aerin(:,:,5)=pm%fr2row
      aerin(:,:,6)=pm%ssldrow
      aerin(:,:,7)=pm%ressrow
      aerin(:,:,8)=pm%vessrow
      aerin(:,:,9)=pm%dsldrow
      aerin(:,:,10)=pm%redsrow
      aerin(:,:,11)=pm%vedsrow
      aerin(:,:,12)=pm%bcldrow
      aerin(:,:,13)=pm%rebcrow
      aerin(:,:,14)=pm%vebcrow
      aerin(:,:,15)=pm%ocldrow
      aerin(:,:,16)=pm%reocrow
      aerin(:,:,17)=pm%veocrow
#endif
#else
      aerin(:,:,1)=xrow(:,2:ilev+1,iso4)
      aerin(:,:,2)=xrow(:,2:ilev+1,issa)
      aerin(:,:,3)=xrow(:,2:ilev+1,issc)
      aerin(:,:,4)=xrow(:,2:ilev+1,idua)
      aerin(:,:,5)=xrow(:,2:ilev+1,iduc)
      aerin(:,:,6)=xrow(:,2:ilev+1,ibco)
      aerin(:,:,7)=xrow(:,2:ilev+1,ibcy)
      aerin(:,:,8)=xrow(:,2:ilev+1,ioco)
      aerin(:,:,9)=xrow(:,2:ilev+1,iocy)
#endif
    itilerad=1
    if (itilerad==0)    call xit('PHYSICI',-15)
    call raddriv10(pm%hrsrow, pm%hrlrow, pm%hrscrow, pm%hrlcrow, &
                     hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row, &
                     hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow, &
                     pm%fsaurol,pm%fsadrol,pm%flaurol,pm%fladrol, &
                     pm%fscurol,pm%fscdrol,pm%flcurol,pm%flcdrol, &
                     pm%fsgrol, pm%fsdrol, pm%fsfrol, pm%fsvrol, pm%fsirol, &
                     pm%fdlrol, pm%flgrol, pm%fdlcrol, pm%csbrol, pm%clbrol, &
                     pm%fsrrol, pm%fsrcrol, pm%olrrol, pm%olrcrol, &
                     pm%parrol, pm%csdrol, pm%csfrol, pm%fslorol, &
                     pm%fsamrol, pm%flamrol, pm%fsorol, &
                     pm%fsdbrol, pm%fsfbrol, pm%csdbrol, pm%csfbrol, pm%fssbrol, &
                     pm%fsscbrol,pm%wrkarol,pm%wrkbrol, &
                     pm%fsgrot, pm%fsdrot, pm%fsfrot, pm%fsvrot, pm%fsirot, &
                     pm%fdlrot, pm%flgrot, pm%fdlcrot, pm%csbrot, pm%clbrot, &
                     pm%parrot, pm%csdrot, pm%csfrot, &
                     pm%fsdbrot, pm%fsfbrot, pm%csdbrot, pm%csfbrot, pm%fssbrot, &
                     pm%fsscbrot,pm%tbndrol,pm%ea55rol, &
                     shtj, tfrow, shj, dshj, dz, unotnd, ozphs(1,2), &
                     qc, co2rox, ch4rox, n2orox, &
                     f11rox, f12rox, f113rox, f114rox, &
                     ccld, rhc, anu, eta, aerin, idimr, ipam, &
                     pm%exb1rol,pm%exb2rol,pm%exb3rol,pm%exb4rol,pm%exb5rol,pm%exbtrol, &
                     pm%odb1rol,pm%odb2rol,pm%odb3rol,pm%odb4rol,pm%odb5rol,pm%odbtrol,pm%odbvrol, &
                     pm%ofb1rol,pm%ofb2rol,pm%ofb3rol,pm%ofb4rol,pm%ofb5rol,pm%ofbtrol, &
                     pm%abb1rol,pm%abb2rol,pm%abb3rol,pm%abb4rol,pm%abb5rol,pm%abbtrol, &
                     pm%exs1rol,pm%exs2rol,pm%exs3rol,pm%exs4rol,pm%exs5rol,pm%exstrol, &
                     pm%ods1rol,pm%ods2rol,pm%ods3rol,pm%ods4rol,pm%ods5rol,pm%odstrol,pm%odsvrol, &
                     pm%ofs1rol,pm%ofs2rol,pm%ofs3rol,pm%ofs4rol,pm%ofs5rol,pm%ofstrol, &
                     pm%abs1rol,pm%abs2rol,pm%abs3rol,pm%abs4rol,pm%abs5rol,pm%abstrol, &
                     isvaod,imam, &
                     pm%salbrol, pm%csalrol, pressg, pm%gtrow, oztop, cszrow, &
                     solv, iexplvol, ivtau, pm%vtaurow, pm%troprow, &
                     sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa, &
                     pm%emisrow, pm%cldtrol, radj, wcdw, &
                     rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                     pm%salbrot, pm%csalrot, pm%emisrot, pm%gtrot, pm%farerot, &
                     colnum_sw, colnum_lw, max_sam, pm%iseedrow, &
                     lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
                     solar_c, cldwatmin, ivers, jlat, kount, &
                     mcica, iradforce, irad_flux_profs, iactive_rt, &
                     itilerad, switch_solar_refraction, switch_zero_thermal_source)
    !
#if defined (use_cosp)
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
 hrow(1,2), & ! relative humidity
 unotnd, & ! temperature consistent with radiation
 ozphs(1,2), & ! ozone
 shj, &
                         shtj, &
                         cldcdd, & ! liquid cloud droplet number concentration
 pm%phisrow, & ! geopotential height of surface
 pressg, & ! surface pressure ! 2d input
 cszrow, & ! cosine of solar zenith angle
 pm%gtrow, & ! surface temperature
 pm%farerot(:,iowat), & ! open ocean fraction
 pm%emisrow, & ! surface emissivity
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
               pm%rmixrow(il,k) = pm%rmixrow(il,k)+rmixrol(il,k)*savecosp
               pm%smixrow(il,k) = pm%smixrow(il,k)+smixrol(il,k)*savecosp
               pm%rrefrow(il,k) = pm%rrefrow(il,k)+rrefrol(il,k)*savecosp
               pm%srefrow(il,k) = pm%srefrow(il,k)+srefrol(il,k)*savecosp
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
        hrslte(il,l)=pm%hrsrow(il,l)
        hrllte(il,l)=pm%hrlrow(il,l)
      end do
      end do
!
!     * updating tfrow to be consistent with modified throw.
!
      call thcal4 (throwx,tfrow,unotnd,pm%gtrow, &
              shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
!
      call mamrad4(pm%hrsrow, pm%hrlrow, &
              hrsh2orow, hrso3row, hrsco2row, hrso2row, &
              hrlh2orow, hrlo3row, hrlco2row, hrlch4row, hrln2orow, &
              unotnd, cszrow, &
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
        pm%fsanrol(il) = dshj(il,1) * (pm%hrsrow(il,1)-hrslte(il,1))
        pm%flanrol(il) = dshj(il,1) * (pm%hrlrow(il,1)-hrllte(il,1))
      end do
!
!     * process remaining levels and accumulate sigma vertical integrals.
!
      do l=2,ilev
      do il=il1,il2
        pm%fsanrol(il) = pm%fsanrol(il)+dshj(il,l)*(pm%hrsrow(il,l)-hrslte(il,l))
        pm%flanrol(il) = pm%flanrol(il)+dshj(il,l)*(pm%hrlrow(il,l)-hrllte(il,l))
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
        pm%fsanrol(il) = 0.
        pm%flanrol(il) = 0.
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
                             + pm%rdtrom_r(il1:il2,1:ilev,nrf)
            call thcal4 (throw_r, tfrow_r, wrk_r, pm%gtrow, &
                    shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
          else
            call thcal4 (throw_r, tfrow_r, unotnd, pm%gtrow, &
                    shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
          end if

          !--- get ghg concentrations for this scenario type
          call ghg_scenario3(rf_scenario,nrf,curr_ghg,nghg)
!
          do l=1,ilev+1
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
          !--- convert these ghg concentrations to mixing ratios
          if (trim(adjustl(rf_scenario))=='AERORF') then
             call set_mmr(co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                     f12_ppm, f113_ppm, f114_ppm)
          else
             call set_mmr(co2_ppm_t, ch4_ppm_t, n2o_ppm_t, f11_ppm_t, &
                     f12_ppm_t, f113_ppm_t, f114_ppm_t)
          end if
!
!         * fill the ghg rox variables with mass mixing ratios from the
!         * /tracer/ common block. this is a temporary kludge to get 3d
!         * values of ghg variables into the radiation. once the radiation
!         * has been tested and the need for advected co2 etc arises, some
!         * or all of these arrays need to be converted to tracers.
!
          co2rox (1:ilg,1:ilev) = rmco2
          ch4rox (1:ilg,1:ilev) = rmch4
          n2orox (1:ilg,1:ilev) = rmn2o
          f11rox (1:ilg,1:ilev) = rmf11
          f12rox (1:ilg,1:ilev) = rmf12
          f113rox(1:ilg,1:ilev) = rmf113
          f114rox(1:ilg,1:ilev) = rmf114

          !--- parrol (photosynthetic active radiation) is assigned in raddriv6
          !--- and gets carried between calls to physics via pack/unpack but is
          !--- zeroed each time it goes into raddriv5 and it does not appear
          !--- to be used else where in the code. use a temp variable parrol_r
          !--- for this call just to be safe.

          iactive_rt = 0
#ifndef pla
          aerin(:,:,1)=xrso4_r(:,2:ilev+1)
          aerin(:,:,2)=xrssa_r(:,2:ilev+1)
          aerin(:,:,3)=xrssc_r(:,2:ilev+1)
          aerin(:,:,4)=xrdua_r(:,2:ilev+1)
          aerin(:,:,5)=xrduc_r(:,2:ilev+1)
          aerin(:,:,6)=xrbco_r(:,2:ilev+1)
          aerin(:,:,7)=xrbcy_r(:,2:ilev+1)
          aerin(:,:,8)=xroco_r(:,2:ilev+1)
          aerin(:,:,9)=xrocy_r(:,2:ilev+1)
#else
#ifdef pam
      if (nint(rmso4i)==1 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=pm%amldrow
        aerin(:,:,2)=pm%reamrow
        aerin(:,:,3)=pm%veamrow
        aerin(:,:,4)=pm%fr1row
        aerin(:,:,5)=pm%fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=pm%reamrow
        aerin(:,:,3)=pm%veamrow
        aerin(:,:,4)=pm%fr1row
        aerin(:,:,5)=pm%fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=pm%sulirow
        aerin(:,:,2)=pm%rsuirow
        aerin(:,:,3)=pm%vsuirow
        aerin(:,:,4)=pm%f1surow
        aerin(:,:,5)=pm%f2surow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=pm%bclirow
        aerin(:,:,2)=pm%rbcirow
        aerin(:,:,3)=pm%vbcirow
        aerin(:,:,4)=pm%f1bcrow
        aerin(:,:,5)=pm%f2bcrow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=pm%oclirow
        aerin(:,:,2)=pm%rocirow
        aerin(:,:,3)=pm%vocirow
        aerin(:,:,4)=pm%f1ocrow
        aerin(:,:,5)=pm%f2ocrow
      else
        call xit('PHYSICI',-41)
      end if
      aerin(:,:,6)=pm%ssldrow*rmss
      aerin(:,:,7)=pm%ressrow*rmss
      aerin(:,:,8)=pm%vessrow*rmss
      aerin(:,:,9)=pm%dsldrow*rmdu
      aerin(:,:,10)=pm%redsrow*rmdu
      aerin(:,:,11)=pm%vedsrow*rmdu
      aerin(:,:,12)=pm%bcldrow*rmbc
      aerin(:,:,13)=pm%rebcrow*rmbc
      aerin(:,:,14)=pm%vebcrow*rmbc
      aerin(:,:,15)=pm%ocldrow*rmoc
      aerin(:,:,16)=pm%reocrow*rmoc
      aerin(:,:,17)=pm%veocrow*rmoc
#else
      if (nint(rmso4i)==1 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=pm%amldfrow
        aerin(:,:,2)=pm%reamfrow
        aerin(:,:,3)=pm%veamfrow
        aerin(:,:,4)=pm%fr1frow
        aerin(:,:,5)=pm%fr2frow
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=pm%reamfrow
        aerin(:,:,3)=pm%veamfrow
        aerin(:,:,4)=pm%fr1frow
        aerin(:,:,5)=pm%fr2frow
      else
        call xit('PHYSICI',-42)
      end if
      aerin(:,:,6)=pm%ssldfrow*rmss
      aerin(:,:,7)=pm%ressfrow*rmss
      aerin(:,:,8)=pm%vessfrow*rmss
      aerin(:,:,9)=pm%dsldfrow*rmdu
      aerin(:,:,10)=pm%redsfrow*rmdu
      aerin(:,:,11)=pm%vedsfrow*rmdu
      aerin(:,:,12)=pm%bcldfrow*rmbc
      aerin(:,:,13)=pm%rebcfrow*rmbc
      aerin(:,:,14)=pm%vebcfrow*rmbc
      aerin(:,:,15)=pm%ocldfrow*rmoc
      aerin(:,:,16)=pm%reocfrow*rmoc
      aerin(:,:,17)=pm%veocfrow*rmoc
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

             vtaurow_r(:)        = pm%vtaurow(:)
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

          call raddriv10(pm%hrsrow_r(1,1,nrf), pm%hrlrow_r(1,1,nrf), &
                    pm%hrscrow_r(1,1,nrf), pm%hrlcrow_r(1,1,nrf), &
               hrsh2orow_r, hrso3row_r, hrsco2row_r, &
               hrso2row_r,  hrsch4row_r, &
               hrlh2orow_r, hrlo3row_r, hrlco2row_r, &
               hrlch4row_r, hrln2orow_r, &
  pm%fsaurol_r(1,1,nrf),pm%fsadrol_r(1,1,nrf),pm%flaurol_r(1,1,nrf), &
  pm%fladrol_r(1,1,nrf),pm%fscurol_r(1,1,nrf),pm%fscdrol_r(1,1,nrf), &
  pm%flcurol_r(1,1,nrf),pm%flcdrol_r(1,1,nrf), &
               pm%fsgrol_r(1,nrf),fsdrol_r,fsfrol_r,fsvrol_r, &
               fsirol_r, &
               pm%fdlrol_r(1,nrf), pm%flgrol_r(1,nrf), pm%fdlcrol_r(1,nrf), &
               pm%csbrol_r(1,nrf), pm%clbrol_r(1,nrf), &
               pm%fsrrol_r(1,nrf), pm%fsrcrol_r(1,nrf), pm%olrrol_r(1,nrf), &
               pm%olrcrol_r(1,nrf), &
               parrol_r, csdrol_r, csfrol_r, pm%fslorol_r(1,nrf), &
               fsamrol_r, &
               flamrol_r, pm%fsorol_r(1,nrf), &
               fsdbrol_r, fsfbrol_r, csdbrol_r, csfbrol_r, &
               fssbrol_r, fsscbrol_r, wrkarol_r, wrkbrol_r, &
               pm%fsgrot_r(1,1,nrf), fsdrot_r, fsfrot_r, fsvrot_r, &
               fsirot_r, fdlrot_r, pm%flgrot_r(1,1,nrf), fdlcrot_r, &
               pm%csbrot_r(1,1,nrf), pm%clbrot_r(1,1,nrf), &
               parrot_r, csdrot_r, csfrot_r, &
               fsdbrot_r, fsfbrot_r, csdbrot_r, csfbrot_r, &
               fssbrot_r, fsscbrot_r, tbndrol_r, ea55rol_r, &
               shtj,tfrow_r, shj,dshj,dz,throw_r(1,2), ozphs(1,2), &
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
            pm%salbrol, pm%csalrol, pressg, pm%gtrow, oztop, cszrow, &
               solv, iexplvol, ivtau, vtaurow_r, pm%troprow, &
               sw_ext_sa_r, sw_ssa_sa_r, sw_g_sa_r, lw_abs_sa_r, &
               pm%emisrow, pm%cldtrol, radj, wcdw, &
               rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
               pm%salbrot, pm%csalrot, pm%emisrot, pm%gtrot, pm%farerot, &
            colnum_sw, colnum_lw, max_sam, pm%iseedrow, &
               lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
            solar_c_t, cldwatmin, ivers, jlat, kount, &
            mcica, iradforce, irad_flux_profs, iactive_rt, &
            itilerad, switch_solar_refraction, switch_zero_thermal_source)

          do il=il1,il2
            !--- assign "ROL_R" variables as needed.
            fssfact           = max((fsvrol_r(il)+fsirol_r(il)), zero)
            pm%fssrol_r(il,nrf)  = fssfact
            csdf              = csdrol_r(il) + csfrol_r(il)
            pm%fsscrol_r(il,nrf) = max(csdf, zero)
          end do  ! il

        end do

        !--- reset threadprivate common block radcon_t with control values
        !--- this is done for safety purposes in case these values are
        !--- used between here and the next timestep call to the physics
        !--- (say for mamrad !).

        solar_c_t=solar_c
        co2_ppm_t=co2_ppm
        ch4_ppm_t=ch4_ppm
        n2o_ppm_t=n2o_ppm
        f11_ppm_t=f11_ppm
        f12_ppm_t=f12_ppm
        f113_ppm_t=f113_ppm
        f114_ppm_t=f114_ppm

        !--- convert control values to mixing ratios
        call set_mmr(co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                f113_ppm, f114_ppm)
#endif
  end if

  !
  !     * compute the cloud optical thickness at 550 nm.  to be used to compute the
  !       ocean albedo, aka the wrkb field.
  !

#if defined (use_mcica)
      call compute_cld_tau(pm%wrkbrol, pm%cldarol, & ! output
 clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
 pm%wrkarol,cldwatmin, ilg, il1, il2, ilev, &
                      nxloc, nbs)

       pm%cldarow(il)= pm%cldarow(il) + pm%cldarol(il) * saverad
#endif

  !
  !     * accumulate other radiation diagnostic fields.
  !
  cpograv=cpres/grav
  do il=il1,il2
    const      = cpograv*pressg(il)
    pm%fsorow(il)= pm%fsorow(il) + (max(pm%fsorol(il), zero)) * saverad
    pm%flamrow(il)= pm%flamrow(il) + pm%flamrol(il)*saverad
    pm%fsamrow(il)= pm%fsamrow(il) + pm%fsamrol(il)*saverad
    pm%flanrow(il)= pm%flanrow(il) + const*pm%flanrol(il)*saverad
    pm%fsanrow(il)= pm%fsanrow(il) + const*pm%fsanrol(il)*saverad
    pm%fslorow(il)= pm%fslorow(il) + pm%fslorol(il)*saverad
    fsgfact    = max(pm%fsgrol(il), zero)
    pm%fsgrow(il) = pm%fsgrow(il) + fsgfact*saverad
    !
    !       * the input solar radiation is stored in "OFSG" for the
    !       * purposes of the coupled ocean model.
    !
    pm%ofsgrol(il)= pm%ofsgrol(il)+ fsgfact*savebeg
    pm%fsgirol(il)= pm%fsgirol(il)+ pm%fsgrot(il,iosic)*savebeg
    pm%fsgorol(il)= pm%fsgorol(il)+ pm%fsgrot(il,iowat)*savebeg
    pm%fsdrow(il) = pm%fsdrow(il) + (max(pm%fsdrol(il), zero)) * saverad
    pm%fsvrow(il) = pm%fsvrow(il) + (max(pm%fsvrol(il), zero)) * saverad
    fssfact    = max((pm%fsvrol(il)+pm%fsirol(il)), zero)
    pm%fssrow(il) = pm%fssrow(il) + fssfact * saverad
    pm%fdlrow(il) = pm%fdlrow(il) + pm%fdlrol(il) * saverad
    pm%flgrow(il) = pm%flgrow(il)  + pm%flgrol(il)  * saverad
    pm%cldtrow(il)= pm%cldtrow(il) + pm%cldtrol(il) * saverad
    pm%cldorow(il)= pm%cldorow(il) + pm%cldorol(il) * saverad
    pm%clwtrow(il)= pm%clwtrow(il) + pm%clwtrol(il) * saverad
    pm%cictrow(il)= pm%cictrow(il) + pm%cictrol(il) * saverad
    pm%fsrrow(il) = pm%fsrrow (il) + (max(pm%fsrrol (il), zero)) * saverad
    pm%fsrcrow(il)= pm%fsrcrow(il) + (max(pm%fsrcrol(il), zero)) * saverad
    pm%olrrow(il) = pm%olrrow (il) + pm%olrrol(il)  * saverad
    pm%olrcrow(il)= pm%olrcrow(il) + pm%olrcrol(il) * saverad
    fsgcfact   = max(pm%csbrol(il), zero)
    csdf       = pm%csdrol (il) + pm%csfrol(il)
    pm%fsgcrow(il)= pm%fsgcrow(il) + fsgcfact * saverad
    pm%flgcrow(il)= pm%flgcrow(il) + pm%clbrol(il) * saverad
    pm%fsscrow(il)= pm%fsscrow(il) + (max(csdf, zero))       * saverad
    pm%fsdcrow(il)= pm%fsdcrow(il) + (max(pm%csdrol(il), zero)) * saverad
    pm%fdlcrow(il)= pm%fdlcrow(il) + pm%fdlcrol(il) * saverad
    !
    pm%cldt3hrow(il)=pm%cldt3hrow(il) + pm%cldtrol(il)*save3hr
    pm%fdl3hrow (il)=pm%fdl3hrow (il) + pm%fdlrol (il)*save3hr
    pm%fdlc3hrow(il)=pm%fdlc3hrow(il) + pm%fdlcrol(il)*save3hr
    pm%flg3hrow (il)=pm%flg3hrow (il) + pm%flgrol (il)*save3hr
    pm%fss3hrow (il)=pm%fss3hrow (il) + fssfact    *save3hr
    pm%fssc3hrow(il)=pm%fssc3hrow(il) + (max(csdf, zero))      * save3hr
    pm%fsd3hrow (il)=pm%fsd3hrow (il) + (max(pm%fsdrol(il), zero))* save3hr
    pm%fsg3hrow (il)=pm%fsg3hrow (il) + fsgfact    *save3hr
    pm%fsgc3hrow(il)=pm%fsgc3hrow(il) + fsgcfact   *save3hr

    pm%olr3hrow(il)  = pm%olr3hrow (il)  + pm%olrrol(il)*save3hr
    pm%fsr3hrow(il)  = pm%fsr3hrow (il) &
                        + (max(pm%fsrrol (il), zero))*save3hr
    pm%olrc3hrow(il) = pm%olrc3hrow (il) + pm%olrcrol(il) * save3hr
    pm%fsrc3hrow(il) = pm%fsrc3hrow(il) &
                        + (max(pm%fsrcrol(il), zero))*save3hr
    pm%fso3hrow(il)  = pm%fso3hrow(il) + (max(pm%fsorol(il), zero)) * save3hr
    pm%clwt3hrow(il) = pm%clwt3hrow(il) + pm%clwtrol(il) * save3hr
    pm%cict3hrow(il) = pm%cict3hrow(il) + pm%cictrol(il) * save3hr

    pm%fssrol (il)    = fssfact
    pm%fsscrol(il)    = max(csdf, zero)
    pm%fsgcrol(il)    = fsgcfact

    pm%baltrol(il)    = max(pm%fsorol(il)-pm%fsrrol(il)-pm%olrrol(il), zero)

  end do

#if defined(rad_flux_profs)
! accumulate radiative flux profiles
      do l = 1, ilev+2
         do il = il1, il2
            pm%fsaurow(il,l) = pm%fsaurow(il,l) + pm%fsaurol(il,l)*saverad
            pm%fsadrow(il,l) = pm%fsadrow(il,l) + pm%fsadrol(il,l)*saverad
            pm%flaurow(il,l) = pm%flaurow(il,l) + pm%flaurol(il,l)*saverad
            pm%fladrow(il,l) = pm%fladrow(il,l) + pm%fladrol(il,l)*saverad
            pm%fscurow(il,l) = pm%fscurow(il,l) + pm%fscurol(il,l)*saverad
            pm%fscdrow(il,l) = pm%fscdrow(il,l) + pm%fscdrol(il,l)*saverad
            pm%flcurow(il,l) = pm%flcurow(il,l) + pm%flcurol(il,l)*saverad
            pm%flcdrow(il,l) = pm%flcdrow(il,l) + pm%flcdrol(il,l)*saverad
         end do ! il
      end do ! l
#endif

#if defined (explvol)
      if (ivtau == 2) then
         do il = il1, il2
            pm%w055_vtau_sa_row(il) = pm%w055_vtau_sa_row(il) &
                            + pm%w055_vtau_sa_rol(il)*saverad
            pm%w110_vtau_sa_row(il) = pm%w110_vtau_sa_row(il) &
                            + pm%w110_vtau_sa_rol(il)*saverad
         end do ! il

         do l = 1, ilev
          do il = il1, il2
            pm%w055_ext_gcm_sa_row(il,l) = pm%w055_ext_gcm_sa_row(il,l) &
                                + pm%w055_ext_gcm_sa_rol(il,l)*saverad
            pm%w110_ext_gcm_sa_row(il,l) = pm%w110_ext_gcm_sa_row(il,l) &
                                + pm%w110_ext_gcm_sa_rol(il,l)*saverad
          end do ! il
         end do ! l
       end if
#endif

#if defined (aodpth)
        do il=il1,il2
            pm%exb1row(il) = pm%exb1row(il) + pm%exb1rol(il)*saverad
            pm%exb2row(il) = pm%exb2row(il) + pm%exb2rol(il)*saverad
            pm%exb3row(il) = pm%exb3row(il) + pm%exb3rol(il)*saverad
            pm%exb4row(il) = pm%exb4row(il) + pm%exb4rol(il)*saverad
            pm%exb5row(il) = pm%exb5row(il) + pm%exb5rol(il)*saverad
            pm%exbtrow(il) = pm%exbtrow(il) + pm%exbtrol(il)*saverad
            pm%odb1row(il) = pm%odb1row(il) + pm%odb1rol(il)*saverad
            pm%odb2row(il) = pm%odb2row(il) + pm%odb2rol(il)*saverad
            pm%odb3row(il) = pm%odb3row(il) + pm%odb3rol(il)*saverad
            pm%odb4row(il) = pm%odb4row(il) + pm%odb4rol(il)*saverad
            pm%odb5row(il) = pm%odb5row(il) + pm%odb5rol(il)*saverad
            pm%odbtrow(il) = pm%odbtrow(il) + pm%odbtrol(il)*saverad
            pm%odbvrow(il) = pm%odbvrow(il) + pm%odbvrol(il)*saverad
            pm%ofb1row(il) = pm%ofb1row(il) + pm%ofb1rol(il)*saverad
            pm%ofb2row(il) = pm%ofb2row(il) + pm%ofb2rol(il)*saverad
            pm%ofb3row(il) = pm%ofb3row(il) + pm%ofb3rol(il)*saverad
            pm%ofb4row(il) = pm%ofb4row(il) + pm%ofb4rol(il)*saverad
            pm%ofb5row(il) = pm%ofb5row(il) + pm%ofb5rol(il)*saverad
            pm%ofbtrow(il) = pm%ofbtrow(il) + pm%ofbtrol(il)*saverad
            pm%abb1row(il) = pm%abb1row(il) + pm%abb1rol(il)*saverad
            pm%abb2row(il) = pm%abb2row(il) + pm%abb2rol(il)*saverad
            pm%abb3row(il) = pm%abb3row(il) + pm%abb3rol(il)*saverad
            pm%abb4row(il) = pm%abb4row(il) + pm%abb4rol(il)*saverad
            pm%abb5row(il) = pm%abb5row(il) + pm%abb5rol(il)*saverad
            pm%abbtrow(il) = pm%abbtrow(il) + pm%abbtrol(il)*saverad
!
            pm%exs1row(il) = pm%exs1row(il) + pm%exs1rol(il)*saverad
            pm%exs2row(il) = pm%exs2row(il) + pm%exs2rol(il)*saverad
            pm%exs3row(il) = pm%exs3row(il) + pm%exs3rol(il)*saverad
            pm%exs4row(il) = pm%exs4row(il) + pm%exs4rol(il)*saverad
            pm%exs5row(il) = pm%exs5row(il) + pm%exs5rol(il)*saverad
            pm%exstrow(il) = pm%exstrow(il) + pm%exstrol(il)*saverad
            pm%ods1row(il) = pm%ods1row(il) + pm%ods1rol(il)*saverad
            pm%ods2row(il) = pm%ods2row(il) + pm%ods2rol(il)*saverad
            pm%ods3row(il) = pm%ods3row(il) + pm%ods3rol(il)*saverad
            pm%ods4row(il) = pm%ods4row(il) + pm%ods4rol(il)*saverad
            pm%ods5row(il) = pm%ods5row(il) + pm%ods5rol(il)*saverad
            pm%odstrow(il) = pm%odstrow(il) + pm%odstrol(il)*saverad
            pm%odsvrow(il) = pm%odsvrow(il) + pm%odsvrol(il)*saverad
            pm%ofs1row(il) = pm%ofs1row(il) + pm%ofs1rol(il)*saverad
            pm%ofs2row(il) = pm%ofs2row(il) + pm%ofs2rol(il)*saverad
            pm%ofs3row(il) = pm%ofs3row(il) + pm%ofs3rol(il)*saverad
            pm%ofs4row(il) = pm%ofs4row(il) + pm%ofs4rol(il)*saverad
            pm%ofs5row(il) = pm%ofs5row(il) + pm%ofs5rol(il)*saverad
            pm%ofstrow(il) = pm%ofstrow(il) + pm%ofstrol(il)*saverad
            pm%abs1row(il) = pm%abs1row(il) + pm%abs1rol(il)*saverad
            pm%abs2row(il) = pm%abs2row(il) + pm%abs2rol(il)*saverad
            pm%abs3row(il) = pm%abs3row(il) + pm%abs3rol(il)*saverad
            pm%abs4row(il) = pm%abs4row(il) + pm%abs4rol(il)*saverad
            pm%abs5row(il) = pm%abs5row(il) + pm%abs5rol(il)*saverad
            pm%abstrow(il) = pm%abstrow(il) + pm%abstrol(il)*saverad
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
      ttg(il,l) = ttg(il,l) + pm%hrsrow(il,l) + pm%hrlrow(il,l)
      pm%tbndrow(il,l) = pm%tbndrow(il,l) + pm%tbndrol(il,l)*saverad
      pm%ea55row(il,l) = pm%ea55row(il,l) + pm%ea55rol(il,l)*saverad
#if (defined (tprhsc) || defined (radforce))
            pm%ttpsrow(il,l) = pm%ttpsrow(il,l)+pm%hrsrow(il,l)*saverad
            pm%ttplrow(il,l) = pm%ttplrow(il,l)+pm%hrlrow(il,l)*saverad
            pm%ttscrow(il,l) = pm%ttscrow(il,l)+pm%hrscrow(il,l)*saverad
            pm%ttlcrow(il,l) = pm%ttlcrow(il,l)+pm%hrlcrow(il,l)*saverad
#endif
      pm%ttpsrol(il,l) = pm%hrsrow(il,l)
      pm%ttplrol(il,l) = pm%hrlrow(il,l)
      pm%ttscrol(il,l) = pm%hrscrow(il,l)
      pm%ttlcrol(il,l) = pm%hrlcrow(il,l)
    end do
  end do ! loop 350
#if defined (radforce)
!
      if (rf_adj) then
        !--- adjusted radiative forcing
        do nrf=1,nrfp
          do il=il1,il2
            ll=max(pm%kthrol(il),1)
            !--- update t_*-t_o above the tropopause
            !--- note: stratosphere in levels 1:kthrol(il)
            pm%rdtrol_r(il,1:ll,nrf) = &
          (pm%hrsrow_r(il,1:ll,nrf) + pm%hrlrow_r(il,1:ll,nrf) &
         - pm%hrsrow  (il,1:ll)     - pm%hrlrow  (il,1:ll) ) * 2.0*delt
            !--- zero out t_* - t_o below the tropopause
            !--- troposphere in levels kthrol(il)+1:ilev
            ll=min(pm%kthrol(il)+1,ilev)
            pm%rdtrol_r(il,ll:ilev,nrf) = 0.0
          end do
        end do
      else
        !--- instantaneous radiative forcing
        !--- zero out array holding t_* - t_o
        pm%rdtrol_r(:,:,:)=0.0
      end if

      do nrf=1,nrfp
! accumulate radiative flux profiles from secondary radiation calls
         do l=1,ilev+2
          do il=il1,il2
            pm%fsaurow_r(il,l,nrf) = pm%fsaurow_r(il,l,nrf) &
                           + pm%fsaurol_r(il,l,nrf)*saverad
            pm%fsadrow_r(il,l,nrf) = pm%fsadrow_r(il,l,nrf) &
                           + pm%fsadrol_r(il,l,nrf)*saverad
            pm%flaurow_r(il,l,nrf) = pm%flaurow_r(il,l,nrf) &
                           + pm%flaurol_r(il,l,nrf)*saverad
            pm%fladrow_r(il,l,nrf) = pm%fladrow_r(il,l,nrf) &
                           + pm%fladrol_r(il,l,nrf)*saverad
            pm%fscurow_r(il,l,nrf) = pm%fscurow_r(il,l,nrf) &
                           + pm%fscurol_r(il,l,nrf)*saverad
            pm%fscdrow_r(il,l,nrf) = pm%fscdrow_r(il,l,nrf) &
                           + pm%fscdrol_r(il,l,nrf)*saverad
            pm%flcurow_r(il,l,nrf) = pm%flcurow_r(il,l,nrf) &
                           + pm%flcurol_r(il,l,nrf)*saverad
            pm%flcdrow_r(il,l,nrf) = pm%flcdrow_r(il,l,nrf) &
                           + pm%flcdrol_r(il,l,nrf)*saverad
          end do ! il
         end do ! l

        !--- accumulate delta t from secondary radiation calls
        do l=1,ilev
        do il=il1,il2
            !--- temperature anomaly
            pm%rdtrow_r(il,l,nrf) = pm%rdtrow_r(il,l,nrf) + &
                            pm%rdtrol_r(il,l,nrf) * saverad
        end do
        end do
      end do
#endif
#if (defined(xtrals) && (defined(use_cosp) || defined(use_mcica)))
      do il = il1, il2
         pm%reliqrow(il)  = pm%reliqrow(il) &
                  + (pm%reliqrol(il)*pm%cldliqrol(il))*saverad

         pm%reicerow(il)  = pm%reicerow(il) &
                  + (pm%reicerol(il)*pm%cldicerol(il))*saverad

         pm%ctlncrow(il)  = pm%ctlncrow(il) &
                  + (pm%ctlncrol(il)*pm%cldliqrol(il))*saverad

         pm%cllncrow(il)  = pm%cllncrow(il) &
                  + (pm%cllncrol(il)*pm%cldliqrol(il))*saverad

         pm%cldliqrow(il) = pm%cldliqrow(il) + pm%cldliqrol(il)*saverad
         pm%cldicerow(il) = pm%cldicerow(il) + pm%cldicerol(il)*saverad
      end do ! il

      do l = 1, ilev
         do il = il1, il2
            pm%rliqrow(il,l) = pm%rliqrow(il,l) &
                     + (pm%rliqrol(il,l)*pm%cliqrol(il,l))*saverad
            pm%ricerow(il,l) = pm%ricerow(il,l) &
                     + (pm%ricerol(il,l)*pm%cicerol(il,l))*saverad

            pm%rlncrow(il,l) = pm%rlncrow(il,l) &
                     + (pm%rlncrol(il,l)*pm%cliqrol(il,l))*saverad

            pm%cliqrow(il,l) = pm%cliqrow(il,l) + pm%cliqrol(il,l)*saverad
            pm%cicerow(il,l) = pm%cicerow(il,l) + pm%cicerol(il,l)*saverad
         end do ! il
      end do ! l
#endif
#if defined (agcm_ctem)
!
!     * take co2 concentration from the lowest atmosphere layer for
!     * passing it to class for use in phtsyn.
!
      co2_mwg = 44.011
      do il = il1, il2
#if defined decoupled_bgc_co2
!        for c4mip radiatively coupled simulation make land see pi co2
!        i.e. biogeochemistry is decoupled
         co2row(il)=284.317
#else
    co2row(il)=(air_mwg/co2_mwg)*xrow(il,ilev+1,ico2)*1.0e+06
         if (co2row(il)<=0.) then
           write(6,*)'IN PHYSICI.DK: IL,CO2ROW=',il,co2row(il)
           call xit('PHYSICI',-43)
         end if
#endif
      end do
#endif
  !=======================================================================
#if (defined(pla) && defined(pam))
!
!     * initializations of pam emission fields.
!
      docem1(il1:il2,:)=0.
      docem2(il1:il2,:)=0.
      docem3(il1:il2,:)=0.
      docem4(il1:il2,:)=0.
      dbcem1(il1:il2,:)=0.
      dbcem2(il1:il2,:)=0.
      dbcem3(il1:il2,:)=0.
      dbcem4(il1:il2,:)=0.
      dsuem1(il1:il2,:)=0.
      dsuem2(il1:il2,:)=0.
      dsuem3(il1:il2,:)=0.
      dsuem4(il1:il2,:)=0.
      ogpp  (il1:il2,:)=0.
#endif
  !     * perform land surface processes calculations.
  !       --------------------------------------------
  !
#if defined (agcm_ctem)
        ictemmod = 1
#else
        ictemmod = 0
#endif
  !
  !     * define critical threshold of sea-ice concentration above which
  !     * grid point is considered to be sea-ice.
  !
  sicn_crt=tiny(sicn_crt)
  !===================================================================
  !     * calculation of reference values.
  !
  !
  do i=il1,il2
    zrfmrow(i)=rgas*throw(i,lev)*(1.0+0.61*qrow(i,lev))* &
              (-log(sgj(i,ilev))/grav)
    zrfhrow(i)=rgas*throw(i,lev)*(1.0+0.61*qrow(i,lev))* &
              (-log(shj(i,ilev))/grav)
  end do
  !
  !     * important !: if running staggered, we have adopted the
  !     *             convention that the reference is the
  !     *             lowest momentum model level, and we
  !     *             interpolate t and q to this from the
  !     *             adjacent thermodynamic levels.
  !     *             this must be changed if we adopt
  !     *             another convention about reference level !! !! ! !
  !
  if (lstag) then
    !
    !       * staggered case.
    !       * set zref equal to zrfmrow and {uref,vref} to {urow,vrow}.
    !       * interpolate to get tref and qref.
    !
    do il=il1,il2
      zref(il)=zrfmrow(il)
    end do
    !
    call tqgcal (tref,qref,throw(1,2),qrow(1,2),sgj,shj, &
                     ilev,ilg,il1,il2)
    !
    do l=1,ilev
      do il=il1,il2
        uref(il,l)=urow  (il,l)
        vref(il,l)=vrow  (il,l)
      end do
    end do
  else
    !
    !       * unstaggered case, hence no interpolation required.
    !       * set reference values to actual incoming values.
    !
    do il=il1,il2
      zref(il)=zrfmrow(il)
    end do
    !
    do l=1,ilev
      do il=il1,il2
        tref(il,l)=throw (il,l+1)
        qref(il,l)=qrow  (il,l+1)
        uref(il,l)=urow  (il,l)
        vref(il,l)=vrow  (il,l)
      end do
    end do
  end if
  !
  !     * prepare slice of anemometer level temperature, humidity
  !     * and wind magnitude.
  !
  do i=il1,il2
    tsrow(i) = tref(i,ilev)/shxkj(i,ilev)
    qsrow(i) = qref(i,ilev)
    zspd (i) = sqrt(uref(i,ilev)**2 + vref(i,ilev)**2 + &
                     gustrol(i)**2)
  end do
  !
  !     * add l/w contribution to lim sensitivity field (slim).
  !
  do i=il1,il2
    if (pm%sicnrow(i)>0.) then
      pm%slimrol(i) = pm%slimrol(i) - 4.*sbc*pm%emisrot(i,iosic)* &
                       (pm%gtrot(i,iosic)**3)*savebeg
      pm%slimrlw(i) = pm%slimrlw(i) - 4.*sbc*pm%emisrot(i,iosic)* &
                       (pm%gtrot(i,iosic)**3)*savebeg
    end if
  end do
  !====================================================================
     call sfcproc2( hfsrol, hflrol, qfsrol,pm%tfxrow,  pm%qfxrow, &
                    hfsrot, cdmrot, qgrot, qfsrot,          &
                     qgrow,    cdh,    cdm, efrow, pm%gsnorow, &
                   pm%rof3hrol, pm%pcpn3hrow,                     &
                        fc,     fg,    fcs,    fgs,         &
                   sfctrow,sfcqrow,sfcurow,sfcvrow,sfchrow, &
                   pm%csalrol,pm%salbrol,pm%emisrow,pm%csalrot,pm%salbrot,pm%emisrot, &
                     pm%gtrot, pm%snorot,  pm%anrot,pm%rhonrot, pm%fnrot,  &
                     pm%tnrot,  pm%ttrot,  pm%tvrot, pm%wvlrot, pm%wvfrot,  pm%mvrot, &
                    pm%sicrow,  znrol,pm%sicnrow,  pm%gtrow,         &
                   pm%flndrow, pm%flkrrow, pm%flkurow, fwatrow,      &
                   pm%lrinrow, pm%lrimrow, pm%luinrow, pm%luimrow,      &
                   pm%hlakrow, pm%llakrow, pm%blakrow,               &
                   pm%ldmxrow, pm%lzicrow,                        &
#if defined (cslm)
                   pm%delurow, pm%dtmprow, pm%expwrow, pm%gredrow,      &
                   pm%nlklrow, pm%rhomrow, pm%t0lkrow, pm%tkelrow,      &
                   pm%tlakrow,                                 &
                   pm%flglrow, pm%fnlrow,  pm%fsglrow,               &
                   pm%hfclrow, pm%hfllrow, pm%hfslrow, pm%hmflrow,      &
                   pm%pilrow,  pm%qflrow,                         &
#endif
#if defined (flake)
                   pm%lshprow, pm%lticrow, pm%ltsnrow, &
                   pm%ltavrow, pm%ltwbrow, pm%ltmxrow, &
                   pm%lzsnrow, &
#endif
                  pm%algdvrot,pm%algdnrot,pm%algwvrot,pm%algwnrot, &
                      zsnm, pm%dzgrow,pm%porgrow,pm%fcaprow, &
                   pm%begirol,pm%begkrol,pm%beglrol,pm%begorol,pm%begrol, &
                   pm%bwgirol,pm%bwgkrol,pm%bwglrol,pm%bwgorol,pm%bwgrol, &
                   pm%qfslrol,pm%qfsorol, &
                   pm%rofrol, pm%rofrow, pm%roforol,pm%roforow, &
                   pm%slimrol,pm%slimrsh,pm%slimrlh, &
                   pm%qfnrol, pm%qfvfrol, &
                   pm%fsgvrow,pm%fsggrow,pm%flgvrow,pm%flggrow,pm%hfsvrow,pm%hfsgrow, &
                   pm%hmfvrow,pm%hmfnrow,pm%hfcnrow,pm%hfcvrow,pm%pivfrow,pm%pivlrow, &
                    pm%pinrow, pm%pigrow, pm%qfgrow, pm%qfnrow,pm%qfvlrow,pm%qfvfrow, &
                   pm%fsgnrow,pm%flgnrow,pm%hfsnrow,pm%rofvrow,pm%rofnrow,pm%rovgrow, &
                   pm%wtrvrow,pm%wtrnrow,pm%wtrgrow,pm%hflvrow,pm%hflnrow, &
                   pm%hflgrow,  pm%tgrot,pm%thlqrot,pm%thicrot, pm%wgfrow, pm%wglrow, &
                   pm%hfcgrow,pm%qfvgrow,pm%hmfgrow,pm%gflxrow, pm%petrow,  pm%garow, &
                   pm%rofsrow,pm%rofbrow,pm%wtabrow,pm%ilmorow,  pm%uerow, pm%hblrow, &
                   pm%fcanrot,pm%alvcrot,pm%alicrot,pm%lnz0rot,pm%lamxrot,pm%lamnrot, &
                   pm%cmasrot,pm%rootrot,pm%sandrot,pm%clayrot,pm%orgmrot, &
                   pm%dlzwrot,pm%porgrot, pm%thrrot, pm%thmrot,  pm%birot,pm%psisrot, &
                   pm%grksrot,pm%thrarot,pm%hcpsrot, pm%tcsrot,pm%thfcrot,pm%psiwrot, &
                   pm%thlwrot,pm%socirot,pm%zbtwrot,pm%isndrot,pm%igdrrot, &
                   throw (1,lev), uref  (1,ilev), vref (1,ilev), &
                      zspd,gustrol,co2row,dlonrow, &
                   bsfrac,smfrac,gtrowl,snorowl,fnrol, &
                    zspdso,zspdsbs,gtrowbs,ustarbs,cdml,cdmnl, &
                    fcanrow,lnz0row, &
                     tsrow,qsrow,  zref,zref, &
                    prerow,   rain,   snow,pm%dpthrot, pm%drnrot, &
                   pm%tbasrot,  pm%fnrow,pm%pcpnrow, pm%pcpnrol, smlt, &
                    pm%fsfrol, pm%fdlrol, pm%fsdrol, pm%fsvrol, pm%fsirol, &
                    pm%csdrol, pm%csfrol, pm%fsgrol, pm%flgrol, &
                    pm%fsfrot, pm%fdlrot, pm%fsdrot, pm%fsvrot, pm%fsirot, &
                    pm%csdrot, pm%csfrot, pm%fsgrot, pm%flgrot, &
                    pm%fvgrow, pm%fvnrow,pm%skygrow,pm%skynrow,pm%hsearol, &
                    cszrow, pressg, pm%gtarow,  pm%drrow,pm%cldarol, &
                   pm%tpndrot,pm%zpndrot, pm%tavrot, pm%qavrot,pm%wsnorot,pm%tsfsrot, &
                     pm%tgrow,pm%zpndrow,pm%tbasrow,  pm%anrow,  pm%tnrow,pm%rhonrow, &
                    pm%snorow,  pm%tvrow, pm%wvlrow, pm%wvfrow,  pm%ttrow, &
                     pm%mvrow,pm%wsnorow,pm%farerot,pm%fsdbrot,pm%fsfbrot,pm%fssbrot, &
                   pm%csdbrot,pm%csfbrot,pm%wrkarol,pm%wrkbrol, &
                      radj,   arearow, ilsl,     jl, &
                      jlat,    il1,    il2, &
                      delt,   iday,   mday,   incd,  kstart, &
                      kount,  gmt, &
                  savebeg, saverad, save3hr, ictemmod, sicn_crt, ksalb, &
                  pm%rmatcrot,  pm%rtctmrot,  pm%ailcrot,   pm%paicrot, &
                  pm%slaicrot,  pm%fcancrot,  pm%todfcrot, &
                  pm%ailcgrot,  pm%slairot, &
                  pm%cfcanrot,  pm%calvcrot,  pm%calicrot, &
                  pm%zolncrot,  pm%cmascrot, &
                  pm%co2cg1rot, pm%co2cg2rot, pm%co2cs1rot, pm%co2cs2rot, &
                  pm%cfluxcsrot,pm%cfluxcgrot, &
                  pm%tartl,    pm%fsnowrtl, pm%tcanortl,  pm%tcansrtl, &
                  pm%tbarrtl,  pm%tbarcrtl, pm%tbarcsrtl, pm%tbargrtl, &
                  pm%tbargsrtl,pm%thliqcrtl,pm%thliqgrtl, pm%thicecrtl, &
                  pm%ancsrtl,  pm%ancgrtl,  pm%rmlcsrtl,  pm%rmlcgrtl, &
                  pm%soilcrot, pm%litrcrot, pm%rootcrot,  pm%stemcrot, &
                  pm%gleafcrot,pm%bleafcrot,pm%fallhrot,  pm%posphrot, &
                  pm%leafsrot, pm%growtrot, pm%lastrrot,  pm%lastsrot, &
                  pm%thisylrot,pm%stemhrot, pm%roothrot,  pm%tempcrot, &
                  pm%ailcbrot, pm%bmasvrot, pm%veghrot,   pm%rootdrot, &
                  pm%cvegrot,  pm%cdebrot,  pm%chumrot, &
                  pm%prefrot,  pm%newfrot,  pm%fcolrot, &
                  pm%cvegrow,  pm%cdebrow,  pm%chumrow, &
                  pm%clairow,  pm%cfnprow,  pm%cfnerow, &
                  pm%cfrvrow,  pm%cfgprow,  pm%cfnbrow, &
                  pm%cffvrow,  pm%cffdrow,  pm%cflvrow, &
                  pm%cfldrow,  pm%cflhrow,  pm%cbrnrow, &
                  pm%cfrhrow,  pm%cfhtrow,  pm%cflfrow, &
                  pm%cfrdrow,  pm%cfrgrow,  pm%cfrmrow, &
                  pm%cvglrow,  pm%cvgsrow,  pm%cvgrrow, &
                  pm%cfnlrow,  pm%cfnsrow,  pm%cfnrrow, &
                  pm%ch4hrow,  pm%ch4nrow,  pm%wfrarow, &
                  pm%cw1drow,  pm%cw2drow,  pm%fcolrow,   pm%curfrow, &
                  pm%wetfrow,  pm%wetsrow,  pm%lghtrow, &
                  pm%cfgprol,  pm%cfrvrol,  pm%cfrhrol,  pm%cfrdrol, &
#if (defined(pla) && defined(pfrc))
                  pm%refrow, pm%refrot, pm%bcsnrow, pm%bcsnrot, pm%bcdpfrow, &
#else
                  pm%refrow, pm%refrot, pm%bcsnrow, pm%bcsnrot, pm%depbrow, &
#endif
!
!    following are cmip6 ctem related land cover output variables
!
                  pm%brfrrow, pm%c3crrow, pm%c4crrow, pm%crpfrow, &
                  pm%c3grrow, pm%c4grrow, pm%grsfrow, pm%bdtfrow, &
                  pm%betfrow, pm%ndtfrow, pm%netfrow, pm%treerow, &
                  pm%vegfrow, pm%c3pfrow, pm%c4pfrow, &
!
!    more additional ctem related cmip6 output
!
                  pm%clndrow)
  !=======================================================================
  !     * get mslp at this step (in mbs).
  !
  call mslp(pmsl,throw(1,lev),pressg,pm%phisrow,shj(1,ilev), ilg,il1,il2)
  !===========================================================================
  !     * accumulate required diagnostic fields.
  !     * accumulate screen/annemometer level fields and update diurnal
  !     * min/max.
  !     * update diurnal temperature average with latest gt, over non-land.
  !
  do il=il1,il2
    pm%hfsrow  (il)=pm%hfsrow  (il)+hfsrol (il)*saverad
    pm%hflrow  (il)=pm%hflrow  (il)+hflrol (il)*saverad
    pm%znrow   (il)=pm%znrow   (il)+znrol  (il)*saverad
    pm%fnlarow (il)=pm%fnlarow (il)+fnrol  (il)*pm%flndrow(il)*saverad
    pm%smltrow (il)=pm%smltrow (il)+smlt   (il)*saverad
    pm%qfsrow  (il)=pm%qfsrow  (il)+qfsrol (il)*saverad
    pm%rainsrol(il)=pm%rainsrol(il)+rain   (il)*savebeg
    pm%snowsrol(il)=pm%snowsrol(il)+snow   (il)*savebeg
    !
    swmod=(sfcurow(il)**2+sfcvrow(il)**2)**0.5
    if (gmt==0. .or. kount==0) then
      pm%srhnrow (il)=sfchrow(il)
      pm%srhxrow (il)=sfchrow(il)
      pm%stmxrow(il)=sfctrow(il)
      pm%stmnrow(il)=sfctrow(il)
      pm%swxrow (il)=swmod
      pm%swxurow(il)=sfcurow(il)
      pm%swxvrow(il)=sfcvrow(il)
    else
      if (sfchrow(il)<pm%srhnrow(il)) then
        pm%srhnrow (il)=sfchrow(il)
      end if
      if (sfchrow(il)>pm%srhxrow(il)) then
        pm%srhxrow (il)=sfchrow(il)
      end if
      pm%stmxrow(il)=max(sfctrow(il),pm%stmxrow(il))
      pm%stmnrow(il)=min(sfctrow(il),pm%stmnrow(il))
      if (swmod>pm%swxrow(il)) then
        pm%swxrow (il)=swmod
        pm%swxurow(il)=sfcurow(il)
        pm%swxvrow(il)=sfcvrow(il)
      end if
    end if
    pm%strow(il)=pm%strow(il)+sfctrow(il)*saverad
    pm%sqrow(il)=pm%sqrow(il)+sfcqrow(il)*saverad
    pm%surow(il)=pm%surow(il)+sfcurow(il)*saverad
    pm%svrow(il)=pm%svrow(il)+sfcvrow(il)*saverad
    pm%srhrow(il)=pm%srhrow(il)+sfchrow(il)*saverad
    pm%swarow (il)=pm%swarow (il)+swmod   *saverad
    pm%swarol (il)=pm%swarol (il)+swmod   *savebeg
    pm%pmslrol(il)=pm%pmslrol(il)+pmsl(il)*savebeg
    zsoi(il)=merge(1., 0., prerow(il)>0.)
    zfor(il)=fcanrow(il,1)+fcanrow(il,2)
    !
    pm%hfs3hrow (il)=pm%hfs3hrow (il)+hfsrol (il)*save3hr
    pm%hfl3hrow (il)=pm%hfl3hrow (il)+hflrol (il)*save3hr
    pm%st3hrow(il)  =pm%st3hrow(il)  +sfctrow(il)*save3hr
    pm%su3hrow(il)  =pm%su3hrow(il)  +sfcurow(il)*save3hr
    pm%sv3hrow(il)  =pm%sv3hrow(il)  +sfcvrow(il)*save3hr
    pm%pmsl3hrow(il)=pm%pmsl3hrow(il)+pmsl(il)*save3hr

    pm%wgl3hrow(il)=pm%wglrow(il,1)
    pm%wgf3hrow(il)=pm%wgfrow(il,1)
    pm%sq3hrow(il)=sfcqrow(il)
    pm%strol(il)=sfctrow(il)
    pm%surol(il)=sfcurow(il)
    pm%svrol(il)=sfcvrow(il)

    pm%swrol(il)   = swmod
    pm%srhrol(il)  = sfchrow(il)

    pm%qfsirol(il)  = qfsrol(il)
    pm%hflirol (il) = hflrol(il)
    pm%hfsirol (il) = hfsrol(il)
    pm%pmslirol(il) = pmsl(il)
    pm%gtrol(il)    = pm%gtrow(il)

    !     * sample the precipitation (for cf3hr data request)
    pm%qfsirol(il) = qfsrol(il)
  end do ! loop 400
  do m  = 1, im
    do il = il1, il2
      pm%gtrox (il,m)=pm%gtrox (il,m)+pm%gtrot(il,m)   *savebeg
    end do
  end do
  !=======================================================================
  !     * inject general tracer.
  !
  facsf=dtadv*grav
  do n=1,ntrac
    xmmr=contrac(n)*mw(n)/air_mwg
    if (itrsrf(n)>=1) then
      do il=il1,il2
        xsfxinj=pm%xsfxrow(il,n)
        if (n==ico2) then
#if defined (specified_co2)
            xsfxinj=0.
#endif
        end if
        xrow(il,ilev+1,n) = xrow(il,ilev+1,n) + xsfxinj * &
                                facsf/(dshj(il,ilev)*pressg(il))
      end do

#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
!
!     * apply correction every isbeg time step
!
           if (n==ico2.and.mod(kount,isbeg)==0) then
             do il=il1,il2
               xrow(il,ilev+1,n) = xrow(il,ilev+1,n) + xsfxcorr(n)* &
                           facsf/(dshj(il,ilev)*pressg(il))
             end do
           end if
#endif
#endif
#endif
    else if (itrsrf(n)==-1) then
      do il=il1,il2
        pm%xsfxrow(il,n)     = (xmmr-xrow(il,ilev+1,n))* &
                                (dshj(il,ilev)*pressg(il))/facsf
        xrow(il,ilev+1,n) = xmmr
      end do
    else if (itrsrf(n)==-2) then
      do il=il1,il2
        pm%xsfxrow(il,n) = (xmmr-xrow(il,2,n))* &
                            (dshj(il,1)*pressg(il))/facsf
        xrow(il,2,n)  = xmmr
      end do
    end if
  end do ! loop 146
  !=======================================================================
  !     * tracer-specific injections.
  !
#include "insemip3.h"
#if ((defined(pla) && defined(pam)) || ! defined(pla))
!=======================================================================
!     * tracer sinks.
!
#ifndef pla
      call xtsink3(xrow,pressg,dshj,shj,throw(1,2),hrow(1,2),shtj, &
              ibco,ibcy,ioco,iocy,issc,iduc, &
              ilg,il1,il2,ilev,lev,ntrac,dtadv)
#endif
!
!     *  total ice concentration and average gt over ice now passed in
!     *  to drydep6.
!
      do i=il1,il2
        ticn(i)=0.
        gtrowi(i)=273.16  ! dummy value not use in drydep6.
        if (pm%flndrow(i)<1.) then
          rnum = pm%farerot(i,iosic)*pm%gtrot(i,iosic)
          rden = pm%farerot(i,iosic)
          if (iulak>0) then
            rnum = rnum + pm%farerot(i,iulak)*pm%luinrow(i)*pm%gtrot(i,iulak)
            rden = rden + pm%farerot(i,iulak)*pm%luinrow(i)
          end if
          if (irlic>0) then
            rnum = rnum + pm%farerot(i,irlic)*pm%gtrot(i,irlic)
            rden = rden + pm%farerot(i,irlic)
          end if
          ticn(i)=rden/(1.-pm%flndrow(i))
!
          if (rden>0.) then
            gtrowi(i)=rnum/rden
          end if
        end if
      end do
!
      call drydep6(xrow, &
              pm%flndrow,gtrowl,gtrowi, &
              pressg,dshj,throw(1,2), &
              shj,ticn,snorowl,zsoi,qrow(1,2),zsnm, &
              zfor,depbrol,pm%dd4row,pm%dd6row, &
              pm%dddrow,pm%ddbrow,pm%ddorow,pm%ddsrow, &
              saverad,isvchem, &
              ibco,ibcy,ioco,iocy,issa,issc, &
              idua,iduc,iso2,iso4,ipam,dtadv, &
              ilg,il1,il2,ilev,lev,ntrac)
#if defined (xtradust)
      do il=il1,il2
        pm%zspdrow(il)=pm%zspdrow(il)+zspd(il)       *saverad
        pm%gustrow(il)=pm%gustrow(il)+gustrol(il)    *saverad
        pm%vgfrrow(il)=pm%vgfrrow(il)+(1.-bsfrac(il))*pm%flndrow(il)*saverad
        pm%smfrrow(il)=pm%smfrrow(il)+smfrac(il)     *saverad
      end do
#endif
#endif
  !=======================================================================
  !     * vertical diffusion, surface fluxes and screen-level fields.
  !       ----------------------------------------------------------------
#if defined (xtrals)
      do l=1,ilev
      do il=il1,il2
        cndrol (il,l) = 0.
        deprol (il,l) = 0.
      end do
      end do
#endif
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (throwx,tfrow,throw(1,2),pm%gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
   if (switch_use_tke) then
      call vrtdftke(throw(1,2), qrow(1,2), urow,     vrow,     xrow, &
               utg,        vtg, &
               pm%ufsirol,    pm%vfsirol,   pm%ufsorol,  pm%vfsorol, &
               pm%ufsrol,     pm%vfsrol,    pm%ufsrow,   pm%vfsrow, &
               pm%ufsinstrol, pm%vfsinstrol, &
               pm%pbltrow, &
               cndrol,     deprol,    wsub, pm%rkmrol, pm%rkhrol, pm%rkqrol, &
               pm%xlmrow,     pm%tkemrow,   pm%svarrow,   pm%xlmrot, &

      !-------- outputs or updated inputs are above this line,
      !-------- inputs are below.

               pm%gtrot,      qgrot,     cdmrot,    qfsrot,  hfsrot, &
               pm%gtrow,      qgrow,     cdm,       qfsrol,  hfsrol, &
               pm%farerot,    pressg,    chtop,     zspd,    pm%flndrow, &
               pm%cqfxrow,    pm%chfxrow,   utendcv,   vtendcv, &
               utendgw,    vtendgw,   tsgb,      tfrow,   sgj, &
               sgbj,       shtxkj,    shxkj,     shtj,    shtj(1,2), &
               shj,        dsgj,      dshj,      pm%cvsgrow, &
               itrphs,     ilwc,      iiwc,      iowat,   iosic, &
               dtadv,      delt,      ilg,       il1,     il2, &
               im,         ilev,      ilev+1,    levs,    ntrac, &
               ipam,       isavls,    saverad,   savebeg           )
  else
     call vrtdf22(throw(1,2), qrow(1,2), urow,     vrow,     xrow, &
               utg,        vtg, &
               pm%ufsirol,    pm%vfsirol,   pm%ufsorol,  pm%vfsorol, &
               pm%ufsrol,     pm%vfsrol,    pm%ufsrow,   pm%vfsrow, &
               pm%ufsinstrol, pm%vfsinstrol, &
               pm%almxrow,    pm%almcrow,   pm%pbltrow, &
               cndrol,     deprol,    wsub, pm%rkmrol, pm%rkhrol, pm%rkqrol, &

     !-------- outputs or updated inputs are above this line,
     !-------- inputs are below.

               pm%gtrot,      qgrot,     cdmrot,    qfsrot,  hfsrot, &
               pm%gtrow,      qgrow,     cdm,       qfsrol,  hfsrol, &
               pm%farerot,    pressg,    chtop,     zspd,   pm%flndrow, &
               pm%cqfxrow,    pm%chfxrow,   utendcv,   vtendcv, &
               utendgw,    vtendgw,   tsgb,      tfrow,   sgj, &
               sgbj,       shtxkj,    shxkj,     shtj,    shtj(1,2), &
               shj,        dsgj,      dshj,      pm%cvsgrow, zclf, &
               itrphs,     ilwc,      iiwc,      iowat,   iosic, &
               dtadv,      ilg,       il1,       il2,     im, &
               ilev,       ilev+1,    levs,      ntrac,   ipam, &
               isavls,     saverad,   savebeg                      )
  endif
  !
#if defined (xtrals)
!     * accumulate condensation and deposition from mixing
!     * into diagnostic output arrays.
!
      do l=1,ilev
      do il=il1,il2
        pm%cndrow (il,l) = pm%cndrow (il,l) + cndrol (il,l)*saverad
        pm%deprow (il,l) = pm%deprow (il,l) + deprol (il,l)*saverad
        viterm        = pressg(il)*dshj(il,l)/grav
        pm%vcndrow(il)   = pm%vcndrow(il) + viterm*cndrol (il,l)*saverad
        pm%vdeprow(il)   = pm%vdeprow(il) + viterm*deprol (il,l)*saverad
      end do
      end do
#endif

  do l=1,ilev
    do il=il1,il2
      pm%rkmrow(il,l)  = pm%rkmrow(il,l) + pm%rkmrol(il,l)*saverad
      pm%rkhrow(il,l)  = pm%rkhrow(il,l) + pm%rkhrol(il,l)*saverad
      pm%rkqrow(il,l)  = pm%rkqrow(il,l) + pm%rkqrol(il,l)*saverad
      dtodt         = (throw(il,l+1)-txrow(il,l))*rcdt
      dqodt         = ( qrow(il,l+1)-qxrow(il,l))*rcdt
#if defined (tprhsc)
             pm%ttpvrow(il,l) = pm%ttpvrow(il,l) + dtodt*saverad
#endif
#if defined (qprhsc)
             pm%qtpvrow(il,l) = pm%qtpvrow(il,l) + dqodt*saverad
#endif
#if defined (uprhsc)
             duodt         = ( urow(il,l)-uxrow(il,l))*rcdt
             pm%utpvrow(il,l) = pm%utpvrow(il,l) + duodt*saverad
#endif
#if defined (vprhsc)
             dvodt         = ( vrow(il,l)-vxrow(il,l))*rcdt
             pm%vtpvrow(il,l) = pm%vtpvrow(il,l) + dvodt*saverad
#endif
      pm%ttpvrol(il,l) = dtodt
      pm%qtpvrol(il,l) = dqodt
    end do
  end do ! loop 520
  !
#if defined (xprhsc)
          do n=1,ntrac
          do l=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,l+1,n)-xxrow(il,l,n))*rcdt
            pm%xtpvrow(il,l,n) = pm%xtpvrow(il,l,n) + dxodt*saverad
  end do
  end do
  end do ! loop 521
#endif
#if (defined(pla) && defined(pam))
!
!     * tuning parameter for pla dust
!     * (scale factor for wind stress threshold).
!
        cuscpla=1.45
!=====================================================================
!     * piecewise lognormal approximation (pla) aerosol model (pam).
!
        zfsh(il1:il2)=0.
        leva=22
        call pamdriv(pm%oednrow,pm%oercrow,pm%oidnrow,pm%oircrow,pm%svvbrow, &
                pm%psvvrow,pm%svmbrow,pm%svcbrow,pm%pnvbrow,pm%pnmbrow, &
                pm%pncbrow,pm%psvbrow,pm%psmbrow,pm%pscbrow,pm%qnvbrow, &
                pm%qnmbrow,pm%qncbrow,pm%qsvbrow,pm%qsmbrow,pm%qscbrow, &
                pm%qgvbrow,pm%qgmbrow,pm%qgcbrow,pm%qdvbrow,pm%qdmbrow, &
                pm%qdcbrow,pm%onvbrow,pm%onmbrow,pm%oncbrow,pm%osvbrow, &
                pm%osmbrow,pm%oscbrow,pm%ogvbrow,pm%ogmbrow,pm%ogcbrow, &
                pm%devbrow,pm%pdevrow,pm%dembrow,pm%decbrow,pm%divbrow, &
                pm%pdivrow,pm%dimbrow,pm%dicbrow,pm%revbrow,pm%prevrow, &
                pm%rembrow,pm%recbrow,pm%rivbrow,pm%privrow,pm%rimbrow, &
                pm%ricbrow, &
                xrow,pm%sfrcrol,iaind,ilg,ilevp1,ntrac,msgp2, &
                il1,il2,iso2,ihpo,igs6,igsp,ntracp, &
                ilev,ican,msgp1,zh,zf,ph,pf,dp,throw,qrow, &
                qtn,hmn,rhc,hrow(1,2),wg,wsub,zmratep,zmlwc,zfsnow, &
                zfrain,zclf,clrfr,clrfs,zfevap,zfsubl, &
                pm%pbltrow,smfrac,fcs,fgs,fc,fg, &
                zspd,zspdso,zspdsbs,cdml,cdmnl,ustarbs, &
                pm%flndrow,fwatrow,pm%sicnrow,gtrowbs,fnrol, &
                fcanrow,pm%spotrow,pm%st02row,pm%st03row,pm%st04row, &
                pm%st06row,pm%st13row,pm%st14row,pm%st15row,pm%st16row, &
                pm%st17row,pm%suz0row,bsfrac,pm%pdsfrow,atau,zfsh,pressg, &
                sgpp,ogpp,docem1,docem2,docem3,docem4,dbcem1, &
                dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
                dsuem4,o3phs,hno3phs,nh3phs,nh4phs,dtadv, &
                co2_ppm,kount,tmin,pm%zcdnrow,pm%bcicrow,depbrol, &
                pm%cornrow,pm%cormrow,pm%rsn1row,pm%rsm1row, &
                pm%vrn1row,pm%vrm1row,pm%rsn2row,pm%rsm2row,pm%vrn2row, &
                pm%vrm2row,pm%rsn3row,pm%rsm3row,pm%vrn3row,pm%vrm3row, &
                pm%vncnrow,pm%vasnrow,pm%vscdrow,pm%vgsprow,pm%sncnrow, &
                pm%ssunrow,pm%scndrow,pm%sgsprow,pm%defxrow,pm%defnrow, &
                pm%acasrow,pm%acoarow,pm%acbcrow,pm%acssrow,pm%acmdrow, &
                pm%ntrow,pm%n20row,pm%n50row,pm%n100row,pm%n200row, &
                pm%wtrow,pm%w20row,pm%w50row,pm%w100row,pm%w200row,pm%ccnrow, &
                pm%ccnerow,pm%cc02row,pm%cc04row,pm%cc08row,pm%cc16row, &
                pm%rcrirow,pm%supsrow,pm%voaerow,pm%vbcerow,pm%vaserow, &
                pm%vmderow,pm%vsserow,pm%voawrow,pm%vbcwrow,pm%vaswrow, &
                pm%vmdwrow,pm%vsswrow,pm%voadrow,pm%vbcdrow,pm%vasdrow, &
                pm%vmddrow,pm%vssdrow,pm%voagrow,pm%vbcgrow,pm%vasgrow, &
                pm%vmdgrow,pm%vssgrow,pm%vasirow,pm%vas1row,pm%vas2row, &
                pm%vas3row,pm%henrrow,pm%o3frrow,pm%h2o2frrow,pm%wparrow, &
                pm%vccnrow,pm%vcnerow,pm%dmacrow,pm%dmcorow,pm%dnacrow, &
                pm%dncorow,pm%duwdrow,pm%dustrow,pm%duthrow,pm%fallrow, &
                pm%fa10row,pm%fa2row ,pm%fa1row ,pm%usmkrow,pm%defarow, &
                pm%defcrow,sicn_crt,saverad,isvdust,leva)
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
      call pamdiag(xrow,iaind,ilg,ilevp1,ntrac,il1,il2,ntracp, &
              ilev,dp,throw,rhc,ph,pm%cldtrol,cszrow, &
              pm%ssldrow,pm%ressrow,pm%vessrow,pm%dsldrow,pm%redsrow, &
              pm%vedsrow,pm%bcldrow,pm%rebcrow,pm%vebcrow,pm%ocldrow, &
              pm%reocrow,pm%veocrow,pm%amldrow,pm%reamrow,pm%veamrow, &
              pm%fr1row,pm%fr2row,pm%sulirow,pm%rsuirow,pm%vsuirow, &
              pm%f1surow,pm%f2surow,pm%bclirow,pm%rbcirow,pm%vbcirow, &
              pm%f1bcrow,pm%f2bcrow,pm%oclirow,pm%rocirow,pm%vocirow, &
              pm%f1ocrow,pm%f2ocrow,pm%sdvlrow,pm%sdnurow,pm%sdmarow, &
              pm%sdacrow,pm%sdcorow,pm%sssnrow,pm%smdnrow,pm%sianrow, &
              pm%sssmrow,pm%smdmrow,pm%sewmrow,pm%ssumrow,pm%socmrow, &
              pm%sbcmrow,pm%siwmrow,pm%tnssrow,pm%tnmdrow,pm%tniarow, &
              pm%tmssrow,pm%tmmdrow,pm%tmocrow,pm%tmbcrow,pm%tmsprow, &
              pm%snssrow,pm%snmdrow,pm%sniarow,pm%smssrow,pm%smmdrow, &
              pm%smocrow,pm%smbcrow,pm%smsprow,pm%siwhrow,pm%sewhrow, &
              pm%pm25row,pm%pm10row,pm%dm25row,pm%dm10row,saverad,iradforce)
#endif
  !====================================================================
  !     * re-define carbon tracer mmr under certain options.
  !
#if defined (carbon)
#if defined (specified_co2)
        xrow(1:ilg,2:ilev+1,ico2) = rmco2
#endif
#if defined (specified_anncycle_co2_lowlev)
        xrow(il1:il2,ilev+1,ico2) = xrow(il1:il2,ilev+1,ico2) + &
                               offset_co2_mmr_lowlevp
#endif
#endif
  !====================================================================
  !     * calculate the diagnostic vertically-integrated tracers.
  !
  do n=1,ntrac
    do il=il1,il2
      pm%xtviros(il,n)=0.
      do jk=1,ilev
        pm%xtviros(il,n) = pm%xtviros(il,n) + &
                              pressg(il)*dshj(il,jk)/grav* &
                              xrow(il,jk+1,n)
        pm%xtvirow(il,n) = pm%xtvirow(il,n) + &
                              pressg(il)*dshj(il,jk)/grav* &
                              xrow(il,jk+1,n)*saverad
        pm%xtvirom(il,n) = pm%xtvirom(il,n) + &
                              pressg(il)*dshj(il,jk)/grav* &
                              xrow(il,jk+1,n)*savemon
      end do
    end do ! loop 600
  end do ! loop 620
  !========================================================================
  !     * calculation of precipitable water.
  !
  pwatrol(il1:il2) = 0.0
  !
  do l=1,ilev
    do il=il1,il2
      pwatrol(il) = pwatrol(il) + dshj(il,l)*pressg(il)*qrow(il,l+1)/ &
                       grav
    end do
  end do ! loop 650
  !=======================================================================
  !     * accumulate diagnostic output fields.

  do il=il1,il2
    pm%pwatrow(il)   = pm%pwatrow(il) + pwatrol(il) * saverad
    pm%pwatrom(il)   = pm%pwatrom(il) + pwatrol(il) * savemon
    pm%pwat3hrow(il) = pm%pwat3hrow(il) + pwatrol(il) * save3hr
    pm%psarow (il)   = pm%psarow (il) + 0.01 * pressg (il) * saverad
    pm%pwatirol(il)  = pwatrol(il)
  end do ! loop 955
  !====================================================================
  !     * accumulate the lowest model level ("SURFACE") tracer field.
  !
  do n=1,ntrac
    do il=il1,il2
      rhoair = shj(il,ilev)*pressg(il)/(rgas*throw(il,lev))
      pm%xsrfrow(il,n)=pm%xsrfrow(il,n)+xrow(il,lev,n)*rhoair*saverad
#if defined decoupled_bgc_co2
!        for c4mip radiatively coupled simulation make ocean see pi co2
!        i.e. biogeochemistry is decoupled
      if(n == ico2) then
        pm%xsrfrol(il,n)=pm%xsrfrol(il,n)+284.317*1.5188126*1.e-6*savebeg
      else
        pm%xsrfrol(il,n)=pm%xsrfrol(il,n)+xrow(il,lev,n)     *savebeg
      endif
#else
         pm%xsrfrol(il,n)=pm%xsrfrol(il,n)+xrow(il,lev,n)       *savebeg
#endif
    end do
  end do
  !=====================================================================
  !     * calculate total water.
  !
  do l=1,ilev
    do il=il1,il2
      xrow(il,l+1,ih2o) = qrow(il,l+1)/(1.-qrow(il,l+1)) + &
                            xrow(il,l+1,ilwc) + xrow(il,l+1,iiwc)
    end do
  end do ! loop 973
  !
  !      * store bc deposition for use at next timestep.
  !
  pm%depbrow(il1:il2)=depbrol(il1:il2)
  !=======================================================================
  !
  !     * accumulate the surface flux (real :: or implied).
  !
  do n=1,ntrac
    do il=il1,il2
      pm%xfsrow(il,n) = pm%xfsrow(il,n) + pm%xsfxrow(il,n)*saverad
    end do
  end do
  !=======================================================================
  !     * calculate tendencies for temperature, specific humidity and
  !     * tracers. also output final specific humidity and tracer
  !     * mixing ratios.
  !
  do l=1,ilev
    do il=il1,il2
      ttg  (il,l)   = ttg(il,l) + (throw(il,l+1)-tg(il,l))*rcdt
      qtg  (il,l)   = (qrow (il,l+1)-qg(il,l))*rcdt
      qorow(il,l)   =  qrow(il,l+1)
    end do
  end do
  !
  do n=1,ntrac
    do l=1,ilev
      do il=il1,il2
        xtg  (il,l,n) = (xrow(il,l+1,n)-xg(il,l,n))*rcdt
        xorow(il,l,n) =  xrow(il,l+1,n)
      end do
    end do
  end do
  !
  !     * add heat generated by drag on momentum field (all processes)
  !     * into temperature tendency. also calculate pbl height.
  !
  do il=il1,il2
    pblhrol(il) = 0.
  end do ! loop 974
  !
  do l=ilev,1,-1
    do il=il1,il2
      dtodt         = - (ug(il,l)*utg(il,l) + &
                          vg(il,l)*vtg(il,l) )/cpres
      ttg(il,l)     = ttg(il,l) + dtodt
      if (l>=nint(pm%pbltrow(il))) then
        pblhrol(il) = pblhrol(il) + dz(il,l)
      end if
#if defined (tprhsc)
          pm%ttpkrow(il,l) = pm%ttpkrow(il,l) + dtodt*saverad
#endif
    end do
  end do ! loop 975
  !
  !     * for now, pbl height is not accumulated. should it be in the
  !     * future, the instantaneous calculation (pblhrol) is avaialable.
  !
  do il=il1,il2
    pm%pblhrow(il) = pblhrol(il)
  end do ! loop 976

#if defined (tprhs)
!
!     * accumulate temperature tendency.
!
      do l=1,ilev
      do il=il1,il2
          pm%ttprow(il,l) = pm%ttprow(il,l) + ttg(il,l)*saverad
  end do
  end do ! loop 992
#endif
#if defined (qprhs)
!
!     * accumulate specific humidity tendency.
!
      do l=1,ilev
      do il=il1,il2
          pm%qtprow(il,l) = pm%qtprow(il,l) + qtg(il,l)*saverad
  end do
  end do ! loop 993
#endif
#if defined (uprhs)
!
!     * accumulate u-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          pm%utprow(il,l) = pm%utprow(il,l) + utg(il,l)*saverad
  end do
  end do ! loop 994
#endif
#if defined (vprhs)
!
!     * accumulate v-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          pm%vtprow(il,l) = pm%vtprow(il,l) + vtg(il,l)*saverad
  end do
  end do ! loop 995
#endif
#if defined (xprhs)
!
!     * accumulate tracer tendency.
!
      do n=1,ntrac
      do l=1,ilev
        do il=il1,il2
          pm%xtprow(il,l,n) = pm%xtprow(il,l,n) + xtg(il,l,n)*saverad
        end do
      end do
      end do
#endif
  ! instantaneous samples for diagnostics
  do l=1,ilev
    do il=il1,il2
      pm%ttprol(il,l) = ttg(il,l)
      pm%qtprol(il,l) = qtg(il,l)
    end do ! il
  end do  ! l

  call physici_exit_checkpoint%capture(                             &
    xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg, wg, qg, qtg, qorow,  &
    pressg, shtj, sgj, shj, sgbj, dsgj, dshj, radj, arearow,        &
    dlonrow, tmin, il1, il2 )

  return
  !=======================================================================
  6000 format('1INSIDE PHYSICS:')
  6010 format(' NEGATIVE PRECIPITATION DETECTED =',e12.2,', (LON,LAT)=', &
          2i10)
  6020 format(' GT RESET AT ',2i10,e12.3)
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

end module physici_mod
