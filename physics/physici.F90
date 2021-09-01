#include "cppdef_config.h"
!! --- NEW: #define gaschem

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine physici(jlat, qg,     tg,     xg,     ug,     vg, pressg, wg, &
                   qorow,  xorow, &
                   qtg,    ttg,    xtg,    utg,    vtg, &
                   sgj,    shj,   sgbj,   shtj,   dsgj,   dshj, &
                   radj,   arearow,  ilsl,     jl,dlonrow, &
                   envelop, igwd, gspong,gnogwds,gnogwdh,gnogwdm, ncdim,nadim, &
                   nazmth,   nhar, &
                   delt,  dtadv,   iday,   lday,   mday,  mdayt,   incd, &
                   lmam,   lcsw,   lclw, lscosp, &
                   icsw,   isgg,  isbeg,  israd,  ismon,   ishf,   iexplvol, &
                   ivtau, &
                   kstart,  kount,    gmt,  moist, &
                   lev,    il1,    il2, &
                   itrac,itraflx, &
                   itradv, itrphs, itrlvs, itrlvf, itrwet, itrcch, itrdry, &
                   iaind,ntracp,itrsrf,contrac,mw,tmin)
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
  use chem_params_mod
  use solvar2, only : solv
#if defined (mam)
      use mamrad_sizes
#endif
#if (defined(pla) && defined(pam))
      use duparm1, only : cuscpla
      use compar
      use sdemi
#endif
#if defined (gaschem)
  use read_def_arrays_mod, only : acemlev, ssadlev, sfsalev
#endif
#if defined (radforce)
      use rad_force2, only: rf_scenario, curr_ghg, rf_adj, rf_inst, nghg
#endif
#if defined (use_cosp)
      use cosp_defs, only: iscosp, lev_cosp_max, temp_cosp_max
#endif
  use phys_parm_defs, only : pp_mam_damp_gw_time,        &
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
  integer :: ito3,itn1,itn2,itn3,itn4,itc1,itc6,itc3
  integer :: itc5,itbr,itbo,itob,itbn,itt6,ith0,ithh
  integer :: ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
! The following two tracers are used by both gas-phase chemistry and PAM, and
! need to be kept apart until there is a common module for all tracers.
#if defined gaschem
  integer :: itbc, itoc
#endif
! For wet-deposition calculations of trace gas species:
  integer, dimension(jpwetr) :: irnpos   !< tracers undergoing wet deposition
!
! Constants for Henry's Law used for moderately soluble species.
! The last three are assumed to be almost completely in liquid phase.
! These are from JPL-2015 and give c_aq/c_gas (mol/L/atm) but have been 
! expressed as H = A exp(B*(1/T - 1/T_o)) where T_o=298K
!          H2O2,     HNO4,     HCHO      CH3OOH,  HNO3  HBr,  HCl
  real, parameter :: chnrya(jpwetr) = &
        (/ 8.70E+04, 1.20E+04, 3.23E+03, 3.00E+02, 0.0, 0.0, 0.0 /)
  real, parameter :: chnryb(jpwetr) = &
        (/  7290.0,   6900.0,  7100.0,   5280.0,   0.0, 0.0, 0.0 /)
!
! Additional tables and variables related to gas-phase chemistry.
  integer (kind=8) ::  jpidx1, jpidx2
  real  (kind=8)   :: rjvtab1, rjvtab2, qo3c, qpref, qzenang, qo3srat, qralb
  real :: savetr
! Common block for photolysis rate look-up tables for gas-phase chemistry.
  common /jvalue/ rjvtab1(jpnjt1,jpntpl,jpntsza,jpntoz),         &
                  rjvtab2(jpnjt2,jpntpl,jpntsza,jpntoz,jpnalb),  &
                  qo3c(jpntpl), qpref(jpntpl), qzenang(jpntsza), &
                  qo3srat(jpntoz), qralb(jpnalb), jpidx1(jpnjt1), jpidx2(jpnjt2)
!
  logical :: linto3, lpphc
  common /chsw/ linto3, lpphc
  integer :: ntrac_schm, ntraca_schm, ntracn_schm
  common /trac_schm/ ntrac_schm, ntraca_schm, ntracn_schm
!
! Local gas-phase chemistry variables
  real, dimension(ilg,ilev) :: acemphs, ssadphs, sfsaphs, heatch
  real, dimension(ilg,ilev) :: emisln
  real, dimension(ilg)      :: cszchem
! That's it for gas-chemistry variables
!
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
#include "comrow12.h"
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
!
! * Monin-Obukov stability theory parameters.
! * These are used in routines vrtdftke.f and drcoef.f.

  real :: rmos1
  real :: rmos2
  common /rmos/ rmos1, rmos2
  data rmos1/ 16.0/
  data rmos2/ 16.0/
!
!
! * common block to hold switches controlling bit-for-bit for development
! * testing against CMIP6. A value of unity means use code that should give
! * bit-for-bit compared to CMIP6 (needs to be verified before testing new code!).
! * Ultimately, this will be replaced by a namelist, and discarded once a new
! * development version is ready for prime-time.

  integer :: ibfb, ibfb_froot, itke
  common /ibfb0/ ibfb
  common /ibfb1/ ibfb_froot
  common /ivrt / itke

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
  ! * These arrays will contain concentration.
  ! * The first one is for chemistry in convection, in ppv.
  ! * The others are lowest-level values for ctem, in ppmv.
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
  ! * Common block for absorber mixing ratios
  ! * This is used to fill the ghg rox variables prior to the call to raddriv_.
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
  kountt=kount
  jlatt=jlat
!
!     * consistency check on bit-for-bit switches.
!
  if(ibfb.eq.1 .and. ibfb_froot.ne.1 ) call xit('IBFB',-1)
  if(ibfb.eq.1 .and. itke.ne.0)        call xit('IBFB',-2)
  !
  !     * abort after initial timestep if any of incoming {sicn,sic,sno}
  !     * are negative.
  !
  if (kount>0) then
    do i=il1,il2
      if (sicnrow(i)<0. .or. snorow(i)<0. .or. &
          sicrow(i)<0.) then
        print *, '0I,SICN,SNO,SIC = ',i,sicnrow(i),snorow(i),sicrow(i)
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
              pressg(ilbad),flndrow(ilbad)
    call flush(6)
    call xit('PHYSICI',-2)
  end if
  !
  ! save instantaneous surface pressure for output

  do il=il1,il2
    psrol(il)     = pressg(il)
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
! * set integer :: switch to be passed to correlated-k in
! * conjunction with cpp switch.
!
! * set flag to put strong overhead absorber on in first two weeks
! * of mam run with initsp=on.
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

  if (switch_gas_chem) then
! * Set index names for species that are rained out (wet deposition).
    irnpos(1) = ithx    !HOx - to get H2O2
    irnpos(2) = itn7    !HNO4
    irnpos(3) = itha    !HCHO
    irnpos(4) = itmh    !CH3OOH
    irnpos(5) = itn5    !HNO3
    irnpos(6) = ithb    !HBr
    irnpos(7) = itc7    !HCl
  endif
  !==================================================================
  !     * calculate fraction of water as residual.
  !
  do il=il1,il2
    fwatrow(il)=1.-flndrow(il)-flkrrow(il)-flkurow(il)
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
        sandrow(i,l)=sandrow(i,l)+sandrot(i,m,l)*farerot(i,m)
        clayrow(i,l)=clayrow(i,l)+clayrot(i,m,l)*farerot(i,m)
        orgmrow(i,l)=orgmrow(i,l)+orgmrot(i,m,l)*farerot(i,m)
      end do
    end do
  end do
  !=======================================================================
  !     * interpolate ozone to current timestep.
  !
#if defined (transient_ozone_concentrations)
      call intranoz(ozrow,ozrol,ilg,il1,il2,levoz,delt,gmt,iday,mdayt)
      call intranoz(o3crow,o3crol,ilg,il1,il2,levozc, &
               delt,gmt,iday,mdayt)
#endif
  !=======================================================================
#if defined (explvol)
!
!     * interpolate tropopause pressure to current time step
!
      call intfld(troprow,troprol,il1,il2,ilg,delt,gmt,iday,mdayt)

      if (ivtau == 1) then
        if (switch_decay_strat_aerosol) then
          sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
          ! Exponential decay of initial optical depth to a user specified background
          do il=il1, il2
            if (vtaurow(il) > 0.0) then
             vtaurow(il) = max(sa_decay_rate*vtaurow(il), &
                              pp_vtau_background)
             vtaurol(il) = pp_vtau_background
           endif
          end do ! il
        else
!
!     * interpolate sato volcanic optical depth to current time step
!
         call intfld(vtaurow,vtaurol,il1,il2,ilg,delt,gmt,iday,mdayt)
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
                if (sw_ext_sa_row(il,l,ib) > 0.0) then
                 sw_ext_sa_row(il,l,ib) = &
                max(sa_decay_rate*sw_ext_sa_row(il,l,ib), &
                    pp_ext_sa_background*sw_sa_weight(ib))
                 sw_ext_sa_rol(il,l,ib) = pp_ext_sa_background &
                                        * sw_sa_weight(ib)
                end if ! sw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          do ib = 1, nbl
            do l = 1, levsa
              do il = il1, il2
                if (lw_ext_sa_row(il,l,ib) > 0.0) then
                 lw_ext_sa_row(il,l,ib) = max(sa_decay_rate*lw_ext_sa_row(il,l,ib), &
                                          pp_ext_sa_background * lw_sa_weight(ib))
                 lw_ext_sa_rol(il,l,ib) = pp_ext_sa_background * lw_sa_weight(ib)
                end if ! lw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          ! Scale the extinction at 11 microns using value for band 6
          ib = 6

          do l = 1, levsa
            do il = il1, il2
              w055_ext_sa_row(il,l) = &
               max(sa_decay_rate*w055_ext_sa_row(il,l), &
                   pp_ext_sa_background)

              w110_ext_sa_row(il,l) = &
               max(sa_decay_rate*w110_ext_sa_row(il,l), &
                   pp_ext_sa_background*lw_sa_weight(ib))

              w055_ext_sa_rol(il,l) = pp_ext_sa_background
              w110_ext_sa_rol(il,l) = pp_ext_sa_background &
                                    * lw_sa_weight(ib)

            end do ! il
          end do ! l

        else
!
!     * interpolate eth volcanic optical depth to current time step
!

          call int_time_strat_aerosol_eth(sw_ext_sa_row, & ! output
                                    sw_ssa_sa_row, &
                                    sw_g_sa_row, &
                                    lw_ext_sa_row, &
                                    lw_ssa_sa_row, &
                                    w055_ext_sa_row, &
                                    w110_ext_sa_row, &
                                    pressure_sa_row, &
                                    sw_ext_sa_rol, & ! input
                                    sw_ssa_sa_rol, &
                                    sw_g_sa_rol, &
                                    lw_ext_sa_rol, &
                                    lw_ssa_sa_rol, &
                                    w055_ext_sa_rol, &
                                    w110_ext_sa_rol, &
                                    pressure_sa_rol, &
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
    ! * Connect the monthly tracer surface flux values by a straight line 
    ! * to interpolate to current timestep.
    !
    do n = 1, ntrac
      if (itrsrf(n) == 1) then
        call intfld (xsfxrow(1,n),xsfxrol(1,n), &
                        il1,il2,ilg,delt,gmt,iday,mdayt)
      endif
    enddo
  endif
  !
  !
  if (switch_gas_chem) then
  ! * Connect the monthly GAS-PHASE chemistry emissions by a straight line
  ! * to interpolate to the current timestep.

    do n = 1, nsfcem
      call intfld (sfemrow(1,n),sfemrol(1,n), il1,il2,ilg,delt,gmt,iday,mdayt)
    enddo
    call intranoz (acemrow,acemrol, ilg,il1,il2,nlvarc, delt,gmt,iday,mdayt)

    ! * Time interpolation for stratospheric aerosol fields.
    call intranoz (ssadrow,ssadrol, ilg,il1,il2,levssad, delt,gmt,iday,mdayt)

    ! * Time interpolation for specified tropospheric sulphate aerosol.
    call intranoz (sfsarow,sfsarol, ilg,il1,il2,nlso4, delt,gmt,iday,mdayt)
  endif
  !
  ! * Connect the monthly DEFAULT chemistry forcing values by a straight line
  ! * to interpolate to the current timestep.
  !
  call intchem4(dmsorow,dmsorol,edmsrow,edmsrol, &
                    suz0row,suz0rol,pdsfrow,pdsfrol, &
                    ohrow,  ohrol,h2o2row,h2o2rol, &
                    o3row,  o3rol, no3row, no3rol, &
                    hno3row,hno3rol, nh3row, nh3rol, &
                    nh4row, nh4rol, &
                    il1,il2,ilg,levox,delt,gmt,iday,mdayt)
#if defined (pla)
#if defined (pfrc)
!
!     * interpolate forcing data sets.
!
      call intfrc(amldfrow,reamfrow,veamfrow,fr1frow,fr2frow, &
             ssldfrow,ressfrow,vessfrow,dsldfrow,redsfrow, &
             vedsfrow,bcldfrow,rebcfrow,vebcfrow,ocldfrow, &
             reocfrow,veocfrow,zcdnfrow,bcicfrow,bcdpfrow, &
             amldfrol,reamfrol,veamfrol,fr1frol,fr2frol, &
             ssldfrol,ressfrol,vessfrol,dsldfrol,redsfrol, &
             vedsfrol,bcldfrol,rebcfrol,vebcfrol,ocldfrol, &
             reocfrol,veocfrol,zcdnfrol,bcicfrol,bcdpfrol, &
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

  call thcal4 (throw,tfrow, tg,gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)

  !     * prepare slice of specific humidity on physics grid.

  qrow(il1:il2, 1)     = 0.
  qrow(il1:il2, 2:lev) = qg(il1:il2, 1:ilev)

  xrow(il1:il2, 1, :)     = 0.
  xrow(il1:il2, 2:lev, :) = xg(il1:il2, 1:ilev, :)

  !
  ! save an instantaneous sample of fields for diagnostics
  tarol(il1:il2,1:ilev) = throw(il1:il2,2:lev)
  qarol(il1:il2,1:ilev) = qrow(il1:il2,2:lev)
  uarol(il1:il2,1:ilev) = urow(il1:il2,1:ilev)
  varol(il1:il2,1:ilev) = vrow(il1:il2,1:ilev)

  ! geopotential

  call calc_gph(zgrol,throw,shtj,pressg,phisrow,rgas,ilg, &
                    ilev,lev,il1,il2,ilevp1)

  ! relative humidity (computed as in diagnostics)
  call layer_rh_diag(rhrol,tarol,qarol,pressg,throw(1,2), &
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
  call gwdfl17(urow,vrow,tsg,tsgb,envrow,gamrow,psirow, &
                   alphrow,deltrow,sigxrow,phierow,kount,idamp, &
                   itune,sgj,sgbj,dsgj,pressg, &
                   utendgw,vtendgw,utenddw,vtenddw,utendlb,vtendlb, &
                   ftoxrow,ftoyrow,tdoxrow,tdoyrow, &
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
          utpgrow(il,l) = utpgrow(il,l) + duodtg*saverad
          utpnrow(il,l) = utpnrow(il,l) + duodtn*saverad
          utpsrow(il,l) = utpsrow(il,l) + duodts*saverad
#endif
#if defined (vprhsc)
          dvodtg        = (vgrow(il,l)-vxrow(il,l))*rcdt
          dvodtn        = (vsrow(il,l)-vgrow(il,l))*rcdt
          dvodts        = (vfrow(il,l)-vsrow(il,l))*rcdt
          vtpgrow(il,l) = vtpgrow(il,l) + dvodtg*saverad
          vtpnrow(il,l) = vtpnrow(il,l) + dvodtn*saverad
          vtpsrow(il,l) = vtpsrow(il,l) + dvodts*saverad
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
  !     * APPLIES ITS OWN LOWER BOUND OF 0.0001 FOR ALBEDO CALCULATIONS.
  !
  do il = il1, il2
    cszrow(il) = sin(radj(il))*sind - cos(radj(il))*cosd* &
                 cos(2.*pi*(gmt/daylnt + dlonrow(il)/360.))
    cszrow(il) = max(cszrow(il),zero)
    cszrol(il) = cszrow(il)
  enddo

  if (switch_gas_chem) then
  ! * Update cosine of the solar zenith angle at every timestep for use in
  ! * the gas-phase chemistry, and do not limit the value.

    do il = il1, il2
      cszchem(il) = sin(radj(il))*sind - cos(radj(il)) * cosd *  &
                    cos(2.0*pi*( gmt/daylnt + dlonrow(il)/360.0 ))
    enddo
  endif

  !=======================================================================
  !     * restore dqldt from zdetrow prior to use in cond.
  !
  dqldt(il1:il2, 1:ilev) = zdetrow(il1:il2, 1:ilev)/dtadv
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
          ttpnrow(il,l) = ttpnrow(il,l) + dtodt*saverad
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
  rkmrol (il1:il2,1:ilev) = 0.
  rkhrol (il1:il2,1:ilev) = 0.
  rkqrol (il1:il2,1:ilev) = 0.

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
      zcdn=max(zcdnfrow,1.e+06)
#else
      zcdn=max(zcdnrow,1.e+06)
#endif
#endif
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (throwx,tfrow,throw(1,2),gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
  call cond11(xrow,throw(1,2),qrow(1,2),hrow(1,2),zclf,zcdn, &
              dshj,shj,shtj,rainls,snow,pressg,qlwc, &
              qiwc,tfrow(1,2),dqldt,zfevap,zmratep,zfsnow,zmlwc, &
              clrfr,zfrain,cvarrow,cvmcrow,cvsgrow,pbltrow,qc,rhc, &
              clrfs,zfsubl,qcwvar,xlmrow,svarrow, &
              almcrow,almxrow,dtadv,ntrac,ilg,il1,il2,ilev,lev,levs, &
              ipam,isavls,ilwc,iiwc,iso4,issa,issc,icosp,itke, &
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
        aggrow (il,l) = aggrow (il,l) + aggrol (il,l)*saverad
        autrow (il,l) = autrow (il,l) + autrol (il,l)*saverad
        cndrow (il,l) = cndrow (il,l) + cndrol (il,l)*saverad
        deprow (il,l) = deprow (il,l) + deprol (il,l)*saverad
        evprow (il,l) = evprow (il,l) + evprol (il,l)*saverad
        frhrow (il,l) = frhrow (il,l) + frhrol (il,l)*saverad
        frkrow (il,l) = frkrow (il,l) + frkrol (il,l)*saverad
        frsrow (il,l) = frsrow (il,l) + frsrol (il,l)*saverad
        mltirow(il,l) = mltirow(il,l) + mltirol(il,l)*saverad
        mltsrow(il,l) = mltsrow(il,l) + mltsrol(il,l)*saverad
        raclrow(il,l) = raclrow(il,l) + raclrol(il,l)*saverad
        rainrow(il,l) = rainrol(il,l)
        sacirow(il,l) = sacirow(il,l) + sacirol(il,l)*saverad
        saclrow(il,l) = saclrow(il,l) + saclrol(il,l)*saverad
        snowrow(il,l) = snowrol(il,l)
        subrow (il,l) = subrow (il,l) + subrol (il,l)*saverad
        sedirow(il,l) = sedirow(il,l) + sedirol(il,l)*saverad
!
        viterm      = pressg(il)*dshj(il,l)/grav
        vaggrow(il) = vaggrow(il) + viterm*aggrol (il,l)*saverad
        vautrow(il) = vautrow(il) + viterm*autrol (il,l)*saverad
        vcndrow(il) = vcndrow(il) + viterm*cndrol (il,l)*saverad
        vdeprow(il) = vdeprow(il) + viterm*deprol (il,l)*saverad
        vevprow(il) = vevprow(il) + viterm*evprol (il,l)*saverad
        vfrhrow(il) = vfrhrow(il) + viterm*frhrol (il,l)*saverad
        vfrkrow(il) = vfrkrow(il) + viterm*frkrol (il,l)*saverad
        vfrsrow(il) = vfrsrow(il) + viterm*frsrol (il,l)*saverad
        vmlirow(il) = vmlirow(il) + viterm*mltirol(il,l)*saverad
        vmlsrow(il) = vmlsrow(il) + viterm*mltsrol(il,l)*saverad
        vrclrow(il) = vrclrow(il) + viterm*raclrol(il,l)*saverad
        vscirow(il) = vscirow(il) + viterm*sacirol(il,l)*saverad
        vsclrow(il) = vsclrow(il) + viterm*saclrol(il,l)*saverad
        vsubrow(il) = vsubrow(il) + viterm*subrol (il,l)*saverad
         vsedirow(il) = vsedirow(il) + viterm*sedirol (il,l)*saverad
      end do
      end do
#endif
!
!     * interpolate oxidants to model levels every timestep.
!     * for ioxtyp=0, they are already on model levels and don't
!     * have to be interpolated.
!
      if(ioxtyp.eq.0) then
        ohphs  (il1:il2,1:ilev) = ohrow  (il1:il2,1:ilev)
        h2o2phs(il1:il2,1:ilev) = h2o2row(il1:il2,1:ilev)
        o3phs  (il1:il2,1:ilev) = o3row  (il1:il2,1:ilev)
        no3phs (il1:il2,1:ilev) = no3row (il1:il2,1:ilev)
        hno3phs(il1:il2,1:ilev) = hno3row(il1:il2,1:ilev)
        nh3phs (il1:il2,1:ilev) = nh3row (il1:il2,1:ilev)
        nh4phs (il1:il2,1:ilev) = nh4row (il1:il2,1:ilev)
      else
!
!       * interpolate oxidants to model thermodynamic levels.
!
        call oxp2e(ohphs,h2o2phs,o3phs,no3phs,hno3phs,nh3phs,nh4phs, &
                   ohrow,h2o2row,o3row,no3row,hno3row,nh3row,nh4row, &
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
    call ozon15(dummy1,dummy2,o3crow,pressg,shtj,shj, &
                    levozc,lev,il1,il2,ilg,ioztyp4)
    ozchm(il1:il2,1:ilev) = dummy1(il1:il2,2:ilev+1)
  end if
  !
#if defined (pla)
#if defined (pam)
  call xtchempam(xrow,throw(1,2),qrow(1,2),                   &
                 sgpp,dshj,shj,cszrow,pressg,iaind,ntracp,    &
                 sfrcrol,ohphs,h2o2phs,ozchm,no3phs,          &
                 hno3phs,nh3phs,nh4phs,isvchem,               &
                 dox4row,doxdrow,noxdrow,zclf,zmratep,zfsnow, &
                 zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                 itrwet,iso2,idms,ihpo,kount,dtadv,nlatj,     &
                 saverad,ntrac,ilg,il1,il2,ilev,lev        )
#endif
#else
   call xtchemie6(xrow, throw(1,2),qrow(1,2),zdetrow, &
                  dshj,shj,cszrow,pressg, &
                  sfrcrol,ohphs,h2o2phs,ozchm,no3phs, &
                  hno3phs,nh3phs,nh4phs,wdldrow,wdlbrow,wdlorow, &
                  wdlsrow,slo3row,slhprow,phlrow,isvchem, &
                  wdl4row,wdl6row,depbrol,dox4row,doxdrow,noxdrow, &
                  zclf,zmratep,zfsnow,zfrain,zmlwc,zfevap, &
                  clrfr,clrfs,zfsubl,itrac,itrphs,itrwet, &
                  iso2,idms,iso4,ihpo,issa,issc,idua,iduc, &
                  ibco,ibcy,ioco,iocy,kount,dtadv,nlatj,&
                  saverad,ntrac,ilg,il1,il2,ilev,lev, &
  ! The following are used by gas-phase chemistry when it is active.
                  chnrya, chnryb, irnpos, wflxrow )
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
  call clouds18(ccld, cldrow, rhrow, clwrow, cicrow, &
                      wcdw, wcdi, radeqvw, radeqvi, cldcdd, eta, &
                      shj, dz, qlwc, qiwc, throw(1,2), hrow(1,2), &
                      zclf, zcdn, sclfrow, scdnrow, slwcrow, &
#if defined (pla)
#if defined (pfrc)
                 pressg, tcvrow, bcicfrow, &
#else
                 pressg, tcvrow, bcicrow, &
#endif
#else
                 pressg, tcvrow, xrow(1,2,ibcy), &
#endif
                      il1,il2,ilg,ilev,lev,ipam)
  !
  call calcanu2(anu,      & ! output
                ccld, qcwvar, il1, il2, ilg, ilev, lev, mcica)  ! input
  !
  if (switch_gas_chem) then
  ! * Save cloud fractions for chemistry in case radiation is not called
  ! * at every timestep.
    clifrow(il1:il2,1:ilev) = ccld(il1:il2,1:ilev)
  endif

  do l=1,ilev
    do il=il1,il2
      dtodt         = (throw(il,l+1)-tprow(il,l))*rcdt
      dqodt         = ( qrow(il,l+1)-qprow(il,l))*rcdt
#if defined (tprhsc)
      ttpprow(il,l) = ttpprow(il,l) + dtodt*saverad
#endif
#if defined (qprhsc)
      qtpprow(il,l) = qtpprow(il,l) + dqodt*saverad
#endif
      ttpprol(il,l) = dtodt
      qtpprol(il,l) = dqodt
    end do
  end do
  !
#if defined (xprhsc)
      do n=1,ntrac
        do l=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,l+1,n)-xprow(il,l,n))*rcdt
            xtpprow(il,l,n) = xtpprow(il,l,n) + dxodt*saverad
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
  call thcal4 (throwx,tfrow,throw(1,2),gtrow, &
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
                  rainsc,pressg,tcvrow,pbltrow,dshj,shj,           &
                  sgj,shtj(1,2),sgbj,tfrow(1,2),wstrol,            &
                  utendcv,vtendcv,shtj,xrow,                       &
                  dqldt,zxql,rgasv,hno3phs,nh3phs,nh4phs,          &
                  co2chm,ozchm,sso3row,sshprow,                    &
                  sdo3row,sdhprow, phsrow, phdrow,                 &
                  caperow, bcdrow, bcsrow, tcdrow, tcsrow,cdcbrow, &
                  cscbrow,depbrol, bcdrol, tcdrol,                 &
                  wdd4row,wdd6row,wds4row,wds6row,                 &
                  clcvrow,qfxrow,tfxrow,wdddrow,                   &
                  wddbrow,wddorow,wddsrow,wdsdrow,wdsbrow,wdsorow, &
                  wdssrow,                                         &
                  cbmfrol,cqfxrow,chfxrow,sclfrow,scdnrow,slwcrow, &
                  cvmcrow,dmcrow,smcrow,dmcurow,dmcdrow,cinhrow,   &
                  tprow,tcrow,qprow,qcrow,xprow,xcrow,             &
                  cscbrol, cdcbrol, dmcrol,                        &
                  ilev,ilev-1,lev,ilg,il1,il2,                     &
                  rgas,grav,cpres,delt,dtadv,jlat,kount,           &
                  isvchem,isvconv,saverad,ifizcon,                 &
                  ntrac,itrac,itrphs,itrcch,                       &
                  iso2,iso4,ihpo,issa,issc,idua,iduc,ibco,ibcy,    &
                  ioco,iocy,ipam,lstag,                            &
                  chnrya, chnryb, irnpos, wflxrow)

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
        voacrow(il)=voacrow(il)+min(voabrd2(il),0.)*saverad
        vbccrow(il)=vbccrow(il)+min(vbcbrd2(il),0.)*saverad
        vascrow(il)=vascrow(il)+min(vasbrd2(il),0.)*saverad
        vmdcrow(il)=vmdcrow(il)+min(vmdbrd2(il),0.)*saverad
        vsscrow(il)=vsscrow(il)+min(vssbrd2(il),0.)*saverad
      end do
#endif
#endif
  !
  !     * store detrained water in this timestep.
  !
  zdetrow(il1:il2, 1:ilev) = dtadv * dqldt(il1:il2, 1:ilev)

  do l=1,ilev
    do il=il1,il2
#if defined (tprhsc)
          ttpmrow(il,l) = ttpmrow(il,l) + tprow(il,l)*saverad
          ttpcrow(il,l) = ttpcrow(il,l) + tcrow(il,l)*saverad
#endif
      txrow  (il,l) = throw(il,l+1)
#if defined (qprhsc)
          qtpmrow(il,l) = qtpmrow(il,l) + qprow(il,l)*saverad
          qtpcrow(il,l) = qtpcrow(il,l) + qcrow(il,l)*saverad
#endif
      qxrow  (il,l) = qrow(il,l+1)
#if defined (uprhsc)
          duodt         = ( urow(il,l)-ucrow(il,l))*rcdt
          utpcrow(il,l) = utpcrow(il,l) + duodt*saverad
          uxrow  (il,l) = urow(il,l)
#endif
#if defined (vprhsc)
          dvodt         = ( vrow(il,l)-vcrow(il,l))*rcdt
          vtpcrow(il,l) = vtpcrow(il,l) + dvodt*saverad
          vxrow  (il,l) = vrow(il,l)
#endif
      ttpmrol(il,l) = tprow(il,l)
      ttpcrol(il,l) = tcrow(il,l)
      qtpmrol(il,l) = qprow(il,l)
      qtpcrol(il,l) = qcrow(il,l)
    end do
  end do
  !
#if defined (xprhsc)
      do n=1,ntrac
        do l=1,ilev
          do il=il1,il2
            xtpmrow(il,l,n) = xtpmrow(il,l,n) + xprow(il,l,n)*saverad
            xtpcrow(il,l,n) = xtpcrow(il,l,n) + xcrow(il,l,n)*saverad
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
    pcprow (i) = pcprow (i) + prerow(i)*saverad
    pcpcrow(i) = pcpcrow(i) + raindc(i)*saverad
    pcpsrow(i) = pcpsrow(i) + rainsc(i)*saverad
    !
    pcp3hrow (i) = pcp3hrow (i) + prerow(i)*save3hr
    pcpc3hrow(i) = pcpc3hrow(i) + raindc(i)*save3hr
    pcpl3hrow(i) = pcpl3hrow(i) + rainls(i)*save3hr
    pcps3hrow(i) = pcps3hrow(i) + rainsc(i)*save3hr

    !         * sample the precipitation

    pcprol(i)  = prerow(i)
    pcpcrol(i) = raindc(i)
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
      pchfrow(i)    = pchfrow(i) + raindc(i)*savehf
      plhfrow(i)    = plhfrow(i) + rainls(i)*savehf
      pshfrow(i)    = pshfrow(i) + rainsc(i)*savehf
    end do
  end if
#if defined (carbon)
#if defined (specified_co2)
        xrow(1:ilg,2:ilev+1,ico2) = rmco2
#endif
#endif
!
! =============================================================================
! Call the interface to gas-phase chemistry, when switch_gas_chem = TRUE
  if (switch_gas_chem) then

  ! * Distribute the aircraft emissions across the model levels
    call acemlev (acemphs, acemrow, pressg, shtj, throw, rgas, &
                  grav, ilg, il1, il2, ilev, lev)

  ! * Interpolate specified stratospheric aerosols onto model levels
    call ssadlev (ssadphs, ssadrow, pressg, shj, ilev, il1, il2, ilg)

  ! * Interpolate sulphate field onto model levels
    call sfsalev (sfsaphs, sfsarow, pressg, shj, ilev, il1, il2, ilg)

  ! * Call the gas-phase chemistry. Subroutine chem3.F90 is the main interface
  ! * to the gas-phase chemistry code.
  ! * The gas-phase chemistry includes emissions and dry deposition.
    call chem3 (xrow, qrow, heatch, chltrow, chlsrow, chdgrow, csadrow, &
                wflxrow, emisln, acemphs, sfemrow, vddprow, vdsfrow,    &
                sfsaphs, clifrow, csalrol, ssadphs, pressg,    &
                shj, shtj, throw, tfrow, cszchem, rjvtab1, rjvtab2,     &
                qo3c, qpref, qzenang, qo3srat, qralb, jpidx1, jpidx2,   &
                dtadv, savetr, iday, kount, il1, il2, ilg, ilev, lev,   &
                msg, ntrac, nbs, linto3, lpphc)

    ! * Take copy of ozone in lowest model layer for high-frequency output
    schmrow(il1:il2) = xrow(il1:il2,lev,ito3)
  endif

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
            call kissvec(iseedrow(1,1),iseedrow(1,2), &
                    iseedrow(1,3),iseedrow(1,4), &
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
 cldrow, shj, shtj, clwrow, cicrow, &
                         unotnd, pressg, iseedrow, &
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
    call ozon15(ozphs,oztop,ozrow,pressg,shtj,shj, &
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
                                    w055_vtau_sa_rol, &
                                    w110_vtau_sa_rol, &
                                    w055_ext_gcm_sa_rol, &
                                    w110_ext_gcm_sa_rol, &
                                    sw_ext_sa_row, & ! input
                                    sw_ssa_sa_row, &
                                    sw_g_sa_row, &
                                    lw_ext_sa_row, &
                                    lw_ssa_sa_row, &
                                    w055_ext_sa_row, &
                                    w110_ext_sa_row, &
                                    pressure_sa_row, &
                                    shtj, &
                                    shj, &
                                    dz, &
                                    troprow, &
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
      call cloud_props_3d(rliqrol,ricerol,cliqrol, & ! output
 cicerol,rlncrol, &
                     clw_sub, cic_sub, rel_sub, & ! input
 rei_sub, cldcdd, &
                     cldwatmin, ilg, il1, il2, ilev, &
                     nxloc)

! compute the cloud top effective radius for liquid and ice clouds

      call cloud_top_props(reliqrol,reicerol,cldliqrol, & ! output
 cldicerol,ctlncrol, &
                      cllncrol, &
                      clw_sub, cic_sub, rel_sub, & ! input
 rei_sub, cldcdd, dz, &
                      cldwatmin, ilg, il1, il2, ilev, &
                      nxloc)
#endif
#if defined (use_mcica)
      call total_cld_frac2(cldtrol,cldorol,clwtrol,cictrol, & ! output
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
         cldorol(il)=cldtrol(il)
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
    call thcal4 (throwx,tfrow,unotnd,gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
#if defined (pla)
#if defined (pfrc)
#if defined (amradfrc)
      aerin(:,:,1)=amldfrow
      aerin(:,:,2)=reamfrow
      aerin(:,:,3)=veamfrow
      aerin(:,:,4)=fr1frow
      aerin(:,:,5)=fr2frow
#else
      aerin(:,:,1)=amldrow
      aerin(:,:,2)=reamrow
      aerin(:,:,3)=veamrow
      aerin(:,:,4)=fr1row
      aerin(:,:,5)=fr2row
#endif
#if defined (ssradfrc)
      aerin(:,:,6)=ssldfrow
      aerin(:,:,7)=ressfrow
      aerin(:,:,8)=vessfrow
#else
      aerin(:,:,6)=ssldrow
      aerin(:,:,7)=ressrow
      aerin(:,:,8)=vessrow
#endif
#if defined (dsradfrc)
      aerin(:,:,9)=dsldfrow
      aerin(:,:,10)=redsfrow
      aerin(:,:,11)=vedsfrow
#else
      aerin(:,:,9)=dsldrow
      aerin(:,:,10)=redsrow
      aerin(:,:,11)=vedsrow
#endif
#if defined (bcradfrc)
      aerin(:,:,12)=bcldfrow
      aerin(:,:,13)=rebcfrow
      aerin(:,:,14)=vebcfrow
#else
      aerin(:,:,12)=bcldrow
      aerin(:,:,13)=rebcrow
      aerin(:,:,14)=vebcrow
#endif
#if defined (ocradfrc)
      aerin(:,:,15)=ocldfrow
      aerin(:,:,16)=reocfrow
      aerin(:,:,17)=veocfrow
#else
      aerin(:,:,15)=ocldrow
      aerin(:,:,16)=reocrow
      aerin(:,:,17)=veocrow
#endif
#else
      aerin(:,:,1)=amldrow
      aerin(:,:,2)=reamrow
      aerin(:,:,3)=veamrow
      aerin(:,:,4)=fr1row
      aerin(:,:,5)=fr2row
      aerin(:,:,6)=ssldrow
      aerin(:,:,7)=ressrow
      aerin(:,:,8)=vessrow
      aerin(:,:,9)=dsldrow
      aerin(:,:,10)=redsrow
      aerin(:,:,11)=vedsrow
      aerin(:,:,12)=bcldrow
      aerin(:,:,13)=rebcrow
      aerin(:,:,14)=vebcrow
      aerin(:,:,15)=ocldrow
      aerin(:,:,16)=reocrow
      aerin(:,:,17)=veocrow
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
    call raddriv10(hrsrow, hrlrow, hrscrow, hrlcrow, &
                     hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row, &
                     hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow, &
                     fsaurol,fsadrol,flaurol,fladrol, &
                     fscurol,fscdrol,flcurol,flcdrol, &
                     fsgrol, fsdrol, fsfrol, fsvrol, fsirol, &
                     fdlrol, flgrol, fdlcrol, csbrol, clbrol, &
                     fsrrol, fsrcrol, olrrol, olrcrol, &
                     parrol, csdrol, csfrol, fslorol, &
                     fsamrol, flamrol, fsorol, &
                     fsdbrol, fsfbrol, csdbrol, csfbrol, fssbrol, &
                     fsscbrol,wrkarol,wrkbrol, &
                     fsgrot, fsdrot, fsfrot, fsvrot, fsirot, &
                     fdlrot, flgrot, fdlcrot, csbrot, clbrot, &
                     parrot, csdrot, csfrot, &
                     fsdbrot, fsfbrot, csdbrot, csfbrot, fssbrot, &
                     fsscbrot,tbndrol,ea55rol, &
                     shtj, tfrow, shj, dshj, dz, unotnd, ozphs(1,2), &
                     qc, co2rox, ch4rox, n2orox, &
                     f11rox, f12rox, f113rox, f114rox, &
                     ccld, rhc, anu, eta, aerin, idimr, ipam, &
                     exb1rol,exb2rol,exb3rol,exb4rol,exb5rol,exbtrol, &
                     odb1rol,odb2rol,odb3rol,odb4rol,odb5rol,odbtrol,odbvrol, &
                     ofb1rol,ofb2rol,ofb3rol,ofb4rol,ofb5rol,ofbtrol, &
                     abb1rol,abb2rol,abb3rol,abb4rol,abb5rol,abbtrol, &
                     exs1rol,exs2rol,exs3rol,exs4rol,exs5rol,exstrol, &
                     ods1rol,ods2rol,ods3rol,ods4rol,ods5rol,odstrol,odsvrol, &
                     ofs1rol,ofs2rol,ofs3rol,ofs4rol,ofs5rol,ofstrol, &
                     abs1rol,abs2rol,abs3rol,abs4rol,abs5rol,abstrol, &
                     isvaod,imam, &
                     salbrol, csalrol, pressg, gtrow, oztop, cszrow, &
                     solv, iexplvol, ivtau, vtaurow, troprow, &
                     sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa, &
                     emisrow, cldtrol, radj, wcdw, &
                     rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
                     salbrot, csalrot, emisrot, gtrot, farerot, &
                     colnum_sw, colnum_lw, max_sam, iseedrow, &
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
 phisrow, & ! geopotential height of surface
 pressg, & ! surface pressure ! 2d input
 cszrow, & ! cosine of solar zenith angle
 gtrow, & ! surface temperature
 farerot(:,iowat), & ! open ocean fraction
 emisrow, & ! surface emissivity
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
               rmixrow(il,k) = rmixrow(il,k)+rmixrol(il,k)*savecosp
               smixrow(il,k) = smixrow(il,k)+smixrol(il,k)*savecosp
               rrefrow(il,k) = rrefrow(il,k)+rrefrol(il,k)*savecosp
               srefrow(il,k) = srefrow(il,k)+srefrol(il,k)*savecosp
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
        hrslte(il,l)=hrsrow(il,l)
        hrllte(il,l)=hrlrow(il,l)
      end do
      end do
!
!     * updating tfrow to be consistent with modified throw.
!
      call thcal4 (throwx,tfrow,unotnd,gtrow, &
              shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
!
      call mamrad4(hrsrow, hrlrow, &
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
        fsanrol(il) = dshj(il,1) * (hrsrow(il,1)-hrslte(il,1))
        flanrol(il) = dshj(il,1) * (hrlrow(il,1)-hrllte(il,1))
      end do
!
!     * process remaining levels and accumulate sigma vertical integrals.
!
      do l=2,ilev
      do il=il1,il2
        fsanrol(il) = fsanrol(il)+dshj(il,l)*(hrsrow(il,l)-hrslte(il,l))
        flanrol(il) = flanrol(il)+dshj(il,l)*(hrlrow(il,l)-hrllte(il,l))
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
        fsanrol(il) = 0.
        flanrol(il) = 0.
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
                             + rdtrom_r(il1:il2,1:ilev,nrf)
            call thcal4 (throw_r, tfrow_r, wrk_r, gtrow, &
                    shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
          else
            call thcal4 (throw_r, tfrow_r, unotnd, gtrow, &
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
        aerin(:,:,1)=amldrow
        aerin(:,:,2)=reamrow
        aerin(:,:,3)=veamrow
        aerin(:,:,4)=fr1row
        aerin(:,:,5)=fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=reamrow
        aerin(:,:,3)=veamrow
        aerin(:,:,4)=fr1row
        aerin(:,:,5)=fr2row
      else if (nint(rmso4i)==0 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=sulirow
        aerin(:,:,2)=rsuirow
        aerin(:,:,3)=vsuirow
        aerin(:,:,4)=f1surow
        aerin(:,:,5)=f2surow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=bclirow
        aerin(:,:,2)=rbcirow
        aerin(:,:,3)=vbcirow
        aerin(:,:,4)=f1bcrow
        aerin(:,:,5)=f2bcrow
      else if (nint(rmso4i)==1 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=oclirow
        aerin(:,:,2)=rocirow
        aerin(:,:,3)=vocirow
        aerin(:,:,4)=f1ocrow
        aerin(:,:,5)=f2ocrow
      else
        call xit('PHYSICI',-41)
      end if
      aerin(:,:,6)=ssldrow*rmss
      aerin(:,:,7)=ressrow*rmss
      aerin(:,:,8)=vessrow*rmss
      aerin(:,:,9)=dsldrow*rmdu
      aerin(:,:,10)=redsrow*rmdu
      aerin(:,:,11)=vedsrow*rmdu
      aerin(:,:,12)=bcldrow*rmbc
      aerin(:,:,13)=rebcrow*rmbc
      aerin(:,:,14)=vebcrow*rmbc
      aerin(:,:,15)=ocldrow*rmoc
      aerin(:,:,16)=reocrow*rmoc
      aerin(:,:,17)=veocrow*rmoc
#else
      if (nint(rmso4i)==1 .and. nint(rmbci)==1 &
 .and. nint(rmoci)==1) then
        aerin(:,:,1)=amldfrow
        aerin(:,:,2)=reamfrow
        aerin(:,:,3)=veamfrow
        aerin(:,:,4)=fr1frow
        aerin(:,:,5)=fr2frow
      else if (nint(rmso4i)==0 .and. nint(rmbci)==0 &
 .and. nint(rmoci)==0) then
        aerin(:,:,1)=0.
        aerin(:,:,2)=reamfrow
        aerin(:,:,3)=veamfrow
        aerin(:,:,4)=fr1frow
        aerin(:,:,5)=fr2frow
      else
        call xit('PHYSICI',-42)
      end if
      aerin(:,:,6)=ssldfrow*rmss
      aerin(:,:,7)=ressfrow*rmss
      aerin(:,:,8)=vessfrow*rmss
      aerin(:,:,9)=dsldfrow*rmdu
      aerin(:,:,10)=redsfrow*rmdu
      aerin(:,:,11)=vedsfrow*rmdu
      aerin(:,:,12)=bcldfrow*rmbc
      aerin(:,:,13)=rebcfrow*rmbc
      aerin(:,:,14)=vebcfrow*rmbc
      aerin(:,:,15)=ocldfrow*rmoc
      aerin(:,:,16)=reocfrow*rmoc
      aerin(:,:,17)=veocfrow*rmoc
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

             vtaurow_r(:)        = vtaurow(:)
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

          call raddriv10(hrsrow_r(1,1,nrf), hrlrow_r(1,1,nrf), &
                    hrscrow_r(1,1,nrf), hrlcrow_r(1,1,nrf), &
               hrsh2orow_r, hrso3row_r, hrsco2row_r, &
               hrso2row_r,  hrsch4row_r, &
               hrlh2orow_r, hrlo3row_r, hrlco2row_r, &
               hrlch4row_r, hrln2orow_r, &
  fsaurol_r(1,1,nrf),fsadrol_r(1,1,nrf),flaurol_r(1,1,nrf), &
  fladrol_r(1,1,nrf),fscurol_r(1,1,nrf),fscdrol_r(1,1,nrf), &
  flcurol_r(1,1,nrf),flcdrol_r(1,1,nrf), &
               fsgrol_r(1,nrf),fsdrol_r,fsfrol_r,fsvrol_r, &
               fsirol_r, &
               fdlrol_r(1,nrf), flgrol_r(1,nrf), fdlcrol_r(1,nrf), &
               csbrol_r(1,nrf), clbrol_r(1,nrf), &
               fsrrol_r(1,nrf), fsrcrol_r(1,nrf), olrrol_r(1,nrf), &
               olrcrol_r(1,nrf), &
               parrol_r, csdrol_r, csfrol_r, fslorol_r(1,nrf), &
               fsamrol_r, &
               flamrol_r, fsorol_r(1,nrf), &
               fsdbrol_r, fsfbrol_r, csdbrol_r, csfbrol_r, &
               fssbrol_r, fsscbrol_r, wrkarol_r, wrkbrol_r, &
               fsgrot_r(1,1,nrf), fsdrot_r, fsfrot_r, fsvrot_r, &
               fsirot_r, fdlrot_r, flgrot_r(1,1,nrf), fdlcrot_r, &
               csbrot_r(1,1,nrf), clbrot_r(1,1,nrf), &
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
            salbrol, csalrol, pressg, gtrow, oztop, cszrow, &
               solv, iexplvol, ivtau, vtaurow_r, troprow, &
               sw_ext_sa_r, sw_ssa_sa_r, sw_g_sa_r, lw_abs_sa_r, &
               emisrow, cldtrol, radj, wcdw, &
               rel_sub, rei_sub, clw_sub, cic_sub, ncldy, &
               salbrot, csalrot, emisrot, gtrot, farerot, &
            colnum_sw, colnum_lw, max_sam, iseedrow, &
               lcsw, lclw, il1, il2, ilg, ilev, lev, nxloc, im, &
            solar_c_t, cldwatmin, ivers, jlat, kount, &
            mcica, iradforce, irad_flux_profs, iactive_rt, &
            itilerad, switch_solar_refraction, switch_zero_thermal_source)

          do il=il1,il2
            !--- assign "ROL_R" variables as needed.
            fssfact           = max((fsvrol_r(il)+fsirol_r(il)), zero)
            fssrol_r(il,nrf)  = fssfact
            csdf              = csdrol_r(il) + csfrol_r(il)
            fsscrol_r(il,nrf) = max(csdf, zero)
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
      call compute_cld_tau(wrkbrol, cldarol, & ! output
 clw_sub, cic_sub, rel_sub, rei_sub, dz, & ! input
 wrkarol,cldwatmin, ilg, il1, il2, ilev, &
                      nxloc, nbs)

       cldarow(il)= cldarow(il) + cldarol(il) * saverad
#endif

  !
  !     * accumulate other radiation diagnostic fields.
  !
  cpograv=cpres/grav
  do il=il1,il2
    const      = cpograv*pressg(il)
    fsorow(il)= fsorow(il) + (max(fsorol(il), zero)) * saverad
    flamrow(il)= flamrow(il) + flamrol(il)*saverad
    fsamrow(il)= fsamrow(il) + fsamrol(il)*saverad
    flanrow(il)= flanrow(il) + const*flanrol(il)*saverad
    fsanrow(il)= fsanrow(il) + const*fsanrol(il)*saverad
    fslorow(il)= fslorow(il) + fslorol(il)*saverad
    fsgfact    = max(fsgrol(il), zero)
    fsgrow(il) = fsgrow(il) + fsgfact*saverad
    !
    !       * the input solar radiation is stored in "OFSG" for the
    !       * purposes of the coupled ocean model.
    !
    ofsgrol(il)= ofsgrol(il)+ fsgfact*savebeg
    fsgirol(il)= fsgirol(il)+ fsgrot(il,iosic)*savebeg
    fsgorol(il)= fsgorol(il)+ fsgrot(il,iowat)*savebeg
    fsdrow(il) = fsdrow(il) + (max(fsdrol(il), zero)) * saverad
    fsvrow(il) = fsvrow(il) + (max(fsvrol(il), zero)) * saverad
    fssfact    = max((fsvrol(il)+fsirol(il)), zero)
    fssrow(il) = fssrow(il) + fssfact * saverad
    fdlrow(il) = fdlrow(il) + fdlrol(il) * saverad
    flgrow(il) = flgrow(il)  + flgrol(il)  * saverad
    cldtrow(il)= cldtrow(il) + cldtrol(il) * saverad
    cldorow(il)= cldorow(il) + cldorol(il) * saverad
    clwtrow(il)= clwtrow(il) + clwtrol(il) * saverad
    cictrow(il)= cictrow(il) + cictrol(il) * saverad
    fsrrow(il) = fsrrow (il) + (max(fsrrol (il), zero)) * saverad
    fsrcrow(il)= fsrcrow(il) + (max(fsrcrol(il), zero)) * saverad
    olrrow(il) = olrrow (il) + olrrol(il)  * saverad
    olrcrow(il)= olrcrow(il) + olrcrol(il) * saverad
    fsgcfact   = max(csbrol(il), zero)
    csdf       = csdrol (il) + csfrol(il)
    fsgcrow(il)= fsgcrow(il) + fsgcfact * saverad
    flgcrow(il)= flgcrow(il) + clbrol(il) * saverad
    fsscrow(il)= fsscrow(il) + (max(csdf, zero))       * saverad
    fsdcrow(il)= fsdcrow(il) + (max(csdrol(il), zero)) * saverad
    fdlcrow(il)= fdlcrow(il) + fdlcrol(il) * saverad
    !
    cldt3hrow(il)=cldt3hrow(il) + cldtrol(il)*save3hr
    fdl3hrow (il)=fdl3hrow (il) + fdlrol (il)*save3hr
    fdlc3hrow(il)=fdlc3hrow(il) + fdlcrol(il)*save3hr
    flg3hrow (il)=flg3hrow (il) + flgrol (il)*save3hr
    fss3hrow (il)=fss3hrow (il) + fssfact    *save3hr
    fssc3hrow(il)=fssc3hrow(il) + (max(csdf, zero))      * save3hr
    fsd3hrow (il)=fsd3hrow (il) + (max(fsdrol(il), zero))* save3hr
    fsg3hrow (il)=fsg3hrow (il) + fsgfact    *save3hr
    fsgc3hrow(il)=fsgc3hrow(il) + fsgcfact   *save3hr

    olr3hrow(il)  = olr3hrow (il)  + olrrol(il)*save3hr
    fsr3hrow(il)  = fsr3hrow (il) &
                        + (max(fsrrol (il), zero))*save3hr
    olrc3hrow(il) = olrc3hrow (il) + olrcrol(il) * save3hr
    fsrc3hrow(il) = fsrc3hrow(il) &
                        + (max(fsrcrol(il), zero))*save3hr
    fso3hrow(il)  = fso3hrow(il) + (max(fsorol(il), zero)) * save3hr
    clwt3hrow(il) = clwt3hrow(il) + clwtrol(il) * save3hr
    cict3hrow(il) = cict3hrow(il) + cictrol(il) * save3hr

    fssrol (il)    = fssfact
    fsscrol(il)    = max(csdf, zero)
    fsgcrol(il)    = fsgcfact

    baltrol(il)    = max(fsorol(il)-fsrrol(il)-olrrol(il), zero)

  end do

#if defined(rad_flux_profs)
! accumulate radiative flux profiles
      do l = 1, ilev+2
         do il = il1, il2
            fsaurow(il,l) = fsaurow(il,l) + fsaurol(il,l)*saverad
            fsadrow(il,l) = fsadrow(il,l) + fsadrol(il,l)*saverad
            flaurow(il,l) = flaurow(il,l) + flaurol(il,l)*saverad
            fladrow(il,l) = fladrow(il,l) + fladrol(il,l)*saverad
            fscurow(il,l) = fscurow(il,l) + fscurol(il,l)*saverad
            fscdrow(il,l) = fscdrow(il,l) + fscdrol(il,l)*saverad
            flcurow(il,l) = flcurow(il,l) + flcurol(il,l)*saverad
            flcdrow(il,l) = flcdrow(il,l) + flcdrol(il,l)*saverad
         end do ! il
      end do ! l
#endif

#if defined (explvol)
      if (ivtau == 2) then
         do il = il1, il2
            w055_vtau_sa_row(il) = w055_vtau_sa_row(il) &
                            + w055_vtau_sa_rol(il)*saverad
            w110_vtau_sa_row(il) = w110_vtau_sa_row(il) &
                            + w110_vtau_sa_rol(il)*saverad
         end do ! il

         do l = 1, ilev
          do il = il1, il2
            w055_ext_gcm_sa_row(il,l) = w055_ext_gcm_sa_row(il,l) &
                                + w055_ext_gcm_sa_rol(il,l)*saverad
            w110_ext_gcm_sa_row(il,l) = w110_ext_gcm_sa_row(il,l) &
                                + w110_ext_gcm_sa_rol(il,l)*saverad
          end do ! il
         end do ! l
       end if
#endif

#if defined (aodpth)
        do il=il1,il2
            exb1row(il) = exb1row(il) + exb1rol(il)*saverad
            exb2row(il) = exb2row(il) + exb2rol(il)*saverad
            exb3row(il) = exb3row(il) + exb3rol(il)*saverad
            exb4row(il) = exb4row(il) + exb4rol(il)*saverad
            exb5row(il) = exb5row(il) + exb5rol(il)*saverad
            exbtrow(il) = exbtrow(il) + exbtrol(il)*saverad
            odb1row(il) = odb1row(il) + odb1rol(il)*saverad
            odb2row(il) = odb2row(il) + odb2rol(il)*saverad
            odb3row(il) = odb3row(il) + odb3rol(il)*saverad
            odb4row(il) = odb4row(il) + odb4rol(il)*saverad
            odb5row(il) = odb5row(il) + odb5rol(il)*saverad
            odbtrow(il) = odbtrow(il) + odbtrol(il)*saverad
            odbvrow(il) = odbvrow(il) + odbvrol(il)*saverad
            ofb1row(il) = ofb1row(il) + ofb1rol(il)*saverad
            ofb2row(il) = ofb2row(il) + ofb2rol(il)*saverad
            ofb3row(il) = ofb3row(il) + ofb3rol(il)*saverad
            ofb4row(il) = ofb4row(il) + ofb4rol(il)*saverad
            ofb5row(il) = ofb5row(il) + ofb5rol(il)*saverad
            ofbtrow(il) = ofbtrow(il) + ofbtrol(il)*saverad
            abb1row(il) = abb1row(il) + abb1rol(il)*saverad
            abb2row(il) = abb2row(il) + abb2rol(il)*saverad
            abb3row(il) = abb3row(il) + abb3rol(il)*saverad
            abb4row(il) = abb4row(il) + abb4rol(il)*saverad
            abb5row(il) = abb5row(il) + abb5rol(il)*saverad
            abbtrow(il) = abbtrow(il) + abbtrol(il)*saverad
!
            exs1row(il) = exs1row(il) + exs1rol(il)*saverad
            exs2row(il) = exs2row(il) + exs2rol(il)*saverad
            exs3row(il) = exs3row(il) + exs3rol(il)*saverad
            exs4row(il) = exs4row(il) + exs4rol(il)*saverad
            exs5row(il) = exs5row(il) + exs5rol(il)*saverad
            exstrow(il) = exstrow(il) + exstrol(il)*saverad
            ods1row(il) = ods1row(il) + ods1rol(il)*saverad
            ods2row(il) = ods2row(il) + ods2rol(il)*saverad
            ods3row(il) = ods3row(il) + ods3rol(il)*saverad
            ods4row(il) = ods4row(il) + ods4rol(il)*saverad
            ods5row(il) = ods5row(il) + ods5rol(il)*saverad
            odstrow(il) = odstrow(il) + odstrol(il)*saverad
            odsvrow(il) = odsvrow(il) + odsvrol(il)*saverad
            ofs1row(il) = ofs1row(il) + ofs1rol(il)*saverad
            ofs2row(il) = ofs2row(il) + ofs2rol(il)*saverad
            ofs3row(il) = ofs3row(il) + ofs3rol(il)*saverad
            ofs4row(il) = ofs4row(il) + ofs4rol(il)*saverad
            ofs5row(il) = ofs5row(il) + ofs5rol(il)*saverad
            ofstrow(il) = ofstrow(il) + ofstrol(il)*saverad
            abs1row(il) = abs1row(il) + abs1rol(il)*saverad
            abs2row(il) = abs2row(il) + abs2rol(il)*saverad
            abs3row(il) = abs3row(il) + abs3rol(il)*saverad
            abs4row(il) = abs4row(il) + abs4rol(il)*saverad
            abs5row(il) = abs5row(il) + abs5rol(il)*saverad
            abstrow(il) = abstrow(il) + abstrol(il)*saverad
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
      ttg(il,l) = ttg(il,l) + hrsrow(il,l) + hrlrow(il,l)
      tbndrow(il,l) = tbndrow(il,l) + tbndrol(il,l)*saverad
      ea55row(il,l) = ea55row(il,l) + ea55rol(il,l)*saverad
#if (defined (tprhsc) || defined (radforce))
            ttpsrow(il,l) = ttpsrow(il,l)+hrsrow(il,l)*saverad
            ttplrow(il,l) = ttplrow(il,l)+hrlrow(il,l)*saverad
            ttscrow(il,l) = ttscrow(il,l)+hrscrow(il,l)*saverad
            ttlcrow(il,l) = ttlcrow(il,l)+hrlcrow(il,l)*saverad
#endif
      ttpsrol(il,l) = hrsrow(il,l)
      ttplrol(il,l) = hrlrow(il,l)
      ttscrol(il,l) = hrscrow(il,l)
      ttlcrol(il,l) = hrlcrow(il,l)
    end do
  end do ! loop 350
#if defined (radforce)
!
      if (rf_adj) then
        !--- adjusted radiative forcing
        do nrf=1,nrfp
          do il=il1,il2
            ll=max(kthrol(il),1)
            !--- update t_*-t_o above the tropopause
            !--- note: stratosphere in levels 1:kthrol(il)
            rdtrol_r(il,1:ll,nrf) = &
          (hrsrow_r(il,1:ll,nrf) + hrlrow_r(il,1:ll,nrf) &
         - hrsrow  (il,1:ll)     - hrlrow  (il,1:ll) ) * 2.0*delt
            !--- zero out t_* - t_o below the tropopause
            !--- troposphere in levels kthrol(il)+1:ilev
            ll=min(kthrol(il)+1,ilev)
            rdtrol_r(il,ll:ilev,nrf) = 0.0
          end do
        end do
      else
        !--- instantaneous radiative forcing
        !--- zero out array holding t_* - t_o
        rdtrol_r(:,:,:)=0.0
      end if

      do nrf=1,nrfp
! accumulate radiative flux profiles from secondary radiation calls
         do l=1,ilev+2
          do il=il1,il2
            fsaurow_r(il,l,nrf) = fsaurow_r(il,l,nrf) &
                           + fsaurol_r(il,l,nrf)*saverad
            fsadrow_r(il,l,nrf) = fsadrow_r(il,l,nrf) &
                           + fsadrol_r(il,l,nrf)*saverad
            flaurow_r(il,l,nrf) = flaurow_r(il,l,nrf) &
                           + flaurol_r(il,l,nrf)*saverad
            fladrow_r(il,l,nrf) = fladrow_r(il,l,nrf) &
                           + fladrol_r(il,l,nrf)*saverad
            fscurow_r(il,l,nrf) = fscurow_r(il,l,nrf) &
                           + fscurol_r(il,l,nrf)*saverad
            fscdrow_r(il,l,nrf) = fscdrow_r(il,l,nrf) &
                           + fscdrol_r(il,l,nrf)*saverad
            flcurow_r(il,l,nrf) = flcurow_r(il,l,nrf) &
                           + flcurol_r(il,l,nrf)*saverad
            flcdrow_r(il,l,nrf) = flcdrow_r(il,l,nrf) &
                           + flcdrol_r(il,l,nrf)*saverad
          end do ! il
         end do ! l

        !--- accumulate delta t from secondary radiation calls
        do l=1,ilev
        do il=il1,il2
            !--- temperature anomaly
            rdtrow_r(il,l,nrf) = rdtrow_r(il,l,nrf) + &
                            rdtrol_r(il,l,nrf) * saverad
        end do
        end do
      end do
#endif
#if (defined(xtrals) && (defined(use_cosp) || defined(use_mcica)))
      do il = il1, il2
         reliqrow(il)  = reliqrow(il) &
                  + (reliqrol(il)*cldliqrol(il))*saverad

         reicerow(il)  = reicerow(il) &
                  + (reicerol(il)*cldicerol(il))*saverad

         ctlncrow(il)  = ctlncrow(il) &
                  + (ctlncrol(il)*cldliqrol(il))*saverad

         cllncrow(il)  = cllncrow(il) &
                  + (cllncrol(il)*cldliqrol(il))*saverad

         cldliqrow(il) = cldliqrow(il) + cldliqrol(il)*saverad
         cldicerow(il) = cldicerow(il) + cldicerol(il)*saverad
      end do ! il

      do l = 1, ilev
         do il = il1, il2
            rliqrow(il,l) = rliqrow(il,l) &
                     + (rliqrol(il,l)*cliqrol(il,l))*saverad
            ricerow(il,l) = ricerow(il,l) &
                     + (ricerol(il,l)*cicerol(il,l))*saverad

            rlncrow(il,l) = rlncrow(il,l) &
                     + (rlncrol(il,l)*cliqrol(il,l))*saverad

            cliqrow(il,l) = cliqrow(il,l) + cliqrol(il,l)*saverad
            cicerow(il,l) = cicerow(il,l) + cicerol(il,l)*saverad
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
    if (sicnrow(i)>0.) then
      slimrol(i) = slimrol(i) - 4.*sbc*emisrot(i,iosic)* &
                       (gtrot(i,iosic)**3)*savebeg
      slimrlw(i) = slimrlw(i) - 4.*sbc*emisrot(i,iosic)* &
                       (gtrot(i,iosic)**3)*savebeg
    end if
  end do
  !====================================================================
     call sfcproc2( hfsrol, hflrol, qfsrol,tfxrow,  qfxrow, &
                    hfsrot, cdmrot, qgrot, qfsrot,          &
                     qgrow,    cdh,    cdm, efrow, gsnorow, &
                   rof3hrol, pcpn3hrow,                     &
                        fc,     fg,    fcs,    fgs,         &
                   sfctrow,sfcqrow,sfcurow,sfcvrow,sfchrow, &
                   csalrol,salbrol,emisrow,csalrot,salbrot,emisrot, &
                     gtrot, snorot,  anrot,rhonrot, fnrot,  &
                     tnrot,  ttrot,  tvrot, wvlrot, wvfrot,  mvrot, &
                    sicrow,  znrol,sicnrow,  gtrow,         &
                   flndrow, flkrrow, flkurow, fwatrow,      &
                   lrinrow, lrimrow, luinrow, luimrow,      &
                   hlakrow, llakrow, blakrow,               &
                   ldmxrow, lzicrow,                        &
#if defined (cslm)
                   delurow, dtmprow, expwrow, gredrow,      &
                   nlklrow, rhomrow, t0lkrow, tkelrow,      &
                   tlakrow,                                 &
                   flglrow, fnlrow,  fsglrow,               &
                   hfclrow, hfllrow, hfslrow, hmflrow,      &
                   pilrow,  qflrow,                         &
#endif
#if defined (flake)
                   lshprow, lticrow, ltsnrow, &
                   ltavrow, ltwbrow, ltmxrow, &
                   lzsnrow, &
#endif
                  algdvrot,algdnrot,algwvrot,algwnrot, &
                      zsnm, dzgrow,porgrow,fcaprow, &
                   begirol,begkrol,beglrol,begorol,begrol, &
                   bwgirol,bwgkrol,bwglrol,bwgorol,bwgrol, &
                   qfslrol,qfsorol, &
                   rofrol, rofrow, roforol,roforow, &
                   slimrol,slimrsh,slimrlh, &
                   qfnrol, qfvfrol, &
                   fsgvrow,fsggrow,flgvrow,flggrow,hfsvrow,hfsgrow, &
                   hmfvrow,hmfnrow,hfcnrow,hfcvrow,pivfrow,pivlrow, &
                    pinrow, pigrow, qfgrow, qfnrow,qfvlrow,qfvfrow, &
                   fsgnrow,flgnrow,hfsnrow,rofvrow,rofnrow,rovgrow, &
                   wtrvrow,wtrnrow,wtrgrow,hflvrow,hflnrow, &
                   hflgrow,  tgrot,thlqrot,thicrot, wgfrow, wglrow, &
                   hfcgrow,qfvgrow,hmfgrow,gflxrow, petrow,  garow, &
                   rofsrow,rofbrow,wtabrow,ilmorow,  uerow, hblrow, &
                   fcanrot,alvcrot,alicrot,lnz0rot,lamxrot,lamnrot, &
                   cmasrot,rootrot,sandrot,clayrot,orgmrot, &
                   dlzwrot,porgrot, thrrot, thmrot,  birot,psisrot, &
                   grksrot,thrarot,hcpsrot, tcsrot,thfcrot,psiwrot, &
                   thlwrot,socirot,zbtwrot,isndrot,igdrrot, &
                   throw (1,lev), uref  (1,ilev), vref (1,ilev), &
                      zspd,gustrol,co2row,dlonrow, &
                   bsfrac,smfrac,gtrowl,snorowl,fnrol, &
                    zspdso,zspdsbs,gtrowbs,ustarbs,cdml,cdmnl, &
                    fcanrow,lnz0row, &
                     tsrow,qsrow,  zref,zref, &
                    prerow,   rain,   snow,dpthrot, drnrot, &
                   tbasrot,  fnrow,pcpnrow, pcpnrol, smlt, &
                    fsfrol, fdlrol, fsdrol, fsvrol, fsirol, &
                    csdrol, csfrol, fsgrol, flgrol, &
                    fsfrot, fdlrot, fsdrot, fsvrot, fsirot, &
                    csdrot, csfrot, fsgrot, flgrot, &
                    fvgrow, fvnrow,skygrow,skynrow,hsearol, &
                    cszrow, pressg, gtarow,  drrow,cldarol, &
                   tpndrot,zpndrot, tavrot, qavrot,wsnorot,tsfsrot, &
                     tgrow,zpndrow,tbasrow,  anrow,  tnrow,rhonrow, &
                    snorow,  tvrow, wvlrow, wvfrow,  ttrow, &
                     mvrow,wsnorow,farerot,fsdbrot,fsfbrot,fssbrot, &
                   csdbrot,csfbrot,wrkarol,wrkbrol, &
                      radj,   arearow, ilsl,     jl, &
                      jlat,    il1,    il2, &
                      delt,   iday,   mday,   incd,  kstart, &
                      kount,  gmt, &
                  savebeg, saverad, save3hr, ictemmod, sicn_crt, ksalb, &
                  rmatcrot,  rtctmrot,  ailcrot,   paicrot, &
                  slaicrot,  fcancrot,  todfcrot, &
                  ailcgrot,  slairot, &
                  cfcanrot,  calvcrot,  calicrot, &
                  zolncrot,  cmascrot, &
                  co2cg1rot, co2cg2rot, co2cs1rot, co2cs2rot, &
                  cfluxcsrot,cfluxcgrot, &
                  tartl,    fsnowrtl, tcanortl,  tcansrtl, &
                  tbarrtl,  tbarcrtl, tbarcsrtl, tbargrtl, &
                  tbargsrtl,thliqcrtl,thliqgrtl, thicecrtl, &
                  ancsrtl,  ancgrtl,  rmlcsrtl,  rmlcgrtl, &
                  soilcrot, litrcrot, rootcrot,  stemcrot, &
                  gleafcrot,bleafcrot,fallhrot,  posphrot, &
                  leafsrot, growtrot, lastrrot,  lastsrot, &
                  thisylrot,stemhrot, roothrot,  tempcrot, &
                  ailcbrot, bmasvrot, veghrot,   rootdrot, &
                  cvegrot,  cdebrot,  chumrot, &
                  prefrot,  newfrot,  fcolrot, &
                  cvegrow,  cdebrow,  chumrow, &
                  clairow,  cfnprow,  cfnerow, &
                  cfrvrow,  cfgprow,  cfnbrow, &
                  cffvrow,  cffdrow,  cflvrow, &
                  cfldrow,  cflhrow,  cbrnrow, &
                  cfrhrow,  cfhtrow,  cflfrow, &
                  cfrdrow,  cfrgrow,  cfrmrow, &
                  cvglrow,  cvgsrow,  cvgrrow, &
                  cfnlrow,  cfnsrow,  cfnrrow, &
                  ch4hrow,  ch4nrow,  wfrarow, &
                  cw1drow,  cw2drow,  fcolrow,   curfrow, &
                  wetfrow,  wetsrow,  lghtrow, &
                  cfgprol,  cfrvrol,  cfrhrol,  cfrdrol, &
#if (defined(pla) && defined(pfrc))
                  refrow, refrot, bcsnrow, bcsnrot, bcdpfrow, &
#else
                  refrow, refrot, bcsnrow, bcsnrot, depbrow, &
#endif
!
!    following are cmip6 ctem related land cover output variables
                  brfrrow, c3crrow, c4crrow, crpfrow, &
                  c3grrow, c4grrow, grsfrow, bdtfrow, &
                  betfrow, ndtfrow, netfrow, treerow, &
                  vegfrow, c3pfrow, c4pfrow, clndrow, &
  !
  ! For gas-phase chemistry:
                 vddprow, vdsfrow)
  !=======================================================================
  !     * get mslp at this step (in mbs).
  !
  call mslp(pmsl,throw(1,lev),pressg,phisrow,shj(1,ilev), ilg,il1,il2)
  !===========================================================================
  !     * accumulate required diagnostic fields.
  !     * accumulate screen/annemometer level fields and update diurnal
  !     * min/max.
  !     * update diurnal temperature average with latest gt, over non-land.
  !
  do il=il1,il2
    hfsrow  (il)=hfsrow  (il)+hfsrol (il)*saverad
    hflrow  (il)=hflrow  (il)+hflrol (il)*saverad
    znrow   (il)=znrow   (il)+znrol  (il)*saverad
    fnlarow (il)=fnlarow (il)+fnrol  (il)*flndrow(il)*saverad
    smltrow (il)=smltrow (il)+smlt   (il)*saverad
    qfsrow  (il)=qfsrow  (il)+qfsrol (il)*saverad
    rainsrol(il)=rainsrol(il)+rain   (il)*savebeg
    snowsrol(il)=snowsrol(il)+snow   (il)*savebeg
    !
    swmod=(sfcurow(il)**2+sfcvrow(il)**2)**0.5
    if (gmt==0. .or. kount==0) then
      srhnrow (il)=sfchrow(il)
      srhxrow (il)=sfchrow(il)
      stmxrow(il)=sfctrow(il)
      stmnrow(il)=sfctrow(il)
      swxrow (il)=swmod
      swxurow(il)=sfcurow(il)
      swxvrow(il)=sfcvrow(il)
    else
      if (sfchrow(il)<srhnrow(il)) then
        srhnrow (il)=sfchrow(il)
      end if
      if (sfchrow(il)>srhxrow(il)) then
        srhxrow (il)=sfchrow(il)
      end if
      stmxrow(il)=max(sfctrow(il),stmxrow(il))
      stmnrow(il)=min(sfctrow(il),stmnrow(il))
      if (swmod>swxrow(il)) then
        swxrow (il)=swmod
        swxurow(il)=sfcurow(il)
        swxvrow(il)=sfcvrow(il)
      end if
    end if
    strow(il)=strow(il)+sfctrow(il)*saverad
    sqrow(il)=sqrow(il)+sfcqrow(il)*saverad
    surow(il)=surow(il)+sfcurow(il)*saverad
    svrow(il)=svrow(il)+sfcvrow(il)*saverad
    srhrow(il)=srhrow(il)+sfchrow(il)*saverad
    swarow (il)=swarow (il)+swmod   *saverad
    swarol (il)=swarol (il)+swmod   *savebeg
    pmslrol(il)=pmslrol(il)+pmsl(il)*savebeg
    zsoi(il)=merge(1., 0., prerow(il)>0.)
    zfor(il)=fcanrow(il,1)+fcanrow(il,2)
    !
    hfs3hrow (il)=hfs3hrow (il)+hfsrol (il)*save3hr
    hfl3hrow (il)=hfl3hrow (il)+hflrol (il)*save3hr
    st3hrow(il)  =st3hrow(il)  +sfctrow(il)*save3hr
    su3hrow(il)  =su3hrow(il)  +sfcurow(il)*save3hr
    sv3hrow(il)  =sv3hrow(il)  +sfcvrow(il)*save3hr
    pmsl3hrow(il)=pmsl3hrow(il)+pmsl(il)*save3hr

    wgl3hrow(il)=wglrow(il,1)
    wgf3hrow(il)=wgfrow(il,1)
    sq3hrow(il)=sfcqrow(il)
    strol(il)=sfctrow(il)
    surol(il)=sfcurow(il)
    svrol(il)=sfcvrow(il)

    swrol(il)   = swmod
    srhrol(il)  = sfchrow(il)

    qfsirol(il)  = qfsrol(il)
    hflirol (il) = hflrol(il)
    hfsirol (il) = hfsrol(il)
    pmslirol(il) = pmsl(il)
    gtrol(il)    = gtrow(il)

    !     * sample the precipitation (for cf3hr data request)
    qfsirol(il) = qfsrol(il)
  end do ! loop 400
  do m  = 1, im
    do il = il1, il2
      gtrox (il,m)=gtrox (il,m)+gtrot(il,m)   *savebeg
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
        xsfxinj=xsfxrow(il,n)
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
        xsfxrow(il,n)     = (xmmr-xrow(il,ilev+1,n))* &
                                (dshj(il,ilev)*pressg(il))/facsf
        xrow(il,ilev+1,n) = xmmr
      end do
    else if (itrsrf(n)==-2) then
      do il=il1,il2
        xsfxrow(il,n) = (xmmr-xrow(il,2,n))* &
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
        if (flndrow(i)<1.) then
          rnum = farerot(i,iosic)*gtrot(i,iosic)
          rden = farerot(i,iosic)
          if (iulak>0) then
            rnum = rnum + farerot(i,iulak)*luinrow(i)*gtrot(i,iulak)
            rden = rden + farerot(i,iulak)*luinrow(i)
          end if
          if (irlic>0) then
            rnum = rnum + farerot(i,irlic)*gtrot(i,irlic)
            rden = rden + farerot(i,irlic)
          end if
          ticn(i)=rden/(1.-flndrow(i))
!
          if (rden>0.) then
            gtrowi(i)=rnum/rden
          end if
        end if
      end do
!
      call drydep6(xrow, &
              flndrow,gtrowl,gtrowi, &
              pressg,dshj,throw(1,2), &
              shj,ticn,snorowl,zsoi,qrow(1,2),zsnm, &
              zfor,depbrol,dd4row,dd6row, &
              dddrow,ddbrow,ddorow,ddsrow, &
              saverad,isvchem, &
              ibco,ibcy,ioco,iocy,issa,issc, &
              idua,iduc,iso2,iso4,ipam,dtadv, &
              ilg,il1,il2,ilev,lev,ntrac)
#if defined (xtradust)
      do il=il1,il2
        zspdrow(il)=zspdrow(il)+zspd(il)       *saverad
        gustrow(il)=gustrow(il)+gustrol(il)    *saverad
        vgfrrow(il)=vgfrrow(il)+(1.-bsfrac(il))*flndrow(il)*saverad
        smfrrow(il)=smfrrow(il)+smfrac(il)     *saverad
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
  call thcal4 (throwx,tfrow,throw(1,2),gtrow, &
                   shj,shtj,shxkj,ilev,ilev+1,ilg,il1,il2)
  if(itke.eq.0) then
    call vrtdf22(throw(1,2), qrow(1,2), urow,     vrow,     xrow, &
                     utg,        vtg, &
                     ufsirol,    vfsirol,   ufsorol,  vfsorol, &
                     ufsrol,     vfsrol,    ufsrow,   vfsrow, &
                     ufsinstrol, vfsinstrol, &
                     almxrow,    almcrow,   pbltrow, &
                     cndrol,     deprol,    wsub, rkmrol, rkhrol, rkqrol, &
    !
    !    ------------- outputs or updated inputs are above this line,
    !    ------------- inputs are below.
    !
                     gtrot,      qgrot,     cdmrot,    qfsrot,  hfsrot, &
                     gtrow,      qgrow,     cdm,       qfsrol,  hfsrol, &
                     farerot,    pressg,    chtop,     zspd,   flndrow, &
                     cqfxrow,    chfxrow,   utendcv,   vtendcv, &
                     utendgw,    vtendgw,   tsgb,      tfrow,   sgj, &
                     sgbj,       shtxkj,    shxkj,     shtj,    shtj(1,2), &
                     shj,        dsgj,      dshj,      cvsgrow, zclf, &
                     itrphs,     ilwc,      iiwc,      iowat,   iosic, &
                     dtadv,      ilg,       il1,       il2,     im, &
                     ilev,       ilev+1,    levs,      ntrac,   ipam, &
                     isavls,     saverad,   savebeg)
  else
    call vrtdftke(throw(1,2), qrow(1,2), urow,     vrow,     xrow, &
                  utg,        vtg, &
                  ufsirol,    vfsirol,   ufsorol,  vfsorol, &
                  ufsrol,     vfsrol,    ufsrow,   vfsrow, &
                  ufsinstrol, vfsinstrol, &
                  pbltrow, &
                  cndrol,     deprol,    wsub, rkmrol, rkhrol, rkqrol, &
                  xlmrow,     tkemrow,   svarrow,   xlmrot, &
!
!    ------------- outputs or updated inputs are above this line,
!    ------------- inputs are below.
!
                  gtrot,      qgrot,     cdmrot,    qfsrot,  hfsrot, &
                  gtrow,      qgrow,     cdm,       qfsrol,  hfsrol, &
                  farerot,    pressg,    chtop,     zspd,    flndrow, &
                  cqfxrow,    chfxrow,   utendcv,   vtendcv, &
                  utendgw,    vtendgw,   tsgb,      tfrow,   sgj, &
                  sgbj,       shtxkj,    shxkj,     shtj,    shtj(1,2), &
                  shj,        dsgj,      dshj,      cvsgrow, &
                  itrphs,     ilwc,      iiwc,      iowat,   iosic, &
                  dtadv,      delt,      ilg,       il1,     il2, &
                  im,         ilev,      ilev+1,    levs,    ntrac,    &
                  ipam,       isavls,    saverad,   savebeg           )
  end if
  !
#if defined (xtrals)
!     * accumulate condensation and deposition from mixing
!     * into diagnostic output arrays.
!
      do l=1,ilev
      do il=il1,il2
        cndrow (il,l) = cndrow (il,l) + cndrol (il,l)*saverad
        deprow (il,l) = deprow (il,l) + deprol (il,l)*saverad
        viterm        = pressg(il)*dshj(il,l)/grav
        vcndrow(il)   = vcndrow(il) + viterm*cndrol (il,l)*saverad
        vdeprow(il)   = vdeprow(il) + viterm*deprol (il,l)*saverad
      end do
      end do
#endif

  do l=1,ilev
    do il=il1,il2
      rkmrow(il,l)  = rkmrow(il,l) + rkmrol(il,l)*saverad
      rkhrow(il,l)  = rkhrow(il,l) + rkhrol(il,l)*saverad
      rkqrow(il,l)  = rkqrow(il,l) + rkqrol(il,l)*saverad
      dtodt         = (throw(il,l+1)-txrow(il,l))*rcdt
      dqodt         = ( qrow(il,l+1)-qxrow(il,l))*rcdt
#if defined (tprhsc)
             ttpvrow(il,l) = ttpvrow(il,l) + dtodt*saverad
#endif
#if defined (qprhsc)
             qtpvrow(il,l) = qtpvrow(il,l) + dqodt*saverad
#endif
#if defined (uprhsc)
             duodt         = ( urow(il,l)-uxrow(il,l))*rcdt
             utpvrow(il,l) = utpvrow(il,l) + duodt*saverad
#endif
#if defined (vprhsc)
             dvodt         = ( vrow(il,l)-vxrow(il,l))*rcdt
             vtpvrow(il,l) = vtpvrow(il,l) + dvodt*saverad
#endif
      ttpvrol(il,l) = dtodt
      qtpvrol(il,l) = dqodt
    end do
  end do ! loop 520
  !
#if defined (xprhsc)
          do n=1,ntrac
          do l=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,l+1,n)-xxrow(il,l,n))*rcdt
            xtpvrow(il,l,n) = xtpvrow(il,l,n) + dxodt*saverad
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
        call pamdriv(oednrow,oercrow,oidnrow,oircrow,svvbrow, &
                psvvrow,svmbrow,svcbrow,pnvbrow,pnmbrow, &
                pncbrow,psvbrow,psmbrow,pscbrow,qnvbrow, &
                qnmbrow,qncbrow,qsvbrow,qsmbrow,qscbrow, &
                qgvbrow,qgmbrow,qgcbrow,qdvbrow,qdmbrow, &
                qdcbrow,onvbrow,onmbrow,oncbrow,osvbrow, &
                osmbrow,oscbrow,ogvbrow,ogmbrow,ogcbrow, &
                devbrow,pdevrow,dembrow,decbrow,divbrow, &
                pdivrow,dimbrow,dicbrow,revbrow,prevrow, &
                rembrow,recbrow,rivbrow,privrow,rimbrow, &
                ricbrow, &
                xrow,sfrcrol,iaind,ilg,ilevp1,ntrac,msgp2, &
                il1,il2,iso2,ihpo,igs6,igsp,ntracp, &
                ilev,ican,msgp1,zh,zf,ph,pf,dp,throw,qrow, &
                qtn,hmn,rhc,hrow(1,2),wg,wsub,zmratep,zmlwc,zfsnow, &
                zfrain,zclf,clrfr,clrfs,zfevap,zfsubl, &
                pbltrow,smfrac,fcs,fgs,fc,fg, &
                zspd,zspdso,zspdsbs,cdml,cdmnl,ustarbs, &
                flndrow,fwatrow,sicnrow,gtrowbs,fnrol, &
                fcanrow,spotrow,st02row,st03row,st04row, &
                st06row,st13row,st14row,st15row,st16row, &
                st17row,suz0row,bsfrac,pdsfrow,atau,zfsh,pressg, &
                sgpp,ogpp,docem1,docem2,docem3,docem4,dbcem1, &
                dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
                dsuem4,o3phs,hno3phs,nh3phs,nh4phs,dtadv, &
                co2_ppm,kount,tmin,zcdnrow,bcicrow,depbrol, &
                cornrow,cormrow,rsn1row,rsm1row, &
                vrn1row,vrm1row,rsn2row,rsm2row,vrn2row, &
                vrm2row,rsn3row,rsm3row,vrn3row,vrm3row, &
                vncnrow,vasnrow,vscdrow,vgsprow,sncnrow, &
                ssunrow,scndrow,sgsprow,defxrow,defnrow, &
                acasrow,acoarow,acbcrow,acssrow,acmdrow, &
                ntrow,n20row,n50row,n100row,n200row, &
                wtrow,w20row,w50row,w100row,w200row,ccnrow, &
                ccnerow,cc02row,cc04row,cc08row,cc16row, &
                rcrirow,supsrow,voaerow,vbcerow,vaserow, &
                vmderow,vsserow,voawrow,vbcwrow,vaswrow, &
                vmdwrow,vsswrow,voadrow,vbcdrow,vasdrow, &
                vmddrow,vssdrow,voagrow,vbcgrow,vasgrow, &
                vmdgrow,vssgrow,vasirow,vas1row,vas2row, &
                vas3row,henrrow,o3frrow,h2o2frrow,wparrow, &
                vccnrow,vcnerow,dmacrow,dmcorow,dnacrow, &
                dncorow,duwdrow,dustrow,duthrow,fallrow, &
                fa10row,fa2row ,fa1row ,usmkrow,defarow, &
                defcrow,sicn_crt,saverad,isvdust,leva)
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
      call pamdiag(xrow,iaind,ilg,ilevp1,ntrac,il1,il2,ntracp, &
              ilev,dp,throw,rhc,ph,cldtrol,cszrow, &
              ssldrow,ressrow,vessrow,dsldrow,redsrow, &
              vedsrow,bcldrow,rebcrow,vebcrow,ocldrow, &
              reocrow,veocrow,amldrow,reamrow,veamrow, &
              fr1row,fr2row,sulirow,rsuirow,vsuirow, &
              f1surow,f2surow,bclirow,rbcirow,vbcirow, &
              f1bcrow,f2bcrow,oclirow,rocirow,vocirow, &
              f1ocrow,f2ocrow,sdvlrow,sdnurow,sdmarow, &
              sdacrow,sdcorow,sssnrow,smdnrow,sianrow, &
              sssmrow,smdmrow,sewmrow,ssumrow,socmrow, &
              sbcmrow,siwmrow,tnssrow,tnmdrow,tniarow, &
              tmssrow,tmmdrow,tmocrow,tmbcrow,tmsprow, &
              snssrow,snmdrow,sniarow,smssrow,smmdrow, &
              smocrow,smbcrow,smsprow,siwhrow,sewhrow, &
              pm25row,pm10row,dm25row,dm10row,saverad,iradforce)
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
      xtviros(il,n)=0.
      do jk=1,ilev
        xtviros(il,n) = xtviros(il,n) + &
                              pressg(il)*dshj(il,jk)/grav* &
                              xrow(il,jk+1,n)
        xtvirow(il,n) = xtvirow(il,n) + &
                              pressg(il)*dshj(il,jk)/grav* &
                              xrow(il,jk+1,n)*saverad
        xtvirom(il,n) = xtvirom(il,n) + &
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
  ! * Accumulate diagnostic output fields.

  do il=il1,il2
    pwatrow(il)   = pwatrow(il) + pwatrol(il) * saverad
    pwatrom(il)   = pwatrom(il) + pwatrol(il) * savemon
    pwat3hrow(il) = pwat3hrow(il) + pwatrol(il) * save3hr
    psarow (il)   = psarow (il) + 0.01 * pressg (il) * saverad
    pwatirol(il)  = pwatrol(il)
    if (switch_gas_chem) avsprow(il) = avsprow(il) + pressg(il)*saverad
  end do ! loop 955

  !====================================================================
  ! * Accumulate the lowest model level ("SURFACE") tracer field.
  !
  do n=1,ntrac
    do il=il1,il2
      rhoair = shj(il,ilev)*pressg(il)/(rgas*throw(il,lev))
      xsrfrow(il,n)=xsrfrow(il,n)+xrow(il,lev,n)*rhoair*saverad
#if defined decoupled_bgc_co2
!        for c4mip radiatively coupled simulation make ocean see pi co2
!        i.e. biogeochemistry is decoupled
      if(n == ico2) then
        xsrfrol(il,n)=xsrfrol(il,n)+284.317*1.5188126*1.e-6*savebeg
      else
        xsrfrol(il,n)=xsrfrol(il,n)+xrow(il,lev,n)     *savebeg
      endif
#else
         xsrfrol(il,n)=xsrfrol(il,n)+xrow(il,lev,n)       *savebeg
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
  depbrow(il1:il2)=depbrol(il1:il2)
  !=======================================================================
  !
  !     * accumulate the surface flux (real :: or implied).
  !
  do n=1,ntrac
    do il=il1,il2
      xfsrow(il,n) = xfsrow(il,n) + xsfxrow(il,n)*saverad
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
      if (l>=nint(pbltrow(il))) then
        pblhrol(il) = pblhrol(il) + dz(il,l)
      end if
#if defined (tprhsc)
          ttpkrow(il,l) = ttpkrow(il,l) + dtodt*saverad
#endif
    end do
  end do ! loop 975
  !
  !     * for now, pbl height is not accumulated. should it be in the
  !     * future, the instantaneous calculation (pblhrol) is avaialable.
  !
  do il=il1,il2
    pblhrow(il) = pblhrol(il)
  end do ! loop 976

#if defined (tprhs)
!
!     * accumulate temperature tendency.
!
      do l=1,ilev
      do il=il1,il2
          ttprow(il,l) = ttprow(il,l) + ttg(il,l)*saverad
  end do
  end do ! loop 992
#endif
#if defined (qprhs)
!
!     * accumulate specific humidity tendency.
!
      do l=1,ilev
      do il=il1,il2
          qtprow(il,l) = qtprow(il,l) + qtg(il,l)*saverad
  end do
  end do ! loop 993
#endif
#if defined (uprhs)
!
!     * accumulate u-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          utprow(il,l) = utprow(il,l) + utg(il,l)*saverad
  end do
  end do ! loop 994
#endif
#if defined (vprhs)
!
!     * accumulate v-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          vtprow(il,l) = vtprow(il,l) + vtg(il,l)*saverad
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
          xtprow(il,l,n) = xtprow(il,l,n) + xtg(il,l,n)*saverad
        end do
      end do
      end do
#endif
  ! instantaneous samples for diagnostics
  do l=1,ilev
    do il=il1,il2
      ttprol(il,l) = ttg(il,l)
      qtprol(il,l) = qtg(il,l)
    end do ! il
  end do  ! l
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
