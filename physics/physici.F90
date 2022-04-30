#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module physics_mod

implicit none; private

public :: physici

contains

subroutine physici(jlat, qg, tg, xg, ug, vg, pressg, wg, qorow, xorow,            &
                   qtg,    ttg,  xtg,    utg,    vtg,                             &
                   sgj,    shj,  sgbj,   shtj,   dsgj,   dshj,                    &
                   radj,   arearow,  ilsl, jl,  dlonrow, envelop,                 &
                   gspong, gnogwds, gnogwdh, gnogwdm, ncdim, nadim, nazmth, nhar, &
                   lmam,   lcsw,  lclw, lscosp,                                   &
                   icsw,   isgg,  isbeg,  israd, ismon, ishf, ivtau,              &
                   dtadv,  kount, gmt, lev, il1, il2, itrac, phys_arrays)
  !
  !     * Sep 07/2021 - B. Winter   - Added interface for gas-phase chemistry
  !     * Apr 19/2021 - M. Lazare/
  !     *             - C. Seinen.  - For RC5.1: TKE is now a namelist switch and "ibfb" removed.
  !     * Nov 13/2020 - C. McL.     - Add nonoro GWD fields (FTNE, FTNW, FTNY, TDNX, TDNY, RHOG)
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
  use times_mod, only : delt, kstart, iday, lday
  use phys_consts, only : grav, rgas, rgasv, cpres, rgocp, pi, daylnt, eps1
  use phys_arrays_mod, only : phys_arrays_type
#if (defined(pla) && defined(pam))
  use duparm1, only : cuscpla
  use compar
#endif
  use phys_parm_defs, only : pp_mam_damp_gw_time,        &
                             switch_gas_chem
  use tracers_info_mod, only: modl_tracers, iaindt, &
                              iiwc, ilwc, ih2o, ico2, iso2, iso4, ibcy, &
                              igs6, igsp, ihpo, ntracp
  use chem_params_mod, only:  nwflx
  use sdet_mod, only : cossd, sinsd
  use radcons_mod, only : co2_ppm, rmco2

  use condensation_mod, only : condensation
  use convection_mod,   only : convection
  use radiation_mod,    only : radiation
  use insemip_mod,      only : insemip3
  use input_interp_mod, only : input_interp
  use gas_chem_mod,     only : gas_chem
  use vrtdf_mod,        only : vrtdf
  use surface_mod,      only : surface
  !
  implicit none
  real, intent(in) :: dtadv  !< Advective timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  integer, intent(in) :: icsw
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: isbeg  !< Timestep interval for coupling to ocean/sea-ice and to save fields related to that coupling \f$[unitless]\f$
  integer, intent(in) :: isgg  !< Timestep interval to save general physics fields \f$[unitless]\f$
  integer, intent(in) :: ishf  !< Timestep interval to save high frequency output \f$[unitless]\f$
  integer, intent(in) :: ismon  !< Timestep interval to save monthly output \f$[unitless]\f$
  integer, intent(in) :: israd  !< Timestep interval to save radiative transfer output \f$[unitless]\f$
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: nadim
  integer, intent(in) :: nazmth
  integer, intent(in) :: ncdim
  integer, intent(in) :: nhar
  !
  !     * i/o arrays transformed from spectral domain.
  !
  real, intent(in),    dimension(ilg,ilev,ntrac) :: xg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xtg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xorow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)       :: ug !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)       :: utg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)       :: vg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)       :: vtg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)       :: tg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)       :: ttg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)       :: wg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)       :: qg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)       :: qtg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)       :: qorow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)            :: pressg   !< Surface pressure \f$[Pa]\f$
  !
  !     * vertical levelling information.
  !
  real, intent(in),   dimension(ilg,lev)         :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)        :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)        :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)        :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)        :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev)        :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  !
  !     * other i/o arrays/variables passed through call.
  !
  real, intent(in),   dimension(ilg)              :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),   dimension(ilg)              :: arearow !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg)              :: dlonrow !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)              :: ilsl !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)              :: jl !<
  !
  logical, intent(in) :: lcsw   !< Switch to do solar radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: lclw   !< Switch to do thermal radiative transfer
                                !! (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: envelop !< Variable description\f$[units]\f$
  logical, intent(in) :: lscosp   !< Switch to use COSP (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical, intent(in) :: gspong !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwds !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdh !< Variable description\f$[units]\f$
  logical, intent(in) :: gnogwdm !< Variable description\f$[units]\f$
  logical, intent(in) :: lmam   !< Switch to use MAM (.true. = use, .false. = don't use) \f$[unitless]\f$
  !
  real :: co2_mwg
  real :: cszrow
  real :: dtodt
  real :: duodtg
  real :: duodtn
  real :: duodts
  real :: dvodtg
  real :: dvodtn
  real :: dvodts
  real :: dxodt

  real :: fac
  real :: fact1
  real :: fact2

  integer :: i
  integer :: idamp
  integer :: ifizgwd
  integer :: ii
  integer :: il
  integer :: ilaun
  integer :: ilbad
  integer :: ilen
  integer :: imam
  integer :: iosic
  integer :: iowat
  integer :: iozchem
  integer :: ioztyp4
  integer :: ipam
  integer :: iptbad
  integer :: iradforce
  integer :: irlic
  integer :: irlwt
  integer :: istagg
  integer :: isvchem
  integer :: isvdust
  integer :: iulak
  integer :: iunstagg
  integer :: jk
  integer :: jlatt
  integer :: jptbad
  integer :: k
  integer :: kountt
  integer :: l
  integer :: lev1
  integer :: lptbad
  logical :: lstag !< Variable description\f$[units]\f$
  integer :: m
  integer :: msg
  integer :: mtop
  integer :: n
  real :: pbot1
  real :: pbot2
  real :: ptop1
  real :: ptop2
  real :: qmr
  real :: qmra
  real :: qreff
  real :: rcdt
  real :: rhoair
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
  real :: tauscal
  real :: ufac
  real :: x
  !
  real, parameter :: zero = 0.0

#if defined(pla)
  !     * processor ID
  integer*4 :: mynode
  common /mpinfo/ mynode
#endif
  ! Used with gas-phase chemistry:
  real :: savetr
  !
  ! Local gas-phase chemistry variables
  real, dimension(ilg)        :: cszchem
  real, dimension(ilg, nwflx) :: wflxrox
  !
  !     * general internal work space.
  !
  real,   dimension(ilg,ilev,ntrac)   :: xrow !<
  real,   dimension(ilg,ilev)         :: throw !<
  real,   dimension(ilg,ilev+1)       :: tfrow !<
  real,   dimension(ilg,ilev)         :: qrow !<
  real,   dimension(ilg,ilev)         :: hrow !<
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
  real,   dimension(ilg,ilev)         :: dzth !<
  real,   dimension(ilg,ilev)         :: ccld !<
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
  real,   dimension(ilg,ilev)         :: dz !<
  real,   dimension(ilg,ilev)         :: ozchm !<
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
  real,   dimension(ilg,ilev)         :: ohphs,h2o2phs,o3phs,no3phs, &
                                         hno3phs,nh3phs,nh4phs
  real,   dimension(ilg,ilev)         :: bcyload !<
  real,   dimension(ilg,ilev)         :: sclfrow_pre !<
  real,   dimension(ilg,ilev)         :: scdnrow_pre !<
  real,   dimension(ilg,ilev)         :: slwcrow_pre !<
  real,   dimension(ilg)              :: tcvrow_pre !<
  !
  !     * the following used to be "ROW" arrays, but now are physics work
  !     * arrays representing area accumulation over all the tiles of
  !     * the corresponding "ROT" array replacements for the new
  !     * version of class. they are used else where in the physics.
  !
  real,   dimension(ilg,ican+1)       :: fcanrow !<
  !
  real,   dimension(ilg,ilev)         :: ogpp !<
  real,   dimension(ilg,ilev)         :: qtn !<
  real,   dimension(ilg,ilev)         :: hmn !<
#if (defined(pla) && defined(pam))
  integer :: leva
  real,   dimension(ilg)              :: atau !< Aging time scale of hydrophobic black carbon \f$[s]\f$
  real,   dimension(ilg,ilev)         :: sgpp !< sulphuric acid (gas) chemical production or emission rate \f$[kg of sulphur/kg/sec]\f$
  real,   dimension(ilg)              :: zfsh !< height of surface (bottom of atmosphere) (m)
  real,   dimension(ntrac)            :: tmin !< Minimum tracers concentration \f$[s]\f$
#endif
  real,   dimension(ilg,ilev)         :: docem1 !< Organic aerosol emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: docem2 !< Organic aerosol emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: docem3 !< Organic aerosol emission rate for aircraft \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: docem4 !< Organic aerosol emission rate for shipping \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dbcem1 !< Black carbon emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dbcem2 !< Black carbon emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dbcem3 !< Black carbon emission rate for aircraft \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dbcem4 !< Black carbon emission rate for shipping \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dsuem1 !< Ammonium sulphate emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dsuem2 !<
  real,   dimension(ilg,ilev)         :: dsuem3 !< Ammonium git sulphate emission rate for aircraft \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: dsuem4 !< Ammonium sulphate emission rate for shipping \f$[kg/kg/sec]\f$
  real,   dimension(ilg,ilev)         :: ph !<
  real,   dimension(ilg,ilev)         :: zh !<
  real,   dimension(ilg,ilev)         :: dp !<
  real,   dimension(ilg)              :: shtj1 !<
  real,   dimension(ilg)              :: qgrow !<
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
  real,   dimension(ilg)              :: zdayl !<fraction of sunlit hours per dayf$[dimensionless]\f$
  real,   dimension(ilg)              :: zspd !<
  real,   dimension(ilg)              :: zspdso !<
  real,   dimension(ilg)              :: zspdsbs !<
  real,   dimension(ilg)              :: zsnm !<
  real,   dimension(ilg)              :: smfrac !<
  real,   dimension(ilg)              :: pblhrol !<
  real,   dimension(ilg)              :: cdm !<
  real,   dimension(ilg)              :: pwatrol !<
  real,   dimension(ilg)              :: hfsrol !<
  real,   dimension(ilg)              :: qfsrol !<
  real,   dimension(ilg)              :: gustrol !<
  real,   dimension(ilg)              :: dummy !<
  real,   dimension(ilg)              :: rainls !<
  real,   dimension(ilg)              :: rain !<
  real,   dimension(ilg)              :: snow !<
  real,   dimension(ilg)              :: depbrol !<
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
  common /istind/ iulak, irlwt, irlic, iowat, iosic
  class(phys_arrays_type), intent(inout) :: phys_arrays
  !
  real,   dimension(ilg,ilev)         :: usrow !<
  real,   dimension(ilg,ilev)         :: ugrow !<
  real,   dimension(ilg,ilev)         :: ufrow !<
  real,   dimension(ilg,ilev)         :: vsrow !<
  real,   dimension(ilg,ilev)         :: vgrow !<
  real,   dimension(ilg,ilev)         :: vfrow !<
#if defined (uprhsc)
  real,   dimension(ilg,ilev)         :: uxrow !<
#endif
#if defined (vprhsc)
  real,   dimension(ilg,ilev)         :: vxrow !<
#endif
#if defined (xprhsc)
  real,   dimension(ilg,ilev,ntrac)   :: xprow !<
#endif
  !
#if defined (mam)
real :: eplaunch
#endif
  !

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
  common /non_oro/ ilaun
  !
  !     * debug "HOOKS" (set to kount and jlat, respectively).
  !
  common /ideb/ kountt,jlatt
  !$omp threadprivate (/ideb/)
  !
  !     * switch to control whether mozart (iozchem=0) or randel (iozchem=1)
  !     * chemistry ozone is being used for the chemistry. until the randel
  !     * dataset is fully examined, we are sticking with the mozart ozone
  !     * for this model version.
  !
  data iozchem /0/
  !
  !=====================================================================
  !     * set debug "HOOKS".
  !
  kountt = kount
  jlatt = jlat
  !
  ! * abort after initial timestep if any of incoming {sicn,sic,sno}
  ! * are negative.
  !

  if (kount>0) then
    do i=il1,il2
      if (phys_arrays%sicnrow(i)<0. .or. phys_arrays%snorow(i)<0. .or. &
          phys_arrays%sicrow(i)<0.) then
        print *, '0I,SICN,SNO,SIC = ',i,phys_arrays%sicnrow(i),phys_arrays%snorow(i),phys_arrays%sicrow(i)
        call xit('PHYSICI',-1)
      end if
    end do
  end if
  !
  !=============================================================
  !     * define logical :: control variable defining whether run
  !     * is staggered or unstaggered.
  !
  iunstagg=0
  istagg=0
  ilbad=0
  l=ilev
  ilen=il2-il1+1
  do il=il1,il2
    sigdiff1=shj(il,l)  -sgj(il,l)
    sigdiff2=shj(il,l-1)-sgj(il,l)
    sigdiff3=shj(il,l-1)-sgj(il,l-1)
    shtj1(il)=shtj(il,1)
    if (abs(sigdiff1)<1.0e-6.and. abs(sigdiff3)<1.0e-6) then
      iunstagg=iunstagg+1
    else if (sigdiff1>1.0e-6.and. sigdiff2<-1.0e-6) then
      istagg=istagg+1
    else
      ilbad=il
    end if
  end do
  !
  if (iunstagg==ilen) then
    lstag=.false.
    !       print *, '0lstag = ',lstag
  else if (istagg==ilen) then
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
              pressg(ilbad),phys_arrays%flndrow(ilbad)
    call flush(6)
    call xit('PHYSICI',-2)
  end if
  !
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

  !=======================================================================
  !     * interpolate selected Physics input fields to current timestep.
  !
  call input_interp(phys_arrays, gmt, ivtau, il1, il2, ilg)
  !
  !=======================================================================
  !     * scaling factors for saving accumulated fields.
  !
  savegg  = 1./real(isgg)
  savebeg = 1./real(isbeg)
  saverad = 1./real(israd)
  savemon = 1./real(ismon)
  save3hr = 1./real(3*nint(3600./delt))
  rcdt    = 1./dtadv
  fac     = 1./(grav*dtadv)
  msg     = ilev-levs
  !
  ! zero out BC deposition at the start of the Physics step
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

  throw(il1:il2, 1:ilev) = tg(il1:il2, 1:ilev)
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)

  !     * prepare slice of specific humidity on physics grid.

  qrow(il1:il2, 1:ilev) = qg(il1:il2, 1:ilev)

  xrow(il1:il2, 1:ilev, :) = xg(il1:il2, 1:ilev, :)

  !
  ! save an instantaneous sample of fields for diagnostics
  phys_arrays%tarol(il1:il2,1:ilev) = throw(il1:il2,1:ilev)
  phys_arrays%qarol(il1:il2,1:ilev) = qrow(il1:il2,1:ilev)
  phys_arrays%uarol(il1:il2,1:ilev) = urow(il1:il2,1:ilev)
  phys_arrays%varol(il1:il2,1:ilev) = vrow(il1:il2,1:ilev)

  ! geopotential

  call calc_gph(phys_arrays%zgrol,throw,shtj,pressg,phys_arrays%phisrow,rgas,ilg, &
                ilev,lev,il1,il2)

  ! relative humidity (computed as in diagnostics)
  call layer_rh_diag(phys_arrays%rhrol,phys_arrays%tarol,phys_arrays%qarol,pressg,throw, &
                         ilg,ilev,il1,il2)

  !
  !* calculate pressure.
  do l = 1,ilev
     dp(il1:il2,l) = pressg(il1:il2) * dshj(il1:il2,l)
     ph(il1:il2,l) = shj (il1:il2,l) * pressg(il1:il2)
  end do
  !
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
  do l=1,ilev
    do il=il1,il2
      dzth(il,l) = dp(il,l) / grav
      if (ph(il,l) <= pbot1) then
        qmr = qrow(il,l) / (1. - qrow(il,l))
        x = ((max(ph(il,l), ptop1)) / ptop1)**1.50
        fact1 = 1. / (tauscal*daylnt*x)
        !
        fact2 = 0.0
        if (ph(il,l) < pbot2) then
          x = 6000.0*(ph(il,l) / pbot2)**4 + &
                  0.4*(max(ph(il,l), ptop2) / ptop2)**1.5 + 2.6
          fact2 = 1./(x*daylnt)
        end if
        !
        qmra = (qmr+fact1*dtadv*qreff) / (1.+(fact1+fact2)*dtadv)
        qrow(il,l) = qmra / (1.+qmra)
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

  call tgcal2 (tsg, tsgb, tg, sgj, sgbj, shj, ilev, ilg, il1, il2)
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
               phys_arrays%ftnerow,phys_arrays%ftnwrow,phys_arrays%ftnyrow, &
               phys_arrays%tdnxrow,phys_arrays%tdnyrow,phys_arrays%rhogrow, &
               nadim,ncdim,unotnd,vnotnd,rcdt)

      end if
      if (gnogwdm) then
!
!       * use medvedev-klaassen scheme.
!
        call mkgwintr2(urow,vrow,tfrow,throw,shxkj,shj,tsg,rgocp, &
                  sgj,sgbj,unotnd,vnotnd,rmsgw, &
                  pressg,rgas,cpres,ilev,ilg,il1,il2,nhar)

      end if
!
      if (gnogwdh) then
!
!       * USE HINES' DOPPLER SPREAD SCHEME.
!
        call hinesgw3 (urow,vrow,throw,tsg,pressg,sgj,shj,shxkj, &
                  dsgj,radj,unotnd,vnotnd,heatgw,diffgw,rmsgw, &
                  rgas,rgocp,ilev,il1,il2,ilg,nazmth)

      end if
#endif
  !
  !     * orographic gravity-wave drag.
  !
  call gwdfl17(urow,vrow,tsg,tsgb,phys_arrays%envrow,phys_arrays%gamrow,phys_arrays%psirow, &
               phys_arrays%alphrow,phys_arrays%deltrow,phys_arrays%sigxrow,phys_arrays%phierow, &
               kount,idamp,sgj,sgbj,dsgj,pressg, &
               utendgw,vtendgw,utenddw,vtenddw,utendlb,vtendlb, &
               phys_arrays%ftoxrow,phys_arrays%ftoyrow,phys_arrays%tdoxrow,phys_arrays%tdoyrow, &
               rgas,rgocp,dtadv,ilev,il1,il2,ilg, &
               lmam,gspong,envelop,ifizgwd,ugrow,vgrow, &
               usrow,vsrow,ufrow,vfrow,unotnd,vnotnd)
  !
  do l=1,ilev
    do il=il1,il2
#if defined (uprhsc)
          duodtg        = (ugrow(il,l)-uxrow(il,l))*rcdt
          duodtn        = (usrow(il,l)-ugrow(il,l))*rcdt
          duodts        = (ufrow(il,l)-usrow(il,l))*rcdt
          phys_arrays%utpgrow(il,l) = phys_arrays%utpgrow(il,l) + duodtg*saverad
          phys_arrays%utpnrow(il,l) = phys_arrays%utpnrow(il,l) + duodtn*saverad
          phys_arrays%utpsrow(il,l) = phys_arrays%utpsrow(il,l) + duodts*saverad
#endif
#if defined (vprhsc)
          dvodtg        = (vgrow(il,l)-vxrow(il,l))*rcdt
          dvodtn        = (vsrow(il,l)-vgrow(il,l))*rcdt
          dvodts        = (vfrow(il,l)-vsrow(il,l))*rcdt
          phys_arrays%vtpgrow(il,l) = phys_arrays%vtpgrow(il,l) + dvodtg*saverad
          phys_arrays%vtpnrow(il,l) = phys_arrays%vtpnrow(il,l) + dvodtn*saverad
          phys_arrays%vtpsrow(il,l) = phys_arrays%vtpsrow(il,l) + dvodts*saverad
#endif
    end do
  end do
  !
  !=======================================================================
  !     * Compute cosine of current local zenith angle.
  !     * The saved cszrol array is used by the solar radiation only for
  !     * positive values of cszrow, while the land-surface scheme
  !     * APPLIES ITS OWN LOWER BOUND OF 0.0001 FOR ALBEDO CALCULATIONS.
  !     * The cszchem array for use in the gas-phase chemistry does not limit
  !     * the value of cszrow.
  do il = il1, il2
    cszrow = sin(radj(il))*sinsd - cos(radj(il))*cossd* &
             cos(2.*pi*(gmt/daylnt + dlonrow(il)/360.))
    phys_arrays%cszrol(il) = max(cszrow, zero)
    cszchem(il) = cszrow
  end do

  !=======================================================================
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
  !
  !     * set switches to control whether saving extra convection
  !     * and/or diagnostic fields.
  !
  isvchem = 0
  isvdust = 0
  !
#if defined (xtrachem)
      isvchem = 1
#endif
#if defined (xtradust)
      isvdust = 1
#endif
  !
  !====================================================================
  !     * cloud microphysics.
  !
#if defined (xprhsc)
      xprow(il1:il2, 1:ilev, 1:ntrac) = xrow(il1:il2, 1:ilev, 1:ntrac)
#endif
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
  call condensation(phys_arrays, throw, qrow, xrow, pressg, tfrow, hrow, zclf,    &
                    qlwc, qiwc, qc, rhc, dshj, shj, shtj, dzth, snow, rainls,     &
                    qcwvar, zfevap, zmratep, zfsnow, zmlwc, zfrain, zfsubl, zcdn, &
                    clrfr, clrfs, rmixrol, smixrol, rrefrol, srefrol, qtn, hmn,   &
                    il1, il2, lev, dtadv, ipam, saverad)
!
!     * interpolate oxidants to model levels every timestep.
!     * for ioxtyp=0, they are already on model levels and don't
!     * have to be interpolated.
!
      if(ioxtyp.eq.0) then
        ohphs  (il1:il2,1:ilev) = phys_arrays%ohrow  (il1:il2,1:ilev)
        h2o2phs(il1:il2,1:ilev) = phys_arrays%h2o2row(il1:il2,1:ilev)
        o3phs  (il1:il2,1:ilev) = phys_arrays%o3row  (il1:il2,1:ilev)
        no3phs (il1:il2,1:ilev) = phys_arrays%no3row (il1:il2,1:ilev)
        hno3phs(il1:il2,1:ilev) = phys_arrays%hno3row(il1:il2,1:ilev)
        nh3phs (il1:il2,1:ilev) = phys_arrays%nh3row (il1:il2,1:ilev)
        nh4phs (il1:il2,1:ilev) = phys_arrays%nh4row (il1:il2,1:ilev)
      else
!
!       * interpolate oxidants to model thermodynamic levels.
!
        call oxp2e(ohphs,h2o2phs,o3phs,no3phs,hno3phs,nh3phs,nh4phs,        &
                   phys_arrays%ohrow,phys_arrays%h2o2row,phys_arrays%o3row, &
                   phys_arrays%no3row,phys_arrays%hno3row,                  &
                   phys_arrays%nh3row,phys_arrays%nh4row,                   &
                   pressg,shj,levox,ilev,il1,il2,ilg,ioxtyp)
      endif
!
  if (iozchem==0) then
    ozchm(il1:il2,1:ilev) = o3phs(il1:il2,1:ilev)
  else
    !
    !       * interpolate chemical ozone to model levels every step.
    !       * note !! Note that this is ioztyp=4 and has "LEVOZC" levels irrespective
    !       *         of choice for "IOZTYP" which applies to radiative ozone.
    !
    ioztyp4=4
    call ozon15(ozchm,dummy,phys_arrays%o3crow,pressg,shtj1,shj, &
                levozc,ilev,il1,il2,ilg,ioztyp4)
  end if
  !
  !=======================================================================
  !     * calculate fraction of sunlit hours per day (zdayl).
  !
  call sunlit_hours_per_day(radj,sinsd,cossd, il1,il2,ilg,zdayl)
  !
#if defined (pla)
#if defined (pam)
  call xtchempam(xrow,throw,qrow,                   &
                 sgpp,dshj,shj,phys_arrays%cszrol,zdayl,pressg,    &
                 phys_arrays%sfrcrol,ohphs,h2o2phs,ozchm,no3phs,          &
                 hno3phs,nh3phs,nh4phs,isvchem,               &
                 phys_arrays%dox4row,phys_arrays%doxdrow,phys_arrays%noxdrow,zclf,zmratep,zfsnow, &
                 zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                 kount,dtadv,     &
                 saverad,ntrac,ilg,il1,il2,ilev,lev        )
#endif
#else
   if (switch_gas_chem) then
      wflxrox = phys_arrays%wflxrow
   end if
  !
   call xtchemie6(xrow, throw,qrow,phys_arrays%zdetrow, &
                  dshj,shj,phys_arrays%cszrol,zdayl,pressg, &
                  phys_arrays%sfrcrol,ohphs,h2o2phs,ozchm,no3phs, &
                  hno3phs,nh3phs,nh4phs,phys_arrays%wdldrow,phys_arrays%wdlbrow,phys_arrays%wdlorow, &
                  phys_arrays%wdlsrow,phys_arrays%slo3row,phys_arrays%slhprow,phys_arrays%phlrow,isvchem, &
                  phys_arrays%wdl4row,phys_arrays%wdl6row,depbrol,phys_arrays%dox4row,phys_arrays%doxdrow,phys_arrays%noxdrow, &
                  zclf,zmratep,zfsnow,zfrain,zmlwc,zfevap, &
                  clrfr,clrfs,zfsubl,itrac,kount,dtadv,&
                  saverad,ntrac,ilg,il1,il2,ilev,lev, &
  ! The following is used by gas-phase chemistry when it is active.
                  wflxrox)
#endif
  !
#if defined (xprhsc)
      do n=1,ntrac
        do l=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,l,n)-xprow(il,l,n))*rcdt
            phys_arrays%xtpprow(il,l,n) = phys_arrays%xtpprow(il,l,n) + dxodt*saverad
          end do
        end do
      end do
#endif
  !=======================================================================
  !
! =============================================================================
  !
  !     * mass flux convergence penetrative deep scheme.
  !       ----------------------------------------------
  !
  !=======================================================================
  !     * store temperature in unotnd prior to convection, to be passed
  !     * as input to radiation which is consistent with cloud optical properties.
  !     * also calculate layer thickness to be used in several places.
  !
  rog=rgas/grav
  do l = 1, ilev
    do i = il1, il2
      unotnd(i,l) = throw(i,l)
      dz    (i,l) = rog * unotnd(i,l) * log(shtj(i,l+1)/shtj(i,l))
    end do
  end do
  !
#if defined (pla)
#if defined (pfrc)
    bcyload(il1:il2, 1:ilev) = phys_arrays%bcicfrow(il1:il2, 1:ilev)
#else
    bcyload(il1:il2, 1:ilev) = phys_arrays%bcicrow(il1:il2, 1:ilev)
#endif
#else
    bcyload(il1:il2, 1:ilev) = xrow(il1:il2,1:ilev,ibcy)
#endif
  !
  sclfrow_pre(il1:il2, 1:ilev) = phys_arrays%sclfrow(il1:il2, 1:ilev)
  scdnrow_pre(il1:il2, 1:ilev) = phys_arrays%scdnrow(il1:il2, 1:ilev)
  slwcrow_pre(il1:il2, 1:ilev) = phys_arrays%slwcrow(il1:il2, 1:ilev)
  tcvrow_pre(il1:il2) = phys_arrays%tcvrow(il1:il2)
  !
  ! * Update tfrow to be consistent with modified throw.
  !
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
  !
  call convection(phys_arrays, throw, qrow, urow, vrow, xrow, pressg, tfrow, prerow,  &
                  dzth, dshj, shj, sgj, shtj, sgbj, rain, snow, rainls, wflxrox,      &
                  depbrol, gustrol, utendcv, vtendcv, ozchm, hno3phs, nh3phs, nh4phs, &
                  il1, il2, delt, dtadv, jlat, kount, itrac, ipam, lstag,             &
                  isvchem, saverad, save3hr, ishf, msg)

!
#if defined (carbon)
#if defined (specified_co2)
        xrow(1:ilg,1:ilev,ico2) = rmco2
#endif
#endif
!
! =============================================================================
!
  call radiation(phys_arrays, xrow, unotnd, rhc, pressg, shtj, shj, dshj, dz, qc, &
                 tfrow, hrow, qlwc, qiwc, rmixrol, smixrol, rrefrol, srefrol, &
                 zclf, zcdn, qcwvar, sclfrow_pre, scdnrow_pre, slwcrow_pre, tcvrow_pre, bcyload, &
                 lclw, lcsw, radj, kount, jlat, ipam, ivtau, israd, &
                 saverad, savebeg, save3hr, il1, il2, lev)
  !
  !=======================================================================
  !     * accumulate the physical effects contributions.
  do l=1,ilev
    do il=il1,il2
      ttg(il,l) = ttg(il,l) + phys_arrays%hrsrow(il,l) + phys_arrays%hrlrow(il,l)
    end do
  end do ! loop 350
!
! =============================================================================
! Call the interface to gas-phase chemistry, when switch_gas_chem = TRUE
  if (switch_gas_chem) then

     phys_arrays%wflxrow = wflxrox
     call gas_chem(phys_arrays, xrow, qrow, throw, tfrow, pressg, shj, shtj, &
                   cszchem, savetr, dtadv, kount, msg, il1, il2, ilg)
  end if
  !
  !=======================================================================
  !     * perform land surface processes calculations.
  !       --------------------------------------------
  call surface(phys_arrays, throw, qrow, urow, vrow, xrow, sgj, shj, shxkj, &
               pressg, hfsrol, qfsrol, hfsrot, cdmrot, qgrot, qfsrot, &
               qgrow, cdm, cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
               fwatrow, fcanrow, prerow, rain, snow, gtrowl, snorowl, fnrol, &
               gustrol, zsnm, zspd, zspdso, zspdsbs, gtrowbs, ustarbs, &
               radj,   dlonrow, arearow, jlat, il1, il2, ilg, iosic, &
               kount,  gmt, savebeg, saverad, save3hr, sicn_crt, lstag)

  !=======================================================================
  !     * tracer-specific injections and sinks.
  !
  !* calculate height and pressure.
  !
  call pahgt2(pf, ph, zf, zh, throw, tfrow, shj, shtj, pressg, &
              ilg, ilev, il1, il2, ilevp1)

  call insemip3(phys_arrays, xrow, throw, qrow, hrow, pressg, zf, dp, depbrol, &
                dshj, shj, shtj1, gtrowl, gtrowbs, ustarbs, snorowl, fcanrow,  &
                docem1, docem2, docem3, docem4, dbcem1, dbcem2,                &
                dbcem3, dbcem4, dsuem1, dsuem2, dsuem3, dsuem4, ogpp,          &
                prerow, bsfrac, smfrac, fwatrow, fnrol, zspdso, zspdsbs, zsnm, &
                iosic, iowat, irlic, iulak,                                    &
                sicn_crt, saverad, isvchem, isbeg, kount, ipam, dtadv, il1, il2, ilg)
  !
  !=======================================================================
  !     * vertical diffusion, surface fluxes and screen-level fields.
  !       ----------------------------------------------------------------
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
  call vrtdf(phys_arrays, xrow, qrow, throw, urow, vrow, tfrow, tsgb, utg, vtg, &
             pressg, shj, shtj, sgj, sgbj, shtxkj, shxkj, dsgj, dshj, dzth,     &
             utendcv, utendgw, vtendcv, vtendgw, zclf, wsub,                    &
             zspd, qgrot, cdmrot, qfsrot, hfsrot, qgrow, cdm, qfsrol, hfsrol,   &
             iowat, iosic, ipam, saverad, savebeg, dtadv, il1, il2, ilg)
  !
!=====================================================================
!     * piecewise lognormal approximation (pla) aerosol model (pam).
!
#if (defined(pla) && defined(pam))
!
        kxtra1=.false.
        kxtra2=.false.
#if defined (xtrapla1)
        kxtra1=.true.
#endif
#if defined (xtrapla2)
        kxtra2=.true.
#endif
        zfsh(il1:il2)=0.
        leva=22
        tmin(:) = modl_tracers(:) % tmin
        call pamdriv(phys_arrays%oednrow,phys_arrays%oercrow,phys_arrays%oidnrow,phys_arrays%oircrow,phys_arrays%svvbrow, &
                phys_arrays%psvvrow,phys_arrays%svmbrow,phys_arrays%svcbrow, &
                phys_arrays%devbrow,phys_arrays%pdevrow,phys_arrays%dembrow,phys_arrays%decbrow, &
                phys_arrays%divbrow,phys_arrays%pdivrow,phys_arrays%dimbrow,phys_arrays%dicbrow,phys_arrays%revbrow, &
                phys_arrays%prevrow,phys_arrays%rembrow,phys_arrays%recbrow,phys_arrays%rivbrow,phys_arrays%privrow, &
                phys_arrays%rimbrow,phys_arrays%ricbrow, &
                xrow,phys_arrays%sfrcrol,iaindt,ilg,ntrac, &
                il1,il2,iso2,ihpo,igs6,igsp,ntracp, &
                ilev,ican,zh,zf,ph,pf,dp,throw,qrow, &
                qtn,hmn,rhc,hrow,wg,wsub,zmratep,zmlwc,zfsnow, &
                zfrain,zclf,clrfr,clrfs,zfevap,zfsubl, &
                phys_arrays%pbltrow,smfrac,fcs,fgs,fc,fg, &
                zspd,zspdso,zspdsbs,cdml,cdmnl,ustarbs, &
                phys_arrays%flndrow,fwatrow,phys_arrays%sicnrow,gtrowbs,fnrol, &
                fcanrow,phys_arrays%spotrow,phys_arrays%st02row,phys_arrays%st03row,phys_arrays%st04row, &
                phys_arrays%st06row,phys_arrays%st13row,phys_arrays%st14row,phys_arrays%st15row,phys_arrays%st16row, &
                phys_arrays%st17row,phys_arrays%suz0row,bsfrac,phys_arrays%pdsfrow,atau,zfsh,pressg, &
                sgpp,ogpp,docem1,docem2,docem3,docem4,dbcem1, &
                dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
                dsuem4,o3phs,hno3phs,nh3phs,nh4phs,dtadv, &
                co2_ppm,kount,tmin,phys_arrays%zcdnrow,phys_arrays%bcicrow,depbrol, &
                phys_arrays%cornrow,phys_arrays%cormrow,phys_arrays%rsn1row,phys_arrays%rsm1row, &
                phys_arrays%vrn1row,phys_arrays%vrm1row,phys_arrays%rsn2row,phys_arrays%rsm2row,phys_arrays%vrn2row, &
                phys_arrays%vrm2row,phys_arrays%rsn3row,phys_arrays%rsm3row,phys_arrays%vrn3row,phys_arrays%vrm3row, &
                phys_arrays%vncnrow,phys_arrays%vasnrow,phys_arrays%vscdrow,phys_arrays%vgsprow,phys_arrays%sncnrow, &
                phys_arrays%ssunrow,phys_arrays%scndrow,phys_arrays%sgsprow,phys_arrays%defxrow,phys_arrays%defnrow, &
                phys_arrays%acasrow,phys_arrays%acoarow,phys_arrays%acbcrow,phys_arrays%acssrow,phys_arrays%acmdrow, &
                phys_arrays%ntrow,phys_arrays%n20row,phys_arrays%n50row,phys_arrays%n100row,phys_arrays%n200row, &
                phys_arrays%wtrow,phys_arrays%w20row,phys_arrays%w50row,phys_arrays%w100row,phys_arrays%w200row, &
                phys_arrays%ccnrow, &
                phys_arrays%ccnerow,phys_arrays%cc02row,phys_arrays%cc04row,phys_arrays%cc08row,phys_arrays%cc16row, &
                phys_arrays%rcrirow,phys_arrays%supsrow,phys_arrays%voaerow,phys_arrays%vbcerow,phys_arrays%vaserow, &
                phys_arrays%vmderow,phys_arrays%vsserow,phys_arrays%voawrow,phys_arrays%vbcwrow,phys_arrays%vaswrow, &
                phys_arrays%vmdwrow,phys_arrays%vsswrow,phys_arrays%voadrow,phys_arrays%vbcdrow,phys_arrays%vasdrow, &
                phys_arrays%vmddrow,phys_arrays%vssdrow,phys_arrays%voagrow,phys_arrays%vbcgrow,phys_arrays%vasgrow, &
                phys_arrays%vmdgrow,phys_arrays%vssgrow,phys_arrays%vasirow,phys_arrays%vas1row,phys_arrays%vas2row, &
                phys_arrays%vas3row,phys_arrays%henrrow,phys_arrays%o3frrow,phys_arrays%h2o2frrow,phys_arrays%wparrow, &
                phys_arrays%vccnrow,phys_arrays%vcnerow,phys_arrays%dmacrow,phys_arrays%dmcorow,phys_arrays%dnacrow, &
                phys_arrays%dncorow,phys_arrays%duwdrow,phys_arrays%dustrow,phys_arrays%duthrow,phys_arrays%fallrow, &
                phys_arrays%fa10row,phys_arrays%fa2row ,phys_arrays%fa1row ,phys_arrays%usmkrow,phys_arrays%defarow, &
                phys_arrays%defcrow,sicn_crt,saverad,isvdust,leva,mynode)
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
#if defined (radforce)
      iradforce=1
#else
      iradforce=0
#endif
      call pamdiag(xrow,ilg,ntrac,iaindt,il1,il2, &
              ilev,dp,throw,rhc,ph,phys_arrays%cldtrol,phys_arrays%cszrol, &
              phys_arrays%ssldrow,phys_arrays%ressrow,phys_arrays%vessrow,phys_arrays%dsldrow,phys_arrays%redsrow, &
              phys_arrays%vedsrow,phys_arrays%bcldrow,phys_arrays%rebcrow,phys_arrays%vebcrow,phys_arrays%ocldrow, &
              phys_arrays%reocrow,phys_arrays%veocrow,phys_arrays%amldrow,phys_arrays%reamrow,phys_arrays%veamrow, &
              phys_arrays%fr1row,phys_arrays%fr2row,phys_arrays%sulirow,phys_arrays%rsuirow,phys_arrays%vsuirow, &
              phys_arrays%f1surow,phys_arrays%f2surow,phys_arrays%bclirow,phys_arrays%rbcirow,phys_arrays%vbcirow, &
              phys_arrays%f1bcrow,phys_arrays%f2bcrow,phys_arrays%oclirow,phys_arrays%rocirow,phys_arrays%vocirow, &
              phys_arrays%f1ocrow,phys_arrays%f2ocrow,phys_arrays%sdvlrow,phys_arrays%sdnurow,phys_arrays%sdmarow, &
              phys_arrays%sdacrow,phys_arrays%sdcorow,phys_arrays%sssnrow,phys_arrays%smdnrow,phys_arrays%sianrow, &
              phys_arrays%sssmrow,phys_arrays%smdmrow,phys_arrays%sewmrow,phys_arrays%ssumrow,phys_arrays%socmrow, &
              phys_arrays%sbcmrow,phys_arrays%siwmrow,phys_arrays%tnssrow,phys_arrays%tnmdrow,phys_arrays%tniarow, &
              phys_arrays%tmssrow,phys_arrays%tmmdrow,phys_arrays%tmocrow,phys_arrays%tmbcrow,phys_arrays%tmsprow, &
              phys_arrays%snssrow,phys_arrays%snmdrow,phys_arrays%sniarow,phys_arrays%smssrow,phys_arrays%smmdrow, &
              phys_arrays%smocrow,phys_arrays%smbcrow,phys_arrays%smsprow,phys_arrays%siwhrow,phys_arrays%sewhrow, &
              phys_arrays%pm25row,phys_arrays%pm10row,phys_arrays%dm25row,phys_arrays%dm10row,saverad,iradforce)
#endif
  !====================================================================
  !     * re-define carbon tracer mmr under certain options.
  !
#if defined (carbon)
#if defined (specified_co2)
        xrow(1:ilg,1:ilev,ico2) = rmco2
#endif
#if defined (specified_anncycle_co2_lowlev)
        xrow(il1:il2,ilev,ico2) = xrow(il1:il2,ilev,ico2) + offset_co2_mmr_lowlevp
#endif
#endif
  !====================================================================
  !     * calculate the diagnostic vertically-integrated tracers.
  !
  do n=1,ntrac
    do il=il1,il2
      phys_arrays%xtviros(il,n) = 0.
      do jk=1,ilev
        phys_arrays%xtviros(il,n) = phys_arrays%xtviros(il,n) + &
                              dzth(il,jk)*xrow(il,jk,n)
        phys_arrays%xtvirow(il,n) = phys_arrays%xtvirow(il,n) + &
                              dzth(il,jk)*xrow(il,jk,n)*saverad
        phys_arrays%xtvirom(il,n) = phys_arrays%xtvirom(il,n) + &
                              dzth(il,jk)*xrow(il,jk,n)*savemon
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
      pwatrol(il) = pwatrol(il) + dzth(il,l)*qrow(il,l)
    end do
  end do ! loop 650
  !=======================================================================
  ! * Accumulate diagnostic output fields.

  do il=il1,il2
    phys_arrays%pwatrow(il)   = phys_arrays%pwatrow(il) + pwatrol(il) * saverad
    phys_arrays%pwatrom(il)   = phys_arrays%pwatrom(il) + pwatrol(il) * savemon
    phys_arrays%pwat3hrow(il) = phys_arrays%pwat3hrow(il) + pwatrol(il) * save3hr
    phys_arrays%psarow (il)   = phys_arrays%psarow (il) + 0.01 * pressg (il) * saverad
    phys_arrays%pwatirol(il)  = pwatrol(il)
    if (switch_gas_chem) then
      phys_arrays%avsprow(il) = phys_arrays%avsprow(il) + pressg(il)*saverad
    endif
  end do ! loop 955

  !====================================================================
  ! * Accumulate the lowest model level ("SURFACE") tracer field.
  !
  do n=1,ntrac
    do il=il1,il2
      rhoair = ph(il,ilev) / (rgas*throw(il,ilev))
      phys_arrays%xsrfrow(il,n)=phys_arrays%xsrfrow(il,n)+xrow(il,ilev,n)*rhoair*saverad
#if defined decoupled_bgc_co2
!        for c4mip radiatively coupled simulation make ocean see pi co2
!        i.e. biogeochemistry is decoupled
      if(n == ico2) then
        phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+284.317*1.5188126*1.e-6*savebeg
      else
        phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+xrow(il,ilev,n)*savebeg
      endif
#else
         phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+xrow(il,ilev,n)*savebeg
#endif
    end do
  end do
  !=====================================================================
  !     * calculate total water.
  !
  do l=1,ilev
    do il=il1,il2
      xrow(il,l,ih2o) = qrow(il,l)/(1.-qrow(il,l)) + &
                            xrow(il,l,ilwc) + xrow(il,l,iiwc)
    end do
  end do ! loop 973
  !
  !      * store bc deposition for use at next timestep.
  !
  phys_arrays%depbrow(il1:il2)=depbrol(il1:il2)
  !=======================================================================
  !
  !     * accumulate the surface flux (real :: or implied).
  !
  do n=1,ntrac
    do il=il1,il2
      phys_arrays%xfsrow(il,n) = phys_arrays%xfsrow(il,n) + phys_arrays%xsfxrow(il,n)*saverad
    end do
  end do
  !=======================================================================
  !     * calculate tendencies for temperature, specific humidity and
  !     * tracers. also output final specific humidity and tracer
  !     * mixing ratios.
  !
  do l=1,ilev
    do il=il1,il2
      ttg  (il,l)   = ttg(il,l) + (throw(il,l)-tg(il,l))*rcdt
      qtg  (il,l)   = (qrow (il,l)-qg(il,l))*rcdt
      qorow(il,l)   =  qrow(il,l)
    end do
  end do
  !
  do n=1,ntrac
    do l=1,ilev
      do il=il1,il2
        xtg  (il,l,n) = (xrow(il,l,n)-xg(il,l,n))*rcdt
        xorow(il,l,n) =  xrow(il,l,n)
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
      if (l>=nint(phys_arrays%pbltrow(il))) then
        pblhrol(il) = pblhrol(il) + dz(il,l)
      end if
#if defined (tprhsc)
          phys_arrays%ttpkrow(il,l) = phys_arrays%ttpkrow(il,l) + dtodt*saverad
#endif
    end do
  end do ! loop 975
  !
  !     * for now, pbl height is not accumulated. should it be in the
  !     * future, the instantaneous calculation (pblhrol) is avaialable.
  !
  do il=il1,il2
    phys_arrays%pblhrow(il) = pblhrol(il)
  end do ! loop 976

#if defined (tprhs)
!
!     * accumulate temperature tendency.
!
      do l=1,ilev
      do il=il1,il2
          phys_arrays%ttprow(il,l) = phys_arrays%ttprow(il,l) + ttg(il,l)*saverad
  end do
  end do ! loop 992
#endif
#if defined (qprhs)
!
!     * accumulate specific humidity tendency.
!
      do l=1,ilev
      do il=il1,il2
          phys_arrays%qtprow(il,l) = phys_arrays%qtprow(il,l) + qtg(il,l)*saverad
  end do
  end do ! loop 993
#endif
#if defined (uprhs)
!
!     * accumulate u-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          phys_arrays%utprow(il,l) = phys_arrays%utprow(il,l) + utg(il,l)*saverad
  end do
  end do ! loop 994
#endif
#if defined (vprhs)
!
!     * accumulate v-wind tendency.
!
      do l=1,ilev
      do il=il1,il2
          phys_arrays%vtprow(il,l) = phys_arrays%vtprow(il,l) + vtg(il,l)*saverad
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
          phys_arrays%xtprow(il,l,n) = phys_arrays%xtprow(il,l,n) + xtg(il,l,n)*saverad
        end do
      end do
      end do
#endif
  ! instantaneous samples for diagnostics
  do l=1,ilev
    do il=il1,il2
      phys_arrays%ttprol(il,l) = ttg(il,l)
      phys_arrays%qtprol(il,l) = qtg(il,l)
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

end module physics_mod
