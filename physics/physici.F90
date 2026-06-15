!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module physics_mod

implicit none; private

public :: physici

contains

subroutine physici(jlat, qg, tg, xg, ug, vg, pressg, wg,  &
                   qorow, xorow, qtg, ttg, xtg, utg, vtg, &
                   sgj, shj, sgbj, shtj, dsgj, dshj,      &
                   radj,   arearow,  ilsl, jl,  dlonrow,  &
                   ivtau, dtadv,  lev, il1, il2, ilgp,    &
                   phys_arrays,                           &
                   ! These are non-zero when gas-chem runs in MAM config
                   ihymrg, ihyfrc)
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
  use times_mod,   only : delt, kount, gmt
  use phys_consts, only : grav, rgas, rgasv, cpres, rgocp, pi, daylnt, eps1
  use intervals,   only : lcsw, lclw, lscosp, isbeg, israd, ismon, ishf
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use tracers_info_mod, only: iiwc, ilwc, ih2o, ico2, ibcy, itta, ittb, itn5, &
                              itnx, offset_co2_mmr_lowlevp
  use tileinfo_mod,     only: iosic, iowat, iulak, irlic
  use radcons_mod,      only: rmco2

  use condensation_mod, only : condensation
  use convection_mod,   only : convection
  use radiation_mod,    only : radiation
  use insemip_mod,      only : insemip3
  use input_interp_mod, only : input_interp
  use gas_chem_mod,     only : gas_chem
  use vrtdf_mod,        only : vrtdf
  use surface_mod,      only : surface
  use gwd_mod,          only : gwd
  use pam_driver_mod,   only : pam_driver
  use xtchem_mod,       only : xtchem
  use partition_mod
  use pbl_diag_mod,     only : pbl_diag
  use tropopause_mod,   only: wmo_tropopause
  use interpolation,    only: lerp
  use surface_index,    only : surface_index_diag
  use grid_calc,    only : height_pressure_from_sigma, &
                           vertical_integral_hydrostatic_mass_weighted
  use diag_ver_int_transport, only : vert_int_transports_diag

  !
  implicit none

  real, intent(in) :: dtadv  !< Advective timestep for atmospheric model \f$[seconds]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilgp !< physics "chained latitude" dimension \f$[unitless]\f$
  integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: lev    !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: ihymrg !< level index where the tropospheric hybrid tracers merge with the stratospheric mixing ratio tracers
  integer, intent(in) :: ihyfrc !< level index where the hybrid tracer is forced to zero
  !
  !     * i/o arrays transformed from spectral domain.
  !
  real, intent(in),    dimension(ilg, ilev,ntrac) :: xg !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg, ilev,ntrac) :: xtg !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg, ilev,ntrac) :: xorow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilgp,ilev)       :: ug !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilgp,ilev)       :: utg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilgp,ilev)       :: vg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilgp,ilev)       :: vtg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilgp,ilev)       :: tg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilgp,ilev)       :: ttg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg, ilev)       :: wg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg, ilev)       :: qg !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg, ilev)       :: qtg !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg, ilev)       :: qorow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)             :: pressg   !< Surface pressure \f$[Pa]\f$
  !
  !     * vertical levelling information.
  !
  real, intent(in),   dimension(ilg,lev)  :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev) :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev) :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev) :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),   dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  !
  !     * other i/o arrays/variables passed through call.
  !
  real, intent(in),   dimension(ilg) :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),   dimension(ilg) :: arearow !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg) :: dlonrow !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg) :: ilsl !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg) :: jl !<
  !
  type(phys_arrays_type), intent(inout) :: phys_arrays
  !
  real :: dtodt
  real :: dxodt

  real :: fac
  real :: fact1
  real :: fact2

  integer :: i
  integer :: idimr !<
  integer :: il
  integer :: ilbad
  integer :: ilen
  integer :: istagg
  integer :: iunstagg
  integer :: jk
  integer :: jlatt
  integer :: l
  logical :: lstag !< Variable description\f$[units]\f$
  integer :: msg  !< msg=ilev-levs (total levels minus moisture levels)
  integer :: n
  !real :: pbot1
  !real :: pbot2
  !real :: ptop1
  !real :: ptop2
  !real :: qmr
  !real :: qmra
  !real :: qreff
  real :: rcdt
  real :: rhoair
  real :: rog
  real :: save1hr
  real :: save3hr
  real :: save6hr
  real :: savebeg
  real :: savemon
  real :: saverad
  real :: savehf
  real :: sicn_crt
  real :: sigdiff1
  real :: sigdiff2
  real :: sigdiff3
  real :: tauscal
  real :: x
  integer :: trop_lower
  real :: trop_index
  real :: trop_height

  !
  real, parameter :: zero = 0.0

  ! * In MAM mode, GSPONG=true/false means the non-zonal sponge is on/off.
  ! * "NAZMTH" is the number of azimuths for the Hines non-orographic gwd
  ! * scheme and "NHAR" is the number of harmonics for the Medvedev-Klassen
  ! * non-orographic gwd scheme.
  !
  ! * For the Scinocca non-orographic gwd scheme:
  ! * NCDIM - number of phase speeds used to discretize the spectrum.
  ! * NADIM - number of azimuthal directions.
  !
  logical :: gspong   !< GSPONG=true/false means the non-zonal sponge is on/off
  data gspong  /.true./

  integer :: nazmth   !< number of azimuths for the Hines non-oro gwd scheme
  integer :: nhar     !< number of harmonics for the Medvedev-Klassen scheme
  integer :: nadim    !< number of azimuthal directions for the Scinocca scheme
  integer :: ncdim    !< number of phase speeds used to discretize the spectrum
  data nazmth,nhar /8,15/
  data ncdim,nadim /15,4/

  ! Local gas-phase chemistry variables
  real, dimension(ilg)        :: cszchem
  real, dimension(ilg,ilev,2) :: trprtw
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
  real,   dimension(ilg,ilev)         :: zfevap !<
  real,   dimension(ilg,ilev)         :: zclf !<
  real,   dimension(ilg,ilev)         :: zmratep !<
  real,   dimension(ilg,ilev)         :: zfsnow !<
  real,   dimension(ilg,ilev)         :: zmlwc !<
  real,   dimension(ilg,ilev)         :: zcdn !<
  real,   dimension(ilg,ilev)         :: dpog !<
  real,   dimension(ilg,ilev)         :: shtxkj !<
  real,   dimension(ilg,ilev)         :: wsub !<
  real,   dimension(ilg,ilev)         :: shxkj !<
  real,   dimension(ilg,ilev)         :: tsgb !<
  real,   dimension(ilg,ilev)         :: urow !<
  real,   dimension(ilg,ilev)         :: vrow !<
  real,   dimension(ilg,ilev)         :: unotnd !<
  real,   dimension(ilg,ilev)         :: qlwc !<
  real,   dimension(ilg,ilev)         :: qiwc !<
  real,   dimension(ilg,ilev)         :: qc !<
  real,   dimension(ilg,ilev)         :: rhc !<
  real,   dimension(ilg,ilev)         :: qcwvar !<
  real,   dimension(ilg,ilev)         :: dz !<
  real,   dimension(ilg,ilev)         :: ozchm !<
  real,   dimension(ilg,ilev)         :: o3phs
  real,   dimension(ilg,ilev)         :: hno3phs
  real,   dimension(ilg,ilev)         :: nh3phs
  real,   dimension(ilg,ilev)         :: nh4phs
  real,   dimension(ilg,ilev)         :: sgpp !<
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
  real,   dimension(ilg,ilev)         :: bcyload !<
  real,   dimension(ilg,ilev)         :: sclfrow_pre !<
  real,   dimension(ilg,ilev)         :: scdnrow_pre !<
  real,   dimension(ilg,ilev)         :: slwcrow_pre !<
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
  real,   dimension(ilg)              :: atau !< Aging time scale of hydrophobic black carbon \f$[s]\f$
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
  real,   dimension(ilg)              :: bsfrac !<
  real,   dimension(ilg)              :: gtrowl !<
  real,   dimension(ilg)              :: snorowl !<
  real,   dimension(ilg)              :: fnrol !<
  real,   dimension(ilg)              :: prerow !<
  real,   dimension(ilg)              :: gtrowbs !<
  real,   dimension(ilg)              :: ustarbs !<
  real,   dimension(ilg)              :: cdml !< drag coefficient for momentum over land \f$[unitless]\f$
  real,   dimension(ilg)              :: cdmnl !< drag coefficiient for momentum over no land \f$[unitless]\f$
  real,   dimension(ilg)              :: zspd !< wind speed of lowest model level \f$[m s-1]\f$
  real,   dimension(ilg)              :: zspdso !<
  real,   dimension(ilg)              :: zspdsbs !<
  real,   dimension(ilg)              :: zsnm !<
  real,   dimension(ilg)              :: smfrac !<
  real,   dimension(ilg)              :: cdm !< gridbox mean drag coefficient for momentum \f$[unitless]\f$
  real,   dimension(ilg)              :: pwatrol !<
  real,   dimension(ilg)              :: pwat_tmp !<
  real,   dimension(ilg)              :: hfsrol !<
  real,   dimension(ilg)              :: qfsrol !<
  real,   dimension(ilg)              :: gustrol !<
  real,   dimension(ilg)              :: rainls !<
  real,   dimension(ilg)              :: rain !<
  real,   dimension(ilg)              :: snow !<
  real,   dimension(ilg)              :: depbrol !<
  real,   dimension(ilg)              :: fc !< fraction of canopy within a land tile \f$[unitless]\f$
  real,   dimension(ilg)              :: fg !< fraction of bare ground within a land tile \f$[unitless]\f$
  real,   dimension(ilg)              :: fcs !< fraction of canopy with snow cover within a land tile \f$[unitless]\f$
  real,   dimension(ilg)              :: fgs !< fractions of bare ground with snow cover within a land tile \f$[unitless]\f$
  real,   dimension(ilg)              :: fwatrow !<
  real,   dimension(ilg,im)           :: cdmrot !< drag coefficient for momentum over each tile \f$[unitless]\f$
  real,   dimension(ilg,im)           :: cdhrot !< drag coefficeint for heat over each tile \f$[unitless]\f$
  real,   dimension(ilg,im)           :: z0_momentum_rot !< surface roughness for momentum \f$[m]\f$
  real,   dimension(ilg,im)           :: z0_heat_rot !< surface roughness for heat \f$[m]\f$
  real,   dimension(ilg,im)           :: qgrot !< specific humidity of atmosphere directly above surface for each tile \f$[kg kg-1]\f$
  real,   dimension(ilg,im)           :: hfsrot !< surface moisture flux over each tile \f$[kg m-2 s-1]\f$
  real,   dimension(ilg,im)           :: qfsrot !< surface heat flux over each tile \f$[W m-2]\f$
  !
  real,   dimension(ilg,ilev,ntrac)   :: xprow !<

  ! * internal arrays
  real, dimension(ilg,ilev) :: p_therm_mid              !< Pressure on thermodynamic mid-levels \f$[Pa]\f$
  real, dimension(ilg,ilev) :: z_therm_mid              !< Physical height of thermodynamic mid-levels \f$[m]\f$
  real, dimension(ilg,ilev) :: p_therm_interface        !< Pressure on thermodynamic interface-levels \f$[Pa]\f$
  real, dimension(ilg,ilev) :: z_therm_interface        !< Physical height of thermodynamic interface-levels \f$[m]\f$

  !
  !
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
  !     * debug "HOOKS" (set to kount and jlat, respectively).
  !
  common /ideb/ jlatt
  !$omp threadprivate (/ideb/)
  !
  !=====================================================================
  !     * set debug "HOOKS".
  !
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
  !     * interpolate selected Physics input fields to current timestep.
  !
  call input_interp(phys_arrays, gmt, ivtau, il1, il2, ilg)
  !
  !=======================================================================
  !     * scaling factors for saving accumulated fields.
  !
  savebeg = 1./real(isbeg)
  saverad = 1./real(israd)
  savemon = 1./real(ismon)
  save1hr = 1./real(1*nint(3600./delt))
  save3hr = 1./real(3*nint(3600./delt))
  save6hr = 1./real(6*nint(3600./delt))
  savehf  = 1./real(ishf)
  rcdt    = 1./dtadv
  fac     = 1./(grav*dtadv)
  msg     = ilev-levs
  !
  ! zero out BC deposition at the start of the Physics step
  depbrol(il1:il2) = 0.

  !     * define slice of dry-adiabatic layer definition for physics.

  call sigxk2x (shtxkj, shxkj, shj, shtj, ilev, ilev+1, ilg, il1, il2, rgocp)
  !
  !     * initialize momentum work fields (urow,vrow) to incoming (ug,vg)
  !     * and initialize momentum tendency fields.
  !
  urow   (il1:il2, 1:ilev) = ug(il1:il2, 1:ilev)
  vrow   (il1:il2, 1:ilev) = vg(il1:il2, 1:ilev)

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

  call calc_gph(phys_arrays%zgrol, throw, shtj, pressg, phys_arrays%phisrow, rgas, ilg, &
                ilev, lev, il1, il2)

  ! relative humidity (computed as in diagnostics)
  call layer_rh_diag(phys_arrays%rhrol, phys_arrays%tarol, phys_arrays%qarol, &
                     pressg, throw, ilg, ilev, il1, il2)
  !
  !* calculate pressure.
  do l = 1,ilev
     dp(il1:il2,l) = pressg(il1:il2) * dshj(il1:il2,l)
     ph(il1:il2,l) = shj (il1:il2,l) * pressg(il1:il2)
     dpog(il1:il2,l) = dp(il1:il2,l) / grav
  end do
  !
  !==========================================================================
  ! When gas-phase chemistry is active and the dynamic core is spectral,
  ! partition tropospheric and stratospheric tracers.
  if (phys_options%gas_chem .and. .not. phys_options%use_gem) then
    call partition_pre( il1, il2, ihymrg, dtadv, xrow, trprtw )
  endif
  !
  ! * Modify the specific humidity to use as a proxy for methane oxidation.
  ! * This is not done when gas-phase chemistry is active.
  ! * The code used to be in-lined here but is now contained in subroutine
  ! * methane_ox of module CanAM/physics/atmosphere/species/partition_mod.F90.
  if (.not. phys_options%gas_chem) then
    call methane_ox (il1, il2, dtadv, ph, qrow)
  endif
  !
  !=======================================================================
  ! * Envelope gravity-wave drag and roof drag.
  !
  call gwd (phys_arrays, throw, urow, vrow, tfrow, tsgb, &
            pressg, shj, sgj, sgbj, shxkj, dsgj, &
            radj, utendcv, utendgw, vtendcv, vtendgw, &
            gspong, phys_options%scheme_nogwd, ncdim, nadim, nazmth, nhar, &
            kount, saverad, dtadv, il1, il2, ilg)
  !
  !====================================================================
  !     * cloud microphysics.
  !
  if (phys_diag%xprhsc) then
      xprow(il1:il2, 1:ilev, 1:ntrac) = xrow(il1:il2, 1:ilev, 1:ntrac)
  end if
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
  call condensation(phys_arrays, throw, qrow, xrow, pressg, tfrow, hrow, zclf,    &
                    qlwc, qiwc, qc, rhc, dshj, shj, shtj, dpog, snow, rainls,     &
                    qcwvar, zfevap, zmratep, zfsnow, zmlwc, zfrain, zfsubl, zcdn, &
                    clrfr, clrfs, rmixrol, smixrol, rrefrol, srefrol, qtn, hmn,   &
                    il1, il2, lev, dtadv, saverad)
  !=======================================================================
  !
  call xtchem(phys_arrays, throw, qrow, xrow, pressg, dlonrow, radj, dshj, &
              shj, shtj1, atau, cszchem, o3phs, hno3phs, nh3phs, nh4phs,   &
              sgpp, depbrol, zclf, zmratep, zfsnow, zfrain, zmlwc, zfevap, &
              clrfr, clrfs, zfsubl, ozchm, gmt, dtadv, saverad,            &
              kount, il1, il2, lev)

  if (phys_diag%xprhsc) then
      do n=1,ntrac
        do jk=1,ilev
          do il=il1,il2
            dxodt           = ( xrow(il,jk,n)-xprow(il,jk,n))*rcdt
            phys_arrays%xtpprow(il,jk,n) = phys_arrays%xtpprow(il,jk,n) + dxodt*saverad
          end do
        end do
      end do
  end if
  ! =============================================================================
  !
  !     * mass flux convergence penetrative deep scheme.
  !       ----------------------------------------------
  !
  !=======================================================================
  ! * store temperature in unotnd prior to convection, to be passed
  ! * as input to radiation which is consistent with cloud optical properties.
  ! * also calculate layer thickness to be used in several places.
  !
  rog=rgas/grav
  do l = 1, ilev
    do i = il1, il2
      unotnd(i,l) = throw(i,l)
      dz    (i,l) = rog * unotnd(i,l) * log(shtj(i,l+1)/shtj(i,l))
    end do
  end do
  !
  if (phys_options%pla) then
     idimr = 17
     if (phys_diag%pfrc) then
        bcyload(il1:il2, 1:ilev) = phys_arrays%bcicfrow(il1:il2, 1:ilev)
     else
        bcyload(il1:il2, 1:ilev) = phys_arrays%bcicrow(il1:il2, 1:ilev)
     end if
  else
     idimr = 9
     bcyload(il1:il2, 1:ilev) = xrow(il1:il2,1:ilev,ibcy)
  end if
  !
  sclfrow_pre(il1:il2, 1:ilev) = phys_arrays%sclfrow(il1:il2, 1:ilev)
  scdnrow_pre(il1:il2, 1:ilev) = phys_arrays%scdnrow(il1:il2, 1:ilev)
  slwcrow_pre(il1:il2, 1:ilev) = phys_arrays%slwcrow(il1:il2, 1:ilev)
  !
  ! * Update tfrow to be consistent with modified throw.
  !
  call thcal4 (tfrow, throw, phys_arrays%gtrow, &
               shj, shtj, shxkj, ilev, ilev+1, ilg, il1, il2)
  !
  call convection(phys_arrays, throw, qrow, urow, vrow, xrow, pressg, tfrow, prerow, &
                  dpog, dshj, shj, sgj, shtj, sgbj, rain, snow, rainls, depbrol,     &
                  gustrol, utendcv, vtendcv, ozchm, hno3phs, nh3phs, nh4phs,         &
                  il1, il2, delt, dtadv, jlat, kount, lstag,                         &
                  saverad, save1hr, save3hr, save6hr, savehf, ishf, msg)
!
! =============================================================================
! Call the interface to gas-phase chemistry, when phys_options%gas_chem = TRUE
  if (phys_options%gas_chem) then

     call gas_chem(phys_arrays, xrow, qrow, throw, tfrow, pressg, shj, shtj, &
                   cszchem, saverad, delt, dtadv, kount, msg, il1, il2, ilg)
  end if
!
! =============================================================================
!
  if (phys_options%carbon .and. phys_options%specified_co2) then
        xrow(1:ilg,1:ilev,ico2) = rmco2
  end if
!
  call radiation(phys_arrays, xrow, unotnd, rhc, pressg, shtj, shj, shxkj, dshj, dz,  &
                 tfrow, hrow, qlwc, qiwc, qcwvar, rmixrol, smixrol, rrefrol, srefrol, &
                 zclf, zcdn, sclfrow_pre, scdnrow_pre, slwcrow_pre, bcyload, dlonrow, &
                 qc, lclw, lcsw,  lscosp, radj, kount, jlat, idimr, ivtau, israd,     &
                 saverad, savebeg, save6hr, save3hr, save1hr, il1, il2, lev)
  !
  !=======================================================================
  !     * accumulate the physical effects contributions.
  do l=1,ilev
    do il=il1,il2
      ttg(il,l) = ttg(il,l) + phys_arrays%hrsrow(il,l) + phys_arrays%hrlrow(il,l)
    end do
  end do ! loop 350
  !
  !=======================================================================
  !     * perform land surface processes calculations.
  !       --------------------------------------------
  call surface(phys_arrays, throw, qrow, urow, vrow, xrow, sgj, shj, shxkj, &
               pressg, hfsrol, qfsrol, hfsrot, cdmrot, cdhrot, z0_momentum_rot, &
               z0_heat_rot, qgrot, qfsrot, &
               qgrow, cdm, cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
               fwatrow, fcanrow, prerow, rain, snow, gtrowl, snorowl, fnrol, &
               gustrol, zsnm, zspd, zspdso, zspdsbs, gtrowbs, ustarbs, &
               radj,   dlonrow, arearow, jlat, il1, il2, ilg, iosic, &
               kount,  gmt, savebeg, saverad, save1hr, save3hr, save6hr, &
               sicn_crt, lstag)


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
                iosic, iowat, irlic, iulak,  radj,                             &
                sicn_crt, saverad, isbeg, kount, dtadv, il1, il2, ilg)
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
             pressg, shj, shtj, sgj, sgbj, shtxkj, shxkj, dsgj, dshj, dpog,     &
             utendcv, utendgw, vtendcv, vtendgw, zclf, wsub,                    &
             zspd, qgrot, cdmrot, qfsrot, hfsrot, qgrow, cdm, qfsrol, hfsrol,   &
             iowat, iosic, saverad, savebeg, dtadv, il1, il2, ilg)
  !


!=====================================================================
!     * piecewise lognormal approximation (pla) aerosol model (pam).
!
   if (phys_options%pla .and. phys_options%pam) then
      call pam_driver(phys_arrays, xrow, throw, qrow, hrow, pressg, rhc, &
                      cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
                      fwatrow, fcanrow, fnrol, gtrowbs, ustarbs, &
                      zspd, zspdso, zspdsbs, zh, zf, ph, pf, dp, &
                      qtn, hmn, depbrol, wg, wsub, zmratep, zmlwc, zfsnow, &
                      zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
                      atau, sgpp, ogpp, docem1, docem2, docem3, docem4, &
                      dbcem1, dbcem2, dbcem3, dbcem4, dsuem1, dsuem2,  &
                      dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs, &
                      il1, il2, ilg, kount, dtadv, saverad, sicn_crt)
!
  end if
  !====================================================================
  !     * re-define carbon tracer mmr under certain options.
  !
  if (phys_options%carbon) then
     if (phys_options%specified_co2) then
        xrow(1:ilg,1:ilev,ico2) = rmco2
     end if
     if (phys_options%specified_anncycle_co2_lowlev) then
        xrow(il1:il2,ilev,ico2) = xrow(il1:il2,ilev,ico2) + offset_co2_mmr_lowlevp
     end if
  end if
  !====================================================================
  !     * calculate the diagnostic vertically-integrated tracers.
  !
  do n=1,ntrac
    do il=il1,il2
      phys_arrays%xtviros(il,n) = 0.
      do jk=1,ilev
        phys_arrays%xtviros(il,n) = phys_arrays%xtviros(il,n) + &
                              dpog(il,jk)*xrow(il,jk,n)
        phys_arrays%xtvirow(il,n) = phys_arrays%xtvirow(il,n) + &
                              dpog(il,jk)*xrow(il,jk,n)*saverad
        phys_arrays%xtvirom(il,n) = phys_arrays%xtvirom(il,n) + &
                              dpog(il,jk)*xrow(il,jk,n)*savemon
      end do
    end do ! loop 600
  end do ! loop 620
  !========================================================================
  !     * calculation of precipitable water.
  !
  pwatrol(il1:il2) = vertical_integral_hydrostatic_mass_weighted (qrow(il1:il2,:), &
                                                                  dpog(il1:il2,:), &
                                                                  ilev,ilg,il1,il2)
  !=======================================================================
  ! * Accumulate diagnostic output fields.

  do il=il1,il2
    phys_arrays%pwatrow(il)   = phys_arrays%pwatrow(il) + pwatrol(il) * saverad
    phys_arrays%pwatrom(il)   = phys_arrays%pwatrom(il) + pwatrol(il) * savemon
    phys_arrays%psarow (il)   = phys_arrays%psarow (il) + 0.01 * pressg (il) * saverad
    phys_arrays%pwatirol(il)  = pwatrol(il)
  end do ! loop 955

  if (phys_diag%extra_diag_3h) then
    do il=il1,il2
      phys_arrays%pwat3hrow(il) = phys_arrays%pwat3hrow(il) + pwatrol(il) * save3hr
    end do ! loop 955
  end if

  if (phys_diag%extra_diag_6h) then
    do il=il1,il2
      phys_arrays%pwat6irol(il) = pwatrol(il)
    end do ! loop 955
  end if
  !====================================================================
  ! * Accumulate the lowest model level ("SURFACE") tracer field.
  !
  do il = il1, il2
     rhoair = ph(il,ilev) / (rgas*throw(il,ilev))
     do n = 1, ntrac
        phys_arrays%xsrfrow(il,n)=phys_arrays%xsrfrow(il,n)+xrow(il,ilev,n)*rhoair*saverad
     end do
  end do
  do n = 1, ntrac
     if (n == ico2 .and. phys_options%decoupled_bgc_co2) then
!        for c4mip radiatively coupled simulation make ocean see pi co2
!        i.e. biogeochemistry is decoupled
        do il = il1, il2
           phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+284.317*1.5188126*1.e-6*savebeg
        end do
     else
        do il = il1, il2
           phys_arrays%xsrfrol(il,n)=phys_arrays%xsrfrol(il,n)+xrow(il,ilev,n)*savebeg
        end do
     end if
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
  ! * Accumulate the surface flux (real or implied).
  !
  do n=1,ntrac
    do il=il1,il2
      phys_arrays%xfsrow(il,n) = phys_arrays%xfsrow(il,n) + phys_arrays%xsfxrow(il,n)*saverad
    end do
  end do
  !
  ! Repartition NOx and HNO3 at the end of physics, if chemistry is on.
  if (phys_options%gas_chem .and. .not. phys_options%use_gem) then
    call partition_post (il1, il2, ihyfrc, trprtw, xrow)
  endif


  !=======================================================================
  !
  ! * Calculate diagnostic human indices
  !
  if (phys_diag%switch_human_surface_index_cmip .or. phys_diag%switch_human_surface_index_eccc) then
      call surface_index_diag(phys_arrays,pressg,ilg,il1,il2,saverad)
  end if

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
  !     * Carsten: This is not done corretly. Should be evaluated as a column
  !                integral before applying temperature tendencies
  !
  phys_arrays%pblhrol(il1:il2) = 0.0
  !
  do l=ilev,1,-1
    do il=il1,il2
      dtodt         = - (ug(il,l) * utg(il,l) + vg(il,l) * vtg(il,l)) / cpres
      ttg(il,l)     = ttg(il,l) + dtodt
      if (l >= nint(phys_arrays%pbltrow(il))) then
        phys_arrays%pblhrol(il) = phys_arrays%pblhrol(il) + dz(il,l)
      end if
      if (phys_diag%tprhsc) then
         phys_arrays%ttpkrow(il,l) = phys_arrays%ttpkrow(il,l) + dtodt*saverad
      end if
    end do
  end do ! loop 975
  !
  ! Accumulate boundary layer height and keep the maximum/minimum daily boundary layer height
  !
  do il=il1,il2
    phys_arrays%pblhrow(il) = phys_arrays%pblhrow(il) + phys_arrays%pblhrol(il) * saverad
    phys_arrays%pblhmaxrow(il) = max(phys_arrays%pblhmaxrow(il),phys_arrays%pblhrol(il))
    phys_arrays%pblhminrow(il) = min(phys_arrays%pblhminrow(il),phys_arrays%pblhrol(il))
  end do

  if (phys_diag%extra_diag_1h) then
    do il=il1,il2
       phys_arrays%pblh1hrow(il) = phys_arrays%pblh1hrow(il) + phys_arrays%pblhrol(il) * save1hr
    end do
  end if

  if (phys_diag%extra_diag_3h) then
    do il=il1,il2
      phys_arrays%pblh3irol(il) = phys_arrays%pblhrol(il)
    end do
  end if
  ! =========================================================================
  !      * Determine vertical integrated transports
  !
  if (phys_diag%switch_vert_int_transports) then

      call height_pressure_from_sigma(z_therm_mid, p_therm_mid, &
                                      z_therm_interface,p_therm_interface, &
                                      throw, tfrow, pressg, phys_arrays%gtrow, &
                                      shj, shtj, ilg, il1, il2, ilev)


      call vert_int_transports_diag(phys_arrays,phys_diag,z_therm_mid,throw,urow,vrow,qrow,dpog,ilg,il1,il2,ilev,saverad)
  end if
  !=============================================================================
  ! Determine information about the tropopause

  if (phys_diag%wmo_tropopause) then
    do il=il1,il2

      ! start looking for trop above this level to avoid boundary layer inversions
      do l=ilev,1,-1
        if (shj(il, l) * pressg(il) < 50000.0) exit
      end do

      trop_index = wmo_tropopause(throw(il, :), phys_arrays%zgrol(il, :), l)

      if (trop_index > 0) then

        trop_lower = int(trop_index)  ! index at altitude above tropopause

        ! linearly interpolate the geopotential height
        phys_arrays%wmotrophgtrol(il) = lerp(phys_arrays%zgrol(il, trop_lower), phys_arrays%zgrol(il, trop_lower + 1), trop_index - trop_lower) / grav
        phys_arrays%wmotrophgtrow(il) = phys_arrays%wmotrophgtrow(il) + phys_arrays%wmotrophgtrol(il) * saverad

        ! linearly interpolate the pressure
        phys_arrays%wmotroppresrow(il) = lerp(shj(il, trop_lower) * pressg(il), shj(il, trop_lower + 1) * pressg(il), trop_index - trop_lower)
        phys_arrays%wmotroppresrow(il) = phys_arrays%wmotroppresrow(il) + phys_arrays%wmotroppresrol(il) * saverad

        ! linearly interpolate the temperature
        phys_arrays%wmotroptemprol(il) = lerp(throw(il, trop_lower), throw(il, trop_lower + 1), trop_index - trop_lower)
        phys_arrays%wmotroptemprow(il) = phys_arrays%wmotroptemprow(il) + phys_arrays%wmotroptemprol(il) * saverad

      else

        ! if tropopause wasn't found, just use the current average to avoid saverad normalization issues.
        ! This isn't strictly correct, but happend rarely and avoids masks or an additional count array that would need to be carried along

        phys_arrays%wmotrophgtrow(il) = phys_arrays%wmotrophgtrow(il) + phys_arrays%wmotrophgtrol(il) * saverad
        phys_arrays%wmotroppresrow(il) = phys_arrays%wmotroppresrow(il) + phys_arrays%wmotroppresrol(il) * saverad
        phys_arrays%wmotroptemprow(il) = phys_arrays%wmotroptemprow(il) + phys_arrays%wmotroptemprol(il) * saverad

      end if ! trop_index
    end do ! il
  end if 

  !=============================================================================
  !=================== EXTRA BOUNDARY LAYER DIAGNOSTICS ========================
  !=============================================================================
  if (phys_diag%switch_pbl_diag) then
    call pbl_diag(phys_arrays, qrow, throw, urow, vrow, tfrow,          &
                  pressg,                                               &
                  shj, shtj, sgj, sgbj, shtxkj, shxkj,                  &
                  ilev, il1, il2, ilg, im,                              &
                  save3hr, savehf, ishf, lstag,                         &
                  cdmrot, z0_momentum_rot, z0_heat_rot,                 &
                  qgrot, qfsrot, hfsrot)
  end if
  !=============================================================================
  !
  !     * accumulate temperature tendency.
  !
  if (phys_diag%tprhs) then
     do l = 1, ilev
        do il = il1, il2
           phys_arrays%ttprow(il,l) = phys_arrays%ttprow(il,l) + ttg(il,l)*saverad
        end do
     end do ! loop 992
  end if
!
!     * accumulate specific humidity tendency.
!
  if (phys_diag%qprhs) then
     do l = 1, ilev
        do il = il1, il2
           phys_arrays%qtprow(il,l) = phys_arrays%qtprow(il,l) + qtg(il,l)*saverad
        end do
     end do ! loop 993
  end if
!
!     * accumulate u-wind tendency.
!
  if (phys_diag%uprhs) then
     do l = 1, ilev
        do il = il1, il2
           phys_arrays%utprow(il,l) = phys_arrays%utprow(il,l) + utg(il,l)*saverad
        end do
     end do ! loop 994
  end if
!
!     * accumulate v-wind tendency.
!
  if (phys_diag%vprhs) then
     do l = 1, ilev
        do il = il1, il2
           phys_arrays%vtprow(il,l) = phys_arrays%vtprow(il,l) + vtg(il,l)*saverad
        end do
     end do ! loop 995
  end if
!
!     * accumulate tracer tendency.
!
  if (phys_diag%xprhs) then
     do n = 1, ntrac
        do l = 1, ilev
           do il = il1, il2
              phys_arrays%xtprow(il,l,n) = phys_arrays%xtprow(il,l,n) + xtg(il,l,n)*saverad
           end do
        end do
     end do
  end if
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
end subroutine physici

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
