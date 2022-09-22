#include "cppdef_config.h"
#define with_COUPLED_
#define with_MPI_
!! --- NEW: #define with_COUPLED_
!! --- NEW: #define with_MPI_

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

program gcm18
  !
  !   * Mar-Apr 2021 - B.Winter - Move call to init_phys_parm so it happens
  !                               just before call to trinfo10.F.
  !                             - Add chem tracer option to common block ITRIND.
  !
  !   * Mar 04/2020 - M.Lazare.   Initialization changes:
  !   *                           - Add back in ALSPAK,ALLWPAK as internal fields only (not COMPAK12).
  !     *                           - Add back in Section 1-A which was removed, except called as
  !     *                             common deck "GCM18_init.cdk", which in turns calls usual common deck
  !     *                             "init12.cdk".
  !     * mar 22/2019 - j. cole     - add site history file (controlled by cf_site).
  !     * dec 04/2018 - m.lazare.   - add xmin to end of two calls to rstarth.
  !     * nov 29/2018 - s.kharin.   - save model files for each month in separate files.
  !                                   rename outtm to outctm.
  !     * nov 28/2018 - m.lazare.   - always include sum of component co2 fluxes into xsfxpak, now even
  !     *                             for specified_co2.
  !     * nov 20/2018 - m.lazare.   - initialize eco2pak and eco2pal to zero in section 0 for all cases.
  !     * nov 03/2018 - m.lazare.   - add ls3hr,hname, out3hr and nu3hr for 3-hour saving output.
  !     * oct 31/2018 - s.kharin.   - add back snopat8=snopat(:,iosic) before coupler_in.
  !     * oct 22/2018 - m.lazare.   - settings of variables before call to coupler_in in
  !     *                             32-bit removed, since overwritten anyway. tested to
  !     *                             be bit-for-bit.
  !     * oct 01/2018 - s.kharin.   - add quadrature of xsfx and xtvi.
  !     *                             compute and apply co2 tracer correction.
  !     * sep 25/2018 - m.lazare.   - gtpat(iowat) read in directly in coupler_in
  !     *                             instead of gtpal.
  !     * sep 20/2018 - s.kharin.   - update relaxation/nudging support. read relaxation
  !                                   parameters from namelist relax_parm in phys_parm.
  !     * sep 13/2018 - m.lazare.     - remove "LOGICAL OK" from "relax" code since already
  !     *                               define else where.
  !     *                             - revert back to using gtpal for sst passed from coupler
  !     *                               and setting gtrot(iowat) to gtrol inside sfcproc2, to
  !     *                               get bit-for-bit.
  !     * aug 23/2018 - vivek arora - remove reading of pfhc and pexf from ctems an
  !     *                             file.
  !     * aug 21/2018 - m.lazare.   - pass in xref and xpow in calls to rstarth.
  !     * aug 18/2018 - m.lazare.     new deck to run model for kount>0 only. section 1-a
  !     *                             removed.
  !     * aug 14/2018 - m.lazare.     replace use of gtpal but gtpat(1,iowat) in call to
  !     *                             coupler_in and coupler_out.
  !     * aug 14/2018 - m.lazare.     remove maskpak in call to getgg14.
  !     * aug 14/2018 - m.lazare.     remove {gtm,sicp,sicm,sicnp,sicm}.
  !     * aug 11/2018 - m.lazare.     remove maskpak in call to coupler_atm_init (2 places)
  !     *                             in conjunction with change in coupler.
  !     * aug 01/2018 - m.lazare.     remove {obeg,obwg,res,gc}.
  !     *                             remove "coupler_ghg" references.
  !     * jul 30/2018 - m.lazare.     remove non-transient cpp if blocks.
  !     * jul 29/2018 - m.lazare.     remove " #if ndef transient_ozone_concentrations"
  !     *                             sections.
  !     * jul 27/2018 - m.lazare.     remove {com,csp,csn} parmsub variables.
  !     * jun 06/2018 - s.kharin.   - add 32-bit support
  !     * mar 09/2018 - m.lazare.   - aggregate individual bwg components to get bwgpal
  !     *                             after scaling bwgopal.
  !     * mar 04/2018 - m.lazare.   - zero out rofpal after saving, since not passed
  !     *                             in and done in coupler_out.
  !     * feb 27/2018 - m.lazare.   - {nups,nsups} -> {bwgk,qfso} and scaling
  !     *                             of bwgo to conserve water with lakes included.
  !     * feb 27/2018 - m.lazare.   - qfsl and begl changed from pak/row to
  !     *                             pal/rol.
  !     *                           - added {begk,bwgk,bwgl,qfso}.
  !     * feb 06/2018 - m.lazare/   new changes to support revised gwd from john:
  !     *               j.scinocca. - new save flags and base {lsb,lhb} for calculations.
  !     * aug 09/2017 - m.lazare.   changes for lakes:
  !     *                           - flak -> flku.
  !     *                           - add local rflndpak to pass to
  !     *                             coupler init for non-ocean fraction.
  !     * aug 07/2017 - m.lazare.   - initial git version.
  !     * apr 18/2015 - m.lazare.   final version for gcm18:
  !     *                           - bracket call to "truncflt" by "relax"
  !     *                             cpp directive.
  !     *                           - remove two "SC" references from
  !     *                             calls to restart (known as lsi and lhi
  !     *                             inside the routine, since they are
  !     *                             not used. consequently, remove the
  !     *                             allocate/deallocate associated
  !     *                             with them as well.
  !     *                           - calls new psizes_18,zeroacc4,datcldop3,
  !     *                             and saveacc6.
  !     *                           - saves {hflipal,hseapal,rainspal,snowspal,
  !     *                             begipal,begopal,obegpal,bwgopal,obwgpal}
  !     *                             to history file and zeroes out.
  !     *                             later, these will also be added to the
  !     *                             call to the coupler.
  !     *                           - {obegpal,obwgpal} replaces {begpal,bwgpal}
  !     *                             in current coupler usage.
  !     *                           - consistency check to ensure dfcanpat
  !     *                             is zero over glacier.
  !     *                           - the snow field read from the coupler
  !     *                             is now snopako (over non-land) instead
  !     *                             of previous snopak which is now a
  !     *                             diagnostic. the same is true of the
  !     *                             write to the coupler.
  !     *                           - gcpak is defined at kount=0 for
  !     *                             definition of fields dependant on
  !     *                             surface type. also at the end to
  !     *                             pass to the coupler.
  !     *                           - the soil colour index array socipak
  !     *                             is added to the call to the new getgg14.
  !     *                           - adds llidartmp to lvcosp common block.
  !     * feb 04/2014 - m.lazare.   interim version for gcm18:
  !     *                          - calls new init12,compak12,rstarth,saveinp5,
  !     *                             getgg14,hydlabt2,core18p,trinfo10,hydcon5
  !     *                             and new routine radlab.
  !     *                           - ntld passed to getgg14 instead of im.
  !     *                             also used to dimension lct,lgt,lctem
  !     *                             instead of im.
  !     *                           - define new lctem (from new hydlabt2
  !     *                             routine and pass to restart.
  !     *                           - the fractional area of land within
  !     *                             a grid square (flndpat) is used to
  !     *                             normalize land-only class output
  !     *                             fields to be saved at kount=kstart
  !     *                             (before call to saveinp4).
  !     *                           - from the new routine radlab, new
  !     *                             ibuf(4) labels are created for the
  !     *                             radiation restart fields which
  !     *                             are passed in and used in the new
  !     *                             rstarth version instead of lc
  !     *                             (this includes tiled ones as well).
  !     * jul 15/2013 - m.lazare/   prevsious version gcm17:
  !     *               e.chan/     - revised calls to new subroutines and
  !     *               j.cole/       common decks and modules.
  !     *               m.namazi/   - implementation of
  !     *               j.li/         "specified_anncycle_co2_lowlev"
  !     *               k.vonsalzen.  cpp option.
  !     *                           - pass kstart to core physics and into class
  !     *                             driver.
  !     *                           - implement pam capability via cpp
  !     *                             switch (extensive changes).
  !     *                           - uses class_v3.6 (sfcproc) instead
  !     *                             of class_v2.7 (class16). there are
  !     *                             many changes associated with this,
  !     *                             especially w.r.t. ctem and the tile
  !     *                             mosaic (pak/row -> pat/rot,etc.).
  !     *                             other changes involve defining tiled
  !     *                             label arrays for i/o (lct and lgt) in
  !     *                             new hydlabt and using them in a new
  !     *                             getgg13 and revised restart (pat arrays).
  !     *                           - calls new init_snow_rt_lut in
  !     *                             section 0 in support of new
  !     *                             "isnoalb" cpp option.
  !     * may 11/2012 - l.solheim/  previous version gcm16.
  !     *               m.lazare/   - calls new subroutines, modules and
  !     *               k.vonsalzen/  comdecks.
  !     *               j.cole/     - add input of new dust emission sources
  !     *               v.arora/      for yiran/knut new dust scheme.
  !     *               j.scinocca/ - add relaxation optional code under
  !     *               y.peng/       control of cpp directive "relax" (from
  !     *               j.li.         john).
  !     *                           - revised mamrad_init routine to support
  !     *                             integration of mam with correlated-k.
  !     *                           - abort if the first timestep of a run
  !     *                             isn't a full radiation calculation.
  !     *                             This is necessary since we don't save
  !     *                             the intermediate instantaneous
  !     *                             radiative fluxes or heating rates
  !     *                             in the restart.
  !     *                           - now creates the random number seed
  !     *                             in the gcm driver (iseed).
  !     *                           - added functionality for initializing
  !     *                             cosp with allocate/deallocate of
  !     *                             necessary internal arrays.
  !     *                           - no background aerosols (remove call
  !     *                             to aeros4).
  !     *                           - calls new routine getmdayt prior
  !     *                             to common deck getemip to calculate
  !     *                             mdayt and 3 other variables used
  !     *                             in the i/o routines inside getemip.
  !     * may 06/2010 - l.solheim/  previous version gcm15i.
  !     *               m.lazare/   - calls new subroutines, modules and
  !     *               k.vonsalzen/  comdecks.
  !     *               j.cole/     - implements new cosp simulator.
  !     *               v.arora.    - aborts if ksteps is not an exact
  !     *                             multiple of israd, so that
  !     *                             accumulated fields are not required
  !     *                             to be carried through restarts. this
  !     *                             allows us to move them out of the
  !     *                             restarts and be zeroed out in a
  !     *                             new common deck (zeroacc), called in
  !     *                             section 0 at the beginning of a job,
  !     *                             and thus are not required to be
  !     *                             defined in init9h.
  !     *                           - add timers for coupler sections.
  !     *                           - write ghg ppm values to history
  !     *                             file. note that co2 is written only
  !     *                             if **not** running with carbon cycle.
  !     *                             add co2 to tracer index itrind **if**
  !     *                             running with carbon cycle. read combined
  !     *                             ocean/land/anthropogenic surface flux
  !     *                             of carbon (xsfx) from coupler **if**
  !     *                             running with carbon cycle.
  !     *                           - add code for defining files and
  !     *                             namelists and reading transient
  !     *                             scenarios for ghg, ozone and aerosols.
  !     *                           - add extra arrays for general conservation
  !     *                             (tphsxj/tphsxl) for physics tendencies.
  !     *                           - implement ctem, including additional
  !     *                             fields read from/written to the coupler.
  !     *                           - now generally pass ofsg,pmsl,swa to
  !     *                             coupler (not swmx anymore).
  !     *                           - move code to read volcanic optical depth
  !     *                             and tropospheric height to section 0, so
  !     *                             that not needed at koutn=0 (section 1-a)
  !     *                             or in restart (more flexible in terms of
  !     *                         what restart files a run can be started from).
  !     *                        - update directives turned into cpp directives.
  !     *                           - calls new xit3 at end with mpi update
  !     *                             directive changed into cpp directive.
  !
  !     * feb 26/2009 - l.solheim/  previous version gcm15h.
  !     *               m.lazare/   - calls new subroutines, modules and
  !     *               k.vonsalzen.  comdecks.
  !     *                           - support for 3-d ghg added, stored
  !     *                             in internal work arrays ending
  !     *                             in "ROX".
  !     *                           - time-varying ghg concentation
  !     *                             option added, under control of
  !     *                             "%IF DEF, TIMED_GHG". the
  !     *                             information is passed out of a
  !     *                             new module, "GHGTS_DEFS" and
  !     *                             time interpolation is done via
  !     *                             the subroutine "TSINT" in the
  !     *                             gcm driver.
  !     *                           - solar variability information
  !     *                             (in "SOLV") passed to radiation
  !     *                             coming out of "SOLVAR2" module,
  !     *                             and time interpolation is done
  !     *                             via the subroutine "TSINT" in
  !     *                             the gcm driver.
  !     *                           - explosive volcanoes option,
  !     *                             including integer :: switch "IEXPLVOL"
  !     *                             and new fields "VTAU" and "TROP"
  !     *                             which are passed to radiation.
  !     *                           - transient and natural emissions
  !     *                             are separated in their own
  !     *                             new emission production and
  !     *                             interpolation routines. the
  !     *                             transient emissions are controlled by
  !     *                             the update directive "%DF HISTEMI".
  !     *                             **note**: the variable "IREFYR"
  !     *                             controls the reference timeslice
  !     *                             year if set (ie >0). via updates.
  !     *                             otherwise, the installed irefyr=0
  !     *                             will do a transient run !
  !     *                           - documentation for emissions now in
  !     *                             new called common deck,
  !     *                             "EMISSIONS_DATA_DOC".
  !     * apr 22/2008 - l.solheim/  previous version gcm15g:
  !     *               m.lazare/   - cosmetic changes to add code for
  !     *               j.cole/       radiative forcing. this includes
  !     *               k.vonsalzen.  (all under control of %df radforce)
  !     *                             "USING" the new module "RAD_FORCE",
  !     *                             defining and using the integer
  !     *                             array defining radiative forcing
  !     *                             levels for multi-level fields
  !     *                             lr(levrf) where levrf=ilev+2,
  !     *                             interpolating scenarios, and
  !     *                             interfacing with the physics, etc.
  !     *                             it also include calling new
  !     *                             subroutine radflab and new versions
  !     *                             of existing routines (mamrad_init2
  !     *                             and radcons2).
  !     *                           - revised calls to new decks and
  !     *                             common decks.
  !     *                           - new mcica/isccp simulator version.
  !     *                           - implementation of 3-d ozone
  !     *                             obtained at mday rather than
  !     *                             zonal ozone obtained at mday.
  !     *                           - new i/o routines for new aerocom
  !     *                             emissions.
  !     *                           - s/l code removed.
  !     *                           - sub-latitute code removed.
  !     *                           - revised call to new scadr15.
  !     *                           - call to new com15g.
  !     *                           - eso2,evol,hvol removed (since
  !     *                             these are now replaced by
  !     *                             new emissions in aerocom). this
  !     *                             requires new versions of i/o
  !     *                             and interpolation routines:
  !     *                             getgg11,getchem2,intchem2.
  !     * jan 11/2007 - c.mclandres/previous version gcm15f.
  !     *               j.cole/       issccp simulator code added from
  !     *               m.lazare.     jason. this includes calling new
  !     *                             msizes2 module.
  !     *                           - laplacian horizontal diffusion
  !     *                             code corrected. this includes
  !     *                             calling a new routine "HDIFUS6"
  !     *                             and tuning dises/disx (now a lot
  !     *                             smaller).
  !     * nov 26/2006 - m.lazare.   - calls new compak9f with two extra
  !     *                             fields ("DMC" and "SMC"), under
  !     *                             control of "IF DEF,XTRALS".
  !     *                           - calls new ckdlw3.
  !     * sep 12/2006 - m.lazare.   many revisions:
  !     *                           - call to new gwlooku2.
  !     *                           - calls to new spec_fwd_xfer2
  !     *                             and spec_bwd_xfer2.
  !     *                           - revised calls to new legf2,
  !     *                             legbd2,legbp2,legbs2 to support
  !     *                             32-bit mpi.
  !     *                           - definition of qctoff no longer
  !     *                             defined here but rather in
  !     *                             revised trinfo4 and passed out
  !     *                             to this routine.
  !     *                           - timer calculations now done by
  !     *                             single called routine, "TIMER",
  !     *                             which supports a 32-bit driver
  !     *                             properly (variables now explicit
  !     *                             real*8).
  !     *                           - correction to calculation of
  !     *                             mpi_int_sz to work properly in
  !     *                             both real*4 :: and real*8 :: modes.
  !     * aug 22/2006 - m.lazare.   new model version:
  !     *                           - calls saveacc3f instead of saveacc3d.
  !     *                           - calls init9f instead of init9e,
  !     *                             which uses variables instead of
  !     *                             constants as arguments to
  !     *                             intrinsics such as "MAX" and "MIN".
  !     *                           - calls com15f instead of com13c,
  !     *                             and calls new versions of all
  !     *                             core routines.
  !     *                           - calls new version of sdet3 (sdet4)
  !     *                             which no longer passes out
  !     *                             {cossd,sinsd} (passed through
  !     *                             common block instead) and these
  !     *                             are removed from the call to
  !     *                             core15pf and core15pf_2.
  !     *                           - call to new version of spwcon
  !     *                             (spwcon10) to do proper scoping
  !     *                             of variables: real*8 :: for physics
  !     *                             constants and native real :: for
  !     *                             everything else. the output variables
  !     *                             fvort and pii are native real :: and
  !     *                             used else where in dynamical core.
  !     *                             new versions of the trig routines:
  !     *                             {triglx2,trigml4,trigml4a}, replacing
  !     *                             {triglx,trigml3,trigml3a}, and now
  !     *                             used, with pii passed in and common
  !     *                             block "PARAMS" no longer needed and
  !     *                             thus removed.
  !     *                           - cleanup of mam radiation: everything
  !     *                             hidden in new subroutine "MAMRAD_INIT"
  !     *                             and all referenced common blocks
  !     *                             (radcons,radsize,mesh,therdat,thersh,
  !     *                              regmesh) removed.
  !     *                           - physics workspace (wrk and va) and
  !     *                             associated pointers removed. so,
  !     *                             no call to point15 and calls to
  !     *                             new decks and comdecks to support
  !     *                             change (references to iva and
  !     *                             iwrkph also removed).
  !     * may 18/2006 - m.lazare.   previous version gcm15e:
  !     *                           - 4-byte constants for mpi (0,1,3)
  !     *                             defined with unique names and in
  !     *                             one location, then passed in calls
  !     *                             to mpi broadcast (2 calls).
  !     *                             previously, only "ONE" was defined
  !     *                             and used (0_4 and 3_4 were passed
  !     *                             instead).
  !     *                           - calls revamped physicfe.
  !     *                           - calls to new decks and common decks
  !     *                             to support cvdu->cvmc.
  !     *                           - timers added under control of "%df
  !     *                             timers").
  !     *                           - calls new "POINT15" subroutine
  !     *                             consistent with changes to work fields
  !     *                             of various physics routines.
  !     *                           - added call to new subroutine "TOPLW"
  !     *                             in section 0 to define "LWTOP" globally.
  !
  !     ********************************************************************
  !     * canadian spectral global atmospheric g.c.m.                      *
  !     * using a piecewise constant finite element vertical discretization*
  !     * with generalized staggering of variables,                        *
  !     * hybrid vertical coordinate with variable pressure level          *
  !     * at which the upper boundary condition applied,                   *
  !     * and moisture/tracer variables as q, qhyb, sl3d or slqb.          *
  !     ********************************************************************
  !     *
  !     * files...
  !     *
  !     * start  = input initial spectral fields (or restart file).
  !     * phys   = input initial physics fields.
  !     * outgcm = output forecast fields.
  !     * outctm = ctem output forecast fields.
  !     * out3hr = 3hr output forecast fields.
  !     * outsit = site output forecast fields.
  !     * rstart = output restart file.
  !     * ia     = atmosphere to ocean interactive file.
  !     * outend = output multi-level tendency fields (physics/dynamics).
  !     * outinv = output file for invariant fields.
  !     *
  !     * control parameters...
  !     *
  !     * sg, sh = mid layer positions of momentum and thermodynamic variables.
  !     * lay    = definition of layer interfaces position from the mid layers
  !     * coord  = vertical coordinate is sigma or eta.
  !     * ptoit  = (plid) pressure (pa) where upper boundary condition applied.
  !     * moist  = moisture variable may be q, qhyb, sl3d, slqb.
  !     * itrvar = tracer   variable may be q, qhyb, sl3d, slqb.
  !     *
  !     * the main arrays have variable dimensions and the code must be
  !     * preprocessed before compiling **(use parmsub to preprocess)**.
  !     * a program is available to compute the appropriate sizes used in
  !     * the preprocessor **(use gcmparm)**.
  !
  !     * the model can save heating rates and/or physics tendencies
  !     * through specification of appropriate update directives. the
  !     * saving frequency is controlled by the parmsub parameter israd.
  !     *
  !     * only two time levels of spectral fields are available in core.
  !     * precip, sfc fluxes, radiation fluxes and physics tendencies are
  !     * accumulated between save intervals (normalized by save interval).
  !     * physics forcings terms on momentum, temperature and moisture are
  !     * included with forward time step by doing i/o on the grid slices
  !     * of these tendencies.
  !     *
  !     * since the transforms are vectorized across variables boundaries
  !     * care should be exerted when moving or adding members in
  !     * /sp/ and /gr/.
  !     *
  !     * if iocean /=0 , sea surface temperature are produced by an
  !     *                   external ocean model, then
  !     * if icemod /=0 , an internal interactive sea ice scheme is used.
  !     *
  !     * ilg  = first dimension of real (grid) arrays.
  !     * ilh  = first dimension of complex (fourier) arrays,
  !     *        ilh = ilg/2, exactly.
  !     * lonp = number of distinct longitudes.
  !     * lon1 = number of longitudes saved in history file, lon1=lonp+1.
  !=====================================================================
  !     * documentation comdecks.
  !
  !     * emissions data.
  !
#include "emissions_data_doc.h"
  !=====================================================================
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  use psizes_19
  use comopen
  use times_mod, only : delt, ifdiff, kstart, ktotal, ndays,  &
                        nsecs, iday, lday, mday, mdayt, incd
  use phys_consts, only : grav, rgas, rgocp, rayon, pi, fvort, daylnt, tfrez, &
                          hs, hv, gtfsw
  use compak
  use intervals
#if defined mam
  use mamrad_sizes
#endif
#if (defined(pla) && defined(pam))
      use compar
      use sdparm
#endif
#if defined use_cosp
      use cosp_defs
#endif
#if defined with_solvar
      use solvar
#endif
#if defined radforce
      use rad_force2, only : init_radforce_scenario, set_radforce_trop_idx
#endif
  use xcw_data, only : calc_xcw_data
#if defined with_MPI_ || defined with_COUPLED_
      use mpi
#endif
  !--- cpl_agcm contains agcm procedures used when coupled with cancpl
  use cpl_agcm, only :  init_common_coupler_parameters, &
                        define_group, cpl_master, atm_master, &
                        send_data_rec, recv_data_rec, &
                        coupler_atm_coords, coupler_atm_init, &
                        coupler_in, coupler_out
  !
  use phys_parm_defs, only : pp_rdm_num_pert, &
                             print_phys_checksums, &
                             ap_radforce_trop_idx, &
                             switch_gas_chem, &
                             switch_scheme_nogwd, &
                             switch_use_tke
  use agcm_types_mod, only : agcm_config_type

  ! The following modules contain gas-phase chemistry procedures and parameters
  ! required when switch_gas_chem=TRUE.
  use chem_params_mod, only : jpnjt1, jpnjt2, jpnalb, jpntpl, jpntsza, &
                              jpntoz, nlvarc, nsfcem, &
                              jpidx1, jpidx2, qralb, qo3srat, qo3c, qpref, &
                              qzenang, rjvtab1, rjvtab2

  use em_scenarios_defs, only : ivtau, interp_ghgts
#if defined relax
      use agcm_relax, only : relax_init, relax_input, relax_step, relax_dyn_read, &
                             relax_ocn_read, relax_ocn_clm_read, relax_tnd_write, &
                             relax_lnd_read, relax_lnd_clm_read
#endif
#ifdef cf_sites
      use cf_sites_defs
#endif
  use agcm_checksum, only : init_agcm_checksum
  use agcm_checksum, only : checksum_dynamic_state
  use physics_checksums, only : physici_signature_type
  use core18p_mod, only : core18p

  use io_labels, only : set_labels, lsr, lsrtotal, ls, lh, lg, lswt, lctem, mindex
  use tracers_info_mod, only: modl_tracers, ico2, itraflx, itrinit, co2_xsfxcorr, &
                              offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
  use tracers_defs_mod, only: sref, spow, smin, qmin, moist, itrvar, &
                              ! tracer correction parameters
                              reset_tracer_at_kount, &
                              reset_tracer_corr, reset_xsfx_corr
  use tileinfo_mod, only : iosic, iowat, iulak

  use radcons_mod, only : co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                          f113_ppm, f114_ppm, rmco2, set_mmr
  use sdet_mod, only : sdet4
  implicit none

  type(agcm_config_type) :: gcm_config
  real :: acg
  real :: ach
  real :: ag
  real :: ah
  real :: alfmod
  real :: asq
  real :: avgps
  real :: bcg
  real :: bch
  real :: bg
  real :: bh
  real :: bwgk
  real :: bwgkt
  real :: co2_lowlev_anncycle
  real :: co2_mmr_lowlev
  real :: d2b
  real :: day
  real :: db
  real :: delta_lon
  real :: deltc
  real :: disc
  real :: dises
  real :: disp
  real :: dist
  real :: disx
  real :: djpak
  real :: dofiltr
  real :: dt
  real :: dzg
  real :: facg
  real :: fc
  real :: fp
  real :: fps
  real :: fs
  real :: ft
  real :: fx
  real :: gmt

  integer :: i
  integer :: ibuf
  integer :: ibuf2
  integer :: icemod
  integer :: icoord
  integer :: icount
  integer :: id
  integer :: idat
  integer :: idd
  integer :: idummy
  integer :: ie
  integer :: ifax
  integer :: ifaxd
  integer :: ihh
  integer :: ii
  integer :: ij
  integer :: ijend
  integer :: ijpak
  integer :: ijpakz
  integer :: ijst
  integer :: il1
  integer :: il1z
  integer :: il2
  integer :: il2z
  integer :: ilevx
  integer :: imdh
  integer :: imdho
  integer :: imm
  integer :: inm
  integer :: inode
  integer :: inp
  integer :: intsize
  integer :: inx
  integer :: invar
  integer :: iocean
  integer :: ioff
  integer :: ioffz
  integer :: ios
  integer :: iother
  integer :: ipio
  integer :: ir
  integer :: isavdts
  integer :: isavna
  integer :: isptr
  integer :: isulf
  integer :: itrac
  integer :: itrspec
  integer :: iu
  integer :: ix
  integer :: ixd
  integer :: ixp
  integer :: iyear
  integer :: iymdh
  integer :: j
  integer :: jbuf
  integer :: jdat
  integer :: jlatpr
  integer :: joff
  integer :: joffz
  integer :: k
  integer :: kfinal
  integer :: khem
  integer :: kk
  integer :: kount
  integer :: kount_inst_extragwd
  integer :: ksalb
  integer :: kstartc
  integer :: ksteps
  integer :: ktr
  integer :: l
  integer :: lay
  integer :: len_ie
  integer :: len_ir
  integer :: len_maxd
  integer :: len_maxp
  integer :: lev
  integer :: levspec
  integer :: levsx
  integer :: lon1
  integer :: lonslx
  integer :: lr
  integer :: lrec8
  integer :: lrlmt
  integer :: ltbs
  integer :: m
  integer :: machine
  integer :: maxc
  integer :: maxlot
  integer :: maxx
  integer :: mdaytx
  integer :: mdaytx1
  integer :: mm
  integer :: mn
  integer :: mnk
  integer :: mon
  integer :: monx
  integer :: monx1
  integer :: myrssti
  integer :: n
  integer :: n_iseed
  integer :: na
  integer :: nadv
  integer :: nam
  integer :: nc4to8
  integer :: newunit
  integer :: nl
  integer :: nl2
  integer :: nlath
  integer :: nlathd
  integer :: nlatx
  integer :: nlev
  integer :: nlevi
  integer :: nlevo1
  integer :: nlevo2
  integer :: nlevo3
  integer :: nlevop
  integer :: nlevsbuf
  integer :: nlngth
  integer :: nnadv
  integer :: nr
  integer :: ntot
  integer :: ntrspec
  integer :: ip
  integer :: it
  integer :: nbox
  integer :: ibox
  integer :: isr
  integer :: ize
#ifndef use_cosp
  integer :: iscosp
#endif
  real :: ocn_master
  real :: pinv
  real :: psref
  real :: ptmin
  real :: ptoit
  real :: qfso
  real :: qfsot
  real :: qscl0
  real :: qsclm
  real :: qsrc0
  real :: qsrcm
  real :: qsrcrat
  real :: qsrcratl
  real :: qsrcrm1
  real :: r2d
  real :: ratio
  real :: real_rest
  real :: real_zero
  real :: rhoice
  real :: rhow
  real :: rlim
  real :: scrit
  real :: sec2
  real :: secm0
  real :: secm1
  real :: secm2
  real :: secm3
  real :: secm4
  real :: sg
  real :: sgb
  real :: sh
  real :: shb
  real :: tficq
  real :: tficqm
  real :: tracna
  real :: tref
  real :: trigs
  real :: trigsd
  real :: twodti
  real :: txlco2
  real :: wlxaccum
  real :: wp0
  real :: wpm
  real :: wpp
  real :: xsfx
  real :: xsrcratl
  real :: xtvi
  real :: xxref
  integer :: inteflt
  integer :: me32o64
  integer :: chksum_file_unit !<

  ! * string arrays for defining outgcm,outend,outinv,outtm unit names.
  !
  character(len=128) :: oname !<
  character(len=128) :: tname !<
  character(len=128) :: iname !<
  character(len=128) :: cname !<
  character(len=128) :: hname !<
  character(len=128) :: sname !<
  !
#ifdef with_COUPLED_
#include "coupling_h.h"
!
integer*8 , dimension(8) :: msg !<
integer*4 :: msg_mpi !<
!
logical :: last_loop !<
      data last_loop /.false./
#endif

  external ccopy
!
integer :: iymd ! timestamp to use in output file (yyyymmdd)

#if defined agcm_river_routing
!
!     * dimensions for river routing.
!
real, dimension(lonsl+1,nlat) :: rof !<
real, dimension(lonsl+1,nlat) :: rofo !<
real, dimension(lonsl+1,nlat) :: flnd !<
real, dimension(lonsl+1,nlat) :: flku !<
real, dimension(lonsl,nlat)   :: slope !<
real, dimension(lonsl,nlat)   :: width !<
real, dimension(lonsl,nlat)   :: length !<
real, dimension(lonsl,nlat)   :: direction !<
real, dimension(lonsl,nlat)   :: gw_delay !<
real, dimension(lonsl,nlat)   :: gc !<
real, dimension(lonsl,nlat)   :: lat1x !<
real, dimension(lonsl,nlat)   :: lat2x !<
real, dimension(lonsl,nlat)   :: lat3x !<
real, dimension(lonsl,nlat)   :: lat4x !<
real, dimension(lonsl,nlat)   :: lat5x !<
real, dimension(lonsl,nlat)   :: lat6x !<
real, dimension(lonsl,nlat)   :: lat7x !<
real, dimension(lonsl,nlat)   :: lon1x !<
real, dimension(lonsl,nlat)   :: lon2x !<
real, dimension(lonsl,nlat)   :: lon3x !<
real, dimension(lonsl,nlat)   :: lon4x !<
real, dimension(lonsl,nlat)   :: lon5x !<
real, dimension(lonsl,nlat)   :: lon6x !<
real, dimension(lonsl,nlat)   :: lon7x !<
#endif
#if defined timers
!
!     * control arrays/variables for timers.
!
real*8 :: timer !<
      external timer
character(10) :: big_ben(3) !<
integer, dimension(8) :: date_time !<
!
real*8 :: wc_saveinp !<
real*8 :: wc_saveacc !<
real*8 :: wc_savener !<
real*8 :: wc_bndforc !<
real*8 :: wc_linspec !<
real*8 :: wc_postlin !<
real*8 :: wc_postdyn !<
real*8 :: wc_postphs !<
real*8 :: wc_legfd !<
real*8 :: wc_specfxd !<
real*8 :: wc_cored !<
real*8 :: wc_specbxd !<
real*8 :: wc_legbd !<
real*8 :: wc_legfp !<
real*8 :: wc_specfxp !<
real*8 :: wc_corep !<
real*8 :: wc_specbxp !<
real*8 :: wc_legbp !<
real*8 :: wc_rrstart !<
real*8 :: wc_wrstart !<
real*8 :: wc_rcoup !<
real*8 :: wc_wcoup !<
real*8 :: wc_agcm !<
real*8 :: w1_saveinp !<
real*8 :: w1_saveacc !<
real*8 :: w1_savener !<
real*8 :: w1_bndforc !<
real*8 :: w1_linspec !<
real*8 :: w1_postlin !<
real*8 :: w1_postdyn !<
real*8 :: w1_postphs !<
real*8 :: w1_legfd !<
real*8 :: w1_specfxd !<
real*8 :: w1_cored !<
real*8 :: w1_specbxd !<
real*8 :: w1_legbd !<
real*8 :: w1_legfp !<
real*8 :: w1_specfxp !<
real*8 :: w1_corep !<
real*8 :: w1_specbxp !<
real*8 :: w1_legbp !<
real*8 :: w1_rrstart !<
real*8 :: w1_wrstart !<
real*8 :: w1_rcoup !<
real*8 :: w1_wcoup !<
real*8 :: w1_agcm !<
real*8 :: w2_saveinp !<
real*8 :: w2_saveacc !<
real*8 :: w2_savener !<
real*8 :: w2_bndforc !<
real*8 :: w2_linspec !<
real*8 :: w2_postlin !<
real*8 :: w2_postdyn !<
real*8 :: w2_postphs !<
real*8 :: w2_legfd !<
real*8 :: w2_specfxd !<
real*8 :: w2_cored !<
real*8 :: w2_specbxd !<
real*8 :: w2_legbd !<
real*8 :: w2_legfp !<
real*8 :: w2_specfxp !<
real*8 :: w2_corep !<
real*8 :: w2_specbxp !<
real*8 :: w2_legbp !<
real*8 :: w2_rrstart !<
real*8 :: w2_wrstart !<
real*8 :: w2_rcoup !<
real*8 :: w2_wcoup !<
real*8 :: w2_agcm !<
#endif
  !
  !     * get fields.
  !
#include "com15i.h"
  !
  !     * Arrays for tracer conservation (itrvar/="   Q").
  !
  real, dimension(ntrac) :: xsrcrat !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xsrcrm1 !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xpp !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xp0 !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xpm !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: tficxm !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xsrc0 !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xsrcm !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xscl0 !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xsclm !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: tmin   !< Lower bounds for each tracer in atmospheric model \f$[Kg/Kg]\f$
  real, dimension(ntrac) :: xref !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xpow !< Variable description\f$[units]\f$
  real, dimension(ntrac) :: xmin !< Variable description\f$[units]\f$
  !
  !     * temporary fields for transform for tt,est,pt,ct,pst,press,tract
  !     * arrays to be used as temporary space by the transforms
  !     * (to hold transformed tendencies per task prior to summation).
  !
  complex, allocatable, dimension(:,:) :: sptp !<
  !
  ! Fourier arrays for Legendre transform FROM spectral space (physics/dynamics)
  !
  real, target  :: four1d(2, 5*ilev+levs+ntraca*ilev+3, nlatd, ilhd) !<
  real, target  :: four1p(2, 5*ilev+levs+ntraca*ilev+3, nlat,   ilh) !<
  !
  ! Fourier arrays for Legendre transform TO spectral space (physics/dynamics).
  !
  real, target  :: fourd1(2, 3*ilev+levs+ntraca*ilev+2, nlatd, ilhd) !<
  real, target  :: fourd2(2, 3*ilev+levs+ntraca*ilev,  nlatd, ilhd) !<
  real, target  :: fourd3(2, 2*ilev+levs+ntraca*ilev,  nlatd, ilhd) !<
  real, target  :: fourp1(2, 3*ilev+levs+ntraca*ilev,  nlat,   ilh) !<

#ifdef with_MPI_
!
!     * pointers.
!
real, pointer :: four1dj(:,:,:,:) !<
real, pointer :: four1dm(:,:,:,:) !<
real, pointer :: four1pj(:,:,:,:) !<
real, pointer :: four1pm(:,:,:,:) !<
real, pointer :: fourd1j(:,:,:,:) !<
real, pointer :: fourd1m(:,:,:,:) !<
real, pointer :: fourd2j(:,:,:,:) !<
real, pointer :: fourd2m(:,:,:,:) !<
real, pointer :: fourd3j(:,:,:,:) !<
real, pointer :: fourd3m(:,:,:,:) !<
real, pointer :: fourp1j(:,:,:,:) !<
real, pointer :: fourp1m(:,:,:,:) !<
real, pointer , dimension(:) :: sbuf !<
#endif
  !
  !     * dynamic memory pointers for scratch array "SC".
  !
  real, allocatable, dimension(:) :: sc !<

  complex    :: pm    (rl) !<
  complex    :: cm    (rl) !<
  complex    :: tm    (rl) !<
  complex    :: esm   (rs) !<
  complex    :: tracm (rl,ntraca) !<
  complex    :: psm   (la) !<
  complex    :: phi   (rl) !<
  equivalence (pm    ,pt),(cm    ,ct)
  equivalence (tm    ,tt),(esm   ,est)
  equivalence (psm   ,pst)
  equivalence (t     ,phi)
  equivalence (tracm ,tract)

  complex    :: pmb   (rl) !<
  complex    :: cmb   (rl) !<
  complex    :: tmb   (rl) !<
  complex    :: esmb  (rs) !<
  complex    :: tracmb(rl,ntraca) !<
  complex    :: psmb  (la) !<
  complex    :: hoskf(la) !<
  complex    :: unitf(la) !<
#if defined (dynrhs)
!
!     * work arrays to store prognostic fields prior to dynamics.
!
complex    :: px    (rl) !<
complex    :: cx    (rl) !<
complex    :: tx    (rl) !<
complex    :: esx   (rs) !<
!
!     * arrays to store dynamics tendencies.
!
complex    :: ptd   (rl) !<
complex    :: ctd   (rl) !<
complex    :: ttd   (rl) !<
complex    :: estd  (rs) !<
#endif
#if defined (relax)
  complex :: truncf_p(la) !<
  complex :: truncf_c(la) !<
  complex :: truncf_t(la) !<
  complex :: truncf_es(la) !<
  complex :: truncf_ps(la) !<
  !
  !     * reanalysis data.
  !
  complex    :: anl_p(la,ilev,2) !<
  complex    :: anl_c(la,ilev,2) !<
  complex    :: anl_t(la,ilev,2) !<
  complex    :: anl_es(la,levs,2) !<
  complex    :: anl_ps(la,2) !<
  !     * climatological :: spectral tendencies (empirical corrections)
  complex    :: anc_p(la,ilev,2) !<
  complex    :: anc_c(la,ilev,2) !<
  complex    :: anc_t(la,ilev,2) !<
  complex    :: anc_es(la,levs,2) !<
  complex    :: anc_ps(la,2) !<
  !
  !     * vertical structure data.
  !
  real :: fgprof_p(ilev) !<
  real :: fgprof_c(ilev) !<
  real :: fhprof_t(ilev) !<
  real :: fhprof_e(levs) !<
  ! sst/sea-ice
  !     ocean ref data 24hr end points
  real :: ref_sst(ip0j,2) !<
  real :: ref_sicn(ip0j,2) !<
  real :: ref_sic(ip0j,2) !<
  !     interpolated to the time step values
  real :: obs_sst(ip0j) !<
  real :: obs_sicn(ip0j) !<
  real :: obs_sic(ip0j) !<
  !     tendencies due to delta sst:
  !     tbeg - model=water, obs=water
  !     tbei - model=water, obs=ice,
  !     tbes - model=ice,   obs=water,
  !     tbef - model=ice,   obs=ice. tbef is effectively zero since temp under ice is the same
  real :: tnd_tbeg(ip0j) !<
  real :: tnd_tbei(ip0j) !<
  real :: tnd_tbes(ip0j) !<
  !     climatological :: tendencies due to delta sst
  real :: tnc_tbeg(ip0j) !<
  real :: tnc_tbei(ip0j) !<
  real :: tnc_tbes(ip0j) !<

  !     tendencies due to delta sic:
  !     sbeg - model=ice,   obs=ice.
  !     sbei - model=water, obs=ice,
  !     sbes - model=ice,   obs=water,
  !     sbef - model=water, obs=water. sbef is effectively zero since no ice
  real :: tnd_sbeg(ip0j) !<
  real :: tnd_sbei(ip0j) !<
  real :: tnd_sbes(ip0j) !<
  !     climatological :: tendencies due to delta sic
  real :: tnc_sbeg(ip0j) !<
  real :: tnc_sbei(ip0j) !<
  real :: tnc_sbes(ip0j) !<

  ! soil
  !     land ref data 24hr end points
  real :: ref_tg1(ip0j,2) !<
  real :: ref_wg1(ip0j,2) !<
  !     tendency first soil level
  real :: tnd_tg1(ip0j) !<
  real :: tnd_wg1(ip0j) !<
  !     climatological :: tendency due to delta tg1 and delta wg1
  real :: rec_tg1(ip0j,2) !<
  real :: rec_wg1(ip0j,2) !<
#endif
  !
  !     * implicit arrays and utility arrays.
  !
  real, dimension(la) :: rns2la !<
  real, dimension(ilev,ilev) :: am !<
  real, dimension(ilev,ilev) :: bm !<
  real, dimension(ilev,ilev) :: cmm !<
  real, dimension(lmtotal,ilev,ilev) :: osii !<
  real, dimension(lmtotal) :: del2 !<
  real, dimension(la,ilev,ilev) :: osiila !<
  real, dimension(la) :: del2la !<

  real, dimension(ilev,7) :: totener !<
  real, dimension(ilev,7,ntask_p) :: totenerj !<

  real, dimension(ilev,ntrac) :: tracol !<
  real, dimension(ilev,ntrac,ntask_p) :: tracolj !<

  real, dimension(ilev) :: tficql !<
  real, dimension(ilev,ntask_p) :: tficqj !<
  real, dimension(ilev) :: qmom !<
  real, dimension(ilev,ntask_p) :: qmomj !<
  real, dimension(ilev) :: scal !<
  real, dimension(ilev,ntask_p) :: scalj !<

  real, dimension(ntrac) :: ttot !<
  real, dimension(ntrac) :: tscm !<
  real, dimension(ntrac) :: tficx !<
  real, dimension(ilev,ntrac) :: tficxl !<
  real, dimension(ilev,ntrac) :: tphsxl !<
  real, dimension(ilev,ntrac,ntask_p) :: tficxj !<
  real, dimension(ilev,ntrac,ntask_p) :: tphsxj !<
  real, dimension(ilev,ntrac) :: tmom !<
  real, dimension(ilev,ntrac,ntask_p) :: tmomj !<
  real, dimension(ilev,ntrac) :: tscal !<
  real, dimension(ilev,ntrac,ntask_p) :: tscalj !<
  !
  ! Additional variables related to gas-phase chemistry.
  integer :: itjtab, jj, ll
  integer, parameter :: dp = kind(1.0d0)
  integer (kind=dp) :: jp1, jp2, jp3, jp4, jp5   !< reference J-table dimensions

  ! End additional gas-phase chemistry variables
  !
  ! * 8 byte variables to hold time in years info used by interpolation
  real*8 :: steps_per_year !<
  real*8 :: steps_this_year !<
  real*8 :: curr_time !<
  !
  !
  common /icom/ ibuf(8), idat(ip0f)
  !
  !     * "WRKS" used to be in the "VHOLD2" common block with size
  !     * determined by gcmparm. it is not used anymore in the i/o
  !     * routines and was mainly required for non-interactive
  !     * clouds many years ago. rather than change all the calls to
  !     * pkgr,upgr,upgg and pkzeros2, we now simply give it a size of
  !     * one and take it out of a common block which impedes effective
  !     * parallelization.

  real, dimension(1) :: wrks !<
  real, dimension(ngll) :: gll !<
  integer :: kfirst(lm+1) !<
  integer :: klast(lm+1) !<
  integer :: nfirst(lm+1) !<

#include "ctem_time.h"

  !     * rsmxsz common block holds the maximum size of all restart input
  !     * records in the gcm, corresponding to ((lonsl+1)*ilat+8).

  common /rsmxsz/ lrec8

  !     * i/o array for saves to ocean interactive file (at end of job).
  !     * note that the size of "JDAT" must be twice that of "OCDATA"
  !     * in order to work properly on 32-bit machines running in 64-bit
  !     * real :: mode.

  common /jcom  / jbuf(8),jdat(8)
  real, dimension(4) :: ocdata !<
  !
  !     * common block for moisture conservation (moist=="   Q").
  !
  common /consql/qsrcratl(ilev)
  !
  !     * common block for tracer conservation (itrvar=="   Q").
  !
  common /constrl/xsrcratl(ilev,ntrac)
  !
  !     * physics zonal average ozone cross-section arrays and workspace.
  !
  real, allocatable , dimension(:) :: ozzx !<
  real, allocatable , dimension(:) :: ozzxl !<
  !
  !     * common deck to hold size to "SLICE" through transforms.
  !
  common /itrans/ maxlot
  !
  !     * common blocks to hold information pertinent to mpi.
  !     * in particular, this is shared with the i/o routines (for input).
  !     * these variables are defined in section 0.
  !
  integer*4 :: mynode !<
  common /mpinfo/ mynode
  integer*8 :: ilatx !<
  common /mpilat/ ilatx
  !
  !     * common block to hold the number of nodes and communicator.
  !
  integer*4 :: nnode !<
  integer*4 :: agcm_commwrld !<
  integer*4 :: my_cmplx_type !<
  integer*4 :: my_real_type !<
  integer*4 :: my_int_type !<
  common /mpicomm/ nnode, agcm_commwrld, my_cmplx_type,my_real_type, &
                  my_int_type
  !
  !     * integer :: work arrays for internal mpi transfer routines.
  !
  integer*4 , dimension(nnodex) :: sz !<
  integer*4 , dimension(nnodex) :: soffset !<
  integer*4 , dimension(nnodex) :: roffset !<
  !
  !     * on the ibm, the mpi_integer :: is 32 bits.  mpi_int_sz is the number of
  !     * mpi_integers that comprise an integer :: so normally mpi_int_sz
  !     * is 2.  that is there are 232 bit integers in a 64-bit integer.
  !
  integer*4 :: mpi_int_sz !<
  common /mpisize/ mpi_int_sz
  !
  !     * size in bytes for real :: and integer (must be int*4 for ibm mpi).
  !
  integer*4 :: nbyte_real !<
  integer*4 :: nbyte_int !<
  integer*4 :: num !<
  integer*4 :: xfertype !<
  integer*4 :: zero_4 !<
  integer*4 :: one_4 !<
  integer*4 :: three_4 !<
  integer*4 , dimension(0:12) :: counts !<
  integer*4 , dimension(0:12) :: addr !<
  integer*4 , dimension(0:12) :: mpityp !<

  type xfer_t
    sequence
    real, dimension(ilev,ntask_p) :: tficqj !<
    real, dimension(ilev,7,ntask_p) :: totenerj !<
    real, dimension(ilev,ntrac,ntask_p) :: tracolj !<
    real, dimension(ilev,ntrac,ntask_p) :: tficxj !<
    real, dimension(ilev,ntrac,ntask_p) :: tphsxj !<
    real, dimension(ilev,ntask_p) :: qmomj !<
    real, dimension(ilev,ntask_p) :: scalj !<
    real, dimension(ilev,ntrac,ntask_p) :: tmomj !<
    real, dimension(ilev,ntrac,ntask_p) :: tscalj !<
    real, dimension(ntask_p) :: bwgk !<
    real, dimension(ntask_p) :: qfso !<
    real, dimension(ntrac,ntask_p) :: xsfx !<
    real, dimension(ntrac,ntask_p) :: xtvi !<
  end type xfer_t
  real*8 , dimension(ntrac) :: xsfxt !<
  real*8 , dimension(ntrac) :: xsfxtc !<
  real*8 , dimension(ntrac) :: xtvit !<
  real*8 , dimension(ntrac) :: xtvit0 !<
  real*8 , dimension(ntrac) :: xsfxcorr !<
  common /xsfxcorr/ xsfxt,xsfxtc,xtvit0,xtvit,xsfxcorr

  type (xfer_t), pointer :: xfer, xf_ptr
  type (xfer_t), pointer :: totxfer(:)
  !
  !     * lvect controls vectorization of transforms across variables.
  !     * envelop indicates whether envelope orography field is to be used
  !     *         (should always be true, since old gravity wave drag
  !     *          scheme has been removed !).
  !     * dophys determines whether physics routine is called or not.
  !     * idiv controls use of t=0 divergence.
  !     * fp,...,fs are time filter coefficients.
  !     * ltf2 is logical :: switch for centred timestep (ltf2=.true.).
  !
  logical :: lvect !<
  logical :: envelop !<
  logical :: dophys !<
  logical :: dodyn !<
  logical :: lsemon !<
  logical :: lsinst_extragwd !<
  logical :: idiv !<
  logical :: ltf2 !<
  logical :: ok !<
  !
  !     * all mpi integers must be integer*4.
  !
      !--- temporary space for agcm grid info
real(kind=8) :: lon_coord(lonsl) !<
real(kind=8) :: lat_coord(nlat) !<
real(kind=8) , dimension(nlat) :: gauss_wgt !<
real(kind=8) , dimension(lonsl,nlat) :: cell_area !<
real(kind=8), parameter :: earth_radius = 6.37122e6 !<
#ifdef biogeochem
logical, parameter :: with_biogeochem = .true. !<
#else
logical, parameter :: with_biogeochem = .false. !<
#endif
#ifdef agcm_river_routing
logical, parameter :: with_agcm_river_routing = .true. !<
#else
logical, parameter :: with_agcm_river_routing = .false. !<
#endif
  logical :: cf_sites_flag !<
  !
  !     * time filter coefficients.
  !
  data fp     /   0.05/
  data fc     /   0.05/
  data ft     /   0.05/
  data fps    /   0.05/
  data fs     /   0.05/
  data fx     /   0.05/

  data scrit  / 0.100 /
  data idiv   /.true./
  data lvect  /.true./
  data envelop/.true./
!
! For CTEM:
!
integer, dimension(12) :: start_days_of_months !<
      data start_days_of_months /1,32,60,91,121,152,182,213,244,274, &
 305,335/

  data dophys /.true./
  data alfmod/1.0/
  data ptmin  /  1.e-10/
  data tref   /  300.00/
#ifdef mam
  data tref   /  1500.00/
#endif
  data psref  /  80000./
  !
  data rlim   /  0.025/
  data rhow   /  1.0e3/
  data rhoice /0.917e3/
  !

!     * for random number generation:
!     * we first prime an array randumb that is nlon*nlat large
!     * and then put it into the "ISEED" pak array. this is then
!     * used by the row array to seed the rng in the physics where needed.
!
real, dimension(lonsl+1,nlat) :: randumb !<
integer, dimension(ip0j) :: iseed !<
integer :: iseedpak
real*8 :: rmax_int !<
real*8 :: r_one !<
real*8 :: random_loc !<
!
!     * arrays for communication with coupler_in/out
!
real*8, dimension(ip0j) :: gtpat8 !<
real*8, dimension(ip0j) :: sicpak8 !<
real*8, dimension(ip0j) :: sicnpak8 !<
real*8, dimension(ip0j) :: snopat8 !<
real*8, dimension(ip0j) :: fcoopak8 !<
real*8, dimension(ip0j) :: rflndpak8 !<

#if defined cf_sites
! defined as in putggb3 for up to t213 grid
! holds gathered station locations
real, target  , dimension(205120) :: flondpak !<
real, target  , dimension(205120) :: flonupak !<
real, target  , dimension(205120) :: flatdpak !<
real, target  , dimension(205120) :: flatupak !<
#endif
type(physici_signature_type) :: physici_entry_checkpoint
type(physici_signature_type) :: physici_exit_checkpoint
!
! Variables for radiative flux and heating rate profiles and radiative forcing
  integer :: nrf

! Array of tracer control to indicate whether each tracer is advected or not
  integer :: itradv(ntrac)

  integer :: tracers_info_ou   !< tracer info output file unit number
  !======================================================================
  !
  ! * machine constants for packing routines.
  !     * "MACHINE" has a value of 1 for 64-bit machines (integer :: size)
  !     * and a value of 2 for 32-bit machines (integer :: size).
  !     * "INTSIZE" is the ratio of the floating-point word size to
  !     * integer :: size (i.e. is unity unless running real*8 :: on a 32-bit
  !     * machine).
  !
  common /machtyp/ machine, intsize
  !
  ! * define "IPARIO" common block and initialize its variable "IPIO" based
  ! * on update directive "PARALLEL_IO".
  !
  common /ipario/ ipio
  !
#if defined with_MPI_ || defined with_COUPLED_
      call mpi_init(ierr)
#endif
  !
  !     * define machine constants (passed to i/o routines via common
  !     * block machtyp.
  !
  machine = me32o64(idummy)
  intsize = inteflt(idummy)

  call cpu_time(secm0)
  !
  ! * Perform consistency checks on "PARMSUB" parameters and calculate
  ! * ipid work space dimensions.
  !
  call inparms_16(ipid)
  !
  ! * 4-byte value of basic integers for mpi_allgather calls.
  !
  zero_4  = 0
  one_4   = 1
  three_4 = 3
  !
  ! * Determine what node we are on.
  !
  mynode = 0
  nnode  = 1
#ifdef with_MPI_
#ifndef with_COUPLED_
      agcm_commwrld = mpi_comm_world
#endif
#endif
#ifdef with_COUPLED_
    !
    ! * Who am I and how many processes?
    !
          call mpi_comm_rank (mpi_comm_world, me, ierr)
          call mpi_comm_size (mpi_comm_world, mpiproc, ierr)
    !
    ! initialize common coupler parameters
    ! - CSS: it would make more sense to call this in 'coupler_atm_init' but
    !        the horizontal grid sizes are needed to use "define_group"
    call init_common_coupler_parameters()

    call define_group('atm', agcm_commwrld, group_member=member)
    coupler=cpl_master
    atmos=atm_master
    ocean=ocn_master
#endif
#if defined with_MPI_ || defined with_COUPLED_
      call mpi_comm_rank(agcm_commwrld, mynode, ierr)
      call mpi_comm_size(agcm_commwrld, nnode,  ierr)
!
!     * must set the real :: and complex :: types used.
!
      my_cmplx_type = mpi_double_complex
      my_real_type  = mpi_double_precision

      if (machine /= intsize) then
        my_cmplx_type = mpi_complex
        my_real_type  = mpi_real
      end if
      my_int_type     = mpi_integer
      call mpi_type_extent(my_real_type, nbyte_real, ierr)
      call mpi_type_extent(mpi_integer,  nbyte_int,  ierr)
      mpi_int_sz = (3 - machine)
      if (intsize/=1) call xit('GCM', -1)

!     * mpi type info for tficqj

      num = 0
      counts(num) = ilev * ntask_p
      addr(num)   = 0
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for totenerj

      counts(num) = ilev * 7 * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for tracolj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for tficxj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for tphsxj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for qmomj

      counts(num) = ilev * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for scalj

      counts(num) = ilev * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for tmomj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for tscalj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for bwgk

      counts(num) = ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for qfso

      counts(num) = ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for xsfx

      counts(num) = ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1

!     * mpi type info for xtvi

      counts(num) = ntrac * ntask_p
      addr(num)   = addr(num-1) + counts(num-1)*nbyte_real
      mpityp(num) = my_real_type
      num = num+1
!
      call mpi_type_struct(num, counts, addr, mpityp, xfertype, ierr)
      call mpi_type_commit(xfertype, ierr)

      call init_agcm_checksum(agcm_commwrld, atmos, mynode)
#endif
  !
  !     * the following will always allocate at least 1 entry in totxfer
  !     * so the right thing will happen when mpi/no-mpi.
  !
  allocate(totxfer(nnode))
  xfer => totxfer(1)
  if (nnode > 1) allocate(xfer)
  !
#if defined parallel_io
      ipio = 1
#else
      ipio = 0
#endif
  !
  !     * define switches based on input directives.
  !     * MYRSSTI DEFINES RUNNING WITH MULTI-YEAR SST'S AND SEA-ICE.
  !     * isavdts defines using "YYYYMMDDHH" date-time stamp.
  !
#if defined myrssti
  myrssti=1
#else
  myrssti=0
#endif
#if defined isavdts
  isavdts = 1
#else
  isavdts = 0
#endif
#ifdef cf_sites
      cf_sites_flag=.true.
#else
      cf_sites_flag=.false.
#endif

  !
  !---------------------------------------------------------------------
  ! * Section 0. Read model controls and initialize constants.
  !              Set buffer units and grid slice dimension sizes.
  !
  ! * Initialize Physics configuration options
  call gcm_config%phys_config%initialize()
  !
  !     * Allocate the Physics PAK/PAL arrays
  !
  call allocate_pak_arrays()

  !  Read input namelists (via the comopen module).
  call read_input_namelists(mynode, machine, cf_sites_flag)

  !  Set buffer units and open input files for reading (via the comopen module).
  call open_input_files(myrssti)
  !
  ! * Set parameter that controls the size in which the transforms are "sliced".
  !
  if (nlatj<=2 .or. nlatjd<=2) then
    maxlot=32
  else
    maxlot=256
  end if

  if (nnodex /= nnode)  call xit('GCM',-2)
  !
  ! * Ensure transform row size is at least as big as that for general
  ! * computations.
  !
  if (ilg>ilg_tp)  call xit('GCM',-3)
  !
  !
  ! * Ensure transform row size is at least as big as that for general
  ! * computations.
  !
  if (ilgd>ilg_td) call xit('GCM',-4)
  !
  ! * set value for use in "MPILAT" common block, equivilent to ilat.
  ! * this is necessary because ilat is defined in a parameter statement.
  ilatx=ilat
  !
  ! * set itrac to one, since always running with tracers.
  itrac = 1
  !
  call ingcm12 (sg,sh,sec2,kfinal,avgps,levoz,ilev,levs, &
                ntrac,xsrcrat,xsrcrm1, &
                xpp,xp0,xpm,tficxm,xsrc0,xsrcm,xscl0,xsclm)
  !
  call bascalx (sgb, shb, sg, sh, ilev, lay)

  ! Set label values to use in reading/writing I/O files
  call set_labels(sg, sh, sgb, shb, ptoit)
!
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
! * Read in additional data record for "specified_anncycle_co2_lowlev" option.
! * This will not be found only if running from a restart file generated before
! * the option was added. In that case, rewind the file so that the spectral
! * data can be successfully found in the restart subroutine.
!
  call getfld2(nusp,gll,nc4to8("DATA"),-1,-1,4,ibuf,ngll,ok)
    if (.not. ok) then
      if (mynode==0)  print *, '0NO OFFSET IN RESTART FILE !'
      offset_co2_mmr_lowlev  = 0.
      offset_co2_mmr_lowlevp = 0.
      rewind nusp
    else
      offset_co2_mmr_lowlev  = gll(1)
      offset_co2_mmr_lowlevp = gll(2)
      if (mynode==0)  print *, '0OFFSET IN RESTART FILE = ', &
         offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
    end if
#endif
#endif
  !     * abort if read-in values of lonsl and nlat (in common block "SIZES")
  !     * are not the same as those defined through gcmparm.
  !
  if (lonsl/=lonslx) then
    print *, '0LONSL,LONSLX = ',lonsl,lonslx
    call xit('GCM',-6)
  end if
  !
  if (nlat/=nlatx) then
    print *, '0NLAT,NLATX = ',nlat,nlatx
    call xit('GCM',-7)
  end if

#if defined relax
!
!     Initialize relaxation settings
!
     call relax_init(mynode, sg, sh, fgprof_c, fgprof_p, fhprof_t, fhprof_e, &
                     truncf_c, truncf_es, truncf_p, truncf_ps, truncf_t, tnd_tg1, tnd_wg1)
!
#endif
  !
  !     * Definition of Tracers
  !
  ! Create the 'TRACERS_INFO' output file
  if (mynode == 0) then
    tracers_info_ou=newunit(0)
    write(6,*) 'GCM18 TRACERS_INFO_OU:', tracers_info_ou
    open(tracers_info_ou, file='TRACERS_INFO', form='formatted', action='WRITE')
  else
    tracers_info_ou = -1
  end if
  !
  ! * Define tracers' dynamical reference and minimum values, and arrays
  !   to indicate whether tracer is advected or not ("ITRADV").
  call trinfo(tracers_info_ou, mynode, machine, itradv, &
              xref, xpow, xmin, tmin)
  if (mynode == 0) close(tracers_info_ou)
  !
  ! * Determine if running spectral with advected tracers or not.
  ! * If yes, then ensure consistency between gcmparm values ntraca, ntracn.
  !
  isptr=0
  if (itrvar/=nc4to8("SL3D") .and. itrvar/=nc4to8("SLQB"))isptr=1
  if (isptr==1 .and. ntrac/=ntraca+ntracn) call xit ('GCM',-8)
  if (isptr==0 .and. ntraca/=0)            call xit ('GCM',-9)
  !
  ! * Consistency checks for lakes.
  !
  ! 1) There are no lake tiles but one of lake cpp definitions is turned on !
  !
#if defined (cslm)
  if (ntlk==0) then
        call xit('GCM',-35)
  end if
#endif
  !
  ! 2) There are lake tiles but the lake cpp definition
  !    is not activated !
  !
#if (! defined cslm)
  if (ntlk/=0) then
        call xit('GCM',-36)
  end if
#endif

#if (defined(rad_flux_profs) || defined(radforce))

  call init_radforce_scenario(mynode)

#endif

  !
  ! * Calculate index arrays for advected / nonadvected species in
  ! * spectral space only, and the respective total numbers.
  ! * Abort if total number of advected / non-advected species does not
  ! * match that from gcmparm (for spectral tracers only).
  !
  nnadv=0
  do n=1,ntrac
    if (itradv(n)==0) then
      nnadv=nnadv+1
      indxna(nnadv)=n
    end if
  end do
  if (nnadv/=ntracn) then
    print *, 'MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
    print *, ' NNADV, NTRACN = ',nnadv, ntracn
    call xit('GCM',-10)
  end if
  !
  nadv=0
  do n = 1, ntrac
    if (itradv(n) /= 0) then
      nadv = nadv + 1
      indxa(nadv) = n
    end if
  end do
  if (nadv /= ntraca) then
    print *, 'MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
    print *, ' NADV, NTRACA = ',nadv,ntraca
    call xit('GCM',-11)
  end if
#if defined carbon
  if (modl_tracers(ico2)%srf /= 2) then
    write(6,*)'GCM: modl_tracers(ico2)%srf/=2 with carbon turned on.'
    call xit("GCM",-99)
  end if
#endif
  !
  if (lonsl<=96) then
    disp = 30.e-6
    disc = 30.e-6
    dist = 30.e-6
    dises= 5.e-9
    disx = 5.e-9
  else
    disp = 45.e-6
    disc = 45.e-6
    dist = 45.e-6
    dises= 4.e-9
    disx = 4.e-9
  end if

  lrec8  = (lonsl+1)*ilat+8
  ksteps = ktotal-kstart
  !
  ! * interpolate GHG values to current day.
  !
  steps_per_year=31536000.0/delt
  if (nint(steps_per_year) /= steps_per_year) then
    write(6,*)'GCM: *** ERROR *** There is not an integer ', &
             'number of time steps in 1 year'
    write(6,*)'                        DELT = ',delt
    write(6,*)'              STEPS_PER_YEAR = ',steps_per_year
    call xit('GCM:STEPS',-1)
  end if
  !
  ! * Define whether running with RCM or not.
  lrcm = .false.
  !
  ! * Abort if shortwave calculations are not done at every full longwave
  ! * calculation (need ozone which is controlled by "ICSW", in longwave).
  ! * Also abort if shortwave calculations (and hence cloud calculations)
  ! * are not done at every save step for diagnostic fields (for calculation
  ! * of total cloud cover diagnostic, etc.).
  !
  if (mod(iclw, icsw)/=0)  call xit ('GCM', -12)
  if (mod(israd,icsw)/=0)  call xit ('GCM', -13)

  if (mod(isgg, icsw)/=0)  call xit ('GCM', -14)
  !--- remove this line in order to couple more frequently than 1 day
  !     IF (MOD(KSTEPS, ISRAD)/=0)              CALL XIT ('GCM', -44)
  !
  !     * abort if lm is not a multiple of "NNODEX", since otherwise this will
  !     * result in bad load-balancing for the legendre transform among
  !     * nodes (due to high-low wave number pairing).
  !     * note: use "NNODEX" instead of "NNODE" because "NNODE" is
  !     *       integer*4 :: and code may not compile for "MOD" intrinsic !
  !
  if (mod(lmtotal,2)     /=0) call xit ('GCM', -15)
  if (mod(lmtotal,nnodex)/=0) call xit ('GCM', -16)
  !
  lr=lmtotal   ! always triangular truncation !! !
  ktr=2        ! always triangular truncation !! !

  if (mynode==0) then
    write(6,6005) ntrac,ntraca
    write(6,6015) latotal,lr,lmtotal,ktr,lrlmt
  end if
  !
  call ftsetup (trigs, ifax, lonsl)
  call ftsetup (trigsd,ifaxd,lonsld)
  !
  khem     = 0
  kount    = kstart
  kstartc  = kstart
  nlath    = nlat/2
  lon1     = lonsl+1
  lev      = ilev+1
  ltbs     = ilev-levs
  ijpak    = lonsl*ilat+1
  ijpakz   = lonsz*ilat+1
  djpak    = lonsld*ilatd+1
  nlathd   = nlatd/2
  !
  ! * Define variables to be passed to subroutines working with spectral
  ! * moisture variable and/or tracers, to handle both spectral and
  ! * semi-lagrangian cases optimally by bypassing redundant calculatons.
  !
  if (moist==nc4to8("SL3D") .or. moist==nc4to8("SLQB")) then
    levspec=0
  else
    levspec=levs
  end if
  !
  if (ntrac==0 .or. (itrvar==nc4to8("SL3D") .or. itrvar==nc4to8("SLQB"))) then
    ntrspec=0
    itrspec=0
  else
    ntrspec=ntraca
    itrspec=1
  end if
  !
  !     *** ensure moisture and tracer variables are consistent ***
  !
  if (moist==nc4to8("SL3D") .or.  moist==nc4to8("SLQB") .or. &
      itrvar==nc4to8("SL3D") .or. itrvar==nc4to8("SLQB")) &
      call xit ('GCM',-19)
  !
  if (ifdiff==1) then
    dt   = delt/2.
    ltf2 = .false.
  else
    dt   = delt
    ltf2 = .true.
  end if

  if (mynode==0) then
    write(6,6020) fp,fc,ft,fps,fs,fx
    write(6,6021) disp,disc,dist,dises,disx,scrit
  end if
  !
  !    * sizes for transforms.
  !
  nlevi  = 5*ilev+levs+ntrspec*ilev+3
  nlevop = 3*ilev+levs+ntrspec*ilev
  nlevo1 = 3*ilev+levs+ntrspec*ilev+2
  nlevo2 = 3*ilev+levs+ntrspec*ilev
  nlevo3 = 2*ilev+levs+ntrspec*ilev
#ifdef with_MPI_
!
! * setup "FOUR" workspace.
! * for the "M" arrays, these are pointers to the true arrays.
! * for the "J" arrays, these are allocatable arrays.
!
      four1pm => four1p
      four1dm => four1d

      fourp1m => fourp1
      fourd1m => fourd1
      fourd2m => fourd2
      fourd3m => fourd3

      allocate(four1pj(2, nlevi,  ilat,  ilh))
      allocate(four1dj(2, nlevi,  ilatd, ilhd))

      allocate(fourp1j(2, nlevop, ilat,  ilh))
      allocate(fourd1j(2, nlevo1, ilatd, ilhd))
      allocate(fourd2j(2, nlevo2, ilatd, ilhd))
      allocate(fourd3j(2, nlevo3, ilatd, ilhd))
!
!     * workspace for transfer routines.
!     * note that nlevos does not factor into nlevsbuf calculation
!     * since nlevos=levs and thus smaller than others.
!     * ilatd is used for maximum size, compared to ilat.
!
      nlevsbuf=max(nlevi,nlevop,nlevo1,nlevo2,nlevo3)
      allocate(sbuf(2*nlevsbuf*ilatd*(lm/2)*nnodex))
#endif

  !     * calculate work space pointers for "SC" work array required
  !     * within gcm itself. the length of the dynamics row is
  !     * passed since the physics work space is not defined here
  !     * and ilg_td is ge. ilg_tp in gcmparm, so that space reserved
  !     * for the transforms will work for both in a double transform
  !     * methodology.

  call scadr15 (ir,ie,ixd,ixp,id, len_ir, len_ie, len_maxd, len_maxp, &
                nlatjd,ilgsld,ilg_td,ilev,levs,la,ntrspec, &
                nlatj,ilgsl,ilat,ilg_tp,ntrac,ipid)
  !
  !     * calculate "EPSILON" spectral information used to generate
  !     * legendre polynomials.
  !
  call epscal  (epsi,lsrtotal,lmtotal)
  !
  !     * calculate invariant spectral triangle array of conversion
  !     * factor representing laplacian (used later to convert from
  !     * vorticity/divergence to streamfunction/velocity potential).
  !
  call calcns3(rns2la,lsr,mindex,lm,la)
  !
  ! * Calculate trignometric arrays.
  ! * The "X" variables are working arrays.
  ! * The "A" variables are the re-ordered arrays applicable on the
  ! * complete set of latitudes (for the legendre transform).
  ! * The others apply locally on each node only.

  call gauss  (nlath,slx,wlx,clx,radlx,wocslx)
  ! * Need to be able to compute the upper and lower latitude boundaries
  ! * for the gaussian grid.  compute the accumulated weights for the northern
  ! * going from the pole to equator

  r2d           =  180.0/3.141592654
  wlxaccum      =  1.0
  radbx(1)      =  1.0
  radbx(nlat+1) = -1.0
  radbx(nlath)  =  0.0
  do i = 2, nlath
    iother        = nlat-i+2
    wlxaccum      = wlxaccum - wlx(i-1)
    radbx(i)      = wlxaccum
    radbx(iother) = -radbx(i)
  end do
  do i = 1, nlat
    radbxu(i) = asin(radbx(i))*r2d
    radbxd(i) = asin(radbx(i+1))*r2d
  end do ! i

  ! related to CanCPL
  lon_coord = 0.0_8
  lat_coord = 0.0_8
  gauss_wgt = 0.0_8
  cell_area = 0.0_8
  !--- initialize lat_coord and gauss_wgt with values from the call to gauss
  !--- these values are only defined for the lower half of these arrays
  lat_coord(1:nlat) = radlx(1:nlat)
  gauss_wgt(1:nlat) = wlx(1:nlat)

  call trigml4(nlath,ilat,sl,wl,cl,radl,wocsl,radbu,radbd, &
               slx,wlx,clx,radlx,wocslx,radbxu,radbxd,pi)
  call trigpak(ilslpak,jlpak,wjpak,radjpak,dlonpak,latupak,latdpak, &
               wl,radl,radbu,radbd,ilat,lonsl,ijpak)
  ! latitudes in degrees rather than radians
  dlatpak = radjpak*r2d

  call trigml4a(nlath,nlat,sla,wla,cla,radla,wocsla, &
                slx,wlx,clx,radlx,wocslx,pi)

  ! Compute the longitude boundaries for each gridbox
  delta_lon = 0.5*(dlonpak(2)-dlonpak(1)) ! since equi-spaced
  do ij = 1, ijpak
    londpak(ij) = dlonpak(ij)-delta_lon
    lonupak(ij) = dlonpak(ij)+delta_lon
    ! checks if wrapped around 0 degree point
    if (londpak(ij) < 0.0) then
      londpak(ij) = londpak(ij)+360.0
    end if
    if (lonupak(ij) > 360.0) then
      lonupak(ij) = lonupak(ij)-360.0
    end if
  end do ! ij
  !
  call gauss (nlathd,slda,wlda,clda,radlda,wocslda)
  call triglx2(nlathd,ilatd,sld,wld,cld,radld,wocsld, &
               slda,wlda,clda,radlda,wocslda,pi)

  ptoit = max(ptoit,ptmin)
  if (ptoit>ptmin) alfmod=1.

  call coordab (acg,bcg, ilev,sg ,icoord,ptoit)
  call coordab (ach,bch, ilev,sh ,icoord,ptoit)
  call coordab (ag ,bg , ilev,sgb,icoord,ptoit)
  call coordab (ah ,bh , ilev,shb,icoord,ptoit)
  call coorddb (db ,d2b, bg,bh, ilev)

#if defined radforce

      set_radforce_trop_idx(mynode, lh)
      !--- initialize the tropopause height index array kthpal
      !--- this should be set to the index of the model level that is
      !--- closest to the tropopause. setting kthpal(:)==0 will result
      !--- in instantaneous radiative forcing while any kthpal(:)/=0
      !--- implies adjusted radiative forcing.
      kthpal(:) = ap_radforce_trop_idx

#endif
  !
  ! * Set index values of trana for present and previous time levels.
  !
  inp=1
  inm=2
  !
  ! * Abort if this is not the correct number of bands for this model version.
  !
  if (nbs/=4 .or. nbl/=9) call xit('GCM',-21)
  !
  ! * Abort if nbs>ican (lc is used for level index for i/o on salb in model).
  !
  if (nbs>ican)  call xit('GCM',-22)
  !
  ! * Obtain Hoskins physics filter from file.
  !
  iu=newunit(0)
  open(iu,file='SPFILT',form='UNFORMATTED')
  call getspn (iu,hoskf,gll,latotal,lmtotal,la,lm,lsrtotal, &
               nc4to8("SPEC"), -1, nc4to8("FILT"),-1, ok)
  close(iu)
  do i=1,la
    unitf(i)=(1.,0.)
    ! ccc     write(6,*) "i,hoskf,unitf ",i,hoskf(i),unitf(i)
  end do
!
  call zeroacc4(ijpak, ivtau)
  !--------------------------------------------------------------------------
  ! * this block defines all the time-invariant constants for the physics.
  ! * (from here to end of section 0).
  ! * **** also note that the call to "SDET3" operates in the same manner,
  ! *      except that it varies with time !! !! ! ****
  !
  call physici_entry_checkpoint%initialize('physici entry',print_phys_checksums)
  call physici_exit_checkpoint%initialize( 'physici exit', print_phys_checksums)

  !     * define level which serves as interface between full l/w radiation
  !     * and more simplified code above ("LEV1").
  !
  call toplw(shb,ptoit,ilev)
  !
  !     * define radiation constants and data here. note that for time-
  !     * varying constants, one can use these as values at kount=0, then
  !     * modify in time at start of section 2, based on values of kount,delt.
  !
  call ckdsw4
  call ckdlw4
  call datcldop3
  call aeromx3data
!
!     * initialize aerosol properties and set up pla calculations.
!
#if defined (pla)
      call init_pla_pam(nucoa, nuact, nurad1, nupf, './', mynode)
#endif
  !
  if (switch_gas_chem) then

    ! * Read in the first photolysis rate look-up table.
    write(6,*) "gcm18: reading albedo-independent J-table from unit", nujtab1
    read(nujtab1) jp1, jp2, jp3, jp4
    itjtab = abs(jp1-jpnjt1) + abs(jp2-jpntpl) + abs(jp3-jpntsza) &
           + abs(jp4-jpntoz)
    write(6,*) "gcm18: incoming jtable dimensions:"
    write(6,*) jp1, jp2, jp3, jp4
    write(6,*) "gcm18: compare to jpnjt1, jpntpl, jpntsza, jpntoz:"
    write(6,*) jpnjt1, jpntpl, jpntsza, jpntoz
! To do: a XIT call would be better here
    if (itjtab /= 0) then
      stop "gcm18 gas-chem: A) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
    endif

    ! Read in the ancillary information from the table
    read(nujtab1) (jpidx1(ii),ii=1,jpnjt1)
    read(nujtab1) (qzenang(ii),ii=1,jpntsza)
    read(nujtab1) (qo3srat(ii),ii=1,jpntoz)
    read(nujtab1) (qo3c(ii),ii=1,jpntpl)
    read(nujtab1) (qpref(ii),ii=1,jpntpl)

    if (mynode == 0) then
      write(6,*) "gcm18 gas-chem: A) Read from look-up table 1:"
      write(6,*) "                   jpidx1 indices"
      write(6,'(19i8)') (jpidx1(ii),ii=1,jpnjt1)
      write(6,*) "                   SZA (qzenang)"
      write(6,'(33f8.2)') (qzenang(ii),ii=1,jpntsza)
      write(6,*) "                   Fractions of standard O3 column (qo3srat)"
      write(6,'(8f8.2)') (qo3srat(ii),ii=1,jpntoz)
      write(6,*) "      qo3c, index 1, jpntl", qo3c(1), qo3c(jpntpl)
      write(6,*) "     qpref, index 1, jpntl", qpref(1), qpref(jpntpl)
    endif

    ! Check that vertical levels run from the ground (k=1) to the top (k=jpntpl)
    if (qo3c(1) < qo3c(jpntpl) .or. qpref(1) < qpref(jpntpl)) then
      write(6,*) "gcm18 gas-chem: bad ordering of vertical levels in J-tables"
      write(6,*) "pressure:",  qpref(1),qpref(jpntpl)
      write(6,*) "ozone column", qo3c(1),qo3c(jpntpl)
      stop "gcm18: stopping"
    endif

    do ll = 1, jpntoz
      do kk = 1, jpntsza
        read(nujtab1) ( (rjvtab1(ii,jj,kk,ll),ii=1,jpnjt1), jj=1,jpntpl )
      enddo
    enddo
    if (mynode==0) write(6,*) "gcm18 gas-chem: rjvtab1", rjvtab1(1,2,3,4)

    ! Read in the rates dependent on surface albedo (second table)
    write(6,*) "gcm18: reading albedo-dependent J-table from unit", nujtab2
    read(nujtab2) jp1, jp2, jp3, jp4, jp5
    itjtab = abs(jp1-jpnjt2) + abs(jp2-jpntpl)        &
           + abs(jp3-jpntsza) + abs(jp4-jpntoz) + abs(jp5-jpnalb)
    write(6,*) "gcm18 gas-chem: incoming jtable dimensions:"
    write(6,*) jp1, jp2, jp3, jp4, jp5
    write(6,*) "gcm18: compare to jpntjv, jpntpl, jpntsza, jpntoz, jpnalb:"
    write(6,*) jpnjt2, jpntpl, jpntsza, jpntoz, jpnalb

    if (itjtab /= 0) then
      stop "gcm18 gas-chem: B) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
    endif

    ! Read in the ancillary information from the table
    read(nujtab2) (jpidx2(ii),ii=1,jpnjt2)
    read(nujtab2) (qzenang(ii),ii=1,jpntsza)
    read(nujtab2) (qo3srat(ii),ii=1,jpntoz)
    read(nujtab2) (qralb(ii),ii=1,jpnalb)
    read(nujtab2) (qo3c(ii),ii=1,jpntpl)
    read(nujtab2) (qpref(ii),ii=1,jpntpl)

    if (mynode == 0) then
      write(6,*) "gcm18 gas-chem: B) Read in from look-up table 2:"
      write(6,*) "                   jpidx2 indices"
      write(6,'(22i8)') (jpidx2(ii),ii=1,jpnjt2)
      write(6,*) "                   SZA (qzenang)"
      write(6,'(33f8.2)') (qzenang(ii),ii=1,jpntsza)
      write(6,*) "                   Fractions of standard O3 column (qo3srat)"
      write(6,'(8f8.2)') (qo3srat(ii),ii=1,jpntoz)
      write(6,*) "                   Albedo (qralb)"
      write(6,'(4f8.2)') (qralb(ii),ii=1,jpnalb)
      write(6,*) "      qo3c at k=1, jpntl", qo3c(1), qo3c(jpntpl)
      write(6,*) "     qpref at k=1, jpntl", qpref(1), qpref(jpntpl)
    endif

    ! Check that vertical levels run from the ground (k=1) to the top (k=jpntpl)
    if (qo3c(1) < qo3c(jpntpl) .or. qpref(1) < qpref(jpntpl)) then
      write(6,*) "gcm18 gas-chem: bad ordering of vertical levels in J-tables"
      write(6,*) "pressure:",  qpref(1),qpref(jpntpl)
      write(6,*) "ozone column", qo3c(1),qo3c(jpntpl)
      stop "gcm18: stopping"
    endif

    do mm = 1, jpnalb
      do ll = 1, jpntoz
        do kk = 1, jpntsza
          read(nujtab2) ( (rjvtab2(ii,jj,kk,ll,mm),ii=1,jpnjt2), jj=1,jpntpl )
        enddo
      enddo
    enddo
    if (mynode==0) write(6,*) "gcm18 gas-chem: rjvtab2", rjvtab2(1,2,3,4,5)
    !
  endif  ! end conditional on switch_gas_chem
  !
  !     * call subroutines that fills look-up table for new gwd.
  !
  call gwlooku3

#if defined cf_sites
! Gather the boundaries for each gcm gridbox and save it for later use
! to locate points within the gcm.

      call gather_real_field(londpak,lon1,ilat,flondpak)
      call gather_real_field(lonupak,lon1,ilat,flonupak)
      call gather_real_field(latdpak,lon1,ilat,flatdpak)
      call gather_real_field(latupak,lon1,ilat,flatupak)

      if (mynode == 0) then

! locate the stations on the gaussian grid here since will not
! change with time.  for orbit need to compute at each timestep

         invar = 0
         call find_stations(flondpak, flonupak, flatdpak, flatupak, & ! input
                            invar, lon1, ilat, &
                            num_sites, cf_site_lon, cf_site_lat, &
                            cf_site_ind)                      ! output
      end if
#endif
  !
#if (defined(use_mcica) || defined(use_cosp))
! jnsc add call to read xcw
      call calc_xcw_data()
#endif

  iscosp=0
#if defined use_cosp
  iscosp=icsw
  call init_cosp(ip0j,ilev,nxloc)
#endif
  if (mod(iscosp, icsw)/=0)  call xit ('GCM', -17)
  !
  ! * Consistency check for annual cycle CO2 in lowest level CPP directive.
  !
#if defined (specified_anncycle_co2_lowlev)
#if defined (specified_co2)
      write(6,*)'GCM: INCOMPATIBLE DUELING SPECIFIED CO2 !! '
      call xit('GCM',-75)
#endif
      write(6,*)'GCM: FREE-CO2 WITH SPECIFIED ANNUAL CYCLE LOWEST LEVEL'
#endif
!
! * Initialize surface albedo parameters
! * ksalb = 0...surface albedo is calculated in class_
! * ksalb = 1...surface albedo is calculated from a lookup table
! * ksalb = 2...surface albedo is calculated from a formula
!
  ksalb=0
#if defined salbtable
#if defined salbform1
      write(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      call xit('GCM',-28)
#endif
      ksalb=1
#endif
#if defined salbform1
#if defined salbtable
      write(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      call xit('GCM',-29)
#endif
      ksalb=2
#endif
  call init_surface_albedo2 (ksalb)
  call init_snow_rt_lut()
  !
  ! * Initialize CO2 emission fields so that they are defined in case
  ! * we are running with specified_co2. That ensures we can
  ! * save these emissions for all cases.
  !
  call read_chem_forcings(kount, .true., .false., ijpak, ijpakz, lon1, gll, mynode)
  !
  if (interp_ghgts) then
    call read_ghg_timeseries(nughg, mynode)
    call init_ghg_scenario2(mynode)
  else
    !-- Set GHG trace gas mass mixing ratios based on default ppmv values
    call set_mmr()
  end if
  !
  !     * error inconsistency checks.
  !
#ifndef transient_aerosol_emissions
  call xit('GCM',-34)
#endif
#ifndef transient_ozone_concentrations
  call xit('GCM',-35)
#endif

#if defined mam
  ! Character string "switch_scheme_nogwd" gives the choice of non-orographic
  ! gravity-wave drag scheme. It is set on PHYS_PARM and the default scheme
  ! is SCINOCCA. Other options are HINES and MEDKLA (for Medvedev-Klaassen).
  write(6,*) "gcm18: choice of non-oro GWD scheme is ",trim(switch_scheme_nogwd)

  call mamrad_init3 (sg, ptoit, co2_ppm)
#endif

#if defined with_solvar
      call read_solar_variability()
#endif

#if defined relax
      call relax_input(anl_c, anl_es, anl_p, anl_ps, anl_t, &
                       anc_c, anc_es, anc_p, anc_ps, anc_t, &
                       tnc_sbeg, tnc_sbei, tnc_sbes,        &
                       tnc_tbeg, tnc_tbei, tnc_tbes, rec_tg1, rec_wg1, &
                       ref_sic, ref_sicn, ref_sst, ref_tg1, ref_wg1,   &
                       mynode, gll)
#endif

#if defined agcm_river_routing
!
! * Get the targetting parameters used to move land moisture to oceans.
!
  call getrparm(nurt,slope,width,length,direction,gw_delay, &
                lat1x,lat2x,lat3x,lat4x,lat5x,lat6x,lat7x, &
                lon1x,lon2x,lon3x,lon4x,lon5x,lon6x,lon7x, &
                gc,lonsl,nlat)
#endif
!----------------------------------------------------------------------

  if (kstart <= 0) then
    ! Section 1-a. Input for initial start of the model, i.e. kount=0.
    !              Get grid physics from nugg and spectral fields from nusp.
    !
    ! * Get lday value.
    !
    call getlday(lday,iday)

    call getspex (nusp,phis,ps, t ,p,c,es,la,lm,ilev,levspec, &
                  ls,lh,idiv,latotal,lmtotal,lsrtotal,gll)
    !
    ! * Initialize t-1 spectral fields.
    !
    call ccopy (la*ilev,  p ,1,  pm  ,1)
    call ccopy (la*ilev,  c ,1,  cm  ,1)
    call ccopy (la*ilev,  t ,1,  tm  ,1)
    call ccopy (la*levs, es ,1, esm  ,1)
    call ccopy (la     , ps ,1, psm  ,1)
    call ccopy (la*ilev*ntrspec,trac,1,tracm,1)
    !
    ! * Initialize tracer fields about to be read.
    ! * Then read from start file if not using surface input.
    !
    call putzero(trac,la*2*ilev*ntraca)
    call putzero(tracna,ip0j*ilev*ntracn*2)
    if (itrinit /= 0) then
      if (ntraca > 0)  then
        call getrac4 (nusp,trac,la,lm,ilev,lh,itrac,ntrac,ntraca, &
                      indxa,latotal,lmtotal,lsrtotal,gll)
      end if
      !
      if (ntracn > 0) then
        call getracna3 (nusp,tracna,ilev,lh,itrac,ntrac,ntracn, &
                        indxna,ip0j,lon1,nlat,gll)
      end if
    end if
    !
    if (ntracn > 0) then
      !
      ! * Copy inp time  level into inm time level
      !
      do ii = 1, ip0j*ilev*ntracn
        tracna(ii,inm) = tracna(ii,inp)
      end do
    end if

    qsrcrat = 1.
    qsrcrm1 = 1.
    qsrcm   = 1.
    qsrc0   = 1.
    qscl0   = 1.
    qsclm   = 1.
    do l = 1,ilev
      qsrcratl(l) = 0.
    end do
    !
    do n = 1,ntrac
      xsrcrat(n) = 1.
      xsrcrm1(n) = 1.
      xsrc0  (n) = 1.
      xsrcm  (n) = 1.
      xscl0  (n) = 1.
      xsclm  (n) = 1.
      do l = 1,ilev
        xsrcratl(l,n) = 0.
      end do
    end do

    call gcm18_init(kount, ijpak, ijpakz, lon1, rhow, rlim, gll, mynode)

  else
    ! Section 1-b. Input for a restart of the model.
    !              Read data from file nusp

#if defined timers
    if (mynode == 0) then
      call date_and_time (big_ben(1),big_ben(2),big_ben(3), date_time)
      w1_rrstart = timer(date_time)
      w1_agcm    = w1_rrstart
    end if
    ! * Initialize accumulation timers to zero.
    ! * For i/o and energetics, only need wall-clock for node 0.
    wc_rcoup=0.
    wc_wcoup=0.
    wc_saveinp=0.
    wc_saveacc=0.
    wc_savener=0.
    wc_bndforc=0.
    wc_linspec=0.
    wc_postlin=0.
    wc_postdyn=0.
    wc_postphs=0.
    wc_legfd  =0.
    wc_specfxd=0.
    wc_cored  =0.
    wc_specbxd=0.
    wc_legbd  =0.
    wc_legfp  =0.
    wc_specfxp=0.
    wc_corep  =0.
    wc_specbxp=0.
    wc_legbp  =0.
#endif

    ! Read in the restart fields
    ! NB: we send in '-1' instead of KOUNT so rstarth doesn't compare KOUNT to
    !     the one in the restart (this is already done in ingcm)

    call rstarth (+1, nusp, lev,   ibuf,   idat,  ijpak,                       &
                  -1,  lrlmt,   khem,     sg,     sh,                          &
                delt,   iday,   lday,   mday,  mdayt,  ndays,  nsecs,  avgps,  &
                imdh,  iyear,                                                  &
                 lay, icoord,  ptoit,  moist, itrvar,                          &
               indxa, indxna,  tracna(1,inp), tracna(1,inm),                   &
               ivtau, with_agcm_river_routing,                                 &
                   p,      c,      t,     es,                                  &
                  pm,     cm,     tm,    esm,                                  &
                  ps,    psm,   phis,   trac,   tracm,                         &
                 gll,lsrtotal,                                                 &
             xsrcrat,xsrcrm1,    xpp,    xp0,    xpm, tficxm,                  &
               xsrc0,  xsrcm,  xscl0,  xsclm,   tmin,   xref, xpow, xmin)

    ! WRITE OUT ARRAYS X WHICH CONTAIN X'(T).
    call sptemp(+1,p,  c,  t,  es,  ps,  trac, &
                pmb,cmb,tmb,esmb,psmb,tracmb, &
                itrspec,ntrspec,ilev,levspec,la)

    ! RESTORE X(T) FROM X'(T) IN ARRAYS X AND X''(T-1) IN XMA.
    call ufiltre (p,c,t,es,ps, pm ,cm ,tm ,esm ,psm , &
                  fp,fc,ft,fs,fps, ilev,levspec,la)

    if (itrvar /= nc4to8("SL3D") .and. itrvar /= nc4to8("SLQB")) then
      call undotf1(trac,tracm,fx,la*ilev*ntrspec)
    endif

#if defined carbon
    co2_xsfxcorr = xsfxcorr(ico2)
#endif

  end if  ! end conditional on kstart<=0

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_rrstart = timer(date_time)
        wc_rrstart = w2_rrstart - w1_rrstart
      end if
#endif
  !
#ifdef with_COUPLED_
! * If a coupled ocean is used, get the updated fields from the coupler.
! * Also reset mday for interpolation within AGCM.
!
! CTEM - initialize intercellular co2 concentrations to zero
!
          taptl = 0.
       fsnowptl = 0.
       tcanoptl = 0.
       tcansptl = 0.
        tbarptl = 0.
       tbarcptl = 0.
      tbarcsptl = 0.
       tbargptl = 0.
      tbargsptl = 0.
      thliqcptl = 0.
      thliqgptl = 0.
        ancsptl = 0.
        ancgptl = 0.
       rmlcsptl = 0.
       rmlcgptl = 0.
      thicecptl = 0.

! here are the time variables used for ctem:
!   month             ! extended time month  (1, 2, 3 ...  12)
!   iymd              ! timestamp to use in restart and output file (yyyymmdd)
    maxc=(lonsl+1)*nlat
    month=imdh/10000
    iymd = iyear*10000+imdh/100

!   * read ctem an file.
    call getcteman(nucteman,wetfpak,wetspak,lghtpak, &
                    month,lon1,nlat,ijpak,gll)

!   * read ctem restart.
    call restart_ctem(+1, luts, lev, ibuf, idat, iymd, khem, gll)

!   * initialize ctem timekeeping variables.
    lndcvryr2 = iyear + lndcvr_offset ! year for which we want to get the land cover

    call ctem_init(nuluc,newfpat,prefpat,c_clim_time,             &
                    month,iyear,iday,                             &
                    lndcvryr1,lndcvryr2,lndcvrmod,lndcvr_offset,  &
                    lon1,nlat,ijpak,gll)

  !--- define agcm coordinates and grid cell area for use in the coupler
  call coupler_atm_coords(lon_coord,lat_coord,gauss_wgt,cell_area, &
                            int(lonsl,kind=8),int(nlat,kind=8),real(pi,kind=8), earth_radius)
  !
  !--- coupler related initialization
  rflndpak=flndpak+flkupak+flkrpak

#if defined use_canam_32bit
    rflndpak8=rflndpak
    call coupler_atm_init(                                              &
                int(lonsl,kind=8),int(nlat,kind=8),int(ilat,kind=8),    &
                int(ijpak,kind=8),int(kstart,kind=8),int(ksteps,kind=8),&
                int(kount,kind=8),int(kfinal,kind=8),real(delt,kind=8), &
                rflndpak8,earth_radius,                                 &
                lon_coord,lat_coord,gauss_wgt,cell_area,                &
                logical(with_biogeochem,kind=4),                        &
                logical(with_agcm_river_routing,kind=4))

#else
    call coupler_atm_init(lonsl,nlat,ilat,ijpak,kstart,ksteps, &
                          kount,kfinal,delt,rflndpak,earth_radius, &
                          lon_coord,lat_coord,gauss_wgt,cell_area, &
                          with_biogeochem,with_agcm_river_routing)
#endif
  !===================
  ! Main loop structure
  !===================
  ! - The full loop is only executed at the end of a coupling cycle (kount=ktotal)
  ! - If kount < ktotal, a sub-loop is used for the main time-stepping (see 200 continue loop)
  ! - Note that this loop is exited well before it reaches the final icount value
  !   by setting last_loop = .true., which triggersa sending the STOP condition
  !   to the coupler, which then triggers the 'go to 999' line to break from it
  do icount = 1, 9999999
!
#if defined timers
    if (mynode == 0) then
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w1_rcoup   = timer(date_time)
    end if
#endif
!
    if (mynode==0) then
      call recv_data_rec(msg, cpl_master, "MSG")
    end if

    msg_mpi = msg(1)

    if (nnode  > 1) then
      call mpi_bcast(msg_mpi, one_4, my_int_type, zero_4, agcm_commwrld, ierr)
    end if
    !
    !     * exit loop if we are at the end of the run.
    !
    if (msg_mpi /= 1) go to 999
    !
    ! * Open OUTGCM, OUTEND, OUTINV and OUT3HR logical units differently,
    ! * based on * whether doing parallel i/o or not.
    !
    write(6,*)'ICOUNT,IYEAR,IMDH=',icount,iyear,imdh
    imm=imdh/10000
    idd=(imdh-imm*10000)/100
    ihh=imdh-imm*10000-idd*100
    !
    ! * Update ctem timekeeping variables.
    !
    if (lndcvrmod==12345) then
      lndcvryr2 = iyear + lndcvr_offset ! year for which to get the land cover
    end if

    if (idd*100+ihh == 100) then
      !
      ! * Open new files at the beginning of each month
      !
      oname(1:6)='OUTGCM'
      tname(1:6)='OUTEND'
      iname(1:6)='OUTINV'
      hname(1:6)='OUT3HR'
      cname(1:6)='OUTCTM'
      sname(1:6)='OUTSIT'
      nlngth=6
!
!     * append yyyymm
!
      write(oname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      write(tname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      write(iname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      write(hname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      write(cname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      write(sname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)')iyear,imm
      nlngth=nlngth+6
#if defined cf_sites
      write(6,*)'SNAME=',sname(1:nlngth)
      open(nusite,file=sname(1:nlngth),form='UNFORMATTED')
#endif
#if defined parallel_io
!
!     * append mynode
!
      write(oname((nlngth+1):(nlngth+3)),'(A1,I0.2)')'_',mynode
      write(tname((nlngth+1):(nlngth+3)),'(A1,I0.2)')'_',mynode
      write(iname((nlngth+1):(nlngth+3)),'(A1,I0.2)')'_',mynode
      write(hname((nlngth+1):(nlngth+3)),'(A1,I0.2)')'_',mynode
      write(cname((nlngth+1):(nlngth+3)),'(A1,I0.2)')'_',mynode
      nlngth=nlngth+3
#endif
      write(6,*)'ONAME=',oname(1:nlngth)
      write(6,*)'TNAME=',tname(1:nlngth)
      write(6,*)'INAME=',iname(1:nlngth)
      write(6,*)'HNAME=',hname(1:nlngth)
      write(6,*)'CNAME=',cname(1:nlngth)
      open(nupr, file=oname(1:nlngth),form='UNFORMATTED')
      open(nutd, file=tname(1:nlngth),form='UNFORMATTED')
      open(nuinv,file=iname(1:nlngth),form='UNFORMATTED')
      open(nu3hr,file=hname(1:nlngth),form='UNFORMATTED')
      open(nutm, file=cname(1:nlngth),form='UNFORMATTED')
    end if
!
!   * Initialize coupling accumulation fields.
!
    gtpax=0.
    call pkzeros2(begipal, ijpak,   1)
    call pkzeros2(begopal, ijpak,   1)
    call pkzeros2(bwgipal, ijpak,   1)
    call pkzeros2(bwgopal, ijpak,   1)
    call pkzeros2(ufspal, ijpak,   1)
    call pkzeros2(vfspal, ijpak,   1)
    call pkzeros2(ufsipal,ijpak,   1)
    call pkzeros2(vfsipal,ijpak,   1)
    call pkzeros2(ufsopal,ijpak,   1)
    call pkzeros2(vfsopal,ijpak,   1)
    call pkzeros2(rofopal, ijpak,   1)
    call pkzeros2(fsgipal, ijpak,   1)
    call pkzeros2(fsgopal, ijpak,   1)
    call pkzeros2(ofsgpal, ijpak,   1)
    call pkzeros2(hseapal, ijpak,   1)
    fcoopak=0.
    call pkzeros2(rainspal,ijpak,   1)
    call pkzeros2(snowspal,ijpak,   1)
    call pkzeros2(slimpal, ijpak,   1)
    call pkzeros2(slimplw, ijpak,   1)
    call pkzeros2(slimpsh, ijpak,   1)
    call pkzeros2(slimplh, ijpak,   1)
    call pkzeros2(pmslpal, ijpak,   1)
    call pkzeros2(swapal, ijpak,   1)
    call pkzeros2(rofpal,  ijpak,   1)

    do n=1,ntrac
      call pkzeros2(xsrfpal(1,n),ijpak,   1)
    end do
!
    mday=iday+nint(delt*float(ksteps)/daylnt)

    call cpu_time(secm1)
    if (mynode==0) then
      if (icount==1) then
        write(6,6010) kount,(secm1-secm0)
      else
        write(6,6011) kount,(secm1-secm4)*1000.
      end if
    end if
!
#if defined use_canam_32bit
!
! * snopat8 needs to be defined from the field read in the restart in case it is
! * not read in the coupler. this is true for amip mode.
!
    gtpat8=0
    sicpak8=0.
    sicnpak8=0.
    snopat8=snopat(:,iosic)
    fcoopak8=0.
!
    call coupler_in(gtpat8,sicpak8,sicnpak8,snopat8,fcoopak8, &
                    int(ijpak,kind=8),int(lon1,kind=8), &
                    int(ilat,kind=8),int(nlat,kind=8))
!
    gtpat(:,iowat)=gtpat8
    sicpak=sicpak8
    sicnpak=sicnpak8
    snopat(:,iosic)=snopat8
    fcoopak=fcoopak8
#else
    call coupler_in( gtpat(1,iowat),sicpak,sicnpak,snopat(1,iosic),fcoopak, &
                     ijpak,lon1,ilat,nlat)
#endif
!
    call cpu_time(secm2)
    if (mynode==0) then
      write(6,6012) kount,(secm2-secm1)*1000.
    end if

    do i=1,lonsl*ilat
      xsfxpak(i,ico2)=0.
    end do
#if defined (carbon)
!
!     * obtain interpolated co2 surface emissions to current timestep and
!     * add to "XSFX" array.
!
!     * for anthropogenic emissions, since mdayt is not changed until
!     * call to routine "GETMDAYT" further down, call this with the coupling
!     * "DELT" and with dummy names for other variables before calling "INTFLD",
!     * to preserve the integrity of the subsequent call.
!
    mdaytx=mdayt
    if (incd/=0 .and. iday==mdayt) then
     call getmdayt(mdaytx,mdaytx1,iday,monx,monx1)
    end if
!
    gmt=float(nsecs)
    ijst=1
    ijend=lonsl*ilat
    deltc=real(isbeg)*delt
    call intfld(eco2pak,eco2pal,ijst,ijend,ip0j,deltc,gmt,iday,mdaytx)
!
    do i=1,lonsl*ilat
      xsfxpak(i,ico2) = xsfxpak(i,ico2) + eco2pak(i)
    end do
#if defined (biogeochem)
!
!   * add co2 flux from coupler over non-land.
!
    do i=1,lonsl*ilat
      xsfxpak(i,ico2) = xsfxpak(i,ico2) + &
                   fcoopak(i)*(1.-flndpak(i)-flkupak(i))
    end do
#endif
!
!   * add co2 flux from ctem to that (passed from the coupler) for the ocean.
!
    do m=1,ntld
    do i=1,lonsl*ilat
      xsfxpak(i,ico2) = xsfxpak(i,ico2) + &
                     (fcolpat(i,m)*0.044011)*farepat(i,m)
    end do
    end do
#endif
#endif
  !---------------------------------------------------------------------
#if defined timers
    if (mynode == 0) then
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_rcoup   = timer(date_time)
      wc_rcoup   = w2_rcoup - w1_rcoup
    end if
#endif
  ! * Section 2. begin timestep.
  ! *            gmt = greenwich time of day (sec).
  ! *            Get new physics fields as required.
!ignoreLint(1)
200 continue
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w1_bndforc = timer(date_time)
#endif
  if (incd/=0 .and. iday==lday) then
    !
    !         * get new lday value.
    !
    call getlday(lday,iday)
  end if

  if (incd /= 0 .and. iday == mdayt) then
    !
    ! * Read specified chemistry forcings
    !
     call read_chem_forcings(kount, .false., .true., ijpak, ijpakz, lon1, gll, mynode)
    !
  end if
  !
  gmt = float(nsecs)
  day = float(iday)+gmt/daylnt
  call sdet4(month,day)
!
! * get new ctem vegegation fraction set if have reached
! * new mid-month on final coupling step of day.
!
  if (gmt==0. .and. iday==start_days_of_months(month)+14 &
              .and. lndcvrmod==12345) then
    call getctemf (nuluc,newfpat,prefpat,c_clim_time, month,iday, &
                  lndcvryr1,lndcvryr2, lctem,ictem,ntld,lon1,nlat,ijpak,gll)
  endif
#if defined with_solvar
      !
      ! * interpolate solar constant variability to current time step.
      steps_this_year=mod(kount,nint(steps_per_year))
      curr_time = iyear+steps_this_year/steps_per_year

      call tsint(solv,curr_time,solvtimes,solvts,12,12,sv_nts)
#endif
  !
  call saving9(iscosp)
  !
  ! * Abort if first timestep of a run is not a full radiation calculation.
  ! * This is necessary since we don't save the intermediate instantaneous
  ! * radiative fluxes or heating rates in the restart !
  !
  if (kount <= kstart .and. (.not.lcsw .or. .not.lclw)) then
    call xit('GCM',-24)
  endif
  !
  ! * Calculate monthly saving frequency for current timestep.
  call monsav(ismon,iday,delt)
  !
  ! * Calculate end of month saving logical :: switch lsemon
  call emonsav(lsemon,iday,nsecs,delt)
  !
  if (interp_ghgts .and. (lsday .or. kount<=kstart)) then

    !--- curr_time is years since 1850
    !--- this assumes kount=0 corresponds to 00z jan 1, of iyear
    !--- where iyear is the value of iyear on initial start up
    steps_this_year=mod(kount,nint(steps_per_year))
    curr_time = iyear+steps_this_year/steps_per_year

    !--- interpolate ghg scenario values to the current time
    call interp_ghg_scenario2(curr_time, kount, mynode)
  endif

#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
      !--- interpolate intra-annual co2 range to current day and add
      !--- to current daily ppm value.
      !--- for ppmv->mmr conversion for co2, 1.5188126 = 44. / 28.97

      call interp_specified_anncycle_co2(co2_lowlev_anncycle, &
                                            delt,gmt,iday,mdayt)
      co2_mmr_lowlev = 1.5188126*(co2_ppm + 1.e-6*co2_lowlev_anncycle)
#endif
#endif
  !
  ! Create the random number seed for the rng
  !
  if (kount >= 0) then
    iseed(:) = 2*kount + 2 + pp_rdm_num_pert
  else if (kount < 0) then
    write(6,*) 'gcm18.F90: Negative KOUNT is bad for random number generator'
    write(6,*) '           Using absolute value of KOUNT'
    iseed(:) = abs(kount)*2 + 2 + pp_rdm_num_pert
  end if
  !
  call random_seed(size=n_iseed)
  call random_seed(put=iseed(1:n_iseed))
  !
  !     * prime the rng.
  !
  do ix = 1,10
    call random_number(randumb)
  end do
  !
  !     * fill in the seeds.
  !
  rmax_int = (2d0**30)
  r_one = 1d0

  do l = 1, 4
    call random_number(randumb)
    randompak(ip0j) = 0.0
    call rgtocg2(randompak,randumb,lonsl,nlat,ilat)

    do i = 1, ip0j
      random_loc     = randompak(i)*rmax_int
      random_loc     = max(random_loc, r_one)
      iseedpak       = min(random_loc, rmax_int)
      rseedpak(i,l)  = real(iseedpak)
    end do ! i
  end do  ! l
  !
  ! * Ensure calculating shortwave radiation if this is a full longwave
  ! * radiation step, since the full longwave radiation calculation requires
  ! * ozone, which is calculated at each shortwave radiation step.
  !
  if (lclw) lcsw=.true.
  !
  ! * Initialize t-1 fields and write-out t fields at first (forward) timestep.
  !
  if (ifdiff==1) then
    call ccopy (la*ilev,  p ,1,  pm  ,1)
    call ccopy (la*ilev,  c ,1,  cm  ,1)
    call ccopy (la*ilev,  t ,1,  tm  ,1)
    call ccopy (la*levs, es ,1, esm  ,1)
    call ccopy (la     , ps ,1, psm  ,1)
    call ccopy (la*ilev*ntrspec,trac,1,tracm,1)
    !
    call sptemp(+1,p,  c,  t,  es,  ps,  trac, &
                    pmb,cmb,tmb,esmb,psmb,tracmb, &
                    itrspec,ntrspec,ilev,levspec,la)
  end if
#if defined (dynrhs)
!
!     * store prognostic fields into work arrays before dynamics.
!
      do mnk=1,ilev*la
        px(mnk) = p(mnk)
        cx(mnk) = c(mnk)
        tx(mnk) = t(mnk)
      end do
!
      do mnk=1,levs*la
        esx(mnk) = es(mnk)
      end do
#endif

  !
  ! * Permute time level indices of tracna.
  !
  inx=inm
  inm=inp
  inp=inx
  !
  ! * Save input spectral/grid fields.
  !
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_bndforc = timer(date_time)
      w1_saveinp = w2_bndforc
      wc_bndforc = wc_bndforc + (w2_bndforc - w1_bndforc)
#endif
  !
  ! * Before saving, calculate land surface fields averaged over mosaic.
  !
  if (kount<=kstart) then
    !
    ! * Initialize pak output arrays before sum over mosaic.
    !
    tgpak=0.   ; wglpak=0.  ; wgfpak=0.
    zpndpak=0. ; tbaspak=0.
    tvpak=0.   ; wvlpak=0.  ; wvfpak=0.
    ttpak=0.   ; mvpak=0.   ; wsnopak=0.
    dpthpak=0.

    do i=1,lonsl*ilat
      if (flndpak(i)>0.) then
        do m=1,ntld
          facg=farepat(i,m)/flndpak(i)
          dpthpak(i) = dpthpak(i) + dpthpat(i,m)*facg
          zpndpak(i) = zpndpak(i) + zpndpat(i,m)*facg
          tbaspak(i) = tbaspak(i) + tbaspat(i,m)*facg
          tvpak  (i) = tvpak  (i) + tvpat  (i,m)*facg
          wvlpak (i) = wvlpak (i) + wvlpat (i,m)*facg
          wvfpak (i) = wvfpak (i) + wvfpat (i,m)*facg
          ttpak  (i) = ttpak  (i) + ttpat  (i,m)*facg
          mvpak  (i) = mvpak  (i) + mvpat  (i,m)*facg
          wsnopak(i) = wsnopak(i) + wsnopat(i,m)*facg
          !
          do l=1,ignd
            tgpak (i,l)=tgpak (i,l)+tgpat(i,m,l)*facg
            !
            ! * convert {thlq,thic}->{wgl,wgf} using temporary dzg.
            !
            if (sandpat(i,m,1)==-4.) then
              dzg=delz(l)
            else if (sandpat(i,m,l)==-3) then
              dzg=0.0
            else if (dpthpat(i,m)>=zbot(l)) then
              dzg=delz(l)
            else if (dpthpat(i,m)<(zbot(l)-delz(l)+rlim)) then
              dzg=0.0
            else
              dzg=max(0.05,(dpthpat(i,m)-(zbot(l)-delz(l))))
            end if
            wglpak(i,l)=wglpak(i,l)+thlqpat(i,m,l)*dzg*rhow*facg
            wgfpak(i,l)=wgfpak(i,l)+thicpat(i,m,l)*dzg*rhoice*facg
          end do
        end do
      end if
    end do
  end if

#include "saveinp5.h"
#if defined timers
  call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
  w2_saveinp = timer(date_time)
  w1_linspec = w2_saveinp
  wc_saveinp = wc_saveinp + (w2_saveinp - w1_saveinp)
#endif

  if (kount<=kstart .or. kount==1) then

    ! * Calculate alp/dalp/delalp for all latitudes for both physics and
    ! * dynamics transform grids (forward transform). Also calculate the
    ! * versions used for the transform back to spectral space ("X" values).
    ! * These need to be calculated for all nodes in the usual triangular
    ! * order for each node, due to the incrementing of "A" and "B" in alpst3x.
    ! * The proper starting address  into these arrays is passed in the
    ! * legendre transform loops.

    call alpst3x (alpd,lsrtotal,lmtotal,slda,epsi,nlatd,iram)
    call alpdy3x (dalpd,alpd,lsrtotal,lmtotal,epsi,nlatd,iram)
    call alpdl3x (delalpd,alpd,lsrtotal,lmtotal,nlatd,iram)
    call alpwei3x(alpdx,dalpdx,delalpdx,alpd,dalpd,delalpd, &
                  wlda,wocslda,lsrtotal,lmtotal,nlatd,iram)

    call alpst3x (alp,lsrtotal,lmtotal,sla,epsi,nlat,iram)
    call alpdy3x (dalp,alp,lsrtotal,lmtotal,epsi,nlat,iram)
    call alpdl3x (delalp,alp,lsrtotal,lmtotal,nlat,iram)
    call alpwei3x(alpx,dalpx,delalpx,alp,dalp,delalp, &
                  wla,wocsla,lsrtotal,lmtotal,nlat,iram)

    ! * Calculate invariant matrices to be used in spectral linear
    ! * terms and in timestepping.

    allocate(sc(len_maxd))

    call matcal3( osiila,del2la,osii,del2,am,bm,cmm,ilev, &
                  lmtotal,lm,la, &
                  ag,bg,ah,bh,lsr,mindex,ptoit, &
                  sc(id(6)),sc(id(7)), &
                  sc(id(8)),sc(id(9)),sc(id(10)), &
                  sc(id(11)),sc(id(12)), &
                  rayon,tref,psref,rgas,rgocp,dt,alfmod )

    deallocate(sc)

  end if

  ! * Add linear terms to t-1 values.
  ! * "SEMI-IMPLICIT" trick used to add l(x0) terms to both this routine and
  ! * to dyncalh.
  ! * Calculate complex rhs's for t,ps from resulting real work arrays
  ! * calculated in lincal.

  allocate(sc(len_maxd))

  call lincal3    ( &
                       pm , cm , sc(id(13)), esm , sc(id(14)), tracm, &
                       la, lm, lsr, ilev, levs, lmtotal, &
                       pm , cm , tm , esm , psm , tracm , &
                       p, c, t, es, ps, trac, itrspec, ntrspec, &
                       sc(id(15)), sc(id(15)), &
                       del2la, am, bm, cmm, &
                       rgas, tref, 1./(2.*dt) &
                       )

  do mnk=1,ilev*la
    tm (mnk) =cmplx(sc( id(13)+(2*mnk-2) ) , &
                   sc(id(13)+(2*mnk-1) ) )
  end do ! loop 227

  do mn=1,la
    psm (mn) =cmplx(sc( id(14)+(2*mn-2) ) , &
                   sc(id(14)+(2*mn-1) ) )
  end do ! loop 228

  deallocate(sc)

  ! * Calculate psi,chi from vort,div.

  call qdtfpc3 (p,c,p,c,rns2la,la,ilev,-1)
  call scof2  (press,la,1,0)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_linspec = timer(date_time)
      w1_postlin = w2_linspec
      wc_linspec = wc_linspec + (w2_linspec - w1_linspec)
#endif
  !---------------------------------------------------------------------
  ! * Section 3 - latitude loop(s) (from south to north).
  !
  ! * Loop 295 does non-linear dynamics part.
  ! * Loop 395 does physics part.
  !
  ! * Initialize convective counters, global amount of fixer and
  ! * the so-called energetics. This is done in 2 steps.
  !
  ! * Initialization of the private (for each latitude set (task)) accumulators.
  !
  do j = 1, ntask_p
    bwgk(j) = 0.
    qfso(j) = 0.
    !
    do l = 1, ilev
      tficqj  (l,j)  =0.
      totenerj(l,1,j)=0.
      totenerj(l,2,j)=0.
      totenerj(l,3,j)=0.
      totenerj(l,4,j)=0.
      totenerj(l,5,j)=0.
      totenerj(l,6,j)=0.
      totenerj(l,7,j)=0.
      qmomj(l,j)     =0.
      scalj(l,j)     =0.
    end do ! loop 234
    !
    do n=1,ntrac
      do l=1,ilev
        tficxj (l,n,j)=0.
        tphsxj (l,n,j)=0.
        tracolj(l,n,j)=0.
        tmomj  (l,n,j)=0.
        tscalj (l,n,j)=0.
      end do ! loop 235
      xsfx(n,j)=0.
      xtvi(n,j)=0.
    end do ! loop 236
    !
  end do ! loop 237
  !
  ! * Initialization of the total accumulators in which each latitude set (task)
  ! * will participate through its private contribution.
  !
  bwgkt=0.
  qfsot=0.
  tficq=0.
  !
  do l=1,ilev
    totener(l,1) =0.
    totener(l,2) =0.
    totener(l,3) =0.
    totener(l,4) =0.
    totener(l,5) =0.
    totener(l,6) =0.
    totener(l,7) =0.
    tficql(l)    =0.
    qmom(l)      =0.
    scal(l)      =0.
  end do ! loop 238
  !
  do n=1,ntrac
    tficx(n)=0.
    xsfxt(n)=0.
    xtvit(n)=0.
    do l=1,ilev
      tracol(l,n) = 0.
      tmom  (l,n) = 0.
      tscal (l,n) = 0.
      tficxl(l,n) = 0.
      tphsxl(l,n)= 0.
    end do ! loop 239
  end do ! loop 240
  !
  ! * Swap prognostic spectral data to a format more suitable for transforms.
  ! * The result is stored in work arrays "SPEC1"/"SPEC2".
  !
  call swapf(spec1,spec2, &
                 ps,p,c,t,es,trac,fvort, &
                 la,ilev,levs,ntrspec,wrkt,unitf)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postlin = timer(date_time)
      w1_legfd   = w2_postlin
      wc_postlin = wc_postlin + (w2_postlin - w1_postlin)
#endif
  !======================================================================
  ! * Legendre transform from spectral space, distributed in parallel
  ! * over m-space.
  ! * Note that "STATIC" scheduling is used to ensure that work is divided
  ! * equally among the openmp processors.
  !
  !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
  do mm = 1, lm
    m   = mindex(mm)
    na  = lsrtotal(2,m)
    nl  = lsr(1,mm)
    nr  = lsr(1,mm+1)-1
    ntot= nr-nl+1
#ifdef with_MPI_
!
! * Fourier output array should be local to each node and in
! * 1,lm,2,lm-1,... order, for spec_xfer routine.
!
    call legf2(four1dm(1,1,1,mm),spec1(1,nl),spec2(1,nl), &
              ilev,levs, &
              alpd(1,na),dalpd(1,na),delalpd(1,na), &
              nlatd,itrspec,ntrspec, &
              m,ntot)
#endif
#ifndef with_MPI_
!
! * Fourier output array should be over whole triangle in usual 1,2,,,,lm order.
!
    call legf2(four1d(1,1,1,m),spec1(1,nl),spec2(1,nl), &
              ilev,levs, &
              alpd(1,na),dalpd(1,na),delalpd(1,na), &
              nlatd,itrspec,ntrspec, &
              m,ntot)
#endif
  end do
  !$omp end parallel do

#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legfd   = timer(date_time)
      w1_specfxd = w2_legfd
      wc_legfd   = wc_legfd   + (w2_legfd - w1_legfd)
#endif
  !
#ifdef with_MPI_
!
!     * convert from all latitudes, some m => some latitudes, all m.
!
      nl2 = 2*nlevi
      call spec_fwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,four1dm,four1dj, &
                     sbuf,sz,soffset,roffset)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specfxd = timer(date_time)
      w1_cored   = w2_specfxd
      wc_specfxd = wc_specfxd + (w2_specfxd - w1_specfxd)
#endif
  !
  ! * At this point, the Fourier arrays contain all the m-space information
  ! * for the subset of latitudes (ilatd) on each node.
  ! * We can now proceed with the grid calculations in the ensuing "CORE"
  ! * dynamics loop.
  !
  ! * Abort if running with sublatitudes.
  if (lond<lonsld)   call xit('GCM',-25)

  !$omp parallel do schedule(dynamic,1),private(j,ioff,joff)
  do j = 1, ntask_d
    ioff=(j-1)*lond
    joff=(j-1)*nlatjd
    !ignoreLint(20)
    call core15di (j,   joff, &
#ifdef with_MPI_
                  four1dj,   nlevi, &

#endif
#ifndef with_MPI_
                  four1d,    nlevi, &
#endif
                  itrspec,  ntrspec, alfmod, &
#ifdef with_MPI_
                  fourd1j,  fourd2j, fourd3j,  nlevo1,  nlevo2,  nlevo3)
#endif
#ifndef with_MPI_
                  fourd1,   fourd2,  fourd3,   nlevo1,  nlevo2,  nlevo3)
#endif

  end do
  !$omp end parallel do
  !
#if defined timers
  call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
  w2_cored   = timer(date_time)
  w1_specbxd = w2_cored
  wc_cored   = wc_cored   + (w2_cored - w1_cored)
#endif
#ifdef with_MPI_
!
! * convert from some latitudes, all m => all latitudes, some m.
!
  nl2 = 2*nlevo1
  call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd1j,fourd1m, &
                     sbuf,sz,soffset,roffset)
  nl2 = 2*nlevo2
  call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd2j,fourd2m, &
                     sbuf,sz,soffset,roffset)
  nl2 = 2*nlevo3
  call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd3j,fourd3m, &
                     sbuf,sz,soffset,roffset)
#endif
#if defined timers
  call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
  w2_specbxd = timer(date_time)
  w1_legbd   = w2_specbxd
  wc_specbxd = wc_specbxd + (w2_specbxd - w1_specbxd)
#endif
  !
  ! * At this point, the Fourier arrays contain all the latitude information
  ! * for the subset of m-space (lm) on each node.
  ! * We can now proceed with the Legendre transformation back to spectral
  ! * space.
  !
  ! * Get the memory dynamically for the local array sptp.
  ! * The release of the memory will be done after the swapping.
  !
  nlev=3*ilev+levs+ntrspec*ilev+2
  allocate(sptp(nlev,la))
  !
  ! * Legendre transform to spectral space, distributed in parallel over
  ! * m-space. Note that "STATIC" scheduling is used to ensure that the work
  ! * is divided equally among the openmp processors.
  !
  !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
  do mm= 1, lm
    m   = mindex(mm)
    na  = lsrtotal(2,m)
    nl  = lsr(1,mm)
    nr  = lsr(1,mm+1)-1
    ntot= nr-nl+1
#ifdef with_MPI_
!
!   * fourier output array should be local to each node and in
!   * 1,lm,2,lm-1,... order, for spec_xfer routine.
!
    call legbd2(sptp(1,nl), &
             fourd1m(1,1,1,mm),fourd2m(1,1,1,mm),fourd3m(1,1,1,mm), &
             alpdx(1,na),dalpdx(1,na),delalpdx(1,na), &
             wlda,wocslda,ilev,levs,nlatd, &
             itrspec,ntrspec, &
             m,ntot)
#endif
#ifndef with_MPI_
!
!   * fourier output array should be over whole triangle in
!   * usual 1,2,,,,lm order.
!
    call legbd2(sptp(1,nl), &
              fourd1(1,1,1,m),fourd2(1,1,1,m),fourd3(1,1,1,m), &
              alpdx(1,na),dalpdx(1,na),delalpdx(1,na), &
              wlda,wocslda,ilev,levs,nlatd, &
              itrspec,ntrspec, &
              m,ntot)
#endif

  end do
  !$omp end parallel do

#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legbd   = timer(date_time)
      w1_postdyn = w2_legbd
      wc_legbd   = wc_legbd + (w2_legbd - w1_legbd)
#endif
  !
  call swaptf(tt,sptp,wrkt,la,nlev,unitf)
  deallocate(sptp)
  !=====================================================================
  !     * perform an implicit timestep minus the physics
  !     * tendencies. these will be added explicitly later just
  !     * before the horizontal diffusion.

  allocate(sc(len_maxd))

  call nouval3( &
                     p, c, t, es, ps, trac, itrspec, ntrspec, &
                     lr, la, lm, lsr, ilev, levspec, lmtotal, &
                     pt, ct, tt, est, pst, tract, &
                     sc(id(15)), sc(id(15)), &
                     osiila, del2la, &
                     am, bm, cmm, &
                     phis,tref,rgas,dt &
                     )

  deallocate(sc)

  !     * initialized tendencies based on above new values so that
  !     * these added to physics tendencies and multiplied by
  !     * 2.*delt will give new predicted values.

  twodti=1./(2.*dt)
  do mnk=1,ilev*la
    tt(mnk)=t(mnk)*twodti
    pt(mnk)=p(mnk)*twodti
    ct(mnk)=c(mnk)*twodti
  end do ! loop 296

  do mnk=1,levs*la
    est(mnk)=es(mnk)*twodti
  end do ! loop 297

  do n=1,ntrspec
    do mnk=1,ilev*la
      tract(mnk,n)=trac(mnk,n)*twodti
    end do
  end do ! loop 298

#if defined (dynrhs)
!
!     * calculate dynamics tendencies.
!
      do mnk=1,ilev*la
        ptd(mnk) = (p(mnk)-px(mnk))*twodti
        ctd(mnk) = (c(mnk)-cx(mnk))*twodti
        ttd(mnk) = (t(mnk)-tx(mnk))*twodti
      end do
!
      do mnk=1,levs*la
        estd(mnk) = (es(mnk)-esx(mnk))*twodti
      end do
!
#endif
#if defined relax
     call relax_step(ps, p, c, t, es, tt, pt, ct, est,  &
                     anl_c, anl_es, anl_p, anl_ps, anl_t, &
                     anc_c, anc_es, anc_p, anc_ps, anc_t, &
                     truncf_c, truncf_es, truncf_p, truncf_ps, truncf_t, &
                     tnc_sbeg, tnc_sbei, tnc_sbes, tnd_sbeg, tnd_sbei, tnd_sbes, &
                     tnc_tbeg, tnc_tbei, tnc_tbes, tnd_tbeg, tnd_tbei, tnd_tbes, &
                     rec_tg1, rec_wg1, ref_tg1, ref_wg1, ref_sic, ref_sicn, ref_sst, &
                     obs_sic, obs_sicn, obs_sst, &
                     fgprof_c, fgprof_p, fhprof_t, fhprof_e, &
                     tnd_tg1, tnd_wg1, rhoice, rhow, kount, lrlmt, levspec, mynode, khem, gll)
#endif

  !     * calculate psi,chi from,vort,div for upcoming physics loop.

  call qdtfpc3 (p,c,p,c,rns2la,la,ilev,-1)
  !
  !     * swap prognostic spectral data to format more suitable for
  !     * transforms. the result is stored in work arrays "SPEC1"/"SPEC2".
  !
  call swapf(spec1,spec2, &
             ps,p,c,t,es,trac,fvort, &
             la,ilev,levs,ntrspec,wrkt,hoskf)
    !==================================================================
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postdyn = timer(date_time)
      w1_legfp   = w2_postdyn
      wc_postdyn = wc_postdyn + (w2_postdyn - w1_postdyn)
#endif
    !
    !     * legendre transform from spectral space, distributed in parallel
    !     * over m-space.
    !     * note that "STATIC" scheduling is used to ensure work is divided
    !     * equally among the openmp processors.
    !
    !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
    do mm= 1, lm
      m   = mindex(mm)
      na  = lsrtotal(2,m)
      nl  = lsr(1,mm)
      nr  = lsr(1,mm+1)-1
      ntot= nr-nl+1
#ifdef with_MPI_
!
!       * fourier output array should be local to each node and in
!       * 1,lm,2,lm-1,... order, for spec_xfer routine.
!
        call legf2(four1pm(1,1,1,mm),spec1(1,nl),spec2(1,nl), &
              ilev,levs, &
              alp(1,na),dalp(1,na),delalp(1,na), &
              nlat,itrspec,ntrspec, &
              m,ntot)
#endif
#ifndef with_MPI_
!
!       * fourier output array should be over whole triangle in
!       * usual 1,2,,,,lm order.
!
        call legf2(four1p(1,1,1,m),spec1(1,nl),spec2(1,nl), &
              ilev,levs, &
              alp(1,na),dalp(1,na),delalp(1,na), &
              nlat,itrspec,ntrspec, &
              m,ntot)
#endif

    end do
    !$omp end parallel do
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legfp   = timer(date_time)
      w1_specfxp = w2_legfp
      wc_legfp   = wc_legfp + (w2_legfp - w1_legfp)
#endif
    !
#ifdef with_MPI_
!
!     * convert from all latitudes, some m => some latitudes, all m.
!
      nl2 = 2*nlevi
      call spec_fwd_xfer2(nl2,ilat,nlat,lm,lmtotal,four1pm,four1pj, &
                     sbuf,sz,soffset,roffset)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specfxp = timer(date_time)
      w1_corep   = w2_specfxp
      wc_specfxp = wc_specfxp + (w2_specfxp - w1_specfxp)
#endif
    !
    !     * at this point, the fourier arrays contain all the m-space
    !     * information for the subset of latitudes (ilat) on each node.
    !     * we can then proceed with the grid calculations in the ensuing
    !     * "CORE" physics loop.
    !
    !     * abort if running with sublatitudes.
    !
    if (lonp<lonsl)   call xit('GCM',-27)
    !
    call physici_entry_checkpoint%reset()
    call physici_exit_checkpoint%reset()
!$omp parallel do schedule(dynamic,1),private(j,ioff,joff,ioffz,joffz), &
!$omp          shared(physici_entry_checkpoint,physici_exit_checkpoint)
    do j = 1, ntask_p
      ioff=(j-1)*lonp
      joff=(j-1)*nlatj
      il1=1
      il2=lonp
      ioffz=(j-1)*lonsz
      joffz=(j-1)*nlatj
      il1z=1
      il2z=lonsz
#if defined use_cosp
      call allocate_cosp_acc_arrays(ilg,ilev,nxloc, &
                               nceres,misr_n_cth, &
                               a_nummodistaubins, &
                          a_nummodispressurebins, &
                            a_nummodisreffliqbins, &
                             a_nummodisrefficebins)
      call allocate_cosp_swath_acc_arrays(ilg,ilev,nxloc,nceres)
#endif

      call core18p (j, ioff,     joff, ioffz, joffz, &
#ifdef with_MPI_
                    four1pj,   nlevi, &
#endif
#ifndef with_MPI_
                    four1p,    nlevi, &
#endif
                    envelop, alfmod, il1,    il2,     il1z, il2z, lev, &
                    ntrspec, inp,  ivtau, itradv, &
                    kount,    gmt,     day,     dt, &
                    xsrcrm1, xsrcm, xsclm, xref, xpow, xmin, tmin, &
                    totenerj, qmomj,  tficqj, tracolj,  tmomj, tficxj, tphsxj, &
                    tscalj, scalj, &
#ifdef with_MPI_
                    fourp1j, &
#endif
#ifndef with_MPI_
                    fourp1, &
#endif
                    nlevop, physici_entry_checkpoint, physici_exit_checkpoint)

#if defined use_cosp
      call deallocate_cosp_acc_arrays()
      call deallocate_cosp_swath_acc_arrays()
#endif
      end do
      !$omp end parallel do
      call physici_entry_checkpoint%print_global(zero_4,agcm_commwrld)
      call physici_exit_checkpoint%print_global(zero_4,agcm_commwrld)
      !
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_corep   = timer(date_time)
      w1_specbxp = w2_corep
      wc_corep   = wc_corep   + (w2_corep - w1_corep)
#endif
      !
#ifdef with_MPI_
!
!     * convert from all latitudes, some m => some latitudes, all m.
!
      nl2 = 2*nlevop
      call spec_bwd_xfer2(nl2,ilat,nlat,lm,lmtotal,fourp1j,fourp1m, &
                     sbuf,sz,soffset,roffset)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specbxp = timer(date_time)
      w1_legbp   = w2_specbxp
      wc_specbxp = wc_specbxp + (w2_specbxp - w1_specbxp)
#endif
      !
      !     * at this point, the fourier arrays contain all the latitude
      !     * information for the subset of m-space (lm) on each node.
      !     * we can then proceed with the legendre transformation back to
      !     * spectral space.
      !
      !     * get the memory dynamically for the local array sptp.
      !     * the release of the memory will be done after the swapping.
      !
      nlev=3*ilev+levs+ntrspec*ilev
      allocate(sptp(nlev,la))
      !
      !     * legendre transform to spectral space, distributed in parallel
      !     * over m-space.
      !     * note that "STATIC" scheduling is used to ensure work is divided
      !     * equally among the openmp processors.
      !
      !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
      do mm= 1, lm
        m   = mindex(mm)
        na  = lsrtotal(2,m)
        nl  = lsr(1,mm)
        nr  = lsr(1,mm+1)-1
        ntot= nr-nl+1
#ifdef with_MPI_
!
!       * fourier output array should be local to each node and in
!       * 1,lm,2,lm-1,... order, for spec_xfer routine.
!
        call legbp2(sptp(1,nl), &
               fourp1m(1,1,1,mm), &
               alpx(1,na),dalpx(1,na), &
               wla,wocsla,ilev,levs,nlat, &
               itrspec,ntrspec, &
               m,ntot)
#endif
#ifndef with_MPI_
!
!       * fourier output array should be over whole triangle in
!       * usual 1,2,,,,lm order.
!
        call legbp2(sptp(1,nl), &
               fourp1(1,1,1,m), &
               alpx(1,na),dalpx(1,na), &
               wla,wocsla,ilev,levs,nlat, &
               itrspec,ntrspec, &
               m,ntot)
#endif

      end do
      !$omp end parallel do
      !
      call swaptf(tt,sptp,wrkt,la,nlev,hoskf)
      deallocate(sptp)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legbp   = timer(date_time)
      w1_postphs = w2_legbp
      wc_legbp   = wc_legbp   + (w2_legbp - w1_legbp)
#endif
      !
      !     * finalization of the contribution of each latitude set (task)
      !     * to the total accumulators for energetics, fixers ect..
      !     * they were all initialized to zero at the begin of section 3
      !     * just before the s-l latitude loop.
      !
      !     * using mpi_allgather to perform the same calculation on all nodes
      !     * in the same order.
      !
      do j = 1, ntask_p
        xfer % bwgk(j)  = bwgk(j)
        xfer % qfso(j)  = qfso(j)
        !
        do l=1,ilev
          xfer % totenerj(l,1,j) = totenerj(l,1,j)
          xfer % totenerj(l,2,j) = totenerj(l,2,j)
          xfer % totenerj(l,3,j) = totenerj(l,3,j)
          xfer % totenerj(l,4,j) = totenerj(l,4,j)
          xfer % totenerj(l,5,j) = totenerj(l,5,j)
          xfer % totenerj(l,6,j) = totenerj(l,6,j)
          xfer % totenerj(l,7,j) = totenerj(l,7,j)
          xfer % tficqj  (l,j)   = tficqj  (l,j)
          xfer % qmomj   (l,j)   = qmomj   (l,j)
          xfer % scalj   (l,j)   = scalj   (l,j)
        end do
        !
        do n=1,ntrac
          do l=1,ilev
            xfer % tracolj(l,n,j) = tracolj(l,n,j)
            xfer % tmomj  (l,n,j) = tmomj  (l,n,j)
            xfer % tscalj (l,n,j) = tscalj (l,n,j)
            xfer % tficxj (l,n,j) = tficxj (l,n,j)
            xfer % tphsxj (l,n,j) = tphsxj (l,n,j)
          end do
          xfer % xsfx(n,j)  = xsfx(n,j)
          xfer % xtvi(n,j)  = xtvi(n,j)
        end do
      end do

#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w1_savener = timer(date_time)
#endif
#ifdef with_MPI_
      call mpi_allgather(xfer,    one_4, xfertype, &
                    totxfer, one_4, xfertype, &
                    agcm_commwrld, ierr)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_savener = timer(date_time)
      wc_savener = wc_savener + (w2_savener - w1_savener)
#endif
      !
      do inode = 1, nnode
        xf_ptr       => totxfer(inode)
        !
        do j=1,ntask_p
          bwgkt = bwgkt + xf_ptr % bwgk(j)
          qfsot = qfsot + xf_ptr % qfso(j)
          !
          do  l=1,ilev
            totener(l,1) = xf_ptr % totenerj(l,1,j) + totener(l,1)
            totener(l,2) = xf_ptr % totenerj(l,2,j) + totener(l,2)
            totener(l,3) = xf_ptr % totenerj(l,3,j) + totener(l,3)
            if (moist/=nc4to8("SL3D") .and. &
                moist/=nc4to8("SLQB") ) then
              totener(l,4) = xf_ptr % totenerj(l,4,j) + totener(l,4)
              qmom   (l)   = xf_ptr % qmomj   (l,j)   + qmom   (l)
              scal   (l)   = xf_ptr % scalj   (l,j)   + scal   (l)
            end if
            totener(l,5) = xf_ptr % totenerj(l,5,j) + totener(l,5)
            totener(l,6) = xf_ptr % totenerj(l,6,j) + totener(l,6)
            totener(l,7) = xf_ptr % totenerj(l,7,j) + totener(l,7)
            tficql(l) = xf_ptr % tficqj(l,j) + tficql(l)
          end do
          !
          do  n=1,ntrac
            if (itrvar/=nc4to8("SL3D") .and. &
                itrvar/=nc4to8("SLQB") ) then
              do l=1,ilev
                tracol(l,n) = xf_ptr % tracolj(l,n,j) + tracol(l,n)
                tmom  (l,n) = xf_ptr % tmomj  (l,n,j) + tmom  (l,n)
                tscal (l,n) = xf_ptr % tscalj (l,n,j) + tscal (l,n)
              end do
            end if
            do l=1,ilev
              tficxl(l,n) = tficxl(l,n)  + xf_ptr % tficxj(l,n,j)
              tphsxl(l,n) = tphsxl(l,n)  + xf_ptr % tphsxj(l,n,j)
            end do
            xsfxt(n) = xsfxt(n) + xf_ptr % xsfx(n,j)
            xtvit(n) = xtvit(n) + xf_ptr % xtvi(n,j)
          end do
          !
        end do
      end do
      !
      !     * accumulate xsfxt
      !
      do n=1,ntrac
        xsfxtc(n) = xsfxtc(n) + xsfxt(n)
      end do
      !
      !     * assign initial burden if the initial value of co2 burden is 0.
      !     * this is needed only when initial burden does not exist in rs file.
      !
      if (xtvit0(ico2)==0..or. &
          reset_xsfx_corr==1.and.kount==reset_tracer_at_kount) then
        if (mynode==0) then
          write(6,*)'IN GCM18.DK: RESET XSFXT,XSFXTC,XSFXCORR,XTVIT.'
        end if
        do n=1,ntrac
          xtvit0(n) = xtvit(n)
        end do
        do n=1,ntrac
          xsfxt(n)=0.
          xsfxtc(n)=0.
          xsfxcorr(n)=0.
        end do
      else
        do n=1,ntrac
          xsfxcorr(n)=xsfxtc(n)-(xtvit(n)-xtvit0(n))/delt
        end do
      end if
      co2_xsfxcorr = xsfxcorr(ico2)
#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
      if (mynode==0.and.mod(kount,isbeg)==0) then
        write(6,*)'XTVIT0=',xtvit0(ico2)
        write(6,*)'XTVIT =',xtvit(ico2)
        write(6,*)'XSFXT =',xsfxt (ico2)
        write(6,*)'XSFXTacc=',xsfxtc(ico2)
        write(6,*)'XTVITdif=',xtvit(ico2)-xtvit0(ico2)
        write(6,*)'XSFXTscl=',xsfxtc(ico2)*delt
        write(6,*)'XSFXCORR=',xsfxcorr(ico2)
      end if
#endif
#endif
#endif

      !--------------------------------------------------------------------
      !     * section 4- end of latitude loops.

      !     * calculation of total energy diagnostics.

      allocate(sc(len_ie))

      if (reset_tracer_corr==1.and. &
          reset_tracer_at_kount==kount) then
        kount=0
        write(6,*)'IN GCM18: RESET TRACER CORRECTIONS: KOUNT=',kount
      end if
      call enersvb (totener,tracol,t,es,trac,phis,ps,press, &
                        sc(ie(1)),sc(ie(2)),sc(ie(3)),sc(ie(4)), &
                        qsrcratl,tficql,tficq, &
                        xsrcratl,tficxl,tficx,tficxm,tphsxl, &
                        xsrcrat,xsrcrm1,itradv,xref,xpp,xp0,xpm, &
                        qmom,scal,tmom,tscal,ttot,tscm, &
                        xsrc0,xsrcm,xscl0,xsclm, &
                        delt,moist,itrvar,la,ilev,levs, &
                        iepr,kount,fs,fx, &
                        ntrac,ntraca,dofiltr)
       if (mynode == 0) then
           call setlab(ibuf,nc4to8("GRID"),kount,-1,0,1,1,1,1)
           ibuf(3)=nc4to8("QRM1")
           gll(1)=qsrcrm1
           call putfld2(nupr,gll,ibuf,ngll)
           ibuf(3)=nc4to8("XRM1")
           do n=1,ntrac
               gll(1)=xsrcrm1(n)
               ibuf(4)=n
               call putfld2(nupr,gll,ibuf,ngll)
           enddo
       endif

      if (reset_tracer_corr==1.and. &
          kount==0) then
        kount=reset_tracer_at_kount
        write(6,*)'IN GCM18: RESET BACK KOUNT=',kount
      end if

      deallocate(sc)
      !--------------------------------------------------------------------
      !     * section 5 - remaining spectral calculations, including
      !     *             horizontal diffusion and timefilter.
      !     *             also mass conservation for s/l.
      !
      !     * perform an explicit timestep from the current timestep
      !     * physics tendencies.
      !
      call nouvalp( &
                       p, c, t, es, trac, &
                       la, ilev, levspec, dt, itrspec, ntrspec, &
                       pt, ct, tt, est, tract)
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
!         * calculate global mean of lowest-level co2 after
!         * application of physics tendencies.
!         * note !! "TXLCO2" MUST BE COMMUNICATED VIA MPI TO
!         *        other nodes !! !! ! !!
!
          if (mynode==0) then
            do na=1,ntrspec
              n=indxa(na)
              if (n==ico2) then
                mnk    = (ilev-1)*la+1
                txlco2 = real(trac(mnk,na))/sqrt(2.)
              end if
            end do
          end if
!
          if (nnode  > 1) then
            call mpi_bcast(txlco2, 1_4, my_real_type, 0_4, &
                      agcm_commwrld, ierr)
          end if
#endif
#endif

      call hdifus6 (p,c,t,es,trac,la,ilev,levspec, &
                        lm,mindex,lmtotal,lsr, &
                        dt,ktr,sg,sh,itrspec,ntrspec, &
                        disp,disc,dist,dises,disx,scrit, &
                        kfirst,klast,nfirst)

      ! save the temperature and specific humidity for the last timestep

      if (lsemon) then
        call putstg9last(nupr,ps,p,c,t,es,phis, &
                             kount,la,lrlmt,ilev,levspec,ls,lh, &
                             lsrtotal,latotal,lmtotal,gll)
      end if
      !
      !     * READ-BACK X'(T), I.E. VALUES BEFORE NOUVAL.
      !
      call sptemp(-1,pm, cm, tm, esm, psm, tracm, &
                      pmb,cmb,tmb,esmb,psmb,tracmb, &
                      itrspec,ntrspec,ilev,levspec,la)
      !
      !     * for the following section, the conservation on the (0.0)
      !     * coefficient only applies in a multi-mode world when mynode=0,
      !     * ie the first row of the spectral triangle.
      !
      if (mynode==0) then
        !
        !      * adjust lnps as to conserve mass exactly.
        !      * correction must be done here, since must apply on "TIME T" ps
        !      * for consistency with "TIME T" press, yet previous ps is
        !      * OVERWRITTEN IN NOUVAL IN MEMORY. IN ADDITION, DON'T WANT TO DO
        !      * correction between filtering and unfiltering.

        ratio = log(real(press(1))*(1./(sqrt(2.)*avgps)))

        psm(1) = psm(1) - cmplx(sqrt(2.)*ratio,0.)
      end if

      if (moist==nc4to8("   Q")) then
        !
        !        * adjust moisture as to eliminate artificial source created in
        !        * "HOLE-FILLING".
        !
        do l=1,levs
          do i=1,la
            mnk = (l-1)*la+i
            esm(mnk) = esm(mnk) * (1.-qsrcratl(l))
          end do
        end do ! loop 515
      end if

      if (itrvar/=nc4to8("SL3D") .and. itrvar/=nc4to8("SLQB")) then
        !
        !        * adjust tracer as to eliminate artificial source created in
        !        * "HOLE-FILLING".
        !
        do na=1,ntrspec
          n=indxa(na)
          if (itrvar==nc4to8("   Q") .or. &
              (itrvar==nc4to8("QHYB") .and. xref(n)==0.) ) then
            do l=1,ilev
              do i=1,la
                mnk = (l-1)*la+i
                tracm(mnk,na) = tracm(mnk,na) * (1.-xsrcratl(l,n))
              end do
            end do

          end if
        end do
      end if

      !     * apply time filter in two parts:
      !     * X (T+1) BECOMES X' (T+1) IN ARRAYS X AND
      !     * X'(T) BECOMES X''(T) IN ARRAYS XMA.

      if (ifdiff/=1) then
        call tfiltre (p,c,t,es,ps, pm ,cm ,tm ,esm ,psm , &
                          fp,fc,ft,fs,fps, ilev,levspec,la, ltf2)
        if (ltf2)   call tf2(trac,tracm,fx,la*ilev*ntrspec)
        call tf1(trac,tracm,fx,la*ilev*ntrspec)
        ltf2=.true.
      end if
      !
      !     * WRITE-OUT PARTLY FILTERED NEW FIELDS, X'.
      !
      call sptemp(+1,p,  c,  t,  es,  ps,  trac, &
                      pmb,cmb,tmb,esmb,psmb,tracmb, &
                      itrspec,ntrspec,ilev,levspec,la)

      !     * RESTORE X FROM PARTLY FILTERED FIELD X' IN ARRAYS X.

      if (ifdiff/=1) then
        call ufiltre (p,c,t,es,ps, pm ,cm ,tm ,esm ,psm , &
                          fp,fc,ft,fs,fps, ilev,levspec,la)
        call undotf1(trac,tracm,fx,la*ilev*ntrspec)
      end if

      !     * save invariant fields at first timestep.
      !
      if (kount==kstart) then
        k=0
        do l=1,ignd
          call putgg(dzgpak(1,l),lon1,ilat,khem,npgg,k,nuinv, &
                         nc4to8(" DZG"),lg(l),gll,wrks)
        end do
        !
        do l=1,ignd
          call putgg(porgpak(1,l),lon1,ilat,khem,npgg,k,nuinv, &
                         nc4to8("PORG"),lg(l),gll,wrks)
        end do
        !
        do l=1,ignd
          call putgg(fcappak(1,l),lon1,ilat,khem,npgg,k,nuinv, &
                         nc4to8("FCAP"),lg(l),gll,wrks)
        end do
      end if
      !
      !     * increment kount,ndays and nsecs.
      !
      dt     = delt
      ifdiff = 0
      k      = kount
      !
      !     * set flag before kount is incremented so that the extra gwd qts
      !     * are saved at same timesteps as spectral fields.
      !
      kount_inst_extragwd = kount
      lsinst_extragwd = lsgg
      !
      !
      !     * save previous value of "IYMDH" for use in saving
      !     * accumulated fields at end of a day in "YYMMDD24"
      !     * format if running with "ISAVDTS".
      !     * this is also used generally for ctem output and restart data.
      !
      imdho=imdh
      call gcmtym2x(iday,kount,ndays,nsecs,kfinal,ktotal, &
                        delt,incd,lday,sec2)
      !
      !     * save accumulated fields if requested.
      !     * first call saving settings routine again to ensure proper
      !     * logical :: switches set for these fields.
      !
      call saving9(iscosp)
      !
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postphs = timer(date_time)
      w1_saveacc = w2_postphs
      wc_postphs = wc_postphs + (w2_postphs - w1_postphs)
#endif
      if (lsday .and. mynode == 0) then
        !
        !       * write ghg constants to history file.
        !       * use gll temporary workspace.
        !
        call setlab(ibuf,nc4to8("GRID"),kount,nc4to8("XXXX"),0,1,1,10,1)
#ifndef carbon
        ibuf(3)=nc4to8(" CO2")
        gll(1)=co2_ppm
        call putfld2(nupr,gll,ibuf,ngll)
#endif
        !
        ibuf(3)=nc4to8(" CH4")
        gll(1)=ch4_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3)=nc4to8(" N2O")
        gll(1)=n2o_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3)=nc4to8(" F11")
        gll(1)=f11_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3)=nc4to8(" F12")
        gll(1)=f12_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3)=nc4to8("F113")
        gll(1)=f113_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3)=nc4to8("F114")
        gll(1)=f114_ppm
        call putfld2(nupr,gll,ibuf,ngll)
      end if

#if defined (dynrhs)
      if (lssp) then
!
!     * save dynamics tendencies.
!
      call putdtnd(nupr,ptd,ctd,ttd,estd, &
              kount,la,lrlmt,ilev,levs,ls,lh, &
              lsrtotal,latotal,lmtotal,gll)
      end if
#endif

      call saveacc6(imdh, imdho, iyear, ijpak, khem, lon1, gll, isavdts,      &
                    kount, kount_inst_extragwd, lsinst_extragwd, cf_sites_flag)

#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_saveacc = timer(date_time)
      wc_saveacc = wc_saveacc + (w2_saveacc - w1_saveacc)
#endif
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
!     * calculate correction to lowest level co2 based on
!     * global mean (from spectral (0,0) coefficient, relative
!     * to specified lowest level input (both having been
!     * accumulated over coupling frequency).
!     * first store previous timestep value into "__P" variable.
!     * (this will be used in the next timestep).
!
      offset_co2_mmr_lowlevp = offset_co2_mmr_lowlev
      offset_co2_mmr_lowlev  = co2_mmr_lowlev - txlco2
#endif
#endif

      !=================================================
      ! Check if we reached the end of a coupling cycle
      !=================================================
      ! - If reached the end of a coupling cycle allow the full icount loop
      !   to continue, else we jump back to 200 continue
      if (kount<ktotal) goto 200
      !----------------------------------------------------------------------
      !     * section 6 - save restart information.
      !                   end of time step loop.
      !
      !
#ifdef with_COUPLED_
#if defined agcm_river_routing
!
!     * get model water budget fields required for input on full grid.
!
      call ctem_mpi_putfld(rof, rofpal, lon1,ilat,nlat,gll)
      call ctem_mpi_putfld(rofo,rofopal,lon1,ilat,nlat,gll)
      call ctem_mpi_putfld(flnd,flndpak,lon1,ilat,nlat,gll)
      call ctem_mpi_putfld(flku,flkupak,lon1,ilat,nlat,gll)
!-----------------------------------------------------------------------
!     * river routing scheme.
!     * note: although lon1 is passed in, calculations only
!     *       go from 1->lonsl, so must add cyclic longitude
!     *       explicitly afterward on output files !
!
      if (mynode==0) then
        call river_routing(rivogrd,foulgrd,rvelgrd, &
                      ygwsgrd,yswsgrd,yswogrd, &
                      yswigrd,ydepgrd,ygwogrd, &
                      rof,rofo,flnd,flku, &
                      slope,width,length,direction,gw_delay, &
                      lat1x,lon1x,lat2x,lon2x,lat3x,lon3x, &
                      lat4x,lon4x,lat5x,lon5x,lat6x,lon6x, &
                      lat7x,lon7x,gc, &
                      delt,isbeg,lonsl,lon1,nlat)
!
!       * enforce cyclic conditions on river_routing variables.
!
        do j = 1, nlat
          rivogrd(lon1,j) = rivogrd(1,j)
          foulgrd(lon1,j) = foulgrd(1,j)
          rvelgrd(lon1,j) = rvelgrd(1,j)
          ygwogrd(lon1,j) = ygwogrd(1,j)
          ygwsgrd(lon1,j) = ygwsgrd(1,j)
          yswogrd(lon1,j) = yswogrd(1,j)
          yswsgrd(lon1,j) = yswsgrd(1,j)
          yswigrd(lon1,j) = yswigrd(1,j)
          ydepgrd(lon1,j) = ydepgrd(1,j)
        end do
!
!       * save to model output and zero out.
!
        call setlab(ibuf,nc4to8("GRID"),kount,-1,1,lonsl+1,nlat,10,0)

        ibuf(3) = nc4to8("RIVO")
        call putfld2(nupr,rivogrd,ibuf,ip0f)

        ibuf(3) = nc4to8("FOUL")
        call putfld2(nupr,foulgrd,ibuf,ip0f)

        ibuf(3) = nc4to8("RVEL")
        call putfld2(nupr,rvelgrd,ibuf,ip0f)
!
        foulgrd=0.
        rvelgrd=0.
      end if
#endif
!
!     * scale bwgopal to conserve total water with lakes.
!     * produce total bwg from the various components.
!
      do ij=1,lonsl*ilat
        bwgopal(ij) = bwgopal(ij)-(bwgkt/qfsot)*qfsopal(ij)
        bwgpal (ij) = flndpak(ij)      *bwglpal(ij) + &
                 farepat(ij,iulak)*bwgkpal(ij) + &
                 farepat(ij,iowat)*bwgopal(ij) + &
                 farepat(ij,iosic)*bwgipal(ij)
      end do

      bwgkpal=0.
      bwglpal=0.
      qfsopal=0.
!
!     * if a coupled ocean is included, save required fields to
!     * coupler. reset accumulated flux fields to zero.
!     * also save flux fields on history files.
!
      k=kount
      call putgg(bwgpal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8(" BWG"),1,gll,wrks)
      call putgg(ufspal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("OUFS"),1,gll,wrks)
      call putgg(vfspal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("OVFS"),1,gll,wrks)
      call putgg(ufsipal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("UFSI"),1,gll,wrks)
      call putgg(vfsipal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("VFSI"),1,gll,wrks)
      call putgg(ufsopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("UFSO"),1,gll,wrks)
      call putgg(vfsopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("VFSO"),1,gll,wrks)
      call putgg(begipal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("BEGI"),1,gll,wrks)
      call putgg(begopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("BEGO"),1,gll,wrks)
      call putgg(bwgipal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("BWGI"),1,gll,wrks)
      call putgg(bwgopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("BWGO"),1,gll,wrks)
      call putgg(rofpal, lon1,ilat,khem,npgg,k,nupr, &
              nc4to8(" RFL"),1,gll,wrks)
      call putgg(rofopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("RFOL"),1,gll,wrks)
      call putgg(fsgipal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("FSGI"),1,gll,wrks)
      call putgg(fsgopal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("FSGO"),1,gll,wrks)
      call putgg(ofsgpal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("OFSG"),1,gll,wrks)
      call putgg(hseapal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("HSEA"),1,gll,wrks)
      call putgg(rainspal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("ORAI"),1,gll,wrks)
      call putgg(snowspal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("OSNO"),1,gll,wrks)
      call putgg(pmslpal,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("PSLL"),1,gll,wrks)
      call putgg(swapal ,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("SWAL"),1,gll,wrks)
      call putgg(slimpal ,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("SLIM"),1,gll,wrks)
      call putgg(slimplw ,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("SPLW"),1,gll,wrks)
      call putgg(slimplh ,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("SPLH"),1,gll,wrks)
      call putgg(slimpsh ,lon1,ilat,khem,npgg,k,nupr, &
              nc4to8("SPSH"),1,gll,wrks)
      do m=1,im
        call putgg(gtpax(1,m) ,lon1,ilat,khem,npgg,k,nupr, &
                nc4to8(" GTX"),lswt(m),gll,wrks)
      end do
      !--- done in coupler_out --- gtpax=0.
!
      do n=1,ntrac
         call name2(nam,'XL',n)
         call putgg(xsrfpal(1,n),lon1,ilat,khem,npgg,k,nupr, &
                 nam,1,gll,wrks)
      end do
!
!     * zero out rofpal. it is the only field accumulated over isbeg
!     * that is not passed into coupler_out and zeroed there. that is
!     * because it is used for river_routing only.
!
      rofpal=0.

#if defined relax
!
!     * ocean nudging tendencies
!
      call relax_tnd_write(tnd_sbeg, tnd_sbei, tnd_sbes, tnd_tbeg, tnd_tbei, tnd_tbes, &
                           tnc_sbeg, tnc_sbei, tnc_sbes, tnc_tbeg, tnc_tbei, tnc_tbes, &
                           obs_sic, obs_sicn, obs_sst, ijpak, kount, khem, gll)
#endif
!
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w1_wcoup   = timer(date_time)
      end if
#endif
!
      call cpu_time(secm3)
      if (mynode==0) then
        write(6,6013) kount,(secm3-secm2)*1000.
      end if
#if defined use_canam_32bit
      call coupler_out(   real(ufspal,kind=8),real(vfspal,kind=8),real(ufsopal,kind=8), &
                          real(vfsopal,kind=8),real(ufsipal,kind=8),real(vfsipal,kind=8), &
                          real(rofopal,kind=8), &
                          real(rivogrd,kind=8), &
                          real(gtpat(:,iowat),kind=8),real(sicpak,kind=8), &
                          real(sicnpak,kind=8),real(snopat(:,iosic),kind=8), &
                          real(ofsgpal,kind=8), &
                          real(fsgopal,kind=8),real(fsgipal,kind=8),real(pmslpal,kind=8), &
                          real(swapal,kind=8),real(xsrfpal(:,ico2),kind=8),real(slimpal,kind=8), &
                          real(slimplw,kind=8),real(slimpsh,kind=8),real(slimplh,kind=8), &
                          real(gtpax(:,iosic),kind=8), &
                          real(hseapal,kind=8),real(begopal,kind=8),real(begipal,kind=8), &
                          real(rainspal,kind=8),real(snowspal,kind=8),real(bwgopal,kind=8), &
                          real(bwgipal,kind=8), &
                          int(ntrac,kind=8),int(ijpak,kind=8), &
                          int(lon1,kind=8),int(ilat,kind=8),int(nlat,kind=8),mynode, &
                          int(luia,kind=8),int(khem,kind=8),int(npgg,kind=8), &
                          int(k,kind=8),int(ngll,kind=8),int(ico2,kind=8))
#else
      call coupler_out(   ufspal,vfspal,ufsopal,vfsopal,ufsipal,vfsipal, &
                          rofopal,rivogrd, &
                          gtpat(1,iowat),sicpak,sicnpak,snopat(1,iosic),ofsgpal, &
                          fsgopal,fsgipal,pmslpal,swapal,xsrfpal(1,ico2),slimpal, &
                          slimplw,slimpsh,slimplh,gtpax(1,iosic), &
                          hseapal,begopal,begipal,rainspal,snowspal,bwgopal,bwgipal, &
                          ntrac,ijpak,lon1,ilat,nlat,mynode, &
                          luia,khem,npgg,k,ngll,ico2)
#endif
      call cpu_time(secm4)
      if (mynode==0) then
        write(6,6014) kount,(secm4-secm3)*1000
      end if

      kstartc = kstartc + ksteps
      ktotal  = ktotal  + ksteps
!
      if (kstartc /= kfinal) then
         ! kstartc = kfinal occurs at the end of a coupled loop, so we want to
         ! preserve the ktotal and ksteps; the next loop should exit this module
         if (ktotal > kfinal) then
            ! kfinal is not an even multiple of ksteps
            ktotal = kfinal
            ksteps = ktotal - kstart
         end if
      else
         ! kstartc = kfinal  therefore we are at month end
         last_loop = .true.
      end if

      if (mynode == 0) then
!
!       * send time info back to coupler at the end of the loop.
!
        msg(1) = iday
        msg(2) = ndays
        msg(3) = month
        if (last_loop) msg(4) = nc4to8("DONE")
        msg(5) = kstartc
        msg(6) = nint(delt)
        msg(7) = kount
        call setlab(jbuf,nc4to8("DATA"),1,nc4to8(" MSG"),1,8,1,0,1)
        call send_data_rec(msg, cpl_master, "MSG")
      end if
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_wcoup   = timer(date_time)
        wc_wcoup   = wc_wcoup + (w2_wcoup - w1_wcoup)
      end if
#endif

      end do ! icount
999  continue
#endif

      !     * READ-BACK X'(T) INTO ARRAYS X BEFORE WRITING RESTART FILE.

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w1_wrstart = timer(date_time)
      end if
#endif

      call sptemp(-1,p, c, t, es, ps, trac, &
                      pmb,cmb,tmb,esmb,psmb,tracmb, &
                      itrspec,ntrspec,ilev,levspec,la)
      !
!
!     * write out ctem restart.
!
      call restart_ctem(-1, nuts, lev, ibuf, idat, iymd, khem, gll)

      !     * restart data is saved on file nurs before ending job.

      call rstarth(-1, nusp, lev,   ibuf,   idat,  ijpak,                  &
          kount,  lrlmt,   khem,     sg,     sh,                           &
           delt,   iday,   lday,   mday,  mdayt,  ndays,  nsecs,  avgps,   &
           imdh,  iyear,                                                   &
            lay, icoord,  ptoit,  moist, itrvar,                           &
          indxa, indxna,  tracna(1,inp), tracna(1,inm),                    &
          ivtau, with_agcm_river_routing,                                  &
              p,      c,      t,     es,                                   &
             pm,     cm,     tm,    esm,                                   &
             ps,    psm,   phis,   trac,   tracm,                          &
            gll,lsrtotal,                                                  &
        xsrcrat,xsrcrm1,    xpp,    xp0,    xpm, tficxm,                   &
          xsrc0,  xsrcm,  xscl0,  xsclm,   tmin,   xref, xpow, xmin)

      open(newunit=chksum_file_unit, file='agcm.final.state')
      call checksum_dynamic_state(p, c, t, es, ps, &
                                      out_unit = chksum_file_unit)
      close(chksum_file_unit)

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_wrstart = timer(date_time)
        w2_agcm    = w2_wrstart
        wc_wrstart = w2_wrstart - w1_wrstart
        wc_agcm    = w2_agcm    - w1_agcm
      end if
!
!     * print out timings.
!
      if (mynode == 0) then
       write(6,'(1x,''Wall Time in total AGCM timeloop:'',f7.1)') &
                      wc_agcm
       write(6,'(1x,''Wall Time in AGCM energetics:    '',f7.1)') &
                      wc_savener
       write(6,'(1x,''Wall Time in AGCM saveinp:       '',f7.1)') &
                      wc_saveinp
       write(6,'(1x,''Wall Time in AGCM saveacc:       '',f7.1)') &
                      wc_saveacc
       write(6,'(1x,''Wall Time in AGCM restart read:  '',f7.1)') &
                      wc_rrstart
       write(6,'(1x,''Wall Time in AGCM restart write: '',f7.1)') &
                      wc_wrstart
       write(6,'(1x,''Wall Time in AGCM coupler read:  '',f7.1)') &
                      wc_rcoup
       write(6,'(1x,''Wall Time in AGCM coupler write: '',f7.1)') &
                      wc_wcoup
       print *, '0In the following node-specific output, the order is:'
       print *, '0wc_legfd, wc_specfxd, wc_cored, wc_specbxd, wc_legbd, &
 wc_legfp, wc_specfxp, wc_corep, wc_specbxp, wc_legbp, wc_bndforc, &
 wc_linspec, wc_postlin, wc_postdyn, wc_postphs'
      end if
!
!     * redefine pst_phs to remove contribution from energetics.
!
      wc_postphs = wc_postphs - wc_savener
!
      write(6,'(1x,''mynode,Wall Time:'',i3,15f7.1)') mynode, &
         wc_legfd,  wc_specfxd,wc_cored,  wc_specbxd,wc_legbd, &
         wc_legfp,  wc_specfxp,wc_corep,  wc_specbxp,wc_legbp, &
         wc_bndforc,wc_linspec,wc_postlin,wc_postdyn,wc_postphs
#endif
#ifdef with_COUPLED_
        if (mynode==0) then
!
!         * SET THE SWITCH 'G0' IN THE FILE 'Switches' USED TO INDICATE
!         * successful completion of model run (used at the script level)
!         * and close output files.
!
          write(6,6008)
 6008     format('0*** GCM RUN HAS COMPLETED SUCCESSFULLY ***')
          call ofappnd(98,'Switches','FORMATTED',ios)
          write(98,9000) 'g0 0'
 9000     format(a4)
          close (98)
          close (nupr)
          close (nutd)
          close (nuinv)
          close (nutm)
          close (nu3hr)
          close (nusite)
        end if
#endif
      call xit ('GCM', 0)
      !-----------------------------------------------------------------------

      6005 format ('NTRAC,NTRACA = ',2i5)
      6010 format(' ---KOUNT =',i9,' START->COUPLER_IN  SEC= ',f12.4)
      6011 format(' ---KOUNT =',i9,' COUPLER_OUT->IN   MSEC= ',f12.4)
      6012 format(' ---KOUNT =',i9,' IN COUPLER_IN     MSEC= ',f12.4)
      6013 format(' ---KOUNT =',i9,' COUPLER_IN->OUT   MSEC= ',f12.4)
      6014 format(' ---KOUNT =',i9,' IN COUPLER_OUT    MSEC= ',f12.4)
      6015 format (' LA,LR,LM,KTR,LRLMT=',5i6)
      6020 format (' TIM.FILT.(Z,D,T,PS,ES,X)=',1p,6e12.3)
      6021 format (' HOR.DIFU.(Z,D,T,ES,X)=',1p,5e12.3,' S CRIT=',e12.3)
      6026 format (' ',60x,a4,i10,2x,a4,5i6)
      !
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
