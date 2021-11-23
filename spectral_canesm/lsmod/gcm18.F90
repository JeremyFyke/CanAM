#include "cppdef_config.h"
#define with_coupled_
#define with_mpi_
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
      use solvar2
#endif
#if defined radforce
      use rad_force2
#endif
#if defined with_MPI_ || defined with_COUPLED_
      use mpi
#endif
  !--- cpl_agcm contains agcm procedures used when coupled with cancpl
  use cpl_agcm
  !
  ! Formerly common block ITRIND
  use tracers_info_mod, only: itox, itnx, itc9, itbx, itn5, ithx, itn7, itt5, &
                              ithb, itmm, itco, itha, itmh, ithd, itc7, itc4, &
                              itf1, itf2, itf3, itf4, itf5, itf6, itcb, itbf, &
                              itdb, itny, itcy, itcz, itbz, itta, ittb, itx1, &
                              itx2, itx3, ito1, itoo, ito3, itn1, itn2, itn3, &
                              itn4, itc1, itc6, itoc, itc3, itc5, itbr, itbo, &
                              itob, itbc, itbn, itt6, ith0, ithh, ith1, ith2, &
                              itm2, itc2, itbga1, itshno, itsh2o

  use phys_parm_defs, only : pp_rdm_num_pert, switch_gas_chem

  ! The following modules contain gas-phase chemistry procedures and parameters
  ! required when switch_gas_chem=TRUE.
  use chem_params_mod, only : jpnjt1, jpnjt2, jpnalb, jpntpl, jpntsza, &
                              jpntoz, levssad, nlvarc, nchdg, nlso4,   &
                              nsfcem, nvdep, nwflx, zed, &
                              jpidx1, jpidx2, qralb, qo3srat, qo3c, qpref, &
                              qzenang, rjvtab1, rjvtab2
  use read_def_arrays_mod, only : getssad, getsfsa, getemis, getacem

  use em_scenarios_defs, only : irefyra, irefmne, irefyre, irefyro, &
                                irefyrv, irefmnv, ivtau, ioffyrv,   &
                                interp_ghgts
#if defined relax
      use relax_parm_defs
#endif
#ifdef cf_sites
      use cf_sites_defs
#endif
  use agcm_checksum, only : init_agcm_checksum
  use agcm_checksum, only : checksum_dynamic_state

  use tracers_info_mod, only: modl_tracers, ico2, itraflx, itrinit, co2_xsfxcorr
  use tracers_defs_mod, only: sref, spow, smin, qmin, moist, itrvar, &
                              ! tracer correction parameters
                              reset_tracer_at_kount, &
                              reset_tracer_corr, reset_xsfx_corr
  implicit none
  real :: a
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
  real :: ch4_ppm
  real :: co2_ppm
  real :: co2_lowlev_anncycle
  real :: co2_mmr_lowlev
  real :: cpres
  real :: cpresv
  real :: d2b
  real :: day
  real :: daylnt
  real :: db
  real :: delt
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
  real :: f113_ppm
  real :: f114_ppm
  real :: f11_ppm
  real :: f12_ppm
  real :: facg
  real :: fc
  real :: fp
  real :: fps
  real :: fs
  real :: ft
  real :: fvort
  real :: fx
  real :: gmt
  real :: grav
  real :: hs
  real :: hv

  integer :: i
  integer :: ibuf
  integer :: ibuf2
  integer :: icemod
  integer :: iclw
  integer :: icoord
  integer :: icount
  integer :: icsw
  integer :: id
  integer :: idat
  integer :: iday
  integer :: idd
  integer :: idummy
  integer :: ie
  integer :: iepr
  integer :: iexplvol
  integer :: ifax
  integer :: ifaxd
  integer :: ifdiff
  integer :: igwd
  integer :: ihh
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
  integer :: incd
  integer :: inm
  integer :: inode
  integer :: inp
  integer :: intsize
  integer :: inx
  integer :: iocean
  integer :: ioff
  integer :: ioffz
  integer :: ios
  integer :: iosic
  integer :: iother
  integer :: iowat
  integer :: ioztyp4
  integer :: ipio
  integer :: ir
  integer :: irlic
  integer :: irlwt
  integer :: isavdts
  integer :: isavna
  integer :: isbeg
  integer :: iscosp
  integer :: isen
  integer :: isgg
  integer :: ishf
  integer :: ismon
  integer :: isptr
  integer :: israd
  integer :: issp
  integer :: isst
  integer :: istr
  integer :: isulf
  integer :: itrac
  integer :: itrspec
  integer :: iu
  integer :: iulak
  integer :: ix
  integer :: ixd
  integer :: ixp
  integer :: iyear
  integer :: iyearo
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
  integer :: kstart
  integer :: kstartc
  integer :: ksteps
  integer :: ktotal
  integer :: ktr
  integer :: l
  integer :: lay
  integer :: lday
  integer :: len_ie
  integer :: len_ir
  integer :: len_maxd
  integer :: len_maxp
  integer :: lev
  integer :: levspec
  integer :: levsx
  integer :: lh
  integer :: lon1
  integer :: lonslx
  integer :: lr
  integer :: lrec8
  integer :: lrlmt
  integer :: ls
  integer :: lsr
  integer :: lsrtotal
  integer :: ltbs
  integer :: luia
  integer :: luts
  integer :: luxsfx
  integer :: m
  integer :: machine
  integer :: maxc
  integer :: maxlot
  integer :: maxx
  integer :: mday
  integer :: mdayt
  integer :: mdayt1
  integer :: mdaytp
  integer :: mdaytx
  integer :: mdaytx1
  integer :: mindex
  integer :: mm
  integer :: mn
  integer :: mnk
  integer :: mon
  integer :: mon1
  integer :: mon2
  integer :: mon_next
  integer :: monx
  integer :: monx1
  integer :: myrssti
  integer :: n
  integer :: n_iseed
  integer :: na
  integer :: nadim
  integer :: nadv
  integer :: nam
  integer :: nazmth
  integer :: nc4to8
  integer :: ncdim
  integer :: ndays
  integer :: newrun
  integer :: newunit
  integer :: nhar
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
  integer :: npgg
  integer :: nr
  integer :: nsecs
  integer :: ntot
  integer :: ntrspec
  integer :: nu3hr
  integer :: nuch
  integer :: nucteman
  integer :: nuem
  integer :: nugc
  integer :: nugg
  integer :: nugt
  integer :: nuia
  integer :: nuinv
  integer :: nuluc
  integer :: nuox
  integer :: nuoz_chem
  integer :: nuoz_rad
  integer :: nupr
  integer :: nurs
  integer :: nurt
  integer :: nusic
  integer :: nusite
  integer :: nusp
  integer :: nusv
  integer :: nutd
  integer :: nutm
  integer :: nutp
  integer :: nutr
  integer :: nuts
  integer :: nuvt
  integer :: nuxsfx
#if defined relax
  integer :: iorelax_spc        ! spectral p/c/t/es/ps reference
  integer :: iorelax_tspc       ! spectral bias-corrections
  integer :: iorelax_tg1        ! land tg1 reference
  integer :: iorelax_wg1        ! land wg1 reference
  integer :: iorelax_tgrd       ! gridded bias-corrections
  integer :: iorelax_sst        ! sst reference
  integer :: iorelax_sicn       ! sicn reference
  integer :: iorelax_sic        ! sic reference
  integer :: iorelax_sss        ! sss reference
#endif
  real :: ocn_master
  real :: pi
  real :: pii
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
  real :: rgas
  real :: rgasv
  real :: rgoasq
  real :: rgocp
  real :: rhoice
  real :: rhow
  real :: rlim
  real :: rvord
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
  real :: solar_c
  real :: tficq
  real :: tficqm
  real :: tfrez
  real :: tracna
  real :: tref
  real :: trigs
  real :: trigsd
  real :: tw
  real :: twodti
  real :: txlco2
  real :: wlxaccum
  real :: wp0
  real :: wpm
  real :: wpp
  real :: ww
  real :: xsfx
  real :: xsrcratl
  real :: xtvi
  real :: xxref
  integer :: inteflt
  integer :: me32o64
  integer :: chksum_file_unit !<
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
#if defined (agcm_ctem)
!
integer :: iymd ! timestamp to use in output file (yyyymmdd)
#endif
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
  !     * equivilent "LS","LH" arrays for new saved gwd fields.
  !
  real, dimension(ilev) :: lsb !<
  real, dimension(ilev) :: lhb !<
#include "compak12.h"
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
complex :: tfwrk(latotal) !<
!
!     * reanalysis data.
!
complex    :: anl_p(la,ilev,2) !<
complex    :: anl_c(la,ilev,2) !<
complex    :: anl_t(la,ilev,2) !<
complex    :: anl_es(la,levs,2) !<
complex    :: anl_ps(la,2) !<
complex :: tnd_p(rl) !<
complex :: tnd_c(rl) !<
complex :: tnd_t(rl) !<
complex :: tnd_es(rs) !<
complex :: tnd_ps(la) !<
!     * climatological :: spectral tendencies (empirical corrections)
complex    :: anc_p(la,ilev,2) !<
complex    :: anc_c(la,ilev,2) !<
complex    :: anc_t(la,ilev,2) !<
complex    :: anc_es(la,levs,2) !<
complex    :: anc_ps(la,2) !<
complex :: tnc_p(rl) !<
complex :: tnc_c(rl) !<
complex :: tnc_t(rl) !<
complex :: tnc_es(rs) !<
complex :: tnc_ps(la) !<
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
!     interpolated to the time step values
real :: obs_tg1(ip0j) !<
real :: obs_wg1(ip0j) !<
!     tendency first soil level
real :: tnd_tg1(ip0j) !<
real :: tnd_wg1(ip0j) !<
!     climatological :: tendency due to delta tg1 and delta wg1
real :: rec_tg1(ip0j,2) !<
real :: rec_wg1(ip0j,2) !<
real :: tnc_tg1(ip0j) !<
real :: tnc_wg1(ip0j) !<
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
  !     * level information for class, oxidants and ozone.
  !
  integer :: lc(ican+1) !<
  integer, dimension(ignd) :: lg !<
  integer, dimension(levoz) :: lo !<
  integer, dimension(levozc) :: lochem !<
  integer, dimension(levox) :: lx !<
  integer :: lct(ntld*icanp1) !<
  integer :: lgt(ntld*ignd) !<
  integer :: lctem(ntld*ictemp1) !<
  integer :: lctg(ntld*ignd*ican) !<
  integer :: lctemg(ntld*ignd*ictem) !<
  integer, dimension(nbs) :: lsw !<
  integer, dimension(nbl) :: llw !<
  integer :: lswt(im*nbs) !<
  integer :: llwt(im*nbl) !<
  integer, dimension(levwf) :: lf !<
  integer, dimension(levair) :: lair !<
  integer :: ltket(im*ilev)

  ! * Level information for stratospheric aerosols
  integer, dimension(levsa) :: lsa !<
  !
  ! Additional variables related to gas-phase chemistry.
  integer :: nuacftem, nujtab1, nujtab2, nusfcem, nussad, nuso4  !< unit numbers
  integer :: itjtab, jj, ll
  integer, parameter :: dp = kind(1.0d0)
  integer (kind=dp) :: jp1, jp2, jp3, jp4, jp5   !< reference J-table dimensions
  integer, dimension(nlvarc)  :: lace !< Level information for aircraft emissions for gas-phase chemistry
  integer, dimension(levssad) :: lsad !< Level information for stratospheric aerosol surface area

  real, dimension(nlvarc) ::  zgacem
  real, allocatable, dimension(:) :: ssadi, ssadm  !< Work arrays for reading the stratospheric aerosol SAD
  
  logical :: linto3, lpphc
  common /chsw/ linto3, lpphc
  ! End additional gas-phase chemistry variables
  !
  ! * 8 byte variables to hold time in years info used by interpolation
  real*8 :: steps_per_year !<
  real*8 :: steps_this_year !<
  real*8 :: curr_time !<

#if (defined(radforce) || defined(rad_flux_profs))
integer, dimension(levrf) :: lrp !<
#endif
  !
  !
  common /istind/ iulak, irlwt, irlic, iowat, iosic
  !
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
!
!     * common block to hold interpolated lowlevel co2 mmr
!     * value under this option, passed to physics.
!
      real :: offset_co2_mmr_lowlev
      real :: offset_co2_mmr_lowlevp
      common /lowlco2/ offset_co2_mmr_lowlev, &
                  offset_co2_mmr_lowlevp
#endif
#endif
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
#if defined (agcm_ctem)
#include "ctem_time.h"
#endif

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
  !     * common block for absorber mixing ratios
  !     * this is used in the driver to store the mmr value into the
  !     * (0,0) coefficient of spectral co2 for the inverse calculation
  !     * (only) of the carbon cycle.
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
  !
  !     * radiation constants
  !
  real   :: n2o_ppm !<
  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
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
  logical :: gspong !<
  logical :: gnogwds !<
  logical :: gnogwdh !<
  logical :: gnogwdm !<
  logical :: lmam !<
  logical :: lssp !<
  logical :: lsgg !<
  logical :: lsrad !<
  logical :: lsbeg !<
  logical :: lsday !<
  logical :: lstr !<
  logical :: lshf !<
  logical :: lcsw !<
  logical :: lclw !<
  logical :: ls3hr !<
  logical :: lscosp !<
  logical :: lsemon !<
  logical :: lsst !<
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
  data igwd   /1/
  data idiv   /.true./
  data lvect  /.true./
  data envelop/.true./
#if defined (agcm_ctem)
!
integer, dimension(12) :: start_days_of_months !<
      data start_days_of_months /1,32,60,91,121,152,182,213,244,274, &
 305,335/
#endif
#if defined mam

!     * in mam mode gspong=true/false means non-zonal spong on/off
!     * put lmam=.false. with long time step to keep roof drag and
!     * allow longer time step.
!     * "NAZMTH" is the number of azimuths for the hines non-orographic
!     * gwd scheme and "NHAR" is the number of harmonics for the
!     * medvedev-klassen non-orographic gwd scheme.
!
!     * for scinocca non-oro scheme:
!     * ncdim - number of phase speeds used to discretize the spectrum.
!     * nadim - number of azimuthal directions.
!

      data lmam    /.true./
      data gspong  /.true./
      data gnogwds /.true./
      data gnogwdh /.false./
      data gnogwdm /.false./
      data nazmth,nhar /8,15/
      data ncdim,nadim /15,4/
#endif
#ifndef mam

!     * gspong turns on/off old roof drag
!     * and nazmth,nhar,ncdim,nadim are not used.

      data lmam    /.false./
      data gspong  /.true./
      data nazmth,nhar /8,15/
      data ncdim,nadim /15,4/
#endif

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
  !     * parameters for additional pla tracers.
  !
  logical :: kcoagd !<
  logical :: kactd !<
  logical :: krad !<
  logical :: pffrc !<
#if defined use_cosp
integer :: llidar !<
integer :: lradar !<
integer :: llidartemp !<
      common /lvcosp/ llidar(lev_cosp_max), lradar(lev_cosp_max), &
                 llidartemp(temp_cosp_max)
#endif

! gcm18_init.h variables
integer :: ii, nt, ntbs
real :: tzeroc, fveg, sandx, depthx, fwat
!
integer :: isi  !< loop index for PAM options in saveacc6.h and init12.h
integer :: isf  !< loop index for PAM options in zeroacc4.h
integer :: isg  !< loop index for PAM options in saveacc6.h
!
!     * common block to hold switches controlling bit-for-bit for development
!     * testing against CMIP6. A value of unity means use code that should give
!     * bit-for-bit compared to CMIP6 (needs to be verified before testing new code!).
!     * Ultimately, this will be replaced by a namelist, and discarded once a new
!     * development version is ready for prime-time.
!
integer :: ibfb, ibfb_froot, itke, ibfb_tke
common /ibfb0/ ibfb
common /ibfb1/ ibfb_froot
!
!     * common block to hold switch to control whether TKE is active (itke=1) or
!     * not (itke=0).
!
common /ivrt / itke
!
data ibfb,ibfb_froot,itke /1,1,0/
  !
  !     * for random number generation:
  !     * we first prime an array randumb that is nlon*nlat large
  !     * and then put it into the "ISEED" pak array. this is then
  !     * used by the row array to seed the rng in the physics where needed.
  !
  real, dimension(lonsl+1,nlat) :: randumb !<
  integer, dimension(ip0j) :: iseed !<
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
character(len=4) :: var_name !<
! defined as in putggb3 for up to t213 grid
! holds gathered station locations
real, target  , dimension(205120) :: flondpak !<
real, target  , dimension(205120) :: flonupak !<
real, target  , dimension(205120) :: flatdpak !<
real, target  , dimension(205120) :: flatupak !<
#endif
!
! unit numbers for pla/pam
!
#if (defined(pla) && defined(pam))
  integer :: nucoa
  integer :: nuact
  integer :: nurad1
  integer :: nurad2
#endif

! Variables for radiative flux and heating rate profiles and radiative forcing
  integer :: nuscen
  integer :: nrf
  integer :: koff

! Array of tracer control to indicate whether each tracer is advected or not
  integer :: itradv(ntrac)

  integer :: tracers_info_ou   !< tracer info output file unit number
  integer :: modl_dat_iu       !< modl.dat unit number
  !======================================================================

#include "comopen10.h"

  call cpu_time(secm0)
  modl_dat_iu = 5
  open(modl_dat_iu,file='modl.dat')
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
  nuem=0
  nuvt=0
  nutp=0
  !
! * read the aerosol, co2, ghg, ozone, and stratospheric aerosol scenarios namelist

  call init_em_scenarios(modl_dat_iu, mynode)

!
  iexplvol=0
#if defined explvol
      iexplvol=1
!
!     * open the file containing volcanic optical depth values
!
      nuvt=newunit(70)
      open(nuvt,file='VTAU',form='UNFORMATTED')
!
!     * open a file containing tropopause pressure climatology
!
      nutp=newunit(70)
      open(nutp,file='TROPC',form='UNFORMATTED')
#endif
  !
#if defined (agcm_ctem)
!
!     * open the input ctem restart file.
!
      luts=newunit(70)
      open(luts,file='OLDTS',form='UNFORMATTED')
!
!     * open the ctem an file.
!
      nucteman=newunit(70)
      open(nucteman,file='CTEM_AN_FILE',form='UNFORMATTED')
!
!     * open the land-use-change input file.
!
      nuluc=newunit(70)
      open(nuluc,file='LNDCVR18502100',form='UNFORMATTED')
!
!     * assign the output ctem restart file unit number,
!     * for "OUTTS", ie "..._ts".
!
      nuts=newunit(70)
#endif
#if defined agcm_river_routing
!
!     * open the file containing river-routing target info.
!
      nurt=newunit(80)
      open(nurt,file='TARGET',form='UNFORMATTED')
#endif
#if defined carbon
#ifndef specified_co2
!
!     * open the file containing surface anthropogenic emissions values
!
      nuem=newunit(80)
      open(nuem,file='EMCO2S',form='UNFORMATTED')
#endif
#endif

  !
  !     * read/intiialize the site information if necessary
  !
#ifdef cf_sites
      cf_sites_flag=.true.
#else
      cf_sites_flag=.false.
#endif
  call init_cf_sites(mynode,cf_sites_flag)
  !
  ! * Read and initialize the tracer correction information
  !
  inquire(file='PHYS_PARM',exist=ok)
  phys_parm_iu=newunit(0)
  write(6,*) 'GCM18 PHYS_PARM_IU: ', phys_parm_iu
  if (ok) then
    open(phys_parm_iu, file='PHYS_PARM', form='formatted', action='READ')
  end if

  !---------------------------------------------------------------------
  ! * Section 0. Read model controls and initialize constants.
  !              Set buffer units and grid slice dimension sizes.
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
  if (switch_gas_chem) then
  ! * Combine flags for interactive ozone (LINTO3) and heteregeneous chemistry 
  ! * (LPPHC); this may be done differently in future.
    linto3 = .true.
    lpphc  = .true.
  else
    linto3 = .false.
    lpphc  = .false.
  endif
  !
  call ingcm12 (nusp,sg,sh,sec2,kfinal,avgps,levoz,ilev,levs, &
                ntrac,xsrcrat,xsrcrm1, &
                xpp,xp0,xpm,tficxm,xsrc0,xsrcm,xscl0,xsclm)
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
!     * set all relaxation parameters that should be defined in the
!     * relax_parm namelist in the phys_parm file.

      call init_relax_parm(mynode)
!
!     spectral nudging
!
      irx1=1
      irx2=2
!
!     * taui - inverse timescale of nudging in seconds.
!
      taui_p=1./(tauh_p*3600.)
      taui_c=1./(tauh_c*3600.)
      taui_t=1./(tauh_t*3600.)
      taui_es=1./(tauh_es*3600.)
      taui_ps=1./(tauh_ps*3600.)
!
!     * derived quantities:
!
! kchunk - number of time steps in relax segment (iperiod_spc hrs)
! set starting values
      kchunk=iperiod_spc*3600/nint(delt)
      rkchunk=float(kchunk)
      kount_rs=kstart
      kount_re=kstart+kchunk
      if (mynode==0)print *,'kchunk=',kchunk
      if (mynode==0)print *,'kount_rs=',kount_rs
      if (mynode==0)print *,'kount_re=',kount_re

      if (sgdampt_p==1.0) then
        sghalft_p=1.e12
      else
        sghalft_p=(sgfullt_p-sgtop)/sqrt(-log(sgdampt_p)) ! gaussian half width
      end if
      if (sgdampt_c==1.0) then
        sghalft_c=1.e12
      else
        sghalft_c=(sgfullt_c-sgtop)/sqrt(-log(sgdampt_c)) ! gaussian half width
      end if
      if (shdampt_t==1.0) then
        shhalft_t=1.e12
      else
        shhalft_t=(shfullt_t-shtop)/sqrt(-log(shdampt_t)) ! gaussian half width
      end if
      if (shdampt_e==1.0) then
        shhalft_e=1.e12
      else
        shhalft_e=(shfullt_e-shtop)/sqrt(-log(shdampt_e)) ! gaussian half width
      end if

      if (sgdampb_p==1.0) then
        sghalfb_p=1.e12
      else
        sghalfb_p=(sgfullb_p-sgbot)/sqrt(-log(sgdampb_p)) ! gaussian half width
      end if
      if (sgdampb_c==1.0) then
        sghalfb_c=1.e12
      else
        sghalfb_c=(sgfullb_c-sgbot)/sqrt(-log(sgdampb_c)) ! gaussian half width
      end if
      if (shdampb_t==1.0) then
        shhalfb_t=1.e12
      else
        shhalfb_t=(shfullb_t-shbot)/sqrt(-log(shdampb_t)) ! gaussian half width
      end if
      if (shdampb_e==1.0) then
        shhalfb_e=1.e12
      else
        shhalfb_e=(shfullb_e-shbot)/sqrt(-log(shdampb_e)) ! gaussian half width
      end if

      if (ivfp==1) then
! ccc     reduce nudging near the top
         do l=ilev,1,-1
            if (sg(l)<=sgfullt_p.and.sgdampt_p<1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
            else
               fgprof_p(l)=1.
            end if
            if (sg(l)<=sgfullt_c.and.sgdampt_c<1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
            else
               fgprof_c(l)=1.
            end if
            if (sh(l)<=shfullt_t.and.shdampt_t<1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
            else
               fhprof_t(l)=1.
            end if
         end do
         do l=levs,1,-1
            if (sh(l)<=shfullt_e.and.shdampt_e<1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
            else
               fhprof_e(l)=1.
            end if
         end do
      else if (ivfp==2) then
! ccc     reduce nudging near the surface
         do l=ilev,1,-1
            if (sg(l)>=sgfullb_p.and.sgdampb_p<1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
            else
               fgprof_p(l)=1.
            end if
            if (sg(l)>=sgfullb_c.and.sgdampb_c<1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
            else
               fgprof_c(l)=1.
            end if
            if (sh(l)>=shfullb_t.and.shdampb_t<1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
            else
               fhprof_t(l)=1.
            end if
         end do
         do l=levs,1,-1
            if (sh(l)>=shfullb_e.and.shdampb_e<1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
            else
               fhprof_e(l)=1.
            end if
         end do
      else if (ivfp==3) then
! ccc     reduce nudging near the top and near surface
         do l=ilev,1,-1
            if (sg(l)<=sgfullt_p.and.sgdampt_p<1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
            else if (sg(l)>=sgfullb_p.and.sgdampb_p<1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
            else
               fgprof_p(l)=1.
            end if
            if (sg(l)<=sgfullt_c.and.sgdampt_c<1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
            else if (sg(l)>=sgfullb_c.and.sgdampb_c<1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
            else
               fgprof_c(l)=1.
            end if
            if (sh(l)<=shfullt_t.and.shdampt_t<1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
            else if (sh(l)>=shfullb_t.and.shdampb_t<1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
            else
               fhprof_t(l)=1.
            end if
         end do
         do l=levs,1,-1
            if (sh(l)<=shfullt_e.and.shdampt_e<1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
            else if (sh(l)>=shfullb_e.and.shdampb_e<1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
            else
               fhprof_e(l)=1.
            end if
         end do
      else
! ccc     use full nudging at all levels
         do l=ilev,1,-1
            fgprof_p(l)=1.0
            fgprof_c(l)=1.0
            fhprof_t(l)=1.0
         end do
         do l=levs,1,-1
            fhprof_e(l)=1.0
         end do
      end if

!
!     * ocean nudging
!
      taui_sst=1./(tauh_sst*3600.)
      taui_sic=1./(tauh_sic*3600.)
      taui_edge=1./(tauh_edge*3600.)

      irx1_ocn=1
      irx2_ocn=2
!
! kchunk - number of time steps in relax segment
! set starting values
      kchunk_ocn=iperiod_ocn*3600/nint(delt)
      rkchunk_ocn=float(kchunk_ocn)
      kount_rs_ocn=kstart
      kount_re_ocn=kstart+kchunk_ocn

      irx1_ocn_clm=1
      irx2_ocn_clm=2
!
! kchunk - number of time steps in relax segment
! set starting values
      kchunk_ocn_clm=iperiod_ocn_clm*3600/nint(delt)
      rkchunk_ocn_clm=float(kchunk_ocn_clm)
      kount_rs_ocn_clm=kstart
      kount_re_ocn_clm=kstart+kchunk_ocn_clm
      if (mynode==0)print *,'kount_rs_ocn_clm=',kount_rs_ocn_clm
      if (mynode==0)print *,'kount_re_ocn_clm=',kount_re_ocn_clm

!     land nudging

      tnd_tg1=0.                ! initialize tg1
      tnd_wg1=0.                ! initialize wg1

      taui_tg1=1./(tauh_tg1*3600.)
      taui_wg1=1./(tauh_wg1*3600.)

      irx1_lnd=1
      irx2_lnd=2
!
! kchunk - number of time steps in relax segment
! set starting values
      kchunk_lnd=iperiod_lnd*3600/nint(delt)
      rkchunk_lnd=float(kchunk_lnd)
      kount_rs_lnd=kstart
      kount_re_lnd=kstart+kchunk_lnd
      if (mynode==0)print *,'kchunk_lnd=',kchunk_lnd
      if (mynode==0)print *,'kount_rs_lnd=',kount_rs_lnd
      if (mynode==0)print *,'kount_re_lnd=',kount_re_lnd

      irx1_lnd_clm=1
      irx2_lnd_clm=2
!
! kchunk - number of time steps in relax segment
! set starting values
      kchunk_lnd_clm=iperiod_lnd_clm*3600/nint(delt)
      rkchunk_lnd_clm=float(kchunk_lnd_clm)
      kount_rs_lnd_clm=kstart
      kount_re_lnd_clm=kstart+kchunk_lnd_clm
      if (mynode==0)print *,'kchunk_lnd_clm=',kchunk_lnd_clm
      if (mynode==0)print *,'kount_rs_lnd_clm=',kount_rs_lnd_clm
      if (mynode==0)print *,'kount_re_lnd_clm=',kount_re_lnd_clm
!
!     irelax_kount - (1/0) time stamp on forcing data
!                     1 - kount value with offset kount_offset
!                         (perfect model experiments)
!                     0 - iymdh value
      irelax_kount_lnd_clm=0
      kount_offset_lnd_clm=365*86400/nint(delt)
#endif
  !
  ! * Set all of the physical parameters that should be defined in the
  ! * phys_parm namelist in the phys_parm file.
  call init_phys_parm(mynode)
  !
  ! * Definition of Tracers
  !
  ! Create the 'TRACERS_INFO' output file
  if (mynode == 0) then
    tracers_info_ou=newunit(0)
    write(6,*) 'GCM18 TRACERS_INFO_OU: ', tracers_info_ou
    open(tracers_info_ou, file='TRACERS_INFO', form='formatted', action='WRITE')
  else
    tracers_info_ou = -1
  end if
  !
  ! * Define tracers' dynamical reference and minimum values, and arrays
  !   to indicate whether tracer is advected or not ("ITRADV").
  call trinfo(modl_dat_iu, tracers_info_ou, mynode, machine, itradv, &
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
  ! * Define surface tile indices.
  call sfc_tileinfo(modl_dat_iu, mynode)
  !
  ! * Consistency checks for lakes.
  !
  ! 1) There are no lake tiles but one of lake cpp definitions is turned on !
  !
  if (ntlk==0) then
#if defined (cslm)
        call xit('GCM',-35)
#endif
#if defined (flake)
        call xit('GCM',-36)
#endif
  end if
  !
  ! 2) There are lake tiles but neither of the two lake cpp definitions 
  !    is activated !
  !
  if (ntlk/=0) then
#if (! defined cslm && ! defined flake)
        call xit('GCM',-37)
#endif
  end if
  !
  ! 3) There are lake tiles and **both* lake cpp definitions are activated !
  !
  if (ntlk/=0) then
#if defined (cslm)
#if defined (flake)
    call xit('GCM',-38)
#endif
#endif
  end if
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
    print *, '0MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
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

  lrec8       = (lonsl+1)*ilat+8
  ksteps      = ktotal-kstart
  !
  !     * interpolate ghg values to current day.
  !
  steps_per_year=31536000.0/delt
  if (nint(steps_per_year) /= steps_per_year) then
    write(6,*)'GCM: *** ERROR *** There is not an integer ', &
             'number of time steps in 1 year'
    write(6,*)'                        DELT = ',delt
    write(6,*)'              STEPS_PER_YEAR = ',steps_per_year
    call xit('GCM',-1)
  end if
  !
  ! * Define whether running with rcm or not.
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
  if (mod(lmtotal,2)     /=0)                 call xit ('GCM', -15)
  if (mod(lmtotal,nnodex)/=0)                 call xit ('GCM', -16)
  !
  !     * calculate general spectral index information.
  !
  call dimgt2(lsrtotal,lmtotal,lsr,la,lm,mindex)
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
  !     * define variables to be passed to subroutines working with spectral
  !     * moisture variable and/or tracers, to handle both spectral and
  !     * semi-lagrangian cases optimally by bypassing redundant calculatons.
  !
  if (moist==nc4to8("SL3D") .or. moist==nc4to8("SLQB")) then
    levspec=0
  else
    levspec=levs
  end if
  !
  if (ntrac==0 .or. (itrvar==nc4to8("SL3D") .or. &
      itrvar==nc4to8("SLQB"))) then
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
    dt    =delt/2.
    ltf2  =.false.
  else
    dt    =delt
    ltf2  =.true.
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
!    * setup "FOUR" workspace.
!    * for the "M" arrays, these are pointers to the true arrays.
!    * for the "J" arrays, these are allocatable arrays.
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
  !     * get thermodynamic constants.
  !
  call spwcon11(fvort,pii)
  !
  !     * calculate trignometric arrays.
  !     * the "X" variables are working arrays.
  !     * the "A" variables are the re-ordered arrays applicable on the
  !     * complete set of latitudes (for the legendre transform).
  !     * the others apply locally on each node only.

  call gauss  (nlath,slx,wlx,clx,radlx,wocslx)
  !     * need to be able to compute the upper and lower latitude boundaries
  !     * for the gaussian grid.  compute the accumulated weights for the northern
  !     * going from the pole to equator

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
                   slx,wlx,clx,radlx,wocslx,radbxu,radbxd,pii)
  call trigpak(ilslpak,jlpak,wjpak,radjpak,dlonpak,latupak,latdpak, &
                   wl,radl,radbu,radbd,ilat,lonsl,ijpak)
  ! latitudes in degrees rather than radians
  dlatpak = radjpak*r2d

  call trigml4a(nlath,nlat,sla,wla,cla,radla,wocsla, &
                    slx,wlx,clx,radlx,wocslx,pii)

  ! compute the longitude boundaries for each gridbox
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
                   slda,wlda,clda,radlda,wocslda,pii)

  call bascalx (sgb,shb,sg,sh, ilev, lay)
  ptoit = max(ptoit,ptmin)
  if (ptoit>ptmin) alfmod=1.

  call coordab (acg,bcg, ilev,sg ,icoord,ptoit)
  call coordab (ach,bch, ilev,sh ,icoord,ptoit)
  call coordab (ag ,bg , ilev,sgb,icoord,ptoit)
  call coordab (ah ,bh , ilev,shb,icoord,ptoit)
  call coorddb (db ,d2b, bg,bh, ilev)

  call siglab2 (ls,lh,sg,sh,ilev)
  call siglab2 (lsb,lhb,sgb,shb,ilev)
#if defined use_cosp
! if use_vgrid=.true. then grid defined in cosp_sim_driver
! if not need to put "flipped" levels in lh into llidar and lradar
      if (.not. use_vgrid) then
         do ii = 1, ilev
            llidar(ii) = lh(ilev-ii+1)
            lradar(ii) = lh(ilev-ii+1)
         end do
      end if
#endif

  !     * define number of canopy (c) and soil (g) "LEVELS" and assign
  !     * integer :: label values to aid in reading/writing restart file.
  !     * extra canopy level is for "URBAN" special class - the
  !     * lc array is extended to include this.

  call hydlabt (lc,lg,lct,lgt,lctem,lctg,lctemg, &
                    ican,icanp1,ignd,ictem,ictemp1,ntld)
  call radlabt (lsw,llw,lswt,llwt,nbs,nbl,im)
  call tkelabt (ltket,ilev,im)

  !
  !     * define integer :: label values for input ozone to aid in reading/
  !     * writing restart file.
  !
  call ozilab2(lo,levoz,ioztyp)

  !  * now do same for oxidants.
  !  * if oxidants are cmip6 ones on model thermodynamic levels, set lx=lh and
  !  * skip ensuing routine; otherwise call it to set lx to input data
  !  * set pressure levels.
  !    write(6,*)'ioxtyp = ',ioxtyp
      if(ioxtyp == 0) then
         do l=1,ilev
            lx(l)=lh(l)
         enddo
      else
         call oxilab(lx,levox,ioxtyp)
      endif
  !
  !     * define lochem for randel chemistry ozone regardless of
  !     * whether it is being used in physics or not (ie regardless
  !     * of choice for "IOZCHEM" in physics). this is ioztyp=4 and
  !     * has "LEVOZC" levels irrespective of choice for "LEVOZ" which
  !     * applies to radiative ozone.
  !
  ioztyp4=4
  call ozilab2(lochem,levozc,ioztyp4)

  !
  !     * define integer :: label values for stratospheric aerosol to
  !     * aid in reading/writing restart file.
  !
  call strat_aerosol_lab(lsa,levsa,ivtau)

  !
  ! * Define integer :: label values for input emission from wild fire to
  ! * aid in reading/writing restart file.
  call wildflab(lf,levwf)
  !
  ! * Define integer :: label values for input emission from aircraft.
  call airlab(lair,levair)
  !
  if (switch_gas_chem) then
    ! * Define level information for specified stratospheric aerosol SAD.
    do i = 1, levssad
      lsad(i) = i
    enddo

    ! * Define level information for aircraft emissions.
    do k = 1, nlvarc
      lace(k) = int(zed(k))
    enddo
    !
  endif
  !
#if defined rad_flux_profs
!     * call routine to get level values for saving radiative
!     * forcing diagnostic flux arrays.
!
      call radflab(lrp,levrf,ptoit,lh,ilev)
#endif
  !
#if defined radforce
      !--- read radiative forcing parameters from a file
      inquire(file='RF_RTP',exist=found_rf)
      if (found_rf) then
        nuscen=newunit(0)
        open(nuscen,file='RF_RTP',form='FORMATTED')
        read(nuscen,nml=rf_rtp)
        close(nuscen)
      else
        write(6,*)'File RF_RTP is missing.', &
   ' Set parmsub parameter RF_SCENARIO to a valid scenario.'
        call xit('GCM:RF',-2)
      end if

      !--- initialize green house gas time series array ghgts
      if (trim(adjustl(rf_scenario))=='SRESA1B') then
        ghgts(1:5,:) = ghgts_a1b(1:5,:)
      else if (trim(adjustl(rf_scenario))=='SRESA2') then
        ghgts(1:5,:) = ghgts_a2(1:5,:)
      else if (trim(adjustl(rf_scenario))=='SRESB1') then
        ghgts(1:5,:) = ghgts_b1(1:5,:)
      else
        !--- only certain scenarios use ghgts
        ghgts(:,:) = 0.0
      end if

      !--- start_year_r is used to offset kount under scenarios
      !--- sresa1b, sresa2 or sresb1. otherwise it is not used.
      if (start_year_r < -300 .or. start_year_r > 3000) then
        write(6,*)'START_YEAR_R is out of range. ', &
             'START_YEAR_R = ',start_year_r
        call xit('GCM:RF',-3)
      end if

      !---todo--- create a subroutine to set the tropopause height
      !---todo--- index array. this could read from a file or calculate
      !---todo--- tropopause height "on the fly" so that time dependent
      !---todo--- and/or a more realistic tropopause height may be used.

      !--- initialize the tropopause height index array kthpal
      !--- this should be set to the index of the model level that is
      !--- closest to the tropopause. setting kthpal(:)==0 will result
      !--- in instantaneous radiative forcing while any kthpal(:)/=0
      !--- implies adjusted radiative forcing. if trop_idx < 0 then
      !--- the following conditional block will pick a level near 200mb.
      if (trop_idx<0) then
        !--- determine the level index closest to 200 mb
        !--- and use this as the tropopause height
        trop_idx=0
        do i=1,ilev
          if (lh(i)<=200 .and.lh(i+1)>=200) then
            if (abs(lh(i)-200)<abs(200-lh(i+1))) then
              trop_idx=i
            else
              trop_idx=i+1
            end if
            exit
          end if
        end do
        if (trop_idx==0) then
          write(6,*)'CANNOT DETERMINE LEVEL OF TROPOPAUSE'
          call xit('GCM:RF',-4)
        end if
      end if
      kthpal(:) = trop_idx

      if (any(kthpal(:)>0)) then
        rf_adj=.true.
        rf_inst=.false.
      else
        rf_adj=.false.
        rf_inst=.true.
      end if

      if (mynode==0) then
        write(6,*)'======================================'
        write(6,*)'RF_SCENARIO :: ',rf_scenario
        write(6,*)'TROP_IDX    :: ',trop_idx
        write(6,*)'START YEAR  :: ',start_year_r
        write(6,*)'RF_ADJ=',rf_adj,'   RF_INST=',rf_inst
        write(6,*)'======================================'
      end if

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
      isavdts=1
#else
      isavdts=0
#endif

!     * abort if "ibfb" values not {0,1).
!
if( (ibfb_froot.lt.0 .or. ibfb_froot.gt.1) .or. &
    (ibfb_tke  .lt.0 .or. ibfb_tke  .gt.1) )      then
  print *, '0ibfb_froot = ',ibfb_froot
  print *, '0ibfb_tke   = ',ibfb_tke
  call xit('GCM',-20)
endif
  !
  !     * set index values of trana for present and previous time levels.
  !
  inp=1
  inm=2
  !
  !        * abort if not correct number of bands for this model version.
  !
  if (nbs/=4 .or. nbl/=9)        call xit('GCM',-21)
  !
  !        * abort if nbs>ican (lc is used for level index for i/o on
  !        * salb in model).
  !
  if (nbs>ican)                   call xit('GCM',-22)
  !
  !     * obtain hoskins physics filter from file.
  !
  iu=newunit(0)
  open(iu,file='SPFILT',form='UNFORMATTED')
  call getspn (iu,hoskf,gll,latotal,lmtotal,la,lm,lsrtotal, &
                   nc4to8("SPEC"), -1, nc4to8("FILT"),-1, &
                   ok)
  close(iu)
  do i=1,la
    unitf(i)=(1.,0.)
    ! ccc     write(6,*) "i,hoskf,unitf ",i,hoskf(i),unitf(i)
  end do
#include "zeroacc4.h"
  !--------------------------------------------------------------------------
  !     * this block defines all the time-invariant constants for the physics.
  !     * (from here to end of section 0).
  !     * **** also note that the call to "SDET3" operates in the same manner,
  !     *      except that it varies with time !! !! ! ****
  !
  !     * set all of the physical parameters that should be defined in the
  !     * phys_parm namelist in the phys_parm file.

  !     * define level which serves as interface between full l/w radiation
  !     * and more simplified code above ("LEV1").
  !
  call toplw(shb,ptoit,ilev)
  !
  !     * define radiation constants and data here. note that for time-
  !     * varying constants, one can use these as values at kount=0, then
  !     * modify in time at start of section 2, based on values of kount,delt.
  !
  call radcons4
  call ckdsw4
  call ckdlw4
  call datcldop3
  call aeromx3data
#if defined (pla)
#if defined (pfrc)
      inquire(file="PLAFRC",exist=pffrc)
      if ( .not.pffrc) then
        call xit('GCM:PLA',-2)
      end if
      open(nupf,file='PLAFRC',form='UNFORMATTED')
#endif
!
!     * initialize aerosol properties and set up pla calculations.
!
      inquire(file="SSDAT",exist=krad)
      if ( .not.krad) then
        call xit('GCM:PLA',-3)
      end if
      open(nurad1,file='SSDAT')
      call rdconf(nurad1)
      close(nurad1)
#if defined (pam)
      inquire(file="COAGDAT",exist=kcoagd)
      if ( .not.kcoagd) then
        call xit('GCM:PLA',-4)
      end if
      open(nucoa,file='COAGDAT')
      inquire(file="ACTDAT1",exist=kactd)
      if ( .not.kactd) then
        call xit('GCM:PLA',-5)
      end if
      open(nuact,file='ACTDAT1',recl=4000)
      call sdconf(modl_dat_iu,nucoa,mynode)
      call sdpemi
      call scconf
      call cnconf(nuact)
      close(nucoa)
      close(nuact)
#endif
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
      stop "gcm18 (A) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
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
      write(6,*) "gcm18: bad ordering of vertical levels in J-tables"
      write(6,*) "pressure:",  qpref(1),qpref(jpntpl)
      write(6,*) "ozone column", qo3c(1),qo3c(jpntpl)
      stop "gcm18: stopping"
    endif

    do ll = 1, jpntoz
      do kk = 1, jpntsza
        read(nujtab1) ( (rjvtab1(ii,jj,kk,ll),ii=1,jpnjt1), jj=1,jpntpl )
      enddo
    enddo
    if (mynode==0) write(6,*) "gcm18: rjvtab1", rjvtab1(1,2,3,4)

    ! Read in the rates dependent on surface albedo (second table)
    write(6,*) "gcm18: reading albedo-dependent J-table from unit", nujtab2
    read(nujtab2) jp1, jp2, jp3, jp4, jp5
    itjtab = abs(jp1-jpnjt2) + abs(jp2-jpntpl)        &
           + abs(jp3-jpntsza) + abs(jp4-jpntoz) + abs(jp5-jpnalb)
    write(6,*) "gcm18: incoming jtable dimensions:"
    write(6,*) jp1, jp2, jp3, jp4, jp5
    write(6,*) "gcm18: compare to jpntjv, jpntpl, jpntsza, jpntoz, jpnalb:"
    write(6,*) jpnjt2, jpntpl, jpntsza, jpntoz, jpnalb

    if (itjtab /= 0) then
      stop "gcm18 (B) mis-match between J-table dimensions coming from the file and those coming from the model. Stopping."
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
    if (mynode==0) write(6,*) "gcm18: rjvtab2", rjvtab2(1,2,3,4,5)
    !
  endif  ! end conditional on switch_gas_chem
  !
#if defined relax
!
! * pre-calculation for relaxation.
!
  call truncfilt(truncf_p,tfwrk,lm,la,latotal,lmtotal, lsrtotal,ntrunc_p)
  call truncfilt(truncf_c,tfwrk,lm,la,latotal,lmtotal, lsrtotal,ntrunc_c)
  call truncfilt(truncf_t,tfwrk,lm,la,latotal,lmtotal, lsrtotal,ntrunc_t)
  call truncfilt(truncf_es,tfwrk,lm,la,latotal,lmtotal, lsrtotal,ntrunc_es)
  call truncfilt(truncf_ps,tfwrk,lm,la,latotal,lmtotal, lsrtotal,ntrunc_ps)
#endif
  !
  !     * call subroutines that fills look-up table for new gwd and
  !     * define land-surface parameters.
  !
  call gwlooku3
  call hydcon5(delt)

#if defined cf_sites
! gather the boundaries for each gcm gridbox and save it for later use
! to locate points within the gcm.

      call gather_real_field(londpak,lon1,ilat,flondpak)
      call gather_real_field(lonupak,lon1,ilat,flonupak)
      call gather_real_field(latdpak,lon1,ilat,flatdpak)
      call gather_real_field(latupak,lon1,ilat,flatupak)

      if (mynode == 0) then

! locate the stations on the gaussian grid here since will not
! change with time.  for orbit need to compute at each timestep

         invar = 0
         call find_stations(flondpak,flonupak,flatdpak,flatupak, & ! input
 invar, lon1,ilat, &
                       num_sites, cf_site_lon, cf_site_lat, &
                       cf_site_ind)                      ! output
      end if
#endif
  !
#if (defined(use_mcica) || defined(use_cosp))
! jnsc add call to read xcw
      call xcw2_data(idist)
#endif
  iscosp=0
#if defined use_cosp
      iscosp=icsw
      call init_cosp(mynode,ip0j,ilev,nxloc)
#endif
  if (mod(iscosp, icsw)/=0)                   call xit ('GCM', -17)
  !
  !     * consistency check for annual cycle co2 in lowest level cpp directive.
  !
#if defined (specified_anncycle_co2_lowlev)
#if defined (specified_co2)
      write(6,*)'GCM: INCOMPATIBLE DUELING SPECIFIED CO2 !! '
      call xit('GCM',-75)
#endif
      write(6,*)'GCM: FREE-CO2 WITH SPECIFIED ANNUAL CYCLE LOWEST LEVEL'
#endif
  !
  !     * initialize surface albedo parameters
  !     * ksalb = 0...surface albedo is calculated in class_
  !     * ksalb = 1...surface albedo is calculated from a lookup table
  !     * ksalb = 2...surface albedo is calculated from a formula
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
  !     * initialize co2 emission fields so that are defined in case
  !     * we are running with specified_co2. that ensures we can
  !     * save these emissions for all cases.
  !
  eco2pak=0.
  eco2pal=0.
#if defined carbon
#ifndef specified_co2
!
!     * get monthly co2 surface emission values.
!
         if (mynode==0) print *, '0irefyre,irefmne = ',irefyre,irefmne
         call getco2e(eco2pak,eco2pal,lon1,nlat, &
                 irefyre,irefmne,iday,kount,ijpak,nuem,gll)
#endif
#endif

#if defined explvol
vtaupak=0.
vtaupal=0.
!
!     * get monthly volcanic aerosol optical depth values
!
      if (ivtau == 1) then    ! sato-like
         call getvtau(vtaupak,vtaupal,lon1,nlat, &
                 irefyrv,irefmnv,iday,kount,ijpak,nuvt,gll)
      else if (ivtau == 2) then ! ethz
         call get_strat_aerosol_optics(sw_ext_sa_pak, & ! output
                                  sw_ext_sa_pal, &
                                  sw_ssa_sa_pak, &
                                  sw_ssa_sa_pal, &
                                  sw_g_sa_pak, &
                                  sw_g_sa_pal, &
                                  lw_ext_sa_pak, &
                                  lw_ext_sa_pal, &
                                  lw_ssa_sa_pak, &
                                  lw_ssa_sa_pal, &
                                  lw_g_sa_pak, &
                                  lw_g_sa_pal, &
                                  w055_ext_sa_pak, &
                                  w055_ext_sa_pal, &
                                  w110_ext_sa_pak, &
                                  w110_ext_sa_pal, &
                                  pressure_sa_pak, &
                                  pressure_sa_pal, &
                                  incd, & ! input
                                  kount, &
                                  irefyrv, &
                                  irefmnv, &
                                  ioffyrv, &
                                  iday, &
                                  ilat, &
                                  nuvt, &
                                  ijpakz, &
                                  nlat, &
                                  lonsz, &
                                  levsa, &
                                  nbs, &
                                  nbl)
      end if

!
!         * initialize tropopause pressure climatology
!         * troppal gets jan average values
!         * troppak gets dec average values
!
      call getggbx(troppal,nc4to8("TROP"),nutp,lon1,nlat,1,1,gll)
      call getggbx(troppak,nc4to8("TROP"),nutp,lon1,nlat,12,1,gll)
      rewind nutp
#endif
  !
  call init_ghg_scenario2(mynode)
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
      call mamrad_init3(xvf, pvf, o2vf, cn2vf, ovf, amuvf, &
                   cpvf, gvf, co2vf, &
                   effh, effsrc, to2, effo2nir, &
                   x1chem, x2chem, dxchem, wchem, k1chem, &
                   wwvs2, wwvs3, wco2s, wco2st, &
                   wwvl3, wch4l, wo3l, k1co2s, k2co2s, &
                   pdr, pcd, idr, icd, &
                   sg,ptoit,co2_ppm,ilev)
#endif
#if defined with_solvar

!.........read time series for variability of solar contstant
!         there is one time series for each radiation band

          inquire(file='SOLVAR',exist=found)
          if (found) then
            nusv=newunit(70)
            open(nusv,file='SOLVAR',form='UNFORMATTED')
          else
            write(6,*)'FILE SOLVAR IS MISSING.'
            call xit('GCM:SOLV',-1)
          end if

          do i=1,9
            write(sv_ib3,'(A,I2.2)')'B1',i
            sv_wrk(:) = 0.0
            call getfld2(nusv,sv_wrk,nc4to8("TIME"),-1, &
                    nc4to8(sv_ib3(1:4)),-1,ibuf,2*sv_nts_max,ok)
            if (.not.ok) call xit('GCM:SOLV',-2)
            if (ibuf(5)>sv_nts_max) then
              write(6,*) &
         'INCREASE THE VALUE OF SV_NTS_MAX IN MODULE SOLVAR', &
         ' TO AT LEAST ',ibuf(5)
              call xit('GCM:SOLV',-3)
            end if
            sv_ibuf2=ibuf(2)
            sv_ibuf7=ibuf(7)
            solvts(i,2:ibuf(5)+1) = sv_wrk(1:ibuf(5))
            solvts(i,1) = solvts(i,2)
            solvts(i,ibuf(5)+2) = solvts(i,ibuf(5)+1)
          end do

          sv_wrk(:) = 0.0
          call getfld2(nusv,sv_wrk,nc4to8("TIME"),-1,nc4to8("BND2"), &
                  -1,ibuf,2*sv_nts_max,ok)
          if (.not.ok) call xit('GCM:SOLV',-4)
          solvts(10,2:ibuf(5)+1) = sv_wrk(1:ibuf(5))
          solvts(10,1) = solvts(10,2)
          solvts(10,ibuf(5)+2) = solvts(10,ibuf(5)+1)

          sv_wrk(:) = 0.0
          call getfld2(nusv,sv_wrk,nc4to8("TIME"),-1,nc4to8("BND3"), &
                  -1,ibuf,2*sv_nts_max,ok)
          if (.not.ok) call xit('GCM:SOLV',-5)
          solvts(11,2:ibuf(5)+1) = sv_wrk(1:ibuf(5))
          solvts(11,1) = solvts(11,2)
          solvts(11,ibuf(5)+2) = solvts(11,ibuf(5)+1)

          sv_wrk(:) = 0.0
          call getfld2(nusv,sv_wrk,nc4to8("TIME"),-1,nc4to8("BND4"), &
                  -1,ibuf,2*sv_nts_max,ok)
          if (.not.ok) call xit('GCM:SOLV',-6)
          solvts(12,2:ibuf(5)+1) = sv_wrk(1:ibuf(5))
          solvts(12,1) = solvts(12,2)
          solvts(12,ibuf(5)+2) = solvts(12,ibuf(5)+1)
          close(nusv)

          !--- the starting yyyymm of the time series is encoded in ibuf(2)
          sv_start_year=ibuf(2)/100
          sv_start_month=ibuf(2)-100*sv_start_year
          !--- the stopping yyyymm of the time series is encoded in ibuf(7)
          sv_stop_year=ibuf(7)/100
          sv_stop_month=ibuf(7)-100*sv_stop_year

          !--- fill an array with times corresponding to values in solvts
          !--- these times are in seconds since 00h, jan 1 of sv_start_year
          !--- the first element of solvtimes will be 0. the second element
          !--- will be the starting mid month of the time series. this is done
          !--- so that interpolation between 00h, jan 1 of sv_start_year and
          !--- the first mid month value of the time series is valid.
          solvtimes(:)=0.0
          sv_nts=1
          solvtimes(1)=0.0
          do i=sv_start_year,sv_stop_year
            mon1=1
            mon2=12
            if (i==sv_start_year) mon1=sv_start_month
            if (i==sv_stop_year)  mon2=sv_stop_month
            do j=mon1,mon2
              sv_days=sv_mm_days(j) + (i-sv_start_year)*365
              sv_nts=sv_nts+1
              if (sv_nts>sv_nts_max) then
                write(6,*) &
           'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
                call xit('GCM:SOLV',-7)
              end if
              solvtimes(sv_nts) = 86400.0*sv_days
            end do
          end do

          !--- add an end point to the solvtimes array that correponds to
          !--- 24h, dec 31 of sv_stop_year. this is done so that interpolation
          !--- between that last mid month value of the time series and the end
          !--- of sv_stop_year is valid.
          sv_nts=sv_nts+1
          if (sv_nts>sv_nts_max) then
            write(6,*)'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
            call xit('GCM:SOLV',-8)
          end if
          solvtimes(sv_nts) = solvtimes(sv_nts-1) + &
                          86400.0*(365.0-sv_mm_days(sv_stop_month))
#endif
#if defined relax
      if (mynode==0)print *,'kount_rs=',kount_rs
      call tstamp(kount_rs,delt,iyr0,imn0,idy0,ihr0,iymdh0_spc)
      if (mynode==0)print *,'iymdh0_spc1=',iymdh0_spc

      if (relax_spc==1) then
!     get the reanalysis data at this time.
      call getspn(iorelax_spc,anl_ps(1,irx1),gll,latotal,lmtotal, &
      la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
      nc4to8("LNSP"),-1,ok)
      if (.not.ok)  call xit('GETANAL',-1)
      do l=1,ilev
         call getspn(iorelax_spc,anl_t(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("TEMP"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-2)
      end do
      do l=1,ilev
         call getspn(iorelax_spc,anl_p(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("VORT"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-3)
         call getspn(iorelax_spc,anl_c(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8(" DIV"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-4)
      end do
      do l=1,ilev
         call getspn(iorelax_spc,anl_es(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("  ES"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-5)
      end do
      end if ! relax_spc

      if (relax_spc_bc==1) then
!     get tendency climatologies at this time
      iymdh0_spc_clm=mod(iymdh0_spc,1000000)+1971000000
      if (mynode==0)print *,'iymdh0_spc_clm1=',iymdh0_spc_clm
      call getspn(iorelax_tspc,anc_ps(1,irx1),gll,latotal,lmtotal, &
      la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
      nc4to8("LNSP"),-1,ok)
      if (.not.ok)  call xit('GETCLIM',-1)
      do l=1,ilev
         call getspn(iorelax_tspc,anc_t(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("TEMP"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-2)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc,anc_p(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("VORT"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-3)
         call getspn(iorelax_tspc,anc_c(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8(" DIV"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-4)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc,anc_es(1,l,irx1),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("  ES"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-5)
      end do
      end if ! relax_spc_bc

      if (mynode==0)print *,'kount_re=',kount_re
      call tstamp(kount_re,delt,iyr0,imn0,idy0,ihr0,iymdh0_spc)
      if (mynode==0)print *,'iymdh0_spc2=',iymdh0_spc

      if (relax_spc==1) then
!     get the reanalysis data at this time.
      call getspn(iorelax_spc,anl_ps(1,irx2),gll,latotal,lmtotal, &
      la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
      nc4to8("LNSP"),-1,ok)
      if (.not.ok)  call xit('GETANAL',-1)
      do l=1,ilev
         call getspn(iorelax_spc,anl_t(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("TEMP"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-6)
      end do
      do l=1,ilev
         call getspn(iorelax_spc,anl_p(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("VORT"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-7)
         call getspn(iorelax_spc,anl_c(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8(" DIV"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-8)
      end do
      do l=1,ilev
         call getspn(iorelax_spc,anl_es(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc, &
         nc4to8("  ES"),-1,ok)
         if (.not.ok)  call xit('GETANAL',-9)
      end do
      end if ! relax_spc

      if (relax_spc_bc==1) then
!     get tendency climatologies at this time
      iymdh0_spc_clm=mod(iymdh0_spc,1000000)+1971000000
      if (mynode==0)print *,'iymdh0_spc_clm2=',iymdh0_spc_clm
      call getspn(iorelax_tspc,anc_ps(1,irx2),gll,latotal,lmtotal, &
      la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
      nc4to8("LNSP"),-1,ok)
      if (.not.ok)  call xit('GETCLIM',-1)
      do l=1,ilev
         call getspn(iorelax_tspc,anc_t(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("TEMP"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-6)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc,anc_p(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("VORT"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-7)
         call getspn(iorelax_tspc,anc_c(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8(" DIV"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-8)
      end do
      do l=1,ilev
         call getspn(iorelax_tspc,anc_es(1,l,irx2),gll,latotal,lmtotal, &
         la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_spc_clm, &
         nc4to8("  ES"),-1,ok)
         if (.not.ok)  call xit('GETCLIM',-9)
      end do
      end if ! relax_spc_bc

!     read first time step (ocean)
      call tstamp(kount_rs_ocn,delt,iyr0,imn0,idy0,ihr0,iymdh0_ocn)

      if (relax_ocn==1) then
!     get the reference data at this time.
        if (mynode==0)print *,'read SST1',iymdh0_ocn
        call getggbx(ref_sst(1,irx1_ocn),nc4to8(" SST"), &
        -iorelax_sst,lonsl+1,nlat,iymdh0_ocn,-1,gll)
!     use 1958-1962 climatology for years before 1958 (labeled as year 1957)
        if (iyr0<1958) then
          iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
        else
          iymdh0_ocn_sicn=iymdh0_ocn
        end if

        if (mynode==0)print *,'read SICN1',iymdh0_ocn_sicn
        call getggbx(ref_sicn(1,irx1_ocn),nc4to8("SICN"), &
        -iorelax_sicn,lonsl+1,nlat,iymdh0_ocn_sicn,-1,gll)
!     re-use year 1948 for earlier years
        if (iyr0<1948) then
          iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
        else
          iymdh0_ocn_sic=iymdh0_ocn/100
        end if
        if (mynode==0)print *,'read SIC1',iymdh0_ocn_sic
        call getggbx(ref_sic(1,irx1_ocn),nc4to8(" SIC"), &
        -iorelax_sic,lonsl+1,nlat,iymdh0_ocn_sic,-1,gll)
      end if ! relax_ocn

!     read second time step (ocean)
      call tstamp(kount_re_ocn,delt, &
             iyr0,imn0,idy0,ihr0,iymdh0_ocn)

      if (relax_ocn==1) then
!     get the reference data at this time.
        if (mynode==0)print *,'read SST2',iymdh0_ocn
        call getggbx(ref_sst(1,irx2_ocn),nc4to8(" SST"), &
        -iorelax_sst,lonsl+1,nlat,iymdh0_ocn,-1,gll)
!     use 1958-1962 climatology for years before 1958 (labeled as year 1957)
        if (iyr0<1958) then
          iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
        else
          iymdh0_ocn_sicn=iymdh0_ocn
        end if

        if (mynode==0)print *,'read SICN2',iymdh0_ocn_sicn
        call getggbx(ref_sicn(1,irx2_ocn),nc4to8("SICN"), &
        -iorelax_sicn,lonsl+1,nlat,iymdh0_ocn_sicn,-1,gll)
!     re-use year 1948 for earlier years
        if (iyr0<1948) then
          iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
        else
          iymdh0_ocn_sic=iymdh0_ocn/100
        end if
        if (mynode==0)print *,'read SIC2',iymdh0_ocn_sic
        call getggbx(ref_sic(1,irx2_ocn),nc4to8(" SIC"), &
        -iorelax_sic,lonsl+1,nlat,iymdh0_ocn_sic,-1,gll)
      end if ! relax_ocn

!     read first time step (ocean b-c)
      call tstamp(kount_rs_ocn_clm,delt, &
             iyr0,imn0,idy0,ihr0,iymdh0_ocn_clm)
      iymdh0_ocn_clm=mod(iymdh0_ocn_clm,1000000)+1971000000
      if (mynode==0)print *,'iymdh0_ocn_clm1=',iymdh0_ocn_clm

      if (relax_ocn_bc==1) then
!     read climatological :: tendencies
        if (mynode==0)print *,'read TBEG1',iymdh0_ocn_clm
        call getggbx(tnc_tbeg,nc4to8("TBEG"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
        call getggbx(tnc_tbei,nc4to8("TBEI"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
        call getggbx(tnc_tbes,nc4to8("TBES"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
        call getggbx(tnc_sbeg,nc4to8("SBEG"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
        call getggbx(tnc_sbei,nc4to8("SBEI"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
        call getggbx(tnc_sbes,nc4to8("SBES"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
      end if ! relax_ocn_bc

!     read first time step (land)
      call tstamp(kount_rs_lnd,delt,iyr0,imn0,idy0,ihr0,iymdh0_lnd)
      iymdh0_lnd=iyr0*10000+imn0*100+idy0
      if (mynode==0)print *,'iymdh0_lnd1=',iymdh0_lnd

      if (relax_tg1==1) then
        if (iyr0>=1958) then
!     soit data are available only from 1958...
          if (mynode==0)print *,'read SOIT',iymdh0_lnd
          call getggbx(ref_tg1(1,irx1_lnd),nc4to8("SOIT"), &
          -iorelax_tg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
        else
          if (mynode==0)print *,'set SOIT=1e38'
          do i=1,ip0j
            ref_tg1(i,irx1_lnd)=1e38
          end do
        end if
      end if ! relax_tg1

      if (relax_wg1==1) then
        if (iyr0>=1958) then
!     soim data are available only from 1958...
          if (mynode==0)print *,'read SOIM',iymdh0_lnd
          call getggbx(ref_wg1(1,irx1_lnd),nc4to8("SOIM"), &
          -iorelax_wg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
        else
          if (mynode==0)print *,'set SOIM=1e38'
          do i=1,ip0j
            ref_wg1(i,irx1_lnd)=1e38
          end do
        end if
      end if ! relax_wg1

!     read second time step (land)
      call tstamp(kount_re_lnd,delt,iyr0,imn0,idy0,ihr0,iymdh0_lnd)
      iymdh0_lnd=iyr0*10000+imn0*100+idy0
      if (mynode==0)print *,'iymdh0_lnd2=',iymdh0_lnd

      if (relax_tg1==1) then
        if (iyr0>=1958) then
!     soit data are available only from 1958...
          if (mynode==0)print *,'read SOIT',iymdh0_lnd
          call getggbx(ref_tg1(1,irx2_lnd),nc4to8("SOIT"), &
          -iorelax_tg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
        else
          if (mynode==0)print *,'set SOIT=1e38'
          do i=1,ip0j
            ref_tg1(i,irx2_lnd)=1e38
          end do
        end if
      end if ! relax_tg1

      if (relax_wg1==1) then
        if (iyr0>=1958) then
!     soim data are available only from 1958...
          if (mynode==0)print *,'read SOIM',iymdh0_lnd
          call getggbx(ref_wg1(1,irx2_lnd),nc4to8("SOIM"), &
          -iorelax_wg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
        else
          if (mynode==0)print *,'set SOIM=1e38'
          do i=1,ip0j
            ref_wg1(i,irx2_lnd)=1e38
          end do
        end if
      end if ! relax_wg1

!     read first time step (land b-c)
      call tstamp(kount_rs_lnd_clm,delt, &
      iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
      iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
      if (mynode==0)print *,'iymdh0_lnd_clm1=',iymdh0_lnd_clm

      if (relax_tg1_bc==1) then
        if (mynode==0)print *,'iymdh0_lnd_clm1 TTG1=',iymdh0_lnd_clm
        call getggbx(rec_tg1(1,irx1_lnd_clm),nc4to8("TTG1"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
      end if ! relax_tg1_bc

      if (relax_wg1_bc==1) then
        if (mynode==0)print *,'iymdh0_lnd_clm1 TWG1=',iymdh0_lnd_clm
        call getggbx(rec_wg1(1,irx1_lnd_clm),nc4to8("TWG1"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
      end if ! relax_wg1_bc

!     read second time step (land b-c)
      call tstamp(kount_re_lnd_clm,delt, &
             iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
      iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
      if (mynode==0)print *,'iymdh0_lnd_clm2=',iymdh0_lnd_clm

      if (relax_tg1_bc==1) then
        if (mynode==0)print *,'iymdh0_lnd_clm1 TTG2=',iymdh0_lnd_clm
        call getggbx(rec_tg1(1,irx2_lnd_clm),nc4to8("TTG1"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
      end if ! relax_tg1_bc

      if (relax_wg1_bc==1) then
        if (mynode==0)print *,'iymdh0_lnd_clm1 TWG2=',iymdh0_lnd_clm
        call getggbx(rec_wg1(1,irx2_lnd_clm),nc4to8("TWG1"), &
        -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
      end if ! relax_wg1_bc
#endif

#if defined agcm_river_routing
!
!     * get the targetting parameters used to move land moisture to oceans.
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
# include "gcm18_init.h"

else
  ! Section 1-b. Input for a restart of the model.
  !              Read data from file nusp

#if defined timers
  if (mynode == 0) then
    call date_and_time (big_ben(1),big_ben(2),big_ben(3), date_time)
    w1_rrstart = timer(date_time)
    w1_agcm    = w1_rrstart
  end if
  ! * initialize accumulation timers to zero.
  ! * for i/o and energetics, only need wall-clock for node0.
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

  call rstarth (+1, nusp, lc, lg, lo, lf, lair, ls, lh, lx, &
               lsw,    llw,    lct,    lgt,  lctem,   lswt,   llwt,  ltket,  &
               lsa,    lev,   ibuf,   idat,  ijpak,                          &
                -1,  lrlmt,   khem,     sg,     sh,                          &
              delt,   iday,   lday,   mday,  mdayt,  ndays,  nsecs,  avgps,  &
               lay, icoord,  ptoit,  moist, itrvar,                          &
             indxa,                                                          &
            indxna, tracna(1,inp), tracna(1,inm),                            &
             ivtau,                                                          &
                 p,      c,      t,     es,                                  &
                pm,     cm,     tm,    esm,                                  &
                ps,    psm,   phis,   trac,   tracm,                         &
               gll,lsrtotal,                                                 &
           xsrcrat,xsrcrm1,    xpp,    xp0,    xpm, tficxm,                  &
             xsrc0,  xsrcm,  xscl0,  xsclm,   tmin,   xref, xpow, xmin,      &
        ! Used by gas-phase chemistry, optional on rstarth
              lsad, lace )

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

endif  ! end conditional on kstart<=0

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_rrstart = timer(date_time)
        wc_rrstart = w2_rrstart - w1_rrstart
      end if
#endif
  !
#ifdef with_COUPLED_
!     * if a coupled ocean is used, get the updated fields from the
!     * coupler. also reset mday for interpolation within agcm.
!
#if defined (agcm_ctem)
!
! ctem - initialize intercellular co2 concentrations to zero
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
    call restart_ctem(+1, luts,                        &
                       lct, lgt, lctem, lctg, lctemg,  &
                       lev, ibuf, idat, iymd, khem, gll)

!   * initialize ctem timekeeping variables.
    lndcvryr2 = iyear + lndcvr_offset ! year for which we want to get the land cover

    call ctem_init(nuluc,newfpat,prefpat,c_clim_time,             &
                    month,iyear,iday,                             &
                    lndcvryr1,lndcvryr2,lndcvrmod,lndcvr_offset,  &
                    lctem,ictem,ntld,lon1,nlat,ijpak,gll)
#endif

  !--- define agcm coordinates and grid cell area for use in the coupler
  call coupler_atm_coords(lon_coord,lat_coord,gauss_wgt,cell_area, &
  int(lonsl,kind=8),int(nlat,kind=8),real(pii,kind=8), earth_radius)
  !
  !--- coupler related initialization
  rflndpak=flndpak+flkupak+flkrpak

#if defined use_canam_32bit
    rflndpak8=rflndpak
    call coupler_atm_init(                                            &
         int(lonsl,kind=8),int(nlat,kind=8),int(ilat,kind=8),         &
         int(ijpak,kind=8),int(kstart,kind=8),int(ksteps,kind=8),     &
         int(kount,kind=8),int(kfinal,kind=8),real(delt,kind=8),      &
         rflndpak8,earth_radius,                                      &
         lon_coord,lat_coord,gauss_wgt,cell_area,                     &
         logical(with_biogeochem,kind=4),                             &
         logical(with_agcm_river_routing,kind=4))

#else
      call coupler_atm_init (lonsl,nlat,ilat,ijpak,kstart,ksteps, &
                             kount,kfinal,delt,rflndpak,earth_radius, &
                             lon_coord,lat_coord,gauss_wgt,cell_area, &
                             with_biogeochem,with_agcm_river_routing)
#endif
!
  !=====================
  ! Main loop structure
  !=====================
  ! - the full loop only executed at the end of a coupling cycle (kount = ktotal)
  ! - if kount < ktotal, a sub-loop is used for the main time-stepping (see 200 continue loop)
  ! - if kount < ktotal, a sub-loop is used for the main time-stepping (see 200 continue loop)
  !     by setting last_loop = .true., which triggers a sending of a STOP condition
  !     to the coupler, which then triggers the 'go to 999' line to break from it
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
#if defined (agcm_ctem)
        open(nutm, file=cname(1:nlngth),form='UNFORMATTED')
#endif
      end if
!
!     * initialize coupling accumulation fields.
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
      mday=iday+nint(delt*float(ksteps)/86400.)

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
!    * snopat8 needs to be defined from the field read in the restart in case it is
!    * not read in the coupler. this is true for amip mode.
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
!     * add co2 flux from coupler over non-land.
!
      do i=1,lonsl*ilat
        xsfxpak(i,ico2) = xsfxpak(i,ico2) + &
                     fcoopak(i)*(1.-flndpak(i)-flkupak(i))
      end do
#endif
#if defined (agcm_ctem)
!
!     * add co2 flux from ctem to that (passed from the coupler) for the ocean.
!
      do m=1,ntld
      do i=1,lonsl*ilat
        xsfxpak(i,ico2) = xsfxpak(i,ico2) + &
                     (fcolpat(i,m)*0.044011)*farepat(i,m)
      end do
      end do
#endif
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
  !     * section 2. begin timestep.
  !     *            gmt = greenwich time of day (sec).
  !     *            get new physics fields as required.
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

  if (incd/=0 .and. iday==mdayt) then
    call getmdayt(mdayt,mdayt1,iday,mon,mon1)
#include "getemip2.h"
#if defined (pla)
#if defined (pfrc)
      call getfrc (amldfpak,reamfpak,veamfpak,fr1fpak,fr2fpak, &
              ssldfpak,ressfpak,vessfpak,dsldfpak,redsfpak, &
              vedsfpak,bcldfpak,rebcfpak,vebcfpak,ocldfpak, &
              reocfpak,veocfpak,zcdnfpak,bcicfpak,bcdpfpak, &
              amldfpal,reamfpal,veamfpal,fr1fpal,fr2fpal, &
              ssldfpal,ressfpal,vessfpal,dsldfpal,redsfpal, &
              vedsfpal,bcldfpal,rebcfpal,vebcfpal,ocldfpal, &
              reocfpal,veocfpal,zcdnfpal,bcicfpal,bcdpfpal, &
              lon1,nlat,ilev,incd,iday,mdayt,mdayt1, &
              kount,ijpak,nupf,lh,gll)
#endif
#endif
    !
#if defined transient_ozone_concentrations
      call getranoz(ozpak,ozpal,nc4to8("  OZ"),lo,levoz, &
               lon1,nlat,incd,irefyro,iday,kount,ijpak, &
               nuoz_rad,gll)
!
!     call getranoz(o3cpak,o3cpal,nc4to8("  O3"),lochem,levozc,
!    1              lon1,nlat,incd,irefyro,iday,kount,ijpak,
!    2              nuoz_chem,gll)
!
!     * these are zeroed out because using oxidant ozone for "OZCHM".
!
      o3cpak=0.
      o3cpal=0.
#endif
    !
#if defined carbon
#ifndef specified_co2
!
!     * get monthly co2 surface emission values.
!
         print *, '0before getco2e: iday,mdayt,irefyre,irefmne = ', &
                               iday,mdayt,irefyre,irefmne
         call getco2e(eco2pak,eco2pal,lon1,nlat, &
                 irefyre,irefmne,iday,kount,ijpak,nuem,gll)
#endif
#endif
    !
#if defined explvol
!
!         * get monthly volcanic aerosol optical depth values
!
      if (ivtau == 1) then ! sato-like
         call getvtau(vtaupak,vtaupal,lon1,nlat, &
                 irefyrv,irefmnv,iday,kount,ijpak,nuvt,gll)
      else if (ivtau == 2) then ! ethz
         call get_strat_aerosol_optics(sw_ext_sa_pak, & ! output
                                  sw_ext_sa_pal, &
                                  sw_ssa_sa_pak, &
                                  sw_ssa_sa_pal, &
                                  sw_g_sa_pak, &
                                  sw_g_sa_pal, &
                                  lw_ext_sa_pak, &
                                  lw_ext_sa_pal, &
                                  lw_ssa_sa_pak, &
                                  lw_ssa_sa_pal, &
                                  lw_g_sa_pak, &
                                  lw_g_sa_pal, &
                                  w055_ext_sa_pak, &
                                  w055_ext_sa_pal, &
                                  w110_ext_sa_pak, &
                                  w110_ext_sa_pal, &
                                  pressure_sa_pak, &
                                  pressure_sa_pal, &
                                  incd, & ! input
                                  kount, &
                                  irefyrv, &
                                  irefmnv, &
                                  ioffyrv, &
                                  iday, &
                                  ilat, &
                                  nuvt, &
                                  ijpakz, &
                                  nlat, &
                                  lonsz, &
                                  levsa, &
                                  nbs, &
                                  nbl)
      end if

!
!         * get tropopause pressure for next month
!
          mon_next = iday/30+2
          if (mon_next>12) mon_next=1
          if (mon_next==1) rewind nutp
          call getggbx(troppal,nc4to8("TROP"),nutp,lon1,nlat, &
                  mon_next,1,gll)
#endif
    !
    if (itraflx/=0) then
      !
      !           * read specified tracer surface flux from a file as run is
      !           * progressing.
      !
      do n=1,ntrac
        if (modl_tracers(n)%srf==1) then
          nam=nc4to8(modl_tracers(n)%name)
          call getxfxx(nuxsfx,xsfxpak(1,n),xsfxpal(1,n), &
                       lon1,nlat,incd,iday,mdaytp,kount,gll,nam)
        endif
      enddo
    endif
          !
      if (switch_gas_chem) then
        ! Read the zonal stratospheric aerosol surface area density fields 
        ! and expand them to 3-D.
        allocate (ssadi(levssad*nlat), ssadm(levssad*nlat))
        call getssad (ssadpak, ssadpal, ssadi, ssadm, lsad, kount, &
                      nlat, lonsl, ilat, ijpak, levssad, nussad)
        deallocate (ssadi, ssadm)

        ! Read the 3-D tropospheric sulphate aerosol fields
        call getsfsa (sfsapak, sfsapal, lon1, nlat, ijpak,  &
                      iday, kount, nuso4, gll, ngll)

        ! Read the surface emissions for the gas-phase chemistry
        call getemis (sfempak(1,1), sfempal(1,1), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("COBB"))
        call getemis (sfempak(1,2), sfempal(1,2), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("COSF"))
        call getemis (sfempak(1,3), sfempal(1,3), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("COSH"))
        call getemis (sfempak(1,4), sfempal(1,4), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("NXBB"))
        call getemis (sfempak(1,5), sfempal(1,5), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("NXSF"))
        call getemis (sfempak(1,6), sfempal(1,6), nusfcem, lon1, nlat, &
                      ijpak, iday, kount, -1, gll, ngll, nc4to8("NXSH"))

        ! Read the 3-D aircraft emissions
        call getacem (acempak, acempal, lace, nuacftem, lon1, nlat, ijpak, &
                      iday, kount, gll, ngll, nc4to8("NXAC"))
      endif  ! end conditional on switch_gas_chem
      !
    endif    ! end conditional on (incd/=0 .and. iday==mdayt)
    !
    gmt = float(nsecs)
    day = float(iday)+gmt/86400.
    call sdet4(month,day)
#if defined (agcm_ctem)
!
!     * get new ctem vegegation fraction set if have reached
!     * new mid-month on final coupling step of day.
!
    if (gmt==0. .and. iday==start_days_of_months(month)+14 &
                .and. lndcvrmod==12345) then
      call getctemf (nuluc,newfpat,prefpat,c_clim_time, month,iday, &
                  lndcvryr1,lndcvryr2, lctem,ictem,ntld,lon1,nlat,ijpak,gll)
    endif
#endif
#if defined with_solvar
    !
    ! * interpolate solar constant variability to current time step.
    !
    sv_curr_time=(iyear-sv_start_year)*3.1536e7 + (day-1.0)*86400
    call tsint(solv,sv_curr_time,solvtimes,solvts,12,12,sv_nts)
#endif
    !
    call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                  issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                  isst, lsday,ls3hr,lsst,delt,ndays,nsecs)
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

#if defined radforce
!
!     * interpolation of radiative forcing scenarios.
!
      if ((lsday .or. kount<=kstart) .and. &
      (trim(adjustl(rf_scenario))=='SRESA1B' .or. &
       trim(adjustl(rf_scenario))=='SRESA2'  .or. &
       trim(adjustl(rf_scenario))=='SRESB1')) then
        !--- curr_time is the time in years and must fall within the range
        !--- of the years_ array. the years_ array begins at year 0 so the
        !--- kount value used in the calculation of curr_time must be
        !--- adjusted accordingly.
        koff=steps_per_year*(start_year_r-1)
        curr_time = float(kount-koff)/steps_per_year
        if (mynode==0) then
          write(6,*)'GCM: Interpolating GHG values at ', &
               ' KOUNT = ',kount,'  CURR_TIME = ',curr_time
        end if

        if (curr_time<=years_ghg(ntghg)) then
          !--- interpolate ghg constituents to curr_time
          call tsint(curr_ghg,curr_time,years_ghg,ghgts,nghg,nghg,ntghg)
        else
          !--- for times greater than years_ghg(ntghg) set the ghg
          !--- constituents to a fixed value equal to that at
          !--- time years_ghg(ntghg) and issue a warning
          curr_ghg(:) = ghgts(:,ntghg)
          if (mynode==0) then
            write(6,*)'GCM: *** WARNING GHG constituent values fixed ', &
                 'beyond the end of the available GHG time series'
          end if
        end if
        if (mynode==0) then
          write(6,'(A,1P6E16.8)')'CURR_GHG(:) = ',curr_ghg(:)
        end if
      end if
#endif
  !
  ! create the random number seed for the rng
  !
  if (kount >= 0) then
    iseed(:) = 2*kount + 2 + pp_rdm_num_pert
  else if (kount < 0) then
    write(6,*) 'Negative KOUNT is bad for random number generator'
    write(6,*) 'Using absolute value of KOUNT'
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
      iseedpak(i,l)  = min(random_loc, rmax_int)
    end do ! i
  end do  ! l

  !
  !     * ensure calculating shortwave radiation if this is a full
  !     * longwave radiation step, since the full longwave radiation
  !     * calculation requires ozone which is calculated at each
  !     * shortwave radiation step.
  !
  if (lclw) lcsw=.true.
  !
  !     * initialize t-1 fields and write-out t fields
  !     * at first (forward) timestep.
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
  !        * permute time level indices of tracna.
  !
  inx=inm
  inm=inp
  inp=inx
  !
  !     * save input spectral/grid fields.
  !
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_bndforc = timer(date_time)
      w1_saveinp = w2_bndforc
      wc_bndforc = wc_bndforc + (w2_bndforc - w1_bndforc)
#endif
  !
  !     * before saving, calculate land surface fields averaged over
  !     * mosaic.
  !
  if (kount<=kstart) then
    !
    !       * initialize pak output arrays before sum over mosaic.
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
            !               * convert {thlq,thic}->{wgl,wgf} using temporary dzg.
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

    !        * calculate alp/dalp/delalp for all latitudes for both physics
    !        * and dynamics transform grids (forward transform).
    !        * also calculate the versions used for the transform back to
    !        * spectral space ("X" values).
    !        *** these need to be calculated for all nodes in the usual  ***
    !        *** triangular order for each node, due to the incrementing ***
    !        *** of "A" and "B" in alpst3x. the proper starting address  ***
    !        *** into these arrays is passed in the legendre transform   ***
    !        *** loops.                                                  ***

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

    !        * calculate invariant matrices to be used in spectral linear
    !        * terms and in timestepping.

    allocate(sc(len_maxd))

    call matcal3( &
                     osiila,del2la,osii,del2,am,bm,cmm,ilev, &
                     lmtotal,lm,la, &
                     ag,bg,ah,bh,lsr,mindex,ptoit, &
                     sc(id(6)),sc(id(7)), &
                     sc(id(8)),sc(id(9)),sc(id(10)), &
                     sc(id(11)),sc(id(12)), &
                     a,tref,psref,rgas,rgocp,dt,alfmod &
                     )

    deallocate(sc)

  end if

  !     * add linear terms to t-1 values.
  !     * "SEMI-IMPLICIT" trick used to add l(x0) terms to both this
  !     * routine and to dyncalh.
  !     * CALCULATE COMPLEX RHS'S FOR T,PS FROM RESULTING REAL WORK
  !     * arrays calculated in lincal.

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

  !     * calculate psi,chi from,vort,div.

  call qdtfpc3 (p,c,p,c,rns2la,la,ilev,-1)
  call scof2  (press,la,1,0)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_linspec = timer(date_time)
      w1_postlin = w2_linspec
      wc_linspec = wc_linspec + (w2_linspec - w1_linspec)
#endif
  !---------------------------------------------------------------------
  !     * section 3 - latitude loop(s) (from south to north).
  !
  !     * loop 295 does non-linear dynamics part.
  !     * loop 395 does physics part.
  !
  !     * initialize convective counters, global amount of fixer and
  !     * the so-called energetics. this is done in 2 steps.
  !
  !     * initialization of the private (for each latitude
  !     * set (task)) accumulators.
  !
  do j=1,ntask_p
    bwgk(j)  = 0.
    qfso(j)  = 0.
    !
    do l=1,ilev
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
  !     * initialization of the total accumulators in which
  !     * each latitude set (task) will participate through
  !     * their private contribution.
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
  !     * swap prognostic spectral data to format more suitable for
  !     * transforms. the result is stored in work arrays "SPEC1"/"SPEC2".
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
        call legf2(four1dm(1,1,1,mm),spec1(1,nl),spec2(1,nl), &
              ilev,levs, &
              alpd(1,na),dalpd(1,na),delalpd(1,na), &
              nlatd,itrspec,ntrspec, &
              m,ntot)
#endif
#ifndef with_MPI_
!
!       * fourier output array should be over whole triangle in
!       * usual 1,2,,,,lm order.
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
  !     * at this point, the fourier arrays contain all the m-space
  !     * information for the subset of latitudes (ilatd) on each node.
  !     * we can then proceed with the grid calculations in the ensuing
  !     * "CORE" dynamics loop.
  !
  !     * abort if running with sublatitudes.
  !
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
!     * convert from some latitudes, all m => all latitudes, some m.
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
    !     * at this point, the fourier arrays contain all the latitude
    !     * information for the subset of m-space (lm) on each node.
    !     * we can then proceed with the legendre transformation back to
    !     * spectral space.
    !
    !     * get the memory dynamically for the local array sptp.
    !     * the release of the memory will be done after the swapping.
    !
    nlev=3*ilev+levs+ntrspec*ilev+2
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
        call legbd2(sptp(1,nl), &
             fourd1m(1,1,1,mm),fourd2m(1,1,1,mm),fourd3m(1,1,1,mm), &
             alpdx(1,na),dalpdx(1,na),delalpdx(1,na), &
             wlda,wocslda,ilev,levs,nlatd, &
             itrspec,ntrspec, &
             m,ntot)
#endif
#ifndef with_MPI_
!
!       * fourier output array should be over whole triangle in
!       * usual 1,2,,,,lm order.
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
      if (kount==kount_re) then
         if (mynode==0) then
         write(6,*) "@@@ kount,kount_rs,kount_re,irx1,irx2 ", &
                kount,kount_rs,kount_re,irx1,irx2
         call flush(6)
         end if
!     permute indices
         irx3=irx1
         irx1=irx2
         irx2=irx3
         kount_rs=kount_rs+kchunk
         kount_re=kount_re+kchunk
    if (mynode==0)print *,'kount_re=',kount_re
         call tstamp(kount_re,delt,iyr0,imn0,idy0,ihr0,iymdh0)
    if (mynode==0)print *,'iymdh0_spc=',iymdh0

         if (relax_spc==1) then
!     get the reanalysis data at this time.
          call getspn(iorelax_spc,anl_ps(1,irx2),gll,latotal,lmtotal, &
                 la,lm,lsrtotal,nc4to8("SPEC"),iymdh0, &
                 nc4to8("LNSP"),-1,ok)
          if (.not.ok)  call xit('GETANAL',-10)
          do l=1,ilev
           call getspn(iorelax_spc,anl_t(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0, &
             nc4to8("TEMP"),-1,ok)
             if (.not.ok)  call xit('GETANAL',-11)
          end do
          do l=1,ilev
           call getspn(iorelax_spc,anl_p(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0, &
             nc4to8("VORT"),-1,ok)
             if (.not.ok)  call xit('GETANAL',-12)
           call getspn(iorelax_spc,anl_c(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0, &
             nc4to8(" DIV"),-1,ok)
             if (.not.ok)  call xit('GETANAL',-13)
          end do
          do l=1,ilev
          call getspn(iorelax_spc,anl_es(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0, &
             nc4to8("  ES"),-1,ok)
             if (.not.ok)  call xit('GETANAL',-14)
          end do
        end if ! relax_spc

        if (relax_spc_bc==1) then
!     get tendency climatologies at this time
          iymdh0_clm=mod(iymdh0,1000000)+1971000000
          if (mynode==0)print *,'iymdh0_clm=',iymdh0_clm
          call getspn(iorelax_tspc,anc_ps(1,irx2),gll,latotal,lmtotal, &
                 la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_clm, &
                 nc4to8("LNSP"),-1,ok)
          if (.not.ok)  call xit('GETCLIM',-10)
          do l=1,ilev
           call getspn(iorelax_tspc,anc_t(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_clm, &
             nc4to8("TEMP"),-1,ok)
             if (.not.ok)  call xit('GETCLIM',-11)
          end do
          do l=1,ilev
           call getspn(iorelax_tspc,anc_p(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_clm, &
             nc4to8("VORT"),-1,ok)
             if (.not.ok)  call xit('GETCLIM',-12)
           call getspn(iorelax_tspc,anc_c(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_clm, &
             nc4to8(" DIV"),-1,ok)
             if (.not.ok)  call xit('GETCLIM',-13)
          end do
          do l=1,ilev
          call getspn(iorelax_tspc,anc_es(1,l,irx2),gll,latotal,lmtotal, &
             la,lm,lsrtotal,nc4to8("SPEC"),iymdh0_clm, &
             nc4to8("  ES"),-1,ok)
             if (.not.ok)  call xit('GETCLIM',-14)
          end do
        end if ! relax_spc_bc
      end if
!
      rlx1=float(kount_re-kount)/rkchunk
      rlx2=float(kount-kount_rs)/rkchunk
      if (mynode==0)print *,'rlx1,2=',rlx1,rlx2

      if (relax_spc==1) then
       do l=1,la
          tnd_ps(l)=rlx1*anl_ps(l,irx1)+rlx2*anl_ps(l,irx2)
       end do
       do i=1,ilev
          do l=1,la
             li=(i-1)*la+l
             tnd_t(li) =rlx1*anl_t(l,i,irx1)+rlx2*anl_t(l,i,irx2)
             tnd_p(li) =rlx1*anl_p(l,i,irx1)+rlx2*anl_p(l,i,irx2)
             tnd_c(li) =rlx1*anl_c(l,i,irx1)+rlx2*anl_c(l,i,irx2)
          end do
       end do
       do i=1,levs
          do l=1,la
             li=(i-1)*la+l
             tnd_es(li)=rlx1*anl_es(l,i,irx1)+rlx2*anl_es(l,i,irx2)
          end do
       end do
      end if ! relax_spc

      if (relax_spc_bc==1) then
       do l=1,la
          tnc_ps(l)=rlx1*anc_ps(l,irx1)+rlx2*anc_ps(l,irx2)
       end do
       do i=1,ilev
          do l=1,la
             li=(i-1)*la+l
             tnc_t(li) =rlx1*anc_t(l,i,irx1)+rlx2*anc_t(l,i,irx2)
             tnc_p(li) =rlx1*anc_p(l,i,irx1)+rlx2*anc_p(l,i,irx2)
             tnc_c(li) =rlx1*anc_c(l,i,irx1)+rlx2*anc_c(l,i,irx2)
          end do
       end do
       do i=1,levs
          do l=1,la
             li=(i-1)*la+l
             tnc_es(li)=rlx1*anc_es(l,i,irx1)+rlx2*anc_es(l,i,irx2)
          end do
       end do
      end if ! relax_spc_bc

!     work out nudging increments
       do i=1,ilev
          do l=1,la
             if (itrunc_tnd==1) then
                fct_t_p=real(truncf_p(l))
                fct_t_c=real(truncf_c(l))
                fct_t_t=real(truncf_t(l))
             else
                fct_t_p=1.
                fct_t_c=1.
                fct_t_t=1.
             end if
             if (itrunc_anl==1) then
                fct_a_p=real(truncf_p(l))
                fct_a_c=real(truncf_c(l))
                fct_a_t=real(truncf_t(l))
             else
                fct_a_p=1.
                fct_a_c=1.
                fct_a_t=1.
             end if
             li=(i-1)*la+l

             if (relax_spc==1) then
! apply vertical profile here
             tnd_t(li)=taui_t*fct_t_t*fhprof_t(i)* &
             (fct_a_t*tnd_t(li)-t(li))
             tnd_p(li)=taui_p*fct_t_p*fgprof_p(i)* &
             (fct_a_p*tnd_p(li)-p(li))
             tnd_c(li)=taui_c*fct_t_c*fgprof_c(i)* &
             (fct_a_c*tnd_c(li)-c(li))
           else
! set tenndencies to zero if no relaxation
             tnd_t(li) =0.
             tnd_p(li) =0.
             tnd_c(li) =0.
           end if ! relax_spc

           if (relax_spc_bc==1) then
! add climatological :: tendencies t/p/c
             tnd_t(li)=tnd_t(li)+fct_t_t*(tnc_t(li))
             tnd_p(li)=tnd_p(li)+fct_t_p*(tnc_p(li))
             tnd_c(li)=tnd_c(li)+fct_t_c*(tnc_c(li))
           end if ! relax_spc_bc
          end do
       end do
       do i=1,levs
          do l=1,la
             if (itrunc_tnd==1) then
                fct_t_es=real(truncf_es(l))
             else
                fct_t_es=1.
             end if
             if (itrunc_anl==1) then
                fct_a_es=real(truncf_es(l))
             else
                fct_a_es=1.
             end if
             li=(i-1)*la+l

             if (relax_spc==1) then
!     apply vertical profile here
               tnd_es(li)=taui_es*fct_t_es*fhprof_e(i)* &
             (fct_a_es*tnd_es(li)-es(li))
             else
!     set tendencies to zero if no relaxation
               tnd_es(li)=0.
             end if ! relax_spc

             if (relax_spc_bc==1) then
!     add climatological :: tendencies es
               tnd_es(li)=tnd_es(li)+fct_t_es*(tnc_es(li))
             end if ! relax_spc_bc
          end do
       end do
!
       do l=1,la
          if (itrunc_tnd==1) then
             fct_t_ps=real(truncf_ps(l))
          else
             fct_t_ps=1.
          end if
          if (itrunc_anl==1) then
             fct_a_ps=real(truncf_ps(l))
          else
             fct_a_ps=1.
          end if

          if (relax_spc==1) then
            tnd_ps(l)=taui_ps*fct_t_ps* &
          (fct_a_ps*tnd_ps(l)-ps(l))
          else
            tnd_ps(l)=0.
          end if ! relax_spc

          if (relax_spc_bc==1) then
!     add climatological :: tendencies ps
            tnd_ps(l)=tnd_ps(l)+fct_t_ps*(tnc_ps(l))
          end if ! relax_spc_bc
       end do
!
      if (lssp) then
!     save the nudging increments every time they are calculated
         call putsptnd(nupr,tnd_ps,tnd_p,tnd_c,tnd_t,tnd_es, &
         anl_ps,anl_p,anl_c,anl_t,anl_es, &
         kount,la,lrlmt,ilev,levspec,ls,lh, &
         lsrtotal,latotal,lmtotal,gll)
      end if
!
!     adjust surface pressure here (no zero component) since not updated
!     after this point.
!
      if (mynode==0) then
         do mnk=2,la
            ps(mnk)=ps(mnk)+relax_ps*tnd_ps(mnk)
         end do
      else
         do mnk=1,la
            ps(mnk)=ps(mnk)+relax_ps*tnd_ps(mnk)
         end do
      end if
!
!     add nudging tendencies to tt,pt,ct,est so that they come in
!     later with physics tendencies in swapt
!
      do i=1,ilev
         do l=1,la
            mnk=(i-1)*la+l
            tt(mnk)=tt(mnk)+relax_t*tnd_t(mnk)
            pt(mnk)=pt(mnk)+relax_p*tnd_p(mnk)
            ct(mnk)=ct(mnk)+relax_c*tnd_c(mnk)
         end do
      end do
!
      do i=1,levs
         do l=1,la
            mnk=(i-1)*la+l
            est(mnk)=est(mnk)+relax_es*tnd_es(mnk)
         end do
      end do

!     read next time step (ocean)
      if (kount==kount_re_ocn) then
        if (mynode==0)print *, &
        "kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn ", &
         kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn
!     permute indices
        irx3_ocn=irx1_ocn
        irx1_ocn=irx2_ocn
        irx2_ocn=irx3_ocn
        kount_rs_ocn=kount_rs_ocn+kchunk_ocn
        kount_re_ocn=kount_re_ocn+kchunk_ocn
        call tstamp(kount_re_ocn,delt, &
        iyr0,imn0,idy0,ihr0,iymdh0_ocn)

        if (relax_ocn==1) then
!     get the reference data at this time.
          if (mynode==0)print *,'read SST',iymdh0_ocn
          call getggbx(ref_sst(1,irx2_ocn),nc4to8(" SST"), &
          -iorelax_sst,lonsl+1,nlat,iymdh0_ocn,-1,gll)
!     use 1958-1962 climatology for years before 1958 (labeled as year 1957)
          if (iyr0<1958) then
            iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
          else
            iymdh0_ocn_sicn=iymdh0_ocn
          end if
          if (mynode==0)print *,'read SICN',iymdh0_ocn_sicn
          call getggbx(ref_sicn(1,irx2_ocn),nc4to8("SICN"), &
          -iorelax_sicn,lonsl+1,nlat,iymdh0_ocn_sicn,-1,gll)
!     re-use year 1948 for earlier years
          if (iyr0<1948) then
            iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
          else
            iymdh0_ocn_sic=iymdh0_ocn/100
          end if
          if (mynode==0)print *,'read SIC',iymdh0_ocn_sic
          call getggbx(ref_sic(1,irx2_ocn),nc4to8(" SIC"), &
          -iorelax_sic,lonsl+1,nlat,iymdh0_ocn_sic,-1,gll)
        end if ! relax_ocn
      end if
      rlx1_ocn=float(kount_re_ocn-kount)/rkchunk_ocn
      rlx2_ocn=float(kount-kount_rs_ocn)/rkchunk_ocn
      if (mynode==0)print *,'rlx1,2_ocn=',rlx1_ocn,rlx2_ocn

      fct_sst =taui_sst*rlx_sst
      fct_sic =taui_sic*rlx_sic
      fct_edge=taui_edge*rlx_sic

      rho_ref=1025.             !  reference density of salt water (kg/m^3)
      cp=3990.                  !  heat capacity of water at constant pressure (j/kg/k)
      depth=10.                 !  depth of the upper ocean layer (m)
      hv=2.501e6                !  latent heat of vaporization (j kg-1)
      hs=2.834e6                !  latent heat of sublimation (j kg-1)
      hf_fct= hs-hv             !  latent heat of fusion (=hs-hv) (j kg-1)

      cp_ua=depth*cp*rho_ref    !  heat capacity per unit area of upper ocean layer

      t_frz=271.2

!     determine the temperature change of upper ocean layer required to create sea ice
!     dt_frz=45*hf_fct/cp_ua ! ~0.362 degree for 45 kg/m2
!     dt_frz=1.0 ! set overshoot directly

      if (relax_ocn==1) then
!     interpolate to get obs_sst, obs_sicn, obs_sic
      do i=1,ip0j
!       obs_sst
        if (abs(ref_sst(i,irx1_ocn)-1e38)>1e32.and. &
      abs(ref_sst(i,irx2_ocn)-1e38)>1e32) then
          obs_sst(i)=rlx1_ocn*ref_sst(i,irx1_ocn)+ &
                rlx2_ocn*ref_sst(i,irx2_ocn) ! obs sst
!         do not allow sst values below the model freezing point
!         (in case observations use a different t_frz value)
          obs_sst(i)=max(t_frz,obs_sst(i))
        else
          obs_sst(i)=gtpat(i,iowat) ! set obs=mod if undefined (tendencies will be zero)
        end if

!       obs_sicn
        if (abs(ref_sicn(i,irx1_ocn)-1e38)>1e32.and. &
      abs(ref_sicn(i,irx2_ocn)-1e38)>1e32) then
          obs_sicn(i)=rlx1_ocn*ref_sicn(i,irx1_ocn)+ &
                 rlx2_ocn*ref_sicn(i,irx2_ocn) ! obs sicn
        else
          obs_sicn(i)=sicnpak(i) ! set obs=mod if undefined (tendencies will be zero)
        end if

!       obs_sic
        if (abs(ref_sic(i,irx1_ocn)-1e38)>1e32.and. &
      abs(ref_sic(i,irx2_ocn)-1e38)>1e32) then
          obs_sic(i)=rlx1_ocn*ref_sic(i,irx1_ocn)+ &
                rlx2_ocn*ref_sic(i,irx2_ocn) ! obs sic

!         consistency checks for observed sst and sic/sicn

          if (obs_sicn(i)>=0.15) then
!           obs_sicn>15% - grid cell is considered ice-covered
!           obs_sst(i)=t_frz    ! set sst to freezing point

!           minimum sic
            sic_015=45.         ! minimum sea ice mass when sicn=0.15
            sic_100=90.         ! minimum sea ice mass when sicn=1.00 (interpolate linearly in 15%-100%)
            sic_min=sic_015+(sic_100-sic_015)/0.85*(obs_sicn(i)-0.15)

!           make sic consistent with sicn (since sicn is better observed than sic)
            obs_sic(i)=max(sic_min,obs_sic(i))
          else
!           obs_sicn<15% - grid cell is considered open-water. set obs_sic=0.
!           obs_sic(i)=0.
!           obs_sicn<15% - grid cell is considered open-water. reduce smoothly obs_sic from 45. at 15% to 0.
            sic_015=45.         ! minimum sea ice mass when sicn=0.15
            obs_sic(i)=sic_015/0.15*obs_sicn(i)
!            obs_sic(i)=max(sic_015,obs_sic(i))/0.15*obs_sicn(i)
          end if
        else
          obs_sic(i)=sicpak(i) ! set obs=mod if undefined (tendencies will be zero)
        end if
      end do

!     compute heat tendencies

      do i=1,ip0j
        fmw=farepat(i,iowat)    ! model water fraction
        fmi=farepat(i,iosic)    ! model ice fraction
        fmo=fmw+fmi             ! model ocean fraction
        fow=fmo*(1.-obs_sicn(i)) ! observed water fraction
        foi=fmo*obs_sicn(i)     ! observed ice fraction
        fww=min(fmw,fow)        ! water/water fraction
        fii=min(fmi,foi)        ! ice/ice fraction
        fwi=fmo-fww-fii         ! water/ice fraction

        if (fmo>0.5) then
!       compute heat tendencies in grid cells well in the ocean

!       tbe? = heat fluxes due to sst difference
          if (fww>1.e-3) then
!         model is open water, obs is open water
            tnd_tbeg(i)=tnd_tbeg(i) &
            -fct_sst*cp_ua*(gtpat(i,iowat)-obs_sst(i))*fww/fmw
          end if
          if (fmw-fow>1.e-3) then
!         model is open water, obs is ice covered
            tnd_tbei(i)=tnd_tbei(i) &
            -fct_sst*cp_ua*(gtpat(i,iowat)-t_frz)*fwi/fmw
          end if
          if (fow-fmw>1.e-3) then
!         model is ice covered, obs is open water
!          tnd_tbes(i)=tnd_tbes(i)
!     1         -fct_sst*cp_ua*(t_frz-obs_sst(i))*fwi/fmi
            tnd_tbes(i)=tnd_tbes(i) &
            -fct_sst*cp_ua*(t_frz-obs_sst(i))*fwi/fmw
          end if

!       sbe? = heat fluxes due to sea ice difference
          if (fii>1.e-3) then
!         model is ice covered, obs is ice covered (use fct_sic - weaker nudging)
!          tnd_sbeg(i)=tnd_sbeg(i)
!     1         +fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmi
            tnd_sbeg(i)=tnd_sbeg(i) &
            +fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmw
          end if
          if (fmi-foi>1.e-3) then
!         model is ice covered, obs is open water (use fct_edge - stronger nudging)
!          tnd_sbes(i)=tnd_sbes(i)
!     1         +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmi
            tnd_sbes(i)=tnd_sbes(i) &
            +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
          end if
          if (foi-fmi>1.e-3) then
!         model is open water, obs is ice covered (use fct_edge - stronger nudging)
            tnd_sbei(i)=tnd_sbei(i) &
            +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
          end if
        end if
      end do
      end if ! relax_ocn

      if (relax_ocn_bc==1) then
!     read next time step (ocean clim)
      if (kount==kount_re_ocn_clm) then
         if (mynode==0)print *, &
 "kount,kount_rs_ocn_c,kount_re_ocn_c,irx1_ocn_c,irx2_ocn_c ", &
 kount,kount_rs_ocn_clm,kount_re_ocn_clm,irx1_ocn_clm,irx2_ocn_clm
!     permute indices
         irx3_ocn_clm=irx1_ocn_clm
         irx1_ocn_clm=irx2_ocn_clm
         irx2_ocn_clm=irx3_ocn_clm
         kount_rs_ocn_clm=kount_rs_ocn_clm+kchunk_ocn_clm
         kount_re_ocn_clm=kount_re_ocn_clm+kchunk_ocn_clm
         call tstamp(kount_rs_ocn_clm,delt, &
                iyr0,imn0,idy0,ihr0,iymdh0_ocn_clm)
         iymdh0_ocn_clm=mod(iymdh0_ocn_clm,1000000)+1971000000
         if (mynode==0)print *,'iymdh0_ocn_clm=',iymdh0_ocn_clm

!     read climatological :: tendencies
         if (mynode==0)print *,'read TBEG',iymdh0_ocn_clm
         call getggbx(tnc_tbeg,nc4to8("TBEG"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
         call getggbx(tnc_tbei,nc4to8("TBEI"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
         call getggbx(tnc_tbes,nc4to8("TBES"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
         call getggbx(tnc_sbeg,nc4to8("SBEG"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
         call getggbx(tnc_sbei,nc4to8("SBEI"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
         call getggbx(tnc_sbes,nc4to8("SBES"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_ocn_clm,-1,gll)
      end if
      end if ! relax_ocn_bc

!     read next time step (land)
      if (kount==kount_re_lnd) then
         if (mynode==0)print *, &
        "kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd ", &
         kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd
!     permute indices
         irx3_lnd=irx1_lnd
         irx1_lnd=irx2_lnd
         irx2_lnd=irx3_lnd
         kount_rs_lnd=kount_rs_lnd+kchunk_lnd
         kount_re_lnd=kount_re_lnd+kchunk_lnd
         call tstamp(kount_re_lnd,delt, &
                iyr0,imn0,idy0,ihr0,iymdh0_lnd)
         iymdh0_lnd=iyr0*10000+imn0*100+idy0
         if (mynode==0)print *,'iymdh0_lnd=',iymdh0_lnd

         if (relax_tg1==1) then
           if (iyr0>=1958) then
!          soit data are available only from 1958...
             if (mynode==0)print *,'read SOIT',iymdh0_lnd
             call getggbx(ref_tg1(1,irx2_lnd),nc4to8("SOIT"), &
             -iorelax_tg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
           else
             if (mynode==0)print *,'set SOIT=1e38'
             do i=1,ip0j
               ref_tg1(i,irx2_lnd)=1e38
             end do
           end if
         end if ! relax_tg1

         if (relax_wg1==1) then
           if (iyr0>=1958) then
!          soim data are available only from 1958...
             if (mynode==0)print *,'read SOIM',iymdh0_lnd
             call getggbx(ref_wg1(1,irx2_lnd),nc4to8("SOIM"), &
             -iorelax_wg1,lonsl+1,nlat,iymdh0_lnd,0,gll)
           else
             if (mynode==0)print *,'set SOIM=1e38'
             do i=1,ip0j
               ref_wg1(i,irx2_lnd)=1e38
             end do
           end if
         end if ! relax_wg1
      end if
      rlx1_lnd=float(kount_re_lnd-kount)/rkchunk_lnd
      rlx2_lnd=float(kount-kount_rs_lnd)/rkchunk_lnd
      if (mynode==0)print *,'rlx1,2_lnd=',rlx1_lnd,rlx2_lnd

!     read next time step (land clim)
      if (kount==kount_re_lnd_clm) then
         if (mynode==0)print *, &
 "kount,kount_rs_lnd_c,kount_re_lnd_c,irx1_lnd_c,irx2_lnd_c ", &
  kount,kount_rs_lnd_clm,kount_re_lnd_clm,irx1_lnd_clm,irx2_lnd_clm
!     permute indices
         irx3_lnd_clm=irx1_lnd_clm
         irx1_lnd_clm=irx2_lnd_clm
         irx2_lnd_clm=irx3_lnd_clm
         kount_rs_lnd_clm=kount_rs_lnd_clm+kchunk_lnd_clm
         kount_re_lnd_clm=kount_re_lnd_clm+kchunk_lnd_clm
         call tstamp(kount_re_lnd_clm,delt, &
                iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
         iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
         if (mynode==0)print *,'iymdh0_lnd_clm3=',iymdh0_lnd_clm

         if (relax_tg1_bc==1) then
         if (mynode==0)print *,'iymdh0_lnd_clm3 TTG1=',iymdh0_lnd_clm
         call getggbx(rec_tg1(1,irx2_lnd_clm),nc4to8("TTG1"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
         end if ! relax_tg1_bc

         if (relax_wg1_bc==1) then
         if (mynode==0)print *,'iymdh0_lnd_clm3 TWG1=',iymdh0_lnd_clm
         call getggbx(rec_wg1(1,irx2_lnd_clm),nc4to8("TWG1"), &
         -iorelax_tgrd,lonsl+1,nlat,iymdh0_lnd_clm,-1,gll)
         end if ! relax_wg1_bc
      end if
      rlx1_lnd_clm=float(kount_re_lnd_clm-kount)/rkchunk_lnd_clm
      rlx2_lnd_clm=float(kount-kount_rs_lnd_clm)/rkchunk_lnd_clm
      if (mynode==0)print *,'rlx1,2_lnd_clm=',rlx1_lnd_clm,rlx2_lnd_clm

!     soil temperature

      if (relax_tg1==1) then
!     interpolate to get obs_tg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(ref_tg1(i,irx1_lnd)-1e38)>1e32.and. &
        abs(ref_tg1(i,irx2_lnd)-1e38)>1e32) then
            obs_tg1(i)=rlx1_lnd*ref_tg1(i,irx1_lnd)+ &
                  rlx2_lnd*ref_tg1(i,irx2_lnd) ! obs tg1
          else
            obs_tg1(i)=1e38
          end if
        else
          obs_tg1(i)=1e38
        end if
      end do
      end if ! relax_tg1

      if (relax_tg1_bc==1) then
!     interpolate to get climatological :: tnc_tg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(rec_tg1(i,irx1_lnd_clm)-1e38)>1e32.and. &
        abs(rec_tg1(i,irx2_lnd_clm)-1e38)>1e32) then
            tnc_tg1(i)=rlx1_lnd_clm*rec_tg1(i,irx1_lnd_clm)+ &
                  rlx2_lnd_clm*rec_tg1(i,irx2_lnd_clm) ! tnc tg1
          else
            tnc_tg1(i)=1e38
          end if
        else
          tnc_tg1(i)=1e38
        end if
      end do
      end if ! relax_tg1_bc

      if (relax_tg1==1.or.relax_tg1_bc==1) then
        fct_tg1=delt*taui_tg1
        do i=1,ip0j
!     upper soil level
          if (dpthpak(i)>0.) then
            if (relax_tg1==1) then
!     tg1 = upper soil layer temperature tendency
              if (abs(obs_tg1(i)-1e38)>1e32) then
                tnd_tg1(i)=-fct_tg1*(tgpak(i,1)-obs_tg1(i))
              else
                tnd_tg1(i)=0.
              end if
            else
              tnd_tg1(i)=0.
            end if ! relax_tg1

            if (relax_tg1_bc==1) then
!     add climatological :: tendency
              if (abs(tnc_tg1(i)-1e38)>1e32) then
                tnd_tg1(i)=tnd_tg1(i)+tnc_tg1(i)
              end if
            end if ! relax_tg1_bc

!     apply tg1 tendency
            do k=1,ntld
              tgpat(i,k,1)=tgpat(i,k,1)+tnd_tg1(i)
            end do
          end if
        end do

!     save ttg1 nudging tendencies (6-hourly instanteneous values)
        if (lsgg) then
          call putgg(obs_tg1,lonsl+1,ilat,khem,nupr, &
          kount,nupr,nc4to8("OTG1"),lg(1),gll,wrks)
          call putgg(tnd_tg1,lonsl+1,ilat,khem,nupr, &
          kount,nupr,nc4to8("TTG1"),lg(1),gll,wrks)
        end if
      end if ! relax_tg1 || relax_tg1_bc

!     soil moisture

      if (relax_wg1==1) then
!     interpolate to get obs_wg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(ref_wg1(i,irx1_lnd)-1e38)>1e32.and. &
        abs(ref_wg1(i,irx2_lnd)-1e38)>1e32) then
            obs_wg1(i)=rlx1_lnd*ref_wg1(i,irx1_lnd)+ &
                  rlx2_lnd*ref_wg1(i,irx2_lnd) ! obs wg1 (volumetric fraction)
          else
            obs_wg1(i)=1e38
          end if
        else
          obs_wg1(i)=1e38
        end if
      end do
      end if ! relax_wg1

      if (relax_wg1_bc==1) then
!     interpolate to get climatological :: tnc_wg1
      do i=1,ip0j
!       upper soil level
        if (dpthpak(i)>0.) then
          if (abs(rec_wg1(i,irx1_lnd_clm)-1e38)>1e32 .and. &
        abs(rec_wg1(i,irx2_lnd_clm)-1e38)>1e32) then
            tnc_wg1(i)=rlx1_lnd_clm*rec_wg1(i,irx1_lnd_clm)+ &
                  rlx2_lnd_clm*rec_wg1(i,irx2_lnd_clm) ! tnc wg1
          else
            tnc_wg1(i)=1e38
          end if
        else
          tnc_wg1(i)=1e38
        end if
      end do
      end if ! relax_wg1_bc

      if (relax_wg1==1.or.relax_wg1_bc==1) then
        fct_wg1=delt*taui_wg1
        do i=1,ip0j
!     upper soil level
          if (dpthpak(i)>0.) then
!         total soil moisture (liquid + frozen)
            wglf=wglpak(i,1)+wgfpak(i,1)

!         liquid and frozen soil moisture fractions (preserved when applying volumetric fraction tendency)
            if (wglf>0.) then
              rwgl=wglpak(i,1)/wglf
              rwgf=1.-rwgl
            else
              rwgl=1.           ! use all liquid if no moisture at all
              rwgf=0.
            end if
!         factor to convert total moisture to volumetric fraction
            wglf2vfsm=(rwgl/rhow+rwgf/rhoice)/dzgpak(i,1)
!         compute model volumetric fraction of soil moisture
            vfsm=wglf*wglf2vfsm

            if (relax_wg1==1) then
!     wg1 = upper soil layer volumetric fraction of soil moisture tendency
              if (abs(obs_wg1(i)-1e38)>1e32) then
                tnd_wg1(i)=-fct_wg1*(vfsm-obs_wg1(i))
              else
                tnd_wg1(i)=0.
              end if
            else
              tnd_wg1(i)=0.
            end if ! relax_wg1

            if (relax_wg1_bc==1) then
!         add climatological :: tendency
              if (abs(tnc_wg1(i)-1e38)>1e32) then
                tnd_wg1(i)=tnd_wg1(i)+tnc_wg1(i)
              end if
            end if ! relax_wg1_bc

!     apply wg1 tendency
!          if (mynode==0)print *,'i,vfsm old=',i,vfsm
            vfsm=vfsm+tnd_wg1(i)
!          if (mynode==0)print *,'i,vfsm new=',i,vfsm

!         convert new vfsm to total wgl+wgf
!          if (mynode==0)print *,'i,wglf old=',i,wglf
            wglf=vfsm/wglf2vfsm
!          if (mynode==0)print *,'i,wglf new=',i,wglf

!         split wglf into wgl/wgf (keep the same ratio between wgl and wgf)
!          if (mynode==0)print *,'i,wgl,wgf old=',
!     1         i,wglpak(i,1),wgfpak(i,1)
            wglpak(i,1)=wglf*rwgl
            wgfpak(i,1)=wglf*rwgf
!          if (mynode==0)print *,'i,wgl,wgf new=',
!     1         i,wglpak(i,1),wgfpak(i,1)
          end if
        end do

!     save twg1 nudging tendencies (6-hourly instanteneous values)
        if (lsgg) then
          call putgg(obs_wg1,lonsl+1,ilat,khem,nupr, &
          kount,nupr,nc4to8("OWG1"),lg(1),gll,wrks)
          call putgg(tnd_wg1,lonsl+1,ilat,khem,nupr, &
          kount,nupr,nc4to8("TWG1"),lg(1),gll,wrks)
        end if
      end if ! relax_wg1 || relax_wg1_bc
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
    !$omp parallel do schedule(dynamic,1),private(j,ioff,joff,ioffz,joffz)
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
                    envelop, gspong,gnogwds,gnogwdh,gnogwdm,ncdim,nadim,lmam, &
                    lcsw,   lclw,  lscosp, alfmod, &
                    il1,    il2,     il1z, il2z, lev, &
                    ntrspec, inp, iexplvol, ivtau, itradv, &
                    igwd, nazmth,    nhar, &
                    kount,    gmt,     day,     dt, &
                    xsrcrm1, xsrcm, xsclm, xref, xpow, xmin, tmin, &
                    totenerj, qmomj,  tficqj, tracolj,  tmomj, tficxj, tphsxj, &
                    tscalj, scalj, &
#ifdef with_MPI_
                    fourp1j,  nlevop)
#endif
#ifndef with_MPI_
                    fourp1,   nlevop)
#endif

#if defined use_cosp
      call deallocate_cosp_acc_arrays()
      call deallocate_cosp_swath_acc_arrays()
#endif
      end do
      !$omp end parallel do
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
                        kfirst,klast,nfirst, lmam)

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
      iyearo=iyear
      imdho=imdh
      call gcmtym2x(iday,kount,ndays,nsecs,kfinal,ktotal, &
                        delt,incd,lday,sec2)
      !
      !     * save accumulated fields if requested.
      !     * first call saving settings routine again to ensure proper
      !     * logical :: switches set for these fields.
      !
      call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                        issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                        isst, &
                        lsday,ls3hr,lsst,delt,ndays,nsecs)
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
#include "saveacc6.h"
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
!
!     * ocean nudging tendencies
!
#if defined relax
      if (relax_ocn==1) then
!     average heat tendencies over isbeg
        tnd_tbeg=tnd_tbeg/float(isbeg)
        tnd_tbei=tnd_tbei/float(isbeg)
        tnd_tbes=tnd_tbes/float(isbeg)

        tnd_sbeg=tnd_sbeg/float(isbeg)
        tnd_sbei=tnd_sbei/float(isbeg)
        tnd_sbes=tnd_sbes/float(isbeg)
      end if ! relax_ocn

      if (relax_ocn_bc==1) then
!     add climatological :: heat tendencies
        tnd_tbeg=rlx_tbeg*tnd_tbeg+rlc_tbeg*tnc_tbeg ! model water/obs water
        tnd_tbei=rlx_tbei*tnd_tbei+rlc_tbei*tnc_tbei ! model water/obs ice
        tnd_tbes=rlx_tbes*tnd_tbes+rlc_tbes*tnc_tbes ! model ice  /obs water

        tnd_sbeg=rlx_sbeg*tnd_sbeg+rlc_sbeg*tnc_sbeg ! model ice  /obs ice
        tnd_sbei=rlx_sbei*tnd_sbei+rlc_sbei*tnc_sbei ! model water/obs ice
        tnd_sbes=rlx_sbes*tnd_sbes+rlc_sbes*tnc_sbes ! model ice  /obs water
      end if ! relax_ocn_bc

      if (relax_ocn==1 .or. relax_ocn_bc==1) then
!     add all components to begpal just before pass to ocean
        do i=1,ip0j
          if (farepat(i,1)<1.) then
            begopal(i)=begopal(i)+ &
            tnd_tbeg(i)+tnd_tbei(i)+tnd_sbei(i)+ &
            tnd_sbeg(i)+tnd_sbes(i)+tnd_tbes(i)
          end if
        end do

!     output every coupling
!     save the reference target
        call putgg(obs_sicn,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("RSCN"),1,gll,wrks)
        call putgg(obs_sic,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("RSIC"),1,gll,wrks)
        call putgg(obs_sst,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("RSST"),1,gll,wrks)
!     save the nudging increments every time they are calculated
        call putgg(tnd_tbeg,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("TBEG"),1,gll,wrks)
        call putgg(tnd_tbei,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("TBEI"),1,gll,wrks)
        call putgg(tnd_tbes,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("TBES"),1,gll,wrks)
        call putgg(tnd_sbeg,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("SBEG"),1,gll,wrks)
        call putgg(tnd_sbei,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("SBEI"),1,gll,wrks)
        call putgg(tnd_sbes,lonsl+1,ilat,khem,nupr, &
        kount,nupr,nc4to8("SBES"),1,gll,wrks)

!     reset tnd_tbeg to zero
        call pkzeros2(tnd_tbeg, ijpak,   1)
        call pkzeros2(tnd_tbei, ijpak,   1)
        call pkzeros2(tnd_tbes, ijpak,   1)
        call pkzeros2(tnd_sbeg, ijpak,   1)
        call pkzeros2(tnd_sbei, ijpak,   1)
        call pkzeros2(tnd_sbes, ijpak,   1)
      end if ! relax_ocn || relax_ocn_bc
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
#if defined (agcm_ctem)
!
!     * write out ctem restart.
!
      call restart_ctem(-1, nuts, &
                   lct, lgt, lctem, lctg, lctemg, &
                   lev, ibuf, idat, iymd, khem, gll)
#endif

      !     * restart data is saved on file nurs before ending job.

      call rstarth(-1, nusp, lc, lg, lo, lf, lair, ls, lh, lx, &
            lsw,    llw,    lct,    lgt,  lctem,   lswt,   llwt,  ltket,   &
            lsa,    lev,   ibuf,   idat,  ijpak,                           &
          kount,  lrlmt,   khem,     sg,     sh,                           &
           delt,   iday,   lday,   mday,  mdayt,  ndays,  nsecs,  avgps,   &
            lay, icoord,  ptoit,  moist, itrvar,                           &
          indxa,                                                           &
         indxna, tracna(1,inp), tracna(1,inm),                             &
         ivtau,                                                            &
              p,      c,      t,     es,                                   &
             pm,     cm,     tm,    esm,                                   &
             ps,    psm,   phis,   trac,   tracm,                          &
            gll,lsrtotal,                                                  &
        xsrcrat,xsrcrm1,    xpp,    xp0,    xpm, tficxm,                   &
          xsrc0,  xsrcm,  xscl0,  xsclm,   tmin,   xref, xpow, xmin,       &
      ! For gas-phase chemistry, optional on rstarth)
          lsad, lace )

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
