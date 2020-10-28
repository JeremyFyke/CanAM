#include "cppdef_config.h"
#define with_COUPLED_
#define with_MPI_
!!--- NEW: #define with_COUPLED_
!!--- NEW: #define with_MPI_

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      PROGRAM GCM18
C
C     * Mar 04/2020 - M.Lazare.   Initialization changes:
C     *                           - Add back in ALSPAK,ALLWPAK as internal fields only (not COMPAK12).
C     *                           - Add back in Section 1-A which was removed, except called as
C     *                             common deck "GCM18_init.cdk", which in turns calls usual common deck
C     *                             "init12.cdk".
C     * Mar 22/2019 - J. Cole     - Add site history file (controlled by cf_site).
C     * Dec 04/2018 - M.Lazare.   - Add XMIN to end of two calls to RSTARTH.
C     * Nov 29/2018 - S.Kharin.   - Save model files for each month in separate files.
C                                   Rename OUTTM to OUTCTM.
C     * Nov 28/2018 - M.Lazare.   - Always include sum of component CO2 fluxes into XSFXPAK, now even
C     *                             for specified_co2.
C     * Nov 20/2018 - M.Lazare.   - Initialize ECO2PAK and ECO2PAL to zero in Section 0 for all cases.
C     * Nov 03/2018 - M.Lazare.   - Add LS3HR,HNAME, OUT3HR and NU3HR for 3-hour saving output.
C     * Oct 31/2018 - S.Kharin.   - Add back SNOPAT8=SNOPAT(:,IOSIC) before COUPLER_IN.
C     * Oct 22/2018 - M.Lazare.   - Settings of variables before call to COUPLER_IN in
C     *                             32-bit removed, since overwritten anyway. Tested to
C     *                             be bit-for-bit.
C     * Oct 01/2018 - S.Kharin.   - Add quadrature of XSFX and XTVI.
C     *                             Compute and apply CO2 tracer correction.
C     * Sep 25/2018 - M.Lazare.   - GTPAT(IOWAT) read in directly in COUPLER_IN
C     *                             instead of GTPAL.
C     * Sep 20/2018 - S.Kharin.   - Update relaxation/nudging support. Read relaxation
C                                   parameters from namelist relax_parm in PHYS_PARM.
C     * Sep 13/2018 - M.Lazare.     - Remove "LOGICAL OK" from "relax" code since already
C     *                               define elsewhere.
C     *                             - Revert back to using GTPAL for SST passed from coupler
C     *                               and setting GTROT(IOWAT) to GTROL inside sfcproc2, to
C     *                               get bit-for-bit.
C     * Aug 23/2018 - Vivek Arora - Remove reading of PFHC and PEXF from CTEMs AN
C     *                             file.
C     * Aug 21/2018 - M.Lazare.   - Pass in XREF and XPOW in calls to RSTARTH.
C     * Aug 18/2018 - M.Lazare.     New deck to run model for KOUNT>0 only. Section 1-A
C     *                             removed.
C     * Aug 14/2018 - M.Lazare.     Replace use of GTPAL but GTPAT(1,IOWAT) in call to
C     *                             COUPLER_IN and COUPLER_OUT.
C     * Aug 14/2018 - M.Lazare.     Remove MASKPAK in call to GETGG14.
C     * Aug 14/2018 - M.Lazare.     Remove {GTM,SICP,SICM,SICNP,SICM}.
C     * Aug 11/2018 - M.Lazare.     Remove MASKPAK in call to coupler_atm_init (2 places)
C     *                             in conjunction with change in coupler.
C     * Aug 01/2018 - M.Lazare.     Remove {OBEG,OBWG,RES,GC}.
C     *                             Remove "coupler_ghg" references.
C     * Jul 30/2018 - M.Lazare.     Remove non-transient cpp if blocks.
C     * Jul 29/2018 - M.Lazare.     Remove " #if ndef transient_ozone_concentrations"
C     *                             sections.
C     * Jul 27/2018 - M.Lazare.     Remove {COM,CSP,CSN} parmsub variables.
C     * Jun 06/2018 - S.Kharin.   - Add 32-bit support
C     * Mar 09/2018 - M.Lazare.   - Aggregate individual BWG components to get BWGPAL
C     *                             after scaling BWGOPAL.
C     * Mar 04/2018 - M.Lazare.   - Zero out ROFPAL after saving, since not passed
C     *                             in and done in COUPLER_OUT.
C     * Feb 27/2018 - M.Lazare.   - {NUPS,NSUPS} -> {BWGK,QFSO} and scaling
C     *                             of BWGO to conserve water with lakes included.
C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
C     *                             PAL/ROL.
C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
C     * Feb 06/2018 - M.Lazare/   New changes to support revised GWD from John:
C     *               J.Scinocca. - New save flags and base {LSB,LHB} for calculations.
C     * Aug 09/2017 - M.Lazare.   Changes for lakes:
C     *                           - FLAK -> FLKU.
C     *                           - Add local RFLNDPAK to pass to
C     *                             coupler init for non-ocean fraction.
C     * Aug 07/2017 - M.Lazare.   - Initial GIT version.
C     * Apr 18/2015 - M.Lazare.   Final version for gcm18:
C     *                           - Bracket call to "truncflt" by "relax"
C     *                             CPP directive.
C     *                           - Remove two "SC" references from
C     *                             calls to restart (known as LSI and LHI
C     *                             inside the routine, since they are
C     *                             not used. Consequently, remove the
C     *                             ALLOCATE/DEALLOCATE associated
C     *                             with them as well.
C     *                           - Calls new PSIZES_18,ZEROACC4,DATCLDOP3,
C     *                             and SAVEACC6.
C     *                           - Saves {HFLIPAL,HSEAPAL,RAINSPAL,SNOWSPAL,
C     *                             BEGIPAL,BEGOPAL,OBEGPAL,BWGOPAL,OBWGPAL}
C     *                             to history file and zeroes out.
C     *                             Later, these will also be added to the
C     *                             call to the coupler.
C     *                           - {OBEGPAL,OBWGPAL} replaces {BEGPAL,BWGPAL}
C     *                             in current coupler usage.
C     *                           - Consistency check to ensure DFCANPAT
C     *                             is zero over glacier.
C     *                           - The snow field read from the coupler
C     *                             is now SNOPAKO (over non-land) instead
C     *                             of previous SNOPAK which is now a
C     *                             diagnostic. The same is true of the
C     *                             write to the coupler.
C     *                           - GCPAK is defined at KOUNT=0 for
C     *                             definition of fields dependant on
C     *                             surface type. Also at the end to
C     *                             pass to the coupler.
C     *                           - The soil colour index array SOCIPAK
C     *                             is added to the call to the new GETGG14.
C     *                           - Adds LLIDARTMP to LVCOSP common block.
C     * Feb 04/2014 - M.Lazare.   Interim version for gcm18:
C     *                           - Calls new INIT12,COMPAK12,RSTARTH,SAVEINP5,
C     *                             GETGG14,HYDLABT2,CORE18P,TRINFO10,HYDCON5
C     *                             and new routine RADLAB.
C     *                           - NTLD passed to getgg14 instead of IM.
C     *                             Also used to dimension LCT,LGT,LCTEM
C     *                             instead of IM.
C     *                           - Define new LCTEM (from new hydlabt2
C     *                             routine and pass to restart.
C     *                           - The fractional area of land within
C     *                             a grid square (FLNDPAT) is used to
C     *                             normalize land-only CLASS output
C     *                             fields to be saved at KOUNT=KSTART
C     *                             (before call to SAVEINP4).
C     *                           - From the new routine RADLAB, new
C     *                             IBUF(4) labels are created for the
C     *                             radiation restart fields which
C     *                             are passed in and used in the new
C     *                             RSTARTH version instead of LC
C     *                             (this includes tiled ones as well).
C     * Jul 15/2013 - M.Lazare/   Prevsious version gcm17:
C     *               E.Chan/     - Revised calls to new subroutines and
C     *               J.Cole/       common decks and modules.
C     *               M.Namazi/   - Implementation of
C     *               J.Li/         "specified_anncycle_co2_lowlev"
C     *               K.Vonsalzen.  cpp option.
C     *                           - Pass KSTART to core physics and into class
C     *                             driver.
C     *                           - Implement PAM capability via cpp
C     *                             switch (extensive changes).
C     *                           - Uses CLASS_v3.6 (sfcproc) instead
C     *                             of CLASS_v2.7 (class16). There are
C     *                             many changes associated with this,
C     *                             especially w.r.t. CTEM and the tile
C     *                             mosaic (PAK/ROW -> PAT/ROT,etc.).
C     *                             Other changes involve defining tiled
C     *                             label arrays for i/o (LCT and LGT) in
C     *                             new hydlabt and using them in a new
C     *                             GETGG13 and revised restart (PAT arrays).
C     *                           - Calls new INIT_SNOW_RT_LUT in
C     *                             Section 0 in support of new
C     *                             "isnoalb" cpp option.
C     * MAY 11/2012 - L.SOLHEIM/  Previous version gcm16.
C     *               M.LAZARE/   - Calls new subroutines, modules and
C     *               K.VONSALZEN/  comdecks.
C     *               J.COLE/     - Add input of new dust emission sources
C     *               V.ARORA/      for Yiran/Knut new dust scheme.
C     *               J.SCINOCCA/ - Add relaxation optional code under
C     *               Y.PENG/       control of cpp directive "relax" (from
C     *               J.LI.         John).
C     *                           - Revised mamrad_init routine to support
C     *                             integration of MAM with correlated-K.
C     *                           - Abort if the first timestep of a run
C     *                             isn't a full radiation calculation.
C     *                             This is necessary since we don't save
C     *                             the intermediate instantaneous
C     *                             radiative fluxes or heating rates
C     *                             in the restart.
C     *                           - Now creates the random number seed
C     *                             in the GCM driver (ISEED).
C     *                           - Added functionality for initializing
C     *                             COSP with allocate/deallocate of
C     *                             necessary internal arrays.
C     *                           - No background aerosols (remove call
C     *                             to AEROS4).
C     *                           - Calls new routine GETMDAYT prior
C     *                             to common deck GETEMIP to calculate
C     *                             MDAYT and 3 other variables used
C     *                             in the I/O routines inside GETEMIP.
C     * MAY 06/2010 - L.SOLHEIM/  Previous version gcm15i.
C     *               M.LAZARE/   - Calls new subroutines, modules and
C     *               K.VONSALZEN/  comdecks.
C     *               J.COLE/     - Implements new cosp simulator.
C     *               V.ARORA.    - Aborts if ksteps is not an exact
C     *                             multiple of israd, so that
C     *                             accumulated fields are not required
C     *                             to be carried through restarts. This
C     *                             allows us to move them out of the
C     *                             restarts and be zeroed out in a
C     *                             new common deck (ZEROACC), called in
C     *                             Section 0 at the beginning of a job,
C     *                             and thus are not required to be
C     *                             defined in INIT9H.
C     *                           - Add timers for coupler sections.
C     *                           - Write GHG PPM values to history
C     *                             file. Note that CO2 is written only
C     *                             if **not** running with carbon cycle.
C     *                             Add CO2 to tracer index ITRIND **if**
C     *                             running with carbon cycle. Read combined
C     *                             ocean/land/anthropogenic surface flux
C     *                             of carbon (XSFX) from coupler **if**
C     *                             running with carbon cycle.
C     *                           - Add code for defining files and
C     *                             namelists and reading transient
C     *                             scenarios for GHG, ozone and aerosols.
C     *                           - Add extra arrays for general conservation
C     *                             (TPHSXJ/TPHSXL) for physics tendencies.
C     *                           - Implement CTEM, including additional
C     *                             fields read from/written to the coupler.
C     *                           - Now generally pass OFSG,PMSL,SWA to
C     *                             coupler (not SWMX anymore).
C     *                           - Move code to read volcanic optical depth
C     *                             and tropospheric height to Section 0, so
C     *                             that not needed at KOUTN=0 (Section 1-A)
C     *                             or in restart (more flexible in terms of
C     *                             what restart files a run can be started from).
C     *                           - update directives turned into cpp directives.
C     *                           - calls new XIT3 at end with MPI
C     *                             update directive changed into cpp directive.
C
C     * FEB 26/2009 - L.SOLHEIM/  PREVIOUS VERSION GCM15H.
C     *               M.LAZARE/   - CALLS NEW SUBROUTINES, MODULES AND
C     *               K.VONSALZEN.  COMDECKS.
C     *                           - SUPPORT FOR 3-D GHG ADDED, STORED
C     *                             IN INTERNAL WORK ARRAYS ENDING
C     *                             IN "ROX".
C     *                           - TIME-VARYING GHG CONCENTATION
C     *                             OPTION ADDED, UNDER CONTROL OF
C     *                             "%IF DEF, TIMED_GHG". THE
C     *                             INFORMATION IS PASSED OUT OF A
C     *                             NEW MODULE, "GHGTS_DEFS" AND
C     *                             TIME INTERPOLATION IS DONE VIA
C     *                             THE SUBROUTINE "TSINT" IN THE
C     *                             GCM DRIVER.
C     *                           - SOLAR VARIABILITY INFORMATION
C     *                             (IN "SOLV") PASSED TO RADIATION
C     *                             COMING OUT OF "SOLVAR2" MODULE,
C     *                             AND TIME INTERPOLATION IS DONE
C     *                             VIA THE SUBROUTINE "TSINT" IN
C     *                             THE GCM DRIVER.
C     *                           - EXPLOSIVE VOLCANOES OPTION,
C     *                             INCLUDING INTEGER SWITCH "IEXPLVOL"
C     *                             AND NEW FIELDS "VTAU" AND "TROP"
C     *                             WHICH ARE PASSED TO RADIATION.
C     *                           - TRANSIENT AND NATURAL EMISSIONS
C     *                             ARE SEPARATED IN THEIR OWN
C     *                             NEW EMISSION PRODUCTION AND
C     *                             INTERPOLATION ROUTINES. THE
C     *                             TRANSIENT EMISSIONS ARE CONTROLLED BY
C     *                             THE UPDATE DIRECTIVE "%DF HISTEMI".
C     *                             **NOTE**: THE VARIABLE "IREFYR"
C     *                             CONTROLS THE REFERENCE TIMESLICE
C     *                             YEAR IF SET (IE >0). VIA UPDATES.
C     *                             OTHERWISE, THE INSTALLED IREFYR=0
C     *                             WILL DO A TRANSIENT RUN!
C     *                           - DOCUMENTATION FOR EMISSIONS NOW IN
C     *                             NEW CALLED COMMON DECK,
C     *                             "EMISSIONS_DATA_DOC".
C     * APR 22/2008 - L.SOLHEIM/  PREVIOUS VERSION GCM15G:
C     *               M.LAZARE/   - COSMETIC CHANGES TO ADD CODE FOR
C     *               J.COLE/       RADIATIVE FORCING. THIS INCLUDES
C     *               K.VONSALZEN.  (ALL UNDER CONTROL OF %DF RADFORCE)
C     *                             "USING" THE NEW MODULE "RAD_FORCE",
C     *                             DEFINING AND USING THE INTEGER
C     *                             ARRAY DEFINING RADIATIVE FORCING
C     *                             LEVELS FOR MULTI-LEVEL FIELDS
C     *                             LR(LEVRF) WHERE LEVRF=ILEV+2,
C     *                             INTERPOLATING SCENARIOS, AND
C     *                             INTERFACING WITH THE PHYSICS, ETC.
C     *                             IT ALSO INCLUDE CALLING NEW
C     *                             SUBROUTINE RADFLAB AND NEW VERSIONS
C     *                             OF EXISTING ROUTINES (MAMRAD_INIT2
C     *                             AND RADCONS2).
C     *                           - REVISED CALLS TO NEW DECKS AND
C     *                             COMMON DECKS.
C     *                           - NEW MCICA/ISCCP SIMULATOR VERSION.
C     *                           - IMPLEMENTATION OF 3-D OZONE
C     *                             OBTAINED AT MDAY RATHER THAN
C     *                             ZONAL OZONE OBTAINED AT MDAY.
C     *                           - NEW I/O ROUTINES FOR NEW AEROCOM
C     *                             EMISSIONS.
C     *                           - S/L CODE REMOVED.
C     *                           - SUB-LATITUTE CODE REMOVED.
C     *                           - REVISED CALL TO NEW SCADR15.
C     *                           - CALL TO NEW COM15G.
C     *                           - ESO2,EVOL,HVOL REMOVED (SINCE
C     *                             THESE ARE NOW REPLACED BY
C     *                             NEW EMISSIONS IN AEROCOM). THIS
C     *                             REQUIRES NEW VERSIONS OF I/O
C     *                             AND INTERPOLATION ROUTINES:
C     *                             GETGG11,GETCHEM2,INTCHEM2.
C     * JAN 11/2007 - C.MCLANDRES/PREVIOUS VERSION GCM15F.
C     *               J.COLE/       ISSCCP SIMULATOR CODE ADDED FROM
C     *               M.LAZARE.     JASON. THIS INCLUDES CALLING NEW
C     *                             MSIZES2 MODULE.
C     *                           - LAPLACIAN HORIZONTAL DIFFUSION
C     *                             CODE CORRECTED. THIS INCLUDES
C     *                             CALLING A NEW ROUTINE "HDIFUS6"
C     *                             AND TUNING DISES/DISX (NOW A LOT
C     *                             SMALLER).
C     * NOV 26/2006 - M.LAZARE.   - CALLS NEW COMPAK9F WITH TWO EXTRA
C     *                             FIELDS ("DMC" AND "SMC"), UNDER
C     *                             CONTROL OF "IF DEF,XTRALS".
C     *                           - CALLS NEW CKDLW3.
C     * SEP 12/2006 - M.LAZARE.   MANY REVISIONS:
C     *                           - CALL TO NEW GWLOOKU2.
C     *                           - CALLS TO NEW SPEC_FWD_XFER2
C     *                             AND SPEC_BWD_XFER2.
C     *                           - REVISED CALLS TO NEW LEGF2,
C     *                             LEGBD2,LEGBP2,LEGBS2 TO SUPPORT
C     *                             32-BIT MPI.
C     *                           - DEFINITION OF QCTOFF NO LONGER
C     *                             DEFINED HERE BUT RATHER IN
C     *                             REVISED TRINFO4 AND PASSED OUT
C     *                             TO THIS ROUTINE.
C     *                           - TIMER CALCULATIONS NOW DONE BY
C     *                             SINGLE CALLED ROUTINE, "TIMER",
C     *                             WHICH SUPPORTS A 32-BIT DRIVER
C     *                             PROPERLY (VARIABLES NOW EXPLICIT
C     *                             REAL*8).
C     *                           - CORRECTION TO CALCULATION OF
C     *                             MPI_INT_SZ TO WORK PROPERLY IN
C     *                             BOTH REAL*4 AND REAL*8 MODES.
C     * AUG 22/2006 - M.LAZARE.   NEW MODEL VERSION:
C     *                           - CALLS SAVEACC3F INSTEAD OF SAVEACC3D.
C     *                           - CALLS INIT9F INSTEAD OF INIT9E,
C     *                             WHICH USES VARIABLES INSTEAD OF
C     *                             CONSTANTS AS ARGUMENTS TO
C     *                             INTRINSICS SUCH AS "MAX" AND "MIN".
C     *                           - CALLS COM15F INSTEAD OF COM13C,
C     *                             AND CALLS NEW VERSIONS OF ALL
C     *                             CORE ROUTINES.
C     *                           - CALLS NEW VERSION OF SDET3 (SDET4)
C     *                             WHICH NO LONGER PASSES OUT
C     *                             {COSSD,SINSD} (PASSED THROUGH
C     *                             COMMON BLOCK INSTEAD) AND THESE
C     *                             ARE REMOVED FROM THE CALL TO
C     *                             CORE15PF AND CORE15PF_2.
C     *                           - CALL TO NEW VERSION OF SPWCON
C     *                             (SPWCON10) TO DO PROPER SCOPING
C     *                             OF VARIABLES: REAL*8 FOR PHYSICS
C     *                             CONSTANTS AND NATIVE REAL FOR
C     *                             EVERYTHING ELSE. THE OUTPUT VARIABLES
C     *                             FVORT AND PII ARE NATIVE REAL AND
C     *                             USED ELSEWHERE IN DYNAMICAL CORE.
C     *                             NEW VERSIONS OF THE TRIG ROUTINES:
C     *                             {TRIGLX2,TRIGML4,TRIGML4A}, REPLACING
C     *                             {TRIGLX,TRIGML3,TRIGML3A}, AND NOW
C     *                             USED, WITH PII PASSED IN AND COMMON
C     *                             BLOCK "PARAMS" NO LONGER NEEDED AND
C     *                             THUS REMOVED.
C     *                           - CLEANUP OF MAM RADIATION: EVERYTHING
C     *                             HIDDEN IN NEW SUBROUTINE "MAMRAD_INIT"
C     *                             AND ALL REFERENCED COMMON BLOCKS
C     *                             (RADCONS,RADSIZE,MESH,THERDAT,THERSH,
C     *                              REGMESH) REMOVED.
C     *                           - PHYSICS WORKSPACE (WRK AND VA) AND
C     *                             ASSOCIATED POINTERS REMOVED. SO,
C     *                             NO CALL TO POINT15 AND CALLS TO
C     *                             NEW DECKS AND COMDECKS TO SUPPORT
C     *                             CHANGE (REFERENCES TO IVA AND
C     *                             IWRKPH ALSO REMOVED).
C     * MAY 18/2006 - M.LAZARE.   PREVIOUS VERSION GCM15E:
C     *                           - 4-BYTE CONSTANTS FOR MPI (0,1,3)
C     *                             DEFINED WITH UNIQUE NAMES AND IN
C     *                             ONE LOCATION, THEN PASSED IN CALLS
C     *                             TO MPI BROADCAST (2 CALLS).
C     *                             PREVIOUSLY, ONLY "ONE" WAS DEFINED
C     *                             AND USED (0_4 AND 3_4 WERE PASSED
C     *                             INSTEAD).
C     *                           - CALLS REVAMPED PHYSICFE.
C     *                           - CALLS TO NEW DECKS AND COMMON DECKS
C     *                             TO SUPPORT CVDU->CVMC.
C     *                           - TIMERS ADDED UNDER CONTROL OF "%df
C     *                             timers").
C     *                           - CALLS NEW "POINT15" SUBROUTINE
C     *                             CONSISTENT WITH CHANGES TO WORK FIELDS
C     *                             OF VARIOUS PHYSICS ROUTINES.
C     *                           - ADDED CALL TO NEW SUBROUTINE "TOPLW"
C     *                             IN SECTION 0 TO DEFINE "LWTOP" GLOBALLY.
C
C     ********************************************************************
C     * CANADIAN SPECTRAL GLOBAL ATMOSPHERIC G.C.M.                      *
C     * USING A PIECEWISE CONSTANT FINITE ELEMENT VERTICAL DISCRETIZATION*
C     * WITH GENERALIZED STAGGERING OF VARIABLES,                        *
C     * HYBRID VERTICAL COORDINATE WITH VARIABLE PRESSURE LEVEL          *
C     * AT WHICH THE UPPER BOUNDARY CONDITION APPLIED,                   *
C     * AND MOISTURE/TRACER VARIABLES AS Q, QHYB, SL3D OR SLQB.          *
C     ********************************************************************
C     *
C     * FILES...
C     *
C     * START  = INPUT INITIAL SPECTRAL FIELDS (OR RESTART FILE).
C     * PHYS   = INPUT INITIAL PHYSICS FIELDS.
C     * OUTGCM = OUTPUT FORECAST FIELDS.
C     * OUTCTM = CTEM OUTPUT FORECAST FIELDS.
C     * OUT3HR = 3HR OUTPUT FORECAST FIELDS.
C     * OUTSIT = SITE OUTPUT FORECAST FIELDS.
C     * RSTART = OUTPUT RESTART FILE.
C     * IA     = ATMOSPHERE TO OCEAN INTERACTIVE FILE.
C     * OUTEND = OUTPUT MULTI-LEVEL TENDENCY FIELDS (PHYSICS/DYNAMICS).
C     * OUTINV = OUTPUT FILE FOR INVARIANT FIELDS.
C     *
C     * CONTROL PARAMETERS...
C     *
C     * SG, SH = MID LAYER POSITIONS OF MOMENTUM AND THERMODYNAMIC VARIABLES.
C     * LAY    = DEFINITION OF LAYER INTERFACES POSITION FROM THE MID LAYERS
C     * COORD  = VERTICAL COORDINATE IS SIGMA OR ETA.
C     * PTOIT  = (PLID) PRESSURE (PA) WHERE UPPER BOUNDARY CONDITION APPLIED.
C     * MOIST  = MOISTURE VARIABLE MAY BE Q, QHYB, SL3D, SLQB.
C     * ITRVAR = TRACER   VARIABLE MAY BE Q, QHYB, SL3D, SLQB.
C     *
C     * THE MAIN ARRAYS HAVE VARIABLE DIMENSIONS AND THE CODE MUST BE
C     * PREPROCESSED BEFORE COMPILING **(USE PARMSUB TO PREPROCESS)**.
C     * A PROGRAM IS AVAILABLE TO COMPUTE THE APPROPRIATE SIZES USED IN
C     * THE PREPROCESSOR **(USE GCMPARM)**.
C
C     * THE MODEL CAN SAVE HEATING RATES AND/OR PHYSICS TENDENCIES
C     * THROUGH SPECIFICATION OF APPROPRIATE UPDATE DIRECTIVES. THE
C     * SAVING FREQUENCY IS CONTROLLED BY THE PARMSUB PARAMETER ISRAD.
C     *
C     * ONLY TWO TIME LEVELS OF SPECTRAL FIELDS ARE AVAILABLE IN CORE.
C     * PRECIP, SFC FLUXES, RADIATION FLUXES AND PHYSICS TENDENCIES ARE
C     * ACCUMULATED BETWEEN SAVE INTERVALS (NORMALIZED BY SAVE INTERVAL).
C     * PHYSICS FORCINGS TERMS ON MOMENTUM, TEMPERATURE AND MOISTURE ARE
C     * INCLUDED WITH FORWARD TIME STEP BY DOING I/O ON THE GRID SLICES
C     * OF THESE TENDENCIES.
C     *
C     * SINCE THE TRANSFORMS ARE VECTORIZED ACROSS VARIABLES BOUNDARIES
C     * CARE SHOULD BE EXERTED WHEN MOVING OR ADDING MEMBERS IN
C     * /SP/ AND /GR/.
C     *
C     * IF IOCEAN .NE.0 , SEA SURFACE TEMPERATURE ARE PRODUCED BY AN
C     *                   EXTERNAL OCEAN MODEL, THEN
C     * IF ICEMOD .NE.0 , AN INTERNAL INTERACTIVE SEA ICE SCHEME IS USED.
C     *
C     * ILG  = FIRST DIMENSION OF REAL (GRID) ARRAYS.
C     * ILH  = FIRST DIMENSION OF COMPLEX (FOURIER) ARRAYS,
C     *        ILH = ILG/2, EXACTLY.
C     * LONP = NUMBER OF DISTINCT LONGITUDES.
C     * LON1 = NUMBER OF LONGITUDES SAVED IN HISTORY FILE, LON1=LONP+1.
C=====================================================================
C     * DOCUMENTATION COMDECKS.
C
C     * EMISSIONS DATA.
C
#include "emissions_data_doc.h"
C=====================================================================
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      USE PSIZES_19
#if defined mam
      USE MAMRAD_SIZES
#endif
#if (defined(pla) && defined(pam))
      USE COMPAR
      USE SDPARM
#endif
#if defined use_cosp
      USE COSP_DEFS
#endif
#if defined with_solvar
      USE SOLVAR2
#endif
#if defined radforce
      USE RAD_FORCE2
#endif
#if defined with_MPI_ || defined with_COUPLED_
      USE MPI
#endif
#ifdef use_cancpl
      !--- cpl_agcm contains AGCM procedures used when coupled with CanCPL
      use cpl_agcm
#endif
      USE PHYS_PARM_DEFS, ONLY : pp_rdm_num_pert, 
     &                           pp_mam_damp_gw_time
#if defined relax
      USE RELAX_PARM_DEFS
#endif
#ifdef cf_sites
      USE CF_SITES_DEFS
#endif
      use agcm_checksum, only : init_agcm_checksum
      use agcm_checksum, only : checksum_dynamic_state
      USE TRACER_CORR_DEFS
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
      integer chksum_file_unit
#ifdef with_COUPLED_
#include "coupling_h.h"
#ifndef use_cancpl
#include "taginfo_h5.h"
#endif
C
      INTEGER*8 MSG(8)
      INTEGER*4 MSG_MPI
C
      LOGICAL LAST_LOOP
      DATA LAST_LOOP /.FALSE./
#endif

      EXTERNAL CCOPY
#if defined (agcm_ctem)
C
      INTEGER IYMD      	! Timestamp to use in output file (YYYYMMDD)
#endif
#if defined agcm_river_routing
C
C     * DIMENSIONS FOR RIVER ROUTING.
C
      REAL, DIMENSION(LONSL+1,NLAT) :: ROF,ROFO,FLND,FLKU
      REAL, DIMENSION(LONSL,NLAT)   ::
     1                        SLOPE,WIDTH,LENGTH,DIRECTION,GW_DELAY,GC,
     2                        LAT1X,LAT2X,LAT3X,LAT4X,LAT5X,LAT6X,LAT7X,
     3                        LON1X,LON2X,LON3X,LON4X,LON5X,LON6X,LON7X
#endif
#if defined timers
C
C     * CONTROL ARRAYS/VARIABLES FOR TIMERS.
C
      real*8 timer
      external timer
      character(10) big_ben(3)
      integer date_time(8)
C
      real*8 wc_saveinp,  wc_saveacc,  wc_savener,  wc_bndforc,
     1       wc_linspec,  wc_postlin,  wc_postdyn,  wc_postphs,
     2       wc_legfd  ,  wc_specfxd,  wc_cored  ,  wc_specbxd,
     3       wc_legbd  ,  wc_legfp  ,  wc_specfxp,  wc_corep  ,
     4       wc_specbxp,  wc_legbp  ,  wc_rrstart,  wc_wrstart,
     5       wc_rcoup  ,  wc_wcoup  ,  wc_agcm
      real*8 w1_saveinp,  w1_saveacc,  w1_savener,  w1_bndforc,
     1       w1_linspec,  w1_postlin,  w1_postdyn,  w1_postphs,
     2       w1_legfd  ,  w1_specfxd,  w1_cored  ,  w1_specbxd,
     3       w1_legbd  ,  w1_legfp  ,  w1_specfxp,  w1_corep  ,
     4       w1_specbxp,  w1_legbp  ,  w1_rrstart,  w1_wrstart,
     5       w1_rcoup  ,  w1_wcoup  ,  w1_agcm
      real*8 w2_saveinp,  w2_saveacc,  w2_savener,  w2_bndforc,
     1       w2_linspec,  w2_postlin,  w2_postdyn,  w2_postphs,
     2       w2_legfd  ,  w2_specfxd,  w2_cored  ,  w2_specbxd,
     3       w2_legbd  ,  w2_legfp  ,  w2_specfxp,  w2_corep  ,
     4       w2_specbxp,  w2_legbp  ,  w2_rrstart,  w2_wrstart,
     5       w2_rcoup  ,  w2_wcoup  ,  w2_agcm
#endif
C
C     * GET FIELDS.
C
#include "com15i.h"
C
C     * EQUIVILENT "LS","LH" ARRAYS FOR NEW SAVED GWD FIELDS.
C
      REAL LSB(ILEV),LHB(ILEV)
#include "compak12.h"
C
C     * TEMPORARY ARRAYS REQUIRED FOR INITIALIZATION AT KOUNT=0 ONLY.
C
      REAL ALSWPAK(IP0J), ALLWPAK(IP0J)
C
C     * TEMPORARY FIELDS FOR TRANSFORM FOR TT,EST,PT,CT,PST,PRESS,TRACT
C     * ARRAYS TO BE USED AS TEMPORARY SPACE BY THE TRANSFORMS
C     * (TO HOLD TRANSFORMED TENDENCIES PER TASK PRIOR TO SUMMATION).
C
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SPTP
C
C     * FOURIER ARRAYS FOR LEGENDRE TRANSFORM FROM SPECTRAL
C     * SPACE (PHYSICS/DYNAMICS).
C
      real, target  :: four1d(2, 5*ILEV+LEVS+
     +                           NTRACA*ILEV+
     1                           3, NLATD, ILHD)

      real, target  :: four1p(2, 5*ILEV+LEVS+
     +                           NTRACA*ILEV+
     1                           3, NLAT,   ILH)
C
C     * FOURIER ARRAYS FOR LEGENDRE TRANSFORM TO SPECTRAL
C     * SPACE (PHYSICS AND DYNAMICS).
C
      real, target  :: fourd1(2, 3*ILEV+LEVS+
     +                           NTRACA*ILEV+
     1                           2, NLATD, ILHD)

      real, target  :: fourd2(2, 3*ILEV+LEVS
     +                           +NTRACA*ILEV
     1                           ,  NLATD, ILHD)

      real, target  :: fourd3(2, 2*ILEV+LEVS
     +                           +NTRACA*ILEV
     1                           ,  NLATD, ILHD)
C
      real, target  :: fourp1(2, 3*ILEV+LEVS
     +                           +NTRACA*ILEV
     1                           ,  NLAT,   ILH)

#ifdef with_MPI_
C
C     * POINTERS.
C
      real, pointer :: four1dj(:,:,:,:), four1dm(:,:,:,:)
      real, pointer :: four1pj(:,:,:,:), four1pm(:,:,:,:)
      real, pointer :: fourd1j(:,:,:,:), fourd1m(:,:,:,:)
      real, pointer :: fourd2j(:,:,:,:), fourd2m(:,:,:,:)
      real, pointer :: fourd3j(:,:,:,:), fourd3m(:,:,:,:)
      real, pointer :: fourp1j(:,:,:,:), fourp1m(:,:,:,:)
      real, pointer :: sbuf(:)
#endif
C
C     * DYNAMIC MEMORY POINTERS FOR SCRATCH ARRAY "SC".
C
      REAL, ALLOCATABLE, DIMENSION(:) :: SC

      COMPLEX    PM    (RL),CM    (RL)
      COMPLEX    TM    (RL),ESM   (RS)
      COMPLEX    TRACM (RL,NTRACA)
      COMPLEX    PSM   (LA)
      COMPLEX    PHI   (RL)
      EQUIVALENCE (PM    ,PT   ),(CM    ,CT   )
      EQUIVALENCE (TM    ,TT   ),(ESM   ,EST  )
      EQUIVALENCE (PSM   ,PST  )
      EQUIVALENCE (T     ,PHI  )
      EQUIVALENCE (TRACM ,TRACT)

      COMPLEX    PMB   (RL),CMB   (RL)
      COMPLEX    TMB   (RL),ESMB  (RS)
      COMPLEX    TRACMB(RL,NTRACA)
      COMPLEX    PSMB  (LA)
      COMPLEX    HOSKF(LA),unitf(la)
#if defined (dynrhs)
c
c     * work arrays to store prognostic fields prior to dynamics.
c
      COMPLEX    PX    (RL),CX    (RL)
      COMPLEX    TX    (RL),ESX   (RS)
c
c     * arrays to store dynamics tendencies.
c
      COMPLEX    PTD   (RL),CTD   (RL)
      COMPLEX    TTD   (RL),ESTD  (RS)
#endif
#if defined (relax)
      complex truncf_p(LA),truncf_c(LA),
     1        truncf_t(LA),truncf_es(LA),
     2        truncf_ps(LA),tfwrk(LATOTAL)
C
C     * reanalysis data.
C
      COMPLEX    ANL_P(LA,ILEV,2),ANL_C(LA,ILEV,2)
      COMPLEX    ANL_T(LA,ILEV,2),ANL_ES(LA,LEVS,2)
      COMPLEX    ANL_PS(LA,2)
      COMPLEX TND_P(RL),TND_C(RL)
      COMPLEX TND_T(RL),TND_ES(RS)
      COMPLEX TND_PS(LA)
C     * climatological spectral tendencies (empirical corrections)
      COMPLEX    ANC_P(LA,ILEV,2),ANC_C(LA,ILEV,2)
      COMPLEX    ANC_T(LA,ILEV,2),ANC_ES(LA,LEVS,2)
      COMPLEX    ANC_PS(LA,2)
      COMPLEX TNC_P(RL),TNC_C(RL)
      COMPLEX TNC_T(RL),TNC_ES(RS)
      COMPLEX TNC_PS(LA)
C
C     * vertical structure data.
C
      real fgprof_p(ilev),fgprof_c(ilev)
      real fhprof_t(ilev),fhprof_e(levs)
c SST/sea-ice
c     ocean ref data 24hr end points
      real REF_SST(IP0J,2),REF_SICN(IP0J,2),REF_SIC(IP0J,2)
c     interpolated to the time step values
      real OBS_SST(IP0J),OBS_SICN(IP0J),OBS_SIC(IP0J)
c     tendencies due to delta SST:
c     TBEG - model=water, obs=water
c     TBEI - model=water, obs=ice,
c     TBES - model=ice,   obs=water,
c     TBEF - model=ice,   obs=ice. TBEF is effectively zero since temp under ice is the same
      real TND_TBEG(IP0J),TND_TBEI(IP0J),TND_TBES(IP0J)
c     climatological tendencies due to delta SST
      real TNC_TBEG(IP0J),TNC_TBEI(IP0J),TNC_TBES(IP0J)

c     tendencies due to delta SIC:
c     SBEG - model=ice,   obs=ice.
c     SBEI - model=water, obs=ice,
c     SBES - model=ice,   obs=water,
c     SBEF - model=water, obs=water. SBEF is effectively zero since no ice
      real TND_SBEG(IP0J),TND_SBEI(IP0J),TND_SBES(IP0J)
c     climatological tendencies due to delta SIC
      real TNC_SBEG(IP0J),TNC_SBEI(IP0J),TNC_SBES(IP0J)

c SOIL
c     land ref data 24hr end points
      real REF_TG1(IP0J,2),REF_WG1(IP0J,2)
c     interpolated to the time step values
      real OBS_TG1(IP0J),OBS_WG1(IP0J)
c     tendency first soil level
      real TND_TG1(IP0J),TND_WG1(IP0J)
c     climatological tendency due to delta TG1 and delta WG1
      real REC_TG1(IP0J,2),REC_WG1(IP0J,2)
      real TNC_TG1(IP0J),  TNC_WG1(IP0J)
#endif
C
C     * IMPLICIT ARRAYS AND UTILITY ARRAYS.
C
      REAL RNS2LA(LA)
      REAL   AM (ILEV,ILEV)
      REAL   BM (ILEV,ILEV)
      REAL   CMM(ILEV,ILEV)
      REAL  OSII(LMTOTAL,ILEV,ILEV), DEL2(LMTOTAL)
      REAL  OSIILA(LA,ILEV,ILEV), DEL2LA(LA)

      REAL  TOTENER(ILEV,7),  TOTENERJ(ILEV,7,NTASK_P)

      REAL TRACOL (ILEV,NTRAC)
      REAL TRACOLJ(ILEV,NTRAC,NTASK_P)

      REAL TFICQL (ILEV)
      REAL TFICQJ (ILEV,NTASK_P)
      REAL  QMOM(ILEV),  QMOMJ(ILEV,NTASK_P)
      REAL  SCAL(ILEV),  SCALJ(ILEV,NTASK_P)

      REAL TTOT  (NTRAC), TSCM(NTRAC)
      REAL TFICX (NTRAC)
      REAL TFICXL (ILEV,NTRAC), TPHSXL(ILEV,NTRAC)
      REAL TFICXJ (ILEV,NTRAC,NTASK_P), TPHSXJ(ILEV,NTRAC,NTASK_P)
      REAL TMOM (ILEV,NTRAC), TMOMJ (ILEV,NTRAC,NTASK_P)
      REAL TSCAL(ILEV,NTRAC), TSCALJ(ILEV,NTRAC,NTASK_P)
C
C     * LEVEL INFORMATION FOR CLASS, OXIDANTS AND OZONE.
C
      INTEGER LC(ICAN+1), LG(IGND), LO(LEVOZ), LOCHEM(LEVOZC), LX(LEVOX)
      INTEGER LCT(NTLD*ICANP1),LGT(NTLD*IGND),LCTEM(NTLD*ICTEMP1),
     1        LCTG(NTLD*IGND*ICAN), LCTEMG(NTLD*IGND*ICTEM)
      INTEGER LSW(NBS), LLW(NBL)
      INTEGER LSWT(IM*NBS),LLWT(IM*NBL)
      INTEGER LF(LEVWF)
      INTEGER LAIR(LEVAIR)
      INTEGER LTKET(IM*ILEV)
C
C     * LEVEL INFORMATION FOR STRATOSPHERIC AEROSOLS
C
      INTEGER LSA(LEVSA)

C     * 8 byte variables to hold time in years info used by interpolation
      REAL*8 :: steps_per_year, steps_this_year, curr_time

C     * logical switch used to flag interpolation of GHG time series
      LOGICAL :: interp_ghgts=.false.
#if (defined(radforce) || defined(rad_flux_profs))
      INTEGER LR(LEVRF)
#endif

C     * ICOM IS I/O BUFFER SPACE ONLY. ICOMSC IS USED FOR SCRATCH (WORK)
C     * ARRAYS. THIS IS DIFFERENT FOR PREVIOUS VERSIONS WHERE SC() WAS
C     * PART OF ICOM.
C
C     * COMMON BLOCK TO HOLD INDEX OF TRACERS.
C
#if (defined(pla) && defined(pam))
      COMMON /ITRIND/ ILWC,IIWC,IDMS,ISO2,IHPO,IH2O
      COMMON /ITRIND/ ISO4,IBCO,IBCY,IOCO,IOCY,ISSA,ISSC,IDUA,IDUC
      COMMON /ITRIND/ IA01,IA02,IA03,IA04,IA05
      COMMON /ITRIND/ IA06,IA07,IA08,IA09,IA10
      COMMON /ITRIND/ IA11,IA12,IA13,IA14,IA15
      COMMON /ITRIND/ IA16,IA17,IA18,IA19,IA20
      COMMON /ITRIND/ IA21,IA22,IA23,IA24,IA25
      COMMON /ITRIND/ IA26,IA27,IA28,IA29,IA30
      COMMON /ITRIND/ IA31,IA32,IA33,IA34,IA35
      COMMON /ITRIND/ IA36,IA37,IA38,IA39,IA40
      COMMON /ITRIND/ IA41,IA42,IA43,IA44,IA45
      COMMON /ITRIND/ IA46,IA47,IA48,IA49,IA50
      COMMON /ITRIND/ IGS6,IGSP
#else
      COMMON /ITRIND/ ILWC,IIWC,IDMS,ISO2,ISO4,IHPO
      COMMON /ITRIND/ IBCO,IBCY,IOCO,IOCY,ISSA,ISSC,IDUA,IDUC
      COMMON /ITRIND/ IH2O
#endif
      COMMON /ITRIND/ ICO2
C
      COMMON /ISTIND  / IULAK, IRLWT, IRLIC, IOWAT, IOSIC
C
C     * COMMON BLOCK TO HOLD INDEX OF TILES.
C
      INTEGER ILTNAM,IKTNAM,IWTNAM
      COMMON /ILTILE/ ILTNAM (NTLD)
      COMMON /IKTILE/ IKTNAM (NTLKD)
      COMMON /IWTILE/ IWTNAM (NTWT)
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
c
c     * Common block to hold interpolated lowlevel co2 mmr
c     * value under this option, passed to physics.
c
      common /lowlco2/ offset_co2_mmr_lowlev,
     1                 offset_co2_mmr_lowlevp
#endif
#endif
C
      COMMON /ICOM/ IBUF(8), IDAT(IP0F)
C
C     * "WRKS" USED TO BE IN THE "VHOLD2" COMMON BLOCK WITH SIZE
C     * DETERMINED BY GCMPARM. IT IS NOT USED ANYMORE IN THE I/O
C     * ROUTINES AND WAS MAINLY REQUIRED FOR NON-INTERACTIVE
C     * CLOUDS MANY YEARS AGO. RATHER THAN CHANGE ALL THE CALLS TO
C     * PKGR,UPGR,UPGG AND PKZEROS2, WE NOW SIMPLY GIVE IT A SIZE OF
C     * ONE AND TAKE IT OUT OF A COMMON BLOCK WHICH IMPEDES EFFECTIVE
C     * PARALLELIZATION.

      REAL WRKS(1)
      REAL GLL(NGLL)
      INTEGER KFIRST(LM+1),KLAST(LM+1),NFIRST(LM+1)
#if defined (agcm_ctem)
#include "ctem_time.h"
#endif

C     * RSMXSZ COMMON BLOCK HOLDS THE MAXIMUM SIZE OF ALL RESTART INPUT
C     * RECORDS IN THE GCM, CORRESPONDING TO ((LONSL+1)*ILAT+8).

      COMMON /RSMXSZ/ LREC8

C     * I/O ARRAY FOR SAVES TO OCEAN INTERACTIVE FILE (AT END OF JOB).
C     * NOTE THAT THE SIZE OF "JDAT" MUST BE TWICE THAT OF "OCDATA"
C     * IN ORDER TO WORK PROPERLY ON 32-BIT MACHINES RUNNING IN 64-BIT
C     * REAL MODE.

      COMMON /JCOM  / JBUF(8),JDAT(8)
      REAL OCDATA(4)
C
C     * COMMON BLOCK FOR MOISTURE CONSERVATION (MOIST.EQ."   Q").
C
      COMMON /CONSQL/QSRCRATL(ILEV)
C
C     * COMMON BLOCK FOR TRACER CONSERVATION (ITRVAR.EQ."   Q").
C
      COMMON /CONSTRL/XSRCRATL(ILEV,NTRAC)
C
C     * PHYSICS ZONAL AVERAGE OZONE CROSS-SECTION ARRAYS AND WORKSPACE.
C
      REAL, ALLOCATABLE :: OZZX(:), OZZXL(:)
C
C     * COMMON BLOCK FOR ABSORBER MIXING RATIOS
C     * THIS IS USED IN THE DRIVER TO STORE THE MMR VALUE INTO THE
C     * (0,0) COEFFICIENT OF SPECTRAL CO2 FOR THE INVERSE CALCULATION
C     * (ONLY) OF THE CARBON CYCLE.
C
      REAL :: RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113, RMF114
      COMMON /TRACE / RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113,
     1                RMF114
!$OMP THREADPRIVATE (/TRACE/)
C
C     * RADIATION CONSTANTS
C
      REAL   N2O_PPM
      COMMON /RADCON/ SOLAR_C, CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM,
     1                F12_PPM, F113_PPM, F114_PPM
C
C     * COMMON DECK TO HOLD SIZE TO "SLICE" THROUGH TRANSFORMS.
C
      COMMON /ITRANS/ MAXLOT
C
C     * COMMON BLOCKS TO HOLD INFORMATION PERTINENT TO MPI.
C     * IN PARTICULAR, THIS IS SHARED WITH THE I/O ROUTINES (FOR INPUT).
C     * THESE VARIABLES ARE DEFINED IN SECTION 0.
C
      INTEGER*4 MYNODE
      COMMON /MPINFO/ MYNODE
      INTEGER*8 ILATX
      COMMON /MPILAT/ ILATX
C
C     * COMMON BLOCK TO HOLD THE NUMBER OF NODES AND COMMUNICATOR.
C
      INTEGER*4 NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE, MY_REAL_TYPE,
     1          MY_INT_TYPE
      COMMON /MPICOMM/ NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE,MY_REAL_TYPE,
     1                 MY_INT_TYPE
C
C     * INTEGER WORK ARRAYS FOR INTERNAL MPI TRANSFER ROUTINES.
C
      INTEGER*4 SZ(NNODEX),SOFFSET(NNODEX),ROFFSET(NNODEX)
C
C     * ON THE IBM, THE MPI_INTEGER IS 32 BITS.  MPI_INT_SZ IS THE NUMBER OF
C     * MPI_INTEGERs THAT COMPRISE AN INTEGER SO NORMALLY MPI_INT_SZ
C     * IS 2.  THAT IS THERE ARE 2 32 BIT INTEGERS IN A 64-BIT INTEGER.
C
      INTEGER*4 MPI_INT_SZ
      COMMON /MPISIZE/ MPI_INT_SZ
C
C     * SIZE IN BYTES FOR REAL and INTEGER (must be int*4 for IBM MPI).
C
      INTEGER*4 NBYTE_REAL, NBYTE_INT, NUM, XFERTYPE
      INTEGER*4 ZERO_4, ONE_4, THREE_4
      INTEGER*4 COUNTS(0:12), ADDR(0:12), MPITYP(0:12)

      TYPE XFER_T
         SEQUENCE
         REAL    :: TFICQJ(ILEV,NTASK_P)
         REAL    :: TOTENERJ(ILEV,7,NTASK_P)
         REAL    :: TRACOLJ(ILEV,NTRAC,NTASK_P)
         REAL    :: TFICXJ(ILEV,NTRAC,NTASK_P)
         REAL    :: TPHSXJ(ILEV,NTRAC,NTASK_P)
         REAL    :: QMOMJ(ILEV,NTASK_P)
         REAL    :: SCALJ(ILEV,NTASK_P)
         REAL    :: TMOMJ(ILEV,NTRAC,NTASK_P)
         REAL    :: TSCALJ(ILEV,NTRAC,NTASK_P)
         REAL    :: BWGK(NTASK_P)
         REAL    :: QFSO(NTASK_P)
         REAL    :: XSFX(NTRAC,NTASK_P)
         REAL    :: XTVI(NTRAC,NTASK_P)
      END TYPE XFER_T
      REAL*8 XSFXT(NTRAC),XSFXTC(NTRAC)
      REAL*8 XTVIT(NTRAC),XTVIT0(NTRAC), XSFXCORR(NTRAC)
      COMMON /XSFXCORR/ XSFXT,XSFXTC,XTVIT0,XTVIT,XSFXCORR

      TYPE (XFER_T), POINTER :: XFER, XF_PTR
      TYPE (XFER_T), POINTER :: TOTXFER(:)
C
C     * LVECT CONTROLS VECTORIZATION OF TRANSFORMS ACROSS VARIABLES.
C     * ENVELOP INDICATES WHETHER ENVELOPE OROGRAPHY FIELD IS TO BE USED
C     *         (SHOULD ALWAYS BE TRUE, SINCE OLD GRAVITY WAVE DRAG
C     *          SCHEME HAS BEEN REMOVED!).
C     * DOPHYS DETERMINES WHETHER PHYSICS ROUTINE IS CALLED OR NOT.
C     * IDIV CONTROLS USE OF T=0 DIVERGENCE.
C     * FP,...,FS ARE TIME FILTER COEFFICIENTS.
C     * LTF2 IS LOGICAL SWITCH FOR CENTRED TIMESTEP (LTF2=.TRUE.).
C
      LOGICAL LVECT, ENVELOP, DOPHYS, DODYN
      LOGICAL GSPONG, GNOGWDS, GNOGWDH, GNOGWDM, LMAM
      LOGICAL LSSP, LSGG, LSRAD, LSBEG, LSDAY, LSTR, LSHF, LCSW, LCLW,
     +        LS3HR, LSCOSP, LSEMON, LSST
      LOGICAL LSINST_EXTRAGWD
      LOGICAL IDIV, LTF2
      LOGICAL :: OK
C
C     * ALL MPI integers must be INTEGER*4.
C
#ifdef use_cancpl
      !--- Temporary space for agcm grid info
      real(kind=8) :: lon_coord(lonsl), lat_coord(nlat)
      real(kind=8) :: gauss_wgt(nlat)
      real(kind=8) :: cell_area(lonsl,nlat)
#endif
      real(kind=8), parameter :: earth_radius = 6.37122e6
#ifdef biogeochem
      logical, parameter :: with_biogeochem = .true.
#else
      logical, parameter :: with_biogeochem = .false.
#endif
#ifdef agcm_river_routing
      logical, parameter :: with_agcm_river_routing = .true.
#else
      logical, parameter :: with_agcm_river_routing = .false.
#endif
      logical :: cf_sites_flag
C
C     * TIME FILTER COEFFICIENTS.
C
      DATA FP     /   0.05/
      DATA FC     /   0.05/
      DATA FT     /   0.05/
      DATA FPS    /   0.05/
      DATA FS     /   0.05/
      DATA FX     /   0.05/

      DATA SCRIT  / 0.100 /
      DATA IGWD   /1/
      DATA IDIV   /.TRUE./
      DATA LVECT  /.TRUE./
      DATA ENVELOP/.TRUE./
#if defined (agcm_ctem)
C
      INTEGER START_DAYS_OF_MONTHS(12)
      DATA START_DAYS_OF_MONTHS /1,32,60,91,121,152,182,213,244,274,
     &305,335/
#endif
#if defined mam

C     * IN MAM MODE GSPONG=TRUE/FALSE MEANS NON-ZONAL SPONG ON/OFF
C     * PUT LMAM=.FALSE. WITH LONG TIME STEP TO KEEP ROOF DRAG AND
C     * ALLOW LONGER TIME STEP.
C     * "NAZMTH" IS THE NUMBER OF AZIMUTHS FOR THE HINES NON-OROGRAPHIC
C     * GWD SCHEME AND "NHAR" IS THE NUMBER OF HARMONICS FOR THE
C     * MEDVEDEV-KLASSEN NON-OROGRAPHIC GWD SCHEME.
C
C     * FOR SCINOCCA NON-ORO SCHEME:
C     * NCDIM - NUMBER OF PHASE SPEEDS USED TO DISCRETIZE THE SPECTRUM.
C     * NADIM - NUMBER OF AZIMUTHAL DIRECTIONS.
C

      DATA LMAM    /.TRUE./
      DATA GSPONG  /.TRUE./
      DATA GNOGWDS /.TRUE./
      DATA GNOGWDH /.FALSE./
      DATA GNOGWDM /.FALSE./
      DATA NAZMTH,NHAR /8,15/
      DATA NCDIM,NADIM /15,4/
#endif
#ifndef mam

C     * GSPONG TURNS ON/OFF OLD ROOF DRAG
C     * AND NAZMTH,NHAR,NCDIM,NADIM ARE NOT USED.

      DATA LMAM    /.FALSE./
      DATA GSPONG  /.TRUE./
      DATA NAZMTH,NHAR /8,15/
      DATA NCDIM,NADIM /15,4/
#endif

      DATA DOPHYS /.TRUE./
      DATA ALFMOD/1.0/
      DATA PTMIN  /  1.E-10/
      DATA TREF   /  300.00/
+#ifdef mam
      DATA TREF   /  1500.00/
+#endif      
      DATA PSREF  /  80000./
C
      DATA RLIM   /  0.025/
      DATA RHOW   /  1.0E3/
      DATA RHOICE /0.917E3/
C
C     * PARAMETERS FOR ADDITIONAL PLA TRACERS.
C
      LOGICAL :: KCOAGD,KACTD,KRAD,PFFRC
      INTEGER :: NTRACP
      INTEGER, DIMENSION(NTRAC) :: IAINDT
      INTEGER, ALLOCATABLE, DIMENSION(:) :: IAIND
#if defined use_cosp
      INTEGER :: LLIDAR, LRADAR, LLIDARTEMP
      COMMON /LVCOSP/ LLIDAR(LEV_COSP_MAX), LRADAR(LEV_COSP_MAX),
     +                LLIDARTEMP(TEMP_COSP_MAX)
#endif
c
c     * common block to hold switches controlling bit-for-bit for development
c     * testing against CMIP6. A value of unity means use code that should give
c     * bit-for-bit compared to CMIP6 (needs to be verified before testing new code!).
c     * Ultimately, this will be replaced by a namelist, and discarded once a new
c     * development version is ready for prime-time.      
c
      integer :: ibfb, ibfb_froot, itke
      common /ibfb0/ ibfb
      common /ibfb1/ ibfb_froot
c
c     * common block to hold switch to control whether TKE is active (itke=1) or
c     * not (itke=0).
c      
      common /ivrt / itke
c      
      data ibfb,ibfb_froot,itke /1,1,0/
C
c     * For random number generation:
C     * We first prime an array RANDUMB that is NLON*NLAT large
C     * and then put it into the "ISEED" PAK array. This is then
C     * used by the ROW array to seed the RNG in the physics where needed.
C
      REAL, DIMENSION(LONSL+1,NLAT) :: RANDUMB
      INTEGER, DIMENSION(IP0J) :: ISEED
      REAL*8 :: RMAX_INT, R_ONE, RANDOM_LOC
C
C     * ARRAYS FOR COMMUNICATION WITH COUPLER_IN/OUT
C
      REAL*8, DIMENSION(IP0J) ::
     +     GTPAT8,SICPAK8,SICNPAK8,SNOPAT8,FCOOPAK8,
     +     RFLNDPAK8

#if defined cf_sites
      CHARACTER(LEN=4) :: VAR_NAME
! DEFINED AS IN PUTGGB3 FOR UP TO T213 GRID
! HOLDS GATHERED STATION LOCATIONS
      REAL, TARGET  :: FLONDPAK(205120)
      REAL, TARGET  :: FLONUPAK(205120)
      REAL, TARGET  :: FLATDPAK(205120)
      REAL, TARGET  :: FLATUPAK(205120)
#endif

C======================================================================
#include "comopen10.h"
      CALL CPU_TIME(SECM0)
      open(5,file='modl.dat')
C
C     * PERFORM CONSISTENCY CHECKS ON "PARMSUB" PARAMETERS AND CALCULATE
C     * IPID WORK SPACE DIMENSIONS.
C
      CALL INPARMS_16(IPID)
C
C     * 4-BYTE VALUE OF BASIC INTEGERS FOR MPI_ALLGATHER CALLS.
C
      ZERO_4  = 0
      ONE_4   = 1
      THREE_4 = 3
C
C     * DETERMINE WHAT NODE WE ARE ON.
C
      MYNODE = 0
      NNODE  = 1
#ifdef with_MPI_
#ifndef with_COUPLED_
      AGCM_COMMWRLD = MPI_COMM_WORLD
#endif
#endif
#ifdef with_COUPLED_
C
C     * Who am I and how many processes?
C
      call MPI_Comm_rank ( MPI_COMM_WORLD, me, ierr)
      call MPI_Comm_size ( MPI_COMM_WORLD, mpiproc, ierr)
C

#ifdef use_cancpl
      call define_group('atm', agcm_commwrld, group_member=member)
      coupler=cpl_master
      atmos=atm_master
      ocean=ocn_master
#else
      atm_rank_min = mpiproc
      atm_rank_max = 0
      ocn_rank_min = mpiproc
      ocn_rank_max = 0
      cpl_rank_min = mpiproc
      cpl_rank_max = 0

      !***
      !*** each processor broadcasts its model to all the processors
      !*** in the coupled domain
      !***

      do proc=0,mpiproc-1
        if (proc.eq.me) then
          cmodel = 'atm'
          icolor = 2
          ikey = 2
        else
          cmodel = 'unk'
        endif

        call MPI_BCAST(cmodel, THREE_4, MPI_CHARACTER, proc,
     &                 MPI_COMM_WORLD, ierr)

        select case(cmodel)
        case ('atm')
          atm_rank_min = min(atm_rank_min, proc)
          atm_rank_max = max(atm_rank_max, proc)
        case ('ocn')
          ocn_rank_min = min(ocn_rank_min, proc)
          ocn_rank_max = max(ocn_rank_max, proc)
        case ('cpl')
          cpl_rank_min = min(cpl_rank_min, proc)
          cpl_rank_max = max(cpl_rank_max, proc)
        case default
          write(6,*) 'Unknown model '
     +,                    cmodel,' in coupled model domain'
          write(6,*) 'Model must be atm, cpl, ocn'
          stop
        end select

      end do
C
C     * DEFINE TASKS FOR POINT-TO-POINT COMMUNICATIONS.  ASSUME THE
C     * FIRST PROCESSOR IN EACH MODULES IS THE TASK THAT WILL
C     * COMMUNICATE MODEL MESSAGES
C
      coupler=cpl_rank_min
      atmos=atm_rank_min
      ocean=ocn_rank_min

      if (me.eq.atmos) ikey = 1
C
C     * GIVE A MODEL LABEL TO ALL THE PROCESSORS
C
      do proc=0,mpiproc-1
       if ((proc.le.cpl_rank_max).and.(proc.ge.cpl_rank_min))
     +         member(proc)='coupler '
       if ((proc.le.atm_rank_max).and.(proc.ge.atm_rank_min))
     +         member(proc)='atmos   '
       if ((proc.le.ocn_rank_max).and.(proc.ge.ocn_rank_min))
     +         member(proc)='ocean   '
      enddo

      call MPI_COMM_SPLIT(MPI_COMM_WORLD,icolor,ikey,
     +                    AGCM_COMMWRLD,IERR)
#endif
#endif
#if defined with_MPI_ || defined with_COUPLED_
      CALL MPI_COMM_RANK(AGCM_COMMWRLD, MYNODE, IERR)
      CALL MPI_COMM_SIZE(AGCM_COMMWRLD, NNODE,  IERR)
C
C     * MUST SET THE REAL AND COMPLEX TYPES USED.
C
      MY_CMPLX_TYPE = MPI_DOUBLE_COMPLEX
      MY_REAL_TYPE  = MPI_DOUBLE_PRECISION

      IF (MACHINE .NE. INTSIZE) THEN
        MY_CMPLX_TYPE = MPI_COMPLEX
        MY_REAL_TYPE  = MPI_REAL
      ENDIF
      MY_INT_TYPE     = MPI_INTEGER
      CALL MPI_TYPE_EXTENT(MY_REAL_TYPE, NBYTE_REAL, IERR)
      CALL MPI_TYPE_EXTENT(MPI_INTEGER,  NBYTE_INT,  IERR)
      MPI_INT_SZ = (3 - MACHINE)
      IF (INTSIZE.NE.1) CALL XIT('GCM', -1)

C     * MPI TYPE INFO for TFICQJ

      NUM = 0
      COUNTS(NUM) = ILEV * NTASK_P
      ADDR(NUM)   = 0
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TOTENERJ

      COUNTS(NUM) = ILEV * 7 * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TRACOLJ

      COUNTS(NUM) = ILEV * NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TFICXJ

      COUNTS(NUM) = ILEV * NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TPHSXJ

      COUNTS(NUM) = ILEV * NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for QMOMJ

      COUNTS(NUM) = ILEV * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for SCALJ

      COUNTS(NUM) = ILEV * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TMOMJ

      COUNTS(NUM) = ILEV * NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for TSCALJ

      COUNTS(NUM) = ILEV * NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for BWGK

      COUNTS(NUM) = NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for QFSO

      COUNTS(NUM) = NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for XSFX

      COUNTS(NUM) = NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1

C     * MPI TYPE INFO for XTVI

      COUNTS(NUM) = NTRAC * NTASK_P
      ADDR(NUM)   = ADDR(NUM-1) + COUNTS(NUM-1)*NBYTE_REAL
      MPITYP(NUM) = MY_REAL_TYPE
      NUM = NUM+1
C
      CALL MPI_TYPE_STRUCT(NUM, COUNTS, ADDR, MPITYP, XFERTYPE, IERR)
      CALL MPI_TYPE_COMMIT(XFERTYPE, IERR)

      call init_agcm_checksum(AGCM_COMMWRLD, atmos, mynode)
#endif
C
C     * The following will always allocate at least 1 entry in TOTXFER
C     * So the right thing will happen when MPI/NO-MPI.
C
      ALLOCATE(TOTXFER(NNODE))
      XFER => TOTXFER(1)
      IF (NNODE > 1) ALLOCATE(XFER)
C
      NUEM=0
      NUVT=0
      NUTP=0
      IEXPLVOL=0
#if defined explvol
      IEXPLVOL=1

C     * READ THE STRATOSPHERIC AEROSOL NAMELIST

      CALL INIT_VTAU_SCENARIO(IREFYRV,IREFMNV,MYNODE,IVTAU,IOFFYRV)

C
C     * OPEN THE FILE CONTAINING VOLCANIC OPTICAL DEPTH VALUES
C
      NUVT=NEWUNIT(70)
      OPEN(NUVT,FILE='VTAU',FORM='UNFORMATTED')
C
C     * OPEN A FILE CONTAINING TROPOPAUSE PRESSURE CLIMATOLOGY
C
      NUTP=NEWUNIT(70)
      OPEN(NUTP,FILE='TROPC',FORM='UNFORMATTED')
#endif
C
#if defined (agcm_ctem)
C
C     * OPEN THE INPUT CTEM RESTART FILE.
C
      LUTS=NEWUNIT(70)
      OPEN(LUTS,FILE='OLDTS',FORM='UNFORMATTED')
C
C     * OPEN THE CTEM AN FILE.
C
      NUCTEMAN=NEWUNIT(70)
      OPEN(NUCTEMAN,FILE='CTEM_AN_FILE',FORM='UNFORMATTED')
C
C     * OPEN THE LAND-USE-CHANGE INPUT FILE.
C
      NULUC=NEWUNIT(70)
      OPEN(NULUC,FILE='LNDCVR18502100',FORM='UNFORMATTED')
C
C     * ASSIGN THE OUTPUT CTEM RESTART FILE UNIT NUMBER,
C     * FOR "OUTTS", IE "..._ts".
C
      NUTS=NEWUNIT(70)
#endif
#if defined agcm_river_routing
C
C     * OPEN THE FILE CONTAINING RIVER-ROUTING TARGET INFO.
C
      NURT=NEWUNIT(80)
      OPEN(NURT,FILE='TARGET',FORM='UNFORMATTED')
#endif
#if defined carbon
#ifndef specified_co2
C
C     * READ THE SURFACE ANTHROPOGENIC CO2 EMISSIONS NAMELIST
C
      CALL INIT_EM_CO2_SCENARIO(IREFYRE,IREFMNE,MYNODE)
C
C     * OPEN THE FILE CONTAINING SURFACE ANTHROPOGENIC EMISSIONS VALUES
C
      NUEM=NEWUNIT(80)
      OPEN(NUEM,FILE='EMCO2S',FORM='UNFORMATTED')
#endif
#endif

C
C     * READ/INTIIALIZE THE SITE INFORMATION IF NECESSARY
C
#ifdef cf_sites
      CF_SITES_FLAG=.TRUE.
#else
      CF_SITES_FLAG=.FALSE.
#endif
      CALL INIT_CF_SITES(MYNODE,CF_SITES_FLAG)

C
C     * READ/INTIIALIZE THE TRACER CORRECTION INFORMATION
C
      inquire(file='PHYS_PARM',exist=ok)
      PHYS_PARM_IU=newunit(0)
      write(6,*) 'GCM18 PHYS_PARM_IU: ', PHYS_PARM_IU
      if (ok) then
          open(PHYS_PARM_IU,file='PHYS_PARM',form='formatted', 
     1         action='READ')
      endif
       
      CALL INIT_TRACER_CORR(MYNODE)

C---------------------------------------------------------------------
C     * SECTION 0. READ MODEL CONTROLS AND INITIALIZE CONSTANTS.
C                  SET BUFFER UNITS AND GRID SLICE DIMENSION SIZES.
C
C     * SET PARAMETER WHICH CONTROLS THE SIZE IN WHICH THE TRANSFORMS
C     * ARE "SLICED".
C
      IF(NLATJ.LE.2 .OR. NLATJD.LE.2) THEN
        MAXLOT=32
      ELSE
        MAXLOT=256
      ENDIF

      IF (NNODEX .NE. NNODE)     CALL XIT('GCM',-2)

C
C     * ENSURE TRANSFORM ROW SIZE IS AT LEAST AS BIG AS THAT FOR GENERAL
C     * COMPUTATIONS.
C
      IF(ILG.GT.ILG_TP)                   CALL XIT('GCM',-3)
C
C
C     * ENSURE TRANSFORM ROW SIZE IS AT LEAST AS BIG AS THAT FOR GENERAL
C     * COMPUTATIONS.
C
      IF(ILGD.GT.ILG_TD)                   CALL XIT('GCM',-4)
C
C     * SET VALUE FOR USE IN "MPILAT" COMMON BLOCK, EQUIVILENT TO ILAT.
C     * THIS IS NECESSARY BECAUSE ILAT IS DEFINED IN A PARAMETER STATEMENT.
C
      ILATX=ILAT
C
C     * SET ITRAC TO ONE, SINCE ALWAYS RUNNING WITH TRACERS.
C
      ITRAC = 1
C
      CALL INGCM12 (NUSP,SG,SH,SEC2,KFINAL,AVGPS,LEVOZ,ILEV,LEVS,
     1              NTRAC,ITRVAR,XSRCRAT,XSRCRM1,
     2              XPP,XP0,XPM,TFICXM,XSRC0,XSRCM,XSCL0,XSCLM)
C

#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
C
C         * READ-IN ADDITIONAL DATA RECORD FOR "specified_anncycle_co2_lowlev"
C         * OPTION.
C         * THIS WILL ONLY NOT BE FOUND IF RUNNING FROM A RESTART
C         * FILE WHICH WAS GENERATED BEFORE THIS OPTION WAS
C         * ADDED. IN THAT CASE, REWIND THE FILE SO THAT THE SPECTRAL
C         * DATA CAN BE SUCCESSFULLY FOUND IN THE RESTART SUBROUTINE.
C
          CALL GETFLD2(NUSP,GLL,NC4TO8("DATA"),-1,-1,4,IBUF,NGLL,OK)
          IF (.NOT. OK)                              THEN
             IF(MYNODE.EQ.0)  PRINT *, '0NO OFFSET IN RESTART FILE!'
             OFFSET_CO2_MMR_LOWLEV  = 0.
             OFFSET_CO2_MMR_LOWLEVP = 0.
             REWIND NUSP
          ELSE
             OFFSET_CO2_MMR_LOWLEV  = GLL(1)
             OFFSET_CO2_MMR_LOWLEVP = GLL(2)
             IF(MYNODE.EQ.0)  PRINT *, '0OFFSET IN RESTART FILE = ',
     1                        OFFSET_CO2_MMR_LOWLEV,
     2                        OFFSET_CO2_MMR_LOWLEVP
          ENDIF
#endif
#endif
C     * ABORT IF READ-IN VALUES OF LONSL AND NLAT (IN COMMON BLOCK "SIZES")
C     * ARE NOT THE SAME AS THOSE DEFINED THROUGH GCMPARM.
C
      IF(LONSL.NE.LONSLX)                             THEN
         PRINT *, '0LONSL,LONSLX = ',LONSL,LONSLX
         CALL XIT('GCM',-6)
      ENDIF
C
      IF(NLAT.NE.NLATX)                             THEN
         PRINT *, '0NLAT,NLATX = ',NLAT,NLATX
         CALL XIT('GCM',-7)
      ENDIF

#if defined relax
C     * SET ALL RELAXATION PARAMETERS THAT SHOULD BE DEFINED IN THE
C     * RELAX_PARM NAMELIST IN THE PHYS_PARM FILE.

      call init_relax_parm(mynode)
C
C     Spectral nudging
C
      irx1=1
      irx2=2
C
C     * taui - inverse timescale of nudging in seconds.
C
      taui_p=1./(tauh_p*3600.)
      taui_c=1./(tauh_c*3600.)
      taui_t=1./(tauh_t*3600.)
      taui_es=1./(tauh_es*3600.)
      taui_ps=1./(tauh_ps*3600.)
C
C     * derived quantities:
C
c kchunk - number of time steps in relax segment (iperiod_spc hrs)
c set starting values
      kchunk=iperiod_spc*3600/nint(DELT)
      rkchunk=float(kchunk)
      kount_rs=kstart
      kount_re=kstart+kchunk
      if(mynode.eq.0)print *,'kchunk=',kchunk
      if(mynode.eq.0)print *,'kount_rs=',kount_rs
      if(mynode.eq.0)print *,'kount_re=',kount_re

      if(sgdampt_p.eq.1.0)then
        sghalft_p=1.e12
      else
        sghalft_p=(sgfullt_p-sgtop)/sqrt(-log(sgdampt_p)) ! Gaussian half width
      endif
      if(sgdampt_c.eq.1.0)then
	sghalft_c=1.e12
      else
        sghalft_c=(sgfullt_c-sgtop)/sqrt(-log(sgdampt_c)) ! Gaussian half width
      endif
      if(shdampt_t.eq.1.0)then
	shhalft_t=1.e12
      else
	shhalft_t=(shfullt_t-shtop)/sqrt(-log(shdampt_t)) ! Gaussian half width
      endif
      if(shdampt_e.eq.1.0)then
	shhalft_e=1.e12
      else
        shhalft_e=(shfullt_e-shtop)/sqrt(-log(shdampt_e)) ! Gaussian half width
      endif

      if(sgdampb_p.eq.1.0)then
        sghalfb_p=1.e12
      else
        sghalfb_p=(sgfullb_p-sgbot)/sqrt(-log(sgdampb_p)) ! Gaussian half width
      endif
      if(sgdampb_c.eq.1.0)then
	sghalfb_c=1.e12
      else
        sghalfb_c=(sgfullb_c-sgbot)/sqrt(-log(sgdampb_c)) ! Gaussian half width
      endif
      if(shdampb_t.eq.1.0)then
	shhalfb_t=1.e12
      else
	shhalfb_t=(shfullb_t-shbot)/sqrt(-log(shdampb_t)) ! Gaussian half width
      endif
      if(shdampb_e.eq.1.0)then
	shhalfb_e=1.e12
      else
        shhalfb_e=(shfullb_e-shbot)/sqrt(-log(shdampb_e)) ! Gaussian half width
      endif

      if(ivfp.eq.1) then
cccc     reduce nudging near the top
         do l=ilev,1,-1
            if(sg(l).le.sgfullt_p.and.sgdampt_p.lt.1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
            else
               fgprof_p(l)=1.
            endif
            if(sg(l).le.sgfullt_c.and.sgdampt_c.lt.1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
            else
               fgprof_c(l)=1.
            endif
            if(sh(l).le.shfullt_t.and.sgdampt_t.lt.1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
            else
               fhprof_t(l)=1.
            endif
         enddo
         do l=levs,1,-1
            if(sh(l).le.shfullt_e.and.sgdampt_e.lt.1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
            else
               fhprof_e(l)=1.
            endif
         enddo
      else if(ivfp.eq.2) then
cccc     reduce nudging near the surface
         do l=ilev,1,-1
            if(sg(l).ge.sgfullb_p.and.sgdampb_p.lt.1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
            else
               fgprof_p(l)=1.
            endif
            if(sg(l).ge.sgfullb_c.and.sgdampb_c.lt.1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
            else
               fgprof_c(l)=1.
            endif
            if(sh(l).ge.shfullb_t.and.sgdampb_t.lt.1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
            else
               fhprof_t(l)=1.
            endif
         enddo
         do l=levs,1,-1
            if(sh(l).ge.shfullb_e.and.sgdampb_e.lt.1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
            else
               fhprof_e(l)=1.
            endif
         enddo
      else if(ivfp.eq.3) then
cccc     reduce nudging near the top and near surface
         do l=ilev,1,-1
            if(sg(l).le.sgfullt_p.and.sgdampt_p.lt.1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullt_p)/sghalft_p)**2)
            else if(sg(l).ge.sgfullb_p.and.sgdampb_p.lt.1.0) then
               fgprof_p(l)=exp(-((sg(l)-sgfullb_p)/sghalfb_p)**2)
            else
               fgprof_p(l)=1.
            endif
            if(sg(l).le.sgfullt_c.and.sgdampt_c.lt.1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullt_c)/sghalft_c)**2)
            else if(sg(l).ge.sgfullb_c.and.sgdampb_c.lt.1.0) then
               fgprof_c(l)=exp(-((sg(l)-sgfullb_c)/sghalfb_c)**2)
            else
               fgprof_c(l)=1.
            endif
            if(sh(l).le.shfullt_t.and.sgdampt_t.lt.1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullt_t)/shhalft_t)**2)
            else if(sh(l).ge.shfullb_t.and.sgdampb_t.lt.1.0) then
               fhprof_t(l)=exp(-((sh(l)-shfullb_t)/shhalfb_t)**2)
            else
               fhprof_t(l)=1.
            endif
         enddo
         do l=levs,1,-1
            if(sh(l).le.shfullt_e.and.sgdampt_e.lt.1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullt_e)/shhalft_e)**2)
            else if(sh(l).ge.shfullb_e.and.sgdampb_e.lt.1.0) then
               fhprof_e(l)=exp(-((sh(l)-shfullb_e)/shhalfb_e)**2)
            else
               fhprof_e(l)=1.
            endif
         enddo
      else
cccc     use full nudging at all levels
         do l=ilev,1,-1
            fgprof_p(l)=1.0
            fgprof_c(l)=1.0
            fhprof_t(l)=1.0
         enddo
         do l=levs,1,-1
            fhprof_e(l)=1.0
         enddo
      endif

C
C     * Ocean nudging
C
      taui_sst=1./(tauh_sst*3600.)
      taui_sic=1./(tauh_sic*3600.)
      taui_edge=1./(tauh_edge*3600.)

      irx1_ocn=1
      irx2_ocn=2
c
c kchunk - number of time steps in relax segment
c set starting values
      kchunk_ocn=iperiod_ocn*3600/nint(DELT)
      rkchunk_ocn=float(kchunk_ocn)
      kount_rs_ocn=kstart
      kount_re_ocn=kstart+kchunk_ocn

      irx1_ocn_clm=1
      irx2_ocn_clm=2
c
c kchunk - number of time steps in relax segment
c set starting values
      kchunk_ocn_clm=iperiod_ocn_clm*3600/nint(DELT)
      rkchunk_ocn_clm=float(kchunk_ocn_clm)
      kount_rs_ocn_clm=kstart
      kount_re_ocn_clm=kstart+kchunk_ocn_clm
      if(mynode.eq.0)print *,'kount_rs_ocn_clm=',kount_rs_ocn_clm
      if(mynode.eq.0)print *,'kount_re_ocn_clm=',kount_re_ocn_clm

C     Land nudging

      tnd_tg1=0.                ! initialize tg1
      tnd_wg1=0.                ! initialize wg1

      taui_tg1=1./(tauh_tg1*3600.)
      taui_wg1=1./(tauh_wg1*3600.)

      irx1_lnd=1
      irx2_lnd=2
c
c kchunk - number of time steps in relax segment
c set starting values
      kchunk_lnd=iperiod_lnd*3600/nint(DELT)
      rkchunk_lnd=float(kchunk_lnd)
      kount_rs_lnd=kstart
      kount_re_lnd=kstart+kchunk_lnd
      if(mynode.eq.0)print *,'kchunk_lnd=',kchunk_lnd
      if(mynode.eq.0)print *,'kount_rs_lnd=',kount_rs_lnd
      if(mynode.eq.0)print *,'kount_re_lnd=',kount_re_lnd

      irx1_lnd_clm=1
      irx2_lnd_clm=2
C
c kchunk - number of time steps in relax segment
c set starting values
      kchunk_lnd_clm=iperiod_lnd_clm*3600/nint(DELT)
      rkchunk_lnd_clm=float(kchunk_lnd_clm)
      kount_rs_lnd_clm=kstart
      kount_re_lnd_clm=kstart+kchunk_lnd_clm
      if(mynode.eq.0)print *,'kchunk_lnd_clm=',kchunk_lnd_clm
      if(mynode.eq.0)print *,'kount_rs_lnd_clm=',kount_rs_lnd_clm
      if(mynode.eq.0)print *,'kount_re_lnd_clm=',kount_re_lnd_clm
c
c     irelax_kount - (1/0) time stamp on forcing data
c                     1 - kount value with offset kount_offset
c                         (perfect model experiments)
c                     0 - iymdh value
      irelax_kount_lnd_clm=0
      kount_offset_lnd_clm=365*86400/nint(DELT)
#endif
C
C     * DETERMINE IF RUNNING SPECTRAL WITH ADVECTED TRACERS OR NOT.
C     * IF ARE, THEN ENSURE CONSISTENCY BETWEEN GCMPARM VALUES NTRACA,NTRACN
C     * (SPECIFIC TO SPECTRAL OPTION) AND DEFINITION OF TRACERS IN ROUTINE
C     * TRINFO8, USING THIS SWITCH.
C
      ISPTR=0
      IF(ITRVAR.NE.NC4TO8("SL3D") .AND. ITRVAR.NE.NC4TO8("SLQB"))ISPTR=1
      IF(ISPTR.EQ.1 .AND. NTRAC.NE.NTRACA+NTRACN) CALL XIT ('GCM',-8)
      IF(ISPTR.EQ.0 .AND. NTRACA.NE.0)            CALL XIT ('GCM',-9)
C
C     * DEFINE INDEX OF TRACERS (PASSED IN COMMON BLOCK "ITRIND" TO
C     * VARIOUS ROUTINES) AND ARRAYS TO INDICATE WHETHER TRACER IS
C     * ADVECTED OR NOT ("ITRADV") AND WHETHER PHYSICS IS DONE
C     * ("ITRPHS").
C
      CALL TRINFO10(SREF,SPOW,ITRVAR,ITRAFLX,ITRINIT,QMIN,
     1              NTRACP,IAINDT)
C
C     * CONSISTENCY CHECKS FOR LAKES.
C
C
C     * THERE ARE NO LAKE TILES BUT ONE OF LAKE CPP DEFINITIONS IS
C     * TURNED ON!
C
      IF(NTLK.EQ.0) THEN
#if defined (cslm)
        CALL XIT('GCM',-35)
#endif
#if defined (flake)
        CALL XIT('GCM',-36)
#endif
      ENDIF
C
C     * THERE ARE LAKE TILES BUT NEITHER OF THE TWO LAKE CPP
C     * DEFINITIONS IS ACTIVATED!
C
      IF(NTLK.NE.0) THEN
#if (!defined cslm && !defined flake)
        CALL XIT('GCM',-37)
#endif
      ENDIF
C
C     * THERE ARE LAKE TILES AND **BOTH* LAKE CP DEFINITIONS ARE
C     * ACTIVATED!
C
      IF(NTLK.NE.0) THEN
#if defined (cslm)
#if defined (flake)
        CALL XIT('GCM',-38)
#endif
#endif
      ENDIF
C
C     * ALLOCATE AND INITIALIZE ARRAY FOR AEROSOL TRACER INDICES.
C
#if (defined(pla) && defined(pam))
      IF ( .NOT.ALLOCATED(IAIND) ) ALLOCATE(IAIND(NTRACP))
      DO N=1,NTRACP
        IAIND(N)=IAINDT(N)
      ENDDO
#else
      NTRACP=1
      IF ( .NOT.ALLOCATED(IAIND) ) ALLOCATE(IAIND(NTRACP))
      IAIND(NTRACP)=NTRAC+1
#endif
C
C     * CALCULATE INDEX ARRAYS FOR ADVECTED/NONADVECTED SPECIES IN
C     * SPECTRAL SPACE ONLY, AND THE RESPECTIVE TOTAL NUMBERS.
C     * ABORT IF TOTAL NUMBER OF ADVECTED/NON-ADVECTED SPECIES DO NOT
C     * MATCH THOSE FROM GCMPARM (FOR SPECTRAL TRACERS ONLY).
C
      NNADV=0
      DO N=1,NTRAC
        IF(ITRADV(N).EQ.0) THEN
          NNADV=NNADV+1
          INDXNA(NNADV)=N
        ENDIF
      ENDDO
      IF(NNADV.NE.NTRACN)                  THEN
        PRINT *, '0MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
        PRINT *, ' NNADV,NTRACN = ',NNADV,NTRACN
        CALL XIT('GCM',-10)
      ENDIF
C
      NADV=0
      DO N=1,NTRAC
        IF(ITRADV(N).NE.0) THEN
          NADV=NADV+1
          INDXA(NADV)=N
        ENDIF
      ENDDO
      IF(NADV.NE.NTRACA)                  THEN
        PRINT *, '0MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
        PRINT *, ' NADV,NTRACA = ',NADV,NTRACA
        CALL XIT('GCM',-11)
      ENDIF
#if defined carbon
      IF (ITRSRF(ICO2).NE.2) THEN
        WRITE(6,*)'GCM: ITRSRF(ICO2).NE.2 with carbon turned on.'
        CALL XIT("GCM",-99)
      ENDIF
#endif
C
      IF(LONSL.LE.96)                              THEN
         DISP = 30.E-6
         DISC = 30.E-6
         DIST = 30.E-6
         DISES= 5.E-9
         DISX = 5.E-9
      ELSE
         DISP = 45.E-6
         DISC = 45.E-6
         DIST = 45.E-6
         DISES= 4.E-9
         DISX = 4.E-9
      ENDIF

      LREC8       = (LONSL+1)*ILAT+8
      KSTEPS      = KTOTAL-KSTART
C
C     * INTERPOLATE GHG VALUES TO CURRENT DAY.
C
      STEPS_PER_YEAR=31536000.0/DELT
      if (nint(STEPS_PER_YEAR) .ne. STEPS_PER_YEAR) then
        write(6,*)'GCM: *** ERROR *** There is not an integer ',
     &            'number of time steps in 1 year'
        write(6,*)'                        DELT = ',DELT
        write(6,*)'              STEPS_PER_YEAR = ',STEPS_PER_YEAR
        call xit('GCM',-1)
      endif
C
C     * DEFINE WHETHER RUNNING WITH RCM OR NOT.
C
      LRCM        = .FALSE.
C
C     * ABORT IF SHORTWAVE CALCULATIONS NOT DONE AT EVERY FULL LONGWAVE
C     * CALCULATION (NEED OZONE WHICH IS CONTROLLED BY "ICSW", IN LONGWAVE).
C     * ALSO ABORT IF SHORTWAVE CALCULATIONS (AND HENCE CLOUD
C     * CALCULATIONS) ARE NOT DONE AT EVERY SAVE STEP FOR DIAGNOSTIC
C     * FIELDS (FOR CALCULATION OF TOTAL CLOUD COVER DIAGNOSTIC,ETC.).
C
      IF(MOD(ICLW, ICSW).NE.0)                     CALL XIT ('GCM', -12)
      IF(MOD(ISRAD,ICSW).NE.0)                     CALL XIT ('GCM', -13)

      IF(MOD(ISGG, ICSW).NE.0)                     CALL XIT ('GCM', -14)
      !--- Remove this line in order to couple more frequently than 1 day
C     IF(MOD(KSTEPS, ISRAD).NE.0)              CALL XIT ('GCM', -44)
C
C     * ABORT IF LM IS NOT A MULTIPLE OF "NNODEX", SINCE OTHERWISE THIS WILL
C     * RESULT IN BAD LOAD-BALANCING FOR THE LEGENDRE TRANSFORM AMONG
C     * NODES (DUE TO HIGH-LOW WAVE NUMBER PAIRING).
C     * NOTE: USE "NNODEX" INSTEAD OF "NNODE" BECAUSE "NNODE" IS
C     *       INTEGER*4 AND CODE MAY NOT COMPILE FOR "MOD" INTRINSIC!
C
      IF(MOD(LMTOTAL,2)     .NE.0)                 CALL XIT ('GCM', -15)
      IF(MOD(LMTOTAL,NNODEX).NE.0)                 CALL XIT ('GCM', -16)
C
C     * CALCULATE GENERAL SPECTRAL INDEX INFORMATION.
C
      CALL DIMGT2(LSRTOTAL,LMTOTAL,LSR,LA,LM,MINDEX)
C
      LR=LMTOTAL   ! ALWAYS TRIANGULAR TRUNCATION!!!
      KTR=2        ! ALWAYS TRIANGULAR TRUNCATION!!!

      IF(MYNODE.EQ.0)                                          THEN
         WRITE(6,6005) NTRAC,NTRACA
         WRITE(6,6015) LATOTAL,LR,LMTOTAL,KTR,LRLMT
      ENDIF
C
      CALL FTSETUP (TRIGS, IFAX, LONSL)
      CALL FTSETUP (TRIGSD,IFAXD,LONSLD)
C
      KHEM     = 0
      KOUNT    = KSTART
      KSTARTC  = KSTART
      NLATH    = NLAT/2
      LON1     = LONSL+1
      LEV      = ILEV+1
      LTBS     = ILEV-LEVS
      IJPAK    = LONSL*ILAT+1
      IJPAKZ   = LONSZ*ILAT+1
      DJPAK    = LONSLD*ILATD+1
      NLATHD   = NLATD/2
C
C     * DEFINE VARIABLES TO BE PASSED TO SUBROUTINES WORKING WITH SPECTRAL
C     * MOISTURE VARIABLE AND/OR TRACERS, TO HANDLE BOTH SPECTRAL AND
C     * SEMI-LAGRANGIAN CASES OPTIMALLY BY BYPASSING REDUNDANT CALCULATONS.
C
      IF (MOIST.EQ.NC4TO8("SL3D") .OR. MOIST.EQ.NC4TO8("SLQB"))  THEN
         LEVSPEC=0
      ELSE
         LEVSPEC=LEVS
      ENDIF
C
      IF(NTRAC.EQ.0 .OR. (ITRVAR.EQ.NC4TO8("SL3D") .OR.
     1                    ITRVAR.EQ.NC4TO8("SLQB")))           THEN
         NTRSPEC=0
         ITRSPEC=0
      ELSE
         NTRSPEC=NTRACA
         ITRSPEC=1
      ENDIF
C
C     *** ENSURE MOISTURE AND TRACER VARIABLES ARE CONSISTENT ***
C
      IF( MOIST.EQ.NC4TO8("SL3D") .OR.  MOIST.EQ.NC4TO8("SLQB") .OR.
     1   ITRVAR.EQ.NC4TO8("SL3D") .OR. ITRVAR.EQ.NC4TO8("SLQB"))
     2                       CALL XIT ('GCM',-19)
C
      IF (IFDIFF.EQ.1)THEN
         DT    =DELT/2.
         LTF2  =.FALSE.
      ELSE
         DT    =DELT
         LTF2  =.TRUE.
      ENDIF

      IF(MYNODE.EQ.0)                                          THEN
         WRITE(6,6020) FP,FC,FT,FPS,FS,FX
         WRITE(6,6021) DISP,DISC,DIST,DISES,DISX,SCRIT
      ENDIF
C
C    * SIZES FOR TRANSFORMS.
C
      NLEVI  = 5*ILEV+LEVS+NTRSPEC*ILEV+3
      NLEVOP = 3*ILEV+LEVS+NTRSPEC*ILEV
      NLEVO1 = 3*ILEV+LEVS+NTRSPEC*ILEV+2
      NLEVO2 = 3*ILEV+LEVS+NTRSPEC*ILEV
      NLEVO3 = 2*ILEV+LEVS+NTRSPEC*ILEV
#ifdef with_MPI_
C
C    * Setup "FOUR" workspace.
C    * For the "M" arrays, these are pointers to the true arrays.
C    * For the "J" arrays, these are allocatable arrays.
C
      FOUR1PM => FOUR1P
      FOUR1DM => FOUR1D

      FOURP1M => FOURP1
      FOURD1M => FOURD1
      FOURD2M => FOURD2
      FOURD3M => FOURD3

      ALLOCATE(FOUR1PJ(2, NLEVI,  ILAT,  ILH))
      ALLOCATE(FOUR1DJ(2, NLEVI,  ILATD, ILHD))

      ALLOCATE(FOURP1J(2, NLEVOP, ILAT,  ILH))
      ALLOCATE(FOURD1J(2, NLEVO1, ILATD, ILHD))
      ALLOCATE(FOURD2J(2, NLEVO2, ILATD, ILHD))
      ALLOCATE(FOURD3J(2, NLEVO3, ILATD, ILHD))
C
C     * WORKSPACE FOR TRANSFER ROUTINES.
C     * NOTE THAT NLEVOS DOES NOT FACTOR INTO NLEVSBUF CALCULATION
C     * SINCE NLEVOS=LEVS AND THUS SMALLER THAN OTHERS.
C     * ILATD IS USED FOR MAXIMUM SIZE, COMPARED TO ILAT.
C
      NLEVSBUF=MAX(NLEVI,NLEVOP,NLEVO1,NLEVO2,NLEVO3)
      ALLOCATE(SBUF(2*NLEVSBUF*ILATD*(LM/2)*NNODEX))
#endif

C     * CALCULATE WORK SPACE POINTERS FOR "SC" WORK ARRAY REQUIRED
C     * WITHIN GCM ITSELF. THE LENGTH OF THE DYNAMICS ROW IS
C     * PASSED SINCE THE PHYSICS WORK SPACE IS NOT DEFINED HERE
C     * AND ILG_TD IS GE. ILG_TP IN GCMPARM, SO THAT SPACE RESERVED
C     * FOR THE TRANSFORMS WILL WORK FOR BOTH IN A DOUBLE TRANSFORM
C     * METHODOLOGY.

      CALL SCADR15(IR,IE,IXD,IXP,ID,
     1             LEN_IR, LEN_IE, LEN_MAXD, LEN_MAXP,
     2             NLATJD,ILGSLD,ILG_TD,ILEV,LEVS,LA,NTRSPEC,
     3             NLATJ,ILGSL,ILAT,ILG_TP,NTRAC,IPID)
C
C     * CALCULATE "EPSILON" SPECTRAL INFORMATION USED TO GENERATE
C     * LEGENDRE POLYNOMIALS.
C
      CALL EPSCAL  (EPSI,LSRTOTAL,LMTOTAL)
C
C     * CALCULATE INVARIANT SPECTRAL TRIANGLE ARRAY OF CONVERSION
C     * FACTOR REPRESENTING LAPLACIAN (USED LATER TO CONVERT FROM
C     * VORTICITY/DIVERGENCE TO STREAMFUNCTION/VELOCITY POTENTIAL).
C
      CALL CALCNS3(RNS2LA,LSR,MINDEX,LM,LA)
C
C     * GET THERMODYNAMIC CONSTANTS.
C
      CALL SPWCON11( FVORT,PII)
C
C     * CALCULATE TRIGNOMETRIC ARRAYS.
C     * THE "X" VARIABLES ARE WORKING ARRAYS.
C     * THE "A" VARIABLES ARE THE RE-ORDERED ARRAYS APPLICABLE ON THE
C     * COMPLETE SET OF LATITUDES (FOR THE LEGENDRE TRANSFORM).
C     * THE OTHERS APPLY LOCALLY ON EACH NODE ONLY.

      CALL GAUSS  (NLATH,SLX,WLX,CLX,RADLX,WOCSLX)
C     * NEED TO BE ABLE TO COMPUTE THE UPPER AND LOWER LATITUDE BOUNDARIES
C     * FOR THE GAUSSIAN GRID.  COMPUTE THE ACCUMULATED WEIGHTS FOR THE NORTHERN
C     * GOING FROM THE POLE TO EQUATOR

      R2D           =  180.0/3.141592654
      WLXACCUM      =  1.0
      RADBX(1)      =  1.0
      RADBX(NLAT+1) = -1.0
      RADBX(NLATH)  =  0.0
      DO I = 2, NLATH
          IOTHER        = NLAT-I+2
          WLXACCUM      = WLXACCUM - WLX(I-1)
          RADBX(I)      = WLXACCUM
          RADBX(IOTHER) = -RADBX(I)
      END DO
      DO I = 1, NLAT
          RADBXU(I) = ASIN(RADBX(I))*R2D
          RADBXD(I) = ASIN(RADBX(I+1))*R2D
      END DO ! I
#ifdef use_cancpl
      lon_coord = 0.0_8
      lat_coord = 0.0_8
      gauss_wgt = 0.0_8
      cell_area = 0.0_8
      !--- Initialize lat_coord and gauss_wgt with values from the call to gauss
      !--- These values are only defined for the lower half of these arrays
      lat_coord(1:nlat) = radlx(1:nlat)
      gauss_wgt(1:nlat) = wlx(1:nlat)
#endif
      CALL TRIGML4(NLATH,ILAT,SL,WL,CL,RADL,WOCSL,RADBU,RADBD,
     1             SLX,WLX,CLX,RADLX,WOCSLX,RADBXU,RADBXD,PII)
      CALL TRIGPAK(ILSLPAK,JLPAK,WJPAK,RADJPAK,DLONPAK,LATUPAK,LATDPAK,
     1             WL,RADL,RADBU,RADBD,ILAT,LONSL,IJPAK)
C LATITUDES IN DEGREES RATHER THAN RADIANS
      DLATPAK = RADJPAK*R2D

      CALL TRIGML4A(NLATH,NLAT,SLA,WLA,CLA,RADLA,WOCSLA,
     1              SLX,WLX,CLX,RADLX,WOCSLX,PII)

C COMPUTE THE LONGITUDE BOUNDARIES FOR EACH GRIDBOX
      DELTA_LON = 0.5*(DLONPAK(2)-DLONPAK(1)) ! SINCE EQUI-SPACED
      DO IJ = 1, IJPAK
         LONDPAK(IJ) = DLONPAK(IJ)-DELTA_LON
         LONUPAK(IJ) = DLONPAK(IJ)+DELTA_LON
C CHECKS IF WRAPPED AROUND 0 DEGREE POINT
         IF (LONDPAK(IJ) .LT. 0.0) THEN
            LONDPAK(IJ) = LONDPAK(IJ)+360.0
         ENDIF
         IF (LONUPAK(IJ) .GT. 360.0) THEN
            LONUPAK(IJ) = LONUPAK(IJ)-360.0
         END IF
      END DO ! IJ
C
      CALL GAUSS (NLATHD,SLDA,WLDA,CLDA,RADLDA,WOCSLDA)
      CALL TRIGLX2(NLATHD,ILATD,SLD,WLD,CLD,RADLD,WOCSLD,
     1             SLDA,WLDA,CLDA,RADLDA,WOCSLDA,PII)

      CALL BASCALX (SGB,SHB,SG,SH, ILEV, LAY)
      PTOIT = MAX(PTOIT,PTMIN)
      IF(PTOIT.GT.PTMIN) ALFMOD=1.

      CALL COORDAB (ACG,BCG, ILEV,SG ,ICOORD,PTOIT)
      CALL COORDAB (ACH,BCH, ILEV,SH ,ICOORD,PTOIT)
      CALL COORDAB (AG ,BG , ILEV,SGB,ICOORD,PTOIT)
      CALL COORDAB (AH ,BH , ILEV,SHB,ICOORD,PTOIT)
      CALL COORDDB (DB ,D2B, BG,BH, ILEV)

      CALL SIGLAB2 (LS,LH,SG,SH,ILEV)
      CALL SIGLAB2 (LSB,LHB,SGB,SHB,ILEV)
#if defined use_cosp
! If use_vgrid=.true. then grid defined in COSP_SIM_DRIVER
! If not need to put "flipped" levels in LH into LLIDAR and LRADAR
      IF (.NOT. use_vgrid) THEN
         DO II = 1, ILEV
            LLIDAR(II) = LH(ILEV-II+1)
            LRADAR(II) = LH(ILEV-II+1)
         END DO
      END IF
#endif

C     * DEFINE NUMBER OF CANOPY (C) AND SOIL (G) "LEVELS" AND ASSIGN
C     * INTEGER LABEL VALUES TO AID IN READING/WRITING RESTART FILE.
C     * EXTRA CANOPY LEVEL IS FOR "URBAN" SPECIAL CLASS - THE
C     * LC ARRAY IS EXTENDED TO INCLUDE THIS.

      CALL HYDLABT (LC,LG,LCT,LGT,LCTEM,LCTG,LCTEMG,
     1              ICAN,ICANP1,IGND,ICTEM,ICTEMP1,NTLD)
      CALL RADLABT (LSW,LLW,LSWT,LLWT,NBS,NBL,IM)
      CALL TKELABT (LTKET,ILEV,IM)
C
C     * DEFINE INTEGER LABEL VALUES FOR INPUT OZONE TO AID 
C     * IN READING/WRITING RESTART FILE.
C
      CALL OZILAB2(LO,LEVOZ,IOZTYP)
C
C     * NOW DO SAME FOR OXIDANTS.      
C     * IF OXIDANTS ARE CMIP6 ONES ON MODEL THERMODYNAMIC LEVELS, SET LX=LH AND
C     * SKIP ENSUING ROUTINE; OTHERWISE CALL IT TO SET LX TO INPUT DATA
C     * SET PRESSURE LEVELS.
C
      write(6,*)'IOXTYP = ',IOXTYP
      IF(IOXTYP.EQ.0) THEN
         DO L=1,ILEV
            LX(L)=LH(L)
         ENDDO
      ELSE   
         CALL OXILAB(LX,LEVOX,IOXTYP)
      ENDIF   
C
C     * DEFINE LOCHEM FOR RANDEL CHEMISTRY OZONE REGARDLESS OF
C     * WHETHER IT IS BEING USED IN PHYSICS OR NOT (IE REGARDLESS
C     * OF CHOICE FOR "IOZCHEM" IN PHYSICS). THIS IS IOZTYP=4 AND
C     * HAS "LEVOZC" LEVELS IRRESPECTIVE OF CHOICE FOR "LEVOZ" WHICH
C     * APPLIES TO RADIATIVE OZONE.
C
      IOZTYP4=4
      CALL OZILAB2(LOCHEM,LEVOZC,IOZTYP4)

C
C     * DEFINE INTEGER LABEL VALUES FOR STRATOSPHERIC AEROSOL TO
C     * AID IN READING/WRITING RESTART FILE.
C
      CALL STRAT_AEROSOL_LAB(LSA,LEVSA,IVTAU)

C
C     * DEFINE INTEGER LABEL VALUES FOR INPUT EMISIION FROM WILD FIRE TO
C     * AID IN READING/WRITING RESTART FILE.
C
      CALL WILDFLAB(LF,LEVWF)
C
C     * DEFINE INTEGER LABEL VALUES FOR INPUT EMISSION FROM AIRCRAFT.
C
      CALL AIRLAB(LAIR,LEVAIR)
C
#if defined rad_flux_profs
C     * CALL ROUTINE TO GET LEVEL VALUES FOR SAVING RADIATIVE
C     * FORCING DIAGNOSTIC FLUX ARRAYS.
C
      CALL RADFLAB(LR,LEVRF,PTOIT,LH,ILEV)
#endif
C
C     * SET LOWER AND UPPER BOUNDS FOR POSSIBLE MOISTURE CONSERVATION.
C
      QREFL = 1.0E-3
      QREFU = SREF
C
C     * CALCULATE LOWER BOUND FOR HOLE-FILLING FOR HYBRID MOISTURE
C     * VARIABLE.
C
      PINV   = 1./SPOW
      IF(SREF.EQ.0.)                                     THEN
        SMIN = QMIN
      ELSE
        SMIN = SREF/((1.+SPOW*LOG(SREF/QMIN))**PINV)
      ENDIF
C
#if defined radforce
      !--- Read radiative forcing parameters from a file
      INQUIRE(FILE='RF_RTP',EXIST=FOUND_RF)
      IF (FOUND_RF) THEN
        NUSCEN=NEWUNIT(0)
        OPEN(NUSCEN,FILE='RF_RTP',FORM='FORMATTED')
        READ(NUSCEN,NML=RF_RTP)
        CLOSE(NUSCEN)
      ELSE
        WRITE(6,*)'File RF_RTP is missing.',
     &  ' Set parmsub parameter RF_SCENARIO to a valid scenario.'
        CALL XIT('GCM:RF',-2)
      ENDIF

      !--- Initialize green house gas time series array GHGTS
      IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESA1B') THEN
        GHGTS(1:5,:) = GHGTS_A1B(1:5,:)
      ELSE IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESA2') THEN
        GHGTS(1:5,:) = GHGTS_A2(1:5,:)
      ELSE IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESB1') THEN
        GHGTS(1:5,:) = GHGTS_B1(1:5,:)
      ELSE
        !--- Only certain scenarios use GHGTS
        GHGTS(:,:) = 0.0
      ENDIF

      !--- START_YEAR_R is used to offset KOUNT under scenarios
      !--- SRESA1B, SRESA2 or SRESB1. Otherwise it is not used.
      IF (START_YEAR_R .LT. -300 .OR. START_YEAR_R .GT. 3000) THEN
        WRITE(6,*)'START_YEAR_R is out of range. ',
     &            'START_YEAR_R = ',START_YEAR_R
        CALL XIT('GCM:RF',-3)
      ENDIF

      !---TODO--- Create a subroutine to set the tropopause height
      !---TODO--- index array. This could read from a file or calculate
      !---TODO--- tropopause height "on the fly" so that time dependent
      !---TODO--- and/or a more realistic tropopause height may be used.

      !--- Initialize the tropopause height index array KTHPAL
      !--- This should be set to the index of the model level that is
      !--- closest to the tropopause. Setting KTHPAL(:).eq.0 will result
      !--- in instantaneous radiative forcing while any KTHPAL(:).ne.0
      !--- implies adjusted radiative forcing. If TROP_IDX .lt. 0 then
      !--- the following conditional block will pick a level near 200mb.
      IF (TROP_IDX.LT.0) THEN
        !--- determine the level index closest to 200 mb
        !--- and use this as the tropopause height
        TROP_IDX=0
        DO I=1,ILEV
          IF (LH(I).LE.200 .AND.LH(I+1).GE.200) THEN
            IF (ABS(LH(I)-200).LT.ABS(200-LH(I+1))) THEN
              TROP_IDX=I
            ELSE
              TROP_IDX=I+1
            ENDIF
            EXIT
          ENDIF
        ENDDO
        IF (TROP_IDX.EQ.0) THEN
          WRITE(6,*)'CANNOT DETERMINE LEVEL OF TROPOPAUSE'
          CALL XIT('GCM:RF',-4)
        ENDIF
      ENDIF
      KTHPAL(:) = TROP_IDX

      IF (ANY(KTHPAL(:).GT.0)) THEN
        RF_ADJ=.TRUE.
        RF_INST=.FALSE.
      ELSE
        RF_ADJ=.FALSE.
        RF_INST=.TRUE.
      ENDIF

      IF (MYNODE.EQ.0) THEN
        WRITE(6,*)'======================================'
        WRITE(6,*)'RF_SCENARIO :: ',RF_SCENARIO
        WRITE(6,*)'TROP_IDX    :: ',TROP_IDX
        WRITE(6,*)'START YEAR  :: ',START_YEAR_R
        WRITE(6,*)'RF_ADJ=',RF_ADJ,'   RF_INST=',RF_INST
        WRITE(6,*)'======================================'
      ENDIF

#endif
C
C     * DEFINE SWITCHES BASED ON INPUT DIRECTIVES.
C     * MYRSSTI DEFINES RUNNING WITH MULTI-YEAR SST'S AND SEA-ICE.
C     * ISAVDTS DEFINES USING "YYYYMMDDHH" DATE-TIME STAMP.
C
#if defined myrssti
      MYRSSTI=1
#else
      MYRSSTI=0
#endif
#if defined isavdts
      ISAVDTS=1
#else
      ISAVDTS=0
#endif
c
c     * abort if "ibfb" values not {0,1).
c
      if( (ibfb_froot.lt.0 .or. ibfb_froot.gt.1) .or.
     1    (ibfb_tke  .lt.0 .or. ibfb_tke  .gt.1) )      then
        print *, '0ibfb_froot = ',ibfb_froot
        print *, '0ibfb_tke   = ',ibfb_tke
        call xit('GCM',-20)
      endif   
C
C     * SET INDEX VALUES OF TRANA FOR PRESENT AND PREVIOUS TIME LEVELS.
C
      INP=1
      INM=2
C
C        * ABORT IF NOT CORRECT NUMBER OF BANDS FOR THIS MODEL VERSION.
C
         IF(NBS.NE.4 .OR. NBL.NE.9)        CALL XIT('GCM',-21)
C
C        * ABORT IF NBS>ICAN (LC IS USED FOR LEVEL INDEX FOR I/O ON
C        * SALB IN MODEL).
C
         IF(NBS.GT.ICAN)                   CALL XIT('GCM',-22)
C
C     * OBTAIN HOSKINS PHYSICS FILTER FROM FILE.
C
      IU=newunit(0)
      open(IU,file='SPFILT',FORM='UNFORMATTED')
      CALL GETSPN (IU,HOSKF,GLL,LATOTAL,LMTOTAL,LA,LM,LSRTOTAL,
     1             NC4TO8("SPEC"), -1, NC4TO8("FILT"),-1,
     2             OK)
      close(IU)
      do i=1,la
         unitf(i)=(1.,0.)
cccc     write(6,*) "i,hoskf,unitf ",i,hoskf(i),unitf(i)
      enddo
#include "zeroacc4.h"
C--------------------------------------------------------------------------
C     * THIS BLOCK DEFINES ALL THE TIME-INVARIANT CONSTANTS FOR THE PHYSICS.
C     * (FROM HERE TO END OF SECTION 0).
C     * **** ALSO NOTE THAT THE CALL TO "SDET3" OPERATES IN THE SAME MANNER,
C     *      EXCEPT THAT IT VARIES WITH TIME!!!!! ****
C
C     * SET ALL OF THE PHYSICAL PARAMETERS THAT SHOULD BE DEFINED IN THE
C     * PHYS_PARM NAMELIST IN THE PHYS_PARM FILE.

      call init_phys_parm(mynode)

C     * DEFINE LEVEL WHICH SERVES AS INTERFACE BETWEEN FULL L/W RADIATION
C     * AND MORE SIMPLIFIED CODE ABOVE ("LEV1").
C
      CALL TOPLW(SHB,PTOIT,ILEV)
C
C     * DEFINE RADIATION CONSTANTS AND DATA HERE. NOTE THAT FOR TIME-
C     * VARYING CONSTANTS, ONE CAN USE THESE AS VALUES AT KOUNT=0, THEN
C     * MODIFY IN TIME AT START OF SECTION 2, BASED ON VALUES OF KOUNT,DELT.
C
      CALL RADCONS4
      CALL CKDSW4
      CALL CKDLW4
      CALL DATCLDOP3
      CALL AEROMX3DATA
#if defined (pla)
#if defined (pfrc)
      INQUIRE(FILE="PLAFRC",EXIST=PFFRC)
      IF ( .NOT.PFFRC ) THEN
        CALL XIT('GCM:PLA',-2)
      ENDIF
      OPEN(NUPF,FILE='PLAFRC',FORM='UNFORMATTED')
#endif
C
C     * SET TRACER INDICES FOR BULK AEROSOLS.
C
      ISO4=0
      IBCO=0
      IBCY=0
      IOCO=0
      IOCY=0
      ISSA=0
      ISSC=0
      IDUA=0
      IDUC=0
C
C     * INITIALIZE AEROSOL PROPERTIES AND SET UP PLA CALCULATIONS.
C
      INQUIRE(FILE="SSDAT",EXIST=KRAD)
      IF ( .NOT.KRAD ) THEN
        CALL XIT('GCM:PLA',-3)
      ENDIF
      OPEN(NURAD1,FILE='SSDAT')
      CALL RDCONF(NURAD1)
      CLOSE(NURAD1)
#if defined (pam)
      INQUIRE(FILE="COAGDAT",EXIST=KCOAGD)
      IF ( .NOT.KCOAGD ) THEN
        CALL XIT('GCM:PLA',-4)
      ENDIF
      OPEN(NUCOA,FILE='COAGDAT')
      INQUIRE(FILE="ACTDAT1",EXIST=KACTD)
      IF ( .NOT.KACTD ) THEN
        CALL XIT('GCM:PLA',-5)
      ENDIF
      OPEN(NUACT,FILE='ACTDAT1',RECL=4000)
      CALL SDCONF(NUCOA)
      CALL SDPEMI
      CALL SCCONF
      CALL CNCONF(NUACT)
      CLOSE(NUCOA)
      CLOSE(NUACT)
#endif
#endif
#if defined relax
C
C     * PRE-CALCULATION FOR RELAXATION.
C
      call truncfilt(truncf_p,tfwrk,LM,LA,LATOTAL,LMTOTAL,
     1               LSRTOTAL,ntrunc_p)
      call truncfilt(truncf_c,tfwrk,LM,LA,LATOTAL,LMTOTAL,
     1               LSRTOTAL,ntrunc_c)
      call truncfilt(truncf_t,tfwrk,LM,LA,LATOTAL,LMTOTAL,
     1               LSRTOTAL,ntrunc_t)
      call truncfilt(truncf_es,tfwrk,LM,LA,LATOTAL,LMTOTAL,
     1               LSRTOTAL,ntrunc_es)
      call truncfilt(truncf_ps,tfwrk,LM,LA,LATOTAL,LMTOTAL,
     1               LSRTOTAL,ntrunc_ps)
#endif
C
C     * CALL SUBROUTINES THAT FILLS LOOK-UP TABLE FOR NEW GWD AND
C     * DEFINE LAND-SURFACE PARAMETERS.
C
      CALL GWLOOKU3
      CALL HYDCON5(DELT)

#if defined cf_sites
C Gather the boundaries for each GCM gridbox and save it for later use
C to locate points within the GCM.

      CALL GATHER_REAL_FIELD(LONDPAK,LON1,ILAT,FLONDPAK)
      CALL GATHER_REAL_FIELD(LONUPAK,LON1,ILAT,FLONUPAK)
      CALL GATHER_REAL_FIELD(LATDPAK,LON1,ILAT,FLATDPAK)
      CALL GATHER_REAL_FIELD(LATUPAK,LON1,ILAT,FLATUPAK)

      IF (MYNODE .EQ. 0) THEN

! Locate the stations on the Gaussian grid here since will not
! change with time.  For orbit need to compute at each timestep

         INVAR = 0
         CALL FIND_STATIONS(FLONDPAK,FLONUPAK,FLATDPAK,FLATUPAK, ! INPUT
     1                      INVAR, LON1,ILAT,
     2                      NUM_SITES, CF_SITE_LON, CF_SITE_LAT,
     4                      CF_SITE_IND)                      ! OUTPUT
      END IF
#endif
C
#if (defined(use_mcica) || defined(use_cosp))
! JNSC ADD CALL TO READ XCW
      CALL XCW2_DATA(IDIST)
#endif
      ISCOSP=0
#if defined use_cosp
      ISCOSP=ICSW
      CALL INIT_COSP(MYNODE,IP0J,ILEV,NXLOC)
#endif
      IF(MOD(ISCOSP, ICSW).NE.0)                   CALL XIT ('GCM', -17)
C
C     * CONSISTENCY CHECK FOR ANNUAL CYCLE CO2 IN LOWEST LEVEL CPP DIRECTIVE.
C
#if defined (specified_anncycle_co2_lowlev)
#if defined (specified_co2)
      WRITE(6,*)'GCM: INCOMPATIBLE DUELING SPECIFIED CO2!!'
      CALL XIT('GCM',-75)
#endif
      WRITE(6,*)'GCM: FREE-CO2 WITH SPECIFIED ANNUAL CYCLE LOWEST LEVEL'
#endif
C
C     * Initialize surface albedo parameters
C     * KSALB = 0 ...surface albedo is calculated in CLASS_
C     * KSALB = 1 ...surface albedo is calculated from a lookup table
C     * KSALB = 2 ...surface albedo is calculated from a formula
C
      KSALB=0
#if defined salbtable
#if defined salbform1
      WRITE(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      CALL XIT('GCM',-28)
#endif
      KSALB=1
#endif
#if defined salbform1
#if defined salbtable
      WRITE(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      CALL XIT('GCM',-29)
#endif
      KSALB=2
#endif
      CALL INIT_SURFACE_ALBEDO2 (KSALB)
      CALL INIT_SNOW_RT_LUT()
C
C     * INITIALIZE CO2 EMISSION FIELDS SO THAT ARE DEFINED IN CASE
C     * WE ARE RUNNING WITH SPECIFIED_CO2. THAT ENSURES WE CAN
C     * SAVE THESE EMISSIONS FOR ALL CASES.
C
      ECO2PAK=0.
      ECO2PAL=0.
#if defined carbon
#ifndef specified_co2
C
C     * GET MONTHLY CO2 SURFACE EMISSION VALUES.
C
         if(mynode.eq.0) print *, '0irefyre,irefmne = ',irefyre,irefmne
         CALL GETCO2E(ECO2PAK,ECO2PAL,LON1,NLAT,
     &                IREFYRE,IREFMNE,IDAY,KOUNT,IJPAK,NUEM,GLL)
#endif
#endif

#if defined explvol
C
C     * GET MONTHLY VOLCANIC AEROSOL OPTICAL DEPTH VALUES
C
      IF (IVTAU .EQ. 1) THEN    ! Sato-like
         CALL GETVTAU(VTAUPAK,VTAUPAL,LON1,NLAT,
     &                IREFYRV,IREFMNV,IDAY,KOUNT,IJPAK,NUVT,GLL)
      ELSEIF (IVTAU .EQ. 2) THEN ! ETHZ
         CALL GET_STRAT_AEROSOL_OPTICS(SW_EXT_SA_PAK, ! OUTPUT
     &                                 SW_EXT_SA_PAL,
     &                                 SW_SSA_SA_PAK,
     &                                 SW_SSA_SA_PAL,
     &                                 SW_G_SA_PAK,
     &                                 SW_G_SA_PAL,
     &                                 LW_EXT_SA_PAK,
     &                                 LW_EXT_SA_PAL,
     &                                 LW_SSA_SA_PAK,
     &                                 LW_SSA_SA_PAL,
     &                                 LW_G_SA_PAK,
     &                                 LW_G_SA_PAL,
     &                                 W055_EXT_SA_PAK,
     &                                 W055_EXT_SA_PAL,
     &                                 W110_EXT_SA_PAK,
     &                                 W110_EXT_SA_PAL,
     &                                 PRESSURE_SA_PAK,
     &                                 PRESSURE_SA_PAL,
     &                                 INCD,           ! INPUT
     &                                 KOUNT,
     &                                 IREFYRV,
     &                                 IREFMNV,
     &                                 IOFFYRV,
     &                                 IDAY,
     &                                 ILAT,
     &                                 NUVT,
     &                                 IJPAKZ,
     &                                 NLAT,
     &                                 LONSZ,
     &                                 LEVSA,
     &                                 NBS,
     &                                 NBL)
      END IF

C
C         * INITIALIZE TROPOPAUSE PRESSURE CLIMATOLOGY
C         * TROPPAL GETS JAN AVERAGE VALUES
C         * TROPPAK GETS DEC AVERAGE VALUES
C
      CALL GETGGBX(TROPPAL,NC4TO8("TROP"),NUTP,LON1,NLAT,1,1,GLL)
      CALL GETGGBX(TROPPAK,NC4TO8("TROP"),NUTP,LON1,NLAT,12,1,GLL)
      REWIND NUTP
#endif
C
      call init_ghg_scenario2(interp_ghgts, mynode)
      call init_aerosol_scenario(irefyra,mynode)
      call init_ozone_scenario(irefyro,mynode)
C
C     * ERROR INCONSISTENCY CHECKS.
C
#ifndef transient_aerosol_emissions
      CALL XIT('GCM',-34)
#endif
#ifndef transient_ozone_concentrations
      CALL XIT('GCM',-35)
#endif
#if defined mam
      call mamrad_init3(xvf, pvf, o2vf, cn2vf, ovf, amuvf,
     1                  cpvf, gvf, co2vf,
     2                  effh, effsrc, to2, effo2nir,
     3                  x1chem, x2chem, dxchem, wchem, k1chem,
     4                  wwvs2, wwvs3, wco2s, wco2st,
     5                  wwvl3, wch4l, wo3l, k1co2s, k2co2s,
     6                  pdr, pcd, idr, icd,
     7                  sg,ptoit,co2_ppm,ilev)
#endif
#if defined with_solvar

C.........READ TIME SERIES FOR VARIABILITY OF SOLAR CONTSTANT
C         THERE IS ONE TIME SERIES FOR EACH RADIATION BAND

          INQUIRE(FILE='SOLVAR',EXIST=FOUND)
          IF (FOUND) THEN
            NUSV=NEWUNIT(70)
            OPEN(NUSV,FILE='SOLVAR',FORM='UNFORMATTED')
          ELSE
            WRITE(6,*)'FILE SOLVAR IS MISSING.'
            CALL XIT('GCM:SOLV',-1)
          ENDIF

          DO I=1,9
            WRITE(SV_IB3,'(A,I2.2)')'B1',I
            SV_WRK(:) = 0.0
            CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,
     &                   NC4TO8(SV_IB3(1:4)),-1,IBUF,2*SV_NTS_MAX,OK)
            IF (.NOT.OK) CALL XIT('GCM:SOLV',-2)
            IF (IBUF(5).GT.SV_NTS_MAX) THEN
              WRITE(6,*)
     &        'INCREASE THE VALUE OF SV_NTS_MAX IN MODULE SOLVAR',
     &        ' TO AT LEAST ',IBUF(5)
              CALL XIT('GCM:SOLV',-3)
            ENDIF
            SV_IBUF2=IBUF(2)
            SV_IBUF7=IBUF(7)
            SOLVTS(I,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
            SOLVTS(I,1) = SOLVTS(I,2)
            SOLVTS(I,IBUF(5)+2) = SOLVTS(I,IBUF(5)+1)
          ENDDO

          SV_WRK(:) = 0.0
          CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,NC4TO8("BND2"),
     &                 -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM:SOLV',-4)
          SOLVTS(10,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(10,1) = SOLVTS(10,2)
          SOLVTS(10,IBUF(5)+2) = SOLVTS(10,IBUF(5)+1)

          SV_WRK(:) = 0.0
          CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,NC4TO8("BND3"),
     &                 -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM:SOLV',-5)
          SOLVTS(11,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(11,1) = SOLVTS(11,2)
          SOLVTS(11,IBUF(5)+2) = SOLVTS(11,IBUF(5)+1)

          SV_WRK(:) = 0.0
          CALL GETFLD2(NUSV,SV_WRK,NC4TO8("TIME"),-1,NC4TO8("BND4"),
     &                 -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM:SOLV',-6)
          SOLVTS(12,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(12,1) = SOLVTS(12,2)
          SOLVTS(12,IBUF(5)+2) = SOLVTS(12,IBUF(5)+1)
          CLOSE(NUSV)

          !--- THE STARTING YYYYMM OF THE TIME SERIES IS ENCODED IN IBUF(2)
          SV_START_YEAR=IBUF(2)/100
          SV_START_MONTH=IBUF(2)-100*SV_START_YEAR
          !--- THE STOPPING YYYYMM OF THE TIME SERIES IS ENCODED IN IBUF(7)
          SV_STOP_YEAR=IBUF(7)/100
          SV_STOP_MONTH=IBUF(7)-100*SV_STOP_YEAR

          !--- FILL AN ARRAY WITH TIMES CORRESPONDING TO VALUES IN SOLVTS
          !--- THESE TIMES ARE IN SECONDS SINCE 00H, JAN 1 OF SV_START_YEAR
          !--- THE FIRST ELEMENT OF SOLVTIMES WILL BE 0. THE SECOND ELEMENT
          !--- WILL BE THE STARTING MID MONTH OF THE TIME SERIES. THIS IS DONE
          !--- SO THAT INTERPOLATION BETWEEN 00H, JAN 1 OF SV_START_YEAR AND
          !--- THE FIRST MID MONTH VALUE OF THE TIME SERIES IS VALID.
          SOLVTIMES(:)=0.0
          SV_NTS=1
          SOLVTIMES(1)=0.0
          DO I=SV_START_YEAR,SV_STOP_YEAR
            MON1=1
            MON2=12
            IF (I.EQ.SV_START_YEAR) MON1=SV_START_MONTH
            IF (I.EQ.SV_STOP_YEAR)  MON2=SV_STOP_MONTH
            DO J=MON1,MON2
              SV_DAYS=SV_MM_DAYS(J) + (I-SV_START_YEAR)*365
              SV_NTS=SV_NTS+1
              IF (SV_NTS.GT.SV_NTS_MAX) THEN
                WRITE(6,*)
     &          'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
                CALL XIT('GCM:SOLV',-7)
              ENDIF
              SOLVTIMES(SV_NTS) = 86400.0*SV_DAYS
            ENDDO
          ENDDO

          !--- ADD AN END POINT TO THE SOLVTIMES ARRAY THAT CORREPONDS TO
          !--- 24H, DEC 31 OF SV_STOP_YEAR. THIS IS DONE SO THAT INTERPOLATION
          !--- BETWEEN THAT LAST MID MONTH VALUE OF THE TIME SERIES AND THE END
          !--- OF SV_STOP_YEAR IS VALID.
          SV_NTS=SV_NTS+1
          IF (SV_NTS.GT.SV_NTS_MAX) THEN
            WRITE(6,*)'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
            CALL XIT('GCM:SOLV',-8)
          ENDIF
          SOLVTIMES(SV_NTS) = SOLVTIMES(SV_NTS-1) +
     &                         86400.0*(365.0-SV_MM_DAYS(SV_STOP_MONTH))
#endif
#if defined relax
      if(mynode.eq.0)print *,'kount_rs=',kount_rs
      call tstamp(kount_rs,delt,iyr0,imn0,idy0,ihr0,iymdh0_spc)
      if(mynode.eq.0)print *,'iymdh0_spc1=',iymdh0_spc

      if(relax_spc.eq.1)then
c     get the reanalysis data at this time.
      CALL GETSPN(IORELAX_SPC,ANL_PS(1,irx1),GLL,LATOTAL,LMTOTAL,
     1     LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2     NC4TO8("LNSP"),-1,OK)
      IF (.NOT.OK)  CALL XIT('GETANAL',-1)
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_T(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("TEMP"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-2)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_P(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("VORT"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-3)
         CALL GETSPN(IORELAX_SPC,ANL_C(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8(" DIV"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-4)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_ES(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("  ES"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-5)
      enddo
      endif ! relax_spc

      if(relax_spc_bc.eq.1)then
c     get tendency climatologies at this time
      iymdh0_spc_clm=mod(iymdh0_spc,1000000)+1971000000
      if(mynode.eq.0)print *,'iymdh0_spc_clm1=',iymdh0_spc_clm
      CALL GETSPN(IORELAX_TSPC,ANC_PS(1,irx1),GLL,LATOTAL,LMTOTAL,
     1     LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2     NC4TO8("LNSP"),-1,OK)
      IF (.NOT.OK)  CALL XIT('GETCLIM',-1)
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_T(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("TEMP"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-2)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_P(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("VORT"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-3)
         CALL GETSPN(IORELAX_TSPC,ANC_C(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8(" DIV"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-4)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_ES(1,L,irx1),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("  ES"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-5)
      enddo
      endif ! relax_spc_bc

      if(mynode.eq.0)print *,'kount_re=',kount_re
      call tstamp(kount_re,delt,iyr0,imn0,idy0,ihr0,iymdh0_spc)
      if(mynode.eq.0)print *,'iymdh0_spc2=',iymdh0_spc

      if(relax_spc.eq.1)then
c     get the reanalysis data at this time.
      CALL GETSPN(IORELAX_SPC,ANL_PS(1,irx2),GLL,LATOTAL,LMTOTAL,
     1     LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2     NC4TO8("LNSP"),-1,OK)
      IF (.NOT.OK)  CALL XIT('GETANAL',-1)
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_T(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("TEMP"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-6)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_P(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("VORT"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-7)
         CALL GETSPN(IORELAX_SPC,ANL_C(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8(" DIV"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-8)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_SPC,ANL_ES(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc,
     2        NC4TO8("  ES"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETANAL',-9)
      enddo
      endif ! relax_spc

      if(relax_spc_bc.eq.1)then
c     get tendency climatologies at this time
      iymdh0_spc_clm=mod(iymdh0_spc,1000000)+1971000000
      if(mynode.eq.0)print *,'iymdh0_spc_clm2=',iymdh0_spc_clm
      CALL GETSPN(IORELAX_TSPC,ANC_PS(1,irx2),GLL,LATOTAL,LMTOTAL,
     1     LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2     NC4TO8("LNSP"),-1,OK)
      IF (.NOT.OK)  CALL XIT('GETCLIM',-1)
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_T(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("TEMP"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-6)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_P(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("VORT"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-7)
         CALL GETSPN(IORELAX_TSPC,ANC_C(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8(" DIV"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-8)
      enddo
      DO L=1,ILEV
         CALL GETSPN(IORELAX_TSPC,ANC_ES(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1        LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_spc_clm,
     2        NC4TO8("  ES"),-1,OK)
         IF (.NOT.OK)  CALL XIT('GETCLIM',-9)
      enddo
      endif ! relax_spc_bc

c     read first time step (ocean)
      call tstamp(kount_rs_ocn,delt,iyr0,imn0,idy0,ihr0,iymdh0_ocn)

      if(relax_ocn.eq.1)then
c     get the reference data at this time.
        if(mynode.eq.0)print *,'read SST1',iymdh0_ocn
        CALL GETGGBX(REF_SST(1,irx1_ocn),NC4TO8(" SST"),
     1       -IORELAX_SST,LONSL+1,NLAT,iymdh0_ocn,-1,GLL)
c     Use 1958-1962 climatology for years before 1958 (labeled as year 1957)
        if(iyr0.lt.1958)then
          iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
        else
          iymdh0_ocn_sicn=iymdh0_ocn
        endif

        if(mynode.eq.0)print *,'read SICN1',iymdh0_ocn_sicn
        CALL GETGGBX(REF_SICN(1,irx1_ocn),NC4TO8("SICN"),
     1       -IORELAX_SICN,LONSL+1,NLAT,iymdh0_ocn_sicn,-1,GLL)
c     Re-use year 1948 for earlier years
        if(iyr0.lt.1948)then
          iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
        else
          iymdh0_ocn_sic=iymdh0_ocn/100
        endif
        if(mynode.eq.0)print *,'read SIC1',iymdh0_ocn_sic
        CALL GETGGBX(REF_SIC(1,irx1_ocn),NC4TO8(" SIC"),
     1       -IORELAX_SIC,LONSL+1,NLAT,iymdh0_ocn_sic,-1,GLL)
      endif ! relax_ocn

c     read second time step (ocean)
      call tstamp(kount_re_ocn,delt,
     1            iyr0,imn0,idy0,ihr0,iymdh0_ocn)

      if(relax_ocn.eq.1)then
c     get the reference data at this time.
        if(mynode.eq.0)print *,'read SST2',iymdh0_ocn
        CALL GETGGBX(REF_SST(1,irx2_ocn),NC4TO8(" SST"),
     1       -IORELAX_SST,LONSL+1,NLAT,iymdh0_ocn,-1,GLL)
c     Use 1958-1962 climatology for years before 1958 (labeled as year 1957)
        if(iyr0.lt.1958)then
          iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
        else
          iymdh0_ocn_sicn=iymdh0_ocn
        endif

        if(mynode.eq.0)print *,'read SICN2',iymdh0_ocn_sicn
        CALL GETGGBX(REF_SICN(1,irx2_ocn),NC4TO8("SICN"),
     1       -IORELAX_SICN,LONSL+1,NLAT,iymdh0_ocn_sicn,-1,GLL)
c     Re-use year 1948 for earlier years
        if(iyr0.lt.1948)then
          iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
        else
          iymdh0_ocn_sic=iymdh0_ocn/100
        endif
        if(mynode.eq.0)print *,'read SIC2',iymdh0_ocn_sic
        CALL GETGGBX(REF_SIC(1,irx2_ocn),NC4TO8(" SIC"),
     1       -IORELAX_SIC,LONSL+1,NLAT,iymdh0_ocn_sic,-1,GLL)
      endif ! relax_ocn

c     read first time step (ocean b-c)
      call tstamp(kount_rs_ocn_clm,delt,
     1            iyr0,imn0,idy0,ihr0,iymdh0_ocn_clm)
      iymdh0_ocn_clm=mod(iymdh0_ocn_clm,1000000)+1971000000
      if(mynode.eq.0)print *,'iymdh0_ocn_clm1=',iymdh0_ocn_clm

      if(relax_ocn_bc.eq.1)then
c     read climatological tendencies
        if(mynode.eq.0)print *,'read TBEG1',iymdh0_ocn_clm
        CALL GETGGBX(TNC_TBEG,NC4TO8("TBEG"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
        CALL GETGGBX(TNC_TBEI,NC4TO8("TBEI"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
        CALL GETGGBX(TNC_TBES,NC4TO8("TBES"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
        CALL GETGGBX(TNC_SBEG,NC4TO8("SBEG"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
        CALL GETGGBX(TNC_SBEI,NC4TO8("SBEI"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
        CALL GETGGBX(TNC_SBES,NC4TO8("SBES"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
      endif ! relax_ocn_bc

c     read first time step (land)
      call tstamp(kount_rs_lnd,delt,iyr0,imn0,idy0,ihr0,iymdh0_lnd)
      iymdh0_lnd=iyr0*10000+imn0*100+idy0
      if(mynode.eq.0)print *,'iymdh0_lnd1=',iymdh0_lnd

      if(relax_tg1.eq.1)then
        if(iyr0.ge.1958)then
c     SOIT data are available only from 1958...
          if(mynode.eq.0)print *,'read SOIT',iymdh0_lnd
          CALL GETGGBX(REF_TG1(1,irx1_lnd),NC4TO8("SOIT"),
     1         -IORELAX_TG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
        else
          if(mynode.eq.0)print *,'set SOIT=1e38'
          do i=1,ip0j
            REF_TG1(i,irx1_lnd)=1e38
          enddo
        endif
      endif ! relax_tg1

      if(relax_wg1.eq.1)then
        if(iyr0.ge.1958)then
c     SOIM data are available only from 1958...
          if(mynode.eq.0)print *,'read SOIM',iymdh0_lnd
          CALL GETGGBX(REF_WG1(1,irx1_lnd),NC4TO8("SOIM"),
     1         -IORELAX_WG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
        else
          if(mynode.eq.0)print *,'set SOIM=1e38'
          do i=1,ip0j
            REF_WG1(i,irx1_lnd)=1e38
          enddo
        endif
      endif ! relax_wg1

c     read second time step (land)
      call tstamp(kount_re_lnd,delt,iyr0,imn0,idy0,ihr0,iymdh0_lnd)
      iymdh0_lnd=iyr0*10000+imn0*100+idy0
      if(mynode.eq.0)print *,'iymdh0_lnd2=',iymdh0_lnd

      if(relax_tg1.eq.1)then
        if(iyr0.ge.1958)then
c     SOIT data are available only from 1958...
          if(mynode.eq.0)print *,'read SOIT',iymdh0_lnd
          CALL GETGGBX(REF_TG1(1,irx2_lnd),NC4TO8("SOIT"),
     1         -IORELAX_TG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
        else
          if(mynode.eq.0)print *,'set SOIT=1e38'
          do i=1,ip0j
            REF_TG1(i,irx2_lnd)=1e38
          enddo
        endif
      endif ! relax_tg1

      if(relax_wg1.eq.1)then
        if(iyr0.ge.1958)then
c     SOIM data are available only from 1958...
          if(mynode.eq.0)print *,'read SOIM',iymdh0_lnd
          CALL GETGGBX(REF_WG1(1,irx2_lnd),NC4TO8("SOIM"),
     1         -IORELAX_WG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
        else
          if(mynode.eq.0)print *,'set SOIM=1e38'
          do i=1,ip0j
            REF_WG1(i,irx2_lnd)=1e38
          enddo
        endif
      endif ! relax_wg1

c     read first time step (land b-c)
      call tstamp(kount_rs_lnd_clm,delt,
     1     iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
      iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
      if(mynode.eq.0)print *,'iymdh0_lnd_clm1=',iymdh0_lnd_clm

      if(relax_tg1_bc.eq.1)then
        if(mynode.eq.0)print *,'iymdh0_lnd_clm1 TTG1=',iymdh0_lnd_clm
        CALL GETGGBX(REC_TG1(1,irx1_lnd_clm),NC4TO8("TTG1"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
      endif ! relax_tg1_bc

      if(relax_wg1_bc.eq.1)then
        if(mynode.eq.0)print *,'iymdh0_lnd_clm1 TWG1=',iymdh0_lnd_clm
        CALL GETGGBX(REC_WG1(1,irx1_lnd_clm),NC4TO8("TWG1"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
      endif ! relax_wg1_bc

c     read second time step (land b-c)
      call tstamp(kount_re_lnd_clm,delt,
     1            iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
      iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
      if(mynode.eq.0)print *,'iymdh0_lnd_clm2=',iymdh0_lnd_clm

      if(relax_tg1_bc.eq.1)then
        if(mynode.eq.0)print *,'iymdh0_lnd_clm1 TTG2=',iymdh0_lnd_clm
        CALL GETGGBX(REC_TG1(1,irx2_lnd_clm),NC4TO8("TTG1"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
      endif ! relax_tg1_bc

      if(relax_wg1_bc.eq.1)then
        if(mynode.eq.0)print *,'iymdh0_lnd_clm1 TWG2=',iymdh0_lnd_clm
        CALL GETGGBX(REC_WG1(1,irx2_lnd_clm),NC4TO8("TWG1"),
     1       -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
      endif ! relax_wg1_bc
#endif

#if defined agcm_river_routing
C
C     * GET THE TARGETTING PARAMETERS USED TO MOVE LAND MOISTURE TO OCEANS.
C
      CALL GETRPARM(NURT,SLOPE,WIDTH,LENGTH,DIRECTION,GW_DELAY,
     1              LAT1X,LAT2X,LAT3X,LAT4X,LAT5X,LAT6X,LAT7X,
     2              LON1X,LON2X,LON3X,LON4X,LON5X,LON6X,LON7X,
     3              GC,LONSL,NLAT)
#endif
C----------------------------------------------------------------------
      IF (KSTART.LE.0)                                              THEN
C
C       * SECTION 1-A. INPUT FOR INITIAL START OF THE MODEL, I.E. KOUNT=0.
C       *              GET GRID PHYSICS FROM NUGG AND
C       *              SPECTRAL FIELDS FROM NUSP.
#include "gcm18_init.h"
      ELSE
C
C       * SECTION 1-B. INPUT FOR A RESTART OF THE MODEL.
C       * READ DATA FROM FILE NUSP

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),
     &                      date_time)
        w1_rrstart = timer(date_time)
        w1_agcm    = w1_rrstart
      endif
c
c     * initialize accumulation timers to zero.
c     * for i/o and energetics, only need wall-clock for node0.
c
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

      CALL RSTARTH(
     1       +1,   NUSP,
     2       LC,     LG,     LO,    LF, LAIR,    LS,    LH,  LX,
     3      LSW,    LLW,    LCT,    LGT,  LCTEM,   LSWT,   LLWT,  LTKET,
     4      LSA,    LEV,   IBUF,   IDAT,  IJPAK,
     5    KOUNT,  LRLMT,   KHEM,     SG,     SH,
     6     DELT,   IDAY,   LDAY,   MDAY,  MDAYT,  NDAYS,  NSECS,  AVGPS,
     7      LAY, ICOORD,  PTOIT,  MOIST, ITRVAR,
     8    INDXA,
     9   INDXNA, TRACNA(1,INP), TRACNA(1,INM),
     A   ITRLVS, ITRLVF, IVTAU,
     B        P,      C,      T,     ES,
     C       PM,     CM,     TM,    ESM,
     D       PS,    PSM,   PHIS,   TRAC,   TRACM,
     E      GLL,LSRTOTAL,
     F  XSRCRAT,XSRCRM1,    XPP,    XP0,    XPM, TFICXM,
     G    XSRC0,  XSRCM,  XSCL0,  XSCLM,   TMIN,   XREF, XPOW, XMIN)

C     * WRITE-OUT ARRAYS X WHICH CONTAIN X'(T).

      CALL SPTEMP(+1,P,  C,  T,  ES,  PS,  TRAC,
     1            PMB,CMB,TMB,ESMB,PSMB,TRACMB,
     2            ITRSPEC,NTRSPEC,ILEV,LEVSPEC,LA)

C     * RESTORE X(T) FROM X'(T) IN ARRAYS X AND X''(T-1) IN XMA.

      CALL UFILTRE (P,C,T,ES,PS, PM ,CM ,TM ,ESM ,PSM ,
     1              FP,FC,FT,FS,FPS, ILEV,LEVSPEC,LA)
      IF (ITRVAR.NE.NC4TO8("SL3D") .AND. ITRVAR.NE.NC4TO8("SLQB"))
     1     CALL UNDOTF1(TRAC,TRACM,FX,LA*ILEV*NTRSPEC)

      ENDIF    ! KSTART .LE. 0
C---------------------------------------------------------------------
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_rrstart = timer(date_time)
        wc_rrstart = w2_rrstart - w1_rrstart
      endif
#endif
C
#ifdef with_COUPLED_
C     * IF A COUPLED OCEAN IS USED, GET THE UPDATED FIELDS FROM THE
C     * COUPLER. ALSO RESET MDAY FOR INTERPOLATION WITHIN AGCM.
C
#if defined (agcm_ctem)
C
C CTEM - INITIALIZE INTERCELLULAR CO2 CONCENTRATIONS TO ZERO
C
          TAPTL = 0.
       FSNOWPTL = 0.
       TCANOPTL = 0.
       TCANSPTL = 0.
        TBARPTL = 0.
       TBARCPTL = 0.
      TBARCSPTL = 0.
       TBARGPTL = 0.
      TBARGSPTL = 0.
      THLIQCPTL = 0.
      THLIQGPTL = 0.
        ANCSPTL = 0.
        ANCGPTL = 0.
       RMLCSPTL = 0.
       RMLCGPTL = 0.
      THICECPTL = 0.
C
C     * HERE ARE THE TIME VARIABLES USED FOR CTEM:
C
C     MONTH             ! Extended time month  (1, 2, 3 ...  12)
C     IYMD              ! Timestamp to use in restart and output file (YYYYMMDD)
C
C
      MAXC=(LONSL+1)*NLAT
      MONTH=IMDH/10000
      IYMD = IYEAR*10000+IMDH/100
C
C     * READ CTEM AN FILE.
C
      CALL GETCTEMAN(NUCTEMAN,WETFPAK,WETSPAK,LGHTPAK,
     1               MONTH,LON1,NLAT,IJPAK,GLL)
C
C     * READ CTEM RESTART.
C
      CALL RESTART_CTEM(+1, LUTS,
     1                  LCT, LGT, LCTEM, LCTG, LCTEMG,
     2                  LEV, IBUF, IDAT, IYMD, KHEM, GLL)
C
C     * INITIALIZE CTEM TIMEKEEPING VARIABLES.
C
      LNDCVRYR2 = IYEAR + LNDCVR_OFFSET ! YEAR FOR WHICH WE WANT TO GET THE LAND COVER
C
      CALL CTEM_INIT(NULUC,NEWFPAT,PREFPAT,C_CLIM_TIME,
     1               MONTH,IYEAR,IDAY,
     2               LNDCVRYR1,LNDCVRYR2,LNDCVRMOD,LNDCVR_OFFSET,
     3               LCTEM,ICTEM,NTLD,LON1,NLAT,IJPAK,GLL)
#endif
#ifdef use_cancpl
      !--- Define AGCM coordinates and grid cell area for use
      !--- in the coupler
      call coupler_atm_coords(lon_coord,lat_coord,gauss_wgt,cell_area,
     1     int(lonsl,kind=8),int(nlat,kind=8),real(pii,kind=8),
     2     earth_radius)

      !--- Coupler related initialization
      rflndpak=flndpak+flkupak+flkrpak
#if defined use_canam_32bit
      rflndpak8=rflndpak
      call coupler_atm_init(
     1     int(lonsl,kind=4),int(nlat,kind=4),int(ilat,kind=4),
     2     int(ijpak,kind=4),int(kstart,kind=4),int(ksteps,kind=4),
     3     int(kount,kind=4),int(kfinal,kind=4),real(delt,kind=8),
     4     rflndpak8,earth_radius,
     5     lon_coord,lat_coord,gauss_wgt,cell_area,
     6     logical(with_biogeochem,kind=4),
     7     logical(with_agcm_river_routing,kind=4))
#else
      call coupler_atm_init(lonsl,nlat,ilat,ijpak,kstart,ksteps,
     1     kount,kfinal,delt,rflndpak,earth_radius,
     2     lon_coord,lat_coord,gauss_wgt,cell_area,
     3     with_biogeochem,with_agcm_river_routing)
#endif
#endif
C
      DO ICOUNT = 1, 9999999
C
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w1_rcoup   = timer(date_time)
      endif
#endif
C
      IF(MYNODE.EQ.0) THEN
#ifdef use_cancpl
        call recv_data_rec(msg, cpl_master, "MSG")
#else
        call Recv_fld (MSG,  JBUF,   coupler, d_msg)
#endif
      END IF

      MSG_MPI = MSG(1)

      IF (NNODE  > 1) THEN
       CALL MPI_BCAST(MSG_MPI, ONE_4, MY_INT_TYPE, ZERO_4,
     +                AGCM_COMMWRLD, ierr)
      ENDIF
C
C     * EXIT LOOP IF WE ARE AT THE END OF THE RUN.
C
      IF (MSG_MPI .NE. 1) GO TO 999
C
C     * OPEN OUTGCM,OUTEND,OUTINV AND OUT3HR LOGICAL UNITS DIFFERENTLY, BASED ON
C     * WHETHER DOING PARALLEL I/O OR NOT.
C
      WRITE(6,*)'ICOUNT,IYEAR,IMDH=',ICOUNT,IYEAR,IMDH
      IMM=IMDH/10000
      IDD=(IMDH-IMM*10000)/100
      IHH=IMDH-IMM*10000-IDD*100
C
C     * UPDATE CTEM TIMEKEEPING VARIABLES.
C
      IF(LNDCVRMOD.EQ.12345)THEN
        LNDCVRYR2 = IYEAR + LNDCVR_OFFSET ! YEAR FOR WHICH WE WANT TO GET THE LAND COVER
      ENDIF

      IF (IDD*100+IHH.EQ.100)THEN
C
C     * OPEN NEW FILES AT THE BEGINNING OF EACH MONTH
C
        ONAME(1:6)='OUTGCM'
        TNAME(1:6)='OUTEND'
        INAME(1:6)='OUTINV'
        HNAME(1:6)='OUT3HR'
        CNAME(1:6)='OUTCTM'
        SNAME(1:6)='OUTSIT'
        NLNGTH=6
C
C     * APPEND YYYYMM
C
        WRITE(ONAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        WRITE(TNAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        WRITE(INAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        WRITE(HNAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        WRITE(CNAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        WRITE(SNAME((NLNGTH+1):(NLNGTH+6)),'(I0.4,I0.2)')IYEAR,IMM
        NLNGTH=NLNGTH+6
#if defined cf_sites
        WRITE(6,*)'SNAME=',SNAME(1:NLNGTH)
        OPEN(NUSITE,FILE=SNAME(1:NLNGTH),FORM='UNFORMATTED')
#endif
#if defined parallel_io
C
C     * APPEND MYNODE
C
        WRITE(ONAME((NLNGTH+1):(NLNGTH+3)),'(A1,I0.2)')'_',MYNODE
        WRITE(TNAME((NLNGTH+1):(NLNGTH+3)),'(A1,I0.2)')'_',MYNODE
        WRITE(INAME((NLNGTH+1):(NLNGTH+3)),'(A1,I0.2)')'_',MYNODE
        WRITE(HNAME((NLNGTH+1):(NLNGTH+3)),'(A1,I0.2)')'_',MYNODE
        WRITE(CNAME((NLNGTH+1):(NLNGTH+3)),'(A1,I0.2)')'_',MYNODE
        NLNGTH=NLNGTH+3
#endif
        WRITE(6,*)'ONAME=',ONAME(1:NLNGTH)
        WRITE(6,*)'TNAME=',TNAME(1:NLNGTH)
        WRITE(6,*)'INAME=',INAME(1:NLNGTH)
        WRITE(6,*)'HNAME=',HNAME(1:NLNGTH)
        WRITE(6,*)'CNAME=',CNAME(1:NLNGTH)
        OPEN(NUPR, FILE=ONAME(1:NLNGTH),FORM='UNFORMATTED')
        OPEN(NUTD, FILE=TNAME(1:NLNGTH),FORM='UNFORMATTED')
        OPEN(NUINV,FILE=INAME(1:NLNGTH),FORM='UNFORMATTED')
        OPEN(NU3HR,FILE=HNAME(1:NLNGTH),FORM='UNFORMATTED')
#if defined (agcm_ctem)
        OPEN(NUTM, FILE=CNAME(1:NLNGTH),FORM='UNFORMATTED')
#endif
      ENDIF
C
C     * INITIALIZE COUPLING ACCUMULATION FIELDS.
C
      GTPAX=0.
      CALL PKZEROS2(BEGIPAL, IJPAK,   1)
      CALL PKZEROS2(BEGOPAL, IJPAK,   1)
      CALL PKZEROS2(BWGIPAL, IJPAK,   1)
      CALL PKZEROS2(BWGOPAL, IJPAK,   1)
      CALL PKZEROS2( UFSPAL, IJPAK,   1)
      CALL PKZEROS2( VFSPAL, IJPAK,   1)
      CALL PKZEROS2(UFSIPAL,IJPAK,   1)
      CALL PKZEROS2(VFSIPAL,IJPAK,   1)
      CALL PKZEROS2(UFSOPAL,IJPAK,   1)
      CALL PKZEROS2(VFSOPAL,IJPAK,   1)
      CALL PKZEROS2(ROFOPAL, IJPAK,   1)
      CALL PKZEROS2(FSGIPAL, IJPAK,   1)
      CALL PKZEROS2(FSGOPAL, IJPAK,   1)
      CALL PKZEROS2(OFSGPAL, IJPAK,   1)
      CALL PKZEROS2(HSEAPAL, IJPAK,   1)
      FCOOPAK=0.
      CALL PKZEROS2(RAINSPAL,IJPAK,   1)
      CALL PKZEROS2(SNOWSPAL,IJPAK,   1)
      CALL PKZEROS2(SLIMPAL, IJPAK,   1)
      CALL PKZEROS2(SLIMPlw, IJPAK,   1)
      CALL PKZEROS2(SLIMPsh, IJPAK,   1)
      CALL PKZEROS2(SLIMPlh, IJPAK,   1)
      CALL PKZEROS2(PMSLPAL, IJPAK,   1)
      CALL PKZEROS2( SWAPAL, IJPAK,   1)
      CALL PKZEROS2(ROFPAL,  IJPAK,   1)

      DO N=1,NTRAC
        CALL PKZEROS2(XSRFPAL(1,N),IJPAK,   1)
      ENDDO
C
      MDAY=IDAY+NINT(DELT*FLOAT(KSTEPS)/86400.)

      CALL CPU_TIME(SECM1)
      IF(MYNODE.EQ.0)THEN
        IF(ICOUNT.EQ.1)THEN
          WRITE(6,6010) KOUNT,(SECM1-SECM0)
        ELSE
          WRITE(6,6011) KOUNT,(SECM1-SECM4)*1000.
        ENDIF
      ENDIF
C
#if defined use_canam_32bit
C
C    * SNOPAT8 needs to be defined from the field read in the restart in case it is
C    * not read in the coupler. This is true for AMIP mode.
C
      GTPAT8=0
      SICPAK8=0.
      SICNPAK8=0.
      SNOPAT8=SNOPAT(:,IOSIC)
      FCOOPAK8=0.
C
      CALL COUPLER_IN(
     1 GTPAT8,SICPAK8,SICNPAK8,SNOPAT8,FCOOPAK8,
     2 int(IJPAK,kind=8),int(LON1,kind=8),
     3 int(ILAT,kind=8),int(NLAT,kind=8))
C
      GTPAT(:,IOWAT)=GTPAT8
      SICPAK=SICPAK8
      SICNPAK=SICNPAK8
      SNOPAT(:,IOSIC)=SNOPAT8
      FCOOPAK=FCOOPAK8
#else
      CALL COUPLER_IN(
     1 GTPAT(1,IOWAT),SICPAK,SICNPAK,SNOPAT(1,IOSIC),FCOOPAK,
     2 IJPAK,LON1,ILAT,NLAT)
#endif
C
      CALL CPU_TIME(SECM2)
      IF(MYNODE.EQ.0)THEN
        WRITE(6,6012) KOUNT,(SECM2-SECM1)*1000.
      ENDIF

      DO I=1,LONSL*ILAT
        XSFXPAK(I,ICO2)=0.
      ENDDO
#if defined (carbon)
C
C     * OBTAIN INTERPOLATED CO2 SURFACE EMISSIONS TO CURRENT TIMESTEP AND
C     * ADD TO "XSFX" ARRAY.
C
C     * FOR ANTHROPOGENIC EMISSIONS, SINCE MDAYT IS NOT CHANGED UNTIL
C     * CALL TO ROUTINE "GETMDAYT" FURTHER DOWN, CALL THIS WITH THE COUPLING
C     * "DELT" AND WITH DUMMY NAMES FOR OTHER VARIABLES BEFORE CALLING "INTFLD",
C     * TO PRESERVE THE INTEGRITY OF THE SUBSEQUENT CALL.
C
      MDAYTX=MDAYT
      IF (INCD.NE.0 .AND. IDAY.EQ.MDAYT)                    THEN
       CALL GETMDAYT(MDAYTX,MDAYTX1,IDAY,MONX,MONX1)
      ENDIF
C
      GMT=FLOAT(NSECS)
      IJST=1
      IJEND=LONSL*ILAT
      DELTC=REAL(ISBEG)*DELT
      CALL INTFLD(ECO2PAK,ECO2PAL,IJST,IJEND,IP0J,DELTC,GMT,IDAY,MDAYTX)
C
      DO I=1,LONSL*ILAT
        XSFXPAK(I,ICO2) = XSFXPAK(I,ICO2) + ECO2PAK(I)
      ENDDO
#if defined (biogeochem)
C
C     * ADD CO2 FLUX FROM COUPLER OVER NON-LAND.
C
      DO I=1,LONSL*ILAT
        XSFXPAK(I,ICO2) = XSFXPAK(I,ICO2) +
     1                    FCOOPAK(I)*(1.-FLNDPAK(I)-FLKUPAK(I))
      ENDDO
#endif
#if defined (agcm_ctem)
C
C     * ADD CO2 FLUX FROM CTEM TO THAT (PASSED FROM THE COUPLER) FOR THE OCEAN.
C
      DO M=1,NTLD
      DO I=1,LONSL*ILAT
        XSFXPAK(I,ICO2) = XSFXPAK(I,ICO2) +
     1                    (FCOLPAT(I,M)*0.044011)*FAREPAT(I,M)
      ENDDO
      ENDDO
#endif
#endif
#endif
C---------------------------------------------------------------------
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_rcoup   = timer(date_time)
        wc_rcoup   = w2_rcoup - w1_rcoup
      endif
#endif
C     * SECTION 2. BEGIN TIMESTEP.
C     *            GMT = GREENWICH TIME OF DAY (SEC).
C     *            GET NEW PHYSICS FIELDS AS REQUIRED.

  200 CONTINUE
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w1_bndforc = timer(date_time)
#endif
      IF (INCD.NE.0 .AND. IDAY.EQ.LDAY)                          THEN
C
C         * GET NEW LDAY VALUE.
C
          CALL GETLDAY(LDAY,IDAY)
      ENDIF

      IF (INCD.NE.0 .AND. IDAY.EQ.MDAYT)                    THEN
          CALL GETMDAYT(MDAYT,MDAYT1,IDAY,MON,MON1)
#include "getemip2.h"
#if defined (pla)
#if defined (pfrc)
      CALL GETFRC (AMLDFPAK,REAMFPAK,VEAMFPAK,FR1FPAK,FR2FPAK,
     1             SSLDFPAK,RESSFPAK,VESSFPAK,DSLDFPAK,REDSFPAK,
     2             VEDSFPAK,BCLDFPAK,REBCFPAK,VEBCFPAK,OCLDFPAK,
     3             REOCFPAK,VEOCFPAK,ZCDNFPAK,BCICFPAK,BCDPFPAK,
     4             AMLDFPAL,REAMFPAL,VEAMFPAL,FR1FPAL,FR2FPAL,
     5             SSLDFPAL,RESSFPAL,VESSFPAL,DSLDFPAL,REDSFPAL,
     6             VEDSFPAL,BCLDFPAL,REBCFPAL,VEBCFPAL,OCLDFPAL,
     7             REOCFPAL,VEOCFPAL,ZCDNFPAL,BCICFPAL,BCDPFPAL,
     8             LON1,NLAT,ILEV,INCD,IDAY,MDAYT,MDAYT1,
     9             KOUNT,IJPAK,NUPF,LH,GLL)
#endif
#endif
C
#if defined transient_ozone_concentrations
      CALL GETRANOZ(OZPAK,OZPAL,NC4TO8("  OZ"),LO,LEVOZ,
     1              LON1,NLAT,INCD,IREFYRO,IDAY,KOUNT,IJPAK,
     2              NUOZ_RAD,GLL)
C
c     CALL GETRANOZ(O3CPAK,O3CPAL,NC4TO8("  O3"),LOCHEM,LEVOZC,
c    1              LON1,NLAT,INCD,IREFYRO,IDAY,KOUNT,IJPAK,
c    2              NUOZ_CHEM,GLL)
C
C     * THESE ARE ZEROED OUT BECAUSE USING OXIDANT OZONE FOR "OZCHM".
C
      O3CPAK=0.
      O3CPAL=0.
#endif
C
#if defined carbon
#ifndef specified_co2
C
C     * GET MONTHLY CO2 SURFACE EMISSION VALUES.
C
         print *, '0before getco2e: iday,mdayt,irefyre,irefmne = ',
     1                              iday,mdayt,irefyre,irefmne
         CALL GETCO2E(ECO2PAK,ECO2PAL,LON1,NLAT,
     &                IREFYRE,IREFMNE,IDAY,KOUNT,IJPAK,NUEM,GLL)
#endif
#endif
C
#if defined explvol
C
C         * GET MONTHLY VOLCANIC AEROSOL OPTICAL DEPTH VALUES
C
      IF (IVTAU .EQ. 1) THEN ! Sato-like
         CALL GETVTAU(VTAUPAK,VTAUPAL,LON1,NLAT,
     &                IREFYRV,IREFMNV,IDAY,KOUNT,IJPAK,NUVT,GLL)
      ELSEIF (IVTAU .EQ. 2) THEN ! ETHZ
         CALL GET_STRAT_AEROSOL_OPTICS(SW_EXT_SA_PAK, ! OUTPUT
     &                                 SW_EXT_SA_PAL,
     &                                 SW_SSA_SA_PAK,
     &                                 SW_SSA_SA_PAL,
     &                                 SW_G_SA_PAK,
     &                                 SW_G_SA_PAL,
     &                                 LW_EXT_SA_PAK,
     &                                 LW_EXT_SA_PAL,
     &                                 LW_SSA_SA_PAK,
     &                                 LW_SSA_SA_PAL,
     &                                 LW_G_SA_PAK,
     &                                 LW_G_SA_PAL,
     &                                 W055_EXT_SA_PAK,
     &                                 W055_EXT_SA_PAL,
     &                                 W110_EXT_SA_PAK,
     &                                 W110_EXT_SA_PAL,
     &                                 PRESSURE_SA_PAK,
     &                                 PRESSURE_SA_PAL,
     &                                 INCD,           ! INPUT
     &                                 KOUNT,
     &                                 IREFYRV,
     &                                 IREFMNV,
     &                                 IOFFYRV,
     &                                 IDAY,
     &                                 ILAT,
     &                                 NUVT,
     &                                 IJPAKZ,
     &                                 NLAT,
     &                                 LONSZ,
     &                                 LEVSA,
     &                                 NBS,
     &                                 NBL)
      END IF

C
C         * GET TROPOPAUSE PRESSURE FOR NEXT MONTH
C
          MON_NEXT = IDAY/30+2
          IF (MON_NEXT.GT.12) MON_NEXT=1
          IF (MON_NEXT.EQ.1) REWIND NUTP
          CALL GETGGBX(TROPPAL,NC4TO8("TROP"),NUTP,LON1,NLAT,
     &                 MON_NEXT,1,GLL)
#endif
C
          IF(ITRAFLX.NE.0)                         THEN
C
C           * READ SPECIFIED TRACER SURFACE FLUX FROM A FILE AS RUN IS
C           * PROGRESSING.
C
            DO N=1,NTRAC
              IF(ITRSRF(N).EQ.1) THEN
                CALL GETXFXX(NUXSFX,XSFXPAK(1,N),XSFXPAL(1,N),
     1                       LON1,NLAT,INCD,IDAY,MDAYTP,KOUNT,GLL,
     2                       ITRNAM(N))
              ENDIF
            ENDDO
          ENDIF
      ENDIF

      GMT = FLOAT(NSECS)
      DAY = FLOAT(IDAY)+GMT/86400.
      CALL SDET4(MONTH,DAY)
#if defined (agcm_ctem)
C
C     * GET NEW CTEM VEGEGATION FRACTION SET IF HAVE REACHED
C     * NEW MID-MONTH ON FINAL COUPLING STEP OF DAY.
C
      IF(GMT.EQ.0. .AND.
     1   IDAY.EQ.START_DAYS_OF_MONTHS(MONTH)+14 .AND.
     2   LNDCVRMOD.EQ.12345)                           THEN
        CALL GETCTEMF (NULUC,NEWFPAT,PREFPAT,C_CLIM_TIME,
     1                 MONTH,IDAY,
     2                 LNDCVRYR1,LNDCVRYR2,
     3                 LCTEM,ICTEM,NTLD,LON1,NLAT,IJPAK,GLL)
      ENDIF
#endif
#if defined with_solvar
C
C     * INTERPOLATE SOLAR CONSTANT VARIABILITY TO CURRENT TIME STEP.
C
      SV_CURR_TIME=(IYEAR-SV_START_YEAR)*3.1536E7
     &             + (DAY-1.0)*86400
      CALL TSINT(SOLV,SV_CURR_TIME,SOLVTIMES,SOLVTS,12,12,SV_NTS)
#endif
C
      CALL SAVING9 (LSSP,LSGG,LSRAD,LSBEG,LSTR,LSHF,LCSW,LCLW,LSCOSP,
     1              ISSP,ISGG,ISRAD,ISBEG,ISTR,ISHF,ICSW,ICLW,ISCOSP,
     2              ISST,
     2              LSDAY,LS3HR,LSST,DELT,NDAYS,NSECS)
C
C     * ABORT IF FIRST TIMESTEP OF A RUN IS NOT A FULL RADIATION CALCULATION.
C     * THIS IS NECESSARY SINCE WE DON'T SAVE THE INTERMEDIATE INSTANTANEOUS
C     * RADIATIVE FLUXES OR HEATING RATES IN THE RESTART!
C
      IF(KOUNT.LE.KSTART .AND. (.NOT.LCSW .OR. .NOT.LCLW)) THEN
        CALL XIT('GCM',-24)
      ENDIF
C
C     * CALCULATE MONTHLY SAVING FREQUENCY FOR CURRENT TIMESTEP.
C
      CALL MONSAV(ISMON,IDAY,DELT)
C
C     * CALCULATE END OF MONTH SAVING LOGICAL SWITCH LSEMON
C
      CALL EMONSAV(LSEMON,IDAY,NSECS,DELT)
C
      IF (INTERP_GHGTS .AND. (LSDAY .OR. KOUNT.LE.KSTART)) THEN

        !--- curr_time is years since 1850
        !--- This assumes kount=0 corresponds to 00Z Jan 1, of Iyear
        !--- where Iyear is the value of iyear on initial start up
        steps_this_year=mod(kount,nint(steps_per_year))
        curr_time = iyear+steps_this_year/steps_per_year

        !--- Interpolate GHG scenario values to the current time
        call interp_ghg_scenario2(curr_time, kount, mynode)

      ENDIF

#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
      !--- Interpolate intra-annual co2 range to current day and add
      !--- to current daily ppm value.
      !--- for ppmv->mmr conversion for co2, 1.5188126 = 44. / 28.97

      call interp_specified_anncycle_co2 (co2_lowlev_anncycle,
     1         delt,gmt,iday,mdayt)
      co2_mmr_lowlev = 1.5188126*(co2_ppm + 1.e-6*co2_lowlev_anncycle)
#endif
#endif

#if defined radforce
C
C     * INTERPOLATION OF RADIATIVE FORCING SCENARIOS.
C
      IF ((LSDAY .OR. KOUNT.LE.KSTART) .AND.
     &     (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESA1B' .OR.
     &      TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESA2'  .OR.
     &      TRIM(ADJUSTL(RF_SCENARIO)).EQ.'SRESB1')) THEN
        !--- curr_time is the time in years and must fall within the range
        !--- of the YEARS_ array. The YEARS_ array begins at year 0 so the
        !--- KOUNT value used in the calculation of curr_time must be
        !--- adjusted accordingly.
        KOFF=STEPS_PER_YEAR*(START_YEAR_R-1)
        curr_time = FLOAT(KOUNT-KOFF)/STEPS_PER_YEAR
        IF (MYNODE.EQ.0) THEN
          write(6,*)'GCM: Interpolating GHG values at ',
     &              ' KOUNT = ',KOUNT,'  CURR_TIME = ',CURR_TIME
        ENDIF

        IF (CURR_TIME.LE.YEARS_GHG(NTGHG)) THEN
          !--- interpolate GHG constituents to curr_time
          CALL TSINT(CURR_GHG,CURR_TIME,YEARS_GHG,GHGTS,NGHG,NGHG,NTGHG)
        ELSE
          !--- for times greater than YEARS_GHG(NTGHG) set the GHG
          !--- constituents to a fixed value equal to that at
          !--- time YEARS_GHG(NTGHG) and issue a warning
          CURR_GHG(:) = GHGTS(:,NTGHG)
          IF (MYNODE.EQ.0) THEN
            WRITE(6,*)'GCM: *** WARNING GHG constituent values fixed ',
     &                'beyond the end of the available GHG time series'
          ENDIF
        ENDIF
        IF (MYNODE.EQ.0) THEN
          WRITE(6,'(A,1P6E16.8)')'CURR_GHG(:) = ',CURR_GHG(:)
        ENDIF
      ENDIF
#endif
C
C CREATE THE RANDOM NUMBER SEED FOR THE RNG
C
      IF (KOUNT .GE. 0) THEN
         ISEED(:) = 2*KOUNT + 2 + pp_rdm_num_pert
      ELSEIF (KOUNT .LT. 0) THEN
         WRITE(6,*) 'Negative KOUNT is bad for random number generator'
         WRITE(6,*) 'Using absolute value of KOUNT'
         ISEED(:) = ABS(KOUNT)*2 + 2 + pp_rdm_num_pert
      END IF
C
      CALL RANDOM_SEED(SIZE=N_ISEED)
      CALL RANDOM_SEED(PUT=ISEED(1:N_ISEED))
C
C     * Prime the RNG.
C
      DO ix = 1,10
         CALL RANDOM_NUMBER(RANDUMB)
      END DO
C
C     * Fill in the seeds.
C
      RMAX_INT = (2D0**30)
      R_ONE = 1D0
      DO L = 1, 4

         CALL RANDOM_NUMBER(RANDUMB)
         RANDOMPAK(IP0J) = 0.0
         CALL RGTOCG2(RANDOMPAK,RANDUMB,LONSL,NLAT,ILAT)

         DO I = 1, IP0J
            RANDOM_LOC     = RANDOMPAK(I)*RMAX_INT
            RANDOM_LOC     = MAX(RANDOM_LOC, R_ONE)
            ISEEDPAK(I,L)  = MIN(RANDOM_LOC, RMAX_INT)
         END DO ! I
      END DO  ! L

C
C     * ENSURE CALCULATING SHORTWAVE RADIATION IF THIS IS A FULL
C     * LONGWAVE RADIATION STEP, SINCE THE FULL LONGWAVE RADIATION
C     * CALCULATION REQUIRES OZONE WHICH IS CALCULATED AT EACH
C     * SHORTWAVE RADIATION STEP.
C
      IF(LCLW) LCSW=.TRUE.
C
C     * INITIALIZE T-1 FIELDS AND WRITE-OUT T FIELDS
C     * AT FIRST (FORWARD) TIMESTEP.
C
      IF(IFDIFF.EQ.1) THEN
         CALL CCOPY (LA*ILEV,  P ,1,  PM  ,1)
         CALL CCOPY (LA*ILEV,  C ,1,  CM  ,1)
         CALL CCOPY (LA*ILEV,  T ,1,  TM  ,1)
         CALL CCOPY (LA*LEVS, ES ,1, ESM  ,1)
         CALL CCOPY (LA     , PS ,1, PSM  ,1)
         CALL CCOPY (LA*ILEV*NTRSPEC,TRAC,1,TRACM,1)
C
         CALL SPTEMP(+1,P,  C,  T,  ES,  PS,  TRAC,
     1               PMB,CMB,TMB,ESMB,PSMB,TRACMB,
     2               ITRSPEC,NTRSPEC,ILEV,LEVSPEC,LA)
      ENDIF
#if defined (dynrhs)
c
c     * store prognostic fields into work arrays before dynamics.
c
      DO MNK=1,ILEV*LA
        PX(MNK) = P(MNK)
        CX(MNK) = C(MNK)
        TX(MNK) = T(MNK)
      ENDDO
C
      DO MNK=1,LEVS*LA
        ESX(MNK) = ES(MNK)
      ENDDO
#endif

C
C        * PERMUTE TIME LEVEL INDICES OF TRACNA.
C
         INX=INM
         INM=INP
         INP=INX
C
C     * SAVE INPUT SPECTRAL/GRID FIELDS.
C
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_bndforc = timer(date_time)
      w1_saveinp = w2_bndforc
      wc_bndforc = wc_bndforc + (w2_bndforc - w1_bndforc)
#endif
C
C     * BEFORE SAVING, CALCULATE LAND SURFACE FIELDS AVERAGED OVER
C     * MOSAIC.
C
      IF(KOUNT.LE.KSTART)                                      THEN
C
C       * INITIALIZE PAK OUTPUT ARRAYS BEFORE SUM OVER MOSAIC.
C
        TGPAK=0.   ; WGLPAK=0.  ; WGFPAK=0.
        ZPNDPAK=0. ; TBASPAK=0. ;
        TVPAK=0.   ; WVLPAK=0.  ; WVFPAK=0.
        TTPAK=0.   ; MVPAK=0.   ; WSNOPAK=0.
        DPTHPAK=0.

        DO I=1,LONSL*ILAT
          IF(FLNDPAK(I).GT.0.) THEN
            DO M=1,NTLD
              FACG=FAREPAT(I,M)/FLNDPAK(I)
              DPTHPAK(I) = DPTHPAK(I) + DPTHPAT(I,M)*FACG
              ZPNDPAK(I) = ZPNDPAK(I) + ZPNDPAT(I,M)*FACG
              TBASPAK(I) = TBASPAK(I) + TBASPAT(I,M)*FACG
              TVPAK  (I) = TVPAK  (I) + TVPAT  (I,M)*FACG
              WVLPAK (I) = WVLPAK (I) + WVLPAT (I,M)*FACG
              WVFPAK (I) = WVFPAK (I) + WVFPAT (I,M)*FACG
              TTPAK  (I) = TTPAK  (I) + TTPAT  (I,M)*FACG
              MVPAK  (I) = MVPAK  (I) + MVPAT  (I,M)*FACG
              WSNOPAK(I) = WSNOPAK(I) + WSNOPAT(I,M)*FACG
C
              DO L=1,IGND
                TGPAK (I,L)=TGPAK (I,L)+TGPAT(I,M,L)*FACG
C
C               * Convert {THLQ,THIC}->{WGL,WGF} using temporary DZG.
C
                IF(SANDPAT(I,M,1).EQ.-4.) THEN
                  DZG=DELZ(L)
                ELSEIF(SANDPAT(I,M,L).EQ.-3) THEN
                  DZG=0.0
                ELSEIF(DPTHPAT(I,M).GE.ZBOT(L)) THEN
                  DZG=DELZ(L)
                ELSEIF(DPTHPAT(I,M).LT.(ZBOT(L)-DELZ(L)+RLIM)) THEN
                  DZG=0.0
                ELSE
                  DZG=MAX(0.05,(DPTHPAT(I,M)-(ZBOT(L)-DELZ(L))))
                ENDIF
                WGLPAK(I,L)=WGLPAK(I,L)+THLQPAT(I,M,L)*DZG*RHOW*FACG
                WGFPAK(I,L)=WGFPAK(I,L)+THICPAT(I,M,L)*DZG*RHOICE*FACG
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDIF

#include "saveinp5.h"
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_saveinp = timer(date_time)
      w1_linspec = w2_saveinp
      wc_saveinp = wc_saveinp + (w2_saveinp - w1_saveinp)
#endif

      IF(KOUNT.LE.KSTART .OR. KOUNT.EQ.1)                           THEN

C        * CALCULATE ALP/DALP/DELALP FOR ALL LATITUDES FOR BOTH PHYSICS
C        * AND DYNAMICS TRANSFORM GRIDS (FORWARD TRANSFORM).
C        * ALSO CALCULATE THE VERSIONS USED FOR THE TRANSFORM BACK TO
C        * SPECTRAL SPACE ("X" VALUES).
C        *** THESE NEED TO BE CALCULATED FOR ALL NODES IN THE USUAL  ***
C        *** TRIANGULAR ORDER FOR EACH NODE, DUE TO THE INCREMENTING ***
C        *** OF "A" AND "B" IN ALPST3X. THE PROPER STARTING ADDRESS  ***
C        *** INTO THESE ARRAYS IS PASSED IN THE LEGENDRE TRANSFORM   ***
C        *** LOOPS.                                                  ***

         CALL ALPST3X (ALPD,LSRTOTAL,LMTOTAL,SLDA,EPSI,NLATD,IRAM)
         CALL ALPDY3X (DALPD,ALPD,LSRTOTAL,LMTOTAL,EPSI,NLATD,IRAM)
         CALL ALPDL3X (DELALPD,ALPD,LSRTOTAL,LMTOTAL,NLATD,IRAM)
         CALL ALPWEI3X(ALPDX,DALPDX,DELALPDX,ALPD,DALPD,DELALPD,
     1                 WLDA,WOCSLDA,LSRTOTAL,LMTOTAL,NLATD,IRAM)

         CALL ALPST3X (ALP,LSRTOTAL,LMTOTAL,SLA,EPSI,NLAT,IRAM)
         CALL ALPDY3X (DALP,ALP,LSRTOTAL,LMTOTAL,EPSI,NLAT,IRAM)
         CALL ALPDL3X (DELALP,ALP,LSRTOTAL,LMTOTAL,NLAT,IRAM)
         CALL ALPWEI3X(ALPX,DALPX,DELALPX,ALP,DALP,DELALP,
     1                 WLA,WOCSLA,LSRTOTAL,LMTOTAL,NLAT,IRAM)

C        * CALCULATE INVARIANT MATRICES TO BE USED IN SPECTRAL LINEAR
C        * TERMS AND IN TIMESTEPPING.

         ALLOCATE(SC(LEN_MAXD))

         CALL MATCAL3(
     1                OSIILA,DEL2LA,OSII,DEL2,AM,BM,CMM,ILEV,
     2                LMTOTAL,LM,LA,
     3                AG,BG,AH,BH,LSR,MINDEX,PTOIT,
     4                SC(ID(6)),SC(ID(7)),
     5                SC(ID(8)),SC(ID(9)),SC(ID(10)),
     6                SC(ID(11)),SC(ID(12)),
     7                A,TREF,PSREF,RGAS,RGOCP,DT,ALFMOD
     8                )

         DEALLOCATE(SC)

      ENDIF

C     * ADD LINEAR TERMS TO T-1 VALUES.
C     * "SEMI-IMPLICIT" TRICK USED TO ADD L(X0) TERMS TO BOTH THIS
C     * ROUTINE AND TO DYNCALH.
C     * CALCULATE COMPLEX RHS'S FOR T,PS FROM RESULTING REAL WORK
C     * ARRAYS CALCULATED IN LINCAL.

      ALLOCATE(SC(LEN_MAXD))

      CALL LINCAL3    (
     1                 PM , CM , SC(ID(13)), ESM , SC(ID(14)), TRACM,
     2                 LA, LM, LSR, ILEV, LEVS, LMTOTAL,
     3                 PM , CM , TM , ESM , PSM , TRACM ,
     4                 P, C, T, ES, PS, TRAC, ITRSPEC, NTRSPEC,
     5                 SC(ID(15)), SC(ID(15)),
     6                 DEL2LA, AM, BM, CMM,
     7                 RGAS, TREF, 1./(2.*DT)
     8                )

      DO 227 MNK=1,ILEV*LA
        TM (MNK) =CMPLX(SC( ID(13)+(2*MNK-2) ) ,
     1                  SC( ID(13)+(2*MNK-1) ) )
  227 CONTINUE

      DO 228 MN=1,LA
        PSM (MN) =CMPLX(SC( ID(14)+(2*MN-2) ) ,
     1                  SC( ID(14)+(2*MN-1) ) )
  228 CONTINUE

      DEALLOCATE(SC)

C     * CALCULATE PSI,CHI FROM,VORT,DIV.

      CALL QDTFPC3 (P,C,P,C,RNS2LA,LA,ILEV,-1)
      CALL SCOF2  (PRESS,LA,1,0)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_linspec = timer(date_time)
      w1_postlin = w2_linspec
      wc_linspec = wc_linspec + (w2_linspec - w1_linspec)
#endif
C---------------------------------------------------------------------
C     * SECTION 3 - LATITUDE LOOP(S) (FROM SOUTH TO NORTH).
C
C     * LOOP 295 DOES NON-LINEAR DYNAMICS PART.
C     * LOOP 395 DOES PHYSICS PART.
C
C     * INITIALIZE CONVECTIVE COUNTERS, GLOBAL AMOUNT OF FIXER AND
C     * THE SO-CALLED ENERGETICS. THIS IS DONE IN 2 STEPS.
C
C     * INITIALIZATION OF THE PRIVATE (FOR EACH LATITUDE
C     * SET (TASK)) ACCUMULATORS.
C
      DO 237 J=1,NTASK_P
         BWGK(J)  = 0.
         QFSO(J)  = 0.
C
         DO 234 L=1,ILEV
            TFICQJ  (L,J)  =0.
            TOTENERJ(L,1,J)=0.
            TOTENERJ(L,2,J)=0.
            TOTENERJ(L,3,J)=0.
            TOTENERJ(L,4,J)=0.
            TOTENERJ(L,5,J)=0.
            TOTENERJ(L,6,J)=0.
            TOTENERJ(L,7,J)=0.
            QMOMJ(L,J)     =0.
            SCALJ(L,J)     =0.
  234    CONTINUE
C
         DO 236 N=1,NTRAC
            DO 235 L=1,ILEV
               TFICXJ (L,N,J)=0.
               TPHSXJ (L,N,J)=0.
               TRACOLJ(L,N,J)=0.
               TMOMJ  (L,N,J)=0.
               TSCALJ (L,N,J)=0.
  235       CONTINUE
            XSFX(N,J)=0.
            XTVI(N,J)=0.
  236    CONTINUE
C
  237 CONTINUE
C
C     * INITIALIZATION OF THE TOTAL ACCUMULATORS IN WHICH
C     * EACH LATITUDE SET (TASK) WILL PARTICIPATE THROUGH
C     * THEIR PRIVATE CONTRIBUTION.
C
      BWGKT=0.
      QFSOT=0.
      TFICQ=0.
C
      DO 238 L=1,ILEV
         TOTENER(L,1) =0.
         TOTENER(L,2) =0.
         TOTENER(L,3) =0.
         TOTENER(L,4) =0.
         TOTENER(L,5) =0.
         TOTENER(L,6) =0.
         TOTENER(L,7) =0.
         TFICQL(L)    =0.
         QMOM(L)      =0.
         SCAL(L)      =0.
  238 CONTINUE
C
      DO 240 N=1,NTRAC
         TFICX(N)=0.
         XSFXT(N)=0.
         XTVIT(N)=0.
         DO 239 L=1,ILEV
            TRACOL(L,N) = 0.
            TMOM  (L,N) = 0.
            TSCAL (L,N) = 0.
            TFICXL(L,N) = 0.
            TPHSXL(L,N)= 0.
  239    CONTINUE
  240 CONTINUE
C
C     * SWAP PROGNOSTIC SPECTRAL DATA TO FORMAT MORE SUITABLE FOR
C     * TRANSFORMS. THE RESULT IS STORED IN WORK ARRAYS "SPEC1"/"SPEC2".
C
      IF ((LMAM .AND. KOUNT*DELT .LT. pp_mam_damp_gw_time) .OR. 
     1    (.NOT. LMAM)) THEN
        CALL SWAPF(SPEC1,SPEC2,
     1             PS,P,C,T,ES,TRAC,FVORT,
     2             LA,ILEV,LEVS,NTRSPEC,WRKT,UNITF)
      ELSE
        CALL SWAPF(SPEC1,SPEC2,
     1             PS,P,C,T,ES,TRAC,FVORT,
     2             LA,ILEV,LEVS,NTRSPEC,WRKT,HOSKF)
      ENDIF  
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postlin = timer(date_time)
      w1_legfd   = w2_postlin
      wc_postlin = wc_postlin + (w2_postlin - w1_postlin)
#endif
C======================================================================
C     * LEGENDRE TRANSFORM FROM SPECTRAL SPACE, DISTRIBUTED IN PARALLEL
C     * OVER M-SPACE.
C     * NOTE THAT "STATIC" SCHEDULING IS USED TO ENSURE WORK IS DIVIDED
C     * EQUALLY AMONG THE OPENMP PROCESSORS.
C
!$OMP PARALLEL DO SCHEDULE(STATIC),PRIVATE(MM,M,NA,NL,NR,NTOT)
      DO MM= 1, LM
        M   = MINDEX(MM)
        NA  = LSRTOTAL(2,M)
        NL  = LSR(1,MM)
        NR  = LSR(1,MM+1)-1
        NTOT= NR-NL+1
#ifdef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE LOCAL TO EACH NODE AND IN
C       * 1,LM,2,LM-1,... ORDER, FOR SPEC_XFER ROUTINE.
C
        CALL LEGF2(FOUR1DM(1,1,1,MM),SPEC1(1,NL),SPEC2(1,NL),
     1             ILEV,LEVS,
     2             ALPD(1,NA),DALPD(1,NA),DELALPD(1,NA),
     3             NLATD,ITRSPEC,NTRSPEC,
     4             M,NTOT)
#endif
#ifndef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE OVER WHOLE TRIANGLE IN
C       * USUAL 1,2,,,,LM ORDER.
C
        CALL LEGF2(FOUR1D(1,1,1,M),SPEC1(1,NL),SPEC2(1,NL),
     1             ILEV,LEVS,
     2             ALPD(1,NA),DALPD(1,NA),DELALPD(1,NA),
     3             NLATD,ITRSPEC,NTRSPEC,
     4             M,NTOT)
#endif

      ENDDO
!$OMP END PARALLEL DO
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legfd   = timer(date_time)
      w1_specfxd = w2_legfd
      wc_legfd   = wc_legfd   + (w2_legfd - w1_legfd  )
#endif
C
#ifdef with_MPI_
C
C     * convert from all latitudes, some m => some latitudes, all m.
C
      NL2 = 2*NLEVI
      call spec_fwd_xfer2(NL2,ILATD,NLATD,LM,LMTOTAL,FOUR1DM,FOUR1DJ,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specfxd = timer(date_time)
      w1_cored   = w2_specfxd
      wc_specfxd = wc_specfxd + (w2_specfxd - w1_specfxd)
#endif
C
C     * AT THIS POINT, THE FOURIER ARRAYS CONTAIN ALL THE M-SPACE
C     * INFORMATION FOR THE SUBSET OF LATITUDES (ILATD) ON EACH NODE.
C     * WE CAN THEN PROCEED WITH THE GRID CALCULATIONS IN THE ENSUING
C     * "CORE" DYNAMICS LOOP.
C
C     * ABORT IF RUNNING WITH SUBLATITUDES.
C
      IF(LOND.LT.LONSLD)   CALL XIT('GCM',-25)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1),PRIVATE(J,IOFF,JOFF)
      DO J = 1, NTASK_D
        IOFF=(J-1)*LOND
        JOFF=(J-1)*NLATJD

        CALL CORE15DI (J,   JOFF,
#ifdef with_MPI_
     1  FOUR1DJ,   NLEVI,

#endif
#ifndef with_MPI_
     1  FOUR1D,    NLEVI,
#endif
     2 ITRSPEC,  NTRSPEC,
     3  ALFMOD,     SREF,    SPOW,    SMIN,    QMIN,
#ifdef with_MPI_
     4 FOURD1J,  FOURD2J, FOURD3J,  NLEVO1,  NLEVO2,  NLEVO3      )
#endif
#ifndef with_MPI_
     4 FOURD1,   FOURD2,  FOURD3,   NLEVO1,  NLEVO2,  NLEVO3      )
#endif

      ENDDO
!$OMP END PARALLEL DO
C
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_cored   = timer(date_time)
      w1_specbxd = w2_cored
      wc_cored   = wc_cored   + (w2_cored - w1_cored)
#endif
#ifdef with_MPI_
C
C     * convert from some latitudes, all m => all latitudes, some m.
C
      NL2 = 2*NLEVO1
      call spec_bwd_xfer2(NL2,ILATD,NLATD,LM,LMTOTAL,FOURD1J,FOURD1M,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
      NL2 = 2*NLEVO2
      call spec_bwd_xfer2(NL2,ILATD,NLATD,LM,LMTOTAL,FOURD2J,FOURD2M,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
      NL2 = 2*NLEVO3
      call spec_bwd_xfer2(NL2,ILATD,NLATD,LM,LMTOTAL,FOURD3J,FOURD3M,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specbxd = timer(date_time)
      w1_legbd   = w2_specbxd
      wc_specbxd = wc_specbxd + (w2_specbxd - w1_specbxd)
#endif
C
C     * AT THIS POINT, THE FOURIER ARRAYS CONTAIN ALL THE LATITUDE
C     * INFORMATION FOR THE SUBSET OF M-SPACE (LM) ON EACH NODE.
C     * WE CAN THEN PROCEED WITH THE LEGENDRE TRANSFORMATION BACK TO
C     * SPECTRAL SPACE.
C
C     * GET THE MEMORY DYNAMICALLY FOR THE LOCAL ARRAY SPTP.
C     * THE RELEASE OF THE MEMORY WILL BE DONE AFTER THE SWAPPING.
C
      NLEV=3*ILEV+LEVS+NTRSPEC*ILEV+2
      ALLOCATE(SPTP(NLEV,LA))
C
C     * LEGENDRE TRANSFORM TO SPECTRAL SPACE, DISTRIBUTED IN PARALLEL
C     * OVER M-SPACE.
C     * NOTE THAT "STATIC" SCHEDULING IS USED TO ENSURE WORK IS DIVIDED
C     * EQUALLY AMONG THE OPENMP PROCESSORS.
C
!$OMP PARALLEL DO SCHEDULE(STATIC),PRIVATE(MM,M,NA,NL,NR,NTOT)
      DO MM= 1, LM
        M   = MINDEX(MM)
        NA  = LSRTOTAL(2,M)
        NL  = LSR(1,MM)
        NR  = LSR(1,MM+1)-1
        NTOT= NR-NL+1
#ifdef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE LOCAL TO EACH NODE AND IN
C       * 1,LM,2,LM-1,... ORDER, FOR SPEC_XFER ROUTINE.
C
        CALL LEGBD2(SPTP(1,NL),
     1            FOURD1M(1,1,1,MM),FOURD2M(1,1,1,MM),FOURD3M(1,1,1,MM),
     2            ALPDX(1,NA),DALPDX(1,NA),DELALPDX(1,NA),
     3            WLDA,WOCSLDA,ILEV,LEVS,NLATD,
     4            ITRSPEC,NTRSPEC,
     5            M,NTOT)
#endif
#ifndef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE OVER WHOLE TRIANGLE IN
C       * USUAL 1,2,,,,LM ORDER.
C
        CALL LEGBD2(SPTP(1,NL),
     1             FOURD1(1,1,1,M),FOURD2(1,1,1,M),FOURD3(1,1,1,M),
     2             ALPDX(1,NA),DALPDX(1,NA),DELALPDX(1,NA),
     3             WLDA,WOCSLDA,ILEV,LEVS,NLATD,
     4             ITRSPEC,NTRSPEC,
     5             M,NTOT)
#endif

      ENDDO
!$OMP END PARALLEL DO
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legbd   = timer(date_time)
      w1_postdyn = w2_legbd
      wc_legbd   = wc_legbd + (w2_legbd - w1_legbd)
#endif
C
      IF ((LMAM .AND. KOUNT*DELT .LT. pp_mam_damp_gw_time) .OR. 
     1    (.NOT. LMAM)) THEN
        CALL SWAPTF(TT,SPTP,WRKT,LA,NLEV,UNITF)
      ELSE
        CALL SWAPTF(TT,SPTP,WRKT,LA,NLEV,HOSKF)
      ENDIF
      
      DEALLOCATE(SPTP)
C=====================================================================
C     * PERFORM AN IMPLICIT TIMESTEP MINUS THE PHYSICS
C     * TENDENCIES. THESE WILL BE ADDED EXPLICITLY LATER JUST
C     * BEFORE THE HORIZONTAL DIFFUSION.

      ALLOCATE(SC(LEN_MAXD))

      CALL NOUVAL3(
     1             P, C, T, ES, PS, TRAC, ITRSPEC, NTRSPEC,
     2             LR, LA, LM, LSR, ILEV, LEVSPEC, LMTOTAL,
     3             PT, CT, TT, EST, PST, TRACT,
     4             SC(ID(15)), SC(ID(15)),
     5             OSIILA, DEL2LA,
     6             AM, BM, CMM,
     7             PHIS,TREF,RGAS,DT
     8                                                           )

      DEALLOCATE(SC)

C     * INITIALIZED TENDENCIES BASED ON ABOVE NEW VALUES SO THAT
C     * THESE ADDED TO PHYSICS TENDENCIES AND MULTIPLIED BY
C     * 2.*DELT WILL GIVE NEW PREDICTED VALUES.

      TWODTI=1./(2.*DT)
      DO 296 MNK=1,ILEV*LA
          TT(MNK)=T(MNK)*TWODTI
          PT(MNK)=P(MNK)*TWODTI
          CT(MNK)=C(MNK)*TWODTI
  296 CONTINUE

      DO 297 MNK=1,LEVS*LA
          EST(MNK)=ES(MNK)*TWODTI
  297 CONTINUE

      DO 298 N=1,NTRSPEC
      DO 298 MNK=1,ILEV*LA
          TRACT(MNK,N)=TRAC(MNK,N)*TWODTI
  298 CONTINUE

#if defined (dynrhs)
c
c     * calculate dynamics tendencies.
c
      DO MNK=1,ILEV*LA
        PTD(MNK) = (P(MNK)-PX(MNK))*TWODTI
        CTD(MNK) = (C(MNK)-CX(MNK))*TWODTI
        TTD(MNK) = (T(MNK)-TX(MNK))*TWODTI
      ENDDO
C
      DO MNK=1,LEVS*LA
        ESTD(MNK) = (ES(MNK)-ESX(MNK))*TWODTI
      ENDDO
C
#endif
#if defined relax
      if(kount.eq.kount_re) then
         if(mynode.eq.0) then
         write(6,*) "@@@ kount,kount_rs,kount_re,irx1,irx2 ",
     1               kount,kount_rs,kount_re,irx1,irx2
         call flush(6)
         endif
c     permute indices
         irx3=irx1
         irx1=irx2
         irx2=irx3
         kount_rs=kount_rs+kchunk
         kount_re=kount_re+kchunk
	 if(mynode.eq.0)print *,'kount_re=',kount_re
         call tstamp(kount_re,delt,iyr0,imn0,idy0,ihr0,iymdh0)
	 if(mynode.eq.0)print *,'iymdh0_spc=',iymdh0

         if(relax_spc.eq.1)then
c     get the reanalysis data at this time.
          CALL GETSPN(IORELAX_SPC,ANL_PS(1,irx2),GLL,LATOTAL,LMTOTAL,
     1                LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0,
     2                NC4TO8("LNSP"),-1,OK)
          IF (.NOT.OK)  CALL XIT('GETANAL',-10)
          DO L=1,ILEV
           CALL GETSPN(IORELAX_SPC,ANL_T(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0,
     2            NC4TO8("TEMP"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETANAL',-11)
          enddo
          DO L=1,ILEV
           CALL GETSPN(IORELAX_SPC,ANL_P(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0,
     2            NC4TO8("VORT"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETANAL',-12)
           CALL GETSPN(IORELAX_SPC,ANL_C(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0,
     2            NC4TO8(" DIV"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETANAL',-13)
          enddo
          DO L=1,ILEV
          CALL GETSPN(IORELAX_SPC,ANL_ES(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0,
     2            NC4TO8("  ES"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETANAL',-14)
          enddo
        endif ! relax_spc

        if(relax_spc_bc.eq.1)then
c     get tendency climatologies at this time
          iymdh0_clm=mod(iymdh0,1000000)+1971000000
          if(mynode.eq.0)print *,'iymdh0_clm=',iymdh0_clm
          CALL GETSPN(IORELAX_TSPC,ANC_PS(1,irx2),GLL,LATOTAL,LMTOTAL,
     1                LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_clm,
     2                NC4TO8("LNSP"),-1,OK)
          IF (.NOT.OK)  CALL XIT('GETCLIM',-10)
          DO L=1,ILEV
           CALL GETSPN(IORELAX_TSPC,ANC_T(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_clm,
     2            NC4TO8("TEMP"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETCLIM',-11)
          enddo
          DO L=1,ILEV
           CALL GETSPN(IORELAX_TSPC,ANC_P(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_clm,
     2            NC4TO8("VORT"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETCLIM',-12)
           CALL GETSPN(IORELAX_TSPC,ANC_C(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_clm,
     2            NC4TO8(" DIV"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETCLIM',-13)
          enddo
          DO L=1,ILEV
          CALL GETSPN(IORELAX_TSPC,ANC_ES(1,L,irx2),GLL,LATOTAL,LMTOTAL,
     1            LA,LM,LSRTOTAL,NC4TO8("SPEC"),iymdh0_clm,
     2            NC4TO8("  ES"),-1,OK)
             IF (.NOT.OK)  CALL XIT('GETCLIM',-14)
          enddo
        endif ! relax_spc_bc
      endif
c
      rlx1=float(kount_re-kount)/rkchunk
      rlx2=float(kount-kount_rs)/rkchunk
      if(mynode.eq.0)print *,'rlx1,2=',rlx1,rlx2

      if(relax_spc.eq.1)then
       do l=1,la
          TND_PS(l)=rlx1*ANL_PS(l,irx1)+rlx2*ANL_PS(l,irx2)
       enddo
       do i=1,ilev
          do l=1,la
             li=(i-1)*la+l
             TND_T(li) =rlx1*ANL_T(l,i,irx1)+rlx2*ANL_T(l,i,irx2)
             TND_P(li) =rlx1*ANL_P(l,i,irx1)+rlx2*ANL_P(l,i,irx2)
             TND_C(li) =rlx1*ANL_C(l,i,irx1)+rlx2*ANL_C(l,i,irx2)
          enddo
       enddo
       do i=1,levs
          do l=1,la
             li=(i-1)*la+l
             TND_ES(li)=rlx1*ANL_ES(l,i,irx1)+rlx2*ANL_ES(l,i,irx2)
          enddo
       enddo
      endif ! relax_spc

      if(relax_spc_bc.eq.1)then
       do l=1,la
          TNC_PS(l)=rlx1*ANC_PS(l,irx1)+rlx2*ANC_PS(l,irx2)
       enddo
       do i=1,ilev
          do l=1,la
             li=(i-1)*la+l
             TNC_T(li) =rlx1*ANC_T(l,i,irx1)+rlx2*ANC_T(l,i,irx2)
             TNC_P(li) =rlx1*ANC_P(l,i,irx1)+rlx2*ANC_P(l,i,irx2)
             TNC_C(li) =rlx1*ANC_C(l,i,irx1)+rlx2*ANC_C(l,i,irx2)
          enddo
       enddo
       do i=1,levs
          do l=1,la
             li=(i-1)*la+l
             TNC_ES(li)=rlx1*ANC_ES(l,i,irx1)+rlx2*ANC_ES(l,i,irx2)
          enddo
       enddo
      endif ! relax_spc_bc

c     work out nudging increments
       do i=1,ilev
          do l=1,la
             if(itrunc_tnd.eq.1) then
                fct_t_p=real(truncf_p(l))
                fct_t_c=real(truncf_c(l))
                fct_t_t=real(truncf_t(l))
             else
                fct_t_p=1.
                fct_t_c=1.
                fct_t_t=1.
             endif
             if(itrunc_anl.eq.1) then
                fct_a_p=real(truncf_p(l))
                fct_a_c=real(truncf_c(l))
                fct_a_t=real(truncf_t(l))
             else
                fct_a_p=1.
                fct_a_c=1.
                fct_a_t=1.
             endif
             li=(i-1)*la+l

             if(relax_spc.eq.1)then
c apply vertical profile here
             TND_T(li)=taui_t*fct_t_t*fhprof_t(i)*
     +            (fct_a_t*TND_T(li)-T(li))
             TND_P(li)=taui_p*fct_t_p*fgprof_p(i)*
     +            (fct_a_p*TND_P(li)-P(li))
             TND_C(li)=taui_c*fct_t_c*fgprof_c(i)*
     +            (fct_a_c*TND_C(li)-C(li))
           else
c set tenndencies to zero if no relaxation
             TND_T(li) =0.
             TND_P(li) =0.
             TND_C(li) =0.
           endif ! relax_spc

           if(relax_spc_bc.eq.1)then
c add climatological tendencies T/P/C
             TND_T(li)=TND_T(li)+fct_t_t*(TNC_T(li))
             TND_P(li)=TND_P(li)+fct_t_p*(TNC_P(li))
             TND_C(li)=TND_C(li)+fct_t_c*(TNC_C(li))
           endif ! relax_spc_bc
          enddo
       enddo
       do i=1,levs
          do l=1,la
             if(itrunc_tnd.eq.1) then
                fct_t_es=real(truncf_es(l))
             else
                fct_t_es=1.
             endif
             if(itrunc_anl.eq.1) then
                fct_a_es=real(truncf_es(l))
             else
                fct_a_es=1.
             endif
             li=(i-1)*la+l

             if(relax_spc.eq.1)then
c     apply vertical profile here
               TND_ES(li)=taui_es*fct_t_es*fhprof_e(i)*
     +            (fct_a_es*TND_ES(li)-ES(li))
             else
c     set tendencies to zero if no relaxation
               TND_ES(li)=0.
             endif ! relax_spc

             if(relax_spc_bc.eq.1)then
c     add climatological tendencies ES
               TND_ES(li)=TND_ES(li)+fct_t_es*(TNC_ES(li))
             endif ! relax_spc_bc
          enddo
       enddo
c
       do l=1,la
          if(itrunc_tnd.eq.1) then
             fct_t_ps=real(truncf_ps(l))
          else
             fct_t_ps=1.
          endif
          if(itrunc_anl.eq.1) then
             fct_a_ps=real(truncf_ps(l))
          else
             fct_a_ps=1.
          endif

          if(relax_spc.eq.1)then
            TND_PS(l)=taui_ps*fct_t_ps*
     +         (fct_a_ps*TND_PS(l)-PS(l))
          else
            TND_PS(l)=0.
          endif ! relax_spc

          if(relax_spc_bc.eq.1)then
c     add climatological tendencies PS
            TND_PS(l)=TND_PS(l)+fct_t_ps*(TNC_PS(l))
          endif ! relax_spc_bc
       enddo
c
      if(LSSP) then
c     save the nudging increments every time they are calculated
         call PUTSPTND(NUPR,TND_PS,TND_P,TND_C,TND_T,TND_ES,
     1        ANL_PS,ANL_P,ANL_C,ANL_T,ANL_ES,
     1        KOUNT,LA,LRLMT,ILEV,LEVSPEC,LS,LH,
     2        LSRTOTAL,LATOTAL,LMTOTAL,GLL)
      endif
c
c     adjust surface pressure here (no zero component) since not updated
c     after this point.
c
      IF(MYNODE.EQ.0) then
         do mnk=2,LA
            ps(mnk)=ps(mnk)+relax_ps*TND_PS(MNK)
         enddo
      else
         do mnk=1,LA
            ps(mnk)=ps(mnk)+relax_ps*TND_PS(MNK)
         enddo
      endif
c
c     add nudging tendencies to TT,PT,CT,EST so that they come in
c     later with physics tendencies in swapt
c
      do i=1,ilev
         do l=1,la
            mnk=(i-1)*la+l
            TT(MNK)=TT(MNK)+relax_t*TND_T(MNK)
            PT(MNK)=PT(MNK)+relax_p*TND_P(MNK)
            CT(MNK)=CT(MNK)+relax_c*TND_C(MNK)
         ENDDO
      ENDDO
c
      do i=1,levs
         do l=1,la
            mnk=(i-1)*la+l
            EST(MNK)=EST(MNK)+relax_es*TND_ES(MNK)
         ENDDO
      enddo

c     read next time step (ocean)
      if(kount.eq.kount_re_ocn) then
        if(mynode.eq.0)print *,
     1       "kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn ",
     2        kount,kount_rs_ocn,kount_re_ocn,irx1_ocn,irx2_ocn
c     permute indices
        irx3_ocn=irx1_ocn
        irx1_ocn=irx2_ocn
        irx2_ocn=irx3_ocn
        kount_rs_ocn=kount_rs_ocn+kchunk_ocn
        kount_re_ocn=kount_re_ocn+kchunk_ocn
        call tstamp(kount_re_ocn,delt,
     1       iyr0,imn0,idy0,ihr0,iymdh0_ocn)

        if(relax_ocn.eq.1)then
c     get the reference data at this time.
          if(mynode.eq.0)print *,'read SST',iymdh0_ocn
          CALL GETGGBX(REF_SST(1,irx2_ocn),NC4TO8(" SST"),
     1         -IORELAX_SST,LONSL+1,NLAT,iymdh0_ocn,-1,GLL)
c     Use 1958-1962 climatology for years before 1958 (labeled as year 1957)
          if(iyr0.lt.1958)then
            iymdh0_ocn_sicn=1957*1000000+imn0*10000+idy0*100+ihr0
          else
            iymdh0_ocn_sicn=iymdh0_ocn
          endif
          if(mynode.eq.0)print *,'read SICN',iymdh0_ocn_sicn
          CALL GETGGBX(REF_SICN(1,irx2_ocn),NC4TO8("SICN"),
     1         -IORELAX_SICN,LONSL+1,NLAT,iymdh0_ocn_sicn,-1,GLL)
c     Re-use year 1948 for earlier years
          if(iyr0.lt.1948)then
            iymdh0_ocn_sic=mod(iymdh0_ocn,1000000)/100+19480000
          else
            iymdh0_ocn_sic=iymdh0_ocn/100
          endif
          if(mynode.eq.0)print *,'read SIC',iymdh0_ocn_sic
          CALL GETGGBX(REF_SIC(1,irx2_ocn),NC4TO8(" SIC"),
     1         -IORELAX_SIC,LONSL+1,NLAT,iymdh0_ocn_sic,-1,GLL)
        endif ! relax_ocn
      endif
      rlx1_ocn=float(kount_re_ocn-kount)/rkchunk_ocn
      rlx2_ocn=float(kount-kount_rs_ocn)/rkchunk_ocn
      if(mynode.eq.0)print *,'rlx1,2_ocn=',rlx1_ocn,rlx2_ocn

      fct_sst =taui_sst*rlx_sst
      fct_sic =taui_sic*rlx_sic
      fct_edge=taui_edge*rlx_sic

      rho_ref=1025.             !  Reference density of salt water (kg/m^3)
      cp=3990.                  !  Heat capacity of water at constant pressure (J/Kg/K)
      depth=10.                 !  Depth of the upper ocean layer (m)
      hv=2.501E6                !  Latent heat of vaporization (J kg-1)
      hs=2.834E6                !  Latent heat of sublimation (J kg-1)
      hf_fct= hs-hv             !  Latent heat of fusion (=HS-HV) (J kg-1)

      cp_ua=depth*cp*rho_ref    !  Heat capacity per unit area of upper ocean layer

      T_frz=271.2

C     determine the temperature change of upper ocean layer required to create sea ice
c     dT_frz=45*hf_fct/cp_ua ! ~0.362 degree for 45 kg/m2
c     dT_frz=1.0 ! set overshoot directly

      if(relax_ocn.eq.1)then
c     interpolate to get obs_sst, obs_sicn, obs_sic
      do i=1,ip0j
c       obs_sst
        if(abs(ref_sst(i,irx1_ocn)-1e38).gt.1e32.and.
     1     abs(ref_sst(i,irx2_ocn)-1e38).gt.1e32)then
          obs_sst(i)=rlx1_ocn*ref_sst(i,irx1_ocn)+
     1               rlx2_ocn*ref_sst(i,irx2_ocn) ! obs sst
c         do not allow sst values below the model freezing point
c         (in case observations use a different T_frz value)
          obs_sst(i)=max(T_frz,obs_sst(i))
        else
          obs_sst(i)=gtpat(i,iowat) ! set obs=mod if undefined (tendencies will be zero)
        endif

c       obs_sicn
        if(abs(ref_sicn(i,irx1_ocn)-1e38).gt.1e32.and.
     1     abs(ref_sicn(i,irx2_ocn)-1e38).gt.1e32)then
          obs_sicn(i)=rlx1_ocn*ref_sicn(i,irx1_ocn)+
     1                rlx2_ocn*ref_sicn(i,irx2_ocn) ! obs sicn
        else
          obs_sicn(i)=sicnpak(i) ! set obs=mod if undefined (tendencies will be zero)
        endif

c       obs_sic
        if(abs(ref_sic(i,irx1_ocn)-1e38).gt.1e32.and.
     1     abs(ref_sic(i,irx2_ocn)-1e38).gt.1e32)then
          obs_sic(i)=rlx1_ocn*ref_sic(i,irx1_ocn)+
     1               rlx2_ocn*ref_sic(i,irx2_ocn) ! obs sic

c         consistency checks for observed SST and SIC/SICN

          if(obs_sicn(i).ge.0.15)then
c           obs_sicn>15% - grid cell is considered ice-covered
c           obs_sst(i)=T_frz    ! set SST to freezing point

c           minimum SIC
            SIC_015=45.         ! minimum sea ice mass when SICN=0.15
            SIC_100=90.         ! minimum sea ice mass when SICN=1.00 (interpolate linearly in 15%-100%)
            SIC_MIN=SIC_015+(SIC_100-SIC_015)/0.85*(obs_sicn(i)-0.15)

c           make SIC consistent with SICN (since SICN is better observed than SIC)
            obs_sic(i)=max(SIC_MIN,obs_sic(i))
          else
c           obs_sicn<15% - grid cell is considered open-water. set obs_sic=0.
c           obs_sic(i)=0.
c           obs_sicn<15% - grid cell is considered open-water. reduce smoothly obs_sic from 45. at 15% to 0.
            SIC_015=45.         ! minimum sea ice mass when SICN=0.15
            obs_sic(i)=SIC_015/0.15*obs_sicn(i)
c            obs_sic(i)=max(SIC_015,obs_sic(i))/0.15*obs_sicn(i)
          endif
        else
          obs_sic(i)=sicpak(i) ! set obs=mod if undefined (tendencies will be zero)
        endif
      enddo

c     compute heat tendencies

      do i=1,ip0j
        fmw=FAREPAT(i,iowat)    ! model water fraction
        fmi=FAREPAT(i,iosic)    ! model ice fraction
        fmo=fmw+fmi             ! model ocean fraction
        fow=fmo*(1.-obs_sicn(i)) ! observed water fraction
        foi=fmo*obs_sicn(i)     ! observed ice fraction
        fww=min(fmw,fow)        ! water/water fraction
        fii=min(fmi,foi)        ! ice/ice fraction
        fwi=fmo-fww-fii         ! water/ice fraction

        if (fmo.gt.0.5)then
c       compute heat tendencies in grid cells well in the ocean

C       TBE? = heat fluxes due to SST difference
          if(fww.gt.1.e-3)then
c         model is open water, obs is open water
            tnd_tbeg(i)=tnd_tbeg(i)
     1           -fct_sst*cp_ua*(gtpat(i,iowat)-obs_sst(i))*fww/fmw
          endif
          if(fmw-fow.gt.1.e-3)then
c         model is open water, obs is ice covered
            tnd_tbei(i)=tnd_tbei(i)
     1           -fct_sst*cp_ua*(gtpat(i,iowat)-T_frz)*fwi/fmw
          endif
          if(fow-fmw.gt.1.e-3)then
c         model is ice covered, obs is open water
C          tnd_tbes(i)=tnd_tbes(i)
C     1         -fct_sst*cp_ua*(T_frz-obs_sst(i))*fwi/fmi
            tnd_tbes(i)=tnd_tbes(i)
     1           -fct_sst*cp_ua*(T_frz-obs_sst(i))*fwi/fmw
          endif

C       SBE? = heat fluxes due to sea ice difference
          if(fii.gt.1.e-3)then
c         model is ice covered, obs is ice covered (use fct_sic - weaker nudging)
C          tnd_sbeg(i)=tnd_sbeg(i)
C     1         +fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmi
            tnd_sbeg(i)=tnd_sbeg(i)
     1           +fct_sic*hf_fct*(sicpak(i)-obs_sic(i))*fii/fmw
          endif
          if(fmi-foi.gt.1.e-3)then
c         model is ice covered, obs is open water (use fct_edge - stronger nudging)
C          tnd_sbes(i)=tnd_sbes(i)
C     1         +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmi
            tnd_sbes(i)=tnd_sbes(i)
     1           +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
          endif
          if(foi-fmi.gt.1.e-3)then
c         model is open water, obs is ice covered (use fct_edge - stronger nudging)
            tnd_sbei(i)=tnd_sbei(i)
     1           +fct_edge*hf_fct*(sicpak(i)-obs_sic(i))*fwi/fmw
          endif
        endif
      enddo
      endif ! relax_ocn

      if(relax_ocn_bc.eq.1)then
c     read next time step (ocean clim)
      if(kount.eq.kount_re_ocn_clm) then
         if(mynode.eq.0)print *,
     1"kount,kount_rs_ocn_c,kount_re_ocn_c,irx1_ocn_c,irx2_ocn_c ",
     2kount,kount_rs_ocn_clm,kount_re_ocn_clm,irx1_ocn_clm,irx2_ocn_clm
c     permute indices
         irx3_ocn_clm=irx1_ocn_clm
         irx1_ocn_clm=irx2_ocn_clm
         irx2_ocn_clm=irx3_ocn_clm
         kount_rs_ocn_clm=kount_rs_ocn_clm+kchunk_ocn_clm
         kount_re_ocn_clm=kount_re_ocn_clm+kchunk_ocn_clm
         call tstamp(kount_rs_ocn_clm,delt,
     1               iyr0,imn0,idy0,ihr0,iymdh0_ocn_clm)
         iymdh0_ocn_clm=mod(iymdh0_ocn_clm,1000000)+1971000000
         if(mynode.eq.0)print *,'iymdh0_ocn_clm=',iymdh0_ocn_clm

c     read climatological tendencies
         if(mynode.eq.0)print *,'read TBEG',iymdh0_ocn_clm
         CALL GETGGBX(TNC_TBEG,NC4TO8("TBEG"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
         CALL GETGGBX(TNC_TBEI,NC4TO8("TBEI"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
         CALL GETGGBX(TNC_TBES,NC4TO8("TBES"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
         CALL GETGGBX(TNC_SBEG,NC4TO8("SBEG"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
         CALL GETGGBX(TNC_SBEI,NC4TO8("SBEI"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
         CALL GETGGBX(TNC_SBES,NC4TO8("SBES"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_ocn_clm,-1,GLL)
      endif
      endif ! relax_ocn_bc

c     read next time step (land)
      if(kount.eq.kount_re_lnd) then
         if(mynode.eq.0)print *,
     1       "kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd ",
     2        kount,kount_rs_lnd,kount_re_lnd,irx1_lnd,irx2_lnd
c     permute indices
         irx3_lnd=irx1_lnd
         irx1_lnd=irx2_lnd
         irx2_lnd=irx3_lnd
         kount_rs_lnd=kount_rs_lnd+kchunk_lnd
         kount_re_lnd=kount_re_lnd+kchunk_lnd
         call tstamp(kount_re_lnd,delt,
     1               iyr0,imn0,idy0,ihr0,iymdh0_lnd)
         iymdh0_lnd=iyr0*10000+imn0*100+idy0
         if(mynode.eq.0)print *,'iymdh0_lnd=',iymdh0_lnd

         if(relax_tg1.eq.1)then
           if(iyr0.ge.1958)then
c          SOIT data are available only from 1958...
             if(mynode.eq.0)print *,'read SOIT',iymdh0_lnd
             CALL GETGGBX(REF_TG1(1,irx2_lnd),NC4TO8("SOIT"),
     1            -IORELAX_TG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
           else
             if(mynode.eq.0)print *,'set SOIT=1e38'
             do i=1,ip0j
               REF_TG1(i,irx2_lnd)=1e38
             enddo
           endif
         endif ! relax_tg1

         if(relax_wg1.eq.1)then
           if(iyr0.ge.1958)then
c          SOIM data are available only from 1958...
             if(mynode.eq.0)print *,'read SOIM',iymdh0_lnd
             CALL GETGGBX(REF_WG1(1,irx2_lnd),NC4TO8("SOIM"),
     1            -IORELAX_WG1,LONSL+1,NLAT,iymdh0_lnd,0,GLL)
           else
             if(mynode.eq.0)print *,'set SOIM=1e38'
             do i=1,ip0j
               REF_WG1(i,irx2_lnd)=1e38
             enddo
           endif
         endif ! relax_wg1
      endif
      rlx1_lnd=float(kount_re_lnd-kount)/rkchunk_lnd
      rlx2_lnd=float(kount-kount_rs_lnd)/rkchunk_lnd
      if(mynode.eq.0)print *,'rlx1,2_lnd=',rlx1_lnd,rlx2_lnd

c     read next time step (land clim)
      if(kount.eq.kount_re_lnd_clm) then
         if(mynode.eq.0)print *,
     1"kount,kount_rs_lnd_c,kount_re_lnd_c,irx1_lnd_c,irx2_lnd_c ",
     2 kount,kount_rs_lnd_clm,kount_re_lnd_clm,irx1_lnd_clm,irx2_lnd_clm
c     permute indices
         irx3_lnd_clm=irx1_lnd_clm
         irx1_lnd_clm=irx2_lnd_clm
         irx2_lnd_clm=irx3_lnd_clm
         kount_rs_lnd_clm=kount_rs_lnd_clm+kchunk_lnd_clm
         kount_re_lnd_clm=kount_re_lnd_clm+kchunk_lnd_clm
         call tstamp(kount_re_lnd_clm,delt,
     1               iyr0,imn0,idy0,ihr0,iymdh0_lnd_clm)
         iymdh0_lnd_clm=mod(iymdh0_lnd_clm,1000000)+1971000000
         if(mynode.eq.0)print *,'iymdh0_lnd_clm3=',iymdh0_lnd_clm

         if(relax_tg1_bc.eq.1)then
         if(mynode.eq.0)print *,'iymdh0_lnd_clm3 TTG1=',iymdh0_lnd_clm
         CALL GETGGBX(REC_TG1(1,irx2_lnd_clm),NC4TO8("TTG1"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
         endif ! relax_tg1_bc

         if(relax_wg1_bc.eq.1)then
         if(mynode.eq.0)print *,'iymdh0_lnd_clm3 TWG1=',iymdh0_lnd_clm
         CALL GETGGBX(REC_WG1(1,irx2_lnd_clm),NC4TO8("TWG1"),
     1        -IORELAX_TGRD,LONSL+1,NLAT,iymdh0_lnd_clm,-1,GLL)
         endif ! relax_wg1_bc
      endif
      rlx1_lnd_clm=float(kount_re_lnd_clm-kount)/rkchunk_lnd_clm
      rlx2_lnd_clm=float(kount-kount_rs_lnd_clm)/rkchunk_lnd_clm
      if(mynode.eq.0)print *,'rlx1,2_lnd_clm=',rlx1_lnd_clm,rlx2_lnd_clm

C     Soil temperature

      if(relax_tg1.eq.1)then
c     interpolate to get obs_tg1
      do i=1,ip0j
c       upper soil level
        if(DPTHPAK(i).gt.0.) then
          if(abs(ref_tg1(i,irx1_lnd)-1e38).gt.1e32.and.
     1       abs(ref_tg1(i,irx2_lnd)-1e38).gt.1e32)then
            obs_tg1(i)=rlx1_lnd*ref_tg1(i,irx1_lnd)+
     1                 rlx2_lnd*ref_tg1(i,irx2_lnd) ! obs tg1
          else
            obs_tg1(i)=1e38
          endif
        else
          obs_tg1(i)=1e38
        endif
      enddo
      endif ! relax_tg1

      if(relax_tg1_bc.eq.1)then
c     interpolate to get climatological tnc_tg1
      do i=1,ip0j
c       upper soil level
        if(DPTHPAK(i).gt.0.) then
          if(abs(rec_tg1(i,irx1_lnd_clm)-1e38).gt.1e32.and.
     1       abs(rec_tg1(i,irx2_lnd_clm)-1e38).gt.1e32)then
            tnc_tg1(i)=rlx1_lnd_clm*rec_tg1(i,irx1_lnd_clm)+
     1                 rlx2_lnd_clm*rec_tg1(i,irx2_lnd_clm) ! tnc tg1
          else
            tnc_tg1(i)=1e38
          endif
        else
          tnc_tg1(i)=1e38
        endif
      enddo
      endif ! relax_tg1_bc

      if(relax_tg1.eq.1.or.relax_tg1_bc.eq.1)then
        fct_tg1=delt*taui_tg1
        do i=1,ip0j
c     upper soil level
          if(DPTHPAK(i).gt.0.) then
            if(relax_tg1.eq.1)then
C     TG1 = upper soil layer temperature tendency
              if(abs(obs_tg1(i)-1e38).gt.1e32)then
                tnd_tg1(i)=-fct_tg1*(tgpak(i,1)-obs_tg1(i))
              else
                tnd_tg1(i)=0.
              endif
            else
              tnd_tg1(i)=0.
            endif ! relax_tg1

            if(relax_tg1_bc.eq.1)then
c     add climatological tendency
              if(abs(tnc_tg1(i)-1e38).gt.1e32) then
                tnd_tg1(i)=tnd_tg1(i)+tnc_tg1(i)
              endif
            endif ! relax_tg1_bc

c     apply TG1 tendency
            do k=1,NTLD
              tgpat(i,k,1)=tgpat(i,k,1)+tnd_tg1(i)
            enddo
          endif
        enddo

c     save TTG1 nudging tendencies (6-hourly instanteneous values)
        if(LSGG) then
          CALL PUTGG(OBS_TG1,LONSL+1,ILAT,KHEM,NUPR,
     1         KOUNT,NUPR,NC4TO8("OTG1"),LG(1),GLL,WRKS)
          CALL PUTGG(TND_TG1,LONSL+1,ILAT,KHEM,NUPR,
     1         KOUNT,NUPR,NC4TO8("TTG1"),LG(1),GLL,WRKS)
        endif
      endif ! relax_tg1 || relax_tg1_bc

C     Soil moisture

      if(relax_wg1.eq.1)then
c     interpolate to get obs_wg1
      do i=1,ip0j
c       upper soil level
        if(DPTHPAK(i).gt.0.) then
          if(abs(ref_wg1(i,irx1_lnd)-1e38).gt.1e32.and.
     1       abs(ref_wg1(i,irx2_lnd)-1e38).gt.1e32)then
            obs_wg1(i)=rlx1_lnd*ref_wg1(i,irx1_lnd)+
     1                 rlx2_lnd*ref_wg1(i,irx2_lnd) ! obs wg1 (volumetric fraction)
          else
            obs_wg1(i)=1e38
          endif
        else
          obs_wg1(i)=1e38
        endif
      enddo
      endif ! relax_wg1

      if(relax_wg1_bc.eq.1)then
c     interpolate to get climatological tnc_wg1
      do i=1,ip0j
c       upper soil level
        if(DPTHPAK(i).gt.0.) then
          if(abs(rec_wg1(i,irx1_lnd_clm)-1e38).gt.1e32 .and.
     1       abs(rec_wg1(i,irx2_lnd_clm)-1e38).gt.1e32)then
            tnc_wg1(i)=rlx1_lnd_clm*rec_wg1(i,irx1_lnd_clm)+
     1                 rlx2_lnd_clm*rec_wg1(i,irx2_lnd_clm) ! tnc wg1
          else
            tnc_wg1(i)=1e38
          endif
        else
          tnc_wg1(i)=1e38
        endif
      enddo
      endif ! relax_wg1_bc

      if(relax_wg1.eq.1.or.relax_wg1_bc.eq.1)then
        fct_wg1=delt*taui_wg1
        do i=1,ip0j
c     upper soil level
          if(DPTHPAK(i).gt.0.) then
C         total soil moisture (liquid + frozen)
            wglf=wglpak(i,1)+wgfpak(i,1)

C         liquid and frozen soil moisture fractions (preserved when applying volumetric fraction tendency)
            if(wglf.gt.0.)then
              rwgl=wglpak(i,1)/wglf
              rwgf=1.-rwgl
            else
              rwgl=1.           ! use all liquid if no moisture at all
              rwgf=0.
            endif
C         factor to convert total moisture to volumetric fraction
            wglf2vfsm=(rwgl/RHOW+rwgf/RHOICE)/DZGPAK(i,1)
C         compute model volumetric fraction of soil moisture
            vfsm=wglf*wglf2vfsm

            if(relax_wg1.eq.1)then
C     WG1 = upper soil layer volumetric fraction of soil moisture tendency
              if(abs(obs_wg1(i)-1e38).gt.1e32)then
                tnd_wg1(i)=-fct_wg1*(vfsm-obs_wg1(i))
              else
                tnd_wg1(i)=0.
              endif
            else
              tnd_wg1(i)=0.
            endif ! relax_wg1

            if(relax_wg1_bc.eq.1)then
c         add climatological tendency
              if(abs(tnc_wg1(i)-1e38).gt.1e32) then
                tnd_wg1(i)=tnd_wg1(i)+tnc_wg1(i)
              endif
            endif ! relax_wg1_bc

c     apply WG1 tendency
C          if(mynode.eq.0)print *,'i,vfsm old=',i,vfsm
            vfsm=vfsm+tnd_wg1(i)
C          if(mynode.eq.0)print *,'i,vfsm new=',i,vfsm

c         convert new vfsm to total WGL+WGF
C          if(mynode.eq.0)print *,'i,wglf old=',i,wglf
            wglf=vfsm/wglf2vfsm
C          if(mynode.eq.0)print *,'i,wglf new=',i,wglf

c         split WGLF into WGL/WGF (keep the same ratio between WGL and WGF)
C          if(mynode.eq.0)print *,'i,wgl,wgf old=',
C     1         i,wglpak(i,1),wgfpak(i,1)
            wglpak(i,1)=wglf*rwgl
            wgfpak(i,1)=wglf*rwgf
C          if(mynode.eq.0)print *,'i,wgl,wgf new=',
C     1         i,wglpak(i,1),wgfpak(i,1)
          endif
        enddo

c     save TWG1 nudging tendencies (6-hourly instanteneous values)
        if(LSGG) then
          CALL PUTGG(OBS_WG1,LONSL+1,ILAT,KHEM,NUPR,
     1         KOUNT,NUPR,NC4TO8("OWG1"),LG(1),GLL,WRKS)
          CALL PUTGG(TND_WG1,LONSL+1,ILAT,KHEM,NUPR,
     1         KOUNT,NUPR,NC4TO8("TWG1"),LG(1),GLL,WRKS)
        endif
      endif ! relax_wg1 || relax_wg1_bc
#endif

C     * CALCULATE PSI,CHI FROM,VORT,DIV FOR UPCOMING PHYSICS
C     * LOOP.

      CALL QDTFPC3 (P,C,P,C,RNS2LA,LA,ILEV,-1)
C
C     * SWAP PROGNOSTIC SPECTRAL DATA TO FORMAT MORE SUITABLE FOR
C     * TRANSFORMS. THE RESULT IS STORED IN WORK ARRAYS "SPEC1"/"SPEC2".
C
      CALL SWAPF(SPEC1,SPEC2,
     1           PS,P,C,T,ES,TRAC,FVORT,
     2           LA,ILEV,LEVS,NTRSPEC,WRKT,HOSKF)
C==================================================================
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postdyn = timer(date_time)
      w1_legfp   = w2_postdyn
      wc_postdyn = wc_postdyn + (w2_postdyn - w1_postdyn)
#endif
C
C     * LEGENDRE TRANSFORM FROM SPECTRAL SPACE, DISTRIBUTED IN PARALLEL
C     * OVER M-SPACE.
C     * NOTE THAT "STATIC" SCHEDULING IS USED TO ENSURE WORK IS DIVIDED
C     * EQUALLY AMONG THE OPENMP PROCESSORS.
C
!$OMP PARALLEL DO SCHEDULE(STATIC),PRIVATE(MM,M,NA,NL,NR,NTOT)
      DO MM= 1, LM
        M   = MINDEX(MM)
        NA  = LSRTOTAL(2,M)
        NL  = LSR(1,MM)
        NR  = LSR(1,MM+1)-1
        NTOT= NR-NL+1
#ifdef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE LOCAL TO EACH NODE AND IN
C       * 1,LM,2,LM-1,... ORDER, FOR SPEC_XFER ROUTINE.
C
        CALL LEGF2(FOUR1PM(1,1,1,MM),SPEC1(1,NL),SPEC2(1,NL),
     1             ILEV,LEVS,
     2             ALP(1,NA),DALP(1,NA),DELALP(1,NA),
     3             NLAT,ITRSPEC,NTRSPEC,
     4             M,NTOT)
#endif
#ifndef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE OVER WHOLE TRIANGLE IN
C       * USUAL 1,2,,,,LM ORDER.
C
        CALL LEGF2(FOUR1P(1,1,1,M),SPEC1(1,NL),SPEC2(1,NL),
     1             ILEV,LEVS,
     2             ALP(1,NA),DALP(1,NA),DELALP(1,NA),
     3             NLAT,ITRSPEC,NTRSPEC,
     4             M,NTOT)
#endif

      ENDDO
!$OMP END PARALLEL DO
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legfp   = timer(date_time)
      w1_specfxp = w2_legfp
      wc_legfp   = wc_legfp + (w2_legfp - w1_legfp)
#endif
C
#ifdef with_MPI_
C
c     * convert from all latitudes, some m => some latitudes, all m.
C
      NL2 = 2*NLEVI
      call spec_fwd_xfer2(NL2,ILAT,NLAT,LM,LMTOTAL,FOUR1PM,FOUR1PJ,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specfxp = timer(date_time)
      w1_corep   = w2_specfxp
      wc_specfxp = wc_specfxp + (w2_specfxp - w1_specfxp)
#endif
C
C     * AT THIS POINT, THE FOURIER ARRAYS CONTAIN ALL THE M-SPACE
C     * INFORMATION FOR THE SUBSET OF LATITUDES (ILAT) ON EACH NODE.
C     * WE CAN THEN PROCEED WITH THE GRID CALCULATIONS IN THE ENSUING
C     * "CORE" PHYSICS LOOP.
C
C     * ABORT IF RUNNING WITH SUBLATITUDES.
C
      IF(LONP.LT.LONSL)   CALL XIT('GCM',-27)
C
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1),PRIVATE(J,IOFF,JOFF,IOFFZ,JOFFZ)
      DO J = 1, NTASK_P
        IOFF=(J-1)*LONP
        JOFF=(J-1)*NLATJ
        IL1=1
        IL2=LONP
        IOFFZ=(J-1)*LONSZ
        JOFFZ=(J-1)*NLATJ
        IL1Z=1
        IL2Z=LONSZ
#if defined use_cosp
      CALL ALLOCATE_COSP_ACC_ARRAYS(ILG,ILEV,NXLOC,
     1                              NCERES,MISR_N_CTH,
     2                              a_numModisTauBins,
     3                         a_numModisPressureBins,
     4                           a_numModisReffLiqBins,
     5                            a_numModisReffIceBins)
      CALL ALLOCATE_COSP_SWATH_ACC_ARRAYS(ILG,ILEV,NXLOC,NCERES)
#endif

        CALL CORE18P (J, IOFF,     JOFF, IOFFZ, JOFFZ,
#ifdef with_MPI_
     1 FOUR1PJ,   NLEVI,
#endif
#ifndef with_MPI_
     1 FOUR1P,    NLEVI,
#endif
     2 ENVELOP, GSPONG, GNOGWDS, GNOGWDH, GNOGWDM, NCDIM, NADIM, LMAM,
     3    LCSW,   LCLW,  LSCOSP, ALFMOD,

     4     IL1,    IL2,     IL1Z, IL2Z, LEV,
     5  ITRVAR,ITRAFLX, NTRSPEC,     INP,  IEXPLVOL, IVTAU,
     X  NTRACP, IAIND,
     6    IGWD, NAZMTH,    NHAR,
     7   KOUNT,    GMT,     DAY,     DT,
     8   QREFL,  QREFU,    SREF,    SPOW,   SMIN,   QMIN,
     9 TOTENERJ,  QMOMJ,  TFICQJ, TRACOLJ,  TMOMJ, TFICXJ, TPHSXJ,
     + TSCALJ, SCALJ,
#ifdef with_MPI_
     A FOURP1J,  NLEVOP                                          )
#endif
#ifndef with_MPI_
     A FOURP1,   NLEVOP                                          )
#endif

#if defined use_cosp
      CALL DEALLOCATE_COSP_ACC_ARRAYS()
      CALL DEALLOCATE_COSP_SWATH_ACC_ARRAYS()
#endif
      ENDDO
!$OMP END PARALLEL DO
C
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_corep   = timer(date_time)
      w1_specbxp = w2_corep
      wc_corep   = wc_corep   + (w2_corep - w1_corep)
#endif
C
#ifdef with_MPI_
C
C     * convert from all latitudes, some m => some latitudes, all m.
C
      NL2 = 2*NLEVOP
      call spec_bwd_xfer2(NL2,ILAT,NLAT,LM,LMTOTAL,FOURP1J,FOURP1M,
     1                    SBUF,SZ,SOFFSET,ROFFSET)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_specbxp = timer(date_time)
      w1_legbp   = w2_specbxp
      wc_specbxp = wc_specbxp + (w2_specbxp - w1_specbxp)
#endif
C
C     * AT THIS POINT, THE FOURIER ARRAYS CONTAIN ALL THE LATITUDE
C     * INFORMATION FOR THE SUBSET OF M-SPACE (LM) ON EACH NODE.
C     * WE CAN THEN PROCEED WITH THE LEGENDRE TRANSFORMATION BACK TO
C     * SPECTRAL SPACE.
C
C     * GET THE MEMORY DYNAMICALLY FOR THE LOCAL ARRAY SPTP.
C     * THE RELEASE OF THE MEMORY WILL BE DONE AFTER THE SWAPPING.
C
      NLEV=3*ILEV+LEVS+NTRSPEC*ILEV
      ALLOCATE(SPTP(NLEV,LA))
C
C     * LEGENDRE TRANSFORM TO SPECTRAL SPACE, DISTRIBUTED IN PARALLEL
C     * OVER M-SPACE.
C     * NOTE THAT "STATIC" SCHEDULING IS USED TO ENSURE WORK IS DIVIDED
C     * EQUALLY AMONG THE OPENMP PROCESSORS.
C
!$OMP PARALLEL DO SCHEDULE(STATIC),PRIVATE(MM,M,NA,NL,NR,NTOT)
      DO MM= 1, LM
        M   = MINDEX(MM)
        NA  = LSRTOTAL(2,M)
        NL  = LSR(1,MM)
        NR  = LSR(1,MM+1)-1
        NTOT= NR-NL+1
#ifdef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE LOCAL TO EACH NODE AND IN
C       * 1,LM,2,LM-1,... ORDER, FOR SPEC_XFER ROUTINE.
C
        CALL LEGBP2(SPTP(1,NL),
     1              FOURP1M(1,1,1,MM),
     2              ALPX(1,NA),DALPX(1,NA),
     3              WLA,WOCSLA,ILEV,LEVS,NLAT,
     4              ITRSPEC,NTRSPEC,
     5              M,NTOT)
#endif
#ifndef with_MPI_
C
C       * FOURIER OUTPUT ARRAY SHOULD BE OVER WHOLE TRIANGLE IN
C       * USUAL 1,2,,,,LM ORDER.
C
        CALL LEGBP2(SPTP(1,NL),
     1              FOURP1(1,1,1,M),
     2              ALPX(1,NA),DALPX(1,NA),
     3              WLA,WOCSLA,ILEV,LEVS,NLAT,
     4              ITRSPEC,NTRSPEC,
     5              M,NTOT)
#endif

      ENDDO
!$OMP END PARALLEL DO
C
      CALL SWAPTF(TT,SPTP,WRKT,LA,NLEV,HOSKF)
      DEALLOCATE(SPTP)
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_legbp   = timer(date_time)
      w1_postphs = w2_legbp
      wc_legbp   = wc_legbp   + (w2_legbp - w1_legbp)
#endif
C
C     * FINALIZATION OF THE CONTRIBUTION OF EACH LATITUDE SET (TASK)
C     * TO THE TOTAL ACCUMULATORS FOR ENERGETICS, FIXERS ECT..
C     * THEY WERE ALL INITIALIZED TO ZERO AT THE BEGIN OF SECTION 3
C     * JUST BEFORE THE S-L LATITUDE LOOP.
C
C     * USING MPI_ALLGATHER TO PERFORM THE SAME CALCULATION ON ALL NODES
C     * IN THE SAME ORDER.
C
      DO J = 1, NTASK_P
        XFER % BWGK(J)  = BWGK(J)
        XFER % QFSO(J)  = QFSO(J)
C
        DO L=1,ILEV
           XFER % TOTENERJ(L,1,J) = TOTENERJ(L,1,J)
           XFER % TOTENERJ(L,2,J) = TOTENERJ(L,2,J)
           XFER % TOTENERJ(L,3,J) = TOTENERJ(L,3,J)
           XFER % TOTENERJ(L,4,J) = TOTENERJ(L,4,J)
           XFER % TOTENERJ(L,5,J) = TOTENERJ(L,5,J)
           XFER % TOTENERJ(L,6,J) = TOTENERJ(L,6,J)
           XFER % TOTENERJ(L,7,J) = TOTENERJ(L,7,J)
           XFER % TFICQJ  (L,J)   = TFICQJ  (L,J)
           XFER % QMOMJ   (L,J)   = QMOMJ   (L,J)
           XFER % SCALJ   (L,J)   = SCALJ   (L,J)
        ENDDO
C
        DO N=1,NTRAC
           DO L=1,ILEV
              XFER % TRACOLJ(L,N,J) = TRACOLJ(L,N,J)
              XFER % TMOMJ  (L,N,J) = TMOMJ  (L,N,J)
              XFER % TSCALJ (L,N,J) = TSCALJ (L,N,J)
              XFER % TFICXJ (L,N,J) = TFICXJ (L,N,J)
              XFER % TPHSXJ (L,N,J) = TPHSXJ (L,N,J)
           ENDDO
           XFER % XSFX(N,J)  = XSFX(N,J)
           XFER % XTVI(N,J)  = XTVI(N,J)
        ENDDO
      ENDDO

#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w1_savener = timer(date_time)
#endif
#ifdef with_MPI_
      CALL MPI_ALLGATHER(XFER,    ONE_4, XFERTYPE,
     1                   TOTXFER, ONE_4, XFERTYPE,
     2                   AGCM_COMMWRLD, IERR)
#endif
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_savener = timer(date_time)
      wc_savener = wc_savener + (w2_savener - w1_savener)
#endif
C
      DO INODE = 1, NNODE
        XF_PTR       => TOTXFER(INODE)
C
        DO J=1,NTASK_P
          BWGKT = BWGKT + XF_PTR % BWGK(J)
          QFSOT = QFSOT + XF_PTR % QFSO(J)
C
          DO  L=1,ILEV
            TOTENER(L,1) = XF_PTR % TOTENERJ(L,1,J) + TOTENER(L,1)
            TOTENER(L,2) = XF_PTR % TOTENERJ(L,2,J) + TOTENER(L,2)
            TOTENER(L,3) = XF_PTR % TOTENERJ(L,3,J) + TOTENER(L,3)
            IF( MOIST.NE.NC4TO8("SL3D") .AND.
     1          MOIST.NE.NC4TO8("SLQB") )           THEN
              TOTENER(L,4) = XF_PTR % TOTENERJ(L,4,J) + TOTENER(L,4)
              QMOM   (L)   = XF_PTR % QMOMJ   (L,J)   + QMOM   (L)
              SCAL   (L)   = XF_PTR % SCALJ   (L,J)   + SCAL   (L)
            ENDIF
            TOTENER(L,5) = XF_PTR % TOTENERJ(L,5,J) + TOTENER(L,5)
            TOTENER(L,6) = XF_PTR % TOTENERJ(L,6,J) + TOTENER(L,6)
            TOTENER(L,7) = XF_PTR % TOTENERJ(L,7,J) + TOTENER(L,7)
            TFICQL(L) = XF_PTR % TFICQJ(L,J) + TFICQL(L)
          ENDDO
C
          DO  N=1,NTRAC
            IF( ITRVAR.NE.NC4TO8("SL3D") .AND.
     1          ITRVAR.NE.NC4TO8("SLQB") )           THEN
              DO L=1,ILEV
                TRACOL(L,N) = XF_PTR % TRACOLJ(L,N,J) + TRACOL(L,N)
                TMOM  (L,N) = XF_PTR % TMOMJ  (L,N,J) + TMOM  (L,N)
                TSCAL (L,N) = XF_PTR % TSCALJ (L,N,J) + TSCAL (L,N)
              ENDDO
            ENDIF
            DO L=1,ILEV
              TFICXL(L,N) = TFICXL(L,N)  + XF_PTR % TFICXJ(L,N,J)
              TPHSXL(L,N) = TPHSXL(L,N)  + XF_PTR % TPHSXJ(L,N,J)
            ENDDO
            XSFXT(N) = XSFXT(N) + XF_PTR % XSFX(N,J)
            XTVIT(N) = XTVIT(N) + XF_PTR % XTVI(N,J)
          ENDDO
C
        ENDDO
      ENDDO
C
C     * ACCUMULATE XSFXT
C
      DO N=1,NTRAC
        XSFXTC(N) = XSFXTC(N) + XSFXT(N)
      ENDDO
C
C     * ASSIGN INITIAL BURDEN IF THE INITIAL VALUE OF CO2 BURDEN IS 0.
C     * THIS IS NEEDED ONLY WHEN INITIAL BURDEN DOES NOT EXIST IN RS FILE.
C
      IF (XTVIT0(ICO2).EQ.0..OR.
     &    RESET_XSFX_CORR.EQ.1.AND.KOUNT.EQ.RESET_TRACER_AT_KOUNT) THEN
        IF(MYNODE.EQ.0)THEN
          WRITE(6,*)'IN GCM18.DK: RESET XSFXT,XSFXTC,XSFXCORR,XTVIT.'
        ENDIF
        DO N=1,NTRAC
          XTVIT0(N) = XTVIT(N)
        ENDDO
        DO N=1,NTRAC
          XSFXT(N)=0.
          XSFXTC(N)=0.
          XSFXCORR(N)=0.
        ENDDO
      ELSE
        DO N=1,NTRAC
          XSFXCORR(N)=XSFXTC(N)-(XTVIT(N)-XTVIT0(N))/DELT
        ENDDO
      ENDIF
#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
      IF(MYNODE.EQ.0.AND.MOD(KOUNT,ISBEG).EQ.0)THEN
        write(6,*)'XTVIT0=',XTVIT0(ICO2)
        write(6,*)'XTVIT =',XTVIT(ICO2)
        write(6,*)'XSFXT =',XSFXT (ICO2)
        write(6,*)'XSFXTacc=',XSFXTC(ICO2)
        write(6,*)'XTVITdif=',XTVIT(ICO2)-XTVIT0(ICO2)
        write(6,*)'XSFXTscl=',XSFXTC(ICO2)*DELT
        write(6,*)'XSFXCORR=',XSFXCORR(ICO2)
      ENDIF
#endif
#endif
#endif

C--------------------------------------------------------------------
C     * SECTION 4- END OF LATITUDE LOOPS.

C     * CALCULATION OF TOTAL ENERGY DIAGNOSTICS.

      ALLOCATE(SC(LEN_IE))

      IF (RESET_TRACER_CORR.EQ.1.AND.
     &    RESET_TRACER_AT_KOUNT.EQ.KOUNT) THEN
        KOUNT=0
        WRITE(6,*)'IN GCM18: RESET TRACER CORRECTIONS: KOUNT=',KOUNT
      ENDIF
      CALL ENERSVB (TOTENER,TRACOL,T,ES,TRAC,PHIS,PS,PRESS,
     1              SC(IE(1)),SC(IE(2)),SC(IE(3)),SC(IE(4)),
     2              QSRCRATL,TFICQL,TFICQ,
     3              XSRCRATL,TFICXL,TFICX,TFICXM,TPHSXL,
     4              XSRCRAT,XSRCRM1,ITRADV,XREF,XPP,XP0,XPM,
     5              QMOM,SCAL,TMOM,TSCAL,TTOT,TSCM,
     6              XSRC0,XSRCM,XSCL0,XSCLM,
     7              DELT,MOIST,ITRVAR,LA,ILEV,LEVS,
     8              IEPR,KOUNT,FS,FX,
     9              NTRAC,NTRACA,DOFILTR)
      IF (RESET_TRACER_CORR.EQ.1.AND.
     &    KOUNT.EQ.0) THEN
        KOUNT=RESET_TRACER_AT_KOUNT
        WRITE(6,*)'IN GCM18: RESET BACK KOUNT=',KOUNT
      ENDIF

      DEALLOCATE(SC)
C--------------------------------------------------------------------
C     * SECTION 5 - REMAINING SPECTRAL CALCULATIONS, INCLUDING
C     *             HORIZONTAL DIFFUSION AND TIMEFILTER.
C     *             ALSO MASS CONSERVATION FOR S/L.
C
C     * PERFORM AN EXPLICIT TIMESTEP FROM THE CURRENT TIMESTEP
C     * PHYSICS TENDENCIES.
C
      CALL NOUVALP(
     1             P, C, T, ES, TRAC,
     2             LA, ILEV, LEVSPEC, DT, ITRSPEC, NTRSPEC,
     3             PT, CT, TT, EST, TRACT)
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
C
C         * CALCULATE GLOBAL MEAN OF LOWEST-LEVEL CO2 AFTER
C         * APPLICATION OF PHYSICS TENDENCIES.
C         * NOTE!! "TXLCO2" MUST BE COMMUNICATED VIA MPI TO
C         *        OTHER NODES!!!!!!!
C
          IF(MYNODE.EQ.0)                                           THEN
            DO NA=1,NTRSPEC
              N=INDXA(NA)
              IF(N.EQ.ICO2)                                       THEN
                MNK    = (ILEV-1)*LA+1
                TXLCO2 = REAL(TRAC(MNK,NA))/SQRT(2.)
              ENDIF
            ENDDO
          ENDIF
C
          IF (NNODE  > 1) THEN
            CALL MPI_BCAST(TXLCO2, 1_4, MY_REAL_TYPE, 0_4,
     +                     AGCM_COMMWRLD, ierr)
          END IF
#endif
#endif

      CALL HDIFUS6 (P,C,T,ES,TRAC,LA,ILEV,LEVSPEC,
     1              LM,MINDEX,LMTOTAL,LSR,
     2              DT,KTR,SG,SH,ITRSPEC,NTRSPEC,
     3              DISP,DISC,DIST,DISES,DISX,SCRIT,
     4              KFIRST,KLAST,NFIRST,LMAM)

C SAVE THE TEMPERATURE AND SPECIFIC HUMIDITY FOR THE LAST TIMESTEP

      IF (LSEMON) THEN
         CALL PUTSTG9LAST(NUPR,PS,P,C,T,ES,PHIS,
     1                    KOUNT,LA,LRLMT,ILEV,LEVSPEC,LS,LH,
     2                    LSRTOTAL,LATOTAL,LMTOTAL,GLL)
      END IF
C
C     * READ-BACK X'(T), I.E. VALUES BEFORE NOUVAL.
C
      CALL SPTEMP(-1,PM, CM, TM, ESM, PSM, TRACM,
     1            PMB,CMB,TMB,ESMB,PSMB,TRACMB,
     2            ITRSPEC,NTRSPEC,ILEV,LEVSPEC,LA)
C
C     * FOR THE FOLLOWING SECTION, THE CONSERVATION ON THE (0.0)
C     * COEFFICIENT ONLY APPLIES IN A MULTI-MODE WORLD WHEN MYNODE=0,
C     * IE THE FIRST ROW OF THE SPECTRAL TRIANGLE.
C
      IF(MYNODE.EQ.0)                                      THEN
C
C      * ADJUST LNPS AS TO CONSERVE MASS EXACTLY.
C      * CORRECTION MUST BE DONE HERE, SINCE MUST APPLY ON "TIME T" PS
C      * FOR CONSISTENCY WITH "TIME T" PRESS, YET PREVIOUS PS IS
C      * OVERWRITTEN IN NOUVAL IN MEMORY. IN ADDITION, DON'T WANT TO DO
C      * CORRECTION BETWEEN FILTERING AND UNFILTERING.

       RATIO = LOG(REAL(PRESS(1))*(1./(SQRT(2.)*AVGPS)))

       PSM(1) = PSM(1) - CMPLX(SQRT(2.)*RATIO,0.)
      ENDIF

      IF(MOIST.EQ.NC4TO8("   Q")) THEN
C
C        * ADJUST MOISTURE AS TO ELIMINATE ARTIFICIAL SOURCE CREATED IN
C        * "HOLE-FILLING".
C
         DO 515 L=1,LEVS
           DO I=1,LA
            MNK = (L-1)*LA+I
            ESM(MNK) = ESM(MNK) * (1.-QSRCRATL(L))
           ENDDO
  515    CONTINUE
      ENDIF

      IF(ITRVAR.NE.NC4TO8("SL3D") .AND. ITRVAR.NE.NC4TO8("SLQB"))   THEN
C
C        * ADJUST TRACER AS TO ELIMINATE ARTIFICIAL SOURCE CREATED IN
C        * "HOLE-FILLING".
C
         DO NA=1,NTRSPEC
            N=INDXA(NA)
            IF( ITRVAR.EQ.NC4TO8("   Q") .OR.
     1         (ITRVAR.EQ.NC4TO8("QHYB") .AND. XREF(N).EQ.0.) )     THEN
              DO L=1,ILEV
                DO I=1,LA
                  MNK = (L-1)*LA+I
                  TRACM(MNK,NA) = TRACM(MNK,NA) * (1.-XSRCRATL(L,N))
                ENDDO
              ENDDO

            ENDIF
         ENDDO
      ENDIF

C     * APPLY TIME FILTER IN TWO PARTS:
C     * X (T+1) BECOMES X' (T+1) IN ARRAYS X AND
C     * X'(T  ) BECOMES X''(T  ) IN ARRAYS XMA.

      IF(IFDIFF.NE.1)THEN
         CALL TFILTRE (P,C,T,ES,PS, PM ,CM ,TM ,ESM ,PSM ,
     1                 FP,FC,FT,FS,FPS, ILEV,LEVSPEC,LA, LTF2)
         IF(LTF2)   CALL TF2(TRAC,TRACM,FX,LA*ILEV*NTRSPEC)
         CALL TF1(TRAC,TRACM,FX,LA*ILEV*NTRSPEC)
         LTF2=.TRUE.
      ENDIF
C
C     * WRITE-OUT PARTLY FILTERED NEW FIELDS, X'.
C
      CALL SPTEMP(+1,P,  C,  T,  ES,  PS,  TRAC,
     1            PMB,CMB,TMB,ESMB,PSMB,TRACMB,
     2            ITRSPEC,NTRSPEC,ILEV,LEVSPEC,LA)

C     * RESTORE X FROM PARTLY FILTERED FIELD X' IN ARRAYS X.

      IF(IFDIFF.NE.1)THEN
         CALL UFILTRE (P,C,T,ES,PS, PM ,CM ,TM ,ESM ,PSM ,
     1                 FP,FC,FT,FS,FPS, ILEV,LEVSPEC,LA)
         CALL UNDOTF1(TRAC,TRACM,FX,LA*ILEV*NTRSPEC)
      ENDIF

C     * SAVE INVARIANT FIELDS AT FIRST TIMESTEP.
C
      IF(KOUNT.EQ.KSTART)                                        THEN
          K=0
          DO L=1,IGND
              CALL PUTGG( DZGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUINV,
     1                                NC4TO8(" DZG"),LG(L),GLL,WRKS)
          ENDDO
C
          DO L=1,IGND
              CALL PUTGG(PORGPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUINV,
     1                                NC4TO8("PORG"),LG(L),GLL,WRKS)
          ENDDO
C
          DO L=1,IGND
              CALL PUTGG(FCAPPAK(1,L),LON1,ILAT,KHEM,NPGG,K,NUINV,
     1                                NC4TO8("FCAP"),LG(L),GLL,WRKS)
          ENDDO
      ENDIF
C
C     * INCREMENT KOUNT,NDAYS AND NSECS.
C
      DT     = DELT
      IFDIFF = 0
      K      = KOUNT
C
C     * SET FLAG BEFORE KOUNT IS INCREMENTED SO THAT THE EXTRA GWD QTS
C     * ARE SAVED AT SAME TIMESTEPS AS SPECTRAL FIELDS.
C
      KOUNT_INST_EXTRAGWD = KOUNT
      LSINST_EXTRAGWD = LSGG
C
C
C     * SAVE PREVIOUS VALUE OF "IYMDH" FOR USE IN SAVING
C     * ACCUMULATED FIELDS AT END OF A DAY IN "YYMMDD24"
C     * FORMAT IF RUNNING WITH "ISAVDTS".
C     * THIS IS ALSO USED GENERALLY FOR CTEM OUTPUT AND RESTART DATA.
C
      IYEARO=IYEAR
      IMDHO=IMDH
      CALL GCMTYM2X(IDAY,KOUNT,NDAYS,NSECS,KFINAL,KTOTAL,
     1              DELT,INCD,LDAY,SEC2)
C
C     * SAVE ACCUMULATED FIELDS IF REQUESTED.
C     * FIRST CALL SAVING SETTINGS ROUTINE AGAIN TO ENSURE PROPER
C     * LOGICAL SWITCHES SET FOR THESE FIELDS.
C
      CALL SAVING9 (LSSP,LSGG,LSRAD,LSBEG,LSTR,LSHF,LCSW,LCLW,LSCOSP,
     1              ISSP,ISGG,ISRAD,ISBEG,ISTR,ISHF,ICSW,ICLW,ISCOSP,
     2              ISST,
     2              LSDAY,LS3HR,LSST,DELT,NDAYS,NSECS)
C
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_postphs = timer(date_time)
      w1_saveacc = w2_postphs
      wc_postphs = wc_postphs + (w2_postphs - w1_postphs)
#endif
      IF (LSDAY .AND. MYNODE == 0) THEN
C
C       * WRITE GHG CONSTANTS TO HISTORY FILE.
C       * USE GLL TEMPORARY WORKSPACE.
C
        CALL SETLAB(IBUF,nc4to8("GRID"),KOUNT,nc4to8("XXXX"),0,1,1,10,1)
#ifndef carbon
        IBUF(3)=NC4TO8(" CO2")
        GLL(1)=CO2_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
#endif
C
        IBUF(3)=NC4TO8(" CH4")
        GLL(1)=CH4_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
C
        IBUF(3)=NC4TO8(" N2O")
        GLL(1)=N2O_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
C
        IBUF(3)=NC4TO8(" F11")
        GLL(1)=F11_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
C
        IBUF(3)=NC4TO8(" F12")
        GLL(1)=F12_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
C
        IBUF(3)=NC4TO8("F113")
        GLL(1)=F113_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
C
        IBUF(3)=NC4TO8("F114")
        GLL(1)=F114_PPM
        CALL PUTFLD2(NUPR,GLL,IBUF,NGLL)
      ENDIF

#if defined (dynrhs)
      IF (LSSP)                                                 THEN
c
c     * save dynamics tendencies.
c
      CALL PUTDTND(NUPR,PTD,CTD,TTD,ESTD,
     1             KOUNT,LA,LRLMT,ILEV,LEVS,LS,LH,
     2             LSRTOTAL,LATOTAL,LMTOTAL,GLL)
      ENDIF
#endif
#include "saveacc6.h"
#if defined timers
      call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
      w2_saveacc = timer(date_time)
      wc_saveacc = wc_saveacc + (w2_saveacc - w1_saveacc)
#endif
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
C
C     * CALCULATE CORRECTION TO LOWEST LEVEL CO2 BASED ON
C     * GLOBAL MEAN (FROM SPECTRAL (0,0) COEFFICIENT, RELATIVE
C     * TO SPECIFIED LOWEST LEVEL INPUT (BOTH HAVING BEEN
C     * ACCUMULATED OVER COUPLING FREQUENCY).
C     * FIRST STORE PREVIOUS TIMESTEP VALUE INTO "__P" VARIABLE.
C     * (THIS WILL BE USED IN THE NEXT TIMESTEP).
C
      OFFSET_CO2_MMR_LOWLEVP = OFFSET_CO2_MMR_LOWLEV
      OFFSET_CO2_MMR_LOWLEV  = CO2_MMR_LOWLEV - TXLCO2
#endif
#endif
C
C     * CHECK IF THIS IS THE LAST JOB STEP.
C
      IF (KOUNT.LT.KTOTAL) GOTO 200
C----------------------------------------------------------------------
C     * SECTION 6 - SAVE RESTART INFORMATION.
C                   END OF TIME STEP LOOP.
C
C
#ifdef with_COUPLED_
#if defined agcm_river_routing
C
C     * GET MODEL WATER BUDGET FIELDS REQUIRED FOR INPUT ON FULL GRID.
C
      CALL CTEM_MPI_PUTFLD(ROF, ROFPAL, LON1,ILAT,NLAT,GLL)
      CALL CTEM_MPI_PUTFLD(ROFO,ROFOPAL,LON1,ILAT,NLAT,GLL)
      CALL CTEM_MPI_PUTFLD(FLND,FLNDPAK,LON1,ILAT,NLAT,GLL)
      CALL CTEM_MPI_PUTFLD(FLKU,FLKUPAK,LON1,ILAT,NLAT,GLL)
C-----------------------------------------------------------------------
C     * River Routing Scheme.
C     * NOTE: Although LON1 is passed in, calculations only
C     *       go from 1->LONSL, so must add cyclic longitude
C     *       explicitly afterward on output files!
C
      IF(MYNODE.EQ.0) THEN
        CALL RIVER_ROUTING(RIVOGRD,FOULGRD,RVELGRD,
     1                     YGWSGRD,YSWSGRD,YSWOGRD,
     2                     YSWIGRD,YDEPGRD,YGWOGRD,
     3                     ROF,ROFO,FLND,FLKU,
     4                     SLOPE,WIDTH,LENGTH,DIRECTION,GW_DELAY,
     5                     LAT1X,LON1X,LAT2X,LON2X,LAT3X,LON3X,
     6                     LAT4X,LON4X,LAT5X,LON5X,LAT6X,LON6X,
     7                     LAT7X,LON7X,GC,
     8                     DELT,ISBEG,LONSL,LON1,NLAT)
C
C       * Enforce cyclic conditions on river_routing variables.
C
        DO J = 1, NLAT
          RIVOGRD(LON1,J) = RIVOGRD(1,J)
          FOULGRD(LON1,J) = FOULGRD(1,J)
          RVELGRD(LON1,J) = RVELGRD(1,J)
          YGWOGRD(LON1,J) = YGWOGRD(1,J)
          YGWSGRD(LON1,J) = YGWSGRD(1,J)
          YSWOGRD(LON1,J) = YSWOGRD(1,J)
          YSWSGRD(LON1,J) = YSWSGRD(1,J)
          YSWIGRD(LON1,J) = YSWIGRD(1,J)
          YDEPGRD(LON1,J) = YDEPGRD(1,J)
        END DO
C
C       * Save to model output and zero out.
C
        CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,1,LONSL+1,NLAT,10,0)

        IBUF(3) = NC4TO8("RIVO")
        CALL PUTFLD2(NUPR,RIVOGRD,IBUF,IP0F)

        IBUF(3) = NC4TO8("FOUL")
        CALL PUTFLD2(NUPR,FOULGRD,IBUF,IP0F)

        IBUF(3) = NC4TO8("RVEL")
        CALL PUTFLD2(NUPR,RVELGRD,IBUF,IP0F)
C
        FOULGRD=0.
        RVELGRD=0.
      ENDIF
#endif
C
C     * SCALE BWGOPAL TO CONSERVE TOTAL WATER WITH LAKES.
C     * PRODUCE TOTAL BWG FROM THE VARIOUS COMPONENTS.
C
      DO IJ=1,LONSL*ILAT
        BWGOPAL(IJ) = BWGOPAL(IJ)-(BWGKT/QFSOT)*QFSOPAL(IJ)
        BWGPAL (IJ) = FLNDPAK(IJ)      *BWGLPAL(IJ) +
     1                FAREPAT(IJ,IULAK)*BWGKPAL(IJ) +
     2                FAREPAT(IJ,IOWAT)*BWGOPAL(IJ) +
     3                FAREPAT(IJ,IOSIC)*BWGIPAL(IJ)
      ENDDO

      BWGKPAL=0.
      BWGLPAL=0.
      QFSOPAL=0.
C
C     * IF A COUPLED OCEAN IS INCLUDED, SAVE REQUIRED FIELDS TO
C     * COUPLER. RESET ACCUMULATED FLUX FIELDS TO ZERO.
C     * ALSO SAVE FLUX FIELDS ON HISTORY FILES.
C
      K=KOUNT
      CALL PUTGG( BWGPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8(" BWG"),1,GLL,WRKS)
      CALL PUTGG( UFSPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("OUFS"),1,GLL,WRKS)
      CALL PUTGG( VFSPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("OVFS"),1,GLL,WRKS)
      CALL PUTGG(UFSIPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("UFSI"),1,GLL,WRKS)
      CALL PUTGG(VFSIPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("VFSI"),1,GLL,WRKS)
      CALL PUTGG(UFSOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("UFSO"),1,GLL,WRKS)
      CALL PUTGG(VFSOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("VFSO"),1,GLL,WRKS)
      CALL PUTGG(BEGIPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("BEGI"),1,GLL,WRKS)
      CALL PUTGG(BEGOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("BEGO"),1,GLL,WRKS)
      CALL PUTGG(BWGIPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("BWGI"),1,GLL,WRKS)
      CALL PUTGG(BWGOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("BWGO"),1,GLL,WRKS)
      CALL PUTGG(ROFPAL, LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8(" RFL"),1,GLL,WRKS)
      CALL PUTGG(ROFOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("RFOL"),1,GLL,WRKS)
      CALL PUTGG(FSGIPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("FSGI"),1,GLL,WRKS)
      CALL PUTGG(FSGOPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("FSGO"),1,GLL,WRKS)
      CALL PUTGG(OFSGPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("OFSG"),1,GLL,WRKS)
      CALL PUTGG(HSEAPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("HSEA"),1,GLL,WRKS)
      CALL PUTGG(RAINSPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("ORAI"),1,GLL,WRKS)
      CALL PUTGG(SNOWSPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("OSNO"),1,GLL,WRKS)
      CALL PUTGG(PMSLPAL,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("PSLL"),1,GLL,WRKS)
      CALL PUTGG(SWAPAL ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("SWAL"),1,GLL,WRKS)
      CALL PUTGG(SLIMPAL ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("SLIM"),1,GLL,WRKS)
      CALL PUTGG(SLIMPLW ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("SPLW"),1,GLL,WRKS)
      CALL PUTGG(SLIMPLH ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("SPLH"),1,GLL,WRKS)
      CALL PUTGG(SLIMPSH ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1             NC4TO8("SPSH"),1,GLL,WRKS)
      DO M=1,IM
        CALL PUTGG(GTPAX(1,M) ,LON1,ILAT,KHEM,NPGG,K,NUPR,
     1               NC4TO8(" GTX"),LSWT(M),GLL,WRKS)
      ENDDO
      !--- Done in coupler_out --- GTPAX=0.
C
      DO N=1,NTRAC
         CALL NAME2(NAM,'XL',N)
         CALL PUTGG(XSRFPAL(1,N),LON1,ILAT,KHEM,NPGG,K,NUPR,
     1                NAM,1,GLL,WRKS)
      ENDDO
C
C     * ZERO OUT ROFPAL. IT IS THE ONLY FIELD ACCUMULATED OVER ISBEG
C     * THAT IS NOT PASSED INTO COUPLER_OUT AND ZEROED THERE. THAT IS
C     * BECAUSE IT IS USED FOR RIVER_ROUTING ONLY.
C
      ROFPAL=0.
C
C     * OCEAN NUDGING TENDENCIES
C
#if defined relax
      if(relax_ocn.eq.1)then
c     average heat tendencies over ISBEG
        TND_TBEG=TND_TBEG/FLOAT(ISBEG)
        TND_TBEI=TND_TBEI/FLOAT(ISBEG)
        TND_TBES=TND_TBES/FLOAT(ISBEG)

        TND_SBEG=TND_SBEG/FLOAT(ISBEG)
        TND_SBEI=TND_SBEI/FLOAT(ISBEG)
        TND_SBES=TND_SBES/FLOAT(ISBEG)
      endif ! relax_ocn

      if(relax_ocn_bc.eq.1)then
c     add climatological heat tendencies
        TND_TBEG=rlx_tbeg*TND_TBEG+rlc_tbeg*TNC_TBEG ! model water/obs water
        TND_TBEI=rlx_tbei*TND_TBEI+rlc_tbei*TNC_TBEI ! model water/obs ice
        TND_TBES=rlx_tbes*TND_TBES+rlc_tbes*TNC_TBES ! model ice  /obs water

        TND_SBEG=rlx_sbeg*TND_SBEG+rlc_sbeg*TNC_SBEG ! model ice  /obs ice
        TND_SBEI=rlx_sbei*TND_SBEI+rlc_sbei*TNC_SBEI ! model water/obs ice
        TND_SBES=rlx_sbes*TND_SBES+rlc_sbes*TNC_SBES ! model ice  /obs water
      endif ! relax_ocn_bc

      if(relax_ocn.eq.1 .or. ocn_relax_bc.eq.1)then
c     add all components to begpal just before pass to ocean
        do i=1,ip0j
          if(FAREPAT(I,1).lt.1.) then
            BEGOPAL(i)=BEGOPAL(i)+
     1           TND_TBEG(i)+TND_TBEI(i)+TND_SBEI(i)+
     2           TND_SBEG(i)+TND_SBES(i)+TND_TBES(i)
          endif
        enddo

c     output every coupling
c     save the reference target
        CALL PUTGG(OBS_SICN,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("RSCN"),1,GLL,WRKS)
        CALL PUTGG(OBS_SIC,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("RSIC"),1,GLL,WRKS)
        CALL PUTGG(OBS_SST,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("RSST"),1,GLL,WRKS)
c     save the nudging increments every time they are calculated
        CALL PUTGG(TND_TBEG,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("TBEG"),1,GLL,WRKS)
        CALL PUTGG(TND_TBEI,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("TBEI"),1,GLL,WRKS)
        CALL PUTGG(TND_TBES,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("TBES"),1,GLL,WRKS)
        CALL PUTGG(TND_SBEG,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("SBEG"),1,GLL,WRKS)
        CALL PUTGG(TND_SBEI,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("SBEI"),1,GLL,WRKS)
        CALL PUTGG(TND_SBES,LONSL+1,ILAT,KHEM,NUPR,
     1       KOUNT,NUPR,NC4TO8("SBES"),1,GLL,WRKS)

c     reset tnd_tbeg to zero
        CALL PKZEROS2(TND_TBEG, IJPAK,   1)
        CALL PKZEROS2(TND_TBEI, IJPAK,   1)
        CALL PKZEROS2(TND_TBES, IJPAK,   1)
        CALL PKZEROS2(TND_SBEG, IJPAK,   1)
        CALL PKZEROS2(TND_SBEI, IJPAK,   1)
        CALL PKZEROS2(TND_SBES, IJPAK,   1)
      endif ! relax_ocn || relax_ocn_bc
#endif
C
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w1_wcoup   = timer(date_time)
      endif
#endif
C
      CALL CPU_TIME(SECM3)
      IF(MYNODE.EQ.0)THEN
        WRITE(6,6013) KOUNT,(SECM3-SECM2)*1000.
      ENDIF
#if defined use_canam_32bit
      CALL COUPLER_OUT(
     1 real(UFSPAL,kind=8),real(VFSPAL,kind=8),real(ufsopal,kind=8),
     + real(vfsopal,kind=8),real(ufsipal,kind=8),real(vfsipal,kind=8),
     2 real(ROFOPAL,kind=8),
     + real(RIVOGRD,kind=8),
     3 real(GTPAT(:,IOWAT),kind=8),real(SICPAK,kind=8),
     + real(SICNPAK,kind=8),real(SNOPAT(:,IOSIC),kind=8),
     + real(OFSGPAL,kind=8),
     4 real(FSGOPAL,kind=8),real(FSGIPAL,kind=8),real(PMSLPAL,kind=8),
     + real(SWAPAL,kind=8),real(XSRFPAL,kind=8),real(SLIMPAL,kind=8),
     X real(SLIMPlw,kind=8),real(SLIMPsh,kind=8),real(SLIMPlh,kind=8),
     + real(GTPAX(:,IOSIC),kind=8),
     5 real(HSEAPAL,kind=8),real(BEGOPAL,kind=8),real(BEGIPAL,kind=8),
     + real(RAINSPAL,kind=8),real(SNOWSPAL,kind=8),real(BWGOPAL,kind=8),
     + real(BWGIPAL,kind=8),
     6 int(NTRAC,kind=8),int(IJPAK,kind=8),
     + int(LON1,kind=8),int(ILAT,kind=8),int(nlat,kind=8),mynode,
     7 int(LUIA,kind=8),int(KHEM,kind=8),int(NPGG,kind=8),
     + int(K,kind=8),int(NGLL,kind=8),int(ICO2,kind=8))
#else
      CALL COUPLER_OUT(
     1 UFSPAL,VFSPAL,ufsopal,vfsopal,ufsipal,vfsipal,
     2 ROFOPAL,RIVOGRD,
     3 GTPAT(1,IOWAT),SICPAK,SICNPAK,SNOPAT(1,IOSIC),OFSGPAL,
     4 FSGOPAL,FSGIPAL,PMSLPAL,SWAPAL,XSRFPAL,SLIMPAL,
     X SLIMPlw,SLIMPsh,SLIMPlh,GTPAX(1,IOSIC),
     5 HSEAPAL,BEGOPAL,BEGIPAL,RAINSPAL,SNOWSPAL,BWGOPAL,BWGIPAL,
     6 NTRAC,IJPAK,LON1,ILAT,nlat,mynode,
     7 LUIA,KHEM,NPGG,K,NGLL,ICO2)
#endif
      CALL CPU_TIME(SECM4)
      IF(MYNODE.EQ.0)THEN
        WRITE(6,6014) KOUNT,(SECM4-SECM3)*1000
      ENDIF

      KSTARTC = KSTARTC + KSTEPS
      KTOTAL  = KTOTAL  + KSTEPS
C
      IF (KSTARTC .NE. KFINAL) THEN
         ! KSTARTC = KFINAL occurs at the end of a coupled loop, so we want to
         ! preserve the KTOTAL and KSTEPS; the next loop should exit this module
         IF (KTOTAL .GT. KFINAL) THEN
            ! KFINAL is not an even multiple of KSTEPS
            KTOTAL = KFINAL
            KSTEPS = KTOTAL - KSTART
         END IF
      ELSE
         ! KSTARTC = KFINAL  therefore we are at month end
         LAST_LOOP = .TRUE.
      END IF

      IF (MYNODE == 0) THEN
C
C       * SEND TIME INFO BACK TO COUPLER AT THE END OF THE LOOP.
C
        MSG(1) = IDAY
        MSG(2) = NDAYS
        MSG(3) = MONTH
        IF (LAST_LOOP) MSG(4) = nc4to8("DONE")
        MSG(5) = KSTARTC
        MSG(6) = nint(DELT)
        MSG(7) = KOUNT
        CALL SETLAB(JBUF,nc4to8("DATA"),1,nc4to8(" MSG"),1,8,1,0,1)
#ifdef use_cancpl
        call send_data_rec(msg, cpl_master, "MSG")
#else
        call Send_fld (MSG, JBUF, coupler, d_msg)
#endif
      ENDIF
#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_wcoup   = timer(date_time)
        wc_wcoup   = wc_wcoup + (w2_wcoup - w1_wcoup)
      endif
#endif

      END DO ! ICOUNT
 999  CONTINUE
#endif

C     * READ-BACK X'(T) INTO ARRAYS X BEFORE WRITING RESTART FILE.

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w1_wrstart = timer(date_time)
      endif
#endif

      CALL SPTEMP(-1,P, C, T, ES, PS, TRAC,
     1            PMB,CMB,TMB,ESMB,PSMB,TRACMB,
     2               ITRSPEC,NTRSPEC,ILEV,LEVSPEC,LA)
C
#if defined (agcm_ctem)
C
C     * WRITE OUT CTEM RESTART.
C
      CALL RESTART_CTEM(-1, NUTS,
     1                  LCT, LGT, LCTEM, LCTG, LCTEMG,
     2                  LEV, IBUF, IDAT, IYMD, KHEM, GLL)
#endif

C     * RESTART DATA IS SAVED ON FILE NURS BEFORE ENDING JOB.

      CALL RSTARTH(
     1       -1,   NUSP,
     2       LC,     LG,     LO,    LF, LAIR,    LS,    LH,  LX,
     3      LSW,    LLW,    LCT,    LGT,  LCTEM,   LSWT,   LLWT,  LTKET,
     4      LSA,    LEV,   IBUF,   IDAT,  IJPAK,
     5    KOUNT,  LRLMT,   KHEM,     SG,     SH,
     6     DELT,   IDAY,   LDAY,   MDAY,  MDAYT,  NDAYS,  NSECS,  AVGPS,
     7      LAY, ICOORD,  PTOIT,  MOIST, ITRVAR,
     8    INDXA,
     9   INDXNA, TRACNA(1,INP), TRACNA(1,INM),
     A   ITRLVS, ITRLVF, IVTAU,
     B        P,      C,      T,     ES,
     C       PM,     CM,     TM,    ESM,
     D       PS,    PSM,   PHIS,   TRAC,   TRACM,
     E      GLL,LSRTOTAL,
     F  XSRCRAT,XSRCRM1,    XPP,    XP0,    XPM, TFICXM,
     G    XSRC0,  XSRCM,  XSCL0,  XSCLM,   TMIN,   XREF, XPOW, XMIN)

      open(newunit=chksum_file_unit, file='agcm.final.state')
      call checksum_dynamic_state(P, C, T, ES, PS,
     1                            out_unit = chksum_file_unit)
      close(chksum_file_unit)

#if defined timers
      if (mynode == 0) then
        call date_and_time (big_ben(1),big_ben(2),big_ben(3),date_time)
        w2_wrstart = timer(date_time)
        w2_agcm    = w2_wrstart
        wc_wrstart = w2_wrstart - w1_wrstart
        wc_agcm    = w2_agcm    - w1_agcm
      endif
c
c     * print out timings.
c
      if (mynode == 0)   then
       write(6,'(1x,''Wall Time in total AGCM timeloop:'',f7.1)')
     &                     wc_agcm
       write(6,'(1x,''Wall Time in AGCM energetics:    '',f7.1)')
     &                     wc_savener
       write(6,'(1x,''Wall Time in AGCM saveinp:       '',f7.1)')
     &                     wc_saveinp
       write(6,'(1x,''Wall Time in AGCM saveacc:       '',f7.1)')
     &                     wc_saveacc
       write(6,'(1x,''Wall Time in AGCM restart read:  '',f7.1)')
     &                     wc_rrstart
       write(6,'(1x,''Wall Time in AGCM restart write: '',f7.1)')
     &                     wc_wrstart
       write(6,'(1x,''Wall Time in AGCM coupler read:  '',f7.1)')
     &                     wc_rcoup
       write(6,'(1x,''Wall Time in AGCM coupler write: '',f7.1)')
     &                     wc_wcoup
       print *, '0In the following node-specific output, the order is:'
       print *, '0wc_legfd, wc_specfxd, wc_cored, wc_specbxd, wc_legbd,
     &wc_legfp, wc_specfxp, wc_corep, wc_specbxp, wc_legbp, wc_bndforc,
     &wc_linspec, wc_postlin, wc_postdyn, wc_postphs'
      endif
c
c     * redefine pst_phs to remove contribution from energetics.
c
      wc_postphs = wc_postphs - wc_savener
c
      write(6,'(1x,''mynode,Wall Time:'',i3,15f7.1)') mynode,
     &        wc_legfd,  wc_specfxd,wc_cored,  wc_specbxd,wc_legbd,
     &        wc_legfp,  wc_specfxp,wc_corep,  wc_specbxp,wc_legbp,
     &        wc_bndforc,wc_linspec,wc_postlin,wc_postdyn,wc_postphs
#endif
#ifdef with_COUPLED_
        IF(MYNODE.EQ.0)                         THEN
C
C         * SET THE SWITCH 'G0' IN THE FILE 'Switches' USED TO INDICATE
C         * SUCCESSFUL COMPLETION OF MODEL RUN (USED AT THE SCRIPT LEVEL)
C         * AND CLOSE OUTPUT FILES.
C
          WRITE(6,6008)
 6008     FORMAT('0*** GCM RUN HAS COMPLETED SUCCESSFULLY ***')
          CALL OFAPPND(98,'Switches','FORMATTED',IOS)
          WRITE(98,9000) 'g0 0'
 9000     FORMAT(A4)
          CLOSE (98)
          CLOSE (NUPR)
          CLOSE (NUTD)
          CLOSE (NUINV)
          CLOSE (NUTM)
          CLOSE (NU3HR)
          CLOSE (NUSITE)
        ENDIF
#endif
      CALL XIT ('GCM', 0)
C-----------------------------------------------------------------------

 6005 FORMAT ('NTRAC,NTRACA = ',2I5)
 6010 FORMAT(' ---KOUNT =',I9,' START->COUPLER_IN  SEC= ',F12.4)
 6011 FORMAT(' ---KOUNT =',I9,' COUPLER_OUT->IN   MSEC= ',F12.4)
 6012 FORMAT(' ---KOUNT =',I9,' IN COUPLER_IN     MSEC= ',F12.4)
 6013 FORMAT(' ---KOUNT =',I9,' COUPLER_IN->OUT   MSEC= ',F12.4)
 6014 FORMAT(' ---KOUNT =',I9,' IN COUPLER_OUT    MSEC= ',F12.4)
 6015 FORMAT (' LA,LR,LM,KTR,LRLMT=',5I6)
 6020 FORMAT (' TIM.FILT.(Z,D,T,PS,ES,X)=',1P,6E12.3)
 6021 FORMAT (' HOR.DIFU.(Z,D,T,ES,X)=',1P,5E12.3,' S CRIT=',E12.3)
 6026 FORMAT (' ',60X,A4,I10,2X,A4,5I6)
C
      END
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
