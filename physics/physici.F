#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE PHYSICI(JLAT,
     1      QG,     TG,     XG,     UG,     VG, PRESSG, WG,
     2   QOROW,  XOROW,
     3     QTG,    TTG,    XTG,    UTG,    VTG,
     4     SGJ,    SHJ,   SGBJ,   SHTJ,   DSGJ,   DSHJ,
     5    RADJ,   AREAROW,  ILSL,     JL,DLONROW,
     6 ENVELOP,   IGWD, GSPONG,GNOGWDS,GNOGWDH,GNOGWDM,  NCDIM,  NADIM,
     7  NAZMTH,   NHAR,
     8    DELT,  DTADV,   IDAY,   LDAY,   MDAY,  MDAYT,   INCD,
     9    LMAM,   LCSW,   LCLW, LSCOSP,
     A    ICSW,   ISGG,  ISBEG,  ISRAD,  ISMON,   ISHF,   IEXPLVOL,
     +    IVTAU,
     A    KSTART,  KOUNT,    GMT,  MOIST,
     C     LEV,    IL1,    IL2,
     D   ITRAC,ITRAFLX,
     E  ITRADV, ITRPHS, ITRLVS, ITRLVF, ITRWET, ITRCCH, ITRDRY,
     E  IAIND,NTRACP,ITRSRF,CONTRAC,MW,TMIN, physici_entry_checkpoint,
     &  physici_exit_checkpoint)
C
C     * Nov 13/2020 - C. McL.     - Add nonoro GWD fields (FTNE, FTNW, FTNY, TDNX, TDNY, RHOG)
C     * Aug 27/2020 - M. Lazare   Implementation of TKE:
C     *                           - "ibfb" switches common blocks passed in and consistency
C     *                             checks applied.
C     *                           - ITKE integer switch passed explicitly to COND11 and used
C     *                             to determine what routine to call for vertical diffusion.
C     *                             NOTE: switch via common block passed down to DRCOEF.
C     * Jul 16/2020 - M. Lazare   - Modify conv17 call to support proper staggering
C     * Jan 24/2020 - S. Kharin   - Fix array bounds in UROW and VROW as (IL1:IL2,1:ILEV)
C     * Mar 14/2019 - J. Cole     - Add Ghan radiative forcing
C     * Feb 01/2019 - V. Arora    - Treat radiatively and biogechemically coupled
C                                   simulations properly through decoupled_rad_co2
C                                   and decoupled_bgc_co2 cpp switches
C     * Nov 28/2018 - M.Lazare.   - Only inject XSFXROW for CO2 if NOT specified_co2.
C     * Nov 05/2018 - M.Lazare.   - Comment out abort for PHYSICI, -40 crash.
C     * Nov 03/2018 - M.Lazare.   - Pass in new GSNOROW to SFCPROC2 and accumulate new FNLAROW.
C     *                           - Define SAVE3HR and calculate new 3HR save fields.
C     *                           - Pass in SAVE3HR to SFCPROC2 and pass out new ROF3HROL,PCPN3HROW.
C     * Nov 01/2018 - M.Lazare.   - Add lower bound of zero to RAINLS like other pcp-like fields.
C     * Oct 22/2018 - M.Lazare.   - Work arrays {UFROW,VFROW} added and passed into GWD
C     *                             routine so that EVD/sponge tendencies are calculated
C     *                             properly (bugfix which is bit-for-bit otherwise).
C     * Oct 01/2018 - S.Kharin    - Add XTVIROS for sampled burdens. Add CO2 correction.
C     * Aug 23/2018 - Vivek Arora - Remove passing of of PFHC and PEXF to SFCPROC2
C     * Aug 14/2018 - M.Lazare.   - Remove GTROL.
C     * Aug 13/2018 - M.Lazare.   - Remove IOCEAN and ICEMOD.
C     *                           - Removes {GT,SIC,SICN}ROM and {SIC,SICN}ROL.
C     * Aug 11/2018 - M.Lazare.     MASKROW -> FLNDROW in calls to COSP and PAMDRIV.
C     * Aug 01/2018 - M.Lazare.     Remove unused RESROW.
C     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
C     * Jul 29/2018 - M.Lazare.     Remove " #if ndef transient_ozone_concentrations"
C     *                             sections.
C     * Jul 27/2018 - M.Lazare.   - "qprsc" -> "qprhsc" in one place (bugfix) for FIZ.
C     *                           - Modify printout for PHYSICI,-40 crash to provide more
C     *                             debugging information.
C     * Apr 26/2018 - J. Cole     - Remove calculation of CLWT,CICT, CLDT by clouds18
C     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to
C     *                             PAL/ROL.
C     * Feb 27/2018 - M.Lazare.   - NUPS removed.
C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
C     *                             PAL/ROL.
C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
C     * Feb 24/2018 - M.Lazare.    - Add {UTENDCV,VTENDCV} work fields, initialize
C     *                              to zero at start of routine next to
C     *                              {UTENDGW,VTENDGW}, pass to convection instead
C     *                              of {UTENDGW,VTENDGW} and additionally pass into
C     *                              vertical diffusion.
C     * Feb 18/2018 - M.Lazare.    - Revised (two) calls to ozone routine OZON15.
C     * Feb 06/2018 - M.Lazare.    - Revised call to revised GWD routine.
C     * Nov 01/2017 - J. Cole.     - Add code to support CMIP6 stratospheric
C     *                              aerosols.
C     * Aug 12/2017 - M.Lazare.    - Pass new FNROT to SFCPROC2.
C     *                            - Add lakes stuff.
C     *                            - Modification to ice fraction
C     *                              passed to DRYDEP6.
C     *                            - Calculation of FWATROW modified
C     *                              to account for lakes.
C     * Aug 07/2017 - M.Lazare.    New Git verison.
C     * Feb 14/2015 - M.Lazare/    New version for gcm18:
C     *               K.Vonsalzen/ - Uses new PSIZES_18 and calls revised
C     *               J.Cole.        SFCPROC2 and new INSEMI3,COND11,
C     *                              CONV17,RADDRIV10,GWDFL17,DRYDEP6,
C     *                              VRTDF21,COMROW12.
C     *                            - ICO2 always part of ITRIND.
C     *                            - Dry convective adjustment (CONVEC14)
C     *                              is removed.
C     *                            - IDEB is now made threadprivate.
C     *                            - GCROW is removed (for fractional
C     *                              tiles); it is replaced by MASKROW
C     *                              if necessary, otherwise FLNDROW.
C     *                              Part of this involves replacing calls
C     *                              to the interpolation routine INTGTIO2
C     *                              by a new INTFLD  which doesn't use
C     *                              GCROW, as well as no PRNTROW of GCROW.
C     *                            - Some code is added for possible
C     *                              use with a staggered version (not
C     *                              currently active), including a call
C     *                              to a new routine TQGCAL.
C     *                            - Abort at start of routine if any
C     *                              of incoming {SICN,SIC,SNO} are
C     *                              negative.
C     *                            - "1:ILG" is replaced by "IL1:IL2"
C     *                              in 2 places to avoid possible
C     *                              memory fault where indices
C     *                              outside physical range of longitude
C     *                              may not have defined values.
C     *                            - Add code to support fractional
C     *                              land/water/ice.
C     *                            - Remove unnecesary call to old GWD
C     *                              routine GWDFL10D.
C     *                            - Calculation of new diagnostic fields
C     *                              {RAINSROL,SNOWSROL}.
C     *                            - CUSCPLA is changed to 0.90 for
C     *                              non-CTEM and is now the same value
C     *                              for both CTEM and CLASS.
C     *                            - Significant changes to call to
C     *                              PAMDRIV and add call to new PAMDIAG,
C     *                              for PLA.
C     *                            - Add LLIDARTEMP to LVCOSP common block.
C     *                            - Pass new {BEGIROL,BEGOROL,OBEGROL,
C     *                              HFLIROL,BWGOROL,OBWGROL} to SFCPROC2.
C     *                            - RAINLS and SNOW coming out of COND11
C     *                              are now in proper MKS units, so
C     *                              no conversion required.
C     * Nov 16/2013 - K.Vonsalzen/ Previous version physich for gcm17:
C     *               J.Cole.      - Fix missing arguments to diagnostic
C     *                              call to raddriv for radiative
C     *                              forcing and declare them.
C     *                              The big ones are the band-by-band
C     *                              solar results.
C     *                            - Remove the update of AERIN for
C     *                              diagnostic radiative forcing
C     *                              calculations for PLA.
C     *                            - "Use" the CUSCPLA paramater from
C     *                              DUPARM1 to declare it and add
C     *                              code to set the value depending
C     *                              on the CTEM switch.
C     * Jul 31/2013 - K.Vonsalzen. Changes for PLA (cosmetic otherwise):
C     *                            - Define, initialize and pass in
C     *                              internal work array ZFSH to PAMDRIV,
C     *                              along with PRESSG, in conjunction
C     *                              with changes made to that routine.
C     *                            - Add debug "hooks" (jlatt,kountt).
C     * Jul 15/2013 - M.Lazare/    New version for gcm17:
C     *               K.Vonsalzen/ - Revised calls to new subroutines and
C     *               J.Cole/        common decks and modules.
C     *               M.Namazi/    - Implementation of
C     *               J.Li.          "specified_anncycle_co2_lowlev"
C     *                              cpp option.
C     *                            - Set integer switch to be passed
C     *                              to correlated-k in conjunction
C     *                              with MAM cpp switch, so that
C     *                              single {HRS,HRL} arrays are
C     *                              calculated as usual for non-MAM,
C     *                              rather than summing individual
C     *                              gas contributions.
C     *                            - Use a broader temperature range
C     *                              {120,360} for radiation without aborting.
C     *                            - Additional microsphysics diagnostic
C     *                              output.
C     *                            - Implement PAM capability via cpp switch.
C     *                            - Calls CLASS_v3.6 (sfcproc) instead
C     *                              of CLASS_v2.7 (class16). Rain and snow
C     *                              falls are passed in separately rather
C     *                              than total precipitation.
C     *                            - Implement extensive code
C     *                              changes to support new
C     *                              "isnoalb" cpp option.
C     * OCT 02/2012 - M.LAZARE.    - Cosmetic correction to call ghg_scenario2.
C     * MAY 09/2012 - M.LAZARE/    Previous version physicg for gcm16:
C     *               K.VONSALZEN/ - Calls to new subroutines.
C     *               L.SOLHEIM/   - Yiran/Knut's new dust code
C     *               J.COLE/        including extra diagnostic fields
C     *               J.LI/          controlled by "aodpth" and
C     *               D.PLUMMER/     "xtradust" cpp directives, as
C     *               V.FORMICHEV/   well as associated radiative
C     *               Y.PENG.        cloud forcing specified by "AERORF".
C     *                            - Update TFROW whenever THROW is
C     *                              modified, for consistency.
C     *                            - Bugfix in calculation of CTEM
C     *                              accumulation over coupling
C     *                              frequency for THLIQCROL,THICECROL
C     *                              (IGND->K).
C     *                            - Change permitted temperature range
C     *                              in abort condition just before
C     *                              call to radiation, in order to
C     *                              allow MAM typical temperatures
C     *                              as well.
C     *                            - Modify calls to new RADDRIV8 for
C     *                              radiative forcing and McICA.
C     *                            - Revised methane proxy from ECMWF,
C     *                              including parameterization for
C     *                              middle atmosphere.
C     *                            - Support IOZTYP=5 (hybrid mix of
C     *                              Randel and CMAM, from Dave P).
C     *                            - Integration of MAM radiation
C     *                              (from Victor/Jiangnan) with
C     *                              correlated-K, including new
C     *                              output fields {FSAN,FLAN} for
C     *                              non-LTE absorbed radiative fluxes.
C     *                            - {FSR,FSRC,OLR,OLRC} replaces
C     *                              {FSA,FLA,FSTC,FLTC} and add FLAM,
C     *                              the l/w counterpart of FSAM.
C     *                            - Revised random number generator
C     *                              where the seeding is done in the
C     *                              GCM driver and passed in
C     *                              (ISEEDPAK/ISEEDROW).
C     * JUN 03/2010 - M.LAZARE/    PREVIOUS VERSION PHYSICFI FOR GCM15I:
C     *               K.VONSALZEN/ - NEW CALLS TO CHANGED SUBROUTINES.
C     *               L.SOLHEIM/   - MODIFICATIONS FOR PROPER
C     *               J.COLE/        CALCULATION OF DIAGNOSTIC "FSO",
C     *               J.LI.          INCLUDING CHANGES TO RADIATION.
C     *                            - IMPLEMENT COSP SIMULATOR AND
C     *                              INTEGRATE WITH MCICA (USING CPP
C     *                              DIRECTIVES).
C     *                            - CALCULATIONS FOR NEW DIAGNOSTIC
C     *                              FIELDS: SWX,SWXU,SWXV,SWA,PMSL,
C     *                              SRH,SRHN,SRHX,FSSC,FSDC,OMET
C     *                              AND REMOVE SWMX.
C     *                            - BUGFIX FOR TIME INTERPOLATION
C     *                              OF EXPLOSIVE VOLCANIC OPTICAL
C     *                              DEPTH (VTAU) AND TROPOPAUSE HEIGHT
C     *                              (TROP) IN CALLS TO INTGTIO2, TO
C     *                              USE "MDAYT" INSTEAD OF "MDAY".
C     *                            - ADD CODE FOR CARBON CYCLE, INCLUDING
C     *                              ICO2 FOR CARBON TRACER, SUPPORT FOR
C     *                              "SPECIFIED_CO2" AND "DECOUPLED_RAD_CO2"
C     *                              OPTIONS.
C     *                            - ADD CODE FOR CTEM UNDER CONTROL OF
C     *                              CPP DIRECTIVE, WHICH TRANSLATES INTO
C     *                              INTEGER CONTROL VARIABLE "ICTEMMOD"
C     *                              (=0/1 FOR OFF/ON).
C     *                            - ADD CALCULATION OF ADDITIONAL OTHER
C     *                              FIELDS PASSED TO COUPLER: OFSG,PMSL.
C     *                            - MAJOR OVERHAUL OF AEROSOL EMISSIONS
C     *                              BY KNUT, INCLUDING NEW INPUT ARRAYS,
C     *                              THE USE OF A GENERAL "XEMIS" PHYSICS
C     *                              WORK ARRAY FOR ACCUMULATING EMISSIONS,
C     *                              COMPARTEMENTALIZING THE {READ, TIME
C     *                              INTERPOLATION, AND THE INSERTION IN
C     *                              THE VERTICAL} INTO 3 SEPARATE CALLED
C     *                              COMDECKS ({GETEMI,INTEMI,INSEMI},
C     *                              RESPECTIVELY).
C     *                            - DEFINE AN INTERNAL PHYSICS 3D WORK
C     *                              ARRAY (CO2CHM) WHICH IS PASSED TO
C     *                              CONVECTION INSTEAD OF CO2_PPM WHICH
C     *                              WAS PROMOTED TO A 3D ARRAY INSIDE
C     *                              THE CONVECTION. THIS HANDLES ALL
C     *                              CASES INCLUDING THE ONE WHICH
C     *                              WAS INCONSISTENT BEFORE, IE THE
C     *                              "FREE-CO2" OPTION.
C     *                            - NEW CODE TO HANDLE TRANSIENT OZONE
C     *                              FOR BOTH RADIATION ("OZPHS") AND
C     *                              CHEMISTRY ("OZCHM"), THROUGH CALLS
C     *                              TO NEW SUBROUTINE "INTRANOZ". ALSO,
C     *                              MODIFICATIONS WERE DONE TO SUPPORT
C     *                              THE RANDEL OZONE OPTION (IOZTYP=4).
C     *                            - USES NEW PSIZES_15I MODULE.
C     *                            - UPDATE DIRECTIVES TURNED INTO
C     *                              CPP DIRECTIVES.
C     *                            - ILEVP1 -> ILEV+1 IN 2 ARRAY DIMENSIONS.
C     *                            - REMOVE "SAVE" ATTRIBUTES AND
C     *                              "THREADPRIVATE" ASSOCIATIONS FOR
C     *                              SEVERAL WORK ARRAYS IN "RADFORCE"
C     *                              CPP SECTION, AS WELL AS FOR "CO2CHM"
C     *                              AND THE GHG ROW/ROX WORK ARRAYS,
C     *                              SO THAT WILL COMPILE IN RPN
C     *                              ENVIRONMENT AS WELL (WHERE "ILG"
C     *                              AND "ILEV" ARE NOT PARAMETERS.
C     * FEB 24/2009 - M.LAZARE/    PREVIOUS VERSION PHYSICFH FOR GCM15H:
C     *               K.VONSALZEN/ - NEW DIAGNOSTIC CALCULATION OF
C     *               L.SOLHEIM/     CLOUD AMOUNT WITH OPTICAL DEPTH
C     *               J.COLE/        CUTOFF ADDED (CLDO).
C     *               J.LI.        - SUPPORT FOR SURFACE EMISSIVITY
C     *                              <1 ADDED OVER OCEANS.
C     *                            - SET MINIMUM CLOUD WATER CONTENT
C     *                              (CLDWATMIN) TO ZERO.
C     *                            - INITALIZE IN-CLOUD AND CLEAR-SKY
C     *                              TRACER MIXING RATIOS USING THE
C     *                              RATIO OF IN-CLOUD OVER CLEAR-SKY
C     *                              FROM THE PREVIOUS TIME STEP.
C     *                              THIS NEW FIELD IS SFRCROL.
C     *                            - REMOVE IMPOSITION OF CLOUD BLOCK
C     *                              MINIMUM OF "ANU", IE THE
C     *                              INHOMOGENEITY, FOR MCICA.
C     *                            - SUPPORT FOR 3-D GHG ADDED, STORED
C     *                              IN INTERNAL WORK ARRAYS ENDING
C     *                              IN "ROX".
C     *                            - SOLAR VARIABILITY INFORMATION
C     *                              (IN "SOLV") PASSED TO RADIATION
C     *                              COMING OUT OF "SOLVAR2" MODULE.
C     *                              THIS IS OK EVEN WHEN RUNNING
C     *                              WITHOUT SOLAR VARIABILITY.
C     *                            - EXPLOSIVE VOLCANOES OPTION,
C     *                              INCLUDING INTEGER SWITCH "IEXPLVOL"
C     *                              AND NEW FIELDS "VTAU" AND "TROP"
C     *                              WHICH ARE PASSED TO RADIATION.
C     *                            - TRANSIENT AND NATURAL EMISSIONS
C     *                              ARE SEPARATED IN THEIR OWN
C     *                              NEW EMISSION PRODUCTION AND
C     *                              INTERPOLATION ROUTINES. THE
C     *                              TRANSIENT EMISSIONS ARE CONTROLLED BY
C     *                              THE UPDATE DIRECTIVE "%DF HISTEMI".
C     *                            - CALLS NEW SUBROUTINES, MODULES AND
C     *                              COMDECKS.
C     * APR 22/2008 - M.LAZARE/    PREVIOUS VERSION PHYSICFG FOR GCM15G:
C     *               K.VONSALZEN/ - MOVE WORK ARRAYS FOR TPHRSC, ETC.
C     *               L.SOLHEIM/     OPTIONS HERE FROM COMROW9F.
C     *               J.COLE/      - COSMETIC MODIFICATIONS TO INCLUDE
C     *               J.LI.          RADIATIVE FORCING CALCULATIONS:
C     *                              DO EXTRA RADIATION CALCULATIONS TO
C     *                              DETERMINE THE LW/SW CLEAR/ALL SKY
C     *                              RADIATIVE FLUXES ASSOCIATED WITH A
C     *                              SPECIFIED PERTURBATION, HOLDING ALL
C     *                              OTHER VARIABLES AS THEY WERE IN
C     *                              THE FIRST RADIATION CALCULATION.
C     *                              UNDER CONTROL OF "%DF RADFORCE",
C     *                              A NEW MODULE "RAD_FORCE" IS "USED"
C     *                              AND A THREADCOPY OF RADCON (RADCON_T)
C     *                              IS USED TO HOLD THE "NRF" DIFFERENT
C     *                              CONCENTRATIONS WHILE KEEPING THE
C     *                              BASIC VALUES IN RADCON ARE UNCHANGED.
C     *                            - IMPLEMENT CHANGES FOR MCICA AND
C     *                              ISCCP SIMULATOR.
C     *                            - AN ADVECTIVE TIMESTEP ("DTADV") IS
C     *                              NOW PASSED INTO PHYSICS IN ADDITION
C     *                              TO THE ACTUAL TIMESTEP ("DELT").
C     *                              FOR THE SPECTRAL AGCM, DTADV=2.*DELT,
C     *                              BUT DTADV=DELT FOR GEMCLIM. IN THIS
C     *                              WAY, THE PHYSICS WORKS UNDER BOTH
C     *                              CASES AND ALL CODE INVOLVING "DELT"
C     *                              HAS BEEN MODIFIED ACCORDINGLY
C     *                              INCLUDING THE CALLED SUBROUTINES.
C     *                            - ALL CODE INVOLVING HYBRID MOISTURE/
C     *                              TRACERS AND ASSOCIATED CONSERVATION
C     *                              HAS BEEN MOVED TO CORE15PG FOR
C     *                              PHYSICS PLUG-COMPATABILITY WITH
C     *                              GEMCLIM.
C     *                            - CLWT AND CICT ARE NOW ACCUMULATED
C     *                              INSTEAD OF SAMPLED, USING NEW
C     *                              INSTANTANEOUS ARRAYS CLWTROL AND
C     *                              CICTROL.
C     *                            - USE OF NEW AEROCOMM EMISSIONS.
C     *                            - "LON" IS NOW REMOVED, TO ENABLE
C     *                              GENERAL DOMAIN DECOMPOSITION.
C     *                            - CLOUD INHOMOGENEITY FACTOR (ANU)
C     *                              NOW CALCULATED HERE IN A NEW
C     *                              ROUTINE CALCANU AND PASSED INTO THE
C     *                              RADIATION, CONSISTENT WITH CLOUD
C     *                              PROPERTIES AND ISCCP SIMULATOR.
C     *                            - WORK ARRAY ZSPD IS NOW ONLY
C     *                              CALCULATED ONCE AT THE BEGINNING
C     *                              OF THE PHYSICS AND THIS IS USED
C     *                              TO CALCULATE SURFACE EMISSIVITY
C     *                              (ONLY NON-UNITY OVER OPEN WATER)
C     *                              PASSED INTO CLASS AND THE RADIATION.
C     *                            - NEW LAYER THICKNESS ARRAY DZ
C     *                              CALCULATED ONCE AND USED REPEATEDLY,
C     *                              FOR INSTANCE SIMPLIFYING THE PBL
C     *                              HEIGHT CALCULATION.
C     *                            - CONSISTENT MIXING LENGTH USING NEW
C     *                              FIELDS ALMCROW AND ALMXROW.
C     *                            - OZONE IS INTERPOLATED BETWEEN MID-
C     *                              MONTH VALUES (WITH "OZINT3") BASED
C     *                              ON MDAY INSTEAD OF BEGINNING-OF-MONTH
C     *                              BASED ON LDAY.
C     *                            - GUSTINESS NOW INCLUDED IN "ZSPD"
C     *                              WHICH IS USED DIRECTLY (INSTEAD OF
C     *                              PASSING GUSTROL AND ZSPD SEPARATELY)
C     *                              IN THE SURFACE EMISSIVITY CALCULATION
C     *                              AND IN MODIFIED ROUTINES: CLASS15G,
C     *                              XTEMISS5, VRTDF16. THUS THE INTERNAL
C     *                              WORK ARRAY GUSTROL IS NO LONGER
C     *                              NEEDED AND HAS BEEN REMOVED.
C     *                            - MANY CHANGES TO MANY CALLED ROUTINES.
C     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,
C     *                              EBC,EOC,EOCF,ESO2,EVOL,HVOL.
C     * JAN 11/2007 - K.VONSALZEN/PREVIOUS VERSION PHYSICFF FOR GCM15F:
C     *               J.COLE/     - ISCCP SIMULATOR CODE ADDED FROM
C     *               M.LAZARE.     JASON. THIS INCLUDES PROMOTING
C     *                             ANU, RADEQVW AND RADEQVI TO PHYSICS
C     *                             WORK ARRAYS.
C     *                           - NEW SUB-GRID SCALE CLOUD FORMULATION
C     *                             FOR CLOUD INHOMOGENEITY IMPLEMENTED.
C     *                             THE CALL TO CTPMIX4 IS REMOVED (AS
C     *                             IS THE RESULTING ARRAY BUOY);
C     *                             INSTEAD THE NEW PHYSICS WORK ARRAY
C     *                             QCWVAR IS PASSED OUT OF THE
C     *                             RADIATION AND USED IN ALL ROUTINES
C     *                             THAT CALL "STATCLD3".
C     * DEC 22/2006 - K.VONSALZEN.- XSRF DEFINITION NOW KG/M3 INSTEAD
C     *                             OF MMR, FOR BETTER COMPARISON WITH
C     *                             OBS.
C     * NOV 26/2006 - M.LAZARE.   - {HRSM,HRLM} REMOVED AND REPLACED
C     *                             BY {HRSROW,HRLROW}, SINCE THE
C     *                             BOUNDING FOR POSITIVE-DEFINITNESS
C     *                             IS NOW DONE AT EACH SUB-BAND LEVEL.
C     *                           - FIX-UP BUDGETS FOR "XTRALS" BY
C     *                             ADDING CALCULATIONS IN VRTDF15,
C     *                             WHICH REQUIRES ADDITIONAL WORK
C     *                             ARRAYS "XLWROL" AND "XICROL".
C     *                           - CALCULATE ADDITIONAL DIAGNOSTIC
C     *                             FIELDS "SMC" AND "DMC" WHICH
C     *                             REPRESENT THE ACCUMULATED SHALLOW
C     *                             AND DEEP MASS FLUX IN KG/M2-S,
C     *                             RESPECTIVELY.
C     * NOV 25/2006 - M.LAZARE.   - RKMIN,RKQMIN,XFSROW NO LONGER
C     *                             PASSED OUT OF VRTDF15.
C     *                           - ZDEP NOW AN INTERNAL WORK ARRAY
C     *                             FOR XTCHEMIE2.
C     * SEP 18/2006 - M.LAZARE.   - Declaration of workspace for BUOY
C     *                             moved here from comrow9f (this is
C     *                             where it should be!).
C     *                           - New internal work array, TTGTRAC,
C     *                             added and passed to tracer call to
C     *                             tendcl6 instead of UNOTND, because
C     *                             must be native real and not real*8.
C     *                           - the strategy for momentum has been
C     *                             changed to become more user-friendly
C     *                             and support the 32-bit physics
C     *                             interface for passed variables.
C     *                             {UG,VG} are immediately stored into
C     *                             {UROW,VROW} in the physics driver upon
C     *                             entry and thereafter only used in the
C     *                             heat dissipation term at the end;
C     *                             it is {UROW,VROW} which gets passed to
C     *                             various subroutines. Also, we
C     *                             explicitly initialize {UTENDGW,VTENDGW}
C     *                             to zero at the beginning of physics,
C     *                             rather than in the gwd routines. Towards
C     *                             the end of the physics, {UTG,VTG} are
C     *                             no longer defined in the vertical
C     *                             diffusion; instead {UTENDGW,VTENDGW}
C     *                             are updated in the routine and then
C     *                             passed out to the physics driver,
C     *                             where they are stored back into the
C     *                             native 32-bit tendencies (UTG,VTG}
C     *                             which are then passed out of the
C     *                             physics.
C     *                           - COSJ and SINJ no longer passed in
C     *                             and used. Instead, they are replaced
C     *                             by COS(RADJ) and SIN(RADJ).
C     *                             RADJ passed to GWDSAT2 instead of
C     *                             SINJ and unused COSJ in GWWDFL14
C     *                             removed.
C     *                           - use variables instead of constants
c     *                             in intrinsics such as "max" or
c     *                             "min".
C     *                           - calls revised DRYDEP2.
C     *                           - AH,BH removed throughout due to
C     *                             not being used in HSCAL6/TENDCL6.
C     *                           - COSD,SINSD no longer passed in
C     *                             subroutine call, now in ECCENT common
C     *                             block.
C     *                           - unused common block "EPSICE" removed.
C     *                           - unused QREFL,QREFU,XSCL0,XSRC0 not
C     *                             passed.
C     *                           - calling sequence reorganized for
C     *                             clarity.
C     *                           - IOCEAN,ICEMOD,ITRAC passed in call
C     *                             and "IOPTION" common block removed.
C     *                           - ICSW,ISGG,ISBEG,ISRAD,ISMON,ISHF,JLATPR
C     *                             passed through call and "INTVLS",
C     *                             "HFSAVE" common blocks removed.
C     *                           - "MOIST" passed through call and
C     *                             "SIZES" common block removed.
C     *                           - DELT,IDAY,LDAY,MDAY,MDAYT,INCD passed
C     *                             through call and "TIMES" common block
C     *                             removed.
C     *                           - Cleanup of mam radiation: everything
c     *                             hidden in new subroutine "MAMRAD_INIT"
c     *                             and all referenced common blocks
C     *                             (RADCONS,RADSIZE,MESH,THERDAT,THERSH,
C     *                             REGMESH) removed.
C     *                             The call to MAMRAD3 is also simplified
C     *                             as a result.
C     *                            - Removal of all internal workspace
C     *                              involving pointers WRK and VA, in
C     *                              conjunction with preparing version
C     *                              for RPN integration. Most called
C     *                              subroutines revised accordingly.
C     *                            - Calls new COMROW9F with hardcoded
C     *                              REAL*8.
C     *                            - "Uses" PSIZES_15F instead of
C     *                              PSIZES_15D.
C     *                            - Calls new HOLEFIL3 instead of
C     *                              HOLEFIL2.
C     * MAY 08/2006 - M.LAZARE/    PREVOUS VERSION PHYSICFE FOR GCM15E:
C     *               K.VONSALZEN. - Clear-sky relative humidity
C     *                              and specific humidity now
C     *                              calculated in COND4 and passed
C     *                              to radiation (instead of all-sky).
C     *                            - CHTOP and MTOP are no longer
C     *                              calculated at the beginning of
C     *                              the physics for each latitude
C     *                              slice and subsequently used.
C     *                              Instead, each subroutine which
C     *                              does moist processes handles the
C     *                              case of es>p in a self-limiting
C     *                              fashion so that calculations are
C     *                              done over the whole vertical
C     *                              domain. CHTOP is left as a general
C     *                              work array (ie used in vrtdf14).
C     *                            - A revised convec13 now only does
C     *                              dry convective adjustment (with
C     *                              resulting simplification in
C     *                              pointers).
C     *                            - Many cosmentic modifications to
C     *                              radiation, including LWTOP now
C     *                              defined in Section 0 and passed
C     *                              passed in through a common block
C     *                              (based on model hybrid levels ETAH)
C     *                              instead of being defined for each
C     *                              latitude slice at the beginning
C     *                              of the physics based on local
C     *                              pressure.
C     *                            - no "offset" for ES <-> Q at
C     *                              beginning and end of physics, to
C     *                              ensure Q does not come in as zero
C     *                              on the grid (hence new HSCAL5 and
C     *                              TENDCL5).
C     *                            - a more precise and consistent (with
C     *                              the l/w radiation) approach for
C     *                              total overlapped cloud is used in
C     *                              the new clouds subroutine, which
C     *                              also was cleaned up to remove
C     *                              unused old code and to permit
C     *                              calculations over whole vertical
C     *                              domain (ie old MTOP no longer used).
C     *                            - Chaboureau and Bechthold statistical
C     *                              cloud scheme and unravelling of
C     *                              total water and moist static
C     *                              energy into Q,T,LWC,IWC is now
C     *                              self-contained in a new STATCLD
C     *                              subroutine which is called
C     *                              consistently in new COND5, VRTDF14,
C     *                              NLCLMX3, CTPMIX3. This requires
C     *                              new pointers for some of these.
C     *                            - calls new ozone interpolation
C     *                              scheme, OZINT3, which does the
C     *                              interpolation in seconds instead
C     *                              of timesteps, for less roundoff
C     *                              error.
C
C     PURPOSE
C     -------
C     1) ADJUST THERMODYNAMIC VARIABLES (T,ES) BY
C        SHALLOW/DEEP CONVECTION, LARGE-SCALE CONDENSATION AND
C        VERTICAL DIFFUSION.
C     2) ACCUMULATE TENDENCIES (TTG,ESTG,UTG,VTG) DUE TO
C        VERTICAL DIFFUSION AND SURFACE FLUXES (T,ES,U,V),
C        SHALLOW/DEEP CONVECTION (T,ES,U,V),
C        LARGE-SCALE CONDENSATION/EVAPORATION (T,ES),
C        SOLAR AND TERRESTRIAL RADIATION (T).
C     3) SOLVE GROUND ENERGY BALANCE AND HYDROLOGY EQUATIONS
C        OVER LAND AND PACK ICE (TG,THIC,THLQ,SNO,SIC).

C     CONTENT
C     -------
C     A) LATITUDE CIRCLE SLICES PREPARATION.
C     B) GRAVITY-WAVE DRAG.
C     C) SHALLOW MIXING.
C     D) LARGE-SCALE CONDENSATION.
C     E) CLOUDS.
C     F) DEEP PENETRATIVE CONVECTION.
C     G) RADIATION (SOLAR AND TERRESTIAL).
C     H) CLASS.
C     I) VERTICAL DIFFUSION AND SURFACE FLUXES.
C     J) MOISTURE CONSERVATION/CORRECTION ON THE GRID.
C     K) SURFACE ENERGY BALANCE AND OTHER DIAGNOSTIC FLUX CALCULATIONS.
C     L) ADD THE PHYSICS CONTRIBUTIONS TO MODEL TENDENCIES.
C . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
C
      USE PSIZES_19
      use physics_checksums, only : physici_signature_type
      USE SOLVAR, ONLY : SOLV
#if defined (mam)
      USE MAMRAD_SIZES
#endif
#if (defined(pla) && defined(pam))
      USE DUPARM1, ONLY : CUSCPLA
      USE COMPAR
      USE SDEMI
#endif
#if defined (radforce)
      USE RAD_FORCE2, ONLY: RF_SCENARIO, CURR_GHG, RF_ADJ, RF_INST, NGHG
#endif
#if defined (use_cosp)
      USE COSP_DEFS, ONLY: ISCOSP, LEV_COSP_MAX, TEMP_COSP_MAX

#endif
      USE phys_parm_defs, only : pp_mam_damp_gw_time,
     &                           switch_decay_strat_aerosol,
     &                           switch_use_tke,
     &                           pp_vtau_background,
     &                           pp_ext_sa_background,
     &                           pp_e_folding_strat_aerosol
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
#include "comrow12.h"
C
C     * I/O ARRAYS TRANSFORMED FROM SPECTRAL DOMAIN.
C
      REAL,   DIMENSION(ILG,ILEV,NTRAC)   :: XG		!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV,NTRAC)   :: XTG	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV,NTRAC)   :: XOROW	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: UG 	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: UTG	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: VG		!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: VTG	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: TG		!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: TTG	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: WG		!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: QG		!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: QTG	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: QOROW	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG)              :: PRESSG	!<Variable description\f$[units]\f$
C
C     * VERTICAL LEVELLING INFORMATION.
C
      REAL,   DIMENSION(ILG,LEV)          :: SHTJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: SGJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: SHJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: SGBJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: DSGJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG,ILEV)         :: DSHJ	!<Variable description\f$[units]\f$
C
C     * OTHER I/O ARRAYS/VARIABLES PASSED THROUGH CALL.
C
      REAL,   DIMENSION(ILG)              :: RADJ	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG)              :: AREAROW	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(ILG)              :: DLONROW	!<Variable description\f$[units]\f$
      INTEGER,DIMENSION(ILG)              :: ILSL,JL	!<Variable description\f$[units]\f$
      INTEGER, DIMENSION(NTRACP)          :: IAIND	!<Variable description\f$[units]\f$
      REAL,   DIMENSION(NTRAC)            :: TMIN	!<Variable description\f$[units]\f$
C
C     * GENERAL INTERNAL WORK SPACE.
C
      REAL, DIMENSION(ILG,ILEVP1)         :: XRSO4_R,
     1                                       XRSSA_R,XRSSC_R,
     2                                       XRDUA_R,XRDUC_R,
     3                                       XRBCO_R,XRBCY_R,
     4                                       XROCO_R,XROCY_R
      REAL,   DIMENSION(ILG,ILEV+1,NTRAC) :: XROW
      REAL,   DIMENSION(ILG,ILEV,NTRAC)   :: RKX
      REAL,   DIMENSION(ILG,ILEV+1)       :: THROW,TFROW,QROW,OZPHS,
     1                                       HROW,DUMMY1,ZFS,THROWX
      REAL,   DIMENSION(ILG,ILEV)         :: UTENDGW,VTENDGW,
     +                                       UTENDCV,VTENDCV,
     1                                       UTENDDW,VTENDDW,
     2                                       UTENDLB,VTENDLB,
     3                                       ZFEVAP,ZCLF,ZMRATEP,
     4                                       ZFSNOW,ZMLWC,ZCDN,DQLDT,
     5                                       CCLD,ZXQL,SHTXKJ,ETA,WSUB,
     6                                       SHXKJ,TSG,TSGB,UROW,VROW,
     7                                       UNOTND,VNOTND,RMSGW,DIFFGW,
     8                                       HEATGW,QLWC,QIWC,QC,RHC,
     9                                       QCWVAR,ANU,CLDCDD,DZ,OZCHM,
     A                                       WCDW,WCDI,RADEQVW,RADEQVI,
     B                                       CLRFR,CLRFS,ZFRAIN,ZFSUBL,
     C                                       PF,ZF,RMIXROL,SMIXROL,
     D                                       RREFROL,SREFROL,
     +                                       HRSLTE,HRLLTE
      REAL,   DIMENSION(ILG,ILEV)         :: OHPHS,H2O2PHS,O3PHS,NO3PHS,
     1                                       HNO3PHS,NH3PHS,NH4PHS
C
C     * INTERNAL WORK ARRAYS TO DETERMINE REFERENCE LEVEL INFORMATION
C     * TO BE PASSED TO CLASS.
C
      REAL, DIMENSION(ILG) ::      ZREF,  ZRFMROW, ZRFHROW
      REAL, DIMENSION(ILG,ILEV) :: TREF,  QREF,  UREF,  VREF

C
C     * ARRAYS NEEDED TO HANDLE STRATOSPHERIC AEROSOLS.
C
#if defined(explvol)
      REAL, DIMENSION(ILG,ILEV,NBS) :: SW_EXT_SA, SW_SSA_SA, SW_G_SA
      REAL, DIMENSION(ILG,ILEV,NBL) :: LW_ABS_SA
      REAL, DIMENSION(ILG,ILEV,NBS) :: SW_EXT_SA_R,SW_SSA_SA_R,SW_G_SA_R
      REAL, DIMENSION(ILG,ILEV,NBL) :: LW_ABS_SA_R

      REAL, DIMENSION(ILG) :: VTAUROW_R
#else
      REAL, DIMENSION(1,1,1) :: SW_EXT_SA, SW_SSA_SA, SW_G_SA
      REAL, DIMENSION(1,1,1) :: LW_ABS_SA
      REAL, DIMENSION(1,1,1) :: SW_EXT_SA_R, SW_SSA_SA_R, SW_G_SA_R
      REAL, DIMENSION(1,1,1) :: LW_ABS_SA_R

      REAL, DIMENSION(1) :: VTAUROW_R
#endif
      REAL :: sa_decay_rate ! Exponential decay rate for stratospheric aerosols

      ! Weights to related the stratospheric aerosol extinction at 550 nm
      ! to that at each band in the radiation.  This is used for the "decay"
      ! option controlled by the switch "switch_decay_strat_aerosol".

      REAL, PARAMETER :: SW_SA_WEIGHT(NBS) = (/1.0704744, 0.6936452,
     1                                         0.2615633, 0.0870727/)
      REAL, PARAMETER :: LW_SA_WEIGHT(NBL) = (/0.0573556, 0.0552949,
     1                                         0.0532003, 0.1229232,
     2                                         0.0880285, 0.0417163,
     3                                         0.0282683, 0.0169088,
     4                                         0.00001/)
C
C     * THE FOLLOWING USED TO BE "ROW" ARRAYS, BUT NOW ARE PHYSICS WORK
C     * ARRAYS REPRESENTING AREA ACCUMULATION OVER ALL THE TILES OF
C     * THE CORRESPONDING "ROT" ARRAY REPLACEMENTS FOR THE NEW
C     * VERSION OF CLASS. THEY ARE USED ELSEWHERE IN THE PHYSICS.
C
      REAL,   DIMENSION(ILG,ICAN+1)       :: FCANROW, LNZ0ROW
      REAL,   DIMENSION(ILG,IGND)         :: SANDROW, CLAYROW, ORGMROW
C
      REAL,   DIMENSION(ILG,ILEV)         :: OGPP,QTN,HMN,DSUEM2
#if (defined(pla) && defined(pam))
      REAL,   DIMENSION(ILG)              :: ATAU
      REAL,   DIMENSION(ILG,ILEV)         :: SGPP,DOCEM1,DOCEM2,
     1                                       DOCEM3,DOCEM4,DBCEM1,
     2                                       DBCEM2,DBCEM3,DBCEM4,
     3                                       DSUEM1,DSUEM3,DSUEM4
      REAL,   DIMENSION(ILG)              :: ZFSH
      REAL,   DIMENSION(ILG)              :: VOABRD1,VBCBRD1,VASBRD1,
     1                                       VMDBRD1,VSSBRD1,VOABRD2,
     2                                       VBCBRD2,VASBRD2,VMDBRD2,
     3                                       VSSBRD2
#endif
#if defined (pla)
      INTEGER, PARAMETER :: IDIMR=17
#else
      INTEGER, PARAMETER :: IDIMR=9
#endif
      REAL,   DIMENSION(ILG,ILEV,IDIMR)   :: AERIN
      REAL,   DIMENSION(ILG,ILEV)         :: PH,ZH,DP
#if defined (aodpth)
C
C    * SPARE ARRAYS FOR RF_SCENARIO DEFINED AS "AERORF".
C
       REAL,DIMENSION(ILG) :: EXB1ROL_R,EXB2ROL_R,EXB3ROL_R,EXB4ROL_R,
     1                        EXB5ROL_R,EXBTROL_R,ODB1ROL_R,ODB2ROL_R,
     2              ODB3ROL_R,ODB4ROL_R,ODB5ROL_R,ODBTROL_R,ODBVROL_R,
     3                        OFB1ROL_R,OFB2ROL_R,OFB3ROL_R,OFB4ROL_R,
     4                        OFB5ROL_R,OFBTROL_R,ABB1ROL_R,ABB2ROL_R,
     5                        ABB3ROL_R,ABB4ROL_R,ABB5ROL_R,ABBTROL_R,
     6                        EXS1ROL_R,EXS2ROL_R,EXS3ROL_R,EXS4ROL_R,
     7                        EXS5ROL_R,EXSTROL_R,ODS1ROL_R,ODS2ROL_R,
     8                        ODS3ROL_R,ODS4ROL_R,ODS5ROL_R,ODSTROL_R,
     9                        ODSVROL_R,OFS1ROL_R,OFS2ROL_R,OFS3ROL_R,
     1                        OFS4ROL_R,OFS5ROL_R,OFSTROL_R,ABS1ROL_R,
     2                        ABS2ROL_R,ABS3ROL_R,ABS4ROL_R,ABS5ROL_R,
     3                        ABSTROL_R
#endif
      REAL,   DIMENSION(ILG)              :: EFROW,QGROW,TSROW,
     1                                       OZTOP,BSFRAC,GTROWL,
     +                                       SNOROWL,FNROL,PREROW,
     +                                       GTROWBS,USTARBS,CDML,CDMNL,
     2                                       CSZROW,
     3                                       SFCTROW,
     4                                       SFCQROW,SFCHROW,
     5                                       SFCUROW,SFCVROW,
     +                                       ZSPD,ZSPDSO,ZSPDSBS,
     7                                       ZDEP,ZSOI,ZFOR,ZSNM,
     8                                       SMFRAC,PBLHROL,CDH,CDM,
     A                                       QSROW,PWATROL,HFSROL,
     B                                       HFLROL,QFSROL,WSTROL,
     C                                       GUSTROL,CHTOP,PMSL,DUMMY2,
     D                                       RAINLS,RAINDC,RAINSC,
     E                                       RAIN,SNOW,DEPBROL,
     F                                       ZNROL,SMLT,TICN,GTROWI,
     G                                       FC,FG,FCS,FGS,FWATROW
      REAL,   DIMENSION(ILG,IM)           :: CDMROT,QGROT,HFSROT,QFSROT
      type(physici_signature_type) :: physici_entry_checkpoint
      type(physici_signature_type) :: physici_exit_checkpoint
C
C     * COMMON BLOCKS TO HOLD INDEX OF WATER/ICE TILES.
C
      COMMON /ISTIND  / IULAK, IRLWT, IRLIC, IOWAT, IOSIC
C
C     * Monin-Obukov stability theory parameters.
C     * These are used in routines vrtdftke.f and drcoef.f.
C
      REAL RMOS1,RMOS2
      COMMON /RMOS/ RMOS1, RMOS2
      DATA RMOS1/ 16.0/
      DATA RMOS2/ 16.0/
C
c
c     * common block to hold switches controlling bit-for-bit for development
c     * testing against CMIP6. A value of unity means use code that should give
c     * bit-for-bit compared to CMIP6 (needs to be verified before testing new code!).
c     * Ultimately, this will be replaced by a namelist, and discarded once a new
c     * development version is ready for prime-time.
c
      integer :: ibfb, ibfb_froot
      common /ibfb0/ ibfb
      common /ibfb1/ ibfb_froot

      REAL, DIMENSION(ILG,ILEV,3) :: HRSH2OROW
      REAL, DIMENSION(ILG,ILEV,9) :: HRSO3ROW, HRLH2OROW
      REAL, DIMENSION(ILG,ILEV,2) :: HRSO2ROW, HRLCO2ROW
      REAL, DIMENSION(ILG,ILEV)   :: HRSCO2ROW, HRSCH4ROW, HRLO3ROW,
     1                               HRLCH4ROW, HRLN2OROW
#if defined (radforce)
      REAL, DIMENSION(ILG,ILEV,3) :: HRSH2OROW_R
      REAL, DIMENSION(ILG,ILEV,9) :: HRSO3ROW_R, HRLH2OROW_R
      REAL, DIMENSION(ILG,ILEV,2) :: HRSO2ROW_R, HRLCO2ROW_R
      REAL, DIMENSION(ILG,ILEV)   :: HRSCO2ROW_R, HRSCH4ROW_R,
     1                               HRLO3ROW_R, HRLCH4ROW_R,
     2                               HRLN2OROW_R, TBNDROL_R, EA55ROL_R
#endif
#if defined (emists)
#ifndef pla
      REAL, DIMENSION(ILG,NTRAC) ::          X2DEMISA,X2DEMISS,
     1                                       X2DEMISK,X2DEMISF
#endif
#endif
C
      REAL,   DIMENSION(ILG,ILEV)         :: TXROW,TPROW,TCROW
      REAL,   DIMENSION(ILG,ILEV)         :: QXROW,QPROW,QCROW
#if defined (uprhsc)
      REAL,   DIMENSION(ILG,ILEV)         :: UXROW,UCROW,USROW,UGROW,
     1                                       UFROW
#endif
#if defined (vprhsc)
      REAL,   DIMENSION(ILG,ILEV)         :: VXROW,VCROW,VSROW,VGROW,
     1                                       VFROW
#endif
#if defined (xprhsc)
      REAL,   DIMENSION(ILG,ILEV,NTRAC)   :: XCROW,XPROW,XXROW
#endif
#if defined (xtrals)
C
C     * INTERNAL WORKSPACE FOR OPTIONAL CLOUD MICROPHYSICS OUTPUT:
C
      REAL,   DIMENSION(ILG,ILEV)         :: AGGROL ,AUTROL ,CNDROL ,
     1                                       DEPROL ,EVPROL ,FRHROL ,
     2                                       FRKROL ,FRSROL ,MLTIROL,
     3                                       MLTSROL,RACLROL,RAINROL,
     4                                       SACIROL,SACLROL,SNOWROL,
     5                                       SUBROL ,SEDIROL
#endif
         REAL,   DIMENSION(ILG,ILEV,NXLOC) :: CLW_SUB,CIC_SUB, REL_SUB,
     1                                        REI_SUB
         INTEGER, DIMENSION(ILG)           :: NCLDY
      REAL, DIMENSION(ILG,MAX_SAM) :: COLNUM_SW, COLNUM_LW
#if (defined(use_mcica) || defined(use_cosp))
         REAL,   DIMENSION(ILG,ILEV)       :: SIGMA_QCW,RLC_CF,RLC_CW
         REAL(8),   DIMENSION(ILG)         :: RANDUMB
#endif
#if defined (radforce)
C
C     * Temporary space for fields passed out of the additional
C     * radiative forcing radiation calls.
C
      REAL, DIMENSION(ILG)     :: FSDROL_R,FSFROL_R,FSVROL_R,FSIROL_R,
     1                            PARROL_R,CSDROL_R,CSFROL_R,
     2                            FSAMROL_R, FLAMROL_R

      REAL, DIMENSION(ILG,ILEV+1) :: THROW_R,TFROW_R,WRK_R
      REAL, DIMENSION(ILG,NBS) :: FSDBROL_R, FSFBROL_R, CSDBROL_R,
     A                            CSFBROL_R, FSSBROL_R, FSSCBROL_R,
     B                            WRKAROL_R, WRKBROL_R
      REAL, DIMENSION(ILG,IM) :: FSDROT_R, FSFROT_R, FSVROT_R,
     +                           FSIROT_R, FDLROT_R, FDLCROT_R,
     +                           PARROT_R, CSDROT_R, CSFROT_R
      REAL, DIMENSION(ILG,IM,NBS) :: FSDBROT_R, FSFBROT_R, CSDBROT_R,
     +                               CSFBROT_R, FSSBROT_R, FSSCBROT_R
#endif
C
C     * TEMPORARY SPACE FOR GHG ROW VARIABLES USED IN THE RADIATION
C     * THESE ARRAYS WILL CONTAIN MASS MIXING RATIO.
C
      REAL, DIMENSION(ILG,ILEV) :: CO2ROX,CH4ROX,N2OROX
      REAL, DIMENSION(ILG,ILEV) :: F11ROX,F12ROX,F113ROX,F114ROX
C
C     * THESE ARRAYS WILL CONTAIN CONCENTRATION.
C     * THE FIRST ONE IS FOR CHEMISTRY IN CONVECTION, IN PPV.
C     * THE OTHERS ARE LOWEST-LEVEL VALUES FOR CTEM, IN PPMV.
C
      REAL, DIMENSION(ILG,ILEV) :: CO2CHM
C
      REAL, DIMENSION(ILG) :: CO2ROW,CH4ROW,N2OROW
      REAL, DIMENSION(ILG) :: F11ROW,F12ROW,F113ROW,F114ROW
C
C     * COMMON BLOCK FOR ABSORBER MIXING RATIOS
C     * THIS IS USED TO FILL THE GHG ROX VARIABLES PRIOR TO THE CALL
C     * TO RADDRIV_
C
      REAL :: RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113, RMF114
      COMMON /TRACE / RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113,
     1                RMF114
!$OMP THREADPRIVATE (/TRACE/)
#if defined (use_cosp)
      INTEGER :: LLIDAR, LRADAR, LLIDARTEMP
      COMMON /LVCOSP/ LLIDAR(LEV_COSP_MAX), LRADAR(LEV_COSP_MAX),
     +                LLIDARTEMP(TEMP_COSP_MAX)
#endif
#if defined(use_cosp)
      INTEGER, DIMENSION(ILG) ::
     1 ICERES

      INTEGER ::
     1 Iswath
#endif
C----------------------------------------------------------------------
C     * PHYSICAL CONSTANTS (SET IN SPWCON10).
C
      REAL            AA,     BB,    EPS1,  EPS2
      REAL            WW,     TW,    A,     ASQ,  GRAV, RGAS,  RGOCP,
     1                RGOASQ, CPRES, RGASV, CPRESV
      REAL            PI,     RVORD, TFREZ, HS,   HV,   DAYLNT
      REAL            CSNO,   CPACK, GTFSW, RKHI, SBC,  SNOMAX
      REAL            CONI,   DENI,  SICMIN,DFSIC,CONF
      COMMON / EPS  / AA,     BB,    EPS1,  EPS2
      COMMON /PARAMS/ WW,     TW,    A,     ASQ,  GRAV, RGAS,  RGOCP,
     1                RGOASQ, CPRES, RGASV, CPRESV
      COMMON /PARAM1/ PI,     RVORD, TFREZ, HS,   HV,   DAYLNT
      COMMON /PARAM3/ CSNO,   CPACK, GTFSW, RKHI, SBC,  SNOMAX
      COMMON /PARAM5/ CONI,   DENI,  SICMIN,DFSIC,CONF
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
#if defined carbon
#if defined (specified_anncycle_co2_lowlev)
c
c     * Common block to hold interpolated lowlevel co2 mmr
c     * value under this option, passed from model driver.
c
      common /lowlco2/ offset_co2_mmr_lowlev,
     1                 offset_co2_mmr_lowlevp
#endif
#endif

      INTEGER ITRADV(NTRAC)	!<Variable description\f$[units]\f$
      INTEGER ITRPHS(NTRAC) 	!<Variable description\f$[units]\f$
      INTEGER ITRLVS(NTRAC)	!<Variable description\f$[units]\f$
      INTEGER ITRLVF(NTRAC) 	!<Variable description\f$[units]\f$
      INTEGER ITRWET(NTRAC) 	!<Variable description\f$[units]\f$
      INTEGER ITRCCH(NTRAC)	!<Variable description\f$[units]\f$
      INTEGER ITRDRY(NTRAC)	!<Variable description\f$[units]\f$
      INTEGER ITRSRF (NTRAC)	!<Variable description\f$[units]\f$
      REAL CONTRAC(NTRAC)	!<Variable description\f$[units]\f$
      REAL MW(NTRAC)		!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,ILEV,NTRAC) :: XEMIS
C
C     * COMMON BLOCK TO HOLD INFORMATION OF EARTH'S ECCENTRIC ORBIT.
C     * (SHARED WITH SDET4 AND RADDRIV4).
C
      REAL           RRSQ,COSD,SIND
      COMMON /ECCENT/RRSQ,COSD,SIND
C
C     * COMMON BLOCK FOR RADIATION CONSTANTS.
C
C     * OUTPUT AEROSOL VALUES BASED ON SCENARIO REQUESTED:
C
      REAL :: RMSO4,RMSSA,RMSSC,RMDUA,RMDUC,RMBCO,RMBCY,RMOCO,RMOCY
      COMMON /TRACEA / RMSO4,RMSSA,RMSSC,RMDUA,RMDUC,
     1                 RMBCO,RMBCY,RMOCO,RMOCY
!$OMP THREADPRIVATE (/TRACEA/)
C
      REAL :: RMAI, RMSO4I, RMOCI, RMBCI, RMOC, RMBC, RMDU, RMSS
      COMMON /PAMSCL/ RMAI, RMSO4I, RMOCI, RMBCI, RMOC, RMBC, RMDU, RMSS
!$OMP THREADPRIVATE (/PAMSCL/)
      REAL            SOLAR_C, CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM,
     1                F12_PPM, F113_PPM, F114_PPM
      COMMON /RADCON/ SOLAR_C, CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM,
     1                F12_PPM, F113_PPM, F114_PPM
C
C     * THREADPRIVATE COPY OF RADCON INSIDE THE PARALLEL REGION FOR
C     * RADIATIVE FORCING CALCULATIONS.
C
      REAL :: SOLAR_C_T, CO2_PPM_T, CH4_PPM_T, N2O_PPM_T,
     1        F11_PPM_T, F12_PPM_T, F113_PPM_T, F114_PPM_T
      COMMON /RADCON_T/ SOLAR_C_T, CO2_PPM_T, CH4_PPM_T, N2O_PPM_T,
     1                  F11_PPM_T, F12_PPM_T, F113_PPM_T, F114_PPM_T
!$OMP THREADPRIVATE (/RADCON_T/)
C
C     * Shared with INIT_SURFACE_ALBEDO, KSALB flags the type of
C     * surface albedo calculation to be employed
C
      COMMON /SALBCOM/ KSALB
C
      LOGICAL LCSW 	!<Variable description\f$[units]\f$
      LOGICAL LCLW   	!<Variable description\f$[units]\f$
      LOGICAL ENVELOP	!<Variable description\f$[units]\f$
      LOGICAL LSCOSP	!<Variable description\f$[units]\f$
      LOGICAL LSTAG 	!<Variable description\f$[units]\f$
      LOGICAL GSPONG 	!<Variable description\f$[units]\f$
      LOGICAL GNOGWDS 	!<Variable description\f$[units]\f$
      LOGICAL GNOGWDH 	!<Variable description\f$[units]\f$
      LOGICAL GNOGWDM	!<Variable description\f$[units]\f$
      LOGICAL LMAM	!<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================
      COMMON /NON_ORO/ILAUN
C
      REAL, PARAMETER :: CLDWATMIN = 0.
C
C     * THERE MUST BE NO CLOUD WITHIN FIRST "LEV1" LAYERS FOR RADIATION
C     * TO WORK PROPERLY. THIS IS DEFINED IN THE "TOPLW" SUBROUTINE
C     * CALLED AT THE BEGINNING OF THE MODEL.
C
      COMMON /ITOPLW/ LEV1
C
C     * DEBUG "HOOKS" (SET TO KOUNT AND JLAT, RESPECTIVELY).
C
      COMMON /IDEB/ KOUNTT,JLATT
!$OMP THREADPRIVATE (/IDEB/)
C
C     * FRACTION OF INCIDENT SOLAR RADIATION IN VISIBLE AND NEAR-IR
C     * SPECTRAL INTERVALS (CONSISTENT WITH THOSE USED IN NEW RADIATION)
C
      REAL SUN(NBS)
      DATA SUN /0.46288996, 0.32269499, 0.18182821, 0.032586781/
C
C     * MOLECULAR WEIGHT OF DRY AIR FOR CONVERSION BETWEEN VMR AND MMR.
C
      DATA AIR_MWG /28.970/
C
      DATA ZERO /0./
C
C     * SWITCH TO CONTROL WHETHER MOZART (IOZCHEM=0) OR RANDEL (IOZCHEM=1)
C     * CHEMISTRY OZONE IS BEING USED FOR THE CHEMISTRY. UNTIL THE RANDEL
C     * DATASET IS FULLY EXAMINED, WE ARE STICKING WITH THE MOZART OZONE
C     * FOR THIS MODEL VERSION.
C
      DATA IOZCHEM /0/
C
C     * TRACER CORRECTION COMPUTED AS DIFFERENCE BETWEEN TRACER BURDENS
C     * AND CUMULATIVE SURFACE FLUX.
C
      REAL*8 XSFXT(NTRAC),XSFXTC(NTRAC)
      REAL*8 XTVIT(NTRAC),XTVIT0(NTRAC), XSFXCORR(NTRAC)
      COMMON /XSFXCORR/ XSFXT,XSFXTC,XTVIT0,XTVIT,XSFXCORR
C=====================================================================
C     * SET DEBUG "HOOKS".

C
      call physici_entry_checkpoint%capture(
     &  xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg, wg, qg, qtg, qorow,
     &  pressg, shtj, sgj, shj, sgbj, dsgj, dshj, radj, arearow,
     &  dlonrow, tmin, il1, il2 )
      KOUNTT=KOUNT
      JLATT=JLAT
c
c     * consistency check on bit-for-bit switches.
c
      if(ibfb.eq.1 .and. ibfb_froot.ne.1 ) call xit('IBFB',-1)
      if(ibfb.eq.1 .and. switch_use_tke)   call xit('IBFB',-2)
C
C     * ABORT AFTER INITIAL TIMESTEP IF ANY OF INCOMING {SICN,SIC,SNO}
C     * ARE NEGATIVE.
C
      IF(KOUNT.GT.0) THEN
       DO I=IL1,IL2
        IF(SICNROW(I).LT.0. .OR. SNOROW(I).LT.0. .OR.
     1     SICROW(I).LT.0.)                               THEN
          PRINT *, '0I,SICN,SNO,SIC = ',I,SICNROW(I),SNOROW(I),SICROW(I)
          CALL XIT('PHYSICI',-1)
        ENDIF
       ENDDO
      ENDIF
C
C     * ASSIGN THREADPRIVATE COMMON BLOCK RADCON_T WITH INCOMMING
C     * VALUES FROM THE RADCON COMMON BLOCK
C
      SOLAR_C_T=SOLAR_C
      CO2_PPM_T=CO2_PPM
      CH4_PPM_T=CH4_PPM
      N2O_PPM_T=N2O_PPM
      F11_PPM_T=F11_PPM
      F12_PPM_T=F12_PPM
      F113_PPM_T=F113_PPM
      F114_PPM_T=F114_PPM
C
C     * CONVERT GHG CONCENTRATIONS TO MIXING RATIOS.
C
      CALL SET_MMR(CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM, F12_PPM,
     1             F113_PPM, F114_PPM)
C=============================================================
C     * DEFINE LOGICAL CONTROL VARIABLE DEFINING WHETHER RUN
C     * IS STAGGERED OR UNSTAGGERED.
C
      IUNSTAGG=0
      ISTAGG=0
      ILBAD=0
      L=ILEV
      LEN=IL2-IL1+1
      DO IL=IL1,IL2
        SIGDIFF1=SHJ(IL,L)  -SGJ(IL,L)
        SIGDIFF2=SHJ(IL,L-1)-SGJ(IL,L)
        SIGDIFF3=SHJ(IL,L-1)-SGJ(IL,L-1)
        IF(ABS(SIGDIFF1).LT.1.0E-6.AND. ABS(SIGDIFF3).LT.1.0E-6) THEN
          IUNSTAGG=IUNSTAGG+1
        ELSE IF(SIGDIFF1.GT.1.0E-6.AND. SIGDIFF2.LT.-1.0E-6) THEN
          ISTAGG=ISTAGG+1
        ELSE
          ILBAD=IL
        ENDIF
      ENDDO
C
      IF(IUNSTAGG.EQ.LEN) THEN
        LSTAG=.FALSE.
c       print *, '0lstag = ',lstag
      ELSE IF(ISTAGG.EQ.LEN) THEN
        LSTAG=.TRUE.
c       print *, '0lstag = ',lstag
      ELSE
C
C       * SOMETHING IS WRONG. ABORT WITH INFORMATION PRINTOUT.
C
        WRITE(6,*)
     &  '0IL1,IL2,IUNSTAGG,ISTAGG,IL,SGJ,SHJ,SHJL,PRESSG,FLNDROW = ',
     1             IL1,IL2,IUNSTAGG,ISTAGG,ILBAD,SGJ(ILBAD,ILEV),
     2             SHJ(ILBAD,ILEV),SHJ(ILBAD,ILEV-1),
     3             PRESSG(ILBAD),FLNDROW(ILBAD)
        CALL FLUSH(6)
        CALL XIT('PHYSICI',-2)
      ENDIF
C
C SAVE INSTANTANEOUS SURFACE PRESSURE FOR OUTPUT

      DO IL=IL1,IL2
        PSROL(IL)     = PRESSG(IL)
      END DO ! IL

!
! Initilize to zero "right-hand side" terms that are sampled instantaneously.
! It is possible that they will not be computed unless the correct cpp keys
! are used which will cause problems for accumulation of these variables.
      DO L = 1, ILEV
        DO IL=IL1,IL2
          TXROW(IL,L) = 0.0
          TPROW(IL,L) = 0.0
          TCROW(IL,L) = 0.0
          QXROW(IL,L) = 0.0
          QPROW(IL,L) = 0.0
          QCROW(IL,L) = 0.0
        END DO ! IL
      END DO ! L

C=======================================================================
#if defined (mam)
C
C     * SET INTEGER SWITCH TO BE PASSED TO CORRELATED-K IN
C     * CONJUNCTION WITH CPP SWITCH.
C
C     * SET FLAG TO PUT STRONG OVERHEAD ABSORBER ON IN FIRST TWO WEEKS
C     * OF MAM RUN WITH INITSP=ON.
C
      IF(KOUNT*DELT .LT. pp_mam_damp_gw_time) THEN
         IDAMP=1
      ELSE
         IDAMP=0
      ENDIF
      IMAM=1
#else
      IDAMP=0
      IMAM=0
#endif
C==================================================================
C     * CALCULATE FRACTION OF WATER AS RESIDUAL.
C
      DO IL=IL1,IL2
        FWATROW(IL)=1.-FLNDROW(IL)-FLKRROW(IL)-FLKUROW(IL)
        FWATROW(IL)=MIN(1.,MAX(0.,FWATROW(IL)))
C
C       * ACCOUNT FOR ROUND-OFF
C
        IF(FWATROW(IL).LT.    1.0E-6) FWATROW(IL)=0.
        IF(FWATROW(IL).GT.1.0-1.0E-6) FWATROW(IL)=1.
      ENDDO
C=======================================================================
C     * AVERAGE OVER MOSAIC TO GET WORK ARRAYS NEEDED FOR PHYSICS.
C
      SANDROW=0.
      CLAYROW=0.
      ORGMROW=0.
C
      DO L=1,IGND
      DO I=IL1,IL2
      DO M=1,NTLD
        SANDROW(I,L)=SANDROW(I,L)+SANDROT(I,M,L)*FAREROT(I,M)
        CLAYROW(I,L)=CLAYROW(I,L)+CLAYROT(I,M,L)*FAREROT(I,M)
        ORGMROW(I,L)=ORGMROW(I,L)+ORGMROT(I,M,L)*FAREROT(I,M)
      ENDDO
      ENDDO
      ENDDO
C=======================================================================
C     * INTERPOLATE OZONE TO CURRENT TIMESTEP.
C
#if defined (transient_ozone_concentrations)
      CALL INTRANOZ(OZROW,OZROL,ILG,IL1,IL2,LEVOZ,DELT,GMT,IDAY,MDAYT)
      CALL INTRANOZ(O3CROW,O3CROL,ILG,IL1,IL2,LEVOZC,
     1              DELT,GMT,IDAY,MDAYT)
#endif
C=======================================================================
#if defined (explvol)
C
C     * INTERPOLATE TROPOPAUSE PRESSURE TO CURRENT TIME STEP
C
      CALL INTFLD(TROPROW,TROPROL,IL1,IL2,ILG,DELT,GMT,IDAY,MDAYT)

      IF (IVTAU .EQ. 1) THEN
        if (switch_decay_strat_aerosol) then
          sa_decay_rate = exp(-delt/pp_e_folding_strat_aerosol)
          ! Exponential decay of initial optical depth to a user specified background
          do il=il1, il2
            if (vtaurow(il) > 0.0) then
             vtaurow(il) = max(sa_decay_rate*vtaurow(il),
     1                         pp_vtau_background)
             vtaurol(il) = pp_vtau_background
           endif
          end do ! il
        else
C
C     * INTERPOLATE SATO VOLCANIC OPTICAL DEPTH TO CURRENT TIME STEP
C
          CALL INTFLD(VTAUROW,VTAUROL,IL1,IL2,ILG,DELT,GMT,IDAY,MDAYT)
        end if ! switch_decay_strat_aerosol

      ELSE IF (IVTAU .EQ. 2) THEN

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
                 sw_ext_sa_row(il,l,ib) =
     &           max(sa_decay_rate*sw_ext_sa_row(il,l,ib),
     &               pp_ext_sa_background*sw_sa_weight(ib))
                 sw_ext_sa_rol(il,l,ib) = pp_ext_sa_background
     &                                  * sw_sa_weight(ib)
                end if ! sw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          do ib = 1, nbl
            do l = 1, levsa
              do il = il1, il2
                if (lw_ext_sa_row(il,l,ib) > 0.0) then
                 lw_ext_sa_row(il,l,ib) =
     &           max(sa_decay_rate*lw_ext_sa_row(il,l,ib),
     &               pp_ext_sa_background*lw_sa_weight(ib))
                 lw_ext_sa_rol(il,l,ib) = pp_ext_sa_background
     &                                  * lw_sa_weight(ib)
                end if ! lw_ext_sa_row
              end do ! il
            end do ! l
          end do ! ib

          ! Scale the extinction at 11 microns using value for band 6
          ib = 6

          do l = 1, levsa
            do il = il1, il2
              w055_ext_sa_row(il,l) =
     &          max(sa_decay_rate*w055_ext_sa_row(il,l),
     &              pp_ext_sa_background)

              w110_ext_sa_row(il,l) =
     &          max(sa_decay_rate*w110_ext_sa_row(il,l),
     &              pp_ext_sa_background*lw_sa_weight(ib))

              w055_ext_sa_rol(il,l) = pp_ext_sa_background
              w110_ext_sa_rol(il,l) = pp_ext_sa_background
     &                              * lw_sa_weight(ib)

            end do ! il
          end do ! l

        else
C
C     * INTERPOLATE ETH VOLCANIC OPTICAL DEPTH TO CURRENT TIME STEP
C

         CALL INT_TIME_STRAT_AEROSOL_ETH(SW_EXT_SA_ROW, ! OUTPUT
     &                                   SW_SSA_SA_ROW,
     &                                   SW_G_SA_ROW,
     &                                   LW_EXT_SA_ROW,
     &                                   LW_SSA_SA_ROW,
     &                                   W055_EXT_SA_ROW,
     &                                   W110_EXT_SA_ROW,
     &                                   PRESSURE_SA_ROW,
     &                                   SW_EXT_SA_ROL, ! INPUT
     &                                   SW_SSA_SA_ROL,
     &                                   SW_G_SA_ROL,
     &                                   LW_EXT_SA_ROL,
     &                                   LW_SSA_SA_ROL,
     &                                   W055_EXT_SA_ROL,
     &                                   W110_EXT_SA_ROL,
     &                                   PRESSURE_SA_ROL,
     &                                   ILG,
     &                                   IL1,
     &                                   IL2,
     &                                   LEVSA,
     &                                   NBS,
     &                                   NBL,
     &                                   DELT,
     &                                   GMT,
     &                                   IDAY,
     &                                   MDAYT)
        end if !switch_decay_strat_aerosol
      END IF

#endif
C
      IF(ITRAFLX.NE.0)                                              THEN
C
C       * CONNECT THE MONTHLY TRACER SURFACE FLUX VALUES BY A STRAIGHT
C       * LINE TO INTERPOLATE TO CURRENT TIMESTEP.
C
        DO N=1,NTRAC
             IF(ITRSRF(N).EQ.1) THEN
            CALL INTFLD(XSFXROW(1,N),XSFXROL(1,N),
     1                  IL1,IL2,ILG,DELT,GMT,IDAY,MDAYT)
             ENDIF
        ENDDO
      ENDIF
c     print *, '0ioxtyp,levox = ',ioxtyp,levox
C
C     * CONNECT THE MONTHLY CHEMISTRY FORCING VALUES BY A STRAIGHT LINE
C     * TO INTERPOLATE TO CURRENT TIMESTEP.
C
      CALL INTCHEM4(DMSOROW,DMSOROL,EDMSROW,EDMSROL,
     1              SUZ0ROW,SUZ0ROL,PDSFROW,PDSFROL,
     1                OHROW,  OHROL,H2O2ROW,H2O2ROL,
     2                O3ROW,  O3ROL, NO3ROW, NO3ROL,
     3              HNO3ROW,HNO3ROL, NH3ROW, NH3ROL,
     4               NH4ROW, NH4ROL,
     5              IL1,IL2,ILG,LEVOX,DELT,GMT,IDAY,MDAYT)
#if defined (pla)
#if defined (pfrc)
C
C     * INTERPOLATE FORCING DATA SETS.
C
      CALL INTFRC(AMLDFROW,REAMFROW,VEAMFROW,FR1FROW,FR2FROW,
     1            SSLDFROW,RESSFROW,VESSFROW,DSLDFROW,REDSFROW,
     2            VEDSFROW,BCLDFROW,REBCFROW,VEBCFROW,OCLDFROW,
     3            REOCFROW,VEOCFROW,ZCDNFROW,BCICFROW,BCDPFROW,
     4            AMLDFROL,REAMFROL,VEAMFROL,FR1FROL,FR2FROL,
     5            SSLDFROL,RESSFROL,VESSFROL,DSLDFROL,REDSFROL,
     6            VEDSFROL,BCLDFROL,REBCFROL,VEBCFROL,OCLDFROL,
     7            REOCFROL,VEOCFROL,ZCDNFROL,BCICFROL,BCDPFROL,
     8            IL1,IL2,ILG,ILEV,DELT,GMT,IDAY,MDAYT)
#endif
#endif
C
C     * INTERPOLATE EMISSION FIELDS.
C
#include "intemip2.h"
C=======================================================================
C     * SCALING FACTORS FOR SAVING ACCUMULATED FIELDS.
C
      SAVEGG  = 1./REAL(ISGG)
      SAVEBEG = 1./REAL(ISBEG)
      SAVERAD = 1./REAL(ISRAD)
      SAVEMON = 1./REAL(ISMON)
      SAVE3HR = 1./REAL(3*NINT(3600./DELT))
#if defined (use_cosp)
      SAVECOSP = 1./REAL(ISRAD/ISCOSP)
#endif
      RCDT    = 1./DTADV
      FAC     = 1./(GRAV*DTADV)
      MSG     = ILEV-LEVS
C
C     * DEFINE GWD TUNING SWITCH "ITUNE" BASED ON PHYSICS TRANSFORM
C     * GRID SIZE.
C
#if defined (rcm)
      ITUNE=2
#else
      IF(LONSL.LE.96)  THEN
        ITUNE=1
      ELSE
        ITUNE=2
      ENDIF
#endif
C
      DEPBROL(IL1:IL2)=0.

C     * DEFINE SLICE OF DRY-ADIABATIC LAYER DEFINITION FOR PHYSICS.

      CALL SIGXK2X (SHTXKJ,SHXKJ, SHJ,SHTJ,
     1              ILEV,ILEV+1, ILG, IL1,IL2, RGOCP)
C
C     * INITIALIZE MOMENTUM WORK FIELDS (UROW,VROW) TO INCOMING (UG,VG)
C     * AND INITIALIZE MOMENTUM TENDENCY FIELDS.
C
      UROW   (IL1:IL2, 1:ILEV) = UG(IL1:IL2, 1:ILEV)
      VROW   (IL1:IL2, 1:ILEV) = VG(IL1:IL2, 1:ILEV)
      UTENDGW(IL1:IL2, 1:ILEV) = 0.
      VTENDGW(IL1:IL2, 1:ILEV) = 0.
      UTENDCV(IL1:IL2, 1:ILEV) = 0.
      VTENDCV(IL1:IL2, 1:ILEV) = 0.

C     * PREPARE SLICE OF TEMPERATURE.

      CALL THCAL4 (THROW,TFROW, TG,GTROW,
     1              SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)

C     * PREPARE SLICE OF SPECIFIC HUMIDITY ON PHYSICS GRID.

      QROW(IL1:IL2, 1)     = 0.
      QROW(IL1:IL2, 2:LEV) = QG(IL1:IL2, 1:ILEV)

      XROW(IL1:IL2, 1, :)     = 0.
      XROW(IL1:IL2, 2:LEV, :) = XG(IL1:IL2, 1:ILEV, :)

C
C SAVE AN INSTANTANEOUS SAMPLE OF FIELDS FOR DIAGNOSTICS
      TAROL(IL1:IL2,1:ILEV) = THROW(IL1:IL2,2:LEV)
      QAROL(IL1:IL2,1:ILEV) = QROW(IL1:IL2,2:LEV)
      UAROL(IL1:IL2,1:ILEV) = UROW(IL1:IL2,1:ILEV)
      VAROL(IL1:IL2,1:ILEV) = VROW(IL1:IL2,1:ILEV)

C GEOPOTENTIAL

      CALL CALC_GPH(ZGROL,THROW,SHTJ,PRESSG,PHISROW,RGAS,ILG,
     1              ILEV,LEV,IL1,IL2,ILEVP1)

C RELATIVE HUMIDITY (COMPUTED AS IN DIAGNOSTICS)
      CALL LAYER_RH_DIAG(RHROL,TAROL,QAROL,PRESSG,THROW(1,2),
     1                   ILG,ILEV,IL1,IL2)

C==================================================================
C     * MODIFY SPECIFIC HUMIDITY TO PROXY METHANE OXIDATION.
C     * NOTE THAT BELOW PREF=50 MBS, THERE IS NO CHANGE.
C     * RELAXATION TIME CORRESPONDS TO (1/100) DAY.
C
C     * THIS PARAMETRIZATION COMES FROM OBS THAT THE SUM OF TWICE
C     * THE METHANE MIXING RATIO PLUS THE WATER VAPOUR MIXING RATIO
C     * IS A CONSTANT, APPROXIMATELY 6.8 PPMV.
C
      QREFF=6.8E-6*EPS1
      TAUSCAL=100.   ! DAYS
      PBOT1=5000.
      PTOP1=150.
      PBOT2=20.
      PTOP2=0.1
      DO L=2,LEV
        DO IL=IL1,IL2
          P=SHJ(IL,L-1)*PRESSG(IL)
          IF(P.LE.PBOT1) THEN
            QMR=QROW(IL,L)/(1.-QROW(IL,L))
            X=((MAX(P,PTOP1))/PTOP1)**1.50
            FACT1=1./(TAUSCAL*DAYLNT*X)
C
            FACT2=0.0
            IF(P.LT.PBOT2) THEN
              X = 6000.0*(P/PBOT2)**4 +
     1              0.4*(MAX(P,PTOP2)/PTOP2)**1.5 + 2.6
              FACT2 = 1./(X*DAYLNT)
            ENDIF
C
            QMRA=(QMR+FACT1*DTADV*QREFF)/(1.+(FACT1+FACT2)*DTADV)
            QROW(IL,L)=QMRA/(1.+QMRA)
          ENDIF
        ENDDO
      ENDDO
C=======================================================================
C     * ENVELOPE GRAVITY-WAVE DRAG AND ROOF DRAG.
C
C     * SET SWITCH TO CONTROL WHETHER CALCULTING COMPONENT TENDENCIES
C     * IN GWD ROUTINE.
C
      IFIZGWD = 0
C
#if (defined(uprhsc) || defined(vprhsc))
      IFIZGWD = 1
      UXROW(IL1:IL2, 1:ILEV) = UROW(IL1:IL2, 1:ILEV)
      VXROW(IL1:IL2, 1:ILEV) = VROW(IL1:IL2, 1:ILEV)
#endif

      CALL TGCAL2 (TSG,TSGB,THROW,SGJ,SGBJ,SHJ,
     1             ILEV,ILEV+1,ILG,IL1,IL2)
C
C     * GRAVITY-WAVE DRAG.
C
C     * ZERO UNOTND,VNOTND SINCE THESE ARE USED TO AQUIRE TENDENCY IN
C     * NON-OROGRAPHIC SCHEMES

      UNOTND(IL1:IL2, 1:ILEV) = 0.0
      VNOTND(IL1:IL2, 1:ILEV) = 0.0

#if defined (mam)
C
C     * NON-ORO GWD.
C
      IF ( (GNOGWDH .AND. GNOGWDM) .OR.
     1     (GNOGWDH .AND. GNOGWDS) .OR.
     2     (GNOGWDS .AND. GNOGWDM)  ) THEN
         WRITE(6,*)' TWO OR MORE NON-OROG. GWD SCHEMES TURNED ON!'
         WRITE(6,*)' MODEL WILL NOT FUNCTION'
         CALL XIT('PHYSICI',-999)
      ENDIF
C
      IF (GNOGWDS) THEN
C
C       * EPLAUNCH - TOTAL E-P FLUX IN (N,S,E,W) DIRECTION.
C
       EPLAUNCH = 3.E-04*1.4142
       CALL GWDSAT3(UROW,VROW,TSG,TSGB,SGJ,SGBJ,PRESSG,RADJ,
     1              RGAS,RGOCP,ILEV,IL1,IL2,ILG,ILAUN,EPLAUNCH,
     2              FTNEROW,FTNWROW,FTNYROW,
     3              TDNXROW,TDNYROW,RHOGROW,
     4              NADIM,NCDIM,UNOTND,VNOTND,RCDT)

      ENDIF
      IF (GNOGWDM) THEN
C
C       * USE MEDVEDEV-KLAASSEN SCHEME.
C
        CALL MKGWINTR2(UROW,VROW,TFROW,THROW(1,2),SHXKJ,SHJ,TSG,RGOCP,
     1                 SGJ,SGBJ,UNOTND,VNOTND,RMSGW,
     2                 PRESSG,RGAS,CPRES,ILEV,ILG,IL1,IL2,NHAR)

      ENDIF
C
      IF (GNOGWDH) THEN
C
C       * USE HINES' DOPPLER SPREAD SCHEME.
C
        CALL HINESGW3 (UROW,VROW,THROW(1,2),TSG,PRESSG,SGJ,SHJ,SHXKJ,
     1                 DSGJ,RADJ,UNOTND,VNOTND,HEATGW,DIFFGW,RMSGW,
     2                 RGAS,RGOCP,ILEV,IL1,IL2,ILG,NAZMTH)

      ENDIF
#endif
C
C     * OROGRAPHIC GRAVITY-WAVE DRAG.
C
      CALL GWDFL17(UROW,VROW,TSG,TSGB,ENVROW,GAMROW,PSIROW,
     1             ALPHROW,DELTROW,SIGXROW,PHIEROW,KOUNT,IDAMP,
     2             ITUNE,SGJ,SGBJ,DSGJ,PRESSG,
     3             UTENDGW,VTENDGW,UTENDDW,VTENDDW,UTENDLB,VTENDLB,
     4             FTOXROW,FTOYROW,TDOXROW,TDOYROW,
     5             RGAS,RGOCP,DTADV,ILEV,IL1,IL2,ILG,LONSL,
     6             LMAM,GSPONG,ENVELOP,IFIZGWD,UGROW,VGROW,
     7             USROW,VSROW,UFROW,VFROW,UNOTND,VNOTND)
C
      DO L=1,ILEV
        DO IL=IL1,IL2
#if defined (uprhsc)
          DUODTG        = (UGROW(IL,L)-UXROW(IL,L))*RCDT
          DUODTN        = (USROW(IL,L)-UGROW(IL,L))*RCDT
          DUODTS        = (UFROW(IL,L)-USROW(IL,L))*RCDT
          UTPGROW(IL,L) = UTPGROW(IL,L) + DUODTG*SAVERAD
          UTPNROW(IL,L) = UTPNROW(IL,L) + DUODTN*SAVERAD
          UTPSROW(IL,L) = UTPSROW(IL,L) + DUODTS*SAVERAD
#endif
#if defined (vprhsc)
          DVODTG        = (VGROW(IL,L)-VXROW(IL,L))*RCDT
          DVODTN        = (VSROW(IL,L)-VGROW(IL,L))*RCDT
          DVODTS        = (VFROW(IL,L)-VSROW(IL,L))*RCDT
          VTPGROW(IL,L) = VTPGROW(IL,L) + DVODTG*SAVERAD
          VTPNROW(IL,L) = VTPNROW(IL,L) + DVODTN*SAVERAD
          VTPSROW(IL,L) = VTPSROW(IL,L) + DVODTS*SAVERAD
#endif
        ENDDO
      ENDDO
C
#if defined (tprhsc)
      TPROW(IL1:IL2, 1:ILEV) = THROW(IL1:IL2, 2:ILEV+1)
#endif

#if defined (qprhsc)
      QPROW(IL1:IL2, 1:ILEV) =  QROW(IL1:IL2, 2:ILEV+1)
#endif

#if defined (xprhsc)
      XPROW(IL1:IL2, 1:ILEV, 1:NTRAC) = XROW(IL1:IL2, 2:ILEV+1, 1:NTRAC)
#endif
C=======================================================================
C     * COMPUTE COSINE OF CURRENT LOCAL ZENITH ANGLE.
C     * UNLIKE EARLIER MODEL VERSIONS, THE LOWER BOUND OF ZERO
C     * IS APPLIED UNCONDITIONALLY AT THIS POINT.
C     * THIS ARRAY IS USED BY THE SOLAR RADIATION ONLY FOR
C     * POSITIVE VALUES OF CSZROW, WHILE THE LAND-SURFACE SCHEME
C     * APPLIES IT'S OWN LOWER BOUND OF 0.0001 FOR ALBEDO CALCULATIONS.
C
      DO IL=IL1,IL2
!          IF(LCSW)                                           THEN
            CSZROW(IL) = SIN(RADJ(IL))*SIND - COS(RADJ(IL))*COSD*
     1                   COS(2.*PI*( GMT/DAYLNT +
     2                   DLONROW(IL)/360.))
            CSZROW(IL) = MAX(CSZROW(IL),ZERO)
            CSZROL(IL) = CSZROW(IL)
!          ELSE
!            CSZROW(IL) = CSZROL(IL)
!          ENDIF
      ENDDO
C=======================================================================
C     * RESTORE DQLDT FROM ZDETROW PRIOR TO USE IN COND.
C
      DQLDT(IL1:IL2, 1:ILEV) = ZDETROW(IL1:IL2, 1:ILEV)/DTADV
C
C     * SET SWITCH TO SELECT TYPE OF AEROSOL SCHEME.
C
      IPAM=0
C
#if defined(pla)
      IPAM=1
#if (!defined(pam) && !defined(pfrc))
      CALL XIT('PHYSICI',-3)
#endif
#endif
#if (defined(pla) && defined(pam))
      KXTRA1=.FALSE.
      KXTRA2=.FALSE.
#if defined (xtrapla1)
      KXTRA1=.TRUE.
#endif
#if defined (xtrapla2)
      KXTRA2=.TRUE.
#endif
#endif
C
C     * SET SWITCHES TO CONTROL WHETHER SAVING EXTRA CONVECTION
C     * AND/OR DIAGNOSTIC FIELDS.
C
      ISVAOD = 0
      ISVCHEM = 0
      ISVCONV = 0
      ISVDUST = 0
C
#if defined (aodpth)
      ISVAOD = 1
#endif
#if defined (xtrachem)
      ISVCHEM = 1
#endif
#if defined (xtraconv)
      ISVCONV = 1
#endif
#if defined (xtradust)
      ISVDUST = 1
#endif
C======================================================================
C     * PRIMARY PARTICLE EMISSION EFFICIENCIES.
C
#if (defined(pla) && defined(pam))
      PSUEF1=SUE1%CNVEFF
      PSUEF2=SUE2%CNVEFF
      PSUEF3=SUE3%CNVEFF
      PSUEF4=SUE4%CNVEFF
#else
      PSUEF1=0.
      PSUEF2=0.
      PSUEF3=0.
      PSUEF4=0.
#endif
C======================================================================
C     * DRY CONVECTIVE ADJUSTMENT.
C
C
      DO L=1,ILEV
        DO IL=IL1,IL2
#if defined (tprhsc)
          DTODT         = (THROW(IL,L+1)-TPROW(IL,L))*RCDT
          TTPNROW(IL,L) = TTPNROW(IL,L) + DTODT*SAVERAD
          TPROW(IL,L)   = THROW(IL,L+1)
#endif
#if defined (qprhsc)
          QPROW(IL,L)   =  QROW(IL,L+1)
#endif
        ENDDO
      ENDDO
C====================================================================
C     * CLOUD MICROPHYSICS.
C
#if defined (xtrals)
C
C     * INITIALIZE INSTANTANEOUS WORK FIELDS TO ZERO.
C
      ISAVLS=1
      DO L=1,ILEV
      DO IL=IL1,IL2
        AGGROL (IL,L) = 0.
        AUTROL (IL,L) = 0.
        CNDROL (IL,L) = 0.
        DEPROL (IL,L) = 0.
        EVPROL (IL,L) = 0.
        FRHROL (IL,L) = 0.
        FRKROL (IL,L) = 0.
        FRSROL (IL,L) = 0.
        MLTIROL(IL,L) = 0.
        MLTSROL(IL,L) = 0.
        RACLROL(IL,L) = 0.
        RAINROL(IL,L) = 0.
        SACIROL(IL,L) = 0.
        SACLROL(IL,L) = 0.
        SNOWROL(IL,L) = 0.
        SUBROL (IL,L) = 0.
        SEDIROL(IL,L) = 0.
      ENDDO
      ENDDO
#else
      ISAVLS=0
#endif
C SAMPLING FOR DIAGNOSTICS
       RKMROL (IL1:IL2,1:ILEV) = 0.
       RKHROL (IL1:IL2,1:ILEV) = 0.
       RKQROL (IL1:IL2,1:ILEV) = 0.

#if defined (use_cosp)
      ICOSP = 1
! ZERO WORK ARRAYS
      DO L=1,ILEV
         DO IL=IL1,IL2
            RMIXROL(IL,L) = 0.0
            SMIXROL(IL,L) = 0.0
            RREFROL(IL,L) = 0.0
            SREFROL(IL,L) = 0.0
         END DO ! IL
      END DO  ! L
#else
      ICOSP = 0
#endif
#if defined (pla)
C
C     * OVERWRITE EMIPRICALLY-BASED CDNC BY RESULTS FROM PLA CALCULATIONS.
C
#if (defined (pfrc) && defined(cdncfrc))
      ZCDN=MAX(ZCDNFROW,1.E+06)
#else
      ZCDN=MAX(ZCDNROW,1.E+06)
#endif
#endif
C
C     * UPDATING TFROW TO BE CONSISTENT WITH MODIFIED THROW.
C
      CALL THCAL4 (THROWX,TFROW,THROW(1,2),GTROW,
     1             SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
      CALL COND11(XROW,THROW(1,2),QROW(1,2),HROW(1,2),ZCLF,ZCDN,
     1            DSHJ,SHJ,SHTJ,RAINLS,SNOW,PRESSG,QLWC,
     2            QIWC,TFROW(1,2),DQLDT,ZFEVAP,ZMRATEP,ZFSNOW,ZMLWC,
     3            CLRFR,ZFRAIN,CVARROW,CVMCROW,CVSGROW,PBLTROW,QC,RHC,
     4            CLRFS,ZFSUBL,QCWVAR,XLMROW,SVARROW,
     4            ALMCROW,ALMXROW,DTADV,NTRAC,ILG,IL1,IL2,ILEV,LEV,LEVS,
     5            IPAM,ISAVLS,ILWC,IIWC,ISO4,ISSA,ISSC,ICOSP,
     6            RMIXROL,SMIXROL,RREFROL,SREFROL,
     7            AGGROL,AUTROL,CNDROL,DEPROL,
     8            EVPROL,FRHROL,FRKROL,FRSROL,
     9            MLTIROL,MLTSROL,RACLROL,RAINROL,
     A            SACIROL,SACLROL,SNOWROL,SUBROL,SEDIROL,QTN,HMN)

#if defined (xtrals)
C
C     * ACCUMULATE INTO DIAGNOSTIC OUTPUT ARRAYS.
C     * NOTE THAT RAIN AND SNOW ARE RESERVOIRS AND AS SUCH ARE SAMPLED.
C
      DO L=1,ILEV
      DO IL=IL1,IL2
        AGGROW (IL,L) = AGGROW (IL,L) + AGGROL (IL,L)*SAVERAD
        AUTROW (IL,L) = AUTROW (IL,L) + AUTROL (IL,L)*SAVERAD
        CNDROW (IL,L) = CNDROW (IL,L) + CNDROL (IL,L)*SAVERAD
        DEPROW (IL,L) = DEPROW (IL,L) + DEPROL (IL,L)*SAVERAD
        EVPROW (IL,L) = EVPROW (IL,L) + EVPROL (IL,L)*SAVERAD
        FRHROW (IL,L) = FRHROW (IL,L) + FRHROL (IL,L)*SAVERAD
        FRKROW (IL,L) = FRKROW (IL,L) + FRKROL (IL,L)*SAVERAD
        FRSROW (IL,L) = FRSROW (IL,L) + FRSROL (IL,L)*SAVERAD
        MLTIROW(IL,L) = MLTIROW(IL,L) + MLTIROL(IL,L)*SAVERAD
        MLTSROW(IL,L) = MLTSROW(IL,L) + MLTSROL(IL,L)*SAVERAD
        RACLROW(IL,L) = RACLROW(IL,L) + RACLROL(IL,L)*SAVERAD
        RAINROW(IL,L) = RAINROL(IL,L)
        SACIROW(IL,L) = SACIROW(IL,L) + SACIROL(IL,L)*SAVERAD
        SACLROW(IL,L) = SACLROW(IL,L) + SACLROL(IL,L)*SAVERAD
        SNOWROW(IL,L) = SNOWROL(IL,L)
        SUBROW (IL,L) = SUBROW (IL,L) + SUBROL (IL,L)*SAVERAD
        SEDIROW(IL,L) = SEDIROW(IL,L) + SEDIROL(IL,L)*SAVERAD
C
        VITERM      = PRESSG(IL)*DSHJ(IL,L)/GRAV
        VAGGROW(IL) = VAGGROW(IL) + VITERM*AGGROL (IL,L)*SAVERAD
        VAUTROW(IL) = VAUTROW(IL) + VITERM*AUTROL (IL,L)*SAVERAD
        VCNDROW(IL) = VCNDROW(IL) + VITERM*CNDROL (IL,L)*SAVERAD
        VDEPROW(IL) = VDEPROW(IL) + VITERM*DEPROL (IL,L)*SAVERAD
        VEVPROW(IL) = VEVPROW(IL) + VITERM*EVPROL (IL,L)*SAVERAD
        VFRHROW(IL) = VFRHROW(IL) + VITERM*FRHROL (IL,L)*SAVERAD
        VFRKROW(IL) = VFRKROW(IL) + VITERM*FRKROL (IL,L)*SAVERAD
        VFRSROW(IL) = VFRSROW(IL) + VITERM*FRSROL (IL,L)*SAVERAD
        VMLIROW(IL) = VMLIROW(IL) + VITERM*MLTIROL(IL,L)*SAVERAD
        VMLSROW(IL) = VMLSROW(IL) + VITERM*MLTSROL(IL,L)*SAVERAD
        VRCLROW(IL) = VRCLROW(IL) + VITERM*RACLROL(IL,L)*SAVERAD
        VSCIROW(IL) = VSCIROW(IL) + VITERM*SACIROL(IL,L)*SAVERAD
        VSCLROW(IL) = VSCLROW(IL) + VITERM*SACLROL(IL,L)*SAVERAD
        VSUBROW(IL) = VSUBROW(IL) + VITERM*SUBROL (IL,L)*SAVERAD
        VSEDIROW(IL)= VSEDIROW(IL)+ VITERM*SEDIROL(IL,L)*SAVERAD
      ENDDO
      ENDDO
#endif
C
C     * INTERPOLATE OXIDANTS TO MODEL LEVELS EVERY TIMESTEP.
C     * FOR IOXTYP=0, THEY ARE ALREADY ON MODEL LEVELS AND DON'T
C     * HAVE TO BE INTERPOLATED.
C
      IF(IOXTYP.EQ.0)                                         THEN
        OHPHS  (IL1:IL2,1:ILEV) = OHROW  (IL1:IL2,1:ILEV)
        H2O2PHS(IL1:IL2,1:ILEV) = H2O2ROW(IL1:IL2,1:ILEV)
        O3PHS  (IL1:IL2,1:ILEV) = O3ROW  (IL1:IL2,1:ILEV)
        NO3PHS (IL1:IL2,1:ILEV) = NO3ROW (IL1:IL2,1:ILEV)
        HNO3PHS(IL1:IL2,1:ILEV) = HNO3ROW(IL1:IL2,1:ILEV)
        NH3PHS (IL1:IL2,1:ILEV) = NH3ROW (IL1:IL2,1:ILEV)
        NH4PHS (IL1:IL2,1:ILEV) = NH4ROW (IL1:IL2,1:ILEV)
      ELSE
C
C       * INTERPOLATE OXIDANTS TO MODEL THERMODYNAMIC LEVELS.
C
        CALL OXP2E(OHPHS,H2O2PHS,O3PHS,NO3PHS,HNO3PHS,NH3PHS,NH4PHS,
     1             OHROW,H2O2ROW,O3ROW,NO3ROW,HNO3ROW,NH3ROW,NH4ROW,
     2             PRESSG,SHJ,LEVOX,ILEV,IL1,IL2,ILG,IOXTYP)
      ENDIF
C
      IF(IOZCHEM.EQ.0)                                         THEN
        OZCHM(IL1:IL2,1:ILEV) = O3PHS(IL1:IL2,1:ILEV)
      ELSE
C
C       * INTERPOLATE CHEMICAL OZONE TO MODEL LEVELS EVERY STEP.
C       * NOTE!!! USE DUMMY ARRAYS SINCE USING SAME OZON13
C       *         ROUTINE AS FOR RADIATION, AND DON'T WANT TO OVERWRITE
C       *         EQUIVILENT ONES USED THERE! ALSO, THE FIRST FIELD
C       *         IN THE CALL TO OZON13 IS "LEV" LEVELS BUT WE WANT
C       *         OZCHM TO HAVE "ILEV" LEVELS, HENCE MUST USE EXTRA
C       *         STEP ON DUMMY OUTPUT ARRAY. FINALLY, NOTE THAT
C       *         THIS IS IOZTYP=4 AND HAS "LEVOZC" LEVELS IRRESPECTIVE
c       *         OF CHOICE FOR "IOZTYP" WHICH APPLIES TO RADIATIVE OZONE.
C
        IOZTYP4=4
        CALL OZON15(DUMMY1,DUMMY2,O3CROW,PRESSG,SHTJ,SHJ,
     1              LEVOZC,LEV,IL1,IL2,ILG,IOZTYP4)
        OZCHM(IL1:IL2,1:ILEV) = DUMMY1(IL1:IL2,2:ILEV+1)
      ENDIF
#if defined (pla)
#if defined (pam)
      CALL XTCHEMPAM(XROW,THROW(1,2),QROW(1,2),
     1               SGPP,DSHJ,SHJ,CSZROW,PRESSG,IAIND,NTRACP,
     2               SFRCROL,OHPHS,H2O2PHS,OZCHM,NO3PHS,
     3               HNO3PHS,NH3PHS,NH4PHS,ISVCHEM,
     4               DOX4ROW,DOXDROW,NOXDROW,ZCLF,ZMRATEP,ZFSNOW,
     5               ZFRAIN,ZMLWC,ZFEVAP,CLRFR,CLRFS,ZFSUBL,ATAU,
     6               ITRWET,ISO2,IDMS,IHPO,KOUNT,DTADV,NLATJ,
     7               SAVERAD,NTRAC,ILG,IL1,IL2,ILEV,LEV        )
#endif
#else
      CALL XTCHEMIE6(XROW,
     1               THROW(1,2),QROW(1,2),ZDETROW,
     2               DSHJ,SHJ,CSZROW,PRESSG,
     3               SFRCROL,OHPHS,H2O2PHS,OZCHM,NO3PHS,
     4               HNO3PHS,NH3PHS,NH4PHS,WDLDROW,WDLBROW,WDLOROW,
     5               WDLSROW,SLO3ROW,SLHPROW,PHLROW,ISVCHEM,
     6               WDL4ROW,WDL6ROW,DEPBROL,DOX4ROW,DOXDROW,NOXDROW,
     7               ZCLF,ZMRATEP,ZFSNOW,ZFRAIN,ZMLWC,ZFEVAP,
     8               CLRFR,CLRFS,ZFSUBL,ITRAC,ITRPHS,ITRWET,
     9               ISO2,IDMS,ISO4,IHPO,ISSA,ISSC,IDUA,IDUC,
     A               IBCO,IBCY,IOCO,IOCY,KOUNT,DTADV,NLATJ,
     B               SAVERAD,NTRAC,ILG,IL1,IL2,ILEV,LEV        )
#endif

C     * ZERO OUT LIQUID/ICE AND CLOUD AMOUNT IN UPPER STRATOSPHERE.

      XROW(IL1:IL2, 1:MSG+1, ILWC) = 0.0
      XROW(IL1:IL2, 1:MSG+1, IIWC) = 0.0
      QLWC(IL1:IL2, 1:LEV1) = 0.0
      QIWC(IL1:IL2, 1:LEV1) = 0.0
      HROW(IL1:IL2, 1:MSG+1) = 0.0
C=======================================================================
C     * STORE TEMPERATURE IN UNOTND PRIOR TO CONVECTION, TO
C     * BE PASSED AS INPUT TO RADIATION WHICH IS CONSISTENT WITH
C     * CLOUD OPTICAL PROPERTIES.
C     * ALSO CALCULATE LAYER THICKNESS TO BE USED IN SEVERAL PLACES.
C
      ROG=RGAS/GRAV
      DO L = 1, ILEV
      DO I = IL1, IL2
         UNOTND(I,L) = THROW(I,L+1)
         DZ    (I,L) = ROG * UNOTND(I,L) * LOG(SHTJ(I,L+1)/SHTJ(I,L))
      ENDDO
      ENDDO
C=======================================================================
C     * SET CLOUDS (DONE EVERY ICSW STEPS).
C
!      IF(LCSW .OR. LCLW)                                            THEN
        CALL CLOUDS18(CCLD, CLDROW, RHROW, CLWROW, CICROW,
     1                WCDW, WCDI, RADEQVW, RADEQVI, CLDCDD, ETA,
     3                SHJ, DZ, QLWC, QIWC, THROW(1,2), HROW(1,2),
     4                ZCLF, ZCDN, SCLFROW, SCDNROW, SLWCROW,
#if defined (pla)
#if defined (pfrc)
     5                PRESSG, TCVROW, BCICFROW,
#else
     5                PRESSG, TCVROW, BCICROW,
#endif
#else
     5                PRESSG, TCVROW, XROW(1,2,IBCY),
#endif
     6                IL1,IL2,ILG,ILEV,LEV,IPAM                       )
C
        CALL CALCANU2(ANU,                                   ! OUTPUT
     1               CCLD, QCWVAR, IL1, IL2, ILG, ILEV, LEV, ! INPUT
     2               MCICA)                                  ! INPUT

!      ENDIF
C
      DO L=1,ILEV
        DO IL=IL1,IL2
          DTODT         = (THROW(IL,L+1)-TPROW(IL,L))*RCDT
          DQODT         = ( QROW(IL,L+1)-QPROW(IL,L))*RCDT
#if defined (tprhsc)
          TTPPROW(IL,L) = TTPPROW(IL,L) + DTODT*SAVERAD
#endif
#if defined (qprhsc)
          QTPPROW(IL,L) = QTPPROW(IL,L) + DQODT*SAVERAD
#endif
        TTPPROL(IL,L) = DTODT
        QTPPROL(IL,L) = DQODT
        ENDDO
      ENDDO
C
#if defined (xprhsc)
      DO N=1,NTRAC
        DO L=1,ILEV
          DO IL=IL1,IL2
            DXODT           = ( XROW(IL,L+1,N)-XPROW(IL,L,N))*RCDT
            XTPPROW(IL,L,N) = XTPPROW(IL,L,N) + DXODT*SAVERAD
          ENDDO
        ENDDO
      ENDDO
#endif
C=======================================================================
#if defined (uprhsc)
      UCROW(IL1:IL2, 1:ILEV) = UROW(IL1:IL2, 1:ILEV)
#endif
#if defined (vprhsc)
      VCROW(IL1:IL2, 1:ILEV) = VROW(IL1:IL2, 1:ILEV)
#endif
C
C     * SET SWITCH TO CONTROL WHETHER CALCULTING COMPONENT TENDENCIES
C     * IN CONV ROUTINE.
C
      IFIZCON = 0
C
#if (defined(tprhsc) || defined(qprhsc) || defined(xprhsc))
      IFIZCON = 1
#endif
C
C     * MASS FLUX CONVERGENCE PENETRATIVE DEEP SCHEME.
C       ----------------------------------------------
C
C     * FIRST SET APPROPRIATE CO2 VALUE IN PPV FOR CHEMISTRY IN
C     * CONVECTION.
C
      CO2_MWG = 44.011
      DO L  = 1,ILEV
      DO IL = IL1, IL2
#if defined (carbon)
#if defined (specified_co2)
         CO2CHM(IL,L)=CO2_PPM
#else
         CO2CHM(IL,L)=(AIR_MWG/CO2_MWG)*XROW(IL,L+1,ICO2)
#endif
#else
         CO2CHM(IL,L)=CO2_PPM
#endif
      ENDDO
      ENDDO
C
C     * UPDATING TFROW TO BE CONSISTENT WITH MODIFIED THROW.
C
      CALL THCAL4 (THROWX,TFROW,THROW(1,2),GTROW,
     1             SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
#if (defined(pla) && defined(pam))
C
C     * SAVE AEROSOL BURDENS BEFORE CONVECTION.
C
      CALL TRBURD (VOABRD1,VBCBRD1,VASBRD1,VMDBRD1,VSSBRD1,XROW,IAIND,
     1             DSHJ,PRESSG,GRAV,NTRAC,NTRACP,IL1,IL2,ILG,ILEV,
     2                   ILEVP1,MSG)
#endif
C
C     * DEEP AND SHALLOW CONVECTION DRIVER.
C
      CALL CONV17(THROW(1,2),QROW(1,2),UROW,VROW,RAINDC,
     1           RAINSC,PRESSG,TCVROW,PBLTROW,DSHJ,SHJ,
     2           SGJ,SHTJ(1,2),SGBJ,TFROW(1,2),WSTROL,
     3           UTENDCV,VTENDCV,SHTJ,XROW,
     4           DQLDT,ZXQL,RGASV,HNO3PHS,NH3PHS,NH4PHS,
     5           CO2CHM,OZCHM,SSO3ROW,SSHPROW,
     6           SDO3ROW,SDHPROW, PHSROW, PHDROW,
     7           CAPEROW, BCDROW, BCSROW, TCDROW, TCSROW,CDCBROW,
     8           CSCBROW,DEPBROL, BCDROL, TCDROL,
     9           WDD4ROW,WDD6ROW,WDS4ROW,WDS6ROW,
     A           CLCVROW,QFXROW,TFXROW,WDDDROW,
     B           WDDBROW,WDDOROW,WDDSROW,WDSDROW,WDSBROW,WDSOROW,
     C           WDSSROW,
     D           CBMFROL,CQFXROW,CHFXROW,SCLFROW,SCDNROW,SLWCROW,
     E           CVMCROW,DMCROW,SMCROW,DMCUROW,DMCDROW,CINHROW,
     F           TPROW,TCROW,QPROW,QCROW,XPROW,XCROW,
     +           CSCBROL, CDCBROL, DMCROL,
     G           ILEV,ILEV-1,LEV,ILG,IL1,IL2,
     H           RGAS,GRAV,CPRES,DELT,DTADV,JLAT,KOUNT,
     I           ISVCHEM,ISVCONV,SAVERAD,IFIZCON,
     J           NTRAC,ITRAC,ITRPHS,ITRCCH,
     K           ISO2,ISO4,IHPO,ISSA,ISSC,IDUA,IDUC,IBCO,IBCY,
     M           IOCO,IOCY,IPAM,LSTAG)
#if (defined(pla) && defined(pam))
C
C     * SAVE AEROSOL BURDENS AFTER CONVECTION.
C
      CALL TRBURD (VOABRD2,VBCBRD2,VASBRD2,VMDBRD2,VSSBRD2,XROW,IAIND,
     1             DSHJ,PRESSG,GRAV,NTRAC,NTRACP,IL1,IL2,ILG,ILEV,
     2                   ILEVP1,MSG)
C
C     * DIAGNOSE VERTICAL INTEGRAL OF CONVECTIVE AEROSOL SOURCES/SINKS.
C
      VOABRD2(IL1:IL2)=(VOABRD2(IL1:IL2)-VOABRD1(IL1:IL2))/(2.*DELT)
      VBCBRD2(IL1:IL2)=(VBCBRD2(IL1:IL2)-VBCBRD1(IL1:IL2))/(2.*DELT)
      VASBRD2(IL1:IL2)=(VASBRD2(IL1:IL2)-VASBRD1(IL1:IL2))/(2.*DELT)
      VMDBRD2(IL1:IL2)=(VMDBRD2(IL1:IL2)-VMDBRD1(IL1:IL2))/(2.*DELT)
      VSSBRD2(IL1:IL2)=(VSSBRD2(IL1:IL2)-VSSBRD1(IL1:IL2))/(2.*DELT)
C
C     * DEPOSITION OF BLACK CARBON.
C
      DEPBROL(IL1:IL2)=MAX(-VBCBRD2(IL1:IL2),0.)
#if defined (xtrapla1)
      DO IL=IL1,IL2
        VOACROW(IL)=VOACROW(IL)+MIN(VOABRD2(IL),0.)*SAVERAD
        VBCCROW(IL)=VBCCROW(IL)+MIN(VBCBRD2(IL),0.)*SAVERAD
        VASCROW(IL)=VASCROW(IL)+MIN(VASBRD2(IL),0.)*SAVERAD
        VMDCROW(IL)=VMDCROW(IL)+MIN(VMDBRD2(IL),0.)*SAVERAD
        VSSCROW(IL)=VSSCROW(IL)+MIN(VSSBRD2(IL),0.)*SAVERAD
      ENDDO
#endif
#endif
C
C     * STORE DETRAINED WATER IN THIS TIMESTEP.
C
      ZDETROW(IL1:IL2, 1:ILEV) = DTADV * DQLDT(IL1:IL2, 1:ILEV)
C
      DO L=1,ILEV
        DO IL=IL1,IL2
#if defined (tprhsc)
          TTPMROW(IL,L) = TTPMROW(IL,L) + TPROW(IL,L)*SAVERAD
          TTPCROW(IL,L) = TTPCROW(IL,L) + TCROW(IL,L)*SAVERAD
#endif
          TXROW  (IL,L) = THROW(IL,L+1)
#if defined (qprhsc)
          QTPMROW(IL,L) = QTPMROW(IL,L) + QPROW(IL,L)*SAVERAD
          QTPCROW(IL,L) = QTPCROW(IL,L) + QCROW(IL,L)*SAVERAD
#endif
          QXROW  (IL,L) = QROW(IL,L+1)
#if defined (uprhsc)
          DUODT         = ( UROW(IL,L  )-UCROW(IL,L))*RCDT
          UTPCROW(IL,L) = UTPCROW(IL,L) + DUODT*SAVERAD
          UXROW  (IL,L) = UROW(IL,L)
#endif
#if defined (vprhsc)
          DVODT         = ( VROW(IL,L  )-VCROW(IL,L))*RCDT
          VTPCROW(IL,L) = VTPCROW(IL,L) + DVODT*SAVERAD
          VXROW  (IL,L) = VROW(IL,L)
#endif
          TTPMROL(IL,L) = TPROW(IL,L)
          TTPCROL(IL,L) = TCROW(IL,L)
          QTPMROL(IL,L) = QPROW(IL,L)
          QTPCROL(IL,L) = QCROW(IL,L)
        ENDDO
      ENDDO
C
#if defined (xprhsc)
      DO N=1,NTRAC
        DO L=1,ILEV
          DO IL=IL1,IL2
            XTPMROW(IL,L,N) = XTPMROW(IL,L,N) + XPROW(IL,L,N)*SAVERAD
            XTPCROW(IL,L,N) = XTPCROW(IL,L,N) + XCROW(IL,L,N)*SAVERAD
            XXROW  (IL,L,N) = XROW (IL,L+1,N)
          ENDDO
        ENDDO
      ENDDO
#endif
C=======================================================================
C     * ACCUMULATE THE LATEST PRECIPITATION RATES (MM S-1 = KG M-2 S-1).
C
      BETA=0.55
      UFAC=0.1*86400.   ! to convert from mm/sec to cm/day
      DO I=IL1,IL2
          RAINDC (I) = MAX (ZERO, RAINDC(I)*1000./DTADV)
          RAINSC (I) = MAX (ZERO, RAINSC(I)*1000./DTADV)
          RAINLS (I) = MAX (ZERO, RAINLS(I))
          RAIN   (I) = RAINLS(I) + RAINDC(I) + RAINSC(I)
          SNOW   (I) = MAX (ZERO, SNOW(I))
          PREROW (I) = RAIN(I) + SNOW(I)
          PCPROW (I) = PCPROW (I) + PREROW(I)*SAVERAD
          PCPCROW(I) = PCPCROW(I) + RAINDC(I)*SAVERAD
          PCPSROW(I) = PCPSROW(I) + RAINSC(I)*SAVERAD
C
          PCP3HROW (I) = PCP3HROW (I) + PREROW(I)*SAVE3HR
          PCPC3HROW(I) = PCPC3HROW(I) + RAINDC(I)*SAVE3HR
          PCPL3HROW(I) = PCPL3HROW(I) + RAINLS(I)*SAVE3HR
          PCPS3HROW(I) = PCPS3HROW(I) + RAINSC(I)*SAVE3HR

C         * SAMPLE THE PRECIPITATION

          PCPROL(I)  = PREROW(I)
          PCPCROL(I) = RAINDC(I)
C
C         * SURFACE WIND SPEED WITH GUSTINESS FACTOR (NOW ONLY
C         * DONE ONCE AND USED ELSEWHERE CONSISTENTLY).
C
          GUST1=BETA*WSTROL(I)
          PCPTMP=MIN( (RAINDC(I)+RAINSC(I))*UFAC , 6.)
          GUST2=LOG(1.+6.69*PCPTMP-0.476*PCPTMP**2)
          GUSTFAC=GUST1**2+GUST2**2
          GUSTROL(I)=SQRT(GUSTFAC)
      ENDDO
C
      IF(ISHF.NE.0)                                       THEN
         SAVEHF         = 1./REAL(ISHF)
         DO I=IL1,IL2
          PCHFROW(I)    = PCHFROW(I) + RAINDC(I)*SAVEHF
          PLHFROW(I)    = PLHFROW(I) + RAINLS(I)*SAVEHF
          PSHFROW(I)    = PSHFROW(I) + RAINSC(I)*SAVEHF
         ENDDO
      ENDIF
#if defined (carbon)
#if defined (specified_co2)
        XROW(1:ILG,2:ILEV+1,ICO2) = RMCO2
#endif
#endif


C=======================================================================
C     * COMPUTE THE CLOUD SUBCOLUMNS AND PROPERTIES EVERY TIMESTEP.
C       ONLY USED TO COMPUTE THE VERTICALLY INTEGRATED OPTICAL THICKNESS
C       AT 550 NM AS NEEDED BY THE OCEAN ALBEDO SCHEME.
C       OTHER CLOUD FIELD DIAGNOSTICS COMPUTED AT RADIATION TIMESTEP.

#if (defined(use_mcica) || defined(use_cosp))
C     * HAVE THE RANDOM NUMBER GENERATOR PRODUCE A FEW NUMBERS BEFORE WE
C     * START TO USE IT.  JUST TO AVOID POTENTIAL ISSUES IN THE FIRST
C     * FEW NUMBERS.

         DO II = 1, 30
            CALL KISSVEC(ISEEDROW(1,1),ISEEDROW(1,2),
     1                   ISEEDROW(1,3),ISEEDROW(1,4),
     2                   RANDUMB,IL1,IL2,ILG)
         END DO

C        * DEFINE THE INFORMATION NEEDED TO DESCRIBE THE SUBGRID-SCALE
C        * CLOUDS, I.E., DECORRELATION LENGTHS AND HORIZONTAL
C        * INHOMOGENEITY.
C
         MTOP = 1
         CALL PREP_CLD_GEN2(SIGMA_QCW, RLC_CF, RLC_CW, ! OUTPUT
     1                      ANU,                       ! INPUT
     2                      IL1, IL2, ILG, ILEV)
C
C        * CALL THE STOCHASTIC CLOUD GENERATOR.
C
         CALL CLD_GEN_DRIVER3(NCLDY, CLW_SUB, CIC_SUB,   ! OUTPUT
     1                        RLC_CF, RLC_CW, SIGMA_QCW, ! INPUT
     2                        IPPH, IOVERLAP,            ! INPUT
     3                        CLDROW, SHJ, SHTJ, CLWROW, CICROW,
     4                        UNOTND, PRESSG, ISEEDROW,
     5                        IL1, IL2, ILG, ILEV, LEV, NXLOC, MTOP)

C        * ALTHOUGH IT WILL INCREASE THE MEMORY USAGE A BIT,
C        * COMPUTE THE CLOUD PARTICLE SIZES FOR THE CLOUD IN EACH
C        * SUBCOLUMN GENERATED BY THE CLOUD GENERATOR. THIS INSTEAD
C        *  OF RECOMPUTING THE PARTICLE SIZE WITHIN THE ISCCP
C        * SIMULATOR AND THE MCICA RADIATION CODE.  WILL MAKE IT EASIER
C        * TO KEEP TRACK OF WHAT WE ARE DOING.

         CALL CLD_PARTICLE_SIZE_CLD_GEN2(REL_SUB, REI_SUB,        ! OUTPUT
     1                                   CLDCDD, RADEQVW, RADEQVI, ! INPUT
     2                                   CLW_SUB, CIC_SUB,
     3                                   IL1, IL2, ILG, ILEV, LEV,
     4                                   NXLOC, IPPH_RE)

#endif


C=======================================================================
C     * INTERPOLATE RADIATIVE OZONE TO MODEL LEVELS EVERY RADIATION STEP.
C
      IF(LCSW .OR. LCLW)                                            THEN
        CALL OZON15(OZPHS,OZTOP,OZROW,PRESSG,SHTJ,SHJ,
     1              LEVOZ,LEV,IL1,IL2,ILG,IOZTYP)
C
#if defined (explvol)
      IF (IVTAU .EQ. 2) THEN
C=======================================================================
C     * INTERPOLATE ETHZ STRATOSPHERIC AEROSOLS TO MODEL LEVELS EVERY
C     * RADIATION STEP.
C
         CALL INT_VERT_STRAT_AEROSOL_ETH(SW_EXT_SA, ! OUTPUT
     &                                   SW_SSA_SA,
     &                                   SW_G_SA,
     &                                   LW_ABS_SA,
     &                                   W055_VTAU_SA_ROL,
     &                                   W110_VTAU_SA_ROL,
     &                                   W055_EXT_GCM_SA_ROL,
     &                                   W110_EXT_GCM_SA_ROL,
     &                                   SW_EXT_SA_ROW, ! INPUT
     &                                   SW_SSA_SA_ROW,
     &                                   SW_G_SA_ROW,
     &                                   LW_EXT_SA_ROW,
     &                                   LW_SSA_SA_ROW,
     &                                   W055_EXT_SA_ROW,
     &                                   W110_EXT_SA_ROW,
     &                                   PRESSURE_SA_ROW,
     &                                   SHTJ,
     &                                   SHJ,
     &                                   DZ,
     &                                   TROPROW,
     &                                   PRESSG,
     &                                   ILG,
     &                                   IL1,
     &                                   IL2,
     &                                   LEV,
     &                                   ILEV,
     &                                   LEVSA,
     &                                   NBS,
     &                                   NBL)
      END IF

#endif

#if defined (mamchem)
#ifndef mam
C
C       * ABORT BECAUSE OF INCONSISTENT MAM UPDATE DIRECTIVES!!!
C
        CALL XIT('PHYSICI',-30)
#endif
#endif
C
#if (defined(use_mcica) || defined(use_cosp))

#if (defined(xtrals))
! Compute the 3D cloud microphysical properties
      CALL CLOUD_PROPS_3D(RLIQROL,RICEROL,CLIQROL, ! OUTPUT
     1                    CICEROL,RLNCROL,
     2                    CLW_SUB, CIC_SUB, REL_SUB,   ! INPUT
     3                    REI_SUB, CLDCDD,
     4                    CLDWATMIN, ILG, IL1, IL2, ILEV,
     5                    NXLOC)

! Compute the cloud top effective radius for liquid and ice clouds

      CALL CLOUD_TOP_PROPS(RELIQROL,REICEROL,CLDLIQROL, ! OUTPUT
     1                     CLDICEROL,CTLNCROL,
     2                     CLLNCROL,
     2                     CLW_SUB, CIC_SUB, REL_SUB,   ! INPUT
     3                     REI_SUB, CLDCDD, DZ,
     4                     CLDWATMIN, ILG, IL1, IL2, ILEV,
     5                     NXLOC)
#endif
#if defined (use_mcica)
      CALL TOTAL_CLD_FRAC2(CLDTROL,CLDOROL,CLWTROL,CICTROL,       ! OUTPUT
     1                    CLW_SUB, CIC_SUB, REL_SUB, REI_SUB, DZ, ! INPUT
     2                    CLDWATMIN, ILG, IL1, IL2, ILEV, NXLOC)
#endif
#endif
#ifndef use_mcica
C
C     * COPY CLDTROL INTO CLDOROL SINCE EQUIVILENT CALCULATIONS
C     * CANNOT BE EASILY REPRODUCED IN A NON-MCICA WORLD.
C
      DO IL = IL1, IL2
         CLDOROL(IL)=CLDTROL(IL)
      END DO ! IL
#endif
C====================================================================
C       * RADIATION CALCULATIONS (ONLY DONE EVERY ICSW STEPS).
C
C     * FILL THE GHG ROX VARIABLES WITH MASS MIXING RATIOS FROM THE
C     * /TRACER/ COMMON BLOCK. THIS IS A TEMPORARY KLUDGE TO GET 3D
C     * VALUES OF GHG VARIABLES INTO THE RADIATION. ONCE THE RADIATION
C     * HAS BEEN TESTED AND THE NEED FOR ADVECTED CO2 ETC ARISES, SOME
C     * OR ALL OF THESE ARRAYS NEED TO BE CONVERTED TO TRACERS.
C
      CO2ROX (1:ILG,1:ILEV) = RMCO2
      CH4ROX (1:ILG,1:ILEV) = RMCH4
      N2OROX (1:ILG,1:ILEV) = RMN2O
      F11ROX (1:ILG,1:ILEV) = RMF11
      F12ROX (1:ILG,1:ILEV) = RMF12
      F113ROX(1:ILG,1:ILEV) = RMF113
      F114ROX(1:ILG,1:ILEV) = RMF114
#if defined (carbon)
#if defined decoupled_rad_co2
C     FOR C4MIP BIOGEOCHEMICALLY COUPLED SIMULATION RADIATION SEES PI CO2 OF 284.317 PPM
C     I.E. RADIATION IS DECOUPLED
      CO2ROX(IL1:IL2,1:ILEV) = 284.317*1.5188126*1.E-6
#else
      CO2ROX(IL1:IL2,1:ILEV) = XROW(IL1:IL2,2:ILEV+1,ICO2)
#endif
#endif
C
#if defined (radforce)
      IRADFORCE=1
#else
      IRADFORCE=0
#endif
#if defined(rad_flux_profs)
      IRAD_FLUX_PROFS = 1 ! Save radiative flux profiles
#else
      IRAD_FLUX_PROFS = 0 ! Don't save radiative flux profiles
#endif

      IACTIVE_RT = 1
C
C
C     * UPDATING TFROW TO BE CONSISTENT WITH MODIFIED THROW.
C
      CALL THCAL4 (THROWX,TFROW,UNOTND,GTROW,
     1             SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
#if defined (pla)
#if defined (pfrc)
#if defined (amradfrc)
      AERIN(:,:,1)=AMLDFROW
      AERIN(:,:,2)=REAMFROW
      AERIN(:,:,3)=VEAMFROW
      AERIN(:,:,4)=FR1FROW
      AERIN(:,:,5)=FR2FROW
#else
      AERIN(:,:,1)=AMLDROW
      AERIN(:,:,2)=REAMROW
      AERIN(:,:,3)=VEAMROW
      AERIN(:,:,4)=FR1ROW
      AERIN(:,:,5)=FR2ROW
#endif
#if defined (ssradfrc)
      AERIN(:,:,6)=SSLDFROW
      AERIN(:,:,7)=RESSFROW
      AERIN(:,:,8)=VESSFROW
#else
      AERIN(:,:,6)=SSLDROW
      AERIN(:,:,7)=RESSROW
      AERIN(:,:,8)=VESSROW
#endif
#if defined (dsradfrc)
      AERIN(:,:,9)=DSLDFROW
      AERIN(:,:,10)=REDSFROW
      AERIN(:,:,11)=VEDSFROW
#else
      AERIN(:,:,9)=DSLDROW
      AERIN(:,:,10)=REDSROW
      AERIN(:,:,11)=VEDSROW
#endif
#if defined (bcradfrc)
      AERIN(:,:,12)=BCLDFROW
      AERIN(:,:,13)=REBCFROW
      AERIN(:,:,14)=VEBCFROW
#else
      AERIN(:,:,12)=BCLDROW
      AERIN(:,:,13)=REBCROW
      AERIN(:,:,14)=VEBCROW
#endif
#if defined (ocradfrc)
      AERIN(:,:,15)=OCLDFROW
      AERIN(:,:,16)=REOCFROW
      AERIN(:,:,17)=VEOCFROW
#else
      AERIN(:,:,15)=OCLDROW
      AERIN(:,:,16)=REOCROW
      AERIN(:,:,17)=VEOCROW
#endif
#else
      AERIN(:,:,1)=AMLDROW
      AERIN(:,:,2)=REAMROW
      AERIN(:,:,3)=VEAMROW
      AERIN(:,:,4)=FR1ROW
      AERIN(:,:,5)=FR2ROW
      AERIN(:,:,6)=SSLDROW
      AERIN(:,:,7)=RESSROW
      AERIN(:,:,8)=VESSROW
      AERIN(:,:,9)=DSLDROW
      AERIN(:,:,10)=REDSROW
      AERIN(:,:,11)=VEDSROW
      AERIN(:,:,12)=BCLDROW
      AERIN(:,:,13)=REBCROW
      AERIN(:,:,14)=VEBCROW
      AERIN(:,:,15)=OCLDROW
      AERIN(:,:,16)=REOCROW
      AERIN(:,:,17)=VEOCROW
#endif
#else
      AERIN(:,:,1)=XROW(:,2:ILEV+1,ISO4)
      AERIN(:,:,2)=XROW(:,2:ILEV+1,ISSA)
      AERIN(:,:,3)=XROW(:,2:ILEV+1,ISSC)
      AERIN(:,:,4)=XROW(:,2:ILEV+1,IDUA)
      AERIN(:,:,5)=XROW(:,2:ILEV+1,IDUC)
      AERIN(:,:,6)=XROW(:,2:ILEV+1,IBCO)
      AERIN(:,:,7)=XROW(:,2:ILEV+1,IBCY)
      AERIN(:,:,8)=XROW(:,2:ILEV+1,IOCO)
      AERIN(:,:,9)=XROW(:,2:ILEV+1,IOCY)
#endif
      ITILERAD=1
      IF(ITILERAD.EQ.0)    CALL XIT('PHYSICI',-15)
      CALL RADDRIV10(HRSROW, HRLROW, HRSCROW, HRLCROW,
     1              HRSH2OROW, HRSO3ROW, HRSCO2ROW, HRSO2ROW, HRSCH4ROW,
     2              HRLH2OROW, HRLO3ROW, HRLCO2ROW, HRLCH4ROW,HRLN2OROW,
     +              FSAUROL,FSADROL,FLAUROL,FLADROL,
     +              FSCUROL,FSCDROL,FLCUROL,FLCDROL,
     4              FSGROL, FSDROL, FSFROL, FSVROL, FSIROL,
     5              FDLROL, FLGROL, FDLCROL, CSBROL, CLBROL,
     6              FSRROL, FSRCROL, OLRROL, OLRCROL,
     7              PARROL, CSDROL, CSFROL, FSLOROL,
     8              FSAMROL, FLAMROL, FSOROL,
     +              FSDBROL, FSFBROL, CSDBROL, CSFBROL, FSSBROL,
     +              FSSCBROL,WRKAROL,WRKBROL,
     +              FSGROT, FSDROT, FSFROT, FSVROT, FSIROT,
     +              FDLROT, FLGROT, FDLCROT, CSBROT, CLBROT,
     +              PARROT, CSDROT, CSFROT,
     +              FSDBROT, FSFBROT, CSDBROT, CSFBROT, FSSBROT,
     +              FSSCBROT,TBNDROL,EA55ROL,
     9              SHTJ, TFROW, SHJ, DSHJ, DZ, UNOTND, OZPHS(1,2),
     A              QC, CO2ROX, CH4ROX, N2OROX,
     B              F11ROX, F12ROX, F113ROX, F114ROX,
     6              CCLD, RHC, ANU, ETA, AERIN, IDIMR, IPAM,
     H         EXB1ROL,EXB2ROL,EXB3ROL,EXB4ROL,EXB5ROL,EXBTROL,
     I         ODB1ROL,ODB2ROL,ODB3ROL,ODB4ROL,ODB5ROL,ODBTROL,ODBVROL,
     J         OFB1ROL,OFB2ROL,OFB3ROL,OFB4ROL,OFB5ROL,OFBTROL,
     L         ABB1ROL,ABB2ROL,ABB3ROL,ABB4ROL,ABB5ROL,ABBTROL,
     M         EXS1ROL,EXS2ROL,EXS3ROL,EXS4ROL,EXS5ROL,EXSTROL,
     N         ODS1ROL,ODS2ROL,ODS3ROL,ODS4ROL,ODS5ROL,ODSTROL,ODSVROL,
     O         OFS1ROL,OFS2ROL,OFS3ROL,OFS4ROL,OFS5ROL,OFSTROL,
     Q         ABS1ROL,ABS2ROL,ABS3ROL,ABS4ROL,ABS5ROL,ABSTROL,
     R              ISVAOD,IMAM,
     S              SALBROL, CSALROL, PRESSG, GTROW, OZTOP, CSZROW,
     T              SOLV, IEXPLVOL, IVTAU, VTAUROW, TROPROW,
     &              SW_EXT_SA, SW_SSA_SA, SW_G_SA, LW_ABS_SA,
     U              EMISROW, CLDTROL, RADJ, WCDW,
     V              REL_SUB, REI_SUB, CLW_SUB, CIC_SUB, NCLDY,
     W              SALBROT, CSALROT, EMISROT, GTROT, FAREROT,
     X              COLNUM_SW, COLNUM_LW, MAX_SAM, ISEEDROW,
     Y              LCSW, LCLW, IL1, IL2, ILG, ILEV, LEV, NXLOC, IM,
     Z              SOLAR_C, CLDWATMIN, IVERS, JLAT, KOUNT,
     +              MCICA, IRADFORCE, IRAD_FLUX_PROFS, IACTIVE_RT,
     +              ITILERAD)
C
#if defined (use_cosp)
      ICERES(IL1:IL2) = 1
      Iswath          = 0
      IF (LSCOSP) THEN
         CALL COSP_SIM_DRIVER(CLW_SUB, ! CLOUD LIQUID WATER   (SUBCOLUMN INPUT)
     +                        CIC_SUB,   ! CLOUD ICE WATER
     +                        REL_SUB,   ! LIQUID PARTICLE SIZES
     +                        REI_SUB,   ! ICE PARTICLE SIZES
     +                        TFROW,     ! INTERFACE TEMPERATURES
     +                        RMIXROL,   ! RAIN MIXING RATIOS   (3D INPUT)
     +                        SMIXROL,   ! SNOW MIXING RATIOS
     +                        RREFROL,   ! MEAN RAIN PARTICLE SIZE
     +                        SREFROL,   ! MEAN SNOW PARTICLE SIZE
     +                        QC,        ! SPECIFIC HUMIDITY
     +                        HROW(1,2), ! RELATIVE HUMIDITY
     +                        UNOTND,    ! TEMPERATURE CONSISTENT WITH RADIATION
     +                        OZPHS(1,2),! OZONE
     +                        SHJ,
     +                        SHTJ,
     +                        CLDCDD,    ! LIQUID CLOUD DROPLET NUMBER CONCENTRATION
     +                        PHISROW,   ! GEOPOTENTIAL HEIGHT OF SURFACE
     +                        PRESSG,    ! SURFACE PRESSURE ! 2D INPUT
     +                        CSZROW,    ! COSINE OF SOLAR ZENITH ANGLE
     +                        GTROW,     ! SURFACE TEMPERATURE
     +               FAREROT(:,IOWAT),   ! OPEN OCEAN FRACTION
     +                        EMISROW,   ! SURFACE EMISSIVITY
     +                        RADJ,      ! LATITUDE IN RADIANS
     +                        DLONROW,   ! LONGITIDE IN DEGREES
     +                        ICERES,      ! FLAG THAT GRIDBOX UNDER SWATH
     +                        LLIDAR,    ! LIDAR VERTICAL GRID
     +                        LRADAR,    ! RADAR VERTICAL GRID
     +                        LLIDARTEMP,! LIDAR TEMPERATURE GRID
     +                        IL1,       ! SIZES, CUTOFFS AND FLAGS
     +                        IL2,
     +                        ILG,
     +                        ILEV,
     +                        LEV,
     +                        NXLOC,
     +                        JLAT,
     +                        NSUBCOL,
     +                        CLDWATMIN,
     +                        SAVECOSP,
     +                        Iswath)

! Accumulate non-standard fields used by COSP

         DO K = 1, ILEV
            DO IL = IL1, IL2
               RMIXROW(IL,K) = RMIXROW(IL,K)+RMIXROL(IL,K)*SAVECOSP
               SMIXROW(IL,K) = SMIXROW(IL,K)+SMIXROL(IL,K)*SAVECOSP
               RREFROW(IL,K) = RREFROW(IL,K)+RREFROL(IL,K)*SAVECOSP
               SREFROW(IL,K) = SREFROW(IL,K)+SREFROL(IL,K)*SAVECOSP
            END DO
         END DO
      END IF
#endif
#if defined (mam)
C
C     * SINCE VICTOR HAS NOT TREAT CH4, PUT IT INTO HRSH2O(J,K,3) FOR NOW.
C     * WHEN/IF HE DOES, REMOVE THIS LOOP AND PASS IN HRSCH4 (NOT PASSED
C     * CURRENTLY!).
C
      DO L=1,ILEV
      DO I=IL1,IL2
        HRSH2OROW(I,L,3) = HRSH2OROW(I,L,3) + HRSCH4ROW(I,L)
      ENDDO
      ENDDO
C
C     * STORE CORRELATED-K ("LTE") HEATING RATES INTO WORK ARRAYS TO
C     * BE SUBSEQUENTLY USED TO CALCULATED NON-LTE VERTICALLY-INTEGRATED
C     * HEATING.
C
      DO L=1,ILEV
      DO IL=IL1,IL2
        HRSLTE(IL,L)=HRSROW(IL,L)
        HRLLTE(IL,L)=HRLROW(IL,L)
      ENDDO
      ENDDO
C
C     * UPDATING TFROW TO BE CONSISTENT WITH MODIFIED THROW.
C
      CALL THCAL4 (THROWX,TFROW,UNOTND,GTROW,
     1             SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
C
      CALL MAMRAD4(HRSROW, HRLROW,
     1             HRSH2OROW, HRSO3ROW, HRSCO2ROW, HRSO2ROW,
     2             HRLH2OROW, HRLO3ROW, HRLCO2ROW, HRLCH4ROW, HRLN2OROW,
     3             UNOTND, CSZROW,
     4             XVF, PVF, O2VF, CN2VF, OVF, AMUVF,
     5             CPVF, GVF, CO2VF,
     6             EFFH, EFFSRC, TO2, EFFO2NIR,
     7             X1CHEM, X2CHEM, DXCHEM, WCHEM, K1CHEM,
     8             WWVS2, WWVS3, WCO2S, WCO2ST,
     9             WWVL3, WCH4L, WO3L, K1CO2S, K2CO2S,
     A             PDR, PCD, IDR, ICD,
     B             CO2_PPM, ILEV, ILG, IL1, IL2)
C
C     * INTEGRATE IN VERTICAL THE DIFFERENCE BETWEEN RESULTING {HRS,HRL}
C     * AND VALUES STORED BEFORE MAM RADIATION, TO GET ATMOSPHERIC
C     * ABSORPTION DUE TO NON-LTE FOR BUDGET PURPOSES.
C
      DO IL=IL1,IL2
        FSANROL(IL) = DSHJ(IL,1) * (HRSROW(IL,1)-HRSLTE(IL,1))
        FLANROL(IL) = DSHJ(IL,1) * (HRLROW(IL,1)-HRLLTE(IL,1))
      ENDDO
C
C     * PROCESS REMAINING LEVELS AND ACCUMULATE SIGMA VERTICAL INTEGRALS.
C
      DO L=2,ILEV
      DO IL=IL1,IL2
        FSANROL(IL) = FSANROL(IL)+DSHJ(IL,L)*(HRSROW(IL,L)-HRSLTE(IL,L))
        FLANROL(IL) = FLANROL(IL)+DSHJ(IL,L)*(HRLROW(IL,L)-HRLLTE(IL,L))
      ENDDO
      ENDDO
#else
C
C     * ZERO OUT FIELD REPRESENTING NON-LTE RADIATION ABSORBED FLUX, SO
C     * THAT SUBSEQUENT VERTICAL INTEGRAL OF THESE FIELDS WORK TRANSPARENTLY
C     * WITH/WITHOUT NON-LTE RADIATION.
C
      DO L=1,ILEV
      DO IL=IL1,IL2
        FSANROL(IL) = 0.
        FLANROL(IL) = 0.
      ENDDO
      ENDDO
#endif
#if defined (radforce)
C
C       * Do extra radiation calculations to determine the lw/sw
C       * clear/all sky radiative fluxes associated with a specified
C       * perturbation, holding all other variables as they were in
C       * the first radiation calculation
C
        DO NRF=1,NRFP
          !--- use temporary space for the following variables so that values
          !--- determined from the first radiation call are not overwitten
          FSDROL_R(:) = 0.0
          FSFROL_R(:) = 0.0
          FSVROL_R(:) = 0.0
          FSIROL_R(:) = 0.0
          PARROL_R(:) = 0.0
          CSDROL_R(:) = 0.0
          CSFROL_R(:) = 0.0
          HRSCO2ROW_R(:,:)   = 0.0
          HRSCH4ROW_R(:,:)   = 0.0
          HRLO3ROW_R (:,:)   = 0.0
          HRLCH4ROW_R(:,:)   = 0.0
          HRLN2OROW_R(:,:)   = 0.0
          HRSO3ROW_R (:,:,:) = 0.0
          HRSH2OROW_R(:,:,:) = 0.0
          HRLH2OROW_R(:,:,:) = 0.0
          HRSO2ROW_R (:,:,:) = 0.0
          HRLCO2ROW_R(:,:,:) = 0.0
          FSAMROL_R(:) = 0.0
          FLAMROL_R(:) = 0.0

          !--- assign thermodynamic mid layer (THROW_R) and layer interface
          !--- (TFROW_R) temperatures for the current RF perturbation
          IF (RF_ADJ) THEN
            !--- Adjusted radiative forcing
            !--- Add T_* - T_o to the current control temp
            !--- using WRK_R as temporary space
            WRK_R(IL1:IL2,1:ILEV) = UNOTND(IL1:IL2,1:ILEV)
     1                            + RDTROM_R(IL1:IL2,1:ILEV,NRF)
            CALL THCAL4 (THROW_R, TFROW_R, WRK_R, GTROW,
     1                   SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
          ELSE
            CALL THCAL4 (THROW_R, TFROW_R, UNOTND, GTROW,
     1                   SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
          ENDIF

          !--- get ghg concentrations for this scenario type
          CALL GHG_SCENARIO3(RF_SCENARIO,NRF,CURR_GHG,NGHG)
C
          DO L=1,ILEV+1
          DO IL=IL1,IL2
            XRSO4_R(IL,L)=XROW(IL,L,ISO4)*RMSO4
            XRBCO_R(IL,L)=XROW(IL,L,IBCO)*RMBCO
            XRBCY_R(IL,L)=XROW(IL,L,IBCY)*RMBCY
            XROCO_R(IL,L)=XROW(IL,L,IOCO)*RMOCO
            XROCY_R(IL,L)=XROW(IL,L,IOCY)*RMOCY
            XRSSA_R(IL,L)=XROW(IL,L,ISSA)*RMSSA
            XRSSC_R(IL,L)=XROW(IL,L,ISSC)*RMSSC
            XRDUA_R(IL,L)=XROW(IL,L,IDUA)*RMDUA
            XRDUC_R(IL,L)=XROW(IL,L,IDUC)*RMDUC
          ENDDO
          ENDDO
C
          !--- convert these ghg concentrations to mixing ratios
          IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'AERORF') THEN
             CALL SET_MMR(CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM,
     1                    F12_PPM, F113_PPM, F114_PPM)
          ELSE
             CALL SET_MMR(CO2_PPM_T, CH4_PPM_T, N2O_PPM_T, F11_PPM_T,
     1                    F12_PPM_T, F113_PPM_T, F114_PPM_T)
          END IF
C
C         * FILL THE GHG ROX VARIABLES WITH MASS MIXING RATIOS FROM THE
C         * /TRACER/ COMMON BLOCK. THIS IS A TEMPORARY KLUDGE TO GET 3D
C         * VALUES OF GHG VARIABLES INTO THE RADIATION. ONCE THE RADIATION
C         * HAS BEEN TESTED AND THE NEED FOR ADVECTED CO2 ETC ARISES, SOME
C         * OR ALL OF THESE ARRAYS NEED TO BE CONVERTED TO TRACERS.
C
          CO2ROX (1:ILG,1:ILEV) = RMCO2
          CH4ROX (1:ILG,1:ILEV) = RMCH4
          N2OROX (1:ILG,1:ILEV) = RMN2O
          F11ROX (1:ILG,1:ILEV) = RMF11
          F12ROX (1:ILG,1:ILEV) = RMF12
          F113ROX(1:ILG,1:ILEV) = RMF113
          F114ROX(1:ILG,1:ILEV) = RMF114

          !--- PARROL (photosynthetic active radiation) is assigned in raddriv6
          !--- and gets carried between calls to physics via pack/unpack but is
          !--- zeroed each time it goes into raddriv5 and it does not appear
          !--- to be used elsewhere in the code. Use a temp variable PARROL_R
          !--- for this call just to be safe.

          IACTIVE_RT = 0
#ifndef pla
          AERIN(:,:,1)=XRSO4_R(:,2:ILEV+1)
          AERIN(:,:,2)=XRSSA_R(:,2:ILEV+1)
          AERIN(:,:,3)=XRSSC_R(:,2:ILEV+1)
          AERIN(:,:,4)=XRDUA_R(:,2:ILEV+1)
          AERIN(:,:,5)=XRDUC_R(:,2:ILEV+1)
          AERIN(:,:,6)=XRBCO_R(:,2:ILEV+1)
          AERIN(:,:,7)=XRBCY_R(:,2:ILEV+1)
          AERIN(:,:,8)=XROCO_R(:,2:ILEV+1)
          AERIN(:,:,9)=XROCY_R(:,2:ILEV+1)
#else
#ifdef pam
      IF ( NINT(RMSO4I)==1 .AND. NINT(RMBCI)==1
     1                                      .AND. NINT(RMOCI)==1 ) THEN
        AERIN(:,:,1)=AMLDROW
        AERIN(:,:,2)=REAMROW
        AERIN(:,:,3)=VEAMROW
        AERIN(:,:,4)=FR1ROW
        AERIN(:,:,5)=FR2ROW
      ELSE IF ( NINT(RMSO4I)==0 .AND. NINT(RMBCI)==0
     1                                      .AND. NINT(RMOCI)==0 ) THEN
        AERIN(:,:,1)=0.
        AERIN(:,:,2)=REAMROW
        AERIN(:,:,3)=VEAMROW
        AERIN(:,:,4)=FR1ROW
        AERIN(:,:,5)=FR2ROW
      ELSE IF ( NINT(RMSO4I)==0 .AND. NINT(RMBCI)==1
     1                                      .AND. NINT(RMOCI)==1 ) THEN
        AERIN(:,:,1)=SULIROW
        AERIN(:,:,2)=RSUIROW
        AERIN(:,:,3)=VSUIROW
        AERIN(:,:,4)=F1SUROW
        AERIN(:,:,5)=F2SUROW
      ELSE IF ( NINT(RMSO4I)==1 .AND. NINT(RMBCI)==0
     1                                      .AND. NINT(RMOCI)==1 ) THEN
        AERIN(:,:,1)=BCLIROW
        AERIN(:,:,2)=RBCIROW
        AERIN(:,:,3)=VBCIROW
        AERIN(:,:,4)=F1BCROW
        AERIN(:,:,5)=F2BCROW
      ELSE IF ( NINT(RMSO4I)==1 .AND. NINT(RMBCI)==1
     1                                      .AND. NINT(RMOCI)==0 ) THEN
        AERIN(:,:,1)=OCLIROW
        AERIN(:,:,2)=ROCIROW
        AERIN(:,:,3)=VOCIROW
        AERIN(:,:,4)=F1OCROW
        AERIN(:,:,5)=F2OCROW
      ELSE
        CALL XIT('PHYSICI',-41)
      ENDIF
      AERIN(:,:,6)=SSLDROW*RMSS
      AERIN(:,:,7)=RESSROW*RMSS
      AERIN(:,:,8)=VESSROW*RMSS
      AERIN(:,:,9)=DSLDROW*RMDU
      AERIN(:,:,10)=REDSROW*RMDU
      AERIN(:,:,11)=VEDSROW*RMDU
      AERIN(:,:,12)=BCLDROW*RMBC
      AERIN(:,:,13)=REBCROW*RMBC
      AERIN(:,:,14)=VEBCROW*RMBC
      AERIN(:,:,15)=OCLDROW*RMOC
      AERIN(:,:,16)=REOCROW*RMOC
      AERIN(:,:,17)=VEOCROW*RMOC
#else
      IF ( NINT(RMSO4I)==1 .AND. NINT(RMBCI)==1
     1                                      .AND. NINT(RMOCI)==1 ) THEN
        AERIN(:,:,1)=AMLDFROW
        AERIN(:,:,2)=REAMFROW
        AERIN(:,:,3)=VEAMFROW
        AERIN(:,:,4)=FR1FROW
        AERIN(:,:,5)=FR2FROW
      ELSE IF ( NINT(RMSO4I)==0 .AND. NINT(RMBCI)==0
     1                                      .AND. NINT(RMOCI)==0 ) THEN
        AERIN(:,:,1)=0.
        AERIN(:,:,2)=REAMFROW
        AERIN(:,:,3)=VEAMFROW
        AERIN(:,:,4)=FR1FROW
        AERIN(:,:,5)=FR2FROW
      ELSE
        CALL XIT('PHYSICI',-42)
      ENDIF
      AERIN(:,:,6)=SSLDFROW*RMSS
      AERIN(:,:,7)=RESSFROW*RMSS
      AERIN(:,:,8)=VESSFROW*RMSS
      AERIN(:,:,9)=DSLDFROW*RMDU
      AERIN(:,:,10)=REDSFROW*RMDU
      AERIN(:,:,11)=VEDSFROW*RMDU
      AERIN(:,:,12)=BCLDFROW*RMBC
      AERIN(:,:,13)=REBCFROW*RMBC
      AERIN(:,:,14)=VEBCFROW*RMBC
      AERIN(:,:,15)=OCLDFROW*RMOC
      AERIN(:,:,16)=REOCFROW*RMOC
      AERIN(:,:,17)=VEOCFROW*RMOC
#endif
#endif


C For "VOL" radiative forcing zero out the optical properties

          IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'VOL') THEN
             SW_EXT_SA_R(:,:,:)  = 0.0
             SW_SSA_SA_R(:,:,:)  = 0.0
             SW_G_SA_R(:,:,:)    = 0.0
             LW_ABS_SA_R(:,:,:)  = 0.0

             VTAUROW_R(:)        = 0.0
          ELSE
             SW_EXT_SA_R(:,:,:)  = SW_EXT_SA(:,:,:)
             SW_SSA_SA_R(:,:,:)  = SW_SSA_SA(:,:,:)
             SW_G_SA_R(:,:,:)    = SW_G_SA(:,:,:)
             LW_ABS_SA_R(:,:,:)  = LW_ABS_SA(:,:,:)

             VTAUROW_R(:)        = VTAUROW(:)
          ENDIF

C For the "GHAN" radiative forcing zero out AERIN (no aerosols, "clean-clear" forcing).
C If "4XCO2_GHAN" and NRF=2 the zero out AERIN

          IF (TRIM(ADJUSTL(RF_SCENARIO)).EQ.'GHAN') THEN
             AERIN(:,:,:) = 0.0

! Stratospheric (volcanic) aerosols
             SW_EXT_SA_R(:,:,:)  = 0.0
             SW_SSA_SA_R(:,:,:)  = 0.0
             SW_G_SA_R(:,:,:)    = 0.0
             LW_ABS_SA_R(:,:,:)  = 0.0

             VTAUROW_R(:)        = 0.0
          END IF

          IF (TRIM(ADJUSTL(RF_SCENARIO)) .EQ. '4XCO2_GHAN' .AND.
     +        NRF .EQ. 2) THEN
             AERIN(:,:,:) = 0.0

! Stratospheric (volcanic) aerosols
             SW_EXT_SA_R(:,:,:)  = 0.0
             SW_SSA_SA_R(:,:,:)  = 0.0
             SW_G_SA_R(:,:,:)    = 0.0
             LW_ABS_SA_R(:,:,:)  = 0.0

             VTAUROW_R(:)        = 0.0
          END IF

      ITILERAD=1

          CALL RADDRIV10(HRSROW_R(1,1,NRF), HRLROW_R(1,1,NRF),
     +                   HRSCROW_R(1,1,NRF), HRLCROW_R(1,1,NRF),
     1              HRSH2OROW_R, HRSO3ROW_R, HRSCO2ROW_R,
     2              HRSO2ROW_R,  HRSCH4ROW_R,
     3              HRLH2OROW_R, HRLO3ROW_R, HRLCO2ROW_R,
     4              HRLCH4ROW_R, HRLN2OROW_R,
     + FSAUROL_R(1,1,NRF),FSADROL_R(1,1,NRF),FLAUROL_R(1,1,NRF),
     + FLADROL_R(1,1,NRF),FSCUROL_R(1,1,NRF),FSCDROL_R(1,1,NRF),
     + FLCUROL_R(1,1,NRF),FLCDROL_R(1,1,NRF),
     7              FSGROL_R(1,NRF),FSDROL_R,FSFROL_R,FSVROL_R,
     +              FSIROL_R,
     8              FDLROL_R(1,NRF), FLGROL_R(1,NRF), FDLCROL_R(1,NRF),
     9              CSBROL_R(1,NRF), CLBROL_R(1,NRF),
     A              FSRROL_R(1,NRF), FSRCROL_R(1,NRF), OLRROL_R(1,NRF),
     +              OLRCROL_R(1,NRF),
     B              PARROL_R, CSDROL_R, CSFROL_R, FSLOROL_R(1,NRF),
     +              FSAMROL_R,
     C              FLAMROL_R, FSOROL_R(1,NRF),
     D              FSDBROL_R, FSFBROL_R, CSDBROL_R, CSFBROL_R,
     E              FSSBROL_R, FSSCBROL_R, WRKAROL_R, WRKBROL_R,
     +              FSGROT_R(1,1,NRF), FSDROT_R, FSFROT_R, FSVROT_R,
     +              FSIROT_R, FDLROT_R, FLGROT_R(1,1,NRF), FDLCROT_R,
     +              CSBROT_R(1,1,NRF), CLBROT_R(1,1,NRF),
     +              PARROT_R, CSDROT_R, CSFROT_R,
     +              FSDBROT_R, FSFBROT_R, CSDBROT_R, CSFBROT_R,
     +              FSSBROT_R, FSSCBROT_R, TBNDROL_R, EA55ROL_R,
     F              SHTJ,TFROW_R, SHJ,DSHJ,DZ,THROW_R(1,2), OZPHS(1,2),
     G              QC, CO2ROX, CH4ROX, N2OROX,
     H              F11ROX, F12ROX, F113ROX, F114ROX,
     I              CCLD, RHC, ANU, ETA, AERIN, IDIMR, IPAM,
     J      EXB1ROL_R,EXB2ROL_R,EXB3ROL_R,EXB4ROL_R,EXB5ROL_R,EXBTROL_R,
     K      ODB1ROL_R,ODB2ROL_R,ODB3ROL_R,ODB4ROL_R,ODB5ROL_R,ODBTROL_R,
     L      ODBVROL_R,
     M      OFB1ROL_R,OFB2ROL_R,OFB3ROL_R,OFB4ROL_R,OFB5ROL_R,OFBTROL_R,
     N      ABB1ROL_R,ABB2ROL_R,ABB3ROL_R,ABB4ROL_R,ABB5ROL_R,ABBTROL_R,
     O      EXS1ROL_R,EXS2ROL_R,EXS3ROL_R,EXS4ROL_R,EXS5ROL_R,EXSTROL_R,
     P      ODS1ROL_R,ODS2ROL_R,ODS3ROL_R,ODS4ROL_R,ODS5ROL_R,ODSTROL_R,
     Q      ODSVROL_R,
     R      OFS1ROL_R,OFS2ROL_R,OFS3ROL_R,OFS4ROL_R,OFS5ROL_R,OFSTROL_R,
     S      ABS1ROL_R,ABS2ROL_R,ABS3ROL_R,ABS4ROL_R,ABS5ROL_R,ABSTROL_R,
     T           ISVAOD,IMAM,
     U           SALBROL, CSALROL, PRESSG, GTROW, OZTOP, CSZROW,
     +              SOLV, IEXPLVOL, IVTAU, VTAUROW_R, TROPROW,
     +              SW_EXT_SA_R, SW_SSA_SA_R, SW_G_SA_R, LW_ABS_SA_R,
     W              EMISROW, CLDTROL, RADJ, WCDW,
     X              REL_SUB, REI_SUB, CLW_SUB, CIC_SUB, NCLDY,
     Y              SALBROT, CSALROT, EMISROT, GTROT, FAREROT,
     Z           COLNUM_SW, COLNUM_LW, MAX_SAM, ISEEDROW,
     Y              LCSW, LCLW, IL1, IL2, ILG, ILEV, LEV, NXLOC, IM,
     +           SOLAR_C_T, CLDWATMIN, IVERS, JLAT, KOUNT,
     +           MCICA, IRADFORCE, IRAD_FLUX_PROFS, IACTIVE_RT,
     +           ITILERAD)

          DO IL=IL1,IL2
            !--- Assign "ROL_R" variables as needed.
            FSSFACT           = MAX((FSVROL_R(IL)+FSIROL_R(IL)), ZERO)
            FSSROL_R(IL,NRF)  = FSSFACT
            CSDF              = CSDROL_R(IL) + CSFROL_R(IL)
            FSSCROL_R(IL,NRF) = MAX(CSDF, ZERO)
          END DO  ! IL

        ENDDO

        !--- reset threadprivate common block RADCON_T with control values
        !--- this is done for safety purposes in case these values are
        !--- used between here and the next timestep call to the physics
        !--- (say for MAMRAD!).

        SOLAR_C_T=SOLAR_C
        CO2_PPM_T=CO2_PPM
        CH4_PPM_T=CH4_PPM
        N2O_PPM_T=N2O_PPM
        F11_PPM_T=F11_PPM
        F12_PPM_T=F12_PPM
        F113_PPM_T=F113_PPM
        F114_PPM_T=F114_PPM

        !--- convert control values to mixing ratios
        CALL SET_MMR(CO2_PPM, CH4_PPM, N2O_PPM, F11_PPM, F12_PPM,
     1               F113_PPM, F114_PPM)
#endif
      ENDIF

C
C     * COMPUTE THE CLOUD OPTICAL THICKNESS AT 550 NM.  TO BE USED TO COMPUTE THE
C       OCEAN ALBEDO, AKA THE WRKB FIELD.
C

#if defined (use_mcica)
      CALL COMPUTE_CLD_TAU(WRKBROL, CLDAROL,                       ! OUTPUT
     1                     CLW_SUB, CIC_SUB, REL_SUB, REI_SUB, DZ, ! INPUT
     2                     WRKAROL,CLDWATMIN, ILG, IL1, IL2, ILEV,
     3                     NXLOC, NBS)

       CLDAROW(IL)= CLDAROW(IL) + CLDAROL(IL) * SAVERAD
#endif

C
C     * ACCUMULATE OTHER RADIATION DIAGNOSTIC FIELDS.
C
      CPOGRAV=CPRES/GRAV
      DO IL=IL1,IL2
        CONST      = CPOGRAV*PRESSG(IL)
        FSOROW(IL)= FSOROW(IL) + (MAX(FSOROL(IL), ZERO)) * SAVERAD
        FLAMROW(IL)= FLAMROW(IL) + FLAMROL(IL)*SAVERAD
        FSAMROW(IL)= FSAMROW(IL) + FSAMROL(IL)*SAVERAD
        FLANROW(IL)= FLANROW(IL) + CONST*FLANROL(IL)*SAVERAD
        FSANROW(IL)= FSANROW(IL) + CONST*FSANROL(IL)*SAVERAD
        FSLOROW(IL)= FSLOROW(IL) + FSLOROL(IL)*SAVERAD
        FSGFACT    = MAX(FSGROL(IL), ZERO)
        FSGROW(IL) = FSGROW(IL) + FSGFACT*SAVERAD
C
C       * THE INPUT SOLAR RADIATION IS STORED IN "OFSG" FOR THE
C       * PURPOSES OF THE COUPLED OCEAN MODEL.
C
        OFSGROL(IL)= OFSGROL(IL)+ FSGFACT*SAVEBEG
        FSGIROL(IL)= FSGIROL(IL)+ FSGROT(IL,IOSIC)*SAVEBEG
        FSGOROL(IL)= FSGOROL(IL)+ FSGROT(IL,IOWAT)*SAVEBEG
        FSDROW(IL) = FSDROW(IL) + (MAX(FSDROL(IL), ZERO)) * SAVERAD
        FSVROW(IL) = FSVROW(IL) + (MAX(FSVROL(IL), ZERO)) * SAVERAD
        FSSFACT    = MAX((FSVROL(IL)+FSIROL(IL)), ZERO)
        FSSROW(IL) = FSSROW(IL) + FSSFACT * SAVERAD
        FDLROW(IL) = FDLROW(IL) + FDLROL(IL) * SAVERAD
        FLGROW(IL) = FLGROW(IL)  + FLGROL(IL)  * SAVERAD
        CLDTROW(IL)= CLDTROW(IL) + CLDTROL(IL) * SAVERAD
        CLDOROW(IL)= CLDOROW(IL) + CLDOROL(IL) * SAVERAD
        CLWTROW(IL)= CLWTROW(IL) + CLWTROL(IL) * SAVERAD
        CICTROW(IL)= CICTROW(IL) + CICTROL(IL) * SAVERAD
        FSRROW(IL) = FSRROW (IL) + (MAX(FSRROL (IL), ZERO)) * SAVERAD
        FSRCROW(IL)= FSRCROW(IL) + (MAX(FSRCROL(IL), ZERO)) * SAVERAD
        OLRROW(IL) = OLRROW (IL) + OLRROL(IL)  * SAVERAD
        OLRCROW(IL)= OLRCROW(IL) + OLRCROL(IL) * SAVERAD
        FSGCFACT   = MAX(CSBROL(IL), ZERO)
        CSDF       = CSDROL (IL) + CSFROL(IL)
        FSGCROW(IL)= FSGCROW(IL) + FSGCFACT * SAVERAD
        FLGCROW(IL)= FLGCROW(IL) + CLBROL(IL) * SAVERAD
        FSSCROW(IL)= FSSCROW(IL) + (MAX(CSDF, ZERO))       * SAVERAD
        FSDCROW(IL)= FSDCROW(IL) + (MAX(CSDROL(IL), ZERO)) * SAVERAD
        FDLCROW(IL)= FDLCROW(IL) + FDLCROL(IL) * SAVERAD
C
        CLDT3HROW(IL)=CLDT3HROW(IL) + CLDTROL(IL)*SAVE3HR
        FDL3HROW (IL)=FDL3HROW (IL) + FDLROL (IL)*SAVE3HR
        FDLC3HROW(IL)=FDLC3HROW(IL) + FDLCROL(IL)*SAVE3HR
        FLG3HROW (IL)=FLG3HROW (IL) + FLGROL (IL)*SAVE3HR
        FSS3HROW (IL)=FSS3HROW (IL) + FSSFACT    *SAVE3HR
        FSSC3HROW(IL)=FSSC3HROW(IL) + (MAX(CSDF, ZERO))      * SAVE3HR
        FSD3HROW (IL)=FSD3HROW (IL) + (MAX(FSDROL(IL), ZERO))* SAVE3HR
        FSG3HROW (IL)=FSG3HROW (IL) + FSGFACT    *SAVE3HR
        FSGC3HROW(IL)=FSGC3HROW(IL) + FSGCFACT   *SAVE3HR

        OLR3HROW(IL)  = OLR3HROW (IL)  + OLRROL(IL)*SAVE3HR
        FSR3HROW(IL)  = FSR3HROW (IL)
     1                + (MAX(FSRROL (IL), ZERO))*SAVE3HR
        OLRC3HROW(IL) = OLRC3HROW (IL) + OLRCROL(IL) * SAVE3HR
        FSRC3HROW(IL) = FSRC3HROW(IL)
     1                + (MAX(FSRCROL(IL), ZERO))*SAVE3HR
        FSO3HROW(IL)  = FSO3HROW(IL) + (MAX(FSOROL(IL), ZERO)) * SAVE3HR
        CLWT3HROW(IL) = CLWT3HROW(IL) + CLWTROL(IL) * SAVE3HR
        CICT3HROW(IL) = CICT3HROW(IL) + CICTROL(IL) * SAVE3HR

        FSSROL (IL)    = FSSFACT
        FSSCROL(IL)    = MAX(CSDF, ZERO)
        FSGCROL(IL)    = FSGCFACT

        BALTROL(IL)    = MAX(FSOROL(IL)-FSRROL(IL)-OLRROL(IL), ZERO)

      ENDDO

#if defined(rad_flux_profs)
! Accumulate radiative flux profiles
      DO L = 1, ILEV+2
         DO IL = IL1, IL2
            FSAUROW(IL,L) = FSAUROW(IL,L) + FSAUROL(IL,L)*SAVERAD
            FSADROW(IL,L) = FSADROW(IL,L) + FSADROL(IL,L)*SAVERAD
            FLAUROW(IL,L) = FLAUROW(IL,L) + FLAUROL(IL,L)*SAVERAD
            FLADROW(IL,L) = FLADROW(IL,L) + FLADROL(IL,L)*SAVERAD
            FSCUROW(IL,L) = FSCUROW(IL,L) + FSCUROL(IL,L)*SAVERAD
            FSCDROW(IL,L) = FSCDROW(IL,L) + FSCDROL(IL,L)*SAVERAD
            FLCUROW(IL,L) = FLCUROW(IL,L) + FLCUROL(IL,L)*SAVERAD
            FLCDROW(IL,L) = FLCDROW(IL,L) + FLCDROL(IL,L)*SAVERAD
         END DO ! IL
      END DO ! L
#endif

#if defined (explvol)
      IF (IVTAU .EQ. 2) THEN
         DO IL = IL1, IL2
            W055_VTAU_SA_ROW(IL) = W055_VTAU_SA_ROW(IL)
     &                           + W055_VTAU_SA_ROL(IL)*SAVERAD
            W110_VTAU_SA_ROW(IL) = W110_VTAU_SA_ROW(IL)
     &                           + W110_VTAU_SA_ROL(IL)*SAVERAD
         END DO ! IL

         DO L = 1, ILEV
          DO IL = IL1, IL2
            W055_EXT_GCM_SA_ROW(IL,L) = W055_EXT_GCM_SA_ROW(IL,L)
     &                               + W055_EXT_GCM_SA_ROL(IL,L)*SAVERAD
            W110_EXT_GCM_SA_ROW(IL,L) = W110_EXT_GCM_SA_ROW(IL,L)
     &                               + W110_EXT_GCM_SA_ROL(IL,L)*SAVERAD
          END DO ! IL
         END DO ! L
       END IF
#endif

#if defined (aodpth)
        DO IL=IL1,IL2
            EXB1ROW(IL) = EXB1ROW(IL) + EXB1ROL(IL)*SAVERAD
            EXB2ROW(IL) = EXB2ROW(IL) + EXB2ROL(IL)*SAVERAD
            EXB3ROW(IL) = EXB3ROW(IL) + EXB3ROL(IL)*SAVERAD
            EXB4ROW(IL) = EXB4ROW(IL) + EXB4ROL(IL)*SAVERAD
            EXB5ROW(IL) = EXB5ROW(IL) + EXB5ROL(IL)*SAVERAD
            EXBTROW(IL) = EXBTROW(IL) + EXBTROL(IL)*SAVERAD
            ODB1ROW(IL) = ODB1ROW(IL) + ODB1ROL(IL)*SAVERAD
            ODB2ROW(IL) = ODB2ROW(IL) + ODB2ROL(IL)*SAVERAD
            ODB3ROW(IL) = ODB3ROW(IL) + ODB3ROL(IL)*SAVERAD
            ODB4ROW(IL) = ODB4ROW(IL) + ODB4ROL(IL)*SAVERAD
            ODB5ROW(IL) = ODB5ROW(IL) + ODB5ROL(IL)*SAVERAD
            ODBTROW(IL) = ODBTROW(IL) + ODBTROL(IL)*SAVERAD
            ODBVROW(IL) = ODBVROW(IL) + ODBVROL(IL)*SAVERAD
            OFB1ROW(IL) = OFB1ROW(IL) + OFB1ROL(IL)*SAVERAD
            OFB2ROW(IL) = OFB2ROW(IL) + OFB2ROL(IL)*SAVERAD
            OFB3ROW(IL) = OFB3ROW(IL) + OFB3ROL(IL)*SAVERAD
            OFB4ROW(IL) = OFB4ROW(IL) + OFB4ROL(IL)*SAVERAD
            OFB5ROW(IL) = OFB5ROW(IL) + OFB5ROL(IL)*SAVERAD
            OFBTROW(IL) = OFBTROW(IL) + OFBTROL(IL)*SAVERAD
            ABB1ROW(IL) = ABB1ROW(IL) + ABB1ROL(IL)*SAVERAD
            ABB2ROW(IL) = ABB2ROW(IL) + ABB2ROL(IL)*SAVERAD
            ABB3ROW(IL) = ABB3ROW(IL) + ABB3ROL(IL)*SAVERAD
            ABB4ROW(IL) = ABB4ROW(IL) + ABB4ROL(IL)*SAVERAD
            ABB5ROW(IL) = ABB5ROW(IL) + ABB5ROL(IL)*SAVERAD
            ABBTROW(IL) = ABBTROW(IL) + ABBTROL(IL)*SAVERAD
C
            EXS1ROW(IL) = EXS1ROW(IL) + EXS1ROL(IL)*SAVERAD
            EXS2ROW(IL) = EXS2ROW(IL) + EXS2ROL(IL)*SAVERAD
            EXS3ROW(IL) = EXS3ROW(IL) + EXS3ROL(IL)*SAVERAD
            EXS4ROW(IL) = EXS4ROW(IL) + EXS4ROL(IL)*SAVERAD
            EXS5ROW(IL) = EXS5ROW(IL) + EXS5ROL(IL)*SAVERAD
            EXSTROW(IL) = EXSTROW(IL) + EXSTROL(IL)*SAVERAD
            ODS1ROW(IL) = ODS1ROW(IL) + ODS1ROL(IL)*SAVERAD
            ODS2ROW(IL) = ODS2ROW(IL) + ODS2ROL(IL)*SAVERAD
            ODS3ROW(IL) = ODS3ROW(IL) + ODS3ROL(IL)*SAVERAD
            ODS4ROW(IL) = ODS4ROW(IL) + ODS4ROL(IL)*SAVERAD
            ODS5ROW(IL) = ODS5ROW(IL) + ODS5ROL(IL)*SAVERAD
            ODSTROW(IL) = ODSTROW(IL) + ODSTROL(IL)*SAVERAD
            ODSVROW(IL) = ODSVROW(IL) + ODSVROL(IL)*SAVERAD
            OFS1ROW(IL) = OFS1ROW(IL) + OFS1ROL(IL)*SAVERAD
            OFS2ROW(IL) = OFS2ROW(IL) + OFS2ROL(IL)*SAVERAD
            OFS3ROW(IL) = OFS3ROW(IL) + OFS3ROL(IL)*SAVERAD
            OFS4ROW(IL) = OFS4ROW(IL) + OFS4ROL(IL)*SAVERAD
            OFS5ROW(IL) = OFS5ROW(IL) + OFS5ROL(IL)*SAVERAD
            OFSTROW(IL) = OFSTROW(IL) + OFSTROL(IL)*SAVERAD
            ABS1ROW(IL) = ABS1ROW(IL) + ABS1ROL(IL)*SAVERAD
            ABS2ROW(IL) = ABS2ROW(IL) + ABS2ROL(IL)*SAVERAD
            ABS3ROW(IL) = ABS3ROW(IL) + ABS3ROL(IL)*SAVERAD
            ABS4ROW(IL) = ABS4ROW(IL) + ABS4ROL(IL)*SAVERAD
            ABS5ROW(IL) = ABS5ROW(IL) + ABS5ROL(IL)*SAVERAD
            ABSTROW(IL) = ABSTROW(IL) + ABSTROL(IL)*SAVERAD
        ENDDO
#endif
C=======================================================================
C     * ACCUMULATE THE PHYSICAL EFFECTS CONTRIBUTIONS.
C     * EVALUATE SHORTWAVE HEATING RATE AND NET DOWNWARD SOLAR FLUX AT
C     * THE SURFACE IN TERMS OF CURRENT LOCAL ZENITH ANGLE.
C     * ALSO ACCUMULATE THE NUMBER OF TIMES THE TEMPERATURE PASSED TO THE
C     * RADIATIVE TRANSFER WAS OUT OF BOUNDS.

      DO 350 L=1,ILEV
      DO 350 IL=IL1,IL2
            TTG(IL,L) = TTG(IL,L) + HRSROW(IL,L) + HRLROW(IL,L)
            TBNDROW(IL,L) = TBNDROW(IL,L) + TBNDROL(IL,L)*SAVERAD
            EA55ROW(IL,L) = EA55ROW(IL,L) + EA55ROL(IL,L)*SAVERAD
#if (defined (tprhsc) || defined (radforce))
            TTPSROW(IL,L) = TTPSROW(IL,L)+HRSROW(IL,L)*SAVERAD
            TTPLROW(IL,L) = TTPLROW(IL,L)+HRLROW(IL,L)*SAVERAD
            TTSCROW(IL,L) = TTSCROW(IL,L)+HRSCROW(IL,L)*SAVERAD
            TTLCROW(IL,L) = TTLCROW(IL,L)+HRLCROW(IL,L)*SAVERAD
#endif
            TTPSROL(IL,L) = HRSROW(IL,L)
            TTPLROL(IL,L) = HRLROW(IL,L)
            TTSCROL(IL,L) = HRSCROW(IL,L)
            TTLCROL(IL,L) = HRLCROW(IL,L)
  350 CONTINUE
#if defined (radforce)
C
      IF (RF_ADJ) THEN
        !--- Adjusted radiative forcing
        DO NRF=1,NRFP
          DO IL=IL1,IL2
            LL=MAX(KTHROL(IL),1)
            !--- update T_*-T_o above the tropopause
            !--- Note: stratosphere in levels 1:KTHROL(IL)
            RDTROL_R(IL,1:LL,NRF) =
     &         (HRSROW_R(IL,1:LL,NRF) + HRLROW_R(IL,1:LL,NRF)
     &        - HRSROW  (IL,1:LL)     - HRLROW  (IL,1:LL) ) * 2.0*DELT
            !--- zero out T_* - T_o below the tropopause
            !--- troposphere in levels KTHROL(IL)+1:ILEV
            LL=MIN(KTHROL(IL)+1,ILEV)
            RDTROL_R(IL,LL:ILEV,NRF) = 0.0
          ENDDO
        ENDDO
      ELSE
        !--- Instantaneous radiative forcing
        !--- zero out array holding T_* - T_o
        RDTROL_R(:,:,:)=0.0
      ENDIF

      DO NRF=1,NRFP
! Accumulate radiative flux profiles from secondary radiation calls
         DO L=1,ILEV+2
          DO IL=IL1,IL2
            FSAUROW_R(IL,L,NRF) = FSAUROW_R(IL,L,NRF)
     1                          + FSAUROL_R(IL,L,NRF)*SAVERAD
            FSADROW_R(IL,L,NRF) = FSADROW_R(IL,L,NRF)
     1                          + FSADROL_R(IL,L,NRF)*SAVERAD
            FLAUROW_R(IL,L,NRF) = FLAUROW_R(IL,L,NRF)
     1                          + FLAUROL_R(IL,L,NRF)*SAVERAD
            FLADROW_R(IL,L,NRF) = FLADROW_R(IL,L,NRF)
     1                          + FLADROL_R(IL,L,NRF)*SAVERAD
            FSCUROW_R(IL,L,NRF) = FSCUROW_R(IL,L,NRF)
     1                          + FSCUROL_R(IL,L,NRF)*SAVERAD
            FSCDROW_R(IL,L,NRF) = FSCDROW_R(IL,L,NRF)
     1                          + FSCDROL_R(IL,L,NRF)*SAVERAD
            FLCUROW_R(IL,L,NRF) = FLCUROW_R(IL,L,NRF)
     1                          + FLCUROL_R(IL,L,NRF)*SAVERAD
            FLCDROW_R(IL,L,NRF) = FLCDROW_R(IL,L,NRF)
     1                          + FLCDROL_R(IL,L,NRF)*SAVERAD
          END DO ! IL
         END DO ! L

        !--- Accumulate Delta T from secondary radiation calls
        DO L=1,ILEV
        DO IL=IL1,IL2
            !--- temperature anomaly
            RDTROW_R(IL,L,NRF) = RDTROW_R(IL,L,NRF) +
     &                           RDTROL_R(IL,L,NRF) * SAVERAD
        ENDDO
        ENDDO
      ENDDO
#endif
#if (defined(xtrals) && (defined(use_cosp) || defined(use_mcica)))
      DO IL = IL1, IL2
         RELIQROW(IL)  = RELIQROW(IL)
     1                 + (RELIQROL(IL)*CLDLIQROL(IL))*SAVERAD

         REICEROW(IL)  = REICEROW(IL)
     1                 + (REICEROL(IL)*CLDICEROL(IL))*SAVERAD

         CTLNCROW(IL)  = CTLNCROW(IL)
     1                 + (CTLNCROL(IL)*CLDLIQROL(IL))*SAVERAD

         CLLNCROW(IL)  = CLLNCROW(IL)
     1                 + (CLLNCROL(IL)*CLDLIQROL(IL))*SAVERAD

         CLDLIQROW(IL) = CLDLIQROW(IL) + CLDLIQROL(IL)*SAVERAD
         CLDICEROW(IL) = CLDICEROW(IL) + CLDICEROL(IL)*SAVERAD
      END DO ! IL

      DO L = 1, ILEV
         DO IL = IL1, IL2
            RLIQROW(IL,L) = RLIQROW(IL,L)
     1                    + (RLIQROL(IL,L)*CLIQROL(IL,L))*SAVERAD
            RICEROW(IL,L) = RICEROW(IL,L)
     1                    + (RICEROL(IL,L)*CICEROL(IL,L))*SAVERAD

            RLNCROW(IL,L) = RLNCROW(IL,L)
     1                    + (RLNCROL(IL,L)*CLIQROL(IL,L))*SAVERAD

            CLIQROW(IL,L) = CLIQROW(IL,L) + CLIQROL(IL,L)*SAVERAD
            CICEROW(IL,L) = CICEROW(IL,L) + CICEROL(IL,L)*SAVERAD
         END DO ! IL
      END DO ! L
#endif
#if defined (agcm_ctem)
C
C     * TAKE CO2 CONCENTRATION FROM THE LOWEST ATMOSPHERE LAYER FOR
C     * PASSING IT TO CLASS FOR USE IN PHTSYN.
C
      CO2_MWG = 44.011
      DO IL = IL1, IL2
#if defined decoupled_bgc_co2
C        FOR C4MIP RADIATIVELY COUPLED SIMULATION MAKE LAND SEE PI CO2
C        I.E. BIOGEOCHEMISTRY IS DECOUPLED
         CO2ROW(IL)=284.317
#else
	 CO2ROW(IL)=(AIR_MWG/CO2_MWG)*XROW(IL,ILEV+1,ICO2)*1.0E+06
         IF(CO2ROW(IL).LE.0.)THEN
           WRITE(6,*)'IN PHYSICI.DK: IL,CO2ROW=',IL,CO2ROW(IL)
           CALL XIT('PHYSICI',-43)
         ENDIF
#endif
      ENDDO
#endif
C=======================================================================
#if (defined(pla) && defined(pam))
C
C     * INITIALIZATIONS OF PAM EMISSION FIELDS.
C
      DOCEM1(IL1:IL2,:)=0.
      DOCEM2(IL1:IL2,:)=0.
      DOCEM3(IL1:IL2,:)=0.
      DOCEM4(IL1:IL2,:)=0.
      DBCEM1(IL1:IL2,:)=0.
      DBCEM2(IL1:IL2,:)=0.
      DBCEM3(IL1:IL2,:)=0.
      DBCEM4(IL1:IL2,:)=0.
      DSUEM1(IL1:IL2,:)=0.
      DSUEM2(IL1:IL2,:)=0.
      DSUEM3(IL1:IL2,:)=0.
      DSUEM4(IL1:IL2,:)=0.
      OGPP  (IL1:IL2,:)=0.
#endif
C     * PERFORM LAND SURFACE PROCESSES CALCULATIONS.
C       --------------------------------------------
C
#if defined (agcm_ctem)
        ICTEMMOD = 1
#else
        ICTEMMOD = 0
#endif
C
C     * DEFINE CRITICAL THRESHOLD OF SEA-ICE CONCENTRATION ABOVE WHICH
C     * GRID POINT IS CONSIDERED TO BE SEA-ICE.
C
      SICN_CRT=tiny(sicn_crt)
C===================================================================
C     * CALCULATION OF REFERENCE VALUES.
C
C
      DO I=IL1,IL2
        ZRFMROW(I)=RGAS*THROW(I,LEV)*(1.0+0.61*QROW(I,LEV))*
     1             (-LOG(SGJ(I,ILEV))/GRAV)
        ZRFHROW(I)=RGAS*THROW(I,LEV)*(1.0+0.61*QROW(I,LEV))*
     1             (-LOG(SHJ(I,ILEV))/GRAV)
      ENDDO
C
C     * IMPORTANT!: If running staggered, we have adopted the
C     *             convention that the reference is the
C     *             lowest momentum model level, and we
C     *             interpolate T and Q to this from the
C     *             adjacent thermodynamic levels.
C     *             THIS MUST BE CHANGED IF WE ADOPT
C     *             ANOTHER CONVENTION ABOUT REFERENCE LEVEL!!!!!!
C
      IF(LSTAG) THEN
C
C       * STAGGERED CASE.
C       * SET ZREF EQUAL TO ZRFMROW AND {UREF,VREF} TO {UROW,VROW}.
C       * INTERPOLATE TO GET TREF AND QREF.
C
        DO IL=IL1,IL2
          ZREF(IL)=ZRFMROW(IL)
        ENDDO
C
        CALL TQGCAL (TREF,QREF,THROW(1,2),QROW(1,2),SGJ,SHJ,
     1               ILEV,ILG,IL1,IL2)
C
        DO L=1,ILEV
        DO IL=IL1,IL2
          UREF(IL,L)=UROW  (IL,L)
          VREF(IL,L)=VROW  (IL,L)
        ENDDO
        ENDDO
      ELSE
C
C       * UNSTAGGERED CASE, HENCE NO INTERPOLATION REQUIRED.
C       * SET REFERENCE VALUES TO ACTUAL INCOMING VALUES.
C
        DO IL=IL1,IL2
          ZREF(IL)=ZRFMROW(IL)
        ENDDO
C
        DO L=1,ILEV
        DO IL=IL1,IL2
          TREF(IL,L)=THROW (IL,L+1)
          QREF(IL,L)=QROW  (IL,L+1)
          UREF(IL,L)=UROW  (IL,L)
          VREF(IL,L)=VROW  (IL,L)
        ENDDO
        ENDDO
      ENDIF
C
C     * PREPARE SLICE OF ANEMOMETER LEVEL TEMPERATURE, HUMIDITY
C     * AND WIND MAGNITUDE.
C
      DO I=IL1,IL2
          TSROW(I) = TREF(I,ILEV)/SHXKJ(I,ILEV)
          QSROW(I) = QREF(I,ILEV)
          ZSPD (I) = SQRT(UREF(I,ILEV)**2 + VREF(I,ILEV)**2 +
     1                    GUSTROL(I)**2)
      ENDDO
C
C     * ADD L/W CONTRIBUTION TO LIM SENSITIVITY FIELD (SLIM).
C
      DO I=IL1,IL2
        IF(SICNROW(I).GT.0.) THEN
          SLIMROL(I) = SLIMROL(I) - 4.*SBC*EMISROT(I,IOSIC)*
     1                 (GTROT(I,IOSIC)**3)*SAVEBEG
          SLIMRlw(I) = SLIMRlw(I) - 4.*SBC*EMISROT(I,IOSIC)*
     1                 (GTROT(I,IOSIC)**3)*SAVEBEG
        ENDIF
      ENDDO
C====================================================================
      CALL SFCPROC2( HFSROL, HFLROL, QFSROL,TFXROW,  QFXROW,
     1               HFSROT, CDMROT, QGROT, QFSROT,
     2                QGROW,    CDH,    CDM, EFROW, GSNOROW,
     +              ROF3HROL, PCPN3HROW,
     3                   FC,     FG,    FCS,    FGS,
     4              SFCTROW,SFCQROW,SFCUROW,SFCVROW,SFCHROW,
     5              CSALROL,SALBROL,EMISROW,CSALROT,SALBROT,EMISROT,
     6                GTROT, SNOROT,  ANROT,RHONROT, FNROT,
     7                TNROT,  TTROT,  TVROT, WVLROT, WVFROT,  MVROT,
     8               SICROW,  ZNROL,SICNROW,  GTROW,
     9              FLNDROW, FLKRROW, FLKUROW, FWATROW,
     A              LRINROW, LRIMROW, LUINROW, LUIMROW,
     B              HLAKROW, LLAKROW, BLAKROW,
     C              LDMXROW, LZICROW,
#if defined (cslm)
     +              DELUROW, DTMPROW, EXPWROW, GREDROW,
     +              NLKLROW, RHOMROW, T0LKROW, TKELROW,
     +              TLAKROW,
     +              FLGLROW, FNLROW,  FSGLROW,
     +              HFCLROW, HFLLROW, HFSLROW, HMFLROW,
     +              PILROW,  QFLROW,
#endif
#if defined (flake)
     +              LSHPROW, LTICROW, LTSNROW,
     +              LTAVROW, LTWBROW, LTMXROW,
     +              LZSNROW,
#endif
     D             ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
     E                 ZSNM, DZGROW,PORGROW,FCAPROW,
     H              BEGIROL,BEGKROL,BEGLROL,BEGOROL,BEGROL,
     +              BWGIROL,BWGKROL,BWGLROL,BWGOROL,BWGROL,
     I              QFSLROL,QFSOROL,
     J              ROFROL, ROFROW, ROFOROL,ROFOROW,
     K              SLIMROL,SLIMRsh,SLIMRlh,
     +              QFNROL, QFVFROL,
     L              FSGVROW,FSGGROW,FLGVROW,FLGGROW,HFSVROW,HFSGROW,
     M              HMFVROW,HMFNROW,HFCNROW,HFCVROW,PIVFROW,PIVLROW,
     N               PINROW, PIGROW, QFGROW, QFNROW,QFVLROW,QFVFROW,
     O              FSGNROW,FLGNROW,HFSNROW,ROFVROW,ROFNROW,ROVGROW,
     P              WTRVROW,WTRNROW,WTRGROW,HFLVROW,HFLNROW,
     Q              HFLGROW,  TGROT,THLQROT,THICROT, WGFROW, WGLROW,
     R              HFCGROW,QFVGROW,HMFGROW,GFLXROW, PETROW,  GAROW,
     S              ROFSROW,ROFBROW,WTABROW,ILMOROW,  UEROW, HBLROW,
     T              FCANROT,ALVCROT,ALICROT,LNZ0ROT,LAMXROT,LAMNROT,
     U              CMASROT,ROOTROT,SANDROT,CLAYROT,ORGMROT,
     V              DLZWROT,PORGROT, THRROT, THMROT,  BIROT,PSISROT,
     W              GRKSROT,THRAROT,HCPSROT, TCSROT,THFCROT,PSIWROT,
     X              THLWROT,SOCIROT,ZBTWROT,ISNDROT,IGDRROT,
     Y              THROW (1,LEV), UREF  (1,ILEV), VREF (1,ILEV),
     Z                 ZSPD,GUSTROL,CO2ROW,DLONROW,
     +              BSFRAC,SMFRAC,GTROWL,SNOROWL,FNROL,
     +               ZSPDSO,ZSPDSBS,GTROWBS,USTARBS,CDML,CDMNL,
     +               FCANROW,LNZ0ROW,
     +                TSROW,QSROW,  ZREF,ZREF,
     +               PREROW,   RAIN,   SNOW,DPTHROT, DRNROT,
     +              TBASROT,  FNROW,PCPNROW, PCPNROL, SMLT,
     +               FSFROL, FDLROL, FSDROL, FSVROL, FSIROL,
     +               CSDROL, CSFROL, FSGROL, FLGROL,
     +               FSFROT, FDLROT, FSDROT, FSVROT, FSIROT,
     +               CSDROT, CSFROT, FSGROT, FLGROT,
     +               FVGROW, FVNROW,SKYGROW,SKYNROW,HSEAROL,
     +               CSZROW, PRESSG, GTAROW,  DRROW,CLDAROL,
     +              TPNDROT,ZPNDROT, TAVROT, QAVROT,WSNOROT,TSFSROT,
     +                TGROW,ZPNDROW,TBASROW,  ANROW,  TNROW,RHONROW,
     +               SNOROW,  TVROW, WVLROW, WVFROW,  TTROW,
     +                MVROW,WSNOROW,FAREROT,FSDBROT,FSFBROT,FSSBROT,
     +              CSDBROT,CSFBROT,WRKAROL,WRKBROL,
     +                 RADJ,   AREAROW, ILSL,     JL,
     +                 JLAT,    IL1,    IL2,
     +                 DELT,   IDAY,   MDAY,   INCD,  KSTART,
     +                 KOUNT,  GMT,
     +             SAVEBEG, SAVERAD, SAVE3HR, ICTEMMOD, SICN_CRT, KSALB,
     +             RMATCROT,  RTCTMROT,  AILCROT,   PAICROT,
     +             SLAICROT,  FCANCROT,  TODFCROT,
     +             AILCGROT,  SLAIROT,
     +             CFCANROT,  CALVCROT,  CALICROT,
     +             ZOLNCROT,  CMASCROT,
     +             CO2CG1ROT, CO2CG2ROT, CO2CS1ROT, CO2CS2ROT,
     +             CFLUXCSROT,CFLUXCGROT,
     +             TARTL,    FSNOWRTL, TCANORTL,  TCANSRTL,
     +             TBARRTL,  TBARCRTL, TBARCSRTL, TBARGRTL,
     +             TBARGSRTL,THLIQCRTL,THLIQGRTL, THICECRTL,
     +             ANCSRTL,  ANCGRTL,  RMLCSRTL,  RMLCGRTL,
     +             SOILCROT, LITRCROT, ROOTCROT,  STEMCROT,
     +             GLEAFCROT,BLEAFCROT,FALLHROT,  POSPHROT,
     +             LEAFSROT, GROWTROT, LASTRROT,  LASTSROT,
     +             THISYLROT,STEMHROT, ROOTHROT,  TEMPCROT,
     +             AILCBROT, BMASVROT, VEGHROT,   ROOTDROT,
     +             CVEGROT,  CDEBROT,  CHUMROT,
     +             PREFROT,  NEWFROT,  FCOLROT,
     +             CVEGROW,  CDEBROW,  CHUMROW,
     +             CLAIROW,  CFNPROW,  CFNEROW,
     +             CFRVROW,  CFGPROW,  CFNBROW,
     +             CFFVROW,  CFFDROW,  CFLVROW,
     +             CFLDROW,  CFLHROW,  CBRNROW,
     +             CFRHROW,  CFHTROW,  CFLFROW,
     +             CFRDROW,  CFRGROW,  CFRMROW,
     +             CVGLROW,  CVGSROW,  CVGRROW,
     +             CFNLROW,  CFNSROW,  CFNRROW,
     +             CH4HROW,  CH4NROW,  WFRAROW,
     +             CW1DROW,  CW2DROW,  FCOLROW,   CURFROW,
     +             WETFROW,  WETSROW,  LGHTROW,
     +             CFGPROL,  CFRVROL,  CFRHROL,  CFRDROL,
#if (defined(pla) && defined(pfrc))
     +             REFROW, REFROT, BCSNROW, BCSNROT, BCDPFROW,
#else
     +             REFROW, REFROT, BCSNROW, BCSNROT, DEPBROW,
#endif
C
C    following are CMIP6 CTEM related land cover output variables
C
     +             BRFRROW, C3CRROW, C4CRROW, CRPFROW,
     +             C3GRROW, C4GRROW, GRSFROW, BDTFROW,
     +             BETFROW, NDTFROW, NETFROW, TREEROW,
     +             VEGFROW, C3PFROW, C4PFROW,
C
C    more additional CTEM related CMIP6 output
C
     +             CLNDROW)
C=======================================================================
C     * GET MSLP AT THIS STEP (IN MBS).
C
      CALL MSLP(PMSL,THROW(1,LEV),PRESSG,PHISROW,SHJ(1,ILEV),
     1          ILG,IL1,IL2)
C===========================================================================
C     * ACCUMULATE REQUIRED DIAGNOSTIC FIELDS.
C     * ACCUMULATE SCREEN/ANNEMOMETER LEVEL FIELDS AND UPDATE DIURNAL
C     * MIN/MAX.
C     * UPDATE DIURNAL TEMPERATURE AVERAGE WITH LATEST GT, OVER NON-LAND.
C
      DO 400 IL=IL1,IL2
        HFSROW  (IL)=HFSROW  (IL)+HFSROL (IL)*SAVERAD
        HFLROW  (IL)=HFLROW  (IL)+HFLROL (IL)*SAVERAD
        ZNROW   (IL)=ZNROW   (IL)+ZNROL  (IL)*SAVERAD
        FNLAROW (IL)=FNLAROW (IL)+FNROL  (IL)*FLNDROW(IL)*SAVERAD
        SMLTROW (IL)=SMLTROW (IL)+SMLT   (IL)*SAVERAD
        QFSROW  (IL)=QFSROW  (IL)+QFSROL (IL)*SAVERAD
        RAINSROL(IL)=RAINSROL(IL)+RAIN   (IL)*SAVEBEG
        SNOWSROL(IL)=SNOWSROL(IL)+SNOW   (IL)*SAVEBEG
C
        SWMOD=(SFCUROW(IL)**2+SFCVROW(IL)**2)**0.5
        IF(GMT.EQ.0. .OR. KOUNT.EQ.0) THEN
          SRHNROW (IL)=SFCHROW(IL)
          SRHXROW (IL)=SFCHROW(IL)
          STMXROW(IL)=SFCTROW(IL)
          STMNROW(IL)=SFCTROW(IL)
          SWXROW (IL)=SWMOD
          SWXUROW(IL)=SFCUROW(IL)
          SWXVROW(IL)=SFCVROW(IL)
        ELSE
          IF(SFCHROW(IL).LT.SRHNROW(IL))                        THEN
            SRHNROW (IL)=SFCHROW(IL)
          ENDIF
          IF(SFCHROW(IL).GT.SRHXROW(IL))                        THEN
            SRHXROW (IL)=SFCHROW(IL)
          ENDIF
          STMXROW(IL)=MAX(SFCTROW(IL),STMXROW(IL))
          STMNROW(IL)=MIN(SFCTROW(IL),STMNROW(IL))
          IF(SWMOD.GT.SWXROW(IL))                        THEN
            SWXROW (IL)=SWMOD
            SWXUROW(IL)=SFCUROW(IL)
            SWXVROW(IL)=SFCVROW(IL)
          ENDIF
        ENDIF
        STROW(IL)=STROW(IL)+SFCTROW(IL)*SAVERAD
        SQROW(IL)=SQROW(IL)+SFCQROW(IL)*SAVERAD
        SUROW(IL)=SUROW(IL)+SFCUROW(IL)*SAVERAD
        SVROW(IL)=SVROW(IL)+SFCVROW(IL)*SAVERAD
        SRHROW(IL)=SRHROW(IL)+SFCHROW(IL)*SAVERAD
        SWAROW (IL)=SWAROW (IL)+SWMOD   *SAVERAD
        SWAROL (IL)=SWAROL (IL)+SWMOD   *SAVEBEG
        PMSLROL(IL)=PMSLROL(IL)+PMSL(IL)*SAVEBEG
        ZSOI(IL)=MERGE(1., 0., PREROW(IL).GT.0.)
        ZFOR(IL)=FCANROW(IL,1)+FCANROW(IL,2)
C
        HFS3HROW (IL)=HFS3HROW (IL)+HFSROL (IL)*SAVE3HR
        HFL3HROW (IL)=HFL3HROW (IL)+HFLROL (IL)*SAVE3HR
        ST3HROW(IL)  =ST3HROW(IL)  +SFCTROW(IL)*SAVE3HR
        SU3HROW(IL)  =SU3HROW(IL)  +SFCUROW(IL)*SAVE3HR
        SV3HROW(IL)  =SV3HROW(IL)  +SFCVROW(IL)*SAVE3HR
        PMSL3HROW(IL)=PMSL3HROW(IL)+PMSL(IL)*SAVE3HR

        WGL3HROW(IL)=WGLROW(IL,1)
        WGF3HROW(IL)=WGFROW(IL,1)
        SQ3HROW(IL)=SFCQROW(IL)
        STROL(IL)=SFCTROW(IL)
        SUROL(IL)=SFCUROW(IL)
        SVROL(IL)=SFCVROW(IL)

        SWROL(IL)   = SWMOD
        SRHROL(IL)  = SFCHROW(IL)

        QFSIROL(IL)  = QFSROL(IL)
        HFLIROL (IL) = HFLROL(IL)
        HFSIROL (IL) = HFSROL(IL)
        PMSLIROL(IL) = PMSL(IL)
        GTROL(IL)    = GTROW(IL)

C     * SAMPLE THE PRECIPITATION (for CF3hr data request)
        QFSIROL(IL) = QFSROL(IL)
  400 CONTINUE
      DO M  = 1, IM
      DO IL = IL1, IL2
        GTROX (IL,M)=GTROX (IL,M)+GTROT(IL,M)   *SAVEBEG
      ENDDO
      ENDDO
C=======================================================================
C     * INJECT GENERAL TRACER.
C
      FACSF=DTADV*GRAV
      DO 146 N=1,NTRAC
        XMMR=CONTRAC(N)*MW(N)/AIR_MWG
        IF(ITRSRF(N).GE.1) THEN
          DO IL=IL1,IL2
            XSFXINJ=XSFXROW(IL,N)
            IF(N.EQ.ICO2)                                       THEN
#if defined (specified_co2)
            XSFXINJ=0.
#endif
            ENDIF
            XROW(IL,ILEV+1,N) = XROW(IL,ILEV+1,N) + XSFXINJ *
     1                          FACSF/(DSHJ(IL,ILEV)*PRESSG(IL))
          ENDDO

#if defined carbon
#ifndef specified_co2
#ifndef specified_anncycle_co2_lowlev
C
C     * APPLY CORRECTION EVERY ISBEG TIME STEP
C
           IF(N.EQ.ICO2.AND.MOD(KOUNT,ISBEG).EQ.0)THEN
             DO IL=IL1,IL2
               XROW(IL,ILEV+1,N) = XROW(IL,ILEV+1,N) + XSFXCORR(N)*
     1                          FACSF/(DSHJ(IL,ILEV)*PRESSG(IL))
             ENDDO
           ENDIF
#endif
#endif
#endif
        ELSEIF(ITRSRF(N).EQ.-1) THEN
          DO IL=IL1,IL2
            XSFXROW(IL,N)     = (XMMR-XROW(IL,ILEV+1,N))*
     1                          (DSHJ(IL,ILEV)*PRESSG(IL))/FACSF
            XROW(IL,ILEV+1,N) = XMMR
          ENDDO
        ELSEIF(ITRSRF(N).EQ.-2) THEN
          DO IL=IL1,IL2
            XSFXROW(IL,N) = (XMMR-XROW(IL,2,N))*
     1                      (DSHJ(IL,1)*PRESSG(IL))/FACSF
            XROW(IL,2,N)  = XMMR
          ENDDO
        ENDIF
  146 CONTINUE
C=======================================================================
C     * TRACER-SPECIFIC INJECTIONS.
C
#include "insemip3.h"
#if ((defined(pla) && defined(pam)) || !defined(pla))
C=======================================================================
C     * TRACER SINKS.
C
#ifndef pla
      CALL XTSINK3(XROW,PRESSG,DSHJ,SHJ,THROW(1,2),HROW(1,2),SHTJ,
     1             IBCO,IBCY,IOCO,IOCY,ISSC,IDUC,
     2             ILG,IL1,IL2,ILEV,LEV,NTRAC,DTADV               )
#endif
C
C     *  Total ice concentration and average gt over ice now passed in
C     *  to DRYDEP6.
C
      DO I=IL1,IL2
        TICN(I)=0.
        GTROWI(I)=273.16  ! dummy value not use in drydep6.
        IF(FLNDROW(I).LT.1.)                                     THEN
          RNUM = FAREROT(I,IOSIC)*GTROT(I,IOSIC)
          RDEN = FAREROT(I,IOSIC)
          IF(IULAK.GT.0)                  THEN
            RNUM = RNUM + FAREROT(I,IULAK)*LUINROW(I)*GTROT(I,IULAK)
            RDEN = RDEN + FAREROT(I,IULAK)*LUINROW(I)
          ENDIF
          IF(IRLIC.GT.0)                  THEN
            RNUM = RNUM + FAREROT(I,IRLIC)*GTROT(I,IRLIC)
            RDEN = RDEN + FAREROT(I,IRLIC)
          ENDIF
          TICN(I)=RDEN/(1.-FLNDROW(I))
C
          IF(RDEN.GT.0.)                  THEN
            GTROWI(I)=RNUM/RDEN
          ENDIF
        ENDIF
      ENDDO
C
      CALL DRYDEP6(XROW,
     1             FLNDROW,GTROWL,GTROWI,
     2             PRESSG,DSHJ,THROW(1,2),
     3             SHJ,TICN,SNOROWL,ZSOI,QROW(1,2),ZSNM,
     4             ZFOR,DEPBROL,DD4ROW,DD6ROW,
     5             DDDROW,DDBROW,DDOROW,DDSROW,
     6             SAVERAD,ISVCHEM,
     7             IBCO,IBCY,IOCO,IOCY,ISSA,ISSC,
     8             IDUA,IDUC,ISO2,ISO4,IPAM,DTADV,
     9             ILG,IL1,IL2,ILEV,LEV,NTRAC)
#if defined (xtradust)
      DO IL=IL1,IL2
        ZSPDROW(IL)=ZSPDROW(IL)+ZSPD(IL)       *SAVERAD
        GUSTROW(IL)=GUSTROW(IL)+GUSTROL(IL)    *SAVERAD
        VGFRROW(IL)=VGFRROW(IL)+(1.-BSFRAC(IL))*FLNDROW(IL)*SAVERAD
        SMFRROW(IL)=SMFRROW(IL)+SMFRAC(IL)     *SAVERAD
      ENDDO
#endif
#endif
C=======================================================================
C     * VERTICAL DIFFUSION, SURFACE FLUXES AND SCREEN-LEVEL FIELDS.
C       ----------------------------------------------------------------
#if defined (xtrals)
      DO L=1,ILEV
      DO IL=IL1,IL2
        CNDROL (IL,L) = 0.
        DEPROL (IL,L) = 0.
      ENDDO
      ENDDO
#endif
C
C     * UPDATING TFROW TO BE CONSISTENT WITH MODIFIED THROW.
C
      CALL THCAL4 (THROWX,TFROW,THROW(1,2),GTROW,
     1     SHJ,SHTJ,SHXKJ,ILEV,ILEV+1,ILG,IL1,IL2)
      if (switch_use_tke) then
         CALL VRTDFTKE(THROW(1,2), QROW(1,2), UROW,     VROW,     XROW,
     1             UTG,        VTG,
     2             UFSIROL,    VFSIROL,   UFSOROL,  VFSOROL,
     3             UFSROL,     VFSROL,    UFSROW,   VFSROW,
     +             UFSINSTROL, VFSINSTROL,
     4             PBLTROW,
     5             CNDROL,     DEPROL,    WSUB, RKMROL, RKHROL, RKQROL,
     +             XLMROW,     TKEMROW,   SVARROW,   XLMROT,
 
         !-------- OUTPUTS OR UPDATED INPUTS ARE ABOVE THIS LINE,
         !-------- INPUTS ARE BELOW.
 
     6             GTROT,      QGROT,     CDMROT,    QFSROT,  HFSROT,
     7             GTROW,      QGROW,     CDM,       QFSROL,  HFSROL,
     8             FAREROT,    PRESSG,    CHTOP,     ZSPD,    FLNDROW,
     9             CQFXROW,    CHFXROW,   UTENDCV,   VTENDCV,
     A             UTENDGW,    VTENDGW,   TSGB,      TFROW,   SGJ,
     B             SGBJ,       SHTXKJ,    SHXKJ,     SHTJ,    SHTJ(1,2),
     C             SHJ,        DSGJ,      DSHJ,      CVSGROW,
     D             ITRPHS,     ILWC,      IIWC,      IOWAT,   IOSIC,
     E             DTADV,      DELT,      ILG,       IL1,     IL2,
     F             IM,         ILEV,      ILEV+1,    LEVS,    NTRAC,
     G             IPAM,       ISAVLS,    SAVERAD,   SAVEBEG           )
      else
         CALL VRTDF22(THROW(1,2), QROW(1,2), UROW,     VROW,     XROW,
     1             UTG,        VTG,
     2             UFSIROL,    VFSIROL,   UFSOROL,  VFSOROL,
     3             UFSROL,     VFSROL,    UFSROW,   VFSROW,
     +             UFSINSTROL, VFSINSTROL,
     4             ALMXROW,    ALMCROW,   PBLTROW,
     5             CNDROL,     DEPROL,    WSUB, RKMROL, RKHROL, RKQROL,
 
         !-------- OUTPUTS OR UPDATED INPUTS ARE ABOVE THIS LINE,
         !-------- INPUTS ARE BELOW.
 
     6             GTROT,      QGROT,     CDMROT,    QFSROT,  HFSROT,
     7             GTROW,      QGROW,     CDM,       QFSROL,  HFSROL,
     8             FAREROT,    PRESSG,    CHTOP,     ZSPD,   FLNDROW,
     9             CQFXROW,    CHFXROW,   UTENDCV,   VTENDCV,
     A             UTENDGW,    VTENDGW,   TSGB,      TFROW,   SGJ,
     B             SGBJ,       SHTXKJ,    SHXKJ,     SHTJ,    SHTJ(1,2),
     C             SHJ,        DSGJ,      DSHJ,      CVSGROW, ZCLF,
     D             ITRPHS,     ILWC,      IIWC,      IOWAT,   IOSIC,
     E             DTADV,      ILG,       IL1,       IL2,     IM,
     F             ILEV,       ILEV+1,    LEVS,      NTRAC,   IPAM,
     G             ISAVLS,     SAVERAD,   SAVEBEG                      )
      endif
C
#if defined (xtrals)
C     * ACCUMULATE CONDENSATION AND DEPOSITION FROM MIXING
C     * INTO DIAGNOSTIC OUTPUT ARRAYS.
C
      DO L=1,ILEV
      DO IL=IL1,IL2
        CNDROW (IL,L) = CNDROW (IL,L) + CNDROL (IL,L)*SAVERAD
        DEPROW (IL,L) = DEPROW (IL,L) + DEPROL (IL,L)*SAVERAD
        VITERM        = PRESSG(IL)*DSHJ(IL,L)/GRAV
        VCNDROW(IL)   = VCNDROW(IL) + VITERM*CNDROL (IL,L)*SAVERAD
        VDEPROW(IL)   = VDEPROW(IL) + VITERM*DEPROL (IL,L)*SAVERAD
      ENDDO
      ENDDO
#endif

      DO 520 L=1,ILEV
      DO 520 IL=IL1,IL2
             RKMROW(IL,L)  = RKMROW(IL,L) + RKMROL(IL,L)*SAVERAD
             RKHROW(IL,L)  = RKHROW(IL,L) + RKHROL(IL,L)*SAVERAD
             RKQROW(IL,L)  = RKQROW(IL,L) + RKQROL(IL,L)*SAVERAD
             DTODT         = (THROW(IL,L+1)-TXROW(IL,L))*RCDT
             DQODT         = ( QROW(IL,L+1)-QXROW(IL,L))*RCDT
#if defined (tprhsc)
             TTPVROW(IL,L) = TTPVROW(IL,L) + DTODT*SAVERAD
#endif
#if defined (qprhsc)
             QTPVROW(IL,L) = QTPVROW(IL,L) + DQODT*SAVERAD
#endif
#if defined (uprhsc)
             DUODT         = ( UROW(IL,L  )-UXROW(IL,L))*RCDT
             UTPVROW(IL,L) = UTPVROW(IL,L) + DUODT*SAVERAD
#endif
#if defined (vprhsc)
             DVODT         = ( VROW(IL,L  )-VXROW(IL,L))*RCDT
             VTPVROW(IL,L) = VTPVROW(IL,L) + DVODT*SAVERAD
#endif
             TTPVROL(IL,L) = DTODT
             QTPVROL(IL,L) = DQODT
  520 CONTINUE
C
#if defined (xprhsc)
          DO 521 N=1,NTRAC
          DO 521 L=1,ILEV
          DO 521 IL=IL1,IL2
            DXODT           = ( XROW(IL,L+1,N)-XXROW(IL,L,N))*RCDT
            XTPVROW(IL,L,N) = XTPVROW(IL,L,N) + DXODT*SAVERAD
  521     CONTINUE
#endif
#if (defined(pla) && defined(pam))
C
C     * TUNING PARAMETER FOR PLA DUST
C     * (SCALE FACTOR FOR WIND STRESS THRESHOLD).
C
        CUSCPLA=1.45
C=====================================================================
C     * PIECEWISE LOGNORMAL APPROXIMATION (PLA) AEROSOL MODEL (PAM).
C
        ZFSH(IL1:IL2)=0.
        LEVA=22
        CALL PAMDRIV(OEDNROW,OERCROW,OIDNROW,OIRCROW,SVVBROW,
     1               PSVVROW,SVMBROW,SVCBROW,PNVBROW,PNMBROW,
     2               PNCBROW,PSVBROW,PSMBROW,PSCBROW,QNVBROW,
     3               QNMBROW,QNCBROW,QSVBROW,QSMBROW,QSCBROW,
     4               QGVBROW,QGMBROW,QGCBROW,QDVBROW,QDMBROW,
     5               QDCBROW,ONVBROW,ONMBROW,ONCBROW,OSVBROW,
     6               OSMBROW,OSCBROW,OGVBROW,OGMBROW,OGCBROW,
     7               DEVBROW,PDEVROW,DEMBROW,DECBROW,DIVBROW,
     8               PDIVROW,DIMBROW,DICBROW,REVBROW,PREVROW,
     9               REMBROW,RECBROW,RIVBROW,PRIVROW,RIMBROW,
     1               RICBROW,
     2               XROW,SFRCROL,IAIND,ILG,ILEVP1,NTRAC,MSGP2,
     3               IL1,IL2,ISO2,IHPO,IGS6,IGSP,NTRACP,
     4               ILEV,ICAN,MSGP1,ZH,ZF,PH,PF,DP,THROW,QROW,
     5               QTN,HMN,RHC,HROW(1,2),WG,WSUB,ZMRATEP,ZMLWC,ZFSNOW,
     6               ZFRAIN,ZCLF,CLRFR,CLRFS,ZFEVAP,ZFSUBL,
     7               PBLTROW,SMFRAC,FCS,FGS,FC,FG,
     8               ZSPD,ZSPDSO,ZSPDSBS,CDML,CDMNL,USTARBS,
     9               FLNDROW,FWATROW,SICNROW,GTROWBS,FNROL,
     1               FCANROW,SPOTROW,ST02ROW,ST03ROW,ST04ROW,
     2               ST06ROW,ST13ROW,ST14ROW,ST15ROW,ST16ROW,
     3               ST17ROW,SUZ0ROW,BSFRAC,PDSFROW,ATAU,ZFSH,PRESSG,
     4               SGPP,OGPP,DOCEM1,DOCEM2,DOCEM3,DOCEM4,DBCEM1,
     5               DBCEM2,DBCEM3,DBCEM4,DSUEM1,DSUEM2,DSUEM3,
     6               DSUEM4,O3PHS,HNO3PHS,NH3PHS,NH4PHS,DTADV,
     7               CO2_PPM,KOUNT,TMIN,ZCDNROW,BCICROW,DEPBROL,
     8               CORNROW,CORMROW,RSN1ROW,RSM1ROW,
     9               VRN1ROW,VRM1ROW,RSN2ROW,RSM2ROW,VRN2ROW,
     1               VRM2ROW,RSN3ROW,RSM3ROW,VRN3ROW,VRM3ROW,
     2               VNCNROW,VASNROW,VSCDROW,VGSPROW,SNCNROW,
     3               SSUNROW,SCNDROW,SGSPROW,DEFXROW,DEFNROW,
     4               ACASROW,ACOAROW,ACBCROW,ACSSROW,ACMDROW,
     5               NTROW,N20ROW,N50ROW,N100ROW,N200ROW,
     6               WTROW,W20ROW,W50ROW,W100ROW,W200ROW,CCNROW,
     7               CCNEROW,CC02ROW,CC04ROW,CC08ROW,CC16ROW,
     8               RCRIROW,SUPSROW,VOAEROW,VBCEROW,VASEROW,
     9               VMDEROW,VSSEROW,VOAWROW,VBCWROW,VASWROW,
     1               VMDWROW,VSSWROW,VOADROW,VBCDROW,VASDROW,
     2               VMDDROW,VSSDROW,VOAGROW,VBCGROW,VASGROW,
     3               VMDGROW,VSSGROW,VASIROW,VAS1ROW,VAS2ROW,
     4               VAS3ROW,HENRROW,O3FRROW,H2O2FRROW,WPARROW,
     5               VCCNROW,VCNEROW,DMACROW,DMCOROW,DNACROW,
     6               DNCOROW,DUWDROW,DUSTROW,DUTHROW,FALLROW,
     7               FA10ROW,FA2ROW ,FA1ROW ,USMKROW,DEFAROW,
     8               DEFCROW,SICN_CRT,SAVERAD,ISVDUST,LEVA)
C
C     * DIAGNOSTIC CALCULATIONS FOR AEROSOL OPTICAL AND OTHER
C     * PROPERTIES.
C
      CALL PAMDIAG(XROW,IAIND,ILG,ILEVP1,NTRAC,IL1,IL2,NTRACP,
     1             ILEV,DP,THROW,RHC,PH,CLDTROL,CSZROW,
     2             SSLDROW,RESSROW,VESSROW,DSLDROW,REDSROW,
     3             VEDSROW,BCLDROW,REBCROW,VEBCROW,OCLDROW,
     4             REOCROW,VEOCROW,AMLDROW,REAMROW,VEAMROW,
     5             FR1ROW,FR2ROW,SULIROW,RSUIROW,VSUIROW,
     6             F1SUROW,F2SUROW,BCLIROW,RBCIROW,VBCIROW,
     7             F1BCROW,F2BCROW,OCLIROW,ROCIROW,VOCIROW,
     8             F1OCROW,F2OCROW,SDVLROW,SDNUROW,SDMAROW,
     9             SDACROW,SDCOROW,SSSNROW,SMDNROW,SIANROW,
     1             SSSMROW,SMDMROW,SEWMROW,SSUMROW,SOCMROW,
     2             SBCMROW,SIWMROW,TNSSROW,TNMDROW,TNIAROW,
     3             TMSSROW,TMMDROW,TMOCROW,TMBCROW,TMSPROW,
     4             SNSSROW,SNMDROW,SNIAROW,SMSSROW,SMMDROW,
     5             SMOCROW,SMBCROW,SMSPROW,SIWHROW,SEWHROW,
     6             PM25ROW,PM10ROW,DM25ROW,DM10ROW,SAVERAD,IRADFORCE)
#endif
C====================================================================
C     * RE-DEFINE CARBON TRACER MMR UNDER CERTAIN OPTIONS.
C
#if defined (carbon)
#if defined (specified_co2)
        XROW(1:ILG,2:ILEV+1,ICO2) = RMCO2
#endif
#if defined (specified_anncycle_co2_lowlev)
        XROW(IL1:IL2,ILEV+1,ICO2) = XROW(IL1:IL2,ILEV+1,ICO2) +
     1                              OFFSET_CO2_MMR_LOWLEVP
#endif
#endif
C====================================================================
C     * CALCULATE THE DIAGNOSTIC VERTICALLY-INTEGRATED TRACERS.
C
      DO 620 N=1,NTRAC
          DO 600 IL=IL1,IL2
          XTVIROS(IL,N)=0.
          DO 600 JK=1,ILEV
              XTVIROS(IL,N) = XTVIROS(IL,N) +
     1                        PRESSG(IL)*DSHJ(IL,JK)/GRAV*
     2                        XROW(IL,JK+1,N)
              XTVIROW(IL,N) = XTVIROW(IL,N) +
     1                        PRESSG(IL)*DSHJ(IL,JK)/GRAV*
     2                        XROW(IL,JK+1,N)*SAVERAD
              XTVIROM(IL,N) = XTVIROM(IL,N) +
     1                        PRESSG(IL)*DSHJ(IL,JK)/GRAV*
     2                        XROW(IL,JK+1,N)*SAVEMON
  600     CONTINUE
  620 CONTINUE
C========================================================================
C     * CALCULATION OF PRECIPITABLE WATER.
C
      PWATROL(IL1:IL2) = 0.0
C
      DO 650 L=1,ILEV
      DO 650 IL=IL1,IL2
         PWATROL(IL) = PWATROL(IL) + DSHJ(IL,L)*PRESSG(IL)*QROW(IL,L+1)/
     1                 GRAV
  650 CONTINUE
C=======================================================================
C     * ACCUMULATE DIAGNOSTIC OUTPUT FIELDS.

      DO 955 IL=IL1,IL2
          PWATROW(IL)   = PWATROW(IL) + PWATROL(IL) * SAVERAD
          PWATROM(IL)   = PWATROM(IL) + PWATROL(IL) * SAVEMON
          PWAT3HROW(IL) = PWAT3HROW(IL) + PWATROL(IL) * SAVE3HR
          PSAROW (IL)   = PSAROW (IL) + 0.01 * PRESSG (IL) * SAVERAD
          PWATIROL(IL)  = PWATROL(IL)
 955   CONTINUE
C====================================================================
C     * ACCUMULATE THE LOWEST MODEL LEVEL ("SURFACE") TRACER FIELD.
C
       DO N=1,NTRAC
       DO IL=IL1,IL2
         RHOAIR = SHJ(IL,ILEV)*PRESSG(IL)/(RGAS*THROW(IL,LEV))
         XSRFROW(IL,N)=XSRFROW(IL,N)+XROW(IL,LEV,N)*RHOAIR*SAVERAD
#if defined decoupled_bgc_co2
C        FOR C4MIP RADIATIVELY COUPLED SIMULATION MAKE OCEAN SEE PI CO2
C        I.E. BIOGEOCHEMISTRY IS DECOUPLED
         IF(N.EQ.ICO2)THEN
           XSRFROL(IL,N)=XSRFROL(IL,N)+284.317*1.5188126*1.E-6*SAVEBEG
         ELSE
           XSRFROL(IL,N)=XSRFROL(IL,N)+XROW(IL,LEV,N)     *SAVEBEG
         ENDIF
#else
         XSRFROL(IL,N)=XSRFROL(IL,N)+XROW(IL,LEV,N)       *SAVEBEG
#endif
       ENDDO
       ENDDO
C=====================================================================
C     * CALCULATE TOTAL WATER.
C
      DO 973 L=1,ILEV
      DO 973 IL=IL1,IL2
        XROW(IL,L+1,IH2O) = QROW(IL,L+1)/(1.-QROW(IL,L+1)) +
     1                      XROW(IL,L+1,ILWC) + XROW(IL,L+1,IIWC)
  973 CONTINUE
C
C      * STORE BC DEPOSITION FOR USE AT NEXT TIMESTEP.
C
       DEPBROW(IL1:IL2)=DEPBROL(IL1:IL2)
C=======================================================================
C
C     * ACCUMULATE THE SURFACE FLUX (REAL OR IMPLIED).
C
      DO N=1,NTRAC
      DO IL=IL1,IL2
        XFSROW(IL,N) = XFSROW(IL,N) + XSFXROW(IL,N)*SAVERAD
      ENDDO
      ENDDO
C=======================================================================
C     * CALCULATE TENDENCIES FOR TEMPERATURE, SPECIFIC HUMIDITY AND
C     * TRACERS. ALSO OUTPUT FINAL SPECIFIC HUMIDITY AND TRACER
C     * MIXING RATIOS.
C
      DO L=1,ILEV
      DO IL=IL1,IL2
        TTG  (IL,L)   = TTG(IL,L) + (THROW(IL,L+1)-TG(IL,L))*RCDT
        QTG  (IL,L)   = (QROW (IL,L+1)-QG(IL,L))*RCDT
        QOROW(IL,L)   =  QROW(IL,L+1)
      ENDDO
      ENDDO
C
      DO N=1,NTRAC
      DO L=1,ILEV
      DO IL=IL1,IL2
        XTG  (IL,L,N) = (XROW(IL,L+1,N)-XG(IL,L,N))*RCDT
        XOROW(IL,L,N) =  XROW(IL,L+1,N)
      ENDDO
      ENDDO
      ENDDO
C
C     * ADD HEAT GENERATED BY DRAG ON MOMENTUM FIELD (ALL PROCESSES)
C     * INTO TEMPERATURE TENDENCY. ALSO CALCULATE PBL HEIGHT.
C
      DO 974 IL=IL1,IL2
          PBLHROL(IL) = 0.
  974 CONTINUE
C
      DO 975 L=ILEV,1,-1
      DO 975 IL=IL1,IL2
          DTODT         = - (UG(IL,L)*UTG(IL,L) +
     1                       VG(IL,L)*VTG(IL,L) )/CPRES
          TTG(IL,L)     = TTG(IL,L) + DTODT
          IF(L.GE.NINT(PBLTROW(IL))) THEN
            PBLHROL(IL) = PBLHROL(IL) + DZ(IL,L)
          ENDIF
#if defined (tprhsc)
          TTPKROW(IL,L) = TTPKROW(IL,L) + DTODT*SAVERAD
#endif
  975 CONTINUE
C
C     * FOR NOW, PBL HEIGHT IS NOT ACCUMULATED. SHOULD IT BE IN THE
C     * FUTURE, THE INSTANTANEOUS CALCULATION (PBLHROL) IS AVAIALABLE.
C
      DO 976 IL=IL1,IL2
          PBLHROW(IL) = PBLHROL(IL)
  976 CONTINUE

#if defined (tprhs)
C
C     * ACCUMULATE TEMPERATURE TENDENCY.
C
      DO 992 L=1,ILEV
      DO 992 IL=IL1,IL2
          TTPROW(IL,L) = TTPROW(IL,L) + TTG(IL,L)*SAVERAD
  992 CONTINUE
#endif
#if defined (qprhs)
C
C     * ACCUMULATE SPECIFIC HUMIDITY TENDENCY.
C
      DO 993 L=1,ILEV
      DO 993 IL=IL1,IL2
          QTPROW(IL,L) = QTPROW(IL,L) + QTG(IL,L)*SAVERAD
  993 CONTINUE
#endif
#if defined (uprhs)
C
C     * ACCUMULATE U-WIND TENDENCY.
C
      DO 994 L=1,ILEV
      DO 994 IL=IL1,IL2
          UTPROW(IL,L) = UTPROW(IL,L) + UTG(IL,L)*SAVERAD
  994 CONTINUE
#endif
#if defined (vprhs)
C
C     * ACCUMULATE V-WIND TENDENCY.
C
      DO 995 L=1,ILEV
      DO 995 IL=IL1,IL2
          VTPROW(IL,L) = VTPROW(IL,L) + VTG(IL,L)*SAVERAD
  995 CONTINUE
#endif
#if defined (xprhs)
C
C     * ACCUMULATE TRACER TENDENCY.
C
      DO N=1,NTRAC
      DO L=1,ILEV
        DO IL=IL1,IL2
          XTPROW(IL,L,N) = XTPROW(IL,L,N) + XTG(IL,L,N)*SAVERAD
        ENDDO
      ENDDO
      ENDDO
#endif
C INSTANTANEOUS SAMPLES FOR DIAGNOSTICS
      DO L=1,ILEV
        DO IL=IL1,IL2
          TTPROL(IL,L) = TTG(IL,L)
          QTPROL(IL,L) = QTG(IL,L)
        END DO ! IL
      END DO  ! L

      call physici_exit_checkpoint%capture(
     &  xg, xtg, xorow, ug, utg, vg, vtg, tg, ttg, wg, qg, qtg, qorow,
     &  pressg, shtj, sgj, shj, sgbj, dsgj, dshj, radj, arearow,
     &  dlonrow, tmin, il1, il2 )
      RETURN
C=======================================================================
 6000 FORMAT('1INSIDE PHYSICS:')
 6010 FORMAT(' NEGATIVE PRECIPITATION DETECTED =',E12.2,', (LON,LAT)=',
     1         2I10)
 6020 FORMAT(' GT RESET AT ',2I10,E12.3)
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
