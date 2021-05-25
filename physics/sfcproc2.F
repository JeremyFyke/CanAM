#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE SFCPROC2(
     1               HFSROL, HFLROL, QFSROL, TFXROW, QFXROW,
     2               HFSROT, CDMROT, QGROT,  QFSROT,
     3               QGROW,  CDHROW, CDMROW,  EFROW, GSNOROW,
     +              ROF3HROL, PCPN3HROW,
     4                FCROL,   FGROL,   FCSROL,       FGSROL,
     5              SFCTROW,SFCQROW,SFCUROW,SFCVROW,SFCHROW,
     6              CSALROL,SALBROL,EMISROW,CSALROT,SALBROT,EMISROT,
     7                GTROT, SNOROT,  ANROT,RHONROT, FNROT,
     8                TNROT,  TTROT,  TVROT, WVLROT, WVFROT,  MVROT,
     9               SICROW,  ZNROL,SICNROW,  GTROW,
     A              FLNDROW, FLKRROW, FLKUROW, FWATROW,
     B              LRINROW, LRIMROW, LUINROW, LUIMROW, 
     C              HLAKROW, LLAKROW, BLAKROW, 
     D              LDMXROW, LZICROW,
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
     E             ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
     F              HMFNROL, DZGROW,PORGROW,FCAPROW,
     I              BEGIROL,BEGKROL,BEGLROL,BEGOROL,BEGROL,
     +              BWGIROL,BWGKROL,BWGLROL,BWGOROL,BWGROL,
     J              QFSLROL,QFSOROL,
     K              ROFROL, ROFROW, ROFOROL,ROFOROW,
     L              SLIMROL,SLIMRsh,SLIMRlh,
     +              QFNROL, QFVFROL,
     M              FSGVROW,FSGGROW,FLGVROW,FLGGROW,HFSVROW,HFSGROW,
     N              HMFVROW,HMFNROW,HFCNROW,HFCVROW,PIVFROW,PIVLROW,
     O               PINROW, PIGROW, QFGROW, QFNROW,QFVLROW,QFVFROW,
     P              FSGNROW,FLGNROW,HFSNROW,ROFVROW,ROFNROW,ROVGROW,
     Q              WTRVROW,WTRNROW,WTRGROW,HFLVROW,HFLNROW,
     R              HFLGROW,  TGROT,THLQROT,THICROT, WGFROW, WGLROW,
     S              HFCGROW,QFVGROW,HMFGROW,GFLXROW, PETROW,  GAROW,
     T              ROFSROW,ROFBROW,WTABROW,ILMOROW,  UEROW, HBLROW,
     U              FCANROT,ALVCROT,ALICROT,LNZ0ROT,PAMXROT,PAMNROT,
     V              CMASROT,ROOTROT,SANDROT,CLAYROT,ORGMROT,
     W              DLZWROT,PORGROT, THRROT, THMROT,  BIROT,PSISROT,
     X              GRKSROT,THRAROT,HCPSROT, TCSROT,THFCROT,PSIWROT,
     Y              THLWROT, SOCIROT,ZBTWROT,ISNDROT,IGDRROT,
     Z              THLROW, ULROW,  VLROW, 
     +              VMODL,   GUSTROL,CO2ROW, DLONROW,
     +              BSFRAC, SMFRAC, GTROWL,SNOROWL,FNROL,
     +               VMODSO,  VMODSBS,GTROWBS,USTARBS,CDML,CDMNL,
     +               FCANROW,LNZ0ROW,
     +              TAROW,  QAROW,   ZRFMROW,ZRFHROW,
     +               PREROW, RPREROW, SPREROW, SDEPROT, DRNROT,
     +              TBASROT,  FNROW,PCPNROW, PCPNROL, SMLTROL,
     +               FSFROL, FDLROL, FSDROL, FSVROL, FSIROL,
     +               CSDROL, CSFROL, FSGROL, FLGROL,
     +               FSFROT, FDLROT, FSDROT, FSVROT, FSIROT,
     +               CSDROT, CSFROT, FSGROT, FLGROT,
     +               FVGROW, FVNROW,SKYGROW,SKYNROW,HSEAROL,
     +               CSZROW,PRESROW, GTAROW,  DRROW,CLDTROL,
     +              TPNDROT,ZPNDROT, TACROT, QACROT,WSNOROT,TSFSROT,
     +                TGROW,ZPNDROW,TBASROW,  ANROW,  TNROW,RHONROW,
     +               SNOROW,  TVROW, WVLROW, WVFROW,  TTROW,
     +                MVROW,WSNOROW,FAREROT,FSDBROT,FSFBROT,FSSBROT,
     +              CSDBROT,CSFBROT,WRKAROL,WRKBROL,
     +                 RADJ,   AREAROW, ILSL,     JL,
     +                 JLAT,    IL1,    IL2,
     +                 DELT,   IDAY,   MDAY,   INCD, KSTART,
     +                KOUNT,   GMT,
     +                SAVEBEG,SAVERAD,SAVE3HR,ICTEMMOD,SICN_CRT,KSALB,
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
     +             REFROW, REFROT, BCSNROW, BCSNROT, DEPBROW,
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
C
C     *
C     * Mar 17/2020 - E.Chan.     - Split land component out to a separate
C     *                             routine CLASS_CTEM.
C     * Nov 03/2018 - M.Lazare.   - Pass in GSNOROW to be accumulated and
C     *                             saved out after.
C     *                           - Pass in SAVE3HR, also ROF3HROL,PCPN3HROW to
C     *                             be accumulated and saved out after.
C     * Oct 05/2018 - M.Lazare.   - Saved CTEM fields now represent values over
C     *                             land portion of grid cell, not over whole
C     *                             grid cell area.
C     * Oct 02/2018 - M.Lazare.   - Add FCOL to CTEMG so that exists on timesteps
C     *                             where CTEM is not called, so garbage is not
C     *                             put into FCOLROT from FCOLGAT in the call to
C     *                             CTEMS at those timesteps.
C     * Sep 25/2018 - M.Lazare.   - Remove setting of GTROT(IL,IOWAT)=GTROL
C     *                             (comes directly from COUPLER_IN directly).
C     * Aug 23/2018 - Vivek Arora - Remove PFHC and PEXF from arguments list
C     *                             and subsequent passing to CTEM
C     *                             Include additional CMIP6 output variables
C     * Aug 14/2018 - M.Lazare.     - Remove GTROL.
C     * Aug 13/2018 - M.Lazare.     - Removes first settings of GCROT (redone below).
C     * Aug 13/2018 - M.Lazare.     - Removes IOCEAN and ICEMOD and related old
C     *                               code to mixed-layer model.
C     *                             - Removes "coupler_specified_bc" references.
C     *                             - Removes {GT,SIC,SICN}ROM and {SIC,SICN}ROL.
C     * Aug 12/2018 - M.Lazare.     Removes IOCEAN.EQ.0 section and internal arrays 
C     *                             {DSICROW/GAT,GCROW,GCPREV,GTPREV,SICNPREV}
C     * Aug 02/2018 - M.Lazare.   - DRNGAT increased from 0.005 to 0.1.
C     * Aug 01/2018 - M.Lazare.     Remove unused RESROW.
C     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
C     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to 
C     *                             PAL/ROL.
C     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
C     *                             PAL/ROL.
C     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
C     * Feb 02/2018 - M.Lazare.   Bugfix: QEVPGAT->HFLGAT in call to
C     *                           CLASSL. 
C     * Aug 10/2017 - M.Lazare.   - Add calculations for new FNROT
C     *                             and FNROW now aggregated over
C     *                             all tiles in usual manner.
C     *                           - WSNOROT now dimensioned IM 
C     *                             instead of NTLD to support
C     *                             calculations over sea/lake ice.
C     * Aug 07/2017 - M.Lazare.   New Git verison.
C     * Mar 03/2015 - M.Lazare.   Final version for gcm18 with:
C     *                           - Added diagnostic fields for NEMO/CICE.
C     *                           - Seaice/snow thermodynamics now
C     *                             done similar to previous way
C     *                             with a single ice-sheet over
C     *                             the grid. So, a slightly
C     *                             modified oifpst8 is called outside
C     *                             the gathered region, similar to
C     *                             icadjst5.
C     *                           - Water and ice are separate as 
C     *                             separate tiles under the "NTWT"
C     *                             section, so typically NTWT=2.
C     *                             Various indices are calculated
C     *                             as pointers into the NTWT arrays
C     *                             to deal with water and ice 
C     *                             separately.
C     *                           - Background support for fractional
C     *                             lakes is put in place. FLAKROW is
C     *                             passed in from the initialization
C     *                             and an empty section for lakes is 
C     *                             added. FWATROW is calculated as a 
C     *                             residual.
C     *                           - As a consequence of the above,
C     *                             a generalized GATPREP is called
C     *                             separately for each of {land,lakes,ocean}.
C     *                           - The dimensions of land arrays are
C     *                             now based on NLND and not IM.
C     *                           - The ocean/ice section has been 
C     *                             completely revised, with separate
C     *                             ocean/ice albedoe routines
C     *                           - As a consequence of the above,
C     *                             surface emissivity has been promoted
C     *                             to a tiled EMISROT field and defined
C     *                             for each tile appropriately. The
C     *                             same is true for all-sky surface
C     *                             albedo (SALBROT) and clear-sky
C     *                             surface albedo (CSALROT).
C     *                           - The dynamic seaice model calculations
C     *                             have been moved out of OIFPST_ into
C     *                             this routine.
C     *                           - If running with CTEM read through
C     *                             the coupler, we fool CLASST into
C     *                             thinking that we are not running
C     *                             with CTEM, so that the CLASS
C     *                             canopy resistance is used. This
C     *                             is done by defining locally a new
C     *                             variable ICTEMMODT accordingly
C     *                             and passing that into CLASST as
C     *                             ICTEMMOD. Note that for CLASSA,
C     *                             we still pass in ICTEMMOD so that
C     *                             the CTEM calculations are done there.
C     *                             This approach may be revisited!!!
C     *                           - The drainage field is set to a
C     *                             lower value of 0.005.
C     *                           - The land surface albedo is now
C     *                             based on a look-up table pointing
C     *                             into a new initialization SOCI
C     *                             (soil colour index) field.
C     * Oct 28/2014 - M.Lazare.   Interim version SFCPROC2 for gcm18 to 
C     *                           support general tiling (not just land)
C     *                           integrated with fractional land
C     *                           mask:
C     *                           - The number of tiles for land,
C     *                             lake and water/ice are
C     *                             specified (as input) as:
C     *                             NTLD, NTLK AND NTWT,
C     *                             respectively. These **must** sum
C     *                             to IM, the total number of tiles,
C     *                             or an abort condition is generated.
C     *                             Also, that must **always** be the 
C     *                             tiling sequence order.
C     *                           - Added NTLD,NTLK and NTWT
C     *                             to call.
C     *                           - Added {ILKMOS,JLKMOS} in addition
C     *                             to {ILMOS,JLMOS} and {IWMOS,JWMOS}
C     *                             and we use start/end indexes to access 
C     *                             the appropriate sections for each of
C     *                             the land,lake and water/ice. 
C     *                           - Call to new GATPREP2 to support
C     *                             the above philosophy.
C     *                           - A placeholder is created for
C     *                             the lakes code.
C     *                           - MIDROT is removed since not used
C     *                             in the new formulation.
C     *                           - The fractional area of land within
C     *                             a grid square (FLNDROW) is 
C     *                             used to do calculations
C     *                             grid fractions of water and land
C     *                             within each grid square. 
C     *                           - In-line COISS code into water/ice
C     *                             subsection and adjust to fit new
C     *                             methodology.
C     *                           - ALTGROL removed for land, replaced
C     *                             by usual CSALROL and SALBROL, with
C     *                             CSALGAT,SALBGAT now
C     *                             defined/declared/calculated over
C     *                             land.
C     *                           - Remove unused ALSWROL and ALLWROL.
C     *                             Now, ALSWGAT and ALLWGAT, which
C     *                             used to be scattered into the ROL
C     *                             counterparts, are stored into ALTG
C     *                             for Jason's 4-band formulation.
C     *                           - TISLROW and TZSROW are removed
C     *                             since the gathered arrays are
C     *                             now used for ocean/ice now also.
C     *                           - GTROT added and used similar to SNOROT.
C     *                           - Ocean BC now done in gathered space
C     *                             (over water/ice).
C     *                           - DSICROW removed (physics too), since
C     *                             only needed internally as DSICGAT. 
C     *                             FLNDROW is passed in and gathered/
C     *                             scattered, used to define changed
C     *                             FAREGAT.
C     *                           - Remove MASKGAT which is not needed
C     *                             with the new PHSIL7.
C     *                           - Set GCROW=-1. if MASKROW=-1. near
C     *                             the end of the routine, needed for
C     *                             fractional land mask.
C     * Nov 22/2013 - M.Lazare.   Cosmetic change to remove GFLXROT
C     *                           and accumulate over gathered tiles.
C     *                           This required a change to not
C     *                           scatter GFLXGAT into GFLXROT in
C     *                           CLASSS.
C     * Nov 17/2013 - M.Lazare/   Final version for gcm17:
C     *               M.Namazi/   - ZSNMAX1 passed into BCCONC
C     *               J.Cole/       instead of ZSNMAX and ZSNMAX2 
C     *               K.Vonsalzen.  passed into RDSDPS instead of
C     *                             ZSNMAX and these values now
C     *                             defined, based on "pla" switch.
C     *                           - Proper calculation of ROFN
C     *                             accumulated diagnostic array
C     *                             (several places).
C     *                           - Set AN to zero if SNO is zero
C     *                             (consistency checks) for both
C     *                             land and water/ice.
C     *                           - No snowfall melt term for BEGROL
C     *                             over water.
C     *                           - No SNOROW term in call to BCCONC
C     *                             in conjunction with changes in
C     *                             that routine (not used).                 
C     * Aug 29/2013 - M.Lazare.   - Bugfix which removes
C     *                             "ELSEWHERE" after snowgrain
C     *                             size calculations over seaice.
C     * Aug 19/2013 - M.Lazare.   - Move calculation of QFXGAT
C     *                             from CLASST to CLASSW, to be
C     *                             consistent with modifcation to
C     *                             QFSGAT done in CLASSW.
C     * Aug  6/2013 - M.Lazare/   - Implement code changes
C     *               M.Namazi/     to support CTEM.
C     *               J.Cole/     - Change BEG calculation for
C     *               D.Verseghy/   more accurate and
C     *               V.Aurora.     consistent energy conservation.
C     *                             BEGROL over water now includes
C     *                             melting of snowfall, while
C     *                             BEGROL over land now includes
C     *                             the contribution of all canopy,
C     *                             snow and ground energy terms.
C     *                           - Add code for new
C     *                             "coupler_specified_bc" option.
C     *                           - Set drainage formulation to
C     *                             that of CLASS_v2.7.
C     *                           - Implement extensive code
C     *                             changes to support new
C     *                             "isnoalb" cpp option.
C     *                           - Revised calls to new PSIZES_17
C     *                             and revised COISS.
C     *                           - DRNGAT=0.1 everywhere.
C     * Jan 06/2012 - M.Lazare.   Properly declare PRESGAT to be of
C     *                           size ILGM instead of ILG. 
C     * Nov 26/2011 - M.Lazare.   Support for CTEM in CLASSA/APREP,
C     *                           including passing through new
C     *                           coupler field PAIC.
C     * Nov 23/2011 - M.Lazare.   Default now IPCP=4, with RPREROW
C     *                           and SPREROW passed in and then
C     *                           into COISS.
C     * Oct 21/2011 - M.Lazare.   Ocean/ice code now self-contained
C     *                           in a new called subroutine "COISS"
C     *                           and this renamed from CLASS15J to
C     *                           SFCPROC.     
C     * Oct 18/2011 - M.Lazare.   Pass IGDR through the machinery, 
C     *                           originating in CLASSB, so that one
C     *                           consistent calculation is used
C     *                           in GRDRAN/GRINFL/WEND.
C     * Oct 13/2011 - M.Lazare.   - Remove TSFGAT.
C     * Oct 07/2011 - M.Lazare.   - Add QLWAVG as an internal work array
C     *                             output from CLASST (instead of being
C     *                             internal to CLASST) to accomodate RPN.
C     *                           - Gather VMODGAT from VMODL in CLASSG 
C     *                             and use in CLASST (with possible
C     *                             gustiness effect) instead of calculating
C     *                             it internally (as "VA").
C     * Oct 06/2011 - M.Lazare.   Add: GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
C     * SEP 08/2011 - M.LAZARE/   NEW VERSION FOR GCM15J:
C     *               E.CHAN.     - ENV,QROWL,DSHJL REMOVED (UNUSED).
C     *                           - NEW VERSION CLASS 3.5 REPLACING 2.7X.
C     * MAY 10/2010 - M.LAZARE.   PREVIOUS VERSION FOR GCM15I:
C     *                           - BSFRAC DEFINED INSTEAD OF (1.-VGFRAC),
C     *                             IN CONJUNCTION WITH CHANGES TO
C     *                             PHYSICS DRIVER.
C     *                           - CTEM IMPLEMENTATION WITH CPP
C     *                             DIRECTIVES.
C     *                           - ADD DIAGNOSTIC CALCULATION OF
C     *                             SURFACE RELATIVE HUMIDITY.
C     *                           - REVISED CALLS TO NEW SUBROUTINE
C     *                             VERSIONS: PHSIL6,ICADJST4,OIFLUX9,
C     *                             CLASSA7,CLASST9.
C     *                           - CONDITIONAL SECTIONS ON IOCEAN
C     *                             COMBINED NEAR BEGINNING OF ROUTINE,
C     *                             MOVING DEFINITION OF SICN_CRT
C     *                             INSIDE (REPLACING UPDATE DIRECTIVE
C     *                             BY CPP DIRECTIVE) AND ALSO DEFINING
C     *                             SICN_CRT=0.15 FOR COUPLED RUNS EVEN
C     *                             THOUGH NOT USED AT THE MOMENT.
C     *                           - INITIALIZE QG,ROF,EF GATHERED
C     *                             ARRAYS (LIKE DID IN GEM).
C     * FEB 23/2009 - M.LAZARE.   PREVIOUS VERSION CLASS15H FOR GCM15H:
C     *                           - REMOVE UNNEEDED DEFINITIONS OF
C     *                             "ROFTMP", "EFTMP" AND "QGTMP"
C     *                             BEFORE CLEAR-SKY CALL TO OIFPRP8.
C     *                             THESE ARE NOT NEEDED AS THEY ARE
C     *                             WELL-DEFINED OUTPUT FOR THAT ROUTINE.  
C     *                           - USES NEW "PSIZES_15H".
C     * JAN 17/2008 - M.LAZARE.   PREVIOUS VERSION CLASS15G FOR GCM15G:
C     *                           - PASS IN EMISS (SURFACE EMISSIVITY)
C     *                             AND USE IN SURFACE ENERGY BALANCE
C     *                             CALCULATION.
C     *                           - ZSPD PASSED IN FROM PHYSICS (AS
C     *                             VMODL) INSTEAD OF GUSTROL, SINCE
C     *                             ZSPD CONTAINS GUSINESS EFFECT 
C     *                             ALREADY. A GATHERED ARRAY VMODGAT
C     *                             IS THUS DEFINED INSTEAD OF GUSTGAT
C     *                             AND VMODGAT IS USED DIRECTLY
C     *                             IN SUBSEQUENT ROUTINES.
C     *                           - CALLS NEW ROUTINES: OIFPRP8,
C     *                             OIFLUX8, CLASSA6, CLASST8,
C     *                             CLASSW7, PSIZES_15G.
C     * JUN 26/2006 - M.LAZARE.   PREVIOUS VERSION CLASS15F FOR GCM15F:
C     *                           - DEFINE TWO NEW GATHERED 1-D FIELDS
C     *                             (DLONGAT,RADJGAT) AND PASS THESE
C     *                             TO CLASSA5 (AND THEN ON TO APREP3),
C     *                             INSTEAD OF PASSING UNGATHERED
C     *                             FIELDS AND "ILAND" GATHERED INDEX
C     *                             COUNTER. THIS HELPS WITH PLUG
C     *                             COMPATABILITY BETWEEN GCM/RCM USE
C     *                             AND STAND-ALONE USE, AND HELPS
C     *                             RESOLVING ISSUES OF REAL VS REAL*8.
C     *                           - USE VARIABLES INSTEAD OF CONSTANTS
C     *                             IN INTRINSICS SUCH AS "MAX" OR 
C     *                             "MIN", TO ENABLE COMPILING WITH
C     *                             IMPLICIT REAL*8 IN 32-BIT MODE.  
C     *                           - DELT,IDAY,MDAY,INCD PASSED THROUGH 
C     *                             CALL AND "TIMES" COMMON BLOCK REMOVED.
C     *                           - INTERNAL WORKSPACE "WRK" AND ASSOCIATED
C     *                             POINTERS NO LONGER USED - ALL ROUTINES
C     *                             USE THEIR OWN INTERNAL WORKSPACE. THIS
C     *                             RESULTS IN NEW ROUTINES WITH ASSOCIATED
C     *                             REVISED CALLS: ICADJST3,OIFLUX7,OIFPST6,
C     *                             CLASSA5,CLASST7,CLASSW6.
C     *                           - FOR EXTRA CALL TO OIFPRP6 FOR CLEAR-SKY
C     *                             CALCULATIONS, THE USE OF "WRK" AND
C     *                             ASSOCIATED POINTERS IS REPLACED BY 
C     *                             NEW INTERNAL WORK ARRAYS: SNOTMP,ROFTMP,
C     *                             EFTMP,QGTMP,ANTMP.   
C     *                           - "USES" PSIZES_15F INSTEAD OF PSIZES_15D. 
C     *                           - CALLS NEW OIFPRP7 INSTEAD OF OIFPRP6,
C     *                             IE UNUSED COMMON BLOCK "EPSICE" REMOVED).
C     *                           - CALLS NEW PHSIL5 INSTEAD OF PHSIL4,  
C     *                             IE VARIABLES NOT CONSTANTS PASSED TO
C     *                             INTRINSICS SUCH AS "MAX".
C     * DEC 15/2005 - M.LAZARE.   PREVIOUS VERSION CLASS15D FOR GCM15D/E:
C     *                           - "USES" PSIZES_15D INSTEAD OF PSIZES_15B.
C     *                           - NOW PASSES IN SPACE FOR WORK ARRAY GUSTL
C     *                             AND SCATTERS THIS TO GUSTROL, WHICH IS
C     *                             PASSED BACK TO AGCM AND SUBSEQUENTLY 
C     *                             USED.
C     *                           - CALLS NEW VERSION OF ROUTINES WHICH
C     *                             NOW CALCULATE THIS GUSTINESS FIELD:
C     *                             CLASST6,OIFPRP6,OIFLUX6.  
C     *                           - CALLS NEW CLASSA4 WHICH IN TURN CALLS
C     *                             NEW GRALB3, FOR REVISED DRY SOIL
C     *                             SURFACE ALBEDO. 
C     *                           - USES NEW PSIZES_15I MODULE.
C
      USE PSIZES_19
C
      IMPLICIT REAL   (A-H,O-Z),
     +INTEGER (I-N)
C*************************************************************************
C     * DRIVER ROUTINE FOR "CLASS" (CANADIAN LAND SURFACE SCHEME) (GCM15J).
C*************************************************************************
C
C     * GATHERED ARRAY SIZES.
C
      INTEGER, PARAMETER :: ILGIM=ILG*IM
C
      LOGICAL CLASSIC
C
C     * SURFACE TYPE INFORMATION ARRAYS (FRACTIONS).
C
      REAL, DIMENSION(ILG)  :: FLNDROW 		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)  :: FLKRROW		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)  :: FLKUROW		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)  :: FWATROW 		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILGM) :: FLKRGAT		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILGM) :: FLKUGAT		!<Variable description\f$[units]\f$
C
C     * Arrays to calculate soil albedo.
C
      REAL, DIMENSION(ILG)     :: ALGWVROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)     :: ALGWNROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)     :: ALGDVROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG)     :: ALGDNROT 	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILG,NTLD,IGND) :: TGROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THLQROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THICROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,NTLD) :: TPNDROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: ZPNDROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: TBASROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: TVROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: WVLROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: WVFROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: TTROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: MVROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: TACROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD) :: QACROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,IM) ::ANROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::TNROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::RHONROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::FNROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::SNOROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::GTROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::FAREROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::WSNOROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::REFROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::BCSNROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::EMISROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::CDMROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::QGROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::HFSROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) ::QFSROT	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILGM) ::
     1      ANGAT,   TNGAT,   RHONGAT, FNGAT,
     2      SNOGAT,  GTGAT,            WSNOGAT,
     3      REFGAT,  BCSNGAT, EMISGAT
C
      REAL, DIMENSION(ILG,IM,NBS) :: CSALROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM,NBS) :: SALBROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILGM,NBS) :: CSALGAT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILGM,NBS) :: SALBGAT	!<Variable description\f$[units]\f$
C
C     * TILE AGGREGATES OF THE ABOVE ROT FIELDS:
C
      REAL, DIMENSION(ILG,NBS) :: CSALROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NBS) :: SALBROL	!<Variable description\f$[units]\f$
C     
      REAL, DIMENSION(ILG,NTLD,4) :: TSFSROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILGM) ::
     1      DEPBGAT,         TZSGAT,
     2      TCSNGAT, GSNOGAT
C    
C     * GRID-AVERAGED VERSIONS OF LAND SURFACE PROGNOSTIC VARIABLES (OUTPUT).
C
      REAL, DIMENSION(ILG,IGND) :: TGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND) :: GFLXROW	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG) :: ZPNDROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TBASROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ANROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: RHONROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SNOROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GTROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WVLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WVFROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TTROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: MVROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WSNOROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: REFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BCSNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: EMISROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: DEPBROW	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILG) :: BEGIROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BEGKROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BEGLROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BEGOROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BEGROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BWGIROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BWGKROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BWGLROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BWGOROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BWGROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFSLROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFSOROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SLIMROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SLIMRsh	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SLIMRlh	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILG) :: QFNROL
      REAL, DIMENSION(ILG) :: QFVFROL
C
C     * LOCAL GATHERED ARRAYS.
C
      REAL, DIMENSION(ILGM) :: PCSNGAT, GCGAT,
     2                         TISLGAT, HSEAGAT
C
C     * GATHER-SCATTER INDEX ARRAYS.
C
      INTEGER, DIMENSION(ILGM) :: ILMOS, JLMOS, IKMOS, JKMOS,
     1                            IWMOS, JWMOS
C
C     * CANOPY AND SOIL INFORMATION ARRAYS.
C     * (THE LAST DIMENSION OF MOST OF THESE ARRAYS IS GIVEN BY
C     * THE NUMBER OF SOIL LAYERS (IGND), THE NUMBER OF BROAD 
C     * VEGETATION CATEGORIES (ICAN), OR ICAN+1.
C
      REAL, DIMENSION(ILG,NTLD,ICANP1) ::FCANROT!<Variable description\f$[units]\f$ 
      REAL, DIMENSION(ILG,NTLD,ICANP1) ::LNZ0RO !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,ICANP1) ::ALVCROT!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,ICANP1) ::ALICROT!<Variable description\f$[units]\f$
C      
      REAL, DIMENSION(ILG,NTLD,ICAN) :: PAMXROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,ICAN) :: PAMNROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,ICAN) :: CMASROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,ICAN) :: ROOTROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,NTLD,IGND) :: PORGROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: DLZWROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THRROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THMROT  !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: BIROT   !<Variable description\f$[units]\f$	
      REAL, DIMENSION(ILG,NTLD,IGND) :: PSISROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: GRKSROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THRAROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: HCPSROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: TCSROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THFCROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: THLWROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: PSIWROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: ZBTWROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,NTLD)      ::  DRNROT		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD)      ::  SOCIROT	!<Variable description\f$[units]\f$

      INTEGER ISNDROT(ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      INTEGER IGDRROT(ILG,NTLD)		!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILG,NTLD,IGND) :: SANDROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: CLAYROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NTLD,IGND) :: ORGMROT !<Variable description\f$[units]\f$	
      
      REAL, DIMENSION(ILG,NTLD)      :: SDEPROT	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG,IM) ::
     1      ASVDROT, ASIDROT
      REAL, DIMENSION(ILGM) ::
     1      ASVDGAT, ASIDGAT

      DATA ASVDROT /ILGIM*  1.0/
      DATA ASIDROT /ILGIM*  1.0/
C
C     * ATMOSPHERIC AND GRID-CONSTANT INPUT VARIABLES.
C
      REAL, DIMENSION(ILG) :: RADJ	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: AREAROW	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILG) :: ZRFMROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ZRFHROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ZDMROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ZDHROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ZBLDROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CSZROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: THLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ULROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: VLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TAROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QAROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PRESROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PREROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PADRROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: VPDROW  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TADPROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: RHOAROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: RPCPROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TRPCROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SPCPROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TSPCROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: RHSIROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: DLONROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: RPREROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SPREROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CLDTROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: VMODL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GUSTROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CO2ROW	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILGM) ::            
     1      ZRFMGAT, ZRFHGAT, ZDMGAT,  ZDHGAT,
     2      CSZGAT,  THLGAT,  ULGAT,   VLGAT,
     3      TAGAT,   QAGAT,   PRESGAT, PREGAT,  PADRGAT,
     4               RHOAGAT, RPCPGAT, TRPCGAT, SPCPGAT, TSPCGAT,
     5      RHSIGAT,          RADJGAT,
     6               RPREGAT, CLDTGAT,
     7      VMODGAT, GUSTGAT 
C
      REAL, DIMENSION(ILG,IM,NBS) :: FSFBROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM,NBS) :: FSSBROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM,NBS) :: FSDBROT 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM,NBS) :: CSDBROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM,NBS) :: CSFBROT	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NBS)    :: WRKAROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,NBS)    :: WRKBROL	!<Variable description\f$[units]\f$

      REAL, DIMENSION(ILGM,NBS) ::
     1      FSFBGAT, FSSBGAT, FSDBGAT, CSDBGAT, CSFBGAT,
     2      WRKAGAT, WRKBGAT
C
C     * LAND SURFACE DIAGNOSTIC VARIABLES.
C     * ALSO: FOR NOW, THE 4 RUNOFF TEMPERATURE ARRAYS
C     *       (TROF,TROO,TROS,TROB) DO **NOT** HAVE A
C     *       "ROW" EQUIVILENT AVERAGED OVER THE MOSAIC
C     *       TILES (ONLY TO BE EVENTUALLY USED FOR
C     *       RIVER ROUTING).
C
      REAL, DIMENSION(ILG) :: CDHROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CDMROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFSROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: TFXROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFLROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFSROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFXROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PETROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GAROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: EFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GSNOROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SFCTROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SFCUROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SFCVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SFCQROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SFCHROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FCROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FGROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FGSROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FCSROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FSGVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FSGNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FSGGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FLGVROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FLGNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FLGGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFSVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFSNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFSGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFLVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFLNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFLGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HMFVROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HMFNROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFCVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HFCNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PIVFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PIVLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PINROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PIGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFVLROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: QFVFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFOROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFOROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFSROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFBROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROFNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ROVGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WTRVROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WTRNROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WTRGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: DRROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: WTABROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ILMOROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: UEROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HBLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: HMFNROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: ZNROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SMLTROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FSGROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FLGROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FSFROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FSVROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FSIROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IM) :: FDLROT !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FSGROL  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FLGROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FSFROL  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FSVROL  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FSIROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) ::FDLROL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILGM) ::    
     1      CDHGAT,    CDMGAT,    HFSGAT,    TFXGAT,    HFLGAT, 
     2      QFSGAT,    QFXGAT,    PETGAT,               EFGAT, 
     3      QGGAT,     ALSWGAT,   ALLWGAT,
     4      SFCTGAT,   SFCUGAT,   SFCVGAT,   SFCQGAT,   SFCHGAT,
     5                 FSGNGAT,   FSGGGAT,              FLGNGAT,
     6      FLGGGAT,              HFSNGAT,   HFSGGAT, 
     7      HFLNGAT,   HFLGGAT,              HMFNGAT,
     8      HFCNGAT,                         PINGAT,    PIGGAT,
     9      QFGGAT,    QFNGAT,                          ROFGAT, 
     B                                       ROFNGAT,
     C                 WTRNGAT,   WTRGGAT,   DRGAT, 
     D                                       ZNGAT,
     E      SMLTGAT
      REAL, DIMENSION(ILGM) ::
     1      FSGGAT, FLGGAT,         FSVGAT, FSIGAT, FDLGAT
C      
      REAL, DIMENSION(ILGM,IGND)   :: HMFGGAT, HFCGGAT
      REAL, DIMENSION(ILG,IGND)    :: HMFGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: HFCGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: QFVGROW	!<Variable description\f$[units]\f$
C      
C     * ARRAYS USED FOR OUTPUT AND DISPLAY PURPOSES.
C
      REAL, DIMENSION(ILG,IGND)    :: WGFROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: WGLROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: DZGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: PORGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,IGND)    :: FCAPROW	!<Variable description\f$[units]\f$
C
      REAL, DIMENSION(ILG) :: ROF3HROL		!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PCPN3HROW      	!<Variable description\f$[units]\f$
C
C     * ARRAYS USED FOR OTHER PURPOSES IN PHYSICS.
C
      REAL, DIMENSION(ILG,ICANP1)  :: FCANROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,ICANP1)  :: LNZ0ROW	!<Variable description\f$[units]\f$
      
      REAL, DIMENSION(ILGM) :: QLWAVG ! Also used outside of land component.

      REAL, DIMENSION(ILG) :: PCPNROW  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: PCPNROL 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FVGROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FVNROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SKYGROW	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SKYNROW 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: BSFRAC 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SMFRAC  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GTROWL   	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: SNOROWL	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: FNROL   	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: VMODSO  	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: VMODSBS 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: GTROWBS 	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: USTARBS	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CDML	!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG) :: CDMNL	!<Variable description\f$[units]\f$
C
C===========================================================================
C     * Internal arrays to support 4-band solar for land surface.
C
      REAL, DIMENSION(ILG,NBS) :: LFSDBROL,LFSFBROL,LFSSBROL, 
     +                            LCSDBROL,LCSFBROL
      REAL, DIMENSION(ILG,IM,NBS) :: LFSDBROT,LFSFBROT,LFSSBROT,
     +                               LCSDBROT,LCSFBROT
C=============================================================================
C     * CTEM VARIABLES (DIMENSIONED EVEN IF NOT USED).
C
      REAL RMATCROT(ILG,NTLD,ICAN,IGND)	!<Variable description\f$[units]\f$
      REAL RTCTMROT(ILG,NTLD,ICTEM,IGND)!<Variable description\f$[units]\f$

      REAL CFCANROT(ILG,NTLD,ICANP1)	!<Variable description\f$[units]\f$
      REAL CALVCROT (ILG,NTLD,ICANP1)	!<Variable description\f$[units]\f$
      REAL CALICROT(ILG,NTLD,ICANP1) 	!<Variable description\f$[units]\f$

      REAL AILCROT  (ILG,NTLD,ICAN)	!<Variable description\f$[units]\f$
      REAL PAICROT  (ILG,NTLD,ICAN)	!<Variable description\f$[units]\f$
      REAL SLAICROT (ILG,NTLD,ICAN)	!<Variable description\f$[units]\f$
      REAL ZOLNCROT (ILG,NTLD,ICAN)	!<Variable description\f$[units]\f$
      REAL CMASCROT (ILG,NTLD,ICAN) 	!<Variable description\f$[units]\f$

      REAL FCANCROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL TODFCROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL AILCGROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL SLAIROT  (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL CO2CG1ROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL CO2CG2ROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL CO2CS1ROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL CO2CS2ROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$

      REAL CFLUXCSROT(ILG,NTLD)		!<Variable description\f$[units]\f$
      REAL CFLUXCGROT(ILG,NTLD)		!<Variable description\f$[units]\f$
C
C     * INPUT FIELDS TO MAIN CTEM ROUTINE FROM AVERAGE OVER
C     * COUPLING PERIOD OF PREVIOUS COUPLING CYCLE.
C
      REAL TBARRTL  (ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      REAL TBARCRTL (ILG,NTLD,IGND) 	!<Variable description\f$[units]\f$
      REAL TBARCSRTL(ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      REAL TBARGRTL (ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      REAL TBARGSRTL(ILG,NTLD,IGND) 	!<Variable description\f$[units]\f$
      REAL THLIQCRTL(ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      REAL THLIQGRTL(ILG,NTLD,IGND)	!<Variable description\f$[units]\f$
      REAL THICECRTL(ILG,NTLD,IGND) 	!<Variable description\f$[units]\f$
C
      REAL ANCSRTL  (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL ANCGRTL  (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL RMLCSRTL (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL RMLCGRTL (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
C
      REAL TARTL    (ILG,NTLD)		!<Variable description\f$[units]\f$
      REAL FSNOWRTL (ILG,NTLD) 		!<Variable description\f$[units]\f$
      REAL TCANORTL (ILG,NTLD)		!<Variable description\f$[units]\f$
      REAL TCANSRTL (ILG,NTLD)		!<Variable description\f$[units]\f$
C
C     * INPUT/OUTPUT FIELDS FROM MAIN CTEM ROUTINE.
C
      REAL SOILCROT (ILG,NTLD,ICTEMP1)	!<Variable description\f$[units]\f$
      REAL LITRCROT (ILG,NTLD,ICTEMP1)	!<Variable description\f$[units]\f$
      REAL ROOTCROT (ILG,NTLD,ICTEM) 	!<Variable description\f$[units]\f$
      REAL STEMCROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL GLEAFCROT(ILG,NTLD,ICTEM) 	!<Variable description\f$[units]\f$
      REAL BLEAFCROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL FALLHROT (ILG,NTLD,ICTEM) 	!<Variable description\f$[units]\f$
      REAL POSPHROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL LEAFSROT (ILG,NTLD,ICTEM) 	!<Variable description\f$[units]\f$
      REAL GROWTROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL LASTRROT (ILG,NTLD,ICTEM) 	!<Variable description\f$[units]\f$
      REAL LASTSROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL THISYLROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL STEMHROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL ROOTHROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL TEMPCROT (ILG,NTLD,2)	!<Variable description\f$[units]\f$
      REAL ROOTDROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL AILCBROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL BMASVROT (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL VEGHROT  (ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
C
      REAL CVEGROT(ILG,NTLD)	!<Variable description\f$[units]\f$
      REAL CDEBROT(ILG,NTLD)	!<Variable description\f$[units]\f$
      REAL CHUMROT(ILG,NTLD) 	!<Variable description\f$[units]\f$
      REAL FCOLROT(ILG,NTLD)	!<Variable description\f$[units]\f$
C
      REAL CVEGROW(ILG) !<Variable description\f$[units]\f$
      REAL CDEBROW(ILG)	!<Variable description\f$[units]\f$
      REAL CHUMROW(ILG)	!<Variable description\f$[units]\f$
      REAL CLAIROW(ILG) !<Variable description\f$[units]\f$
      REAL CFNPROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFNEROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFRVROW(ILG) !<Variable description\f$[units]\f$
      REAL CFGPROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFNBROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFFVROW(ILG) !<Variable description\f$[units]\f$
      REAL CFFDROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFLVROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFLDROW(ILG) !<Variable description\f$[units]\f$
      REAL CFLHROW(ILG)	!<Variable description\f$[units]\f$
      REAL CBRNROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFRHROW(ILG) !<Variable description\f$[units]\f$
      REAL CFHTROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFLFROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFRDROW(ILG) !<Variable description\f$[units]\f$
      REAL CFRGROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFRMROW(ILG)	!<Variable description\f$[units]\f$
      REAL CVGLROW(ILG) !<Variable description\f$[units]\f$
      REAL CVGSROW(ILG)	!<Variable description\f$[units]\f$
      REAL CVGRROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFNLROW(ILG) !<Variable description\f$[units]\f$
      REAL CFNSROW(ILG)	!<Variable description\f$[units]\f$
      REAL CFNRROW(ILG)	!<Variable description\f$[units]\f$
      REAL CH4HROW(ILG)	!<Variable description\f$[units]\f$
      REAL CH4NROW(ILG)	!<Variable description\f$[units]\f$
      REAL WFRAROW(ILG)	!<Variable description\f$[units]\f$
      REAL CW1DROW(ILG) !<Variable description\f$[units]\f$
      REAL CW2DROW(ILG)	!<Variable description\f$[units]\f$
      REAL FCOLROW(ILG)	!<Variable description\f$[units]\f$
C
      REAL CFGPROL(ILG)	!<Variable description\f$[units]\f$
      REAL CFRVROL(ILG)	!<Variable description\f$[units]\f$
      REAL CFRHROL(ILG)	!<Variable description\f$[units]\f$
      REAL CFRDROL(ILG)	!<Variable description\f$[units]\f$
      
      REAL CURFROW(ILG,ICTEM)	!<Variable description\f$[units]\f$
C
      REAL BRFRROW(ILG)   !< baresoilFrac\f$[units]\f$
      REAL C3CRROW(ILG)   !< cropFracC3\f$[units]\f$
      REAL C4CRROW(ILG)   !< cropFracC4\f$[units]\f$
      REAL CRPFROW(ILG)   !< cropFrac\f$[units]\f$
      REAL C3GRROW(ILG)   !< grassFracC3\f$[units]\f$
      REAL C4GRROW(ILG)   !< grassFracC4\f$[units]\f$
      REAL GRSFROW(ILG)   !< grassFrac\f$[units]\f$
      REAL BDTFROW(ILG)   !< treeFracBdlDcd\f$[units]\f$
      REAL BETFROW(ILG)   !< treeFracBdlEvg\f$[units]\f$
      REAL NDTFROW(ILG)   !< treeFracNdlDcd\f$[units]\f$
      REAL NETFROW(ILG)   !< treeFracNdlEvg\f$[units]\f$
      REAL TREEROW(ILG)   !< treeFrac\f$[units]\f$
      REAL VEGFROW(ILG)   !< vegFrac\f$[units]\f$
      REAL C3PFROW(ILG)   !< c3PftFrac\f$[units]\f$
      REAL C4PFROW(ILG)   !< c4PftFrac\f$[units]\f$
      REAL CLNDROW(ILG)   !< cLand\f$[units]\f$

C
      REAL WETFROW(ILG)		!<Variable description\f$[units]\f$
      REAL WETSROW(ILG)		!<Variable description\f$[units]\f$
      REAL LGHTROW(ILG)		!<Variable description\f$[units]\f$
C
C     * CTEM PFT FRACTIONS.
C
      REAL PREFROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
      REAL NEWFROT(ILG,NTLD,ICTEM)	!<Variable description\f$[units]\f$
C
      INTEGER    ICTEMMOD	!<Variable description\f$[units]\f$
      REAL GCMIN, GCMAX                                        
C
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
C
C===========================================================
C     * LAKE INPUT FIELDS:
C
      REAL, DIMENSION(ILG)  :: HLAKROW, LLAKROW, BLAKROW
      REAL, DIMENSION(ILGM) :: HLAKGAT, LLAKGAT, BLAKGAT
C
C     * LAKE I/O FIELDS:
C
      REAL, DIMENSION(ILG)     :: LRIMROW, LRINROW,
     1                            LUIMROW, LUINROW,
     2                            LDMXROW, LZICROW
C
      REAL, DIMENSION(ILGM)    :: LRIMGAT, LRINGAT,
     1                            LUIMGAT, LUINGAT,
     2                            LDMXGAT, LZICGAT 
#if defined (cslm)
C
      REAL, DIMENSION(ILG)     :: DELUROW, DTMPROW,
     1                            EXPWROW, GREDROW,  
     2                            RHOMROW, T0LKROW,
     3                            TKELROW, NLKLROW
      REAL, DIMENSION(ILG,NLKLM) :: TLAKROW

      REAL, DIMENSION(ILGM)    :: DELUGAT, DTMPGAT,
     1                            EXPWGAT, GREDGAT,  
     2                            RHOMGAT, T0LKGAT,
     3                            TKELGAT
      REAL, DIMENSION(ILGM,NLKLM) :: TLAKGAT
      INTEGER, DIMENSION(ILGM) :: NLKLGAT
C
      REAL, DIMENSION(ILG)     :: FLGLROW, FNLROW,
     1                            FSGLROW, HFCLROW,  
     2                            HFLLROW, HFSLROW,
     3                            HMFLROW, PILROW,
     4                            QFLROW
#endif
#if defined (flake)
      REAL, DIMENSION(ILG)     :: LTICROW, LTSNROW,
     1                            LTAVROW, LSHPROW,  
     2                            LTMXROW, LTWBROW,
     3                            LZSNROW

      REAL, DIMENSION(ILGM)    :: LTICGAT, LTSNGAT,
     2                            LTAVGAT, LSHPGAT,  
     3                            LTMXGAT, LTWBGAT,
     4                            LZSNGAT
#endif
C=========================================================================
C     * Arrays used solely for the ocean routines.
C
C     Input:
C 
      REAL, DIMENSION(ILG,IM) :: GCROT, FSDROT, CSDROT, CSFROT
      REAL, DIMENSION(ILG) :: 
     1      FSDROL,  CSDROL,  CSFROL, 
     2      GTAROW,  HSEAROL
      
      INTEGER, DIMENSION(ILG) :: ILSL, JL
C
C     Input/Output: 
C
      REAL, DIMENSION(ILG) ::  SICROW, SICNROW
C
C     Internal:
C
      REAL, DIMENSION(ILGM) :: SLIMGAT
      REAL, DIMENSION(ILGM) :: GTAGAT,   SICGAT,
     1                         RAINGAT,  SNOWGAT,
     2                         VMODSOGAT,WCAPGAT
#if defined (cslm)
C
C     * INTERNAL WORK ARRAYS FOR CSLM ROUTINE "CLASSL":
C
      real sniceh(ilgm), roficeh(ilgm), g0slgat(ilgm), tsed(ilgm)
C
C     * CLASS COMMON BLOCK FOR CSLM.
C
      COMMON /LAKECON/ TKECN,TKECF,TKECE,TKECS,HDPTHMIN,
     1                 TKEMIN,DELMAX,DELMIN,EMSW,DELZLK,DELSKIN,
     2                 DHMAX,TKECL,DUMAX
C
C     * DEFINE LAKE PARAMETERS.
C
      DATA   EMSW,    DHMAX,   DUMAX
     1/      0.97,    2.0,     0.1  /

      DATA   TKECN,   TKECF,   TKECE,   TKECS,   TKECL
     1/      1.33,    0.25,    1.15,    0.20,    0.2350 /

      DATA   HDPTHMIN, TKEMIN, DELMAX, DELMIN, DELZLK, DELSKIN
     1/      0.5,      1.0E-12, 5.0,   0.5,    0.5,    0.050  /
#endif
C======================================================================
C     * COMMON BLOCKS USED IN CLASS:
C
      REAL            WW,     TW,    A,     ASQ,  GRAV, RGAS,  RGOCP,
     1                RGOASQ, CPRES,  RGASV,  CPRESV
      REAL            PI,     RVORD, TFREZ, HS,   HV,   DAYLNT
      REAL            CSNO,   CPACK, GTFSW, RKHI, SBC,  SNOMAX
      REAL            HCPW,HCPICE,HCPSOL,HCPOM,HCPSND,HCPCLY,
     1                SPHW,SPHICE,SPHVEG,SPHAIR,RHOW,RHOICE,
     2                TCGLAC,CLHMLT,CLHVAP
      COMMON /PARAMS/ WW,     TW,    A,     ASQ,  GRAV, RGAS,  RGOCP,
     1                 RGOASQ, CPRES,  RGASV,  CPRESV
      COMMON /PARAM1/ PI,     RVORD, TFREZ, HS,   HV,   DAYLNT
      COMMON /PARAM3/ CSNO,   CPACK, GTFSW, RKHI, SBC,  SNOMAX
      COMMON /PARAM5/ CONI,DENI,SICMIN,DFSIC,CONF
      COMMON /CLASS4/ HCPW,HCPICE,HCPSOL,HCPOM,HCPSND,HCPCLY,
     1                SPHW,SPHICE,SPHVEG,SPHAIR,RHOW,RHOICE,
     2                TCGLAC,CLHMLT,CLHVAP      
C
C     * TILE ARRAYS IN NAMELISTS PASSED IN/OUT THROUGH COMMON BLOCKS.
C
      INTEGER ILTNAM,IKTNAM,IWTNAM
      COMMON /ILTILE/ ILTNAM (NTLD)
      COMMON /IKTILE/ IKTNAM (NTLKD)
      COMMON /IWTILE/ IWTNAM (NTWT)
C
C     * COMMON BLOCKS TO HOLD INDEX OF WATER/ICE TILES.
C
      COMMON /ISTIND  / IULAK, IRLWT, IRLIC, IOWAT, IOSIC
C
#if defined (pla)
      REAL, PARAMETER :: ZSNMIN=5.E-2,ZSNMAX1=20.E-2,ZSNMAX2=25.E-2
#else
      REAL, PARAMETER :: ZSNMIN=5.E-2,ZSNMAX1=10.E-2,ZSNMAX2=25.E-2
#endif

C Define parameters for "climatological" snow grain size.  Use 2 values,
C one for sea-ice (based on discussion with Josh King, ECCC) and one
C for all other land types.  Pass them into the snow grain growth routines.

      REAL, PARAMETER :: REFF0_LAND = 5.452563E-5 ! SSA = 60 m^2/kg
      REAL, PARAMETER :: REFF0_SEA  = 1.090513E-4 ! SSA = 30 m^2/kg

C
C     * THE FOLLOWING SWITCHES SELECT DIFFERENT RUN OPTIONS.
C
C     * IF IZREF=1, THE BOTTOM OF THE ATMOSPHERIC MODEL IS TAKEN
C     * TO LIE AT THE GROUND SURFACE.
C     * IF IZREF=2, THE BOTTOM OF THE ATMOSPHERIC MODEL IS TAKEN
C     * TO LIE AT THE LOCAL ROUGHNESS HEIGHT.
C
C     * IF ISLFD=0, DRCOEF IS CALLED FOR SURFACE STABILITY CORRECTIONS
C     * AND THE ORIGINAL GCM SET OF SCREEN-LEVEL DIAGNOSTIC CALCULATIONS 
C     * IS DONE.
C     * IF ISLFD=1, DRCOEF IS CALLED FOR SURFACE STABILITY CORRECTIONS
C     * AND SLDIAG IS CALLED FOR SCREEN-LEVEL DIAGNOSTIC CALCULATIONS. 
C     * IF ISLFD=2, FLXSURFZ IS CALLED FOR SURFACE STABILITY CORRECTIONS
C     * AND DIASURF IS CALLED FOR SCREEN-LEVEL DIAGNOSTIC CALCULATIONS. 
C
C     * IF IPCP=1, THE RAINFALL-SNOWFALL CUTOFF IS TAKEN TO LIE AT 0 C.
C     * IF IPCP=2, A LINEAR PARTITIONING OF PRECIPITATION BETWEEEN 
C     * RAINFALL AND SNOWFALL IS DONE BETWEEN 0 C AND 2 C.
C     * IF IPCP=3, RAINFALL AND SNOWFALL ARE PARTITIONED ACCORDING TO
C     * A POLYNOMIAL CURVE BETWEEN O C AND 6 C.
C     * IF IPCP=4, RAINFALL AND SNOWFALL ARE TAKEN FROM THE RESPECTIVE
C     * INPUT FIELDS {RPREROW,SPREROW} PASSED FROM THE PHYSICS.
C
C     * ITC, ITCG AND ITG ARE SWITCHES TO CHOOSE THE ITERATION SCHEME TO
C     * BE USED IN CALCULATING THE CANOPY OR GROUND SURFACE TEMPERATURE
C     * RESPECTIVELY.  IF THE SWITCH IS SET TO 1, A BISECTION METHOD IS
C     * USED; IF TO 2, THE NEWTON-RAPHSON METHOD IS USED.
C     * THESE ARE MADE CONSISTENT WITH THE CHOICE OF ISFLD, SINCE
C     * FOR NOW (SUBJECT TO CHANGE BY DIANA LATER) EACH OF THE TWO
C     * SURFACE FLUX LAYER SCHEMES ONLY SUPPORT ONE OF THE ITERATION
C     * METHODS.
C     
C     * IF IPAI, IHGT, IALC, IALS AND IALG ARE ZERO, THE VALUES OF 
C     * PLANT AREA INDEX, VEGETATION HEIGHT, CANOPY ALBEDO, SNOW ALBEDO
C     * AND SOIL ALBEDO RESPECTIVELY CALCULATED BY CLASS ARE USED.
C     * IF ANY OF THESE SWITCHES IS SET TO 1, THE VALUE OF THE
C     * CORRESPONDING PARAMETER CALCULATED BY CLASS IS OVERRIDDEN BY
C     * A USER-SUPPLIED INPUT VALUE. 
c     * These are useful mainly for specialized stand-alone CLASS runs.
c     * Normally, they should be set to 0.
C      
      DATA IZREF /2/
      DATA ISLFD /0/  
      DATA IPCP  /4/
!     DATA IWF   /0/
C
!     DATA IPAI,IHGT,IALC,IALS,IALG  /0,0,0,0,0/
!     * IALS is passed to CLASSL. The rest are defined in CLASS_CTEM.
      DATA IALS  /0/
C
C=======================================================================
C     * Zero out fields corresponding to ROT variables which are used
C     * over BOTH land and water.
C
      SNOROW=0.  ; GTROW=0.   ; ANROW=0.   ; TNROW=0.   ; RHONROW=0. 
      REFROW=0.  ; BCSNROW=0.  ; EMISROW=0.
C
C     * Zero out sampled variables which are averaging over ALL tiles.
C     * NOTE!: This is ONLY to be done for fields not accumulated
C     *        over SAVERAD or other saving intervals, since
C     *        these are zeroed out after saving!
C
      CDHROW=0.  ; CDMROW=0.  ; HFSROL=0.  ; TFXROW=0.  ; QFSROL=0.
      QFXROW=0.  ; HFLROL=0.  ; EFROW=0.   ; QGROW=0.
      SFCTROW=0. ; SFCUROW=0. ; SFCVROW=0. ; SFCQROW=0. ; SFCHROW=0.
      ZNROL=0.   ; SMLTROL=0. ; GTROWL=0.  ; SNOROWL=0.
      FNROL=0.   ; SALBROL=0. ; CSALROL=0. ; HMFNROL=0.
C
C     * Initialize work arrays only calculated over non-land.
C
      CDMNL=0.
C-----------------------------------------------------------------------
C     * ABORT IF IPCP.NE.4 (NEW STANDARD).
C
      IF(IPCP.NE.4)                CALL XIT('SFCPROC2',-1)
C----------------------------------------------------------------------
C     * Set blending, anemometer, and screen level heights.
C
      ZBLDROW = 100.0
      ZDMROW  = 10.0
      ZDHROW  = 2.0
C
C     * General calculations useful over both land and water.
C
      CALL CLASSI(VPDROW,TADPROW,PADRROW,RHOAROW,RHSIROW,
     1            RPCPROW,TRPCROW,SPCPROW,TSPCROW,TAROW,QAROW,
     2            PREROW,RPREROW,SPREROW,PRESROW,
     3            IPCP,ILG,IL1,IL2)
C
C     * Accumulate the snowfall rate. Use partitioned snowfall
C     * rate from CLASSI.
C
      DO I=IL1,IL2
        PCPNROW(I)  = PCPNROW(I)   + SPCPROW(I)*RHSIROW(I) * SAVERAD
        PCPN3HROW(I)= PCPN3HROW(I) + SPCPROW(I)*RHSIROW(I) * SAVE3HR
        PCPNROL(I)  = SPCPROW(I)*RHSIROW(I)
      ENDDO
#if defined isnoalb
      ISNOALB = 1 ! Use new snow albedo parameterization
#else
      ISNOALB = 0 ! Use snow albedo parameterization from CLASS 3.6
#endif

      DO IB = 1,NBS
      DO I = IL1,IL2
        LFSDBROL(I,IB) = 0.
        LFSFBROL(I,IB) = 0.
        LCSDBROL(I,IB) = 0.
        LCSFBROL(I,IB) = 0.
        LFSSBROL(I,IB) = 0.
      ENDDO
      ENDDO
C
      IF (ISNOALB .EQ. 0) THEN
! PUT THE TOTAL FLUX INTO THE BAND MEAN ARRAYS
         DO M = 1,IM
           DO IB = 1,NBS
             DO I = IL1,IL2
C
C              * ENSURE POSITIVE DEFINITE.
C
               FSDROT(I,M) = MAX(FSDROT(I,M),0.)
               FSFROT(I,M) = MAX(FSFROT(I,M),0.)
               CSDROT(I,M) = MAX(CSDROT(I,M),0.)
               CSFROT(I,M) = MAX(CSFROT(I,M),0.)
               FSVROT(I,M) = MAX(FSVROT(I,M),0.)
               FSIROT(I,M) = MAX(FSIROT(I,M),0.)
C
               LFSDBROT(I,M,IB)    = FSDROT(I,M)
               LFSFBROT(I,M,IB)    = FSFROT(I,M)
               LCSDBROT(I,M,IB)    = CSDROT(I,M)
               LCSFBROT(I,M,IB)    = CSFROT(I,M)
               IF (IB .EQ. 1) THEN
                  LFSSBROT(I,M,IB) = FSVROT(I,M)
               ELSE
                  LFSSBROT(I,M,IB) = FSIROT(I,M)
               END IF
             END DO ! I
           END DO ! IB
         END DO ! M
      ELSE IF (ISNOALB .EQ. 1) THEN
! USE THE BAND-BY-BAND RESULTS
         DO IB = 1,NBS
           DO M = 1,IM
             DO I = IL1,IL2
               LFSDBROT(I,M,IB) = FSDBROT(I,M,IB)
               LFSFBROT(I,M,IB) = FSFBROT(I,M,IB)
               LCSDBROT(I,M,IB) = CSDBROT(I,M,IB)
               LCSFBROT(I,M,IB) = CSFBROT(I,M,IB)
               LFSSBROT(I,M,IB) = FSSBROT(I,M,IB)
               IF (FSFBROT(I,M,IB) .LT. 0.0 
     1             .OR. CSFBROT(I,M,IB) .LT. 0.0) THEN
                  WRITE(6,*) I,IB,FSDBROT(I,M,IB),FSFBROT(I,M,IB),
     1                            CSDBROT(I,M,IB),CSFBROT(I,M,IB)
                  CALL XIT('SFCPROC2',-2)
               END IF
             END DO ! I
           END DO ! IB
         END DO ! M
      END IF
C
      DO IB = 1,NBS
      DO I = IL1,IL2
      DO M = 1,IM
        LFSDBROL(I,IB) = LFSDBROL(I,IB) + 
     1                   FAREROT(I,M)*LFSDBROT(I,M,IB)
        LFSFBROL(I,IB) = LFSFBROL(I,IB) + 
     1                   FAREROT(I,M)*LFSFBROT(I,M,IB)
        LCSDBROL(I,IB) = LCSDBROL(I,IB) + 
     1                   FAREROT(I,M)*LCSDBROT(I,M,IB)
        LCSFBROL(I,IB) = LCSFBROL(I,IB) + 
     1                   FAREROT(I,M)*LCSFBROT(I,M,IB)
        LFSSBROL(I,IB) = LFSSBROL(I,IB) + 
     1                   FAREROT(I,M)*LFSSBROT(I,M,IB)
      ENDDO
      ENDDO
      ENDDO
C-----------------------------------------------------------------------
C       * RESET GTROT OVER SEAICE IF ICE HAS FORMED.
C       * SET GTROT TO GTFSW OVER "LEADS".
C       * REDEFINE FAREROT TO ACCOUNT FOR POSSIBLY CHANGED SICNROW.
C       * DEFINE LOCAL GCROT.
C
        DO I=IL1,IL2
          if(sicnrow(i).gt.sicn_crt .and. sicrow(i).eq.0.) then
            print *, '0inconsistent sea-ice: i,sicnrow,sicrow = ',
     1                 i,sicnrow(i),sicrow(i)
          endif
c
          IF(FLNDROW(I).EQ.0.)                               THEN
            DO N=1,NTLD
              FAREROT(I,N)=0.
              GCROT  (I,N)=-999.
              GTROT  (I,N)=0.
              SNOROT (I,N)=0.
            ENDDO
          ENDIF
C                                                                                                                                
          IF(FWATROW(I).EQ.0.)                               THEN                                                                                            
            FAREROT(I,IOWAT)=0.
            FAREROT(I,IOSIC)=0.
            GCROT (I,IOWAT)=-999.                                                                                                                             
            GCROT (I,IOSIC)=-999.   
            GTROT (I,IOWAT)=0.
            GTROT (I,IOSIC)=0.                            
            SNOROT(I,IOWAT)=0.
            SNOROT(I,IOSIC)=0.
          ELSE
C
            IF(SICNROW(I).EQ.1.) THEN
              FAREROT(I,IOWAT)=0.
              FAREROT(I,IOSIC)=FWATROW(I)       
              GCROT(I,IOWAT)=-999.
              GCROT(I,IOSIC)=1.
              GTROT(I,IOWAT)=GTFSW
            ELSE IF(SICNROW(I).LT.1. .AND. SICNROW(I).GT.SICN_CRT)THEN
              FAREROT(I,IOWAT)=(1.-SICNROW(I))*FWATROW(I)
              FAREROT(I,IOSIC)=SICNROW(I)*FWATROW(I)
              GCROT(I,IOWAT)=0.
              GCROT(I,IOSIC)=1.
            ELSE
              FAREROT(I,IOWAT)=FWATROW(I)
              FAREROT(I,IOSIC)=0.
              GCROT(I,IOWAT)=0.
              GCROT(I,IOSIC)=-999.
              GTROT(I,IOSIC)=GTFSW
C
C             * SET SNOW-RELATED "ROT" FIELDS TO ZERO.
C
              SNOROT (I,IOSIC)=0.
              BCSNROT(I,IOSIC)=0.
              ANROT  (I,IOSIC)=0.
              TNROT  (I,IOSIC)=0.
              RHONROT(I,IOSIC)=0.
              REFROT (I,IOSIC)=0.
C
C             * ZERO ALBEDO AND EMISSIVITY "ROT" FIELDS.
C
              EMISROT(I,IOSIC)   = 0.0
              SALBROT(I,IOSIC,:) = 0.0
              CSALROT(I,IOSIC,:) = 0.0
            ENDIF
          ENDIF
C
C         * ENSURE SEAICE MASS EXISTS WHEN THERE IS A SEA-ICE FRACTION.
C         * THIS MIGHT HAVE COME ABOUT DUE TO INCONSISTENT INTERPOLATION
C         * OF BOUNDARY-LAYER FORCING, FOR SICN LESS THAN THE OLD
C         * MINIMUM VALUE OF 0.15.
C
          IF(SICNROW(I).GT.0. .AND. SICROW(I).EQ.0.) THEN
            IF(SICNROW(I).GT.0.15) THEN
              CALL XIT('SFCPROC2',-3)
            ELSE
              SICROW(I)=300.*SICNROW(I)
            ENDIF
          ENDIF
C
          IF(FAREROT(I,IOWAT).LT.0. .OR. FAREROT(I,IOWAT).GT.1.) THEN
            PRINT *, '0N,I,FWAT,SICN,FARE = ',N,I,FWATROW(I),
     1                 SICNROW(I),FAREROT(I,IOWAT)
            CALL XIT('SFCPROC2',-4)
          ENDIF
C
          IF(FAREROT(I,IOSIC).LT.0. .OR. FAREROT(I,IOSIC).GT.1.) THEN
            PRINT *, '0N,I,FWAT,SICN,FARE = ',N,I,FWATROW(I),
     1                 SICNROW(I),FAREROT(I,IOSIC)
            CALL XIT('SFCPROC2',-5)
          ENDIF
        ENDDO
C-----------------------------------------------------------------------
C        * SET CHOICE OF ITTERATION PARAMATER BASED ON CHOSEN SURFACE
C        * LAYER FLUX SCHEME. 
C
!        * Moved here from land component -- ITG is passed to CLASSL.
!
         IF(ISLFD.LT.2) THEN
           ITC=1
           ITG=1 
           ITCG=1
         ELSE
           CALL XIT('SFCPROC2',-6)
         ENDIF
C-----------------------------------------------------------------
C
C***********************************************************************
C     * LAND COMPONENT.
C***********************************************************************

      ! Temporary switch. Should probably replace with a cpp directive.
      CLASSIC=.FALSE.

      IF (CLASSIC) THEN

        !call classic_interface()
        print *,'call classic_interface not yet supported'
        stop

      ELSE

      CALL CLASS_CTEM(
     1 HFSROL, HFLROL, QFSROL, TFXROW, QFXROW,
     2 HFSROT, CDMROT, QGROT,  QFSROT,
     3 QGROW,  CDHROW, CDMROW,  EFROW, GSNOROW,
     + ROF3HROL,
     4 FCROL,   FGROL,   FCSROL,       FGSROL,
     5 SFCTROW,SFCQROW,SFCUROW,SFCVROW,SFCHROW,
     6 CSALROL,SALBROL,EMISROW,CSALROT,SALBROT,EMISROT,
     7 GTROT, SNOROT,  ANROT,RHONROT, FNROT,
     8 TNROT,  TTROT,  TVROT, WVLROT, WVFROT,  MVROT,
     9 ZNROL, GTROW,
     A FLNDROW,

     E ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
     F HMFNROL, DZGROW,PORGROW,FCAPROW,
     I BEGLROL,BEGROL,
     + BWGLROL,
     J QFSLROL,
     K ROFROL, ROFROW, ROFOROL,ROFOROW,
     + QFNROL, QFVFROL,
     M FSGVROW,FSGGROW,FLGVROW,FLGGROW,HFSVROW,HFSGROW,
     N HMFVROW,HMFNROW,HFCNROW,        PIVFROW,PIVLROW,
     O PINROW, PIGROW, QFGROW, QFNROW,QFVLROW,QFVFROW,
     P FSGNROW,FLGNROW,HFSNROW,ROFVROW,ROFNROW,ROVGROW,
     Q WTRVROW,WTRNROW,WTRGROW,HFLVROW,HFLNROW,
     R HFLGROW,  TGROT,THLQROT,THICROT, WGFROW, WGLROW,
     S HFCGROW,QFVGROW,HMFGROW,GFLXROW, PETROW,  GAROW,
     T ROFSROW,ROFBROW,WTABROW,ILMOROW,  UEROW, HBLROW,
     U FCANROT,ALVCROT,ALICROT,LNZ0ROT,PAMXROT,PAMNROT,
     V CMASROT,ROOTROT,SANDROT,CLAYROT,ORGMROT,
     W DLZWROT,PORGROT, THRROT, THMROT,  BIROT,PSISROT,
     X GRKSROT,THRAROT,HCPSROT, TCSROT,THFCROT,PSIWROT,
     Y THLWROT, SOCIROT,ZBTWROT,ISNDROT,IGDRROT,
     + ULROW,   VLROW,
     + VMODL,   GUSTROL,  CO2ROW, DLONROW,
     + BSFRAC, SMFRAC, GTROWL,SNOROWL,FNROL,
     + VMODSBS,GTROWBS,USTARBS,CDML,
     + FCANROW, LNZ0ROW,
     + TAROW,  QAROW,   ZRFMROW,ZRFHROW,
     + PREROW, SDEPROT, DRNROT,
     + TBASROT, FNROW,SMLTROL,
     + FSFROT, FDLROT, FSVROT, FSIROT, FSGROT, FLGROT,

     + FVGROW, FVNROW,SKYGROW,SKYNROW,
     + CSZROW,PRESROW,  DRROW,CLDTROL,
     + TPNDROT,ZPNDROT, TACROT, QACROT,WSNOROT,TSFSROT,
     + TGROW,ZPNDROW,TBASROW,  ANROW,  TNROW,RHONROW,
     + SNOROW,  TVROW, WVLROW, WVFROW,  TTROW,
     + MVROW,WSNOROW,FAREROT,
     + RADJ,AREAROW,

     + RMATCROT,  RTCTMROT,  AILCROT,   PAICROT,
     + SLAICROT,  FCANCROT,  TODFCROT,
     + AILCGROT,  SLAIROT,
     + CFCANROT,  CALVCROT,  CALICROT,
     + ZOLNCROT,  CMASCROT,
     + CO2CG1ROT, CO2CG2ROT, CO2CS1ROT, CO2CS2ROT,
     + CFLUXCSROT,CFLUXCGROT,
     + TARTL,    FSNOWRTL, TCANORTL,  TCANSRTL,
     + TBARRTL,  TBARCRTL, TBARCSRTL, TBARGRTL,
     + TBARGSRTL,THLIQCRTL,THLIQGRTL, THICECRTL,
     + ANCSRTL,  ANCGRTL,  RMLCSRTL,  RMLCGRTL,
     + SOILCROT, LITRCROT, ROOTCROT,  STEMCROT,
     + GLEAFCROT,BLEAFCROT,FALLHROT,  POSPHROT,
     + LEAFSROT, GROWTROT, LASTRROT,  LASTSROT,
     + THISYLROT,STEMHROT, ROOTHROT,  TEMPCROT,
     + AILCBROT, BMASVROT, VEGHROT,   ROOTDROT,
     + CVEGROT,  CDEBROT,  CHUMROT,
     + PREFROT,  NEWFROT,  FCOLROT,
     + CVEGROW,  CDEBROW,  CHUMROW,
     + CLAIROW,  CFNPROW,  CFNEROW,
     + CFRVROW,  CFGPROW,  CFNBROW,
     + CFFVROW,  CFFDROW,  CFLVROW,
     + CFLDROW,  CFLHROW,  CBRNROW,
     + CFRHROW,  CFHTROW,  CFLFROW,
     + CFRDROW,  CFRGROW,  CFRMROW,
     + CVGLROW,  CVGSROW,  CVGRROW,
     + CFNLROW,  CFNSROW,  CFNRROW,
     + CH4HROW,  CH4NROW,  WFRAROW,
     + CW1DROW,  CW2DROW,  FCOLROW,   CURFROW,
     + WETFROW,  WETSROW,  LGHTROW,
     + CFGPROL, CFRVROL, CFRHROL, CFRDROL,
     + REFROW, REFROT, BCSNROW, BCSNROT, DEPBROW,
C
     +  ZDMROW,  ZDHROW, ZBLDROW,
     +  VPDROW, TADPROW, PADRROW, RHOAROW, RHSIROW, 
     + RPCPROW, TRPCROW, SPCPROW, TSPCROW,
     + LFSDBROT,LFSFBROT,LFSSBROT,
C
C    following are CMIP6 CTEM related land cover output variables
C
     + BRFRROW, C3CRROW, C4CRROW, CRPFROW,
     + C3GRROW, C4GRROW, GRSFROW, BDTFROW, 
     + BETFROW, NDTFROW, NETFROW, TREEROW,
     + VEGFROW, C3PFROW, C4PFROW, 
C
C    more additional CTEM related CMIP6 output
C
     + CLNDROW,
C
     + ISLFD, ITC, ITG, ITCG, IZREF, IALS, ICTEMMOD, ISNOALB,
     + KSTART, KOUNT, GMT, DELT, IDAY, IL1, IL2, JLAT,
     + SAVEBEG,SAVERAD,SAVE3HR,
     + ASVDROT, ASIDROT, ZSNMIN, ZSNMAX1, ZSNMAX2, REFF0_LAND,
     + pregat ! used in lakes/oceans components ...
     + )

      ENDIF
C
C***********************************************************************
C     * END LAND COMPONENT.
C***********************************************************************
C
C***********************************************************************
C     * LAKES COMPONENT.
C***********************************************************************
C-----------------------------------------------------------------------
      IF(IULAK.GT.0)                                                THEN
        DO I=IL1,IL2
          IF(FLKUROW(I).EQ.0.)                               THEN                                                                                            
            FAREROT(I,IULAK)=0.
            GCROT  (I,IULAK)=-999.                                                                                                                             
            GTROT  (I,IULAK)=0.
            SNOROT (I,IULAK)=0.
            BCSNROT(I,IULAK)=0.
            ANROT  (I,IULAK)=0.
            TNROT  (I,IULAK)=0.
            RHONROT(I,IULAK)=0.
            REFROT (I,IULAK)=0.
C
            LUINROW(I)=0.
            LUIMROW(I)=0.
          ELSE
            FAREROT(I,IULAK)=FLKUROW(I)
          ENDIF
      ENDDO
C
C     * Calculate indices for unresolved lakes (one tile!) gather/scatter 
C     * in mosaic framework.
C
      NTSTART = NTLD+1
      NTEND   = NTLD+1
      CALL GATPREP (IKMOS,JKMOS,FAREROT,
     1              NMK,NTSTART,NTEND,IM,ILG,ILGM,IL1,IL2)
C
C-----------------------------------------------------------------------
C       * Initialize gathered work arrays for lakes, which
C       * are in common with both land and ocean.
C
        CDHGAT=0.  ; CDMGAT=0.  ; HFSGAT=0.  ; TFXGAT=0.  ; QFSGAT=0.
        QFXGAT=0.  ; HFLGAT=0.  ; EFGAT=0.   ; QGGAT=0.   ; ROFGAT=0.  
        SFCTGAT=0. ; SFCUGAT=0. ; SFCVGAT=0. ; SFCQGAT=0. ; SFCHGAT=0.
        SALBGAT=0. ; CSALGAT=0. ; EMISGAT=0.
        SMLTGAT=0. ; DRGAT=0.   ; ZNGAT=0.   ; DEPBGAT=0. ; FNGAT=0.
        RPREGAT=0. ; SPCPGAT=0. ; RHSIGAT=0. ; PETGAT=0.  
        CSZGAT=0.  ; ZRFMGAT=0. ; ZRFHGAT=0. ; ZDMGAT=0.  ; ZDHGAT=0.
        FSDBGAT=0. ; FSFBGAT=0. ; FSSBGAT=0. ; CSDBGAT=0. ; CSFBGAT=0.
        FSVGAT =0. ; FSIGAT =0. ; FDLGAT =0. ; FSGGAT=0.  ; FLGGAT=0.
        RADJGAT=0. ; ROFNGAT=0. ; REFGAT =0. ; BCSNGAT=0. ; TZSGAT=0.
        GTGAT=0.   ; SNOGAT=0.  ; RHONGAT=0. ; ANGAT=0.   ; TNGAT=0.
C
C       * Initialize lake-specific gathered work arrays.
C
        FLKUGAT=0. ; LUINGAT=0. ; LUIMGAT=0.  
        HLAKGAT=0. ; LLAKGAT=0. ; BLAKGAT=0.   
        LDMXGAT=0. ; LZICGAT=0.
C----------------------------------------------------------------------
      IF(NMK.GT.0)                                                  THEN
#if defined (cslm)
C
        DELUGAT=0. ; DTMPGAT=0. ; EXPWGAT=0. ; GREDGAT=0.
        RHOMGAT=0. ; T0LKGAT=0. ; TKELGAT=0. ; TLAKGAT=0.
        TCSNGAT=0. ; GSNOGAT=0. 
        QLWAVG=0.  ; ALSWGAT=0. ; ALLWGAT=0.
        FSGGGAT=0. ; FLGGGAT=0. ; HFSGGAT=0. ; HFLGGAT=0.
        HMFGGAT=0. ; HFCGGAT=0. ; FSGNGAT=0. ; FLGNGAT=0.
        HFSNGAT=0. ; HFLNGAT=0. ; HMFNGAT=0. ; HFCNGAT=0.
        PIGGAT=0.  ; PINGAT=0.  ; QFGGAT=0.  ; QFNGAT=0.
        g0slgat=0. ; sniceh=0.  ; roficeh=0. ; tsed=0. 
        RPCPGAT=0. ; TRPCGAT=0. ; TSPCGAT=0.
        ASVDGAT=0. ; ASIDGAT=0.
C
        NLKLGAT=0        
C
        CALL CSLMG (HLAKGAT,LLAKGAT,BLAKGAT,NLKLGAT,
     1              TLAKGAT,T0LKGAT,LZICGAT,LDMXGAT,
     2              EXPWGAT,DTMPGAT,TKELGAT,DELUGAT,GREDGAT,RHOMGAT,
     3              SNOGAT,RHONGAT,TNGAT,ANGAT,WSNOGAT,
     4              FSVGAT,FSIGAT,FDLGAT,FSGGAT,FLGGAT,CSZGAT,
     5              ULGAT,VLGAT,TAGAT,QAGAT,RHOAGAT,PADRGAT,PRESGAT,
     6              ZRFMGAT,ZRFHGAT,ZDMGAT,ZDHGAT,RPCPGAT,
     7              TRPCGAT,SPCPGAT,TSPCGAT,RHSIGAT,RADJGAT,
     8              ASVDGAT,ASIDGAT,FSDBGAT,FSFBGAT,FSSBGAT,
     9              REFGAT,BCSNGAT,DEPBGAT,
     A              IKMOS,JKMOS,NLKLM,NMK,ILG,IM,ILGM,NBS,
     B              HLAKROW,LLAKROW,BLAKROW,NLKLROW,
     C              TLAKROW,T0LKROW,LZICROW,LDMXROW,
     D              EXPWROW,DTMPROW,TKELROW,DELUROW,GREDROW,RHOMROW,
     E              SNOROT,RHONROT,TNROT,ANROT,WSNOROT,
     F              FSVROT,FSIROT,FDLROT,FSGROT,FLGROT,CSZROW,
     G              ULROW,VLROW,TAROW,QAROW,RHOAROW,PADRROW,PRESROW,
     H              ZRFMROW,ZRFHROW,ZDMROW,ZDHROW,RPCPROW,
     I              TRPCROW,SPCPROW,TSPCROW,RHSIROW,RADJ,
     J              ASVDROT,ASIDROT,LFSDBROT,LFSFBROT,LFSSBROT,
     K              REFROT,BCSNROT,DEPBROW  )
C
       CALL CLASSL(HLAKGAT, LLAKGAT, BLAKGAT, NLKLGAT, TLAKGAT,
     1             T0LKGAT, LDMXGAT, LZICGAT, sniceh,  roficeh, tsed,
     2             EXPWGAT, DTMPGAT, TKELGAT, DELUGAT, GREDGAT, RHOMGAT,
     3             SNOGAT,  RHONGAT, TNGAT,   ANGAT,   WSNOGAT,
     4             CDHGAT,  CDMGAT,  HFSGAT,  TFXGAT,
     5             HFLGAT,  QFSGAT,  QFXGAT,  PETGAT,
     6             EFGAT,   GTGAT,   QGGAT,   DRGAT,   TCSNGAT, GSNOGAT,
     7             SFCTGAT, SFCUGAT, SFCVGAT, SFCQGAT, SFCHGAT,
     8             QLWAVG,  ALSWGAT, ALLWGAT,
     9             FSGGGAT, FLGGGAT, HFSGGAT, HFLGGAT, HMFGGAT, HFCGGAT,
     A             FSGNGAT, FLGNGAT, HFSNGAT, HFLNGAT, HMFNGAT, HFCNGAT,
     B             PIGGAT,  PINGAT,  QFGGAT,  QFNGAT,
     C             ROFNGAT, LUINGAT, FNGAT,   g0slgat,
     D             FSVGAT,  FSIGAT,  FDLGAT,  ULGAT,   VLGAT,   TAGAT,
     E             QAGAT,   RHOAGAT, PADRGAT, PRESGAT, CSZGAT,
     F             ZRFMGAT, ZRFHGAT, ZDMGAT,  ZDHGAT,  RPCPGAT,
     G             TRPCGAT, SPCPGAT, TSPCGAT, RHSIGAT, RADJGAT,
     H             ASVDGAT, ASIDGAT, FSDBGAT, FSFBGAT, FSSBGAT,
     I             REFGAT,  BCSNGAT,
     J             ILGM, 1, NMK, JLAT, NLKLM, ISLFD, IZREF, ITG,
     K             IALS, NBS, ISNOALB, IGL, KOUNT               )
C
C       * CALCULATION OF OTHER FIELDS ABOUT TO BE SCATTERED BACK.
C
        DO K=1,NMK
          LUIMGAT(K)  =LZICGAT(K)*DENI
        ENDDO
C
        CALL CSLMS(TLAKROW,T0LKROW,LZICROW,LDMXROW,EXPWROW,
     1             DTMPROW,TKELROW,DELUROW,GREDROW,RHOMROW,
     2             LUINROW,LUIMROW,WSNOROT,
     3             IKMOS,JKMOS,NLKLM,NMK,ILG,IM,ILGM,
     4             TLAKGAT,T0LKGAT,LZICGAT,LDMXGAT,EXPWGAT,
     5             DTMPGAT,TKELGAT,DELUGAT,GREDGAT,RHOMGAT,
     6             LUINGAT,LUIMGAT,WSNOGAT,NLKLGAT)
C
C       * CALCULATE SNOWMELT, SNOWFALL, RUNOFF, EMISSIVITY AND ALBEDOES.
C       * NOTE! MUST DO SOMETHING ABOUT "PROPER" ROFGAT OVER ICE
C       *       PORTION!
C
        DO K=1,NMK
          EMISGAT(K)  =EMSW*(1.-LUINGAT(K)) + 1.*LUINGAT(K)
          PCSNGAT (K) =SPCPGAT(K)*RHSIGAT(K)
          SMLTGAT(K)  =(MAX(HMFNGAT(K),0.))/CLHMLT
C
          SALBGAT(K,1)=ALSWGAT(K)
          SALBGAT(K,2)=ALLWGAT(K)
          SALBGAT(K,3)=ALLWGAT(K)
          SALBGAT(K,4)=ALLWGAT(K)
          CSALGAT(K,1)=ALSWGAT(K)
          CSALGAT(K,2)=ALLWGAT(K)
          CSALGAT(K,3)=ALLWGAT(K)
          CSALGAT(K,4)=ALLWGAT(K)
C
          ROFGAT(K)   = PREGAT(K)-QFSGAT(K)
        ENDDO
C
        GCGAT(1:NMK)=-1.
C
        WHERE (SNOGAT(1:NMK).GT.0.)
          ZNGAT (1:NMK)=SNOGAT(1:NMK)/RHONGAT(1:NMK)
        ELSEWHERE
          ZNGAT (1:NMK)=0.
        END WHERE
        WHERE (ZNGAT(1:NMK).GT.ZSNMIN)
          TZSGAT(1:NMK)=ABS(-1./TCSNGAT(1:NMK)*GSNOGAT(1:NMK))
        ELSEWHERE
          TZSGAT(1:NMK)=0.
        END WHERE

        GCMIN=-1.5
        GCMAX=-0.5

        REFF0 = REFF0_LAND
        CALL RDSDRY(SNOGAT,TNGAT,ZNGAT,TZSGAT,RHONGAT,REFGAT,
     1              GCGAT,REFF0,DELT,ILGM,1,NMK,GCMIN,GCMAX)
        CALL RDSWET(SNOGAT,WSNOGAT,REFGAT,GCGAT,REFF0,DELT,ILGM,1,NMK)
        CALL RDSDPS(SNOGAT,ZNGAT,PCSNGAT,RHONGAT,REFGAT,GCGAT,
     1              REFF0,DELT,ZSNMIN,ZSNMAX2,ILGM,1,NMK,GCMIN,GCMAX)
        CALL BCCONC(ZNGAT,GCGAT,BCSNGAT,DEPBGAT,PCSNGAT,ROFNGAT,
     1              RHONGAT,DELT,ZSNMIN,ZSNMAX1,ILGM,1,NMK,GCMIN,GCMAX)
C
C       * LAKE DIAGNOSTIC VARIABLES FOR CSLM NOT IN COMMON WITH FLAKE. 
C       * THESE ARE THE TILE AVERAGE, SO FAREA=1.
C
        DO K=1,NMK                                    
           FAREA=1.
           FNLROW (IKMOS(K))=FNLROW (IKMOS(K)) + FNGAT(K)*FAREA*SAVERAD
           FSGLROW(IKMOS(K))=FSGLROW(IKMOS(K)) +
     1                       (FSGNGAT(K)+FSGGGAT(K))     *FAREA*SAVERAD
           FLGLROW(IKMOS(K))=FLGLROW(IKMOS(K)) +
     1                       (FLGNGAT(K)+FLGGGAT(K))     *FAREA*SAVERAD
           HFSLROW(IKMOS(K))=HFSLROW(IKMOS(K)) +
     1                       (HFSNGAT(K)+HFSGGAT(K))     *FAREA*SAVERAD
           HFLLROW(IKMOS(K))=HFLLROW(IKMOS(K)) +
     1                       (HFLNGAT(K)+HFLGGAT(K))     *FAREA*SAVERAD
           HFCLROW(IKMOS(K))=HFCLROW(IKMOS(K)) +
     1                       (HFCGGAT(K,1)+HFCNGAT(K))   *FAREA*SAVERAD
           HMFLROW(IKMOS(K))=HMFLROW(IKMOS(K)) +
     1                       (HMFNGAT(K)+HMFGGAT(K,1))   *FAREA*SAVERAD
           PILROW (IKMOS(K))=PILROW (IKMOS(K)) +
     1                       (PINGAT (K)+PIGGAT (K))     *FAREA*SAVERAD
           QFLROW (IKMOS(K))=QFLROW (IKMOS(K)) +
     1                       (QFNGAT (K)+QFGGAT (K))     *FAREA*SAVERAD
        ENDDO
C
C       * LAKE DIAGNOSTIC VARIABLES FOR CSLM NOT IN COMMON WITH
C       * THESE ARE IN COMMON WITH "LAND" SO AGGREGATED AVERAGE
C       * OVER LAND+LAKE, SO NORMALIZED ACCORDINGLY.
C
        DO K=1,NMK
          FAREADEN=FLNDROW(IKMOS(K))+FLKUROW(IKMOS(K))
          IF(FLKUROW(IKMOS(K)).GT.0. .AND. FAREADEN.GT.0.) THEN
             FAREA=FAREROT(IKMOS(K),JKMOS(K))/FAREADEN                                                                                                            
           ELSE
             FAREA=0.
           ENDIF 
C
           PETROW (IKMOS(K))=PETROW (IKMOS(K)) +PETGAT (K)*FAREA*SAVERAD
        ENDDO
#endif
#if defined (flake)
        DO I=IL1,IL2
         IF(LZICROW(I).GT.1.0E-9) THEN
            LUINROW(I)=1.
          ELSE
            LUINROW(I)=0.
          ENDIF
C
          IF(LUINROW(I).EQ.1.) THEN
            GCROT(I,IULAK)=1.
          ELSE
            GCROT(I,IULAK)=0.
          ENDIF
        ENDDO
C-----------------------------------------------------------------------
C       * Initialize lake-specific gathered work arrays.
C
        LSHPGAT=0.   ; LTMXGAT=0.   ; LTWBGAT=0.   ; LTAVGAT=0.
        LTICGAT=0.   ; LTSNGAT=0.   ; LZSNGAT=0. 
C
        TISLGAT=0.
C-----------------------------------------------------------------------
C       * OBTAIN GATHERED FIELDS.
C
        CALL FLAKEG (SNOGAT,  GTGAT,   ANGAT,   RHONGAT, TNGAT, 
     1               REFGAT,  BCSNGAT, GCGAT,
     2               FSVGAT,  FSIGAT,  FDLGAT,  FSGGAT,  FLGGAT,
     3               HLAKGAT, LLAKGAT, BLAKGAT, 
     4               RADJGAT, LTICGAT, LTSNGAT, LDMXGAT, LTAVGAT,
     5               LTMXGAT, LTWBGAT, LSHPGAT, LZICGAT, LZSNGAT,
     6               SNOWGAT, TAGAT,   ULGAT,   VLGAT,   PRESGAT,
     7               QAGAT,   THLGAT,
     8               VMODGAT, GUSTGAT, RHOAGAT, GTAGAT,  CSZGAT,
     9               ZRFMGAT, ZRFHGAT, ZDMGAT,  ZDHGAT,
     A               DEPBGAT, RPREGAT, SPCPGAT, RHSIGAT, PREGAT,
     B               FSDBGAT, FSFBGAT, CSDBGAT, CSFBGAT,
     C               IKMOS,   JKMOS,
     D               NMK,ILG,IM,ILGM,NBS,
     E               SNOROT,  GTROT,   ANROT,   RHONROT, TNROT,  
     F               REFROT,  BCSNROT, GCROT,
     G               FSVROT,  FSIROT,  FDLROT,  FSGROT,  FLGROT,
     H               HLAKROW, LLAKROW, BLAKROW, 
     I               RADJ,    LTICROW, LTSNROW, LDMXROW, LTAVROW,
     J               LTMXROW, LTWBROW, LSHPROW, LZICROW, LZSNROW,
     K               SPREROW, TAROW,   ULROW,   VLROW,   PRESROW,
     L               QAROW,   THLROW,
     M               VMODL,   GUSTROL, RHOAROW, GTAROW,  CSZROW,
     N               ZRFMROW, ZRFHROW, ZDMROW,  ZDHROW,
     O               DEPBROW, RPREROW, SPCPROW, RHSIROW, PREROW,
     P               LFSDBROT,LFSFBROT,LCSDBROT,LCSFBROT        )
C
C       * SET SNOW-RELATED "GAT" FIELDS TO ZERO OVER WATER.
C
        DO K=1,NMK
          IF(GCGAT(K).EQ.0.) THEN
            SNOGAT (K)=0.
            BCSNGAT(K)=0.
            ANGAT  (K)=0.
            TNGAT  (K)=0.
            RHONGAT(K)=0.
            REFGAT (K)=0.
          ENDIF
        ENDDO
C-----------------------------------------------------------------------
C       * DEFINE LAKE/ICE SPECIFIC "GAT" FIELDS.
C
        DO K=1,NMK
          IF(GCGAT(K).EQ.1.) THEN
            LUIMGAT(K)=LUIMROW(IKMOS(K))/LUINROW(IKMOS(K)) ! value over ice-covered portion
          ENDIF
        ENDDO
C----------------------------------------------------------------
C       * CALCULATE GROUND SPECIFIC HUMIDITY OVER WATER/ICE
C       * FOR USE IN OIFLUX11.
C
        CALL QGLAKE(QGGAT,
     1              GTGAT, PRESGAT,
     2              DELT,ILGM,1,NMK )
C----------------------------------------------------------------
C       * LATENT AND SENSIBLE FLUXES OVER LAKE WATER/ICE.
C
        CALL OIFLUX11(HFSGAT,  TFXGAT,   HFLGAT,   QFSGAT,
     1                QFXGAT,  CDHGAT,   CDMGAT,   SLIMGAT,
     2                SFCTGAT, SFCUGAT,  SFCVGAT,  SFCQGAT,
     3                SFCHGAT, DRGAT,    GCGAT,    ULGAT,
     4                VLGAT,   VMODGAT,  THLGAT,  
     5                TAGAT,   QAGAT,    PRESGAT,
     6                GTGAT,   QGGAT,
     7                ZDMGAT,  ZDHGAT,   ZRFMGAT,
     8                ILGM,1,NMK,JLAT,ISLFD                  )
C----------------------------------------------------------------
        NICE=0
        DO K=1,NMK
          IF(GCGAT(K).EQ.1.) THEN
            NICE=NICE+1
          ENDIF
        ENDDO
C-------------------------------------------------------------
C       * DEFINE SURFACE EMISSIVITY.
C       * FOR LAKE ICE, IT IS 0.99.
C       * ALSO DEFINE EVAPORATION EFFICIENCY AND SNOW FRACTION
C       * CONSISTENT WITH FLAKE.
C
        DO K=1,NMK
          EMISGAT(K) = 0.99
          EFGAT  (K) = 1.
          IF(LZSNGAT(K).GE.1.E-5) THEN 
            FNGAT(K) = 1.
          ELSE
            FNGAT(K) = 0.
          ENDIF
        ENDDO
C--------------------------------------------------------------
C       * SUBLIMATION/DEPOSITION AND SNOWFALL CHANGE TO SIC AND SNO.
C       * ALSO OBTAIN INITIAL "REF" AND "BCSN" AS USUAL. NOTE
C       * THAT ALBEDOES WILL BE OVERWRITTEN LATER ON!
C
        IF(NICE.GT.0)                                      THEN

          CALL SNOSICA(SALBGAT, CSALGAT,
     1                 FSDBGAT, FSFBGAT, CSDBGAT, CSFBGAT,
     2                 SNOGAT,  TAGAT,   ANGAT,   GCGAT,
     3                 GTAGAT,  LUIMGAT, CSZGAT,
     4                 RHONGAT, GTGAT,   REFGAT,  BCSNGAT,
     5                 ILGM,1,NMK,NBS,ISNOALB)
C
C         * NEED TO ADD CODE HERE TO CALCULATE "FLING" THIS AMOUNT.
C
          CALL LAKEPRP (SNOGAT,LUIMGAT,RHONGAT,
     1                  GCGAT,SNOWGAT,HFLGAT,
     2                  DELT,ILGM,1,NMK                   )
        ENDIF
C
C       * ENSURE CONSISTENCY BETWEEN SNO AND {AN,RHON}.
C
        DO K=1,NMK
          IF(SNOGAT(K).LE.0.)    THEN
            ANGAT  (K)=0.
            RHONGAT(K)=0.
            TNGAT  (K)=0.
            ZNGAT  (K)=0.
            BCSNGAT(K)=0.
            REFGAT (K)=0.
          ENDIF
        ENDDO
C
C       * MAIN FLAKE CALCULATIONS.
C
        CALL FLAKE (LTSNGAT, LTICGAT, LTAVGAT, LTMXGAT, LTWBGAT,
     1              LSHPGAT, LZSNGAT, LZICGAT, LDMXGAT, GTGAT,
     2              SNOGAT,  ANGAT,   SALBGAT, CSALGAT, ZNGAT,
     3              TISLGAT, SMLTGAT, ROFNGAT, ROFGAT,  LUIMGAT,
     4              PCSNGAT,
     5              HLAKGAT, PREGAT,  QFSGAT,  GCGAT,   RHSIGAT,
     6              SNOWGAT, FSVGAT,  FSIGAT,  FDLGAT,  RADJGAT,
     7              HFSGAT,  HFLGAT,  VMODGAT, CDMGAT,  RHOAGAT,
     8              RHONGAT, RPREGAT, SPCPGAT,
     9              DELT, RHOW, TW, DENI, NBS, ILGM, NMK       )
C
C       * SCATTER BACK NEW FIELDS FROM FLAKE NOT DONE IN "OCEANS".
C
        CALL FLAKES(LTICROW,LTSNROW,LDMXROW,LTAVROW,LTMXROW,
     1              LTWBROW,LSHPROW,LZICROW,LZSNROW,
     2              IKMOS,JKMOS,NMK,ILG,ILGM,
     3              LTICGAT,LTSNGAT,LDMXGAT,LTAVGAT,LTMXGAT,
     4              LTWBGAT,LSHPGAT,LZICGAT,LZSNGAT        )
C
C       * DEFINE ICE FIELDS BASED ON VALUE OF ICE THICKNESS COMPARED
C       * TO FLAKE THRESHOLD:
C       * h_Ice_min_flk  = 1.0E-9_ireals         , & ! Minimum ice thickness [m]
C       
        DO K=1,NMK
          IF(LZICGAT(K).GT.1.0E-9)                               THEN
            LUINROW(IKMOS(K))=1.
            LUIMROW(IKMOS(K))=LUIMGAT(K)*LUINROW(IKMOS(K))
          ELSE
            LUINROW(IKMOS(K))=0.
            LUIMROW(IKMOS(K))=0.
          ENDIF
        ENDDO
C  
C       * CALCULATE TN AND TZS.
C
        DO K=1,NMK
C
          IF(SNOGAT(K).LE.0.)    THEN
            ANGAT  (K)=0.
            RHONGAT(K)=0.
            TNGAT  (K)=0.
            ZNGAT  (K)=0.
            BCSNGAT(K)=0.
            REFGAT (K)=0.
          ENDIF
C
          IF(GCGAT(K).EQ.1. .AND. ZNGAT(K).GT.ZSNMIN)         THEN
            TNGAT(K) = LTSNGAT(K)
            TZSGAT(K) = ABS( (TISLGAT(K)-GTGAT(K))/
     1                        MIN(2.E-1,ZNGAT(K)))
          ELSE
            TZSGAT(K) = 0.
          ENDIF
        ENDDO

        GCMIN=0.5
        GCMAX=1.5                           

        REFF0 = REFF0_LAND
        CALL RDSDRY(SNOGAT,TNGAT,ZNGAT,TZSGAT,RHONGAT,REFGAT,
     1              GCGAT,REFF0,DELT,ILGM,1,NMK,GCMIN,GCMAX)  
        CALL RDSDPS(SNOGAT,ZNGAT,PCSNGAT,RHONGAT,REFGAT,GCGAT,
     1              REFF0,DELT,ZSNMIN,ZSNMAX2,ILGM,1,NMK,GCMIN,GCMAX)  
        CALL BCCONC(ZNGAT,GCGAT,BCSNGAT,DEPBGAT,PCSNGAT,ROFNGAT,
     1              RHONGAT,DELT,ZSNMIN,ZSNMAX1,ILGM,1,NMK,GCMIN,GCMAX)
#endif
C
C       * THE FOLLOWING LOOPS ARE SCATTERED IN "GAT" SPACE BECAUSE
C       * THEY ARE OUTPUT DIAGNOSTIC FIELDS AND NEED NO
C       * ASSOCIATED ROT ARRAYS.
C
        DO K=1,NMK
          FAREA=FAREROT(IKMOS(K),JKMOS(K))
          CDHROW (IKMOS(K))=CDHROW (IKMOS(K))+CDHGAT (K)*FAREA
          CDMROW (IKMOS(K))=CDMROW (IKMOS(K))+CDMGAT (K)*FAREA
          HFSROL (IKMOS(K))=HFSROL (IKMOS(K))+HFSGAT (K)*FAREA
          TFXROW (IKMOS(K))=TFXROW (IKMOS(K))+TFXGAT (K)*FAREA
          HFLROL (IKMOS(K))=HFLROL (IKMOS(K))+HFLGAT (K)*FAREA
          QFSROL (IKMOS(K))=QFSROL (IKMOS(K))+QFSGAT (K)*FAREA
          QFXROW (IKMOS(K))=QFXROW (IKMOS(K))+QFXGAT (K)*FAREA
          EFROW  (IKMOS(K))=EFROW  (IKMOS(K))+EFGAT  (K)*FAREA
          QGROW  (IKMOS(K))=QGROW  (IKMOS(K))+QGGAT  (K)*FAREA
          SFCTROW(IKMOS(K))=SFCTROW(IKMOS(K))+SFCTGAT(K)*FAREA
          SFCUROW(IKMOS(K))=SFCUROW(IKMOS(K))+SFCUGAT(K)*FAREA
          SFCVROW(IKMOS(K))=SFCVROW(IKMOS(K))+SFCVGAT(K)*FAREA
          SFCQROW(IKMOS(K))=SFCQROW(IKMOS(K))+SFCQGAT(K)*FAREA
          SFCHROW(IKMOS(K))=SFCHROW(IKMOS(K))+SFCHGAT(K)*FAREA
          DRROW  (IKMOS(K))=DRROW  (IKMOS(K))+DRGAT  (K)*FAREA*SAVERAD
          FNROW  (IKMOS(K))=FNROW  (IKMOS(K))+FNGAT  (K)*FAREA*SAVERAD
          ZNROL  (IKMOS(K))=ZNROL  (IKMOS(K))+ZNGAT  (K)*FAREA
c         ROFROL (IKMOS(K))=ROFROL (IKMOS(K))+ROFGAT (K)*FAREA
          SMLTROL(IKMOS(K))=SMLTROL(IKMOS(K))+SMLTGAT(K)*FAREA
C
C         * Energy and water balances.
C
          FACTADD  = FSGGAT(K) + FLGGAT(K) - HFSGAT(K) - HFLGAT(K)
          BEGROL (IKMOS(K))=BEGROL (IKMOS(K))+FACTADD  *FAREA*SAVERAD
C         BWGROL (IKMOS(K))=BWGROL (IKMOS(K))+ROFGAT(K)*FAREA*SAVERAD
          BEGKROL(IKMOS(K))=BEGKROL(IKMOS(K))+FACTADD        *SAVEBEG
          BWGKROL(IKMOS(K))=BWGKROL(IKMOS(K))+ROFGAT(K)      *SAVEBEG
        ENDDO
C
        CALL OCEANS (SNOROT,  GTROT,   ANROT,  TNROT,
     1               RHONROT, BCSNROT, REFROT, EMISROT,
     2               CDMROT,  QGROT,   HFSROT, QFSROT, FNROT,
     3               SALBROT, CSALROT,
     4               IKMOS,   JKMOS,
     5               NMK,ILG,IM,ILGM,NBS,
     6               SNOGAT,  GTGAT,   ANGAT,  TNGAT, 
     7               RHONGAT, BCSNGAT, REFGAT, EMISGAT,
     8               CDMGAT,  QGGAT,   HFSGAT, QFSGAT, FNGAT,
     9               SALBGAT, CSALGAT)
C--------------------------------------------------------------
C       * Accumulate the remaining fields over mosaic tiles.
C
C       * The first two loops are done in "ROT" space because
C       * the actual ROT values are saved to the restart.
C
        DO IB=1,NBS
        DO M=NTLD+1,NTLD+1
        DO I=IL1,IL2
          SALBROL(I,IB) = SALBROL(I,IB) + SALBROT(I,M,IB)*FAREROT(I,M)
          CSALROL(I,IB) = CSALROL(I,IB) + CSALROT(I,M,IB)*FAREROT(I,M)
        ENDDO
        ENDDO
        ENDDO
C
        DO M=NTLD+1,NTLD+1
        DO I=IL1,IL2
          SNOROW (I) = SNOROW (I) + SNOROT (I,M)*FAREROT(I,M)
          GTROW  (I) = GTROW  (I) + GTROT  (I,M)*FAREROT(I,M)
          ANROW  (I) = ANROW  (I) + ANROT  (I,M)*FAREROT(I,M)
          TNROW  (I) = TNROW  (I) + TNROT  (I,M)*FAREROT(I,M)
          RHONROW(I) = RHONROW(I) + RHONROT(I,M)*FAREROT(I,M)
          REFROW (I) = REFROW (I) + REFROT (I,M)*FAREROT(I,M)
          BCSNROW(I) = BCSNROW(I) + BCSNROT(I,M)*FAREROT(I,M)
          EMISROW(I) = EMISROW(I) + EMISROT(I,M)*FAREROT(I,M)
        ENDDO
        ENDDO
C----------------------------------------------------------
      ENDIF ! nmk.gt.0
      ENDIF ! iulak.gt.0
C==============================================================
      IF(IRLWT.GT.0 .AND. IRLIC.GT.0)                      THEN
      DO I=IL1,IL2
        IF(FLKRROW(I).EQ.0.)                               THEN                                                                                            
          FAREROT(I,IRLWT)=0.
          FAREROT(I,IRLIC)=0.
          GCROT  (I,IRLWT)=-999.                                                                                                                             
          GCROT  (I,IRLIC)=-999.   
          GTROT  (I,IRLWT)=0.
          GTROT  (I,IRLIC)=0.                            
          SNOROT (I,IRLWT)=0.
          SNOROT (I,IRLIC)=0.
          BCSNROT(I,IRLWT)=0.
          BCSNROT(I,IRLIC)=0.
          ANROT  (I,IRLWT)=0.
          ANROT  (I,IRLIC)=0.
          TNROT  (I,IRLWT)=0.
          TNROT  (I,IRLIC)=0.
          RHONROT(I,IRLWT)=0.
          RHONROT(I,IRLIC)=0.
          REFROT (I,IRLWT)=0.
          REFROT (I,IRLIC)=0.
        ELSE
          IF(LRINROW(I).EQ.1.) THEN
            FAREROT(I,IRLWT)=0.
            FAREROT(I,IRLIC)=FLKRROW(I)       
            GCROT(I,IRLWT)=-999.
            GCROT(I,IRLIC)=1.
            GTROT(I,IRLWT)=GTFSW
          ELSE IF(LRINROW(I).LT.1. .AND. LRINROW(I).GT.0.)THEN
            FAREROT(I,IRLWT)=(1.-LRINROW(I))*FLKRROW(I)
            FAREROT(I,IRLIC)=LRINROW(I)*FLKRROW(I)
            GCROT(I,IRLWT)=0.
            GCROT(I,IRLIC)=1.
          ELSE
            FAREROT(I,IRLWT)=FLKRROW(I)
            FAREROT(I,IRLIC)=0.
            GCROT(I,IRLWT)=0.
            GCROT(I,IRLIC)=-999.
            GTROT(I,IRLIC)=GTFSW
          ENDIF
C
          IF(FAREROT(I,IRLWT).LT.0. .OR. FAREROT(I,IRLWT).GT.1.) THEN
            PRINT *, '0N,I,FLKR,LRIN,FARE = ',N,I,FLKRROW(I),
     1                 LRINROW(I),FAREROT(I,IRLWT)
            CALL XIT('SFCPROC2',-7)
          ENDIF
C
          IF(FAREROT(I,IRLIC).LT.0. .OR. FAREROT(I,IRLIC).GT.1.) THEN
            PRINT *, '0N,I,FLKR,LRIN,FARE = ',N,I,FLKRROW(I),
     1                 LRINROW(I),FAREROT(I,IRLIC)
            CALL XIT('SFCPROC2',-8)
          ENDIF
        ENDIF
      ENDDO
C
C     * Calculate indices for resolved lakes gather/scatter 
C     * in mosaic framework.
C
      NTSTART = NTLD+2
      NTEND   = NTLD+NTLK
      CALL GATPREP (IKMOS,JKMOS,FAREROT,
     1              NMK,NTSTART,NTEND,IM,ILG,ILGM,IL1,IL2)
C
      IF(NMK.GT.0)                                                  THEN
C *** Add relevent code here.
      ENDIF ! nmk.gt.0
      ENDIF ! irlwt,irlic.gt.0
C=======================================================================
C***********************************************************************
C     * END LAKES COMPONENT.
C***********************************************************************
C
C***********************************************************************
C     * WATER/ICE COMPONENT.
C***********************************************************************
C-----------------------------------------------------------------------
C     * Calculate indices for water gather/scatter in mosaic framework.
C
      NTSTART = NTLD+NTLK+1
      NTEND   = IM
      CALL GATPREP (IWMOS,JWMOS,FAREROT,
     1              NMW,NTSTART,NTEND,IM,ILG,ILGM,IL1,IL2)
C
      IF(NMW.GT.0)                                                  THEN
C-----------------------------------------------------------------------
C       * Initialize gathered work arrays for this routine, which
C       * are in common with land.
C
        CDHGAT=0.  ; CDMGAT=0.  ; HFSGAT=0.  ; TFXGAT=0.  ; QFSGAT=0.
        QFXGAT=0.  ; HFLGAT=0.  ; EFGAT=0.   ; QGGAT=0.   ; ROFGAT=0.  
        SFCTGAT=0. ; SFCUGAT=0. ; SFCVGAT=0. ; SFCQGAT=0. ; SFCHGAT=0.
        SALBGAT=0. ; CSALGAT=0. ; EMISGAT=0.
        ZNGAT=0.   ; SMLTGAT=0. ; FNGAT=0.   ; DRGAT=0.  ; DEPBGAT=0.
        SPCPGAT=0. ; RHSIGAT=0. ; TZSGAT=0.  ; WTRNGAT=0.; WTRGGAT=0.
        ROFNGAT=0.
        ZRFMGAT=0. ; ZRFHGAT=0. ; ZDMGAT=0.  ; ZDHGAT=0.
        FSDBGAT=0. ; FSFBGAT=0. ; CSDBGAT=0. ; CSFBGAT=0.
C
C       * Initialize output-only arrays
C
        VMODSO=0.
C
C       * Initialize ocean-specific gathered work arrays.
C
        VMODSOGAT=0.; TISLGAT=0.; HSEAGAT=0. ; SLIMGAT=0.
C-----------------------------------------------------------------------
C       * OBTAIN GATHERED FIELDS.
C
        CALL OCEANG (SNOGAT,  GTGAT,   ANGAT,   RHONGAT, TNGAT, 
     1               REFGAT,  BCSNGAT, GCGAT,
     2               SNOWGAT, TAGAT,   
     3               ULGAT,   VLGAT,   CSZGAT,  PRESGAT,
     4               FSGGAT,  FLGGAT,  QAGAT,   THLGAT,
     5               VMODGAT, GUSTGAT,
     6               ZRFMGAT, ZRFHGAT, ZDMGAT,  ZDHGAT,
     +               DEPBGAT,  SPCPGAT,  RHSIGAT,  PREGAT,
     7               FSDBGAT, FSFBGAT, CSDBGAT, CSFBGAT,
     8               WRKAGAT, WRKBGAT, CLDTGAT,
     9               IWMOS,   JWMOS,
     A               NMW,ILG,IM,ILGM,NBS,
     B               SNOROT,  GTROT,   ANROT,   RHONROT, TNROT,  
     C               REFROT,  BCSNROT, GCROT,
     D               SPREROW, TAROW,
     E               ULROW,   VLROW,   CSZROW,  PRESROW,
     F               FSGROT,  FLGROT,  QAROW,   THLROW,
     G               VMODL,   GUSTROL,
     H               ZRFMROW, ZRFHROW, ZDMROW,  ZDHROW,
     +               DEPBROW,  SPCPROW,  RHSIROW,  PREROW,
     I              LFSDBROT,LFSFBROT,LCSDBROT,LCSFBROT,
     J               WRKAROL, WRKBROL, CLDTROL)
C-----------------------------------------------------------------------
C       * SET SNOW-RELATED "GAT" FIELDS TO ZERO OVER WATER.
C
        DO K=1,NMW
          IF(GCGAT(K).EQ.0. .OR. GCGAT(K).EQ.-999.) THEN
            SNOGAT (K)=0.
            BCSNGAT(K)=0.
            ANGAT  (K)=0.
            TNGAT  (K)=0.
            RHONGAT(K)=0.
            REFGAT (K)=0.
          ENDIF
        ENDDO
C
C       * DEFINE OCEAN/ICE SPECIFIC "GAT" FIELDS.
C       * "WCAPGAT" ={0.,1.} CONTROLS WHETHER SUFFICIENT
C       * FETCH EXISTS FOR WHITECAPS TO CONTRIBUTE TO
C       * OCEAN ALBEDOES. THIS IS USED ONLY IN "OCNALB".
C
        DO K=1,NMW
          IF(GCGAT(K).EQ.1.) THEN
            SICGAT   (K)=SICROW (IWMOS(K))/SICNROW(IWMOS(K)) ! value over ice-covered portion
            GTAGAT   (K)=GTAROW(IWMOS(K))
            WCAPGAT  (K)=0.
          ELSE IF(GCGAT(K).EQ.0.) THEN
            SICGAT   (K)=0.
            GTAGAT   (K)=GTGAT(K)
            IF(SICNROW(IWMOS(K)).GT.SICN_CRT) THEN
              WCAPGAT(K)=0.
            ELSE
              WCAPGAT(K)=1.
            ENDIF
          ELSE
            FARE=FAREROT(IWMOS(K),JWMOS(K))
            IF(FARE.NE.0.)                                      THEN
C
C             * SOMETHING IS WRONG IN CONSISTENCY BETWEEN GCGAT AND FARE.
C
              PRINT *, '0NMW,K,IWMOS,JWMOS,GC,FARE,SICN =',NMW,K,
     1                   IWMOS(K),JWMOS(K),GCGAT(K),FARE,
     2                   SICNROW(IWMOS(K))
              CALL XIT('SFCPROC2',-9)
            ENDIF
          ENDIF
        ENDDO
C----------------------------------------------------------------
C       * HYDROLOGY PREPARATION OVER WATER/ICE.
C
        CALL OIFPRP10(SNOGAT,  EFGAT,   QGGAT,  ANGAT,
     1                SNOWGAT, GTGAT,   GCGAT,  PRESGAT,
     2                DELT,ILGM,1,NMW )
C----------------------------------------------------------------
C       * LATENT AND SENSIBLE FLUXES OVER WATER/SEA-ICE.
C
        CALL OIFLUX11(HFSGAT,  TFXGAT,   HFLGAT,   QFSGAT,
     1                QFXGAT,  CDHGAT,   CDMGAT,   SLIMGAT,
     2                SFCTGAT, SFCUGAT,  SFCVGAT,  SFCQGAT,
     3                SFCHGAT, DRGAT,    GCGAT,    ULGAT,
     4                VLGAT,   VMODGAT,  THLGAT,  
     5                TAGAT,   QAGAT,    PRESGAT,
     6                GTGAT,   QGGAT,
     7                ZDMGAT,  ZDHGAT,   ZRFMGAT,
     8                ILGM,1,NMW,JLAT,ISLFD                  )
C----------------------------------------------------------------
C        * LIM2 SENSITIVITY FIELDS.
C
        NICE=0
        DO K=1,NMW
          IF(GCGAT(K).EQ.1.) THEN
            NICE=NICE+1
          ENDIF
        ENDDO
C
C       * ALBEDOES OVER ICE.
C
        IF(NICE.GT.0) THEN
          CALL SNOSICA(SALBGAT, CSALGAT,
     1                 FSDBGAT, FSFBGAT, CSDBGAT, CSFBGAT,
     2                 SNOGAT,  TAGAT,   ANGAT,   GCGAT,
     3                 GTAGAT,  SICGAT,  CSZGAT,  
     4                 RHONGAT, GTGAT,   REFGAT,  BCSNGAT,
     5                 ILGM,1,NMW,NBS,ISNOALB)
        ENDIF
C
C       * OBTAIN SOME WATER-SPECIFIC FIELDS.
C
        NWAT=0
        DO K=1,NMW
          IF(GCGAT(K).EQ.0.) THEN
            NWAT=NWAT+1
            VMODSOGAT(K)=SQRT( SFCUGAT(K)**2 + SFCVGAT(K)**2 + 
     1                         GUSTGAT(K)**2 )
C
          ENDIF
          VMODSOGAT(K)=MAX(VMODSOGAT(K),0.1)
        ENDDO
C
C       * ALBEDOES OVER WATER.
C
        IF(NWAT.GT.0) THEN
          CALL OCNALB(SALBGAT,   CSALGAT,                          
     1                WRKAGAT,   WRKBGAT,
     2                VMODSOGAT, CLDTGAT, CSZGAT,
     3                GCGAT,     WCAPGAT, GTGAT, 
     4                FSDBGAT,   FSFBGAT, CSDBGAT, CSFBGAT,               
     5                ILGM,1,NMW,NBS,ISNOALB,KSALB)           
        ENDIF
C-------------------------------------------------------------
C       * DEFINE SURFACE EMISSIVITY.
C       * SURFACE EMISSIVITY IS BASED ON SURFACE WIND OVER OPEN OCEAN.
C       * FOR SEAICE, IT IS 0.97 FOLLOWING CESM1.
C
        DO K=1,NMW
          IF (GCGAT(K) .EQ. 0.)                               THEN
            X          =  1.0 / (1.0 + VMODSOGAT(K))
            EMISGAT(K) = MAX (MIN (1.008 - 0.029 * X +
     1                   0.015 * X * X - 0.04196 *
     2                   (1.017 - 0.008 * VMODSOGAT(K)), 1.0), 0.95)
          ELSE
            EMISGAT(K) = 0.97
          ENDIF
        ENDDO
C-------------------------------------------------------------------------
C       * SEA-ICE THERMODYNAMICS.
C       * GROUND ENERGY BALANCE, GROUND TEMPERATURE UPDATE AND
C       * THERMODYNAMIC SEA-ICE MODEL OVER SEA-ICE.
C
        IF(NICE.GT.0)                                      THEN
          CALL OIFPST10(GTGAT,   SNOGAT,  SICGAT,
     1                  ZNGAT,   ANGAT,   GCGAT,
     2                  GTAGAT,  HSEAGAT,
     3                  HFSGAT,  HFLGAT,  FSGGAT,  FLGGAT,
     4                  SMLTGAT,
     5                  WTRGGAT, WTRNGAT, TISLGAT, RHONGAT,
     6                  ROFNGAT, FNGAT,
     7                  DELT,ILGM,1,NMW                  )
        ENDIF
C
        DO K=1,NMW
          PCSNGAT(K)=SPCPGAT(K)*RHSIGAT(K)
C
C         * ENSURE CONSISTENCY BETWEEN SNO AND {AN,RHON}.
C
          IF(SNOGAT(K).LE.0.)    THEN
            ANGAT  (K)=0.
            RHONGAT(K)=0.
          ENDIF
C  
C         * CALCULATE TN AND TZS.
C
          IF(GCGAT(K).EQ.1. .AND. ZNGAT(K).GT.ZSNMIN)         THEN
            TNGAT (K) = 0.50*(TISLGAT(K)+GTGAT(K))
            TZSGAT(K) = ABS( (TISLGAT(K)-GTGAT(K))/
     1                        MIN(2.E-1,ZNGAT(K)))
          ELSE
            TNGAT (K)=0.
            TZSGAT(K)=0.
          ENDIF
        ENDDO
       
        GCMIN=0.5
        GCMAX=1.5                           

        REFF0 = REFF0_SEA
        CALL RDSDRY(SNOGAT,TNGAT,ZNGAT,TZSGAT,RHONGAT,REFGAT,
     1              GCGAT,REFF0,DELT,ILGM,1,NMW,GCMIN,GCMAX)  
        CALL RDSWET_SEAICE(SNOGAT,RHONGAT,REFGAT,GCGAT,GTGAT,
     1                     REFF0,DELT,ILGM,1,NMW,GCMIN,GCMAX) 
        CALL RDSDPS(SNOGAT,ZNGAT,PCSNGAT,RHONGAT,REFGAT,GCGAT,
     1              REFF0,DELT,ZSNMIN,ZSNMAX2,ILGM,1,NMW,GCMIN,GCMAX)
        CALL BCCONC(ZNGAT,GCGAT,BCSNGAT,DEPBGAT,PCSNGAT,ROFNGAT,
     1              RHONGAT,DELT,ZSNMIN,ZSNMAX1,ILGM,1,NMW,
     2              GCMIN,GCMAX)
C--------------------------------------------------------------
C--------------------------------------------------------------
C       * Do the scattering/accumulation over the ocean points.
C
        CALL OCEANS (SNOROT,  GTROT,   ANROT,  TNROT,
     1               RHONROT, BCSNROT, REFROT, EMISROT,
     2               CDMROT,  QGROT,   HFSROT, QFSROT, FNROT,
     3               SALBROT, CSALROT,
     4               IWMOS,   JWMOS,
     5               NMW,ILG,IM,ILGM,NBS,
     6               SNOGAT,  GTGAT,   ANGAT,  TNGAT,
     7               RHONGAT, BCSNGAT, REFGAT, EMISGAT,
     8               CDMGAT,  QGGAT,   HFSGAT, QFSGAT, FNGAT,
     9               SALBGAT, CSALGAT)
C----------------------------------------------------------
C       * Accumulate over mosaic tiles.
C
C       * First, the fields that have contributions
C       * coming from lakes and water/ice.
C
C       * The first two loops are done in "ROT" space because
C       * the actual ROT values are saved to the restart.
C
        DO IB=1,NBS
        DO M=NTLD+NTLK+1,IM
        DO I=IL1,IL2
          SALBROL(I,IB) = SALBROL(I,IB) + SALBROT(I,M,IB)*FAREROT(I,M)
          CSALROL(I,IB) = CSALROL(I,IB) + CSALROT(I,M,IB)*FAREROT(I,M)
        ENDDO
        ENDDO
        ENDDO
C
        DO M=NTLD+NTLK+1,IM
        DO I=IL1,IL2
          SNOROW (I) = SNOROW (I) + SNOROT (I,M)*FAREROT(I,M)
          GTROW  (I) = GTROW  (I) + GTROT  (I,M)*FAREROT(I,M)
          ANROW  (I) = ANROW  (I) + ANROT  (I,M)*FAREROT(I,M)
          TNROW  (I) = TNROW  (I) + TNROT  (I,M)*FAREROT(I,M)
          RHONROW(I) = RHONROW(I) + RHONROT(I,M)*FAREROT(I,M)
          REFROW (I) = REFROW (I) + REFROT (I,M)*FAREROT(I,M)
          BCSNROW(I) = BCSNROW(I) + BCSNROT(I,M)*FAREROT(I,M)
          EMISROW(I) = EMISROW(I) + EMISROT(I,M)*FAREROT(I,M)
        ENDDO
        ENDDO
C
C       * The remaining loops are done in "GAT" space because
C       * they are output diagnostic fields and need no 
C       * associated ROT arrays.
C
        DO K=1,NMW
          FAREA=FAREROT(IWMOS(K),JWMOS(K))
          CDHROW (IWMOS(K)) = CDHROW (IWMOS(K)) + CDHGAT (K)*FAREA
          CDMROW (IWMOS(K)) = CDMROW (IWMOS(K)) + CDMGAT (K)*FAREA
          HFSROL (IWMOS(K)) = HFSROL (IWMOS(K)) + HFSGAT (K)*FAREA
          TFXROW (IWMOS(K)) = TFXROW (IWMOS(K)) + TFXGAT (K)*FAREA
          HFLROL (IWMOS(K)) = HFLROL (IWMOS(K)) + HFLGAT (K)*FAREA
          QFSROL (IWMOS(K)) = QFSROL (IWMOS(K)) + QFSGAT (K)*FAREA
          QFXROW (IWMOS(K)) = QFXROW (IWMOS(K)) + QFXGAT (K)*FAREA
          EFROW  (IWMOS(K)) = EFROW  (IWMOS(K)) + EFGAT  (K)*FAREA
          QGROW  (IWMOS(K)) = QGROW  (IWMOS(K)) + QGGAT  (K)*FAREA
          SFCTROW(IWMOS(K)) = SFCTROW(IWMOS(K)) + SFCTGAT(K)*FAREA
          SFCUROW(IWMOS(K)) = SFCUROW(IWMOS(K)) + SFCUGAT(K)*FAREA
          SFCVROW(IWMOS(K)) = SFCVROW(IWMOS(K)) + SFCVGAT(K)*FAREA
          SFCQROW(IWMOS(K)) = SFCQROW(IWMOS(K)) + SFCQGAT(K)*FAREA
          SFCHROW(IWMOS(K)) = SFCHROW(IWMOS(K)) + SFCHGAT(K)*FAREA
          HSEAROL(IWMOS(K))=HSEAROL(IWMOS(K))+HSEAGAT(K)*      SAVEBEG
          FNROW  (IWMOS(K))=FNROW  (IWMOS(K))+FNGAT  (K)*FAREA*SAVERAD
          ZNROL  (IWMOS(K))=ZNROL  (IWMOS(K))+ZNGAT  (K)*FAREA
          SMLTROL(IWMOS(K))=SMLTROL(IWMOS(K))+SMLTGAT(K)*FAREA
          WTRNROW(IWMOS(K))=WTRNROW(IWMOS(K))+WTRNGAT(K)*FAREA*SAVERAD
          WTRGROW(IWMOS(K))=WTRGROW(IWMOS(K))+WTRGGAT(K)*FAREA*SAVERAD
          IF(FWATROW(IWMOS(K)).GT.0.) THEN
            FAREAT=FAREROT(IWMOS(K),JWMOS(K))/FWATROW(IWMOS(K))
          ELSE
            FAREAT=0.
          ENDIF
          CDMNL  (IWMOS(K)) = CDMNL  (IWMOS(K)) + CDMGAT (K)*FAREAT
          VMODSO (IWMOS(K)) = VMODSO (IWMOS(K)) + VMODSOGAT(K)*FAREAT
C
C         * Energy and water balances.
C
          PME      = PREGAT(K)-QFSGAT(K)
          FACTADD  = FSGGAT(K)+FLGGAT(K)-HFSGAT(K)-HFLGAT(K)
C
          BEGROL (IWMOS(K))=BEGROL (IWMOS(K))+FACTADD   *FAREA*SAVERAD
C         BWGROL (IWMOS(K))=BWGROL (IWMOS(K))+PME       *FAREA*SAVERAD
          IF(GCGAT(K).EQ.1.)                                       THEN
           BEGIROL(IWMOS(K))=BEGIROL(IWMOS(K))+FACTADD         *SAVEBEG
           BWGIROL(IWMOS(K))=BWGIROL(IWMOS(K))+PME             *SAVEBEG
C
C          * Lim2 sensitivity field (seaice only!).
C
           SLIMFAC   = -SPHAIR*SLIMGAT(K) -
     1                  (CLHMLT+CLHVAP)*SLIMGAT(K)*
     2                  (CLHMLT+CLHVAP)*QGGAT(K)/
     3                  (RGASV*(GTGAT(K)**2))
           SLIMSHFAC = -SPHAIR*SLIMGAT(K)
           SLIMLHFAC = -(CLHMLT+CLHVAP)*SLIMGAT(K)*
     1                  (CLHMLT+CLHVAP)*QGGAT(K)/
     2                  (RGASV*(GTGAT(K)**2))
           SLIMROL(IWMOS(K))=SLIMROL(IWMOS(K))+ SLIMFAC        *SAVEBEG
           SLIMRsh(IWMOS(K))=SLIMRsh(IWMOS(K))+ SLIMSHFAC      *SAVEBEG
           SLIMRlh(IWMOS(K))=SLIMRlh(IWMOS(K))+ SLIMLHFAC      *SAVEBEG
C
          ELSE IF(GCGAT(K).EQ.0.)                                 THEN
           QFSOROL(IWMOS(K))=QFSOROL(IWMOS(K))+QFSGAT (K)      *SAVEBEG
           BEGOROL(IWMOS(K))=BEGOROL(IWMOS(K))+FACTADD         *SAVEBEG
           BWGOROL(IWMOS(K))=BWGOROL(IWMOS(K))+PME             *SAVEBEG
          ENDIF
          DRROW  (IWMOS(K)) = DRROW  (IWMOS(K)) + DRGAT(K)*FAREA*SAVERAD
        ENDDO
      ENDIF ! nmw.gt.0
C-----------------------------------------------------------------
C     * SET LOWER BOUND TO GROUND TEMPERATURE OVER OPEN WATER (GTFSW).
C     * THERE MAY HAVE BEEN AN INCONSISTENCY BETWEEN GC AND GT FOR
C     * POINTS WHERE GROUND-COVER CHANGES BETWEEN ADJACENT MONTHS, IN
C     * THAT INTERPOLATED VALUE OF GT USED WITH GC=0 WAS PARTLY BASED
C     * ON "COLD" (I.E. TEMPERATURES LESS THAN GTFSW) VALUES IN "AN"
C     * FILE OF ADJACENT MID-MONTH WHICH HAD SEA-ICE COVER.
C     * UPDATE GTA.
C
      DO IL=IL1,IL2
        GTROT(IL,IOWAT)=MAX(GTROT(IL,IOWAT),GTFSW)
        GTAROW(IL)=GTAROW(IL)+(GTROT(IL,IOSIC)-GTAROW(IL))*DELT/DAYLNT
      ENDDO
C***********************************************************************
C     * END WATER/ICE COMPONENT.
C***********************************************************************
C========================================================================
      RETURN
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
