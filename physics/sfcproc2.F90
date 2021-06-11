#include "cppdef_config.h"
module sfcproc2_mod

use psizes_19
use phys_parm_defs, only : ap_drngat
use classw_mod, only : classw

implicit none; private

public :: sfcproc2

contains

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine sfcproc2( hfsrol, hflrol, qfsrol, tfxrow, qfxrow, &
                          hfsrot, cdmrot, qgrot,  qfsrot, &
                          qgrow,  cdhrow, cdmrow,  efrow, gsnorow, &
                          rof3hrol, pcpn3hrow, &
                          fcrol,   fgrol,   fcsrol,       fgsrol, &
                          sfctrow,sfcqrow,sfcurow,sfcvrow,sfchrow, &
                          csalrol,salbrol,emisrow,csalrot,salbrot,emisrot, &
                          gtrot, snorot,  anrot,rhonrot, fnrot, &
                          tnrot,  ttrot,  tvrot, wvlrot, wvfrot,  mvrot, &
                          sicrow,  znrol,sicnrow,  gtrow, &
                          flndrow, flkrrow, flkurow, fwatrow, &
                          lrinrow, lrimrow, luinrow, luimrow, &
                          hlakrow, llakrow, blakrow, &
                          ldmxrow, lzicrow, &
#if defined (cslm)
               delurow, dtmprow, expwrow, gredrow, &
               nlklrow, rhomrow, t0lkrow, tkelrow, &
               tlakrow, &
               flglrow, fnlrow,  fsglrow, &
               hfclrow, hfllrow, hfslrow, hmflrow, &
               pilrow,  qflrow, &
#endif
#if defined (flake)
               lshprow, lticrow, ltsnrow, &
               ltavrow, ltwbrow, ltmxrow, &
               lzsnrow, &
#endif
                          algdvrot,algdnrot,algwvrot,algwnrot, &
                          hmfnrol, dzgrow,porgrow,fcaprow, &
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
                          fcanrot,alvcrot,alicrot,lnz0rot,pamxrot,pamnrot, &
                          cmasrot,rootrot,sandrot,clayrot,orgmrot, &
                          dlzwrot,porgrot, thrrot, thmrot,  birot,psisrot, &
                          grksrot,thrarot,hcpsrot, tcsrot,thfcrot,psiwrot, &
                          thlwrot, socirot,zbtwrot,isndrot,igdrrot, &
                          thlrow, ulrow,  vlrow, &
                          vmodl,   gustrol,co2row, dlonrow, &
                          bsfrac, smfrac, gtrowl,snorowl,fnrol, &
                          vmodso,  vmodsbs,gtrowbs,ustarbs,cdml,cdmnl, &
                          fcanrow,lnz0row, &
                          tarow,  qarow,   zrfmrow,zrfhrow, &
                          prerow, rprerow, sprerow, sdeprot, drnrot, &
                          tbasrot,  fnrow,pcpnrow, pcpnrol, smltrol, &
                          fsfrol, fdlrol, fsdrol, fsvrol, fsirol, &
                          csdrol, csfrol, fsgrol, flgrol, &
                          fsfrot, fdlrot, fsdrot, fsvrot, fsirot, &
                          csdrot, csfrot, fsgrot, flgrot, &
                          fvgrow, fvnrow,skygrow,skynrow,hsearol, &
                          cszrow,presrow, gtarow,  drrow,cldtrol, &
                          tpndrot,zpndrot, tacrot, qacrot,wsnorot,tsfsrot, &
                          tgrow,zpndrow,tbasrow,  anrow,  tnrow,rhonrow, &
                          snorow,  tvrow, wvlrow, wvfrow,  ttrow, &
                          mvrow,wsnorow,farerot,fsdbrot,fsfbrot,fssbrot, &
                          csdbrot,csfbrot,wrkarol,wrkbrol, &
                          radj,   arearow, ilsl,     jl, &
                          jlat,    il1,    il2,  &
                          delt,   iday,   mday,   incd, kstart, &
                          kount,   gmt, &
                          savebeg,saverad,save3hr,ictemmod,sicn_crt,ksalb, &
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
                          refrow, refrot, bcsnrow, bcsnrot, depbrow, &
  !
  !    following are cmip6 ctem related land cover output variables
  !
                          brfrrow, c3crrow, c4crrow, crpfrow, &
                          c3grrow, c4grrow, grsfrow, bdtfrow, &
                          betfrow, ndtfrow, netfrow, treerow, &
                          vegfrow, c3pfrow, c4pfrow, &
  !
  !    more additional ctem related cmip6 output
  !
                          clndrow)
  !
  !     * nov 03/2018 - m.lazare.   - pass in gsnorow to be accumulated and
  !     *                             saved out after.
  !     *                           - pass in save3hr, also rof3hrol,pcpn3hrow to
  !     *                             be accumulated and saved out after.
  !     * oct 05/2018 - m.lazare.   - saved ctem fields now represent values over
  !     *                             land portion of grid cell, not over whole
  !     *                             grid cell area.
  !     * oct 02/2018 - m.lazare.   - add fcol to ctemg so that exists on timesteps
  !     *                             where ctem is not called, so garbage is not
  !     *                             put into fcolrot from fcolgat in the call to
  !     *                             ctems at those timesteps.
  !     * sep 25/2018 - m.lazare.   - remove setting of gtrot(il,iowat)=gtrol
  !     *                             (comes directly from coupler_in directly).
  !     * aug 23/2018 - vivek arora - remove pfhc and pexf from arguments list
  !     *                             and subsequent passing to ctem
  !     *                             include additional cmip6 output variables
  !     * aug 14/2018 - m.lazare.     - remove gtrol.
  !     * aug 13/2018 - m.lazare.     - removes first settings of gcrot (redone below).
  !     * aug 13/2018 - m.lazare.     - removes iocean and icemod and related old
  !     *                               code to mixed-layer model.
  !     *                             - removes "coupler_specified_bc" references.
  !     *                             - removes {gt,sic,sicn}rom and {sic,sicn}rol.
  !     * aug 12/2018 - m.lazare.     removes iocean==0 section and internal arrays
  !     *                             {dsicrow/gat,gcrow,gcprev,gtprev,sicnprev}
  !     * aug 02/2018 - m.lazare.   - drngat increased from 0.005 to 0.1.
  !     * aug 01/2018 - m.lazare.     remove unused resrow.
  !     * jul 30/2018 - m.lazare.   - unused fmirow removed.
  !     * mar 09/2018 - m.lazare.   - beg  and bwg  changed from pak/row to
  !     *                             pal/rol.
  !     * feb 27/2018 - m.lazare.   - qfsl and begl changed from pak/row to
  !     *                             pal/rol.
  !     *                           - added {begk,bwgk,bwgl,qfso}.
  !     * feb 02/2018 - m.lazare.   bugfix: qevpgat->hflgat in call to
  !     *                           classl.
  !     * aug 10/2017 - m.lazare.   - add calculations for new fnrot
  !     *                             and fnrow now aggregated over
  !     *                             all tiles in usual manner.
  !     *                           - wsnorot now dimensioned im
  !     *                             instead of ntld to support
  !     *                             calculations over sea/lake ice.
  !     * aug 07/2017 - m.lazare.   new git verison.
  !     * mar 03/2015 - m.lazare.   final version for gcm18 with:
  !     *                           - added diagnostic fields for nemo/cice.
  !     *                           - seaice/snow thermodynamics now
  !     *                             done similar to previous way
  !     *                             with a single ice-sheet over
  !     *                             the grid. so, a slightly
  !     *                             modified oifpst8 is called outside
  !     *                             the gathered region, similar to
  !     *                             icadjst5.
  !     *                           - water and ice are separate as
  !     *                             separate tiles under the "NTWT"
  !     *                             section, so typically ntwt=2.
  !     *                             various indices are calculated
  !     *                             as pointers into the ntwt arrays
  !     *                             to deal with water and ice
  !     *                             separately.
  !     *                           - background support for fractional
  !     *                             lakes is put in place. flakrow is
  !     *                             passed in from the initialization
  !     *                             and an empty section for lakes is
  !     *                             added. fwatrow is calculated as a
  !     *                             residual.
  !     *                           - as a consequence of the above,
  !     *                             a generalized gatprep is called
  !     *                             separately for each of {land,lakes,ocean}.
  !     *                           - the dimensions of land arrays are
  !     *                             now based on nlnd and not im.
  !     *                           - the ocean/ice section has been
  !     *                             completely revised, with separate
  !     *                             ocean/ice albedoe routines
  !     *                           - as a consequence of the above,
  !     *                             surface emissivity has been promoted
  !     *                             to a tiled emisrot field and defined
  !     *                             for each tile appropriately. the
  !     *                             same is true for all-sky surface
  !     *                             albedo (salbrot) and clear-sky
  !     *                             surface albedo (csalrot).
  !     *                           - the dynamic seaice model calculations
  !     *                             have been moved out of oifpst_ into
  !     *                             this routine.
  !     *                           - if running with ctem read through
  !     *                             the coupler, we fool classt into
  !     *                             thinking that we are not running
  !     *                             with ctem, so that the class
  !     *                             canopy resistance is used. this
  !     *                             is done by defining locally a new
  !     *                             variable ictemmodt accordingly
  !     *                             and passing that into classt as
  !     *                             ictemmod. note that for classa,
  !     *                             we still pass in ictemmod so that
  !     *                             the ctem calculations are done there.
  !     *                             this approach may be revisited !! !
  !     *                           - the drainage field is set to a
  !     *                             lower value of 0.005.
  !     *                           - the land surface albedo is now
  !     *                             based on a look-up table pointing
  !     *                             into a new initialization soci
  !     *                             (soil colour index) field.
  !     * oct 28/2014 - m.lazare.   interim version sfcproc2 for gcm18 to
  !     *                           support general tiling (not just land)
  !     *                           integrated with fractional land
  !     *                           mask:
  !     *                           - the number of tiles for land,
  !     *                             lake and water/ice are
  !     *                             specified (as input) as:
  !     *                             ntld, ntlk and ntwt,
  !     *                             respectively. these **must** sum
  !     *                             to im, the total number of tiles,
  !     *                             or an abort condition is generated.
  !     *                             also, that must **always** be the
  !     *                             tiling sequence order.
  !     *                           - added ntld,ntlk and ntwt
  !     *                             to call.
  !     *                           - added {ilkmos,jlkmos} in addition
  !     *                             to {ilmos,jlmos} and {iwmos,jwmos}
  !     *                             and we use start/end indexes to access
  !     *                             the appropriate sections for each of
  !     *                             the land,lake and water/ice.
  !     *                           - call to new gatprep2 to support
  !     *                             the above philosophy.
  !     *                           - a placeholder is created for
  !     *                             the lakes code.
  !     *                           - midrot is removed since not used
  !     *                             in the new formulation.
  !     *                           - the fractional area of land within
  !     *                             a grid square (flndrow) is
  !     *                             used to do calculations
  !     *                             grid fractions of water and land
  !     *                             within each grid square.
  !     *                           - in-line coiss code into water/ice
  !     *                             subsection and adjust to fit new
  !     *                             methodology.
  !     *                           - altgrol removed for land, replaced
  !     *                             by usual csalrol and salbrol, with
  !     *                             csalgat,salbgat now
  !     *                             defined/declared/calculated over
  !     *                             land.
  !     *                           - remove unused alswrol and allwrol.
  !     *                             now, alswgat and allwgat, which
  !     *                             used to be scattered into the rol
  !     *                             counterparts, are stored into altg
  !     *                             for Jason's 4-band formulation.
  !     *                           - tislrow and tzsrow are removed
  !     *                             since the gathered arrays are
  !     *                             now used for ocean/ice now also.
  !     *                           - gtrot added and used similar to snorot.
  !     *                           - ocean bc now done in gathered space
  !     *                             (over water/ice).
  !     *                           - dsicrow removed (physics too), since
  !     *                             only needed internally as dsicgat.
  !     *                             flndrow is passed in and gathered/
  !     *                             scattered, used to define changed
  !     *                             faregat.
  !     *                           - remove maskgat which is not needed
  !     *                             with the new phsil7.
  !     *                           - set gcrow=-1. if maskrow=-1. near
  !     *                             the end of the routine, needed for
  !     *                             fractional land mask.
  !     * nov 22/2013 - m.lazare.   cosmetic change to remove gflxrot
  !     *                           and accumulate over gathered tiles.
  !     *                           this required a change to not
  !     *                           scatter gflxgat into gflxrot in
  !     *                           classs.
  !     * nov 17/2013 - m.lazare/   final version for gcm17:
  !     *               m.namazi/   - zsnmax1 passed into bcconc
  !     *               j.cole/       instead of zsnmax and zsnmax2
  !     *               k.vonsalzen.  passed into rdsdps instead of
  !     *                             zsnmax and these values now
  !     *                             defined, based on "pla" switch.
  !     *                           - proper calculation of rofn
  !     *                             accumulated diagnostic array
  !     *                             (several places).
  !     *                           - set an to zero if sno is zero
  !     *                             (consistency checks) for both
  !     *                             land and water/ice.
  !     *                           - no snowfall melt term for begrol
  !     *                             over water.
  !     *                           - no snorow term in call to bcconc
  !     *                             in conjunction with changes in
  !     *                             that routine (not used).
  !     * aug 29/2013 - m.lazare.   - bugfix which removes
  !     *                             "ELSEWHERE" after snowgrain
  !     *                             size calculations over seaice.
  !     * aug 19/2013 - m.lazare.   - move calculation of qfxgat
  !     *                             from classt to classw, to be
  !     *                             consistent with modifcation to
  !     *                             qfsgat done in classw.
  !     * aug  6/2013 - m.lazare/   - implement code changes
  !     *               m.namazi/     to support ctem.
  !     *               j.cole/     - change beg calculation for
  !     *               d.verseghy/   more accurate and
  !     *               v.aurora.     consistent energy conservation.
  !     *                             begrol over water now includes
  !     *                             melting of snowfall, while
  !     *                             begrol over land now includes
  !     *                             the contribution of all canopy,
  !     *                             snow and ground energy terms.
  !     *                           - add code for new
  !     *                             "coupler_specified_bc" option.
  !     *                           - set drainage formulation to
  !     *                             that of class_v2.7.
  !     *                           - implement extensive code
  !     *                             changes to support new
  !     *                             "ISNOALB" cpp option.
  !     *                           - revised calls to new psizes_17
  !     *                             and revised coiss.
  !     *                           - drngat=0.1 everywhere.
  !     * jan 06/2012 - m.lazare.   properly declare presgat to be of
  !     *                           size ilgm instead of ilg.
  !     * nov 26/2011 - m.lazare.   support for ctem in classa/aprep,
  !     *                           including passing through new
  !     *                           coupler field paic.
  !     * nov 23/2011 - m.lazare.   default now ipcp=4, with rprerow
  !     *                           and sprerow passed in and then
  !     *                           into coiss.
  !     * oct 21/2011 - m.lazare.   ocean/ice code now self-contained
  !     *                           in a new called subroutine "COISS"
  !     *                           and this renamed from class15j to
  !     *                           sfcproc.
  !     * oct 18/2011 - m.lazare.   pass igdr through the machinery,
  !     *                           originating in classb, so that one
  !     *                           consistent calculation is used
  !     *                           in grdran/grinfl/wend.
  !     * oct 13/2011 - m.lazare.   - remove tsfgat.
  !     * oct 07/2011 - m.lazare.   - add qlwavg as an internal work array
  !     *                             output from classt (instead of being
  !     *                             internal to classt) to accomodate rpn.
  !     *                           - gather vmodgat from vmodl in classg
  !     *                             and use in classt (with possible
  !     *                             gustiness effect) instead of calculating
  !     *                             it internally (as "VA").
  !     * oct 06/2011 - m.lazare.   add: gflx,ga,hbl,pet,ilmo,rofb,rofs,ue,wtab.
  !     * sep 08/2011 - m.lazare/   new version for gcm15j:
  !     *               e.chan.     - env,qrowl,dshjl removed (unused).
  !     *                           - new version class 3.5 replacing 2.7x.
  !     * may 10/2010 - m.lazare.   previous version for gcm15i:
  !     *                           - bsfrac defined instead of (1.-vgfrac),
  !     *                             in conjunction with changes to
  !     *                             physics driver.
  !     *                           - ctem implementation with cpp
  !     *                             directives.
  !     *                           - add diagnostic calculation of
  !     *                             surface relative humidity.
  !     *                           - revised calls to new subroutine
  !     *                             versions: phsil6,icadjst4,oiflux9,
  !     *                             classa7,classt9.
  !     *                           - conditional sections on iocean
  !     *                             combined near beginning of routine,
  !     *                             moving definition of sicn_crt
  !     *                             inside (replacing update directive
  !     *                             by cpp directive) and also defining
  !     *                             sicn_crt=0.15 for coupled runs even
  !     *                             though not used at the moment.
  !     *                           - initialize qg,rof,ef gathered
  !     *                             arrays (like did in gem).
  !     * feb 23/2009 - m.lazare.   previous version class15h for gcm15h:
  !     *                           - remove unneeded definitions of
  !     *                             "ROFTMP", "EFTMP" and "QGTMP"
  !     *                             before clear-sky call to oifprp8.
  !     *                             these are not needed as they are
  !     *                             well-defined output for that routine.
  !     *                           - uses new "PSIZES_15H".
  !     * jan 17/2008 - m.lazare.   previous version class15g for gcm15g:
  !     *                           - pass in emiss (surface emissivity)
  !     *                             and use in surface energy balance
  !     *                             calculation.
  !     *                           - zspd passed in from physics (as
  !     *                             vmodl) instead of gustrol, since
  !     *                             zspd contains gusiness effect
  !     *                             already. a gathered array vmodgat
  !     *                             is thus defined instead of gustgat
  !     *                             and vmodgat is used directly
  !     *                             in subsequent routines.
  !     *                           - calls new routines: oifprp8,
  !     *                             oiflux8, classa6, classt8,
  !     *                             classw7, psizes_15g.
  !     * jun 26/2006 - m.lazare.   previous version class15f for gcm15f:
  !     *                           - define two new gathered 1-d fields
  !     *                             (dlongat,radjgat) and pass these
  !     *                             to classa5 (and then on to aprep3),
  !     *                             instead of passing ungathered
  !     *                             fields and "ILAND" gathered index
  !     *                             counter. this helps with plug
  !     *                             compatability between gcm/rcm use
  !     *                             and stand-alone use, and helps
  !     *                             resolving issues of real :: vs real*8.
  !     *                           - use variables instead of constants
  !     *                             in intrinsics such as "MAX" or
  !     *                             "MIN", to enable compiling with
  !     *                             implicit real*8 :: in 32-bit mode.
  !     *                           - delt,iday,mday,incd passed through
  !     *                             call and "TIMES" common block removed.
  !     *                           - internal workspace "WRK" and associated
  !     *                             pointers no longer used - all routines
  !     *                             use their own internal workspace. this
  !     *                             results in new routines with associated
  !     *                             revised calls: icadjst3,oiflux7,oifpst6,
  !     *                             classa5,classt7,classw6.
  !     *                           - for extra call to oifprp6 for clear-sky
  !     *                             calculations, the use of "WRK" and
  !     *                             associated pointers is replaced by
  !     *                             new internal work arrays: snotmp,roftmp,
  !     *                             eftmp,qgtmp,antmp.
  !     *                           - "USES" psizes_15f instead of psizes_15d.
  !     *                           - calls new oifprp7 instead of oifprp6,
  !     *                             ie unused common block "EPSICE" removed).
  !     *                           - calls new phsil5 instead of phsil4,
  !     *                             ie variables not constants passed to
  !     *                             intrinsics such as "MAX".
  !     * dec 15/2005 - m.lazare.   previous version class15d for gcm15d/e:
  !     *                           - "USES" psizes_15d instead of psizes_15b.
  !     *                           - now passes in space for work array gustl
  !     *                             and scatters this to gustrol, which is
  !     *                             passed back to agcm and subsequently
  !     *                             used.
  !     *                           - calls new version of routines which
  !     *                             now calculate this gustiness field:
  !     *                             classt6,oifprp6,oiflux6.
  !     *                           - calls new classa4 which in turn calls
  !     *                             new gralb3, for revised dry soil
  !     *                             surface albedo.
  !     *                           - uses new psizes_15i module.
  !
  implicit none
  real :: barefrac
  real :: bsf
  real :: conf
  real :: coni
  real :: const
  real :: delmax
  real :: delmin
  real :: delskin
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real :: delzlk
  real :: deni
  real :: dfsic
  real :: dhmax
  real :: dumax
  real :: ea
  real :: emsw
  real :: facg
  real :: factadd
  real :: fare
  real :: farea
  real :: fareaden
  real :: fareat
  real, intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real :: hdpthmin
  integer :: i
  integer :: ialc
  integer :: ialg
  integer :: ials
  integer :: ib
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer :: idisp
  integer :: ihgt
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: ilw
  integer, intent(in) :: incd
  integer :: iosic
  integer :: iowat
  integer :: ipai
  integer :: ipcp
  integer :: irlic
  integer :: irlwt
  integer :: islfd
  integer :: ISNOALB
  integer :: itc
  integer :: itcg
  integer :: itg
  integer :: iulak
  integer :: iwf
  integer :: izref
  integer :: j
  integer, intent(in) :: jlat
  integer :: k
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: ksalb
  integer, intent(in) :: kstart  !< Timestep at start of model job \f$[unitless]\f$
  integer :: l
  real, dimension(ilg,ntld,icanp1), intent(in) :: lnz0rot
  integer :: m
  integer, intent(in) :: mday  !< Julian calendar day of next mid-month \f$[day]\f$
  integer :: n
  integer :: nice
  integer :: nlandc
  integer :: nlandcs
  integer :: nlandg
  integer :: nlandgs
  integer :: nlandi
  integer :: nmk
  integer :: nml
  integer :: nmw
  integer :: ntend
  integer :: ntstart
  integer :: nwat
  real :: padry
  real :: pme
  real :: reff0
  real, intent(in) :: save3hr  !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real, intent(in) :: savebeg  !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real :: savectm
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  real :: sicmin
  real, intent(in) :: sicn_crt
  real :: slimfac
  real :: slimlhfac
  real :: slimshfac
  real :: smf
  real :: tkece
  real :: tkecf
  real :: tkecl
  real :: tkecn
  real :: tkecs
  real :: tkemin
  real :: vmodsbsk
  real :: x
  !*************************************************************************
  !     * driver routine for "CLASS" (canadian land surface scheme) (gcm15j).
  !*************************************************************************
  !
  !     * gathered array sizes.
  !
  integer, parameter :: ilglc=ilgl*ican !<
  integer, parameter :: ilgim=ilg*im !<
  !
  !     * surface type information arrays (fractions).
  !
  real, intent(in), dimension(ilg)  :: flndrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)  :: flkrrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)  :: flkurow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)  :: fwatrow !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: flkrgat !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: flkugat !< Variable description\f$[units]\f$
  !
  !     * arrays to calculate soil albedo.
  !
  real, intent(in), dimension(ilg)     :: algwvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)     :: algwnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)     :: algdvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)     :: algdnrot !< Variable description\f$[units]\f$
  real, dimension(ilg)     :: algwvgat !<
  real, dimension(ilg)     :: algwngat !<
  real, dimension(ilg)     :: algdvgat !<
  real, dimension(ilg)     :: algdngat !<

  real, intent(in), dimension(ilg,ntld,ignd) :: tgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thlqrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thicrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,ignd) :: tggat !<
  real, dimension(ilgm,ignd) :: thlqgat !<
  real, dimension(ilgm,ignd) :: thicgat !<
  !
  real, intent(in), dimension(ilg,ntld) :: tpndrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: zpndrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: tbasrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: tvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: wvlrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: wvfrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: ttrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: mvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: tacrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: qacrot !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: tpndgat !<
  real, dimension(ilgm) :: zpndgat !<
  real, dimension(ilgm) :: tbasgat !<
  real, dimension(ilgm) :: tvgat !<
  real, dimension(ilgm) :: wvlgat !<
  real, dimension(ilgm) :: wvfgat !<
  real, dimension(ilgm) :: ttgat !<
  real, dimension(ilgm) :: mvgat !<
  real, dimension(ilgm) :: tacgat !<
  real, dimension(ilgm) :: qacgat !<
  !
  real, intent(inout), dimension(ilg,im) :: anrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: tnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: rhonrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: snorot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: gtrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: farerot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: wsnorot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: refrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: bcsnrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: emisrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: qgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: hfsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: qfsrot !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: angat !<
  real, dimension(ilgm) :: tngat !<
  real, dimension(ilgm) :: rhongat !<
  real, dimension(ilgm) :: fngat !<
  real, dimension(ilgm) :: snogat !<
  real, dimension(ilgm) :: gtgat !<
  real, dimension(ilgm) :: faregat !<
  real, dimension(ilgm) :: wsnogat !<
  real, dimension(ilgm) :: refgat !<
  real, dimension(ilgm) :: bcsngat !<
  real, dimension(ilgm) :: emisgat !<
  !
  real, intent(inout), dimension(ilg,im,nbs) :: csalrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im,nbs) :: salbrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: csalgat !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: salbgat !< Variable description\f$[units]\f$
  !
  !     * tile aggregates of the above rot fields:
  !
  real, intent(inout), dimension(ilg,nbs) :: csalrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,nbs) :: salbrol !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld,4) :: tsfsrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,4) :: tsfsgat !<
  !
  real, dimension(ilgm,ignd) :: gflxgat !<
  real, dimension(ilgm) :: depbgat !<
  real, dimension(ilgm) :: zsngat !<
  real, dimension(ilgm) :: tzsgat !<
  real, dimension(ilgm) :: tcsngat !<
  real, dimension(ilgm) :: gsnogat !<
  !
  !     * grid-averaged versions of land surface prognostic variables (output).
  !
  real, intent(inout), dimension(ilg,ignd) :: tgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd) :: gflxrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: zpndrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tbasrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: anrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rhonrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wvlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wvfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ttrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: mvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wsnorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: refrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bcsnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: emisrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: depbrow !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: begirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: begkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: beglrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: begorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: begrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bwgirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bwgkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bwglrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bwgorol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bwgrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfslrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: slimrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: slimrsh !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: slimrlh !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: qfnrol !<
  real, intent(inout), dimension(ilg) :: qfvfrol !<
  !
  !     * local gathered arrays.
  !
  real, dimension(ilgm) :: pcsngat !<
  real, dimension(ilgm) :: gcgat !<
  real, dimension(ilgm) :: gtrowbsgat !<
  real, dimension(ilgm) :: sfcubsgat !<
  real, dimension(ilgm) :: sfcvbsgat !<
  real, dimension(ilgm) :: ustarbsgat !<
  real, dimension(ilgm) :: tislgat !<
  real, dimension(ilgm) :: hseagat !<
  !
  !     * gather-scatter index arrays.
  !
  integer, dimension(ilgm) :: ilmos !<
  integer, dimension(ilgm) :: jlmos !<
  integer, dimension(ilgm) :: ikmos !<
  integer, dimension(ilgm) :: jkmos !<
  integer, dimension(ilgm) :: iwmos !<
  integer, dimension(ilgm) :: jwmos !<
  !
  !     * canopy and soil information arrays.
  !     * (the last dimension of most of these arrays is given by
  !     * the number of soil layers (ignd), the number of broad
  !     * vegetation categories (ican), or ican+1.
  !     * **note**: the first 7 sets are passed through the call while
  !     *           the remaining are internal only !
  !
  real, intent(in), dimension(ilg,ntld,icanp1) :: fcanrot !< Variable description\f$[units]\f$
  real, dimension(ilg,ntld,icanp1) :: lnz0ro !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,icanp1) :: alvcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,icanp1) :: alicrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,icanp1)   :: fcangat !<
  real, dimension(ilgm,icanp1)   :: lnz0gat !<
  real, dimension(ilgm,icanp1)   :: alvcgat !<
  real, dimension(ilgm,icanp1)   :: alicgat !<
  !
  real, intent(in), dimension(ilg,ntld,ican) :: pamxrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: pamnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: cmasrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: rootrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,ican)     :: pamxgat !<
  real, dimension(ilgm,ican)     :: pamngat !<
  real, dimension(ilgm,ican)     :: cmasgat !<
  real, dimension(ilgm,ican)     :: rootgat !<
  !
  real, intent(in), dimension(ilg,ntld,ignd) :: porgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: dlzwrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thrrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thmrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: birot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: psisrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: grksrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thrarot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: hcpsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: tcsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thfcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thlwrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: psiwrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: zbtwrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,ignd)     :: porggat !<
  real, dimension(ilgm,ignd)     :: dlzwgat !<
  real, dimension(ilgm,ignd)     :: thrgat !<
  real, dimension(ilgm,ignd)     :: thmgat !<
  real, dimension(ilgm,ignd)     :: bigat !<
  real, dimension(ilgm,ignd)     :: psisgat !<
  real, dimension(ilgm,ignd)     :: grksgat !<
  real, dimension(ilgm,ignd)     :: thragat !<
  real, dimension(ilgm,ignd)     :: hcpsgat !<
  real, dimension(ilgm,ignd)     :: tcsgat !<
  real, dimension(ilgm,ignd)     :: thfcgat !<
  real, dimension(ilgm,ignd)     :: thlwgat !<
  real, dimension(ilgm,ignd)     :: psiwgat !<
  real, dimension(ilgm,ignd)     :: zbtwgat !<
  !
  real, intent(in), dimension(ilg,ntld)      :: drnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld)      :: socirot !< Variable description\f$[units]\f$
  real, dimension(ilgm)          :: drngat !<
  real, dimension(ilgm)          :: socigat !<

  integer, intent(in), dimension(ilg,ntld,ignd) :: isndrot !< Variable description\f$[units]\f$
  integer, dimension(ilgm,ignd) :: isndgat !<
  integer, intent(in), dimension(ilg,ntld) :: igdrrot !< Variable description\f$[units]\f$
  integer, dimension(ilgm) :: igdrgat !<

  real, intent(in), dimension(ilg,ntld,ignd) :: sandrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: clayrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: orgmrot !< Variable description\f$[units]\f$
  real, dimension(ilgm,ignd)     :: sandgat !<
  real, dimension(ilgm,ignd)     :: claygat !<

  real, intent(in), dimension(ilg,ntld)      :: sdeprot !< Variable description\f$[units]\f$
  real, dimension(ilgm)          :: sdepgat !<
  !
  real, dimension(ilg,ntld,ican) :: rsmnrot !<
  real, dimension(ilg,ntld,ican) :: qa50rot !<
  real, dimension(ilg,ntld,ican) :: vpdarot !<
  real, dimension(ilg,ntld,ican) :: vpdbrot !<
  real, dimension(ilg,ntld,ican) :: psgarot !<
  real, dimension(ilg,ntld,ican) :: psgbrot !<
  real, dimension(ilg,ntld,ican) :: paidrot !<
  real, dimension(ilg,ntld,ican) :: hgtdrot !<
  real, dimension(ilg,ntld,ican) :: acvdrot !<
  real, dimension(ilg,ntld,ican) :: acidrot !<
  real, dimension(ilgm,ican) :: rsmngat !<
  real, dimension(ilgm,ican) :: qa50gat !<
  real, dimension(ilgm,ican) :: vpdagat !<
  real, dimension(ilgm,ican) :: vpdbgat !<
  real, dimension(ilgm,ican) :: psgagat !<
  real, dimension(ilgm,ican) :: psgbgat !<
  real, dimension(ilgm,ican) :: paidgat !<
  real, dimension(ilgm,ican) :: hgtdgat !<
  real, dimension(ilgm,ican) :: acvdgat !<
  real, dimension(ilgm,ican) :: acidgat !<
  !
  real, dimension(ilg,ntld) :: xslprot !<
  real, dimension(ilg,ntld) :: grkfrot !<
  real, dimension(ilg,ntld) :: wfsfrot !<
  real, dimension(ilg,ntld) :: wfcirot !<
  real, dimension(ilg,ntld) :: agvdrot !<
  real, dimension(ilg,ntld) :: agidrot !<
  real, dimension(ilg,ntld) :: zsnlrot !<
  real, dimension(ilg,ntld) :: zplgrot !<
  real, dimension(ilg,ntld) :: zplsrot !<
  real, dimension(ilgm) :: xslpgat !<
  real, dimension(ilgm) :: grkfgat !<
  real, dimension(ilgm) :: wfsfgat !<
  real, dimension(ilgm) :: wfcigat !<
  real, dimension(ilgm) :: agvdgat !<
  real, dimension(ilgm) :: agidgat !<
  real, dimension(ilgm) :: zsnlgat !<
  real, dimension(ilgm) :: zplggat !<
  real, dimension(ilgm) :: zplsgat !<
  !
  real, dimension(ilg,im) :: asvdrot !<
  real, dimension(ilg,im) :: asidrot !<
  real, dimension(ilgm) :: asvdgat !<
  real, dimension(ilgm) :: asidgat !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in), dimension(ilg) :: radj   !< Latitude \f$[radians]\f$
  real, intent(in), dimension(ilg) :: arearow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zrfhrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdmrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdhrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zbldrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cszrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: thlrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ulrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vlrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: qarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: presrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: prerow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: padrrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: vpdrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tadprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rhoarow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rpcprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: trpcrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: spcprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tspcrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rhsirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dlonrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: z0orrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ggeorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rprerow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sprerow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cldtrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vmodl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gustrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2row !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: zrfmgat !<
  real, dimension(ilgm) :: zrfhgat !<
  real, dimension(ilgm) :: zdmgat !<
  real, dimension(ilgm) :: zdhgat !<
  real, dimension(ilgm) :: zbldgat !<
  real, dimension(ilgm) :: cszgat !<
  real, dimension(ilgm) :: thlgat !<
  real, dimension(ilgm) :: ulgat !<
  real, dimension(ilgm) :: vlgat !<
  real, dimension(ilgm) :: tagat !<
  real, dimension(ilgm) :: qagat !<
  real, dimension(ilgm) :: presgat !<
  real, dimension(ilgm) :: pregat !<
  real, dimension(ilgm) :: padrgat !<
  real, dimension(ilgm) :: vpdgat !<
  real, dimension(ilgm) :: tadpgat !<
  real, dimension(ilgm) :: rhoagat !<
  real, dimension(ilgm) :: rpcpgat !<
  real, dimension(ilgm) :: trpcgat !<
  real, dimension(ilgm) :: spcpgat !<
  real, dimension(ilgm) :: tspcgat !<
  real, dimension(ilgm) :: rhsigat !<
  real, dimension(ilgm) :: dlongat !<
  real, dimension(ilgm) :: radjgat !<
  real, dimension(ilgm) :: z0orgat !<
  real, dimension(ilgm) :: ggeogat !<
  real, dimension(ilgm) :: rpregat !<
  real, dimension(ilgm) :: cldtgat !<
  real, dimension(ilgm) :: vmodgat !<
  real, dimension(ilgm) :: gustgat !<
  real, dimension(ilgm) :: co2gat !<
  !
  real, intent(in), dimension(ilg,im,nbs) :: fsfbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im,nbs) :: fssbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im,nbs) :: fsdbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im,nbs) :: csdbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im,nbs) :: csfbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,nbs)    :: wrkarol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,nbs)    :: wrkbrol !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: fsfbgat !<
  real, dimension(ilgm,nbs) :: fssbgat !<
  real, dimension(ilgm,nbs) :: fsdbgat !<
  real, dimension(ilgm,nbs) :: csdbgat !<
  real, dimension(ilgm,nbs) :: csfbgat !<
  real, dimension(ilgm,nbs) :: wrkagat !<
  real, dimension(ilgm,nbs) :: wrkbgat !<
  !
  !     * land surface diagnostic variables.
  !     * also: for now, the 4 runoff temperature arrays
  !     *       (trof,troo,tros,trob) do **not** have a
  !     *       "ROW" equivilent averaged over the mosaic
  !     *       tiles (only to be eventually used for
  !     *       river routing).
  !
  real, intent(inout), dimension(ilg) :: cdhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tfxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfxrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: petrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: garow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: efrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gsnorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fgrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fgsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsgvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsgnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fsggrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flgvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flgnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: flggrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: hfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfcnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pivfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pivlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pinrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pigrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfvlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfvfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: roforol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: roforow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofbrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rovgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: drrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtabrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ilmorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: uerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hblrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fsgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: flgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: fsfrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: fsvrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: fsirot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,im) :: fdlrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsgrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: flgrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsfrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsvrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsirol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fdlrol !< Variable description\f$[units]\f$
  real, dimension(ilgm) :: cdhgat !<
  real, dimension(ilgm) :: cdmgat !<
  real, dimension(ilgm) :: hfsgat !<
  real, dimension(ilgm) :: tfxgat !<
  real, dimension(ilgm) :: hflgat !<
  real, dimension(ilgm) :: qfsgat !<
  real, dimension(ilgm) :: qfxgat !<
  real, dimension(ilgm) :: petgat !<
  real, dimension(ilgm) :: gagat !<
  real, dimension(ilgm) :: efgat !<
  real, dimension(ilgm) :: qggat !<
  real, dimension(ilgm) :: alswgat !<
  real, dimension(ilgm) :: allwgat !<
  real, dimension(ilgm) :: sfctgat !<
  real, dimension(ilgm) :: sfcugat !<
  real, dimension(ilgm) :: sfcvgat !<
  real, dimension(ilgm) :: sfcqgat !<
  real, dimension(ilgm) :: sfchgat !<
  real, dimension(ilgm) :: fsgvgat !<
  real, dimension(ilgm) :: fsgngat !<
  real, dimension(ilgm) :: fsgggat !<
  real, dimension(ilgm) :: flgvgat !<
  real, dimension(ilgm) :: flgngat !<
  real, dimension(ilgm) :: flgggat !<
  real, dimension(ilgm) :: hfsvgat !<
  real, dimension(ilgm) :: hfsngat !<
  real, dimension(ilgm) :: hfsggat !<
  real, dimension(ilgm) :: hflvgat !<
  real, dimension(ilgm) :: hflngat !<
  real, dimension(ilgm) :: hflggat !<
  real, dimension(ilgm) :: hmfvgat !<
  real, dimension(ilgm) :: hmfngat !<
  real, dimension(ilgm) :: hfcvgat !<
  real, dimension(ilgm) :: hfcngat !<
  real, dimension(ilgm) :: pivfgat !<
  real, dimension(ilgm) :: pivlgat !<
  real, dimension(ilgm) :: pingat !<
  real, dimension(ilgm) :: piggat !<
  real, dimension(ilgm) :: qfggat !<
  real, dimension(ilgm) :: qfngat !<
  real, dimension(ilgm) :: qfvlgat !<
  real, dimension(ilgm) :: qfvfgat !<
  real, dimension(ilgm) :: rofgat !<
  real, dimension(ilgm) :: rofogat !<
  real, dimension(ilgm) :: rofsgat !<
  real, dimension(ilgm) :: rofbgat !<
  real, dimension(ilgm) :: trofgat !<
  real, dimension(ilgm) :: troogat !<
  real, dimension(ilgm) :: trosgat !<
  real, dimension(ilgm) :: trobgat !<
  real, dimension(ilgm) :: rofvgat !<
  real, dimension(ilgm) :: rofngat !<
  real, dimension(ilgm) :: rovggat !<
  real, dimension(ilgm) :: wtrvgat !<
  real, dimension(ilgm) :: wtrngat !<
  real, dimension(ilgm) :: wtrggat !<
  real, dimension(ilgm) :: drgat !<
  real, dimension(ilgm) :: wtabgat !<
  real, dimension(ilgm) :: ilmogat !<
  real, dimension(ilgm) :: uegat !<
  real, dimension(ilgm) :: hblgat !<
  real, dimension(ilgm) :: zngat !<
  real, dimension(ilgm) :: smltgat !<
  real, dimension(ilgm) :: ftemp !<
  real, dimension(ilgm) :: fvap !<
  real, dimension(ilgm) :: rib !<
  real, dimension(ilgm) :: fsggat !<
  real, dimension(ilgm) :: flggat !<
  real, dimension(ilgm) :: fsfgat !<
  real, dimension(ilgm) :: fsvgat !<
  real, dimension(ilgm) :: fsigat !<
  real, dimension(ilgm) :: fdlgat !<
  !
  real, dimension(ilgm,ignd)   :: hmfggat !<
  real, dimension(ilgm,ignd)   :: hfcggat !<
  real, dimension(ilgm,ignd)   :: qfvggat !<
  real, intent(inout), dimension(ilg,ignd)    :: hmfgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: hfcgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: qfvgrow !< Variable description\f$[units]\f$
  !
  integer, dimension(ilgm,6,50) :: itctgat !<
  !
  !     * arrays used for output and display purposes.
  !
  real, intent(inout), dimension(ilg,ignd)    :: wgfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: wglrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: dzgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: porgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ignd)    :: fcaprow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: rof3hrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pcpn3hrow !< Variable description\f$[units]\f$
  !
  !     * arrays used for other purposes in physics.
  !
  real, intent(inout), dimension(ilg,icanp1)  :: fcanrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,icanp1)  :: lnz0row !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: pcpnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pcpnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fvgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fvnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: skygrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: skynrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bsfrac !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smfrac !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vmodso !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vmodsbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ustarbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdml !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmnl !< Variable description\f$[units]\f$
  !
  !     * arrays defined to pass information between the three major
  !     * subsections of class ("CLASSA", "CLASST" and "CLASSW").
  !
  real, dimension(ilgm,ignd) :: tbarc !<
  real, dimension(ilgm,ignd) :: tbarg !<
  real, dimension(ilgm,ignd) :: tbarcs !<
  real, dimension(ilgm,ignd) :: tbargs !<
  real, dimension(ilgm,ignd) :: thliqc !<
  real, dimension(ilgm,ignd) :: thliqg !<
  real, dimension(ilgm,ignd) :: thicec !<
  real, dimension(ilgm,ignd) :: thiceg !<
  real, dimension(ilgm,ignd) :: froot !<
  real, dimension(ilgm,ignd) :: froots !<
  real, dimension(ilgm,ignd) :: hcpc !<
  real, dimension(ilgm,ignd) :: hcpg !<
  real, dimension(ilgm,ignd) :: tctopc !<
  real, dimension(ilgm,ignd) :: tcbotc !<
  real, dimension(ilgm,ignd) :: tctopg !<
  real, dimension(ilgm,ignd) :: tcbotg !<

  real, dimension(ilgm) :: fc !<
  real, dimension(ilgm) :: fg !<
  real, dimension(ilgm) :: fcs !<
  real, dimension(ilgm) :: fgs !<
  real, dimension(ilgm) :: rbcoef !<
  real, dimension(ilgm) :: fsvf !<
  real, dimension(ilgm) :: fsvfs !<
  real, dimension(ilgm) :: alvscn !<
  real, dimension(ilgm) :: alircn !<
  real, dimension(ilgm) :: alvsg !<
  real, dimension(ilgm) :: alirg !<
  real, dimension(ilgm) :: alvscs !<
  real, dimension(ilgm) :: alircs !<
  real, dimension(ilgm) :: alvssn !<
  real, dimension(ilgm) :: alirsn !<
  real, dimension(ilgm) :: alvsgc !<
  real, dimension(ilgm) :: alirgc !<
  real, dimension(ilgm) :: alvssc !<
  real, dimension(ilgm) :: alirsc !<
  real, dimension(ilgm) :: trvscn !<
  real, dimension(ilgm) :: trircn !<
  real, dimension(ilgm) :: trvscs !<
  real, dimension(ilgm) :: trircs !<
  real, dimension(ilgm) :: rc !<
  real, dimension(ilgm) :: rcs !<
  real, dimension(ilgm) :: frainc !<
  real, dimension(ilgm) :: fsnowc !<
  real, dimension(ilgm) :: fraics !<
  real, dimension(ilgm) :: fsnocs !<
  real, dimension(ilgm) :: qlwavg !<
  real, dimension(ilgm) :: cmassc !<
  real, dimension(ilgm) :: cmascs !<
  real, dimension(ilgm) :: disp !<
  real, dimension(ilgm) :: disps !<
  real, dimension(ilgm) :: zomlnc !<
  real, dimension(ilgm) :: zoelnc !<
  real, dimension(ilgm) :: zomlng !<
  real, dimension(ilgm) :: zoelng !<
  real, dimension(ilgm) :: zomlcs !<
  real, dimension(ilgm) :: zoelcs !<
  real, dimension(ilgm) :: zomlns !<
  real, dimension(ilgm) :: zoelns !<
  real, dimension(ilgm) :: trsnowc !<
  real, dimension(ilgm) :: chcap !<
  real, dimension(ilgm) :: chcaps !<
  real, dimension(ilgm) :: gzeroc !<
  real, dimension(ilgm) :: gzerog !<
  real, dimension(ilgm) :: gzrocs !<
  real, dimension(ilgm) :: gzrogs !<
  real, dimension(ilgm) :: g12c !<
  real, dimension(ilgm) :: g12g !<
  real, dimension(ilgm) :: g12cs !<
  real, dimension(ilgm) :: g12gs !<
  real, dimension(ilgm) :: g23c !<
  real, dimension(ilgm) :: g23g !<
  real, dimension(ilgm) :: g23cs !<
  real, dimension(ilgm) :: g23gs !<
  real, dimension(ilgm) :: qfrezc !<
  real, dimension(ilgm) :: qfrezg !<
  real, dimension(ilgm) :: qmeltc !<
  real, dimension(ilgm) :: qmeltg !<
  real, dimension(ilgm) :: evapc !<
  real, dimension(ilgm) :: evapcg !<
  real, dimension(ilgm) :: evapg !<
  real, dimension(ilgm) :: evapcs !<
  real, dimension(ilgm) :: evpcsg !<
  real, dimension(ilgm) :: evapgs !<
  real, dimension(ilgm) :: tcano !<
  real, dimension(ilgm) :: tcans !<
  real, dimension(ilgm) :: raican !<
  real, dimension(ilgm) :: snocan !<
  real, dimension(ilgm) :: raicns !<
  real, dimension(ilgm) :: snocns !<
  real, dimension(ilgm) :: cwlcap !<
  real, dimension(ilgm) :: cwfcap !<
  real, dimension(ilgm) :: cwlcps !<
  real, dimension(ilgm) :: cwfcps !<
  real, dimension(ilgm) :: tsnocs !<
  real, dimension(ilgm) :: tsnogs !<
  real, dimension(ilgm) :: rhoscs !<
  real, dimension(ilgm) :: rhosgs !<
  real, dimension(ilgm) :: wsnocs !<
  real, dimension(ilgm) :: wsnogs !<
  real, dimension(ilgm) :: tpondc !<
  real, dimension(ilgm) :: tpondg !<
  real, dimension(ilgm) :: tpndcs !<
  real, dimension(ilgm) :: tpndgs !<
  real, dimension(ilgm) :: zplmcs !<
  real, dimension(ilgm) :: zplmgs !<
  real, dimension(ilgm) :: zplimc !<
  real, dimension(ilgm) :: zplimg !<
  !
  real, dimension(ilgm,nbs) :: altg !<
  real, dimension(ilgm,nbs) :: alsno !<
  real, dimension(ilgm,nbs) :: trsnowg !<
  !
  !     * diagnostic arrays used for checking energy and water
  !     * balances.
  !
  real, dimension(ilgm) :: ctvstp !<
  real, dimension(ilgm) :: ctsstp !<
  real, dimension(ilgm) :: ct1stp !<
  real, dimension(ilgm) :: ct2stp !<
  real, dimension(ilgm) :: ct3stp !<
  real, dimension(ilgm) :: wtvstp !<
  real, dimension(ilgm) :: wtsstp !<
  real, dimension(ilgm) :: wtgstp !<
  !===========================================================================
  !     * internal arrays to support 4-band solar for land surface.
  !
  real, dimension(ilg,nbs) :: lfsdbrol !<
  real, dimension(ilg,nbs) :: lfsfbrol !<
  real, dimension(ilg,nbs) :: lfssbrol !<
  real, dimension(ilg,nbs) :: lcsdbrol !<
  real, dimension(ilg,nbs) :: lcsfbrol !<
  real, dimension(ilg,im,nbs) :: lfsdbrot !<
  real, dimension(ilg,im,nbs) :: lfsfbrot !<
  real, dimension(ilg,im,nbs) :: lfssbrot !<
  real, dimension(ilg,im,nbs) :: lcsdbrot !<
  real, dimension(ilg,im,nbs) :: lcsfbrot !<
  !=============================================================================
  !     * ctem variables (dimensioned even if not used).
  !
  real, intent(in), dimension(ilg,ntld,ican,ignd) :: rmatcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem,ignd) :: rtctmrot !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ntld,icanp1) :: cfcanrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,icanp1) :: calvcrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntld,icanp1) :: calicrot !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ntld,ican) :: ailcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: paicrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: slaicrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: zolncrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ican) :: cmascrot !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ntld,ictem) :: fcancrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: todfcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: ailcgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: slairot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: co2cg1rot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: co2cg2rot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: co2cs1rot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: co2cs2rot !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ntld) :: cfluxcsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: cfluxcgrot !< Variable description\f$[units]\f$
  !
  !     * input fields to main ctem routine from average over
  !     * coupling period of previous coupling cycle.
  !
  real, intent(in), dimension(ilg,ntld,ignd) :: tbarrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: tbarcrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: tbarcsrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: tbargrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: tbargsrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thliqcrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thliqgrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ignd) :: thicecrtl !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld,ictem) :: ancsrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: ancgrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: rmlcsrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: rmlcgrtl !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld) :: tartl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: fsnowrtl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: tcanortl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: tcansrtl !< Variable description\f$[units]\f$
  !
  !     * input/output fields from main ctem routine.
  !
  real, intent(in), dimension(ilg,ntld,ictemp1) :: soilcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictemp1) :: litrcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: rootcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: stemcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: gleafcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: bleafcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: fallhrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: posphrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: leafsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: growtrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: lastrrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: lastsrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: thisylrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: stemhrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: roothrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,2) :: tempcrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: rootdrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: ailcbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: bmasvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: veghrot !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntld) :: cvegrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: cdebrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: chumrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld) :: fcolrot !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: cvegrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdebrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: chumrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: clairow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnprow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnerow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfgprow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnbrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cffvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cffdrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfldrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cbrnrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfhtrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cflfrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrdrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvglrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvgsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cvgrrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnlrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfnrrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ch4hrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ch4nrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wfrarow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cw1drow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cw2drow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcolrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: cfgprol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrvrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrhrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cfrdrol !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ictem) :: curfrow !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg) :: brfrrow !< baresoilFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3crrow !< cropFracC3\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4crrow !< cropFracC4\f$[units]\f$
  real, intent(inout), dimension(ilg) :: crpfrow !< cropFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3grrow !< grassFracC3\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4grrow !< grassFracC4\f$[units]\f$
  real, intent(inout), dimension(ilg) :: grsfrow !< grassFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bdtfrow !< treeFracBdlDcd\f$[units]\f$
  real, intent(inout), dimension(ilg) :: betfrow !< treeFracBdlEvg\f$[units]\f$
  integer, intent(inout), dimension(ilg) :: ndtfrow !< treeFracNdlDcd\f$[units]\f$
  integer, intent(inout), dimension(ilg) :: netfrow !< treeFracNdlEvg\f$[units]\f$
  real, intent(inout), dimension(ilg) :: treerow !< treeFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vegfrow !< vegFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c3pfrow !< c3PftFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: c4pfrow !< c4PftFrac\f$[units]\f$
  real, intent(inout), dimension(ilg) :: clndrow !< cLand\f$[units]\f$

  !
  real, intent(in), dimension(ilg) :: wetfrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: wetsrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: lghtrow !< Variable description\f$[units]\f$
  !
  !     * ctem pft fractions.
  !
  real, intent(in), dimension(ilg,ntld,ictem) :: prefrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntld,ictem) :: newfrot !< Variable description\f$[units]\f$
  !
  integer, intent(in)    :: ictemmod !< Variable description\f$[units]\f$
  integer :: spinfast !<
  integer :: phtsynon !<
  integer :: dynvegon !<
  integer :: lnduseon !<
  real :: ctmdeltat !<
  logical :: dofire !<
  logical :: balcheck
  real :: gcmin !<
  real :: gcmax !<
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
#if defined (agcm_ctem)
!
!     * ctem gathered fields (exist only if running ctem).
!
real, dimension(ilgm,ican,ignd) :: rmatcgat !<
real, dimension(ilgm,ictem,ignd) :: rtctmgat !<

real :: cfcangat(ilgm,ican) !<
real :: calvcgat(ilgm,ican) !<
real :: calicgat(ilgm,ican) !<

real :: ailcgat (ilgm,ican) !<
real :: paicgat (ilgm,ican) !<
real :: slaicgat(ilgm,ican) !<
real :: zolncgat(ilgm,ican) !<
real :: cmascgat(ilgm,ican) !<

real :: fcancgat (ilgm,ictem) !<
real :: todfcgat (ilgm,ictem) !<
real :: ailcggat (ilgm,ictem) !<
real :: slaigat  (ilgm,ictem) !<
real :: co2cg1gat(ilgm,ictem) !<
real :: co2cg2gat(ilgm,ictem) !<
real :: co2cs1gat(ilgm,ictem) !<
real :: co2cs2gat(ilgm,ictem) !<

real :: cfluxcsgat(ilgm) !<
real :: cfluxcggat(ilgm) !<
!
!     * input fields to main ctem routine from average over
!     * coupling period of previous coupling cycle.
!
real :: tbargtl  (ilgm,ignd) !<
real :: tbarcgtl (ilgm,ignd) !<
real :: tbarcsgtl(ilgm,ignd) !<
real :: tbarggtl (ilgm,ignd) !<
real :: tbargsgtl(ilgm,ignd) !<
real :: thliqcgtl(ilgm,ignd) !<
real :: thliqggtl(ilgm,ignd) !<
real :: thicecgtl(ilgm,ignd) !<
!
real :: ancsgtl  (ilgm,ictem) !<
real :: ancggtl  (ilgm,ictem) !<
real :: rmlcsgtl (ilgm,ictem) !<
real :: rmlcggtl (ilgm,ictem) !<
!
real :: tagtl    (ilgm) !<
real :: fsnowgtl (ilgm) !<
real :: tcanogtl (ilgm) !<
real :: tcansgtl (ilgm) !<
!
!     * input/output fields from main ctem routine.
!
real    :: soilcgat (ilgm,ictemp1) !<
real    :: litrcgat (ilgm,ictemp1) !<
real    :: rootcgat (ilgm,ictem) !<
real    :: stemcgat (ilgm,ictem) !<
real    :: gleafcgat(ilgm,ictem) !<
real    :: bleafcgat(ilgm,ictem) !<
real    :: fallhgat (ilgm,ictem) !<
real    :: growtgat (ilgm,ictem) !<
real    :: lastrgat (ilgm,ictem) !<
real    :: lastsgat (ilgm,ictem) !<
real    :: thisylgat(ilgm,ictem) !<
real    :: stemhgat (ilgm,ictem) !<
real    :: roothgat (ilgm,ictem) !<
real    :: rootdgat (ilgm,ictem) !<
real    :: ailcbgat (ilgm,ictem) !<
real    :: bmasvgat (ilgm,ictem) !<
real    :: veghgat  (ilgm,ictem) !<

integer :: posphgat (ilgm,ictem) !<
integer :: leafsgat (ilgm,ictem) !<
integer :: tempcgat (ilgm,2) !<
!
real :: cveggat(ilgm) !<
real :: cdebgat(ilgm) !<
real :: chumgat(ilgm) !<
real :: claigat(ilgm) !<
real :: cfnpgat(ilgm) !<
real :: cfnegat(ilgm) !<
real :: cfrvgat(ilgm) !<
real :: cfgpgat(ilgm) !<
real :: cfnbgat(ilgm) !<
real :: cffvgat(ilgm) !<
real :: cffdgat(ilgm) !<
real :: cflvgat(ilgm) !<
real :: cfldgat(ilgm) !<
real :: cflhgat(ilgm) !<
real :: cbrngat(ilgm) !<
real :: cfrhgat(ilgm) !<
real :: cfhtgat(ilgm) !<
real :: cflfgat(ilgm) !<
real :: cfrdgat(ilgm) !<
real :: cfrggat(ilgm) !<
real :: cfrmgat(ilgm) !<
real :: cvglgat(ilgm) !<
real :: cvgsgat(ilgm) !<
real :: cvgrgat(ilgm) !<
real :: cfnlgat(ilgm) !<
real :: cfnsgat(ilgm) !<
real :: cfnrgat(ilgm) !<
real :: ch4hgat(ilgm) !<
real :: ch4ngat(ilgm) !<
real :: wfragat(ilgm) !<
real :: cw1dgat(ilgm) !<
real :: cw2dgat(ilgm) !<
real :: fcolgat(ilgm) !<
real :: areagat(ilgm) !<
!
real :: wetfgat(ilgm) !<
real :: wetsgat(ilgm) !<
real :: lghtgat(ilgm) !<
!
!     * ctem pft fractions.
!
real :: prefgat (ilgm,ictem) !<
real :: newfgat (ilgm,ictem) !<
!
!     * internal work fields for main ctem subroutine.
!
real :: pfcancmx(ilgm,ictem) !<
real :: nfcancmx(ilgm,ictem) !<
real :: tltrleaf(ilgm,ictem) !<
real :: tltrroot(ilgm,ictem) !<
real :: tltrstem(ilgm,ictem) !<
real :: leaflitr(ilgm,ictem) !<
real :: roottemp(ilgm,ictem) !<

real :: rml     (ilgm) !<
real :: rmr     (ilgm) !<
real :: rms     (ilgm) !<
real :: probfire(ilgm) !<
real :: hetrores(ilgm) !<
real :: soilresp(ilgm) !<
!
!     * internal work fields for accumulating diurnal-average
!     * fields to be used at next timestep for class.
!
real :: ancggat (ilgm,ictem) !<
real :: ancsgat (ilgm,ictem) !<
real :: rmlcggat(ilgm,ictem) !<
real :: rmlcsgat(ilgm,ictem) !<
!
!     * other internal work fields for ctem.
!
real :: xdiffus(ilgm) !<
real :: fracsum(ilgm) !<
real :: popdin(ilgm) !<
!
!     * internal work arrays for ctem passed between classa and classt.
!
real :: ailcgsgat(ilgm,ictem) !<
real :: fcancggat(ilgm,ictem) !<
real :: fcancsgat(ilgm,ictem) !<
#endif
  !===========================================================
  !     * lake input fields:
  !
  real, intent(in), dimension(ilg)  :: hlakrow !<
  real, intent(in), dimension(ilg)  :: llakrow !<
  real, intent(in), dimension(ilg)  :: blakrow !<
  real, dimension(ilgm) :: hlakgat !<
  real, dimension(ilgm) :: llakgat !<
  real, dimension(ilgm) :: blakgat !<
  !
  !     * lake i/o fields:
  !
  real, intent(in), dimension(ilg)     :: lrimrow !<
  real, intent(in), dimension(ilg)     :: lrinrow !<
  real, intent(inout), dimension(ilg)     :: luimrow !<
  real, intent(inout), dimension(ilg)     :: luinrow !<
  real, intent(in), dimension(ilg)     :: ldmxrow !<
  real, intent(in), dimension(ilg)     :: lzicrow !<
  !
  real, dimension(ilgm)    :: lrimgat !<
  real, dimension(ilgm)    :: lringat !<
  real, dimension(ilgm)    :: luimgat !<
  real, dimension(ilgm)    :: luingat !<
  real, dimension(ilgm)    :: ldmxgat !<
  real, dimension(ilgm)    :: lzicgat !<
#if defined (cslm)
!
real, intent(in), dimension(ilg)     :: delurow !<
real, intent(in), dimension(ilg)     :: dtmprow !<
real, intent(in), dimension(ilg)     :: expwrow !<
real, intent(in), dimension(ilg)     :: gredrow !<
real, intent(in), dimension(ilg)     :: rhomrow !<
real, intent(in), dimension(ilg)     :: t0lkrow !<
real, intent(in), dimension(ilg)     :: tkelrow !<
real, intent(in), dimension(ilg)     :: nlklrow !<
real, intent(in), dimension(ilg,nlklm) :: tlakrow !<

real, dimension(ilgm)    :: delugat !<
real, dimension(ilgm)    :: dtmpgat !<
real, dimension(ilgm)    :: expwgat !<
real, dimension(ilgm)    :: gredgat !<
real, dimension(ilgm)    :: rhomgat !<
real, dimension(ilgm)    :: t0lkgat !<
real, dimension(ilgm)    :: tkelgat !<
real, dimension(ilgm,nlklm) :: tlakgat !<
integer, dimension(ilgm) :: nlklgat !<
!
real, intent(inout), dimension(ilg)     :: flglrow !<
real, intent(inout), dimension(ilg)     :: fnlrow !<
real, intent(inout), dimension(ilg)     :: fsglrow !<
real, intent(inout), dimension(ilg)     :: hfclrow !<
real, intent(inout), dimension(ilg)     :: hfllrow !<
real, intent(inout), dimension(ilg)     :: hfslrow !<
real, intent(inout), dimension(ilg)     :: hmflrow !<
real, intent(inout), dimension(ilg)     :: pilrow !<
real, intent(inout), dimension(ilg)     :: qflrow !<
#endif
#if defined (flake)
real, intent(in), dimension(ilg)     :: lticrow !<
real, intent(in), dimension(ilg)     :: ltsnrow !<
real, intent(in), dimension(ilg)     :: ltavrow !<
real, intent(in), dimension(ilg)     :: lshprow !<
real, intent(in), dimension(ilg)     :: ltmxrow !<
real, intent(in), dimension(ilg)     :: ltwbrow !<
real, intent(in), dimension(ilg)     :: lzsnrow !<

real, dimension(ilgm)    :: lticgat !<
real, dimension(ilgm)    :: ltsngat !<
real, dimension(ilgm)    :: ltavgat !<
real, dimension(ilgm)    :: lshpgat !<
real, dimension(ilgm)    :: ltmxgat !<
real, dimension(ilgm)    :: ltwbgat !<
real, dimension(ilgm)    :: lzsngat !<
#endif
  !=========================================================================
  !     * arrays used solely for the ocean routines.
  !
  !     input:
  !
  real, dimension(ilg,im) :: gcrot !<
  real, intent(inout), dimension(ilg,im) :: fsdrot !<
  real, intent(inout), dimension(ilg,im) :: csdrot !<
  real, intent(inout), dimension(ilg,im) :: csfrot !<
  real, intent(in), dimension(ilg) :: fsdrol !<
  real, intent(in), dimension(ilg) :: csdrol !<
  real, intent(in), dimension(ilg) :: csfrol !<
  real, intent(inout), dimension(ilg) :: gtarow !<
  real, intent(inout), dimension(ilg) :: hsearol !<

  integer, intent(in), dimension(ilg) :: ilsl !<
  integer, intent(in), dimension(ilg) :: jl !<
  !
  !     input/output:
  !
  real, intent(inout), dimension(ilg) :: sicrow !<
  real, intent(in), dimension(ilg) :: sicnrow !<
  !
  !     internal:
  !
  real, dimension(ilgm) :: slimgat !<
  real, dimension(ilgm) :: gtagat !<
  real, dimension(ilgm) :: sicgat !<
  real, dimension(ilgm) :: raingat !<
  real, dimension(ilgm) :: snowgat !<
  real, dimension(ilgm) :: vmodsogat !<
  real, dimension(ilgm) :: wcapgat !<
#if defined (cslm)
!
!     * internal work arrays for cslm routine "CLASSL":
!
real :: sniceh(ilgm) !<
real :: roficeh(ilgm) !<
real :: g0slgat(ilgm) !<
real :: tsed(ilgm) !<
!
!     * class common block for cslm.
!
      common /lakecon/ tkecn,tkecf,tkece,tkecs,hdpthmin, &
                  tkemin,delmax,delmin,emsw,delzlk,delskin, &
                  dhmax,tkecl,dumax
!
!     * define lake parameters.
!
      data   emsw,    dhmax,   dumax &
 /      0.97,    2.0,     0.1  /

      data   tkecn,   tkecf,   tkece,   tkecs,   tkecl &
 /      1.33,    0.25,    1.15,    0.20,    0.2350 /

      data   hdpthmin, tkemin, delmax, delmin, delzlk, delskin &
 /      0.5,      1.0e-12, 5.0,   0.5,    0.5,    0.050  /
#endif
  !======================================================================
  !     * common blocks used in class:
  !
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
  real            :: hcpw !<
  real            :: hcpice !<
  real            :: hcpsol !<
  real            :: hcpom !<
  real            :: hcpsnd !<
  real            :: hcpcly !<
  real            :: sphw !<
  real            :: sphice !<
  real            :: sphveg !<
  real            :: sphair !<
  real            :: rhow !<
  real            :: rhoice !<
  real            :: tcglac !<
  real            :: clhmlt !<
  real            :: clhvap !<
  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                  rgoasq, cpres,  rgasv,  cpresv
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt
  common /param3/ csno,   cpack, gtfsw, rkhi, sbc,  snomax
  common /param5/ coni,deni,sicmin,dfsic,conf
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  !
  !     * tile arrays in namelists passed in/out through common blocks.
  !
  integer :: iltnam !<
  integer :: iktnam !<
  integer :: iwtnam !<
  common /iltile/ iltnam (ntld)
  common /iktile/ iktnam (ntlkd)
  common /iwtile/ iwtnam (ntwt)
  !
  !     * common blocks to hold index of water/ice tiles.
  !
  common /istind  / iulak, irlwt, irlic, iowat, iosic
  !
#if defined (agcm_ctem)
#include "ctem_time.h"
#endif
  !
#if defined (pla)
real, parameter :: zsnmin=5.e-2 !<
real, parameter :: zsnmax1=20.e-2 !<
real, parameter :: zsnmax2=25.e-2 !<
#else
real, parameter :: zsnmin=5.e-2 !<
real, parameter :: zsnmax1=10.e-2 !<
real, parameter :: zsnmax2=25.e-2 !<
#endif

  ! define parameters for "climatological" snow grain size.  use 2 values,
  ! one for sea-ice (based on discussion with josh king, eccc) and one
  ! for all other land types.  pass them into the snow grain growth routines.

  real, parameter :: reff0_land = 5.452563e-5 ! ssa = 60 m^2/kg
  real, parameter :: reff0_sea  = 1.090513e-4 ! ssa = 30 m^2/kg

  !
  !     * additional control switches. "IDISP" controls whether a canopy
  !     * displacement height is used in determining surface roughness
  !     * (idisp=1) or not (idisp=0), while "ILW" controls whether
  !     * "FDLROL" contains just the downward l/w radiation (ilw=1), as
  !     * is case for the gcm, or the net l/w radiation (ilw=2), as might
  !     * be the case for some datasets which drive stand-alone versions
  !     * of the class subroutines.
  !
  data ilw,idisp /1,0/
  !
  !     * the following switches select different run options.
  !
  !     * if izref=1, the bottom of the atmospheric model is taken
  !     * to lie at the ground surface.
  !     * if izref=2, the bottom of the atmospheric model is taken
  !     * to lie at the local roughness height.
  !
  !     * if islfd=0, drcoef is called for surface stability corrections
  !     * and the original gcm set of screen-level diagnostic calculations
  !     * is done.
  !     * if islfd=1, drcoef is called for surface stability corrections
  !     * and sldiag is called for screen-level diagnostic calculations.
  !     * if islfd=2, flxsurfz is called for surface stability corrections
  !     * and diasurf is called for screen-level diagnostic calculations.
  !
  !     * if ipcp=1, the rainfall-snowfall cutoff is taken to lie at 0 c.
  !     * if ipcp=2, a linear partitioning of precipitation betweeen
  !     * rainfall and snowfall is done between 0 c and 2 c.
  !     * if ipcp=3, rainfall and snowfall are partitioned according to
  !     * a polynomial curve between o c and 6 c.
  !     * if ipcp=4, rainfall and snowfall are taken from the respective
  !     * input fields {rprerow,sprerow} passed from the physics.
  !
  !     * itc, itcg and itg are switches to choose the iteration scheme to
  !     * be used in calculating the canopy or ground surface temperature
  !     * respectively.  if the switch is set to 1, a bisection method is
  !     * used; if to 2, the newton-raphson method is used.
  !     * these are made consistent with the choice of isfld, since
  !     * for now (subject to change by diana later) each of the two
  !     * surface flux layer schemes only support one of the iteration
  !     * methods.
  !
  !     * if iwf=0, only overland flow and baseflow are modelled, and
  !     * the ground surface slope is not modelled.
  !     * if iwf=n (0<n<4), the watflood calculations of overland flow
  !     * and interflow are performed; interflow is drawn from the top
  !     * n soil layers.
  !
  !     * if ipai, ihgt, ialc, ials and ialg are zero, the values of
  !     * plant area index, vegetation height, canopy albedo, snow albedo
  !     * and soil albedo respectively calculated by class are used.
  !     * if any of these switches is set to 1, the value of the
  !     * corresponding parameter calculated by class is overridden by
  !     * a user-supplied input value.
  !     * these are useful mainly for specialized stand-alone class runs.
  !     * normally, they should be set to 0.
  !
  data izref /2/
  data islfd /0/
  data ipcp  /4/
  data iwf   /0/
  !
  data ipai,ihgt,ialc,ials,ialg  /0,0,0,0,0/
  !

  data rsmnrot /ilgl*200.0, ilgl*125.0, ilgl* 85.0, ilgl*100.0/
  data qa50rot /ilgl* 30.0, ilgl* 40.0, ilgl* 30.0, ilgl* 30.0/
  data vpdarot /ilgl* 0.65, ilgl* 0.50, ilgl* 0.50, ilgl* 0.50/
  data vpdbrot /ilgl* 1.05, ilgl* 0.60, ilgl* 1.00, ilgl* 1.00/
  data psgarot /ilglc*100.0/
  data psgbrot /ilglc*  5.0/
  data paidrot /ilglc*  1.0/
  data hgtdrot /ilglc*  1.0/
  data acvdrot /ilglc*  1.0/
  data acidrot /ilglc*  1.0/
  !
  data xslprot /ilgl*   1.0/
  data grkfrot /ilgl*   1.0/
  data wfsfrot /ilgl*   1.0/
  data wfcirot /ilgl*   1.0/
  data agvdrot /ilgl*   1.0/
  data agidrot /ilgl*   1.0/
  data zplgrot /ilgl*   1.0/
  data zplsrot /ilgl*   1.0/
  !
  data asvdrot /ilgim*  1.0/
  data asidrot /ilgim*  1.0/

  balcheck = .false.
  !=======================================================================
  !     * zero out fields corresponding to rot variables which are used
  !     * over both land and water.
  !
  snorow=0.  ; gtrow=0.   ; anrow=0.   ; tnrow=0.   ; rhonrow=0.
  refrow=0.  ; bcsnrow=0.  ; emisrow=0.
  !
  !     * zero out sampled variables which are averaging over all tiles.
  !     * note !: this is only to be done for fields not accumulated
  !     *        over saverad or other saving intervals, since
  !     *        these are zeroed out after saving !
  !
  cdhrow=0.  ; cdmrow=0.  ; hfsrol=0.  ; tfxrow=0.  ; qfsrol=0.
  qfxrow=0.  ; hflrol=0.  ; efrow=0.   ; qgrow=0.
  sfctrow=0. ; sfcurow=0. ; sfcvrow=0. ; sfcqrow=0. ; sfchrow=0.
  znrol=0.   ; smltrol=0. ; gtrowl=0.  ; snorowl=0.
  fnrol=0.   ; salbrol=0. ; csalrol=0. ; hmfnrol=0.
  !
  !     * initialize work arrays only calculated over non-land.
  !
  cdmnl=0.
  !-----------------------------------------------------------------------
  !     * abort if ipcp/=4 (new standard).
  !
  if (ipcp/=4)                call xit('SFCPROC2',-1)
  !----------------------------------------------------------------------
  !     * set blending, anemometer, and screen level heights.
  !
  zbldrow = 100.0
  zdmrow  = 10.0
  zdhrow  = 2.0
  !
  !     * general calculations useful over both land and water.
  !
  call classi(vpdrow,tadprow,padrrow,rhoarow,rhsirow, &
                  rpcprow,trpcrow,spcprow,tspcrow,tarow,qarow, &
                  prerow,rprerow,sprerow,presrow, &
                  ipcp,ilg,il1,il2)
  !
  !     * accumulate the snowfall rate. use partitioned snowfall
  !     * rate from classi.
  !
  do i=il1,il2
    pcpnrow(i)  = pcpnrow(i)   + spcprow(i)*rhsirow(i) * saverad
    pcpn3hrow(i)= pcpn3hrow(i) + spcprow(i)*rhsirow(i) * save3hr
    pcpnrol(i)  = spcprow(i)*rhsirow(i)
  end do
#if defined isnoalb
      ISNOALB = 1 ! use new snow albedo parameterization
#else
      ISNOALB = 0 ! use snow albedo parameterization from class 3.6
#endif

  do ib = 1,nbs
    do i = il1,il2
      lfsdbrol(i,ib) = 0.
      lfsfbrol(i,ib) = 0.
      lcsdbrol(i,ib) = 0.
      lcsfbrol(i,ib) = 0.
      lfssbrol(i,ib) = 0.
    end do
  end do
  !
  if (ISNOALB == 0) then
    ! put the total flux into the band mean arrays
    do m = 1,im
      do ib = 1,nbs
        do i = il1,il2
          !
          !              * ensure positive definite.
          !
          fsdrot(i,m) = max(fsdrot(i,m),0.)
          fsfrot(i,m) = max(fsfrot(i,m),0.)
          csdrot(i,m) = max(csdrot(i,m),0.)
          csfrot(i,m) = max(csfrot(i,m),0.)
          fsvrot(i,m) = max(fsvrot(i,m),0.)
          fsirot(i,m) = max(fsirot(i,m),0.)
          !
          lfsdbrot(i,m,ib)    = fsdrot(i,m)
          lfsfbrot(i,m,ib)    = fsfrot(i,m)
          lcsdbrot(i,m,ib)    = csdrot(i,m)
          lcsfbrot(i,m,ib)    = csfrot(i,m)
          if (ib == 1) then
            lfssbrot(i,m,ib) = fsvrot(i,m)
          else
            lfssbrot(i,m,ib) = fsirot(i,m)
          end if
        end do ! i
      end do ! ib
    end do ! m
  else if (ISNOALB == 1) then
    ! use the band-by-band results
    do ib = 1,nbs
      do m = 1,im
        do i = il1,il2
          lfsdbrot(i,m,ib) = fsdbrot(i,m,ib)
          lfsfbrot(i,m,ib) = fsfbrot(i,m,ib)
          lcsdbrot(i,m,ib) = csdbrot(i,m,ib)
          lcsfbrot(i,m,ib) = csfbrot(i,m,ib)
          lfssbrot(i,m,ib) = fssbrot(i,m,ib)
          if (fsfbrot(i,m,ib) < 0.0 &
              .or. csfbrot(i,m,ib) < 0.0) then
            write(6,*) i,ib,fsdbrot(i,m,ib),fsfbrot(i,m,ib), &
                             csdbrot(i,m,ib),csfbrot(i,m,ib)
            call xit('SFCPROC2',-2)
          end if
        end do ! i
      end do ! ib
    end do ! m
  end if
  !
  do ib = 1,nbs
    do i = il1,il2
      do m = 1,im
        lfsdbrol(i,ib) = lfsdbrol(i,ib) + &
                         farerot(i,m)*lfsdbrot(i,m,ib)
        lfsfbrol(i,ib) = lfsfbrol(i,ib) + &
                         farerot(i,m)*lfsfbrot(i,m,ib)
        lcsdbrol(i,ib) = lcsdbrol(i,ib) + &
                         farerot(i,m)*lcsdbrot(i,m,ib)
        lcsfbrol(i,ib) = lcsfbrol(i,ib) + &
                         farerot(i,m)*lcsfbrot(i,m,ib)
        lfssbrol(i,ib) = lfssbrol(i,ib) + &
                         farerot(i,m)*lfssbrot(i,m,ib)
      end do
    end do
  end do
  !-----------------------------------------------------------------------
  !       * reset gtrot over seaice if ice has formed.
  !       * set gtrot to gtfsw over "LEADS".
  !       * redefine farerot to account for possibly changed sicnrow.
  !       * define local gcrot.
  !
  do i=il1,il2
    if (sicnrow(i)>sicn_crt .and. sicrow(i)==0.) then
      print *, '0inconsistent sea-ice: i,sicnrow,sicrow = ', &
                  i,sicnrow(i),sicrow(i)
    end if
    !
    if (flndrow(i)==0.) then
      do n=1,ntld
        farerot(i,n)=0.
        gcrot  (i,n)=-999.
        gtrot  (i,n)=0.
        snorot (i,n)=0.
      end do
    end if
    !
    if (fwatrow(i)==0.) then
      farerot(i,iowat)=0.
      farerot(i,iosic)=0.
      gcrot (i,iowat)=-999.
      gcrot (i,iosic)=-999.
      gtrot (i,iowat)=0.
      gtrot (i,iosic)=0.
      snorot(i,iowat)=0.
      snorot(i,iosic)=0.
    else
      !
      if (sicnrow(i)==1.) then
        farerot(i,iowat)=0.
        farerot(i,iosic)=fwatrow(i)
        gcrot(i,iowat)=-999.
        gcrot(i,iosic)=1.
        gtrot(i,iowat)=gtfsw
      else if (sicnrow(i)<1. .and. sicnrow(i)>sicn_crt) then
        farerot(i,iowat)=(1.-sicnrow(i))*fwatrow(i)
        farerot(i,iosic)=sicnrow(i)*fwatrow(i)
        gcrot(i,iowat)=0.
        gcrot(i,iosic)=1.
      else
        farerot(i,iowat)=fwatrow(i)
        farerot(i,iosic)=0.
        gcrot(i,iowat)=0.
        gcrot(i,iosic)=-999.
        gtrot(i,iosic)=gtfsw
        !
        !             * set snow-related "ROT" fields to zero.
        !
        snorot (i,iosic)=0.
        bcsnrot(i,iosic)=0.
        anrot  (i,iosic)=0.
        tnrot  (i,iosic)=0.
        rhonrot(i,iosic)=0.
        refrot (i,iosic)=0.
        !
        !             * zero albedo and emissivity "ROT" fields.
        !
        emisrot(i,iosic)   = 0.0
        salbrot(i,iosic,:) = 0.0
        csalrot(i,iosic,:) = 0.0
      end if
    end if
    !
    !         * ensure seaice mass exists when there is a sea-ice fraction.
    !         * this might have come about due to inconsistent interpolation
    !         * of boundary-layer forcing, for sicn less than the old
    !         * minimum value of 0.15.
    !
    if (sicnrow(i)>0. .and. sicrow(i)==0.) then
      if (sicnrow(i)>0.15) then
        call xit('SFCPROC2',-3)
      else
        sicrow(i)=300.*sicnrow(i)
      end if
    end if
    !
    if (farerot(i,iowat)<0. .or. farerot(i,iowat)>1.) then
      print *, '0N,I,FWAT,SICN,FARE = ',n,i,fwatrow(i), &
                  sicnrow(i),farerot(i,iowat)
      call xit('SFCPROC2',-4)
    end if
    !
    if (farerot(i,iosic)<0. .or. farerot(i,iosic)>1.) then
      print *, '0N,I,FWAT,SICN,FARE = ',n,i,fwatrow(i), &
                  sicnrow(i),farerot(i,iosic)
      call xit('SFCPROC2',-5)
    end if
  end do
  !
  !***********************************************************************
  !     * land component.
  !***********************************************************************
  !     * initialize sampled variables prior to averaging.
  !     * note !: this is only to be done for fields not accumulated
  !     *        over saverad or other saving intervals, since
  !     *        these are zeroed out after saving !
  !
  wtabrow=0. ; ilmorow=0. ; hblrow=0.  ; uerow=0.
  tgrow=0.   ; zpndrow=0. ; tbasrow=0.
  tvrow=0.   ; wvlrow=0.  ; wvfrow=0.
  ttrow=0.   ; mvrow=0.   ; wsnorow=0.
  wgfrow=0.  ; wglrow=0.  ; dzgrow=0.  ; porgrow=0.  ; fcaprow=0.
  bsfrac=0.  ; smfrac=0.  ; gtrowbs=0.  ; vmodsbs=0.
  ustarbs=0. ; cdml=0.
  fcanrow=0. ; lnz0row=0.
  fcrol=0.   ; fgrol=0.   ; fcsrol=0.  ; fgsrol=0.
  !
#if defined (agcm_ctem)
        cvegrow=0.  ; cdebrow=0.  ; chumrow=0.
        clairow=0.
        cvglrow=0.  ; cvgsrow=0.  ; cvgrrow=0.
        curfrow=0.
!
!       additional cmip6 ctem output variables
!       name in code        cmip6 name
!
        brfrrow=0.          ! baresoilfrac
        c3crrow=0.          ! cropfracc3
        c4crrow=0.          ! cropfracc4
        crpfrow=0.          ! cropfrac
        c3grrow=0.          ! grassfracc3
        c4grrow=0.          ! grassfracc4
        grsfrow=0.          ! grassfrac
        bdtfrow=0.          ! treefracbdldcd
        betfrow=0.          ! treefracbdlevg
        ndtfrow=0.          ! treefracndldcd
        netfrow=0.          ! treefracndlevg
        treerow=0.          ! treefrac
        vegfrow=0.          ! vegfrac
        c3pfrow=0.          ! c3pftfrac
        c4pfrow=0.          ! c4pftfrac

        clndrow=0.          ! cland

        cfgprol=0.0
        cfrvrol=0.0
        cfrhrol=0.0
        cfrdrol=0.0

#endif
  !-----------------------------------------------------------------------
  !     * calculate indices for land gather/scatter in mosaic framework.
  !
  ntstart = 1
  ntend   = ntld
  call gatprep (ilmos,jlmos,farerot, &
                    nml,ntstart,ntend,im,ilg,ilgm,il1,il2)
  !-----------------------------------------------------------------------
  if (nml>0) then
    !-----------------------------------------------------------------------
    !        * set choice of itteration paramater based on chosen surface
    !        * layer flux scheme.
    !
    if (islfd<2) then
      itc=1
      itg=1
      itcg=1
    else
      call xit('SFCPROC2',-6)
    end if
    !-----------------------------------------------------------------
    !        * set the (rpn) orographic roughness height.
    !
    z0orrow = 0.
    !
    !        * set the limit for snow depth (used in classa).
    !
    zsnlrot = 0.10
    !
    !        * set the geothermal heat flux.
    !
    ggeorow=0.
    !
    if (kount==kstart) then
      !
      !          * set various thermal and hydrological :: properties.
      !          * note that this is done over land tiles only.
      !
      call classb(porgrot,thrrot,thmrot,birot,psisrot,grksrot, &
                       thrarot,hcpsrot,tcsrot,thfcrot,thlwrot,psiwrot, &
                       dlzwrot,zbtwrot, &
                       algwvrot,algwnrot,algdvrot,algdnrot, &
                       sandrot,clayrot,orgmrot,socirot,delz,zbot, &
                       sdeprot,isndrot,igdrrot, &
                       ilg,ntld,il1,il2,ntld,ignd)
    end if
    !-----------------------------------------------------------------------
    !        * zero out gathered variables.
    !        * these are fields that exist for the water tile also.
    !
    cdhgat=0.  ; cdmgat=0.  ; hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    qfxgat=0.  ; hflgat=0.  ; efgat=0.   ; qggat=0.
    sfctgat=0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    zngat=0.   ; smltgat=0. ; fngat=0.   ; drgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0.
    rofngat=0. ; wtrngat=0. ; wtrggat=0.
    !
    !        * these are the rest.
    !
    gflxgat=0.

    alswgat=0. ; allwgat=0.
    fsgvgat=0. ; fsgngat=0. ; fsgggat=0. ; flgvgat=0. ; flgngat=0.
    flgggat=0. ; hfsvgat=0. ; hfsngat=0. ; hfsggat=0. ; hflvgat=0.
    hflngat=0. ; hflggat=0. ; hmfvgat=0. ; hmfngat=0. ; hfcvgat=0.
    hfcngat=0. ; pivfgat=0. ; pivlgat=0. ; pingat=0.  ; piggat=0.
    qfggat=0.  ; qfngat=0.  ; qfvlgat=0. ; qfvfgat=0.
    rofgat=0.  ; rofogat=0. ; rofsgat=0. ; rofbgat=0. ; trofgat=0.
    troogat=0. ; trosgat=0. ; trobgat=0. ; rofvgat=0. ; rovggat=0.
    wtrvgat=0. ; wtabgat=0. ; depbgat=0.
    ilmogat=0. ; uegat=0.   ; hblgat=0.  ; petgat=0.  ; gagat=0.
    gtrowbsgat=0.  ; sfcubsgat=0.  ; sfcvbsgat=0. ;  ustarbsgat=0.

    hmfggat=0. ; hfcggat=0. ; qfvggat=0.

    itctgat=0.

    qfnrol=0.0 ; qfvfrol=0.0
#if defined (agcm_ctem)
!
!        * zero out internal work fields for main ctem subroutine.
!
         pfcancmx =0. ;   nfcancmx=0.
         tltrleaf =0  ;   tltrroot=0. ;  tltrstem=0.
         leaflitr =0. ;   roottemp=0.
!
         rml      =0. ;   rmr     =0. ;  rms     =0.
         probfire =0. ;   hetrores=0. ;  soilresp=0.
         ancsgat=0. ; ancggat=0. ; rmlcsgat=0. ; rmlcggat=0.
#endif
    !--------------------------------------------------------------------
    !        * gather required fields.
    !
    call classg (tggat,  thlqgat,thicgat,tpndgat,zpndgat, &
                      tbasgat,angat,  tngat,  rhongat,snogat, &
                      tvgat,  wvlgat, wvfgat, ttgat,  mvgat, &
                      fcangat,lnz0gat,alvcgat,alicgat,pamxgat, &
                      pamngat,cmasgat,rootgat,rsmngat,qa50gat, &
                      vpdagat,vpdbgat,psgagat,psgbgat,paidgat, &
                      hgtdgat,acvdgat,acidgat,tsfsgat,wsnogat, &
                      porggat,thrgat, thmgat, bigat,  psisgat, &
                      grksgat,thragat,hcpsgat,tcsgat, igdrgat, &
                      thfcgat,thlwgat,psiwgat,dlzwgat,zbtwgat, &
                      vmodgat,zsnlgat,zplggat,zplsgat,tacgat, &
                      qacgat, drngat, xslpgat,grkfgat,wfsfgat, &
                      wfcigat,algwvgat,algwngat,algdvgat, &
                      algdngat,asvdgat,asidgat,agvdgat, &
                      agidgat,isndgat,radjgat,zbldgat,z0orgat, &
                      zrfmgat,zrfhgat,zdmgat, zdhgat, fsvgat, &
                      fsigat, fsdbgat,fsfbgat,fssbgat,cszgat, &
                      fsggat, flggat, fdlgat, ulgat,  vlgat, &
                      tagat,  qagat,  presgat,pregat, padrgat, &
                      vpdgat, tadpgat,rhoagat,rpcpgat,trpcgat, &
                      spcpgat,tspcgat,rhsigat,cldtgat,dlongat, &
                      ggeogat, gustgat,refgat,bcsngat,depbgat, &
                      ilmos,jlmos, &
                      nml,ilg,ntld,im,ilgm,ignd,ican,ican+1,nbs, &
                      tgrot,  thlqrot,thicrot,tpndrot,zpndrot, &
                      tbasrot,anrot,  tnrot,  rhonrot,snorot, &
                      tvrot,  wvlrot, wvfrot, ttrot,  mvrot, &
                      fcanrot,lnz0rot,alvcrot,alicrot,pamxrot, &
                      pamnrot,cmasrot,rootrot,rsmnrot,qa50rot, &
                      vpdarot,vpdbrot,psgarot,psgbrot,paidrot, &
                      hgtdrot,acvdrot,acidrot,tsfsrot,wsnorot, &
                      porgrot,thrrot, thmrot, birot,  psisrot, &
                      grksrot,thrarot,hcpsrot,tcsrot, igdrrot, &
                      thfcrot,thlwrot,psiwrot,dlzwrot,zbtwrot, &
                      vmodl,  zsnlrot,zplgrot,zplsrot,tacrot, &
                      qacrot, drnrot, xslprot,grkfrot,wfsfrot, &
                      wfcirot,algwvrot,algwnrot,algdvrot, &
                      algdnrot,asvdrot,asidrot,agvdrot, &
                      agidrot,isndrot,radj,   zbldrow,z0orrow, &
                      zrfmrow,zrfhrow,zdmrow, zdhrow, fsvrot, &
                      fsirot, lfsdbrot, lfsfbrot, lfssbrot, cszrow, &
                      fsgrot, flgrot, fdlrot, ulrow,  vlrow, &
                      tarow,  qarow,  presrow,prerow, padrrow, &
                      vpdrow, tadprow,rhoarow,rpcprow,trpcrow, &
                      spcprow,tspcrow,rhsirow,cldtrol,dlonrow, &
                      ggeorow, gustrol,refrot,bcsnrot,depbrow)

    do k=1,nml
      pcsngat(k)=spcpgat(k)*rhsigat(k)
    end do
    !
    drngat = ap_drngat
#if defined (agcm_ctem)
!
!        * put ctem quantities into proper form (all land cells in the
!        * beginning) just like class quantities.
!
         call ctemg ( &
                co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                cfluxcsgat,cfluxcggat,co2gat,fsfgat, &
                lghtgat,wetfgat,wetsgat, &
                soilcgat,litrcgat,rootcgat,stemcgat, &
                gleafcgat,bleafcgat,fallhgat,posphgat, &
                leafsgat,growtgat,lastrgat,lastsgat, &
                thisylgat,stemhgat,roothgat,tempcgat, &
                prefgat,newfgat,fcolgat,areagat, &
                sandgat,claygat,sdepgat, &
                tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                ilmos,jlmos, &
                nml,ilg,ntld,im,ilgm,ignd,ican,icanp1, &
                ictem,ictemp1,kount,gmt, &
                co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                cfluxcsrot,cfluxcgrot,co2row,fsfrot, &
                lghtrow,wetfrow,wetsrow, &
                soilcrot,litrcrot,rootcrot,stemcrot, &
                gleafcrot,bleafcrot,fallhrot,posphrot, &
                leafsrot,growtrot,lastrrot,lastsrot, &
                thisylrot,stemhrot,roothrot,tempcrot, &
                prefrot,newfrot,fcolrot,arearow, &
                sandrot,clayrot,sdeprot, &
                tartl,fsnowrtl,tcanortl,tcansrtl, &
                tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl)
!-----------------------------------------------------------------------
!     * set population density to zero but eventually this needs
!     * to be read in.
!
      popdin=0.
!-----------------------------------------------------------------------
!     * ctem vegetation class fraction interpolation (once per coupling
!     * cycle).
!
      if (gmt==0. .or. kount==kstart) then
        call intctemf (fcancgat,todfcgat,cfcangat, &
                  newfgat,prefgat,sandgat,sdepgat,nol2pfts, &
                  c_clim_time,month,iday,gmt,lndcvryr2, &
                  ican,ignd,ictem,ilgm,1,nml)
!
        do l=1,ican
        do k=1,nml
          if (sandgat(k,1)==-4.) cfcangat(k,l)=0.
        end do
        end do
      else
        do l=1,ictem
        do k=1,nml
          fcancgat (k,l)=fcancrot (ilmos(k),jlmos(k),l)
          todfcgat (k,l)=todfcrot (ilmos(k),jlmos(k),l)
        end do
        end do
!
        do l=1,ican
        do k=1,nml
          cfcangat (k,l)=cfcanrot(ilmos(k),jlmos(k),l)
        end do
        end do
      end if
!-----------------------------------------------------------------------
      if (kount==kstart) then
!
!       * determine starting vegetation characteristics for
!       * month simulation, similar to what was done in
!       * ctem_init.
!
!       * first, calculate storage terms over all ctem classes.
!
        cveggat=0. ! vegetation biomass
        cdebgat=0. ! litter mass
        chumgat=0. ! soil c mass
!
        fracsum=0.
        do l=1,ictem
        do k=1,nml
          fracsum(k) = fracsum(k) + fcancgat(k,l)
          cveggat(k) = cveggat(k) + &
                  (fcancgat(k,l)*(gleafcgat(k,l)+ &
                   stemcgat(k,l)+rootcgat(k,l)+ &
                   bleafcgat(k,l)))
          cdebgat(k) = cdebgat(k) + &
                  (fcancgat(k,l)*litrcgat(k,l))
          chumgat(k) = chumgat(k) + &
                  (fcancgat(k,l)*soilcgat(k,l))
        end do
        end do
!
        l=ictemp1
        do k=1,nml
          barefrac   = 1.0 - fracsum(k)
          cdebgat(k) = cdebgat(k) + &
                  (barefrac*litrcgat(k,l))
          chumgat(k) = chumgat(k) + &
                  (barefrac*soilcgat(k,l))
        end do
!
!       * next, convert biomass to structural attributes.
!
        call bio2str(gleafcgat,bleafcgat, stemcgat, rootcgat, &
                    ictem,     ilgm,        1,      nml, &
                     ignd,     ican, fcancgat,  zbtwgat, &
                  dlzwgat, nol2pfts,    l2max,  sdepgat, &
!    4-------- inputs above this line, outputs below --------
                 ailcggat, ailcbgat,  ailcgat, zolncgat, &
                 rmatcgat, rtctmgat,  slaigat, bmasvgat, &
                 cmascgat,  veghgat, rootdgat, calvcgat, &
                 calicgat,  paicgat, slaicgat)
      else
!
!       * do gather of bio2str output fields at succeeding steps.
!
        do k=1,nml
          cveggat   (k)=cvegrot   (ilmos(k),jlmos(k))
          cdebgat   (k)=cdebrot   (ilmos(k),jlmos(k))
          chumgat   (k)=chumrot   (ilmos(k),jlmos(k))
        end do
!
        do j=1,ignd
        do l=1,ican
        do k=1,nml
          rmatcgat(k,l,j)=rmatcrot(ilmos(k),jlmos(k),l,j)
        end do
        end do
        end do
!
        do j=1,ignd
        do l=1,ictem
        do k=1,nml
          rtctmgat(k,l,j)=rtctmrot(ilmos(k),jlmos(k),l,j)
        end do
        end do
        end do
!
        do l=1,ican
        do k=1,nml
          calvcgat (k,l)=calvcrot(ilmos(k),jlmos(k),l)
          calicgat (k,l)=calicrot(ilmos(k),jlmos(k),l)
        end do
        end do
!
        do l=1,ican
        do k=1,nml
          zolncgat (k,l)=zolncrot(ilmos(k),jlmos(k),l)
          cmascgat (k,l)=cmascrot(ilmos(k),jlmos(k),l)
          ailcgat  (k,l)=ailcrot (ilmos(k),jlmos(k),l)
          paicgat  (k,l)=paicrot (ilmos(k),jlmos(k),l)
          slaicgat (k,l)=slaicrot(ilmos(k),jlmos(k),l)
        end do
        end do
!
        do l=1,ictem
        do k=1,nml
          ailcggat (k,l)=ailcgrot (ilmos(k),jlmos(k),l)
          slaigat  (k,l)=slairot  (ilmos(k),jlmos(k),l)
          ailcbgat (k,l)=ailcbrot (ilmos(k),jlmos(k),l)
          bmasvgat (k,l)=bmasvrot (ilmos(k),jlmos(k),l)
          veghgat  (k,l)=veghrot  (ilmos(k),jlmos(k),l)
          rootdgat (k,l)=rootdrot (ilmos(k),jlmos(k),l)
        end do
        end do
      end if ! (kount==kstart)
!-----------------------------------------------------------------------
      if (ictemmod==1) then
!
!       * override gathered vegetation characteristics
!       * (unpacked/gathered from class invariant fields)
!       * by those of ctem.
!       * zero out {pamn,pamx,root} only used in classa/aprep for non-ctem.
!       * note: we zero out urban **for now**, as has been done historically
!       *       up to this point,  until vivek has this working.
!
        do l=1,ican
        do k=1,nml
          alicgat(k,l)=calicgat(k,l)
          alvcgat(k,l)=calvcgat(k,l)
          cmasgat(k,l)=cmascgat(k,l)
          fcangat(k,l)=cfcangat(k,l)
          if (sandgat(k,1)==-4.) fcangat(k,l)=0.
          pamngat(k,l)=0.
          pamxgat(k,l)=0.
          lnz0gat(k,l)=zolncgat(k,l)
          rootgat(k,l)=0.
        end do
        end do
!
        l=ican+1
        do k=1,nml
          alicgat(k,l)=0.
          alvcgat(k,l)=0.
          fcangat(k,l)=0.
        end do
      end if
!
!        * find xdiffus that is used in the two-leaf photosynthesis
!        * model based on diffused and total radiation.
!
         do k=1,nml
            if ( (fsvgat(k)+fsigat(k) )>0.0) then
               xdiffus(k)=fsfgat(k) / ( fsvgat(k)+fsigat(k) )
            else
               xdiffus(k)=0.0
            end if
         end do
#endif
    !-----------------------------------------------------------------------
    if (balcheck) then
      !
      !        * set balance check variables for start of current time step.
      !
      call classz (0,      ctvstp, ctsstp, ct1stp, ct2stp, ct3stp, &
                        wtvstp, wtsstp, wtgstp, &
                        fsgvgat,flgvgat,hfsvgat,hflvgat,hmfvgat,hfcvgat, &
                        fsgngat,flgngat,hfsngat,hflngat,hmfngat,hfcngat, &
                        fsgggat,flgggat,hfsggat,hflggat,hmfggat,hfcggat, &
                        pivfgat,pivlgat,qfvfgat,qfvlgat,rofvgat,wtrvgat, &
                        pingat, qfngat, rofngat,wtrngat,piggat, qfggat, &
                        qfvggat,rofgat, wtrggat,mvgat,  wvlgat, wvfgat, &
                        tvgat,  snogat, wsnogat,tngat,  thlqgat,thicgat, &
                        hcpsgat,porggat,dlzwgat,tggat,  zpndgat,tpndgat, &
                        delz,   fcs,    fgs,    fc,     fg, &
                        1,      nml,    ilgm,   ignd,   kount)

    end if
    !-----------------------------------------------------------------------
    !        * albedo and transmissivity calculations; general vegetation
    !        * characteristics.
    !
    cszgat(1:nml)=sign(max(abs(cszgat(1:nml)),1.0e-3),cszgat(1:nml))

    call classa (fc,     fg,     fcs,    fgs,    alvscn, alircn, &
                      alvsg,  alirg,  alvscs, alircs, alvssn, alirsn, &
                      alvsgc, alirgc, alvssc, alirsc, trvscn, trircn, &
                      trvscs, trircs, fsvf,   fsvfs, &
                      raican, raicns, snocan, snocns, frainc, fsnowc, &
                      fraics, fsnocs, disp,   disps,  zomlnc, zomlcs, &
                      zoelnc, zoelcs, zomlng, zomlns, zoelng, zoelns, &
                      chcap,  chcaps, cmassc, cmascs, cwlcap, cwfcap, &
                      cwlcps, cwfcps, rc,     rcs,    rbcoef, froot, &
                      froots, zplimc, zplimg, zplmcs, zplmgs, zngat, &
                      wsnogat,alswgat,allwgat,hfcvgat,hfcngat,hfcggat, &
                      altg, alsno, trsnowc, trsnowg, &
                      wtrvgat,wtrngat,wtrggat,mvgat,  fngat, &
                      fcangat,lnz0gat,alvcgat,alicgat,pamxgat,pamngat, &
                      cmasgat,rootgat,rsmngat,qa50gat,vpdagat,vpdbgat, &
                      psgagat,psgbgat,paidgat,hgtdgat,acvdgat,acidgat, &
                      asvdgat,asidgat,agvdgat,agidgat, &
                      algwvgat,algwngat,algdvgat,algdngat, &
                      thlqgat,thicgat,tggat,  wvlgat, wvfgat, tvgat, &
                      ttgat,  snogat, tngat,  rhongat,angat,  zbldgat, &
                      z0orgat,zsnlgat,zplggat,zplsgat, &
                      cldtgat,tagat,  vpdgat, rhoagat,cszgat, &
                      fsdbgat, fsfbgat, refgat, bcsngat, &
                      fsvgat,radjgat,dlongat,rhsigat,delz,   dlzwgat, &
                      zbtwgat,porggat,thmgat, psisgat,bigat,  psiwgat, &
                      hcpsgat,        isndgat, &
                      fcancgat,       ictem,  ictemmod, rmatcgat, &
                      ailcgat,     paicgat,  l2max,  nol2pfts, slaicgat, &
                      ailcggat,       ailcgsgat, fcancggat, fcancsgat, &
                      iday,   ilgm,   1,      nml, nbs, &
                      jlat,kount,ican,ican+1, ignd,   idisp,  izref, &
                      iwf,    ipai,   ihgt,   ialc,   ials,   ialg, &
                      ISNOALB)
    !-----------------------------------------------------------------------
    !        * surface temperature and flux calculations.
    !
    !
    call classt   (tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
                        thicec, thiceg, hcpc,   hcpg,   tctopc, tcbotc, tctopg, tcbotg, &
                        gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g,   g12cs,  g12gs, &
                        g23c,   g23g,   g23cs,  g23gs,  qfrezc, qfrezg, qmeltc, qmeltg, &
                        evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, tcano,  tcans, &
                        raican, snocan, raicns, snocns, chcap,  chcaps, tpondc, tpondg, &
                        tpndcs, tpndgs, tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
                        itctgat,cdhgat, cdmgat, hfsgat, tfxgat, hflgat, qfsgat, &
                        petgat, gagat,  efgat,  gtgat,  qggat, &
                        sfctgat,sfcugat,sfcvgat,sfcqgat,sfchgat, &
                        gtrowbsgat,sfcubsgat,sfcvbsgat,ustarbsgat, &
                        fsgvgat,fsgngat,fsgggat,flgvgat,flgngat,flgggat, &
                        hfsvgat,hfsngat,hfsggat,hflvgat,hflngat,hflggat,hmfvgat,hmfngat, &
                        hfcvgat,hfcngat,hfcggat,qfvfgat,qfvlgat,drgat,  wtabgat,ilmogat, &
                        uegat,  hblgat, tacgat, qacgat, zrfmgat,zrfhgat,zdmgat, zdhgat, &
                        vpdgat, tadpgat,rhoagat,fsvgat, fsigat, fdlgat, ulgat,  vlgat, &
                        tagat,  qagat,  padrgat,fc,     fg,     fcs,    fgs,    rbcoef, &
                        fsvf,   fsvfs,  presgat,vmodgat,alvscn, alircn, alvsg,  alirg, &
                        alvscs, alircs, alvssn, alirsn, alvsgc, alirgc, alvssc, alirsc, &
                        trvscn, trircn, trvscs, trircs, rc,     rcs,    wtrggat,qlwavg, &
                        frainc, fsnowc, fraics, fsnocs, cmassc, cmascs, disp,   disps, &
                        zomlnc, zoelnc, zomlng, zoelng, zomlcs, zoelcs, zomlns, zoelns, &
                        tggat,  thlqgat,thicgat,tpndgat,zpndgat,tbasgat,tvgat,  tngat, &
                        zngat, rhongat,wsnogat,porggat,thrgat, thmgat, thfcgat,thlwgat, &
                        trsnowc, trsnowg, alsno, fssbgat, froot, froots, &
                        radjgat,pregat, hcpsgat,tcsgat, tsfsgat,delz,   dlzwgat,zbtwgat, &
                        ftemp,  fvap,   rib, &
                        isndgat, &
                        ailcggat, ailcgsgat, fcancggat,   fcancsgat, &
                        co2gat,   co2cg1gat, co2cs1gat,   co2cg2gat, &
                        co2cs2gat,    cszgat,   xdiffus,     slaigat, &
                        ictem,  ictemmod, rtctmgat, &
                        fcancgat,     l2max,  nol2pfts,  cfluxcggat, &
                        cfluxcsgat, &
                        ancsgat,   ancggat,  rmlcsgat,    rmlcggat, &
                        tcsngat, gsnogat, &
                        itc,    itcg,   itg,    ilgm,   1,nml,  jlat,kount,ican, &
                        ignd,   izref,  islfd,  nlandcs,nlandgs,nlandc, nlandg, nlandi, &
                        nbs, ISNOALB)
    !-----------------------------------------------------------------------
    !        * water budget calculations.
    !
    call classw   (thlqgat,thicgat,tggat,  tvgat,  wvlgat, wvfgat, &
                        rofgat, trofgat,snogat, tngat,  rhongat,angat, &
                        wsnogat,zpndgat,tpndgat,ttgat,  tbasgat,gflxgat, &
                        pivfgat,pivlgat,pingat, piggat, qfvfgat,qfvlgat, &
                        qfngat, qfggat, qfvggat,hmfvgat,hmfggat,hmfngat, &
                        hfcvgat,hfcngat,hfcggat,rofvgat,rofngat,rovggat, &
                        wtrngat,wtrggat,rofogat,rofsgat,rofbgat, &
                        troogat,trosgat,trobgat,qfsgat, qfxgat, rhoagat, &
                        tbarc,  tbarg,  tbarcs, tbargs, thliqc, thliqg, &
                        thicec, thiceg, hcpc,   hcpg,   rpcpgat,trpcgat, &
                        spcpgat,tspcgat,pregat, tagat,  rhsigat,ggeogat, &
                        fc,     fg,     fcs,    fgs,    tpondc, tpondg, &
                        tpndcs, tpndgs, evapc,  evapcg, evapg,  evapcs, &
                        evpcsg, evapgs, qfrezc, qfrezg, qmeltc, qmeltg, &
                        raican, snocan, raicns, snocns, fsvf,   fsvfs, &
                        cwlcap, cwfcap, cwlcps, cwfcps, tcano, &
                        tcans,  chcap,  chcaps, cmassc, cmascs, zngat, &
                        gzeroc, gzerog, gzrocs, gzrogs, g12c,   g12g, &
                        g12cs,  g12gs,  g23c,   g23g,   g23cs,  g23gs, &
                        tsnocs, tsnogs, wsnocs, wsnogs, rhoscs, rhosgs, &
                        zplimc, zplimg, zplmcs, zplmgs, tsfsgat, &
                        tctopc, tcbotc, tctopg, tcbotg, froot, froots, &
                        porggat,thrgat, thmgat, bigat,  psisgat,grksgat, &
                        thragat,thfcgat,drngat, hcpsgat,delz, &
                        dlzwgat,zbtwgat,xslpgat,grkfgat,wfsfgat,wfcigat, &
                        isndgat,igdrgat, &
                        iwf,    ilgm,   1,      nml,    kount, &
                        jlat,   ican,   ignd,   ignd+1, ignd+2, &
                        nlandcs,nlandgs,nlandc, nlandg, nlandi)
    !
    !        * calculate snow-melting rate over land. the corresponding
    !        * contribution for water/ice will be done in coiss routines.
    !
    do k=1,nml
      smltgat(k)=(max(hmfngat(k),0.))/clhmlt
    end do ! loop 325
    !
    !        * define surface emissivity over land.
    !        * this will be upgraded later !! !

    do k=1,nml
      emisgat(k)=1.
    end do
    !
    !        * set clear-sky and all-sky albedoes to "ALTG".
    !        * this may also get upgraded later !! !
    !
    do ib=1,nbs
      do k=1,nml
        salbgat(k,ib)=altg(k,ib)
        csalgat(k,ib)=altg(k,ib)
      end do
    end do
    !---------------------------------------------------------------
#if defined (agcm_ctem)
!
!     * accumulate ctem variables over a day.
!
      do k = 1, nml
         if (gmt==0. .or. kount==0) then
          tagtl   (k)=tagat   (k)*delt/daylnt
          fsnowgtl(k)=fngat   (k)*delt/daylnt
          tcanogtl(k)=tcano   (k)*delt/daylnt
          tcansgtl(k)=tcans   (k)*delt/daylnt
        else
          tagtl   (k)=tagtl   (k)+tagat   (k)*delt/daylnt
          fsnowgtl(k)=fsnowgtl(k)+fngat   (k)*delt/daylnt
          tcanogtl(k)=tcanogtl(k)+tcano   (k)*delt/daylnt
          tcansgtl(k)=tcansgtl(k)+tcans   (k)*delt/daylnt
        end if
      end do
!
      do l = 1, ignd
        do k = 1, nml
         if (gmt==0. .or. kount==0) then
            tbargtl  (k,l)=tggat (k,l)*delt/daylnt

!           tbarcgtl (k,l)=(tbarc (k,l)+tfrez)*delt/daylnt
!           tbarcsgtl(k,l)=(tbarcs(k,l)+tfrez)*delt/daylnt
!           tbarggtl (k,l)=(tbarg (k,l)+tfrez)*delt/daylnt
!           tbargsgtl(k,l)=(tbargs(k,l)+tfrez)*delt/daylnt
            tbarcgtl (k,l)=tggat (k,l)*delt/daylnt
            tbarcsgtl(k,l)=tggat (k,l)*delt/daylnt
            tbarggtl (k,l)=tggat (k,l)*delt/daylnt
            tbargsgtl(k,l)=tggat (k,l)*delt/daylnt

            thliqcgtl(k,l)=thliqc(k,l)*delt/daylnt
            thliqggtl(k,l)=thliqg(k,l)*delt/daylnt
            thicecgtl(k,l)=thicec(k,l)*delt/daylnt
         else
            tbargtl  (k,l)=tbargtl  (k,l) + tggat (k,l)*delt/daylnt

!           tbarcgtl (k,l)=tbarcgtl (k,l) +
!     1                    (tbarc (k,l)+tfrez)*delt/daylnt
!           tbarcsgtl(k,l)=tbarcsgtl(k,l) +
!     1                    (tbarcs(k,l)+tfrez)*delt/daylnt
!           tbarggtl (k,l)=tbarggtl (k,l) +
!     1                    (tbarg (k,l)+tfrez)*delt/daylnt
!           tbargsgtl(k,l)=tbargsgtl(k,l) +
!     1                    (tbargs(k,l)+tfrez)*delt/daylnt
            tbarcgtl (k,l)=tbarcgtl (k,l) + tggat (k,l)*delt/daylnt
            tbarcsgtl(k,l)=tbarcsgtl(k,l) + tggat (k,l)*delt/daylnt
            tbarggtl (k,l)=tbarggtl (k,l) + tggat (k,l)*delt/daylnt
            tbargsgtl(k,l)=tbargsgtl(k,l) + tggat (k,l)*delt/daylnt

            thliqcgtl(k,l)=thliqcgtl(k,l) + thliqc(k,l)*delt/daylnt
            thliqggtl(k,l)=thliqggtl(k,l) + thliqg(k,l)*delt/daylnt
            thicecgtl(k,l)=thicecgtl(k,l) + thicec(k,l)*delt/daylnt
         end if
        end do
      end do
!
      do l = 1, ictem
        do k = 1, nml
          if (gmt==0. .or. kount==0) then
            ancsgtl (k,l)=ancsgat (k,l)*delt/daylnt
            ancggtl (k,l)=ancggat (k,l)*delt/daylnt
            rmlcsgtl(k,l)=rmlcsgat(k,l)*delt/daylnt
            rmlcggtl(k,l)=rmlcggat(k,l)*delt/daylnt
          else
            ancsgtl (k,l)=ancsgtl (k,l) + ancsgat (k,l)*delt/daylnt
            ancggtl (k,l)=ancggtl (k,l) + ancggat (k,l)*delt/daylnt
            rmlcsgtl(k,l)=rmlcsgtl(k,l) + rmlcsgat(k,l)*delt/daylnt
            rmlcggtl(k,l)=rmlcggtl(k,l) + rmlcggat(k,l)*delt/daylnt
           end if
        end do
      end do
!-----------------------------------------------------------------------
      if (gmt==daylnt-delt) then         ! end of coupling period only !! !
!
!       * main ctem calculations.
!
        cfnpgat=0.  ; cfnegat=0.
        cfrvgat=0.  ; cfgpgat=0.  ; cfnbgat=0.
        cffvgat=0.  ; cffdgat=0.  ; cflvgat=0.
        cfldgat=0.  ; cflhgat=0.  ; cbrngat=0.
        cfrhgat=0.  ; cfhtgat=0.  ; cflfgat=0.
        cfrdgat=0.  ; cfrggat=0.  ; cfrmgat=0.
        cfnlgat=0.  ; cfnsgat=0.  ; cfnrgat=0.
        ch4hgat=0.  ; ch4ngat=0.  ; wfragat=0.
        cw1dgat=0.  ; cw2dgat=0.  ; fcolgat=0.
!
        dofire   = .false.
        ctmdeltat= 1. ! ctem timestep
        phtsynon = 1
        dynvegon = 1
        lnduseon = 1
        spinfast = 1  ! default value = 1. use higher values for faster
!                     ! spin up of soil c pool
!
        call    ctem (fcancgat,  fsnowgtl,   sandgat,   claygat, &
                     ican,      ilgm,         1,       nml, &
                     ignd,     ictem,      iday,   radjgat, &
                 tcanogtl,  tcansgtl,  tbarcgtl, tbarcsgtl, &
                 tbarggtl, tbargsgtl,     tagtl,   dlzwgat, &
                  ancsgtl,   ancggtl,  rmlcsgtl,  rmlcggtl, &
                  zbtwgat, thliqcgtl, thliqggtl, ctmdeltat, &
                  vmodgat,   lghtgat, &
                  tbargtl,     l2max, &
                 nol2pfts,  pfcancmx,  nfcancmx,  lnduseon, &
                thicecgtl,   sdepgat,  spinfast,  todfcgat, &
                  wetfgat,   wetsgat,    popdin,    dofire, &
                  isndgat,   areagat, &
!    -------------- inputs used by ctem are above this line ---------
                 stemcgat,  rootcgat,  litrcgat, gleafcgat, &
                bleafcgat,  soilcgat,  ailcggat,   ailcgat, &
                 zolncgat,  rtctmgat,  rmatcgat,  ailcbgat, &
                 fallhgat,  posphgat,  leafsgat,  growtgat, &
                 lastsgat,  lastrgat, thisylgat,   cveggat, &
                  cdebgat,   chumgat,  stemhgat,   slaigat, &
                 bmasvgat,  cmascgat,  tempcgat,  roothgat, &
                 cfcangat,  calvcgat,  calicgat,   claigat, &
                  cvglgat,   cvgrgat,   cvgsgat, &
!    -------------- inputs updated by ctem are above this line ------
                  cfnpgat,   cfnegat,  hetrores,   cfrvgat, &
                 soilresp,   cfrmgat,   cfrggat,   cfnbgat, &
                  cfrdgat,   cfrhgat,   cfgpgat,   cffvgat, &
                  cflfgat,   cfhtgat,   veghgat,  rootdgat, &
                      rml,       rms,       rmr,  tltrleaf, &
                 tltrstem,  tltrroot,  leaflitr,  roottemp, &
                  cbrngat,  probfire,   cflvgat,   cfldgat, &
                  cflhgat,   cffdgat,   cfnlgat,   cfnsgat, &
                  cfnrgat,   ch4hgat,   ch4ngat,   wfragat, &
                  cw1dgat,   cw2dgat,   paicgat,  slaicgat)

!    ---------------- outputs are listed above this line ------------
!
        do k=1,nml
          fcolgat(k) = -1.0*cfnbgat(k)*1.e-6
        end do
!
!       * calculate the diagnostic output results.
!       * first, determine the number of timesteps to normalize with.
!       * for now, the ctem fields are only calculated once per
!       * day, so savectm=1. if we change this later to calculate and
!       * save every timestep, we need to change to savectm=savebeg.
!
!       savectm=savebeg
        savectm=1.
!
        do k=1,nml
           if (flndrow(ilmos(k))>0.) then
             farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
           else
             farea=0.
           end if
!
           cvegrow(ilmos(k))=cvegrow(ilmos(k))+cveggat(k)*farea
           cdebrow(ilmos(k))=cdebrow(ilmos(k))+cdebgat(k)*farea
           chumrow(ilmos(k))=chumrow(ilmos(k))+chumgat(k)*farea
           clairow(ilmos(k))=clairow(ilmos(k))+claigat(k)*farea
           cfnprow(ilmos(k))=cfnprow(ilmos(k))+cfnpgat(k)*farea*savectm
           cfnerow(ilmos(k))=cfnerow(ilmos(k))+cfnegat(k)*farea*savectm
           cfrvrow(ilmos(k))=cfrvrow(ilmos(k))+cfrvgat(k)*farea*savectm
           cfgprow(ilmos(k))=cfgprow(ilmos(k))+cfgpgat(k)*farea*savectm
           cfnbrow(ilmos(k))=cfnbrow(ilmos(k))+cfnbgat(k)*farea*savectm
           cffvrow(ilmos(k))=cffvrow(ilmos(k))+cffvgat(k)*farea*savectm
           cffdrow(ilmos(k))=cffdrow(ilmos(k))+cffdgat(k)*farea*savectm
           cflvrow(ilmos(k))=cflvrow(ilmos(k))+cflvgat(k)*farea*savectm
           cfldrow(ilmos(k))=cfldrow(ilmos(k))+cfldgat(k)*farea*savectm
           cflhrow(ilmos(k))=cflhrow(ilmos(k))+cflhgat(k)*farea*savectm
           cbrnrow(ilmos(k))=cbrnrow(ilmos(k))+cbrngat(k)*farea*savectm
           cfrhrow(ilmos(k))=cfrhrow(ilmos(k))+cfrhgat(k)*farea*savectm
           cfhtrow(ilmos(k))=cfhtrow(ilmos(k))+cfhtgat(k)*farea*savectm
           cflfrow(ilmos(k))=cflfrow(ilmos(k))+cflfgat(k)*farea*savectm
           cfrdrow(ilmos(k))=cfrdrow(ilmos(k))+cfrdgat(k)*farea*savectm
           cfrgrow(ilmos(k))=cfrgrow(ilmos(k))+cfrggat(k)*farea*savectm
           cfrmrow(ilmos(k))=cfrmrow(ilmos(k))+cfrmgat(k)*farea*savectm
           cvglrow(ilmos(k))=cvglrow(ilmos(k))+cvglgat(k)*farea
           cvgsrow(ilmos(k))=cvgsrow(ilmos(k))+cvgsgat(k)*farea
           cvgrrow(ilmos(k))=cvgrrow(ilmos(k))+cvgrgat(k)*farea
           cfnlrow(ilmos(k))=cfnlrow(ilmos(k))+cfnlgat(k)*farea*savectm
           cfnsrow(ilmos(k))=cfnsrow(ilmos(k))+cfnsgat(k)*farea*savectm
           cfnrrow(ilmos(k))=cfnrrow(ilmos(k))+cfnrgat(k)*farea*savectm
           ch4hrow(ilmos(k))=ch4hrow(ilmos(k))+ch4hgat(k)*farea*savectm
           ch4nrow(ilmos(k))=ch4nrow(ilmos(k))+ch4ngat(k)*farea*savectm
           wfrarow(ilmos(k))=wfrarow(ilmos(k))+wfragat(k)*farea*savectm
           cw1drow(ilmos(k))=cw1drow(ilmos(k))+cw1dgat(k)*farea*savectm
           cw2drow(ilmos(k))=cw2drow(ilmos(k))+cw2dgat(k)*farea*savectm
           fcolrow(ilmos(k))=fcolrow(ilmos(k))+fcolgat(k)*farea*savectm
!
!          additional ctem related cmip6 output
!
           clndrow(ilmos(k))=clndrow(ilmos(k)) & ! cland
                       +(cveggat(k)+cdebgat(k)+chumgat(k))*farea

!
! sampled fields.  this is to fulfill a request for cmip6 of 3-hourly data.
! Tricky since CTEM is performed once per day I'll just sample the fields.
!
           cfgprol(ilmos(k))=cfgprol(ilmos(k))+cfgpgat(k)*farea
           cfrvrol(ilmos(k))=cfrvrol(ilmos(k))+cfrvgat(k)*farea
           cfrhrol(ilmos(k))=cfrhrol(ilmos(k))+cfrhgat(k)*farea
           cfrdrol(ilmos(k))=cfrdrol(ilmos(k))+cfrdgat(k)*farea

        end do
!
        do l=1,ictem
        do k=1,nml
           if (flndrow(ilmos(k))>0.) then
             farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
           else
             farea=0.
           end if
!
           curfrow(ilmos(k),l)=curfrow(ilmos(k),l) + &
                          fcancgat(k,l)*farea

!          vegfrac - add over all pft fractions
!          and all tiles
           vegfrow(ilmos(k))=vegfrow(ilmos(k))+ &
                        fcancgat(k,l)*farea
        end do
        end do
!
!       additional cmip6 output variables
!       all different forms of land cover
!
!       THE FOLLOWING IS BASED ON CTEM'S 9 PFTS. IF # OF CTEM PFTS CHANGES
!       the following will have to be changed too.
!
        do k=1,nml
           if (flndrow(ilmos(k))>0.) then
             farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
           else
             farea=0.
           end if
!
           brfrrow(ilmos(k))=1.-vegfrow(ilmos(k))                       ! baresoilfrac
           c3crrow(ilmos(k))=c3crrow(ilmos(k)) + fcancgat(k,6)*farea    ! cropfracc3
           c4crrow(ilmos(k))=c4crrow(ilmos(k)) + fcancgat(k,7)*farea    ! cropfracc4
           crpfrow(ilmos(k))=crpfrow(ilmos(k)) &
                        + (fcancgat(k,6) + fcancgat(k,7))*farea    ! cropfrac
           c3grrow(ilmos(k))=c3grrow(ilmos(k)) + fcancgat(k,8)*farea    ! grassfracc3
           c4grrow(ilmos(k))=c4grrow(ilmos(k)) + fcancgat(k,9)*farea    ! grassfracc4
           grsfrow(ilmos(k))=grsfrow(ilmos(k)) &
                        + (fcancgat(k,8) + fcancgat(k,9))*farea    ! grassfrac

           bdtfrow(ilmos(k))=bdtfrow(ilmos(k)) &
                        + (fcancgat(k,4) + fcancgat(k,5))*farea    ! treefracbdldcd
           betfrow(ilmos(k))=betfrow(ilmos(k)) + fcancgat(k,3)*farea    ! treefracbdlevg
           netfrow(ilmos(k))=netfrow(ilmos(k)) + fcancgat(k,1)*farea    ! treefracndlevg
           ndtfrow(ilmos(k))=ndtfrow(ilmos(k)) + fcancgat(k,2)*farea    ! treefracndldcd
           treerow(ilmos(k))=treerow(ilmos(k)) + &
                        (fcancgat(k,1) &
                         +fcancgat(k,2) &
                         +fcancgat(k,3) &
                         +fcancgat(k,4) &
                         +fcancgat(k,5) &
                        )*farea                ! treefrac

           c3pfrow(ilmos(k))=c3pfrow(ilmos(k)) + &
                        (fcancgat(k,1) &
                         +fcancgat(k,2) &
                         +fcancgat(k,3) &
                         +fcancgat(k,4) &
                         +fcancgat(k,5) &
                         +fcancgat(k,6) &
                         +fcancgat(k,8) &
                        )*farea                ! c3pftfrac
           c4pfrow(ilmos(k))=c4pfrow(ilmos(k)) + &
                        (fcancgat(k,7) &
                         +fcancgat(k,9) &
                        )*farea                ! c4pftfrac
        end do

      end if
#endif
    !-----------------------------------------------------------------------
    !
    if (balcheck) then
      !
      !          * check energy and water balances over the current time step.
      !
      call classz (1,      ctvstp, ctsstp, ct1stp, ct2stp, ct3stp, &
                        wtvstp, wtsstp, wtgstp, &
                        fsgvgat,flgvgat,hfsvgat,hflvgat,hmfvgat,hfcvgat, &
                        fsgngat,flgngat,hfsngat,hflngat,hmfngat,hfcngat, &
                        fsgggat,flgggat,hfsggat,hflggat,hmfggat,hfcggat, &
                        pivfgat,pivlgat,qfvfgat,qfvlgat,rofvgat,wtrvgat, &
                        pingat, qfngat, rofngat,wtrngat,piggat, qfggat, &
                        qfvggat,rofgat, wtrggat,mvgat,  wvlgat, wvfgat, &
                        tvgat,  snogat, wsnogat,tngat,  thlqgat,thicgat, &
                        hcpsgat,porggat,dlzwgat,tggat,  zpndgat,tpndgat, &
                        delz,   fcs,    fgs,    fc,     fg, &
                        1,      nml,    ilgm,   ignd,   kount)
    end if
    !=======================================================================
    !        * ensure consistency between sno and {an,rhon}. restrict mask to
    !        * those points which have valid values (rest may be undefined).
    !
    where (snogat(1:nml)<=0.)
      angat  (1:nml)=0.
      rhongat(1:nml)=0.
    end where

    gcgat(1:nml)=-1.

    where (zngat(1:nml)>zsnmin)
      tzsgat(1:nml)=abs(-1./tcsngat(1:nml)*gsnogat(1:nml))
    else where
      tzsgat(1:nml)=0.0
    end where

    gcmin=-1.5
    gcmax=-0.5

    reff0 = reff0_land
    call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
                     gcgat,reff0,delt,ilgm,1,nml,gcmin,gcmax)
    call rdswet(snogat,wsnogat,refgat,gcgat,reff0,delt,ilgm,1,nml)
    call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
                     reff0,delt,zsnmin,zsnmax2,ilgm,1,nml,gcmin,gcmax)
    call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
                     rhongat,delt,zsnmin,zsnmax1,ilgm,1,nml,gcmin,gcmax)
    !
    !        * scatter out desired fields.
    !
    call classs (tgrot,  thlqrot,thicrot,tsfsrot,tpndrot, &
                      zpndrot,tbasrot,anrot,  tnrot,  rhonrot, &
                      snorot, gtrot,  tvrot,  wvlrot, wvfrot, &
                      ttrot,  mvrot,  tacrot, qacrot, wsnorot, &
                      refrot, bcsnrot,emisrot,salbrot,csalrot, &
                      cdmrot, qgrot,  hfsrot, qfsrot, fnrot, &
                      ilmos,jlmos, &
                      nml,ilg,ntld,im,ilgm,ignd,ican,ican+1,nbs, &
                      tggat,  thlqgat,thicgat,tsfsgat,tpndgat, &
                      zpndgat,tbasgat,angat,  tngat,  rhongat, &
                      snogat, gtgat,  tvgat,  wvlgat, wvfgat, &
                      ttgat,  mvgat,  tacgat, qacgat, wsnogat, &
                      refgat, bcsngat,emisgat,salbgat,csalgat, &
                      cdmgat, qggat,  hfsgat, qfsgat, fngat)
    !
#if defined (agcm_ctem)
         call ctems (rmatcrot,rtctmrot, &
                ailcrot,paicrot,slaicrot, &
                fcancrot,todfcrot,ailcgrot,slairot, &
                cfcanrot,calvcrot,calicrot, &
                zolncrot,cmascrot, &
                cfluxcgrot,cfluxcsrot, &
                co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                tartl,fsnowrtl,tcanortl,tcansrtl, &
                tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl, &
                soilcrot,litrcrot,rootcrot,stemcrot, &
                gleafcrot,bleafcrot,fallhrot,posphrot, &
                leafsrot,growtrot,lastrrot,lastsrot, &
                thisylrot,stemhrot,roothrot,tempcrot, &
                ailcbrot,bmasvrot,veghrot,rootdrot, &
                cvegrot,cdebrot,chumrot,fcolrot, &
                prefrot,newfrot, &
                ilmos,jlmos, &
                nml,ilg,ntld,ilgm,ignd,ican,icanp1,ictem,ictemp1, &
                rmatcgat,rtctmgat, &
                ailcgat,paicgat,slaicgat, &
                fcancgat,todfcgat,ailcggat,slaigat, &
                cfcangat,calvcgat,calicgat, &
                zolncgat,cmascgat, &
                cfluxcggat,cfluxcsgat, &
                co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                soilcgat,litrcgat,rootcgat,stemcgat, &
                gleafcgat,bleafcgat,fallhgat,posphgat, &
                leafsgat,growtgat,lastrgat,lastsgat, &
                thisylgat,stemhgat,roothgat,tempcgat, &
                ailcbgat,bmasvgat,veghgat,rootdgat, &
                cveggat,cdebgat,chumgat,fcolgat, &
                prefgat,newfgat)
!
!        * zero out urban fields for {cfcan,calvc,calic}.
!        * these are always zero **for now**.
!        * note: remove this restriction and gather/scatter over
!        *       icanp1 when vivek has urban in ctem !! !! !
!
         do m=1,ntld
         do i=1,ilg
           cfcanrot(i,m,icanp1)=0.
           calvcrot(i,m,icanp1)=0.
           calicrot(i,m,icanp1)=0.
         end do
         end do
#endif
    !=================================================================
    !        * final post-processing section common to all land tiles.
    !
    !        * average over mosaic tiles.
    !
    !        * first, the fields that have contributions
    !        * coming from lakes and water/ice.
    !
    do ib=1,nbs
      do m=1,ntld
        do i=il1,il2
          salbrol(i,ib) = salbrol(i,ib) + salbrot(i,m,ib)*farerot(i,m)
          csalrol(i,ib) = csalrol(i,ib) + csalrot(i,m,ib)*farerot(i,m)
        end do
      end do
    end do
    !
    do m=1,ntld
      do i=il1,il2
        anrow  (i) = anrow  (i) + anrot  (i,m)*farerot(i,m)
        tnrow  (i) = tnrow  (i) + tnrot  (i,m)*farerot(i,m)
        rhonrow(i) = rhonrow(i) + rhonrot(i,m)*farerot(i,m)
        snorow (i) = snorow (i) + snorot (i,m)*farerot(i,m)
        gtrow  (i) = gtrow  (i) + gtrot  (i,m)*farerot(i,m)
        refrow (i) = refrow (i) + refrot (i,m)*farerot(i,m)
        bcsnrow(i) = bcsnrow(i) + bcsnrot(i,m)*farerot(i,m)
        emisrow(i) = emisrow(i) + emisrot(i,m)*farerot(i,m)
      end do
    end do
    !
    !        * these first two loops are done in "ROT" space because
    !        * the actual rot values are saved to the restart.
    !
    do l=1,ignd
      do m=1,ntld
        do i=il1,il2
          if (flndrow(i)>0.) then
            facg=farerot(i,m)/flndrow(i)
          else
            facg=0.
          end if
          tgrow  (i,l) = tgrow  (i,l) + tgrot  (i,m,l)*facg
        end do
      end do
    end do

    do m=1,ntld
      do i=il1,il2
        if (flndrow(i)>0.) then
          facg=farerot(i,m)/flndrow(i)
        else
          facg=0.
        end if
        !
        zpndrow(i) = zpndrow(i) + zpndrot(i,m)*facg
        tbasrow(i) = tbasrow(i) + tbasrot(i,m)*facg
        tvrow  (i) = tvrow  (i) + tvrot  (i,m)*facg
        wvlrow (i) = wvlrow (i) + wvlrot (i,m)*facg
        wvfrow (i) = wvfrow (i) + wvfrot (i,m)*facg
        ttrow  (i) = ttrow  (i) + ttrot  (i,m)*facg
        mvrow  (i) = mvrow  (i) + mvrot  (i,m)*facg
        wsnorow(i) = wsnorow(i) + wsnorot(i,m)*facg
      end do
    end do
    !
    !        * the remaining loops are done in "GAT" space because
    !        * they are output diagnostic fields and need no
    !        * associated rot arrays.
    !
    !        * first, the fields that will also have contributions
    !        * coming from lakes and water/ice:
    !
    do k=1,nml
      farea=farerot(ilmos(k),jlmos(k))
      znrol  (ilmos(k)) = znrol  (ilmos(k)) + zngat  (k)*farea
      smltrol(ilmos(k)) = smltrol(ilmos(k)) + smltgat(k)*farea
      cdhrow (ilmos(k)) = cdhrow (ilmos(k)) + cdhgat (k)*farea
      cdmrow (ilmos(k)) = cdmrow (ilmos(k)) + cdmgat (k)*farea
      hfsrol (ilmos(k)) = hfsrol (ilmos(k)) + hfsgat (k)*farea
      tfxrow (ilmos(k)) = tfxrow (ilmos(k)) + tfxgat (k)*farea
      hflrol (ilmos(k)) = hflrol (ilmos(k)) + hflgat (k)*farea
      qfsrol (ilmos(k)) = qfsrol (ilmos(k)) + qfsgat (k)*farea
      qfxrow (ilmos(k)) = qfxrow (ilmos(k)) + qfxgat (k)*farea
      efrow  (ilmos(k)) = efrow  (ilmos(k)) + efgat  (k)*farea
      qgrow  (ilmos(k)) = qgrow  (ilmos(k)) + qggat  (k)*farea
      sfctrow(ilmos(k)) = sfctrow(ilmos(k)) + sfctgat(k)*farea
      sfcurow(ilmos(k)) = sfcurow(ilmos(k)) + sfcugat(k)*farea
      sfcvrow(ilmos(k)) = sfcvrow(ilmos(k)) + sfcvgat(k)*farea
      sfcqrow(ilmos(k)) = sfcqrow(ilmos(k)) + sfcqgat(k)*farea
      sfchrow(ilmos(k)) = sfchrow(ilmos(k)) + sfchgat(k)*farea
      fnrow  (ilmos(k)) = fnrow  (ilmos(k)) + fngat  (k)*farea* &
                               saverad
      drrow  (ilmos(k)) = drrow  (ilmos(k)) + drgat  (k)*farea* &
                               saverad
      !
      !          * energy and water balances and residual.
      !
      ea       = qagat(k)*presgat(k)/(0.622+0.378*qagat(k))
      padry    = presgat(k)-ea
      const    = padry/(rgas*tagat(k))+ea/(rgasv*tagat(k))
      pme      = const*qfxgat(k)+pregat(k)
      !
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      begrol (ilmos(k)) = begrol (ilmos(k))+factadd  *farea*saverad
      !          bwgrol (ilmos(k)) = bwgrol (ilmos(k))+rofgat(k)*farea*saverad
    end do
    !
    !        * now the land-specific ones.
    !
    do l=1,ignd
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        hmfgrow(ilmos(k),l) = hmfgrow(ilmos(k),l) + &
                                 hmfggat(k,l)*farea*saverad
        hfcgrow(ilmos(k),l) = hfcgrow(ilmos(k),l) + &
                                 hfcggat(k,l)*farea*saverad
        qfvgrow(ilmos(k),l) = qfvgrow(ilmos(k),l) + &
                                 qfvggat(k,l)*farea*saverad
        gflxrow(ilmos(k),l) = gflxrow(ilmos(k),l) + &
                                 gflxgat(k,l)*farea*saverad
      end do
    end do

    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      !
      fvgrow (ilmos(k))=fvgrow (ilmos(k))+fc     (k)*farea*saverad
      fvnrow (ilmos(k))=fvnrow (ilmos(k))+fcs    (k)*farea*saverad
      skygrow(ilmos(k))=skygrow(ilmos(k))+fsvf   (k)*farea*saverad
      skynrow(ilmos(k))=skynrow(ilmos(k))+fsvfs  (k)*farea*saverad
      petrow (ilmos(k))=petrow (ilmos(k))+petgat (k)*farea*saverad
      garow  (ilmos(k))=garow  (ilmos(k))+gagat  (k)*farea*saverad
      gsnorow(ilmos(k))=gsnorow(ilmos(k))+gsnogat(k)*farea*saverad
      fsgvrow(ilmos(k))=fsgvrow(ilmos(k))+fsgvgat(k)*farea*saverad
      fsgnrow(ilmos(k))=fsgnrow(ilmos(k))+fsgngat(k)*farea*saverad
      fsggrow(ilmos(k))=fsggrow(ilmos(k))+fsgggat(k)*farea*saverad
      flgvrow(ilmos(k))=flgvrow(ilmos(k))+flgvgat(k)*farea*saverad
      flgnrow(ilmos(k))=flgnrow(ilmos(k))+flgngat(k)*farea*saverad
      flggrow(ilmos(k))=flggrow(ilmos(k))+flgggat(k)*farea*saverad
      hfsvrow(ilmos(k))=hfsvrow(ilmos(k))+hfsvgat(k)*farea*saverad
      hfsnrow(ilmos(k))=hfsnrow(ilmos(k))+hfsngat(k)*farea*saverad
      hfsgrow(ilmos(k))=hfsgrow(ilmos(k))+hfsggat(k)*farea*saverad
      hflvrow(ilmos(k))=hflvrow(ilmos(k))+hflvgat(k)*farea*saverad
      hflnrow(ilmos(k))=hflnrow(ilmos(k))+hflngat(k)*farea*saverad
      hflgrow(ilmos(k))=hflgrow(ilmos(k))+hflggat(k)*farea*saverad
      hmfvrow(ilmos(k))=hmfvrow(ilmos(k))+hmfvgat(k)*farea*saverad
      hmfnrow(ilmos(k))=hmfnrow(ilmos(k))+hmfngat(k)*farea*saverad
      hmfnrol(ilmos(k))=hmfnrol(ilmos(k))+hmfngat(k)*farea
      hfcnrow(ilmos(k))=hfcnrow(ilmos(k))+hfcngat(k)*farea*saverad
      pivfrow(ilmos(k))=pivfrow(ilmos(k))+pivfgat(k)*farea*saverad
      pivlrow(ilmos(k))=pivlrow(ilmos(k))+pivlgat(k)*farea*saverad
      pinrow (ilmos(k))=pinrow (ilmos(k))+pingat (k)*farea*saverad
      pigrow (ilmos(k))=pigrow (ilmos(k))+piggat (k)*farea*saverad
      qfgrow (ilmos(k))=qfgrow (ilmos(k))+qfggat (k)*farea*saverad
      qfnrow (ilmos(k))=qfnrow (ilmos(k))+qfngat (k)*farea*saverad
      qfvlrow(ilmos(k))=qfvlrow(ilmos(k))+qfvlgat(k)*farea*saverad
      qfvfrow(ilmos(k))=qfvfrow(ilmos(k))+qfvfgat(k)*farea*saverad
      rofrow (ilmos(k))=rofrow (ilmos(k))+rofgat (k)*farea*saverad
      rofrol (ilmos(k))=rofrol (ilmos(k))+rofgat (k)*farea*savebeg
      roforow(ilmos(k))=roforow(ilmos(k))+rofogat(k)*farea*saverad
      roforol(ilmos(k))=roforol(ilmos(k))+rofogat(k)*farea*savebeg
      rofsrow(ilmos(k))=rofsrow(ilmos(k))+rofsgat(k)*farea*saverad
      rofbrow(ilmos(k))=rofbrow(ilmos(k))+rofbgat(k)*farea*saverad
      rofvrow(ilmos(k))=rofvrow(ilmos(k))+rofvgat(k)*farea*saverad
      rofnrow(ilmos(k))=rofnrow(ilmos(k))+rofngat(k)*farea*saverad
      rovgrow(ilmos(k))=rovgrow(ilmos(k))+rovggat(k)*farea*saverad
      wtrvrow(ilmos(k))=wtrvrow(ilmos(k))+wtrvgat(k)*farea*saverad
      wtrnrow(ilmos(k))=wtrnrow(ilmos(k))+wtrngat(k)*farea*saverad
      wtrgrow(ilmos(k))=wtrgrow(ilmos(k))+wtrggat(k)*farea*saverad
      wtabrow(ilmos(k))=wtabrow(ilmos(k))+wtabgat(k)*farea
      ilmorow(ilmos(k))=ilmorow(ilmos(k))+ilmogat(k)*farea
      uerow  (ilmos(k))=uerow  (ilmos(k))+uegat  (k)*farea*saverad
      hblrow (ilmos(k))=hblrow (ilmos(k))+hblgat (k)*farea
      qfslrol(ilmos(k))=qfslrol(ilmos(k))+qfsgat (k)*farea*savebeg
      beglrol(ilmos(k))=beglrol(ilmos(k))+factadd   *farea*savebeg
      bwglrol(ilmos(k))=bwglrol(ilmos(k))+rofgat(k) *farea*savebeg
      !
      rof3hrol(ilmos(k))=rof3hrol(ilmos(k))+ &
                         rofgat (k)*farea*save3hr

      qfnrol (ilmos(k))=qfnrol (ilmos(k))+qfngat (k)*farea
      qfvfrol(ilmos(k))=qfvfrol(ilmos(k))+qfvfgat(k)*farea
    end do
    !
    !        * calculate wgl/wgf and invariant ignd fields.
    !
    do l=1,ignd
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        dzgrow (ilmos(k),l) = dzgrow (ilmos(k),l)+dlzwgat(k,l)*farea
        porgrow(ilmos(k),l) = porgrow(ilmos(k),l)+porggat(k,l)*farea
        fcaprow(ilmos(k),l) = fcaprow(ilmos(k),l)+thfcgat(k,l)*farea
        wgfrow (ilmos(k),l) = wgfrow (ilmos(k),l)+ &
                                 thicgat(k,l)*dlzwgat(k,l)*rhoice*farea
        wglrow (ilmos(k),l) = wglrow (ilmos(k),l)+ &
                                 thlqgat(k,l)*dlzwgat(k,l)*rhow*farea
      end do
    end do ! loop 410
    !
    !        * calculate diagnostic ican+1 fields to be used else where in physics.
    !
    do l=1,icanp1
      do k=1,nml
        if (flndrow(ilmos(k))>0.) then
          farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        fcanrow(ilmos(k),l) = fcanrow(ilmos(k),l)+fcangat(k,l)*farea
        lnz0row(ilmos(k),l) = lnz0row(ilmos(k),l)+lnz0gat(k,l)*farea
      end do
    end do ! loop 412
    !
    !        * calculation of soil moisture and bare soil fraction for dust source.
    !        * for purposes of dust generation, snow-covered bare ground treated
    !        * as "VEGETATION", ie no generation.
    !        * bound soil moisture fraction to take into account additional
    !        * ponded water stored in thlq(1).
    !
    do k=1,nml
      if (flndrow(ilmos(k))>0.) then
        farea=farerot(ilmos(k),jlmos(k))/flndrow(ilmos(k))
      else
        farea=0.
      end if

      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if

      if (porggat(k,1)>0.) then
        smf=max(0.,min((thlqgat(k,1)+thicgat(k,1))/porggat(k,1),1.))
      else
        smf=0.
      end if
      bsfrac (ilmos(k))=bsfrac (ilmos(k)) + bsf       *farea
      smfrac (ilmos(k))=smfrac (ilmos(k)) + smf       *farea
      gtrowl (ilmos(k))=gtrowl (ilmos(k)) + gtgat  (k)*farea
      snorowl(ilmos(k))=snorowl(ilmos(k)) + snogat (k)*farea
      cdml   (ilmos(k))=cdml   (ilmos(k)) + cdmgat (k)*farea
      fnrol  (ilmos(k))=fnrol  (ilmos(k)) + fngat  (k)*farea
      fcrol  (ilmos(k))=fcrol  (ilmos(k)) + fc     (k)*farea
      fgrol  (ilmos(k))=fgrol  (ilmos(k)) + fg     (k)*farea
      fcsrol (ilmos(k))=fcsrol (ilmos(k)) + fcs    (k)*farea
      fgsrol (ilmos(k))=fgsrol (ilmos(k)) + fgs    (k)*farea
    end do ! loop 415
    !
    do k=1,nml
      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if
      !
      if (bsfrac(ilmos(k))>0.) then
        farea=bsf/bsfrac(ilmos(k))
      else
        farea=0.
      end if
      !
      gtrowbs(ilmos(k)) = gtrowbs(ilmos(k)) + gtrowbsgat(k)*farea
      vmodsbsk          = sqrt( sfcubsgat(k)**2 + sfcvbsgat(k)**2 &
                               + gustgat(k)**2)
      vmodsbs(ilmos(k)) = vmodsbs(ilmos(k)) + vmodsbsk     *farea
      ustarbs(ilmos(k)) = ustarbs(ilmos(k)) + ustarbsgat(k)*farea
    end do
  end if
  !***********************************************************************
  !     * end land component.
  !***********************************************************************
  !
  !***********************************************************************
  !     * lakes component.
  !***********************************************************************
  !-----------------------------------------------------------------------
  if (iulak>0) then
    do i=il1,il2
      if (flkurow(i)==0.) then
        farerot(i,iulak)=0.
        gcrot  (i,iulak)=-999.
        gtrot  (i,iulak)=0.
        snorot (i,iulak)=0.
        bcsnrot(i,iulak)=0.
        anrot  (i,iulak)=0.
        tnrot  (i,iulak)=0.
        rhonrot(i,iulak)=0.
        refrot (i,iulak)=0.
        !
        luinrow(i)=0.
        luimrow(i)=0.
      else
        farerot(i,iulak)=flkurow(i)
      end if
    end do
    !
    !     * calculate indices for unresolved lakes (one tile !) gather/scatter
    !     * in mosaic framework.
    !
    ntstart = ntld+1
    ntend   = ntld+1
    call gatprep (ikmos,jkmos,farerot, &
                    nmk,ntstart,ntend,im,ilg,ilgm,il1,il2)
    !
    !-----------------------------------------------------------------------
    !       * initialize gathered work arrays for lakes, which
    !       * are in common with both land and ocean.
    !
    cdhgat=0.  ; cdmgat=0.  ; hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    qfxgat=0.  ; hflgat=0.  ; efgat=0.   ; qggat=0.   ; rofgat=0.
    sfctgat=0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0.
    smltgat=0. ; drgat=0.   ; zngat=0.   ; depbgat=0. ; fngat=0.
    rpregat=0. ; spcpgat=0. ; rhsigat=0. ; petgat=0.
    cszgat=0.  ; zrfmgat=0. ; zrfhgat=0. ; zdmgat=0.  ; zdhgat=0.
    fsdbgat=0. ; fsfbgat=0. ; fssbgat=0. ; csdbgat=0. ; csfbgat=0.
    fsvgat =0. ; fsigat =0. ; fdlgat =0. ; fsggat=0.  ; flggat=0.
    radjgat=0. ; rofngat=0. ; refgat =0. ; bcsngat=0. ; tzsgat=0.
    gtgat=0.   ; snogat=0.  ; rhongat=0. ; angat=0.   ; tngat=0.
    !
    !       * initialize lake-specific gathered work arrays.
    !
    flkugat=0. ; luingat=0. ; luimgat=0.
    hlakgat=0. ; llakgat=0. ; blakgat=0.
    ldmxgat=0. ; lzicgat=0.
    !----------------------------------------------------------------------
    if (nmk>0) then
#if defined (cslm)
!
        delugat=0. ; dtmpgat=0. ; expwgat=0. ; gredgat=0.
        rhomgat=0. ; t0lkgat=0. ; tkelgat=0. ; tlakgat=0.
        tcsngat=0. ; gsnogat=0.
        qlwavg=0.  ; alswgat=0. ; allwgat=0.
        fsgggat=0. ; flgggat=0. ; hfsggat=0. ; hflggat=0.
        hmfggat=0. ; hfcggat=0. ; fsgngat=0. ; flgngat=0.
        hfsngat=0. ; hflngat=0. ; hmfngat=0. ; hfcngat=0.
        piggat=0.  ; pingat=0.  ; qfggat=0.  ; qfngat=0.
        g0slgat=0. ; sniceh=0.  ; roficeh=0. ; tsed=0.
        rpcpgat=0. ; trpcgat=0. ; tspcgat=0.
        asvdgat=0. ; asidgat=0.
!
        nlklgat=0
!
        call cslmg (hlakgat,llakgat,blakgat,nlklgat, &
               tlakgat,t0lkgat,lzicgat,ldmxgat, &
               expwgat,dtmpgat,tkelgat,delugat,gredgat,rhomgat, &
               snogat,rhongat,tngat,angat,wsnogat, &
               fsvgat,fsigat,fdlgat,fsggat,flggat,cszgat, &
               ulgat,vlgat,tagat,qagat,rhoagat,padrgat,presgat, &
               zrfmgat,zrfhgat,zdmgat,zdhgat,rpcpgat, &
               trpcgat,spcpgat,tspcgat,rhsigat,radjgat, &
               asvdgat,asidgat,fsdbgat,fsfbgat,fssbgat, &
               refgat,bcsngat,depbgat, &
               ikmos,jkmos,nlklm,nmk,ilg,im,ilgm,nbs, &
               hlakrow,llakrow,blakrow,nlklrow, &
               tlakrow,t0lkrow,lzicrow,ldmxrow, &
               expwrow,dtmprow,tkelrow,delurow,gredrow,rhomrow, &
               snorot,rhonrot,tnrot,anrot,wsnorot, &
               fsvrot,fsirot,fdlrot,fsgrot,flgrot,cszrow, &
               ulrow,vlrow,tarow,qarow,rhoarow,padrrow,presrow, &
               zrfmrow,zrfhrow,zdmrow,zdhrow,rpcprow, &
               trpcrow,spcprow,tspcrow,rhsirow,radj, &
               asvdrot,asidrot,lfsdbrot,lfsfbrot,lfssbrot, &
               refrot,bcsnrot,depbrow)
!
       call classl(hlakgat, llakgat, blakgat, nlklgat, tlakgat, &
              t0lkgat, ldmxgat, lzicgat, sniceh,  roficeh, tsed, &
              expwgat, dtmpgat, tkelgat, delugat, gredgat, rhomgat, &
              snogat,  rhongat, tngat,   angat,   wsnogat, &
              cdhgat,  cdmgat,  hfsgat,  tfxgat, &
              hflgat,  qfsgat,  qfxgat,  petgat, &
              efgat,   gtgat,   qggat,   drgat,   tcsngat, gsnogat, &
              sfctgat, sfcugat, sfcvgat, sfcqgat, sfchgat, &
              qlwavg,  alswgat, allwgat, &
              fsgggat, flgggat, hfsggat, hflggat, hmfggat, hfcggat, &
              fsgngat, flgngat, hfsngat, hflngat, hmfngat, hfcngat, &
              piggat,  pingat,  qfggat,  qfngat, &
              rofngat, luingat, fngat,   g0slgat, &
              fsvgat,  fsigat,  fdlgat,  ulgat,   vlgat,   tagat, &
              qagat,   rhoagat, padrgat, presgat, cszgat, &
              zrfmgat, zrfhgat, zdmgat,  zdhgat,  rpcpgat, &
              trpcgat, spcpgat, tspcgat, rhsigat, radjgat, &
              asvdgat, asidgat, fsdbgat, fsfbgat, fssbgat, &
              refgat,  bcsngat, &
              ilgm, 1, nmk, jlat, nlklm, islfd, izref, itg, &
              ials, nbs, ISNOALB, igl, kount)
!
!       * calculation of other fields about to be scattered back.
!
        do k=1,nmk
          luimgat(k)  =lzicgat(k)*deni
        end do
!
        call cslms(tlakrow,t0lkrow,lzicrow,ldmxrow,expwrow, &
              dtmprow,tkelrow,delurow,gredrow,rhomrow, &
              luinrow,luimrow,wsnorot, &
              ikmos,jkmos,nlklm,nmk,ilg,im,ilgm, &
              tlakgat,t0lkgat,lzicgat,ldmxgat,expwgat, &
              dtmpgat,tkelgat,delugat,gredgat,rhomgat, &
              luingat,luimgat,wsnogat,nlklgat)
!
!       * calculate snowmelt, snowfall, runoff, emissivity and albedoes.
!       * note ! must do something about "PROPER" rofgat over ice
!       *       portion !
!
        do k=1,nmk
          emisgat(k)  =emsw*(1.-luingat(k)) + 1.*luingat(k)
          pcsngat (k) =spcpgat(k)*rhsigat(k)
          smltgat(k)  =(max(hmfngat(k),0.))/clhmlt
!
          salbgat(k,1)=alswgat(k)
          salbgat(k,2)=allwgat(k)
          salbgat(k,3)=allwgat(k)
          salbgat(k,4)=allwgat(k)
          csalgat(k,1)=alswgat(k)
          csalgat(k,2)=allwgat(k)
          csalgat(k,3)=allwgat(k)
          csalgat(k,4)=allwgat(k)
!
          rofgat(k)   = pregat(k)-qfsgat(k)
        end do
!
        gcgat(1:nmk)=-1.
!
        where (snogat(1:nmk)>0.)
          zngat (1:nmk)=snogat(1:nmk)/rhongat(1:nmk)
        else where
          zngat (1:nmk)=0.
        end where
        where (zngat(1:nmk)>zsnmin)
          tzsgat(1:nmk)=abs(-1./tcsngat(1:nmk)*gsnogat(1:nmk))
        else where
          tzsgat(1:nmk)=0.
        end where

        gcmin=-1.5
        gcmax=-0.5

        reff0 = reff0_land
        call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
               gcgat,reff0,delt,ilgm,1,nmk,gcmin,gcmax)
        call rdswet(snogat,wsnogat,refgat,gcgat,reff0,delt,ilgm,1,nmk)
        call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
               reff0,delt,zsnmin,zsnmax2,ilgm,1,nmk,gcmin,gcmax)
        call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
               rhongat,delt,zsnmin,zsnmax1,ilgm,1,nmk,gcmin,gcmax)
!
!       * lake diagnostic variables for cslm not in common with flake.
!       * these are the tile average, so farea=1.
!
        do k=1,nmk
           farea=1.
           fnlrow (ikmos(k))=fnlrow (ikmos(k)) + fngat(k)*farea*saverad
           fsglrow(ikmos(k))=fsglrow(ikmos(k)) + &
                        (fsgngat(k)+fsgggat(k))     *farea*saverad
           flglrow(ikmos(k))=flglrow(ikmos(k)) + &
                        (flgngat(k)+flgggat(k))     *farea*saverad
           hfslrow(ikmos(k))=hfslrow(ikmos(k)) + &
                        (hfsngat(k)+hfsggat(k))     *farea*saverad
           hfllrow(ikmos(k))=hfllrow(ikmos(k)) + &
                        (hflngat(k)+hflggat(k))     *farea*saverad
           hfclrow(ikmos(k))=hfclrow(ikmos(k)) + &
                        (hfcggat(k,1)+hfcngat(k))   *farea*saverad
           hmflrow(ikmos(k))=hmflrow(ikmos(k)) + &
                        (hmfngat(k)+hmfggat(k,1))   *farea*saverad
           pilrow (ikmos(k))=pilrow (ikmos(k)) + &
                        (pingat (k)+piggat (k))     *farea*saverad
           qflrow (ikmos(k))=qflrow (ikmos(k)) + &
                        (qfngat (k)+qfggat (k))     *farea*saverad
        end do
!
!       * lake diagnostic variables for cslm not in common with
!       * these are in common with "LAND" so aggregated average
!       * over land+lake, so normalized accordingly.
!
        do k=1,nmk
          fareaden=flndrow(ikmos(k))+flkurow(ikmos(k))
          if (flkurow(ikmos(k))>0. .and. fareaden>0.) then
             farea=farerot(ikmos(k),jkmos(k))/fareaden
           else
             farea=0.
           end if
!
           petrow (ikmos(k))=petrow (ikmos(k)) +petgat (k)*farea*saverad
        end do
#endif
#if defined (flake)
        do i=il1,il2
         if (lzicrow(i)>1.0e-9) then
            luinrow(i)=1.
          else
            luinrow(i)=0.
          end if
!
          if (luinrow(i)==1.) then
            gcrot(i,iulak)=1.
          else
            gcrot(i,iulak)=0.
          end if
        end do
!-----------------------------------------------------------------------
!       * initialize lake-specific gathered work arrays.
!
        lshpgat=0.   ; ltmxgat=0.   ; ltwbgat=0.   ; ltavgat=0.
        lticgat=0.   ; ltsngat=0.   ; lzsngat=0.
!
        tislgat=0.
!-----------------------------------------------------------------------
!       * obtain gathered fields.
!
        call flakeg (snogat,  gtgat,   angat,   rhongat, tngat, &
                refgat,  bcsngat, gcgat, &
                fsvgat,  fsigat,  fdlgat,  fsggat,  flggat, &
                hlakgat, llakgat, blakgat, &
                radjgat, lticgat, ltsngat, ldmxgat, ltavgat, &
                ltmxgat, ltwbgat, lshpgat, lzicgat, lzsngat, &
                snowgat, tagat,   ulgat,   vlgat,   presgat, &
                qagat,   thlgat, &
                vmodgat, gustgat, rhoagat, gtagat,  cszgat, &
                zrfmgat, zrfhgat, zdmgat,  zdhgat, &
                depbgat, rpregat, spcpgat, rhsigat, pregat, &
                fsdbgat, fsfbgat, csdbgat, csfbgat, &
                ikmos,   jkmos, &
                nmk,ilg,im,ilgm,nbs, &
                snorot,  gtrot,   anrot,   rhonrot, tnrot, &
                refrot,  bcsnrot, gcrot, &
                fsvrot,  fsirot,  fdlrot,  fsgrot,  flgrot, &
                hlakrow, llakrow, blakrow, &
                radj,    lticrow, ltsnrow, ldmxrow, ltavrow, &
                ltmxrow, ltwbrow, lshprow, lzicrow, lzsnrow, &
                sprerow, tarow,   ulrow,   vlrow,   presrow, &
                qarow,   thlrow, &
                vmodl,   gustrol, rhoarow, gtarow,  cszrow, &
                zrfmrow, zrfhrow, zdmrow,  zdhrow, &
                depbrow, rprerow, spcprow, rhsirow, prerow, &
                lfsdbrot,lfsfbrot,lcsdbrot,lcsfbrot)
!
!       * set snow-related "GAT" fields to zero over water.
!
        do k=1,nmk
          if (gcgat(k)==0.) then
            snogat (k)=0.
            bcsngat(k)=0.
            angat  (k)=0.
            tngat  (k)=0.
            rhongat(k)=0.
            refgat (k)=0.
          end if
        end do
!-----------------------------------------------------------------------
!       * define lake/ice specific "GAT" fields.
!
        do k=1,nmk
          if (gcgat(k)==1.) then
            luimgat(k)=luimrow(ikmos(k))/luinrow(ikmos(k)) ! value over ice-covered portion
          end if
        end do
!----------------------------------------------------------------
!       * calculate ground specific humidity over water/ice
!       * for use in oiflux11.
!
        call qglake(qggat, &
               gtgat, presgat, &
               delt,ilgm,1,nmk)
!----------------------------------------------------------------
!       * latent and sensible fluxes over lake water/ice.
!
        call oiflux11(hfsgat,  tfxgat,   hflgat,   qfsgat, &
                 qfxgat,  cdhgat,   cdmgat,   slimgat, &
                 sfctgat, sfcugat,  sfcvgat,  sfcqgat, &
                 sfchgat, drgat,    gcgat,    ulgat, &
                 vlgat,   vmodgat,  thlgat, &
                 tagat,   qagat,    presgat, &
                 gtgat,   qggat, &
                 zdmgat,  zdhgat,   zrfmgat, &
                 ilgm,1,nmk,jlat,islfd)
!----------------------------------------------------------------
        nice=0
        do k=1,nmk
          if (gcgat(k)==1.) then
            nice=nice+1
          end if
        end do
!-------------------------------------------------------------
!       * define surface emissivity.
!       * for lake ice, it is 0.99.
!       * also define evaporation efficiency and snow fraction
!       * consistent with flake.
!
        do k=1,nmk
          emisgat(k) = 0.99
          efgat  (k) = 1.
          if (lzsngat(k)>=1.e-5) then
            fngat(k) = 1.
          else
            fngat(k) = 0.
          end if
        end do
!--------------------------------------------------------------
!       * sublimation/deposition and snowfall change to sic and sno.
!       * also obtain initial "REF" and "BCSN" as usual. note
!       * that albedoes will be overwritten later on !
!
        if (nice>0) then

          call snosica(salbgat, csalgat, &
                  fsdbgat, fsfbgat, csdbgat, csfbgat, &
                  snogat,  tagat,   angat,   gcgat, &
                  gtagat,  luimgat, cszgat, &
                  rhongat, gtgat,   refgat,  bcsngat, &
                  ilgm,1,nmk,nbs,ISNOALB)
!
!         * need to add code here to calculate "FLING" this amount.
!
          call lakeprp (snogat,luimgat,rhongat, &
                   gcgat,snowgat,hflgat, &
                   delt,ilgm,1,nmk)
        end if
!
!       * ensure consistency between sno and {an,rhon}.
!
        do k=1,nmk
          if (snogat(k)<=0.) then
            angat  (k)=0.
            rhongat(k)=0.
            tngat  (k)=0.
            zngat  (k)=0.
            bcsngat(k)=0.
            refgat (k)=0.
          end if
        end do
!
!       * main flake calculations.
!
        call flake (ltsngat, lticgat, ltavgat, ltmxgat, ltwbgat, &
               lshpgat, lzsngat, lzicgat, ldmxgat, gtgat, &
               snogat,  angat,   salbgat, csalgat, zngat, &
               tislgat, smltgat, rofngat, rofgat,  luimgat, &
               pcsngat, &
               hlakgat, pregat,  qfsgat,  gcgat,   rhsigat, &
               snowgat, fsvgat,  fsigat,  fdlgat,  radjgat, &
               hfsgat,  hflgat,  vmodgat, cdmgat,  rhoagat, &
               rhongat, rpregat, spcpgat, &
               delt, rhow, tw, deni, nbs, ilgm, nmk)
!
!       * scatter back new fields from flake not done in "OCEANS".
!
        call flakes(lticrow,ltsnrow,ldmxrow,ltavrow,ltmxrow, &
               ltwbrow,lshprow,lzicrow,lzsnrow, &
               ikmos,jkmos,nmk,ilg,ilgm, &
               lticgat,ltsngat,ldmxgat,ltavgat,ltmxgat, &
               ltwbgat,lshpgat,lzicgat,lzsngat)
!
!       * define ice fields based on value of ice thickness compared
!       * to flake threshold:
!       * h_ice_min_flk  = 1.0e-9_ireals         , & ! minimum ice thickness [m]
!
        do k=1,nmk
          if (lzicgat(k)>1.0e-9) then
            luinrow(ikmos(k))=1.
            luimrow(ikmos(k))=luimgat(k)*luinrow(ikmos(k))
          else
            luinrow(ikmos(k))=0.
            luimrow(ikmos(k))=0.
          end if
        end do
!
!       * calculate tn and tzs.
!
        do k=1,nmk
!
          if (snogat(k)<=0.) then
            angat  (k)=0.
            rhongat(k)=0.
            tngat  (k)=0.
            zngat  (k)=0.
            bcsngat(k)=0.
            refgat (k)=0.
          end if
!
          if (gcgat(k)==1. .and. zngat(k)>zsnmin) then
            tngat(k) = ltsngat(k)
            tzsgat(k) = abs( (tislgat(k)-gtgat(k))/ &
                         min(2.e-1,zngat(k)))
          else
            tzsgat(k) = 0.
          end if
        end do

        gcmin=0.5
        gcmax=1.5

        reff0 = reff0_land
        call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
               gcgat,reff0,delt,ilgm,1,nmk,gcmin,gcmax)
        call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
               reff0,delt,zsnmin,zsnmax2,ilgm,1,nmk,gcmin,gcmax)
        call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
               rhongat,delt,zsnmin,zsnmax1,ilgm,1,nmk,gcmin,gcmax)
#endif
      !
      !       * the following loops are scattered in "GAT" space because
      !       * they are output diagnostic fields and need no
      !       * associated rot arrays.
      !
      do k=1,nmk
        farea=farerot(ikmos(k),jkmos(k))
        cdhrow (ikmos(k))=cdhrow (ikmos(k))+cdhgat (k)*farea
        cdmrow (ikmos(k))=cdmrow (ikmos(k))+cdmgat (k)*farea
        hfsrol (ikmos(k))=hfsrol (ikmos(k))+hfsgat (k)*farea
        tfxrow (ikmos(k))=tfxrow (ikmos(k))+tfxgat (k)*farea
        hflrol (ikmos(k))=hflrol (ikmos(k))+hflgat (k)*farea
        qfsrol (ikmos(k))=qfsrol (ikmos(k))+qfsgat (k)*farea
        qfxrow (ikmos(k))=qfxrow (ikmos(k))+qfxgat (k)*farea
        efrow  (ikmos(k))=efrow  (ikmos(k))+efgat  (k)*farea
        qgrow  (ikmos(k))=qgrow  (ikmos(k))+qggat  (k)*farea
        sfctrow(ikmos(k))=sfctrow(ikmos(k))+sfctgat(k)*farea
        sfcurow(ikmos(k))=sfcurow(ikmos(k))+sfcugat(k)*farea
        sfcvrow(ikmos(k))=sfcvrow(ikmos(k))+sfcvgat(k)*farea
        sfcqrow(ikmos(k))=sfcqrow(ikmos(k))+sfcqgat(k)*farea
        sfchrow(ikmos(k))=sfchrow(ikmos(k))+sfchgat(k)*farea
        drrow  (ikmos(k))=drrow  (ikmos(k))+drgat  (k)*farea*saverad
        fnrow  (ikmos(k))=fnrow  (ikmos(k))+fngat  (k)*farea*saverad
        znrol  (ikmos(k))=znrol  (ikmos(k))+zngat  (k)*farea
        !         rofrol (ikmos(k))=rofrol (ikmos(k))+rofgat (k)*farea
        smltrol(ikmos(k))=smltrol(ikmos(k))+smltgat(k)*farea
        !
        !         * energy and water balances.
        !
        factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
        begrol (ikmos(k))=begrol (ikmos(k))+factadd  *farea*saverad
        !         bwgrol (ikmos(k))=bwgrol (ikmos(k))+rofgat(k)*farea*saverad
        begkrol(ikmos(k))=begkrol(ikmos(k))+factadd        *savebeg
        bwgkrol(ikmos(k))=bwgkrol(ikmos(k))+rofgat(k)      *savebeg
      end do
      !
      call oceans (snorot,  gtrot,   anrot,  tnrot, &
                     rhonrot, bcsnrot, refrot, emisrot, &
                     cdmrot,  qgrot,   hfsrot, qfsrot, fnrot, &
                     salbrot, csalrot, &
                     ikmos,   jkmos, &
                     nmk,ilg,im,ilgm,nbs, &
                     snogat,  gtgat,   angat,  tngat, &
                     rhongat, bcsngat, refgat, emisgat, &
                     cdmgat,  qggat,   hfsgat, qfsgat, fngat, &
                     salbgat, csalgat)
      !--------------------------------------------------------------
      !       * accumulate the remaining fields over mosaic tiles.
      !
      !       * the first two loops are done in "ROT" space because
      !       * the actual rot values are saved to the restart.
      !
      do ib=1,nbs
        do m=ntld+1,ntld+1
          do i=il1,il2
            salbrol(i,ib) = salbrol(i,ib) + salbrot(i,m,ib)*farerot(i,m)
            csalrol(i,ib) = csalrol(i,ib) + csalrot(i,m,ib)*farerot(i,m)
          end do
        end do
      end do
      !
      do m=ntld+1,ntld+1
        do i=il1,il2
          snorow (i) = snorow (i) + snorot (i,m)*farerot(i,m)
          gtrow  (i) = gtrow  (i) + gtrot  (i,m)*farerot(i,m)
          anrow  (i) = anrow  (i) + anrot  (i,m)*farerot(i,m)
          tnrow  (i) = tnrow  (i) + tnrot  (i,m)*farerot(i,m)
          rhonrow(i) = rhonrow(i) + rhonrot(i,m)*farerot(i,m)
          refrow (i) = refrow (i) + refrot (i,m)*farerot(i,m)
          bcsnrow(i) = bcsnrow(i) + bcsnrot(i,m)*farerot(i,m)
          emisrow(i) = emisrow(i) + emisrot(i,m)*farerot(i,m)
        end do
      end do
      !----------------------------------------------------------
    end if ! nmk>0
  end if ! iulak>0
  !==============================================================
  if (irlwt>0 .and. irlic>0) then
    do i=il1,il2
      if (flkrrow(i)==0.) then
        farerot(i,irlwt)=0.
        farerot(i,irlic)=0.
        gcrot  (i,irlwt)=-999.
        gcrot  (i,irlic)=-999.
        gtrot  (i,irlwt)=0.
        gtrot  (i,irlic)=0.
        snorot (i,irlwt)=0.
        snorot (i,irlic)=0.
        bcsnrot(i,irlwt)=0.
        bcsnrot(i,irlic)=0.
        anrot  (i,irlwt)=0.
        anrot  (i,irlic)=0.
        tnrot  (i,irlwt)=0.
        tnrot  (i,irlic)=0.
        rhonrot(i,irlwt)=0.
        rhonrot(i,irlic)=0.
        refrot (i,irlwt)=0.
        refrot (i,irlic)=0.
      else
        if (lrinrow(i)==1.) then
          farerot(i,irlwt)=0.
          farerot(i,irlic)=flkrrow(i)
          gcrot(i,irlwt)=-999.
          gcrot(i,irlic)=1.
          gtrot(i,irlwt)=gtfsw
        else if (lrinrow(i)<1. .and. lrinrow(i)>0.) then
          farerot(i,irlwt)=(1.-lrinrow(i))*flkrrow(i)
          farerot(i,irlic)=lrinrow(i)*flkrrow(i)
          gcrot(i,irlwt)=0.
          gcrot(i,irlic)=1.
        else
          farerot(i,irlwt)=flkrrow(i)
          farerot(i,irlic)=0.
          gcrot(i,irlwt)=0.
          gcrot(i,irlic)=-999.
          gtrot(i,irlic)=gtfsw
        end if
        !
        if (farerot(i,irlwt)<0. .or. farerot(i,irlwt)>1.) then
          print *, '0N,I,FLKR,LRIN,FARE = ',n,i,flkrrow(i), &
                  lrinrow(i),farerot(i,irlwt)
          call xit('SFCPROC2',-7)
        end if
        !
        if (farerot(i,irlic)<0. .or. farerot(i,irlic)>1.) then
          print *, '0N,I,FLKR,LRIN,FARE = ',n,i,flkrrow(i), &
                  lrinrow(i),farerot(i,irlic)
          call xit('SFCPROC2',-8)
        end if
      end if
    end do
    !
    !     * calculate indices for resolved lakes gather/scatter
    !     * in mosaic framework.
    !
    ntstart = ntld+2
    ntend   = ntld+ntlk
    call gatprep (ikmos,jkmos,farerot, &
                    nmk,ntstart,ntend,im,ilg,ilgm,il1,il2)
    !
    if (nmk>0) then
      ! *** add relevent code here.
    end if ! nmk>0
  end if ! irlwt,irlic>0
  !=======================================================================
  !***********************************************************************
  !     * end lakes component.
  !***********************************************************************
  !
  !***********************************************************************
  !     * water/ice component.
  !***********************************************************************
  !-----------------------------------------------------------------------
  !     * calculate indices for water gather/scatter in mosaic framework.
  !
  ntstart = ntld+ntlk+1
  ntend   = im
  call gatprep (iwmos,jwmos,farerot, &
                    nmw,ntstart,ntend,im,ilg,ilgm,il1,il2)
  !
  if (nmw>0) then
    !-----------------------------------------------------------------------
    !       * initialize gathered work arrays for this routine, which
    !       * are in common with land.
    !
    cdhgat=0.  ; cdmgat=0.  ; hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    qfxgat=0.  ; hflgat=0.  ; efgat=0.   ; qggat=0.   ; rofgat=0.
    sfctgat=0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0.
    zngat=0.   ; smltgat=0. ; fngat=0.   ; drgat=0.  ; depbgat=0.
    spcpgat=0. ; rhsigat=0. ; tzsgat=0.  ; wtrngat=0.; wtrggat=0.
    rofngat=0.
    zrfmgat=0. ; zrfhgat=0. ; zdmgat=0.  ; zdhgat=0.
    fsdbgat=0. ; fsfbgat=0. ; csdbgat=0. ; csfbgat=0.
    !
    !       * initialize output-only arrays
    !
    vmodso=0.
    !
    !       * initialize ocean-specific gathered work arrays.
    !
    vmodsogat=0.; tislgat=0.; hseagat=0. ; slimgat=0.
    !-----------------------------------------------------------------------
    !       * obtain gathered fields.
    !
    call oceang (snogat,  gtgat,   angat,   rhongat, tngat, &
                     refgat,  bcsngat, gcgat, &
                     snowgat, tagat, &
                     ulgat,   vlgat,   cszgat,  presgat, &
                     fsggat,  flggat,  qagat,   thlgat, &
                     vmodgat, gustgat, &
                     zrfmgat, zrfhgat, zdmgat,  zdhgat, &
                     depbgat,  spcpgat,  rhsigat,  pregat, &
                     fsdbgat, fsfbgat, csdbgat, csfbgat, &
                     wrkagat, wrkbgat, cldtgat, &
                     iwmos,   jwmos, &
                     nmw,ilg,im,ilgm,nbs, &
                     snorot,  gtrot,   anrot,   rhonrot, tnrot, &
                     refrot,  bcsnrot, gcrot, &
                     sprerow, tarow, &
                     ulrow,   vlrow,   cszrow,  presrow, &
                     fsgrot,  flgrot,  qarow,   thlrow, &
                     vmodl,   gustrol, &
                     zrfmrow, zrfhrow, zdmrow,  zdhrow, &
                     depbrow,  spcprow,  rhsirow,  prerow, &
                     lfsdbrot,lfsfbrot,lcsdbrot,lcsfbrot, &
                     wrkarol, wrkbrol, cldtrol)
    !-----------------------------------------------------------------------
    !       * set snow-related "GAT" fields to zero over water.
    !
    do k=1,nmw
      if (gcgat(k)==0. .or. gcgat(k)==-999.) then
        snogat (k)=0.
        bcsngat(k)=0.
        angat  (k)=0.
        tngat  (k)=0.
        rhongat(k)=0.
        refgat (k)=0.
      end if
    end do
    !
    !       * define ocean/ice specific "GAT" fields.
    !       * "WCAPGAT" ={0.,1.} controls whether sufficient
    !       * fetch exists for whitecaps to contribute to
    !       * ocean albedoes. this is used only in "OCNALB".
    !
    do k=1,nmw
      if (gcgat(k)==1.) then
        sicgat   (k)=sicrow (iwmos(k))/sicnrow(iwmos(k)) ! value over ice-covered portion
        gtagat   (k)=gtarow(iwmos(k))
        wcapgat  (k)=0.
      else if (gcgat(k)==0.) then
        sicgat   (k)=0.
        gtagat   (k)=gtgat(k)
        if (sicnrow(iwmos(k))>sicn_crt) then
          wcapgat(k)=0.
        else
          wcapgat(k)=1.
        end if
      else
        fare=farerot(iwmos(k),jwmos(k))
        if (fare/=0.) then
          !
          !             * something is wrong in consistency between gcgat and fare.
          !
          print *, '0NMW,K,IWMOS,JWMOS,GC,FARE,SICN =',nmw,k, &
                    iwmos(k),jwmos(k),gcgat(k),fare, &
                    sicnrow(iwmos(k))
          call xit('SFCPROC2',-9)
        end if
      end if
    end do
    !----------------------------------------------------------------
    !       * hydrology preparation over water/ice.
    !
    call oifprp10(snogat,  efgat,   qggat,  angat, rhongat, &
                      snowgat, gtgat,   gcgat,  presgat, &
                      delt,ilgm,1,nmw)
    !----------------------------------------------------------------
    !       * latent and sensible fluxes over water/sea-ice.
    !
    call oiflux11(hfsgat,  tfxgat,   hflgat,   qfsgat, &
                      qfxgat,  cdhgat,   cdmgat,   slimgat, &
                      sfctgat, sfcugat,  sfcvgat,  sfcqgat, &
                      sfchgat, drgat,    gcgat,    ulgat, &
                      vlgat,   vmodgat,  thlgat, &
                      tagat,   qagat,    presgat, &
                      gtgat,   qggat, &
                      zdmgat,  zdhgat,   zrfmgat, &
                      ilgm,1,nmw,jlat,islfd)
    !----------------------------------------------------------------
    !        * lim2 sensitivity fields.
    !
    nice=0
    do k=1,nmw
      if (gcgat(k)==1.) then
        nice=nice+1
      end if
    end do
    !
    !       * albedoes over ice.
    !
    if (nice>0) then
      call snosica(salbgat, csalgat, &
                       fsdbgat, fsfbgat, csdbgat, csfbgat, &
                       snogat,  tagat,   angat,   gcgat, &
                       gtagat,  sicgat,  cszgat, &
                       rhongat, gtgat,   refgat,  bcsngat, &
                       ilgm,1,nmw,nbs,ISNOALB)
    end if
    !
    !       * obtain some water-specific fields.
    !
    nwat=0
    do k=1,nmw
      if (gcgat(k)==0.) then
        nwat=nwat+1
        vmodsogat(k)=sqrt( sfcugat(k)**2 + sfcvgat(k)**2 + &
                          gustgat(k)**2)
        !
      end if
      vmodsogat(k)=max(vmodsogat(k),0.1)
    end do
    !
    !       * albedoes over water.
    !
    if (nwat>0) then
      call ocnalb(salbgat,   csalgat, &
                      wrkagat,   wrkbgat, &
                      vmodsogat, cldtgat, cszgat, &
                      gcgat,     wcapgat, gtgat, &
                      fsdbgat,   fsfbgat, csdbgat, csfbgat, &
                      ilgm,1,nmw,nbs,ISNOALB,ksalb)
    end if
    !-------------------------------------------------------------
    !       * define surface emissivity.
    !       * surface emissivity is based on surface wind over open ocean.
    !       * for seaice, it is 0.97 following cesm1.
    !
    do k=1,nmw
      if (gcgat(k) == 0.) then
        x          =  1.0 / (1.0 + vmodsogat(k))
        emisgat(k) = max (min (1.008 - 0.029 * x + &
                         0.015 * x * x - 0.04196 * &
                         (1.017 - 0.008 * vmodsogat(k)), 1.0), 0.95)
      else
        emisgat(k) = 0.97
      end if
    end do
    !-------------------------------------------------------------------------
    !       * sea-ice thermodynamics.
    !       * ground energy balance, ground temperature update and
    !       * thermodynamic sea-ice model over sea-ice.
    !
    if (nice>0) then
      call oifpst10(gtgat,   snogat,  sicgat, &
                        zngat,   angat,   gcgat, &
                        gtagat,  hseagat, &
                        hfsgat,  hflgat,  fsggat,  flggat, &
                        smltgat, &
                        wtrggat, wtrngat, tislgat, rhongat, &
                        rofngat, fngat, &
                        delt,ilgm,1,nmw)
    end if
    !
    do k=1,nmw
      pcsngat(k)=spcpgat(k)*rhsigat(k)
      !
      !         * ensure consistency between sno and {an,rhon}.
      !
      if (snogat(k)<=0.) then
        angat  (k)=0.
        rhongat(k)=0.
      end if
      !
      !         * calculate tn and tzs.
      !
      if (gcgat(k)==1. .and. zngat(k)>zsnmin) then
        tngat (k) = 0.50*(tislgat(k)+gtgat(k))
        tzsgat(k) = abs( (tislgat(k)-gtgat(k))/ &
                        min(2.e-1,zngat(k)))
      else
        tngat (k)=0.
        tzsgat(k)=0.
      end if
    end do

    gcmin=0.5
    gcmax=1.5

    reff0 = reff0_sea
    call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
                    gcgat,reff0,delt,ilgm,1,nmw,gcmin,gcmax)
    call rdswet_seaice(snogat,rhongat,refgat,gcgat,gtgat, &
                           reff0,delt,ilgm,1,nmw,gcmin,gcmax)
    call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
                    reff0,delt,zsnmin,zsnmax2,ilgm,1,nmw,gcmin,gcmax)
    call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
                    rhongat,delt,zsnmin,zsnmax1,ilgm,1,nmw, &
                    gcmin,gcmax)
    !--------------------------------------------------------------
    !--------------------------------------------------------------
    !       * do the scattering/accumulation over the ocean points.
    !
    call oceans (snorot,  gtrot,   anrot,  tnrot, &
                     rhonrot, bcsnrot, refrot, emisrot, &
                     cdmrot,  qgrot,   hfsrot, qfsrot, fnrot, &
                     salbrot, csalrot, &
                     iwmos,   jwmos, &
                     nmw,ilg,im,ilgm,nbs, &
                     snogat,  gtgat,   angat,  tngat, &
                     rhongat, bcsngat, refgat, emisgat, &
                     cdmgat,  qggat,   hfsgat, qfsgat, fngat, &
                     salbgat, csalgat)
    !----------------------------------------------------------
    !       * accumulate over mosaic tiles.
    !
    !       * first, the fields that have contributions
    !       * coming from lakes and water/ice.
    !
    !       * the first two loops are done in "ROT" space because
    !       * the actual rot values are saved to the restart.
    !
    do ib=1,nbs
      do m=ntld+ntlk+1,im
        do i=il1,il2
          salbrol(i,ib) = salbrol(i,ib) + salbrot(i,m,ib)*farerot(i,m)
          csalrol(i,ib) = csalrol(i,ib) + csalrot(i,m,ib)*farerot(i,m)
        end do
      end do
    end do
    !
    do m=ntld+ntlk+1,im
      do i=il1,il2
        snorow (i) = snorow (i) + snorot (i,m)*farerot(i,m)
        gtrow  (i) = gtrow  (i) + gtrot  (i,m)*farerot(i,m)
        anrow  (i) = anrow  (i) + anrot  (i,m)*farerot(i,m)
        tnrow  (i) = tnrow  (i) + tnrot  (i,m)*farerot(i,m)
        rhonrow(i) = rhonrow(i) + rhonrot(i,m)*farerot(i,m)
        refrow (i) = refrow (i) + refrot (i,m)*farerot(i,m)
        bcsnrow(i) = bcsnrow(i) + bcsnrot(i,m)*farerot(i,m)
        emisrow(i) = emisrow(i) + emisrot(i,m)*farerot(i,m)
      end do
    end do
    !
    !       * the remaining loops are done in "GAT" space because
    !       * they are output diagnostic fields and need no
    !       * associated rot arrays.
    !
    do k=1,nmw
      farea=farerot(iwmos(k),jwmos(k))
      cdhrow (iwmos(k)) = cdhrow (iwmos(k)) + cdhgat (k)*farea
      cdmrow (iwmos(k)) = cdmrow (iwmos(k)) + cdmgat (k)*farea
      hfsrol (iwmos(k)) = hfsrol (iwmos(k)) + hfsgat (k)*farea
      tfxrow (iwmos(k)) = tfxrow (iwmos(k)) + tfxgat (k)*farea
      hflrol (iwmos(k)) = hflrol (iwmos(k)) + hflgat (k)*farea
      qfsrol (iwmos(k)) = qfsrol (iwmos(k)) + qfsgat (k)*farea
      qfxrow (iwmos(k)) = qfxrow (iwmos(k)) + qfxgat (k)*farea
      efrow  (iwmos(k)) = efrow  (iwmos(k)) + efgat  (k)*farea
      qgrow  (iwmos(k)) = qgrow  (iwmos(k)) + qggat  (k)*farea
      sfctrow(iwmos(k)) = sfctrow(iwmos(k)) + sfctgat(k)*farea
      sfcurow(iwmos(k)) = sfcurow(iwmos(k)) + sfcugat(k)*farea
      sfcvrow(iwmos(k)) = sfcvrow(iwmos(k)) + sfcvgat(k)*farea
      sfcqrow(iwmos(k)) = sfcqrow(iwmos(k)) + sfcqgat(k)*farea
      sfchrow(iwmos(k)) = sfchrow(iwmos(k)) + sfchgat(k)*farea
      hsearol(iwmos(k))=hsearol(iwmos(k))+hseagat(k)*      savebeg
      fnrow  (iwmos(k))=fnrow  (iwmos(k))+fngat  (k)*farea*saverad
      znrol  (iwmos(k))=znrol  (iwmos(k))+zngat  (k)*farea
      smltrol(iwmos(k))=smltrol(iwmos(k))+smltgat(k)*farea
      wtrnrow(iwmos(k))=wtrnrow(iwmos(k))+wtrngat(k)*farea*saverad
      wtrgrow(iwmos(k))=wtrgrow(iwmos(k))+wtrggat(k)*farea*saverad
      if (fwatrow(iwmos(k))>0.) then
        fareat=farerot(iwmos(k),jwmos(k))/fwatrow(iwmos(k))
      else
        fareat=0.
      end if
      cdmnl  (iwmos(k)) = cdmnl  (iwmos(k)) + cdmgat (k)*fareat
      vmodso (iwmos(k)) = vmodso (iwmos(k)) + vmodsogat(k)*fareat
      !
      !         * energy and water balances.
      !
      pme      = pregat(k)-qfsgat(k)
      factadd  = fsggat(k)+flggat(k)-hfsgat(k)-hflgat(k)
      !
      begrol (iwmos(k))=begrol (iwmos(k))+factadd   *farea*saverad
      !         bwgrol (iwmos(k))=bwgrol (iwmos(k))+pme       *farea*saverad
      if (gcgat(k)==1.) then
        begirol(iwmos(k))=begirol(iwmos(k))+factadd         *savebeg
        bwgirol(iwmos(k))=bwgirol(iwmos(k))+pme             *savebeg
        !
        !          * lim2 sensitivity field (seaice only !).
        !
        slimfac   = -sphair*slimgat(k) - &
                       (clhmlt+clhvap)*slimgat(k)* &
                       (clhmlt+clhvap)*qggat(k)/ &
                       (rgasv*(gtgat(k)**2))
        slimshfac = -sphair*slimgat(k)
        slimlhfac = -(clhmlt+clhvap)*slimgat(k)* &
                       (clhmlt+clhvap)*qggat(k)/ &
                       (rgasv*(gtgat(k)**2))
        slimrol(iwmos(k))=slimrol(iwmos(k))+ slimfac        *savebeg
        slimrsh(iwmos(k))=slimrsh(iwmos(k))+ slimshfac      *savebeg
        slimrlh(iwmos(k))=slimrlh(iwmos(k))+ slimlhfac      *savebeg
        !
      else if (gcgat(k)==0.) then
        qfsorol(iwmos(k))=qfsorol(iwmos(k))+qfsgat (k)      *savebeg
        begorol(iwmos(k))=begorol(iwmos(k))+factadd         *savebeg
        bwgorol(iwmos(k))=bwgorol(iwmos(k))+pme             *savebeg
      end if
      drrow  (iwmos(k)) = drrow  (iwmos(k)) + drgat(k)*farea*saverad
    end do
  end if ! nmw>0
  !-----------------------------------------------------------------
  !     * set lower bound to ground temperature over open water (gtfsw).
  !     * there may have been an inconsistency between gc and gt for
  !     * points where ground-cover changes between adjacent months, in
  !     * that interpolated value of gt used with gc=0 was partly based
  !     * on "COLD" (i.e. temperatures less than gtfsw) values in "AN"
  !     * file of adjacent mid-month which had sea-ice cover.
  !     * update gta.
  !
  do il=il1,il2
    gtrot(il,iowat)=max(gtrot(il,iowat),gtfsw)
    gtarow(il)=gtarow(il)+(gtrot(il,iosic)-gtarow(il))*delt/daylnt
  end do
  !***********************************************************************
  !     * end water/ice component.
  !***********************************************************************
  !========================================================================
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

end module sfcproc2_mod
