subroutine classa(fc,     fg,     fcs,    fgs,    alvscn, alircn, &
                        alvsg,  alirg,  alvscs, alircs, alvssn, alirsn, &
                        alvsgc, alirgc, alvssc, alirsc, trvscn, trircn, &
                        trvscs, trircs, fsvf,   fsvfs, &
                        raican, raicns, snocan, snocns, frainc, fsnowc, &
                        fraics, fsnocs, disp,   disps,  zomlnc, zomlcs, &
                        zoelnc, zoelcs, zomlng, zomlns, zoelng, zoelns, &
                        chcap,  chcaps, cmassc, cmascs, cwlcap, cwfcap, &
                        cwlcps, cwfcps, rc,     rcs,    rbcoef, froot, &
                        froots, zplimc, zplimg, zplmcs, zplmgs, zsnow, &
                        wsnow,  alvs,   alir,   htcc,   htcs,   htc, &
                        altg,   alsno,  trsnowc,trsnowg, &
                        wtrc,   wtrs,   wtrg,   cmai,   fsnow, &
                        fcanmx, zoln,   alvsc,  alirc,  paimax, paimin, &
                        cwgtmx, zrtmax, rsmin,  qa50,   vpda,   vpdb, &
                        psiga,  psigb,  paidat, hgtdat, acvdat, acidat, &
                        asvdat, asidat, agvdat, agidat, &
                        algwv,  algwn,  algdv,  algdn, &
                        thliq,  thice,  tbar,   rcan,   sncan,  tcan, &
                        growth, sno,    tsnow,  rhosno, albsno, zblend, &
                        z0oro,  snolim, zplmg0, zplms0, &
                        fcloud, ta,     vpd,    rhoair, coszs, &
                        fsdb, fsfb, refsno, bcsno, &
                        qswinv, radj,   dlon,   rhosni, delz,   delzw, &
                        zbotw,  thpor,  thlmin, psisat, bi,     psiwlt, &
                        hcps,   isand, &
                        fcancmx,ictem,  ictemmod, rmatc, &
                        ailc,   paic,   l2max,  nol2pfts, slaic, &
                        ailcg,  ailcgs, fcanc,  fcancs, &
                        iday,   ilg,    il1,    il2, nbs, &
                        jl,n,   ic,     icp1,   ig,     idisp,  izref, &
                        iwf,    ipai,   ihgt,   ialc,   ials,   ialg, &
                        isnoalb)
  !
  !     * feb 09/15 - d.verseghy. new version for gcm18 and class 3.6:
  !     *                         - {algwv,algwn,algdv,algdn} are passed
  !     *                           in (originating in classb) and then
  !     *                           passed into gralb, instead of
  !     *                           {algwet,algdry}.
  !     * nov 16/13 - j.cole.     final version for gcm17:
  !     *                         - pass "RHOSNO"in to snoalba to
  !     *                           calculate the proper bc mixing ratio
  !     *                           in snow.
  !     * nov 14/11 - m.lazare.   implement ctem support, primarily
  !     *                         involving additional fields to pass
  !     *                         in/out of new aprep routine. this
  !     *                         includes new input array "PAIC".
  !     * nov 30/06 - d.verseghy. convert radj to regular precision.
  !     * apr 13/06 - d.verseghy. separate ground and snow albedos for
  !     *                         open and canopy-covered areas; keep
  !     *                         fsnow as output array.
  !     * apr 06/06 - d.verseghy. introduce modelling of wsnow.
  !     * mar 14/05 - d.verseghy. rename scan to sncan (reserved name
  !     *                         in f90); change snolim from constant
  !     *                         to variable.
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * dec 05/02 - d.verseghy. new parameters for aprep.
  !     * jul 31/02 - d.verseghy. modifications associated with new
  !     *                         calculation of stomatal resistance.
  !     *                         shortened class3 common block.
  !     * jul 23/02 - d.verseghy. modifications to move addition of air
  !     *                         to canopy mass into aprep; shortened
  !     *                         class4 common block.
  !     * mar 18/02 - d.verseghy. new calls to all subroutines to enable
  !     *                         assignment of user-specified values to
  !     *                         albedos and vegetation properties; new
  !     *                         "CLASS8" common block; move calculation
  !     *                         of "FCLOUD" into class driver.
  !     * sep 19/00 - d.verseghy. pass additional arrays to aprep in common
  !     *                         block class7, for calculation of new
  !     *                         stomatal resistance coefficients used
  !     *                         in tprep.
  !     * apr 12/00 - d.verseghy. rcmin now varies with vegetation type:
  !     *                         pass in background array "RCMINX".
  !     * dec 16/99 - d.verseghy. add "XLEAF" array to class7 common block
  !     *                         and calculation of leaf dimension parameter
  !     *                         "DLEAF" in aprep.
  !     * nov 16/98 - m.lazare.   "DLON" now passed in and used directly
  !     *                         (instead of inferring from "LONSL" and
  !     *                         "ILSL" which used to be passed) to pass
  !     *                         to aprep to calculate growth index. this
  !     *                         is done to make the physics plug compatible
  !     *                         for use with the rcm which does not have
  !     *                         equally-spaced longitudes.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         modifications to allow for variable
  !     *                         soil permeable depth.
  !     * sep 27/96 - d.verseghy. class - version 2.6.
  !     *                         fix bug to calculate ground albedo
  !     *                         under canopies as well as over bare
  !     *                         soil.
  !     * jan 02/96 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics.
  !     *                         also, pass idisp to subroutine aprep.
  !     * aug 30/95 - d.verseghy. class - version 2.4.
  !     *                         variable surface detention capacity
  !     *                         implemented.
  !     * aug 16/95 - d.verseghy. three new arrays to complete water
  !     *                         balance diagnostics.
  !     * oct 14/94 - d.verseghy. class - version 2.3.
  !     *                         revise calculation of fcloud to
  !     *                         handle cases where incoming solar
  !     *                         radiation is zero at low sun angles.
  !     * nov 24/92 - m.lazare.   class - version 2.1.
  !     *                         modified for multiple latitudes.
  !     * oct 13/92 - d.verseghy/m.lazare. revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. visible and near-ir albedos and
  !     *                         transmissivities for components of
  !     *                         land surface.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer :: iday !<
  integer :: ilg !<
  integer :: il1 !<
  integer :: il2 !<
  integer :: jl !<
  integer :: ic !<
  integer :: icp1 !<
  integer :: ig !<
  integer :: idisp !<
  integer :: izref !<
  integer :: iwf !<
  integer :: ipai !<
  integer :: ihgt !<
  integer :: ialc !<
  integer :: ials !<
  integer :: ialg !<
  integer :: i !<
  integer :: j !<
  integer :: n !<
  integer :: nbs !<
  integer :: isnoalb !<
  !
  !     * output arrays.
  !
  real :: fc    (ilg) !<
  real :: fg    (ilg) !<
  real :: fcs   (ilg) !<
  real :: fgs   (ilg) !<
  real :: alvscn(ilg) !<
  real :: alircn(ilg) !<
  real :: alvsg (ilg) !<
  real :: alirg (ilg) !<
  real :: alvscs(ilg) !<
  real :: alircs(ilg) !<
  real :: alvssn(ilg) !<
  real :: alirsn(ilg) !<
  real :: alvsgc(ilg) !<
  real :: alirgc(ilg) !<
  real :: alvssc(ilg) !<
  real :: alirsc(ilg) !<
  real :: trvscn(ilg) !<
  real :: trircn(ilg) !<
  real :: trvscs(ilg) !<
  real :: trircs(ilg) !<
  real :: fsvf  (ilg) !<
  real :: fsvfs (ilg) !<
  real :: raican(ilg) !<
  real :: raicns(ilg) !<
  real :: snocan(ilg) !<
  real :: snocns(ilg) !<
  real :: frainc(ilg) !<
  real :: fsnowc(ilg) !<
  real :: fraics(ilg) !<
  real :: fsnocs(ilg) !<
  real :: disp  (ilg) !<
  real :: disps (ilg) !<
  real :: zomlnc(ilg) !<
  real :: zomlcs(ilg) !<
  real :: zoelnc(ilg) !<
  real :: zoelcs(ilg) !<
  real :: zomlng(ilg) !<
  real :: zomlns(ilg) !<
  real :: zoelng(ilg) !<
  real :: zoelns(ilg) !<
  real :: chcap (ilg) !<
  real :: chcaps(ilg) !<
  real :: cmassc(ilg) !<
  real :: cmascs(ilg) !<
  real :: cwlcap(ilg) !<
  real :: cwfcap(ilg) !<
  real :: cwlcps(ilg) !<
  real :: cwfcps(ilg) !<
  real :: rc    (ilg) !<
  real :: rcs   (ilg) !<
  real :: zplimc(ilg) !<
  real :: zplimg(ilg) !<
  real :: zplmcs(ilg) !<
  real :: zplmgs(ilg) !<
  real :: rbcoef(ilg) !<
  real :: trsnowc(ilg) !<
  real :: zsnow (ilg) !<
  real :: wsnow (ilg) !<
  real :: alvs  (ilg) !<
  real :: alir  (ilg) !<
  real :: htcc  (ilg) !<
  real :: htcs  (ilg) !<
  real :: wtrc  (ilg) !<
  real :: wtrs  (ilg) !<
  real :: wtrg  (ilg) !<
  real :: cmai  (ilg) !<
  real :: fsnow (ilg) !<
  !
  real :: trsnowg(ilg,nbs) !<
  real :: altg(ilg,nbs) !<
  real :: alsno(ilg,nbs) !<
  !
  real :: froot (ilg,ig) !<
  real :: froots(ilg,ig) !<
  real :: htc   (ilg,ig) !<
  !
  !     * input arrays dependent on longitude.
  !
  real :: fcanmx(ilg,icp1) !<
  real :: zoln  (ilg,icp1) !<
  real :: alvsc (ilg,icp1) !<
  real :: alirc (ilg,icp1) !<
  real :: paimax(ilg,ic) !<
  real :: paimin(ilg,ic) !<
  real :: cwgtmx(ilg,ic) !<
  real :: zrtmax(ilg,ic) !<
  real :: rsmin (ilg,ic) !<
  real :: qa50  (ilg,ic) !<
  real :: vpda  (ilg,ic) !<
  real :: vpdb  (ilg,ic) !<
  real :: psiga (ilg,ic) !<
  real :: psigb (ilg,ic) !<
  real :: paidat(ilg,ic) !<
  real :: hgtdat(ilg,ic) !<
  real :: acvdat(ilg,ic) !<
  real :: acidat(ilg,ic) !<
  real :: thliq (ilg,ig) !<
  real :: thice (ilg,ig) !<
  real :: tbar  (ilg,ig) !<
  !
  real :: asvdat(ilg) !<
  real :: asidat(ilg) !<
  real :: agvdat(ilg) !<
  real :: agidat(ilg) !<
  real :: algwv (ilg) !<
  real :: algwn (ilg) !<
  real :: algdv (ilg) !<
  real :: algdn (ilg) !<
  real :: rhosni(ilg) !<
  real :: z0oro (ilg) !<
  real :: rcan  (ilg) !<
  real :: sncan (ilg) !<
  real :: tcan  (ilg) !<
  real :: growth(ilg) !<
  real :: sno   (ilg) !<
  real :: tsnow (ilg) !<
  real :: rhosno(ilg) !<
  real :: albsno(ilg) !<
  real :: fcloud(ilg) !<
  real :: ta    (ilg) !<
  real :: vpd   (ilg) !<
  real :: rhoair(ilg) !<
  real :: coszs (ilg) !<
  real :: qswinv(ilg) !<
  real :: dlon  (ilg) !<
  real :: zblend(ilg) !<
  real :: snolim(ilg) !<
  real :: zplmg0(ilg) !<
  real :: zplms0(ilg) !<
  real :: radj  (ilg) !<
  real :: refsno(ilg) !<
  real :: bcsno(ilg) !<
  !
  real, dimension(ilg,nbs) :: fsdb !<
  real, dimension(ilg,nbs) :: fsfb !<
  !
  !    * soil property arrays.
  !
  real :: delzw (ilg,ig) !<
  real :: zbotw (ilg,ig) !<
  real :: thpor (ilg,ig) !<
  real :: thlmin(ilg,ig) !<
  real :: psisat(ilg,ig) !<
  real :: bi    (ilg,ig) !<
  real :: psiwlt(ilg,ig) !<
  real :: hcps  (ilg,ig) !<
  !
  integer, dimension(ilg,ig) :: isand !<
  !
  !     * other data arrays with non-varying values.
  !
  real :: growyr(18,4,2) !<
  real :: delz  (ig) !<
  real :: zorat (4) !<
  real :: canext(4) !<
  real :: xleaf (4) !<
  !
  !     * ctem-related fields.

  !     * ailcg  - green lai for use in photosynthesis
  !     * ailcgs - green lai for canopy over snow sub-area
  !     * ailcmin- min. lai for ctem pfts
  !     * ailcmax- max. lai for ctem pfts
  !     * l2max  - maximum number of level 2 ctem pfts
  !     * nol2pfts - number of level 2 ctem pfts
  !     * FCANC  - FRACTION OF CANOPY OVER GROUND FOR CTEM's 9 PFTs
  !     * FCANCS - FRACTION OF CANOPY OVER SNOW FOR CTEM's 9 PFTs
  !     * see bio2str subroutine for definition of other ctem variables
  !
  real :: fcancmx(ilg,ictem) !<
  real :: rmatc(ilg,ic,ig) !<
  real :: ailc  (ilg,ic) !<
  real :: paic (ilg,ic) !<
  real :: ailcg (ilg,ictem) !<
  real :: ailcgs(ilg,ictem) !<
  real :: fcanc(ilg,ictem) !<
  real :: fcancs(ilg,ictem) !<
  real :: slaic(ilg,ic) !<

  integer :: ictem !<
  integer :: ictemmod !<
  integer :: l2max !<
  integer :: nol2pfts(ic) !<
  !
  !     * internal work arrays for this and associated subroutines.
  !
  real :: rmat (ilg,ic,ig) !<
  real :: h     (ilg,ic) !<
  real :: hs    (ilg,ic) !<
  real :: pai   (ilg,ic) !<
  real :: pais  (ilg,ic) !<
  real :: fcan  (ilg,ic) !<
  real :: fcans (ilg,ic) !<
  real :: cxteff(ilg,ic) !<
  real :: ail   (ilg,ic) !<
  real :: rcacc (ilg,ic) !<
  real :: rcg   (ilg,ic) !<
  real :: rcv   (ilg,ic) !<
  !
  real :: psignd(ilg) !<
  real :: cwcpav(ilg) !<
  real :: growa (ilg) !<
  real :: grown (ilg) !<
  real :: growb (ilg) !<
  real :: rresid(ilg) !<
  real :: sresid(ilg) !<
  real :: frtot (ilg) !<
  real :: frtots(ilg) !<
  real :: trvs  (ilg) !<
  real :: trir  (ilg) !<
  real :: rct   (ilg) !<
  real :: gc    (ilg) !<
  real :: paican(ilg) !<
  real :: paicns(ilg) !<
  !
  !     * common block parameters.
  !
  real :: delt !<
  real :: tfrez !<
  real :: rgas !<
  real :: rgasv !<
  real :: grav !<
  real :: sbc !<
  real :: vkc !<
  real :: ct !<
  real :: vmin !<
  real :: tcw !<
  real :: tcice !<
  real :: tcsand !<
  real :: tcclay !<
  real :: tcom !<
  real :: tcdrys !<
  real :: rhosol !<
  real :: rhoom !<
  real :: hcpw !<
  real :: hcpice !<
  real :: hcpsol !<
  real :: hcpom !<
  real :: hcpsnd !<
  real :: hcpcly !<
  real :: sphw !<
  real :: sphice !<
  real :: sphveg !<
  real :: sphair !<
  real :: rhow !<
  real :: rhoice !<
  real :: tcglac !<
  real :: clhmlt !<
  real :: clhvap !<
  real :: pi !<
  real :: zolng !<
  real :: zolns !<
  real :: zolni !<
  real :: zoratg !<
  real :: alvsi !<
  real :: aliri !<
  real :: alvso !<
  real :: aliro !<
  real :: albrck !<
  !
  common /class1/ delt,tfrez
  common /class2/ rgas,rgasv,grav,sbc,vkc,ct,vmin
  common /class3/ tcw,tcice,tcsand,tcclay,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /class6/ pi,growyr,zolng,zolns,zolni,zorat,zoratg
  common /class7/ canext,xleaf
  common /class8/ alvsi,aliri,alvso,aliro,albrck

  !------------------------------------------------------------------
  !     * calculation of snow depth zsnow and fractional snow cover
  !     * fsnow; initialization of computational arrays.
  !
  do i=il1,il2
    if (sno(i)>0.0) then
      zsnow(i)=sno(i)/rhosno(i)
      if (zsnow(i)>=(snolim(i)-0.00001)) then
        fsnow(i)=1.0
      else
        fsnow(i)=zsnow(i)/snolim(i)
        zsnow(i)=snolim(i)
        wsnow(i)=wsnow(i)/fsnow(i)
      end if
    else
      zsnow(i)=0.0
      fsnow(i)=0.0
    end if
    !
    alvscn(i)=0.0
    alircn(i)=0.0
    alvscs(i)=0.0
    alircs(i)=0.0
    trvscn(i)=0.0
    trircn(i)=0.0
    trvscs(i)=0.0
    trircs(i)=0.0
    alvssn(i)=0.0
    alirsn(i)=0.0
    alvsg (i)=0.0
    alirg (i)=0.0
    alvsgc(i)=0.0
    alirgc(i)=0.0
    alvssc(i)=0.0
    alirsc(i)=0.0
    trsnowc(i)=0.0

    trsnowg(i,1:nbs) = 0.0
    altg(i,1:nbs)    = 0.0
    alsno(i,1:nbs)   = 0.0

  end do ! loop 100
  !
  !     * preparation.
  !
  call aprep (fc,fg,fcs,fgs,paican,paicns,fsvf,fsvfs, &
                  frainc,fsnowc,fraics,fsnocs,raican,raicns,snocan, &
                  snocns,disp,disps,zomlnc,zomlcs,zoelnc,zoelcs, &
                  zomlng,zomlns, zoelng,zoelns,chcap,chcaps,cmassc, &
                  cmascs,cwlcap,cwfcap,cwlcps,cwfcps,rbcoef, &
                  zplimc,zplimg,zplmcs,zplmgs,htcc,htcs,htc, &
                  froot,froots, &
                  wtrc,wtrs,wtrg,cmai,pai,pais,ail,fcan,fcans,psignd, &
                  fcanmx,zoln,paimax,paimin,cwgtmx,zrtmax, &
                  paidat,hgtdat,thliq,thice,tbar,rcan,sncan, &
                  tcan,growth,zsnow,tsnow,fsnow,rhosno,sno,z0oro, &
                  zblend,zplmg0,zplms0, &
                  ta,rhoair,radj,dlon,rhosni,delz,delzw,zbotw, &
                  thpor,thlmin,psisat,bi,psiwlt,hcps,isand, &
                  ilg,il1,il2,jl,ic,icp1,ig,iday,idisp,izref,iwf, &
                  ipai,ihgt,rmat,h,hs,cwcpav,growa,grown,growb, &
                  rresid,sresid,frtot,frtots, &
                  fcancmx,ictem,ictemmod,rmatc, &
                  ailc,paic,ailcg,l2max,nol2pfts, &
                  ailcgs,fcancs,fcanc,slaic)

  !
  !     * bare soil albedos.
  !
  call gralb(alvsg,alirg,alvsgc,alirgc, &
                 algwv,algwn,algdv,algdn, &
                 thliq,fsnow,alvsc(1,5),alirc(1,5), &
                 fcanmx(1,5),agvdat,agidat,fg,isand, &
                 ilg,ig,il1,il2,jl,ialg)


  !     * snow albedos and transmissivity.
  !
  call snoalba(alvssn,alirsn,alvssc,alirsc,albsno, &
                   trsnowc, alsno, trsnowg, fsdb, fsfb, rhosno, &
                   refsno, bcsno,sno,coszs,zsnow,fsnow,asvdat,asidat, &
                   alvsg, alirg, &
                   ilg,ig,il1,il2,jl,ials,nbs,isnoalb)

  !     * canopy albedos and transmissivities, and vegetation
  !     * stomatal resistance.
  !
  call canalb(alvscn,alircn,alvscs,alircs,trvscn,trircn, &
                  trvscs,trircs,rc,rcs, &
                  alvsc,alirc,rsmin,qa50,vpda,vpdb,psiga,psigb, &
                  fc,fcs,fsnow,fsnowc,fsnocs,fcan,fcans,pai,pais, &
                  ail,psignd,fcloud,coszs,qswinv,vpd,ta, &
                  acvdat,acidat,alvsgc,alirgc,alvssc,alirsc, &
                  ilg,il1,il2,jl,ic,icp1,ig,ialc, &
                  cxteff,trvs,trir,rcacc,rcg,rcv,rct,gc)
  !
  !     * effective whole-surface visible and near-ir albedos.
  !
  do i=il1,il2
    alvs(i)=fc(i)*alvscn(i)+fg(i)*alvsg(i)+fcs(i)*alvscs(i)+ &
             fgs(i)*alvssn(i)
    alir(i)=fc(i)*alircn(i)+fg(i)*alirg(i)+fcs(i)*alircs(i)+ &
             fgs(i)*alirsn(i)
  end do ! loop 500
  !
  if (isnoalb == 0) then
    do i = il1, il2
      altg(i,1) = alvs(i)
      altg(i,2) = alir(i)
      altg(i,3) = alir(i)
      altg(i,4) = alir(i)
    end do ! i
  else if (isnoalb == 1) then
    do i = il1, il2
      altg(i,1) = fc(i)*alvscn(i)+fg(i)*alvsg(i)+fcs(i)*alvscs(i)+ &
                        fgs(i)*alsno(i,1)
      altg(i,2) = fc(i)*alircn(i)+fg(i)*alirg(i)+fcs(i)*alircs(i)+ &
                        fgs(i)*alsno(i,2)
      altg(i,3) = fc(i)*alircn(i)+fg(i)*alirg(i)+fcs(i)*alircs(i)+ &
                        fgs(i)*alsno(i,3)
      altg(i,4) = fc(i)*alircn(i)+fg(i)*alirg(i)+fcs(i)*alircs(i)+ &
                        fgs(i)*alsno(i,4)
    end do ! i
  end if ! isnoalb

  return
end
