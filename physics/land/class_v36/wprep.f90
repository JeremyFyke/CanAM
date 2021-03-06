subroutine wprep(thlqco, thlqgo, thlqcs, thlqgs, thicco, thicgo, &
                       thiccs, thicgs, hcpco,  hcpgo,  hcpcs,  hcpgs, &
                       grksc,  grksg,  grkscs, grksgs, &
                       spcc,   spcg,   spccs,  spcgs,  tspcc,  tspcg, &
                       tspccs, tspcgs, rpcc,   rpcg,   rpccs,  rpcgs, &
                       trpcc,  trpcg,  trpccs, trpcgs, evpic,  evpig, &
                       evpics, evpigs, zpondc, zpondg, zpndcs, zpndgs, &
                       xsnowc, xsnowg, xsnocs, xsnogs, zsnowc, zsnowg, &
                       zsnocs, zsnogs, albsc,  albsg,  albscs, albsgs, &
                       rhosc,  rhosg,  hcpsc,  hcpsg,  hcpscs, hcpsgs, &
                       runfc,  runfg,  runfcs, runfgs, &
                       trunfc, trunfg, trnfcs, trnfgs, tbasc,  tbasg, &
                       tbascs, tbasgs, gflxc,  gflxg,  gflxcs, gflxgs, &
                       sublc,  sublcs, wlostc, wlostg, wlstcs, wlstgs, &
                       rac,    racs,   snc,    sncs,   tsnowc, tsnowg, &
                       ovrflw, subflw, basflw, tovrfl, tsubfl, tbasfl, &
                       pcfc,   pclc,   pcpn,   pcpg,   qfcf,   qfcl, &
                       qfn,    qfg,    qfc,    hmfg, &
                       rovg,   rofc,   rofn,   trunof, &
                       thliqx, thicex, thldum, thidum, &
                       dt,     rdummy, zero,   izero,  delzz, &
                       fc,     fg,     fcs,    fgs, &
                       thliqc, thliqg, thicec, thiceg, hcpc,   hcpg, &
                       tbarc,  tbarg,  tbarcs, tbargs, tbase,  tsurx, &
                       fsvf,   fsvfs,  raican, snocan, raicns, snocns, &
                       evapc,  evapcg, evapg,  evapcs, evpcsg, evapgs, &
                       rpcp,   trpcp,  spcp,   tspcp,  rhosni, zpond, &
                       zsnow,  albsno, wsnocs, wsnogs, rhoscs, rhosgs, &
                       thpor,  hcps,   grksat, isand,  delzw,  delz, &
                       ilg,    il1,    il2,    jl,     ig,     igp1, &
                       nlandcs,nlandgs,nlandc, nlandg, radd,   sadd)
  !
  !     * aug 25/11 - d.verseghy. refine calculation of temperature of
  !     *                         lumped precipitation.
  !     * nov 24/09 - d.verseghy. restore evapotranspiration when
  !     *                         precipitation is occurring.
  !     * mar 27/08 - d.verseghy. move modification of grksat in presence
  !     *                         of ice to grinfl and grdran.
  !     * feb 19/07 - d.verseghy. modifications to reflect shift of canopy
  !     *                         water deposition calculations to tsolvc,
  !     *                         and suppression of all evapotranspiration
  !     *                         when precipitation is occurring.
  !     * mar 23/06 - d.verseghy. modify calculations of snow thermal
  !     *                         properties to account for water content.
  !     * mar 21/06 - p.bartlett. initialize additional variables to zero.
  !     * dec 07/05 - d.verseghy. add initialization of tbase subareas.
  !     * oct 05/05 - d.verseghy. modify delzz calculation for ig>3.
  !     * apr 15/05 - d.verseghy. sublimation of intercepted snow takes
  !     *                         place before evaporation of intercepted
  !     *                         rain.
  !     * mar 30/05 - d.verseghy/r.soulis. add runoff temperature
  !     *                         initializations and modification of
  !     *                         grksat for temperature and presence
  !     *                         of ice.
  !     * sep 13/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * jul 21/04 - y.delage, r.harvey, d.verseghy. new lower limit
  !     *                         on radd and sadd.
  !     * sep 26/02 - d.verseghy. modifications associated with bugfix
  !     *                         in subcan.
  !     * aug 06/02 - d.verseghy. shortened class3 common block.
  !     * jun 18/02 - d.verseghy. move partitioning of precipitation
  !     *                         between rainfall and snowfall into
  !     *                         "CLASSI"; tidy up subroutine call
  !     *                         change rhosni from constant to
  !     *                         variable.
  !     * oct 04/01 - m.lazare.   new diagnostic field "ROVG".
  !     * nov 09/00 - d.verseghy. move diagnostic calculations from
  !     *                         subcan into this routine.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         changes related to variable soil depth
  !     *                         (moisture holding capacity) and depth-
  !     *                         varying soil properties.
  !     * jan 02/95 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics; introduce calculation of
  !     *                         overland flow.
  !     * aug 24/95 - d.verseghy. class - version 2.4.
  !     *                         rationalize use of "WLOST":
  !     *                         completion of water budget diagnostics.
  !     * aug 18/95 - d.verseghy. revisions to allow for inhomogeneity
  !     *                         between soil layers and fractional
  !     *                         organic matter content.
  !     * dec 16/94 - d.verseghy. class - version 2.3.
  !     *                         initialize two new diagnostic fields.
  !     * aug 20/93 - d.verseghy. class - version 2.2.
  !     *                         revised calculation of canopy
  !     *                         sublimation rate.
  !     * jul 30/93 - d.verseghy/m.lazare. new diagnostic fields.
  !     * apr 15/92 - d.verseghy/m.lazare. class - version 2.1.
  !     *                                  revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. preparation and initialization for
  !     *                         land surface water budget calculations.

  implicit none
  !
  !     * integer :: constants.
  !
  integer :: ilg !<
  integer :: il1 !<
  integer :: il2 !<
  integer :: jl !<
  integer :: ig !<
  integer :: igp1 !<
  integer :: i !<
  integer :: j !<
  integer :: nlandcs !<
  integer :: nlandgs !<
  integer :: nlandc !<
  integer :: nlandg !<
  !
  !     * output arrays.
  !
  real :: thlqco(ilg,ig) !<
  real :: thlqgo(ilg,ig) !<
  real :: thlqcs(ilg,ig) !<
  real :: thlqgs(ilg,ig) !<
  real :: thicco(ilg,ig) !<
  real :: thicgo(ilg,ig) !<
  real :: thiccs(ilg,ig) !<
  real :: thicgs(ilg,ig) !<
  real :: hcpco (ilg,ig) !<
  real :: hcpgo (ilg,ig) !<
  real :: hcpcs (ilg,ig) !<
  real :: hcpgs (ilg,ig) !<
  real :: grksc (ilg,ig) !<
  real :: grksg (ilg,ig) !<
  real :: grkscs(ilg,ig) !<
  real :: grksgs(ilg,ig) !<
  real :: gflxc (ilg,ig) !<
  real :: gflxg (ilg,ig) !<
  real :: gflxcs(ilg,ig) !<
  real :: gflxgs(ilg,ig) !<
  real :: thldum(ilg,ig) !<
  real :: thidum(ilg,ig) !<
  real :: qfc   (ilg,ig) !<
  real :: hmfg  (ilg,ig) !<
  !
  real :: thliqx(ilg,igp1) !<
  real :: thicex(ilg,igp1) !<
  !
  real :: spcc  (ilg) !<
  real :: spcg  (ilg) !<
  real :: spccs (ilg) !<
  real :: spcgs (ilg) !<
  real :: tspcc (ilg) !<
  real :: tspcg (ilg) !<
  real :: tspccs(ilg) !<
  real :: tspcgs(ilg) !<
  real :: rpcc  (ilg) !<
  real :: rpcg  (ilg) !<
  real :: rpccs (ilg) !<
  real :: rpcgs (ilg) !<
  real :: trpcc (ilg) !<
  real :: trpcg (ilg) !<
  real :: trpccs(ilg) !<
  real :: trpcgs(ilg) !<
  real :: evpic (ilg) !<
  real :: evpig (ilg) !<
  real :: evpics(ilg) !<
  real :: evpigs(ilg) !<
  real :: zpondc(ilg) !<
  real :: zpondg(ilg) !<
  real :: zpndcs(ilg) !<
  real :: zpndgs(ilg) !<
  real :: xsnowc(ilg) !<
  real :: xsnowg(ilg) !<
  real :: xsnocs(ilg) !<
  real :: xsnogs(ilg) !<
  real :: zsnowc(ilg) !<
  real :: zsnowg(ilg) !<
  real :: zsnocs(ilg) !<
  real :: zsnogs(ilg) !<
  real :: albsc (ilg) !<
  real :: albsg (ilg) !<
  real :: albscs(ilg) !<
  real :: albsgs(ilg) !<
  real :: rhosc (ilg) !<
  real :: rhosg (ilg) !<
  real :: hcpsc (ilg) !<
  real :: hcpsg (ilg) !<
  real :: hcpscs(ilg) !<
  real :: hcpsgs(ilg) !<
  real :: runfc (ilg) !<
  real :: runfg (ilg) !<
  real :: runfcs(ilg) !<
  real :: runfgs(ilg) !<
  real :: trunfc(ilg) !<
  real :: trunfg(ilg) !<
  real :: trnfcs(ilg) !<
  real :: trnfgs(ilg) !<
  real :: tbasc (ilg) !<
  real :: tbasg (ilg) !<
  real :: tbascs(ilg) !<
  real :: tbasgs(ilg) !<
  !
  real :: sublc (ilg) !<
  real :: sublcs(ilg) !<
  real :: wlostc(ilg) !<
  real :: wlostg(ilg) !<
  real :: wlstcs(ilg) !<
  real :: wlstgs(ilg) !<
  real :: rac   (ilg) !<
  real :: racs  (ilg) !<
  real :: snc   (ilg) !<
  real :: sncs  (ilg) !<
  real :: tsnowc(ilg) !<
  real :: tsnowg(ilg) !<
  real :: ovrflw(ilg) !<
  real :: subflw(ilg) !<
  real :: basflw(ilg) !<
  real :: tovrfl(ilg) !<
  real :: tsubfl(ilg) !<
  real :: tbasfl(ilg) !<
  real :: pcfc  (ilg) !<
  real :: pclc  (ilg) !<
  real :: pcpn  (ilg) !<
  real :: pcpg  (ilg) !<
  real :: qfcf  (ilg) !<
  real :: qfcl  (ilg) !<
  real :: qfn   (ilg) !<
  real :: qfg   (ilg) !<
  real :: rovg  (ilg) !<
  real :: rofc  (ilg) !<
  real :: rofn  (ilg) !<
  real :: trunof(ilg) !<
  real :: dt    (ilg) !<
  real :: rdummy(ilg) !<
  real :: zero  (ilg) !<
  !
  integer, dimension(ilg) :: izero !<
  !
  !     * input arrays.
  !
  real :: fc    (ilg) !<
  real :: fg    (ilg) !<
  real :: fcs   (ilg) !<
  real :: fgs   (ilg) !<
  real :: fsvf  (ilg) !<
  real :: fsvfs (ilg) !<
  real :: raican(ilg) !<
  real :: snocan(ilg) !<
  real :: raicns(ilg) !<
  real :: snocns(ilg) !<
  real :: evapc (ilg) !<
  real :: evapcg(ilg) !<
  real :: evapg (ilg) !<
  real :: evapcs(ilg) !<
  real :: evpcsg(ilg) !<
  real :: evapgs(ilg) !<
  real :: rpcp  (ilg) !<
  real :: trpcp (ilg) !<
  real :: spcp  (ilg) !<
  real :: tspcp (ilg) !<
  real :: rhosni(ilg) !<
  real :: zpond (ilg) !<
  real :: zsnow (ilg) !<
  real :: albsno(ilg) !<
  real :: wsnocs(ilg) !<
  real :: wsnogs(ilg) !<
  real :: rhoscs(ilg) !<
  real :: rhosgs(ilg) !<
  real :: tbase (ilg) !<
  real :: tsurx(ilg,4) !<
  !
  real :: thliqc(ilg,ig) !<
  real :: thliqg(ilg,ig) !<
  real :: thicec(ilg,ig) !<
  real :: thiceg(ilg,ig) !<
  real :: tbarc (ilg,ig) !<
  real :: tbarg (ilg,ig) !<
  real :: tbarcs(ilg,ig) !<
  real :: tbargs(ilg,ig) !<
  real :: hcpc  (ilg,ig) !<
  real :: hcpg  (ilg,ig) !<
  !
  !     * soil information arrays.
  !
  real :: thpor (ilg,ig) !<
  real :: hcps  (ilg,ig) !<
  real :: grksat(ilg,ig) !<
  real :: delzz (ilg,ig) !<
  real :: delzw (ilg,ig) !<
  real :: delz  (ig) !<
  !
  integer, dimension(ilg,ig) :: isand !<
  !
  !     * internal work arrays.
  !
  real :: radd  (ilg) !<
  real :: sadd  (ilg) !<
  !
  !     * common block parameters.
  !
  real :: delt !<
  real :: tfrez !<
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
  !
  common /class1/ delt,tfrez
  common /class3/ tcw,tcice,tcsand,tcclay,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  !-----------------------------------------------------------------------
  !     * initialize 2-d arrays.
  !
  do j=1,ig
    do i=il1,il2
      thlqco(i,j)=0.0
      thlqgo(i,j)=0.0
      thlqcs(i,j)=0.0
      thlqgs(i,j)=0.0
      thicco(i,j)=0.0
      thicgo(i,j)=0.0
      thiccs(i,j)=0.0
      thicgs(i,j)=0.0
      hcpco (i,j)=0.0
      hcpgo (i,j)=0.0
      hcpcs (i,j)=0.0
      hcpgs (i,j)=0.0
      grksc (i,j)=0.0
      grksg (i,j)=0.0
      grkscs(i,j)=0.0
      grksgs(i,j)=0.0
      gflxc (i,j)=0.0
      gflxg (i,j)=0.0
      gflxcs(i,j)=0.0
      gflxgs(i,j)=0.0
      qfc   (i,j)=0.0
      hmfg  (i,j)=0.0
      thldum(i,j)=0.0
      thidum(i,j)=0.0
      if (j==3.and.ig==3) then
        delzz (i,j)=delzw(i,j)
      else
        delzz (i,j)=delz(j)
      end if
    end do
  end do ! loop 50
  !
  do j=1,igp1
    do i=il1,il2
      thliqx(i,j)=0.0
      thicex(i,j)=0.0
    end do
  end do ! loop 75
  !
  !     * initialize other diagnostic and work arrays.
  !
  do i=il1,il2
    evpics(i)=evapcs(i)+evpcsg(i)
    evpigs(i)=evapgs(i)
    evpic (i)=evapc (i)+evapcg(i)
    evpig (i)=evapg (i)
    tsnowc(i)=0.0
    tsnowg(i)=0.0
    wlostc(i)=0.0
    wlostg(i)=0.0
    wlstcs(i)=0.0
    wlstgs(i)=0.0
    rac   (i)=raican(i)
    racs  (i)=raicns(i)
    snc   (i)=snocan(i)
    sncs  (i)=snocns(i)
    pcfc  (i)=0.0
    pclc  (i)=0.0
    pcpn  (i)=0.0
    pcpg  (i)=0.0
    qfn   (i)=0.0
    qfg   (i)=0.0
    rovg  (i)=0.0
    rofc  (i)=0.0
    rofn  (i)=0.0
    ovrflw(i)=0.0
    subflw(i)=0.0
    basflw(i)=0.0
    tovrfl(i)=0.0
    tsubfl(i)=0.0
    tbasfl(i)=0.0
    zpondc(i)=0.0
    zpondg(i)=0.0
    zpndcs(i)=0.0
    zpndgs(i)=0.0
    xsnowc(i)=0.0
    xsnowg(i)=0.0
    xsnocs(i)=0.0
    xsnogs(i)=0.0
    zsnowc(i)=0.0
    zsnowg(i)=0.0
    zsnocs(i)=0.0
    zsnogs(i)=0.0
    albsc (i)=0.0
    albsg (i)=0.0
    albscs(i)=0.0
    albsgs(i)=0.0
    rhosc (i)=0.0
    rhosg (i)=0.0
    hcpsc (i)=0.0
    hcpsg (i)=0.0
    hcpscs(i)=0.0
    hcpsgs(i)=0.0
    runfc (i)=0.0
    runfg (i)=0.0
    runfcs(i)=0.0
    runfgs(i)=0.0
    trunfc(i)=0.0
    trunfg(i)=0.0
    trnfcs(i)=0.0
    trnfgs(i)=0.0
    trunof(i)=0.0
    tbasc (i)=tbase(i)-tfrez
    tbasg (i)=tbase(i)-tfrez
    tbascs(i)=tbase(i)-tfrez
    tbasgs(i)=tbase(i)-tfrez
    dt    (i)=delt
    rdummy(i)=0.
    zero  (i)=0.
    izero (i)=0
    !
    !     * precipitation diagnostics.
    !
    if (rpcp(i)>0.) then
      pclc(i)=(fcs(i)*(1.0-fsvfs(i))+fc(i)*(1.0-fsvf(i)))* &
                 rpcp(i)*rhow
      pcpn(i)=(fcs(i)*fsvfs(i)+fgs(i))*rpcp(i)*rhow
      pcpg(i)=(fc(i)*fsvf(i)+fg(i))*rpcp(i)*rhow
    end if
    !
    if (spcp(i)>0.) then
      pcfc(i)=(fcs(i)*(1.0-fsvfs(i))+fc(i)*(1.0-fsvf(i)))* &
                 spcp(i)*rhosni(i)
      pcpn(i)=pcpn(i)+(fcs(i)*fsvfs(i)+fgs(i)+ &
                 fc(i)*fsvf(i)+fg(i))*spcp(i)*rhosni(i)
    end if
  end do ! loop 100
  !
  !     * rainfall/snowfall rates and other initialization procedures
  !     * over grid cell subareas. downward water fluxes are lumped
  !     * together with precipitation, and upward and downward water
  !     * fluxes cancel out. correction made to soil saturated hydraulic
  !     * conductivity for water viscosity effects.
  !
  !     * calculations for canopy over snow.
  !
  if (nlandcs>0) then
    !
    do j=1,ig
      do i=il1,il2
        if (fcs(i)>0.) then
          thlqcs(i,j)=thliqc(i,j)
          thiccs(i,j)=thicec(i,j)
          hcpcs (i,j)=hcpc  (i,j)
          if (thpor(i,j)>0.0001) then
            grkscs(i,j)=grksat(i,j)*(1.7915e-03/ &
                     (2.0319e-04+1.5883e-03*exp(-((max(0.0, &
                     min(100.,tbarcs(i,j)))**0.9)/22.))))
          else
            grkscs(i,j)=grksat(i,j)
          end if
        end if
      end do
    end do ! loop 200
    !
    do i=il1,il2
      if (fcs(i)>0.) then
        if (snocns(i)>0.) then
          sublcs(i)=evapcs(i)
          evapcs(i)=0.0
        else
          sublcs(i)=0.0
        end if
        if (sublcs(i)>0.0) then
          qfcf(i)=qfcf(i)+fcs(i)*sublcs(i)*rhow
        else
          qfcf(i)=qfcf(i)+fcs(i)*(1.0-fsvfs(i))*sublcs(i)* &
                         rhow
          qfn(i)=qfn(i)+fcs(i)*fsvfs(i)*sublcs(i)*rhow
        end if
        if (evapcs(i)>0.0) then
          qfcl(i)=qfcl(i)+fcs(i)*evapcs(i)*rhow
        else
          qfcl(i)=qfcl(i)+fcs(i)*(1.0-fsvfs(i))*evapcs(i)* &
                         rhow
          qfn(i)=qfn(i)+fcs(i)*fsvfs(i)*evapcs(i)*rhow
        end if
        !
        if (spcp(i)>0. .or. sublcs(i)<0.) then
          sadd(i)=spcp(i)-sublcs(i)*rhow/rhosni(i)
          if (abs(sadd(i))<1.0e-12) sadd(i)=0.0
          if (sadd(i)>0.0) then
            if (sublcs(i)>0.) then
              qfcf(i)=qfcf(i)-fcs(i)*fsvfs(i)* &
                                 sublcs(i)*rhow
              qfn(i)=qfn(i)+fcs(i)*fsvfs(i)* &
                                 sublcs(i)*rhow
            end if
            spccs (i)=sadd(i)
            if (spcp(i)>0.0) then
              tspccs(i)=tspcp(i)+tfrez
            else
              tspccs(i)=min(tsurx(i,1),tfrez)
            end if
            sublcs(i)=0.0
          else
            pcpn(i)=pcpn(i)-fcs(i)*fsvfs(i)*spcp(i)* &
                         rhosni(i)
            pcfc(i)=pcfc(i)+fcs(i)*fsvfs(i)*spcp(i)* &
                         rhosni(i)
            sublcs(i)=-sadd(i)*rhosni(i)/rhow
            spccs (i)=0.0
            tspccs(i)=0.0
          end if
        else
          spccs(i)=0.0
          tspccs(i)=0.0
        end if
        !
        if (rpcp(i)>0. .or. evapcs(i)<0.) then
          radd(i)=rpcp(i)-evapcs(i)
          if (abs(radd(i))<1.0e-12) radd(i)=0.0
          if (radd(i)>0.) then
            if (evapcs(i)>0.) then
              qfcl(i)=qfcl(i)-fcs(i)*fsvfs(i)* &
                                 evapcs(i)*rhow
              qfn(i)=qfn(i)+fcs(i)*fsvfs(i)* &
                                 evapcs(i)*rhow
            end if
            rpccs (i)=radd(i)
            if (rpcp(i)>0.0) then
              trpccs(i)=trpcp(i)+tfrez
            else
              trpccs(i)=max(tsurx(i,1),tfrez)
            end if
            evapcs(i)=0.0
          else
            pcpn(i)=pcpn(i)-fcs(i)*fsvfs(i)*rpcp(i)*rhow
            pclc(i)=pclc(i)+fcs(i)*fsvfs(i)*rpcp(i)*rhow
            evapcs(i)=-radd(i)
            rpccs (i)=0.0
            trpccs(i)=0.0
          end if
        else
          rpccs(i)=0.0
          trpccs(i)=0.0
        end if
        zpndcs(i)=zpond (i)
        zsnocs(i)=zsnow (i)
        albscs(i)=albsno(i)
        hcpscs(i)=hcpice*rhoscs(i)/rhoice+hcpw*wsnocs(i)/ &
                       (rhow*zsnocs(i))
        qfn   (i)=qfn(i)+fcs(i)*evpcsg(i)*rhow
      end if
    end do ! loop 250
  end if
  !
  !     * calculations for snow-covered ground.
  !
  if (nlandgs>0) then
    !
    do j=1,ig
      do i=il1,il2
        if (fgs(i)>0.) then
          thlqgs(i,j)=thliqg(i,j)
          thicgs(i,j)=thiceg(i,j)
          hcpgs (i,j)=hcpg  (i,j)
          if (thpor(i,j)>0.0001) then
            grksgs(i,j)=grksat(i,j)*(1.7915e-03/ &
                     (2.0319e-04+1.5883e-03*exp(-((max(0.0, &
                     min(100.,tbargs(i,j)))**0.9)/22.))))
          else
            grksgs(i,j)=grksat(i,j)
          end if
        end if
      end do
    end do ! loop 300
    !
    do i=il1,il2
      if (fgs(i)>0.) then
        qfn(i)=qfn(i)+fgs(i)*evapgs(i)*rhow
        if (spcp(i)>0. .or. evapgs(i)<0.) then
          sadd(i)=spcp(i)-evapgs(i)*rhow/rhosni(i)
          if (abs(sadd(i))<1.0e-12) sadd(i)=0.0
          if (sadd(i)>0.0) then
            spcgs (i)=sadd(i)
            if (spcp(i)>0.0) then
              tspcgs(i)=tspcp(i)
            else
              tspcgs(i)=min((tsurx(i,2)-tfrez),0.0)
            end if
            evapgs(i)=0.0
          else
            evapgs(i)=-sadd(i)*rhosni(i)/rhow
            spcgs (i)=0.0
            tspcgs(i)=0.0
          end if
        else
          spcgs (i)=0.0
          tspcgs(i)=0.0
        end if
        !
        if (rpcp(i)>0.) then
          radd(i)=rpcp(i)-evapgs(i)
          if (abs(radd(i))<1.0e-12) radd(i)=0.0
          if (radd(i)>0.) then
            rpcgs (i)=radd(i)
            trpcgs(i)=trpcp(i)
            evapgs(i)=0.0
          else
            evapgs(i)=-radd(i)
            rpcgs (i)=0.0
            trpcgs(i)=0.0
          end if
        else
          rpcgs (i)=0.0
          trpcgs(i)=0.0
        end if
        zpndgs(i)=zpond (i)
        zsnogs(i)=zsnow (i)
        albsgs(i)=albsno(i)
        hcpsgs(i)=hcpice*rhosgs(i)/rhoice+hcpw*wsnogs(i)/ &
                       (rhow*zsnogs(i))
      end if
    end do ! loop 350
  end if
  !
  !     * calculations for canopy over bare ground.
  !
  if (nlandc>0) then
    !
    do j=1,ig
      do i=il1,il2
        if (fc(i)>0.) then
          thlqco(i,j)=thliqc(i,j)
          thicco(i,j)=thicec(i,j)
          hcpco (i,j)=hcpc  (i,j)
          if (thpor(i,j)>0.0001) then
            grksc (i,j)=grksat(i,j)*(1.7915e-03/ &
                     (2.0319e-04+1.5883e-03*exp(-((max(0.0, &
                     min(100.,tbarc(i,j)))**0.9)/22.))))
          else
            grksc (i,j)=grksat(i,j)
          end if
        end if
      end do
    end do ! loop 400
    !
    do i=il1,il2
      if (fc(i)>0.) then
        if (snocan(i)>0.) then
          sublc(i)=evapc(i)
          evapc(i)=0.0
        else
          sublc(i)=0.0
        end if
        if (sublc(i)>0.0) then
          qfcf(i)=qfcf(i)+fc(i)*sublc(i)*rhow
        else
          qfcf(i)=qfcf(i)+fc(i)*(1.0-fsvf(i))*sublc(i)* &
                         rhow
          qfn(i)=qfn(i)+fc(i)*fsvf(i)*sublc(i)*rhow
        end if
        if (evapc(i)>0.0) then
          qfcl(i)=qfcl(i)+fc(i)*evapc(i)*rhow
        else
          qfcl(i)=qfcl(i)+fc(i)*(1.0-fsvf(i))*evapc(i)* &
                         rhow
          qfg(i)=qfg(i)+fc(i)*fsvf(i)*evapc(i)*rhow
        end if
        !
        if (spcp(i)>0. .or. sublc(i)<0.) then
          sadd(i)=spcp(i)-sublc(i)*rhow/rhosni(i)
          if (abs(sadd(i))<1.0e-12) sadd(i)=0.0
          if (sadd(i)>0.0) then
            if (sublc(i)>0.) then
              qfcf(i)=qfcf(i)-fc(i)*fsvf(i)*sublc(i)* &
                                 rhow
              qfn(i)=qfn(i)+fc(i)*fsvf(i)*sublc(i)* &
                                 rhow
            end if
            spcc  (i)=sadd(i)
            if (spcp(i)>0.0) then
              tspcc (i)=tspcp(i)+tfrez
            else
              tspcc(i)=min(tsurx(i,3),tfrez)
            end if
            sublc (i)=0.0
          else
            pcpn(i)=pcpn(i)-fc(i)*fsvf(i)*spcp(i)* &
                         rhosni(i)
            pcfc(i)=pcfc(i)+fc(i)*fsvf(i)*spcp(i)* &
                         rhosni(i)
            sublc (i)=-sadd(i)*rhosni(i)/rhow
            spcc  (i)=0.0
            tspcc (i)=0.0
          end if
        else
          spcc  (i)=0.0
          tspcc (i)=0.0
        end if
        !
        if (rpcp(i)>0. .or. evapc(i)<0.) then
          radd(i)=rpcp(i)-evapc(i)
          if (abs(radd(i))<1.0e-12) radd(i)=0.0
          if (radd(i)>0.) then
            if (evapc(i)>0.) then
              qfcl(i)=qfcl(i)-fc(i)*fsvf(i)*evapc(i)* &
                                 rhow
              qfg(i)=qfg(i)+fc(i)*fsvf(i)*evapc(i)* &
                                 rhow
            end if
            rpcc  (i)=radd(i)
            if (rpcp(i)>0.0) then
              trpcc (i)=trpcp(i)+tfrez
            else
              trpcc (i)=max(tsurx(i,3),tfrez)
            end if
            evapc (i)=0.0
          else
            pcpg(i)=pcpg(i)-fc(i)*fsvf(i)*rpcp(i)*rhow
            pclc(i)=pclc(i)+fc(i)*fsvf(i)*rpcp(i)*rhow
            evapc (i)=-radd(i)
            rpcc  (i)=0.0
            trpcc (i)=0.0
          end if
        else
          rpcc  (i)=0.0
          trpcc (i)=0.0
        end if
        zpondc(i)=zpond (i)
        zsnowc(i)=0.
        rhosc (i)=0.
        hcpsc (i)=0.
        qfg   (i)=qfg(i)+fc(i)*evapcg(i)*rhow
      end if
    end do ! loop 450
  end if
  !
  !     * calculations for bare ground.
  !
  if (nlandg>0) then
    !
    do j=1,ig
      do i=il1,il2
        if (fg(i)>0.) then
          thlqgo(i,j)=thliqg(i,j)
          thicgo(i,j)=thiceg(i,j)
          hcpgo (i,j)=hcpg  (i,j)
          if (thpor(i,j)>0.0001) then
            grksg (i,j)=grksat(i,j)*(1.7915e-03/ &
                     (2.0319e-04+1.5883e-03*exp(-((max(0.0, &
                     min(100.,tbarg(i,j)))**0.9)/22.))))
          else
            grksg (i,j)=grksat(i,j)
          end if
        end if
      end do
    end do ! loop 500
    !
    do i=il1,il2
      if (fg(i)>0.) then
        qfg(i)=qfg(i)+fg(i)*evapg(i)*rhow
        if (spcp(i)>0.) then
          sadd(i)=spcp(i)-evapg(i)*rhow/rhosni(i)
          if (abs(sadd(i))<1.0e-12) sadd(i)=0.0
          if (sadd(i)>0.0) then
            qfn(i)=qfn(i)+fg(i)*evapg(i)*rhow
            qfg(i)=qfg(i)-fg(i)*evapg(i)*rhow
            spcg  (i)=sadd(i)
            tspcg (i)=tspcp(i)
            evapg (i)=0.0
          else
            pcpn(i)=pcpn(i)-fg(i)*spcp(i)*rhosni(i)
            pcpg(i)=pcpg(i)+fg(i)*spcp(i)*rhosni(i)
            evapg (i)=-sadd(i)*rhosni(i)/rhow
            spcg  (i)=0.0
            tspcg (i)=0.0
          end if
        else
          spcg  (i)=0.0
          tspcg (i)=0.0
        end if
        !
        if (rpcp(i)>0. .or. evapg(i)<0.) then
          radd(i)=rpcp(i)-evapg(i)
          if (abs(radd(i))<1.0e-12) radd(i)=0.0
          if (radd(i)>0.) then
            rpcg  (i)=radd(i)
            if (rpcp(i)>0.0) then
              trpcg (i)=trpcp(i)
            else
              trpcg (i)=max((tsurx(i,4)-tfrez),0.0)
            end if
            evapg (i)=0.0
          else
            evapg (i)=-radd(i)
            rpcg  (i)=0.0
            trpcg (i)=0.0
          end if
        else
          rpcg (i)=0.0
          trpcg(i)=0.0
        end if
        zpondg(i)=zpond (i)
        zsnowg(i)=0.
        rhosg (i)=0.
        hcpsg (i)=0.
      end if
    end do ! loop 550
  end if
  !
  return
end
