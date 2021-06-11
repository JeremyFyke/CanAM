module tsolve_mod

implicit none; private

public :: tsolve

contains
subroutine tsolve(isnow,fi, &
                        qswnet,qlwout,qtrans,qsens,qevap,evap, &
                        tzero,qzero,gzero,qmelt,cdh,cdm,rib,cflux, &
                        ftemp,fvap,ilmo,ue,h, &
                        qlwin,tpota,qa,va,padry,rhoair, &
                        alvisg,alnirg,crib,cphch,cevap,tvirta, &
                        zosclh,zosclm,zrslfh,zrslfm,zoh,zom,fcor, &
                        gconst,gcoeff,tstart,pcpr,trsnowg,fssb,alsno, &
                        thliq,thlmin,delzw,rhosno,zsnow,zpond, &
                        iwater,ievap,iterct,isand, &
                        islfd,itg,ilg,ig,il1,il2,jl,nbs,isnoalb, &
                        tstep,tvirts,evbeta,q0sat,resid, &
                        dcflxm,cfluxm,wzero,trtop,a,b, &
                        lzz0,lzz0t,fm,fh,iter,niter,jevap,kf)
  !
  !     * feb 08/18 - m.lazare.   bugfix to "EVPMAX" calculation in loop 50.
  !     * oct 26/16 - d.verseghy. add zpond to calculation of evpmax.
  !     * jul 22/15 - d.verseghy. limit calculated evaporation rate
  !     *                         according to water availability.
  !     * jan 09/15 - d.verseghy. fix to suppress evaporation from rock.
  !     * jun 27/14 - d.verseghy. change iteration limit back to 50 for
  !     *                         bisection scheme.
  !     * nov 16/13 - j.cole/     final version for gcm17:
  !     *             m.lazare.   - fix computation of qswni over snow free
  !     *                           bare soil for isnow=0 and isnoalb=1 (need
  !     *                           to sum over the 3 near-ir bands).
  !     * jun 22/13 - j.cole/     - add "ISNOALB" option (4-band solar).
  !     *             m.lazare.   - modify abort condition for too cold
  !     *                           TEMPS FROM 173 TO 123, SO WON'T
  !     *                           blow up over antarctica.
  !     * oct 14/11 - d.verseghy. for post-iteration cleanup with n-r scheme,
  !     *                         remove condition involving last iteration
  !     *                         temperature.
  !     * dec 07/09 - d.verseghy. restore evaporation when precipitation
  !     *                         is occurring.
  !     * mar 13/09 - d.verseghy. replace surfcon common block with classd2
  !     *                         revised call to flxsurfz.
  !     * jan 06/09 - d.verseghy/m.lazare. split if conditions framing
  !     *                         300 loop.
  !     * feb 25/08 - d.verseghy. streamline some calculations; remove
  !     *                         "ILW" switch; suppress water vapour flux
  !     *                         if precipitation is occurring.
  !     * may 17/06 - d.verseghy. suppress evaporation when ponded water
  !     *                         is freezing; add il1 and il2 to call to
  !     *                         flxsurfz; remove jl from call to drcoef.
  !     * apr 13/05 - r.brown. add windless tranfer coefficient to qsens
  !     *                         calculation for snow packs.
  !     * dec 17/04 - y.delage/d.verseghy. add switch to use either secant/
  !     *                         bisection or newton-raphson iteration
  !     *                         scheme (with number of iterations limited
  !     *                         to five and correction for remaining
  !     *                         residual).
  !     * nov 04/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * aug 06/04 - y.delage/d.verseghy. protect sensitive calculations
  !     *                         from roundoff errors.
  !     * nov 07/02 - y.delage/d.verseghy. new call to flxsurfz.
  !     * jul 26/02 - d.verseghy. shortened class4 common block.
  !     * mar 28/02 - d.verseghy. streamlined subroutine call.
  !     *                         bypass evaporation efficiency parameter
  !     *                         in cases of condensation.
  !     * jan 18/02 - p.bartlett/d.verseghy. new "BETA" formulation for
  !     *                         bare soil evaporation based on lee and
  !     *                         pielke.
  !     * apr 11/01 - m.lazare.   shortened "CLASS2" common block.
  !     * oct 06/00 - d.verseghy. conditional "IF" in iteration sequence
  !     *                         to avoid divide by zero.
  !     * dec 07/99 - a.wu/d.verseghy. new soil evaporation formulation.
  !     * jul 24/97 - d.verseghy. class - version 2.7.
  !     *                         replace bisection method in surface
  !     *                         temperature iteration scheme with
  !     *                         secant method for first ten iterations.
  !     *                         pass qzero,qa,zoms,zohs to revised
  !     *                         drcoef (zoms and zohs also new work arrays
  !     *                         passed to this routine).
  !     * jun 20/97 - d.verseghy. pass in new "CLASS4" common block.
  !     * jan 02/96 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics.  also, pass switch "ILW"
  !     *                         through subroutine call, specifying
  !     *                         whether qlwin represents incoming
  !     *                         (ilw=1) or net (ilw=2) longwave
  !     *                         radiation above the ground.
  !     * nov 30/94 - m.lazare.   class - version 2.3.
  !     *                         new drag coefficient and related fields,
  !     *                         now determined in routine "DRCOEF"
  !     *                         "CFLUX" now work field instead of "CLIMIT".
  !     * oct 04/94 - d.verseghy. change "CALL ABORT" to "CALL XIT" to
  !     *                         enable running on pcs.
  !     * jan 24/94 - m.lazare.   unformatted i/o commented out in loop 200.
  !     * jul 29/93 - d.verseghy. class - version 2.2.
  !     *                         remove re-definition of qmelt near end
  !     *                         (since done else where already) and
  !     *                         redefine qswnet for diagnostic purposes
  !     *                         to include transmission through
  !     *                         snowpack.
  !     * oct 15/92 - d.verseghy/m.lazare. class - version 2.1.
  !     *                                  revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. iterative surface temperature
  !     *                         calculations for snow/soil.
  !
  implicit none

  !     * integer :: constants.
  !
  integer, intent(in) :: isnow !<
  integer, intent(in) :: islfd !<
  integer, intent(in) :: itg !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ig !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer :: i !<
  integer :: ib !<
  integer, intent(in) :: nbs   !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  integer, intent(in) :: isnoalb !<
  !
  integer :: numit !<
  integer :: nit !<
  integer :: ibad !<
  integer :: itermx !<
  !
  !     * output arrays.
  !
  real, intent(inout) :: qswnet(ilg) !<
  real, intent(inout) :: qlwout(ilg) !<
  real, intent(inout) :: qtrans(ilg) !<
  real, intent(inout) :: qsens (ilg) !<
  real, intent(inout) :: qevap (ilg) !<
  real, intent(inout) :: evap  (ilg) !<
  real, intent(inout) :: tzero (ilg) !<
  real, intent(inout) :: qzero (ilg) !<
  real, intent(inout) :: gzero (ilg) !<
  real, intent(inout) :: qmelt (ilg) !<
  real, intent(in) :: cdh   (ilg) !<
  real, intent(in) :: cdm   (ilg) !<
  real, intent(in) :: rib   (ilg) !<
  real, intent(inout) :: cflux (ilg) !<
  real, intent(in) :: ftemp (ilg) !<
  real, intent(in) :: fvap  (ilg) !<
  real, intent(in) :: ilmo  (ilg) !<
  real, intent(in) :: ue    (ilg) !<
  real, intent(in) :: h     (ilg) !<
  !
  !     * input arrays.
  !
  real, intent(in) :: fi    (ilg) !<
  real, intent(in) :: qlwin (ilg) !<
  real, intent(in) :: tpota (ilg) !<
  real, intent(in) :: qa    (ilg) !<
  real, intent(in) :: va    (ilg) !<
  real, intent(in) :: padry (ilg) !<
  real, intent(in) :: rhoair(ilg) !<
  real, intent(inout) :: alvisg(ilg) !<
  real, intent(inout) :: alnirg(ilg) !<
  real, intent(in) :: crib  (ilg) !<
  real, intent(in) :: cphch (ilg) !<
  real, intent(in) :: cevap (ilg) !<
  real, intent(in) :: tvirta(ilg) !<
  real, intent(in) :: zosclh(ilg) !<
  real, intent(in) :: zosclm(ilg) !<
  real, intent(in) :: zrslfh(ilg) !<
  real, intent(in) :: zrslfm(ilg) !<
  real, intent(in) :: zoh   (ilg) !<
  real, intent(in) :: zom   (ilg) !<
  real, intent(in) :: gconst(ilg) !<
  real, intent(in) :: gcoeff(ilg) !<
  real, intent(in) :: tstart(ilg) !<
  real, intent(in) :: fcor  (ilg) !<
  real, intent(in) :: pcpr  (ilg) !<
  real, intent(in) :: rhosno(ilg) !<
  real, intent(in) :: zsnow (ilg) !<
  real, intent(in) :: zpond (ilg) !<
  !
  real, intent(in) :: thliq (ilg,ig) !<
  real, intent(in) :: thlmin(ilg,ig) !<
  real, intent(in) :: delzw (ilg,ig) !<
  !
  integer, intent(in)          :: iwater(ilg) !<
  integer, intent(in)          :: ievap (ilg) !<
  integer, intent(inout)          :: iterct(ilg,6,50) !<
  integer, intent(in)          :: isand(ilg,ig) !<
  !
  !     * band-dependant arrays.
  !
  real, intent(in) :: trsnowg(ilg,nbs) !<
  real, intent(inout) :: alsno(ilg,nbs) !<
  real, intent(in) :: fssb(ilg,nbs) !<
  real, intent(inout) :: trtop  (ilg,nbs) !<
  !
  !     * internal work arrays.
  !
  real, intent(inout) :: tstep (ilg) !<
  real, intent(inout) :: tvirts(ilg) !<
  real, intent(inout) :: evbeta(ilg) !<
  real, intent(inout) :: q0sat (ilg) !<
  real, intent(inout) :: resid (ilg) !<
  real, intent(inout) :: dcflxm(ilg) !<
  real, intent(inout) :: cfluxm(ilg) !<
  real, intent(inout) :: a     (ilg) !<
  real, intent(inout) :: b     (ilg) !<
  real, intent(in) :: lzz0  (ilg) !<
  real, intent(in) :: lzz0t (ilg) !<
  real, intent(in) :: fm    (ilg) !<
  real, intent(in) :: fh    (ilg) !<
  real, intent(inout) :: wzero (ilg) !<
  real :: evpmax(ilg) !<
  !
  integer, intent(inout)              :: iter  (ilg) !<
  integer, intent(inout)              :: niter (ilg) !<
  integer, intent(inout)              :: jevap (ilg) !<
  integer, intent(inout)              :: kf    (ilg) !<
  !
  !     * temporary variables.
  !
  real :: qswnv !<
  real :: qswni !<
  real :: dcflux !<
  real :: drdt0 !<
  real :: tzerot !<
  real :: qevapt !<
  real :: bowen !<
  real :: ezero !<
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
  real :: delta !<
  real :: cgrav !<
  real :: ckarm !<
  real :: cpd !<
  real :: as !<
  real :: asx !<
  real :: ci !<
  real :: bs !<
  real :: beta !<
  real :: factn !<
  real :: hmin !<
  real :: angmax !<
  !
  common /class1/ delt,tfrez
  common /class2/ rgas,rgasv,grav,sbc,vkc,ct,vmin
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /phycon/ delta,cgrav,ckarm,cpd
  common /classd2/ as,asx,ci,bs,beta,factn,hmin,angmax
  !-----------------------------------------------------------------------
  !     * initialization and pre-iteration sequence.
  !
  if (itg<2) then
    itermx=50
  else
    itermx=5
  end if
  !
  !      if (isnow==0) then
  !          ezero=0.0
  !      else
  !          ezero=2.0
  !      end if
  ezero=0.0
  !
  do i=il1,il2
    qswnet(i)=0.0
    qtrans(i)=0.0
  end do
  !
  if (isnow .eq. 0) then ! use usual snow-free bare soil formulation
    do i=il1,il2
      if (fi(i)>0.) then
        trtop(i,1)=0.
        qswnv=fssb(i,1)*(1.0-alvisg(i))
        if (isnoalb == 0) then
          qswni=fssb(i,2)*(1.0-alnirg(i))
        else if (isnoalb == 1) then
          qswni=0.0
          do ib = 2, nbs
            qswni=qswni+fssb(i,ib)*(1.0-alnirg(i))
          end do ! ib
        end if
        qswnet(i)=qswnv+qswni
        qtrans(i)=qswnet(i)*trtop(i,1)
        qswnet(i)=qswnet(i)-qtrans(i)
      end if
    end do ! i
  else
    if (isnoalb == 0) then ! use the existing snow albedo and transmission
      do i=il1,il2
        if (fi(i)>0.) then
          trtop(i,1)=trsnowg(i,1)
          qswnv=fssb(i,1)*(1.0-alsno(i,1))
          qswni=fssb(i,2)*(1.0-alsno(i,2))
          qswnet(i)=qswnv+qswni
          qtrans(i)=qswnet(i)*trtop(i,1)
          qswnet(i)=qswnet(i)-qtrans(i)
        end if
      end do ! i
    else if (isnoalb == 1) then ! use the band-by-band snow albedo and transmission
      do i=il1,il2
        qtrans(i) = 0.0
        qswnet(i) = 0.0
      end do ! i
      do ib = 1, nbs
        do i=il1,il2
          if (fi(i)>0.) then
            trtop(i,ib)=trsnowg(i,ib)
            qswnv=fssb(i,ib)*(1.0-alsno(i,ib))
            qswnet(i)=qswnet(i)+fssb(i,ib)*(1.0-alsno(i,ib))
            qtrans(i)=qtrans(i)+qswnv*trtop(i,ib)
          end if
        end do ! i
      end do ! ib
      do i=il1,il2
        if (fi(i)>0.) then
          qswnet(i)=qswnet(i)-qtrans(i)
        end if
      end do ! i
    end if ! isnoalb
  end if ! isnow
  !
  do i=il1,il2
    if (fi(i)>0.) then
      tzero(i)=tstart(i)
      tstep(i)=1.0
      iter(i)=1
      niter(i)=1
      !
      qmelt(i)=0.0
      resid(i)=999999.
      dcflxm(i)=0.0
      cflux(i)=0.0
      if (isnow==1) then
        kf(i)=3
        evpmax(i)=rhosno(i)*zsnow(i)/delt
      else
        kf(i)=6
        evpmax(i)=rhow*(zpond(i)+(thliq(i,1)-thlmin(i,1))* &
                       delzw(i,1))/delt
      end if
    end if
  end do ! loop 50
  !
  !     * iteration section.
  !     * loop is repeated until solutions have been found for all points
  !     * on the current latitude circle(s).
  !
100 continue
  !
  numit=0
  nit=0
  do i=il1,il2
    if (fi(i)>0. .and. iter(i)==1) then
      nit=nit+1
      cfluxm(i)=cflux(i)
      if (tzero(i)>=tfrez) then
        a(i)=17.269
        b(i)=35.86
      else
        a(i)=21.874
        b(i)=7.66
      end if
      wzero(i)=0.622*611.0*exp(a(i)*(tzero(i)-tfrez)/ &
               (tzero(i)-b(i)))/padry(i)
      q0sat(i)=wzero(i)/(1.0+wzero(i))
      if (iwater(i)>0) then
        evbeta(i)=1.0
        qzero(i)=q0sat(i)
      else
        evbeta(i)=cevap(i)
        qzero(i)=evbeta(i)*q0sat(i)+(1.0-evbeta(i))*qa(i)
        if (qzero(i)>qa(i) .and. ievap(i)==0) then
          evbeta(i)=0.0
          qzero(i)=qa(i)
        end if
      end if
      tvirts(i)=tzero(i)*(1.0+0.61*qzero(i))
    end if
  end do ! loop 150
  !
  if (nit>0) then
    !
    !     * calculate surface drag coefficients (stability-dependent) and
    !     * other related quantities.
    !
    if (islfd<2) then
      call drcoef (cdm,cdh,rib,cflux,qzero,qa,zosclm,zosclh, &
                         crib,tvirts,tvirta,va,fi,iter, &
                         ilg,il1,il2)
    else
      call flxsurfz(cdm,cdh,cflux,rib,ftemp,fvap,ilmo, &
                          ue,fcor,tpota,qa,zrslfm,zrslfh,va, &
                          tzero,qzero,h,zom,zoh, &
                          lzz0,lzz0t,fm,fh,ilg,il1,il2,fi,iter,jl)
    end if
    !
    !     * remaining calculations.
    !
    do i=il1,il2
      if (fi(i)>0. .and. iter(i)==1) then
        qlwout(i)=sbc*tzero(i)*tzero(i)*tzero(i)*tzero(i)
        if (tzero(i)<tpota(i)) then
          qsens(i)=(rhoair(i)*sphair*cflux(i)+ezero)*(tzero(i)- &
                 tpota(i))
        else
          qsens(i)=rhoair(i)*sphair*cflux(i)*(tzero(i)- &
                 tpota(i))
        end if
        evap(i)=rhoair(i)*cflux(i)*(qzero(i)-qa(i))
        if (evap(i)>evpmax(i)) evap(i)=evpmax(i)
        qevap(i)=cphch(i)*evap(i)
        gzero(i)=gcoeff(i)*tzero(i)+gconst(i)
        resid(i)=qswnet(i)+qlwin(i)-qlwout(i)-qsens(i)-qevap(i)- &
                  gzero(i)
        if (abs(resid(i))<5.0)                       iter(i)=0
        if (abs(tstep(i))< 1.0e-2)                   iter(i)=0
        if (niter(i)==itermx .and. iter(i)==1)      iter(i)=-1
      end if
    end do ! loop 175
  end if
  !
  if (itg<2) then
    !
    !     * option #1: bisection iteration method.
    !
    if (nit>0) then
      do i=il1,il2
        if (fi(i)>0. .and. iter(i)==1) then
          if (niter(i)==1) then
            if (resid(i)>0.0) then
              tzero(i)=tzero(i)+1.0
            else
              tzero(i)=tzero(i)-1.0
            end if
          else
            if ((resid(i)>0. .and. tstep(i)<0.) .or. &
                (resid(i)<0. .and. tstep(i)>0.)) then
              tstep(i)=-tstep(i)/2.0
            end if
            tzero(i)=tzero(i)+tstep(i)
          end if
        end if
        !
        if (fi(i)>0. .and. iter(i)==1) then
          niter(i)=niter(i)+1
          numit=numit+1
        end if
      end do ! loop 180
    end if
    !
    !     do 185 i=il1,il2
    !         if (fi(i)>0. .and. iter(i)==-1)                      then
    !             write(6,6250) i,jl,resid(i),tzero(i),rib(i)
    ! 6250         FORMAT('0GROUND ITERATION LIMIT',3X,2I3,3(F8.2,E12.4))
    !         end if
    ! 185 continue
    !
    if (numit>0)                                    go to 100
    !
  else
    !
    !     * option #2: newton-raphson iteration method.
    !
    if (nit>0) then
      do i=il1,il2
        if (fi(i)>0. .and. iter(i)==1) then
          if (niter(i)>1) then
            dcflux=(cflux(i)-cfluxm(i))/ &
                 sign(max(.001,abs(tstep(i))),tstep(i))
            if (abs(tvirta(i)-tvirts(i))<0.4) &
                dcflux=max(dcflux,0.8*dcflxm(i))
            dcflxm(i)=dcflux
          else
            dcflux=0.
          end if
          drdt0= -4.0*sbc*tzero(i)**3 &
                     -rhoair(i)*sphair*(cflux(i)+max(0.,tzero(i)-tpota(i)) &
                     *dcflux) -gcoeff(i) &
                     +cphch(i)*rhoair(i)*(cflux(i)*wzero(i)*a(i) &
                     *evbeta(i)*(b(i)-tfrez)/((tzero(i)-b(i))* &
                     (1.0+wzero(i)))**2-(qzero(i)-qa(i))*dcflux)
          tstep(i)=-resid(i)/drdt0
          tstep(i)=max(-10.,min(5.,tstep(i)))
          tzero(i)=tzero(i)+tstep(i)
          niter(i)=niter(i)+1
          numit=numit+1
        end if
      end do ! loop 190
    end if
    !
    if (numit>0)                                    go to 100
    !
    !     * if convergence has not been reached, calculate temperature and
    !     * fluxes assuming neutral stability.
    !
    do i=il1,il2
      numit=0
      jevap(i)=0
      if (fi(i)>0. .and.iter(i)==-1) then
        tzerot=tvirta(i)/(1.0+0.61*qzero(i))
        if (abs(resid(i))>50.) then
          tzero(i)=tzerot
          if (tzero(i)>=tfrez) then
            a(i)=17.269
            b(i)=35.86
          else
            a(i)=21.874
            b(i)=7.66
          end if
          wzero(i)=0.622*611.0*exp(a(i)*(tzero(i)-tfrez)/ &
                 (tzero(i)-b(i)))/padry(i)
          q0sat(i)=wzero(i)/(1.0+wzero(i))
          qzero(i)=evbeta(i)*q0sat(i)+(1.0-evbeta(i))*qa(i)
          qlwout(i)=sbc*tzero(i)*tzero(i)*tzero(i)*tzero(i)
          gzero(i)=gcoeff(i)*tzero(i)+gconst(i)
          resid(i)=qswnet(i)+qlwin(i)-qlwout(i)-gzero(i)
          if (resid(i)>0.) then
            qevap(i)=resid(i)
          else
            qevap(i)=resid(i)*0.5
          end if
          if (ievap(i)==0) qevap(i)=0.0
          qsens(i)=resid(i)-qevap(i)
          resid(i)=0.
          evap(i)=qevap(i)/cphch(i)
          tvirts(i)=tzero(i)*(1.0+0.61*qzero(i))
          jevap(i)=1
          numit=numit+1
        end if
      end if
    end do ! loop 195
    !
    if (numit>0) then
      if (islfd<2) then
        call drcoef (cdm,cdh,rib,cflux,qzero,qa,zosclm,zosclh, &
                         crib,tvirts,tvirta,va,fi,jevap, &
                         ilg,il1,il2)
      else
        call flxsurfz(cdm,cdh,cflux,rib,ftemp,fvap,ilmo, &
                          ue,fcor,tpota,qa,zrslfm,zrslfh,va, &
                          tzero,qzero,h,zom,zoh, &
                          lzz0,lzz0t,fm,fh,ilg,il1,il2,fi,jevap,jl)
      end if
    end if
    !
  end if
  !
  !     * check for bad iteration temperatures.
  !
  ibad=0
  do i=il1,il2
    if (fi(i)>0. .and. (tzero(i)<123.16 .or. &
        tzero(i)>373.16)) then
      ibad=i
    end if
  end do ! loop 200
  !
  if (ibad/=0) then
    write(6,6275) ibad,jl,tzero(ibad),niter(ibad),isnow
    6275     format('0BAD ITERATION TEMPERATURE',3x,2i3,f16.2,2i4)
    write(6,6280) qswnet(ibad),qlwin(ibad),qsens(ibad), &
         qevap(ibad),gzero(ibad),cflux(ibad),rib(ibad)
    6280     format(2x,7f12.4)
    call xit('TSOLVE',-1)
  end if
  !
  !     * post-iteration clean-up.
  !
  nit=0
  do i=il1,il2
    if (fi(i)>0.) then
      if (((iwater(i)==1 .and. tzero(i)<tfrez) .or. &
          (iwater(i)==2 .and. tzero(i)>tfrez)) .or. &
          (isand(i,1)==-4 .and. tzero(i)>tfrez)) then
        tzero(i)=tfrez
        wzero(i)=0.622*611.0/padry(i)
        qzero(i)=wzero(i)/(1.0+wzero(i))
        tvirts(i)=tzero(i)*(1.0+0.61*qzero(i))
        iter(i)=1
        nit=nit+1
      else
        iter(i)=0
      end if
    end if
  end do ! loop 300
  !
  if (nit>0) then
    !
    !       * calculate surface drag coefficients (stability-dependent) and
    !       * other related quantities.
    !
    if (islfd<2) then
      call drcoef (cdm,cdh,rib,cflux,qzero,qa,zosclm,zosclh, &
                         crib,tvirts,tvirta,va,fi,iter, &
                         ilg,il1,il2)
    else
      call flxsurfz(cdm,cdh,cflux,rib,ftemp,fvap,ilmo, &
                          ue,fcor,tpota,qa,zrslfm,zrslfh,va, &
                          tzero,qzero,h,zom,zoh, &
                          lzz0,lzz0t,fm,fh,ilg,il1,il2,fi,iter,jl)
    end if
  end if
  !
  !     * remaining calculations.
  !
  do i=il1,il2
    if (fi(i)>0. .and. iter(i)==1) then
      qlwout(i)=sbc*tzero(i)*tzero(i)*tzero(i)*tzero(i)
      if (tzero(i)<tpota(i)) then
        qsens(i)=(rhoair(i)*sphair*cflux(i)+ezero)*(tzero(i)- &
                 tpota(i))
      else
        qsens(i)=rhoair(i)*sphair*cflux(i)*(tzero(i)- &
                 tpota(i))
      end if
      evap(i)=rhoair(i)*cflux(i)*(qzero(i)-qa(i))
      if (evap(i)>evpmax(i)) evap(i)=evpmax(i)
      qevap(i)=cphch(i)*evap(i)
      gzero(i)=gcoeff(i)*tzero(i)+gconst(i)
      qmelt(i)=qswnet(i)+qlwin(i)-qlwout(i)-qsens(i)-qevap(i)- &
                  gzero(i)
      resid(i)=0.0
      if (qmelt(i)<0.0) then
        qmelt(i)=qmelt(i)+qevap(i)
        qevap(i)=0.0
        evap(i) =0.0
      end if
    end if
    !
    if (fi(i)>0.) then
      if (abs(evap(i))<1.0e-8) then
        resid(i)=resid(i)+qevap(i)
        evap(i)=0.0
        qevap(i)=0.0
      end if
      if ((isnow==1 .and. qmelt(i)<0.0) .or. &
          (isnow==0 .and. qmelt(i)>0.0)) then
        gzero(i)=gzero(i)+qmelt(i)
        qmelt(i)=0.0
      end if
      !              qsens(i)=qsens(i)+0.5*resid(i)
      !              gzero(i)=gzero(i)+0.5*resid(i)
      qsens(i)=qsens(i)+resid(i)
      qswnet(i)=qswnet(i)+qtrans(i)
      evap(i)=evap(i)/rhow
      iterct(i,kf(i),niter(i))=iterct(i,kf(i),niter(i))+1
    end if
  end do ! loop 350
  !
  return
end

end module tsolve_mod