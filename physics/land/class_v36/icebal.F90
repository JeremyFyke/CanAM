subroutine icebal(tbar,tpond,zpond,tsnow,rhosno,zsnow,hcpsno, &
                        albsno,hmfg,htcs,htc,wtrs,wtrg,gflux, &
                        runoff,trunof,ovrflw,tovrfl,zplim,ggeo, &
                        fi,evap,r,tr,gzero,g12,g23,hcp,qmelt,wsnow, &
                        zmat,tmove,wmove,zrmdr,tadd,zmove,tbot,delz, &
                        isand,icont,iwf,ig,igp1,igp2,ilg,il1,il2,jl,n)
  !
  !     * dec 27/07 - d.verseghy. add geothermal heat flux; add ice mass
  !     *                         loss to runoff.
  !     * nov 01/06 - d.verseghy. allow ponding of water on ice sheets.
  !     * mar 24/06 - d.verseghy. allow for presence of water in snow.
  !     * oct 07/05 - d.verseghy. modify for cases where ig>3.
  !     * mar 30/05 - d.verseghy. add runoff temperature calculation
  !     *                         remove update to wtrg in loop 300
  !     *                         (bugfix).
  !     * sep 24/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * jun 24/02 - d.verseghy. update subroutine call; shortened
  !     *                         class4 common block.
  !     * dec 12/01 - d.verseghy. pass in switch to calculate surface flow
  !     *                         only if watflood routines are not called.
  !     * nov 16/98 - m.lazare.   "WTRG" updated to gain ice mass as "WTRS"
  !     *                         loses snow mass in snow->ice conversion
  !     *                         (two places).
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         modifications to allow for variable
  !     *                         soil permeable depth.
  !     * jan 02/96 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics.
  !     * aug 18/95 - d.verseghy. class - version 2.4.
  !     *                         revisions to allow for inhomogeneity
  !     *                         between soil layers in main code.
  !     * jul 30/93 - d.verseghy/m.lazare. class - version 2.2.
  !     *                                  new diagnostic fields.
  !     * apr 24/92 - d.verseghy/m.lazare. class - version 2.1.
  !     *                                  revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. step ahead "SOIL" layer temperatures
  !     *                         over continental ice sheets; assign
  !     *                         ponded water to runoff; adjust layer
  !     *                         depths for accumulation/ablation.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: iwf !<
  integer, intent(in) :: ig !<
  integer, intent(in) :: igp1 !<
  integer, intent(in) :: igp2 !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer, intent(in) :: n !<
  !
  !     * input/output fields.
  !
  real, intent(inout) :: tbar  (ilg,ig) !<
  real, intent(inout) :: hmfg  (ilg,ig) !<
  real, intent(inout) :: htc   (ilg,ig) !<
  real, intent(inout) :: gflux (ilg,ig) !<
  !
  real, intent(inout) :: tpond (ilg) !<
  real, intent(inout) :: zpond (ilg) !<
  real, intent(inout) :: tsnow (ilg) !<
  real, intent(inout) :: rhosno(ilg) !<
  real, intent(inout) :: zsnow (ilg) !<
  real, intent(inout) :: hcpsno(ilg) !<
  real, intent(inout) :: albsno(ilg) !<
  real, intent(inout) :: htcs  (ilg) !<
  real, intent(inout) :: wtrs  (ilg) !<
  real, intent(inout) :: wtrg  (ilg) !<
  real, intent(inout) :: runoff(ilg) !<
  real, intent(inout) :: trunof(ilg) !<
  real, intent(inout) :: ovrflw(ilg) !<
  real, intent(inout) :: tovrfl(ilg) !<
  !
  !     * input fields.
  !
  real, intent(in) :: fi    (ilg) !<
  real, intent(in) :: evap  (ilg) !<
  real, intent(in) :: r     (ilg) !<
  real, intent(in) :: tr    (ilg) !<
  real, intent(in) :: gzero (ilg) !<
  real, intent(in) :: g12   (ilg) !<
  real, intent(in) :: g23   (ilg) !<
  real, intent(inout) :: qmelt (ilg) !<
  real, intent(inout) :: wsnow (ilg) !<
  real, intent(in) :: zplim (ilg) !<
  real, intent(in) :: ggeo  (ilg) !<
  !
  real, intent(in), dimension(ilg,ig) :: hcp !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<
  !
  real, intent(in), dimension(ig) :: delz !<
  !
  !     * work fields.
  !
  real, intent(inout) :: zmat  (ilg,igp2,igp1) !<
  real, intent(inout) :: tmove (ilg,igp2) !<
  real, intent(inout) :: wmove (ilg,igp2) !<
  real, intent(inout) :: zrmdr (ilg,igp1) !<
  !
  real, intent(inout) :: tadd  (ilg) !<
  real, intent(inout) :: zmove (ilg) !<
  real, intent(inout) :: tbot  (ilg) !<
  !
  integer, intent(inout), dimension(ilg) :: icont !<
  !
  !     * temporary variables.
  !
  real :: tzero !<
  real :: radd !<
  real :: qadd !<
  real :: zmelt !<
  real :: gp1 !<
  real :: hcool !<
  real :: hwarm !<
  real :: hfrez !<
  real :: zfrez !<
  real :: snoconv !<
  !
  !     * common block parameters.
  !
  real :: delt !<
  real :: tfrez !<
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
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  !-----------------------------------------------------------------------
  !
  !     * add rainfall or snowmelt to ponded water and assign excess
  !     * to runoff.  check for pond freezing.
  !
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)==-4) then
      if (r(i)>0.) then
        radd=r(i)*delt
        tpond(i)=((tpond(i)+tfrez)*zpond(i)+(tr(i)+tfrez)* &
                radd)/(zpond(i)+radd)-tfrez
        zpond(i)=zpond(i)+radd
        htc (i,1)=htc(i,1)+fi(i)*(tr(i)+tfrez)*hcpw* &
                      radd/delt
      end if
      if (iwf==0 .and. (zpond(i)-zplim(i))>1.0e-8) then
        trunof(i)=(trunof(i)*runoff(i)+(tpond(i)+tfrez)* &
                    (zpond(i)-zplim(i)))/(runoff(i)+zpond(i)- &
                    zplim(i))
        runoff(i)=runoff(i)+zpond(i)-zplim(i)
        tovrfl(i)=(tovrfl(i)*ovrflw(i)+(tpond(i)+tfrez)* &
                    fi(i)*(zpond(i)-zplim(i)))/(ovrflw(i)+ &
                    fi(i)*(zpond(i)-zplim(i)))
        ovrflw(i)=ovrflw(i)+fi(i)*(zpond(i)-zplim(i))
        htc(i,1)=htc(i,1)-fi(i)*(tpond(i)+tfrez)*hcpw* &
                    (zpond(i)-zplim(i))/delt
        zpond(i)=min(zpond(i),zplim(i))
      end if
      if (tpond(i)>0.001) then
        hcool=tpond(i)*hcpw*zpond(i)
        hwarm=-tbar(i,1)*hcpice*delz(1)
        if (hwarm>hcool) then
          tbar(i,1)=tbar(i,1)+hcool/(hcpice*delz(1))
          tpond(i)=0.0
        else
          tbar(i,1)=0.0
          tpond(i)=0.0
          qmelt(i)=qmelt(i)+(hcool-hwarm)/delt
        end if
      end if
    end if
  end do ! loop 100
  !
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)==-4) then
      if (tbar(i,1)<-2.0 .and. zpond(i)>1.0e-8) then
        hfrez=zpond(i)*rhow*clhmlt
        hwarm=-tbar(i,1)*hcpice*delz(1)
        if (hwarm>=hfrez) then
          tbar(i,1)=tbar(i,1)+hfrez/(hcpice*delz(1))
          hmfg(i,1)=hmfg(i,1)-fi(i)*hfrez/delt
          htc(i,1)=htc(i,1)-fi(i)*hcpw*tfrez*zpond(i)/delt
          zfrez=zpond(i)*rhow/rhoice
          zpond(i)=0.0
          tpond(i)=0.0
          htcs(i)=htcs(i)+fi(i)*hcpice*tfrez*zfrez/delt
          if (.not.(zsnow(i)>0.0)) albsno(i)=0.50
          tsnow(i)=((tsnow(i)+tfrez)*hcpsno(i)*zsnow(i)+ &
                      tfrez*hcpice*zfrez) &
                      /(hcpsno(i)*zsnow(i)+hcpice*zfrez)-tfrez
          rhosno(i)=(rhosno(i)*zsnow(i)+rhoice*zfrez)/ &
                     (zsnow(i)+zfrez)
          zsnow(i)=zsnow(i)+zfrez
          hcpsno(i)=hcpice*rhosno(i)/rhoice+hcpw*wsnow(i)/ &
                     (rhow*zsnow(i))
          wtrs(i)=wtrs(i)+fi(i)*zfrez*rhoice/delt
          wtrg(i)=wtrg(i)-fi(i)*zfrez*rhoice/delt
        end if
      end if
    end if
  end do ! loop 125
  !
  !     * step ahead ice layer temperatures.
  !
  if (ig>3) then
    do j=4,ig
      do i=il1,il2
        if (fi(i)>0. .and. isand(i,1)==-4) then
          gflux(i,j)=2.0*tcglac*(tbar(i,j-1)-tbar(i,j))/ &
                        (delz(j-1)+delz(j))
        end if
      end do
    end do ! loop 150
  end if
  !
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)==-4) then
      if (ig==3) then
        tzero=tbar(i,1)+delz(1)*(gzero(i)+0.5*g12(i))/ &
                 (3.0*tcglac)
        tbot(i)=tzero-(g23(i)*(delz(3)+delz(2))+g12(i)* &
                     (delz(1)+delz(2))+gzero(i)*delz(1))/ &
                     (2.0*tcglac)
        tbar(i,3)=tbar(i,3)-ggeo(i)*delt/ &
                     (hcp(i,3)*delz(3))
      else
        tbot(i)=tbar(i,ig)
      end if
      tbar(i,1)=tbar(i,1)+(gzero(i)-g12(i))*delt/ &
                    (hcp(i,1)*delz(1))
      tbar(i,2)=tbar(i,2)+(g12(i)-g23(i))*delt/ &
                    (hcp(i,2)*delz(2))
      tbar(i,3)=tbar(i,3)+g23(i)*delt/ &
                    (hcp(i,3)*delz(3))
      gflux(i,1)=gzero(i)
      gflux(i,2)=g12(i)
      gflux(i,3)=g23(i)
    end if
  end do ! loop 200
  !
  if (ig>3) then
    do j=3,ig
      do i=il1,il2
        if (fi(i)>0. .and. isand(i,1)==-4) then
          htc (i,j)=htc(i,j)-fi(i)*(tbar(i,j)+tfrez)*hcpice* &
                   delz(j)/delt
          if (j==3) then
            tbar(i,j)=tbar(i,j)-gflux(i,j+1)*delt/ &
                       (hcp(i,j)*delz(j))
          else if (j==ig) then
            tbar(i,j)=tbar(i,j)+(gflux(i,j)-ggeo(i))*delt/ &
                       (hcp(i,j)*delz(j))
          else
            tbar(i,j)=tbar(i,j)+(gflux(i,j)-gflux(i,j+1))*delt/ &
                       (hcp(i,j)*delz(j))
          end if
          htc (i,j)=htc(i,j)+fi(i)*(tbar(i,j)+tfrez)*hcpice* &
                   delz(j)/delt
        end if
      end do
    end do ! loop 250
  end if
  !
  !     * if layer temperatures overshoot zero, add excess heat to
  !     * heat of melting.
  !
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4) then
        if (tbar(i,j)>0.) then
          qadd=tbar(i,j)*hcpice*delz(j)/delt
          qmelt(i)=qmelt(i)+qadd
          htc(i,j)=htc(i,j)-fi(i)*qadd
          htc(i,1)=htc(i,1)+fi(i)*qadd
          tbar(i,j)=0.0
        end if
        htc(i,j)=htc(i,j)-fi(i)*(tbar(i,j)+tfrez)*hcpice* &
                  delz(j)/delt
      end if
    end do
  end do ! loop 300
  !
  !     * apply calculated heat of melting to upper ice layer; add melted
  !     * water to total runoff; calculate depth of ice removed by melting
  !     * and sublimation; recalculate ice layer temperatures.
  !
  do j=1,ig-1
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4) then
        tmove(i,j)=tbar(i,j+1)
      end if
    end do
  end do ! loop 325
  !
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)==-4) then
      if (qmelt(i)>0. .or. evap(i)>0.) then
        tmove(i,ig)=tbot(i)
        zmelt=qmelt(i)*delt/((0.0-tbar(i,1))*hcpice+ &
                   clhmlt*rhoice)
        if (zmelt>0.) then
          trunof(i)=(trunof(i)*runoff(i)+tfrez*zmelt* &
                    rhoice/rhow)/(runoff(i)+zmelt*rhoice/rhow)
          tovrfl(i)=(tovrfl(i)*ovrflw(i)+tfrez*fi(i)*zmelt* &
                    rhoice/rhow)/(ovrflw(i)+fi(i)*zmelt*rhoice/ &
                    rhow)
        end if
        runoff(i)=runoff(i)+zmelt*rhoice/rhow
        ovrflw(i)=ovrflw(i)+fi(i)*zmelt*rhoice/rhow
        hmfg(i,1)=hmfg(i,1)+fi(i)*clhmlt*rhoice*zmelt/delt
        htc (i,1)=htc(i,1)-fi(i)*(qmelt(i)-clhmlt*rhoice* &
                      zmelt/delt)
        zmove (i)=zmelt+evap(i)*delt*rhow/rhoice
        wtrg  (i)=wtrg(i)+fi(i)*zmove(i)*rhoice/delt
      end if
    end if
  end do ! loop 350
  !
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4 .and. &
          (qmelt(i)>0. .or. evap(i)>0.)) then
        tbar(i,j)=(tbar(i,j)*(delz(j)-zmove(i))+tmove(i,j)* &
                    zmove(i))/delz(j)
      end if
    end do
  end do ! loop 400
  !
  !     * if snow pack exceeds 100 kg m-2 or snow density exceeds
  !     * 900 kg m-3, convert excess to ice and move the locations
  !     * of the ice layers accordingly.
  !
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)==-4) then
      icont(i)=0
      snoconv=0.
      htcs(i)=htcs(i)-fi(i)*(tsnow(i)+tfrez)*hcpsno(i)* &
                 zsnow(i)/delt
      if ((rhosno(i)*zsnow(i))>100.) then
        snoconv=rhosno(i)*zsnow(i)-100.
        wmove(i,1)=snoconv/rhoice
        tmove(i,1)=tsnow(i)
        wtrs(i)=wtrs(i)-fi(i)*wmove(i,1)*rhoice/delt
        wtrg(i)=wtrg(i)+fi(i)*wmove(i,1)*rhoice/delt
        zsnow(i)=zsnow(i)-wmove(i,1)
        rhosno(i)=100.0/zsnow(i)
        hcpsno(i)=hcpice*rhosno(i)/rhoice+hcpw*wsnow(i)/ &
                 (rhow*zsnow(i))
        icont(i)=1
      else if (rhosno(i)>=900.) then
        snoconv=zsnow(i)*rhosno(i)
        wmove(i,1)=snoconv/rhoice
        tmove(i,1)=tsnow(i)
        wtrs(i)=wtrs(i)-fi(i)*(snoconv+wsnow(i))/delt
        wtrg(i)=wtrg(i)+fi(i)*(snoconv+wsnow(i))/delt
        zsnow(i)=0.0
        rhosno(i)=0.0
        hcpsno(i)=0.0
        if (wsnow(i)>0.0) then
          trunof(i)=(trunof(i)*runoff(i)+(tsnow(i)+tfrez)* &
                       wsnow(i)/rhow)/(runoff(i)+wsnow(i)/rhow)
          runoff(i)=runoff(i)+wsnow(i)/rhow
          tovrfl(i)=(tovrfl(i)*ovrflw(i)+(tsnow(i)+tfrez)* &
                       fi(i)*wsnow(i)/rhow)/(ovrflw(i)+fi(i)* &
                       wsnow(i)/rhow)
          ovrflw(i)=ovrflw(i)+fi(i)*wsnow(i)/rhow
        end if
        tsnow(i)=0.0
        wsnow(i)=0.0
        icont(i)=1
      end if
      htcs(i)=htcs(i)+fi(i)*(tsnow(i)+tfrez)*hcpsno(i)* &
                 zsnow(i)/delt
      if (snoconv>0.) trunof(i)=(trunof(i)*runoff(i)+ &
          tbar(i,ig)*snoconv/rhow)/(runoff(i)+snoconv/rhow)
      runoff(i)=runoff(i)+snoconv/rhow
    end if
  end do ! loop 500
  !
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4) then
        zrmdr(i,j)=delz(j)
      end if
    end do
  end do ! loop 550
  !
  do j=1,ig
    do k=1,ig+1
      do i=il1,il2
        if (fi(i)>0. .and. isand(i,1)==-4 .and. &
            icont(i)==1) then
          zmat(i,k,j)=0.0
        end if
      end do
    end do
  end do ! loop 600
  !
  do j=2,ig+1
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4 .and. &
          icont(i)==1) then
        wmove(i,j)=delz(j-1)
        tmove(i,j)=tbar(i,j-1)
      end if
    end do
  end do ! loop 650
  !
  do k=1,ig+1
    do j=1,ig
      do i=il1,il2
        if (fi(i)>0. .and. isand(i,1)==-4 .and. &
            icont(i)==1) then
          if (zrmdr(i,j)>0. .and. wmove(i,k)>0.) then
            zmat(i,k,j)=wmove(i,k)
            if (zmat(i,k,j)>=zrmdr(i,j)) then
              zmat(i,k,j)=zrmdr(i,j)
              wmove(i,k)=wmove(i,k)-zrmdr(i,j)
              zrmdr(i,j)=0.0
            else
              zrmdr(i,j)=zrmdr(i,j)-zmat(i,k,j)
              wmove(i,k)=0.0
            end if
          end if
        end if
      end do
    end do
  end do ! loop 700
  !
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4) then
        tadd(i)=0.
      end if
    end do ! loop 750
    !
    do k=1,ig+1
      do i=il1,il2
        if (fi(i)>0. .and. isand(i,1)==-4 .and. &
            icont(i)==1) then
          tadd(i)=tadd(i)+tmove(i,k)*zmat(i,k,j)
        end if
      end do
    end do ! loop 800
    !
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)==-4) then
        tadd(i)=tadd(i)+tbar(i,j)*zrmdr(i,j)
        tbar(i,j)=tadd(i)/delz(j)
        htc(i,j)=htc(i,j)+fi(i)*(tbar(i,j)+tfrez)*hcpice* &
                      delz(j)/delt
      end if
    end do ! loop 850
  end do ! loop 900
  !
  return
end
