subroutine grdran(iveg,thliq,thice,tbarw,fdt,tfdt,basflw,tbasfl, &
                        runoff,trunof,qfg,wlost,fi,evap,r,zpond,dt, &
                        wexces,thlmax,thtest,thpor,thlret,thlmin, &
                        bi,psisat,grksat,thfc,delzw,xdrain,isand,lzf, &
                        igrn,igrd,igdr,ig,igp1,igp2,ilg,il1,il2,jl,n)
  !
  !     * oct 18/11 - m.lazare.   pass in "IGDR" as an input field
  !     *                         (originating in classb) rather
  !     *                         than repeating the calculation here
  !     *                         as an internal work field.
  !     * sep 11/11 - d.verseghy. change if condition on "J<IG"
  !     *                         to "J<IGDR(I)" in loops 400
  !     *                         and 500, to be consistent with
  !     *                         others.
  !     * dec 10/10 - d.verseghy. allow drainage at bedrock surface
  !     *                         anywhere in soil profile.
  !     * dec 23/09 - v.fortin.   new calculation of baseflow.
  !     * mar 31/09 - d.verseghy. pass in lzf, and zero out flows at
  !     *                         top and bottom of soil layers down
  !     *                         to layer containing wetting front
  !     *                         in cases where infiltration is
  !     *                         occurring.
  !     * jan 06/09 - d.verseghy. modified calculation of grksatf
  !     *                         adjustments to water flux
  !     *                         corrections in 500 loop.
  !     * mar 27/08 - d.verseghy. move viscosity adjustment to wprep.
  !     * oct 31/06 - r.soulis.   adjust grksat for viscosity of
  !     *                         water and presence of ice; adjust
  !     *                         thpor for presence of ice.
  !     * jun 06/06 - f.seglenieks. change calculation of grsbnd
  !     *                           to use harmonic mean instead of
  !     *                           geometric mean.
  !     * may 17/06 - d.verseghy. modify calculation of thlmax to
  !     *                         allow for oversaturated conditions.
  !     * mar 21/06 - d.verseghy. protect calculations of tbasfl and
  !     *                         trunof against division by zero.
  !     * mar 23/05 - r.soulis/d.verseghy. calculate grksat and
  !     *                         psisat at layer boundaries using
  !     *                         geometric mean; set baseflow to
  !     *                         grksat if thliq > thfc; add
  !     *                         calculation of runoff temperature.
  !     * mar 16/05 - d.verseghy. treat frozen soil water as ice
  !     *                         volume rather than as equivalent
  !     *                         liquid water volume.
  !     * sep 24/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * jul 27/04 - d.verseghy,y.delage. protect sensitive
  !     *                         calculations against roundoff errors.
  !     * dec 03/03 - d.verseghy. improve handling of capillary rise
  !     *                         vs. gravity drainage (especially
  !     *                         for organic soils).
  !     * jul 31/03 - d.verseghy. always calculate thlmax in 100 loop.
  !     * oct 23/02 - d.verseghy. refinement of test in 400 loop.
  !     * JUN 21/02 - D.VERSEGHY. BUGFIX IN CALCULATION OF FDT'S IN
  !     *                         400 loop; update subroutine call
  !     *                         shortened class4 common block.
  !     * may 21/02 - d.verseghy. streamline calculations for organic
  !     *                         soils and modify check on evaporation
  !     *                         rate.
  !     * dec 12/01 - d.verseghy. add separate calculation of baseflow
  !     *                         at bottom of soil column.
  !     * sep 28/00 - p.bartlett/d.verseghy. bug fix in calculation
  !     *                                    of psi in loop 200.
  !     * feb 08/00 - d.verseghy/l.spacek. minor bug fix in loop 600
  !     *                                  re. addressing of thliq.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         modifications to allow for variable
  !     *                         soil permeable depth.
  !     * dec 30/96 - d.verseghy. class - version 2.6.
  !     *                         bugfix in calculation of qfg.
  !     * aug 30/95 - d.verseghy. class - version 2.4.
  !     *                         additional diagnostic calculations.
  !     * aug 18/95 - d.verseghy. revisions to allow for inhomogeneity
  !     *                         between soil layers.
  !     * apr 24/92 - d.verseghy/m.lazare. class - version 2.1.
  !     *                                  revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. update soil layer temperatures and
  !     *                         liquid moisture contents for
  !     *                         non-infiltrating conditions (i.e.
  !     *                         no ponded water and no rainfall
  !     *                         occurring within current timestep).
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: iveg !<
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
  integer :: iptbad !<
  integer, intent(in) :: n !<
  !
  !     * input/output fields.
  !
  real, intent(inout) :: thliq (ilg,ig) !<
  real, intent(inout) :: thice (ilg,ig) !<
  real, intent(inout) :: tbarw (ilg,ig) !<
  real, intent(inout) :: fdt  (ilg,igp1) !<
  real, intent(inout) :: tfdt  (ilg,igp1) !<
  !
  real, intent(inout) :: basflw(ilg) !<
  real, intent(inout) :: tbasfl (ilg) !<
  real, intent(inout) :: runoff(ilg) !<
  real, intent(inout) :: trunof (ilg) !<
  real, intent(inout) :: qfg    (ilg) !<
  real, intent(inout) :: wlost (ilg) !<
  !
  !     * input fields.
  !
  real, intent(in) :: fi    (ilg) !<
  real, intent(in) :: evap  (ilg) !<
  real, intent(in) :: r     (ilg) !<
  real, intent(in) :: zpond (ilg) !<
  real, intent(in) :: dt    (ilg) !<
  !
  integer, intent(in)              :: igrn  (ilg) !<
  integer, intent(in)              :: lzf   (ilg) !<
  integer, intent(inout)              :: igrd  (ilg) !<
  integer, intent(in)              :: igdr  (ilg) !<
  !
  !     * work fields.
  !
  real, intent(inout) :: wexces(ilg) !<
  real, intent(inout) :: thlmax(ilg,ig) !<
  real, intent(inout) :: thtest(ilg,ig) !<
  real :: grksatf(ilg,ig) !<
  real :: thporf(ilg,ig) !<
  !
  !     * soil information arrays.
  !
  real, intent(in) :: thpor (ilg,ig) !<
  real, intent(in) :: thlret(ilg,ig) !<
  real, intent(in) :: thlmin(ilg,ig) !<
  real, intent(in) :: bi    (ilg,ig) !<
  real, intent(in) :: psisat(ilg,ig) !<
  real, intent(in) :: grksat(ilg,ig) !<
  real, intent(in) :: thfc  (ilg,ig) !<
  real, intent(in) :: delzw (ilg,ig) !<
  real, intent(in) :: xdrain(ilg) !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<
  !
  !     * temporary variables.
  !
  real :: thpbnd !<
  real :: thlbnd !<
  real :: dthldz !<
  real :: dthpdz !<
  real :: bbnd !<
  real :: grsbnd !<
  real :: pssbnd !<
  real :: grk !<
  real :: psi !<
  real :: wlimit !<
  real :: thsubl !<
  real :: thlthr !<
  real :: cch !<
  real :: asat !<
  real :: asatc !<
  real :: satb !<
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
  !     * determine points which satisfy conditions for these calculations
  !     * and store them as having non-zero values for work array "IGRD".
  !     * note that points which go through the routine "GRINFL" should
  !     * not go through this routine when it is called from classw.
  !     * the input array "IGRN" handles this condition (passed as
  !     * "IZERO" array when called from "WEND" or the end of "GRINFL").
  !
  do i=il1,il2
    if (fi (i)>0. .and. &
        isand(i,1)>-4 .and.dt(i)>0. .and.igrn(i)==0 .and. &
        (r(i)<1.0e-12 .and. zpond(i)<1.0e-12)) then
      igrd(i)=1
    else
      igrd(i)=0
    end if
  end do ! loop 50
  !
  !     * calculate maximum liquid water content of each soil layer
  !     * adjust grksat for viscosity of water and presence of ice
  !     * adjust thpor for presence of ice.
  !
  do j=1,ig
    do i=il1,il2
      if (igrd(i)>0.) then
        if (isand(i,j)>-3) then
          thlmax(i,j)=max((thpor(i,j)-thice(i,j)-0.00001), &
             thliq(i,j),thlmin(i,j))
          grksatf(i,j)=grksat(i,j)*(1.0-max(0.0,min((thpor(i,j)- &
             thlmin(i,j))/thpor(i,j),thice(i,j)/thpor(i,j))))**2
          thporf(i,j)=thlmax(i,j)
        else
          thlmax(i,j)=0.0
          grksatf(i,j)=0.0
          thporf(i,j)=0.0
        end if
      end if
    end do
  end do ! loop 100
  !
  !     * calculate theoretical flow rates at bottom of permeable soil
  !     * depth and between soil layers.
  !
  do i=il1,il2
    if (igrd(i)>0) then
      fdt(i,1)=-evap(i)*dt(i)
      if (delzw(i,igdr(i))>0.0001) then
        if (thliq(i,igdr(i))>thfc(i,igdr(i))) then
          cch=2.0*bi(i,igdr(i))+3.0
          asatc=1.0-(1.0/cch)
          asat=thliq(i,igdr(i))/thporf(i,igdr(i))
          satb=min(1.0,asat/asatc)
          fdt(i,igdr(i)+1)=grksatf(i,igdr(i))*dt(i)* &
                    xdrain(i)*satb**cch
        else
          fdt(i,igdr(i)+1)=0.0
        end if
      else
        fdt(i,igdr(i)+1)=0.0
      end if
    end if
  end do ! loop 150
  !
  do j=1,ig-1
    do i=il1,il2
      if (igrd(i)>0.) then
        if (j<igdr(i)) then
          if (thpor(i,j)>0.0.and.thpor(i,j+1)>0.0.and. &
              isand(i,j+1)>-3) then
            if (delzw(i,j+1)>delzw(i,j)) then
              thpbnd=(thporf(i,j)+thporf(i,j+1))/2.0
              thlbnd=(thliq(i,j)+thliq(i,j+1))/2.0
              dthldz=(thliq(i,j+1)-thlbnd)/delzw(i,j+1)+ &
                        (thlbnd-thliq(i,j))/delzw(i,j)
            else
              dthldz=2.0*(thliq(i,j+1)-thliq(i,j))/ &
                        (delzw(i,j+1)+delzw(i,j))
              thlbnd=thliq(i,j)+0.5*dthldz*delzw(i,j)
              dthpdz=2.0*(thporf(i,j+1)-thporf(i,j))/ &
                        (delzw(i,j+1)+delzw(i,j))
              thpbnd=thporf(i,j)+0.5*dthpdz*delzw(i,j)
            end if
            bbnd=(bi(i,j)+bi(i,j+1))/2.0
            !                  grsbnd=grksat(i,j)**(delzw(i,j)/(delzw(i,j)+
            !     1                delzw(i,j+1)))*grksat(i,j+1)**(delzw(i,j+1)/
            !     2                (delzw(i,j)+delzw(i,j+1)))
            grsbnd=grksatf(i,j)*grksatf(i,j+1)*(delzw(i,j)+ &
                 delzw(i,j+1))/(grksatf(i,j)*delzw(i,j+1)+ &
                 grksatf(i,j+1)*delzw(i,j))
            pssbnd=psisat(i,j)**(delzw(i,j)/(delzw(i,j)+ &
                 delzw(i,j+1)))*psisat(i,j+1)**(delzw(i,j+1)/ &
                 (delzw(i,j)+delzw(i,j+1)))
            grk=min(grsbnd*(thlbnd/thpbnd)**(2.*bbnd+3.), &
                    grsbnd)
            psi=max(pssbnd*(thlbnd/thpbnd)**(-bbnd),pssbnd)
            fdt(i,j+1)=grk*dt(i)*((-bbnd*psi*dthldz/thlbnd)+1.)
          else
            fdt(i,j+1)=0.0
          end if
          if (abs(thliq(i,j)-thliq(i,j+1))<0.05 .and. &
              fdt(i,j)<0.0) fdt(i,j+1)=0.0
          if (lzf(i)>0. .and. j<lzf(i)) fdt(i,j+1)=0.0
          if (lzf(i)>0. .and. j==lzf(i) .and. fdt(i,j+1) &
              <0.0) fdt(i,j+1)=0.0
        end if
      end if
    end do
  end do ! loop 200
  !
  !     * check for sustainable evaporation rate from top soil layer; if
  !     * liquid water supply is insufficient, try to remove water from
  !     * frozen soil moisture.
  !
  iptbad=0
  do j=1,ig
    do i=il1,il2
      if (igrd(i)>0 .and. j==1 .and. fdt(i,j)<0. .and. &
          delzw(i,j)>0.0) then
        thtest(i,j)=thliq(i,j)+fdt(i,j)/delzw(i,j)
        if (thtest(i,j)<thlmin(i,j)) then
          fdt(i,j)=fdt(i,j)+(thliq(i,j)-thlmin(i,j))* &
                 delzw(i,j)
          thliq(i,j)=thlmin(i,j)
          wexces(i)=-fdt(i,j)
          fdt(i,j)=0.0
          thsubl=wexces(i)*rhow/(rhoice*delzw(i,j))
          if (thliq(i,j)>0.0) then
            tbarw(i,j)=tbarw(i,j)-(clhmlt*rhoice*thsubl)/ &
                            (hcpw*thliq(i,j))
          end if
          if (thsubl<=thice(i,j)) then
            thice(i,j)=thice(i,j)-thsubl
          else
            thsubl=thsubl-thice(i,j)
            thice(i,j)=0.0
            qfg(i)=qfg(i)-fi(i)*thsubl*rhoice*delzw(i,j)/ &
                        delt
            wlost(i)=wlost(i)+thsubl*rhoice*delzw(i,j)
          end if
        end if
        if (thice(i,j)<0.) iptbad=i
      end if
      !
      !     * ensure that calculated water flows between soil layers do not
      !     * cause liquid moisture content of any layer to fall below the
      !     * residual value or to exceed the calculated maximum.
      !
      if (igrd(i)>0) then
        if (thliq(i,j)<=(thlmin(i,j)+0.001) &
            .and. j<=igdr(i)) then
          if (fdt(i,j)<=0. .and. fdt(i,j+1)>=0.) then
            fdt(i,j)=0.0
            fdt(i,j+1)=0.0
          else if (fdt(i,j)>=0. .and. fdt(i,j+1)>0.) then
            fdt(i,j+1)=0.0
          else if (fdt(i,j)<0. .and. fdt(i,j+1)<=0.) then
            fdt(i,j)=0.0
          end if
        end if
      end if
      if (igrd(i)>0. .and. isand(i,j)==-2 .and. &
          thliq(i,j)<=thlret(i,j)) then
        if (fdt(i,j+1)>0.0) fdt(i,j+1)=0.0
      end if
    end do
  end do ! loop 250
  !
  if (iptbad/=0) then
    write(6,6500) iptbad,jl,iveg,thice(iptbad,1)
    6500     format('0AT (I,J)=(',i3,',',i3,'), IVEG=',i2,' THICE(1)= ', &
             e13.5)
    call xit('GRDRAN',-1)
  end if
  !
  do j=ig,1,-1
    do i=il1,il2
      if (igrd(i)>0) then
        if (thliq(i,j)>=(thlmax(i,j)-0.001) &
            .and. j<=igdr(i)) then
          if (fdt(i,j)>=0. .and. fdt(i,j+1)<=0.) then
            fdt(i,j)=0.0
            fdt(i,j+1)=0.0
          else if (fdt(i,j)>0. .and. fdt(i,j+1)>=0.) then
            if (fdt(i,j)>fdt(i,j+1)) fdt(i,j)=fdt(i,j+1)
          else if (fdt(i,j)<=0. .and. fdt(i,j+1)<0.) then
            if (fdt(i,j+1)<fdt(i,j)) fdt(i,j+1)=fdt(i,j)
          end if
        end if
      end if
    end do
  end do ! loop 300
  !
  do j=1,ig
    do i=il1,il2
      if (igrd(i)>0.) then
        if (j<=igdr(i) .and. isand(i,j)/=-3) then
          thtest(i,j)=thliq(i,j)+(fdt(i,j)-fdt(i,j+1))/delzw(i,j)
          if (isand(i,j) == -2 .and. j /= 1) then
            thlthr=min(thlret(i,j),thliq(i,j))
          else
            thlthr=thlmin(i,j)
          end if
          if (thtest(i,j)<thlthr) then
            if (fdt(i,j+1)>0.) then
              fdt(i,j+1)=fdt(i,j)+(thliq(i,j)-thlthr)* &
                     delzw(i,j)
            else
              fdt(i,j)=fdt(i,j+1)-(thliq(i,j)-thlthr)* &
                     delzw(i,j)
            end if
            thtest(i,j)=thlthr
            if (j<igdr(i)) then
              if (delzw(i,j+1)>0.0) thtest(i,j+1)=thliq(i,j+1) &
                  +(fdt(i,j+1)-fdt(i,j+2))/delzw(i,j+1)
            end if
            if (j>1) then
              if (delzw(i,j-1)>0.0) thtest(i,j-1)=thliq(i,j-1) &
                  +(fdt(i,j-1)-fdt(i,j))/delzw(i,j-1)
            end if
          end if
        else
          thtest(i,j)=0.0
        end if
      end if
    end do
  end do ! loop 400
  !
  do j=ig,1,-1
    do i=il1,il2
      if (igrd(i)>0) then
        if (thtest(i,j)>thlmax(i,j) .and. j<=igdr(i)) then
          wlimit=max((thlmax(i,j)-thliq(i,j)),0.0)*delzw(i,j)
          wexces(i)=(thtest(i,j)-thlmax(i,j))*delzw(i,j)
          if (fdt(i,j)>0. .and. fdt(i,j+1)<=0.) then
            if (-fdt(i,j+1)>wlimit) then
              fdt(i,j+1)=-wlimit
              fdt(i,j)=0.0
            else
              fdt(i,j)=fdt(i,j)-wexces(i)
            end if
            !                if (fdt(i,j)>=wlimit)             then
            !                   fdt(i,j)=wlimit
            !                   fdt(i,j+1)=0.0
            !                else
            !                   fdt(i,j+1)=fdt(i,j)-wlimit
            !                end if
          else if (fdt(i,j)>0. .and. fdt(i,j+1)>=0.) then
            fdt(i,j)=fdt(i,j)-wexces(i)
          else if (fdt(i,j)<=0. .and. fdt(i,j+1)<0.) then
            fdt(i,j+1)=fdt(i,j+1)+wexces(i)
            if (j<igdr(i)) then
              if (fdt(i,j+2)<0.) fdt(i,j+2)=0.0
            end if
          end if
          do k=1,ig
            if (delzw(i,k)>0.0) then
              thtest(i,k)=thliq(i,k)+(fdt(i,k)-fdt(i,k+1))/ &
                             delzw(i,k)
            end if
          end do ! loop 450
        end if
      end if
    end do
  end do ! loop 500
  !
  iptbad=0
  do i=il1,il2
    if (igrd(i)>0) then
      if (fdt(i,igdr(i)+1)<0.) then
        wexces(i)=-fdt(i,igdr(i)+1)
        do j=1,igdr(i)+1
          fdt(i,j)=fdt(i,j)+wexces(i)
        end do ! loop 550
        thsubl=wexces(i)*rhow/(rhoice*delzw(i,1))
        if (thliq(i,1)>0.0) then
          tbarw(i,1)=tbarw(i,1)-(clhmlt*rhoice*thsubl)/ &
                            (hcpw*thliq(i,1))
        end if
        if (thsubl<=thice(i,1)) then
          thice(i,1)=thice(i,1)-thsubl
        else
          thsubl=thsubl-thice(i,1)
          thice(i,1)=0.0
          qfg(i)=qfg(i)-fi(i)*thsubl*rhoice*delzw(i,1)/ &
                        delt
          wlost(i)=wlost(i)+thsubl*rhoice*delzw(i,1)
        end if
        if (thice(i,1)<0.0) iptbad=i
      end if
      !
      !     * calculate drainage from bottom of soil column and re-evaluate
      !     * soil layer temperatures and liquid moisture contents after
      !     * water movement.
      !
      tfdt(i,1)=tbarw(i,1)
      tfdt(i,igdr(i)+1)=tbarw(i,igdr(i))
      if (fdt(i,igdr(i)+1)>0.0) then
        if ((basflw(i)+fi(i)*fdt(i,igdr(i)+1))>0.0) &
            tbasfl(i)=(tbasfl(i)*basflw(i)+(tfdt(i,igdr(i)+1)+ &
            tfrez)*fi(i)*fdt(i,igdr(i)+1))/(basflw(i)+fi(i)* &
            fdt(i,igdr(i)+1))
        basflw(i)=basflw(i)+fi(i)*fdt(i,igdr(i)+1)
        if ((runoff(i)+fdt(i,igdr(i)+1))>0.0) &
            trunof(i)=(trunof(i)*runoff(i)+(tfdt(i,igdr(i)+1)+ &
            tfrez)*fdt(i,igdr(i)+1))/(runoff(i)+ &
            fdt(i,igdr(i)+1))
        runoff(i)=runoff(i)+fdt(i,igdr(i)+1)
      end if
    end if
  end do ! loop 600
  !
  if (iptbad/=0) then
    write(6,6500) iptbad,jl,iveg,thice(iptbad,1)
    call xit('GRDRAN',-3)
  end if
  !
  do j=1,ig
    do i=il1,il2
      if (igrd(i)>0) then
        if (j<=igdr(i)) then
          if (j<igdr(i)) then
            if (fdt(i,j+1)>0.) then
              tfdt(i,j+1)=tbarw(i,j)
            else
              tfdt(i,j+1)=tbarw(i,j+1)
            end if
          end if
          if (thtest(i,j)>0.0 .and. delzw(i,j)>0.0) then
            tbarw(i,j)=(thliq(i,j)*tbarw(i,j)+(fdt(i,j)*tfdt(i,j)- &
                       fdt(i,j+1)*tfdt(i,j+1))/delzw(i,j))/ &
                       thtest(i,j)
          end if
          thliq(i,j)=thtest(i,j)
        end if
      end if
    end do
  end do ! loop 700
  !
  return
end
