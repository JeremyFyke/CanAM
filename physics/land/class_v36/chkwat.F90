subroutine chkwat(isfc,pcpr,evap,runoff,wlost,raican,snocan, &
                        raicni,snocni,zpond,zpondi,thliq,thice, &
                        thliqi,thicei,zsnow,rhosno,xsnow,snowi, &
                        wsnow,wsnowi,fcs,fgs,fi,bal,thpor,thlmin, &
                        delzw,isand,ig,ilg,il1,il2,jl,n)
  !
  !     * apr 28/10 - b.dugas.    introduce separate accuracy limits
  !     *                         for bal and for the other checks.
  !     * jun 06/06 - d.verseghy. modify check on runoff.
  !     * apr 03/06 - d.verseghy. allow for presence of water in snow.
  !     * sep 26/05 - d.verseghy. remove hard coding of ig=3 in 300 loop.
  !     * sep 23/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * aug 04/04 - d.verseghy. relax accuracy limit for water
  !     *                         balance check, consistent with
  !     *                         roundoff error constraints.
  !     * jun 25/02 - d.verseghy. rename variables for clarity; updates
  !     *                         caused by conversion of ponding depth
  !     *                         to a prognostic variable; shortened
  !     *                         class4 common block.
  !     * may 23/02 - d.verseghy. move calculation of "XSNOW" into
  !     *                         this routine.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         modifications to allow for variable
  !     *                         soil permeable depth.
  !     * aug 24/95 - d.verseghy. class - version 2.4.
  !     *                         rationalize use of wlost.
  !     *                         also introduce new value of acclmt
  !     *                         corresponding to 3 mm/yr as used
  !     *                         by the pilps community.
  !     * aug 18/95 - d.verseghy. revisions to allow for inhomogeneity
  !     *                         between soil layers.
  !     * jan 31/94 - d.verseghy. local version for climate research
  !     *                         network: check raican and snocan
  !     *                         against -acclmt instead of against 0.
  !     * aug 16/93 - d.verseghy. class - version 2.2.
  !     *                         return water balance check to routine
  !     *                         use (commented out in previous version)
  !     *                         and rename subroutine from "CHKVAL"
  !     *                         to "CHKWAT".
  !     * may 15/92 - m.lazare.   class - version 2.1.
  !     *                         moisture balance checks extracted from
  !     *                         "CLASSW" and vectorized.
  !     * apr 11/89 - d.verseghy. the following moisture balance checks
  !     *                         are carried out: intercepted moisture
  !     *                         stores and local runoff must be >=0
  !     *                         liquid soil layer moisture stores must
  !     *                         be less than the pore volume and greater
  !     *                         than the limiting value "THLMIN"; frozen
  !     *                         soil layer moisture stores must be less
  !     *                         than the maximum available volume (the
  !     *                         pore volume - thlmin) and ge.0; and the
  !     *                         moisture balance of the total canopy/
  !     *                         snow/soil column must be within a
  !     *                         specified tolerance.  the tolerance
  !     *                         level adopted is designated by "ACCLMT".
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: isfc !<
  integer, intent(in) :: ig !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer :: i !<
  integer :: j !<
  integer :: k !<
  !
  integer :: iptbad !<
  integer :: jptbad !<
  integer :: kptbad !<
  integer :: iptbdi !<
  integer :: jptbdi !<
  integer :: kptbdi !<
  integer :: lptbdi !<
  integer :: iptbdj !<
  integer :: jptbdj !<
  integer :: kptbdj !<
  integer :: lptbdj !<
  integer, intent(in) :: n !<
  !
  !     * input fields.

  real, intent(in) :: pcpr  (ilg) !<
  real, intent(in) :: evap  (ilg) !<
  real, intent(in) :: runoff(ilg) !<
  real, intent(in) :: wlost (ilg) !<
  real, intent(in) :: raican(ilg) !<
  real, intent(in) :: snocan(ilg) !<
  real, intent(in) :: raicni(ilg) !<
  real, intent(in) :: snocni(ilg) !<
  real, intent(in) :: zpond (ilg) !<
  real, intent(in) :: zpondi(ilg) !<
  real, intent(in) :: zsnow (ilg) !<
  real, intent(in) :: rhosno(ilg) !<
  real, intent(inout) :: xsnow (ilg) !<
  real, intent(in) :: snowi (ilg) !<
  real, intent(in) :: wsnow (ilg) !<
  real, intent(in) :: wsnowi(ilg) !<
  real, intent(in) :: fcs   (ilg) !<
  real, intent(in) :: fgs   (ilg) !<
  real, intent(in) :: fi    (ilg) !<
  !
  real, intent(in) :: thliq (ilg,ig) !<
  real, intent(in) :: thice (ilg,ig) !<
  real, intent(in) :: thliqi(ilg,ig) !<
  real, intent(in) :: thicei(ilg,ig) !<
  !
  !     * work arrays.
  !
  real, intent(inout), dimension(ilg) :: bal !<
  !
  !     * temporary variables.
  !
  real :: acclmt !<
  real :: ballmt !<
  real :: canfac !<
  real :: snofac !<
  !
  !     * soil information arrays.
  !
  real, intent(in) :: thpor (ilg,ig) !<
  real, intent(in) :: thlmin(ilg,ig) !<
  real, intent(in) :: delzw (ilg,ig) !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<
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
  !
  !      acclmt=3.0*delt/3.1536e7
  acclmt=1.0e-3
  ballmt=1.1e-1
  !-----------------------------------------------------------------------
  if (isfc==1 .or. isfc==3) then
    iptbad=0
    jptbad=0
  end if
  kptbad=0
  do i=il1,il2
    if (fi(i)>0. .and. isand(i,1)>-4) then
      if (isfc==1 .or. isfc==3) then
        if (raican(i)<(-1.0*acclmt)) iptbad=i
        if (snocan(i)<(-1.0*acclmt)) jptbad=i
      end if
      if (runoff(i)<(-1.0*acclmt)) kptbad=i
    end if
  end do ! loop 100
  !
  if (isfc==1 .or. isfc==3) then
    if (iptbad/=0) then
      write(6,6100) iptbad,jl,isfc,raican(iptbad)
      6100        format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' RAICAN = ', &
                e13.5)
      call xit('CHKWAT',-1)
    end if
    if (jptbad/=0) then
      write(6,6150) jptbad,jl,isfc,snocan(jptbad)
      6150        format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' SNOCAN = ', &
                e13.5)
      call xit('CHKWAT',-2)
    end if
  end if
  if (kptbad/=0) then
    write(6,6200) kptbad,jl,isfc,runoff(kptbad)
    6200    format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' RUNOFF = ', &
            e13.5)
    call xit('CHKWAT',-3)
  end if
  !
  iptbdi=0
  jptbdi=0
  kptbdi=0
  lptbdi=0
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. isand(i,1)>-4) then
        if ((thliq(i,j)-thpor(i,j))>acclmt) then
          write(6,6009) i,j,n,thliq(i,j),thpor(i,j),delzw(i,j), &
                       thice(i,j),thliqi(i,j),thicei(i,j), &
                       zpond(i),zpondi(i),isand(i,j)
6009      format(2x,3i6,8f16.8,i6)
          do k=1,ig
            write(6,6008) k,thliq(i,k),thliqi(i,k),thice(i,k), &
                       thicei(i,k),delzw(i,k),thpor(i,k),isand(i,k)
6008        format(2x,i6,6f14.8,i6)
          end do ! loop 145
          iptbdi=i
          iptbdj=j
        end if
        if (thliq(i,j)<(thlmin(i,j)-acclmt) .and. &
            isand(i,j)/=-3) then
          jptbdi=i
          jptbdj=j
        end if
        if ((thice(i,j)*rhoice/rhow-thpor(i,j)+thlmin(i,j)) &
            >acclmt.and.isand(i,j)/=-3) then
          kptbdi=i
          kptbdj=j
        end if
        if (thice(i,j)<-1.*acclmt) then
          lptbdi=i
          lptbdj=j
        end if
      end if
    end do
  end do ! loop 150
  !
  if (iptbdi/=0) then
    write(6,6250) iptbdi,jl,isfc,n,thliq(iptbdi,iptbdj), &
                   thpor(iptbdi,iptbdj),iptbdj
    6250     format('0AT (I,JL)=(',i6,',',i6,'), ISFC=',i2,' STEP =',i8, &
             ' THLIQ = ',e13.5,' THPOR = ',e13.5,' FOR J=',i2)
    call xit('CHKWAT',-4)
  end if
  if (jptbdi/=0) then
    write(6,6300) jptbdi,jl,isfc,thliq(jptbdi,jptbdj),jptbdj
    6300     format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' THLIQ = ', &
             e13.5,' FOR J=',i2)
    call xit('CHKWAT',-5)
  end if
  if (kptbdi/=0) then
    write(6,6350) kptbdi,jl,isfc,thice(kptbdi,kptbdj), &
                   thpor(kptbdi,kptbdj),kptbdj
    6350     format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' THICE = ', &
             e13.5,' THPOR = ',e13.5,' FOR J=',i2)
    call xit('CHKWAT',-6)
  end if
  if (lptbdi/=0) then
    write(6,6400) lptbdi,jl,isfc,thice(lptbdi,lptbdj),lptbdj
    6400     format('0AT (I,JL)=(',i3,',',i3,'), ISFC=',i2,' THICE = ', &
             e13.5,' FOR J=',i2)
    call xit('CHKWAT',-7)
  end if
  !
  iptbad=0
  if (isfc==1 .or. isfc==3) then
    canfac=1.0
  else
    canfac=0.0
  end if

  do i=il1,il2
    if (fi(i)>0. .and. zsnow(i)>0.) xsnow(i)=1.0
    if (fi(i)>0. .and. isand(i,1)>-4) then
      if (isfc==1 .or. isfc==2) then
        snofac=1.0/(fcs(i)+fgs(i))
      else
        snofac=0.0
      end if
      bal(i)=pcpr(i)*delt- &
                  evap(i)*rhow*delt-runoff(i)*rhow+wlost(i)- &
                  canfac*(raican(i)-raicni(i)+snocan(i)- &
                  snocni(i))-(zpond(i)-zpondi(i))*rhow- &
                  zsnow(i)*rhosno(i)+snofac*snowi(i)- &
                  wsnow(i)+wsnowi(i)
      do j=1,ig
        bal(i)=bal(i)- &
                  (thliq(i,j)-thliqi(i,j))*rhow*delzw(i,j)- &
                  (thice(i,j)-thicei(i,j))*rhoice*delzw(i,j)
      end do ! loop 275
      if (abs(bal(i))>ballmt) then
        iptbad=i
      end if
    end if
  end do ! loop 300

  if (iptbad/=0) then
    write(6,6450) iptbad,jl,n,isfc,bal(iptbad)
    write(6,6460) pcpr(iptbad)*delt,evap(iptbad)*rhow*delt, &
         runoff(iptbad)*rhow,wlost(iptbad), &
         raicni(iptbad)-raican(iptbad),snocni(iptbad)- &
         snocan(iptbad),(zpond(iptbad)-zpondi(iptbad))*rhow
    write(6,6460) raican(iptbad),raicni(iptbad), &
          snocan(iptbad),snocni(iptbad),zpond(iptbad), &
          zpondi(iptbad)
    write(6,6460) zsnow(iptbad)*rhosno(iptbad), &
         snofac*snowi(iptbad),wsnow(iptbad),wsnowi(iptbad), &
         snofac*snowi(iptbad)-zsnow(iptbad)*rhosno(iptbad), &
         wsnowi(iptbad)-wsnow(iptbad)
    write(6,6460) zsnow(iptbad),rhosno(iptbad),snofac, &
         snowi(iptbad)
    do j=1,ig
      write(6,6460) &
         thliq(iptbad,j),thliqi(iptbad,j), &
         thice(iptbad,j),thicei(iptbad,j), &
         delzw(iptbad,j),thpor(iptbad,j), &
         (thliq(iptbad,j)-thliqi(iptbad,j))*rhow*delzw(iptbad,j), &
         (thice(iptbad,j)-thicei(iptbad,j))*rhoice*delzw(iptbad,j)
    end do ! loop 350
    write(6,6470) fcs(iptbad),fgs(iptbad)
6450 format('0AT (I,JL)=(',i8,',',i8,'),  TIME=',i8,' ISFC=',i2, &
         ' BAL = ',e13.5)
6460 format(2x,8f15.8)
6470 format(2x,4e20.6)
    call xit('CHKWAT',-8)
  end if

  return
end
