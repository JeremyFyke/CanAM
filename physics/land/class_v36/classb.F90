subroutine classb(thpor,thlret,thlmin,bi,psisat,grksat, &
                        thlrat,hcps,tcs,thfc,thlw,psiwlt, &
                        delzw,zbotw,algwv,algwn,algdv,algdn, &
                        sand,clay,orgm,soci,delz,zbot,sdepth, &
                        isand,igdr,nl,nm,il1,il2,im,ig)
  !
  !     * feb 09/15 - d.verseghy. new version for gcm18 and class 3.6:
  !     *                         - psiwlt is now a constant value
  !     *                           of 150, the same as used with ctem.
  !     *                         - a new field thlw (wilting point)
  !     *                           is defined here, the same as used
  !     *                           with ctem. it is passed out and
  !     *                           used in classt.
  !     *                         - wet and dry albedoes for each of
  !     *                           visible and near-ir are defined
  !     *                           using a lookup-table based on the
  !     *                           new soil colour index field soci
  !     *                           which is now passed in. these
  !     *                           are known as {algwv,algwn,algdv,algdn}
  !     *                           and replace {algwet,algdry}.
  !     * nov 16/13 - m.lazare.   final version for gcm17:
  !     *                         - revert back to class2.7
  !     *                           specification for "ALGWET".
  !     * nov 11/11 - m.lazare.   - implement ctem choice of
  !     *                           algdry determined by added
  !     *                           passed switch "ICTEMMOD".
  !     * oct 18/11 - m.lazare.   - remove unused "IORG".
  !     *                         - change "THSAND", "THORG"
  !     *                           and "THFINE" from arrays
  !     *                           (internal only) to scalar.
  !     *                         - igdr now passed out to be
  !     *                           used in grinfl/grdran/wend.
  !     *                         - pass in il1 and il2 to
  !     *                           define loops.
  !     * oct 08/11 - m.lazare.   algdry changed back to formula
  !     *                         used in gcm15i (.0056->.0046).
  !     * sep 27/11 - d.verseghy. constrain delzw to be >= 5 cms
  !     *                         to avoid problematic undershoots.
  !     * aug 25/11 - d.verseghy. use thfc formulation for bottom
  !     *                         layer at bottom of soil permeable
  !     *                         depth.
  !     * dec 23/09 - v.fortin.   revise calculation of thfc for
  !     *                         bottom layer in mineral soils
  !     *                         according to soulis et al. (2009).
  !     * jan 06/09 - d.verseghy. reverse order of 200 and 300 loops.
  !     * dec 11/07 - d.verseghy. change calculation of tcs from
  !     *                         geometric mean to linear mean.
  !     * feb 07/07 - d.verseghy. set thfc to thlret for organic soils
  !     *                         streamline some calculations.
  !     * sep 15/05 - d.verseghy. remove hard coding of ig=3 in 300 loop.
  !     * apr 06/05 - d.verseghy. move calculation of grktld
  !     *                         into grinfl; revised calculation
  !     *                         of algdry (with m.lazare).
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * sep 04/03 - d.verseghy. permeable thickness of soil
  !     *                         layers constrained to >= 1 mm
  !     *                         protect sensitive calculations
  !     *                         against roundoff error.
  !     * jun 28/02 - d.verseghy. assign soil hydrological :: and
  !     *                         thermal properties based on
  !     *                         sand, clay and organic matter
  !     *                         content.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: nl !<
  integer, intent(in) :: nm !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: im !<
  integer, intent(in) :: ig !<
  integer :: i !<
  integer :: j !<
  integer :: m !<
  !
  !     * output arrays.
  !
  real, intent(inout) :: thpor (nl,nm,ig) !<
  real, intent(inout) :: thlret(nl,nm,ig) !<
  real, intent(inout) :: thlmin(nl,nm,ig) !<
  real, intent(inout) :: bi    (nl,nm,ig) !<
  real, intent(inout) :: psisat(nl,nm,ig) !<
  real, intent(inout) :: grksat(nl,nm,ig) !<
  real, intent(inout) :: thlrat(nl,nm,ig) !<
  real, intent(inout) :: hcps  (nl,nm,ig) !<
  real, intent(inout) :: tcs   (nl,nm,ig) !<
  real, intent(inout) :: thfc  (nl,nm,ig) !<
  real, intent(inout) :: thlw  (nl,nm,ig) !<
  real, intent(inout) :: psiwlt(nl,nm,ig) !<
  real, intent(inout) :: delzw (nl,nm,ig) !<
  real, intent(inout) :: zbotw (nl,nm,ig) !<
  real, intent(inout) :: algwv (nl,nm) !<
  real, intent(inout) :: algwn (nl,nm) !<
  real, intent(inout) :: algdv (nl,nm) !<
  real, intent(inout) :: algdn (nl,nm) !<
  !
  integer, intent(inout)                 :: isand (nl,nm,ig) !<
  integer, intent(inout)                 :: igdr  (nl,nm) !<
  !
  !     * input arrays.
  !
  real, intent(in) :: sand  (nl,nm,ig) !<
  real, intent(in) :: clay  (nl,nm,ig) !<
  real, intent(in) :: orgm  (nl,nm,ig) !<
  real, intent(in) :: delz  (ig) !<
  real, intent(in) :: zbot  (ig) !<
  real, intent(in) :: sdepth(nl,nm) !<
  !
  real, intent(in), dimension(nl,nm) :: soci !<
  !
  real :: thporg (3) !<
  real :: throrg (3) !<
  real :: thmorg (3) !<
  real :: borg   (3) !<
  real :: psisorg(3) !<
  real :: grksorg(3) !<
  !
  !     * temporary variables.
  !
  real :: alwv(20) !<
  real :: alwn(20) !<
  real :: aldv(20) !<
  real :: aldn(20) !<
  !
  real :: vsand !<
  real :: vorg !<
  real :: vfine !<
  real :: vtot !<
  real :: aexp !<
  real :: abc !<
  real :: thsand !<
  real :: thfine !<
  real :: thorg !<
  !
  !     * common block parameters.
  !
  real :: tcw !<
  real :: tcice !<
  real :: tcsand !<
  real :: tcfine !<
  real :: tcom !<
  real :: tcdrys !<
  real :: rhosol !<
  real :: rhoom !<
  real :: hcpw !<
  real :: hcpice !<
  real :: hcpsol !<
  real :: hcpom !<
  real :: hcpsnd !<
  real :: hcpfin !<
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
  common /class3/ tcw,tcice,tcsand,tcfine,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpfin, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /class5/ thporg,throrg,thmorg,borg,psisorg,grksorg
  !
  data alwv /0.25,0.23,0.21,0.20,0.19,0.18,0.17,0.16,0.15,0.14,0.13, &
            0.12,0.11,0.10,0.09,0.08,0.07,0.06,0.05,0.04/
  data alwn /0.50,0.46,0.42,0.40,0.38,0.36,0.34,0.32,0.30,0.28,0.26, &
            0.24,0.22,0.20,0.18,0.16,0.14,0.12,0.10,0.08/
  data aldv /0.36,0.34,0.32,0.31,0.30,0.29,0.28,0.27,0.26,0.25,0.24, &
            0.23,0.22,0.20,0.18,0.16,0.14,0.12,0.10,0.08/
  data aldn /0.61,0.57,0.53,0.51,0.49,0.48,0.45,0.43,0.41,0.39,0.37, &
            0.35,0.33,0.31,0.29,0.27,0.25,0.23,0.21,0.16/
  !---------------------------------------------------------------------
  !
  do m=1,im
    do i=il1,il2
      igdr(i,m)=1
    end do
  end do ! loop 50
  !
  do j=1,ig
    do m=1,im
      do i=il1,il2
        isand (i,m,j)=nint(sand(i,m,j))
        if (isand(i,m,j)>-3) igdr(i,m)=j
      end do
    end do
  end do ! loop 100
  !
  do m=1,im
    do i=il1,il2
      do j=1,ig
        if (isand(i,m,1)==-4) then
          delzw(i,m,j)=delz(j)
          isand(i,m,j)=-4
        else if (isand(i,m,j)==-3) then
          delzw(i,m,j)=0.0
        else if (sdepth(i,m)>=zbot(j)) then
          delzw(i,m,j)=delz(j)
        else if (sdepth(i,m)<(zbot(j)-delz(j)+0.025)) then
          delzw(i,m,j)=0.0
          isand(i,m,j)=-3
        else
          delzw(i,m,j)=max(0.05,(sdepth(i,m)-(zbot(j)-delz(j))))
        end if
        zbotw(i,m,j)=max(0.0,zbot(j)-delz(j))+delzw(i,m,j)
      end do ! loop 150
      if (sand(i,m,1)>=-3.5) then
        algwv(i,m)=alwv(nint(soci(i,m)))
        algwn(i,m)=alwn(nint(soci(i,m)))
        algdv(i,m)=aldv(nint(soci(i,m)))
        algdn(i,m)=aldn(nint(soci(i,m)))
      else
        algwv(i,m)=0.0
        algwn(i,m)=0.0
        algdv(i,m)=0.0
        algdn(i,m)=0.0
      end if
    end do
  end do ! loop 200
  !
  do j=1,ig
    do m=1,im
      do i=il1,il2
        if (isand(i,m,j)==-4) then
          thpor (i,m,j)=0.0
          thlret(i,m,j)=0.0
          thlmin(i,m,j)=0.0
          bi    (i,m,j)=0.0
          psisat(i,m,j)=0.0
          grksat(i,m,j)=0.0
          thlrat(i,m,j)=0.0
          hcps(i,m,j)=hcpice
          tcs(i,m,j)=tcice
          thfc(i,m,j)=0.0
          psiwlt(i,m,j)=0.0
          thlw(i,m,j)=0.0
        else if (isand(i,m,j)==-3) then
          thpor (i,m,j)=0.0
          thlret(i,m,j)=0.0
          thlmin(i,m,j)=0.0
          bi    (i,m,j)=0.0
          psisat(i,m,j)=0.0
          grksat(i,m,j)=0.0
          thlrat(i,m,j)=0.0
          hcps(i,m,j)=hcpsnd
          tcs(i,m,j)=tcsand
          thfc(i,m,j)=0.0
          psiwlt(i,m,j)=0.0
          thlw(i,m,j)=0.0
        else if (isand(i,m,j)==-2) then
          thpor (i,m,j)=thporg(min(j,3))
          thlret(i,m,j)=throrg(min(j,3))
          thlmin(i,m,j)=thmorg(min(j,3))
          bi    (i,m,j)=borg(min(j,3))
          psisat(i,m,j)=psisorg(min(j,3))
          grksat(i,m,j)=grksorg(min(j,3))
          thlrat(i,m,j)=0.5**(1.0/(2.0*bi(i,m,j)+3.0))
          hcps(i,m,j)=hcpom
          tcs(i,m,j)=tcom
          thfc(i,m,j)=thlret(i,m,j)
          psiwlt(i,m,j)=psisat(i,m,j)*(thlmin(i,m,j)/ &
             thpor(i,m,j))**(-bi(i,m,j))
          thlw(i,m,j)=thlmin(i,m,j)
        else if (sand(i,m,j)>0.) then
          thpor (i,m,j)=(-0.126*sand(i,m,j)+48.9)/100.0
          thlret(i,m,j)=0.04
          thlmin(i,m,j)=0.04
          bi    (i,m,j)=0.159*clay(i,m,j)+2.91
          psisat(i,m,j)=0.01*exp(-0.0302*sand(i,m,j)+4.33)
          grksat(i,m,j)=7.0556e-6*(exp(0.0352*sand(i,m,j)-2.035))
          thlrat(i,m,j)=0.5**(1.0/(2.0*bi(i,m,j)+3.0))
          vsand=sand(i,m,j)/(rhosol*100.0)
          vorg=orgm(i,m,j)/(rhoom*100.0)
          vfine=(100.0-sand(i,m,j)-orgm(i,m,j))/(rhosol*100.0)
          vtot=vsand+vfine+vorg
          thsand=(1.0-thpor(i,m,j))*vsand/vtot
          thorg=(1.0-thpor(i,m,j))*vorg/vtot
          thfine=1.0-thpor(i,m,j)-thsand-thorg
          hcps(i,m,j)=(hcpsnd*thsand+hcpfin*thfine+ &
             hcpom*thorg)/(1.0-thpor(i,m,j))
          tcs(i,m,j)=(tcsand*thsand+tcom*thorg+ &
             tcfine*thfine)/(1.0-thpor(i,m,j))
          if (j/=igdr(i,m)) then
            thfc(i,m,j)=thpor(i,m,j)*(1.157e-9/grksat(i,m,j))** &
                 (1.0/(2.0*bi(i,m,j)+3.0))
          else
            aexp=(bi(i,m,j)-1.0)/bi(i,m,j)
            abc=(3.0*bi(i,m,j)+2.0)**aexp- &
                 (2.0*bi(i,m,j)+2.0)**aexp
            thfc(i,m,j)=(abc*thpor(i,m,j)/(bi(i,m,j)-1.0))* &
                 (psisat(i,m,j)*bi(i,m,j)/sdepth(i,m))** &
                 (1.0/bi(i,m,j))
          end if
          psiwlt(i,m,j)=150.
          thlw  (i,m,j)=thpor(i,m,j)*(psiwlt(i,m,j)/psisat(i,m,j))** &
                       (-1.0/bi(i,m,j))
        end if
      end do
    end do
  end do ! loop 300
  !
  return
end
