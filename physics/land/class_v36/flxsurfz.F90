subroutine flxsurfz(cdm, cdh, ctu, rib, ftemp, fvap, ilmo, &
                          ue, fcor, ta , qa , zu, zt, va, &
                          tg , qg , h , z0 , z0t, &
                          lzz0, lzz0t, fm, fh,n,il1,il2,fi,iter,jl)
  implicit none
  integer, intent(in) :: n !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: iter(n) !<
  integer, intent(in) :: jl !<
  real, intent(inout) :: cdm(n) !<
  real, intent(inout) :: cdh(n) !<
  real, intent(inout) :: ctu(n) !<
  real, intent(inout) :: rib(n) !<
  real, intent(in) :: fcor(n) !<
  real, intent(inout) :: ilmo(n) !<
  real, intent(inout) :: ftemp(n) !<
  real, intent(inout) :: fvap(n) !<
  real, intent(in) :: ta(n) !<
  real, intent(in) :: qa(n) !<
  real, intent(in) :: zu(n) !<
  real, intent(in) :: va(n) !<
  real, intent(in) :: tg(n) !<
  real, intent(in) :: qg(n) !<
  real, intent(inout) :: h(n) !<
  real, intent(in) :: z0(n) !<
  real, intent(inout) :: ue(n) !<
  real, intent(in) :: zt(n) !<
  real, intent(in) :: z0t(n) !<
  real, intent(inout) :: lzz0(n) !<
  real, intent(inout) :: lzz0t(n) !<
  real, intent(inout) :: fm(n) !<
  real, intent(inout) :: fh(n) !<
  real, intent(in), dimension(n) :: fi !<
  !
  ! author
  !          y.delage (jul 1990)
  ! revision
  ! 001      g. pellerin (jun 94) new function for unstable case
  ! 002      g. pellerin (jui 94) new formulation for stable case
  ! 003      b. bilodeau (nov 95) replace vk by karman
  ! 004      m. desgagne (dec 95) add safety code in function ff
  !                               and ensures that rib is non zero
  ! 005      r. sarrazin (jan 96) correction for h
  ! 006      c. girard (nov 95) - diffuse t instead of tv
  ! 007      g. pellerin (feb 96) revised calculation for h (stable)
  ! 008      g. pellerin (feb 96) remove corrective terms to ctu
  ! 009      y. delage and b. bilodeau (jul 97) - cleanup
  ! 010      y. delage (feb 98) - addition of hmin
  ! 011      y. delage (sept 00) - set top of surface layer at zu +z0
  !                              - output ue instead of ue**2
  !                              - initialise ilmo and h
  !                              - change iteration scheme for stable case
  !                              - introduce log-linear profile for near-
  !                                 neutral stable cases
  !                              - set vamin inside flxsurf
  ! 012      y. delage (oct 00) - input of wind and temperatur/humidity
  !                                at different levels
  ! 013      d. verseghy (nov 02) - add calculation of cdh
  ! 014      d. verseghy (nov 04) - pass in jl for troubleshooting
  ! 015      v. fortin (jun 06) - modify calculations of lzz0 and lzz0t
  !                               to avoid numerical problems with log
  ! 016      d. verseghy (jun 06) - loop over il1-il2 instead of 1-n
  ! 017      j.p. paquin (aug 08) - "Synchronization" with flxsurf3
  !                               - insert code from stabfunc2.cdk (v4.5)
  !                               - vamin=2.5 m/s to be coherent with isba
  !                                 (temporary measure vamin should be added
  !                                  to physics constants)
  !                                 (changes implemented by l.duarte on oct 08)
  ! 018      r. harvey   (oct 08) - add fractional subregion cover fi
  !                                 (in addition to iter) to control
  !                                 calculations over relevant points.
  ! 019      b. dugas (after l. spacek for flxsurf3 v_5.0.2) (jan 09)
  !                               - correction of the log-linear profile
  !                               - double precision for rib calculations
  !                               - vamin is now retreived from classd3
  !
  ! object
  !          to calculate surface layer transfer coefficients and fluxes
  !          flxsurfz is a variant of flxsurf3 that permits to input
  !          wind and temperature (humidity) at different levels
  !
  ! arguments
  !
  !          - output -
  ! cdm      transfer coefficient of momentum squared
  ! ctu      transfer coefficient of temperature times ue
  ! rib      bulk richardson number
  ! ftemp    temperature flux
  ! fvap     vapor flux
  ! ilmo     (1/length of monin-obukov)
  ! ue       friction velocity
  ! h        height of the boundary layer
  ! fm       momentum stability function
  ! fh       heat stability function
  ! lzz0     log ((zu+z0)/z0)
  ! lzz0t    log ((zt+z0)/z0t)
  !          - input -
  ! fcor     coriolis factor
  ! zu       height of wind input
  ! zt       height of temperature and humidity input
  ! ta       potential temperature at first predictive level above surface
  ! qa       specific humidity     "    "      "        "      "     "
  ! va       wind speed            "    "      "        "      "     "
  ! tg       surface temperature
  ! qg       specific humidity at the surface
  ! z0       roughness length for momentum      flux calculations
  ! z0t      roughness length for heat/moisture flux calculations
  ! n        horizontal dimension
  !
  ! notes
  !          see delage and girard blm 58 (19-31)
  !                "       BLM 82 (23-48)
  !
  !     diverses constantes physiques
  !
  real :: as !<
  real :: asx !<
  real :: ci !<
  real :: bs !<
  real :: beta !<
  real :: factn !<
  real :: hmin !<
  real :: angmax !<
  real :: clm !<
  real :: delta !<
  real :: grav !<
  real :: karman !<
  real :: cpd !<
  common / phycon / delta,grav,karman,cpd
  common / classd2 / as,asx,ci,bs,beta,factn,hmin,angmax
  integer :: j !<
  integer :: it !<
  integer :: itmax !<
  real :: hmax !<
  real :: cormin !<
  real :: epsln !<
  real :: rac3 !<
  real :: cm !<
  real :: ct !<
  real :: zp !<
  real :: f !<
  real :: g !<
  real :: dg !<
  real :: hi !<
  real :: he !<
  real :: hs !<
  real :: unsl !<
  real*8 :: dthv !<
  real*8 :: tva !<
  real*8 :: tvs !<
  real :: hl !<
  real :: u !<
  real :: cs !<
  real :: xx !<
  real :: xx0 !<
  real :: yy !<
  real :: yy0 !<
  real :: zb !<
  real :: dd !<
  real :: ilmox !<
  real :: df !<
  real :: zz !<
  real :: betsasx !<
  real :: aa !<
  real :: bb !<
  real :: cc !<
  save hmax,cormin,epsln
  save itmax
  real,save :: vmodmin=-1.0 !<
  !
  real            :: vamin !<
  !     common /classd3/vamin
  data vamin / 1.0 /
  !
  data cormin, hmax /0.7e-4 ,  1500.0/
  data itmax / 3 /
  data epsln / 1.0e-05 /
  !
  df(zz)=(1-zz*hi)*sqrt(1+(4*as*beta*ilmo(j))*zz/(1-zz*hi))
  !
  rac3=sqrt(3.0)
  cs=as*2.5
  if (vmodmin<0.0) vmodmin=sqrt(vamin)
  betsasx=1./asx
  !
  do j=il1,il2
    if (fi(j)>0. .and. iter(j)==1) then
      !
      !  calculate the richardson number
      zp=zu(j)**2/(zt(j)+z0(j)-z0t(j))
      u=max(vmodmin,va(j))
      tva=(1.d0+delta*qa(j))*ta(j)
      tvs=(1.d0+delta*qg(j))*tg(j)
      dthv=tva-tvs
      rib(j)=grav/(tvs+0.5*dthv)*zp*dthv/(u*u)
      if (rib(j)>=0.0) rib(j) = max(rib(j), epsln)
      if (rib(j)<0.0) rib(j) = min(rib(j),-epsln)
      !
      !  first approximation to ilmo
      lzz0(j)=log(z0(j)+zu(j))-log(z0(j))
      lzz0t(j)=log(zt(j)+z0(j))-log(z0t(j))
      if (rib(j)>0.) then
        fm(j)=lzz0(j)+cs*rib(j)/max(2*z0(j),1.0)
        fh(j)=beta*(lzz0t(j)+cs*rib(j))/ &
            max(sqrt(z0(j)*z0t(j)),1.0)
        ilmo(j)=rib(j)*fm(j)*fm(j)/(zp*fh(j))
        f=max(abs(fcor(j)),cormin)
        h(j)=bs*sqrt(karman*u/(ilmo(j)*f*fm(j)))
      else
        fm(j)=lzz0(j)-min(0.7+log(1-rib(j)),lzz0(j)-1)
        fh(j)=beta*(lzz0t(j)-min(0.7+log(1-rib(j)),lzz0t(j)-1))
      end if
      ilmo(j)=rib(j)*fm(j)*fm(j)/(zp*fh(j))
    end if
  end do
  ! - - - - - - - - -  beginning of iteration loop - - - - - - - - - - -
  do it=1,itmax
    do j=il1,il2
      if (fi(j)>0. .and. iter(j)==1) then
        u=max(vmodmin,va(j))
        zp=zu(j)**2/(zt(j)+z0(j)-z0t(j))
        if (rib(j)>0.) then
          !----------------------------------------------------------------------
          !  stable case
          ilmo(j)=max(epsln,ilmo(j))
          hl=(zu(j)+10*z0(j))*factn
          f=max(abs(fcor(j)),cormin)
          hs=bs*sqrt(karman*u/(ilmo(j)*f*fm(j)))
          h(j)=max(hmin,hs,hl,factn/(4*as*beta*ilmo(j)))
          hi=1/h(j)
          unsl=ilmo(j)
          ! cdir iexpand
          fm(j)=lzz0(j)+psi(zu(j)+z0(j),hi,unsl)-psi(z0(j),hi,unsl)
          ! cdir iexpand
          fh(j)=beta*(lzz0t(j)+psi(zt(j)+z0(j),hi,unsl) &
                       -psi(z0t(j)     ,hi,unsl))
          dg=-zp*fh(j)/(fm(j)*fm(j))*(1+beta*(df(zt(j)+z0(j))-df(z0t(j)))/ &
           (2*fh(j))-(df(zu(j)+z0(j))-df(z0(j)))/fm(j))
          !----------------------------------------------------------------------
          !  unstable case
        else
          ilmo(j)=min(0.,ilmo(j))
          ! cdir iexpand
          fm(j)=fmi(zu(j)+z0(j),z0 (j),lzz0 (j),ilmo(j),xx,xx0)
          ! cdir iexpand
          fh(j)=fhi(zt(j)+z0(j),z0t(j),lzz0t(j),ilmo(j),yy,yy0)
          dg=-zp*fh(j)/(fm(j)*fm(j))*(1+beta/fh(j)*(1/yy-1/yy0)-2/fm(j)* &
                 (1/xx-1/xx0))
        end if
        !----------------------------------------------------------------------
        if (it<itmax) then
          g=rib(j)-fh(j)/(fm(j)*fm(j))*zp*ilmo(j)
          ilmo(j)=ilmo(j)-g/dg
        end if
      end if
    end do
  end do ! loop 35
  ! - - - - - -  - - - end of iteration loop - - - - - - - - - - - - - -
  do j=il1,il2
    if (fi(j)>0. .and. iter(j)==1) then
      u=max(vmodmin,va(j))
      if (asx<as) then
        !----------------------------------------------------------------------
        !  calculate ilmo and stability functions from log-linear profile
        !     (solution of a quadratic eqation)
        !
        zb=zu(j)/(zt(j)+z0(j)-z0t(j))
        !  discriminant
        dd=(beta*lzz0t(j)*zb)**2-4*rib(j)*asx*lzz0(j)* &
         (beta*lzz0t(j)*zb-lzz0(j))
        if (rib(j)>0..and.rib(j)<betsasx.and.dd>=0.) then
          !  coefficients
          aa=asx*asx*rib(j)-asx
          bb=-beta*lzz0t(j)*zb+2*rib(j)*asx*lzz0(j)
          cc=rib(j)*lzz0(j)**2
          !  solution
          if (bb>=0) then
            ilmox=(-bb-sqrt(dd)) &
                  /(2*zu(j)*aa)
          else
            ilmox=2*cc/(zu(j)*(-bb+sqrt(dd)))
          end if
          if (ilmox<ilmo(j)) then
            ilmo(j)=ilmox
            fm(j)=lzz0(j)+asx*zu(j)*ilmox
            fh(j)=beta*lzz0t(j)+asx*(zt(j)+z0(j)-z0t(j))*ilmox
          end if
        end if
      end if
      !----------------------------------------------------------------------
      cm=karman/fm(j)
      ct=karman/fh(j)
      ue(j)=u*cm
      cdm(j)=cm**2
      ctu(j)=ct*ue(j)
      cdh(j)=cm*ct
      if (rib(j)>0.0) then
        !             cas stable
        h(j)=min(h(j),hmax)
      else
        !             cas instable
        f=max(abs(fcor(j)),cormin)
        he=max(hmin,0.3*ue(j)/f)
        h(j)=min(he,hmax)
      end if
      ftemp(j)=-ctu(j)*(ta(j)-tg(j))
      fvap(j)=-ctu(j)*(qa(j)-qg(j))
    end if
  end do ! loop 80
  return
contains

  !   the following code is taken from the rpn/cmc physics library file
  !   /usr/local/env/armnlib/modeles/phy_shared/ops/v_4.5/rcs/stabfunc2.cdk,v

  !   internal function fmi
  !   stability function for momentum in the unstable regime (ilmo<0)
  !   reference: delage y. and girard c. blm 58 (19-31) eq. 19
  !
  real function fmi(z2,z02,lzz02,ilmo2,x,x0)
    implicit none
    !
    real, intent(in) :: z2 !<
    real, intent(in) :: z02 !<
    real, intent(inout) :: lzz02 !<
    real, intent(inout) :: ilmo2 !<
    real, intent(out) :: x !<
    real, intent(out) :: x0 !<
    !
    x =(1-ci*z2 *beta*ilmo2)**(0.16666666)
    x0=(1-ci*z02*beta*ilmo2)**(0.16666666)
    fmi=lzz02+log((x0+1)**2*sqrt(x0**2-x0+1)*(x0**2+x0+1)**1.5 &
                /((x+1)**2*sqrt(x**2-x+1)*(x**2+x+1)**1.5)) &
               +rac3*atan(rac3*((x**2-1)*x0-(x0**2-1)*x)/ &
               ((x0**2-1)*(x**2-1)+3*x*x0))
    !
    return
  end function fmi
  !
  !   internal function fhi
  !   stability function for heat and moisture in the unstable regime (ilmo<0)
  !   reference: delage y. and girard c. blm 58 (19-31) eq. 17
  !
  real function fhi(z2,z0t2,lzz0t2,ilmo2,y,y0)
    implicit none
    !
    real, intent(in) :: z2 !<
    real, intent(in) :: z0t2 !<
    real, intent(inout) :: lzz0t2 !<
    real, intent(inout) :: ilmo2 !<
    real, intent(out) :: y !<
    real, intent(out) :: y0 !<
    !
    y =(1-ci*z2  *beta*ilmo2)**(0.33333333)
    y0=(1-ci*z0t2*beta*ilmo2)**(0.33333333)
    fhi=beta*(lzz0t2+1.5*log((y0**2+y0+1)/(y**2+y+1))+rac3* &
         atan(rac3*2*(y-y0)/((2*y0+1)*(2*y+1)+3)))
    !
    return
  end function fhi
  !
  !   internal function psi
  !   stability function for momentum in the stable regime (unsl>0)
  !   reference :  y. delage, blm, 82 (p23-48) (eqs.33-37)
  !
  real function psi(z2,hi2,ilmo2)
    implicit none
    !
    real :: a !<
    real :: b !<
    real :: c !<
    real :: d !<
    real, intent(inout) :: ilmo2 !<
    real, intent(in) :: z2 !<
    real, intent(inout) :: hi2 !<
    !
    d = 4*as*beta*ilmo2
    c = d*hi2 - hi2**2
    b = d - 2*hi2
    a = sqrt(1 + b*z2 - c*z2**2)
    psi = 0.5 * (a-z2*hi2-log(1+b*z2*0.5+a)- &
            b/(2*sqrt(c))*asin((b-2*c*z2)/d))
    !
    return
  end function psi
end
