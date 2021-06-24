!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine oifpst10(gt,sno,sic,zsnow,albs, &
                          gc,gta,hsea,hsens,hlat, &
                          fsg,flg,snom,wtrg,wtrs, &
                          tisl,dens,fflxt,snofac, &
                          delt,ilg,is,if)
  !.......................................................................
  !     * aug 17/18 - m.lazare.    snolim lowered from effective 1200.
  !     *                          down to 160.
  !     * aug 12/18 - m.lazare.    cleanup: remove unused delice (passed in)
  !     *                          and unused scalars delsic and dmelt.
  !     * apr 12/16 - m.lazare.    new version for gcm19+:
  !     *                          - eliminate "SICMIN" use (bug, lower
  !     *                            bound should be zero !).
  !     *                          - runoff removed.
  !     *                          - {bego,bwgo,fflxb,cbgo} calculations
  !     *                            removed and also in call (old ocean).
  !     *                          - unused {press,ts,qs} removed.
  !     *                          - called for amip and nemo/cice/lim2,
  !     *                            on gathered grid, while old oifpst9
  !     *                            still called (for now) as before.
  !     *                          - sections with icemod
  !     *                            removed, since only called for
  !     *                            "ICEFAC"=0. "IADJ" also thus removed.
  !     *                          - calculations done over ice time, so
  !     *                            "HSEA" calculation simplified to
  !     *                            pack ice only.
  !     *                          - "ZERO" and "ONE" replaced by 0 and 1,
  !     *                            respectively.
  !     *                          - "RES" removed since was in icemod>0
  !     *                            section in previous versions.
  !     *                          - also "SICN","JL","ILSL" removed since
  !     *                            no longer relevant.
  !     * mar 12/15 - g.flato.     previous version oifpst9 for gcm18.
  !     *                          - "HOPEN" modified to properly include
  !     *                            residual.
  !     * nov 15/13 - m.lazare/    previous version oifpst8 for gcm17:
  !     *             m.namazi.    - add calculation of "TISL".
  !     *                          - snofac promoted to array and passed out.
  !     *                          - correct snom calculation.
  !     * apr 30/12 - m.lazare.    previous version oifpst7 for gcm16:
  !     *                          - pass in and use flgrol, rather than
  !     *                            fdlrol and using sigma*t**4 (more
  !     *                            accurate).
  !     *                          - hsea passed out and used in physics,
  !     *                            rather than left as internal, in
  !     *                            case it is needed later.
  !     * jun 15/06 - m.lazare.    previous version oifpst6 for gcm15f/g/h/i:
  !     *                          - "ZERO","ONE" data constants added and
  !     *                            used in calls to intrinsics.
  !     *                          - uses internal work arrays instead
  !     *                            of passing in "WRK" workspace from
  !     *                            physics.
  !     * jan 22/05 - d.robitaille.previous version oifpst5 for gcm15c/d/e:
  !     *                          - default isicn=1 now and consistency
  !     *                            check added at end of loop 500
  !     *                            between sic and sicn.
  !     * nov 01/04 - g.flato      - previous version oifpst4 for gcm15b.
  !
  !     * purpose:
  !     * over sea-ice, evaluate the ground energy balance, taking into
  !     * account solar flux, atm. and terrestrial fluxes, sensible and
  !     * evaporation heat loss, heat lost to underlying sea water.
  !     * method: thermal-inertia.
  !     * scheme: forward 1-delt step.
  !
  !     * this is followed by a thermodynamic sea-ice model (after
  !     * semtner, jpo may, 1976), which determines changes to ice and
  !     * snow amounts over pack ice.
  !
  !     * finally, change in ice concentration is computed (after hibler,
  !     * jpo, july, 1979) based on growth or melt.
  !
  !----------------------------------------------------------------------
  !     * dictionary of variables
  !
  !  asic  - initial sea ice amount in (kg m-2)
  !  asno  - initial snow amount (water equivalent) in (kg m-2)
  !  agt   - initial ground temperature in (k)
  !  bgt   - snow (ground) temperature (k) after surface melt.
  !  bsic  - sea ice amount (kg m-2) after sublimation/deposition but
  !          before surface melt
  !  bsno  - snow amount (kg m-2) after sublimation/deposition but
  !          before surface melt
  !  C     - SQRT(2) times the 'average' heat capacity of the upper snow/ice
  !          surface layer (j m-2 k-1).
  !  cice  - sqrt(2) times cpack (j m-2 k-1)
  !  coni  - thermal conductivity of ice (w m k-1)
  !  cons  - thermal conductivity of snow (w m k-1)
  !  CPACK - heat capacity of 10cm 'upper layer' of pack ice (J m-2 K-1)
  !  flg   - net l/w flux at surface (w m-2)
  !  fsg   - net solar flux absorbed at surface (w m-2)
  !  dele  - evapr * delt - total evaporation over time step (kg m-2)
  !  delm  - equivalent heat available for surface melt (kg m-2)
  !  delt  - model time step (s)
  !  deni  - sea ice density (kg m-3)
  !  dens  - snow density (kg m-3)
  !  DFSIC - thickness of 'thin' ice, specified in SPWCON8 (m)
  !  evapr - ground evaporation rate (kg m-2 s-1)
  !  fflxt - fresh water flux into ocean due to surface melt (kg m-2)
  !  fsg   - net absorbed solar flux at sfc (w m-2)
  !  gc    - ground cover type (1.=pack ice, 0.=open water, -1.=land)
  !  gt    - ground temperature (k)
  !  gta   - diurnal average ground temperature (k)
  !  gtfsw - freezing point of sea water (k)
  !  gtmsi - melting point of sea ice = tfrez - 0.1 (k)
  !  hf    - latent heat of fusion (j kg-1) of snow or sea ice = hs-hv
  !  hlat  - latent heat flux (w m-2)
  !  hs    - latent heat of sublimation (j kg-1)
  !  hv    - latent heat of vaporization (j kg-1)
  !  hsea  - conductive heat flux up through sea ice (w m-2)
  !  hsens - sensible heat flux (w m-2)
  !  sic   - sea ice amount (kg m-2)
  !  sno   - snow amount (kg m-2)
  !  snofac- fraction of snow on seaice
  !  snom  - snow melting rate (water equivilent) (kg m-2 s-1)
  !  tfrez - freezing temperature of fresh water or melting point of snow (k)
  !  wtrg  - rate of increase of mass of sea-ice due to compacting of snow
  !          (kg m-2 s-1)
  !  wtrs  - rate of decrease of mass of snow due to compacting into sea-ice
  !          (kg m-2 s-1)
  !
  implicit none
  !
  !     * output fields:
  !
  real, intent(inout), dimension(ilg) :: gt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sno !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sic !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: zsnow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: albs !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: snom !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: wtrs !< Variable description\f$[units]\f$
  real, intent(out)  , dimension(ilg) :: hsea !< Variable description\f$[units]\f$
  real, intent(out)  , dimension(ilg) :: tisl !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: snofac !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: dens !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: fflxt !< Variable description\f$[units]\f$
  !
  !     * input fields:
  !
  real, intent(in)  , dimension(ilg)  :: gc !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)  :: gta !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)  :: hsens !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)  :: hlat !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)  :: fsg !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)  :: flg !< Variable description\f$[units]\f$

  real, intent(in) :: delt !<
  integer, intent(in) :: ilg !<
  integer, intent(in) :: is !<
  integer, intent(in) :: if !<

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
  !     * internal work fields.
  !
  real  , dimension(ilg)  :: c !<
  real  , dimension(ilg)  :: evapr !<
  real  , dimension(ilg)  :: dele !<
  real  , dimension(ilg)  :: delm !<
  real  , dimension(ilg)  :: asic !<
  real  , dimension(ilg)  :: asno !<
  real  , dimension(ilg)  :: agt !<
  real  , dimension(ilg)  :: bsic !<
  real  , dimension(ilg)  :: bsno !<
  real  , dimension(ilg)  :: bgt !<
  real  , dimension(ilg)  :: csnow !<
  real  , dimension(ilg)  :: zice !<

  real :: snolim, cons, rcon, dsno, dsic, fact, hf, cice
  real :: gtmsi, hfodt, timfac

  integer :: i
  integer :: nadj

  ! Declarations for common blocks
  real :: ww,tw,a,asq,grav,rgas,rgocp,rgoasq,cpres,rgasv
  real :: pi,rvord,tfrez,hs,hv,daylnt
  real :: csno,cpack,gtfsw,rkhi,sbc,snomax
  real :: coni,deni,xxx,dfsic,conf

  common /params/ww,tw,a,asq,grav,rgas,rgocp,rgoasq,cpres, &
                rgasv
  common /param1/pi,rvord,tfrez,hs,hv,daylnt
  common /param3/csno,cpack,gtfsw,rkhi,sbc,snomax
  common /param5/coni,deni,xxx,dfsic,conf
  !-------------------------------------------------------------------
  !
  snolim=160.
  do i=is,if
    if (gc(i)>0.5) then
      !
      !         * initialize variables.
      !
      asic(i)=sic(i)
      asno(i)=sno(i)
      agt (i)=gt (i)
      !
      !         * fraction of snow cover in grid square over sea-ice.
      !
      snofac(i)=min(1.,sqrt(sno(i)/snomax))
      !
      !         * heat capacity of pack ice (normalized by sqrt(2)).
      !
      c(i)=cpack*sqrt(2.)
      !
      !         * heat flux through pack ice from underlying sea water (hsea).
      !         * see subroutine oifprp5 for snow density justification comments.
      !         * convert any snow mass having density greater than deni to
      !         * sea-ice (based on usual exponential formula with a=0.54 and
      !         * surface density of 275 kg/m3).
      !
      if (sno(i)>snolim) then
        sic(i)=sic(i)+(sno(i)-snolim)
        sno(i)=snolim
        wtrg(i)=wtrg(i)+(sno(i)-snolim)/delt
        wtrs(i)=wtrs(i)-(sno(i)-snolim)/delt
      end if
      !          if (sno(i)>snomax) then
      !            dens(i)=0.54*sno(i)/log(1.+0.54*sno(i)/275.)
      !          else
      !            dens(i)=275.
      !          end if
      ! set density of snow to 330 kg/m^3 to match that in lim2...
      dens(i) = 330.0
      cons=2.805e-6*dens(i)**2
      csnow(i)=cons
      rcon=coni/cons
      dsno=sno(i)/dens(i)
      zsnow(i)=dsno
      dsic=sic(i)/deni
      dsic=max(dsic,dfsic)
      zice(i)=dsic
      fact=dsic+rcon*dsno
      hsea(i)=coni*(gtfsw-gta(i))/fact
      evapr(i)=hlat(i)/hs
      !
      !         * time step the ground temperature.
      !
      gt(i)=gt(i)+(fsg(i)+flg(i)-hsens(i)-hlat(i)+hsea(i)) * &
                 delt/c(i)
    end if
  end do ! loop 100
  !==================================================================
  !     * thermodynamic ice model (after semtner).
  !
  nadj=0
  hf=hs-hv
  cice=cpack*sqrt(2.)
  gtmsi=tfrez-0.1

  do i=is,if
    if (gc(i)>0.5) then
      !
      !         * initialize variables.
      !
      fflxt(i)=0.
      dele(i)=0.
      delm(i)=0.
      !
      !         * sublimation/deposition.
      !
      dele(i)=evapr(i)*delt
      if (sno(i)>dele(i)) then
        sno(i)=sno(i)-dele(i)
      else
        sic(i)=sic(i)-(dele(i)-sno(i))
        sno(i)=0.
      end if
      sic(i)=max(sic(i),0.)
      bsic(i)=sic(i)
      bsno(i)=sno(i)
    end if
  end do ! loop 200
  !
  !     * calculate melting if gt is greater than freezing
  !     * and adjust gt for latent heat loss.
  !
  do i=is,if
    if (gc(i)>0.5) then
      if (gt(i)>tfrez .and. sno(i)>0.0) then
        !
        !           * when there is snow the surface temperature must be above
        !           * the melting point of snow (tfrez) for melting to occur.
        !           * if all snow is melted, the resulting gt is calculated.
        !
        delm(i)=(gt(i)-tfrez)*c(i)/hf
        if (sno(i)>=delm(i)) then
          sno(i)=sno(i)-delm(i)
          gt(i)=tfrez
        else
          gt(i)=gt(i)-hf*sno(i)/c(i)
          sno(i)=0.0
        end if
      end if
      snom(i)=(bsno(i)-sno(i))/delt
      bgt(i)=gt(i)
      !
      if (gt(i)>gtmsi .and. sno(i)==0.0) then
        !
        !           * WHEN THERE ISN'T ANY SNOW THE SURFACE TEMPERATURE NEEDS ONLY
        !           * be above the melting point of ice (gtmsi) for melting
        !           * to occur.
        !
        delm(i)=(gt(i)-gtmsi)*cice/hf
        if (delm(i)<sic(i)) then
          sic(i)=sic(i)-delm(i)
          gt(i)=gtmsi
        else
          gt(i)=gt(i)-hf*sic(i)/cice
          sic(i)=0.
        end if
      end if
    end if
  end do ! loop 300
  !
  !     * calculate fresh water flux due to surface melt.
  !
  do i=is,if
    if (gc(i)>0.5) then
      fflxt(i)=((bsic(i)-sic(i))+(bsno(i)-sno(i)))/delt
    end if
  end do ! loop 350
  !
  hfodt=hf/delt
  do i=is,if
    if (gc(i)>0.5) then
      !
      !         * reset sea-ice mass to interpolated value coming into
      !         * this routine.
      !         * reset fflxt to include only snowmelt for correct diagnosis
      !         * of obwg   --g.flato - 15/feb/01
      !
      fflxt(i)=(bsno(i)-sno(i))/delt
      sic(i)=asic(i)
    end if
  end do ! loop 400
  !
  !     * update snow albedo.
  !
  do i=is,if
    if (gc(i)>0.5 .and. sno(i)>0.) then
      if (gt(i)>=tfrez .and. albs(i)>0.50) then
        timfac=exp(log((albs(i)-0.50)/0.34)- &
                  2.778e-6*delt)
        albs(i)=0.34*timfac+0.50
      else if (gt(i)<tfrez .and. albs(i)>0.70) then
        timfac=exp(log((albs(i)-0.70)/0.14)- &
                  2.778e-6*delt)
        albs(i)=0.14*timfac+0.70
      end if
    end if
  end do ! loop 600
  !
  do i=is,if
    if (gc(i)>0.5 .and. sno(i)>0.) then
      tisl(i)=(-coni*zsnow(i)*gtfsw-csnow(i)*zice(i) &
          *gt(i))/(-coni*zsnow(i)-csnow(i)*zice(i))
    end if
  end do ! loop 800
  !-----------------------------------------------------------------------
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
