!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine oifpst10(zsnow,albs,snom,tisl,snofac,fflxt, &
                    gt,sno,sic,dens,gc, &
                    delt,ilg,iis,iif)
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
  !  coni  - thermal conductivity of ice (w m k-1)
  !  cons  - thermal conductivity of snow (w m k-1)
  !  delt  - model time step (s)
  !  dens  - snow density (kg m-3)
  !  fflxt - fresh water flux into ocean due to surface melt (kg m-2)
  !  gc    - ground cover type (1.=pack ice, 0.=open water, -1.=land)
  !  gt    - ground temperature (k)
  !  gtfsw - freezing point of sea water (k)
  !  sic   - sea ice amount (kg m-2)
  !  sno   - snow amount (kg m-2)
  !  snofac- fraction of snow on seaice
  !  snom  - snow melting rate (water equivilent) (kg m-2 s-1)
  !  tfrez - freezing temperature of fresh water or melting point of snow (k)
  !
  use phys_consts, only : tfrez, gtfsw, snomax, deni, dfsic
  use phys_parm_defs, only: ap_seaice_cons, ap_seaice_coni
  implicit none
  !
  !     * output fields:
  !
  real, intent(out) , dimension(ilg)  :: zsnow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: albs !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: snom !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: tisl !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: snofac !< Variable description\f$[units]\f$
  real, intent(out) , dimension(ilg)  :: fflxt !< Variable description\f$[units]\f$
  !
  !     * input fields:
  !
  real, intent(in), dimension(ilg) :: gt  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sno !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sic !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dens !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gc  !< Variable description\f$[units]\f$

  real,    intent(in) :: delt !<
  integer, intent(in) :: ilg !<
  integer, intent(in) :: iis !<
  integer, intent(in) :: iif !<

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
  real  , dimension(ilg)  :: cons !<
  real  , dimension(ilg)  :: zice !<

  real :: snolim, coni, rcon, dsno, dsic, fact, hf
  real :: gtmsi, hfodt, timfac

  integer :: i

  !-------------------------------------------------------------------
  ! * calculate fraction of snow cover in grid square over sea-ice.
  ! * set to zero variables which reflect ice melt which is now done outside of AGCM.
  !
  snolim=160.
  !cons = 2.805e-6 * 330.0**2 ! (where 330.0 is snow density)
  ! Initialize snow and sea-ice conductivity
  cons = ap_seaice_cons
  coni = ap_seaice_coni
      !
  do i=iis,iif
    if (gc(i)>0.5) then
      snofac(i)=min(1.,sqrt(sno(i)/snomax))
      snom(i)=0.
      fflxt(i)=snom(i)
    end if
  end do
  !
  ! * update snow albedo.
  !
  do i=iis,iif
    if (gc(i)>0.5 .and. sno(i)>0.) then
      if (gt(i)>=tfrez .and. albs(i)>0.50) then
        timfac=exp(log((albs(i)-0.50)/0.34) - 2.778e-6*delt)
        albs(i)=0.34*timfac+0.50
      else if (gt(i)<tfrez .and. albs(i)>0.70) then
        timfac=exp(log((albs(i)-0.70)/0.14) - 2.778e-6*delt)
        albs(i)=0.14*timfac+0.70
      end if
    end if
  end do
  !
  ! * calculate temperature at snow/ice interface.
  !
  do i=iis,iif
    if (gc(i)>0.5 .and. sno(i)>0.) then
      zsnow(i)=sno(i)/dens(i)
      cons(i)=2.805e-6 * dens(i)**2 
      dsic=sic(i)/deni
      dsic=max(dsic,dfsic)
      zice(i)=dsic
      tisl(i)=(-coni*zsnow(i)*gtfsw-cons(i)*zice(i) * &
              gt(i))/(-coni*zsnow(i)-cons(i)*zice(i))
    else
      zsnow(i)=0.
      cons(i)=0. 
      tisl (i)=0. 
    end if
  end do
  !-----------------------------------------------------------------------
  return
end subroutine oifpst10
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
