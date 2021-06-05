subroutine subcan(iwater,r,tr,s,ts,rhosni,evapg,qfn,qfg, &
                        pcpn,pcpg,fi,ilg,il1,il2,jl)
  !
  !     * sep 23/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * jul 21/04 - d.verseghy. new lower limits on radd and sadd,
  !     *                         consistent with wprep.
  !     * sep 26/02 - d.verseghy. bugfix in calculations of qfn/qfg.
  !     * jul 24/02 - d.verseghy. modificaitons to allow for
  !     *                         simultaneous rainfall and snowfall
  !     *                         change rhosni from constant to
  !     *                         variable.
  !     * jun 20/02 - d.verseghy. update subroutine call.
  !     * nov 09/00 - d.verseghy. move diagnostic calculations into
  !     *                         wprep.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         pass in new "CLASS4" common block.
  !     * aug 24/95 - d.verseghy. class - version 2.4.
  !     *                         incorporate diagnostics.
  !     * apr 21/92 - d.verseghy/m.lazare. class - version 2.1.
  !     *                                  revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. perform "WPREP" calculations under
  !     *                         canopy: lump downward water vapour
  !     *                         fluxes together with precipitation
  !     *                         reaching ground.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: iwater !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer :: i !<
  !
  !     * input/output arrays.
  !
  real, intent(inout) :: r     (ilg) !<
  real, intent(inout) :: tr    (ilg) !<
  real, intent(inout) :: s     (ilg) !<
  real, intent(inout) :: ts    (ilg) !<
  real, intent(inout) :: rhosni(ilg) !<
  real, intent(inout) :: evapg (ilg) !<
  real, intent(inout) :: qfn   (ilg) !<
  real, intent(inout) :: qfg   (ilg) !<
  real, intent(inout) :: pcpn  (ilg) !<
  real, intent(inout) :: pcpg  (ilg) !<
  !
  !     * input arrays.
  !
  real, intent(in), dimension(ilg) :: fi !<
  !
  !     * temporary variables.
  !
  real :: sadd !<
  real :: radd !<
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
  do i=il1,il2
    if (fi(i)>0. .and. iwater==2) then
      if (s(i)>0. .or. evapg(i)<0.) then
        sadd=s(i)-evapg(i)*rhow/rhosni(i)
        if (abs(sadd)<1.0e-12) sadd=0.0
        if (sadd>0.) then
          s(i)=sadd
          evapg(i)=0.0
        else
          evapg(i)=-sadd*rhosni(i)/rhow
          s(i)=0.0
          ts(i)=0.0
        end if
      else
        s(i)=0.0
        ts(i)=0.0
      end if
      !
      if (r(i)>0. .or. evapg(i)<0.) then
        radd=r(i)-evapg(i)
        if (abs(radd)<1.0e-12) radd=0.0
        if (radd>0.) then
          r(i)=radd
          evapg(i)=0.0
        else
          evapg(i)=-radd
          r(i)=0.0
          tr(i)=0.0
        end if
      else
        r(i)=0.0
        tr(i)=0.0
      end if
    end if
  end do ! loop 100
  !
  do i=il1,il2
    if (fi(i)>0. .and. iwater==1) then
      if (r(i)>0. .or. evapg(i)<0.) then
        radd=r(i)-evapg(i)
        if (abs(radd)<1.0e-12) radd=0.0
        if (radd>0.) then
          r(i)=radd
          evapg(i)=0.0
        else
          evapg(i)=-radd
          r(i)=0.0
          tr(i)=0.0
        end if
      else
        r(i)=0.0
        tr(i)=0.0
      end if
      !
      if (s(i)>0. .or. evapg(i)<0.) then
        sadd=s(i)-evapg(i)*rhow/rhosni(i)
        if (abs(sadd)<1.0e-12) sadd=0.0
        if (sadd>0.) then
          s(i)=sadd
          qfn(i)=qfn(i)+fi(i)*evapg(i)*rhow
          qfg(i)=qfg(i)-fi(i)*evapg(i)*rhow
          evapg(i)=0.0
        else
          evapg(i)=-sadd*rhosni(i)/rhow
          pcpn(i)=pcpn(i)-fi(i)*s(i)*rhosni(i)
          pcpg(i)=pcpg(i)+fi(i)*s(i)*rhosni(i)
          s(i)=0.0
          ts(i)=0.0
        end if
      else
        s(i)=0.0
        ts(i)=0.0
      end if
    end if
  end do ! loop 200
  !
  return
end
