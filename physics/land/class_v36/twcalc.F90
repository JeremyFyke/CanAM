subroutine twcalc(tbar,thliq,thice,hcp,tbarw,hmfg,htc, &
                        fi,evap,thpor,thlmin,hcps,delzw, &
                        delzz,isand,ig,ilg,il1,il2,jl)
  !
  !     * sep 23/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * may 16/03 - y.delage/d.verseghy. bugfix in freezing/
  !     *                                  thawing calculations
  !     *                                  (present since v.2.7)
  !     * jul 26/02 - d.verseghy. shortened class4 common block.
  !     * jun 20/97 - d.verseghy. cosmetic rearrangement of
  !     *                         subroutine call.
  !     * jun 20/97 - d.verseghy. class - version 2.7.
  !     *                         modifications to allow for variable
  !     *                         soil permeable depth.
  !     * jan 02/96 - d.verseghy. class - version 2.5.
  !     *                         completion of energy balance
  !     *                         diagnostics.
  !     * aug 18/95 - d.verseghy. class - version 2.4.
  !     *                         revisions to allow for inhomogeneity
  !     *                         between soil layers and fractional
  !     *                         organic matter content.
  !     * dec 22/94 - d.verseghy. class - version 2.3.
  !     *                         revise calculation of htc.
  !     * jul 30/93 - d.verseghy/m.lazare. class - version 2.2.
  !     *                                  new diagnostic fields.
  !     * apr 24/92 - d.verseghy/m.lazare. revised and vectorized code
  !     *                                  for model version gcm7.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. adjust soil layer temperatures
  !     *                         and liquid/frozen moisture contents
  !     *                         for freezing/thawing.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: ig !<
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer :: i !<
  integer :: j !<
  !
  !     * input/output arrays.
  !
  real, intent(inout) :: tbar  (ilg,ig) !<
  real, intent(inout) :: thliq (ilg,ig) !<
  real, intent(inout) :: thice (ilg,ig) !<
  real, intent(inout) :: hcp   (ilg,ig) !<
  real, intent(inout) :: tbarw (ilg,ig) !<
  real, intent(inout) :: hmfg  (ilg,ig) !<
  real, intent(inout) :: htc   (ilg,ig) !<
  !
  !     * input arrays.
  !
  real, intent(in) :: fi    (ilg) !<
  real, intent(in) :: evap  (ilg) !<
  !
  real, intent(in) :: thpor (ilg,ig) !<
  real, intent(in) :: thlmin(ilg,ig) !<
  real, intent(inout) :: hcps  (ilg,ig) !<
  real, intent(in) :: delzw (ilg,ig) !<
  real, intent(in) :: delzz (ilg,ig) !<
  !
  integer, intent(in), dimension(ilg,ig) :: isand !<
  !
  !     * temporary variables.
  !
  real :: thfrez !<
  real :: thevap !<
  real :: hadd !<
  real :: thmelt !<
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
  do j=1,ig
    do i=il1,il2
      if (fi(i)>0. .and. delzw(i,j)>0. .and. isand(i,1)>-4) &
          then
        hcp  (i,j)=hcpw*thliq(i,j)+hcpice*thice(i,j)+ &
                    hcps(i,j)*(1.-thpor(i,j))
        htc  (i,j)=htc(i,j)-fi(i)*(hcp(i,j)*delzw(i,j)+ &
                    hcpsnd*(delzz(i,j)-delzw(i,j)))* &
                    (tbar(i,j)+tfrez)/delt
        if (tbar(i,j)<0. .and. thliq(i,j)>thlmin(i,j)) then
          thfrez=-(hcp(i,j)*delzw(i,j)+hcpsnd*(delzz(i,j)- &
                     delzw(i,j)))*tbar(i,j)/(clhmlt*rhow* &
                     delzw(i,j))
          if (j==1) then
            thevap=evap(i)*delt/delzw(i,j)
          else
            thevap=0.0
          end if
          if ((thliq(i,j)-thlmin(i,j)-thevap)>0.0) then
            if (thfrez<=(thliq(i,j)-thlmin(i,j)-thevap)) then
              hmfg(i,j)=hmfg(i,j)-fi(i)*thfrez*clhmlt* &
                           rhow*delzw(i,j)/delt
              htc(i,j)=htc(i,j)-fi(i)*thfrez*clhmlt* &
                           rhow*delzw(i,j)/delt
              thliq(i,j)=thliq(i,j)-thfrez
              thice(i,j)=thice(i,j)+thfrez*rhow/rhoice
              hcp  (i,j)=hcpw*thliq(i,j)+hcpice*thice(i,j)+ &
                            hcps(i,j)*(1.-thpor(i,j))
              tbar (i,j)=0.0
            else
              hmfg(i,j)=hmfg(i,j)-fi(i)*(thliq(i,j)- &
                     thlmin(i,j)-thevap)*clhmlt*rhow*delzw(i,j)/ &
                     delt
              htc(i,j)=htc(i,j)-fi(i)*(thliq(i,j)-thlmin(i,j)- &
                           thevap)*clhmlt*rhow*delzw(i,j)/delt
              hadd=(thfrez-(thliq(i,j)-thlmin(i,j)-thevap))* &
                      clhmlt*rhow*delzw(i,j)
              thice(i,j)=thice(i,j)+(thliq(i,j)-thlmin(i,j)- &
                            thevap)*rhow/rhoice
              thliq(i,j)=thlmin(i,j)+thevap
              hcp  (i,j)=hcpw*thliq(i,j)+hcpice*thice(i,j)+ &
                            hcps(i,j)*(1.-thpor(i,j))
              tbar (i,j)=-hadd/(hcp(i,j)*delzw(i,j)+hcpsnd* &
                            (delzz(i,j)-delzw(i,j)))
            end if
          end if
        end if
        !
        if (tbar(i,j)>0. .and. thice(i,j)>0.) then
          thmelt=(hcp(i,j)*delzw(i,j)+hcpsnd*(delzz(i,j)- &
                    delzw(i,j)))*tbar(i,j)/(clhmlt*rhoice* &
                    delzw(i,j))
          if (thmelt<=thice(i,j)) then
            hmfg(i,j)=hmfg(i,j)+fi(i)*thmelt*clhmlt* &
                           rhoice*delzw(i,j)/delt
            htc(i,j)=htc(i,j)+fi(i)*thmelt*clhmlt* &
                           rhoice*delzw(i,j)/delt
            thice(i,j)=thice(i,j)-thmelt
            thliq(i,j)=thliq(i,j)+thmelt*rhoice/rhow
            hcp  (i,j)=hcpw*thliq(i,j)+hcpice*thice(i,j)+ &
                            hcps(i,j)*(1.-thpor(i,j))
            tbar (i,j)=0.0
          else
            hmfg(i,j)=hmfg(i,j)+fi(i)*thice(i,j)*clhmlt* &
                           rhoice*delzw(i,j)/delt
            htc(i,j)=htc(i,j)+fi(i)*thice(i,j)*clhmlt* &
                           rhoice*delzw(i,j)/delt
            hadd=(thmelt-thice(i,j))*clhmlt*rhoice* &
                      delzw(i,j)
            thliq(i,j)=thliq(i,j)+thice(i,j)*rhoice/rhow
            thice(i,j)=0.0
            hcp  (i,j)=hcpw*thliq(i,j)+hcpice*thice(i,j)+ &
                            hcps(i,j)*(1.-thpor(i,j))
            tbar (i,j)=hadd/(hcp(i,j)*delzw(i,j)+hcpsnd* &
                            (delzz(i,j)-delzw(i,j)))
          end if
        end if
        htc  (i,j)=htc(i,j)+fi(i)*(hcp(i,j)*delzw(i,j)+ &
                    hcpsnd*(delzz(i,j)-delzw(i,j)))* &
                    (tbar(i,j)+tfrez)/delt
        htc(i,j)=htc(i,j)-fi(i)*(tbar(i,j)+tfrez)* &
                  (hcpw*thliq(i,j)+hcpice*thice(i,j))* &
                  delzw(i,j)/delt
      end if
      tbarw(i,j)=tbar(i,j)
    end do
  end do ! loop 100
  !
  return
end
