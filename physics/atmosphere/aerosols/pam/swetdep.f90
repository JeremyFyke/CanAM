subroutine swetdep(dpxdt,pdclr,pdcld,dwr1,dwr2,dwr3, &
                   dws1,dws2,dws3,pxclr,pxcld,phenry, &
                   pcef,rhoa,dpa,pmrep,zmlwc,pfsnow,pfrain, &
                   zclf,clrfr,clrfs,pfevap,pfsubl,zcthr,dt, &
                   ilga,leva,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     wet deposition of trace gases or aerosols
  !
  !     history:
  !     --------
  !     * feb 10/2010 - k.vonsalzen  newly installed.
  !
  !-----------------------------------------------------------------------
  !
  use sdphys
  !
  implicit none
  integer :: il
  integer :: is
  integer, intent(in) :: isec
  integer :: l
  real :: zbcscav
  real, intent(in) :: zcthr
  real :: zeps
  real :: zftom
  real :: zicscav
  real :: zmtof
  !
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  real, intent(in) :: dt !<
  real, intent(in), dimension (ilga,leva,isec) :: pxclr !<
  real, intent(in), dimension (ilga,leva,isec) :: pxcld !<
  real, intent(in), dimension (ilga,leva,isec) :: phenry !<
  real, intent(in), dimension (ilga,leva,isec) :: pcef !<
  real, intent(in), dimension (ilga,leva) :: zmlwc !<
  real, intent(in), dimension (ilga,leva) :: rhoa !<
  real, intent(in), dimension (ilga,leva) :: dpa !<
  real, intent(in), dimension (ilga,leva) :: pmrep !<
  real, intent(in), dimension (ilga,leva) :: pfsnow !<
  real, intent(in), dimension (ilga,leva) :: pfevap !<
  real, intent(in), dimension (ilga,leva) :: zclf !<
  real, intent(in), dimension (ilga,leva) :: clrfr !<
  real, intent(in), dimension (ilga,leva) :: pfrain !<
  real, intent(in), dimension (ilga,leva) :: clrfs !<
  real, intent(in), dimension (ilga,leva) :: pfsubl !<
  real, intent(out), dimension (ilga,leva,isec) :: dpxdt !<
  real, intent(out), dimension (ilga,leva,isec) :: pdclr !<
  real, intent(out), dimension (ilga,leva,isec) :: pdcld !<
  real, intent(out), dimension (ilga,leva,isec) :: dwr1 !<
  real, intent(out), dimension (ilga,leva,isec) :: dwr2 !<
  real, intent(out), dimension (ilga,leva,isec) :: dwr3 !<
  real, intent(out), dimension (ilga,leva,isec) :: dws1 !<
  real, intent(out), dimension (ilga,leva,isec) :: dws2 !<
  real, intent(out), dimension (ilga,leva,isec) :: dws3 !<
  real, dimension(ilga,isec) :: zdepr !<
  real, dimension(ilga,isec) :: zdeps !<
  real, dimension(ilga,leva,isec) :: pdepr !<
  real, dimension(ilga,leva,isec) :: pdeps !<
  !
  real, parameter :: zero = 0. !<
  real, parameter :: one = 1. !<
  real, parameter :: zmin = 1.e-20 !<
  real, parameter :: zclrfm = 0.05 !<
  real, parameter :: zep = 1. !<
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  pdeps = 0.
  pdepr = 0.
  zdepr = 0.
  zdeps = 0.
  dpxdt = 0.
  pdcld = 0.
  pdclr = 0.
  dwr1 = 0.
  dwr2 = 0.
  dwr3 = 0.
  dws1 = 0.
  dws2 = 0.
  dws3 = 0.
  !
  !-----------------------------------------------------------------------
  !
  do is = 1,isec
    do l = 1,leva
      !
      !     * in-cloud scavenging for liquid water clouds.
      !
      do il = 1,ilga
        if (pmrep(il,l) > zmin) then
          if (zmlwc(il,l) > zmin) then
            zicscav = pmrep(il,l)/zmlwc(il,l)
          else
            zicscav = zero
          end if
          zicscav = max(zero,min(one,zicscav))
          zeps = zep * phenry(il,l,is)
          zicscav = zeps * zicscav
          dwr1(il,l,is) = pxcld(il,l,is) * zicscav * zclf(il,l)
          pdepr(il,l,is) = pdepr(il,l,is) + dwr1(il,l,is)
          pdcld(il,l,is) = pdcld(il,l,is) + pxcld(il,l,is) * zicscav
        end if
      end do
      !
      !       * below cloud scavenging for ice and water clouds (scott, 1978).
      !
      do il = 1,ilga
        if (pfsnow(il,l) > zmin .and. clrfs(il,l) >= zclrfm) then
          zftom = dt * grav/dpa(il,l)
          zbcscav = 3.7 * pcef(il,l,is) * (pfsnow(il,l)/clrfs(il,l)) * zftom &
                    * rhoa(il,l)
          zbcscav = max(zero,min(one,zbcscav))
          dws2(il,l,is) = zbcscav * pxclr(il,l,is) * clrfs(il,l)
          pdeps(il,l,is) = pdeps(il,l,is) + dws2(il,l,is)
          if (zclf(il,l) < zcthr) then
            pdclr(il,l,is) = pdclr(il,l,is) + zbcscav * pxclr(il,l,is) &
                             * clrfs(il,l)/(1. - zclf(il,l))
          end if
        end if
      end do
      do il = 1,ilga
        if (pfrain(il,l) > zmin .and. clrfr(il,l) >= zclrfm) then
          zftom = dt * grav/dpa(il,l)
          zbcscav = 5.2 * pcef(il,l,is) * (pfrain(il,l)/clrfr(il,l)) * zftom &
                    * rhoa(il,l)
          zbcscav = max(zero,min(one,zbcscav))
          dwr2(il,l,is) = zbcscav * pxclr(il,l,is) * clrfr(il,l)
          pdepr(il,l,is) = pdepr(il,l,is) + dwr2(il,l,is)
          if (zclf(il,l) < zcthr) then
            pdclr(il,l,is) = pdclr(il,l,is) + zbcscav * pxclr(il,l,is) &
                             * clrfr(il,l)/(1. - zclf(il,l))
          end if
        end if
      end do
      do il = 1,ilga
        zmtof = dpa(il,l)/(dt * grav)
        zdepr(il,is) = zdepr(il,is) + pdepr(il,l,is) * zmtof
        zdeps(il,is) = zdeps(il,is) + pdeps(il,l,is) * zmtof
      end do
      !
      !       * reevaporation. only complete evaporation of rrecip in the
      !       * clear-sky portion of the grid cell that is affected by rain)
      !       * will cause tracers to be released into the environment.
      !
      do il = 1,ilga
        zftom = dt * grav/dpa(il,l)
        dws3(il,l,is) = - zdeps(il,is) * zftom * pfsubl(il,l)
        pdeps(il,l,is) = pdeps(il,l,is) + dws3(il,l,is)
        zdeps(il,is) = zdeps(il,is) * (1. - pfsubl(il,l))
        if (zclf(il,l) < zcthr) then
          pdclr(il,l,is) = pdclr(il,l,is) &
                           - zdeps(il,is) * zftom * pfsubl(il,l)/(1. - zclf(il,l))
        end if
      end do
      do il = 1,ilga
        zftom = dt * grav/dpa(il,l)
        dwr3(il,l,is) = - zdepr(il,is) * zftom * pfevap(il,l)
        pdepr(il,l,is) = pdepr(il,l,is) + dwr3(il,l,is)
        zdepr(il,is) = zdepr(il,is) * (1. - pfevap(il,l))
        if (zclf(il,l) < zcthr) then
          pdclr(il,l,is) = pdclr(il,l,is) &
                           - zdepr(il,is) * zftom * pfevap(il,l)/(1. - zclf(il,l))
        end if
      end do
      !
      !       * diagnose tendencies and concentrations.
      !
      do il = 1,ilga
        dpxdt(il,l,is) = - (pdepr(il,l,is) + pdeps(il,l,is))/dt
        dwr1(il,l,is) = - dwr1(il,l,is)/dt
        dwr2(il,l,is) = - dwr2(il,l,is)/dt
        dwr3(il,l,is) = - dwr3(il,l,is)/dt
        dws1(il,l,is) = - dws1(il,l,is)/dt
        dws2(il,l,is) = - dws2(il,l,is)/dt
        dws3(il,l,is) = - dws3(il,l,is)/dt
        !
        pdclr(il,l,is) = min(pdclr(il,l,is),pxclr(il,l,is))
        pdcld(il,l,is) = min(pdcld(il,l,is),pxcld(il,l,is))
      end do
    end do
  end do
  !
end subroutine swetdep
