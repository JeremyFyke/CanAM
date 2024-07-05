!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xtend5( dudt,dvdt,xga,xfa,xua,xda,dxdt,xg,xf,xu,xd, &
            sc,ru,mu,md,dsr,wrkx,wrkxa,sumdx,wrk,dp,pfg,pg, &
            pressg,mb,ambcor,jb,jt,mx,dt,grav,rog, &
            ilg,ilev,il1g,il2g,msg,iu,iv,ntrac,ntraca,    &
            lstag,pstag,pfstag)
  !-----------------------------------------------------------------------
  !     * calculates final tendencies from vertical fluxes and
  !     * cloud properties with an explicit method. updrafts and
  !     * downdrafts are determined for the same environmental profiles.
  !-----------------------------------------------------------------------
  use tracers_info_mod, only: modl_tracers

  implicit none
  real, intent(in) :: dt
  real, intent(in) :: grav  !< Gravity on Earth \f$[m s^{-2}]\f$
  integer, intent(in) :: il1g  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2g  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iu
  integer, intent(in) :: iv
  integer, intent(in) :: msg
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntraca    !< Total number of tracers in convection (sulfur cycle, convective momentum drag plus prognostic tracers) \f$[unitless]\f$
  real, intent(in) :: rog
  !
  !     * multi-level work fields.
  !
  real, intent(inout), dimension(ilg,ilev) :: wrk !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: mu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: md !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dsr !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: dudt !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: dvdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pstag !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfstag !< Variable description\f$[units]\f$
  logical, intent(in) :: lstag   !< Switch to indicate staggered grid in physics (.true. = staggered, .false. = unstaggered) \f$[unitless]\f$

  real, intent(in), dimension(ilg,ilev,ntraca) :: xga !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntraca) :: xua !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntraca) :: xda !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntraca) :: xfa !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntraca) :: wrkxa !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ilev,ntrac) :: wrkx !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: dxdt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: xg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: xu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: xd !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: sc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: ru !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ntrac) :: sumdx !< Variable description\f$[units]\f$
  !
  !     * single-level work fields.
  !
  real, intent(in), dimension(ilg) :: mb !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg) :: ambcor !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: mx !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: jt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: jb !< Variable description\f$[units]\f$
  !
  real :: afrac
  real :: aintp
  real :: aintt
  real :: arg1
  real :: arg2
  real :: arg3
  real :: arg4
  real :: arg5
  real :: atmp
  real :: dpldh
  real :: dpldl
  real :: dpstag
  real :: dsrav
  integer :: il
  integer :: j
  integer :: l
  integer :: n
  real :: zfh
  real :: zfl
  real :: zfm
  !
  !     * internal functions.
  !
  real :: wgt1, wgt2
  real :: zintp
  real :: zmean
  zintp(arg1,arg2,arg3) = arg3 * arg1 + (1. - arg3) * arg2
  zmean(arg1,arg2,arg3,arg4,arg5) = (arg1 + .5 * arg2 * (arg4 - arg3)) &
                                    * (arg4 - arg3)/arg5
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  do l = msg + 1,ilev
    do il = il1g,il2g
      wrk (il,l) = 0.
      dudt(il,l) = 0.
      dvdt(il,l) = 0.
    end do
  end do ! loop 50
  do n = 1,ntrac
    do l = msg + 1,ilev
      do il = il1g,il2g
        wrkx(il,l,n) = 0.
        dxdt(il,l,n) = 0.
      end do
    end do
  end do ! loop 70
  do n = 1,ntrac
    do l = 2,ilev
      do il = il1g,il2g
        atmp = ( pfg(il,l) - pg(il,l - 1) )/( pg(il,l) - pg(il,l - 1) )
        xf(il,l,n) = zintp( xg(il,l,n),xg(il,l - 1,n),atmp)
      end do
    end do
  end do ! loop 90
  l = 1
  do n = 1,ntrac
    do il = il1g,il2g
      xf(il,l,n) = xg(il,l,n)
    end do
  end do ! loop 110
  !
  do n = iu,iv
    do l = msg + 1,ilev
      do il = il1g,il2g
        wrkxa(il,l,n) = 0.
      end do
    end do
  end do ! loop 130
  do n = iu,iv
    do l = 2,ilev
      do il = il1g,il2g
        atmp = ( pfg(il,l) - pg(il,l - 1) )/( pg(il,l) - pg(il,l - 1) )
        xfa(il,l,n) = zintp( xga(il,l,n),xga(il,l - 1,n),atmp)
      end do
    end do
  end do ! loop 140
  l = 1
  do n = iu,iv
    do il = il1g,il2g
      xfa(il,l,n) = xga(il,l,n)
    end do
  end do ! loop 150
  !
  !     * effective fluxes of cloud properties at grid cell
  !     * interfaces below cloud base.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do l = msg + 1,ilev
        do il = il1g,il2g
          if (l > jt(il) .and. l <= jb(il) .and. mb(il) > 0. &
              ) then
            wrkx(il,l,n) = wrkx(il,l,n) + (mu(il,l) * xu(il,l,n) &
                           + md(il,l) * xd(il,l,n)) &
                           * ambcor(il)
          end if
        end do
      end do ! loop 160
    end if
  end do ! loop 165
  !
  !     * same for momentum.
  !
  do n = iu,iv
    do l = msg + 1,ilev
      do il = il1g,il2g
        if (l > jt(il) .and. l <= jb(il) .and. mb(il) > 0. &
            ) then
          wrkxa(il,l,n) = wrkxa(il,l,n) + (mu(il,l) * xua(il,l,n) &
                          + md(il,l) * xda(il,l,n)) &
                          * ambcor(il)
        end if
      end do
    end do
  end do ! loop 170
  !
  !     * intermediate tendencies from effective fluxes.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do il = il1g,il2g
        if (mb(il) > 0. ) then
          l = jb(il)
          dxdt(il,l,n) = dxdt(il,l,n) - wrkx(il,l,n) * dsr(il,l) &
                         /dp(il,l)
        end if
      end do ! loop 340
      do l = msg + 1,ilev - 1
        do il = il1g,il2g
          if (l > jt(il) .and. l < jb(il) .and. mb(il) > 0. &
              ) then
            dxdt(il,l,n) = dxdt(il,l,n) &
                           + (wrkx(il,l + 1,n) - wrkx(il,l,n) ) &
                           * dsr(il,l)/dp(il,l)
          end if
        end do
      end do ! loop 360
      do il = il1g,il2g
        if (mb(il) > 0. ) then
          l = jt(il)
          dxdt(il,l,n) = dxdt(il,l,n) + wrkx(il,l + 1,n) * dsr(il,l) &
                         /dp(il,l)
        end if
      end do ! loop 380
    end if
  end do ! loop 365
  !
  !     * momentum tendencies.
  !
  do il = il1g,il2g
    if (mb(il) > 0. ) then
      l = jb(il)

      if(lstag) then
        if(l == ilev) then
          wgt1=pressg(il)*0.01-pstag(il,l)
        else
          wgt1=pfstag(il,l+1)-pstag(il,l)
        endif
        wgt2=pstag(il,l)-pfstag(il,l)
        dpstag=wgt1+wgt2
        dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
        dudt(il,l)=dudt(il,l)-wrkxa(il,l,iu)*dsrav/dpstag
        dvdt(il,l)=dvdt(il,l)-wrkxa(il,l,iv)*dsrav/dpstag
      else
        dudt(il,l) = dudt(il,l) - wrkxa(il,l,iu) * dsr(il,l)/dp(il,l)
        dvdt(il,l) = dvdt(il,l) - wrkxa(il,l,iv) * dsr(il,l)/dp(il,l)
      endif
    end if
  end do ! loop 395
  do l = msg + 1,ilev - 1
    do il = il1g,il2g
      if (l > jt(il) .and. l < jb(il) .and. mb(il) > 0. ) then
        if (lstag) then
          wgt1=pfstag(il,l+1)-pstag(il,l)
          wgt2=pstag(il,l)-pfstag(il,l)
          dpstag=wgt1+wgt2
          if(l == msg+1) then
            dsrav=(wgt1*dsr(il,l)+wgt2)/dpstag
          else
            dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
          endif
          dudt(il,l)=dudt(il,l) + ( wrkxa(il,l+1,iu)-wrkxa(il,l,iu) )*dsrav/dpstag
          dvdt(il,l)=dvdt(il,l) + ( wrkxa(il,l+1,iv)-wrkxa(il,l,iv) )*dsrav/dpstag
         else
           dudt(il,l) = dudt(il,l) &
                        + (wrkxa(il,l + 1,iu) - wrkxa(il,l,iu) ) * dsr(il,l)/dp(il,l)
           dvdt(il,l) = dvdt(il,l) &
                        + (wrkxa(il,l + 1,iv) - wrkxa(il,l,iv) ) * dsr(il,l)/dp(il,l)
         endif
      end if
    end do
  end do ! loop 400
  do il = il1g,il2g
    if (mb(il) > 0. ) then
      l = jt(il)
      if (lstag) then
        wgt1=pfstag(il,l+1)-pstag(il,l)
        wgt2=pstag(il,l)-pfstag(il,l)
        dpstag=wgt1+wgt2
        if (l == msg+1) then
          dsrav=(wgt1*dsr(il,l)+wgt2)/dpstag
        else
          dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
        endif
        dudt(il,l)=dudt(il,l)+wrkxa(il,l+1,iu)*dsrav/dpstag
        dvdt(il,l)=dvdt(il,l)+wrkxa(il,l+1,iv)*dsrav/dpstag
      else
        dudt(il,l) = dudt(il,l) + wrkxa(il,l + 1,iu) * dsr(il,l)/dp(il,l)
        dvdt(il,l) = dvdt(il,l) + wrkxa(il,l + 1,iv) * dsr(il,l)/dp(il,l)
      endif
    end if
  end do ! loop 405
  !
  !     * lower vertical bounds for the calculation of effective fluxes.
  !
  do l = msg + 1,ilev
    do il = il1g,il2g
      if (l > jt(il) .and. l <= jb(il) .and. mb(il) > 0. ) then
        wrk(il,l) = pfg(il,l) - (mu(il,l) + md(il,l)) * ambcor(il) &
                    * dsr(il,l) * dt
      end if
    end do
  end do ! loop 500
  !
  !     * effective fluxes of large-scale properties at grid cell interfac
  !     * the environmental profiles between the midpoints of the
  !     * grid cells are obtained from linear interpolation as function
  !     * of height. discretization according to bott (mwr, 1989).
  !
  do n = 1,ntrac
    do l = msg + 1,ilev
      do il = il1g,il2g
        wrkx(il,l,n) = 0.
      end do
    end do
  end do ! loop 530
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do l = msg + 1,ilev - 1
        do il = il1g,il2g
          if (l <= jb(il) .and. l > jt(il) .and. mb(il) > 0. &
              ) then
            if (wrk(il,l) < pfg(il,l) ) then
              zfh = pfg(il,l - 1)
              zfm = pg(il,l - 1)
              zfl = pfg(il,l)
              dpldl = (xg(il,l - 1,n) - xf(il,l  ,n))/(zfm - zfl)
              dpldh = (xf(il,l - 1,n) - xg(il,l - 1,n))/(zfh - zfm)
              aintt = zmean(xf(il,l,n),dpldl,zfl,zfm, &
                      dp(il,l - 1))
              if (wrk(il,l) <= zfm) then
                aintp = aintt + zmean(xg(il,l - 1,n),dpldh,zfm, &
                        wrk(il,l),dp(il,l - 1))
              else
                aintp = zmean(xf(il,l,n),dpldl,zfl,wrk(il,l), &
                        dp(il,l - 1))
              end if
              aintt = aintt + zmean(xg(il,l - 1,n),dpldh,zfm,zfh, &
                      dp(il,l - 1))
              if (abs(aintt) > 1.e-20) then
                afrac = xg(il,l - 1,n)/aintt
              else
                afrac = 1.
              end if
              wrkx(il,l,n) = aintp * afrac * dp(il,l - 1) &
                             /(dt * grav * dsr(il,l))
            else if (wrk(il,l) > pfg(il,l) ) then
              zfh = pfg(il,l)
              zfm = pg(il,l)
              zfl = pfg(il,l + 1)
              dpldl = (xg(il,l,n) - xf(il,l + 1,n))/(zfm - zfl)
              dpldh = (xf(il,l,n) - xg(il,l  ,n))/(zfh - zfm)
              aintt = zmean(xg(il,l,n),dpldh,zfm,zfh, &
                      dp(il,l))
              if (wrk(il,l) >= zfm) then
                aintp = aintt + zmean(xg(il,l,n), - dpldl,wrk(il,l), &
                        zfm,dp(il,l))
              else
                aintp = zmean(xf(il,l,n), - dpldh,wrk(il,l),zfl, &
                        dp(il,l))
              end if
              aintt = aintt + zmean(xf(il,l + 1,n),dpldl,zfl,zfm, &
                      dp(il,l))
              if (abs(aintt) > 1.e-20) then
                afrac = xg(il,l,n)/aintt
              else
                afrac = 1.
              end if
              wrkx(il,l,n) = aintp * afrac * dp(il,l) &
                             /(dt * grav * dsr(il,l))
            end if
          end if
        end do
      end do ! loop 570
      l = ilev
      do il = il1g,il2g
        if (l <= jb(il) .and. l > jt(il) .and. mb(il) > 0. &
            ) then
          if (wrk(il,l) < pfg(il,l) ) then
            zfh = pfg(il,l - 1)
            zfm = pg(il,l - 1)
            zfl = pfg(il,l)
            dpldl = (xg(il,l - 1,n) - xf(il,l  ,n))/(zfm - zfl)
            dpldh = (xf(il,l - 1,n) - xg(il,l - 1,n))/(zfh - zfm)
            aintt = zmean(xf(il,l,n),dpldl,zfl,zfm, &
                    dp(il,l - 1))
            if (wrk(il,l) <= zfm) then
              aintp = aintt + zmean(xg(il,l - 1,n),dpldh,zfm, &
                      wrk(il,l),dp(il,l - 1))
            else
              aintp = zmean(xf(il,l,n),dpldl,zfl,wrk(il,l), &
                      dp(il,l - 1))
            end if
            aintt = aintt + zmean(xg(il,l - 1,n),dpldh,zfm,zfh, &
                    dp(il,l - 1))
            if (abs(aintt) > 1.e-20) then
              afrac = xg(il,l - 1,n)/aintt
            else
              afrac = 1.
            end if
            wrkx(il,l,n) = aintp * afrac * dp(il,l - 1) &
                           /(dt * grav * dsr(il,l))
          else if (wrk(il,l) > pfg(il,l) ) then
            zfh = pfg(il,l)
            zfm = pg(il,l)
            zfl = pressg(il) * 0.01
            dpldl = 0.
            dpldh = (xf(il,l,n) - xg(il,l  ,n))/(zfh - zfm)
            aintt = zmean(xg(il,l,n),dpldh,zfm,zfh, &
                    dp(il,l))
            if (wrk(il,l) >= zfm) then
              aintp = aintt + zmean(xg(il,l,n), - dpldl,wrk(il,l), &
                      zfm,dp(il,l))
            else
              aintp = zmean(xf(il,l,n), - dpldh,wrk(il,l),zfl, &
                      dp(il,l))
            end if
            aintt = aintt + zmean(xg(il,l,n),dpldl,zfl,zfm, &
                    dp(il,l))
            if (abs(aintt) > 1.e-20) then
              afrac = xg(il,l,n)/aintt
            else
              afrac = 1.
            end if
            wrkx(il,l,n) = aintp * afrac * dp(il,l) &
                           /(dt * grav * dsr(il,l))
          end if
        end if
      end do ! loop 590
    end if
  end do ! loop 575
  !
  !     * calculate fluxes for momentum.
  !
  do n = iu,iv
    do l = msg + 1,ilev
      do il = il1g,il2g
        wrkxa(il,l,n) = 0.
      end do
    end do
  end do ! loop 605
  do n = iu,iv
    do l = 2,ilev
      do il = il1g,il2g
        if (l <= jb(il) .and. l > jt(il) .and. mb(il) > 0. ) then
          if(l == ilev) then
            wgt1=pressg(il)*0.01-pstag(il,l)
          else
            wgt1=pfstag(il,l+1)-pstag(il,l)
          endif
          wgt2=pstag(il,l)-pfstag(il,l)
          dpstag=wgt1+wgt2
          dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
          if (wrk(il,l) < pfg(il,l) ) then
            if(lstag) then
              aintp=(pfg(il,l)-wrk(il,l))*xga(il,l-1,n)
              wrkxa(il,l,n)=aintp/(dt*grav*dsrav)
            else
              aintp = (pfg(il,l) - wrk(il,l)) * xga(il,l - 1,n)/dp(il,l - 1)
              wrkxa(il,l,n) = aintp * dp(il,l - 1)/(dt * grav * dsr(il,l))
            endif
          else if (wrk(il,l) > pfg(il,l) ) then
            if(lstag) then
              aintp=(pfg(il,l)-wrk(il,l))*xga(il,l,n)
              wrkxa(il,l,n)=aintp/(dt*grav*dsrav)
            else
              aintp = (pfg(il,l) - wrk(il,l)) * xga(il,l,n)/dp(il,l)
              wrkxa(il,l,n) = aintp * dp(il,l)/(dt * grav * dsr(il,l))
            endif
          end if
        end if
      end do
    end do ! loop 620
  end do ! loop 610
  !
  l = ilev
  do il = il1g,il2g
    wgt1=pressg(il)*0.01-pstag(il,l)
    wgt2=pstag(il,l)-pfstag(il,l)
    dpstag=wgt1+wgt2
    dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
    if(lstag) then
         dudt(il,l)=dudt(il,l)+wrkxa(il,l,iu)*grav/dpstag*dsrav
         dvdt(il,l)=dvdt(il,l)+wrkxa(il,l,iv)*grav/dpstag*dsrav
    else
      dudt(il,l) = dudt(il,l) + wrkxa(il,l,iu) * grav/dp(il,l) &
                   * dsr(il,l)
      dvdt(il,l) = dvdt(il,l) + wrkxa(il,l,iv) * grav/dp(il,l) &
                   * dsr(il,l)
    endif
  end do ! loop 675
  do l = msg + 1,ilev - 1
    do il = il1g,il2g
      wgt1=pfstag(il,l+1)-pstag(il,l)
      wgt2=pstag(il,l)-pfstag(il,l)
      dpstag=wgt1+wgt2
      if(l == msg+1) then
        dsrav=(wgt1*dsr(il,l)+wgt2)/dpstag
      else
        dsrav=(wgt1*dsr(il,l)+wgt2*dsr(il,l-1))/dpstag
      endif
      if(lstag) then
         dudt(il,l)=dudt(il,l)-( wrkxa(il,l+1,iu)-wrkxa(il,l,iu) )*grav*dsrav/dpstag
         dvdt(il,l)=dvdt(il,l)-( wrkxa(il,l+1,iv)-wrkxa(il,l,iv) )*grav*dsrav/dpstag
      else
        dudt(il,l) = dudt(il,l) &
                     - (wrkxa(il,l + 1,iu) - wrkxa(il,l,iu) ) * grav &
                     * dsr(il,l)/dp(il,l)
        dvdt(il,l) = dvdt(il,l) &
                     - (wrkxa(il,l + 1,iv) - wrkxa(il,l,iv) ) * grav &
                     * dsr(il,l)/dp(il,l)
      endif
    end do
  end do ! loop 680
  !
  !     * tendencies from vertical fluxes in cloud and environment,
  !     * including sources and sinks.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      l = ilev
      do il = il1g,il2g
        dxdt(il,l,n) = dxdt(il,l,n) + wrkx(il,l,n) * grav/dp(il,l) &
                       * dsr(il,l) + sc(il,l,n) - ru(il,l,n)
      end do ! loop 645
      do l = msg + 1,ilev - 1
        do il = il1g,il2g
          dxdt(il,l,n) = dxdt(il,l,n) &
                         - (wrkx(il,l + 1,n) - wrkx(il,l,n) ) * grav &
                         * dsr(il,l)/dp(il,l) + sc(il,l,n) - ru(il,l,n)
        end do
      end do ! loop 650
    end if
  end do ! loop 660
  !
  !     * include downdraft effects.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do il = il1g,il2g
        j = mx(il)
        dxdt(il,j,n) = dxdt(il,j,n) + sumdx(il,n)
      end do ! loop 720
    end if
  end do ! loop 700
  !
  return
end subroutine xtend5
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
!!
!! Changes made before git 2018 and git version control can be found \ref xtend5_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="xtend5_change_log">Changelog for xtend5</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                   <th>User</th>                      	       <th><b>Comments</b></th>		 					   	</tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 30/2012 </td>          <td>K.von Salzen</td>              		<td>New version for gcm16:							<br>
!!										    <ul><li>Bugfix to add dsr in loops 395, 400,405.		 			</li>
!!										    	<li>Bugfix to remove sca in loops 675,680.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2010 </td>          <td>M. Lazare <br> K.von Salzen</td>    		<td>Previous version xtend4 for gcm15i:						<br>
!!										    <ul><li>Bugfix for tracer tendencies at end to include "DSR".			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 27/2006 </td>          <td>M. Lazare</td>    				<td>Previous version xtend3 for gcm15f/g/h:					<br>
!!										    <ul><li>Change loop starting index for LOOP 90 FROM "MSG+1" TO '2". THE		</br>
!!											    l=1 case is handled in the subsequent loop 110 in any event. 		<br>
!!											    Migrating to internal work arrays for conv11/contra3 produced a nan		</br>
!!											    WHICH WASN'T PROBLEMATIC PREVIOUSLY (same answer, anyway).		        </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 13/2005 </td>          <td>K.von Salzen</td>			    	<td>Previous version xtend2 for gcm15d/e:					<br>
!!										    <ul><li>Cumulus momentum tendency calculations added.				</li>
!!											<li>Correct vertical level indices in loops: 2,ilev -> msg+1,ilev.		</li>
!!											<li>Impose limit on afrac in case that aintt is too small (bound).		</li>
!!											<li>Remove if restrictions on tracers being positive-definite, since		</br>
!!											    new formulation ensures this.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 13/2005 </td>        <td>K.von Salzen</td>              		<td>Previous version xtend for gcm15b/c.						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>


