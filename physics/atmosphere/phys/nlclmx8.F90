!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine nlclmx8(xrow, qh, th, p, z, zf, dshj, shxkj, &
                   sqflx, tqflx, shflx, thflx, cdm, cvsg, pressg, &
                   dt, msg, il1, il2, ilg, ilev, ntrac, &
                   qt, hmn, dsr, chi, rrl, cpm, &
                   zer, almx, almc, vmodl, &
                   imxl, cndrol, deprol, xlwrol, xicrol)

  !     * performs non-local mixing in planetary boundary layer based
  !     * on simple adjustment scheme. the mixing is performed for liquid
  !     * water static energy and total water. temperature and specific
  !     * humidity are obtained from unravelling procedure. a
  !     * semi-implicit method is used.
  !
  use phys_consts, only : grav, rgas, hs, hv, tvfa
  use tracers_info_mod, only: modl_tracers, iiwc, ilwc

  implicit none
  real, intent(in) :: dt
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qh !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: z !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: p !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: shxkj !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: cvsg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: almx !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: almc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sqflx !<Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tqflx !<Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: shflx !<Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: thflx !<Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cdm !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg) :: zer !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vmodl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dsr !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: chi !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: cpm !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: rrl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: hmn !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: cndrol   !<Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: deprol   !<Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: xlwrol   !<Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: xicrol   !<Variable description\f$[units]\f$

  integer, intent(out), dimension(ilg) :: imxl !< Variable description\f$[units]\f$
  !
  real :: acor1
  real :: acort
  real :: buoy
  real :: csigma
  real :: dpbl
  real :: dq1
  real :: dq2
  real :: dqsum
  real :: drdqv
  real :: dst
  real :: dtfac
  real :: dz
  real :: expm1
  integer :: icall
  integer :: icvsg
  integer :: idum
  integer :: il
  integer :: isubg
  integer :: l
  integer :: n
  real :: qcwe
  real :: qcwx
  real :: qiwc
  real :: qlwc
  real*8 :: qtnadj
  real :: qv
  real :: qve
  real :: qvn
  real :: rfx
  real :: rho
  real :: thflxt
  real :: tn
  real :: tpot
  real :: tpv
  real*8 :: tqflxt_8
  real :: tv
  real :: tvpot
  real :: ustar
  real :: vptflx
  real :: weigh
  real :: wstar
  real :: yfr
  real :: zepclc
  real :: zsecfrl
  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter :: qcwcrit = 0.
  real, parameter :: tauprp = 1.0
  real, parameter :: ysec = 0.999
  real, parameter :: pz3 = 0.03
  !
  !==================================================================
  !
  !     * internal work array.
  !
  real, dimension(ilg) :: x !< Variable description\f$[units]\f$
  real, dimension(ilg) :: qcwvar
  real, dimension(ilg) :: acor !< Variable description\f$[units]\f$
  real, dimension(ilg) :: almix !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dhldz !< Variable description\f$[units]\f$
  real, dimension(ilg) :: drwdz !< Variable description\f$[units]\f$
  real, dimension(ilg) :: hmnn !< Variable description\f$[units]\f$
  real, dimension(ilg) :: hmnmin !< Variable description\f$[units]\f$
  real, dimension(ilg) :: qtn !< Variable description\f$[units]\f$
  real, dimension(ilg) :: qtmin !< Variable description\f$[units]\f$
  real, dimension(ilg) :: qcw !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zclf !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zcraut !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ssh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: bcr !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dsmix        !<Variable description\f$[units]\f$
  real, dimension(ilg) :: hint         !<Variable description\f$[units]\f$
  real, dimension(ilg) :: qint         !<Variable description\f$[units]\f$
  real, dimension(ilg) :: tvppbl !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tau !< Variable description\f$[units]\f$
  real, dimension(ilg,ntrac) :: xint !< Variable description\f$[units]\f$
  real, dimension(ilg,ntrac) :: sxflx !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: sigma !< Variable description\f$[units]\f$
  !
  !=======================================================================
  !     * constants.
  real, parameter :: zero = 0.
  real, parameter :: one = 1.
  !
  expm1 = exp( - 1.)
  csigma = 0.2
  icvsg = 0
  isubg = 1
  yfr = 0.50
  zsecfrl = 1.e-7
  zepclc = 1.e-3
  !
  !     * initial profiles of thermodynamic properties:
  !     * total water mixing ratio and liquid water static energy,
  !
  do l = msg + 1,ilev
    do il = il1,il2
      qcwx = (xrow(il,l,ilwc) + xrow(il,l,iiwc)) * dsr(il,l)
      qv = qh(il,l) * dsr(il,l)
      qt(il,l) = qv + qcwx
      dst = cpm(il,l) * th(il,l) + grav * z(il,l)
      hmn(il,l) = dst - rrl(il,l) * qcwx
    end do
  end do ! loop 50
  !
  !=======================================================================
  !     * determine depth of mixed layer from adjustment scheme for
  !     * mixed layer with fluxes across top and bottom layers.
  !
  l = ilev
  do il = il1,il2
    tvpot = th(il,l) * (1. + tvfa * qh(il,l))/shxkj(il,l)
    tvppbl(il) = tvpot * zf(il,l)
    hint(il) = hmn(il,l) * dshj(il,l)
    qint(il) = qt (il,l) * dshj(il,l)
    dsmix(il) = dshj(il,l)
    imxl(il) = l
    bcr(il) = 9.e+20
    hmnmin(il) = hmn(il,l)
    qtmin(il) = qt(il,l)
  end do ! loop 100
  !
  !     * perform semi-implicit time integration to determine
  !     * thermodynamic properties at the top of the virtual mixed
  !     * layer. use buoyancy in that layer (relative to layer above)
  !     * to determine depth of mixed layer.
  !
  do l = ilev - 1,msg + 2, - 1
    do il = il1,il2
      if (imxl(il) == (l + 1) ) then
        !
        !         * adjustment time scale in mixed layer.
        !
        rho = 100. * p(il,ilev)/(rgas * th(il,ilev))
        drdqv = 1.
        rfx = sqflx(il) * drdqv/rho
        tpot = th(il,ilev)/shxkj(il,ilev)
        vptflx = (shflx(il)/(rho * cpm(il,ilev))) * (1. + tvfa * qh(il,ilev)) &
                 + tvfa * rfx * tpot
        dpbl = zf(il,l + 1)
        wstar = max(grav * vptflx * dpbl/(tvppbl(il)/dpbl),zero) ** (1./3.)
        ustar = sqrt(cdm(il)) * vmodl(il)
        tau(il) = tauprp * dpbl/max(sqrt(0.6 * wstar ** 2 + ustar ** 2),pz3)
        !
        !         * liq. water static energy and total water at top of mixed layer.
        !
        dtfac = dt * grav/(pressg(il) * dsmix(il))
        weigh = min(max(tau(il)/(tau(il) + dt),zero),one)
        hmnmin(il) = min(hmnmin(il),hmn(il,l + 1))
        thflxt = min(thflx(il),shflx(il) + ysec * hmnmin(il)/dtfac)
        qtmin(il) = min(qtmin(il),qt(il,l + 1))
        tqflxt_8 = min(tqflx(il),sqflx(il) + dble(ysec * qtmin(il))/dtfac)
        hmnn(il) = weigh * hmn(il,l + 1) + (1. - weigh) * hint(il)/dsmix(il) &
                   + dtfac * (shflx(il) - thflxt)
!        qtn (il) = weigh * qt (il,l + 1) + (1. - weigh) * qint(il)/dsmix(il) &
!                   + dtfac * (sqflx(il) - tqflxt)
        qtn (il) = real(weigh * dble(qt (il,l + 1)) + &
                   (1. - weigh) * dble(qint(il))/dble(dsmix(il)) + &
                   dtfac * (sqflx(il) - tqflxt_8))
        if (qtn(il) <= 0. ) call wrn('NLCLMX8', - 1)
        !       qt(il,l)=max(qt(il,l),0.)
        !
        dz       = z   (il,l - 1) - z  (il,l)
        dhldz(il) = (hmn(il,l - 1) - hmn(il,l))/dz
        drwdz(il) = (qt (il,l - 1) - qt (il,l))/dz
        !
        almix(il) = max(almx(il,l),almc(il,l),10.)
        x(il) = 1.
      else
        x(il) = 0.
      end if
    end do ! loop 125
    !
    idum = 0
    icall = 3
    call statcld5(qcw,zclf,sigma(1,l),zcraut,qcwvar,ssh, &
                  cvsg(1,l),qtn,hmnn,chi(1,l),cpm(1,l), &
                  p(1,l),z(1,l),rrl(1,l),zer,x, &
                  almix,dhldz,drwdz,idum, &
                  dt,ilev,ilg,il1,il2,icvsg,isubg, &
                  l,icall)
    !
    do il = il1,il2
      if (imxl(il) == (l + 1) ) then
        !
        !         * cloud liquid and ice water contents from diagnostic
        !         * relationship.
        !
        qlwc = (1. - chi(il,l)) * qcw(il)
        qiwc = chi(il,l) * qcw(il)
        !
        !         * adjusted water vapour mixing ratio and temperature.
        !
        qvn = qtn(il) - qcw(il)
        tn = (hv * qlwc + hs * qiwc - grav * z(il,l) + hmnn(il))/cpm(il,l)
        !
        !         * buoyancy for air at top of virtual mixed layer in ambient
        !         * air at that level.
        !
        qcwe = (xrow(il,l,ilwc) + xrow(il,l,iiwc)) * dsr(il,l)
        qve = qh(il,l) * dsr(il,l)
        tv = th(il,l) * (1. + tvfa * qve - (1. + tvfa) * qcwe)
        tpv = tn      * (1. + tvfa * qvn - (1. + tvfa) * qcw(il) )
        buoy = grav * ( tpv - tv)/tv
        !
        !         * test for buoyancy.
        !
        if (buoy >= 0. .and. &
            .not.(buoy > bcr(il) .and. qcw(il) > qcwcrit)   ) then
          imxl(il) = l
          !
          !         * vertically integrated liq. water energy and total water,
          !         * and depth of mixed layer.
          !
          tvpot = th(il,l) * (1. + tvfa * qh(il,l))/shxkj(il,l)
          tvppbl(il) = tvppbl(il) + tvpot * (zf(il,l) - zf(il,l + 1))
          hint(il) = hint(il) + hmn(il,l) * dshj(il,l)
          qint(il) = qint(il) + qt (il,l) * dshj(il,l)
          dsmix(il) = dsmix(il) + dshj(il,l)
          bcr(il) = buoy
        end if
      end if
    end do ! loop 150
  end do ! loop 200
  !
  !     tracers.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs /= 0 .or. n == ilwc .or. n == iiwc) then
      do il = il1,il2
        xint (il,n) = 0.
        sxflx(il,n) = 0.
      end do ! loop 420
      do l = ilev,msg + 1, - 1
        do il = il1,il2
          if (l >= imxl(il) ) then
            xint(il,n) = xint(il,n) + xrow(il,l,n) * dshj(il,l)
          end if
        end do
      end do ! loop 440
      do l = ilev,msg + 1, - 1
        do il = il1,il2
          if (l >= imxl(il) ) then
            !
            !             * perform semi-implicit time integration to determine
            !             * thermodynamic properties.
            !
            dtfac = dt * grav/(pressg(il) * dsmix(il))
            weigh = min(max(tau(il)/(tau(il) + dt),0.),1.)
            xrow(il,l,n) = weigh * xrow(il,l,n) + (1. - weigh) * xint(il,n) &
                               /dsmix(il) + dtfac * sxflx(il,n)
          end if
        end do
      end do ! loop 460
    end if
  end do ! loop 400
  !
  !     * save cloud water/ice profiles after mixing as passive tracers.
  !
  do l = msg + 1,ilev
    do il = il1,il2
      xlwrol(il,l) = xrow(il,l,ilwc)
      xicrol(il,l) = xrow(il,l,iiwc)
    end do
  end do ! loop 470
  !
  do il = il1,il2
    acor(il) = 1.
  end do ! loop 480

  do l = ilev,msg + 1, - 1
    do il = il1,il2
      if (l >= imxl(il) ) then
        dtfac = dt * grav/(pressg(il) * dsmix(il))
        weigh = min(max(tau(il)/(tau(il) + dt),zero),one)
        dq1 = dtfac * sqflx(il)
        dq2 = (1. - weigh) * (qint(il)/dsmix(il) - qt(il,l))
        dqsum = dq1 + dq2
        if (dqsum + qt(il,l) < 0.) then
          call wrn('NLCLMX8', - 3)
          acort = - max(qt(il,l),0.)/dqsum
          acor1 = max(min(acor(il),acort),0.)
          acor(il) = (3. - 2. * acor1) * acor1 ** 3
        end if
      end if
    end do
  end do ! loop 485
  !
  !=======================================================================
  !     * calculate new thermodynamic values in mixed layer for given
  !     * mixed layer depth and surface fluxes. effects of fluxes
  !     * across top of mixed layer are accounted for in parameterizations
  !     * of convection and therefore do not affect these calculation.
  !
  do l = ilev,msg + 1, - 1
    do il = il1,il2
      if (l >= imxl(il) ) then
        !
        !         * liq. water static energy and total water.
        !
        dtfac = dt * grav/(pressg(il) * dsmix(il))
        weigh = min(max(tau(il)/(tau(il) + dt),zero),one)
        hmnn(il) = weigh * hmn(il,l) + (1. - weigh) * hint(il)/dsmix(il) &
                   + dtfac * shflx(il)
        qtnadj = dble(acor(il)) * ((1.0d0 - dble(weigh)) * &
                 (dble(qint(il)) / dble(dsmix(il)) - dble(qt(il,l))) + &
                 dble(dtfac) * dble(sqflx(il)))
!        qtnadj = qt(il,l) + acor(il) * ((1. - weigh) * (qint(il)/ &
!                 dsmix(il) - qt(il,l)) + dtfac * sqflx(il))
        qtn (il) = real(dble(qt(il,l)) + qtnadj)
        if (qtn(il) <= 0. ) then
           call wrn('NLCLMX8', - 2)
           write(*,*) 'dsmix, qt, weigh,acor,qint,sqflx,dtfac', dsmix(il),qt(il,l),weigh,&
                acor(il),qint(il), sqflx(il),dtfac
           write(*, *) 'qtn, qtnadj: ', qtn(il), qtnadj
           qtn(il) =  qt(il,l) + real(qtnadj) + tiny(dtfac)
           if (qtn(il) <= 0.) then
              call wrn('NLCLMX8', -4)
              write(*, *) 'qtn: ', qtn(il)
           end if
        end if
        !         qtn(il)=max(qtn(il),0.)
        !
        dz       = z   (il,l - 1) - z  (il,l)
        dhldz(il) = (hmn(il,l - 1) - hmn(il,l))/dz
        drwdz(il) = (qt (il,l - 1) - qt (il,l))/dz
        almix(il) = max(almx(il,l),almc(il,l),10.)
        x(il) = 1.
      else
        x(il) = 0.
      end if
    end do ! loop 525
    !
    idum = 0
    icall = 4
    call statcld5(qcw,zclf,sigma(1,l),zcraut,qcwvar,ssh, &
                  cvsg(1,l),qtn,hmnn,chi(1,l),cpm(1,l), &
                  p(1,l),z(1,l),rrl(1,l),zer,x, &
                  almix,dhldz,drwdz,idum, &
                  dt,ilev,ilg,il1,il2,icvsg,isubg, &
                  l,icall)
    !
    do il = il1,il2
      if (l >= imxl(il) ) then
        !
        !         * cloud liquid and ice water contents from diagnostic
        !         * relationship.
        !
        qlwc = (1. - chi(il,l)) * qcw(il)
        qiwc = chi(il,l) * qcw(il)
        xrow(il,l,ilwc) = qlwc/dsr(il,l)
        xrow(il,l,iiwc) = qiwc/dsr(il,l)
        !
        !         * adjusted water vapour mixing ratio and temperature.
        !
        qvn = qtn(il) - qcw(il)
        qh(il,l) = qvn/dsr(il,l)
        th(il,l) = (hv * qlwc + hs * qiwc - grav * z(il,l) + hmnn(il))/cpm(il,l)
      end if
    end do ! loop 540
  end do ! loop 550
  !
  !     * save condensation/deposition tendencies.
  !
  do l = msg + 1,ilev
    do il = il1,il2
      cndrol(il,l) = (xrow(il,l,ilwc) - xlwrol(il,l))/dt
      deprol(il,l) = (xrow(il,l,iiwc) - xicrol(il,l))/dt
    end do
  end do ! loop 600
  !
  return
  !-----------------------------------------------------------------------
end subroutine nlclmx8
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
!! Changes made before git 2018 and git version control can be found \ref nlclmx8_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="nlclmx8_change_log">Changelog for nlclmx8</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 03/2018</td>		<td>N. Mcfarlane</td>			<td>Added code to prevent statcld crashes. removed unused {esw,esi} statement functions.			</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2015</td>		<td>M. Lazare <br> K. von Salzen</td>			<td>New version for gcm18:									<br>
!!											    <ul><li>Comment-out lower bound on total water (don't think we need it any more due to 		<br>
!!												    implemented improvements and bugfixes else where).						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 31/2013</td>		<td>M. Lazare</td>			<td>Previous version nlclmx7 for gcm17:										<br>
!!										    Cosmetic changes (since qtn>=0. in our tests) to:								<br>
!!									    <ul><li>Print out warning if qtn<0 before calling statcld5, then limit it to be non-negative (2x).			</li>
!!										<li>Pass in lvl and icall to statcld5 to aid in future debugging.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 26/2013</td>		<td>K. von Salzen</td>			<td>New version for gcm17:											<br>
!!									    <ul><li>Calls new statcld5.												</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 29/2012</td>		<td>K. von Salzen <br> M. Lazare</td>	<td>Previous version nlclmx6 for gcm16:	<br><ul><li>Calls new statcld4.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 17/2008</td>		<td>K. von Salzen <br> M. Lazare</td>	<td>Previous version nlclmx5 for gcm15g/h/i:									<br>
!!									    <ul><li>Calls new statcld3.												</li>
!!										<li>Bugfix in expression for ustar to properly include wind speed.						</li>
!!										<li>Modified calculation of adjustment timescale in mixed layer (tau).</li><li>Uses clear-sky and all-sky mixing lengths (almc and almx, respectively) to define a consistent total mixing length (almix) passed to statcld3.</li><li>Passes dt(=adelt from physics) to new statcld3 in place of hard-coded 2.*delt.</li><li>Gustiness effect now included since is now already contained in zspd from physics.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 13/2007</td>		<td>K. von Salzen</td>			<td>Previous version nlclmx4 for gcm15f.<ul><li>Modified call to statcld2, in conjunction with changes to add "qcwvar".</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 28/2006</td>		<td>M. Lazare <br> K. von Salzen</td>	<td><ul><li>Add calculation for cndrol,deprol under control of "isavls".					</li>
!!											<li>Move mixing of tracers to before calculation of mlse and total water, so profiles are 		<br>
!!											    well-mixed before being processed. note that now cloud water and ice are mixed as well.		</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2006</td>		<td>M. Lazare</td>			<td><ul><li>Calls new version statcld2.										</li>
!!											<li>Cosmetic:												<br>
!!											    Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit 	<br>
!!											    mode with real(8).											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 06/2006</td>		<td>K. von Salzen <br> M. Lazare</td>		<td>Previous version nlclmx3 for gcm15e:								<br>
!!										    <ul><li>Use new common subroutine statcld for unravelling.							</li>
!!											<li>Since similar mixing now also done in new subroutine vrtdf14 (ie also calls statcld), pass 		</br>
!!											    in required input fields instead of re-deriving them here.						</li>
!!											<li>Reordering of terms and limitation of fluxes at top of mixed layer to improve numerical robustness.	</li>
!!											<li>Revisions to almix and convective contribution to variance, consistent with cond3.			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 14/2005</td>		<td>K. von Salzen <br> M. Lazare</td>		<td>Previous version nlclmx2 for gcm15d.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
