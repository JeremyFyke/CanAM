!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine contra9 (x,xu,xd,dxdt,dudt,dvdt,xga,cldcv,wrk, &
                    ideep,duo,euo,edo,mu,md,mdo,ql,q,t,p,pfg,dz, &
                    dp,pressg,mb,eps0,jb,jt,mx,jd, &
                    xsrc,xsnk,phdrow,dsr,ntrac, &
                    ntra_cnv,iu,iv,inh3,ihno3,io3,ico2, &
                    c0fac,rog,ilg,ilev,il1g,il2g, &
                    msg,dt,neqp,lsvchem,switch_pla,lstag,pstag,pfstag, &
                    switch_gas_chem)
  use phys_consts, only : grav, rgas, t1s
  use tracers_info_mod, only: modl_tracers, iso2, iso4, ihpo, issa, issc
  use chem_params_mod,  only: chnrya, chnryb, irnpos, jpwetr
  use, intrinsic :: iso_fortran_env, only: real32, real64

  implicit none
  real, intent(in) :: c0fac
  real, intent(in) :: dt
  integer, intent(in) :: ico2  !< Tracer index for carbon dioxide \f$[unitless]\f$
  integer, intent(in) :: ihno3
  integer, intent(in) :: il1g  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2g  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: inh3
  integer, intent(in) :: io3
  integer, intent(in) :: iu
  integer, intent(in) :: iv
  integer, intent(in) :: msg
  integer, intent(in) :: neqp
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntra_cnv    !< Total number of tracers in convection (sulfur cycle, convective momentum drag plus prognostic tracers) \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_pla  !< Switch to use PAM or bulk aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: switch_gas_chem  !< Switch for gas-phase chemistry \f$[unitless]\f$
  real, intent(in) :: rog
  !
  logical, intent(in) :: lstag  !< Switch to indicate staggered grid in physics (.true. = staggered, .false. = unstaggered) \f$[unitless]\f$
  !
  !     * output arrays.
  !
  real, intent(inout), dimension(ilg,ilev,ntrac)  :: xu !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac)  :: xd !< Variable description\f$[units]\f$
  real, intent(out)  , dimension(ilg,ilev,ntrac)  :: dxdt !< Variable description\f$[units]\f$

  real, intent(out)  , dimension(ilg,ntrac)     :: xsrc !< Variable description\f$[units]\f$
  real, intent(out)  , dimension(ilg,ntrac)     :: xsnk !< Variable description\f$[units]\f$

  real, intent(out)    , dimension(ilg,ilev)    :: dudt !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)    :: dvdt !< Variable description\f$[units]\f$
  real, intent(out)    , dimension(ilg,ilev)    :: phdrow !< Variable description\f$[units]\f$

  real, intent(in)     , dimension(ilg)         :: wrk !< Variable description\f$[units]\f$

  !
  !     * input tracer fields.
  !
  real, intent(in)  , dimension(ilg,ilev,ntrac) :: x !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev,ntra_cnv) :: xga !< Variable description\f$[units]\f$
  !
  !     * other input fields.
  !

  real, intent(in)  , dimension(ilg,ilev)        :: duo !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: euo !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: dsr !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: edo !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: pfg !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: mdo !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: ql !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: q !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: p !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: dp !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: cldcv !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: md !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: t !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: mu !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: pstag !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)        :: pfstag !< Variable description\f$[units]\f$

  real, intent(in)  , dimension(ilg)             :: mb !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)             :: eps0 !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg)             :: pressg   !< Surface pressure \f$[Pa]\f$

  integer, intent(in),dimension(ilg)             :: jb !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)             :: jt !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)             :: mx !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)             :: jd !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg)             :: ideep !< Variable description\f$[units]\f$
  !
  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter :: ycom3l = 1.e+03
  real, parameter :: yeps   = 1.e-20
  real, parameter :: yrhow  = 1.e+03
  real, parameter :: ysmall = 1.e-33
  real, parameter :: ysmass = 32.06e-03
  real, parameter :: beta   = .5
  real, parameter :: ccu = 0.
  real, parameter :: ccd = 0.
  real(kind=real64), parameter :: opem1  = 1.d-1
  real(kind=real64), parameter :: opem10 = 1.d-10

  !==================================================================

  real :: aco2
  real :: acort
  real :: aexp
  real :: af1
  real :: af2
  real :: afakt
  real :: afs
  real :: ahno3
  real :: amr2m
  real :: anh3
  real :: ap1
  real :: ap2
  real :: asrphob
  real :: asrso4
  real :: atmp
  real(kind=real64) :: aconvf
  real(kind=real64) :: adelta
  real(kind=real64) :: af1_8
  real(kind=real64) :: af2_8
  real(kind=real64) :: afcl
  real(kind=real64) :: afco3
  real(kind=real64) :: afhso
  real(kind=real64) :: afnh4
  real(kind=real64) :: afno3
  real(kind=real64) :: afoh
  real(kind=real64) :: afrah
  real(kind=real64) :: afras
  real(kind=real64) :: agtco2
  real(kind=real64) :: agthcl
  real(kind=real64) :: agthno3
  real(kind=real64) :: agtnh3
  real(kind=real64) :: agtso2
  real(kind=real64) :: agtso4
  real(kind=real64) :: alwcvmr_8
  real(kind=real64) :: amcl
  real(kind=real64) :: amh
  real(kind=real64) :: amhcl
  real(kind=real64) :: amnh4
  real(kind=real64) :: amno3
  real(kind=real64) :: amso3
  real(kind=real64) :: amso4
  real(kind=real64) :: amssani
  real(kind=real64) :: amsscat
  real(kind=real64) :: amsscl
  real(kind=real64) :: amssso4
  real(kind=real64) :: asrco2
  real(kind=real64) :: asrhno
  real(kind=real64) :: asrhpo
  real(kind=real64) :: asrnh3
  real(kind=real64) :: asro3
  real(kind=real64) :: asrso2
  real(kind=real64) :: assmr
  real(kind=real64) :: atval
  real(kind=real64) :: atvo3
  real :: entwgt1, entwgt2
  real :: fact
  real :: hpot
  integer :: il
  integer :: j
  integer :: l
  integer :: n
  real :: rufac
  real :: so2t
  real :: so4a
  real :: so4t
  real :: zrhoh
  real :: zrhol
  !
  ! Local variables needed for gas-phase chemistry
  real, dimension(ilg,ilev,jpwetr) :: aqfrac
  real :: rgcnst    !< gas constant suitable for aqueous phase
  real :: chenry, tinv1
  integer :: k, ndx
  !
  !     * parameters.
  !
  real(kind=real64), parameter :: zero8 = 0.0d0
  real, parameter :: zero   = 0.
  real, parameter :: one    = 1.
  !
  !     * internal work arrays.
  !
  real(kind=8), dimension(ilg,ilev,neqp) :: achpa
  real, dimension(ilg,ilev,ntrac)  :: sc
  real, dimension(ilg,ilev,ntrac)  :: ru
  real, dimension(ilg,ilev,ntra_cnv) :: xua
  real, dimension(ilg,ilev,ntra_cnv) :: xda
  real, dimension(ilg,ilev,ntra_cnv) :: rua
  real, dimension(ilg,ilev,ntra_cnv) :: wrkxa
  real, dimension(ilg,ilev,2)      :: velwgt
  real, dimension(ilg,ilev)        :: alwcvmr
  real, dimension(ilg,ilev)        :: atmp3d
  real, dimension(ilg,ntrac)       :: sumdx !< Variable description\f$[units]\f$
  real, dimension(ilg)             :: amhval
  real, dimension(ilg)             :: facv
  real, dimension(ilg)             :: atmpv
  real, dimension(ilg)             :: c0v
  real, dimension(ilg)             :: mbc
  real, dimension(ilg)             :: ambcor
  !
  logical, dimension(ilg,ilev)     :: updraft_cond, updraft_cond0
  logical, dimension(ilg,ilev)     :: downdraft_cond
  logical :: kchem
  logical :: krit1
  logical :: krit2
  !
  !-----------------------------------------------------------------------
  kchem = .true.
  asrso4 = 0.9
  asrphob = 0.
  !
  !     * invoke cfl to limit cloud base mass flux. this ensures
  !     * stability of the explicit calculations of tracer tendencies
  !     * in subroutine xtend3.
  !
  do il = il1g,il2g
    mbc(il) = mb(il)
    ambcor(il) = 0.
  end do ! loop 10
  do l = msg + 2,ilev
    do il = il1g,il2g
      if ((mu(il,l) + md(il,l)) /= 0.) then
        mbc(il) = min( mbc(il) , mb(il) * min(dp(il,l)/dsr(il,l), &
                  dp(il,l - 1)/dsr(il,l - 1)) &
                  /(dt * abs(mu(il,l) + md(il,l))) )
      end if
    end do
  end do ! loop 15
  do il = il1g,il2g
    if (mb(il) > 0. ) then
      ambcor(il) = mbc(il)/mb(il)
    end if
  end do ! loop 20
  !
  !     * initialization of work fields.
  !     * initialize updraft and downdraft properties.
  !
  do n = 1,ntrac
    do l = msg + 1,ilev
      do il = il1g,il2g
        ru(il,l,n) = 0.
        sc(il,l,n) = 0.
        xu(il,l,n) = x(il,l,n)
        xd(il,l,n) = x(il,l,n)
      end do
    end do
  end do ! loop 25
  !
  ! initialize work array for use in staggering
  !
  do n=1,ntra_cnv
    do l=msg+1,ilev
      do il=il1g,il2g
        wrkxa(il,l,n) = 0.0
      enddo
    enddo
  enddo
  !
  if (lsvchem .and. (.not. switch_pla)) phdrow = 0.0 ! initialize
  !
  !     * set cloud base updraft properties.
  !
  do n = 1,ntrac
    do il = il1g,il2g
      if (eps0(il) > 0.) then
        xu(il,jb(il),n) = x(il,mx(il),n)
      end if
    end do
  end do ! loop 30
  !
  ! Updraft/Downdraft 2-D conditional
  !
  do j = ilev-1, msg + 1, -1
     do il = il1g, il2g
        updraft_cond0(il, j) = (eps0(il) > 0. .and. (j > jt(il) .and. j < jb(il)) .and. &
                               mu(il,j+1) /= 0.)
        if (updraft_cond0(il, j)) then
           if (euo(il,j) <= 10. * abs(euo(il,j) - duo(il,j))) then
              aexp = euo(il,j)/(duo(il,j) - euo(il,j))
              atmp3d(il,j) = (abs(mu(il,j)/mu(il,j + 1))) ** aexp
           else
              atmp3d(il,j) = exp( - mb(il) * euo(il,j) * dp(il,j)/mu(il,j + 1))
           end if
        end if
     end do
  end do
  do j = msg+1, ilev
     do il = il1g, il2g
        updraft_cond(il, j) = (eps0(il) > 0. .and. (j > jt(il) .and. j < jb(il)) .and. &
                               mu(il,j) /= 0.)
        downdraft_cond(il, j) = ((j > jd(il) .and. j <= jb(il)) .and. eps0(il) > 0. .and. &
                               jd(il) < jb(il))
     end do
  end do
  !
  !     * calculate updraft properties for passive tracers.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0 .and. modl_tracers(n)%cch == 0) then
      do j = ilev - 1,msg + 1, - 1
        do il = il1g,il2g
          if (updraft_cond0(il, j)) then
            xu(il,j,n) = x(il,j,n) + (xu(il,j + 1,n) - x(il,j,n)) * atmp3d(il,j)
          end if
        end do
      end do
    end if
  end do
  !
  if (switch_gas_chem .or. (.not.  switch_pla)) then
    do l = msg+1, ilev
      do il = il1g, il2g
        alwcvmr(il,l) = 0.0
      enddo
    enddo
  endif
  !
  do n = 1,ntra_cnv
    do l = msg + 1,ilev
      do il = il1g,il2g
        rua(il,l,n) = 0.
        xua(il,l,n) = xga(il,l,n)
        xda(il,l,n) = xga(il,l,n)
      end do
    end do
  end do ! loop 40
  do n = 1,ntra_cnv
    do il = il1g,il2g
      if (eps0(il) > 0.) then
        xua(il,jb(il),n) = xga(il,mx(il),n)
      end if
    end do
  end do ! loop 160

  if (lstag) then
     do j = ilev - 1,msg + 1, - 1
        do il = il1g,il2g
           if (updraft_cond0(il, j)) then
              velwgt(il,j,1)=(pstag(il,j+1)-pfstag(il,j+1))/(pstag(il,j+1)-pstag(il,j))
              velwgt(il,j,2)=(pfstag(il,j+1)-pstag(il,j))/(pstag(il,j+1)-pstag(il,j))
           end if
        end do
     end do
     do n = iu,iv
        do j = ilev - 1,msg + 1, - 1
           do il = il1g,il2g
              if (updraft_cond0(il, j)) then
                 !
                 ! * unperturbed wind in updraft.
                 !
                 if (euo(il,j) <= 10. * abs(euo(il,j) - duo(il,j))) then
                    aexp = euo(il,j)/(duo(il,j) - euo(il,j))
                    atmp = (abs(mu(il,j)/mu(il,j + 1))) ** aexp
                 else
                    entwgt1=euo(il,j+1)*(pstag(il,j+1)-pfstag(il,j+1))
                    entwgt2=euo(il,j)*(pfstag(il,j+1)-pstag(il,j))
                    atmp=exp(-mb(il)*(entwgt1/mu(il,j+1)+entwgt2/mu(il,j)))
                 end if
                 wrkxa(il,j,n)=xga(il,j+1,n)*velwgt(il,j,1) +xga(il,j,n)*velwgt(il,j,2)
                 xua(il,j,n)=wrkxa(il,j,n)*(1.-atmp)+ xua(il,j+1,n)*atmp
              end if
           end do
        end do
     end do ! loop 161
     do n = iu,iv
        do j = ilev - 1,msg + 1, - 1
           do il = il1g,il2g
              if (updraft_cond0(il, j)) then
                 !
                 ! * wind in updraft from pressure gradient force perturbation.
                 !
                 xua(il,j,n)=ccu*wrkxa(il,j,n)+(1.-ccu)*xua(il,j,n)
              end if
           end do
        end do
     end do ! loop 162
  else
     do n = iu,iv
       do j = ilev - 1,msg + 1, - 1
         do il = il1g,il2g
           if (updraft_cond0(il, j)) then
          !
          !   * unperturbed wind in updraft.
          !
              xua(il,j,n)=xga(il,j,n)+(xua(il,j+1,n)-xga(il,j,n))*atmp3d(il,j)
           endif
         end do
       end do
     end do ! loop 161
     do n = iu,iv
       do j = ilev - 1,msg + 1, - 1
         do il = il1g,il2g
           if (updraft_cond0(il, j)) then
          !
          ! * wind in updraft from pressure gradient force perturbation.
          !
            xua(il,j,n) = ccu * xga(il,j,n) + (1. - ccu) * xua(il,j,n)
           endif
         end do
       end do
     end do ! loop 162
  end if
  !
  if (kchem .and. (.not. switch_pla)) then
  ! * Compute Henry's Law constants.
    call oequip2 (ilg, ilev, neqp, msg+1, il1g, il2g, achpa, t)
  endif

  if ((kchem .and. (.not. switch_pla)) .or. switch_gas_chem) then
    ! * Calculate liquid water volume mixing ratios (m3 of H2O / m3 of air).

    do l = ilev, msg+2, -1
      do il = il1g, il2g
        zrhol = 100.0 * p(il,l)  /(rgas * t(il,l))
        zrhoh = 100.0 * p(il,l-1)/(rgas * t(il,l-1))

        if (updraft_cond(il, l) .and. (ql(il,l) > 1.e-09) &
                           .and. (cldcv(il,l) > 1.e-06) ) then
          alwcvmr(il,l) = ql(il,l) * 0.5 * (zrhol+zrhoh) / yrhow
        endif
      enddo
    enddo ! loop 170
  endif

  if (switch_gas_chem) then
  ! Calculate the fraction of each soluble species in the aqueous phase
  ! for the gas-phase chemistry chemical species.
  ! NB: The cloud liquid water (alwcvmr) is unitless or L H2O/L air.
  !     The gas constant in units suitable for use in the aqueous phase:
  !     0.082057 atm. L /(mole K).
    aqfrac(:,:,:) = 0.0
    rgcnst = 0.082057  ! gas constant suitable for aqueous phase
    tinv1 = 1.0/298.0

    do n = 1, jpwetr
      if (chnrya(n) > 0.0) then
        do k = msg+2, ilev
          do il = il1g, il2g
            if (alwcvmr(il,k) > yeps) then
              chenry = chnrya(n) * exp( chnryb(n)*(1.0/t(il,k) - tinv1) )
              aqfrac(il,k,n) = 1.0 - 1.0 /  &
                               ( alwcvmr(il,k)*chenry*rgcnst*t(il,k) + 1.0 )
            endif
          enddo
        enddo

      else
        aqfrac(:,:,n) = 0.99
      endif
    enddo
  endif
  !
  !     * updraft mixing ratios of chemical species.
  !
  do l = ilev - 1,msg + 2, - 1
    do il = il1g,il2g
      amhval(il) = 0.
      atmpv(il) = 0.
      facv(il) = 0.
      c0v(il) = 0.
      if (updraft_cond(il, l)) then
        if (euo(il,l) <= 10. * abs(euo(il,l) - duo(il,l))) then
          aexp = euo(il,l)/(duo(il,l) - euo(il,l))
          atmp = (abs(mu(il,l)/mu(il,l + 1))) ** aexp
        else
          atmp = exp( - mb(il) * euo(il,l) * dp(il,l)/mu(il,l + 1))
        end if
        afakt = 0.
        atmp = min(atmp, one)
        atmpv(il) = atmp
        if (euo(il,l) /= 0. ) then
          facv(il) = (1. - atmp)/euo(il,l)
        end if
        !
        !   *** calculate tracer scavenging proportional to conversion
        !   *** of cloud water into precipitation.
        !
        if (mbc(il) > 0.0) then
          fact = max(t(il,jb(il)) - .5 * (t(il,l + 1) + t(il,l)),zero) &
                /max(t(il,jb(il)) - t1s, one)
          c0v(il) = c0fac * min(fact ** 2, one) * mu(il,l)/mbc(il)
        end if
        !
        if (.not. switch_pla) then
          so2t = max(x(il,l,iso2) + (xu(il,l + 1,iso2) - x(il,l,iso2)) &
                 * atmp,zero)
          so4t = max(x(il,l,iso4) + (xu(il,l + 1,iso4) - x(il,l,iso4)) &
                 * atmp,zero)
          hpot = max(x(il,l,ihpo) + (xu(il,l + 1,ihpo) - x(il,l,ihpo)) &
                 * atmp,zero)
          afakt = cldcv(il,l) * dp(il,l)/(dsr(il,l) * max(mbc(il),ysmall) &
                  * dz(il,l))
          af1 = 0.
          af2 = 0.
          if ((alwcvmr(il,l) > yeps) .and. kchem .and. (mbc(il) > 0.0)) then
            !
            !              *** reaction rates af1 and af2 (in litre/mol/sec) and
            !              *** scavenging rates. cloud water ph and concentrations
            !              *** are obtained from linear inerpolation of the
            !              *** results at the level below and at the actual
            !              *** level under the assumption that in-cloud oxidation
            !              *** can be omitted in the calculation of the values at
            !              *** the actual level in a first approximation.
            !
            !              total (gas + aq. phase) concentrations.
            !              conversion kg-s/kg -> mol/l.
            !
            zrhoh = 100. * p(il,l)/(rgas * t(il,l))
            zrhol = 100. * p(il,l + 1)/(rgas * t(il,l + 1))
            amr2m = (beta * zrhol + (1. - beta) * zrhoh) / (ysmass * ycom3l)
            agtso2 = real(amr2m * ( beta * xu (il,l + 1,iso2) + (1. - beta) * so2t), kind=REAL64)
            agtso4 = real(amr2m * ( beta * xu (il,l + 1,iso4) + (1. - beta) * so4t), kind=REAL64)
            ahno3 = xga(il,l,ihno3) + (xua(il,l + 1,ihno3) - xga(il,l,ihno3)) * atmp
            agthno3 = real(amr2m * ( beta * xua(il,l + 1,ihno3) + (1. - beta) * ahno3), kind=REAL64)
            anh3 = xga(il,l,inh3) + (xua(il,l + 1,inh3) - xga(il,l,inh3)) * atmp
            agtnh3 = real(amr2m * ( beta * xua(il,l + 1,inh3) + (1. - beta) * anh3), kind=REAL64)
            aco2 = xga(il,l,ico2) + (xua(il,l + 1,ico2) - xga(il,l,ico2)) * atmp
            agtco2 = real(amr2m * ( beta * xua(il,l + 1,ico2) + (1. - beta) * aco2), kind=REAL64)
            !
            !              sea salt species.
            !
            assmr = real(xu(il,l + 1,issa) + xu(il,l + 1,issc), kind=REAL64)
            aconvf = real((beta * zrhol + (1. - beta) * zrhoh) &
                     /(alwcvmr(il,l) * ycom3l), kind=REAL64)
            !
            !            *** initial guess for ph.
            !
            !              initial molarities in cloud water.
            !
            alwcvmr_8 = real(alwcvmr(il,l) , kind=REAL64)
            amso3 = 0.0d0                  ! so3(2-)
            amnh4 = agtnh3 /alwcvmr_8      ! nh4(+)
            amno3 = agthno3/alwcvmr_8      ! no3(-)
            amso4 = agtso4 /alwcvmr_8      ! so4(2-)
            !
            !              calculate molarities of sea salt species assuming a typical
            !              composition of sea water. no anions other than sulphate and
            !              chloride are considered. all cations, except h+, are lumped
            !              together. the ph of the sea water is assumed to be 8.2.
            !              h+ is accounted for in the ion balance and in the calculation
            !              of hydrogen chlorine in the gas phase.
            !
            amssso4 = 0.077d0 * aconvf/96.058d-03 * assmr
            amsscl = 0.552d0 * aconvf/35.453d-03 * assmr
            amssani = 0.d0
            amsscat = (amsscl + 2.0d0 * amssso4 + amssani) * (1.d0 - 1.048d-08)
            amso4 = amso4 + amssso4
            amcl = amsscl
            amhcl = amsscl * 6.31d-09/achpa(il,l,10)
            agthcl = (amsscl + amhcl) * alwcvmr_8
            !              agthcl=amsscl*alwcvmr_8
            !
            !              initial guess h+ molarity from initial ion molarities.
            !
            adelta = amno3 + 2.0d0 * (amso4 + amso3) + amcl + amssani - amnh4 &
                     - amsscat
            afoh = 1.d-14
            amh = 0.5d0 * ( adelta + sqrt(adelta ** 2 + 4.d0 * (afoh &
                  + achpa(il,l,2) * agtso2 + achpa(il,l,5) * agtco2)) )
            amh = max(min(amh,opem1),opem10)
            !
            !              equilibrium parameters for soluble species.
            !
            atval = achpa(il,l,1) + achpa(il,l,2)/amh + achpa(il,l,3) / amh ** 2
            afras = 1.d0/( 1.d0 + alwcvmr_8 * atval)
            afnh4 = 1.d0/( 1.d0 + agtnh3/(1./achpa(il,l,9) + alwcvmr_8 * amh) )
            afno3 = agthno3/( 1.d0/achpa(il,l,8) + alwcvmr_8/amh)
            !
            !              first iteration h+ molarity calculation.
            !
            afcl = agthcl/( 1.0d0/achpa(il,l,10) + alwcvmr_8/amh)
            afhso = agtso2 * afras * achpa(il,l,2)
            afco3 = agtco2 * achpa(il,l,5)
            amso3 = ( agtso2 * afras * achpa(il,l,3) )/amh ** 2
            adelta = afnh4 * ( 2.d0 * (amso4 + amso3) + amssani - amsscat)
            af1_8 = 4.d0 * afnh4 * (afoh + afco3 + afhso + afno3 + afcl)
            amh = 0.5d0 * ( adelta + sqrt(adelta ** 2 + af1_8))
            amh = max(min(amh,opem1),opem10)
            atval = achpa(il,l,1) + achpa(il,l,2)/amh + achpa(il,l,3)/amh ** 2
            afras = 1.d0/( 1.d0 + alwcvmr(il,l) * atval)
            afnh4 = 1.d0/( 1.d0 + agtnh3/(1./achpa(il,l,9) + alwcvmr_8 * amh) )
            afno3 = agthno3/( 1.d0/achpa(il,l,8) + alwcvmr_8/amh)
            !
            !              second iteration h+ molarity calculation.
            !
            afcl = agthcl/( 1.d0/achpa(il,l,10) + alwcvmr_8/amh)
            afhso = agtso2 * afras * achpa(il,l,2)
            afco3 = agtco2 * achpa(il,l,5)
            amso3 = (agtso2 * afras * achpa(il,l,3))/amh ** 2
            adelta = afnh4 * ( 2.d0 * (amso4 + amso3) + amssani - amsscat)
            af1_8 = 4.d0 * afnh4 * (afoh + afco3 + afhso + afno3 + afcl)
            amh = 0.5d0 * (adelta + sqrt(adelta ** 2 + af1_8))
            amh = max(min(amh,opem1),opem10)
            atval = achpa(il,l,1) + achpa(il,l,2)/amh + achpa(il,l,3) /amh ** 2
            afras = 1.d0/( 1.d0 + alwcvmr_8 * atval)
            amhval(il) = real(amh, kind=real32)
            !
            !              ozone oxidation parameter (in litre-air/mol/sec).
            !
            atvo3 = 1.0d0/( 1.0d0 + alwcvmr_8 * achpa(il,l,7) )
            af1_8 = ( achpa(il,l,11) + achpa(il,l,12)/amh) * afras &
                  * atval * atvo3 * achpa(il,l,7) * alwcvmr_8
            !
            !              hydrogen peroxide oxidation parameter
            !              (in litre-air/mol/sec).
            !
            afrah = 1.0d0/( 1.d0 + alwcvmr_8 * achpa(il,l,6) )
            af2_8 = ( achpa(il,l,13)/(0.1d0 + amh) ) * afras &
                  * achpa(il,l,1) * afrah * achpa(il,l,6) * alwcvmr_8
            !
            !            *** conversion from litre/mol/sec to
            !            *** kg-air/kg-sulphur/sec.
            !
            af1 = real(af1_8, kind=real32) * amr2m
            af2 = real(af2_8, kind=real32) * amr2m
            !
            !            *** conversion to hpa/(sec*m*cloud_base_flx)*kg-air/kg-s,
            !            *** horizontally averaged in grid cell.
            !
            af1 = af1 * afakt
            af2 = af2 * afakt
            !
            !            *** scavenging ratios, i.e. fraction of tracer that
            !            *** is dissolved.
            !
            asrso2 = max( 1.0d0 - afras, zero8)
            asrhpo = max( 1.0d0 - afrah, zero8)
            asro3 = max( 1.0d0 - atvo3, zero8)
            asrnh3 = max(alwcvmr_8 * amh/(1./achpa(il,l,9) + alwcvmr_8 * amh),zero8)
            asrhno = max(alwcvmr_8/(amh/achpa(il,l,8) + alwcvmr_8),zero8)
            asrco2 = max(alwcvmr_8 * achpa(il,l,5)/amh,zero8)
            !
            !            *** scavenging rates.
            !
            ru (il,l,iso4) = asrso4 * c0v(il)
            ru (il,l,iso2) = real(asrso2, kind=real32) * c0v(il)
            ru (il,l,ihpo) = real(asrhpo, kind=real32) * c0v(il)
            rua(il,l,inh3) = real(asrnh3, kind=real32) * c0v(il)
            rua(il,l,ihno3) = real(asrhno, kind=real32) * c0v(il)
            rua(il,l,ico2) = real(asrco2, kind=real32) * c0v(il)
            rua(il,l,io3)  = real(asro3, kind=real32)  * c0v(il)
          end if
          !
          !          *** updraft tracer concentrations for additional species.
          !
          xua(il,l,inh3) = (xga(il,l,inh3) + (xua(il,l + 1,inh3) - &
                           xga(il,l,inh3)) * atmp)/ &
                           (1. + rua(il,l,inh3) * facv(il))
          xua(il,l,ihno3) = (xga(il,l,ihno3) + (xua(il,l + 1,ihno3) - &
                            xga(il,l,ihno3)) * atmp)/ &
                            (1. + rua(il,l,ihno3) * facv(il))
          xua(il,l,ico2) = (xga(il,l,ico2) + (xua(il,l + 1,ico2) - &
                           xga(il,l,ico2)) * atmp)/ &
                           (1. + rua(il,l,ico2) * facv(il))
          xua(il,l,io3)  = (xga(il,l,io3) + (xua(il,l + 1,io3) - &
                           xga(il,l,io3)) * atmp)/ &
                           (1. + rua(il,l,io3) * facv(il))
          !
          !          *** updraft tracer concentrations for reactive species.
          !          *** no chemical sources/sinks are assumed for the
          !          *** pathological :: case that entrainment equals detrainment.
          !
          if ( ((af1 * xua(il,l,io3) + af2 * hpot) * so2t) > 0. &
              .and. (.5 * (t(il,l) + t(il,l + 1))) > 273. &
              .and. facv(il) /= 0. ) then
            fact = 1. + facv(il) * (ru(il,l,iso2) + af1 * xua(il,l,io3))
            ap1 = - (1. + facv(il) * (ru(il,l,iso2) + af1 * xua(il,l,io3) &
                  + af2 * (hpot - so2t)))/(2. * af2 * facv(il) * fact)
            ap2 = so2t/(af2 * facv(il) * fact)
            xu(il,l,iso2) = ap1 + sqrt(ap1 ** 2 + ap2)
            xu(il,l,ihpo) = hpot/(1. + (ru(il,l,ihpo) &
                            + af2 * xu(il,l,iso2)) * facv(il))
            so4a = xu(il,l,iso2) * (af1 * xua(il,l,io3) &
                   + af2 * xu(il,l,ihpo))/euo(il,l)
            xu(il,l,iso4) = (x(il,l,iso4) + so4a + (xu(il,l + 1,iso4) &
                            - x(il,l,iso4) - so4a) * atmp) &
                            /(1. + ru(il,l,iso4) * facv(il))
            fact = xu(il,l,iso2) * mbc(il) * dz(il,l) * dsr(il,l)/dp(il,l)
            sc(il,l,ihpo) = - af2 * xu(il,l,ihpo) * fact
            sc(il,l,iso2) = - (af1 * xua(il,l,io3) + af2 * xu(il,l,ihpo)) &
                            * fact
            sc(il,l,iso4) = - sc(il,l,iso2)
          else
            xu(il,l,iso2) = so2t/(1. + ru(il,l,iso2) * facv(il))
            xu(il,l,ihpo) = hpot/(1. + ru(il,l,ihpo) * facv(il))
            xu(il,l,iso4) = so4t/(1. + ru(il,l,iso4) * facv(il))
          end if
          !
          xu(il,l,iso2) = max(xu(il,l,iso2),zero)
          xu(il,l,iso4) = max(xu(il,l,iso4),zero)
          xu(il,l,ihpo) = max(xu(il,l,ihpo),zero)
        end if ! switch_pla
      end if
    end do ! loop 240
    !
    !        *** updraft tracer concentrations for tracers that
    !        *** do not undergo chemical reactions but are affected
    !         *** by scavenging.
    !
    do n = 1,ntrac
      if (.not. switch_pla) then
        krit1 = modl_tracers(n)%cch /= 0 .and. &
                (n /= iso2 .and. n /= iso4 .and. n /= ihpo)
        krit2 = modl_tracers(n)%cch == - 1
      else
        krit1 = modl_tracers(n)%cch /= 0
        krit2 = modl_tracers(n)%cch == - 1 .or. n == ihpo
      end if
      if (krit1) then
        if (krit2) then
          rufac = asrphob
        else
          rufac = asrso4
        end if
        !
        do il = il1g,il2g
          if (updraft_cond(il, l)) then
            ru(il,l,n) = rufac * c0v(il)
            xu(il,l,n) = (x(il,l,n) + (xu(il,l + 1,n) - x(il,l,n)) * atmpv(il))/ &
                         (1. + ru(il,l,n) * facv(il))
            xu(il,l,n) = max(xu(il,l,n),zero)
          end if
        end do ! loop 245
      end if
    end do ! loop 247
    !
    if (switch_gas_chem) then
    ! Updraft tracer concentrations for the soluble gas-phase
    ! chemical species that are assigned itrcch=0.
      do n = 1, jpwetr
        ndx = irnpos(n)
        do il = il1g, il2g
          if (updraft_cond(il, l)) then
            ru(il,l,ndx) = aqfrac(il,l,n) * c0v(il)
            xu(il,l,ndx) = (x(il,l,ndx) + (xu(il,l+1,ndx)-x(il,l,ndx))  &
                         * atmpv(il)) / (1.0+ru(il,l,ndx) * facv(il))
            xu(il,l,ndx) = max(xu(il,l,ndx), zero)
          endif
        enddo
      enddo
    endif

    !
    !      *** diagnostic calculations for ph.
    !
    if (lsvchem .and. (.not. switch_pla)) then
      do il = il1g,il2g
        if (amhval(il) > 1.e-20) then
          phdrow(ideep(il),l) = - log10(amhval(il))
        else
          phdrow(ideep(il),l) = 0.
        end if
      end do ! loop 250
    end if
  end do ! loop 260
  !
  !     *** convert scavenging rates to kg/kg/sec.
  !
  do n = 1,ntrac
    if (modl_tracers(n)%cch /= 0) then
      do l = msg + 1,ilev
        do il = il1g,il2g
          ru(il,l,n) = ru(il,l,n) * mbc(il) * dz(il,l) * xu(il,l,n) * dsr(il,l) &
                       /dp(il,l)
        end do
      end do ! loop 280
    end if
  end do ! loop 285
  !
  if (switch_gas_chem) then
  ! Convert scavenging rates to kg/kg/sec for soluble gas-phase chem species.
    do n = 1, jpwetr
      ndx = irnpos(n)
      do l = msg+1, ilev
        do il = il1g, il2g
          ru(il,l,ndx) = ru(il,l,ndx) * mbc(il) * dz(il,l)   &
                       * xu(il,l,ndx) * dsr(il,l) / dp(il,l)
        enddo
      enddo
    enddo
  endif
  !
  !     *** flux of tracers into the downdraft due to evaporation
  !     *** of rain (units kg/m**2/sec).
  !
  sumdx(:, :) = 0.0
  do n = 1,ntrac
    if (modl_tracers(n)%cch /= 0) then
      do l = ilev - 1,msg + 2, - 1
        do il = il1g,il2g
          if (updraft_cond(il, l)) then
            sumdx(il,n) = sumdx(il,n) + wrk(il) * ru(il,l,n) * 100. * dp(il,l) &
                          /(dsr(il,l) * grav)
          end if
        end do
      end do ! loop 300
    end if
  end do ! loop 320
  !
  if (switch_gas_chem) then
  ! Perform the same calculation of tracer fluxes into the downdraft for
  ! the soluble gas-phase chemistry species.
    do n = 1, jpwetr
      ndx = irnpos(n)

      do l = ilev-1, msg+2, -1
        do il = il1g, il2g
          if (updraft_cond(il, l)) then
            sumdx(il,ndx) = sumdx(il,ndx) + wrk(il) * ru(il,l,ndx) *  &
                            100.0 * dp(il,l) / (dsr(il,l)*grav)
          endif
        enddo
      enddo

    enddo
  endif
  !
  !     *** tracer tendency in the subcloud-layer due to production
  !     *** in the downdraft (units kg/kg/sec).
  !
  do n = 1,ntrac
    if (modl_tracers(n)%cch /= 0) then
      do il = il1g,il2g
        l = mx(il)
        sumdx(il,n) = sumdx(il,n) * grav * dsr(il,l)/(100. * dp(il,l))
      end do ! loop 350
    end if
  end do ! loop 360
  !
  if (switch_gas_chem) then
  ! Perform the same calculation of tracer tendency in the sub-cloud layer
  ! for the gas-phase chemistry species.
    do n = 1, jpwetr
      ndx = irnpos(n)
      do il = il1g, il2g
        l = mx(il)
        sumdx(il,ndx) = sumdx(il,ndx) * grav * dsr(il,l) / (100.0 * dp(il,l))
      enddo
    enddo
  endif
  !
  !     * tracer downdraft properties.
  !
  do n = 1,ntrac
    do il = il1g,il2g
      if (eps0(il) > 0.) then
        xd(il,jd(il),n) = x(il,jd(il) - 1,n)
      end if
    end do
  end do ! loop 910
  !
  do j = msg+2, ilev
     do il = il1g, il2g
        if (downdraft_cond(il, j)) then
           atmp3d(il,j) = mdo(il, j-1) / mdo(il,j)
        end if
     end do
  end do
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do j = msg + 2,ilev
        do il = il1g,il2g
          if (downdraft_cond(il, j)) then
            xd(il,j,n) = x(il,j - 1,n) + (xd(il,j - 1,n) - x(il,j - 1,n)) &
                         * atmp3d(il,j)
          end if
        end do
      end do ! loop 920
    end if
  end do ! loop 922
  do n = iu,iv
    do il = il1g,il2g
      if (eps0(il) > 0.) then
        xda(il,jd(il),n) = xga(il,jd(il) - 1,n)
      end if
    end do
  end do ! loop 930
  !
  if (lstag) then
     do j = msg + 2,ilev
        do il = il1g,il2g
           if (downdraft_cond(il, j)) then
              velwgt(il,j,1)=(pstag(il,j)-pfstag(il,j))/(pstag(il,j)-pstag(il,j-1))
              velwgt(il,j,2)=(pfstag(il,j)-pstag(il,j-1))/(pstag(il,j)-pstag(il,j-1))
           end if
        end do
     end do
  !
  !  * Unperturbed wind in downdraft.
  !
    do n = iu,iv
       do j = msg + 2,ilev
          do il = il1g,il2g
             if (downdraft_cond(il, j)) then
                wrkxa(il,j-1,n)=velwgt(il,j,1)*xga(il,j,n)+velwgt(il,j,2)*xga(il,j-1,n)
                xda(il,j,n)=wrkxa(il,j-1,n)*(1.-atmp3d(il,j))+xda(il,j-1,n)*atmp3d(il,j)
             end if
          end do
       end do
    end do ! loop 940
  !
  !  * Wind in downdraft from pressure gradient force perturbation.
  !
    do n = iu,iv
       do j = msg + 2,ilev
          do il = il1g,il2g
             if (downdraft_cond(il, j)) then
                xda(il,j,n)=wrkxa(il,j-1,n)*(1.-atmp3d(il,j))+xda(il,j-1,n)*atmp3d(il,j)
             end if
          end do
       end do
    end do ! loop 941
    !
 else
  !
  !  * Unperturbed wind in downdraft.
  !
    do n = iu,iv
       do j = msg + 2,ilev
          do il = il1g,il2g
             if (downdraft_cond(il, j)) then
                xda(il,j,n)=xga(il,j-1,n)+(xda(il,j-1,n)-xga(il,j-1,n))*atmp3d(il,j)
              end if
          end do
       end do
    end do ! loop 940
  !
  !  * Wind in downdraft from pressure gradient force perturbation.
  !
    do n = iu,iv
       do j = msg + 2,ilev
          do il = il1g,il2g
             if (downdraft_cond(il, j)) then
                xda(il,j,n) = ccd * xga(il,j - 1,n) + (1. - ccd) * xda(il,j,n)
             end if
          end do
       end do
    end do ! loop 941
    !
 end if
  !
  !     * update tracer tendencies.
  !
  call xtend5(dudt,dvdt,xga,xua,xda,dxdt,x,xu,xd, &
              sc,ru,mu,md,dsr,sumdx,dp,pfg,p, &
              pressg,mbc,ambcor,jb,jt,mx,dt,grav,rog, &
              ilg,ilev,il1g,il2g,msg,iu,iv,ntrac,ntra_cnv, &
              lstag,pstag,pfstag)
  !
  !     * ensure positiveness by scaling of production and loss rates.
  !
  afs = 1. - 1.e-7
  do n = 1,ntrac
    do il = il1g,il2g
      sumdx(il,n) = 1.
    end do
  end do ! loop 520
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do l = msg + 1,ilev
        do il = il1g,il2g
          if (dxdt(il,l,n) < 0. ) then
            acort = - (afs * (x(il,l,n) + dxdt(il,l,n) * dt)) &
                    /(dxdt(il,l,n) * dt)
            sumdx(il,n) = max(min(sumdx(il,n),acort),zero)
          end if
        end do
      end do ! loop 526
    end if
  end do ! loop 527
  do n = 1,ntrac
    if (modl_tracers(n)%phs > 0) then
      do l = msg + 1,ilev
        do il = il1g,il2g
          dxdt(il,l,n) = dxdt(il,l,n) * sumdx(il,n)
          ru  (il,l,n) = ru  (il,l,n) * sumdx(il,n)
          sc  (il,l,n) = sc  (il,l,n) * sumdx(il,n)
        end do
      end do ! loop 620
    end if
  end do ! loop 600
  !
  if (kchem) then
    !
    !      *** chemical production rates (in kg-s/m**2/sec).
    !
    xsrc(il1g:il2g,:) = 0.
    do n = 1,ntrac
      do l = msg + 1,ilev
        do il = il1g,il2g
          fact = 100. * dp(il,l)/(dsr(il,l) * grav)
          xsrc(il,n) = xsrc(il,n) + sc(il,l,n) * fact
        end do
      end do
    end do ! loop 370
    !
    !      *** wet deposition (in kg-s/m**2/sec).
    !
    xsnk(il1g:il2g,:) = 0.
    do n = 1,ntrac
      do l = ilev - 1,msg + 2, - 1
        do il = il1g,il2g
          if (updraft_cond(il, l)) then
            fact = (1. - wrk(il)) * 100. * dp(il,l)/(dsr(il,l) * grav)
            xsnk(il,n) = xsnk(il,n) + ru(il,l,n) * fact
          end if
        end do
      end do
    end do ! loop 310
  end if
  !
  return
end subroutine contra9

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
!! Changes made before git 2018 and git version control can be found \ref contra9_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="contra9_change_log">Changelog for contra9</caption>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                  <th>User</th>                      <th><b>Comments</b></th>		   						   </tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 01/2018</td>          <td>M. Lazare</td>                 		<td> Bugfixes to handle cases where euo~duo.				   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2015</td>          <td>K.von Salzen</td>              		<td> New routine for gcm18:						   </br>
!!                                 				    			- Scavenging now allowed for so2.					   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 20/2013</td>          <td>K.von Salzen <br> M. Lazare</td>              <td> Previous version contra8 for gcm17:				   	   <br>
!!                            							   		- Add support for pla.						   <br>
!!                            							   		- Cosmetic cleanup of loop numbers.				   <br>
!!                                 							  	- Remove "ISULF", including call.				   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 30/2012</td>          <td>M. Lazare</td>                 		<td> Previous version contra7 for gcm16:			   </br>
!!                                 							- ccu,ccd decreased from 0.55 to zero.				   </br>
!!                                 							- Calls new xtend5.						   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2012</td>          <td>M. Lazare <br> K.von Salzen</td> 		<td>Previous version contra6 for gcm15i:			   </br>
!!                    		   							    - Calls new xtend4.						   </br>
!!                    		   							    - Explicit source/sink terms.				   </br>
!!                    		   							    - Revised diagnostic fields.				   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>July 15/2009</td>          <td>M. Lazare <br> K.von Salzen</td>                <td> Bugfix to tracer dimension for 						   </br>
!!											     input array "X" (ntrac instead of ntra_cnv).
!!											     Cosmetic only for non-scm because we pass by address not value.		   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2009 </td>          <td>M. Lazare <br> K.von Salzen</td>                <td> Previous version contra5 for gcm15h:			   <br>
!!                    		   							      Accuracy restriction on calculation			   </br>
!!                    		   							      of facv to handle 0/0 unusual case.			   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 18/2007</td>          <td>M. Lazare <br> K.von Salzen</td>                 <td> Previous version contra4 for gcm15g:			   <br>
!!                    		   							      Add calculations for diagnostic field wdd4row.		   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 23/2006</td>          <td>M. Lazare <br> K.von Salzen</td>                 <td> Previous version contra3 for gcm15f:			   <br>
!!                    		   							      - Various changes to avoid pathalogical			   </br>
!!                                   								cases for small values in 32-bit			   </br>
!!                                   								mode, particularily in definition of "ATMP".		   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>July  30/2006</td>          <td>M. Lazare</td>                 		      <td>
!!											    - c0fac now passed in from convection		   	   </br>
!!                    		   							      driver, to ensure consistent useage			   </br>
!!                                   							      in cldprp and contra.			   		   </td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 15/2006</td>          <td>M. Lazare</td> 			 <td><ul><li>"ZERO","ONE","OPEM1","OPEM10" data constants added and used in calls to intrinsics.	   </li>
!!                    		   							 <li> Explicit source/sink terms.				   				   </li>
!!                    		   							 <li> Revised diagnostic fields.				   			           </ul></td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 13/2005</td>          <td>K.von Salzen</td>                 		 <td> Previous version contra2 for gcm15d/e:							<br>
!!                                   								- Adds code for momentum, including 							</br>
!!                                     								calling revised xtend2 and passing 							</br>
!!                                     								in edo from new cldprp9.		   						</td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 14/2004</td>          <td>M. Lazare <br> K.von Salzen</td>              	<td> Previous version contra for gcm15b/c							</td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sept. 18/2000</td>          <td>K.von Salzen</td>                 		<td> Original version based on narcm code.				   			</td></tr>
!!<!-------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
