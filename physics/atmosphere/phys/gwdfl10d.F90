!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gwdfl10d(urow,vrow,th,tf,tsg,env,gc,sgj,shj,dsgj, &
                    shtxkj,shxkj,utendgw,vtendgw, &
                    rgas,rgocp,ztmst,ilev,lrefp,il1,il2,ilg,idamp, &
                    lonsl,lmam,dampfac,envelop,ifizgwd, &
                    ugrow,vgrow,usrow,vsrow,unotnd,vnotnd)
  !
  !     * oct 02/2007 - m.lazare.  "COSMETIC" change to pass in and
  !     *                          use advective timescale ("ZTMST")
  !     *                          rather than "DELT", to work for both
  !     *                          spectral model (2.*delt) or gem (delt).
  !     *                          thus, "DEUX" can be removed.
  !     * jun 30/2006 - m.lazare.  previous version gwdfl10c for gcm15f.
  !     *                          input wind fields are now {urow,vrow}
  !     *                          instead of {u,v}, in conjunction with
  !     *                          change to define {urow,vrow} in the
  !     *                          physics driver such that possibly
  !     *                          convert from native real :: to real(8).
  !     *                          also cleaner and more user-friendly.
  !     *                          in addition, initialization to zero
  !     *                          of {utendgw,vtendgw} removed since now
  !     *                          done explicitly in physics).
  !
  implicit none
  real :: bvf
  real :: bvfb
  real :: denom
  real :: dfac
  real :: dflxm
  real :: dflxp
  real :: dmpscal
  real :: dttdsf
  real :: eta
  real :: flonsl
  real :: grav
  real :: hmin
  real :: hscal
  real :: hsq
  real :: hsqmax
  integer :: i
  integer, intent(inout) :: idamp
  integer, intent(inout) :: ifizgwd
  integer :: il
  integer, intent(inout) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer :: ilevm
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: j
  integer :: k
  integer :: l
  integer :: len
  integer :: lengw
  integer, intent(inout) :: lonsl
  integer :: lref
  integer :: lrefm
  integer, intent(inout) :: lrefp
  integer :: nlatj
  real :: qvc
  real :: qvcrit
  real :: ratio
  real, intent(inout) :: rgas  !< Ideal gas constant for dry air \f$[J kg^{-1} K^{-1}]\f$
  real, intent(inout) :: rgocp  !< Ideal gas constant divided by heat capacity for dry air \f$[unitless]\f$
  real :: sigb
  real :: taufac
  real :: tendfac
  real :: un
  real :: v0
  real :: velmod
  real :: velrat
  real :: veltan
  real :: vmin
  real :: wind
  real :: zero
  real :: zscht
  real :: zspong
  real, intent(inout) :: ztmst

  !     * lrefp is the index of the model level below the reference level

  !     * i/o arrays passed from main.

  real, intent(inout), dimension(ilg,ilev) :: urow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: tf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: tsg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: utendgw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendgw !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: env !< Variable description\f$[units]\f$

  !     * vertical positionning arrays.

  real, intent(in), dimension(ilg,ilev) :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shtxkj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: shxkj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$

  !     * logical :: switches to control roof drag and envelop gw drag.

  logical, intent(in) :: dampfac !< Variable description\f$[units]\f$
  logical, intent(in) :: envelop !< Variable description\f$[units]\f$
  !
  !     * arrays to calculate component tendencies
  !     * (only used if ifizgwd=1).
  !
  real, intent(inout), dimension(ilg,ilev) :: ugrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: usrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vsrow !< Variable description\f$[units]\f$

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

  !     * internal work arrays.

  !     * initial wind profiles used in subsequent calculations
  !     * before {urow,vrow} get updated.

  real, dimension(ilg,ilev) :: u
  real, dimension(ilg,ilev) :: v

  !     * others.

  real, dimension(ilg,ilev) :: tau
  real, dimension(ilg,ilev) :: bvfreqg
  real, dimension(ilg,ilev) :: veln
  real, dimension(ilg) :: ub
  real, dimension(ilg) :: vb
  real, dimension(ilg) :: frb
  real, dimension(ilg) :: denofac
  real, dimension(ilg) :: vmodb
  real, dimension(ilg) :: dnswtch
  real, dimension(ilg,ilev) :: depfac
  real, dimension(ilg) :: hitesq
  real, dimension(ilg) :: depfacr
  real, dimension(ilg) :: ampbsq
  real, dimension(ilg) :: frmax
  real, dimension(ilg) :: denfac
  real, dimension(ilg,ilev) :: tfg
  real, dimension(ilg,ilev) :: utend
  real, dimension(ilg,ilev) :: vtend
  real, dimension(ilg,ilev) :: dgw
  real, dimension(ilg,ilev) :: dgwg
  real, dimension(ilg) :: drag

  real, dimension(ilg,ilev) :: umean
  real, dimension(ilg,ilev) :: vmean
  real, dimension(ilg,ilev) :: dzav
  real, dimension(ilev) :: usum
  real, dimension(ilev) :: vsum
  real, dimension(ilev) :: dsum
  real, dimension(ilg,ilev) :: utspng
  real, dimension(ilg,ilev) :: vtspng
  real, intent(inout), dimension(ilg,ilev) :: unotnd
  real, intent(inout), dimension(ilg,ilev) :: vnotnd
  !
  logical, intent(inout) :: lmam  !< Switch to use MAM (.true. = use, .false. = don't use) \f$[unitless]\f$

  !     * constants values defined in data statement are :

  !     * vmin     = miminum wind in the direction of reference level
  !     *            wind before we consider breaking to have occured.
  !     * dmpscal  = damping time for gw drag in seconds.
  !     * qvcrit   = threshold wind speed above which roof drag is
  !     *            initiated.
  !     * taufac   = 1/(length scale).
  !     * hmin     = miminum envelope height required to produce gw drag.
  !     * v0       = value of wind that approximates zero.

  data    vmin  /    2.0 /, v0       / 1.e-10 /, qvc / 110.0 /, &
         taufac/ 1.0e-5 /, hmin     /   10.0 /, &
         zero  /    0.0 /, un       /    1.0 /, &
         grav  /9.80616 /, dmpscal  / 6.5e+6 /
  !-----------------------------------------------------------------------
  !     * reset qvcrit to lower value if in spinup period.
  !
  if (idamp == 1) then
    qvcrit = 70.
  else
    qvcrit = qvc
  end if
  !
  ilevm = ilev - 1
  len   = il2 - il1 + 1
  lref  = lrefp - 1
  lrefm = lrefp - 2

  !     * vmod is the reference level wind and ( ub, vb)
  !     * ARE IT'S UNIT VECTOR COMPONENTS.

  do i = il1,il2
    ub(i)    = u(i,lref)
    vb(i)    = v(i,lref)
    vmodb(i) = sqrt (ub(i) ** 2 + vb(i) ** 2)
    vmodb(i) = max (vmodb(i), un)
    ub(i)    = ub(i)/vmodb(i)
    vb(i)    = vb(i)/vmodb(i)
  end do ! loop 100

  !     * drag references the points where gw calculations will be done,
  !     * that is (a- if over land, b- if bottom wind > vmin, c- if we
  !     * ask for it and c- if enveloppe height >= hmin)
  !     * drag=1. for points that satisfy the above, else drag=0.

  lengw = 0

  if (envelop) then
    do i = il1,il2
      if (gc(i) == - 1. .and. &
          vmodb(i) > vmin .and. env(i) ** 2 >= hmin) then
        lengw   = lengw + 1
        drag(i) = 1.
      else
        drag(i) = 0.
      end if
    end do ! loop 110
  end if

  !     * initialize necessary arrays.

  do l = 1,ilev
    do i = il1,il2
      u      (i,l) = urow(i,l)
      v      (i,l) = vrow(i,l)
    end do
  end do ! loop 120

  if (lengw == 0)                                        go to 275

  !     * calculate  b v frequency in drag regions

  do l = 2,ilev
    do i = il1,il2
      if (drag(i) == 1.) then
        dttdsf = (th(i,l)/shxkj(i,l) - th(i,l - 1)/ &
                 shxkj(i,l - 1))/(shj(i,l) - shj(i,l - 1))
        dttdsf = min(dttdsf, - 5./sgj(i,l))
        bvfreqg(i,l) = sqrt( - dttdsf * sgj(i,l) * (sgj(i,l) ** rgocp)/rgas) &
                       * grav/tsg(i,l)
      end if
    end do
  end do ! loop 140

  !     * define bvfreq at top and smooth bvfreq.
  !     * define square of wind magnitude relative to reference level.

  do l = 1,ilev
    do i = il1,il2
      if (drag(i) == 1.) then
        if (l == 1) then
          bvfreqg(i,l) = bvfreqg(i,l + 1)
        end if
        if (l > 1) then
          ratio = 5. * log(sgj(i,l)/sgj(i,l - 1))
          bvfreqg(i,l) = (bvfreqg(i,l - 1) + ratio * bvfreqg(i,l)) &
                         /(1. + ratio)
        end if
        veltan = u(i,l) * ub(i) + v(i,l) * vb(i)
        veln(i,l) = max(veltan,v0)
      end if
    end do
  end do ! loop 160

  !     * calculate effective square launching
  !     * height, reference b v frequency, etc.
  !     * env(i) is the sub-grid scale variance field.
  !
  do i = il1,il2
    if (drag(i) == 1.) then
      sigb = sgj(i,lref)
      bvfb = bvfreqg(i,lref)
      hsqmax =    (vmodb(i)/bvfb) ** 2
      hsq = min(4. * env(i) ** 2,hsqmax/2.)
      hscal = rgas * tf(i,lref)/grav
      dfac = bvfb * sigb * vmodb(i)/hscal
      ampbsq(i) = dfac
      hitesq(i) = hsq
    end if
  end do ! loop 200

  !     * calculate terms from the bottom-up.

  do l = lref,1, - 1
    do i = il1,il2
      if (drag(i) == 1.) then
        wind = veln(i,l)
        bvf = bvfreqg(i,l)
        hscal = rgas * tf(i,l)/grav
        hsqmax = 0.5 * (wind/bvf) ** 2
        if (veln(i,l) < un)   hsqmax = zero
        dfac = bvf * sgj(i,l) * wind/hscal
        ratio = ampbsq(i)/dfac
        hsq = min(ratio * hitesq(i),hsqmax)
        hitesq(i) = hsq
        ampbsq(i) = dfac
        tau(i,l)  = taufac * dfac * hsq
      end if
    end do
  end do ! loop 240
  !
  do il = il1,il2
    if (drag(il) == 1.) then
      tau(il,lrefp) = tau(il,lref)
      depfac(il,1) = tau(il,1)
    end if
  end do ! loop 250
  !
  !     * do 3-point smoothing of stress vector.
  !
  do l = 2,lref
    do il = il1,il2
      if (drag(il) == 1.) then
        depfac(il,l) = (.25 * tau(il,l - 1) + &
                       .5 * tau(il,l) + .25 * tau(il,l + 1))
      end if
    end do
  end do ! loop 255
  !
  !     * calculate gw tendencies (top and bottom layers first).
  !     * bottom layer keeps initialized value of zero.
  !     * apply gw drag on (urow,vrow) work arrays to be passed to vrtdfs.
  !
  do i = il1,il2
    if (drag(i) == 1.) then
      depfac(i,lrefp) = depfac(i,lref)
      wind = veln(i,1)
      eta = zero
      dflxp = depfac(i,2) - depfac(i,1)
      !         if (dflxp>zero) eta=un
      dfac = 3. * ztmst * depfac(i,1) * eta/wind
      denom = 2. * dsgj(i,1) + dfac
      tendfac = dflxp/denom
      denfac(i) = dfac * tendfac
      utendgw(i,1) = - tendfac * ub(i)
      vtendgw(i,1) = - tendfac * vb(i)
      urow(i,1) = urow(i,1) + ztmst * utendgw(i,1)
      vrow(i,1) = vrow(i,1) + ztmst * vtendgw(i,1)
    end if
  end do ! loop 260

  do l = 2,lref
    do i = il1,il2
      if (drag(i) == 1.) then
        wind = veln(i,l)
        eta = zero
        dflxp = depfac(i,l + 1) - depfac(i,l)
        dflxm = depfac(i,l) - depfac(i,l - 1)
        !         if (dflxp>zero) eta=un
        dfac = 3. * ztmst * depfac(i,l) * eta/wind
        denom = 2. * dsgj(i,l) + dfac
        tendfac = (dflxp + dflxm + denfac(i))/denom
        denfac(i) = dfac * tendfac
        utendgw(i,l) = - tendfac * ub(i)
        vtendgw(i,l) = - tendfac * vb(i)
        urow(i,l) = urow(i,l) + ztmst * utendgw(i,l)
        vrow(i,l) = vrow(i,l) + ztmst * vtendgw(i,l)
      end if
    end do
  end do ! loop 270

275 continue

  if (ifizgwd /= 0) then

    !       * store orographic gwd adjusted wind to later determine
    !       * its tendency.

    do l = 1,ilev
      do i = il1,il2
        ugrow(i,l) = urow(i,l)
        vgrow(i,l) = vrow(i,l)
      end do
    end do ! loop 280
  end if
  !
  !     * usrow,uvrow contain non-oro gwd tendency
  !     * apply non-oro tendency here
  !
  do l = 1,ilev
    do i = il1,il2
      urow(i,l) = urow(i,l) + ztmst * unotnd(i,l)
      vrow(i,l) = vrow(i,l) + ztmst * vnotnd(i,l)
      utendgw(i,l) = utendgw(i,l) + unotnd(i,l)
      vtendgw(i,l) = vtendgw(i,l) + vnotnd(i,l)
    end do
  end do ! loop 285
  !
  if (ifizgwd /= 0) then

    !       * store non-orographic gwd adjusted wind to later determine
    !       * its tendency.

    do l = 1,ilev
      do i = il1,il2
        usrow(i,l) = urow(i,l)
        vsrow(i,l) = vrow(i,l)
      end do
    end do ! loop 290
  end if

  !     * apply roof drag.

  if (dampfac) then
    if (.not.lmam .or. (lmam .and. idamp == 1)) then
      do l = 1,ilev
        do i = il1,il2
          velmod       = sqrt (urow(i,l) ** 2 + vrow(i,l) ** 2)
          if ((l == 1 .or. sgj(i,l) <= 0.010) .and. velmod > vmin) then
            velrat       = max(velmod/qvcrit - 1.,zero)
            dfac         = velrat/(ztmst)
            denom        = un + ztmst * dfac
            urow(i,l)    = urow(i,l)/denom
            vrow(i,l)    = vrow(i,l)/denom
            utendgw(i,l) = utendgw(i,l) - dfac * urow(i,l)
            vtendgw(i,l) = vtendgw(i,l) - dfac * vrow(i,l)
          end if
        end do
      end do ! loop 310
    else

      !       * calculate number of chained latitudes

      nlatj = il2/lonsl

      !       * initialize zonal mean wind to zero.

      do l = 1,ilev
        do i = il1,il2
          umean(i,l) = zero
          vmean(i,l) = zero
          dzav(i,l)  = zero
        end do
      end do ! loop 602

      !       * calculate zonal mean winds if using nonzonal sponge.
      !       * the use of chained latitudes means that the zonal average
      !       * must be calculated for each latitude.
      !
      zspong = 80.0
      flonsl = float(lonsl)
      do j = 1,nlatj
        do l = 1,ilev
          usum(l) = zero
          vsum(l) = zero
          dsum(l) = zero
          do k = 1,lonsl
            i = (j - 1) * lonsl + k
            usum(l) = usum(l) + urow(i,l)
            vsum(l) = vsum(l) + vrow(i,l)
            zscht   = max( - 7. * log(sgj(i,l)) - zspong,zero)
            dsum(l) = zscht + dsum(l)
          end do ! loop 605
          !
          do k = 1,lonsl
            i = (j - 1) * lonsl + k
            umean(i,l) = usum(l) / flonsl
            vmean(i,l) = vsum(l) / flonsl
            dzav(i,l)  = dsum(l) / flonsl
          end do ! loop 610
        end do ! loop 615
      end do ! loop 620

      !       * use parabolic-shaped profile.

      do l = 1,ilev
        do i = il1,il2
          dfac   = (3.6e-5) * (dzav(i,l)/20.) ** 2
          denom  = 1.0 + ztmst * dfac
          urow(i,l)    = ( urow(i,l) + ztmst * dfac * umean(i,l) ) &
                         / denom
          vrow(i,l)    = ( vrow(i,l) + ztmst * dfac * vmean(i,l) ) &
                         / denom

          !           sponge and evd drag applied on non-zonal wind only.

          utspng(i,l)  =  - dfac * ( urow(i,l) - umean(i,l) )
          vtspng(i,l)  =  - dfac * ( vrow(i,l) - vmean(i,l) )
          utendgw(i,l) = utendgw(i,l) + utspng(i,l)
          vtendgw(i,l) = vtendgw(i,l) + vtspng(i,l)
        end do
      end do ! loop 630

    end if

  end if
  !-----------------------------------------------------------------------------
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
