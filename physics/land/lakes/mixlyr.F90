!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine mixlyr(dtemp,q0,nlak,ustar,il1,il2,ilg,nlakmax, &
                  hdpth,tke,delu,fqu,bflx,diss,expw,qstar, &
                  fshear,fentra,hlak,llak,gred,tran, &
                  cq1a,cq1b,cq2a,cq2b,cq3a,cq3b,rhomix, &
                  lstar,qsens,qevap,lkiceh)
  !=======================================================================
  !     * may 30/18 - m.mackay.   remove xit,-1 call due to change in tsolvl.
  !     * feb 3/12  - m.mackay.   suppress buoyancy production under ice
  !     *
  !     * mar 9/09  - m.mackay.   compute bflx using rho instead of rho0
  !     *                         in hcpw
  !     * nov 15/07 - m.mackay.   thermocline tke leakage added
  !     *
  !     * oct  5/07 - m.mackay.   limit set on maximum deepening allowed
  !     *                         in one timestep
  !     * oct  1/07 - m.mackay.   bflx modified to include skin thickness
  !     *
  !     * mar 15/07 - m.mackay.   computes lake mixed layer depth, tke
  !     *
  !
  implicit none
  !
  ! ----* global lake variables *---------------------------------------
  !
  integer, intent(in) :: nlakmax !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg) :: nlak !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: qstar !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: q0 !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: expw !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: dtemp !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: hdpth !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: tke !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: delu !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: diss !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: bflx !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: fqu !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: fshear !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: fentra !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: hlak !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: llak !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: gred !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: tran !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: rhomix !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: lkiceh !< Variable description\f$[units]\f$
  !
  ! ----* input fields *------------------------------------------------
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  real, intent(in),dimension(ilg) :: ustar !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq1a !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq1b !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq2a !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq2b !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq3a !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: cq3b !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: lstar !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: qsens !< Variable description\f$[units]\f$
  real, intent(in),dimension(ilg) :: qevap !< Variable description\f$[units]\f$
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
  ! ----* common blocks *------------------------------------------------
  !
  real :: delt
  real :: tfrez
  real :: rgas
  real :: rgasv
  real :: grav
  real :: sbc
  real :: vkc
  real :: ct
  real :: vmin
  real :: hcpw
  real :: hcpice
  real :: hcpsol
  real :: hcpom
  real :: hcpsnd
  real :: hcpcly
  real :: sphw
  real :: sphice
  real :: sphveg
  real :: sphair
  real :: rhow
  real :: rhoice
  real :: tcglac
  real :: clhmlt
  real :: clhvap
  real :: delta
  real :: cgrav
  real :: ckarm
  real :: cpd
  real :: as
  real :: asx
  real :: ci
  real :: bs
  real :: beta
  real :: factn
  real :: hmin
  real :: tkecn
  real :: tkecf
  real :: tkece
  real :: tkecs
  real :: hdpthmin
  real :: tkemin
  real :: delmax
  real :: delmin
  real :: emsw
  real :: delzlk
  real :: delskin
  real :: dhmax
  real :: tkecl
  real :: dumax
  common /class1/ delt,tfrez
  common /class2/ rgas,rgasv,grav,sbc,vkc,ct,vmin
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /lakecon/ tkecn,tkecf,tkece,tkecs,hdpthmin, &
                  tkemin,delmax,delmin,emsw,delzlk,delskin,dhmax, &
                  tkecl,dumax
  !
  ! ----* local variables *--------------------------------------------
  !
  integer :: i
  integer :: j
  real :: cn
  real :: cf
  real :: ce
  real :: cs
  real :: c1
  real :: qh
  real :: qint
  real :: qterm
  real :: tke1
  real :: tke2
  real :: denom
  real :: dpthmax
  real :: mol
  real :: h2
  real :: ti
  real :: umax
  real :: hdpth_old
  real :: tke_old
  real :: delu_old
  real :: g
  real :: depth
  real :: cl
  real :: deltadu
  real :: lterm
  real,dimension(ilg) :: dhdt
  !
  ! ----* local parameters *--------------------------------------------
  !
  cn = tkecn
  cf = tkecf
  ce = tkece
  cs = tkecs
  cl = tkecl
  g = grav
  !
  !=======================================================================
  do i = il1,il2
    !-----------------------------------------------------------------------
    hdpth_old = hdpth(i)
    tke_old = tke(i)
    delu_old = delu(i)
    !
    !=======================================================================
    ! mean mixing layer tke
    !-----------------------------------------------------------------------
    ! (1) buoyancy flux
    !
    lterm = lstar(i) - qsens(i) - qevap(i)
    depth = hdpth_old + delskin
    qh = qstar(i) * ( cq1a(i) * exp( - cq1b(i) * depth) + &
         cq2a(i) * exp( - cq2b(i) * depth) + &
         cq3a(i) * exp( - cq3b(i) * depth) )
    qint = (2. * qstar(i)/depth) * &
           ( (cq1a(i)/cq1b(i)) * (exp( - cq1b(i) * depth) - 1.) &
           + (cq2a(i)/cq2b(i)) * (exp( - cq2b(i) * depth) - 1.) &
           + (cq3a(i)/cq3b(i)) * (exp( - cq3b(i) * depth) - 1.) )
    qterm = qstar(i) + qh + qint
    !      IF (QTERM < 0.)   CALL XIT('MIXLYR',-1)

    bflx(i) = 0.5 * depth * (g * expw(i)/(sphw * rhomix(i))) * &
              ( - lterm - qterm)                    ! m3/s3
    !----------
    ! suppress buoyancy production under ice
    !
    if (lkiceh(i) > 0.0) then
      bflx(i) = 0.0
    end if

    !-----------------------------------------------------------------------
    ! (2) mechanical forcing
    !
    fqu(i) = 0.5 * cn * cn * cn * ustar(i) * ustar(i) * ustar(i)      ! m3/s3

    !-----------------------------------------------------------------------
    ! (3) dissipation and transport of tke to thermocline
    !       (tendency in tke due to dissipation and transport)
    !
    diss(i) = 0.5 * ce * sqrt(tke_old * tke_old * tke_old)   ! m3/s3
    tran(i) = 0.5 * cf * sqrt(tke_old * tke_old * tke_old)   ! m3/s3

    !-----------------------------------------------------------------------
    ! (4) tke (m2/s2)
    !
    !-- forced tendency
    tke1 = (2.0 * delt/hdpth_old) * ( fqu(i)  + bflx(i) )

    !-- dissipation and transport tendency
    !-- solved analytically using hdpth_old for mld
    c1 = (ce + cf)/hdpth_old
    tke2 = (1.0/( (0.5 * c1 * delt) + (1.0/sqrt(tke_old)) )) &
           * (1.0/( (0.5 * c1 * delt) + (1.0/sqrt(tke_old)) )) - tke_old

    tke(i) = tke_old + tke1 + tke2
    !
    !=======================================================================
    ! mixing layer depth (hdpth) and tendency (dhdt)
    !
    denom = tke_old - cs * delu_old * delu_old + expw(i) * g * hdpth_old * dtemp(i)
    if (abs(denom) <= 1.e-10) then
      if (abs(dtemp(i)) > 1.e-10) then
        ! *** set h to shear penetration depth (pollard et al 1973) ****
        ! --need to add correction from spigel at al 1986
        hdpth(i) = cs * delu_old * delu_old/(expw(i) * g * dtemp(i))
        !         print*, "reset to shear penetration depth=========: ",hdpth(i)
      else
        hdpth(i) = hdpth_old
      end if
    else
      hdpth(i) = hdpth_old + &
                 delt * ((cf - cl) * sqrt(tke_old * tke_old * tke_old))/denom
    end if
    !
    ! *** limit deepening to a maximum of dhmax in 1 timestep
    !
    if ( (hdpth(i) - hdpth_old) > dhmax) then
      hdpth(i) = hdpth_old + dhmax
    end if

    dpthmax = nlak(i) * delzlk
    hdpth(i) = min(max(hdpth(i),hdpthmin),dpthmax)
    dhdt(i) = (hdpth(i) - hdpth_old)/delt

    !-----------------------------------------------------------------------
    ! mixed layer retreat following rayner (1980)
    !
    if (tke(i) <= tkemin) then
      tke(i) = tkemin
      if ( - bflx(i) >= 1.0e-15) then
        mol = - hdpth_old * fqu(i)/bflx(i)   ! monin-obukhov length
        ! mdm     hdpth(i)=max(hdpthmin,mol)
        hdpth(i) = min(max(mol,hdpthmin),dpthmax)
      else
        hdpth(i) = hdpthmin
      end if
      if (hdpth(i) <= 0.)   call xit('MIXLYR', - 2)
      dhdt(i) = 0.0
      delu(i) = 0.0
    end if

    !=======================================================================
    ! shear production and entrainment fluxes diagnostic
    !
    fshear(i) = 0.5 * cs * delu_old * delu_old * dhdt(i)
    fentra(i) = 0.5 * expw(i) * g * hdpth_old * dtemp(i) * dhdt(i)
    !
    !=======================================================================
    ! mean mixing layer momentum (delu)
    !
    delu(i) = delu_old + delt * (  (ustar(i) * ustar(i)/hdpth_old) &
              - (dhdt(i) * delu_old/hdpth_old) )
    delu(i) = max(delu(i),0.)
    deltadu = delu(i) - delu_old
    if (deltadu > dumax) then
      delu(i) = delu_old + dumax
    end if
    !
    !-----------------------------------------------------------------------
    ! reset delu if maximum value reached
    ! (eg spigel and imberger, 1980; spigel et al 1986)
    !
    h2 = hlak(i) - hdpth(i)
    if (h2 >= 1.0e-12 .and. gred(i) > 0.0) then
      ti = 2.0 * llak(i)/(sqrt(gred(i) * hdpth(i) * h2/hlak(i)))
    else
      ti = 0.0
    end if
    umax = ustar(i) * ustar(i) * ti/(4.0 * hdpth(i))
    if (delu(i) >= umax) then
      delu(i) = 0.0
    end if
    !-----------------------------------------------------------------------
  end do ! loop 100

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
