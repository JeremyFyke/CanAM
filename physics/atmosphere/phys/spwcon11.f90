!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine spwcon11 (fvort,pii)
  !
  !     * jun 05/2013 - j.li/     new version for gcm17+:
  !     *               m.lazare. - "ACTFRC" variable added for semi-
  !     *                           direct effect.
  !     *                         - "HS" changed to be consistent with
  !     *                           what is used else where in code.
  !     * nov 14/2006 - m.lazare. previous version spwcon10 for gcm15f+:
  !     *                         - scope variables using
  !     *                           implicit none.
  !     *                         - epsice removed (only
  !     *                           one active was qmin and
  !     *                           is now defined in trinfo4).
  !     * dec 20/2002 - m.lazare. previous version spwcon9.
  !     * may 17/2000 - m.lazare. previous version spwcon8.

  !     * sets constants for gcm17.
  !
  !     * ilevm = just ilev-1.
  !     *  levs = the number of prognostic moisture levels.
  !     *    sh = sigma value at mid point of thermo. layers.
  !     *   shb = sigma value at base of thermo. layers.
  !     *    ww = earth rotation rate (1/sec).
  !     *     a = earth radius (m).
  !     *  grav = gravity acceleration (m/sec**2).
  !     *  rgas = dry air gas constant (joule/(kg*deg)).
  !     * rgocp = rgas/(dry air specific heat)
  !     * fvort = vorticity of earth rotation.
  !
  implicit none
  !
  !     * output parameters for transforms.
  !
  real, intent(inout) :: fvort !< Variable description\f$[units]\f$
  real, intent(inout) :: pii !< Variable description\f$[units]\f$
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
  !     * parameters used in physics (note that params also used in
  !     * dynamics !).
  !
  real            :: ww
  real            :: tw
  real            :: rayon
  real            :: asq
  real            :: grav
  real            :: rgas
  real            :: rgocp
  real            :: rgoasq
  real            :: cpres
  real            :: rgasv
  real            :: cpresv
  real            :: pi
  real            :: rvord
  real            :: tfrez
  real            :: hs
  real            :: hv
  real            :: daylnt
  real            :: csno
  real            :: cpack
  real            :: gtfsw
  real            :: rkhi
  real            :: sbc
  real            :: snomax
  real            :: coni
  real            :: deni
  real            :: sicmin
  real            :: dfsic
  real            :: conf
  real            :: actfrc
  common /params/ ww,tw,rayon,asq,grav,rgas,rgocp,rgoasq,cpres, &
                 rgasv,cpresv
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt
  common /param3/ csno,   cpack, gtfsw, rkhi, sbc,  snomax
  common /param4/ actfrc
  common /param5/ coni,   deni,  sicmin,dfsic,conf
  !
  !     * parameters used by  function  htvocp.
  !
  real          :: t1s
  real          :: t2s
  real          :: ai
  real          :: bi
  real          :: aw
  real          :: bw
  real          :: slp
  common /htcp/ t1s,t2s,ai,bi,aw,bw,slp
  !
  !     * parameters used by  functions  dewpnt,  spchum,  deltaq.
  !
  real         :: a
  real         :: b
  real         :: eps1
  real         :: eps2
  common /eps/ a,b,eps1,eps2
  !
  !     * parameters used by  function  gamsat.
  !
  real          :: epss
  real          :: capa
  common /gams/ epss,capa
  !
  !     * parameters used in moist convective adjustment.
  !
  real            :: hc
  real            :: hf
  real            :: hm
  real            :: aa
  real            :: depth
  integer         :: lheat
  integer         :: moiadj
  integer         :: moiflx
  common /adjpcp/ hc,hf,hm,aa,depth,lheat,moiadj,moiflx
  !
  !     * parameters used in new saturation vapour pressure formulation.
  !
  real           :: rw1
  real           :: rw2
  real           :: rw3
  real           :: ri1
  real           :: ri2
  real           :: ri3
  common /estwi/ rw1,rw2,rw3,ri1,ri2,ri3
  !
  !     * internal parameters.
  !
  real :: rauw
  real :: cp
  !
  !     * data statements for param1,param3,param5 originally in the
  !     * physics.
  !
  data pi / 3.1415926535898 /

  data    rvord      ,tfrez    ,hs       ,hv       ,daylnt &
 /       0.622      ,273.16   ,2.835e6  ,2.501e6  ,86400.   /

  data    csno       ,cpack    ,gtfsw    ,rkhi &
 /       9.6e4      ,2.1e5    ,271.2    ,0.7      /

  data    sbc        ,snomax &
 /       5.66796e-8 ,10.      /

  data    coni       ,deni     ,sicmin   ,dfsic &
 /       2.25       ,913.     ,45.0     ,0.05     /

  data    conf &
 /       1.00       /

  data    actfrc / 0.9 /
  !-----------------------------------------------------------------------
  pii    = pi
  ww     = 7.292e-5
  tw     = ww + ww
  rayon  = 6.37122e06
  asq    = rayon * rayon
  grav   = 9.80616
  rgas   = 287.04
  rgocp  = 2./7.
  rgoasq = rgas/asq
  cpres  = rgas/rgocp
  cpresv = 1870.
  rgasv  = 461.50
  fvort  = tw * sqrt(2./3.)
  !
  rauw   = 1.e+3
  grav   = 9.80616
  depth  = 1./(rauw * grav)
  cp     = 1004.5
  capa   = rgocp
  t1s    = 273.16
  t2s    = 233.16
  aw     = 3.15213e+6/cp
  bw     = 2.38e+3/cp
  ai     = 2.88053e+6/cp
  bi     = 0.167e+3/cp
  a      = 21.656
  b      = 5418.
  !     aice   =24.292
  !     bice   =6141.
  !     tice   =233.16
  !     qmin   =1.e-40
  slp    = 1./(t1s - t2s)
  eps1   = 0.622
  eps2   = 0.378
  epss   = eps1
  !
  hc     = .95
  hf     = .95
  hm     = .95
  lheat  = 1
  moiadj = 1
  moiflx = 1
  aa     = 0.0
  if (hm < 1.)  aa = 1./(6. * (1. - hm) ** 2)
  !
  !     * ADDED CONSTANTS FOR KNUT'S NEW SATURATION VAPOUR PRESSURE FORMULATION.
  !
  rw1 = 53.67957
  rw2 = - 6743.769
  rw3 = - 4.8451
  ri1 = 23.33086
  ri2 = - 6111.72784
  ri3 = 0.15215
  !
  return
  !-----------------------------------------------------------------------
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
