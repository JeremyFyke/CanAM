subroutine hydcon5(delt)
  !     * feb 09, 2015 - d.verseghy. new version for gcm18 and class 3.6:
  !     *                            - modify value for tcsand.
  !     * jan 06, 2010 - e. chan     previous version hydcon4 for class 3.5.
  !     *                            - changed hcpice from 1.96e6 to 1.9257e6.
  !     *                            - added new constants and common blocks.
  !     *                            - shortened class4 common block consistent
  !     *                              with new class version.
  !     * jun 12, 2005 - m.lazare.   previous version hydcon3 for gcm15f/g/h/i:
  !     *                            - "DELT" passed through call instead
  !     *                              of using "TIMES" common block (only
  !     *                              used to read delt).
  !     * april 11, 2001 - m.lazare. previous version hydcon.
  !     *                            defines constants in common blocks
  !     *                            at start of model, used in class.
  !     *                            this is called at the beginning of
  !     *                            a model job, in section 0, and
  !     *                            applies for model versions gcm12
  !     *                            through gcm15.
  !
  use phys_parm_defs, only : ap_ct
  implicit none
  real :: a
  real :: albrck
  real :: aliri
  real :: aliro
  real :: alvsi
  real :: alvso
  real :: angmax
  real :: as
  real :: asq
  real :: asx
  real :: beta
  real :: borg
  real :: bs
  real :: canext
  real :: celzro
  real :: cgrav
  real :: ci
  real :: ckarm
  real :: clhmlt
  real :: clhvap
  real :: cpack
  real :: cpd
  real :: cpi
  real :: cpres
  real :: cpresv
  real :: csno
  real :: ct
  real :: daylnt
  real :: delta
  real :: deltim
  real :: factn
  real :: g
  real :: gas
  real :: gasv
  real :: grav
  real :: grksorg
  real :: growyr
  real :: gtfsw
  real :: hcpcly
  real :: hcpice
  real :: hcpom
  real :: hcpsnd
  real :: hcpsol
  real :: hcpw
  real :: hmin
  real :: hs
  real :: hv
  real :: pi
  real :: psisorg
  real :: rgas
  real :: rgasv
  real :: rgoasq
  real :: rgocp
  real :: rhoice
  real :: rhoom
  real :: rhosol
  real :: rhow
  real :: rkhi
  real :: rvord
  real :: sbc
  real :: sigma
  real :: snomax
  real :: sphair
  real :: sphice
  real :: sphveg
  real :: sphw
  real :: tcclay
  real :: tcdrys
  real :: tcglac
  real :: tcice
  real :: tcom
  real :: tcsand
  real :: tcw
  real :: tfrez
  real :: thmorg
  real :: thporg
  real :: throrg
  real :: tw
  real :: vkc
  real :: vmin
  real :: ww
  real :: xleaf
  real :: zolng
  real :: zolni
  real :: zolns
  real :: zorat
  real :: zoratg
  !
  !     * input is native real.
  !
  real, intent(in) :: delt   !< Timestep for atmospheric model \f$[seconds]\f$

  !     * original common blocks (native real).

  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                 rgoasq, cpres,  rgasv,  cpresv
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt
  common /param3/ csno,   cpack, gtfsw, rkhi, sbc,  snomax

  !     * class common blocks.

  common /class1/ deltim,celzro
  common /class2/ gas,gasv,g,sigma,vkc,ct,vmin
  common /class3/ tcw,tcice,tcsand,tcclay,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /class5/ thporg(3),throrg(3),thmorg(3),borg(3), &
                 psisorg(3),grksorg(3)
  common /class6/ cpi,growyr(18,4,2),zolng,zolns,zolni,zorat(4), &
                 zoratg
  common /class7/ canext(4),xleaf(4)
  common /class8/ alvsi,aliri,alvso,aliro,albrck
  common /phycon/ delta,cgrav,ckarm,cpd
  common /classd2/ as,asx,ci,bs,beta,factn,hmin,angmax

  !     * data for class:

  data      vkc,        ct,         vmin &
        /  0.40,       1.00e-3,    0.1  /

  data      tcw,        tcice,      tcsand,     tcclay,     tcom &
        /  0.57,       2.24,       2.5,        2.5,        0.25   /

  data      tcdrys,     rhosol,     rhoom &
        /  0.275,      2.65e3,     1.30e3  /

  data      hcpw,       hcpice,     hcpsol,     hcpom &
        /  4.187e6,    1.9257e6,   2.25e6,     2.50e6 /

  data      hcpsnd,     hcpcly,     sphw,       sphice,     sphveg &
        /  2.13e6,     2.38e6,     4.186e3,    2.10e3,     2.70e3 /

  data      rhow,       rhoice,     tcglac,     clhmlt,     clhvap &
        /  1.0e3,      0.917e3,    2.24,       0.334e6,    2.501e6/

  data      zolng,      zolns,      zolni,      zoratg &
        /  -4.605,     -6.908,     -6.215,     3.0         /

  data      alvsi,      aliri,      alvso,      aliro,      albrck &
        /  0.95,       0.73,       0.05,       0.30,       0.16  /

  data      delta,      as,         asx,        angmax &
        /  0.608,      12.0,       4.7,        0.85   /

  data      ci,         bs,         beta,       factn,      hmin &
        /  40.0,       1.0,        1.0,        1.2,        40.   /

  data  growyr  /213.,213.,213.,213.,213.,213.,0.,0.,0., &
                0.,0.,0., 75.,106.,136.,167.,167.,167., &
                273.,273.,273.,273.,273.,273.,0.,0.,0., &
                0.,0.,0.,135.,166.,196.,196.,196.,196., &
                121.,121.,121.,121.,121.,121.,0.,0.,0., &
                0.,0.,0.,275.,244.,214.,214.,214.,214., &
                151.,151.,151.,151.,151.,151.,0.,0.,0., &
                0.,0.,0.,305.,274.,244.,244.,244.,244., &
                213.,213.,213.,213.,213.,213.,0.,0.,0., &
                0.,0., 75.,106.,136.,167.,167.,167.,167., &
                273.,273.,273.,273.,273.,273.,0.,0.,0., &
                0.,0.,135.,166.,196.,196.,196.,196.,196., &
                121.,121.,121.,121.,121.,121.,0.,0.,0., &
                0.,0.,275.,244.,214.,214.,214.,214.,214., &
                151.,151.,151.,151.,151.,151.,0.,0.,0., &
                0.,0.,305.,274.,244.,244.,244.,244.,244. /
  !
  data zorat    /1.0,1.0,1.0,1.0/
  data canext   /-0.5,-1.5,-0.8,-0.8/
  data xleaf    /0.0247,0.0204,0.0456,0.0456/
  data thporg   /0.93,0.88,0.83/
  data throrg   /0.275,0.620,0.705/
  data thmorg   /0.04,0.15,0.22/
  data borg     /2.7,6.1,12.0/
  data psisorg  /0.0103,0.0102,0.0101/
  data grksorg  /2.8e-4,2.0e-6,1.0e-7/
  !==================================================================
  !     * re-define constants for storage in class common blocks.
  !
  deltim=delt
  celzro=tfrez
  gas=rgas
  gasv=rgasv
  g=grav
  cgrav=grav
  sigma=sbc
  ckarm=vkc
  sphair=cpres
  cpd=cpres
  cpi=pi
  ct = ap_ct
  !==================================================================
  return
end
