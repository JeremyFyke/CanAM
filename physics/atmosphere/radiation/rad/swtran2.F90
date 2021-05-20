!> \file
!>\brief Solar radiative transfer calculation accounting for subgrid-scale horizontal variability.
!!
!! @author Jiangnan Li
!
subroutine swtran2(refl, tran, cumdtr, tran0, taua, taur, taug, &
                   tauoma, tauomga, f1, f2, taucs, tauomc, &
                   tauomgc, cld, cldm, a1, rmu, c1, c2, albsur, &
                   csalb, nblk, nct, &
                   cut, lev1, il1, il2, ilg, lay, lev)
  !
  !     * nov 22/2006 - m.lazare. new version based on swtran:
  !     *                         - promotion of selected arrays/variables
  !     *                           to real(8) :: for sufficient accuracy
  !     *                           when running in 32-bit.
  !     *                         - bound of lowbnd used for denominator
  !     *                           for dm (using "sign") in 2 places.
  !     *                         - work arays for this routine now
  !     *                           are automatic arrays and their
  !     *                           space is not passed in.
  !     * may 14,2003 - j.li.     previous version swtran up to gcm15e.
  !----------------------------------------------------------------------c
  !     delta-eddington approximation and adding process for clear and   c
  !     all sky, the adding method by coakley et al (1983). this code    c
  !     can deal with solar radiative transfer through atmosphere with   c
  !     proper treatment of cloud overlap (random + maximum or random +  c
  !     slantwise) and cloud sub-grid variability. the theory for adding,c
  !     cloud overlap li and dobbie (2003). cloud sub-grid variability   c
  !     similar to with adjustment of cloud optical depth                c
  !                                                                      c
  !     refl:    reflectivity (1) clear sky; (2) all sky                 c
  !     tran:    transmitivity                                           c
  !     cumdtr:  direct transmission for mult-layers                     c
  !     taua:    aerosol optical depth                                   c
  !     taur:    rayleigh optical depth                                  c
  !     taug:    gaseous optical depth                                   c
  !     tauoma:  aerosol optical depth times aerosol single scattering   c
  !              albedo                                                  c
  !     tauomga: tauoma times aerosol asymmetry factor                   c
  !     f1:      square of aerosol asymmetry factor                      c
  !     f2:      square of cloud asymmetry factor                        c
  !     taucs:   cloud optical depth                                     c
  !     tauomc:  cloud optical depth times cloud single scattering albedoc
  !     tauomgc: tauomc times cloud asymmetry factor                     c
  !     cld:     cloud fraction                                          c
  !     cldm:    maximum portion in each cloud block, in which the exact c
  !              solution for subgrid variability is applied             c
  !     a1:      various relation for cloud overlap                      c
  !     rmu:     cos of solar zenith angle                               c
  !     c1 @ c2: two factors not dependent on ib and ig calculated       c
  !              outside for efficiency                                  c
  !     albsur:  surface albedo                                          c
  !     csalb:   clear-sky surface albedo                                c
  !     nblk:    number of cloud blocks accounted from surface           c
  !     nct:     the highest cloud top level for the longitude and       c
  !              latitude loop (ilg)                                     c
  !     rdf:     layer diffuse reflection                                c
  !     tdf:     layer diffuse transmission                              c
  !     rdr:     layer direct reflection                                 c
  !     tdr:     layer direct transmission                               c
  !     dtr:     direct transmission                                     c
  !     rmdf:    block diffuse reflection from model top level           c
  !     tmdr:    block direct transmission from model top level          c
  !     rmur:    block direct reflection from model bottom level         c
  !     rmuf:    block diffuse reflection from model bottom level        c
  !----------------------------------------------------------------------c
  implicit none
  real :: atran0
  real, intent(in) :: cut
  real :: dmm
  real :: dpp
  real :: fmm
  real :: fpp
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: k
  integer :: km1
  integer :: l
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: lev1  !< Vertical level at which pressure becomes greater than 1 hPa \f$[unitless]\f$
  integer :: lp1
  real :: reflpp
  real :: tranpp
  real :: umm
  real :: upp
  real :: x8
  !
  real, intent(inout), dimension(ilg,2,lev) :: refl !< Layer reflectivity for all sky and clear sky \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,2,lev) :: tran !< Layer transmission for all sky and clear sky \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,4,lev) :: cumdtr !< Direct transmission for mult-layers \f$[1]\f$
  real, intent(inout), dimension(ilg) :: tran0 !< Downward solar flux at highest computation level \f$[W/m^2]\f$
  real, intent(in), dimension(ilg,lay) :: taua !< Aerosol optical thickness \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: taur !< Rayleigh optical thickness \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: taug !< Gas optical thickness \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: tauoma !< Aerosol optical thickness times aerosol single scattering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: tauomga !< TAUOMA times asymmetry factor \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: f1 !< TAUOMGA times asymmetry factor \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: f2 !< TAUOMGC times single scattering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: taucs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: tauomc !< Cloud optical thickness times cloud single scattering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: tauomgc !< TAUOMC times single scattering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: cld !< Variable description \f$[units]\f$
  real, intent(in), dimension(ilg,lay) :: cldm !< Variable description \f$[units]\f$
  real, intent(in), dimension(ilg,11) :: a1 !< Variable description \f$[units]\f$
  real, intent(in), dimension(ilg) :: rmu !< Diffuse reflection from model bottom level \f$[W/m^2]\f$
  real, intent(in), dimension(ilg) :: c1 !< Factor based on solar zenith \f$[1]\f$
  real, intent(in), dimension(ilg) :: c2 !< Factor based on solar zenith \f$[1]\f$
  real, intent(in), dimension(ilg) :: albsur !< All sky surface albedo \f$[1]\f$
  real, intent(in), dimension(ilg) :: csalb !< Clear sky surface albedo \f$[1]\f$
  real*8 , dimension(ilg,4,lay) :: rdf
  real*8 , dimension(ilg,4,lay) :: tdf
  real*8 , dimension(ilg,4,lay) :: rdr
  real*8 , dimension(ilg,4,lay) :: tdr
  real*8 , dimension(ilg,4,lay) :: dtr
  real*8 , dimension(ilg,4,lev) :: rmdf
  real*8 :: tmdr (ilg,4,lev)
  real*8 :: rmur(ilg,4,lev)
  real*8 :: rmuf(ilg,4,lev)
  integer, intent(in), dimension(ilg, lay) :: nblk   !< Number of contiguous cloud blocks \f$[1]\f$
  integer, intent(in), dimension(ilg) :: nct !< Index of highest cloud level \f$[1]\f$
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
  !     * scalars promoted to 64-bit in loop 200 to avoid pole singularity
  !     * from two-stream calculation in clear-sky.
  !
  real*8 :: extopt
  real*8 :: omars
  real*8 :: ssalb
  real*8 :: sf1
  real*8 :: sf
  real*8 :: tau1
  real*8 :: om1
  real*8 :: cow
  real*8 :: ssgas1
  real*8 :: cowg
  real*8 :: alamd
  real*8 :: u
  real*8 :: u2
  real*8 :: uu
  real*8 :: efun
  real*8 :: efun2
  real*8 :: x1
  real*8 :: rn
  real*8 :: x2
  real*8 :: y
  real*8 :: yx
  real*8 :: dm
  real*8 :: gscw
  real*8 :: appgm
  real*8 :: apmgm
  real*8 :: omarcs
  real*8 :: sf2
  real*8 :: tau2
  real*8 :: om2
  real*8 :: ssgas2
  real*8 :: sdtr
  real*8 :: x3
  real*8 :: x4
  real*8 :: srdf
  real*8 :: stdf
  real*8 :: srdr
  real*8 :: stdr
  real*8 :: x5
  real*8 :: x6
  real*8 :: x7
  real*8 :: x
  real*8 :: lowbnd
  !
  data lowbnd /1.e-15/
  !
  !----------------------------------------------------------------------c
  !     combine the optical properties for solar,                        c
  !     1, aerosol + rayleigh + gas; 2, cloud + aerosol + rayleigh + gas c
  !     calculate the direct and diffuse reflection and transmission in  c
  !     the scattering layers using the delta-eddington method.          c
  !----------------------------------------------------------------------c
  !
  do k = lev1, lay
    do i = il1, il2
      extopt                    =  taua(i,k) + taur(i,k) + taug(i,k)
      omars                     =  tauoma(i,k) + taur(i,k)
      ssalb                     =  omars / (extopt + 1.e-20)
      sf1                       =  f1(i,k) / omars
      sf                        =  ssalb * sf1
      tau1                      =  extopt * (1.0 - sf)
      om1                       = (ssalb - sf) / (1.0 - sf)
      cow                       =  1.0 - om1 + 1.e-10
      ssgas1                    = (tauomga(i,k) / omars - sf1) / &
                                  (1.0 - sf1)
      cowg                      =  1.0 - om1 * ssgas1
      !
      dtr(i,1,k)                =  exp( - tau1 / rmu(i))
      alamd                     =  sqrt(3.0 * cow * cowg)
      u                         =  1.50 * cowg / alamd
      u2                        =  u + u
      uu                        =  u * u
      efun                      =  exp( - alamd * tau1)
      efun2                     =  efun * efun
      x1                        = (uu - u2 + 1.0) * efun2
      rn                        =  1.0 / (uu + u2 + 1.0 - x1)
      x2                        =  alamd * rmu(i)
      y                         =  1.0 - x2 * x2
      yx                        =  sign( max( abs(y), lowbnd), y)
      dm                        =  om1 / yx
      gscw                      =  ssgas1 * cow
      appgm                     = (c1(i) + 0.50 + &
                                  gscw * (c1(i) + c2(i))) * dm
      apmgm                     = (c1(i) - 0.50 + &
                                  gscw * (c1(i) - c2(i))) * dm
      rdf(i,1,k)                = (uu - 1.0) * (1.0  - efun2) * rn
      tdf(i,1,k)                = (u2 + u2) * efun * rn
      rdr(i,1,k)                =  appgm * rdf(i,1,k) + apmgm * &
                                  (tdf(i,1,k) * dtr(i,1,k) - 1.0)
      tdr(i,1,k)                =  appgm * tdf(i,1,k) + &
                                  (apmgm * rdf(i,1,k) - appgm + 1.0) * &
                                  dtr(i,1,k)
      !
      if (cld(i,k) < cut) then
        rdf(i,2,k)              =  rdf(i,1,k)
        tdf(i,2,k)              =  tdf(i,1,k)
        rdr(i,2,k)              =  rdr(i,1,k)
        tdr(i,2,k)              =  tdr(i,1,k)
        dtr(i,2,k)              =  dtr(i,1,k)
        rdf(i,3,k)              =  rdf(i,1,k)
        tdf(i,3,k)              =  tdf(i,1,k)
        rdr(i,3,k)              =  rdr(i,1,k)
        tdr(i,3,k)              =  tdr(i,1,k)
        dtr(i,3,k)              =  dtr(i,1,k)
        rdf(i,4,k)              =  rdf(i,1,k)
        tdf(i,4,k)              =  tdf(i,1,k)
        rdr(i,4,k)              =  rdr(i,1,k)
        tdr(i,4,k)              =  tdr(i,1,k)
        dtr(i,4,k)              =  dtr(i,1,k)
      else
        extopt                  =  taucs(i,k) + extopt
        omarcs                  =  tauomc(i,k) + taur(i,k)
        ssalb                   =  omarcs / extopt
        sf2                     =  f2(i,k) / omarcs
        sf                      =  ssalb * sf2
        tau2                    =  extopt * (1.0 - sf)
        om2                     = (ssalb - sf) / (1.0 - sf)
        cow                     =  1.0 - om2
        ssgas2                  = (tauomgc(i,k) / omarcs - sf2) / &
                                  (1.0 - sf2)
        cowg                    =  1.0 - om2 * ssgas2
        alamd                   =  sqrt(3.0 * cow * cowg)
        u                       =  1.50 * cowg / alamd
        u2                      =  u + u
        uu                      =  u * u
        sdtr                    =  exp( - tau2 / rmu(i))
        efun                    =  exp( - alamd * tau2)
        efun2                   =  efun * efun
        x3                      = (uu - u2 + 1.0) * efun2
        rn                      =  1.0 / (uu + u2 + 1.0 - x3)
        x4                      =  alamd * rmu(i)
        y                       =  1.0 - x4 * x4
        yx                      =  sign( max( abs(y), lowbnd), y)
        dm                      =  om2 / yx
        gscw                    =  ssgas2 * cow
        appgm                   = (c1(i) + 0.50 + &
                                  gscw * (c1(i) + c2(i))) * dm
        apmgm                   = (c1(i) - 0.50 + &
                                  gscw * (c1(i) - c2(i))) * dm
        srdf                    = (uu - 1.0) * (1.0 - efun2) * rn
        stdf                    = (u2 + u2) * efun * rn
        srdr                    =  appgm * srdf + apmgm * &
                                  (stdf * sdtr - 1.0)
        stdr                    =  appgm * stdf + (apmgm * srdf - &
                                  appgm + 1.0) * sdtr
        if (nblk(i,k) == 3) then
          x5                    =  a1(i,9) * cld(i,k)
          rdf(i,2,k)            =  rdf(i,1,k) + x5 * &
                                  (srdf - rdf(i,1,k))
          tdf(i,2,k)            =  tdf(i,1,k) + x5 * &
                                  (stdf - tdf(i,1,k))
          rdr(i,2,k)            =  rdr(i,1,k) + x5 * &
                                  (srdr - rdr(i,1,k))
          tdr(i,2,k)            =  tdr(i,1,k) + x5 * &
                                  (stdr - tdr(i,1,k))
          dtr(i,2,k)            =  dtr(i,1,k) + x5 * &
                                  (sdtr - dtr(i,1,k))
          x6                    =  a1(i,10) * cld(i,k)
          rdf(i,3,k)            =  rdf(i,1,k) + x6 * &
                                  (srdf - rdf(i,1,k))
          tdf(i,3,k)            =  tdf(i,1,k) + x6 * &
                                  (stdf - tdf(i,1,k))
          rdr(i,3,k)            =  rdr(i,1,k) + x6 * &
                                  (srdr - rdr(i,1,k))
          tdr(i,3,k)            =  tdr(i,1,k) + x6 * &
                                  (stdr - tdr(i,1,k))
          dtr(i,3,k)            =  dtr(i,1,k) + x6 * &
                                  (sdtr - dtr(i,1,k))
          x7                    =  a1(i,11) * cld(i,k)
          rdf(i,4,k)            =  rdf(i,1,k) + x7 * &
                                  (srdf - rdf(i,1,k))
          tdf(i,4,k)            =  tdf(i,1,k) + x7 * &
                                  (stdf - tdf(i,1,k))
          rdr(i,4,k)            =  rdr(i,1,k) + x7 * &
                                  (srdr - rdr(i,1,k))
          tdr(i,4,k)            =  tdr(i,1,k) + x7 * &
                                  (stdr - tdr(i,1,k))
          dtr(i,4,k)            =  sdtr
        else if (nblk(i,k) == 1) then
          rdf(i,4,k)            =  rdf(i,1,k)
          tdf(i,4,k)            =  tdf(i,1,k)
          rdr(i,4,k)            =  rdr(i,1,k)
          tdr(i,4,k)            =  tdr(i,1,k)
          dtr(i,4,k)            =  dtr(i,1,k)
          x                     =  cld(i,k) / cldm(i,k)
          rdf(i,2,k)            =  rdf(i,1,k) + x * &
                                  (srdf - rdf(i,1,k))
          tdf(i,2,k)            =  tdf(i,1,k) + x * &
                                  (stdf - tdf(i,1,k))
          rdr(i,2,k)            =  rdr(i,1,k) + x * &
                                  (srdr - rdr(i,1,k))
          tdr(i,2,k)            =  tdr(i,1,k) + x * &
                                  (stdr - tdr(i,1,k))
          dtr(i,2,k)            =  sdtr
          if (a1(i,2) >= cut) then
            y                   =  x * a1(i,8)
            rdf(i,3,k)          =  rdf(i,1,k) + y * &
                                  (srdf - rdf(i,1,k))
            tdf(i,3,k)          =  tdf(i,1,k) + y * &
                                  (stdf - tdf(i,1,k))
            rdr(i,3,k)          =  rdr(i,1,k) + y * &
                                  (srdr - rdr(i,1,k))
            tdr(i,3,k)          =  tdr(i,1,k) + y * &
                                  (stdr - tdr(i,1,k))
            dtr(i,3,k)          =  dtr(i,1,k) + y * &
                                  (sdtr - dtr(i,1,k))
          else
            rdf(i,3,k)          =  rdf(i,1,k)
            tdf(i,3,k)          =  tdf(i,1,k)
            rdr(i,3,k)          =  rdr(i,1,k)
            tdr(i,3,k)          =  tdr(i,1,k)
            dtr(i,3,k)          =  dtr(i,1,k)
          end if
        else if (nblk(i,k) == 2) then
          rdf(i,2,k)            =  rdf(i,1,k)
          tdf(i,2,k)            =  tdf(i,1,k)
          rdr(i,2,k)            =  rdr(i,1,k)
          tdr(i,2,k)            =  tdr(i,1,k)
          dtr(i,2,k)            =  dtr(i,1,k)
          rdf(i,4,k)            =  rdf(i,1,k)
          tdf(i,4,k)            =  tdf(i,1,k)
          rdr(i,4,k)            =  rdr(i,1,k)
          tdr(i,4,k)            =  tdr(i,1,k)
          dtr(i,4,k)            =  dtr(i,1,k)
          x8                    =  cld(i,k) / cldm(i,k)
          rdf(i,3,k)            =  rdf(i,1,k) + x8 * &
                                  (srdf - rdf(i,1,k))
          tdf(i,3,k)            =  tdf(i,1,k) + x8 * &
                                  (stdf - tdf(i,1,k))
          rdr(i,3,k)            =  rdr(i,1,k) + x8 * &
                                  (srdr - rdr(i,1,k))
          tdr(i,3,k)            =  tdr(i,1,k) + x8 * &
                                  (stdr - tdr(i,1,k))
          dtr(i,3,k)            =  sdtr
        end if
      end if
    end do
  end do ! loop 200
  !
  do i = il1, il2
    !
    !----------------------------------------------------------------------c
    !     initialization for the first level (lev1).                       c
    !----------------------------------------------------------------------c
    !
    atran0                    =  1.0 - tran0(i)
    tmdr(i,1,lev1)            =  tran0(i)
    rmdf(i,1,lev1)            =  atran0
    cumdtr(i,1,lev1)          =  tran0(i)
    tmdr(i,2,lev1)            =  tran0(i)
    rmdf(i,2,lev1)            =  atran0
    cumdtr(i,2,lev1)          =  tran0(i)
    tmdr(i,3,lev1)            =  tran0(i)
    rmdf(i,3,lev1)            =  atran0
    cumdtr(i,3,lev1)          =  tran0(i)
    tmdr(i,4,lev1)            =  tran0(i)
    rmdf(i,4,lev1)            =  atran0
    cumdtr(i,4,lev1)          =  tran0(i)
    !
    !----------------------------------------------------------------------c
    !     initialization for the ground layer.                             c
    !----------------------------------------------------------------------c
    !
    rmur(i,1,lev)             =  csalb(i)
    rmuf(i,1,lev)             =  csalb(i)
    rmur(i,2,lev)             =  albsur(i)
    rmuf(i,2,lev)             =  albsur(i)
    rmur(i,3,lev)             =  albsur(i)
    rmuf(i,3,lev)             =  albsur(i)
    rmur(i,4,lev)             =  albsur(i)
    rmuf(i,4,lev)             =  albsur(i)
    !
    cumdtr(i,2,lev)           =  0.0
    cumdtr(i,3,lev)           =  0.0
    cumdtr(i,4,lev)           =  0.0
  end do ! loop 300
  !
  !----------------------------------------------------------------------c
  !     add the layers downward from the second layer to the surface.    c
  !----------------------------------------------------------------------c
  !
  do k = lev1 + 1, lev
    km1 = k - 1
    l = lev - k + lev1
    lp1 = l + 1
    do i = il1, il2
      dmm                     =  tdf(i,1,km1) / &
                                (1.0 - rdf(i,1,km1) * rmdf(i,1,km1))
      fmm                     =  rmdf(i,1,km1) * dmm
      tmdr(i,1,k)             =  cumdtr(i,1,km1) * (tdr(i,1,km1) + &
                                rdr(i,1,km1) * fmm) + &
                                (tmdr(i,1,km1) - cumdtr(i,1,km1)) * &
                                dmm
      rmdf(i,1,k)             =  rdf(i,1,km1) + tdf(i,1,km1) * fmm
      cumdtr(i,1,k)           =  cumdtr(i,1,km1) * dtr(i,1,km1)
      !
      if (a1(i,1) >= cut) then
        if (k <= nct(i)) then
          tmdr(i,2,k)         =  tmdr(i,1,k)
          rmdf(i,2,k)         =  rmdf(i,1,k)
          cumdtr(i,2,k)       =  cumdtr(i,1,k)
        else
          dpp                 =  tdf(i,2,km1) / &
                                (1.0 - rmdf(i,2,km1) * rdf(i,2,km1))
          fpp                 =  rmdf(i,2,km1) * dpp
          tmdr(i,2,k)         =  cumdtr(i,2,km1) * (tdr(i,2,km1) + &
                                rdr(i,2,km1) * fpp) + &
                                (tmdr(i,2,km1) - cumdtr(i,2,km1)) * &
                                dpp
          rmdf(i,2,k)         =  rdf(i,2,km1) + tdf(i,2,km1) * fpp
          cumdtr(i,2,k)       =  cumdtr(i,2,km1) * dtr(i,2,km1)
        end if
      else
        tmdr(i,2,k)           =  1.0
        rmdf(i,2,k)           =  0.0
        cumdtr(i,2,k)         =  0.0
      end if
      !
      if (a1(i,2) >= cut) then
        if (k <= nct(i)) then
          tmdr(i,3,k)         =  tmdr(i,1,k)
          rmdf(i,3,k)         =  rmdf(i,1,k)
          cumdtr(i,3,k)       =  cumdtr(i,1,k)
        else
          dpp                 =  tdf(i,3,km1) / &
                                (1.0 - rmdf(i,3,km1) * rdf(i,3,km1))
          fpp                 =  rmdf(i,3,km1) * dpp
          tmdr(i,3,k)         =  cumdtr(i,3,km1) * (tdr(i,3,km1) + &
                                rdr(i,3,km1) * fpp) + &
                                (tmdr(i,3,km1) - cumdtr(i,3,km1)) * &
                                dpp
          rmdf(i,3,k)         =  rdf(i,3,km1) + tdf(i,3,km1) * fpp
          cumdtr(i,3,k)       =  cumdtr(i,3,km1) * dtr(i,3,km1)
        end if
        !
        if (a1(i,3) >= cut) then
          if (k <= nct(i)) then
            tmdr(i,4,k)       =  tmdr(i,1,k)
            rmdf(i,4,k)       =  rmdf(i,1,k)
            cumdtr(i,4,k)     =  cumdtr(i,1,k)
          else
            dpp               =  tdf(i,4,km1) / &
                                (1.0 - rmdf(i,4,km1) * rdf(i,4,km1))
            fpp               =  rmdf(i,4,km1) * dpp
            tmdr(i,4,k)       =  cumdtr(i,4,km1) * (tdr(i,4,km1) + &
                                rdr(i,4,km1) * fpp) + &
                                (tmdr(i,4,km1) - cumdtr(i,4,km1)) * &
                                dpp
            rmdf(i,4,k)       =  rdf(i,4,km1) + tdf(i,4,km1) * fpp
            cumdtr(i,4,k)     =  cumdtr(i,4,km1) * dtr(i,4,km1)
          end if
        else
          tmdr(i,4,k)         =  1.0
          rmdf(i,4,k)         =  0.0
          cumdtr(i,4,k)       =  0.0
        end if
      else
        tmdr(i,3,k)           =  1.0
        rmdf(i,3,k)           =  0.0
        cumdtr(i,3,k)         =  0.0
        tmdr(i,4,k)           =  1.0
        rmdf(i,4,k)           =  0.0
        cumdtr(i,4,k)         =  0.0
      end if
      !
      !----------------------------------------------------------------------c
      !     add the layers upward from one layer above surface to the lev1.  c
      !----------------------------------------------------------------------c
      !
      umm                     =  tdf(i,1,l) / &
                                (1.0 - rdf(i,1,l) * rmuf(i,1,lp1))
      fmm                     =  rmuf(i,1,lp1) * umm
      rmur(i,1,l)             =  rdr(i,1,l) + dtr(i,1,l) * &
                                rmur(i,1,lp1) * umm + (tdr(i,1,l) - &
                                dtr(i,1,l)) * fmm
      rmuf(i,1,l)             =  rdf(i,1,l) + tdf(i,1,l) * fmm
      !
      if (a1(i,1) >= cut) then
        upp                   =  tdf(i,2,l) / &
                                (1.0 - rmuf(i,2,lp1) * rdf(i,2,l))
        fpp                   =  rmuf(i,2,lp1) * upp
        rmur(i,2,l)           =  rdr(i,2,l) + dtr(i,2,l) * &
                                rmur(i,2,lp1) * upp + (tdr(i,2,l) - &
                                dtr(i,2,l)) * fpp
        rmuf(i,2,l)           =  rdf(i,2,l) + tdf(i,2,l) * fpp
      else
        rmur(i,2,l)           =  0.0
        rmuf(i,2,l)           =  0.0
      end if
      !
      if (a1(i,2) >= cut) then
        upp                   =  tdf(i,3,l) / &
                                (1.0 - rmuf(i,3,lp1) * rdf(i,3,l))
        fpp                   =  rmuf(i,3,lp1) * upp
        rmur(i,3,l)           =  rdr(i,3,l) + dtr(i,3,l) * &
                                rmur(i,3,lp1) * upp + (tdr(i,3,l) - &
                                dtr(i,3,l)) * fpp
        rmuf(i,3,l)           =  rdf(i,3,l) + tdf(i,3,l) * fpp
        !
        if (a1(i,3) >= cut) then
          upp                 =  tdf(i,4,l) / &
                                (1.0 - rmuf(i,4,lp1) * rdf(i,4,l))
          fpp                 =  rmuf(i,4,lp1) * upp
          rmur(i,4,l)         =  rdr(i,4,l) + dtr(i,4,l) * &
                                rmur(i,4,lp1) * upp + (tdr(i,4,l) - &
                                dtr(i,4,l)) * fpp
          rmuf(i,4,l)         =  rdf(i,4,l) + tdf(i,4,l) * fpp
        else
          rmur(i,4,l)         =  0.0
          rmuf(i,4,l)         =  0.0
        end if
      else
        rmur(i,3,l)           =  0.0
        rmuf(i,3,l)           =  0.0
        rmur(i,4,l)           =  0.0
        rmuf(i,4,l)           =  0.0
      end if
    end do ! loop 400
  end do ! loop 450
  !
  !----------------------------------------------------------------------c
  !     add downward to calculate the resultant reflectance and          c
  !     transmittance at flux levels.                                    c
  !----------------------------------------------------------------------c
  !
  do k = lev1, lev
    km1 = k - 1
    do i = il1, il2
      dmm                     =  1.0 / &
                                (1.0 - rmuf(i,1,k) * rmdf(i,1,k))
      x                       =  cumdtr(i,1,k) * rmur(i,1,k)
      y                       =  tmdr(i,1,k) - cumdtr(i,1,k)
      tran(i,1,k)             =  cumdtr(i,1,k) + &
                                (x * rmdf(i,1,k) + y) * dmm
      refl(i,1,k)             = (x + y * rmuf(i,1,k)) * dmm
      !
      if (a1(i,1) >= cut) then
        dpp                   =  1.0 / &
                                (1.0 - rmuf(i,2,k) * rmdf(i,2,k))
        x                     =  cumdtr(i,2,k) * rmur(i,2,k)
        y                     =  tmdr(i,2,k) - cumdtr(i,2,k)
        tran(i,2,k)           =  a1(i,1) * (cumdtr(i,2,k) + &
                                (x * rmdf(i,2,k) + y) * dpp) + &
                                a1(i,7) * tran(i,1,k)
        refl(i,2,k)           =  a1(i,1) * (x + y * rmuf(i,2,k)) * &
                                dpp + a1(i,7) * refl(i,1,k)
      else
        tran(i,2,k)           =  a1(i,7) * tran(i,1,k)
        refl(i,2,k)           =  a1(i,7) * refl(i,1,k)
      end if
      !
      if (a1(i,2) >= cut) then
        dpp                   =  1.0 / &
                                (1.0 - rmuf(i,3,k) * rmdf(i,3,k))
        x                     =  cumdtr(i,3,k) * rmur(i,3,k)
        y                     =  tmdr(i,3,k) - cumdtr(i,3,k)
        tranpp                =  cumdtr(i,3,k) + &
                                (x * rmdf(i,3,k) + y) * dpp
        reflpp                = (x + y * rmuf(i,3,k)) * dpp
        tran(i,2,k)           =  a1(i,2) * tranpp + tran(i,2,k)
        refl(i,2,k)           =  a1(i,2) * reflpp + refl(i,2,k)
        !
        if (a1(i,3) >= cut) then
          dpp                 =  1.0 / &
                                (1.0 - rmuf(i,4,k) * rmdf(i,4,k))
          x                   =  cumdtr(i,4,k) * rmur(i,4,k)
          y                   =  tmdr(i,4,k) - cumdtr(i,4,k)
          tranpp              =  cumdtr(i,4,k) + &
                                (x * rmdf(i,4,k) + y) * dpp
          reflpp              = (x + y * rmuf(i,4,k)) * dpp
          tran(i,2,k)         =  a1(i,3) * tranpp + tran(i,2,k)
          refl(i,2,k)         =  a1(i,3) * reflpp + refl(i,2,k)
        end if
      end if
    end do ! loop 500
  end do ! loop 550
  !
  return
end
!> \file
!> Compute solar fluxes using the Delta-eddington approximation and adding process for clear and   
!! all sky, the adding method by \cite Coakley1983. This code    
!! can deal with solar radiative transfer through atmosphere with   
!! proper treatment of cloud overlap (random + maximum or random +  
!! slantwise) and cloud sub-grid variability. the theory for adding,
!! cloud overlap \cite Li2005. cloud sub-grid variability   
!! similar to with adjustment of cloud optical depth 