!>\file
!>\brief Purpose:
!!
!! @author David Plummer
!
module het_chem_mod

  use chem_params_mod, only : rc
  implicit none ; private

  public :: ternary, hetrates, het_newton

contains

! -----------------------------------------------------------------------------

  subroutine ternary (temp, sh2o, gh2o, shno3, ghno3, ghcl, csa, ws, vlm, &
                      xfs, hhocl, zmcl, il1, il2, jphcsta, jphcsto )

  ! ---------------------------------------------------------------------------
  ! Adapted from Carslaw et al. 1995, GRL, vol 22, 14, pg 1877-1880
  ! Called by hetchem.f.
  ! ---------------------------------------------------------------------------

  use msizes, only : ilg, ilev

  implicit none

  integer, intent(in) :: il1, il2
  integer, intent(in) :: jphcsta, jphcsto !< limiting levels of heterogen chem
  real(kind=rc), dimension(ilg,ilev), intent(in) :: csa   !< aka ssadphs; from physici
  real(kind=rc), dimension(ilg,ilev), intent(in) :: temp  !< aka qtemp, aka throw(1,2)
  real(kind=rc), dimension(ilg,ilev), intent(in) :: gh2o, ghcl, sh2o !< elements of an3

  real(kind=rc), dimension(ilg,ilev), intent(inout) :: ghno3, shno3  !< elements of an3
  real(kind=rc), dimension(ilg,ilev), intent(out) :: hhocl, vlm, ws, xfs, zmcl
  !
  ! * Locally defined parameters
  real(kind=rc), parameter :: pi=3.141592654_rc
  real(kind=rc), parameter :: zln760=6.6333184_rc, zln10=2.3025851_rc
  real(kind=rc), parameter :: z0=0.0_rc, z1=1.0_rc, z2=2.0_rc
  real(kind=rc), parameter :: z3=3.0_rc, z4=4.0_rc
  real(kind=rc), parameter :: mwh2so4=9.8076e-02_rc
  real(kind=rc), parameter :: mwhno3=6.3012e-02_rc
  real(kind=rc), parameter :: rgc=8.20578e-5_rc       !m^3 atm/mol/K

  real(kind=rc), dimension(10), parameter :: qn = &
          [ 14.5734e0_rc,   6.15994e-2_rc, -1.14895e0_rc,  &
            6.91693e-1_rc, -9.8863e-2_rc,   5.15790e-3_rc, &
            1.23472e-1_rc, -1.15574e-1_rc,  1.10113e-2_rc, 9.7914e-3_rc ]

  real(kind=rc), dimension(10), parameter :: qs = &
          [ 14.4700e0_rc,    6.38795e-2_rc, -3.29597e0_rc,  &
             1.778224e0_rc, -2.23244e-1_rc,  8.6486e-3_rc,  &
             5.36695e-1_rc, -3.35164e-1_rc,  2.65153e-2_rc, 1.5755e-2_rc ]

  real(kind=rc), dimension(7), parameter :: kn = &
          [ -3.9136e1_rc,  6.3584e3_rc,  8.329e1_rc, &
            -1.7650e4_rc,  1.9853e2_rc, -1.1948e4_rc, -2.8469e1_rc ]

  real(kind=rc), dimension(7), parameter :: ks = &
          [ -2.1661e1_rc,  2.7242e3_rc,  5.181e1_rc, &
            -1.5732e4_rc,  4.7004e1_rc, -6.9690e3_rc, -4.6183e0_rc ]

  integer :: i, k
  real(kind=rc) :: tmod, th2o, pw, tice, ticem, zmint, t, temp2, tinv
  real(kind=rc) :: betainv, pn0, phcl0, ccsa, ns, tr, zlpw
  real(kind=rc) :: pr, tt, zlogt, ks2ot, k3k4ot, akarg, msb
  real(kind=rc) :: hn, hnnb, hs, hnsb, akn2ot, ak3k4t, zarg, xfn, mnb
  real(kind=rc) :: mnb2, msb2, mnbmsb, mnbmmsb, a, b, c
  real(kind=rc) :: aa, bb, cc, argg1, phi, argg2, ms, mn, mnpms, pn
  real(kind=rc) :: mstmw, mntmw, opmwf, wn, msbtmw, rhos, rhon, rho
  real(kind=rc) :: dswn, dsws, wn2, ws2, wntws, hhcl, tinvor, mcl
  real(kind=rc) :: conv, wcl, phcl, hhoclp
! ------------------------------------------------------------------------------

  do k = jphcsta, jphcsto
    do i = il1, il2
      tmod = temp(i,k)
      th2o = gh2o(i,k) + sh2o(i,k)

      ! Total water needed to properly estimate other condensed species
      pw = 1.362603504e-22_rc * th2o * tmod  ! water in atm

      ! This model is valid between 2.d-5 and 2.d-3 hPa of water vapour
      ! or between 1.973846533E-8 and 1.973846533E-6 atm

      pw = max(pw, 1.973846533e-8_rc)
      pw = min(pw, 1.973846533e-6_rc)
      tice = 2.6687e3_rc / (10.4310_rc - (log(pw)+zln760)/zln10)

      ! Critical ice saturation temperature to be used in hetrates subroutine
      ! (from Tabazadeh et al GRL 24, 2007, 1997).
      !xx        zlnpwmb=log(pw*1.01325e3)
      !xx        tcrit(i,k)=248.65+9.9427*zlnpwmb+2.9414e-1*zlnpwmb*zlnpwmb

      ! This model is only valid between max(185, Tice-3) to 240 K.
      ! Force the temperatures into this range if necessary.
      !
      ticem = tice - 2.0_rc     ! supersaturation of 2K
      zmint = max(185.0_rc, ticem)
      t = max(zmint, tmod)
      t = min(240.0_rc, t)
      temp2 = t**2
      tinv = z1 / t
      betainv = 1.362603504e-22_rc * t

      ! Pressure of pw, pn0, phcl0, shno3, shcl is in units of molecules/cm^3
      ! but units in atmospheres are required for this routine.
      pn0 = (ghno3(i,k) + shno3(i,k)) * betainv
      phcl0 = ghcl(i,k) * betainv

      ! NS is also in molecules/cm^3, and the model requires mol/m^3.
      ! For reference, this was the original conversion: ns=ccsa**1.16*5.e-9
      ccsa = max(csa(i,k), 0.05_rc)
      ns   = 1.2e-09_rc * ccsa**1.16

      tr  = 1.e4_rc * (tinv-4.34782608e-3_rc)

      zlpw  = log(pw)
      pr    = zlpw + 18.4_rc
      tt    = rgc * t * ns
      zlogt = log(t)


      ks2ot  = ks(2) / t
      k3k4ot = ks(3) + ks(4) / t
      akarg = (ks(1)+ks2ot)**2   &
            - z4 * k3k4ot * (ks(5) + ks(6)/t + ks(7)*zlogt - zlpw)
      akarg = max(akarg, 0.0_rc)
      xfs(i,k) = (-ks(1) - ks2ot - sqrt(akarg)) / (z2*k3k4ot)

      ! MSB = binary solution concentration of H2SO4 (mol/(kilogram of water))
      xfs(i,k) = max(xfs(i,k), 0.01_rc)
      msb = 5.550868e1_rc * xfs(i,k) / (z1-xfs(i,k))

      ! If the temperature is less than 205K, deal with potential dissolved
      ! HNO3 and HCl in the aerosols.
      if (t <= 205.0_rc) then

        ! Binary Henry's Law coefficients for H2SO4 (hnsb) and HNO3 (hnnb)
        ! i.e. each of those with just water
        hn = qn(1) + qn(2)*tr*tr   &
           + (qn(3) + qn(4)*tr + qn(5)*tr*tr + qn(6)*tr*tr*tr) * pr &
           + (qn(7) + qn(8)*tr + qn(9)*tr*tr) * pr*pr + qn(10)*tr*pr*pr*pr
        hnnb = exp(hn)

        hs = qs(1) + qs(2)*tr*tr   &
           + (qs(3) + qs(4)*tr + qs(5)*tr*tr + qs(6)*tr*tr*tr) * pr &
           + (qs(7) + qs(8)*tr + qs(9)*tr*tr) * pr*pr + qs(10)*tr*pr*pr*pr
        hnsb = exp(hs)

        ! Mole fraction of HNO3 in binary solution (xfn)
        ! MNB is the concentration of HNO3 in binary HNO3/H2o (molality)
        akn2ot = kn(2) / t
        ak3k4t = kn(3) + kn(4) / t
        zarg = (kn(1) + akn2ot)**2  &
             - z4 * ak3k4t * (kn(5) + kn(6)/t + kn(7)*zlogt - zlpw)
        zarg = max(zarg, 0.0_rc)
        xfn = (-kn(1) - akn2ot - sqrt(zarg)) / (z2*ak3k4t)
        xfn = max(xfn, 1.e-5_rc)
        mnb = 5.550868e1_rc * xfn / (z1-xfn)

        mnb2 = mnb**2
        msb2 = msb**2
        mnbmsb  = mnb * msb
        mnbmmsb = mnb - msb

        a = (tt * (hnnb*mnb2 - hnsb*mnbmsb) &
          - z2*mnb2*msb + mnb*msb2 + pn0 * (hnnb*mnbmsb - hnsb*msb2)) &
          / (mnb2 - mnbmsb)

        b = msb * (-z2*tt*hnnb*mnb + tt*hnsb*msb + mnbmsb - hnnb*msb*pn0) &
                / mnbmmsb

        c = (tt*hnnb*mnb*msb2) / mnbmmsb

        aa = z4 * (a*a - z3*b)**3
        cc = -z2*a*a*a + 9.0_rc*a*b - 27.0_rc*c
        bb = cc * cc
        argg1 = max(aa-bb, 0.0_rc)
        phi   = atan(sqrt(argg1)/cc)

        if (phi < z0) phi = phi + pi

        ! MS, MN = concentration of H2SO4 and HNO3 (mole/(kg of water))
        argg2 = max(a*a - z3*b, 0.0_rc)
        ms = min(msb, -(a + z2*sqrt(argg2)*cos((pi+phi)/z3)) / z3)

        ! Maximum values reset to 1e-8 (Jun2004 correction KS).
        ms = max(ms, 1.e-8_rc)
        mn = max(mnb * (z1 - ms/msb), 1.e-8_rc)
        mnpms = mn + ms

        ! PN = HNO3 vapour pressure after partitioning into aerosol
        pn = min( max( mn / (hnnb*mn/mnpms+hnsb*ms/mnpms), 0.0_rc), pn0)

        ! WS, WN = weight fraction of H2SO4 and HNO3 in the aerosol
        mstmw = ms * mwh2so4
        mntmw = mn * mwhno3
        opmwf = z1 + mstmw + mntmw
        ws(i,k) = mstmw / opmwf
        wn = mntmw / opmwf

      else
        ! No HNO3 dissolved in aerosol
        ms = msb
        mn = z0
        mnpms = ms
        msbtmw = msb * mwh2so4
        ws(i,k) = msbtmw / (z1+msbtmw)
        wn = z0
        pn = pn0
      endif  ! end conditional on T<=205.0

      ! Densities of aerosols in kg/m^3
      rhos = 1.e3_rc + (1.2364e2_rc - 5.6e-4_rc*temp2) * ms       &
                  - (2.954e1_rc - 1.810e-4_rc*temp2) * ms**1.5 &
                  + (2.343e0_rc - 1.487e-3_rc*t - 1.324e-5_rc*temp2) * ms**2

      rhon = 1.e3_rc + (8.511e1_rc - 5.04e-4_rc*temp2) * mn       &
                  - (1.896e1_rc - 1.427e-4_rc*temp2) * mn**1.5 &
                  + (1.458e0_rc - 1.198e-3_rc*t - 9.703e-6_rc*temp2) * mn**2

      rho = z1 / ((z1/rhos)*ms/mnpms + (z1/rhon)*mn/mnpms)

      ! VLM = specific aerosol volume (dimensionless, but assume
      !       cm^3 aerosol / cm^3 air)
      vlm(i,k) = ns * mwh2so4 / (ws(i,k)*rho)

      ! The solubility of HCl and HBr: h* (mol/kg/atm), adapted from
      ! Luo et al., GRL, vol 22 pg 247 (1995). Calculated concentrations assume
      ! that each is a trace component of the aerosol.

      ! HHCL = Henry's Law for HCl in ternary solution
      dswn = sqrt(wn)
      dsws = sqrt(ws(i,k))
      wn2 = wn * wn
      ws2 = ws(i,k) * ws(i,k)
      wntws = wn * ws(i,k)

      hhcl = exp(-(21.0_rc + 46.61_rc*wn + 4.069_rc*ws(i,k) - 4.837_rc*dswn + 2.186_rc*dsws  &
                 - 63.0_rc*wn2 - 40.17_rc*wntws - 1.571_rc*ws2) &
                 - tinv * (-7437.0_rc - 8327.8_rc*wn + 1300.9_rc*ws(i,k) + 1087.2_rc*dswn &
                 - 242.71_rc*dsws + 18749._rc*wn2 + 18500.0_rc*wntws + 5632.0_rc*ws2)     &
                 - log(wn + 0.61_rc*ws(i,k))              &
                 - log(36.461_rc/(1.e3_rc + 98.076_rc*ms + 63.012_rc*mn)))*1.01325e3_rc

      ! Concentration of HCl in molality
      tinvor = tinv / rgc
      mcl = max( (tinvor*phcl0) / (ns/ms + tinvor/hhcl), 1.e-15_rc)

      ! Convert from molality to molarity
      conv = (rho/1.e3_rc) / (z1 + ms*mwh2so4)

      ! WCL = weight fraction of HCl in the aerosol
      wcl = mcl * 36.461e0_rc / (1.0e3_rc + 98.076_rc*ms + 63.012_rc*mn)

      ! ZMCL = molarity of dissolved HCl
      zmcl(i,k) = wcl * rho / 36.461e0_rc

      ! The solubility of HOCl,  Huthwelker et al. J. Atmos. Chem. (1995)
      ! Solubilities of these next two are small that it is not necesary to
      ! partition between the gas and condensed phases.
      hhoclp = exp( 6.4946_rc - (-0.04107_rc + 54.56_rc/t) * mnpms  &
                           - 5862.0_rc * (z1/298.150_rc - tinv))
      hhoclp = hhoclp * conv

      ! Enhancement factor for high acidity, taken from Donaldson et al,
      ! JPC 101, 4717, 1997.
      hhocl(i,k) = hhoclp * (z1 + 1.052_rc * exp(27.3_rc*(ws(i,k) - 6.566e-1_rc)))

      ! Convert numbers back to number density
      pn  = pn  / betainv
      pn0 = pn0 / betainv
      shno3(i,k) = pn0 - pn
      ghno3(i,k) = pn

    enddo  ! loop 200
  enddo
  !
  return
  end subroutine ternary

! -----------------------------------------------------------------------------

  subroutine hetrates (kpsc2, ksulf, temp, ghcl, gh2o, sh2o, ws, vlm,  &
                       xfs, hhocl, zmcl, csadwrk, il1, il2, jphcsta, jphcsto)

! Called by hetchem.f.

  use msizes, only : ilg, ilev
  use chem_params_mod, only : jpsrxn, jppsc2

  implicit none

  integer, intent(in) :: il1, il2
  integer, intent(in) :: jphcsta, jphcsto !< limiting levels of heterogen chem

  real(kind=rc), dimension(ilg,ilev), intent(in) :: temp  !< aka qtemp, aka throw(1,2)
  real(kind=rc), dimension(ilg,ilev), intent(in) :: ghcl  !< element of array an3
  real(kind=rc), dimension(ilg,ilev), intent(in) :: ws    !< calculated by ternary
  real(kind=rc), dimension(ilg,ilev), intent(inout) :: gh2o, hhocl, sh2o, vlm, xfs, zmcl

  real(kind=rc), dimension(2,ilg,ilev), intent(out) :: csadwrk
  real(kind=rc), dimension(jppsc2,ilg,ilev), intent(out) :: kpsc2
  real(kind=rc), dimension(jpsrxn,ilg,ilev), intent(out) :: ksulf

  real(kind=rc), parameter :: z0=0.0_rc, z1=1.0_rc
  real(kind=rc), parameter :: a0=1.69e7_rc, b0=256.8_rc
  real(kind=rc), parameter :: zln760=6.6333184_rc, zln10=2.3025851_rc

  ! Reaction probabilities for water ice
  real(kind=rc), dimension(6), parameter :: gam2 = &
                 (/ 0.3_rc, 0.02_rc, 0.2_rc, 0.3_rc, 0.3_rc, 0.3_rc /)

  ! Reaction probabilities on binary aerosol or STS particles
  ! Most of these are calculated on the fly except N2O5 hydrolysis
  real(kind=rc), dimension(6) :: grs
  ! Reaction probability for N2O5 hydrolysis on sulphate aerosol
  real(kind=rc), parameter :: grs1 = 0.1_rc

  ! Square root of the masses of the gases colliding with sulphate aerosols
  real(kind=rc), dimension(6), parameter ::    &
           mass  = (/ 350.1_rc, 368.4_rc, 368.4_rc, 502.3_rc, 305.4_rc, 369.6_rc /)

  ! Square root of the masses of the gases colliding with water ice aerosols
  real(kind=rc), dimension(6), parameter ::    &
           massp = (/ 368.4_rc, 350.1_rc, 502.3_rc, 305.4_rc, 369.6_rc, 368.4_rc /)
  ! Leftover reference from Dave's code; don't see how these numbers relate to
  ! their alleged square roots, cf above.
  ! masses of the gases bumping into the aerosols [sic]
  ! data mass/108.,97.5,97.5,52.45,141.91,96.91/
  ! data massp/97.5,108.,52.45,141.91,96.91,97.5/

  ! Local scalars
  integer :: i, k
  real(kind=rc) :: th2o, wh2so4, h2oeq, stheq, sqrtt, rf
  real(kind=rc) :: h2odiff, saa, sqtsa, sqogh2o, sqoghcl, zexp
  real(kind=rc) :: betainv, dr2, ah2o, dl, drel, ds, zkr1, zkr2, db
  real(kind=rc) :: zl, fx, fxi, eppfx, epnfx, epun, epud, efacs, frl
  real(kind=rc) :: dbpr, xx1, gex, zkii, sk, hrootd, adiv1, eadiv
  real(kind=rc) :: eadivi, tfac, thadi, fff, dcalc, xx2, sa2

  ! Work array to collect diagnostic of PSC surface area density
  csadwrk(:,:,:) = 0.0_rc

  ! ---------------------------------------------------------------------------
  do k = jphcsta, jphcsto
    ksulf(:,:,k) = 0.0_rc
    kpsc2(:,:,k) = 0.0_rc
  enddo

  do k = jphcsta, jphcsto
    do i = il1, il2
      zmcl(i,k)  = max(zmcl(i,k), 1.e-15_rc)
      hhocl(i,k) = max(hhocl(i,k), 1.e-15_rc)
      vlm(i,k)   = max(vlm(i,k), 3.0e-15_rc)
      xfs(i,k)   = max(xfs(i,k), 0.01_rc)
    enddo
  enddo

  do k = jphcsta, jphcsto
    do i = il1, il2

      ! H2O equilibrium vapour pressure (Pa), converted to no. density (cm^-3)
      ! from Marti and Mauersberger, GRL, vol 20, 366, 1993
      h2oeq = 10.0_rc**( -2663.5_rc/temp(i,k) + 12.537_rc ) * 7.24297e+16_rc / temp(i,k)

      ! Supersaturation ratio from Considine et al JGR 108, 3955, 2000
      ! Approximately equivalent to 2K supersaturation temperature.
      ! Supersaturation only limits the original appearance of ice PSCs,
      ! otherwise equilibrium with the ice phase is assumed.
      if (sh2o(i,k) > 1.0e+06_rc) then
        stheq = h2oeq
      else
        stheq = 1.4*h2oeq
      endif

      th2o = gh2o(i,k) + sh2o(i,k)
      sh2o(i,k) = max(th2o - stheq, 0.0_rc)
      gh2o(i,k) = th2o - sh2o(i,k)

      sqrtt = temp(i,k)**0.5

      ! From from Grainger et al; JGR 100,  16507, 1995: [but what IS rf??]
      rf = 0.357e-4_rc * (vlm(i,k)*1.e12_rc)**0.249

      ! The expression below relates volume (microns^3/cm^3) to surface area
      ! (microns^2/cm^3) (Massie et al JGR, 103, 5773, 1998). This takes into
      ! account surface area increases due to uptake of HNO3 and H2O.
      saa = 7.26e-8_rc * (vlm(i,k)*1.e12_rc)**0.86
      sqtsa = sqrtt * saa
      csadwrk(1,i,k) = saa

      ! Convert first-order reaction rates to second-order
      sqogh2o = sqtsa / gh2o(i,k)
      sqoghcl = sqtsa / ghcl(i,k)

      ! Convert weight fraction into weight percentage
      wh2so4 = max(ws(i,k)*100.0_rc, 1.0_rc)

      ! Sulfate/STS reactions
      ! grs(1)=0.1        : N2O5 + H2O(a) -> 2HNO3  (set as a parameter at top)
      ! grs(2)=calculated : ClONO2 + HCl(a) -> Cl2 + HNO3
      ! grs(3)=calculated : ClONO2 + H2O(a) -> HOCl + HNO3
      ! grs(4)=BULK       : HOCl + HCl(a) -> Cl2 + H2O
      ! grs(5)=calculated : BrONO2 + H2O(a) -> HOBr + HNO3
      ! grs(6)=BULK       : HOBr + HCl(a) -> BrCl + H2O
      grs(1) = grs1

      ! Calculate grs(5)
      zexp = exp(0.245_rc*wh2so4 - 17.832_rc)
      grs(5) = z1 / (1.136363636_rc + zexp)

      ! Calculate grs(2) and grs(3)
      betainv = 1.362603504e-22_rc * temp(i,k)

      dr2 = exp( -0.393_rc - 13.13_rc*xfs(i,k) - 50.914_rc*xfs(i,k)*xfs(i,k) )
      ah2o = 10.0_rc**( 0.151_rc - 3.338_rc*xfs(i,k) - 11.896_rc*xfs(i,k)*xfs(i,k) )
      dl = 10.0_rc**( -7.815_rc + 5.679_rc*xfs(i,k) - 29.252_rc*xfs(i,k)*xfs(i,k) )
      drel = dl * 1.e8_rc
      ds = b0 * ah2o * zmcl(i,k)
      zkr1 = a0 * drel * zmcl(i,k)
      zkr2 = 10.0_rc**( 5.243_rc - 5.749_rc*xfs(i,k) - 25.348_rc*xfs(i,k)*xfs(i,k) )
      db = dr2 * sqrt(1.0 + zkr1/zkr2)
      zl = sqrt(dl / (zkr1+zkr2))
      fx = min(rf/zl, 50.0_rc)       ! allows for exp(fx) below
      fxi = zl/rf
      eppfx = exp(fx)
      epnfx = z1 / eppfx
      epun = eppfx + epnfx
      epud = max(eppfx-epnfx, 1.e-3_rc)
      efacs = epun / epud
      frl = max(efacs-fxi, 0.0_rc)
      dbpr = frl * db * 10.0_rc / (frl*db + 10.0_rc)
      xx1 = dbpr + ds
      gex = (xx1 / (1.0_rc+xx1))

      ! According to Hanson, uptake of HNO3 affects this gamma and the
      ! upper limit is about 0.35.
      grs(2) = (ds + dbpr*zkr1/(zkr1+zkr2)) / (1.0_rc+xx1)   !clono2+hcl
      grs(2) = min(0.35_rc, grs(2))

      if (gex > 0.35_rc) then  ! low temperatures
        grs(3) = max(0.35_rc-grs(2), 5.e-3_rc)               !clono2+h2o
      else                   ! higher temperatures
        grs(3) = max(gex-grs(2), 1.e-5_rc)                !clono2+h2o
      endif

      ! Calculate grs(4), the bulk reaction HOCL+HCl(a) gamma
      ! Second-order rate constant is from Donaldson et al, JPC 101, 4717, 1997
      zkii = exp(2.303_rc*(6.08_rc - 1.050e3_rc/temp(i,k) + 7.47e-2_rc*wh2so4))
      sk = zkii * zmcl(i,k)
      hrootd = hhocl(i,k) * 9.4868e-5_rc
      adiv1 = min(rf*sqrt(sk)/9.4868e-5_rc,50._rc)
      eadiv = exp(adiv1)
      eadivi = z1/eadiv
      tfac = max(eadiv-eadivi,1.e-5_rc)
      thadi = (eadiv+eadivi) / tfac
      fff = thadi - z1/adiv1
      dcalc = 2.25e-5_rc * (temp(i,k)*52.5_rc*sk)**0.5 * hrootd
      xx2 = dcalc * fff

      grs(4) = max( (xx2/(xx2+z1)), 1.e-5_rc )
      grs(4) = min(grs(4), 1.0_rc)

      ksulf(1,i,k) = grs(1) * mass(1) * sqogh2o
      ksulf(2,i,k) = grs(2) * mass(2) * sqoghcl
      ksulf(3,i,k) = grs(3) * mass(3) * sqogh2o
      ksulf(4,i,k) = grs(4) * mass(4) * sqoghcl
      ksulf(5,i,k) = grs(5) * mass(5) * sqogh2o
      ksulf(6,i,k) = ksulf(4,i,k) * 10._rc        ! Hendricks JGR 104,5531,1999

      if (sh2o(i,k) > 1.0e4_rc) then

        ! values below from DeMore et al 2000
        !                                           gamma  gammaf
        !                                           (NAT)  (ice)
        !                                           =====  =====
        !  1 clono2 & sh2o   =    hocl   &    hno3  0.004   0.3
        !  2 n2o5   & sh2o   = 2.00hno3             0.0004  0.02
        !  3 hocl   & shcl   =    cl2    &    h2o   0.1     0.2
        !  4 brono2 & shcl   =    brcl   &    hno3  0.3     0.3
        !  5 hobr   & shcl   =    brcl   &    h2o   0.1     0.3
        !  6 clono2 & shcl   =    cl2    &    hno3  0.2     0.3
        !
        ! The surface area is determined by
        !            saa = 3*molecular mass*condensed H2O / density / <r>
        ! molecular mass = 18amu
        !            <r> = 10 microns
        !        density = 0.928 g/cm^3
        sa2 = 9.66e-20_rc * sh2o(i,k)
        sqtsa = sqrtt * sa2
        csadwrk(2,i,k) = sa2

        ! Convert first-order reaction rates to second-order
        sqogh2o = sqtsa / gh2o(i,k)
        sqoghcl = sqtsa / ghcl(i,k)

        kpsc2(1,i,k) = gam2(1) * massp(1) * sqogh2o
        kpsc2(2,i,k) = gam2(2) * massp(2) * sqogh2o
        kpsc2(3,i,k) = gam2(3) * massp(3) * sqoghcl
        kpsc2(4,i,k) = gam2(4) * massp(4) * sqoghcl
        kpsc2(5,i,k) = gam2(5) * massp(5) * sqoghcl
        kpsc2(6,i,k) = gam2(6) * massp(6) * sqoghcl
      endif

    enddo  ! inner loop 300 over i=il1,il2
  enddo    ! outer loop 300 over k=jphcsta,jphcsto

  return
  end subroutine hetrates

! -----------------------------------------------------------------------------

  subroutine het_newton (gclono2, ghocl, gcl2, gn2o5, gbrono2, ghobr, gbrcl,  &
                         gh2o, ghno3, ghcl, qmair, h2ocpy, kpsc2, ksulf, dt,  &
                         il1, il2, jphcsta, jphcsto)

  use msizes, only : ilg, ilev

  implicit none

  integer, intent(in) :: il1, il2
  integer, intent(in) :: jphcsta, jphcsto !< limiting levels of heterogen chem
  real(kind=rc), intent(in) :: dt

  real(kind=rc), dimension(ilg,ilev), intent(in) :: qmair, h2ocpy
  real(kind=rc), dimension(6,ilg,ilev), intent(in) :: kpsc2, ksulf

  ! Densities of gas-phase and condensed species will be changed by het_newton.
  real(kind=rc), dimension(ilg,ilev), intent(inout) :: gclono2, ghocl, gcl2, gn2o5
  real(kind=rc), dimension(ilg,ilev), intent(inout) :: gbrono2, ghobr, gbrcl, gh2o
  real(kind=rc), dimension(ilg,ilev), intent(inout) :: ghno3, ghcl

  ! Parameters directly related to the heterogeneous chemistry solver
  integer, parameter :: nsp   = 10
  integer, parameter :: nr    = 12
  integer, parameter :: maxcy = 30
  real(kind=rc), parameter    :: anval = 1.0e-30_rc
  real(kind=rc), parameter    :: eps   = 1.0e-04_rc

  ! Locally defined workspace
  real(kind=rc), dimension(nsp) :: an, an1, emcy, p, zl
  real(kind=rc), dimension(nr) :: rk
  real(kind=rc), dimension(nsp,nsp+1) :: fbhet

  integer :: i, ier, iert, isafe, jk, k, n, ncl, nrw
  real(kind=rc) :: xfac, tempp, anmrm

  ! ---------------------------------------------------------------------------
  ! Array AN(NSP) is a local array of all gaseous and condensed species
  ! involved in the heterogeneous reactions.
  isafe = 0

  do k = jphcsta, jphcsto
    do i = il1, il2

      if (h2ocpy(i,k) <= 2.0e-05_rc) then

        an(1)  = gclono2(i,k)
        an(2)  = ghocl(i,k)
        an(3)  = gcl2(i,k)
        an(4)  = gn2o5(i,k)
        an(5)  = gbrono2(i,k)
        an(6)  = ghobr(i,k)
        an(7)  = gbrcl(i,k)
        an(8)  = gh2o(i,k)
        an(9)  = ghno3(i,k)
        an(10) = ghcl(i,k)

        ! similarly for these rate constants
        rk(1)  = kpsc2(1,i,k)
        rk(2)  = kpsc2(2,i,k)
        rk(3)  = kpsc2(3,i,k)
        rk(4)  = kpsc2(4,i,k)
        rk(5)  = kpsc2(5,i,k)
        rk(6)  = kpsc2(6,i,k)
        rk(7)  = ksulf(1,i,k)
        rk(8)  = ksulf(2,i,k)
        rk(9)  = ksulf(3,i,k)
        rk(10) = ksulf(4,i,k)
        rk(11) = ksulf(5,i,k)
        rk(12) = ksulf(6,i,k)

        an1(:) = an(:)
        anmrm = anval * qmair(i,k)

        ! Top of the iteration loop
        do jk = 1, maxcy
          fbhet(:,:) = 0.0_rc

          fbhet(1,8)  = dt * (rk(1)+rk(9)) * an(1)
          fbhet(1,10) = dt * (rk(6)+rk(8)) * an(1)

          fbhet(2,1)  = dt * (-rk(1)-rk(9)) * an(8)
          fbhet(2,8)  = dt * an(1) * (-rk(1)-rk(9))
          fbhet(2,10) = dt * (rk(3)+rk(10)) * an(2)

          fbhet(3,1)  = dt * (-rk(6)-rk(8)) * an(10)
          fbhet(3,2)  = dt * (-rk(3)-rk(10)) * an(10)
          fbhet(3,10) = dt * (-rk(3)*an(2) - rk(6)*an(1) - rk(8)*an(1) &
                                           - rk(10)*an(2))
          fbhet(4,8)  = dt * (rk(2)+rk(7)) * an(4)

          fbhet(5,8)  = dt * rk(11) * an(5)
          fbhet(5,10) = dt * rk(4) * an(5)

          fbhet(6,5) = -dt * rk(11) * an(8)
          fbhet(6,8) = -dt * rk(11) * an(5)
          fbhet(6,10) = dt * (rk(5)+rk(12)) * an(6)

          fbhet(7,5) = -dt * rk(4) * an(10)
          fbhet(7,6)  = dt * (-rk(5)-rk(12)) * an(10)
          fbhet(7,10) = dt * (-rk(4)*an(5) - rk(5)*an(6) - rk(12)*an(6))

          fbhet(8,1)  = dt * (rk(1)+rk(9)) * an(8)
          fbhet(8,2)  = dt * (-rk(3)-rk(10)) * an(10)
          fbhet(8,4)  = dt * (rk(2)+rk(7)) * an(8)
          fbhet(8,5)  = dt * rk(11) * an(8)
          fbhet(8,6)  = dt * (-rk(5)-rk(12)) * an(10)
          fbhet(8,10) = dt * (-rk(3)*an(2) - rk(5)*an(6) - rk(10)*an(2) &
                                           - rk(12)*an(6))
          fbhet(9,1)  = dt * (-rk(1)*an(8) - rk(6)*an(10) - rk(8)*an(10) &
                                           - rk(9)*an(8))
          fbhet(9,4)  = dt * (-2.0*rk(2) - 2.0*rk(7)) * an(8)
          fbhet(9,5)  = dt * (-rk(4)*an(10) - rk(11)*an(8))
          fbhet(9,8)  = dt * (-rk(1)*an(1) - 2.0*rk(2)*an(4) &
                              -2.0*rk(7)*an(4) - rk(9)*an(1) - rk(11)*an(5))
          fbhet(9,10) = dt * (-rk(4)*an(5) - rk(6)*an(1) - rk(8)*an(1))

          fbhet(10,1) = dt * (rk(6)+rk(8)) * an(10)
          fbhet(10,2) = dt * an(10)*(rk(3) + rk(10))
          fbhet(10,5) = dt * rk(4) * an(10)
          fbhet(10,6) = dt * an(10) * (rk(5)+rk(12))

          p(1) = 0.0_rc
          p(2) = (rk(1)+rk(9)) * an(1) * an(8)
          p(3) = (rk(3)+rk(10))*an(2)*an(10) + (rk(6)+rk(8))*an(1)*an(10)
          p(4) = 0.0_rc
          p(5) = 0.0_rc

          p(6) = rk(11) * an(5) * an(8)
          p(7) = rk(4)*an(5)*an(10) + (rk(5)+rk(12))*an(6)*an(10)
          p(8) = (rk(3)+rk(10))*an(2)*an(10) + (rk(5)+rk(12))*an(6)*an(10)
          p(9) = (rk(1)+rk(9))*an(1)*an(8)   &
               + (2.0*rk(2) + 2.0*rk(7))*an(4)*an(8) + rk(4)*an(5)*an(10) &
               + (rk(6) + rk(8))*an(1)*an(10) + rk(11)*an(5)*an(8)
          p(10)= 0.0_rc

          zl(1) = (rk(1)+rk(9))*an(8) + (rk(6)+rk(8))*an(10)
          zl(2) = (rk(3)+rk(10)) * an(10)
          zl(3) = 0.0_rc
          zl(4) = (rk(2)+rk(7)) * an(8)
          zl(5) = rk(4)*an(10) + rk(11)*an(8)

          zl(6) = (rk(5)+rk(12)) * an(10)
          zl(7) = 0.0_rc
          zl(8) = (rk(1)+rk(9))*an(1) + (rk(2)+rk(7))*an(4)  &
                + rk(11)*an(5)
          zl(9) = 0.0_rc
          zl(10)= (rk(3)+rk(10))*an(2) + rk(4)*an(5)  &
                + (rk(5)+rk(12))*an(6) + (rk(6)+rk(8))*an(1)

          do n = 1, nsp
            fbhet(n,n)     = fbhet(n,n) + dt*zl(n) + 1.0_rc
            fbhet(n,nsp+1) = -an(n) + an1(n) + dt*(p(n)-an(n)*zl(n))
          enddo

          ! Make left, square matrix an upper triangular matrix.
          ier = 0
          do n = 1, nsp-1
            if (abs(fbhet(n,n)) > anval) then
              do nrw = n+1, nsp
                xfac = fbhet(nrw,n) / fbhet(n,n)
                do ncl = n, nsp+1
                  fbhet(nrw,ncl) = fbhet(nrw,ncl) - fbhet(n,ncl)*xfac
                enddo
              enddo
            else
              ier = -1
              exit
            endif
          enddo

          ! Back substitution
          if (ier == 0) then
            do nrw = nsp, 1, -1
              tempp = 0.0_rc
              do ncl = nrw+1, nsp
                tempp = tempp + fbhet(nrw,ncl)*fbhet(ncl,nsp+1)
              enddo
              fbhet(nrw,nsp+1) = (fbhet(nrw,nsp+1)-tempp) / fbhet(nrw,nrw)
            enddo
          endif
          if (ier == -1) write(6,*) 'het_newton: SINGULAR MATRIX '

          iert = 0
          do n = 1, nsp
            an(n) = an(n) + fbhet(n,nsp+1)
            an(n) = max(an(n), anmrm)
            emcy(n) = abs(fbhet(n,nsp+1) / an(n))
            if (emcy(n) > eps .and. an(n) > anmrm) iert = -1
          enddo
          if (iert == 0) exit

        enddo  ! end iteration loop 45 over jk=1,maxcy

        if (iert /= 0) then
          write(6,*) "het_newton: WARNING non-convergence, emcy="
          write(6,*) (emcy(n), n=1,nsp)
          write(6,*) "het_newton, i, k, isafe=", i, k, isafe
          isafe = isafe + 1
          if (isafe > 5) stop
        endif

        gclono2(i,k) = an(1)
        ghocl(i,k)   = an(2)
        gcl2(i,k)    = an(3)
        gn2o5(i,k)   = an(4)
        gbrono2(i,k) = an(5)
        ghobr(i,k)   = an(6)
        gbrcl(i,k)   = an(7)
        gh2o(i,k)    = an(8)
        ghno3(i,k)   = an(9)
        ghcl(i,k)    = an(10)

      endif   ! end conditional on h2ocpy<=2.0e-05

    enddo ! inner loop over i=il1,il2
  enddo   ! outer loop 400 k=jphcsta,jphcsto over the grid points

  return
  end subroutine het_newton

! -----------------------------------------------------------------------------

end module het_chem_mod
