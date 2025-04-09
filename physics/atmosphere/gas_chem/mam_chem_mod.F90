!>\file
!>\brief
!!
!! @author David Plummer, Barbara Winter (sept 2021)
!
module mam_chem_mod

! Parameters used in the formulation of the saturation vapour pressure:
use chem_params_mod, only : rc
use phys_consts, only : ri1, ri2, ri3, rw1, rw2, rw3

implicit none ; private

  public :: esi, esw
  public :: setrk05, n2o5hydro, coefsetv2, semimpv2, chdiag

contains

  ! Compute the saturation vapour pressure over water
  ! NB: this construct fails linter, because linter wants double colons after
  !     the word "real". If you add double colons (real(kind=rc) :: function...)
  !     then compilation fails. We will let Clint and Deji fight this out.
  real(kind=rc) function esw(ttt) result(esw_result)

  real(kind=rc), intent(in) :: ttt

  esw_result = exp(rw1 + rw2/ttt) * ttt ** rw3
  end function esw

  ! Compute the saturation vapour pressure over ice
  real(kind=rc) function esi(ttt) result(esi_result)
  real(kind=rc), intent(in) :: ttt

  esi_result = exp(ri1 + ri2/ttt) * ttt ** ri3
  end function esi

! -----------------------------------------------------------------------------

  subroutine setrk05 (ark, qtemp, qmair, ssadphs, h2ocpy, il1, il2, jphcsta)

  !   Calculates chemical reaction rate coefficients.
  !
  !   There are three kinds of gas-phase reactions implemented:
  !   bimolecular (two-body; second order), termolecular (three-body;
  !   third order) and monomolecular (unimolecular; first order)
  !   reactions. Alternative names are given in brackets.
  !
  !   Bimolecular reactions are of the kind: A + B ---> products. The
  !   reaction rate [molecules*s-1] is given by k_bi*[A]*[B], where k_bi
  !   is the bimolecular reaction rate coefficient [cm3*molecules-1*s-1],
  !   and [A] and [B] are the concentrations [molecules*cm-3] of the
  !   reactants A and B.
  !
  !   Termolecular reactions are of the kind: A + B + M ---> products +
  !   M. M denotes an undefined third body, generally N2 or O2.  The
  !   reaction rate [molecules*s-1] is given by k_ter*[A]*[B], where k_ter
  !   is the "effective" second order (bimolecular) reaction rate
  !   coefficient [cm3*molecules-1*s-1].
  !
  !   Monomolecular reactions are of the kind: A ---> products. In the
  !   atmosphere, they represent thermal decomposition and involve a
  !   second body: A + M ---> products + M. The reaction rate
  !   [molecules*s-1] is given by k_mono*[A], where k_mono is the
  !   "effective" first order (monomolecular) reaction rate coefficient
  !   [s-1].
  !
  !   For further information see the JPL catalogue.
  !
  !
  !   Note that the chemistry scheme assumes a number of implicit
  !   reactions, i.e. reactions which are considered to be fast enough to
  !   be immediate. The main purpose of this treatment is to deal with
  !   reaction products which are not explicitly simulated in the
  !   chemistry scheme. Below follows a list of reactions assumed to be
  !   immediate. Note that CH3, CH3O, HCO, CLOO, CH2BR are not explicitly
  !   simulated by the chemistry scheme.
  !
  !       im1 : CH3 + O2 + M---> CH3O2 + M
  !             Part of CH4 oxidation chain.
  !             Assumed in reactions o6, hc1, hc3.
  !             Also assumed in the photolysis break-down of some halons,
  !             e.g. CH3CL+hv and CH3BR+hv.
  !
  !       im2 : CH3O + O2 ---> CH2O + HO2
  !             Part of CH4 oxidation chain.
  !             Assumed in reactions hc4, hc5, hc12.
  !             Also assumed in the photolysis of CH3OOH.
  !
  !       im3 : HCO + O2 ---> CO + HO2
  !             Part of CH4 oxidation chain.
  !             Assumed in reactions hc6, hc7, hc8.
  !             Also assumed in the photolysis of CH2O.
  !
  !       im4 : CLOO + M ---> CL + O2 + M
  !             Assumed in reactions b6, hc12.
  !             It is assumed that this reaction is much faster than
  !             CLOO + hv ---> CLO + O
  !             (which is not implemented either).
  !
  !       im5 : H + O2 + M ---> HO2 + M
  !             Note that this reaction is actually implemented (h12), but
  !             it is implicitly assumed in some reactions: hc11.
  !
  !       im6 : CH2BR + O2 ---> CO + H2O + BR
  !             Associated with CH3BR break-down. This is most likely a
  !             multi-stage process, but the details are not important
  !             since we only want to conserve C, H, and BR.
  !             Assumed in reactions rb1, rb2.
  !
  !   Similarly, for photolysis reactions (not listed here) complete
  !   break-down of halogenated hydrocarbons (e.g. CFCs) are assumed to be
  !   immediate. Thus, upon photolysis all contained halogens are
  !   released, e.g. CCl4+hv--->4CL.
  !
  ! History of revisions:
  !
  ! 03.08.2021  Barbara Winter
  !             Ported code to CanAM5; made syntax update to F90
  ! 21.06.2013  David Plummer
  !             Updated rates, where different, to values recommended in
  !             JPL-2010 and added O+BrONO2 (reaction #109)
  ! 09.04.2008  Andreas Jonsson
  !             Modified rates for reactions HC10, H10, O8
  ! 01.04.2008  Andreas Jonsson
  !             General clean-up of comments
  !    12.2007  Andreas Jonsson
  !             Updated rates to JPL-06-2 (Evaluation No. 15)
  !    04.2005  Stephen Beagley
  !             Updated rates to JPL-02-25 (Evaluation No. 14)
  !
  ! Called by mamchmf2.f.
  ! ---------------------------------------------------------------------------

  use msizes, only: ilg, ilev
  use chem_params_mod, only : jpnrks, vpugc, vppi

  implicit none

  integer, intent(in) :: il1, il2, jphcsta
  real(kind=rc), dimension(ilg,ilev), intent(in) :: h2ocpy, qmair, qtemp, ssadphs

  ! Reaction rate coefficients. All array values calculated here except for
  ! two calculated in n2o5hydro
  real(kind=rc), dimension(jpnrks,ilg,ilev), intent(out) :: ark !< Reaction rates

  ! Local variables
  integer :: i, k
  real(kind=rc) :: g06, p00, p6, p10, p17, p28, p31, p34, p37, p38, p54, p74, p99
  real(kind=rc) :: q00, prx1, prx2, q6, q10, q17, q28, q31, q34, q37, q38, q54, q74
  real(kind=rc) :: q99, qlogtt, r1, r2, zlpl, zlplp00

  ! ---------------------------------------------------------------------------
  g06 = log(0.6_rc)

  do k = 1, ilev
    do i = il1, il2

      ! Section A) Bimolecular reactions
      ! A.1 : two-body reactions with oxygen compounds
      !
      ! O20 : O3P + O3 ---> 2 O2
      ark(2,i,k) = 8.e-12_rc * exp(-2060.0_rc/qtemp(i,k))

      ! O30 : M + O1D ---> O3P + M
      ! Note that [M] is included in the rate coefficient,
      ! therefore r(k) is effectively a first-order reaction rate coefficient.
      ! JPL 2006:
      ark(3,i,k) = ( 2.15e-11_rc * exp(110.0_rc/qtemp(i,k)) * 0.79_rc  &
                 + 3.3e-11_rc * exp(55.0_rc/qtemp(i,k)) * 0.21 ) * qmair(i,k)

      ! O4 : N2O + O1D ---> 2 NO
      ! JPL 2006: ark(4,i,k)=6.7e-11*exp(20./qtemp(i,k))
      ! JPL 2010:
      ark(4,i,k) = 7.25e-11_rc * exp(20.0_rc/qtemp(i,k))

      ! O5 : H2O + O1D ---> 2 OH
      ! ark(5,i,k)=2.2e-10
      ! JPL 2006:
      ark(5,i,k) = 1.63e-10_rc * exp(60.0_rc/qtemp(i,k))

      ! O6 : CH4 + O1D ---> CH3 + OH ---im1---> CH3O2 + OH
      ! Reaction im1 is assumed to be immediate.
      ! JPL 2010 recommends rate constants for three branches, but CMAM
      ! chemistry only contains the major branch (75% of the total).
      ! To account for CH4 loss properly, the value of K used here is the value
      ! of K for the sum of all three branches. This is the same approach as
      ! in JPL-2006, but the overall rate has increased by ~17%.
      ! JPL 2006: ark(6,i,k)=1.5e-10
      ! JPL 2010:
      ark(6,i,k) = 1.75e-10_rc

      ! O8 : O3 + O1D ---> 2 O2
      ark(76,i,k) = 1.2e-10_rc

      ! O7 : N2O + O1D ---> N2 + O2
      ! JPL 2006: ark(75,i,k)=4.7E-11*exp(20./qtemp(i,k))
      ! JPL 2010:
      ark(75,i,k) = 4.63E-11_rc * exp(20.0_rc/qtemp(i,k))

      ! O10 : O1D + H2 ---> OH + H
      ! JPL 2006: ark(78,i,k)=1.1E-10
      ! JPL 2010:
      ark(78,i,k) = 1.2E-10_rc

      ! A.2: two-body reactions with hydrogen compounds
      !
      ! H1 : H + O3 ---> OH + O2
      ark(7,i,k) = 1.4e-10_rc * exp(-470.0_rc/qtemp(i,k))

      ! H2 : O3P + OH  ---> O2 + H
      ! JPL 2006: ark(8,i,k)=2.2e-11*exp(120./qtemp(i,k))
      ! JPL 2010:
      ark(8,i,k) = 1.8e-11_rc * exp(180.0_rc/qtemp(i,k))

      ! H3 : O3P + HO2 ---> OH + O2
      ark(9,i,k) = 3.0e-11_rc * exp(200.0_rc/qtemp(i,k))

      ! H4 : O3P + H2O2 ---> OH + HO2
      ark(10,i,k) = 1.4e-12_rc * exp(-2000.0_rc/qtemp(i,k))

      ! H5 : OH + HO2 ---> H2O + O2
      ark(11,i,k) = 4.8e-11_rc * exp(250.0_rc/qtemp(i,k))

      ! H6 : OH + O3 ---> HO2 + O2
      ark(12,i,k) = 1.7e-12_rc * exp(-940.0_rc/qtemp(i,k))  ! JPL 2002

      ! H7 : OH + OH ---> H2O + O
      ark(13,i,k) = 1.8e-12_rc     ! JPL 2006

      ! H9 : OH + H2O2 ---> H2O + HO2
      ark(15,i,k) = 1.8e-12_rc     ! JPL 2006

      ! H10 : HO2 + HO2 ---> H2O2 + O2
      ! The overall rate coefficient for this reaction is the sum of a
      ! pressure-independent bimolecular component and a pressure-dependent
      ! termolecular component. Two separate expressions are given for these
      ! rate coefficients. Both components contribute to the overall loss of HO2
      ! under atmospheric conditions and have negative temperature dependencies.
      ! The HO2 + HO2 reaction exhibits a dependence on the H2O concentration
      ! due to the formation of a weakly bound reactive HO2-H2O complex.
      ! The effective rate coefficient in the presence of H2O can be obtained
      ! by multiplying the recommended rate coefficient by the factor given by
      ! Lii et al [915], Kircher and Sander [791]: 1 + 1.4E-21 [H2O] exp(2200/T)
      !
      ! JPL 2006:
      ! ark(16,i,k) = 3.5e-13*exp(430./qtemp(i,k))   &
      !            + 1.7e-33*(qmair(i,k))*exp(1000./qtemp(i,k))
      ! JPL 2010:
      ark(16,i,k) = (1.0_rc + 1.4e-21_rc * qmair(i,k) * h2ocpy(i,k) &
                                   * exp(2200.0_rc/qtemp(i,k)))  &
                  * (3.0e-13_rc * exp(460.0_rc/qtemp(i,k))  &
                             + 2.1e-33_rc * qmair(i,k) * exp(920.0_rc/qtemp(i,k)))

      ! H11 : HO2 + O3 ---> OH + 2 O2
      ark(17,i,k) = 1.0e-14_rc * exp(-490.0_rc/qtemp(i,k))  ! JPL 2002

      ! H13 : H + HO2 ---> 2 OH
      ark(19,i,k) = 7.2e-11_rc

      ! H14 : H + HO2 ---> H2 + O2
      ark(79,i,k) = 6.9e-12_rc   ! JPL 2006

      ! H15 : H + HO2 ---> H2O + O3P
      ark(80,i,k) = 1.6e-12_rc   ! JPL 2002

      ! H16 : OH + H2 ---> H2O + H
      ark(81,i,k) = 2.8e-12_rc * exp(-1800.0_rc/qtemp(i,k)) ! JPL 2006

      ! A.3 : two-body reactions with nitrogen compounds
      !
      ! Z1 : O3P + NO2 ---> NO + O2
      ark(20,i,k) = 5.1e-12_rc * exp(210.0_rc/qtemp(i,k)) ! JPL 2006

      ! Z2 : O3 + NO ---> NO2 + O2
      ark(21,i,k) = 3.0e-12_rc * exp(-1500.0_rc/qtemp(i,k))

      ! Z3 : NO + HO2 ---> NO2 + OH
      ! JPL 2002: ark(22,i,k)=3.5e-12*exp(250./qtemp(i,k))
      ! JPL 2010:
      ark(22,i,k) = 3.3e-12_rc * exp(270.0_rc/qtemp(i,k))

      ! Z5 : OH + HNO3 ---> H2O + NO3
      ! JPL 2006:
      r1 = 6.5e-34_rc * exp(1335.0_rc/qtemp(i,k)) * qmair(i,k)
      r2 = 2.7e-17_rc * exp(2199.0_rc/qtemp(i,k))
      ark(24,i,k) = 2.4e-14_rc * exp(460.0_rc/qtemp(i,k)) + r1/(1.0_rc+r1/r2)

      ! Z8 : OH + HNO4 ---> NO2 + H2O + O2
      ! Brasseur and Solomon (2005) use NO2 + H2O + O2.
      ark(27,i,k) = 1.3e-12_rc * exp(380.0_rc/qtemp(i,k)) ! JPL 2002

      ! Z10 : O3 + NO2 ---> NO3 + O2
      ark(29,i,k) = 1.2e-13_rc * exp(-2450.0_rc/qtemp(i,k)) ! JPL 2002

      ! Z13 : O3P + NO3 ---> NO2 + O2
      ark(84,i,k) = 1.0E-11_rc   ! JPL 2002

      ! Z14 : H + NO2 ---> OH + NO
      ark(85,i,k) = 4.0e-10_rc * exp(-340.0_rc/qtemp(i,k))

      ! A.4 : two-body reactions with chlorine compounds
      !
      ! C1 : CL + O3 ---> CLO + O2
      ark(30,i,k) = 2.3e-11_rc * exp(-200.0_rc/qtemp(i,k))

      ! C2 : CL + H2 ---> HCL + H
      ark(31,i,k) = 3.05e-11_rc * exp(-2270.0_rc/qtemp(i,k)) ! JPL 2006

      ! C3 : CL + H2O2 ---> HCL + HO2
      ark(32,i,k) = 1.1e-11_rc * exp(-980.0_rc/qtemp(i,k))

      ! C4 : CL + HO2 ---> HCL + O2
      ! ark(33,i,k)=1.8e-11*exp(170./qtemp(i,k))
      ark(33,i,k) = 1.4e-11_rc * exp(270.0_rc/qtemp(i,k))  ! JPL 2010

      ! C5 : CL + HO2 ---> OH + CLO
      ! ark(34,i,k)=4.1e-11*exp(-450./qtemp(i,k))
      ark(34,i,k) = 3.6e-11_rc * exp(-375.0_rc/qtemp(i,k))  ! JPL 2010

      ! C6 : CL + OCLO ---> 2 CLO
      ark(35,i,k) = 3.4e-11_rc * exp(160.0_rc/qtemp(i,k))   ! JPL 2002

      ! C7 : CL + NO3 ---> CLO + NO2
      ark(36,i,k) = 2.4e-11_rc

      ! C8 : CLO + O3P ---> CL + O2
      ark(37,i,k) = 2.8e-11_rc * exp(85.0_rc/qtemp(i,k))    ! JPL 2006

      ! C9 : CLO + NO ---> CL + NO2
      ark(38,i,k) = 6.4e-12_rc * exp(290.0_rc/qtemp(i,k))   ! JPL 2002

      ! C11 : CLO + HO2 ---> HOCL + O2
      ! JPL 2002: ark(40,i,k)=2.7e-12*exp(220./qtemp(i,k))
      ! JPL 2010:
      ark(40,i,k) = 2.6e-12_rc * exp(290.0_rc/qtemp(i,k))

      ! C13 : OH + HCL ---> CL + H2O
      ! ark(42,i,k)=2.6e-12*exp(-350./qtemp(i,k))
      ark(42,i,k) = 1.8e-12_rc * exp(-250.0_rc/qtemp(i,k))  ! JPL 2010

      ! C14 : OH + HOCL ---> CLO + H2O
      ark(43,i,k) = 3.0e-12_rc * exp(-500.0_rc/qtemp(i,k))   ! JPL 2002

      ! C15 : HCL + O3P ---> OH + CL
      ark(44,i,k) = 1.0e-11_rc * exp(-3300.0_rc/qtemp(i,k))

      ! C16 : O3P + OCLO ---> CLO + O2
      ark(45,i,k) = 2.4e-12_rc * exp(-960.0_rc/qtemp(i,k))

      ! C17 : OH + OCLO ---> HOCL + O2
      ! ark(46,i,k)=4.5e-13*exp(800./qtemp(i,k))
      ark(46,i,k) = 1.4e-12_rc * exp(600.0_rc/qtemp(i,k))   ! JPL 2010

      ! C18 : NO + OCLO ---> NO2 + CLO
      ark(47,i,k) = 2.5e-12_rc * exp(-600.0_rc/qtemp(i,k))  ! JPL 2002

      ! C19 : O3P + CLONO2 ---> CLO + NO3
      ! JPL 2006 reports unknown products. We assume a 100% branch to CLO
      ! (Brasseur and Solomon, 2005)
      ! ark(48,i,k)=2.9e-12*exp(-800./qtemp(i,k))    ! JPL 2002
      ark(48,i,k) = 3.6e-12_rc * exp(-840.0_rc/qtemp(i,k)) ! JPL 2010

      ! C21 :  HOCL + O3P ---> OH + CLO
      ark(50,i,k) = 1.7e-13_rc

      ! A.5 : two-body reactions with bromine compounds
      !
      ! B1 : BR + O3 ---> BRO + O2
      ! JPL 2006: ark(51,i,k)=1.7e-11*exp(-800./qtemp(i,k))
      ! JPL 2010:
      ark(51,i,k) = 1.6e-11_rc * exp(-780.0_rc/qtemp(i,k))

      ! B2 : BR + HO2 ---> HBR + O2
      ark(52,i,k) = 4.8e-12_rc * exp(-310.0_rc/qtemp(i,k)) ! JPL 2006

      ! B3 : BR + OCLO ---> BRO + CLO
      ark(53,i,k) = 2.6e-11_rc * exp(-1300.0_rc/qtemp(i,k))

      ! B4 : BRO + O3P ---> BR + O2
      ark(54,i,k) = 1.9e-11_rc * exp(230.0_rc/qtemp(i,k))

      ! B5 : BRO + CLO ---> BR + OCLO
      ark(55,i,k) = 9.5e-13_rc * exp(550.0_rc/qtemp(i,k))

      ! B6 : BRO + CLO ---> BR + CLOO ---im4---> BR + CL + O2
      ! Reaction im4 is assumed to be immediate
      ark(56,i,k) = 2.3e-12_rc * exp(260.0_rc/qtemp(i,k))

      ! B7 : BRO + CLO ---> BRCL + O2
      ark(57,i,k) = 4.1e-13_rc * exp(290.0_rc/qtemp(i,k))

      ! B8 : BRO + NO ---> BR + NO2
      ark(58,i,k) = 8.8e-12_rc * exp(260.0_rc/qtemp(i,k)) ! JPL 2002

      ! B9 : BRO + BRO ---> 2 BR + O2
      ! JPL 2006 Note G42 suggests two branches for products: 2BR+O2 (major)
      ! and BR2+O2 (minor). We don't simulate BR2, therefore use only 2BR+O2.
      ark(59,i,k) = 1.5e-12_rc * exp(230.0_rc/qtemp(i,k)) ! JPL 2002

      ! B11 : HBR + OH ---> BR + H2O
      ark(61,i,k) = 5.5e-12_rc * exp(200.0_rc/qtemp(i,k)) ! JPL 2006

      ! B12 : HO2 + BRO ---> HOBR + O2
      ! For products, see note G25 in JPL 2006. Less than 0.4% goes to HBR+O3
      ! so it is not considered here.
      ark(62,i,k) = 4.5e-12_rc * exp(460.0_rc/qtemp(i,k)) ! JPL 2006

      !
      ! Section B) Termolecular reactions
      !
      qlogtt = log(300.0_rc / qtemp(i,k))

      ! O1 : O2 + O3P + M ---> O3 + M
      ark(1,i,k) = 6.0e-34_rc * qmair(i,k) * exp(2.4_rc*qlogtt)  ! JPL 2002

      ! O9 : O3P + O3P + M ---> O2 + M
      ! Brasseur and Solomon 1986
      ark(77,i,k) = 4.7e-33_rc * qmair(i,k) * exp(2.0_rc*qlogtt)

      ! H8 : OH + OH + M ---> H2O2 + M
      zlpl = 6.9e-31_rc * exp(qlogtt)*qmair(i,k)      ! k_0*[M]
      q17 = zlpl / 2.6e-11_rc                         ! k_0*[M]/k_inf
      p17 = exp( g06 * (1.0_rc/(1.0_rc+(log10(q17))**2))) / (1.0_rc+q17)
      ark(14,i,k) = zlpl * p17          ! JPL 2002

      ! H12 : O2 + H + M ---> HO2 + M
      ! JPL-2010 explicitly states m=-0.2
      ! zlpl=4.4e-32*exp(qlogtt*1.3)*qmair(i,k) ! k_0*[M]
      ! q6=zlpl/(4.7e-11*exp(qlogtt*0.2))       ! k_0*[M]/k_inf
      ! p6=exp(g06*(1./(1.+(log10(q6))**2)))/(1.+q6)
      zlpl = 4.4e-32_rc * exp(1.3_rc*qlogtt) * qmair(i,k)   ! k_0*[M]
      q6 = zlpl / (7.5e-11_rc * exp(-0.2_rc*qlogtt))        ! k_0*[M]/k_inf
      p6 = exp( g06*(1._rc/(1._rc+(log10(q6))**2)) ) / (1.0_rc+q6)
      ark(18,i,k) = zlpl * p6

      ! Z4 : NO2 + OH + M ---> HNO3 + M
      ! JPL 2006:
      zlpl = 1.8e-30_rc * exp(3.0_rc*qlogtt) * qmair(i,k) ! k_0*[M]
      q31 = zlpl / 2.8e-11_rc                          ! k_0*[M]/k_inf
      p31 = exp( g06 * (1.0_rc/(1.0_rc+(log10(q31))**2)) ) / (1.0_rc+q31)
      ark(23,i,k) = zlpl * p31

      ! Z6 : NO2 + HO2 + M ---> HNO4 + M
      ! JPL 2006:
      zlpl = 2.0e-31_rc * exp(3.4_rc*qlogtt) * qmair(i,k)  ! k_0*[M]
      q34 = zlpl / (2.9e-12_rc * exp(1.1_rc*qlogtt))       ! k_0*[M]/k_inf
      p34 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q34))**2)) ) / (1.0_rc+q34)
      ark(25,i,k) = zlpl * p34

      ! Z7 : NO2 + NO3 + M ---> N2O5 + M
      zlpl = 2.0e-30_rc * exp(4.4_rc*qlogtt) * qmair(i,k)  ! k_0*[M]
      q28 = zlpl / (1.4e-12_rc * exp(0.7_rc*qlogtt))       ! k_0*[M]/k_inf
      p28 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q28))**2)) ) / (1.0_rc+q28)
      ark(26,i,k) = zlpl * p28

      ! Z11 : O3P + NO + M ---> NO2 + M
      ! JPL 2006:
      zlpl = 9.0e-32_rc * exp(1.5_rc*qlogtt)*qmair(i,k)  ! k_0*[M]
      q37 = zlpl / 3.0e-11_rc                         ! k_0*[M]/k_inf
      p37 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q37))**2)) ) / (1.0_rc+q37)
      ark(82,i,k)=zlpl*p37

      ! Z12 : O3P + NO2 + M ---> NO3 + M
      ! JPL 2002:
      zlpl = 2.5e-31_rc * exp(1.8_rc*qlogtt) * qmair(i,k)  ! k_0*[M]
      q38 = zlpl / (2.2e-11_rc * exp(0.7_rc*qlogtt))       ! k_0*[M]/k_inf
      p38 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q38))**2)) ) / (1.0_rc+q38)
      ark(83,i,k) = zlpl * p38

      ! C10 : NO2 + CLO + M ---> CLONO2 + M
      zlpl = 1.8e-31_rc * exp(3.4_rc*qlogtt) * qmair(i,k) ! k_0*[M]
      q54 = zlpl / (1.5e-11_rc * exp(1.9_rc*qlogtt))       ! k_0*[M]/k_inf
      p54 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q54))**2)) ) / (1.0_rc+q54)
      ark(39,i,k) = zlpl * p54

      ! C12 : CLO + CLO + M ---> CL2O2 + M
      ! JPL 2002:
      ! zlpl=1.6e-32*exp(4.5*qlogtt)*qmair(i,k)  ! k_0*[M]
      ! q74=zlpl/(2.0e-12*exp(2.4*qlogtt))       ! k_0*[M]/k_inf
      ! p74=exp(g06*(1./(1.+(log10(q74))**2)))/(1.+q74)
      ! JPL 2010
      zlpl = 1.6e-32_rc * exp(4.5_rc*qlogtt) * qmair(i,k) ! k_0*[M]
      q74 = zlpl / (3.0e-12_rc*exp(2.0_rc*qlogtt))        ! k_0*[M]/k_inf
      p74 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q74))**2)) ) / (1.0_rc+q74)
      ark(41,i,k) = zlpl * p74

      ! B10 : BRO + NO2 + M ---> BRONO2 + M
      zlpl = 5.2e-31_rc * exp(3.2_rc*qlogtt) * qmair(i,k)  ! k_0*[M]
      q10 = zlpl / (6.9e-12_rc * exp(2.9_rc*qlogtt))       ! k_0*[M]/k_inf
      p10 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q10))**2)) ) / (1.0_rc+q10)
      ark(60,i,k) = zlpl * p10

      !
      ! Section C) Monomolecular reactions
      !
      ! The reaction rate coefficients for these reactions are calculated as
      ! k_mono = ( k_ter / K_eq ) [s-1]    where
      !     k_ter = the effective second order (bimolecular) reaction rate
      !           coefficient for the corresponding (reverse) termolecular
      !           reaction [cm3*molecules-1*s-1] (eg for z9: O3+NO2+M->N2O5+M)
      !      k_eq = the equilibrium constant [cm3*molecules-1] (JPL, section 3).
      !
      ! Z9 : N2O5 + M ---> NO3 + NO2 + M
      ark(28,i,k) = ark(26,i,k) * 3.704e+26_rc * exp(-11000.0_rc/qtemp(i,k)) !JPL 2006

      ! C20 : CL2O2 + M ---> CLO + CLO + M
      ! ark(49,i,k)=ark(41,i,k)*1.075E+27*exp(-8835./qtemp(i,k))       !JPL 2006
      ark(49,i,k) = ark(41,i,k) * 5.814E+26_rc * exp(-8649.0_rc/qtemp(i,k))  !JPL 2010

      !
      !  Section D) Hydrocarbon reactions
      !
      ! HC1 : CH4 + OH ---> CH3 + H2O ---im1---> CH3O2 + H2O
      ! Reaction im1 is assumed to be immediate
      ark(63,i,k) = 2.45e-12_rc * exp(-1775.0_rc/qtemp(i,k)) ! JPL 2002

      ! HC3 : CH4 + CL ---> CH3 + HCL ---im1---> CH3O2 + HCL
      ! Reaction im1 is assumed to be immediate
      ark(65,i,k) = 7.3e-12_rc * exp(-1280.0_rc/qtemp(i,k))  ! JPL 2006

      ! HC4 : CH3O2 + CH3O2 ---> 2 CH3O + O2 ---im2---> 2 HO2 + 2 CH2O
      ! Reaction im2 is assumed to be immediate
      ! JPL has two product paths: 2CH3O+O2 and CH3OH+CH2O+O2.
      ! Only the first is implemented here.
      ark(66,i,k) = 9.5E-14_rc * exp(390.0_rc/qtemp(i,k))    ! JPL 2002

      ! HC5 : CH3O2 + NO ---> CH3O + NO2 ---im2---> CH2O + HO2 + NO2
      ! Reaction im2 is assumed to be immediate
      ark(67,i,k) = 2.8e-12_rc * exp(300.0_rc/qtemp(i,k))    ! JPL 2002

      ! HC6 : CH2O + OH ---> HCO + H2O ---im3---> CO + HO2 + H2O
      ! Reaction im3 is assumed to be immediate
      ark(68,i,k) = 5.5e-12_rc * exp(125.0_rc/qtemp(i,k))    ! JPL 2006

      ! HC7 : CH2O + O3P ---> HCO + OH ---im3---> CO + HO2 + OH
      ! Reaction im3 is assumed to be immediate
      ark(69,i,k) = 3.4e-11_rc * exp(-1600.0_rc/qtemp(i,k))  ! JPL 2002

      ! HC8 : CH2O + CL ---> HCO + HCL ---im3---> CO + HO2 + HCL
      ! Reaction im3 is assumed to be immediate
      ark(70,i,k) = 8.1e-11_rc * exp(-30.0_rc/qtemp(i,k))

      ! HC9 : CH3O2 + HO2 ---> CH3OOH + O2
      ark(71,i,k) = 4.1e-13_rc * exp(750.0_rc/qtemp(i,k))    ! JPL 2002

      ! HC10 : CH3OOH + OH ---> CH3O2 + H2O
      ! JPL 2006 recommends two product branches: CH3O2+H2O (70%) and
      ! CH2OOH+H2O (30%), which should decay rapidly to CH2O+OH+H2O.
      ! We don't have the second branch.
      ark(72,i,k) = 3.8e-12_rc * exp(200.0_rc/qtemp(i,k))    ! JPL 2002

      ! HC11 : CO + OH (---> CO2 + H) ---> CO2 + HO2
      !                            ^             ^^^
      ! Reaction im5 (H+O2+M->HO2+M) is assumed to be immediate. For further
      ! details, see below.
      ! JPL 2006:
      ! The reaction proceeds via two channels: a chemical activation reaction
      ! (CO+OH->CO2+H) and an association reaction (CO+OH->HOCO). In the
      ! presence of O2 the HOCO intermediate is converted to HO2+CO2.
      ! Therefore, for atmospheric conditions the products (from the association
      ! reaction) can be taken to be HO2+CO2. The total loss of reactants is the
      ! sum of the chemical activation branch and the association branch.
      !
      ! References: Pages 1-52, 2-1 and 2-10 of JPL (2006)
      !
      ! Chemical activation branch:
      ! CO + OH + M (---> CO2 + H + M) ---> CO2 + HO2 + M
      ! NB: the notation differs slightly from the usual termolecular form
      zlpl = 1.5e-13_rc * exp(-0.6_rc*qlogtt)                     ! k_0
      q00 = zlpl * qmair(i,k) / (2.1e+9_rc*exp(-6.1_rc*qlogtt))   ! k_0*[M]/k_inf
      p00 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q00))**2)) ) / (1.0_rc+q00)
      zlplp00 = zlpl * p00

      ! Association branch:
      ! CO + OH + M ---> HOCO + M ---> CO2 + HO2 + M
      zlpl = 5.9e-33_rc * exp(1.4_rc*qlogtt) * qmair(i,k)   ! k_0*[M]
      q99 = zlpl / (1.1e-12_rc * exp(-1.3_rc*qlogtt))       ! k_0*[M]/k_inf
      p99 = exp( g06 * (1.0_rc / (1.0_rc+(log10(q99))**2)) ) / (1.0_rc+q99)
      ark(73,i,k) = zlplp00 + zlpl*p99

      ! HC12 : CH3O2 + CLO ---> CH3O + CLOO ---im2,im4---> CH2O + CL + HO2
      ! Reactions im2 and im4 are assumed to be immediate
      ! JPL reports CLOO+CH3O (major) and CH3OCL+O2 (minor) branches,
      ! but no ratios are reported. We use only the first branch.
      ark(74,i,k) = 3.3e-12_rc * exp(-115.0_rc/qtemp(i,k)) ! JPL 2002

      !
      ! Section E) Additional NOx reactions
      !
      ! RN1 : N + NO ---> N2 + O3P
      ark(87,i,k) = 2.1e-11_rc * exp(100.0_rc/qtemp(i,k))

      ! RN2 : N + OH ---> NO + H
      ark(88,i,k) = 5.e-11_rc

      ! RN3 : N + O2 --->  NO + O
      ark(89,i,k) = 1.5e-11_rc * exp(-3600.0_rc/qtemp(i,k))

      ! RN4 : N + HO2 ---> OH + NO
      ark(90,i,k) = 5.e-11_rc

      ! Z6B : HNO4 + M ---> HO2 + NO2
      ark(94,i,k) = ark(25,i,k) * 4.762e+26_rc * exp(-10900.0_rc/qtemp(i,k)) !JPL 2002

      !
      ! Section F) Additional bromine reactions
      !
      ! RB1 : CH3BR + OH ---> CH2BR + H2O ---im6---> CO + BR + 2 H2O
      ! Reaction im6 is assumed to be immediate
      ark(91,i,k) = 2.35e-12_rc * exp(-1300.0_rc/qtemp(i,k)) ! JPL 2006

      ! RB2 : CH3BR + O1D ---> PRODUCTS ---im6---> CO + BRO + OH + H2O
      ! JPL 2006 does not report what the products are. Options are CH3+BRO
      ! or CH2BR+OH. It is not clear how these convert to CO+BRO+OH+H2O.
      ! It appears that oxygen atoms are balanced differently than in RB1.
      ! Assuming that CH3BR+O1D gives CH2BR+OH, the resulting products should
      ! be CO+BR+OH+H2O via im6. Therefore the reaction should be producing BR,
      ! not BRO. However, this detail is of minor importance (McConnell,
      ! personal communication), as long as C, H and BR are conserved.
      ark(92,i,k) = 1.8e-10_rc

      ! BRO + OH ---> HO2 + BR
      ! A=0.97*1.7e-11 (major)
      ark(86,i,k) = 1.649e-11_rc * exp(250.0_rc/qtemp(i,k)) ! JPL 2006

      ! BRO + OH ---> HBR + O2
      ! A=0.03*1.7e-11 (minor)
      ! An upper limit of 3% was reported in JPL 2006 for the HBR yield.
      ark(93,i,k) = 5.1e-13_rc * exp(250.0_rc/qtemp(i,k))   ! JPL 2006

      ! BrONO2 + O(3P) ---> BrO + NO3
      ark(109,i,k) = 1.9e-11_rc * exp(215.0_rc/qtemp(i,k))

      ! Br + CH2O ---> HBr + HCO  ---im+O2--->  HBr + CO + HO2
      ark(110,i,k) = 1.7e-11_rc * exp(-800.0_rc/qtemp(i,k))

      !
      !  Section G) Additional chlorine reactions
      !
      ! CLO + OH ---> HO2 + CL
      ark(95,i,k) = 7.4e-12_rc * exp(270.0_rc/qtemp(i,k))   ! JPL 2002

      ! CLO + OH ---> HCL + O2
      ark(96,i,k) = 6.0e-13_rc * exp(230.0_rc/qtemp(i,k))   ! JPL 2002

      ! CLO + CLO ---> CL2 + O2
      ! JPL-2010 gives three channels:
      !     ClO + ClO -> Cl2 + O2   (29% at 298K)
      !               -> ClOO + Cl  (50% at 298K)
      !               -> OClO + Cl  (21% at 298K0
      ! Since ClOO rapidly decomposes to Cl + O2, the rate assigned to R64
      ! is set to be the sum of the first two channels.
      ark(64,i,k) = 1.0e-12_rc * exp(-1590.0_rc/qtemp(i,k))  &
                 + 3.0e-11_rc * exp(-2450.0_rc/qtemp(i,k))

      ! CL + HOCL ---> CL2 + OH
      ! JPL 2010 states Cl2 + OH are likely to be dominant products and
      ! references two studies showing a >90% yield
      ! ark(97,i,k)=2.5E-12*exp(-130.0/qtemp(i,k))
      ark(97,i,k) = 3.4e-12_rc * exp(-130.0_rc/qtemp(i,k))

      ! CL2 + OH ---> HOCL + CL
      ! ark(98,i,k)=1.4E-12*exp(-900.0/qtemp(i,k))
      ark(98,i,k) = 2.6e-12_rc * exp(-1100.0_rc/qtemp(i,k))

      ! Section H) Reactions for additonal halocarbons and reaction of CFC-11
      !            and CFC-12 with O(1D)

      ! CCl4 + O(1D) ---> 4Cl
      !  Assuming 12% of quoted rate (3.3E-10) is due to quenching.
      ark(101,i,k) = 2.90e-10_rc

      ! CH3CCl3 + OH ---> 3Cl + H2O
      ark(102,i,k) = 1.64e-12_rc * exp(-1520.0_rc/qtemp(i,k))

      ! HCFC-22 + O(1D) ---> Cl
      ! Assume 25% of quoted rate is due to quenching
      ark(103,i,k) = 7.5e-11_rc

      ! HCFC-22 + OH ---> Cl + H2O
      ark(104,i,k) = 1.05e-12_rc * exp(-1600.0_rc/qtemp(i,k))

      ! CH3Cl + OH ---> Cl + H2O
      ark(105,i,k) = 2.4e-12_rc * exp(-1250.0_rc/qtemp(i,k))

      ! CH3Cl + Cl ---> Cl + HCl
      ark(106,i,k) = 2.17e-11_rc * exp(-1130.0_rc/qtemp(i,k))

      ! CFC-11 + O(1D) ---> 3Cl
      ! Assume 12% of quoted rate is due to quenching
      ark(107,i,k) = 2.02e-10_rc

      ! CFC-12 + O(1D) ---> 2Cl
      ! Assume 15% of quoted rate is due to quenching
      ark(108,i,k) = 1.2e-10_rc

      ! CHBr3 + OH ---> 3Br + H2O
      ark(111,i,k) = 1.35e-12_rc*exp(-600.0_rc/qtemp(i,k))

      ! CHBr3 + Cl ---> 3Br + HCl
      ark(112,i,k) = 4.85e-12_rc*exp(-850.0_rc/qtemp(i,k))

      ! CH2Br2 + OH --> 2Br + H2O
      ark(113,i,k) = 2.0e-12_rc*exp(-840.0_rc/qtemp(i,k))

      ! CH2Br2 + Cl --> 2Br + HCl
      ark(114,i,k) = 6.3e-12_rc*exp(-800.0_rc/qtemp(i,k))

    enddo   ! end inner loop I=IL1,IL2
  enddo     ! end outer loop K=1,ILEV

  ! Reactions on background aerosols
  !
  ! These are treated as part of gas-phase chemistry if
  !  1) heterogeneous chemistry is NOT being used, or
  !     => BW: heterogeneous chemistry is always on for gas-phase chemistry
  !  2) point is above the region where heterogeneous chemistry is calculated
  ! In the troposphere, depending on the water vapour mixing ratio, the rate is
  ! set by N2O5HYDRO.

!  if (.not. lpphc) then
!
!    prx1 = 8.0 * vpugc / (vppi*108.0)
!    prx2 = 8.0 * vpugc / (vppi*142.0)
!
!    do k = 1, ilev
!      do i = il1, il2
!        if (h2ocpy(i,k) <= 1.0e-05) then
!
!          ! aerosols 1: N2O5 + H2O(a) ---> 2 HNO3
!          ark(99,i,k) = 0.1 * sqrt(prx1*qtemp(i,k)) * 0.25*ssadphs(i,k)*1.0e-6
!
!          ! aerosols 2: BRONO2 + H2O(a) ---> HOBR + HNO3
!          ark(100,i,k) = 0.8 * sqrt(prx2*qtemp(i,k)) * 0.25*ssadphs(i,k)*1.0e-6
!
!        else
!          ark(99,i,k) = 0.0
!          ark(100,i,k) = 0.0
!        endif
!      enddo
!    enddo
!
!  else

    prx1 = 8.0_rc * vpugc / (vppi*108.0_rc)
    prx2 = 8.0_rc * vpugc / (vppi*142.0_rc)

    do k = 1, jphcsta-1
      do i = il1, il2
        ! aerosols 1: N2O5 + H2O(a) ---> 2 HNO3
        ark(99,i,k) = 0.1_rc * sqrt(prx1*qtemp(i,k)) * 0.25_rc*ssadphs(i,k)*1.0e-6_rc

        ! aerosols 2: BRONO2 + H2O(a) ---> HOBR + HNO3
        ark(100,i,k) = 0.8_rc * sqrt(prx2*qtemp(i,k)) * 0.25_rc*ssadphs(i,k)*1.0e-6_rc
      enddo
    enddo

    do k = jphcsta, ilev
      do i = il1, il2
        ark(99,i,k) = 0.0_rc
        ark(100,i,k) = 0.0_rc
      enddo
    enddo
!  endif
  !
  return
  end subroutine setrk05

! -----------------------------------------------------------------------------

  subroutine n2o5hydro (ark, chdgrox, qtemp, qmair, h2ocpy, sfsaphs, &
                        il1, il2, jphcsta)

  ! ----------------------------------------------------------------------------
  ! D. Plummer, April 14, 2008
  !
  ! Calculation of reaction probability modified to include a temperature and
  ! relative humidity dependence following the function for (NH4)2SO4 of
  ! Davis et al., ACPD, 7, 16119-16153, 2007
  !
  ! Called by mamchmf2.f.
  ! ----------------------------------------------------------------------------

  use msizes, only: ilg, ilev
  use chem_params_mod, only : jpnrks, nchdg, vpbltz, vpugc, vppi
  use phys_consts, only : t1s, mma_kg

  implicit none

  integer, intent(in) :: il1, il2, jphcsta

  real, dimension(ilg,ilev), intent(in) :: sfsaphs
  real(kind=rc), dimension(ilg,ilev), intent(in) :: h2ocpy, qmair, qtemp

  ! Arrays ark and chdgrox are mostly filled by subroutine setrk05, except for
  ! one or two values, which are filled below. Hence intent both in and out.
  real(kind=rc), dimension(jpnrks,ilg,ilev), intent(inout) :: ark   !< reaction rates
  real(kind=rc), dimension(ilg,ilev,nchdg),  intent(inout) :: chdgrox

  ! Define uppermost level where tropospheric aerosols will influence the rate
  ! of N2O5 hydrolysis. Above this, stratospheric representations take over.
  ! In any case, the stratospheric / tropospheric split is based on the local
  ! water vapour mixing ratio.
  integer, parameter :: ntop=17

  ! Constants for the reaction probability function
  ! NB: prb10 is the sum of beta10 and beta11 in Davis et al.
  real(kind=rc), parameter :: prb10 = -4.928857_rc
  real(kind=rc), parameter :: prb11 =  0.028593_rc
  real(kind=rc), parameter :: prb12 = -0.111201_rc

  integer :: i, k
  real(kind=rc) :: fracw, gfac, prc1, prgam, prtl, r1, r2, relh

  ! ---------------------------------------------------------------------------
  ! The aerosol surface area in sfsaphs is in units of m2 / kg air
  ! and must be converted to m2 / m3 of air
  ! The r1 constant converts number density of air (molec cm-3) to air density
  ! having units of kg/m3.
  r1 = 1.0e+6_rc * mma_kg / 6.0221415e+23_rc
  r2 = 8.0_rc * vpugc / (vppi*108.0_rc)

  do k = ntop, ilev
    do i = il1, il2
      if (h2ocpy(i,k) > 1.0e-05_rc) then

        ! Calculate aerosol growth factor based on relative humidity.
        ! GFAC is the ratio of wet radius to dry aerosol radius.

        fracw = merge( 1.0_rc,                                                 &
                       0.0059_rc + 0.9941_rc*exp(-0.003102_rc*(t1s-qtemp(i,k))**2),  &
                       qtemp(i,k) >= t1s )

        relh = min(1.0_rc,                                                   &
                   1.0e4_rc * h2ocpy(i,k) * qmair(i,k) * vpbltz * qtemp(i,k) &
                   / ( fracw*esw(qtemp(i,k)) + (1.0_rc-fracw) * esi(qtemp(i,k)) ))

        if (relh > 0.30_rc) then
          gfac = 1.0_rc + (relh-0.3_rc)*1.43_rc
          prtl = max( qtemp(i,k)-287.0_rc, 0.0_rc )
          prc1 = prb10 + prb11*100.0_rc*relh + prb12*prtl
          prgam = min(1.0_rc/(1.0_rc + exp(-1.0_rc*prc1)), 0.0912_rc)
        else
          gfac = 1.0_rc
          prgam = 0.004_rc
        endif

        ark(99,i,k) = prgam * 0.25_rc * (r2*qtemp(i,k))**0.5  &
                    * real(sfsaphs(i,k), kind=rc) * gfac * gfac * qmair(i,k) * r1

        ! Diagnostic output for PRGAM through the chemical diagnostic array
        chdgrox(i,k,9 ) = prgam
        chdgrox(i,k,10) = real(sfsaphs(i,k), kind=rc)

      endif
    enddo
  enddo
  !
  return
  end subroutine n2o5hydro

! -----------------------------------------------------------------------------

  subroutine coefsetv2 (fb, an2, an0, rj, rk, qmair, dtadv, co2_ppm )

! Called by mamchmf2.f

  use chem_params_mod, only : jpntjv, jpnrks, jpnewt, jpspcs

  implicit none

  real(kind=rc), intent(in) :: co2_ppm, dtadv, qmair
  real(kind=rc), dimension(jpspcs), intent(in) :: an2, an0
  real(kind=rc), dimension(jpntjv), intent(in) :: rj
  real(kind=rc), dimension(jpnrks), intent(in) :: rk

  real(kind=rc), dimension(jpnewt,jpnewt+1), intent(inout) :: fb

  ! Local variables
  integer :: i
  real(kind=rc) :: an43, an44, an45, an46, s1
  real(kind=rc), dimension(jpnewt) :: p, zl

! ------------------------------------------------------------------------------

  an43 = 0.20946_rc * qmair        !O2
  an44 = 0.78084_rc * qmair        !N2

  ! Assume PCSS for atomic N
  an45 = rj(36)*an2(8) / (rk(87)*an2(8)   &
       + rk(88)*an2(5) + rk(89)*an43 + rk(90)*an2(6))
  an46 = co2_ppm * qmair        !CO2

  fb(1,1)  = 2.0_rc*dtadv*rk(77)*an2(1)
  fb(1,2)  = (-rj(3)+rk(2)*an2(1))*dtadv
  fb(1,3)  = -dtadv*rk(3)
  fb(1,4)  = -dtadv*rk(80)*an2(6)
  fb(1,5)  = (-2.0_rc*rk(13)*an2(5)+rk(8)*an2(1))*dtadv
  fb(1,6)  = (-rk(80)*an2(4)+rk(9)*an2(1))*dtadv
  fb(1,8)  = (-rj(36)-rk(87)*an45+rk(82)*an2(1))*dtadv
  fb(1,9)  = (-rj(5)+rk(20)*an2(1) + rk(83)*an2(1))*dtadv
  fb(1,10) = (-rj(6)+rk(84)*an2(1))*dtadv
  fb(1,13) = dtadv*rk(37)*an2(1)
  fb(1,14) = dtadv*rk(48)*an2(1)
  fb(1,15) = dtadv*rk(50)*an2(1)
  fb(1,16) = dtadv*rk(44)*an2(1)
  fb(1,19) = (-rj(14)+rk(45)*an2(1))*dtadv
  fb(1,21) = (-rj(15)+rk(54)*an2(1))*dtadv
  fb(1,23) = dtadv*rk(109)*an2(1)

  fb(2,1)  = (-rk(1)*an43+rk(2)*an2(2))*dtadv
  fb(2,3)  = dtadv*rk(76)*an2(2)
  fb(2,4)  = dtadv*rk(7)*an2(2)
  fb(2,5)  = dtadv*rk(12)*an2(2)
  fb(2,6)  = dtadv*rk(17)*an2(2)
  fb(2,8)  = dtadv*rk(21)*an2(2)
  fb(2,9)  = dtadv*rk(29)*an2(2)
  fb(2,12) = dtadv*rk(30)*an2(2)
  fb(2,20) = dtadv*rk(51)*an2(2)

  fb(3,2)  = (-rj(2)+rk(76)*an2(3))*dtadv

  fb(4,1)  = -dtadv*rk(8)*an2(5)
  fb(4,2)  = dtadv*rk(7)*an2(4)
  fb(4,3)  = -dtadv*rk(78)*an2(35)
  fb(4,5)  = (-rk(8)*an2(1)-rk(73)*an2(34) - rk(81)*an2(35) - rk(88)*an45)*dtadv
  fb(4,6)  = (rk(19)*an2(4) + rk(79)*an2(4) + rk(80)*an2(4)) * dtadv
  fb(4,9)  = dtadv*rk(85)*an2(4)
  fb(4,12) = -dtadv*rk(31)*an2(35)
  fb(4,16) = -dtadv*rj(21)
  fb(4,24) = -dtadv*rj(20)

  fb(5,1)  = (-rk(50)*an2(15) + rk(8)*an2(5) - rk(69)*an2(32) -rk(9)*an2(6) &
           -   rk(44)*an2(16) - rk(10)*an2(29)) * dtadv
  fb(5,2)  = (-rk(17)*an2(6) + rk(12)*an2(5) - rk(7)*an2(4)) * dtadv
  fb(5,3)  = (-2.0*rk(5)*an2(27) - rk(6)*an2(31) - rk(78)*an2(35) &
           -  rk(92)*an2(42)) * dtadv
  fb(5,4)  = (-rk(7)*an2(2) - 2.0*rk(19)*an2(6) - rk(85)*an2(9)) * dtadv
  fb(5,5)  = 2.0_rc*dtadv*(rk(13)*an2(5) + rk(14)*an2(5))
  fb(5,6)  = (-rk(9)*an2(1) - rk(17)*an2(2) + rk(11)*an2(5) -2.0*rk(19)*an2(4) &
           -   rk(22)*an2(8) - rk(34)*an2(12) - rk(90)*an45) * dtadv
  fb(5,7)  = dtadv*rk(27)*an2(5)
  fb(5,8)  = -dtadv*rk(22)*an2(6)
  fb(5,9)  = (rk(23)*an2(5)-rk(85)*an2(4))*dtadv
  fb(5,12) = (-rk(34)*an2(6)-rk(97)*an2(15))*dtadv
  fb(5,13) = (rk(95)*an2(5)+rk(96)*an2(5))*dtadv
  fb(5,15) = (-rk(50)*an2(1) + rk(43)*an2(5) - rj(13) - rk(97)*an2(12)) * dtadv
  fb(5,16) = (-rk(44)*an2(1) + rk(42)*an2(5)) * dtadv
  fb(5,18) = dtadv*rk(98)*an2(5)
  fb(5,19) = dtadv*rk(46)*an2(5)
  fb(5,21) = (rk(86)*an2(5)+rk(93)*an2(5))*dtadv
  fb(5,24) = dtadv*rk(61)*an2(5)
  fb(5,25) = -dtadv*rj(19)

  fb(6,1)  = (-rk(69)*an2(32) + rk(9)*an2(6) - rk(10)*an2(29)) * dtadv
  fb(6,2)  = (rk(17)*an2(6) - rk(12)*an2(5)) * dtadv
  fb(6,4)  = (rk(80)*an2(6) + rk(79)*an2(6) - rk(18)*an43 + rk(19)*an2(6))*dtadv
  fb(6,5)  = (-rk(95)*an2(13) - rk(12)*an2(2) - rk(86)*an2(21)  &
           -   rk(68)*an2(32) + rk(11)*an2(6) - rk(15)*an2(29)) * dtadv
  fb(6,6)  = 2.0*dtadv*rk(16)*an2(6)
  fb(6,7)  = (-rj(10) - rk(94)) * dtadv
  fb(6,8)  = (-rk(67)*an2(26) + rk(22)*an2(6)) * dtadv
  fb(6,9)  = dtadv*rk(25)*an2(6)
  fb(6,12) = (-rk(32)*an2(29) + rk(33)*an2(6) - rk(70)*an2(32) &
           +   rk(34)*an2(6)) * dtadv
  fb(6,13) = (-rk(95)*an2(5) - rk(74)*an2(26) + rk(40)*an2(6)) * dtadv
  fb(6,20) = (rk(52)*an2(6) - rk(110)*an2(32)) * dtadv
  fb(6,21) = (rk(62)*an2(6) - rk(86)*an2(5)) * dtadv
  fb(6,26) = (-4.0*rk(66)*an2(26) + rk(71)*an2(6) - rk(74)*an2(13)  &
           - rk(67)*an2(8)) * dtadv

  fb(7,5)  = dtadv*rk(27)*an2(7)
  fb(7,6)  = -dtadv*rk(25)*an2(9)
  fb(7,9)  = -dtadv*rk(25)*an2(6)

  fb(8,1)  = (-rk(20)*an2(9) + rk(82)*an2(8)) * dtadv
  fb(8,2)  = dtadv*rk(21)*an2(8)
  fb(8,3)  = -2.0_rc*dtadv*rk(4)*an2(30)
  fb(8,4)  = -dtadv*rk(85)*an2(9)
  fb(8,5)  = -dtadv*rk(88)*an45
  fb(8,6)  = (-rk(90)*an45 + rk(22)*an2(8)) * dtadv
  fb(8,9)  = (-rk(20)*an2(1) - rk(85)*an2(4) - rj(5)) * dtadv
  fb(8,10) = -dtadv*rj(7)
  fb(8,13) = dtadv*rk(38)*an2(8)
  fb(8,19) = dtadv*rk(47)*an2(8)
  fb(8,21) = dtadv*rk(58)*an2(8)
  fb(8,26) = dtadv*rk(67)*an2(8)

  fb(9,1)  = (rk(20)*an2(9)-rk(84)*an2(10) + rk(83)*an2(9)-rk(82)*an2(8))*dtadv
  fb(9,2)  = (rk(29)*an2(9) - rk(21)*an2(8))*dtadv
  fb(9,4)  = dtadv*rk(85)*an2(9)
  fb(9,5)  = (rk(23)*an2(9) - rk(27)*an2(7))*dtadv
  fb(9,6)  = (rk(25)*an2(9) - rk(22)*an2(8))*dtadv
  fb(9,7)  = (-rk(27)*an2(5) - rk(94) - rj(10))*dtadv
  fb(9,8)  = (-rk(82)*an2(1) - rk(67)*an2(26) - rk(38)*an2(13) - rk(21)*an2(2) &
           -   rk(47)*an2(19) - rk(58)*an2(21) - rk(22)*an2(6))*dtadv
  fb(9,10) = (rk(26)*an2(9) - rk(36)*an2(12) - rj(6) - rk(84)*an2(1))*dtadv
  fb(9,11) = (-rk(28) - rj(8))*dtadv
  fb(9,12) = -dtadv*rk(36)*an2(10)
  fb(9,13) = (-rk(38)*an2(8) + rk(39)*an2(9))*dtadv
  fb(9,19) = -dtadv*rk(47)*an2(8)
  fb(9,21) = (-rk(58)*an2(8) + rk(60)*an2(9))*dtadv
  fb(9,26) = -dtadv*rk(67)*an2(8)

  fb(10,1) =(-rk(48)*an2(14)-rk(83)*an2(9)+rk(84)*an2(10)-rk(109)*an2(23))*dtadv
  fb(10,2) = -dtadv*rk(29)*an2(9)
  fb(10,5) = -dtadv*rk(24)*an2(28)
  fb(10,9) = (-rk(29)*an2(2) - rk(83)*an2(1) + rk(26)*an2(10))*dtadv
  fb(10,11) = (-rk(28) - rj(8))*dtadv
  fb(10,12) = dtadv*rk(36)*an2(10)
  fb(10,14) = (-rk(48)*an2(1) - rj(11))*dtadv
  fb(10,23) = (-rk(109)*an2(1) - rj(16))*dtadv

  fb(11,9)  = -dtadv*rk(26)*an2(10)
  fb(11,10) = -dtadv*rk(26)*an2(9)

  fb(12,1)  = (-rk(37)*an2(13) - rk(44)*an2(16))*dtadv
  fb(12,2)  = dtadv*rk(30)*an2(12)
  fb(12,3)  = (-rk(103)*an2(40) - 2.0*rk(108)*an2(37)  &
            - 3.0_rc*rk(107)*an2(36) - 4.0*rk(101)*an2(38))*dtadv
  fb(12,5) = (-rk(95)*an2(13) - rk(42)*an2(16) - rk(105)*an2(41)  &
           -   rk(104)*an2(40) - rk(98)*an2(18) - 3.0*rk(102)*an2(39))*dtadv
  fb(12,6) = (rk(33)*an2(12) + rk(34)*an2(12))*dtadv
  fb(12,8) = -dtadv*rk(38)*an2(13)
  fb(12,10) = dtadv*rk(36)*an2(12)
  fb(12,13) = (-rk(56)*an2(21) - rk(95)*an2(5)  &
            - rk(37)*an2(1) - rk(74)*an2(26)- rk(38)*an2(8))*dtadv
  fb(12,14) = -dtadv*rj(11)
  fb(12,15) = (-rj(13) + rk(97)*an2(12))*dtadv
  fb(12,16) = (-rk(44)*an2(1) - rk(42)*an2(5) - rj(21))*dtadv
  fb(12,17) = -2.0_rc*dtadv*rj(12)
  fb(12,18) = (-rk(98)*an2(5) - 2.0*rj(34))*dtadv
  fb(12,19) = dtadv*rk(35)*an2(12)
  fb(12,21) = -dtadv*rk(56)*an2(13)
  fb(12,22) = -dtadv*rj(17)
  fb(12,26) = -dtadv*rk(74)*an2(13)

  fb(13,1) =(-rk(45)*an2(19)-rk(48)*an2(14)-rk(50)*an2(15)+rk(37)*an2(13))*dtadv
  fb(13,2) = -dtadv*rk(30)*an2(12)
  fb(13,5) = (-rk(43)*an2(15) + rk(95)*an2(13) + rk(96)*an2(13))*dtadv
  fb(13,6) = (-rk(34)*an2(12) + rk(40)*an2(13)) * dtadv
  fb(13,8) = (-rk(47)*an2(19) + rk(38)*an2(13)) * dtadv
  fb(13,9) = dtadv*rk(39)*an2(13)
  fb(13,10) = -dtadv*rk(36)*an2(12)
  fb(13,12) = (-rk(30)*an2(2) - rk(34)*an2(6) - 2.0_rc*rk(35)*an2(19) &
            -   rk(36)*an2(10))*dtadv
  fb(13,13) = 2.0_rc*dtadv*(rk(41)*an2(13) + rk(64)*an2(13))
  fb(13,14) = -dtadv*rk(48)*an2(1)
  fb(13,15) = (-rk(43)*an2(5) - rk(50)*an2(1))*dtadv
  fb(13,17) = -2.0_rc*dtadv*rk(49)
  fb(13,19) = (-2.0_rc*rk(35)*an2(12) - rk(45)*an2(1) - rk(47)*an2(8) &
            - rk(53)*an2(20) - rj(14))*dtadv
  fb(13,20) = -dtadv*rk(53)*an2(19)
  fb(13,21) = (rk(55)*an2(13) + rk(56)*an2(13) + rk(57)*an2(13))*dtadv
  fb(13,26) = dtadv*rk(74)*an2(13)

  fb(14,1) = dtadv*rk(48)*an2(14)
  fb(14,9) = -dtadv*rk(39)*an2(13)
  fb(14,13) = -dtadv*rk(39)*an2(9)

  fb(15,1) = dtadv*rk(50)*an2(15)
  fb(15,5) = (-rk(46)*an2(19) - rk(98)*an2(18) + rk(43)*an2(15))*dtadv
  fb(15,6) = -dtadv*rk(40)*an2(13)
  fb(15,12) = dtadv*rk(97)*an2(15)
  fb(15,13) = -dtadv*rk(40)*an2(6)
  fb(15,18) = -dtadv*rk(98)*an2(5)
  fb(15,19) = -dtadv*rk(46)*an2(5)

  fb(16,1)  = dtadv*rk(44)*an2(16)
  fb(16,5)  = (-rk(96)*an2(13) + rk(42)*an2(16))*dtadv
  fb(16,6)  = -dtadv*rk(33)*an2(12)
  fb(16,12) = (-rk(31)*an2(35) - rk(32)*an2(29) - rk(33)*an2(6)    &
            -   rk(65)*an2(31) - rk(70)*an2(32) - rk(106)*an2(41)  &
            -   rk(112)*an2(43) - rk(114)*an2(44)) * dtadv
  fb(16,13) = -dtadv*rk(96)*an2(5)

  fb(17,13) = -2.0_rc*dtadv*rk(41)*an2(13)

  fb(18,5)  = dtadv*rk(98)*an2(18)
  fb(18,12) = -dtadv*rk(97)*an2(15)
  fb(18,13) = -2.0_rc*dtadv*rk(64)*an2(13)
  fb(18,15) = -dtadv*rk(97)*an2(12)

  fb(19,1)  = dtadv*rk(45)*an2(19)
  fb(19,5)  = dtadv*rk(46)*an2(19)
  fb(19,8)  = dtadv*rk(47)*an2(19)
  fb(19,12) = dtadv*rk(35)*an2(19)
  fb(19,13) = -dtadv*rk(55)*an2(21)
  fb(19,20) = dtadv*rk(53)*an2(19)
  fb(19,21) = -dtadv*rk(55)*an2(13)

  fb(20,1)  = -dtadv*rk(54)*an2(21)
  fb(20,2)  = dtadv*rk(51)*an2(20)
  fb(20,5)  = (-rk(61)*an2(24) - rk(86)*an2(21) - rk(91)*an2(42)  &
            -  3.0_rc*rk(111)*an2(43) - 2.0_rc*rk(113)*an2(44))*dtadv
  fb(20,6)  = dtadv*rk(52)*an2(20)
  fb(20,8)  = -dtadv*rk(58)*an2(21)
  fb(20,12) = (-3.0_rc*rk(112)*an2(43) - 2.0_rc*rk(114)*an2(44))*dtadv
  fb(20,13) = (-rk(55)*an2(21) - rk(56)*an2(21))*dtadv
  fb(20,19) = dtadv*rk(53)*an2(20)
  fb(20,21) = (-4.0_rc*rk(59)*an2(21) - rk(54)*an2(1) - rk(55)*an2(13)  &
            -  rk(56)*an2(13) - rk(58)*an2(8) - rk(86)*an2(5) - rj(15))*dtadv
  fb(20,22) = -dtadv*rj(17)
  fb(20,23) = -dtadv*rj(16)
  fb(20,24) = (-rk(61)*an2(5) - rj(20))*dtadv
  fb(20,25) = -dtadv*rj(19)

  fb(21,1)  = (rk(54)*an2(21) - rk(109)*an2(23))*dtadv
  fb(21,2)  = -dtadv*rk(51)*an2(20)
  fb(21,3)  = -dtadv*rk(92)*an2(42)
  fb(21,5)  = (rk(86)*an2(21) + rk(93)*an2(21))*dtadv
  fb(21,6)  = dtadv*rk(62)*an2(21)
  fb(21,8)  = dtadv*rk(58)*an2(21)
  fb(21,9)  = dtadv*rk(60)*an2(21)
  fb(21,13) = (rk(55)*an2(21) + rk(56)*an2(21) + rk(57)*an2(21))*dtadv
  fb(21,19) = -dtadv*rk(53)*an2(20)
  fb(21,20) = (-rk(51)*an2(2) - rk(53)*an2(19))*dtadv
  fb(21,21) = 2.0_rc*dtadv*rk(59)*an2(21)
  fb(21,23) = -dtadv*rk(109)*an2(1)

  fb(22,13) = -dtadv*rk(57)*an2(21)
  fb(22,21) = -dtadv*rk(57)*an2(13)

  fb(23,1)  = dtadv*rk(109)*an2(23)
  fb(23,9)  = -dtadv*rk(60)*an2(21)
  fb(23,21) = -dtadv*rk(60)*an2(9)

  fb(24,5)  = (-rk(93)*an2(21) + rk(61)*an2(24))*dtadv
  fb(24,6)  = -dtadv*rk(52)*an2(20)
  fb(24,20) = (-rk(52)*an2(6) - rk(110)*an2(32))*dtadv
  fb(24,21) = -dtadv*rk(93)*an2(5)

  fb(25,6)  = -dtadv*rk(62)*an2(21)
  fb(25,21) = -dtadv*rk(62)*an2(6)
  fb(25,23) = -dtadv*rk(100)

  fb(26,3)  = -dtadv*rk(6)*an2(31)
  fb(26,5)  = (-rk(63)*an2(31) - rk(72)*an2(33))*dtadv
  fb(26,6)  = dtadv*rk(71)*an2(26)
  fb(26,8)  = dtadv*rk(67)*an2(26)
  fb(26,12) = -dtadv*rk(65)*an2(31)
  fb(26,13) = dtadv*rk(74)*an2(26)
  fb(26,26) = 2.0_rc*dtadv*rk(66)*an2(26)

  p(1) = rk(3)*an2(3) + rk(13)*an2(5)**2 + rk(80)*an2(4)*an2(6)  &
       + rk(87)*an45*an2(8) + rk(89)*an45*an43 + 2.0_rc*rj(1)*an43  &
       + rj(3)*an2(2) + rj(5)*an2(9) + rj(6)*an2(10) + rj(14)*an2(19) &
       + rj(15)*an2(21) + rj(27)*an2(27) + rj(29)*an46 + rj(36)*an2(8)
  p(2) = rk(1)*an2(1)*an43
  p(3) = rj(2)*an2(2) + rj(26)*an2(27) + rj(28)*an2(30)

  p(4) = rk(8)*an2(1)*an2(5) + rk(31)*an2(12)*an2(35) + rk(73)*an2(34)*an2(5) &
       + rk(78)*an2(3)*an2(35) + rk(81)*an2(5)*an2(35) + rk(88)*an45*an2(5)   &
       + rj(18)*an2(27) + rj(20)*an2(24) + rj(21)*an2(16) + rj(22)*an2(32)    &
       + 2.0_rc*rj(25)*an2(31) + 2.0_rc*rj(27)*an2(27)

  s1 = 2.0_rc*rk(5)*an2(3)*an2(27) + rk(6)*an2(3)*an2(31) + rk(7)*an2(4)*an2(2)  &
     + rk(9)*an2(1)*an2(6) + rk(10)*an2(1)*an2(29) + rk(17)*an2(6)*an2(2)     &
     + 2.0_rc*rk(19)*an2(4)*an2(6) + rk(22)*an2(8)*an2(6)                        &
     + rk(34)*an2(12)*an2(6) + rk(44)*an2(16)*an2(1) + rk(50)*an2(15)*an2(1)

  p(5) = s1 + rk(69)*an2(32)*an2(1) + rk(78)*an2(3)*an2(35)    &
       + rk(85)*an2(9)*an2(4) + rk(90)*an45*an2(6) + rk(92)*an2(42)*an2(3)  &
       + rk(97)*an2(12)*an2(15) + 2.0*rj(4)*an2(29) + rj(9)*an2(28)         &
       + rj(13)*an2(15) + rj(18)*an2(27) + rj(19)*an2(25) + rj(23)*an2(33)

  p(6) = rk(10)*an2(1)*an2(29) + rk(12)*an2(5)*an2(2) + rk(15)*an2(5)*an2(29) &
       + rk(18)*an2(4)*an43 + rk(32)*an2(12)*an2(29) + 2.0_rc*rk(66)*an2(26)**2  &
       + rk(67)*an2(26)*an2(8) + rk(68)*an2(32)*an2(5) + rk(69)*an2(32)*an2(1) &
       + rk(70)*an2(32)*an2(12) + rk(74)*an2(26)*an2(13)                 &
       + rk(86)*an2(21)*an2(5) + rk(94)*an2(7) + rk(95)*an2(13)*an2(5)   &
       + rk(110)*an2(20)*an2(32) + rj(10)*an2(7) + rj(22)*an2(32)        &
       + rj(23)*an2(33) + 2.0_rc*rj(24)*an2(31) + 2.0_rc*rj(25)*an2(31)

  p(7) = rk(25)*an2(9)*an2(6)

  p(8) = 2.0_rc*rk(4)*an2(3)*an2(30) + rk(20)*an2(9)*an2(1)        &
       + rk(85)*an2(9)*an2(4) + rk(88)*an45*an2(5) + rk(89)*an45*an43  &
       + rk(90)*an45*an2(6) + rj(5)*an2(9) + rj(7)*an2(10)

  p(9) = rk(21)*an2(8)*an2(2) + rk(22)*an2(8)*an2(6) + rk(27)*an2(7)*an2(5) &
       + rk(28)*an2(11) + rk(36)*an2(12)*an2(10) + rk(38)*an2(13)*an2(8)    &
       + rk(47)*an2(19)*an2(8) + rk(58)*an2(21)*an2(8) + rk(67)*an2(26)*an2(8) &
       + rk(82)*an2(8)*an2(1) + rk(84)*an2(10)*an2(1) + rk(94)*an2(7)       &
       + rj(6)*an2(10) + rj(8)*an2(11) + rj(9)*an2(28) + rj(10)*an2(7)

  p(10) = rk(24)*an2(28)*an2(5) + rk(28)*an2(11) + rk(29)*an2(9)*an2(2)   &
       + rk(48)*an2(14)*an2(1) + rk(83)*an2(9)*an2(1) + rk(109)*an2(23)*an2(1) &
       + rj(8)*an2(11) + rj(11)*an2(14) + rj(16)*an2(23)

  p(11) = rk(26)*an2(9)*an2(10)

  s1 = rk(56)*an2(21)*an2(13) + 3.0_rc*rk(107)*an2(36)*an2(3)    &
     + rk(104)*an2(40)*an2(5) + rk(38)*an2(13)*an2(8)         &
     + 2.0_rc*rk(108)*an2(37)*an2(3) + rk(103)*an2(40)*an2(3)    &
     + rk(42)*an2(16)*an2(5) + 4.0_rc*rk(101)*an2(38)*an2(3)     &
     + 3.0_rc*rk(102)*an2(39)*an2(5) + rk(74)*an2(26)*an2(13)    &
     + rk(37)*an2(13)*an2(1) + rk(95)*an2(13)*an2(5)+ rk(98)*an2(18)*an2(5)

  p(12) = s1 + rk(44)*an2(16)*an2(1) + rk(105)*an2(41)*an2(5) &
        + 3.0_rc*rj(31)*an2(36) + rj(21)*an2(16) + 4.0_rc*rj(38)*an2(38)  &
        + 2.0_rc*rj(12)*an2(17) + 2.0_rc*rj(34)*an2(18) + 3.0_rc*rj(39)*an2(39) &
        + 2.0_rc*rj(32)*an2(37) + rj(40)*an2(41) + rj(41)*an2(40)      &
        + rj(11)*an2(14)+ rj(17)*an2(22) + rj(13)*an2(15)

  p(13) = rk(30)*an2(12)*an2(2) + rk(34)*an2(12)*an2(6)      &
        + 2.0_rc*rk(35)*an2(12)*an2(19) + rk(36)*an2(12)*an2(10)  &
        + rk(43)*an2(15)*an2(5) + rk(45)*an2(19)*an2(1)        &
        + rk(47)*an2(19)*an2(8) + rk(48)*an2(14)*an2(1) + 2.0_rc*rk(49)*an2(17) &
        + rk(50)*an2(15)*an2(1) + rk(53)*an2(20)*an2(19)+ rj(14)*an2(19)

  p(14) = rk(39)*an2(13)*an2(9)
  p(15) = rk(40)*an2(13)*an2(6) + rk(46)*an2(19)*an2(5) + rk(98)*an2(18)*an2(5)

  p(16) = an2(12)*(rk(31)*an2(35) + rk(32)*an2(29) + rk(33)*an2(6)   &
        + rk(65)*an2(31) + rk(70)*an2(32) + rk(106)*an2(41) + rk(112)*an2(43) &
        + rk(114)*an2(44)) + rk(96)*an2(13)*an2(5)

  p(17) = rk(41)*an2(13)*an2(13)
  p(18) = rk(64)*an2(13)*an2(13) + rk(97)*an2(12)*an2(15)
  p(19) = rk(55)*an2(21)*an2(13)

  p(20) = rk(54)*an2(21)*an2(1) + rk(55)*an2(21)*an2(13)   &
        + rk(56)*an2(21)*an2(13) + rk(58)*an2(21)*an2(8)   &
        + 2.0_rc*rk(59)*an2(21)*an2(21) + rk(61)*an2(24)*an2(5)  &
        + rk(86)*an2(21)*an2(5) + rk(91)*an2(42)*an2(5)    &
        + 3.0_rc*an2(43)*(rk(111)*an2(5) + rk(112)*an2(12))   &
        + 2.0_rc*an2(44)*(rk(113)*an2(5) + rk(114)*an2(12)) + rj(15)*an2(21)   &
        + rj(16)*an2(23) + rj(17)*an2(22) + rj(19)*an2(25) + rj(20)*an2(24) &
        + rj(37)*an2(42) + 3.0_rc*rj(42)*an2(43) + 2.0_rc*rj(43)*an2(44)

  p(21) = rk(51)*an2(20)*an2(2) + rk(53)*an2(20)*an2(19)   &
        + rk(92)*an2(42)*an2(3) + rk(109)*an2(23)*an2(1)

  p(22) = rk(57)*an2(21)*an2(13)
  p(23) = rk(60)*an2(21)*an2(9)

  p(24) = rk(52)*an2(20)*an2(6) + rk(93)*an2(21)*an2(5)    &
        + rk(110)*an2(20)*an2(32)

  p(25) = rk(62)*an2(21)*an2(6)+rk(100)*an2(23)

  p(26) = rk(6)*an2(3)*an2(31) + rk(63)*an2(31)*an2(5)   &
        + rk(65)*an2(31)*an2(12) + rk(72)*an2(33)*an2(5) &
        + rj(37)*an2(42) + rj(40)*an2(41)

  zl(1) = 2.0_rc*rk(77)*an2(1) + rk(1)*an43 + rk(2)*an2(2) + rk(8)*an2(5)     &
        + rk(9)*an2(6) + rk(10)*an2(29) + rk(20)*an2(9) + rk(37)*an2(13)   &
        + rk(44)*an2(16) + rk(45)*an2(19) + rk(48)*an2(14) +rk(50)*an2(15) &
        + rk(54)*an2(21) + rk(69)*an2(32) + rk(82)*an2(8)+ rk(83)*an2(9)   &
        + rk(84)*an2(10) +rk(109)*an2(23)

  zl(2) = rk(2)*an2(1) + rk(7)*an2(4) + rk(12)*an2(5) + rk(17)*an2(6)     &
        + rk(21)*an2(8) + rk(29)*an2(9)+ rk(30)*an2(12) + rk(51)*an2(20)  &
        + rk(76)*an2(3) + rj(2) + rj(3)

  zl(3) = rk(3) + rk(4)*an2(30) + rk(5)*an2(27) + rk(6)*an2(31)            &
        + rk(75)*an2(30) + rk(76)*an2(2) + rk(78)*an2(35) + rk(92)*an2(42) &
        + rk(101)*an2(38) + rk(103)*an2(40) + rk(107)*an2(36) + rk(108)*an2(37)

  zl(4) = rk(7)*an2(2) + rk(18)*an43 + rk(19)*an2(6) + rk(79)*an2(6)  &
        + rk(80)*an2(6)+rk(85)*an2(9)

  zl(5) = rk(72)*an2(33) + rk(95)*an2(13) + rk(98)*an2(18) + rk(27)*an2(7)    &
        + rk(73)*an2(34) + rk(12)*an2(2) + rk(86)*an2(21) + rk(93)*an2(21)    &
        + rk(61)*an2(24) + rk(11)*an2(6) + rk(42)*an2(16) + rk(102)*an2(39)   &
        + rk(105)*an2(41) + rk(63)*an2(31) + rk(104)*an2(40) + rk(24)*an2(28) &
        + rk(91)*an2(42) + rk(88)*an45 + rk(81)*an2(35) + rk(8)*an2(1)        &
        + rk(96)*an2(13) + rk(43)*an2(15) + rk(23)*an2(9) + rk(46)*an2(19)    &
        + rk(15)*an2(29) + rk(68)*an2(32) + rk(111)*an2(43) + rk(113)*an2(44) &
        + 2.0_rc*(rk(14) + rk(13))*an2(5)

  zl(6) = 2.0_rc*rk(16)*an2(6) + rk(9)*an2(1) + rk(11)*an2(5) + rk(90)*an45   &
        + rk(17)*an2(2) + rk(19)*an2(4) + rk(22)*an2(8) + rk(25)*an2(9)    &
        + rk(33)*an2(12) + rk(34)*an2(12) + rk(40)*an2(13) + rk(52)*an2(20) &
        + rk(62)*an2(21) + rk(71)*an2(26) + rk(79)*an2(4) + rk(80)*an2(4)

  zl(7) = rk(27)*an2(5) + rk(94) + rj(10)

  zl(8) = rk(21)*an2(2) + rk(22)*an2(6) + rk(38)*an2(13) + rk(47)*an2(19)  &
        + rk(58)*an2(21) + rk(67)*an2(26) + rk(82)*an2(1) + rk(87)*an45 + rj(36)

  zl(9) = rk(20)*an2(1) + rk(23)*an2(5) + rk(25)*an2(6) + rk(26)*an2(10)   &
        + rk(29)*an2(2) + rk(39)*an2(13) + rk(60)*an2(21) + rk(83)*an2(1)  &
        + rk(85)*an2(4) + rj(5)

  zl(10) = rk(26)*an2(9) + rk(36)*an2(12) + rk(84)*an2(1) + rj(6) + rj(7)
  zl(11) = rk(28) + rk(99) + rj(8)

  zl(12) = rk(30)*an2(2) + rk(31)*an2(35) + rk(32)*an2(29) + rk(33)*an2(6)  &
         + rk(34)*an2(6) + rk(35)*an2(19) + rk(36)*an2(10) + rk(65)*an2(31) &
         + rk(70)*an2(32) + rk(97)*an2(15) + rk(112)*an2(43) + rk(114)*an2(44)

  zl(13) = 2.0_rc*(rk(41) + rk(64))*an2(13) + rk(37)*an2(1) + rk(38)*an2(8)    &
         + rk(39)*an2(9) + rk(40)*an2(6) + rk(55)*an2(21) + rk(56)*an2(21)  &
         + rk(57)*an2(21) + rk(74)*an2(26) + rk(95)*an2(5) + rk(96)*an2(5)

  zl(14) = rk(48)*an2(1) + rj(11)

  zl(15) = rk(43)*an2(5) + rk(50)*an2(1) + rk(97)*an2(12)+rj(13)
  zl(16) = rk(42)*an2(5) + rk(44)*an2(1) + rj(21)
  zl(17) = rk(49) + rj(12)
  zl(18) = rk(98)*an2(5) + rj(34)

  zl(19) = rk(35)*an2(12) + rk(45)*an2(1) + rk(46)*an2(5) + rk(47)*an2(8)  &
         + rk(53)*an2(20) + rj(14)

  zl(20) = rk(51)*an2(2) + rk(52)*an2(6) + rk(53)*an2(19) + rk(110)*an2(32)

  zl(21) = 2.0_rc*rk(59)*an2(21) + rk(54)*an2(1) + rk(55)*an2(13)   &
         + rk(56)*an2(13) + rk(57)*an2(13) + rk(58)*an2(8) + rk(93)*an2(5) &
         + rk(60)*an2(9) + rk(62)*an2(6) + rk(86)*an2(5) + rj(15)

  zl(22) = rj(17)
  zl(23) = rk(100) + rk(109)*an2(1) + rj(16)
  zl(24) = rk(61)*an2(5) + rj(20)
  zl(25) = rj(19)
  zl(26) = 2.0_rc*rk(66)*an2(26) + rk(67)*an2(8) + rk(71)*an2(6) + rk(74)*an2(13)

  ! Add the diagonal elements and the left-hand side
  do i = 1, jpnewt
    fb(i,i) = fb(i,i) + 1.0_rc + dtadv*zl(i)
    fb(i,jpnewt+1) = an0(i) - an2(i) + dtadv*(p(i) - an2(i)*zl(i))
  enddo

  return
  end subroutine coefsetv2

! -----------------------------------------------------------------------------

  subroutine semimpv2 (an2, an0, rj, rk, qmair, dtadv, co2_ppm )
! calling names       (an2  an0 arj ark airrow  dtadv  co2_ppm )

  ! ----------------------------------------------------------------------------
  ! Purpose: Update species not included in the Jacobian by using a
  !          semi-implicit expression for C(t+1).
  !
  ! Called by mamchmf2.F90.
  ! ----------------------------------------------------------------------------

  use chem_params_mod, only : jpntjv, jpnrks, jpspcs

  implicit none

  real(kind=rc), intent(in) :: co2_ppm, dtadv, qmair
  real(kind=rc), dimension(jpntjv), intent(in) :: rj
  real(kind=rc), dimension(jpnrks), intent(in) :: rk

  real(kind=rc), dimension(jpspcs), intent(inout) :: an2, an0

  ! Local work arrays
  real(kind=rc) :: an46
  real(kind=rc), dimension(7)  :: qpa
  real(kind=rc), dimension(18) :: qzla

  ! ---------------------------------------------------------------------------
  an46 = co2_ppm * qmair     !CO2

  qpa(1) = an2(5)*(rk(11)*an2(6) + rk(13)*an2(5) + rk(15)*an2(29)  &
         + rk(24)*an2(28) + rk(27)*an2(7) + rk(42)*an2(16) + rk(43)*an2(15)  &
         + rk(61)*an2(24) + rk(63)*an2(31) + rk(68)*an2(32) + rk(72)*an2(33) &
         + rk(81)*an2(35) + 2.0_rc*rk(91)*an2(42) + rk(102)*an2(39)   &
         + rk(104)*an2(40) + rk(105)*an2(41) + rk(111)*an2(43)     &
         + rk(113)*an2(44)) + rk(80)*an2(4)*an2(6) + rk(92)*an2(42)*an2(3)

  qpa(2) = rk(23)*an2(9)*an2(5) + 2.0_rc*rk(99)*an2(11) + rk(100)*an2(23)
  qpa(3) = rk(14)*an2(5)*an2(5) + rk(16)*an2(6)*an2(6)
  qpa(4) = an2(26)*(2.0*rk(66)*an2(26) + rk(67)*an2(8)+rk(74)*an2(13)) &
         + rj(23)*an2(33)

  qpa(5) = rk(71)*an2(26)*an2(6)

  qpa(6) = an2(32)*(rk(68)*an2(5) + rk(69)*an2(1) + rk(70)*an2(12)  &
         + rk(110)*an2(20) + rj(22) + rj(30)) + rk(91)*an2(42)*an2(5)  &
         + rk(92)*an2(42)*an2(3) + an2(31)*(rj(24) + rj(25)) + rj(29)*an46

  qpa(7) = rk(79)*an2(4)*an2(6) + rj(24)*an2(31) + rj(26)*an2(27)   &
         + rj(30)*an2(32)

  qzla(1)  = rk(5)*an2(3) + rj(18) + rj(26) + rj(27)
  qzla(2)  = rk(24)*an2(5) + rj(9)
  qzla(3)  = rk(10)*an2(1) + rk(15)*an2(5) + rk(32)*an2(12) + rj(4)
  qzla(4)  = rk(4)*an2(3) + rk(75)*an2(3) + rj(28)
  qzla(5)  = rk(6)*an2(3) + rk(63)*an2(5) + rk(65)*an2(12) + rj(24) + rj(25)

  qzla(6)  = rk(68)*an2(5) + rk(69)*an2(1) + rk(70)*an2(12) &
           + rk(110)*an2(20) + rj(22) + rj(30)

  qzla(7)  = rk(72)*an2(5) + rj(23)
  qzla(8)  = rk(73)*an2(5)
  qzla(9)  = rk(31)*an2(12) + rk(78)*an2(3) + rk(81)*an2(5)
  qzla(10) = rk(107)*an2(3) + rj(31)
  qzla(11) = rk(108)*an2(3) + rj(32)
  qzla(12) = rk(101)*an2(3) + rj(38)
  qzla(13) = rk(102)*an2(5) + rj(39)
  qzla(14) = rk(103)*an2(3) + rk(104)*an2(5)  + rj(41)
  qzla(15) = rk(105)*an2(5) + rk(106)*an2(12) + rj(40)
  qzla(16) = rk(91)*an2(5)  + rk(92)*an2(3)   + rj(37)
  qzla(17) = rk(111)*an2(5) + rk(112)*an2(12) + rj(42)
  qzla(18) = rk(113)*an2(5) + rk(114)*an2(12) + rj(43)

  an2(27) = (an0(27) + qpa(1)*dtadv)/(1.0_rc + qzla(1)*dtadv)
  an2(28) = (an0(28) + qpa(2)*dtadv)/(1.0_rc + qzla(2)*dtadv)
  an2(29) = (an0(29) + qpa(3)*dtadv)/(1.0_rc + qzla(3)*dtadv)
  an2(30) = an0(30)/(1.0_rc + qzla(4)*dtadv)
  an2(31) = an0(31)/(1.0_rc + qzla(5)*dtadv)
  an2(32) = (an0(32) + qpa(4)*dtadv)/(1.0_rc + qzla(6)*dtadv)
  an2(33) = (an0(33) + qpa(5)*dtadv)/(1.0_rc + qzla(7)*dtadv)
  an2(34) = (an0(34) + qpa(6)*dtadv)/(1.0_rc + qzla(8)*dtadv)
  an2(35) = (an0(35) + qpa(7)*dtadv)/(1.0_rc + qzla(9)*dtadv)
  an2(36) = an0(36)/(1.0_rc + qzla(10)*dtadv)
  an2(37) = an0(37)/(1.0_rc + qzla(11)*dtadv)
  an2(38) = an0(38)/(1.0_rc + qzla(12)*dtadv)
  an2(39) = an0(39)/(1.0_rc + qzla(13)*dtadv)
  an2(40) = an0(40)/(1.0_rc + qzla(14)*dtadv)
  an2(41) = an0(41)/(1.0_rc + qzla(15)*dtadv)
  an2(42) = an0(42)/(1.0_rc + qzla(16)*dtadv)
  an2(43) = an0(43)/(1.0_rc + qzla(17)*dtadv)
  an2(44) = an0(44)/(1.0_rc + qzla(18)*dtadv)
  !
  return
  end subroutine semimpv2

! -----------------------------------------------------------------------------

  subroutine chdiag (chltrox, chlsrox, chdgrox, oxlfr, an2, an0, qmair, &
                     emiswrk, rj, rk, co2_ppm, step, indxtrp, &
                     indxlst, il1, il2, ilg, ilev, jpspcs)

  ! Tracer specification routine for CanESM5
  ! Called by mamchmf2.f
  ! ---------------------------------------------------------------------------

  use chem_params_mod, only : jpntjv, jpnrks, nchdg, nchl
  implicit none

  integer, intent(in) :: il1, il2, ilev, ilg, jpspcs
  integer, dimension(ilg), intent(in) :: indxlst, indxtrp

  real(kind=rc), intent(in) :: co2_ppm, step
  real(kind=rc), dimension(ilg,ilev), intent(in) :: emiswrk, qmair
  real(kind=rc), dimension(jpspcs,ilg,ilev), intent(in) :: an2, an0
  real(kind=rc), dimension(jpntjv,ilg,ilev), intent(in) ::  rj
  real(kind=rc), dimension(jpnrks,ilg,ilev), intent(in) ::  rk

  real(kind=rc), dimension(ilg,nchl), intent(inout)       :: chlsrox, chltrox
  real(kind=rc), dimension(ilg,ilev,nchdg), intent(inout) :: chdgrox

  real(kind=rc), dimension(ilg,ilev), intent(out) :: oxlfr

  ! Locally defined variables
  integer :: i, k
  real(kind=rc) :: an43, an44, an45, an46, b1, c1, pr1, pr2, pr3, prx1
  real(kind=rc) :: zl1, zl2, zl3, zl9, zl10, zl11
! -----------------------------------------------------------------------------

! Vertical integration of total chemical tendencies from the diagnosed thermal
! tropopause (given by indxtrp) to the ground
  do i = il1, il2
    do k = indxtrp(i), ilev
      prx1 = 0.5_rc / emiswrk(i,k)

      chltrox(i,3)  = chltrox(i,3)  + prx1*(an2(2,i,k)  - an0(2,i,k))
      chltrox(i,8)  = chltrox(i,8)  + prx1*(an2(30,i,k) - an0(30,i,k))
      chltrox(i,11) = chltrox(i,11) + prx1*(an2(31,i,k) - an0(31,i,k))
      chltrox(i,12) = chltrox(i,12) + prx1*(an2(34,i,k) - an0(34,i,k))
      chltrox(i,13) = chltrox(i,13) + prx1*(an2(35,i,k) - an0(35,i,k))
      chltrox(i,14) = chltrox(i,14) + prx1*(an2(36,i,k) - an0(36,i,k))
      chltrox(i,15) = chltrox(i,15) + prx1*(an2(37,i,k) - an0(37,i,k))
      chltrox(i,16) = chltrox(i,16) + prx1*(an2(38,i,k) - an0(38,i,k))
      chltrox(i,18) = chltrox(i,18) + prx1*(an2(40,i,k) - an0(40,i,k))
      chltrox(i,19) = chltrox(i,19) + prx1*(an2(41,i,k) - an0(41,i,k))
      chltrox(i,20) = chltrox(i,20) + prx1*(an2(42,i,k) - an0(42,i,k))
    enddo
  enddo

! Vertical integration of total chemical tendencies in the lowermost
! stratosphere defined as between 100 hPa (indxlst) and the thermal tropopause
! (given by indxtrp)
  do i = il1, il2
    do k = indxlst(i), indxtrp(i)
      prx1 = 0.5_rc / emiswrk(i,k)
      chlsrox(i,3) = chlsrox(i,3) + prx1*(an2(2,i,k) - an0(2,i,k))
    enddo
  enddo
!
! Vertical integration of total chemical tendencies from the top of the model
! down to the thermal tropopause (given by indxtrp)
  do i = il1, il2
    do k = 1, indxtrp(i)-1
      prx1 = 0.5_rc / emiswrk(i,k)

      chlsrox(i,8)  = chlsrox(i,8) +  prx1*(an2(30,i,k) - an0(30,i,k))
      chlsrox(i,11) = chlsrox(i,11) + prx1*(an2(31,i,k) - an0(31,i,k))
      chlsrox(i,12) = chlsrox(i,12) + prx1*(an2(34,i,k) - an0(34,i,k))
      chlsrox(i,13) = chlsrox(i,13) + prx1*(an2(35,i,k) - an0(35,i,k))
      chlsrox(i,14) = chlsrox(i,14) + prx1*(an2(36,i,k) - an0(36,i,k))
      chlsrox(i,15) = chlsrox(i,15) + prx1*(an2(37,i,k) - an0(37,i,k))
      chlsrox(i,16) = chlsrox(i,16) + prx1*(an2(38,i,k) - an0(38,i,k))
      chlsrox(i,18) = chlsrox(i,18) + prx1*(an2(40,i,k) - an0(40,i,k))
      chlsrox(i,19) = chlsrox(i,19) + prx1*(an2(41,i,k) - an0(41,i,k))
      chlsrox(i,20) = chlsrox(i,20) + prx1*(an2(42,i,k) - an0(42,i,k))
    enddo
  enddo

! Vertical integration of Ox chemical production and destruction rate between
! the tropopause (indxtrp) and the ground.
! The factor of step in prx1 is to remove the factor of dt in emiswrk.
  do i = il1, il2
    do k = indxtrp(i), ilev
      prx1 = 0.5_rc * step / emiswrk(i,k)

      an43 = 0.20946_rc*qmair(i,k)     ! O2
      an44 = 0.78084_rc*qmair(i,k)     ! N2
      an45 = rj(36,i,k)*an2(8,i,k) / (rk(87,i,k)*an2(8,i,k)  &
           + rk(88,i,k)*an2(5,i,k) + rk(89,i,k)*an43 + rk(90,i,k)*an2(6,i,k))
      an46 = co2_ppm*qmair(i,k)     !CO2

    ! Define the rate of the NOx-O3 null cycle
      b1 = rj(5,i,k)*an2(9,i,k) - rk(21,i,k)*an2(8,i,k)*an2(2,i,k)

    ! Define the rate of the NO2-NO3 null cycle
      c1 = rj(6,i,k)*an2(10,i,k) - rk(29,i,k)*an2(9,i,k)*an2(2,i,k)

    ! Ox chemical production
      pr1 = rk(13,i,k)*an2(5,i,k)**2 + rk(80,i,k)*an2(4,i,k)*an2(6,i,k) &
          + rk(87,i,k)*an45*an2(8,i,k) + rk(89,i,k)*an45*an43           &
          + 2.0_rc*rj(1,i,k)*an43 + rj(14,i,k)*an2(19,i,k)              &
          + rj(15,i,k)*an2(21,i,k) + rj(27,i,k)*an2(27,i,k)             &
          + rj(29,i,k)*an46 + rj(36,i,k)*an2(8,i,k)

      pr3 = rj(26,i,k)*an2(27,i,k) + rj(28,i,k)*an2(30,i,k)
      chltrox(i,1) = chltrox(i,1) + prx1*(pr1 + pr3 + max(b1,0.0_rc) &
                     + max(c1,0.0_rc))

    ! Ox chemical destruction
      zl1 = 2.0_rc*rk(77,i,k)*an2(1,i,k) + rk(2,i,k)*an2(2,i,k)  &
          + rk(8,i,k)*an2(5,i,k)   + rk(9,i,k)*an2(6,i,k)     &
          + rk(10,i,k)*an2(29,i,k) + rk(20,i,k)*an2(9,i,k)    &
          + rk(37,i,k)*an2(13,i,k) + rk(44,i,k)*an2(16,i,k)   &
          + rk(45,i,k)*an2(19,i,k) + rk(48,i,k)*an2(14,i,k)   &
          + rk(50,i,k)*an2(15,i,k) + rk(54,i,k)*an2(21,i,k)   &
          + rk(69,i,k)*an2(32,i,k) + rk(82,i,k)*an2(8,i,k)    &
          + rk(83,i,k)*an2(9,i,k)  + rk(84,i,k)*an2(10,i,k)

      zl2 = rk(2,i,k)*an2(1,i,k)  + rk(7,i,k)*an2(4,i,k)     &
          + rk(12,i,k)*an2(5,i,k) + rk(17,i,k)*an2(6,i,k)    &
          + rk(30,i,k)*an2(12,i,k)+rk(51,i,k)*an2(20,i,k)+ rk(76,i,k)*an2(3,i,k)

      zl3 = rk(4,i,k)*an2(30,i,k) + rk(5,i,k)*an2(27,i,k)    &
          + rk(6,i,k)*an2(31,i,k) + rk(75,i,k)*an2(30,i,k)   &
          + rk(76,i,k)*an2(2,i,k) + rk(78,i,k)*an2(35,i,k)   &
          + rk(92,i,k)*an2(38,i,k)

      chltrox(i,2) = chltrox(i,2) + prx1*(zl1*an2(1,i,k) + zl2*an2(2,i,k)  &
                   + zl3*an2(3,i,k) - min(b1,0.0_rc) - min(c1,0.0_rc))
    enddo
  enddo

  ! 3-D rate of Ox chemical production
  do k = 1, ilev
    do i = il1, il2

      an43 = 0.20946_rc * qmair(i,k)     ! O2
      an44 = 0.78084_rc * qmair(i,k)     ! N2
      an45 = rj(36,i,k)*an2(8,i,k) / (rk(87,i,k)*an2(8,i,k) &
           + rk(88,i,k)*an2(5,i,k) + rk(89,i,k)*an43 + rk(90,i,k)*an2(6,i,k))
      an46 = co2_ppm * qmair(i,k)     ! CO2

      ! Define the rate of the NOx-O3 null cycle
      b1 = rj(5,i,k)*an2(9,i,k) - rk(21,i,k)*an2(8,i,k)*an2(2,i,k)

      ! Define the rate of the NO2-NO3 null cycle
      c1 = rj(6,i,k)*an2(10,i,k) - rk(29,i,k)*an2(9,i,k)*an2(2,i,k)

      pr1 = rk(13,i,k)*an2(5,i,k)**2 + rk(80,i,k)*an2(4,i,k)*an2(6,i,k)  &
          + rk(87,i,k)*an45*an2(8,i,k) + rk(89,i,k)*an45*an43  &
          + 2.0_rc*rj(1,i,k)*an43 + rj(14,i,k)*an2(19,i,k)        &
          + rj(15,i,k)*an2(21,i,k) + rj(27,i,k)*an2(27,i,k)    &
          + rj(29,i,k)*an46 + rj(36,i,k)*an2(8,i,k)

      pr3 = rj(26,i,k)*an2(27,i,k) + rj(28,i,k)*an2(30,i,k)
      chdgrox(i,k,1) = pr1 + pr3 + max(b1,0.0_rc) + max(c1,0.0_rc)
    enddo
  enddo

  ! 3-D rate of Ox chemical destruction
  do k = 1, ilev
    do i = il1, il2

      ! Define the rate of the NOx-O3 null cycle
      b1 = rj(5,i,k)*an2(9,i,k) - rk(21,i,k)*an2(8,i,k)*an2(2,i,k)

      ! Define the rate of the NO2-NO3 null cycle
      c1 = rj(6,i,k)*an2(10,i,k) - rk(29,i,k)*an2(9,i,k)*an2(2,i,k)

      zl1 = 2.0_rc*rk(77,i,k)*an2(1,i,k)  + rk(2,i,k)*an2(2,i,k)   &
          +     rk(8,i,k)*an2(5,i,k)   + rk(9,i,k)*an2(6,i,k)   &
          +     rk(10,i,k)*an2(29,i,k) + rk(20,i,k)*an2(9,i,k)  &
          +     rk(37,i,k)*an2(13,i,k) + rk(44,i,k)*an2(16,i,k) &
          +     rk(45,i,k)*an2(19,i,k) + rk(48,i,k)*an2(14,i,k) &
          +     rk(50,i,k)*an2(15,i,k) + rk(54,i,k)*an2(21,i,k) &
          +     rk(69,i,k)*an2(32,i,k) + rk(82,i,k)*an2(8,i,k)  &
          +     rk(83,i,k)*an2(9,i,k)  + rk(84,i,k)*an2(10,i,k)

      zl2 = rk(2,i,k)*an2(1,i,k)   + rk(7,i,k)*an2(4,i,k)    &
          + rk(12,i,k)*an2(5,i,k)  + rk(17,i,k)*an2(6,i,k)   &
       + rk(30,i,k)*an2(12,i,k) + rk(51,i,k)*an2(20,i,k) + rk(76,i,k)*an2(3,i,k)

      zl3 = rk(4,i,k)*an2(30,i,k) + rk(5,i,k)*an2(27,i,k)    &
          + rk(6,i,k)*an2(31,i,k) + rk(75,i,k)*an2(30,i,k)   &
          + rk(76,i,k)*an2(2,i,k)+rk(78,i,k)*an2(35,i,k)+ rk(92,i,k)*an2(38,i,k)

      chdgrox(i,k,2) = zl1*an2(1,i,k)  &
                     + zl2*an2(2,i,k) + zl3*an2(3,i,k)-min(b1,0.0_rc)-min(c1,0.0_rc)

  ! 3-D rate of CH4 chemical destruction
      chdgrox(i,k,3) = an2(31,i,k) * ( rk(6,i,k)*an2(3,i,k) + rk(63,i,k)*an2(5,i,k) &
                     + rk(65,i,k)*an2(12,i,k) + rj(24,i,k) + rj(25,i,k) )

  ! 3-D average OH concentration
      chdgrox(i,k,4) = an2(5,i,k)

  ! Average rate constant for N2O5 hydrolysis
  !     chdgrox(i,k,10) = rk(99,i,k)

  ! 3-D average NO3 concentration
      chdgrox(i,k,14) = an2(10,i,k)
    enddo
  enddo

  ! 3-D photochemical production rate of Ox using an expanded definition 
  ! of Ox: O3 + O(1D) + O(3P) + NO2 + HNO4 + 2xNO3 + 3xN2O5

  do k = 1, ilev
    do i = il1, il2

      an43 = 0.20946_rc * qmair(i,k)     ! O2
      an44 = 0.78084_rc * qmair(i,k)     ! N2
      an45 = rj(36,i,k)*an2(8,i,k) / (rk(87,i,k)*an2(8,i,k) &
           + rk(88,i,k)*an2(5,i,k) + rk(89,i,k)*an43 + rk(90,i,k)*an2(6,i,k))
      an46 = co2_ppm * qmair(i,k)     ! CO2

      pr1 =     rk(13,i,k)*an2(5,i,k)*an2(5,i,k)   &
          +     rk(22,i,k)*an2(8,i,k)*an2(6,i,k)   &
          + 2.0_rc*rk(24,i,k)*an2(28,i,k)*an2(5,i,k)  &
          +     rk(38,i,k)*an2(13,i,k)*an2(8,i,k)  &
          +     rk(47,i,k)*an2(19,i,k)*an2(8,i,k)  &
          +     rk(48,i,k)*an2(14,i,k)*an2(1,i,k)  &
          +     rk(58,i,k)*an2(21,i,k)*an2(8,i,k)  &
          + rk(67,i,k)*an2(26,i,k)*an2(8,i,k) + rk(80,i,k)*an2(4,i,k)*an2(6,i,k)

      pr2 =     rk(87,i,k)*an45*an2(8,i,k) + rk(89,i,k)*an45*an43   &
          + 2.0_rc*rj(1,i,k)*an43 + rj(9,i,k)*an2(28,i,k)              &
          + 2.0_rc*rj(11,i,k)*an2(14,i,k) + rj(14,i,k)*an2(19,i,k)     &
          +     rj(15,i,k)*an2(21,i,k) + 2.0_rc*rj(16,i,k)*an2(23,i,k) &
          +     rj(26,i,k)*an2(27,i,k) + rj(27,i,k)*an2(27,i,k)     &
          +     rj(28,i,k)*an2(30,i,k) + rj(29,i,k)*an46 + rj(36,i,k)*an2(8,i,k)

      chdgrox(i,k,11) = pr1 + pr2
    enddo
  enddo

  ! 3-D photochemical destruction rate of Ox using the expanded definition.
  ! The Ox photochemical loss frequency (s-1) is saved in oxlfr for use in
  ! the calculation of the diagnostic stratospheric ozone tracer.
  do k = 1, ilev
    do i = il1, il2

      zl1 = 2.0_rc*rk(2,i,k)*an2(2,i,k)  +      rk(8,i,k)*an2(5,i,k)   &
          +     rk(9,i,k)*an2(6,i,k)  +      rk(10,i,k)*an2(29,i,k) &
          + 2.0_rc*rk(20,i,k)*an2(9,i,k)  +     rk(37,i,k)*an2(13,i,k) &
          +     rk(44,i,k)*an2(16,i,k) +     rk(45,i,k)*an2(19,i,k) &
          +     rk(50,i,k)*an2(15,i,k) +     rk(54,i,k)*an2(21,i,k) &
          +     rk(69,i,k)*an2(32,i,k) + 2.0_rc*rk(77,i,k)*an2(1,i,k)  &
          + 2.0_rc*rk(84,i,k)*an2(10,i,k)

      zl2 = rk(7,i,k)*an2(4,i,k)   +     rk(12,i,k)*an2(5,i,k)    &
          + rk(17,i,k)*an2(6,i,k)  +     rk(30,i,k)*an2(12,i,k)   &
          + rk(51,i,k)*an2(20,i,k) + 2.0_rc*rk(76,i,k)*an2(3,i,k)

      zl3 = rk(4,i,k)*an2(30,i,k)   + rk(5,i,k)*an2(27,i,k)   &
          + rk(6,i,k)*an2(31,i,k)   + rk(75,i,k)*an2(30,i,k)  &
          + rk(78,i,k)*an2(35,i,k)  + rk(92,i,k)*an2(42,i,k)  &
          + rk(101,i,k)*an2(38,i,k) + rk(103,i,k)*an2(40,i,k) &
          + rk(107,i,k)*an2(36,i,k) + rk(108,i,k)*an2(37,i,k)

      zl9 = rk(23,i,k)*an2(5,i,k)  + rk(39,i,k)*an2(13,i,k)   &
          + rk(60,i,k)*an2(21,i,k) + rk(85,i,k)*an2(4,i,k)

      zl10 = rk(36,i,k)*an2(12,i,k) + 2.0_rc*rj(7,i,k)
      zl11 = 3.0_rc*rk(99,i,k)

      prx1 = zl1*an2(1,i,k) + zl2*an2(2,i,k) + zl3*an2(3,i,k)   &
           + zl9*an2(9,i,k) + zl10*an2(10,i,k) + zl11*an2(11,i,k)

      chdgrox(i,k,12) = prx1

      oxlfr(i,k) = prx1 / ( an2(1,i,k) + an2(2,i,k) + an2(3,i,k)  &
                          + an2(9,i,k) + an2(10,i,k) + an2(11,i,k) )
    enddo
  enddo

  !
  return
  end subroutine chdiag

! -----------------------------------------------------------------------------

end module mam_chem_mod
