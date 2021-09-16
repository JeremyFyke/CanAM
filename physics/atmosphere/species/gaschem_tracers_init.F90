!>\file
!>\brief Initialization function for gas-phase chemistry species (tracers).
!!
!! @author Routine author name(s)
!

 integer function gaschem_tracers_init(start_idx)
   use tracers_info_mod, only: ntracgas, tracer_add, init_agcm_tracers, &
                               itox, itnx, itc9, itbx, itn5, ithx, itn7, itt5, &
                               ithb, itmm, itco, itha, itmh, ithd, itc7, itc4, &
                               itf1, itf2, itf3, itf4, itf5, itf6, itcb, itbf, &
                               itdb, itny, itcy, itcz, itbz, itta, ittb, itx1, &
                               itx2, itx3, ito1, itoo, ito3, itn1, itn2, itn3, &
                               itn4, itc1, itc6, itoc, itc3, itc5, itbr, itbo, &
                               itob, itbc, itbn, itt6, ith0, ithh, ith1, ith2, &
                               itm2, itc2, itbga1, itshno, itsh2o

   implicit none

   integer, intent(in) :: start_idx

   integer :: ii, idx

   gaschem_tracers_init = -1

   ntracgas = 61                ! Total number of gas phase chemistry species

   idx = start_idx

   idx = idx + 1; itox = idx; init_agcm_tracers(idx) % name = "  OX"      ! => 1
   idx = idx + 1; itnx = idx; init_agcm_tracers(idx) % name = "  NX"      ! => 2
   idx = idx + 1; itc9 = idx; init_agcm_tracers(idx) % name = "  C9"      ! => 3
   idx = idx + 1; itbx = idx; init_agcm_tracers(idx) % name = "  BX"      ! => 4
   idx = idx + 1; itn5 = idx; init_agcm_tracers(idx) % name = "  N5"      ! => 5
   idx = idx + 1; ithx = idx; init_agcm_tracers(idx) % name = "  HX"      ! => 6
   idx = idx + 1; itn7 = idx; init_agcm_tracers(idx) % name = "  N7"      ! => 7
   idx = idx + 1; itt5 = idx; init_agcm_tracers(idx) % name = "  T5"      ! => 8
   idx = idx + 1; ithb = idx; init_agcm_tracers(idx) % name = "  HB"      ! => 9
   idx = idx + 1; itmm = idx; init_agcm_tracers(idx) % name = "  MM"      ! => 10
   idx = idx + 1; itco = idx; init_agcm_tracers(idx) % name = "  CO"      ! => 11
   idx = idx + 1; itha = idx; init_agcm_tracers(idx) % name = "  HA"      ! => 12
   idx = idx + 1; itmh = idx; init_agcm_tracers(idx) % name = "  MH"      ! => 13
   idx = idx + 1; ithd = idx; init_agcm_tracers(idx) % name = "  HD"      ! => 14
   idx = idx + 1; itc7 = idx; init_agcm_tracers(idx) % name = "  C7"      ! => 15
   idx = idx + 1; itc4 = idx; init_agcm_tracers(idx) % name = "  C4"      ! => 16
   idx = idx + 1; itf1 = idx; init_agcm_tracers(idx) % name = "  F1"      ! => 17
   idx = idx + 1; itf2 = idx; init_agcm_tracers(idx) % name = "  F2"      ! => 18
   idx = idx + 1; itf3 = idx; init_agcm_tracers(idx) % name = "  F3"      ! => 19
   idx = idx + 1; itf4 = idx; init_agcm_tracers(idx) % name = "  F4"      ! => 20
   idx = idx + 1; itf5 = idx; init_agcm_tracers(idx) % name = "  F5"      ! => 21
   idx = idx + 1; itf6 = idx; init_agcm_tracers(idx) % name = "  F6"      ! => 22
   idx = idx + 1; itcb = idx; init_agcm_tracers(idx) % name = "  CB"      ! => 23
   idx = idx + 1; itbf = idx; init_agcm_tracers(idx) % name = "  BF"      ! => 24
   idx = idx + 1; itdb = idx; init_agcm_tracers(idx) % name = "  DB"      ! => 25
   idx = idx + 1; itny = idx; init_agcm_tracers(idx) % name = "  NY"      ! => 26
   idx = idx + 1; itcy = idx; init_agcm_tracers(idx) % name = "  CY"      ! => 27
   idx = idx + 1; itcz = idx; init_agcm_tracers(idx) % name = "  CZ"      ! => 28
   idx = idx + 1; itbz = idx; init_agcm_tracers(idx) % name = "  BZ"      ! => 29
   idx = idx + 1; itta = idx; init_agcm_tracers(idx) % name = "  TA"      ! => 30
   idx = idx + 1; ittb = idx; init_agcm_tracers(idx) % name = "  TB"      ! => 31
   idx = idx + 1; itx1 = idx; init_agcm_tracers(idx) % name = "  X1"      ! => 32
   idx = idx + 1; itx2 = idx; init_agcm_tracers(idx) % name = "  X2"      ! => 33
   idx = idx + 1; itx3 = idx; init_agcm_tracers(idx) % name = "  X3"      ! => 34
   idx = idx + 1; ito1 = idx; init_agcm_tracers(idx) % name = "  O1"      ! => 35
   idx = idx + 1; itoo = idx; init_agcm_tracers(idx) % name = "  OO"      ! => 36
   idx = idx + 1; ito3 = idx; init_agcm_tracers(idx) % name = "  O3"      ! => 37
   idx = idx + 1; itn1 = idx; init_agcm_tracers(idx) % name = "  N1"      ! => 38
   idx = idx + 1; itn2 = idx; init_agcm_tracers(idx) % name = "  N2"      ! => 39
   idx = idx + 1; itn3 = idx; init_agcm_tracers(idx) % name = "  N3"      ! => 40
   idx = idx + 1; itn4 = idx; init_agcm_tracers(idx) % name = "  N4"      ! => 41
   idx = idx + 1; itc1 = idx; init_agcm_tracers(idx) % name = "  C1"      ! => 42
   idx = idx + 1; itc6 = idx; init_agcm_tracers(idx) % name = "  C6"      ! => 43
   idx = idx + 1; itoc = idx; init_agcm_tracers(idx) % name = "  OC"      ! => 44
   idx = idx + 1; itc3 = idx; init_agcm_tracers(idx) % name = "  C3"      ! => 45
   idx = idx + 1; itc5 = idx; init_agcm_tracers(idx) % name = "  C5"      ! => 46
   idx = idx + 1; itbr = idx; init_agcm_tracers(idx) % name = "  BR"      ! => 47
   idx = idx + 1; itbo = idx; init_agcm_tracers(idx) % name = "  BO"      ! => 48
   idx = idx + 1; itob = idx; init_agcm_tracers(idx) % name = "  OB"      ! => 49
   idx = idx + 1; itbc = idx; init_agcm_tracers(idx) % name = "  BC"      ! => 50
   idx = idx + 1; itbn = idx; init_agcm_tracers(idx) % name = "  BN"      ! => 51
   idx = idx + 1; itt6 = idx; init_agcm_tracers(idx) % name = "  T6"      ! => 52
   idx = idx + 1; ith0 = idx; init_agcm_tracers(idx) % name = "  H0"      ! => 53
   idx = idx + 1; ithh = idx; init_agcm_tracers(idx) % name = "  HH"      ! => 54
   idx = idx + 1; ith1 = idx; init_agcm_tracers(idx) % name = "  H1"      ! => 55
   idx = idx + 1; ith2 = idx; init_agcm_tracers(idx) % name = "  H2"      ! => 56
   idx = idx + 1; itm2 = idx; init_agcm_tracers(idx) % name = "  M2"      ! => 57
   idx = idx + 1; itc2 = idx; init_agcm_tracers(idx) % name = "  C2"      ! => 58
   idx = idx + 1; itbga1 = idx; init_agcm_tracers(idx) % name = "BGA1"    ! => 59
   idx = idx + 1; itshno = idx; init_agcm_tracers(idx) % name = "SHNO"    ! => 60
   idx = idx + 1; itsh2o = idx; init_agcm_tracers(idx) % name = "SH2O"    ! => 61
   !
   ! * Set default gas species tracer attributes
   !
   do ii = 1, ntracgas
      idx = start_idx + ii
      init_agcm_tracers(idx) % lng_name = "'GAS PHASE SPECIE "//init_agcm_tracers(idx) % name
      init_agcm_tracers(idx) % adv      = 1     ! Only for advected tracers, over-rides below
      init_agcm_tracers(idx) % phs      = 1     ! Only for advected tracers, over-rides below
      init_agcm_tracers(idx) % srf      = 0
      init_agcm_tracers(idx) % wet      = 0
      init_agcm_tracers(idx) % dry      = 0
      init_agcm_tracers(idx) % cch      = 0     !?? Should be 1 for convective traansport?
      init_agcm_tracers(idx) % ic       = 1     ! Only for advected tracers, over-rides below
  !   When running with chemistry, set molecular weights for gas tracers.
  !   The MW values are used to convert between mass and volume mixing ratios.
  !   Aerosol quantities are generally given as mass mixing ratios, but this
  !   makes little sense for gas tracers. Dave Plummer therefore worked around
  !   it by setting all gas-phase species to have the same molecular weight as
  !   dry air (28.970 g/mol), so that mass and volume mixing ratios are numerically identical.
      init_agcm_tracers(idx) % mw       = 28.970
      init_agcm_tracers(idx) % xref     = 0.0
      init_agcm_tracers(idx) % xpow     = 1.0
      init_agcm_tracers(idx) % bndc     = 0
   end do

   ! Set over-rides for non-advected gas species
   do ii = 35, ntracgas
      idx = start_idx + ii
      init_agcm_tracers(idx) % adv      = 0
      init_agcm_tracers(idx) % phs      = 0
      init_agcm_tracers(idx) % ic       = 0
   end do

   ! Over-rides for prescribed surface fluxes
   init_agcm_tracers(start_idx+1) % srf = -2
   init_agcm_tracers(start_idx+2) % srf = -2
   init_agcm_tracers(start_idx+8) % srf = -1
   init_agcm_tracers(start_idx+10) % srf = -1
   init_agcm_tracers(start_idx+11) % srf = -1
   init_agcm_tracers(start_idx+14) % srf = -1
   do ii = 17, 25
      idx = start_idx + ii
      init_agcm_tracers(idx) % srf = -1
   end do

   ! Over-rides for background concentration
   init_agcm_tracers(start_idx+1) % bndc = 1.0000E-06      ! OX - modified for lower lid
   init_agcm_tracers(start_idx+2) % bndc = 1.0000E-08      ! NX - modified for lower lid
   init_agcm_tracers(start_idx+8) % bndc = 3.1585E-07      ! T5  N2O - year 2000
   init_agcm_tracers(start_idx+10) % bndc = 1.7510E-06     ! MM  CH4 - year 2000
   init_agcm_tracers(start_idx+11) % bndc = 6.0000E-08     ! CO
   init_agcm_tracers(start_idx+14) % bndc = 5.0000E-07     ! HD  H2
   init_agcm_tracers(start_idx+17) % bndc = 2.6345E-10     ! F1  CFC-11 - year 2000
   init_agcm_tracers(start_idx+18) % bndc = 6.6082E-10     ! F2  CFC-12 - year 2000
   init_agcm_tracers(start_idx+19) % bndc = 9.9370E-11     ! F3  CCl4 - year 2000
   init_agcm_tracers(start_idx+20) % bndc = 5.6148E-11     ! F4  CH3CCl3 - year 2000
   init_agcm_tracers(start_idx+21) % bndc = 2.1337E-10     ! F5  HCFC-22 - year 2000
   init_agcm_tracers(start_idx+22) % bndc = 5.5001E-10     ! F6  CH3Cl - year 2000
   init_agcm_tracers(start_idx+23) % bndc = 1.6653E-11     ! CB  CH3Br - year 2000
   init_agcm_tracers(start_idx+24) % bndc = 1.2000E-12     ! BF  CHBr3
   init_agcm_tracers(start_idx+25) % bndc = 1.2000E-12     ! DB  CH2Br2

   ! Over-rides for reference 'xref' values
   init_agcm_tracers(start_idx+30) % xref = 1.50E-08       !   TA - tropospheric NOx
   init_agcm_tracers(start_idx+31) % xref = 5.00E-09       !   TB - tropospheric HNO3

   gaschem_tracers_init = start_idx + ntracgas

   return
 end function gaschem_tracers_init
