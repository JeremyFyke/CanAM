!>\file read_chem_forcings.F90
!>\brief Read specified chemistry forcings from input file(s).
!!
!! Note that this routine returns early after initializing the CO2 emission fields
!! if 'is_init' logical is .true.
!!
!! @author routine author name(s)
!
 subroutine read_chem_forcings(kount, is_init, is_mdayt, ijpak, ijpakz, lon1, mynode)
  use compak
  use io_labels,         only : ls, lh, lf, lx, lo, lace, lair, lsad
  use comopen,           only : nuch, nuox, nuvt, nuem, nutr, nutp, nupf, nuoz_rad,       &
                                nusfcem, nuso4, nussad, nuacftem, nuxsfx
  use times_mod,         only : iday, mday, mdayt, incd
  use tracers_info_mod,  only : itraflx, modl_tracers
  use em_scenarios_defs, only : irefmne, irefyre, irefyrv, irefmnv, irefyro, irefyra, &
                                ioffyrv, ivtau, num_em_aero, ind_bc, ind_oc, ind_sulf

  use chem_params_mod,   only : nlvarc, levssad
  use agcm_types_mod,    only : phys_options
  use agcm_types_mod,    only : phys_diag

  use read_def_arrays_mod, only : getssad, getsfsa, getemis, getacem

  implicit none

  integer, intent(in)    :: ijpak
  integer, intent(in)    :: ijpakz
  integer, intent(in)    :: kount
  integer, intent(in)    :: lon1
  integer, intent(in)    :: mynode
  logical, intent(in)    :: is_init
  logical, intent(in)    :: is_mdayt


  integer :: mdayt1
  integer :: mdaytp
  integer :: mon
  integer :: mon1
  integer :: mon_next
  integer :: n
  integer :: nam
  logical :: pffrc
  character(len=8) :: plafrc_file
  real, dimension(:), pointer :: emistmp1, emistmp2
  integer, external :: nc4to8

  if (is_init) then
  !
  ! * Initialize CO2 emission fields so that they are defined in case
  ! * we are running with specified_co2. That ensures we can
  ! * save these emissions for all cases.
  !
     eco2pak = 0.
     eco2pal = 0.
     if (phys_options%explvol) then
        vtaupak = 0.
        vtaupal = 0.
     end if
  else
     call getmdayt(mdayt, mdayt1, iday, mon, mon1)
  end if

  if (is_mdayt .or. is_init) then
     if (phys_options%carbon) then
        if (.not. phys_options%specified_co2) then
         !
         !     * get monthly co2 surface emission values.
         !
           if (mynode==0) print *, '0before getco2e: iday, mdayt, irefyre, irefmne = ', &
                                 iday, mdayt, irefyre, irefmne
           call getco2e(eco2pak, eco2pal, lon1, nlat, &
                        irefyre, irefmne, kount, ijpak, nuem)
        end if
     end if
    !
     if (phys_options%explvol) then
     !
     !         * get monthly volcanic aerosol optical depth values
     !
        if (ivtau == 1) then ! sato-like
           call getvtau(vtaupak, vtaupal, lon1, nlat, &
                        irefyrv, irefmnv, kount, ijpak, nuvt)
        else if (ivtau == 2) then ! ethz
           call get_strat_aerosol_optics(sw_ext_sa_pak, & ! output
                                         sw_ext_sa_pal, &
                                         sw_ssa_sa_pak, &
                                         sw_ssa_sa_pal, &
                                         sw_g_sa_pak, &
                                         sw_g_sa_pal, &
                                         lw_ext_sa_pak, &
                                         lw_ext_sa_pal, &
                                         lw_ssa_sa_pak, &
                                         lw_ssa_sa_pal, &
                                         lw_g_sa_pak, &
                                         lw_g_sa_pal, &
                                         w055_ext_sa_pak, &
                                         w055_ext_sa_pal, &
                                         w110_ext_sa_pak, &
                                         w110_ext_sa_pal, &
                                         pressure_sa_pak, &
                                         pressure_sa_pal, &
                                         incd, & ! input
                                         kount, &
                                         irefyrv, &
                                         irefmnv, &
                                         ioffyrv, &
                                         ilat, &
                                         nuvt, &
                                         ijpakz, &
                                         nlat, &
                                         lonsz, &
                                         levsa, &
                                         nbs, &
                                         nbl)
        end if

        if (is_init) then
!
!         * initialize tropopause pressure climatology
!         * troppal gets jan average values
!         * troppak gets dec average values
!
           call getggbx(troppal, nc4to8("TROP"), nutp, lon1, nlat, 1,  1)
           call getggbx(troppak, nc4to8("TROP"), nutp, lon1, nlat, 12, 1)
           rewind nutp

           return
        end if
!
!           * get tropopause pressure for next month
!
        mon_next = iday/30+2
        if (mon_next > 12) mon_next = 1
        if (mon_next == 1) rewind nutp
        call getggbx(troppal, nc4to8("TROP"), nutp, lon1, nlat, mon_next, 1)
     end if
    !
     if (itraflx /= 0) then
       !
       ! * Read specified tracer surface flux from a file as run is progressing.
       !
       do n=1,ntrac
         if (modl_tracers(n)%srf == 1) then
            nam = nc4to8(modl_tracers(n)%name)
            call getxfxx(nuxsfx, xsfxpak(1,n), xsfxpal(1,n), &
                         lon1, nlat, incd, iday, mdaytp, kount, ijpak, nam)
         end if
       end do
     end if
    !
  end if

  !     * input of tracer emissions.
  !--------------------------------------------------------
  !     * 3d atmospheric chemical fields.
  !
  call getchem4(dmsopak, dmsopal, edmspak, edmspal,          &
                suz0pak, suz0pal, pdsfpak, pdsfpal,          &
                ohpak,   ohpal,                              &
                h2o2pak, h2o2pal, o3pak,   o3pal,            &
                no3pak,  no3pal,  hno3pak, hno3pal,          &
                nh3pak,  nh3pal,  nh4pak,  nh4pal,           &
                lon1, nlat,levox, incd, iday, mdayt, mdayt1, &
                kount, ijpak, nuch, nuox, lx)
  !
  !     * secondary organic aerosol from voa production.
  !
  call getcac2(eostpak, eostpal, &
               lon1, nlat, incd, iday, mdayt, mdayt1, &
               kount, ijpak, nuch)

  if (phys_options%transient_aerosol_emissions) then
  !
  !     * 3d wild fire emission factors.
  !
        call getwfh2(fbbcpak, fbbcpal, lon1, nlat, levwf, incd, iday, &
                     mdayt, mdayt1, mon, mon1, kount, ijpak, nuch, lf)
  !
  !     * 3d aircraft emission factors.
  !
        call getach2(fairpak, fairpal, lon1, nlat, levair, incd, iday, &
                     mdayt, mdayt1, mon, mon1, kount, ijpak, nuch, lair)

    if (phys_options%emists) then
  !
  !     * future, anthropogenic and anthropogenically-influenced
  !     * emissions.
  !
        call gettemi2(sairpak, ssfcpak, sbiopak, sshipak, sstkpak, sfirpak, &
                      sairpal, ssfcpal, sbiopal, sshipal, sstkpal, sfirpal, &
                      "SAIR", "SSFC", "SBIO", "SSHP", "SSTK", "SFIR",       &
                      lon1, nlat, incd, irefyra(ind_sulf), kount, ijpak, nutr)
        call gettemi2(oairpak, osfcpak, obiopak, oshipak, ostkpak, ofirpak, &
                      oairpal, osfcpal, obiopal, oshipal, ostkpal, ofirpal, &
                      "OAIR", "OSFC", "OBIO", "OSHP", "OSTK", "OFIR",       &
                      lon1, nlat, incd, irefyra(ind_oc), kount, ijpak, nutr)
        call gettemi2(bairpak, bsfcpak, bbiopak, bshipak, bstkpak, bfirpak, &
                      bairpal, bsfcpal, bbiopal, bshipal, bstkpal, bfirpal, &
                      "BAIR", "BSFC", "BBIO", "BSHP", "BSTK", "BFIR",       &
                      lon1, nlat, incd, irefyra(ind_bc), kount, ijpak, nutr)
    endif
  end if

  if (phys_options%pla) then
     if (phys_diag%pfrc) then
        ! Open the monthly PLAFRC file for reading
        write(plafrc_file, "(A6,I0)") "PLAFRC", mon
        inquire(file=trim(plafrc_file), exist=pffrc)
        if (.not. pffrc)  call xit('CHEM_INPUT_FORCINGS', -1)

        open(nupf, file=trim(plafrc_file), form="UNFORMATTED")

        call getfrc (amldfpak, reamfpak, veamfpak, fr1fpak,  fr2fpak,  &
                     ssldfpak, ressfpak, vessfpak, dsldfpak, redsfpak, &
                     vedsfpak, bcldfpak, rebcfpak, vebcfpak, ocldfpak, &
                     reocfpak, veocfpak, zcdnfpak, bcicfpak, bcdpfpak, &
                     amldfpal, reamfpal, veamfpal, fr1fpal,  fr2fpal,  &
                     ssldfpal, ressfpal, vessfpal, dsldfpal, redsfpal, &
                     vedsfpal, bcldfpal, rebcfpal, vebcfpal, ocldfpal, &
                     reocfpal, veocfpal, zcdnfpal, bcicfpal, bcdpfpal, &
                     lon1, nlat, ilev, incd, iday, mdayt, mdayt1, &
                     kount, ijpak, nupf, lh)
     end if
  end if
!
  if (phys_options%transient_ozone_concentrations) then
    call getranoz (ozpak, ozpal, nc4to8("  OZ"), lo, levoz, &
                   lon1, nlat, incd, irefyro, kount, ijpak, nuoz_rad)
    !
    !call getranoz(o3cpak, o3cpal, nc4to8("  O3"), lochem, levozc, &
    !              lon1, nlat, incd, irefyro, kount, ijpak, nuoz_chem)
    !
    ! * These are zeroed out because using oxidant ozone for "ozchm".
    !
    o3cpak = 0.0
    o3cpal = 0.0
  end if

  if (phys_options%gas_chem) then
    call getssad (ssadpak, ssadpal, lsad, kount, nlat, lonsl, &
                  ilat, ijpak, levssad, nussad)

      ! Read the 3-D tropospheric sulphate aerosol fields
    call getsfsa (sfsapak, sfsapal, lon1, nlat, ijpak, iday, kount, nuso4)

    ! Read the surface emissions for the gas-phase chemistry
    nullify(emistmp1, emistmp2)
    emistmp1 => sfempak(:, 1) ; emistmp2 => sfempal(:, 1)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("COBB"))
    emistmp1 => sfempak(:, 2) ; emistmp2 => sfempal(:, 2)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("COSF"))
    emistmp1 => sfempak(:, 3) ; emistmp2 => sfempal(:, 3)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("COSH"))
    emistmp1 => sfempak(:, 4) ; emistmp2 => sfempal(:, 4)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("NXBB"))
    emistmp1 => sfempak(:, 5) ; emistmp2 => sfempal(:, 5)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("NXSF"))
    emistmp1 => sfempak(:, 6) ; emistmp2 => sfempal(:, 6)
    call getemis (emistmp1, emistmp2, nusfcem, lon1, nlat, &
                  ijpak, iday, kount, nc4to8("NXSH"))

    ! Read the 3-D aircraft emissions
    call getacem(acempak, acempal, lace, nuacftem, lon1, nlat, ijpak, &
                 iday, kount, nc4to8("NXAC"))
  end if

  return
 end subroutine read_chem_forcings
!> \file
