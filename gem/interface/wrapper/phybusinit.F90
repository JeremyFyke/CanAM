!!>\file
!!>\brief Brief description of the routine purpose.
!!!
!!! @author Routine author name(s)
!!
!! For the units specification, the following conventions have been
!! adopted for dimensionless fields:
!! - Explict fields like albedo and cloud amount, etc., which could be either fractions or %, will be indicated as such.
!! - Where it is convention and sensible write ratios explicitly, e.g., mixing ratios would be written as [Kg/Kg].
!! - All other dimensionless fields would be [dimensionless],
!!
!! All tiled fields are instantaneous unless otherwise noted.
!C===================================================================
!C     * GENERAL PHYSICS ARRAYS.
!C
!
 subroutine phybusinit(ni, nk)
  use phybus
  use agcm_types_mod,   only : options => phys_options
  use agcm_types_mod,   only : diag_options => phys_diag
  use compar,           only : kextt, isdust, isdiag, isdnum
  use sdparm,           only : isaint, kints
  use msizes,           only : ntraca, ntracn, ntld, ilev, klev, ilevp2, ilg, ntrac, im
  use psizes_19,        only : ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
  use psizes_19,        only : nbs, nbl, levsa, levox, levoz, lndcvrmod
  use psizes_19,        only : izpblm, izpblt
  use tracers_info_mod, only : modl_tracers, num_agcm_tracers, indxa, indxna
  use chem_params_mod,  only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx, nchl
  use em_scenarios_defs, only : ivtau
  use tracers_defs_mod, only : tr_hzd, tr_massc, tr_min, tr_monot, tr_intp
  use phy_options,      only : cplocn_l
  use classicParams,    only : ctem_options => c_switch
  use wb_itf_mod,        only: wb_get

  implicit none
  integer, intent(in) :: ni, nk

  character(len=4) :: c_im_nbs,c_nbs,c_im,c_ignd,c_levoz,c_levozc,c_ntrac,c_levwf,  &
                      c_levair,c_ntld,c_ntld_ican,c_ntld_icanp1,c_ntld_ignd,c_ntld_4,c_2_ntrac,  &
                      c_ntld_ican_ignd,c_ntld_ictem_ignd,c_ntld_ictem, &
                      c_izpblm, c_izpblt, c_isccp_pt, c_cosp_active

  character(len=4) :: c_4, c_3, c_2, c_12, c_nlklm, c_ntld_2, c_ictem, c_ntld_ictemp1,  &
                      c_ilevp2, c_ilevp2_nrfp, c_nrfp, c_im_nrfp, &
                      c_kextt, c_isdnum, c_isdiag, c_isdust, c_kints
  character(len=4) :: c_levsa_nbs, c_levsa_nbl, c_levsa, c_levox
  character(len=4) :: c_ntld_ictemp2, c_ntld_ictemp2_ignd, c_ntld_nslopes

  character(len=4) :: c_levssad, c_nlvarc, c_nchdg, c_nlso4, c_nsfcem, c_nvdep, c_nwflx, c_nchl

  integer :: nm, nn, istat
  integer :: ioption
  character(len=1)   :: imono, imassc, ihzd, z1
  character(len=4)   :: trname
  character(len=2)   :: zz
  character(len=12)  :: tmin_s
  character(len=80)  :: vdname      ! Tracer descriptive name
  character(len=65)  :: dyn_attr
  character(len=128) :: bus_string
  character(len=16)  :: Bcor_cabcor_S
  
  integer, dimension(25) :: phys_bus_offset
  
  ! VTAU work arrays
  integer, dimension(5) :: nbnds
  integer, dimension(8) :: group_offsets
  character(len=3),  dimension(8) :: nam_S
  character(len=50), dimension(8) :: desc_S

  write(c_ignd,               '(i4)') ignd
  write(c_nbs,                '(i4)') nbs
  write(c_ntld,               '(i4)') ntld
  write(c_ntld_4,             '(i4)') ntld * 4
  write(c_ntld_2,             '(i4)') ntld * 2
  write(c_im,                 '(i4)') im
  write(c_im_nbs,             '(i4)') im * nbs
  write(c_ntld_ican,          '(i4)') ntld * ican
  write(c_ntld_icanp1,        '(i4)') ntld * (ican+1)
  write(c_ntld_ignd,          '(i4)') ntld * ignd
  write(c_levoz,              '(i4)') levoz
  write(c_levozc,             '(i4)') levozc
  write(c_ntrac,              '(i4)') ntrac
  write(c_2_ntrac,            '(i4)') ntrac * 2
  write(c_levwf,              '(i4)') levwf
  write(c_levair,             '(i4)') levair
  write(c_ntld_ican_ignd,     '(i4)') ntld * ican * ignd
  write(c_ntld_ictem_ignd,    '(i4)') ntld * ictem * ignd
  write(c_ntld_ictem,         '(i4)') ntld * ictem
  write(c_ntld_ictemp1,       '(i4)') ntld * (ictem + 1)
  write(c_ictem,              '(i4)') ictem
  write(c_nlklm,              '(i4)') nlklm
  write(c_ilevp2,             '(i4)') ilev + 2
  c_4="   4"
  c_3="   3"
  c_2="   2"
  write(c_levox,              '(i4)') levox

  if (options%agcm_classic) then
     write(c_ntld_ictemp2_ignd,  '(i4)') ntld * (ictem + 2) * ignd
     write(c_ntld_ictemp2,       '(i4)') ntld * (ictem + 2)
     write(c_ntld_nslopes,       '(i4)') ntld * nslopes
     c_12 = "  12"
  end if
  
  if (options%explvol) then
     write(c_levsa_nbs,          '(i4)') levsa * nbs
     write(c_levsa_nbl,          '(i4)') levsa * nbl
     write(c_levsa,              '(i4)') levsa
  end if

  if (diag_options%rad_flux_profs) then
    write(c_ilevp2_nrfp,        '(i4)') (ilev + 2) * nrfp
  end if

  if (diag_options%radforce) then
     write(c_im_nrfp,            '(i4)') im * nrfp
     write(c_nrfp,               '(i4)') nrfp
  end if

  if (options%pla .and. options%pam) then
     write(c_kextt,                '(i4)') kextt
     if (options%pam_knitrate .and. diag_options%xtrapla1) then
        write(c_kints,             '(i4)') kints
     end if
     if (diag_options%xtrapla2) then
        write(c_isdiag,             '(i4)') isdiag
        write(c_isdnum,             '(i4)') isdnum
        write(c_isdust,             '(i4)') isdust
     end if
  end if

  if (options%gas_chem) then
     write(c_levssad, '(i4)') levssad
     write(c_nlvarc,  '(i4)') nlvarc
     write(c_nchdg,   '(i4)') nchdg
     write(c_nlso4,   '(i4)') nlso4
     write(c_nsfcem,  '(i4)') nsfcem
     write(c_nvdep,   '(i4)') nvdep
     write(c_nwflx,   '(i4)') nwflx
     write(c_nchl,    '(i4)') nchl
  end if

  if (diag_options%switch_pbl_state_heights) then
     write(c_izpblt,  '(i4)') izpblt
     write(c_izpblm,  '(i4)') izpblm
  end if
  if (diag_options%switch_pbl_wind_gust) then
     write(c_izpblm,  '(i4)') izpblm
  end if

  if (diag_options%switch_cosp_diag) then
     write(c_isccp_pt,  '(i4)') 7 * 7
     write(c_cosp_active,  '(i4)') 40
  end if
  
  istat = wb_get('itf_phy/Bcor_cabcor', Bcor_cabcor_S)

#define PHYSBUSDEF

#include "phyvars_macros.inc"

#include "phys_arrays.inc"
#include "phyvars_gem_extras.inc"
  !
  !  * Add the tracers onto the bus
  !
  allocate(tr_bus_offset(ntrac))

  ! Monotonicity setting for all tracers
  if (trim(tr_monot) == 'ILMC') then
     ioption = 2
  else if (trim(tr_monot) == 'QMSL') then
     ioption = 1
  else ! assumes trim(tr_monot) == 'NIL'
     ioption = 0
  end if
  write(imono, '(i1)') ioption

  ! Mass conservation setting for all tracers
  if (trim(adjustl(tr_massc)) == 'BC') then
     ioption = 1
  else ! assumes trim(tr_massc) == 'NIL'
     ioption = 0
  end if
  write(imassc, '(i1)') ioption

  ! Horizontal diffusion logical setting for all tracers
  if (tr_hzd) then
     ioption = 1
  else
     ioption = 0
  end if
  write(ihzd, '(i1)') ioption

   !
   ! First setup advected tracers on the dynamic bus
  do nm = 1, ntraca
     nn = indxa(nm)
     trname = adjustl(modl_tracers(nn) % name)
     vdname = modl_tracers(nn) % lng_name
     ! Convert all dynamic options to strings
     write(tmin_s, '(e12.3)') modl_tracers(nn) % tmin
     dyn_attr = ';min=' // trim(tmin_s) // ';monot=' // imono  // ';massc=' // imassc // ';hzd=' // ihzd // ';intp=' // trim(tr_intp)

     bus_string = 'VN=TR/' // trim(trname) // ':P' // trim(dyn_attr) // &
                   & '; ON=' // trim(trname) // ';VD=' // trim(vdname) // ';VS=T;VB=D1'
     call gesdict(ni, nk, tr_bus_offset(nn), trim(bus_string))
  end do
   ! Then setup the non-advected tracers on the permanent bus
  do nm = 1, ntracn
     nn = indxna(nm)
     trname = adjustl(modl_tracers(nn) % name)
     vdname = modl_tracers(nn) % lng_name
     bus_string = 'VN=' // trim(trname) // '; ON=' // trim(trname) // &
                   & ';VD=' // trim(vdname) // ';VS=T;VB=P0'
     call gesdict(ni, nk, tr_bus_offset(nn), trim(bus_string))
  end do

  ! Setup the array for the ratio of in-cloud over clear-sky for all tracer mixing ratios
  allocate(sfrc_offset(ntrac))
  do nn = 1, ntrac
     write(zz, '(i2.2)') nn
     trname = "SF" // zz
     vdname = "Tracer " // zz // " ratio of in-cloud MMR to clear-sky MMR"
     bus_string = 'VN=SFRC_' // zz // '_rol; ON=' // trname // ';VD=' // trim(vdname) // ';VS=T;VB=P0'
     call gesdict(ni, nk, sfrc_offset(nn), trim(bus_string))
  end do
  n_sfrcrol = sfrc_offset(1)
  
! Temporary work-around for the issue in reading the extraneous number lake temperature levels
  if (.not. options%reduced_lake_levels) then
     do nn = 1, 5
        write(z1, '(i0)') nn
        trname = "TLA" // z1
        vdname = "Part " // z1 // "-Temperature profile of unresolved lake tile [K]"
        bus_string = 'VN=TLAK' // z1 // '; ON=' // trname // ';VD=' // trim(vdname) // ';VS=A*40;VB=P0'
        call gesdict(ni, nk, phys_bus_offset(nn), trim(bus_string))
     end do
     n_tlakrow = phys_bus_offset(1)
  end if
  
! Work-around for issues in reading multi-level explosive volcano optics input, when 'LEVSA'
! is greater than number of model levels
  if (options%explvol .and. ((ivtau == 2) .OR. (ivtau == 3))) then
  ! First for the target "ROL" arrays
     nbnds(1) = nbs ; nbnds(2) = nbs ; nbnds(3) = nbs ; nbnds(4) = nbl ; nbnds(5) = nbl
     nam_S(1) = "SLE" ; nam_S(2) = "SLS" ; nam_S(3) = "SLG" ; nam_S(4) = "LLE" ; nam_S(5) = "LLS"
     desc_S(1) = " aerosol extinction at solar wavelength"
     desc_S(2) = " single scattering albedo at solar wavelength"
     desc_S(3) = " aerosol asymmetry at solar wavelength"
     desc_S(4) = " aerosol extinction at thermal wavelength"
     desc_S(5) = " single scattering albedo at thermal wavelength"
     do nm = 1, 5
        do nn = 1, nbnds(nm)
           write(z1, '(i0)') nn
           trname = nam_S(nm) // z1
           vdname = "Strat. " // z1 // trim(desc_S(nm))
           bus_string = 'VN=' // trname // '_ROL; ON=' // trname // ';VD=' // trim(vdname) // ';VS=A*'//C_LEVSA//';VB=P1'
           call gesdict(ni, nk, phys_bus_offset(nn), trim(bus_string))
        end do
        group_offsets(nm) = phys_bus_offset(1)
     end do
     n_sw_ext_sa_rol = group_offsets(1)
     n_sw_ssa_sa_rol = group_offsets(2)
     n_sw_g_sa_rol   = group_offsets(3)
     n_lw_ext_sa_rol = group_offsets(4)
     n_lw_ssa_sa_rol = group_offsets(5)
     
  ! Next for the interpolated "ROW" arrays
     nam_S(1) = "SWE" ; nam_S(2) = "SWS" ; nam_S(3) = "SWG" ; nam_S(4) = "LWE" ; nam_S(5) = "LWS"
     do nm = 1, 5
        do nn = 1, nbnds(nm)
           write(z1, '(i0)') nn
           trname = nam_S(nm) // z1
           vdname = "Int. Strat. " // z1 // trim(desc_S(nm))
           bus_string = 'VN=' // trname // '_ROW; ON=' // trname // ';VD=' // trim(vdname) // ';VS=A*'//C_LEVSA//';VB=P0'
           call gesdict(ni, nk, phys_bus_offset(nn), trim(bus_string))
        end do
        group_offsets(nm) = phys_bus_offset(1)
     end do
     n_sw_ext_sa_row = group_offsets(1)
     n_sw_ssa_sa_row = group_offsets(2)
     n_sw_g_sa_row   = group_offsets(3)
     n_lw_ext_sa_row = group_offsets(4)
     n_lw_ssa_sa_row = group_offsets(5)
          
  end if
  
  ! Setup the TKE's tiled mixing length array
  if (options%use_tke) then
     allocate(xlm_offset(im))
     do nn = 1, im
        write(z1, '(i0)') nn
        trname = "XLM" // z1
        vdname = "TKE Mixing length for tile " // z1 // " (m)"
        bus_string = 'VN=XLM_' // z1 // '_rol; ON=' // trname // ';VD=' // trim(vdname) // ';VS=T;VB=P0'
        call gesdict(ni, nk, xlm_offset(nn), trim(bus_string))
     end do
     n_xlmrot = xlm_offset(1)
  end if

! Work-around for splitting some CLASSIC arrays with large sizes, to make them manage-able for
! I/O (initialization and restarts) procedures
  if (options%agcm_classic) then
     nam_S(1) = "CL" ; nam_S(2) = "CS" ; nam_S(3) = "TL" ; nam_S(4) = "TS"
     desc_S(1) = " Litter C mass [KgC/m2]"
     desc_S(2) = " Soil C mass per layer [KgC/m2]"
     desc_S(3) = " Tracer for litter mass [KgC/m2]"
     desc_S(4) = " Tracer for soil C mass [KgC/m2]"
     do nm = 1, 4
        do nn = 1, ignd
           write(zz, '(i2.2)') nn
           trname = trim(nam_S(nm)) // zz
           vdname = "Part- " // zz // trim(desc_S(nm))
           bus_string = 'VN=' // trname // '_ROT; ON=' // trname // ';VD=' // trim(vdname) // ';VS=A*'//c_ntld_ictemp2//';VB=P0'
           call gesdict(ni, nk, phys_bus_offset(nn), trim(bus_string))
        end do
        group_offsets(nm) = phys_bus_offset(1)
     end do
     n_litrmassrot      = group_offsets(1)
     n_soilcmasrot      = group_offsets(2)
     n_tracLitrMassrot  = group_offsets(3)
     n_tracSoilCMassrot = group_offsets(4)
  end if
  
  if (options%pla .and. options%pam) then
     nam_S(1) = "OED" ; nam_S(2) = "OER" ; nam_S(3) = "DEV" ; nam_S(4) = "DEM"
     nam_S(5) = "DEC" ; nam_S(6) = "REV" ; nam_S(7) = "REM" ; nam_S(8) = "REC"
     desc_S(1) = " Externally mixed Instantaneous CCN concentratiom [1/m3]"
     desc_S(2) = " Externally mixed Instantaneous CCN Critical radius [m]"
     desc_S(3) = " Externally mixed cloud droplet number running mean [1/m3]"
     desc_S(4) = " Running mean of externally mixed CCN conc. [1/m3]"
     desc_S(5) = " Externally mixed CCN running mean counter [dimensionless]"
     desc_S(6) = " Running mean Critical droplet radius [m]"
     desc_S(7) = " Externally mixed critical droplet radius [m]"
     desc_S(8) = " Externally mixed critical droplet radius counter [dimensionless]"
     do nm = 1, 8
        do nn = 1, kextt
           write(z1, '(i0)') nn
           trname = trim(nam_S(nm)) // z1
           vdname = "Bin- " // z1 // trim(desc_S(nm))
           bus_string = 'VN=' // trname // '_ROW; ON=' // trname // ';VD=' // trim(vdname) // ';VS=T;VB=P0'
           call gesdict(ni, nk, phys_bus_offset(nn), trim(bus_string))
        end do
        group_offsets(nm) = phys_bus_offset(1)
     end do
     n_oednrow  = group_offsets(1)
     n_oercrow  = group_offsets(2)
     n_devbrow  = group_offsets(3)
     n_dembrow  = group_offsets(4)
     n_decbrow  = group_offsets(5)
     n_revbrow  = group_offsets(6)
     n_rembrow  = group_offsets(7)
     n_recbrow  = group_offsets(8)
  end if

  return
 end subroutine phybusinit

!!> \file
!!> This is an example of adding text at the end of the routine.
!!! Your detailed description of the routine can be put here, including scientific
!!! numerics, and another other important information.
!!! Doxygen should be able to translate LaTeX and it is possible to include
!!! references using "\cite", for example, \cite vonSalzen2013.
!!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!!! or in the equation environment \n
!!! (NOTE that HTML will not number the equation but it will in LaTeX),
!!! \f{equation}{
!!!  F_1=ma_1
!!! \f}
