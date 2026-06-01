  subroutine canam_phy_incfgs(inputobj, nbvar_input, mynode)
    use inputio_mod,       only: inputio_t, inputio_add, inputio_nbvar
    use agcm_types_mod,    only: options => phys_options
    use agcm_types_mod,    only: diag_options => phys_diag
    use compar,            only: kextt, isdust, isdiag, isdnum
    use sdparm,            only: isaint, kints
    use msizes,            only: ntld, ilev, klev, ilevp2, ilg, ntrac, im, ntracn
    use psizes_19,         only: levoz, levox, levsa, ictemp1, icanp1, ictemp2
    use psizes_19,         only: ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
    use psizes_19,         only: izpblm, izpblt
    use rdmod,             only: nbs, nbl
    use chem_params_mod,   only: levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx, nchl
    use em_scenarios_defs, only: ivtau
    use clib_itf_mod,      only: clib_toupper
    use phy_restart_mod,   only: phy_restart_fields, num_phy_restart_fields
    use classicParams,     only: ctem_options => c_switch
    use tracers_info_mod,  only: modl_tracers, indxna
    use phy_options,       only: cplocn_l

    implicit none
    type(inputio_t), intent(inout) :: inputobj
    integer, intent(inout) :: nbvar_input
    integer, intent(in)    :: mynode

    integer, parameter :: phy_incfg_fields_nmax = 500
    type :: phy_incfg_fields
      character(len=4)  :: olbl
      character(len=8)  :: ilbl
    end type phy_incfg_fields
    type(phy_incfg_fields), dimension(phy_incfg_fields_nmax) :: phy_rstrt
    type(phy_incfg_fields), dimension(phy_incfg_fields_nmax) :: phy_sanal
    integer, dimension(phy_incfg_fields_nmax)  :: dims
    character(len=128) :: incfg_S
    character(len=128) :: incfg_lev_S
    character(len=20)  :: lvl_cfg
    character(len=8)   :: in_sname
    character(len=4)   :: sname
    character(len=2)   :: zz2
    character(len=1)   :: zz
    integer :: isrf1
    integer :: isrf
    integer :: irst
    integer :: nn
    integer :: nr
    integer :: ier

# define PHYRESTARTS

# define PHYINPUTCFG(PHYNAME,PHYLBL,DIMS,RSRT,PHYINAME) if (RSRT == 1) then ; irst = irst + 1 ; \
      phy_rstrt(irst)%olbl = # PHYLBL ; phy_rstrt(irst)%ilbl = # PHYINAME ; \
      else if (RSRT == 2) then ; isrf = isrf + 1 ; phy_sanal(isrf)%olbl = # PHYLBL ; \
      phy_sanal(isrf)%ilbl = # PHYINAME ; dims(isrf) = DIMS ; end if
      
#include "phyvars_macros.inc"

      irst = 0
      isrf = 0
#  include "phys_arrays.inc"

      ! Add individual "sfrcrol tracer" fields to the restart list
      do nn = 1, ntrac
         write(zz2, '(i2.2)') nn
         irst = irst + 1 
         phy_rstrt(irst)%olbl = "SF" // zz2
      end do
  
      ! Add LW- and SW- bands of stratospheric aerosol optical properties to the restart list
      if (options%explvol .and. ((ivtau == 2) .OR. (ivtau == 3))) then
         do nn = 1, nbs
           write(zz, '(Z1)') nn
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "SWE" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "SWS" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "SWG" // zz
         end do                                                 
         do nn = 1, nbl                                         
           write(zz, '(Z1)') nn                                 
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "LWE" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "LWS" // zz
         end do
      end if
      
      ! Add the split lake temperature profiles
      if (.not. options%reduced_lake_levels) then
         do nn = 1, 5
            write(zz, '(Z1)') nn
            irst = irst + 1 ; phy_rstrt(irst)%olbl = "TLA" // zz
         end do
      end if
      
      ! Add the TKE mixing length restart field
      if (options%use_tke) then
         do nn = 1, im
            write(zz, '(Z1)') nn
            irst = irst + 1 ; phy_rstrt(irst)%olbl = "XLM" // zz
         end do
      end if

      ! Add the non-advected tracer fields
      do nr = 1, ntracn
         nn = indxna(nr)
         irst = irst + 1
         phy_rstrt(irst)%olbl = adjustl(modl_tracers(nn) % name)
      end do

      ! PAM's binned externally mixed CCN conc., CCN critical radius, and critical cloud droplet number
      if (options%pla .and. options%pam) then
         do nn = 1, kextt
           write(zz, '(Z1)') nn
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "OED" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "OER" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "DEV" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "DEM" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "DEC" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "REV" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "REM" // zz
           irst = irst + 1 ; phy_rstrt(irst)%olbl = "REC" // zz
         end do
      end if

      if (irst > phy_incfg_fields_nmax) then
         write(*, *) "ERROR: Total number of enumerated restart fields greater than phy_incfg_fields "
         call xit('PHY_INCFGS', -1)
      end if
      
      ! Add the extra CLASSIC fields
      if (options%agcm_classic) then
         isrf1 = isrf + 1
         do nn = 1, ignd
            write(zz2, '(i2.2)') nn
            isrf = isrf + 1 ; phy_sanal(isrf)%olbl = "CL" // zz2  ! litrmassrot
            isrf = isrf + 1 ; phy_sanal(isrf)%olbl = "CS" // zz2  ! soilcmasrot
            isrf = isrf + 1 ; phy_sanal(isrf)%olbl = "TL" // zz2  ! tracerLitrMassrot
            isrf = isrf + 1 ; phy_sanal(isrf)%olbl = "TS" // zz2  ! tracerSoilCMassrot
         end do
         dims(isrf1:isrf) = ictemp2
         phy_sanal(isrf1:isrf)%ilbl = ""
      end if
      
      num_phy_restart_fields = irst + isrf
      
      allocate(phy_restart_fields(num_phy_restart_fields))
         
      ! # Add Physics restart fields to the Physics input table in model restarts
      incfg_S = '(canam_gem_phy_incfgs) Adding Physics restart fields to the input list'
      if (mynode == 0) write(*, *) trim(incfg_S)

      ! The following surface fields also needs to be initialized for init runs from the surface analysis input file "ANAL"
      incfg_S = 'freq=0; search=ANAL; hinterp=near; tinterp=any;'
      do nr = 1, isrf
         sname = adjustl(phy_sanal(nr)%olbl)
         ier = clib_toupper(sname)
         phy_restart_fields(nr) = sname
         in_sname = trim(adjustl(phy_sanal(nr)%ilbl))
         if (in_sname /= '') then
            sname = in_sname(4:7)
            ier = clib_toupper(sname)
         end if
         if (dims(nr) > 1) then
            write(lvl_cfg, "(a10, i0, a1)") ' levels=1,', dims(nr), ';'
         else
            lvl_cfg = ' levels=-1; '
         end if
         incfg_lev_S = trim(incfg_S) // trim(lvl_cfg)
         ier = min(inputio_add(inputobj%cfg, 'in='//sname//'; ' // trim(incfg_lev_S)), ier)
      end do

      do nr = isrf + 1, num_phy_restart_fields
         nn = nr - isrf
         sname = adjustl(phy_rstrt(nn)%olbl)
         ier = clib_toupper(sname)
         phy_restart_fields(nr) = sname
      end do
      incfg_S = 'freq=0; search=ANAL; hinterp=nearest; levels=-1; mandatory=false'
      do nn = 1, irst
         nr = nn + isrf
         sname = phy_restart_fields(nr)
         if ((.not. cplocn_l) .and. (trim(sname) == 'SIC' .or. trim(sname) == 'SICN')) &
            cycle
         ier = min(inputio_add(inputobj%cfg, 'in='//sname//'; ' // trim(incfg_S)), ier)
      end do
      
      return
  end subroutine canam_phy_incfgs
