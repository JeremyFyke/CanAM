  subroutine canam_phy_incfgs(inputobj, nbvar_input, phystep, mynode)
    use inputio_mod,       only: inputio_t, inputio_add, inputio_nbvar
    use agcm_types_mod,    only: options => phys_options
    use agcm_types_mod,    only: diag_options => phys_diag
    use compar,            only: kextt, isdust, isdiag, isdnum
    use sdparm,            only: isaint, kints
    use msizes,            only: ntld, ilev, ilevp2, ilg, ntrac, im
    use psizes_19,         only: levoz, levox, levsa, ictemp1, icanp1, ictemp2
    use psizes_19,         only: ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
    use psizes_19,         only: izpblm, izpblt
    use rdmod,             only: nbs, nbl
    use chem_params_mod,   only: levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx, nchl
    use em_scenarios_defs, only: ivtau
    use clib_itf_mod,      only: clib_toupper
      
    implicit none
    type(inputio_t), intent(inout) :: inputobj
    integer, intent(inout) :: nbvar_input
    integer, intent(in)    :: phystep
    integer, intent(in)    :: mynode

    integer, parameter :: phy_incfg_fields_nmax = 500
    type :: phy_incfg_fields
      character(len=4)  :: lbl
      character(len=16) :: phyname
    end type phy_incfg_fields
    type(phy_incfg_fields), dimension(phy_incfg_fields_nmax) :: phy_rstrt
    type(phy_incfg_fields), dimension(phy_incfg_fields_nmax) :: phy_invrt
    character(len=8),  dimension(phy_incfg_fields_nmax)  :: alt_lbl
    integer, dimension(phy_incfg_fields_nmax)  :: dims
    character(len=128) :: incfg_S
    character(len=128) :: incfg_lev_S
    character(len=16)  :: lname
    character(len=14)  :: lvl_cfg
    character(len=8)   :: in_sname
    character(len=4)   :: sname
    integer :: iinv
    integer :: irst
    integer :: nn
    integer :: ier

# define PHYRESTARTS

# define PHYINPUTCFG(PHYNAME,PHYLBL,DIMS,RSRT,PHYINAME) if (RSRT == 1) then ; \
      irst = irst + 1 ; phy_rstrt(irst)%lbl = # PHYLBL ; phy_rstrt(irst)%phyname = # PHYNAME ; \
      else if (RSRT == 2) then ; iinv = iinv + 1 ; phy_invrt(iinv)%lbl = # PHYLBL ; \
      phy_invrt(iinv)%phyname = # PHYNAME ; alt_lbl(iinv) = # PHYINAME ; dims(iinv) = DIMS ; end if
      
#include "phyvars_macros.inc"

      irst = 0
      iinv = 0
#  include "phys_arrays.inc"

      ! # Add Physics restart fields to the Physics input table in model restarts 
      if (phystep > 0) then
         if (irst > phy_incfg_fields_nmax) then
            write(*, *) "ERROR: Total number of enumerated restart fields greater than phy_incfg_fields "
            call xit('PHY_INCFGS', -1)
         end if
         incfg_S = 'freq=0; search=MINPUT; hinterp=near; levels=-1'
         do nn = 1, irst
            ier = clib_toupper(phy_rstrt(nn)%lbl)
            ier = clib_toupper( phy_rstrt(nn)%phyname)
            sname = adjustl(phy_rstrt(nn)%lbl)
            lname = adjustl(phy_rstrt(nn)%phyname)
!            ier = min(inputio_add(inputobj%cfg, 'in='//sname//'; ' // trim(incfg_S)), ier)
!            write(*, *) nn, ' ', trim(sname), ' ', trim(lname)
         end do
      end if
      
      incfg_S = '(canam_gem_phy_incfgs) Adding time-invariant Physics fields to the input list'
      if (mynode == 0) write(*, *) trim(incfg_S)
      ! Add fields that are required for restarts, but also needs to be initialized for init runs 
      if (phystep == 0) then
         ! These are mostly surface fields that could be read from the surface analysis input file
         ! "ANAL"
         incfg_S = 'freq=0; search=GEOP; hinterp=near;'
      else
         incfg_S = 'freq=0; search=MINPUT; hinterp=near;'
      end if
      do nn = 1, iinv
         ier = clib_toupper(phy_invrt(nn)%lbl)
         ier = clib_toupper( phy_invrt(nn)%phyname)
         in_sname = trim(adjustl(alt_lbl(nn)))
         if (in_sname /= '') then
            sname = in_sname(4:7)
         else
            sname = adjustl(phy_invrt(nn)%lbl)
         end if
         lname = adjustl(phy_invrt(nn)%phyname)
         if (dims(nn) > 1) then
            write(lvl_cfg, "(a10, i0, a1)") ' levels=1,', dims(nn), ';'
            incfg_lev_S = trim(incfg_S) // lvl_cfg
         else
            incfg_lev_S = incfg_S
         end if
         ier = min(inputio_add(inputobj%cfg, 'in='//sname//'; ' // trim(incfg_lev_S)), ier)
!         write(*, *) nn, ' ', trim(sname), ' ', trim(incfg_lev_S)
      end do

      return
  end subroutine canam_phy_incfgs
