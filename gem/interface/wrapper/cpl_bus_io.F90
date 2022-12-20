!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine cpl_bus_io(mode)

  use cpl_gem_vars, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, cpl_ntrac, &
                     l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0,        &
                     cpl_send_vars, cpl_send_bus_names, cpl_send_nvars, &
                     cpl_init_vars, cpl_init_bus_names, cpl_init_nvars, &
                     cpl_recv_vars, cpl_recv_bus_names, cpl_recv_nvars, &
                     ind_xsrf, ind_gtt, ind_snot, ico2, iosic, iowat, cpl_im

  use phy_itf, only: phy_get, phy_put
  implicit none

  character(len=4), intent(in) :: mode
!
! Local variables
!
  real, dimension(:, :, :), pointer :: field
  real, dimension(:, :, :), pointer :: lcl_cpl_tiled
  real, dimension(lni, lnj, cpl_im), target :: tiled_fields
  real, dimension(lni, lnj, cpl_ntrac), target :: xsrfpal
  integer :: l_maxx
  integer :: l_maxy
  integer :: ier
  integer :: ivar

  if (mode == "INIT") then
  ! Retrieve fields for coupler initialization
     do ivar = 1, cpl_init_nvars
        nullify(field)
        field => cpl_init_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_get(field, trim(cpl_init_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do
     return

  else if (mode == "RECV") then
  ! Saved output fields from the coupler back into the bus
     l_maxx = l_minx + lni - 1
     l_maxy = l_miny + lnj - 1
     do ivar = 1, cpl_recv_nvars
        if (ivar == ind_gtt .or. ivar == ind_snot) cycle

        nullify(field)
        field(l_minx:l_maxx, l_miny:l_maxy, 1:1) => cpl_recv_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_put(field, trim(cpl_recv_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

     ! For each of ind_gtt and ind_snot coupled fields, first retrieve their entire multi-level 2-D
     ! array, then fill in their coupler_out values and then rewrite the whole multi-level array
     ! back into the bus
     nullify(field)
     field(l_minx:l_maxx, l_miny:l_maxy, 1:cpl_im) => lcl_cpl_tiled(1:lni, 1:lnj, 1:cpl_im)
     ier = phy_get(field, trim(cpl_recv_bus_names(ind_gtt)), F_npath='V', F_bpath='P', F_quiet=.true.)
     lcl_cpl_tiled(:, :, iowat) = cpl_recv_vars(:, :, ind_gtt)
     ier = phy_put(field, trim(cpl_recv_bus_names(ind_gtt)), F_npath='V', F_bpath='P', F_quiet=.true.)
     !
     ier = phy_get(field, trim(cpl_recv_bus_names(ind_snot)), F_npath='V', F_bpath='P', F_quiet=.true.)
     lcl_cpl_tiled(:, :, iosic) = cpl_recv_vars(:, :, ind_snot)
     ier = phy_put(field, trim(cpl_recv_bus_names(ind_snot)), F_npath='V', F_bpath='P', F_quiet=.true.)

     return

  else ! mode == "SEND"
   ! Saved output fields from the coupler back into the bus
    do ivar = 1, cpl_send_nvars
        if (ivar == ind_xsrf) cycle  ! 'XSRFROL' is actually a 3-D Physics field

        nullify(field)
        field => cpl_send_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_get(field, trim(cpl_send_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

     nullify(field)
     field => xsrfpal(1:lni, 1:lnj, 1:cpl_ntrac)
     ier = phy_get(field, 'XSRFROL', F_npath='V', F_bpath='P', F_quiet=.true.)
     ! Save CO2 average concentration at the bottom of the atmosphere
     cpl_send_vars(:, :, ind_xsrf) = xsrfpal(:, :, ico2)
  end if

  return
 end subroutine cpl_bus_io
