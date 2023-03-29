!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine cpl_bus_io(mode)

  use cpl_gem_vars, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                     l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0,  &
                     cpl_send_vars, cpl_send_bus_names, cpl_send_nvars, &
                     cpl_init_vars, cpl_init_bus_names, cpl_init_nvars, &
                     cpl_recv_vars, cpl_recv_bus_names, cpl_recv_nvars

  use phy_itf, only: phy_get, phy_put
  implicit none

  character(len=4), intent(in) :: mode
!
! Local variables
!
  real, dimension(:, :, :), pointer :: field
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

  else if (mode == "RECV") then
  ! Saved output fields from the coupler back into the bus
     l_maxx = l_minx + lni - 1
     l_maxy = l_miny + lnj - 1
     do ivar = 1, cpl_recv_nvars
        nullify(field)
        field(l_minx:l_maxx, l_miny:l_maxy, 1:1) => cpl_recv_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_put(field, trim(cpl_recv_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

  else if (mode == "SEND") then
   ! Retrieve the coupling fields from the Physics bus
     do ivar = 1, cpl_send_nvars
        nullify(field)
        field => cpl_send_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_get(field, trim(cpl_send_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

  else if (mode == "ZERO") then
   ! Zero out the coupling field accumulators in the Physics bus
     if (.not. allocated(cpl_send_vars)) allocate(cpl_send_vars(lni, lnj, cpl_send_nvars))
     cpl_send_vars = 0.0
     l_maxx = l_minx + lni - 1
     l_maxy = l_miny + lnj - 1
     do ivar = 1, cpl_send_nvars
        nullify(field)
        field(l_minx:l_maxx, l_miny:l_maxy, 1:1) => cpl_send_vars(1:lni, 1:lnj, ivar:ivar)
        ier = phy_put(field, trim(cpl_send_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do
     if (allocated(cpl_send_vars)) deallocate(cpl_send_vars)
  end if

  return
 end subroutine cpl_bus_io
