!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine cpl_bus_io(mode, var_array, nlevs, var_bus_names, num_vars)

  use cpl_gem_vars, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                          l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0

  use phy_itf, only: phy_get, phy_put
  use phymem,  only: phymem_getptr2d, phymem_find
  implicit none

  character(len=5), intent(in) :: mode
  integer,          intent(in) :: nlevs  ! Represents number of levels for single 3D variable,
                                         ! and number of fields for multi-variable 2D array
  integer,          intent(in) :: num_vars
  real, dimension(lni, lnj, nlevs), intent(inout), target :: var_array
  character(len=*), dimension(num_vars), intent(in) :: var_bus_names
!
! Local variables
!
  real, dimension(:, :, :), pointer :: field
  real, dimension(:, :),    pointer, contiguous :: field2
  real, dimension(l_minx:l_minx + lni - 1, l_miny:l_miny + lnj - 1), target :: var2D
  integer, dimension(1) :: phy_idxvlist  !# List of indices in pvarlist for var matching provided params
  integer :: l_maxx
  integer :: l_maxy
  integer :: ier
  integer :: ivar, jj

  if (mode == "GET2D") then
     ! Retrieve arrays of 2D fields from the Physics bus
     ! NOTE that nlevs == num_vars for 2D fields, check to confirm this assertion
     if (nlevs /= num_vars) then
        write(*, *) "ERROR: nlevs must be equal to num_vars for this call to cpl_bus_io"
        call xit('CPL_BUS_IO', -1)
        return
     end if
     do ivar = 1, num_vars
        nullify(field)
        field => var_array(1:lni, 1:lnj, ivar:ivar)
        ier = phy_get(field, trim(var_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

  else if (mode == "GET3D") then
  ! Retrieve an array of multi-level fields from the Physics bus
     if (num_vars /= 1) then
        write(*, *) "ERROR: num_vars must be equal to 1 for this call to cpl_bus_io"
        call xit('CPL_BUS_IO', -2)
        return
     end if
     ier = phymem_find(phy_idxvlist, trim(var_bus_names(1)), F_npath='V', F_bpath='DPV', &
                      F_quiet=.true., F_shortmatch=.false.)
     if (ier < 0) then
        call xit('CPL_BUS_IO', -3)
     end if
     do jj = 1, lnj
        ier = phymem_getptr2d(field2, phy_idxvlist(1), jj)
        var_array(1:lni, jj, 1:nlevs) = field2(:, :)
     end do

  else if (mode == "PUT2D") then
     ! Saved output fields from the coupler back into the bus
     ! NOTE that nlevs == num_vars for 2D fields, check to confirm this assertion
     if (nlevs /= num_vars) then
        write(*, *) "ERROR: nlevs must be equal to num_vars for this call to cpl_bus_io"
        call xit('CPL_BUS_IO', -4)
        return
     end if
     l_maxx = l_minx + lni - 1
     l_maxy = l_miny + lnj - 1
     do ivar = 1, num_vars
        var2D(l_minx:l_maxx, l_miny:l_maxy) = var_array(1:lni, 1:lnj, ivar)
        nullify(field)
        field2 => var2D
        ier = phy_put(field2, trim(var_bus_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

!  else if (mode == "ZERO") then
!   ! Zero out the coupling field accumulators in the Physics bus
!     if (.not. allocated(cpl_send_vars)) allocate(cpl_send_vars(lni, lnj, cpl_send_nvars))
!     cpl_send_vars = 0.0
!     l_maxx = l_minx + lni - 1
!     l_maxy = l_miny + lnj - 1
!     do ivar = 1, cpl_send_nvars
!        nullify(field)
!        field(l_minx:l_maxx, l_miny:l_maxy, 1:1) => cpl_send_vars(1:lni, 1:lnj, ivar:ivar)
!        ier = phy_put(field, trim(cpl_send_bus_names(ivar)), F_npath='V', F_bpath='P', &
!                      F_quiet=.true.)
!     end do
!     if (allocated(cpl_send_vars)) deallocate(cpl_send_vars)
  end if

  return
 end subroutine cpl_bus_io
