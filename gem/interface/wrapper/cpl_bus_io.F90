!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine cpl_bus_io(mode)

  use cpl_mod, only: i0 => cpl_drv_i0, ie => cpl_drv_in, &
                     j0 => cpl_drv_j0, jn => cpl_drv_jn, &
                     cpl_drv_lni, cpl_drv_lnj, cpl_ntrac, &
                     cpl_in_vars, cpl_in_names, cpl_in_nvars, &
                     cpl_init_vars, cpl_init_names, cpl_init_nvars, &
                     cpl_out_vars, cpl_out_names, cpl_out_nvars, &
                     ind_xsrf, ind_gtt, ind_snot, ico2, iosic, iowat

  use phy_itf, only: phy_get, phy_put
  implicit none

  character(len=1), intent(in) :: mode
! Temporary
  integer, parameter :: cpl_im = 6
!
! Local variables
!
  real, dimension(:, :, :), pointer :: field
  real, dimension(:, :, :), pointer :: lcl_cpl_tiled
  real, dimension(i0:ie, j0:jn, cpl_im), target :: tiled_fields
  real, dimension(i0:ie, j0:jn, cpl_ntrac), target :: xsrfpal
  integer :: ier
  integer :: ivar

  if (mode == "I") then
  ! Retrieve fields for coupler initialization
     do ivar = 1, cpl_init_nvars
        nullify(field)
        field => cpl_init_vars(i0:ie, j0:jn, ivar:ivar)
        ier = phy_get(field, trim(cpl_init_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do
     return

  else if (mode == "W") then
  ! Saved output fields from the coupler back into the bus
     do ivar = 1, cpl_out_nvars
        if (ivar == ind_gtt .or. ivar == ind_snot) cycle

        nullify(field)
        field => cpl_out_vars(i0:ie, j0:jn, ivar:ivar)
        ier = phy_put(field, trim(cpl_out_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

     ! For each of ind_gtt and ind_snot coupled fields, first retrieve their entire multi-level 2-D
     ! array, then fill in their coupler_out values and then rewrite the whole multi-level array
     ! back into the bus
     nullify(field)
     field => lcl_cpl_tiled(i0:ie, j0:jn, 1:cpl_im)
     ier = phy_get(field, trim(cpl_out_names(ind_gtt)), F_npath='V', F_bpath='P', F_quiet=.true.)
     lcl_cpl_tiled(i0:ie, j0:jn, iowat) = cpl_out_vars(i0:ie, j0:jn, ind_gtt)
     ier = phy_put(field, trim(cpl_out_names(ind_gtt)), F_npath='V', F_bpath='P', F_quiet=.true.)
     !
     ier = phy_get(field, trim(cpl_out_names(ind_snot)), F_npath='V', F_bpath='P', F_quiet=.true.)
     lcl_cpl_tiled(i0:ie, j0:jn, iosic) = cpl_out_vars(i0:ie, j0:jn, ind_snot)
     ier = phy_put(field, trim(cpl_out_names(ind_snot)), F_npath='V', F_bpath='P', F_quiet=.true.)

     return

  else ! mode == "R"
   ! Saved output fields from the coupler back into the bus
    do ivar = 1, cpl_in_nvars
        if (ivar == ind_xsrf) cycle  ! 'XSRFROL' is actually a 3-D Physics field

        nullify(field)
        field => cpl_in_vars(i0:ie, j0:jn, ivar:ivar)
        ier = phy_get(field, trim(cpl_in_names(ivar)), F_npath='V', F_bpath='P', &
                      F_quiet=.true.)
     end do

     nullify(field)
     field => xsrfpal(i0:ie, j0:jn, 1:cpl_ntrac)
     ier = phy_get(field, 'XSRFROL', F_npath='V', F_bpath='P', F_quiet=.true.)
     ! Save CO2 average concentration at the bottom of the atmosphere
     cpl_in_vars(i0:ie, j0:jn, ind_xsrf) = xsrfpal(i0:ie, j0:jn, ico2)
  end if

  return
 end subroutine cpl_bus_io
