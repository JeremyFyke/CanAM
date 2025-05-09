 subroutine save_extra_options()
  use HORgrid_options
  use spn_options, only: Bcor_cabcor_S
  use ptopo
  use wb_itf_mod
  implicit none

  integer :: istat
  integer :: options

  options = WB_REWRITE_NONE+WB_IS_LOCAL

  istat = WB_OK

  ! This one can go in set_wordview.F90
  istat = min(wb_put('model/pe_color', Ptopo_couleur, options), istat)

  ! These can possibly be placed in set_geomh.F90
  istat = min(wb_put('model/Hgrid/Grd_dx', Grd_dx, options), istat)
  istat = min(wb_put('model/Hgrid/Grd_dy', Grd_dy, options), istat)
  istat = min(wb_put('model/Hgrid/Grd_x0_8', Grd_x0_8, options), istat)
  istat = min(wb_put('model/Hgrid/Grd_xl_8', Grd_xl_8, options), istat)
  istat = min(wb_put('model/Hgrid/Grd_y0_8', Grd_y0_8, options), istat)
  istat = min(wb_put('model/Hgrid/Grd_yl_8', Grd_yl_8, options), istat)

  ! Add CABCOR option to the whiteboard
  istat = min(wb_put('itf_phy/Bcor_cabcor' , Bcor_cabcor_S, WB_REWRITE_AT_RESTART), istat)

  return
 end subroutine save_extra_options
