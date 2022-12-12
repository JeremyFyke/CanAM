 subroutine get_grid_params(lon_coord, lat_coord, cell_area)
  use cpl_mod,      only: cpl_phy_gni, cpl_phy_gnj, Grd_yinyang_L, cpl_myproc
  use wb_itf_mod
  use hgrid_wb,     only: hgrid_wb_get
  use tdpack_const, only: pi_8, rayt_8
  use, intrinsic :: iso_fortran_env, only: REAL64
  implicit none

  real(kind=REAL64), dimension(cpl_phy_gni, cpl_phy_gnj), intent(out) :: lon_coord
  real(kind=REAL64), dimension(cpl_phy_gni, cpl_phy_gnj), intent(out) :: lat_coord
  real(kind=REAL64), dimension(cpl_phy_gni, cpl_phy_gnj), intent(out) :: cell_area

  integer :: istat
  integer :: ier
  integer :: ii
  integer :: jj, j2
  integer :: hx
  integer :: hy
  integer :: offset
  integer :: ni, nj
  integer :: G_ni, G_nj
  integer :: gphy_i0, gphy_in, gphy_j0, gphy_jn
  integer :: glbphy_gid, Grd_global_gid, dgid
  integer, dimension(4) :: hgc_array
  real :: Grd_dx
  real :: Grd_dy
  real(kind=REAL64) :: Grd_x0_8
  real(kind=REAL64) :: Grd_xl_8
  real(kind=REAL64) :: Grd_y0_8
  real(kind=REAL64) :: Grd_yl_8
  real, dimension(cpl_phy_gni + 1, cpl_phy_gnj + 1) :: loneg, lateg
  real, allocatable, dimension(:, :) :: loncr, latcr
  real, allocatable, dimension(:) :: xpi
  real, allocatable, dimension(:) :: ypi
  real(kind=REAL64), allocatable, dimension(:) :: posx_8
  real(kind=REAL64), allocatable, dimension(:) :: posy_8
  real(kind=REAL64) :: del_xg, del_yg, del_xy_8
  real(kind=REAL64) :: x0, xl, y0, yl
  real(kind=REAL64), parameter :: deg2rad_8 = pi_8 / 180.0d0

  integer, external :: gdll, ezgdef_fmem

  istat = WB_OK
  istat = hgrid_wb_get('model/Hgrid/glbphy', glbphy_gid)
  istat = hgrid_wb_get('model/Hgrid/global', Grd_global_gid, F_lni=G_ni, F_lnj=G_nj)
  istat = min(wb_get('model/Hgrid/Grd_dx',   Grd_dx  ), istat)
  istat = min(wb_get('model/Hgrid/Grd_dy',   Grd_dy  ), istat)
  istat = min(wb_get('model/Hgrid/Grd_x0_8', Grd_x0_8), istat)
  istat = min(wb_get('model/Hgrid/Grd_xl_8', Grd_xl_8), istat)
  istat = min(wb_get('model/Hgrid/Grd_y0_8', Grd_y0_8), istat)
  istat = min(wb_get('model/Hgrid/Grd_yl_8', Grd_yl_8), istat)

  ! Set global grid halo points and Physics grid offset
  hx = 4; hy = 4
  offset = 2

  allocate (posx_8(1-hx:G_ni+hx+1), posy_8(1-hy:G_nj+hy+1), &
            xpi(1-hx:G_ni+hx), ypi(1-hy:G_nj+hy))
  ni = G_ni + 2 * hx + 1
  nj = G_nj + 2 * hy + 1
  x0 = Grd_x0_8 - dble(hx)   * dble(Grd_dx)
  y0 = Grd_y0_8 - dble(hy)   * dble(Grd_dy)
  xl = Grd_xl_8 + dble(hx+1) * dble(Grd_dx)
  yl = Grd_yl_8 + dble(hy+1) * dble(Grd_dy)

  call set_gemHgrid4(posx_8, posy_8, ni, nj, &
                     Grd_dx, Grd_dy, x0, xl, y0, yl, Grd_yinyang_L)

  ! Distance between grid points in x direction
  del_xg = posx_8(2) - posx_8(1)
  ! Distance between grid points in y direction
  del_yg = posy_8(2) - posy_8(1)

  hgc_array = 0
  istat = min(wb_get('model/Hgrid/hgcrot', hgc_array, ii), istat)
 ! Hgc_ig1ro = hgc_array(1)
 ! Hgc_ig2ro = hgc_array(2)
 ! Hgc_ig3ro = hgc_array(3)
 ! Hgc_ig4ro = hgc_array(4)

  gphy_i0 = 1 + offset
  gphy_in = G_ni - offset
  gphy_j0 = 1 + offset
  gphy_jn = G_nj - offset

  ! Edges of the global Physics grid
  do ii = gphy_i0, gphy_in + 1
     xpi(ii) =  real((posx_8(ii - 1) + posx_8(ii)) * 0.5d0)
  end do

  do jj = gphy_j0, gphy_jn + 1
     ypi(jj) = real((posy_8(jj - 1) + posy_8(jj)) * 0.5d0)
  end do

  dgid = ezgdef_fmem(cpl_phy_gni + 1, cpl_phy_gnj + 1, 'Z', 'E', hgc_array(1), &
                     hgc_array(2), hgc_array(3), hgc_array(4), xpi(gphy_i0), ypi(gphy_j0))

  ! Obtain grid area array
  del_xy_8 = del_xg * deg2rad_8 * del_yg * deg2rad_8 * rayt_8**2
  do jj = 1, cpl_phy_gnj
     j2 = jj + gphy_j0 - 1
     do ii = 1, cpl_phy_gni
        cell_area(ii, jj) = del_xy_8 * cos(posy_8(j2) * deg2rad_8)
     end do
  end do

  deallocate (posx_8, posy_8, xpi, ypi)

  ! True grid (lat/lon) centers
  allocate(latcr(cpl_phy_gni, cpl_phy_gnj), loncr(cpl_phy_gni, cpl_phy_gnj))
  ier = gdll(glbphy_gid, latcr, loncr)
  lon_coord = real(loncr, kind=REAL64)
  lat_coord = real(latcr, kind=REAL64)
  deallocate(latcr, loncr)

  ! True grid (lat/lon) edges
  ier = gdll(dgid, lateg, loneg)

  return
 end subroutine get_grid_params
