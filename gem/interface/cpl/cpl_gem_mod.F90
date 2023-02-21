!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_gem_mod
 use cpl_gem_vars,     only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                             gni => cpl_phy_gni, gnj => cpl_phy_gnj, &
                             l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0, &
                             glb_i0_j0, cpl_numproc, &
                             cpl_myproc, cpl_ptopo_color, cpl_debug_L, Grd_yinyang_L, &
                             cpl_window, cpl_comm_data
 use rpn_comm_itf_mod
 use, intrinsic :: iso_fortran_env, only: INT64, REAL64, REAL32, &
                                          stdout => output_unit, stderr => error_unit

 public  :: cpl_init_fields
 public  :: cpl_recv_fields
 public  :: cpl_send_fields
 public  :: cpl_init_grid_params
 public  :: cpl_get_gem_fld
 public  :: cpl_store_gem_fld
 private :: get_grid_params
 private :: priv_send_field
 private :: priv_recv_field
 private :: yy_global_coll
 private :: yy_global_split
 private :: gather_grid_fld
 private :: scatter_grid_fld
 private :: get_var_index
 private :: grid_coll

 contains

  subroutine cpl_get_gem_fld(fld, name)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !   Get global gem field, using the exchange name
    !   defined by "name"
    !
    !   Currently returns a global field, ONLY on the 
    !   root task
    !
    !   Assumes cpl_bus_io has already been called
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! VARIABLE IMPORT
    use cpl_gem_vars, only: cpl_send_vars, cpl_send_xch_names
    use cpl_gem_vars, only: cpl_init_vars, ind_flkr, ind_flku, ind_flnd

    implicit none

    ! INPUTS
    character(*), intent(in) :: name

    ! OUTPUTS
    real, allocatable, dimension(:,:), intent(out) :: fld ! only populated on root task of ENTIRE AGCM

    ! LOCAL
    real, dimension(lni, lnj) :: lcl_fld            ! for the local mpi tile
    real, allocatable, dimension(:,:) :: grid_fld   ! for the full grid (only allocated for the main grid task)
    integer :: var_index

    !~~~~~~~~~~~~~~~~~~~~~
    ! Get the local field
    !~~~~~~~~~~~~~~~~~~~~~
    if ( trim(name) == "FLND" ) then
        lcl_fld(:,:) = cpl_init_vars(:, :, ind_flnd) + & ! Land Fraction
                       cpl_init_vars(:, :, ind_flkr) + & ! Resolved Lake Fraction
                       cpl_init_vars(:, :, ind_flku)     ! Unresolved Lake Fraction
    else
        ! find index in exchange list and use it to get the local field
        !   from the send space
        var_index    = get_var_index(var_name = name, var_list = cpl_send_xch_names)
        lcl_fld(:,:) = cpl_send_vars(:,:,var_index)
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Get the full grid field
    !~~~~~~~~~~~~~~~~~~~~~~~~~
    call gather_grid_fld(grid_fld, lcl_fld)

    !~~~~~~~~~~~~~~~~~~~~~~
    ! Get the global field
    !~~~~~~~~~~~~~~~~~~~~~~
    if ( cpl_myproc == 0 ) then ! if this is a root task within either grids
        allocate(fld(gni, gnj*2))
        call yy_global_coll(fld, grid_fld, gni, gnj)
    end if

    !~~~~~~~~~~
    ! Clean up
    !~~~~~~~~~~
    if ( allocated(grid_fld) ) deallocate(grid_fld)

  end subroutine cpl_get_gem_fld

  subroutine cpl_store_gem_fld(fld, name)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !   Take in a global gem field, and store it
    !   in the bus workspace
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! VARIABLE IMPORT
    use cpl_gem_vars, only: cpl_recv_vars, cpl_recv_xch_names
    
    implicit none

    ! INPUTS
    real, allocatable, dimension(:,:), intent(in) :: fld    ! global field - should only be allocated on root task
    character(*),                      intent(in) :: name   ! field name - used to locate space in bus work array

    ! LOCAL
    real, dimension(lni,lnj)          :: lcl_fld    ! local to the mpi tile
    real, allocatable, dimension(:,:) :: grid_fld   ! for the full grid (only allocated on the main task for each grid)
    integer :: var_index

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Split the global field into grid fields
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    if ( cpl_myproc == 0 ) then ! if this is a root task within either grids
        allocate(grid_fld(gni,gnj))
        call yy_global_split(fld, grid_fld)
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Scatter the grid field across tiles
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call scatter_grid_fld(grid_fld, lcl_fld)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Put the local field into the bus work space
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    var_index = get_var_index(var_name = name, var_list = cpl_recv_xch_names)
    cpl_recv_vars(:,:,var_index) = lcl_fld(:,:)

    !~~~~~~~~~~
    ! Clean up
    !~~~~~~~~~~
    if ( allocated(grid_fld) ) deallocate(grid_fld)

  end subroutine cpl_store_gem_fld

  function get_var_index(var_name, var_list) result(indx)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Return variable index from array of variable names
    !
    !   ASSUMES NO DUPLICATES
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! VARIABLE IMPORTS

    implicit none

    ! INPUTS
    character(*),               intent(in) :: var_name
    character(*), dimension(:), intent(in) :: var_list

    ! OUTPUTS
    integer :: indx

    ! LOCAL
    integer :: i
    logical :: var_found
    character(:), allocatable :: method

    method    = "get_var_index"
    var_found = .false.

    ! Search for entry in list
    do i = 1, size(var_list)
        if ( trim(adjustl(var_name)) == trim(adjustl(var_list(i))) ) then
            indx = i
            var_found = .true.
            exit
        end if
    end do

    ! Check if we found it
    if ( .not. var_found ) then
        write(stderr,*) method, ": failed to find ", trim(var_name)
        write(stderr,*) "   in ", var_list
        call xit(method, -1)
    end if

    ! Clean up
    deallocate(method)

  end function get_var_index

  subroutine cpl_init_fields(kount)
    use cpl_gem_vars, only: cpl_init_vars, cpl_init_l, ind_flkr, ind_flku, ind_flnd

    implicit none
    integer, intent(in) :: kount
!
! Local variables
!
    integer :: ivar
    integer :: ier
    character(len=16) :: cpl_name
    real, dimension(lni, lnj) :: fld

    if (.not. cpl_init_l) then
       call cpl_bus_io("INIT")
       fld(:, :) = cpl_init_vars(:, :, ind_flnd) + &
                   cpl_init_vars(:, :, ind_flkr) + cpl_init_vars(:, :, ind_flku)
       cpl_name = "FLND_atm"
       call priv_send_field(fld, cpl_name, kount, ier)

       cpl_init_l = .true.
    end if

    return
  end subroutine cpl_init_fields

  subroutine cpl_init_grid_params(center_lon_coord_glb, center_lat_coord_glb, &
                                  corner_lon_coord_glb, corner_lat_coord_glb, &
                                  cell_area_glb, cell_mask_glb)
    use rmn_gmm

    implicit none

    real(kind=REAL32), dimension(gni,   gnj*2),     intent(out) :: cell_area_glb
    real(kind=REAL32), dimension(gni,   gnj*2),     intent(out) :: cell_mask_glb
    real(kind=REAL32), dimension(gni,   gnj*2),     intent(out) :: center_lon_coord_glb
    real(kind=REAL32), dimension(gni,   gnj*2),     intent(out) :: center_lat_coord_glb
    real(kind=REAL32), dimension(gni+1, (gnj+1)*2), intent(out) :: corner_lon_coord_glb
    real(kind=REAL32), dimension(gni+1, (gnj+1)*2), intent(out) :: corner_lat_coord_glb

    real(kind=REAL32), dimension(gni,   gnj)   :: cell_area_grd
    real(kind=REAL32), dimension(gni,   gnj)   :: cell_mask_grd
    real(kind=REAL32), dimension(gni,   gnj)   :: center_lon_coord_grd
    real(kind=REAL32), dimension(gni,   gnj)   :: center_lat_coord_grd
    real(kind=REAL32), dimension(gni+1, gnj+1) :: corner_lon_coord_grd
    real(kind=REAL32), dimension(gni+1, gnj+1) :: corner_lat_coord_grd

    type(gmm_metadata) :: pmeta
    real, pointer,     dimension(:, :) :: var2d
    real, allocatable, dimension(:, :) :: fld
    integer :: ier
    integer :: l_maxx, l_maxy

    ! Obtain the grid cell mask, or the "panel weights", for YY grid, which
    !   represent what portion of each grid cell is contained in the non-overlapping region
    nullify(var2d)
    ier = gmm_get('GRDMASK', var2d, pmeta)
    if (associated(var2d)) then
       l_maxx = l_minx + lni - 1
       l_maxy = l_miny + lnj - 1
       allocate(fld(lni, lnj))
       fld(1:lni, 1:lnj) = var2d(l_minx:l_maxx, l_miny:l_maxy)
       call grid_coll(fld, cell_mask_grd, ier)
       deallocate(fld)
    else
       ier = -1
       write(*, *) 'ERROR: missing GMM var=> GRDMASK'
    end if

    if (cpl_myproc /= 0) then
       center_lon_coord_glb = 0.0 ; center_lat_coord_glb = 0.0
       corner_lon_coord_glb = 0.0 ; corner_lat_coord_glb = 0.0
       cell_area_glb = 0.0 ; cell_mask_glb = 0.0
       return
    end if

    ! Obtain the grid coordinate parameters
    call get_grid_params(center_lon_coord_grd, center_lat_coord_grd, &
                         corner_lon_coord_grd, corner_lat_coord_grd, cell_area_grd)

    if (Grd_yinyang_L) then

       call yy_global_coll(center_lat_coord_glb, center_lat_coord_grd, gni, gnj)
       call yy_global_coll(center_lon_coord_glb, center_lon_coord_grd, gni, gnj)
       call yy_global_coll(corner_lat_coord_glb, corner_lat_coord_grd, gni+1, gnj+1)
       call yy_global_coll(corner_lon_coord_glb, corner_lon_coord_grd, gni+1, gnj+1)
       call yy_global_coll(cell_area_glb, cell_area_grd, gni, gnj)
       call yy_global_coll(cell_mask_glb, cell_mask_grd, gni, gnj)

    else

       center_lat_coord_glb(1:gni,   1:gnj)   = center_lat_coord_grd(1:gni, 1:gnj)
       center_lon_coord_glb(1:gni,   1:gnj)   = center_lon_coord_grd(1:gni, 1:gnj)
       corner_lat_coord_glb(1:gni+1, 1:gnj+1) = corner_lat_coord_grd(1:gni+1, 1:gnj+1)
       corner_lon_coord_glb(1:gni+1, 1:gnj+1) = corner_lon_coord_grd(1:gni+1, 1:gnj+1)
       cell_area_glb(1:gni, 1:gnj) = cell_area_grd(1:gni, 1:gnj)
       cell_mask_glb(1:gni, 1:gnj) = cell_mask_grd(1:gni, 1:gnj)
    end if

    return
  end subroutine cpl_init_grid_params
!
  subroutine cpl_recv_fields(kount)
    use cpl_gem_vars, only: cpl_recv_vars, cpl_recv_xch_names, cpl_recv_nvars

    implicit none
    integer, intent(in) :: kount

    integer :: ivar
    integer :: ier
    character(len=16) :: cpl_name
    real, dimension(lni, lnj) :: fld

    !if (cpl_myproc == 0 .and. cpl_ptopo_color == 0) &
    !   call recv_data_rec(msg, cpl_master, "MSG")
    do ivar = 1, cpl_recv_nvars
       cpl_name = trim(cpl_recv_xch_names(ivar)) // '_atm'
       call priv_recv_field(fld, cpl_name, kount, ier)
       cpl_recv_vars(1:lni, 1:lnj, ivar) = fld(1:lni, 1:lnj)
    end do
!
!*    call cpl_bus_io("RECV")

    return
  end subroutine cpl_recv_fields
!
  subroutine cpl_send_fields(kount)
    use cpl_gem_vars, only: cpl_send_vars, cpl_send_xch_names, cpl_send_nvars

    implicit none
    integer, intent(in) :: kount

    integer :: ivar
    integer :: ier
    character(len=16) :: cpl_name
    real, dimension(lni, lnj) :: fld

!   Retrieve the coupling fields from the PHYS. buses
    call cpl_bus_io("SEND")

!   Perform global gather of needed Physics fields
    do ivar = 1, cpl_send_nvars
       cpl_name = trim(cpl_send_xch_names(ivar)) // '_atm'
       fld(1:lni, 1:lnj) = cpl_send_vars(1:lni, 1:lnj, ivar)

       call priv_send_field(fld, cpl_name, kount, ier)
    end do
    ! if (cpl_myproc == 0 .and. cpl_ptopo_color == 0) then
    !    msg(:) = 1
    !    call send_data_rec(msg, cpl_master, "MSG")
    ! end if

    return
  end subroutine cpl_send_fields

  subroutine get_grid_params(center_lon_coord, center_lat_coord, &
                             corner_lon_coord, corner_lat_coord, cell_area)
   use wb_itf_mod
   use hgrid_wb,     only: hgrid_wb_get
   use tdpack_const, only: pi_8, rayt_8
   implicit none

   real(kind=REAL32), dimension(gni,   gnj),   intent(out) :: cell_area
   real(kind=REAL32), dimension(gni,   gnj),   intent(out) :: center_lon_coord
   real(kind=REAL32), dimension(gni,   gnj),   intent(out) :: center_lat_coord
   real(kind=REAL32), dimension(gni+1, gnj+1), intent(out) :: corner_lon_coord
   real(kind=REAL32), dimension(gni+1, gnj+1), intent(out) :: corner_lat_coord

   integer :: istat
   integer :: ier
   integer :: ii
   integer :: jj, j2
   integer :: hx
   integer :: hy
   integer :: offset
   integer :: ni, nj
   integer :: Gdyn_ni, Gdyn_nj
   integer :: gphy_i0, gphy_in, gphy_j0, gphy_jn
   integer :: glbphy_gid, Grd_global_gid, dgid
   integer, dimension(4) :: hgc_array
   real :: Grd_dx
   real :: Grd_dy
   real(kind=REAL64) :: Grd_x0_8
   real(kind=REAL64) :: Grd_xl_8
   real(kind=REAL64) :: Grd_y0_8
   real(kind=REAL64) :: Grd_yl_8
   real(kind=REAL64), dimension(gni, gnj) :: cell_area_8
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
   istat = hgrid_wb_get('model/Hgrid/global', Grd_global_gid, F_lni=Gdyn_ni, F_lnj=Gdyn_nj)
   istat = min(wb_get('model/Hgrid/Grd_dx',   Grd_dx  ), istat)
   istat = min(wb_get('model/Hgrid/Grd_dy',   Grd_dy  ), istat)
   istat = min(wb_get('model/Hgrid/Grd_x0_8', Grd_x0_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_xl_8', Grd_xl_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_y0_8', Grd_y0_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_yl_8', Grd_yl_8), istat)

   ! Set global grid halo points and Physics grid offset
   hx = 4; hy = 4
   offset = 2

   allocate (posx_8(1-hx:Gdyn_ni+hx+1), posy_8(1-hy:Gdyn_nj+hy+1), &
             xpi(1-hx:Gdyn_ni+hx), ypi(1-hy:Gdyn_nj+hy))
   ni = Gdyn_ni + 2 * hx + 1
   nj = Gdyn_nj + 2 * hy + 1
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
   gphy_in = Gdyn_ni - offset
   gphy_j0 = 1 + offset
   gphy_jn = Gdyn_nj - offset

   ! Edges of the global Physics grid
   do ii = gphy_i0, gphy_in + 1
      xpi(ii) =  real((posx_8(ii - 1) + posx_8(ii)) * 0.5d0)
   end do

   do jj = gphy_j0, gphy_jn + 1
      ypi(jj) = real((posy_8(jj - 1) + posy_8(jj)) * 0.5d0)
   end do

   dgid = ezgdef_fmem(gni + 1, gnj + 1, 'Z', 'E', hgc_array(1), &
                      hgc_array(2), hgc_array(3), hgc_array(4), xpi(gphy_i0), ypi(gphy_j0))

   ! Obtain grid area array
   del_xy_8 = del_xg * deg2rad_8 * del_yg * deg2rad_8 * rayt_8**2
   do jj = 1, gnj
      j2 = jj + gphy_j0 - 1
      do ii = 1, gni
         cell_area_8(ii, jj) = del_xy_8 * cos(posy_8(j2) * deg2rad_8)
      end do
   end do
   cell_area = real(cell_area_8, kind=REAL32)

   deallocate (posx_8, posy_8, xpi, ypi)

   ! True grid (lat/lon) centers
   ier = gdll(glbphy_gid, center_lat_coord, center_lon_coord)

   ! True grid (lat/lon) corners
   ier = gdll(dgid, corner_lat_coord, corner_lon_coord)

   return
  end subroutine get_grid_params
!
  subroutine priv_send_field(lcl_fld, cpl_name, kount, ierr)
   use mpi
   implicit none

   integer, intent(in)  :: kount
   integer, intent(out) :: ierr
   character(len=16),         intent(in) :: cpl_name
   real, dimension(lni, lnj), intent(in) :: lcl_fld

   real, allocatable, dimension(:, :)  :: cpl_var_grd
   real, allocatable, dimension(:, :) :: cpl_var_glb

   allocate(cpl_var_grd(gni, gnj))
   call grid_coll(lcl_fld, cpl_var_grd, ierr)

   ! Send the global data to the coupler
   if (cpl_myproc == 0) then

      if (cpl_debug_L) &
         write(stdout, *) "Sending coupler field ", trim(cpl_name), " at ", kount
      if (Grd_yinyang_L) then

         allocate(cpl_var_glb(gni, gnj*2))
         call yy_global_coll(cpl_var_glb, cpl_var_grd, gni, gnj)

         deallocate(cpl_var_glb)
      else ! if .not. Grd_yinyang_L

         !call cancpl_send_fld(cpl_var_grd, cpl_name)
      end if

   end if
   deallocate(cpl_var_grd)

   return
  end subroutine priv_send_field

  subroutine priv_recv_field(lcl_fld, cpl_name, kount, ierr)
   use mpi
   implicit none

   integer, intent(in)  :: kount
   integer, intent(out) :: ierr
   character(len=16),         intent(in)  :: cpl_name
   real, dimension(lni, lnj), intent(out) :: lcl_fld

   real, allocatable, dimension(:, :) :: cpl_var_grd
   real, allocatable, dimension(:, :) :: cpl_var_glb
   real, allocatable, dimension(:)    :: vec1
   real, allocatable, dimension(:, :) :: vec2
   integer :: iproc
   integer :: jbuf
   integer :: stat
   integer :: tag
   integer :: ii
   integer :: jj

   if (cpl_myproc == 0) then
      allocate(cpl_var_grd(gni, gnj))

      if (Grd_yinyang_L) then
         ! Receive the global data for the recv field ('cpl_var_glb') from the coupler
         ! on the master PE of the Yin grid; and split it into the respective Yin and Yang grids
         tag = 401
         if (cpl_ptopo_color == 0) then
            allocate(vec2(gni * gnj, 2))
            allocate(cpl_var_glb(gni, gnj*2))

            !call cancpl_recv_fld(cpl_var_glb, cpl_name)
            cpl_var_glb = 0.0  !!! TEMP: To be removed !!!

            ! Send data from Yin (couleur 0) to Yang (couleur 1)
            ! reshape must have equal elements in src and destination
            vec2 = reshape(cpl_var_glb(:, :), [gni * gnj, 2])
            call RPN_COMM_send(vec2(:, 2), gni * gnj, 'MPI_REAL', 1, tag, 'GRIDPEERS', ierr)
            cpl_var_grd(1:gni, 1:gnj) = cpl_var_glb(1:gni, 1:gnj)
            deallocate(vec2, cpl_var_glb)

         else
            allocate(vec1(gni * gnj))
            call RPN_COMM_recv(vec1, gni*gnj, 'MPI_REAL', 0, tag, 'GRIDPEERS', stat, ierr)
            cpl_var_grd(1:gni, 1:gnj) = reshape(vec1, [gni, gnj])
            deallocate(vec1)
         end if

      else ! if .not. Grd_yinyang_L

         !call cancpl_recv_fld(cpl_var_grd, cpl_name)
         cpl_var_grd = 0.0  !!! TEMP: To be removed !!!

      end if
      if (cpl_debug_L) &
         write(stdout, *) "Receiving coupler field ", trim(cpl_name), " at ", kount !trim(cpl_time_string)
!
   end if

   ! Distribute the data on the domain to each PE tile
   call MPI_Win_Fence(0, cpl_window, ierr)
   if (cpl_myproc == 0) then

!     Copy local data (LD) segment to domain field on processor 1
      do jj = 1, lnj
         do ii = 1, lni
            lcl_fld(ii, jj) = cpl_var_grd(ii, jj)
         end do
      end do

!     Send local data (LD) segments from the root processor on the domain
      allocate(vec2(gni * gnj, cpl_numproc))
      do iproc = 2, cpl_numproc
         jbuf = 0
         do jj = glb_i0_j0(2, iproc), glb_i0_j0(4, iproc)
            do ii = glb_i0_j0(1, iproc), glb_i0_j0(3, iproc)
               jbuf = jbuf + 1
               vec2(jbuf, iproc) = cpl_var_grd(ii, jj)
            end do
         end do
!         target_disp = 0 !(ied - i0 + 1) * (jed - j0 + 1)
!         target_rank = iproc
         call MPI_put(vec2(1,iproc), jbuf, MPI_REAL, iproc-1, 0_mpi_address_kind, &
                      jbuf, MPI_REAL, cpl_window, ierr)
      end do

   end if

   call MPI_Win_Fence(0, cpl_window, ierr)

   if (cpl_myproc == 0) then
      deallocate(vec2)
      deallocate(cpl_var_grd)
   else
!    Receive the local data (LD) segment from processor 1
      jbuf = 0
      do jj = 1 ,lnj
         do ii = 1, lni
            jbuf = jbuf + 1
            lcl_fld(ii, jj) = cpl_comm_data(jbuf)
         end do
      end do
   end if

   return
  end subroutine priv_recv_field

  subroutine yy_global_coll(cpl_var_glb, cpl_var_grd, ni, nj)
   implicit none

   integer, intent(in) :: ni
   integer, intent(in) :: nj
   real, dimension(ni, nj),   intent(in)  :: cpl_var_grd
   real, dimension(ni, nj*2), intent(out) :: cpl_var_glb

   real, allocatable, dimension(:, :) :: vec1
   real, allocatable, dimension(:, :) :: vec2
   integer :: ierr
   integer :: stat
   integer :: tag

   ! Merge from Yang (couleur 1) to Yin (couleur 0)
   ! reshape must have equal elements in src and destination
   tag = 401

   if (cpl_ptopo_color == 0) then
      cpl_var_glb(1:ni, 1:nj) = cpl_var_grd(1:ni, 1:nj)

      allocate(vec2(ni * nj, 2))
      vec2 = reshape(cpl_var_glb(:, :), [ni * nj, 2])
      call RPN_COMM_recv(vec2(1,2), ni * nj, 'MPI_REAL', 1, tag, 'GRIDPEERS', stat, ierr)
      cpl_var_glb(:, :) = reshape(vec2, [ni, nj*2])

      deallocate(vec2)

   else

      allocate(vec1(ni * nj, 1))
      vec1 = reshape(cpl_var_grd(:, :), [ni * nj, 1])
      call RPN_COMM_send(vec1, ni * nj, 'MPI_REAL', 0, tag, 'GRIDPEERS', ierr)

      deallocate(vec1)
      cpl_var_glb = 0.0
   end if

   return
  end subroutine yy_global_coll

  subroutine yy_global_split(gbl_fld, grid_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Yin-Yang global split
    !
    !   Split global field into yin-yang specific grid
    !   fields on the root tasks of each grid
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    implicit none

    ! INPUTS
    real, allocatable, dimension(:,:), intent(in)  :: gbl_fld ! should only be allocated on root agcm task

    ! OUTPUTS
    real, allocatable, dimension(:,:), intent(out) :: grid_fld ! will only be allocated on root tasks within each grid

    ! LOCAL
    integer :: mpi_tag, ierr, stat
    real, dimension(gni*gnj) :: buffer

    mpi_tag = 401
    if ( cpl_myproc == 0 ) then
        ! we're on a root task within the grid, allocate space
        allocate(grid_fld(gni,gnj))

        if ( cpl_ptopo_color == 0 ) then
            ! We're on the root Yin task
             
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Populate the Yin grid grid field
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            grid_fld(:,:) = gbl_fld(1:gni, 1:gnj)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Create send buffer and send to Yang grid root task
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            buffer = reshape(gbl_fld(1:gni, gnj+1:gnj*2), [gni * gnj])
            call RPN_COMM_send(buffer, gni*gnj, 'MPI_REAL', 1, mpi_tag, 'GRIDPEERS', ierr)

        else
            ! We're on the root Yang task
            
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Receive send buffer from root Yin task, and populate grid_fld
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call RPN_COMM_recv(buffer, gni*gnj, 'MPI_REAL', 0, mpi_tag, 'GRIDPEERS', stat, ierr)
            grid_fld(:,:) = reshape(buffer, [gni,gnj])

        endif
    endif
  end subroutine yy_global_split

  subroutine gather_grid_fld(grid_fld, lcl_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Gather up all the local data segments and
    !   place them in grid_fld.
    !
    ! Notes:
    !   - this results in a full grid field
    !       on the root task for each grid
    !   - we set the work arary to gni*gnj to make
    !       sure it can hold any buffer necessary.
    !       It only needs to catch local fields, but
    !       they can be different on each task
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    implicit none 

    ! INPUTS
    real, dimension(lni, lnj), intent(in) :: lcl_fld

    ! OUTPUTS
    real, allocatable, dimension(:,:), intent(out) :: grid_fld

    ! LOCAL 
    integer :: i, j, k
    integer :: grid_i, grid_j
    integer :: mpi_tag
    integer :: stat
    integer :: ierr
    integer :: proc_num
    integer :: buffer_size
    real, dimension(gni*gnj) :: wrk ! work array to hold send/recv buffers

    mpi_tag = 411
    if ( cpl_myproc == 0 ) then ! we're on a root task within the grid
        allocate(grid_fld(gni,gnj))

        ! First store this tasks local field in the grid field
        !   by transforming the local indices to the grid indices
        do j = 1, lnj
            grid_j = j + l_miny - 1
            do i = 1, lni
                grid_i = i + l_minx - 1
                grid_fld(grid_i, grid_j) = lcl_fld(i,j)
            end do
        end do

        ! Receive the local segments from all other processors
        !   (sent below)
        do proc_num = 2, cpl_numproc
            ! determine buffer size that we expect from this processor
            buffer_size = (glb_i0_j0(4, proc_num) - glb_i0_j0(2, proc_num) + 1) * &
                          (glb_i0_j0(3, proc_num) - glb_i0_j0(1, proc_num) + 1)

            ! receive into buffer
            call RPN_COMM_recv(wrk, buffer_size, 'MPI_REAL', proc_num - 1, mpi_tag, 'GRID', stat, ierr)

            ! unpack buffer into grid array
            k = 1
            do j = glb_i0_j0(2, proc_num), glb_i0_j0(4, proc_num)
                do i = glb_i0_j0(1, proc_num), glb_i0_j0(3, proc_num)
                    grid_fld(i,j) = wrk(k)
                    k = k + 1
                end do
            end do
        end do
    else
        ! Send the local segments to the root processor of this grid
        buffer_size = lni*lnj
        k = 1
        do j = 1, lnj
            do i = 1, lni
                wrk(k) = lcl_fld(i,j)
                k = k + 1
            end do
        end do
        call RPN_COMM_send(wrk, buffer_size, 'MPI_REAL', 0, mpi_tag, 'GRID', ierr)
    end if
  end subroutine gather_grid_fld

  subroutine scatter_grid_fld(grid_fld, lcl_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Take in the full grid field and scatter it across
    !   mpi tasks within the grid communicator
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    use mpi
    implicit none

    ! INPUTS
    real, allocatable, dimension(:,:), intent(in) :: grid_fld ! should only be allocated on root tasks within grid

    ! OUTPUTS
    real, dimension(:,:), intent(out) :: lcl_fld ! within mpi-rank

    ! LOCAL
    integer :: i, j
    integer :: ierr
    integer :: grid_i, grid_j
    integer :: proc_num, task_num
    integer :: buffer_size, rma_window_index
    real, dimension(gni*gni) :: work_space ! temporary work space (seems large..)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Synchronize processes to begin RMA exposure epoch
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call MPI_Win_Fence(0, cpl_window, ierr)

    if ( cpl_myproc == 0 ) then
        
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate local field on root grid tasks
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do j = 1, lnj
            grid_j = j + l_miny - 1
            do i = 1, lni
                grid_i = i + l_minx - 1
                lcl_fld(i,j) = grid_fld(grid_i, grid_j)
            end do
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Place portion of grid field in RMA window to be 
        !   accessed by other tasks below
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do proc_num = 2, cpl_numproc
            ! task index starts at 0
            task_num = proc_num - 1

            ! reset buffer and size counter for this processor
            buffer_size   = 0
            work_space(:) = 0

            ! set buffer and size counter
            do grid_j = glb_i0_j0(2, proc_num), glb_i0_j0(4, proc_num)
                do grid_i = glb_i0_j0(1, proc_num), glb_i0_j0(3, proc_num)
                    buffer_size = buffer_size + 1
                    work_space(buffer_size) = grid_fld(grid_i, grid_j)
                end do
            end do

            ! place in RMA window for target process
            call MPI_put(work_space(1), buffer_size, MPI_REAL, task_num, 0_mpi_address_kind, &
                            buffer_size, MPI_REAL, cpl_window, ierr)
        end do
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! End RMA exposure epoch, synchronizing across tasks
    !   before accessing the local field data
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call MPI_Win_Fence(0, cpl_window, ierr)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Access data from RMA window to build lcl field on other processors
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    if ( cpl_myproc /= 0 ) then
        rma_window_index = 0
        do j = 1, lnj
            do i = 1, lni
                rma_window_index = rma_window_index + 1
                lcl_fld(i,j) = cpl_comm_data(rma_window_index)
            end do
        end do
    end if
  end subroutine scatter_grid_fld

  subroutine grid_coll(lcl_fld, grd_fld, ierr)
   use mpi
   implicit none

   integer, intent(out) :: ierr
   real, dimension(lni, lnj), intent(in)  :: lcl_fld
   real, dimension(gni, gnj), intent(out) :: grd_fld

   real, allocatable, dimension(:) :: vec0
   integer :: iproc
   integer :: jbuf
   integer :: stat
   integer :: tag
   integer :: ii
   integer :: jj

   tag = 210
   allocate(vec0(gni * gnj))
   if (cpl_myproc == 0) then

!     Copy local data (LD) segment to domain field on processor 1
      do jj = 1, lnj
         do ii = 1, lni !
            grd_fld(ii, jj) = lcl_fld(ii, jj)
         end do
      end do

!     Receive the local data (LD) segments from all other processors

      do iproc = 2, cpl_numproc
         jbuf = (glb_i0_j0(4, iproc) - glb_i0_j0(2, iproc) + 1) * &
                (glb_i0_j0(3, iproc) - glb_i0_j0(1, iproc) + 1)
         call RPN_COMM_recv(vec0, jbuf, 'MPI_REAL', iproc - 1, tag, 'GRID', stat, ierr)
         jbuf = 0
         do jj = glb_i0_j0(2, iproc), glb_i0_j0(4, iproc)
            do ii = glb_i0_j0(1, iproc), glb_i0_j0(3, iproc)
               jbuf = jbuf + 1
               grd_fld(ii, jj) = vec0(jbuf)
            end do
         end do
      end do

   else

!    Send local data (LD) segment to processor 1
      jbuf = 0
      do jj = 1, lnj
         do ii = 1, lni
            jbuf = jbuf + 1
            vec0(jbuf) = lcl_fld(ii, jj)
         end do
      end do
      call RPN_COMM_send(vec0, jbuf, 'MPI_REAL', 0, tag, 'GRID', ierr)

      grd_fld(:, :) = 0.0
   end if
   deallocate(vec0)

   return
  end subroutine grid_coll
 end module cpl_gem_mod
