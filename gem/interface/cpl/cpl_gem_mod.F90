!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_gem_mod
 use cpl_gem_vars,     only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                             gni => cpl_phy_gni, gnj => cpl_phy_gnj, &
                             l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0, &
                             lni_max => cpl_lni_max, lnj_max => cpl_lnj_max, &
                             glb_i0_j0, cpl_numproc, &
                             im, iosic, iowat, iulak, &
                             cpl_myproc, cpl_ptopo_color, Grd_yinyang_L, &
                             cpl_window, cpl_comm_data, &
                             xlon1, xlat1, xlon2, xlat2, rot_matrix
 use, intrinsic :: iso_fortran_env, only: INT64, REAL64, REAL32, &
                                          stdout => output_unit, stderr => error_unit

 public  :: cpl_init_grid_params
 public  :: cpl_get_gem_fld, cpl_get_gem_fld_4, cpl_get_gem_fld_8
 public  :: scatter_global_fld
 public  :: rotate_wind
 public  :: get_var_index
 private :: get_grid_params
 private :: yy_global_coll
 private :: yy_global_split
 private :: scatter_grid_fld
 private :: scatter_grid_fld_no_rma
 private :: gather_grid_fld

 interface cpl_get_gem_fld
    module procedure cpl_get_gem_fld_4
    module procedure cpl_get_gem_fld_8
 end interface

 contains

  subroutine cpl_get_gem_fld_8(fld, lcl_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !   Get global gem field, using the exchange name
    !   defined by "name"
    !
    !   Currently returns a global field, ONLY on the
    !   root task
    !
    !   Assumes cpl_bus_io has already been called
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    implicit none

    ! OUTPUTS
    real(kind=REAL64), allocatable, dimension(:,:), intent(out) :: fld ! only populated on root task of ENTIRE AGCM
    real(kind=REAL64), dimension(lni, lnj),         intent(in)  :: lcl_fld  ! for the local mpi tile

    ! LOCAL
    real(kind=REAL64), allocatable, dimension(:,:) :: grid_fld   ! for the full grid (only allocated for the main grid task)
    integer :: ierr

    !~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Get the full grid field
    !~~~~~~~~~~~~~~~~~~~~~~~~~
    call gather_grid_fld(grid_fld, lcl_fld, ierr)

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

  end subroutine cpl_get_gem_fld_8

  subroutine cpl_get_gem_fld_4(fld, lcl_fld_4)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !   Get global gem field, using the exchange name
    !   defined by "name"
    !
    !   Currently returns a global field, ONLY on the
    !   root task
    !
    !   Assumes cpl_bus_io has already been called
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    implicit none

    ! OUTPUTS
    real(kind=REAL64), allocatable, dimension(:,:), intent(out) :: fld ! only populated on root task of ENTIRE AGCM
    real(kind=REAL32), dimension(lni, lnj),         intent(in)  :: lcl_fld_4  ! for the local mpi tile

    ! LOCAL
    real(kind=REAL64), dimension(lni, lnj) :: lcl_fld_8

    lcl_fld_8 = real(lcl_fld_4, kind=REAL64)
    call cpl_get_gem_fld_8(fld, lcl_fld_8)

  end subroutine cpl_get_gem_fld_4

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

  subroutine cpl_init_grid_params(glbphy_gid, &
                                  center_lon_coord_glb, center_lat_coord_glb, &
                                  corner_lon_coord_glb, corner_lat_coord_glb, &
                                  cell_area_glb)

    implicit none

    real(kind=REAL64), dimension(gni,   gnj*2),     intent(out) :: cell_area_glb
    real(kind=REAL64), dimension(gni,   gnj*2),     intent(out) :: center_lon_coord_glb
    real(kind=REAL64), dimension(gni,   gnj*2),     intent(out) :: center_lat_coord_glb
    real(kind=REAL64), dimension(gni+1, (gnj+1)*2), intent(out) :: corner_lon_coord_glb
    real(kind=REAL64), dimension(gni+1, (gnj+1)*2), intent(out) :: corner_lat_coord_glb

    real(kind=REAL64), dimension(gni,   gnj)   :: cell_area_grd
    real(kind=REAL64), dimension(gni,   gnj)   :: center_lon_coord_grd
    real(kind=REAL64), dimension(gni,   gnj)   :: center_lat_coord_grd
    real(kind=REAL64), dimension(gni+1, gnj+1) :: corner_lon_coord_grd
    real(kind=REAL64), dimension(gni+1, gnj+1) :: corner_lat_coord_grd
    integer, intent(in) :: glbphy_gid

    ! Obtain the grid coordinate parameters
    call get_grid_params(glbphy_gid, center_lon_coord_grd, center_lat_coord_grd, &
                         corner_lon_coord_grd, corner_lat_coord_grd, cell_area_grd)

    if (cpl_myproc /= 0) then
       center_lon_coord_glb = 0.0d0 ; center_lat_coord_glb = 0.0d0
       corner_lon_coord_glb = 0.0d0 ; corner_lat_coord_glb = 0.0d0
       cell_area_glb = 0.0d0
       return
    end if

    if (Grd_yinyang_L) then

       call yy_global_coll(center_lat_coord_glb, center_lat_coord_grd, gni, gnj)
       call yy_global_coll(center_lon_coord_glb, center_lon_coord_grd, gni, gnj)
       call yy_global_coll(corner_lat_coord_glb, corner_lat_coord_grd, gni+1, gnj+1)
       call yy_global_coll(corner_lon_coord_glb, corner_lon_coord_grd, gni+1, gnj+1)
       call yy_global_coll(cell_area_glb, cell_area_grd, gni, gnj)

    else

       center_lat_coord_glb(1:gni,   1:gnj)   = center_lat_coord_grd(1:gni, 1:gnj)
       center_lon_coord_glb(1:gni,   1:gnj)   = center_lon_coord_grd(1:gni, 1:gnj)
       corner_lat_coord_glb(1:gni+1, 1:gnj+1) = corner_lat_coord_grd(1:gni+1, 1:gnj+1)
       corner_lon_coord_glb(1:gni+1, 1:gnj+1) = corner_lon_coord_grd(1:gni+1, 1:gnj+1)
       cell_area_glb(1:gni, 1:gnj) = cell_area_grd(1:gni, 1:gnj)
    end if

    return
  end subroutine cpl_init_grid_params
!
  subroutine get_grid_params(glbphy_gid, center_lon_coord, center_lat_coord, &
                             corner_lon_coord, corner_lat_coord, cell_area)
   use wb_itf_mod
   use hgrid_wb,     only: hgrid_wb_get
   use tdpack_const, only: pi_8, rayt_8
   implicit none

   real(kind=REAL64), dimension(gni,   gnj),   intent(out) :: cell_area
   real(kind=REAL64), dimension(gni,   gnj),   intent(out) :: center_lon_coord
   real(kind=REAL64), dimension(gni,   gnj),   intent(out) :: center_lat_coord
   real(kind=REAL64), dimension(gni+1, gnj+1), intent(out) :: corner_lon_coord
   real(kind=REAL64), dimension(gni+1, gnj+1), intent(out) :: corner_lat_coord
   integer, intent(in) :: glbphy_gid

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
   integer :: Grd_global_gid, dgid
   integer, dimension(4) :: hgc_array
   real :: Grd_dx
   real :: Grd_dy
   real(kind=REAL64) :: Grd_x0_8
   real(kind=REAL64) :: Grd_xl_8
   real(kind=REAL64) :: Grd_y0_8
   real(kind=REAL64) :: Grd_yl_8
   real, allocatable, dimension(:) :: xpi
   real, allocatable, dimension(:) :: ypi
   real(kind=REAL64), allocatable, dimension(:) :: posx_8
   real(kind=REAL64), allocatable, dimension(:) :: posy_8
   real(kind=REAL64) :: del_xg, del_yg, del_xy_8
   real(kind=REAL64) :: x0, xl, y0, yl
   real(kind=REAL32), dimension(3, 3) :: r
   real(kind=REAL64), parameter :: deg2rad_8 = pi_8 / 180.0d0
   real(kind=REAL32), dimension(gni,   gnj) :: center_lon_coord_4
   real(kind=REAL32), dimension(gni,   gnj) :: center_lat_coord_4
   real(kind=REAL32), dimension(gni+1, gnj+1) :: corner_lon_coord_4
   real(kind=REAL32), dimension(gni+1, gnj+1) :: corner_lat_coord_4

   integer, external :: gdll, ezgdef_fmem

   istat = WB_OK
   istat = hgrid_wb_get('model/Hgrid/global', Grd_global_gid, F_lni=Gdyn_ni, F_lnj=Gdyn_nj)
   istat = min(wb_get('model/Hgrid/Grd_dx',   Grd_dx  ), istat)
   istat = min(wb_get('model/Hgrid/Grd_dy',   Grd_dy  ), istat)
   istat = min(wb_get('model/Hgrid/Grd_x0_8', Grd_x0_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_xl_8', Grd_xl_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_y0_8', Grd_y0_8), istat)
   istat = min(wb_get('model/Hgrid/Grd_yl_8', Grd_yl_8), istat)

   hgc_array = 0
   istat = min(wb_get('model/Hgrid/hgcrot', hgc_array, ii), istat)
  ! Hgc_ig1ro = hgc_array(1)
  ! Hgc_ig2ro = hgc_array(2)
  ! Hgc_ig3ro = hgc_array(3)
  ! Hgc_ig4ro = hgc_array(4)

  ! Obtain and save the rotational matrix for each MPI tile
   call cigaxg ('E', xlat1, xlon1, xlat2, xlon2, hgc_array(1), &
                     hgc_array(2), hgc_array(3), hgc_array(4))
   call ez_crot(r, rot_matrix, xlon1, xlat1, xlon2, xlat2)

   if (cpl_myproc /= 0) then
      center_lon_coord = 0.0 ; center_lat_coord = 0.0
      corner_lon_coord = 0.0 ; corner_lat_coord = 0.0
      cell_area = 0.0d0
      return
   end if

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
         cell_area(ii, jj) = del_xy_8 * cos(posy_8(j2) * deg2rad_8)
      end do
   end do

   deallocate (posx_8, posy_8, xpi, ypi)

   ! True grid (lat/lon) centers
   ier = gdll(glbphy_gid, center_lat_coord_4, center_lon_coord_4)
   center_lat_coord = real(center_lat_coord_4, kind=REAL64)
   center_lon_coord = real(center_lon_coord_4, kind=REAL64)

   ! True grid (lat/lon) corners
   ier = gdll(dgid, corner_lat_coord_4, corner_lon_coord_4)
   corner_lat_coord = real(corner_lat_coord_4, kind=REAL64)
   corner_lon_coord = real(corner_lon_coord_4, kind=REAL64)

   return
  end subroutine get_grid_params
!
  subroutine scatter_global_fld(global_fld, lcl_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !   Retrieve a global field from the AGCM root node
    !   and scatter it into local fields on each process in
    !   to be stored in the bus staging space
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    implicit none

    ! INPUTS
    real, allocatable, dimension(:,:), intent(in) :: global_fld ! for the full grid (only allocated on the main agcm task)
    real, dimension(lni, lnj), intent(out)        :: lcl_fld    ! local to the mpi tile

    ! LOCAL
    real, allocatable, dimension(:,:) :: grid_fld   ! for the full grid (only allocated on the main task for each grid)
    integer :: ierr

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Split the global field into grid fields
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    if ( cpl_myproc == 0 ) then ! if this is a root task within either grids
        call yy_global_split(grid_fld, global_fld)
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Scatter the grid field across tiles
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call scatter_grid_fld_no_rma(lcl_fld, grid_fld, ierr)
    !call scatter_grid_fld(lcl_fld, grid_fld, ierr)

    !~~~~~~~~~~
    ! Clean up
    !~~~~~~~~~~
    if ( allocated(grid_fld) ) deallocate(grid_fld)

    return
  end subroutine scatter_global_fld

  subroutine yy_global_coll(cpl_var_glb, cpl_var_grd, ni, nj)
   implicit none

   integer, intent(in) :: ni
   integer, intent(in) :: nj
   real(kind=REAL64), dimension(ni, nj),   intent(in)  :: cpl_var_grd
   real(kind=REAL64), dimension(ni, nj*2), intent(out) :: cpl_var_glb

   real(kind=REAL64), allocatable, dimension(:, :) :: vec1
   real(kind=REAL64), allocatable, dimension(:, :) :: vec2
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
      call RPN_COMM_recv(vec2(1,2), ni * nj, 'MPI_DOUBLE_PRECISION', 1, tag, 'GRIDPEERS', stat, ierr)
      cpl_var_glb(:, :) = reshape(vec2, [ni, nj*2])

      deallocate(vec2)

   else

      allocate(vec1(ni * nj, 1))
      vec1 = reshape(cpl_var_grd(:, :), [ni * nj, 1])
      call RPN_COMM_send(vec1, ni * nj, 'MPI_DOUBLE_PRECISION', 0, tag, 'GRIDPEERS', ierr)

      deallocate(vec1)
      cpl_var_glb = 0.0d0
   end if

   return
  end subroutine yy_global_coll

  subroutine yy_global_split(grid_fld, global_fld)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Yin-Yang global split
    !
    !   Access the temporary storage space on the root
    !   task and split it into grid fields on each
    !   grid leader
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    implicit none

    ! INPUTS
    real, allocatable, dimension(:,:), intent(in) :: global_fld   ! for the full grid (only allocated on the main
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
            ! We're on the root Yin task, which is the AGCM root within the agcm communicator
            if (.not. allocated(global_fld)) then
               write(stderr, *) " Global coupling array not properly allocated! "
               call xit("yy_global_split", -1)
            end if

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Populate the Yin grid field
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            grid_fld(:,:) = global_fld(1:gni, 1:gnj)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Create send buffer and send to Yang grid root task
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            buffer = reshape(global_fld(1:gni, gnj+1:gnj*2), [gni * gnj])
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

  subroutine scatter_grid_fld_no_rma(lcl_fld, grid_fld, ierr)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Assuming the temp storage space holds a grid field
    !   scatter it into local fields for every mpi process
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    use mpi
    implicit none

    ! INPUT
    real, allocatable, dimension(:,:), intent(in) :: grid_fld   ! for the full grid (only allocated on the main task for each grid)
    ! OUTPUTS
    real, dimension(lni, lnj), intent(out) :: lcl_fld ! within mpi-rank
    integer                                :: ierr

    ! LOCAL
    integer :: i, j, k, tag, stat, grid_root_task
    integer :: proc_num, task_num
    integer :: buffer_size
    real, allocatable, dimension(:) :: work_space

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Define vars for mpi communication
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    tag = 211
    grid_root_task = 0

    if ( cpl_myproc == grid_root_task ) then
        allocate(work_space(lni_max*lnj_max))

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate local field on root grid tasks
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do j = 1, lnj
            do i = 1, lni
                lcl_fld(i,j) = grid_fld(i,j)
            end do
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate buffer and send to other tasks
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do proc_num = 2, cpl_numproc
            ! task index starts at 0
            task_num = proc_num - 1

            ! reset buffer and size counter for this processor
            buffer_size   = 0
            work_space(:) = 0

            ! set buffer and size counter
            do j = glb_i0_j0(2, proc_num), glb_i0_j0(4, proc_num)
                do i = glb_i0_j0(1, proc_num), glb_i0_j0(3, proc_num)
                    buffer_size = buffer_size + 1
                    work_space(buffer_size) = grid_fld(i,j)
                end do
            end do

            ! Send to non root tasks!
            call RPN_COMM_send(work_space(1:buffer_size), buffer_size, 'MPI_REAL', &
                                task_num, tag, 'GRID', ierr)
        end do
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Receive data on non-root tasks
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    if ( cpl_myproc /= grid_root_task ) then
        allocate(work_space(lni*lnj))
        work_space(:) = 0
        call RPN_COMM_recv(work_space(1:lni*lnj), lni*lnj, 'MPI_REAL', &
                            grid_root_task, tag, 'GRID', stat, ierr)
        k = 0
        do j = 1, lnj
            do i = 1, lni
                k = k + 1
                lcl_fld(i,j) = work_space(k)
            end do
        end do
    end if

    !~~~~~~~~~
    ! Cleanup
    !~~~~~~~~~
    deallocate(work_space)
  end subroutine scatter_grid_fld_no_rma

  subroutine scatter_grid_fld(lcl_fld, grid_fld, ierr)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Assuming the temp storage space holds a grid field
    !   scatter it into local fields for every mpi process
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    use mpi
    implicit none

    ! INPUT
    real, allocatable, dimension(:,:), intent(in) :: grid_fld   ! for the full grid (only allocated on the main task for each grid)
    ! OUTPUTS
    real, dimension(lni, lnj), intent(out) :: lcl_fld ! within mpi-rank
    integer                                :: ierr

    ! LOCAL
    integer :: i, j
    integer :: proc_num, task_num
    integer :: buffer_size, rma_window_index
    real, dimension(lni_max*lnj_max) :: work_space

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Synchronize processes to begin RMA exposure epoch
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call MPI_Win_Fence(0, cpl_window, ierr)

    if ( cpl_myproc == 0 ) then

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate local field on root grid tasks
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do j = 1, lnj
            do i = 1, lni
                lcl_fld(i,j) = grid_fld(i,j)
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
            do j = glb_i0_j0(2, proc_num), glb_i0_j0(4, proc_num)
                do i = glb_i0_j0(1, proc_num), glb_i0_j0(3, proc_num)
                    buffer_size = buffer_size + 1
                    work_space(buffer_size) = grid_fld(i,j)
                end do
            end do

            ! place in RMA window for target process
            call MPI_put(work_space(1:buffer_size), buffer_size, MPI_REAL, task_num, &
                         0_mpi_address_kind, buffer_size, MPI_REAL, cpl_window, ierr)
        end do
    end if

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! End RMA exposure epoch, synchronizing across tasks
    !   before accessing the local field data
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    call MPI_Win_Fence(0, cpl_window, ierr)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Receive data on non-root tasks
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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

  subroutine gather_grid_fld(grd_fld, lcl_fld, ierr)
   implicit none

   integer,                           intent(out) :: ierr
   real(kind=REAL64), allocatable, dimension(:,:), intent(out) :: grd_fld
   real(kind=REAL64), dimension(lni, lnj),         intent(in)  :: lcl_fld

   real(kind=REAL64), allocatable, dimension(:) :: vec0 ! send buffer
   integer :: iproc
   integer :: jbuf
   integer :: stat
   integer :: tag
   integer :: ii
   integer :: jj

   tag = 210
   allocate(vec0(gni * gnj))

   if (cpl_myproc == 0) then ! we're on a grid leader process
      ! Allocate space for full grid field
      allocate(grd_fld(gni,gnj))

      ! Copy local data (LD) segment to domain field on processor 1
      do jj = 1, lnj
         do ii = 1, lni !
            grd_fld(ii, jj) = lcl_fld(ii, jj)
         end do
      end do

      ! Receive the local data (LD) segments from all other processors
      do iproc = 2, cpl_numproc
         ! determine expected buffer size
         jbuf = (glb_i0_j0(4, iproc) - glb_i0_j0(2, iproc) + 1) * &
                (glb_i0_j0(3, iproc) - glb_i0_j0(1, iproc) + 1)

         call RPN_COMM_recv(vec0, jbuf, 'MPI_DOUBLE_PRECISION', iproc - 1, tag, 'GRID', stat, ierr)
         jbuf = 0
         do jj = glb_i0_j0(2, iproc), glb_i0_j0(4, iproc)
            do ii = glb_i0_j0(1, iproc), glb_i0_j0(3, iproc)
               jbuf = jbuf + 1
               grd_fld(ii, jj) = vec0(jbuf)
            end do
         end do
      end do

   else

      ! Send local data (LD) segment to processor 1
      jbuf = 0
      do jj = 1, lnj
         do ii = 1, lni
            jbuf = jbuf + 1
            vec0(jbuf) = lcl_fld(ii, jj)
         end do
      end do
      call RPN_COMM_send(vec0, jbuf, 'MPI_DOUBLE_PRECISION', 0, tag, 'GRID', ierr)

   end if
   deallocate(vec0)

   return
  end subroutine gather_grid_fld

  subroutine get_grid_mask(grid_mask)
   use rmn_gmm

   implicit none

   real(kind=REAL64), dimension(lni, lnj), intent(out) :: grid_mask

   real(kind=REAL64), dimension(:, :), pointer :: grd_fld
   type(gmm_metadata) :: pmeta
   integer :: ier
   integer :: l_maxx, l_maxy

   l_maxx = l_minx + lni - 1
   l_maxy = l_miny + lnj - 1
   nullify(grd_fld)
   ier = gmm_get('GRDMASK', grd_fld, pmeta)
   if (associated(grd_fld)) then
      grid_mask(1:lni, 1:lnj) = grd_fld(l_minx:l_maxx, l_miny:l_maxy)
   else
      ier = -1
      write(*, *) 'ERROR: missing GMM var=> GRDMASK'
      call xit('GET_GRID_MASK', -1)
   end if
   nullify(grd_fld)

   return
  end subroutine get_grid_mask

  subroutine rotate_wind()
   use rmn_gmm
   use tdpack_const, only: pi
   use cpl_gem_vars, only: ind_ufsi, ind_ufso, ind_vfsi, ind_vfso, cpl_send_vars

   implicit none

   real, dimension(:, :), pointer :: uu, vv, grd_fld
   real, dimension(lni, lnj) :: lond, latd
   real, dimension(lni, lnj) :: xlongf, xlatgf
   real, dimension(3, lni, lnj) :: xyz, uvcart
   type(gmm_metadata) :: pmeta
   integer :: ier
   integer :: l_maxx, l_maxy
   real, parameter :: rad2deg = 180.0 / pi

   l_maxx = l_minx + lni - 1
   l_maxy = l_miny + lnj - 1
   nullify(grd_fld)
   ier = gmm_get('DLAT', grd_fld, pmeta)
   if (associated(grd_fld)) then
      latd(1:lni, 1:lnj) = grd_fld(l_minx:l_maxx, l_miny:l_maxy) * rad2deg
   else
      ier = -1
      write(*, *) 'ERROR: missing GMM var=> DLAT'
      call xit('ROTATE_WIND', -1)
   end if
   nullify(grd_fld)
   ier = gmm_get('DLON', grd_fld, pmeta)
   if (associated(grd_fld)) then
      lond(1:lni, 1:lnj) = (grd_fld(l_minx:l_maxx, l_miny:l_maxy) * rad2deg)
   else
      ier = -1
      write(*, *) 'ERROR: missing GMM var=> DLON'
      call xit('ROTATE_WIND', -2)
   end if

   call ez_gfxyfll(lond, latd, xlongf, xlatgf, &
                   lni*lnj, xlat1, xlon1, xlat2, xlon2)

   uu => cpl_send_vars(1:lni, 1:lnj, ind_ufsi)
   vv => cpl_send_vars(1:lni, 1:lnj, ind_vfsi)
   call ez_vrotf2(uu, vv, lond, latd, xlongf, xlatgf, &
                  rot_matrix, xyz, uvcart, lni, lnj)

   uu => cpl_send_vars(1:lni, 1:lnj, ind_ufso)
   vv => cpl_send_vars(1:lni, 1:lnj, ind_vfso)
   call ez_vrotf2(uu, vv, lond, latd, xlongf, xlatgf, &
                  rot_matrix, xyz, uvcart, lni, lnj)

   return
  end subroutine rotate_wind

  subroutine scale_total_fresh_water(area_mask)
   use cpl_gem_vars, only: ind_bwgi, ind_bwgk, ind_bwgl, ind_bwgo, ind_qfso, cpl_send_vars
   implicit none

   real(kind=REAL32), dimension(lni, lnj), intent(in) :: area_mask

   real, dimension(:, :), pointer :: bwgi, bwgk, bwgl, bwgo, qfso
   real, dimension(lni, lnj, im)  :: farerot
   real, dimension(lni, lnj, 1)   :: bwgrol
   real :: bwgkt, qfsot, bwgkt_loc, qfsot_loc, net_water_ratio
   integer :: ii, jj
   integer :: ierr

   nullify(bwgk, bwgi, bwgl, bwgo, qfso)
   bwgi => cpl_send_vars(1:lni, 1:lnj, ind_bwgi)
   bwgk => cpl_send_vars(1:lni, 1:lnj, ind_bwgk)
   bwgl => cpl_send_vars(1:lni, 1:lnj, ind_bwgl)
   bwgo => cpl_send_vars(1:lni, 1:lnj, ind_bwgo)
   qfso => cpl_send_vars(1:lni, 1:lnj, ind_qfso)

   bwgkt_loc = sum(bwgk(1:lni, 1:lnj) * area_mask(1:lni, 1:lnj))
   qfsot_loc = sum(qfso(1:lni, 1:lnj) * area_mask(1:lni, 1:lnj))
   ! Obtain the integral sum of each of bwgkt and qfsot over the grid
   call RPN_COMM_Allreduce(bwgkt_loc, bwgkt, 1, "MPI_REAL", "MPI_SUM", "MULTIGRID", ierr)
   call RPN_COMM_Allreduce(qfsot_loc, qfsot, 1, "MPI_REAL", "MPI_SUM", "MULTIGRID", ierr)

   call cpl_bus_io("GET3D", farerot, im, ["FAREROT"], 1)
   net_water_ratio = bwgkt / qfsot
   do jj = 1, lnj
      do ii = 1, lni
         bwgo(ii, jj) = bwgo(ii, jj) - net_water_ratio * qfso(ii, jj)
         bwgrol(ii, jj, 1) = farerot(ii, jj, 1) *  bwgl(ii, jj) + &
                             farerot(ii, jj, iulak) *  bwgk(ii, jj) + &
                             farerot(ii, jj, iowat) *  bwgo(ii, jj) + &
                             farerot(ii, jj, iosic) *  bwgi(ii, jj)
      end do
   end do

   ! Save the aggregated fresh water flux back in the Physics (permanent) bus
   call cpl_bus_io("PUT2D", bwgrol, 1, ["BWGROL"], 1)

   return
  end subroutine scale_total_fresh_water

 end module cpl_gem_mod
