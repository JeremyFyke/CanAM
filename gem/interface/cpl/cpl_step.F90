!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_step_mod

 contains

 subroutine cpl_step(kount, lctl_step)

  use cpl_mod,          only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, cpl_myproc, &
                              gni => cpl_phy_gni, gnj => cpl_phy_gnj, cpl_init_l, &
                              cpl_init_vars, cpl_send_vars, cpl_recv_vars,        &
                              cpl_send_xch_names, cpl_recv_xch_names,             &
                              cpl_send_nvars, cpl_recv_nvars, cpl_ptopo_color,    &
                              ind_dlat, ind_dlon, ind_dxdy, ind_flku, ind_flnd,   &
                              cpl_numproc, glb_i0_j0, cpl_lcl_max_dim, cpl_window, cpl_recv
  use com_cpl,          only: recv_data_rec, send_data_rec, cpl_master
  use rpn_comm_itf_mod
  use tdpack_const,     only: pi_8
  use, intrinsic :: iso_fortran_env, only: INT64, REAL64, REAL32, &
                                           stdout => output_unit, stderr => error_unit
  implicit none

  integer, intent(in) :: kount, lctl_step
!
! Local variables
!
  real(kind=8), dimension(lni * lnj) :: flndpak8
  real(kind=8), dimension(lni * lnj) :: cell_area
  real(kind=8), dimension(lni) :: lon_coord
  real(kind=8), dimension(lnj) :: lat_coord
  real(kind=8), dimension(lnj) :: gauss_wgt
  real(kind=8), parameter :: earth_radius = 6.37122e6

  character(len=16) :: cpl_name
  real,         dimension(lni, lnj) :: fld
  real(REAL64), dimension(gni, gnj) :: cpl_xchg
  real, allocatable, dimension(:, :, :) :: cpl_var_grd
  real, allocatable, dimension(:, :) :: cpl_var_glb
  real, allocatable, dimension(:, :) :: vec1
  real, allocatable, dimension(:, :) :: vec2
  real, pointer, dimension(:, :, :)  :: vec3
  integer(kind = INT64), dimension(8) :: ibuf
  integer :: ivar
  integer :: ier
  integer :: ii
  integer :: jj
  integer :: ij
  integer :: stat
  integer :: tag
  integer :: i_pe
  integer :: i0
  integer :: j0
  integer :: ied
  integer :: jed
  integer :: lcl_len
  integer :: recv_datatype
  integer :: target_disp
  integer :: target_rank

  if (.not. cpl_init_l) then
     call cpl_bus_io("I")
     flndpak8 = 0.0d0
     ij = 0
     do jj = 1 ,lnj
        do ii = 1, lni
           ij = ij + 1
           flndpak8(ij) = dble(cpl_init_vars(ii, jj, ind_flnd) + &
                               cpl_init_vars(ii, jj, ind_flku))
           cell_area(ij) = dble(cpl_init_vars(ii, jj, ind_dxdy))
           lon_coord(ii) = dble(cpl_init_vars(ii, 1, ind_dlon))
           lat_coord(jj) = dble(cpl_init_vars(1, jj, ind_dlat))
       end do
     end do

     !--- define agcm coordinates and grid cell area for use in the coupler
!     call coupler_atm_coords(lon_coord, lat_coord, gauss_wgt, cell_area, &
!                             int(cpl_drv_lni, kind=8), int(cpl_drv_lnjnlat,kind=8), &
!                             pi_8, earth_radius)

     cpl_init_l = .true.
  end if

  if (lctl_step == 0) return
!
  recv_datatype = rpn_comm_datyp("MPI_REAL")
  do ivar = 1, cpl_recv_nvars
      ! Receive the global data ('cpl_var_glb') from the coupler for each of the recv_fields
      ! on the master PE of the Yin grid; and split it into the respective Yin and Yang grids
     tag = 401
     if (cpl_myproc == 0) then
        allocate(vec1(gni * gnj, 1), vec2(gni * gnj, 2))
        allocate(cpl_var_glb(gni, gnj*2))
        allocate(cpl_var_grd(gni, gnj, 1))
        if (cpl_ptopo_color == 0) then
           cpl_name = trim(cpl_recv_xch_names(ivar)) // '_atm'
!*           call recv_data_rec(r_data = cpl_xchg, ibuf = ibuf, origin = cpl_master, &
!*                              rec_name = cpl_name)
!*           cpl_var_glb = real(cpl_xchg, REAL32)
           cpl_var_glb = 0.0  !!! TEMP: To be removed !!!
           write(stdout, *) "Receiving coupler field ", trim(cpl_name), " at ", kount !trim(cpl_time_string)

        ! Send data from Yin (couleur 0) to Yang (couleur 1)
        ! reshape must have equal elements in src and destination
           vec2 = reshape(cpl_var_glb(:, :), [gni * gnj, 2])
           call RPN_COMM_send(vec2(:,2), gni * gnj, 'MPI_REAL', 1, tag, 'GRIDPEERS', ier)
           cpl_var_grd(1:gni, 1:gnj, 1) = cpl_var_glb(1:gni, 1:gnj)
        else
           call RPN_COMM_recv(vec1, gni*gnj, 'MPI_REAL', 0, tag, 'GRIDPEERS', stat, ier)
           cpl_var_grd(1:gni, 1:gnj, 1) = reshape(vec1, [gni, gnj])
        end if
        deallocate(vec1, vec2)
        deallocate(cpl_var_glb)
!
     else
        allocate(cpl_var_grd(1, 1, 1))
     end if

        ! Distribute the data on the grid to each PE tile
!      vec3(1:gni, 1:gnj, 1:1) => cpl_recv_vars(1:gni, 1:gnj, ivar:ivar)
!      call RPN_COMM_dist(cpl_var_grd, 1, gni, 1, gnj, gni, gnj, 1, 0, 0, 1, &
!                         vec3, 1, lni, 1, lnj, 0, 0, .false., .false., ier)
      if (cpl_myproc == 0) &
         allocate(vec1(cpl_lcl_max_dim, cpl_myproc))

      call MPI_Win_Fence(0, cpl_window, ier)
      if (cpl_myproc == 0) then
         do i_pe = 1, cpl_numproc
            i0  = glb_i0_j0(1, i_pe)
            j0  = glb_i0_j0(2, i_pe)
            ied = glb_i0_j0(3, i_pe)
            jed = glb_i0_j0(4, i_pe)
            lcl_len = 0
            do jj = j0, jed
               do ii = i0, ied
                  lcl_len = lcl_len + 1
                  vec1(lcl_len, i_pe) = cpl_var_grd(ii, jj, 1)
               end do
            end do
            target_disp = 0 !(ied - i0 + 1) * (jed - j0 + 1)
            target_rank = i_pe - 1
            call MPI_put(vec1(1, i_pe), lcl_len, recv_datatype, target_rank, &
                         target_disp, lcl_len, recv_datatype, cpl_window, ier)
         end do
      end if
      call MPI_Win_Fence(0, cpl_window, ier)
      if (cpl_myproc == 0) deallocate(vec1)

      ij = 0
      do jj = 1 ,lnj
         do ii = 1, lni
            ij = ij + 1
            cpl_recv_vars(ii, jj, ivar) = cpl_recv(ij)
         end do
      end do
     deallocate(cpl_var_grd)
  end do
!
!*    call cpl_bus_io("W")
!
! Retrieve the coupling fields from the PHYS. buses
  call cpl_bus_io("R")

! Perform global gather of needed Physics fields
  do ivar = 1, cpl_send_nvars
     cpl_name = trim(cpl_send_xch_names(ivar)) // '_atm'
     fld(1:lni, 1:lnj) = cpl_send_vars(1:lni, 1:lnj, ivar)

     if (cpl_myproc == 0) then
        allocate(cpl_var_grd(gni, gnj, 1))
     else
        allocate(cpl_var_grd(1, 1, 1))
     end if
     call RPN_COMM_coll(cpl_var_grd, 1, gni, 1, gnj, gni, gnj, 1, &
                        0, 0, 1, fld, 1, lni, 1, lnj, 0, 0, ier)
     if (ier /= 0)  then
        write(stderr, *) 'cpl_step global gather: RPN_COMM_coll error'
        ier = -1
        exit
     end if

     if (cpl_myproc == 0) then
        allocate(cpl_var_glb(gni, gnj*2))
        cpl_var_glb(1:gni, 1:gnj) = cpl_var_grd(1:gni, 1:gnj, 1)
        deallocate(cpl_var_grd)

        allocate(vec1(gni * gnj, 1), vec2(gni * gnj, 2))

        ! Merge from Yang (couleur 1) to Yin (couleur 0)
        ! reshape must have equal elements in src and destination
        tag = 401

        if (cpl_ptopo_color == 0) then
           vec2 = reshape(cpl_var_glb(:, :), [gni * gnj, 2])
           call RPN_COMM_recv(vec2(1,2), gni * gnj, 'MPI_REAL', 1, tag, 'GRIDPEERS', stat, ier)
           cpl_var_glb(:, :) = reshape(vec2, [gni, gnj*2])

           ! Send the global data to the coupler
       !*    cpl_xchg = real(cpl_var_glb, REAL64)
       !*    call send_data_rec(r_data = cpl_xchg, dest = cpl_master, rec_name = trim(cpl_name))
           write(stdout, *) "Sending coupler field ", trim(cpl_name), " at ", kount !trim(cpl_time_string)
        else
           vec1 = reshape(cpl_var_glb(:, :), [gni * gnj, 1])
           call RPN_COMM_send(vec1, gni*gnj, 'MPI_REAL', 0, tag, 'GRIDPEERS', ier)

        end if
        deallocate(vec1, vec2)
        deallocate(cpl_var_glb)
     else
        deallocate(cpl_var_grd)
     end if

  end do

  return
 end subroutine cpl_step

 end module cpl_step_mod
