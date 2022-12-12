!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_step_mod
 use cpl_mod, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                    gni => cpl_phy_gni, gnj => cpl_phy_gnj, &
                    cpl_lcl_i0, cpl_lcl_j0, glb_i0_j0, cpl_numproc, &
                    cpl_myproc, cpl_ptopo_color, cpl_debug_L, Grd_yinyang_L
 use, intrinsic :: iso_fortran_env, only: INT64, REAL64, REAL32, &
                                          stdout => output_unit, stderr => error_unit

 public  :: cpl_step
 private :: priv_send_field
 private :: priv_recv_field
 contains

 subroutine cpl_step(kount, lctl_step)

  use cpl_mod,          only: cpl_init_vars, cpl_send_vars, cpl_recv_vars, &
                              cpl_send_xch_names, cpl_recv_xch_names,      &
                              cpl_send_nvars, cpl_recv_nvars, cpl_init_l,  &
                              ind_flku, ind_flnd
  use com_cpl,          only: recv_data_rec, send_data_rec, cpl_master
  use rpn_comm_itf_mod
  implicit none

  integer, intent(in) :: kount, lctl_step
!
! Local variables
!
  real(kind=REAL64), dimension(gni, gnj) :: cell_area
  real(kind=REAL64), dimension(gni, gnj) :: lon_coord
  real(kind=REAL64), dimension(gni, gnj) :: lat_coord

  real, dimension(lni, lnj) :: fld
  character(len=16) :: cpl_name
  integer :: ivar
  integer :: ier

   if (.not. cpl_init_l) then
      call cpl_bus_io("I")
      fld(:, :) = cpl_init_vars(:, :, ind_flnd) + cpl_init_vars(:, :, ind_flku)
      cpl_name = "FLND_atm"
      call priv_send_field(fld, cpl_name, kount, ier)

      if (cpl_myproc == 0) call get_grid_params(lon_coord, lat_coord, cell_area)

      cpl_init_l = .true.
   end if

   if (lctl_step == 0) return
!
   do ivar = 1, cpl_recv_nvars
      cpl_name = trim(cpl_recv_xch_names(ivar)) // '_atm'
      call priv_send_field(fld, cpl_name, kount, ier)
      cpl_send_vars(1:lni, 1:lnj, ivar) = fld(1:lni, 1:lnj)
   end do
!
!*  call cpl_bus_io("W")
!
!  Retrieve the coupling fields from the PHYS. buses
   call cpl_bus_io("R")

!  Perform global gather of needed Physics fields
   do ivar = 1, cpl_send_nvars
      cpl_name = trim(cpl_send_xch_names(ivar)) // '_atm'
      fld(1:lni, 1:lnj) = cpl_send_vars(1:lni, 1:lnj, ivar)

      call priv_send_field(fld, cpl_name, kount, ier)
   end do

   return
  end subroutine cpl_step

  subroutine priv_send_field(lcl_fld, cpl_name, kount, ierr)
   implicit none

   integer, intent(in)  :: kount
   integer, intent(out) :: ierr
   character(len=16),         intent(in) :: cpl_name
   real, dimension(lni, lnj), intent(in) :: lcl_fld

   real(kind=REAL64), dimension(gni, gnj) :: cpl_xchg
   real, allocatable, dimension(:, :, :)  :: cpl_var_grd
   real, allocatable, dimension(:, :) :: cpl_var_glb
   real, allocatable, dimension(:)    :: vec0
   real, allocatable, dimension(:, :) :: vec1
   real, allocatable, dimension(:, :) :: vec2
   integer(kind = INT64), dimension(8) :: ibuf
   integer :: iproc
   integer :: jbuf
   integer :: stat
   integer :: tag
   integer :: ii, ii1
   integer :: jj, jj1

   tag = 210
   allocate(vec0(gni * gnj))
   if (cpl_myproc == 0) then
      allocate(cpl_var_grd(gni, gnj, 1))

!     Copy local data (LD) segment to domain field on processor 1
      do jj = 1, lnj
         jj1 = jj + cpl_lcl_j0 - 1
         do ii = 1, lni !
            ii1 = ii + cpl_lcl_i0 - 1
            cpl_var_grd(ii1, jj1, 1) = lcl_fld(ii, jj)
         end do
      end do

!     Receive the local data (LD) segments from all other processors

      do iproc = 1, cpl_numproc-1
         call RPN_COMM_recv(jbuf, 5, 'MPI_INTEGER', iproc, tag, 'GRID', stat, ierr)
         if (jbuf > 0) then
            call RPN_COMM_recv(vec0, jbuf, 'MPI_REAL', iproc, tag, 'GRID', stat, ierr)
            jbuf = 0
            do jj = glb_i0_j0(2, iproc+1), glb_i0_j0(4, iproc+1)
               do ii = glb_i0_j0(1, iproc+1), glb_i0_j0(3, iproc+1)
                  jbuf = jbuf + 1
                  cpl_var_grd(ii, jj, 1) = vec0(jbuf)
               end do
            end do
         end if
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
      call RPN_COMM_send(jbuf, 5, 'MPI_INTEGER', 0, tag, 'GRID', ierr)
      if (jbuf > 0) &
         call RPN_COMM_send(vec0, jbuf, 'MPI_REAL', 0, tag, 'GRID', ierr)

   end if
   deallocate(vec0)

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
         call RPN_COMM_recv(vec2(1,2), gni * gnj, 'MPI_REAL', 1, tag, 'GRIDPEERS', stat, ierr)
         cpl_var_glb(:, :) = reshape(vec2, [gni, gnj*2])

         ! Send the global data to the coupler
    !*    cpl_xchg = real(cpl_var_glb, REAL64)
    !*    call send_data_rec(r_data = cpl_xchg, dest = cpl_master, rec_name = trim(cpl_name))
         if (cpl_debug_L) &
            write(stdout, *) "Sending coupler field ", trim(cpl_name), " at ", kount !trim(cpl_time_string)
      else
         vec1 = reshape(cpl_var_glb(:, :), [gni * gnj, 1])
         call RPN_COMM_send(vec1, gni*gnj, 'MPI_REAL', 0, tag, 'GRIDPEERS', ierr)

      end if
      deallocate(vec1, vec2)
      deallocate(cpl_var_glb)

   else
      ierr = 0
   end if

   return
  end subroutine priv_send_field

  subroutine priv_recv_field(lcl_fld, cpl_name, kount, ierr)
   implicit none

   integer, intent(in)  :: kount
   integer, intent(out) :: ierr
   character(len=16),         intent(in)  :: cpl_name
   real, dimension(lni, lnj), intent(out) :: lcl_fld

   real(kind=REAL64), dimension(gni, gnj) :: cpl_xchg
   real, allocatable, dimension(:, :) :: cpl_var_grd
   real, allocatable, dimension(:, :) :: cpl_var_glb
   real, allocatable, dimension(:)    :: vec1
   real, allocatable, dimension(:, :) :: vec2
   integer(kind = INT64), dimension(8) :: ibuf
   integer :: iproc
   integer :: jbuf
   integer :: stat
   integer :: tag
   integer :: ii, ii1
   integer :: jj, jj1

   ! Receive the global data ('cpl_var_glb') from the coupler for each of the recv_fields
   ! on the master PE of the Yin grid; and split it into the respective Yin and Yang grids
   tag = 401
   if (cpl_myproc == 0) then
      allocate(vec1(gni * gnj), vec2(gni * gnj, 2))
      allocate(cpl_var_glb(gni, gnj*2))
      allocate(cpl_var_grd(gni, gnj))
      if (cpl_ptopo_color == 0) then
!*         call recv_data_rec(r_data = cpl_xchg, ibuf = ibuf, origin = cpl_master, &
!*                            rec_name = cpl_name)
!*         cpl_var_glb = real(cpl_xchg, REAL32)
         cpl_var_glb = 0.0  !!! TEMP: To be removed !!!
         if (cpl_debug_L) &
            write(stdout, *) "Receiving coupler field ", trim(cpl_name), " at ", kount !trim(cpl_time_string)

         ! Send data from Yin (couleur 0) to Yang (couleur 1)
         ! reshape must have equal elements in src and destination
         vec2 = reshape(cpl_var_glb(:, :), [gni * gnj, 2])
         call RPN_COMM_send(vec2(:, 2), gni * gnj, 'MPI_REAL', 1, tag, 'GRIDPEERS', ierr)
         cpl_var_grd(1:gni, 1:gnj) = cpl_var_glb(1:gni, 1:gnj)
      else
         call RPN_COMM_recv(vec1, gni*gnj, 'MPI_REAL', 0, tag, 'GRIDPEERS', stat, ierr)
         cpl_var_grd(1:gni, 1:gnj) = reshape(vec1, [gni, gnj])
      end if
      deallocate(vec1, vec2)
      deallocate(cpl_var_glb)
!
   else
      allocate(cpl_var_grd(1, 1))
   end if

   ! Distribute the data on the domain to each PE tile
   tag = 210
   allocate(vec1(gni * gnj))
   if (cpl_myproc == 0) then

!     Copy local data (LD) segment to domain field on processor 1
      do jj = 1, lnj
         jj1 = jj + cpl_lcl_j0 - 1
         do ii = 1, lni
            ii1 = ii + cpl_lcl_i0 - 1
            lcl_fld(ii, jj) = cpl_var_grd(ii1, jj1)
         end do
      end do

!     Send local data (LD) segments from the root processor on the domain

      do iproc = 1, cpl_numproc-1
         jbuf = 0
         do jj = glb_i0_j0(2, iproc+1), glb_i0_j0(4, iproc+1)
            do ii = glb_i0_j0(1, iproc+1), glb_i0_j0(3, iproc+1)
               jbuf = jbuf + 1
               vec1(jbuf) = cpl_var_grd(ii, jj)
            end do
         end do
         call RPN_COMM_send(jbuf, 5, 'MPI_INTEGER', iproc, tag, 'GRID', ierr)
         if (jbuf > 0) &
            call RPN_COMM_send(vec1, jbuf, 'MPI_REAL', iproc, tag, 'GRID', ierr)
      end do
      deallocate(cpl_var_grd)

   else

!    Receive the local data (LD) segment from processor 1

      call RPN_COMM_recv(jbuf, 5, 'MPI_INTEGER', 0, tag, 'GRID', stat, ierr)
      if (jbuf > 0) then
         call RPN_COMM_recv(vec1, jbuf, 'MPI_REAL', 0, tag, 'GRID', stat, ierr)
         jbuf = 0
         do jj = 1, lnj
            do ii = 1, lni
               jbuf = jbuf + 1
               lcl_fld(ii, jj) = vec1(jbuf)
            end do
         end do
      end if

   end if
   deallocate(vec1)

   return
  end subroutine priv_recv_field

 end module cpl_step_mod
