!-------------------------------------- LICENCE BEGIN ------------------------------------
!Environment Canada - Atmospheric Science and Technology License/Disclaimer,
!                     version 3; Last Modified: May 7, 2008.
!This is free but copyrighted software; you can use/redistribute/modify it under the terms
!of the Environment Canada - Atmospheric Science and Technology License/Disclaimer
!version 3 or (at your option) any later version that should be found at:
!http://collaboration.cmc.ec.gc.ca/science/rpn.comm/license.html
!
!This software is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
!without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!See the above mentioned License/Disclaimer for more details.
!You should have received a copy of the License/Disclaimer along with this software;
!if not, you can write to: EC-RPN COMM Group, 2121 TransCanada, suite 500, Dorval (Quebec),
!CANADA, H9P 1J3; or send e-mail to service.rpn@ec.gc.ca
!-------------------------------------- LICENCE END --------------------------------------

module cpl_itf

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL32, REAL64,        &
                                             INT64,                 &
                                             stdin => input_unit,   &
                                             stdout => output_unit, &
                                             stderr => error_unit
    use cancpl_gem,  only: cpl_cancpl_init, cpl_cancpl_finalize_init
    use cancpl_gem,  only: cpl_cancpl_send_fld, cpl_cancpl_recv_fld
    use cancpl_gem,  only: cpl_cancpl_initiate_recv, cpl_cancpl_terminate_send
    use cpl_gem_mod, only: cpl_init_grid_params, cpl_get_gem_fld, rotate_wind
    use cpl_gem_mod, only: scatter_global_fld, get_var_index
    use cpl_gem_mod, only: get_grid_mask, scale_total_fresh_water
    use cpl_gem_vars,only: cpl_window, cpl_ocn_L, cpl_phy_lni, cpl_phy_lnj
    use cpl_gem_vars,only: cpl_send_nvars, cpl_send_vars, cpl_send_xch_names, cpl_send_bus_names
    use cpl_gem_vars,only: cpl_recv_nvars, cpl_recv_vars, cpl_recv_xch_names, cpl_recv_bus_names
    use cpl_gem_vars,only: cpl_init_nvars, cpl_init_vars, cpl_init_bus_names

    implicit none

    !@authors Seinen, Clint
    !@revision

    !@objective
    ! Fill the external interface (API) for the coupler package

    ! Allow access to the full API
    public

    integer, parameter :: CPL_COMPATIBILITY_LVL = 2

    external cpl_bus_io

    integer :: cpl_step_init                                  ! First time step kount for the AGCM
    real(kind = REAL32), private :: coupling_freq             ! seconds (currently hard coded for 3 hours)
    real(kind = REAL32), private :: gem_step
    integer, private :: myrank
    integer, private :: model_communicator                    ! comm that encapsulates the entire model comm world (ocn, cpl, agcm)
    integer, private :: agcm_root_in_model_comm
    character(32), allocatable, dimension(:) :: send_sequence ! defines the order of variables to be sent to the coupler
    character(32), allocatable, dimension(:) :: recv_sequence ! defines the order of variables to be recv'd by the coupler

contains
      integer function cpl_nml (F_namelistf_S, F_unout)
          implicit none
!!!#include <arch_specific.hf>
          character(len=*), intent(in) :: F_namelistf_S
          integer, intent(in)          :: F_unout
          cpl_nml= 0
          if (F_namelistf_S == '' .and. F_unout >=0) print *,'cpl_nml (stub)',F_namelistf_S
          return
      end function cpl_nml

      integer function cpl_init (F_path_S, F_print_L, F_unout, F_dateo, F_dt,  &
                                 F_ni, F_nj, F_phy_gni, F_phy_gnj, F_nk,       &
                                 F_phy_i0, F_phy_j0, phy_lcl_gid, phy_glb_gid, &
                                 F_isbeg, F_cplocn_L, F_im, F_iulak, F_iowat, F_iosic, &
                                 F_earths_radius, F_cpl_init_mode)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !> @author
            !> Clint Seinen and Deji Akingunola
            !
            !> Initialize coupling
            !
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

            implicit none
!!!#include <arch_specific.hf>

            ! INPUTS
            character(len=*), intent(in) :: F_path_S
            logical, intent(in)          :: F_print_L
            integer, intent(in)          :: F_dateo, F_unout, F_nk, F_ni, F_nj, &
                                            F_phy_gni, F_phy_gnj, F_phy_i0, F_phy_j0
            integer, intent(in)          :: phy_lcl_gid, phy_glb_gid
            integer, intent(in)          :: F_isbeg
            integer, intent(in)          :: F_im, F_iulak, F_iowat, F_iosic
            logical, intent(in)          :: F_cplocn_L
            logical, intent(out)         :: F_cpl_init_mode
            real   , intent(in)          :: F_dt, F_earths_radius

            ! LOCAL
            integer :: steps_between_coupling_cycles, ierr
            real(kind=REAL64), dimension(F_phy_gni,    F_phy_gnj   *2) :: cell_area_glb
            real(kind=REAL64), dimension(F_phy_gni,    F_phy_gnj   *2) :: center_lon_coord_glb
            real(kind=REAL64), dimension(F_phy_gni,    F_phy_gnj   *2) :: center_lat_coord_glb
            real(kind=REAL64), dimension(F_phy_gni+1, (F_phy_gnj+1)*2) :: corner_lon_coord_glb
            real(kind=REAL64), dimension(F_phy_gni+1, (F_phy_gnj+1)*2) :: corner_lat_coord_glb

            ! EXTERNAL FUNCTIONS
            integer, external :: cpl_gem_init

            !~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Intialize GEM machinery
            !~~~~~~~~~~~~~~~~~~~~~~~~~
            cpl_init = cpl_gem_init(F_path_S, F_print_L, F_unout, F_dateo, F_dt,   &
                                    F_ni, F_nj, F_phy_gni, F_phy_gnj, F_nk,        &
                                    F_phy_i0, F_phy_j0, phy_lcl_gid, phy_glb_gid,  &
                                    F_im, F_iulak, F_iowat, F_iosic, F_cplocn_L)

            gem_step = F_dt
            coupling_freq = F_isbeg
            steps_between_coupling_cycles = coupling_freq / gem_step

            cpl_ocn_L = F_cplocn_L
            F_cpl_init_mode = .false.
            if (.not. F_cplocn_L) return

            ! gather global coordinate info onto root tasks for Yin/Yang
            call cpl_init_grid_params(phy_glb_gid,  &
                                      center_lon_coord_glb = center_lon_coord_glb, &
                                      center_lat_coord_glb = center_lat_coord_glb, &
                                      corner_lon_coord_glb = corner_lon_coord_glb, &
                                      corner_lat_coord_glb = corner_lat_coord_glb, &
                                      cell_area_glb = cell_area_glb)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Initialize CanCPL machinery
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Note that the global lon/lat arrays will only have valid data on root task
            call cpl_cancpl_init(num_lon               = F_phy_gni,               &
                                 num_lat               = F_phy_gnj,               &
                                 yinyang_center_lons   = center_lon_coord_glb,    &
                                 yinyang_center_lats   = center_lat_coord_glb,    &
                                 yinyang_corner_lons   = corner_lon_coord_glb,    &
                                 yinyang_corner_lats   = corner_lat_coord_glb,    &
                                 yinyang_cell_areas    = cell_area_glb,           &
                                 earths_radius         = F_earths_radius,         &
                                 agcm_timestep         = F_dt,                    &
                                 cpl_init_mode         = F_cpl_init_mode,         &
                                 model_comm            = model_communicator,      &
                                 agcm_root             = agcm_root_in_model_comm, &
                                 send_sequence         = send_sequence,           &
                                 recv_sequence         = recv_sequence,           &
                                 number_of_steps_between_coupling = steps_between_coupling_cycles)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Store model communicator rank
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call MPI_comm_rank(model_communicator, myrank, ierr)

            return
      end function cpl_init

      subroutine cpl_send_init_fields_to_cpl()
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !> @author
            !> Clint Seinen
            !
            !   Send (additional) initialization fields to the
            !   coupler that aren't available during the cpl_init
            !   call.
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            use cpl_gem_vars, only: ind_flkr, ind_flku, ind_flnd
            implicit none
            real(kind=REAL64), allocatable, dimension(:,:) :: global_fld
            real(kind=REAL64), dimension(cpl_phy_lni, cpl_phy_lnj) :: grid_mask
            real(kind=REAL32), dimension(cpl_phy_lni, cpl_phy_lnj) :: flno
            ! pull init fields into bus work space
            allocate(cpl_init_vars(cpl_phy_lni, cpl_phy_lnj, cpl_init_nvars))
            call cpl_bus_io("GET2D", cpl_init_vars, cpl_init_nvars, cpl_init_bus_names, &
                            cpl_init_nvars)

            ! get a global version of the FLND
            flno(:, :) = cpl_init_vars(:, :, ind_flnd) + & ! Land Fraction
                         cpl_init_vars(:, :, ind_flkr) + & ! Resolved Lake Fraction
                         cpl_init_vars(:, :, ind_flku)     ! Unresolved Lake Fraction
            call cpl_get_gem_fld(global_fld, flno)

            ! send to the coupler
            if ( myrank == agcm_root_in_model_comm ) then
                call cpl_cancpl_send_fld(global_fld, "FLND")
            end if

            ! get a global version of the grid mask (panel weights)
            call get_grid_mask(grid_mask)
            call cpl_get_gem_fld(global_fld, grid_mask)

            ! send to the coupler
            if ( myrank == agcm_root_in_model_comm ) then
                call cpl_cancpl_send_fld(global_fld, "GMSK")
            end if

            ! finalize coupler initialization
            call cpl_cancpl_finalize_init()

            ! Clean up
            if ( allocated(global_fld) ) then
                deallocate(global_fld)
            end if
            deallocate(cpl_init_vars)
      end subroutine cpl_send_init_fields_to_cpl

      subroutine cpl_send_fields_to_cpl(F_stepcount, area_mask, force_send)
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !> @author
            !> Clint Seinen
            !
            !> Send coupling fields to the coupler
            !
            !   Check if sending fields are necessary and
            !   execute sending if so.
            !
            !   NOTE: step count = 0 means we are going through
            !       and AGCM init step! No transfers necessary
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            implicit none

            ! INPUTS
            integer, intent(in) :: F_stepcount
            real(kind=REAL32), dimension(cpl_phy_lni, cpl_phy_lnj) :: area_mask
            logical, intent(in), optional :: force_send

            ! LOCAL
            integer :: i
            integer :: var_index
            real    :: time_elapsed
            logical :: send_fields
            real(kind=REAL64), allocatable, dimension(:,:) :: global_fld
            real(kind=REAL32), dimension(cpl_phy_lni, cpl_phy_lnj) :: local_fld

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Begin by assuming we aren't sending anything
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            send_fields = .false.

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Determine if we are sending anything
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( F_stepcount /= 0 ) then
                if ( present(force_send) .and. force_send ) then
                    ! ignore the step count and try to send coupling fields
                    send_fields = .true.
                else
                    time_elapsed = float(F_stepcount) * gem_step
                    if ( mod(time_elapsed, coupling_freq) == 0 ) then
                        send_fields = .true.
                    end if
                end if
            end if

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Send coupling fields if necessary
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( send_fields ) then
                allocate(cpl_send_vars(cpl_phy_lni, cpl_phy_lnj, cpl_send_nvars))
                call cpl_bus_io("GET2D", cpl_send_vars, cpl_send_nvars, cpl_send_bus_names, &
                                cpl_send_nvars)
                call rotate_wind()
                call scale_total_fresh_water(area_mask)

                do i = 1, size(send_sequence)
                    ! find index in exchange list and use it to get the local field
                    !   from the send space
                    var_index    = get_var_index(var_name = trim(send_sequence(i)), &
                                                 var_list = cpl_send_xch_names)
                    local_fld(:,:) = cpl_send_vars(:,:,var_index)
                    call cpl_get_gem_fld(global_fld, local_fld)
                    if ( myrank == agcm_root_in_model_comm ) then
                        call cpl_cancpl_send_fld(global_fld, trim(send_sequence(i)) )
                    end if
                end do
                call cpl_cancpl_terminate_send(myrank) ! tell the coupler we're done
                deallocate(cpl_send_vars)
            end if

            !~~~~~~~~~~
            ! Clean up
            !~~~~~~~~~~
            if ( allocated(global_fld) ) then
                deallocate(global_fld)
            end if
      end subroutine cpl_send_fields_to_cpl

      subroutine cpl_receive_fields_from_cpl(F_stepcount)
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !> @author
            !> Clint Seinen
            !
            !> Receive coupling fields from the coupler
            !
            !   Check if we need to receive fields from the
            !   coupler and initiate communication if necessary
            !
            !   NOTE: step count = 0 means we are going through
            !       and AGCM init step! No transfers necessary
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            implicit none

            ! INPUTS
            integer, intent(in) :: F_stepcount

            ! LOCAL
            integer :: i
            integer :: var_index
            real    :: time_elapsed
            logical :: recv_fields
            real, allocatable, dimension(:,:) :: global_fld
            real, dimension(cpl_phy_lni, cpl_phy_lnj) :: local_fld

            recv_fields = .false.

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Determine if we are sending anything
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if (F_stepcount /= 0) then
                time_elapsed = float(F_stepcount - 1) * gem_step
                if ( mod(time_elapsed, coupling_freq) == 0 ) then
                    recv_fields = .true.
                end if
            end if

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Receive main coupling fields if necessary
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( recv_fields ) then
                call cpl_cancpl_initiate_recv(myrank) ! tell the coupler we're ready
                allocate(cpl_recv_vars(cpl_phy_lni, cpl_phy_lnj, cpl_recv_nvars))
                do i = 1, size(recv_sequence)
                    if ( myrank == agcm_root_in_model_comm ) then
                        ! receive the field and put it into the temporary storage space
                        !   on the root node
                        call cpl_cancpl_recv_fld(global_fld, trim(recv_sequence(i)))
                    end if

                    ! scatter the temporary stored field across processes
                    call scatter_global_fld(global_fld, local_fld)

                    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                    ! Put the local field into the bus work space
                    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                    var_index = get_var_index(var_name = trim(recv_sequence(i)), &
                                              var_list = cpl_recv_xch_names)
                    cpl_recv_vars(:,:,var_index) = local_fld(:,:)
                end do
                ! update the bus with the new values
                call cpl_bus_io("PUT2D", cpl_recv_vars, cpl_recv_nvars, cpl_recv_bus_names, &
                                cpl_recv_nvars)
                deallocate(cpl_recv_vars)
            end if

            !~~~~~~~~~~
            ! Clean up
            !~~~~~~~~~~
            if ( allocated(global_fld) ) deallocate(global_fld)
      end subroutine cpl_receive_fields_from_cpl

      subroutine cpl_send (F_stepcount)
          !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
          ! Perform any communications necessary
          !     before calling physics, which
          !     includes sending the final initialized
          !     fields, and receiving fields from
          !     the ocean, via the coupler.
          !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
          implicit none

            ! INPUTS
          integer, intent(in) :: F_stepcount

          if (.not. cpl_ocn_L) return

          if ( F_stepcount == cpl_step_init ) then
             call cpl_send_init_fields_to_cpl()
          end if

          call cpl_receive_fields_from_cpl(F_stepcount)

          return
      end subroutine cpl_send

      subroutine cpl_update (F_stepcount)
          !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
          ! Perform any communications necessary
          !     after calling the physics, which
          !     typically includes sending the
          !     updated physics fields to the ocean,
          !     via the coupler
          !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
          use tdpack_const, only: pi, rayt
          implicit none

            ! INPUTS
          integer, intent(in) :: F_stepcount

          real(kind=REAL64), dimension(cpl_phy_lni, cpl_phy_lnj) :: grid_mask
          real(kind=REAL32), dimension(cpl_phy_lni, cpl_phy_lnj) :: grid_area
          real(kind=REAL32), dimension(cpl_phy_lni, cpl_phy_lnj) :: quad_term
          real(kind=REAL32), parameter :: earth_circ = 4.0 * pi * rayt**2

          call get_grid_mask(grid_mask)
          call cpl_bus_io("GET2D", grid_area, 1, ["DXDY"], 1)
          !Quadrature term, estimated using the information from spectral model's core18p "wl" array
          quad_term(:, :) = (grid_area(:, :) * real(grid_mask, kind=REAL32)) / earth_circ

          call global_co2_integrals(quad_term)
          if (cpl_ocn_L) call cpl_send_fields_to_cpl(F_stepcount, quad_term)

          return
      end subroutine cpl_update

      subroutine cpl_restart (F_WorR_S)
          implicit none
          character(len=*),intent(in) :: F_WorR_S
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_restart (stub)', F_WorR_S
          return
      end subroutine cpl_restart

      subroutine cpl_terminate (F_pcomm_L)
          implicit none
          logical, intent(in) :: F_pcomm_L

          integer ierr

          ! Free the coupling interface's one-sided MPI windows
          call MPI_Win_free(cpl_window, ierr)

          return
      end subroutine cpl_terminate

      subroutine cpl_snapshot (F_mode)
          implicit none
          character(len=*), intent(in) :: F_mode
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_snapshot (stub)', F_mode
          return
      end subroutine cpl_snapshot

end module cpl_itf
