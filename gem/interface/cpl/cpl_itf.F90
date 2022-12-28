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
    use com_cpl,     only: atm_master
    use cancpl_gem,  only: cpl_cancpl_init
    use cpl_gem_mod, only: cpl_init_grid_params
    !use cpl_gem_mod, only: cpl_send_fields, cpl_recv_fields
    use cancpl_gem, only: cpl_cancpl_send_fields, cpl_cancpl_recv_fields

    implicit none

    !@authors Seinen, Clint
    !@revision

    !@objective
    ! Fill the external interface (API) for the coupler package

    ! Allow access to the full API
    public

    ! Externally-accessible constants and variables
    integer, parameter :: CPL_COMPATIBILITY_LVL = 2

    real(kind = REAL32) :: coupling_freq = 3*3600   ! seconds (currently hard coded for 3 hours)
    real(kind = REAL32) :: gem_step
    integer :: model_communicator                   ! communicator that will encapsulate the entire model comm world (ocn, cpl, agm)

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

      integer function cpl_init (F_path_S, F_print_L, F_unout, F_dateo, F_dt,       &
                                    F_ni, F_nj, F_phy_gni, F_phy_gnj, F_nk,         &
                                    F_phy_i0, F_phy_j0, F_isbeg, F_ntrac, F_im,     &
                                    F_iosic, F_iowat, itrac_co2, F_earths_radius,   &
                                    F_biogeochem_l, F_river_routing_l)

            !===================================
            !> @author
            !> Clint Seinen and Deji Akingunola
            !
            !> Initialize coupling
            !
            !===================================
            use cpl_gem_vars, only: cpl_send_nvars, cpl_recv_nvars, &
                                    cpl_send_xch_names, cpl_recv_xch_names, cpl_myproc

            implicit none
!!!#include <arch_specific.hf>

            ! INPUTS
            character(len=*), intent(in) :: F_path_S
            logical, intent(in)          :: F_print_L
            integer, intent(in)          :: F_dateo, F_unout, F_nk, F_ni, F_nj, &
                                            F_phy_gni, F_phy_gnj, F_phy_i0, F_phy_j0, &
                                            F_ntrac, F_im, F_iosic, F_iowat, itrac_co2
            integer, intent(in)          :: F_isbeg
            logical, intent(in)          :: F_biogeochem_l, F_river_routing_l
            real   , intent(in)          :: F_dt, F_earths_radius

            ! LOCAL
            integer :: steps_between_coupling_cycles, ierr
            real(kind=REAL32), dimension(F_phy_gni  ,  F_phy_gnj   *2) :: cell_area_glb
            real(kind=REAL32), dimension(F_phy_gni  ,  F_phy_gnj   *2) :: center_lon_coord_glb
            real(kind=REAL32), dimension(F_phy_gni  ,  F_phy_gnj   *2) :: center_lat_coord_glb
            real(kind=REAL32), dimension(F_phy_gni+1, (F_phy_gnj+1)*2) :: corner_lon_coord_glb
            real(kind=REAL32), dimension(F_phy_gni+1, (F_phy_gnj+1)*2) :: corner_lat_coord_glb

            ! EXTERNAL FUNCTIONS
            ! TODO: any reason why we can't include cpl_gem_init in a module?
            integer, external :: cpl_gem_init

            !~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Intialize GEM machinery
            !~~~~~~~~~~~~~~~~~~~~~~~~~
            cpl_init = cpl_gem_init(F_path_S, F_print_L, F_unout, F_dateo, F_dt, &
                                    F_ni, F_nj, F_phy_gni, F_phy_gnj, F_nk,      &
                                    F_phy_i0, F_phy_j0,                          &
                                    F_ntrac, F_im, F_iosic, F_iowat, itrac_co2,  &
                                    F_biogeochem_l, F_river_routing_l)

            ! gather global coordinate info onto root tasks for Yin/Yang
            if (cpl_myproc == 0) then
               call cpl_init_grid_params(cell_area_glb, &
                                         center_lon_coord_glb, center_lat_coord_glb, &
                                         corner_lon_coord_glb, corner_lat_coord_glb)

                write(stdout, *) "Center Lats:", size(center_lat_coord_glb,1), "x", size(center_lat_coord_glb,2)
                write(stdout, *) "Center Lons:", size(center_lon_coord_glb,1), "x", size(center_lon_coord_glb,2)
                write(stdout, *) "Corner Lats:", size(corner_lat_coord_glb,1), "x", size(corner_lat_coord_glb,2)
                write(stdout, *) "Corner Lons:", size(corner_lon_coord_glb,1), "x", size(corner_lon_coord_glb,2)

                write(stdout, *) "Yin Center Lats:", size(center_lat_coord_glb(:,1:F_phy_gnj  ),1), "x", size(center_lat_coord_glb(:,1:F_phy_gnj  ),2)
                write(stdout, *) "Yin Center Lons:", size(center_lon_coord_glb(:,1:F_phy_gnj  ),1), "x", size(center_lon_coord_glb(:,1:F_phy_gnj  ),2)
                write(stdout, *) "Yin Corner Lats:", size(corner_lat_coord_glb(:,1:F_phy_gnj+1),1), "x", size(corner_lat_coord_glb(:,1:F_phy_gnj+1),2)
                write(stdout, *) "Yin Corner Lons:", size(corner_lon_coord_glb(:,1:F_phy_gnj+1),1), "x", size(corner_lon_coord_glb(:,1:F_phy_gnj+1),2)

                write(stdout, *) "Yang Center Lats:", size(center_lat_coord_glb(:,F_phy_gnj+1: F_phy_gnj   *2),1), "x", size(center_lat_coord_glb(:,F_phy_gnj+1: F_phy_gnj   *2),2)
                write(stdout, *) "Yang Center Lons:", size(center_lon_coord_glb(:,F_phy_gnj+1: F_phy_gnj   *2),1), "x", size(center_lon_coord_glb(:,F_phy_gnj+1: F_phy_gnj   *2),2)
                write(stdout, *) "Yang Corner Lats:", size(corner_lat_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2),1), "x", size(corner_lat_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2),2)
                write(stdout, *) "Yang Corner Lons:", size(corner_lon_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2),1), "x", size(corner_lon_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2),2)

                write(stdout, *) "YIN CENTER LATS"
                write(stdout, *) center_lat_coord_glb(:,1:F_phy_gnj  )
                write(stdout, *) "YIN CENTER LONS"
                write(stdout, *) center_lon_coord_glb(:,1:F_phy_gnj  )
                write(stdout, *) "YIN CORNER LATS"
                write(stdout, *) corner_lat_coord_glb(:,1:F_phy_gnj+1)
                write(stdout, *) "YIN CORNER LONS"
                write(stdout, *) corner_lon_coord_glb(:,1:F_phy_gnj+1)

                write(stdout, *) "YANG CENTER LATS"
                write(stdout, *) center_lat_coord_glb(:,F_phy_gnj+1: F_phy_gnj  *2)
                write(stdout, *) "YANG CENTER LONS"
                write(stdout, *) center_lon_coord_glb(:,F_phy_gnj+1: F_phy_gnj  *2)
                write(stdout, *) "YANG CORNER LATS"
                write(stdout, *) corner_lat_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2)
                write(stdout, *) "YANG CORNER LONS"
                write(stdout, *) corner_lon_coord_glb(:,F_phy_gnj+2:(F_phy_gnj+1)*2)
            end if

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Initialize CanCPL machinery
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            gem_step = F_dt
            steps_between_coupling_cycles = coupling_freq / gem_step

            call cpl_cancpl_init(number_of_longitudes = int(360, INT64), &
                                 number_of_latitudes = int(180, INT64), &
                                 earths_radius = real(F_earths_radius, REAL64), &
                                 agcm_timestep = real(F_dt, REAL64), &
                                 number_of_steps_between_coupling = int(steps_between_coupling_cycles, INT64), &
                                 with_biogeochem = F_biogeochem_l, &
                                 model_comm = model_communicator)

            call MPI_Abort(model_communicator, 999, ierr)

            return
      end function cpl_init

      subroutine cpl_step (F_stepcount, F_stepdriver)
            !==================================================
            !> @author
            !> Clint Seinen
            !
            !> Step the coupling interface
            !
            !   Check if field communication with the coupler
            !   is needed, and send/receive fields as necessary.
            !
            !   Note that GEM starts its step count at zero,
            !       which is why we use F_stepcount directly
            !       when calculating the time elapsed after
            !       the previous time step
            !===================================================

            implicit none
!!!#include <arch_specific.hf>

            ! INPUTS
            integer, intent(in) :: F_stepcount, F_stepdriver

            ! LOCAL
            integer :: myrank, ierror
            real :: time_elapsed_after_previous_step
            logical :: send_fields, receive_fields

            !~~~~~~~~~~~~~~~~~~~
            ! Initialize values
            !~~~~~~~~~~~~~~~~~~~
            ! For most calls we won't be communicating, so start by assuming we aren't doing any communication
            send_fields    = .false.
            receive_fields = .false.

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Determine if we are coupling
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( F_stepcount == 0 ) then
                ! CanCPL expects both at the first time step
                send_fields = .true.
                receive_fields = .true.
            else
                time_elapsed_after_previous_step = float(F_stepcount) * gem_step
                if ( mod(time_elapsed_after_previous_step, coupling_freq) == 0 ) then
                    ! the previous time-step was a coupling time-step. Get the updated
                    !   ocn fields from the coupler, and send our new fields
                    send_fields    = .true.
                    receive_fields = .true.
                endif
            endif

            !~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Communicate (if needed)!
            !~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( receive_fields ) then
                call cpl_cancpl_recv_fields()
            endif
            if ( send_fields ) then
                call cpl_cancpl_send_fields()
            endif
            return
      end subroutine cpl_step

      subroutine cpl_update (F_f2u, F_name_S, F_pos, F_ni, rho, u, v, vmod, cmu, cplu)
          implicit none
!!!#include <arch_specific.hf>

          character(len=*), intent(in) :: F_name_S
          integer, intent(in)          :: F_ni
          integer, dimension(2,F_ni),           intent(in)    :: F_pos
          real   , dimension  (F_ni),           intent(inout) :: F_f2u
          real   , dimension  (F_ni), optional, target,&
                                                intent(in)    :: rho, u, v, vmod
          real   , dimension  (F_ni), optional, target,&
                                                intent(inout) :: cmu
          logical, optional, intent(out) :: cplu

          cplu = .false.
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_update (stub)', F_f2u, F_name_S, F_pos, F_ni, rho, u, v, vmod, cmu
          return
      end subroutine cpl_update

      subroutine cpl_restart (F_WorR_S)
          implicit none
!!!#include <arch_specific.hf>
          character(len=*),intent(in) :: F_WorR_S
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_restart (stub)', F_WorR_S
          return
      end subroutine cpl_restart

      subroutine cpl_terminate (F_pcomm_L)
          implicit none
          logical, intent(in) :: F_pcomm_L
          integer :: myrank, ierror

          ! Before shutting down the coupler, send the final physics fields to it so it can
          !     store them in the restart.
          call MPI_COMM_RANK ( model_communicator, myrank, ierror )
          if ( myrank == atm_master ) then
              call cpl_cancpl_send_fields()
          endif
          return
      end subroutine cpl_terminate

      subroutine cpl_snapshot (F_mode)
          implicit none
!!!#include <arch_specific.hf>
          character(len=*), intent(in) :: F_mode
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_snapshot (stub)', F_mode
          return
      end subroutine cpl_snapshot

end module cpl_itf
