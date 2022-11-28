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

  ! Subprogram elements of the API
!  use cpl_nml_mod
!  use cpl_init_mod
!  use cpl_step_mod
!  use cpl_update_mod
!  use cpl_restart_mod
!  use cpl_terminate_mod

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL64,                &
                                             INT64,                 &
                                             stdin => input_unit,   &
                                             stdout => output_unit, &
                                             stderr => error_unit
    use com_cpl,     only: cpl_master, atm_master, model_communicator
    use com_cpl,     only: init_common_coupler_parameters
    use com_cpl,     only: atm_nlat, atm_nlon
    use com_cpl,     only: atm_lat, atm_lon, atm_earth_radius, atm_grid_cell_area
    use com_cpl,     only: atm_send_var, atm_n_send_var
    use com_cpl,     only: atm_recv_var, atm_n_recv_var
    use com_cpl,     only: cpl_time_string
    use com_cpl,     only: cpl_atm_freq
    use com_cpl,     only: bcastGroup
    use com_cpl,     only: atm_delt, atm_ksteps
    use com_cpl,     only: atm_forcing_from_file
    use com_cpl,     only: cpl_initialize_events
    use com_cpl,     only: send_data_rec, recv_data_rec
    use com_cpl,     only: err_exit
    use phys_consts, only: earths_radius => rayon
    use phys_consts, only: pi
    use phy_options, only: delt
    use cpl_gem,     only: cpl_init_uniform_grid_coords
    use cpl_gem,     only: define_atm_send_list, define_atm_recv_list
    use cpl_gem,     only: cpl_send_fields, cpl_recv_fields
    use cpl_gem,     only: agcm_options ! GET THIS FROM agcm_config_mod ONCE BROUGHT INTO THIS VERSION

    implicit none

    !@authors Seinen, Clint
    !@revision

    !@objective
    ! Fill the external interface (API) for the coupler package

    ! Allow access to the full API
    public

    ! Externally-accessible constants and variables
    integer, parameter :: CPL_COMPATIBILITY_LVL = 2 ! CSS: not sure what this is for

    ! TEMPORARY FRACTIONAL LAND MASK
    real(REAL64), allocatable, dimension(:)   :: temp_frac_land_mask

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

      integer function cpl_init (F_path_S, F_print_L, F_unout, F_dateo, F_dt, &
                                 F_glb_ni, F_glb_nj, F_lcl_ni, F_lcl_nj     , &
                                 F_i0, F_j0, F_in, F_jn, F_nk               , &
                                 F_z0mtype, F_z0ttype, F_z0lat)

            !===================================
            !> @author
            !> Clint Seinen
            !
            !> Initialize coupling
            !
            !! Note: the agcm communicator is initialiazed in RPN_COMM libraries,
            !!          and a call to the coupler's 'define_group' exists there
            !!
            !===================================

            implicit none
!!!#include <arch_specific.hf>

            ! INPUTS
            character(len=*), intent(in) :: F_path_S,F_z0mtype,F_z0ttype
            logical, intent(in)          :: F_print_L
            integer, intent(in)          :: F_dateo, F_unout                , &
                                         F_glb_ni,F_glb_nj,F_lcl_ni,F_lcl_nj, &
                                         F_i0, F_j0, F_in, F_jn, F_nk
            real   , intent(in)          :: F_dt,F_z0LAT(:)

            ! LOCAL
            integer :: myrank, ierror, i, j, indx

            cpl_init= 0
            call MPI_COMM_RANK(model_communicator, myrank, ierror)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! load common coupelr namelist params
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call init_common_coupler_parameters()

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Set ATM specific coupling variables
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Many of these were set in coupler_atm_init, for the spectral model.
            !   Currently, we leave the following empty
            !       atm_kstart
            !       atm_kount
            !       atm_kfinal
            !   As there is no equivalent in GEM (at the moment)
            atm_earth_radius = earths_radius
            atm_nlon = 360  ! hard coded for now
            atm_nlat = 180  ! hard coded for now
            atm_delt = nint(delt,8)
            atm_ksteps = 12 ! how many time steps between exchanges with the coupler

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! initialize grid information
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !   As of now ASSUME A UNIFORM lat/lon GRID
            call cpl_init_uniform_grid_coords(  number_of_longitudes = atm_nlon,    &
                                                number_of_latitudes = atm_nlat,     &
                                                latitudes = atm_lat,                &
                                                longitudes = atm_lon,               &
                                                cell_areas = atm_grid_cell_area,    &
                                                pi = real(pi, REAL64),              &
                                                earths_radius = atm_earth_radius) 

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! TEMPORARY: set AGCM config options
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !   Once we update the canam code such that it contains the update
            !   that erradicates cppkeys and uses agcm_config_mod, this will no longer
            !   be necessary. For now we also assume piControl params
            agcm_options%agcm_river_routing = .true.
            agcm_options%biogeochem = .true.

            !~~~~~~~~~~~~~~~~~~~~~~~
            ! Define transfer lists
            !~~~~~~~~~~~~~~~~~~~~~~~
            ! TODO: how should the send list be handled for AMIP runs (where we send nothing)
            call define_atm_send_list(n_vars = atm_n_send_var, send_list = atm_send_var, &
                                        agcm_config_options = agcm_options)
            call define_atm_recv_list(n_vars = atm_n_recv_var, recv_list = atm_recv_var, &
                                        agcm_config_options = agcm_options,              &
                                        from_file = atm_forcing_from_file)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Initialize the events list
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call cpl_initialize_events()

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Transfer fractional land mask to coupler
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! HERE WE CREATE BS FRACTIONAL LAND MASK ARRAYS - once we have the real one, we will send that
            allocate(temp_frac_land_mask(atm_nlon*atm_nlat))
            temp_frac_land_mask = 0
            do i = 1,atm_nlon
                do j = 1,atm_nlat
                    indx = atm_nlon*(j-1) + i
                    if ( i == j ) then
                        temp_frac_land_mask(indx) = 1
                    end if
                end do
            end do
            if ( myrank == atm_master ) then
                call send_data_rec(rdata=temp_frac_land_mask, dest=cpl_master, rec_name="FLND_atm", dbg=1)
            endif

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Receive intialized time information from the coupler
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call bcastGroup(cpl_time_string, cpl_master, model_communicator)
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
            real :: time_elapsed_after_previous_step, coupling_freq
            logical :: send_fields, receive_fields

            !~~~~~~~~~~~~~~~~~~~
            ! Initialize values
            !~~~~~~~~~~~~~~~~~~~
            ! For most calls we won't be communicating, sos tart by assuming we aren't doing any communication
            send_fields    = .false.
            receive_fields = .false.
            coupling_freq  = cpl_atm_freq
            call MPI_COMM_RANK ( model_communicator, myrank, ierror )

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Determine if we are coupling
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( F_stepcount == 0 ) then
                ! we will be receiving files from the restarted coupler. No
                !   need to send fields at the first time step.
                receive_fields = .true.
            else
                time_elapsed_after_previous_step = F_stepcount * delt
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
            if ( (send_fields) .and. (myrank == atm_master) ) then
                call cpl_send_fields()
            endif
            if ( (receive_fields) .and. (myrank == atm_master) ) then
                call cpl_recv_fields()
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
!!!#include <arch_specific.hf>
          logical, intent(in) :: F_pcomm_L
          integer :: myrank, ierror

          ! Before shutting down the coupler, send the final physics fields to it so it can
          !     store them in the restart.
          ! NOTE: this should be done in cpl_restart, but as of now, it doesn't seem like 'cpl_restart' get called.
          !     because it doesn't seem phy_restart is called.
          call MPI_COMM_RANK ( model_communicator, myrank, ierror )
          if ( myrank == atm_master ) then
              call cpl_send_fields()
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
