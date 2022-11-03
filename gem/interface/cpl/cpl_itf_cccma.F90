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


    ! TODO: think on how best to handle protecting code like this - cpp keys?
    ! TODO: think on if we want to get constants from GEM or using the physics
    use com_cpl, only: cpl_master, atm_master, model_communicator
    use com_cpl, only: init_common_coupler_parameters
    use com_cpl, only: atm_lat, atm_lon, atm_earth_radius, atm_grid_cell_area
    use phys_consts, only: earths_radius => rayon
    use phys_consts, only: pi
    use cpl_agcm, only: cpl_init_uniform_grid_coords
    use mpi

    ! Get step information
    !     CSS: we may not need these, but it would be good for the coupler
    !          to be able to validate the step information between components
    !          However, we could just rely on the scripting to do that.
    !          Additionally, there may be a better way to get this data
    use step_options, only : Step_total, Fcst_start_S, Fcst_end_S, Step_dt

    implicit none

    !@authors Seinen, Clint
    !@revision

    !@objective
    ! Fill the external interface (API) for the coupler package

    ! Allow access to the full API
    public

    ! Externally-accessible constants and variables
    integer, parameter :: CPL_COMPATIBILITY_LVL = 1 ! CSS: not sure what this is for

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
            integer :: myrank, ierror

            cpl_init= 0

            ! TODO:
            !   Figure out what these are...
            if (F_path_S == '' .and. F_print_L .and. F_unout > 0) print *,'cpl_init (stub)', &
                 F_path_S, F_print_L, F_unout, F_dateo, F_dt, &
                 F_glb_ni, F_glb_nj, F_lcl_ni, F_lcl_nj     , &
                 F_i0, F_j0, F_in, F_jn, F_nk               , &
                 F_z0mtype, F_z0ttype, F_z0lat

            ! load common coupelr namelist params
            call init_common_coupler_parameters()

            ! initialize grid describing parameters - ASSUMING A UNIFORM GRID
            ! TODO: 
            !   - assess where these variables come from and if they are all needed
            !   - think on a better way to set these
            atm_earth_radius = earths_radius
            atm_nlon = 360
            atm_nlat = 180
            call cpl_init_uniform_grid_coords(  number_of_longitudes = atm_nlon,    &
                                                number_of_latitudes = atm_nlat,     &
                                                latitudes = atm_lat,                &
                                                longitudes = atm_lon,               &
                                                cell_areas = atm_grid_cell_area,    &
                                                pi = pi,                            &
                                                earths_radius = atm_earth_radius) 

            ! send step information to the coupler
            !   TODO: add sending of the start/stop times so the coupler can make sure
            !         things are consistent
            call MPI_COMM_RANK(model_communicator, myrank, ierror)
            if ( myrank == atm_master ) then
                call MPI_SEND(Step_total, 1, MPI_INT, cpl_master, 1, model_communicator, ierror)
                call MPI_SEND(Step_dt, 1, MPI_DOUBLE_PRECISION, cpl_master, 2, model_communicator, ierror)
            endif

            return
      end function cpl_init

      subroutine cpl_step (F_stepcount, F_stepdriver)
            implicit none
!!!#include <arch_specific.hf>

            ! INPUTS
            integer, intent(in) :: F_stepcount, F_stepdriver

            ! LOCAL
            integer :: myrank, ierror

            if (F_stepcount < 0 .and. F_stepdriver < 0) print *,'cpl_step (stub)', F_stepcount, F_stepdriver

            ! determine rank and potentially chat with CanCPL
            call MPI_COMM_RANK(model_communicator, myrank, ierror)
            if ( myrank == atm_master ) then
                call MPI_SEND(F_stepcount, 1, MPI_INT, cpl_master, 1, model_communicator, ierror)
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
          if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_terminate (stub)', F_pcomm_L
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
