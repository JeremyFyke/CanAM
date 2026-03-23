!---------------------------------- LICENCE BEGIN ------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END --------------------------------

module phy_restart_mod
  use clib_itf_mod, only: clib_toupper
  use cpl_itf,      only: cpl_restart
  use phy_options,  only: phy_fst_restart_l
  implicit none
  private
  public :: phy_restart, phy_restart_fields, num_phy_restart_fields, phy_fst_restart_l
  public :: phys_rstrt_mode

  character(len=4), parameter, public :: PHY_RESTART_READ  = 'R'
  character(len=4), parameter, public :: PHY_RESTART_WRITE = 'W'
  character(len=4), dimension(:), allocatable :: phy_restart_fields
  integer :: num_phy_restart_fields = 0
  logical :: phys_rstrt_mode = .false.

contains

  !/@*
  function phy_restart(F_WorR_S, F_spin_L) result(F_istat)

    use rmn_gmm
    use agcm_types_mod,    only: options => phys_options
    use em_scenarios_defs, only: interp_ghgts, ods_mode

    use tracers_info_mod,  only: xsfxtc, xtvit0, offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
    !--- ghg constants used by the radiation
    use radcons_mod,       only: co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                                 f113_ppm, f114_ppm, set_mmr
    ! Gas-phase chemistry ODS values
    use tracers_info_mod,  only: modl_tracers, itt5, itmm, itf1, &
                                 itf2, itf3, itf4, itf5, itf6, itcb

    implicit none
    character(len=*),intent(in) :: F_WorR_S
    logical,         intent(in) :: F_spin_L


    integer :: F_istat  !Return status (RMN_OK or RMN_ERR)

    !@authors Desgagne, Chamberland, McTaggart-Cowan, Spacek -- Spring 2015
    !@revision
    !*@/

    integer :: istat
    integer :: flag_r_n
    integer :: phys_nvals
    integer :: np
    character(len=32) :: WorR_S

    type(gmm_metadata) :: mymeta
    real, dimension(:), pointer :: vec_ptr
    !--- GHG_VALS : An array of length 7 to contain the GHG values
    !--- ODS_VALS : An array of length 9 to contain the ODS values
    integer, parameter :: n_phys_vals = 20
    real, dimension(n_phys_vals) :: phys_vals !<

    ! ------------------------------------------------------------------
    WorR_S = adjustl(F_WorR_S)
    istat = clib_toupper(WorR_S)

    call gmm_build_meta1D(mymeta, 1, n_phys_vals, 0, 0, n_phys_vals, &
                          0, GMM_NULL_FLAGS)

    if (WorR_S == PHY_RESTART_READ) then

       nullify(vec_ptr)
       istat = gmm_get('CANAM_scalar_rstr', vec_ptr, mymeta)
       if (.not. associated(vec_ptr)) then
          write(*, *)'(phy_restart) Cannot restore CanAM physics scalars from GMM restart'
       end if

       np = 0
       if (interp_ghgts) then
          np = np + 1 ; co2_ppm  = vec_ptr(np)
          np = np + 1 ; ch4_ppm  = vec_ptr(np)
          np = np + 1 ; n2o_ppm  = vec_ptr(np)
          np = np + 1 ; f11_ppm  = vec_ptr(np)
          np = np + 1 ; f12_ppm  = vec_ptr(np)
          np = np + 1 ; f113_ppm = vec_ptr(np)
          np = np + 1 ; f114_ppm = vec_ptr(np)
          call set_mmr()
       end if

       if (options%gas_chem .and. (ods_mode /= 0)) then
             np = np + 1 ; modl_tracers(itmm)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itt5)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf1)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf2)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf3)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf4)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf5)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itf6)%bndc = vec_ptr(np)
             np = np + 1 ; modl_tracers(itcb)%bndc = vec_ptr(np)
       end if

       if (.not. options%specified_co2) then
          if (.not. options%specified_anncycle_co2_lowlev) then
             np = np + 1 ; xsfxtc = vec_ptr(np)
             np = np + 1 ; xtvit0 = vec_ptr(np)
          else
             np = np + 1 ; offset_co2_mmr_lowlev  = vec_ptr(np)
             np = np + 1 ; offset_co2_mmr_lowlevp = vec_ptr(np)
          end if
       end if

       phys_rstrt_mode = .true.

    end if

    ! Save at restart to GMM memory
    if (WorR_S == PHY_RESTART_WRITE) then
       flag_r_n = GMM_FLAG_RSTR + GMM_FLAG_IZER

       np = 0
       !--- GHG scenario values
       if (interp_ghgts) then
          np = np + 1 ; phys_vals(np) = co2_ppm
          np = np + 1 ; phys_vals(np) = ch4_ppm
          np = np + 1 ; phys_vals(np) = n2o_ppm
          np = np + 1 ; phys_vals(np) = f11_ppm
          np = np + 1 ; phys_vals(np) = f12_ppm
          np = np + 1 ; phys_vals(np) = f113_ppm
          np = np + 1 ; phys_vals(np) = f114_ppm
       end if

    !--- ODS values
       if (options%gas_chem .and. (ods_mode /= 0)) then
          np = np + 1 ; phys_vals(np) = modl_tracers(itmm)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itt5)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf1)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf2)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf3)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf4)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf5)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itf6)%bndc
          np = np + 1 ; phys_vals(np) = modl_tracers(itcb)%bndc
       end if

       if (.not. options%specified_co2) then
          if (.not. options%specified_anncycle_co2_lowlev) then
             ! cumulative CO2 flux and burden values
             np = np + 1 ; phys_vals(np) = xsfxtc
             np = np + 1 ; phys_vals(np) = xtvit0
          else
             ! specified low level CO2 values
             np = np + 1 ; phys_vals(np) = offset_co2_mmr_lowlev
             np = np + 1 ; phys_vals(np) = offset_co2_mmr_lowlevp
          end if
       end if

       nullify(vec_ptr)
       istat = gmm_create('CANAM_scalar_rstr', vec_ptr, mymeta, flag_r_n)
       istat = gmm_get('CANAM_scalar_rstr', vec_ptr, mymeta)
       if (associated(vec_ptr) .and. np > 0) then
          vec_ptr(1:np) = phys_vals(1:np)
       else
           write(*, *)'(phy_restart) Cannot save CanAM scalars values to restart'
       end if

    end if

! coupling may have something to do for restart

    call cpl_restart(WorR_S)

    F_istat = GMM_OK

    ! ------------------------------------------------------------------
    return
  end function phy_restart

end module phy_restart_mod
