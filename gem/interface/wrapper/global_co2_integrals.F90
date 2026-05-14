!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 subroutine global_co2_integrals(area_mask)

  use phygridmap,       only: lni => phydim_ni, lnj => phydim_nj, l_nk => phydim_nk, &
                              l_minx => phy_lcl_i0, l_miny => phy_lcl_j0
  use msizes,           only: ntrac
  use times_mod,        only: kount, delt
  use tracers_info_mod, only: ico2, co2_xsfxcorr, xsfxtc, xtvit0, co2_mmr_lowlev, &
                              offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
  use tracers_defs_mod, only: reset_xsfx_corr, reset_tracer_at_kount
  use agcm_types_mod,   only: phys_options
  use mpi_info_mod,     only: mynode
  use cpl_gem_vars,     only: cpl_numproc, Grd_yinyang_L

  implicit none
  real, dimension(lni, lnj), intent(in) :: area_mask
!
! Local variables
!
  real, dimension(lni, lnj, ntrac), target :: xsfx
  real, dimension(lni, lnj, ntrac), target :: xtvi
  real, dimension(lni, lnj, l_nk),  target :: co2conc
  real, dimension(:, :), pointer :: xsfx_co2, xtvi_co2, co2srf
  real :: xsfxt_loc, xsfxt, xtvit_loc, xtvit
  real :: txlco2, txlco2_loc, txlco2_sum
  integer :: ierr

  if (phys_options%specified_co2) return

  if (.not. phys_options%specified_anncycle_co2_lowlev) then
     call cpl_bus_io("GET3D", xsfx, ntrac, ["XSFXROW"], 1)
     call cpl_bus_io("GET3D", xtvi, ntrac, ["XTVIROS"], 1)

     xsfx_co2 => xsfx(1:lni, 1:lnj, ico2)
     xtvi_co2 => xtvi(1:lni, 1:lnj, ico2)
     xsfxt_loc = sum(xsfx_co2(1:lni, 1:lnj) * area_mask(1:lni,1:lnj))
     xtvit_loc = sum(xtvi_co2(1:lni, 1:lnj) * area_mask(1:lni,1:lnj))
     ! Obtain the integral sum of each of bwgkt and qfsot over the grid
     call RPN_COMM_Allreduce(xsfxt_loc, xsfxt, 1, "MPI_REAL", "MPI_SUM", "MULTIGRID", ierr)
     call RPN_COMM_Allreduce(xtvit_loc, xtvit, 1, "MPI_REAL", "MPI_SUM", "MULTIGRID", ierr)

     ! Accumulate xsfxt
     xsfxtc = xsfxtc + xsfxt
     if (xtvit0 == 0. .or. reset_xsfx_corr == 1 .and. kount == reset_tracer_at_kount) then
        xtvit0 = xtvit
        xsfxt = 0.0
        xsfxtc = 0.0
        co2_xsfxcorr = 0.0d0
     else
        co2_xsfxcorr = dble(xsfxtc - (xtvit - xtvit0) / delt)
     end if
     !if (mynode == 0) then
     !   write(*, *) 'XSFXTC, XTVIT0, XTVIT, CO2_XSFXCORR: ',  xsfxtc, xtvit0, xtvit, co2_xsfxcorr
     !end if

  else !if (phys_options%specified_anncycle_co2_lowlev) then
  !
  !     * calculate correction to lowest level co2 based on
  !     * global mean (from spectral (0,0) coefficient, relative
  !     * to specified lowest level input (both having been
  !     * accumulated over coupling frequency).
  !     * first store previous timestep value into "__P" variable.
  !     * (this will be used in the next timestep).
  !
     call cpl_bus_io("GET3D", co2conc, l_nk, ["TR/CO2:P"], 1)
     co2srf => xsfx(1:lni, 1:lnj, l_nk-1)
     txlco2_loc = sum(co2srf(1:lni, 1:lnj))
     call RPN_COMM_Allreduce(txlco2_loc, txlco2_sum, 1, "MPI_REAL", "MPI_SUM", "MULTIGRID", ierr)
     if (Grd_yinyang_L) then
        txlco2 = txlco2_sum / (2.0 * cpl_numproc)
     else
        txlco2 = txlco2_sum / cpl_numproc
     end if

     offset_co2_mmr_lowlevp = offset_co2_mmr_lowlev
     offset_co2_mmr_lowlev  = co2_mmr_lowlev - txlco2
  end if

  return
 end subroutine global_co2_integrals
