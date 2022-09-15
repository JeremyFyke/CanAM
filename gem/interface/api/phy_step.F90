!---------------------------------- LICENCE BEGIN -------------------------------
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
!---------------------------------- LICENCE END ---------------------------------
#define use_cancpl

module phy_step_mod
   private
   public :: phy_step

contains

  !/@*
  function phy_step (F_stepcount, F_stepdriver) result(F_istat)
    use wb_itf_mod, only: WB_OK, WB_IS_OK, wb_get
    use phy_status, only: phy_error_L, phy_init_ctrl, PHY_CTRL_INI_OK, PHY_NONE
    use phy_options, only: delt, debug_initonly_L
    use phygridmap, only: phydim_ni, phydim_nj, phydim_nk
    use physlb, only: physlb1
    use cpl_itf   , only: cpl_step
    use phybus, only: perbus, dynbus, volbus
#ifdef use_cancpl
    use com_cpl, only: cpl_master, atm_master
    use mpi
#endif
    implicit none

    !@objective Apply the physical processes: CMC/RPN package
    integer, intent(in) :: F_stepcount     !Step kount incrementing from 0
    integer, intent(in) :: F_stepdriver    !Step number of the driving model
    integer :: F_istat                     !Return status (RMN_OK or RMN_ERR)
#ifdef use_cancpl
    integer myrank, ierror
#endif

    !@authors Desgagne, Chamberland, McTaggart-Cowan, Spacek -- Spring 2014

    !@revision
    !*@/
#include <rmnlib_basics.hf>
!!!#include <arch_specific.hf>
#include <msg.h>

    integer, external :: phyput_input_param

    integer, save :: pslic

    integer :: istat
    !---------------------------------------------------------------
    F_istat = RMN_ERR
    if (phy_init_ctrl == PHY_NONE) then
       F_istat = PHY_NONE
       return
    else if (phy_init_ctrl /= PHY_CTRL_INI_OK) then
       call msg(MSG_ERROR,'(phy_step) Physics not properly initialized.')
       return
    endif

    if (debug_initonly_L) then
       call msg(MSG_WARNING,'(phy_step) debug_initonly_L - skipping')
       F_istat = RMN_OK
       return
    endif

    pslic = 0
    istat = WB_OK
    istat = min(phyput_input_param(F_stepcount, F_stepdriver),istat)
    if (istat /= WB_OK) call msg(MSG_ERROR,'(phy_step)')

    call cpl_step(F_stepcount, F_stepdriver)

#ifdef use_cancpl
    ! determine rank and potentially chat with CanCPL
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierror)
    if ( myrank == atm_master ) then
        call MPI_SEND(F_stepcount, 1, MPI_INT, cpl_master, 1, MPI_COMM_WORLD, ierror)
    endif
#endif use_cancpl

!$omp parallel
    call physlb1(dynbus, perbus, volbus, &
         size(dynbus,1), size(perbus,1), size(volbus,1), &
         F_stepcount, phydim_ni, phydim_nj, phydim_nk, pslic)
!$omp end parallel
    if (phy_error_L) return

    call timing_start2(460, 'phystats', 46)
    call phystats(F_stepcount, delt)
    call timing_stop(460)
    if (phy_error_L) return

    F_istat = RMN_OK
    !---------------------------------------------------------------
    return
  end function phy_step

end module phy_step_mod

